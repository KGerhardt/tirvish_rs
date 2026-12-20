//! Full de-novo TIRvish pipeline: stages 1-5 -> final element list (gold format).
//!
//! Stage 5 = sort by gt_tir_compare_TIRs (contignumber, left_tir_start,
//! right_transformed_start), gt_tir_remove_overlaps "best" (keep max-similarity
//! within each overlapping cluster), tir_compactboundaries (drop skipped), then
//! emit GFF coordinates (tir_stream.c:940-1001) in the gold-TSV shape.

use crate::encode::{encode, ALPHA};
use crate::maxpairs::enumerate_maxpairs;
use crate::params::Params;
use crate::sa::suftab_lcptab;
use crate::seeds::{store_seed, Seed};
use crate::similarity::{compute_similarity, double_smaller};
use crate::tsd::{build_pair, search_for_tsds, TirPair};
use crate::encode::Encoded;
use crate::xdrop::{calc_distances, extend_left, extend_right, ArbitraryDistances, ArbitraryScores};
use rayon::prelude::*;
use std::cmp::Ordering;

/// One TIRvish hit, carried as the SIX (start, stop) coordinate pairs that gt
/// tirvish emits per element and that TIR-Learner's one_tirvish ingests as
/// `next_result[0..5]` — full element, TSD1, body (no-TSD), TIR1, TIR2, TSD2, in
/// that order. We emit exactly these position data and nothing derived: the
/// consumer rebuilds `next_result` from the columns with plain splits and runs
/// the identical length/size calculations it ran on the GFF. Coordinates are
/// 1-based inclusive, local to the contig, exactly as gt writes them. TIR1/TIR2
/// are the two arms in gt's `(start, end)` GFF order (TIR1 = the smaller).
/// `sim` (gt's tir_similarity) is the lone non-position field, kept as a trailing
/// diagnostic for the gold diffs; the consumer ignores it.
#[derive(Debug, Clone)]
pub struct Element {
    pub seqid: String,
    pub full_start: u64,
    pub full_stop: u64,
    pub tsd1_start: u64,
    pub tsd1_stop: u64,
    pub body_start: u64,
    pub body_stop: u64,
    pub tir1_start: u64,
    pub tir1_stop: u64,
    pub tir2_start: u64,
    pub tir2_stop: u64,
    pub tsd2_start: u64,
    pub tsd2_stop: u64,
    pub sim: f64,
}

/// The order the TSV lists elements in: by (seqid, full_start), stable over `run`'s
/// output order. TIR-Learner reads rows in this order, and its later stable sort
/// keeps it among ties, so in-memory callers use the same order.
pub fn sort_as_tsv(els: &mut [Element]) {
    els.sort_by(|a, b| a.seqid.cmp(&b.seqid).then(a.full_start.cmp(&b.full_start)));
}

/// Elements of one chunk (its contigs, as `run` takes them), in the TSV's order.
pub fn detect_chunk(contigs: &[(String, Vec<u8>)], p: &Params) -> Vec<Element> {
    let mut els = run(contigs, p);
    sort_as_tsv(&mut els);
    els
}

/// Final elements as the gold-shape TSV (header + rows), sorted by (seqid, start)
/// like parse_tirvish. Shared by the single-file CLI and run_batch's per-fragment
/// emission. Sorts `els` in place.
pub fn elements_tsv(els: &mut [Element]) -> String {
    sort_as_tsv(els);
    let mut s = String::with_capacity(64 + els.len() * 80);
    s.push_str(
        "seqid\tfull_start\tfull_stop\ttsd1_start\ttsd1_stop\tbody_start\tbody_stop\t\
         tir1_start\ttir1_stop\ttir2_start\ttir2_stop\ttsd2_start\ttsd2_stop\tsim\n",
    );
    for el in els.iter() {
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\n",
            el.seqid,
            el.full_start,
            el.full_stop,
            el.tsd1_start,
            el.tsd1_stop,
            el.body_start,
            el.body_stop,
            el.tir1_start,
            el.tir1_stop,
            el.tir2_start,
            el.tir2_stop,
            el.tsd2_start,
            el.tsd2_stop,
            el.sim
        ));
    }
    s
}

/// Inner per-seed parallelism granularity floor. The seed loop is the FRAGMENT's
/// internal parallelism; with fragment-level (outer) parallelism saturating the
/// pool in bulk, this keeps the inner split coarse (near-inert) and only lets
/// idle workers steal seeds in ~SEED_PAR_BLOCK-sized chunks at the tail.
const SEED_PAR_BLOCK: usize = 8192;

/// Compact projection of a TirPair retained for stage 5 (sort + overlap removal +
/// emission). Drops the compute-only fields (pos1/pos2/seed_len and the mirror
/// coords right_tir_start/end) that stages 2-4 needed but stage 5 never reads.
/// The coordinate fields are u32: every position is into the mirrored text, which
/// is < 2^31 (the 32-bit suffix-array limit guarded in `run`), so they provably
/// fit. ~40 B (was 64); with ~3.67M live candidates on a shrimp chunk this is the
/// dominant memory term. `seed_idx` carries the stable-sort tie-break.
#[derive(Clone, Copy)]
struct LeanPair {
    seed_idx: u32,
    contignumber: u32,
    left_tir_start: u32,
    left_tir_end: u32,
    right_transformed_start: u32,
    right_transformed_end: u32,
    tsd_length: u32,
    similarity: f64,
    skip: bool,
}

impl LeanPair {
    fn from_pair(seed_idx: u32, p: &TirPair) -> Self {
        // Positions are < 2^31 (mirrored text length is guarded < i32::MAX), so the
        // u64 -> u32 narrowing is lossless.
        LeanPair {
            seed_idx,
            contignumber: p.contignumber,
            left_tir_start: p.left_tir_start as u32,
            left_tir_end: p.left_tir_end as u32,
            right_transformed_start: p.right_transformed_start as u32,
            right_transformed_end: p.right_transformed_end as u32,
            tsd_length: p.tsd_length as u32,
            similarity: p.similarity,
            skip: p.skip,
        }
    }
}

/// gt_tir_compare_TIRs.
fn compare_tirs(a: &LeanPair, b: &LeanPair) -> Ordering {
    a.contignumber
        .cmp(&b.contignumber)
        .then(a.left_tir_start.cmp(&b.left_tir_start))
        .then(a.right_transformed_start.cmp(&b.right_transformed_start))
}

/// Incremental, bounded-memory driver for stage 5 (sort + overlap-removal + emit).
/// Live candidates are PUSHED roughly in `pos1` order (bounded disorder, see `run`);
/// a sliding window holds the not-yet-safe tail, and `drain_to(watermark)` flushes
/// every buffered candidate with `left_tir_start < watermark - disorder`, in
/// `(compare_tirs, seed_idx)` order, through the same cluster sweep the old
/// `remove_overlaps_pruned` did. `p0` (the global argmin over ALL length-passers,
/// possibly skipped) is tracked as a running min via `observe_p0`; it is provably
/// settled before the first drain emits anything, so the sweep core is seeded
/// lazily on first emission. Output is identical to the whole-array sort +
/// remove_overlaps + emit; the candidate set never fully resides.
struct OverlapSweep<'a> {
    disorder: u32,
    folded_below: u32,     // every candidate with left_tir_start < this has been fed
    win: Vec<LeanPair>,    // window buffer (unsorted between drains)
    p0: Option<LeanPair>,  // running global argmin over all length-passers
    seeded: bool,          // sweep core seeded (p0 settled) yet?
    ref_start: u32,
    ref_end: u32,
    best: Option<LeanPair>, // current cluster's running max-similarity survivor
    out: Vec<Element>,
    e: &'a Encoded,
    contigs: &'a [(String, Vec<u8>)],
}

/// Build the output Element for one survivor pair: the six (start, stop)
/// coordinate pairs gt emits per element, 1-based and local to the contig.
/// Extracted so the streaming overlap sweep can emit survivors directly.
fn make_element(pair: &LeanPair, e: &Encoded, contigs: &[(String, Vec<u8>)]) -> Element {
    let seqstart = e.fwd_seqstart[pair.contignumber as usize];
    // Emit the sequence id verbatim — never mutate identifiers the input carries.
    let name = contigs[pair.contignumber as usize].0.clone();
    // Widen the u32 coords back to u64 for the offset arithmetic against seqstart.
    let lts = pair.left_tir_start as u64;
    let lte = pair.left_tir_end as u64;
    let rts = pair.right_transformed_start as u64;
    let rte = pair.right_transformed_end as u64;
    let tsd = pair.tsd_length as u64;
    // The full element is anchored on the left-arm start and the right-arm end
    // (± one TSD); the body (no-TSD element) sits one TSD inside each end; the two
    // TSDs flank the body.
    let full_start = lts - seqstart - tsd + 1;
    let full_stop = rte - seqstart + tsd + 1;
    let body_start = full_start + tsd;
    let body_stop = full_stop - tsd;
    let tsd1_start = full_start;
    let tsd1_stop = body_start - 1;
    let tsd2_start = body_stop + 1;
    let tsd2_stop = full_stop;
    // The two TIR arms, each in its own coordinates. gt emits the two TIR features
    // sorted by GtRange (start, then end), so TIR1 = the (start,end)-first arm.
    // Post-TSD the transformed right arm can start at or before the left arm (the
    // arms cross over when long), so sort rather than assume left-then-right.
    let left_arm = (lts - seqstart + 1, lte - seqstart + 1);
    let right_arm = (rts - seqstart + 1, rte - seqstart + 1);
    let (tir1, tir2) = if left_arm <= right_arm {
        (left_arm, right_arm)
    } else {
        (right_arm, left_arm)
    };
    Element {
        seqid: name,
        full_start,
        full_stop,
        tsd1_start,
        tsd1_stop,
        body_start,
        body_stop,
        tir1_start: tir1.0,
        tir1_stop: tir1.1,
        tir2_start: tir2.0,
        tir2_stop: tir2.1,
        tsd2_start,
        tsd2_stop,
        sim: pair.similarity,
    }
}

impl<'a> OverlapSweep<'a> {
    fn new(e: &'a Encoded, contigs: &'a [(String, Vec<u8>)], disorder: u32) -> Self {
        OverlapSweep {
            disorder, folded_below: 0, win: Vec::new(), p0: None, seeded: false,
            ref_start: 0, ref_end: 0, best: None, out: Vec::new(), e, contigs,
        }
    }

    /// Fold a length-passer (skipped or not) into the running global p0 = gt's pairs[0].
    fn observe_p0(&mut self, c: LeanPair) {
        let beats = match &self.p0 {
            None => true,
            Some(pp) => compare_tirs(&c, pp).then(c.seed_idx.cmp(&pp.seed_idx)).is_lt(),
        };
        if beats {
            self.p0 = Some(c);
        }
    }

    /// Buffer a live candidate in the window.
    fn push(&mut self, c: LeanPair) {
        self.win.push(c);
    }

    /// Flush every buffered candidate with `left_tir_start < watermark - disorder`
    /// (safe: no future candidate, all with pos1 >= watermark, can have a smaller
    /// left_tir_start), in (compare_tirs, seed_idx) order, through the cluster sweep.
    fn drain_to(&mut self, watermark: u32) {
        if self.win.is_empty() {
            return;
        }
        self.win.sort_by(|a, b| compare_tirs(a, b).then(a.seed_idx.cmp(&b.seed_idx)));
        let thresh = watermark.saturating_sub(self.disorder);
        self.folded_below = self.folded_below.max(thresh);
        // left_tir_start is a global position, so it is monotonic in the
        // (contig, left_tir_start) sort order -> a binary partition is valid.
        let split = self.win.partition_point(|c| c.left_tir_start < thresh);
        let drained: Vec<LeanPair> = self.win.drain(..split).collect();
        for c in drained {
            self.feed_core(c);
        }
    }

    /// One candidate through the cluster sweep. Seeds the core lazily on the first
    /// call, when p0 is provably settled (it has the global-min left_tir_start, so it
    /// is final before anything below the first watermark is emittable). Identical
    /// logic to the former remove_overlaps_pruned + emit.
    fn feed_core(&mut self, cur: LeanPair) {
        if !self.seeded {
            let p0 = self.p0.expect("a candidate implies a length-passer => p0 set");
            self.ref_start = p0.left_tir_start;
            self.ref_end = p0.right_transformed_end;
            self.seeded = true;
            if !p0.skip {
                // p0 == this first live candidate (global min); consume it as the seed.
                self.best = Some(cur);
                return;
            }
            // p0 skipped: phantom best (None); fall through to process `cur`.
            self.best = None;
        }
        if self.ref_start <= cur.right_transformed_end && self.ref_end >= cur.left_tir_start {
            self.ref_end = self.ref_end.max(cur.right_transformed_end);
            self.best = match self.best {
                None => Some(cur), // phantom (skipped p0) always loses
                Some(b) => {
                    if double_smaller(b.similarity, cur.similarity) {
                        Some(cur) // cur strictly better; drop the old best
                    } else {
                        Some(b) // cur loses; drop it
                    }
                }
            };
        } else {
            // cluster closed: emit its survivor, then start a new cluster at cur.
            if let Some(b) = self.best {
                self.out.push(make_element(&b, self.e, self.contigs));
            }
            self.ref_start = cur.left_tir_start;
            self.ref_end = cur.right_transformed_end;
            self.best = Some(cur);
        }
    }

    /// The current cluster as a Chain, for the skip test (see `Chain`).
    fn chain(&self) -> Chain {
        Chain {
            active: self.seeded,
            ref_start: self.ref_start,
            ref_end: self.ref_end,
            perfect: matches!(self.best, Some(b) if b.similarity >= 100.0),
            folded_below: self.folded_below,
        }
    }

    /// Drain the remaining window and emit the final cluster's survivor.
    fn finish(mut self) -> Vec<Element> {
        self.drain_to(u32::MAX);
        if let Some(b) = self.best {
            self.out.push(make_element(&b, self.e, self.contigs));
        }
        self.out
    }
}

/// Skip counters, only with `--features skip-stats` (diagnostics; shared atomics
/// would cost the hot loop): [skipped before extension, not skipped: no chain,
/// not perfect, past ref_end (incl. skipped after left extension), skipped after
/// left extension].
pub static STATS: [std::sync::atomic::AtomicU64; 5] = [const { std::sync::atomic::AtomicU64::new(0) }; 5];
macro_rules! stat {
    ($k:expr) => {
        #[cfg(feature = "skip-stats")]
        STATS[$k].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    };
}
/// Skipping dominated seeds (exact).
///
/// Stage 5 chains candidates, in (left_tir_start, ...) order, into clusters of
/// overlapping [left_tir_start, right_transformed_end] intervals and keeps one
/// survivor per cluster: the first candidate of maximal similarity. A candidate S
/// that, when its turn comes, (a) overlaps the current cluster, (b) does not reach
/// past its right end, and (c) cannot beat its current best, changes nothing: the
/// sweep state after S equals the state before it. Such a seed need not be
/// extended at all.
///
/// `Chain` is the sweep state over a SUBSET of the candidates ordered before S
/// (those already computed). Adding candidates to a chain of intervals can only
/// merge clusters and raise the right end, and can only raise the best similarity,
/// so if the subset already shows (a)-(c) for every interval S could produce, the
/// full candidate set does too. (c) is tested as "the cluster already holds a
/// candidate of similarity 100", the maximum, which S cannot strictly beat.
/// A skipped S is never the global first candidate (p0): the 100% candidate sorts
/// before it.
#[derive(Clone, Copy)]
struct Chain {
    active: bool,
    ref_start: u32,
    ref_end: u32,
    perfect: bool,     // current cluster holds a candidate with similarity 100
    folded_below: u32, // every folded candidate has left_tir_start < this
}

impl Chain {
    fn fold(&mut self, c: &LeanPair) {
        if self.active && self.ref_start <= c.right_transformed_end && self.ref_end >= c.left_tir_start {
            self.ref_end = self.ref_end.max(c.right_transformed_end);
            self.perfect |= c.similarity >= 100.0;
        } else {
            *self = Chain {
                active: true,
                ref_start: c.left_tir_start,
                ref_end: c.right_transformed_end,
                perfect: c.similarity >= 100.0,
                folded_below: self.folded_below,
            };
        }
    }

    /// True if a folded candidate has left start < l (it sorts before any candidate starting at l).
    #[inline]
    fn starts_before(&self, l: u64) -> bool {
        self.active && (self.ref_start as u64) < l
    }

    /// True if any candidate with left start in [min_l, max_l] and right end in
    /// [min_r, max_r] is a no-op for stage 5 (conditions (a)-(c) above).
    #[inline]
    fn dominates(&self, min_l: u64, max_l: u64, min_r: u64, max_r: u64) -> bool {
        self.active
            && self.perfect
            && (self.folded_below as u64) <= min_l
            && (self.ref_start as u64) <= min_r
            && (self.ref_end as u64) >= max_r.max(max_l)
    }
}

/// Connected spans of a subset of the live candidates: each span is a union of
/// overlapping live intervals, so in the full candidate set it lies inside one
/// cluster (overlapping candidates always chain). Any subset works, so the spans
/// grow as candidates are computed: the scout pass (bare seeds) starts them, and
/// every candidate the main pass computes is added. A candidate whose interval
/// lies inside a span cannot change the clusters (every interval it touches
/// touches the span), and it is not the cluster's survivor if the span holds a
/// 100% candidate that sorts before it, or holds one anywhere and its own
/// similarity is below 100. Span starts are strict lower bounds for the test
/// (start < min left), so a skipped seed is never the global first candidate p0.
#[derive(Clone, Default)]
struct Spans(std::collections::BTreeMap<u32, (u32, u32)>); // start -> (end, leftmost 100% left start or u32::MAX)

impl Spans {
    fn insert(&mut self, c: &LeanPair) {
        let (mut l, mut r) = (c.left_tir_start, c.right_transformed_end);
        let mut p = if c.similarity >= 100.0 { c.left_tir_start } else { u32::MAX };
        if let Some((&s0, &(e0, q0))) = self.0.range(..=l).next_back() {
            if e0 >= l {
                l = s0;
                r = r.max(e0);
                p = p.min(q0);
                self.0.remove(&s0);
            }
        }
        while let Some((&s0, &(e0, q0))) = self.0.range(l..).next() {
            if s0 > r { break; }
            r = r.max(e0);
            p = p.min(q0);
            self.0.remove(&s0);
        }
        self.0.insert(l, (r, p));
    }

    /// True if some candidate in the spans has left start < l.
    #[inline]
    fn starts_before(&self, l: u64) -> bool {
        matches!(self.0.keys().next(), Some(&k) if (k as u64) < l)
    }

    /// The span strictly containing [min_l, max_r] (start < min_l, end >= max_r).
    #[inline]
    fn span(&self, min_l: u64, max_r: u64) -> Option<(u32, u32)> {
        let (_, &(e0, q0)) = self.0.range(..(min_l.min(u32::MAX as u64) as u32)).next_back()?;
        if (e0 as u64) >= max_r { Some((e0, q0)) } else { None }
    }

    /// Skip whatever the seed's similarity: a 100% candidate sorts before it.
    #[inline]
    fn dominates(&self, min_l: u64, max_l: u64, max_r: u64) -> bool {
        matches!(self.span(min_l, max_r.max(max_l)), Some((_, q)) if (q as u64) < min_l)
    }

    /// Skip a seed whose similarity is known to be below 100.
    #[inline]
    fn dominates_below100(&self, min_l: u64, max_l: u64, max_r: u64) -> bool {
        matches!(self.span(min_l, max_r.max(max_l)), Some((_, q)) if q != u32::MAX)
    }
}

/// Scout-pass facts: which seeds the scout computed (and their candidates), and
/// the base pairs before nearby copies of each k-mer.
struct Scout {
    member: Vec<u64>, // bitset over seed indices: in the scout set (never skipped by spans)
    done: Vec<LeanPair>, // the scout set's live candidates, by seed index (reused by the main pass)
}

impl Scout {
    /// A seed whose own candidate helped build the spans: spans cannot vouch for it.
    #[inline]
    fn is_member(&self, i: u32) -> bool {
        self.member[i as usize / 64] >> (i % 64) & 1 != 0
    }
}

/// Bounds on the stage-5 interval of the candidate a seed can produce, before
/// extension: (min left, max left, min right, max right). The left xdrop moves the
/// left start down by li and the right end up by lj, both <= l (the left extension
/// limit, as in extend_seed); the TSD search then moves the left start to within
/// [start - vicinity, start + vicinity + 1] and the right end to within
/// [end - vicinity - 1, end + vicinity - 1].
#[inline]
fn seed_bounds(s: &Seed, e: &Encoded, p: &Params) -> (u64, u64, u64, u64) {
    let (s1, _, s2, _) = e.contig_bounds(s.contignumber);
    let (pos1, pos2, slen) = (s.pos1 as u64, s.pos2 as u64, s.len as u64);
    let alilen = p.max_tir_len - slen;
    let l = if alilen != 0 && pos1 > s1 && pos2 > s2 { alilen.min(pos1 - s1).min(pos2 - s2) } else { 0 };
    let r0 = crate::params::reversepos(e.total_logical, pos2);
    let v = p.vicinity;
    ((pos1 - l).saturating_sub(v), pos1 + v + 1, r0.saturating_sub(v + 1), r0 + l + v)
}

/// Similarity 100 needs identical arms u = [l2, left_tir_end) and
/// v = [pos2 - lj, right_tir_end) (mirror coordinates; the TSD search moves
/// neither v end). Before the right extension |u| >= a = pos1 + slen - 1 - l2
/// and |v| >= b = slen - 1 + lj, so identical arms need identical first
/// min(a, b) bases. True if they differ (the candidate is below 100).
#[inline]
fn below_100(e: &Encoded, pos1: u64, pos2: u64, slen: u64, lj: u64, l2: u64) -> bool {
    let a = (pos1 + slen - 1).saturating_sub(l2);
    let b = slen - 1 + lj;
    let k = a.min(b) as usize;
    k > 0 && e.twobit.lce(true, l2 as usize, (pos2 - lj) as usize, k) < k
}

/// Stages 2-4 for a single seed: xdrop extension -> build_pair (length gate) ->
/// TSD search (mutates arm boundaries) -> similarity gate. Returns the resulting
/// TirPair (possibly skip=true; stage 5 still needs it in the array) or None if
/// the seed fails the length gate in build_pair. Reads only `e`/`scores`/`dist`/`p`
/// and the thread_local front buffers, so it is safe to call concurrently from
/// rayon workers.
fn process_seed(
    s: &Seed,
    e: &Encoded,
    scores: &ArbitraryScores,
    dist: &ArbitraryDistances,
    p: &Params,
    chain: Option<(&Chain, &Chain, &Spans)>,
) -> Option<TirPair> {
    let (s1, e1, s2, e2) = e.contig_bounds(s.contignumber);
    // Widen the u32 seed coords back to u64 for the extension/build arithmetic.
    let (pos1, pos2, slen) = (s.pos1 as u64, s.pos2 as u64, s.len as u64);
    let alilen = p.max_tir_len - slen;
    let xl = extend_left(&e.twobit, pos1, pos2, s1, s2, alilen, scores, dist, p.xdrop_belowscore);
    // The left extension alone fixes the stage-5 interval up to the TSD shift:
    // left start pos1 - li, right end reversepos(pos2 - lj). If that interval is
    // dominated (see `Chain`), the rest of this seed's work cannot change the output.
    if let Some((c, eager, spans)) = chain {
        let l = pos1 - xl.ivalue;
        let r = crate::params::reversepos(e.total_logical, pos2 - xl.jvalue);
        let v = p.vicinity;
        let b = (l.saturating_sub(v), l + v + 1, r.saturating_sub(v + 1), r + v);
        if c.dominates(b.0, b.1, b.2, b.3) || eager.dominates(b.0, b.1, b.2, b.3) || spans.dominates(b.0, b.1, b.3) {
            stat!(4);
            return None;
        }
        // Below 100 for every left start the TSD search can choose
        // (new start = tsd start + tsd length, inside [l - vic, l + vic + 1]):
        // then the span test needs no TSD search.
        if spans.dominates_below100(b.0, b.1, b.3)
            && (b.0..=b.1).all(|l2| below_100(e, pos1, pos2, slen, xl.jvalue, l2)) {
            stat!(4);
            return None;
        }
        // Exact interval: the TSD search reads only left_tir_start and
        // right_transformed_end. Its other inputs, left_tir_end and
        // right_transformed_start, enter only through
        //   end_left    = min(left_tir_start + vic, left_tir_end)
        //   start_right = max(right_transformed_start, right_transformed_end - vic)
        // and the arms are >= seed (20) > vic long, so neither binds. The right
        // extension only lengthens the arms inward, so stand-in values (the seed's
        // own inner ends) give the same TSD and the same interval.
        if p.vicinity < slen {
            let rts = crate::params::reversepos(e.total_logical, pos2 + slen - 1);
            let mut probe = TirPair {
                pos1, pos2, seed_len: slen, contignumber: s.contignumber,
                left_tir_start: l, left_tir_end: pos1 + slen - 1,
                right_tir_start: pos2 - xl.jvalue, right_tir_end: pos2 + slen - 1,
                right_transformed_start: rts, right_transformed_end: r,
                tsd_length: 0, skip: false, similarity: 0.0,
            };
            let seq_start = e.fwd_seqstart[s.contignumber as usize];
            let seq_len = e.fwd_seqlen[s.contignumber as usize];
            search_for_tsds(&mut probe, &e.enc, seq_start, seq_len, p.vicinity, p.min_tsd_len, p.max_tsd_len);
            let (l2, r2) = (probe.left_tir_start, probe.right_transformed_end);
            // No TSD: the real pair is marked skip and never emitted, but a skipped
            // pair still counts for p0 (gt's pairs[0], which seeds the first
            // cluster). It cannot be p0 once a known candidate sorts before it,
            // i.e. has a smaller left start; only then may it be dropped.
            let no_tsd = probe.tsd_length == 0 && (c.starts_before(l2) || eager.starts_before(l2) || spans.starts_before(l2));
            // Similarity 100 needs identical arms u = [l2, left_tir_end) and
            // v = [pos2 - lj, right_tir_end) (mirror coordinates; the TSD search
            // moves neither v end). Before the right extension |u| >= a and
            // |v| >= b, so identical arms need identical first min(a, b) bases.
            let below100 = below_100(e, pos1, pos2, slen, xl.jvalue, l2);
            if no_tsd || c.dominates(l2, l2, r2, r2) || eager.dominates(l2, l2, r2, r2)
                || spans.dominates(l2, l2, r2) || (below100 && spans.dominates_below100(l2, l2, r2)) {
                stat!(4);
                return None;
            }
        }
    }
    let xr = extend_right(&e.twobit, pos1, pos2, slen, e1, e2, alilen, scores, dist, p.xdrop_belowscore);
    let mut pair = build_pair(
        pos1, pos2, slen, s.contignumber, xl.ivalue, xl.jvalue, xr.ivalue, xr.jvalue,
        e.total_logical, p.min_tir_len, p.max_tir_len,
    )?;
    let seq_start = e.fwd_seqstart[s.contignumber as usize];
    let seq_len = e.fwd_seqlen[s.contignumber as usize];
    search_for_tsds(
        &mut pair, &e.enc, seq_start, seq_len, p.vicinity, p.min_tsd_len, p.max_tsd_len,
    );
    if !pair.skip
        && (pair.left_tir_end <= pair.left_tir_start
            || pair.right_tir_end <= pair.right_tir_start)
    {
        pair.skip = true;
    }
    if !pair.skip {
        compute_similarity(&mut pair, &e.twobit, p.similar, p.sim_mult);
    }
    Some(pair)
}

fn mem_mb() -> String {
    let st = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let g = |k: &str| st.lines().find(|l| l.starts_with(k)).and_then(|l| l.split_whitespace().nth(1)).and_then(|v| v.parse::<u64>().ok()).unwrap_or(0) / 1024;
    format!("[rss {} MB, peak {} MB]", g("VmRSS:"), g("VmHWM:"))
}

pub fn run(contigs: &[(String, Vec<u8>)], p: &Params) -> Vec<Element> {
    let timing = std::env::var_os("TIRVISH_TIMING").is_some();
    let t0 = std::time::Instant::now();
    let e = encode(contigs);
    if timing { eprintln!("  encode {:.2}s {}", t0.elapsed().as_secs_f64(), mem_mb()); }
    let nsuf = e.num_suffixes();

    // Stage 1: SA/LCP -> maxpairs -> store_seed. ALL the SA scaffolding is dead
    // once `seeds` is built — the per-seed loop only reads e.enc/e.twobit + contig
    // metadata — so free each piece as soon as its last reader finishes: the i32
    // SA+LCP (inner scope; the libsais text is made from enc just for it) and
    // suftab/lcptab (after maxpairs). Keeps the loop's peak off them.
    let mut seeds: Vec<Seed> = Vec::new();
    {
        // tirvish_rs targets pre-fragmented input (genomeSplitter chunks, ~5 Mbp),
        // so the mirrored text is far under the 32-bit suffix-array limit. We use
        // the i32 libsais path and store the SA/LCP as u32 (not u64) — half the
        // floor, and the values provably fit since the text length is < 2^31.
        // Guard loudly rather than corrupt if someone runs a too-large sequence.
        assert!(
            e.enc.len() < i32::MAX as usize,
            "tirvish_rs: input too large ({} bp mirrored, limit {}). It expects \
             pre-fragmented genomes (~5 Mbp chunks); split larger sequences first.",
            e.enc.len(), i32::MAX
        );
        // Windowed k-mer search (winseeds): the same seeds as maxpairs + store_seed,
        // without enumerating every maximal pair. It needs no SA, so it runs first
        // and its k-mer lists are gone before the SA arrays exist; the SA is then
        // used only to put the seeds in maxpairs' emission order (the stage-5
        // tie-break). TIRVISH_MAXPAIRS=1 (or seed > 32) uses the original enumeration.
        let windowed = if std::env::var_os("TIRVISH_MAXPAIRS").is_none() {
            crate::winseeds::window_seeds(&e, p)
        } else {
            None
        };
        if windowed.is_some() {
            if timing { eprintln!("  window seeds {:.2}s {}", t0.elapsed().as_secs_f64(), mem_mb()); }
        }
        // The libsais text is consumed (its buffer becomes the PLCP scratch).
        let (text, k) = e.sa_text();
        let (suftab, lcptab) = suftab_lcptab(text, &e.enc, ALPHA, k, nsuf);
        if timing { eprintln!("  SA+LCP {:.2}s {}", t0.elapsed().as_secs_f64(), mem_mb()); }
        match windowed {
            Some(w) => {
                seeds = crate::winseeds::order_like_maxpairs(w, &e, suftab, lcptab);
            }
            None => enumerate_maxpairs(&suftab, &lcptab, p.seed, ALPHA, &e.enc, |len, p1, p2| {
                store_seed(
                    &mut seeds, len, p1, p2, e.midpos, e.total_logical, e.num_contigs,
                    |q| e.seqnum(q), p.min_tir_dist, p.max_tir_dist, p.max_tir_len,
                );
            }),
        }
    } // suftab/lcptab freed
    if timing { eprintln!("  stage 1 done {:.2}s ({} seeds) {}", t0.elapsed().as_secs_f64(), seeds.len(), mem_mb()); }

    let scores = ArbitraryScores {
        mat: p.xdrop_mat, mis: p.xdrop_mis, ins: p.xdrop_ins, del: p.xdrop_del,
    };
    let dist = calc_distances(&scores);

    // Stages 2-4 are embarrassingly parallel: each seed maps independently to an
    // Option<TirPair> (None = length-gate fail), touching only immutable shared
    // state (e/scores/dist/p) + the thread_local front buffers.
    //
    // MEMORY: retain ONLY the live (non-skipped) length-passers, not all of them.
    // gt keeps every length-passer in first_pairs for the overlap sort, but in
    // gt_tir_remove_overlaps a skipped pair at index >= 1 is `continue`d before it
    // can touch refrng/maxsim — inert and droppable. The one skipped pair that can
    // affect output is the global-first (index-0 seed); keep it separately as `p0`.
    // The seed index (via .enumerate()) reproduces the validated stable-sort tie
    // -break. Each kept candidate is projected to a compact LeanPair.
    // Stages 2-5, STREAMED: process seeds in pos1 order via waves of parallel blocks,
    // window-sort the candidates (bounded disorder), and run the overlap sweep
    // incrementally so the full candidate set never resides. Faithful to the old
    // whole-array path: each candidate carries its ORIGINAL (SA-order) index as the
    // sort tie-break, and OverlapSweep reproduces remove_overlaps_pruned exactly.
    //
    // Disorder bound: left_tir_start in [pos1 - (maxtirlen+vicinity), pos1 +
    // (vicinity+maxtsd)] -- xdrop-left <= alilen <= maxtirlen, TSD shift <= vicinity
    // -- so a candidate is safe to emit once the watermark (min pos1 of unprocessed
    // seeds) passes its left_tir_start by that margin.
    let disorder = (p.max_tir_len + p.vicinity + p.max_tsd_len) as u32 + 8;

    // pos1 order over the seeds, carrying the SA-order index (the stage-5 tie-break).
    let mut order: Vec<u32> = (0..seeds.len() as u32).collect();
    order.sort_by_key(|&i| seeds[i as usize].pos1);
    let blocks: Vec<&[u32]> = order.chunks(SEED_PAR_BLOCK).collect();

    let mut sweep = OverlapSweep::new(&e, contigs, disorder);
    // The skips rest on every live candidate having right end >= left start (see
    // `Chain`): right end >= pos1 + seed + mintirdist - 1 - vic - 1 and left start
    // <= pos1 + vic + 1, so that needs seed + mintirdist >= 2 vic + 3 (defaults:
    // 30 >= 29). Other settings run without skipping.
    let skip_dominated = std::env::var_os("TIRVISH_NO_SKIP").is_none()
        && p.seed + p.min_tir_dist >= 2 * p.vicinity + 3
        && p.vicinity < p.seed;
    // Scout pass: seeds whose extensions, capped at 4 bases, do not extend at all
    // ("bare") are computed in full first. Nearly all 100% candidates are bare
    // seeds; their spans let the main pass skip seeds anywhere in the fragment.
    // Which seeds the scout picks affects only speed: the tests are exact.
    let scout = if skip_dominated {
        let bare_live: Vec<LeanPair> = seeds
            .par_iter()
            .enumerate()
            .with_min_len(SEED_PAR_BLOCK)
            .filter_map(|(i, s)| {
                let (s1, e1, s2, e2) = e.contig_bounds(s.contignumber);
                // Not bare if X-drop generation 1 (never pruned) finds two matches
                // in a row on one of its diagonals k = 0, +1, -1 past the boundary
                // mismatch: score (i + j) - 4 > 0. (Which seeds the scout takes
                // only affects speed.)
                let (q1, q2, sl) = (s.pos1 as usize, s.pos2 as usize, s.len as usize);
                let m = |x: usize, y: usize| (e.enc[x] as u32) < ALPHA && e.enc[x] == e.enc[y];
                let cap = 4.min(p.max_tir_len - s.len as u64);
                if cap >= 3 && q1 >= s1 as usize + 3 && q2 >= s2 as usize + 3
                    && ((m(q1 - 2, q2 - 2) && m(q1 - 3, q2 - 3))
                        || (m(q1 - 2, q2 - 1) && m(q1 - 3, q2 - 2))
                        || (m(q1 - 1, q2 - 2) && m(q1 - 2, q2 - 3)))
                {
                    return None;
                }
                let (r1, r2) = (q1 + sl, q2 + sl);
                if cap >= 3 && r1 + 2 < e1 as usize && r2 + 2 < e2 as usize
                    && ((m(r1 + 1, r2 + 1) && m(r1 + 2, r2 + 2))
                        || (m(r1 + 1, r2) && m(r1 + 2, r2 + 1))
                        || (m(r1, r2 + 1) && m(r1 + 1, r2 + 2)))
                {
                    return None;
                }
                let (pos1, pos2, len) = (s.pos1 as u64, s.pos2 as u64, s.len as u64);
                let xl = crate::xdrop::extend_left(&e.twobit, pos1, pos2, s1, s2, cap, &scores, &dist, p.xdrop_belowscore);
                if xl.ivalue | xl.jvalue != 0 {
                    return None;
                }
                let xr = crate::xdrop::extend_right(&e.twobit, pos1, pos2, len, e1, e2, cap, &scores, &dist, p.xdrop_belowscore);
                if xr.ivalue | xr.jvalue != 0 {
                    return None;
                }
                let pair = process_seed(s, &e, &scores, &dist, p, None)?;
                if pair.skip { None } else { Some(LeanPair::from_pair(i as u32, &pair)) }
            })
            .collect();
        if timing { eprintln!("  scout candidates done {:.2}s {}", t0.elapsed().as_secs_f64(), mem_mb()); }
        let mut member = vec![0u64; seeds.len() / 64 + 1];
        let mut spans = Spans::default();
        for c in &bare_live {
            member[c.seed_idx as usize / 64] |= 1 << (c.seed_idx % 64);
            spans.insert(c);
        }
        (Scout { member, done: bare_live }, spans)
    } else {
        (Scout { member: Vec::new(), done: Vec::new() }, Spans::default())
    };
    let (scout, mut spans) = scout;
    let no_spans = Spans::default();
    if timing { eprintln!("  scout done {:.2}s ({} spans, {} scout candidates) {}", t0.elapsed().as_secs_f64(), spans.0.len(), scout.done.len(), mem_mb()); }
    let threads = rayon::current_num_threads().max(1);
    let mut bi = 0;
    while bi < blocks.len() {
        // While every worker has a fragment of its own (batch mode), run this
        // fragment's blocks one at a time: each block then starts from the current
        // sweep state, which the dominated-seed skip relies on. Widen to one block
        // per thread once workers go idle (the batch tail, or a single-file run).
        let busy = crate::ACTIVE_FRAGMENTS.load(std::sync::atomic::Ordering::Relaxed) >= threads;
        let wave = if busy { 1 } else { threads };
        let hi = (bi + wave).min(blocks.len());
        // Process this wave's contiguous blocks in parallel; rayon `collect`
        // preserves block (pos1) order. Each block is serial internally.
        let snapshot = sweep.chain();
        let spans_now = &spans;
        let results: Vec<(Vec<LeanPair>, Option<LeanPair>)> = blocks[bi..hi]
            .par_iter()
            .map(|&blk| {
                let mut live: Vec<LeanPair> = Vec::new();
                let mut p0: Option<LeanPair> = None;
                // Local continuation of the sweep state: the snapshot plus this
                // block's own candidates, folded in key order (see `Chain`).
                let mut chain = snapshot;
                // Eager chain: the snapshot plus this block's candidates folded as
                // they arrive, keeping only those that arrive in key order (any
                // subset folded in key order is a valid Chain). Its folded_below is
                // one past the last folded left start.
                let mut eager = snapshot;
                // This block's spans: the shared ones plus its own candidates.
                let mut local = if skip_dominated { spans_now.clone() } else { Spans::default() };
                let mut pending: std::collections::BinaryHeap<std::cmp::Reverse<(u32, u32, u32, usize)>> =
                    std::collections::BinaryHeap::new();
                for &i in blk.iter() {
                    let s = &seeds[i as usize];
                    if skip_dominated {
                        let below = s.pos1.saturating_sub(disorder);
                        while let Some(&std::cmp::Reverse((l, _, _, k))) = pending.peek() {
                            if l >= below { break; }
                            pending.pop();
                            chain.fold(&live[k]);
                        }
                        chain.folded_below = chain.folded_below.max(below);
                        let (a, b, c, d) = seed_bounds(s, &e, p);
                        let sp = if scout.is_member(i) { &no_spans } else { &local };
                        if chain.dominates(a, b, c, d) || sp.dominates(a, b, d) {
                            stat!(0);
                            continue;
                        }
                        let k = if !chain.active { 1 } else if !chain.perfect { 2 } else { 3 };
                        STATS[k].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    }
                    let member = skip_dominated && scout.is_member(i);
                    let sp = if member { &no_spans } else { &local };
                    // A scout seed's candidate was computed in full already: reuse it.
                    let got = if member {
                        let k = scout.done.binary_search_by_key(&i, |c| c.seed_idx).expect("scout member");
                        Some(scout.done[k])
                    } else {
                        process_seed(s, &e, &scores, &dist, p, if skip_dominated { Some((&chain, &eager, sp)) } else { None })
                            .map(|pair| LeanPair::from_pair(i, &pair)) // seed_idx = SA-order index
                    };
                    if let Some(lean) = got {
                        let beats = match &p0 {
                            None => true,
                            Some(pp) => compare_tirs(&lean, pp).then(i.cmp(&pp.seed_idx)).is_lt(),
                        };
                        if beats {
                            p0 = Some(lean);
                        }
                        if !lean.skip {
                            if skip_dominated {
                                if lean.left_tir_start + 1 >= eager.folded_below {
                                    eager.fold(&lean);
                                    eager.folded_below = lean.left_tir_start + 1;
                                }
                                pending.push(std::cmp::Reverse((lean.left_tir_start, lean.right_transformed_start, i, live.len())));
                                local.insert(&lean);
                            }
                            live.push(lean);
                        }
                    }
                }
                // Sort each block's candidates HERE (in the parallel worker) so the
                // serial drain only merges already-sorted runs (adaptive sort_by ->
                // ~linear) instead of full-sorting the window each time. Keeps the
                // sort work on the parallel phase, restoring CPU utilization.
                live.sort_by(|a, b| compare_tirs(a, b).then(a.seed_idx.cmp(&b.seed_idx)));
                (live, p0)
            })
            .collect();
        // Reassemble in block order; advance the window watermark to the next block's
        // smallest pos1 (every earlier seed is now processed).
        for (k, (live, blk_p0)) in results.into_iter().enumerate() {
            if let Some(pp) = blk_p0 {
                sweep.observe_p0(pp);
            }
            for c in live {
                if skip_dominated {
                    spans.insert(&c);
                }
                sweep.push(c);
            }
            let next = bi + k + 1;
            let watermark = if next < blocks.len() {
                seeds[blocks[next][0] as usize].pos1
            } else {
                u32::MAX
            };
            sweep.drain_to(watermark);
        }
        bi = hi;
    }
    let out = sweep.finish();
    if timing { eprintln!("  stages 2-5 done {:.2}s {}", t0.elapsed().as_secs_f64(), mem_mb()); }
    out
}
