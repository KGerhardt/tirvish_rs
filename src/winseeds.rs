//! Stage 1 by windowed k-mer matching: the same seeds as maxpairs + store_seed,
//! without enumerating every maximal pair of the mirrored text.
//!
//! A seed is a maximal pair (len, pos1, pos2) of the mirrored text with pos1 in
//! the forward half, pos2 in the mirror half, len >= seed, and the arm distance
//! d = reversepos(pos2) - len + 1 - pos1 in [mintirdist, maxtirdist]. Writing
//! x = reversepos(pos2) (the forward coordinate of pos2), d in range means
//! x - pos1 = d + len - 1 is in [seed + mintirdist - 1, maxtirlen + maxtirdist - 1]
//! for every seed that store_seed can keep (len <= maxtirlen). So:
//!   1. list (k-mer, pos1) over the forward half and (k-mer, x) over the mirror
//!      half, k = seed, k-mers of ACGT only (specials are unique symbols in gt);
//!   2. sort both; within each k-mer, pair pos1 with the x inside the window;
//!   3. keep a hit iff it is left-maximal: pos1 and pos2 start a maximal pair
//!      exactly when the bases before them differ or either is special;
//!   4. len = the exact-match length from (pos1, pos2) (right-maximal by
//!      definition), then store_seed's own filters decide.
//! Every maximal pair with those properties is found exactly once: its first
//! k-mer is a hit inside the window, and only that hit is left-maximal.
//! The result is the seed SET; ordering is the caller's business.

use crate::encode::{Encoded, ALPHA};
use crate::params::{reversepos, Params};
use crate::seeds::{store_seed, Seed};

#[cfg(test)]
thread_local!(static FORCE_WIDE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });
#[cfg(test)]
fn force_wide() -> bool { FORCE_WIDE.with(|f| f.get()) }
#[cfg(not(test))]
#[inline(always)]
fn force_wide() -> bool { false }

/// Seeds by window search. Returns None if seed > 32 (k-mers do not fit a u64);
/// callers then use the maxpairs path.
pub fn window_seeds(e: &Encoded, p: &Params) -> Option<Vec<Seed>> {
    let k = p.seed as usize;
    if k == 0 || k > 32 {
        return None;
    }
    let t = e.total_logical;
    let mid = e.midpos as usize;
    let enc = &e.enc;
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    // forward half [0, mid) and mirror half (mid, t)
    fn kmers<T>(enc: &[u8], k: usize, mask: u64, range: std::ops::Range<usize>,
                item: impl Fn(u64, usize) -> T) -> Vec<T> {
        let mut out = Vec::with_capacity(range.len());
        let (mut h, mut run) = (0u64, 0usize);
        for i in range {
            let c = enc[i];
            if (c as u32) < ALPHA {
                h = ((h << 2) | c as u64) & mask;
                run += 1;
            } else {
                run = 0;
            }
            if run >= k {
                out.push(item(h, i + 1 - k));
            }
        }
        out
    }
    let lo = p.seed + p.min_tir_dist - 1;
    let hi = p.max_tir_len + p.max_tir_dist - 1;
    let mut seeds = Vec::new();
    let mut emit = |pos1: u64, rpos: u64| {
        let pos2 = reversepos(t, rpos);
        // left-maximal (a special before either start counts as different)
        if pos1 > 0 {
            let (c1, c2) = (enc[pos1 as usize - 1], enc[pos2 as usize - 1]);
            if (c1 as u32) < ALPHA && (c2 as u32) < ALPHA && c1 == c2 { return; }
        }
        let len = e.twobit.lce(true, pos1 as usize, pos2 as usize, (t - pos2) as usize) as u64;
        store_seed(&mut seeds, len, pos1, pos2, e.midpos, t, e.num_contigs, |q| e.seqnum(q),
                   p.min_tir_dist, p.max_tir_dist, p.max_tir_len);
    };
    // k-mer and position packed in one u64 (8 B per entry, not 16) when they fit;
    // sorting the packed word sorts by (k-mer, position), as the pairs would.
    let shift = 64 - t.leading_zeros(); // bits for any position < t
    if 2 * k as u32 + shift <= 64 && !force_wide() {
        let mut fw = kmers(enc, k, mask, 0..mid, |h, s| (h << shift) | s as u64);
        fw.sort_unstable();
        let mut mr = kmers(enc, k, mask, mid + 1..t as usize, |h, s| (h << shift) | reversepos(t, s as u64));
        mr.sort_unstable();
        let low = (1u64 << shift) - 1;
        pair_groups(&fw, &mr, |x| x >> shift, |x| x & low, lo, hi, &mut emit);
    } else {
        let mut fw = kmers(enc, k, mask, 0..mid, |h, s| (h, s as u64));
        fw.sort_unstable();
        let mut mr = kmers(enc, k, mask, mid + 1..t as usize, |h, s| (h, reversepos(t, s as u64)));
        mr.sort_unstable();
        pair_groups(&fw, &mr, |x| x.0, |x| x.1, lo, hi, &mut emit);
    }
    seeds.shrink_to_fit(); // drop the doubling slack before the SA is built
    Some(seeds)
}

/// Walk equal k-mer groups of the sorted forward and mirror lists and emit
/// (pos1, mirror key) for every mirror occurrence with key - pos1 in [lo, hi].
fn pair_groups<T: Copy>(fw: &[T], mr: &[T], key: impl Fn(T) -> u64, pos: impl Fn(T) -> u64,
                        lo: u64, hi: u64, emit: &mut impl FnMut(u64, u64)) {
    let (mut i, mut j) = (0usize, 0usize);
    while i < fw.len() && j < mr.len() {
        let (a, b) = (key(fw[i]), key(mr[j]));
        if a < b { i += 1; continue; }
        if a > b { j += 1; continue; }
        let (mut ie, mut je) = (i, j);
        while ie < fw.len() && key(fw[ie]) == a { ie += 1; }
        while je < mr.len() && key(mr[je]) == a { je += 1; }
        let grp = &mr[j..je];
        let mut w = 0usize;
        for &f in &fw[i..ie] {
            let pos1 = pos(f);
            while w < grp.len() && pos(grp[w]) < pos1 + lo { w += 1; }
            let mut x = w;
            while x < grp.len() && pos(grp[x]) <= pos1 + hi {
                emit(pos1, pos(grp[x]));
                x += 1;
            }
        }
        i = ie;
        j = je;
    }
}

/// Put window seeds in maxpairs' emission order (the stage-5 tie-break).
///
/// enumerate_maxpairs emits pair (u, v), SA ranks ru < rv, lcp L, at the edge
/// event that attaches the child of the L-interval containing rv to that
/// interval. The event happens in the scan step idx = that child's right
/// boundary rb (for a leaf child, rb = rv); in one step the leaf edge comes
/// first, then the closing intervals bottom-up, i.e. fathers of decreasing lcp.
/// So events are ordered by (rb ascending, L descending). Inside an event, the
/// father lists (earlier leaves) and the son lists are walked in this order
/// (processleafedge / processbranchingedge, lists in SA-rank order):
///   father char cu in 0..4: { son char cv != cu: u by rank, v by rank },
///                           { son special-char leaves v by rank: u by rank }
///   father special-char leaves u by rank: { son char cv: v by rank },
///                                         { son special-char leaves v by rank }
/// A leaf event is the same walk with a one-leaf son. `left char` is the base
/// before the suffix; position 0 and specials are "special" (unique) chars.
pub fn order_like_maxpairs(mut seeds: Vec<Seed>, e: &Encoded, suftab: Vec<u32>, lcptab: Vec<u32>) -> Vec<Seed> {
    // Each array is dropped as soon as it is done: SA -> rank, LCP -> events.
    let n = suftab.len();
    let mut rank = vec![u32::MAX; e.enc.len()];
    for (r, &s) in suftab.iter().enumerate() {
        rank[s as usize] = r as u32;
    }
    drop(suftab);
    // event = (rb ascending, L descending), packed; rb = next index j > rv with
    // lcptab[j] <= L, minus 1, found via block minima (64 and 4096)
    let mut events: Vec<(u64, u32)> = {
        const B1: usize = 64;
        const B2: usize = 4096;
        let m1: Vec<u32> = lcptab.chunks(B1).map(|c| *c.iter().min().unwrap()).collect();
        let m2: Vec<u32> = lcptab.chunks(B2).map(|c| *c.iter().min().unwrap()).collect();
        let next_le = |i: usize, l: u32| -> usize {
            let mut j = i + 1;
            loop {
                if j >= n { return n; }
                if j % B2 == 0 && m2[j / B2] > l { j += B2; continue; }
                if j % B1 == 0 && m1[j / B1] > l { j += B1; continue; }
                if lcptab[j] <= l { return j; }
                j += 1;
            }
        };
        seeds.iter().enumerate().map(|(i, s)| {
            let rv = rank[s.pos1 as usize].max(rank[s.pos2 as usize]) as usize;
            let rb = (next_le(rv, s.len) - 1) as u64;
            ((rb << 32) | (u32::MAX as u64 - s.len as u64), i as u32)
        }).collect()
    };
    drop(lcptab);
    // Within an event: the walk order, computed only when events tie.
    let lchar = |pos: u64| -> u32 { if pos == 0 { ALPHA } else { (e.enc[pos as usize - 1] as u32).min(ALPHA) } };
    let walk = |s: &Seed| -> (u64, u64) {
        let (r1, r2) = (rank[s.pos1 as usize] as u64, rank[s.pos2 as usize] as u64);
        let (ru, rv, pu, pv) = if r1 < r2 { (r1, r2, s.pos1 as u64, s.pos2 as u64) } else { (r2, r1, s.pos2 as u64, s.pos1 as u64) };
        let (cu, cv) = (lchar(pu) as u64, lchar(pv) as u64);
        // packed: ranks < 2^31
        if cu < ALPHA as u64 {
            if cv < ALPHA as u64 { ((cu << 4) | cv, (ru << 32) | rv) } else { ((cu << 4) | 8, (rv << 32) | ru) }
        } else {
            if cv < ALPHA as u64 { ((4 << 4) | (ru << 8) | cv, rv) } else { ((4 << 4) | (ru << 8) | 8, rv) }
        }
    };
    events.sort_unstable();
    // Order each run of tied events by the walk, keys computed once per seed.
    let mut run: Vec<((u64, u64), u32)> = Vec::new();
    let mut a = 0;
    while a < events.len() {
        let mut b = a + 1;
        while b < events.len() && events[b].0 == events[a].0 { b += 1; }
        if b - a > 1 {
            run.clear();
            run.extend(events[a..b].iter().map(|x| (walk(&seeds[x.1 as usize]), x.1)));
            run.sort_unstable();
            for (dst, r) in events[a..b].iter_mut().zip(&run) { dst.1 = r.1; }
        }
        a = b;
    }
    drop(run);
    drop(rank);
    let mut idx: Vec<u32> = events.iter().map(|x| x.1).collect();
    drop(events);
    // seeds[j] <- old seeds[idx[j]], in place by cycles (idx[j] = MAX once placed)
    for j in 0..idx.len() {
        if idx[j] == u32::MAX { continue; }
        let tmp = seeds[j];
        let mut k = j;
        loop {
            let src = idx[k] as usize;
            idx[k] = u32::MAX;
            if src == j { seeds[k] = tmp; break; }
            seeds[k] = seeds[src];
            k = src;
        }
    }
    seeds
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::encode::encode;
    use crate::maxpairs::enumerate_maxpairs;
    use crate::sa::sa_lcp;

    fn old_seeds(e: &Encoded, p: &Params) -> (Vec<Seed>, Vec<u32>, Vec<u32>) {
        let nsuf = e.num_suffixes();
        let (sa, lcp) = { let (t, k) = e.sa_text(); sa_lcp(&t, k) };
        let suftab: Vec<u32> = sa[..nsuf].iter().map(|&x| x as u32).collect();
        let lcptab: Vec<u32> = lcp[..nsuf].iter().map(|&x| x as u32).collect();
        let mut v = Vec::new();
        enumerate_maxpairs(&suftab, &lcptab, p.seed, ALPHA, &e.enc, |len, p1, p2| {
            store_seed(&mut v, len, p1, p2, e.midpos, e.total_logical, e.num_contigs, |q| e.seqnum(q),
                       p.min_tir_dist, p.max_tir_dist, p.max_tir_len);
        });
        (v, suftab, lcptab)
    }

    /// Random multi-contig genomes built from repeat-rich pieces: simple repeats,
    /// inverted copies (near and far), exact palindromes, N runs, short contigs.
    fn genome(st: &mut u64) -> Vec<(String, Vec<u8>)> {
        let mut next = || { *st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (*st >> 33) as usize };
        let comp = |b: u8| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => x };
        let nc = 1 + next() % 5;
        (0..nc).map(|ci| {
            let mut s: Vec<u8> = Vec::new();
            let target = 50 + next() % 6000;
            while s.len() < target {
                match next() % 7 {
                    0 => { let n = 5 + next() % 200; for _ in 0..n { s.push(b"ACGT"[next() % 4]); } }
                    1 => { let unit: Vec<u8> = (0..1 + next() % 6).map(|_| b"ACGT"[next() % 4]).collect();
                           for k in 0..(10 + next() % 120) { s.push(unit[k % unit.len()]); } }
                    2 | 3 if s.len() > 80 => { // inverted copy of an earlier piece, with a few mutations
                           let l = 15 + next() % 60; let st0 = next() % (s.len() - l);
                           let mut piece: Vec<u8> = s[st0..st0 + l].iter().rev().map(|&b| comp(b)).collect();
                           for _ in 0..next() % 3 { let k = next() % piece.len(); piece[k] = b"ACGT"[next() % 4]; }
                           s.extend(piece); }
                    4 => { let half: Vec<u8> = (0..10 + next() % 40).map(|_| b"ACGT"[next() % 4]).collect();
                           s.extend(&half); s.extend(half.iter().rev().map(|&b| comp(b))); } // exact palindrome
                    5 => { for _ in 0..1 + next() % 8 { s.push(b'N'); } }
                    _ => { let n = 1 + next() % 30; for _ in 0..n { s.push(b"ACGT"[next() % 4]); } }
                }
            }
            (format!("c{ci}"), s)
        }).collect()
    }

    #[test]
    fn same_seeds_same_order_as_maxpairs() {
        let mut st = 0x1234_5678_9abc_def0u64;
        let mut total = 0usize;
        for round in 0..600 {
            let g = genome(&mut st);
            let e = encode(&g);
            let mut p = Params::default();
            // vary the seed length and the distance window
            p.seed = [20, 12, 16, 25][round % 4];
            if round % 3 == 0 { p.max_tir_dist = 300; p.max_tir_len = 60; }
            let (old, suftab, lcptab) = old_seeds(&e, &p);
            FORCE_WIDE.with(|f| f.set(round % 2 == 1)); // odd rounds: unpacked lists
            let mut new = window_seeds(&e, &p).unwrap();
            new = order_like_maxpairs(new, &e, suftab.clone(), lcptab.clone());
            assert_eq!(old, new, "round {round}");
            total += old.len();
        }
        assert!(total > 10_000, "test genomes too poor in seeds: {total}");
    }
}
