//! Stage 3 — TSD search (target site duplication).
//!
//! Verbatim port of gt_tir_search_for_TSDs + gt_tir_store_TSDs + gt_tir_find_best_TSD
//! (tir_stream.c) and the matcher semantics of gt_sarrquerysubstringmatch /
//! gt_querysubstringmatch (esa-mmsearch.c): all LEFT-MAXIMAL exact matches of length
//! >= min_TSD between the left flank (db) and right flank (query), enumerated in
//! (query-offset ascending, then db-suffix SA order). The SA order matters: find_best
//! keeps the FIRST minimal-cost TSD (strict `<`).
//!
//! TSD search runs in FORWARD coordinates and MUTATES left_tir_start and
//! right_transformed_end BEFORE the similarity gate (so arms can shrink below the
//! seed). All flank bases are read from the forward `enc` (specials == ALPHA).

use crate::encode::ALPHA;
const SP: u8 = ALPHA as u8; // the special code as stored in enc
use crate::params::reversepos;
use std::cmp::Ordering;

#[derive(Debug, Clone)]
pub struct TirPair {
    pub pos1: u64,
    pub pos2: u64,
    pub seed_len: u64,
    pub contignumber: u32,
    pub left_tir_start: u64,
    pub left_tir_end: u64,
    pub right_tir_start: u64, // mirror coords
    pub right_tir_end: u64,   // mirror coords
    pub right_transformed_start: u64,
    pub right_transformed_end: u64,
    pub tsd_length: u64,
    pub skip: bool,
    pub similarity: f64,
}

/// One stored TSD (gt: Seed with pos1/offset/len reused as TSD fields).
struct Tsd {
    pos1: u64,   // absolute forward position of the TSD in the left flank
    offset: u64, // (right-flank absolute position) - pos1
    len: u64,
}

/// db-suffix lexicographic order == gt encseq SA order. End-of-string is the
/// separator, which sorts AFTER any base (special code), so a shorter suffix
/// (reaching the end first) sorts later.
fn cmp_suffix(db: &[u8], a: usize, b: usize) -> Ordering {
    let mut m = 0;
    loop {
        let ca = if a + m < db.len() { db[a + m] as u32 } else { u32::MAX };
        let cb = if b + m < db.len() { db[b + m] as u32 } else { u32::MAX };
        if ca != cb {
            return ca.cmp(&cb);
        }
        if a + m >= db.len() {
            return Ordering::Equal; // distinct positions => unreachable
        }
        m += 1;
    }
}

/// gt_querysubstringmatch: left-maximal exact matches (len >= minlen) of db vs
/// query, in (query-offset asc, db-suffix SA order). Stored as gt_tir_store_TSDs.
///
/// Fills the caller-provided `out`/`matches` scratch (cleared on entry) instead
/// of allocating, so the ~4.8M per-seed calls produce no heap churn — eliminating
/// the glibc arena creep that otherwise grows loop RSS over the run. Same pattern
/// as the xdrop/greedyedist thread_local front buffers.
#[cfg_attr(not(test), allow(dead_code))]
fn enumerate_tsds_ref(
    out: &mut Vec<Tsd>,
    matches: &mut Vec<usize>,
    db: &[u8],
    query: &[u8],
    minlen: usize,
    left_start: u64,
    right_start: u64,
) {
    out.clear();
    let (dblen, qlen) = (db.len(), query.len());
    if dblen < minlen || qlen < minlen {
        return;
    }
    for offset in 0..=(qlen - minlen) {
        // db positions whose minlen-prefix equals query[offset..offset+minlen]
        matches.clear();
        matches.extend(
            (0..=dblen - minlen)
                .filter(|&b| (0..minlen).all(|m| db[b + m] < SP && db[b + m] == query[offset + m])),
        );
        matches.sort_by(|&a, &b| cmp_suffix(db, a, b)); // SA order within the interval
        for &dbstart in matches.iter() {
            // left-maximal (gt_mmsearch_isleftmaximal)
            let leftmax = dbstart == 0
                || offset == 0
                || db[dbstart - 1] >= SP
                || db[dbstart - 1] != query[offset - 1];
            if !leftmax {
                continue;
            }
            // extend right (gt_mmsearch_extendright)
            let mut extend = 0usize;
            let (mut dbpos, mut qpos) = (dbstart + minlen, offset + minlen);
            while dbpos < dblen && qpos < qlen {
                if db[dbpos] >= SP || db[dbpos] != query[qpos] {
                    break;
                }
                extend += 1;
                dbpos += 1;
                qpos += 1;
            }
            let matchlen = (minlen + extend) as u64;
            let pos1 = left_start + dbstart as u64;
            let right_abs = right_start + offset as u64;
            out.push(Tsd {
                pos1,
                offset: right_abs - pos1,
                len: matchlen,
            });
        }
    }
}

/// Same output, in the same order, as `enumerate_tsds_ref`. The reference, for
/// each query offset, scans every db start for a minlen-base exact match and
/// sorts the matches by db suffix (SA order). That order does not depend on the
/// offset, and the matches for one offset are exactly the db starts whose first
/// minlen bases equal the query's there (all ACGT), which form one contiguous
/// run of the suffix order. So: sort the candidate db starts (first minlen bases
/// ACGT) once, then each offset walks its run.
fn enumerate_tsds_into(
    out: &mut Vec<Tsd>,
    order: &mut Vec<usize>,
    db: &[u8],
    query: &[u8],
    minlen: usize,
    left_start: u64,
    right_start: u64,
) {
    out.clear();
    let (dblen, qlen) = (db.len(), query.len());
    if dblen < minlen || qlen < minlen {
        return;
    }
    order.clear();
    order.extend((0..=dblen - minlen).filter(|&b| db[b..b + minlen].iter().all(|&c| c < SP)));
    order.sort_by(|&a, &b| cmp_suffix(db, a, b));
    let first = |b: usize| &db[b..b + minlen];
    for offset in 0..=(qlen - minlen) {
        let q = &query[offset..offset + minlen];
        if q.iter().any(|&c| c >= SP) {
            continue;
        }
        // run of `order` whose first minlen codes equal q (sorted, so contiguous)
        let lo = order.partition_point(|&b| first(b) < q);
        for &dbstart in order[lo..].iter() {
            if first(dbstart) != q {
                break;
            }
            let leftmax = dbstart == 0
                || offset == 0
                || db[dbstart - 1] >= SP
                || db[dbstart - 1] != query[offset - 1];
            if !leftmax {
                continue;
            }
            let mut extend = 0usize;
            let (mut dbpos, mut qpos) = (dbstart + minlen, offset + minlen);
            while dbpos < dblen && qpos < qlen {
                if db[dbpos] >= SP || db[dbpos] != query[qpos] {
                    break;
                }
                extend += 1;
                dbpos += 1;
                qpos += 1;
            }
            let pos1 = left_start + dbstart as u64;
            let right_abs = right_start + offset as u64;
            out.push(Tsd { pos1, offset: right_abs - pos1, len: (minlen + extend) as u64 });
        }
    }
}

thread_local! {
    // Per-thread TSD scratch: `out` collects the stored TSDs, `matches` the
    // per-offset db hit list. Reused across the ~4.8M per-seed calls (cleared
    // each call) so stage 3 does zero per-seed heap allocation.
    static TSD_OUT: std::cell::RefCell<Vec<Tsd>> = std::cell::RefCell::new(Vec::new());
    static TSD_MATCHES: std::cell::RefCell<Vec<usize>> = std::cell::RefCell::new(Vec::new());
}

/// gt_tir_find_best_TSD: pick the minimal-cost TSD (strict `<` => first wins),
/// mutate boundaries, set skip flags.
fn find_best_tsd(tsds: &[Tsd], pair: &mut TirPair, min_tsd: u64, max_tsd: u64) {
    let mut new_left_tir_start = pair.left_tir_start;
    let mut new_right_tir_end = pair.right_transformed_end;
    let mut best_cost = u64::MAX;
    let mut optimal_tsd_length = 0u64;

    for tsd in tsds {
        if tsd.len < min_tsd {
            continue;
        }
        let tsd_length = tsd.len;
        if tsd_length < max_tsd {
            let new_cost_left = if tsd.pos1 + tsd_length - 1 < pair.left_tir_start {
                pair.left_tir_start - (tsd.pos1 + tsd_length - 1)
            } else {
                (tsd.pos1 + tsd_length - 1) - pair.left_tir_start
            };
            let new_cost_right = if pair.right_transformed_end < tsd.pos1 + tsd.offset {
                (tsd.pos1 + tsd.offset) - pair.right_transformed_end
            } else {
                pair.right_transformed_end - (tsd.pos1 + tsd.offset)
            };
            let new_cost = new_cost_left + new_cost_right;
            if new_cost < best_cost {
                best_cost = new_cost;
                new_left_tir_start = tsd.pos1 + tsd_length;
                new_right_tir_end = tsd.pos1 + tsd.offset - 1;
                optimal_tsd_length = tsd_length;
            }
        }
    }

    if !tsds.is_empty() {
        pair.left_tir_start = new_left_tir_start;
        pair.right_transformed_end = new_right_tir_end;
        pair.tsd_length = optimal_tsd_length;
    } else {
        pair.skip = true;
    }
    if pair.right_transformed_end <= pair.right_transformed_start {
        pair.skip = true;
    }
    if pair.left_tir_end <= pair.left_tir_start {
        pair.skip = true;
    }
    if pair.tsd_length == 0 {
        pair.skip = true;
    }
}

/// gt_tir_search_for_TSDs: vicinity setup + enumerate + find_best.
#[allow(clippy::too_many_arguments)]
pub fn search_for_tsds(
    pair: &mut TirPair,
    enc: &[u8],
    seq_start_pos1: u64,
    seq_length: u64,
    vicinity: u64,
    min_tsd: u64,
    max_tsd: u64,
) {
    let seq_end_pos2 = seq_start_pos1 + seq_length - 1;

    let start_left = if pair.left_tir_start - seq_start_pos1 < vicinity {
        seq_start_pos1
    } else {
        pair.left_tir_start - vicinity
    };
    let end_left = if pair.left_tir_start + vicinity > pair.left_tir_end {
        pair.left_tir_end
    } else {
        pair.left_tir_start + vicinity
    };

    let start_right = if pair.right_transformed_start > pair.right_transformed_end - vicinity {
        pair.right_transformed_start
    } else {
        pair.right_transformed_end - vicinity
    };
    let end_right = if pair.right_transformed_end + vicinity > seq_end_pos2 {
        seq_end_pos2
    } else {
        pair.right_transformed_end + vicinity
    };

    if min_tsd > 1 {
        let db = &enc[start_left as usize..=end_left as usize];
        let query = &enc[start_right as usize..=end_right as usize];
        TSD_OUT.with(|out| {
            TSD_MATCHES.with(|matches| {
                let mut out = out.borrow_mut();
                let mut matches = matches.borrow_mut();
                enumerate_tsds_into(
                    &mut out, &mut matches, db, query, min_tsd as usize, start_left, start_right,
                );
                find_best_tsd(&out, pair, min_tsd, max_tsd);
            });
        });
    }
}

/// Build the TIR pair from the seed + xdrop, apply gt's length check
/// (tir_stream.c:578-585). Returns None if the seed is dropped by the length
/// check (gt `continue`). `t` = total_logical (for reversepos).
#[allow(clippy::too_many_arguments)]
pub fn build_pair(
    pos1: u64,
    pos2: u64,
    seed_len: u64,
    contignumber: u32,
    li: u64, // xdrop_left.ivalue
    lj: u64, // xdrop_left.jvalue
    ri: u64, // xdrop_right.ivalue
    rj: u64, // xdrop_right.jvalue
    t: u64,
    min_tir_len: u64,
    max_tir_len: u64,
) -> Option<TirPair> {
    let tir_len = (pos1 + seed_len - 1 + ri) - (pos1 - lj + 1);
    if tir_len < min_tir_len || tir_len > max_tir_len {
        return None;
    }
    let left_tir_start = pos1 - li;
    let left_tir_end = pos1 + seed_len - 1 + ri;
    let right_tir_start = pos2 - lj;
    let right_tir_end = pos2 + seed_len - 1 + rj;
    let right_transformed_start = reversepos(t, right_tir_end);
    let right_transformed_end = reversepos(t, right_tir_start);
    Some(TirPair {
        pos1,
        pos2,
        seed_len,
        contignumber,
        left_tir_start,
        left_tir_end,
        right_tir_start,
        right_tir_end,
        right_transformed_start,
        right_transformed_end,
        tsd_length: 0,
        skip: false,
        similarity: 0.0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tsd_enumeration_matches_reference() {
        let st = std::cell::Cell::new(0x7531_9aceu64);
        let next = || { st.set(st.get().wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407)); (st.get() >> 33) as u32 };
        let (mut a, mut b) = (Vec::new(), Vec::new());
        let (mut m1, mut m2) = (Vec::new(), Vec::new());
        let mut total = 0;
        for _ in 0..20000 {
            // short alphabets make many matches; ALPHA is a special
            let alpha = 1 + next() % 4;
            let gen = |n: usize| -> Vec<u8> {
                (0..n).map(|_| if next() % 25 == 0 { SP } else { (next() % alpha) as u8 }).collect()
            };
            let db = gen(next() as usize % 30);
            let q = gen(next() as usize % 30);
            let minlen = 1 + next() as usize % 4;
            enumerate_tsds_ref(&mut a, &mut m1, &db, &q, minlen, 1000, 5000);
            enumerate_tsds_into(&mut b, &mut m2, &db, &q, minlen, 1000, 5000);
            let key = |t: &Tsd| (t.pos1, t.offset, t.len);
            assert_eq!(a.iter().map(key).collect::<Vec<_>>(), b.iter().map(key).collect::<Vec<_>>(), "db {db:?} q {q:?} minlen {minlen}");
            total += a.len();
        }
        assert!(total > 100_000, "{total}");
    }
}
