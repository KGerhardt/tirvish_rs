//! Stage 2+3 validation: per surviving seed, run xdrop -> length check -> TSD,
//! and (for non-skipped pairs) dump the post-TSD boundaries + tsd length. Compare
//! against gt's TIRVISH_TRACE PAIR lines (lts/lte/rts/rte/rtts/rtte/tsd).
//! Usage: tsdcheck <fasta>

use tirvish_rs::encode::{encode, ALPHA};
use tirvish_rs::maxpairs::enumerate_maxpairs;
use tirvish_rs::params;
use tirvish_rs::sa::sa_lcp;
use tirvish_rs::seeds::{store_seed, Seed};
use tirvish_rs::tsd::{build_pair, search_for_tsds};
use tirvish_rs::xdrop::{calc_distances, extend_seed, ArbitraryScores};


fn main() {
    let path = std::env::args().nth(1).expect("usage: tsdcheck <fasta>");
    let contigs = tirvish_rs::read_fasta(&path);
    let e = encode(&contigs);
    let nsuf = e.num_suffixes();
    let (sa, lcp) = { let (t, k) = e.sa_text(); sa_lcp(&t, k) };
    let suftab: Vec<u32> = sa[..nsuf].iter().map(|&x| x as u32).collect();
    let lcptab: Vec<u32> = lcp[..nsuf].iter().map(|&x| x as u32).collect();

    let mut seeds: Vec<Seed> = Vec::new();
    enumerate_maxpairs(&suftab, &lcptab, params::SEED, ALPHA, &e.enc, |len, p1, p2| {
        store_seed(
            &mut seeds, len, p1, p2, e.midpos, e.total_logical, e.num_contigs,
            |q| e.seqnum(q), params::MIN_TIR_DIST, params::MAX_TIR_DIST, params::MAX_TIR_LEN,
        );
    });

    let scores = ArbitraryScores {
        mat: params::XDROP_MAT, mis: params::XDROP_MIS,
        ins: params::XDROP_INS, del: params::XDROP_DEL,
    };
    let dist = calc_distances(&scores);

    let mut out = String::new();
    let mut kept = 0usize;
    for s in &seeds {
        let (s1, e1, s2, e2) = e.contig_bounds(s.contignumber);
        let alilen = params::MAX_TIR_LEN - s.len as u64;
        let (xl, xr) = extend_seed(
            &e.twobit, s.pos1 as u64, s.pos2 as u64, s.len as u64, s1, e1, s2, e2, alilen, &scores, &dist,
            params::XDROP_BELOWSCORE,
        );
        let pair = build_pair(
            s.pos1 as u64, s.pos2 as u64, s.len as u64, s.contignumber, xl.ivalue, xl.jvalue, xr.ivalue, xr.jvalue,
            e.total_logical, params::MIN_TIR_LEN, params::MAX_TIR_LEN,
        );
        let mut pair = match pair {
            Some(p) => p,
            None => continue, // gt length-check `continue`
        };
        // gt: seqstartpos/seqlength of the FORWARD contig (contignumber).
        let seq_start = e.fwd_seqstart[s.contignumber as usize];
        let seq_len = e.fwd_seqlen[s.contignumber as usize];
        search_for_tsds(
            &mut pair, &e.enc, seq_start, seq_len, params::VICINITY,
            params::MIN_TSD_LEN, params::MAX_TSD_LEN,
        );
        // gt post-TSD coord check (tir_stream.c:608-613)
        if !pair.skip
            && (pair.left_tir_end <= pair.left_tir_start
                || pair.right_tir_end <= pair.right_tir_start)
        {
            pair.skip = true;
        }
        if pair.skip {
            continue;
        }
        kept += 1;
        out.push_str(&format!(
            "P\tp1={}\tp2={}\tslen={}\tlts={}\tlte={}\trts={}\trte={}\trtts={}\trtte={}\ttsd={}\n",
            s.pos1 as u64, s.pos2 as u64, s.len as u64,
            pair.left_tir_start, pair.left_tir_end, pair.right_tir_start, pair.right_tir_end,
            pair.right_transformed_start, pair.right_transformed_end, pair.tsd_length,
        ));
    }
    print!("{out}");
    eprintln!("kept (non-skipped) pairs: {kept}");
}
