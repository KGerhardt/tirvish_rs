//! Stage-1 validation harness: read a FASTA, build the mirror SA/LCP, run
//! maxpairs + store_seeds, and report the seed count (and optionally dump the
//! seed tuples for tuple-level diff against the gt TIRVISH_TRACE `SEED` lines).
//!
//! Usage: seedcount <fasta> [--dump]
//! Params are gt tirvish's: seed=20, mintirdist=10, maxtirdist=5000, maxtirlen=1000.

use tirvish_rs::encode::{encode, ALPHA};
use tirvish_rs::maxpairs::enumerate_maxpairs;
use tirvish_rs::params;
use tirvish_rs::sa::sa_lcp;
use tirvish_rs::seeds::{store_seed, Seed};


fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = &args[1];
    let dump = args.iter().any(|a| a == "--dump");

    let contigs = tirvish_rs::read_fasta(path);
    let total_bp: usize = contigs.iter().map(|(_, s)| s.len()).sum();
    eprintln!("contigs={} bp={}", contigs.len(), total_bp);

    let e = encode(&contigs);
    let nsuf = e.num_suffixes();
    eprintln!(
        "total_orig={} total_logical={} midpos={} num_contigs={} k={} nsuffixes={}",
        e.total_orig, e.total_logical, e.midpos, e.num_contigs, e.k, nsuf
    );

    let (sa, lcp) = { let (t, k) = e.sa_text(); sa_lcp(&t, k) };
    // ACGT suffixes sort first (codes < sentinels): take the nsuf-length prefix.
    debug_assert!((e.enc[sa[nsuf - 1] as usize] as u32) < ALPHA);
    debug_assert!(nsuf == sa.len() || e.enc[sa[nsuf] as usize] as u32 >= ALPHA);
    let suftab: Vec<u32> = sa[..nsuf].iter().map(|&x| x as u32).collect();
    let lcptab: Vec<u32> = lcp[..nsuf].iter().map(|&x| x as u32).collect();

    let mut seeds: Vec<Seed> = Vec::new();
    enumerate_maxpairs(&suftab, &lcptab, params::SEED, ALPHA, &e.enc, |len, p1, p2| {
        store_seed(
            &mut seeds, len, p1, p2, e.midpos, e.total_logical, e.num_contigs,
            |q| e.seqnum(q), params::MIN_TIR_DIST, params::MAX_TIR_DIST, params::MAX_TIR_LEN,
        );
    });

    println!("SEEDS\t{}", seeds.len());
    if dump {
        let mut s = seeds.clone();
        s.sort_by_key(|x| (x.pos1, x.pos2, x.len));
        for sd in &s {
            println!(
                "SEED\tpos1={}\tpos2={}\tlen={}\tdist={}\tseqnum1={}",
                sd.pos1, sd.pos2, sd.len,
                // distance as store_seed computes it (no longer stored in Seed)
                params::reversepos(e.total_logical, sd.pos2 as u64) + 1 - sd.len as u64 - sd.pos1 as u64,
                sd.contignumber
            );
        }
    }
}
