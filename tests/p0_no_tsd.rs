//! Regression: a seed whose candidate has no TSD is never emitted, but it still
//! counts for p0 (gt's pairs[0], which seeds the first stage-5 cluster), so it may
//! be skipped only once a known candidate sorts before it. Skipping it anyway
//! changed one call near the start of 14 of 251,538 VGP chunks. The fixtures are
//! the first 6 kbp of two of those chunks (ENA OX465166, RefSeq NC_043992 at
//! 28,269,810); the expected output is tirvish-rs v0.1.1's, with TIR-Learner's
//! options (the defaults).

use tirvish_rs::params::Params;
use tirvish_rs::pipeline::{elements_tsv, run};

fn check(name: &str) {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/");
    let contigs = tirvish_rs::read_fasta(&format!("{dir}{name}.fa"));
    let expected = std::fs::read_to_string(format!("{dir}{name}.expected.tsv")).unwrap();
    let mut els = run(&contigs, &Params::default());
    assert_eq!(elements_tsv(&mut els), expected, "{name}");
}

#[test]
fn first_candidate_without_tsd_1() { check("p0_no_tsd_1"); }

#[test]
fn first_candidate_without_tsd_2() { check("p0_no_tsd_2"); }
