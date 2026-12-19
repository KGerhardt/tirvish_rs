// Seed-set equality: maxpairs + store_seed vs winseeds. Not part of the release.
use std::time::Instant;
use tirvish_rs::{encode::{encode, ALPHA}, maxpairs::enumerate_maxpairs, params::Params, sa::sa_lcp, seeds::{store_seed, Seed}};
fn main() {
    let p = Params::default();
    for path in std::env::args().skip(1) {
        let contigs = tirvish_rs::read_fasta(&path);
        let e = encode(&contigs);
        let t0 = Instant::now();
        let mut old: Vec<Seed> = Vec::new();
        let (suftab, lcptab);
        {
            let nsuf = e.num_suffixes();
            let (sa, lcp) = { let (t, k) = e.sa_text(); sa_lcp(&t, k) };
            suftab = sa[..nsuf].iter().map(|&x| x as u32).collect::<Vec<u32>>();
            lcptab = lcp[..nsuf].iter().map(|&x| x as u32).collect::<Vec<u32>>();
            enumerate_maxpairs(&suftab, &lcptab, p.seed, ALPHA, &e.enc, |len, p1, p2| {
                store_seed(&mut old, len, p1, p2, e.midpos, e.total_logical, e.num_contigs, |q| e.seqnum(q), p.min_tir_dist, p.max_tir_dist, p.max_tir_len);
            });
        }
        let t1 = Instant::now();
        let mut new = tirvish_rs::winseeds::window_seeds(&e, &p).unwrap();
        let t2 = Instant::now();
        new = tirvish_rs::winseeds::order_like_maxpairs(new, &e, suftab.clone(), lcptab.clone());
        let t3 = Instant::now();
        let first_diff = old.iter().zip(&new).position(|(x, y)| x != y);
        println!("  order: {:.2}s  {}", (t3 - t2).as_secs_f64(), match first_diff { None if old.len() == new.len() => "SAME ORDER".to_string(), d => format!("ORDER DIFFERS at {:?}", d) });
        let key = |s: &Seed| (s.pos1, s.pos2, s.len, s.contignumber);
        let (mut a, mut b): (Vec<_>, Vec<_>) = (old.iter().map(key).collect(), new.iter().map(key).collect());
        a.sort_unstable(); b.sort_unstable();
        let only_old = a.iter().filter(|x| b.binary_search(x).is_err()).count();
        let only_new = b.iter().filter(|x| a.binary_search(x).is_err()).count();
        println!("{}: maxpairs {} seeds {:.2}s | window {} seeds {:.2}s | {} | only old {} only new {}", path.rsplit('/').next().unwrap(),
                 a.len(), (t1 - t0).as_secs_f64(), b.len(), (t2 - t1).as_secs_f64(), if a == b { "IDENTICAL SET" } else { "DIFFERENT" }, only_old, only_new);
    }
}
