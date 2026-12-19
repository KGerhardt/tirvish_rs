// eval_xdrop vs eval_xdrop_ref on every seed's left and right extension, plus
// random sequence pairs with extension limits of every size. Not part of the release.
use std::time::Instant;
use tirvish_rs::{encode::encode, params::Params, xdrop::*};
fn main() {
    let p = Params::default();
    let scores = ArbitraryScores { mat: p.xdrop_mat, mis: p.xdrop_mis, ins: p.xdrop_ins, del: p.xdrop_del };
    let dist = calc_distances(&scores);
    for path in std::env::args().skip(1) {
        let contigs = tirvish_rs::read_fasta(&path);
        let e = encode(&contigs);
        let seeds = tirvish_rs::winseeds::window_seeds(&e, &p).unwrap();
        let mut calls: Vec<(bool, usize, usize, usize)> = Vec::new();
        for s in &seeds {
            let (s1, e1, s2, e2) = e.contig_bounds(s.contignumber);
            let (pos1, pos2, len) = (s.pos1 as u64, s.pos2 as u64, s.len as u64);
            let alilen = p.max_tir_len - len;
            if alilen != 0 && pos1 > s1 && pos2 > s2 {
                let l = alilen.min(pos1 - s1).min(pos2 - s2);
                calls.push((false, l as usize, (pos1 - 1) as usize, (pos2 - 1) as usize));
            }
            if alilen != 0 && pos1 + len < e1 && pos2 + len < e2 {
                let l = alilen.min(e1 - (pos1 + len)).min(e2 - (pos2 + len));
                calls.push((true, l as usize, (pos1 + len) as usize, (pos2 + len) as usize));
            }
        }
        if std::env::var_os("NEWONLY").is_some() {
            let t = Instant::now();
            for &(f, l, u, v) in &calls { std::hint::black_box(eval_xdrop(f, l, l, &e.twobit, u, v, p.xdrop_belowscore, &scores, &dist)); }

            println!("{} calls {:.2}s", calls.len(), t.elapsed().as_secs_f64());
            return;
        }
        let t0 = Instant::now();
        let a: Vec<XdropBest> = calls.iter().map(|&(f, l, u, v)| eval_xdrop_ref(f, l, l, &e.twobit, u, v, p.xdrop_belowscore, &scores, &dist)).collect();
        let t1 = Instant::now();
        let b: Vec<XdropBest> = calls.iter().map(|&(f, l, u, v)| eval_xdrop(f, l, l, &e.twobit, u, v, p.xdrop_belowscore, &scores, &dist)).collect();
        let t2 = Instant::now();
        let diff = a.iter().zip(&b).filter(|(x, y)| x != y).count();
        println!("{}: {} calls, ref {:.2}s, new {:.2}s, {} different", path.rsplit('/').next().unwrap(), calls.len(), (t1 - t0).as_secs_f64(), (t2 - t1).as_secs_f64(), diff);
        if let Some(k) = a.iter().zip(&b).position(|(x, y)| x != y) { println!("  first: {:?} ref {:?} new {:?}", calls[k], a[k], b[k]); }
    }
    // random pairs: repeat-rich text, all start points and limits, various X
    let mut st = 0x5eed_u64;
    let mut next = || { st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (st >> 33) as usize };
    let (mut n, mut bad) = (0usize, 0usize);
    for _ in 0..300 {
        let mut seq: Vec<u8> = Vec::new();
        while seq.len() < 3000 {
            match next() % 4 {
                0 => for _ in 0..50 + next() % 200 { seq.push(b"ACGT"[next() % 4]) },
                1 => { let u: Vec<u8> = (0..1 + next() % 6).map(|_| b"ACGT"[next() % 4]).collect();
                       for k in 0..100 + next() % 600 { seq.push(if next() % 15 == 0 { b"ACGT"[next() % 4] } else { u[k % u.len()] }) } }
                2 => { let l = (seq.len()).min(300); if l > 10 { let st0 = next() % (seq.len() - l + 1); let c: Vec<u8> = seq[st0..st0 + l].iter().map(|&b| if next() % 10 == 0 { b"ACGT"[next() % 4] } else { b }).collect(); seq.extend(c); } }
                _ => if next() % 5 == 0 { seq.push(b'N') } else { seq.push(b"ACGT"[next() % 4]) },
            }
        }
        let e = encode(&[("x".to_string(), seq.clone())]);
        let mid = e.midpos as usize;
        for _ in 0..200 {
            let fwd = next() % 2 == 0;
            let xb = [5i64, 1, 3, 10, 20][next() % 5];
            let (u, v, l);
            if fwd {
                u = next() % (mid - 10); v = next() % (mid - 10);
                l = 1 + next() % (mid - u.max(v));
            } else {
                u = 10 + next() % (mid - 10); v = 10 + next() % (mid - 10);
                l = 1 + next() % (u.min(v) + 1);
            }
            let a = eval_xdrop_ref(fwd, l, l, &e.twobit, u, v, xb, &scores, &dist);
            let b = eval_xdrop(fwd, l, l, &e.twobit, u, v, xb, &scores, &dist);
            n += 1;
            if a != b { bad += 1; if bad < 4 { println!("  random diff fwd={fwd} l={l} u={u} v={v} xb={xb}: {:?} vs {:?}", a, b); } }
        }
    }
    println!("random: {n} calls, {bad} different");
}
