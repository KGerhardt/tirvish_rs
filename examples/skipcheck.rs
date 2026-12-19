// Exactness check, not part of the release: the full pipeline with the new stage 1
// and all skips vs the original path (TIRVISH_MAXPAIRS=1 TIRVISH_NO_SKIP=1), on
// random repeat-rich genomes (inverted copies, palindromes, tandem repeats, Ns).
use tirvish_rs::{params::Params, pipeline};
fn genome(st: &mut u64, size: usize) -> Vec<(String, Vec<u8>)> {
    let mut next = || { *st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (*st >> 33) as usize };
    let comp = |b: u8| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => x };
    let nc = 1 + next() % 4;
    (0..nc).map(|ci| {
        let mut s: Vec<u8> = Vec::new();
        let target = size / 2 + next() % size;
        while s.len() < target {
            match next() % 9 {
                0 | 1 => { let n = 5 + next() % 400; for _ in 0..n { s.push(b"ACGT"[next() % 4]); } }
                2 => { let unit: Vec<u8> = (0..1 + next() % 8).map(|_| b"ACGT"[next() % 4]).collect();
                       let n = 10 + next() % 3000;
                       for k in 0..n { let b = if next() % 40 == 0 { b"ACGT"[next() % 4] } else { unit[k % unit.len()] }; s.push(b); } }
                3 | 4 if s.len() > 2000 => { // TIR-like: copy, gap, inverted copy with mutations
                       let l = 20 + next() % 900; let st0 = next() % (s.len() - l);
                       let piece: Vec<u8> = s[st0..st0 + l].to_vec();
                       let tsd: Vec<u8> = (0..2 + next() % 6).map(|_| b"ACGT"[next() % 4]).collect();
                       s.extend(&tsd); s.extend(&piece);
                       for _ in 0..10 + next() % 3000 { s.push(b"ACGT"[next() % 4]); }
                       let mut inv: Vec<u8> = piece.iter().rev().map(|&b| comp(b)).collect();
                       for _ in 0..next() % 8 { let k = next() % inv.len(); inv[k] = b"ACGT"[next() % 4]; }
                       s.extend(inv); s.extend(&tsd); }
                5 => { let half: Vec<u8> = (0..10 + next() % 300).map(|_| b"ACGT"[next() % 4]).collect();
                       s.extend(&half); s.extend(half.iter().rev().map(|&b| comp(b))); }
                6 => { for _ in 0..1 + next() % 20 { s.push(b'N'); } }
                _ => { let n = 1 + next() % 60; for _ in 0..n { s.push(b"ACGT"[next() % 4]); } }
            }
        }
        (format!("c{ci}"), s)
    }).collect()
}
fn main() {
    let rounds: usize = std::env::args().nth(1).map(|x| x.parse().unwrap()).unwrap_or(50);
    let size: usize = std::env::args().nth(2).map(|x| x.parse().unwrap()).unwrap_or(40000);
    let mut st = 0xdead_beef_1234_5678u64;
    let mut p = Params::default();
    if let Some(k) = std::env::args().nth(3) { p.seed = k.parse().unwrap(); }
    let (mut elems, mut bad) = (0usize, 0usize);
    for r in 0..rounds {
        let g = genome(&mut st, size);
        // SKIPCHECK_DUMP=<dir>: also write the genome, to compare release binaries on it
        if let Some(d) = std::env::var_os("SKIPCHECK_DUMP") {
            let mut fa = String::new();
            for (name, seq) in &g { fa += &format!(">{name}\n{}\n", String::from_utf8_lossy(seq)); }
            std::fs::write(std::path::Path::new(&d).join(format!("g{r}.fa")), fa).unwrap();
        }
        std::env::set_var("TIRVISH_MAXPAIRS", "1"); std::env::set_var("TIRVISH_NO_SKIP", "1");
        let old = format!("{:?}", pipeline::run(&g, &p));
        std::env::remove_var("TIRVISH_MAXPAIRS"); std::env::remove_var("TIRVISH_NO_SKIP");
        let out = pipeline::run(&g, &p);
        elems += out.len();
        if format!("{:?}", out) != old { bad += 1; eprintln!("round {r}: DIFFERENT"); }
    }
    println!("seed {}: {rounds} genomes,", p.seed); println!("  {rounds} genomes, {elems} elements, {bad} different");
}
