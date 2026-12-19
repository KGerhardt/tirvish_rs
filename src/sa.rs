//! Suffix array (libsais) + LCP (Kasai) over the integer mirror encoding.
//!
//! libsais builds the SA over `sa_input`. LCP is computed by Kasai over the
//! original (untouched) `sa_input` rather than chaining libsais' PLCP, because
//! the large-alphabet path takes the text by `&mut` and may clobber it. Unique
//! sentinels make every suffix distinct and cap each LCP at the first special,
//! reproducing gt's special-aware LCP. lcp[0] = 0; lcp[r] = lcp(SA[r-1], SA[r]).

use libsais::{suffix_array::AlphabetSize, SuffixArrayConstruction};

/// Returns (suffix_array, lcp) over all `n = sa_input.len()` positions.
pub fn sa_lcp(sa_input: &[i32], k: i32) -> (Vec<i32>, Vec<i32>) {
    let mut text = sa_input.to_vec(); // libsais large-alphabet path mutates text
    let mut c = SuffixArrayConstruction::for_text_mut(&mut text)
        .in_owned_buffer32()
        .single_threaded();
    // SAFETY: k is max(sa_input) + 1 by construction (dense 0..k-1).
    unsafe {
        c = c.with_alphabet_size(AlphabetSize::new(k));
    }
    let res = c.run().expect("libsais suffix array");
    let sa: Vec<i32> = res.suffix_array().to_vec();
    drop(res); // release the &mut text borrow
    let lcp = kasai(sa_input, &sa);
    (sa, lcp)
}

/// Lean SA + LCP for the pipeline: (suftab, lcptab), each cut to the first
/// `nsuf` ranks (the ACGT suffixes; specials sort last). Consumes the libsais
/// text and reuses its buffer for the LCP pass, so the peak is three n-arrays
/// (SA, PLCP, LCP) instead of seven. Equality comes from `enc` (ACGT 0..3,
/// specials = `alpha`): in the unique-sentinel text two positions i != j are
/// equal exactly when both are the same ACGT base, so this is the same LCP.
pub fn suftab_lcptab(mut text: Vec<i32>, enc: &[u8], alpha: u32, k: i32, nsuf: usize) -> (Vec<u32>, Vec<u32>) {
    let n = text.len();
    let sa: Vec<i32> = {
        let mut c = SuffixArrayConstruction::for_text_mut(&mut text)
            .in_owned_buffer32()
            .single_threaded();
        // SAFETY: k is max(text) + 1 by construction (dense 0..k-1).
        unsafe {
            c = c.with_alphabet_size(AlphabetSize::new(k));
        }
        c.run().expect("libsais suffix array").into_vec()
    };
    assert_eq!(sa.len(), n);
    // Phi into the text buffer: phi[sa[r]] = sa[r - 1], phi[sa[0]] = -1; then
    // PLCP in place (phi[i] is read before it is overwritten).
    let phi = &mut text;
    phi[sa[0] as usize] = -1;
    for r in 1..n {
        phi[sa[r] as usize] = sa[r - 1];
    }
    let mut h = 0usize;
    for i in 0..n {
        let j = phi[i];
        if j < 0 {
            phi[i] = 0;
            h = 0;
            continue;
        }
        let j = j as usize;
        while i + h < n && j + h < n && (enc[i + h] as u32) < alpha && enc[i + h] == enc[j + h] {
            h += 1;
        }
        phi[i] = h as i32;
        h = h.saturating_sub(1);
    }
    let mut lcp: Vec<u32> = Vec::with_capacity(nsuf);
    lcp.extend(sa[..nsuf].iter().map(|&s| phi[s as usize] as u32));
    if nsuf > 0 {
        lcp[0] = 0;
    }
    drop(text);
    // SA values are in 0..n < 2^31: reinterpret the i32 buffer as u32 in place.
    let mut sa = std::mem::ManuallyDrop::new(sa);
    // SAFETY: i32 and u32 share size and alignment; every value is non-negative.
    let mut suftab = unsafe { Vec::from_raw_parts(sa.as_mut_ptr() as *mut u32, sa.len(), sa.capacity()) };
    suftab.truncate(nsuf);
    (suftab, lcp)
}

/// Kasai's O(n) LCP. lcp[rank] = lcp(SA[rank-1], SA[rank]); lcp[0] = 0.
fn kasai(text: &[i32], sa: &[i32]) -> Vec<i32> {
    let n = sa.len();
    let mut rank = vec![0i32; n];
    for (i, &s) in sa.iter().enumerate() {
        rank[s as usize] = i as i32;
    }
    let mut lcp = vec![0i32; n];
    let mut h = 0usize;
    for i in 0..n {
        if rank[i] > 0 {
            let j = sa[(rank[i] - 1) as usize] as usize;
            while i + h < n && j + h < n && text[i + h] == text[j + h] {
                h += 1;
            }
            lcp[rank[i] as usize] = h as i32;
            if h > 0 {
                h -= 1;
            }
        } else {
            h = 0;
        }
    }
    lcp
}

#[cfg(test)]
mod tests {
    use super::*;

    // Cross-check libsais SA + Kasai LCP against a brute-force suffix sort on a
    // small integer text with unique sentinels.
    #[test]
    fn sa_lcp_matches_naive() {
        let text: Vec<i32> = vec![0, 1, 2, 3, 0, 1, 2, 3, 4]; // ACGTACGT + sentinel
        let (sa, lcp) = sa_lcp(&text, 5);
        let n = text.len();
        let mut naive: Vec<usize> = (0..n).collect();
        naive.sort_by(|&a, &b| text[a..].cmp(&text[b..]));
        assert_eq!(sa.iter().map(|&x| x as usize).collect::<Vec<_>>(), naive);
        // verify lcp against direct computation
        for r in 1..n {
            let (a, b) = (sa[r - 1] as usize, sa[r] as usize);
            let mut l = 0;
            while a + l < n && b + l < n && text[a + l] == text[b + l] {
                l += 1;
            }
            assert_eq!(lcp[r] as usize, l, "lcp mismatch at rank {r}");
        }
        assert_eq!(lcp[0], 0);
    }

    #[test]
    fn lean_matches_reference() {
        let mut x: u64 = 0x9E3779B97F4A7C15;
        let mut next = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x };
        for round in 0..300 {
            let n = 2 + (next() % 3000) as usize;
            let rich = round % 3 == 0; // repeat-rich texts
            let mut text: Vec<i32> = Vec::with_capacity(n);
            let mut enc: Vec<u8> = Vec::with_capacity(n);
            let mut sentinel = 4i32;
            for i in 0..n {
                let r = next() % 100;
                if r < 3 {
                    text.push(sentinel);
                    sentinel += 1;
                    enc.push(4);
                } else {
                    let c = if rich && i >= 7 { enc[i - 7].min(3) } else { (r % 4) as u8 };
                    let c = if rich && next() % 20 == 0 { (next() % 4) as u8 } else { c };
                    text.push(c as i32);
                    enc.push(c);
                }
            }
            let k = sentinel;
            let nsuf = enc.iter().filter(|&&c| c < 4).count();
            let (sa, lcp) = sa_lcp(&text, k);
            let (st, lt) = suftab_lcptab(text.clone(), &enc, 4, k, nsuf);
            assert_eq!(st.len(), nsuf);
            for r in 0..nsuf {
                assert_eq!(st[r], sa[r] as u32, "sa round {round} rank {r}");
                assert_eq!(lt[r], lcp[r] as u32, "lcp round {round} rank {r}");
            }
        }
    }
}
