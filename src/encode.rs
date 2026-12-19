//! Build gt's `-mirrored` encseq layout for SA construction + maxpairs.
//!
//! Layout (from genometools encseq.c:264 and tir_stream.c:1049-1051), for a
//! forward text F of length L (= concatenated contigs, internal separators
//! between them):
//!   positions [0, L)        = forward F
//!   position  L             = middle separator
//!   positions [L+1, 2L+1)   = reverse complement of F
//! so a mirror position p holds complement(F[2L - p]); total_logical = 2L+1;
//! midpos = (2L+1-1)/2 = L. A maximal exact repeat with pos1 in the forward
//! half and pos2 in the mirror half is an inverted repeat in F.
//!
//! `enc` (u32): ACGT = 0..3, any special = ALPHA(4). The libsais text is made
//! from it only when the SA is built (`sa_text`): ACGT = 0..3, and EVERY special
//! (separator, wildcard/N, middle separator, their mirror images) gets a UNIQUE
//! integer >= 4 in position order, so the suffix-array LCP caps at the first
//! special and special-starting suffixes sort after all ACGT suffixes.
//! Contig numbers come from `seqnum` (a binary search), not a per-position table.

pub const ALPHA: u32 = 4; // DNA alphabet size (gt: gt_alphabet_num_of_chars == 4)

/// ACGT -> 0..3 (case-insensitive); anything else -> None (a special).
#[inline]
pub fn code(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

pub struct Encoded {
    pub enc: Vec<u8>,         // ACGT 0..3, special == ALPHA (one byte per position)
    pub k: i32,               // alphabet size for libsais (max symbol + 1)
    pub total_orig: u64,      // L (forward length incl. internal separators)
    pub total_logical: u64,   // T = 2L + 1
    pub midpos: u64,          // (T-1)/2 == L
    pub num_contigs: u64,     // mirrored count = 2 * input contigs
    pub fwd_seqstart: Vec<u64>, // forward contig start positions (len = input contigs)
    pub fwd_seqlen: Vec<u64>,   // forward contig lengths
    pub twobit: crate::twobit::TwoBit, // 2-bit packed mirror genome for SWAR LCE
}

impl Encoded {
    /// gt's seqstart1/seqend1/seqstart2/seqend2 for the forward contig `seqnum1`
    /// (tir_stream.c:493-498). seqend* are exclusive ends.
    pub fn contig_bounds(&self, seqnum1: u32) -> (u64, u64, u64, u64) {
        let seqstart1 = self.fwd_seqstart[seqnum1 as usize];
        let seqend1 = seqstart1 + self.fwd_seqlen[seqnum1 as usize];
        let seqstart2 = crate::params::reversepos(self.total_logical, seqend1);
        let seqend2 = crate::params::reversepos(self.total_logical, seqstart1);
        (seqstart1, seqend1, seqstart2, seqend2)
    }
}

impl Encoded {
    /// The libsais text (see the module doc) and its alphabet size `k`.
    pub fn sa_text(&self) -> (Vec<i32>, i32) {
        let mut next = ALPHA as i32;
        let text = self.enc.iter().map(|&c| {
            if (c as u32) < ALPHA { c as i32 } else { next += 1; next - 1 }
        }).collect();
        debug_assert_eq!(next, self.k);
        (text, self.k)
    }

    /// Mirrored contig number of a position: forward contig i is i, its mirror
    /// image is num_contigs - 1 - i; separators (internal and middle, and their
    /// images) are u32::MAX. Wildcards belong to their contig.
    pub fn seqnum(&self, pos: u64) -> u32 {
        let fwd = |q: u64| -> u32 {
            // last contig starting at or before q
            let i = self.fwd_seqstart.partition_point(|&st| st <= q);
            if i == 0 { return u32::MAX; }
            let i = i - 1;
            if q < self.fwd_seqstart[i] + self.fwd_seqlen[i] { i as u32 } else { u32::MAX }
        };
        if pos < self.midpos {
            fwd(pos)
        } else if pos == self.midpos {
            u32::MAX
        } else {
            match fwd(crate::params::reversepos(self.total_logical, pos)) {
                u32::MAX => u32::MAX,
                s => (self.num_contigs - 1 - s as u64) as u32,
            }
        }
    }

    /// Number of non-special (ACGT) suffixes = the suftab/lcptab prefix length.
    pub fn num_suffixes(&self) -> usize {
        self.enc.iter().filter(|&&c| (c as u32) < ALPHA).count()
    }
}

pub fn encode(contigs: &[(String, Vec<u8>)]) -> Encoded {
    let n = contigs.len() as u64;
    let mut enc: Vec<u8> = Vec::new();
    let mut fwd_seqstart: Vec<u64> = Vec::new();
    let mut fwd_seqlen: Vec<u64> = Vec::new();
    let mut next_sentinel: i32 = ALPHA as i32;

    // ---- forward half: contigs joined by unique-sentinel separators ----
    for (ci, (_, seq)) in contigs.iter().enumerate() {
        if ci > 0 {
            next_sentinel += 1;
            enc.push(ALPHA as u8);
        }
        fwd_seqstart.push(enc.len() as u64);
        fwd_seqlen.push(seq.len() as u64);
        for &b in seq {
            match code(b) {
                Some(c) => {
                    enc.push(c as u8);
                }
                None => {
                    next_sentinel += 1;
                    enc.push(ALPHA as u8);
                }
            }
        }
    }
    let total_orig = enc.len() as u64;

    // ---- middle separator ----
    next_sentinel += 1;
    enc.push(ALPHA as u8);

    // ---- mirror half: reverse complement of the forward half ----
    for p in (0..total_orig as usize).rev() {
        let e = enc[p];
        if (e as u32) < ALPHA {
            let comp = 3 - e; // A<->T, C<->G via code complement
            enc.push(comp);
        } else {
            next_sentinel += 1;
            enc.push(ALPHA as u8);
        }
    }

    let total_logical = enc.len() as u64;
    let midpos = (total_logical - 1) / 2;
    let twobit = crate::twobit::TwoBit::from_enc(&enc, ALPHA);
    Encoded {
        enc,
        k: next_sentinel,
        total_orig,
        total_logical,
        midpos,
        num_contigs: 2 * n,
        fwd_seqstart,
        fwd_seqlen,
        twobit,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // seqnum() and sa_text() against the per-position table and the libsais
    // text as encode() used to build them.
    #[test]
    fn seqnum_and_sa_text_match_tables() {
        let mut x: u64 = 0x2545F4914F6CDD1D;
        let mut next = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x as usize };
        for _ in 0..300 {
            let contigs: Vec<(String, Vec<u8>)> = (0..1 + next() % 6).map(|i| {
                let n = next() % 200; // empty contigs too
                (format!("c{i}"), (0..n).map(|_| b"ACGTACGTNn"[next() % 10]).collect())
            }).collect();
            let e = encode(&contigs);
            let n = contigs.len() as u64;
            let (mut table, mut text) = (Vec::new(), Vec::new());
            let mut sentinel = ALPHA as i32;
            for (ci, (_, seq)) in contigs.iter().enumerate() {
                if ci > 0 { table.push(u32::MAX); text.push(sentinel); sentinel += 1; }
                for &b in seq {
                    table.push(ci as u32);
                    match code(b) { Some(c) => text.push(c as i32), None => { text.push(sentinel); sentinel += 1; } }
                }
            }
            let l = table.len();
            table.push(u32::MAX); text.push(sentinel); sentinel += 1;
            for p in (0..l).rev() {
                let s = table[p];
                table.push(if s == u32::MAX { u32::MAX } else { (2 * n - 1 - s as u64) as u32 });
                let c = text[p];
                if c < ALPHA as i32 { text.push(3 - c) } else { text.push(sentinel); sentinel += 1; }
            }
            assert_eq!(table.len(), e.enc.len());
            for (q, &want) in table.iter().enumerate() {
                assert_eq!(e.seqnum(q as u64), want, "pos {q}");
            }
            let (t, k) = e.sa_text();
            assert_eq!(t, text);
            assert_eq!(k, sentinel);
        }
    }
}
