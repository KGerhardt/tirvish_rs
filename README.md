# tirvish_rs

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://anaconda.org/bioconda/tirvish-rs)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/tirvish-rs/badges/version.svg)](https://anaconda.org/bioconda/tirvish-rs)

A faithful Rust port of genometools' `gt tirvish` (GenomeTools 1.6.5) — de-novo
terminal-inverted-repeat (TIR) transposon detection — built to replace the
sometimes slow `gt tirvish` step in the TIR-Learner pipeline on
repeat-rich genomes.

## Install

Available from [Bioconda](https://anaconda.org/bioconda/tirvish-rs):

```
conda install -c bioconda tirvish-rs
```

This installs the `tirvish` binary (and a `tirvish_rs` alias). You can also build
from source with `cargo build --release` (see [Build / run](#build--run)).

## Complete & bit-exact

`tirvish-rs` has been validated against an instrumented `gt tirvish`
(1.6.5) reference. On the committed oracle (four ~5 Mb Pacific white shrimp
chunks, multi-contig), the full pipeline reproduces gt's output **exactly**:

**1,153 elements total, every field identical**. Each hit is emitted as one row
carrying the six `(start, stop)` coordinate pairs gt writes per element — full
element, TSD1, body, TIR1, TIR2, TSD2 — plus `tir_similarity` (the exact data gt
puts in its GFF, minus the line-bucketed/regex parsing). Each stage was also
validated tuple-for-tuple in gt's own internal coordinates (33,776 seeds →
32,061 extended/scored pairs → final elements).

The exact expected outputs are committed in `testdata/expected_candidates.tar.gz`
(the four per-chunk candidate TSVs); `testdata/run_compare.sh` regenerates them
with `gt tirvish` + `tirvish_rs` side by side, times both, and diffs them.

## This branch: exact skips, windowed seeds, lower memory

Output is byte-identical to v0.1.1 (and so to gt tirvish). What changed:

- **Stage 1 without maximal-pair enumeration** (`winseeds`): seeds come from a
  windowed 20-mer join between the forward and mirrored halves (only pairs within
  the TIR distance window), extended by LCE; the SA/LCP is used only to put the
  seeds in maxpairs' emission order, which is the stage-5 tie-break. `seed > 32`
  falls back to maxpairs.
- **Exact skips** (`pipeline`): a seed is skipped when its candidate provably
  cannot change the output, i.e. when an already computed overlapping candidate
  is guaranteed to win stage 5. A scout pass computes "bare" seeds (no X-drop
  extension at a 4-base cap) first, so their 100%-similar candidates can rule
  out the rest. The scout choice affects speed only; every skip is a proof.
- **X-drop and TSD**: band-only X-drop rows with a 4-bit LCE; the TSD search
  sorts the flank suffixes once per call.
- **Memory**: the SA is built from a consumed text, the LCP by the Phi method into
  that buffer, the window search runs before the SA exists, the seed ordering
  uses 16 B per seed, `enc` is one byte per position, and the per-position contig
  table and libsais text are no longer kept.

Whole genomes on OSC Pitzer (48 threads, `--batch`, TIR-Learner options, 5 Mbp
chunks), against v0.1.1. Every chunk's output is identical:

| genomes | chunks | CPU | peak RSS (median genome) |
|---|---:|---|---|
| 579 VGP assemblies (TIR-Learner v4 paper set) | 251,538 | 207.0 → 168.1 h (19% less) | 13.8 → 6.4 GB |
| African lungfish (40.5 Gbp, of the 579) | 8,131 | 28.1 → 9.8 h (2.9× less) | 14.7 → 9.8 GB |
| Pacific white shrimp (repeat-dense) | 65 | 2.0 → 0.37 h (5.4× less) | 13.2 → 9.2 GB |

No genome was slower; the median genome needs 1.10× less CPU, the repeat-rich ones
2-5× less.

Single-threaded, per 5 Mbp chunk: shrimp oracle chunks 86–125 s → 11–19 s;
rice chunks 1.6 s → 1.35 s; peak 286–331 MB → 154–321 MB.

Checks (`cargo test`, and the examples): window seeds equal maxpairs seeds in set
and order (`seedcmp`, unit test); new vs original path on random repeat-rich
genomes (`skipcheck`); the new X-drop vs the reference on every call
(`xdropcmp`); lean SA/LCP vs libsais + Kasai; TSD enumeration vs the reference.
`TIRVISH_MAXPAIRS=1` and `TIRVISH_NO_SKIP=1` select the original stage 1 and
disable the skips; `TIRVISH_TIMING=1` prints stage times and memory.

## Performance (v0.1.1, per-stage, chunk0, single-threaded)

Wall seconds for the final tirvish_rs vs the instrumented gt 1.6.5 reference, on
chunk0 (~5.25 Mb, ~5.1 M seeds). See `OPTIMIZATIONS.md` for the change-by-change
account of how each stage got here.

| stage            | gt                                     | tirvish_rs | speedup |
|------------------|----------------------------------------|------------|---------|
| stage 1 (seeds)  | ~32.6 (suffixerator 6 + maxpairs 26.6) | ~10        | ~3×     |
| 2 — Xdrop        | 132.7                                  | 48         | 2.8×    |
| 3 — TSD          | 70.6                                   | 14         | 5×      |
| 4 — similarity   | 405.7                                  | 17         | 24×     |
| 5 — sort+overlap | 1.4                                    | 0.7        | 2×      |
| **total**        | **~618**                               | **~94**    | **~6.5×**|

The dominant stage moved twice: in gt, similarity is ~66%; a bit-parallel banded
edit distance cut it to ~17 s, leaving Xdrop (~48 s) as the largest stage. (These
per-stage figures were measured during development; the env-gated timing
instrumentation has since been removed from the production build.)

## Performance (v0.1.1, overall, all chunks, single-threaded)

End-to-end wall time per oracle chunk — gt = `suffixerator` (~6 s) + `tirvish`
search, vs tirvish_rs single-threaded. Consistent ~6.2–6.8× across all four:

| chunk   | gt (s)    | tirvish_rs (s) | speedup |
|---------|----------:|---------------:|--------:|
| chunk0  | ~618      | 94.9           | 6.5×    |
| chunk1  | ~743      | 119.1          | 6.2×    |
| chunk2  | ~544      | 80.5           | 6.8×    |
| chunk3  | ~521      | 78.2           | 6.7×    |
| **all** | **~2425** | **372.7**      | **6.5×**|

## Pipeline (gt source → module)

1. `encode` / `sa` — gt's `-mirrored` encseq layout; SA via libsais over an
   integer alphabet (ACGT + unique sentinels), LCP via the Phi method.
2. `winseeds` — the same seeds as maxpairs by windowed k-mer join, in maxpairs'
   order; `maxpairs` — Abouelhoda–Kurtz maximal-pairs (`esa-maxpairs.c` +
   `esa-bottomup-maxpairs.inc`), the fallback and reference.
3. `seeds` — `gt_tir_store_seeds` (midpos / distance / contig / length filters).
4. `xdrop` — `gt_evalxdroparbitscoresextend` (Zhang–Schwartz–Miller greedy Xdrop).
5. `tsd` — `gt_tir_search_for_TSDs` + best-TSD (brute-force flank MEMs; gt builds
   a per-seed suffix array, this doesn't).
6. `similarity` — `greedyunitedist` (Myers O(nd) unit edit distance) + the gate.
7. `pipeline` — sort + `gt_tir_remove_overlaps` "best" + TSV coordinate output
   (the six per-element `(start, stop)` pairs gt would emit as GFF features).

## Build / run

```
cargo build --release

# single fragment -> stdout (TSV: seqid + the six per-element coord pairs + sim)
./target/release/tirvish <genome.fa>

# batch of pre-chunked fragments: one <basename>.tirvish.tsv per fragment,
# parallel at the fragment level (a straggler's seeds get stolen at the tail)
./target/release/tirvish --batch <outdir> [--threads N] <frag1.fa> <frag2.fa> ...
./target/release/tirvish --batch <outdir> [--threads N]      # paths from stdin
```

It operates directly on a FASTA — no pre-built mirrored index needed. All gt
tirvish parameters are accepted as options; defaults are the TIR-Learner
invocation: `-seed 20 -mintirlen 10 -maxtirlen 1000 -mintirdist 10 -maxtirdist
5000 -similar 80 -mintsd 2 -maxtsd 11 -vic 13` (Xdrop scores `-mat 2 -mis -2
-ins -3 -del -3 -xdrop 5`).

### Input size: pre-fragment your genome (use genomeSplitter)

> **`tirvish_rs` is intended to be run on pre-fragmented input — the ~5 Mbp chunks
> TIR-Learner's genomeSplitter produces — and that is the only configuration the
> project tests or ships.** Run it that way.

It builds an in-memory suffix array per input file using the 32-bit libsais path
with `u32` SA storage (half the RAM of `u64`). The suffix array is built over the
**mirrored** text (forward + reverse-complement ≈ 2× the sequence), so the hard
limit is `mirrored < 2³¹` — i.e. roughly **~1 Gbp of total sequence per input file**
(≈ 2³⁰ forward bases). **It will not work on a genome/chromosome above that
ceiling**: any input larger than ~1 Gbp (a single chromosome, or a file whose
contigs sum past it) **aborts with a clear error** rather than producing wrong
output. (Note the real limit is ~1 Gbp, *well below* 2³²; it's set by the doubled
mirrored text and the signed 32-bit suffix-array index, not by the `u32` storage.)

A genomeSplitter chunk (~5 Mbp) is ~200× under the ceiling, so the TIR-Learner
pipeline never approaches it. If you run `tirvish_rs` standalone, split anything
large into ≤5 Mbp chunks first — the supported path is the TIR-Learner pipeline,
which fragments for you.

**Planned:** a non-optional `genomesplitter-rs` will be wired directly into
`tirvish_rs` so that any input file larger than ~5 Mbp is split automatically
before processing. That makes the `u32` / 32-bit path provably always safe,
retires this size caveat, and removes the standalone foot-gun — fragmenting will
no longer be the caller's responsibility.

Per-stage validators (compare against an instrumented gt's `TIRVISH_TRACE` /
`TIRVISH_XD` dumps): `seedcount`, `xdropcheck`, `tsdcheck`, `simcheck`.
