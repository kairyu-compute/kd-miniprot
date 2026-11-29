# VizslaProt 0.1.0rc1

VizslaProt is Kairyu Bio's ARM64-optimized `Canidae` DNA Genome Annotation flavor of upstream [lh3/miniprot](https://github.com/lh3/miniprot) `v0.18` (pinned commit `671db243f964a68bd724af11cd9964d840f29c43`, MIT License, Copyright (c) 2022- Dana-Farber Cancer Institute).

VizslaProt keeps full drop-in command-line compatibility and produces 0 alignment diffs against stock `miniprot v0.18` at matched index parameters across PAF, GFF3, GFF-only, GTF, residue alignments, and binary `.mpi` index files.

## What VizslaProt 0.1.0rc1 adds over stock miniprot v0.18

1. **Portable ARM64 NEON and x86_64 SSE4.1 builds**: `Makefile` auto-detects `arm64`/`aarch64` (native `<arm_neon.h>` via `s2n-lite.h` and direct NEON `vbslq_u8` helpers, `-O3`, no `-march=native`) and `x86_64` (portable `-O3 -msse4.1`, optional `avx2=1` or `sse2only=1`).
2. **`libdeflate`-accelerated `.fa.gz` and `.faa.gz` streaming**: `vizslaprot_io.c` adds parallel `libdeflate` BGZF block decompression (via `kt_for`) and bounded-memory single-member gzip decompression, with automatic streaming `zlib` fallback for arbitrarily large or multi-member streams and a runtime `VIZSLAPROT_FORCE_ZLIB=1` escape hatch.
3. **Advisory `--memory-budget <SIZE>` sizing**: Parses budgets such as `512M`, `4G`, `8G`, or `16G`, computes exact memory requirements from the loaded genome size and contig lengths, preserves full sensitivity (`-M 1 -b 8`) when the budget fits, and otherwise steps modimiser sampling (`-M`) and query batch size (`-K`) while logging the exact sensitivity-versus-RAM trade-off and multi-part reference partitioning guidance when needed.
4. **Zero-diff C optimizations**:
   - Parallel bucket-partitioned index construction (`build_bidx`) and elimination of per-thread `km_tmp` overlap and redundant `memcpy`, cutting 20 Mb BGZF index peak physical RAM by ~20% while producing bit-for-bit identical `.mpi` files.
   - Exact 4-bit genome sequence trimming and 2-base packing/unpacking with lookup-table reverse complementation in `ntseq.c`, plus SIMD `memchr` line scanning in `kseq.h`.
   - Lazy 512-nt chunked sequence preparation for x-drop extension DP in `nasw-sse.c`, `restrict`-qualified register-carried DP loops, elimination of redundant first-pass radix sort during 2nd-round refinement (`bbit == 0`), and constant-byte skipping in `ksort.h`.

## Building and Running

```sh
# Build vizslaprot (auto-detects ARM64 NEON / x86_64 SSE4.1 and libdeflate)
make vizslaprot

# Check version
./vizslaprot --version

# Run protein-to-genome annotation (identical output to stock miniprot v0.18)
./vizslaprot --gff -t 4 ref.fa.gz proteins.faa.gz > aln.gff3

# Advisory memory-budget mode (logs full-sensitivity fit or reduced-density trade-off)
./vizslaprot --gff -t 4 --memory-budget 4G ref.fa.gz proteins.faa.gz > aln.gff3

# Runtime escape hatch back to stock zlib gzread
VIZSLAPROT_FORCE_ZLIB=1 ./vizslaprot --gff -t 4 ref.fa.gz proteins.faa.gz > aln.gff3

# Build without libdeflate if unavailable
make clean && make HAVE_LIBDEFLATE=0 vizslaprot
```

## Verification

Run the differential parity and planted exon/intron/frame accuracy suite against a stock `miniprot v0.18` binary:

```sh
python3 tests/ci_vizslaprot_parity.py --stock /path/to/stock-miniprot --vizslaprot ./vizslaprot
```

## Upstream Miniprot Documentation and Citation

VizslaProt builds directly on upstream `miniprot v0.18` (`https://github.com/lh3/miniprot`). See `miniprot.1` for the full reference manual and `THIRD_PARTY_NOTICES.md` for complete license attributions.

If you use VizslaProt or miniprot, please cite the upstream miniprot paper:

> Li, H. (2023) Protein-to-genome alignment with miniprot. *Bioinformatics*, **39**, btad014 [PMID: 36648328](https://pubmed.ncbi.nlm.nih.gov/36648328/).
