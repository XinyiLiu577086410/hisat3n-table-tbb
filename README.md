# hisat-3n-table-tbb

Optimized `hisat-3n-table` — the pileup table generation tool from
[HISAT-3N](https://daehwankimlab.github.io/hisat2/hisat-3n/) (HISAT2 2.2.1-3n-0.0.3),
rewritten for multi-threaded throughput with mmap I/O and Intel TBB.

Developed for the **RNA m5C methylation analysis task of ASC25** (2025 ASC Student
Supercomputer Challenge, finals). Combined with pipeline-level parallelism, the
end-to-end m5C workflow runtime went from **1 h 39 min (baseline) to 43 min 36 s**
on the competition cluster.

## What was changed vs upstream

Upstream `hisat-3n-table` is single-threaded: it reads the alignment SAM stream
through a FIFO and serially accumulates per-position statistics. The optimized
version restructures it into a **producer–consumer pipeline**:

- **mmap-based file reading** (`src/mmap_io.hpp`, new file): replaces FIFO stream
  reading with memory-mapped I/O, including reference-file loading that **overlaps
  with computation**; fixes int-overflow on large inputs and EOF edge cases.
- **Intel TBB `concurrent_queue`** between the reader (producer) and the worker
  pool (consumers), with a locked `freePosition` object pool to cut allocation
  overhead.
- **Memory layout improvements** in the `Positions` accumulator: chromosome names
  interned as string pointers, per-position quality strings dynamically allocated,
  method ordering and a `vector<linepool>` rework of the position pool.
- Tunable worker count: 16 → 8 threads was measurably optimal on the competition
  nodes (dual-socket Intel Xeon); YMMV, tune with `-p`.

## Build

```bash
make            # g++ -O3 -pthread, links -ltbb (oneTBB)
make icpx       # Intel oneAPI compiler (used in the competition)
```

## Usage

Drop-in replacement for upstream `hisat-3n-table`:

```bash
hisat-3n-table -p 8 --alignments aligned.sam --ref genome.fa \
    --output-name output.tsv --base-change C,T
```

(Interface identical to upstream; see HISAT-3N manual for full option list.)

## Test

Synthetic smoke test in `test/` (100 bp ref + 4 SAM records); C→T conversion
counts verified. See `test/README.md`.

## Provenance & acknowledgments

Extracted from the Heptagon (HUST) ASC25 team repository `ASC25-RNAm5C`,
preserving original commit authorship:

- Upstream HISAT-3N import: yyx
- Core optimization (mmap / TBB / memory layout): lxy
- `vector<linepool>` position pool & identifier refactor: Owleye4

Related team work **not** included here: `umicollapse-rs` (a Rust UMI-dedup
rewrite by yyx) and the Snakemake workflow — see the companion repository
`asc25-m5c-pipeline`. A separate SIMD optimization of the aligner side
(`gfm.h`/`reference.cpp`) by HIkaede is also not part of this tool.

License: GPLv3 (following upstream HISAT2).
