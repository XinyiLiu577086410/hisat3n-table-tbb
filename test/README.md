# Smoke test

Synthetic fixture: a 100 bp `ref.fa` (`ACGT`×25) and 4 hand-written SAM records
(perfect match / one C→T conversion / reverse strand / offset coverage). Run:

```bash
../hisat-3n-table --alignments aligned.sam --ref ref.fa \
    --output-name out.tsv --base-change C,T -p 4
```

Expected: `chr1:2 +` shows `convertedBaseCount=1, unconvertedBaseCount=1`;
`+`-strand coverage 2× at pos 2–50, 3× at pos 30–50, 1× at pos 54–78.

NOTE: input SAM records must have `YZ` as a non-last tag (upstream parser reads
`line->at(endPosition-1)` without bounds checking) — real HISAT-3N output
already satisfies this.
