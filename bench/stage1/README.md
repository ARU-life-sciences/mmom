# mmom stage 1 on the pilot genomes (2026-12-10)

`mmom scan` (0.1.0, branch `mmom` at 6d037ac plus the stage-1 code, frozen release binary) on the
five pilot assemblies, one core each, plus Arabidopsis on four cores for the thread check:

```
bq -m 4G -n 1 -t 2h -J mmom_s1_NAME -- /usr/bin/time -f "wall_s=%e cpu_s=%U+%S maxrss_kb=%M" \
  BIN/mmom scan "$(tol -f ID hap1)" -t 1 -o out/NAME
```

Gates:

- Planted truth (`cargo test`, `tests/planted.rs`): five planted events (a NUMT, a NUPT, a
  two-piece mosaic, a copy over the mitogenome's origin, an MTPT) each found as one event, within
  25 bases on both sides, with the right strands.
- Thread count: Arabidopsis at 1 and 4 threads, 6 tables compared without the provenance line
  (which records the command), 0 differ.
- Arabidopsis chromosome 2 NUMT: one event, E77, OW119597.1:1,941,740-2,320,494 (378,754 bp),
  177 pieces from the mitochondrion and plastid, 98.64% identity, 70% of the mitogenome.
- Agreement with the pilot's search: host bases at >= 99% identity are the same as the pilot's
  (Arabidopsis 390,723 mito and 32,695 plastid; carrot 68,707 mito); Rhinanthus differs by
  1,286 bp, as alignments over the origin now come back whole.

`results/timing.tsv`: whole runs (read, search, events, write). `results/summary.tsv`: each
genome's `summary.tsv`. Event counts include short, low-identity alignments (no identity
cut-off); stage 2 labels ancient homology.
