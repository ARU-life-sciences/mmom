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

## Organelle repeat folding (same day)

The same runs with each organelle aligned with itself first (mmat's `align`, FastGA's method), and
repeats of >= 99% identity over >= 100 columns folded onto their first copy. `results/folds.tsv`
and `results/timing_fold.tsv` come from `folds.py` (`folds.py folds STAGE1 FOLDED`, `folds.py
timing LOGS`); the timing runs had huge pages off (see below): 6-74 s per genome on one core,
folding 0.4-1.0 s of it, <= 0.71 GB.

Gates:

- Planted truth: the planted genome gains a plastid inverted repeat (2.5 kb) and a 2 kb direct
  repeat in the mitochondrion carrying the MTPT. Both repeats are found at 100%; the nuclear copy
  in IRa is one piece with its IRb match as the alternative place; the MTPT's second copy is
  `copy_of` the first. With folding off (`--fold-identity 100.1`) the same copy is two pieces, so
  the gate can fail.
- Thread count: Arabidopsis at 1 and 4 threads, 7 tables, 0 differ.
- Host side unchanged: every genome's events (spans and host bases), host bases and host bases by
  identity are the same as without folding; only the counts of alignments and organelle bases
  change. A first version took an event's host span from its pieces only, which moved one Acer
  event's start by 4 bases where an alternative place reached past its piece; alternative places
  now count on the host side (test `alternative_place_counts_on_the_host_side`).
- Plastid IR: Arabidopsis 26,266 bp (84,163-110,429 and 128,210-154,476; Col-0's published IR is
  26,264 bp). Carrot, Rhinanthus and Acer start their plastid sequence inside IRb, so their IR
  comes back as two repeats split at the origin (25,867 + 1,177; 26,007 + 485; 25,576 + 517 bp);
  each base still folds once.
- Arabidopsis chromosome 2 NUMT: still E77, 378,754 bp; 125 pieces and 52 alternative places
  (was 177 pieces); 69% of the folded mitogenome.

Between 13 (Acer mito) and 2,603 (Rhinanthus plastid) alignments per organelle turn out to be the
other copy of a repeat; nuclear plastid bases fall by 16-19% once the IR is counted once.

Self-alignment or self-search. The first version searched each organelle against itself with
mmat's dc-megablast search; `results/fold_engines.tsv` (`folds.py engines`) has both, run in one
job per genome. They find the same repeats of 1 kb or more, with ends at most 6 bases apart (one
alignment stops at a mismatch where the other runs through it). Of 63 repeats, the alignment
misses one of 117 bp in Rhinanthus (so 5 more alignments count as pieces, and 120 more mito bases)
and finds one of 135 bp in Acer that the search misses. Folding took 0.3-1.1 s per genome against
0.0-3.2 s for the search (leaving out a run that stalled, below). The search's cost grows faster than length: every tandem repeat near the main diagonal
seeds a traceback that runs along the whole sequence (mmat counted 19 on the Arabidopsis
mitogenome, 81% of its time), which multi-Mb plant mitogenomes would feel. The alignment's grows
with length, plus about 0.8 s per organelle whatever its size.

Kernel stalls. Some runs spent minutes at 100% system time in one thread, with no user time
passing and no system call: 4 of the comparison's 12 runs (40-188 s of system time), and
Arabidopsis and carrot in the first folding runs (281 and 120 s wall). The cause is mmat's search
asking Linux for 2 MB pages under its lookup (`madvise(MADV_HUGEPAGE)`). farm22's nodes set
transparent huge pages to `madvise` for both use and defrag, so a page fault in that buffer
compacts memory on the spot; on a node whose memory is fragmented the compaction mostly fails and
is tried again. `thp.sh` ran Arabidopsis three times each way on three nodes (`results/thp.tsv`):
with huge pages allowed, 5 of 9 runs stalled (40-312 s of system time against 10 s of user time,
154-613 compaction stalls on the node during the run); with them off for the process (prctl
`PR_SET_THP_DISABLE`), 0 of 9 (0.3-1.1 s of system time), and no slower. How often a node stalls
depends on the state of its memory at the time, which is why the same job once took 16 s, then
526 s, then 505 s on one node. mmat has been told; until it changes, a run whose system time
dwarfs its user time says nothing about mmom's speed.
