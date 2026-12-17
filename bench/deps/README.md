# Two builds on the same inputs

When a dependency changes (an mm* crate's new release, say), every table mmom writes from the
same inputs is set beside the last release's. `run.sh` runs one case of `cases.tsv` with the old
build, the new one, then the old one again, so a run that isn't deterministic shows as such and not
as a difference; `summary.py` tallies the cases; `repeats.py` matches the organelles' repeats
(`repeats.tsv`) between the builds, for changes to the aligner (mmat's `align`).

| File | What it is |
|---|---|
| `cases.tsv` | 27 cases: `scan --kmers` of the 20 pilot genomes (`../reads/ploidy.tsv`), `scan --relative` of sycamore against field maple and carrot against parsnip, and five `simulate` runs on _Arabidopsis_. The comparison below had 9 more from a case file kept outside the repo: 9 oak assemblies scanned with a collaborator's unpublished mitochondrion (9 graph segments, `--linear`) and plastid |
| `run.sh CASES INDEX OLD NEW OUT [THREADS]` | one case: `OUT/NAME/{old,new,old2}`, `OUT/NAME.cmp.tsv` (per file `same`, `DIFF` or `NONDET`, the provenance line left out) and `OUT/NAME.time.tsv` |
| `summary.py OUT` | per file, the cases where it is the same; per differing file, its lines only in each build; each case's time and memory |
| `repeats.py OUT` | per case, the repeats the same, with moved ends, lost and gained, and the bases folded away by each build |

```
cp target/release/mmom BIN/mmom_new      # and the last release's binary as BIN/mmom_old
bq -a 1-27 -n 1 -m 16G -t 4h -J mmom_deps -- $PWD/run.sh $PWD/cases.tsv array BIN/mmom_old BIN/mmom_new OUT
python3 summary.py OUT; python3 repeats.py OUT
```

Freeze both binaries outside the repo before submitting: the jobs read them when they start.
The `simulate` cases check only the planted genome and its truth table (`simulate` doesn't scan);
for recall on planted truth, run `../simulate/run.sh` with each build (seeds 1-3 on _Arabidopsis_
and carrot, as in its README) and set the two `summary.tsv` side by side.

## mmat 0.3.0 and mmft 0.9.0 against 0.3.1 (2026-12-17)

Jobs 956424 (all 36 cases: 0.3.1, the new build, 0.3.1 again), then the build with `fold.rs`'s
`align_min` fix once per case against those outputs. 0.3.1 gave the same tables twice in every
case. Of 399 tables, 32 differed with mmat 0.3.0 as it comes, in 6 cases:

| Case | What changed | Why |
|---|---|---|
| `scan_ath` | a mito repeat (100 columns, 99%) lost; one event 99 bp and a piece more | mmat's `-l` on the mean of the two spans (FG-05): 100 and 99 bases. Fixed: `align_min` 90 |
| `scan_chenopodium` | plastid inverted repeat at 100% over 24,697 columns (99.59% over 24,748), same ends | a better alignment |
| `scan_phleum` | a mito repeat (598 columns, 99.83%) lost; 74 events' `extent`, 8 a piece more | FastGA also wrote this core, from the other copy's side, of a 664-column alignment at 92.8%; mmat writes the long one and its mirror (FG-14) |
| `scan_ranunculus` | a mito repeat (280 columns, 99.64%) lost; 3 events change class | as Phleum: inside a 471-column alignment at 82.2% |
| `relative_acer`, `relative_carrot` | more sites in the relative aligned; calls agree with the other lines as often | mmat finds more alignments of the windows |

Checked with `mmat align MITO.fa -F pafx` of mmat 0.2.1 and 0.3.0 (crates.io) on the two mitochondria.
Planted truth (`../simulate/run.sh`, seeds 1-3, _Arabidopsis_ and carrot): the same outcome for
each of 807 transfers with either build (386 right). Scan times don't change beyond the runs' noise
(folding takes 0.2 s; reading the inputs from Lustre the rest); the relative runs are 4-7% faster.

With the fix (job 968898), `scan_ath` gives 0.3.1's tables again and the other 5 cases mmat
0.3.0's: of the 399 tables, 371 are 0.3.1's and 28 differ, all as above; with the six simulated
scans (jobs 960033-5, 968899-901), every table of `events`, `hits` and `repeats` and every score is
0.3.1's.

## mmkt 0.6.0 against the build before it (2026-12-17)

The build before (main at 5a999a3, mmkt 0.5.0) and the one with mmkt 0.6.0, on all 36 cases and
on four more run the same way with `run.sh`: `reads` of the `scan_ath` output with _Arabidopsis_'s
HiFi BAM (11.1 GB) on 1 and 4 threads, `reads --span` with the reads as FASTA and the k-mer table,
and a planted genome (`simulate --site-changes 20 --reads 30 --ploidy 2 --seed 11`) scanned with
`--reads --span`. Every table of every case is the same in both builds: 399 tables of the 36 cases
and 54 of the four. The ToL pipeline removed the BAM from disk during the 1-thread case's third
run, so that case's two complete runs were compared by hand.

| BAM, `reads` | before | before, again | mmkt 0.6.0 |
|---|---|---|---|
| 4 threads: wall, peak memory | 92 s, 854 MB | 93 s, 863 MB | 92 s, 493 MB |
| 1 thread: wall, peak memory | 421 s, 546 MB | (no BAM) | 459 s, 443 MB |

Over the 31 scans, the new build's wall time is 0.996 of the old build's second run (geometric
mean). Single cases vary by up to 2.6 times between runs of either build, from reading the inputs.
