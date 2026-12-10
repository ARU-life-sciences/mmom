# Planted transfers: recall and class accuracy

`mmom simulate` copies stretches of one compartment of a real assembly, mutates them
(substitutions and indels of 1-3 bp, at an identity drawn from `--identity`) and inserts them into
another, at known places. It writes the edited assembly (`genome.fa`) and `truth.tsv`, one row per
planted transfer: kind, the class mmom should give it, donor stretches, the copy's place (0-based,
half-open, in the edited assembly), length, strand, planned identity and the changes made.

Kinds: `nuclear-in-mito`, `mtpt`, `mito-in-plastid` (planted first), then `numt+mtpt` (a
mitochondrial stretch holding a planted MTPT, with 100-2,000 bp of mitochondrial flank each side),
`numt`, `nupt` and `mosaic-numt` (two separate mitochondrial stretches joined). Nothing is inserted
within `--spacing` (3,000 bp) of a planted stretch, so planted transfers don't join, and donor
stretches avoid planted copies. The unit tests in `src/simulate.rs` check that every copy lies where
the table says.

`run.sh` simulates, scans (one thread, gene sets from `--db`) and scores, then deletes the edited
assembly. `score.py` counts a transfer as found when one event between its two compartments (hosted by one,
with pieces in the other) covers at least half of the copy, and compares the event's class with the planted one: right; route
(the same last transfer with other earlier steps, as a NUMT called NUMT+MTPT because its donor
stretch held older plastid DNA); unresolved, conflicting or homology (no direction); wrong (another
class); or missed. It writes
`score.tsv` and `summary.tsv` (by kind, length bin and identity bin); `--gates` checks the floors at
the top of the script.

```
bq -m 8G -n 1 -t 2h -J sim_Ath -- bench/simulate/run.sh $PWD/bin/mmom Arabidopsis_thaliana \
    GENOME.fa.gz /software/team301/mmom-db/viridiplantae OUT
```

The background is the real assembly: its own NUMTs, NUPTs and MTPTs are still there, so a planted
copy landing beside one joins it. Scores count only planted transfers; they say nothing about
false events.
