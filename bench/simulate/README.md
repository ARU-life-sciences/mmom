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

## Results (2026-12-11)

mmom 0.1.0 at 9391ffc (the tree merged as main 521b6a0), three seeds per genome, one core each.
The genomes were *Arabidopsis thaliana* (ddAraThal4.1) and carrot (drDauCaro2.hap1.1), both with
the Viridiplantae set and all seven kinds at `-n 20`, and the red squirrel (*Sciurus vulgaris*,
mSciVul1.2, 2.9 Gb) with the Chordata set:

```
bq -m 4G  -n 1 -t 2h -J sim_ath_s1 -- bench/simulate/run.sh MMOM Arabidopsis_thaliana_s1 $(tol -f ddAraThal4) /software/team301/mmom-db/viridiplantae OUT 1
bq -m 6G  -n 1 -t 2h -J sim_car_s1 -- bench/simulate/run.sh MMOM Daucus_carota_s1 $(tol -f drDauCaro2 hap1) /software/team301/mmom-db/viridiplantae OUT 1
bq -m 8G  -n 1 -t 2h -J sim_sq_s1  -- bench/simulate/run.sh MMOM Sciurus_vulgaris_numt_s1 $(tol -f mSciVul1) /software/team301/mmom-db/metazoa/Chordata OUT 1 -- -n 60 --kinds numt,mosaic-numt
bq -m 16G -n 1 -t 4h -J sim_sqa_s1 -- bench/simulate/run.sh MMOM Sciurus_vulgaris_s1 $(tol -f mSciVul1) /software/team301/mmom-db/metazoa/Chordata OUT 1 -- -n 40
python3 bench/simulate/combine.py results/recall.tsv NAME=OUT/RUN_s1,OUT/RUN_s2,OUT/RUN_s3 ... --gates
```

(and seeds 2 and 3). `combine.py` pools a genome's seeds; `results/recall.tsv` has every genome by
kind, length bin and identity bin, and `results/runs.tsv` each run's counts, events and times.

| Genome | Planted | Found | Right | Route | No direction | Wrong | Gate (>= 300 bp, >= 85%) |
|---|---|---|---|---|---|---|---|
| Arabidopsis | 404 | 380 (94%) | 193 | 17 | 161 | 9 | 181/181 |
| Carrot | 403 | 387 (96%) | 193 | 32 | 117 | 45 | 177/177 |
| Red squirrel, NUMTs and mosaic NUMTs | 360 | 322 (89%) | 316 | 0 | 6 | 0 | 172/173 |

Arabidopsis's seed 1 gives 130 of 135 found, as at stage 2 (130/135); carrot's gives 128 of 136,
as before (128/136).

- **What is missed** is short or old. In the plants all misses but two (carrot, 300-1,000 bp) are under 300 bp. In the
  squirrel, 13 misses are of 300 bp or more: 11 below 80%, and two mosaic NUMTs of 323 and 462 bp
  whose two halves are each 160-230 bp. A mosaic's halves are what must be found, and the gate's
  one miss is such a pair of 161 bp halves at 89%. Every planted transfer of 1 kb or more is found
  in all three genomes, bar one squirrel mosaic NUMT (1,156 bp in halves of 575 bp at 76%).
- **Direction in the animal**: 316 of 322 found are NUMT, 6 unresolved (each with `probable` NUMT),
  none wrong.
- **Direction in the plants** is given (right or route) for 55% of the found transfers in
  Arabidopsis and 58% in carrot. The wrong
  calls are 2.4% of the found in Arabidopsis and 11.6% in carrot. 30 of carrot's 45 are graded
  weak and 15 moderate. In carrot they are mostly two kinds:
  - 15 of 43 mito-in-plastid copies are called MTPT. Their donor stretches lie in a mitochondrion
    full of plastid DNA, so the copy carries plastid genes and plastid order (the genes and
    mosaic lines), and the scorer often matches it to the native MTPT's event.
  - 15 of 60 NUPTs are called NUMT+MTPT, NUMT+NUPT or nuclear-in-mito, where their plastid stretch
    is also in the mitochondrion, or the copy lands among nuclear copies of a mitochondrial stretch.

  The simulator keeps donor stretches away from planted copies but not from the genome's own
  transfers. So part of this is the truth set asking for one step where the sequence has made
  two, and the wrong calls are not all mmom's.
- **Nuclear DNA in an animal's mitochondrion** (`Sciurus_vulgaris_with_nuclear_in_mito`, all three
  animal kinds) breaks the run. Planted nuclear stretches of up to 17.4 kb carry nuclear repeats
  into the 16.5 kb mitogenome, and their copies across the nucleus make 70,439-114,538 events
  (102 in the real squirrel). Of these, 16,287-34,503 are called NUMT, nearly all on the mosaic
  line: a repeat copy matching several places in the planted stretch reads as "pieces from
  several places in mito". In animals the copies line, which calls such families nuclear-in-mito
  in plants, is off by design. Animal mitochondria don't take up nuclear DNA, so the kind is left
  out of the animal runs above. But a mitogenome assembled with a nuclear repeat in it would do
  the same, and so would a misjoined mitochondrial contig. It is shown in `recall.tsv` and
  `runs.tsv`; its planted recall is 216/255 and the gate passes, but the false events are
  uncounted.
- **Time.** Scans took 116-145 s for Arabidopsis, 174-253 s for carrot and 74-127 s for the squirrel
  (NUMTs only), at peaks of 1.2-1.5 GB. Carrot's seed 3 took 1,569 s. Its planted P1, a 10.4 kb
  nuclear-in-mito copy of a scaffold holding the nuclear rDNA unit, puts every rDNA array into
  events (285 nuclear events with 3,340 nuclear rRNA calls). Scanning those with the nuclear rRNA
  models took 1,302 s, 89% of it in mmhm's Forward, Backward and domain definition (perf). The
  squirrel runs with nuclear-in-mito spent 150-675 s in the search, on 113,287-251,402 alignments.

`score.py`'s length bins were labelled as open-ended (`>=0 bp` for 0-300 bp); they now read
`0-300 bp` ... `>=10000 bp`, in order. Counts are unchanged.
