# The haplotype line

`scan --haplotype HAP2.fa` (or `mmom relative RUN --haplotype HAP2.fa`) compares a run with the
other haplotype of the same individual. A nuclear site empty there is an insertion on this
haplotype only, so the nucleus received the DNA (docs/method.md, "The other haplotype"). These
scripts measure what the line adds, on planted truth and on ToL's hap1/hap2 pairs.

| Script | What it does |
|---|---|
| `planted.sh MMOM NAME GENOME DB OUT [SEED] [-- simulate options]` | simulates a diploid (`--reads 0.01 --haplotypes`: the reads only draw which haplotypes hold each transfer), scans `genome.fa`, adds `haplotype2.fa`, and scores both runs with `../simulate/score.py` |
| `planted.py OUT > planted.tsv` | per genome (seeds pooled) and group, the outcomes without and with the haplotype, and the moves between them |
| `run.sh MMOM NAME HAP1 HAP2 DB OUT` | scans HAP1, then adds HAP2 with `mmom relative`; `OUT/NAME/{plain,with}/` and `times.tsv` |
| `compare.py OUT [NAME ...] > pairs.tsv` | per genome, the nuclear sites on HAP2, the line's votes, the unresolved events it directs, and on events the other lines directed, whether it agrees and raises the grade |

Groups in `planted.py`: `one` (into the nucleus, on the assembly's haplotype only), `none` (in the
assembly but in no read, so on neither haplotype's molecules), `both`, and `organelle` (into an
organelle, where the line says nothing).

```
bq -m 16G -n 1 -t 2h -J hap_ath_s1 -- bench/haplotype/planted.sh MMOM Arabidopsis_thaliana_s1 \
    $(tol -f ddAraThal4) /software/team301/mmom-db/viridiplantae OUT 1
bq -m 16G -n 1 -t 2h -J hap_carrot -- bench/haplotype/run.sh MMOM carrot \
    $(tol -f drDauCaro2 hap1) $(tol -f drDauCaro2 hap2) /software/team301/mmom-db/viridiplantae OUT
```

## Planted truth (2026-12-18)

_Arabidopsis thaliana_ (ddAraThal4.1) and carrot (drDauCaro2.hap1.1), all seven kinds at `-n 20`,
seeds 1-3, as `bench/simulate` (whose numbers the runs without the haplotype repeat exactly). Of
the transfers into the nucleus, a quarter are on the first haplotype only and a tenth of all
transfers are in no read.

| | _Arabidopsis_ without | with | Carrot without | with |
|---|---|---|---|---|
| Planted | 404 | | 403 | |
| Right, or right by another route | 210 | 239 | 225 | 250 |
| Unresolved | 156 | 127 | 111 | 86 |
| Wrong | 9 | 9 | 44 | 44 |
| Transfers on one haplotype (61 each): unresolved | 24 | 1 | 20 | 1 |

No transfer on both haplotypes or into an organelle changed outcome, and none was made wrong. The
line directs 54 of the 267 unresolved transfers.
`results/planted.tsv` has every group and move.

## ToL hap1/hap2 pairs (2026-12-18)

The 16 pilot genomes (`../reads/ploidy.tsv`) that ToL also released as a second haplotype, each
scanned as hap1 (`--db` the Viridiplantae set, the swan's Chordata; one thread) and then given its
hap2 with `run.sh`. Ranunculus and Deschampsia, whose haplotype step ran past three hours on one
thread, had it rerun alone on three (`mmom relative plain/ --haplotype HAP2 -t 3`). There is no
truth here: `agree` counts events the other lines had directed where the haplotype line names the
nucleus as recipient too. `results/pairs.tsv` has every column.

| Genome | Nuclear events | Empty on hap2 | Votes | Unresolved directed | Agree / directed | Haplotype step |
|---|---|---|---|---|---|---|
| _Acer pseudoplatanus_ (drAcePsed1) | 5,082 | 155 | 117 | 59 | 58 / 58 | 34 min |
| _Betula pubescens_ (dhBetPube1) | 3,523 | 99 | 76 | 51 | 25 / 25 | 7 min |
| _Cardamine pratensis_ (ddCarPrat1) | 3,050 | 68 | 45 | 26 | 19 / 19 | 3 min |
| _Daucus carota_ (drDauCaro2) | 2,822 | 158 | 143 | 57 | 86 / 86 | 13 min |
| _Deschampsia cespitosa_ (lpDesCesp1) | 16,658 | 672 | 294 | 159 | 135 / 135 | 47 min (3 cores) |
| _Hypericum perforatum_ (ddHypPerf1) | 1,792 | 99 | 99 | 44 | 55 / 55 | 5 min |
| _Malva sylvestris_ (ddMalSylv1) | 3,033 | 13 | 11 | 5 | 6 / 6 | 3 min |
| _Phleum pratense_ (lpPhlPrat1) | 8,336 | 287 | 224 | 148 | 76 / 76 | 14 min |
| _Ranunculus repens_ (dmRanRepe1) | 19,394 | 980 | 467 | 307 | 160 / 160 | 166 min (3 cores) |
| _Rhinanthus minor_ (daRhiMino1) | 4,049 | 22 | 21 | 14 | 7 / 7 | 19 min |
| _Rosa canina_ (drRosCani1) | 12,550 | 926 | 253 | 120 | 133 / 133 | 17 min |
| _Rumex acetosella_ (dcRumAceo1) | 7,131 | 280 | 225 | 68 | 157 / 157 | 2 min |
| _Salix alba_ (ddSalAlba3) | 3,461 | 318 | 284 | 208 | 76 / 76 | 3 min |
| _Senecio vulgaris_ (daSenVulg1) | 4,374 | 10 | 0 | 0 | 0 / 0 | 14 min |
| _Solanum nigrum_ (daSolNigr1) | 25,562 | 52 | 13 | 6 | 7 / 7 | 43 min |
| _Cygnus olor_ (bCygOlo2) | 8 | 0 | 0 | 0 | 0 / 0 | 7 min |
| All | 120,825 | 4,139 | 2,272 | 1,272 | 1,000 / 1,000 | |

The line directs 1,272 of the 22,286 unresolved events (5.7%), 845 of them NUMTs and 404 NUPTs, and
raises the grade of 998 of the 1,000 directed events it votes on; it never contradicts the other
lines. 1,867 empty sites cast no vote because the event is a copy in a nuclear repeat family (673
in _Rosa_, 513 in _Ranunculus_). The step's time grows with the events (one 20 kb window each) and
the size of hap2: _Ranunculus_, 19,394 events against 8.6 Gb, took 8.2 CPU hours against 29 minutes
for its scan; give multi-gigabase genomes several threads.
