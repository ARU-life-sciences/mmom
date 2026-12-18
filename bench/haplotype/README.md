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
