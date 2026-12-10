# onsm pilot (2026-12-10)

Can the user's crates find DNA shared between the nucleus and the organelles quickly enough, and can
the read k-mer tables check each junction without mapping reads? Five ToL releases, one core each:
Arabidopsis thaliana (ddAraThal4.1), Daucus carota (drDauCaro2.hap1.1), Rhinanthus minor
(daRhiMino1.hap1.1), Acer pseudoplatanus (drAcePsed1.hap1.1), Cygnus olor (bCygOlo2.hap1.1).
Binaries were frozen copies of mmat 0.2.0, mmkt 0.1.0 (main 136853b) and mmft 0.7.1.
The write-up is section 3 of `docs/scope.pdf`.

| Script | What it does |
|---|---|
| `run.sh NAME ASM KTAB OUTDIR BINDIR` | split compartments (mmft grep on `organelle:` headers); time `mmat search` and `mmat align` (organelles vs nucleus, plastid vs mito); junction windows of the 40 largest loci + 200 random windows profiled with mmkt |
| `windows.py` | merge search hits (>= 80% id, >= 100 bp, <= 2 kb apart) into loci (`loci.tsv`); 500 bp windows on each end |
| `junction_counts.py` | read k-mer counts of the flank, the 30 crossing k-mers and the insert per window |
| `junctions.sh BINDIR OUTDIR...` | rerun only the k-mer step from a finished `run.sh` output (the first runs died parsing `mmkt prof`'s `#mm=` provenance line) |
| `chimeras.py`, `negctl.sh BINDIR OUTDIR...` | negative control: 50 made-up nuclear+organelle junctions per genome, profiled the same way |
| `compare.py OUT_ROOT > pilot_summary.tsv` | bp found by each engine, overlap, identity bins; writes `OUT_ROOT/times_all.tsv` |
| `tables.py OUT_ROOT pilot_summary.tsv results/` | the small tables the scope reads (`results/`) |

Submit from Lustre with `bq` (one core, 16G was far more than needed: peak < 0.75 GB), e.g.
`bq -m 4G -n 1 -t 2h -J onsm_pilot_NAME -- $PWD/run.sh NAME "$(tol -f ID hap1)" "$(tol -k ID)/fastk.ktab" OUT/NAME BIN`.
The raw outputs (search TSV, PAF, profiles; 92 MB) are not kept in the repo.

Results in brief: `mmat search` took 7–66 CPU s per genome (< 1 CPU-min per Gb, < 0.75 GB) and was
faster than `mmat align` on all five, finding nearly all it found and more (mostly at 80–95% identity).
No junction of the 331 tested lacked a crossing k-mer; all 250 made-up junctions did.
