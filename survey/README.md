# Survey: mmom across the Tree of Life

Scripts to run `mmom scan` on every Tree of Life genome with its organelles: the plants
(nucleus, mitochondrion and plastid) and the animals (nucleus and mitochondrion). One job per
genome, run in node-local space and packed into one file, because the team's Lustre file count is
nearly full.

| Script | What it does |
|---|---|
| `manifest.py TOLASM.tsv --organelle-db DIR --gene-sets DIR --out LISTS` | one row per species with everything the scan needs: `plants.tsv`, `animals.tsv`, and `skipped.tsv` with the reason |
| `pilot.py LISTS/plants.tsv LISTS/animals.tsv > LISTS/pilot.tsv` | about fifty genomes at the extremes (largest, most fragmented, polyploid, no k-mer table, curated, organelles from the database, each gene set) and ten at random |
| `submit.sh MANIFEST OUT [LIMIT]` | the genomes not yet done, as one LSF array per resource tier, at most LIMIT (200) running at once; `DRY=1` prints the `bq` lines |
| `run_one.sh MANIFEST OUT [ROW]` | one genome: `mmom scan` with its gene sets, k-mer table, second haplotype and organelles, packed to `OUT/runs/GROUP/ID.tar.gz` (failures to `OUT/failed/`) |
| `collect.py OUT MANIFEST...` | `OUT/tables/`: `status.tsv` (each genome's state, time and memory), `summary.tsv`, `classes.tsv` and `events.tsv.gz` across the runs; the lineage's class is `tax_class`, apart from mmom's event `class` |

## Inputs, per species

The genomes are `tolasm`'s: the latest assembly of every ToL species.

- **FASTA:** the INSDC release where there is one, since its headers name the organelles
  and its assembly report lists them. Otherwise the curated primary, whose chromosome list names
  the organelle sequences, passed with `--assign`.
- **Plant organelles:** an organelle the assembly lacks comes from the plant organellar database
  (oatk, from the same species' HiFi reads) when its QC is pass or flag. oatk names contigs alike
  in both organelles (`ctg000001c`), so they are renamed `mito_ctg000001c` and so on; those named
  `l`, not `c`, are given as `--linear`. mmom takes an assembly with a plastid for a plant's, so
  a plant still without one gets `--copies-in mito --mosaic-in none`, a plant's direction rules.
- **Gene sets:** `viridiplantae`, or `metazoa/PHYLUM` (`metazoa/other` when the phylum has none).
- **Reads:** the HiFi k31 FastK table (`fastk.ktab`) with `--kmers`.
- **Second haplotype:** given with `--haplotype` (`../bench/haplotype`).
- **Resources:** memory is about 0.5 GB, plus 0.45 GB per Gb of nucleus (twice that with a hap2),
  plus the k-mer table's pages that lookups read (it is memory-mapped): 0.3 GB per GB of table,
  at most 12 GB. That is asked for with half as much again plus 2 GB, in steps of 8 GB. Cores and
  hours come from the nucleus, set from the pilot:

| Nucleus | Cores (with hap2) | Hours | Pilot |
|---|---|---|---|
| under 2 Gb | 1 | 12 | 32 genomes: median 5 min, at most 19; peak at most 73% of the memory asked |
| 2 to 5 Gb | 1 (2) | 12 | 6: median 12 min, at most 23 |
| 5 Gb and over | 2 | 48 | 10: 0.7 to 7.9 h (_Viscum album_, 94 Gb), at most 3 cores in use |

  Over 5 Gb the time goes to the haplotype step (4.5 h for _Anchusa arvensis_) and the reads step
  (7.3 h for _Viscum_), which use one core. _Anchusa_ (14.9 Gb) peaked at 69 GB, over twice the
  estimate; `MEMX=2` resubmits such genomes.

Species are skipped when neither the assembly nor the database has an organelle, or when there is
no assembly report, chromosome list or lengths file to read.

## Running it

```
W=/lustre/.../mmom_tol
tolasm -f species,group,tolid,assembly,released,accession,level,kingdom,phylum,class,order,family,genus,ploidy,haps,path,hap2,released_path,kmer_dir > $W/lists/tolasm_all.tsv
survey/manifest.py $W/lists/tolasm_all.tsv --organelle-db PLANT_ORGANELLAR_DATABASE \
    --gene-sets /software/team301/mmom-db --out $W/lists
survey/pilot.py $W/lists/plants.tsv $W/lists/animals.tsv > $W/lists/pilot.tsv
mkdir -p $W/bin && cp target/release/mmom $W/bin/mmom    # a release build; its version is in every job.tsv
DRY=1 survey/submit.sh $W/lists/pilot.tsv $W              # look, then submit without DRY
survey/collect.py $W $W/lists/pilot.tsv                   # as a bq job for the full run
```

Run the pilot first and set the tiers from its `status.tsv` (peak memory against memory asked
for, seconds), then `plants.tsv` and `animals.tsv`. `submit.sh` leaves out genomes already done,
so run it again after fixing a failure. Jobs run `OUT/bin/run_one.sh`, a copy made at each
submission, so the script in the repo can change while they run.
