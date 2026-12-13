# Spanning reads: which sites whole reads could test

Step 1 of the spanning-read tier (docs/scope.typ, stage 3): before any code, how many of the
sites mmom tests are short enough for HiFi reads to cross whole, with flank to anchor them on
both sides. It is reckoned from each genome's read lengths and depth, not counted from reads.

| Script | What it does |
|---|---|
| `readlen.sh NAME KTAB OUTDIR` (or `LIST array OUTDIR`) | the read lengths of the HiFi reads ToL keeps beside the k31 table (`pacbio/fasta/*.trim.fasta.gz`), in 500-bp bins (`mmft len`) |
| `spannable.py READLEN SCAN_DIR RESULTS [ANCHOR]` | the tables below, from those bins (or `results/readlen_bins.tsv`) and one `mmom scan --kmers` per genome |

Run as (single-core jobs; the scans are `bench/reads/ploidy.sh`'s, 20 genomes):

```
{ tail -n +2 ../chains/manifest.tsv | cut -f1,5; tail -n +2 ../reads/ploidy.tsv | cut -f1,6; } > LIST   # name, ktab
bq -a 1-38 -n 2 -m 2G -t 4h -J spans_readlen -- $PWD/readlen.sh LIST array READLEN_DIR
bq -a 1-20 -n 1 -m 16G -t 6h -J spans_scan -- $PWD/../reads/ploidy.sh $PWD/../reads/ploidy.tsv array BIN SCANS
python3 spannable.py READLEN_DIR SCANS results
```

A site of S bases is crossed by d·F(S) reads, d the depth there and F(S) = Σ max(0, l − S + 1) / Σ l
over the reads' lengths l. A tested stretch (an event's left and right ends in the compartment it
sits in, from `junctions.tsv`: a NUMT's in the nucleus, a nuclear-in-mito insert's in the
mitochondrion) of L bases needs S = L + 2 kb (1 kb of flank each side); a graph side piece's
switch across a repeat of R bases needs S = R + 2 kb. In the nucleus the depth is one copy's (per
haplotype); in an organelle, the organelle's.

## Results (2026-12-13, mmom 0.2.0)

`results/readlen.tsv`: the 38 genomes' HiFi reads average 7.8–16.9 kb (N50 bins 8–18 kb), so
F(10 kb) is 0.02–0.43 and F(20 kb) at most 0.07. The shortest are Juncus conglomeratus,
Selaginella selaginoides and Azolla filiculoides (means 7.8, 8.1 and 8.7 kb).

`results/spannable.tsv`: the tested stretches are short. Their median length in the nucleus is
115–208 bp in 19 of the 20 genomes (the swan's eight, 1,024), and the 90th percentile under
2.1 kb in all but the swan. So 94.6–100% of the nuclear stretches in every genome but the swan
would get 5 or more spanning reads per haplotype (senecio 94.6% and chenopodium 95.6% the
lowest; the swan 6 of 8), and every organelle stretch would, at the organelle's depth.

`results/spannable_calls.tsv`: by the k-mers' call at each nuclear end, the share in stretches
with 5 or more spanning reads per haplotype is 97.9–100% for every call: 5,090 of 5,195 unclear
ends, 9,382 of 9,509 excess-copies ends, 16,523 of 16,886 some-insert ends. Only the 177 ends at
a sequence end or run of N (`no_join`) mostly lie in stretches too long (147).

`results/sidepieces.tsv`: the 300 graph side pieces with no 31-mer of their own (17 graphs) need
their longest switch repeat (median 479 bp, at most 1,328) crossed. At the organelles' depths
every one gets 216 reads or more across it (median 2,946), so a side arrangement in 2.3% of the
molecules would show in 5 reads at the worst (Vandenboschia speciosa, organelle depth 292) and in
0.17% at the median.

What this leaves out: reads must be placed at the site, by flank sequence single-copy in the
assembly. A stretch in a repeat (50,857 ends are `repeated`) has its spanning reads, but unique
flank may lie further out than 1 kb, and some copies may have none within a read's length. The
reads that can really be anchored are counted in step 3, on the same genomes.

## Step 3: nuclear inserts, against a truth and on the pilot genomes

`mmom scan --span` / `mmom reads --span` (src/spans.rs) test each stretch with the reads that
cross it whole: anchors from the kilobase of flank either side, one pass over the reads, up to
200 reads per stretch placed by edit distance as holding the insert or the site without it.

| Script | What it does |
|---|---|
| `truth.sh NAME ASM GENE_SETS BIN OUTDIR [PLOIDY] [THREADS] [DEPTH]` | plants 20 transfers of each kind in a real assembly (`mmom simulate --site-changes 20 --seed 11`), makes reads (10–20 kb, depth DEPTH over PLOIDY haplotypes, some transfers on some haplotypes, a tenth in no read) and scans them with `--span` |
| `truth.py RESULTS RUN...` | `truth_transfers.tsv` (each planted transfer, its event, span call and k-mer support) and `truth.tsv` (per genome and truth class: right by spans, right by k-mers, and how the rest went) |
| `pilot.sh MANIFEST INDEX BIN SCANS OUTDIR [THREADS]` | `mmom reads --span` on a pilot genome's step-1 scan, with its k31 table and its own HiFi FASTA |
| `pilot.py PILOT_DIR RESULTS` | `pilot.tsv` (reads, time, memory, stretches by call; each stretch once) and `pilot_kmer_vs_span.tsv` (nuclear stretches by the k-mers' call at both ends and the span call) |

Run as (yesterday queue: single- and two-core jobs start at once there; the normal queue's
multi-core jobs waited hours):

```
bq -q yesterday -n 2 -m 8G -t 12h -J spans_truth_ath -- $PWD/truth.sh ath ASM DB BIN TRUTH 2 2 30
bq -q yesterday -n 2 -m 8G -t 12h -J spans_truth_carrot -- $PWD/truth.sh carrot ASM DB BIN TRUTH 2 2 30
bq -q yesterday -n 2 -m 8G -t 12h -J spans_truth_ath4 -- $PWD/truth.sh ath_tetraploid ASM DB BIN TRUTH 4 2 60
python3 -B truth.py results TRUTH/ath TRUTH/ath_tetraploid TRUTH/carrot
bq -q yesterday -a 1-20%5 -n 1 -m 4G -t 24h -J spans_pilot -- $PWD/pilot.sh $PWD/../reads/ploidy.tsv array BIN SCANS PILOT 1
python3 -B pilot.py PILOT results
```

### Against the truth (2026-12-13)

`results/truth.tsv`. A transfer counts as right by spans when its event's stretch over the copy
gets the call the simulation implies: `absent` for a copy in no read, `some_haplotypes M/P` or
`all_haplotypes P/P` by the haplotypes holding it, `all_copies` in an organelle. By k-mers, when
the event's support from its junctions says the same. Of the planted transfers, 125 of 132 are
found in Arabidopsis and 131 of 136 in carrot.

| Genome | Transfers | Right by spans | Right by k-mers |
|---|---|---|---|
| Arabidopsis, diploid, depth 30 | 132 | 96 | 88 |
| Arabidopsis, tetraploid, depth 60 | 132 | 99 | 75 |
| carrot, diploid, depth 30 | 136 | 75 | 84 |

Spans do better where the k-mers' counts are clouded. In the tetraploid, 42 of the 56 inserts on
all four haplotypes are right by spans and 28 by k-mers, whose two ends disagree in 9 of them
(3/4 at one, 4/4 at the other). In the organelles, 34 of 42 are right by spans in Arabidopsis
and 23 by k-mers. The k-mers call `some_copies` for 6 of them there and 16 in carrot; where a
flank is read from a second copy too, the crossing k-mers come out at half the flank's count
(carrot's P3: 256 against 555).

They fail in four ways:
- **Too long.** Inserts of 11–22 kb (the NUMT+MTPT chains) give `too_long` with reads of 10–20 kb.
- **No anchors.** No single-copy k-mer in a kilobase of flank: 8 in Arabidopsis, 41 in carrot.
  In carrot, the second mitochondrial circle (110 kb) repeats part of the first, so every k-mer
  of those flanks has two copies in the mitochondrion (checked on P3: 50 of 50 sampled k-mers
  once on each circle). The others (MTPTs, mito-in-plastid copies, nuclear stretches) were not
  checked one by one. Copies in another compartment are allowed while they bring at most half
  the stretch's depth, and the call allows for their reads (the `elsewhere` column). With that
  allowance at a tenth, a quarter and a half, Arabidopsis's diploid run got 84, 93 and 95 right,
  the gain all in the organelles (24, 32, 34 of 42); the half is kept (96 with the final calls).
- **Untested.** 6–11 per genome: the direction step tested the donor's side, or the copy lies
  inside a larger event whose outer ends are tested.
- **A stretch that is not the insert.** A stretch longer than the copy (the event joined it with
  neighbouring homology) leaves reads without the copy matching neither arrangement (`other`), and
  is `absent` if none holds it (it is). One piece of a mosaic NUMT leaves the reads with the whole
  mosaic missing as `other` too: P127 in Arabidopsis, 11 with it and 13 other, is `unclear`.

Each distinct stretch is tested once, however many events share it: carrot's planted nuclear
repeat in the mitochondrion made 16,405 events with 86,476 stretches tested but 10,041 distinct,
and the span step took 349 s on 2 cores (1,582 s before). Rows sharing a stretch were already
identical in the runs without this (76,436 in carrot).

### On the pilot genomes (2026-12-13)

`results/pilot.tsv` and `results/pilot_kmer_vs_span.tsv`: `mmom reads --span` on each pilot
genome's step-1 scan with its own HiFi reads, one core each. Nineteen of the twenty are in;
Ranunculus (8.6 Gb, tetraploid) is still running. Each distinct stretch is counted once.

Of 70,850 nuclear stretches, spans give a call on haplotypes for 52,797 (75%): 47,024 on all
haplotypes, 3,020 on some, 2,744 unclear, 4 low and 5 absent. The rest are 17,503 with no
anchors, 341 too long, 169 with too few reads and 40 unsupported. The share called runs from a
third (Malva 0.33, Cardamine 0.36) to 0.95 (Solanum); the low ones are the genomes whose
transfers sit in repeats (Malva 1,566 of 2,379 without anchors). Of 48,548 organelle
stretches, 43,991 (91%) are `all_copies`, 5 `some_copies`, 35 unsupported and 4,517 without
anchors. Reads hold nearly every insert as assembled (9 low or absent of 52,797 called), though
these are the reads the assemblies were built from.

Against the k-mers' call at the stretch's two junctions (pooled):

| K-mer call | Stretches | Called by spans | Span calls |
|---|---|---|---|
| all_haplotypes | 20,042 | 19,743 | 19,478 all, 126 some, 139 unclear, 171 no anchors |
| mixed (the two ends disagree) | 19,577 | 18,594 | 15,785 all, 1,467 some, 1,338 unclear, 771 no anchors |
| repeated | 19,879 | 4,434 | 4,371 all, 15,329 no anchors |
| some_region | 5,282 | 5,275 | 3,511 all, 890 some, 874 unclear |
| excess_copies | 2,642 | 1,673 | 1,609 all, 951 no anchors |
| some_insert | 2,259 | 2,116 | 1,464 all, 406 some, 243 unclear |

Spans settle most of what the k-mers leave open: 95% of the stretches whose ends disagree, and
4,434 of the repeated ones, whose flanks have single-copy k-mers a kilobase out though the
junction itself is repeated. Where the k-mers call all haplotypes, spans agree for 97%. They
disagree most where the k-mers see the insert on only some haplotypes: spans call 4,975 of those
7,541 stretches on all. In the simulations spans never confused all with some in 211 transfers,
while the k-mers called 6 of the tetraploid's 56 inserts on all haplotypes `some_haplotypes`;
real haplotypes may differ in ways the simulation does not plant.

The span step took 306 s (Arabidopsis, 14 Gb of reads) to 8,254 s (Deschampsia, 369 Gb) on one
core, 29–89 Mb of reads a second. The `maxrss_gb` column (`/usr/bin/time`) counts the pages of
the gzipped read files that mmft maps, up to 17 GB; LSF's measure stayed under the 4 GB asked
(Deschampsia 1.7 GB).
