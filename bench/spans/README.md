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
