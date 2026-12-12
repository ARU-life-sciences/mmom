# Read evidence on real genomes

Stage 3's checks on the five pilot genomes (Arabidopsis thaliana, carrot, Rhinanthus minor,
sycamore and mute swan), each scanned with its ToL HiFi k31 FastK table.

| Script | What it does |
|---|---|
| `run.sh NAME ASM KTAB DB BIN OUTDIR` | scans the assembly, then adds the read evidence with `mmom reads` (both timed); plants 10 transfers of each kind into the assembly (`mmom simulate`, no reads) and scans that with the real table, as a negative control |
| `ploidy.sh MANIFEST INDEX BIN OUTDIR` | `mmom scan --kmers` on one genome of `ploidy.tsv` (20 ToL genomes, 2x to 6x by GoaT), for the copies mmom measures |
| `ploidy.py MANIFEST OUTDIR RESULTS` | `ploidy.tsv`: per genome GoaT's 2n and ploidy, the depth, the copies measured and the fit's weights, unclear, false-duplication and excess-copies shares, events by haplotypes |
| `score.py OUT_ROOT RESULTS NAME...` | `genomes.tsv` (depth, calls, support, times), `pilot.tsv` (the ends of the 40 largest nuclear-hosted events beside the pilot's calls on its 40 largest loci), `negctl.tsv` (planted transfers and joins: how many are unsupported, and unsupported junctions away from every planted copy) |

Run as (single-core jobs start at once in `normal`):

```
bq -n 1 -m 16G -t 6h -J mmom_reads_ath -- $PWD/run.sh ath "$(tol -f ddAraThal4)" \
   "$(tol -k 'Arabidopsis thaliana')/fastk.ktab" /software/team301/mmom-db/viridiplantae BIN OUT
python3 score.py OUT results ath carrot rhinanthus acer swan
```

The swan takes `/software/team301/mmom-db/metazoa/Chordata`. Arabidopsis has no hap1 release, so
it takes its primary assembly, `tol -f ddAraThal4`.

## Results (2026-12-12)

Rerun with the polyploid build (copies measured, calls by haplotypes): the depths, calls, support
and negative control are those of 2026-12-11 but for the calls' names. False duplications were
then split from excess copies by `mmom reads` with the new build on the same scans (20 genomes and
5 negative controls): no other cell of any output changed.

`results/genomes.tsv` has each genome's depth, calls and times; `results/pilot.tsv` the ends of
the largest nuclear events beside the pilot's; `results/negctl.tsv` the negative control;
`results/tier2.tsv` Arabidopsis counted from its raw HiFi BAM instead of the table; and
`results/ploidy.tsv` the copies measured in 20 genomes (below).

The depth over all copies (both haplotypes) comes out within 0.4 of the pilot's in every genome (Arabidopsis
78.4, carrot 51.7, Rhinanthus 36.2, sycamore 31.4, swan 50.6, against 78, 52, 36, 31 and 51), from
the tables' histograms through mmkt's copy depth. At the ends of the 40 largest nuclear-hosted
events the calls are close to the pilot's at the ends of its 40 largest loci (Rhinanthus 63 all-haplotypes,
5 some-insert, 1 some-region, 6 unclear, 3 repeated of 80, against 68, 5, 1, 3 and 3; sycamore 34,
21, 10, 2, 6 of 78 against 36, 20, 9, 2, 10). Three of Rhinanthus's unclear ends were both at a
depth of 36, as were 40 more of its junctions: each has a crossing or flank count of 27, exactly
0.75 of 36 and under 0.75 of 36.2. Arabidopsis, an inbred line, has no event on one haplotype; carrot and sycamore,
heterozygous, have 644 and 556. Over all events,
carrot has one unsupported junction: the origin of its second mitochondrial circle (OZ463048.1,
70 kb), which no read closes. The other four have none.

In the negative control every planted join is unsupported: 114 of 114 in Arabidopsis, 116 in
carrot, 97 in Rhinanthus, 129 in sycamore and 42 in the swan. Away from the planted copies, 2 of
578,364 junctions are unsupported, both in carrot and both real places where
the reads lack the assembly's sequence: the same circle's origin, and the edge of a satellite on
an unplaced contig (CEWSEH010000014.1, read counts 0-2), tested because a planted copy's source
repeat lies there. Planted copies put into an organelle split the real events whose pieces span the
site, and those take the planted joins, so the events' support is not the measure. Of the 278
planted events found, 254 are unsupported. In 15 others the direction named the donor as
recipient (13 mito-in-plastid called MTPT, 2 nuclear-in-mito called NUMT), so the side tested is
native. The last 9 copies merged into a real NUMT, NUPT or MTPT within 2 kb (8 in Rhinanthus), and
only an event's outer ends are tested. In Rhinanthus one planted nuclear-in-mito copy of a
high-copy repeat made most of the scan's 85,751 events; their 473,914 junctions were tested, and
that whole scan took 23 min.

Times on one core (`times.tsv` in each output): the read step, `mmom reads` on the finished scan,
took 60-307 s (`reads_s`), a first run, almost all of it reading the table's pages from Lustre.
Run again with the pages cached it took 4-51 s (Arabidopsis 4, carrot 15, swan 20, Rhinanthus 43,
sycamore 50), most of it counting the junctions' k-mers in the assembly, which mmkt's
`count_set_seqs` does in about half the time of mmom's own counter before it (Rhinanthus 91 s,
sycamore 91 s), with the same counts. `/usr/bin/time` counts the table's mapped pages as resident
(up to 6.4 GB in sycamore). Counting from Arabidopsis's raw 10.3 GB BAM instead
(`mmom reads --reads BAM -t 4`, `results/tier2.tsv`) took 139 s and 490 CPU-seconds (0.1.0 on the same node
119-123 s; the rest is the variants counted for one copy's depth), gave the table's counts at every
junction (median ratio 1.000), a depth of 78.6 against 78.4, and the same call at 1,847 of 1,848
junctions (1 some-insert to some-region).

## Ploidy (2026-12-12)

```
bq -a 1-20 -n 1 -m 16G -t 4h -J mmom_ploidy -- $PWD/ploidy.sh $PWD/ploidy.tsv array BIN OUT
python3 ploidy.py ploidy.tsv OUT results
```

`ploidy.tsv` lists the five genomes above and 15 that GoaT gives as polyploid (4x to 6x; its
values include estimates), each a ToL release with its HiFi k31 table. mmom measures the genome's
copies of each place from the read counts of the assembly's single-copy k-mers (the top README's
read evidence), and `results/ploidy.tsv` has what it found.

Three genomes lie on four copies, their k-mers spread over one to four: downy birch (weights 0.31,
0.21, 0.21, 0.22 on one to four copies), nettle (0.27, 0.23, 0.20, 0.25) and St John's wort
(0.38, 0.24, 0.18, 0.16). Carrot and sycamore, the timothy grass, dog rose, white willow, creeping
buttercup, ivy and tufted hair-grass lie on two: heterozygous diploids, and polyploids whose
assemblies hold each subgenome once, so that each place has two copies (by GoaT's counts sycamore
and ivy are tetraploid, timothy hexaploid). Arabidopsis, Rhinanthus, the swan, groundsel, black nightshade,
fat hen, sheep's sorrel and common mallow have their k-mers on one copy (weight 0.995 or more):
inbred or selfing, they are taken as diploid. Cuckooflower (_Cardamine pratensis_, 2n = 58 in
GoaT, a polyploid complex) lies on three, its weights falling from one copy (0.48, 0.32, 0.14,
0.05): the copies the fit gives are the most with at least a quarter of the largest weight, and its
fourth is a tenth. Across the diploids, the most weight past two copies is 0.06 of the largest
(timothy's three), and in the tetraploids the least on the fourth is 0.43 of it (St John's wort).

St John's wort's and cuckooflower's histograms show one copy's peak only; their depth over all
copies is the multiple of it that the k-mers over the assembly give (66.3 and 66.9). In the
tetraploids 5-7% of the nuclear junctions are unclear, against 0-6% in the rest. Excess copies
(the crossing k-mers N times in the assembly and fewer in the reads) are 13-22% of the nuclear
junctions in nettle, St John's wort and cuckooflower, 34% in dog rose and 6.5% in willow, against
0-6% elsewhere. Few are clear false duplications, with the reads under N - 0.5 times one copy's
depth (0.7-0.8% in those three, 1.6% in dog rose, 3.5% in willow, 0-0.5% elsewhere). In the rest
the reads hold one copy's depth or more for each of the assembly's copies, so each could be real
on the assembled haplotype: in a heterozygous polyploid a duplication on some haplotypes falls
short of N times every copy, as a false duplication of a place on several does, and the reads
can't tell the two apart.
