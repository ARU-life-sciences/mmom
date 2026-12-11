# Read evidence on real genomes

Stage 3's checks on the five pilot genomes (Arabidopsis thaliana, carrot, Rhinanthus minor,
sycamore and mute swan), each scanned with its ToL HiFi k31 FastK table.

| Script | What it does |
|---|---|
| `run.sh NAME ASM KTAB DB BIN OUTDIR` | scans the assembly, then adds the read evidence with `mmom reads` (both timed); plants 10 transfers of each kind into the assembly (`mmom simulate`, no reads) and scans that with the real table, as a negative control |
| `score.py OUT_ROOT RESULTS NAME...` | `genomes.tsv` (depth, calls, support, times), `pilot.tsv` (the ends of the 40 largest nuclear-hosted events beside the pilot's calls on its 40 largest loci), `negctl.tsv` (planted transfers and joins: how many are unsupported, and unsupported junctions away from every planted copy) |

Run as (single-core jobs start at once in `normal`):

```
bq -n 1 -m 16G -t 6h -J mmom_reads_ath -- $PWD/run.sh ath "$(tol -f ddAraThal4)" \
   "$(tol -k 'Arabidopsis thaliana')/fastk.ktab" /software/team301/mmom-db/viridiplantae BIN OUT
python3 score.py OUT results ath carrot rhinanthus acer swan
```

The swan takes `/software/team301/mmom-db/metazoa/Chordata`. Arabidopsis has no hap1 release, so
it takes its primary assembly, `tol -f ddAraThal4`.

## Results (2026-12-11)

`results/genomes.tsv` has each genome's depth, calls and times; `results/pilot.tsv` the ends of
the largest nuclear events beside the pilot's; `results/negctl.tsv` the negative control;
`results/tier2.tsv` Arabidopsis counted from its raw HiFi BAM instead of the table.

The depth over both haplotypes comes out as the pilot's in every genome (Arabidopsis 78, carrot 52,
Rhinanthus 36, sycamore 31, swan 51), from the tables' histograms. At the ends of the 40 largest
nuclear-hosted events the calls are close to the pilot's at the ends of its 40 largest loci
(Rhinanthus 66 both, 5 one-insert, 1 one-region, 3 unclear, 3 repeated of 80, against 68, 5, 1, 3
and 3; sycamore 34, 21, 10, 2, 8 against 36, 20, 9, 2, 10). Arabidopsis, an inbred line, has no
event on one haplotype; carrot and sycamore, heterozygous, have 646 and 556. Over all events,
carrot has one unsupported junction: the origin of its second mitochondrial circle (OZ463048.1,
70 kb), which no read closes. The other four have none.

In the negative control every planted join is unsupported: 114 of 114 in Arabidopsis, 116 in
carrot, 97 in Rhinanthus, 129 in sycamore and 42 in the swan. Away from the planted copies, 2 of
578,152 junctions are unsupported, both in carrot and both real places where
the reads lack the assembly's sequence: the same circle's origin, and the edge of a satellite on
an unplaced contig (CEWSEH010000014.1, read counts 0-2), tested because a planted copy's source
repeat lies there. Planted copies put into an organelle split the real events whose pieces span the
site, and those take the planted joins, so the events' support is not the measure. Of the 278
planted events found, 254 are unsupported. In 15 others the direction named the donor as
recipient (13 mito-in-plastid called MTPT, 2 nuclear-in-mito called NUMT), so the side tested is
native. The last 9 copies merged into a real NUMT, NUPT or MTPT within 2 kb (8 in Rhinanthus), and
only an event's outer ends are tested. In Rhinanthus one planted nuclear-in-mito copy of a
high-copy repeat made 82,012 events; the read step tested their 473,890 junctions in 297 s, and
that whole scan took 30 min.

Times on one core (`times.tsv` in each output): the read step, `mmom reads` on the finished scan,
takes 5-135 s, almost all of it reading table pages from Lustre (Arabidopsis 116 s on a first run, 5 s when the pages were cached,
with 3 s of CPU). `/usr/bin/time` counts the table's mapped pages as resident (up to 6.3 GB in
sycamore); LSF charged 0.5-2 GB. Counting from Arabidopsis's raw 10.3 GB BAM (`mmom reads --reads
BAM -t 4`) took 139 s and 362 CPU-seconds and gave the table's counts at every junction (median
ratio 1.000), a depth of 79 against 78, and the same call at 1,826 of 1,830 junctions (3 both to
unclear, 1 one-insert to one-region).
