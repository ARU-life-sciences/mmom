# How well mmom works

The checks against truth, and the results behind the README's numbers. Each benchmark has its
scripts and a README in `bench/` (`known`, `controls`, `simulate`, `spans`, `reads`, `relative`,
`chains`, `pilot`).

## Summary

Three checks against truth (`bench/known`, `bench/controls`, `bench/simulate`). On human
T2T-CHM13 (3.1 Gb) mmom took 97 s on one core (1.5 GB). It found every NUMT of 1 kb or more in a
published catalogue (Tian et al. 2023; 149 of 149), 201 of the 236 of 300 to 1,000 bp and 90.6% of
the catalogue's bases, with no event outside it, and its ends lie a median 1 base from the
catalogue's. Shuffled organelles give nothing (six runs). Organelles from the other kingdom give
deep homology of COX1 inside real NUMTs, and three matches to the nuclear ATP synthase genes,
which the nuclear set's models of those genes call homology.
Planted transfers are found at 94 to 96% in two plants (Arabidopsis 380 of 404, carrot 387 of 403)
and 89% in a mammal (322 of 360), and the gate (95% of planted copies of 300 bp or more at 85% or
more found) passes in all three. The reads say whether each is there and on how many haplotypes:
spans (`--span`) get 313 of 400 planted transfers right in three simulated plants, against 247 by
the k-mers at their joins (`bench/spans/`), and an organelle graph's recombinant side pieces are
read back within 11% of their planted shares (`bench/spans/`).

## Relatives

Sycamore (*Acer pseudoplatanus*, 1.26 Gb) against field maple (*Acer campestre*, 566 Mb) adds 70 s
on 4 threads (157 Mb of windows) and settles 2206 of 5082 nuclear sites, with the split at a
divergence of 0.043; carrot against parsnip, a deeper split, adds 83 s and settles 404 of 2822.
In mammals, red against grey squirrel settles 92 of 102 NUMT sites (9 young) with the split at
0.142, and two sister pipistrelles settle all 28 but find only 2 young NUMTs, too few to place it.
In insects the relative step takes seconds: the green-veined white's NUMTs are mostly younger than
its split from the small white (29 of 35 settled sites empty), a bumblebee's mostly older.
Nematodes carry few NUMTs (none in 12 of 23 ToL assemblies), and ToL's *Caenorhabditis* are too far
apart to anchor nuclear sites (4 of 174 in 52 pairs).

## Read evidence

### k-mers across the joins

On planted transfers (`tests/reads.rs`: 20 into a random genome, reads at a depth of 60 over both
haplotypes; 13 transfers on both, 2 on one haplotype, 5 in no read), every one gets the right
support, from the reads and from a table made of them, which count every junction alike. In a
planted tetraploid (16 transfers, reads at a depth of 80 over four haplotypes 0.2% apart; 7
transfers on one, 4 on two, 1 on three, 2 on all four and 2 in no read), mmom measures four copies
with nothing given, from the table and from the reads alone, and 15 of the 16 transfers get the
right haplotypes; the other, on all four, has one end counted at 55 against a flank of 80, so 3/4.
The haplotypes counted are those that hold a join's exact sequence: a variant within about 15
bases of the join on another haplotype takes that haplotype's crossing k-mers away, which in a
very heterozygous polyploid will happen often. On 20 ToL genomes, 15 of them polyploid by GoaT
(`bench/reads/`, `results/ploidy.tsv`), downy birch, nettle and St John's wort come out at four
copies, eight (heterozygous diploids, and polyploids assembled by subgenome) at two, eight inbred
or selfing at one (taken as two), and cuckooflower, a polyploid complex, at three. On the
five pilot genomes with their ToL tables (`bench/reads/`), the ends of the largest nuclear events
get calls very close to the pilot's: in Rhinanthus 66 all-haplotypes, 5 some-insert, 1 some-region, 3 unclear
and 3 repeated of 80, against the pilot's 68, 5, 1, 3 and 3; in sycamore 34, 21, 10, 2 and 8
against 36, 20, 9, 2 and 10. Arabidopsis, an inbred line, has no event on one haplotype. As a
negative control, 10 transfers of each kind were planted into each assembly and scanned with its
real reads, which never held them: all 498 planted joins tested in the five genomes are
unsupported, and only 2 of 578,152 other junctions are, both places where the reads lack the
assembly's own sequence (the origin of carrot's second mitochondrial circle, and a satellite's
edge). The read step takes 5 to 135 s on one core, mostly reading the table's pages from a networked file system;
counting from Arabidopsis's 10.3 GB HiFi BAM instead takes 139 s on 4 threads and gives the same
counts.

### Reads across whole stretches (`--span`)

Planted in two real assemblies (`bench/spans/`: Arabidopsis as a diploid at a depth of 30 and as
a tetraploid at 60, carrot at 30; reads of 10-20 kb; some transfers on some haplotypes, a tenth in
no read), spans get 313 of 400 transfers right, against 247 by the k-mers at their joins, and never
put an insert on all haplotypes that is on some, or the reverse (211 transfers). On twenty ToL
genomes' own HiFi reads they call 81% of the nuclear stretches (64,774 of 79,719) and put 99.7% of
the organelle ones on all copies; they settle 98% of the stretches whose two ends the k-mers call
differently. What they can't test: stretches whose flanks are repeated more than 8 times even 5 kb
out (`no_anchors`, most of the rest), stretches longer than the reads cross often enough
(`too_long`), and the ends of an organelle sequence marked circular whose origin no read crosses
(`unsupported` beside it: list it with `--linear`). On one core the pass reads 13 to 68 Mb of reads
a second: 3.5 minutes for Arabidopsis (14 Gb), 51 minutes on average, 3.9 hours for Ranunculus
(355 Gb), in under 3 GB; threads (`-t`) share the reads' placing.

### Organelle graphs

On simulated recombining repeats the share comes within 11%
of the planted one (`bench/spans/`).

## Planted transfers: `mmom simulate`

```
mmom simulate GENOME.fa.gz -o SIM/ [-n 20] [--length 100-20k] [--identity 75-100] [--seed 1]
```

copies stretches of one compartment, mutates them (substitutions and indels of 1-3 bp) and
inserts them into another, at known places: nuclear-in-mito, MTPT, mito-in-plastid, NUMT+MTPT (a
mitochondrial stretch holding a planted MTPT), NUMT, NUPT and mosaic NUMT. It writes the edited
assembly (`genome.fa`) and `truth.tsv`, one row per planted transfer with the class mmom should
give it. `--reads 30` also writes HiFi-like reads (`reads.fa`, 10-20 kb, 0.1% substitutions) at a
depth of 30 over the nucleus's two haplotypes (`--ploidy`, up to 8), each 0.2% from the first,
the assembly's (`--het`), and at 10 times that for the organelles (`--organelle-depth`). A quarter
of the transfers into the nucleus are on some of the haplotypes only (`--some-haplotypes`: the
first and, in a polyploid, up to all but one of the others), and a tenth of all are in no read
(`--unread`), as a misassembly would be; `truth.tsv`'s `reads` column says which (`1/2`, `2/2`,
`all` in an organelle, `none`). The reads
come from a random stream of their own, so the assembly and its truth are the same with them or
without. `bench/simulate/` scans the result and scores recall and class by kind, length and
identity (see its README).

`--kinds numt+mtpt-isoform` (not planted by default) copies a planted MTPT exactly, without the
mitochondrial DNA around it, followed by a mitochondrial stretch from elsewhere: the join it
carries is a recombination isoform's, which the assembled mitogenome lacks. It also writes the
mitochondrion's graph with that isoform's links (`mito.gfa`, for `scan --graph`), and with
`--reads` reads of each isoform's join at a share of the organelle's depth (`--isoform-depth`,
0.25).

Two options plant truth for reads that cross a whole site. `--site-changes 20` makes each
insertion change its site, drawn evenly: nothing, a deletion of 1-20 host bases where the copy goes
in, or a duplication of the 1-20 bases before it after the copy. The haplotypes without the copy
have the site as it was, and `truth.tsv` gains a `site` column (`-`, `deletion:N`,
`duplication:N`). `--recombining 5` plants five pairs of exact repeats in the mitochondrion
(`--repeat-length 100-1500`). With `--reads`, the reads hold each pair's two recombinant
arrangements at a share of the organelle's depth (`--recombinant 0.02-0.15`, drawn per pair).
`mito.gfa` gives each its side piece, 500 bp either side of the repeat, at that share of the
graph's depth: a low piece with no k-mer of its own. `repeats.tsv` has each pair's copies, its
share, and the share of reads across a copy that are recombinant, share / (1 + share).

`--split-identity 95` also makes a relative's genome (`relative.fa`): transfers at or below 95%
identity are planted before the split (`--before`, the share of each kind, 0.5), so in both genomes,
and the rest after it, in `genome.fa` only. The relative loses a share of the earlier copies
(`--losses`, 0) and takes substitutions at `--relative-divergence` (0.03). `truth.tsv` says for each
transfer `when` (before or after) and what the relative has at its site (`filled`, `empty`, or
`lost`).
