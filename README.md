# mmom

My minimal organelle mapper: DNA shared between the nuclear, mitochondrial and plastid genomes
(or any other organelle) of one genome assembly. One Rust binary on the mm* crates: mmat
searches, mmft reads the sequences, mm-io writes a provenance line into every table.

mmom replaces onsm 0.1, which called minimap2 and samtools. The plan, and the pilot it rests on,
are in `docs/scope.pdf`. Stages 1 to 4 are here: compartments, organelle repeats, the search,
events, genes, which way each event's DNA moved, whether the reads hold each event's joins and
whole inserted stretches, and chains through the organelles' assembly graphs.

## Use

```
mmom scan GENOME.fa.gz -o OUT/ --db /software/team301/mmom-db/viridiplantae
```

`--db DIR` names a gene-set directory (`mito.hmm`, `plastid.hmm`, `nuclear.hmm`; `db/README.md`
says how they are built): Viridiplantae, or a metazoan phylum. `--genes NAME=FILE` gives or
replaces one compartment's set. The gene sets are optional; without them only the extent, mosaic,
copies and junction lines can give a direction, and ancient homology can't be told from transfer.

A ToL or other INSDC release names its organelles in the headers (`organelle: mitochondrion`,
`organelle: plastid:chloroplast`); `mmom check GENOME.fa.gz` shows what mmom finds. Otherwise give
them: `--organelle mito=MT.fa` (repeatable), or `--assign mito=ctg12,ctg40` for assembly
sequences. Organelle sequences are taken as circular unless listed with `--linear`.

mmom reports on stderr as the mm* tools do (mm-io's run log): a start line with the inputs and
threads, each step with the time since the start, a line every 30 seconds while `--span` reads
the reads, and a summary with the wall time, CPU time and peak memory (the number to size a job's
memory from). `-q` leaves only warnings and errors, `-v` adds details, and `--log FILE` keeps
everything, with clock times, in a file; `MM_LOG=quiet|verbose` sets the level for a pipeline.

mmom searches the organelles against the nucleus, and each organelle against the others (the
plastid against the mitochondrion), with mmat's dc-megablast (e-value 1e-10 or less, alignments of
100 columns or more). Alignments whose host sides (the nucleus; of two organelles, the
mitochondrion) are at most `--gap` (2,000) bases apart form one event, so a mosaic of several
pieces is one event.

Each organelle is also aligned with itself, as FastGA aligns a genome with itself (mmat's
`align`). Repeats of 99% identity or more (`--fold-identity`) and 100 columns or more, such as the
plastid's inverted repeat or the mitochondrion's large repeats, fold their later copy onto the
first. A nuclear copy of the IR then matches IRa and IRb, but it is one piece with an alternative
place, not two pieces. Organelle bases are counted with each repeat once, and an event on the
mitochondrion that lies in a second repeat copy is marked as a copy of the event at the first.

## Genes and direction

Gene sets are DNA profile HMMs in HMMER's format, one per family: OatkDB's mitochondrial and
plastid sets, and for the nucleus eukaryotic rRNA models built from Rfam and models of the nuclear
genes for the mitochondrial ATP synthase's alpha and beta subunits, which are homologous to the
organelles' atp1, atpA and atpB (built from Ensembl's orthologues: vertebrate or invertebrate, and
for plants the beta alone, their alpha being the mitochondrion's atp1). The sets compete: each
organelle is scanned with every set (the nuclear one too, so a nuclear rRNA gene in a plant
mitochondrion is called nuclear), and the nuclear side of an event below 90% identity
(`--homology-identity`) with the organelle families it carries and the nuclear models that match
those genes in their organelle (18S on `rrn18`, the beta subunit on `atpB`). Where the organelle
side carries a gene of the nucleus's set (a nuclear rDNA unit in a mitochondrion, which matches
every unit of every rDNA array), that gene's model is added and only the nuclear stretch of the
piece covering most of each carried gene is scanned: one unit says what all of them would. Where calls
overlap, the best-scoring one is kept with the set it came from, so a plastid gene in the
mitochondrion is marked as the plastid's.

Each event is then given a direction from five lines of evidence, six with a relative's genome
(`src/direction.rs` has the details). **Genes**: genes of one side's set (tRNAs left out), scored by bits times the share
carried, winning at twice the other's score; a gene of the other end's set within 100 bases of a
piece counts too. **Extent**: the pieces cover at least 20% of a compartment (`--extent-min`).
**Mosaic**: the host locus is built from separate places in one other compartment; only for
compartments that keep their gene order, the plastid and an animal's mitochondrion (plant
mitochondria rearrange; `--mosaic-in`). Places that 10 or more nuclear events share are a nuclear
repeat family's and don't count: in the organelles the copies line reads, and elsewhere where the
stretch carries under 100 bases of the organelle's own genes (nuclear DNA in an animal's
mitochondrion), so a NUMT the nucleus copied many times keeps its mosaic. **Copies**: at
least 10 nuclear events (`--copies-min`) share a gene-free stretch of the mitochondrion, so the
nucleus gave it; by default only when the assembly has a plastid (plant mitochondria take up
nuclear DNA; plastids almost never do, animal mitochondria don't; `--copies-in`). **Junction**: a nuclear copy spans the end of a plastid stretch in the mitochondrion, so its
plastid DNA came through the mitochondrion. **Relative**: a relative's genome has the
recipient's site empty and the donor's filled (next section). Lines that agree make the grade (one weak, two
moderate, three strong); lines that disagree make it conflicting; none, unresolved. When each side
carries only its own compartment's genes below 90% identity (nuclear 18S rRNA and organelle
`rrn18`, or `atp1` and `atpA`), the event is `homology`: shared ancestry, not a transfer.

One alignment can hold two transfers that meet. In milkweed (*Asclepias syriaca*) the plastid holds
mitochondrial DNA with an `rpl2` fragment beside its own `rpoC2`, and the mitochondrion holds that
`rpoC2` region as plastid DNA beside its own `rpl2`, so one 9.5 kb alignment runs over both. Where
an event's genes of the host's set and of the other's lie apart along it, the event is cut where
they meet (the alignments over that place cut in proportion), and each part gets its own direction.

An unresolved event between two compartments, one of which seldom takes up DNA, gets a `probable`
transfer: the plastid gave it (`probable NUPT` or `MTPT`), or in a genome without a plastid the
mitochondrion gave it to the nucleus (`probable NUMT`). This is a prior, not evidence, so the class
stays `unresolved`; `classes.tsv` counts them apart.

## A relative's genome

```
mmom scan GENOME.fa.gz -o OUT/ --db DIR --relative RELATIVE.fa.gz[=MYA]
```

An insertion changes the recipient's site and leaves the donor's as it was, so a relative that
split from this genome's lineage before the insertion has the recipient's site empty and the
donor's stretch filled; one that split after has both filled. mmom aligns the relative to the
genome as FastGA aligns genomes (mmat's `align`): the nucleus only in windows of 20 kb around the
nuclear events, and each organelle against the relative's of the same name (from its headers).
Each event's host site and other side (its largest piece; or the largest in an organelle whose site
is filled, where its pieces lie in two) is then `filled`, `empty` (other DNA between the flanks, if
any, under half the insert's length and sharing fewer than 10 16-mers with it), `diverged` (the
flanks far apart), `unclear`, `one` (an anchor on one side only) or `none`, from the alignments of at least
500 bases nearest the site on each side. Host empty and other filled: the host received the DNA
after the split; host filled and other empty: the other side did; both filled: the transfer is
older. The first two are the relative line's votes. It doesn't vote where 10 or more nuclear events
share one stretch of the mitochondrion (the copies line's families), as each nuclear copy's site
dates that copy, not the transfer.

The share of nuclear sites that are empty falls with the events' divergence, from near all for
young events to near none for old ones. Where it is one half (`split_divergence`, a logistic fit
on the log of the divergence over the events whose nucleus received the DNA, with a 95% bootstrap
interval, `-` at an end that lies past the youngest or oldest event; at least 5 empty and 5 filled
sites, and a split among the events' divergences) is the split on the events' clock, so each event's age can be given in splits. With the
split's date (`=MYA`, millions of years) that is in years, and the split gives the rate
(`implied_rate`) that dates every event when `--rate` isn't given. `--relative` repeats; each
relative is a line of its own, but they vote as one.

A relative can also be added to a finished run, without searching again:

```
mmom relative OUT/ RELATIVE.fa.gz[=MYA] [-o NEW/]
```

Every scan keeps what its slow steps found (the search's alignments and the gene calls, exactly)
in `state.tsv`, with its arguments and a fingerprint of the assembly's sequences. `mmom relative`
reads the assembly again (it must be unchanged, and where the scan found it), takes the rest from
the state, and rewrites the run's tables (or writes them to `-o`) as `scan --relative` would have:
byte for byte, apart from the provenance line. Relatives join those the run has; giving one again
replaces it, to add its date.

`relatives.tsv` also gives `flank_divergence`, the differences per aligned column of the anchors
(FastGA's, gaps included), which says how far the relative is but is not on the events' clock.
Sycamore (*Acer pseudoplatanus*, 1.26 Gb) against field maple (*Acer campestre*, 566 Mb) adds 70 s
on 4 threads (157 Mb of windows) and settles 2206 of 5082 nuclear sites, with the split at a
divergence of 0.043; carrot against parsnip, a deeper split, adds 83 s and settles 404 of 2822.
In mammals, red against grey squirrel settles 92 of 102 NUMT sites (9 young) with the split at
0.142, and two sister pipistrelles settle all 28 but find only 2 young NUMTs, too few to place it.
In insects the relative step takes seconds: the green-veined white's NUMTs are mostly younger than
its split from the small white (29 of 35 settled sites empty), a bumblebee's mostly older.
Nematodes carry few NUMTs (none in 12 of 23 ToL assemblies), and ToL's *Caenorhabditis* are too far
apart to anchor nuclear sites (4 of 174 in 52 pairs).
`docs/relative.pdf` has the design and the results; `bench/relative/` the prototype and the checks.

## How old

Each event's `divergence` is the substitutions per site between its two copies (Jukes-Cantor, from
the aligned bases; gaps left out). It counts the changes on both copies since the transfer, so with
the rate of the two lineages together (`--rate`, substitutions per site per year) it gives `age` in
years (or the rate a dated relative implies). In plants the nuclear copy changes far faster than the organelle one, and in animals the
mitochondrial one does, so the rate is the fast copy's. `ages.tsv` bins events by divergence for
each class: a pile of young events next to a long tail of old ones is the usual shape. With a
relative, its split is a bin edge too, and each bin says whether its transfers came after the split
or before it (`split`), with its bounds in units of the split (`splits_from`, `splits_to`). Copies made
within the nucleus after a transfer have the divergence of the transfer plus their own, and
divergence saturates past about 0.3, so the oldest bins are least sure.

Each event gets a class in the usual terms:

| Class | Path | What it is |
|---|---|---|
| `NUMT` | mito>nuclear | nuclear mitochondrial DNA |
| `NUPT` | plastid>nuclear | nuclear plastid DNA |
| `MTPT` | plastid>mito | mitochondrial plastid DNA |
| `NUMT+MTPT` | mito>nuclear, plastid>mito>nuclear | a NUMT carrying an MTPT: plastid DNA that reached the nucleus through the mitochondrion (not a NUPT) |
| `NUMT+NUPT` | mito>nuclear, plastid>nuclear | mitochondrial and plastid DNA in one nuclear locus, each from its own organelle |
| `mito-in-plastid` | mito>plastid | mitochondrial DNA in the plastid (carrot's inverted repeat); no established name |
| `nuclear-in-mito` | nuclear>mito | nuclear DNA in the mitochondrion (plant retroelement fragments); no established name |
| `homology` | - | homologous genes of two compartments, not a transfer |
| `unresolved`, `conflicting` | - | shared DNA whose direction one genome doesn't show (with a `probable` transfer where one side seldom takes up DNA), or whose lines disagree |

An event is one locus, not necessarily one transfer: pieces within `--gap` bases are one event,
and a NUMT copied within the nucleus after it arrived is several events. Transfer between species
(horizontal transfer) can't be told from transfer within the cell using one genome.

## Read evidence

```
mmom scan GENOME.fa.gz -o OUT/ --db DIR --kmers TABLE.ktab     (a k-mer table of the reads)
mmom scan GENOME.fa.gz -o OUT/ --db DIR --reads hifi.bam ...   (the reads themselves)
mmom reads OUT/ --kmers TABLE.ktab [-o NEW/]                   (added to a finished run)
mmom reads OUT/ --kmers TABLE.ktab --reads hifi.fa.gz ... --span   (and reads across stretches)
```

Where an inserted stretch meets its flank, the k-mers that cross the join occur only in reads from
that place. Their count is the nuclear depth for an insert on every haplotype, that share of it
for one on some (half for one on one of a diploid's two), and nothing for a join the assembly made
that no molecule has (a misassembly, or
an organelle read taken into a nuclear scaffold). mmom tests each event where its DNA went in: the
event's two ends on the host sequence when the host received it, each piece's two ends in the other
compartment when that did, and both sides when the direction is unknown. At each end it places the
breakpoint where the two copies stop matching (the alignment's end, moved on while the bases past
it still match, up to 50), and counts in the reads the k - 1 k-mers that cross it, 100 k-mers on
each side beyond a 20-base margin (the flank's and the insert's median), and the crossing and flank
k-mers' copies in the assembly, by compartment (mmkt's `Counter::count_set_seqs`). Nothing is
mapped.

`--kmers` takes a FastK or mmkt table (`NAME.ktab`, its `NAME.hist` beside it); ToL keeps a HiFi
k31 table for every species (`tol -k ID`). The depth of one copy of the nucleus comes from the
histogram's peaks, through mmkt's `Histogram::copy_depth`: the peak that puts the others on its
whole multiples. The histogram must hold at least half its k-mers above its error valley, and in a
scan a peak must lie within twice the k-mers per assembled base, or a whole multiple of one copy's
depth within a quarter of it (a polyploid's, whose higher copies' peaks may be too low to see);
otherwise the scan takes the depth from sampled k-mers as below (`reads.tsv` says why) and `mmom
graph` asks for `--depth`.
`--reads` takes FASTA, FASTQ, SAM, BAM or CRAM, and counts only the k-mers needed (mmkt's
`Counter::count_set`), k 31 unless `--reads-k`; with no histogram the depth of one copy comes from
the counts of 200,000 k-mers sampled along the nuclear assembly and of the variants of one in fifty
of them (the k-mers one substitution away that the assembly lacks: the other haplotypes' alleles),
which peak where a histogram's would. An organelle's depth is the median count of its k-mers.

The genome's copies of each place (`ploidy` in `reads.tsv`) come from the same sampled k-mers,
those single-copy in the assembly. A k-mer of the assembled haplotype is read once from each copy
of its place that holds it, from one (a variant of that haplotype alone) to all of them, so their
counts lie in bumps at one to all of the copies times one copy's depth. mmom fits them as such
(normal bumps on the multiples and a flat background, by expectation-maximisation) and takes the
most copies with at least a quarter of the largest bump's weight (`copies` in `reads.tsv` has the
weights). The reads' histogram alone can't tell this: a diploid's collapsed duplications and an
autotetraploid's copies both peak at four times one copy's depth, and an allotetraploid's k-mers
shared by its two subgenomes peak at twice the depth of either, though its assembly holds them
twice. An allopolyploid assembled by subgenome has two copies of each place, as a diploid has. An
inbred line's k-mers lie on one copy, and it is taken as diploid (`ploidy_from` says `assumed`).
`--ploidy` gives the copies, and `--depth` the depth over all of them.

Each end gets a call (`junctions.tsv`), with the haplotypes it is on (`haplotypes`, as `3/4`):
`all_haplotypes` (the crossing k-mers as deep as the flank), `some_insert` (a share as deep: the
insert on some of the haplotypes, one of a diploid's two), `some_region` (flank and crossing
k-mers alike at a share: the whole region on some), `repeated` (the crossing k-mers N times in the
nucleus and the reads as often, above 1.5 times the depth, or at a table's cap of 32,767),
`false_duplication` (N times in the nucleus, and the reads under N - 0.5 times one copy's depth:
each of the assembly's copies, were it real, would be on one haplotype at least, so one of them
has no reads of its own), `excess_copies` (N times in the nucleus, fewer in the reads but one
copy's depth or more for each: a false duplication of a place on several haplotypes, as Merqury
judges them, or a duplication on some of them, the assembled one among them, which the reads can't
tell apart),
`all_copies` or `some_copies` in an organelle, `unclear` (near halfway between two numbers of
haplotypes), `low` (below half of one copy's depth), `unsupported` (a quarter or more of the crossing k-mers absent from the reads; a real join misses
none) or `no_join` (a sequence end or a run of N). A copy of the crossing k-mers in another
compartment adds that compartment's depth to what the reads should hold (`elsewhere`; a plastid's
join inside a NUPT is in the nucleus's reads too), and the call is made on what is left. An
organelle's copies in its own assembly are not taken as copies in each molecule (carrot's two
mitochondrial circles share their DNA at one times the depth). An event's ends together give its `support`: `unsupported` if any end is,
then `false_duplication`, `excess_copies`, `some_copies`, `low`; else `all_haplotypes`, `some_haplotypes` or `repeated`
when its nuclear ends agree (with the haplotypes in `reads.tsv`), `all_copies` for organelle ends alone, and `mixed` otherwise. The
reads say whether a join is real and on how many haplotypes, not which way the DNA went, so the
support is kept apart from the direction and its grade.

`mmom reads` adds read evidence to a finished run from its `state.tsv`, as `mmom relative` adds a
relative: the tables are those `scan --kmers` (or `--reads`) would have written, byte for byte
apart from the provenance line. Given again, the new reads replace the old.

`--span` (with `--reads`, FASTA or FASTQ) also tests each stretch with the reads that cross it
whole, from one flank to the other (`spans.tsv`), which the k-mers crossing a join can't do where a
repeat or a copy elsewhere shares them. With `--kmers` as well, the k-mers come from the table and
only this pass reads the files. Anchors are one in eight of the k-mers in the kilobase of flank on
each side, at least 50 bp from the breakpoint (the bases an insertion deleted or duplicated lie
between), single-copy in the stretch's compartment, with any copies elsewhere bringing at most half
its depth (nuclear copies of a mitochondrial flank; never an organelle's copy of a nuclear one: the
reads from those copies cross the stretch too, as the copy has it, and the call allows for them,
`elsewhere`); a read holding two or more of them on each side, the same
way round, crosses the stretch. Its bases between the anchors nearest the insert are compared by
edit distance with the assembly's (`with` the insert) and with the insert cut out (`without`), or
are `other` (neither within 30 bases, for those an insertion deleted or duplicated, and 2.5% of
its length). A read shorter at the site must reach as far
past its anchors as one with the insert would need to, so long inserts aren't undercounted, and up to 200 reads per stretch are placed, those whose names hash
lowest, the same at any thread count. The share holding the insert gives the call:
`all_haplotypes` or `some_haplotypes` with the haplotypes (`M/P`, by the same rule as the k-mers'),
`unclear` (also where some reads hold it and most hold neither), `low`, `absent` (no read holds it
as assembled, whatever they hold instead, but see below for repeated anchors), `all_copies` or
`some_copies` in an organelle; `unsupported` where no read holds the insert and under a quarter of
the 20 or more reads expected cross (no read holds the assembly there; those crossing came from a
copy elsewhere); under 5 reads placed, `too_long` where the reads' lengths and the depth give fewer
than 5 crossing a stretch on every copy (`expected`), else `too_few`; and `no_anchors` where a side
has too few anchors (below).

A side's anchors must leave a read two whatever one base of it differs from the assembly (all but
the most that share a base): anchors packed together beside a repeat would be lost together from the
reads of a haplotype that differs there, leaving only the reads of the haplotype assembled. Where a
side has too few in its kilobase (a repeat beside the stretch, the plastid's inverted repeat), its
anchors are looked for again within 5 kb (`anchoring`; on a circle not across its origin farther
than the first look, nor round onto itself, as a sequence marked circular need not be read across
its origin): single-copy ones where there are enough (`far`; reads must then reach farther, and
`expected` follows the anchors), else ones up to 8 times in the compartment. A read crosses a site
with repeated anchors between the last left anchor before a right one, as across a graph walk below.
With one side repeated (`repeated`) the site is still one place. With both sides repeated (`copies`)
a read crosses only at the site's length, or its length without the stretch, and the reads cross
every copy of the site, which are tested together: `copies` gives those holding the stretch as
assembled and all of them (`H/C`: H from the k-mers across its breakpoints, C from those across the
site without it, or from the reads crossing, as many copies as they bring reads for, up to 8, where
that is more: paralogues too diverged to share a k-mer across the site are crossed and placed all
the same). The reads expected are C times one copy's, reads of a copy that hold neither arrangement
count as lacking the stretch, and the haplotypes are counted over the ploidy times C, the stretch
being on all of them when on as many as the H copies have. A site with one side repeated has its
copies counted from the reads too. A stretch in both copies of the plastid's inverted repeat is
`all_copies` at 2/2. The far look widens the stretch of assembly a call speaks for: a side anchored
only inside a neighbouring insert that no read holds leaves the stretch `unsupported`
(`bench/spans/`). With a side's anchors repeated and the copies not read together, reads holding
neither arrangement may be another copy's, or paired across one, so where most do and none holds the
stretch the call is `unclear`, not `absent`.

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
edge). The read step takes 5 to 135 s on one core, mostly reading the table's pages from Lustre;
counting from Arabidopsis's 10.3 GB HiFi BAM instead takes 139 s on 4 threads and gives the same
counts.

## Chains and organelle graphs

```
mmom scan GENOME.fa.gz -o OUT/ --db DIR --graph mito=asm.mito.gfa [--kmers TABLE.ktab]
mmom scan GENOME.fa.gz -o OUT/ --db DIR --chains --kmers TABLE.ktab      (chains, no graph)
mmom graph asm.mito.gfa --assembled asm.mito.ctg.fasta --kmers TABLE.ktab -o OUT/
           [--plastid PT.fa] [--nuclear GENOME.fa.gz] [--graph-depth D]  (no nuclear assembly needed)
```

Plastid DNA can reach the nucleus through the mitochondrion: an MTPT carried into the nucleus with
the mitochondrial DNA around it, a NUMT+MTPT. The junction line of the direction stage says so
when a nuclear event's mitochondrial piece runs across the end of a plastid stretch in the
mitogenome. A plant mitogenome recombines across its repeats, though, and the assembled sequence
is one of its forms: the join a nuclear insert carries may be one of another. `--graph NAME=FILE`
reads the organelle's assembly graph (GFA 1 as oatk, MitoHiFi or hifiasm write it, through
gfatk 0.9) and places each segment exactly on the assembled sequence, on either strand and over
the origin. A link whose segments follow one another there is `assembled`; one whose segments are
both placed, but never one after the other, is an `isoform` join, leaving the assembled sequence
at one place and going on at another; one from the end of a linear sequence to the start of one
is `open`, a join the contigs leave open (read as an isoform's); one touching a segment off the
assembled sequence is `unplaced`. The junction line then also accepts two mitochondrial pieces one after the other on
the host whose ends meet an isoform join (within `--min-len` bases), with a plastid stretch of the
mitochondrion reaching it; the vote reads `junction mito:SEQ:POS isoform u8+>u10- of E12`, and the
plastid is routed through the mitochondrion (`plastid>mito>nuclear`).

Inside an event of mitochondrial and plastid DNA, each place where a plastid stretch meets
mitochondrial DNA is an internal join (`chains.tsv`, with `--graph` or `--chains`). If the chain
was carried as a unit, the mitochondrion holds the same join: one alignment runs across it
(`assembled`), an isoform of the graph puts the two mitochondrial pieces together (`isoform`), or
nothing assembled does (`unassembled`); `no_mtpt` when the mitochondrion has no piece on the
plastid side. With reads, the k-mers crossing the join on the nucleus must be there (else
`unsupported`, the assembly's making), and the mitochondrion's would-be join (its bases each side,
the join put where the host agrees best with both pieces) is counted too: read above the
nucleus's share it is `organelle_reads` (a molecule the assembly and graph lack holds it), at the
nucleus's depth only `nuclear_level`, and absent `absent` (two inserts side by side, or a join the
mitochondrion has since lost). The reads give no direction vote.

A graph's segments below 0.2 of its depth (the length-weighted median of the segments on the
assembled sequence, or `--graph-depth`) are low; low segments linked to one another make a piece,
a side path when it is linked to the rest of the graph and at most 30 kb (as
plant_organellar_database's `qc_basic_stats` defines them). A side path is a minor form of the
organelle or a nuclear copy (a NUMT) the assembler took in. With reads, each piece's own k-mers
(those of no segment at the graph's depth) and the k-mers crossing each of its joins to the rest
of the graph, at the first base where it departs, are counted (`sidepaths.tsv`): `nuclear_copy`
at the nucleus's depth and held by the nuclear assembly, `nuclear_depth` at that depth without it
(or with no nuclear assembly), `minor_organelle` above it but under half the organelle's depth,
`organelle` at half or more, `plastid_copy` for plastid k-mers, `low`, `absent` (its k-mers or
every join missing from the reads: the graph made it), `shared` (no k-mer of its own: it differs
from the main paths only in how it joins sequence they hold, across a repeat longer than k, which
k-mers can't test). `mmom
graph` does this for a graph alone, its assembled sequence and a k-mer table, with the nuclear
depth from the table's histogram (or `--depth` where it has no clear peak).

With `--span` as well, the reads test each shared piece across the graph (`sidespans.tsv`), which
its k-mers can't. (A piece with k-mers of its own is often a near copy of a segment between the
same two, an allele or a nuclear copy, whose reads would cross its walk within the allowance a read
is placed by; its own k-mers test it.) Each walk from a segment at the graph's depth through the
piece into another
(up to 16 a piece; a piece linked on one side only has none) is tested like a stretch. Its middle
is the repeat the piece switches across, where the two segments' overlaps meet on the walk (as in
oatk's graphs), or else the piece's own bases. Its anchors are the k-mers of the kilobase of flank
either side that are once in its flanks, not in its middle and at most 8 times in the assembled
sequence with the low segments masked: the segments either side of a piece are often repeats, and
contigs resolved from such a graph can hold each link's overlap twice. So a read crosses a walk
only with anchors from both flanks, in order and as far apart as on the walk (or on the walk
without its middle), between the last left anchor before a right one (a small circle can hold a
flank twice in one read). The reads placed holding the walk, as a share of those crossing and over
the share of reads long enough to cross, give the depth of the molecules holding it, and its share
of the organelle's depth: `organelle` at half or more, `minor_organelle` below, `nuclear_depth` at
up to 1.5 times the nucleus's depth (a nuclear copy, or a form as rare), `low` under half a
haplotype's depth, `absent` where no read holds it and one haplotype's depth would give 5
crossing, `unclear` where most reads placed hold neither the walk nor the walk without its middle,
`too_few`, `too_long` or `no_anchors`. On simulated recombining repeats the share comes within 11%
of the planted one (`bench/spans/`).

## Outputs

All coordinates are 0-based and half-open (as BED). Each table starts with a `#mm {...}`
provenance line (leave it out with `--no-provenance`).

| File | One row per |
|---|---|
| `compartments.tsv` | sequence: compartment, length, circular, how it was assigned |
| `repeats.tsv` | organelle repeat folded: the copy kept, the copy folded onto it, strand, identity |
| `hits.tsv` | alignment (`H1`...): both sides, strand, identity, e-value, bits, its event, and the hit it repeats if it is an alternative place |
| `genes.tsv` | gene call: place, strand, the set that explains it best, family, model stretch covered, bits, e-value |
| `events.tsv` | event: host place, span, bases covered on each side, the largest share of one other compartment covered (`extent`, on the folded organelle), identity, divergence and age, its pieces, their alternative places, `copy_of`, the genes carried on each side, class, the probable transfer of an unresolved one, donor, recipient, path, grade and each line's vote |
| `events.HOST.bed` | event on that host compartment, as BED6 (score = identity × 10) |
| `summary.tsv` | host and other compartment: events, how many each way or without a direction, alignments (alternative places left out), bases, the other's folded length, host bases by identity |
| `classes.tsv` | class (unresolved ones by their probable transfer): events, how many weak, moderate and strong, host bases, median identity and divergence |
| `ages.tsv` | class and divergence bin: events and host bases, the bin in years with a rate, and with relatives in units of the split and on which side of each split it lies |
| `relative.tsv` | event and relative (with `--relative`): the host site's state there, the other side tested and its state, the call (`DONOR>RECIPIENT` after the split, `older`, or `-`), divergence, age in splits, and in years when dated |
| `junctions.tsv` | junction tested (with `--kmers` or `--reads`): event, side (`host`, `other`), compartment, sequence, end, breakpoint and how far it moved past the alignment, crossing k-mers counted and missing, the crossing, flank and insert k-mers' median counts, the crossing k-mers' copies in this compartment and the count copies elsewhere should give, the depth, crossing over depth, where the counts step, the call, the haplotypes it is on, and the event's support |
| `chains.tsv` | join inside a nuclear event of mitochondrial and plastid DNA (with `--graph` or `--chains`): event, class, grade, the join on the host, the plastid's side, what the mitochondrion holds of it, the isoform's link, the would-be mitochondrial join (`seq:pos:strand` out and in), then with reads the crossing k-mers on the nucleus (counted, missing, median count, copies in the nucleus and the mitochondrion), the same across the mitochondrion's would-be join, the depth and the call |
| `graph.tsv` | segment of each graph (with `--graph`): length, depth from its tags and over the graph's, low, its piece, where it lies on the assembled sequence |
| `links.tsv` | link of each graph: overlap, `assembled`, `isoform`, `open` or `unplaced`, whether the assembled sequence holds the overlap twice, and an isoform's out and in places |
| `sidepaths.tsv` | low piece of each graph: segments, bases, depth and ratio, embedded (a side path), bases on the assembled sequence, links to the rest; with reads its own k-mers, their median count, the organelle's and nucleus's depths, the shares in the nuclear assembly and the plastid, joins tested and unsupported, the verdict |
| `sidespans.tsv` | walk through a shared side path (no k-mer of its own) tested with the reads crossing it whole (with a graph and `--span`): compartment, piece, its segments, the middle's bases, anchors on each side, reads expected to cross at the organelle's depth and found crossing, reads placed and of them holding the walk, the walk without its middle, or neither, the depth of the molecules holding it, the organelle's and nucleus's depths, its share of the organelle's, the call |
| `spans.tsv` | stretch tested with the reads crossing it whole (with `--span`): event, side, compartment, sequence, the two breakpoints and the bases between, anchors on each side, where they were found (`near`, `far`, `repeated`, `copies`), the site's copies holding the stretch and all of them, reads expected to cross and found crossing, reads placed and of them holding the insert, the site without it, or neither, the share holding it, the depth and the depth copies of its anchors elsewhere bring, the call and the haplotypes |
| `reads.tsv` | the reads: table or files, k, where the depth came from and the histogram's peaks, the depth over all the copies and of one, the copies and where they came from with the fit's weights, each organelle's depth, events and junctions tested, junctions by call, events by support and by haplotypes |
| `state.tsv` | not a table: what `mmom relative` and `mmom reads` need (the scan's arguments and directory, the compartments' fingerprints, the search's alignments and the gene calls) |
| `relatives.tsv` | relative: its file and date, organelles compared, nuclear bases aligned, nuclear sites in each state, calls each way, the anchors' divergence, the split on the events' clock with its interval, the rate it implies |

## Measuring it: planted transfers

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

## How well it works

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

## Install

Binaries for Linux (x86_64) and macOS (Apple silicon and Intel) are on the
[releases page](https://github.com/ARU-life-sciences/mmom/releases). Or, with Rust 1.91 or later:

```
cargo install mmom
```

From a clone, `cargo build --release` puts the binary in `target/release/mmom`. The gene sets
are built separately (`db/README.md`).
