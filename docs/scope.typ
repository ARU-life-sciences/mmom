#import "@local/report:0.1.0": *

#show: report.with(
  title: "mmom: DNA moved between the nucleus and the organelles, from one genome",
  subtitle: "A scope for rebuilding onsm as mmom, one Rust binary on the mm* crates",
  abstract: [
    mmom should find every stretch of DNA shared between the nuclear, mitochondrial and plastid
    genomes of one assembly (or any other organelle), say which way it moved and how sure that is,
    and check each copy against the reads. It should be fast enough to run on the 731 plants that
    have all three genomes from one individual and on 2,000 or more animals. Today's onsm (0.1.1) does none of this reliably. It calls minimap2
    and samtools, compares the nucleus with the mitochondrion only, reports one row per
    alignment rather than one per event, and tries to read direction from read depth, which
    cannot give it. This scope rebuilds it as one binary on the user's own crates. mmat finds the
    shared sequence. mmhm with OatkDB's gene models says which genes each copy carries, which is
    where direction comes from. mmkt checks each junction against the read k-mer tables that
    ToL already keeps, so no reads are mapped. mmbt, mmft, mmst, gfatk and mm-io do the
    rest. What none of them does yet (the event model, organelle repeat folding, the direction rules,
    junction evidence, a simulator for the truth set, and the comparison across species) is built in mmom, or in the crate where
    it belongs. A pilot on five ToL genomes settled the engine: `mmat search` took under a CPU-minute per Gb
    of nuclear genome, ran faster than FastGA on all five, and found nearly all it found and more. The pilot also showed that
    the read k-mer table confirms every junction of the 40 largest loci per genome, tells one haplotype
    from two, and singles out repeated and possibly duplicated loci.
  ],
  toc: true,
)

#show figure.where(kind: table): set block(breakable: true)

= What mmom is for <aims>

Three questions are asked of every stretch of sequence that two compartments of one genome share,
and the design keeps them apart because they need different evidence:

+ *Where is the shared sequence?* A homology search between compartments: the organelles against
  the nucleus, and the organelles against each other. This is the expensive step at Gb scale, and the
  one where sensitivity decides how far back in time the survey reaches.
+ *Is each copy real?* An assembly can hold a copy that is not in the cell: a plastid contig left
  among the nuclear scaffolds, a NUMT-derived path taken into an organelle graph, a chimeric
  join. Reads answer this: if the junction between a nuclear flank and an organelle-derived insert
  is real, its k-mers occur in the reads at nuclear depth, and on one haplotype or both.
+ *Which way did it move?* The answer lies in the sequence, not in the reads. Signs of a donor
  are the donor's own genes in the segment, a large part of the donor genome carried over
  contiguously, a single copy in the donor against a family of copies in the other compartment,
  and a recipient locus built from several pieces of the donor. Across species, the presence or absence of the
  insertion at the same site in relatives polarises it best of all.

The old onsm folded questions 2 and 3 into one score: high nuclear depth and well-spanned reads
were taken to mean "NUMT". Depth says which genome a copy belongs to, not who donated it. A real
NUMT and a real nuclear insertion in the mitogenome both have read support in their host.

#figure(
  table(
    columns: (auto, 1fr),
    align: left,
    [*Input*], [One assembly. A ToL INSDC release names its organelles in the headers
      (`organelle: mitochondrion`, `organelle: plastid:chloroplast`). Organelles can also be given
      separately as FASTA or as oatk GFA graphs. Any number of compartments with any labels.
      Optional reads: a FastK/mmkt k-mer table (ToL keeps a HiFi k31 table for every species
      checked), or HiFi reads as BAM, FASTQ or FASTA.],
    [*Output*], [One row per event: compartments, coordinates on both sides (mosaics as several
      donor pieces), identity, length, the genes on each side, a donor and recipient with an
      evidence grade and its reasons, a path (direct, or through another organelle), read support
      per junction with zygosity, and artefact flags. Also BED per compartment, the alignments as
      PAF, and a summary per pair of compartments. Every table carries the mm-io provenance line.],
    [*Speed*], [A Gb genome with its organelles and a k-mer table in a few CPU-minutes, so that
      2,700 genomes are an LSF array of an afternoon. The pilot (@pilot) measured the search at under a
      CPU-minute per Gb, with a peak under 0.75 GB.],
    [*Sensitivity*], [blastn dc-megablast's, which mmat reproduces byte for byte: on poa's MTPT
      trial it found 132 of 143 plastid genes in mitogenomes where minimap2 asm20 found 81.],
    [*Accuracy*], [Measured on planted events and known cases (@tests), with gates that can fail.],
  ),
  caption: [What mmom should do.],
) <tab-aims>

= Where onsm 0.1 stands <now>

onsm 0.1.1 is 1,729 lines of Rust that run minimap2 (`asm10`) both ways between a mitogenome
and a nuclear assembly, map the reads to each separately, and call samtools once per locus for
depth and spanning reads. Its own test output on Arabidopsis shows the problems:

- *The mitogenome counted as nuclear.* The ToL release includes the mitogenome
  (`OW119601.1`, 368,831 bp). Seven of the 12 "pairs" are the oatk mitogenome aligned to it, and
  three of those are called `Likely_NUMT`.
- *Alignments, not events.* One row per PAF line, with no merging, so pieces of one sequence get
  opposite calls: NUMT, NIMT and Ambiguous all appear among the seven pieces of the mitogenome.
- *A circular baseline.* The "genome-wide" depth is the median of the candidate loci's own
  depths (326 nuclear, 690 mito), not of the genome.
- *Reads that cannot decide.* The span test sits at each locus's midpoint, not its junctions.
  Mapping reads to each reference separately puts organelle reads on near-identical NUMTs and
  NUMT reads on the organelle. The nuclear depth over a 70 kb mito-identical stretch of chr2 is 0
  (`P000002`).
- Mitochondrion and nucleus only: no plastid, no organelle-to-organelle transfer, no chains.

Little of it carries over. The CLI shape, `pairs.tsv`/`summary.tsv` as ideas, and the interval
union code are worth keeping; the mapping, the BAM handling and the scoring are not.

= The pilot <pilot>

// Tables are read from bench/pilot/results/ (written by bench/pilot/tables.py), so build from the
// repository root: typst compile --root .. scope.typ
#let res = "../bench/pilot/results/"
#let rtable(file, cols, heads) = {
  let rows = csv(res + file, delimiter: "\t")
  let hdr = rows.at(0)
  let idx = cols.map(c => hdr.position(h => h == c))
  let isnum(s) = s.match(regex("^-?[0-9.]+$")) != none
  let cell(s) = if s.match(regex("^[0-9]{4,}$")) != none { num-fmt(int(s)) } else { s }
  set text(8.5pt)
  table(
    columns: cols.len(),
    align: (x, y) => if y > 0 and isnum(rows.at(1).at(idx.at(x))) { right } else { left },
    stroke: 0.4pt + luma(200),
    table.header(..heads.map(h => strong(h))),
    ..rows.slice(1).map(r => idx.map(i => cell(r.at(i)))).flatten(),
  )
}

Five ToL releases were run, each on one core of an LSF node, with frozen binaries of mmat 0.2.0, mmkt 0.1.0 and
mmft 0.7.1 (`bench/pilot/`): _Arabidopsis thaliana_ (ddAraThal4.1), carrot (_Daucus carota_,
drDauCaro2.hap1.1), _Rhinanthus minor_ (daRhiMino1.hap1.1), sycamore (_Acer pseudoplatanus_,
drAcePsed1.hap1.1) and the mute swan (_Cygnus olor_, bCygOlo2.hap1.1). mmft split each release into
its compartments by the `organelle:` headers. `mmat search` (dc-megablast, e-value at most 10#super[-10]) and `mmat
align` (FastGA) then compared the organelles with the nucleus, and the plastid with the
mitochondrion. Below, a hit counts if it has at least 80% identity over at least 100 bp, and bases are counted on the
recipient side as the union of the hits.

== Speed

#figure(
  rtable("timing.tsv",
    ("genome", "nuclear_gb", "mito_kb", "plastid_kb", "search_cpu_s", "search_peak_gb", "align_cpu_s",
     "align_peak_gb", "kmer_wall_s", "kmer_cpu_s"),
    ("Genome", "Nuclear Gb", "Mito kb", "Plastid kb", "search CPU s", "GB", "align CPU s", "GB",
     "k-mer wall s", "CPU s")),
  caption: [One core per genome. search and align: the organelles against the nucleus. k-mer:
    profiling up to 280 windows against the 7–16 GB read k-mer table (@junctions).],
) <tab-timing>

`search` was the faster engine on every genome (@tab-timing). It took 7–66 CPU seconds, at most
0.71 GB, or under a CPU-minute per Gb of nuclear genome. `align` took 9–132 seconds. At
the search's rate, the 2,700 genomes are CPU-days and an LSF array of hours, though a 4–5 Gb and a
10 Gb genome still have to be measured (@tests). The k-mer step took 19–45 s of wall time and 9–13 s
of CPU, most of it paging the table in from Lustre.

== What each engine finds

#figure(
  rtable("found.tsv",
    ("genome", "donor", "search_bp", "align_bp", "search_only_bp", "align_only_bp", "search_bp_id80_95",
     "align_bp_id80_95"),
    ("Genome", "Donor", "search bp", "align bp", "search only", "align only", "search 80–95%",
     "align 80–95%")),
  caption: [Nuclear bases covered by organelle hits, by engine: in total, found by one engine alone, and at
    80–95% identity.],
) <tab-found>

`search` found nearly everything `align` found, and more (@tab-found). Per genome and donor,
`align` alone covered 0–22 kb; `search` alone covered 0.5–367 kb. Most of the extra lies at
80–95% identity, the older inserts. In sycamore, for example, `search` found 650 kb of
plastid-derived nuclear sequence at 80–95% identity, and `align` 74 kb. The one comparison where `align` reported more
is plastid sequence in the mitochondrion (@tab-mtpt): 2.6–3.8 kb per genome beyond `search`. Whether that is transfer, or the ancient rRNA and gene homology described in @search, is for the gene calls of
stage 2. *The decision: `search` alone, with no FastGA first pass.* It is faster, and a first pass
would only lose sensitivity.

#figure(
  rtable("mtpt.tsv",
    ("genome", "search_bp", "align_bp", "both_bp", "search_only_bp", "align_only_bp"),
    ("Genome", "search bp", "align bp", "both", "search only", "align only")),
  caption: [Mitochondrial bases covered by plastid hits.],
) <tab-mtpt>

The largest loci are of the expected kinds (`results/top_loci.tsv`):
- *Arabidopsis:* the chromosome 2 NUMT is one locus of 378,754 bp (OW119597.1:1,941,741–2,320,494; 99.49%
  mean identity). It also matches the plastid where the mitochondrion carries plastid-derived sequence:
  the chain case of @tab-crates, in the first genome.
- *Rhinanthus:* two loci of 173 and 138 kb near the end of chromosome 1, at 99.4%.
- *Sycamore:* about 190 kb, at 99.7%, on one unplaced 475 kb scaffold (CFHFWO010000023.1).
- *Swan:* a 16.4 kb copy of nearly all of its 16.7 kb mitogenome on chromosome 2, at 95.8%.

== Junctions against the reads <junctions>

For the 40 largest loci of each genome, mmkt profiled a 500 bp window centred on each end against the
species' HiFi k31 table, together with 200 random nuclear windows. The 30 k-mers that cross the end were compared with
the read depth of sequence present on both haplotypes, taken from the table's histogram (@tab-depth).
A crossing count 0.75–1.5 times that depth puts the junction on both haplotypes. A count of 0.25–0.65 times puts it on one: the
insert alone if the flank is on both, or else the whole region. A count above 1.5 times means a junction that occurs
more than once. 0.65–0.75 is left unclear.

#figure(
  rtable("depth.tsv",
    ("genome", "hist_peaks", "genomescope_kmercov", "both_haplotypes_depth", "random_window_median"),
    ("Genome", "Histogram peaks", "GenomeScope kmercov", "Both haplotypes", "Random windows")),
  caption: [Read k-mer depth of nuclear sequence. The peaks are local maxima of the k31 histogram. The depth on both haplotypes is the peak nearest 2 × kmercov, or nearest kmercov in a fully
    homozygous genome. The last column is the median over 200 random nuclear windows.],
) <tab-depth>

#figure(
  rtable("junction_calls.tsv",
    ("genome", "windows", "both_haplotypes", "insert_on_one_haplotype", "region_on_one_haplotype", "unclear",
     "repeated", "low", "k-mers_missing"),
    ("Genome", "Ends", "Both haplotypes", "Insert on one", "Region on one", "Unclear", "Repeated", "Low",
     "k-mers missing")),
  caption: [Calls on the ends of the 40 largest loci per genome (the swan has 6 loci). Per end:
    `results/junctions.tsv`.],
) <tab-calls>

No end of the 331 lacked a crossing k-mer, so none of the 40 largest loci in any genome is a false join. That
result only means something if the test can fail, and a negative control shows that it can (`negctl.sh`).
For each genome, 50 junctions that exist in no genome were made up, each the first 250 bp of a random nuclear window
joined to 250 bp from a random place in the organelles. In all 250, at least 23 of the 30 crossing
k-mers were missing from the reads (30 of 30 in 77 of them), and the median crossing count was 0 in every case
(@tab-negctl). The few k-mers present are those with only a base or two on one side, which match the real
continuation by chance.

#figure(
  rtable("negctl.tsv",
    ("genome", "made_up_junctions", "with_missing_kmers", "median_cross_med", "max_cross_med"),
    ("Genome", "Made-up junctions", "With k-mers missing", "Median crossing count", "Highest")),
  caption: [Negative control: random nuclear sequence joined to random organelle sequence, profiled
    against the same tables. Real ends with k-mers missing: 0 of 331 (@tab-calls).],
) <tab-negctl>

The test also tells the haplotypes apart (@tab-calls). Inbred Arabidopsis has no insert on one haplotype. Its 10
unclear ends and one "region on one haplotype" show the noise from local dips in coverage. In carrot (1.5%
heterozygous), 11 ends have the flank on both haplotypes and the insert on one. That includes the left ends of its
two largest loci (14.7 and 14.0 kb, at 99.7% and 99.4%), whose crossing k-mers sit at 26–30 against a depth of 52.
Sycamore has 20 such ends. These are inserts carried by one parent only: transfer recent enough to be still segregating.

Two loci in the sample need the assembly's own copy number to be judged:
- *Arabidopsis:* 16 of the 22 repeated ends are plastid-derived loci in 284 kb of chromosome 3 (OW119598.1:13.71–14.00 Mb).
  Nine of them have the same crossing count, 3,812.5, about 49 times the single-copy depth: one plastid
  insert copied through a repeat array.
- *Rhinanthus:* the right ends of the two largest loci, 3 Mb apart on chromosome 1, are the same 500 bp,
  byte for byte. Their crossing count of 51.5 is 1.4 times the single-copy depth of 36, between one copy and two,
  so one of the two could be a false duplication.

Sycamore's scaffold passes: both of its organelle–nuclear ends that can be tested cross at single-copy depth
(38 and 30, against 31), so it is a real insertion rather than an organelle contig left among the scaffolds.

== What the pilot changes in the design

+ *`search` alone.* FastGA is neither faster nor more sensitive here.
+ *Depth from the histogram, not from random windows.* In Rhinanthus the median of 200 random windows is 622.5,
  against a single-copy peak of 36, because most random windows land in repeats.
+ *Copy number in the assembly.* Each junction's k-mers are also counted in the assembly. A repeated
  junction is then judged by read count per assembly copy, as Merqury judges false duplications. The
  Rhinanthus pair is the test case.
+ *Breakpoints, not hit ends.* In 9 of carrot's 40 loci and 14 of sycamore's, the two ends got different
  calls, and some ends fell in repeats. The end of the merged hits is not always the junction. mmom places each
  breakpoint where similarity to the donor ends, and checks it against the step in the k-mer profile.

= Design <design>

mmom is a library crate with the binary behind a `cli` feature, as mmat, mmkt and mmbt are. It
runs in stages, each a function from typed inputs to typed outputs, so that a stage can be tested
alone and its result written out for `--resume`. @tab-crates gives the crate each stage stands on
and what has to be built.

#figure(
  {
    set text(8.5pt)
    table(
      columns: (1.05fr, 1.5fr, 2.4fr),
      align: left, stroke: 0.4pt + luma(200),
      table.header([*Stage*], [*Stands on*], [*To build*]),
      [Inputs and compartments],
      [mmft (FASTA/gzip/BGZF/zstd, `.fai` fetch), gfatk 0.9 (GFA), mmst and mmkt (reads)],
      [Compartments from INSDC headers or `assembly_report.txt`, or `--compartment NAME=FILE`;
        organelle contigs flagged among the nuclear ones (organelle-level k-mer depth, organelle
        genes); circular sequences wrapped so hits can cross the origin.],
      [Organelle structure],
      [mmat `align_each` (self-alignment)],
      [A map folding repeat copies onto one: the plastid IRb onto IRa, so the IR is counted once,
        and the mitochondrial repeats onto their first copy.],
      [Search],
      [mmat `search::search` (dc-megablast, DUST), chosen by the pilot over FastGA; mmsat to flag
        tandem and simple matches],
      [Nothing new for the search. mmat main is on mmft 0.7 (commit 5d3f0c7, out as 0.2.1), so the binary carries one mmft.],
      [Events],
      [mmbt (merge, intersect, sort)],
      [One stated rule turning hits into events: hits on the recipient side at most _G_ bp apart join
        one event, whose donor pieces may be out of order (a mosaic). Stable event ids.],
      [Genes],
      [mmhm `pipeline::nhmmscan`; OatkDB gene-family HMMs (76 mito and 114 plastid families for
        Viridiplantae, MIT, already shipped in poa) and poa's rRNA HMMs],
      [The calls, overlap with each event side, and intact or broken genes. Metazoan and fungal
        OatkDB sets, built once (HMMER's hmmbuild is a data step, not part of the binary). mmhm
        needs a release.],
      [Direction],
      [—],
      [Rules giving donor, recipient, path and grade, each with named reasons (@direction).],
      [Chains],
      [gfatk 0.9 (crates.io): the organelle graph read, its segments placed on the assembled sequence],
      [Done in stage 4 (@chains): the junction test also at the isoform joins of the graph; the
        joins inside an event of mitochondrial and plastid DNA read against the reads; each
        low-depth side path given a verdict from its own k-mers and its joins.],
      [Read evidence],
      [mmkt 0.3 `Table` (`count_many`), `Histogram` (`copy_depth`), `Counter::count_set_seqs` (the
        assembly's copies) and `count_set` (reads from FASTA, FASTQ, SAM, BAM or CRAM); mmft
        for the reads that cross whole stretches],
      [Done in stage 3 (@reads): breakpoints placed where similarity ends; junction k-mers and
        zygosity from the table's peaks; each junction k-mer's copies in the assembly by
        compartment; with no table, only the k-mers mmom needs counted from the reads; reads that
        cross a whole stretch placed on it with the insert or without (@spans), and those that
        cross a walk through a graph's shared side piece (@chains); where a flank is repeated,
        anchors looked for within 5 kb and a site's copies read together.],
      [Outputs],
      [mmat `paf`, mmft `Out` (BGZF), mm-io provenance],
      [`events.tsv`, BED per compartment, `genes.tsv`, `junctions.tsv`, `summary.tsv`.],
      [Truth set],
      [mmft, mmkt `count`],
      [`mmom simulate`: planted events of chosen length, identity, direction and zygosity, with
        simulated reads counted into a table.],
      [Across species (later)],
      [mmat `Index` + `place`],
      [`mmom compare`: each event's empty site looked for in relatives, to polarise and date it.],
    )
  },
  caption: [The stages, the crates they stand on, and what has to be built.],
) <tab-crates>

== Search <search>

The organelles are the queries and the nuclear genome is searched, so the costly part scales with
the nuclear genome once, as blastn's does. The organelle-against-organelle searches (plastid against
mitochondrion, and any other pair) are small. Each circular organelle is searched as itself plus its
first _L_ bases appended, with coordinates taken modulo its length, so a hit crossing the origin
comes back whole. The plastid's IRb and the mitochondrion's repeat copies are folded onto one copy
before events are formed. A NUMT matching a repeated mitochondrial region is then one event with
two equivalent donor places, not two events.

mmat offers two engines. `search` is dc-megablast, the most sensitive of the usual choices, so it
reaches older and more diverged inserts; its cost grows with the hits it finds. `align` is FastGA:
very fast genome against genome, but less sensitive (placing 2,000 1-kb pieces of one butterfly in
another, FastGA found 84.8% where dc-megablast found 99.2%; mmat's scope), and it drops 40-mers
seen 10 or more times. With the organelles as queries, the pilot (@pilot) found `search` faster
than `align` on all five genomes and more sensitive, so mmom runs `search` alone.

Hits that are ancient shared homology rather than transfer are labelled, not dropped: mito `atp1`
against plastid `atpA`, `rrn18`/`rrn16`, `rrn26`/`rrn23`. With gene calls on both sides this is a
rule about gene pairs, not an identity cut-off. poa's trial found that below 80% identity most
plastid–mito hits are rRNA homology.

== Events

Every count in the literature hangs on how hits are merged into events: one rule alone turns
1,390 Arabidopsis hits into anything from 626 to 915 events. mmom states one rule and reports
the hits under each event, so the count can be redone with another rule. Hits whose recipient
sides lie at most _G_ bp apart (default to be set on the truth set, around 1–2 kb) form one event. Its donor
pieces are listed in recipient order, so a mosaic NUMT made of several separate stretches of the
mitogenome, or a nuclear locus holding both mitochondrial and plastid pieces, is one event with
several donor pieces.

== Direction <direction>

Each event gets a donor, a recipient and a grade, with the reasons written out:

- *Native genes* (strongest within one genome). The segment carries genes native to one
  compartment: mitochondrial genes in a nuclear locus, or plastid genes in the mitogenome.
  OatkDB's gene families through mmhm give this for plants. Whether the gene is intact in one copy
  and broken in the other adds weight.
- *Extent.* The segment covers a long contiguous stretch of one compartment, up to all of it, as
  the 641 kb Arabidopsis NUMT covers the whole mitogenome.
- *Copy number.* The segment has many copies in one compartment (a nuclear TE family, say) and
  one in the other. That points to the many-copy side as donor: the nuclear repeats in plant mitogenomes.
- *Mosaic structure.* The recipient locus is built from separate pieces of the donor. The plastid
  is collinear and conserved, so a plastid mosaic in the mitogenome is a plastid-to-mitochondrion
  transfer. Plant mitogenomes rearrange, so their mosaics weigh less.
- *Graph context.* In an oatk graph, a segment matching the nucleus on a low-depth side path is
  more likely a nuclear copy taken into the assembly than a real organelle region. This bears on
  the 18 side-path mito graphs in plant_organellar_database. Stage 4 (@chains) tests the side
  paths against the reads rather than voting with them.
- *Across species* (`mmom compare`, later): the insertion present in some relatives and the empty site
  in others, on a dated tree. In birds, NUMT presence and absence had a consistency index of 0.999.

A grade says how many lines of evidence agree. "Unresolved" is a valid answer for a young,
identical, gene-free insert, and the report counts such events rather than forcing a direction.

== Read evidence without mapping <reads>

ToL keeps a HiFi k31 FastK table for every species checked, and mmkt maps it from disk and looks up
any k-mer's count. Over a real junction between a nuclear flank and an inserted segment, the k-mers
that cross the junction occur only in reads from that locus. Their count is the nuclear depth, or half
of it for an insert on one haplotype. Inside the insert, the count is organelle-level if the copy is
identical to the organelle, and nuclear-level if it has diverged. At a false join the crossing
k-mers are absent. In a polyploid, an insert on some of its copies gives that share of the depth. The pilot (@junctions) showed this working at the ends of the 40 largest loci in
five genomes, and stage 3 builds it into mmom (`src/reads.rs`) as follows.

Each event is tested where its DNA went in: on the host sequence when the host received it, at each
piece's ends in the other compartment when that did, and on both sides when the direction is
unknown. The breakpoint is where the two copies stop matching: the alignment's end, moved on while
the bases past it still match (+1 a match, −2 otherwise, the best score, at most 50 bases), not the
end of the merged hits. At each breakpoint mmom counts in the reads the _k_ − 1 k-mers that cross
it, 100 k-mers on each side beyond a 20-base margin (the flank's and the insert's medians), and
where the counts step at least two-fold, as a check. It also counts the crossing and flank k-mers'
copies in the assembly, by compartment. The depth of one copy of the nucleus comes from the peaks
of the table's own histogram (mmkt's `copy_depth`). The genome's copies of each place come from
200,000 k-mers sampled along the nuclear assembly, those single-copy in it: a k-mer of the
assembled haplotype is read once from each copy holding it, so their counts lie in bumps at one to
all of the copies times one copy's depth, fitted as such; the copies are the most with at least a
quarter of the largest bump's weight. This tells an autotetraploid from a diploid with collapsed
duplications, both with a peak at four times one copy's depth, and gives an allopolyploid
assembled by subgenome two copies, as a diploid. An inbred line, with its k-mers on one copy, is
taken as diploid. The depth over all copies reproduces the pilot's in all five diploid genomes.
An organelle's depth is the median count of its k-mers.

A junction is then called `all_haplotypes` (the crossing k-mers as deep as the flank), `some_insert`
(a share as deep, half in a diploid), `some_region` (flank and crossing k-mers both at a share of
the depth), each with the haplotypes it is on (`3/4`), `repeated` (the
crossing k-mers _N_ times in the nucleus and the reads as often, or over 1.5 times the depth),
`false_duplication` (_N_ times in the nucleus, and the reads under _N_ − 0.5 times one copy's depth:
a real copy would be on one haplotype at least, so one has no reads of its own), `excess_copies`
(_N_ times in the nucleus, fewer in the reads but one copy's depth or more for each: a false
duplication of a place on several haplotypes, or a duplication on some of them, which the reads
can't tell apart),
`all_copies` or `some_copies` in an organelle, `unclear`, `low`, or `unsupported` (a quarter or more
of the crossing k-mers absent from the reads). The real data changed three things from the scope's
first sketch. A copy in another compartment adds that compartment's depth to what the reads
should hold: a plastid's join inside a NUPT is in the nucleus's reads too, and is called on what
is left. An organelle's copies in its own assembly are not copies in each molecule: carrot's two
mitochondrial circles share their DNA at one times the depth, so excess copies are called in the
nucleus only. And a count at FastK's cap of 32,767 (satellites) is `repeated`, as it can't show a
shortfall. An event's ends together give its support (`unsupported` if any end is; `all_haplotypes`,
`some_haplotypes` or `repeated` when its nuclear ends agree; `mixed` otherwise). It is kept apart from
the direction and its grade, because the reads say whether a join is real and on how many
haplotypes, not which way the DNA went.

Without a table, `--reads` reads FASTA, FASTQ, SAM, BAM or CRAM once and counts only the k-mers
mmom needs (mmkt's `Counter::count_set`). With no histogram, the depth of one copy comes from the
sampled k-mers and the variants of one in fifty of them (those one substitution away that the
assembly lacks: the other haplotypes' alleles). The two tiers count alike: on planted
reads every junction's counts are identical. `mmom reads RUN/` adds read evidence to a finished run
from its `state.tsv`, byte for byte as `scan --kmers` would have written it. The third tier,
the reads that cross a whole stretch, follows the pilot genomes' results (@spans).

On planted transfers the gates hold. In `tests/reads.rs`, 20 transfers go into a random genome
with reads at a depth of 60 over both haplotypes; 13 are on both haplotypes, 2 on one, and 5 in no
read. Every transfer gets the right support from the reads and from a table made of them, and the
two count every junction alike. On the five pilot genomes with their ToL tables (`bench/reads/`),
@tab-reads-pilot sets the calls at the ends of the 40 largest nuclear-hosted events beside the
pilot's at the ends of its 40 largest loci. They agree closely where the two sets of loci overlap
most (Rhinanthus, sycamore). Arabidopsis has fewer ends because 21 of its 40 largest events are
nuclear DNA in the mitochondrion, tested on the mitochondrial side.

#figure(
  {
    set text(8.5pt)
    table(
      columns: (auto, auto, auto, auto, auto, auto, auto, auto, auto, auto),
      align: (left, left, right, right, right, right, right, right, right, right), stroke: 0.4pt + luma(200),
      table.header([*Genome*], [*Source*], [*Ends*], [*Both*], [*One (insert)*], [*One (region)*], [*Unclear*], [*Repeated*], [*Excess*], [*Low*]),
      [_A. thaliana_], [mmom], [38], [17], [0], [0], [1], [20], [0], [0],
      [], [pilot], [80], [47], [0], [1], [10], [22], [–], [0],
      [_D. carota_], [mmom], [78], [30], [7], [22], [5], [6], [8], [0],
      [], [pilot], [80], [37], [11], [17], [6], [9], [–], [0],
      [_R. minor_], [mmom], [80], [66], [5], [1], [3], [3], [2], [0],
      [], [pilot], [80], [68], [5], [1], [3], [3], [–], [0],
      [_A. pseudoplatanus_], [mmom], [80], [34], [21], [10], [2], [8], [2], [2],
      [], [pilot], [79], [36], [20], [9], [2], [10], [–], [2],
      [_C. olor_], [mmom], [16], [14], [1], [1], [0], [0], [0], [0],
      [], [pilot], [12], [11], [0], [1], [0], [0], [–], [0],
    )
  },
  caption: [Calls at the ends of the largest nuclear loci: mmom's (the 40 largest nuclear-hosted
    events, host side) and the pilot's (its 40 largest loci). No end is unsupported in either.
    One sycamore end has no join to test.],
) <tab-reads-pilot>

As a negative control, 10 transfers of each kind were planted into each real assembly and scanned
with its real reads, which never held them. All 498 planted joins tested in the five genomes
come back unsupported, and only 2 of 578,152 other junctions do. Both of those are places
where the reads lack the assembly's own sequence: the origin of carrot's second mitochondrial
circle, which no read closes, and the edge of a satellite on an unplaced contig. The same origin
is carrot's one unsupported junction in its real scan; Arabidopsis, Rhinanthus, sycamore and the
swan have none. At the level of events, 254 of the 278 planted transfers found are unsupported.
In 15 of the other 24, the direction stage named the donor as the recipient (13 mito-in-plastid
called MTPT, 2 nuclear-in-mito called NUMT), so the side tested was the donor's native sequence:
a gap in the direction, not in the reads. The other 9 copies landed within 2 kb of a real NUMT or
NUPT and joined its event, and only an event's outer ends are tested on the host; testing the
joins inside an event belongs with the chains of stage 4, which need them (@chains). In Rhinanthus a planted
copy of a high-copy nuclear repeat put into the mitogenome made 82,012 events, and the read step
tested their 473,890 junctions in 297 s.

The read step takes 5 to 135 s per genome on one core, almost all of it reading the table's pages
from Lustre (Arabidopsis: 116 s on a first run, 5 s with the pages cached, 3 s of CPU). The table's pages count in a
process's resident memory (up to 6.3 GB for sycamore), but LSF charged the step 0.5–2 GB. With no
table, counting the needed k-mers from Arabidopsis's 10.3 GB HiFi BAM took 139 s on 4 threads. It
gave the same count at every junction (the median ratio to the table's is 1.000), a depth of 79
against the histogram's 78, and the same call at 1,826 of 1,830 junctions.

=== Reads across whole stretches <spans>

The k-mers test a junction by its counts. They cannot say whether one read holds both ends and the
insert between them, and they fail where the junction is repeated or an event's two ends
disagree. `--span`, with `--reads` FASTA or FASTQ (`src/spans.rs`), tests each stretch an event's
junctions bound with the reads that cross it whole, and writes `spans.tsv`; the other outputs stay
byte for byte as they were. The anchors are the k-mers in the kilobase of flank either side, at
least 50 bases from the breakpoint and one in eight by hash, kept where they are single-copy in
the stretch's own compartment and their copies elsewhere bring at most half its depth, and enough
of them that a read keeps two on each side whatever one base differs. Where a side has too few,
they are looked for again within 5 kb (on a circle not across its origin): single-copy ones where
there are enough, else ones up to eight times in the compartment. Where a side is repeated, the
site's copies are read together: they are counted from the k-mers across the site or from the reads
crossing it (paralogues too diverged to share a k-mer there are crossed and placed all the same),
and the haplotypes are counted over the ploidy times the copies. A read
crosses the stretch if it carries two anchors or more on each side, the same way round, and
reaches as far past them as a read with the insert would have to. One pass over the reads finds
them. Up to 200 per stretch, chosen by a hash of their names, are compared by edit distance with
the site as assembled and with the insert cut out, and each counts for the nearer if it is within
30 bases plus 2.5%. From the reads with the insert, those without it and those with neither,
against the reads expected to cross (the depth times the share of reads long enough), and
allowing for the reads that copies elsewhere bring, a nuclear stretch is called on all or some
haplotypes, unclear, low or absent, and an organelle stretch on all or some copies. Otherwise it
is unsupported (no read holds it and few cross), has too few reads, is too long (over 100 kb, or
too few reads long enough), or has no anchors. Each distinct stretch is tested once, however many
events share it.

On planted transfers (`bench/spans/`: `mmom simulate` into real assemblies, reads of 10–20 kb,
some transfers on some haplotypes and a tenth in no read), spans get more right than the k-mers in
all three genomes (@tab-spans-truth). They do better where the counts are clouded: inserts on all
four haplotypes of a tetraploid (44 of 56 right, against 28 by k-mers), and organelle stretches
whose flank is read from a second copy too (39 of 42 in Arabidopsis, against 23; 35 of 46 in
carrot, against 25). They never took an insert on all haplotypes for one on some, or the reverse,
in 211 transfers. Looking farther and across repeated copies took carrot from 75 right to 104 and
each Arabidopsis genome up by seven, and no transfer right before is wrong now. They fail where no
read is long enough (8–11 per genome), where the direction stage tested the donor's side or an
event's stretch is longer than the copy (6–11), and in the few stretches still without anchors
(1–3).

#figure(
  {
    set text(8.5pt)
    table(
      columns: (auto, auto, auto, auto),
      align: (left, right, right, right), stroke: 0.4pt + luma(200),
      table.header([*Genome*], [*Transfers*], [*Right by spans*], [*Right by k-mers*]),
      [_A. thaliana_, diploid, depth 30], [132], [103], [88],
      [_A. thaliana_, tetraploid, depth 60], [132], [106], [75],
      [_D. carota_, diploid, depth 30], [136], [104], [84],
    )
  },
  caption: [Planted transfers right by spans and by the k-mers at their junctions
    (`bench/spans/results/truth.tsv`). A transfer in no read is right as `absent` by spans and
    `unsupported` by k-mers.],
) <tab-spans-truth>

On the twenty pilot genomes' own HiFi reads (one core each), spans give a call on haplotypes for
64,774 of 79,719 nuclear stretches (81%): 57,336 on all, 3,829 on some, 3,586 unclear and 23 low
or absent. 13,933, mostly in repeats, have no anchors. Spans settle 22,663 of the 23,152
stretches whose two ends the k-mers call differently and 7,848 of the 21,541 the k-mers call
repeated, and agree with 97% of the k-mers' `all_haplotypes`. They put on all haplotypes 6,084 of
the 8,990 stretches where the k-mers see the insert on only some, the error the k-mers made in the
tetraploid simulation. Of 57,610 organelle stretches, 99.7% are on all copies; 12 are unsupported,
beside the origins of sequences marked circular that the reads do not cross there. The step takes
3.5 minutes (Arabidopsis, 14 Gb of reads) to 3.9 hours (Ranunculus, 355 Gb) on one core, 51
minutes on average, and LSF charged it at most 3 GB.

The same pass tests the graphs' side pieces that k-mers cannot (@chains). Reads from SAM, BAM or
CRAM wait on a streaming reader in mmkt.

== Chains and graphs <chains>

A plant mitogenome recombines across its repeats, so the sequence an assembler writes out is one
of several forms, and the join a nuclear insert carries may belong to another. `--graph
mito=FILE.gfa` reads the organelle's assembly graph through gfatk 0.9 (from crates.io) and places
every segment exactly on the assembled sequence, on either strand and across a circle's origin.
A link is then assembled (its segments follow one another there), an isoform join (both are
placed, never so), open (from the end of a linear contig to the start of one, a join the contigs
leave open) or unplaced. The junction line of the direction stage reads isoform and open joins as
it reads the assembled sequence: two mitochondrial pieces one after the other on the host, whose
ends meet such a join and with a plastid stretch of the mitochondrion reaching it, make the
insert NUMT+MTPT, the plastid routed through the mitochondrion. Without `--graph` nothing changes:
on Arabidopsis with its gene sets every output is byte-identical to stage 1's frozen binary (11
files) and, with the k-mer table, to stage 3's (13 files).

Inside an event of mitochondrial and plastid DNA, each place where a plastid stretch meets
mitochondrial DNA is a join of its own (`chains.tsv`, with `--graph` or `--chains`). If the chain
plastid → mitochondrion → nucleus moved as one insert, the mitochondrion holds that join: one of
its alignments runs across it (assembled), an isoform of the graph puts the two mitochondrial
pieces together (isoform), or nothing assembled does (unassembled). With reads, the k-mers across
the join on the nucleus must be there (else unsupported), and those across the mitochondrion's
would-be join, put where the host agrees best with both pieces, are counted too. Above the
nucleus's share they show an organelle molecule that the assembly and graph lack
(organelle_reads); at the nucleus's depth they are the nuclear join itself (nuclear_level); and
missing, the two pieces lie side by side in the nucleus with no mitochondrial join behind them
(absent). The reads give no direction vote. In Arabidopsis the 641 kb NUMT on chromosome 2 holds
40 such joins, every one assembled in the mitogenome and crossed by the reads: it carried the
mitochondrion's own MTPTs in with it. Two more events have plastid DNA with no mitochondrial DNA on
its other side (no_mtpt). `--chains` changes no other table.

`mmom simulate --kinds numt+mtpt-isoform` copies a planted MTPT without the mitochondrial DNA
around it, followed by a mitochondrial stretch from elsewhere, so that the join it carries is a
recombination isoform's; it writes the mitochondrion's graph with that isoform's links. In the
test (two 250 kb chromosomes, an 80 kb mitochondrion, a 50 kb plastid, five chains), all five
are NUMT+MTPT with the graph, their junction vote naming the isoform and their `chains.tsv` row the
graph's exact places; without the graph none is. With `--chains` and reads of the isoforms at
half the organelle's depth, all five joins are unassembled, within five bases of the planted join,
and called organelle_reads; with no isoform reads they come back absent or nuclear_level.

In a graph, segments below 0.2 of its depth are low, and a connected low piece of at most 30 kb
linked to the rest is a side path, as plant_organellar_database's `qc_basic_stats` defines them;
it flagged 18 oatk mitochondrial graphs for them. `mmom graph` gives each piece a verdict from the
reads' 31-mers, with no nuclear assembly needed (@tab-sidepaths). It counts the piece's own
k-mers (those in no segment at the graph's depth) and those crossing each of its joins to the
rest of the graph. Of 491 pieces (488 side paths, 967,579 bp), 154 are organelle DNA read above
the nucleus's depth (313,260 bp): 86 at half the organelle's depth or more, 68 below it, minor
forms. 36 are read at the nucleus's depth (142,391 bp), the nuclear copies the flag looks for: 23
in _Eriophorum latifolium_, 6 in _Selaginella selaginoides_, 4 in _Vandenboschia speciosa_, 2 in
_Azolla filiculoides_ and 1 in _Juncus conglomeratus_. One is plastid DNA, and no piece is missing
from the reads. The other 300 (505,493 bp) have no 31-mer of their own. Each is two or three
stretches of the graph's main paths joined across a repeat they share (median 328 bp, 10–90%
45–1,014 bp): a recombination path that k-mers cannot test, and that spanning reads do (below).

Two things in the graphs bear on the flag itself. oatk's `SC` depth is `KC/LN`, while a segment
has `LN − k + 1` k-mers (k = 1001), so it understates a 1.5 kb segment's depth threefold: measured
per k-mer, 316 of the 491 pieces are not low at all. And in six of the graphs the resolved contigs
hold every link's overlap twice (648 links), as gfatk's resolve did before 2026-11-18; mmom reads
such a link as assembled and marks it in `links.tsv`. Two graphs' contigs are not one circle
(_Gentianella campestris_, 394 linear contigs; _Euphorbia portlandica_, 99): 728 of their links
join contig ends (open), and only 573 links in all 18 graphs are isoform joins. The nucleus's depth comes from the k-mer
histogram, and for _Vandenboschia speciosa_, a 10.5 Gb fern read at about 6×, the histogram's peak
(176) is not the nucleus's; mmom now refuses such a histogram (27% of its k-mers above the error
valley) and asks for the depth, and with `--depth 6` its four nuclear pieces are minor organelle forms.

#figure(
  {
    set text(7.5pt)
    let rows = csv("../bench/chains/results/verdicts.tsv", delimiter: "\t")
    let h = rows.at(0)
    let col(r, n) = r.at(h.position(x => x == n))
    let num(r, n) = int(col(r, n))
    let body = rows.slice(1)
    let cols = ("pieces", "bp", "organelle", "minor_organelle", "nuclear_depth", "plastid_copy", "shared")
    let cell(r, c) = if c == "bp" { num-fmt(num(r, c), digits: 0) } else { col(r, c) }
    let total(c) = body.map(r => num(r, c)).sum()
    table(
      columns: (auto,) + range(cols.len() + 3).map(_ => auto),
      align: (x, y) => if x == 0 { left } else { right },
      stroke: 0.4pt + luma(200),
      table.header([*Graph*], [*Pieces*], [*bp*], [*Organelle*], [*Minor*], [*Nuclear*], [*Plastid*],
        [*Shared*], [*Low per k-mer*], [*Organelle depth*], [*Nuclear depth*]),
      ..body.map(r => (emph(col(r, "species").replace("_", " ")), ..cols.map(c => cell(r, c)),
        col(r, "low_if_kmers"), num-fmt(float(col(r, "reads_organelle")), digits: 0), col(r, "reads_nuclear"))).flatten(),
      [*All*], ..cols.map(c => if c == "bp" { num-fmt(total(c), digits: 0) } else { str(total(c)) }),
      str(total("low_if_kmers")), [], [],
    )
  },
  caption: [Side paths of the 18 flagged oatk mitochondrial graphs, by `mmom graph` with each
    species' HiFi 31-mer table (`bench/chains/`). Pieces: low pieces at the project's own graph
    depth. Organelle and minor: own k-mers at half the organelle's read depth or more, and between
    1.5 times the nucleus's and that. Nuclear: at the nucleus's depth. Shared: no k-mer of its own.
    Low per k-mer: pieces still below 0.2 of the graph's depth with oatk's `KC` divided by the
    k-mers rather than the bases. The depths are the median read counts of the main segments'
    31-mers and the histogram's nuclear peak (wrong for _Vandenboschia_, see the text).],
) <tab-sidepaths>

With `--span`, the reads test each shared piece in the same pass as the stretches (@spans). Each
walk from a segment at the graph's depth, through the piece, into another is a site, its middle
the repeat the piece switches across. Its anchors may be repeated up to 8 times in the assembled
sequence, since the segments either side of a piece are often repeats and these contigs can hold
each overlap twice. A read crosses only from one flank to the other at the walk's length, and is
placed on the walk by edit distance. The reads holding it, as a depth over the organelle's, give
the share of molecules with the piece's arrangement. On 20 pairs of recombining repeats planted
in _Arabidopsis_'s mitochondrion (`bench/spans/`), the 36 read walks give shares 8% under to 11%
over the planted ones, and the 8 walks of pairs in no read are `absent`. On the 18 graphs (one
core, 7 minutes to 2.4 hours each), 298 of the 300 shared pieces have walks and 276 are held by
reads. By their best walk 186 are minor forms of the organelle and 76 as common as its main
forms; 14 are at the nucleus's depth. None is missing from the reads. 15 have no anchors, 7 are
unclear (most reads crossing hold neither form) and 2 have no walk. The shares have median 10%,
from under 1% (15 pieces) to several times the organelle's depth where the arrangement is in a
repeat (46). oatk's depth for a piece hardly predicts them (Spearman 0.28). Pieces with k-mers of
their own are not walked: many are near copies of a main segment between the same two, whose
reads would match their walk within the placement allowance, and their own k-mers test them.

== Interfaces

```
mmom scan  GENOME.fa.gz [--organelle mito=MT.fa|MT.gfa] [--organelle plastid=PT.fa]
           [--kmers TABLE.ktab | --reads hifi.bam ...] [--graph mito=MT.gfa] [--chains]
           [-t N] -o OUT/
mmom reads OUT/ --kmers TABLE.ktab | --reads hifi.bam ... [-o NEW/]
mmom graph MT.gfa --assembled MT.fa --kmers TABLE.ktab [--plastid PT.fa] [--nuclear GENOME.fa.gz]
           [--graph-depth D] [--reads hifi.fa ... --span] -o OUT/
mmom compare --tree species.nwk  RUN1/ RUN2/ ...        (later)
mmom simulate GENOME.fa.gz -n N --identity 75-100 --reads 30 -o SIM/
mmom check   GENOME.fa.gz ...                            (inputs, compartments found, table k)
```

The library gives the same as values: `mmom::scan(&Inputs, &Options) -> Run` with `Run::events()`,
each `Event` holding its sides, genes, direction, evidence and hits. It follows the family's
conventions: threads from `$LSB_DJOB_NUMPROC`, output identical at any thread count, errors
naming the file and line, `#[non_exhaustive]` options, MSRV that of mmat and mmst (1.91).

= Tests and gates <tests>

Agreement with another tool is not accuracy, so the gates are set on truth.

- *Planted events* (`mmom simulate`). Organelle segments of 100 bp to 100 kb, at 75–100% identity,
  are put into real ToL nuclear genomes; nuclear segments into the mitogenome; plastid segments
  into the mitogenome; chains plastid → mitochondrion → nucleus; mosaics; on one haplotype or both.
  Reads are simulated from the edited genome and counted with mmkt. The gates are recall by length
  and identity bin, boundaries within a stated number of bases, and direction right where genes
  allow it. Planted events left out of the reads must come back "unsupported", which makes them
  a ready supply of artefacts to catch.
- *Known cases*:
  - Arabidopsis: the 641 kb NUMT on chromosome 2 (99.93% identical to the mitogenome).
  - Carrot: the mitochondrial insert in the plastid IR (mitochondrion to plastid; Iorizzo et al. 2012).
  - _Asclepias syriaca_: a 2.4 kb mitochondrial insert in the plastome (Straub et al. 2013), with the
    plastome NC_022432.1, the mitogenome NC_022796.1 and the nuclear assembly GCA_027405835.1.
  - _Cucurbita pepo_: plastid DNA and nuclear-derived DNA in its 983 kb mitogenome (Alverson et al.
    2010), with NC_014050.1, NC_038229.1 and GCA_062110545.1.
  - Human CHM13, against a published NUMT catalogue (Tian et al. 2023), as an animal reference: done
    (`bench/known`), every catalogue NUMT of 1 kb or more found and no event outside the catalogue.

  Foreign DNA from other species (Amborella's mitochondrial blocks, Lophophytum) is left out: one
  genome cannot show horizontal transfer.
  - The user's Rhinanthus and Euphrasia, where transfer from host plants is the question.
- *Negative controls* that must give nothing: a shuffled organelle, and an organelle from another
  genus. Made-up junctions must come back "unsupported", as all 250 did in the pilot (@tab-negctl).
  Done (`bench/controls`): shuffled organelles give nothing; organelles from the other kingdom give
  deep COX1 homology and three matches to the nuclear ATP synthase genes, false NUMTs and NUPTs
  until the nuclear sets gained models of those genes, which now call them homology.
- *Byte-identical regression* once the outputs settle: a golden harness over the pilot genomes,
  and `cargo test` fixtures on a small genome with planted events, in CI with floors and ceilings.
- *Benchmarks* per genome (CPU, wall, peak memory) on the pilot set, plus one of 4–5 Gb
  (Hordeum) and one above 10 Gb, before and after each change.

= Plan <plan>

#figure(
  {
    set text(8.5pt)
    table(
      columns: (auto, 2.2fr, 1.6fr),
      align: left, stroke: 0.4pt + luma(200),
      table.header([*Stage*], [*Work*], [*Done when*]),
      [0], [Pilot: the engines' speed and agreement on five ToL genomes; the junction k-mer test.],
      [Done (@pilot): `search` chosen; the junction test works, with four changes to the design.],
      [1], [Skeleton: compartments, organelle self-structure and wrapping, mmat search, events, TSV/BED/PAF
        with provenance. minimap2 and samtools code removed.],
      [The Arabidopsis NUMT is one event; plastid–mito events in carrot match poa's trial; output
        identical at 1 and 8 threads.],
      [2], [Genes and direction: mmhm with OatkDB, a metazoan gene set built in OatkDB's form, the rules, `mmom simulate`, the planted-truth gates.],
      [Recall and direction accuracy reported by bin on planted events; known cases right.],
      [3], [Read evidence: tables, then reads without a table, then spanning reads.],
      [Done (@reads, @spans): planted events missing from the reads come back unsupported,
        zygosity matches the simulation; spanning reads call more planted transfers right than
        k-mers in all three genomes (313 of 400, against 247).],
      [4], [Chains and graphs: the junction test, gfatk isoforms, side-path flags.],
      [Done (@chains): planted isoform chains found and directed; the 18 graphs' 491 side pieces
        get a verdict, and spanning reads hold 276 of the 300 that k-mers cannot test (planted
        recombinant shares back within 11%).],
      [5], [Scale and release: 731 plants and 2,000+ animals as LSF arrays; crates.io, GitHub, bioconda.],
      [Every genome done; per-genome CPU within the target.],
      [6], [`mmom compare`: presence and absence across relatives; dating on the tree.],
      [Direction from across species checked against stage 2's single-genome calls.],
    )
  },
  caption: [Stages. Each is reviewed with the user before the next.],
) <tab-plan>

= Decisions <questions>

The user's answers to this scope's questions (2026-12-10):

- *Code and name.* The new tool replaces onsm 0.1 in the same repository; nothing of the old code has to be kept.
  It is renamed mmom ("my minimal organelle mapper"), which was free on crates.io, bioconda and PyPI. The
  repository ARU-life-sciences/onsm became ARU-life-sciences/mmom, and the folder /software/team301/mmom.
- *Releases.* It is built on path dependencies (mmat main, mmhm, gfatk 0.9) until those are released.
  Its own release needs mmhm and gfatk 0.9.0 on crates.io, and mmat 0.2.1 (mmft 0.7) too.
- *Animals.* A metazoan gene set in OatkDB's form is built as part of the work, in stage 2. For
  animals, direction is almost always from the mitochondrion to the nucleus, so the set mainly grades
  and dates the copies.
- *Counting chosen k-mers from reads* (for genomes without a k-mer table) goes in mmkt, where it
  shares the table's k-mer encoding and other tools can use it. mmkt has been asked for it (hub note,
  2026-12-10), with `mmkt count` plus `mmkt matrix` as the test oracle.
