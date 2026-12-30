# Changelog

## Unreleased

- The copies line needs more than the nucleus's background (output change): a stretch of the
  mitochondrion now has to be shared by at least `--copies-min` (10) nuclear events and by at
  least `--copies-background` (5) times the organelle's background, the median number of nuclear
  events over its folded bases. A large plant nucleus can hold tens of copies of most of its
  mitochondrion, so every stretch there was shared by ten events, NUMTs' as much as any, and
  gene-free NUMTs were called `nuclear-in-mito`. In the ToL pilot, the median mitochondrial base
  of _Adonis annua_ (14.1 Gb) had 86 nuclear copies, about as many as its gene-bearing NUMT
  stretches, and the stretches called nuclear-in-mito covered 88% of its mitochondrion (43,564
  of 74,224 events). The relative and haplotype lines, dropped where the copies line speaks,
  follow the same threshold. The copies vote's evidence gives the background: `copies 24
  nuclear loci share a stretch of mito (background 4)`. `--copies-background 0` gives 0.5.0's
  calls.
  - Planted transfers (_Arabidopsis_ and carrot, seeds 1 to 3): all 807 called as before, and
    all 70,321 events keep their class and grade.
  - ToL pilot, nuclear-in-mito events before and after: _Anchusa arvensis_ (14.9 Gb) 30,581 to
    0; _Adonis annua_ (14.1 Gb, background 86) 43,564 to 2,924; _Triticum aestivum_ (14.5 Gb,
    background 40) 14,974 to 7,340; _Equisetum palustre_ (15.3 Gb) 2,434 to 0; _Aegilops
    tauschii_ (4.1 Gb, background 13) 3,170 to 736; _Calendula arvensis_ (2.2 Gb, background 5)
    1,480 to 755. Nearly all became `unresolved`; most events called `conflicting` became NUMT
    or NUPT (_Adonis_ 317 to 84). The stretches still called nuclear-in-mito are repeat
    families, as in small plants: in _Adonis_ 87% identity and at least 430 copies (median
    663), against 94% for its NUMTs.
  - The other 14 pilot genomes with a plastid, all 1.1 Gb or less, had a background of 2 or
    less: same classes and grades, only the evidence text changes. Animals are unchanged.
- survey/: a plant assembled without a plastid gets `--copies-in mito --mosaic-in none`, as a
  plant's mitochondrion should. In the pilot this called 1,850 events of _Calluna vulgaris_ and
  1,724 of _Armoracia rusticana_ nuclear-in-mito (69% identity, median 283 and 927 copies), and
  dropped the mosaic line's NUMT votes. collect.py names the lineage column `tax_class`, apart
  from the events' `class`.
- survey/manifest.py leaves out an assembly report's organelle row that has no GenBank
  accession: it is an older RefSeq mitogenome mapped onto the assembly, not a sequence of its
  FASTA. Four fish (fChaCha1, fPseGeo1, fSalaFa1, fSclFor1) had no other mitochondrion and failed
  in the full run; they are now skipped. Two others with such a row also have their own and are
  unchanged.

## 0.5.0 (Austrobarbula)

- The haplotype line: `scan --haplotype HAP2.fa` (and `mmom relative RUN --haplotype HAP2.fa`, for
  a finished scan) compares the run with the other haplotype of the same individual, as ToL
  releases a diploid's hap2 beside its hap1. A nuclear site empty on the other haplotype is an
  insertion on this one, so the nucleus received the DNA: a direction line of its own, beside the
  relative line. The haplotype's organelles are the run's, so its file needs none. It has a row of
  kind `haplotype` in `relatives.tsv` (a new `kind` column) and its sites in `relative.tsv`. On
  planted truth (_Arabidopsis_ and carrot, three seeds each) it directs 54 of 267 unresolved
  transfers and makes none wrong (`bench/haplotype`). On 16 ToL hap1/hap2 pairs it directs 1,272
  of 22,286 unresolved events (5.7%) and never contradicts the other lines: it agrees with all
  1,000 directed events it votes on.
- A relative's assembly that names no organelle is read (it was refused): its nuclear sites place
  the split, but it directs nothing, and mmom warns.
- `simulate --haplotypes` (with `--reads`) writes the nucleus's other haplotypes as assemblies
  (`haplotype2.fa`, ...), each without the transfers it lacks.
- `bench/relative`: carrot against ten relatives at increasing distance. Relatives in carrot's
  subfamily direct 54 to 78 of its 628 unresolved events each, relatives outside its order 0 or 1;
  six to ten together direct 164 (26%), and with carrot's other haplotype 209 (33%).
- mmhm 0.1.4: its change is to `cmsearch` and `cmscan`, which mmom doesn't call.

## 0.4.0 (Tessaria)

- mmat 0.3.0 and mmft 0.9.0. mmat's aligner, which folds each organelle onto itself and compares
  a run with a relative, is now FastGA 1.5.2 with FastGA's bugs fixed. Set beside 0.3.1 on 36 runs
  (`bench/deps`: the 20 pilot genomes with their k-mer tables, 9 oaks, two relatives, five
  simulations), 31 give every table byte for byte, and so do the scans of six simulated genomes
  (the same outcome for each of 807 planted transfers). The changes:
  - Repeats: mmat now applies its minimum length to the mean of an alignment's two spans, which
    dropped a 100-column repeat spanning 100 and 99 bases (_Arabidopsis_); mmom now asks mmat for
    alignments from 90 bases and leaves the cut to its own (100 columns), as before. mmat also
    writes an alignment of a genome with itself once, with its mirror image, where FastGA could
    write a second, tighter one found from the other copy's side: two repeats of 99.6-99.8%
    identity lie inside longer alignments of 82-93% and are no longer found (598 bp in _Phleum
    pratense_'s mitochondrion, 280 bp in _Ranunculus repens_'), changing 3 events' classes. A
    plastid inverted repeat (_Chenopodium album_) aligns at 100% over 24,697 columns where it gave
    99.59% over 24,748, with the same ends.
  - `--relative`: more of the relative's sites align. Sycamore against field maple: no nuclear site
    now has neither flank aligned (742 had), 2,265 sites settled (2,206); carrot against parsnip:
    45 sites with neither flank (640), 504 settled (404). The relative's calls agree with the other
    lines of direction as often as before (248 of 278 and 110 of 122, against 270 of 299 and 101
    of 110), and the split's divergence moves from 0.0434 to 0.0441 and from 0.2464 to 0.2487.
- mmkt 0.6.0, built on mmst 0.3.1 and mmft 0.9.0. mmkt hands the reads of a BAM file over in
  batches of about 128 KB of compressed BAM, where it was about 4 MB; its API is unchanged. Set
  beside the build before it, every table is byte for byte the same (453 tables): `reads` from
  _Arabidopsis_'s HiFi BAM (11.1 GB) on 1 and 4 threads, `reads --span`, a planted scan with
  `--span`, and the 36 runs of `bench/deps`. The BAM takes as long to read on 4 threads (92 s) in
  493 MB of memory, where it took 854-863 MB; scan times don't change.
- mmhm 0.1.3, on mmft 0.9.0 and mm-io 0.2.1, so the build holds one copy of mmft (0.9.0), where
  0.3.1's held 0.7.1 and 0.8.0. Every table of the 36 runs of `bench/deps` is byte for byte the
  same as with mmhm 0.1.2, and scan times don't change.

## 0.3.1 (Steptorhamphus)

- Fixed: `mmom --help` opened with the documentation of mm-io's run-log flags in place of mmom's
  own description (`-h` and the subcommands' help were right). Since 0.3.0.

## 0.3.0 (Tripogon)

Reads across whole stretches. With `--span`, the reads that cross each inserted stretch from flank
to flank say whether it is there as assembled, on how many haplotypes, where the k-mers at its two
joins can't: repeats beside it, copies elsewhere, ends that disagree. Against planted truth in
three simulated plants, 313 of 400 transfers come out right, against 247 by the k-mers.

- Reads across whole stretches: `scan --span` and `reads --span`, with `--reads` (FASTA or FASTQ),
  test each stretch with the reads that cross it from flank to flank, anchored by single-copy
  k-mers, and place each read by edit distance as holding the insert or the site without it:
  `spans.tsv` gives the reads with and without it and a call on haplotypes (or copies, in an
  organelle), or `unsupported` where no read holds the assembly there. Each distinct stretch is
  tested once, however many events share it. With `--kmers` too, the k-mers come from the table
  and only this pass reads the files. The other tables are byte-identical with `--span` or without.
- Reads across a graph's side paths: with a graph and `--span` (`mmom graph --span`, or `scan`/`reads`
  with `--graph`), each walk from a segment at the graph's depth through a side piece with no k-mer
  of its own into another is tested the same way, in the same pass over the reads: `sidespans.tsv` gives the reads holding
  it, the depth of the molecules that do and its share of the organelle's, and a call (`organelle`,
  `minor_organelle`, `nuclear_depth`, `low`, `absent`). This tests the pieces with no k-mer of their
  own, which `sidepaths.tsv` can only call `shared`. Walk anchors may be repeated (up to 8 copies in
  the assembled sequence), since a read crosses only from one flank to the other at the walk's
  length.
- Reads across stretches with repeated flanks: a side's anchors must leave a read two whatever one
  base of it differs from the assembly (packed anchors had left only the assembled haplotype's
  reads, and a NUMT on one haplotype was called on both). Where a side has too few in its kilobase,
  its anchors are looked for again within 5 kb: single-copy ones where there are enough, else ones
  up to 8 times in the compartment (with both sides repeated, a read crosses only at the site's
  length or its length without the stretch). Where a side is repeated, the site's copies are read
  together, counted from the k-mers across it or from the reads crossing (diverged paralogues are
  crossed and placed too). `spans.tsv` gains `anchoring` (`near`, `far`, `repeated`, `copies`) and
  `copies` (`H/C`: the copies holding the stretch as assembled, and all), and a stretch read over C
  copies has its haplotypes counted over the ploidy times C. On a circle the 5 kb look stops at the
  origin (a sequence marked circular need not be read across its origin; 41 organelle stretches in
  the pilot genomes had been called unsupported so), and none is made where it would reach round a
  circle onto itself. Where a side is repeated and most reads placed hold neither arrangement, a
  stretch none holds is `unclear`, not `absent` (the reads may be another copy's).
- `mmom simulate --site-changes N`: each insertion also deletes 1 to N host bases at its site or
  duplicates the 1 to N bases before it, or neither; haplotypes without the copy have the site as it
  was, and `truth.tsv` gains a `site` column.
- `mmom simulate --recombining N`: pairs of exact repeats in the mitochondrion, with reads of the
  recombinant arrangements at a share of the organelle's depth (`--recombinant`), their side pieces
  in `mito.gfa`, and `repeats.tsv`. `--unread` also leaves that share of the repeats' recombinant
  forms out of the reads (the graph keeps their side pieces), and with reads `repeats.tsv` says which
  (`reads`: `all` or `none`). Without either option, simulate's output is byte-identical to
  0.2.0's (checked on five runs: default, reads, tetraploid, isoform chains, relative).
- The run log of the mm* tools (mm-io 0.2's `mmio::log`): a start line with the inputs, steps with
  the time since the start, progress while the reads are read across sites, and a summary with the
  time, CPU and peak memory on stderr; `-q`, `-v`/`-vv`, `--log FILE` and `MM_LOG`. Each line that
  began `mmom: ` now begins `mmom [h:mm:ss] `, its text unchanged; warnings read `mmom: warning: `
  and errors `mmom: error: `. The tables are unchanged.
- mmft 0.8, mmkt 0.5, mmst 0.2.7 and mm-io 0.2.1 (one copy of mm-io in the build, not two), with
  which a `--log FILE` that names one of the inputs is refused (it had overwritten that input with the log). The histogram made in memory from sampled
  k-mers is mmkt's `Histogram::from_counts`, and each compartment's k-mers are counted in one call
  to mmkt, which takes the assembly's pieces a batch at a time as they are made (mmom had held 256
  Mb of them at once). A k-mer's count in the assembly now stops at 32,767 over the whole
  compartment, as a table's does, rather than in each batch: on the twenty pilot genomes only
  `copies` in `junctions.tsv` changes, for 16 of 441,206 junctions, all `repeated` in satellites
  (65,534 to 973,025 before), and every other table is byte-identical, as is every table of
  `reads --span` on Arabidopsis and carrot and of a planted Arabidopsis scan with no table. mmkt
  0.5 changes nothing more: every table of `reads` from Arabidopsis's HiFi BAM (11.1 GB), of
  `reads --span` and of a planted scan with `--span` is byte-identical with 0.4's, and the BAM
  takes as long to read.
- `bench/spans/`: read lengths of 38 ToL genomes and how many reads would cross each tested
  stretch and graph side piece, the measurements behind the spanning-read tier; the spans against
  planted truth and on the twenty pilot genomes; the side-piece walks against planted recombining
  repeats and on the 18 flagged mitochondrial graphs.

## 0.2.0 (Brizochloa)

Polyploid genomes. The read evidence counted two haplotypes; it now counts as many as the genome
has, measured from the reads, and output names change with it.

- The genome's copies of each place (its ploidy, or two for an allopolyploid assembled by
  subgenome) are measured from the read counts of k-mers single-copy in the nuclear assembly:
  the assembled haplotype's k-mers are read once from each copy that holds them, so their counts
  lie on one to all of the copies times one copy's depth, and are fitted as such. This tells an
  autotetraploid from a diploid with duplications, which the reads' histogram alone can't. A
  genome whose k-mers lie on one copy (an inbred line) is taken as diploid. `--ploidy N` gives it.
- In a scan, a histogram showing only one copy's peak (a polyploid's) gives the depth over all
  copies as the whole multiple of it that the k-mers over the assembly give, instead of being set
  aside for the sampled k-mers.
- Without a histogram (`--reads`), the depth of one copy also comes from the variants of one in 50
  sampled k-mers (those one substitution away, absent from the assembly), as the histogram's
  heterozygous peak would give it. Counting from reads takes about 15% longer (Arabidopsis's
  10.3 GB BAM: 139 s against 119-123 s on 4 threads).
- Calls and support are by haplotypes: `both` is now `all_haplotypes`, `one_insert` and
  `one_region` are `some_insert` and `some_region`; support `both_haplotypes` and `one_haplotype`
  are `all_haplotypes` and `some_haplotypes`. `junctions.tsv` gains `haplotypes` (as `2/4`) after
  `call`. `reads.tsv`'s `depth_both` is `depth_all`, and it gains `ploidy`, `ploidy_from`, `copies`
  (the fit's weight on each number of copies) and `haplotypes` (events by haplotypes).
- `false_duplication` is split from `excess_copies` (a call and a support): crossing k-mers N times
  in the nucleus, and the reads under N - 0.5 times one copy's depth. Each of the assembly's copies,
  were it real, would be on one haplotype at least, so one of them has no reads of its own.
  `excess_copies` keeps the rest, where a false duplication of a place on several haplotypes and a
  duplication on some of them look alike. On the 20 genomes 0-3.5% of the nuclear junctions are
  false duplications; excess copies stay at 13-34% in the heterozygous polyploids.
- The graph's and the chains' low depth is half of one copy's depth (it was a quarter of the depth
  over all copies, the same in a diploid).
- Measured: a planted tetraploid's four copies are found with nothing given and 15 of its 16
  transfers get the right haplotypes (`tests/reads.rs`); on 20 ToL genomes (`bench/reads/ploidy.*`),
  downy birch, nettle and St John's wort come out at four copies, eight at two, eight inbred or
  selfing at one (taken as two) and cuckooflower at three. On diploids every depth, call, support,
  graph verdict and scan is as in 0.1.0 but for the names.
- `mmom simulate --ploidy N` reads the nucleus from N haplotypes; `--some-haplotypes` (was
  `--one-haplotype`, still accepted) puts a share of the transfers on 1 to N-1 of them, and
  `truth.tsv`'s `reads` column says how many (`2/4`; `all` in an organelle; `none`).

## 0.1.0 (Trapella)

The first release: DNA shared between the nucleus, the mitochondrion and the plastid of one
genome assembly, in one Rust binary on mmat, mmhm, mmkt, gfatk and mmft. It replaces onsm 0.1,
which called minimap2 and samtools.

- `mmom scan` finds the compartments (from ToL and INSDC headers, or `--organelle`/`--assign`),
  searches each organelle against the nucleus and the plastid against the mitochondrion with
  mmat's dc-megablast, folds each organelle's repeats onto their first copy, and joins pieces
  within `--gap` bases into events. Genes come from DNA profile HMMs (`--db`, built by the
  scripts in `db/`) scanned with mmhm. Each event gets a direction from up to six lines (genes,
  extent, mosaic, copies, junction and, with `--relative`, a relative's genome), a class and a
  grade.
- `mmom reads` (or `scan --kmers`/`--reads`) tests each event's joins against the reads' k-mers
  (a FastK table or the reads themselves), without mapping. The genome's copy depth comes from the
  reads' k-mer histogram.
- `mmom graph` reads an organelle's assembly graph (GFA) against its sequence and the reads, and
  gives each low-depth side path a verdict; `scan` joins events into chains through it.
- `mmom relative` adds relatives' genomes to a finished scan; `mmom check` shows the compartments
  found; `mmom simulate` plants transfers at known places for measuring mmom.
- Measured against truth: every NUMT of 1 kb or more in a published human catalogue (149 of 149
  on T2T-CHM13, with no event outside it), nothing from shuffled organelles, and 89 to 96% of
  planted transfers found in Arabidopsis, carrot and a mammal (`bench/`).
