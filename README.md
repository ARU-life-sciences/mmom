# mmom

My minimal organelle mapper: DNA shared between the nuclear, mitochondrial and plastid genomes
(or any other organelle) of one genome assembly. One Rust binary on the mm* crates: mmat
searches, mmft reads the sequences, mm-io writes a provenance line into every table.

mmom replaces onsm 0.1, which called minimap2 and samtools. The plan, and the pilot it rests on,
are in `docs/scope.pdf`. Stages 1 and 2 are here: compartments, organelle repeats, the search,
events, genes and which way each event's DNA moved. Read evidence comes next.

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
plastid sets, and for the nucleus eukaryotic rRNA models built from Rfam. The sets compete: each
organelle is scanned with every set (the nuclear one too, so a nuclear rRNA gene in a plant
mitochondrion is called nuclear), and the nuclear side of an event below 90% identity
(`--homology-identity`) with the nuclear set and the organelle families it carries. Where calls
overlap, the best-scoring one is kept with the set it came from, so a plastid gene in the
mitochondrion is marked as the plastid's.

Each event is then given a direction from five lines of evidence (`src/direction.rs` has the
details). **Genes**: genes of one side's set (tRNAs left out), scored by bits times the share
carried, winning at twice the other's score; a gene of the other end's set within 100 bases of a
piece counts too. **Extent**: the pieces cover at least 20% of a compartment (`--extent-min`).
**Mosaic**: the host locus is built from separate places in one other compartment; only for
compartments that keep their gene order, the plastid and an animal's mitochondrion (plant
mitochondria rearrange; `--mosaic-in`). **Copies**: at
least 10 nuclear events (`--copies-min`) share a gene-free stretch of the mitochondrion, so the
nucleus gave it; by default only when the assembly has a plastid (plant mitochondria take up
nuclear DNA; plastids almost never do, animal mitochondria don't; `--copies-in`). **Junction**: a nuclear copy spans the end of a plastid stretch in the mitochondrion, so its
plastid DNA came through the mitochondrion. Lines that agree make the grade (one weak, two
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

## How old

Each event's `divergence` is the substitutions per site between its two copies (Jukes-Cantor, from
the aligned bases; gaps left out). It counts the changes on both copies since the transfer, so with
the rate of the two lineages together (`--rate`, substitutions per site per year) it gives `age` in
years. In plants the nuclear copy changes far faster than the organelle one, and in animals the
mitochondrial one does, so the rate is the fast copy's. `ages.tsv` bins events by divergence for
each class: a pile of young events next to a long tail of old ones is the usual shape. Copies made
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
| `ages.tsv` | class and divergence bin: events and host bases, and the bin in years with `--rate` |

## Measuring it: planted transfers

```
mmom simulate GENOME.fa.gz -o SIM/ [-n 20] [--length 100-20k] [--identity 75-100] [--seed 1]
```

copies stretches of one compartment, mutates them (substitutions and indels of 1-3 bp) and
inserts them into another, at known places: nuclear-in-mito, MTPT, mito-in-plastid, NUMT+MTPT (a
mitochondrial stretch holding a planted MTPT), NUMT, NUPT and mosaic NUMT. It writes the edited
assembly (`genome.fa`) and `truth.tsv`, one row per planted transfer with the class mmom should
give it. `bench/simulate/` scans the result and scores recall and class by kind, length and
identity (see its README).

## Build

```
cargo build --release
```

Until mmat 0.2.1 and mmhm are on crates.io, they come from `../mmat` and `../mmhm` (path
dependencies).
