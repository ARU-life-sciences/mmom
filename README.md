# mmom

My minimal organelle mapper: DNA shared between the nuclear, mitochondrial and plastid genomes
(or any other organelle) of one genome assembly. One Rust binary on the mm* crates: mmat
searches, mmft reads the sequences, mm-io writes a provenance line into every table.

mmom replaces onsm 0.1, which called minimap2 and samtools. The plan, and the pilot it rests on,
are in `docs/scope.pdf`. This is stage 1: compartments, the search, events and tables. Which way
each piece moved (genes, extent, copy number), the folding of organelle repeats, and read evidence
come next.

## Use

```
mmom scan GENOME.fa.gz -o OUT/
```

A ToL or other INSDC release names its organelles in the headers (`organelle: mitochondrion`,
`organelle: plastid:chloroplast`); `mmom check GENOME.fa.gz` shows what mmom finds. Otherwise give
them: `--organelle mito=MT.fa` (repeatable), or `--assign mito=ctg12,ctg40` for assembly
sequences. Organelle sequences are taken as circular unless listed with `--linear`.

mmom searches the organelles against the nucleus, and each organelle against the others (the
plastid against the mitochondrion), with mmat's dc-megablast (e-value 1e-10 or less, alignments of
100 columns or more). Alignments whose host sides (the nucleus; of two organelles, the
mitochondrion) are at most `--gap` (2,000) bases apart form one event, so a mosaic of several
pieces is one event.

## Outputs

All coordinates are 0-based and half-open (as BED). Each table starts with a `#mm {...}`
provenance line (leave it out with `--no-provenance`).

| File | One row per |
|---|---|
| `compartments.tsv` | sequence: compartment, length, circular, how it was assigned |
| `hits.tsv` | alignment: both sides, strand, identity, e-value, bits, and its event |
| `events.tsv` | event: host place, span, bases covered on each side, the largest share of one other compartment covered (`extent`), identity, and its pieces |
| `events.HOST.bed` | event on that host compartment, as BED6 (score = identity × 10) |
| `summary.tsv` | host and other compartment: events, alignments, bases, host bases by identity |

## Build

```
cargo build --release
```

Until mmat 0.2.1 is on crates.io, mmat comes from `../mmat` (a path dependency).
