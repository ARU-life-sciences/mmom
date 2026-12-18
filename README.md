# mmom

mmom (my minimal organelle mapper) is a command-line tool and Rust library. It finds the DNA
shared between the nuclear, mitochondrial and plastid genomes (or any other organelle) of one
genome assembly, and says which way each piece moved. It writes TSV and BED tables of events
(NUMTs, NUPTs, MTPTs and the rarer directions) with their evidence, read support and ages. It is
built on the mm* crates (mmat, mmft, mmkt, mmhm).

## Install

```sh
cargo install mmom      # or a binary: https://github.com/ARU-life-sciences/mmom/releases
```

Building needs Rust 1.91 or later. Binaries are for Linux (x86_64) and macOS (Apple silicon and
Intel). From a clone, `cargo build --release` puts the binary in `target/release/mmom`.

The gene sets for `--db` are built by the scripts in the repository's `db/` (see
[`db/README.md`](db/README.md)): `db/viridiplantae.sh DIR OATKDB_DIR` for plants, from a clone of
[OatkDB](https://github.com/c-zhou/OatkDB), and `db/metazoa.sh` for each animal phylum. They need
network access, HMMER 3.4 and MAFFT; `db/README.md` lists the rest.

## Usage

```sh
mmom check genome.fa.gz                                     # which sequences are nuclear, mito, plastid
mmom scan genome.fa.gz -o out/ --db sets/viridiplantae       # events, classes and directions
mmom scan genome.fa.gz -o out/ --db sets/viridiplantae \
    --kmers reads.ktab --relative maple.fa.gz=12             # + read support, and a relative split 12 Mya
mmom reads out/ --kmers reads.ktab --reads hifi.fq.gz --span # add reads to a finished scan
mmom relative out/ maple.fa.gz=12                            # add a relative to a finished scan
mmom relative out/ --haplotype genome.hap2.fa.gz             # add the second haplotype (ToL's hap2)
```

Organelles are found by their headers, as INSDC and ToL releases write them (`organelle:
mitochondrion`, `organelle: plastid:chloroplast`). Otherwise give them with `--organelle
mito=MT.fa` (repeatable) or `--assign mito=ctg12,ctg40`. Organelle sequences are circular unless
listed with `--linear`.

| Command | What it does |
|---|---|
| `scan` | the search, events, genes, directions and tables; with `--kmers`/`--reads`, `--relative` and `--graph`, also read support, relatives and organelle graphs |
| `check` | shows the compartments mmom finds in an assembly, without searching |
| `relative` | adds relatives' genomes, or the other haplotype, to a finished scan, without searching again |
| `reads` | tests a finished scan's joins against a k-mer table or reads, without searching again |
| `graph` | reads an organelle's assembly graph against its assembled sequence and the reads, with no nuclear assembly |
| `simulate` | plants transfers at known places, with truth and optional reads, for measuring mmom |

A scan:

1. **Search.** mmom searches each organelle against the nucleus and against the other organelles
   (mmat's dc-megablast; e-value 1e-10 or less, 100 columns or more).
2. **Events.** Alignments within `--gap` (2,000) bases on the host make one event. Organelle
   repeats (the plastid's inverted repeat) are folded onto one copy first.
3. **Genes.** Each side's genes are called with the gene sets (DNA profile HMMs), which tell
   ancient homology from transfer.
4. **Direction.** Each event's donor comes from up to seven lines of evidence: genes, extent,
   mosaic, copies, junction, a relative's genome and the other haplotype. It is graded weak,
   moderate or strong, or conflicting, or unresolved.
5. **Age.** Each event's divergence gives its age, with `--rate` or a dated relative.
6. **Reads** (optional). The k-mers across each join, and reads crossing each stretch, show
   whether it is real and on how many haplotypes. Nothing is mapped.

[docs/method.md](docs/method.md) has each step in full.

stderr has the run log: each step with its time, progress, and peak memory at the end (`-q`
quieter, `-v` more, `--log FILE` all of it).

### Library

```rust
let mut inputs = mmom::Inputs::new("genome.fa.gz");
inputs.organelles.push(("plastid".into(), "plastid.fa".into()));
let run = mmom::scan(&inputs, &mmom::Options::default())?;
for e in &run.events {
    println!("{}\t{}\t{}", e.id, e.span(), e.identity());
}
```

The library prints nothing, and results are the same at any thread count. API docs:
[docs.rs/mmom](https://docs.rs/mmom).

## Output

All coordinates are 0-based and half-open (as BED). Each table starts with a `#mm {...}`
provenance line (`--no-provenance` leaves it out). The main tables:

| File | One row per |
|---|---|
| `events.tsv` | event: places, identity, divergence and age, genes, class, donor, recipient, path, grade and each line's vote |
| `events.HOST.bed` | event on that host compartment (BED6) |
| `classes.tsv` | class: events by grade, host bases, median identity and divergence |
| `summary.tsv` | pair of compartments: events each way, alignments, bases |
| `ages.tsv` | class and divergence bin: events, the bin in years and, with relatives, in splits |
| `junctions.tsv`, `spans.tsv`, `reads.tsv` | with reads: each join's and stretch's call and haplotypes, and the depths and ploidy used |
| `relative.tsv`, `relatives.tsv` | with `--relative` or `--haplotype`: each event's site in the relative or haplotype, and each relative's split and implied rate |
| `chains.tsv`, `graph.tsv`, `links.tsv`, `sidepaths.tsv` | with `--graph` or `--chains`: joins inside events, and the organelle graph |
| `state.tsv` | not a table: what `mmom relative` and `mmom reads` need to add to a finished scan |

Classes:

| Class | Path | What it is |
|---|---|---|
| `NUMT` | mito>nuclear | nuclear mitochondrial DNA |
| `NUPT` | plastid>nuclear | nuclear plastid DNA |
| `MTPT` | plastid>mito | mitochondrial plastid DNA |
| `NUMT+MTPT` | mito>nuclear, plastid>mito>nuclear | a NUMT carrying an MTPT: plastid DNA that reached the nucleus through the mitochondrion |
| `NUMT+NUPT` | mito>nuclear, plastid>nuclear | DNA of both organelles in one nuclear locus |
| `mito-in-plastid` | mito>plastid | mitochondrial DNA in the plastid |
| `nuclear-in-mito` | nuclear>mito | nuclear DNA in the mitochondrion |
| `homology` | - | homologous genes of two compartments, not a transfer |
| `unresolved`, `conflicting` | - | no direction shown, or lines of evidence that disagree |

[docs/output.md](docs/output.md) lists every file and column.

## Performance

| Task (data) | Threads | Time | Memory |
|---|---|---|---|
| scan, human T2T-CHM13 (3.1 Gb) | 1 | 97 s | 1.5 GB |
| relative step, sycamore (1.26 Gb) against field maple (566 Mb) | 4 | 70 s added | |
| read step from a k-mer table, five pilot genomes | 1 | 5 to 135 s | |
| `--span` over HiFi reads, 20 Tree of Life genomes (14 to 355 Gb of reads) | 1 | 51 min mean (3.5 min to 3.9 h) | under 3 GB |

- **Human NUMTs.** Of a published T2T-CHM13 catalogue (Tian et al. 2023), mmom finds every NUMT of
  1 kb or more (149 of 149), 201 of the 236 of 300 to 1,000 bp, and 90.6% of the bases, with no
  event outside it. Its ends lie a median of 1 base from the catalogue's.
- **Planted transfers.** 94 to 96% are found in two plants (Arabidopsis 380 of 404, carrot 387 of
  403) and 89% in a mammal (322 of 360).
- **Controls.** Shuffled organelles give no events (six runs).
- **Read support.** Reads crossing whole stretches (`--span`) get 313 of 400 planted transfers
  right, against 247 by the k-mers at their joins. All 498 planted joins that no read holds are
  called unsupported, and so are only 2 of 578,152 other junctions.

[docs/validation.md](docs/validation.md) has the methods and the rest of the results; the scripts
are in `bench/`.

## Limitations

- One genome can't tell transfer between species (horizontal transfer) from transfer within the
  cell.
- An event is one locus, not necessarily one transfer. A NUMT copied within the nucleus after it
  arrived is several events.
- Without gene sets, only the extent, mosaic, copies and junction lines give a direction, and
  ancient homology can't be told from transfer.
- A `probable` transfer is a prior, not evidence: its event stays `unresolved`.
- Divergence saturates past about 0.3, so the oldest ages are the least sure.
- The reads say whether a join is real and on how many haplotypes, not which way the DNA moved.
- Spans can't test stretches whose flanks repeat more than 8 times even 5 kb out, stretches longer
  than the reads cross, or the ends of a circular sequence whose origin no read crosses (list it
  with `--linear`).
- Haplotypes are counted by a join's exact sequence: a variant within about 15 bases of the join
  hides a haplotype, often in very heterozygous polyploids.

## More

- **Add to a finished scan.** `mmom relative` and `mmom reads` use `state.tsv` and rewrite the
  tables as the full `scan` would have, byte for byte apart from the provenance line. The assembly
  must be unchanged, where the scan read it.
- **Measure it on your own genome.** `mmom simulate genome.fa.gz -o sim/ --reads 30` plants
  transfers of every class, with their truth (`truth.tsv`) and HiFi-like reads.

## Citation and related tools

There is no paper: cite the repository and the version used.

- [mmat](https://github.com/ARU-life-sciences/mmat): the search (blastn's dc-megablast) and
  organelle self-alignment (as [FastGA](https://github.com/thegenemyers/FASTGA)).
- [mmkt](https://github.com/ARU-life-sciences/mmkt): read k-mer counts; reads FastK and mmkt tables.
- [mmhm](https://github.com/ARU-life-sciences/mmhm): the gene calls, as HMMER's `nhmmscan`.
- [OatkDB](https://github.com/c-zhou/OatkDB): the organelle gene sets.
- [gfatk](https://github.com/tolkit/gfatk): organelle assembly graphs (GFA) as oatk, MitoHiFi and
  hifiasm write them.
- Tian et al. 2023, *Genes* 14:2092,
  [doi:10.3390/genes14112092](https://doi.org/10.3390/genes14112092): the human T2T NUMT catalogue
  used as truth.

## Licence

MIT. The gene-set scripts download OatkDB's, Rfam's and Ensembl's data, which carry their own
terms.
