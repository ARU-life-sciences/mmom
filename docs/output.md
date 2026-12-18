# mmom's outputs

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
| `relative.tsv` | event and relative (with `--relative`, or haplotype with `--haplotype`): the host site's state there, the other side tested and its state, the call (`DONOR>RECIPIENT` after the split, `older`, or `-`), divergence, age in splits, and in years when dated |
| `junctions.tsv` | junction tested (with `--kmers` or `--reads`): event, side (`host`, `other`), compartment, sequence, end, breakpoint and how far it moved past the alignment, crossing k-mers counted and missing, the crossing, flank and insert k-mers' median counts, the crossing k-mers' copies in this compartment and the count copies elsewhere should give, the depth, crossing over depth, where the counts step, the call, the haplotypes it is on, and the event's support |
| `chains.tsv` | join inside a nuclear event of mitochondrial and plastid DNA (with `--graph` or `--chains`): event, class, grade, the join on the host, the plastid's side, what the mitochondrion holds of it, the isoform's link, the would-be mitochondrial join (`seq:pos:strand` out and in), then with reads the crossing k-mers on the nucleus (counted, missing, median count, copies in the nucleus and the mitochondrion), the same across the mitochondrion's would-be join, the depth and the call |
| `graph.tsv` | segment of each graph (with `--graph`): length, depth from its tags and over the graph's, low, its piece, where it lies on the assembled sequence |
| `links.tsv` | link of each graph: overlap, `assembled`, `isoform`, `open` or `unplaced`, whether the assembled sequence holds the overlap twice, and an isoform's out and in places |
| `sidepaths.tsv` | low piece of each graph: segments, bases, depth and ratio, embedded (a side path), bases on the assembled sequence, links to the rest; with reads its own k-mers, their median count, the organelle's and nucleus's depths, the shares in the nuclear assembly and the plastid, joins tested and unsupported, the verdict |
| `sidespans.tsv` | walk through a shared side path (no k-mer of its own) tested with the reads crossing it whole (with a graph and `--span`): compartment, piece, its segments, the middle's bases, anchors on each side, reads expected to cross at the organelle's depth and found crossing, reads placed and of them holding the walk, the walk without its middle, or neither, the depth of the molecules holding it, the organelle's and nucleus's depths, its share of the organelle's, the call |
| `spans.tsv` | stretch tested with the reads crossing it whole (with `--span`): event, side, compartment, sequence, the two breakpoints and the bases between, anchors on each side, where they were found (`near`, `far`, `repeated`, `copies`), the site's copies holding the stretch and all of them, reads expected to cross and found crossing, reads placed and of them holding the insert, the site without it, or neither, the share holding it, the depth and the depth copies of its anchors elsewhere bring, the call and the haplotypes |
| `reads.tsv` | the reads: table or files, k, where the depth came from and the histogram's peaks, the depth over all the copies and of one, the copies and where they came from with the fit's weights, each organelle's depth, events and junctions tested, junctions by call, events by support and by haplotypes |
| `state.tsv` | not a table: what `mmom relative` and `mmom reads` need (the scan's arguments and directory, the compartments' fingerprints, the search's alignments and the gene calls) |
| `relatives.tsv` | relative or haplotype: its kind (`relative`, or `haplotype` for the other haplotype, with this genome's organelles and no split), its file and date, organelles compared, nuclear bases aligned, nuclear sites in each state, calls each way, the anchors' divergence, the split on the events' clock with its interval, the rate it implies |

## Classes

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

The calls in `junctions.tsv`, `spans.tsv`, `chains.tsv`, `sidepaths.tsv` and `sidespans.tsv` are
defined in [method.md](method.md#read-evidence) (read evidence) and
[method.md](method.md#chains-and-organelle-graphs) (chains and graphs).

## stderr

mmom reports on stderr as the mm* tools do (mm-io's run log): a start line with the inputs and
threads, each step with the time since the start, a line every 30 seconds while `--span` reads
the reads, and a summary with the wall time, CPU time and peak memory (the number to size a job's
memory from). `-q` leaves only warnings and errors, `-v` adds details, and `--log FILE` keeps
everything, with clock times, in a file; `MM_LOG=quiet|verbose` sets the level for a pipeline.
