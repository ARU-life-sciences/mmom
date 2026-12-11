# Side paths of the 18 flagged mitochondrial graphs

plant_organellar_database's `qc_basic_stats` flags 18 oatk mitochondrial graphs whose low-depth
unitigs (below 0.2 of the depth of the gene-bearing unitigs) make side paths of 20 kb or more, or
10% of the graph: possibly nuclear copies (NUMTs) the assembler took in. `mmom graph` gives each
piece a verdict from the species' HiFi k-mer table (ToL's k31 FastK table, `tol -k`): the piece's
own 31-mers (those of no segment at the graph's depth) counted in the reads, and the 31-mers
crossing each of its joins to the rest of the graph.

```
# manifest.tsv: species, gfa, assembled (the resolved contigs), plastid, ktab, nuclear (or none), graph_depth
bq -a 1-18 -n 2 -m 8G -t 2h -J mmom_sidepaths -- $PWD/run.sh $PWD/manifest.tsv array BIN OUT
python3 summarize.py manifest.tsv OUT results/
```

`run.sh` judges the segments against the project's own graph depth (`--graph-depth`), so the
pieces are the ones it flagged, reads the contigs as linear unless their headers say
`circular=true`, and gives the plastid's contigs and, for the two species ToL has released
(Glechoma hederacea, Juncus conglomeratus), the nuclear assembly. The graphs and contigs are read
where the project keeps them, and nothing of the project's is written.

`results/verdicts.tsv` has one row per graph: segments, how many lie on the resolved contigs,
links by kind (`assembled`, of which `doubled`: the contig holds the link's overlap twice;
`isoform`; `open`: from a linear contig's end to a contig's start, a join the contigs leave
open; `off`: to a segment off the contigs), the project's graph depth, the pieces and their
bases, the nuclear and organelle depths from the reads (`reads_nuclear`, `reads_organelle`), the
pieces by verdict, the bases called
organelle (`organelle` and `minor_organelle`) and nuclear (`nuclear_depth` and `nuclear_copy`),
`low_if_kmers` (see below), time and memory. `results/pieces.tsv` has every piece, with mmom's
columns and `depth_per_kmer`.

The verdicts (`sidepaths.tsv`): `organelle` (own k-mers at half the organelle's depth or more),
`minor_organelle` (above 1.5 times the nucleus's depth, below half the organelle's),
`nuclear_depth` (at the nucleus's depth, not in a nuclear assembly or with none),
`nuclear_copy` (at that depth and in the nuclear assembly), `plastid_copy`, `low`, `absent`, and
`shared`: no 31-mer of its own, every one in the main segments, so the piece differs from them
only in how it joins sequence they hold (a recombination across a repeat longer than 31 bases,
or a short unitig wholly inside its links' overlaps). k-mers can't test those; reads spanning
them could (deferred with stage 3's spanning-read tier).

The nuclear depth comes from each table's histogram, through mmkt's copy depth (the top README's
`--kmers`). For _Vandenboschia speciosa_ (a 10.5 Gb genome whose 66.6 G read 31-mers make about 6x)
its histogram's peak, 176, is not the nucleus's: mmom stops there, as only 27% of the histogram's
k-mers lie above its error valley, and asks for the depth. With `EXTRA="--depth 6"`, its four
`nuclear_depth` pieces are `minor_organelle`
(`results/Vandenboschia_speciosa.depth6.sidepaths.tsv`). _Thymus pulegioides_' histogram has no
peak by mmkt's rule (mmom took 17 before; its read 31-mers over GoaT's genome size give about 79),
and it is run with `EXTRA="--depth 79"`: its 14 pieces are `shared` at either depth. The tables
hold these two runs. _Anacamptis pyramidalis_, which GenomeScope fits as a tetraploid, is now at
72.4, its 72 peak taken as four copies of 18.1 (19 before; its read 31-mers over GoaT's genome
size give about 46); its pieces are all `shared` too. The other species' depths moved by 1.1 or
less (fitted to the peaks' tops, not the highest count), and no verdict changed (`mmom graph` has
no genome size to check a peak against; `mmom scan` takes the assembly's).

`depth_per_kmer`: oatk's `SC` tag is `KC / LN`, the k-mer count over the length, while a unitig
has `LN - k + 1` k-mers (k = 1001 here). For a unitig not much longer than k, `SC` understates its
coverage by `LN / (LN - k + 1)`, three times for a 1.5 kb unitig, which is the commonest size of a
flagged piece. `low_if_kmers` counts the pieces still below 0.2 of the graph's depth measured
per k-mer.
