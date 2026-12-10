# A relative's genome: when and which way

A prototype of mmom's two-genome test (scoped in `docs/relative.typ`). For each event of an mmom
run of genome A, it asks whether a relative B has the same DNA at the same place: in the nucleus
(the event's host site, for a nuclear event) and in the organelle (its other side). A site is
*filled* when B has the insert there, *empty* when B has the site without it, *diverged* when B has
something insert-sized there that doesn't align to it, and *one* or *none* when only one side, or
neither, anchors. When the host site is empty and the other filled, the host received the DNA
after the two species split (a NUMT or NUPT when the host is the nucleus); the reverse means the
other side received it; both filled means the transfer is older than the split.

`run.sh` takes the mmat binary, an mmom run directory, A's and B's assemblies and an output
directory. It cuts 20 kb windows around A's nuclear events (`windows.py`, merged), aligns them to
B with `mmat align` (FastGA's method), aligns A's mitochondrion and plastid to B's (by the
`organelle:` label in B's headers), and gives each event its states and call (`sides.py`).
`results.py` turns `sides.tsv` into the tables in `results/`: calls by class, and the share of
empty sites by the events' divergence, whose crossing of one half marks the split.

```
bq -q yesterday -n 4 -m 8G -t 1h -J rel -- bench/relative/run.sh MMAT RUN_DIR A.fa.gz B.fa.gz OUT
python3 bench/relative/results.py OUT/sides.tsv results/NAME_
```

`results/` holds the first pair, sycamore (*Acer pseudoplatanus*, drAcePsed1.hap1.1, 1.26 Gb)
against field maple (*Acer campestre*, drAceCamp1.1, 566 Mb), from mmom's run of 2026-12-10:
`acer_speed.tsv` (the ways tried, on 4 threads), `acer_calls.tsv` and `acer_split.tsv`.

## mmom's relative mode against the prototype

`mmom scan A.fa.gz --relative B.fa.gz` now does the above inside the binary. Two scripts check
it. `compare.py SIDES.tsv RUN_DIR OLD_RUN_DIR` sets mmom's
`relative.tsv` beside the prototype's `sides.tsv` (which leaves out homology events) and lists the
classes the relative line changed; `agree.py RUN_DIR OLD_RUN_DIR` sets the relative's calls beside
the direction the other lines gave in a run without it, and bins the share of empty nuclear sites
by divergence (events whose nucleus gave the DNA left out, as mmom's fit does).

From the run of 2026-12-10 (4 threads; OLD_RUN_DIR the same scan without `--relative`):

- `acer_mmom_relatives.tsv`, `acer_mmom_split.tsv`, `acer_mmom_vs_prototype.txt`: sycamore against
  field maple. The events are those of the run without a relative (5095 of 5095). The calls agree
  with the prototype's for 3924 of 4051 events; the rest are a call against none, never a reversed
  direction (mmom tests circular organelles doubled, takes a filled organelle site where an event's
  pieces lie in two, and gives `one` rather than `diverged` where the flanks are more than 20 kb
  plus the site apart). The relative line directs 149 unresolved events (78 NUPT, 51 NUMT, 15
  nuclear-in-mito, 5 NUMT+NUPT) and raises 202 weak events to moderate and 38 moderate to strong;
  where it votes on an event the other lines directed, it names the same recipient (241 of 241).
- `carrot_mmom_relatives.tsv`, `carrot_mmom_split.tsv`: carrot (*Daucus carota*, drDauCaro2.hap1.1)
  against parsnip (*Pastinaca sativa*, drPasSati1.hap1.1). A deeper split: 401 of 2822 nuclear
  sites settled, the share empty near one up to a divergence of 0.15 and crossing one half at
  0.25 (0.21-0.30), from 214 events. The relative line directs 54 unresolved events, and agrees on
  the recipient where it votes (88 of 88).

In both, the only events where the relative names another recipient than the other lines (14 and
1) belong to the copies line's families, where it does not vote: a young nuclear copy of a nuclear
repeat family has an empty site in the relative though the nucleus gave the DNA.

`same.py ADDED_DIR SCANNED_DIR` checks `mmom relative` against `scan --relative`: every table the
same, the provenance line left out. On 2026-12-10, a plain scan then `mmom relative` with the
relative gave the same 12 tables as `scan --relative` for both pairs (the older run's `seconds`
column, since dropped from `relatives.tsv`, left out). On 4 threads, sycamore's scan took 89 s
and `mmom relative` 111 s, almost all of it the comparison with field maple; carrot's scan took
40 s and `mmom relative` 114 s. The state files are 1.5 and 1.1 MB.
