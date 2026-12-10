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
