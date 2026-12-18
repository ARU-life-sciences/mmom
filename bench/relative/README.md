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

From the runs of 2026-12-10 (4 threads; OLD_RUN_DIR the same scan without `--relative`). The
prototype comparison was made before the empty rule took sites with other DNA (below); the tables
and the other numbers are from `mmom relative` with that rule.

- `acer_mmom_relatives.tsv`, `acer_mmom_split.tsv`, `acer_mmom_vs_prototype.txt`: sycamore against
  field maple. The events are those of the run without a relative (5095 of 5095). The calls agree
  with the prototype's for 3924 of 4051 events; the rest are a call against none, never a reversed
  direction (mmom tests circular organelles doubled, takes a filled organelle site where an event's
  pieces lie in two, and gives `one` rather than `diverged` where the flanks are more than 20 kb
  plus the site apart). The relative line directs 153 unresolved events (79 NUPT, 53 NUMT, 16
  nuclear-in-mito, 5 NUMT+NUPT) and raises 210 weak events to moderate and 45 moderate to strong;
  where it votes on an event the other lines directed, it names the same recipient (256 of 256).
- `carrot_mmom_relatives.tsv`, `carrot_mmom_split.tsv`: carrot (*Daucus carota*, drDauCaro2.hap1.1)
  against parsnip (*Pastinaca sativa*, drPasSati1.hap1.1). A deeper split: 404 of 2822 nuclear
  sites settled, the share empty near one up to a divergence of 0.15 and crossing one half at
  0.25 (0.21-0.32), from 217 events. The relative line directs 54 unresolved events, and agrees on
  the recipient where it votes (91 of 91).

In both, the only events where the relative names another recipient than the other lines (14 and
1) belong to the copies line's families, where it does not vote: a young nuclear copy of a nuclear
repeat family has an empty site in the relative though the nucleus gave the DNA.

`same.py ADDED_DIR SCANNED_DIR` checks `mmom relative` against `scan --relative`: every table the
same, the provenance line left out. On 2026-12-10, a plain scan then `mmom relative` with the
relative gave the same 12 tables as `scan --relative` for both pairs (the older run's `seconds`
column, since dropped from `relatives.tsv`, left out). On 4 threads, sycamore's scan took 89 s
and `mmom relative` 111 s, almost all of it the comparison with field maple; carrot's scan took
40 s and `mmom relative` 114 s. The state files are 1.5 and 1.1 MB.

## Animal pairs

Two mammal pairs from ToL, each a plain scan with the Chordata gene set
(`/software/team301/mmom-db/metazoa/Chordata`) then `mmom relative` (4 threads; 2026-12-10):

- `bat_mmom_relatives.tsv`, `bat_mmom_split.tsv`: common pipistrelle (*Pipistrellus pipistrellus*,
  mPipPip2.hap1.2, 1.9 Gb) against the soprano pipistrelle (*P. pygmaeus*, mPipPyg2.hap1.2), sister
  species. The scan finds 28 events (24 NUMT, 4 unresolved) in 16 s; all 28 nuclear sites settle,
  26 filled and 2 empty (two short NUMTs, 192 and 227 bp, at divergences 0.15 and 0.11, called
  mito>nuclear; one gene-free and resolved by this). Two empty sites place no split: mmom now asks
  for at least 5 empty and 5 filled (`relative::SPLIT_MIN`); before that rule the fit gave 0.025
  with an interval of 0.0007 to 0.16.
- `squirrel_mmom_relatives.tsv`, `squirrel_mmom_split.tsv`: red squirrel (*Sciurus vulgaris*,
  mSciVul1.2, 2.9 Gb) against grey squirrel (*S. carolinensis*, mSciCar1.2). 102 events (94 NUMT,
  8 unresolved) in 27 s; 92 sites settle, 9 empty. Every NUMT below a divergence of 0.15 that
  settles is empty and all but one above it filled, and the split falls at 0.142 (0.112 to 0.159),
  about three times the anchors' differences (0.051), as the fast mitochondrial copy would make it.
  The relative line agrees with the gene line where both speak (8 of 8) and resolves one event.
  The youngest NUMT, 14.3 kb at 97.8% identity, is empty in the grey squirrel with 4.9 kb of other
  DNA in its place (below); the one empty site above the split (69% identity) is more likely a
  loss in the grey squirrel than a young insertion, which still gives the right direction.

`mmom relative` took 57-75 s for the bats and 87-104 s for the squirrels, at most 2.8 GB.

## Insect pairs

Three pairs of congeneric insects from ToL, each a plain scan with the Arthropoda gene set
(`/software/team301/mmom-db/metazoa/Arthropoda`) then `mmom relative` (4 threads; 2026-12-10, with
the empty rule below). The relative step took 6 to 11 s, the scans 31 to 91 s, at most 2.0 GB.
Every event's mitochondrial side is filled but one (anchored on one side only): an animal's
mitochondrion keeps its order.

- `bombus_mmom_*`: buff-tailed bumblebee (*Bombus terrestris*, iyBomTerr1.2, 393 Mb) against the
  white-tailed (*B. lucorum*, iyBomLuco1.1). 159 NUMTs; 95 sites settle, 90 filled and 5 empty.
  The two youngest NUMTs, 7.3 and 6.1 kb at 98 and 99% identity, 13 kb apart, are empty; from a
  divergence of 0.03 on nearly every site is filled, and the other three empty ones (0.056 to
  0.096, among 57 filled) are more likely losses in *B. lucorum*. The split can only fall in the
  gap: 0.022, below the anchors' differences (0.046), as no NUMT dates it closer. Its interval is
  open at both ends: more than 2.5% of bootstrap resamples, those without the two young NUMTs,
  place no split (it read 0.004 to 0.038 before open ends; the lower end lay below every event).
- `vespula_mmom_*`: common wasp (*Vespula vulgaris*, iyVesVulg1.1, 188 Mb) against the German wasp
  (*V. germanica*). 12 NUMTs, 10 settled: all old (0.12 to 0.26) and filled but one young one
  (110 bp at 93.6%), which is empty. No split.
- `pieris_mmom_*`: green-veined white (*Pieris napi*, ilPieNapi1.2, 319 Mb) against the small
  white (*P. rapae*), a deeper split (anchors' differences 0.18). 58 NUMTs (median 248 bp); 35
  settle, 29 empty up to a divergence of 0.22 and 6 filled: most of the NUMTs came after the
  split. The relative line agrees with the genes line on all 29 and raises them from weak to
  moderate. The split falls at 0.26, near the oldest events, and its bootstrap interval runs past
  the oldest (to 2.87 before open ends): mmom now reports it as 0.16 or more, `split_high` `-`.

## Nematodes

`nematode_scans.tsv`: plain scans of 23 ToL nematodes with the Nematoda gene set
(`/software/team301/mmom-db/metazoa/Nematoda`; 4 to 21 s each, 2026-12-10): 18 *Caenorhabditis*,
two *Panagrolaimus*, *Romanomermis nielseni*, *Acrobeloides maximus* and *Trichuris ovis*. Nematodes
carry few NUMTs: none in 12 of them, at most 5 (*C. plicata*), nearly all under 400 bp. The largest
is young, 10.8 kb at 98.9% in *C. dolens*, most of its 14 kb mitochondrion.

`nematode_pairs.tsv`: the three *Caenorhabditis* with most NUMTs (*C. plicata*, *C. virilis*, *C.
dolens*) against each of the 17 others, and *P. superbus* against *P. detritophagus*, with `mmom
relative`. Of 174 nuclear sites in 52 pairs, 137 find no anchor and 33 one side only: these species
are too far apart for the flanks to align over 500 bases, and where they do (3 pairs) they differ
by 0.29 to 0.30. The three empty sites (*C. dolens*'s 10.8 kb NUMT against *C. quiockensis*, a
100%-identity 108 bp NUMT of *C. virilis* against two others) give mito>nuclear, which the genes say
too, but a relative that far away dates nothing. Every mitochondrial side is filled. No closer pair
of nematodes with NUMTs is in ToL's releases; one would need sister species such as *C. briggsae*
and *C. nigoni* from elsewhere.

## Sites with other DNA: the empty rule

The squirrel's youngest NUMT was `unclear` because the grey squirrel has 4.9 kb of other DNA where
it sits, and the rule then wanted the flanks to meet within 100 bases plus a tenth of the insert.
Two scripts test changes to the rule on the prototype's alignments (`run.sh`'s
`windows.paf.gz`), for the four pairs (2026-12-10):

- `rules.py PLAIN_RUN REL_RUN windows.paf.gz > states.tsv` gives each nuclear site's state under
  mmom's rule as it was and four candidates (no cap of 64 anchors a side; anchors kept when B lacks
  flank as well as the insert; *room*, empty when the edges lie under half the insert apart; both),
  beside mmom's own. Under the old rule it agrees with mmom for all 102 squirrel and 28 bat sites,
  4813 of 5082 sycamore and 2761 of 2822 carrot sites (nearly all the rest `one` against `none`).
  Letting B lack flank too empties old sites: in sycamore, empty sites past a divergence of 0.3 go
  from 6 to 89. The room rule moves 29 unclear sites to empty (24 sycamore, 4 carrot, 1 squirrel),
  most of them young.
- `gaps.py pick DIR PLAIN_RUN`, then the `mmft extract` lines in its header, then
  `gaps.py what DIR`, says what B has between the edges of those 29 sites and of up to 40 diverged
  ones a pair: N bases, BLAST matches to the insert and to B's organelles, and the 16-mers it shares
  with the insert. `results/room_gaps.tsv` has the three pairs: 28 of the 29 hold none of the
  insert and no organelle DNA (at most 4 shared 16-mers); one old carrot site holds 347 bases of
  the insert at 86% (24 shared), so mmom's empty rule asks for fewer than 10 (`relative::SHARED`).
  Diverged sites are mostly other DNA too (7 of 85 with organelle DNA, 4 with some of the insert).

With the rule, `mmom relative` makes 21 more calls in sycamore, 3 in carrot and 1 in the squirrel
(E26, mito>nuclear); the 21 on events that the other lines had directed all name the same
recipient. The splits barely move (sycamore 0.0425 to 0.0434; carrot 0.2466 to 0.2464; squirrel
0.142 as before), and the bats are unchanged.

## Relatives at increasing distance (2026-12-18)

How much does `--relative` gain, and how far out does it still help? `ladder.sh` adds each of ten
relatives of carrot (drDauCaro2.hap1.1) to one scan without them (`--db viridiplantae`, one
thread): alone (`single_I`), and the closest I together (`cum_I`). `ladder.py BASE RUN...` sets
each run beside the scan: the nuclear sites settled (filled or empty), the events the other lines
had left unresolved and the relatives directed, and on events the other lines had directed,
whether the relatives put the host on the same side and the grades they raised (all columns in
`results/carrot_ladder.tsv`). The scan has
2,822 nuclear events; of all its events 628 are unresolved, 1,438 weak, 178 moderate and 1 strong.

| Relative (`ladder_rungs.tsv`) | Group | Sites settled | Unresolved directed | Grades raised | Split (K*) | Time |
|---|---|---|---|---|---|---|
| _Torilis japonica_ | Apioideae | 725 | 78 | 169 | 0.221 (0.194-0.266) | 4 min |
| _Anthriscus sylvestris_ | Apioideae | 898 | 55 | 133 | 0.161 (0.148-0.179) | 15 min |
| _Pastinaca sativa_ | Apioideae | 504 | 54 | 88 | 0.249 (0.214-0.304) | 6 min |
| _Oenanthe lachenalii_ | Apioideae | 536 | 66 | 140 | - | 2 min |
| _Eryngium campestre_ | Saniculoideae | 164 | 9 | 41 | - | 3 min |
| _Hedera helix_ | Araliaceae | 504 | 10 | 26 | 0.177 | 3 min |
| _Senecio vulgaris_ | Asterales | 454 | 1 | 1 | - | 4 min |
| _Solanum nigrum_ | Solanales | 496 | 0 | 2 | 0.231 | 6 min |
| _Arabidopsis thaliana_ | Brassicales | 1 | 0 | 1 | - | 1 min |
| _Phleum pratense_ | Poales | 0 | 0 | 1 | - | 4 min |

Each relative in carrot's subfamily directs 9-12% of the unresolved events and raises 88-169
grades; another subfamily or family directs about ten; other orders nothing. Stacked, two
relatives direct 110, four 157 and six to ten 164 (26%), with moderate calls 178 to 417 and strong
1 to 47; all ten take 39 minutes and 2.0 GB. No relative put the host on the other side from the
other lines (0 of 331 directed events with all ten); one event became conflicting, two relatives
disagreeing. Carrot's other haplotype (`../haplotype`) directs 57 of the 628, only 12 of them among
the relatives' 164: together 209 (33%).

The splits don't follow the tree (_Anthriscus_ nearer than _Torilis_), and past the family the
settled sites are nearly all filled (ivy 456 of 504, flanks only 5% apart): organelle-like DNA
beside the inserts aligning rather than the same sites. Those sites are `older` and cast no vote,
so directions are safe, but a split or age from a relative outside the family means little.
