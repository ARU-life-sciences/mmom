# Negative controls: organelles that gave and took nothing (2026-12-11)

Planted transfers (`bench/simulate`) measure recall, but they say nothing about false events.
These runs give mmom organelles that cannot have exchanged DNA with the genome, so anything that
comes back is either a false call or something that can be explained:

- **Shuffled organelles.** Each organelle is shuffled with its length and dinucleotide counts kept
  (`dishuffle.py`, Altschul & Erickson's random Eulerian walk; seeds 1-3; about a quarter of
  positions keep their base, as chance gives).
- **A distant lineage's organelles.** A congener's mitochondrion, or even another plant family's,
  would rightly hit this genome's NUMTs, because plant mitochondrial genes are conserved. So the
  swap crosses kingdoms: Arabidopsis's nucleus (and its own plastid) with the red squirrel's
  mitochondrion, and the red squirrel's nucleus with Arabidopsis's mitochondrion and plastid.

```
bq -m 4G -n 1 -t 1h -J ctl_ath -- bench/controls/run.sh $PWD/bin/mmom OUT ath
bq -m 6G -n 1 -t 3h -J ctl_sq  -- bench/controls/run.sh $PWD/bin/mmom OUT squirrel
python3 bench/controls/summarise.py OUT bench/controls/results
```

The genomes are *Arabidopsis thaliana* (ddAraThal4.1; Viridiplantae set) and the red squirrel
(*Sciurus vulgaris*, mSciVul1.2, 2.9 Gb; Chordata set); the squirrel with Arabidopsis's
organelles takes the Viridiplantae set for them and the Chordata nuclear set for its nucleus
(`--genes nuclear=`). The tables are from mmom 0.1.0 after dc308b6, whose nuclear sets hold the
ATP synthase models; the first run, at 9391ffc, differed only in the three events below that
these models now call homology. `results/controls.tsv` has one row per run, and
`results/controls_events.tsv` each nuclear event of a control, with whether it lies inside an event
of the genome's own run (`*_real`).

Results:

- **Shuffled: nothing.** No alignment passes, in any of the six runs (Arabidopsis's mitochondrion
  and plastid, three seeds; the squirrel's mitochondrion, three seeds). Each Arabidopsis run took
  18-20 s and each squirrel run 75-76 s on one core.
- **Squirrel mitochondrion in Arabidopsis: two events.** Both are the squirrel's COX1 against plant
  COX1 at 66.8%, at two places inside Arabidopsis's own chromosome 2 NUMT (which its own run calls
  NUMT+MTPT at 98.96%). This is deep homology of the most conserved mitochondrial gene, found at a
  real NUMT. The squirrel mitochondrion gives no event with Arabidopsis's plastid.
- **Arabidopsis's organelles in the squirrel: four nuclear events**, at 65.5-75.8%:
  - One (708 bp, cox1, 68.5%) lies inside the squirrel's own 14.3 kb NUMT (97.8% in its own run):
    again plant cox1 matching mammal COX1 at a real NUMT.
  - Three were **false transfer calls** at 9391ffc: atpB twice (604 bp at 65.5%; 433 bp in three
    pieces over 2,951 bp at 75.8%) and atp1/atpA (235 bp at 71.5%). None lies in a squirrel NUMT.
    The pieces spaced like exons point to the nuclear genes of the mitochondrial ATP synthase's
    alpha and beta subunits (ATP5F1A/B), which are homologous to the organelle genes. The nuclear
    set then held only rRNA, so the homology rule couldn't tell a nuclear protein-coding homologue
    from an insert, and they were called NUPT and NUMT on the gene line alone. The nuclear sets
    now hold models of these genes (`db/nuclear_atp.sh`), and all three are `homology`.
  - The other 12 events of that run are between Arabidopsis's own mitochondrion and plastid
    (its MTPTs), as in its own run, and are not part of the control.

So mmom makes no call from unrelated sequence. The false calls it made came from genes conserved
across eukaryotes, below 76% identity and graded weak, and the nuclear ATP synthase models now
catch them. The same models turn three NUPTs each in Arabidopsis's and carrot's own runs into
homology: plastid atpB against the nuclear beta gene at 72-74%. Other nuclear homologues of
organelle genes, if any reach this identity, would still pass as transfers.
