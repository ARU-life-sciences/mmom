# Known cases

## Human T2T-CHM13v2.0 against a published NUMT catalogue (2026-12-11)

The animal known case, and the first 3 Gb genome timed. The truth is Tian et al. 2023 (*Genes*
14:2092, "Comprehensive identification of mitochondrial pseudogenes (NUMTs) in the human
telomere-to-telomere reference genome", CC BY 4.0), File S2, sheet T2T-CHR13: 958 merged NUMT
regions (631,156 bp) on chromosomes 1-22, X and Y. They were found by blastn of 128,367 human
mitochondrial sequences (47,525 whole mitogenomes and 80,841 control regions) against the
assembly, with identity above 63%, e-values below 1e-4 and at least 28 bp. Its coordinates are on
T2T-CHM13 itself, so no liftover is needed; chromosome names map to CHM13v2.0's accessions in
`.fai` order (chr1 = CP068277.2 ... chrX = CP068255.2, chrY = CP086569.2, chrM = CP068254.1).
The assembly is NPG's copy on the farm (`/nfs/srpipe_references/references/Homo_sapiens/T2T-CHM13v2.0`).
Its headers don't say `organelle: mitochondrion`, so chrM goes in with `--assign mito=CP068254.1`.

```
bq -m 8G -n 1 -t 1h -l 'blast/2.15.0--pl5321h6f7f691_1' -J chm13 -- bench/known/run.sh $PWD/bin/mmom OUT [THREADS]
```

`run.sh` reads the catalogue from the paper's supplementary zip (`OUT/dl/s1.zip`, from
https://www.mdpi.com/article/10.3390/genes14112092/s1; `xlsx2tsv.py` reads the sheet with the
standard library). Each region's identity is that of its best blastn HSPs (the paper's scoring,
`-task blastn -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -evalue 1e-4`) against CHM13's own
chrM, doubled. The scan uses the Chordata gene set. `compare.py` calls a region found when
mmom's nuclear events with the mitochondrion cover at least half of it, as `bench/simulate`
scores planted copies.

The plain FASTA on /nfs stalled two compute-node jobs at 0% CPU for 8 minutes before anything was
read, so `run.sh` reads it once into a BGZF copy on Lustre (3 minutes on farm22-agentic1), or takes
one made before as `CHM13=PATH`. A rerun of the whole harness gave byte-identical events and
comparison tables.

Results (`results/`, mmom 0.1.0 at 9391ffc, the tree merged as main 521b6a0):

- **Time.** One core: 97 s wall (73.5 s user, 22.9 s system), peak 1.49 GB. Four cores: 44.5 s,
  peak 1.73 GB. All 10 tables are identical at one and four threads (`chm13_timing.tsv`).
- **Events.** 371 nuclear events with the mitochondrion: 346 NUMT (16 strong, 64 moderate, 266 weak; at c8dc817 17, 64 and 265, before the mosaic line left out
  gene-free places that 10 or more nuclear events share)
  and 25 unresolved, each with `probable` NUMT. No event of any other class, and none outside the
  catalogue: every one overlaps a catalogue region (`chm13_extra.tsv` is empty).
- **Recall.** mmom's events cover 572,051 of the catalogue's 631,156 bp (90.6%). By region
  (`chm13_recall.tsv`): every region of 1 kb or more (149 of 149); 201 of 236 of 300-1,000 bp;
  181 of 355 of 100-300 bp; and 16 of 218 under 100 bp, below mmom's 100-column minimum.
- **What is missed.** 157 catalogue regions (18,772 bp) have no blastn hit to CHM13's own chrM at
  the paper's settings; mmom finds 9 of them. Of the 35 missed regions of 300 bp or more:
  - 8 have no chrM hit;
  - 25 are below 77% identity (old and short), one of them (chr7, 541 bp) 41% covered;
  - one (chr3, 355 bp, 81%) is 45% covered, just under the half needed;
  - one (chr12, 724 bp, 90%) is a tandem array of a 47 bp unit, each copy matching the same 50
    bp of chrM, not a 724 bp NUMT.

  The 174 missed regions of 100-300 bp are 83 with no chrM hit, 77 below 80%, 13 at 80-90% and
  one at 90-95%. Every region of 100 bp or more at 95% or above is found. Short, old NUMTs fall
  below mmom's e-value (1e-10 in a 3 Gb search), against the catalogue's 1e-4.
- **Boundaries.** For the 292 regions found by an event of their own, the median distance between
  mmom's end and the catalogue's is 1 bp; 85.6% of ends lie within 10 bp and 97.8% within 50 bp.
  The longest catalogue NUMT (chr4, 14,855 bp, 75.70%) is one event of 14,836 bp at 75.70%.
- **Direction.** Every call is NUMT or probable NUMT, which is right for a human: there is no
  plastid, and human mtDNA holds no nuclear DNA. 77 events join two or more catalogue regions,
  as their host sides lie within mmom's 2 kb gap.

The plant known cases (Arabidopsis's chromosome 2 NUMT, carrot's plastid IR insert, *Cucurbita
pepo*'s mitochondrion and *Asclepias syriaca*'s plastid insert) were checked at stage 2; see
`bench/stage1/` and the commit history.
