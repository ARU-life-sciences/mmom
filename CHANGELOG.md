# Changelog

## 0.1.0 (Trapella)

The first release: DNA shared between the nucleus, the mitochondrion and the plastid of one
genome assembly, in one Rust binary on mmat, mmhm, mmkt, gfatk and mmft. It replaces onsm 0.1,
which called minimap2 and samtools.

- `mmom scan` finds the compartments (from ToL and INSDC headers, or `--organelle`/`--assign`),
  searches each organelle against the nucleus and the plastid against the mitochondrion with
  mmat's dc-megablast, folds each organelle's repeats onto their first copy, and joins pieces
  within `--gap` bases into events. Genes come from DNA profile HMMs (`--db`, built by the
  scripts in `db/`) scanned with mmhm. Each event gets a direction from up to six lines (genes,
  extent, mosaic, copies, junction and, with `--relative`, a relative's genome), a class and a
  grade.
- `mmom reads` (or `scan --kmers`/`--reads`) tests each event's joins against the reads' k-mers
  (a FastK table or the reads themselves), without mapping. The genome's copy depth comes from the
  reads' k-mer histogram.
- `mmom graph` reads an organelle's assembly graph (GFA) against its sequence and the reads, and
  gives each low-depth side path a verdict; `scan` joins events into chains through it.
- `mmom relative` adds relatives' genomes to a finished scan; `mmom check` shows the compartments
  found; `mmom simulate` plants transfers at known places for measuring mmom.
- Measured against truth: every NUMT of 1 kb or more in a published human catalogue (149 of 149
  on T2T-CHM13, with no event outside it), nothing from shuffled organelles, and 89 to 96% of
  planted transfers found in Arabidopsis, carrot and a mammal (`bench/`).
