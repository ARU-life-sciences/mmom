# Gene sets for `mmom scan --db DIR`

A set directory holds one HMM file per compartment, named for it: `mito.hmm`, `plastid.hmm`,
`nuclear.hmm` (DNA profile HMMs in HMMER's text format, one model per gene family), and
`SOURCES.tsv` saying where each came from. `--genes NAME=FILE` replaces one of them.

| Script | Builds |
|---|---|
| `nuclear.sh OUT.hmm LINEAGE` | the nucleus's set, for the homology test: the two below joined, with the lineage's ATP synthase models (`--join OUT.hmm PART.hmm...` joins parts already built) |
| `nuclear_rrna.sh OUT.hmm` | eukaryotic 18S, 28S, 5.8S and 5S rRNA models from Rfam's seed alignments (RF01960, RF02543, RF00002, RF00001; CC0) |
| `nuclear_atp.sh OUT.hmm [WORK] [LINEAGE]` | models of the nuclear genes for the mitochondrial ATP synthase's alpha and beta subunits (ATP5F1A/B), homologous to the organelles' atp1, atpA and atpB: the coding sequences of the Ensembl Compara orthologues of a human (vertebrata), fly (invertebrata), Arabidopsis (viridiplantae: beta only, a plant's alpha being the mitochondrion's atp1) or yeast (fungi) gene, up to 200 species each, aligned with MAFFT on one thread so a rebuild is exact |
| `viridiplantae.sh DIR` | OatkDB's Viridiplantae mitochondrial (76 families) and plastid (114) sets, plus the nuclear set (rRNA and the plant ATP synthase beta) |
| `metazoa.sh download WORK`, then `metazoa.sh build WORK SET` and `metazoa.sh install WORK OUT SET` per set | per phylum, a mitochondrial set built by OatkDB's pipeline from NCBI RefSeq complete mitogenomes, plus the nuclear set (rRNA and the ATP synthase alpha and beta: vertebrate for Chordata, invertebrate for the rest) |
| `oatkdb_refseq` | OatkDB's `oatkdb` with an Entrez query option and a download-only mode (used by `metazoa.sh`) |

The metazoan sets are Chordata, Arthropoda, Mollusca, Cnidaria, Nematoda, Platyhelminthes,
Annelida, Echinodermata, Porifera and Nemertea (each with 20 or more RefSeq complete mitogenomes
in December 2026), and `other` (Metazoa outside Arthropoda and Chordata) for phyla with fewer.

Downloads need network access (rfam.org, rest.ensembl.org, NCBI E-utilities), so run `download`
and the nuclear scripts on a head or agentic node; `build` runs MAFFT and HMMER's hmmbuild and belongs in
a job, with WORK on Lustre. The farm's compute nodes see `/software` read-only, so `install` (which
copies the set to OUT and removes its work folder) runs on a head or agentic node when OUT is there. Tools: HMMER 3.4, MAFFT 7.525, seqtk, GNU parallel, Entrez Direct and Python 3 with
Biopython, at the team301 paths OatkDB uses.

The ATP synthase models' sequences were checked against Arabidopsis's plastome with dc-megablast:
none is organelle DNA (best matches 72.5-81.8%; the plant beta against atpB at 77%).

On the farm the built sets are in `/software/team301/mmom-db/` (`viridiplantae/`,
`metazoa/PHYLUM/`).
