#!/usr/bin/env bash
# Nuclear F1-ATP synthase alpha and beta models for mmom's homology test: the nuclear genes
# (ATP5F1A, ATP5F1B; a plant's ATP2; a fungus's ATP1, ATP2) are homologous to the organelles'
# atp1, atpA and atpB and match them at 65 to 76% over exons, so without models of their own the
# nuclear side of such an event carries none of the nucleus's genes and the event reads as an old
# NUMT or NUPT. DNA profile HMMs built with HMMER's hmmbuild from MAFFT alignments of the coding
# sequences of each gene's orthologues in Ensembl (REST API, Compara: vertebrates, metazoa,
# plants, fungi).
#
#   db/nuclear_atp.sh OUT.hmm [WORKDIR] [LINEAGE]
#
# LINEAGE is the nucleus's: vertebrata (alpha and beta), invertebrata (Ensembl Metazoa: alpha and
# beta), viridiplantae (beta only: a plant's alpha is the mitochondrion's atp1), fungi, or all
# (the default). Needs network access to rest.ensembl.org (run it on a head or agentic node, not in
# a job), MAFFT and HMMER 3.4's hmmbuild ($MAFFT, $HMMBUILD, else on PATH) and Python 3. Writes
# OUT.hmm and OUT.hmm.sources.tsv; db/nuclear.sh joins them to the rRNA models.
set -euo pipefail
out=${1:?usage: nuclear_atp.sh OUT.hmm [WORKDIR] [LINEAGE]}
work=${2:-$(mktemp -d)}
lineage=${3:-all}
case $lineage in vertebrata|invertebrata|viridiplantae|fungi|all) ;; *) echo "nuclear_atp.sh: unknown lineage '$lineage'" >&2; exit 2 ;; esac
mkdir -p "$work" "$(dirname "$out")"
hmmbuild=${HMMBUILD:-$(command -v hmmbuild || echo /software/team301/hmmer-3.4/src/hmmbuild)}
mafft=${MAFFT:-$(command -v mafft)}
here=$(cd "$(dirname "$0")" && pwd)
# model name : Compara division : species : gene (the orthologues of this gene)
genes="ATP5F1A_vertebrata:vertebrates:homo_sapiens:ENSG00000152234
ATP5F1B_vertebrata:vertebrates:homo_sapiens:ENSG00000110955
ATP5F1A_invertebrata:metazoa:drosophila_melanogaster:FBgn0011211
ATP5F1B_invertebrata:metazoa:drosophila_melanogaster:FBgn0010217
ATP5F1B_viridiplantae:plants:arabidopsis_thaliana:AT5G08670
ATP5F1A_fungi:fungi:saccharomyces_cerevisiae:YBL099W
ATP5F1B_fungi:fungi:saccharomyces_cerevisiae:YJR121W"
: > "$out.tmp"
printf 'model\torigin\tsequences\tmodel_length\tsource\n' > "$out.sources.tsv"
for g in $genes; do
    IFS=: read -r name division species gene <<< "$g"
    [ "$lineage" = all ] || [ "${name#*_}" = "$lineage" ] || continue
    compara=$([ "$division" = vertebrates ] && echo "" || echo ";compara=$division")
    curl -sSf --max-time 600 -H 'Content-Type: application/json' \
        "https://rest.ensembl.org/homology/id/$species/$gene?type=orthologues;sequence=cds;aligned=0$compara" -o "$work/$name.json"
    python3 -I "$here/nuclear_atp_cds.py" "$work/$name.json" > "$work/$name.fa"
    n=$(grep -c '^>' "$work/$name.fa")
    [ "$n" -ge 10 ] || { echo "$name: only $n sequences" >&2; exit 1; }
    # one thread: MAFFT's threaded runs differ from run to run, and the set should rebuild exactly
    "$mafft" --auto --thread 1 --quiet "$work/$name.fa" > "$work/$name.aln.fa"
    "$hmmbuild" --dna -n "$name" "$work/$name.hmm" "$work/$name.aln.fa" > "$work/$name.log"
    leng=$(awk '$1 == "LENG" {print $2; exit}' "$work/$name.hmm")
    cat "$work/$name.hmm" >> "$out.tmp"
    printf '%s\tEnsembl %s, orthologues of %s %s\t%s\t%s\tEnsembl Compara (REST, %s), MAFFT --auto, hmmbuild --dna\n' \
        "$name" "$division" "$species" "$gene" "$n" "$leng" "$(date +%Y-%m-%d)" >> "$out.sources.tsv"
done
mv "$out.tmp" "$out"
cat "$out.sources.tsv"
