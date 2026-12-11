#!/usr/bin/env bash
# Nuclear rRNA models for mmom's homology test (--genes nuclear=, or nuclear.hmm in a --db set):
# eukaryotic 18S, 28S, 5.8S and 5S rRNA, built with HMMER's hmmbuild from Rfam's seed
# alignments (CC0; the same source barrnap's euk.hmm comes from).
#
#   db/nuclear_rrna.sh OUT.hmm [WORKDIR]
#
# Needs network access to rfam.org (run it on a head or agentic node, not in a job) and HMMER
# 3.4's hmmbuild ($HMMBUILD, else on PATH, else team301's). Writes OUT.hmm and OUT.hmm.sources.tsv.
set -euo pipefail
out=${1:?usage: nuclear_rrna.sh OUT.hmm [WORKDIR]}
work=${2:-$(mktemp -d)}
mkdir -p "$work" "$(dirname "$out")"
hmmbuild=${HMMBUILD:-$(command -v hmmbuild || echo /software/team301/hmmer-3.4/src/hmmbuild)}
# Rfam family, model name in mmom's tables
families="RF01960:18S_rRNA RF02543:28S_rRNA RF00002:5_8S_rRNA RF00001:5S_rRNA"
curl -sSf --max-time 60 -o "$work/README" https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/README 2>/dev/null || : > "$work/README"
release=$(grep -m1 -o 'Release [0-9.]*' "$work/README" || echo "Release unknown")
: > "$out.tmp"
printf 'model\torigin\tsequences\tmodel_length\tsource\n' > "$out.sources.tsv"
for f in $families; do
    acc=${f%%:*}; name=${f#*:}
    curl -sSfL --max-time 300 -o "$work/$acc.sto" "https://rfam.org/family/$acc/alignment/stockholm"
    head -1 "$work/$acc.sto" | grep -q '^# STOCKHOLM' || { echo "$acc: not a Stockholm file" >&2; exit 1; }
    id=$(awk '/^#=GF ID/ {print $3; exit}' "$work/$acc.sto")
    "$hmmbuild" --dna -n "$name" "$work/$acc.hmm" "$work/$acc.sto" > "$work/$acc.log"
    nseq=$(awk '$1 == "NSEQ" {print $2; exit}' "$work/$acc.hmm")
    leng=$(awk '$1 == "LENG" {print $2; exit}' "$work/$acc.hmm")
    cat "$work/$acc.hmm" >> "$out.tmp"
    printf '%s\tRfam %s (%s), seed alignment\t%s\t%s\tRfam %s (CC0), hmmbuild --dna\n' "$name" "$acc" "$id" "$nseq" "$leng" "${release#Release }" >> "$out.sources.tsv"
done
mv "$out.tmp" "$out"
cat "$out.sources.tsv"
