#!/usr/bin/env bash
# The nucleus's gene set for mmom's homology test (nuclear.hmm in a --db set): Rfam's eukaryotic
# rRNA models (db/nuclear_rrna.sh) and the lineage's nuclear F1-ATP synthase alpha and beta models
# (db/nuclear_atp.sh), in one file.
#
#   db/nuclear.sh OUT.hmm LINEAGE [WORKDIR]       LINEAGE: vertebrata, invertebrata, viridiplantae,
#                                                 fungi or all (see nuclear_atp.sh)
#   db/nuclear.sh --join OUT.hmm PART.hmm...      join parts already built, with their .sources.tsv
#
# Needs what the two builders need: network access to rfam.org and rest.ensembl.org (a head or
# agentic node, not a job), MAFFT, HMMER 3.4's hmmbuild and Python 3; a few minutes. Writes OUT.hmm
# and OUT.hmm.sources.tsv.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
join_parts() {
    local out=$1; shift
    for p in "$@"; do
        cmp -s <(head -1 "$p.sources.tsv") <(head -1 "$1.sources.tsv") \
            || { echo "nuclear.sh: $p.sources.tsv has other columns than $1.sources.tsv" >&2; exit 1; }
    done
    cat "$@" > "$out.tmp"
    { head -1 "$1.sources.tsv"; for p in "$@"; do tail -n +2 "$p.sources.tsv"; done; } > "$out.sources.tsv.tmp"
    mv "$out.tmp" "$out"
    mv "$out.sources.tsv.tmp" "$out.sources.tsv"
    cat "$out.sources.tsv"
}
if [ "${1:-}" = --join ]; then
    shift
    [ $# -ge 2 ] || { echo "usage: nuclear.sh --join OUT.hmm PART.hmm..." >&2; exit 2; }
    join_parts "$@"
    exit
fi
out=${1:?usage: nuclear.sh OUT.hmm LINEAGE [WORKDIR]}
lineage=${2:?usage: nuclear.sh OUT.hmm LINEAGE [WORKDIR]}
work=${3:-$(mktemp -d)}
mkdir -p "$work" "$(dirname "$out")"
"$here/nuclear_rrna.sh" "$work/rrna.hmm" "$work/rfam" > /dev/null
"$here/nuclear_atp.sh" "$work/atp.hmm" "$work/atp" "$lineage" > /dev/null
join_parts "$out" "$work/rrna.hmm" "$work/atp.hmm"
