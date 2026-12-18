#!/usr/bin/env bash
# Planted transfers in a diploid: simulate with the second haplotype written as an assembly, scan,
# add the haplotype, and score both against the truth.
#
#   planted.sh MMOM NAME GENOME DB OUT [SEED] [-- simulate options]
#
# Writes OUT/NAME/{truth.tsv, plain/, with/, plain_score/, with_score/}; deletes the edited
# assembly, the haplotype and the reads (made, at depth 0.01, only to draw the haplotypes: a quarter of the
# transfers into the nucleus on the first haplotype only, a tenth of all in neither).
set -euo pipefail
mmom=$1; name=$2; genome=$3; db=$4; out=$5; seed=${6:-1}
shift 6 2>/dev/null || shift $#
[[ ${1:-} == -- ]] && shift
here=$(cd "$(dirname "$0")" && pwd)
export TMPDIR=${TMPDIR_JOB:-/tmp}
o=$out/$name; rm -rf "$o"; mkdir -p "$o"
"$mmom" simulate "$genome" -o "$o" --seed "$seed" --reads 0.01 --haplotypes "$@" 2> "$o/simulate.log"
"$mmom" scan "$o/genome.fa" --db "$db" -t 1 -o "$o/plain" 2> "$o/plain.log"
"$mmom" relative "$o/plain" --haplotype "$o/haplotype2.fa" -t 1 -o "$o/with" 2> "$o/with.log"
rm -f "$o/genome.fa" "$o/haplotype2.fa" "$o/reads.fa"
for s in plain with; do
  mkdir -p "$o/${s}_score"
  python3 "$here/../simulate/score.py" "$o/truth.tsv" "$o/$s/events.tsv" "$o/${s}_score" > /dev/null
done
