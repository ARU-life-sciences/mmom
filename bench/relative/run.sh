#!/bin/bash
# Prototype of mmom's two-genome test: an mmom run of genome A, and a relative B (one FASTA with
# its organelles labelled in the headers, as ToL's are). Aligns the windows around A's nuclear
# events to B, and A's organelles to B's, with mmat align (FastGA's method), then gives each
# event's two sites a state in B and a call (sides.py). Run it as a job: bq -n 4 -m 8G.
# Usage: run.sh MMAT RUN_DIR A.fa.gz B.fa.gz OUT
set -euo pipefail
mmat=$1; run=$2; A=$3; B=$4; out=$5; here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"; t=${TMPDIR:-/tmp}
python3 "$here/windows.py" "$run" 20000 > "$out/windows.bed"
mmft extract -N -b "$out/windows.bed" "$A" -o "$t/windows.$$.fa.gz"
/usr/bin/time -f "windows wall_s=%e user_s=%U maxrss_kb=%M" "$mmat" align -t "${LSB_DJOB_NUMPROC:-4}" -P "$t" "$t/windows.$$.fa.gz" "$B" | gzip -c > "$out/windows.paf.gz"
rm -f "$t/windows.$$.fa.gz"
# the organelles, each against B's of the same kind (by the header's organelle: label)
for kind in mitochondrion plastid; do
  a=$(rg -v '^#' "$run/compartments.tsv" | awk -v k="${kind/mitochondrion/mito}" '$1==k {print $2}')
  b=$(zcat -f "$B" | rg "^>" | rg "organelle: $kind" | sed 's/^>//; s/ .*//' || true)
  [ -n "$a" ] && [ -n "$b" ] || continue
  mmft extract "$A" $a > "$t/a.$$.fa"; mmft extract "$B" $b > "$t/b.$$.fa"
  "$mmat" align -t 1 "$t/a.$$.fa" "$t/b.$$.fa" > "$out/$kind.paf"; rm -f "$t/a.$$.fa" "$t/b.$$.fa"
done
python3 "$here/sides.py" "$run" "$out/windows.paf.gz" "$out"/*.paf > "$out/sides.tsv"
