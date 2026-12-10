#!/bin/bash
# onsm pilot negative control: can the junction test say "unsupported"? Profiles 50 made-up
# junctions per genome (random nuclear sequence joined to random organelle sequence, chimeras.py)
# against the read k-mer table; their crossing k-mers should be missing from the reads.
#
# usage: negctl.sh BINDIR OUTDIR...      (OUTDIRs from run.sh; writes OUTDIR/negctl.tsv)
set -euo pipefail
bin=$1; shift
here=$(cd "$(dirname "$0")" && pwd)
T=${LSB_DJOB_NUMPROC:-1}
export TMPDIR=/tmp
w=$(mktemp -d /tmp/onsm_neg.XXXXXX)
trap 'rm -rf "$w"' EXIT
for out in "$@"; do
  asm=$(awk -F'\t' '$1 == "assembly" {print $2}' "$out/meta.tsv")
  ktab=$(awk -F'\t' '$1 == "ktab" {print $2}' "$out/meta.tsv")
  rm -rf "${w:?}"/*
  "$bin/mmft" grep -v -r 'organelle:' "$asm" -o "$w/nuclear.fa"
  "$bin/mmft" grep -r 'organelle:' "$asm" -o "$w/org.fa"
  "$bin/mmft" extract -N -b "$out/windows.bed" "$w/nuclear.fa" > "$w/windows.fa"
  python3 -I "$here/chimeras.py" "$w/windows.fa" "$w/org.fa" 250 50 1 > "$w/chim.fa"
  awk '/^>/ {n = substr($1, 2); print n "\t" n}' "$w/chim.fa" > "$w/chim.names"
  # junction_counts.py takes window names from column 4 of a BED; only the names are used
  awk -v OFS='\t' '{print "x", 0, 500, $1}' "$w/chim.names" > "$w/chim.bed"
  "$bin/mmkt" profile -T "$T" -t "$ktab" -o "$w/chim" "$w/chim.fa"
  "$bin/mmkt" prof --ascii "$w/chim" > "$w/chim.prof.txt"
  python3 -I "$here/junction_counts.py" "$w/chim.bed" "$w/chim.prof.txt" 250 31 > "$out/negctl.tsv"
done
