#!/bin/bash
# onsm pilot, step 3 only: rerun the read k-mer junction check from a finished run.sh output dir
# (its windows.bed and meta.tsv), for each OUTDIR given. Added 2026-12-10 after the first runs
# failed to parse `mmkt prof` output that started with an mm-io '#mm=' provenance line.
#
# usage: junctions.sh BINDIR OUTDIR...
set -euo pipefail
bin=$1; shift
here=$(cd "$(dirname "$0")" && pwd)
T=${LSB_DJOB_NUMPROC:-1}
export TMPDIR=/tmp
w=$(mktemp -d /tmp/onsm_junc.XXXXXX)
trap 'rm -rf "$w"' EXIT
for out in "$@"; do
  asm=$(awk -F'\t' '$1 == "assembly" {print $2}' "$out/meta.tsv")
  ktab=$(awk -F'\t' '$1 == "ktab" {print $2}' "$out/meta.tsv")
  times="$out/times.tsv"
  sed -i '/^profile\t/d' "$times"
  rm -f "$w"/*
  "$bin/mmft" grep -v -r 'organelle:' "$asm" -o "$w/nuclear.fa"
  "$bin/mmft" extract -N -b "$out/windows.bed" "$w/nuclear.fa" > "$w/windows.fa"
  /usr/bin/time -f "profile\t%e\t%U\t%S\t%M" -a -o "$times" \
    "$bin/mmkt" profile -T "$T" -t "$ktab" -o "$w/win" "$w/windows.fa"
  "$bin/mmkt" prof --ascii "$w/win" > "$w/win.prof.txt"
  python3 -I "$here/junction_counts.py" "$out/windows.bed" "$w/win.prof.txt" 250 31 > "$out/junctions.tsv"
  echo done > "$out/DONE"
done
