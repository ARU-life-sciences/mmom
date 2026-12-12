#!/bin/bash
# The genome's copies of each place, measured by mmom from a ToL assembly and its HiFi k31 table:
# `mmom scan --kmers` on one row of ploidy.tsv (name, species, GoaT's 2n and ploidy, assembly,
# table, gene sets), on one core. ploidy.py makes the table of all of them.
#
# usage: ploidy.sh MANIFEST INDEX BIN OUTDIR
#   INDEX: 1-based row, or `array` for an LSF array's $LSB_JOBINDEX
#   e.g. bq -a 1-20 -n 1 -m 16G -t 4h -J mmom_ploidy -- $PWD/ploidy.sh $PWD/ploidy.tsv array BIN OUT
set -euo pipefail
manifest=$1 index=$2 bin=$3 out=$4
[ "$index" = array ] && index=$LSB_JOBINDEX
export TMPDIR=/tmp
IFS=$'\t' read -r name _ _ _ asm ktab db < <(sed -n "$((index + 1))p" "$manifest")
o=$out/$name
rm -rf "$o"
mkdir -p "$out"
/usr/bin/time -f "wall_s\t%e\nmaxrss_kb\t%M" -o "$out/$name.time.tsv" "$bin" scan "$asm" --db "$db" --kmers "$ktab" -o "$o"
