#!/usr/bin/env bash
# One genome's two haplotypes: scan the first, then add the second with `mmom relative --haplotype`.
#
#   run.sh MMOM NAME HAP1 HAP2 DB OUT
#
# Writes OUT/NAME/{plain,with}/ (the tables without and with the haplotype line) and
# OUT/NAME/times.tsv; compare.py sets them side by side.
set -euo pipefail
mmom=$1; name=$2; hap1=$3; hap2=$4; db=$5; out=$6
export TMPDIR=${TMPDIR_JOB:-/tmp}
o=$out/$name; rm -rf "$o"; mkdir -p "$o"
printf 'step\twall_s\tmaxrss_kb\n' > "$o/times.tsv"
/usr/bin/time -f "scan\t%e\t%M" -a -o "$o/times.tsv" "$mmom" scan "$hap1" --db "$db" -t 1 -o "$o/plain" 2> "$o/plain.log"
/usr/bin/time -f "haplotype\t%e\t%M" -a -o "$o/times.tsv" "$mmom" relative "$o/plain" --haplotype "$hap2" -t 1 -o "$o/with" 2> "$o/with.log"
