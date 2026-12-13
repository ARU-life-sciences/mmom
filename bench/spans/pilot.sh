#!/bin/bash
# Reads across whole stretches on a pilot genome's own HiFi reads: `mmom reads --span` on its
# step-1 scan (scan.sh's or bench/reads/ploidy.sh's), the k-mers from its k31 table and the reads
# from its trimmed FASTA, on THREADS cores. pilot.py makes the tables of all of them.
#
# usage: pilot.sh MANIFEST INDEX BIN SCANS OUTDIR [THREADS]
#   MANIFEST: bench/reads/ploidy.tsv (name, species, 2n, ploidy, assembly, table, gene sets)
#   INDEX: 1-based row, or `array` for an LSF array's $LSB_JOBINDEX
#   e.g. bq -q yesterday -a 1-20%5 -n 1 -m 4G -t 24h -J spans_pilot -- $PWD/pilot.sh $PWD/../reads/ploidy.tsv array BIN SCANS OUT 1
set -euo pipefail
manifest=$1 index=$2 bin=$3 scans=$4 out=$5 threads=${6:-4}
[ "$index" = array ] && index=$LSB_JOBINDEX
export TMPDIR=/tmp
IFS=$'\t' read -r name _ _ _ _ ktab _ < <(sed -n "$((index + 1))p" "$manifest")
fa=$(dirname "$(dirname "$(dirname "$ktab")")")/fasta
mapfile -t files < <(ls "$fa"/*.trim.fasta.gz 2>/dev/null || ls "$fa"/*.fasta.gz)
args=()
for f in "${files[@]}"; do args+=(--reads "$f"); done
o=$out/$name
rm -rf "$o"
mkdir -p "$out"
/usr/bin/time -f "wall_s\t%e\nmaxrss_kb\t%M" -o "$out/$name.time.tsv" \
    "$bin" reads "$scans/$name" --kmers "$ktab" "${args[@]}" --span -t "$threads" -o "$o" 2> "$out/$name.log"
