#!/bin/bash
# The read lengths of one genome's HiFi reads, as a histogram: the trimmed FASTA ToL keeps beside
# the k31 table (pacbio/fasta/*.trim.fasta.gz, else any *.fasta.gz there), in 500-bp bins.
#
# usage: readlen.sh NAME KTAB OUTDIR   (writes OUTDIR/NAME.tsv: bin_start, reads, bases)
#        readlen.sh LIST array OUTDIR  (LIST's row $LSB_JOBINDEX: name, ktab; for an LSF array)
#   e.g. bq -n 2 -m 2G -t 4h -J readlen_ath -- $PWD/readlen.sh ath KTAB OUT
set -euo pipefail
name=$1 ktab=$2 out=$3
[ "$ktab" = array ] && IFS=$'\t' read -r name ktab < <(sed -n "${LSB_JOBINDEX}p" "$1")
export TMPDIR=/tmp
d=$(dirname "$(dirname "$(dirname "$ktab")")")/fasta
shopt -s nullglob
files=("$d"/*.trim.fasta.gz)
[ ${#files[@]} -gt 0 ] || files=("$d"/*.fasta.gz)
[ ${#files[@]} -gt 0 ] || { echo "no FASTA in $d" >&2; exit 1; }
mkdir -p "$out"
{
  echo -e "bin_start\treads\tbases"
  mmft len -j 2 "${files[@]}" | awk -F'\t' '{b = int($NF / 500) * 500; n[b]++; s[b] += $NF}
    END {for (b in n) print b "\t" n[b] "\t" s[b]}' | sort -k1,1n
} > "$out/$name.tsv.part"
mv "$out/$name.tsv.part" "$out/$name.tsv"
