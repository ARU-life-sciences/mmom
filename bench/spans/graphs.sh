#!/bin/bash
# Reads across the side pieces of the 18 flagged mitochondrial graphs (bench/chains): `mmom graph`
# as bench/chains/run.sh runs it (the oatk graph and resolved contigs, the plastid's, the species'
# k31 table for the side paths' k-mers, the project's graph depth, the nuclear assembly where ToL
# has released one), with the species' own HiFi FASTA and --span, giving sidespans.tsv.
#
# usage: graphs.sh MANIFEST INDEX BIN OUTDIR [THREADS]
#   MANIFEST: bench/chains/manifest.tsv (species, gfa, assembled, plastid, ktab, nuclear, graph_depth)
#   INDEX: 1-based row, or `array` for an LSF array's $LSB_JOBINDEX
#   e.g. bq -q yesterday -a 1-18%5 -n 1 -m 8G -t 24h -J spans_graphs -- $PWD/graphs.sh $PWD/../chains/manifest.tsv array BIN OUT 1
# The nuclear depths bench/chains/README.md gives where the k-mer histogram's peak is not the
# nucleus's are passed as there: Vandenboschia speciosa 6, Thymus pulegioides 79.
set -euo pipefail
manifest=$1 index=$2 bin=$3 out=$4 threads=${5:-1}
[ "$index" = array ] && index=$LSB_JOBINDEX
export TMPDIR=/tmp
IFS=$'\t' read -r sp gfa asm pt ktab nuc depth < <(sed -n "$((index + 1))p" "$manifest")
o=$out/$sp
rm -rf "$o"
mkdir -p "$o"
fa=$(dirname "$(dirname "$(dirname "$ktab")")")/fasta
mapfile -t files < <(ls "$fa"/*.trim.fasta.gz 2>/dev/null || ls "$fa"/*.fasta.gz)
linear=$(grep '^>' "$asm" | { grep -v 'circular=true' || true; } | sed 's/^>//; s/[[:space:]].*//' | paste -sd, -)
args=(graph "$gfa" --assembled "$asm" --kmers "$ktab" --graph-depth "$depth" --span -t "$threads" -o "$o")
for f in "${files[@]}"; do args+=(--reads "$f"); done
case $sp in
    Vandenboschia_speciosa) args+=(--depth 6) ;;
    Thymus_pulegioides) args+=(--depth 79) ;;
esac
[ "$pt" != none ] && args+=(--plastid "$pt")
[ "$nuc" != none ] && args+=(--nuclear "$nuc")
[ -n "$linear" ] && args+=(--linear "$linear")
/usr/bin/time -f "wall_s\t%e\nmaxrss_kb\t%M" -o "$o/time.tsv" "$bin" "${args[@]}" 2> "$o/log.txt"
