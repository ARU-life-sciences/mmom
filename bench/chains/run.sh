#!/bin/bash
# mmom's side-path verdicts for one organelle graph flagged by plant_organellar_database's
# qc_basic_stats (low_depth_paths.tsv): `mmom graph` with the oatk mitochondrial graph, its resolved
# contigs, the plastid's, the species' HiFi k-mer table and (where ToL has released one) the
# nuclear assembly. Low segments are judged against the project's own graph depth (the
# length-weighted median depth of gene-bearing unitigs), so the pieces are the ones it flagged.
# Contigs whose headers don't say circular=true are read as linear.
#
# usage: run.sh MANIFEST INDEX BIN OUTDIR
#   MANIFEST: species, gfa, assembled, plastid, ktab, nuclear (or none), graph_depth; a header line
#   INDEX: 1-based row, or `array` for an LSF array's $LSB_JOBINDEX
#   e.g. bq -a 1-18 -n 2 -m 8G -t 1h -J mmom_sidepaths -- $PWD/run.sh $PWD/manifest.tsv array BIN OUT
#   EXTRA (environment): more options for `mmom graph`, e.g. EXTRA="--depth 6" where the k-mer
#   histogram's peak is not the nucleus's (Vandenboschia speciosa: a 10.5 Gb genome read at ~6x)
set -euo pipefail
manifest=$1 index=$2 bin=$3 out=$4
[ "$index" = array ] && index=$LSB_JOBINDEX
export TMPDIR=/tmp
IFS=$'\t' read -r sp gfa asm pt ktab nuc depth < <(sed -n "$((index + 1))p" "$manifest")
o=$out/$sp
mkdir -p "$o"
linear=$(grep '^>' "$asm" | { grep -v 'circular=true' || true; } | sed 's/^>//; s/[[:space:]].*//' | paste -sd, -)
args=(graph "$gfa" --assembled "$asm" --kmers "$ktab" --graph-depth "$depth" -o "$o")
# EXTRA: more options for mmom graph, such as a nuclear depth the histogram gets wrong (--depth 6)
[ -n "${EXTRA:-}" ] && read -ra extra <<< "$EXTRA" && args+=("${extra[@]}")
[ "$pt" != none ] && args+=(--plastid "$pt")
[ "$nuc" != none ] && args+=(--nuclear "$nuc")
[ -n "$linear" ] && args+=(--linear "$linear")
/usr/bin/time -f "wall_s\t%e\nmaxrss_kb\t%M" -o "$o/time.tsv" "$bin" "${args[@]}" 2> "$o/log.txt"
