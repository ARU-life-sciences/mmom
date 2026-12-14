#!/bin/bash
# Step 5: how far from each stretch with no anchors its anchors lie (examples/anchors.rs), for one
# pilot genome. anchors.py prep writes OUT/NAME.sites.tsv and OUT/NAME.depths first; anchors.py sum
# makes the tables.
#
# usage: anchors.sh MANIFEST INDEX BIN OUT [WINDOW] [THREADS]
#   MANIFEST: bench/reads/ploidy.tsv; INDEX: 1-based row, or `array` for $LSB_JOBINDEX
#   BIN: the anchors example (cargo build --release --example anchors)
#   e.g. bq -a 1-20%7 -n 1 -m 8G -t 2h -J spans_anchors -- $PWD/anchors.sh $PWD/../reads/ploidy.tsv array BIN OUT
set -euo pipefail
manifest=$1 index=$2 bin=$3 out=$4 window=${5:-20000} threads=${6:-1}
[ "$index" = array ] && index=$LSB_JOBINDEX
export TMPDIR=/tmp
IFS=$'\t' read -r name _ _ _ asm _ < <(sed -n "$((index + 1))p" "$manifest")
[ -s "$out/$name.sites.tsv" ] || { echo "no sites for $name"; exit 0; }
/usr/bin/time -f "wall_s\t%e\nmaxrss_kb\t%M" -o "$out/$name.anchors.time" \
    "$bin" "$asm" "$out/$name.sites.tsv" "$(cat "$out/$name.depths")" "$window" "$threads" > "$out/$name.anchors.tsv"
