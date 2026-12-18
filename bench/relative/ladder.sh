#!/usr/bin/env bash
# Carrot's relative ladder: what each relative adds to the directions, alone and stacked, from the
# closest (rung 1) to the furthest (rung 10, a grass) in ladder_rungs.tsv.
#
#   ladder.sh MMOM OUT base         # carrot (drDauCaro2.hap1.1) scanned without relatives: OUT/base
#   ladder.sh MMOM OUT single I     # rung I alone, added with `mmom relative`: OUT/single_I
#   ladder.sh MMOM OUT cum I        # rungs 1 to I together: OUT/cum_I
#
# I may be `array` ($LSB_JOBINDEX). Each run writes OUT/NAME.time (seconds, peak KB) and NAME.log;
# then `ladder.py OUT/base OUT/single_* OUT/cum_* > ladder.tsv`.
set -euo pipefail
mmom=$1 out=$2 mode=$3 i=${4:-0}; [ "$i" = array ] && i=$LSB_JOBINDEX
here=$(cd "$(dirname "$0")" && pwd)
export TMPDIR=${TMPDIR_JOB:-/tmp}
asm=/lustre/scratch122/tol/data/1/c/d/7/3/b/Daucus_carota/assembly/release/drDauCaro2.hap1.1/insdc/GCA_982551395.1.fa.gz
path() { awk -F'\t' -v i="$1" '$1==i {print $3}' "$here/ladder_rungs.tsv"; }
case $mode in
  base) o=$out/base; rm -rf "$o"
        /usr/bin/time -f '%e %M' -o "$o.time" "$mmom" scan "$asm" --db /software/team301/mmom-db/viridiplantae -o "$o" -t 1 2> "$o.log" ;;
  single) o=$out/single_$i; rm -rf "$o"
        /usr/bin/time -f '%e %M' -o "$o.time" "$mmom" relative "$out/base" "$(path "$i")" -o "$o" -t 1 2> "$o.log" ;;
  cum) o=$out/cum_$i; rm -rf "$o"; rels=(); for j in $(seq 1 "$i"); do rels+=("$(path "$j")"); done
        /usr/bin/time -f '%e %M' -o "$o.time" "$mmom" relative "$out/base" "${rels[@]}" -o "$o" -t 1 2> "$o.log" ;;
esac
