#!/bin/bash
# One case of cases.tsv with two builds: OLD, NEW, then OLD again (to tell a real difference from
# a run that isn't deterministic). Each run in OUT/NAME/{old,new,old2}; OUT/NAME.cmp.tsv says for
# every output file `same`, `DIFF` (old = old2, new differs) or `NONDET` (old != old2), the
# provenance lines (#mm ...) left out; OUT/NAME.time.tsv the wall seconds and peak memory of each.
#
# usage: run.sh CASES INDEX OLD NEW OUT [THREADS]
#   CASES: cases.tsv (name, then mmom's arguments, {o} standing for the output folder)
#   INDEX: 1-based row, or `array` for an LSF array's $LSB_JOBINDEX
#   e.g. bq -a 1-27 -n 1 -m 16G -t 4h -J mmom_deps -- $PWD/run.sh $PWD/cases.tsv array OLD NEW OUT
set -euo pipefail
cases=$1 index=$2 old=$3 new=$4 out=$5 threads=${6:-1}
[ "$index" = array ] && index=$LSB_JOBINDEX
export TMPDIR=/tmp
IFS=$'\t' read -r name cmd < <(grep -v '^#' "$cases" | sed -n "${index}p")
mkdir -p "$out"
rm -rf "${out:?}/$name" && mkdir -p "$out/$name"
printf 'run\twall_s\tmaxrss_kb\n' > "$out/$name.time.tsv"
for run in old new old2; do
  bin=$old; [ "$run" = new ] && bin=$new
  o=$out/$name/$run
  read -ra args <<< "${cmd//\{o\}/$o}"
  /usr/bin/time -f "$run\t%e\t%M" -a -o "$out/$name.time.tsv" "$bin" "${args[@]}" -t "$threads" 2> "$out/$name/$run.log"
done
strip() { [ -f "$1" ] || return 0; case $1 in *.gz) zcat -f "$1" ;; *) cat "$1" ;; esac | grep -av '^#mm ' || true; }
: > "$out/$name.cmp.tsv"
for f in $(cd "$out/$name" && { ls old; ls new; } | sort -u); do
  if ! cmp -s <(strip "$out/$name/old/$f") <(strip "$out/$name/old2/$f"); then s=NONDET
  elif cmp -s <(strip "$out/$name/old/$f") <(strip "$out/$name/new/$f"); then s=same
  else s=DIFF; fi
  printf '%s\t%s\t%s\n' "$name" "$f" "$s" >> "$out/$name.cmp.tsv"
done
