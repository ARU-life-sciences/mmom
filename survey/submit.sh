#!/usr/bin/env bash
# Submit a survey manifest's genomes not yet done as LSF arrays, one per resource tier (threads,
# memory, hours: the manifest's columns), each at most LIMIT running at once.
#
#   submit.sh MANIFEST OUT [LIMIT]      LIMIT default 200; DRY=1 prints the bq lines only
#
# Each tier's rows go to OUT/arrays/NAME.T<threads>_M<mem>_H<hours>.tsv (the manifest's header and
# its rows not in OUT/runs), and its array runs run_one.sh on them; jobs are named mmom_NAME_TIER
# and log to OUT/logs/. Run again after failures: genomes done are left out. A job LSF killed at
# its memory limit leaves no tarball, so once every job has ended, MEMX=2 submits what is left with
# twice the memory. Needs OUT/bin/mmom.
set -euo pipefail
manifest=$1 out=$2 limit=${3:-200}
here=$(cd "$(dirname "$0")" && pwd)
name=$(basename "$manifest" .tsv)
[ -x "$out/bin/mmom" ] || { echo "no $out/bin/mmom: copy the release binary there first" >&2; exit 2; }
out=$(cd "$out" && pwd) manifest=$(cd "$(dirname "$manifest")" && pwd)/$(basename "$manifest")
mkdir -p "$out/arrays" "$out/logs"
cp "$here/run_one.sh" "$out/bin/run_one.sh"   # jobs run this copy: never edit a script a job is running
rm -f "$out/arrays/$name".T*.tsv
awk -F'\t' -v out="$out" -v name="$name" '
  NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; head = $0; next }
  {
    done = out "/runs/" $c["group"] "/" $c["id"] ".tar.gz"
    if (system("test -s \"" done "\"") == 0) next
    f = out "/arrays/" name ".T" $c["threads"] "_M" $c["mem_gb"] "_H" $c["hours"] ".tsv"
    if (!(f in seen)) { print head > f; seen[f] = 1 }
    print > f
  }' "$manifest"
shopt -s nullglob
for t in "$out/arrays/$name".T*.tsv; do
  n=$(($(wc -l < "$t") - 1))
  tier=$(basename "$t" .tsv); tier=${tier#"$name".}
  IFS=_ read -r th mem hrs <<< "$tier"
  th=${th#T} mem=$((${mem#M} * ${MEMX:-1})) hrs=${hrs#H}
  cmd=(bq -a "1-$n%$limit" -n "$th" -m "${mem}G" -t "${hrs}h" -J "mmom_${name}_$tier" -- "$out/bin/run_one.sh" "$t" "$out")
  if [ "${DRY:-0}" = 1 ]; then
    echo "$n genomes: ${cmd[*]}"
  else
    (cd "$out" && echo "$n genomes: $tier: $("${cmd[@]}")")
  fi
done
