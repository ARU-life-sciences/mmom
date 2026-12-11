#!/usr/bin/env bash
# Plant transfers in an assembly, scan it and score the events: one job per genome.
#
#   run.sh MMOM NAME GENOME DB OUT [SEED] [-- simulate options]
#
#   bq -m 8G -n 1 -t 2h -J sim_NAME -- bench/simulate/run.sh $PWD/bin/mmom NAME GENOME.fa.gz DB OUT
#
# Writes OUT/NAME/{truth.tsv, scan/, score.tsv, summary.tsv} and deletes the edited assembly.
# Huge pages are turned off for mmom (farm22's THP stalls; bench/stage1/thp.sh).
set -euo pipefail
mmom=$1; name=$2; genome=$3; db=$4; out=$5; seed=${6:-1}
shift 6 2>/dev/null || shift $#
[[ ${1:-} == -- ]] && shift
here=$(cd "$(dirname "$0")" && pwd)
export TMPDIR=${TMPDIR_JOB:-/tmp}
o=$out/$name; mkdir -p "$o"
nothp=(python3 -c "import ctypes,os,sys; assert ctypes.CDLL(None).prctl(41,1,0,0,0)==0; os.execv(sys.argv[1], sys.argv[1:])")
/usr/bin/time -f "simulate wall_s=%e maxrss_kb=%M" "${nothp[@]}" "$mmom" simulate "$genome" -o "$o" --seed "$seed" "$@"
/usr/bin/time -f "scan wall_s=%e maxrss_kb=%M" "${nothp[@]}" "$mmom" scan "$o/genome.fa" -t 1 -o "$o/scan" --db "$db"
rm -f "$o/genome.fa"
python3 "$here/score.py" "$o/truth.tsv" "$o/scan/events.tsv" "$o"
