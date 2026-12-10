#!/bin/bash
# thp.sh BIN FASTA: `BIN scan FASTA` on one core three times with transparent huge pages
# allowed and three times with them off for the process (prctl PR_SET_THP_DISABLE),
# alternating, counting the node's compaction stalls around each run. Submitted to chosen
# nodes with: bq -m 4G -n 1 -t 3h -J mmom_thp_NODE -B "-m NODE" -- $PWD/thp.sh BIN FASTA
set -uo pipefail
export TMPDIR=/tmp
bin=$1; fa=$2
o=$(mktemp -d); trap 'rm -rf "$o"' EXIT
echo "node=$(hostname) thp_enabled=$(cat /sys/kernel/mm/transparent_hugepage/enabled) thp_defrag=$(cat /sys/kernel/mm/transparent_hugepage/defrag)"
v() { awk -v k=$1 '$1==k{print $2}' /proc/vmstat; }
for i in 1 2 3; do
  for mode in thp nothp; do
    pre=(); [ $mode = nothp ] && pre=(python3 -c "import ctypes,os,sys; assert ctypes.CDLL(None).prctl(41,1,0,0,0)==0; os.execv(sys.argv[1], sys.argv[1:])")
    c0=$(v compact_stall); a0=$(v thp_fault_alloc); b0=$(v thp_fault_fallback)
    /usr/bin/time -f "wall_s=%e user_s=%U sys_s=%S" "${pre[@]}" "$bin" scan "$fa" -t 1 -o "$o/r" >/dev/null 2>"$o/err"
    echo "$mode run=$i $(tail -1 $o/err) compact_stall=+$(( $(v compact_stall)-c0 )) thp_fault_alloc=+$(( $(v thp_fault_alloc)-a0 )) thp_fault_fallback=+$(( $(v thp_fault_fallback)-b0 ))"
  done
done
