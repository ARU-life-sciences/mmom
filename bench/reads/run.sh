#!/bin/bash
# mmom read evidence on a real genome, and its negative control.
#
#   1. scan the assembly with its HiFi k-mer table (--kmers), timed;
#   2. plant transfers in the assembly (mmom simulate, no reads: no molecule has them) and scan
#      that with the same table: every planted transfer found must come back unsupported, and the
#      real events must keep their support (score.py).
#
# usage: run.sh NAME ASSEMBLY.fa.gz KTAB DB BIN OUTDIR
#   e.g. bq -n 1 -m 16G -t 4h -J mmom_reads_ath -- $PWD/run.sh ath "$(tol -f ddAraThal4)" \
#        "$(tol -k 'Arabidopsis thaliana')/fastk.ktab" /software/team301/mmom-db/viridiplantae BIN OUT
set -euo pipefail
name=$1 asm=$2 ktab=$3 db=$4 bin=$5 out=$6
export TMPDIR=/tmp
o=$out/$name
mkdir -p "$o"
times=$o/times.tsv
echo -e "step\twall_s\tuser_s\tsys_s\tmaxrss_kb" > "$times"
tm() { local tag=$1; shift; /usr/bin/time -f "$tag\t%e\t%U\t%S\t%M" -a -o "$times" "$@"; }
{
  echo -e "name\t$name"; echo -e "assembly\t$asm"; echo -e "ktab\t$ktab"; echo -e "db\t$db"
  echo -e "threads\t${LSB_DJOB_NUMPROC:-}"; echo -e "host\t$(hostname)"; echo -e "mmom\t$("$bin" --version)"
} > "$o/meta.tsv"

# 1. the assembly: without reads, then the reads added to the finished run (`mmom reads`)
tm scan "$bin" scan "$asm" --db "$db" -o "$o/real" 2> "$o/real.log"
tm reads "$bin" reads "$o/real" --kmers "$ktab" 2>> "$o/real.log"

# 2. transfers planted in it, scanned with the real reads (the planted genome is kept beside the
#    results, so `mmom reads OUTDIR/NAME/negctl --kmers KTAB` can test it again; delete it after)
tm simulate "$bin" simulate "$asm" -o "$o/sim" -n 10 --seed 7 2> "$o/negctl.log"
cp "$o/sim/truth.tsv" "$o/truth.tsv"
tm negctl "$bin" scan "$o/sim/genome.fa" --db "$db" --kmers "$ktab" -o "$o/negctl" 2>> "$o/negctl.log"
