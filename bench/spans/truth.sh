#!/bin/bash
# Reads across whole stretches against a truth: transfers planted in a real assembly (`mmom
# simulate`, 20 of each kind, each changing up to 20 bases of its site), with reads of 10-20 kb at a
# depth of DEPTH (30) over PLOIDY haplotypes (a quarter of nuclear transfers on some of them, a tenth of all
# in no read), scanned with the reads and --span on THREADS cores. truth.py scores it.
#
# usage: truth.sh NAME ASSEMBLY GENE_SETS BIN OUTDIR [PLOIDY] [THREADS] [DEPTH]
#   e.g. bq -q yesterday -n 2 -m 8G -t 12h -J spans_truth_ath -- $PWD/truth.sh ath ASM DB BIN OUT 2 2 30
set -euo pipefail
name=$1 asm=$2 db=$3 bin=$4 out=$5 ploidy=${6:-2} threads=${7:-4} depth=${8:-30}
export TMPDIR=/tmp
o=$out/$name
rm -rf "$o"
mkdir -p "$o"
"$bin" simulate "$asm" -o "$o/sim" --site-changes 20 --reads "$depth" --ploidy "$ploidy" --seed 11 --no-provenance 2> "$o/simulate.log"
/usr/bin/time -f "wall_s\t%e\nmaxrss_kb\t%M" -o "$o/scan.time.tsv" \
    "$bin" scan "$o/sim/genome.fa" --db "$db" --reads "$o/sim/reads.fa" --span -t "$threads" -o "$o/scan" 2> "$o/scan.log"
# the reads and the genome are made again from the seed if wanted
rm -f "$o/sim/reads.fa" "$o/sim/genome.fa"
