#!/bin/bash
# Reads across graph side pieces against a truth: N pairs of recombining repeats planted in
# Arabidopsis's mitochondrion (`mmom simulate --recombining`), their recombinant forms read at
# 2.5-14% of the organelle's depth or (a fifth of them) in no read, with reads of 10-20 kb at a
# nuclear depth of 30 and the organelles at 50 times it. `mmom graph --span` on the simulated graph
# gives sidespans.tsv (walks.py scores it against repeats.tsv); a scan with the graph, with --span
# and without, checks that the other tables do not change.
#
# usage: walks.sh BIN OUTDIR [SEED] [N] [THREADS]
#   e.g. bq -q yesterday -n 4 -m 16G -t 2h -J spans_walks -- $PWD/walks.sh BIN OUT 5 20 4
set -euo pipefail
bin=$1 out=$2 seed=${3:-5} n=${4:-20} threads=${5:-4}
export TMPDIR=/tmp
asm=/lustre/scratch122/tol/data/a/9/2/8/7/3/Arabidopsis_thaliana/assembly/release/ddAraThal4.1/insdc/GCA_933208065.1.fa.gz
db=/software/team301/mmom-db/viridiplantae
rm -rf "$out"
mkdir -p "$out"
sim=$out/sim
"$bin" simulate "$asm" -o "$sim" -n 4 --kinds nuclear-in-mito,mtpt --recombining "$n" --reads 30 --organelle-depth 50 --unread 0.2 --seed "$seed" 2> "$out/sim.log"
mmft extract "$sim/genome.fa" OW119601.1 > "$out/mito.fa"
/usr/bin/time -f "wall_s\t%e\nmaxrss_kb\t%M" -o "$out/graph.time.tsv" \
    "$bin" graph "$sim/mito.gfa" --assembled "$out/mito.fa" --reads "$sim/reads.fa" --depth 30 --span -t "$threads" -o "$out/graph" 2> "$out/graph.log"
for span in "" --span; do
    "$bin" scan "$sim/genome.fa" --db "$db" --graph "mito=$sim/mito.gfa" --reads "$sim/reads.fa" $span --no-provenance -t "$threads" -o "$out/scan$span" 2> "$out/scan$span.log"
done
# the reads and the genome are made again from the seed if wanted
rm -f "$sim/reads.fa" "$sim/genome.fa"
