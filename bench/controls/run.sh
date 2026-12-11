#!/usr/bin/env bash
# Negative controls: organelles that cannot have given or taken anything in this genome.
#
#   run.sh MMOM OUT ath|squirrel     (bq -m 6G -n 1 -t 3h -- bench/controls/run.sh $PWD/bin/mmom OUT squirrel)
#
# ath:      Arabidopsis thaliana (ddAraThal4.1) as it is, with its mitochondrion and plastid each
#           shuffled (seeds 1-3, dinucleotide counts kept), and with the red squirrel's mitochondrion
#           in place of its own (its plastid kept).
# squirrel: red squirrel (mSciVul1.2) as it is, with its mitochondrion shuffled (seeds 1-3), and
#           with Arabidopsis's mitochondrion and plastid in place of its own.
# Writes OUT/org/ (the organelles), OUT/NAME/ (each run) and the runs' times on stderr.
set -euo pipefail
mmom=$1; out=$2; which=$3
here=$(cd "$(dirname "$0")" && pwd)
export TMPDIR=${TMPDIR_JOB:-/tmp}
A=/lustre/scratch122/tol/data/a/9/2/8/7/3/Arabidopsis_thaliana/assembly/release/ddAraThal4.1/insdc/GCA_933208065.1.fa.gz
Q=/lustre/scratch122/tol/data/1/a/9/f/5/3/Sciurus_vulgaris/assembly/release/mSciVul1.2/insdc/GCA_902686455.2.fa.gz
V=/software/team301/mmom-db/viridiplantae; C=/software/team301/mmom-db/metazoa/Chordata
O=$out/org; mkdir -p "$O"
[[ -s $O/ath_mito.fa ]] || mmft extract "$A" OW119601.1 > "$O/ath_mito.fa"
[[ -s $O/ath_plastid.fa ]] || mmft extract "$A" OW119602.1 > "$O/ath_plastid.fa"
[[ -s $O/sq_mito.fa ]] || mmft extract "$Q" LR822068.1 > "$O/sq_mito.fa"
for s in 1 2 3; do
  for o in ath_mito ath_plastid sq_mito; do
    [[ -s $O/${o}_shuf$s.fa ]] || python3 "$here/dishuffle.py" "$O/$o.fa" $s > "$O/${o}_shuf$s.fa"
  done
done
# Huge pages off for mmom (farm22's THP stalls; bench/stage1/thp.sh).
nothp=(python3 -c "import ctypes,os,sys; assert ctypes.CDLL(None).prctl(41,1,0,0,0)==0; os.execv(sys.argv[1], sys.argv[1:])")
run() { local name=$1; shift; /usr/bin/time -f "$name wall_s=%e cpu_s=%U+%S maxrss_kb=%M" "${nothp[@]}" "$mmom" scan "$@" -t 1 -o "$out/$name"; }
case $which in
ath)
  run ath_real "$A" --db "$V"
  for s in 1 2 3; do run ath_shuf$s "$A" --organelle mito=$O/ath_mito_shuf$s.fa --organelle plastid=$O/ath_plastid_shuf$s.fa --db "$V"; done
  run ath_sqmito "$A" --organelle mito=$O/sq_mito.fa --db "$V" --genes mito=$C/mito.hmm ;;
squirrel)
  run sq_real "$Q" --db "$C"
  for s in 1 2 3; do run sq_shuf$s "$Q" --organelle mito=$O/sq_mito_shuf$s.fa --db "$C"; done
  # the plant organelles' sets, and the nucleus's own (a vertebrate's ATP synthase genes)
  run sq_athorg "$Q" --organelle mito=$O/ath_mito.fa --organelle plastid=$O/ath_plastid.fa --db "$V" --genes nuclear=$C/nuclear.hmm ;;
*) echo "run.sh: ath or squirrel" >&2; exit 2 ;;
esac
