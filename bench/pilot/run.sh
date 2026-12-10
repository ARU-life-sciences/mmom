#!/bin/bash
# onsm pilot (2026-12-10): can the user's crates find DNA moved between compartments,
# fast enough for ~2,700 genomes, and can read k-mers check each junction without mapping reads?
#
# Per genome (a ToL INSDC release, organelles labelled "organelle: ..." in the headers):
#   1. split nuclear / mito / plastid with mmft grep;
#   2. time mmat search (blastn dc-megablast, e <= 1e-10) and mmat align (FastGA) of the
#      organelles against the nuclear genome, and of the plastid against the mito;
#   3. take the largest nuclear loci from the search, cut 500 bp windows across each end, plus
#      random nuclear windows as a baseline, and profile them against the HiFi FastK k31 table
#      with mmkt (per-position read k-mer counts).
#
# usage: run.sh NAME ASSEMBLY.fa.gz KTAB OUTDIR BINDIR
# BINDIR holds frozen copies of mmat, mmkt and mmft. Big intermediates live in node-local /tmp.
set -euo pipefail
name=$1 asm=$2 ktab=$3 out=$4 bin=$5
here=$(cd "$(dirname "$0")" && pwd)
T=${LSB_DJOB_NUMPROC:-8}
export TMPDIR=/tmp
w=$(mktemp -d /tmp/onsm_pilot.XXXXXX)
trap 'rm -rf "$w"' EXIT
mkdir -p "$out"
cd "$w"

times="$out/times.tsv"
echo -e "step\twall_s\tuser_s\tsys_s\tmaxrss_kb" > "$times"
tm() { local tag=$1; shift; /usr/bin/time -f "$tag\t%e\t%U\t%S\t%M" -a -o "$times" "$@"; }

{
  echo -e "name\t$name"; echo -e "assembly\t$asm"; echo -e "ktab\t$ktab"; echo -e "threads\t$T"
  echo -e "host\t$(hostname)"; echo -e "cpu\t$(lscpu | sed -n 's/^Model name: *//p')"
  for b in mmat mmkt mmft; do echo -e "$b\t$("$bin/$b" --version | head -1)"; done
} > "$out/meta.tsv"

# 1. compartments from the INSDC headers
tm split_mito "$bin/mmft" grep -r 'organelle: *mitochondrion' "$asm" -o mito.fa
tm split_pltd "$bin/mmft" grep -r 'organelle: *(plastid|chloroplast)' "$asm" -o plastid.fa
tm split_nuc  "$bin/mmft" grep -v -r 'organelle:' "$asm" -o nuclear.fa
cat mito.fa plastid.fa > org.fa
"$bin/mmft" len mito.fa    | awk -v OFS='\t' '{print "mito", $1, $2}'    >  "$out/compartments.tsv"
"$bin/mmft" len plastid.fa | awk -v OFS='\t' '{print "plastid", $1, $2}' >> "$out/compartments.tsv"
"$bin/mmft" len nuclear.fa > nuclear.len
awk -v OFS='\t' '{n++; s+=$2} END {print "nuclear", n" seqs", s}' nuclear.len >> "$out/compartments.tsv"

# 2. the two engines
tm search_org_nuc "$bin/mmat" search -e 1e-10 -t "$T" -o s_org_nuc.tsv org.fa nuclear.fa
tm align_org_nuc  "$bin/mmat" align -t "$T" -o a_org_nuc.paf org.fa nuclear.fa || touch a_org_nuc.paf
if [ -s plastid.fa ] && [ -s mito.fa ]; then
  tm search_pltd_mito "$bin/mmat" search -e 1e-10 -t "$T" -o s_pltd_mito.tsv plastid.fa mito.fa
  tm align_pltd_mito  "$bin/mmat" align -t "$T" -o a_pltd_mito.paf plastid.fa mito.fa || touch a_pltd_mito.paf
fi
for f in s_org_nuc.tsv a_org_nuc.paf s_pltd_mito.tsv a_pltd_mito.paf; do
  if [ -e "$f" ]; then gzip -c "$f" > "$out/$f.gz"; fi
done

# 3. junction windows of the largest loci, and baseline windows, against the read k-mer table
python3 -I "$here/windows.py" s_org_nuc.tsv nuclear.len - 250 40 200 \
  > windows.bed 2> "$out/loci.tsv" || true
"$bin/mmft" extract -N -b windows.bed nuclear.fa > windows.fa
cp windows.bed "$out/windows.bed"
tm profile "$bin/mmkt" profile -T "$T" -t "$ktab" -o win windows.fa
"$bin/mmkt" prof --ascii win > win.prof.txt
python3 -I "$here/junction_counts.py" windows.bed win.prof.txt 250 31 > "$out/junctions.tsv"
echo done > "$out/DONE"
