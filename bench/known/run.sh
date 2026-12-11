#!/usr/bin/env bash
# Human T2T-CHM13v2.0 against a published NUMT catalogue (Tian et al. 2023, Genes 14:2092).
#
#   run.sh MMOM OUT [THREADS]        (bq -m 8G -n 1 -t 1h -- bench/known/run.sh $PWD/bin/mmom OUT)
#
# Needs: the farm's T2T-CHM13v2.0 (NPG's copy, read once into OUT as BGZF: the plain FASTA on /nfs
# stalled two compute-node jobs at 0% CPU), the paper's supplementary zip (File S2, sheet
# T2T-CHR13) in OUT/dl/s1.zip from https://www.mdpi.com/article/10.3390/genes14112092/s1,
# blastn 2.15 (module blast/2.15.0--pl5321h6f7f691_1) and mmft. Writes OUT/scan/ (mmom's run),
# OUT/catalogue.bed, OUT/cat_vs_chrM.tsv and OUT/chm13_{regions,recall,extra}.tsv.
set -euo pipefail
mmom=$1; out=$2; threads=${3:-1}
here=$(cd "$(dirname "$0")" && pwd)
export TMPDIR=${TMPDIR_JOB:-/tmp}
src=/nfs/srpipe_references/references/Homo_sapiens/T2T-CHM13v2.0/all/fasta/T2T-CHM13v2.0.fa
mkdir -p "$out"
# CHM13=PATH uses a BGZF copy made before (mmft seq SRC -o PATH; mmft faidx PATH).
asm=${CHM13:-$out/chm13v2.fa.gz}
[[ -s $asm.fai ]] || { mmft seq "$src" -o "$asm"; mmft faidx "$asm"; }
# The catalogue: chromosome names to CHM13v2.0's accessions (the .fai order is chr1..22, X, Y, M).
python3 -I - "$out/dl/s1.zip" "$out" <<'PY'
import sys, zipfile
z = zipfile.ZipFile(sys.argv[1]); out = sys.argv[2]
z.extract("Sup_files/File_S2.NUMTs in three reference genomes.xlsx", out + "/dl")
PY
python3 -I "$here/xlsx2tsv.py" "$out/dl/Sup_files/File_S2.NUMTs in three reference genomes.xlsx" "$out/S2" > /dev/null
python3 - "$asm.fai" "$out/S2.T2T-CHR13.tsv" > "$out/catalogue.bed" <<'PY'
import sys
names = [l.split("\t")[0] for l in open(sys.argv[1])]
chrs = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
acc = dict(zip(chrs, names))
for i, l in enumerate(open(sys.argv[2])):
    if i == 0:
        continue
    c, s, e, w = l.rstrip("\n").split("\t")
    print(f"{acc[c]}\t{s}\t{e}\tN{i:04d}_{c}")
PY
# Each catalogue region's identity: the paper's blastn scoring against CHM13's own chrM, doubled.
mmft extract "$asm" -b "$out/catalogue.bed" -N > "$out/catalogue.fa"
mmft extract "$asm" CP068254.1 | python3 -c "import sys; s=''.join(l.strip() for l in sys.stdin if not l.startswith('>')); print('>chrM2'); print(s+s)" > "$out/chrM2.fa"
blastn -task blastn -query "$out/catalogue.fa" -subject "$out/chrM2.fa" -reward 2 -penalty -3 -gapopen 5 -gapextend 2 \
  -evalue 1e-4 -outfmt '6 qseqid qlen qstart qend sstart send pident length evalue bitscore' > "$out/cat_vs_chrM.tsv"
/usr/bin/time -f "chm13 threads=$threads wall_s=%e cpu_s=%U+%S maxrss_kb=%M" "$mmom" scan "$asm" --assign mito=CP068254.1 \
  --db /software/team301/mmom-db/metazoa/Chordata -t "$threads" -o "$out/scan"
python3 "$here/compare.py" "$out/catalogue.bed" "$out/cat_vs_chrM.tsv" "$out/scan/events.tsv" "$out"
