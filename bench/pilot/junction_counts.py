"""Summarise read k-mer counts across junction windows (onsm pilot).

usage: junction_counts.py windows.bed prof.txt HALF K > junctions.tsv

prof.txt is `mmkt prof --ascii`: 'Read<TAB>N' then one count per k-mer position, in the order of
the windows FASTA (= windows.bed). The boundary sits at base HALF of each 2*HALF window. A k-mer
starting at p covers bases p..p+K-1, so it crosses the boundary when HALF-K < p < HALF.
For an '_left' window the insert is to the right of the boundary; for '_right', to the left.
Flank and insert medians leave a 20 bp margin either side of the crossing k-mers.
Counts are also given relative to the baseline (median of the B* windows' medians).
"""
import statistics as st
import sys

bed, prof, half, k = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
names = [l.split("\t")[3].strip() for l in open(bed) if l.strip()]

profiles, cur = [], None
for line in open(prof):
    line = line.rstrip("\n")
    if line.startswith("#"):  # mm-io provenance ('#mm={json}') when stdout is a file
        continue
    if line.startswith("Read"):
        cur = []
        profiles.append(cur)
    elif line:
        cur.append(int(line))
assert len(profiles) == len(names), (len(profiles), len(names))

def med(v):
    return st.median(v) if v else float("nan")

base_meds = [med(p) for n, p in zip(names, profiles) if n.startswith("B")]
base = med(base_meds)
print(f"# baseline: median of {len(base_meds)} random nuclear window medians = {base}")
print("window\tflank_med\tcross_min\tcross_med\tcross_zero\tinsert_med\tflank_rel\tcross_rel\tinsert_rel")
for n, p in zip(names, profiles):
    if n.startswith("B"):
        continue
    left_side = [c for i, c in enumerate(p) if i < half - k - 20]
    right_side = [c for i, c in enumerate(p) if i > half + 20]
    cross = [c for i, c in enumerate(p) if half - k < i < half]
    flank, insert = (left_side, right_side) if n.endswith("_left") else (right_side, left_side)
    fm, cm, im = med(flank), med(cross), med(insert)
    rel = lambda x: f"{x / base:.2f}" if base else "nan"
    print(f"{n}\t{fm}\t{min(cross) if cross else 'nan'}\t{cm}\t{sum(c == 0 for c in cross)}/{len(cross)}\t"
          f"{im}\t{rel(fm)}\t{rel(cm)}\t{rel(im)}")
