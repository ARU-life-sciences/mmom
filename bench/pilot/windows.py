"""Pick junction windows for the onsm pilot.

usage: windows.py SEARCH.tsv NUCLEAR.len UNUSED HALF NLOCI NBASE > windows.bed 2> loci.tsv

SEARCH.tsv is mmat search output (blastn -outfmt 6), queries = organelle sequences, subjects =
nuclear sequences. Hits with identity >= 80% and length >= 100 bp are merged on the nuclear side
when <= 2 kb apart (one mosaic locus); the NLOCI largest loci get a window of 2*HALF bp centred
on each end (names L<i>_left / L<i>_right). NBASE random windows of 2*HALF bp in nuclear
sequences >= 1 Mb (seed 1) give the nuclear baseline (names B<j>). BED is 0-based half-open.
"""
import random
import sys
from collections import defaultdict

tsv, lens_path, _unused, half, nloci, nbase = sys.argv[1:7]
half, nloci, nbase = int(half), int(nloci), int(nbase)

lens = {}
for line in open(lens_path):
    f = line.split()
    lens[f[0]] = int(f[1])

hits = defaultdict(list)  # nuclear seq -> [(s, e, org, pident, len)]
for line in open(tsv):
    f = line.rstrip("\n").split("\t")
    q, s, pid, ln = f[0], f[1], float(f[2]), int(f[3])
    ss, se = int(f[8]), int(f[9])
    if pid < 80 or ln < 100:
        continue
    a, b = min(ss, se) - 1, max(ss, se)
    hits[s].append((a, b, q, pid, ln))

loci = []
for chrom, v in hits.items():
    v.sort()
    cur = None
    for a, b, q, pid, ln in v:
        if cur and a <= cur["e"] + 2000:
            cur["e"] = max(cur["e"], b)
            cur["n"] += 1
            cur["orgs"].add(q)
            cur["aligned"] += ln
            cur["idw"] += pid * ln
        else:
            if cur:
                loci.append(cur)
            cur = {"chrom": chrom, "s": a, "e": b, "n": 1, "orgs": {q}, "aligned": ln, "idw": pid * ln}
    if cur:
        loci.append(cur)

loci.sort(key=lambda x: -(x["e"] - x["s"]))
print("locus\tchrom\tstart\tend\tspan\tn_hits\taligned_bp\tmean_pident\torganelle_seqs", file=sys.stderr)
out = []
for i, L in enumerate(loci, 1):
    name = f"L{i}"
    print(f"{name}\t{L['chrom']}\t{L['s']}\t{L['e']}\t{L['e']-L['s']}\t{L['n']}\t{L['aligned']}\t"
          f"{L['idw']/L['aligned']:.2f}\t{','.join(sorted(L['orgs']))}", file=sys.stderr)
    if i > nloci:
        continue
    n = lens[L["chrom"]]
    if L["s"] - half >= 0:
        out.append((L["chrom"], L["s"] - half, L["s"] + half, f"{name}_left"))
    if L["e"] + half <= n:
        out.append((L["chrom"], L["e"] - half, L["e"] + half, f"{name}_right"))

rng = random.Random(1)
big = [(c, n) for c, n in lens.items() if n >= 1_000_000]
tot = sum(n for _, n in big)
for j in range(1, nbase + 1):
    x = rng.randrange(tot)
    for c, n in big:
        if x < n:
            s = min(max(0, x), n - 2 * half)
            out.append((c, s, s + 2 * half, f"B{j}"))
            break
        x -= n

for c, s, e, nm in out:
    print(f"{c}\t{s}\t{e}\t{nm}")
