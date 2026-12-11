"""Negative control for the junction test: false junctions that exist in no genome.

usage: chimeras.py WINDOWS.fa ORG.fa HALF N SEED > chimeras.fa

Each chimera C<j>_left is the first HALF bases of the j-th baseline window (B*, random nuclear
sequence) joined to HALF bases from a random place in the organelles, so its boundary sits at base
HALF with the "insert" to the right, as junction_counts.py expects for an '_left' window. The
baseline windows are written too, so junction_counts.py still has its baseline. Reads hold no k-mer
crossing these boundaries unless the same join happens to exist, so their crossing counts should be 0.
"""
import random
import sys

wins, org, half, n, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])


def fasta(path):
    name, seq = None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line)
    if name:
        yield name, "".join(seq)


base = [(k, s) for k, s in fasta(wins) if k.startswith("B")]
orgs = [s.upper() for _, s in fasta(org)]
rng = random.Random(seed)
weights = [len(s) for s in orgs]
for k, s in base:
    print(f">{k}\n{s}")
for j in range(min(n, len(base))):
    left = base[j][1][:half]
    o = rng.choices(orgs, weights)[0]
    p = rng.randrange(0, len(o) - half)
    print(f">C{j + 1}_left\n{left}{o[p:p + half]}")
