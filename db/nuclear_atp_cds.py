"""Coding sequences of a gene's orthologues from an Ensembl REST homology reply (JSON), as FASTA
for db/nuclear_atp.sh: one per species (the longest), only whole codons of A, C, G and T, within
a third of the median length, identical sequences once, at most 200 spread evenly over the
species in name order.

    python3 -I nuclear_atp_cds.py REPLY.json > CDS.fa
"""

import json
import statistics
import sys

MAX = 200


def main():
    reply = json.load(open(sys.argv[1]))
    best = {}
    for data in reply.get("data", []):
        for h in data.get("homologies", []):
            t = h.get("target") or {}
            species, seq = t.get("species"), (t.get("seq") or "").upper()
            if not species or not seq or len(seq) % 3 or set(seq) - set("ACGT"):
                continue
            if len(seq) > len(best.get(species, ("", ""))[1]):
                best[species] = (t.get("id", ""), seq)
    if not best:
        sys.exit(f"{sys.argv[1]}: no coding sequences")
    median = statistics.median(len(s) for _, s in best.values())
    kept, seen = [], set()
    for species in sorted(best):
        gid, seq = best[species]
        if abs(len(seq) - median) > median / 3 or seq in seen:
            continue
        seen.add(seq)
        kept.append((species, gid, seq))
    step = max(1, len(kept) / MAX)
    for i in range(min(MAX, len(kept))):
        species, gid, seq = kept[int(i * step)]
        print(f">{species}|{gid}\n{seq}")


if __name__ == "__main__":
    main()
