#!/usr/bin/env python3
"""Tables of reads across the side pieces of the flagged mitochondrial graphs (graphs.sh's runs).

usage: graphs.py GRAPHS_DIR RESULTS

GRAPHS_DIR holds one directory per species (sidepaths.tsv, sidespans.tsv, log.txt, time.tsv).
Writes to RESULTS:
  graphs.tsv         per species: shared pieces, their walks by call, reads, time and memory
  graphs_pieces.tsv  per piece with a walk, or shared: its k-mer verdict (sidepaths.tsv), its graph
                     depth over the graph's (oatk's), its walks, the walk the most reads hold and
                     its call, and the largest share of the organelle's molecules the reads put on
                     one of its walks (not their sum: walks whose flanks read alike over the
                     anchored kilobase hold the same reads)
"""
import csv
import os
import sys
from collections import Counter

CALLS = ["organelle", "minor_organelle", "nuclear_depth", "low", "absent", "unclear", "too_few", "too_long", "no_anchors"]
HELD = {"organelle", "minor_organelle", "nuclear_depth", "low"}


def table(path):
    with open(path) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def number(x):
    try:
        return float(x)
    except ValueError:
        return None


def main(top, out):
    os.makedirs(out, exist_ok=True)
    per, pieces = [], []
    for sp in sorted(os.listdir(top)):
        d = os.path.join(top, sp)
        if not os.path.exists(os.path.join(d, "sidespans.tsv")):
            continue
        side = {r["piece"]: r for r in table(os.path.join(d, "sidepaths.tsv"))}
        walks = table(os.path.join(d, "sidespans.tsv"))
        t = dict(l.rstrip("\n").split("\t") for l in open(os.path.join(d, "time.tsv")))
        reads = gb = "-"
        for l in open(os.path.join(d, "log.txt")):
            if "side paths (" in l and "reads across" in l:
                a = l.split("side paths (")[1].split(")")[0]
                reads, gb = a.split(" reads, ")[0], a.split(", ")[1].split(" ")[0]
        shared = [p for p, r in side.items() if r["verdict"] == "shared"]
        calls = Counter(w["call"] for w in walks)
        by = {}
        for w in walks:
            by.setdefault(w["piece"], []).append(w)
        held = sum(1 for p in shared if any(w["call"] in HELD for w in by.get(p, [])))
        per.append({
            "species": sp,
            "pieces": len(side),
            "shared": len(shared),
            "with_walks": sum(1 for p in shared if p in by),
            "held": held,
            "walks": len(walks),
            **{c: calls.get(c, 0) for c in CALLS},
            "organelle_depth": walks[0]["organelle_depth"] if walks else "-",
            "reads": reads,
            "gb": gb,
            "wall_s": t.get("wall_s", "-"),
            "maxrss_gb": f"{int(t['maxrss_kb']) / 1e6:.1f}" if "maxrss_kb" in t else "-",
        })
        for p in sorted(set(shared) | set(by), key=lambda x: int(x[1:])):
            r, ws = side[p], by.get(p, [])
            best = max(ws, key=lambda w: (int(w["with"]), w["walk"]), default=None)
            shares = [number(w["share"]) for w in ws if number(w["share"]) is not None and w["call"] in HELD]
            pieces.append({
                "species": sp,
                "piece": p,
                "segments": r["segments"],
                "bp": r["bp"],
                "verdict": r["verdict"],
                "graph_ratio": r["ratio"],
                "walks": len(ws),
                "anchored": sum(1 for w in ws if w["call"] != "no_anchors"),
                "held": sum(1 for w in ws if w["call"] in HELD),
                "best_walk": best["walk"] if best else "-",
                "middle": best["middle"] if best else "-",
                "with": best["with"] if best else "-",
                "placed": best["placed"] if best else "-",
                "other": best["other"] if best else "-",
                "call": best["call"] if best else "no_walk",
                "share": f"{max(shares):.4f}" if shares else "-",
            })
    for name, rows in (("graphs.tsv", per), ("graphs_pieces.tsv", pieces)):
        with open(os.path.join(out, name), "w") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    tot = Counter()
    for r in per:
        for c in ["shared", "with_walks", "held", "walks"] + CALLS:
            tot[c] += r[c]
    print(f"{len(per)} graphs: {tot['shared']} shared pieces, {tot['with_walks']} with walks, {tot['held']} held by reads; "
          f"{tot['walks']} walks: " + ", ".join(f"{tot[c]} {c}" for c in CALLS if tot[c]))
    for v in sorted({p["verdict"] for p in pieces}):
        calls = Counter(p["call"] for p in pieces if p["verdict"] == v)
        print(f"{v} pieces ({sum(calls.values())}) by their best walk's call: " + ", ".join(f"{n} {c}" for c, n in calls.most_common()))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
