#!/usr/bin/env python3
"""Planted transfers scored without and with the other haplotype (planted.sh's runs).

    planted.py OUT [NAME ...] > planted.tsv

Seeds pool by genome (NAME up to `_s`). Transfers are grouped by where the other haplotype
stands: `one` (into the nucleus, on the assembly's haplotype only), `none` (in no read, so on
neither haplotype's molecules, though in the assembly), `both` (into the nucleus, on both) and
`organelle` (into an organelle). Per genome and group: the transfers, each outcome without
(`plain_`) and with (`with_`) the haplotype, as bench/simulate/score.py gives them, and the moves
between them (`unresolved>right`, ...), the outcome's own count when unchanged left out.
"""
import os
import sys
from collections import Counter, defaultdict

OUTCOMES = ["right", "route", "unresolved", "conflicting", "homology", "wrong", "missed"]


def table(path):
    with open(path) as f:
        lines = [l.rstrip("\n").split("\t") for l in f if not l.startswith("#")]
    return [dict(zip(lines[0], l)) for l in lines[1:]]


def group(t):
    if t["recipient"] != "nuclear":
        return "organelle"
    if t["reads"] == "none":
        return "none"
    return "both" if t["reads"] in ("all", "2/2") else "one"


def main():
    out = sys.argv[1]
    names = sys.argv[2:] or sorted(n for n in os.listdir(out) if os.path.exists(os.path.join(out, n, "with_score", "score.tsv")))
    rows = defaultdict(lambda: defaultdict(Counter))
    for n in names:
        d = os.path.join(out, n)
        genome = n.rsplit("_s", 1)[0]
        truth = {t["id"]: t for t in table(f"{d}/truth.tsv")}
        plain = {s["id"]: s["outcome"] for s in table(f"{d}/plain_score/score.tsv")}
        with_ = {s["id"]: s["outcome"] for s in table(f"{d}/with_score/score.tsv")}
        for i, t in truth.items():
            for g in (group(t), "all"):
                c = rows[genome][g]
                c["planted"] += 1
                c["plain_" + plain[i]] += 1
                c["with_" + with_[i]] += 1
                if plain[i] != with_[i]:
                    c["moves"] += 1
                    c[f"{plain[i]}>{with_[i]}"] += 1
    moves = sorted({k for g in rows.values() for c in g.values() for k in c if ">" in k})
    cols = ["planted"] + ["plain_" + o for o in OUTCOMES] + ["with_" + o for o in OUTCOMES] + ["moves"] + moves
    print("\t".join(["genome", "group"] + cols))
    for genome in sorted(rows):
        for g in ["one", "none", "both", "organelle", "all"]:
            if g in rows[genome]:
                print("\t".join([genome, g] + [str(rows[genome][g][k]) for k in cols]))


if __name__ == "__main__":
    main()
