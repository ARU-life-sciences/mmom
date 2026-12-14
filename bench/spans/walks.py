#!/usr/bin/env python3
"""Scores walks.sh's run: each side piece's walk against its planted repeat (repeats.tsv), and
the scans with and without --span table by table.

usage: walks.py WALKS_DIR RESULTS

Writes RESULTS/walks_truth.tsv (one row per walk: the repeat, its length, whether its recombinant
forms are in the reads, the planted share of the molecules across it (read_share), the call, the
share the reads give and its deviation) and prints the summary and the scan comparison.
"""
import csv
import os
import sys


def rows(path):
    with open(path) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def main(top, out):
    rep = {}
    for r in rows(os.path.join(top, "sim", "repeats.tsv")):
        for p in r["pieces"].split(","):
            rep[p] = r
    side = {r["piece"]: r["segments"] for r in rows(os.path.join(top, "graph", "sidepaths.tsv"))}
    table, devs, wrong = [], [], []
    for w in rows(os.path.join(top, "graph", "sidespans.tsv")):
        seg = side[w["piece"]]
        r = rep[seg]
        dev = "-"
        if w["share"] != "-":
            d = float(w["share"]) / float(r["read_share"]) - 1
            devs.append(d)
            dev = f"{d:+.3f}"
        ok = (w["call"] == "absent") if r["reads"] == "none" else (dev != "-" and abs(float(dev)) <= 0.15)
        if not ok:
            wrong.append(f"{r['repeat']} {seg}: {w['call']} {w['share']}")
        table.append({"repeat": r["repeat"], "piece": seg, "length": r["length"], "reads": r["reads"], "read_share": r["read_share"],
                      "walk": w["walk"], "middle": w["middle"], "crossing": w["crossing"], "with": w["with"], "other": w["other"],
                      "call": w["call"], "share": w["share"], "deviation": dev})
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "walks_truth.tsv"), "w") as f:
        wr = csv.DictWriter(f, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(table)
    unread = sum(1 for t in table if t["reads"] == "none")
    print(f"{len(table)} walks ({unread} of pieces in no read); {len(devs)} with a share, {min(devs):+.3f} to {max(devs):+.3f} "
          f"from read_share (mean |deviation| {sum(abs(d) for d in devs) / len(devs):.3f}); "
          f"{len(table) - len(wrong)} right (absent if unread, else within 15%)")
    for x in wrong:
        print("  wrong:", x)
    a, b = os.path.join(top, "scan"), os.path.join(top, "scan--span")
    same = [n for n in sorted(os.listdir(a)) if open(os.path.join(a, n), "rb").read() == open(os.path.join(b, n), "rb").read()]
    differ = [n for n in sorted(os.listdir(a)) if n not in same]
    extra = sorted(set(os.listdir(b)) - set(os.listdir(a)))
    print(f"scan with --span against without: {len(same)} tables the same, differ: {', '.join(differ) or 'none'}; only with --span: {', '.join(extra)}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
