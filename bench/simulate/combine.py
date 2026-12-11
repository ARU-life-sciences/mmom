#!/usr/bin/env python3
"""Pool several runs' score.tsv (as score.py writes them) by genome, and summarise.

    combine.py OUT.tsv NAME=RUN_DIR[,RUN_DIR...] ... [--gates]

Each NAME is a genome; its runs (seeds) are pooled. OUT.tsv has one row per genome and group
(all, kind, length bin, identity bin): planted, found, the outcomes, and right_of_found, as
score.py's summary.tsv. With --gates, applies score.py's gates to each genome's pooled rows and
exits 1 when one fails.
"""
import os
import sys
from collections import defaultdict

sys.dont_write_bytecode = True  # no __pycache__ in the repo
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score import GATES, IDENTITY_BINS, LENGTH_BINS, bin_of, label, table  # noqa: E402

OUTCOMES = ["right", "route", "unresolved", "conflicting", "homology", "wrong", "missed"]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    gates = "--gates" in sys.argv
    out, specs = args[0], args[1:]
    order = {"all": 0, "kind": 1, "length": 2, "identity": 3}
    rank = {label(LENGTH_BINS, i, " bp"): i for i in range(len(LENGTH_BINS))}
    rank.update({label(IDENTITY_BINS, i, "%"): i for i in range(len(IDENTITY_BINS))})
    failed = 0
    with open(out, "w") as w:
        head = ["genome", "runs", "by", "group", "planted", "found"] + OUTCOMES + ["right_of_found"]
        w.write("\t".join(head) + "\n")
        for spec in specs:
            name, dirs = spec.split("=", 1)
            dirs = dirs.split(",")
            rows = [r for d in dirs for r in table(f"{d}/score.tsv")]
            groups = defaultdict(list)
            for r in rows:
                groups[("all", "all")].append(r)
                groups[("kind", r["kind"])].append(r)
                groups[("length", label(LENGTH_BINS, bin_of(int(r["length"]), LENGTH_BINS), " bp"))].append(r)
                groups[("identity", label(IDENTITY_BINS, bin_of(float(r["identity"]), IDENTITY_BINS), "%"))].append(r)
            for (by, g), rs in sorted(groups.items(), key=lambda x: (order[x[0][0]], rank.get(x[0][1], 0), x[0][1])):
                n = len(rs)
                found = sum(r["outcome"] != "missed" for r in rs)
                counts = [sum(r["outcome"] == o for r in rs) for o in OUTCOMES]
                line = [name, len(dirs), by, g, n, found] + counts + [f"{counts[0] / found:.2f}" if found else "-"]
                w.write("\t".join(map(str, line)) + "\n")
            for what, kinds, min_len, min_id, measure, floor in GATES:
                rs = [r for r in rows if (kinds is None or r["kind"] in kinds)
                      and int(r["length"]) >= min_len and float(r["identity"]) >= min_id]
                x = sum(r["outcome"] != "missed" for r in rs) if measure == "found" else sum(r["outcome"] == measure for r in rs)
                ok = bool(rs) and x / len(rs) >= floor
                failed += not ok
                print(f"{name}: gate {'pass' if ok else 'FAIL'}: {what}: {x}/{len(rs)} (floor {floor:.2f})")
    if gates and failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
