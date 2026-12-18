#!/usr/bin/env python3
"""What relatives add to a scan's directions: each run (`mmom relative BASE REL...`) against the
scan without them.

    ladder.py BASE RUN... > ladder.tsv

Per run: its relatives; from relatives.tsv (one relative only) the nuclear sites settled (filled or
empty), the calls each way, the anchors' divergence and the split on the events' clock; then, from
the two events.tsv, the events a relative voted on, those the other lines had left unresolved and
now directed, those they had directed where the relatives name the same donor (agree) or another
(disagree), the grades raised (weak to moderate or strong, moderate to strong), the events turned
conflicting, and the grade totals before and after. RUN.time (`/usr/bin/time -f '%e %M'`) gives
the seconds and peak memory when it is there.
"""
import os
import re
import sys
from collections import Counter

DIRECTED = ["weak", "moderate", "strong"]
RANK = {g: i for i, g in enumerate(DIRECTED)}


def table(path):
    with open(path) as f:
        lines = [l.rstrip("\n").split("\t") for l in f if not l.startswith("#")]
    return [dict(zip(lines[0], l)) for l in lines[1:]]


def host_donor(evidence, line, host):
    """Per vote of the line (`LINE NAME: ... [SIDE]`, SIDE the donor side's compartments), whether
    it makes the host the donor."""
    if evidence == "-":
        return []
    sides = [re.search(r"\[([^\]]+)\]$", v).group(1) for v in evidence.split("; ") if v.startswith(line + " ")]
    return [host in s.split(",") for s in sides]


def one(base, run, line):
    rels = table(f"{run}/relatives.tsv")
    b = {e["event"]: e for e in table(f"{base}/events.tsv")}
    w = table(f"{run}/events.tsv")
    row = Counter()
    for e in w:
        old = b[e["event"]]
        row["before_" + old["grade"]] += 1
        row["after_" + e["grade"]] += 1
        votes = host_donor(e["evidence"], line, e["host_comp"])
        if not votes:
            continue
        row["voted"] += 1
        if old["grade"] == "unresolved":
            row["unresolved_directed" if e["grade"] in DIRECTED else "unresolved_still"] += 1
        elif old["grade"] in DIRECTED:
            was = old["host_comp"] in old["donor"].split(",")
            row["agree" if all(v == was for v in votes) else "disagree"] += 1
            if e["grade"] == "conflicting":
                row["now_conflicting"] += 1
            elif e["grade"] in DIRECTED and RANK[e["grade"]] > RANK[old["grade"]]:
                row["raised"] += 1
    out = {"run": os.path.basename(run.rstrip("/")), "relatives": ",".join(r["relative"] for r in rels)}
    if len(rels) == 1:
        r = rels[0]
        out.update({k: r[k] for k in ["nuclear_events", "filled", "empty", "to_host", "to_other", "older",
                                      "flank_divergence", "split_divergence", "split_low", "split_high"]})
    out.update({k: row[k] for k in ["voted", "unresolved_directed", "unresolved_still", "agree", "disagree", "raised",
                                    "now_conflicting"]})
    for g in ["unresolved", "conflicting"] + DIRECTED:
        out[g] = f"{row['before_' + g]}>{row['after_' + g]}"
    t = run.rstrip("/") + ".time"
    if os.path.exists(t):
        s, kb = open(t).read().split()[-2:]
        out["wall_s"], out["peak_gb"] = f"{float(s):.0f}", f"{int(kb) / 1e6:.1f}"
    return out


def main():
    line = "relative"
    args = sys.argv[1:]
    if args and args[0].startswith("--line="):
        line = args.pop(0).split("=", 1)[1]
    base, runs = args[0], args[1:]
    cols = ["run", "relatives", "nuclear_events", "filled", "empty", "to_host", "to_other", "older", "flank_divergence",
            "split_divergence", "split_low", "split_high", "voted", "unresolved_directed", "unresolved_still", "agree",
            "disagree", "raised", "now_conflicting", "unresolved", "conflicting"] + DIRECTED + ["wall_s", "peak_gb"]
    print("\t".join(cols))
    for r in runs:
        if not os.path.exists(f"{r}/events.tsv"):
            continue
        o = one(base, r, line)
        print("\t".join(str(o.get(c, "-")) for c in cols))


if __name__ == "__main__":
    main()
