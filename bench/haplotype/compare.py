#!/usr/bin/env python3
"""What the haplotype line adds, per genome: run.sh's tables without (plain) and with it.

    compare.py OUT [NAME ...] > haplotype.tsv

Per genome: the nuclear events; their sites on the other haplotype (filled, empty, other);
the haplotype line's votes, and empty sites it leaves out (a nuclear repeat family's copies);
events it directs that the other lines left unresolved, and their classes; where the other
lines had directed the event, whether they name the nucleus as recipient as it does (agree) or
not (the event turns conflicting); events it raises a grade (weak to moderate, moderate to
strong); and the seconds the haplotype took.
"""
import os
import sys
from collections import Counter

DIRECTED = {"weak", "moderate", "strong"}


def table(path):
    with open(path) as f:
        lines = [l.rstrip("\n").split("\t") for l in f if not l.startswith("#")]
    return [dict(zip(lines[0], l)) for l in lines[1:]]


def votes(evidence):
    return [] if evidence == "-" else evidence.split("; ")


def one(out, name):
    d = os.path.join(out, name)
    plain = table(f"{d}/plain/events.tsv")
    with_ = table(f"{d}/with/events.tsv")
    assert [e["event"] for e in plain] == [e["event"] for e in with_], name
    rel = {r["event"]: r for r in table(f"{d}/with/relative.tsv") if r["relative"] in hap_names(d)}
    times = {r["step"]: float(r["wall_s"]) for r in table(f"{d}/times.tsv")} if os.path.exists(f"{d}/times.tsv") else {}
    row = Counter()
    classes = Counter()
    for p, w in zip(plain, with_):
        if p["host_comp"] != "nuclear":
            continue
        row["nuclear_events"] += 1
        state = rel[p["event"]]["host_state"]
        row["filled" if state == "filled" else "empty" if state == "empty" else "other_state"] += 1
        voted = any(v.startswith("haplotype ") for v in votes(w["evidence"]))
        if state == "empty" and not voted:
            row["empty_left_out"] += 1
        if not voted:
            continue
        row["votes"] += 1
        if p["grade"] == "unresolved":
            row["unresolved_directed"] += 1
            classes[w["class"]] += 1
        elif p["grade"] in DIRECTED:
            if p["recipient"] == "nuclear":
                row["agree"] += 1
                if (p["grade"], w["grade"]) in {("weak", "moderate"), ("moderate", "strong")}:
                    row["raised"] += 1
            else:
                row["disagree"] += 1
        elif p["grade"] == "conflicting":
            row["was_conflicting"] += 1
    row["plain_unresolved"] = sum(1 for e in plain if e["host_comp"] == "nuclear" and e["grade"] == "unresolved")
    row["with_unresolved"] = sum(1 for e in with_ if e["host_comp"] == "nuclear" and e["grade"] == "unresolved")
    cls = ",".join(f"{k}:{n}" for k, n in classes.most_common()) or "-"
    return row, cls, times.get("haplotype")


def hap_names(d):
    return {r["relative"] for r in table(f"{d}/with/relatives.tsv") if r["kind"] == "haplotype"}


def main():
    out = sys.argv[1]
    names = sys.argv[2:] or sorted(n for n in os.listdir(out) if os.path.isdir(os.path.join(out, n, "with")))
    cols = ["nuclear_events", "filled", "empty", "other_state", "votes", "empty_left_out", "unresolved_directed",
            "agree", "disagree", "raised", "was_conflicting", "plain_unresolved", "with_unresolved"]
    print("\t".join(["genome"] + cols + ["directed_classes", "haplotype_s"]))
    total = Counter()
    for n in names:
        row, cls, secs = one(out, n)
        total.update(row)
        print("\t".join([n] + [str(row[c]) for c in cols] + [cls, "-" if secs is None else f"{secs:.0f}"]))
    print("\t".join(["all"] + [str(total[c]) for c in cols] + ["-", "-"]))


if __name__ == "__main__":
    main()
