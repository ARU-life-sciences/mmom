#!/usr/bin/env python3
"""The copies mmom measures in each genome of ploidy.tsv, from ploidy.sh's outputs.

usage: ploidy.py MANIFEST OUTDIR RESULTS

Writes RESULTS/ploidy.tsv: per genome GoaT's 2n and ploidy (direct or estimated), then from
OUTDIR/NAME/reads.tsv where the depth came from, the depth over all copies and of one, the copies
mmom measured and where from, the fit's weight on each number of copies, and from junctions.tsv
the nuclear junctions tested (sequence ends left out), the shares called unclear,
false_duplication and excess_copies, and the events by haplotypes.
"""
import collections
import csv
import os
import sys

manifest, out, res = sys.argv[1:4]


def rows(path):
    with open(path) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


T = []
for m in rows(manifest):
    o = os.path.join(out, m["name"])
    r = rows(os.path.join(o, "reads.tsv"))[0]
    nuc = [x for x in rows(os.path.join(o, "junctions.tsv")) if x["comp"] == "nuclear" and x["call"] != "no_join"]
    c = collections.Counter(x["call"] for x in nuc)
    share = lambda k: f"{100 * c[k] / max(len(nuc), 1):.1f}"
    T.append({"name": m["name"], "species": m["species"], "goat_2n": m["goat_2n"], "goat_ploidy": m["goat_ploidy"],
              "depth_from": r["depth_from"], "depth_all": r["depth_all"], "depth_one": r["depth_one"],
              "ploidy": r["ploidy"], "ploidy_from": r["ploidy_from"], "copies": r["copies"],
              "nuclear_junctions": len(nuc), "unclear_pct": share("unclear"), "false_duplication_pct": share("false_duplication"),
              "excess_copies_pct": share("excess_copies"),
              "haplotypes": r["haplotypes"]})
os.makedirs(res, exist_ok=True)
with open(os.path.join(res, "ploidy.tsv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=list(T[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(T)
