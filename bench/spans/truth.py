#!/usr/bin/env python3
"""Scores reads across whole stretches against planted truth (truth.sh's runs).

usage: truth.py RESULTS RUN [RUN...]

Each RUN is truth.sh's directory for one genome (sim/truth.tsv, scan/events.tsv, scan/spans.tsv,
scan/junctions.tsv). Each planted transfer is matched to the event that finds it, as
bench/simulate/score.py does (an event between its two compartments, hosted by one, covering at
least half of the copy, the most covering), and the event's stretch holding the copy (in the
recipient's compartment and sequence, overlapping it) is read from spans.tsv:

- a copy in no read should be `absent`; on M of P haplotypes `some_haplotypes` M/P; on all P
  `all_haplotypes` P/P; in an organelle (every copy) `all_copies`;
- the event's k-mer support (junctions.tsv) beside it: `unsupported`, `some_haplotypes`,
  `all_haplotypes` or `all_copies` alike (the k-mers' haplotype counts per junction).

Writes RESULTS/truth_transfers.tsv (one row per transfer) and RESULTS/truth.tsv (per genome and
truth class: transfers, found, and the span calls and k-mer supports right, and how the rest went).
"""

import csv
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(sys.maxsize)


def table(path):
    with open(path) as f:
        rows = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def spans_of(ev):
    """(comp, seq, start, end) of the event's host stretch and each piece."""
    out = [(ev["host_comp"], ev["host_seq"], int(ev["host_start"]), int(ev["host_end"]))]
    for p in ev["pieces"].split(";"):
        f = p.split(":")
        a, z = f[2].split("-")
        out.append((f[0], f[1], int(a), int(z)))
    return out


def found(t, events):
    s, e = int(t["start"]), int(t["end"])
    best = None
    for ev in events:
        sp = spans_of(ev)
        if ev["host_comp"] not in (t["donor"], t["recipient"]):
            continue
        if not any(x[0] == t["donor"] for x in sp) or not any(x[0] == t["recipient"] for x in sp):
            continue
        cov = sum(max(0, min(x[3], e) - max(x[2], s)) for x in sp if x[0] == t["recipient"] and x[1] == t["seq"])
        if best is None or cov > best[0]:
            best = (cov, ev)
    if best is None or 2 * best[0] < e - s:
        return None
    return best[1]


def truth_class(t, ploidy):
    r = t["reads"]
    if r == "none":
        return "none"
    if r == "all":
        return "organelle"
    m, p = r.split("/")
    return "all_haplotypes" if m == p else "some_haplotypes"


def expected(cls, reads):
    return {
        "none": ("absent", "-"),
        "organelle": ("all_copies", "-"),
        "all_haplotypes": ("all_haplotypes", reads),
        "some_haplotypes": ("some_haplotypes", reads),
    }[cls]


def same_haplotypes(s, want):
    """Whether a stretch's haplotypes (M/P, or M/(P x copies) where its copies are read together,
    spans.tsv's `copies` H/C) say the truth's M/P: with one copy holding the stretch as assembled,
    the haplotypes holding it are those of that copy; with more, which copy's are which cannot be
    told, and only the call counts."""
    got = s["haplotypes"]
    held, copies = (int(x) for x in s.get("copies", "1/1").split("/"))
    if copies == 1 or got == "-" or want == "-":
        return got == want
    if held != 1:
        return True
    m, d = (int(x) for x in got.split("/"))
    return f"{m}/{d // copies}" == want


def kmer_expected(cls):
    return {"none": "unsupported", "organelle": "all_copies", "all_haplotypes": "all_haplotypes", "some_haplotypes": "some_haplotypes"}[cls]


def main():
    results, runs = sys.argv[1], sys.argv[2:]
    os.makedirs(results, exist_ok=True)
    rows = []
    for run in runs:
        genome = os.path.basename(os.path.normpath(run))
        truth = table(os.path.join(run, "sim", "truth.tsv"))
        events = table(os.path.join(run, "scan", "events.tsv"))
        spans = table(os.path.join(run, "scan", "spans.tsv"))
        junctions = table(os.path.join(run, "scan", "junctions.tsv"))
        reads = table(os.path.join(run, "scan", "reads.tsv"))[0]
        ploidy = reads["ploidy"]
        by_event = defaultdict(list)
        for s in spans:
            by_event[s["event"]].append(s)
        jby = defaultdict(list)
        for j in junctions:
            jby[j["event"]].append(j)
        for t in truth:
            cls = truth_class(t, ploidy)
            want, want_h = expected(cls, t["reads"])
            row = {"genome": genome, "id": t["id"], "kind": t["kind"], "length": t["length"], "site": t.get("site", "-"),
                   "reads": t["reads"], "class": cls, "event": "-", "span_call": "missed", "span_haplotypes": "-",
                   "with": "-", "without": "-", "other": "-", "anchors": "-", "anchoring": "-", "copies": "-", "span_right": "0",
                   "kmer_support": "missed", "kmer_haplotypes": "-", "kmer_right": "0"}
            ev = found(t, events)
            if ev is not None:
                row["event"] = ev["event"]
                s0, e0 = int(t["start"]), int(t["end"])
                mine = [s for s in by_event[ev["event"]] if s["comp"] == t["recipient"] and s["seq"] == t["seq"]
                        and min(int(s["end"]), e0) > max(int(s["start"]), s0)]
                if mine:
                    s = max(mine, key=lambda s: min(int(s["end"]), e0) - max(int(s["start"]), s0))
                    row.update({"span_call": s["call"], "span_haplotypes": s["haplotypes"], "with": s["with"], "without": s["without"],
                                "other": s["other"], "anchors": f"{s['anchors_left']}/{s['anchors_right']}",
                                "anchoring": s.get("anchoring", "near"), "copies": s.get("copies", "1/1")})
                    row["span_right"] = str(int(s["call"] == want and same_haplotypes(s, want_h)))
                else:
                    row["span_call"] = "untested"
                js = jby[ev["event"]]
                if js:
                    row["kmer_support"] = js[0]["support"]
                    hs = sorted({j["haplotypes"] for j in js if j["comp"] == t["recipient"] and j["haplotypes"] != "-"})
                    row["kmer_haplotypes"] = ",".join(hs) if hs else "-"
                    right = js[0]["support"] == kmer_expected(cls)
                    if cls in ("all_haplotypes", "some_haplotypes"):
                        right = right and row["kmer_haplotypes"] == t["reads"]
                    row["kmer_right"] = str(int(right))
            rows.append(row)
    cols = list(rows[0].keys())
    with open(os.path.join(results, "truth_transfers.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(r[c] for c in cols) + "\n")
    # per genome and class
    groups = defaultdict(list)
    for r in rows:
        groups[(r["genome"], r["class"])].append(r)
        groups[(r["genome"], "all")].append(r)
    order = ["all_haplotypes", "some_haplotypes", "none", "organelle", "all"]
    with open(os.path.join(results, "truth.tsv"), "w") as f:
        f.write("genome\tclass\ttransfers\tfound\tspan_right\tkmer_right\tspan_calls_wrong\tkmer_supports_wrong\n")
        for genome in sorted({r["genome"] for r in rows}):
            for cls in order:
                g = groups.get((genome, cls), [])
                if not g:
                    continue
                n_found = sum(r["event"] != "-" for r in g)
                wrong_s = Counter(f"{r['span_call']}{'' if r['span_haplotypes'] == '-' else ':' + r['span_haplotypes']}" for r in g if r["span_right"] == "0" and r["event"] != "-")
                wrong_k = Counter(f"{r['kmer_support']}{'' if r['kmer_haplotypes'] == '-' else ':' + r['kmer_haplotypes']}" for r in g if r["kmer_right"] == "0" and r["event"] != "-")
                fmt = lambda c: ",".join(f"{k} {v}" for k, v in sorted(c.items(), key=lambda x: -x[1])) or "-"
                f.write(f"{genome}\t{cls}\t{len(g)}\t{n_found}\t{sum(r['span_right'] == '1' for r in g)}\t{sum(r['kmer_right'] == '1' for r in g)}\t{fmt(wrong_s)}\t{fmt(wrong_k)}\n")


if __name__ == "__main__":
    main()
