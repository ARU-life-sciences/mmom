"""Tabulate the onsm pilot: engine times and what each engine finds (bench/pilot/run.sh outputs).

usage: compare.py OUT_ROOT > pilot_summary.tsv

For each genome dir under OUT_ROOT (one per species), and for each comparison (organelles vs
nucleus; plastid vs mito), reads mmat search (BLAST -outfmt 6) and mmat align (FastGA PAF)
alignments with identity >= 80% and length >= 100, and reports per donor compartment:
alignments, recipient bp covered (union), donor bp covered (union), recipient bp covered by
identity class, and the recipient bp found by search only, align only and both.
Times (wall s, CPU s, peak GB) come from times.tsv; single-threaded jobs.
"""
import gzip
import os
import sys
from collections import defaultdict

root = sys.argv[1]


def union(ivs):
    tot, cur = 0, None
    for a, b in sorted(ivs):
        if cur and a <= cur[1]:
            cur[1] = max(cur[1], b)
        else:
            if cur:
                tot += cur[1] - cur[0]
            cur = [a, b]
    if cur:
        tot += cur[1] - cur[0]
    return tot


def union_by_seq(rows):
    d = defaultdict(list)
    for c, a, b in rows:
        d[c].append((a, b))
    return d


def total(d):
    return sum(union(v) for v in d.values())


def intersect_bp(d1, d2):
    tot = 0
    for c in set(d1) & set(d2):
        a = sorted(merge(d1[c]))
        b = sorted(merge(d2[c]))
        i = j = 0
        while i < len(a) and j < len(b):
            lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
            if lo < hi:
                tot += hi - lo
            if a[i][1] < b[j][1]:
                i += 1
            else:
                j += 1
    return tot


def merge(ivs):
    out = []
    for a, b in sorted(ivs):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def read_blast(path):
    rows = []
    if not os.path.exists(path):
        return None
    for line in gzip.open(path, "rt"):
        f = line.split("\t")
        pid, ln = float(f[2]), int(f[3])
        qs, qe, ss, se = int(f[6]), int(f[7]), int(f[8]), int(f[9])
        rows.append((f[0], qs - 1, qe, f[1], min(ss, se) - 1, max(ss, se), pid, ln))
    return rows


def read_paf(path):
    rows = []
    if not os.path.exists(path):
        return None
    for line in gzip.open(path, "rt"):
        f = line.split("\t")
        if len(f) < 11:
            continue
        m, blk = int(f[9]), int(f[10])
        pid = 100.0 * m / blk if blk else 0
        rows.append((f[0], int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8]), pid, blk))
    return rows


def comp_of(seq, comps):
    return comps.get(seq, "?")


print("genome\tcomparison\tdonor\tengine\talignments\trecipient_bp\tdonor_bp\trecip_bp_id99\t"
      "recip_bp_id95_99\trecip_bp_id80_95\trecip_bp_this_only\trecip_bp_both")
times_rows = []
for g in sorted(os.listdir(root)):
    d = os.path.join(root, g)
    if not os.path.isdir(d):
        continue
    comps = {}
    cfile = os.path.join(d, "compartments.tsv")
    if os.path.exists(cfile):
        for line in open(cfile):
            f = line.rstrip("\n").split("\t")
            if f[0] in ("mito", "plastid"):
                comps[f[1]] = f[0]
    tfile = os.path.join(d, "times.tsv")
    if os.path.exists(tfile):
        for line in list(open(tfile))[1:]:
            f = line.rstrip("\n").split("\t")
            if len(f) == 5 and not f[0].startswith("Command"):
                times_rows.append((g, f[0], float(f[1]), float(f[2]) + float(f[3]), int(f[4]) / 1e6))
    for comp, sfile, afile in (("org_vs_nuc", "s_org_nuc.tsv.gz", "a_org_nuc.paf.gz"),
                               ("pltd_vs_mito", "s_pltd_mito.tsv.gz", "a_pltd_mito.paf.gz")):
        eng = {"search": read_blast(os.path.join(d, sfile)), "align": read_paf(os.path.join(d, afile))}
        if eng["search"] is None:
            continue
        donors = sorted({comp_of(r[0], comps) for e in eng.values() if e for r in e}) or ["?"]
        for donor in donors:
            rec = {}
            for name, rows in eng.items():
                rows = [r for r in (rows or []) if r[6] >= 80 and r[7] >= 100 and comp_of(r[0], comps) == donor]
                rec[name] = (rows, union_by_seq([(r[3], r[4], r[5]) for r in rows]))
            for name, (rows, rd) in rec.items():
                other = rec["align" if name == "search" else "search"][1]
                both = intersect_bp(rd, other)
                dd = union_by_seq([(r[0], r[1], r[2]) for r in rows])
                bins = []
                for lo, hi in ((99, 101), (95, 99), (80, 95)):
                    bins.append(total(union_by_seq([(r[3], r[4], r[5]) for r in rows if lo <= r[6] < hi])))
                t = total(rd)
                print(f"{g}\t{comp}\t{donor}\t{name}\t{len(rows)}\t{t}\t{total(dd)}\t{bins[0]}\t{bins[1]}\t"
                      f"{bins[2]}\t{t - both}\t{both}")

with open(os.path.join(root, "times_all.tsv"), "w") as fh:
    fh.write("genome\tstep\twall_s\tcpu_s\tpeak_gb\n")
    for g, s, w, c, m in times_rows:
        fh.write(f"{g}\t{s}\t{w:.1f}\t{c:.1f}\t{m:.2f}\n")
