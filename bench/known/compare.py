#!/usr/bin/env python3
"""compare.py CAT.bed CAT_vs_chrM.tsv EVENTS.tsv OUTDIR

Compares mmom's nuclear events in T2T-CHM13v2.0 with a published NUMT catalogue (Tian et al.
2023, Genes 14:2092, File S2, sheet T2T-CHR13: 958 merged regions found by blastn of 128,367
human mitochondrial sequences, identity > 63%, e < 1e-4, >= 28 bp).

A catalogue region is found when mmom's nuclear events with the mitochondrion cover at least half
of it (as bench/simulate scores planted copies), touched when they overlap it less. Its identity
is that of its best blastn HSPs (the paper's scoring, -task blastn) against CHM13's own chrM,
doubled; regions with no HSP there are `nohit`. Writes OUTDIR/chm13_regions.tsv (per region),
OUTDIR/chm13_recall.tsv (by length and identity bin) and OUTDIR/chm13_extra.tsv (mmom events
overlapping no catalogue region).
"""
import sys
from collections import defaultdict

cat_bed, blast, events_path, out = sys.argv[1:5]

def table(path):
    rows, head = [], None
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if head is None:
            head = f
        else:
            rows.append(dict(zip(head, f)))
    return rows

regions = []
for line in open(cat_bed):
    seq, s, e, name = line.split()
    regions.append({"name": name, "seq": seq, "start": int(s), "end": int(e)})

hsps = defaultdict(list)
for line in open(blast):
    q, qlen, qs, qe, ss, se, pid, alen, ev, bits = line.split("\t")
    a, b = sorted((int(qs), int(qe)))
    hsps[q].append((float(bits), a - 1, b, float(pid), int(alen)))

def identity(name, length):
    """Best non-overlapping HSPs on the region (by bitscore): identity weighted by alignment
    length, and the share of the region they cover."""
    taken, cols, matches = [], 0, 0.0
    for bits, a, b, pid, alen in sorted(hsps.get(name, []), reverse=True):
        if any(a < y and b > x for x, y in taken):
            continue
        taken.append((a, b))
        cols += alen
        matches += pid * alen / 100
    if not taken:
        return None, 0.0
    cov = sum(b - a for a, b in taken) / length
    return 100 * matches / cols, cov

events = [e for e in table(events_path) if e["host_comp"] == "nuclear" and "mito" in e["other_comps"].split(",")]
by_seq = defaultdict(list)
for e in events:
    by_seq[e["host_seq"]].append(e)

def covered(spans, s, e):
    spans = sorted((max(a, s), min(b, e)) for a, b in spans if a < e and b > s)
    n, at = 0, s
    for a, b in spans:
        a = max(a, at)
        if b > a:
            n += b - a
            at = b
    return n

LEN = [(0, 100), (100, 300), (300, 1000), (1000, 3000), (3000, 10**12)]
IDB = [(0, 70), (70, 80), (80, 90), (90, 95), (95, 100.01)]
def lab(bins, x, unit):
    for i, (a, b) in enumerate(bins):
        if a <= x < b:
            return f">={a}{unit}" if i == len(bins) - 1 else f"{a}-{b}{unit}"

hit_events = set()
rows = []
for r in regions:
    L = r["end"] - r["start"]
    ov = [e for e in by_seq[r["seq"]] if int(e["host_start"]) < r["end"] and int(e["host_end"]) > r["start"]]
    c = covered([(int(e["host_start"]), int(e["host_end"])) for e in ov], r["start"], r["end"])
    for e in ov:
        hit_events.add(e["event"])
    pid, hcov = identity(r["name"], L)
    state = "found" if 2 * c >= L else ("touched" if c > 0 else "missed")
    best = max(ov, key=lambda e: covered([(int(e["host_start"]), int(e["host_end"]))], r["start"], r["end"]), default=None)
    rows.append({"region": r["name"], "seq": r["seq"], "start": r["start"], "end": r["end"], "length": L,
                 "chrM_identity": f"{pid:.2f}" if pid is not None else "nohit",
                 "chrM_cover": f"{hcov:.2f}", "mmom_cover": f"{c / L:.3f}", "state": state,
                 "event": ",".join(e["event"] for e in ov) or "-",
                 "class": best["class"] if best else "-", "grade": best["grade"] if best else "-",
                 "len_bin": lab(LEN, L, " bp"),
                 "id_bin": lab(IDB, pid, "%") if pid is not None else "nohit"})

cols = list(rows[0].keys())
with open(f"{out}/chm13_regions.tsv", "w") as w:
    w.write("\t".join(cols) + "\n")
    for r in rows:
        w.write("\t".join(str(r[c]) for c in cols) + "\n")

groups = defaultdict(list)
for r in rows:
    groups[("all", "all")].append(r)
    groups[("length", r["len_bin"])].append(r)
    groups[("identity", r["id_bin"])].append(r)
    if r["id_bin"] != "nohit":
        groups[("length, chrM hit", r["len_bin"])].append(r)
order = {"all": 0, "length": 1, "identity": 2, "length, chrM hit": 3}
rank = {lab(LEN, a, " bp"): i for i, (a, _) in enumerate(LEN)}
rank.update({lab(IDB, a, "%"): i for i, (a, _) in enumerate(IDB)})
rank["nohit"] = 99
with open(f"{out}/chm13_recall.tsv", "w") as w:
    head = ["by", "group", "regions", "bp", "found", "touched", "missed", "found_share", "found_or_touched_share"]
    w.write("\t".join(head) + "\n")
    print("\t".join(head))
    for (by, g), rs in sorted(groups.items(), key=lambda x: (order[x[0][0]], rank.get(x[0][1], 0))):
        n = len(rs)
        f = sum(r["state"] == "found" for r in rs)
        t = sum(r["state"] == "touched" for r in rs)
        line = [by, g, n, sum(r["length"] for r in rs), f, t, n - f - t, f"{f / n:.3f}", f"{(f + t) / n:.3f}"]
        w.write("\t".join(map(str, line)) + "\n")
        print("\t".join(map(str, line)))

extra = [e for e in events if e["event"] not in hit_events]
with open(f"{out}/chm13_extra.tsv", "w") as w:
    cols = ["event", "host_seq", "host_start", "host_end", "span", "host_bp", "identity", "n_pieces", "pieces", "other_genes", "host_genes", "class", "grade"]
    w.write("\t".join(cols) + "\n")
    for e in extra:
        w.write("\t".join(e[c] for c in cols) + "\n")
cls = defaultdict(int)
for e in events:
    cls[e["class"]] += 1
print(f"mmom nuclear-mito events: {len(events)}; overlapping a catalogue region: {len(hit_events)}; not: {len(extra)}"
      f" ({sum(int(e['span']) for e in extra)} bp); classes: {dict(cls)}")
