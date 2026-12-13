#!/usr/bin/env python3
"""Which events and graph side pieces whole reads could span: step 1 of the spanning-read tier.

usage: spannable.py READLEN SCAN_DIR RESULTS [ANCHOR]

A read spans a site of S bases if it starts before it and ends after it. With reads of lengths
l_i and a depth d at the site, the reads expected to span it are d * F(S), where

    F(S) = sum_i max(0, l_i - S + 1) / sum_i l_i

(the share of read bases that start a stretch of S within the read). An insert of L bases is
spanned with ANCHOR bases (default 1000) of flank on each side, S = L + 2 * ANCHOR; a graph side
piece's switch across a shared repeat of R bases needs S = R + 2 * ANCHOR.

READLEN is a directory of readlen.sh's NAME.tsv (500-bp bins of the HiFi reads), or the
readlen_bins.tsv this writes (all of them in one table); SCAN_DIR has one `mmom scan --kmers`
output per genome (bench/reads/ploidy.sh). Writes to RESULTS:

- readlen_bins.tsv: every genome's read-length bins;
- readlen.tsv: per genome its reads, bases, mean and N50 length, and F at 5, 10 and 20 kb;
- spannable.tsv: per genome the nuclear depth over all copies and of one, then for the tested
  stretches (an event's two ends in the compartment it sits in, from junctions.tsv) in the nucleus
  and in an organelle: how many, their median and 90th-percentile length, and how many would get
  at least 5 spanning reads (per haplotype in the nucleus, over all copies in an organelle), 1 to
  5, or under 1 (too long for the reads);
- spannable_calls.tsv: the nuclear ends by their k-mer call, summed over genomes, and how many lie
  in stretches with at least 5 spanning reads per haplotype;
- sidepieces.tsv: per graph side piece with no k-mer of its own (bench/chains/results/pieces.tsv),
  its longest switch repeat, the organelle depth, the reads expected across that switch, and the
  least share of molecules with the side arrangement that 5 reads would show.
"""
import collections
import csv
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def rows(path):
    with open(path) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#mm")), delimiter="\t"))


def hist(path):
    return [(int(r["bin_start"]), int(r["reads"]), int(r["bases"])) for r in rows(path)]


def spanned(h, s):
    """F(s) from a 500-bp histogram: reads within a bin taken at the bin's mean length."""
    tot = sum(b for _, _, b in h)
    got = 0.0
    for _, n, b in h:
        got += n * max(0.0, b / n - s + 1)
    return got / tot if tot else 0.0


def n50(h):
    tot = sum(b for _, _, b in h)
    acc = 0
    for start, n, b in sorted(h, reverse=True):
        acc += b
        if acc >= tot / 2:
            return start
    return 0


def pct(v, q):
    v = sorted(v)
    return v[min(len(v) - 1, int(q * len(v)))] if v else 0


def write(path, T):
    with open(path, "w") as f:
        w = csv.DictWriter(f, fieldnames=list(T[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(T)


def main():
    rl, scans, res = sys.argv[1:4]
    anchor = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    os.makedirs(res, exist_ok=True)
    if os.path.isdir(rl):
        H = {f[:-4]: hist(os.path.join(rl, f)) for f in sorted(os.listdir(rl)) if f.endswith(".tsv")}
    else:
        H = collections.defaultdict(list)
        for r in rows(rl):
            H[r["genome"]].append((int(r["bin_start"]), int(r["reads"]), int(r["bases"])))
    write(os.path.join(res, "readlen_bins.tsv"),
          [{"genome": g, "bin_start": a, "reads": n, "bases": b} for g in sorted(H) for a, n, b in H[g]])

    R = []
    for name, h in H.items():
        reads, bases = sum(n for _, n, _ in h), sum(b for _, _, b in h)
        R.append({"genome": name, "reads": reads, "bases": bases, "mean": round(bases / reads), "n50_bin": n50(h),
                  "F_5kb": f"{spanned(h, 5000):.3f}", "F_10kb": f"{spanned(h, 10000):.3f}", "F_20kb": f"{spanned(h, 20000):.3f}"})
    write(os.path.join(res, "readlen.tsv"), R)

    T, by = [], collections.defaultdict(collections.Counter)
    for name in sorted(os.listdir(scans)):
        o = os.path.join(scans, name)
        if name not in H or not os.path.exists(os.path.join(o, "reads.tsv")):
            continue
        r = rows(os.path.join(o, "reads.tsv"))[0]
        d, p = float(r["depth_all"]), int(r["ploidy"])
        org = {k: float(v) for k, v in (x.split(":") for x in r["organelle_depth"].split(",") if ":" in x)}
        # each tested stretch: its left and right ends in the compartment it sits in (a NUMT's in
        # the nucleus, a nuclear-in-mito insert's in the mitochondrion), paired in order
        ends = collections.defaultdict(lambda: ([], []))
        for j in rows(os.path.join(o, "junctions.tsv")):
            if not j["breakpoint"].lstrip("-").isdigit():
                continue
            ends[(j["event"], j["side"], j["comp"], j["seq"])][j["end"] == "right"].append((int(j["breakpoint"]), j["call"]))
        got = {"nuclear": ([], collections.Counter()), "organelle": ([], collections.Counter())}
        for (_, _, comp, _), (lefts, rights) in ends.items():
            rights = sorted(rights)
            for lb, lc in sorted(lefts):
                nxt = [x for x in rights if x[0] > lb]
                if not nxt:
                    continue
                rb, rc = nxt[0]
                rights.remove(nxt[0])
                L = rb - lb
                if comp == "nuclear":
                    per, kind = d * spanned(H[name], L + 2 * anchor) / p, "nuclear"
                else:
                    per, kind = org.get(comp, 0.0) * spanned(H[name], L + 2 * anchor), "organelle"
                b = "ge5" if per >= 5 else ("1to5" if per >= 1 else "lt1")
                got[kind][0].append(L)
                got[kind][1][b] += 1
                if kind == "nuclear":
                    for c in (lc, rc):
                        by[c][b] += 1
                        by[c]["ends"] += 1
        row = {"genome": name, "ploidy": p, "depth_all": d, "depth_one": round(d / p, 1)}
        for kind, (spans, bins) in got.items():
            row.update({f"{kind}_stretches": len(spans), f"{kind}_median": int(statistics.median(spans)) if spans else 0,
                        f"{kind}_p90": pct(spans, 0.9), f"{kind}_ge5": bins["ge5"], f"{kind}_1to5": bins["1to5"],
                        f"{kind}_lt1": bins["lt1"], f"{kind}_share_ge5": f"{bins['ge5'] / max(len(spans), 1):.3f}"})
        T.append(row)
    write(os.path.join(res, "spannable.tsv"), T)
    write(os.path.join(res, "spannable_calls.tsv"),
          [{"call": c, "nuclear_ends": v["ends"], "in_ge5": v["ge5"], "in_1to5": v["1to5"], "in_lt1": v["lt1"],
            "share_ge5": f"{v['ge5'] / v['ends']:.3f}"} for c, v in sorted(by.items(), key=lambda x: -x[1]["ends"])])

    P = []
    for x in rows(os.path.join(HERE, "..", "chains", "results", "pieces.tsv")):
        if x["kmers"] != "0" or x["species"] not in H:
            continue
        # ';' between the ways the piece is made of main-path stretches: the longest repeat of any
        reps = [int(v) for v in x["switch_repeats"].replace(";", ",").split(",") if v not in ("", "-")]
        rep = max(reps) if reps else 0
        od = float(x["organelle_depth"])
        e = od * spanned(H[x["species"]], rep + 2 * anchor)
        P.append({"species": x["species"], "piece": x["piece"], "bp": x["bp"], "longest_repeat": rep,
                  "organelle_depth": od, "reads_across": round(e), "least_share_5_reads": f"{5 / e:.5f}" if e else "-"})
    write(os.path.join(res, "sidepieces.tsv"), P)


if __name__ == "__main__":
    main()
