#!/usr/bin/env python3
"""Side-path verdicts for the 18 flagged mitochondrial graphs, from run.sh's outputs.

usage: summarize.py MANIFEST OUTDIR RESULTS
  MANIFEST: run.sh's manifest (species, gfa, assembled, plastid, ktab, nuclear, graph_depth)
  OUTDIR:   run.sh's output directory (one folder per species)
  RESULTS:  where to write verdicts.tsv (one row per graph) and pieces.tsv (one row per piece)

Besides mmom's own columns it reads each low piece's segments in the GFA again, to give the depth
oatk's tags would give were the k-mer count (KC) divided by the segment's number of k-mers
(LN - k + 1, k = 1001 from the run prefix) rather than by its length (SC = KC / LN): for a unitig
not much longer than k, SC understates the coverage by LN / (LN - k + 1). `low_if_kmers` says
whether the piece would still be below 0.2 of the graph's depth so measured.

A `shared` piece has no 31-mer of its own. `made_of` covers each of its segments with maximal
exact matches in the graph's other segments (either strand), from the left, and gives the lengths
of those stretches; `switch_repeats` the bases each next stretch shares with the one before it,
the repeat across which the piece leaves one stretch of the main paths for another.
"""
import csv
import re
import sys
from collections import Counter
from pathlib import Path

VERDICTS = ["organelle", "minor_organelle", "nuclear_depth", "nuclear_copy", "plastid_copy", "low", "absent", "shared", "untested"]


K = 31
COMP = str.maketrans("ACGT", "TGCA")


class Normal:
    """The graph's segments at its depth, both strands, with an index of their 31-mers."""

    def __init__(self, seqs):
        self.text = "|".join(x + "|" + x.translate(COMP)[::-1] for x in seqs)
        self.index = {}
        for i in range(len(self.text) - K + 1):
            w = self.text[i : i + K]
            if "|" not in w:
                self.index.setdefault(w, []).append(i)

    def longest(self, q, at):
        """The longest exact match of q from `at` (0 if its first 31-mer is nowhere)."""
        best = 0
        for p in self.index.get(q[at : at + K], [])[:200]:
            lo, hi = K, min(len(q) - at, len(self.text) - p)
            while lo < hi:  # the longest n with q[at:at+n] == text[p:p+n], by halving
                mid = (lo + hi + 1) // 2
                if q[at : at + mid] == self.text[p : p + mid]:
                    lo = mid
                else:
                    hi = mid - 1
            best = max(best, lo)
        return best

    def made_of(self, q):
        """(stretch lengths, repeats at the switches) covering q from the left."""
        at, blocks, repeats = 0, [], []
        while at <= len(q) - K:
            n = self.longest(q, at)
            if n == 0:
                at += 1
                continue
            blocks.append(n)
            end = at + n
            if end >= len(q):
                break

            def past(x):  # a stretch from x reaches past the base the last one stopped at
                return x + self.longest(q, x) > end

            # the earliest start of a stretch running past the break; starts that do form one run
            hi = next((x for x in range(end, max(at, end - K), -1) if x <= len(q) - K and past(x)), None)
            if hi is None:
                at = end
                continue
            lo = at + 1
            while lo < hi:
                mid = (lo + hi) // 2
                if past(mid):
                    hi = mid
                else:
                    lo = mid + 1
            repeats.append(end - hi)
            at = hi
        return blocks, repeats


def table(path):
    with open(path) as f:
        rows = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def segments(gfa):
    """name -> (length, KC)"""
    out = {}
    with open(gfa) as f:
        for line in f:
            if not line.startswith("S\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            kc = next((int(x[5:]) for x in fields[3:] if x.startswith("KC:i:")), None)
            out[fields[1]] = (len(fields[2]), kc, fields[2].upper())
    return out


def main(manifest, outdir, results):
    results = Path(results)
    results.mkdir(parents=True, exist_ok=True)
    graphs, pieces = [], []
    for m in table(manifest):
        sp = m["species"]
        d = Path(outdir) / sp
        k = int(re.search(r"\.k(\d+)\.", m["gfa"]).group(1))
        depth = float(m["graph_depth"])
        log = (d / "log.txt").read_text()
        g = re.search(r"(\d+) segments \((\d+) on the assembled sequence\), (\d+) links \((\d+) assembled, (\d+) of them with the overlap twice in the assembled sequence; (\d+) isoform; (\d+) open between sequence ends; (\d+) to segments off it\)", log)
        r = re.search(r"nuclear depth (\d+)(?: over \d+ copies)?, from the (\w+)\): side paths: .* \(organelle depth (\d+), nuclear", log) or \
            re.search(r"nuclear depth (\d+) from the (\w+)\): side paths: .* \(organelle depth (\d+), nuclear", log)
        times = dict(l.split("\t") for l in (d / "time.tsv").read_text().split("\n") if "\t" in l)
        segs = segments(m["gfa"])
        rows = table(d / "sidepaths.tsv")
        verdicts = Counter(p["verdict"] for p in rows)
        low = {x for p in rows for x in p["segments"].split(",")}
        normal = Normal([v[2] for n, v in segs.items() if n not in low]) if verdicts["shared"] else None
        bp_by = Counter()
        for p in rows:
            kc = sum(segs[s][1] or 0 for s in p["segments"].split(","))
            kmers = sum(max(segs[s][0] - k + 1, 1) for s in p["segments"].split(","))
            corrected = kc / kmers
            p = dict(p)
            p["species"] = sp
            p["depth_per_kmer"] = f"{corrected:.1f}"
            p["low_if_kmers"] = str(corrected < 0.2 * depth).lower()
            p["made_of"], p["switch_repeats"] = "-", "-"
            if p["verdict"] == "shared":
                made = [normal.made_of(segs[x][2]) for x in p["segments"].split(",")]
                p["made_of"] = ";".join(",".join(map(str, b)) for b, _ in made)
                p["switch_repeats"] = ";".join(",".join(map(str, r)) or "-" for _, r in made)
            bp_by[p["verdict"]] += int(p["bp"])
            pieces.append(p)
        still_low = sum(1 for p in pieces if p["species"] == sp and p["low_if_kmers"] == "true")
        graphs.append(
            {
                "species": sp,
                "nuclear_assembly": "yes" if m["nuclear"] != "none" else "no",
                "segments": g.group(1),
                "placed": g.group(2),
                "links": g.group(3),
                "assembled": g.group(4),
                "doubled": g.group(5),
                "isoform": g.group(6),
                "open": g.group(7),
                "off": g.group(8),
                "graph_depth": m["graph_depth"],
                "pieces": len(rows),
                "embedded": sum(1 for p in rows if p["embedded"] == "true"),
                "bp": sum(int(p["bp"]) for p in rows),
                "reads_nuclear": r.group(1),
                "reads_organelle": r.group(3),
                **{v: verdicts.get(v, 0) for v in VERDICTS},
                "organelle_bp": bp_by["organelle"] + bp_by["minor_organelle"],
                "nuclear_bp": bp_by["nuclear_depth"] + bp_by["nuclear_copy"],
                "low_if_kmers": still_low,
                "wall_s": times.get("wall_s", "-"),
                "maxrss_mb": round(int(times.get("maxrss_kb", "0")) / 1024),
            }
        )
    with open(results / "verdicts.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(graphs[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(graphs)
    cols = ["species"] + [c for c in pieces[0] if c not in ("species", "compartment")]
    with open(results / "pieces.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(pieces)


if __name__ == "__main__":
    main(*sys.argv[1:])
