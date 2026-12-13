#!/usr/bin/env python3
"""Tables of reads across whole stretches on the pilot genomes' own reads (pilot.sh's runs).

usage: pilot.py PILOT_DIR RESULTS

For each genome NAME in PILOT_DIR (NAME/spans.tsv, NAME/junctions.tsv, NAME.time.tsv, NAME.log):

Stretches are counted once each (by compartment, sequence and breakpoints), though several events
can share one (a planted repeat's copies, one stretch per copy that matched).

- RESULTS/pilot.tsv: reads read, wall time and peak memory; nuclear and organelle stretches, and
  the nuclear ones by span call (counts, and the share with a call on haplotypes: all, some,
  unclear, low or absent); the organelle ones by call;
- RESULTS/pilot_kmer_vs_span.tsv: nuclear stretches by the k-mer call of their two junctions
  (the call if both ends agree, else `mixed`) and the span call, per genome and pooled (`all`).
"""

import csv
import os
import re
import sys
from collections import Counter

NUCLEAR_CALLS = ["all_haplotypes", "some_haplotypes", "unclear", "low", "absent", "unsupported", "too_few", "too_long", "no_anchors"]
CALLED = {"all_haplotypes", "some_haplotypes", "unclear", "low", "absent"}
ORGANELLE_CALLS = ["all_copies", "some_copies", "unclear", "absent", "unsupported", "too_few", "too_long", "no_anchors"]


def table(path):
    with open(path) as f:
        rows = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def main():
    pilot, results = sys.argv[1], sys.argv[2]
    os.makedirs(results, exist_ok=True)
    names = sorted(d for d in os.listdir(pilot) if os.path.exists(os.path.join(pilot, d, "spans.tsv")))
    summary, cross = [], Counter()
    for name in names:
        d = os.path.join(pilot, name)
        seen, spans = set(), []
        for s in table(os.path.join(d, "spans.tsv")):
            key = (s["comp"], s["seq"], s["start"], s["end"])
            if key not in seen:
                seen.add(key)
                spans.append(s)
        junctions = table(os.path.join(d, "junctions.tsv"))
        time = dict(l.split("\t") for l in open(os.path.join(pilot, f"{name}.time.tsv")).read().split("\n") if "\t" in l)
        log = open(os.path.join(pilot, f"{name}.log")).read()
        m = re.search(r"reads across whole stretches \((\d+) reads, ([\d.]+) Gb\).*\(([\d.]+) s\)", log)
        reads, gb, span_s = (m.group(1), m.group(2), m.group(3)) if m else ("-", "-", "-")
        # each stretch's two junctions: (event, side, comp, seq, breakpoint) -> call
        jcall = {(j["event"], j["side"], j["comp"], j["seq"], j["end"], j["breakpoint"]): j["call"] for j in junctions}
        nuc = [s for s in spans if s["comp"] == "nuclear"]
        org = [s for s in spans if s["comp"] != "nuclear"]
        nc, oc = Counter(s["call"] for s in nuc), Counter(s["call"] for s in org)
        for s in nuc:
            key = (s["event"], s["side"], s["comp"], s["seq"])
            a, b = jcall.get(key + ("left", s["start"])), jcall.get(key + ("right", s["end"]))
            k = a if a == b else "mixed"
            cross[(name, k, s["call"])] += 1
            cross[("all", k, s["call"])] += 1
        row = {"genome": name, "reads": reads, "gb": gb, "wall_s": time.get("wall_s", "-"), "span_s": span_s,
               "maxrss_gb": f"{int(time['maxrss_kb']) / 1e6:.1f}" if "maxrss_kb" in time else "-",
               "nuclear": str(len(nuc)), "organelle": str(len(org)),
               "nuclear_called_share": f"{sum(nc[c] for c in CALLED) / len(nuc):.3f}" if nuc else "-"}
        for c in NUCLEAR_CALLS:
            row[f"nuclear_{c}"] = str(nc[c])
        for c in ORGANELLE_CALLS:
            row[f"organelle_{c}"] = str(oc[c])
        summary.append(row)
    if not summary:
        sys.exit("no runs found")
    cols = list(summary[0].keys())
    with open(os.path.join(results, "pilot.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in summary:
            f.write("\t".join(r[c] for c in cols) + "\n")
    with open(os.path.join(results, "pilot_kmer_vs_span.tsv"), "w") as f:
        f.write("genome\tkmer_call\tspan_call\tstretches\n")
        for (g, k, s), n in sorted(cross.items(), key=lambda x: (x[0][0] != "all", x[0][0], -x[1])):
            f.write(f"{g}\t{k}\t{s}\t{n}\n")


if __name__ == "__main__":
    main()
