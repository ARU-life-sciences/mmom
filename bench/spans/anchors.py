#!/usr/bin/env python3
"""Step 5 of the spanning-read tier: why stretches have no anchors, and how far away anchors lie.

  anchors.py prep PILOT MANIFEST OUT
      For each pilot genome, OUT/NAME.sites.tsv: its distinct stretches with no anchors (left out:
      those of `homology` events alone, not transfers) and, as controls, up to 200 nuclear and 100
      organelle stretches with anchors; OUT/NAME.depths: each compartment's depth from spans.tsv.
  anchors.py sum OUT RESULTS
      RESULTS/anchors.tsv: per genome and compartment, the stretches with no anchors by what the
      flanks hold; RESULTS/anchors_sites.tsv: per stretch and side, examples/anchors.rs's row with
      the class and spans.tsv's anchors. Prints a summary and checks that the controls' anchors
      in the first kb match spans.tsv's.
"""
import collections
import csv
import os
import sys


def table(path):
    with open(path) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def prep(pilot, manifest, out):
    os.makedirs(out, exist_ok=True)
    for m in table(manifest):
        name = m["name"]
        d = os.path.join(pilot, name)
        if not os.path.exists(os.path.join(d, "spans.tsv")):
            continue
        events = {e["event"]: e for e in table(os.path.join(d, "events.tsv"))}
        stretches = {}
        for s in table(os.path.join(d, "spans.tsv")):
            key = (s["comp"], s["seq"], s["start"], s["end"])
            cls = {events.get(e, {}).get("class", "?") for e in s["event"].split(",")}
            stretches.setdefault(key, [s, set()])[1].update(cls)
        depths = {}
        for (comp, *_), (s, _) in stretches.items():
            depths.setdefault(comp, s["depth"])
        rows, controls = [], collections.Counter()
        for i, ((comp, seq, start, end), (s, cls)) in enumerate(sorted(stretches.items())):
            nuclear = comp == "nuclear"
            if s["call"] == "no_anchors":
                if cls == {"homology"}:
                    continue
                kind = "no_anchors"
            else:
                # controls: an even spread of the stretches with anchors
                if controls[nuclear] >= (200 if nuclear else 100) or i % 7:
                    continue
                controls[nuclear] += 1
                kind = "control"
            rows.append((f"{name}:{i}", comp, seq, start, end, kind, "+".join(sorted(cls)), s["anchors_left"], s["anchors_right"], s["length"]))
        with open(os.path.join(out, f"{name}.sites.tsv"), "w") as f:
            f.write("id\tcomp\tseq\tstart\tend\tkind\tclass\tanchors_left\tanchors_right\tlength\n")
            for r in rows:
                f.write("\t".join(map(str, r)) + "\n")
        with open(os.path.join(out, f"{name}.depths"), "w") as f:
            f.write(",".join(f"{c}={v}" for c, v in depths.items()) + "\n")
        print(f"{name}: {sum(r[5] == 'no_anchors' for r in rows)} stretches with no anchors, {len(rows)} sites")


def side_kind(r, read_reach):
    """What one side's flank holds, from examples/anchors.rs's row."""
    if int(r["sampled_1k"]) == 0:
        return "no_sequence"
    if int(r["single_1k"]) >= 2:
        return "anchored"
    if float(r["elsewhere_1k"]) >= 0.5:
        return "other_compartment"
    s2 = int(r["single_d2"])
    if 0 <= s2 <= read_reach:
        return "single_further"
    if int(r["rep_1k"]) >= 2:
        return "repeated_few"
    return "repeated_many"


def summarise(out, results):
    reach = 5000
    by = collections.defaultdict(collections.Counter)
    check = collections.Counter()
    rows_out = []
    for f in sorted(os.listdir(out)):
        if not f.endswith(".anchors.tsv"):
            continue
        name = f[: -len(".anchors.tsv")]
        sites = {s["id"]: s for s in table(os.path.join(out, f"{name}.sites.tsv"))}
        per = collections.defaultdict(dict)
        for r in table(os.path.join(out, f)):
            per[r["id"]][r["side"]] = r
            s = sites[r["id"]]
            rows_out.append({**r, "kind": s["kind"], "comp": s["comp"], "class": s["class"], "length": s["length"], "spans_anchors": s[f"anchors_{r['side']}"]})
            if s["kind"] == "control":
                check["same" if int(r["single_1k"]) == int(s[f"anchors_{r['side']}"]) else "differ"] += 1
        for i, sides in per.items():
            s = sites[i]
            if s["kind"] != "no_anchors" or len(sides) != 2:
                continue
            kinds = sorted(side_kind(sides[x], reach) for x in ("left", "right"))
            # the side that is worse decides
            order = ["no_sequence", "repeated_many", "other_compartment", "repeated_few", "single_further", "anchored"]
            worst = min(kinds, key=order.index)
            comp = "nuclear" if s["comp"] == "nuclear" else "organelle"
            by[(name, comp)][worst] += 1
            by[("all", comp)][worst] += 1
    kinds = ["anchored", "single_further", "repeated_few", "other_compartment", "repeated_many", "no_sequence"]
    with open(os.path.join(results, "anchors.tsv"), "w") as f:
        f.write("genome\tcomp\tno_anchors\t" + "\t".join(kinds) + "\n")
        for (name, comp), c in sorted(by.items(), key=lambda x: (x[0][0] == "all", x[0])):
            f.write(f"{name}\t{comp}\t{sum(c.values())}\t" + "\t".join(str(c[k]) for k in kinds) + "\n")
    cols = ["id", "kind", "comp", "class", "length", "side", "spans_anchors", "bases", "sampled_1k", "single_1k", "rep_1k", "single_d2", "rep_d2", "copies_1k", "elsewhere_1k"]
    with open(os.path.join(results, "anchors_sites.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows_out:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"controls: anchors in the first kb as spans.tsv's on {check['same']} of {sum(check.values())} sides")
    for comp in ("nuclear", "organelle"):
        c = by[("all", comp)]
        print(f"{comp}: {sum(c.values())} stretches with no anchors (homology alone left out), by the worse side:", ", ".join(f"{k} {c[k]}" for k in kinds))


if __name__ == "__main__":
    if sys.argv[1] == "prep":
        prep(*sys.argv[2:5])
    else:
        summarise(*sys.argv[2:4])
