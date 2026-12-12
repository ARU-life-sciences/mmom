#!/usr/bin/env python3
"""Score mmom's read evidence on real genomes (run.sh outputs).

usage: score.py OUT_ROOT RESULTS_DIR NAME...

Writes to RESULTS_DIR:
  genomes.tsv   per genome: depth, junctions and events by call / support, times
  pilot.tsv     the host-side ends of the 40 largest nuclear-hosted events, by call, beside the
                pilot's calls on the ends of its 40 largest loci (bench/pilot/results/junction_calls.tsv)
  negctl.tsv    per genome: transfers planted in the assembly (in no read), how many scanned events
                find them and those events' support; per junction, the planted joins tested (a
                junction of the event found for a planted copy, within 60 bases of the copy's end
                on its recipient's sequence) and
                how many are unsupported, and the unsupported junctions away from every planted
                copy (none should be: every real join is in the reads). Real events whose pieces
                were split by a copy planted in an organelle take its joins, so the events' support
                is not the measure; the junctions are.
  tier2.tsv     where OUT_ROOT/NAME/tier2 holds `mmom reads` from the raw reads (no table): calls and
                support alike, and the crossing k-mers' counts against the table's
"""
import statistics
import collections
import csv
import os
import sys

root, res, names = sys.argv[1], sys.argv[2], sys.argv[3:]
SPECIES = {"ath": "Arabidopsis thaliana", "carrot": "Daucus carota", "rhinanthus": "Rhinanthus minor",
           "acer": "Acer pseudoplatanus", "swan": "Cygnus olor"}


def rows(path):
    with open(path) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def spans(ev):
    v = [(ev["host_comp"], ev["host_seq"], int(ev["host_start"]), int(ev["host_end"]))]
    for p in ev["pieces"].split(";"):
        comp, rest = p.split(":", 1)
        seq, rng, _ = rest.rsplit(":", 2)
        a, z = rng.split("-")
        v.append((comp, seq, int(a), int(z)))
    return v


def found(t, events):
    """The event finding a planted transfer, as bench/simulate/score.py: between its two
    compartments, covering at least half the copy, the most covering."""
    s, e = int(t["start"]), int(t["end"])
    best = (0, None)
    for ev in events:
        sp = spans(ev)
        if ev["host_comp"] not in (t["donor"], t["recipient"]):
            continue
        if not any(x[0] == t["donor"] for x in sp) or not any(x[0] == t["recipient"] for x in sp):
            continue
        cov = sum(max(0, min(x[3], e) - max(x[2], s)) for x in sp if x[0] == t["recipient"] and x[1] == t["seq"])
        if cov > best[0]:
            best = (cov, ev)
    return best[1] if best[0] * 2 >= e - s else None


def counts(c):
    return ",".join(f"{k}:{n}" for k, n in sorted(c.items(), key=lambda x: -x[1])) or "-"


def times(o):
    t = {r["step"]: r for r in rows(os.path.join(o, "times.tsv"))}
    return t


os.makedirs(res, exist_ok=True)
G, P, N, T2 = [], [], [], []
pilot = {r["genome"]: r for r in rows(os.path.join(os.path.dirname(__file__), "..", "pilot", "results", "junction_calls.tsv"))}
for name in names:
    o = os.path.join(root, name)
    real = os.path.join(o, "real")
    j = rows(os.path.join(real, "junctions.tsv"))
    r = rows(os.path.join(real, "reads.tsv"))[0]
    ev = rows(os.path.join(real, "events.tsv"))
    t = times(o)
    sup = {x["event"]: x["support"] for x in j}
    G.append({
        "genome": name, "species": SPECIES.get(name, name), "events": len(ev), "events_tested": r["events_tested"],
        "junctions": len(j), "depth_all": r["depth_all"], "depth_from": r["depth_from"], "peaks": r["peaks"],
        "ploidy": r["ploidy"], "ploidy_from": r["ploidy_from"], "copies": r["copies"], "haplotypes": r["haplotypes"],
        "organelle_depth": r["organelle_depth"],
        "nuclear_calls": counts(collections.Counter(x["call"] for x in j if x["comp"] == "nuclear")),
        "organelle_calls": counts(collections.Counter(x["call"] for x in j if x["comp"] != "nuclear")),
        "support": counts(collections.Counter(sup.values())),
        "scan_s": t["scan"]["wall_s"], "reads_s": t["reads"]["wall_s"], "reads_maxrss_mb": round(int(t["reads"]["maxrss_kb"]) / 1024),
    })
    # the pilot's view: both ends of the largest nuclear loci
    nuc = sorted((e for e in ev if e["host_comp"] == "nuclear"), key=lambda e: -(int(e["host_end"]) - int(e["host_start"])))[:40]
    ids = {e["event"] for e in nuc}
    c = collections.Counter(x["call"] for x in j if x["event"] in ids and x["side"] == "host")
    p = pilot.get(SPECIES.get(name, name), {})
    P.append({"genome": name, "source": "mmom", "ends": sum(c.values()), "all_haplotypes": c["all_haplotypes"], "some_insert": c["some_insert"],
              "some_region": c["some_region"], "unclear": c["unclear"], "repeated": c["repeated"],
              "false_duplication": c["false_duplication"], "excess_copies": c["excess_copies"], "low": c["low"], "unsupported": c["unsupported"],
              "other": sum(v for k, v in c.items() if k not in ("all_haplotypes", "some_insert", "some_region", "unclear", "repeated", "false_duplication", "excess_copies", "low", "unsupported"))})
    if p:
        P.append({"genome": name, "source": "pilot", "ends": p["windows"], "all_haplotypes": p["both_haplotypes"],
                  "some_insert": p["insert_on_one_haplotype"], "some_region": p["region_on_one_haplotype"],
                  "unclear": p["unclear"], "repeated": p["repeated"], "false_duplication": "-", "excess_copies": "-", "low": p["low"],
                  "unsupported": p["k-mers_missing"], "other": "-"})
    # the reads without a table
    t2 = os.path.join(o, "tier2")
    if os.path.exists(os.path.join(t2, "junctions.tsv")):
        b = rows(os.path.join(t2, "junctions.tsv"))
        rb = rows(os.path.join(t2, "reads.tsv"))[0]
        assert len(b) == len(j)
        ratio = [float(y["cross"]) / float(x["cross"]) for x, y in zip(j, b) if x["cross"] not in ("-", "0.0") and y["cross"] != "-"]
        q = statistics.quantiles(ratio, n=4)
        sb = {x["event"]: x["support"] for x in b}
        T2.append({"genome": name, "reads": rb["path"], "depth_table": r["depth_all"], "depth_reads": rb["depth_all"],
                   "depth_reads_from": rb["depth_from"], "junctions": len(j), "same_call": sum(x["call"] == y["call"] for x, y in zip(j, b)),
                   "events": len(sup), "same_support": sum(sup[k] == sb.get(k) for k in sup),
                   "cross_ratio_q1": round(q[0], 3), "cross_ratio_median": round(q[1], 3), "cross_ratio_q3": round(q[2], 3),
                   "calls_differing": counts(collections.Counter(f"{x['call']}>{y['call']}" for x, y in zip(j, b) if x["call"] != y["call"]))})
    # the negative control
    neg = os.path.join(o, "negctl")
    if os.path.exists(os.path.join(neg, "junctions.tsv")):
        truth = rows(os.path.join(o, "truth.tsv"))
        nev = rows(os.path.join(neg, "events.tsv"))
        nsup = {x["event"]: x["support"] for x in rows(os.path.join(neg, "junctions.tsv"))}
        hit, planted_ev = collections.Counter(), set()
        for tr in truth:
            e = found(tr, nev)
            if e is None:
                hit["not_found"] += 1
                continue
            planted_ev.add(e["event"])
            hit[nsup.get(e["event"], "untested")] += 1
        rest = collections.Counter(s for k, s in nsup.items() if k not in planted_ev)
        found_n = len(truth) - hit["not_found"]
        # per junction
        copies = collections.defaultdict(list)
        for tr in truth:
            copies[(tr["recipient"], tr["seq"])].append((int(tr["start"]), int(tr["end"])))
        nj = rows(os.path.join(neg, "junctions.tsv"))
        near = lambda x: any(a - 100 <= int(x["breakpoint"]) <= z + 100 for a, z in copies[(x["comp"], x["seq"])])
        # the joins of the events found for planted copies, at the copies' ends
        of_planted = {}
        for tr in truth:
            e = found(tr, nev)
            if e is not None:
                of_planted.setdefault(e["event"], []).append(tr)
        ends = [x for x in nj if any(x["comp"] == tr["recipient"] and x["seq"] == tr["seq"]
                                     and min(abs(int(x["breakpoint"]) - int(tr["start"])), abs(int(x["breakpoint"]) - int(tr["end"]))) <= 60
                                     for tr in of_planted.get(x["event"], []))]
        away = [x for x in nj if x["call"] == "unsupported" and not near(x)]
        N.append({"genome": name, "planted": len(truth), "found": found_n, "unsupported": hit["unsupported"],
                  "planted_support": counts(+collections.Counter({k: v for k, v in hit.items() if k != "not_found"})),
                  "planted_joins_tested": len(ends), "planted_joins_unsupported": sum(x["call"] == "unsupported" for x in ends),
                  "planted_joins_other": counts(collections.Counter(x["call"] for x in ends if x["call"] != "unsupported")),
                  "junctions": len(nj), "unsupported_away": len(away),
                  "other_events": sum(rest.values()), "other_support": counts(rest), "negctl_s": t["negctl"]["wall_s"]})


def write(path, rs):
    if not rs:
        return
    with open(path, "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rs[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rs)


write(os.path.join(res, "genomes.tsv"), G)
write(os.path.join(res, "pilot.tsv"), P)
write(os.path.join(res, "negctl.tsv"), N)
write(os.path.join(res, "tier2.tsv"), T2)
