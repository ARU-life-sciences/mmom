#!/usr/bin/env python3
"""Summarise bench/controls runs.

    summarise.py OUT RESULTS_DIR

Writes RESULTS_DIR/controls.tsv (one row per control run: what was swapped in, events in all,
and the events with the swapped-in organelles: by class and identity) and
RESULTS_DIR/controls_events.tsv (each nuclear event of a control, with whether it lies inside
an event of the same genome's own run, i.e. a real NUMT or NUPT of that genome).
"""
import sys
from collections import Counter, defaultdict

out, res = sys.argv[1], sys.argv[2]
RUNS = [  # name, genome, what replaced its organelles, own run
    ("ath_shuf1", "Arabidopsis", "mito and plastid shuffled (seed 1)", "ath_real"),
    ("ath_shuf2", "Arabidopsis", "mito and plastid shuffled (seed 2)", "ath_real"),
    ("ath_shuf3", "Arabidopsis", "mito and plastid shuffled (seed 3)", "ath_real"),
    ("ath_sqmito", "Arabidopsis", "red squirrel's mito (own plastid kept)", "ath_real"),
    ("sq_shuf1", "red squirrel", "mito shuffled (seed 1)", "sq_real"),
    ("sq_shuf2", "red squirrel", "mito shuffled (seed 2)", "sq_real"),
    ("sq_shuf3", "red squirrel", "mito shuffled (seed 3)", "sq_real"),
    ("sq_athorg", "red squirrel", "Arabidopsis's mito and plastid", "sq_real"),
]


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


def tested(run, e):
    """Events with the swapped-in organelles: for the Arabidopsis-with-squirrel-mito run, those with
    the mitochondrion (its own plastid's NUPTs are real); for the squirrel with both of
    Arabidopsis's organelles, those in the squirrel's nucleus (the two organelles' events with each
    other are Arabidopsis's own MTPTs); for shuffles, all."""
    comps = set(e["other_comps"].split(",")) | {e["host_comp"]}
    if run == "ath_sqmito":
        return "mito" in comps
    if run == "sq_athorg":
        return e["host_comp"] == "nuclear"
    return True


with open(f"{res}/controls.tsv", "w") as w, open(f"{res}/controls_events.tsv", "w") as v:
    w.write("run\tgenome\torganelles\tevents\ttested_events\tclasses\tidentity_min\tidentity_max\n")
    v.write("run\tevent\thost_seq\thost_start\thost_end\tspan\thost_bp\tn_pieces\tother_comps\tidentity\tclass\tgrade\tother_genes\tin_own_event\n")
    for run, genome, what, own in RUNS:
        ev = table(f"{out}/{run}/events.tsv")
        t = [e for e in ev if tested(run, e)]
        cls = Counter(e["class"] for e in t)
        ids = [float(e["identity"]) for e in t]
        w.write(f"{run}\t{genome}\t{what}\t{len(ev)}\t{len(t)}\t"
                f"{','.join(f'{k}:{n}' for k, n in sorted(cls.items())) or '-'}\t"
                f"{min(ids) if ids else '-'}\t{max(ids) if ids else '-'}\n")
        own_ev = defaultdict(list)
        for e in table(f"{out}/{own}/events.tsv"):
            own_ev[e["host_seq"]].append(e)
        for e in t:
            if e["host_comp"] != "nuclear":
                continue
            s, end = int(e["host_start"]), int(e["host_end"])
            inside = [o for o in own_ev[e["host_seq"]] if int(o["host_start"]) <= s and int(o["host_end"]) >= end]
            mark = ",".join(f"{o['event']} {o['class']} {o['identity']}%" for o in inside) or "-"
            v.write("\t".join([run, e["event"], e["host_seq"], e["host_start"], e["host_end"], e["span"], e["host_bp"],
                               e["n_pieces"], e["other_comps"], e["identity"], e["class"], e["grade"], e["other_genes"], mark]) + "\n")
