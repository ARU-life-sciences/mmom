#!/usr/bin/env python3
"""Gather a survey's runs into a few tables.

    collect.py OUT MANIFEST... 

Reads OUT/runs/GROUP/ID.tar.gz and OUT/failed/ID.tar.gz (run_one.sh's) for every genome of the
manifests and writes, in OUT/tables/:

- status.tsv: per genome, done, failed or missing, with the job's exit, seconds, peak memory
  against the memory asked for, and (done) its events, unresolved and directed by grade;
- summary.tsv, classes.tsv: each run's summary.tsv and classes.tsv rows, after columns naming the
  genome and its lineage;
- events.tsv.gz: every run's events.tsv rows, after the genome's id.

The provenance lines (#mm ...) are left out; each run's are in its tarball.
"""
import csv
import gzip
import io
import os
import sys
import tarfile
from collections import Counter

LINEAGE = ["id", "species", "group", "kingdom", "phylum", "class", "order", "family"]
# the headers: the lineage's class apart from mmom's event class (classes.tsv has both)
HEAD = ["tax_class" if c == "class" else c for c in LINEAGE]


def member(tar, id_, name):
    try:
        f = tar.extractfile(f"{id_}/{name}")
    except KeyError:
        return None
    return [l for l in io.TextIOWrapper(f).read().splitlines() if not l.startswith("#")] if f else None


def main():
    out, manifests = sys.argv[1], sys.argv[2:]
    rows = []
    for m in manifests:
        with open(m) as f:
            rows += list(csv.DictReader(f, delimiter="\t"))
    t = os.path.join(out, "tables")
    os.makedirs(t, exist_ok=True)
    heads = {}
    status = open(os.path.join(t, "status.tsv"), "w")
    status.write("\t".join(HEAD + ["nuclear_mb", "state", "exit", "wall_s", "peak_gb", "mem_gb", "threads",
                                      "events", "unresolved", "conflicting", "weak", "moderate", "strong",
                                      "homology"]) + "\n")
    summary = open(os.path.join(t, "summary.tsv"), "w")
    classes = open(os.path.join(t, "classes.tsv"), "w")
    events = gzip.open(os.path.join(t, "events.tsv.gz"), "wt")
    states = Counter()
    for r in rows:
        done = os.path.join(out, "runs", r["group"], r["id"] + ".tar.gz")
        failed = os.path.join(out, "failed", r["id"] + ".tar.gz")
        path = done if os.path.exists(done) else failed if os.path.exists(failed) else None
        state = "done" if path == done else "failed" if path else "missing"
        states[state] += 1
        job, grades = {}, Counter()
        n_events = "-"
        if path:
            with tarfile.open(path) as tar:
                j = member(tar, r["id"], "job.tsv")
                if j and len(j) > 1:
                    job = dict(zip(j[0].split("\t"), j[1].split("\t")))
                if state == "done":
                    for name, w in (("summary.tsv", summary), ("classes.tsv", classes)):
                        lines = member(tar, r["id"], name) or []
                        if lines and name not in heads:
                            heads[name] = lines[0]
                            w.write("\t".join(HEAD) + "\t" + lines[0] + "\n")
                        for l in lines[1:]:
                            w.write("\t".join(r[c] for c in LINEAGE) + "\t" + l + "\n")
                    lines = member(tar, r["id"], "events.tsv") or []
                    if lines:
                        if "events" not in heads:
                            heads["events"] = lines[0]
                            events.write("id\t" + lines[0] + "\n")
                        g = lines[0].split("\t").index("grade")
                        for l in lines[1:]:
                            events.write(r["id"] + "\t" + l + "\n")
                            grades[l.split("\t")[g]] += 1
                        n_events = len(lines) - 1
        peak = f"{int(job['maxrss_kb']) / 1e6:.2f}" if job.get("maxrss_kb", "").isdigit() else "-"
        status.write("\t".join([r[c] for c in LINEAGE] + [r["nuclear_mb"], state, job.get("exit", "-"),
                                job.get("wall_s", "-"), peak, r["mem_gb"], r["threads"], str(n_events)]
                               + [str(grades[g]) if n_events != "-" else "-"
                                  for g in ("unresolved", "conflicting", "weak", "moderate", "strong", "homology")])
                     + "\n")
    for f in (status, summary, classes, events):
        f.close()
    print(", ".join(f"{n} {s}" for s, n in states.most_common()), "of", len(rows), file=sys.stderr)


if __name__ == "__main__":
    main()
