#!/usr/bin/env python3
"""Score mmom's events against the truth `mmom simulate` wrote.

    score.py TRUTH.tsv EVENTS.tsv OUTDIR [--gates]

A planted transfer is found when one event between its two compartments (hosted by one, with
pieces in the other) covers at least half of the copy, by its host side or its pieces. Events
hosted elsewhere are passed over: a nuclear event can reach a planted MTPT's copy in the mito
through the plastid DNA it shares, and that is not the MTPT's event. The outcome is the
event's class against the planted class: right; route (the same last transfer, other earlier
steps: a NUMT called NUMT+MTPT, when its donor stretch held older plastid DNA, or NUMT+NUPT);
unresolved, conflicting or homology (no direction given); or wrong (another class, as the reverse
direction). Writes OUTDIR/score.tsv
(one row per planted transfer) and OUTDIR/summary.tsv (by kind, by length bin and by identity
bin) and prints the summary. With --gates, exits 1 when a gate below fails.
"""
import sys
from collections import defaultdict

LENGTH_BINS = [(0, 300), (300, 1000), (1000, 3000), (3000, 10000), (10000, 10**12)]
IDENTITY_BINS = [(0, 80), (80, 85), (85, 90), (90, 95), (95, 100.01)]
NO_DIRECTION = {"unresolved", "conflicting", "homology"}

# Gates: (what, kinds, min length, min identity, measure, floor). Set from the plant pilot;
# see README.md.
GATES = [
    ("recall, >= 300 bp and >= 85%", None, 300, 85.0, "found", 0.95),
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


def intervals(ev):
    """(comp, seq) -> [(start, end)] for an event: its host side and its pieces."""
    out = defaultdict(list)
    out[(ev["host_comp"], ev["host_seq"])].append((int(ev["host_start"]), int(ev["host_end"])))
    for p in ev["pieces"].split(";"):
        comp, rest = p.split(":", 1)
        seq, span, _strand = rest.rsplit(":", 2)
        a, b = span.split("-")
        out[(comp, seq)].append((int(a), int(b)))
    return out


def covered(spans, s, e):
    spans = sorted((max(a, s), min(b, e)) for a, b in spans if a < e and b > s)
    n, at = 0, s
    for a, b in spans:
        a = max(a, at)
        if b > a:
            n += b - a
            at = b
    return n


def bin_of(x, bins):
    for i, (a, b) in enumerate(bins):
        if a <= x < b:
            return i
    return len(bins) - 1


def label(bins, i, unit):
    """The last bin is open (">=a"); the others are "a-b"."""
    a, b = bins[i]
    if i == len(bins) - 1:
        return f">={a}{unit}"
    return f"{a}-{b}{unit}"


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    gates = "--gates" in sys.argv
    truth, events, out = table(args[0]), table(args[1]), args[2]
    by_place = defaultdict(list)
    for ev in events:
        iv = intervals(ev)
        comps = {c for c, _ in iv}
        for key, spans in iv.items():
            by_place[key].append((ev, spans, comps))
    between = lambda ev, comps, t: ev["host_comp"] in (t["donor"], t["recipient"]) and {t["donor"], t["recipient"]} <= comps
    rows = []
    for t in truth:
        s, e = int(t["start"]), int(t["end"])
        best, cov = None, 0
        for ev, spans, comps in by_place[(t["recipient"], t["seq"])]:
            if not between(ev, comps, t):
                continue
            c = covered(spans, s, e)
            if c > cov:
                best, cov = ev, c
        found = best is not None and cov * 2 >= e - s
        cls = best["class"] if found else "-"
        if not found:
            outcome = "missed"
        elif cls == t["class"]:
            outcome = "right"
        elif cls.split("+")[0] == t["class"].split("+")[0]:
            outcome = "route"
        elif cls in NO_DIRECTION:
            outcome = cls
        else:
            outcome = "wrong"
        rows.append({**t, "event": best["event"] if found else "-", "coverage": f"{cov / (e - s):.3f}",
                     "called": cls, "grade": best["grade"] if found else "-", "outcome": outcome})
    with open(f"{out}/score.tsv", "w") as w:
        cols = ["id", "kind", "class", "length", "identity", "strand", "event", "coverage", "called", "grade", "outcome"]
        w.write("\t".join(cols) + "\n")
        for r in rows:
            w.write("\t".join(str(r[c]) for c in cols) + "\n")
    outcomes = ["right", "route", "unresolved", "conflicting", "homology", "wrong", "missed"]
    groups = defaultdict(list)
    for r in rows:
        groups[("kind", r["kind"])].append(r)
        groups[("length", label(LENGTH_BINS, bin_of(int(r["length"]), LENGTH_BINS), " bp"))].append(r)
        groups[("identity", label(IDENTITY_BINS, bin_of(float(r["identity"]), IDENTITY_BINS), "%"))].append(r)
        groups[("all", "all")].append(r)
    order = {"all": 0, "kind": 1, "length": 2, "identity": 3}
    rank = {label(LENGTH_BINS, i, " bp"): i for i in range(len(LENGTH_BINS))}
    rank.update({label(IDENTITY_BINS, i, "%"): i for i in range(len(IDENTITY_BINS))})
    with open(f"{out}/summary.tsv", "w") as w:
        head = ["by", "group", "planted", "found"] + outcomes + ["right_of_found"]
        w.write("\t".join(head) + "\n")
        print("\t".join(head))
        for (by, g), rs in sorted(groups.items(), key=lambda x: (order[x[0][0]], rank.get(x[0][1], 0), x[0][1])):
            n = len(rs)
            found = sum(r["outcome"] != "missed" for r in rs)
            counts = [sum(r["outcome"] == o for r in rs) for o in outcomes]
            line = [by, g, n, found] + counts + [f"{counts[0] / found:.2f}" if found else "-"]
            w.write("\t".join(map(str, line)) + "\n")
            print("\t".join(map(str, line)))
    if gates:
        failed = 0
        for what, kinds, min_len, min_id, measure, floor in GATES:
            rs = [r for r in rows if (kinds is None or r["kind"] in kinds)
                  and int(r["length"]) >= min_len and float(r["identity"]) >= min_id]
            if measure == "found":
                x = sum(r["outcome"] != "missed" for r in rs)
            else:
                x = sum(r["outcome"] == measure for r in rs)
            ok = rs and x / len(rs) >= floor
            failed += not ok
            print(f"gate {'pass' if ok else 'FAIL'}: {what}: {x}/{len(rs)} (floor {floor:.2f})")
        sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
