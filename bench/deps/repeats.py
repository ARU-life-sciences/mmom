#!/usr/bin/env python3
"""Sets each case's repeats.tsv (the organelles aligned with themselves) from the old build beside
the new one's: repeats the same, the same pair of places with moved ends (both copies overlapping
by 90% or more of the longer), lost (old only) and gained (new only), with the median columns and
identity of the lost and gained, and the bases folded away (the second copies' union) by each.

usage: repeats.py OUT [CASE_PREFIX]
"""
import glob
import os
import statistics
import sys

out = sys.argv[1]
prefix = sys.argv[2] if len(sys.argv) > 2 else ''


def read(path):
    rows = []
    if not os.path.isfile(path):
        return rows
    for l in open(path):
        if l.startswith('#') or l.startswith('compartment\t'):
            continue
        f = l.rstrip('\n').split('\t')
        rows.append((f[0], f[1], int(f[2]), int(f[3]), f[4], int(f[5]), int(f[6]), f[7], float(f[8]), int(f[9])))
    return rows


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def near(a, b):
    if a[0] != b[0] or a[1] != b[1] or a[4] != b[4] or a[7] != b[7]:
        return False
    l1 = max(a[3] - a[2], b[3] - b[2])
    l2 = max(a[6] - a[5], b[6] - b[5])
    return overlap(a[2], a[3], b[2], b[3]) * 10 >= l1 * 9 and overlap(a[5], a[6], b[5], b[6]) * 10 >= l2 * 9


def folded(rows):
    by = {}
    for r in rows:
        by.setdefault((r[0], r[4]), []).append((r[5], r[6]))
    n = 0
    for iv in by.values():
        iv.sort()
        s, e = iv[0]
        for a, b in iv[1:]:
            if a > e:
                n += e - s
                s, e = a, b
            else:
                e = max(e, b)
        n += e - s
    return n


def med(xs, f):
    return f'{statistics.median(xs):{f}}' if xs else '-'


print('case\told\tnew\tsame\tmoved\tlost\tgained\tlost_cols\tlost_id\tgained_cols\tgained_id\told_folded_bp\tnew_folded_bp')
for d in sorted(glob.glob(os.path.join(out, prefix + '*/'))):
    case = os.path.basename(d.rstrip('/'))
    old, new = read(os.path.join(d, 'old', 'repeats.tsv')), read(os.path.join(d, 'new', 'repeats.tsv'))
    so, sn = set(old), set(new)
    same = so & sn
    ro, rn = [r for r in old if r not in same], [r for r in new if r not in same]
    moved = {r for r in ro if any(near(r, x) for x in rn)}
    moved_new = {x for x in rn if any(near(r, x) for r in ro)}
    lost = [r for r in ro if r not in moved]
    gained = [r for r in rn if r not in moved_new]
    print('\t'.join(map(str, (case, len(old), len(new), len(same), len(moved), len(lost), len(gained),
                              med([r[9] for r in lost], '.0f'), med([r[8] for r in lost], '.1f'),
                              med([r[9] for r in gained], '.0f'), med([r[8] for r in gained], '.1f'),
                              folded(old), folded(new)))))
