#!/usr/bin/env python3
"""Tallies run.sh's comparisons in OUT: per output file, the cases where it is the same, differs
or isn't deterministic; for each file that differs, its lines only in the old build's and only in
the new build's (as multisets, the provenance line left out); and each case's wall seconds and peak
memory, old (mean of its two runs) against new.

usage: summary.py OUT [CASE_PREFIX]
"""
import collections
import glob
import gzip
import os
import sys

out = sys.argv[1]
prefix = sys.argv[2] if len(sys.argv) > 2 else ''


def lines(path):
    if not os.path.isfile(path):
        return collections.Counter()
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt', errors='replace') as f:
        return collections.Counter(l for l in f if not l.startswith('#mm '))


status = collections.defaultdict(collections.Counter)
diffs = []
cases = 0
for p in sorted(glob.glob(os.path.join(out, prefix + '*.cmp.tsv'))):
    cases += 1
    for row in open(p):
        case, f, s = row.rstrip('\n').split('\t')
        status[f][s] += 1
        if s != 'same':
            a, b = lines(os.path.join(out, case, 'old', f)), lines(os.path.join(out, case, 'new', f))
            diffs.append((case, f, s, sum(a.values()), sum(b.values()), sum((a - b).values()), sum((b - a).values())))

print(f'{cases} cases')
print('file\tsame\tDIFF\tNONDET')
for f in sorted(status):
    c = status[f]
    print(f'{f}\t{c["same"]}\t{c["DIFF"]}\t{c["NONDET"]}')
print()
print('case\tfile\tstatus\told_lines\tnew_lines\tonly_old\tonly_new')
for d in diffs:
    print('\t'.join(map(str, d)))
print()
print('case\told_s\tnew_s\told_rss_gb\tnew_rss_gb')
for p in sorted(glob.glob(os.path.join(out, prefix + '*.time.tsv'))):
    t = collections.defaultdict(list)
    for row in list(open(p))[1:]:
        run, s, kb = row.split('\t')
        t['new' if run == 'new' else 'old'].append((float(s), int(kb)))
    if len(t['old']) == 2 and t['new']:
        o, n = t['old'], t['new'][0]
        print(f'{os.path.basename(p)[:-9]}\t{sum(x[0] for x in o) / 2:.0f}\t{n[0]:.0f}\t{max(x[1] for x in o) / 1e6:.2f}\t{n[1] / 1e6:.2f}')
