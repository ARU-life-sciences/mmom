# Tables from sides.tsv: calls by class (calls.tsv) and the share of empty nuclear sites by the
# events' divergence (split.tsv), the latter for single-copy events (copy_of '-').
# Usage: results.py sides.tsv OUT_PREFIX
import sys, collections
r = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]; h = r[0]; r = [dict(zip(h, x)) for x in r[1:]]
out = sys.argv[2]
lab = lambda x: f"unresolved (probable {x['probable']})" if x['probable'] != '-' else x['class']
by = collections.defaultdict(list)
for x in r:
    by[(lab(x), x['host'], x['other'])].append(x)
with open(out + 'calls.tsv', 'w') as f:
    f.write('class\thost\tother\tevents\tother_to_host\thost_to_other\tolder\tno_call\n')
    for (c, hst, oth), v in sorted(by.items(), key=lambda kv: -len(kv[1])):
        n = collections.Counter(x['call'] for x in v)
        f.write(f"{c}\t{hst}\t{oth}\t{len(v)}\t{n[f'{oth}>{hst}']}\t{n[f'{hst}>{oth}']}\t{n['older']}\t{n['-']}\n")
x = [(float(e['divergence']), e['host_state']) for e in r if e['host'] == 'nuclear' and e['host_state'] in ('empty', 'filled') and e['divergence'] != '-' and e['copy_of'] == '-']
bins = [0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3, None]
with open(out + 'split.tsv', 'w') as f:
    f.write('divergence_from\tdivergence_to\tevents\tempty\tfilled\tempty_share\n')
    for a, b in zip(bins, bins[1:]):
        v = [s for d, s in x if a <= d and (b is None or d < b)]
        if v: f.write(f"{a}\t{'-' if b is None else b}\t{len(v)}\t{v.count('empty')}\t{v.count('filled')}\t{v.count('empty') / len(v):.2f}\n")
