# Both sides of every event of an mmom run (genome A) against a relative B, from whole-genome
# alignments of A to B (FastGA PAFs, any number; query names may be windows SEQ__OFFSET). For each
# side (the host stretch, and the other side's largest piece) the site's state in B:
#   filled / empty / diverged / unclear / one / none, as synteny.py, then a call:
#   host empty, other filled  -> the host received it after the split: other>host
#   host filled, other empty  -> the other received it: host>other
#   both filled               -> older than the split
# Usage: sides.py RUN_DIR PAF... > sides.tsv  (run.sh makes the PAFs)
import sys, gzip, collections, bisect, re
run, pafs = sys.argv[1], sys.argv[2:]
W, G, F = 20000, 100, 500
def rows(p):
    r = [l.rstrip('\n').split('\t') for l in open(p) if not l.startswith('#')]
    return [dict(zip(r[0], x)) for x in r[1:]]
by = collections.defaultdict(list)
for paf in pafs:
    with (gzip.open(paf, 'rt') if paf.endswith('.gz') else open(paf)) as f:
        for l in f:
            x = l.split('\t'); q, off = x[0], 0
            if '__' in q: q, off = q.rsplit('__', 1); off = int(off)
            by[q].append((int(x[2]) + off, int(x[3]) + off, x[4], x[5], int(x[7]), int(x[8])))
for v in by.values(): v.sort()
def bpos(a, x):
    f = (x - a[0]) / max(1, a[1] - a[0])
    return a[4] + f * (a[5] - a[4]) if a[2] == '+' else a[5] - f * (a[5] - a[4])
def state(seq, s, t):
    span = t - s; v = by.get(seq, [])
    i0 = bisect.bisect_left(v, (s - 3_000_000,))
    near = [a for a in v[i0:] if a[0] < t + W and a[1] > s - W]
    L = [a for a in near if a[0] <= s - F and a[1] >= s - W]
    R = [a for a in near if a[1] >= t + F and a[0] <= t + W]
    best = None
    for l in L:
        for r in R:
            if l[3] != r[3] or l[2] != r[2]: continue
            d = 1 if l[2] == '+' else -1
            la, ra = min(l[1], s), max(r[0], t)
            bl = bpos(l, la) + d * (s - la); br = bpos(r, ra) - d * (ra - t)
            gap = d * (br - bl)
            if not -1000 <= gap <= span + W: continue
            key = ((s - la) + (ra - t), -min(l[1] - l[0], r[1] - r[0]))
            if best is None or key < best[0]: best = (key, l, bl, br, gap)
    if best is None: return 'one' if L or R else 'none'
    _, l, bl, br, gap = best
    lo, hi = min(bl, br) - 1000, max(bl, br) + 1000
    iv = sorted((max(a[0], s), min(a[1], t)) for a in near if a[3] == l[3] and a[2] == l[2] and a[0] < t and a[1] > s and a[4] < hi and a[5] > lo)
    cov, end = 0, s
    for x, y in iv:
        x = max(x, end)
        if y > x: cov += y - x; end = y
    if cov >= 0.5 * span: return 'filled'
    if gap <= G + span / 10 and cov <= 0.2 * span: return 'empty'
    return 'diverged' if gap >= 0.5 * span else 'unclear'
piece = re.compile(r'(\w+):(.+):(\d+)-(\d+):([+-])')
print('event\thost\tother\tclass\tprobable\tdivergence\tspan\tcopy_of\thost_state\tother_state\tcall')
for e in rows(run + '/events.tsv'):
    if e['class'] == 'homology': continue
    s, t = int(e['host_start']), int(e['host_end'])
    hs = state(e['host_seq'], s, t)
    ps = [piece.match(p).groups() for p in e['pieces'].split(';')]
    comp, seq, a, b, _ = max(ps, key=lambda p: int(p[3]) - int(p[2]))
    os_ = state(seq, int(a), int(b)) if int(b) > int(a) else 'none'  # 0-based; wrapped ends left out
    call = {('empty', 'filled'): f"{comp}>{e['host_comp']}", ('filled', 'empty'): f"{e['host_comp']}>{comp}", ('filled', 'filled'): 'older'}.get((hs, os_), '-')
    print('\t'.join((e['event'], e['host_comp'], comp, e['class'], e.get('probable', '-'), e['divergence'], str(t - s), e['copy_of'], hs, os_, call)))
