# Host-site states of an mmom run's nuclear events in a relative under mmom's rule of 2026-12-10
# (old) and candidates, from run.sh's window PAF, beside mmom's own state (REL_RUN/relative.tsv):
#   nocap  anchors not cut to the 64 nearest a side;
#   raw    nocap, and a pair kept when its anchors (not the site's projected edges) are in order:
#          the relative may lack flank as well as the insert;
#   room   empty also when the edges lie under half the site's length apart (mmom's rule since,
#          less its 16-mer guard, which gaps.py checks);
#   all    raw and room.
# The last columns are the room rule's anchors: the relative's sequence and the site's edges there.
# Usage: rules.py PLAIN_RUN REL_RUN windows.paf.gz > states.tsv
import sys, gzip, bisect, collections
run, rel, paf = sys.argv[1:4]
W, ANCHOR, JOIN, CAP = 20000, 500, 100, 64
def rows(p):
    r = [l.rstrip('\n').split('\t') for l in open(p) if not l.startswith('#')]
    return [dict(zip(r[0], x)) for x in r[1:]]
by = collections.defaultdict(list)
with gzip.open(paf, 'rt') as f:
    for l in f:
        x = l.rstrip('\n').split('\t'); q, off = x[0].rsplit('__', 1); off = int(off)
        dv = next((float(t[5:]) for t in x[12:] if t.startswith('dv:f:')), 0.0)
        by[q].append((int(x[2]) + off, int(x[3]) + off, x[4] == '-', x[5], int(x[7]), int(x[8]), dv))
for v in by.values(): v.sort()
def bpos(a, x):
    f = (x - a[0]) / max(1, a[1] - a[0]); w = a[5] - a[4]
    return a[5] - f * w if a[2] else a[4] + f * w
def state(seq, s, t, cap=True, raw_lower=False, room=False):
    span = t - s; v = by.get(seq, [])
    i0 = bisect.bisect_left(v, (s - W - 3_000_000,))
    near = [a for a in v[i0:] if a[0] < t + W and a[1] + W > s]
    L = [a for a in near if a[0] + ANCHOR <= s and a[1] + W >= s]
    R = [a for a in near if a[1] >= t + ANCHOR and a[0] <= t + W]
    L.sort(key=lambda a: (s - min(a[1], s), -(a[1] - a[0]))); R.sort(key=lambda a: (max(a[0], t) - t, -(a[1] - a[0])))
    if cap: L, R = L[:CAP], R[:CAP]
    best = None
    for l in L:
        for r in R:
            if l[3] != r[3] or l[2] != r[2]: continue
            d = -1 if l[2] else 1
            la, ra = min(l[1], s), max(r[0], t)
            raw = d * (bpos(r, ra) - bpos(l, la))
            bl = bpos(l, la) + d * (s - la); br = bpos(r, ra) - d * (ra - t)
            gap = d * (br - bl)
            if (raw if raw_lower else gap) < -1000 or gap > span + W: continue
            key = ((s - la) + (ra - t), -min(l[1] - l[0], r[1] - r[0]))
            if best is None or key < best[0]: best = (key, l, bl, br, gap, raw, s - la, ra - t)
    if best is None: return ('one' if L or R else 'none'), None
    _, l, bl, br, gap, raw, dl, dr = best
    lo, hi = min(bl, br) - 1000, max(bl, br) + 1000
    iv = sorted((max(a[0], s), min(a[1], t)) for a in near if a[3] == l[3] and a[2] == l[2] and a[0] < t and a[1] > s and a[4] < hi and a[5] > lo)
    cov, end = 0, s
    for x, y in iv:
        x = max(x, end)
        if y > x: cov += y - x; end = y
    if 2 * cov >= span: st = 'filled'
    elif 5 * cov <= span and (gap <= JOIN + span // 10 or (room and gap * 2 < span)): st = 'empty'
    elif gap >= span / 2: st = 'diverged'
    else: st = 'unclear'
    d = -1 if l[2] else 1
    return st, dict(tseq=l[3], strand='-' if l[2] else '+', b_from=round(min(bl, br) if gap > 0 else bl), b_to=round(max(bl, br) if gap > 0 else bl), gap=round(gap), raw=round(raw), cov=cov, dl=dl, dr=dr, dv=round((l[6]), 4))
mm = {r['event']: r['host_state'] for r in rows(f'{rel}/relative.tsv')}
cols = ['event', 'class', 'identity', 'divergence', 'span', 'copy_of', 'mmom', 'old', 'nocap', 'raw', 'room', 'all', 'tseq', 'strand', 'b_from', 'b_to', 'gap', 'raw_bp', 'cov', 'dl', 'dr']
print('\t'.join(cols))
for e in rows(f'{run}/events.tsv'):
    if e['host_comp'] != 'nuclear' or e['event'] not in mm: continue
    q, s, t = e['host_seq'], int(e['host_start']), int(e['host_end'])
    old, _ = state(q, s, t)
    nocap, _ = state(q, s, t, cap=False)
    raw, _ = state(q, s, t, cap=False, raw_lower=True)
    room, info = state(q, s, t, room=True)
    al, _ = state(q, s, t, cap=False, raw_lower=True, room=True)
    info = info or {}
    out = [e['event'], e['class'], e['identity'], e['divergence'], str(t - s), e['copy_of'], mm[e['event']], old, nocap, raw, room, al]
    out += [str(info.get(k, '-')) for k in ('tseq', 'strand', 'b_from', 'b_to', 'gap', 'raw', 'cov', 'dl', 'dr')]
    print('\t'.join(out))
