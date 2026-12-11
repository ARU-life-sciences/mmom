# compare.py PROTO_SIDES RUN_DIR OLD_RUN_DIR: mmom's relative.tsv against the prototype's sides.tsv,
# and the classes with the relative line against the run without it
import sys, csv, collections
def rows(p):
    return list(csv.DictReader((l for l in open(p) if not l.startswith('#')), delimiter='\t'))
proto, run, old = sys.argv[1:4]
P = {r['event']: r for r in rows(proto)}
R = {r['event']: r for r in rows(run + '/relative.tsv')}
E = {r['event']: r for r in rows(run + '/events.tsv')}
O = {r['event']: r for r in rows(old + '/events.tsv')}
same_events = sum(1 for k in E if k in O and all(E[k][c] == O[k][c] for c in ('host_comp', 'host_seq', 'host_start', 'host_end', 'pieces')))
print(f'events: {len(E)} now, {len(O)} in the run without a relative, {same_events} identical in place and pieces')
for side in ('host_state', 'other_state'):
    both = [k for k in R if k in P]
    same = sum(R[k][side] == P[k][side] for k in both)
    print(f'{side}: {same} of {len(both)} the same as the prototype')
    c = collections.Counter((P[k][side], R[k][side]) for k in both if R[k][side] != P[k][side])
    print('   prototype -> mmom:', ', '.join(f'{a}->{b} {n}' for (a, b), n in c.most_common(8)))
def pcall(r):
    return r['call'] if r['call'] in ('-', 'older') else r['call']
same = sum(R[k]['call'] == P[k]['call'] for k in R if k in P)
print(f'call: {same} of {len(R)} the same as the prototype')
c = collections.Counter((P[k]['call'], R[k]['call']) for k in R if k in P and R[k]['call'] != P[k]['call'])
print('   prototype -> mmom:', ', '.join(f'{a}->{b} {n}' for (a, b), n in c.most_common(10)))
print('class changes with the relative line (old -> new):')
c = collections.Counter((O[k]['class'], E[k]['class']) for k in E if k in O and O[k]['class'] != E[k]['class'])
for (a, b), n in c.most_common(20):
    print(f'   {a} -> {b}: {n}')
