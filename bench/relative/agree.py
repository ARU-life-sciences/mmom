# agree.py RUN_DIR OLD_RUN_DIR: the relative's calls against the direction the other lines gave;
# and the share of empty nuclear sites by the events' divergence
import sys, csv, collections
def rows(p):
    return list(csv.DictReader((l for l in open(p) if not l.startswith('#')), delimiter='\t'))
run, old = sys.argv[1:3]
R = {r['event']: r for r in rows(run + '/relative.tsv')}
E = {r['event']: r for r in rows(run + '/events.tsv')}
O = {r['event']: r for r in rows(old + '/events.tsv')}
agree = collections.Counter()
for k, r in R.items():
    c = r['call']
    if '>' not in c:
        continue
    d, rcp = c.split('>')
    o = O[k]
    if o['donor'] in ('-', ''):
        agree['no direction before', o['class'].split(' ')[0]] += 1
    elif (o['donor'], o['recipient']) == (d, rcp):
        agree['agrees', o['class']] += 1
    else:
        agree['disagrees', f"{o['class']} ({o['donor']}>{o['recipient']}) vs {c}; now {E[k]['class']} {E[k]['grade']}"] += 1
for (a, b), n in sorted(agree.items()):
    print(f'{a:20} {b:60} {n}')
print('grade changes:', collections.Counter((O[k]['grade'], E[k]['grade']) for k in E if O[k]['grade'] != E[k]['grade']).most_common(8))
bins = [0, .005, .01, .02, .03, .05, .075, .1, .15, .2, .3, 9]
x = collections.defaultdict(collections.Counter)
for k, r in R.items():
    e = E[k]
    if e['host_comp'] != 'nuclear' or e['copy_of'] != '-' or r['host_state'] not in ('empty', 'filled') or r['divergence'] == '-':
        continue
    if r['call'] == f"nuclear>{r['other_comp']}" or e['donor'] == 'nuclear':
        continue
    d = float(r['divergence'])
    b = max(i for i in range(len(bins) - 1) if d >= bins[i])
    x[b][r['host_state']] += 1
print('divergence\tempty\tfilled\tempty_share')
for b in sorted(x):
    em, fi = x[b]['empty'], x[b]['filled']
    print(f'{bins[b]}-{bins[b+1]}\t{em}\t{fi}\t{em/(em+fi):.2f}')
