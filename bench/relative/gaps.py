# What a relative has between a site's edges, where rules.py's room rule would empty the site
# (every such site) and where the site is diverged (up to 40, at random): N bases, how much of it
# BLAST matches to A's insert and to the relative's organelles (dc-megablast, e <= 1e-5), and the
# distinct 16-mers (either strand) it shares with the insert, which mmom's guard counts.
#   gaps.py pick DIR PLAIN_RUN   DIR/states.tsv (rules.py) -> DIR/check.tsv, b.bed, a.bed
#   then: mmft extract -N -b DIR/b.bed B.fa.gz > DIR/b.fa; mmft extract -N -b DIR/a.bed A.fa.gz > DIR/a.fa
#         B's organelles (headers' organelle: label) into DIR/borg.fa
#   gaps.py what DIR > what.tsv   (blastn on PATH)
import sys, csv, random, subprocess, collections
mode, d = sys.argv[1:3]
def rows(p): return list(csv.DictReader((l for l in open(p) if not l.startswith('#')), delimiter='\t'))
if mode == 'pick':
    random.seed(1)
    R = [r for r in csv.DictReader(open(f'{d}/states.tsv'), delimiter='\t') if r['copy_of'] == '-']
    ev = {r['event']: r for r in rows(f'{sys.argv[3]}/events.tsv')}
    moved = [r for r in R if r['old'] == 'unclear' and r['room'] == 'empty']
    div = [r for r in R if r['old'] == 'diverged' and int(r['gap']) <= 30000]
    random.shuffle(div)
    with open(f'{d}/check.tsv', 'w') as f, open(f'{d}/b.bed', 'w') as bb, open(f'{d}/a.bed', 'w') as ab:
        f.write('event\tkind\tdivergence\tspan\tgap\n')
        for kind, X in (('room', moved), ('diverged', div[:40])):
            for r in X:
                e = ev[r['event']]
                f.write(f"{r['event']}\t{kind}\t{r['divergence']}\t{r['span']}\t{r['gap']}\n")
                bb.write(f"{r['tseq']}\t{max(0, int(r['b_from']))}\t{int(r['b_to'])}\t{r['event']}\n")
                ab.write(f"{e['host_seq']}\t{e['host_start']}\t{e['host_end']}\t{r['event']}\n")
    sys.exit()
def fasta(p):
    out, name = {}, None
    for l in open(p):
        if l.startswith('>'): name = l[1:].split()[0]; out[name] = []
        else: out[name].append(l.strip().upper())
    return {k: ''.join(v) for k, v in out.items()}
comp = str.maketrans('ACGT', 'TGCA')
def kmers(s, k=16):
    return {min(s[i:i + k], s[i:i + k].translate(comp)[::-1]) for i in range(len(s) - k + 1) if set(s[i:i + k]) <= set('ACGT')}
a, b = fasta(f'{d}/a.fa'), fasta(f'{d}/b.fa')
def cover(subject, same):
    r = subprocess.run(['blastn', '-task', 'dc-megablast', '-query', f'{d}/b.fa', '-subject', subject, '-evalue', '1e-5',
                        '-outfmt', '6 qseqid sseqid qstart qend pident'], capture_output=True, text=True, check=True).stdout
    iv = collections.defaultdict(list)
    for l in r.splitlines():
        q, s, x, y, pid = l.split('\t')
        if not same or q == s: iv[q].append((int(x) - 1, int(y), float(pid)))
    out = {}
    for q, v in iv.items():
        v.sort(); n, end, best = 0, 0, 0.0
        for x, y, p in v:
            x = max(x, end)
            if y > x: n += y - x; end = y
            best = max(best, p)
        out[q] = (n, best)
    return out
ins, org = cover(f'{d}/a.fa', True), cover(f'{d}/borg.fa', False)
print('event\tkind\tdivergence\tspan\tgap\tb_len\tN\tinsert_bp\tinsert_pid\torganelle_bp\torganelle_pid\tshared16')
for r in csv.DictReader(open(f'{d}/check.tsv'), delimiter='\t'):
    e = r['event']; s = b.get(e, '')
    i, o = ins.get(e, (0, 0)), org.get(e, (0, 0))
    print('\t'.join([e, r['kind'], r['divergence'], r['span'], r['gap'], str(len(s)), str(s.count('N')), str(i[0]), f'{i[1]:.1f}',
                     str(o[0]), f'{o[1]:.1f}', str(len(kmers(s) & kmers(a.get(e, ''))))]))
