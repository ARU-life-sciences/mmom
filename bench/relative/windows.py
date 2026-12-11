# Windows of W bases around every nuclear transfer event of an mmom run (homology left out),
# merged, as BED named SEQ__START so that alignments of them can be put back on the genome.
# Usage: windows.py RUN_DIR [W] > windows.bed
import sys
run, W = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20000
def rows(p):
    r = [l.rstrip('\n').split('\t') for l in open(p) if not l.startswith('#')]
    return [dict(zip(r[0], x)) for x in r[1:]]
lens = {r['seq']: int(r['length']) for r in rows(f'{run}/compartments.tsv') if r['compartment'] == 'nuclear'}
w = sorted((e['host_seq'], max(0, int(e['host_start']) - W), min(lens[e['host_seq']], int(e['host_end']) + W))
           for e in rows(f'{run}/events.tsv') if e['host_comp'] == 'nuclear' and e['class'] != 'homology')
out = []
for c, s, e in w:
    if out and out[-1][0] == c and s <= out[-1][2]: out[-1][2] = max(out[-1][2], e)
    else: out.append([c, s, e])
for c, s, e in out: print(f'{c}\t{s}\t{e}\t{c}__{s}')
