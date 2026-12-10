# same.py ADDED_DIR SCANNED_DIR: are mmom relative's tables those of scan --relative?
# Leaves out the provenance line (#mm ...), and the seconds column the older relatives.tsv had.
import sys, os
a, b = sys.argv[1:3]
def lines(p, drop_seconds=False):
    out = []
    for l in open(p):
        if l.startswith('#mm '):
            continue
        f = l.rstrip('\n').split('\t')
        if drop_seconds:  # the last column of every line
            f = f[:-1]
        out.append('\t'.join(f))
    return out
names = sorted(set(os.listdir(a)) | set(os.listdir(b)))
same = 0
for n in names:
    if n == 'state.tsv':
        continue
    if not (os.path.exists(f'{a}/{n}') and os.path.exists(f'{b}/{n}')):
        print(f'{n}: only in {"added" if os.path.exists(f"{a}/{n}") else "scanned"}'); continue
    x, y = lines(f'{a}/{n}'), lines(f'{b}/{n}', n == 'relatives.tsv')
    if x == y:
        same += 1
    else:
        d = next((i for i, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
        print(f'{n}: differs from line {d + 1} ({len(x)} vs {len(y)} lines)')
print(f'{same} tables the same')
