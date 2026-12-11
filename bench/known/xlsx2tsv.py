#!/usr/bin/env python3
"""xlsx2tsv.py BOOK.xlsx OUTPREFIX: each sheet to OUTPREFIX.<sheet>.tsv (stdlib only)."""
import sys, zipfile, re, xml.etree.ElementTree as ET
ns = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
      'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
z = zipfile.ZipFile(sys.argv[1]); out = sys.argv[2]
shared = []
if 'xl/sharedStrings.xml' in z.namelist():
    for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si', ns):
        shared.append(''.join(t.text or '' for t in si.iter('{%s}t' % ns['m'])))
wb = ET.fromstring(z.read('xl/workbook.xml'))
rels = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
target = {r.get('Id'): r.get('Target') for r in rels}
def col(ref):
    n = 0
    for ch in re.match(r'[A-Z]+', ref).group():
        n = n * 26 + ord(ch) - 64
    return n - 1
for sh in wb.find('m:sheets', ns):
    name = sh.get('name'); rid = sh.get('{%s}id' % ns['r'])
    t = target[rid]; path = t.lstrip('/') if t.startswith('/') else 'xl/' + t
    root = ET.fromstring(z.read(path))
    safe = re.sub(r'[^A-Za-z0-9_.-]+', '_', name)
    with open(f'{out}.{safe}.tsv', 'w') as w:
        for row in root.iter('{%s}row' % ns['m']):
            cells = {}
            for c in row.findall('m:c', ns):
                v = c.find('m:v', ns); typ = c.get('t')
                if typ == 'inlineStr':
                    val = ''.join(x.text or '' for x in c.iter('{%s}t' % ns['m']))
                elif v is None:
                    val = ''
                elif typ == 's':
                    val = shared[int(v.text)]
                else:
                    val = v.text
                cells[col(c.get('r'))] = val.replace('\t', ' ').replace('\n', ' ')
            if cells:
                w.write('\t'.join(cells.get(i, '') for i in range(max(cells) + 1)) + '\n')
    print(name, f'{out}.{safe}.tsv')
