"""Effect of the Diprotodontia block (commit 9fe909f81b) on the rank to which suppressed pairs roll up.
Prints only.   python gf7_extra.py
"""
import os, json, collections, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pairs_io import load_pairs
INP = os.path.join(HERE, '..', 'inputs')
V = os.path.join(INP, 'geofence') + os.sep
N = V
SN = os.path.join(INP, 'speciesnet') + os.sep
gm = json.load(open(V + 'geofence_release_21488b54ee.json', encoding='utf-8'))
g6 = json.load(open(V + 'geofence_release_f4e0c57dda.json', encoding='utf-8'))
g7 = json.load(open(N + 'geofence_release_9fe909f81b.json', encoding='utf-8'))
P = list(load_pairs().items())


def gf(g, key, cc):
    if key not in g:
        return False
    al = g[key].get('allow')
    if al and cc not in al:
        return True
    bl = g[key].get('block')
    if bl and cc in bl and not bl[cc]:
        return True
    return False


for name, g in (('2026-06-06', gm), ('2026-11-05', g6), ('2026-11-15', g7)):
    sup = [(k, e) for k, e in P if gf(g, e['key'], k[0])]
    fam = [(k, e) for k, e in sup if (';'.join(e['key'].split(';')[:3] + ['', ''])) in g and gf(g, ';'.join(e['key'].split(';')[:3] + ['', '']), k[0])]
    first = collections.Counter()
    for k, e in sup:
        t = e['key'].split(';')
        for lvl, kk in (('family', ';'.join(t[:3] + ['', ''])), ('order', ';'.join(t[:2] + ['', '', ''])), ('class', t[0] + ';;;;')):
            if not gf(g, kk, k[0]):
                first[lvl] += 1; break
        else:
            first['kingdom'] += 1
    print(name, 'suppressed', len(sup), '| family also not allowed', len(fam), '| first allowed level', dict(first))
    d = 'mammalia;diprotodontia;;;'
    print('   diprotodontia order: block countries', len((g[d].get('block') or {})), 'allow countries', len((g[d].get('allow') or {})),
          '| suppressed in NZL', gf(g, d, 'NZL'), 'PNG', gf(g, d, 'PNG'), 'IDN', gf(g, d, 'IDN'), 'AUS', gf(g, d, 'AUS'), 'GBR', gf(g, d, 'GBR'))
    for s in ('mammalia;diprotodontia;phalangeridae;trichosurus;vulpecula', 'mammalia;diprotodontia;phalangeridae;;', 'mammalia;diprotodontia;macropodidae;;',
              'mammalia;diprotodontia;macropodidae;macropus;eugenii', 'mammalia;diprotodontia;macropodidae;macropus;parma', 'mammalia;diprotodontia;macropodidae;macropus;rufogriseus',
              'mammalia;didelphimorphia;;;'):
        print('   ', s, 'in map', s in g, '| suppressed NZL', gf(g, s, 'NZL'), 'GBR', gf(g, s, 'GBR'), 'AUS', gf(g, s, 'AUS'),
              '| allow n', len((g.get(s, {}).get('allow') or {})), 'block n', len((g.get(s, {}).get('block') or {})))
dip = sorted((k, e['key']) for k, e in P if ';diprotodontia;' in e['key'])
print('diprotodontia pairs in the audit:', len(dip))
for k, key in dip:
    print('   ', k, 'suppressed 06-06/11-05/11-15:', gf(gm, key, k[0]), gf(g6, key, k[0]), gf(g7, key, k[0]))
sp7 = [k for k in g7 if k.startswith('mammalia;diprotodontia;') and k.split(';')[4]]
print('diprotodontia species entries', len(sp7), '| allowed in PNG (06-06 / 11-15):', sum(not gf(gm, k, 'PNG') for k in sp7), sum(not gf(g7, k, 'PNG') for k in sp7),
      '| IDN:', sum(not gf(gm, k, 'IDN') for k in sp7), sum(not gf(g7, k, 'IDN') for k in sp7), '| NZL:', sum(not gf(gm, k, 'NZL') for k in sp7), sum(not gf(g7, k, 'NZL') for k in sp7),
      '| AUS:', sum(not gf(gm, k, 'AUS') for k in sp7), sum(not gf(g7, k, 'AUS') for k in sp7))
