"""Seventh geofence version (commit 9fe909f81b, 2026-11-15) on the same 2,128 pairs, and the manual corrections.

A. suppressed pairs per version, label looked up by binomial (the values of Online Resource 1, "Geofence versions");
B. the same with the label looked up by its full key in the 20260609 label file;
C. changes between the sixth and the seventh version; D. allow / block rules in geofence_fixes.csv.
Reads ../alien_pairs_country_species.csv and ../inputs; writes gf7_versions_out.json to the output directory.
  python gf7_versions.py [output_dir]      (default output_dir: ../rerun)
"""
import os, csv, json, collections, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pairs_io import load_pairs
INP = os.path.join(HERE, '..', 'inputs')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, '..', 'rerun')
os.makedirs(OUT, exist_ok=True)
V = os.path.join(INP, 'geofence') + os.sep
N = V
SN = os.path.join(INP, 'speciesnet') + os.sep
VERS = [('2025-08-30', V + 'geofence_release_19c249dbbd.json'), ('2025-12-08', V + 'geofence_release_c556b8137a.json'),
        ('2026-06-02', V + 'geofence_release_ed053d39d4.json'), ('2026-06-05', V + 'geofence_release_7032ec97a7.json'),
        ('2026-06-06', V + 'geofence_release_21488b54ee.json'), ('2026-11-05', V + 'geofence_release_f4e0c57dda.json'),
        ('2026-11-15', N + 'geofence_release_9fe909f81b.json')]
MAIN = '2026-06-06'; PREV = '2026-11-05'; NEW = '2026-11-15'


def geofenced(gmap, key, cc, admin1=None):
    # transcription of speciesnet geofence_utils.should_geofence_animal_classification
    if key not in gmap:
        return False
    al = gmap[key].get('allow')
    if al:
        if cc not in al:
            return True
        a1 = al[cc]
        if admin1 and a1 and admin1 not in a1:
            return True
    bl = gmap[key].get('block')
    if bl and cc in bl:
        b1 = bl[cc]
        if not b1:
            return True
        if admin1 and admin1 in b1:
            return True
    return False


pairs = load_pairs(); P = list(pairs.items())
print('pairs', len(P), 'species', len({k[1] for k in pairs}), 'countries', len({k[0] for k in pairs}))
geos = {tag: json.load(open(p, encoding='utf-8')) for tag, p in VERS}
tags = [t for t, _ in VERS]
for tag in tags:
    print(tag, 'entries', len(geos[tag]))
print('keys only in', PREV, sorted(set(geos[PREV]) - set(geos[NEW])))
print('keys only in', NEW, sorted(set(geos[NEW]) - set(geos[PREV])))
chg = sorted(k for k in set(geos[PREV]) & set(geos[NEW]) if geos[PREV][k] != geos[NEW][k])
print('entries with different rules', PREV, '->', NEW, ':', len(chg))
print('   by class;order:', collections.Counter(';'.join(k.split(';')[:2]) for k in chg).most_common())
print('   by rank:', collections.Counter(('species' if k.split(';')[4] else 'genus' if k.split(';')[3] else 'family' if k.split(';')[2] else 'order') for k in chg))

print('==== A. lookup by binomial (Online Resource 1, Geofence versions)')
binmaps = {}
for tag, g in geos.items():
    m = collections.defaultdict(list)
    for k in g:
        t = k.split(';')
        if len(t) == 5 and t[3] and t[4]:
            m[t[3] + ' ' + t[4]].append(k)
    binmaps[tag] = m
    print(tag, 'species-level entries', len(m), 'binomials with >1 key', {b: ks for b, ks in m.items() if len(ks) > 1})
blk = {}
res = {}
for tag in geos:
    blk[tag] = {}
    miss = []
    for (cc, b), e in P:
        ks = binmaps[tag].get(b)
        if not ks:
            miss.append(b); blk[tag][(cc, b)] = False
        else:
            blk[tag][(cc, b)] = geofenced(geos[tag], ks[0], cc)
    n = sum(blk[tag].values())
    res[tag] = dict(suppressed_binomial=n, share_binomial=round(100 * n / len(P), 2))
    print(tag, 'suppressed', n, 'of', len(P), '= %.2f%%' % (100 * n / len(P)), '| binomials of the pairs missing in this version:', dict(collections.Counter(miss)))
print('==== B. lookup by full key of the 20260609 label')
for tag in geos:
    n = sum(geofenced(geos[tag], e['key'], cc) for (cc, b), e in P)
    absent = sum(1 for (cc, b), e in P if e['key'] not in geos[tag])
    res[tag].update(suppressed_key=n, share_key=round(100 * n / len(P), 2), pairs_key_absent=absent)
    print(tag, 'suppressed', n, '= %.2f%%' % (100 * n / len(P)), '| pairs whose key is absent from this file:', absent)
print('agreement of A and B for', NEW, ':', sum(1 for (cc, b), e in P if blk[NEW][(cc, b)] == geofenced(geos[NEW], e['key'], cc)), 'of', len(P))
print('check: flags stored in the pair table == recomputed for', MAIN, ':', all(e['blocked'][MAIN] == blk[MAIN][k] for k, e in P))

print('==== C. changes', PREV, '->', NEW)
na = sorted(k for k in blk[PREV] if blk[PREV][k] and not blk[NEW][k])
nb = sorted(k for k in blk[PREV] if not blk[PREV][k] and blk[NEW][k])
print('newly allowed', len(na), na)
print('newly suppressed', len(nb))
print('   by species:', collections.Counter(b for _, b in nb).most_common())
print('   by country:', collections.Counter(c for c, _ in nb).most_common())
print('   list:', nb)
print('also', MAIN, '->', NEW, ': newly allowed', sum(1 for k in blk[MAIN] if blk[MAIN][k] and not blk[NEW][k]), 'newly suppressed', sum(1 for k in blk[MAIN] if not blk[MAIN][k] and blk[NEW][k]))
FOCUS = ['procyon lotor', 'ondatra zibethicus', 'myocastor coypus', 'neovison vison', 'nyctereutes procyonoides']
for s in FOCUS:
    for tag in (MAIN, PREV, NEW):
        al = sorted(cc for (cc, b) in pairs if b == s and not blk[tag][(cc, b)])
        tot = sum(1 for (cc, b) in pairs if b == s)
        print(s, tag, 'pairs', tot, 'suppressed', tot - len(al), 'allowed in', al)
    k = binmaps[NEW][s][0]
    print('   entry identical', PREV, '==', NEW, ':', geos[PREV].get(binmaps[PREV][s][0]) == geos[NEW].get(k))
for c in ['BEL', 'JPN', 'LUX', 'USA', 'CAN', 'AUS', 'NZL', 'GBR', 'DEU', 'FRA', 'ZAF', 'BRA', 'MEX']:
    row = []
    for tag in (MAIN, PREV, NEW):
        n = sum(1 for (cc, b) in pairs if cc == c); s_ = sum(blk[tag][(cc, b)] for (cc, b) in pairs if cc == c)
        row.append('%s %d/%d' % (tag, s_, n))
    print(c, 'suppressed/pairs:', ' | '.join(row), '| changed pairs:', [(b, 'now suppressed' if blk[NEW][(cc, b)] else 'now allowed') for (cc, b) in pairs if cc == c and blk[PREV][(cc, b)] != blk[NEW][(cc, b)]])
print('raccoon in LUX suppressed:', {tag: blk[tag][('LUX', 'procyon lotor')] for tag in tags})
rk = binmaps[NEW]['procyon lotor'][0]
print('raccoon allow list', NEW, ':', sorted((geos[NEW][rk].get('allow') or {}).keys()), 'block:', sorted((geos[NEW][rk].get('block') or {}).keys()))
for name, k in (('procyonidae', 'mammalia;carnivora;procyonidae;;'), ('procyon genus', 'mammalia;carnivora;procyonidae;procyon;')):
    print('  ', name, 'in LUX suppressed:', {tag: geofenced(geos[tag], k, 'LUX') for tag in (MAIN, PREV, NEW)})

# statements of the main text recomputed on the new version
bysp = collections.defaultdict(lambda: [0, 0]); bycc = collections.defaultdict(lambda: [0, 0])
for (cc, b), e in P:
    bysp[b][blk[NEW][(cc, b)]] += 1; bycc[cc][blk[NEW][(cc, b)]] += 1
ge5 = {k: v for k, v in bycc.items() if sum(v) >= 5}
print('NEW: species suppressed in every country', sum(1 for a, c in bysp.values() if c and not a), 'of', len(bysp), '| countries >=5 pairs', len(ge5), 'suppressed>allowed', sum(1 for a, c in ge5.values() if c > a))
print('NEW: mammals', sum(blk[NEW][k] for k, e in P if e['key'].startswith('mammalia')), '/', sum(1 for k, e in P if e['key'].startswith('mammalia')), 'birds', sum(blk[NEW][k] for k, e in P if e['key'].startswith('aves')), '/', sum(1 for k, e in P if e['key'].startswith('aves')))
fam = 0
for (cc, b), e in P:
    if blk[NEW][(cc, b)]:
        t = binmaps[NEW][b][0].split(';')
        fk = ';'.join(t[:3] + ['', ''])
        if fk in geos[NEW] and geofenced(geos[NEW], fk, cc):
            fam += 1
print('NEW: suppressed pairs whose family is also not allowed:', fam, '(main text: 161 of 1,244 for', MAIN, ')')

print('==== D. manual fixes: allow rules, old file (fetched 2026-11-09) and new file (9fe909f81b)')
out_fix = {}
for name, path in (('fixes_main_20261109', V + 'geofence_fixes_main_20261109.csv'), ('fixes_9fe909f81b', N + 'geofence_fixes_9fe909f81b.csv')):
    fx = []
    for line in open(path, encoding='utf-8'):
        s = line.strip()
        if not s or s.startswith('#') or s.startswith('species,rule'):
            continue
        fx.append([x.strip() for x in s.split(',')])
    al = [x for x in fx if x[1] == 'allow']; bl = [x for x in fx if x[1] == 'block']
    bylab = collections.defaultdict(list)
    for x in al:
        bylab[x[0]].append((x[2], x[3]))
    few = {k: v for k, v in bylab.items() if len({c for c, _ in v}) <= 100}
    cnt = collections.Counter(c for v in few.values() for c, _ in v)
    print(name, 'rule lines', len(fx), 'allow', len(al), 'block', len(bl), '| allow lines excluding labels allowed in >100 countries:', sum(len(v) for v in few.values()), cnt.most_common())
    print('    labels allowed in >100 countries:', [k for k, v in bylab.items() if len({c for c, _ in v}) > 100])
    print('    allow rules for countries other than USA/CAN:', [(k, c, s) for k, v in few.items() for c, s in v if c not in ('USA', 'CAN')])
    print('    block rules by rank of label:', collections.Counter(('species' if x[0].split(';')[4] else 'genus' if x[0].split(';')[3] else 'family' if x[0].split(';')[2] else 'order') for x in bl))
    out_fix[name] = dict(lines=len(fx), allow=len(al), block=len(bl), allow_excl_global=sum(len(v) for v in few.values()), by_country=dict(cnt))
    last = fx
old = {tuple(x) for x in [l for l in []]}
def load(path):
    r = []
    for line in open(path, encoding='utf-8'):
        s = line.strip()
        if not s or s.startswith('#') or s.startswith('species,rule'):
            continue
        r.append(tuple(x.strip() for x in s.split(',')))
    return r
o = load(V + 'geofence_fixes_main_20261109.csv'); n_ = load(N + 'geofence_fixes_9fe909f81b.csv')
add = [x for x in n_ if x not in set(o)]; rem = [x for x in o if x not in set(n_)]
print('fix rules added in new file:', len(add), collections.Counter((x[0], x[1]) for x in add).most_common(), '| removed:', len(rem))
print('   added rules, countries NOT blocked for diprotodontia (i.e. kept):', sorted({c for e in geos[NEW].values() for r in ('allow', 'block') for c in (e.get(r) or {})} - {x[2] for x in add if x[0] == 'mammalia;diprotodontia;;;'}))

json.dump(dict(versions=res, newly_allowed=na, newly_suppressed=nb, fixes=out_fix,
               by_country_new={cc: dict(allowed=a, blocked=c) for cc, (a, c) in sorted(bycc.items())}),
          open(os.path.join(OUT, 'gf7_versions_out.json'), 'w'), indent=1)
