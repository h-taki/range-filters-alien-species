"""Independent rebuild of the GRIIS x geofence audit, written separately from audit/scripts/bpc_griis_geofence_v2.py
(its own transcription of the geofence rule of speciesnet 5.0.6, labels looked up by their full key, and checks of
duplicates, synonyms, hybrids and state-level rules). Reads ../audit/inputs; prints, and writes audit_rebuild_out.json
(pairs by country and by species) to the output directory.
  python audit_rebuild.py [output_dir]      (default output_dir: ./rerun)
"""
import os, csv, json, collections, sys
HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, '..', 'audit', 'inputs')
G = os.path.join(INP, 'griis') + os.sep
GB = os.path.join(INP, 'gbif') + os.sep
V = os.path.join(INP, 'geofence') + os.sep
SN = os.path.join(INP, 'speciesnet') + os.sep
OUTD = (os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, 'rerun')) + os.sep
os.makedirs(OUTD, exist_ok=True)
VERS = [('2025-08-30', '19c249dbbd'), ('2025-12-08', 'c556b8137a'), ('2026-06-02', 'ed053d39d4'), ('2026-06-05', '7032ec97a7'),
        ('2026-06-06', '21488b54ee'), ('2026-11-05', 'f4e0c57dda')]
MAIN = '2026-06-06'


def geofenced(gmap, key, cc, admin1=None):
    # transcription of speciesnet 5.0.6 geofence_utils.should_geofence_animal_classification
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


labels = []
for line in open(SN + 'always_crop_99710272_22x8_v12_epoch_00148.labels.20260609.txt', encoding='utf-8'):
    labels.append(line.rstrip('\n').split(';'))
print('labels', len(labels), 'field counts', collections.Counter(len(t) for t in labels))
print('rank counts all:', collections.Counter(('species' if t[5] else 'genus' if t[4] else 'family' if t[3] else 'order' if t[2] else 'class' if t[1] else 'other') for t in labels))
sp = [t for t in labels if t[1] in ('mammalia', 'aves') and t[4] and t[5]]
print('mammal/bird species labels', len(sp), collections.Counter(t[1] for t in sp))
bin2key = collections.defaultdict(list)
for t in sp:
    bin2key[t[4] + ' ' + t[5]].append(';'.join(t[1:6]))
print('binomials with >1 key', {k: v for k, v in bin2key.items() if len(v) > 1})
print('species epithet with spaces', [t[4] + ' ' + t[5] for t in sp if ' ' in t[5]][:20])

geos = {tag: json.load(open(V + 'geofence_release_%s.json' % h, encoding='utf-8')) for tag, h in VERS}
gm = geos[MAIN]
# commit 21488b54ee is byte-identical to the geofence_release.20260609.json shipped with the model (md5 6186687b085707c5f75aa8cbb653a4d9)
print('main geofence entries', len(gm))
for tag in geos:
    print(tag, 'entries', len(geos[tag]), 'sp labels absent', sum(1 for t in sp if ';'.join(t[1:6]) not in geos[tag]))
print('06-06 == 11-05 ?', geos['2026-06-06'] == geos['2026-11-05'], ' 12-08 == 06-02 ?', geos['2025-12-08'] == geos['2026-06-02'])

cache = {}
errs = 0
for l in open(GB + 'gbif_match_cache.jsonl', encoding='utf-8'):
    d = json.loads(l)
    if 'error' in d:
        errs += 1
        continue
    cache[d['name']] = d
print('cache names', len(cache), 'error lines', errs)
print('matchType', collections.Counter(d['matchType'] for d in cache.values()), 'rank', collections.Counter(d['rank'] for d in cache.values()), 'status', collections.Counter(d['status'] for d in cache.values()))


def ok(d):
    return d and d.get('matchType') in ('EXACT', 'FUZZY') and d.get('rank') == 'SPECIES' and d.get('accepted')


acc2sn = collections.defaultdict(list)
sn_un = []
for t in sp:
    n = t[4][:1].upper() + t[4][1:] + ' ' + t[5]
    d = cache.get(n)
    if ok(d):
        acc2sn[d['accepted']].append(t)
    else:
        sn_un.append((n, d and (d['matchType'], d['rank'], d['status'])))
print('SN labels not usable via GBIF', len(sn_un), sn_un)
coll = {k: [x[4] + ' ' + x[5] for x in v] for k, v in acc2sn.items() if len(v) > 1}
print('accepted keys shared by >1 SN label', len(coll), coll)
print('FUZZY', [(d['name'], d['species'], d['status']) for d in cache.values() if d['matchType'] == 'FUZZY'])

rows = [r for r in csv.DictReader(open(G + 'griis_country_compendium_v1_0.csv', encoding='utf-8'))
        if r['class'] in ('Mammalia', 'Aves') and r['taxonRank'] == 'SPECIES' and r['occurrenceStatus'] == 'PRESENT' and r['establishmentMeans'] == 'ALIEN']
print('GRIIS selected rows', len(rows))
sn_bins = {t[4] + ' ' + t[5]: t for t in sp}
st = collections.Counter()
pairs = {}
direct_pairs = {}
unm_names = collections.Counter(); syn = collections.Counter()
griis_unique = set(); uniq_notsn = set(); uniq_unm = set()
unm_direct = []
for r in rows:
    n = ' '.join(r['species'].split()[:2]); cc = r['countryCode_alpha3']
    griis_unique.add((cc, n))
    if n.lower() in sn_bins:
        direct_pairs[(cc, n.lower())] = 1
    d = cache.get(n)
    if not ok(d):
        st['rows_griis_unmatched'] += 1; unm_names[n] += 1; uniq_unm.add((cc, n))
        if n.lower() in sn_bins:
            unm_direct.append((cc, n))
        continue
    cands = acc2sn.get(d['accepted'])
    if not cands:
        st['rows_not_in_sn'] += 1; uniq_notsn.add((cc, n))
        if n.lower() in sn_bins:
            unm_direct.append((cc, n, 'SN label exists but GBIF key differs'))
        continue
    t = cands[0]
    b = t[4] + ' ' + t[5]
    if b != n.lower():
        st['rows_via_synonym'] += 1; syn[(n, b, d['matchType'], d['status'])] += 1
    k = (cc, b)
    e = pairs.setdefault(k, dict(cls=set(), inv=[], names=set(), key=';'.join(t[1:6]), nrows=0, hybrid=False))
    e['cls'].add(r['class']); e['inv'].append(r['isInvasive']); e['names'].add(n); e['nrows'] += 1
    if r['isHybrid'] != 'FALSE' or len(r['species'].split()) != 2:
        e['hybrid'] = True
print(dict(st))
print('unique GRIIS (cc,binomial) pairs', len(griis_unique), '; unique unmatched-in-GBIF', len(uniq_unm), '; unique not in SN', len(uniq_notsn))
print('GRIIS names unmatched in GBIF:', {n: (c, cache.get(n) and (cache[n]['matchType'], cache[n]['rank'], cache[n]['status'])) for n, c in unm_names.items()})
print('GRIIS pairs with a directly matching SN binomial that were NOT counted:', unm_direct)
print('pairs', len(pairs), 'species', len({k[1] for k in pairs}), 'countries', len({k[0] for k in pairs}))
print('direct binomial match only (no GBIF): pairs', len(direct_pairs), 'species', len({k[1] for k in direct_pairs}), 'countries', len({k[0] for k in direct_pairs}))
print('synonym/spelling matches (rows)', sum(syn.values()), 'distinct name pairs', len(syn))
for k, v in sorted(syn.items()):
    print('   ', k, v)
print('pairs with >1 GRIIS row', sum(1 for e in pairs.values() if e['nrows'] > 1), 'rows merged', sum(e['nrows'] - 1 for e in pairs.values()))
print('pairs with >1 GRIIS name', [(k, e['names']) for k, e in pairs.items() if len(e['names']) > 1])
print('pairs with conflicting invasive flag', [(k, e['inv']) for k, e in pairs.items() if len(set(e['inv'])) > 1])
print('pairs with conflicting class', [(k, e['cls']) for k, e in pairs.items() if len(e['cls']) > 1])
print('pairs from hybrid row', [k for k, e in pairs.items() if e['hybrid']])
print('class mismatch GRIIS vs SN', [(k, e['cls'], e['key']) for k, e in pairs.items() if {c.lower() for c in e['cls']} != {e['key'].split(';')[0]}])
for k, v in coll.items():
    aff = [(cc, b) for (cc, b) in pairs if b == v[0]]
    if aff:
        diff = [(cc, [geofenced(gm, ';'.join(x[1:6]), cc) for x in acc2sn[k]]) for cc, b in aff]
        print('shared key', v, 'pairs', len(aff), 'pairs where the labels disagree (blocked flags):', [(cc, f) for cc, f in diff if len(set(f)) > 1])

for (cc, b), e in pairs.items():
    e['blocked'] = {tag: geofenced(geos[tag], e['key'], cc) for tag in geos}
    e['in_map'] = {tag: e['key'] in geos[tag] for tag in geos}


def summ(sel, tag=MAIN):
    n = len(sel); bl = sum(e['blocked'][tag] for _, e in sel)
    return n, bl, round(100 * bl / max(n, 1), 2)


P = list(pairs.items())
DOM = {'canis familiaris', 'canis lupus', 'felis catus', 'bos taurus', 'bos indicus', 'sus scrofa', 'capra hircus', 'ovis aries', 'equus caballus', 'equus asinus', 'gallus gallus', 'columba livia', 'oryctolagus cuniculus'}
print('ALL', summ(P))
print('mammals', summ([p for p in P if p[1]['key'].startswith('mammalia')]), 'birds', summ([p for p in P if p[1]['key'].startswith('aves')]))
print('invasive (any row INVASIVE)', summ([p for p in P if 'INVASIVE' in p[1]['inv']]), ' invasive (last row, as audit/scripts/bpc_griis_geofence_v2.py)', summ([p for p in P if p[1]['inv'][-1] == 'INVASIVE']), ' invasive (all rows)', summ([p for p in P if set(p[1]['inv']) == {'INVASIVE'}]))
print('non-domestic', summ([p for p in P if p[0][1] not in DOM]), 'non-dom mammals', summ([p for p in P if p[0][1] not in DOM and p[1]['key'].startswith('mammalia')]))
print('domestic species present in pairs', {s: tuple(summ([p for p in P if p[0][1] == s])) for s in sorted(DOM)})
print('pairs whose label is absent from main geofence map', sum(1 for _, e in P if not e['in_map'][MAIN]))
for tag in geos:
    print('version', tag, summ(P, tag), 'non-dom', summ([p for p in P if p[0][1] not in DOM], tag))
bysp = collections.defaultdict(lambda: [0, 0]); bycc = collections.defaultdict(lambda: [0, 0])
for (cc, b), e in P:
    bysp[b][e['blocked'][MAIN]] += 1; bycc[cc][e['blocked'][MAIN]] += 1
print('species always blocked', sum(1 for a, c in bysp.values() if c and not a), 'mixed', sum(1 for a, c in bysp.values() if c and a), 'never blocked', sum(1 for a, c in bysp.values() if not c))
print('countries blocked>allowed', sum(1 for a, c in bycc.values() if c > a), 'of', len(bycc), '; ties', sum(1 for a, c in bycc.values() if c == a))
ge5 = {k: v for k, v in bycc.items() if sum(v) >= 5}
print('countries >=5 pairs', len(ge5), 'blocked>allowed', sum(1 for a, c in ge5.values() if c > a), 'ties', sum(1 for a, c in ge5.values() if c == a), '; countries <5 pairs', len(bycc) - len(ge5))
for s in ['procyon lotor', 'myocastor coypus', 'ondatra zibethicus', 'neovison vison', 'neogale vison', 'nyctereutes procyonoides', 'trichosurus vulpecula', 'oryctolagus cuniculus', 'mus musculus', 'rattus norvegicus', 'rattus rattus', 'felis catus', 'urva auropunctata', 'herpestes javanicus', 'urva javanica', 'herpestes auropunctatus', 'numida meleagris', 'sciurus carolinensis', 'tragelaphus scriptus', 'tragelaphus sylvaticus']:
    if s in bysp:
        print(s, 'allowed', bysp[s][0], 'blocked', bysp[s][1], 'allowed in:', sorted(cc for (cc, b), e in P if b == s and not e['blocked'][MAIN]) if bysp[s][0] <= 10 else '', 'blocked in:', sorted(cc for (cc, b), e in P if b == s and e['blocked'][MAIN]) if bysp[s][1] <= 10 else '')
    else:
        print(s, 'not in pairs; SN label?', s in sn_bins)
for c in ['JPN', 'BEL', 'LUX', 'GBR', 'USA', 'CAN', 'AUS', 'NZL', 'NLD', 'DEU', 'FRA', 'CHN', 'ZAF', 'MWI', 'AUT', 'BGR']:
    print(c, 'allowed', bycc[c][0] if c in bycc else None, 'blocked', bycc[c][1] if c in bycc else None)
adm = []
for (cc, b), e in P:
    g = gm.get(e['key'], {})
    a1 = (g.get('allow') or {}).get(cc); b1 = (g.get('block') or {}).get(cc)
    if a1 or b1:
        adm.append((cc, b, 'allow-admin1:%d' % len(a1 or []), 'block-admin1:%d' % len(b1 or []), 'blocked@country=%s' % e['blocked'][MAIN]))
print('pairs with admin1-level rule in their country', len(adm))
for x in adm:
    print('   ', x)
allcc_adm = collections.Counter()
for k, g in gm.items():
    for r in ('allow', 'block'):
        for cc, lst in (g.get(r) or {}).items():
            if lst:
                allcc_adm[(r, cc)] += 1
print('admin1 rules in whole main geofence by (rule,country):', dict(allcc_adm))
tags = [t for t, _ in VERS]
s = 'procyon lotor'
k = [e['key'] for p, e in P if p[1] == s][0]
for tag in geos:
    print(s, tag, 'allowed (among alien pairs) in', sorted(cc for (cc, b), e in P if b == s and not e['blocked'][tag]), '| all allow countries:', len(geos[tag][k].get('allow') or {}), 'block:', sorted((geos[tag][k].get('block') or {}).keys()))
print('  raccoon allow list, main:', sorted((gm[k].get('allow') or {}).keys()))
for i in range(1, len(tags)):
    a, b2 = tags[i - 1], tags[i]
    na = [(cc, b) for (cc, b), e in P if e['blocked'][a] and not e['blocked'][b2]]
    nb = [(cc, b) for (cc, b), e in P if not e['blocked'][a] and e['blocked'][b2]]
    print(a, '->', b2, 'newly allowed', len(na), collections.Counter(b for _, b in na).most_common(10), '| newly blocked', len(nb), collections.Counter(b for _, b in nb).most_common(10))
    if len(na) <= 5:
        print('    na', na)
    for s in ('urva auropunctata', 'herpestes javanicus', 'urva javanica', 'herpestes auropunctatus'):
        x = sorted(cc for cc, b in na if b == s); y = sorted(cc for cc, b in nb if b == s)
        if x or y:
            print('    ', s, 'newly allowed', x, 'newly blocked', y)
json.dump({'by_country': {cc: dict(allowed=a, blocked=c) for cc, (a, c) in sorted(bycc.items())}, 'by_species': {b: dict(allowed_in=a, blocked_in=c) for b, (a, c) in sorted(bysp.items())}}, open(OUTD + 'audit_rebuild_out.json', 'w'), indent=1)
