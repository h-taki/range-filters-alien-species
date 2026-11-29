"""Where the allowances of the alien pairs come from (base list or manual corrections), by country, and the number of
training images per country in the SpeciesNet model card (v4.0.1a).

Main geofence = release of 9 June 2026 (commit 21488b54ee), as in the paper. Base list = data/geofence_base.json at
9fe909f81b (last changed 2026-06-05 22:02 UTC, i.e. before the main release). Corrections = geofence_fixes.csv.
Reads ../alien_pairs_country_species.csv and ../inputs; writes gf7_country_origin.csv / .json to the output directory.
  python gf7_country_origin.py [output_dir]      (default output_dir: ../rerun)
"""
import os, csv, json, collections, sys, re, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pairs_io import load_pairs
INP = os.path.join(HERE, '..', 'inputs')
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, '..', 'rerun')
os.makedirs(OUT, exist_ok=True)
V = os.path.join(INP, 'geofence') + os.sep
N = V
SN = os.path.join(INP, 'speciesnet') + os.sep
MAIN = '2026-06-06'
gm = json.load(open(V + 'geofence_release_21488b54ee.json', encoding='utf-8'))
g7 = json.load(open(N + 'geofence_release_9fe909f81b.json', encoding='utf-8'))
base = json.load(open(N + 'geofence_base_9fe909f81b.json', encoding='utf-8'))
P = list(load_pairs().items())
labels = [l.rstrip('\n').split(';') for l in open(SN + 'always_crop_99710272_22x8_v12_epoch_00148.labels.20260609.txt', encoding='utf-8')]
cname = {';'.join(t[1:6]): t[6] for t in labels}


def gf(g, key, cc, admin1=None):
    if key not in g:
        return False
    al = g[key].get('allow')
    if al:
        if cc not in al:
            return True
        if admin1 and al[cc] and admin1 not in al[cc]:
            return True
    bl = g[key].get('block')
    if bl and cc in bl:
        if not bl[cc]:
            return True
        if admin1 and admin1 in bl[cc]:
            return True
    return False


def load_fixes(path):
    r = []
    for line in open(path, encoding='utf-8'):
        s = line.strip()
        if not s or s.startswith('#') or s.startswith('species,rule'):
            continue
        r.append(tuple(x.strip() for x in s.split(',')))
    return r


print('==== 0. base list')
print('base entries', len(base), '| rule keys', collections.Counter(tuple(sorted(v.keys())) for v in base.values()),
      '| ranks', collections.Counter(('species' if k.split(';')[4] else 'higher') for k in base))
print('base entries with empty allow list', sum(1 for v in base.values() if not v.get('allow')))
ncc = [len(v.get('allow') or {}) for v in base.values()]
print('countries per base entry: min', min(ncc), 'median', sorted(ncc)[len(ncc) // 2], 'max', max(ncc), '| entries with >=200 countries', sum(1 for x in ncc if x >= 200))
adm = collections.Counter(cc for v in base.values() for cc, lst in (v.get('allow') or {}).items() if lst)
print('base entries with admin1 lists by country:', dict(adm))
print('pairs whose key is in base:', sum(1 for k, e in P if e['key'] in base), 'of', len(P), '| not in base:', sorted({k[1] for k, e in P if e['key'] not in base}))
fx_old = load_fixes(V + 'geofence_fixes_main_20261109.csv')
fx = fx_old
allow_fix = collections.defaultdict(set); block_fix = collections.defaultdict(set)
for lab, rule, cc, st in fx:
    (allow_fix if rule == 'allow' else block_fix)[(lab, cc)].add(st)


def origin(cc, key):
    """origin of the status of (cc, species key) in the main release"""
    sup = gf(gm, key, cc)
    b_in = key in base
    b_allow = b_in and cc in (base[key].get('allow') or {})
    t = key.split(';')
    anc = [key, ';'.join(t[:4] + ['']), ';'.join(t[:3] + ['', '']), ';'.join(t[:2] + ['', '', ''])]
    f_allow = (key, cc) in allow_fix
    f_block = any((a, cc) in block_fix and '' in block_fix[(a, cc)] for a in anc)
    if not sup:
        if b_allow and f_allow:
            return 'allowed: base and fix'
        if b_allow:
            return 'allowed: base'
        if f_allow:
            return 'allowed: manual fix'
        if not b_in:
            return 'allowed: no rule'
        return 'allowed: other'
    if f_block:
        return 'suppressed: manual block' + (' (base allowed)' if b_allow else ' (also absent from base)')
    if b_in and not b_allow:
        return 'suppressed: not in base list'
    return 'suppressed: other'


for k, e in P:
    e['origin'] = origin(k[0], e['key'])
print('==== 1. origin of status, all 2,128 pairs')
for o, n in collections.Counter(e['origin'] for k, e in P).most_common():
    print('   %-48s %5d' % (o, n))
print('   allowed pairs by manual fix, by country:', collections.Counter(k[0] for k, e in P if e['origin'] in ('allowed: manual fix', 'allowed: base and fix')).most_common(12))
print('   allowed by manual fix, excluding brown rat:', sorted((k[0], k[1]) for k, e in P if e['origin'] in ('allowed: manual fix', 'allowed: base and fix') and k[1] != 'rattus norvegicus'))
print('   manual-block pairs where base allowed, by country:', collections.Counter(k[0] for k, e in P if e['origin'] == 'suppressed: manual block (base allowed)').most_common(12))

# model card country counts (train)
card = open(SN + 'model_card_v4.0.1a_9fe909f81b.md', encoding='utf-8').read()
sec = card.split('## Train data for classifier')[1].split('## Validation data for classifier')[0].split('### Country distribution')[1]
train = {m.group(1): int(m.group(2)) for m in re.finditer(r'^\|\s*([A-Za-z]+)\s*\|\s*(\d+)\s*\|', sec, re.M)}
print('==== 2. model card v4.0.1a train images by country: countries', len(train) - ('unknown' in train), 'total', sum(train.values()), 'unknown', train.get('unknown'))

DOM = {'canis familiaris', 'canis lupus', 'felis catus', 'bos taurus', 'bos indicus', 'sus scrofa', 'capra hircus', 'ovis aries', 'equus caballus', 'equus asinus', 'gallus gallus', 'columba livia', 'oryctolagus cuniculus'}
bycc = collections.defaultdict(list)
for k, e in P:
    bycc[k[0]].append((k[1], e))
rows = []
for cc, lst in sorted(bycc.items()):
    n = len(lst); sup = sum(e['blocked'][MAIN] for _, e in lst)
    c = collections.Counter(e['origin'] for _, e in lst)
    nd = [(b, e) for b, e in lst if b not in DOM]
    rows.append(dict(iso3=cc, pairs=n, allowed=n - sup, suppressed=sup, share_suppressed=round(100 * sup / n, 1),
                     allowed_base=c['allowed: base'] + c['allowed: base and fix'], allowed_fix_only=c['allowed: manual fix'], allowed_base_and_fix=c['allowed: base and fix'], allowed_no_rule=c['allowed: no rule'],
                     suppressed_not_in_base=c['suppressed: not in base list'] + c['suppressed: manual block (also absent from base)'], suppressed_block_base_allowed=c['suppressed: manual block (base allowed)'],
                     mammals=sum(1 for b, e in lst if e['key'].startswith('mammalia')), mammals_suppressed=sum(e['blocked'][MAIN] for b, e in lst if e['key'].startswith('mammalia')),
                     birds=sum(1 for b, e in lst if e['key'].startswith('aves')), birds_suppressed=sum(e['blocked'][MAIN] for b, e in lst if e['key'].startswith('aves')),
                     nondomestic=len(nd), nondomestic_suppressed=sum(e['blocked'][MAIN] for b, e in nd),
                     base_only_share_suppressed=round(100 * sum(1 for b, e in lst if not (e['key'] in base and cc in (base[e['key']].get('allow') or {}))) / n, 1),
                     suppressed_v7=sum(gf(g7, e['key'], cc) for b, e in lst), train_images=train.get(cc, 0)))
w = csv.DictWriter(open(os.path.join(OUT, 'gf7_country_origin.csv'), 'w', newline='', encoding='utf-8'), fieldnames=list(rows[0].keys()))
w.writeheader(); w.writerows(rows)
RW = {r['iso3']: r for r in rows}
print('==== 3. countries of interest (main release)')
hdr = ['iso3', 'pairs', 'allowed', 'suppressed', 'share_suppressed', 'allowed_base', 'allowed_fix_only', 'allowed_base_and_fix', 'allowed_no_rule', 'suppressed_not_in_base', 'suppressed_block_base_allowed', 'mammals', 'mammals_suppressed', 'birds', 'birds_suppressed', 'nondomestic', 'nondomestic_suppressed', 'base_only_share_suppressed', 'suppressed_v7', 'train_images']
print(' | '.join(hdr))
for cc in ['AUS', 'NZL', 'USA', 'CAN', 'GBR', 'DEU', 'FRA', 'BEL', 'LUX', 'JPN', 'ZAF', 'BRA', 'MEX']:
    print(' | '.join(str(RW[cc][h]) for h in hdr))

print('==== 4. pair lists')
alien_cc = collections.defaultdict(list)
for k, e in P:
    alien_cc[k[1]].append((k[0], e['blocked'][MAIN]))
for cc in ['AUS', 'NZL', 'JPN', 'BEL', 'GBR', 'DEU', 'FRA', 'ZAF', 'BRA', 'MEX', 'USA', 'CAN', 'LUX']:
    print('--', cc)
    for b, e in sorted(bycc[cc], key=lambda x: (x[1]['blocked'][MAIN], x[1]['key'])):
        oth = alien_cc[b]
        nall = len((gm[e['key']].get('allow') or {}))
        print('   %-10s %-28s %-34s %-44s | alien in %2d countries, allowed in %2d | allow list of label: %3d countries%s' % (
            'SUPPRESSED' if e['blocked'][MAIN] else 'allowed', b, cname.get(e['key'], '?'), e['origin'], len(oth), sum(1 for _, s in oth if not s), nall,
            ' | INVASIVE' if 'INVASIVE' in e['inv'] else ''))

print('==== 5. named Australian species (labels may differ from GRIIS names)')
want = {'vulpes vulpes': 'red fox', 'oryctolagus cuniculus': 'European rabbit', 'felis catus': 'cat', 'lepus europaeus': 'European hare', 'camelus dromedarius': 'dromedary', 'bubalus bubalis': 'water buffalo',
        'sus scrofa': 'pig / wild boar', 'acridotheres tristis': 'common myna', 'sturnus vulgaris': 'common starling', 'dama dama': 'fallow deer', 'cervus elaphus': 'red deer', 'rusa unicolor': 'sambar',
        'rusa timorensis': 'rusa deer', 'axis axis': 'chital', 'axis porcinus': 'hog deer', 'capra hircus': 'goat', 'equus caballus': 'horse', 'equus asinus': 'donkey', 'bos javanicus': 'banteng',
        'bos taurus': 'cattle', 'canis lupus': 'dog (GRIIS: Canis lupus)', 'rattus rattus': 'black rat', 'rattus norvegicus': 'brown rat', 'mus musculus': 'house mouse', 'passer domesticus': 'house sparrow',
        'turdus merula': 'blackbird', 'anas platyrhynchos': 'mallard', 'columba livia': 'rock dove', 'mustela furo': 'ferret', 'mustela putorius': 'polecat/ferret'}
labbin = {t[4] + ' ' + t[5]: ';'.join(t[1:6]) for t in labels if t[5]}
G = os.path.join(INP, 'griis') + os.sep
griis_aus = collections.defaultdict(list)
for r in csv.DictReader(open(G + 'griis_country_compendium_v1_0.csv', encoding='utf-8')):
    if r['countryCode_alpha3'] == 'AUS' and r['class'] in ('Mammalia', 'Aves'):
        griis_aus[' '.join(r['species'].split()[:2]).lower()].append((r['taxonRank'], r['occurrenceStatus'], r['establishmentMeans'], r['isInvasive']))
for b, nm in want.items():
    key = labbin.get(b)
    inpair = ('AUS', b) in dict(P)
    st = None if not key else ('suppressed' if gf(gm, key, 'AUS') else 'allowed')
    o = origin('AUS', key) if key else None
    print('   %-24s %-26s label:%-5s AUS pair:%-5s AUS status of label:%-10s origin:%-30s base allow n:%s | GRIIS AUS rows:%s' % (
        b, nm, bool(key), inpair, st, o, len((base.get(key, {}).get('allow') or {})) if key else None, griis_aus.get(b)))
print('   domestic-form labels in AUS:', {k: ('suppressed' if gf(gm, k, 'AUS') else 'allowed') for k in cname if any(k.endswith(x) for x in ('sus;scrofa scrofa', 'canis;familiaris', 'capra;aegagrus hircus', 'canis;lupus dingo', 'felis;catus', 'camelus;dromedarius', 'bubalus;bubalis'))})

print('==== 6. suppressed share vs training images (countries with >= 5 pairs)')
def rank(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for q in range(i, j + 1):
            r[o[q]] = (i + j) / 2 + 1
        i = j + 1
    return r
def pear(a, b):
    ma = sum(a) / len(a); mb = sum(b) / len(b)
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
def spear(a, b):
    return pear(rank(a), rank(b))
r5 = [r for r in rows if r['pairs'] >= 5]
for name, sel in (('all >=5', r5), ('>=5 and train images > 0', [r for r in r5 if r['train_images'] > 0]), ('>=10 pairs', [r for r in rows if r['pairs'] >= 10]), ('>=10 pairs and train images > 0', [r for r in rows if r['pairs'] >= 10 and r['train_images'] > 0])):
    x = [r['train_images'] for r in sel]
    print('   %-34s n=%3d Spearman(train images, share suppressed) = %+.3f | non-domestic share: %+.3f | base-only share: %+.3f' % (
        name, len(sel), spear(x, [r['suppressed'] / r['pairs'] for r in sel]), spear(x, [r['nondomestic_suppressed'] / max(r['nondomestic'], 1) for r in sel]), spear(x, [r['base_only_share_suppressed'] for r in sel])))
try:
    from scipy.stats import spearmanr
    x = [r['train_images'] for r in r5]; y = [r['suppressed'] / r['pairs'] for r in r5]
    print('   scipy spearmanr all >=5:', spearmanr(x, y))
    s2 = [r for r in r5 if r['train_images'] > 0]
    print('   scipy spearmanr >=5 and >0:', spearmanr([r['train_images'] for r in s2], [r['suppressed'] / r['pairs'] for r in s2]))
except Exception as ex:
    print('   scipy not used:', ex)
bins = [('0', lambda n: n == 0), ('1-99,999', lambda n: 0 < n < 100000), ('100,000-999,999', lambda n: 100000 <= n < 1000000), ('>= 1,000,000', lambda n: n >= 1000000)]
for nm, f in bins:
    sel = [r for r in r5 if f(r['train_images'])]
    print('   train images %-16s countries %3d | pooled suppressed %4d / %4d = %.1f%% | median country share %.1f%% | countries: %s' % (
        nm, len(sel), sum(r['suppressed'] for r in sel), sum(r['pairs'] for r in sel), 100 * sum(r['suppressed'] for r in sel) / max(1, sum(r['pairs'] for r in sel)),
        sorted(r['share_suppressed'] for r in sel)[len(sel) // 2] if sel else float('nan'), ' '.join('%s:%.0f' % (r['iso3'], r['share_suppressed']) for r in sorted(sel, key=lambda r: -r['train_images'])) if len(sel) <= 40 else '(many)'))
print('   top 25 countries by train images (>=1 pair): iso3 images pairs suppressed share')
for r in sorted(rows, key=lambda r: -r['train_images'])[:25]:
    print('      %s %9d %4d %4d %5.1f%%' % (r['iso3'], r['train_images'], r['pairs'], r['suppressed'], r['share_suppressed']))
low = sorted([r for r in r5], key=lambda r: r['share_suppressed'])[:20]
print('   20 lowest suppressed shares (>=5 pairs):', ' '.join('%s:%.0f%%(%d;img %d)' % (r['iso3'], r['share_suppressed'], r['pairs'], r['train_images']) for r in low))
json.dump(dict(rows=rows, train=train, origin_counts=dict(collections.Counter(e['origin'] for k, e in P))), open(os.path.join(OUT, 'gf7_country_origin.json'), 'w'), indent=1)
