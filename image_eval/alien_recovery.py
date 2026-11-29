"""Exploratory analysis: recall of the confidence-ranked alert for unregistered sequences of alien and of other species.

An unregistered sequence is the first record of a class at a site. Its class is counted as alien when the species is
recorded as alien in the country of the site in the GRIIS Country Compendium (mammals and birds, species rank,
occurrence status PRESENT, establishment means ALIEN; the filter of the audit). MICA and Luxembourg are annotated
with scientific names, which are matched exactly. The classes of Wellington are common names and are mapped by hand
(WELLINGTON below). Nkhotakota has no wild alien species and is not analysed.
The alert is the one of fix_analyze.py: sequences sorted by the column score (stable order of the table), and the
lowest share B reviewed.
Usage: python image_eval/alien_recovery.py   (writes image_eval/outputs/alien_recovery.json)
Standard library only.
"""
import csv, json, os, random, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rows_io

GRIIS = os.path.join(HERE, '..', 'audit', 'inputs', 'griis', 'griis_country_compendium_v1_0.csv')
# Wellington class -> species looked up in GRIIS for New Zealand (Rattus: genus class, three species)
WELLINGTON = {'hedgehog': ['Erinaceus europaeus'], 'possum': ['Trichosurus vulpecula'], 'cat': ['Felis catus'],
              'mouse': ['Mus musculus'], 'rabbit': ['Oryctolagus cuniculus'], 'hare': ['Lepus europaeus'],
              'pig': ['Sus scrofa'], 'dog': ['Canis lupus', 'Canis familiaris', 'Canis lupus familiaris'],
              'goat': ['Capra hircus'], 'Rattus': ['Rattus norvegicus', 'Rattus rattus', 'Rattus exulans'],
              'deer': ['Cervus elaphus', 'Dama dama'], 'stoat': ['Mustela erminea'], 'bird': []}

alien = collections.defaultdict(set)
with open(GRIIS, encoding='utf-8', newline='') as fh:
    for r in csv.DictReader(fh):
        if (r['class'] in ('Mammalia', 'Aves') and r['taxonRank'] == 'SPECIES' and r['occurrenceStatus'] == 'PRESENT'
                and r['establishmentMeans'] == 'ALIEN'):
            alien[r['countryCode_alpha3']].add(r['species'].strip())


def is_alien(name, r):
    sp = WELLINGTON.get(r['cls'], []) if name == 'wellington' else [r['cls']]
    return any(s in alien[r['country']] for s in sp)


def boot(sites, hits, rng, n=2000):
    by = collections.defaultdict(list)
    for s, h in zip(sites, hits):
        by[s].append(h)
    us = sorted(by); vals = []
    for _ in range(n):
        tot = k = 0
        for _i in us:
            v = by[us[rng.randrange(len(us))]]
            tot += sum(v); k += len(v)
        vals.append(100.0 * tot / k)
    vals.sort()
    return [vals[int(0.025 * n)], vals[int(0.975 * n) - 1]]


out = {}
for name in ('wellington', 'mica', 'lux'):
    R = rows_io.load_rows(name)['rows']
    n = len(R)
    order = sorted(range(n), key=lambda i: R[i]['score'])
    res = {}
    for b in (10, 20):
        k = int(round(n * b / 100)); al = [False] * n
        for i in order[:k]:
            al[i] = True
        d = {}
        for grp in ('alien', 'other'):
            idx = [i for i, r in enumerate(R) if r['newcomer'] and (is_alien(name, r) == (grp == 'alien'))]
            hits = [al[i] for i in idx]
            d[grp] = dict(n=len(idx), n_sites=len({R[i]['site'] for i in idx}), hits=sum(hits),
                          recall=100.0 * sum(hits) / len(idx) if idx else None,
                          ci=boot([R[i]['site'] for i in idx], hits, random.Random(20261124)) if idx else None,
                          classes=dict(collections.Counter(R[i]['cls'] for i in idx).most_common()))
            if b == 10:
                d[grp]['by_class'] = {c: [sum(al[i] for i in idx if R[i]['cls'] == c), m] for c, m in d[grp]['classes'].items()}
        res[b] = d
    out[name] = res
    for b in (10, 20):
        print(name, b, {g: (res[b][g]['n'], res[b][g]['n_sites'], res[b][g]['hits'], res[b][g]['recall'], res[b][g]['ci']) for g in ('alien', 'other')})
    print('  alien classes at 10%: recovered / n', res[10]['alien']['by_class'])
json.dump(out, open(os.path.join(HERE, 'outputs', 'alien_recovery.json'), 'w', encoding='utf-8'), indent=1)
print('written')
