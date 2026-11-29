"""Reader for Camtrap DP packages (MICA; also used for Luxembourg with another zip path).
  read_sequences(zip)  one sequence per eventID: local time (Europe/Brussels), site = locationID, the annotated taxon
                       (single-species animal events; events of type unknown / unclassified are kept as 'unclassifiable'),
                       whether every observation of the event was labelled by a person, night flag (19:00-05:59);
                       events outside their deployment and events with several species are excluded (counted);
                       also returns the first event time of every site (start of the set-up period)
  taxon_fn()           annotated name -> taxon dict (order- and class-rank names are marked so that they can be excluded)
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import os, sys, json, zipfile, datetime, collections, csv, io
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
ZIP = os.path.join(ROOT, 'ext_data', 'mica_meta_20261108', 'datapackage-mica-agouti-v3.zip')
UNCL = 'unclassifiable'
UNCL_TYPES = {'unknown', 'unclassified'}
MIN_TIME = datetime.datetime(2019, 1, 1)


def taxon_fn():
    from probe_p0_speciesnet_labels import read_labels, TAXO
    import r2_taxa as X
    taxo = read_labels(TAXO)
    orders = {r['order'] for r in taxo if r['order']}
    clss = {r['cls'] for r in taxo if r['cls']}
    empty = dict(genera=set(), species=set(), family=set(), order=set(), cls='')

    def taxon(name):
        n = name.lower()
        if n in orders:
            rows = [r for r in taxo if r['order'] == n]
            return dict(empty, kind='order', order={n}, cls=rows[0]['cls'] if rows else '')
        if n in clss and name != 'Aves':
            return dict(empty, kind='class', cls=n)
        return X.truth_of2(name, taxo)
    return taxon


def read_sequences(zip_path=ZIP):
    """metadata only -> list of dict(t, t_end, key, site, label_truth, human, night) sorted by time, site starts,
    exclusion counts."""
    from zoneinfo import ZoneInfo
    z = zipfile.ZipFile(zip_path)
    rd = lambda f: list(csv.DictReader(io.TextIOWrapper(z.open(f), encoding='utf-8')))
    dep = {r['deploymentID']: r for r in rd('deployments.csv')}
    obs = rd('observations.csv')
    models = {r['classifiedBy'] for r in obs if r['classificationMethod'] == 'machine' and r['classifiedBy']}

    def is_human(r):
        m, by = r['classificationMethod'], (r['classifiedBy'] or '').strip()
        if m == 'human':
            return True
        if m == 'machine':
            return False
        return bool(by) and by not in models
    ev = {}
    for r in obs:
        e = ev.setdefault(r['eventID'], dict(dep=r['deploymentID'], s=r['eventStart'], e=r['eventEnd'], types=set(), sp=set(), h=True))
        e['types'].add(r['observationType']); e['h'] = e['h'] and is_human(r)
        if r['observationType'] == 'animal' and r['scientificName']:
            e['sp'].add(r['scientificName'])
    bx = ZoneInfo('Europe/Brussels')
    P = lambda s: datetime.datetime.fromisoformat(s.replace('Z', '+00:00'))
    seqs, site_start = [], {}
    cnt = collections.Counter()
    for eid, e in ev.items():
        d = dep[e['dep']]
        s, t_end = P(e['s']), P(e['e'])
        if s < P(d['deploymentStart']) or t_end > P(d['deploymentEnd']):
            cnt['outside_deployment'] += 1; continue
        ls, le = s.astimezone(bx).replace(tzinfo=None), t_end.astimezone(bx).replace(tzinfo=None)
        if ls < MIN_TIME:
            cnt['before_2019'] += 1; continue
        site = d['locationID']
        site_start[site] = min(site_start.get(site, ls), ls)            # every event type (as probe_mica_*)
        if e['types'] == {'animal'} and len(e['sp']) == 1:
            L = next(iter(e['sp']))
        elif e['types'] == {'animal'} and len(e['sp']) > 1:
            cnt['mixed'] += 1; continue
        elif e['types'] <= UNCL_TYPES:
            L = UNCL
        else:
            cnt['other_types' if e['types'] - {'animal'} - UNCL_TYPES else 'animal_without_name'] += 1; continue
        night = (ls.hour >= 19 or ls.hour < 6) and (le.hour >= 19 or le.hour < 6)
        seqs.append(dict(t=ls, t_end=le, key='{}|{}'.format(site, eid), site=site, label_truth=L, human=bool(e['h']), night=night))
    seqs.sort(key=lambda x: (x['t'], x['key']))
    return seqs, site_start, dict(cnt), sorted(models)
