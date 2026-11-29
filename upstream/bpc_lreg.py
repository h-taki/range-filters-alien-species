"""Loaders of the development datasets and the ancestor-mapping rule.
  nk_data()    Nkhotakota: class -> scientific name (LILA taxonomy mapping), register events (every annotated label of every
               sequence; sequence = images of a site no more than 60 s apart), evaluation units (the fetched representative
               images with SpeciesNet outputs: decisions with / without the geofence, probabilities of the top detection)
  wel_data()   Wellington: the same for the night-time bursts (rat classes merged into Rattus)
  anc_map(label, allowed)   the unrestricted decision mapped to its lowest taxon that is a candidate or an ancestor of a
               candidate (the rule of list restriction in the MegaDetector package, re-implemented here)
  allowed_of(classes, T)    the candidate taxa of a list of classes, by rank
Register(site, t) = classes of all annotated sequences of the site with time < t; the first 14 days of a site are the
set-up period (BURN).
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import os, sys, json, csv, zipfile, bisect, datetime, collections, random
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
import probe_p0_speciesnet_eval as E
BURN = datetime.timedelta(days=14)


def nk_data():
    P = os.path.join(ROOT, 'ext_data', 'bpc_nkhotakota_20261109')
    L = os.path.join(P, 'lila_meta')
    z = zipfile.ZipFile([os.path.join(L, f) for f in os.listdir(L) if f.endswith('camera_traps.json.zip')][0])
    meta = json.loads(z.read(z.namelist()[0]))
    cats = {c['id']: c['name'] for c in meta['categories']}
    ann = collections.defaultdict(set)
    for a in meta['annotations']:
        ann[a['image_id']].add(cats[a['category_id']])
    ims = sorted([i for i in meta['images'] if i.get('datetime')], key=lambda i: (str(i['location']), i['datetime']))
    allseq, cur, last = [], [], None
    for im in ims:
        t = datetime.datetime.fromisoformat(im['datetime'])
        if cur and cur[-1]['location'] == im['location'] and (t - last).total_seconds() <= 60:
            cur.append(im)
        else:
            if cur:
                allseq.append(cur)
            cur = [im]
        last = t
    if cur:
        allseq.append(cur)
    mp = {}
    for r in csv.DictReader(open(os.path.join(ROOT, 'ext_data', 'pd1_20261109', 'lila_meta', 'lila-taxonomy-mapping_release.csv'), encoding='utf-8')):
        if r['dataset_name'] == 'Nkhotakota Camera Traps':
            mp[r['query'].strip().lower()] = r
    sci = {}
    for c in cats.values():
        r = mp.get(c.lower())
        if r is None or not r['scientific_name']:
            continue
        lvl, s = r['taxonomy_level'], r['scientific_name']
        if lvl == 'species':
            sci[c] = ' '.join(w.capitalize() if i == 0 else w for i, w in enumerate(s.split()[:2]))
        elif lvl in ('genus', 'family'):
            sci[c] = s.capitalize()
        elif lvl == 'class' and s.lower() == 'aves':
            sci[c] = 'Aves'
    events = []
    for s in allseq:
        labs = set().union(*[ann.get(i['id'], set()) for i in s])
        for lab in labs:
            if lab in sci:
                events.append((str(s[0]['location']), datetime.datetime.fromisoformat(s[0]['datetime']), lab))
    import bpc_seq_eval as SE
    recs = [json.loads(l) for l in open(os.path.join(P, 'records.jsonl'), encoding='utf-8')]
    ok = [r for r in recs if r['status'] == 'ok']
    seqs = {r['file']: dict(label=r['label'], files=[r['image']]) for r in ok}
    dec = SE.seq_decisions(seqs, os.path.join(P, 'images'), os.path.join(P, 'sn_full_MWI.json'), os.path.join(P, 'sn_full_none.json'))
    tz = np.load(os.path.join(P, 'sn_topcrop.npz'))
    pidx = {str(x): j for j, x in enumerate(tz['image'])}
    Pm = tz['probs'].astype(np.float64); labels = [str(x) for x in tz['labels']]
    units = []
    for r in ok:
        d = dec.get(r['file'])
        if d is None or r['label'] not in sci or np.isnan(Pm[pidx[r['image']]]).any():
            continue
        units.append(dict(site=str(r['loc']), t=datetime.datetime.fromisoformat(r['t']), cls=r['label'], geo=d['geo'], none=d['none'],
                          p=Pm[pidx[r['image']]], tod=r['tod']))
    return sci, events, units, labels


def wel_data():
    import bpc_seq_eval as SE
    sci = dict(SE.WEL_SCI); [sci.pop(k) for k in ('rat', 'ship rat', 'norway rat')]; sci['Rattus'] = 'Rattus'
    merge = {'rat': 'Rattus', 'ship rat': 'Rattus', 'norway rat': 'Rattus'}
    d = json.load(zipfile.ZipFile(os.path.join(ROOT, 'dataset', 'wellington', 'wellington_camera_traps.json.zip')).open('wellington_camera_traps.json'))
    cats = {c['id']: c['name'] for c in d['categories']}
    lab = {a['image_id']: cats[a['category_id']] for a in d['annotations']}

    def fdt(fn):
        s = os.path.basename(fn)[:10]
        return datetime.datetime(2000 + int(s[4:6]), int(s[2:4]), int(s[0:2]), int(s[6:8]), int(s[8:10]))
    seq = collections.defaultdict(list)
    for im in d['images']:
        seq['{}|{}'.format(im['location'], im['seq_id'])].append(im)
    seql, events = {}, []
    for k, v in seq.items():
        L = merge.get(lab[v[0]['id']], lab[v[0]['id']]); t = min(fdt(im['file_name']) for im in v)
        seql[k] = (str(v[0]['location']), t, L)
        if L in sci:
            events.append((str(v[0]['location']), t, L))
    PREP = os.path.join(ROOT, 'ext_data', 'r2_prep_20261107')
    sn = np.load(os.path.join(PREP, 'sn_night_bursts.npz'))
    keys = [str(x) for x in sn['seq_key']]; Pm = sn['probs'].astype(np.float64); labels = [str(x) for x in sn['labels']]
    dec = json.load(open(os.path.join(ROOT, 'ext_data', 'bpc_wellington_20261109', 'burst_decisions.json'), encoding='utf-8'))
    units = []
    for i, k in enumerate(keys):
        if k not in seql or seql[k][2] not in sci:
            continue
        s, t, L = seql[k]
        units.append(dict(site=s, t=t, cls=L, geo=dec[k]['geo'], none=dec[k]['none'], p=Pm[i], tod='night'))
    return sci, events, units, labels


def anc_map(label, allowed):
    """lowest taxon of the label's lineage that is in allowed (dict level -> set); returns a label string at that level."""
    p = E.parse(label)
    if p['level'] in ('blank', 'unknown', 'animal', 'vehicle', ''):
        return label
    chain = [('species', (p['genus'], p['species'])), ('genus', p['genus']), ('family', p['family']), ('order', p['order']), ('class', p['cls'])]
    for lvl, v in chain:
        if v and v != ('', '') and v in allowed[lvl]:
            if lvl == 'species':
                return label
            tok = {'genus': [p['cls'], p['order'], p['family'], p['genus'], ''], 'family': [p['cls'], p['order'], p['family'], '', ''],
                   'order': [p['cls'], p['order'], '', '', ''], 'class': [p['cls'], '', '', '', '']}[lvl]
            return ';'.join(['x'] + tok + [lvl])
    return 'x;;;;;;animal'


def allowed_of(classes, T):
    a = {'species': set(), 'genus': set(), 'family': set(), 'order': set(), 'class': set()}
    for c in classes:
        t = T[c]
        a['species'] |= set(t['species']); a['genus'] |= set(t['genera']); a['family'] |= set(t['family']); a['order'] |= set(t['order'])
        a['class'].add(t['cls'])
    return a
