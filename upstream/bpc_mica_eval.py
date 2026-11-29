"""Data loaders and the site bootstrap.
  mica_data()      MICA: evaluated classes T (order-rank classes and non-bird class-rank classes excluded), register events
                   (human-labelled sequences), evaluation units (night-time sequences with averaged SpeciesNet probabilities,
                   decisions with and without the geofence, country of the site). fix_build.py restricts the units to
                   human-labelled sequences.
  dev_data(name)   the same structure for 'nkhotakota' and 'wellington' (bpc_lreg.nk_data / wel_data); the set-up period
                   starts at the first annotated sequence of a site
  boot(site, fn, rng)   95% percentile interval from 2,000 resamples of sites with replacement
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import os, sys, json, bisect, datetime, collections, random
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
import probe_p0_speciesnet_eval as E
from probe_p0_speciesnet_labels import read_labels, TAXO
NB = 2000
FOCUS = {'mica': ['Ondatra zibethicus', 'Myocastor coypus'], 'wellington': ['possum', 'rabbit', 'mouse'],
         'nkhotakota': ['yellow_baboon', 'bushpig', 'greater_kudu']}
CATS = ['species', 'lineage_rollup', 'higher_rollup', 'wrong_species', 'wrong_higher', 'blank_unknown']


def mica_data():
    import r2_data_mica as RM
    import prep_mica_sn_ens as PE
    seqs, site_start, excl, models = RM.read_sequences()
    taxon = RM.taxon_fn()
    classes = sorted({x['label_truth'] for x in seqs} - {RM.UNCL})
    T = {}
    skipped = {}
    for c in classes:
        t = taxon(c)
        if t.get('kind') in ('order',) or (t.get('kind') == 'class' and c != 'Aves'):
            skipped[c] = t.get('kind'); continue
        T[c] = t
    events = [(x['site'], x['t'], x['label_truth']) for x in seqs if x['human'] and x['label_truth'] in T]
    prep = os.path.join(ROOT, 'ext_data', 'r2c_prep_mica')
    sn = np.load(os.path.join(prep, 'sn_night_bursts.npz'))
    keys = [str(x) for x in sn['seq_key']]; Pm = sn['probs'].astype(np.float64); labels = [str(x) for x in sn['labels']]
    geo = json.load(open(os.path.join(prep, 'sn_night_bursts_decisions.json'), encoding='utf-8'))['base']
    none = json.load(open(os.path.join(ROOT, 'ext_data', 'bpc_eval_20261109', 'mica_nogeo_decisions.json'), encoding='utf-8'))
    cof = PE.country_of_location()
    byk = {x['key']: x for x in seqs}
    units = []
    for i, k in enumerate(keys):
        x = byk.get(k)
        if x is None or x['label_truth'] not in T:
            continue
        units.append(dict(site=x['site'], t=x['t'], cls=x['label_truth'], geo=geo[k][0], none=none[k], p=Pm[i], tod='night',
                          country=cof[x['site']]))
    return T, events, units, labels, dict(site_start), dict(skipped=skipped, excluded=excl)


def dev_data(name):
    import bpc_lreg as BL
    sci, events, units, labels = BL.nk_data() if name == 'nkhotakota' else BL.wel_data()
    taxo = read_labels(TAXO)
    T = {}
    for c, s in sci.items():
        try:
            T[c] = E.truth_of(s, taxo)
        except KeyError:
            pass
    events = [e for e in events if e[2] in T]
    start = {}
    for s, t, L in events:
        start[s] = min(start.get(s, t), t)
    cc = 'MWI' if name == 'nkhotakota' else 'NZL'
    for u in units:
        u['country'] = cc
    return T, events, [u for u in units if u['cls'] in T], labels, start, {}


def boot(site, fn, rng):
    us = np.unique(site); idx = {u: np.where(site == u)[0] for u in us}
    vals = []
    for _ in range(NB):
        pick = rng.choice(us, len(us), replace=True)
        ii = np.concatenate([idx[u] for u in pick])
        vals.append(fn(ii))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]
