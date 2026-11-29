"""Data loader for Luxembourg (national monitoring 2020-2022, Camtrap DP).
  lux_data('human')  sequences from r2_data_mica.read_sequences on the Luxembourg package; register events = human-labelled
                     sequences of every remaining class (species, genus, family, Aves); evaluation units = human-labelled
                     sequences with SpeciesNet outputs and a species-rank class; day / night from the hour of the event
                     (19:00-05:59 = night); geofence country per site from location_country.json (lux_country_map.py).
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import os, sys, json, datetime
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
ZIP = os.path.join(ROOT, 'ext_data', 'future_data_20261110', 'camtrapdp', 'luxvalmoni20202022.zip')
PREP = os.path.join(ROOT, 'ext_data', 'r2c_prep_lux')
NOGEO = os.path.join(ROOT, 'ext_data', 'bpc_eval_lux_20261110', 'lux_nogeo_decisions.json')
CMAP = os.path.join(ROOT, 'ext_data', 'lux_meta_20261110', 'location_country.json')


def lux_data(mode, zip_path=ZIP, prep=PREP, nogeo=NOGEO, cmap=CMAP):
    import r2_data_mica as RM
    seqs, site_start, excl, models = RM.read_sequences(zip_path)
    taxon = RM.taxon_fn()
    classes = sorted({x['label_truth'] for x in seqs} - {RM.UNCL})
    T, skipped = {}, {}
    for c in classes:
        t = taxon(c)
        if t.get('kind') == 'order' or (t.get('kind') == 'class' and c != 'Aves'):
            skipped[c] = t.get('kind'); continue
        T[c] = t
    events = [(x['site'], x['t'], x['label_truth']) for x in seqs if x['human'] and x['label_truth'] in T]
    sn = np.load(os.path.join(prep, 'sn_night_bursts.npz'))
    keys = [str(x) for x in sn['seq_key']]; Pm = sn['probs'].astype(np.float64); labels = [str(x) for x in sn['labels']]
    geo = json.load(open(os.path.join(prep, 'sn_night_bursts_decisions.json'), encoding='utf-8'))['base']
    none = json.load(open(nogeo, encoding='utf-8'))
    cof = json.load(open(cmap, encoding='utf-8'))['location_country']
    byk = {x['key']: x for x in seqs}
    units = []
    for i, k in enumerate(keys):
        x = byk.get(k)
        if x is None or x['label_truth'] not in T or T[x['label_truth']].get('kind') != 'species':
            continue
        if mode != 'all' and not x['human']:
            continue
        h = x['t'].hour
        units.append(dict(site=x['site'], t=x['t'], cls=x['label_truth'], geo=geo[k][0], none=none[k], p=Pm[i],
                          tod='night' if (h >= 19 or h < 6) else 'day', country=cof.get(x['site'], 'LUX')))
    return T, events, units, labels, dict(site_start), dict(skipped=skipped, excluded=excl, mode=mode)
