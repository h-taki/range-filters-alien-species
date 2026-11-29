"""Wellington step 2b: sequence-level SpeciesNet decisions with the geofence. Burst = night-time sequence
(location|seq_id); burst probability = mean of the crop softmax vectors (prep_r2_night_sn.py); its top-5 classes go through
SpeciesNet's combine_predictions with a detection {'label': 'animal', 'conf': 1.0}, geofence on, country NZL.
Only the variant 'base' (the released geofence) is used in this paper; the variants 'hole_*' (the geofence with one more
species blocked) were written for another analysis and are not used. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
Output: <data root>/ext_data/r2_prep_20261107/sn_night_bursts.npz (seq_key, probs float16, labels) and
sn_night_bursts_decisions.json ({variant: {seq_key: [label, score, source]}})
"""
import os, sys, json, copy, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
P = os.path.join(ROOT, 'ext_data', 'r2_prep_20261107')
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet',
                  'pyTorch', 'v4.0.3a', '1')
OUT_N, OUT_J = os.path.join(P, 'sn_night_bursts.npz'), os.path.join(P, 'sn_night_bursts_decisions.json')
HOLES = {'hole_cat': lambda g, s: g == 'felis' and s == 'catus',
         'hole_hedgehog': lambda g, s: g == 'erinaceus' and s == 'europaeus',
         'hole_mouse': lambda g, s: g == 'mus'}


def main():
    print('will write (mode x):', OUT_N, OUT_J, flush=True)
    if os.path.exists(OUT_N) or os.path.exists(OUT_J):
        sys.exit('refusing: output exists')
    from speciesnet.ensemble import SpeciesNetEnsemble
    from speciesnet.ensemble_prediction_combiner import combine_predictions
    from speciesnet.geofence_utils import geofence_animal_classification, roll_up_labels_to_first_matching_level, get_full_class_string
    ens = SpeciesNetEnsemble(MD, geofence=True)
    d = np.load(os.path.join(P, 'sn_night_crops.npz'))
    ids, Pc, labels = [str(x) for x in d['image_id']], d['probs'].astype(np.float32), [str(x) for x in d['labels']]
    rows = {r['image_id']: r for r in json.load(open(os.path.join(P, 'night_crops_meta.json'), encoding='utf-8'))['rows']}
    key = np.array([rows[i]['seq_key'] for i in ids])
    useq = sorted(set(key))
    pos = {}
    for j, k in enumerate(key):
        pos.setdefault(k, []).append(j)
    PB = np.stack([Pc[pos[s]].mean(0) for s in useq])
    gmaps = {'base': ens.geofence_map}
    for name, fn in HOLES.items():
        g = copy.deepcopy(ens.geofence_map); hit = []
        for l in labels:
            f = l.split(';')
            if len(f) >= 6 and fn(f[4], f[5]):
                fcs = get_full_class_string(l)
                rule = dict(g.get(fcs, {}))
                rule['block'] = dict(rule.get('block') or {}); rule['block']['NZL'] = []
                g[fcs] = rule; hit.append(l)
        print(name, 'blocked:', hit, flush=True)
        assert hit
        gmaps[name] = g
    dec = {}
    t0 = time.time()
    for name, g in gmaps.items():
        out = {}
        for b, s in enumerate(useq):
            top = np.argsort(-PB[b])[:5]
            cl = {'classes': [labels[i] for i in top], 'scores': [float(PB[b, i]) for i in top]}
            r = combine_predictions(classifications_list=[cl], detections=[{'label': 'animal', 'conf': 1.0}],
                                    country='NZL', admin1_region=None, taxonomy_map=ens.taxonomy_map,
                                    geofence_map=g, enable_geofence=True,
                                    geofence_fn=geofence_animal_classification,
                                    roll_up_fn=roll_up_labels_to_first_matching_level)[0]
            out[s] = [r['class'], float(r['score']), r['source']]
        dec[name] = out
        print(name, len(out), 'bursts', round(time.time() - t0), 's', flush=True)
    with open(OUT_N, 'xb') as fh:
        np.savez_compressed(fh, seq_key=np.array(useq), probs=PB.astype(np.float16), labels=np.array(labels))
    with open(OUT_J, 'x', encoding='utf-8') as fh:
        json.dump(dec, fh)


if __name__ == '__main__':
    main()
