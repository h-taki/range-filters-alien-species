"""MICA step 2b: sequence-level SpeciesNet decisions with the geofence. Sequence probability = mean of the crop softmax
vectors (prep_r2c_sn.py mica); its top-5 classes go through SpeciesNet's combine_predictions with a detection
{'label': 'animal', 'conf': 1.0}, geofence on (released map). Country per site from the locationName prefix:
'B_' and 'Mica ...' -> BEL (all Mica sites lie in Belgium, lat 50.7-51.3, lon 3.5-4.0), 'NL_' -> NLD, 'D_' -> DEU; any
other prefix stops the run. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
  python prep_mica_sn_ens.py [prep_dir]
Output: <prep>/sn_night_bursts.npz (seq_key, probs float16, labels), sn_night_bursts_decisions.json
({'base': {seq_key: [label, score, source]}})
"""
import os, sys, json, time, csv, io, zipfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
P = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'ext_data', 'r2c_prep_mica')
ZIP = os.path.join(ROOT, 'ext_data', 'mica_meta_20261108', 'datapackage-mica-agouti-v3.zip')
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet',
                  'pyTorch', 'v4.0.3a', '1')
OUT_N, OUT_J = os.path.join(P, 'sn_night_bursts.npz'), os.path.join(P, 'sn_night_bursts_decisions.json')


def country_of_location():
    z = zipfile.ZipFile(ZIP)
    out = {}
    for r in csv.DictReader(io.TextIOWrapper(z.open('deployments.csv'), encoding='utf-8')):
        n = r['locationName']
        c = 'BEL' if (n.startswith('B_') or n.startswith('Mica')) else 'NLD' if n.startswith('NL_') else 'DEU' if n.startswith('D_') else None
        assert c is not None, ('unknown location prefix', n)
        assert out.get(r['locationID'], c) == c, ('location in two countries', r['locationID'])
        out[r['locationID']] = c
    return out


def main():
    print('will write (mode x):', OUT_N, OUT_J, flush=True)
    if os.path.exists(OUT_N) or os.path.exists(OUT_J):
        sys.exit('refusing: output exists')
    from speciesnet.ensemble import SpeciesNetEnsemble
    from speciesnet.ensemble_prediction_combiner import combine_predictions
    from speciesnet.geofence_utils import geofence_animal_classification, roll_up_labels_to_first_matching_level
    cof = country_of_location()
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
    out = {}
    t0 = time.time()
    for b, s in enumerate(useq):
        top = np.argsort(-PB[b])[:5]
        cl = {'classes': [labels[i] for i in top], 'scores': [float(PB[b, i]) for i in top]}
        r = combine_predictions(classifications_list=[cl], detections=[{'label': 'animal', 'conf': 1.0}],
                                country=cof[s.split('|')[0]], admin1_region=None, taxonomy_map=ens.taxonomy_map,
                                geofence_map=ens.geofence_map, enable_geofence=True,
                                geofence_fn=geofence_animal_classification,
                                roll_up_fn=roll_up_labels_to_first_matching_level)[0]
        out[s] = [r['class'], float(r['score']), r['source']]
    print('base', len(out), 'bursts', round(time.time() - t0), 's', flush=True)
    with open(OUT_N, 'xb') as fh:
        np.savez_compressed(fh, seq_key=np.array(useq), probs=PB.astype(np.float16), labels=np.array(labels))
    with open(OUT_J, 'x', encoding='utf-8') as fh:
        json.dump({'base': out}, fh)


if __name__ == '__main__':
    main()
