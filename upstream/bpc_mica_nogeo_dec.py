"""MICA: decisions WITHOUT the geofence for the night-time sequences, from the sequence probabilities written by
prep_mica_sn_ens.py (same top-5 + combine_predictions call, enable_geofence False, no country). The decisions with the
geofence are those of prep_mica_sn_ens.py (sn_night_bursts_decisions.json 'base'). CPU. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
Labels are not read. Output: <data root>/ext_data/bpc_eval_20261109/mica_nogeo_decisions.json {seq_key: label}
"""
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
PREP = os.path.join(ROOT, 'ext_data', 'r2c_prep_mica')
OUT = os.path.join(ROOT, 'ext_data', 'bpc_eval_20261109', 'mica_nogeo_decisions.json')
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet', 'pyTorch', 'v4.0.3a', '1')


def main():
    if os.path.exists(OUT):
        sys.exit('refusing: output exists')
    from speciesnet.ensemble import SpeciesNetEnsemble
    from speciesnet.ensemble_prediction_combiner import combine_predictions
    from speciesnet.geofence_utils import geofence_animal_classification, roll_up_labels_to_first_matching_level
    ens = SpeciesNetEnsemble(MD, geofence=True)
    sn = np.load(os.path.join(PREP, 'sn_night_bursts.npz'))
    keys = [str(x) for x in sn['seq_key']]; P = sn['probs'].astype(np.float32); labels = [str(x) for x in sn['labels']]
    out = {}
    for i, k in enumerate(keys):
        top = np.argsort(-P[i])[:5]
        cl = {'classes': [labels[j] for j in top], 'scores': [float(P[i, j]) for j in top]}
        r = combine_predictions(classifications_list=[cl], detections=[{'label': 'animal', 'conf': 1.0}], country=None,
                                admin1_region=None, taxonomy_map=ens.taxonomy_map, geofence_map=ens.geofence_map,
                                enable_geofence=False, geofence_fn=geofence_animal_classification,
                                roll_up_fn=roll_up_labels_to_first_matching_level)[0]
        out[k] = r['class']
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'x', encoding='utf-8') as fh:
        json.dump(out, fh)
    print('bursts', len(out), flush=True)


if __name__ == '__main__':
    main()
