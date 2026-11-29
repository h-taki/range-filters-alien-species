"""Wellington, night-time bursts: what the default geofence for New Zealand does, without new inference (Results,
"Restriction in images"). CPU. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
Input: <data root>/ext_data/r2_prep_20261107/sn_night_bursts.npz (burst probability = mean of the crop softmax vectors).
For every burst, its top-5 classes go through SpeciesNet's combine_predictions with a detection
{'label': 'animal', 'conf': 1.0} (as prep_r2_night_sn_ens.py), (1) geofence on, country NZL (must equal the existing
'base' decisions) and (2) geofence off. Each decision is categorised against the annotation
(probe_p0_speciesnet_eval.categorise; rats merged to Rattus; Mustelidae, Cervidae, Aves are class-level truths).
Reported per class: (a) species correct without the geofence and (b) the transition without -> with the geofence.
Output: <data root>/ext_data/bpc_wellington_20261109/wellington_geo.json
"""
import os, sys, json, zipfile, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
PREP = os.path.join(ROOT, 'ext_data', 'r2_prep_20261107')
OUT = os.path.join(ROOT, 'ext_data', 'bpc_wellington_20261109', 'wellington_geo.json')
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet', 'pyTorch', 'v4.0.3a', '1')
MERGE = {'rat': 'Rattus', 'ship rat': 'Rattus', 'norway rat': 'Rattus'}
SCI = {'bird': 'Aves', 'cat': 'Felis catus', 'deer': 'Cervidae', 'dog': 'Canis familiaris', 'goat': 'Capra', 'hare': 'Lepus europaeus',
       'hedgehog': 'Erinaceus europaeus', 'mouse': 'Mus musculus', 'mustelid': 'Mustelidae', 'pig': 'Sus scrofa',
       'possum': 'Trichosurus vulpecula', 'rabbit': 'Oryctolagus cuniculus', 'Rattus': 'Rattus'}


def main():
    if os.path.exists(OUT):
        sys.exit('refusing: output exists')
    import probe_p0_speciesnet_eval as E
    from probe_p0_speciesnet_labels import read_labels, TAXO
    from speciesnet.ensemble import SpeciesNetEnsemble
    from speciesnet.ensemble_prediction_combiner import combine_predictions
    from speciesnet.geofence_utils import geofence_animal_classification, roll_up_labels_to_first_matching_level
    ens = SpeciesNetEnsemble(MD, geofence=True)
    taxo = read_labels(TAXO)
    T = {c: E.truth_of(s, taxo) for c, s in SCI.items()}
    d = json.load(zipfile.ZipFile(os.path.join(ROOT, 'dataset', 'wellington', 'wellington_camera_traps.json.zip')).open('wellington_camera_traps.json'))
    cats = {c['id']: c['name'] for c in d['categories']}
    lab = {a['image_id']: cats[a['category_id']] for a in d['annotations']}
    seql = {}
    for im in d['images']:
        k = '{}|{}'.format(im['location'], im['seq_id'])
        if k not in seql:
            L = lab[im['id']]; seql[k] = MERGE.get(L, L)
    sn = np.load(os.path.join(PREP, 'sn_night_bursts.npz'))
    keys = [str(x) for x in sn['seq_key']]; P = sn['probs'].astype(np.float32); labels = [str(x) for x in sn['labels']]
    base = json.load(open(os.path.join(PREP, 'sn_night_bursts_decisions.json'), encoding='utf-8'))['base']
    rows, mism = [], 0
    for i, k in enumerate(keys):
        c = seql.get(k)
        if c not in SCI:
            continue
        top = np.argsort(-P[i])[:5]
        cl = {'classes': [labels[j] for j in top], 'scores': [float(P[i, j]) for j in top]}
        dec = {}
        for name, country, geo in (('geo_NZL', 'NZL', True), ('nogeo', None, False)):
            r = combine_predictions(classifications_list=[cl], detections=[{'label': 'animal', 'conf': 1.0}], country=country,
                                    admin1_region=None, taxonomy_map=ens.taxonomy_map, geofence_map=ens.geofence_map,
                                    enable_geofence=geo, geofence_fn=geofence_animal_classification,
                                    roll_up_fn=roll_up_labels_to_first_matching_level)[0]
            dec[name] = (r['class'], r['source'])
        if dec['geo_NZL'][0] != base[k][0]:
            mism += 1
        rows.append(dict(key=k, cls=c, geo=dec['geo_NZL'][0], geo_src=dec['geo_NZL'][1], nogeo=dec['nogeo'][0],
                         cat_geo=E.categorise(dec['geo_NZL'][0], T[c]), cat_nogeo=E.categorise(dec['nogeo'][0], T[c])))
    res = {'n_bursts': len(rows), 'geo_mismatch_vs_existing_base': mism, 'per_class': {}}
    for c in SCI:
        R = [r for r in rows if r['cls'] == c]
        if not R:
            continue
        n = len(R)
        tr = collections.Counter((r['cat_nogeo'], r['cat_geo']) for r in R)
        lost = [r for r in R if r['cat_nogeo'] == 'species' and r['cat_geo'] != 'species']
        res['per_class'][c] = dict(
            n=n, species_correct_nogeo=100 * sum(r['cat_nogeo'] == 'species' for r in R) / n,
            species_correct_geo=100 * sum(r['cat_geo'] == 'species' for r in R) / n,
            wrong_species_nogeo=100 * sum(r['cat_nogeo'] == 'wrong_species' for r in R) / n,
            wrong_species_geo=100 * sum(r['cat_geo'] == 'wrong_species' for r in R) / n,
            geofenced=100 * sum('geofence' in r['geo_src'] for r in R) / n,
            lost_by_geofence=len(lost), lost_to=dict(collections.Counter(r['cat_geo'] for r in lost)),
            lost_outputs=collections.Counter(r['geo'].split(';')[-1] for r in lost).most_common(5),
            geo_outputs=collections.Counter(r['geo'].split(';')[-1] for r in R).most_common(6),
            nogeo_outputs=collections.Counter(r['nogeo'].split(';')[-1] for r in R).most_common(6),
            transitions={'{}->{}'.format(a, b): v for (a, b), v in tr.most_common()})
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'x', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1)
    print('bursts', len(rows), 'mismatch vs base', mism)
    for c, v in res['per_class'].items():
        print(c, v['n'], 'sp nogeo {:.1f} geo {:.1f} | wrong sp nogeo {:.1f} geo {:.1f} | geofenced {:.1f} | lost {}'.format(
            v['species_correct_nogeo'], v['species_correct_geo'], v['wrong_species_nogeo'], v['wrong_species_geo'], v['geofenced'], v['lost_by_geofence']),
            v['lost_to'], v['lost_outputs'][:3], '| geo out', v['geo_outputs'][:3])


if __name__ == '__main__':
    main()
