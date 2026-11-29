"""Wellington, daytime (colour) sequences of selected classes: full SpeciesNet with and without the geofence (Results,
"Restriction in images"; 1,417 sequences). Sequences per label (seeded, RandomState(20261109)): possum all (122), mouse
all (267), rabbit 500 of 1,385, mustelid all (8), hare all (55); controls allowed in NZL: rat + ship rat + norway rat all
(99), hedgehog all (166), cat 200. All frames of each sequence go through full SpeciesNet (MegaDetector v5a -> classifier
-> ensemble, default thresholds), country NZL (geofence on) and none (geofence off). Sequence decision = the frame whose
top animal detection is the most confident (bpc_seq_eval.py). GPU. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
Outputs: <data root>/ext_data/bpc_wellington_20261109/day_{sel.json, sn_NZL.json, sn_none.json}
"""
import os, sys, json, zipfile, collections, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
DAY = os.path.join(ROOT, 'ext_data', 'wellington_day_20261107')
P = os.path.join(ROOT, 'ext_data', 'bpc_wellington_20261109')
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet', 'pyTorch', 'v4.0.3a', '1')
OUTS = [os.path.join(P, 'day_' + n) for n in ('sel.json', 'sn_NZL.json', 'sn_none.json')]
CAP = {'possum': None, 'mouse': None, 'rabbit': 500, 'mustelid': None, 'hare': None, 'rat': None, 'ship rat': None,
       'norway rat': None, 'hedgehog': None, 'cat': 200}


def main():
    if any(os.path.exists(o) for o in OUTS):
        sys.exit('refusing: output exists')
    d = json.load(zipfile.ZipFile(os.path.join(ROOT, 'dataset', 'wellington', 'wellington_camera_traps.json.zip')).open('wellington_camera_traps.json'))
    cats = {c['id']: c['name'] for c in d['categories']}
    lab = {a['image_id']: cats[a['category_id']] for a in d['annotations']}
    have = {l.strip() for l in open(os.path.join(DAY, 'filelist.txt')) if l.strip()}
    seq = collections.defaultdict(list)
    for im in d['images']:
        if im['file_name'] in have:
            seq['{}|{}'.format(im['location'], im['seq_id'])].append(im['file_name'])
    by = collections.defaultdict(list)
    labseq = {}
    for im in d['images']:
        if im['file_name'] in have:
            labseq['{}|{}'.format(im['location'], im['seq_id'])] = lab[im['id']]
    for k in sorted(seq):
        by[labseq[k]].append(k)
    rng = np.random.RandomState(20261109)
    sel = {}
    for c, cap in CAP.items():
        ks = by.get(c, [])
        if cap is not None and len(ks) > cap:
            ks = [ks[i] for i in sorted(rng.choice(len(ks), cap, replace=False))]
        for k in ks:
            sel[k] = dict(label=c, files=sorted(seq[k]))
    os.makedirs(P, exist_ok=True)
    with open(OUTS[0], 'x', encoding='utf-8') as fh:
        json.dump(sel, fh)
    paths = [os.path.join(DAY, 'images', f) for v in sel.values() for f in v['files']]
    print('sequences', len(sel), collections.Counter(v['label'] for v in sel.values()), 'images', len(paths), flush=True)
    from speciesnet import SpeciesNet
    net = SpeciesNet(MD, components='all', geofence=True)
    for country, out in (('NZL', OUTS[1]), (None, OUTS[2])):
        t0 = time.time()
        res = net.predict(filepaths=paths, country=country, run_mode='single_thread', batch_size=8, progress_bars=False)
        with open(out, 'x', encoding='utf-8') as fh:
            json.dump(res, fh)
        print('full', country, len(res['predictions']), round(time.time() - t0), 's', flush=True)


if __name__ == '__main__':
    main()
