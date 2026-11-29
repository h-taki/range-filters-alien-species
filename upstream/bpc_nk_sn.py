"""SpeciesNet on the Nkhotakota representative images (bpc_nk_fetch.py). GPU. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
 (a) full SpeciesNet (MegaDetector v5a -> classifier -> ensemble), default thresholds, country MWI and none
 (b) full classifier softmax on the crop of SpeciesNet's own top animal detection (from run (a), country none), saved
     for the restricted comparisons (candidate maximum, ancestor mapping); images without an animal detection get NaN
Outputs (refuses if any exists): <data root>/ext_data/bpc_nkhotakota_20261109/{sn_full_MWI.json, sn_full_none.json, sn_topcrop.npz}
"""
import os, sys, json, time
import numpy as np
import torch
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
P = os.path.join(ROOT, 'ext_data', 'bpc_nkhotakota_20261109')
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet',
                  'pyTorch', 'v4.0.3a', '1')
OUTS = [os.path.join(P, n) for n in ('sn_full_MWI.json', 'sn_full_none.json', 'sn_topcrop.npz')]


def main():
    if any(os.path.exists(p) for p in OUTS):
        sys.exit('refusing: an output exists')
    recs = [json.loads(l) for l in open(os.path.join(P, 'records.jsonl'), encoding='utf-8')]
    ok = [r for r in recs if r['status'] == 'ok']
    paths = [os.path.join(P, 'images', r['image']) for r in ok]
    from speciesnet import SpeciesNet
    from speciesnet.classifier import SpeciesNetClassifier
    from speciesnet.utils import BBox
    net = SpeciesNet(MD, components='all', geofence=True)
    full = {}
    for country, out in (('MWI', OUTS[0]), (None, OUTS[1])):
        t0 = time.time()
        res = net.predict(filepaths=paths, country=country, run_mode='single_thread', batch_size=8, progress_bars=False)
        with open(out, 'x', encoding='utf-8') as fh:
            json.dump(res, fh)
        full[country] = res
        print('full', country, len(res['predictions']), 'images', round(time.time() - t0), 's', flush=True)
    del net
    clf = SpeciesNetClassifier(MD, device='cuda')
    labels = [clf.labels[i] for i in range(len(clf.labels))]
    pred = {os.path.normcase(os.path.abspath(p['filepath'])): p for p in full[None]['predictions']}
    Pm = np.full((len(paths), len(labels)), np.nan, np.float32); boxes = []
    for i, pth in enumerate(paths):
        p = pred.get(os.path.normcase(os.path.abspath(pth)), {})
        dets = [d for d in p.get('detections', []) if d.get('label') == 'animal']
        if not dets:
            boxes.append([np.nan] * 5); continue
        d = max(dets, key=lambda x: x['conf']); boxes.append(list(d['bbox']) + [d['conf']])
        img = Image.open(pth).convert('RGB')
        arr = clf.preprocess(img, bboxes=[BBox(*d['bbox'])])[0].arr / 255.0
        with torch.no_grad():
            Pm[i] = torch.softmax(clf.model(torch.from_numpy(arr[None].astype(np.float32)).to('cuda')), dim=-1).cpu().numpy()[0]
        if i % 1000 == 0:
            print('crop', i, flush=True)
    with open(OUTS[2], 'xb') as fh:
        np.savez_compressed(fh, image=np.array([r['image'] for r in ok]), probs=Pm.astype(np.float16), labels=np.array(labels),
                            box=np.array(boxes, np.float32))
    print('done', len(paths), flush=True)


if __name__ == '__main__':
    main()
