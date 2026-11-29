"""MICA / Luxembourg step 2 (python prep_r2c_sn.py mica | lux): copy of prep_r2_night_sn.py with the folder as an argument.
SpeciesNet v4.0.3a (always_crop) softmax over all 2,498 labels for every crop of step 1 (each crop is one image with a
full-image box; SpeciesNet's own preprocessing). GPU. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
Output: <data root>/ext_data/r2c_prep_<name>/sn_night_crops.npz (image_id, probs float16 [N, 2498], labels)
"""
import os, sys, json, time
import numpy as np
import torch
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet',
                  'pyTorch', 'v4.0.3a', '1')
P = os.path.join(ROOT, 'ext_data', 'r2c_prep_{}'.format(sys.argv[1]))
OUT = os.path.join(P, 'sn_night_crops.npz')
BATCH = 32


def main():
    print('will write (mode x):', OUT, flush=True)
    if os.path.exists(OUT):
        sys.exit('refusing: output exists')
    torch.set_num_threads(2)
    rows = [r for r in json.load(open(os.path.join(P, 'night_crops_meta.json'), encoding='utf-8'))['rows'] if r['status'] == 'ok']
    from speciesnet.classifier import SpeciesNetClassifier
    from speciesnet.utils import BBox
    clf = SpeciesNetClassifier(MD, device='cuda')
    labels = [clf.labels[i] for i in range(len(clf.labels))]
    ids, out = [], []
    t0 = time.time()
    for i in range(0, len(rows), BATCH):
        arrs = []
        for r in rows[i:i + BATCH]:
            img = Image.open(os.path.join(P, 'crops_night', r['image_id'] + '.png')).convert('RGB')
            arrs.append(clf.preprocess(img, bboxes=[BBox(0.0, 0.0, 1.0, 1.0)])[0].arr / 255.0)
            ids.append(r['image_id'])
        x = torch.from_numpy(np.stack(arrs).astype(np.float32)).to('cuda')
        with torch.no_grad():
            out.append(torch.softmax(clf.model(x), dim=-1).cpu().numpy().astype(np.float16))
        if (i // BATCH) % 200 == 0:
            print('{} / {}  {:.1f} min'.format(i, len(rows), (time.time() - t0) / 60), flush=True)
    Pm = np.concatenate(out)
    assert len(set(ids)) == len(ids) == len(Pm)
    with open(OUT, 'xb') as fh:
        np.savez_compressed(fh, image_id=np.array(ids), probs=Pm, labels=np.array(labels))
    print('done {} crops {:.1f} min'.format(len(ids), (time.time() - t0) / 60), flush=True)


if __name__ == '__main__':
    main()
