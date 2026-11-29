"""MICA step 1: crop every listed night-time medium with its MegaDetector v5a highest-confidence animal box of
conf >= 0.6 (clipped to the image, each side >= 16 px, full-resolution PNG). Labels are not read.
seq_key = '<locationID>|<eventID>', image_id = mediaID, frame = rank of the medium in its sequence.
  python prep_mica_crops.py [--images DIR --media CSV --md JSON --out DIR]      (CPU, 2 processes)
Outputs (new folder): <out>/crops_night/<mediaID>.png, <out>/night_crops_meta.json (one row per listed medium with its
status: ok / no_box / tiny / error)
"""
import os
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_v] = '1'
import sys, json, time, csv, io, zipfile, argparse
from multiprocessing import Pool
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
CONF, LANES = 0.6, 2
ZIP = os.path.join(ROOT, 'ext_data', 'mica_meta_20261108', 'datapackage-mica-agouti-v3.zip')
_ap = argparse.ArgumentParser()
_ap.add_argument('--images', default=os.path.join(ROOT, 'ext_data', 'mica_night_20261108', 'images'))
_ap.add_argument('--media', default=os.path.join(ROOT, 'ext_data', 'mica_meta_20261108', 'mica_night_first3_media.csv'))
_ap.add_argument('--md', default=os.path.join(ROOT, 'ext_data', 'mica_md_20261108', 'md_v5a_results.json'))
_ap.add_argument('--out', default=os.path.join(ROOT, 'ext_data', 'r2c_prep_mica'))
A = _ap.parse_args() if __name__ == '__main__' else _ap.parse_args([])
CROPS, META = os.path.join(A.out, 'crops_night'), os.path.join(A.out, 'night_crops_meta.json')


def work(rec):
    best = rec.pop('_best'); src = rec.pop('_src'); dst_dir = rec.pop('_dst')      # paths travel with the record
    out = dict(rec)
    if best is None:
        out['status'] = 'no_box'; return out
    try:
        with Image.open(src) as im:
            img = im.convert('RGB')
        a = np.asarray(img.reduce(8), dtype=np.float32)
        out['is_infrared_r8'] = bool(float(np.mean(np.std(a, axis=2))) < 8.0)
        W, H = img.size
        x, y, w, h = best['bbox']
        box = (max(0, int(x * W)), max(0, int(y * H)), min(W, int((x + w) * W)), min(H, int((y + h) * H)))
        if box[2] - box[0] < 16 or box[3] - box[1] < 16:
            out['status'] = 'tiny'; return out
        with open(os.path.join(dst_dir, rec['image_id'] + '.png'), 'xb') as fh:
            img.crop(box).save(fh, format='PNG', compress_level=1)
        out.update(status='ok', crop_size=[box[2] - box[0], box[3] - box[1]])
        return out
    except Exception as e:  # noqa
        out['status'] = 'error: {}: {}'.format(type(e).__name__, e); return out


def main():
    print('will write (mode x):', CROPS, META, flush=True)
    if os.path.exists(META) or os.path.exists(CROPS):
        sys.exit('refusing: output exists')
    z = zipfile.ZipFile(ZIP)
    loc = {r['deploymentID']: r['locationID'] for r in csv.DictReader(io.TextIOWrapper(z.open('deployments.csv'), encoding='utf-8'))}
    rows = [r for r in csv.DictReader(open(A.media, encoding='utf-8')) if r['filePublic'].strip().lower() == 'true']
    md = {x['file']: x for x in json.load(open(A.md, encoding='utf-8'))['images']}
    recs = []
    for r in rows:
        m = md.get(r['mediaID'])
        ds = [] if (m is None or 'failure' in m) else [d for d in m['detections'] if d['category'] == '1' and d['conf'] >= CONF]
        b = max(ds, key=lambda d: d['conf']) if ds else None
        recs.append(dict(image_id=r['mediaID'], location=loc[r['deploymentID']], seq_id=r['eventID'],
                         seq_key='{}|{}'.format(loc[r['deploymentID']], r['eventID']), frame=int(r['rank']), time=r['timestamp'],
                         md_missing=m is None or 'failure' in m, det_conf=None if b is None else b['conf'],
                         bbox=None if b is None else b['bbox'], n_boxes_ge06=len(ds), _best=b,
                         _src=os.path.join(A.images, r['mediaID'] + '.jpg'), _dst=CROPS))
    os.makedirs(CROPS)
    t0 = time.time(); out = []
    with Pool(LANES) as pool:
        for k, r in enumerate(pool.imap(work, recs, chunksize=32), 1):
            out.append(r)
            if k % 5000 == 0:
                print('{} / {}  {:.1f} min'.format(k, len(recs), (time.time() - t0) / 60), flush=True)
    st = {}
    for r in out:
        key = r['status'].split(':')[0]; st[key] = st.get(key, 0) + 1
    st['md_missing'] = sum(r['md_missing'] for r in out)
    print('status', st, 'minutes', round((time.time() - t0) / 60, 1), flush=True)
    with open(META, 'x', encoding='utf-8') as fh:
        json.dump(dict(dataset='mica', rule='MDv5a highest-conf animal box, conf >= 0.6, clipped, side >= 16 px, PNG full-res crop',
                       status_counts=st, rows=out), fh)


if __name__ == '__main__':
    main()
