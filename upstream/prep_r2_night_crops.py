"""Wellington step 1: crop every night-time image with its MegaDetector v5a highest-confidence animal box of conf >= 0.6
(detections distributed with the dataset; box clipped to the image, skipped if a side < 16 px; full-resolution PNG).
Annotation labels are not read (only file name, seq_id, location, frame). 2 worker processes, CPU only. Also records a
per-image infrared flag (channel std < 8 on the image downscaled 8x), for description only.
Outputs (new folder): <data root>/ext_data/r2_prep_20261107/crops_night/<image_id>.png and night_crops_meta.json
(one row per night image, cropped or not)
"""
import os
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_v] = '1'
import sys, json, time, zipfile, datetime
from multiprocessing import Pool
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
SRC = os.path.join(ROOT, 'ext_data', 'wellington_night_20261106')
OUT = os.path.join(ROOT, 'ext_data', 'r2_prep_20261107')
CROPS = os.path.join(OUT, 'crops_night')
META = os.path.join(OUT, 'night_crops_meta.json')
CONF, LANES = 0.6, 2


def fname_dt(fn):
    s = os.path.basename(fn)[:10]
    return datetime.datetime(2000 + int(s[4:6]), int(s[2:4]), int(s[0:2]), int(s[6:8]), int(s[8:10])).isoformat()


def work(rec):
    out = dict(rec)
    best = rec.pop('_best')
    out.pop('_best', None)
    if best is None:
        out['status'] = 'no_box'
        return out
    dst = os.path.join(CROPS, rec['image_id'] + '.png')
    try:
        with Image.open(os.path.join(SRC, 'images', rec['file_name'])) as im:
            img = im.convert('RGB')
        a = np.asarray(img.reduce(8), dtype=np.float32)   # 8x box-downscaled (speed; description-only flag)
        out['is_infrared_r8'] = bool(float(np.mean(np.std(a, axis=2))) < 8.0)
        W, H = img.size
        x, y, w, h = best['bbox']
        box = (max(0, int(x * W)), max(0, int(y * H)), min(W, int((x + w) * W)), min(H, int((y + h) * H)))
        if box[2] - box[0] < 16 or box[3] - box[1] < 16:
            out['status'] = 'tiny'
            return out
        crop = img.crop(box)
        with open(dst, 'xb') as fh:
            crop.save(fh, format='PNG', compress_level=1)   # lossless; level only affects speed
        out.update(status='ok', crop_size=[box[2] - box[0], box[3] - box[1]])
        return out
    except Exception as e:  # noqa
        out['status'] = 'error: {}: {}'.format(type(e).__name__, e)
        return out


def main():
    print('will write (mode x):', CROPS, META, flush=True)
    if os.path.exists(META) or os.path.exists(CROPS):
        sys.exit('refusing: output exists')
    names = [l.strip() for l in open(os.path.join(SRC, 'filelist.txt')) if l.strip()]
    want = set(names)
    d = json.load(zipfile.ZipFile(os.path.join(ROOT, 'dataset', 'wellington', 'wellington_camera_traps.json.zip')).open('wellington_camera_traps.json'))
    imgs = {i['file_name']: i for i in d['images'] if i['file_name'] in want}   # images only; annotations not read
    del d
    z = zipfile.ZipFile(os.path.join(ROOT, 'dataset', 'wellington', 'wellington_mdv5a.json.zip'))
    md = json.loads(z.read(z.namelist()[0]))
    best = {}
    for im in md['images']:
        f = im['file'].split('/')[-1]
        if f not in want:
            continue
        ds = [x for x in im.get('detections') or [] if x['category'] == '1' and x['conf'] >= CONF]
        best[f] = (max(ds, key=lambda x: x['conf']), len(ds)) if ds else (None, 0)
    del md
    assert len(imgs) == len(names) and len(best) == len(names)
    recs = []
    for f in names:
        i = imgs[f]; b, nb = best[f]
        recs.append(dict(image_id=i['id'], file_name=f, location=str(i['location']), seq_id=str(i['seq_id']),
                         seq_key='{}|{}'.format(i['location'], i['seq_id']), frame=int(i['frame_num']),
                         datetime_fname=fname_dt(f), det_conf=None if b is None else b['conf'],
                         bbox=None if b is None else b['bbox'], n_boxes_ge06=nb, _best=b))
    os.makedirs(CROPS)
    t0 = time.time(); rows = []
    with Pool(LANES) as pool:
        for k, r in enumerate(pool.imap(work, recs, chunksize=32), 1):
            rows.append(r)
            if k % 2000 == 0:
                print('{} / {}  {:.1f} min'.format(k, len(recs), (time.time() - t0) / 60), flush=True)
    st = {}
    for r in rows:
        key = r['status'].split(':')[0]; st[key] = st.get(key, 0) + 1
    print('status', st, 'minutes', round((time.time() - t0) / 60, 1), flush=True)
    with open(META, 'x', encoding='utf-8') as fh:
        json.dump(dict(rule='MDv5a highest-conf animal box, conf >= 0.6, clipped, side >= 16 px, PNG full-res crop',
                       status_counts=st, rows=rows), fh)


if __name__ == '__main__':
    main()
