"""Nkhotakota (LILA BC): selection and download of the representative images. CPU + network.
  python bpc_nk_fetch.py <workers> <pause_s>
Sequences: same location within 60 s (no seq_id in the metadata). A sequence is kept if all its annotated images carry
exactly one category and that category is an animal (not empty / human). Representative frame = the frame with the
highest MegaDetector animal confidence in the detection results distributed with the dataset; it must be >= 0.6.
Night = 20:00-04:59 and grey ((|R-G|+|G-B|)/2 < 2.0 on a 256-px thumbnail); day = 07:00-17:59 and not grey. Up to 2,500
night and 2,500 day sequences, round-robin over categories (seeded). Full images are stored (SpeciesNet detects on the
whole image).
Outputs: <data root>/ext_data/bpc_nkhotakota_20261109/{images/<n>.jpg, records.jsonl}
"""
import os, sys, io, json, re, time, random, zipfile, datetime, collections, urllib.request, urllib.parse, concurrent.futures as cf
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
P = os.path.join(ROOT, 'ext_data', 'bpc_nkhotakota_20261109')
BASE = 'https://storage.googleapis.com/public-datasets-lila/nkhotakota-camera-traps/'
UA = 'research-client/1.0 (camera-trap evaluation)'
NONANIMAL = {'empty', 'human'}
TARGET = 2500


def jz(p):
    z = zipfile.ZipFile(p); n = [x for x in z.namelist() if x.endswith('.json')][0]
    return json.loads(z.read(n).replace(b'NaN', b'null'))


def candidates():
    meta = jz([os.path.join(P, 'lila_meta', f) for f in os.listdir(os.path.join(P, 'lila_meta')) if f.endswith('camera_traps.json.zip')][0])
    md = jz([os.path.join(P, 'lila_meta', f) for f in os.listdir(os.path.join(P, 'lila_meta')) if 'detections' in f][0])
    cats = {c['id']: c['name'] for c in meta['categories']}
    ann = collections.defaultdict(set)
    for a in meta['annotations']:
        ann[a['image_id']].add(cats[a['category_id']])
    best = {}
    for im in md['images']:
        b = None
        for d in im.get('detections') or []:
            if str(d.get('category')) == '1' and (b is None or d['conf'] > b['conf']):
                b = d
        best[im['file'].replace('\\', '/')] = b
    ims = sorted([i for i in meta['images'] if i.get('datetime')], key=lambda i: (str(i['location']), i['datetime']))
    seqs, cur, last = [], [], {}
    for im in ims:
        t = datetime.datetime.fromisoformat(im['datetime'])
        if cur and cur[-1]['location'] == im['location'] and (t - last['t']).total_seconds() <= 60:
            cur.append(im)
        else:
            if cur:
                seqs.append(cur)
            cur = [im]
        last = {'t': t}
    if cur:
        seqs.append(cur)
    out = []
    for s in seqs:
        labs = set().union(*[ann.get(i['id'], set()) for i in s])
        if len(labs) != 1 or next(iter(labs)) in NONANIMAL:
            continue
        lab = next(iter(labs))
        fr = [(best.get(i['file_name']), i) for i in s]
        fr = [(b, i) for b, i in fr if b is not None and b['conf'] >= 0.6]
        if not fr:
            continue
        b, i = max(fr, key=lambda x: x[0]['conf'])
        h = datetime.datetime.fromisoformat(i['datetime']).hour
        tod = 'night' if (h >= 20 or h <= 4) else 'day' if 7 <= h <= 17 else None
        if tod is None:
            continue
        out.append(dict(file=i['file_name'], label=lab, loc=i['location'], t=i['datetime'], tod=tod, conf=b['conf'],
                        seq_first=s[0]['file_name'], seq_len=len(s)))
    rnd = random.Random(20261109)
    order = {}
    for tod in ('night', 'day'):
        by = collections.defaultdict(list)
        for x in out:
            if x['tod'] == tod:
                by[x['label']].append(x)
        for v in by.values():
            rnd.shuffle(v)
        o, k = [], 0
        while any(k < len(v) for v in by.values()):
            for lab in sorted(by):
                if k < len(by[lab]):
                    o.append(by[lab][k])
            k += 1
        order[tod] = o
    return order


def fetch(c, pause):
    url = BASE + urllib.parse.quote(c['file'])
    for att in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=90) as r:
                data = r.read()
            time.sleep(pause); return data
        except Exception:  # noqa
            time.sleep(5 * (att + 1))
    time.sleep(pause); return None


def main():
    workers, pause = int(sys.argv[1]), float(sys.argv[2])
    os.makedirs(os.path.join(P, 'images'), exist_ok=True)
    order = candidates()
    print('candidates', {k: len(v) for k, v in order.items()}, flush=True)
    recp = os.path.join(P, 'records.jsonl')
    done = {}
    if os.path.exists(recp):
        for line in open(recp, encoding='utf-8'):
            r = json.loads(line); done[r['file']] = r
    cnt = collections.Counter(r['tod'] for r in done.values() if r['status'] == 'ok')
    fh = open(recp, 'a', encoding='utf-8')
    for tod, lst in order.items():
        todo = [c for c in lst if c['file'] not in done]; i = 0
        while cnt[tod] < TARGET and i < len(todo):
            batch = todo[i:i + (TARGET - cnt[tod]) + workers]; i += len(batch)
            with cf.ThreadPoolExecutor(workers) as ex:
                res = list(ex.map(lambda c: (c, fetch(c, pause)), batch))
            for c, data in res:
                rec = dict(c)
                if data is None:
                    rec['status'] = 'fail'
                else:
                    im = Image.open(io.BytesIO(data)).convert('RGB'); th = im.copy(); th.thumbnail((256, 256))
                    a = np.asarray(th, dtype=np.float32)
                    g = float((np.abs(a[..., 0] - a[..., 1]) + np.abs(a[..., 1] - a[..., 2])).mean() / 2); rec['grey'] = round(g, 3)
                    if ((tod == 'night') == (g < 2.0)) and cnt[tod] < TARGET:
                        name = '{}_{:05d}.jpg'.format(tod, cnt[tod])
                        open(os.path.join(P, 'images', name), 'wb').write(data)
                        rec['status'] = 'ok'; rec['image'] = name; cnt[tod] += 1
                    else:
                        rec['status'] = 'mismatch' if (tod == 'night') != (g < 2.0) else 'surplus'
                done[c['file']] = rec; fh.write(json.dumps(rec) + '\n')
            fh.flush()
            print(tod, cnt[tod], 'tried', i, '/', len(todo), flush=True)
    fh.close()
    print('done', dict(cnt), flush=True)


if __name__ == '__main__':
    main()
