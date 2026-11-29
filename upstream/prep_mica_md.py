"""MICA step 0: MegaDetector v5a (the md_v5a.0.1 weights shipped with SpeciesNet v4.0.3a) on the first three media of every
night-time non-empty sequence. Species labels are not read. GPU by default. Run in an environment with the speciesnet package 5.0.6 and the model v4.0.3a (see README.md in this folder).
  python prep_mica_md.py run        [resumable, appends]
  python prep_mica_md.py finalize   [once every listed public medium is done]
Options: --images DIR --media CSV --out DIR.
Outputs: <out>/md_partial.jsonl, and at finalize <out>/md_v5a_results.json (detections with conf >= 0.05, bbox = normalised
x, y, w, h) and <out>/md_summary.json (counts only).
"""
import os, sys, json, csv, time, argparse

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
SN = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet', 'pyTorch', 'v4.0.3a', '1')
KEEP_CONF, BOX_CONF = 0.05, 0.6


def args():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=('run', 'finalize'))
    ap.add_argument('--images', default=os.path.join(ROOT, 'ext_data', 'mica_night_20261108', 'images'))
    ap.add_argument('--media', default=os.path.join(ROOT, 'ext_data', 'mica_meta_20261108', 'mica_night_first3_media.csv'))
    ap.add_argument('--out', default=os.path.join(ROOT, 'ext_data', 'mica_md_20261108'))
    return ap.parse_args()


def listed(media_csv):
    return [r for r in csv.DictReader(open(media_csv, encoding='utf-8')) if r['filePublic'].strip().lower() == 'true']


def done_ids(part):
    if not os.path.exists(part):
        return set()
    out = set()
    for line in open(part, encoding='utf-8'):
        line = line.strip()
        if line:
            out.add(json.loads(line)['file'])
    return out


def run(a):
    import torch
    from PIL import Image
    from speciesnet.detector import SpeciesNetDetector
    os.makedirs(a.out, exist_ok=True)
    part = os.path.join(a.out, 'md_partial.jsonl')
    todo = [r['mediaID'] for r in listed(a.media)]
    have = done_ids(part)
    todo = [m for m in todo if m not in have and os.path.exists(os.path.join(a.images, m + '.jpg'))]
    print('to process now:', len(todo), '(already done {})'.format(len(have)), flush=True)
    det = SpeciesNetDetector(SN)
    print('device', det.device, flush=True)
    t0 = time.time()
    with open(part, 'a', encoding='utf-8') as fh:
        for n, m in enumerate(todo, 1):
            try:
                with Image.open(os.path.join(a.images, m + '.jpg')) as im:
                    img = det.preprocess(im.convert('RGB'))
                r = det.predict(m, img)
                if r.get('failures'):
                    rec = dict(file=m, failure=','.join(r['failures']))
                else:
                    rec = dict(file=m, detections=[dict(category=str(d['category']), conf=round(float(d['conf']), 4),
                                                        bbox=[round(float(x), 5) for x in d['bbox']])
                                                   for d in r.get('detections', []) if float(d['conf']) >= KEEP_CONF])
            except Exception as e:  # noqa
                rec = dict(file=m, failure='{}: {}'.format(type(e).__name__, e))
            fh.write(json.dumps(rec) + '\n')
            if n % 500 == 0:
                fh.flush()
                print('{} / {}  {:.1f} min'.format(n, len(todo), (time.time() - t0) / 60), flush=True)
    print('run done {:.1f} min'.format((time.time() - t0) / 60), flush=True)


def finalize(a):
    part = os.path.join(a.out, 'md_partial.jsonl')
    OUT_J, OUT_S = os.path.join(a.out, 'md_v5a_results.json'), os.path.join(a.out, 'md_summary.json')
    if os.path.exists(OUT_J) or os.path.exists(OUT_S):
        sys.exit('refusing: output exists')
    rows = listed(a.media)
    recs = {}
    for line in open(part, encoding='utf-8'):
        line = line.strip()
        if line:
            r = json.loads(line); recs[r['file']] = r                      # the last line of a medium wins
    missing = [r['mediaID'] for r in rows if r['mediaID'] not in recs]
    if missing:
        sys.exit('not finished: {} listed public media without a result (e.g. {})'.format(len(missing), missing[:3]))
    ev_of = {r['mediaID']: r['eventID'] for r in rows}
    imgs = [recs[r['mediaID']] for r in rows]
    fail = [x for x in imgs if 'failure' in x]
    boxed = [x for x in imgs if any(d['category'] == '1' and d['conf'] >= BOX_CONF for d in x.get('detections', []))]
    summary = dict(n_media=len(imgs), n_failures=len(fail), failure_kinds=sorted({x['failure'].split(':')[0] for x in fail}),
                   n_media_with_animal_box_ge06=len(boxed), n_sequences=len({ev_of[x['file']] for x in imgs}),
                   n_sequences_with_animal_box_ge06=len({ev_of[x['file']] for x in boxed}))
    with open(OUT_J, 'x', encoding='utf-8') as fh:
        json.dump(dict(info=dict(detector='MegaDetector v5a (md_v5a.0.1 via SpeciesNet v4.0.3a)', keep_conf=KEEP_CONF,
                                 bbox='normalised x, y, w, h'), images=imgs), fh)
    with open(OUT_S, 'x', encoding='utf-8') as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary, indent=1), flush=True)


if __name__ == '__main__':
    a = args()
    run(a) if a.mode == 'run' else finalize(a)
