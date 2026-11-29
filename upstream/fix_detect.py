"""Sequences lost at the detection step, for the evaluation sets of the main (corrected) analysis.
MICA: candidates restricted to human-labelled sequences (C1). Nkhotakota processed set: register at the first image (C2).
Luxembourg is recomputed as a check. Output: detect_corrected.json.
  python fix_detect.py [output_dir]      (default output_dir: ./out; data root from BPC_DATA_ROOT, see README.md)
"""
import os, sys, json, collections, datetime, zipfile
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
OUTD = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, 'out')
os.makedirs(OUTD, exist_ok=True)
sys.path.insert(0, HERE); os.chdir(ROOT)
import bpc_mica_eval as BE
import bpc_review_detect_ties as DT
from bpc_lreg import BURN
out = os.path.join(OUTD, 'detect_corrected.json')
if os.path.exists(out):
    sys.exit('refusing: output exists')


def tally(cands):
    o = {}
    for grp, f in (('all', lambda n: True), ('known', lambda n: not n), ('newcomer', lambda n: n)):
        c = collections.Counter(st for n, st in cands if f(n)); tot = sum(c.values())
        o[grp] = dict(n=tot, counts=dict(c), share_no_box=100 * c.get('no_box', 0) / tot if tot else None, share_not_kept=100 * (tot - c.get('kept', 0)) / tot if tot else None)
    return o


res = {}
import r2_data_mica as RM
for name in ('mica', 'lux'):
    if name == 'mica':
        zipp, meta = None, os.path.join(ROOT, 'ext_data', 'r2c_prep_mica', 'night_crops_meta.json')
        T, events, units, labels, start, _ = BE.mica_data()
    else:
        import bpc_lux_eval as LX
        zipp, meta = LX.ZIP, os.path.join(ROOT, 'ext_data', 'r2c_prep_lux', 'night_crops_meta.json')
        T, events, units, labels, start, _ = LX.lux_data('human')
    seqs = RM.read_sequences(zipp)[0] if zipp else RM.read_sequences()[0]
    rows = collections.defaultdict(list)
    for r in json.load(open(meta, encoding='utf-8'))['rows']:
        rows[r['seq_key']].append(r)
    bys = DT.bysite_of(events); cands = []; unl = collections.Counter()
    for x in seqs:
        c = x['label_truth']
        if c not in T or not x['human'] or (name == 'lux' and T[c].get('kind') != 'species'):
            continue
        s0 = start.get(x['site'])
        if s0 is None or x['t'] < s0 + BURN:
            continue
        reg = DT.reg_of(bys, x['site'], x['t'])
        if not reg:
            continue
        if x['key'] not in rows:
            unl['newcomer' if c not in reg else 'known'] += 1; continue
        cands.append((c not in reg, DT.seq_status(rows[x['key']])))
    res[name] = dict(candidates=tally(cands), not_in_crop_list=dict(unl))
    print(name, json.dumps(res[name]), flush=True)
# Nkhotakota fetched set with the first-image time
import bpc_lreg as BL, bpc_nk_recount as NR, bpc_seq_eval as SE
BL.nk_data = NR.patched_nk_data()
T, events, units, labels, start, _ = BE.dev_data('nkhotakota')
P = os.path.join(ROOT, 'ext_data', 'bpc_nkhotakota_20261109'); Lm = os.path.join(P, 'lila_meta')
z = zipfile.ZipFile([os.path.join(Lm, f) for f in os.listdir(Lm) if f.endswith('camera_traps.json.zip')][0])
meta = json.loads(z.read(z.namelist()[0]))
ims = sorted([i for i in meta['images'] if i.get('datetime')], key=lambda i: (str(i['location']), i['datetime']))
first_of = {}; cur, last = [], None
def flush(cur):
    t0 = datetime.datetime.fromisoformat(cur[0]['datetime'])
    for im in cur:
        k = (str(im['location']), datetime.datetime.fromisoformat(im['datetime']))
        first_of[k] = min(first_of.get(k, t0), t0)
for im in ims:
    t = datetime.datetime.fromisoformat(im['datetime'])
    if cur and cur[-1]['location'] == im['location'] and (t - last).total_seconds() <= 60:
        cur.append(im)
    else:
        if cur:
            flush(cur)
        cur = [im]
    last = t
if cur:
    flush(cur)
recs = [json.loads(l) for l in open(os.path.join(P, 'records.jsonl'), encoding='utf-8')]
ok = [r for r in recs if r['status'] == 'ok']
dec = SE.seq_decisions({r['file']: dict(label=r['label'], files=[r['image']]) for r in ok}, os.path.join(P, 'images'),
                       os.path.join(P, 'sn_full_MWI.json'), os.path.join(P, 'sn_full_none.json'))
tz = np.load(os.path.join(P, 'sn_topcrop.npz')); pidx = {str(x): j for j, x in enumerate(tz['image'])}; Pm = tz['probs']
bys = DT.bysite_of(events); fetched = []
for r in ok:
    if r['label'] not in T:
        continue
    site = str(r['loc']); t = first_of[(site, datetime.datetime.fromisoformat(r['t']))]
    s0 = start.get(site)
    if s0 is None or t < s0 + BURN:
        continue
    reg = DT.reg_of(bys, site, t)
    if not reg:
        continue
    drop = dec.get(r['file']) is None or np.isnan(Pm[pidx[r['image']]].astype(np.float64)).any()
    fetched.append((r['label'] not in reg, 'sn_no_animal_or_no_crop' if drop else 'kept'))
res['nkhotakota_fetched'] = tally(fetched)
res['nkhotakota_ok_in_T'] = sum(r['label'] in T for r in ok)
print('nk', json.dumps(res['nkhotakota_fetched']), res['nkhotakota_ok_in_T'], flush=True)
json.dump(res, open(out, 'w', encoding='utf-8'), indent=1)
