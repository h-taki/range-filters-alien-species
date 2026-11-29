"""Sequences lost at the detection step, and ties of the alert score (Online Resource 1, "Detection and ties").
No new inference; existing outputs and the loaders only. The values for MICA, Luxembourg and the processed Nkhotakota
sequences in the paper come from fix_detect.py and fix_analyze.py (corrected evaluation sets); this script is the source
of the Wellington values and of the share of all Nkhotakota sequences without a box, and it provides bysite_of, reg_of and
seq_status to fix_detect.py.
1. Candidate sequences = the sequences that pass every unit rule of the loader EXCEPT having SpeciesNet outputs (class in
   the evaluated classes; Luxembourg: human-labelled and species-level; listed in the crop step's media list), after the
   14-day set-up period, with a non-empty register. Status from the crop step's per-image rows (MegaDetector v5a, highest
   animal box, conf >= 0.6, side >= 16 px): kept (>= 1 crop) / no_box (every listed image processed, no box >= 0.6) /
   tiny_or_error / md_missing. Luxembourg: candidates whose media are not in the crop list are counted apart.
   Nkhotakota differs (sampled set, detections distributed with the dataset): (a) pool = every sequence with one animal
   class of the evaluated classes, night/day by the first frame's hour (20-04 / 07-17), after the set-up period, non-empty
   register: share with no frame of animal conf >= 0.6; (b) the fetched sequences: share dropped by the loader.
2. Alert ties. Score = log(max(mass inside the register, 1e-12)). Share of evaluation units whose score equals that of
   another unit, share with mass exactly 0, and the recall of unregistered sequences at 2-30% under 100 random orders of
   the tied units (np.lexsort with a uniform key, RandomState(20261111)).
  python bpc_review_detect_ties.py     Output: <data root>/ext_data/bpc_review_detect_20261111/detect_ties.json
"""
import os, sys, json, bisect, collections, datetime, zipfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
import probe_p0_speciesnet_eval as E
from probe_p9_mask_audit import exclusive_masks
import bpc_mica_eval as BE
from bpc_lreg import BURN

OUT = os.path.join(ROOT, 'ext_data', 'bpc_review_detect_20261111', 'detect_ties.json')


def bysite_of(events):
    b = collections.defaultdict(list)
    for s, t, L in events:
        b[s].append((t, L))
    for s in b:
        b[s].sort()
    return b


def reg_of(bysite, s, t):
    v = bysite.get(s, []); j = bisect.bisect_left(v, (t, ''))
    return {L for _, L in v[:j]}


def seq_status(rows):
    st = [r['status'].split(':')[0] for r in rows]
    if 'ok' in st:
        return 'kept'
    if any(r.get('md_missing') for r in rows):
        return 'md_missing'
    if all(s == 'no_box' for s in st):
        return 'no_box'
    return 'tiny_or_error'


def tally(cands):
    """cands: list of (newcomer, status)."""
    out = {}
    for grp, f in (('all', lambda n: True), ('known', lambda n: not n), ('newcomer', lambda n: n)):
        c = collections.Counter(st for n, st in cands if f(n)); tot = sum(c.values())
        out[grp] = dict(n=tot, **{k: int(v) for k, v in c.items()},
                        share_no_box=round(100 * c.get('no_box', 0) / tot, 2) if tot else None,
                        share_not_kept=round(100 * (tot - c.get('kept', 0)) / tot, 2) if tot else None)
    return out


def detection_cameratrap(name):
    import r2_data_mica as RM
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
    bys = bysite_of(events); cands, unlisted = [], collections.Counter()
    for x in seqs:
        c = x['label_truth']
        if c not in T or (name == 'lux' and (not x['human'] or T[c].get('kind') != 'species')):
            continue
        s0 = start.get(x['site'])
        if s0 is None or x['t'] < s0 + BURN:
            continue
        reg = reg_of(bys, x['site'], x['t'])
        if not reg:
            continue
        if x['key'] not in rows:
            unlisted['newcomer' if c not in reg else 'known'] += 1; continue
        cands.append((c not in reg, seq_status(rows[x['key']])))
    return dict(candidates=tally(cands), not_in_crop_list=dict(unlisted))


def detection_wellington():
    import bpc_lreg as BL
    T, events, units, labels, start, _ = BE.dev_data('wellington')
    import bpc_seq_eval as SE
    sci = dict(SE.WEL_SCI); [sci.pop(k) for k in ('rat', 'ship rat', 'norway rat')]; sci['Rattus'] = 'Rattus'
    merge = {'rat': 'Rattus', 'ship rat': 'Rattus', 'norway rat': 'Rattus'}
    d = json.load(zipfile.ZipFile(os.path.join(ROOT, 'dataset', 'wellington', 'wellington_camera_traps.json.zip')).open('wellington_camera_traps.json'))
    cats = {c['id']: c['name'] for c in d['categories']}
    lab = {a['image_id']: cats[a['category_id']] for a in d['annotations']}
    seq = collections.defaultdict(list)
    for im in d['images']:
        seq['{}|{}'.format(im['location'], im['seq_id'])].append(im)
    rows = collections.defaultdict(list)
    for r in json.load(open(os.path.join(ROOT, 'ext_data', 'r2_prep_20261107', 'night_crops_meta.json'), encoding='utf-8'))['rows']:
        rows[r['seq_key']].append(r)
    fdt = lambda fn: datetime.datetime(2000 + int(fn[4:6]), int(fn[2:4]), int(fn[0:2]), int(fn[6:8]), int(fn[8:10]))
    bys = bysite_of(events); cands = []
    for k, v in seq.items():
        if k not in rows:
            continue
        L = merge.get(lab[v[0]['id']], lab[v[0]['id']])
        if L not in sci or L not in T:
            continue
        s = str(v[0]['location']); t = min(fdt(os.path.basename(im['file_name'])[:10]) for im in v)
        s0 = start.get(s)
        if s0 is None or t < s0 + BURN:
            continue
        reg = reg_of(bys, s, t)
        if not reg:
            continue
        cands.append((L not in reg, seq_status(rows[k])))
    return dict(candidates=tally(cands))


def detection_nk():
    T, events, units, labels, start, _ = BE.dev_data('nkhotakota')      # patched loader (subspecies branch) is active
    import bpc_nk_fetch as NF
    P = NF.P
    meta = NF.jz([os.path.join(P, 'lila_meta', f) for f in os.listdir(os.path.join(P, 'lila_meta')) if f.endswith('camera_traps.json.zip')][0])
    md = NF.jz([os.path.join(P, 'lila_meta', f) for f in os.listdir(os.path.join(P, 'lila_meta')) if 'detections' in f][0])
    cats = {c['id']: c['name'] for c in meta['categories']}
    ann = collections.defaultdict(set)
    for a in meta['annotations']:
        ann[a['image_id']].add(cats[a['category_id']])
    best = {}
    for im in md['images']:
        cs = [d['conf'] for d in im.get('detections') or [] if str(d.get('category')) == '1']
        best[im['file'].replace('\\', '/')] = max(cs) if cs else None
    ims = sorted([i for i in meta['images'] if i.get('datetime')], key=lambda i: (str(i['location']), i['datetime']))
    seqs, cur, last = [], [], None
    for im in ims:
        t = datetime.datetime.fromisoformat(im['datetime'])
        if cur and cur[-1]['location'] == im['location'] and (t - last).total_seconds() <= 60:
            cur.append(im)
        else:
            if cur:
                seqs.append(cur)
            cur = [im]
        last = t
    if cur:
        seqs.append(cur)
    bys = bysite_of(events); pool = []
    for s in seqs:
        labs = set().union(*[ann.get(i['id'], set()) for i in s])
        if len(labs) != 1 or next(iter(labs)) in NF.NONANIMAL or next(iter(labs)) not in T:
            continue
        L = next(iter(labs)); t0 = datetime.datetime.fromisoformat(s[0]['datetime']); h = t0.hour
        if not (h >= 20 or h <= 4 or 7 <= h <= 17):
            continue
        site = str(s[0]['location']); s0 = start.get(site)
        if s0 is None or t0 < s0 + BURN:
            continue
        reg = reg_of(bys, site, t0)
        if not reg:
            continue
        has = any((best.get(i['file_name']) or 0) >= 0.6 for i in s)
        pool.append((L not in reg, 'kept' if has else 'no_box'))
    # (b) the fetched 5,000: loader drop
    import bpc_seq_eval as SE
    recs = [json.loads(l) for l in open(os.path.join(P, 'records.jsonl'), encoding='utf-8')]
    ok = [r for r in recs if r['status'] == 'ok']
    dec = SE.seq_decisions({r['file']: dict(label=r['label'], files=[r['image']]) for r in ok}, os.path.join(P, 'images'),
                           os.path.join(P, 'sn_full_MWI.json'), os.path.join(P, 'sn_full_none.json'))
    tz = np.load(os.path.join(P, 'sn_topcrop.npz')); pidx = {str(x): j for j, x in enumerate(tz['image'])}; Pm = tz['probs']
    fetched = []
    for r in ok:
        if r['label'] not in T:
            continue
        site, t = str(r['loc']), datetime.datetime.fromisoformat(r['t'])
        s0 = start.get(site)
        if s0 is None or t < s0 + BURN:
            continue
        reg = reg_of(bys, site, t)
        if not reg:
            continue
        drop = dec.get(r['file']) is None or np.isnan(Pm[pidx[r['image']]].astype(np.float64)).any()
        fetched.append((r['label'] not in reg, 'sn_no_animal_or_no_crop' if drop else 'kept'))
    return dict(pool_lila_redwood=tally(pool), fetched_loader=tally(fetched))


def ties(T, events, units, labels, start):
    classes = sorted(T); lp = [E.parse(l) for l in labels]
    orig = {c: E.inside_mask(lp, T[c]) for c in classes}; mcache = {}

    def masses(cands):
        key = tuple(sorted(cands))
        if key not in mcache:
            ex = exclusive_masks(lp, T, {c: orig[c] for c in key}, list(key))
            mcache[key] = np.stack([ex[c] for c in key], 1).astype(float)
        return mcache[key]
    bys = bysite_of(events); sc, mass, newm = [], [], []
    for u in units:
        s0 = start.get(u['site'])
        if s0 is None or u['t'] < s0 + BURN:
            continue
        reg = reg_of(bys, u['site'], u['t'])
        if not reg:
            continue
        m = float((u['p'] @ masses(sorted(reg))).sum())
        sc.append(float(np.log(max(m, 1e-12)))); mass.append(m); newm.append(u['cls'] not in reg)
    sc, mass, newm = np.array(sc), np.array(mass), np.array(newm); n = len(sc)
    vals, inv, cnt = np.unique(sc, return_inverse=True, return_counts=True)
    tied = cnt[inv] > 1
    out = dict(n_eval=n, share_tied=round(100 * float(tied.mean()), 3), n_tied=int(tied.sum()), n_tie_groups=int((cnt > 1).sum()),
               largest_tie_group=int(cnt.max()), share_mass_zero=round(100 * float((mass == 0).mean()), 3), n_mass_zero=int((mass == 0).sum()),
               share_mass_le_1e12=round(100 * float((mass <= 1e-12).mean()), 3))
    rng = np.random.RandomState(20261111); conf_order = np.argsort(sc)
    orders = [np.lexsort((rng.random_sample(n), sc)) for _ in range(100)]
    for b in (2, 5, 10, 20, 30):
        k = int(round(n * b / 100))
        cut = sc[conf_order[k - 1]] if k else None
        rec = []
        for o in [conf_order] + orders:
            al = np.zeros(n, bool); al[o[:k]] = True; rec.append(100 * float(al[newm].mean()))
        out[b] = dict(k=k, boundary_score=cut, units_tied_at_boundary=int((sc == cut).sum()) if k else 0,
                      recall_confirmed_order=round(rec[0], 2), recall_min=round(min(rec[1:]), 2), recall_max=round(max(rec[1:]), 2))
    return out


def main():
    if os.path.exists(OUT):
        sys.exit('refusing: output exists')
    res = dict(detection={}, ties={})
    res['detection']['mica'] = detection_cameratrap('mica'); print('det mica', res['detection']['mica'], flush=True)
    res['detection']['lux_human'] = detection_cameratrap('lux'); print('det lux', res['detection']['lux_human'], flush=True)
    res['detection']['wellington'] = detection_wellington(); print('det wel', res['detection']['wellington'], flush=True)
    import bpc_lreg as BL, bpc_nk_recount as NR
    orig = BL.nk_data; BL.nk_data = NR.patched_nk_data()
    res['detection']['nkhotakota_recount'] = detection_nk(); print('det nk', res['detection']['nkhotakota_recount'], flush=True)
    T, ev, un, lab, st, _ = BE.dev_data('nkhotakota'); res['ties']['nkhotakota_recount'] = ties(T, ev, un, lab, st); BL.nk_data = orig
    T, ev, un, lab, st, _ = BE.mica_data(); res['ties']['mica'] = ties(T, ev, un, lab, st)
    T, ev, un, lab, st, _ = BE.dev_data('wellington'); res['ties']['wellington'] = ties(T, ev, un, lab, st)
    import bpc_lux_eval as LX
    T, ev, un, lab, st, _ = LX.lux_data('human'); res['ties']['lux_human'] = ties(T, ev, un, lab, st)
    print('ties', json.dumps(res['ties'])[:3000], flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'x', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
