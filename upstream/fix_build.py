"""Builds the sequence-level derived tables of the main (corrected) analysis from the upstream outputs.
  python fix_build.py mica|lux|wellington|nkhotakota [output_dir]   -> rows_<name>.csv, meta_<name>.json
  (default output_dir: ./out; the data root is taken from the environment variable BPC_DATA_ROOT, see README.md)
The two corrections (C2, C4) and two changes of rule (C1, C3) described in the Methods (Evaluation protocol):
C1 MICA: units = human-labelled sequences only (register from human-labelled sequences, as before).
C2 Nkhotakota: unit time = time of the FIRST image of its sequence (same segmentation as the register events).
C3 masks: a label claimed by several candidates goes to the most specific candidate that holds it as its own taxon
   (genus expansion of species classes unchanged); used for register, complete site list and the alert score.
C4 mclass: an output matching several dataset classes counts for the most specific one.
Published copy: differs from the script that produced the distributed tables only in the paths and in the output format
(CSV + JSON instead of an internal binary file).
"""
import os, sys, csv, json, collections, datetime, zipfile, bisect
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
OUTD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, 'out')
os.makedirs(OUTD, exist_ok=True)
sys.path.insert(0, HERE); os.chdir(ROOT)
import probe_p0_speciesnet_eval as E
import bpc_mica_eval as BE
from bpc_lreg import anc_map, allowed_of
BURN = datetime.timedelta(days=14)
RANK = {'species': 0, 'genus': 1, 'family': 2, 'order': 3, 'class': 4, 'none': 9}
name = sys.argv[1]
out = os.path.join(OUTD, 'rows_{}.csv'.format(name)); out_meta = os.path.join(OUTD, 'meta_{}.json'.format(name))
if os.path.exists(out) or os.path.exists(out_meta):
    sys.exit('refusing: output exists')
info = {}


def mica_human():
    import r2_data_mica as RM
    import prep_mica_sn_ens as PE
    seqs, site_start, excl, models = RM.read_sequences()
    taxon = RM.taxon_fn()
    classes = sorted({x['label_truth'] for x in seqs} - {RM.UNCL})
    T = {}
    for c in classes:
        t = taxon(c)
        if t.get('kind') in ('order',) or (t.get('kind') == 'class' and c != 'Aves'):
            continue
        T[c] = t
    events = [(x['site'], x['t'], x['label_truth']) for x in seqs if x['human'] and x['label_truth'] in T]
    prep = os.path.join(ROOT, 'ext_data', 'r2c_prep_mica')
    sn = np.load(os.path.join(prep, 'sn_night_bursts.npz'))
    keys = [str(x) for x in sn['seq_key']]; Pm = sn['probs'].astype(np.float64); labels = [str(x) for x in sn['labels']]
    geo = json.load(open(os.path.join(prep, 'sn_night_bursts_decisions.json'), encoding='utf-8'))['base']
    none = json.load(open(os.path.join(ROOT, 'ext_data', 'bpc_eval_20261109', 'mica_nogeo_decisions.json'), encoding='utf-8'))
    cof = PE.country_of_location()
    byk = {x['key']: x for x in seqs}
    units = []; nall = 0
    for i, k in enumerate(keys):
        x = byk.get(k)
        if x is None or x['label_truth'] not in T:
            continue
        nall += 1
        if not x['human']:
            continue
        units.append(dict(site=x['site'], t=x['t'], cls=x['label_truth'], geo=geo[k][0], none=none[k], p=Pm[i], tod='night', country=cof[x['site']]))
    info['units_all_labels'] = nall
    info['seqs_in_T'] = sum(x['label_truth'] in T for x in seqs); info['seqs_in_T_human'] = sum(x['label_truth'] in T and bool(x['human']) for x in seqs)
    return T, events, units, labels, dict(site_start)


if name == 'mica':
    T, events, units, labels, start = mica_human()
elif name == 'lux':
    import bpc_lux_eval as LX
    T, events, units, labels, start, _ = LX.lux_data('human')
elif name == 'nkhotakota':
    import bpc_lreg as BL, bpc_nk_recount as NR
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
            first_of.setdefault((str(im['location']), datetime.datetime.fromisoformat(im['datetime'])), set()).add(t0)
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
    amb = miss = moved = 0
    for u in units:
        f = first_of.get((u['site'], u['t']))
        if f is None:
            miss += 1; u['t_rep'] = u['t']; continue
        if len(f) > 1:
            amb += 1
        u['t_rep'] = u['t']; t0 = min(f)
        if t0 != u['t']:
            moved += 1
        u['t'] = t0
    info.update(nk_units_time_missing=miss, nk_units_time_ambiguous=amb, nk_units_time_moved=moved)
else:
    T, events, units, labels, start, _ = BE.dev_data('wellington')

classes = sorted(T)
lp = [E.parse(l) for l in labels]
orig = {c: E.inside_mask(lp, T[c]) for c in classes}
genus_lab = np.array([p['genus'] for p in lp]); lvl = np.array([p['level'] for p in lp])
ownsp = {c: T[c]['kind'] == 'species' and any((p['genus'], p['species']) in T[c]['species'] for p in lp) for c in classes}
cache = {}


def masks(cands):
    key = tuple(cands)
    if key in cache:
        return cache[key]
    n = len(lp); M = np.zeros((n, len(cands))); own = np.zeros((n, len(cands)), bool)
    for j, c in enumerate(cands):
        t = T[c]; m = orig[c].copy()
        own[:, j] = orig[c] if not (t['kind'] == 'species' and not ownsp[c]) else False
        if t['kind'] == 'species' and m.any() and (lvl[m] == 'species').all():
            og = set()
            for o in cands:
                if o != c:
                    og |= set(T[o]['genera'])
            if not (set(t['genera']) & og):
                m = m | (np.isin(genus_lab, list(t['genera'])) & np.isin(lvl, ['species', 'genus']))
        M[:, j] = m
    rk = np.array([RANK[T[c]['kind']] for c in cands])
    for i in np.where(M.sum(1) > 1)[0]:
        js = np.where((M[i] > 0) & own[i])[0]; M[i] = 0
        if len(js):
            b = rk[js].min(); w = js[rk[js] == b]
            if len(w) == 1:
                M[i, w[0]] = 1
    cache[key] = M
    return M


mc = {}


def mclass(label):
    if label not in mc:
        ks = [k for k in classes if E.categorise(label, T[k]) == 'species']
        if len(ks) == 1:
            v = ks[0]
        elif len(ks) > 1:
            b = min(RANK[T[k]['kind']] for k in ks); v = sorted(k for k in ks if RANK[T[k]['kind']] == b)[0]
        else:
            v = '?' + label.split(';')[-1] if E.parse(label)['level'] == 'species' else None
        mc[label] = (v, len(ks))
    return mc[label]


ev = collections.defaultdict(list)
for s, t, L in events:
    ev[s].append((t, L))
for s in ev:
    ev[s].sort()
comp = {s: sorted({L for _, L in v}) for s, v in ev.items()}
rows = []; burn_diff = 0
for u in units:
    s = u['site']; s0 = start.get(s)
    if s0 is None:
        continue
    if name == 'nkhotakota' and (u['t'] < s0 + BURN) != (u['t_rep'] < s0 + BURN):
        burn_diff += 1
    if u['t'] < s0 + BURN:
        continue
    v = ev.get(s, []); j = bisect.bisect_left(v, (u['t'], ''))
    past = v[:j]
    if not past:
        continue
    reg = sorted({L for _, L in past})
    cnt = collections.Counter(L for _, L in past); lastt = {}
    for t, L in past:
        lastt[L] = t
    maj = max(cnt, key=lambda L: (cnt[L], lastt[L]))
    c = u['cls']; p = u['p']; m = p @ masks(reg); ms = p @ masks(comp[s])
    mcl, nm = mclass(u['geo'])
    rows.append(dict(site=s, t=u['t'], cls=c, kind=T[c]['kind'], newcomer=c not in reg, country=u.get('country'), tod=u.get('tod'),
                     nreg=len(reg), ncomp=len(comp[s]), none_label=u['none'], geo_label=u['geo'],
                     none=E.categorise(u['none'], T[c]), geo=E.categorise(u['geo'], T[c]),
                     reg_pick=reg[int(m.argmax())], site_pick=comp[s][int(ms.argmax())], mass=float(m.sum()),
                     score=float(np.log(max(m.sum(), 1e-12))), maj=maj, reg_anc=E.categorise(anc_map(u['none'], allowed_of(reg, T)), T[c]),
                     mclass=mcl, mclass_nmatch=nm))
info['nk_burn_decision_differs'] = burn_diff
first_after = {}
for s, v in ev.items():
    seen = {}
    for t, L in v:
        seen.setdefault(L, t)
    first_after[s] = {L for L, t in seen.items() if s in start and t >= start[s] + BURN}
Tm = {c: {k: (sorted(map(str, v)) if isinstance(v, set) else v) for k, v in T[c].items()} for c in classes}
COLS = ['site', 't', 'cls', 'kind', 'newcomer', 'country', 'tod', 'nreg', 'ncomp', 'none_label', 'geo_label', 'none', 'geo', 'reg_pick', 'site_pick',
        'mass', 'score', 'maj', 'reg_anc', 'mclass', 'mclass_nmatch']
with open(out, 'x', encoding='utf-8', newline='') as fh:      # floats are written with repr(), so they are read back exactly
    w = csv.writer(fh, lineterminator='\n'); w.writerow(COLS)
    for r in rows:
        w.writerow([r['site'], r['t'].isoformat(sep=' '), r['cls'], r['kind'], int(r['newcomer']), r['country'], r['tod'], r['nreg'], r['ncomp'], r['none_label'], r['geo_label'],
                    r['none'], r['geo'], r['reg_pick'], r['site_pick'], repr(r['mass']), repr(r['score']), r['maj'], r['reg_anc'], '' if r['mclass'] is None else r['mclass'], r['mclass_nmatch']])
with open(out_meta, 'x', encoding='utf-8') as fh:
    json.dump(dict(name=name, n_units=len(units), n_labels=len(labels), info=info, kinds={c: T[c]['kind'] for c in classes}, T=Tm,
                   first_after={s: sorted(v) for s, v in first_after.items()}), fh, indent=1, ensure_ascii=False)
kn = [r for r in rows if not r['newcomer']]
print(name, 'units', len(units), 'eval', len(rows), 'known', len(kn), 'unreg', len(rows) - len(kn), 'sites', len({r['site'] for r in rows}), info,
      'reg', round(100 * np.mean([r['reg_pick'] == r['cls'] for r in kn]), 2), 'site', round(100 * np.mean([r['site_pick'] == r['cls'] for r in kn]), 2), flush=True)
