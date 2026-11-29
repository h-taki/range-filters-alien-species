"""Sequential (closed-loop) review analysis. Step 1: inputs.
  python seq_build.py mica|lux|wellington|nkhotakota   -> seqin_<name>.pkl
  (written to the folder given by BPC_SEQIN_DIR, default: this folder; data root from BPC_DATA_ROOT)
Loads the units exactly as upstream/fix_build.py does (same upstream calls, C1-C4), keeps the probability vectors
(restricted to the label columns that any class mask can use) and the register events, and checks that the evaluation
rows rebuilt here are identical to image_eval/tables/rows_<name>.csv.
seqin_<name>.pkl is a local intermediate file in Python's pickle format (about 690 MB for the four datasets). It is
not distributed; only load pickle files that you have written yourself.
"""
import os, sys, json, pickle, collections, datetime, zipfile, bisect
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
IE = os.path.abspath(os.path.join(HERE, '..', 'image_eval'))
SEQIN = os.environ.get('BPC_SEQIN_DIR') or HERE      # folder with seqin_<name>.pkl (written by seq_build.py)
sys.path.insert(0, IE)
from rows_io import load_rows
UP = os.path.abspath(os.path.join(HERE, '..', 'upstream'))
ROOT = os.environ.get('BPC_DATA_ROOT') or UP      # data root: see upstream/README.md
sys.path.insert(0, UP); os.chdir(ROOT)
import probe_p0_speciesnet_eval as E
import bpc_mica_eval as BE
BURN = datetime.timedelta(days=14)
name = sys.argv[1]
out = os.path.join(SEQIN, 'seqin_{}.pkl'.format(name))
if os.path.exists(out):
    sys.exit('refusing: output exists')


def mica_human():   # copy of fix_build.mica_human (C1)
    import r2_data_mica as RM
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
    byk = {x['key']: x for x in seqs}
    units = []
    for i, k in enumerate(keys):
        x = byk.get(k)
        if x is None or x['label_truth'] not in T:
            continue
        if not x['human']:
            continue
        units.append(dict(site=x['site'], t=x['t'], cls=x['label_truth'], geo=geo[k][0], p=Pm[i]))
    return T, events, units, labels, dict(site_start)


if name == 'mica':
    T, events, units, labels, start = mica_human()
elif name == 'lux':
    import bpc_lux_eval as LX
    T, events, units, labels, start, _ = LX.lux_data('human')
elif name == 'nkhotakota':   # C2: unit time = first image of its LILA sequence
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
    for u in units:
        f = first_of.get((u['site'], u['t']))
        if f is not None:
            u['t'] = min(f)
else:
    T, events, units, labels, start, _ = BE.dev_data('wellington')

classes = sorted(T)
lp = [E.parse(l) for l in labels]
orig = np.array([E.inside_mask(lp, T[c]) for c in classes], bool)            # class x label
genus_lab = np.array([p['genus'] for p in lp]); lvl = np.array([p['level'] for p in lp])
ownsp = np.array([T[c]['kind'] == 'species' and any((p['genus'], p['species']) in T[c]['species'] for p in lp) for c in classes])
allgen = sorted({g for c in classes for g in T[c]['genera']})
cols = orig.any(0) | (np.isin(genus_lab, allgen) & np.isin(lvl, ['species', 'genus']))
ci = np.where(cols)[0]

ev = collections.defaultdict(list)
for s, t, L in events:
    ev[s].append((t, L))
for s in ev:
    ev[s].sort()
keep = []; reg_ref = []
for i, u in enumerate(units):   # same selection as fix_build
    s = u['site']; s0 = start.get(s)
    if s0 is None or u['t'] < s0 + BURN:
        continue
    v = ev.get(s, []); j = bisect.bisect_left(v, (u['t'], ''))
    if j == 0:
        continue
    keep.append(i); reg_ref.append(sorted({L for _, L in v[:j]}))
ref = load_rows(name)
rr = ref['rows']
assert len(rr) == len(keep), (len(rr), len(keep))
for r, i, reg in zip(rr, keep, reg_ref):
    u = units[i]
    assert (r['site'], r['t'], r['cls'], r['geo_label'], r['nreg'], r['newcomer']) == (u['site'], u['t'], u['cls'], u['geo'], len(reg), u['cls'] not in reg)
Pfull = np.array([units[i]['p'] for i in keep], np.float64)
lost = float((Pfull[:, ~cols]).sum())   # mass on columns no class can ever use (informational)
D = dict(name=name, classes=classes, kind={c: T[c]['kind'] for c in classes}, genera={c: sorted(T[c]['genera']) for c in classes},
         orig=orig[:, ci], genus_lab=genus_lab[ci], lvl=lvl[ci], ownsp=ownsp, cols=ci, n_labels=len(labels),
         site=[units[i]['site'] for i in keep], t=[units[i]['t'] for i in keep], cls=[units[i]['cls'] for i in keep],
         geo_label=[units[i]['geo'] for i in keep], P=Pfull[:, ci], p_dtype=str(units[keep[0]]['p'].dtype),
         events={s: v for s, v in ev.items()}, start={s: start[s] for s in start}, n_units=len(units),
         unit_keys=sorted({(u['site'], u['t'], u['cls']) for u in units}))
with open(out, 'xb') as fh:
    pickle.dump(D, fh, protocol=4)
print(name, 'units', len(units), 'rows', len(keep), 'cols', len(ci), 'of', len(labels), 'events', len(events), 'sites', len({units[i]['site'] for i in keep}), 'mass outside cols', round(lost, 3), flush=True)
