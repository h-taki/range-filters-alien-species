"""Independent check of the sequential (closed-loop) review analysis, and source of the sequential values reported in
Online Resource 1.
  python verify_seq.py mica|lux|wellington|nkhotakota [n_seeds] [output_dir]   -> verify_<name>.json (default: ./rerun)
Written from the written design of the analysis (README.md of the folder above, "Design") and the fields of
seqin_<name>.pkl. Does not import seq_core.py. masks() is a port of upstream/fix_build.py (masks) on the stored label
columns (checked against image_eval/tables/rows_<name>.csv). Besides the three policies of seq_run.py (alert, layered,
random) it adds 'smem' (stratified review that takes labels not yet reviewed at the site first), and 'apool' / 'rpool'
(budget pooled over sites).
"""
import os, sys, json, pickle, datetime, collections, time, bisect, warnings
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SEQ = os.path.dirname(HERE)
IE = os.path.abspath(os.path.join(SEQ, '..', 'image_eval'))
SEQIN = os.environ.get('BPC_SEQIN_DIR') or SEQ      # folder with seqin_<name>.pkl (written by seq_build.py)
OUTD = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else os.path.join(HERE, 'rerun')
os.makedirs(OUTD, exist_ok=True)
sys.path.insert(0, IE)
from rows_io import load_rows
name = sys.argv[1]
NSEED = int(sys.argv[2]) if len(sys.argv) > 2 else 50
out = os.path.join(OUTD, 'verify_{}{}.json'.format(name, '' if NSEED == 50 else '_seeds{}'.format(NSEED)))
if os.path.exists(out):
    sys.exit('refusing: output exists')
T_START = time.time()
D = pickle.load(open(os.path.join(SEQIN, 'seqin_{}.pkl'.format(name)), 'rb'))
ROWS = load_rows(name)['rows']
ORIG = json.load(open(os.path.join(SEQ, 'outputs', 'seq_results_{}.json'.format(name)), encoding='utf-8'))
TARGET = {'lux': 'Procyon lotor', 'mica': 'Ondatra zibethicus'}.get(name)
BUDGETS = (0.05, 0.10, 0.20); DAY = 86400.0; PER = 30.0; BURN = datetime.timedelta(days=14)
RANK = {'species': 0, 'genus': 1, 'family': 2, 'order': 3, 'class': 4, 'none': 9}
POLS = ('alert', 'layered', 'random', 'smem', 'apool', 'rpool')
DSID = ('nkhotakota', 'wellington', 'mica', 'lux').index(name)

# ---------------------------------------------------------------- candidate-maximum masks (port of fix_build.masks)
classes = list(D['classes']); cix = {c: i for i, c in enumerate(classes)}
orig = np.asarray(D['orig'], bool); genus_lab = np.asarray(D['genus_lab']); lvl = np.asarray(D['lvl']); ownsp = np.asarray(D['ownsp'], bool)
kind = D['kind']; genera = {c: set(D['genera'][c]) for c in classes}
_mc = {}; _wc = {}


def masks(cands):
    key = tuple(cands)
    if key in _mc:
        return _mc[key]
    nl = orig.shape[1]; M = np.zeros((nl, len(cands))); own = np.zeros((nl, len(cands)), bool)
    for j, c in enumerate(cands):
        i = cix[c]; m = orig[i].copy()
        own[:, j] = orig[i] if not (kind[c] == 'species' and not ownsp[i]) else False
        if kind[c] == 'species' and m.any() and (lvl[m] == 'species').all():
            og = set()
            for o in cands:
                if o != c:
                    og |= genera[o]
            if not (genera[c] & og):
                m = m | (np.isin(genus_lab, list(genera[c])) & np.isin(lvl, ['species', 'genus']))
        M[:, j] = m
    rk = np.array([RANK[kind[c]] for c in cands])
    for i in np.where(M.sum(1) > 1)[0]:
        js = np.where((M[i] > 0) & own[i])[0]; M[i] = 0
        if len(js):
            b = rk[js].min(); w = js[rk[js] == b]
            if len(w) == 1:
                M[i, w[0]] = 1
    _mc[key] = M
    return M


def weight(cands):
    key = tuple(cands)
    if key not in _wc:
        _wc[key] = masks(key).sum(1) if key else np.zeros(orig.shape[1])
    return _wc[key]


# ---------------------------------------------------------------- data, per site, in time order
P = D['P']; n = len(D['site']); assert n == len(ROWS)
site_a = D['site']; t_a = D['t']; cls_a = D['cls']; geo_a = D['geo_label']
for q in range(n):
    r = ROWS[q]; assert (r['site'], r['t'], r['cls'], r['geo_label']) == (site_a[q], t_a[q], cls_a[q], geo_a[q])
# check of the port against the stored rows (paper register = all annotations before the sequence)
bad = 0; md = 0.0
for q in range(n):
    v = D['events'][site_a[q]]; j = bisect.bisect_left(v, (t_a[q], ''))
    reg = sorted({L for _, L in v[:j]}); m = P[q] @ masks(reg)
    d = abs(float(m.sum()) - ROWS[q]['mass']); md = max(md, d)
    bad += int((d > 1e-9) or (reg[int(m.argmax())] != ROWS[q]['reg_pick']) or ((cls_a[q] not in reg) != ROWS[q]['newcomer']))
print(name, 'mask port vs rows: mismatches', bad, 'max mass diff', md, flush=True)
T0 = min(t_a); T0 = datetime.datetime(T0.year, T0.month, T0.day)       # calendar origin for the pooled variant
tref = np.array([(t - T0).total_seconds() / DAY for t in t_a])           # days since calendar origin
cal_bin = np.floor(tref / PER).astype(int)
by = collections.defaultdict(list)
for q in range(n):
    by[site_a[q]].append(q)
SITES = []
for s in sorted(by):
    idx = np.array(sorted(by[s], key=lambda q: (t_a[q], q)))
    o0 = D['start'][s] + BURN
    assert all(t_a[q] >= o0 for q in idx)
    R0 = frozenset(L for t, L in D['events'][s] if t < o0)
    pj = np.array([(t_a[q] - o0) // datetime.timedelta(days=30) for q in idx])
    o0d = (o0 - T0).total_seconds() / DAY
    c = [cls_a[q] for q in idx]
    new = sorted(set(c) - R0)
    newpos = {x: np.array([idx[i] for i in range(len(idx)) if c[i] == x]) for x in new}     # global indices of each new class
    periods = [(j, idx[pj == j]) for j in sorted(set(pj.tolist()))]
    SITES.append(dict(id=s, idx=idx, R0=R0, o0d=o0d, new=new, newpos=newpos, first={x: tref[v].min() for x, v in newpos.items()}, periods=periods, n=len(idx)))
NS = len(SITES)
tend_site = np.zeros(n)          # review time (end of the site's own period), days since calendar origin
for S in SITES:
    for j, ix in S['periods']:
        tend_site[ix] = S['o0d'] + (j + 1) * PER
tend_cal = (cal_bin + 1) * PER
nrow = np.array([S['n'] for S in SITES]); nnew = np.array([len(S['new']) for S in SITES])
BASE = (nrow >= 20) & (nnew > 0)
TS = np.array([i for i, S in enumerate(SITES) if TARGET in S['new']], int) if TARGET else np.zeros(0, int)
TPOS = {int(i): p for p, i in enumerate(TS)}
print(name, 'sites', NS, 'base sites', int(BASE.sum()), 'target sites', len(TS), flush=True)


def k_of(m, B):
    return min(m, max(1, int(round(B * m))))


def strat_pick(g, k, rng, seen=None):
    lab = {}
    for i, x in enumerate(g):
        lab.setdefault(x, []).append(i)
    keys = sorted(lab)
    for x in keys:
        rng.shuffle(lab[x])
    keys = [keys[i] for i in rng.permutation(len(keys))]
    if seen is not None:       # S-mem: strata whose label was never reviewed at this site come first
        keys = [x for x in keys if x not in seen] + [x for x in keys if x in seen]
    o = []; r = 0
    while len(o) < k:
        for x in keys:
            if r < len(lab[x]) and len(o) < k:
                o.append(lab[x][r])
        r += 1
    return o


_mass = {}; _corr = {}


def mass_of(S, j, ix, R):
    key = (S['id'], j, R)
    if key not in _mass:
        _mass[key] = P[ix] @ weight(R)
    return _mass[key]


def correct_of(S, j, ix, R):
    key = (S['id'], j, R)
    if key not in _corr:
        if not R:
            _corr[key] = np.zeros(len(ix), bool)
        else:
            pick = (P[ix] @ masks(R)).argmax(1)
            _corr[key] = np.array([R[p] == cls_a[q] for p, q in zip(pick, ix)])
    return _corr[key]


def run_sites(policy, B, rng, acc=False):
    """Base form and S-mem. Returns reviewed (n,), and if acc: correct (n,), inR (n,)."""
    rev = np.zeros(n, bool); cor = np.zeros(n, bool) if acc else None; inr = np.zeros(n, bool) if acc else None
    for S in SITES:
        R = set(S['R0']); seen = set()
        for j, ix in S['periods']:
            m = len(ix); k = k_of(m, B); Rt = tuple(sorted(R))
            if acc:
                cor[ix] = correct_of(S, j, ix, Rt); inr[ix] = [cls_a[q] in R for q in ix]
            if k >= m:
                sel = ix
            elif policy == 'random':
                sel = ix[rng.choice(m, k, replace=False)]
            elif policy == 'layered':
                sel = ix[strat_pick([geo_a[q] for q in ix], k, rng)]
            elif policy == 'smem':
                sel = ix[strat_pick([geo_a[q] for q in ix], k, rng, seen)]
            else:
                ms = mass_of(S, j, ix, Rt)
                sel = ix[np.lexsort((rng.random(m), ms))[:k]]
            rev[sel] = True
            for q in sel:                       # end of the period: classes (and, for S-mem, labels) of reviewed sequences only
                R.add(cls_a[q])
                if policy == 'smem':
                    seen.add(geo_a[q])
    return rev, cor, inr


cal_groups = []
for b in sorted(set(cal_bin.tolist())):
    ix = np.where(cal_bin == b)[0]; sub = collections.defaultdict(list)
    for pos, q in enumerate(ix):
        sub[site_a[q]].append(pos)
    cal_groups.append((b, ix, {s: np.array(v) for s, v in sub.items()}))
R0_of = {S['id']: S['R0'] for S in SITES}
_pm = {}


def run_pool(policy, B, rng):
    R = {s: set(v) for s, v in R0_of.items()}; rev = np.zeros(n, bool); kz = 0
    for b, ix, sub in cal_groups:
        N = len(ix); k = min(N, int(round(B * N)))
        if k == 0:
            kz += 1; continue
        if policy == 'rpool':
            sel = ix[rng.choice(N, k, replace=False)]
        else:
            ms = np.zeros(N)
            for s, pos in sub.items():
                Rt = tuple(sorted(R[s])); key = (s, b, Rt)
                if key not in _pm:
                    _pm[key] = P[ix[pos]] @ weight(Rt)
                ms[pos] = _pm[key]
            sel = ix[np.lexsort((rng.random(N), ms))[:k]]
        rev[sel] = True
        for q in sel:
            R[site_a[q]].add(cls_a[q])
    return rev, kz


def site_stats(rev, tend):
    """per site: recall of new classes, share found within 30 d; target: delay per target site (NaN = not found)."""
    rec = np.full(NS, np.nan); w30 = np.full(NS, np.nan); nrev = np.zeros(NS); tg = np.full(len(TS), np.nan)
    for i, S in enumerate(SITES):
        nrev[i] = rev[S['idx']].sum()
        if not S['new']:
            continue
        f = 0; w = 0
        for x in S['new']:
            v = S['newpos'][x]; h = rev[v]
            if h.any():
                d = tend[v][h].min() - S['first'][x]; f += 1; w += int(d <= 30)
                if x == TARGET:
                    tg[TPOS[i]] = d
        rec[i] = f / len(S['new']); w30[i] = w / len(S['new'])
    return rec, w30, nrev, tg


def boot(x, seed=777):
    x = np.asarray(x, float); rng = np.random.default_rng(seed); ii = rng.integers(0, len(x), (2000, len(x)))
    lo, hi = np.percentile(x[ii].mean(1), [2.5, 97.5])
    return dict(mean=float(x.mean()), ci=[float(lo), float(hi)], n=int(len(x)))


def tsum(tg):   # tg: seeds x target sites
    if tg.shape[1] == 0:
        return None
    found = ~np.isnan(tg)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        med = np.nanmedian(tg, 1)
    return dict(n_sites=int(tg.shape[1]), found_sites_mean=float(found.sum(1).mean()), found_share=100 * float(found.mean()),
                median_delay_days=float(np.nanmean(med)) if not np.all(np.isnan(med)) else None, within30=100 * float((tg <= 30).mean()))


res = dict(name=name, n_eval=n, n_sites=NS, n_base_sites=int(BASE.sum()), n_target_sites=int(len(TS)), seeds=NSEED,
           mask_port_check=dict(mismatches=int(bad), max_abs_mass_diff=md), calendar_origin=str(T0), calendar_bins=len(cal_groups), runs={})
ALLS = np.ones(NS, bool)
for B in BUDGETS:
    bk = str(int(round(100 * B))); V = {}; TG = {}; extra = {}
    for pol in POLS:
        rec = np.zeros((NSEED, NS)); w30 = np.zeros((NSEED, NS)); nrev = np.zeros((NSEED, NS)); tg = np.zeros((NSEED, len(TS)))
        want_acc = B in (0.10, 0.20) and pol in ('alert', 'layered', 'smem')
        ca = []; kz = 0
        for seed in range(NSEED):
            rng = np.random.default_rng([20261121, DSID, int(round(1000 * B)), POLS.index(pol), seed])
            if pol in ('apool', 'rpool'):
                rev, kz = run_pool(pol, B, rng); tend = tend_cal
            else:
                rev, cor, inr = run_sites(pol, B, rng, acc=want_acc); tend = tend_site
                if want_acc:
                    ca.append((cor, inr, rev))
            rec[seed], w30[seed], nrev[seed], tg[seed] = site_stats(rev, tend)
        V[pol] = dict(rec=rec.mean(0), w30=w30.mean(0), nrev=nrev.mean(0)); TG[pol] = tg
        e = dict(recall=boot(100 * V[pol]['rec'][BASE]), w30=boot(100 * V[pol]['w30'][BASE]),
                 realised_budget_pooled=100 * float(V[pol]['nrev'][BASE].sum() / nrow[BASE].sum()),
                 realised_budget_all_sites=100 * float(V[pol]['nrev'].sum() / nrow.sum()),
                 seed_sd_of_site_mean_recall=100 * float(rec[:, BASE].mean(1).std(ddof=1)), target=tsum(tg))
        if pol in ('apool', 'rpool'):
            e['calendar_bins_with_k0'] = int(kz)
        if want_acc:
            d = {}
            for sname, sm in (('base_sites', BASE), ('all_sites', ALLS)):
                gi = np.concatenate([S['idx'] for S, m in zip(SITES, sm) if m])
                c = np.array([x[0][gi].mean() for x in ca]); r_ = np.array([x[1][gi].mean() for x in ca])
                ck = np.array([x[0][gi][x[1][gi]].mean() for x in ca]); cr = np.array([(x[0][gi] | x[2][gi]).mean() for x in ca])
                d[sname] = dict(n_seq=int(len(gi)), correct_all=100 * float(c.mean()), class_in_register=100 * float(r_.mean()),
                                correct_given_in_register=100 * float(ck.mean()), correct_all_counting_reviewed_as_correct=100 * float(cr.mean()),
                                seed_sd_correct_all=100 * float(c.std(ddof=1)))
            e['accuracy'] = d
        extra[pol] = e
        print(name, bk, pol, 'recall', round(e['recall']['mean'], 2), 'done', round(time.time() - T_START), 's', flush=True)
    diffs = {}
    for a, b in (('layered', 'random'), ('alert', 'layered'), ('alert', 'random'), ('smem', 'random'), ('alert', 'smem'), ('smem', 'layered'), ('apool', 'rpool'), ('apool', 'alert')):
        dd = 100 * (V[a]['rec'][BASE] - V[b]['rec'][BASE])
        e = dict(recall=boot(dd), w30=boot(100 * (V[a]['w30'][BASE] - V[b]['w30'][BASE])), sites_better=int((dd > 1e-9).sum()), sites_worse=int((dd < -1e-9).sum()))
        if len(TS):
            fa, fb = (~np.isnan(TG[a])).mean(0), (~np.isnan(TG[b])).mean(0); e['target_found_share'] = boot(100 * (fa - fb))
        diffs[a + '-' + b] = e
    # comparison with the original analysis
    o = ORIG['closed_loop']['min1|30|' + bk]; cmp_ = {}
    for pol in ('alert', 'layered', 'random'):
        oo = o['ge20']['policies'][pol]
        c = dict(recall_orig=oo['recall']['mean'], recall_mine=extra[pol]['recall']['mean'], w30_orig=oo['w30']['mean'], w30_mine=extra[pol]['w30']['mean'],
                 budget_orig=oo['realised_budget_pooled'], budget_mine=extra[pol]['realised_budget_pooled'])
        if TARGET and TARGET in o['target']:
            ot = o['target'][TARGET]['policies'][pol]
            c.update(target_found_orig=ot['found_sites_mean'], target_found_mine=extra[pol]['target']['found_sites_mean'],
                     target_delay_orig=ot['median_delay_days'], target_delay_mine=extra[pol]['target']['median_delay_days'],
                     target_w30_orig=ot['within30'], target_w30_mine=extra[pol]['target']['within30'])
        cmp_[pol] = c
    for pr in ('layered-random', 'alert-layered'):
        od = o['ge20']['diff'][pr]['recall']
        cmp_[pr] = dict(orig=od['mean'], orig_ci=od['ci'], mine=diffs[pr]['recall']['mean'], mine_ci=diffs[pr]['recall']['ci'])
    cmp_['n_sites_orig'] = o['ge20']['n_sites']
    res['runs'][bk] = dict(policies=extra, diff=diffs, compare=cmp_)
    print(name, bk, json.dumps(cmp_), flush=True)

# ---------------------------------------------------------------- reference accuracies in the paper's setting (from rows)
ref = {}
for sname, sm in (('base_sites', BASE), ('all_sites', ALLS)):
    gi = np.concatenate([S['idx'] for S, m in zip(SITES, sm) if m]); R = [ROWS[q] for q in gi]; kn = [r for r in R if not r['newcomer']]
    f = lambda L, g: 100 * float(np.mean([g(r) for r in L]))
    ref[sname] = dict(n_seq=len(R), n_known=len(kn), known_share=100 * len(kn) / len(R),
                      register_all=f(R, lambda r: r['reg_pick'] == r['cls']), geo_all=f(R, lambda r: r['geo'] == 'species'), none_all=f(R, lambda r: r['none'] == 'species'),
                      register_known=f(kn, lambda r: r['reg_pick'] == r['cls']), geo_known=f(kn, lambda r: r['geo'] == 'species'), none_known=f(kn, lambda r: r['none'] == 'species'))
res['paper_setting_accuracy'] = ref
with open(out, 'x', encoding='utf-8') as fh:
    json.dump(res, fh, indent=1)
print(name, 'written', round(time.time() - T_START), 's', flush=True)
