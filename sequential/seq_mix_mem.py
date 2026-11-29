"""S-mem variant (the stratified review of the paper's sequential evaluation: strata whose geofence label has not yet
been reviewed at the site come first; the memory holds the labels of ALL reviewed sequences of the site).
Split of one review budget between the confidence-ranked alert and the stratified review (exploratory, 2026-11-29).
  python seq_mix_mem.py mica|lux|wellington|nkhotakota [outdir]   -> rerun/mixmem_results_<name>.json (mode 'x')
Sequential setting of seq_run.py (30-day periods, k = round(B*n) with a minimum of 1 per site-period, registers
updated only by reviewed sequences). In each site-period the k reviews are split: k_a go to the alert (lowest
probability on registered classes), the other k - k_a are drawn by the stratified rule from the REMAINING sequences
(no sequence is reviewed twice, the total is k for every split). k_a = share*k with stochastic rounding.
Reads seqin_<name>.pkl (folder from BPC_SEQIN_DIR, default this folder), seq_core.py and outputs/seq_results_<name>.json
(consistency check of the alert alone; the stratified review alone corresponds to `smem` of verify/verify_seq.py).
"""
import os, sys, json, pickle, collections, random, math, time
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SEQIN = os.environ.get('BPC_SEQIN_DIR') or HERE      # folder with seqin_<name>.pkl (written by seq_build.py)
OUTD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, 'rerun')
os.makedirs(OUTD, exist_ok=True)
sys.path.insert(0, HERE)
import seq_core as C
import datetime
BURN = datetime.timedelta(days=14)
BUDGETS = (0.05, 0.10, 0.20); PERIOD = 30; NSEED = 50
SHARES = (0.0, 0.25, 0.5, 0.75, 1.0)          # share of the budget given to the alert
TARGETS = {'lux': ['Procyon lotor'], 'mica': ['Ondatra zibethicus'], 'wellington': [], 'nkhotakota': []}
name = sys.argv[1]
out = os.path.join(OUTD, 'mixmem_results_{}.json'.format(name))
if os.path.exists(out):
    sys.exit('refusing: output exists')
T0 = time.time()
D = pickle.load(open(os.path.join(SEQIN, 'seqin_{}.pkl'.format(name)), 'rb'))
OLD = json.load(open(os.path.join(HERE, 'outputs', 'seq_results_{}.json'.format(name)), encoding='utf-8'))
MK = C.Masker(D['classes'], D['kind'], D['genera'], D['orig'], D['genus_lab'], D['lvl'], D['ownsp'])
P = D['P']; n = len(D['site']); ev = D['events']; start = D['start']
by = collections.defaultdict(list)
for q in range(n):
    by[D['site'][q]].append(q)
SITES = []
for s in sorted(by):
    o0 = start[s] + BURN
    idx = sorted(by[s], key=lambda q: (D['t'][q], q))
    days = lambda t: (t - o0).total_seconds() / 86400.0
    R0 = frozenset(L for t, L in ev[s] if t < o0)
    S = dict(id=s, t=np.array([days(D['t'][q]) for q in idx]), cls=[D['cls'][q] for q in idx], geo=[D['geo_label'][q] for q in idx], P=P[idx], R0=R0)
    S['new'] = sorted(set(S['cls']) - R0)
    SITES.append(S)
NS = len(SITES)
nrow = np.array([len(S['t']) for S in SITES]); nnew = np.array([len(S['new']) for S in SITES])
MASK = (nrow >= 20) & (nnew > 0)
assert int(MASK.sum()) == OLD['closed_loop']['min1|30|10']['ge20']['n_sites'], (int(MASK.sum()), OLD['closed_loop']['min1|30|10']['ge20']['n_sites'])
TSITES = {f: np.array([i for i, S in enumerate(SITES) if f in S['new']], int) for f in TARGETS[name]}


def layered_mem(labels, k, prand, seen):
    strata = collections.defaultdict(list)
    for i, g in enumerate(labels):
        strata[g].append(i)
    for g in sorted(strata):
        prand.shuffle(strata[g])
    keys = sorted(strata); prand.shuffle(keys)
    keys = [g for g in keys if g not in seen] + [g for g in keys if g in seen]
    o, j = [], 0
    while len(o) < k:
        added = False
        for g in keys:
            if j < len(strata[g]) and len(o) < k:
                o.append(strata[g][j]); added = True
        j += 1
        if not added:
            break
    return o


def simulate_mix(S, share, B, rnd, mcache):
    t = S['t']; m_all = len(t); cls = S['cls']
    pj = C.period_index(t, PERIOD); R = set(S['R0']); seen = set()
    reviewed = np.zeros(m_all, bool); inR = np.zeros(m_all, bool); tend = (pj + 1) * float(PERIOD)
    by_alert = np.zeros(m_all, bool)
    i = 0
    while i < m_all:
        j = pj[i]; e = i
        while e < m_all and pj[e] == j:
            e += 1
        m = e - i
        for q in range(i, e):
            inR[q] = cls[q] in R
        k, _ = C.n_reviews(m, B, 'min1', 0.0)
        if k >= m:
            o_a, o_l = [], list(range(m))
        else:
            x = share * k; ka = int(math.floor(x + 1e-12)); fr = x - ka
            if fr > 1e-12 and rnd.random() < fr:
                ka += 1
            o_a = []
            if ka > 0:
                key = (S['id'], int(j), tuple(sorted(R)))
                sc = mcache.get(key)
                if sc is None:
                    sc = np.log(np.maximum(S['P'][i:e] @ MK.weight(tuple(sorted(R))), 1e-12)); mcache[key] = sc
                tb = [rnd.random() for _ in range(m)]
                o_a = sorted(range(m), key=lambda q: (sc[q], tb[q]))[:ka]
            o_l = []
            if k - ka > 0:
                taken = set(o_a); rest = [q for q in range(m) if q not in taken]
                sel = layered_mem([S['geo'][i + q] for q in rest], k - ka, rnd, seen)
                o_l = [rest[z] for z in sel]
            assert len(o_a) + len(o_l) == k and not (set(o_a) & set(o_l))
        for q in o_a:
            reviewed[i + q] = True; by_alert[i + q] = True
        for q in o_l:
            reviewed[i + q] = True
        for q in list(o_a) + list(o_l):
            R.add(cls[i + q]); seen.add(S['geo'][i + q])
        i = e
    return reviewed, tend, inR, by_alert


KEYS = ('recall', 'w30', 'med_delay')
res = dict(name=name, n_sites=int(MASK.sum()), settings=dict(budgets=BUDGETS, period=PERIOD, shares=SHARES, seeds=NSEED, mode='min1', boot=2000), runs={}, check={})
mcache = {}
for B in BUDGETS:
    sv = {}; tgs = {}; nrev = {}; nal = {}
    for share in SHARES:
        V = {k: np.full((NSEED, NS), np.nan) for k in KEYS}; NR = np.zeros((NSEED, NS)); NA = np.zeros((NSEED, NS))
        tg = {f: np.full((NSEED, len(ts)), np.nan) for f, ts in TSITES.items()}
        for seed in range(NSEED):
            rnd = random.Random('mixmem|{}|{}|{}|{}'.format(name, B, share, seed))
            for i, S in enumerate(SITES):
                rev, tend, inR, ba = simulate_mix(S, share, B, rnd, mcache)
                mt = C.site_metrics(S, rev, tend, inR)
                NR[seed, i] = mt['n_rev']; NA[seed, i] = int(ba.sum())
                if mt['n_new']:
                    for k in KEYS:
                        V[k][seed, i] = mt[k]
                for f, ts in TSITES.items():
                    if f in mt['delay']:
                        tg[f][seed, int(np.where(ts == i)[0][0])] = mt['delay'][f]
        with np.errstate(invalid='ignore', all='ignore'):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                sv[share] = {k: (np.nanmean(V[k], 0) if k == 'med_delay' else V[k].mean(0)) for k in KEYS}
        tgs[share] = tg; nrev[share] = NR.mean(0); nal[share] = NA.mean(0)
        print(name, B, share, 'done', round(time.time() - T0), 's', flush=True)
    # the total number of reviews must not depend on the split
    for share in SHARES:
        assert np.allclose(nrev[share], nrev[SHARES[0]]), (B, share)
    d = dict(reviews_total=float(nrev[SHARES[0]][MASK].sum()), realised_budget_pooled=100 * float(nrev[SHARES[0]][MASK].sum() / nrow[MASK].sum()), shares={}, diff={})
    for share in SHARES:
        e = dict(recall=C.boot_mean(100 * sv[share]['recall'][MASK]), within30=C.boot_mean(100 * sv[share]['w30'][MASK]), med_delay=C.boot_mean(sv[share]['med_delay'][MASK]),
                 alert_share_realised=100 * float(nal[share][MASK].sum() / nrev[share][MASK].sum()), target={})
        for f, ts in TSITES.items():
            dl = tgs[share][f]; found = ~np.isnan(dl)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                med = np.nanmedian(dl, 1)
            e['target'][f] = dict(n_sites=int(len(ts)), found_sites_mean=float(found.sum(1).mean()), found_share=C.boot_mean(100 * found.mean(0)),
                                  median_delay_days=float(np.nanmean(med)) if not np.all(np.isnan(med)) else None)
        d['shares'][str(share)] = e
    best = max(SHARES, key=lambda s: d['shares'][str(s)]['recall']['mean'])
    d['best_share_by_recall'] = best
    for a, b in [(0.5, 1.0), (0.5, 0.0), (0.75, 1.0), (0.25, 0.0), (1.0, 0.0)]:
        e = dict(recall=C.boot_mean(100 * (sv[a]['recall'][MASK] - sv[b]['recall'][MASK])), within30=C.boot_mean(100 * (sv[a]['w30'][MASK] - sv[b]['w30'][MASK])), target={})
        for f, ts in TSITES.items():
            fa = (~np.isnan(tgs[a][f])).mean(0); fb = (~np.isnan(tgs[b][f])).mean(0)
            e['target'][f] = C.boot_mean(100 * (fa - fb))
        d['diff']['{}-{}'.format(a, b)] = e
    res['runs'][str(int(round(100 * B)))] = d
    # consistency with the earlier sequential evaluation (other random streams): pure alert and pure stratified
    oc = OLD['closed_loop']['min1|30|{}'.format(int(round(100 * B)))]['ge20']['policies']
    res['check'][str(int(round(100 * B)))] = dict(alert_new=d['shares']['1.0']['recall']['mean'], alert_old=oc['alert']['recall']['mean'],
                                                  stratified_new=d['shares']['0.0']['recall']['mean'], stratified_old=oc['layered']['recall']['mean'])
    print(name, B, 'check', res['check'][str(int(round(100 * B)))], flush=True)
with open(out, 'x', encoding='utf-8') as fh:
    json.dump(res, fh, indent=1, default=str)
print(name, 'written', round(time.time() - T0), 's', flush=True)
