"""Sequential (closed-loop) review analysis. Step 2: checks on the real data, simulation, summaries.
  python seq_run.py mica|lux|wellington|nkhotakota [output_dir]   -> seq_results_<name>.json (default output_dir: ./rerun)
Reads seqin_<name>.pkl (seq_build.py; folder from BPC_SEQIN_DIR, default this folder) and, read-only,
image_eval/tables/rows_<name>.csv and image_eval/outputs/corrected.json.
"""
import os, sys, json, pickle, collections, random, datetime, time, bisect
sys.dont_write_bytecode = True
import numpy as np
import seq_core as C
HERE = os.path.dirname(os.path.abspath(__file__))
IE = os.path.abspath(os.path.join(HERE, '..', 'image_eval'))
SEQIN = os.environ.get('BPC_SEQIN_DIR') or HERE      # folder with seqin_<name>.pkl (written by seq_build.py)
sys.path.insert(0, IE)
from rows_io import load_rows
OUTD = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, 'rerun')
os.makedirs(OUTD, exist_ok=True)
BURN = datetime.timedelta(days=14)
BUDGETS = (0.05, 0.10, 0.20); PERIODS = (30, 14, 60); MODES = ('min1', 'carry'); NSEED = 50
TARGETS = {'lux': ['Procyon lotor'], 'mica': ['Ondatra zibethicus', 'Myocastor coypus'], 'wellington': [], 'nkhotakota': []}
PAIRS = (('layered', 'random'), ('alert', 'random'), ('alert', 'layered'))
KEYS = ('recall', 'w30', 'w90', 'med_delay', 'med_delay_cap')
name = sys.argv[1]
out = os.path.join(OUTD, 'seq_results_{}.json'.format(name))
if os.path.exists(out):
    sys.exit('refusing: output exists')
T0 = time.time()
D = pickle.load(open(os.path.join(SEQIN, 'seqin_{}.pkl'.format(name)), 'rb'))
REF = load_rows(name)
rows = REF['rows']; fa_all = REF['first_after']
COR = json.load(open(os.path.join(IE, 'outputs', 'corrected.json'), encoding='utf-8'))[name]
MK = C.Masker(D['classes'], D['kind'], D['genera'], D['orig'], D['genus_lab'], D['lvl'], D['ownsp'])
P = D['P']; n = len(rows); res = dict(name=name, n_eval=n, checks={})
assert n == len(D['site'])

# ------------------------------------------------------------------ check 1: per-sequence register of the paper
ev = D['events']; start = D['start']
bad_mass = bad_pick = bad_new = 0; maxdiff = 0.0
for q, r in enumerate(rows):
    v = ev[r['site']]; j = bisect.bisect_left(v, (r['t'], ''))
    reg = sorted({L for _, L in v[:j]})
    m = P[q] @ MK.masks(tuple(reg))
    maxdiff = max(maxdiff, abs(float(m.sum()) - r['mass'])); bad_mass += abs(float(m.sum()) - r['mass']) > 1e-9
    bad_pick += reg[int(m.argmax())] != r['reg_pick']; bad_new += (r['cls'] not in reg) != r['newcomer']
    assert abs(float(P[q] @ MK.weight(tuple(reg))) - float(m.sum())) < 1e-12
res['checks']['per_sequence_register_vs_rows'] = dict(n=n, mass_mismatch=int(bad_mass), max_abs_mass_diff=maxdiff, reg_pick_mismatch=int(bad_pick), newcomer_mismatch=int(bad_new))
print(name, 'check1', res['checks']['per_sequence_register_vs_rows'], round(time.time() - T0), 's', flush=True)
assert bad_mass == 0 and bad_pick == 0 and bad_new == 0

# ------------------------------------------------------------------ site data
by = collections.defaultdict(list)
for q in range(n):
    by[D['site'][q]].append(q)
rowkeys = {(D['site'][q], D['t'][q], D['cls'][q]) for q in range(n)}
SITES = []
for s in sorted(by):
    o0 = start[s] + BURN
    idx = sorted(by[s], key=lambda q: (D['t'][q], q))
    days = lambda t: (t - o0).total_seconds() / 86400.0
    R0 = frozenset(L for t, L in ev[s] if t < o0)
    side = [(days(t), L) for t, L in ev[s] if t >= o0 and (s, t, L) not in rowkeys]
    S = dict(id=s, origin=o0, idx=np.array(idx), t=np.array([days(D['t'][q]) for q in idx]), cls=[D['cls'][q] for q in idx], geo=[D['geo_label'][q] for q in idx],
             P=P[idx], R0=R0, side_t=np.array([x for x, _ in side]), side_cls=[L for _, L in side], ev_days=[(days(t), L) for t, L in ev[s]],
             newcomer=np.array([rows[q]['newcomer'] for q in idx]))
    assert S['t'].min() >= 0
    S['new'] = sorted(set(S['cls']) - R0)
    # the paper's set of classes first recorded after the set-up period, among evaluated sequences
    assert set(S['new']) == (set(S['cls']) & fa_all.get(s, set())), s
    SITES.append(S)
NS = len(SITES)
nrow = np.array([len(S['t']) for S in SITES]); nnew = np.array([len(S['new']) for S in SITES])
SETS = {'ge20': (nrow >= 20) & (nnew > 0), 'all': nnew > 0}
res['sites'] = dict(n=NS, n_ge20=int((nrow >= 20).sum()), n_with_new=int((nnew > 0).sum()), n_ge20_with_new=int(SETS['ge20'].sum()),
                    empty_setup_register=int(sum(len(S['R0']) == 0 for S in SITES)), new_classes_total=int(nnew.sum()), new_classes_ge20=int(nnew[SETS['ge20']].sum()),
                    side_events=int(sum(len(S['side_cls']) for S in SITES)), setup_events=int(sum(sum(x < 0 for x, _ in S['ev_days']) for S in SITES)),
                    span_days_median=float(np.median([S['t'].max() for S in SITES])),
                    seq_per_site_period={str(p): float(np.median([c for S in SITES for c in collections.Counter(C.period_index(S['t'], p)).values()])) for p in PERIODS},
                    site_periods={str(p): int(sum(len(set(C.period_index(S['t'], p))) for S in SITES)) for p in PERIODS})

# ------------------------------------------------------------------ check 2: B = 100%
chk = {}
for period in PERIODS:
    mis_side = 0; tot = 0; cov = dict(paper=[], full_side=[], full_strict=[]); dis_side_vs_paper = 0; dis_strict_vs_paper = 0
    for S in SITES:
        rev, tend, inR = C.simulate_site(S, 'random', 1.0, period, random.Random(0), side=True)
        assert rev.all()
        pj = C.period_index(S['t'], period)
        # independent: register of the paper (all annotated sequences) taken at the start of the period of each sequence
        ej = np.floor(np.array([x for x, _ in S['ev_days']]) / period + 1e-12).astype(int); eL = [L for _, L in S['ev_days']]
        regat = {j: {L for jj, L in zip(ej, eL) if jj < j} for j in set(pj.tolist())}
        want = np.array([c in regat[j] for c, j in zip(S['cls'], pj.tolist())])
        mis_side += int((want != inR).sum()); tot += len(inR)
        rev2, tend2, inR2 = C.simulate_site(S, 'random', 1.0, period, random.Random(0), side=False)
        known = ~S['newcomer']
        dis_side_vs_paper += int((inR != known).sum()); dis_strict_vs_paper += int((inR2 != known).sum())
        assert not (inR & ~known).any() and not (inR2 & ~inR).any()     # registers are nested: strict <= with side <= per-sequence
        cov['paper'].append(known.mean()); cov['full_side'].append(inR.mean()); cov['full_strict'].append(inR2.mean())
    chk[str(period)] = dict(n=tot, mismatch_full_review_with_side_events_vs_paper_register_at_period_start=mis_side,
                            seqs_known_in_paper_but_not_at_period_start=dis_side_vs_paper, seqs_known_in_paper_but_not_with_evaluated_only=dis_strict_vs_paper,
                            coverage_site_mean={k: 100 * float(np.mean(v)) for k, v in cov.items()},
                            coverage_site_mean_ge20={k: 100 * float(np.mean(np.array(v)[nrow >= 20])) for k, v in cov.items()})
    assert mis_side == 0
res['checks']['full_review'] = chk
print(name, 'check2', json.dumps(chk), round(time.time() - T0), 's', flush=True)


# ------------------------------------------------------------------ open loop (the paper's setting), same metric
def open_loop():
    o = {}
    sc = np.array([r['score'] for r in rows]); order = np.argsort(sc)          # as fix_analyze
    sites = collections.defaultdict(list)
    for q, r in enumerate(rows):
        sites[r['site']].append(q)
    # exact mirror of the streams of fix_analyze ('review', variant main) -> must reproduce corrected.json
    prand, rrand = random.Random(20261109), random.Random(20261111); per_b = {}
    for b in (10, 20, 2, 5, 30):
        per = {}
        for s, Q in sites.items():
            if len(Q) < 20:
                continue
            R = [rows[q] for q in Q]; truth = {r['cls'] for r in R}; newset = truth & fa_all.get(s, set())
            k = max(1, int(round(len(R) * b / 100))); acc = dict(layered=[], random=[])
            for _ in range(50):
                for m, oo in (('layered', C.layered_order([r['geo_label'] for r in R], k, prand)), ('random', rrand.sample(range(len(R)), k))):
                    if newset:
                        acc[m].append(len({R[i]['cls'] for i in oo} & newset) / len(newset))
            if newset:
                per[s] = dict(k=k, layered=float(np.mean(acc['layered'])), random=float(np.mean(acc['random'])), newset=newset, Q=Q)
        per_b[b] = per
    for b in (5, 10, 20):
        per = per_b[b]; ss = sorted(per); cj = COR['review']['main'][str(b)]
        lay = np.array([per[s]['layered'] for s in ss]); rnd = np.array([per[s]['random'] for s in ss])
        assert abs(100 * lay.mean() - cj['stratified']) < 1e-9 and abs(100 * rnd.mean() - cj['random']) < 1e-9, (100 * lay.mean(), cj['stratified'])
        k = int(round(n * b / 100)); al = np.zeros(n, bool); al[order[:k]] = True
        ag = []; asite = []
        for s in ss:
            Q = per[s]['Q']; ns_ = per[s]['newset']
            ag.append(len({rows[q]['cls'] for q in Q if al[q]} & ns_) / len(ns_))
            oo = sorted(Q, key=lambda q: sc[q])[:per[s]['k']]            # same k as the stratified review, ranked within the site
            asite.append(len({rows[q]['cls'] for q in oo} & ns_) / len(ns_))
        ag = np.array(ag); asite = np.array(asite)
        d = dict(n_sites=len(ss), stratified=C.boot_mean(100 * lay), random=C.boot_mean(100 * rnd), alert_global_rank=C.boot_mean(100 * ag), alert_site_rank=C.boot_mean(100 * asite),
                 corrected_json=dict(stratified=cj['stratified'], random=cj['random'], strat_minus_random=cj['strat_minus_random'],
                                     alert_sequence_recall=COR['alerts']['curve'][str(b)]['recall'], alert_sequence_recall_ci=COR['alerts']['recall_ci']['main'][str(b)]['ci']),
                 diff={'layered-random': C.boot_mean(100 * (lay - rnd)), 'alert_global-random': C.boot_mean(100 * (ag - rnd)), 'alert_global-layered': C.boot_mean(100 * (ag - lay)),
                       'alert_site-random': C.boot_mean(100 * (asite - rnd)), 'alert_site-layered': C.boot_mean(100 * (asite - lay))},
                 alerts_reviewed_at_these_sites=int(sum(al[q] for s in ss for q in per[s]['Q'])), stratified_reviewed_at_these_sites=int(sum(per[s]['k'] for s in ss)))
        tg = {}
        for f in TARGETS[name]:
            mm = np.array([r['newcomer'] and r['cls'] == f for r in rows])
            if mm.any():
                tg[f] = dict(n_first=int(mm.sum()), n_sites=len({rows[q]['site'] for q in np.where(mm)[0]}), hits=int(al[mm].sum()),
                             corrected_json=COR['alerts_posthoc'][str(b)].get('first_' + f))
        d['target'] = tg
        o[str(b)] = d
    return o


res['open_loop'] = open_loop()
print(name, 'open loop done', round(time.time() - T0), 's', flush=True)

# ------------------------------------------------------------------ closed loop
def summarise(V, tg, stat):
    """V[policy][key] = array seeds x sites (NaN where undefined)."""
    o = {}
    with np.errstate(invalid='ignore', all='ignore'):
        sv = {p: {k: (np.nanmean(V[p][k], 0) if k in ('med_delay', 'med_delay_cap') else V[p][k].mean(0)) for k in V[p]} for p in C.POLICIES}
    import warnings
    for sname, mask in SETS.items():
        d = dict(n_sites=int(mask.sum()), policies={}, diff={})
        for p in C.POLICIES:
            e = {}
            for k in KEYS:
                x = sv[p][k][mask]; sc_ = 100.0 if k in ('recall', 'w30', 'w90') else 1.0
                e[k] = C.boot_mean(sc_ * x)
            e['coverage'] = C.boot_mean(100 * sv[p]['coverage'][mask])
            e['realised_budget_pooled'] = 100 * float(sv[p]['n_rev'][mask].sum() / nrow[mask].sum())
            e['realised_budget_site_mean'] = 100 * float((sv[p]['n_rev'][mask] / nrow[mask]).mean())
            e['reviews_mean'] = float(sv[p]['n_rev'][mask].sum())
            # pooled over classes (not site-averaged): share found, median delay over found class-site pairs
            e['pooled_recall'] = 100 * float((V[p]['recall'][:, mask] * nnew[mask]).sum(1).mean() / nnew[mask].sum())
            d['policies'][p] = e
        for a, b in PAIRS:
            e = {}
            for k in KEYS:
                sc_ = 100.0 if k in ('recall', 'w30', 'w90') else 1.0
                dd = sc_ * (sv[a][k][mask] - sv[b][k][mask]); e[k] = C.boot_mean(dd)
                if k == 'recall':
                    e['sites_better'] = int((dd > 1e-12).sum()); e['sites_equal'] = int((np.abs(dd) <= 1e-12).sum()); e['sites_worse'] = int((dd < -1e-12).sum())
            d['diff'][a + '-' + b] = e
        o[sname] = d
    o['alert_ties'] = dict(stat)
    T = {}
    for f, tsites in TSITES.items():
        if not len(tsites):
            continue
        e = dict(n_sites=len(tsites), n_sites_ge20=int((nrow[tsites] >= 20).sum()), policies={}, diff={})
        fs = {}
        for p in C.POLICIES:
            dl = tg[p][f]; found = ~np.isnan(dl)            # seeds x target sites (delay to review; NaN = not found)
            fs[p] = found.mean(0)
            with np.errstate(invalid='ignore', all='ignore'):
                import warnings as W
                with W.catch_warnings():
                    W.simplefilter('ignore')
                    med = np.nanmedian(dl, 1)
            e['policies'][p] = dict(found_sites_mean=float(found.sum(1).mean()), found_sites_min=int(found.sum(1).min()), found_sites_max=int(found.sum(1).max()),
                                    found_share=C.boot_mean(100 * fs[p]), median_delay_days=float(np.nanmean(med)) if not np.all(np.isnan(med)) else None,
                                    within30=100 * float((dl <= 30).mean()), within90=100 * float((dl <= 90).mean()))
        for a, b in PAIRS:
            e['diff'][a + '-' + b] = C.boot_mean(100 * (fs[a] - fs[b]))
        T[f] = e
    o['target'] = T
    return o


TSITES = {f: np.array([i for i, S in enumerate(SITES) if f in S['new']], int) for f in TARGETS[name]}
import warnings
warnings.simplefilter('ignore', RuntimeWarning)
res['closed_loop'] = {}; mcache = {}
for mode in MODES:
    for period in PERIODS:
        for B in BUDGETS:
            V = {p: {k: np.full((NSEED, NS), np.nan) for k in KEYS + ('coverage', 'n_rev')} for p in C.POLICIES}
            tg = {p: {f: np.full((NSEED, len(ts)), np.nan) for f, ts in TSITES.items()} for p in C.POLICIES}
            stat = collections.Counter()
            for p in C.POLICIES:
                for seed in range(NSEED):
                    rnd = random.Random('{}|{}|{}|{}|{}|{}'.format(name, mode, period, B, p, seed))
                    for i, S in enumerate(SITES):
                        rev, tend, inR = C.simulate_site(S, p, B, period, rnd, MK, mode=mode, mcache=mcache, stat=stat)
                        m = C.site_metrics(S, rev, tend, inR)
                        V[p]['coverage'][seed, i] = m['coverage']; V[p]['n_rev'][seed, i] = m['n_rev']
                        if m['n_new']:
                            for k in KEYS:
                                V[p][k][seed, i] = m[k]
                        for f, ts in TSITES.items():
                            if f in m['delay']:
                                tg[p][f][seed, int(np.where(ts == i)[0][0])] = m['delay'][f]
            res['closed_loop']['{}|{}|{}'.format(mode, period, int(round(100 * B)))] = summarise(V, tg, stat)
            print(name, mode, period, B, 'done', round(time.time() - T0), 's', flush=True)
res['settings'] = dict(budgets=BUDGETS, periods=PERIODS, modes=MODES, seeds=NSEED, boot=2000, boot_seed=20261109, burn_days=14)
with open(out, 'x', encoding='utf-8') as fh:
    json.dump(res, fh, indent=1, default=str)
print(name, 'written', round(time.time() - T0), 's', flush=True)
