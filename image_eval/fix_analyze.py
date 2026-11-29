"""Main (corrected) analysis: all quantities of the image evaluation, computed from the sequence-level derived tables
(tables/rows_<name>.csv and tables/meta_<name>.json, read with rows_io.load_rows). No images and no classifier needed.
Random seeds: 20261109 (20261111 for the uniform random draws and the random tie orders); 2,000 site resamples,
percentile intervals, 50 draws of each review. The order of the calls to the random generators is part of the
definition of the reported intervals, so the blocks below must stay in this order.
All values are stored UNROUNDED (percent or fraction as named).
  python fix_analyze.py [output_dir]      (default output_dir: ./rerun)
Output: <output_dir>/corrected.json, <output_dir>/fig2_data_corrected.json. Requires numpy.
This is the published copy of the analysis script. It differs from the script that produced outputs/corrected.json
only in how the input is read (CSV + JSON instead of an internal binary file), in the bootstrap function being
defined here instead of imported, and in the output directory being an argument.
"""
import os, sys, json, collections, random
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rows_io import load_rows
NB = 2000


def boot(site, fn, rng):
    """Percentile interval from resampling sites with replacement (the same function as in upstream/bpc_mica_eval.py)."""
    us = np.unique(site); idx = {u: np.where(site == u)[0] for u in us}
    vals = []
    for _ in range(NB):
        pick = rng.choice(us, len(us), replace=True)
        ii = np.concatenate([idx[u] for u in pick])
        vals.append(fn(ii))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


FOCUS_E = {'mica': ['Ondatra zibethicus', 'Myocastor coypus'], 'wellington': ['possum', 'rabbit', 'mouse'],
           'nkhotakota': ['yellow_baboon', 'bushpig', 'greater_kudu'], 'lux': ['Procyon lotor']}
FOCUS_P = {'mica': ['Ondatra zibethicus', 'Myocastor coypus'], 'wellington': ['possum', 'rabbit', 'mouse'], 'nkhotakota': ['yellow_baboon', 'bushpig'],
           'lux': ['Procyon lotor']}
BUD = (2, 5, 10, 20, 30)
P100 = lambda x: 100 * float(x)


def layered_order(R, k, prand):
    strata = collections.defaultdict(list)
    for i, r in enumerate(R):
        strata[r['geo_label']].append(i)
    for v in strata.values():
        prand.shuffle(v)
    keys = sorted(strata, key=lambda x: prand.random()); o, j = [], 0
    while len(o) < k:
        added = False
        for key in keys:
            if j < len(strata[key]) and len(o) < k:
                o.append(strata[key][j]); added = True
        j += 1
        if not added:
            break
    return o


def analyse(name):
    D = load_rows(name)
    rows, fa_all, T, kinds = D['rows'], D['first_after'], D['T'], D['kinds']
    for c in T:
        for k in ('genera', 'family', 'order', 'species'):
            if isinstance(T[c].get(k), list):
                T[c][k] = set(T[c][k])
    n = len(rows); res = dict(name=name, n_units=D['n_units'], n_eval=n, info=D['info'])
    site = np.array([r['site'] for r in rows]); newm = np.array([r['newcomer'] for r in rows]); kn = ~newm
    spl = np.array([r['kind'] == 'species' for r in rows]); spn = newm & spl
    res['counts'] = dict(n_eval=n, known=int(kn.sum()), unreg=int(newm.sum()), sites=len(set(site)), sites_known=len(set(site[kn])), sites_unreg=len(set(site[newm])),
                         unreg_species_rank=int(spn.sum()), sites_unreg_species_rank=len(set(site[spn])),
                         unreg_kinds=dict(collections.Counter(r['kind'] for r in rows if r['newcomer'])),
                         unreg_distinct_site_class=len({(r['site'], r['cls']) for r in rows if r['newcomer']}),
                         site_countries=dict(collections.Counter(c for s, c in {(r['site'], str(r['country'])) for r in rows})),
                         tod=dict(collections.Counter(str(r['tod']) for r in rows)))
    for r in rows:
        r['reg_max'] = 'species' if r['reg_pick'] == r['cls'] else 'reassigned'
        r['site_max'] = 'species' if r['site_pick'] == r['cls'] else 'reassigned'
    conds = ['none', 'geo', 'site_max', 'reg_max', 'reg_anc']
    for grp, m in (('known', kn), ('newcomer', newm)):
        R = [r for r, k in zip(rows, m) if k]; d = {'n': len(R)}
        for cnd in conds:
            cnt = collections.Counter(r[cnd] for r in R)
            d[cnd] = {k: P100(v / max(len(R), 1)) for k, v in cnt.items()}; d[cnd + '_counts'] = dict(cnt)
        res[grp] = d
    sp = lambda key: np.array([r[key] == 'species' for r in rows], float)
    none_sp, g_sp, m_sp, s_sp = sp('none'), sp('geo'), sp('reg_max'), sp('site_max')
    maj = np.array([r['maj'] == r['cls'] for r in rows], float)
    res['known_correct'] = dict(none=P100(none_sp[kn].mean()), geo=P100(g_sp[kn].mean()), register=P100(m_sp[kn].mean()), site_list=P100(s_sp[kn].mean()),
                                majority=P100(maj[kn].mean()))
    # ---- random stream 1 (one generator used in sequence): register - geofence, alert at 10%, stratified vs classifier alone
    rng = np.random.RandomState(20261109)
    diff = m_sp - g_sp
    res['reg_minus_geo'] = dict(mean=P100(diff[kn].mean()), ci=[100 * x for x in boot(site[kn], lambda ii: diff[kn][ii].mean(), rng)])
    nc = [r for r in rows if r['newcomer']]
    close = lambda a, b: ('genus' if (T[a]['genera'] & T[b]['genera']) else 'family' if (T[a]['family'] & T[b]['family']) else 'other')
    res['absorb'] = dict(n=len(nc), pairs=collections.Counter('{} -> {}'.format(r['cls'], r['reg_pick']) for r in nc).most_common(25),
                         closeness_counts=dict(collections.Counter(close(r['cls'], r['reg_pick']) for r in nc)))

    def kind(r):
        a, p = T[r['cls']], T[r['reg_pick']]
        if a['kind'] != 'species' and p['kind'] == 'species':
            if (a['kind'] == 'genus' and p['genera'] <= a['genera']) or (a['kind'] == 'family' and p['family'] <= a['family']) or (a['kind'] == 'class' and p['cls'] == a['cls']):
                return 'coarse'
        if a['kind'] == 'species' and p['kind'] == 'species':
            return 'species_to_species'
        return 'other'
    res['absorb']['split'] = dict(collections.Counter(kind(r) for r in nc))
    res['absorb']['species_to_species_pairs'] = collections.Counter('{} -> {}'.format(r['cls'], r['reg_pick']) for r in nc if kind(r) == 'species_to_species').most_common(20)
    sc = np.array([r['score'] for r in rows]); order = np.argsort(sc)
    curve = {}
    for b in BUD:
        k = int(round(n * b / 100)); al = np.zeros(n, bool); al[order[:k]] = True
        corr = (al | (m_sp == 1)).astype(float); dk = corr - g_sp
        curve[b] = dict(n_alerts=k, recall=P100(al[newm].mean()), known_correct=P100(corr[kn].mean()), known_minus_geo=P100(dk[kn].mean()),
                        boundary_tie=bool(k < n and sc[order[k - 1]] == sc[order[k]]))
        if b == 10:
            curve[b]['known_minus_geo_ci'] = [100 * x for x in boot(site[kn], lambda ii: dk[kn][ii].mean(), rng)]
    foc = {}
    for f in FOCUS_E[name] + (['Procyon lotor'] if name == 'mica' else []):
        R = [r for r in rows if r['cls'] == f]
        if not R:
            continue
        d = {}
        for cc in sorted({str(r['country']) for r in R}) + ['ALL']:
            Rc = [r for r in R if cc == 'ALL' or str(r['country']) == cc]
            d[cc] = dict(n=len(Rc), none_species=sum(r['none'] == 'species' for r in Rc), geo_species=sum(r['geo'] == 'species' for r in Rc),
                         geo_cat=dict(collections.Counter(r['geo'] for r in Rc)), geo_out=collections.Counter(r['geo_label'].split(';')[-1] for r in Rc).most_common(5),
                         none_out=collections.Counter(r['none_label'].split(';')[-1] for r in Rc).most_common(4), known=sum(not r['newcomer'] for r in Rc),
                         reg_correct_known=sum((not r['newcomer']) and r['reg_pick'] == r['cls'] for r in Rc))
        foc[f] = d
    res['focus'] = foc
    sites = collections.defaultdict(list)
    for r in rows:
        sites[r['site']].append(r)
    prand = random.Random(20261109); lv = {}
    for b in (10, 20):
        per = []
        for s, R in sites.items():
            if len(R) < 20:
                continue
            truth = {r['cls'] for r in R}; newset = truth & fa_all.get(s, set())
            machine = {r['mclass'] for r in R} - {None}
            k = max(1, int(round(len(R) * b / 100))); m3n = []
            for _ in range(50):
                o = layered_order(R, k, prand); est = {R[i]['cls'] for i in o}
                if newset:
                    m3n.append(len(est & newset) / len(newset))
            per.append(dict(k=k, m0_false=len(machine - truth), m0_new=(len(machine & newset) / len(newset)) if newset else None, m3_new=float(np.mean(m3n)) if m3n else None))
        Pp = [p for p in per if p['m0_new'] is not None]
        dn = np.array([p['m3_new'] - p['m0_new'] for p in Pp]); u = np.arange(len(Pp))
        lv[b] = dict(n_sites=len(per), n_sites_with_new=len(Pp), checks_total=int(sum(p['k'] for p in per)), m0_false=float(np.mean([p['m0_false'] for p in per])),
                     m0_new=P100(np.mean([p['m0_new'] for p in Pp])), m3_new=P100(np.mean([p['m3_new'] for p in Pp])),
                     diff=dict(mean=P100(dn.mean()), ci=[100 * x for x in boot(u.astype(str), lambda ii: dn[ii].mean(), rng)]),
                     n_sites_strat_below_clf=int((dn < 0).sum()))
    res['strat_vs_classifier_eval'] = lv
    res['mclass'] = dict(n_multi_match_rows=int(sum(r['mclass_nmatch'] > 1 for r in rows)), n_false_name_rows=int(sum(str(r['mclass']).startswith('?') for r in rows)))
    # ---- random stream 2: species-rank unregistered sequences and first records of the focal species
    rng = np.random.RandomState(20261109); ph = {}
    for b in BUD:
        k = int(round(n * b / 100)); al = np.zeros(n, bool); al[order[:k]] = True
        d = dict(recall_species_rank=P100(al[spn].mean()) if spn.any() else None)
        if spn.any() and b == 10:
            d['recall_species_rank_ci_posthoc_stream'] = [100 * x for x in boot(site[spn], lambda ii: al[spn][ii].mean(), rng)]
        for f in FOCUS_P[name]:
            m = np.array([r['newcomer'] and r['cls'] == f for r in rows])
            if m.any():
                d['first_' + f] = dict(n=int(m.sum()), n_sites=int(len(set(site[m]))), hits=int(al[m].sum()), recall=P100(al[m].mean()),
                                       ci=[100 * x for x in boot(site[m], lambda ii: al[m][ii].mean(), rng)] if len(set(site[m])) > 1 else None)
        ph[b] = d
    res['alerts_posthoc'] = ph
    fa_sp = {s: {L for L in v if kinds[L] == 'species'} for s, v in fa_all.items()}
    prand = random.Random(20261109); lv = {}
    for b in (10, 20):
        per = []
        for s, R in sites.items():
            if len(R) < 20:
                continue
            truth = {r['cls'] for r in R}; newset = truth & fa_sp.get(s, set())
            if not newset:
                continue
            machine = {r['mclass'] for r in R} - {None}
            k = max(1, int(round(len(R) * b / 100))); m3n = []
            for _ in range(50):
                o = layered_order(R, k, prand); m3n.append(len({R[i]['cls'] for i in o} & newset) / len(newset))
            per.append((len(machine & newset) / len(newset), float(np.mean(m3n))))
        if per:
            dn = np.array([b2 - a2 for a2, b2 in per]); u = np.arange(len(per)).astype(str)
            lv[b] = dict(n_sites=len(per), m0_new=P100(np.mean([a2 for a2, _ in per])), m3_new=P100(np.mean([b2 for _, b2 in per])),
                         diff=dict(mean=P100(dn.mean()), ci=[100 * x for x in boot(u, lambda ii: dn[ii].mean(), rng)]))
    res['strat_vs_classifier_species_rank'] = lv
    # ---- random stream 3: stratified review against a uniform random review
    ver = {}
    for variant, fa in (('main', fa_all), ('species_rank', fa_sp)):
        prand, rrand = random.Random(20261109), random.Random(20261111); o_ = {}
        for b in (10, 20, 2, 5, 30):
            per = []
            for s, R in sites.items():
                if len(R) < 20:
                    continue
                truth = {r['cls'] for r in R}; newset = truth & fa.get(s, set())
                if variant == 'species_rank' and not newset:
                    continue
                machine = {r['mclass'] for r in R} - {None}
                k = max(1, int(round(len(R) * b / 100))); acc = dict(layered=[], random=[])
                for _ in range(50):
                    for m, o in (('layered', layered_order(R, k, prand)), ('random', rrand.sample(range(len(R)), k))):
                        if newset:
                            acc[m].append(len({R[i]['cls'] for i in o} & newset) / len(newset))
                per.append(dict(k=k, has_new=bool(newset), m0=(len(machine & newset) / len(newset)) if newset else None,
                                layered=float(np.mean(acc['layered'])) if newset else None, random=float(np.mean(acc['random'])) if newset else None))
            Pp = [p for p in per if p['has_new']]
            dn = np.array([p['layered'] - p['random'] for p in Pp]); dc = np.array([p['layered'] - p['m0'] for p in Pp]); u = np.arange(len(Pp)).astype(str)
            o_[b] = dict(n_sites=len(per), n_sites_with_new=len(Pp), checks_total=int(sum(p['k'] for p in per)), checks_sites_with_new=int(sum(p['k'] for p in Pp)),
                         classifier=P100(np.mean([p['m0'] for p in Pp])), stratified=P100(np.mean([p['layered'] for p in Pp])), random=P100(np.mean([p['random'] for p in Pp])),
                         strat_minus_random=dict(mean=P100(dn.mean()), ci=[100 * x for x in boot(u, lambda ii: dn[ii].mean(), np.random.RandomState(20261109))],
                                                 sites_better=int((dn > 0).sum()), sites_equal=int((dn == 0).sum()), sites_worse=int((dn < 0).sum())),
                         strat_minus_classifier=dict(mean=P100(dc.mean()), ci=[100 * x for x in boot(u, lambda ii: dc[ii].mean(), np.random.RandomState(20261109))]))
        ver[variant] = {b: o_[b] for b in BUD}
    res['review'] = ver
    al_ = {}
    for nm, m in (('main', newm), ('species_rank', spn)):
        if not m.any():
            continue
        cur = dict(n=int(m.sum()), n_sites=int(len(set(site[m]))))
        for b in BUD:
            k = int(round(n * b / 100)); al = np.zeros(n, bool); al[order[:k]] = True
            cur[b] = dict(n_alerts=k, recall=P100(al[m].mean()), ci=[100 * x for x in boot(site[m], lambda ii: al[m][ii].mean(), np.random.RandomState(20261109))])
        al_[nm] = cur
    res['alerts'] = dict(curve=curve, recall_ci=al_)
    # ---- contrasts with fresh RandomState(20261109)
    def con(a, b, m=kn):
        d = (a - b)[m]
        return dict(mean=P100(d.mean()), ci=[100 * x for x in boot(site[m], lambda ii: d[ii].mean(), np.random.RandomState(20261109))])
    res['reg_minus_none'] = con(m_sp, none_sp); res['reg_minus_site_list'] = con(m_sp, s_sp); res['reg_minus_majority'] = con(m_sp, maj)
    res['reg_minus_geo_fresh_seed'] = con(m_sp, g_sp); res['none_minus_geo'] = con(none_sp, g_sp)
    nreg = np.array([r['nreg'] for r in rows]); ncomp = np.array([r['ncomp'] for r in rows]); m6 = kn & (nreg >= 6)
    res['register'] = dict(median_register=float(np.median(nreg[kn])), median_site_list=float(np.median(ncomp[kn])), share_one_class=P100((nreg[kn] == 1).mean()),
                           n_one_class=int((nreg[kn] == 1).sum()), ge6=dict(n=int(m6.sum()), register=P100(m_sp[m6].mean()), geo=P100(g_sp[m6].mean()), gain=P100((m_sp - g_sp)[m6].mean())))
    ex = collections.Counter((r['cls'], r['site_pick']) for r in rows if not r['newcomer'] and r['reg_pick'] == r['cls'] and r['site_pick'] != r['cls'])
    tot = sum(ex.values())
    res['site_list_extra_errors'] = dict(n=tot, to_genus_family=sum(c for (a, b), c in ex.items() if kinds[b] in ('genus', 'family')),
                                         by_kind=dict(collections.Counter()), top=[(a, b, c, kinds[b]) for (a, b), c in ex.most_common(8)])
    bk = collections.Counter()
    for (a, b), c in ex.items():
        bk[kinds[b]] += c
    res['site_list_extra_errors']['by_kind'] = dict(bk)
    mass = np.array([r['mass'] for r in rows]); vals, inv, cnt = np.unique(sc, return_inverse=True, return_counts=True); tied = cnt[inv] > 1
    rngt = np.random.RandomState(20261111); orders = [np.lexsort((rngt.random_sample(n), sc)) for _ in range(100)]; rr = {}
    for b in BUD:
        k = int(round(n * b / 100)); rec = []
        for o in orders:
            al = np.zeros(n, bool); al[o[:k]] = True; rec.append(100 * float(al[newm].mean()))
        rr[b] = dict(recall_min=min(rec), recall_max=max(rec), units_tied_at_boundary=int((sc == sc[order[k - 1]]).sum()))
    res['ties'] = dict(share_tied=P100(tied.mean()), n_tied=int(tied.sum()), n_mass_zero=int((mass == 0).sum()), random_orders=rr)
    a10 = curve[10]; h = res['reg_minus_geo']
    res['thresholds'] = dict(register_gain_ge10=bool(h['mean'] >= 10 and h['ci'][0] > 0), alert_recall_ge40=bool(a10['recall'] >= 40),
                             alert_full_rule=bool(a10['recall'] >= 40 and a10['known_minus_geo'] >= 10 and a10['known_minus_geo_ci'][0] > 0))
    if spn.any():
        res['thresholds']['alert_recall_ge40_species_rank'] = bool(al_['species_rank'][10]['recall'] >= 40)
    return res


TITLES = [('nkhotakota', 'Nkhotakota, Malawi (development)'), ('wellington', 'Wellington, New Zealand (development)'),
          ('mica', 'MICA, BE/NL/DE wetlands (held out)'), ('lux', 'Luxembourg (held out)')]
OUTDIR = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, 'rerun')
os.makedirs(OUTDIR, exist_ok=True)
out = {}; fig = {}
for name, title in TITLES:
    r = analyse(name); out[name] = r; fig[title] = {}
    coarse = 100.0 * r['absorb']['split'].get('coarse', 0) / max(r['newcomer']['n'], 1)
    for grp in ('known', 'newcomer'):
        for c in ('none', 'geo', 'reg_max'):
            d = r[grp][c]
            v = {k: d.get(k, 0.0) for k in ('species', 'lineage_rollup', 'higher_rollup', 'blank_unknown')}
            v['wrong'] = d.get('wrong_species', 0.0) + d.get('wrong_higher', 0.0) + d.get('reassigned', 0.0)
            cp = coarse if (grp == 'newcomer' and c == 'reg_max') else 0.0
            v['coarse'] = cp; v['wrong'] -= cp
            if not (grp == 'newcomer' and c == 'reg_max'):
                v = {k: round(x, 2) for k, x in v.items()}
            fig[title][grp + '/' + c] = v
    print(name, 'done', flush=True)
for nm, obj in (('corrected.json', out), ('fig2_data_corrected.json', fig)):
    p = os.path.join(OUTDIR, nm)
    if os.path.exists(p):
        sys.exit('refusing: output exists ' + nm)
    json.dump(obj, open(p, 'w', encoding='utf-8'), indent=1, default=str)
