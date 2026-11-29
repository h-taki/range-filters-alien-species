"""Second implementation of the main (corrected) analysis, written separately from upstream/fix_build.py and
image_eval/fix_analyze.py. It starts from the upstream outputs (sequence probabilities, decisions, annotations), builds
its own evaluation rows, masks (c3_masks), alert and review strategies, and prints the values. Prints only.
C1 MICA units = human-labelled only. C2 Nkhotakota: register lookup and set-up period at the first image of the unit's
sequence. C3 nested labels -> most specific candidate. C4 classifier-alone list: most specific matching class.
Shared with the main implementation (imported from ../upstream): the data loaders, the taxonomy helpers
(parse, inside_mask, categorise), the bootstrap function and the random seeds (20261109; 20261111 for the uniform
random draws), so that the intervals can be compared digit by digit.
Also prints the two sensitivity values of Online Resource 1 (labels added from the genus kept for the species; the
earlier rule in which a label within more than one candidate was dropped).
  python check_f.py nk|wel|mica|lux ...      (needs the upstream outputs; data root from BPC_DATA_ROOT)
"""
import os, sys, json, bisect, collections, datetime, zipfile, random
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.join(HERE, '..', 'upstream')
ROOT = os.environ.get('BPC_DATA_ROOT') or os.path.abspath(UP)      # data root: see upstream/README.md
sys.path.insert(0, UP); os.chdir(ROOT)
import probe_p0_speciesnet_eval as E
from probe_p9_mask_audit import exclusive_masks
import bpc_mica_eval as BE
from bpc_lreg import BURN

RK = {'species': 0, 'genus': 1, 'family': 2, 'order': 3, 'class': 4, 'none': 9}
SEED = 20261109


def c3_masks(lp, T, orig, known, compete='exact'):
    n = len(lp); exact, cand = [], []
    for c in known:
        t = T[c]; o = orig[c]
        has_own = t['kind'] == 'species' and any((p['genus'], p['species']) in t['species'] for p, x in zip(lp, o) if x)
        fallback = t['kind'] == 'species' and not has_own
        exact.append(np.zeros(n, bool) if fallback else o.copy())
        m = o.copy()
        if t['kind'] == 'species' and o.any() and all(p['level'] == 'species' for p, x in zip(lp, o) if x):
            og = set()
            for q in known:
                if q != c:
                    og |= T[q]['genera']
            if not (t['genera'] & og):
                m = m | np.array([p['genus'] in t['genera'] and p['level'] in ('species', 'genus') for p in lp])
        cand.append(m)
    claim = np.stack(cand, 1); ex = np.stack(exact, 1) & claim
    comp = ex if compete == 'exact' else claim
    rk = np.array([RK[T[c]['kind']] for c in known], float)
    r = np.where(comp, rk[None, :], np.inf); best = r.min(1, keepdims=True)
    win = comp & (r == best) & np.isfinite(best)
    win[win.sum(1) > 1] = False
    out = claim.copy(); multi = claim.sum(1) > 1; out[multi] = win[multi]
    return {c: out[:, j] for j, c in enumerate(known)}


def build(T, events, units, labels, start, tkey='t', maskfn=c3_masks):
    classes = sorted(T); lp = [E.parse(l) for l in labels]
    orig = {c: E.inside_mask(lp, T[c]) for c in classes}; mc = {}

    def masses(cands):
        key = tuple(sorted(cands))
        if key not in mc:
            ex = maskfn(lp, T, {c: orig[c] for c in key}, list(key))
            mc[key] = (list(key), np.stack([ex[c] for c in key], 1).astype(float))
        return mc[key]
    bysite = collections.defaultdict(list)
    for s, t, L in events:
        bysite[s].append((t, L))
    for s in bysite:
        bysite[s].sort()
    rows = []
    for u in units:
        s0 = start.get(u['site'])
        if s0 is None or u[tkey] < s0 + BURN:
            continue
        v = bysite.get(u['site'], []); j = bisect.bisect_left(v, (u[tkey], ''))
        reg = sorted({L for _, L in v[:j]})
        if not reg:
            continue
        c = u['cls']; ks, M = masses(reg); mm = u['p'] @ M
        rows.append(dict(site=u['site'], cls=c, new=c not in reg, sp=T[c]['kind'] == 'species', regok=ks[int(mm.argmax())] == c,
                         geo=E.categorise(u['geo'], T[c]) == 'species', geo_label=u['geo'], score=float(np.log(max(mm.sum(), 1e-12))),
                         mass=float(mm.sum()), own=float(mm[ks.index(c)]) if c in ks else None, reg=reg, t=u[tkey]))
    return rows, bysite


def boot(site, fn, seed=SEED):
    return [100 * x for x in BE.boot(site, fn, np.random.RandomState(seed))]


def layered(R, k, pr):
    st = collections.defaultdict(list)
    for i, r in enumerate(R):
        st[r['geo_label']].append(i)
    for v in st.values():
        pr.shuffle(v)
    keys = sorted(st, key=lambda x: pr.random()); o, j = [], 0
    while len(o) < k:
        added = False
        for key in keys:
            if j < len(st[key]) and len(o) < k:
                o.append(st[key][j]); added = True
        j += 1
        if not added:
            break
    return o


def report(name, T, rows, bysite, start, focus=None):
    n = len(rows); site = np.array([r['site'] for r in rows]); new = np.array([r['new'] for r in rows]); kn = ~new
    regok = np.array([r['regok'] for r in rows], float); geo = np.array([r['geo'] for r in rows], float)
    print('== {} | evaluated {} known {} unregistered {} sites {}'.format(name, n, int(kn.sum()), int(new.sum()), len(set(site))))
    d = (regok - geo)[kn]; ci = boot(site[kn], lambda ii: d[ii].mean())
    print('  known correct: register {:.2f} geofence {:.2f} | diff {:+.2f} [{:.2f}, {:.2f}]'.format(100 * regok[kn].mean(), 100 * geo[kn].mean(), 100 * d.mean(), *ci))
    order = np.argsort(np.array([r['score'] for r in rows])); als = {}
    for b in (2, 5, 10, 20, 30):
        k = int(round(n * b / 100)); al = np.zeros(n, bool); al[order[:k]] = True; als[b] = al
    c10 = boot(site[new], lambda ii: als[10][new][ii].mean())
    print('  alert recall: ' + ' '.join('{}%: {:.2f}'.format(b, 100 * als[b][new].mean()) for b in als) + ' | 10% CI [{:.2f}, {:.2f}] reviewed {}'.format(*c10, int(als[10].sum())))
    spn = np.array([r['new'] and r['sp'] for r in rows])
    if name == 'mica':
        cs = boot(site[spn], lambda ii: als[10][spn][ii].mean())
        print('  species-rank unregistered {} at {} sites, recall 10% {:.2f} [{:.2f}, {:.2f}]'.format(int(spn.sum()), len(set(site[spn])), 100 * als[10][spn].mean(), *cs))
    if focus:
        m = np.array([r['new'] and r['cls'] == focus for r in rows]); cf = boot(site[m], lambda ii: als[10][m][ii].mean())
        print('  first {} records {} at {} sites, recall 10% {:.2f} [{:.2f}, {:.2f}]'.format(focus, int(m.sum()), len(set(site[m])), 100 * als[10][m].mean(), *cf))
    # review strategies
    classes = sorted(T); cache = {}

    def mclass(label):
        if label not in cache:
            ks = [k for k in classes if E.categorise(label, T[k]) == 'species']
            if ks:
                b = min(RK[T[k]['kind']] for k in ks); kb = [k for k in ks if RK[T[k]['kind']] == b]
                cache[label] = kb[0] if len(kb) == 1 else '?' + label.split(';')[-1]
            else:
                cache[label] = '?' + label.split(';')[-1] if E.parse(label)['level'] == 'species' else None
        return cache[label]
    first_after = {}
    for s, v in bysite.items():
        seen = {}
        for t, L in v:
            seen.setdefault(L, t)
        first_after[s] = {L for L, t in seen.items() if s in start and t >= start[s] + BURN}
    sites = collections.defaultdict(list)
    for r in rows:
        sites[r['site']].append(r)
    pr, rr = random.Random(SEED), random.Random(20261111)
    for b in (10, 20):
        per = []
        for s, R in sites.items():
            if len(R) < 20:
                continue
            truth = {r['cls'] for r in R}; ns = truth & first_after.get(s, set())
            mach = {mclass(r['geo_label']) for r in R} - {None}
            k = max(1, int(round(len(R) * b / 100))); la, ra = [], []
            for _ in range(50):
                o1 = layered(R, k, pr); o2 = rr.sample(range(len(R)), k)
                if ns:
                    la.append(len({R[i]['cls'] for i in o1} & ns) / len(ns)); ra.append(len({R[i]['cls'] for i in o2} & ns) / len(ns))
            per.append(dict(k=k, m0=len(mach & ns) / len(ns) if ns else None, lay=np.mean(la) if ns else None, rnd=np.mean(ra) if ns else None,
                            false=len(mach - truth)))
        P = [p for p in per if p['m0'] is not None]; u = np.arange(len(P)).astype(str)
        m0 = np.array([p['m0'] for p in P]); la = np.array([p['lay'] for p in P]); ra = np.array([p['rnd'] for p in P])
        c1 = boot(u, lambda ii: (la - m0)[ii].mean()); c2 = boot(u, lambda ii: (la - ra)[ii].mean())
        print('  review {}%: sites {} (with new classes {}) reviewed {} | classifier alone {:.1f} stratified {:.1f} random {:.1f} | strat-alone {:+.1f} [{:.1f}, {:.1f}] | '
              'strat-random {:+.1f} [{:.1f}, {:.1f}] | false classes alone {:.2f}'.format(b, len(per), len(P), sum(p['k'] for p in per), 100 * m0.mean(), 100 * la.mean(),
                                                                                   100 * ra.mean(), 100 * (la - m0).mean(), *c1, 100 * (la - ra).mean(), *c2,
                                                                                   np.mean([p['false'] for p in per])))
    return als[10]


def load_nk():
    import bpc_lreg as BL, bpc_nk_recount as NR
    BL.nk_data = NR.patched_nk_data()
    T, events, units, labels, start, _ = BE.dev_data('nkhotakota')
    P = os.path.join(ROOT, 'ext_data', 'bpc_nkhotakota_20261109'); L = os.path.join(P, 'lila_meta')
    z = zipfile.ZipFile([os.path.join(L, f) for f in os.listdir(L) if f.endswith('camera_traps.json.zip')][0])
    meta = json.loads(z.read(z.namelist()[0]))
    dt = {i['file_name']: i['datetime'] for i in meta['images'] if i.get('datetime')}
    byk = {}
    for l in open(os.path.join(P, 'records.jsonl'), encoding='utf-8'):
        r = json.loads(l)
        if r['status'] == 'ok':
            byk[(str(r['loc']), datetime.datetime.fromisoformat(r['t']), r['label'])] = r
    for u in units:
        u['t_first'] = datetime.datetime.fromisoformat(dt[byk[(u['site'], u['t'], u['cls'])]['seq_first']])
    return T, events, units, labels, start


def main():
    for w in sys.argv[1:]:
        tkey, focus = 't', None
        if w == 'nk':
            T, events, units, labels, start = load_nk(); tkey = 't_first'
        elif w == 'wel':
            T, events, units, labels, start, _ = BE.dev_data('wellington')
        elif w == 'mica':
            import r2_data_mica as RM
            T, events, units, labels, start, _ = BE.mica_data()
            hum = {(x['site'], x['t'], x['label_truth']): x['human'] for x in RM.read_sequences()[0]}
            units = [u for u in units if hum[(u['site'], u['t'], u['cls'])]]
        else:
            import bpc_lux_eval as LX
            T, events, units, labels, start, _ = LX.lux_data('human'); focus = 'Procyon lotor'
        rows, bysite = build(T, events, units, labels, start, tkey)
        al_new = report(w, T, rows, bysite, start, focus)
        r2, _ = build(T, events, units, labels, start, tkey, maskfn=lambda lp, T_, o, k: c3_masks(lp, T_, o, k, 'all'))
        kn = [r for r in r2 if not r['new']]; n = len(r2); o2 = np.argsort(np.array([r['score'] for r in r2])); a2 = np.zeros(n, bool); a2[o2[:int(round(n * 10 / 100))]] = True
        nw = np.array([r['new'] for r in r2])
        print('  [sensitivity: expansion claims also compete by rank] register {:.2f} alert10 {:.2f}'.format(100 * np.mean([r['regok'] for r in kn]), 100 * a2[nw].mean()))
        if w == 'mica':
            old, _ = build(T, events, units, labels, start, tkey, maskfn=exclusive_masks)
            n = len(old); oo = np.argsort(np.array([r['score'] for r in old])); k = int(round(n * 10 / 100)); ao = np.zeros(n, bool); ao[oo[:k]] = True
            nw = np.array([r['new'] for r in old])
            print('  --- why the alert recall changes (human-only units; old exclusive mask vs C3) ---')
            print('  old mask recall10 {:.2f} | C3 recall10 {:.2f} | k {}'.format(100 * ao[nw].mean(), 100 * al_new[nw].mean(), k))
            zk = np.array([(not r['new']) and r['own'] == 0 for r in old]); zk3 = np.array([(not r['new']) and r['own'] == 0 for r in rows])
            print('  known sequences whose own class has zero mass: old {} ({:.1f}% of known), C3 {}'.format(int(zk.sum()), 100 * zk.sum() / (~nw).sum(), int(zk3.sum())))
            print('  alerts at 10%: old mask -> unregistered {} known {} (of these known with zero own mass {}); C3 -> unregistered {} known {} (zero own mass {})'.format(
                int((ao & nw).sum()), int((ao & ~nw).sum()), int((ao & zk).sum()), int((al_new & nw).sum()), int((al_new & ~nw).sum()), int((al_new & zk3).sum())))
            mo = np.array([r['mass'] for r in old]); m3 = np.array([r['mass'] for r in rows])
            print('  median register mass, known: old {:.3f} C3 {:.3f}; unregistered: old {:.3f} C3 {:.3f}'.format(np.median(mo[~nw]), np.median(m3[~nw]), np.median(mo[nw]), np.median(m3[nw])))
            cc = collections.Counter(old[i]['cls'] for i in np.where(ao & zk)[0]); print('  classes of the old alerts on known sequences with zero own mass:', cc.most_common(5))
            gained = np.where(nw & al_new & ~ao)[0]; lost = np.where(nw & ao & ~al_new)[0]
            print('  unregistered newly alerted under C3: {} ; no longer alerted: {}'.format(len(gained), len(lost)))
            rk_old = np.empty(n, int); rk_old[oo] = np.arange(n); o3 = np.argsort(m3); rk3 = np.empty(n, int); rk3[o3] = np.arange(n)
            for i in list(gained[:3]):
                print('   gained: site {} class {} register {} | mass old {:.4f} (rank {}) C3 {:.4f} (rank {})'.format(old[i]['site'][:8], old[i]['cls'], len(old[i]['reg']), mo[i], rk_old[i], m3[i], rk3[i]))
            ex = [i for i in np.where(ao & zk & ~al_new)[0]][:3]
            for i in ex:
                print('   freed budget: known site {} class {} register has {} | mass old {:.4f} (rank {}) C3 {:.4f} (rank {})'.format(
                    old[i]['site'][:8], old[i]['cls'], [c for c in old[i]['reg'] if T[c]['kind'] != 'species' and (T[c]['genera'] & T[old[i]['cls']]['genera'] or T[c]['kind'] in ('class', 'family'))][:3],
                    mo[i], rk_old[i], m3[i], rk3[i]))


if __name__ == '__main__':
    main()
