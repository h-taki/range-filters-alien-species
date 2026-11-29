"""Sequential (closed-loop) review: core functions. No upstream imports, numpy only.
Definitions mirrored from upstream/fix_build.py (masks) and image_eval/fix_analyze.py (layered_order); see README.md.
"""
import collections, math, random
import numpy as np
RANK = {'species': 0, 'genus': 1, 'family': 2, 'order': 3, 'class': 4, 'none': 9}
POLICIES = ('alert', 'layered', 'random')


class Masker:
    """Candidate-maximum bookkeeping of fix_build.masks (C3) on a subset of label columns.
    weight(cands)[i] = 1 if label i counts for some candidate, else 0; mass on the register = p @ weight."""

    def __init__(self, classes, kind, genera, orig, genus_lab, lvl, ownsp):
        self.classes = list(classes); self.ix = {c: i for i, c in enumerate(self.classes)}
        self.kind = kind; self.genera = {c: set(genera[c]) for c in classes}
        self.orig = np.asarray(orig, bool); self.genus_lab = np.asarray(genus_lab); self.lvl = np.asarray(lvl)
        self.ownsp = np.asarray(ownsp, bool); self.spgen = np.isin(self.lvl, ['species', 'genus'])
        self.cache = {}; self.wcache = {}

    def masks(self, cands):
        key = tuple(cands)
        if key in self.cache:
            return self.cache[key]
        n = self.orig.shape[1]; M = np.zeros((n, len(cands))); own = np.zeros((n, len(cands)), bool)
        for j, c in enumerate(cands):
            i = self.ix[c]; m = self.orig[i].copy(); sp = self.kind[c] == 'species'
            if not (sp and not self.ownsp[i]):
                own[:, j] = self.orig[i]
            if sp and m.any() and (self.lvl[m] == 'species').all():
                og = set()
                for o in cands:
                    if o != c:
                        og |= self.genera[o]
                if not (self.genera[c] & og):
                    m = m | (np.isin(self.genus_lab, list(self.genera[c])) & self.spgen)
            M[:, j] = m
        rk = np.array([RANK[self.kind[c]] for c in cands])
        for i in np.where(M.sum(1) > 1)[0]:
            js = np.where((M[i] > 0) & own[i])[0]; M[i] = 0
            if len(js):
                b = rk[js].min(); w = js[rk[js] == b]
                if len(w) == 1:
                    M[i, w[0]] = 1
        self.cache[key] = M
        return M

    def weight(self, cands):
        key = tuple(cands)
        if key not in self.wcache:
            self.wcache[key] = self.masks(key).sum(1) if key else np.zeros(self.orig.shape[1])
        return self.wcache[key]


def layered_order(labels, k, prand):
    """fix_analyze.layered_order, with the list of geofence labels instead of rows."""
    strata = collections.defaultdict(list)
    for i, g in enumerate(labels):
        strata[g].append(i)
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


def n_reviews(n, B, mode, acc):
    """Number reviewed in one period with n evaluated sequences. Returns (k, new carry).
    min1 : k = round(B*n) (Python round, as fix_analyze), at least 1 when n > 0, at most n.
    carry: the site accumulates B*n; k = floor of the accumulated credit (no minimum), remainder carried."""
    if n == 0:
        return 0, acc
    if mode == 'min1':
        return min(n, max(1, int(round(B * n)))), acc
    acc = acc + B * n; k = min(n, int(math.floor(acc + 1e-9)))
    return k, acc - k


def period_index(t_days, period):
    """Period of a sequence; t_days = days since the end of the set-up period. [j*period, (j+1)*period)."""
    return np.floor(np.asarray(t_days, float) / period + 1e-12).astype(int)


def simulate_site(S, policy, B, period, rnd, masker=None, mode='min1', side=False, mcache=None, stat=None):
    """One site, one run. S: dict(id, t=days since end of set-up (sorted), cls, geo, P, R0, side_t, side_cls).
    All sequences of a period are scored against the register at the START of the period; the reviewed ones are
    drawn; at the END of the period the classes of the reviewed sequences (only) are added to the register.
    side=True also adds, at the end of each period, the classes of annotated sequences that are not evaluated
    sequences (used only for the consistency check against the paper's register).
    Returns reviewed (bool), tend (review time = period end, days), inR (true class in register at period start)."""
    t = S['t']; n = len(t); cls = S['cls']
    pj = period_index(t, period); R = set(S['R0'])
    reviewed = np.zeros(n, bool); inR = np.zeros(n, bool); tend = (pj + 1) * float(period)
    sj = period_index(S['side_t'], period) if side and len(S['side_t']) else None
    acc = 0.0; i = 0; sp = 0
    while i < n:
        j = pj[i]; e = i
        while e < n and pj[e] == j:
            e += 1
        if sj is not None:      # side events of earlier periods (also of periods without evaluated sequences)
            while sp < len(sj) and sj[sp] < j:
                R.add(S['side_cls'][sp]); sp += 1
        m = e - i
        for q in range(i, e):
            inR[q] = cls[q] in R
        k, acc = n_reviews(m, B, mode, acc)
        if k > 0:
            if k >= m:
                o = range(m)
            elif policy == 'random':
                o = rnd.sample(range(m), k)
            elif policy == 'layered':
                o = layered_order(S['geo'][i:e], k, rnd)
            else:
                key = (S['id'], period, int(j), tuple(sorted(R)))
                sc = mcache.get(key) if mcache is not None else None
                if sc is None:
                    mass = S['P'][i:e] @ masker.weight(tuple(sorted(R)))
                    sc = np.log(np.maximum(mass, 1e-12))
                    if mcache is not None:
                        mcache[key] = sc
                tb = [rnd.random() for _ in range(m)]
                oo = sorted(range(m), key=lambda q: (sc[q], tb[q])); o = oo[:k]
                if stat is not None:
                    stat['alert_draws'] += 1; stat['alert_boundary_ties'] += int(sc[oo[k - 1]] == sc[oo[k]])
            for q in o:
                reviewed[i + q] = True
            for q in o:
                R.add(cls[i + q])
        i = e
    return reviewed, tend, inR


def site_metrics(S, reviewed, tend, inR):
    """Per-site outcome of one run. New classes = classes of evaluated sequences that are not in R0."""
    t = S['t']; cls = S['cls']; first = {}; rev_t = {}; cap_t = {}
    for q in range(len(t)):
        c = cls[q]
        if c in S['R0']:
            continue
        first.setdefault(c, t[q])
        if reviewed[q]:
            if c not in rev_t or tend[q] < rev_t[c]:
                rev_t[c] = tend[q]
            cap_t.setdefault(c, t[q])
    new = sorted(first); d = dict(n_new=len(new), n_rev=int(reviewed.sum()), n=len(t), coverage=float(inR.mean()) if len(t) else float('nan'))
    d['delay'] = {c: float(rev_t[c] - first[c]) for c in rev_t}          # first record -> review (period end)
    d['delay_cap'] = {c: float(cap_t[c] - first[c]) for c in cap_t}      # first record -> capture of the reviewed sequence
    if new:
        dl = list(d['delay'].values())
        d['recall'] = len(dl) / len(new)
        d['w30'] = sum(x <= 30 for x in dl) / len(new); d['w90'] = sum(x <= 90 for x in dl) / len(new)
        d['med_delay'] = float(np.median(dl)) if dl else float('nan')
        d['med_delay_cap'] = float(np.median(list(d['delay_cap'].values()))) if dl else float('nan')
    return d


def boot_mean(x, n_boot=2000, seed=20261109):
    """Mean over sites and 95% percentile interval from resampling sites (NaN sites are skipped in each mean)."""
    x = np.asarray(x, float); n = len(x)
    if n == 0 or np.all(np.isnan(x)):
        return dict(mean=None, ci=[None, None], n=int(n), n_valid=0)
    rng = np.random.RandomState(seed); idx = rng.randint(0, n, (n_boot, n)); xs = x[idx]
    cnt = (~np.isnan(xs)).sum(1); bs = np.where(cnt > 0, np.nansum(xs, 1) / np.maximum(cnt, 1), np.nan)
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(mean=float(np.nanmean(x)), ci=[float(lo), float(hi)], n=int(n), n_valid=int((~np.isnan(x)).sum()))
