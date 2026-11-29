"""Tests on small synthetic data whose answers can be worked out by hand. python seq_test.py"""
import random, sys, collections
sys.dont_write_bytecode = True
import numpy as np
import seq_core as C
ok = 0


def check(name, got, want):
    global ok
    good = (np.allclose(got, want, equal_nan=True) if isinstance(want, (float, list, np.ndarray)) else got == want)
    print(('PASS ' if good else 'FAIL ') + name, '' if good else ' got {} want {}'.format(got, want))
    assert good
    ok += 1


# labels: one column per class a, b, c (species). Classes share no genus -> weight(R) = indicator of the columns of R
cl = ['a', 'b', 'c']
MK = C.Masker(cl, {x: 'species' for x in cl}, {'a': ['ga'], 'b': ['gb'], 'c': ['gc']}, np.eye(3, dtype=bool),
              np.array(['ga', 'gb', 'gc']), np.array(['species'] * 3), np.array([True] * 3))
check('weight {a}', list(MK.weight(('a',))), [1, 0, 0])
check('weight {a,b}', list(MK.weight(('a', 'b'))), [1, 1, 0])
check('weight {}', list(MK.weight(())), [0, 0, 0])

# ---- site A. Set-up register {a}. period 30 d, B = 25%: period 0 has 4 sequences -> k=1, period 1 has 3 -> round(.75)=1
#  columns of P: p(a) p(b) p(c)
A = dict(id='A', R0=frozenset(['a']), side_t=[], side_cls=[],
         t=np.array([1., 2., 3., 4., 35., 36., 40.]), cls=['a', 'b', 'a', 'a', 'b', 'c', 'a'], geo=['X', 'Y', 'X', 'X', 'Y', 'Z', 'X'],
         P=np.array([[.9, .05, .05], [.1, .8, .1], [.8, .1, .1], [.7, .2, .1], [.1, .8, .1], [.1, .1, .8], [.8, .1, .1]]))
rev, tend, inR = C.simulate_site(A, 'alert', 0.25, 30, random.Random(0), MK)
# period 0, R={a}: masses .9 .1 .8 .7 -> review day 2 (b). R={a,b} from day 30.
# period 1, R={a,b}: masses .9 (b) .2 (c) .9 (a) -> review day 36 (c).
check('A alert reviewed', list(rev), [False, True, False, False, False, True, False])
check('A alert review time', list(tend), [30., 30, 30, 30, 60, 60, 60])
check('A alert inR (b is known in period 1 only because it was reviewed)', list(inR), [True, False, True, True, True, False, True])
m = C.site_metrics(A, rev, tend, inR)
check('A alert recall', m['recall'], 1.0)
check('A alert delays', [m['delay']['b'], m['delay']['c']], [28., 24.])
check('A alert w30/w90', [m['w30'], m['w90']], [1.0, 1.0])
check('A alert median delay', m['med_delay'], 26.0)
check('A alert capture delay', [m['delay_cap']['b'], m['delay_cap']['c']], [0., 0.])
check('A alert coverage', m['coverage'], 5 / 7)

# ---- site A2: an unreviewed sequence must NOT update the register.
# same as A but the day-3 sequence of class a has mass .05 on a -> it is the alert of period 0; b (day 2) is not reviewed.
A2 = dict(A); A2['id'] = 'A2'; A2['P'] = A['P'].copy(); A2['P'][2] = [.05, .9, .05]
rev, tend, inR = C.simulate_site(A2, 'alert', 0.25, 30, random.Random(0), MK)
# period 1, R still {a}: masses .1 (b, day 35) .1 (c, day 36) .8 -> tie between b and c: one of the two, random tie-break
check('A2 period 0 review', list(rev[:4]), [False, False, True, False])
check('A2 inR (b is never registered before it is reviewed)', list(inR), [True, False, True, True, False, False, True])
check('A2 one of the tied pair', (int(rev[4]) + int(rev[5]), bool(rev[6])), (1, False))
got = collections.Counter()
for s in range(400):
    rev, tend, inR = C.simulate_site(A2, 'alert', 0.25, 30, random.Random(s), MK); got[int(np.where(rev[4:])[0][0])] += 1
check('A2 tie broken at random (both orders occur, roughly evenly)', 150 < got[0] < 250 and got[0] + got[1] == 400, True)
# deterministic version: b at day 35 has mass .05 on a
A3 = dict(A2); A3['id'] = 'A3'; A3['P'] = A2['P'].copy(); A3['P'][4] = [.05, .9, .05]
rev, tend, inR = C.simulate_site(A3, 'alert', 0.25, 30, random.Random(0), MK)
m = C.site_metrics(A3, rev, tend, inR)
check('A3 reviewed', list(rev), [False, False, True, False, True, False, False])
check('A3 recall (b found late, c missed)', m['recall'], 0.5)
check('A3 delay of b: first record day 2, reviewed at day 60', m['delay']['b'], 58.0)
check('A3 capture delay of b (reviewed sequence taken on day 35)', m['delay_cap']['b'], 33.0)
check('A3 w30/w90 (denominator = both new classes)', [m['w30'], m['w90']], [0.0, 0.5])
check('A3 coverage 3/4 and 1/3 -> 4/7', m['coverage'], 4 / 7)

# ---- site B: stratified review. One period, 4 sequences, labels X X Y Z, classes a a b c, B=75% -> k=3 = number of strata
Bs = dict(id='B', R0=frozenset(['a']), side_t=[], side_cls=[], t=np.array([5., 6., 7., 8.]), cls=['a', 'a', 'b', 'c'], geo=['X', 'X', 'Y', 'Z'], P=np.zeros((4, 3)))
allok = True; firstx = collections.Counter()
for s in range(200):
    rev, tend, inR = C.simulate_site(Bs, 'layered', 0.75, 30, random.Random(s))
    allok &= bool(rev[2] and rev[3] and (rev[0] != rev[1])); firstx[bool(rev[0])] += 1
check('B layered: one per stratum in every draw (b and c always found)', allok, True)
check('B layered: the X sequence is chosen at random', 60 < firstx[True] < 140, True)
allok = True
for s in range(200):
    rev, _, _ = C.simulate_site(Bs, 'layered', 0.5, 30, random.Random(s)); allok &= bool(rev.sum() == 2 and not (rev[0] and rev[1]))
check('B layered k=2: two different strata', allok, True)
cnt = np.zeros(4)
for s in range(4000):
    rev, _, _ = C.simulate_site(Bs, 'random', 0.5, 30, random.Random(s)); cnt += rev
check('B random: k=2 in every draw', float(cnt.sum()), 8000.0)
check('B random: inclusion probability about 1/2 each', bool(np.all(np.abs(cnt / 4000 - .5) < .04)), True)
B2 = dict(Bs); B2['id'] = 'B2'; B2['t'] = np.array([5., 6., 7., 8., 31.]); B2['cls'] = ['a', 'a', 'b', 'c', 'c']; B2['geo'] = ['X', 'X', 'Y', 'Z', 'Z']; B2['P'] = np.zeros((5, 3))
rev, tend, inR = C.simulate_site(B2, 'layered', 0.75, 30, random.Random(1))
check('B2 inR: c unregistered in period 0, registered in period 1', list(inR), [True, True, False, False, True])

# ---- number reviewed per period
check('k: n=1, B=5% -> 1 (minimum)', C.n_reviews(1, .05, 'min1', 0)[0], 1)
check('k: n=0 -> 0', C.n_reviews(0, .2, 'min1', 0)[0], 0)
check('k: n=25, B=10% -> round(2.5)=2 (Python rounds half to even, as fix_analyze)', C.n_reviews(25, .10, 'min1', 0)[0], 2)
check('k: n=35, B=10% -> round(3.5)=4', C.n_reviews(35, .10, 'min1', 0)[0], 4)
check('k: n=3, B=100% -> 3', C.n_reviews(3, 1.0, 'min1', 0)[0], 3)
k1, a1 = C.n_reviews(10, .25, 'carry', 0.0); k2, a2 = C.n_reviews(2, .25, 'carry', a1)
check('carry: 10 -> 2 (credit .5), then 2 -> 1 (credit 0)', [k1, a1, k2, a2], [2, .5, 1, 0.])
check('carry: n=3, B=5% -> 0', C.n_reviews(3, .05, 'carry', 0.0)[0], 0)

# ---- periods: [0,30) is period 0; a sequence exactly at day 30 belongs to period 1; empty periods are skipped
check('period index', list(C.period_index([0., 29.999, 30., 59.9, 60., 200.], 30)), [0, 0, 1, 1, 2, 6])
Cs = dict(id='C', R0=frozenset(), side_t=[], side_cls=[], t=np.array([0., 30., 200.]), cls=['a', 'a', 'b'], geo=['X', 'X', 'X'], P=np.zeros((3, 3)))
rev, tend, inR = C.simulate_site(Cs, 'alert', 0.05, 30, random.Random(0), MK)     # empty register: mass 0; k=1 of 1 in each period
check('C all reviewed (n=1 per period)', list(rev), [True, True, True])
check('C review times', list(tend), [30., 60., 210.])
check('C inR: a registered only after the first review', list(inR), [False, True, False])
m = C.site_metrics(Cs, rev, tend, inR)
check('C delays: a 30 d, b 10 d', [m['delay']['a'], m['delay']['b']], [30., 10.])
rev, tend, inR = C.simulate_site(Cs, 'random', 0.05, 30, random.Random(0), mode='carry')
check('C carry at 5%: no review, recall 0', (int(rev.sum()), C.site_metrics(Cs, rev, tend, inR)['recall']), (0, 0.0))

# ---- side events (consistency check only): class c annotated in a non-evaluated sequence on day 10 -> registered from period 1
D = dict(A); D['id'] = 'D'; D['side_t'] = np.array([10.]); D['side_cls'] = ['c']
rev, tend, inR = C.simulate_site(D, 'alert', 1.0, 30, random.Random(0), MK, side=True)
check('D B=100%: all reviewed', bool(rev.all()), True)
check('D inR with side event', list(inR), [True, False, True, True, True, True, True])
rev, tend, inR = C.simulate_site(D, 'alert', 1.0, 30, random.Random(0), MK, side=False)
check('D inR without side event', list(inR), [True, False, True, True, True, False, True])

# ---- nested candidates (C3). classes: genus Anas, species Anas platyrhynchos, species cat (Felis catus)
# labels: 0 A. platyrhynchos (species), 1 Anas (genus), 2 A. crecca (species), 3 Felis catus (species), 4 Felis (genus)
cl = ['Anas', 'Anas platyrhynchos', 'cat']
orig = np.array([[1, 1, 1, 0, 0], [1, 0, 0, 0, 0], [0, 0, 0, 1, 0]], bool)
MN = C.Masker(cl, {'Anas': 'genus', 'Anas platyrhynchos': 'species', 'cat': 'species'}, {'Anas': ['anas'], 'Anas platyrhynchos': ['anas'], 'cat': ['felis']},
              orig, np.array(['anas', 'anas', 'anas', 'felis', 'felis']), np.array(['species', 'genus', 'species', 'species', 'genus']), np.array([False, True, True]))
check('nested: the species label goes to the species candidate', MN.masks(('Anas', 'Anas platyrhynchos')).tolist(), [[0, 1], [1, 0], [1, 0], [0, 0], [0, 0]])
check('alone: a species candidate expands to its genus', MN.masks(('Anas platyrhynchos',)).tolist(), [[1], [1], [1], [0], [0]])
check('two species of different genera: both expand', MN.masks(('Anas platyrhynchos', 'cat')).tolist(), [[1, 0], [1, 0], [1, 0], [0, 1], [0, 1]])
p = np.array([.3, .2, .1, .25, .15])
check('mass on register {A. platyrhynchos}', float(p @ MN.weight(('Anas platyrhynchos',))), 0.6)
check('mass on register {Anas, A. platyrhynchos, cat}', float(p @ MN.weight(('Anas', 'Anas platyrhynchos', 'cat'))), 1.0)

# ---- bootstrap helper
b = C.boot_mean([1.0, 1.0, 1.0]); check('boot constant', [b['mean']] + b['ci'], [1.0, 1.0, 1.0])
b = C.boot_mean([0.0, 1.0, float('nan')]); check('boot skips NaN in the mean', b['mean'], 0.5)
print('ALL {} CHECKS PASSED'.format(ok))
