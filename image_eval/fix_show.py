"""Prints the contents of a corrected.json (default: outputs/corrected.json) with two decimals.
  python fix_show.py [path/to/corrected.json]
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'outputs', 'corrected.json'), encoding='utf-8'))
r2 = lambda x: None if x is None else (round(x, 2) if isinstance(x, float) else x)
rl = lambda v: [round(x, 2) for x in v] if v else v
for nm, o in d.items():
    print('=====', nm, o['n_units'], o['info'])
    print(' counts', o['counts'])
    print(' known_correct', {k: r2(v) for k, v in o['known_correct'].items()})
    for g in ('known', 'newcomer'):
        for c in ('none', 'geo', 'site_max', 'reg_max', 'reg_anc'):
            print('  ', g, c, {k: r2(v) for k, v in o[g][c].items()})
    for k in ('reg_minus_geo', 'reg_minus_geo_fresh_seed', 'reg_minus_none', 'reg_minus_site_list', 'reg_minus_majority', 'none_minus_geo'):
        print(' ', k, r2(o[k]['mean']), rl(o[k]['ci']))
    print(' register', o['register'])
    print(' extra', o['site_list_extra_errors'])
    print(' absorb split', o['absorb']['split'], o['absorb']['closeness_counts'], o['absorb']['pairs'][:8])
    print(' sp pairs', o['absorb']['species_to_species_pairs'][:10])
    for b, c in o['alerts']['curve'].items():
        print('  alert', b, {k: (rl(v) if isinstance(v, list) else r2(v)) for k, v in c.items()})
    for v, a in o['alerts']['recall_ci'].items():
        print('  alertci', v, a['n'], a['n_sites'], {b: (r2(a[b]['recall']), rl(a[b]['ci'])) for b in ('2', '5', '10', '20', '30')})
    for b, c in o['alerts_posthoc'].items():
        print('  posthoc', b, json.dumps(c, default=lambda x: x)[:400])
    print(' strat_vs_classifier_eval', {b: (v['n_sites'], v['n_sites_with_new'], v['checks_total'], r2(v['m0_new']), r2(v['m3_new']), r2(v['diff']['mean']), rl(v['diff']['ci']), r2(v['m0_false']), v['n_sites_strat_below_clf']) for b, v in o['strat_vs_classifier_eval'].items()})
    print(' strat_vs_classifier_species_rank', {b: (v['n_sites'], r2(v['m0_new']), r2(v['m3_new']), r2(v['diff']['mean']), rl(v['diff']['ci'])) for b, v in o['strat_vs_classifier_species_rank'].items()})
    print(' mclass', o['mclass'])
    for var, vv in o['review'].items():
        for b, v in vv.items():
            print('  review', var, b, v['n_sites'], v['n_sites_with_new'], v['checks_total'], v['checks_sites_with_new'], 'clf', r2(v['classifier']), 'str', r2(v['stratified']), 'rnd', r2(v['random']),
                  'S-R', r2(v['strat_minus_random']['mean']), rl(v['strat_minus_random']['ci']), 'S-C', r2(v['strat_minus_classifier']['mean']), rl(v['strat_minus_classifier']['ci']))
    print(' ties', r2(o['ties']['share_tied']), o['ties']['n_tied'], o['ties']['n_mass_zero'], {b: (r2(v['recall_min']), r2(v['recall_max']), v['units_tied_at_boundary']) for b, v in o['ties']['random_orders'].items()})
    print(' thresholds', o['thresholds'])
    for f, v in o['focus'].items():
        for cc, x in v.items():
            print('  focus', f, cc, x)
