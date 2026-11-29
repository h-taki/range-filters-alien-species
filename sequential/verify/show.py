"""Prints a summary of outputs/verify_<name>.json.   python show.py"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
f = lambda x: 'NA' if x is None else '{:.1f}'.format(x)
ci = lambda d: '{:+.1f} [{:+.1f}, {:+.1f}]'.format(d['mean'], d['ci'][0], d['ci'][1])
for nm in ('nkhotakota', 'wellington', 'mica', 'lux'):
    r = json.load(open(os.path.join(HERE, 'outputs', 'verify_{}.json'.format(nm))))
    print('=====', nm, 'eval', r['n_eval'], 'sites', r['n_sites'], 'base', r['n_base_sites'], 'target sites', r['n_target_sites'], 'mask', r['mask_port_check'], 'cal bins', r['calendar_bins'], r['calendar_origin'])
    for b in ('5', '10', '20'):
        x = r['runs'][b]; c = x['compare']
        print('-- B', b)
        for p in ('alert', 'layered', 'random'):
            e = c[p]
            s = '  cmp {:8s} recall orig {:.2f} mine {:.2f} d {:+.2f} | w30 orig {:.2f} mine {:.2f} | budget {:.2f}/{:.2f}'.format(p, e['recall_orig'], e['recall_mine'], e['recall_mine'] - e['recall_orig'], e['w30_orig'], e['w30_mine'], e['budget_orig'], e['budget_mine'])
            if 'target_found_orig' in e:
                s += ' | target found {:.2f}/{:.2f} delay {}/{} w30 {:.1f}/{:.1f}'.format(e['target_found_orig'], e['target_found_mine'], f(e['target_delay_orig']), f(e['target_delay_mine']), e['target_w30_orig'], e['target_w30_mine'])
            print(s)
        for pr in ('layered-random', 'alert-layered'):
            e = c[pr]; print('  cmp {:15s} orig {:+.2f} [{:+.2f}, {:+.2f}] mine {:+.2f} [{:+.2f}, {:+.2f}]'.format(pr, e['orig'], e['orig_ci'][0], e['orig_ci'][1], e['mine'], e['mine_ci'][0], e['mine_ci'][1]))
        for p in ('alert', 'layered', 'random', 'smem', 'apool', 'rpool'):
            e = x['policies'][p]; t = e['target']
            s = '  pol {:8s} recall {:.1f} [{:.1f}, {:.1f}] w30 {:.1f} budget base {:.1f} all {:.1f} seedSD {:.2f}'.format(p, e['recall']['mean'], e['recall']['ci'][0], e['recall']['ci'][1], e['w30']['mean'], e['realised_budget_pooled'], e['realised_budget_all_sites'], e['seed_sd_of_site_mean_recall'])
            if t:
                s += ' | target found {:.1f}/{} ({:.0f}%) delay {} w30 {:.1f}'.format(t['found_sites_mean'], t['n_sites'], t['found_share'], f(t['median_delay_days']), t['within30'])
            if 'calendar_bins_with_k0' in e:
                s += ' | k0 bins {}'.format(e['calendar_bins_with_k0'])
            print(s)
        for pr, e in x['diff'].items():
            s = '  diff {:15s} recall {} w30 {} better/worse {}/{}'.format(pr, ci(e['recall']), ci(e['w30']), e['sites_better'], e['sites_worse'])
            if 'target_found_share' in e:
                s += ' | target share ' + ci(e['target_found_share'])
            print(s)
        for p in ('alert', 'layered', 'smem'):
            a = x['policies'][p].get('accuracy')
            if a:
                for sn in ('base_sites', 'all_sites'):
                    d = a[sn]; print('  acc {:8s} {:10s} n {} correct_all {:.2f} inR {:.2f} correct|inR {:.2f} with-reviewed {:.2f} sd {:.3f}'.format(p, sn, d['n_seq'], d['correct_all'], d['class_in_register'], d['correct_given_in_register'], d['correct_all_counting_reviewed_as_correct'], d['seed_sd_correct_all']))
    for sn, d in r['paper_setting_accuracy'].items():
        print('  paper', sn, {k: round(v, 2) for k, v in d.items()})
