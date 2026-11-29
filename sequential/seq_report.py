"""Tables from outputs/seq_results_<name>.json. python seq_report.py > tables.md (ASCII + numbers only)."""
import json, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = [('nkhotakota', 'Nkhotakota (dev)'), ('wellington', 'Wellington (dev)'), ('mica', 'MICA (held out)'), ('lux', 'Luxembourg (held out)')]
R = {n: json.load(open(os.path.join(HERE, 'outputs', 'seq_results_{}.json'.format(n)), encoding='utf-8')) for n, _ in NAMES}
POL = (('alert', 'alert'), ('layered', 'stratified'), ('random', 'random'))
PAIRS = (('layered-random', 'stratified - random'), ('alert-random', 'alert - random'), ('alert-layered', 'alert - stratified'))


def f(b, d=1, sign=False):
    if b is None or b.get('mean') is None:
        return 'n/a'
    s = '{:+.{d}f}' if sign else '{:.{d}f}'
    return (s + ' [' + s + ', ' + s + ']').format(b['mean'], b['ci'][0], b['ci'][1], d=d)


def g(x, d=1):
    return 'n/a' if x is None else '{:.{d}f}'.format(x, d=d)


def main_table(mode, period, sset, title):
    print('\n#### ' + title + '\n')
    print('| Dataset | B | Policy | Reviewed (% of sequences) | Recall of new classes, % [95% CI] | Found within 30 d, % | Found within 90 d, % | Median delay to review, d | Median delay to capture, d | Register coverage, % |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for n, t in NAMES:
        for B in (5, 10, 20):
            d = R[n]['closed_loop']['{}|{}|{}'.format(mode, period, B)][sset]
            for p, pl in POL:
                e = d['policies'][p]
                print('| {} (n={}) | {} | {} | {} | {} | {} | {} | {} | {} | {} |'.format(t, d['n_sites'], B, pl, g(e['realised_budget_pooled']), f(e['recall']), f(e['w30']), f(e['w90']),
                                                                              f(e['med_delay'], 0), f(e['med_delay_cap'], 0), g(e['coverage']['mean'])))


def diff_table(mode, period, sset, title, keys=(('recall', 'Recall, pp'), ('w30', 'Within 30 d, pp'), ('w90', 'Within 90 d, pp'), ('med_delay', 'Median delay, d'))):
    print('\n#### ' + title + '\n')
    print('| Dataset | B | Difference | ' + ' | '.join(k for _, k in keys) + ' | Sites better / equal / worse (recall) |')
    print('|---|---|---|' + '---|' * (len(keys) + 1))
    for n, t in NAMES:
        for B in (5, 10, 20):
            d = R[n]['closed_loop']['{}|{}|{}'.format(mode, period, B)][sset]
            for p, pl in PAIRS:
                e = d['diff'][p]
                print('| {} | {} | {} | '.format(t, B, pl) + ' | '.join(f(e[k], 0 if k == 'med_delay' else 1, True) for k, _ in keys) + ' | {} / {} / {} |'.format(e['sites_better'], e['sites_equal'], e['sites_worse']))


def compact(mode, period, sset, title):
    print('\n#### ' + title + '\n')
    print('| Dataset | B | Reviewed % | Alert | Stratified | Random | Stratified - random | Alert - random | Alert - stratified | Delay d: alert / strat. / random |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for n, t in NAMES:
        for B in (5, 10, 20):
            d = R[n]['closed_loop']['{}|{}|{}'.format(mode, period, B)][sset]; P = d['policies']
            print('| {} (n={}) | {} | {} | {} | {} | {} | {} | {} | {} | {} / {} / {} |'.format(
                t, d['n_sites'], B, g(P['random']['realised_budget_pooled']), g(P['alert']['recall']['mean']), g(P['layered']['recall']['mean']), g(P['random']['recall']['mean']),
                f(d['diff']['layered-random']['recall'], 1, True), f(d['diff']['alert-random']['recall'], 1, True), f(d['diff']['alert-layered']['recall'], 1, True),
                g(P['alert']['med_delay']['mean'], 0), g(P['layered']['med_delay']['mean'], 0), g(P['random']['med_delay']['mean'], 0)))


def target_table(mode, period, title):
    print('\n#### ' + title + '\n')
    print('| Dataset, species | B | Policy | Sites with a first record | Sites found, mean of 50 runs (min-max) | Found, % of sites [95% CI] | Median delay to review, d | Within 30 d, % | Within 90 d, % |')
    print('|---|---|---|---|---|---|---|---|---|')
    for n, t in NAMES:
        for B in (5, 10, 20):
            T = R[n]['closed_loop']['{}|{}|{}'.format(mode, period, B)]['target']
            for sp, e in T.items():
                for p, pl in POL:
                    q = e['policies'][p]
                    print('| {}, {} | {} | {} | {} | {} ({}-{}) | {} | {} | {} | {} |'.format(t, sp, B, pl, e['n_sites'], g(q['found_sites_mean']), q['found_sites_min'], q['found_sites_max'],
                                                                                 f(q['found_share']), g(q['median_delay_days'], 0), g(q['within30']), g(q['within90'])))
    print('\nDifferences in the share of sites found (pp, sites resampled):\n')
    print('| Dataset, species | B | Stratified - random | Alert - random | Alert - stratified |')
    print('|---|---|---|---|---|')
    for n, t in NAMES:
        for B in (5, 10, 20):
            T = R[n]['closed_loop']['{}|{}|{}'.format(mode, period, B)]['target']
            for sp, e in T.items():
                print('| {}, {} | {} | {} | {} | {} |'.format(t, sp, B, f(e['diff']['layered-random'], 1, True), f(e['diff']['alert-random'], 1, True), f(e['diff']['alert-layered'], 1, True)))


print('## Tables (generated by seq_report.py from seq_results_<name>.json)')
print('\n### T1. Base design: 30-day cycle, k = round(B n) with at least 1 per site-period, sites with >= 20 evaluated sequences and >= 1 new class')
main_table('min1', 30, 'ge20', 'T1a. Policies')
diff_table('min1', 30, 'ge20', 'T1b. Differences (site means; 95% CI from 2,000 site resamples)')
target_table('min1', 30, 'T1c. Target species (all sites where the species is first recorded after the set-up period)')

print('\n### T2. Open loop (the setting of the paper) in the same per-site metric, and the values of corrected.json')
print('\n| Dataset | B | Sites | Stratified (corrected.json) | Random (corrected.json) | Strat. - random (corrected.json) | Alert, global rank: per-site class recall | Alert, ranked within site with the same k | Alert(global) - random | Alert(global) - strat. | Alert(site) - random | Alert(site) - strat. | Alert: recall of unregistered sequences (corrected.json) | Reviewed at these sites: alert(global) / strat. |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for n, t in NAMES:
    for B in (5, 10, 20):
        o = R[n]['open_loop'][str(B)]; c = o['corrected_json']; smr = c['strat_minus_random']
        print('| {} | {} | {} | {:.1f} | {:.1f} | {:+.1f} [{:+.1f}, {:+.1f}] | {} | {} | {} | {} | {} | {} | {:.1f} [{:.1f}, {:.1f}] | {} / {} |'.format(
            t, B, o['n_sites'], c['stratified'], c['random'], smr['mean'], smr['ci'][0], smr['ci'][1], f(o['alert_global_rank']), f(o['alert_site_rank']),
            f(o['diff']['alert_global-random'], 1, True), f(o['diff']['alert_global-layered'], 1, True), f(o['diff']['alert_site-random'], 1, True), f(o['diff']['alert_site-layered'], 1, True),
            c['alert_sequence_recall'], c['alert_sequence_recall_ci'][0], c['alert_sequence_recall_ci'][1], o['alerts_reviewed_at_these_sites'], o['stratified_reviewed_at_these_sites']))
print('\nOpen-loop target species (alert, global rank; corrected.json):\n')
print('| Dataset, species | B | First records | Sites | Alerted |')
print('|---|---|---|---|---|')
for n, t in NAMES:
    for B in (5, 10, 20):
        for sp, e in R[n]['open_loop'][str(B)]['target'].items():
            print('| {}, {} | {} | {} | {} | {} ({:.1f}%) |'.format(t, sp, B, e['n_first'], e['n_sites'], e['hits'], 100 * e['hits'] / e['n_first']))

print('\n### T3. Sensitivity: cycle length (same rule for k, same sites). Recall of new classes, % (site mean)')
compact('min1', 14, 'ge20', 'T3a. 14-day cycle')
compact('min1', 30, 'ge20', 'T3b. 30-day cycle (base, repeated for comparison)')
compact('min1', 60, 'ge20', 'T3c. 60-day cycle')
target_table('min1', 14, 'T3d. Target species, 14-day cycle')
target_table('min1', 60, 'T3e. Target species, 60-day cycle')

print('\n### T4. Sensitivity: no minimum of one review per site-period (credit B n accumulated per site, k = floor of the credit)')
compact('carry', 30, 'ge20', 'T4a. 30-day cycle')
compact('carry', 14, 'ge20', 'T4b. 14-day cycle')
compact('carry', 60, 'ge20', 'T4c. 60-day cycle')
main_table('carry', 30, 'ge20', 'T4d. 30-day cycle, all measures')
diff_table('carry', 30, 'ge20', 'T4e. 30-day cycle, differences')
target_table('carry', 30, 'T4f. Target species, 30-day cycle')
target_table('carry', 14, 'T4g. Target species, 14-day cycle')
target_table('carry', 60, 'T4h. Target species, 60-day cycle')

print('\n### T5. Sensitivity: all sites with >= 1 new class (no minimum of 20 evaluated sequences)')
compact('min1', 30, 'all', 'T5a. 30-day cycle, at least 1 per site-period')
compact('carry', 30, 'all', 'T5b. 30-day cycle, accumulated credit')
compact('min1', 14, 'all', 'T5c. 14-day cycle, at least 1 per site-period')
compact('min1', 60, 'all', 'T5d. 60-day cycle, at least 1 per site-period')
compact('carry', 14, 'all', 'T5e. 14-day cycle, accumulated credit')
compact('carry', 60, 'all', 'T5f. 60-day cycle, accumulated credit')

print('\n### T6. Data, checks and register coverage')
print('\n| Dataset | Evaluated sequences | Sites | Sites >= 20 seq. | ... with new classes | New site-class pairs (all / >= 20) | Sites with empty set-up register | Annotated sequences after set-up that are not evaluated | Median evaluated sequences per site-period 14 / 30 / 60 d | Median site span after set-up, d |')
print('|---|---|---|---|---|---|---|---|---|---|')
for n, t in NAMES:
    s = R[n]['sites']; m = s['seq_per_site_period']
    print('| {} | {} | {} | {} | {} | {} / {} | {} | {} | {:.0f} / {:.0f} / {:.0f} | {:.0f} |'.format(t, R[n]['n_eval'], s['n'], s['n_ge20'], s['n_ge20_with_new'], s['new_classes_total'], s['new_classes_ge20'],
                                                                                 s['empty_setup_register'], s['side_events'], m['14'], m['30'], m['60'], s['span_days_median']))
print('\n| Dataset | Check 1: mass / chosen class / known-unregistered mismatches vs rows_<name>.pkl | Check 2 (B=100%, non-evaluated annotations included): mismatches vs paper register at period start, 14 / 30 / 60 d |')
print('|---|---|---|')
for n, t in NAMES:
    c = R[n]['checks']; a = c['per_sequence_register_vs_rows']; k = 'mismatch_full_review_with_side_events_vs_paper_register_at_period_start'
    print('| {} | {} / {} / {} of {} (max abs mass diff {:.1e}) | {} / {} / {} |'.format(t, a['mass_mismatch'], a['reg_pick_mismatch'], a['newcomer_mismatch'], a['n'], a['max_abs_mass_diff'],
                                                                                     c['full_review']['14'][k], c['full_review']['30'][k], c['full_review']['60'][k]))
print('\nRegister coverage = share of evaluated sequences whose true class is in the register that applies to them (site mean, sites with >= 20 sequences), %:\n')
print('| Dataset | Paper (all annotations, updated after every sequence) | Full review, all annotations, updated at period ends 14 / 30 / 60 d | Full review of evaluated sequences only, 14 / 30 / 60 d | Closed loop 30 d, B = 5 / 10 / 20%: alert | stratified | random |')
print('|---|---|---|---|---|---|---|')
for n, t in NAMES:
    c = R[n]['checks']['full_review']; k = 'coverage_site_mean_ge20'
    cl = lambda p: ' / '.join(g(R[n]['closed_loop']['min1|30|{}'.format(B)]['ge20_cov'][p]) if False else g(R[n]['closed_loop']['min1|30|{}'.format(B)]['ge20']['policies'][p]['coverage']['mean']) for B in (5, 10, 20))
    print('| {} | {:.1f} | {:.1f} / {:.1f} / {:.1f} | {:.1f} / {:.1f} / {:.1f} | {} | {} | {} |'.format(t, c['30'][k]['paper'], c['14'][k]['full_side'], c['30'][k]['full_side'], c['60'][k]['full_side'],
                                                                                 c['14'][k]['full_strict'], c['30'][k]['full_strict'], c['60'][k]['full_strict'], cl('alert'), cl('layered'), cl('random')))
print('\nNote: the closed-loop coverage columns are means over sites with >= 20 sequences AND >= 1 new class; the first three columns are over all sites with >= 20 sequences.')
print('\nAlert ties at the budget boundary (share of site-period draws in which the last reviewed and the first unreviewed sequence had the same score), base design:\n')
print('| Dataset | B=5% | B=10% | B=20% |')
print('|---|---|---|---|')
for n, t in NAMES:
    v = []
    for B in (5, 10, 20):
        a = R[n]['closed_loop']['min1|30|{}'.format(B)]['alert_ties']
        v.append('{:.2f}% ({} of {})'.format(100 * a.get('alert_boundary_ties', 0) / max(a.get('alert_draws', 0), 1), a.get('alert_boundary_ties', 0), a.get('alert_draws', 0)))
    print('| {} | {} |'.format(t, ' | '.join(v)))
