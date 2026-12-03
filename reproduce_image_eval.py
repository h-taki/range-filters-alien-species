"""Reproduces the image evaluation from the sequence-level derived tables, without images or the classifier.

  python reproduce_image_eval.py

Steps
 1. runs image_eval/fix_analyze.py on image_eval/tables/ (CSV + JSON) and writes image_eval/rerun/corrected.json
    and image_eval/rerun/fig2_data_corrected.json (takes about one minute);
 2. compares every value of the two files with the stored outputs in image_eval/outputs/ (exact comparison of the
    parsed JSON; the order of keys inside an object is ignored);
 3. prints the values of the manuscript (Table 1, Table 2, Online Resource 1 Tables S1 and S2 and selected values of the
    text) next to the recomputed values, rounded once from the unrounded values.
The log is printed and also written to logs/reproduce_image_eval_log.txt. Exit status 0 only if everything matches.
Requires Python 3.8+ and numpy.
"""
import os, sys, json, subprocess, platform

HERE = os.path.dirname(os.path.abspath(__file__))
IE = os.path.join(HERE, 'image_eval')
RERUN = os.path.join(IE, 'rerun')
LOG = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); LOG.append(s)


def load(p):
    with open(p, encoding='utf-8') as fh:
        return json.load(fh)


def first_diff(a, b, path=''):
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return path + ' keys differ'
        for k in a:
            d = first_diff(a[k], b[k], path + '/' + str(k))
            if d:
                return d
        return None
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return path + ' length differs'
        for i, (x, y) in enumerate(zip(a, b)):
            d = first_diff(x, y, path + '/' + str(i))
            if d:
                return d
        return None
    return None if a == b else '{}: {!r} != {!r}'.format(path, a, b)


def main():
    import numpy
    say('python', platform.python_version(), '| numpy', numpy.__version__, '|', platform.system())
    os.makedirs(RERUN, exist_ok=True)
    for f in ('corrected.json', 'fig2_data_corrected.json'):
        p = os.path.join(RERUN, f)
        if os.path.exists(p):
            os.remove(p)
    say('== step 1: running image_eval/fix_analyze.py')
    r = subprocess.run([sys.executable, os.path.join(IE, 'fix_analyze.py'), RERUN], capture_output=True, text=True)
    say(r.stdout.strip())
    if r.returncode != 0:
        say(r.stderr); say('FAILED: fix_analyze.py'); return 1
    bad = 0
    say('== step 2: rerun against the stored outputs')
    for f in ('corrected.json', 'fig2_data_corrected.json'):
        d = first_diff(load(os.path.join(RERUN, f)), load(os.path.join(IE, 'outputs', f)))
        say('  {:28s} {}'.format(f, 'identical (all values)' if d is None else 'DIFFERENT at ' + d))
        bad += d is not None
    C = load(os.path.join(RERUN, 'corrected.json'))
    say('== step 3: manuscript values against the recomputed values')
    say('  {:74s} | {:22s} | {:22s} | {}'.format('quantity', 'manuscript', 'recomputed', 'match'))
    n_chk = [0, 0]

    def chk(what, ms, got):
        ok = ms == got
        n_chk[0] += 1; n_chk[1] += ok
        say('  {:74s} | {:22s} | {:22s} | {}'.format(what, ms, got, 'yes' if ok else 'NO'))

    f1 = lambda x: '{:.1f}'.format(x)
    s1 = lambda x: '{:+.1f}'.format(x)
    ci1 = lambda d, key='mean', sign=True: '{} [{:.1f}, {:.1f}]'.format((s1 if sign else f1)(d[key]), d['ci'][0], d['ci'][1])
    ci0 = lambda d: '{:+.0f} [{:.0f}, {:.0f}]'.format(d['mean'], d['ci'][0], d['ci'][1])
    th = lambda n: '{:,}'.format(n)
    NM = (('nkhotakota', 'Nkhotakota'), ('wellington', 'Wellington'), ('mica', 'MICA'), ('lux', 'Luxembourg'))
    # ---- Table 1
    T1 = {'nkhotakota': '68 / 3,991 / 293', 'wellington': '204 / 12,907 / 287', 'mica': '54 / 29,302 / 229', 'lux': '290 / 24,111 / 2,179'}
    for k, t in NM:
        c = C[k]['counts']
        chk('Table 1, {}: sites / known / unregistered'.format(t), T1[k], '{} / {} / {}'.format(c['sites'], th(c['known']), th(c['unreg'])))
    chk('Table 1 note 3, MICA: unregistered sequences with a SpeciesNet species label', '202', str(C['mica']['counts']['unreg_species_rank']))
    # ---- Table 2 (four datasets)
    EXP = {
        'mica': dict(gain='+78.4 [73.3, 83.0]', rec='49.3 [41.6, 57.1]', first=('Ondatra zibethicus', '7 of 11'), k='2,953', cs='20 -> 70', sc='+50 [44, 56]',
                     sr='+12.4 [9.5, 15.5]', rv='5,899 (51)'),
        'lux': dict(gain='+44.4 [42.3, 46.6]', rec='77.8 [76.1, 79.5]', first=('Procyon lotor', '102 of 105'), k='2,629', cs='41 -> 68', sc='+26 [24, 29]',
                    sr='+20.2 [18.4, 22.0]', rv='5,203 (272)'),
        'nkhotakota': dict(gain='+50.3 [46.6, 53.8]', rec='45.1 [38.4, 52.3]', first=None, k='428', cs='49 -> 63', sc='+14 [9, 18]', sr='+13.0 [9.8, 16.2]', rv='816 (47)'),
        'wellington': dict(gain='+16.6 [12.2, 22.8]', rec='69.0 [63.7, 73.8]', first=None, k='1,319', cs='46 -> 94', sc='+48 [41, 54]', sr='+34.2 [29.8, 38.3]', rv='2,534 (138)')}
    for k, t in (NM[2], NM[3], NM[0], NM[1]):
        e = EXP[k]; o = C[k]; tab = 'Table 2'
        chk('{}, {}: known correct, site register - geofence'.format(tab, t), e['gain'], ci1(o['reg_minus_geo']))
        chk('{}, {}: alert at 10%, recall of unregistered sequences'.format(tab, t), e['rec'], ci1(o['alerts']['recall_ci']['main']['10'], 'recall', False))
        if e['first']:
            d = o['alerts_posthoc']['10']['first_' + e['first'][0]]
            chk('{}, {}: first records of the focal species recovered'.format(tab, t), e['first'][1], '{} of {}'.format(d['hits'], d['n']))
        chk('{}, {}: alert at 10%, sequences reviewed'.format(tab, t), e['k'], th(o['alerts']['curve']['10']['n_alerts']))
        rv = o['review']['main']['20']; sv = o['strat_vs_classifier_eval']['20']
        chk('{}, {}: stratified review at 20%, classifier alone -> stratified'.format(tab, t), e['cs'], '{:.0f} -> {:.0f}'.format(rv['classifier'], rv['stratified']))
        chk('{}, {}: stratified - classifier alone'.format(tab, t), e['sc'], ci0(sv['diff']))
        chk('{}, {}: stratified - random review at 20%'.format('Table S2', t), e['sr'], ci1(rv['strat_minus_random']))
        chk('{}, {}: sequences reviewed (sites)'.format(tab, t), e['rv'], '{} ({})'.format(th(rv['checks_total']), rv['n_sites']))
    # ---- thresholds
    for k, t in NM:
        h = C[k]['thresholds']
        chk('Stored flags on the revised analysis (not the verdict of the paper for MICA, see README), {}: register gain >= 10 / alert recall >= 40%'.format(t), 'True / True', '{} / {}'.format(h['register_gain_ge10'], h['alert_recall_ge40']))
    # ---- Table S1 (alert by budget)
    S2 = {'nkhotakota': '17.4 / 78.2, 29.0 / 79.6, 45.1 / 81.9, 66.9 / 86.5, 79.2 / 90.3', 'wellington': '30.3 / 91.6, 44.9 / 93.0, 69.0 / 95.5, 95.5 / 98.8, 99.3 / 99.4',
          'mica': '21.8 / 82.3, 37.1 / 84.0, 49.3 / 85.7, 59.4 / 88.6, 70.3 / 90.8', 'lux': '23.7 / 89.0, 55.4 / 89.2, 77.8 / 91.0, 87.7 / 94.2, 91.3 / 96.1'}
    B = ('2', '5', '10', '20', '30')
    for k, t in NM:
        cv = C[k]['alerts']['curve']
        chk('Table S1, {}: recall / known correct at 2, 5, 10, 20, 30%'.format(t), S2[k], ', '.join('{:.1f} / {:.1f}'.format(cv[b]['recall'], cv[b]['known_correct']) for b in B))
    ph = C['lux']['alerts_posthoc']
    chk('Table S1, Luxembourg: first raccoon records (105 sites)', '55.2, 96.2, 97.1, 98.1, 99.0', ', '.join(f1(ph[b]['first_Procyon lotor']['recall']) for b in B))
    ph = C['mica']['alerts_posthoc']
    chk('Table S1, MICA: first muskrat records (of 11)', '3, 4, 7, 7, 7', ', '.join(str(ph[b]['first_Ondatra zibethicus']['hits']) for b in B))
    # ---- stratified minus random by budget (Online Resource 1, section S2, text)
    S3 = {'nkhotakota': '+1.1 [0.5, 1.8]; +3.7 [2.3, 5.2]; +8.4 [6.0, 11.0]; +13.0 [9.8, 16.2]; +13.7 [10.8, 16.6]',
          'wellington': '+15.4 [12.2, 18.7]; +29.1 [24.4, 33.8]; +38.6 [34.1, 43.1]; +34.2 [29.8, 38.3]; +27.5 [23.7, 31.3]',
          'mica': '+11.6 [8.3, 15.0]; +13.8 [10.4, 17.3]; +13.6 [10.4, 17.0]; +12.4 [9.5, 15.5]; +12.5 [9.0, 16.5]',
          'lux': '+3.8 [3.2, 4.5]; +9.2 [8.0, 10.5]; +15.8 [14.1, 17.5]; +20.2 [18.4, 22.0]; +18.2 [16.6, 19.9]'}
    for k, t in NM:
        rv = C[k]['review']['main']
        chk('Online Resource 1 S2 (20% in Table S2; other budgets stored, not printed), {}: stratified - random at 2, 5, 10, 20, 30%'.format(t), S3[k], '; '.join(ci1(rv[b]['strat_minus_random']) for b in B))
    # ---- text of Online Resource 1 and of the Results
    chk('Stored value, not reported in the paper: known correct with the complete site list (four datasets)', '74.2, 90.6, 72.8, 86.9', ', '.join(f1(C[k]['known_correct']['site_list']) for k, _ in NM))
    chk('ESM, classifier-free rule / site register, known correct', '14.7 / 77.5, 30.6 / 91.0, 63.1 / 81.1, 36.0 / 89.0',
        ', '.join('{:.1f} / {:.1f}'.format(C[k]['known_correct']['majority'], C[k]['known_correct']['register']) for k, _ in NM))
    chk('ESM, site register - classifier-free rule', '+62.8 [56.4, 68.1]; +60.4 [54.0, 66.8]; +18.0 [10.4, 26.2]; +53.1 [50.5, 55.5]',
        '; '.join(ci1(C[k]['reg_minus_majority']) for k, _ in NM))
    chk('ESM, sequences with tied alert scores (LUX, MICA, NK, WEL), %', '2.8, 3.9, 0.4, 18.4', ', '.join(f1(C[k]['ties']['share_tied']) for k in ('lux', 'mica', 'nkhotakota', 'wellington')))
    chk('Stored value, not reported in the paper: MICA species-rank unregistered, alert recall at 10%', '55.0 [46.5, 63.2]', ci1(C['mica']['alerts']['recall_ci']['species_rank']['10'], 'recall', False))
    fo = C['lux']['focus']['Procyon lotor']
    chk('Stored value, not reported in the paper (all sites, including Germany and France): raccoon sequences / named without the geofence (%)', '2,719 / 98.3', '{} / {:.1f}'.format(th(fo['ALL']['n']), 100.0 * fo['ALL']['none_species'] / fo['ALL']['n']))
    chk('Results 3.2, raccoon at sites in Luxembourg: sequences / named with the geofence', '2,706 / 0', '{} / {}'.format(th(fo['LUX']['n']), fo['LUX']['geo_species']))
    say('== summary: {} of {} manuscript values reproduced; stored outputs {}'.format(n_chk[1], n_chk[0], 'identical' if not bad else 'DIFFERENT'))
    return 0 if (not bad and n_chk[0] == n_chk[1]) else 1


if __name__ == '__main__':
    rc = main()
    os.makedirs(os.path.join(HERE, 'logs'), exist_ok=True)
    with open(os.path.join(HERE, 'logs', 'reproduce_image_eval_log.txt'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\n'.join(LOG) + '\n')
    sys.exit(rc)
