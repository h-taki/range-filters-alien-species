"""Reproduces the global audit (GRIIS alien species against the SpeciesNet geofence). No images, no network.

  python reproduce_audit.py              steps 1-3
  python reproduce_audit.py --table-only steps 2-3 only (needs nothing but audit/alien_pairs_country_species.csv,
                                         audit/audit_by_country.csv and audit/outputs/)

Steps
 1. rebuilds the audit from audit/inputs/ (GRIIS Country Compendium, GBIF match cache, SpeciesNet labels, seven
    geofence versions) into audit/rerun/ with the scripts in audit/scripts/, and compares the result with the stored
    files (audit/outputs/, audit/alien_pairs_country_species.csv, audit/audit_by_country.csv);
 2. recomputes the values of the manuscript from the country x species table alone;
 3. recomputes the higher-taxon values from audit/outputs/geofence_higher_audit.json.
The log is printed and also written to logs/reproduce_audit_log.txt. Exit status 0 only if everything matches.
Requires Python 3.8+ (standard library only).
"""
import os, sys, csv, json, subprocess, collections, platform, filecmp

HERE = os.path.dirname(os.path.abspath(__file__))
AU = os.path.join(HERE, 'audit')
RERUN = os.path.join(AU, 'rerun')
LOG = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); LOG.append(s)


def jload(p):
    with open(p, encoding='utf-8') as fh:
        return json.load(fh)


def rebuild():
    bad = 0
    os.makedirs(RERUN, exist_ok=True)
    made = ('griis_geofence_audit_v2.json', 'gbif_match_table.csv', 'geofence_higher_audit.json', 'alien_pairs_country_species.csv', 'audit_by_country.csv', 'gf7_versions_out.json')
    for f in made:
        if os.path.exists(os.path.join(RERUN, f)):
            os.remove(os.path.join(RERUN, f))
    for sc in ('bpc_griis_geofence_v2.py', 'bpc_geofence_higher.py', 'build_pair_table.py', 'gf7_versions.py'):
        r = subprocess.run([sys.executable, os.path.join(AU, 'scripts', sc), RERUN], capture_output=True, text=True, encoding='utf-8')
        say('  ran {:28s} exit {}'.format(sc, r.returncode))
        if r.returncode != 0:
            say(r.stderr); return 1
    for f, ref in (('griis_geofence_audit_v2.json', 'outputs'), ('geofence_higher_audit.json', 'outputs'), ('gf7_versions_out.json', 'outputs')):
        same = jload(os.path.join(RERUN, f)) == jload(os.path.join(AU, ref, f))
        say('  {:34s} {}'.format(f, 'identical (all values)' if same else 'DIFFERENT')); bad += not same
    for f, ref in (('gbif_match_table.csv', 'outputs'), ('alien_pairs_country_species.csv', ''), ('audit_by_country.csv', '')):
        a = list(csv.reader(open(os.path.join(RERUN, f), encoding='utf-8', newline=''))); b = list(csv.reader(open(os.path.join(AU, ref, f), encoding='utf-8', newline='')))
        say('  {:34s} {}'.format(f, 'identical ({} rows)'.format(len(a) - 1) if a == b else 'DIFFERENT')); bad += a != b
    return bad


def main():
    say('python', platform.python_version(), '|', platform.system())
    bad = 0
    if '--table-only' not in sys.argv:
        say('== step 1: rebuilding the audit from audit/inputs/')
        bad += rebuild()
    say('== step 2: manuscript values from audit/alien_pairs_country_species.csv')
    P = list(csv.DictReader(open(os.path.join(AU, 'alien_pairs_country_species.csv'), encoding='utf-8', newline='')))
    say('  {:76s} | {:34s} | {:34s} | {}'.format('quantity', 'manuscript', 'recomputed', 'match'))
    n_chk = [0, 0]

    def chk(what, ms, got):
        ok = ms == got
        n_chk[0] += 1; n_chk[1] += ok
        say('  {:76s} | {:34s} | {:34s} | {}'.format(what, ms, got, 'yes' if ok else 'NO'))

    th = lambda n: '{:,}'.format(n)
    sup = lambda rows: sum(r['geofence'] == 'suppressed' for r in rows)
    pct = lambda rows, d=1: '{:.{d}f}'.format(100.0 * sup(rows) / len(rows), d=d)
    chk('Methods 2.2: pairs / species / countries', '2,128 / 314 / 174',
        '{} / {} / {}'.format(th(len(P)), len({r['speciesnet_binomial'] for r in P}), len({r['iso3'] for r in P})))
    chk('Results 3.1: suppressed / allowed pairs', '1,244 / 884', '{} / {}'.format(th(sup(P)), th(len(P) - sup(P))))
    chk('Results 3.1: share suppressed, all pairs (%)', '58.5', pct(P))
    chk('Results 3.1: share suppressed, mammal / bird pairs (%)', '56 / 62', '{} / {}'.format(pct([r for r in P if r['class'] == 'Mammalia'], 0), pct([r for r in P if r['class'] == 'Aves'], 0)))
    chk('Results 3.1: share suppressed, pairs flagged invasive (%)', '55.5', pct([r for r in P if r['griis_is_invasive'] == '1']))
    chk('Results 3.1: share suppressed, without domestic and pet-origin species (%)', '65.9', pct([r for r in P if r['domestic_or_pet_origin'] == '0']))
    bysp = collections.defaultdict(list); bycc = collections.defaultdict(list)
    for r in P:
        bysp[r['speciesnet_binomial']].append(r); bycc[r['iso3']].append(r)
    chk('Results 3.1: species suppressed in every country where alien', '167', str(sum(sup(v) == len(v) for v in bysp.values())))
    chk('Results 3.1: Belgium, suppressed of pairs', '88 of 105', '{} of {}'.format(sup(bycc['BEL']), len(bycc['BEL'])))
    chk('Results 3.1: Japan, suppressed of pairs', '29 of 39', '{} of {}'.format(sup(bycc['JPN']), len(bycc['JPN'])))
    ge5 = [v for v in bycc.values() if len(v) >= 5]
    chk('Results 3.1: countries with >= 5 pairs / of these, suppressed > allowed', '113 / 73', '{} / {}'.format(len(ge5), sum(2 * sup(v) > len(v) for v in ge5)))
    for nm, b, ms in (('muskrat', 'ondatra zibethicus', '44 of 44'), ('American mink', 'neovison vison', '35 of 35'), ('coypu', 'myocastor coypus', '50 of 52'),
                      ('raccoon', 'procyon lotor', '22 of 27'), ('raccoon dog', 'nyctereutes procyonoides', '23 of 30')):
        chk('Results 3.1: {}, suppressed of alien countries'.format(nm), ms, '{} of {}'.format(sup(bysp[b]), len(bysp[b])))
    chk('Results 3.1: raccoon allowed in', 'BLZ DEU ESP ITA POL', ' '.join(sorted(r['iso3'] for r in bysp['procyon lotor'] if r['geofence'] == 'allowed')))
    chk('Results 3.1: suppressed pairs whose family label is also not allowed', '161 of 1,244', '{} of {}'.format(sum(r['family_also_suppressed'] == '1' for r in P), th(sup(P))))
    vers = [k for k in P[0] if k.startswith('suppressed_')]
    chk('ESM, geofence versions: share suppressed (%), ' + ', '.join(v[len('suppressed_'):] for v in vers), '60.4, 60.4, 60.4, 57.3, 58.5, 58.5, 58.6',
        ', '.join('{:.1f}'.format(100.0 * sum(r[v] == '1' for r in P) / len(P)) for v in vers))
    C = list(csv.DictReader(open(os.path.join(AU, 'audit_by_country.csv'), encoding='utf-8', newline='')))
    mine = [dict(iso3=cc, alien_pairs=str(len(v)), allowed=str(len(v) - sup(v)), suppressed=str(sup(v)), share_suppressed=str(round(sup(v) / len(v), 4))) for cc, v in sorted(bycc.items())]
    chk('Online Resource 2: values by country (174 rows x 4 values) equal to audit_by_country.csv', 'all rows equal', 'all rows equal' if mine == C else 'rows differ')
    chk('Online Resource 2: totals pairs / allowed / suppressed', '2,128 / 884 / 1,244',
        '{} / {} / {}'.format(th(sum(int(r['alien_pairs']) for r in C)), th(sum(int(r['allowed']) for r in C)), th(sum(int(r['suppressed']) for r in C))))
    A = jload(os.path.join(AU, 'outputs', 'griis_geofence_audit_v2.json'))
    same = (A['by_country'] == {cc: dict(allowed=len(v) - sup(v), blocked=sup(v)) for cc, v in bycc.items()}
            and A['by_species'] == {b: dict(allowed_in=len(v) - sup(v), blocked_in=sup(v)) for b, v in bysp.items()})
    chk('stored audit JSON: by_country and by_species equal to the table', 'equal', 'equal' if same else 'different')
    say('== step 3: higher-taxon labels from audit/outputs/geofence_higher_audit.json')
    H = jload(os.path.join(AU, 'outputs', 'geofence_higher_audit.json'))
    lab = {}
    for r in H['by_label_1']:
        lab.setdefault(r['label'], r)
    tot = sum(r['n_allowed'] for r in lab.values()); wo = sum(r['n_allowed_without_any_species'] for r in lab.values())
    chk('ESM, higher taxa: distinct labels / allowed in all 249 countries', '356 / 148', '{} / {}'.format(len(lab), sum(r['n_allowed'] == H['n_countries'] for r in lab.values())))
    chk('ESM, higher taxa: country allowances / without any species allowed (%)', '44,455 / 23,242 (52%)', '{} / {} ({:.0f}%)'.format(th(tot), th(wo), 100.0 * wo / tot))
    chk('ESM, higher taxa: label lines incl. the duplicate / allowed everywhere / allowances', '357 / 149 / 44,704',
        '{} / {} / {}'.format(len(H['by_label_1']), H['n_higher_allowed_in_all_countries'], th(H['pairs_higher_allowed'])))
    say('== summary: {} of {} manuscript values reproduced; rebuild {}'.format(n_chk[1], n_chk[0], 'skipped' if '--table-only' in sys.argv else ('identical' if not bad else 'DIFFERENT')))
    return 0 if (not bad and n_chk[0] == n_chk[1]) else 1


if __name__ == '__main__':
    rc = main()
    os.makedirs(os.path.join(HERE, 'logs'), exist_ok=True)
    with open(os.path.join(HERE, 'logs', 'reproduce_audit_log.txt'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\n'.join(LOG) + '\n')
    sys.exit(rc)
