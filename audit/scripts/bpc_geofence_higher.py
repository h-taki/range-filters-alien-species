"""Internal consistency of the SpeciesNet geofence (v4.0.3a, release 20260609) for higher taxa. No images.
  python bpc_geofence_higher.py [output_dir]      (default output_dir: ../rerun; run bpc_griis_geofence_v2.py first)
(1) A genus / family / order label allowed in a country although none of its species labels is allowed there
    ("higher taxon not stopped where none of its species is allowed"; e.g. Cervidae in MWI, Didelphimorphia in NZL).
(2) A genus / family label NOT allowed in a country where one of its species is recorded as alien in GRIIS
    (the alien's higher-level fallback is also removed; e.g. Leporidae and Mus in NZL).
Country-level rule as speciesnet.geofence_utils (allow map without the country -> removed; whole-country block -> removed).
Mammals and birds. Output (refuses to overwrite): geofence_higher_audit.json
Note: the label file contains the label "artiodactyla order" twice (two identifiers). This script counts label lines, so
the stored counts are 357 lines / 149 allowed everywhere / 44,704 allowances; the manuscript reports the values for the
356 distinct labels (148 / 44,455). reproduce_audit.py recomputes both from by_label_1.
"""
import os, sys, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, '..', 'inputs')
OUTD = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, '..', 'rerun')
os.makedirs(OUTD, exist_ok=True)
SN = os.path.join(INP, 'speciesnet')
OUT = os.path.join(OUTD, 'geofence_higher_audit.json')


def allowed(e, cc):
    if not e:
        return True
    al = e.get('allow')
    if al and cc not in al:
        return False
    bl = e.get('block')
    if bl and cc in bl and not bl[cc]:
        return False
    return True


def main():
    if os.path.exists(OUT):
        sys.exit('refusing: output exists')
    # commit 21488b54ee is byte-identical to the geofence_release.20260609.json shipped with the model (md5 6186687b085707c5f75aa8cbb653a4d9)
    g = json.load(open(os.path.join(INP, 'geofence', 'geofence_release_21488b54ee.json'), encoding='utf-8'))
    countries = sorted({c for e in g.values() for r in ('allow', 'block') for c in (e.get(r) or {})})
    L = [l.strip().split(';') for l in open(os.path.join(SN, 'always_crop_99710272_22x8_v12_epoch_00148.labels.20260609.txt'), encoding='utf-8')]
    L = [t for t in L if len(t) == 7 and t[1] in ('mammalia', 'aves')]
    species = [t for t in L if t[5]]
    higher = [t for t in L if not t[5] and (t[2] or t[3] or t[4])]

    def key(t):
        return ';'.join(t[1:6])

    def under(h, s):  # species s is inside higher label h
        lv = 4 if h[4] else 3 if h[3] else 2
        return all(h[i] == s[i] for i in range(1, lv + 1))
    res = {'n_countries': len(countries), 'n_species_labels': len(species), 'n_higher_labels': len(higher)}
    # (1)
    sp_allowed = {key(s): {cc for cc in countries if allowed(g.get(key(s)), cc)} for s in species}
    rows1, glob = [], []
    for h in higher:
        kids = [s for s in species if under(h, s)]
        if not kids:
            continue
        ha = {cc for cc in countries if allowed(g.get(key(h)), cc)}
        ka = set().union(*[sp_allowed[key(s)] for s in kids])
        extra = sorted(ha - ka)
        if len(ha) == len(countries):
            glob.append(h[6])
        rows1.append(dict(label=h[6], level='genus' if h[4] else 'family' if h[3] else 'order', n_allowed=len(ha),
                          n_allowed_without_any_species=len(extra), examples=extra[:12]))
    res['higher_allowed_in_all_countries'] = sorted(glob)
    res['n_higher_allowed_in_all_countries'] = len(glob)
    res['pairs_higher_allowed_without_any_species'] = sum(r['n_allowed_without_any_species'] for r in rows1)
    res['pairs_higher_allowed'] = sum(r['n_allowed'] for r in rows1)
    res['by_label_1'] = sorted(rows1, key=lambda r: -r['n_allowed_without_any_species'])
    # (2) GRIIS alien pairs (from the v2 audit inputs)
    import csv
    tab = {r['griis_name']: r['speciesnet_binomial'] for r in csv.DictReader(open(os.path.join(OUTD, 'gbif_match_table.csv'), encoding='utf-8'))}
    alien = collections.defaultdict(set)
    for r in csv.DictReader(open(os.path.join(INP, 'griis', 'griis_country_compendium_v1_0.csv'), encoding='utf-8')):
        if r['class'] in ('Mammalia', 'Aves') and r['taxonRank'] == 'SPECIES' and r['occurrenceStatus'] == 'PRESENT' and r['establishmentMeans'] == 'ALIEN':
            b = tab.get(' '.join(r['species'].split()[:2]))
            if b:
                alien[b].add(r['countryCode_alpha3'])
    sp_by_bin = {(s[4] + ' ' + s[5]): s for s in species}
    rows2 = collections.Counter(); ex2 = collections.defaultdict(list); n2 = 0; n2b = 0
    for b, ccs in alien.items():
        s = sp_by_bin.get(b)
        if s is None:
            continue
        for cc in ccs:
            if allowed(g.get(key(s)), cc):
                continue
            n2 += 1
            for lvl, h in (('genus', [s[0], s[1], s[2], s[3], s[4], '', '']), ('family', [s[0], s[1], s[2], s[3], '', '', ''])):
                if key(h) in g and not allowed(g.get(key(h)), cc):
                    rows2[lvl] += 1; ex2[lvl].append('{}|{}'.format(cc, b))
            fam_ok = allowed(g.get(key([s[0], s[1], s[2], s[3], '', '', ''])), cc)
            gen_ok = allowed(g.get(key([s[0], s[1], s[2], s[3], s[4], '', ''])), cc) if key([s[0], s[1], s[2], s[3], s[4], '', '']) in g else None
            if not fam_ok and gen_ok is not True:
                n2b += 1
    res['alien_pairs_species_removed'] = n2
    res['alien_pairs_where_genus_also_removed'] = rows2['genus']; res['alien_pairs_where_family_also_removed'] = rows2['family']
    res['alien_pairs_genus_and_family_both_removed_or_genus_absent'] = n2b
    res['examples_family_removed'] = sorted(ex2['family'])[:40]
    with open(OUT, 'x', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1)
    print({k: v for k, v in res.items() if k not in ('by_label_1', 'higher_allowed_in_all_countries', 'examples_family_removed')})
    print('allowed in all countries (first 30):', res['higher_allowed_in_all_countries'][:30])
    print('top higher allowed without any species:', [(r['label'], r['n_allowed'], r['n_allowed_without_any_species']) for r in res['by_label_1'][:12]])
    print('family removed examples:', res['examples_family_removed'][:20])


if __name__ == '__main__':
    main()
