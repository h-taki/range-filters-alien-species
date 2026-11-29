"""Country x species table of the global audit (one row per alien country-species pair matched to a SpeciesNet label).

  python build_pair_table.py [output_dir]      (default output_dir: ../rerun)

Uses the same inputs, the same matching rule and the same geofence rule as bpc_griis_geofence_v2.py (imported from
it) and the family / genus rule of bpc_geofence_higher.py, and writes
  alien_pairs_country_species.csv   one row per pair (2,128 rows)
  audit_by_country.csv              one row per country (174 rows; same content as Online Resource 2)
Columns of alien_pairs_country_species.csv
  iso3, country                     GRIIS countryCode_alpha3 and country
  griis_species                     binomial from the GRIIS field "species"
  griis_record_ids                  GRIIS recordID of the row(s) of the pair ("|"-separated if several rows)
  griis_n_rows                      number of GRIIS rows merged into the pair
  class                             Mammalia / Aves (GRIIS)
  griis_is_invasive                 1 if the GRIIS row is flagged INVASIVE (if several rows: the last one, as in the audit)
  gbif_accepted_key                 accepted taxon key of the GBIF backbone for the GRIIS name
  gbif_species, gbif_status         GBIF species name and status of the match of the GRIIS name
  speciesnet_binomial               genus and species of the matched SpeciesNet label (lower case)
  speciesnet_label                  full SpeciesNet label (identifier;class;order;family;genus;species;common name)
  matched_via_synonym_or_spelling   1 if the GRIIS binomial differs from the SpeciesNet binomial
  domestic_or_pet_origin            1 if excluded from the "non-domestic" subset
  geofence                          allowed / suppressed, geofence release of 9 June 2026 (commit 21488b54ee), country level
  genus_label, family_label         allowed / suppressed / no_rule (label absent from the geofence, i.e. allowed) for the
                                    genus and family of the species in that country, same release
  family_also_suppressed            1 if geofence = suppressed and family_label = suppressed
  suppressed_<date>                 1 if suppressed in the geofence version committed on that date (seven versions)
"""
import os, sys, csv, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import bpc_griis_geofence_v2 as A     # paths (inputs, output_dir), VERS, DOMESTIC, allowed(), by_binomial()
INP, OUTD = A.INP, A.OUTD
VERS7 = [(t.split(' ')[0], h) for t, h in A.VERS] + [('2026-11-15', '9fe909f81b')]
MAIN = '2026-06-06'


def main():
    os.makedirs(OUTD, exist_ok=True)
    out1 = os.path.join(OUTD, 'alien_pairs_country_species.csv'); out2 = os.path.join(OUTD, 'audit_by_country.csv')
    if os.path.exists(out1) or os.path.exists(out2):
        sys.exit('refusing: output exists')
    cache = {}
    for l in open(os.path.join(INP, 'gbif', 'gbif_match_cache.jsonl'), encoding='utf-8'):
        d = json.loads(l)
        if 'error' not in d:
            cache[d['name']] = d
    ok = lambda d: d and d.get('matchType') in ('EXACT', 'FUZZY') and d.get('rank') == 'SPECIES' and d.get('accepted')
    sn = {}       # accepted key -> label fields of the first SpeciesNet species label with that key
    for line in open(os.path.join(A.SN, 'always_crop_99710272_22x8_v12_epoch_00148.labels.20260609.txt'), encoding='utf-8'):
        t = line.strip().split(';')
        if len(t) == 7 and t[1] in ('mammalia', 'aves') and t[4] and t[5]:
            d = cache.get(t[4][:1].upper() + t[4][1:] + ' ' + t[5])
            if ok(d):
                sn.setdefault(d['accepted'], t)
    full = {tag: json.load(open(os.path.join(A.V, 'geofence_release_{}.json'.format(h)), encoding='utf-8')) for tag, h in VERS7}
    geos = {tag: A.by_binomial(g) for tag, g in full.items()}
    gm = full[MAIN]
    dom = {x.lower() for x in A.DOMESTIC}
    pairs = collections.OrderedDict()
    for r in csv.DictReader(open(os.path.join(A.G, 'griis_country_compendium_v1_0.csv'), encoding='utf-8')):
        if r['class'] not in ('Mammalia', 'Aves') or r['taxonRank'] != 'SPECIES' or r['occurrenceStatus'] != 'PRESENT' or r['establishmentMeans'] != 'ALIEN':
            continue
        n = ' '.join(r['species'].split()[:2]); d = cache.get(n)
        if not ok(d) or d['accepted'] not in sn:
            continue
        t = sn[d['accepted']]; b = (t[4] + ' ' + t[5]).lower(); cc = r['countryCode_alpha3']
        e = pairs.setdefault((cc, b), dict(ids=[], names=[]))
        e['ids'].append(r['recordID']); e['names'].append(n)
        e.update(country=r['country'], cls=r['class'], inv=int(r['isInvasive'] == 'INVASIVE'), griis=n, key=d['accepted'], gsp=d.get('species') or '', gst=d.get('status') or '', t=t)

    def status(key, cc):
        if key not in gm:
            return 'no_rule'
        return 'allowed' if A.allowed(gm.get(key), cc) else 'suppressed'
    head = ['iso3', 'country', 'griis_species', 'griis_record_ids', 'griis_n_rows', 'class', 'griis_is_invasive', 'gbif_accepted_key', 'gbif_species', 'gbif_status',
            'speciesnet_binomial', 'speciesnet_label', 'matched_via_synonym_or_spelling', 'domestic_or_pet_origin', 'geofence', 'genus_label', 'family_label',
            'family_also_suppressed'] + ['suppressed_' + tag for tag, _ in VERS7]
    bycc = collections.OrderedDict()
    with open(out1, 'x', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, lineterminator='\n'); w.writerow(head)
        for (cc, b), e in sorted(pairs.items()):
            t = e['t']
            sup = {tag: not A.allowed(geos[tag].get(b), cc) for tag, _ in VERS7}
            gen = status(';'.join([t[1], t[2], t[3], t[4], '']), cc); fam = status(';'.join([t[1], t[2], t[3], '', '']), cc)
            w.writerow([cc, e['country'], e['griis'], '|'.join(e['ids']), len(e['ids']), e['cls'], e['inv'], e['key'], e['gsp'], e['gst'], b, ';'.join(t),
                        int(b != e['griis'].lower()), int(b in dom), 'suppressed' if sup[MAIN] else 'allowed', gen, fam, int(sup[MAIN] and fam == 'suppressed')]
                       + [int(sup[tag]) for tag, _ in VERS7])
            c = bycc.setdefault(cc, [0, 0]); c[1 if sup[MAIN] else 0] += 1
    with open(out2, 'x', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, lineterminator='\n'); w.writerow(['iso3', 'alien_pairs', 'allowed', 'suppressed', 'share_suppressed'])
        for cc, (a, s) in sorted(bycc.items()):
            w.writerow([cc, a + s, a, s, round(s / (a + s), 4)])
    print('pairs', len(pairs), 'countries', len(bycc), 'allowed', sum(a for a, s in bycc.values()), 'suppressed', sum(s for a, s in bycc.values()))


if __name__ == '__main__':
    main()
