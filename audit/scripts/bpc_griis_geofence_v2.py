"""Audit of the GRIIS Country Compendium against the SpeciesNet geofence. Names are matched through the GBIF backbone
(accepted taxon key; cache written by bpc_gbif_match.py), and the audit is repeated for the geofence versions in the
history of the cameratrapai repository. No images, no inference.
  python bpc_griis_geofence_v2.py [output_dir]      (default output_dir: ../rerun)
Main definition: mammals and birds, taxonRank SPECIES, occurrenceStatus PRESENT, establishmentMeans ALIEN.
Recorded: isInvasive = INVASIVE only; without domestic / pet-origin species. Main geofence: release 20260609
(= repository commit 21488b54ee, the version shipped with model v4.0.3a).
Blocked = the species is not allowed in that country (its name cannot be output; rolled up to a higher taxon).
Output (refuses to overwrite): griis_geofence_audit_v2.json and gbif_match_table.csv
"""
import os, sys, csv, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, '..', 'inputs')
OUTD = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, '..', 'rerun')
os.makedirs(OUTD, exist_ok=True)
SN = os.path.join(INP, 'speciesnet')
G = os.path.join(INP, 'griis')
GB = os.path.join(INP, 'gbif')
V = os.path.join(INP, 'geofence')
OUT = os.path.join(OUTD, 'griis_geofence_audit_v2.json'); OUTC = os.path.join(OUTD, 'gbif_match_table.csv')
VERS = [('2025-08-30', '19c249dbbd'), ('2025-12-08', 'c556b8137a'), ('2026-06-02', 'ed053d39d4'), ('2026-06-05', '7032ec97a7'),
        ('2026-06-06 (release 20260609, main)', '21488b54ee'), ('2026-11-05', 'f4e0c57dda')]
DOMESTIC = {'Canis familiaris', 'Canis lupus', 'Felis catus', 'Bos taurus', 'Bos indicus', 'Sus scrofa', 'Capra hircus',
            'Ovis aries', 'Equus caballus', 'Equus asinus', 'Gallus gallus', 'Columba livia', 'Oryctolagus cuniculus'}
FOCUS = ['Procyon lotor', 'Ondatra zibethicus', 'Myocastor coypus', 'Neogale vison', 'Nyctereutes procyonoides', 'Paguma larvata',
         'Callosciurus erythraeus', 'Sciurus carolinensis', 'Herpestes javanicus', 'Urva auropunctata', 'Trichosurus vulpecula',
         'Oryctolagus cuniculus', 'Rattus rattus', 'Mus musculus', 'Branta canadensis', 'Alopochen aegyptiaca', 'Psittacula krameri',
         'Dama dama', 'Cervus nippon', 'Muntiacus reevesi']


def allowed(entry, cc):
    """Country-level call (no admin1) of speciesnet.geofence_utils.should_geofence_animal_classification (commit 21488b54ee):
    a non-empty allow map without the country -> geofenced; a block map listing the country with no admin1 regions
    (whole country) -> geofenced; partial (admin1) blocks do not apply without admin1; a label absent from the map -> kept."""
    if not entry:
        return True
    al = entry.get('allow')
    if al and cc not in al:
        return False
    bl = entry.get('block')
    if bl and cc in bl and not bl[cc]:
        return False
    return True


def by_binomial(geo):
    out = {}
    for k, v in geo.items():
        t = k.split(';')
        if len(t) == 5 and t[3] and t[4]:
            out[(t[3] + ' ' + t[4]).lower()] = v
    return out


def main():
    if os.path.exists(OUT) or os.path.exists(OUTC):
        sys.exit('refusing: output exists')
    cache = {}
    for l in open(os.path.join(GB, 'gbif_match_cache.jsonl'), encoding='utf-8'):
        d = json.loads(l)
        if 'error' not in d:
            cache[d['name']] = d
    ok = lambda d: d and d.get('matchType') in ('EXACT', 'FUZZY') and d.get('rank') == 'SPECIES' and d.get('accepted')
    sn = {}  # accepted key -> SN binomial (lower)
    sn_unmatched = []
    for line in open(os.path.join(SN, 'always_crop_99710272_22x8_v12_epoch_00148.labels.20260609.txt'), encoding='utf-8'):
        t = line.strip().split(';')
        if len(t) == 7 and t[1] in ('mammalia', 'aves') and t[4] and t[5]:
            n = t[4][:1].upper() + t[4][1:] + ' ' + t[5]; d = cache.get(n)
            if ok(d):
                sn.setdefault(d['accepted'], (t[4] + ' ' + t[5]).lower())
            else:
                sn_unmatched.append(n)
    geos = {tag: by_binomial(json.load(open(os.path.join(V, 'geofence_release_{}.json'.format(h)), encoding='utf-8'))) for tag, h in VERS}
    main_tag = VERS[4][0]
    pairs, st, table = {}, collections.Counter(), {}
    for r in csv.DictReader(open(os.path.join(G, 'griis_country_compendium_v1_0.csv'), encoding='utf-8')):
        if r['class'] not in ('Mammalia', 'Aves') or r['taxonRank'] != 'SPECIES' or r['occurrenceStatus'] != 'PRESENT':
            continue
        if r['establishmentMeans'] != 'ALIEN':
            continue
        n = ' '.join(r['species'].split()[:2]); d = cache.get(n); st['alien_present_pairs'] += 1
        if not ok(d):
            st['griis_name_unmatched'] += 1; continue
        b = sn.get(d['accepted'])
        table[n] = (d['accepted'], d.get('species'), b, d.get('status'))
        if b is None:
            st['not_in_sn_labels'] += 1; continue
        if b != n.lower():
            st['matched_via_synonym_or_spelling'] += 1
        pairs[(r['countryCode_alpha3'], b)] = dict(cls=r['class'], invasive=r['isInvasive'] == 'INVASIVE', griis_name=n,
                                                   allowed={tag: allowed(g.get(b), r['countryCode_alpha3']) for tag, g in geos.items()})
    P = list(pairs.items())

    def summ(sub, tag=main_tag):
        sel = [v for k, v in P if sub(k, v)]
        bl = sum(not v['allowed'][tag] for v in sel)
        return dict(n=len(sel), blocked=bl, share_blocked=round(bl / max(len(sel), 1), 4))
    dom = {x.lower() for x in DOMESTIC}
    res = dict(definition=__doc__, counts=dict(st), n_pairs=len(P), n_species=len({k[1] for k, _ in P}), n_countries=len({k[0] for k, _ in P}),
               sn_labels_unmatched=sn_unmatched,
               main=dict(all=summ(lambda k, v: True), mammals=summ(lambda k, v: v['cls'] == 'Mammalia'), birds=summ(lambda k, v: v['cls'] == 'Aves'),
                         invasive_only=summ(lambda k, v: v['invasive']), non_domestic=summ(lambda k, v: k[1] not in dom),
                         non_domestic_mammals=summ(lambda k, v: k[1] not in dom and v['cls'] == 'Mammalia')),
               by_version={tag: dict(all=summ(lambda k, v: True, tag), non_domestic=summ(lambda k, v: k[1] not in dom, tag)) for tag, _ in VERS})
    bysp = collections.defaultdict(lambda: [0, 0]); bycc = collections.defaultdict(lambda: [0, 0])
    for (cc, b), v in P:
        bysp[b][0 if v['allowed'][main_tag] else 1] += 1; bycc[cc][0 if v['allowed'][main_tag] else 1] += 1
    res['n_species_always_blocked'] = sum(1 for a, c in bysp.values() if c and not a)
    res['n_species_mixed'] = sum(1 for a, c in bysp.values() if c and a)
    res['by_species'] = {b: dict(allowed_in=a, blocked_in=c) for b, (a, c) in sorted(bysp.items())}
    res['by_country'] = {cc: dict(allowed=a, blocked=c) for cc, (a, c) in sorted(bycc.items())}
    # changes across versions: pairs whose allowance changed between consecutive versions
    ch = []
    for i in range(1, len(VERS)):
        a, b2 = VERS[i - 1][0], VERS[i][0]
        ch.append(dict(frm=a, to=b2, newly_allowed=sorted('{}|{}'.format(k[0], k[1]) for k, v in P if not v['allowed'][a] and v['allowed'][b2]),
                       newly_blocked=sorted('{}|{}'.format(k[0], k[1]) for k, v in P if v['allowed'][a] and not v['allowed'][b2])))
    res['version_changes'] = ch
    res['focus'] = {}
    for f in FOCUS:
        d = cache.get(f); b = sn.get(d['accepted']) if ok(d) else None
        if b is None:
            res['focus'][f] = 'not in SpeciesNet labels (via GBIF accepted key)'; continue
        res['focus'][f] = {k[0]: {tag: v['allowed'][tag] for tag, _ in VERS} for k, v in P if k[1] == b}
    with open(OUT, 'x', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1)
    with open(OUTC, 'x', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh); w.writerow(['griis_name', 'gbif_accepted_key', 'gbif_species', 'speciesnet_binomial', 'gbif_status'])
        for n, row in sorted(table.items()):
            w.writerow([n] + list(row))
    print(json.dumps({k: res[k] for k in ('counts', 'n_pairs', 'n_species', 'n_countries', 'main', 'by_version', 'n_species_always_blocked', 'n_species_mixed')}, indent=1))
    print('sn labels unmatched', len(sn_unmatched))
    for c in ch:
        print(c['frm'], '->', c['to'], 'allowed+', len(c['newly_allowed']), c['newly_allowed'][:15], 'blocked+', len(c['newly_blocked']), c['newly_blocked'][:8])
    for f, v in res['focus'].items():
        if isinstance(v, dict):
            print(f, {cc: ''.join('A' if a else '-' for a in vv.values()) for cc, vv in sorted(v.items())})
        else:
            print(f, v)


if __name__ == '__main__':
    main()
