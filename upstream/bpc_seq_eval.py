"""Sequence-level categorisation of full-SpeciesNet outputs with and without the geofence (Wellington daytime,
Nkhotakota). CPU.
  python bpc_seq_eval.py wellington_day | nkhotakota
Sequence decision = the frame whose top animal detection (run without the geofence) is the most confident; frames without
an animal detection are skipped (a sequence with none is counted as 'no animal detection'). Categories as
probe_p0_speciesnet_eval.categorise. Reports per class: species correct without / with the geofence, the share where
the geofence acted, and the transitions (what the geofence turned correct outputs into).
Output: <dir>/seq_eval_<name>.json
"""
import os, sys, json, csv, collections

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
import probe_p0_speciesnet_eval as E
from probe_p0_speciesnet_labels import read_labels, TAXO

WEL_SCI = {'bird': 'Aves', 'cat': 'Felis catus', 'deer': 'Cervidae', 'dog': 'Canis familiaris', 'goat': 'Capra', 'hare': 'Lepus europaeus',
           'hedgehog': 'Erinaceus europaeus', 'mouse': 'Mus musculus', 'mustelid': 'Mustelidae', 'pig': 'Sus scrofa',
           'possum': 'Trichosurus vulpecula', 'rabbit': 'Oryctolagus cuniculus', 'rat': 'Rattus', 'ship rat': 'Rattus rattus',
           'norway rat': 'Rattus norvegicus'}


def load_preds(path):
    return {os.path.normcase(os.path.abspath(p['filepath'])): p for p in json.load(open(path, encoding='utf-8'))['predictions']}


def seq_decisions(seqs, img_dir, geo_path, none_path):
    G, N = load_preds(geo_path), load_preds(none_path)
    out = {}
    for k, v in seqs.items():
        best = None
        for f in v['files']:
            p = os.path.normcase(os.path.abspath(os.path.join(img_dir, f)))
            dets = [d for d in N.get(p, {}).get('detections', []) if d.get('label') == 'animal']
            if dets:
                c = max(d['conf'] for d in dets)
                if best is None or c > best[0]:
                    best = (c, p)
        if best is None:
            out[k] = None; continue
        # output format 20261015: the decision is per detection (processed_classification); use the top animal detection
        def top(pred):
            ds = [d for d in pred.get('detections', []) if d.get('label') == 'animal' and 'processed_classification' in d]
            return max(ds, key=lambda d: d['conf'])['processed_classification'] if ds else {'class': '', 'source': ''}
        g, n = top(G[best[1]]), top(N[best[1]])
        out[k] = dict(geo=g['class'], geo_src=g['source'], none=n['class'], det=best[0])
    return out


def summarise(seqs, dec, sci, extra=None):
    taxo = read_labels(TAXO)
    T, res = {}, {}
    for c, s in sci.items():
        try:
            T[c] = E.truth_of(s, taxo)
        except KeyError:
            res['{}|not_in_speciesnet_taxonomy'.format(c)] = dict(sci=s)
    sci = {c: s for c, s in sci.items() if c in T}
    groups = collections.defaultdict(list)
    for k, v in seqs.items():
        if v['label'] in sci:
            groups[(v['label'], v.get('tod', 'all'))].append(k)
    for (c, tod), ks in sorted(groups.items()):
        R = [dec[k] for k in ks if dec.get(k)]
        n, nd = len(ks), len(R)
        if not nd:
            res['{}|{}'.format(c, tod)] = dict(n=n, n_detected=0); continue
        cg = [E.categorise(r['geo'], T[c]) for r in R]; cn = [E.categorise(r['none'], T[c]) for r in R]
        lost = [(a, b, r) for a, b, r in zip(cn, cg, R) if a == 'species' and b != 'species']
        res['{}|{}'.format(c, tod)] = dict(
            n=n, n_detected=nd, species_correct_none=round(100 * cn.count('species') / nd, 2),
            species_correct_geo=round(100 * cg.count('species') / nd, 2),
            lineage_none=round(100 * cn.count('lineage_rollup') / nd, 2), lineage_geo=round(100 * cg.count('lineage_rollup') / nd, 2),
            wrong_species_none=round(100 * cn.count('wrong_species') / nd, 2), wrong_species_geo=round(100 * cg.count('wrong_species') / nd, 2),
            geofence_acted=round(100 * sum('geofence' in r['geo_src'] for r in R) / nd, 2),
            lost_species_name=len(lost), lost_to=dict(collections.Counter(b for _, b, _ in lost)),
            lost_outputs=collections.Counter(r['geo'].split(';')[-1] for _, _, r in lost).most_common(4),
            none_outputs=collections.Counter(r['none'].split(';')[-1] for r in R).most_common(5),
            geo_outputs=collections.Counter(r['geo'].split(';')[-1] for r in R).most_common(5),
            transitions=dict(collections.Counter('{}->{}'.format(a, b) for a, b in zip(cn, cg)).most_common()))
    return res


def main():
    name = sys.argv[1]
    if name == 'wellington_day':
        P = os.path.join(ROOT, 'ext_data', 'bpc_wellington_20261109')
        seqs = json.load(open(os.path.join(P, 'day_sel.json'), encoding='utf-8'))
        dec = seq_decisions(seqs, os.path.join(ROOT, 'ext_data', 'wellington_day_20261107', 'images'),
                            os.path.join(P, 'day_sn_NZL.json'), os.path.join(P, 'day_sn_none.json'))
        sci = WEL_SCI
    else:
        P = os.path.join(ROOT, 'ext_data', 'bpc_nkhotakota_20261109')
        recs = [json.loads(l) for l in open(os.path.join(P, 'records.jsonl'), encoding='utf-8')]
        seqs = {r['file']: dict(label=r['label'], tod=r['tod'], files=[r['image']]) for r in recs if r['status'] == 'ok'}
        dec = seq_decisions(seqs, os.path.join(P, 'images'), os.path.join(P, 'sn_full_MWI.json'), os.path.join(P, 'sn_full_none.json'))
        mp = {}
        for r in csv.DictReader(open(os.path.join(P, 'lila_meta', '..', '..', 'pd1_20261109', 'lila_meta', 'lila-taxonomy-mapping_release.csv'), encoding='utf-8')):
            if r['dataset_name'] == 'Nkhotakota Camera Traps':
                mp[r['query'].strip().lower()] = r
        sci = {}
        for c in {v['label'] for v in seqs.values()}:
            r = mp.get(c.lower())
            if r is None or not r['scientific_name']:
                continue
            lvl, s = r['taxonomy_level'], r['scientific_name']
            if lvl == 'species':
                sci[c] = ' '.join(w.capitalize() if i == 0 else w for i, w in enumerate(s.split()[:2]))
            elif lvl in ('genus', 'family'):
                sci[c] = s.capitalize()
            elif lvl == 'class' and s.lower() == 'aves':
                sci[c] = 'Aves'
    res = dict(n_sequences=len(seqs), n_no_animal_detection=sum(1 for k in seqs if dec.get(k) is None), classes=sci,
               per_class=summarise(seqs, dec, sci))
    out = os.path.join(P, 'seq_eval_{}.json'.format(name))
    if os.path.exists(out):
        sys.exit('refusing: output exists')
    with open(out, 'x', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1)
    print('sequences', len(seqs), 'no animal detection', res['n_no_animal_detection'])
    for k, v in res['per_class'].items():
        if v.get('n_detected'):
            print(k, v['n'], v['n_detected'], 'sp none {} geo {} | lin none {} geo {} | wrong sp none {} geo {} | geo acted {} | lost {}'.format(
                v['species_correct_none'], v['species_correct_geo'], v['lineage_none'], v['lineage_geo'], v['wrong_species_none'],
                v['wrong_species_geo'], v['geofence_acted'], v['lost_species_name']), v['lost_outputs'][:2], '| none', v['none_outputs'][:3])


if __name__ == '__main__':
    main()
