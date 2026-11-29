"""Nkhotakota with the classes whose LILA mapping is at subspecies rank evaluated at species rank
(cape_bushbuck -> 'Tragelaphus scriptus|Tragelaphus sylvaticus', SpeciesNet's single bushbuck label being T. scriptus;
common_waterbuck -> Kobus ellipsiprymnus).
  patched_nk_data()   bpc_lreg.nk_data with the subspecies branch added (used by fix_build.py, fix_detect.py, seq_build.py)
  python bpc_nk_recount.py   day / night comparison of the outputs with and without the geofence for Malawi on all processed
                             sequences (Results, "Restriction in images"): writes seq_eval_nkhotakota_all.json

Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import os, sys, json, inspect, collections
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
import bpc_lreg as BL
import bpc_seq_eval as SE
OUT = os.path.join(ROOT, 'ext_data', 'bpc_nk_recount_20261109')
OVERRIDE = {'cape_bushbuck': 'Tragelaphus scriptus|Tragelaphus sylvaticus'}


def patched_nk_data():
    src = inspect.getsource(BL.nk_data)
    old = "        elif lvl == 'class' and s.lower() == 'aves':\n            sci[c] = 'Aves'\n"
    new = old + ("        elif lvl == 'subspecies':\n"
                 "            sci[c] = OVERRIDE.get(c, ' '.join(w.capitalize() if i == 0 else w for i, w in enumerate(s.split()[:2])))\n")
    assert src.count(old) == 1
    src = src.replace(old, new).replace('def nk_data():', 'def nk_data_sub():')
    ns = dict(BL.__dict__); ns['OVERRIDE'] = OVERRIDE
    exec(src, ns)
    return ns['nk_data_sub']


def main():
    os.makedirs(OUT, exist_ok=True)
    f = os.path.join(OUT, 'seq_eval_nkhotakota_all.json')
    if os.path.exists(f):
        sys.exit('refusing: output exists')
    BL.nk_data = patched_nk_data()
    # sequence-level categories, geofence MWI vs none, all classes incl. the subspecies-level ones
    sci, events, units, labels = BL.nk_data()
    print('classes', len(sci), 'subspecies-level included:', {c: sci[c] for c in ('cape_bushbuck', 'common_waterbuck') if c in sci}, flush=True)
    P = os.path.join(ROOT, 'ext_data', 'bpc_nkhotakota_20261109')
    recs = [json.loads(l) for l in open(os.path.join(P, 'records.jsonl'), encoding='utf-8')]
    seqs = {r['file']: dict(label=r['label'], tod=r['tod'], files=[r['image']]) for r in recs if r['status'] == 'ok'}
    dec = SE.seq_decisions(seqs, os.path.join(P, 'images'), os.path.join(P, 'sn_full_MWI.json'), os.path.join(P, 'sn_full_none.json'))
    per = SE.summarise(seqs, dec, sci)
    agg = {}
    for tod in ('day', 'night'):
        N = 0; c = collections.Counter(); lost = 0
        for k, v in per.items():
            if not k.endswith('|' + tod) or not v.get('n_detected'):
                continue
            N += v['n_detected']; lost += v['lost_species_name']
            for tr, n in v['transitions'].items():
                a, b = tr.split('->'); c['none_' + a] += n; c['geo_' + b] += n
        g = lambda x: round(100 * x / N, 2)
        agg[tod] = dict(n=N, species_none=g(c['none_species']), species_geo=g(c['geo_species']), wrong_species_none=g(c['none_wrong_species']),
                        wrong_species_geo=g(c['geo_wrong_species']), wrong_higher_none=g(c['none_wrong_higher']), wrong_higher_geo=g(c['geo_wrong_higher']),
                        lineage_none=g(c['none_lineage_rollup']), lineage_geo=g(c['geo_lineage_rollup']),
                        error_total_none=g(c['none_wrong_species'] + c['none_wrong_higher']), error_total_geo=g(c['geo_wrong_species'] + c['geo_wrong_higher']),
                        lost_species_names=lost)
    with open(f, 'x', encoding='utf-8') as fh:
        json.dump(dict(classes=sci, aggregate=agg, per_class=per), fh, indent=1)
    print('day / night aggregate', json.dumps(agg), flush=True)


if __name__ == '__main__':
    main()
