"""Exploratory analysis: review of the sequences whose decision was changed by the geofence.

A sequence is flagged when the SpeciesNet decision with the geofence differs from the decision without it
(columns geo_label and none_label of tables/rows_<name>.csv). For each dataset the script reports
  flagged          number and share of the evaluated sequences that would be sent to review
  name_restored    flagged sequences whose decision without the geofence was the correct species and whose
                   decision with the geofence was not (the correct names that the geofence removed)
  wrong_removed    flagged sequences whose decision without the geofence was a wrong species or a wrong higher taxon
  unregistered     flagged sequences that are unregistered, and their share of all unregistered sequences
  first_<species>  first records of the focal species (unregistered sequences of that class) that are flagged
Usage: python image_eval/geofence_changed.py   (writes image_eval/outputs/geofence_changed.json)
Standard library only.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rows_io

FOCAL = {'mica': 'Ondatra zibethicus', 'lux': 'Procyon lotor'}
out = {}
for name in rows_io.NAMES:
    R = rows_io.load_rows(name)['rows']
    n = len(R)
    fl = [r for r in R if r['none_label'] != r['geo_label']]
    new = [r for r in R if r['newcomer']]
    d = dict(n=n, flagged=len(fl), flagged_pct=100.0 * len(fl) / n,
             name_restored=sum(r['none'] == 'species' and r['geo'] != 'species' for r in fl),
             wrong_removed=sum(r['none'] in ('wrong_species', 'wrong_higher') for r in fl),
             unregistered=len(new), unregistered_flagged=sum(r['newcomer'] for r in fl))
    d['name_restored_pct_of_flagged'] = 100.0 * d['name_restored'] / len(fl)
    d['wrong_removed_pct_of_flagged'] = 100.0 * d['wrong_removed'] / len(fl)
    d['unregistered_recall_pct'] = 100.0 * d['unregistered_flagged'] / len(new)
    # correct species names lost to the geofence among all evaluated sequences (all of them are flagged by construction)
    d['names_lost_all'] = sum(r['none'] == 'species' and r['geo'] != 'species' for r in R)
    f = FOCAL.get(name)
    if f:
        fr = [r for r in new if r['cls'] == f]
        d['first_' + f] = dict(n=len(fr), n_sites=len({r['site'] for r in fr}),
                               flagged=sum(r['none_label'] != r['geo_label'] for r in fr),
                               by_country={c: [sum(r['country'] == c for r in fr),
                                               sum(r['country'] == c and r['none_label'] != r['geo_label'] for r in fr)]
                                           for c in sorted({r['country'] for r in fr})})
        allf = [r for r in R if r['cls'] == f]
        d['all_' + f] = dict(n=len(allf), flagged=sum(r['none_label'] != r['geo_label'] for r in allf),
                             name_restored=sum(r['none'] == 'species' and r['geo'] != 'species' for r in allf))
    out[name] = d
    print(name, json.dumps(d))
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'outputs', 'geofence_changed.json')
json.dump(out, open(p, 'w', encoding='utf-8'), indent=1)
print('written', p)
