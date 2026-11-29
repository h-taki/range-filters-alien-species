"""Luxembourg (national monitoring 2020-2022, GBIF dataset 273ee7a0-4b59-4350-b220-3282b533ecde): list of the media to fetch,
from the Camtrap DP metadata only. Every non-empty sequence (eventID = media sequenceID; at least one observation of type
animal / unknown / unclassified, and no observation with cameraSetupType 'setup'), its first 3 media by timestamp, public
media only (filePublic true). The same rule was used for the MICA night-time sequences.
  python lux_list.py
Outputs: <data root>/ext_data/lux_meta_20261110/{lux_first3_list.txt, lux_first3_media.csv, list_summary.json}
"""
import os, sys, io, csv, json, zipfile, collections

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
ZIP = os.path.join(ROOT, 'ext_data', 'future_data_20261110', 'camtrapdp', 'luxvalmoni20202022.zip')
OUT = os.path.join(ROOT, 'ext_data', 'lux_meta_20261110')
csv.field_size_limit(10 ** 8)


def main():
    os.makedirs(OUT, exist_ok=True)
    outs = [os.path.join(OUT, n) for n in ('lux_first3_list.txt', 'lux_first3_media.csv', 'list_summary.json')]
    if any(os.path.exists(o) for o in outs):
        sys.exit('refusing: output exists')
    z = zipfile.ZipFile(ZIP)
    rd = lambda n: csv.DictReader(io.TextIOWrapper(z.open(n), encoding='utf-8'))
    ev = collections.defaultdict(lambda: dict(types=set(), setup=False))
    for r in rd('observations.csv'):
        e = ev[r['eventID']]; e['types'].add(r['observationType']); e['setup'] |= (r.get('cameraSetupType') == 'setup')
    keep = {k for k, e in ev.items() if (e['types'] & {'animal', 'unknown', 'unclassified'}) and not e['setup']}
    seq = collections.defaultdict(list)
    for r in rd('media.csv'):
        c = r.get('mediaComments') or ''
        sid = c.split('sequenceID:')[1].split()[0].strip() if 'sequenceID:' in c else None
        if sid in keep:
            seq[sid].append((r['timestamp'], r['mediaID'], r['filePublic'].strip().lower() == 'true', r['filePath']))
    rows = []
    for sid, ms in seq.items():
        for t, mid, pub, path in sorted(ms)[:3]:
            rows.append((mid, pub, sid, path))
    pub = [r for r in rows if r[1]]
    with open(outs[0], 'x', encoding='utf-8') as fh:
        for mid, _, _, path in pub:
            fh.write(path.split('/assets/')[1] + '\n')            # '<mediaID>/file', as the MICA list
    with open(outs[1], 'x', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh); w.writerow(['mediaID', 'filePublic', 'eventID'])
        for mid, p, sid, _ in rows:
            w.writerow([mid, 'true' if p else 'false', sid])
    s = dict(events_total=len(ev), events_nonempty_kept=len(keep), events_with_media=len(seq), first3_media=len(rows),
             first3_public=len(pub), events_with_public_media=len({r[2] for r in pub}))
    with open(outs[2], 'x', encoding='utf-8') as fh:
        json.dump(s, fh, indent=1)
    print(s)


if __name__ == '__main__':
    main()
