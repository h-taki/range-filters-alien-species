"""Luxembourg: the first-3 media table with the columns the crop step needs (deploymentID, rank, timestamp), from the
Camtrap DP metadata (no images, no labels).
  python lux_media_ext.py      Output: <data root>/ext_data/lux_meta_20261110/lux_first3_media_ext.csv
"""
import os, sys, io, csv, zipfile, collections

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
ZIP = os.path.join(ROOT, 'ext_data', 'future_data_20261110', 'camtrapdp', 'luxvalmoni20202022.zip')
M = os.path.join(ROOT, 'ext_data', 'lux_meta_20261110')
OUT = os.path.join(M, 'lux_first3_media_ext.csv')
csv.field_size_limit(10 ** 8)


def main():
    if os.path.exists(OUT):
        sys.exit('refusing: output exists')
    want = {r['mediaID']: r for r in csv.DictReader(open(os.path.join(M, 'lux_first3_media.csv'), encoding='utf-8'))}
    z = zipfile.ZipFile(ZIP)
    info = {}
    for r in csv.DictReader(io.TextIOWrapper(z.open('media.csv'), encoding='utf-8')):
        if r['mediaID'] in want:
            info[r['mediaID']] = (r['deploymentID'], r['timestamp'])
    seq = collections.defaultdict(list)
    for mid, r in want.items():
        seq[r['eventID']].append((info[mid][1], mid))
    rank = {}
    for sid, v in seq.items():
        for k, (_, mid) in enumerate(sorted(v)):
            rank[mid] = k
    with open(OUT, 'x', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh); w.writerow(['mediaID', 'filePublic', 'eventID', 'deploymentID', 'rank', 'timestamp'])
        for mid, r in want.items():
            w.writerow([mid, r['filePublic'], r['eventID'], info[mid][0], rank[mid], info[mid][1]])
    print('rows', len(want))


if __name__ == '__main__':
    main()
