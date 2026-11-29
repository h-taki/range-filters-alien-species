"""Luxembourg: country of every camera location for the geofence, from the GBIF occurrence records of the dataset
(countryCode per locationID; species labels are not read). A location with at least one record outside Luxembourg (DE, FR)
gets that country; all other locations get LUX. Needs network access (public GBIF API).
  python lux_country_map.py      Output: <data root>/ext_data/lux_meta_20261110/location_country.json
"""
import os, sys, io, csv, json, time, zipfile, collections, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
OUT = os.path.join(ROOT, 'ext_data', 'lux_meta_20261110', 'location_country.json')
ZIP = os.path.join(ROOT, 'ext_data', 'future_data_20261110', 'camtrapdp', 'luxvalmoni20202022.zip')
DK = '273ee7a0-4b59-4350-b220-3282b533ecde'
ISO3 = {'LU': 'LUX', 'DE': 'DEU', 'FR': 'FRA', 'BE': 'BEL'}
UA = 'research-client/1.0 (camera-trap evaluation)'


def get(url):
    for a in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
                d = json.loads(r.read())
            time.sleep(0.2); return d
        except Exception:  # noqa
            time.sleep(5 * (a + 1))
    raise RuntimeError('GBIF request failed: ' + url)


def main():
    # Page only the non-LU records (DE, FR; a few thousand).
    if os.path.exists(OUT):
        sys.exit('refusing: output exists')
    cnt = collections.defaultdict(collections.Counter)
    base = 'https://api.gbif.org/v1/occurrence/search?datasetKey={}'.format(DK)
    facet = get(base + '&limit=0&facet=country&facetLimit=20')
    countries = [c['name'] for f in facet['facets'] for c in f['counts']]
    n = facet['count']
    for cc in countries:
        if cc == 'LU':
            continue
        off, m = 0, None
        while m is None or off < m:
            d = get(base + '&country={}&limit=300&offset={}'.format(cc, off)); m = d['count']
            for r in d['results']:
                if r.get('locationID'):
                    cnt[r['locationID']][cc] += 1
            off += 300
    # The GBIF search ignores a locationID filter, so LU records are not counted per location.
    # One location = one coordinate in deployments.csv (checked below), so a location with DE or FR records is that country.
    z0 = zipfile.ZipFile(ZIP)
    coords = collections.defaultdict(set)
    for r in csv.DictReader(io.TextIOWrapper(z0.open('deployments.csv'), encoding='utf-8')):
        coords[r['locationID']].add((r['latitude'], r['longitude']))
    multi = {l: sorted(v) for l, v in coords.items() if len(v) > 1}
    z = zipfile.ZipFile(ZIP)
    locs = {r['locationID'] for r in csv.DictReader(io.TextIOWrapper(z.open('deployments.csv'), encoding='utf-8'))}
    out, flags = {}, {}
    for l in sorted(locs):
        c = cnt.get(l)
        if c:
            top, k = c.most_common(1)[0]
            out[l] = ISO3.get(top, top)
            if len(c) > 1:
                flags[l] = dict(c)
        else:
            out[l] = 'LUX'
    res = dict(rule=__doc__, locations_with_several_coordinates=multi, n_occurrences=n, n_locations=len(out), by_country=dict(collections.Counter(out.values())),
               mixed_or_missing=flags, location_country=out)
    with open(OUT, 'x', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1)
    print(res['n_occurrences'], res['n_locations'], res['by_country'], 'flags', len(flags))


if __name__ == '__main__':
    main()
