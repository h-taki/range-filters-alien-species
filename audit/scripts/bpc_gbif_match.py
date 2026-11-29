"""Matches the GRIIS mammal/bird names and the SpeciesNet mammal/bird species labels to the GBIF backbone
(species/match, kingdom Animalia). Accepted key = acceptedUsageKey if the match is a synonym, else usageKey.
Resumable cache (one JSON line per name). Needs network access (public GBIF API). The cache used for the paper was
written on 9 November 2026 and is distributed as ../inputs/gbif/gbif_match_cache.jsonl; running this script again only
queries names that are not in the cache.
  python bpc_gbif_match.py <workers> <pause_s>
Output: ../inputs/gbif/gbif_match_cache.jsonl (appended)
"""
import os, sys, csv, json, time, urllib.request, urllib.parse, concurrent.futures as cf

W, PAUSE = int(sys.argv[1]), float(sys.argv[2])
HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, '..', 'inputs')
SN = os.path.join(INP, 'speciesnet')
G = os.path.join(INP, 'griis')
CACHE = os.path.join(INP, 'gbif', 'gbif_match_cache.jsonl')
UA = 'research-client/1.0 (camera-trap evaluation)'


def names():
    out = {}
    for r in csv.DictReader(open(os.path.join(G, 'griis_country_compendium_v1_0.csv'), encoding='utf-8')):
        if r['class'] in ('Mammalia', 'Aves') and r['taxonRank'] == 'SPECIES':
            out[' '.join(r['species'].split()[:2])] = r['class']
    for line in open(os.path.join(SN, 'always_crop_99710272_22x8_v12_epoch_00148.labels.20260609.txt'), encoding='utf-8'):
        t = line.strip().split(';')
        if len(t) == 7 and t[1] in ('mammalia', 'aves') and t[4] and t[5]:
            out[(t[4][:1].upper() + t[4][1:] + ' ' + t[5])] = 'Mammalia' if t[1] == 'mammalia' else 'Aves'
    return out


def match(n, cls):
    url = 'https://api.gbif.org/v1/species/match?' + urllib.parse.urlencode({'name': n, 'kingdom': 'Animalia', 'class': cls, 'verbose': 'false'})
    for a in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
                d = json.loads(r.read())
            time.sleep(PAUSE)
            return dict(name=n, cls=cls, matchType=d.get('matchType'), status=d.get('status'), rank=d.get('rank'),
                        usageKey=d.get('usageKey'), acceptedUsageKey=d.get('acceptedUsageKey'),
                        speciesKey=d.get('speciesKey'), scientificName=d.get('scientificName'), species=d.get('species'),
                        accepted=d.get('acceptedUsageKey') or d.get('usageKey'))
        except Exception as e:  # noqa
            err = repr(e); time.sleep(5 * (a + 1))
    return dict(name=n, cls=cls, error=err)


def main():
    todo = names()
    have = set()
    if os.path.exists(CACHE):
        for l in open(CACHE, encoding='utf-8'):
            d = json.loads(l)
            if 'error' not in d:
                have.add(d['name'])
    todo = [(n, c) for n, c in sorted(todo.items()) if n not in have]
    print('to match', len(todo), 'cached', len(have), flush=True)
    with open(CACHE, 'a', encoding='utf-8') as fh, cf.ThreadPoolExecutor(W) as ex:
        for i, d in enumerate(ex.map(lambda x: match(*x), todo)):
            fh.write(json.dumps(d) + '\n')
            if i % 500 == 0:
                fh.flush(); print(i, flush=True)
    print('done', flush=True)


if __name__ == '__main__':
    main()
