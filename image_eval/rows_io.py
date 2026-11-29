"""Reader for the sequence-level derived tables (tables/rows_<name>.csv + tables/meta_<name>.json).

load_rows(name) returns a dict with the keys
  rows        list of dicts, one per evaluated sequence, in the stored order (the order matters: the analysis
              uses it for the tie order of the alert ranking and for the random streams)
  first_after {site: set of classes first annotated at the site after the set-up period}
  T           {class: taxon description (kind, genera, family, order, species, cls)}
  kinds       {class: rank of the class}
  n_units, n_labels, info
Standard library only. Floating-point columns (mass, score) were written with repr() and read back exactly.
"""
import os, csv, json, datetime

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.path.join(HERE, 'tables')
NAMES = ('nkhotakota', 'wellington', 'mica', 'lux')
COLS = ['site', 't', 'cls', 'kind', 'newcomer', 'country', 'tod', 'nreg', 'ncomp', 'none_label', 'geo_label', 'none', 'geo',
        'reg_pick', 'site_pick', 'mass', 'score', 'maj', 'reg_anc', 'mclass', 'mclass_nmatch']


def load_rows(name, tables=TABLES):
    rows = []
    with open(os.path.join(tables, 'rows_{}.csv'.format(name)), encoding='utf-8', newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        assert head == COLS, head
        for v in rd:
            r = dict(zip(COLS, v))
            r['t'] = datetime.datetime.fromisoformat(r['t'])
            r['newcomer'] = r['newcomer'] == '1'
            for k in ('nreg', 'ncomp', 'mclass_nmatch'):
                r[k] = int(r[k])
            for k in ('mass', 'score'):
                r[k] = float(r[k])
            if r['mclass'] == '':
                r['mclass'] = None
            rows.append(r)
    with open(os.path.join(tables, 'meta_{}.json'.format(name)), encoding='utf-8') as fh:
        m = json.load(fh)
    return dict(rows=rows, first_after={s: set(v) for s, v in m['first_after'].items()}, T=m['T'], kinds=m['kinds'],
                n_units=m['n_units'], info=m['info'], n_labels=m['n_labels'])
