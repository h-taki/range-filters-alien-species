"""Reader for ../alien_pairs_country_species.csv (written by build_pair_table.py). Standard library only.

load_pairs() returns {(iso3, speciesnet_binomial): entry}, in the order of the file, where entry has
  key      class;order;family;genus;species of the SpeciesNet label
  blocked  {version date: True if the species is suppressed in the country in that geofence version}
  inv      [GRIIS invasive flag] ('INVASIVE' or 'NULL')
  row      the full CSV row
"""
import os, csv

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, '..', 'alien_pairs_country_species.csv')


def load_pairs(path=TABLE):
    out = {}
    with open(path, encoding='utf-8', newline='') as fh:
        for r in csv.DictReader(fh):
            out[(r['iso3'], r['speciesnet_binomial'])] = dict(
                key=';'.join(r['speciesnet_label'].split(';')[1:6]),
                blocked={k[len('suppressed_'):]: v == '1' for k, v in r.items() if k.startswith('suppressed_')},
                inv=['INVASIVE' if r['griis_is_invasive'] == '1' else 'NULL'], row=r)
    return out
