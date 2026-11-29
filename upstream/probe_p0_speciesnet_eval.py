"""Taxonomy helpers for SpeciesNet labels.
  parse(label)             label string 'id;class;order;family;genus;species;common name' -> dict with its rank ('level')
  truth_of(taxon, rows)    annotated taxon (species 'Genus species', genus, family '...idae', 'Aves'; alternatives joined
                           by '|') -> dict(kind, genera, species, family, order, cls) from the SpeciesNet taxonomy rows
  categorise(pred, T)      output category of a predicted label against an annotated taxon T: species / lineage_rollup
                           (genus or family of the true lineage) / higher_rollup (order, class, 'animal') / wrong_species /
                           wrong_higher / blank_unknown. For T at genus, family or class rank any label inside T is 'species'.
  inside_mask(labels, T)   boolean mask of the labels inside T (for a species without a label: the labels of its genus)
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import json, os, sys, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
SYN = {('nyctereutes', 'viverrinus'): ('nyctereutes', 'procyonoides'), ('zoothera', 'dauma'): ('zoothera', 'aurea')}


# ---------------------------------------------------------------- taxonomy
def parse(label):
    p = label.split(';')
    p += [''] * (7 - len(p))
    cls, order, fam, gen, sp, common = p[1], p[2], p[3], p[4], p[5], p[6]
    if (gen, sp) in SYN:
        gen, sp = SYN[(gen, sp)]
    if common in ('blank', 'animal', 'vehicle', 'no cv result'):
        lvl = 'unknown' if common == 'no cv result' else common
    else:
        lvl = 'species' if sp else 'genus' if gen else 'family' if fam else 'order' if order else 'class' if cls else common
    return dict(cls=cls, order=order, family=fam, genus=gen, species=sp, level=lvl, common=common)


def truth_of(taxon, taxo_rows):
    """taxon string -> dict(kind, genera, species, family, order, cls)."""
    alts = taxon.split('|')
    if taxon == 'Aves':
        return dict(kind='class', cls='aves', genera=set(), species=set(), family=set(), order=set())
    if taxon.endswith('idae'):
        fam = taxon.lower()
        rows = [r for r in taxo_rows if r['family'] == fam]
        return dict(kind='family', family={fam}, order={r['order'] for r in rows}, cls={r['cls'] for r in rows}.pop(),
                    genera=set(), species=set())
    gens = {a.lower().split()[0] for a in alts}
    sps = {tuple(a.lower().split()) for a in alts if len(a.split()) == 2}
    rows = [r for r in taxo_rows if r['genus'] in gens]
    return dict(kind='species' if sps else 'genus', genera=gens, species=sps,
                family={r['family'] for r in rows if r['family']}, order={r['order'] for r in rows if r['order']},
                cls={r['cls'] for r in rows if r['cls']}.pop())


def categorise(pred, T):
    p = parse(pred)
    if p['level'] in ('blank', 'unknown', ''):
        return 'blank_unknown'
    if p['level'] == 'animal':
        return 'higher_rollup'
    if p['level'] == 'vehicle':
        return 'wrong_higher'
    if T['kind'] == 'class':  # e.g. Aves: any label inside the class (incl. the class row) is correct
        if p['cls'] == T['cls']:
            return 'species'
        return 'wrong_species' if p['level'] == 'species' else 'wrong_higher'
    if T['kind'] == 'family':
        if p['family'] in T['family']:
            return 'species'
        if (p['level'] == 'order' and p['order'] in T['order']) or (p['level'] == 'class' and p['cls'] == T['cls']):
            return 'higher_rollup'
        return 'wrong_species' if p['level'] == 'species' else 'wrong_higher'
    if T['kind'] == 'genus':
        if p['genus'] in T['genera']:
            return 'species'
        if p['level'] == 'family' and p['family'] in T['family']:
            return 'lineage_rollup'
    else:
        if (p['genus'], p['species']) in T['species']:
            return 'species'
        if (p['level'] == 'genus' and p['genus'] in T['genera']) or (p['level'] == 'family' and p['family'] in T['family']):
            return 'lineage_rollup'
    if (p['level'] == 'order' and p['order'] in T['order']) or (p['level'] == 'class' and p['cls'] == T['cls']):
        return 'higher_rollup'
    return 'wrong_species' if p['level'] == 'species' else 'wrong_higher'


def inside_mask(labels_parsed, T):
    """labels inside the class taxon (genus fallback when the species itself is absent)."""
    def m(fn):
        return np.array([fn(p) for p in labels_parsed])
    if T['kind'] == 'class':
        return m(lambda p: p['cls'] == T['cls'] and p['level'] not in ('blank', 'animal', 'unknown'))
    if T['kind'] == 'family':
        return m(lambda p: p['family'] in T['family'])
    if T['kind'] == 'genus':
        return m(lambda p: p['genus'] in T['genera'])
    mk = m(lambda p: (p['genus'], p['species']) in T['species'])
    return mk if mk.any() else m(lambda p: p['genus'] in T['genera'] and p['level'] in ('species', 'genus'))

CATS = ['species', 'lineage_rollup', 'higher_rollup', 'blank_unknown', 'wrong_species', 'wrong_higher']
