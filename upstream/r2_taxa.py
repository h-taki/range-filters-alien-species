"""truth_of2(taxon, taxonomy_rows): as probe_p0_speciesnet_eval.truth_of, plus order-rank names and names that are absent
from the SpeciesNet taxonomy (kind 'none', empty mask).
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
import probe_p0_speciesnet_eval as E
ORDERS = {'Rodentia', 'Chiroptera', 'Squamata', 'Strigiformes'}
NONE = '(none)'


def truth_of2(taxon, taxo):
    empty = dict(genera=set(), species=set(), family=set(), order=set(), cls='')
    if taxon == NONE:
        return dict(empty, kind='none')
    if taxon in ORDERS:
        o = taxon.lower()
        rows = [r for r in taxo if r['order'] == o]
        return dict(empty, kind='order', order={o}, cls=rows[0]['cls'] if rows else '')
    try:
        return E.truth_of(taxon, taxo)
    except KeyError:                       # taxon absent from the SpeciesNet taxonomy: empty mask
        return dict(empty, kind='none', absent=taxon)
