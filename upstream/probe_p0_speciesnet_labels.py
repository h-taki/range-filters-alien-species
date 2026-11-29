"""Paths of the SpeciesNet v4.0.3a label and taxonomy files (model package, release 20260609) and their reader.
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)
MD = os.path.join(ROOT, 'ext_data', 'speciesnet_20261106', 'model_cache', 'models', 'google', 'speciesnet',
                  'pyTorch', 'v4.0.3a', '1')
LABELS = os.path.join(MD, 'always_crop_99710272_22x8_v12_epoch_00148.labels.20260609.txt')
TAXO = os.path.join(MD, 'taxonomy_release.20260609.txt')


def read_labels(fn):
    rows = []
    for line in open(fn, encoding='utf-8'):
        p = line.rstrip('\n').split(';')
        if len(p) >= 7:
            rows.append(dict(uuid=p[0], cls=p[1], order=p[2], family=p[3], genus=p[4], species=p[5], common=p[6]))
    return rows
