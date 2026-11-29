"""exclusive_masks(lp, T, orig, known): the earlier rule for labels that fall within more than one candidate class (the label
is dropped unless exactly one candidate holds it as its own taxon). The main analysis uses the corrected rule in fix_build.py
(masks); this function is used by the second implementation for the sensitivity value "earlier rule" of Online Resource 1.
Trimmed copy for publication: only the functions used by the published analysis are kept (other analyses that lived
in the same file were removed), the data root is taken from the environment variable BPC_DATA_ROOT, and the module
description was rewritten. The kept functions are unchanged.
"""
import os, sys, io, json, glob, builtins
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BPC_DATA_ROOT') or HERE      # data root: see README.md in this folder
sys.path.insert(0, HERE)


def exclusive_masks(lp, T, orig, known):
    exact, cand = {}, {}
    for c in known:
        t = T[c]
        # exact = the class's own taxon; a species-level class whose species is absent from the label list
        # (genus fallback) owns nothing exactly (it must not be treated as exact, which only matters when masks overlap)
        is_fallback = t['kind'] == 'species' and not any((p['genus'], p['species']) in t['species'] for p, x in zip(lp, orig[c]) if x)
        exact[c] = np.zeros(len(lp), bool) if is_fallback else orig[c].copy()
        m = orig[c].copy()
        if t['kind'] == 'species' and orig[c].any() and all(p['level'] in ('species',) for p, x in zip(lp, orig[c]) if x):
            others_gen = set().union(*[T[o]['genera'] for o in known if o != c]) if len(known) > 1 else set()
            if not (t['genera'] & others_gen):
                m |= np.array([p['genus'] in t['genera'] and p['level'] in ('species', 'genus') for p in lp])
        cand[c] = m
    claim = np.stack([cand[c] for c in known], 1)
    multi = claim.sum(1) > 1
    out = {}
    for j, c in enumerate(known):
        m = cand[c].copy()
        others_exact = np.zeros(len(lp), bool)
        for o in known:
            if o != c:
                others_exact |= exact[o]
        m[multi & ~(exact[c] & ~others_exact)] = False
        out[c] = m
    return out
