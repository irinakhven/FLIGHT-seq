"""Gene length features from a GTF (for the length-bias check of each factor).

Chemistry effects in full-length protocols often show up as a gene-length
signature: RT processivity and internal priming in long introns change
which genes are captured. Each factor's loadings are therefore correlated
with genomic span and the intronic fraction of the gene.
"""
import os
import gzip
import re
import numpy as np
import pandas as pd

import config as C

_ATTR = re.compile(r'gene_name "([^"]+)"')


def _merge_len(iv):
    iv = sorted(iv)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    if cs is not None:
        tot += ce - cs + 1
    return tot


def gene_features(gtf=None, cache=None):
    gtf = gtf or C.GENE_GTF
    cache = cache or os.path.join(C.OUT_ROOT, "_embedding", "gene_features.csv")
    if os.path.exists(cache):
        return pd.read_csv(cache, index_col=0)
    span, exons = {}, {}
    op = gzip.open if gtf.endswith(".gz") else open
    with op(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] not in ("gene", "exon"):
                continue
            m = _ATTR.search(f[8])
            if not m:
                continue
            g, s, e = m.group(1), int(f[3]), int(f[4])
            if f[2] == "gene":
                a, b = span.get(g, (s, e))
                span[g] = (min(a, s), max(b, e))
            else:
                exons.setdefault(g, []).append((s, e))
    rows = []
    for g, (s, e) in span.items():
        L = e - s + 1
        ex = _merge_len(exons.get(g, []))
        rows.append((g, L, ex, 1 - ex / L if L > 0 else np.nan))
    df = pd.DataFrame(rows, columns=["gene", "span_bp", "exonic_bp", "intron_fraction"]).set_index("gene")
    df.to_csv(cache)
    return df
