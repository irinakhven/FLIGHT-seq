#!/usr/bin/env python3
"""
run_pfam_scan.py
================

Pfam domain scan of the predicted isoform proteins (pair analysis), run locally.
pyhmmer hmmsearch with Pfam gathering cut-offs; reads Pfam-A.hmm(.gz) directly.

Output (small, picked up by the pair analysis):
  pfam_hits.tsv.gz  protein_id, pfam_acc, pfam_name, env_from, env_to, hmm_from,
                    hmm_to, hmm_len, score, i_evalue   (+ one row per protein without hits)

Edit CONFIG, then:  python run_pfam_scan.py      (needs: pip install pyhmmer pandas)
Optional overrides:  python run_pfam_scan_latest.py <proteins.fa> <out.tsv.gz>
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import time

import pandas as pd
import pyhmmer
from pyhmmer.easel import Alphabet, SequenceFile
from pyhmmer.plan7 import HMMFile

DIR = (f"{_FLIGHTSEQ_DATA}/"
       "isoform_specific_functional_analysis_latest_atlas/isoform_function_export")
CONFIG = {
    # latest atlas: only proteins not scanned in the previous run (same catalogue/ORFs);
    # one representative per identical sequence (mapping kept on the analysis side)
    "PROTEINS": f"{DIR}/delta_proteins.fa",
    "PFAM": os.environ.get("PFAM_HMM", f"{_FLIGHTSEQ_DATA}/references/pfam/Pfam-A.hmm.gz"),
    "OUT": f"{DIR}/pfam_hits_delta.tsv.gz",
    "CPUS": 0,                 # 0 = all cores
}


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def main():
    import sys
    if len(sys.argv) == 3:
        CONFIG["PROTEINS"], CONFIG["OUT"] = sys.argv[1], sys.argv[2]
    t0 = time.time()
    os.makedirs(os.path.dirname(CONFIG["OUT"]), exist_ok=True)
    alpha = Alphabet.amino()
    with SequenceFile(CONFIG["PROTEINS"], digital=True, alphabet=alpha) as sf:
        seqs = sf.read_block()
    print(f"{len(seqs)} proteins; scanning {CONFIG['PFAM']}", flush=True)
    rows, n = [], 0
    with HMMFile(CONFIG["PFAM"]) as hf:
        for hits in pyhmmer.hmmsearch(hf, seqs, cpus=CONFIG["CPUS"], bit_cutoffs="gathering"):
            n += 1
            if n % 2000 == 0:
                print(f"  {n} HMMs, {len(rows)} domain hits, {(time.time()-t0)/60:.1f} min", flush=True)
            acc, name, M = _s(hits.query.accession or b""), _s(hits.query.name), hits.query.M
            for h in hits.included:
                for d in h.domains.included:
                    rows.append((_s(h.name), acc, name, d.env_from, d.env_to,
                                 d.alignment.hmm_from, d.alignment.hmm_to, M, d.score, d.i_evalue))
    df = pd.DataFrame(rows, columns=["protein_id", "pfam_acc", "pfam_name", "env_from", "env_to",
                                     "hmm_from", "hmm_to", "hmm_len", "score", "i_evalue"])
    names = [_s(s.name) for s in seqs]
    miss = pd.DataFrame({"protein_id": sorted(set(names) - set(df.protein_id))})
    pd.concat([df, miss], ignore_index=True).to_csv(CONFIG["OUT"], sep="\t", index=False,
                                                    compression="gzip")
    print(f"done: {len(df)} domain hits in {df.protein_id.nunique()} proteins; "
          f"{(time.time()-t0)/60:.1f} min -> {CONFIG['OUT']}")


if __name__ == "__main__":
    main()
