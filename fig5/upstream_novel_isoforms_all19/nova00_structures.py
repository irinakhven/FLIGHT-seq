"""
nova00_structures.py
====================
Step 0 (all19 splice-chain atlas): exon structures of every chain unit in the joint catalogue.

The chain GTF (3 GB) is read once and written as a compact table, so later steps (and a
cloud copy for interactive work) do not need the GTF.

Output (OUT_DIR):
  chain_structures.tsv.gz   chain_id, chrom, strand, n_exons, starts, ends
                            (1-based inclusive exon coordinates, comma-separated, sorted)
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
MATRIX_ROOT = ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
# ============================== CONFIG ======================================
CONFIG = {
    "CHAIN_GTF": MATRIX_ROOT / "catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains.gtf",
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),
}
# ============================================================================

import gzip
import re
import time
from collections import defaultdict


def main(cfg=CONFIG):
    out = cfg["OUT_DIR"]; out.mkdir(parents=True, exist_ok=True)
    pat = re.compile(r'transcript_id "([^"]+)"')
    ex = defaultdict(list)
    meta = {}
    t0 = time.time()
    n = 0
    with open(cfg["CHAIN_GTF"]) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[2] != "exon":
                continue
            m = pat.search(p[8])
            if not m:
                continue
            cid = m.group(1)
            ex[cid].append((int(p[3]), int(p[4])))
            if cid not in meta:
                meta[cid] = (p[0], p[6])
            n += 1
            if n % 5_000_000 == 0:
                print(f"  {n:,} exon lines, {len(ex):,} chains ({time.time() - t0:.0f}s)", flush=True)
    path = out / "chain_structures.tsv.gz"
    with gzip.open(path, "wt", compresslevel=6) as w:
        w.write("chain_id\tchrom\tstrand\tn_exons\tstarts\tends\n")
        for cid, e in ex.items():
            e = sorted(set(e))
            c, s = meta[cid]
            w.write(f"{cid}\t{c}\t{s}\t{len(e)}\t{','.join(str(a) for a, _ in e)}\t{','.join(str(b) for _, b in e)}\n")
    print(f"wrote {path}: {len(ex):,} chains ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
