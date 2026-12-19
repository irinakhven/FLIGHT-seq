"""Per-cell microexon inclusion / skipping UMIs from the all19 atlas, for Figure 4F.

Reads the atlas h5ad directly with h5py, a block of cells at a time (no full load, ~1-2 GB RAM),
and sums for every cell the UMIs of the chains that include each microexon and of the chains that
skip it (arms defined in panel_data/F_microexon_arms.tsv by prep_figure4_data.py).

Writes panel_data/F_microexon_cells.csv.gz: one row per cell x event with any arm UMI
(cell_id, event, inc, skip). Copy it next to make_figure4.py (panel_data/) and re-run the figure.

Usage (on the VM, in any env with numpy, pandas, h5py):  python extract_microexon_cells.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CONFIG = dict(
    h5ad=Path(_release_env.get("FIG4_ATLAS", f"{_FLIGHTSEQ_DATA}/all19_atlas/release/all19_final_atlas.h5ad")),
    arms=Path(_release_env.get("FIG4_TABLES",HERE / "panel_data")) / "F_microexon_arms.tsv",
    out=Path(_release_env.get("FIG4_OUT",HERE / "panel_data")) / "F_microexon_cells.csv.gz",
    matrix=("layers/counts", "X", "raw/X"),   # first that exists is used; must hold raw UMIs
    block=20000,                               # cells per block
)


def names(g):
    """obs / var index of an AnnData group (anndata >= 0.8 layout)."""
    key = g.attrs.get("_index", "_index")
    v = g[key][:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


def main():
    arms = pd.read_csv(CONFIG["arms"], sep="\t")
    with h5py.File(CONFIG["h5ad"], "r") as f:
        cells = names(f["obs"])
        var = names(f["var"])
        mpath = next(p for p in CONFIG["matrix"] if p in f)
        if mpath == "raw/X":
            var = names(f["raw/var"])
        M = f[mpath]
        enc = M.attrs.get("encoding-type", "")
        enc = enc.decode() if isinstance(enc, bytes) else enc
        print(f"matrix: {mpath} ({enc}), {len(cells):,} cells x {len(var):,} chains")
        vidx = {v: i for i, v in enumerate(var)}
        ev_inc, ev_skip, missing = {}, {}, set()
        for r in arms.itertuples():
            ii = [vidx[t] for t in str(r.inc_ids).split(";") if t in vidx]
            ss = [vidx[t] for t in str(r.skip_ids).split(";") if t in vidx]
            missing |= {t for t in str(r.inc_ids).split(";") + str(r.skip_ids).split(";") if t not in vidx}
            ev_inc[r.event], ev_skip[r.event] = ii, ss
        if missing:
            print(f"{len(missing)} arm chains not in the matrix (dropped by atlas QC): their UMIs are not counted")
        cols = sorted({c for v in list(ev_inc.values()) + list(ev_skip.values()) for c in v})
        cpos = {c: j for j, c in enumerate(cols)}
        events = list(arms.event)
        Wi = np.zeros((len(cols), len(events)), np.float32)
        Ws = np.zeros((len(cols), len(events)), np.float32)
        for k, e in enumerate(events):
            for c in ev_inc[e]:
                Wi[cpos[c], k] = 1
            for c in ev_skip[e]:
                Ws[cpos[c], k] = 1
        out = []
        if enc == "csr_matrix":
            indptr = M["indptr"][:]
            colmap = np.full(len(var), -1)
            colmap[cols] = np.arange(len(cols))
            for a in range(0, len(cells), CONFIG["block"]):
                b = min(a + CONFIG["block"], len(cells))
                lo, hi = indptr[a], indptr[b]
                ind, dat = M["indices"][lo:hi], M["data"][lo:hi]
                rowi = np.repeat(np.arange(b - a), np.diff(indptr[a:b + 1]))
                keep = colmap[ind] >= 0
                sub = np.zeros((b - a, len(cols)), np.float32)
                np.add.at(sub, (rowi[keep], colmap[ind[keep]]), dat[keep])
                if a == 0 and not np.allclose(dat[:5000] % 1, 0):
                    raise SystemExit(f"{mpath} holds non-integer values: point CONFIG['matrix'] at raw UMIs")
                I, S = sub @ Wi, sub @ Ws
                rr, kk = np.nonzero((I + S) > 0)
                out.append(pd.DataFrame({"cell_id": cells[a:b][rr], "event": np.array(events)[kk],
                                         "inc": I[rr, kk].astype(int), "skip": S[rr, kk].astype(int)}))
                print(f"  cells {a:,}-{b:,}")
        elif enc == "csc_matrix":
            indptr = M["indptr"][:]
            sub = np.zeros((len(cells), len(cols)), np.float32)
            for j, c in enumerate(cols):
                lo, hi = indptr[c], indptr[c + 1]
                sub[M["indices"][lo:hi], j] = M["data"][lo:hi]
            I, S = sub @ Wi, sub @ Ws
            rr, kk = np.nonzero((I + S) > 0)
            out.append(pd.DataFrame({"cell_id": cells[rr], "event": np.array(events)[kk],
                                     "inc": I[rr, kk].astype(int), "skip": S[rr, kk].astype(int)}))
        else:   # dense
            sub = M[:, cols]
            I, S = sub @ Wi, sub @ Ws
            rr, kk = np.nonzero((I + S) > 0)
            out.append(pd.DataFrame({"cell_id": cells[rr], "event": np.array(events)[kk],
                                     "inc": I[rr, kk].astype(int), "skip": S[rr, kk].astype(int)}))
    res = pd.concat(out, ignore_index=True)
    res.to_csv(CONFIG["out"], index=False)
    print(f"wrote {CONFIG['out']}: {len(res):,} cell x event rows, {res.cell_id.nunique():,} cells, "
          f"{res.event.nunique()} events")


if __name__ == "__main__":
    main()
