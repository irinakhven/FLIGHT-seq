"""Payload + page for the Harmony comparison (separate artifact from the uncorrected page).

    python build_lr_page_harmony.py      (after lr_trajectories_harmony.py and compare_harmony.py)

Reads
  r_export_lr_harmony/<unit>/...            the Harmony export (+ R results once run)
  trajectories_harmony/<unit>/<tool>/...    its heatmaps
  r_export_lr/<unit>/{obs,umap}.csv         the uncorrected embedding, for the side-by-side
  trajectories_harmony/comparison/comparison.json
Writes
  page/lr_payload_harmony.json
  page/lr_isoform_trajectories_7s_harmony.html   (template + payload + caveats)
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import importlib.util
import json
import os

import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_7s"
EXPORT_UNCORR = os.path.join(ROOT, "r_export_lr")
EXPORT_HARMONY = os.path.join(ROOT, "r_export_lr_harmony")
TRAJ_HARMONY = os.path.join(ROOT, "trajectories_harmony")
COMPARISON = os.path.join(TRAJ_HARMONY, "comparison", "comparison.json")
TEMPLATE = os.path.join(ROOT, "page", "lr_page_template_7s_harmony.html")
PAYLOAD = os.path.join(ROOT, "page", "lr_payload_harmony.json")
OUT = os.path.join(ROOT, "page", "lr_isoform_trajectories_7s_harmony.html")
R_DONE = True                      # True once run_lr_trajectories_harmony.sh has run
TRAJ_UNCORR = os.path.join(ROOT, "trajectories")
# =============================================================================

here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("build_lr_page", os.path.join(here, "build_lr_page.py"))
B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(B)


def q16xy(xy):
    """Both axes on one scale, so the UMAP keeps its aspect ratio."""
    c = (np.nanmax(xy, 0) + np.nanmin(xy, 0)) / 2
    half = float(np.nanmax(np.nanmax(xy, 0) - np.nanmin(xy, 0))) / 2 or 1.0
    q = ((xy - c) / half * 16000).astype(np.int16)
    return B.b64(q[:, 0]), B.b64(q[:, 1])


def rank_u8(pt):
    """Pseudotime as a rank 0..254, 255 = not on the trajectory."""
    out = np.full(len(pt), 255, np.uint8)
    f = np.isfinite(pt)
    r = np.argsort(np.argsort(pt[f])) / max(f.sum() - 1, 1)
    out[f] = np.round(r * 254).astype(np.uint8)
    return B.b64(out)


def compare_block(C):
    units = {}
    for u, cu in C["units"].items():
        runs = {}
        for run, d in (("uncorrected", EXPORT_UNCORR), ("harmony", EXPORT_HARMONY)):
            obs = pd.read_csv(os.path.join(d, u, "obs.csv"))
            um = pd.read_csv(os.path.join(d, u, "umap.csv"), index_col=0).reindex(obs.cell).to_numpy()
            x, y = q16xy(um)
            runs[run] = dict(x=x, y=y, dpt=rank_u8(obs["dpt"].to_numpy(float)),
                             leiden=int(obs["leiden"].nunique()))
            if run == "harmony":
                weeks = sorted(obs.week.unique()); types = sorted(obs.cell_type.unique())
                samples = sorted(obs["sample"].unique(), key=lambda s: B.TC.SAMPLES[s]["week"])
                meta = dict(weeks=[float(w) for w in weeks], cellTypes=types, samples=samples,
                            week=B.b64(np.array([weeks.index(w) for w in obs.week], np.uint8)),
                            ct=B.b64(np.array([types.index(t) for t in obs.cell_type], np.uint8)))
        units[u] = dict(n=cu["n"], mixing=cu["mixing"], tools=cu["tools"], runs=runs, **meta)
    return dict(units=units, examples=C["examples"], matched=C.get("matched", []), config=C["config"])


CAVEATS = [
    "<p><b>Harmony cannot tell batch from age here.</b> Each week is one sample from one organoid batch "
    "(and BD70 alone uses SSIV), so correcting for sample also removes whatever the three ages have in "
    "common that is not shared across samples. A lower ρ with week after Harmony is therefore expected "
    "whether the week signal was biology or batch; it is not by itself evidence either way.</p>",
    "<p><b>The within-sample test is the batch-free one.</b> It asks, inside each sample separately, whether "
    "the branch's top isoforms move in the same direction along pseudotime as they do across the whole "
    "branch. Nothing in that comparison crosses a sample boundary, so batch cannot produce it. The "
    "chance level comes from shuffling pseudotime within each sample (20 shuffles). With 8 bins per "
    "sample, |ρ| ≥ 0.3 is a lenient bar for one sample; asking for it in every sample with enough reads is "
    "what makes it strict.</p>",
    "<p><b>What Harmony was given.</b> The unit's own PCA (2,000 HVGs, 30 PCs), corrected by sample with "
    "harmonypy; neighbours, UMAP, leiden, DPT and the PCA handed to R all use the corrected PCs. The counts, "
    "isoforms and cells are the same as on the uncorrected page, so every heatmap row is directly comparable. "
    "Cell-type labels come from the pooled clustering, which already used Harmony, and are unchanged.</p>",
    "<p><b>Samples:</b> BD174a (w20), BD70 (w28), BD176c (w38). Left out: BD67, BD166b (outlier) and BD178b "
    "(+2.5% PEG). Descriptive: three samples cannot give statistical power for the time effect.</p>",
]
CAVEATS_R = [
    "<p><b>Which R runs are shown.</b> Slingshot and Monocle3 both run on the exported Harmony PCA and UMAP "
    "(results/). The from-scratch run with --harmony was also done, but only Slingshot uses the corrected PCs "
    "there: Monocle3 from scratch builds its own PCA and UMAP (preprocess_cds, reduce_dimension) and never sees "
    "Harmony, so its photoreceptor branches came out identical to the uncorrected ones. It is not used here.</p>",
    "<p><b>Branch names change between runs.</b> L1, L2 ... are numbered by each fit, so the same biology can "
    "carry a different label: the Slingshot cone branch is L2 uncorrected and L3 after Harmony. The matched "
    "table pairs them by cell-type make-up.</p>",
]
CAVEATS_PENDING = [
    "<p><b>Slingshot and Monocle3 on the Harmony embedding are not in yet.</b> They need R on the VM "
    "(run_lr_trajectories_harmony.sh). Until then this page shows DPT for the Harmony run; the uncorrected "
    "Slingshot and Monocle3 branches appear in the comparison table for reference.</p>",
]


def main():
    B.TRAJ_DIR = TRAJ_UNCORR
    tool_uncorr = B.tool_summary()
    B.EXPORT_DIR = EXPORT_HARMONY
    B.TRAJ_DIR = TRAJ_HARMONY
    C = json.load(open(COMPARISON))
    qc = pd.read_csv(os.path.join(B.RESULTS_DIR, "qc_per_sample.csv")).set_index("sample")
    used = [s for s in B.TC.SAMPLES if s in qc.index]
    payload = dict(
        samples=[dict(id=s, week=B.TC.SAMPLES[s]["week"], batch=B.TC.SAMPLES[s]["batch"],
                      chem=B.TC.SAMPLES[s]["chem"], cells=int(qc.loc[s, "cells"]), excluded=False,
                      available=True) for s in sorted(used, key=lambda s: B.TC.SAMPLES[s]["week"])],
        units={u: B.unit_block(u) for u in B.UNITS if os.path.isdir(os.path.join(EXPORT_HARMONY, u))},
        toolSummary=B.tool_summary(),
        toolSummaryUncorrected=tool_uncorr,
        compare=compare_block(C),
        rDone=R_DONE)
    os.makedirs(os.path.dirname(PAYLOAD), exist_ok=True)
    json.dump(B.clean(payload), open(PAYLOAD, "w"), separators=(",", ":"), allow_nan=False)
    print(f"payload {os.path.getsize(PAYLOAD) / 1e6:.2f} MB -> {PAYLOAD}")
    t = open(TEMPLATE).read()
    p = open(PAYLOAD).read().replace("</", "<\\/")
    cav = CAVEATS + (CAVEATS_R if R_DONE else CAVEATS_PENDING)
    inject = "<script>window.__CAVEATS__ = " + json.dumps(cav).replace("</", "<\\/") + ";</script>\n"
    t = t.replace('<script id="payload"', inject + '<script id="payload"', 1)
    open(OUT, "w").write(t.replace("__PAYLOAD__", p))
    print(f"-> {OUT} ({os.path.getsize(OUT) / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
