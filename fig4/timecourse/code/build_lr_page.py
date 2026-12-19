"""
Payload for the long-read trajectory page (and the gene-panel figures).

Reads
  r_export_lr/<unit>/{obs.csv, umap.csv, unit.json, <results>/*_lineages.csv}
  trajectories/<unit>/<tool>/*_{summary,heat}.json          (lr_trajectories.py)
  results/cells.csv.gz, results/cache/{<S>_gene,<S>_iso}.h5ad (lr_isoform_timecourse.py)
  results/cache/pseudobulk.pkl
  results_noBD166b/units/*                                   (timecourse tests without BD166b)
Writes
  page/lr_payload.json
  trajectories/panel/fig_panel_<GENE>.png|pdf                (fig3-style line plots)

CONFIG-driven; run  python build_lr_page.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import json
import base64

import numpy as np
import pandas as pd
import scipy.sparse as sp

# =============================================================================
# CONFIG
# =============================================================================
ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_7s"
RESULTS_DIR = os.path.join(ROOT, "results")
TESTS_DIR = RESULTS_DIR                                 # the timecourse tests of this run
EXPORT_DIR = os.path.join(ROOT, "r_export_lr")
TRAJ_DIR = os.path.join(ROOT, "trajectories")
OUT = os.path.join(ROOT, "page", "lr_payload.json")

EXCLUDE_SAMPLES = []
EXCLUDE_LABELS = ["Low_quality", "Doublet_like", "Stressed"]
UNITS = ["Photoreceptor_lineage", "Progenitor_glia", "Interneurons"]
TOOLS = ["monocle3", "slingshot", "dpt"]
PANEL_GENES = ["GNB5", "FDX2", "MYL6", "CLTA", "SNAP25", "ZDHHC17"]
LINE_UNITS = ["All_cells", "Photoreceptor_lineage", "Rod_photoreceptors", "Cone_photoreceptors",
              "Photoreceptor_precursors", "Progenitor_glia", "Muller_glia", "Interneurons",
              "Bipolar_cells", "Amacrine_cells"]
PANEL_MAX_ISOFORMS = 6            # isoforms shown per gene (by total count); the rest summed
PANEL_MIN_ISO_COUNT = 30          # total molecules across the kept samples
LINE_MIN_GENE_TOTAL = 20          # gene isoform-sum per sample for a usage point to be drawn

# =============================================================================


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def q16(v):
    lo, hi = float(np.nanmin(v)), float(np.nanmax(v))
    return b64(((v - lo) / (hi - lo) * 32000 - 16000).astype(np.int16))


def _tc():
    import importlib.util
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location("tc", os.path.join(here, "lr_isoform_timecourse.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


TC = _tc()


# ----------------------------------------------------------------- trajectories
def unit_block(u):
    d = os.path.join(EXPORT_DIR, u)
    obs = pd.read_csv(os.path.join(d, "obs.csv"))
    um = pd.read_csv(os.path.join(d, "umap.csv"), index_col=0).loc[obs["cell"]].to_numpy()
    info = json.load(open(os.path.join(d, "unit.json")))
    weeks = sorted(obs.week.unique())
    types = sorted(obs.cell_type.unique())
    batches = sorted(obs.batch.astype(str).unique())
    samples = sorted(obs["sample"].unique(), key=lambda s: TC.SAMPLES[s]["week"])
    U = dict(n_cells=int(len(obs)), weeks=[float(w) for w in weeks], cellTypes=types,
             batches=batches, samples=samples, root_cluster=info.get("root_cluster"),
             scatter=dict(x=q16(um[:, 0]), y=q16(um[:, 1]),
                          week=b64(np.array([weeks.index(w) for w in obs.week], np.uint8)),
                          ct=b64(np.array([types.index(t) for t in obs.cell_type], np.uint8)),
                          batch=b64(np.array([batches.index(str(b)) for b in obs.batch], np.uint8)),
                          sample=b64(np.array([samples.index(s) for s in obs["sample"]], np.uint8))),
             tools={})
    for tool in TOOLS:
        td = os.path.join(TRAJ_DIR, u, tool)
        if not os.path.isdir(td):
            continue
        br = {}
        src = None
        for f in sorted(os.listdir(td)):
            if not f.endswith("_summary.json"):
                continue
            s = json.load(open(os.path.join(td, f)))
            src = s["source"]
            hp = os.path.join(td, f.replace("_summary.json", "_heat.json"))
            heat = json.load(open(hp)) if os.path.exists(hp) else None
            br[s["lineage"]] = dict(
                n_cells=s["n_cells"], rho_cell=s["rho_week_cell"], rho_sample=s["rho_week_sample"],
                rho_dpt=s["rho_vs_dpt"], purity=s["mean_bin_batch_purity"],
                byWeek=[[float(k), v] for k, v in sorted(s["median_rank_by_week"].items(),
                                                         key=lambda kv: float(kv[0]))],
                cellTypes=s["cell_types"], usage_flat=s["usage_top50_gene_flat"],
                usage_bm=s["usage_top50_bestmatch_dominated"], heat=heat)
        lineages = {}
        if tool != "dpt" and src:
            lp = os.path.join(d, src, f"{tool}_lineages.csv")
            if os.path.exists(lp):
                lineages = {r.lineage: r.clusters for r in pd.read_csv(lp).itertuples()}
        order = sorted(br, key=lambda L: int(L[1:]))
        U["tools"][tool] = dict(source=src, lineages=lineages, order=order, branches=br)
    return U


# ----------------------------------------------------------------- gene panel
def panel_umap():
    import anndata as ad
    cells = pd.read_csv(os.path.join(RESULTS_DIR, "cells.csv.gz"), index_col=0)
    cells = cells[~cells["sample"].isin(EXCLUDE_SAMPLES) & ~cells.cell_type.isin(EXCLUDE_LABELS)]
    samples = sorted(cells["sample"].unique(), key=lambda s: TC.SAMPLES[s]["week"])
    types = sorted(cells.cell_type.unique())
    gene_vals = {g: [] for g in PANEL_GENES}
    iso_counts = {g: [] for g in PANEL_GENES}
    iso_names = {}
    meta = None
    order_ids = []
    for s in samples:
        ids = cells.index[cells["sample"] == s]
        order_ids += list(ids)
        G = ad.read_h5ad(os.path.join(RESULTS_DIR, "cache", f"{s}_gene.h5ad"))[ids]
        I = ad.read_h5ad(os.path.join(RESULTS_DIR, "cache", f"{s}_iso.h5ad"))[ids]
        gl = np.asarray(G.X.sum(1)).ravel()
        il = np.asarray(I.X.sum(1)).ravel()
        m = pd.read_csv(TC.sample_paths(s)["iso_meta"], sep="\t", low_memory=False,
                        usecols=["transcript_id", "transcript_name", "associated_gene", "mane_select"])
        m = m.set_index("transcript_id")
        meta = m if meta is None else pd.concat([meta, m[~m.index.isin(meta.index)]])
        for g in PANEL_GENES:
            if g in G.var_names:
                x = np.asarray(G[:, g].X.todense()).ravel()
                gene_vals[g].append(np.log1p(x / np.maximum(gl, 1) * 1e4))
            else:
                gene_vals[g].append(np.zeros(len(ids)))
            tids = m.index[m.associated_gene == g]
            tids = [t for t in tids if t in I.var_names]
            df = pd.DataFrame(np.asarray(I[:, tids].X.todense()), columns=tids, index=ids)
            df["_lib"] = il
            iso_counts[g].append(df)
    cells = cells.loc[order_ids]
    rows = {}
    for g in PANEL_GENES:
        v = np.concatenate(gene_vals[g])
        df = pd.concat(iso_counts[g]).fillna(0)
        lib = df.pop("_lib").to_numpy()
        tot = df.sum(0).sort_values(ascending=False)
        keep = [t for t in tot.index if tot[t] >= PANEL_MIN_ISO_COUNT][:PANEL_MAX_ISOFORMS]
        isos = []
        for t in keep:
            x = np.log1p(df[t].to_numpy() / np.maximum(lib, 1) * 1e4)
            mx = float(x.max()) or 1.0
            isos.append(dict(id=t, name=str(meta.loc[t, "transcript_name"]),
                             mane=int(meta.loc[t, "mane_select"] == 1), total=int(tot[t]),
                             max=round(mx, 3), v=b64(np.round(x / mx * 255).astype(np.uint8))))
        mx = float(v.max()) or 1.0
        rows[g] = dict(max=round(mx, 3), v=b64(np.round(v / mx * 255).astype(np.uint8)),
                       detected=round(float((v > 0).mean()), 3), isoforms=isos,
                       n_isoforms_seen=int((tot > 0).sum()))
    return dict(n=int(len(cells)), samples=samples, cellTypes=types,
                x=q16(cells.umap1.to_numpy()), y=q16(cells.umap2.to_numpy()),
                sample=b64(np.array([samples.index(s) for s in cells["sample"]], np.uint8)),
                ct=b64(np.array([types.index(t) for t in cells.cell_type], np.uint8)),
                genes=rows)


def panel_lines(pb):
    samples = [s for s in pb["ncell"].columns if s not in EXCLUDE_SAMPLES]
    samples = sorted(samples, key=lambda s: TC.SAMPLES[s]["week"])
    meta = pb["meta"]
    out = {g: {} for g in PANEL_GENES}
    for u in LINE_UNITS:
        if u not in pb["gene"]:
            continue
        ok = [s for s in samples if pb["ncell"].loc[u, s] >= TC.MIN_CELLS_PER_PB]
        gc = pb["gene"][u].reindex(ok).fillna(0)
        lib = gc.sum(1)
        ic = pb["iso"][u].reindex(ok).fillna(0)
        tfile = os.path.join(TESTS_DIR, "units", f"{u}_isoform_usage_timecourse.csv.gz")
        gfile = os.path.join(TESTS_DIR, "units", f"{u}_gene_timecourse.csv.gz")
        tt = pd.read_csv(tfile).set_index("transcript_id") if os.path.exists(tfile) else pd.DataFrame()
        gt = pd.read_csv(gfile, index_col=0) if os.path.exists(gfile) else pd.DataFrame()
        for g in PANEL_GENES:
            tids = [t for t in meta.index[meta.associated_gene == g] if t in ic.columns]
            if not tids or g not in gc.columns:
                continue
            sub = ic[tids]
            gsum = sub.sum(1)
            tot = sub.sum(0).sort_values(ascending=False)
            keep = [t for t in tot.index if tot[t] >= PANEL_MIN_ISO_COUNT][:PANEL_MAX_ISOFORMS]
            if not keep:
                continue
            isos = []
            for t in keep:
                use = [round(float(sub.loc[s, t] / gsum[s]), 4) if gsum[s] >= LINE_MIN_GENE_TOTAL else None
                       for s in ok]
                r = dict(id=t, name=str(meta.loc[t, "transcript_name"]),
                         mane=int(meta.loc[t, "mane_select"] == 1), total=int(tot[t]), usage=use,
                         bm=None if pd.isna(meta.loc[t].get("frac_bestmatch_all_samples", np.nan))
                         else round(float(meta.loc[t, "frac_bestmatch_all_samples"]), 2))
                if len(tt) and t in tt.index:
                    x = tt.loc[t]
                    r.update(tested=True, p=float(x.p), fdr=float(x.fdr), tier=str(x.tier),
                             cls=str(x["class"]), delta=round(float(x.delta_usage_w20_w38), 3),
                             loo=bool(x.loo_sign_consistent),
                             struct=None if pd.isna(x.get("struct_replicates", np.nan))
                             else bool(x.struct_replicates))
                else:
                    r.update(tested=False)
                isos.append(r)
            rest = [t for t in tids if t not in keep]
            other = [round(float(sub.loc[s, rest].sum() / gsum[s]), 4) if gsum[s] >= LINE_MIN_GENE_TOTAL
                     else None for s in ok] if rest else None
            cpm = [round(float(np.log2(gc.loc[s, g] / lib[s] * 1e6 + 1)), 3) for s in ok]
            gs = None
            if len(gt) and g in gt.index:
                x = gt.loc[g]
                gs = dict(lfc=round(float(x.log2fc_w20_w38), 3), fdr=float(x.fdr), p=float(x.p))
            out[g][u] = dict(samples=ok, weeks=[TC.SAMPLES[s]["week"] for s in ok],
                             cells=[int(pb["ncell"].loc[u, s]) for s in ok],
                             gene_total=[int(gsum[s]) for s in ok], log2cpm=cpm, gene=gs,
                             isoforms=isos, other=other, n_other=len(rest))
    return out


def fig_panel(lines):
    plt = TC._mpl()
    from matplotlib.backends.backend_pdf import PdfPages
    od = os.path.join(TRAJ_DIR, "panel")
    os.makedirs(od, exist_ok=True)
    pdf = PdfPages(os.path.join(od, "fig_panel_genes.pdf"))
    for g in PANEL_GENES:
        units = [u for u in LINE_UNITS if u in lines[g]]
        if not units:
            continue
        fig, axs = plt.subplots(len(units), 2, figsize=(11, 2.5 * len(units)), squeeze=False,
                                gridspec_kw=dict(width_ratios=[2.4, 1]))
        for r, u in enumerate(units):
            L = lines[g][u]
            w = np.array(L["weeks"], float)
            jit = np.zeros(len(w))
            for x in np.unique(w):
                ix = np.flatnonzero(w == x)
                if len(ix) > 1:
                    jit[ix] = np.linspace(-0.5, 0.5, len(ix))
            xs = w + jit
            o = np.argsort(xs)
            a = axs[r, 0]
            for k, iso in enumerate(L["isoforms"]):
                y = np.array([np.nan if v is None else v for v in iso["usage"]], float)
                lab = iso["name"] + (" (MANE)" if iso["mane"] else "")
                if iso.get("tested"):
                    lab += f"  p={iso['p']:.1g} {iso['tier'] if iso['tier'] != 'ns' else ''}".rstrip()
                if iso.get("bm") is not None and iso["bm"] > 0.5:
                    lab += " †"
                a.plot(xs[o], y[o], "-", color=TC.CAT[k % len(TC.CAT)], lw=1.2, alpha=0.45)
                a.scatter(xs, y, s=28, color=TC.CAT[k % len(TC.CAT)], edgecolors="white",
                          linewidths=0.8, zorder=3, label=lab)
            if L["other"] is not None:
                y = np.array([np.nan if v is None else v for v in L["other"]], float)
                a.scatter(xs, y, s=18, color=TC.GREY, zorder=2, label=f"{L['n_other']} other isoforms (summed)")
            a.set_ylim(-0.03, 1.03)
            a.set_ylabel("usage within gene")
            a.set_title(f"{g} · {u.replace('_', ' ')}", loc="left")
            a.legend(fontsize=6.3, loc="center left", bbox_to_anchor=(1.0, 0.5))
            b = axs[r, 1]
            y = np.array(L["log2cpm"], float)
            b.scatter(xs, y, s=28, color=TC.INK2, edgecolors="white", linewidths=0.8)
            if L["gene"]:
                b.set_title(f"gene: log2FC {L['gene']['lfc']:.2f}, FDR {L['gene']['fdr']:.2f}",
                            fontsize=8, loc="left")
            mid = np.nanmean(y)
            b.set_ylim(mid - 2, mid + 2)
            b.set_ylabel("gene log2 CPM")
            for x in (a, b):
                x.set_xticks(sorted(set(w)))
                x.set_xticklabels([f"w{int(v)}" for v in sorted(set(w))], fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(od, f"fig_panel_{g}.png"), dpi=140)
        pdf.savefig(fig)
        plt.close(fig)
    pdf.close()


def tool_summary():
    rows = []
    for u in UNITS:
        for tool in TOOLS:
            td = os.path.join(TRAJ_DIR, u, tool)
            if not os.path.isdir(td):
                continue
            for f in os.listdir(td):
                if f.endswith("_summary.json"):
                    s = json.load(open(os.path.join(td, f)))
                    rows.append(dict(unit=u, tool=tool, lineage=s["lineage"], n=s["n_cells"],
                                     rho_cell=s["rho_week_cell"], rho_sample=s["rho_week_sample"],
                                     rho_dpt=s["rho_vs_dpt"], purity=s["mean_bin_batch_purity"]))
    return rows


def clean(o):
    """NaN / inf -> null, so the payload is valid JSON for the browser."""
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    pb = pd.read_pickle(os.path.join(RESULTS_DIR, "cache", "pseudobulk.pkl"))
    qc = pd.read_csv(os.path.join(RESULTS_DIR, "qc_per_sample.csv"))
    payload = dict(
        samples=[dict(id=s, week=TC.SAMPLES[s]["week"], batch=TC.SAMPLES[s]["batch"],
                      chem=TC.SAMPLES[s]["chem"],
                      cells=int(qc.set_index("sample").loc[s, "cells"]) if s in set(qc["sample"]) else None,
                      excluded=s in EXCLUDE_SAMPLES,
                      available=s in set(qc["sample"]))
                 for s in sorted(TC.SAMPLES, key=lambda s: TC.SAMPLES[s]["week"])],
        units={u: unit_block(u) for u in UNITS if os.path.isdir(os.path.join(EXPORT_DIR, u))},
        toolSummary=tool_summary(),
        panelGenes=PANEL_GENES)
    print("  units done")
    payload["panel"] = panel_umap()
    print("  panel umap done")
    lines = panel_lines(pb)
    payload["lines"] = lines
    fig_panel(lines)
    print("  panel lines + figures done")
    json.dump(clean(payload), open(OUT, "w"), separators=(",", ":"), allow_nan=False)
    print(f"payload {os.path.getsize(OUT) / 1e6:.2f} MB -> {OUT}")


if __name__ == "__main__":
    main()
