
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import ast
import json
from pathlib import Path
from uuid import uuid4


REFERENCE = Path(f"{_FLIGHTSEQ_DATA}/assignment_mode_atlas_comparison.ipynb")
OUTPUT = Path(f"{_FLIGHTSEQ_DATA}/assignment_mode_comparison/assignment_mode_atlas_comparison_with_native_fc063.ipynb")


def lines(text):
    return text.splitlines(keepends=True)


def md(text):
    return {
        "cell_type": "markdown",
        "id": uuid4().hex[:8],
        "metadata": {},
        "source": lines(text.strip() + "\n"),
    }


def code(text):
    src = text.strip() + "\n"
    ast.parse(src)
    return {
        "cell_type": "code",
        "execution_count": None,
        "id": uuid4().hex[:8],
        "metadata": {},
        "outputs": [],
        "source": lines(src),
    }


with REFERENCE.open() as fh:
    nb = json.load(fh)

nb["cells"][0]["source"] = lines(
    f"""# Assignment-mode atlas comparison, plus standalone FlightCollapse 0.6.3 native analysis

This notebook retains the attached four-layer, cell-matched comparison and adds a separate analysis of
the **FlightCollapse 0.6.3 native stage-filtered matrix**. The native matrix contains FlightCollapse
models only (no GENCODE isoform rows added) and a different, initially unfiltered barcode universe.

The native cohort is therefore **not inserted as a fifth cell-matched layer**. It receives the same
QC, feature filtering, embedding, clustering, sample-mixing diagnostics, and marker workflow in Part II;
only aggregate context is shown beside the four atlas layers. Direct ARI, cell-level UMI retention,
cluster crosstabs, and marker-retention comparisons remain restricted to matrices sharing identical cells.

Part I is the original assignment-method counterpart of `gencode_vs_hybrid_atlas_comparison.ipynb`.
It compares four isoform layers on the same 31,583 atlas cells:

1. **GENCODE + bestmatch** — the established GENCODE v49 atlas.
2. **GENCODE strict** — pass 1 only: exact snapped intron chain, plus the existing monoexon rule.
3. **Hybrid-chain + bestmatch** — the pooled GENCODE + FlightCollapse splice-chain catalogue.
4. **Hybrid-chain strict** — the identical hybrid-chain catalogue with no recovery tier.

The two strict matrices must be counted from the BAMs; build them with:

```bash
bash {_FLIGHTSEQ_ROOT}/00_preprocessing/05_hybrid_splice_chain_matrix/run_strict_assignment_comparison.sh all
```

The original 13-sample chain run is complete. The established comparison atlas is `n12_b05eb43a`:
BD14 was counted in the pooled matrix but is not among its 31,583 cells, so strict comparison counting
is intentionally restricted to the 12 atlas samples.
"""
)

for cell in nb["cells"]:
    if cell["cell_type"] == "code":
        cell["execution_count"] = None
        cell["outputs"] = []
        cell.setdefault("id", uuid4().hex[:8])

nb["cells"].extend([
    md("""
---

# Part II · Standalone FlightCollapse 0.6.3 native matrix

This part uses the matrix that actually exists in the requested folder:
`organoids_pooled.3endfilt.stagefilt_umi_corrected_isoform_matrix.mtx`.
Its companion `cells`, `isoforms`, and `isoform_metadata` files are used directly. Cell IDs encode the
sample as `<sample>:<barcode>`, and `samples.tsv` supplies age, stage, batch, and condition.

The matrix starts with all 2,284,292 barcodes. The only pre-QC operations are input validation and QC
metric calculation. Embedding, clustering, markers, and cohort summaries are created only after cell and
feature filtering. The loader streams the Matrix Market file twice instead of materialising the full
116-million-entry matrix in memory.
"""),
    md("""
## 14 · Native-matrix configuration and preflight

The cell thresholds reproduce the established `gencode_as` isoform QC defaults. Metrics are calculated
on the unfiltered matrix, as in `sclr`: raw UMI counts must be strictly between 500 and 50,000 and raw
detected isoforms strictly between 200 and 10,000. FlightCollapse models must be detected in at least 20
raw barcodes for the initial pass and, after cell QC, in at least 20 cells of at least one sample. Change
the values here if a different QC policy is intended; the cache tag changes automatically.
"""),
    code(fr'''
import hashlib
import time
from sklearn.neighbors import NearestNeighbors

NATIVE_DIR = Path(
    "{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063/pooled/"
    "flightcollapse_063_dedup_no3p_3endfilt_stagefilt"
)
NATIVE_FILES = {{
    "mtx": NATIVE_DIR / "organoids_pooled.3endfilt.stagefilt_umi_corrected_isoform_matrix.mtx",
    "cells": NATIVE_DIR / "organoids_pooled.3endfilt.stagefilt_cells.txt",
    "isoforms": NATIVE_DIR / "organoids_pooled.3endfilt.stagefilt_isoforms.txt",
    "iso_meta": NATIVE_DIR / "organoids_pooled.3endfilt.stagefilt_isoform_metadata.txt",
    "summary": NATIVE_DIR / "organoids_pooled.3endfilt.stagefilt.summary.md",
    "samples": Path("{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063/samples.tsv"),
}}
NATIVE_QC = {{
    "MIN_COUNTS": 500,
    "MAX_COUNTS": 50_000,
    "MIN_FEATURES": 200,
    "MAX_FEATURES": 10_000,
    "MIN_RAW_CELLS_PER_ISOFORM": 20,
    "MIN_QC_CELLS_PER_ISOFORM_SAMPLE": 20,
    "N_HVG_ISO": 5_000,
    "N_PCS": 40,
    "N_NEIGHBORS": 20,
    "UMAP_MIN_DIST": 0.3,
    "LEIDEN_RES": 0.8,
    "INTEGRATION": "harmony",
    "SEED": 0,
    "CHUNK": 5_000_000,
}}
REBUILD_NATIVE = False
RUN_NATIVE_MARKERS = True
NATIVE_WILCOXON = False

def mtx_header(path):
    with Path(path).open() as fh:
        for n_header, line in enumerate(fh, start=1):
            if not line.startswith("%"):
                dims = tuple(int(x) for x in line.split())
                return dims, n_header
    raise ValueError(f"no Matrix Market dimensions found in {{path}}")

missing_native = [str(p) for p in NATIVE_FILES.values() if not p.is_file()]
if missing_native:
    raise FileNotFoundError("Missing native inputs:\n  " + "\n  ".join(missing_native))

NATIVE_DIMS, NATIVE_HEADER_LINES = mtx_header(NATIVE_FILES["mtx"])
native_sig = {{
    "files": {{k: [str(p), p.stat().st_size, p.stat().st_mtime_ns]
              for k, p in NATIVE_FILES.items() if k not in {{"summary"}}}},
    "qc": NATIVE_QC,
}}
NATIVE_TAG = hashlib.sha1(json.dumps(native_sig, sort_keys=True).encode()).hexdigest()[:10]
NATIVE_OUT = FC_DIR / "native_fc063_stagefilt_standalone" / NATIVE_TAG
NATIVE_TAB = NATIVE_OUT / "tables"
NATIVE_FIG = NATIVE_OUT / "figures"
for p in (NATIVE_OUT, NATIVE_TAB, NATIVE_FIG):
    p.mkdir(parents=True, exist_ok=True)

def count_file_lines(path):
    with Path(path).open() as fh:
        return sum(1 for _ in fh)

def cell_prefix_counts(path):
    out = {{}}
    with Path(path).open() as fh:
        for line in fh:
            sample = line.rstrip("\n").split(":", 1)[0]
            out[sample] = out.get(sample, 0) + 1
    return pd.Series(out, name="raw_barcodes", dtype="int64").sort_index()

n_cells_file = count_file_lines(NATIVE_FILES["cells"])
n_iso_file = count_file_lines(NATIVE_FILES["isoforms"])
if NATIVE_DIMS[:2] != (n_cells_file, n_iso_file):
    raise RuntimeError(
        f"matrix dimensions {{NATIVE_DIMS[:2]}} do not match "
        f"{{n_cells_file:,}} cell IDs and {{n_iso_file:,}} isoform IDs"
    )

NATIVE_SAMPLE_META = pd.read_csv(NATIVE_FILES["samples"], sep="\t", low_memory=False)
NATIVE_SAMPLE_META = NATIVE_SAMPLE_META.set_index("sample", drop=False)
NATIVE_RAW_SAMPLE_COUNTS = cell_prefix_counts(NATIVE_FILES["cells"])
unknown_samples = NATIVE_RAW_SAMPLE_COUNTS.index.difference(NATIVE_SAMPLE_META.index)
if len(unknown_samples):
    raise RuntimeError(f"cell file has samples absent from samples.tsv: {{list(unknown_samples)}}")

NATIVE_ISO_META = pd.read_csv(NATIVE_FILES["iso_meta"], sep="\t", low_memory=False)
NATIVE_ISO_IDS = pd.read_csv(NATIVE_FILES["isoforms"], header=None, sep="\t", dtype=str)[0]
if len(NATIVE_ISO_META) != n_iso_file or NATIVE_ISO_META["isoform"].duplicated().any():
    raise RuntimeError("native isoform metadata is not one-to-one with the isoform list")
if set(NATIVE_ISO_META["isoform"]) != set(NATIVE_ISO_IDS):
    raise RuntimeError("native isoform metadata IDs differ from the matrix isoform list")

preflight = pd.DataFrame({{
    "path": {{k: str(v) for k, v in NATIVE_FILES.items()}},
    "size_GB": {{k: v.stat().st_size / 1e9 for k, v in NATIVE_FILES.items()}},
}})
display(preflight.round(3))
display(
    NATIVE_SAMPLE_META.loc[NATIVE_RAW_SAMPLE_COUNTS.index,
                           ["sample", "age_week", "stage", "organoid_batch", "condition"]]
    .join(NATIVE_RAW_SAMPLE_COUNTS)
)
display(
    NATIVE_ISO_META.groupby("category", sort=False).head(3)[
        ["isoform", "gene_id", "gene_name", "category", "associated_transcript", "n_exons", "length"]
    ].head(40)
)
print(f"matrix: {{NATIVE_DIMS[0]:,}} raw barcodes x {{NATIVE_DIMS[1]:,}} native models; "
      f"{{NATIVE_DIMS[2]:,}} nonzero entries")
print("samples encoded in cells.txt:", ", ".join(NATIVE_RAW_SAMPLE_COUNTS.index))
print("cache/output ->", NATIVE_OUT)
'''),
    md("""
## 15 · Stream QC, construct the filtered matrix, then embed

Pass 1 calculates per-barcode counts/detected isoforms and per-model detection without retaining the
matrix. Pass 2 retains only QC-passing barcodes and initially eligible models. The final model filter is
then calculated within QC-passing cells, per sample. The resulting AnnData is the first object used for
biological analysis, and is cached together with the raw QC vectors and audit tables.
"""),
    code(r'''
def stream_native_chunks(path, skiprows, chunk_size):
    yield from pd.read_csv(
        path, sep=" ", header=None, skiprows=skiprows, names=["r", "c", "v"],
        dtype={"r": np.int64, "c": np.int32, "v": np.int32}, chunksize=chunk_size,
    )

def compute_native_qc_stats():
    stats_path = NATIVE_OUT / "native_raw_qc_stats.npz"
    if stats_path.exists() and not REBUILD_NATIVE:
        z = np.load(stats_path)
        return z["cell_umis"], z["cell_niso"], z["iso_ncell"]
    n_cells, n_iso, _ = NATIVE_DIMS
    cell_umis = np.zeros(n_cells, dtype=np.int64)
    cell_niso = np.zeros(n_cells, dtype=np.int32)
    iso_ncell = np.zeros(n_iso, dtype=np.int32)
    seen, t0 = 0, time.time()
    for d in stream_native_chunks(NATIVE_FILES["mtx"], NATIVE_HEADER_LINES, NATIVE_QC["CHUNK"]):
        r = d["r"].to_numpy() - 1
        c = d["c"].to_numpy() - 1
        v = d["v"].to_numpy()
        cell_umis += np.bincount(r, weights=v, minlength=n_cells).astype(np.int64)
        cell_niso += np.bincount(r, minlength=n_cells).astype(np.int32)
        iso_ncell += np.bincount(c, minlength=n_iso).astype(np.int32)
        seen += len(d)
        print(f"pass 1: {seen:,}/{NATIVE_DIMS[2]:,} entries ({time.time() - t0:.0f}s)", flush=True)
    if seen != NATIVE_DIMS[2]:
        raise RuntimeError(f"read {seen:,} entries, expected {NATIVE_DIMS[2]:,}")
    np.savez_compressed(stats_path, cell_umis=cell_umis, cell_niso=cell_niso, iso_ncell=iso_ncell)
    return cell_umis, cell_niso, iso_ncell

def selected_cell_ids(mask):
    ids = []
    with NATIVE_FILES["cells"].open() as fh:
        for i, line in enumerate(fh):
            if mask[i]:
                ids.append(line.rstrip("\n"))
    return np.asarray(ids, dtype=str)

def build_native_qc_matrix(cell_keep, feature_pre):
    n_cells, n_iso, _ = NATIVE_DIMS
    rowmap = np.full(n_cells, -1, dtype=np.int32)
    rowmap[np.flatnonzero(cell_keep)] = np.arange(cell_keep.sum(), dtype=np.int32)
    colmap = np.full(n_iso, -1, dtype=np.int32)
    colmap[np.flatnonzero(feature_pre)] = np.arange(feature_pre.sum(), dtype=np.int32)
    rr, cc, vv = [], [], []
    seen, kept, t0 = 0, 0, time.time()
    for d in stream_native_chunks(NATIVE_FILES["mtx"], NATIVE_HEADER_LINES, NATIVE_QC["CHUNK"]):
        r = rowmap[d["r"].to_numpy() - 1]
        c = colmap[d["c"].to_numpy() - 1]
        k = (r >= 0) & (c >= 0)
        rr.append(r[k]); cc.append(c[k]); vv.append(d["v"].to_numpy(dtype=np.float32)[k])
        seen += len(d); kept += int(k.sum())
        print(f"pass 2: {seen:,}/{NATIVE_DIMS[2]:,} entries; {kept:,} retained "
              f"({time.time() - t0:.0f}s)", flush=True)
    X = sparse.csr_matrix(
        (np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
        shape=(int(cell_keep.sum()), int(feature_pre.sum())), dtype=np.float32,
    )
    X.sum_duplicates(); X.eliminate_zeros()
    return X

def native_obs(cell_ids, cell_umis, cell_niso, cell_keep):
    obs = pd.DataFrame(index=pd.Index(cell_ids, name="cell_id"))
    split = obs.index.to_series().str.split(":", n=1, expand=True)
    obs["sample"] = split[0].to_numpy()
    obs["barcode"] = split[1].to_numpy()
    obs["total_counts_raw"] = cell_umis[cell_keep]
    obs["n_isoforms_raw"] = cell_niso[cell_keep]
    sm = NATIVE_SAMPLE_META.reindex(obs["sample"].to_numpy())
    obs["week"] = pd.to_numeric(sm["age_week"], errors="coerce").to_numpy()
    obs["week_true"] = obs["week"].to_numpy()
    obs["group"] = sm["stage"].astype(str).to_numpy()
    obs["batch"] = sm["organoid_batch"].astype(str).to_numpy()
    obs["chemistry"] = sm["condition"].astype(str).to_numpy()
    obs["cell_type"] = "unannotated"  # no gene layer or transferred labels were supplied
    return obs

def native_var(all_iso_ids, feature_pre, feature_keep):
    ids_pre = pd.Index(all_iso_ids[feature_pre].astype(str))
    meta = NATIVE_ISO_META.set_index("isoform").reindex(ids_pre)
    meta = meta.iloc[np.flatnonzero(feature_keep)].copy()
    model_suffix = meta.index.to_series().str.split("|", n=1).str[-1]
    gene = meta["gene_name"].fillna(meta["gene_id"])
    # Intergenic mono-exon models have neither a reference gene name nor gene ID.
    # Keep each as its own locus rather than collapsing every such model into "nan".
    missing_gene = gene.isna() | gene.astype(str).str.strip().isin({"", "nan", "None"})
    gene = gene.astype(object)
    gene.loc[missing_gene] = "novel_locus:" + meta.index.to_series().loc[missing_gene].astype(str)
    gene = gene.astype(str)
    meta["transcript_name"] = gene + "|" + model_suffix.to_numpy()
    meta["associated_gene"] = gene
    meta["transcript_type"] = meta["category"].astype(str)
    return meta

def load_or_build_native():
    h5ad = NATIVE_OUT / "native_fc063_stagefilt_qc_atlas.h5ad"
    by_sample_path = NATIVE_TAB / "cell_qc_by_sample.tsv"
    if h5ad.exists() and by_sample_path.exists() and not REBUILD_NATIVE:
        return ad.read_h5ad(h5ad), pd.read_csv(by_sample_path, sep="\t", index_col=0)

    cell_umis, cell_niso, iso_ncell = compute_native_qc_stats()
    q = NATIVE_QC
    cell_keep = (
        (cell_umis > q["MIN_COUNTS"]) & (cell_umis < q["MAX_COUNTS"]) &
        (cell_niso > q["MIN_FEATURES"]) & (cell_niso < q["MAX_FEATURES"])
    )
    feature_pre = iso_ncell >= q["MIN_RAW_CELLS_PER_ISOFORM"]
    if cell_keep.sum() < 50:
        raise RuntimeError(f"only {int(cell_keep.sum())} cells pass native cell QC")
    cell_ids = selected_cell_ids(cell_keep)
    obs = native_obs(cell_ids, cell_umis, cell_niso, cell_keep)
    X = build_native_qc_matrix(cell_keep, feature_pre)

    # Match the atlas feature rule: >=20 QC cells overall and in >=1 sample.
    overall = np.asarray((X > 0).sum(0)).ravel()
    sample_any = np.zeros(X.shape[1], dtype=bool)
    for sample in pd.unique(obs["sample"]):
        rows = obs["sample"].to_numpy() == sample
        sample_any |= np.asarray((X[rows] > 0).sum(0)).ravel() >= q["MIN_QC_CELLS_PER_ISOFORM_SAMPLE"]
    feature_keep = (overall >= q["MIN_QC_CELLS_PER_ISOFORM_SAMPLE"]) & sample_any
    X = X[:, np.flatnonzero(feature_keep)].tocsr()
    var = native_var(NATIVE_ISO_IDS.to_numpy(), feature_pre, feature_keep)
    if X.shape[1] != len(var):
        raise RuntimeError("filtered matrix and native metadata disagree")
    obs["total_counts_retained"] = np.asarray(X.sum(1)).ravel()
    obs["n_isoforms_retained"] = np.diff(X.indptr)

    native = ad.AnnData(X=X, obs=obs, var=var)
    embed_cfg = {
        "N_PCS": q["N_PCS"], "N_NEIGHBORS": q["N_NEIGHBORS"],
        "UMAP_MIN_DIST": q["UMAP_MIN_DIST"], "LEIDEN_RES": q["LEIDEN_RES"],
        "INTEGRATION": q["INTEGRATION"], "SEED": q["SEED"],
    }
    native = ac._embed(native, min(q["N_HVG_ISO"], native.n_vars - 1), embed_cfg,
                       "native FlightCollapse 0.6.3")
    native.uns["atlas"] = {
        "tag": f"native_fc063_{NATIVE_TAG}", "catalogue": "FlightCollapse 0.6.3 native stage-filtered",
        "samples": sorted(pd.unique(native.obs["sample"])),
        "config_json": json.dumps(NATIVE_QC, sort_keys=True),
        "cell_universe": "independent; not cell-matched to Part I",
    }
    native.uns["source_files"] = {k: str(v) for k, v in NATIVE_FILES.items()}
    core._sanitize_for_h5ad(native)
    core.atomic_write_h5ad(native, h5ad)

    raw_sample = NATIVE_RAW_SAMPLE_COUNTS.rename("raw_barcodes")
    passed = native.obs["sample"].value_counts().rename("qc_cells")
    by_sample = pd.concat([raw_sample, passed], axis=1).fillna(0).astype(int)
    by_sample["retained_fraction"] = by_sample["qc_cells"] / by_sample["raw_barcodes"]
    by_sample = by_sample.join(NATIVE_SAMPLE_META[["age_week", "stage", "organoid_batch", "condition"]])
    by_sample.to_csv(by_sample_path, sep="\t")
    native.obs[["sample", "barcode", "total_counts_raw", "n_isoforms_raw",
                "total_counts_retained", "n_isoforms_retained"]].to_csv(
                    NATIVE_TAB / "qc_passing_cells.tsv.gz", sep="\t")
    return native, by_sample

NATIVE, NATIVE_QC_BY_SAMPLE = load_or_build_native()
print(NATIVE)
display(NATIVE_QC_BY_SAMPLE)
print("native samples after QC:", ", ".join(sorted(NATIVE.obs["sample"].unique())))
print("native QC atlas ->", NATIVE_OUT / "native_fc063_stagefilt_qc_atlas.h5ad")
'''),
    md("""
## 16 · Cell-QC audit

These are QC diagnostics, not pre-QC biological results. Dashed lines show the configured cell thresholds;
the sample table reports retention before any embedding or clustering is interpreted.
"""),
    code(r'''
z = np.load(NATIVE_OUT / "native_raw_qc_stats.npz")
raw_counts, raw_features = z["cell_umis"], z["cell_niso"]
q = NATIVE_QC

fig, axes = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
axes[0].hist(np.log10(raw_counts[raw_counts > 0]), bins=100, color="#9aa3ab")
for x in (q["MIN_COUNTS"], q["MAX_COUNTS"]):
    axes[0].axvline(np.log10(x), color="#d24a43", ls="--", lw=1)
axes[0].set(xlabel="log10 raw isoform UMIs", ylabel="barcodes", title="All raw barcodes")
axes[1].hist(np.log10(raw_features[raw_features > 0]), bins=100, color="#9aa3ab")
for x in (q["MIN_FEATURES"], q["MAX_FEATURES"]):
    axes[1].axvline(np.log10(x), color="#d24a43", ls="--", lw=1)
axes[1].set(xlabel="log10 raw detected isoforms", ylabel="barcodes", title="All raw barcodes")
order = NATIVE_QC_BY_SAMPLE.sort_values(["age_week", "raw_barcodes"]).index
axes[2].barh(order, NATIVE_QC_BY_SAMPLE.loc[order, "retained_fraction"], color="#2a78d6")
axes[2].set(xlabel="fraction of raw barcodes passing QC", xlim=(0, 1), title="Cell retention by sample")
save(fig, "native_fc063_cell_qc_audit")
fig.savefig(NATIVE_FIG / "cell_qc_audit.pdf", bbox_inches="tight", dpi=250)
plt.show()

QC_AUDIT = pd.Series({
    "raw_barcodes": len(raw_counts),
    "raw_barcodes_with_UMIs": int((raw_counts > 0).sum()),
    "qc_cells": NATIVE.n_obs,
    "qc_cell_fraction": NATIVE.n_obs / len(raw_counts),
    "raw_models": NATIVE_DIMS[1],
    "qc_models": NATIVE.n_vars,
    "median_raw_UMIs_qc_cell": float(NATIVE.obs["total_counts_raw"].median()),
    "median_retained_UMIs_qc_cell": float(NATIVE.obs["total_counts_retained"].median()),
    "median_retained_isoforms_qc_cell": float(NATIVE.obs["n_isoforms_retained"].median()),
}, name="value")
display(QC_AUDIT.to_frame())
QC_AUDIT.to_csv(NATIVE_TAB / "cell_qc_summary.tsv", sep="\t", header=True)
'''),
    md("""
## 17 · Native feature and cohort summary

This describes the independent QC-passing native cohort. The context table includes Part I only when
those cells have been run in the same kernel. Its `comparison_scope` column is the guardrail: native
values are descriptive context, not paired deltas.
"""),
    code(r'''
native_counts = counts(NATIVE)
native_per_gene = NATIVE.var["associated_gene"].astype(str).value_counts()
NATIVE_FEATURE_SUMMARY = pd.Series({
    "cells": NATIVE.n_obs,
    "samples": NATIVE.obs["sample"].nunique(),
    "isoforms": NATIVE.n_vars,
    "genes": NATIVE.var["associated_gene"].astype(str).nunique(),
    "genes_with_>=2_isoforms": int((native_per_gene >= 2).sum()),
    "HVG_isoforms": int(NATIVE.var["highly_variable"].astype(bool).sum()),
    "median_UMIs_per_cell": float(np.median(np.asarray(native_counts.sum(1)).ravel())),
    "median_isoforms_per_cell": float(np.median(np.diff(native_counts.indptr))),
}, name="native_fc063")
display(NATIVE_FEATURE_SUMMARY.to_frame())
NATIVE_FEATURE_SUMMARY.to_csv(NATIVE_TAB / "feature_summary.tsv", sep="\t", header=True)

category_summary = (
    NATIVE.var.groupby("category", observed=True)
    .agg(models=("category", "size"), genes=("associated_gene", "nunique"))
    .sort_values("models", ascending=False)
)
category_summary["model_fraction"] = category_summary["models"] / NATIVE.n_vars
display(category_summary)
category_summary.to_csv(NATIVE_TAB / "feature_categories.tsv", sep="\t")

context_rows = []
if "ATL" in globals():
    for key, a in ATL.items():
        X = counts(a)
        context_rows.append({
            "layer": key, "cells": a.n_obs, "samples": a.obs["sample"].nunique(),
            "isoforms": a.n_vars, "median_UMIs_per_cell": float(np.median(np.asarray(X.sum(1)).ravel())),
            "comparison_scope": "paired: identical Part I atlas cells",
        })
context_rows.append({
    "layer": "native_fc063_stagefilt", "cells": NATIVE.n_obs,
    "samples": NATIVE.obs["sample"].nunique(), "isoforms": NATIVE.n_vars,
    "median_UMIs_per_cell": float(np.median(np.asarray(native_counts.sum(1)).ravel())),
    "comparison_scope": "standalone: independent QC-passing cells",
})
COHORT_CONTEXT = pd.DataFrame(context_rows).set_index("layer")
display(COHORT_CONTEXT)
COHORT_CONTEXT.to_csv(NATIVE_TAB / "cohort_context_not_paired.tsv", sep="\t")
'''),
    md("""
## 18 · Native embeddings and sample/stage composition

The same HVG count, PCA, Harmony-by-sample, neighbour, UMAP, and Leiden settings as Part I are used.
There are no cell-type labels in the supplied native folder, so the available views are stage, sample,
and unsupervised cluster. Cell-type-dependent panels are intentionally not fabricated.
"""),
    code(r'''
native_sample_info = (
    NATIVE.obs[["sample", "week", "week_true", "group"]]
    .drop_duplicates("sample").sort_values(["week", "sample"]).set_index("sample")
)
native_sample_order = native_sample_info.index.astype(str).tolist()
native_sample_palette = {
    sample: to_hex(plt.colormaps["turbo"](position))
    for sample, position in zip(native_sample_order, np.linspace(0.03, 0.93, len(native_sample_order)))
}
native_stage_order = [x for x in ("early", "intermediate", "adult") if x in set(NATIVE.obs["group"])]
native_stage_palette = {"early": "#6554c0", "intermediate": "#2a78d6", "adult": "#e76f51"}
native_cluster_palette, native_cluster_order = apl.cluster_palette(NATIVE.obs["leiden_integrated"])

fig, axes = plt.subplots(2, 3, figsize=(14, 8.5), constrained_layout=True)
for row, emb in enumerate(("unintegrated", "integrated")):
    xy = apl.coords(NATIVE, emb)
    apl.scatter_categories(axes[row, 0], xy, NATIVE.obs["group"], native_stage_palette,
                           native_stage_order, f"{emb} · stage")
    apl.scatter_categories(axes[row, 1], xy, NATIVE.obs["sample"], native_sample_palette,
                           native_sample_order, f"{emb} · sample", legend=False)
    lab = NATIVE.obs[f"leiden_{emb}"].astype(str)
    pal, order = apl.cluster_palette(lab)
    apl.scatter_categories(axes[row, 2], xy, lab, pal, order, f"{emb} · Leiden", legend_cols=2)
fig.suptitle("FlightCollapse 0.6.3 native matrix · QC-passing cells only", fontsize=14)
fig.savefig(NATIVE_FIG / "native_embeddings.pdf", bbox_inches="tight", dpi=250)
plt.show()

for by in ("sample", "group"):
    fig = apl.plot_cluster_composition(NATIVE, "integrated", by=by)
    fig.axes[0].set_title(f"Native FC0.6.3 cluster composition by {by}", loc="left")
    fig.savefig(NATIVE_FIG / f"cluster_composition_by_{by}.pdf", bbox_inches="tight", dpi=250)
    plt.show()
'''),
    md("""
## 19 · Native cluster definitions, mixing diagnostics, and markers

Cluster markers use the same effect-size, detection, cross-sample consistency, and optional Wilcoxon
rules as Part I. `cell_type` is unavailable, so the exported cluster table omits the placeholder
cell-type columns. Diagnostics report sample mixing, developmental-stage separation, and library-depth
association; they do not report cell-type purity or cell-type silhouette.
"""),
    code(r'''
NATIVE_LAB = NATIVE.obs["leiden_integrated"].astype(str).to_numpy()
native_gX, _, native_ginv = cmp.gene_lognorm_from_isoforms(NATIVE)
NATIVE_CLUSTER_TABLE, NATIVE_STATS = cmp.cluster_table(
    NATIVE, NATIVE_LAB, cmp.lognorm(NATIVE), CFG, native_gX, native_ginv
)
NATIVE_CLUSTER_TABLE = NATIVE_CLUSTER_TABLE.drop(
    columns=[c for c in ("majority_cell_type", "cell_type_purity") if c in NATIVE_CLUSTER_TABLE],
)
display(NATIVE_CLUSTER_TABLE)
NATIVE_CLUSTER_TABLE.to_csv(NATIVE_TAB / "cluster_table.tsv", sep="\t", index=False)

def standalone_knn_sample_entropy(a, k=20):
    R = np.asarray(a.obsm["X_pca_harmony"])
    idx = NearestNeighbors(n_neighbors=k + 1).fit(R).kneighbors(R, return_distance=False)[:, 1:]
    sample = a.obs["sample"].astype(str).to_numpy()
    codes, cats = pd.factorize(sample)
    cnt = np.zeros((len(sample), len(cats)), dtype=np.float32)
    np.add.at(cnt, (np.repeat(np.arange(len(sample)), k), codes[idx].ravel()), 1)
    p = cnt / k
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -(np.where(p > 0, p * np.log(p), 0)).sum(1)
    pg = np.bincount(codes) / len(sample)
    Hg = -(pg * np.log(pg)).sum()
    return pd.Series(H / Hg, index=a.obs_names, name="knn_sample_entropy"), idx

native_entropy, native_knn = standalone_knn_sample_entropy(NATIVE, CFG["KNN_K"])
R = np.asarray(NATIVE.obsm["X_pca_harmony"])
umi = np.asarray(native_counts.sum(1)).ravel()
depth_rho = [abs(spearmanr(R[:, j], np.log1p(umi)).statistic) for j in range(min(20, R.shape[1]))]
n_sil = min(SILHOUETTE_CELLS, NATIVE.n_obs)
NATIVE_DIAGNOSTICS = pd.Series({
    "clusters": len(pd.unique(NATIVE_LAB)),
    "sample_driven_clusters": int(NATIVE_CLUSTER_TABLE["sample_driven"].sum()),
    "knn_sample_entropy_mean": float(native_entropy.mean()),
    "sample_silhouette": float(silhouette_score(R, NATIVE.obs["sample"].astype(str),
                                                sample_size=n_sil, random_state=0)),
    "stage_silhouette": float(silhouette_score(R, NATIVE.obs["group"].astype(str),
                                               sample_size=n_sil, random_state=0)),
    "max_abs_pc_depth_spearman": float(np.nanmax(depth_rho)),
    "median_UMIs_cell": float(np.median(umi)),
}, name="native_fc063")
display(NATIVE_DIAGNOSTICS.to_frame())
NATIVE_DIAGNOSTICS.to_csv(NATIVE_TAB / "cleanliness_diagnostics.tsv", sep="\t", header=True)
native_entropy.to_csv(NATIVE_TAB / "knn_sample_entropy.tsv.gz", sep="\t", header=True)

NATIVE_MARKERS = None
if RUN_NATIVE_MARKERS:
    extra = [c for c in ("category", "parent_transcript", "associated_transcript",
                          "structural_diff", "n_exons", "length") if c in NATIVE.var]
    NATIVE_MARKERS, _ = cmp.marker_table(
        NATIVE, NATIVE_LAB, CFG, wilcoxon=NATIVE_WILCOXON, st=NATIVE_STATS, extra_var=extra
    )
    NATIVE_MARKERS.to_csv(NATIVE_TAB / "markers.tsv.gz", sep="\t", index=False)
    display(NATIVE_MARKERS[NATIVE_MARKERS["is_marker"]].groupby("cluster", sort=False).head(5).head(50))
else:
    print("RUN_NATIVE_MARKERS=False")
'''),
    md("""
## 20 · Native export manifest and interpretation boundary

The manifest records the exact source files, QC thresholds, matrix dimensions, cache tag, and outputs.
Use the native results to describe this independently filtered cohort. Do not interpret differences from
Part I as assignment-mode effects unless a future analysis first creates a genuinely cell-matched subset.
"""),
    code(r'''
NATIVE_MANIFEST = {
    "tag": NATIVE_TAG,
    "source_files": {k: str(v) for k, v in NATIVE_FILES.items()},
    "matrix_dimensions_raw": {
        "barcodes": int(NATIVE_DIMS[0]), "isoforms": int(NATIVE_DIMS[1]),
        "nonzero_entries": int(NATIVE_DIMS[2]),
    },
    "qc": NATIVE_QC,
    "result": {
        "cells": int(NATIVE.n_obs), "isoforms": int(NATIVE.n_vars),
        "samples": sorted(NATIVE.obs["sample"].astype(str).unique()),
        "clusters_integrated": int(NATIVE.obs["leiden_integrated"].nunique()),
    },
    "comparison_scope": "standalone independent cohort; no cell-level comparisons to Part I",
    "outputs": {"directory": str(NATIVE_OUT), "tables": str(NATIVE_TAB), "figures": str(NATIVE_FIG)},
}
with (NATIVE_OUT / "manifest.json").open("w") as fh:
    json.dump(NATIVE_MANIFEST, fh, indent=2)
display(pd.Series(NATIVE_MANIFEST["result"], name="native_fc063").to_frame())
print("wrote native results ->", NATIVE_OUT)
'''),
])

nb["cells"].extend([
    md("""
---

# Part III · Match the native isoform cells to gene counts and annotate cell types

Every QC-passing native barcode is tested against the raw gene-count matrices before any annotation is
attempted. The gene layer is built for exact barcode matches, receives the established gene QC, and is
embedded across samples with the same Harmony configuration used elsewhere in this notebook. Cell types
are then scored with the original `sclr.RETINAL_MARKERS` panels and assigned by majority vote within the
integrated gene-space Leiden clusters.

Previously annotated per-sample gene objects are used only as an independent audit. They do not cover the
three newer PB601 samples, so copying old labels would leave part of this cohort unannotated and would mix
two annotation procedures.
"""),
    md("""
## 21 · Resolve gene matrices and audit exact barcode overlap

`BD45_FS_ctrl` is the native pooled name for the sample stored as `BD45` in the gene-matrix directory.
The resolver also includes the newer PB601 delivery root, which was not in the older pipeline registry.
The section stops unless every native QC cell has an exact `<sample>:<barcode>` match.
"""),
    code(fr'''
from scipy.io import mmread

core.setup_paths()
import sclr

GENE_ROOTS = [
    Path("{_FLIGHTSEQ_DATA}/oranoids_matrices"),
    Path("{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_merged_20261007/samples"),
    Path("{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_PB601_9samples_20261121/samples"),
]
GENE_SAMPLE_ALIASES = {{"BD45_FS_ctrl": "BD45"}}
GENE_QC = {{
    "MIN_COUNTS": 500, "MAX_COUNTS": 50_000,
    "MIN_FEATURES": 200, "MAX_FEATURES": 10_000,
    "MAX_PCT_MT": 25.0,
    "MIN_CELLS_PER_GENE": 3, "MIN_CELLS_POST_FILTER": 2,
    "N_HVG_GENE": 3_000,
    "N_PCS": 40, "N_NEIGHBORS": 20, "UMAP_MIN_DIST": 0.3,
    "LEIDEN_RES": 0.8, "INTEGRATION": "harmony", "SEED": 0,
}}
REBUILD_GENE = False

def resolve_native_gene_files(native_sample):
    disk_sample = GENE_SAMPLE_ALIASES.get(native_sample, native_sample)
    for root in GENE_ROOTS:
        sample_dir = root / disk_sample
        for gene_dir in (sample_dir / "gene", sample_dir / "matrices" / "gene"):
            files = {{
                "sample": native_sample, "disk_sample": disk_sample,
                "mtx": gene_dir / f"{{disk_sample}}_gene_umi_corrected_matrix.mtx",
                "genes": gene_dir / f"{{disk_sample}}_gene_genes.txt",
                "cells": gene_dir / f"{{disk_sample}}_gene_cells.txt",
                "matched_h5ad": sample_dir / "gencode_as" / f"{{disk_sample}}_gene_gencode_matched.h5ad",
            }}
            if all(files[k].is_file() for k in ("mtx", "genes", "cells")):
                return files
    raise FileNotFoundError(f"no raw gene-count matrix found for {{native_sample}}")

GENE_FILES = {{
    sample: resolve_native_gene_files(sample)
    for sample in sorted(NATIVE.obs["sample"].astype(str).unique())
}}
gene_sig = {{
    "native_tag": NATIVE_TAG,
    "qc": GENE_QC,
    "files": {{
        sample: {{k: [str(v), v.stat().st_size, v.stat().st_mtime_ns]
                 for k, v in files.items() if k in {{"mtx", "genes", "cells"}}}}
        for sample, files in GENE_FILES.items()
    }},
}}
GENE_TAG = hashlib.sha1(json.dumps(gene_sig, sort_keys=True).encode()).hexdigest()[:10]
GENE_OUT = NATIVE_OUT / "gene_annotation" / GENE_TAG
GENE_TAB = GENE_OUT / "tables"
GENE_FIG = GENE_OUT / "figures"
for p in (GENE_OUT, GENE_TAB, GENE_FIG):
    p.mkdir(parents=True, exist_ok=True)

overlap_rows = []
for sample, files in GENE_FILES.items():
    gene_barcodes = pd.Index(pd.read_csv(files["cells"], header=None, sep="\t", dtype=str)[0])
    wanted = pd.Index(NATIVE.obs.loc[NATIVE.obs["sample"].astype(str) == sample, "barcode"].astype(str))
    n_common = int(wanted.isin(gene_barcodes).sum())
    overlap_rows.append({{
        "sample": sample, "native_qc_cells": len(wanted), "raw_gene_barcodes": len(gene_barcodes),
        "exact_matches": n_common, "match_fraction": n_common / max(len(wanted), 1),
        "previous_annotation_available": files["matched_h5ad"].is_file(),
        "gene_matrix": str(files["mtx"]),
    }})
GENE_BARCODE_AUDIT = pd.DataFrame(overlap_rows).set_index("sample")
display(GENE_BARCODE_AUDIT)
GENE_BARCODE_AUDIT.to_csv(GENE_TAB / "barcode_overlap.tsv", sep="\t")
if GENE_BARCODE_AUDIT["exact_matches"].sum() != NATIVE.n_obs:
    bad = GENE_BARCODE_AUDIT.query("exact_matches != native_qc_cells")
    raise RuntimeError(f"not every native QC cell has a raw gene-count match:\n{{bad}}")
print(f"exact raw-gene matches: {{GENE_BARCODE_AUDIT['exact_matches'].sum():,}}/{{NATIVE.n_obs:,}}")
print("gene annotation output ->", GENE_OUT)
'''),
    md("""
## 22 · Build, QC, embed, and annotate the matched gene layer

Gene QC uses the earlier pipeline defaults: raw gene UMIs strictly between 500 and 50,000, detected genes
strictly between 200 and 10,000, mitochondrial fraction below 25%, genes detected in at least three cells
before QC, and at least two cells afterward. Cells that pass native isoform QC but fail gene QC remain in
the isoform atlas and are explicitly labelled `Gene_QC_fail`; they are not used to learn gene clusters.
"""),
    code(r'''
def read_gene_block(files, wanted_barcodes):
    genes = pd.Index(pd.read_csv(files["genes"], header=None, sep="\t", dtype=str)[0])
    cells = pd.Index(pd.read_csv(files["cells"], header=None, sep="\t", dtype=str)[0])
    if genes.duplicated().any():
        raise RuntimeError(f"duplicate gene names in {files['genes']}")
    pos = pd.Series(np.arange(len(cells), dtype=np.int64), index=cells)
    pos = pos[~pos.index.duplicated(keep="first")]
    idx = pos.reindex(pd.Index(wanted_barcodes))
    if idx.isna().any():
        miss = list(pd.Index(wanted_barcodes)[idx.isna()][:5])
        raise RuntimeError(f"{int(idx.isna().sum())} barcodes missing from {files['cells']}: {miss}")
    X = mmread(str(files["mtx"])).T.tocsr().astype(np.float32)
    if X.shape != (len(cells), len(genes)):
        raise RuntimeError(f"gene matrix shape {X.shape} vs {len(cells)} cells x {len(genes)} genes")
    return X[idx.astype(np.int64).to_numpy()], genes.to_numpy(dtype=str)

def build_native_gene_layer():
    cache = GENE_OUT / "native_cells_gene_atlas.h5ad"
    qc_audit_path = GENE_TAB / "gene_qc_all_native_cells.tsv.gz"
    if cache.exists() and qc_audit_path.exists() and not REBUILD_GENE:
        return ad.read_h5ad(cache), pd.read_csv(qc_audit_path, sep="\t", index_col=0)

    blocks, features, obs_blocks = [], [], []
    sample_order = list(pd.unique(NATIVE.obs["sample"].astype(str)))
    for sample in sample_order:
        rows = NATIVE.obs["sample"].astype(str).to_numpy() == sample
        obs = NATIVE.obs.loc[rows].copy()
        print(f"gene matrix: {sample} · {len(obs):,} wanted cells", flush=True)
        X, genes = read_gene_block(GENE_FILES[sample], obs["barcode"].astype(str).to_numpy())
        blocks.append(X); features.append(genes); obs_blocks.append(obs)

    universe = sorted(set().union(*[set(x) for x in features]))
    X = ac._stack(blocks, features, universe)
    obs = pd.concat(obs_blocks)
    gene = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(universe, name="gene")))
    gene = gene[NATIVE.obs_names].copy()  # identical cell order before gene QC

    counts_raw = np.asarray(gene.X.sum(1)).ravel()
    features_raw = np.diff(gene.X.indptr)
    mt = gene.var_names.str.startswith("MT-")
    mt_counts = np.asarray(gene.X[:, mt].sum(1)).ravel() if mt.any() else np.zeros(gene.n_obs)
    pct_mt = 100 * mt_counts / np.maximum(counts_raw, 1)
    detection = np.asarray((gene.X > 0).sum(0)).ravel()
    feature_pre = detection >= GENE_QC["MIN_CELLS_PER_GENE"]
    cell_keep = (
        (counts_raw > GENE_QC["MIN_COUNTS"]) & (counts_raw < GENE_QC["MAX_COUNTS"]) &
        (features_raw > GENE_QC["MIN_FEATURES"]) & (features_raw < GENE_QC["MAX_FEATURES"]) &
        (pct_mt < GENE_QC["MAX_PCT_MT"])
    )
    qc_audit = pd.DataFrame({
        "sample": gene.obs["sample"].astype(str), "barcode": gene.obs["barcode"].astype(str),
        "gene_total_counts_raw": counts_raw, "n_genes_raw": features_raw,
        "pct_counts_mt": pct_mt, "gene_qc_pass": cell_keep,
    }, index=gene.obs_names)
    qc_audit.to_csv(qc_audit_path, sep="\t")

    gene = gene[cell_keep, np.flatnonzero(feature_pre)].copy()
    post = np.asarray((gene.X > 0).sum(0)).ravel() >= GENE_QC["MIN_CELLS_POST_FILTER"]
    gene = gene[:, np.flatnonzero(post)].copy()
    gene.obs["gene_total_counts_raw"] = qc_audit.loc[gene.obs_names, "gene_total_counts_raw"].to_numpy()
    gene.obs["n_genes_raw"] = qc_audit.loc[gene.obs_names, "n_genes_raw"].to_numpy()
    gene.obs["pct_counts_mt"] = qc_audit.loc[gene.obs_names, "pct_counts_mt"].to_numpy()
    print(f"gene QC: {gene.n_obs:,}/{NATIVE.n_obs:,} cells; {gene.n_vars:,} genes")

    embed_cfg = {
        "N_PCS": GENE_QC["N_PCS"], "N_NEIGHBORS": GENE_QC["N_NEIGHBORS"],
        "UMAP_MIN_DIST": GENE_QC["UMAP_MIN_DIST"], "LEIDEN_RES": GENE_QC["LEIDEN_RES"],
        "INTEGRATION": GENE_QC["INTEGRATION"], "SEED": GENE_QC["SEED"],
    }
    gene = ac._embed(gene, min(GENE_QC["N_HVG_GENE"], gene.n_vars - 1), embed_cfg,
                     "native-matched gene layer")
    gene.raw = gene
    sclr.annotate_cell_types(gene, markers=sclr.RETINAL_MARKERS,
                             simplified_mapping=sclr.SIMPLIFIED_MAPPING,
                             leiden_key="leiden_integrated")
    gene.obs["cell_type_marker_vote"] = gene.obs["cell_type_simplified"].astype(str)
    core.refine_photoreceptor_labels(gene, core.CONFIG)
    gene.obs["cell_type"] = (
        gene.obs["cell_type_refined"].astype(str).replace(core.CONFIG["CELLTYPE_HARMONIZE"])
    )
    gene.raw = None  # scores are stored; avoid duplicating the full log-normalised matrix on disk
    gene.uns["gene_annotation"] = {
        "tag": GENE_TAG, "native_tag": NATIVE_TAG,
        "marker_panels": {k: list(v) for k, v in sclr.RETINAL_MARKERS.items()},
        "simplified_mapping": dict(sclr.SIMPLIFIED_MAPPING),
        "qc_json": json.dumps(GENE_QC, sort_keys=True),
        "method": "marker scores per cell; majority vote within integrated gene Leiden clusters",
    }
    core._sanitize_for_h5ad(gene)
    core.atomic_write_h5ad(gene, cache)
    return gene, qc_audit

GENE, GENE_QC_AUDIT = build_native_gene_layer()
GENE_QC_BY_SAMPLE = (
    GENE_QC_AUDIT.groupby("sample")["gene_qc_pass"]
    .agg(native_qc_cells="size", gene_qc_cells="sum")
)
GENE_QC_BY_SAMPLE["gene_qc_fraction"] = (
    GENE_QC_BY_SAMPLE["gene_qc_cells"] / GENE_QC_BY_SAMPLE["native_qc_cells"]
)
display(GENE_QC_BY_SAMPLE)
GENE_QC_BY_SAMPLE.to_csv(GENE_TAB / "gene_qc_by_sample.tsv", sep="\t")
print(GENE)
'''),
    md("""
## 23 · Transfer gene annotations to the native isoform cells and audit old labels

The final annotation is the marker-panel result from the newly built combined gene layer. For the cells
that were already present in older per-sample matched objects, their earlier harmonized label is retained
as `prior_cell_type` and compared to the new label. Cells absent from the older objects are not a problem:
they are annotated from their matched raw gene counts here.
"""),
    code(r'''
def previous_celltype_labels():
    parts = []
    for native_sample, files in GENE_FILES.items():
        path = files["matched_h5ad"]
        if not path.is_file():
            continue
        old = ad.read_h5ad(path, backed="r")
        col = next((c for c in ("cell_type_harmonized", "cell_type_refined",
                                "cell_type_simplified", "cell_type_manual") if c in old.obs), None)
        if col is None:
            old.file.close(); continue
        lab = old.obs[col].astype(str).replace(core.CONFIG["CELLTYPE_HARMONIZE"])
        lab.index = pd.Index([f"{native_sample}:{barcode}" for barcode in old.obs_names.astype(str)])
        parts.append(lab.rename("prior_cell_type"))
        old.file.close()
    return pd.concat(parts) if parts else pd.Series(dtype=str, name="prior_cell_type")

PRIOR_CELLTYPE = previous_celltype_labels()
GENE.obs["prior_cell_type"] = PRIOR_CELLTYPE.reindex(GENE.obs_names).to_numpy()
audit = GENE.obs.dropna(subset=["prior_cell_type"])[["prior_cell_type", "cell_type"]].copy()
if len(audit):
    PRIOR_CROSSTAB = pd.crosstab(audit["prior_cell_type"], audit["cell_type"])
    PRIOR_CROSSTAB_NORM = pd.crosstab(audit["prior_cell_type"], audit["cell_type"], normalize="index")
    PRIOR_AUDIT = pd.Series({
        "cells_with_prior_label": len(audit),
        "fraction_of_gene_qc_cells": len(audit) / GENE.n_obs,
        "exact_label_agreement": (audit["prior_cell_type"] == audit["cell_type"]).mean(),
        "adjusted_rand_index": cmp.ari(audit["prior_cell_type"], audit["cell_type"]),
    }, name="value")
    display(PRIOR_AUDIT.to_frame())
    display(PRIOR_CROSSTAB_NORM.round(3))
    PRIOR_AUDIT.to_csv(GENE_TAB / "previous_label_audit.tsv", sep="\t", header=True)
    PRIOR_CROSSTAB.to_csv(GENE_TAB / "previous_vs_new_celltype_counts.tsv", sep="\t")
    PRIOR_CROSSTAB_NORM.to_csv(GENE_TAB / "previous_vs_new_celltype_row_fraction.tsv", sep="\t")

# Add the gene-derived labels and coordinates without copying the 1.5-GB isoform object in memory.
NATIVE_ANNOTATED = NATIVE
gene_pos = pd.Series(np.arange(GENE.n_obs), index=GENE.obs_names)
for col in ("leiden_integrated", "predicted_cell_type", "max_score", "cell_type_marker_vote",
            "cell_type_refined", "cell_type", "prior_cell_type"):
    if col in GENE.obs:
        NATIVE_ANNOTATED.obs[f"gene_{col}"] = GENE.obs[col].reindex(NATIVE_ANNOTATED.obs_names).to_numpy()
NATIVE_ANNOTATED.obs["gene_qc_pass"] = NATIVE_ANNOTATED.obs_names.isin(GENE.obs_names)
NATIVE_ANNOTATED.obs["cell_type"] = (
    GENE.obs["cell_type"].reindex(NATIVE_ANNOTATED.obs_names).fillna("Gene_QC_fail").astype(str).to_numpy()
)
gene_xy = np.full((NATIVE_ANNOTATED.n_obs, 2), np.nan, dtype=np.float32)
native_pos = NATIVE_ANNOTATED.obs_names.get_indexer(GENE.obs_names)
gene_xy[native_pos] = np.asarray(GENE.obsm["X_umap_integrated"], dtype=np.float32)
NATIVE_ANNOTATED.obsm["X_umap_gene_integrated"] = gene_xy
NATIVE_ANNOTATED.uns["gene_annotation"] = dict(GENE.uns["gene_annotation"])
NATIVE_ANNOTATED.uns["gene_annotation"]["gene_h5ad"] = str(GENE_OUT / "native_cells_gene_atlas.h5ad")

core._sanitize_for_h5ad(GENE)
core.atomic_write_h5ad(GENE, GENE_OUT / "native_cells_gene_atlas.h5ad")
ANNOTATED_NATIVE_PATH = GENE_OUT / "native_fc063_stagefilt_qc_atlas_annotated.h5ad"
core._sanitize_for_h5ad(NATIVE_ANNOTATED)
core.atomic_write_h5ad(NATIVE_ANNOTATED, ANNOTATED_NATIVE_PATH)

CELLTYPE_COUNTS = pd.crosstab(
    NATIVE_ANNOTATED.obs["cell_type"], NATIVE_ANNOTATED.obs["group"], margins=True
)
display(CELLTYPE_COUNTS)
CELLTYPE_COUNTS.to_csv(GENE_TAB / "celltype_by_stage.tsv", sep="\t")
NATIVE_ANNOTATED.obs[["sample", "barcode", "gene_qc_pass", "cell_type",
                      "gene_predicted_cell_type", "gene_max_score", "gene_prior_cell_type"]].to_csv(
    GENE_TAB / "native_cell_annotations.tsv.gz", sep="\t"
)
print("annotated native atlas ->", ANNOTATED_NATIVE_PATH)
'''),
    md("""
## 24 · Gene and isoform UMAPs plus marker-panel heatmaps

The heatmaps use exactly the genes in `sclr.RETINAL_MARKERS`. Rows are grouped and labelled by their
scoring panel; genes shared by multiple panels are intentionally shown in each relevant block.

1. **Cell-type heatmap:** z-scored mean log-normalized expression.
2. **Detection heatmap:** fraction of cells detecting each marker gene.
3. **Gene-cluster heatmap:** z-scored expression by integrated gene Leiden cluster, with the cluster's
   majority cell type shown as the top annotation strip.
"""),
    code(r'''
observed_ct = list(pd.unique(GENE.obs["cell_type"].astype(str)))
preferred_ct = list(dict.fromkeys(sclr.SIMPLIFIED_MAPPING.values()))
CELLTYPE_ORDER = [x for x in preferred_ct if x in observed_ct] + sorted(set(observed_ct) - set(preferred_ct))
CELLTYPE_PALETTE = {
    ct: apl.CT_PALETTE[i % len(apl.CT_PALETTE)] for i, ct in enumerate(CELLTYPE_ORDER)
}
gene_cluster_palette, gene_cluster_order = apl.cluster_palette(GENE.obs["leiden_integrated"])

fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)
apl.scatter_categories(axes[0], apl.coords(GENE, "integrated"), GENE.obs["cell_type"],
                       CELLTYPE_PALETTE, CELLTYPE_ORDER, "gene UMAP · marker-panel cell type")
apl.scatter_categories(axes[1], apl.coords(GENE, "integrated"), GENE.obs["sample"],
                       native_sample_palette, native_sample_order, "gene UMAP · sample", legend=False)
apl.scatter_categories(axes[2], apl.coords(NATIVE_ANNOTATED, "integrated"),
                       NATIVE_ANNOTATED.obs["cell_type"],
                       {**CELLTYPE_PALETTE, "Gene_QC_fail": "#9aa3ab"},
                       CELLTYPE_ORDER + ["Gene_QC_fail"], "isoform UMAP · gene-derived cell type")
fig.savefig(GENE_FIG / "gene_and_isoform_umaps_celltype.pdf", bbox_inches="tight", dpi=300)
fig.savefig(GENE_FIG / "gene_and_isoform_umaps_celltype.png", bbox_inches="tight", dpi=300)
plt.show()

MARKER_PANEL_ROWS = pd.DataFrame([
    {"panel": panel, "gene": gene, "row_label": f"{panel} | {gene}"}
    for panel, genes in sclr.RETINAL_MARKERS.items() for gene in genes
])
MARKER_PANEL_ROWS = MARKER_PANEL_ROWS[MARKER_PANEL_ROWS["gene"].isin(GENE.var_names)].reset_index(drop=True)
MARKER_GENES = list(dict.fromkeys(MARKER_PANEL_ROWS["gene"]))
missing_marker_genes = sorted(set(sum((list(v) for v in sclr.RETINAL_MARKERS.values()), [])) - set(MARKER_GENES))
print(f"marker genes present: {len(MARKER_GENES)}; missing: {missing_marker_genes}")

def grouped_marker_summary(a, group_key, genes, order=None):
    labels = a.obs[group_key].astype(str).to_numpy()
    cats = [x for x in (order or sorted(pd.unique(labels))) if x in set(labels)]
    codes = pd.Index(cats).get_indexer(labels)
    ok = codes >= 0
    M = sparse.csr_matrix((np.ones(ok.sum(), np.float32),
                           (codes[ok], np.flatnonzero(ok))), shape=(len(cats), a.n_obs))
    n = np.asarray(M.sum(1)).ravel()
    X = sparse.csr_matrix(a[:, genes].X)
    C = sparse.csr_matrix(a.layers["counts"][:, a.var_names.get_indexer(genes)])
    B = C.copy(); B.data = np.ones_like(B.data)
    mean = np.asarray((M @ X).todense()) / np.maximum(n, 1)[:, None]
    detected = np.asarray((M @ B).todense()) / np.maximum(n, 1)[:, None]
    return (pd.DataFrame(mean.T, index=genes, columns=cats),
            pd.DataFrame(detected.T, index=genes, columns=cats), n)

def marker_rows(table, rows):
    out = table.reindex(rows["gene"].to_numpy()).copy()
    out.index = rows["row_label"].to_numpy()
    return out

def row_zscore(table, clip=2.0):
    x = table.to_numpy(float)
    z = (x - np.nanmean(x, axis=1, keepdims=True)) / np.maximum(np.nanstd(x, axis=1, keepdims=True), 1e-9)
    return pd.DataFrame(np.clip(z, -clip, clip), index=table.index, columns=table.columns)

ct_mean_u, ct_detect_u, _ = grouped_marker_summary(GENE, "cell_type", MARKER_GENES, CELLTYPE_ORDER)
ct_mean = marker_rows(ct_mean_u, MARKER_PANEL_ROWS)
ct_detect = marker_rows(ct_detect_u, MARKER_PANEL_ROWS)
ct_z = row_zscore(ct_mean)
row_blocks = MARKER_PANEL_ROWS["panel"].to_numpy()
heat_cfg = {**hm.CONFIG, "MAX_ROW_LABELS": 200, "ROW_LABELS": True,
            "CELL_IN": (0.28, 0.13), "FORMATS": ("pdf", "png")}

fig = hm.plot_heatmap(
    ct_z, "zscore", "coolwarm", row_labels=list(ct_z.index), col_labels=list(ct_z.columns),
    col_annot=list(ct_z.columns), annot_colors=CELLTYPE_PALETTE,
    cbar_label="row z-score", title="Retinal marker panels · mean expression by annotated cell type",
    cfg=heat_cfg, z_clip=2.0, legend_title="cell type", row_blocks=row_blocks,
)
fig.savefig(GENE_FIG / "marker_panels_by_celltype_zscore.pdf", bbox_inches="tight", dpi=300)
fig.savefig(GENE_FIG / "marker_panels_by_celltype_zscore.png", bbox_inches="tight", dpi=300)
plt.show()

fig = hm.plot_heatmap(
    ct_detect, "minmax", "viridis", row_labels=list(ct_detect.index), col_labels=list(ct_detect.columns),
    col_annot=list(ct_detect.columns), annot_colors=CELLTYPE_PALETTE,
    cbar_label="fraction detected", title="Retinal marker panels · detection by annotated cell type",
    cfg=heat_cfg, legend_title="cell type", row_blocks=row_blocks,
)
fig.savefig(GENE_FIG / "marker_panels_by_celltype_detection.pdf", bbox_inches="tight", dpi=300)
fig.savefig(GENE_FIG / "marker_panels_by_celltype_detection.png", bbox_inches="tight", dpi=300)
plt.show()

cl_order = sorted(GENE.obs["leiden_integrated"].astype(str).unique(), key=lambda x: int(x))
cl_mean_u, _, _ = grouped_marker_summary(GENE, "leiden_integrated", MARKER_GENES, cl_order)
cl_mean = marker_rows(cl_mean_u, MARKER_PANEL_ROWS)
cl_z = row_zscore(cl_mean)
cl_majority = (
    pd.crosstab(GENE.obs["leiden_integrated"].astype(str), GENE.obs["cell_type"].astype(str))
    .reindex(cl_order).idxmax(axis=1).tolist()
)
fig = hm.plot_heatmap(
    cl_z, "zscore", "coolwarm", row_labels=list(cl_z.index), col_labels=list(cl_z.columns),
    col_annot=cl_majority, annot_colors=CELLTYPE_PALETTE, col_blocks=cl_majority,
    cbar_label="row z-score", title="Retinal marker panels · integrated gene clusters",
    cfg=heat_cfg, z_clip=2.0, legend_title="cluster majority", row_blocks=row_blocks,
)
fig.savefig(GENE_FIG / "marker_panels_by_gene_cluster_zscore.pdf", bbox_inches="tight", dpi=300)
fig.savefig(GENE_FIG / "marker_panels_by_gene_cluster_zscore.png", bbox_inches="tight", dpi=300)
plt.show()

ct_mean.to_csv(GENE_TAB / "marker_panels_by_celltype_mean_logexpr.tsv", sep="\t")
ct_z.to_csv(GENE_TAB / "marker_panels_by_celltype_zscore.tsv", sep="\t")
ct_detect.to_csv(GENE_TAB / "marker_panels_by_celltype_detection.tsv", sep="\t")
cl_mean.to_csv(GENE_TAB / "marker_panels_by_gene_cluster_mean_logexpr.tsv", sep="\t")
cl_z.to_csv(GENE_TAB / "marker_panels_by_gene_cluster_zscore.tsv", sep="\t")
MARKER_PANEL_ROWS.to_csv(GENE_TAB / "marker_panel_rows.tsv", sep="\t", index=False)
'''),
    md("""
## 25 · Recompute native isoform diagnostics with gene-derived cell types

The isoform clustering itself is unchanged. This section adds biologically interpretable cell-type
composition, kNN cell-type purity, and cell-type silhouette now that matched gene annotations exist.
`Gene_QC_fail` and `Unknown` cells are excluded from the cell-type silhouette.
"""),
    code(r'''
ANNOTATED_LAB = NATIVE_ANNOTATED.obs["leiden_integrated"].astype(str).to_numpy()
ann_gX, _, ann_ginv = cmp.gene_lognorm_from_isoforms(NATIVE_ANNOTATED)
ANNOTATED_CLUSTER_TABLE, _ = cmp.cluster_table(
    NATIVE_ANNOTATED, ANNOTATED_LAB, cmp.lognorm(NATIVE_ANNOTATED), CFG, ann_gX, ann_ginv
)
display(ANNOTATED_CLUSTER_TABLE)
ANNOTATED_CLUSTER_TABLE.to_csv(GENE_TAB / "isoform_cluster_table_annotated.tsv", sep="\t", index=False)

ANNOTATED_KNN, _ = cmp.knn_metrics(NATIVE_ANNOTATED, CFG)
bad_ct = NATIVE_ANNOTATED.obs["cell_type"].astype(str).isin(["Gene_QC_fail", "Unknown"]).to_numpy()
ANNOTATED_KNN.loc[bad_ct, "celltype_purity"] = np.nan
valid = ~bad_ct
Riso = np.asarray(NATIVE_ANNOTATED.obsm["X_pca_harmony"])
n_valid = int(valid.sum())
if n_valid >= 50 and NATIVE_ANNOTATED.obs.loc[valid, "cell_type"].nunique() >= 2:
    celltype_silhouette = silhouette_score(
        Riso[valid], NATIVE_ANNOTATED.obs.loc[valid, "cell_type"].astype(str),
        sample_size=min(SILHOUETTE_CELLS, n_valid), random_state=0,
    )
else:
    celltype_silhouette = np.nan
ANNOTATED_DIAGNOSTICS = pd.Series({
    "annotated_gene_qc_cells": int(valid.sum()),
    "cell_types": int(NATIVE_ANNOTATED.obs.loc[valid, "cell_type"].nunique()),
    "celltype_silhouette": float(celltype_silhouette),
    "knn_celltype_purity_mean": float(ANNOTATED_KNN["celltype_purity"].mean()),
    "knn_sample_entropy_mean": float(ANNOTATED_KNN["sample_entropy"].mean()),
    "ari_isoform_cluster_vs_celltype": cmp.ari(ANNOTATED_LAB[valid],
                                                NATIVE_ANNOTATED.obs.loc[valid, "cell_type"]),
}, name="native_fc063_annotated")
display(ANNOTATED_DIAGNOSTICS.to_frame())
ANNOTATED_DIAGNOSTICS.to_csv(GENE_TAB / "isoform_cleanliness_diagnostics_annotated.tsv",
                             sep="\t", header=True)
ANNOTATED_KNN.to_csv(GENE_TAB / "isoform_knn_metrics_annotated.tsv.gz", sep="\t")

ISO_CLUSTER_CELLTYPE = pd.crosstab(
    NATIVE_ANNOTATED.obs["leiden_integrated"].astype(str),
    NATIVE_ANNOTATED.obs["cell_type"].astype(str), normalize="index",
)
ISO_CLUSTER_CELLTYPE.to_csv(GENE_TAB / "isoform_cluster_celltype_fraction.tsv", sep="\t")
display(ISO_CLUSTER_CELLTYPE.round(3))

GENE_ANNOTATION_MANIFEST = {
    "gene_tag": GENE_TAG, "native_tag": NATIVE_TAG,
    "native_cells": int(NATIVE_ANNOTATED.n_obs), "exact_gene_barcode_matches": int(NATIVE_ANNOTATED.n_obs),
    "gene_qc_cells": int(GENE.n_obs), "genes": int(GENE.n_vars),
    "cell_types": GENE.obs["cell_type"].value_counts().to_dict(),
    "gene_qc": GENE_QC,
    "annotation_method": "sclr.RETINAL_MARKERS scores + integrated gene-cluster majority vote",
    "gene_h5ad": str(GENE_OUT / "native_cells_gene_atlas.h5ad"),
    "annotated_native_h5ad": str(ANNOTATED_NATIVE_PATH),
    "tables": str(GENE_TAB), "figures": str(GENE_FIG),
}
with (GENE_OUT / "manifest.json").open("w") as fh:
    json.dump(GENE_ANNOTATION_MANIFEST, fh, indent=2)
print("gene annotation and marker heatmaps ->", GENE_OUT)
'''),
])

nb.setdefault("metadata", {})
nb["metadata"].setdefault("kernelspec", {"display_name": "scanpy", "language": "python", "name": "scanpy"})
nb["metadata"]["native_fc063_extension"] = {
    "reference": str(REFERENCE),
    "matrix": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt/organoids_pooled.3endfilt.stagefilt_umi_corrected_isoform_matrix.mtx",
    "scope": "standalone QC-first analysis appended to the cell-matched comparison",
}

OUTPUT.parent.mkdir(parents=True, exist_ok=True)
with OUTPUT.open("w") as fh:
    json.dump(nb, fh, indent=1)
    fh.write("\n")

print(OUTPUT)
print(f"cells={len(nb['cells'])}")
