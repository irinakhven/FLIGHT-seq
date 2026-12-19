"""
gencode_as_core.py
==================
Shared engine for the GENCODE isoform / alternative-splicing analysis of any
long-read sample. Used by both the batch driver (gencode_as_run.py) and the
universal notebook (gencode_isoform_analysis.ipynb), so the two can never drift.

Per sample, three cached products are built in order:

  detect    alternative_splicing_detector_gencode.py (from data/scripts_longreads)
            on the FULL GENCODE isoform matrix -> {S}_gencode_<TYPE>_events.tsv
  matched   sclr QC -> common cells -> gene clustering + annotation
            -> photoreceptor refinement (v2 rule) -> isoform clustering
            -> {S}_gene_gencode_matched.h5ad, {S}_iso_gencode_matched.h5ad
  analyzer  events reconciled to the QC'd isoforms, per-cell PSI in sparse batches,
            cluster PSI + differential events (nb_modules.event_analysis.recluster)
            -> SingleCellASAnalyzer pickle {S}_gencode_analyzer.pkl + tables

This is the recipe of BD67_gencode_splicing_events_analysis.ipynb (same QC,
thresholds, PSI definition, analyzer class) and of nmd01_build_matched_adata.py
(same matched objects + harmonised labels), made sample-agnostic.

Samples are discovered under SAMPLE_ROOTS. Two matrix layouts are recognised:
  flat      <root>/<S>/gencode/<S>_gencode_*        <root>/<S>/gene/<S>_gene_*
  matrices  <root>/<S>/matrices/gencode/<S>_gencode_*   .../matrices/gene/<S>_gene_*
Outputs go to <root>/<S>/<OUT_SUBDIR>/ (default gencode_as/).
"""
from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import importlib.util
import json
import os
import pickle
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

# ============================== CONFIG ======================================
CONFIG = {
    # where samples live (searched in this order; first hit wins)
    # (env GENCODE_AS_ROOTS="root1:root2" overrides; useful for a new delivery folder)
    "SAMPLE_ROOTS": [r for r in os.environ.get("GENCODE_AS_ROOTS", "").split(":") if r] or [
        f"{_FLIGHTSEQ_DATA}/oranoids_matrices",
        f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_merged_20261007/samples",
        f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_10x_20261012/samples",
    ],
    "OUT_SUBDIR": "gencode_as",            # <root>/<S>/gencode_as/
    "ARM": "gencode",                      # matrix arm; file stem {S}_{ARM}_*

    # reference used to BUILD these matrices (see logs/*gencode_matrix.log.command)
    "GENCODE_GTF": os.environ.get("GENCODE_AS_GENCODE_GTF", f"{_FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf"),
    "GTF_LABEL": "GENCODE v49",

    # code locations
    "SCRIPTS_DIR": os.environ.get("GENCODE_AS_SCRIPTS_DIR", f"{_FLIGHTSEQ_DATA}/scripts_longreads"),            # detector + SingleCellASAnalyzer
    "SCLR_PATH": os.environ.get("GENCODE_AS_SCLR_PATH", f"{_FLIGHTSEQ_DATA}/sclr_project"),
    "NB_MODULES_ROOT": os.environ.get("GENCODE_AS_NB_MODULES_ROOT", f"{_FLIGHTSEQ_DATA}/retinal_organoids_v0118"),  # nb_modules package

    # QC / clustering -- identical to the BD67 notebook, nov01 and nmd01
    "MIN_COUNTS": 500, "MAX_COUNTS": 50_000,
    "MIN_FEATURES": 200, "MAX_FEATURES": 10_000,
    "MAX_PCT_MT": 25.0,
    "MIN_CELLS_PER_ISOFORM": 20, "MIN_CELLS_PER_FEATURE": 3,
    "RESOLUTION": 0.8,
    "MIN_BARCODE_OVERLAP": 0.5,            # gene vs isoform barcodes, of the smaller matrix
    "PHOTORECEPTOR_SCORE_MIN": 2.0,
    "PHOTORECEPTOR_DOMINANCE": 1.25,
    "CELLTYPE_HARMONIZE": {"Rods": "Rod_photoreceptors", "Cones": "Cone_photoreceptors",
                           "Photoreceptor_precursors": "Precursors",
                           "Retinal_progenitors": "Progenitors"},

    # detector
    "DETECTOR_MIN_UMI": 1,                 # as for BD67: every expressed isoform
    "MIN_GTF_MATCH_FRACTION": 0.99,        # matrix isoforms found in the GTF, else wrong GTF

    # analyzer -- identical to the BD67 notebook / run_complete_analysis defaults
    "CLUSTER_KEY": "leiden",               # isoform-space Leiden
    "EVENT_TYPES": ("SE", "A5SS", "A3SS", "IR", "MXE"),
    "MIN_TOTAL_UMIS": 50,
    "MIN_CELLS_EXPRESSING": 20,
    "MIN_DELTA_PSI": 0.20,
    "MIN_CELLS_PER_CLUSTER": 20,
    "PSI_BATCH_SIZE": 2_000,
    "PICKLE_EMBED_ADATA": True,            # False saves ~0.3-0.5 GB/sample; the
                                           # notebook re-attaches the h5ad anyway
    "WRITE_SC_PNGS": True,                 # legacy heatmap / top-genes PNGs
}
# ============================================================================

ANNOTATION_VERSION = "photoreceptor_rod_cone_refinement_v2"
PIPELINE_VERSION = "gencode_as_core 1.0"
STAGES = ("detect", "matched", "analyzer")


def make_config(**overrides) -> dict:
    cfg = dict(CONFIG)
    unknown = set(overrides) - set(cfg)
    if unknown:
        raise KeyError(f"unknown config keys: {sorted(unknown)}")
    cfg.update(overrides)
    return cfg


def setup_paths(cfg: dict = CONFIG) -> None:
    """Put sclr, nb_modules and the scripts on sys.path.

    SCRIPTS_DIR goes first so ``sc_alternative_splicing_analysis`` is the
    data/scripts_longreads copy (the pickles reference it by module name).
    """
    os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba-cache-gencode-as")
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-gencode-as")
    for p in (cfg["SCLR_PATH"], cfg["NB_MODULES_ROOT"], cfg["SCRIPTS_DIR"]):
        p = str(p)
        if p in sys.path:
            sys.path.remove(p)
        sys.path.insert(0, p)


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ============================================================================
# Sample registry
# ============================================================================
@dataclass
class SamplePaths:
    sample: str
    root: Path
    layout: str
    sample_dir: Path
    iso_dir: Path
    gene_dir: Path
    arm: str = "gencode"
    out_subdir: str = "gencode_as"
    extra: Dict[str, Path] = field(default_factory=dict)

    # ---- inputs ----
    @property
    def iso_prefix(self) -> Path:
        return self.iso_dir / f"{self.sample}_{self.arm}"

    @property
    def iso_matrix(self) -> Path:
        return Path(f"{self.iso_prefix}_umi_corrected_isoform_matrix.mtx")

    @property
    def iso_ids(self) -> Path:
        return Path(f"{self.iso_prefix}_isoforms.txt")

    @property
    def iso_cells(self) -> Path:
        return Path(f"{self.iso_prefix}_cells.txt")

    @property
    def iso_meta(self) -> Path:
        return Path(f"{self.iso_prefix}_isoform_metadata.txt")

    @property
    def iso_reason_counts(self) -> Path:
        return Path(f"{self.iso_prefix}_isoform_reason_counts.tsv")

    @property
    def gene_matrix(self) -> Path:
        return self.gene_dir / f"{self.sample}_gene_umi_corrected_matrix.mtx"

    @property
    def gene_ids(self) -> Path:
        return self.gene_dir / f"{self.sample}_gene_genes.txt"

    @property
    def gene_cells(self) -> Path:
        return self.gene_dir / f"{self.sample}_gene_cells.txt"

    def inputs(self) -> Dict[str, Path]:
        return {
            "isoform matrix": self.iso_matrix, "isoform IDs": self.iso_ids,
            "isoform cells": self.iso_cells, "isoform metadata": self.iso_meta,
            "gene matrix": self.gene_matrix, "gene IDs": self.gene_ids,
            "gene cells": self.gene_cells,
        }

    # ---- outputs ----
    @property
    def out_dir(self) -> Path:
        return self.sample_dir / self.out_subdir

    @property
    def as_dir(self) -> Path:
        return self.out_dir / "as"

    @property
    def fig_dir(self) -> Path:
        return self.out_dir / "figures"

    @property
    def events_prefix(self) -> Path:
        return self.as_dir / f"{self.sample}_{self.arm}"

    def events_tsv(self, event_type: str) -> Path:
        return Path(f"{self.events_prefix}_{event_type}_events.tsv")

    @property
    def detect_done(self) -> Path:
        return Path(f"{self.events_prefix}_detect.done.json")

    @property
    def gene_h5ad(self) -> Path:
        return self.out_dir / f"{self.sample}_gene_{self.arm}_matched.h5ad"

    @property
    def iso_h5ad(self) -> Path:
        return self.out_dir / f"{self.sample}_iso_{self.arm}_matched.h5ad"

    @property
    def annotation_summary(self) -> Path:
        return self.out_dir / f"{self.sample}_{self.arm}_annotation_summary.tsv"

    @property
    def sc_prefix(self) -> Path:
        return self.as_dir / f"{self.sample}_{self.arm}_sc"

    @property
    def diff_events_tsv(self) -> Path:
        return Path(f"{self.sc_prefix}_differential_events.tsv")

    @property
    def cluster_psi_tsv(self) -> Path:
        return Path(f"{self.sc_prefix}_cluster_psi.tsv")

    @property
    def analyzer_pkl(self) -> Path:
        return self.as_dir / f"{self.sample}_{self.arm}_analyzer.pkl"

    @property
    def status_json(self) -> Path:
        return self.out_dir / f"{self.sample}_{self.arm}_as_status.json"

    def stage_done(self, stage: str) -> bool:
        if stage == "detect":
            return self.detect_done.exists()
        if stage == "matched":
            return self.iso_h5ad.exists() and self.gene_h5ad.exists()
        if stage == "analyzer":
            return self.analyzer_pkl.exists() and self.diff_events_tsv.exists()
        raise ValueError(stage)


def _layouts(sample_dir: Path, sample: str, arm: str):
    yield "flat", sample_dir / arm, sample_dir / "gene"
    yield "matrices", sample_dir / "matrices" / arm, sample_dir / "matrices" / "gene"


def _probe(root: Path, sample: str, cfg: dict) -> Optional[SamplePaths]:
    sample_dir = root / sample
    if not sample_dir.is_dir():
        return None
    for layout, iso_dir, gene_dir in _layouts(sample_dir, sample, cfg["ARM"]):
        sp = SamplePaths(sample, root, layout, sample_dir, iso_dir, gene_dir,
                         arm=cfg["ARM"], out_subdir=cfg["OUT_SUBDIR"])
        if sp.iso_matrix.exists():
            return sp
    return None


def resolve_sample(sample: str, cfg: dict = CONFIG, root: Optional[str] = None) -> SamplePaths:
    """Locate one sample. ``root`` pins the search to one root (for name clashes)."""
    roots = [root] if root else cfg["SAMPLE_ROOTS"]
    hits = [sp for r in roots if (sp := _probe(Path(r), sample, cfg)) is not None]
    if not hits:
        known = ", ".join(discover_samples(cfg)["sample"]) or "none"
        raise FileNotFoundError(
            f"No {cfg['ARM']} matrix for sample {sample!r} under {roots}.\n"
            f"Known samples: {known}")
    if len(hits) > 1:
        print(f"WARNING: {sample} exists under {len(hits)} roots; using {hits[0].root} "
              f"(pass root=... to choose)")
    return hits[0]


def discover_samples(cfg: dict = CONFIG) -> pd.DataFrame:
    """Every sample with a GENCODE isoform matrix, plus which products exist."""
    rows, seen = [], set()
    for r in cfg["SAMPLE_ROOTS"]:
        root = Path(r)
        if not root.is_dir():
            continue
        for d in sorted(p for p in root.iterdir() if p.is_dir()):
            sp = _probe(root, d.name, cfg)
            if sp is None:
                continue
            rows.append({
                "sample": sp.sample, "root": str(root), "layout": sp.layout,
                "duplicate_name": sp.sample in seen,
                **{f"{s}_done": sp.stage_done(s) for s in STAGES},
                "out_dir": str(sp.out_dir),
            })
            seen.add(sp.sample)
    return pd.DataFrame(rows, columns=["sample", "root", "layout", "duplicate_name",
                                       *[f"{s}_done" for s in STAGES], "out_dir"])


def check_inputs(sp: SamplePaths, cfg: dict = CONFIG) -> None:
    need = dict(sp.inputs())
    need["GENCODE GTF"] = Path(cfg["GENCODE_GTF"])
    missing = [f"{k}: {v}" for k, v in need.items() if not Path(v).exists()]
    if missing:
        raise FileNotFoundError("Missing required inputs:\n  " + "\n  ".join(missing))


def _atomic_json(path: Path, obj: dict) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, default=str))
    os.replace(tmp, path)


def _file_sig(path: Path) -> Optional[list]:
    path = Path(path)
    if not path.exists():
        return None
    st = path.stat()
    return [st.st_size, int(st.st_mtime)]


def update_status(sp: SamplePaths, stage: str, info: dict) -> None:
    status = json.loads(sp.status_json.read_text()) if sp.status_json.exists() else {}
    status[stage] = {"finished": time.strftime("%Y-%m-%d %H:%M:%S"), **info}
    status["pipeline_version"] = PIPELINE_VERSION
    _atomic_json(sp.status_json, status)


# ============================================================================
# Stage 1: event detection (unmodified detector from SCRIPTS_DIR)
# ============================================================================
def _load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)  # type: ignore[union-attr]
    return mod


def run_detector(sp: SamplePaths, cfg: dict = CONFIG) -> dict:
    """Run alternative_splicing_detector_gencode on the full isoform matrix.

    Writes {S}_gencode_<TYPE>_events.tsv, _all_events.tsv, _gene_summary.tsv,
    _statistics.txt, then a _detect.done.json marker (the only thing the
    'done' check trusts, so a killed run is redone).
    """
    check_inputs(sp, cfg)
    sp.as_dir.mkdir(parents=True, exist_ok=True)
    sp.detect_done.unlink(missing_ok=True)
    det_mod = _load_module(Path(cfg["SCRIPTS_DIR"]) / "alternative_splicing_detector_gencode.py",
                           "alternative_splicing_detector_gencode")
    t0 = time.time()
    det = det_mod.AlternativeSplicingDetector(
        gtf_file=str(cfg["GENCODE_GTF"]), mtx_file=str(sp.iso_matrix),
        isoform_list_file=str(sp.iso_ids), cell_list_file=str(sp.iso_cells),
        min_umi=int(cfg["DETECTOR_MIN_UMI"]), output_prefix=str(sp.events_prefix))
    det.load_count_matrix()
    det.load_gtf()

    # guard against a GTF that is not the one the matrix was built with
    ids = pd.read_csv(sp.iso_ids, header=None)[0].astype(str)
    expressed = [t for t in ids if t in det.expressed_isoforms]
    found = sum(1 for t in expressed if t in det.transcripts or t.split(".")[0] in det.transcripts)
    frac = found / max(len(expressed), 1)
    log(f"{sp.sample}: {found:,}/{len(expressed):,} expressed isoforms found in GTF ({frac:.2%})")
    if frac < cfg["MIN_GTF_MATCH_FRACTION"]:
        raise RuntimeError(
            f"Only {frac:.2%} of the matrix isoforms are in {cfg['GENCODE_GTF']} -- "
            "is this the GTF the matrix was built with?")

    det.detect_all_events()
    det.save_results()
    counts = {k: len(v) for k, v in det.events.items()}
    info = {
        "gtf": str(cfg["GENCODE_GTF"]), "matrix": str(sp.iso_matrix),
        "min_umi": int(cfg["DETECTOR_MIN_UMI"]), "n_expressed_isoforms": len(expressed),
        "n_in_gtf": found, "events": counts, "seconds": round(time.time() - t0, 1),
        "event_files": {et: _file_sig(sp.events_tsv(et)) for et in cfg["EVENT_TYPES"]},
    }
    _atomic_json(sp.detect_done, info)
    update_status(sp, "detect", info)
    log(f"{sp.sample}: detection done in {info['seconds']/60:.1f} min: {counts}")
    return info


# ============================================================================
# Stage 2: matched gene / isoform AnnData
# ============================================================================
def refine_photoreceptor_labels(adata_gene, cfg: dict = CONFIG) -> pd.DataFrame:
    """Only Precursors/Progenitors clusters may become Rods/Cones (v2 rule)."""
    req = {"leiden", "cell_type_simplified", "score_Rod_photoreceptors",
           "score_Cone_photoreceptors"}
    if not req.issubset(adata_gene.obs.columns):
        print(f"photoreceptor refinement skipped; missing {req - set(adata_gene.obs.columns)}")
        adata_gene.obs["cell_type_refined"] = adata_gene.obs["cell_type_simplified"].astype(str)
        return pd.DataFrame()
    obs = adata_gene.obs
    summary = (obs.groupby("leiden", observed=True)
               .agg(current_label=("cell_type_simplified", "first"),
                    rod_score=("score_Rod_photoreceptors", "mean"),
                    cone_score=("score_Cone_photoreceptors", "mean"),
                    n_cells=("cell_type_simplified", "size")))
    summary["refined_label"] = summary["current_label"].astype(str)
    eligible = {"Precursors", "Progenitors", "Photoreceptor_precursors", "Retinal_progenitors"}
    smin, dom = cfg["PHOTORECEPTOR_SCORE_MIN"], cfg["PHOTORECEPTOR_DOMINANCE"]
    for cl, row in summary.iterrows():
        if str(row.current_label) not in eligible:
            continue
        rod, cone = float(row.rod_score), float(row.cone_score)
        if rod >= smin and rod >= dom * max(cone, 0.0):
            summary.loc[cl, "refined_label"] = "Rods"
        elif cone >= smin and cone >= dom * max(rod, 0.0):
            summary.loc[cl, "refined_label"] = "Cones"
    lab = summary["refined_label"].to_dict()
    adata_gene.obs["cell_type_simplified"] = adata_gene.obs["leiden"].map(lab).astype(str)
    adata_gene.obs["cell_type_refined"] = adata_gene.obs["cell_type_simplified"]
    adata_gene.uns["cell_type_annotation_version"] = ANNOTATION_VERSION
    return summary.reset_index()


def _sanitize_for_h5ad(a) -> None:
    for c in a.obs.columns:
        if a.obs[c].dtype == object:
            a.obs[c] = a.obs[c].astype(str)
    a.var = a.var.astype({c: str for c in a.var.columns if a.var[c].dtype == object})


def atomic_write_h5ad(adata, path: Path) -> None:
    path = Path(path)
    tmp = path.with_name(path.stem + ".tmp.h5ad")
    adata.write_h5ad(tmp)
    os.replace(tmp, path)


def qc_config(cfg: dict = CONFIG):
    import sclr
    return sclr.QCConfig(
        min_counts=cfg["MIN_COUNTS"], max_counts=cfg["MAX_COUNTS"],
        min_features=cfg["MIN_FEATURES"], max_features=cfg["MAX_FEATURES"],
        max_pct_mt=cfg["MAX_PCT_MT"], min_cells_per_isoform=cfg["MIN_CELLS_PER_ISOFORM"],
        min_cells_per_feature=cfg["MIN_CELLS_PER_FEATURE"])


def build_matched_adata(sp: SamplePaths, cfg: dict = CONFIG):
    """sclr QC -> common cells -> gene clusters/annotation -> refinement ->
    isoform clusters. Returns (adata_gene, adata_iso) and writes both h5ad."""
    setup_paths(cfg)
    import sclr
    check_inputs(sp, cfg)
    sp.out_dir.mkdir(parents=True, exist_ok=True)
    qc = qc_config(cfg)
    dcfg = sclr.DatasetConfig(
        sample=f"{sp.sample}_{sp.arm}", data_dir=str(sp.iso_dir), kind="gencode",
        iso_index_col="transcript_id",
        iso_matrix_path=str(sp.iso_matrix), iso_features_path=str(sp.iso_ids),
        iso_cells_path=str(sp.iso_cells), iso_metadata_path=str(sp.iso_meta),
        gene_matrix_path=str(sp.gene_matrix), gene_features_path=str(sp.gene_ids),
        gene_cells_path=str(sp.gene_cells))

    g = sclr.load_gene_adata(dcfg)
    i = sclr.load_isoform_adata(dcfg)
    overlap = len(set(g.obs_names) & set(i.obs_names))
    frac = overlap / max(min(g.n_obs, i.n_obs), 1)
    log(f"{sp.sample}: barcode overlap {overlap:,} ({frac:.1%} of the smaller matrix)")
    if frac < cfg["MIN_BARCODE_OVERLAP"]:
        raise RuntimeError("Barcode overlap between gene and isoform matrices is "
                           "unexpectedly small; stopping before QC")

    sclr.compute_qc_metrics(g, modality="gene")
    sclr.compute_qc_metrics(i, modality="isoform")
    g = sclr.filter_adata(g, qc, modality="gene")
    i = sclr.filter_adata(i, qc, modality="isoform")
    common = sorted(set(g.obs_names) & set(i.obs_names))
    if len(common) < 50:
        raise RuntimeError(f"only {len(common)} cells pass QC in both modalities")
    g, i = g[common].copy(), i[common].copy()
    log(f"{sp.sample}: common cells after QC {len(common):,}")

    sclr.standard_pipeline(g, resolution=cfg["RESOLUTION"])
    sclr.annotate_cell_types(g)
    g, i = sclr.match_modalities(g, i)
    ann = refine_photoreceptor_labels(g, cfg)
    if len(ann):
        print(ann.to_string())
    sclr.standard_pipeline(i, resolution=cfg["RESOLUTION"])

    i.obs["iso_leiden"] = i.obs["leiden"].astype(str)
    i.obs["gene_leiden"] = g.obs.loc[i.obs_names, "leiden"].astype(str).to_numpy()
    i.obs["cell_type_simplified"] = g.obs.loc[i.obs_names, "cell_type_simplified"].astype(str).to_numpy()
    i.obs["cell_type_refined"] = i.obs["cell_type_simplified"]
    harm = cfg["CELLTYPE_HARMONIZE"]
    for a in (g, i):
        a.obs["cell_type_harmonized"] = a.obs["cell_type_simplified"].astype(str).replace(harm)
        a.uns["cell_type_annotation_version"] = ANNOTATION_VERSION
    i.obsm["X_umap_gene"] = g[i.obs_names].obsm["X_umap"].copy()

    meta = {
        "sample": sp.sample, "matrix_prefix": str(sp.iso_prefix),
        "gtf": str(cfg["GENCODE_GTF"]), "pipeline_version": PIPELINE_VERSION,
        "qc": {k: cfg[k] for k in ("MIN_COUNTS", "MAX_COUNTS", "MIN_FEATURES", "MAX_FEATURES",
                                   "MAX_PCT_MT", "MIN_CELLS_PER_ISOFORM", "RESOLUTION")},
    }
    i.uns["gencode_as_analysis"] = meta
    g.uns["gencode_as_analysis"] = meta
    for a in (g, i):
        _sanitize_for_h5ad(a)
    atomic_write_h5ad(g, sp.gene_h5ad)
    atomic_write_h5ad(i, sp.iso_h5ad)
    if len(ann):
        ann.to_csv(sp.annotation_summary, sep="\t", index=False)
    info = {"n_cells": int(i.n_obs), "n_isoforms": int(i.n_vars), "n_genes": int(g.n_vars),
            "n_iso_clusters": int(i.obs["leiden"].nunique()),
            "cell_types": i.obs["cell_type_simplified"].value_counts().to_dict()}
    update_status(sp, "matched", info)
    log(f"{sp.sample}: wrote {sp.gene_h5ad.name}, {sp.iso_h5ad.name} "
        f"({i.n_obs:,} cells x {i.n_vars:,} isoforms)")
    return g, i


def load_matched(sp: SamplePaths):
    import anndata as ad
    g = ad.read_h5ad(sp.gene_h5ad)
    i = ad.read_h5ad(sp.iso_h5ad)
    if not i.obs_names.isin(g.obs_names).all():
        raise RuntimeError("matched gene / isoform h5ad have different cells; rebuild 'matched'")
    for col in ("leiden", "cell_type_simplified"):
        if col not in i.obs.columns:
            raise RuntimeError(f"{sp.iso_h5ad} lacks obs[{col!r}]; rebuild 'matched'")
    if "X_umap" not in i.obsm:
        raise RuntimeError(f"{sp.iso_h5ad} lacks X_umap; rebuild 'matched'")
    if "counts" not in i.layers and i.raw is None:
        raise RuntimeError(f"{sp.iso_h5ad} lacks raw counts; rebuild 'matched'")
    return g, i


# ============================================================================
# Stage 3: per-cell PSI + analyzer pickle
# ============================================================================
def counts_view(adata):
    if "counts" in adata.layers:
        return adata.layers["counts"]
    if adata.raw is not None:
        return adata.raw.X
    return adata.X


def raw_var_names(adata) -> pd.Index:
    if "counts" in adata.layers or adata.raw is None:
        return pd.Index(adata.var_names.astype(str))
    return pd.Index(adata.raw.var_names.astype(str))


def split_unique(value) -> List[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    return list(dict.fromkeys(
        t.strip() for t in str(value).split(",")
        if t.strip() and t.strip().lower() not in {"nan", "none"}))


def prepare_events(adata_iso, sp: SamplePaths, cfg: dict = CONFIG) -> Dict[str, pd.DataFrame]:
    """Intersect every event's inclusion/exclusion lists with the matched isoforms,
    drop events missing an arm, recompute UMI support / bulk PSI from the matched
    raw counts, filter by MIN_TOTAL_UMIS, and make event IDs unique."""
    names = raw_var_names(adata_iso)
    present = set(names)
    totals = np.asarray(counts_view(adata_iso).sum(axis=0)).ravel()
    umi = dict(zip(names, totals))
    prepared = {}
    for et in cfg["EVENT_TYPES"]:
        path = sp.events_tsv(et)
        if not path.exists():           # the detector writes no file for 0 events
            prepared[et] = pd.DataFrame(columns=["event_id", "event_type", "gene_id", "gene_name",
                                                 "inclusion_transcripts", "exclusion_transcripts",
                                                 "inclusion_umis", "exclusion_umis",
                                                 "total_umis", "psi"])
            print(f"{et:<4} no event file (0 events)")
            continue
        df = pd.read_csv(path, sep="\t", low_memory=False)
        n0 = len(df)
        inc = [[t for t in split_unique(v) if t in present] for v in df["inclusion_transcripts"]]
        exc = [[t for t in split_unique(v) if t in present] for v in df["exclusion_transcripts"]]
        ok = np.fromiter((bool(a) and bool(b) for a, b in zip(inc, exc)), bool, len(df))
        df = df.loc[ok].copy()
        inc = [v for v, k in zip(inc, ok) if k]
        exc = [v for v, k in zip(exc, ok) if k]
        iu = np.fromiter((sum(umi[t] for t in v) for v in inc), np.float64, len(df))
        eu = np.fromiter((sum(umi[t] for t in v) for v in exc), np.float64, len(df))
        tu = iu + eu
        keep = tu >= cfg["MIN_TOTAL_UMIS"]
        df = df.loc[keep].copy()
        inc = [v for v, k in zip(inc, keep) if k]
        exc = [v for v, k in zip(exc, keep) if k]
        iu, eu, tu = iu[keep], eu[keep], tu[keep]
        df["inclusion_transcripts"] = [",".join(v) for v in inc]
        df["exclusion_transcripts"] = [",".join(v) for v in exc]
        df["n_inclusion_transcripts"] = [len(v) for v in inc]
        df["n_exclusion_transcripts"] = [len(v) for v in exc]
        df["inclusion_umis"] = iu.astype(np.int64)
        df["exclusion_umis"] = eu.astype(np.int64)
        df["total_umis"] = tu.astype(np.int64)
        df["psi"] = np.divide(iu, tu, out=np.zeros_like(iu), where=tu > 0).round(3)

        dup = df["event_id"].duplicated(keep=False)
        if dup.any():
            if {"upstream_exon_end", "downstream_exon_start"}.issubset(df.columns):
                suffix = ("_flanks_" + df["upstream_exon_end"].astype(str)
                          + "_" + df["downstream_exon_start"].astype(str))
                df.loc[dup, "event_id"] += suffix[dup]
            still = df["event_id"].duplicated(keep=False)
            if still.any():
                ordinal = df.groupby("event_id").cumcount().astype(str)
                df.loc[still, "event_id"] += "_row_" + ordinal[still]
        if not df["event_id"].is_unique:
            raise RuntimeError(f"{et} event IDs remain non-unique")
        prepared[et] = df.reset_index(drop=True)
        print(f"{et:<4} raw {n0:>9,} -> measurable/support-filtered {len(df):>9,}")
    return prepared


def calculate_all_event_psi_batched(analyzer, min_cells_expressing=20, batch_size=2_000):
    """Per-cell PSI = inclusion / (inclusion + exclusion) UMIs, via sparse
    isoform->event incidence matrices; keeps events covered in
    >= min_cells_expressing cells. Sets analyzer.psi_matrix."""
    from scipy.sparse import csc_matrix
    X = counts_view(analyzer.adata).tocsr()
    names = raw_var_names(analyzer.adata)
    tx_index = {tx: k for k, tx in enumerate(names)}
    frames = [df.assign(_event_type=et) for et, df in analyzer.events.items() if len(df)]
    if not frames:
        raise RuntimeError("No measurable events")
    catalog = pd.concat(frames, ignore_index=True)
    blocks, kept = [], []
    n = len(catalog)
    print(f"calculating PSI for {n:,} events in batches of {batch_size:,}")
    for start in range(0, n, batch_size):
        stop = min(start + batch_size, n)
        batch = catalog.iloc[start:stop]
        w = len(batch)
        ii, ij, ei, ej = [], [], [], []
        for j, v in enumerate(batch["inclusion_transcripts"]):
            for tx in split_unique(v):
                ii.append(tx_index[tx]); ij.append(j)
        for j, v in enumerate(batch["exclusion_transcripts"]):
            for tx in split_unique(v):
                ei.append(tx_index[tx]); ej.append(j)
        inc_map = csc_matrix((np.ones(len(ii), np.int8), (ii, ij)), shape=(X.shape[1], w))
        exc_map = csc_matrix((np.ones(len(ei), np.int8), (ei, ej)), shape=(X.shape[1], w))
        inc = (X @ inc_map).tocsc()
        exc = (X @ exc_map).tocsc()
        tot = inc + exc
        tot.eliminate_zeros()
        keep = np.asarray(tot.getnnz(axis=0)).ravel() >= min_cells_expressing
        if keep.any():
            inc_d = inc[:, keep].toarray().astype(np.float32, copy=False)
            tot_d = tot[:, keep].toarray().astype(np.float32, copy=False)
            psi = np.full(tot_d.shape, np.nan, dtype=np.float32)
            np.divide(inc_d, tot_d, out=psi, where=tot_d > 0)
            blocks.append(psi.T)
            kept.extend(batch.index.to_numpy()[keep].tolist())
        print(f"  {stop:>9,}/{n:,} events; retained {len(kept):,}", end="\r")
    print()
    if not blocks:
        raise RuntimeError("No events passed the per-cell coverage threshold")
    meta = catalog.loc[kept]
    psi_matrix = pd.DataFrame(np.vstack(blocks), index=meta["event_id"].astype(str),
                              columns=analyzer.adata.obs_names)
    psi_matrix["event_type"] = meta["_event_type"].to_numpy()
    psi_matrix["gene_name"] = meta["gene_name"].to_numpy()
    if not psi_matrix.index.is_unique:
        raise RuntimeError("PSI matrix event IDs are not unique")
    analyzer.psi_matrix = psi_matrix
    print(f"PSI matrix: {psi_matrix.shape[0]:,} events x {analyzer.adata.n_obs:,} cells")
    return psi_matrix


def _save_analyzer(analyzer, path: Path, embed_adata: bool) -> None:
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    adata = analyzer.adata
    if not embed_adata:
        analyzer.adata = None
    try:
        with open(tmp, "wb") as fh:
            pickle.dump(analyzer, fh, protocol=pickle.HIGHEST_PROTOCOL)
    finally:
        analyzer.adata = adata
    os.replace(tmp, path)


def build_analyzer(adata_iso, sp: SamplePaths, cfg: dict = CONFIG, events=None):
    """Same stages as run_complete_analysis, but explicit and batched."""
    setup_paths(cfg)
    import matplotlib.pyplot as plt
    from sc_alternative_splicing_analysis import SingleCellASAnalyzer, plot_top_genes_by_event_count
    from nb_modules import event_analysis as ea

    if not sp.detect_done.exists():
        raise RuntimeError(f"{sp.sample}: run the 'detect' stage first")
    t0 = time.time()
    if events is None:
        events = prepare_events(adata_iso, sp, cfg)
    analyzer = SingleCellASAnalyzer(adata_iso, str(sp.events_prefix), cluster_key=cfg["CLUSTER_KEY"])
    analyzer.events = events
    calculate_all_event_psi_batched(analyzer, cfg["MIN_CELLS_EXPRESSING"], cfg["PSI_BATCH_SIZE"])
    ea.recluster(analyzer, cfg["CLUSTER_KEY"], min_delta_psi=cfg["MIN_DELTA_PSI"],
                 min_cells_per_cluster=cfg["MIN_CELLS_PER_CLUSTER"])
    analyzer.run_metadata = {
        "sample": sp.sample, "pipeline_version": PIPELINE_VERSION,
        "built_at_utc": pd.Timestamp.now(tz="UTC").isoformat(),
        "matrix_prefix": str(sp.iso_prefix), "events_prefix": str(sp.events_prefix),
        "gtf": str(cfg["GENCODE_GTF"]), "matched_h5ad": str(sp.iso_h5ad),
        "matched_h5ad_sig": _file_sig(sp.iso_h5ad),
        "event_files": {et: _file_sig(sp.events_tsv(et)) for et in cfg["EVENT_TYPES"]},
        "n_cells": int(adata_iso.n_obs), "n_isoforms": int(adata_iso.n_vars),
        "annotation_version": adata_iso.uns.get("cell_type_annotation_version"),
        "cluster_key": cfg["CLUSTER_KEY"],
        **{k.lower(): cfg[k] for k in ("MIN_TOTAL_UMIS", "MIN_CELLS_EXPRESSING",
                                       "MIN_DELTA_PSI", "MIN_CELLS_PER_CLUSTER")},
    }
    analyzer.diff_events.to_csv(sp.diff_events_tsv, sep="\t", index=False)
    analyzer.cluster_psi_df.to_csv(sp.cluster_psi_tsv, sep="\t")
    _save_analyzer(analyzer, sp.analyzer_pkl, cfg["PICKLE_EMBED_ADATA"])
    log(f"{sp.sample}: saved {sp.analyzer_pkl} ({sp.analyzer_pkl.stat().st_size/1e9:.2f} GB)")

    if cfg["WRITE_SC_PNGS"]:
        for name, fn in (("heatmap", lambda: analyzer.plot_event_heatmap(top_n=50, figsize=(14, 12))),
                         ("top_genes", lambda: plot_top_genes_by_event_count(analyzer, top_n=20,
                                                                             figsize=(14, 8)))):
            try:
                fig = fn()
                if fig is not None:
                    fig.savefig(f"{sp.sc_prefix}_{name}.png", dpi=200, bbox_inches="tight")
                    plt.close(fig)
            except Exception as exc:  # noqa: BLE001 -- a plot must not lose the pickle
                print(f"{name} plot skipped: {type(exc).__name__}: {exc}")

    info = {"n_events_measurable": {k: len(v) for k, v in events.items()},
            "n_psi_events": int(analyzer.psi_matrix.shape[0]),
            "n_differential": int(len(analyzer.diff_events)),
            "pickle_gb": round(sp.analyzer_pkl.stat().st_size / 1e9, 2),
            "seconds": round(time.time() - t0, 1)}
    update_status(sp, "analyzer", info)
    return analyzer


def load_analyzer(sp: SamplePaths, adata_iso, cfg: dict = CONFIG, strict: bool = True):
    """Unpickle and audit against the current matched h5ad and event tables,
    then attach ``adata_iso`` (the notebook's copy)."""
    setup_paths(cfg)
    import sc_alternative_splicing_analysis  # noqa: F401  (class must be importable)
    with open(sp.analyzer_pkl, "rb") as fh:
        analyzer = pickle.load(fh)
    meta = getattr(analyzer, "run_metadata", {}) or {}
    problems = []
    if meta.get("matrix_prefix") != str(sp.iso_prefix):
        problems.append(f"matrix prefix {meta.get('matrix_prefix')!r} != {str(sp.iso_prefix)!r}")
    if str(getattr(analyzer, "events_prefix", "")) != str(sp.events_prefix):
        problems.append("event prefix differs")
    for et, sig in (meta.get("event_files") or {}).items():
        if sig != _file_sig(sp.events_tsv(et)):
            problems.append(f"{et} event table changed since the analyzer was built")
    cells = pd.Index([c for c in analyzer.psi_matrix.columns if c not in ("event_type", "gene_name")])
    if not cells.equals(adata_iso.obs_names):
        problems.append("PSI cell columns differ from the matched h5ad")
    if meta.get("n_isoforms") not in (None, adata_iso.n_vars):
        problems.append("isoform count differs from the matched h5ad")
    if problems:
        msg = f"{sp.sample}: cached analyzer is stale:\n  " + "\n  ".join(problems)
        if strict:
            raise RuntimeError(msg + "\nRebuild with REBUILD_ANALYZER=True (notebook) or FORCE=analyzer (shell)")
        print("WARNING " + msg)
    analyzer.adata = adata_iso
    return analyzer


# ============================================================================
# Orchestration
# ============================================================================
def run_stages(sample: str, stages=STAGES, cfg: dict = CONFIG, force=(), root=None):
    """Run the requested stages for one sample, skipping finished ones unless
    listed in ``force``. A forced upstream stage forces everything downstream."""
    setup_paths(cfg)
    sp = resolve_sample(sample, cfg, root)
    check_inputs(sp, cfg)
    stages = [s for s in STAGES if s in stages]
    force = set(STAGES if force in ("all", True) else force)
    for k, s in enumerate(STAGES):             # propagate downstream
        if s in force:
            force.update(STAGES[k + 1:])
    log(f"{sp.sample}: {sp.root} ({sp.layout}) -> {sp.out_dir}")
    g = i = None
    for s in stages:
        if sp.stage_done(s) and s not in force:
            log(f"{sp.sample}: {s} already done, skipping")
            continue
        log(f"{sp.sample}: stage {s}")
        if s == "detect":
            run_detector(sp, cfg)
        elif s == "matched":
            g, i = build_matched_adata(sp, cfg)
        elif s == "analyzer":
            if i is None:
                g, i = load_matched(sp)
            build_analyzer(i, sp, cfg)
    log(f"{sp.sample}: finished {', '.join(stages)}")
    return sp


def summarize_samples(cfg: dict = CONFIG) -> pd.DataFrame:
    """One row per discovered sample from the small status / table files."""
    rows = []
    for _, r in discover_samples(cfg).iterrows():
        sp = resolve_sample(r["sample"], cfg, r["root"])
        st = json.loads(sp.status_json.read_text()) if sp.status_json.exists() else {}
        m, a, d = st.get("matched", {}), st.get("analyzer", {}), st.get("detect", {})
        row = {"sample": sp.sample, "root": str(sp.root),
               "n_cells": m.get("n_cells"), "n_isoforms_qc": m.get("n_isoforms"),
               "n_iso_clusters": m.get("n_iso_clusters"),
               "events_detected": sum((d.get("events") or {}).values()) if d else None,
               "events_psi": a.get("n_psi_events"), "events_differential": a.get("n_differential")}
        if sp.diff_events_tsv.exists():
            de = pd.read_csv(sp.diff_events_tsv, sep="\t", usecols=["event_type", "gene_name"])
            row["genes_differential"] = de["gene_name"].nunique()
            for et, n in de["event_type"].value_counts().items():
                row[f"diff_{et}"] = int(n)
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    # `python gencode_as_core.py` lists the discovered samples (used by the shell runner)
    df = discover_samples(CONFIG)
    if os.environ.get("LIST_ONLY_NAMES") == "1":
        print(" ".join(df.loc[~df["duplicate_name"], "sample"]))
    else:
        print(df.to_string(index=False))
