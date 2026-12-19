# sclr — single-cell long-read isoform analysis toolkit

A small, dataset-agnostic Python package factored out of your FLIGHT-seq / 10x
long-read analysis notebooks. It takes the repeated blocks that were scattered
across two large notebooks and turns them into importable, reusable functions.

The design goal: **switching datasets (including GENCODE-only → hybrid) should be
a config change, not a code change.**

---

## Install / import

There's nothing to pip-install — it's a plain package directory. Just make the
parent folder importable:

```python
import sys
sys.path.insert(0, "/path/to/sclr_project")  # the folder that CONTAINS sclr/
import sclr
```

If you'd rather install it properly so `import sclr` works from anywhere, drop a
minimal `pyproject.toml` in `sclr_project/` and run `pip install -e .` (see
*Cleanup suggestions* below).

### Dependencies
`scanpy`, `anndata`, `pandas`, `numpy`, `scipy`, `statsmodels`, `matplotlib`, and
`leidenalg` (for `sc.tl.leiden`). The alternative-splicing wrapper additionally
expects your existing `sc_alternative_splicing_analysis` module to be importable.

---

## The one idea that makes it dataset-agnostic

Everything that differs between samples lives in a `DatasetConfig`:

```python
# GENCODE-only sample
cfg = sclr.DatasetConfig(sample="BD67", data_dir="data/PB457_hifi_reads_BD67")

# hybrid (pigeon + GENCODE) sample — same downstream code afterwards
cfg = sclr.hybrid_config(sample="BD14", data_dir="data/BD14_analysis")
```

`load_isoform_adata(cfg)` reads the matrix quartet, aligns the metadata, and
**stamps `adata.uns['sclr']`** with the schema (modality, gene column, biotype
column, whether it's hybrid). Every downstream function reads that stamp and
branches automatically — so you don't pass "is this hybrid?" flags around, and
the notebook cells are identical for both kinds of sample.

Hybrid is auto-detected from the presence of a `source` column
(pigeon / gencode) in the isoform metadata. You can force it with
`kind="hybrid"` or `kind="gencode"` if you ever need to.

---

## Package layout

| module | what's in it |
|---|---|
| `config.py` | `DatasetConfig`, `hybrid_config()`, `QCConfig`, and the biology constants (`BIOTYPE_SUPERGROUP`, `RETINAL_MARKERS`, category colours, default reference paths). **This is the file you edit to add a new naming scheme or marker panel.** |
| `io.py` | `load_isoform_adata`, `load_gene_adata`, plus the `is_hybrid()` / `gene_col()` helpers that read the `uns` stamp. Handles both metadata layouts (indexed on `transcript_id` or `isoform_id`). |
| `qc.py` | `compute_qc_metrics` (modality-aware) and `filter_adata` — the four near-duplicate filtering blocks from the notebooks consolidated into one function driven by `QCConfig`. |
| `summary.py` | `top_expressed`, `compare_iso_vs_gene`, and the hybrid-only `source_statistics` / `source_by_gene`. All **return tidy DataFrames** instead of only printing. |
| `clustering.py` | `standard_pipeline` (norm→log1p→HVG→scale→PCA→UMAP→Leiden), `annotate_cell_types` (marker scoring + majority vote), `match_modalities`. |
| `variability.py` | `genes_with_n_isoforms`, `isoform_variability` (CV + usage-ratio CV + entropy), `isoform_diversity_by_celltype`. |
| `biotype.py` | the NMD / protein-coding thread: `annotate_biotype_supergroup`, `biotype_summary`, `per_cell_biotype_fractions`, `build_gene_biotype_matrices`, `find_nmd_biased_genes`, `find_cluster_biased_nmd_genes`, plus GTF gene-name helpers. |
| `mane.py` | `annotate_mane`, `mane_counts_summary` (per-gene MANE-Select fraction). |
| `pigeon_biotype.py` | predicts GENCODE-style biotypes for **pigeon isoforms** (which have no `transcript_type`) from the SQANTI3/pigeon classification columns. `predict_pigeon_biotypes` is the entry point; `predict_orfs_for_matrix` is the in-house ORF/NMD fallback for when pigeon ran without a genome FASTA. |
| `gtf.py` | lightweight GTF parsing: `parse_gtf_exons`, `parse_gtf_structures`, `load_hybrid_structures` (resolves transcripts across the pigeon and GENCODE GTFs by source). |
| `plotting.py` | `plot_top_isoforms_umap`, `plot_genes_on_umap`, `plot_gene_isoform_comparison`, `plot_biotype_breakdown`, `plot_source_distribution_by_cluster` — all **return a `Figure`**. |
| `splicing.py` | thin wrappers around your external AS analyzer: `run_analysis` (with caching), `load_analyzer`/`save_analyzer`, `gtf_kwargs_for`. **Does not re-implement the analyzer.** |

`notebooks/sclr_analysis.ipynb` is the clean driver notebook — a thin front-end
that you point at a sample and run top-to-bottom.

---

## Typical flow

```python
cfg        = sclr.DatasetConfig(sample="BD67", data_dir="data/PB457_hifi_reads_BD67")
adata_iso  = sclr.load_isoform_adata(cfg)
adata_gene = sclr.load_gene_adata(cfg)

qc         = sclr.QCConfig()
adata_iso  = sclr.filter_adata(adata_iso,  qc, modality="isoform")
adata_gene = sclr.filter_adata(adata_gene, qc, modality="gene")

sclr.standard_pipeline(adata_gene); sclr.annotate_cell_types(adata_gene)
sclr.standard_pipeline(adata_iso)
adata_gene_m, adata_iso_m = sclr.match_modalities(adata_gene, adata_iso)

sclr.plot_top_isoforms_umap(adata_iso, "RHO")
```

See the notebook for the fully-worked version with biotype/NMD, MANE, and AS.

### Hybrid biotypes (pigeon isoforms)

In a hybrid matrix the GENCODE isoforms carry a `transcript_type` but the pigeon
isoforms don't, so by default they'd all land in the `other` biotype. Give
`annotate_biotype_supergroup` the pigeon classification file and a GENCODE GTF
(for parent-gene biotypes) and the pigeon half gets classified into real
categories using the SQANTI3 `coding` / `ORF_length` / `predicted_NMD` /
`subcategory` columns:

```python
sclr.annotate_biotype_supergroup(
    adata_iso,
    pigeon_classification="data/.../BD67.min10counts_classification.txt",
    gencode_gtf=sclr.DEFAULT_GENCODE_GTF,
)
```

The decision tree (intron-retention → `retained_intron`; no ORF → parent
biotype or `protein_coding_CDS_not_defined`; `predicted_NMD` →
`nonsense_mediated_decay`; else `protein_coding`) is the same one from your
`nnc_biotype.py`, generalised to all pigeon isoforms. If the classification
lacks ORF columns (pigeon was run without the genome FASTA), add
`fasta=...` + `matrix_gtf=...` and they're predicted in-house. If the SQANTI
columns are already merged into `adata.var`, you can omit `pigeon_classification`
entirely — it'll classify straight from `var`. The unified call is stored in
`adata_iso.var['isoform_biotype']`.

---

## What was changed vs. the original notebooks

- **Deduplicated.** `plot_top_isoforms_umap` (defined 3×), the
  iso-vs-gene comparison (3×), the QC block (~4×), and the AS-event plotters (2×)
  are now single definitions.
- **No hard-coded paths in logic.** Every path comes from `DatasetConfig`; the
  reference defaults (GENCODE GTF, MANE files) are named constants in `config.py`.
- **Functions return values.** Summaries return DataFrames and plots return
  Figures, so you can reuse results programmatically instead of re-deriving them.
- **One filtering implementation** driven by `QCConfig`, instead of four
  slightly-divergent pasted copies.
- **Faithful ports.** The biology (biotype supergroups, marker panels, the
  variability scoring weights 0.4/0.3/0.3, Kruskal-Wallis + BH for cluster-biased
  NMD) is copied verbatim — only the packaging changed.

---

## Validation status (please read)

The **core path** (config → load → QC → summary → cluster → variability →
biotype → plotting) is covered by `test_smoke.py`, which generates synthetic
GENCODE and hybrid matrices and runs the whole chain with assertions — it passes
for both cases.

The heavier ported functions (`mane.py`, the cluster-biased NMD statistics,
`splicing.py`'s external-analyzer wrapper) are **faithfully ported but not yet
run against real data here**, because I don't have access to your actual
matrices, GTFs, MANE files, or the `sc_alternative_splicing_analysis` module.
Please smoke-test those three against one real sample and check the numbers
match what your notebooks produced. If anything's off it'll almost certainly be
a column-name mismatch — fixable in `config.py` without touching logic.

---

## Cleanup suggestions (beyond this refactor)

1. **Make it pip-installable.** Add a tiny `pyproject.toml`:
   ```toml
   [project]
   name = "sclr"
   version = "0.1.0"
   dependencies = ["scanpy", "anndata", "pandas", "numpy", "scipy",
                    "statsmodels", "matplotlib", "leidenalg"]
   [build-system]
   requires = ["setuptools"]
   build-backend = "setuptools.build_meta"
   ```
   then `pip install -e .` — now `import sclr` works in any notebook without
   `sys.path` hacks.

2. **Keep config in YAML, not in cells.** A `samples.yaml` with one block per
   sample (paths, QC thresholds) loaded into `DatasetConfig` means a new sample
   is a few lines of data, and your processed samples are self-documenting.

3. **Cache processed objects.** Write the post-clustering AnnData to
   `.h5ad` (`adata.write(...)`) so re-opening a sample is one line instead of
   re-running the pipeline. The AS analyzer already caches via `run_analysis`.

4. **Version-control it.** A git repo for `sclr_project/` (even local) gives you
   history and makes the package shareable with the platform / collaborators.

5. **One notebook per *question*, not per *step*.** Now that the logic is in the
   package, keep the driver notebook as the "standard run", and spin up short,
   disposable notebooks for one-off investigations (e.g. "OTX2 across samples")
   that import `sclr` and reuse the same functions.

6. **Add a couple of real-data assertions** to `test_smoke.py` over time (e.g.
   "BD67 has N cells after QC", "OTX2 MANE-Select fraction ≈ 2.7%") so future
   edits can't silently break known results.

7. **Type the metadata schema once.** If different pipelines emit different
   column names (`associated_gene` vs `gene_name`, `transcript_type` vs
   `transcript_biotype`), set them in `DatasetConfig` per sample rather than
   sprinkling fallbacks through the code.
