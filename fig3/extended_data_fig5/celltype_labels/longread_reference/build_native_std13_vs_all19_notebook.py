
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
from pathlib import Path
import textwrap

import nbformat as nbf


ROOT = Path(f"{_FLIGHTSEQ_DATA}/assignment_mode_comparison")
OUTPUT = ROOT / "outputs" / "native_fc063_std13_vs_all19_comparison.ipynb"


def md(source):
    return nbf.v4.new_markdown_cell(textwrap.dedent(source).strip() + "\n")


def code(source):
    return nbf.v4.new_code_cell(textwrap.dedent(source).strip() + "\n")


nb = nbf.v4.new_notebook()
nb["metadata"] = {
    "kernelspec": {
        "display_name": "scanpy",
        "language": "python",
        "name": "python3",
    },
    "language_info": {"name": "python", "version": "3.12"},
    "analysis": {
        "title": "Native FlightCollapse 0.6.3: std13 versus all19",
        "comparison_unit": "same cells and GTF-derived transcript structures",
    },
}

nb["cells"] = [
    md(
        r'''
        # Native FlightCollapse 0.6.3 — std13 versus all19

        This notebook compares two independently built native FlightCollapse catalogues and count
        matrices:

        - **std13:** 13 samples, 297.6 million reads.
        - **all19:** 19 samples, 426.0 million reads.

        The comparison has two deliberately separate estimands:

        1. **Whole-cohort result:** what changes when both the catalogue and the cohort expand from
           13 to 19 samples?
        2. **Fair shared-cell result:** what changes for the exact same barcodes from the 13 shared
           samples when reads are assigned to the catalogue learned from 13 versus 19 samples?

        Novel-model names such as `NIC_2` and `NNC_4` are catalogue-relative. They are **not** used as
        biological identities. GTF exon coordinates are parsed to construct two stable crosswalks:

        - exact full-exon structure, including transcript ends;
        - exact splice chain, ignoring alternative transcript ends for multi-exon models.

        QC is performed before embeddings, clustering, or expression comparisons. Expensive results
        are cached using an input-and-parameter signature, so rerunning the notebook does not repeat
        matrix streaming unless an input or QC setting changes.
        '''
    ),
    md("## 1 · Imports and configuration"),
    code(
        fr'''
        from pathlib import Path
        import hashlib
        import json
        import os
        import re
        import sys
        import time
        import warnings

        os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba-native-std13-all19")
        os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-native-std13-all19")

        PIPELINE_DIR = Path("{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode_as_pipeline")
        FC_DIR = Path("{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline")
        for path in (PIPELINE_DIR, FC_DIR):
            if str(path) not in sys.path:
                sys.path.insert(0, str(path))

        warnings.filterwarnings("ignore", category=FutureWarning)

        import anndata as ad
        import matplotlib as mpl
        import matplotlib.pyplot as plt
        import numpy as np
        import pandas as pd
        import seaborn as sns
        from IPython.display import display
        from scipy import sparse
        from scipy.stats import pearsonr, spearmanr
        from sklearn.metrics import adjusted_rand_score
        from sklearn.neighbors import NearestNeighbors

        import gencode_as_core as core
        core.setup_paths()
        import atlas_core as ac

        # Publication export policy.  PDF text is stored as editable TrueType glyphs, and every
        # artist that Matplotlib would normally rasterize (notably the large UMAP collections) is
        # switched back to vector form immediately before PDF export.  PNGs remain convenient
        # previews.  Vector UMAP PDFs are intentionally larger, but can be fully edited in
        # Illustrator.
        ILLUSTRATOR_VECTOR_PDF = True
        mpl.rcParams.update(
            {{
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
                "svg.fonttype": "none",
                "text.usetex": False,
                "image.composite_image": False,
            }}
        )
        from matplotlib.figure import Figure

        if not hasattr(Figure, "_savefig_before_illustrator_vector_policy"):
            Figure._savefig_before_illustrator_vector_policy = Figure.savefig

            def _savefig_with_illustrator_vector_policy(self, fname, *args, **kwargs):
                suffix = Path(str(fname)).suffix.lower()
                if ILLUSTRATOR_VECTOR_PDF and suffix == ".pdf":
                    for artist in self.findobj():
                        try:
                            artist.set_rasterized(False)
                        except (AttributeError, TypeError, ValueError):
                            pass
                return Figure._savefig_before_illustrator_vector_policy(
                    self, fname, *args, **kwargs
                )

            Figure.savefig = _savefig_with_illustrator_vector_policy

        pd.set_option("display.width", 220)
        pd.set_option("display.max_columns", 80)
        sns.set_context("notebook")

        MATRIX_SUBDIR = "flightcollapse_063_dedup_no3p_3endfilt_stagefilt"
        PREFIX = "organoids_pooled.3endfilt.stagefilt"

        BUNDLES = {{
            "std13": {{
                "label": "std13 catalogue",
                "root": Path("{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063"),
                "declared_reads_million": 297.6,
            }},
            "all19": {{
                "label": "all19 catalogue",
                "root": Path("{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"),
                "declared_reads_million": 426.0,
            }},
        }}

        for key, bundle in BUNDLES.items():
            directory = bundle["root"] / "pooled" / MATRIX_SUBDIR
            bundle["dir"] = directory
            bundle["files"] = {{
                "mtx": directory / f"{{PREFIX}}_umi_corrected_isoform_matrix.mtx",
                "cells": directory / f"{{PREFIX}}_cells.txt",
                "isoforms": directory / f"{{PREFIX}}_isoforms.txt",
                "iso_meta": directory / f"{{PREFIX}}_isoform_metadata.txt",
                "gtf": directory / f"{{PREFIX}}.gtf",
                "models": directory / f"{{PREFIX}}.models.tsv",
                "summary": directory / f"{{PREFIX}}.summary.md",
                "samples": bundle["root"] / "samples.tsv",
            }}

        EXPECTED_STD13 = {{
            "BD174a", "BD180c", "BD201c", "BD14", "BD166b", "BD206a",
            "BD45_FS_ctrl", "BD46", "BD117c", "BD154", "BD132", "BD176c", "BD209c",
        }}
        EXPECTED_ALL19 = EXPECTED_STD13 | {{
            "BD180c_ribodepleted", "BD67", "BD207a", "BD208a", "BD70", "BD178b",
        }}

        STAGE_REPRODUCIBILITY = pd.DataFrame(
            [
                ("std13", "early", 3, 2), ("std13", "intermediate", 7, 5),
                ("std13", "adult", 3, 2), ("all19", "early", 4, 3),
                ("all19", "intermediate", 11, 8), ("all19", "adult", 4, 3),
            ],
            columns=["catalogue", "stage", "n_samples", "samples_required"],
        )

        QC = {{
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

        REBUILD_STRUCTURES = False
        REBUILD_QC = False
        # This std13 matrix is a newly generated catalogue. The older std13 H5AD
        # is therefore not reused for counts/embeddings; its gene-derived labels
        # can still be transferred later by exact cell barcode.
        REUSE_EXISTING_STD13_ATLAS = False
        RUN_EMBEDDINGS = True
        KNN_K = 20

        EXISTING_STD13_ATLAS = Path(
            "{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline/"
            "native_fc063_stagefilt_standalone/c150a4b13d/native_fc063_stagefilt_qc_atlas.h5ad"
        )
        PRIOR_STD13_ANNOTATED = Path(
            "{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline/"
            "native_fc063_stagefilt_standalone/c150a4b13d/gene_annotation/ee3edda613/"
            "native_fc063_stagefilt_qc_atlas_annotated.h5ad"
        )

        signature = {{
            "qc": QC,
            "files": {{
                label: {{
                    name: [str(path), path.stat().st_size, path.stat().st_mtime_ns]
                    for name, path in bundle["files"].items()
                    if path.exists() and name not in {{"summary"}}
                }}
                for label, bundle in BUNDLES.items()
            }},
        }}
        RUN_TAG = hashlib.sha1(json.dumps(signature, sort_keys=True).encode()).hexdigest()[:10]
        OUT = FC_DIR / "native_std13_vs_all19_comparison" / RUN_TAG
        CACHE = OUT / "cache"
        TAB = OUT / "tables"
        FIG = OUT / "figures"
        for path in (OUT, CACHE, TAB, FIG):
            path.mkdir(parents=True, exist_ok=True)

        print("comparison tag:", RUN_TAG)
        print("outputs ->", OUT)
        '''
    ),
    md(
        r'''
        ## 2 · Input preflight and cohort design

        This cell validates dimensions, sample membership, metadata alignment, and the intended
        nested design. The all19-only samples are explicitly marked because the whole-cohort comparison
        combines catalogue expansion with added chemistry/stage composition.
        '''
    ),
    code(
        r'''
        def mtx_header(path):
            with Path(path).open() as handle:
                for n_header, line in enumerate(handle, start=1):
                    if not line.startswith("%"):
                        return tuple(int(value) for value in line.split()), n_header
            raise ValueError(f"No Matrix Market dimensions found in {path}")


        def read_ids(path):
            return pd.Index(
                pd.read_csv(path, header=None, sep="\t", dtype=str)[0],
                dtype=str,
            )


        def cell_prefix_counts(path):
            counts = {}
            total = 0
            with Path(path).open() as handle:
                for line in handle:
                    sample = line.rstrip("\n").split(":", 1)[0]
                    counts[sample] = counts.get(sample, 0) + 1
                    total += 1
            return pd.Series(counts, name="raw_barcodes", dtype="int64").sort_index(), total


        PREFLIGHT_ROWS = []
        SAMPLE_META = {}
        RAW_SAMPLE_COUNTS = {}
        ISO_IDS = {}
        ISO_META = {}

        for label, bundle in BUNDLES.items():
            missing = [str(path) for path in bundle["files"].values() if not path.is_file()]
            if missing:
                raise FileNotFoundError(f"{label} is incomplete:\n  " + "\n  ".join(missing))

            dims, header_lines = mtx_header(bundle["files"]["mtx"])
            bundle["dims"] = dims
            bundle["header_lines"] = header_lines

            samples = pd.read_csv(bundle["files"]["samples"], sep="\t", low_memory=False)
            samples = samples.set_index("sample", drop=False)
            SAMPLE_META[label] = samples

            raw_counts, n_cell_ids = cell_prefix_counts(bundle["files"]["cells"])
            RAW_SAMPLE_COUNTS[label] = raw_counts
            ids = read_ids(bundle["files"]["isoforms"])
            meta = pd.read_csv(bundle["files"]["iso_meta"], sep="\t", low_memory=False)
            ISO_IDS[label] = ids
            ISO_META[label] = meta

            expected = EXPECTED_STD13 if label == "std13" else EXPECTED_ALL19
            observed = set(samples.index)
            if observed != expected:
                raise RuntimeError(
                    f"{label} sample manifest differs from the intended design; "
                    f"missing={sorted(expected - observed)}, extra={sorted(observed - expected)}"
                )
            if set(raw_counts.index) != expected:
                raise RuntimeError(f"{label}: cell prefixes differ from samples.tsv")
            if dims[0] != n_cell_ids or dims[1] != len(ids):
                raise RuntimeError(
                    f"{label}: matrix {dims[:2]} versus {n_cell_ids:,} cells and {len(ids):,} models"
                )
            if len(meta) != len(ids) or meta["isoform"].duplicated().any():
                raise RuntimeError(f"{label}: isoform metadata is not one-to-one")
            if set(meta["isoform"].astype(str)) != set(ids):
                raise RuntimeError(f"{label}: metadata and matrix isoform IDs differ")

            PREFLIGHT_ROWS.append(
                {
                    "catalogue": label,
                    "samples": len(samples),
                    "declared_reads_M": bundle["declared_reads_million"],
                    "raw_barcodes": dims[0],
                    "stage_filtered_models": dims[1],
                    "matrix_nonzeros": dims[2],
                    "matrix_GB": bundle["files"]["mtx"].stat().st_size / 1e9,
                }
            )

        if not EXPECTED_STD13.issubset(EXPECTED_ALL19):
            raise RuntimeError("std13 is not nested inside all19")

        PREFLIGHT = pd.DataFrame(PREFLIGHT_ROWS).set_index("catalogue")
        PREFLIGHT.to_csv(TAB / "input_preflight.tsv", sep="\t")
        display(PREFLIGHT.round(3))
        display(STAGE_REPRODUCIBILITY)

        cohort = SAMPLE_META["all19"][
            ["sample", "age_week", "stage", "organoid_batch", "condition"]
        ].copy().reset_index(drop=True)
        cohort["in_std13"] = cohort["sample"].isin(EXPECTED_STD13)
        cohort["catalogue_membership"] = np.where(cohort["in_std13"], "shared std13", "all19 only")
        cohort["raw_barcodes"] = cohort["sample"].map(RAW_SAMPLE_COUNTS["all19"])
        cohort.to_csv(TAB / "sample_design.tsv", sep="\t", index=False)
        display(cohort.sort_values(["age_week", "sample"]))

        print("all19-only samples:", ", ".join(sorted(EXPECTED_ALL19 - EXPECTED_STD13)))
        '''
    ),
    md(
        r'''
        ## 3 · Parse GTF structures and construct catalogue crosswalks

        Exact string IDs are audited but never treated as model identity. The parser caches compact
        SHA-1 keys for full exon structures and splice chains. Multi-exon splice-chain keys ignore
        transcript starts and ends; mono-exon keys retain their genomic interval.
        '''
    ),
    code(
        r'''
        TRANSCRIPT_ID_RE = re.compile(r'transcript_id "([^"]+)"')
        GENE_ID_RE = re.compile(r'gene_id "([^"]+)"')
        GENE_NAME_RE = re.compile(r'gene_name "([^"]+)"')


        def sha1_text(value):
            return hashlib.sha1(value.encode()).hexdigest()


        def parse_gtf_structures(gtf_path, cache_path):
            if cache_path.exists() and not REBUILD_STRUCTURES:
                return pd.read_csv(cache_path, sep="\t", dtype=str).set_index("model_id")

            rows = []
            current_id = None
            current_contig = None
            current_strand = None
            current_gene_id = ""
            current_gene_name = ""
            exons = []

            def flush():
                if current_id is None:
                    return
                if not exons:
                    raise RuntimeError(f"{current_id} has no exon rows in {gtf_path}")
                ordered = sorted(exons)
                full_repr = (
                    f"{current_contig}|{current_strand}|"
                    + ",".join(f"{start}-{end}" for start, end in ordered)
                )
                if len(ordered) > 1:
                    junctions = [(ordered[i][1], ordered[i + 1][0]) for i in range(len(ordered) - 1)]
                    chain_repr = (
                        f"{current_contig}|{current_strand}|"
                        + ",".join(f"{left}-{right}" for left, right in junctions)
                    )
                else:
                    chain_repr = f"{current_contig}|{current_strand}|mono|{ordered[0][0]}-{ordered[0][1]}"

                genomic_start = ordered[0][0]
                genomic_end = ordered[-1][1]
                if current_strand == "+":
                    tss, tts = genomic_start, genomic_end
                else:
                    tss, tts = genomic_end, genomic_start

                rows.append(
                    {
                        "model_id": current_id,
                        "contig": current_contig,
                        "strand": current_strand,
                        "gene_id_gtf": current_gene_id,
                        "gene_name_gtf": current_gene_name,
                        "n_exons_gtf": len(ordered),
                        "tss": tss,
                        "tts": tts,
                        "full_key": sha1_text(full_repr),
                        "chain_key": sha1_text(chain_repr),
                    }
                )

            n_lines = 0
            started = time.time()
            with Path(gtf_path).open() as handle:
                for line in handle:
                    if not line or line.startswith("#"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != 9:
                        continue
                    contig, _, feature, start, end, _, strand, _, attributes = fields
                    if feature == "transcript":
                        flush()
                        match = TRANSCRIPT_ID_RE.search(attributes)
                        if match is None:
                            raise RuntimeError(f"Transcript row without transcript_id in {gtf_path}")
                        current_id = match.group(1)
                        current_contig = contig
                        current_strand = strand
                        gene_match = GENE_ID_RE.search(attributes)
                        name_match = GENE_NAME_RE.search(attributes)
                        current_gene_id = gene_match.group(1) if gene_match else ""
                        current_gene_name = name_match.group(1) if name_match else ""
                        exons = []
                    elif feature == "exon":
                        if current_id is None:
                            raise RuntimeError(f"Exon encountered before transcript in {gtf_path}")
                        exons.append((int(start), int(end)))
                    n_lines += 1
                    if n_lines % 2_000_000 == 0:
                        print(f"{Path(gtf_path).name}: {n_lines:,} GTF rows ({time.time()-started:.0f}s)", flush=True)
            flush()

            result = pd.DataFrame(rows)
            result.to_csv(cache_path, sep="\t", index=False, compression="gzip")
            return result.set_index("model_id")


        STRUCTURES = {}
        CATALOGUES = {}
        for label in BUNDLES:
            structure = parse_gtf_structures(
                BUNDLES[label]["files"]["gtf"],
                CACHE / f"{label}_gtf_structures.tsv.gz",
            )
            if set(structure.index) != set(ISO_IDS[label]):
                missing = set(ISO_IDS[label]) - set(structure.index)
                extra = set(structure.index) - set(ISO_IDS[label])
                raise RuntimeError(
                    f"{label}: GTF and matrix feature lists differ; "
                    f"missing={len(missing):,}, extra={len(extra):,}"
                )
            meta = ISO_META[label].set_index("isoform").reindex(structure.index)
            catalogue = structure.join(
                meta[["gene_id", "gene_name", "category", "associated_transcript", "n_exons", "length"]]
            )
            STRUCTURES[label] = structure
            CATALOGUES[label] = catalogue

        std_cat = CATALOGUES["std13"]
        all_cat = CATALOGUES["all19"]

        shared_ids = std_cat.index.intersection(all_cat.index)
        ID_STABILITY = pd.DataFrame(index=shared_ids)
        ID_STABILITY.index.name = "model_id"
        ID_STABILITY["same_full_structure"] = (
            std_cat.loc[shared_ids, "full_key"].to_numpy()
            == all_cat.loc[shared_ids, "full_key"].to_numpy()
        )
        ID_STABILITY["same_splice_chain"] = (
            std_cat.loc[shared_ids, "chain_key"].to_numpy()
            == all_cat.loc[shared_ids, "chain_key"].to_numpy()
        )
        ID_STABILITY["std13_gene"] = std_cat.loc[shared_ids, "gene_name"].to_numpy()
        ID_STABILITY["all19_gene"] = all_cat.loc[shared_ids, "gene_name"].to_numpy()
        ID_STABILITY.to_csv(TAB / "same_id_structure_audit.tsv.gz", sep="\t", compression="gzip")

        std_unique_full = std_cat[~std_cat["full_key"].duplicated(keep=False)].reset_index()
        all_unique_full = all_cat[~all_cat["full_key"].duplicated(keep=False)].reset_index()
        EXACT_CROSSWALK = std_unique_full.merge(
            all_unique_full,
            on="full_key",
            suffixes=("_std13", "_all19"),
            how="inner",
            validate="one_to_one",
        )
        EXACT_CROSSWALK.to_csv(
            TAB / "exact_full_structure_crosswalk.tsv.gz", sep="\t", index=False, compression="gzip"
        )

        std_full = set(std_cat["full_key"])
        all_full = set(all_cat["full_key"])
        std_chain = set(std_cat["chain_key"])
        all_chain = set(all_cat["chain_key"])

        CATALOGUE_OVERLAP = pd.Series(
            {
                "std13_models": len(std_cat),
                "all19_models": len(all_cat),
                "shared_string_ids": len(shared_ids),
                "shared_ids_same_full_structure": int(ID_STABILITY["same_full_structure"].sum()),
                "shared_ids_changed_full_structure": int((~ID_STABILITY["same_full_structure"]).sum()),
                "unique_exact_structures_std13": len(std_full),
                "unique_exact_structures_all19": len(all_full),
                "shared_exact_structures": len(std_full & all_full),
                "std13_only_exact_structures": len(std_full - all_full),
                "all19_only_exact_structures": len(all_full - std_full),
                "unique_splice_chains_std13": len(std_chain),
                "unique_splice_chains_all19": len(all_chain),
                "shared_splice_chains": len(std_chain & all_chain),
                "std13_only_splice_chains": len(std_chain - all_chain),
                "all19_only_splice_chains": len(all_chain - std_chain),
            },
            name="value",
        )
        CATALOGUE_OVERLAP.to_csv(TAB / "catalogue_overlap_summary.tsv", sep="\t", header=True)
        display(CATALOGUE_OVERLAP.to_frame())

        category_counts = pd.concat(
            {
                label: CATALOGUES[label]["category"].astype(str).value_counts()
                for label in BUNDLES
            },
            axis=1,
        ).fillna(0).astype(int)
        category_counts.to_csv(TAB / "catalogue_category_counts.tsv", sep="\t")

        fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
        category_counts.sort_values("all19").plot.barh(ax=axes[0], color=["#2a78d6", "#df7b22"])
        axes[0].set_title("Stage-filtered models by FlightCollapse category")
        axes[0].set_xlabel("models")
        overlap_plot = pd.DataFrame(
            {
                "std13 only": [len(std_full - all_full), len(std_chain - all_chain)],
                "shared": [len(std_full & all_full), len(std_chain & all_chain)],
                "all19 only": [len(all_full - std_full), len(all_chain - std_chain)],
            },
            index=["full exon structure", "splice chain"],
        )
        overlap_plot.plot.barh(stacked=True, ax=axes[1], color=["#2a78d6", "#6c757d", "#df7b22"])
        axes[1].set_title("Structural catalogue overlap")
        axes[1].set_xlabel("unique structures")
        fig.savefig(FIG / "catalogue_composition_and_overlap.pdf", bbox_inches="tight", dpi=300)
        fig.savefig(FIG / "catalogue_composition_and_overlap.png", bbox_inches="tight", dpi=300)
        plt.show()

        print(
            f"Shared string IDs with changed full structure: "
            f"{(~ID_STABILITY['same_full_structure']).sum():,}/{len(ID_STABILITY):,}."
        )
        '''
    ),
    md(
        r'''
        ## 4 · Stream QC and build the two filtered atlases

        Both matrices receive exactly the same cell and feature QC. The matrix files are streamed twice:
        once for raw QC statistics and once to construct the retained sparse matrix. The existing std13
        atlas is reused only when available and compatible; all19 is built here and cached.
        '''
    ),
    code(
        r'''
        def stream_mtx_chunks(bundle):
            yield from pd.read_csv(
                bundle["files"]["mtx"],
                sep=" ",
                header=None,
                skiprows=bundle["header_lines"],
                names=["r", "c", "v"],
                dtype={"r": np.int64, "c": np.int32, "v": np.int32},
                chunksize=QC["CHUNK"],
            )


        def compute_qc_stats(label):
            bundle = BUNDLES[label]
            path = CACHE / f"{label}_raw_qc_stats.npz"
            if path.exists() and not REBUILD_QC:
                data = np.load(path)
                return data["cell_umis"], data["cell_niso"], data["iso_ncell"]

            n_cells, n_isoforms, expected_nnz = bundle["dims"]
            cell_umis = np.zeros(n_cells, dtype=np.int64)
            cell_niso = np.zeros(n_cells, dtype=np.int32)
            iso_ncell = np.zeros(n_isoforms, dtype=np.int32)
            seen = 0
            started = time.time()

            for chunk in stream_mtx_chunks(bundle):
                row = chunk["r"].to_numpy() - 1
                col = chunk["c"].to_numpy() - 1
                value = chunk["v"].to_numpy()
                cell_umis += np.bincount(row, weights=value, minlength=n_cells).astype(np.int64)
                cell_niso += np.bincount(row, minlength=n_cells).astype(np.int32)
                iso_ncell += np.bincount(col, minlength=n_isoforms).astype(np.int32)
                seen += len(chunk)
                print(
                    f"{label} pass 1: {seen:,}/{expected_nnz:,} entries "
                    f"({time.time()-started:.0f}s)", flush=True
                )
            if seen != expected_nnz:
                raise RuntimeError(f"{label}: read {seen:,} entries, expected {expected_nnz:,}")
            np.savez_compressed(
                path, cell_umis=cell_umis, cell_niso=cell_niso, iso_ncell=iso_ncell
            )
            return cell_umis, cell_niso, iso_ncell


        def selected_cell_ids(path, mask):
            selected = []
            with Path(path).open() as handle:
                for i, line in enumerate(handle):
                    if mask[i]:
                        selected.append(line.rstrip("\n"))
            return np.asarray(selected, dtype=str)


        def build_qc_matrix(label, cell_keep, feature_pre):
            bundle = BUNDLES[label]
            n_cells, n_isoforms, expected_nnz = bundle["dims"]
            row_map = np.full(n_cells, -1, dtype=np.int32)
            row_map[np.flatnonzero(cell_keep)] = np.arange(cell_keep.sum(), dtype=np.int32)
            col_map = np.full(n_isoforms, -1, dtype=np.int32)
            col_map[np.flatnonzero(feature_pre)] = np.arange(feature_pre.sum(), dtype=np.int32)
            rows, columns, values = [], [], []
            seen = kept = 0
            started = time.time()

            for chunk in stream_mtx_chunks(bundle):
                row = row_map[chunk["r"].to_numpy() - 1]
                col = col_map[chunk["c"].to_numpy() - 1]
                take = (row >= 0) & (col >= 0)
                rows.append(row[take])
                columns.append(col[take])
                values.append(chunk["v"].to_numpy(dtype=np.float32)[take])
                seen += len(chunk)
                kept += int(take.sum())
                print(
                    f"{label} pass 2: {seen:,}/{expected_nnz:,}; {kept:,} retained "
                    f"({time.time()-started:.0f}s)", flush=True
                )

            matrix = sparse.csr_matrix(
                (np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
                shape=(int(cell_keep.sum()), int(feature_pre.sum())),
                dtype=np.float32,
            )
            matrix.sum_duplicates()
            matrix.eliminate_zeros()
            return matrix


        def make_obs(label, cell_ids, cell_umis, cell_niso, cell_keep):
            obs = pd.DataFrame(index=pd.Index(cell_ids, name="cell_id"))
            split = obs.index.to_series().str.split(":", n=1, expand=True)
            obs["sample"] = split[0].to_numpy()
            obs["barcode"] = split[1].to_numpy()
            obs["total_counts_raw"] = cell_umis[cell_keep]
            obs["n_isoforms_raw"] = cell_niso[cell_keep]
            sample_meta = SAMPLE_META[label].reindex(obs["sample"].to_numpy())
            obs["week"] = pd.to_numeric(sample_meta["age_week"], errors="coerce").to_numpy()
            obs["group"] = sample_meta["stage"].astype(str).to_numpy()
            obs["batch"] = sample_meta["organoid_batch"].astype(str).to_numpy()
            obs["chemistry"] = sample_meta["condition"].astype(str).to_numpy()
            obs["cohort_membership"] = np.where(
                obs["sample"].isin(EXPECTED_STD13), "shared std13", "all19 only"
            )
            obs["cell_type"] = "unannotated"
            return obs


        def make_var(label, feature_pre, feature_keep):
            pre_ids = ISO_IDS[label][feature_pre]
            meta = ISO_META[label].set_index("isoform").reindex(pre_ids)
            meta = meta.iloc[np.flatnonzero(feature_keep)].copy()
            # ISO_IDS comes from a one-column text file whose Series name is the
            # integer 0. Pandas propagates that name through reindex(), but
            # AnnData only permits string (or None) names for .var.index.
            meta.index = pd.Index(meta.index.astype(str), name="model_id")
            structure = STRUCTURES[label].reindex(meta.index)
            for column in ["full_key", "chain_key", "contig", "strand", "tss", "tts", "n_exons_gtf"]:
                meta[column] = structure[column].to_numpy()
            suffix = meta.index.to_series().str.split("|", n=1).str[-1]
            gene = meta["gene_name"].fillna(meta["gene_id"]).astype(object)
            missing_gene = gene.isna() | gene.astype(str).str.strip().isin({"", "nan", "None"})
            gene.loc[missing_gene] = "novel_locus:" + meta.index.to_series().loc[missing_gene].astype(str)
            gene = gene.astype(str)
            meta["transcript_name"] = gene + "|" + suffix.to_numpy()
            meta["associated_gene"] = gene
            meta["transcript_type"] = meta["category"].astype(str)
            return meta


        def attach_structure_columns(label, atlas):
            atlas.obs.index = pd.Index(atlas.obs_names.astype(str), name="cell_id")
            atlas.var.index = pd.Index(atlas.var_names.astype(str), name="model_id")
            structure = STRUCTURES[label].reindex(atlas.var_names)
            if structure["full_key"].isna().any():
                raise RuntimeError(f"{label}: cached atlas contains models absent from its GTF")
            for column in ["full_key", "chain_key", "contig", "strand", "tss", "tts", "n_exons_gtf"]:
                atlas.var[column] = structure[column].to_numpy()
            return atlas


        def qc_by_sample(label, atlas):
            result = pd.concat(
                [
                    RAW_SAMPLE_COUNTS[label].rename("raw_barcodes"),
                    atlas.obs["sample"].value_counts().rename("qc_cells"),
                ],
                axis=1,
            ).fillna(0).astype(int)
            result["retained_fraction"] = result["qc_cells"] / result["raw_barcodes"]
            result = result.join(
                SAMPLE_META[label][["age_week", "stage", "organoid_batch", "condition"]]
            )
            result["catalogue"] = label
            return result


        def load_or_build_atlas(label):
            cache_path = CACHE / f"{label}_qc_atlas.h5ad"
            by_sample_path = TAB / f"{label}_cell_qc_by_sample.tsv"
            if cache_path.exists() and by_sample_path.exists() and not REBUILD_QC:
                return ad.read_h5ad(cache_path), pd.read_csv(by_sample_path, sep="\t", index_col=0)

            if (
                label == "std13" and REUSE_EXISTING_STD13_ATLAS
                and EXISTING_STD13_ATLAS.is_file() and not REBUILD_QC
            ):
                print("Reusing compatible existing std13 QC atlas:", EXISTING_STD13_ATLAS)
                atlas = ad.read_h5ad(EXISTING_STD13_ATLAS)
                if set(atlas.obs["sample"].astype(str)) != EXPECTED_STD13:
                    raise RuntimeError("Existing std13 atlas has the wrong sample set")
                atlas = attach_structure_columns(label, atlas)
                atlas.obs["cohort_membership"] = "shared std13"
                atlas.uns.setdefault("comparison", {})
                atlas.uns["comparison"].update({"catalogue": label, "comparison_tag": RUN_TAG})
                by_sample = qc_by_sample(label, atlas)
                by_sample.to_csv(by_sample_path, sep="\t")
                core._sanitize_for_h5ad(atlas)
                core.atomic_write_h5ad(atlas, cache_path)
                return atlas, by_sample

            cell_umis, cell_niso, iso_ncell = compute_qc_stats(label)
            cell_keep = (
                (cell_umis > QC["MIN_COUNTS"]) & (cell_umis < QC["MAX_COUNTS"])
                & (cell_niso > QC["MIN_FEATURES"]) & (cell_niso < QC["MAX_FEATURES"])
            )
            feature_pre = iso_ncell >= QC["MIN_RAW_CELLS_PER_ISOFORM"]
            if cell_keep.sum() < 50:
                raise RuntimeError(f"{label}: only {cell_keep.sum():,} cells pass QC")

            cell_ids = selected_cell_ids(BUNDLES[label]["files"]["cells"], cell_keep)
            obs = make_obs(label, cell_ids, cell_umis, cell_niso, cell_keep)
            matrix = build_qc_matrix(label, cell_keep, feature_pre)

            overall = np.asarray((matrix > 0).sum(0)).ravel()
            sample_any = np.zeros(matrix.shape[1], dtype=bool)
            for sample in pd.unique(obs["sample"]):
                rows = obs["sample"].to_numpy() == sample
                sample_any |= (
                    np.asarray((matrix[rows] > 0).sum(0)).ravel()
                    >= QC["MIN_QC_CELLS_PER_ISOFORM_SAMPLE"]
                )
            feature_keep = (
                (overall >= QC["MIN_QC_CELLS_PER_ISOFORM_SAMPLE"]) & sample_any
            )
            matrix = matrix[:, np.flatnonzero(feature_keep)].tocsr()
            var = make_var(label, feature_pre, feature_keep)
            obs["total_counts_retained"] = np.asarray(matrix.sum(1)).ravel()
            obs["n_isoforms_retained"] = np.diff(matrix.indptr)
            atlas = ad.AnnData(X=matrix, obs=obs, var=var)

            if RUN_EMBEDDINGS:
                embed_cfg = {
                    "N_PCS": QC["N_PCS"], "N_NEIGHBORS": QC["N_NEIGHBORS"],
                    "UMAP_MIN_DIST": QC["UMAP_MIN_DIST"], "LEIDEN_RES": QC["LEIDEN_RES"],
                    "INTEGRATION": QC["INTEGRATION"], "SEED": QC["SEED"],
                }
                atlas = ac._embed(
                    atlas, min(QC["N_HVG_ISO"], atlas.n_vars - 1), embed_cfg,
                    f"native FlightCollapse 0.6.3 {label}",
                )
            else:
                atlas.layers["counts"] = atlas.X.copy()

            atlas.uns["comparison"] = {
                "catalogue": label,
                "comparison_tag": RUN_TAG,
                "qc_json": json.dumps(QC, sort_keys=True),
                "source_mtx": str(BUNDLES[label]["files"]["mtx"]),
            }
            by_sample = qc_by_sample(label, atlas)
            by_sample.to_csv(by_sample_path, sep="\t")
            # Keep H5AD serialization robust even if a pandas operation has
            # propagated a non-string index name.
            atlas.obs.index = pd.Index(atlas.obs_names.astype(str), name="cell_id")
            atlas.var.index = pd.Index(atlas.var_names.astype(str), name="model_id")
            core._sanitize_for_h5ad(atlas)
            core.atomic_write_h5ad(atlas, cache_path)
            return atlas, by_sample


        ATLAS = {}
        QC_BY_SAMPLE = {}
        for label in ("std13", "all19"):
            ATLAS[label], QC_BY_SAMPLE[label] = load_or_build_atlas(label)
            print(label, ATLAS[label])

        QC_BY_SAMPLE_ALL = pd.concat(QC_BY_SAMPLE.values())
        QC_BY_SAMPLE_ALL.to_csv(TAB / "cell_qc_by_catalogue_and_sample.tsv", sep="\t")
        display(QC_BY_SAMPLE_ALL)
        '''
    ),
    md("## 5 · QC and whole-cohort comparison"),
    code(
        r'''
        ATLAS_SUMMARY = pd.DataFrame(
            {
                label: {
                    "samples": atlas.obs["sample"].nunique(),
                    "qc_cells": atlas.n_obs,
                    "retained_models": atlas.n_vars,
                    "median_UMIs": float(np.median(atlas.obs["total_counts_raw"])),
                    "median_detected_isoforms": float(np.median(atlas.obs["n_isoforms_raw"])),
                    "median_retained_UMIs": float(np.median(atlas.obs["total_counts_retained"])),
                    "median_retained_isoforms": float(np.median(atlas.obs["n_isoforms_retained"])),
                }
                for label, atlas in ATLAS.items()
            }
        ).T
        ATLAS_SUMMARY.to_csv(TAB / "qc_atlas_summary.tsv", sep="\t")
        display(ATLAS_SUMMARY.round(2))

        fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
        colors = {"std13": "#2a78d6", "all19": "#df7b22"}
        for label, atlas in ATLAS.items():
            axes[0, 0].hist(
                np.log10(atlas.obs["total_counts_raw"]), bins=70, density=True,
                histtype="step", linewidth=1.8, color=colors[label], label=label,
            )
            axes[0, 1].hist(
                np.log10(atlas.obs["n_isoforms_raw"]), bins=70, density=True,
                histtype="step", linewidth=1.8, color=colors[label], label=label,
            )
        axes[0, 0].set(xlabel="log10 raw isoform UMIs", ylabel="density", title="QC-passing cells")
        axes[0, 1].set(xlabel="log10 detected raw isoforms", ylabel="density", title="QC-passing cells")
        for ax in axes[0]:
            ax.legend(frameon=False)

        qc_plot = QC_BY_SAMPLE_ALL.reset_index(names="sample")
        sns.barplot(data=qc_plot, y="sample", x="qc_cells", hue="catalogue", ax=axes[1, 0], palette=colors)
        axes[1, 0].set_title("QC-passing cells per sample")
        sns.barplot(
            data=qc_plot, y="sample", x="retained_fraction", hue="catalogue",
            ax=axes[1, 1], palette=colors,
        )
        axes[1, 1].set_title("Fraction of raw barcodes passing QC")
        for ax in axes[1]:
            handles, labels = ax.get_legend_handles_labels()
            ax.legend(handles[:2], labels[:2], frameon=False)
        fig.savefig(FIG / "qc_comparison.pdf", bbox_inches="tight", dpi=300)
        fig.savefig(FIG / "qc_comparison.png", bbox_inches="tight", dpi=300)
        plt.show()
        '''
    ),
    md(
        r'''
        ## 6 · Fair comparison on exact shared QC-passing cells

        This is the primary matrix comparison. Both objects are restricted to the intersection of
        QC-passing barcodes from the 13 shared samples. Counts are compared in two matched spaces:

        - exact full-exon models present after QC in both atlases;
        - splice-chain aggregates, which absorb catalogue-specific transcript-end splitting.
        '''
    ),
    code(
        r'''
        STD = ATLAS["std13"]
        ALL = ATLAS["all19"]

        all_cell_set = set(ALL.obs_names)
        COMMON_CELLS = pd.Index(
            [cell for cell in STD.obs_names if cell in all_cell_set],
            name="cell_id",
        )
        if len(COMMON_CELLS) < 50:
            raise RuntimeError(f"Only {len(COMMON_CELLS)} cells pass QC in both matrices")

        std_pos = STD.obs_names.get_indexer(COMMON_CELLS)
        all_pos = ALL.obs_names.get_indexer(COMMON_CELLS)
        if (std_pos < 0).any() or (all_pos < 0).any():
            raise RuntimeError("Common-cell indexing failed")

        common_by_sample = pd.DataFrame(
            {
                "std13_qc": STD.obs["sample"].value_counts(),
                "all19_qc": ALL.obs.loc[ALL.obs["sample"].isin(EXPECTED_STD13), "sample"].value_counts(),
                "common_qc": pd.Series(
                    [cell.split(":", 1)[0] for cell in COMMON_CELLS]
                ).value_counts(),
            }
        ).fillna(0).astype(int).reindex(sorted(EXPECTED_STD13))
        common_by_sample["std13_only_qc"] = common_by_sample["std13_qc"] - common_by_sample["common_qc"]
        common_by_sample["all19_only_qc"] = common_by_sample["all19_qc"] - common_by_sample["common_qc"]
        common_by_sample.to_csv(TAB / "shared_sample_qc_cell_overlap.tsv", sep="\t")
        display(common_by_sample)

        std_var = STD.var.reset_index(names="model_id_std13")
        all_var = ALL.var.reset_index(names="model_id_all19")
        std_var = std_var[~std_var["full_key"].duplicated(keep=False)]
        all_var = all_var[~all_var["full_key"].duplicated(keep=False)]
        QC_EXACT_CROSSWALK = std_var.merge(
            all_var,
            on="full_key",
            suffixes=("_std13", "_all19"),
            how="inner",
            validate="one_to_one",
        )
        QC_EXACT_CROSSWALK.to_csv(
            TAB / "qc_retained_exact_structure_crosswalk.tsv.gz",
            sep="\t", index=False, compression="gzip",
        )

        std_feature_pos = STD.var_names.get_indexer(QC_EXACT_CROSSWALK["model_id_std13"])
        all_feature_pos = ALL.var_names.get_indexer(QC_EXACT_CROSSWALK["model_id_all19"])
        SX_EXACT = sparse.csr_matrix(
            STD.layers["counts"][std_pos][:, std_feature_pos]
        )
        AX_EXACT = sparse.csr_matrix(
            ALL.layers["counts"][all_pos][:, all_feature_pos]
        )
        EXACT_KEYS = pd.Index(QC_EXACT_CROSSWALK["full_key"].astype(str))


        def aggregate_common_chains(atlas, row_positions, common_keys):
            keys = atlas.var["chain_key"].astype(str).to_numpy()
            keep = np.isin(keys, common_keys)
            feature_positions = np.flatnonzero(keep)
            key_position = pd.Index(common_keys).get_indexer(keys[keep])
            projector = sparse.csr_matrix(
                (
                    np.ones(len(feature_positions), dtype=np.float32),
                    (np.arange(len(feature_positions)), key_position),
                ),
                shape=(len(feature_positions), len(common_keys)),
            )
            counts = sparse.csr_matrix(atlas.layers["counts"][row_positions][:, feature_positions])
            return (counts @ projector).tocsr()


        common_chain_keys = sorted(
            set(STD.var["chain_key"].astype(str))
            & set(ALL.var["chain_key"].astype(str))
        )
        SX_CHAIN = aggregate_common_chains(STD, std_pos, common_chain_keys)
        AX_CHAIN = aggregate_common_chains(ALL, all_pos, common_chain_keys)


        def safe_corr(left, right, method="spearman"):
            left = np.asarray(left, dtype=float)
            right = np.asarray(right, dtype=float)
            ok = np.isfinite(left) & np.isfinite(right)
            if ok.sum() < 3 or np.nanstd(left[ok]) == 0 or np.nanstd(right[ok]) == 0:
                return np.nan
            if method == "pearson":
                return float(pearsonr(left[ok], right[ok]).statistic)
            return float(spearmanr(left[ok], right[ok]).statistic)


        def matrix_agreement(name, left, right):
            cell_left = np.asarray(left.sum(1)).ravel()
            cell_right = np.asarray(right.sum(1)).ravel()
            feature_left = np.asarray(left.sum(0)).ravel()
            feature_right = np.asarray(right.sum(0)).ravel()
            return pd.Series(
                {
                    "space": name,
                    "features": left.shape[1],
                    "cells": left.shape[0],
                    "cell_total_spearman": safe_corr(np.log1p(cell_left), np.log1p(cell_right)),
                    "cell_total_pearson": safe_corr(np.log1p(cell_left), np.log1p(cell_right), "pearson"),
                    "feature_total_spearman": safe_corr(np.log1p(feature_left), np.log1p(feature_right)),
                    "feature_total_pearson": safe_corr(np.log1p(feature_left), np.log1p(feature_right), "pearson"),
                    "std13_total_UMIs": float(cell_left.sum()),
                    "all19_total_UMIs": float(cell_right.sum()),
                }
            )


        MATRIX_AGREEMENT = pd.DataFrame(
            [
                matrix_agreement("exact full structure", SX_EXACT, AX_EXACT),
                matrix_agreement("aggregated splice chain", SX_CHAIN, AX_CHAIN),
            ]
        ).set_index("space")
        MATRIX_AGREEMENT.to_csv(TAB / "shared_cell_matrix_agreement.tsv", sep="\t")
        display(MATRIX_AGREEMENT.round(4))

        CELL_AGREEMENT = pd.DataFrame(index=COMMON_CELLS)
        CELL_AGREEMENT["sample"] = [cell.split(":", 1)[0] for cell in COMMON_CELLS]
        CELL_AGREEMENT["std13_all_retained_UMIs"] = np.asarray(
            STD.layers["counts"][std_pos].sum(1)
        ).ravel()
        CELL_AGREEMENT["all19_all_retained_UMIs"] = np.asarray(
            ALL.layers["counts"][all_pos].sum(1)
        ).ravel()
        CELL_AGREEMENT["std13_exact_common_UMIs"] = np.asarray(SX_EXACT.sum(1)).ravel()
        CELL_AGREEMENT["all19_exact_common_UMIs"] = np.asarray(AX_EXACT.sum(1)).ravel()
        CELL_AGREEMENT["std13_common_chain_UMIs"] = np.asarray(SX_CHAIN.sum(1)).ravel()
        CELL_AGREEMENT["all19_common_chain_UMIs"] = np.asarray(AX_CHAIN.sum(1)).ravel()
        CELL_AGREEMENT.to_csv(
            TAB / "shared_cell_count_agreement.tsv.gz", sep="\t", compression="gzip"
        )

        fig, axes = plt.subplots(2, 2, figsize=(10, 9), constrained_layout=True)
        plot_pairs = [
            ("std13_all_retained_UMIs", "all19_all_retained_UMIs", "All retained catalogue models"),
            ("std13_exact_common_UMIs", "all19_exact_common_UMIs", "Exact shared exon structures"),
            ("std13_common_chain_UMIs", "all19_common_chain_UMIs", "Shared splice-chain aggregates"),
        ]
        for ax, (xcol, ycol, title) in zip(axes.ravel()[:3], plot_pairs):
            x = np.log10(CELL_AGREEMENT[xcol].to_numpy() + 1)
            y = np.log10(CELL_AGREEMENT[ycol].to_numpy() + 1)
            ax.hexbin(x, y, gridsize=55, mincnt=1, bins="log", cmap="viridis")
            lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
            ax.plot([lo, hi], [lo, hi], color="#d62728", linewidth=1)
            ax.set(xlabel=f"std13 log10(UMIs+1)", ylabel=f"all19 log10(UMIs+1)", title=title)
        sample_ratio = CELL_AGREEMENT.groupby("sample").apply(
            lambda frame: np.median(
                (frame["all19_common_chain_UMIs"] + 1)
                / (frame["std13_common_chain_UMIs"] + 1)
            ),
            include_groups=False,
        ).sort_values()
        axes[1, 1].barh(sample_ratio.index, sample_ratio.values, color="#6c757d")
        axes[1, 1].axvline(1, color="#d62728", linewidth=1)
        axes[1, 1].set(xlabel="median all19/std13 chain-count ratio", title="Per shared sample")
        fig.savefig(FIG / "shared_cell_count_concordance.pdf", bbox_inches="tight", dpi=300)
        fig.savefig(FIG / "shared_cell_count_concordance.png", bbox_inches="tight", dpi=300)
        plt.show()

        # Chain matrices are no longer needed; release them before marker analysis.
        del SX_CHAIN, AX_CHAIN
        '''
    ),
    md("## 7 · Independent embeddings and neighbourhood stability"),
    code(
        r'''
        if not RUN_EMBEDDINGS:
            print("RUN_EMBEDDINGS=False: skipping embedding comparison")
        else:
            stage_colors = {"early": "#4c78a8", "intermediate": "#f2a541", "adult": "#8b5a2b"}
            membership_colors = {"shared std13": "#2a78d6", "all19 only": "#df7b22"}

            def scatter_umap(ax, atlas, color_key, palette, title):
                key = "X_umap_integrated" if "X_umap_integrated" in atlas.obsm else "X_umap_unintegrated"
                coordinates = np.asarray(atlas.obsm[key])
                values = atlas.obs[color_key].astype(str).to_numpy()
                order = list(dict.fromkeys(values))
                for value in order:
                    mask = values == value
                    ax.scatter(
                        coordinates[mask, 0], coordinates[mask, 1], s=2, alpha=0.65,
                        color=palette.get(value, "#9aa3ab"), rasterized=True, label=value,
                    )
                ax.set(title=title, xticks=[], yticks=[])
                ax.legend(frameon=False, markerscale=4, fontsize=8)

            fig, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
            scatter_umap(axes[0, 0], STD, "group", stage_colors, "std13 · stage")
            scatter_umap(axes[0, 1], ALL, "group", stage_colors, "all19 · stage")
            scatter_umap(
                axes[1, 0], STD, "cohort_membership", membership_colors,
                "std13 · cohort membership",
            )
            scatter_umap(
                axes[1, 1], ALL, "cohort_membership", membership_colors,
                "all19 · shared versus added samples",
            )
            fig.savefig(FIG / "independent_umaps.pdf", bbox_inches="tight", dpi=300)
            fig.savefig(FIG / "independent_umaps.png", bbox_inches="tight", dpi=300)
            plt.show()

            def representation(atlas, positions):
                for key in ("X_pca_harmony", "X_pca"):
                    if key in atlas.obsm:
                        return np.asarray(atlas.obsm[key])[positions]
                raise KeyError(f"No PCA representation in {atlas}")

            std_rep = representation(STD, std_pos)
            all_rep = representation(ALL, all_pos)
            k = min(KNN_K, len(COMMON_CELLS) - 1)
            std_neighbors = NearestNeighbors(n_neighbors=k + 1).fit(std_rep).kneighbors(return_distance=False)[:, 1:]
            all_neighbors = NearestNeighbors(n_neighbors=k + 1).fit(all_rep).kneighbors(return_distance=False)[:, 1:]
            neighbor_overlap = np.asarray(
                [len(set(left) & set(right)) / k for left, right in zip(std_neighbors, all_neighbors)]
            )

            EMBEDDING_AGREEMENT = pd.Series(
                {
                    "common_cells": len(COMMON_CELLS),
                    "knn_k": k,
                    "mean_knn_overlap": float(neighbor_overlap.mean()),
                    "median_knn_overlap": float(np.median(neighbor_overlap)),
                    "cluster_ARI": float(
                        adjusted_rand_score(
                            STD.obs.iloc[std_pos]["leiden_integrated"].astype(str),
                            ALL.obs.iloc[all_pos]["leiden_integrated"].astype(str),
                        )
                    ),
                },
                name="value",
            )
            EMBEDDING_AGREEMENT.to_csv(TAB / "shared_cell_embedding_agreement.tsv", sep="\t", header=True)
            display(EMBEDDING_AGREEMENT.to_frame())

            knn_table = pd.DataFrame(
                {
                    "sample": [cell.split(":", 1)[0] for cell in COMMON_CELLS],
                    "knn_overlap": neighbor_overlap,
                },
                index=COMMON_CELLS,
            )
            knn_table.to_csv(TAB / "shared_cell_knn_overlap.tsv.gz", sep="\t", compression="gzip")
            display(knn_table.groupby("sample")["knn_overlap"].agg(["count", "mean", "median"]))
        '''
    ),
    md(
        r'''
        ## 8 · Optional cell-type and isoform-marker stability on shared cells

        Existing gene-derived labels from the completed std13 analysis are used only on exact shared
        barcodes. No label is inferred for the six all19-only samples here. Marker stability is evaluated
        on exact structurally matched models using the same cells and labels in both matrices, eliminating
        cohort-composition confounding. This is an effect-size screen, not a formal pseudobulk DTU test.
        '''
    ),
    code(
        r'''
        HAS_SHARED_ANNOTATION = PRIOR_STD13_ANNOTATED.is_file()
        if not HAS_SHARED_ANNOTATION:
            print("Optional annotation file not found; skipping marker-stability analysis:")
            print(PRIOR_STD13_ANNOTATED)
        else:
            annotated = ad.read_h5ad(PRIOR_STD13_ANNOTATED, backed="r")
            label_series = pd.Series(
                annotated.obs["cell_type"].astype(str).to_numpy(),
                index=annotated.obs_names.astype(str),
                name="cell_type",
            )
            annotated.file.close()

            COMMON_LABELS = label_series.reindex(COMMON_CELLS)
            label_ok = COMMON_LABELS.notna() & ~COMMON_LABELS.isin(
                ["Gene_QC_fail", "Unknown", "Immune_cells"]
            )
            label_counts = COMMON_LABELS[label_ok].value_counts()
            CELLTYPE_ORDER_SHARED = [
                cell_type for cell_type, count in label_counts.items() if count >= 50
            ]
            analysis_mask = label_ok & COMMON_LABELS.isin(CELLTYPE_ORDER_SHARED)
            use_rows = np.flatnonzero(analysis_mask.to_numpy())
            labels = COMMON_LABELS.iloc[use_rows].astype(str).to_numpy()
            display(label_counts.to_frame("shared_cells"))

            def lognorm_counts(matrix):
                matrix = sparse.csr_matrix(matrix, dtype=np.float32).copy()
                library = np.asarray(matrix.sum(1)).ravel()
                matrix = sparse.diags((1e4 / np.maximum(library, 1)).astype(np.float32)) @ matrix
                matrix = matrix.tocsr()
                matrix.data = np.log1p(matrix.data)
                return matrix

            def grouped_stats(matrix, labels, categories):
                matrix = sparse.csr_matrix(matrix)
                binary = matrix.copy()
                binary.data = np.ones_like(binary.data)
                codes = pd.Index(categories).get_indexer(labels)
                membership = sparse.csr_matrix(
                    (
                        np.ones(len(labels), dtype=np.float32),
                        (codes, np.arange(len(labels))),
                    ),
                    shape=(len(categories), len(labels)),
                )
                n = np.asarray(membership.sum(1)).ravel()
                sums = np.asarray((membership @ matrix).todense())
                detected = np.asarray((membership @ binary).todense())
                total = sums.sum(0)
                total_detected = detected.sum(0)
                mean_in = sums / np.maximum(n, 1)[:, None]
                mean_out = (total[None, :] - sums) / np.maximum(len(labels) - n, 1)[:, None]
                pct_in = detected / np.maximum(n, 1)[:, None]
                pct_out = (
                    (total_detected[None, :] - detected)
                    / np.maximum(len(labels) - n, 1)[:, None]
                )
                with np.errstate(divide="ignore", invalid="ignore"):
                    log2fc = np.log2(
                        (np.expm1(mean_in) + 1e-9) / (np.expm1(mean_out) + 1e-9)
                    )
                score = log2fc * (pct_in - pct_out)
                return {
                    "mean_in": mean_in, "mean_out": mean_out,
                    "pct_in": pct_in, "pct_out": pct_out,
                    "log2fc": log2fc, "score": score, "n": n,
                }

            std_stats = grouped_stats(
                lognorm_counts(SX_EXACT[use_rows]), labels, CELLTYPE_ORDER_SHARED
            )
            all_stats = grouped_stats(
                lognorm_counts(AX_EXACT[use_rows]), labels, CELLTYPE_ORDER_SHARED
            )

            marker_rows = []
            detail_rows = []
            for i, cell_type in enumerate(CELLTYPE_ORDER_SHARED):
                std_marker = (
                    (std_stats["log2fc"][i] >= 1.0)
                    & (std_stats["pct_in"][i] >= 0.15)
                    & ((std_stats["pct_in"][i] - std_stats["pct_out"][i]) >= 0.05)
                )
                all_marker = (
                    (all_stats["log2fc"][i] >= 1.0)
                    & (all_stats["pct_in"][i] >= 0.15)
                    & ((all_stats["pct_in"][i] - all_stats["pct_out"][i]) >= 0.05)
                )
                top_std = set(np.flatnonzero(std_marker)[
                    np.argsort(std_stats["score"][i, std_marker])[::-1][:100]
                ])
                top_all = set(np.flatnonzero(all_marker)[
                    np.argsort(all_stats["score"][i, all_marker])[::-1][:100]
                ])
                union = std_marker | all_marker
                marker_rows.append(
                    {
                        "cell_type": cell_type,
                        "n_cells": int(std_stats["n"][i]),
                        "std13_markers": int(std_marker.sum()),
                        "all19_markers": int(all_marker.sum()),
                        "shared_markers": int((std_marker & all_marker).sum()),
                        "marker_jaccard": float(
                            (std_marker & all_marker).sum() / max((std_marker | all_marker).sum(), 1)
                        ),
                        "top100_overlap": len(top_std & top_all),
                        "log2fc_spearman": safe_corr(
                            std_stats["log2fc"][i, union], all_stats["log2fc"][i, union]
                        ),
                    }
                )

                top_union = sorted(
                    top_std | top_all,
                    key=lambda j: max(std_stats["score"][i, j], all_stats["score"][i, j]),
                    reverse=True,
                )
                for j in top_union:
                    model = QC_EXACT_CROSSWALK.iloc[j]
                    detail_rows.append(
                        {
                            "cell_type": cell_type,
                            "full_key": EXACT_KEYS[j],
                            "std13_model_id": model["model_id_std13"],
                            "all19_model_id": model["model_id_all19"],
                            "gene": model.get("gene_name_std13", ""),
                            "category_std13": model.get("category_std13", ""),
                            "category_all19": model.get("category_all19", ""),
                            "std13_log2fc": std_stats["log2fc"][i, j],
                            "all19_log2fc": all_stats["log2fc"][i, j],
                            "std13_pct_in": std_stats["pct_in"][i, j],
                            "all19_pct_in": all_stats["pct_in"][i, j],
                            "std13_score": std_stats["score"][i, j],
                            "all19_score": all_stats["score"][i, j],
                            "std13_top100": j in top_std,
                            "all19_top100": j in top_all,
                        }
                    )

            MARKER_STABILITY = pd.DataFrame(marker_rows).set_index("cell_type")
            MARKER_DETAIL = pd.DataFrame(detail_rows)
            MARKER_STABILITY.to_csv(TAB / "shared_cell_marker_stability.tsv", sep="\t")
            MARKER_DETAIL.to_csv(
                TAB / "shared_cell_top_marker_details.tsv.gz",
                sep="\t", index=False, compression="gzip",
            )
            display(MARKER_STABILITY.round(3))

            fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
            MARKER_STABILITY[["marker_jaccard", "top100_overlap"]].plot.bar(ax=axes[0], secondary_y="top100_overlap")
            axes[0].set_title("Exact-model marker stability")
            axes[0].set_ylabel("marker-set Jaccard")
            axes[1].scatter(
                MARKER_STABILITY["log2fc_spearman"], MARKER_STABILITY["top100_overlap"],
                s=45, color="#6c757d",
            )
            for cell_type, row in MARKER_STABILITY.iterrows():
                axes[1].annotate(cell_type, (row["log2fc_spearman"], row["top100_overlap"]), fontsize=7)
            axes[1].set(
                xlabel="std13 versus all19 marker log2FC Spearman",
                ylabel="top-100 exact-model overlap",
                title="Cell-type marker concordance",
            )
            fig.savefig(FIG / "shared_cell_marker_stability.pdf", bbox_inches="tight", dpi=300)
            fig.savefig(FIG / "shared_cell_marker_stability.png", bbox_inches="tight", dpi=300)
            plt.show()

            del std_stats, all_stats
        '''
    ),
    md(
        r'''
        ## 9 · all19-only sample context

        These summaries are descriptive rather than a catalogue-only comparison. The added samples
        include altered chemistries and therefore should not be interpreted as biological replication
        of the std13 cohort without explicit covariate modelling.
        '''
    ),
    code(
        r'''
        extra_mask = ALL.obs["sample"].isin(EXPECTED_ALL19 - EXPECTED_STD13)
        ALL19_EXTRA_SUMMARY = (
            ALL.obs.loc[extra_mask]
            .groupby(["sample", "group", "week", "chemistry"], observed=True)
            .agg(
                qc_cells=("sample", "size"),
                median_raw_UMIs=("total_counts_raw", "median"),
                median_raw_isoforms=("n_isoforms_raw", "median"),
                median_retained_UMIs=("total_counts_retained", "median"),
                median_retained_isoforms=("n_isoforms_retained", "median"),
            )
            .reset_index()
        )
        ALL19_EXTRA_SUMMARY.to_csv(TAB / "all19_only_sample_summary.tsv", sep="\t", index=False)
        display(ALL19_EXTRA_SUMMARY)

        if RUN_EMBEDDINGS:
            key = "X_umap_integrated" if "X_umap_integrated" in ALL.obsm else "X_umap_unintegrated"
            xy = np.asarray(ALL.obsm[key])
            fig, ax = plt.subplots(figsize=(8, 7), constrained_layout=True)
            ax.scatter(xy[~extra_mask, 0], xy[~extra_mask, 1], s=2, color="#d0d4d8", alpha=0.35,
                       rasterized=True, label="shared std13 samples")
            palette = dict(zip(sorted(EXPECTED_ALL19 - EXPECTED_STD13), sns.color_palette("tab10", 6)))
            for sample in sorted(EXPECTED_ALL19 - EXPECTED_STD13):
                mask = ALL.obs["sample"].astype(str).to_numpy() == sample
                ax.scatter(xy[mask, 0], xy[mask, 1], s=4, alpha=0.75, rasterized=True,
                           color=palette[sample], label=sample)
            ax.set(title="all19 embedding · added samples", xticks=[], yticks=[])
            ax.legend(frameon=False, markerscale=4, fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
            fig.savefig(FIG / "all19_only_samples_umap.pdf", bbox_inches="tight", dpi=300)
            fig.savefig(FIG / "all19_only_samples_umap.png", bbox_inches="tight", dpi=300)
            plt.show()
        '''
    ),
    md(
        r'''
        ## 10 · Cell-type-specific sample outliers within age bins

        This section uses single-cell information to stratify the data, but defines the outlier unit
        as a **sample × cell type pseudobulk**. This is more stable than calling individual sparse
        cells outliers. Cells from the 13 shared samples retain their exact prior gene-derived label;
        labels for the six all19-only samples are transferred by distance-weighted kNN in the
        integrated PCA space. Leave-one-sample-out accuracy and transfer confidence are reported
        before any outlier result.

        Two complementary distances are calculated against a leave-one-sample-out peer centroid:

        - gene expression: `1 - Pearson r` on up to 2,000 variable genes after aggregating isoforms;
        - isoform usage: mean within-gene total-variation distance among sufficiently covered genes.

        Scores are ranked only within the same age bin and cell type. At least three samples are
        required, so the `w31–32` bin in grouping 1 is shown as non-evaluable rather than being
        over-interpreted from its two samples.
        '''
    ),
    code(
        r'''
        OUTLIER_K = 31
        OUTLIER_MIN_CONFIDENCE = 0.60
        OUTLIER_MIN_CELLS = 30
        OUTLIER_BAD_LABELS = {"Gene_QC_fail", "Unknown", "Immune_cells"}


        def distance_weighted_knn_vote(reference_rep, reference_labels, query_rep, classes, k=31):
            k = min(k, len(reference_rep))
            nn = NearestNeighbors(n_neighbors=k, n_jobs=-1).fit(reference_rep)
            distance, neighbor = nn.kneighbors(query_rep)
            label_code = classes.get_indexer(reference_labels)[neighbor]
            weight = 1.0 / (distance + 1e-3)
            votes = np.zeros((len(query_rep), len(classes)), dtype=np.float32)
            rows = np.repeat(np.arange(len(query_rep)), k)
            np.add.at(votes, (rows, label_code.ravel()), weight.ravel())
            best = votes.argmax(axis=1)
            confidence = votes[np.arange(len(votes)), best] / np.maximum(votes.sum(axis=1), 1e-9)
            return classes[best].to_numpy(), confidence


        if not PRIOR_STD13_ANNOTATED.is_file():
            raise FileNotFoundError(
                "Cell-type outlier analysis requires the prior annotated std13 H5AD: "
                f"{PRIOR_STD13_ANNOTATED}"
            )

        outlier_rep_key = "X_pca_harmony" if "X_pca_harmony" in ALL.obsm else "X_pca"
        OUTLIER_REP = np.asarray(ALL.obsm[outlier_rep_key], dtype=np.float32)
        outlier_reference = ad.read_h5ad(PRIOR_STD13_ANNOTATED, backed="r")
        OUTLIER_REFERENCE_LABELS = pd.Series(
            outlier_reference.obs["cell_type"].astype(str).to_numpy(),
            index=outlier_reference.obs_names.astype(str),
            name="cell_type",
        )
        outlier_reference.file.close()
        OUTLIER_REFERENCE_LABELS = OUTLIER_REFERENCE_LABELS[
            ~OUTLIER_REFERENCE_LABELS.isin(OUTLIER_BAD_LABELS)
        ]
        outlier_reference_pos = ALL.obs_names.get_indexer(OUTLIER_REFERENCE_LABELS.index)
        found = outlier_reference_pos >= 0
        OUTLIER_REFERENCE_LABELS = OUTLIER_REFERENCE_LABELS.iloc[np.flatnonzero(found)]
        outlier_reference_pos = outlier_reference_pos[found]
        OUTLIER_CLASSES = pd.Index(
            OUTLIER_REFERENCE_LABELS.value_counts().index, name="cell_type"
        )

        # Leave one complete shared sample out at a time to audit label-transfer reliability.
        outlier_reference_sample = (
            ALL.obs.iloc[outlier_reference_pos]["sample"].astype(str).to_numpy()
        )
        transfer_validation_rows = []
        for sample in sorted(set(outlier_reference_sample)):
            train = outlier_reference_sample != sample
            test = ~train
            predicted, predicted_confidence = distance_weighted_knn_vote(
                OUTLIER_REP[outlier_reference_pos[train]],
                OUTLIER_REFERENCE_LABELS.iloc[np.flatnonzero(train)].to_numpy(),
                OUTLIER_REP[outlier_reference_pos[test]],
                OUTLIER_CLASSES,
                OUTLIER_K,
            )
            truth = OUTLIER_REFERENCE_LABELS.iloc[np.flatnonzero(test)].to_numpy()
            transfer_validation_rows.append(
                {
                    "sample": sample,
                    "n_cells": len(truth),
                    "accuracy": np.mean(predicted == truth),
                    "median_confidence": np.median(predicted_confidence),
                    "fraction_confidence_ge_0.60": np.mean(
                        predicted_confidence >= OUTLIER_MIN_CONFIDENCE
                    ),
                }
            )
        OUTLIER_TRANSFER_VALIDATION = pd.DataFrame(transfer_validation_rows)
        OUTLIER_TRANSFER_VALIDATION.to_csv(
            TAB / "celltype_transfer_loso_validation.tsv", sep="\t", index=False
        )

        # Preserve exact reference calls; predict only cells without a usable exact label.
        outlier_cell_type = np.full(ALL.n_obs, "", dtype=object)
        outlier_confidence = np.zeros(ALL.n_obs, dtype=np.float32)
        outlier_source = np.full(ALL.n_obs, "knn_transfer", dtype=object)
        outlier_cell_type[outlier_reference_pos] = OUTLIER_REFERENCE_LABELS.to_numpy()
        outlier_confidence[outlier_reference_pos] = 1.0
        outlier_source[outlier_reference_pos] = "exact_reference"
        outlier_query_pos = np.flatnonzero(outlier_cell_type == "")
        outlier_cell_type[outlier_query_pos], outlier_confidence[outlier_query_pos] = (
            distance_weighted_knn_vote(
                OUTLIER_REP[outlier_reference_pos],
                OUTLIER_REFERENCE_LABELS.to_numpy(),
                OUTLIER_REP[outlier_query_pos],
                OUTLIER_CLASSES,
                OUTLIER_K,
            )
        )
        ALL.obs["outlier_cell_type"] = outlier_cell_type
        ALL.obs["outlier_annotation_confidence"] = outlier_confidence
        ALL.obs["outlier_annotation_source"] = outlier_source
        ALL.obs[
            ["sample", "week", "outlier_cell_type", "outlier_annotation_confidence",
             "outlier_annotation_source"]
        ].to_csv(
            TAB / "all19_celltype_labels.tsv.gz", sep="\t", compression="gzip"
        )

        OUTLIER_TRANSFER_CONFIDENCE = (
            ALL.obs.groupby("sample", observed=True)["outlier_annotation_confidence"]
            .agg(
                n_cells="size",
                median_confidence="median",
                fraction_confidence_ge_0_60=lambda x: np.mean(x >= OUTLIER_MIN_CONFIDENCE),
            )
        )
        OUTLIER_TRANSFER_CONFIDENCE.to_csv(
            TAB / "celltype_transfer_confidence_by_sample.tsv", sep="\t"
        )
        display(OUTLIER_TRANSFER_VALIDATION.round(3))
        display(OUTLIER_TRANSFER_CONFIDENCE.round(3))
        '''
    ),
    code(
        r'''
        OUTLIER_MIN_GENE_UMIS = 20
        OUTLIER_TOP_VARIABLE_GENES = 2_000


        def outlier_age_group_1(week):
            week = int(week)
            if week <= 21:
                return "early_w20_21"
            if week <= 29:
                return "w26_29"
            if week <= 32:
                return "w31_32"
            return "adult_w38"


        def outlier_age_group_2(week):
            week = int(week)
            if week <= 21:
                return "early_w20_21"
            if week <= 32:
                return "intermediate_w26_32"
            return "adult_w38"


        def outlier_robust_z(values):
            values = np.asarray(values, dtype=float)
            median = np.nanmedian(values)
            mad = np.nanmedian(np.abs(values - median))
            if not np.isfinite(mad) or mad == 0:
                return np.full(len(values), np.nan)
            return (values - median) / (1.4826 * mad)


        outlier_usable = outlier_confidence >= OUTLIER_MIN_CONFIDENCE
        OUTLIER_PROFILES = (
            ALL.obs.loc[outlier_usable]
            .groupby(["sample", "outlier_cell_type"], observed=True)
            .size()
            .rename("n_cells")
            .reset_index()
            .rename(columns={"outlier_cell_type": "cell_type"})
        )
        OUTLIER_PROFILES = (
            OUTLIER_PROFILES.loc[OUTLIER_PROFILES["n_cells"] >= OUTLIER_MIN_CELLS]
            .copy()
            .reset_index(drop=True)
        )
        OUTLIER_PROFILES["profile_id"] = (
            OUTLIER_PROFILES["sample"].astype(str)
            + "|" + OUTLIER_PROFILES["cell_type"].astype(str)
        )
        outlier_profile_lookup = pd.Series(
            np.arange(len(OUTLIER_PROFILES)), index=OUTLIER_PROFILES["profile_id"]
        )
        outlier_cell_profile_id = (
            ALL.obs["sample"].astype(str)
            + "|" + pd.Series(outlier_cell_type, index=ALL.obs_names)
        )
        outlier_profile_code = (
            outlier_profile_lookup.reindex(outlier_cell_profile_id)
            .fillna(-1).astype(int).to_numpy()
        )
        aggregate_cells = outlier_usable & (outlier_profile_code >= 0)
        aggregate_position = np.flatnonzero(aggregate_cells)
        outlier_membership = sparse.csr_matrix(
            (
                np.ones(len(aggregate_position), dtype=np.float32),
                (outlier_profile_code[aggregate_position], aggregate_position),
            ),
            shape=(len(OUTLIER_PROFILES), ALL.n_obs),
        )
        OUTLIER_ISOFORM_PB = (
            outlier_membership @ sparse.csr_matrix(ALL.layers["counts"])
        ).tocsr()

        outlier_sample_design = (
            ALL.obs[["sample", "week"]].drop_duplicates("sample").set_index("sample")
        )
        OUTLIER_PROFILES["week"] = (
            OUTLIER_PROFILES["sample"].map(outlier_sample_design["week"]).astype(int)
        )
        OUTLIER_PROFILES["age_group_1"] = OUTLIER_PROFILES["week"].map(
            outlier_age_group_1
        )
        OUTLIER_PROFILES["age_group_2"] = OUTLIER_PROFILES["week"].map(
            outlier_age_group_2
        )
        OUTLIER_PROFILES.to_csv(
            TAB / "sample_celltype_profile_sizes.tsv", sep="\t", index=False
        )

        # Convert the native isoform counts to gene counts without requiring another matrix.
        outlier_gene_name = ALL.var["associated_gene"].astype(str)
        outlier_gene_name = outlier_gene_name.mask(
            outlier_gene_name.isin({"", "nan", "None"}), ALL.var_names.astype(str)
        )
        outlier_gene_code, OUTLIER_GENE_LEVELS = pd.factorize(
            outlier_gene_name, sort=True
        )
        OUTLIER_GENE_LEVELS = pd.Index(OUTLIER_GENE_LEVELS, name="gene")
        outlier_isoform_to_gene = sparse.csr_matrix(
            (
                np.ones(ALL.n_vars, dtype=np.float32),
                (np.arange(ALL.n_vars), outlier_gene_code),
            ),
            shape=(ALL.n_vars, len(OUTLIER_GENE_LEVELS)),
        )
        OUTLIER_GENE_PB = (OUTLIER_ISOFORM_PB @ outlier_isoform_to_gene).tocsr()
        outlier_gene_dense = OUTLIER_GENE_PB.toarray().astype(np.float32)
        outlier_gene_logcpm = np.log1p(
            outlier_gene_dense
            * (1e6 / np.maximum(outlier_gene_dense.sum(axis=1), 1))[:, None]
        )

        # Select variable genes within each cell type so cell-type identity cannot drive distance.
        outlier_variable_gene = {}
        for cell_type_name in OUTLIER_PROFILES["cell_type"].unique():
            idx = np.flatnonzero(
                OUTLIER_PROFILES["cell_type"].to_numpy() == cell_type_name
            )
            eligible_gene = outlier_gene_dense[idx].sum(axis=0) >= 100
            variance = np.var(outlier_gene_logcpm[idx], axis=0)
            candidates = np.flatnonzero(eligible_gene & np.isfinite(variance))
            outlier_variable_gene[cell_type_name] = candidates[
                np.argsort(variance[candidates])[::-1][:OUTLIER_TOP_VARIABLE_GENES]
            ]

        outlier_iso_dense = OUTLIER_ISOFORM_PB.toarray().astype(np.float32)
        outlier_gene_isoform_count = np.bincount(
            outlier_gene_code, minlength=len(OUTLIER_GENE_LEVELS)
        )
        outlier_metric_rows = []
        for grouping in ("age_group_1", "age_group_2"):
            for cell_type_name in OUTLIER_PROFILES["cell_type"].unique():
                ct_idx = np.flatnonzero(
                    OUTLIER_PROFILES["cell_type"].to_numpy() == cell_type_name
                )
                selected_gene = outlier_variable_gene[cell_type_name]
                for i in ct_idx:
                    age_bin = OUTLIER_PROFILES.loc[i, grouping]
                    peers = ct_idx[
                        (OUTLIER_PROFILES.loc[ct_idx, grouping].to_numpy() == age_bin)
                        & (ct_idx != i)
                    ]
                    group_n = len(peers) + 1
                    gene_r = np.nan
                    isoform_tvd = np.nan
                    n_tvd_genes = 0
                    if len(peers) >= 1:
                        sample_vector = outlier_gene_logcpm[i, selected_gene]
                        peer_vector = np.median(
                            outlier_gene_logcpm[peers][:, selected_gene], axis=0
                        )
                        if np.std(sample_vector) > 0 and np.std(peer_vector) > 0:
                            gene_r = float(np.corrcoef(sample_vector, peer_vector)[0, 1])

                        sample_gene_count = outlier_gene_dense[i]
                        peer_gene_count = outlier_gene_dense[peers]
                        sample_usage = np.divide(
                            outlier_iso_dense[i], sample_gene_count[outlier_gene_code],
                            out=np.full(ALL.n_vars, np.nan, dtype=np.float32),
                            where=(
                                sample_gene_count[outlier_gene_code]
                                >= OUTLIER_MIN_GENE_UMIS
                            ),
                        )
                        peer_usage = np.divide(
                            outlier_iso_dense[peers],
                            peer_gene_count[:, outlier_gene_code],
                            out=np.full(
                                (len(peers), ALL.n_vars), np.nan, dtype=np.float32
                            ),
                            where=(
                                peer_gene_count[:, outlier_gene_code]
                                >= OUTLIER_MIN_GENE_UMIS
                            ),
                        )
                        peer_usage_n = np.sum(np.isfinite(peer_usage), axis=0)
                        peer_usage_mean = np.divide(
                            np.nansum(peer_usage, axis=0), peer_usage_n,
                            out=np.full(ALL.n_vars, np.nan, dtype=np.float32),
                            where=peer_usage_n > 0,
                        )
                        valid_isoform = (
                            np.isfinite(sample_usage) & np.isfinite(peer_usage_mean)
                        )
                        absolute_difference = np.zeros(ALL.n_vars, dtype=np.float32)
                        absolute_difference[valid_isoform] = np.abs(
                            sample_usage[valid_isoform]
                            - peer_usage_mean[valid_isoform]
                        )
                        tvd_by_gene = 0.5 * np.bincount(
                            outlier_gene_code,
                            weights=absolute_difference,
                            minlength=len(OUTLIER_GENE_LEVELS),
                        )
                        peer_gene_coverage = np.sum(
                            peer_gene_count >= OUTLIER_MIN_GENE_UMIS, axis=0
                        )
                        valid_gene = (
                            (sample_gene_count >= OUTLIER_MIN_GENE_UMIS)
                            & (peer_gene_coverage >= min(2, len(peers)))
                            & (outlier_gene_isoform_count >= 2)
                        )
                        n_tvd_genes = int(valid_gene.sum())
                        if n_tvd_genes:
                            isoform_tvd = float(np.mean(tvd_by_gene[valid_gene]))

                    outlier_metric_rows.append(
                        {
                            "grouping": grouping,
                            "sample": OUTLIER_PROFILES.loc[i, "sample"],
                            "week": int(OUTLIER_PROFILES.loc[i, "week"]),
                            "age_bin": age_bin,
                            "cell_type": cell_type_name,
                            "n_cells": int(OUTLIER_PROFILES.loc[i, "n_cells"]),
                            "group_n_samples": group_n,
                            "outlier_eligible": group_n >= 3,
                            "gene_pearson_r": gene_r,
                            "gene_distance": (
                                1.0 - gene_r if np.isfinite(gene_r) else np.nan
                            ),
                            "isoform_usage_tvd": isoform_tvd,
                            "n_isoform_usage_genes": n_tvd_genes,
                        }
                    )

        CELLTYPE_OUTLIER_METRICS = pd.DataFrame(outlier_metric_rows)
        for column in [
            "gene_distance_percentile", "isoform_tvd_percentile",
            "gene_distance_robust_z", "isoform_tvd_robust_z",
        ]:
            CELLTYPE_OUTLIER_METRICS[column] = np.nan
        for _, idx in CELLTYPE_OUTLIER_METRICS.groupby(
            ["grouping", "age_bin", "cell_type"], observed=True
        ).groups.items():
            idx = np.asarray(list(idx), dtype=int)
            if len(idx) < 3:
                continue
            for value_col, pct_col, z_col in [
                ("gene_distance", "gene_distance_percentile", "gene_distance_robust_z"),
                ("isoform_usage_tvd", "isoform_tvd_percentile", "isoform_tvd_robust_z"),
            ]:
                values = CELLTYPE_OUTLIER_METRICS.loc[idx, value_col]
                CELLTYPE_OUTLIER_METRICS.loc[idx, pct_col] = (
                    values.rank(method="average", pct=True).to_numpy()
                )
                CELLTYPE_OUTLIER_METRICS.loc[idx, z_col] = outlier_robust_z(
                    values.to_numpy()
                )
        CELLTYPE_OUTLIER_METRICS["combined_outlier_percentile"] = (
            CELLTYPE_OUTLIER_METRICS[
                ["gene_distance_percentile", "isoform_tvd_percentile"]
            ].mean(axis=1, skipna=False)
        )
        CELLTYPE_OUTLIER_METRICS.to_csv(
            TAB / "celltype_agebin_outlier_metrics.tsv", sep="\t", index=False
        )
        '''
    ),
    code(
        r'''
        outlier_eligible_metrics = CELLTYPE_OUTLIER_METRICS.loc[
            CELLTYPE_OUTLIER_METRICS["outlier_eligible"]
            & CELLTYPE_OUTLIER_METRICS["combined_outlier_percentile"].notna()
        ]
        SAMPLE_OUTLIER_SUMMARY = (
            outlier_eligible_metrics
            .groupby(["grouping", "sample", "week"], observed=True)
            .agg(
                n_cell_types=("cell_type", "size"),
                median_outlier_percentile=("combined_outlier_percentile", "median"),
                mean_outlier_percentile=("combined_outlier_percentile", "mean"),
                max_outlier_percentile=("combined_outlier_percentile", "max"),
                fraction_celltypes_top20=(
                    "combined_outlier_percentile", lambda x: np.mean(x >= 0.8)
                ),
                median_gene_r=("gene_pearson_r", "median"),
                median_isoform_tvd=("isoform_usage_tvd", "median"),
            )
            .reset_index()
            .sort_values(
                ["grouping", "median_outlier_percentile"],
                ascending=[True, False],
            )
        )
        SAMPLE_OUTLIER_SUMMARY.to_csv(
            TAB / "sample_agebin_outlier_summary.tsv", sep="\t", index=False
        )

        # A six-class core view avoids rankings being driven by rare, uncertain transfers.
        OUTLIER_CORE_CELL_TYPES = [
            "Muller_glia", "Precursors", "Rod_photoreceptors",
            "Cone_photoreceptors", "Bipolar_cells", "Amacrine_cells",
        ]
        CORE_SAMPLE_OUTLIER_SUMMARY = (
            outlier_eligible_metrics.loc[
                outlier_eligible_metrics["cell_type"].isin(OUTLIER_CORE_CELL_TYPES)
            ]
            .groupby(["grouping", "sample", "week"], observed=True)
            .agg(
                n_core_cell_types=("cell_type", "size"),
                median_outlier_percentile=("combined_outlier_percentile", "median"),
                mean_outlier_percentile=("combined_outlier_percentile", "mean"),
                fraction_core_celltypes_top20=(
                    "combined_outlier_percentile", lambda x: np.mean(x >= 0.8)
                ),
                median_gene_r=("gene_pearson_r", "median"),
                median_isoform_tvd=("isoform_usage_tvd", "median"),
            )
            .reset_index()
            .sort_values(
                ["grouping", "median_outlier_percentile"],
                ascending=[True, False],
            )
        )
        CORE_SAMPLE_OUTLIER_SUMMARY.to_csv(
            TAB / "sample_agebin_outlier_summary_core_celltypes.tsv",
            sep="\t", index=False,
        )
        display(CORE_SAMPLE_OUTLIER_SUMMARY.round(3))

        outlier_sample_order = (
            outlier_sample_design.reset_index()
            .sort_values(["week", "sample"])["sample"].astype(str).tolist()
        )
        outlier_celltype_order = (
            OUTLIER_PROFILES.groupby("cell_type")["n_cells"]
            .sum().sort_values(ascending=False).index.tolist()
        )
        fig, axes = plt.subplots(2, 1, figsize=(14, 12), constrained_layout=True)
        for ax, grouping in zip(axes, ["age_group_1", "age_group_2"]):
            heatmap_data = CELLTYPE_OUTLIER_METRICS.loc[
                CELLTYPE_OUTLIER_METRICS["grouping"] == grouping
            ].pivot(
                index="sample", columns="cell_type",
                values="combined_outlier_percentile",
            ).reindex(index=outlier_sample_order, columns=outlier_celltype_order)
            sns.heatmap(
                heatmap_data, ax=ax, cmap="magma", vmin=0, vmax=1,
                linewidths=0.25, linecolor="white",
                cbar_kws={"label": "within-age-bin outlier percentile"},
            )
            ax.set_title(f"Cell-type-specific sample outliers · {grouping}")
            ax.set(xlabel="cell type", ylabel="sample")
        fig.savefig(FIG / "celltype_agebin_outlier_heatmaps.pdf", bbox_inches="tight", dpi=300)
        fig.savefig(FIG / "celltype_agebin_outlier_heatmaps.png", bbox_inches="tight", dpi=300)
        plt.show()

        fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
        for ax, grouping in zip(axes, ["age_group_1", "age_group_2"]):
            plot_data = CORE_SAMPLE_OUTLIER_SUMMARY.loc[
                CORE_SAMPLE_OUTLIER_SUMMARY["grouping"] == grouping
            ].sort_values("median_outlier_percentile")
            ax.barh(
                plot_data["sample"], plot_data["median_outlier_percentile"],
                color="#59636e",
            )
            ax.axvline(0.8, color="#c43c39", linestyle="--", linewidth=1)
            ax.set(
                xlim=(0, 1), xlabel="median percentile across core cell types",
                title=grouping,
            )
        fig.savefig(FIG / "sample_agebin_outlier_summary.pdf", bbox_inches="tight", dpi=300)
        fig.savefig(FIG / "sample_agebin_outlier_summary.png", bbox_inches="tight", dpi=300)
        plt.show()
        '''
    ),
    md(
        r'''
        ## 11 · Standard marker panels and sample-consistent marker discovery

        The curated retinal marker panels are read from the same annotation metadata that supplied
        the reference cell labels. Gene counts are reconstructed by summing native isoform-model
        counts, so no separate all19 gene matrix is required. The first heatmap shows row-scaled
        marker-gene expression; the second shows the fraction of cells detecting each marker.

        The discovery part then calls sample-consistent one-versus-rest markers for the confident
        all19 cell-type labels. Isoform-specific candidates must be enriched at isoform level while
        their aggregated parent gene changes by less than 0.5 log2-fold. This is a descriptive
        candidate screen; Wilcoxon testing is intentionally disabled because the biological
        replicate is the organoid/sample, not the cell.
        '''
    ),
    code(
        r'''
        import atlas_compare as cmp
        import atlas_heatmaps as hm
        import atlas_plots as apl

        # atlas_heatmaps uses imshow by default, which remains a bitmap even inside a PDF.  During
        # those heatmap calls only, render each matrix as a vector QuadMesh instead.  This keeps
        # individual heatmap tiles, labels and colour bars editable in Illustrator.
        from matplotlib.axes import Axes

        if not hasattr(hm, "_plot_heatmap_before_vector_pdf_policy"):
            hm._plot_heatmap_before_vector_pdf_policy = hm.plot_heatmap

            def _vector_heatmap_imshow(
                axis, matrix, cmap=None, norm=None, aspect=None, interpolation=None, **kwargs
            ):
                values = np.ma.asarray(matrix)
                n_rows, n_columns = values.shape
                mesh = axis.pcolormesh(
                    np.arange(n_columns + 1) - 0.5,
                    np.arange(n_rows + 1) - 0.5,
                    values,
                    cmap=cmap,
                    norm=norm,
                    shading="flat",
                    rasterized=False,
                )
                axis.set_xlim(-0.5, n_columns - 0.5)
                axis.set_ylim(n_rows - 0.5, -0.5)
                if aspect is not None:
                    axis.set_aspect(aspect)
                return mesh

            def _plot_heatmap_as_vector_tiles(*args, **kwargs):
                original_imshow = Axes.imshow
                Axes.imshow = _vector_heatmap_imshow
                try:
                    return hm._plot_heatmap_before_vector_pdf_policy(*args, **kwargs)
                finally:
                    Axes.imshow = original_imshow

            hm.plot_heatmap = _plot_heatmap_as_vector_tiles

        MARKER_CELLTYPE_ORDER = [
            "Precursors", "Progenitors", "Rod_photoreceptors", "Cone_photoreceptors",
            "Bipolar_cells", "Amacrine_cells", "Horizontal_cells",
            "Retinal_ganglion_cells", "Muller_glia", "Glia", "RPE_cells",
            "Vascular", "Cycling_cells",
        ]
        MARKER_CORE_CELLTYPES = [
            "Precursors", "Rod_photoreceptors", "Cone_photoreceptors",
            "Bipolar_cells", "Amacrine_cells", "Muller_glia",
        ]
        MARKER_CFG = {
            **cmp.CONFIG,
            "MK_MIN_LOG2FC": 1.0,
            "MK_MIN_PCT_IN": 0.15,
            "MK_MIN_PCT_DIFF": 0.05,
            "MK_MIN_SAMPLE_CONSISTENCY": 0.70,
            "MK_MIN_SAMPLES": 3,
            "MK_MIN_CELLS_SAMPLE": 10,
            "GENE_STABLE_LOG2FC": 0.5,
        }
        MARKER_HEATMAP_CFG = {
            **hm.CONFIG,
            "CELLTYPE_ORDER": MARKER_CELLTYPE_ORDER,
            "MIN_GENE_UMIS": 30,
            "STYLES": [("minmax", "Reds"), ("zscore", "coolwarm")],
            "ONE_ISOFORM_PER_GENE": True,
            "ROW_LABELS": True,
            "MAX_ROW_LABELS": 140,
            "FORMATS": ("pdf", "png"),
        }
        MARKER_HEATMAP_OUT = OUT / "marker_heatmaps"
        MARKER_HEATMAP_OUT.mkdir(parents=True, exist_ok=True)

        # Make the transferred labels available to the standard plotting functions.
        ALL.obs["cell_type"] = pd.Categorical(outlier_cell_type)
        ALL.obs["week_true"] = pd.to_numeric(ALL.obs["week"], errors="coerce")
        marker_reference = ad.read_h5ad(PRIOR_STD13_ANNOTATED, backed="r")
        marker_reference_labels = pd.Series(
            marker_reference.obs["cell_type"].astype(str).to_numpy(),
            index=marker_reference.obs_names.astype(str),
        )
        marker_reference.file.close()
        STD.obs["cell_type"] = pd.Categorical(
            marker_reference_labels.reindex(STD.obs_names).fillna("Unknown").astype(str)
        )
        STD.obs["week_true"] = pd.to_numeric(STD.obs["week"], errors="coerce")


        def native_gene_atlas(iso_ad):
            counts = sparse.csr_matrix(iso_ad.layers["counts"])
            genes = iso_ad.var["associated_gene"].astype(str)
            genes = genes.mask(genes.isin({"", "nan", "None"}), iso_ad.var_names.astype(str))
            gene_levels, gene_inverse = np.unique(genes.to_numpy(), return_inverse=True)
            projector = sparse.csr_matrix(
                (
                    np.ones(iso_ad.n_vars, dtype=np.float32),
                    (np.arange(iso_ad.n_vars), gene_inverse),
                ),
                shape=(iso_ad.n_vars, len(gene_levels)),
            )
            gene_counts = (counts @ projector).tocsr()
            library = np.asarray(counts.sum(1)).ravel()
            gene_log = (
                sparse.diags((1e4 / np.maximum(library, 1)).astype(np.float32))
                @ gene_counts
            ).tocsr()
            gene_log.data = np.log1p(gene_log.data)
            gene_ad = ad.AnnData(
                X=gene_log,
                obs=iso_ad.obs.copy(),
                var=pd.DataFrame(index=pd.Index(gene_levels, name="gene")),
            )
            gene_ad.layers["counts"] = gene_counts
            for key in ("X_umap_integrated", "X_umap_unintegrated"):
                if key in iso_ad.obsm:
                    gene_ad.obsm[key] = np.asarray(iso_ad.obsm[key])
            return gene_ad


        NATIVE_GENE_ATLAS = {
            "std13": native_gene_atlas(STD),
            "all19": native_gene_atlas(ALL),
        }
        NATIVE_ISOFORM_ATLAS = {"std13": STD, "all19": ALL}
        NATIVE_GTF = {
            "std13": BUNDLES["std13"]["files"]["gtf"],
            "all19": BUNDLES["all19"]["files"]["gtf"],
        }
        '''
    ),
    code(
        r'''
        # Curated panels used by the prior gene-based annotation.
        marker_annotation = ad.read_h5ad(PRIOR_STD13_ANNOTATED, backed="r")
        MARKER_PANELS_RAW = {
            key: [str(gene) for gene in values]
            for key, values in marker_annotation.uns["gene_annotation"]["marker_panels"].items()
        }
        marker_annotation.file.close()
        PANEL_TO_FINAL_LABEL = {
            "Photoreceptor_precursors": "Precursors",
            "Retinal_progenitors": "Progenitors",
            "Vascular_endothelium": "Vascular",
            "Astrocytes": "Glia",
            "Microglia": "Immune_cells",
        }

        marker_gene_ad = NATIVE_GENE_ATLAS["all19"]
        marker_labels = np.where(
            outlier_confidence >= OUTLIER_MIN_CONFIDENCE,
            outlier_cell_type,
            "__exclude__",
        )
        marker_ct_order = [
            cell_type for cell_type in MARKER_CELLTYPE_ORDER
            if np.sum(marker_labels == cell_type) >= 50
        ]
        marker_ct_code = pd.Index(marker_ct_order).get_indexer(marker_labels)
        marker_ok = marker_ct_code >= 0
        marker_membership = sparse.csr_matrix(
            (
                np.ones(marker_ok.sum(), dtype=np.float32),
                (marker_ct_code[marker_ok], np.flatnonzero(marker_ok)),
            ),
            shape=(len(marker_ct_order), ALL.n_obs),
        )
        marker_n = np.asarray(marker_membership.sum(1)).ravel()
        marker_binary = marker_gene_ad.layers["counts"].copy()
        marker_binary.data = np.ones_like(marker_binary.data)
        marker_mean = (marker_membership @ marker_gene_ad.X).toarray() / marker_n[:, None]
        marker_detected = (marker_membership @ marker_binary).toarray() / marker_n[:, None]

        marker_panel_rows = []
        for panel, genes in MARKER_PANELS_RAW.items():
            target = PANEL_TO_FINAL_LABEL.get(panel, panel)
            for gene in genes:
                marker_panel_rows.append(
                    {"panel": panel, "target_cell_type": target, "gene": gene}
                )
        MARKER_PANEL_ROWS = pd.DataFrame(marker_panel_rows)
        MARKER_PANEL_ROWS["present"] = MARKER_PANEL_ROWS["gene"].isin(
            marker_gene_ad.var_names
        )
        marker_present = MARKER_PANEL_ROWS.loc[MARKER_PANEL_ROWS["present"]].copy()
        marker_pos = marker_gene_ad.var_names.get_indexer(marker_present["gene"])
        marker_values = marker_mean[:, marker_pos].T
        marker_detection = marker_detected[:, marker_pos].T
        marker_row_mean = marker_values.mean(axis=1, keepdims=True)
        marker_row_sd = marker_values.std(axis=1, keepdims=True)
        marker_z = (marker_values - marker_row_mean) / np.maximum(marker_row_sd, 1e-6)

        marker_score_rows = []
        for i, row in marker_present.reset_index(drop=True).iterrows():
            for j, cell_type in enumerate(marker_ct_order):
                marker_score_rows.append(
                    {
                        "panel": row["panel"],
                        "target_cell_type": row["target_cell_type"],
                        "gene": row["gene"],
                        "cell_type": cell_type,
                        "mean_log1p_cp10k": marker_values[i, j],
                        "row_zscore": marker_z[i, j],
                        "fraction_detected": marker_detection[i, j],
                    }
                )
        MARKER_PANEL_SCORES = pd.DataFrame(marker_score_rows)
        MARKER_PANEL_SCORES.to_csv(
            TAB / "curated_marker_panel_scores.tsv", sep="\t", index=False
        )
        MARKER_PANEL_ROWS.to_csv(
            TAB / "curated_marker_panel_availability.tsv", sep="\t", index=False
        )

        row_labels = (
            marker_present["panel"].astype(str) + " · " + marker_present["gene"].astype(str)
        ).tolist()
        fig_height = max(10, 0.25 * len(row_labels))
        fig, axes = plt.subplots(
            1, 2, figsize=(20, fig_height), constrained_layout=True,
            gridspec_kw={"width_ratios": [1, 1]},
        )
        sns.heatmap(
            marker_z, ax=axes[0], cmap="coolwarm", center=0, vmin=-2.5, vmax=2.5,
            xticklabels=marker_ct_order, yticklabels=row_labels,
            cbar_kws={"label": "row z-score of mean log1p CP10k"},
        )
        sns.heatmap(
            marker_detection, ax=axes[1], cmap="viridis", vmin=0, vmax=1,
            xticklabels=marker_ct_order, yticklabels=False,
            cbar_kws={"label": "fraction of cells detected"},
        )
        block_ends = marker_present.groupby("panel", sort=False).size().cumsum().to_numpy()[:-1]
        for ax in axes:
            for y in block_ends:
                ax.axhline(y, color="white", linewidth=1.2)
            ax.tick_params(axis="x", rotation=45)
            ax.set_xlabel("confident transferred / reference cell type")
        axes[0].set_ylabel("annotation panel · marker gene")
        axes[0].set_title("Curated retinal marker panels · relative expression")
        axes[1].set_title("Curated retinal marker panels · detection")
        fig.savefig(FIG / "curated_marker_gene_heatmaps.pdf", bbox_inches="tight", dpi=300)
        fig.savefig(FIG / "curated_marker_gene_heatmaps.png", bbox_inches="tight", dpi=220)
        plt.show()

        missing_marker_genes = MARKER_PANEL_ROWS.loc[~MARKER_PANEL_ROWS["present"]]
        print(
            f"curated marker panel: {marker_present['gene'].nunique()} genes present; "
            f"{missing_marker_genes['gene'].nunique()} absent"
        )
        display(missing_marker_genes)
        '''
    ),
    code(
        r'''
        # Sample-consistent discovered gene and isoform markers.
        marker_labels = np.where(
            outlier_confidence >= OUTLIER_MIN_CONFIDENCE,
            outlier_cell_type,
            "__exclude__",
        )
        marker_ct_order = [
            cell_type for cell_type in MARKER_CELLTYPE_ORDER
            if np.sum(marker_labels == cell_type) >= 50
        ]
        marker_iso_stats = cmp.cluster_stats(
            cmp.lognorm(ALL), marker_labels, ALL.obs["sample"],
            MARKER_CFG, cats=marker_ct_order,
        )
        CELLTYPE_ISOFORM_MARKERS, _ = cmp.marker_table(
            ALL, marker_labels, MARKER_CFG, wilcoxon=False, st=marker_iso_stats,
            extra_var=["category", "structural_diff", "associated_transcript"],
        )
        CELLTYPE_ISOFORM_MARKERS.to_csv(
            TAB / "all19_celltype_isoform_markers.tsv.gz",
            sep="\t", index=False, compression="gzip",
        )

        marker_gene_stats = cmp.cluster_stats(
            marker_gene_ad.X, marker_labels, marker_gene_ad.obs["sample"],
            MARKER_CFG, cats=marker_ct_order,
        )
        marker_gene_mask = cmp.marker_mask(marker_gene_stats, MARKER_CFG)
        gene_k, gene_f = np.nonzero(marker_gene_mask)
        CELLTYPE_GENE_MARKERS = pd.DataFrame(
            {
                "cell_type": np.asarray(marker_ct_order)[gene_k],
                "gene": marker_gene_ad.var_names.to_numpy()[gene_f],
                "log2fc": marker_gene_stats["log2fc"][gene_k, gene_f],
                "pct_in": marker_gene_stats["pct_in"][gene_k, gene_f],
                "pct_out": marker_gene_stats["pct_out"][gene_k, gene_f],
                "sample_consistency": marker_gene_stats["consistency"][gene_k, gene_f],
                "n_samples": marker_gene_stats["n_samples"][gene_k].astype(int),
            }
        )
        CELLTYPE_GENE_MARKERS["score"] = (
            CELLTYPE_GENE_MARKERS["log2fc"]
            * (CELLTYPE_GENE_MARKERS["pct_in"] - CELLTYPE_GENE_MARKERS["pct_out"])
        )
        CELLTYPE_GENE_MARKERS = CELLTYPE_GENE_MARKERS.sort_values(
            ["cell_type", "score"], ascending=[True, False]
        )
        CELLTYPE_GENE_MARKERS.to_csv(
            TAB / "all19_celltype_gene_markers.tsv", sep="\t", index=False
        )

        display(
            CELLTYPE_GENE_MARKERS.groupby("cell_type", sort=False).head(5).round(3)
        )
        display(
            CELLTYPE_ISOFORM_MARKERS.loc[
                CELLTYPE_ISOFORM_MARKERS["is_marker"]
                & CELLTYPE_ISOFORM_MARKERS["isoform_specific"]
            ].groupby("cluster", sort=False).head(5)[
                ["cluster", "gene", "transcript_name", "transcript_id", "log2fc",
                 "pct_in", "pct_out", "sample_consistency", "gene_log2fc",
                 "category", "structural_diff"]
            ].round(3)
        )

        marker_palette = dict(
            zip(marker_ct_order, sns.color_palette("tab20", len(marker_ct_order)))
        )
        marker_majority = {cell_type: cell_type for cell_type in marker_ct_order}
        marker_pools = {
            "expression_markers": CELLTYPE_ISOFORM_MARKERS.loc[
                CELLTYPE_ISOFORM_MARKERS["is_marker"]
            ],
            "isoform_specific_markers": CELLTYPE_ISOFORM_MARKERS.loc[
                CELLTYPE_ISOFORM_MARKERS["is_marker"]
                & CELLTYPE_ISOFORM_MARKERS["isoform_specific"]
            ],
        }
        DISCOVERED_MARKER_PANELS = {}
        for panel_name, marker_pool in marker_pools.items():
            panel = cmp.heatmap_panel(
                ALL, marker_labels, marker_pool, marker_ct_order, marker_majority,
                marker_palette, f"all19_{panel_name}", MARKER_HEATMAP_CFG,
                metric="expression", title=f"all19 · {panel_name.replace('_', ' ')}",
                n_per_col=4, min_margin=0.15, pool_per_col=25,
            )
            DISCOVERED_MARKER_PANELS[panel_name] = panel
            if panel is not None:
                for figure in hm.draw(
                    panel, MARKER_HEATMAP_CFG, MARKER_HEATMAP_OUT
                ).values():
                    plt.show()
        '''
    ),
    md(
        r'''
        ## 12 · Candidate marker genes and marker isoforms on UMAPs, with structures

        The default candidate list contains the strongest ordinary gene marker and strongest
        isoform-specific marker for each abundant core retinal cell type. Each atlas-style figure
        shows gene expression, the forced candidate isoform among the most abundant isoforms,
        isoform expression on the UMAP, per-sample usage, and the transcript structures from the
        matching native GTF. The former per-sample usage bar plot is replaced by isoform-usage bars
        for cell types and isoform-space Leiden subclusters, plus a developmental expression plot:
        small points are individual sample means and connected large points are stage means. Line
        colours match the isoform UMAPs. Native structures are compared with GENCODE v49: a star
        marks a splice junction absent from every v49 transcript of that gene, while a magenta
        outline marks the affected terminal segment when the 5' or 3' end is absent from v49. Edit
        `CANDIDATE_CELLTYPES`, the per-type counts, or the candidate table before the plotting loop
        to narrow or expand the output.
        '''
    ),
    code(
        fr'''
        CANDIDATE_CELLTYPES = MARKER_CORE_CELLTYPES
        N_GENE_CANDIDATES_PER_CELLTYPE = 1
        N_ISOFORM_CANDIDATES_PER_CELLTYPE = 1
        DRAW_CANDIDATE_SAMPLE_FACETS = False

        candidate_gene_rows = (
            CELLTYPE_GENE_MARKERS.loc[
                CELLTYPE_GENE_MARKERS["cell_type"].isin(CANDIDATE_CELLTYPES)
                & ~CELLTYPE_GENE_MARKERS["gene"].astype(str).str.startswith("novel_locus:")
            ]
            .groupby("cell_type", sort=False)
            .head(N_GENE_CANDIDATES_PER_CELLTYPE)
            .assign(candidate_kind="gene_marker", transcript_id="")
            .rename(columns={{"cell_type": "target_cell_type"}})
        )
        candidate_isoform_rows = (
            CELLTYPE_ISOFORM_MARKERS.loc[
                CELLTYPE_ISOFORM_MARKERS["is_marker"]
                & CELLTYPE_ISOFORM_MARKERS["isoform_specific"]
                & CELLTYPE_ISOFORM_MARKERS["cluster"].isin(CANDIDATE_CELLTYPES)
                & ~CELLTYPE_ISOFORM_MARKERS["gene"].astype(str).str.startswith("novel_locus:")
            ]
            .drop_duplicates(["cluster", "gene"])
            .groupby("cluster", sort=False)
            .head(N_ISOFORM_CANDIDATES_PER_CELLTYPE)
            .assign(candidate_kind="isoform_specific_marker")
            .rename(columns={{"cluster": "target_cell_type"}})
        )
        MARKER_FIGURE_CANDIDATES = pd.concat(
            [
                candidate_gene_rows[
                    ["target_cell_type", "candidate_kind", "gene", "transcript_id",
                     "log2fc", "pct_in", "sample_consistency", "score"]
                ],
                candidate_isoform_rows[
                    ["target_cell_type", "candidate_kind", "gene", "transcript_id",
                     "log2fc", "pct_in", "sample_consistency", "score"]
                ],
            ],
            ignore_index=True,
        )
        MARKER_FIGURE_CANDIDATES.to_csv(
            TAB / "marker_figure_candidates.tsv", sep="\t", index=False
        )
        display(MARKER_FIGURE_CANDIDATES.round(3))

        NATIVE_FIGURE_SETTINGS = {{
            "N_TOP_ISOFORMS": 5,
            "EXPRESSION": "log_normalized",
            "PANEL_IN": 3.2,
            "BG_ALPHA": 0.18,
            "FG_ALPHA": 0.90,
            "VMAX_QUANTILE": 0.99,
            "TRACK_SHOW_OTHER_RETAINED": True,
            "TRACK_MAX_OTHER_ROWS": 5,
            "TRACK_SHOW_UNDETECTED": False,
            "TRACK_ROW_HEIGHT_IN": 0.32,
        }}

        # Reference used only to annotate novelty on the native transcript tracks.  The compact
        # exon cache is distributed next to the 3.3 GB GTF and avoids rescanning that file for
        # every plotted gene.
        import pickle
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch, Rectangle

        GENCODE_V49_GTF = Path(
            "{_FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf"
        )
        GENCODE_V49_EXON_CACHE = Path(str(GENCODE_V49_GTF) + ".exoncache.pkl")
        if not GENCODE_V49_EXON_CACHE.exists():
            raise FileNotFoundError(
                f"GENCODE v49 exon cache not found: {{GENCODE_V49_EXON_CACHE}}"
            )

        with GENCODE_V49_EXON_CACHE.open("rb") as handle:
            _gencode_cache_payload = pickle.load(handle)
        GENCODE_V49_STRUCTURES = _gencode_cache_payload["structures"]
        del _gencode_cache_payload

        # Index transcript IDs by version-insensitive gene ID, chromosome and strand.  The
        # transcript records remain in the cache dictionary, so this index only stores IDs.
        GENCODE_V49_BY_GENE = {{}}
        for _reference_tid, _reference_record in GENCODE_V49_STRUCTURES.items():
            _reference_key = (
                str(_reference_record.get("gene_id", "")).split(".")[0],
                str(_reference_record.get("chrom", "")),
                str(_reference_record.get("strand", "")),
            )
            GENCODE_V49_BY_GENE.setdefault(_reference_key, []).append(_reference_tid)

        NOVEL_SPLICE_COLOR = "#7b2cbf"
        NOVEL_END_COLOR = "#d81b60"


        def _terminal_exon_and_coordinate(exons, strand, end_name):
            """Return the terminal exon and genomic coordinate for a biological 5' or 3' end."""
            exons = sorted((int(a), int(b)) for a, b in exons)
            if end_name == "5prime":
                exon = exons[0] if strand == "+" else exons[-1]
                coordinate = exon[0] if strand == "+" else exon[1]
            else:
                exon = exons[-1] if strand == "+" else exons[0]
                coordinate = exon[1] if strand == "+" else exon[0]
            return exon, coordinate


        def _native_novelty(native_record, gene_id):
            """Novel junctions and terminal segments relative to all GENCODE v49 gene isoforms."""
            chromosome = str(native_record["chrom"])
            strand = str(native_record["strand"])
            reference_key = (str(gene_id).split(".")[0], chromosome, strand)
            # exoncache.pkl stores exon starts in 0-based BED convention while exon ends are the
            # same numerical coordinate as the 1-based inclusive GTF end.  Convert starts back to
            # GTF coordinates before comparing them with the FlightCollapse native GTF.
            reference_records = [
                {{
                    **GENCODE_V49_STRUCTURES[tid],
                    "exons": [
                        (int(start) + 1, int(end))
                        for start, end in GENCODE_V49_STRUCTURES[tid].get("exons", [])
                    ],
                }}
                for tid in GENCODE_V49_BY_GENE.get(reference_key, [])
                if GENCODE_V49_STRUCTURES[tid].get("exons")
            ]
            if not reference_records:
                return {{"novel_junctions": [], "novel_ends": []}}

            known_junctions = set()
            for reference_record in reference_records:
                reference_exons = sorted(reference_record["exons"])
                known_junctions.update(
                    (int(left[1]), int(right[0]))
                    for left, right in zip(reference_exons[:-1], reference_exons[1:])
                )

            native_exons = sorted(native_record["exons"])
            native_junctions = [
                (int(left[1]), int(right[0]))
                for left, right in zip(native_exons[:-1], native_exons[1:])
            ]
            novel_junctions = [
                junction for junction in native_junctions if junction not in known_junctions
            ]

            novel_ends = []
            for end_name in ("5prime", "3prime"):
                native_terminal_exon, native_coordinate = _terminal_exon_and_coordinate(
                    native_exons, strand, end_name
                )
                reference_terminals = [
                    _terminal_exon_and_coordinate(record["exons"], strand, end_name)
                    for record in reference_records
                ]
                known_coordinates = {{coordinate for _, coordinate in reference_terminals}}
                if native_coordinate in known_coordinates:
                    continue

                # Prefer a known end whose terminal exon overlaps the native terminal exon.  The
                # outlined interval then shows the altered terminal segment itself.  If no such
                # v49 exon exists, outline a short cap at the native end rather than the full exon.
                overlapping = [
                    (exon, coordinate)
                    for exon, coordinate in reference_terminals
                    if max(exon[0], native_terminal_exon[0])
                    <= min(exon[1], native_terminal_exon[1])
                ]
                candidates = overlapping or reference_terminals
                _, nearest_coordinate = min(
                    candidates, key=lambda item: abs(item[1] - native_coordinate)
                )
                lo = max(
                    native_terminal_exon[0], min(native_coordinate, nearest_coordinate)
                )
                hi = min(
                    native_terminal_exon[1], max(native_coordinate, nearest_coordinate)
                )
                if hi <= lo:
                    exon_length = native_terminal_exon[1] - native_terminal_exon[0] + 1
                    cap = max(10, min(200, int(round(0.20 * exon_length))))
                    if native_coordinate == native_terminal_exon[0]:
                        lo, hi = native_coordinate, min(native_terminal_exon[1], native_coordinate + cap)
                    else:
                        lo, hi = max(native_terminal_exon[0], native_coordinate - cap), native_coordinate
                novel_ends.append(
                    {{
                        "end": "5′" if end_name == "5prime" else "3′",
                        "interval": (int(lo), int(hi)),
                        "coordinate": int(native_coordinate),
                    }}
                )
            return {{"novel_junctions": novel_junctions, "novel_ends": novel_ends}}


        # atlas_plots delegates its structure row to gencode_as_plots.  Preserve the original
        # renderer once so this cell remains safe to rerun, then add coordinate-aware overlays.
        if not hasattr(apl.gp, "_plot_isoform_track_without_v49_novelty"):
            apl.gp._plot_isoform_track_without_v49_novelty = apl.gp.plot_isoform_track
        _plain_native_track = apl.gp._plot_isoform_track_without_v49_novelty


        def plot_native_track_with_v49_novelty(
            fig, subplot_spec, gtf, rows, title=None, highlight=None,
            highlight_color="#eda100",
        ):
            axis = _plain_native_track(
                fig, subplot_spec, gtf, rows, title=title, highlight=highlight,
                highlight_color=highlight_color,
            )
            native_structures = {{}}
            for gene_id in rows["gene_id"].dropna().astype(str).unique():
                native_structures.update(apl.gp.load_gene_structures(gtf, gene_id))
            visible_rows = rows.loc[
                rows["transcript_id"].astype(str).isin(native_structures)
            ].reset_index(drop=True)
            if visible_rows.empty:
                return axis

            visible_records = [
                native_structures[str(transcript_id)]
                for transcript_id in visible_rows["transcript_id"]
            ]
            genomic_axis, compressed_axis, _ = apl.gp._compressed_axis(visible_records)
            span = float(compressed_axis[-1]) if compressed_axis[-1] > 0 else 1.0

            def compressed(coordinate):
                return float(np.interp(coordinate, genomic_axis, compressed_axis))

            saw_junction = False
            saw_end = False
            for row_number, row in visible_rows.iterrows():
                transcript_id = str(row["transcript_id"])
                gene_id = str(row["gene_id"])
                novelty = _native_novelty(native_structures[transcript_id], gene_id)
                for left, right in novelty["novel_junctions"]:
                    axis.plot(
                        (compressed(left) + compressed(right)) / 2,
                        row_number,
                        marker="*", markersize=9, markerfacecolor=NOVEL_SPLICE_COLOR,
                        markeredgecolor="white", markeredgewidth=0.55, zorder=9,
                    )
                    saw_junction = True
                for novel_end in novelty["novel_ends"]:
                    left, right = novel_end["interval"]
                    x0, x1 = compressed(left), compressed(right)
                    minimum_width = 0.004 * span
                    if x1 - x0 < minimum_width:
                        centre = (x0 + x1) / 2
                        x0, x1 = centre - minimum_width / 2, centre + minimum_width / 2
                    axis.add_patch(
                        Rectangle(
                            (x0, row_number - 0.34), x1 - x0, 0.68,
                            facecolor="none", edgecolor=NOVEL_END_COLOR,
                            linewidth=1.6, linestyle="-", zorder=8,
                        )
                    )
                    axis.text(
                        (x0 + x1) / 2, row_number - 0.38, novel_end["end"],
                        ha="center", va="bottom", fontsize=6.5,
                        fontweight="bold", color=NOVEL_END_COLOR, zorder=10,
                    )
                    saw_end = True

            legend_handles = []
            if saw_junction:
                legend_handles.append(
                    Line2D(
                        [0], [0], marker="*", linestyle="", markersize=9,
                        markerfacecolor=NOVEL_SPLICE_COLOR, markeredgecolor="white",
                        label="junction absent from GENCODE v49",
                    )
                )
            if saw_end:
                legend_handles.append(
                    Patch(
                        facecolor="none", edgecolor=NOVEL_END_COLOR, linewidth=1.6,
                        label="novel 5′/3′ end vs GENCODE v49",
                    )
                )
            if legend_handles:
                axis.legend(
                    handles=legend_handles, loc="upper right", bbox_to_anchor=(1.0, 1.24),
                    frameon=False, fontsize=7.5, handlelength=1.5, ncol=len(legend_handles),
                )
            return axis


        apl.gp.plot_isoform_track = plot_native_track_with_v49_novelty


        # Replace the original per-sample usage bar with two composition panels and one
        # developmental-expression panel.  atlas_plots passes the same ordered `top` isoforms used
        # for the UMAPs, so gp.isoform_color(k) guarantees identical colours across every panel.
        if not hasattr(apl, "_usage_panel_per_sample_original"):
            apl._usage_panel_per_sample_original = apl._usage_panel


        def _natural_cluster_order(values):
            def key(value):
                text = str(value)
                try:
                    return (0, float(text), text)
                except ValueError:
                    return (1, np.inf, text)
            return sorted(pd.unique(pd.Series(values).astype(str)), key=key)


        def _usage_by_annotation(iso_ad, top, others, annotation, order):
            features = list(top) + list(others)
            matrix = apl.counts_cols(iso_ad, features)
            frame = pd.DataFrame(matrix, columns=features)
            frame["annotation"] = annotation.astype(str).to_numpy()
            aggregate = frame.groupby("annotation", observed=True)[features].sum()
            order = [str(value) for value in order if str(value) in aggregate.index]
            aggregate = aggregate.reindex(order)
            total = aggregate.sum(axis=1).replace(0, np.nan)
            usage = aggregate[list(top)].div(total, axis=0)
            usage["other"] = (
                aggregate[list(others)].sum(axis=1).div(total)
                if len(others) else 0.0
            )
            return usage.fillna(0), aggregate.sum(axis=1)


        def _draw_usage_stack(ax, iso_ad, top, others, names, annotation, order, title):
            usage, totals = _usage_by_annotation(
                iso_ad, top, others, annotation, order
            )
            x = np.arange(len(usage))
            bottom = np.zeros(len(usage), dtype=float)
            for isoform_rank, transcript_id in enumerate(top):
                values = usage[transcript_id].to_numpy()
                ax.bar(
                    x, values, bottom=bottom, width=0.82,
                    color=apl.gp.isoform_color(isoform_rank), edgecolor="white",
                    linewidth=0.45, label=names[transcript_id],
                )
                bottom += values
            if len(others):
                ax.bar(
                    x, usage["other"].to_numpy(), bottom=bottom, width=0.82,
                    color=apl.gp.TRACK_OTHER_COLOR, edgecolor="white", linewidth=0.45,
                    label="other isoforms",
                )
            ax.set_xticks(x)
            ax.set_xticklabels(usage.index, rotation=55, ha="right", fontsize=7)
            ax.set_ylim(0, 1)
            ax.set_ylabel("within-gene isoform usage", fontsize=8)
            ax.set_title(title, fontsize=9, loc="left", color=apl.MUTED)
            ax.grid(axis="y", color="#e6e9eb", linewidth=0.7)
            ax.set_axisbelow(True)
            for spine in ("top", "right"):
                ax.spines[spine].set_visible(False)


        def _draw_stage_expression(ax, iso_ad, top, names):
            stage_order = [
                stage for stage in apl.GROUP_ORDER
                if stage in set(iso_ad.obs["group"].astype(str))
            ]
            sample_design = (
                iso_ad.obs[["sample", "group"]]
                .astype(str)
                .drop_duplicates("sample")
                .set_index("sample")
            )
            samples_by_stage = {{
                stage: sample_design.index[sample_design["group"].eq(stage)].tolist()
                for stage in stage_order
            }}
            sample_labels = iso_ad.obs["sample"].astype(str).to_numpy()
            x_stage = np.arange(len(stage_order), dtype=float)
            short_name_counts = pd.Series(
                [str(names[transcript_id]) for transcript_id in top]
            ).value_counts()

            for isoform_rank, transcript_id in enumerate(top):
                colour = apl.gp.isoform_color(isoform_rank)
                legend_label = str(names[transcript_id])
                if short_name_counts.get(legend_label, 0) > 1:
                    legend_label = (
                        f"{{legend_label}} · {{str(transcript_id).split('|')[0]}}"
                    )
                values = apl.feature_values(
                    iso_ad, transcript_id, NATIVE_FIGURE_SETTINGS["EXPRESSION"]
                )
                sample_means = (
                    pd.DataFrame({{"sample": sample_labels, "expression": values}})
                    .groupby("sample", observed=True)["expression"]
                    .mean()
                )
                stage_means = []
                for stage_index, stage in enumerate(stage_order):
                    stage_samples = [
                        sample for sample in samples_by_stage[stage]
                        if sample in sample_means.index
                    ]
                    individual = sample_means.reindex(stage_samples).dropna().to_numpy()
                    if len(individual):
                        jitter = (
                            np.linspace(-0.11, 0.11, len(individual))
                            if len(individual) > 1 else np.array([0.0])
                        )
                        ax.scatter(
                            stage_index + jitter, individual, s=17,
                            facecolor=colour, edgecolor="white", linewidth=0.45,
                            alpha=0.52, zorder=3,
                        )
                        stage_means.append(float(np.mean(individual)))
                    else:
                        stage_means.append(np.nan)
                ax.plot(
                    x_stage, stage_means, color=colour, marker="o", markersize=6.5,
                    linewidth=2.0, markeredgecolor="white", markeredgewidth=0.8,
                    label=legend_label, zorder=4,
                )

            ax.set_xticks(x_stage)
            ax.set_xticklabels(stage_order, fontsize=8)
            ax.set_ylabel("mean log-normalized expression / cell", fontsize=8)
            ax.set_title(
                "developmental expression\nlarge connected points = stage mean; small points = samples",
                fontsize=9, loc="left", color=apl.MUTED,
            )
            ax.grid(axis="y", color="#e6e9eb", linewidth=0.7)
            ax.set_axisbelow(True)
            for spine in ("top", "right"):
                ax.spines[spine].set_visible(False)
            ax.legend(
                frameon=False, fontsize=6.8, loc="upper left", bbox_to_anchor=(1.0, 1.0),
                borderaxespad=0.2, handlelength=1.5,
            )


        GENE_EXPRESSION_FILTER_CACHE = {{}}


        def _gene_log_expression_from_isoforms(iso_ad, gene):
            """Per-cell log1p(CP10k) after summing every retained isoform of `gene`."""
            cache_key = (id(iso_ad), str(gene))
            if cache_key in GENE_EXPRESSION_FILTER_CACHE:
                return GENE_EXPRESSION_FILTER_CACHE[cache_key]
            gene_isoforms = iso_ad.var_names[
                iso_ad.var["associated_gene"].astype(str).eq(str(gene))
            ]
            if not len(gene_isoforms):
                raise KeyError(f"no retained isoforms annotated to {{gene!r}}")
            gene_counts = apl.counts_cols(iso_ad, list(gene_isoforms)).sum(axis=1)
            if "total_counts_retained" in iso_ad.obs.columns:
                library = pd.to_numeric(
                    iso_ad.obs["total_counts_retained"], errors="coerce"
                ).fillna(0).to_numpy()
            else:
                library = np.asarray(iso_ad.layers["counts"].sum(axis=1)).ravel()
            expression = np.log1p(
                1e4 * np.asarray(gene_counts).ravel() / np.maximum(library, 1)
            )
            GENE_EXPRESSION_FILTER_CACHE[cache_key] = expression
            return expression


        def _filter_annotation_order(
            iso_ad, gene, annotation, order, minimum_mean_expression
        ):
            order = [str(value) for value in order]
            if minimum_mean_expression is None:
                return order, None
            frame = pd.DataFrame(
                {{
                    "annotation": annotation.astype(str).to_numpy(),
                    "gene_expression": _gene_log_expression_from_isoforms(iso_ad, gene),
                }}
            )
            means = frame.groupby("annotation", observed=True)["gene_expression"].mean()
            retained = [
                value for value in order
                if means.get(value, -np.inf) >= float(minimum_mean_expression)
            ]
            return retained, means


        def plot_celltype_cluster_stage_panels(
            ax, iso_ad, top, others, names, palettes,
            celltype_min_mean_expression=None,
            cluster_min_mean_expression=None,
        ):
            """Three coordinated summaries in the row formerly used by per-sample usage."""
            figure = ax.figure
            subplot_spec = ax.get_subplotspec()
            ax.remove()
            grid = subplot_spec.subgridspec(
                1, 3, width_ratios=(1.15, 1.0, 1.2), wspace=0.42
            )
            celltype_axis = figure.add_subplot(grid[0, 0])
            cluster_axis = figure.add_subplot(grid[0, 1])
            stage_axis = figure.add_subplot(grid[0, 2])

            celltype_order = [
                cell_type for cell_type in palettes["ct_order"]
                if cell_type in set(iso_ad.obs["cell_type"].astype(str))
            ]
            gene = str(iso_ad.var.at[top[0], "associated_gene"])
            celltype_order, _ = _filter_annotation_order(
                iso_ad, gene, iso_ad.obs["cell_type"], celltype_order,
                celltype_min_mean_expression,
            )
            if celltype_order:
                threshold_note = (
                    ""
                    if celltype_min_mean_expression is None
                    else f"\nmean gene expression ≥ {{celltype_min_mean_expression:g}}"
                )
                _draw_usage_stack(
                    celltype_axis, iso_ad, top, others, names,
                    iso_ad.obs["cell_type"], celltype_order,
                    "isoform usage per cell type" + threshold_note,
                )
            else:
                celltype_axis.axis("off")
                celltype_axis.text(
                    0.5, 0.5,
                    f"No cell type has mean {{gene}} expression ≥ "
                    f"{{celltype_min_mean_expression:g}}",
                    ha="center", va="center", transform=celltype_axis.transAxes,
                    fontsize=9, color=apl.MUTED, wrap=True,
                )

            cluster_candidates = [
                "leiden_integrated", "leiden_unintegrated", "leiden"
            ]
            cluster_key = next(
                (key for key in cluster_candidates if key in iso_ad.obs.columns), None
            )
            if cluster_key is None:
                cluster_axis.axis("off")
                cluster_axis.text(
                    0.5, 0.5, "No isoform-space Leiden labels", ha="center", va="center",
                    transform=cluster_axis.transAxes, fontsize=9, color=apl.MUTED,
                )
            else:
                cluster_order = _natural_cluster_order(iso_ad.obs[cluster_key])
                cluster_order, _ = _filter_annotation_order(
                    iso_ad, gene, iso_ad.obs[cluster_key], cluster_order,
                    cluster_min_mean_expression,
                )
                if cluster_order:
                    threshold_note = (
                        ""
                        if cluster_min_mean_expression is None
                        else f"; mean gene expression ≥ {{cluster_min_mean_expression:g}}"
                    )
                    _draw_usage_stack(
                        cluster_axis, iso_ad, top, others, names,
                        iso_ad.obs[cluster_key], cluster_order,
                        f"isoform usage per subcluster\n{{cluster_key}}{{threshold_note}}",
                    )
                else:
                    cluster_axis.axis("off")
                    cluster_axis.text(
                        0.5, 0.5,
                        f"No {{cluster_key}} subcluster has mean {{gene}} expression ≥ "
                        f"{{cluster_min_mean_expression:g}}",
                        ha="center", va="center", transform=cluster_axis.transAxes,
                        fontsize=9, color=apl.MUTED, wrap=True,
                    )

            _draw_stage_expression(stage_axis, iso_ad, top, names)
            return celltype_axis, cluster_axis, stage_axis


        apl._usage_panel = plot_celltype_cluster_stage_panels


        def safe_figure_name(text):
            return "".join(
                character if character.isalnum() or character in "-_." else "_"
                for character in str(text)
            )


        def native_gene_figure(layer, gene, include=(), notes=None, title_extra=""):
            settings = {{
                **NATIVE_FIGURE_SETTINGS,
                "GTF_LABEL": (
                    f"{{layer}} FlightCollapse 0.6.3 native models; novelty vs GENCODE v49"
                ),
            }}
            return apl.plot_gene_atlas(
                NATIVE_GENE_ATLAS[layer], NATIVE_ISOFORM_ATLAS[layer], gene,
                gtf=NATIVE_GTF[layer], embedding="integrated", settings=settings,
                include=include, notes=notes or {{}}, title_extra=title_extra,
            )


        def native_gene_figure_expression_filtered(
            layer, gene, celltype_threshold, subcluster_threshold,
            include=(), notes=None, title_extra="",
        ):
            """Native gene figure with expression-filtered usage bars only."""
            previous_usage_panel = apl._usage_panel

            def filtered_usage_panel(ax, iso_ad, top, others, names, palettes):
                return plot_celltype_cluster_stage_panels(
                    ax, iso_ad, top, others, names, palettes,
                    celltype_min_mean_expression=float(celltype_threshold),
                    cluster_min_mean_expression=float(subcluster_threshold),
                )

            apl._usage_panel = filtered_usage_panel
            try:
                return native_gene_figure(
                    layer, gene, include=include, notes=notes,
                    title_extra=title_extra,
                )
            finally:
                apl._usage_panel = previous_usage_panel


        for candidate in MARKER_FIGURE_CANDIDATES.itertuples(index=False):
            include = [candidate.transcript_id] if candidate.transcript_id else []
            note = (
                f"{{candidate.candidate_kind.replace('_', ' ')}} of {{candidate.target_cell_type}} · "
                f"log2FC {{candidate.log2fc:.1f}} · consistency {{candidate.sample_consistency:.0%}}"
            )
            notes = {{candidate.transcript_id: note}} if candidate.transcript_id else {{}}
            try:
                fig, table = native_gene_figure(
                    "all19", candidate.gene, include=include, notes=notes,
                    title_extra=(
                        f" · {{candidate.target_cell_type}} · "
                        f"{{candidate.candidate_kind.replace('_', ' ')}}"
                    ),
                )
            except KeyError as error:
                print(f"skipped {{candidate.gene}}: {{error}}")
                continue
            display(table)
            stem = safe_figure_name(
                f"candidate_{{candidate.target_cell_type}}_{{candidate.candidate_kind}}_{{candidate.gene}}"
            )
            fig.savefig(FIG / f"{{stem}}.pdf", bbox_inches="tight", dpi=300)
            fig.savefig(FIG / f"{{stem}}.png", bbox_inches="tight", dpi=180)
            plt.show()
            if DRAW_CANDIDATE_SAMPLE_FACETS and candidate.transcript_id:
                facet = apl.plot_isoform_facets(
                    ALL, candidate.transcript_id, by="sample", embedding="integrated",
                    settings=NATIVE_FIGURE_SETTINGS,
                )
                facet.savefig(FIG / f"{{stem}}_by_sample.pdf", bbox_inches="tight", dpi=300)
                facet.savefig(FIG / f"{{stem}}_by_sample.png", bbox_inches="tight", dpi=180)
                plt.show()
        '''
    ),
    md(
        r'''
        ## 13 · Any gene, in both native catalogues

        Change `GENES_IN_EVERY_LAYER` to any gene symbol present in the native metadata. The same
        atlas-style expression, usage and structure figure is drawn independently for std13 and
        all19, using each catalogue's own UMAP, counts and GTF.
        '''
    ),
    code(
        r'''
        GENES_IN_EVERY_LAYER = ["RHO"]

        for gene in GENES_IN_EVERY_LAYER:
            for layer in ("std13", "all19"):
                try:
                    fig, table = native_gene_figure(
                        layer, gene, title_extra=f" · same gene in the {layer} catalogue"
                    )
                except KeyError as error:
                    print(f"{layer} · {gene}: {error}")
                    continue
                display(table)
                stem = safe_figure_name(f"gene_{gene}_{layer}")
                fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight", dpi=300)
                fig.savefig(FIG / f"{stem}.png", bbox_inches="tight", dpi=180)
                plt.show()
        '''
    ),
    md(
        r'''
        ## 14 · Any gene with expression-filtered usage bars

        This is the thresholded variation of Section 13. UMAPs, developmental trajectories and
        structures are unchanged, but the two usage panels retain only cell types or isoform-space
        Leiden subclusters whose **mean gene expression per cell** reaches the requested threshold.
        The threshold unit is `log1p(CP10k)` after summing all retained isoforms of the gene. Small
        populations are therefore not selected merely because of one extreme cell. Edit the gene
        list and the two thresholds below; an audit table records every group mean and whether it
        was displayed.
        '''
    ),
    code(
        r'''
        FILTERED_USAGE_GENES_IN_EVERY_LAYER = ["RHO"]
        MIN_MEAN_GENE_EXPRESSION_CELLTYPE = 0.25
        MIN_MEAN_GENE_EXPRESSION_SUBCLUSTER = 0.25


        def expression_filter_audit(layer, gene, annotation_key, threshold, panel):
            iso_ad = NATIVE_ISOFORM_ATLAS[layer]
            expression = _gene_log_expression_from_isoforms(iso_ad, gene)
            frame = pd.DataFrame(
                {
                    "annotation": iso_ad.obs[annotation_key].astype(str).to_numpy(),
                    "gene_expression": expression,
                }
            )
            audit = (
                frame.groupby("annotation", observed=True)
                .agg(
                    mean_gene_expression=("gene_expression", "mean"),
                    median_gene_expression=("gene_expression", "median"),
                    n_cells=("gene_expression", "size"),
                    fraction_expressing=("gene_expression", lambda values: np.mean(values > 0)),
                )
                .reset_index()
            )
            audit.insert(0, "panel", panel)
            audit.insert(0, "annotation_key", annotation_key)
            audit.insert(0, "gene", gene)
            audit.insert(0, "catalogue", layer)
            audit["threshold"] = float(threshold)
            audit["displayed"] = audit["mean_gene_expression"].ge(float(threshold))
            return audit.sort_values(
                ["displayed", "mean_gene_expression"], ascending=[False, False]
            )


        FILTERED_USAGE_AUDITS = []
        for gene in FILTERED_USAGE_GENES_IN_EVERY_LAYER:
            for layer in ("std13", "all19"):
                iso_ad = NATIVE_ISOFORM_ATLAS[layer]
                cluster_key = next(
                    (
                        key for key in (
                            "leiden_integrated", "leiden_unintegrated", "leiden"
                        )
                        if key in iso_ad.obs.columns
                    ),
                    None,
                )
                try:
                    audits = [
                        expression_filter_audit(
                            layer, gene, "cell_type",
                            MIN_MEAN_GENE_EXPRESSION_CELLTYPE, "cell_type",
                        )
                    ]
                    if cluster_key is not None:
                        audits.append(
                            expression_filter_audit(
                                layer, gene, cluster_key,
                                MIN_MEAN_GENE_EXPRESSION_SUBCLUSTER,
                                "isoform_subcluster",
                            )
                        )
                    audit = pd.concat(audits, ignore_index=True)
                    FILTERED_USAGE_AUDITS.append(audit)
                    display(audit.round(3))

                    fig, table = native_gene_figure_expression_filtered(
                        layer, gene,
                        celltype_threshold=MIN_MEAN_GENE_EXPRESSION_CELLTYPE,
                        subcluster_threshold=MIN_MEAN_GENE_EXPRESSION_SUBCLUSTER,
                        title_extra=(
                            f" · {layer} · expression-filtered usage bars"
                        ),
                    )
                except KeyError as error:
                    print(f"{layer} · {gene}: {error}")
                    continue
                display(table)
                threshold_token = (
                    f"ct{MIN_MEAN_GENE_EXPRESSION_CELLTYPE:g}_"
                    f"cl{MIN_MEAN_GENE_EXPRESSION_SUBCLUSTER:g}"
                ).replace(".", "p")
                stem = safe_figure_name(
                    f"gene_{gene}_{layer}_usage_filtered_{threshold_token}"
                )
                fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight", dpi=300)
                fig.savefig(FIG / f"{stem}.png", bbox_inches="tight", dpi=180)
                plt.show()

        FILTERED_USAGE_AUDIT = (
            pd.concat(FILTERED_USAGE_AUDITS, ignore_index=True)
            if FILTERED_USAGE_AUDITS else pd.DataFrame()
        )
        FILTERED_USAGE_AUDIT.to_csv(
            TAB / "expression_filtered_usage_groups.tsv", sep="\t", index=False
        )
        '''
    ),
    md("## 15 · Save manifest and compact result index"),
    code(
        r'''
        RESULT_INDEX = pd.Series(
            {
                "run_tag": RUN_TAG,
                "output_directory": str(OUT),
                "std13_qc_cells": int(STD.n_obs),
                "all19_qc_cells": int(ALL.n_obs),
                "common_qc_cells": int(len(COMMON_CELLS)),
                "std13_qc_models": int(STD.n_vars),
                "all19_qc_models": int(ALL.n_vars),
                "qc_shared_exact_structures": int(SX_EXACT.shape[1]),
                "catalogue_shared_exact_structures": int(CATALOGUE_OVERLAP["shared_exact_structures"]),
                "catalogue_shared_splice_chains": int(CATALOGUE_OVERLAP["shared_splice_chains"]),
                "annotation_available": bool(HAS_SHARED_ANNOTATION),
            },
            name="value",
        )
        RESULT_INDEX.to_csv(TAB / "result_index.tsv", sep="\t", header=True)
        display(RESULT_INDEX.to_frame())

        manifest = {
            "run_tag": RUN_TAG,
            "created_from": "native_fc063_std13_vs_all19_comparison.ipynb",
            "inputs": {
                label: {name: str(path) for name, path in bundle["files"].items()}
                for label, bundle in BUNDLES.items()
            },
            "qc": QC,
            "design": {
                "std13_samples": sorted(EXPECTED_STD13),
                "all19_only_samples": sorted(EXPECTED_ALL19 - EXPECTED_STD13),
                "primary_comparison": "same QC-passing cells and GTF-derived structures",
            },
            "tables": sorted(str(path) for path in TAB.glob("*")),
            "figures": sorted(str(path) for path in FIG.glob("*")),
        }
        with (OUT / "manifest.json").open("w") as handle:
            json.dump(manifest, handle, indent=2)

        print("Comparison complete ->", OUT)
        print("Primary tables:")
        for name in [
            "catalogue_overlap_summary.tsv",
            "shared_cell_matrix_agreement.tsv",
            "shared_cell_embedding_agreement.tsv",
            "shared_cell_marker_stability.tsv",
        ]:
            path = TAB / name
            if path.exists():
                print(" ", path)

        # Exact matrices are large and are no longer needed after this point.
        del SX_EXACT, AX_EXACT
        '''
    ),
]

OUTPUT.parent.mkdir(parents=True, exist_ok=True)
nbf.write(nb, OUTPUT)
print(OUTPUT)
