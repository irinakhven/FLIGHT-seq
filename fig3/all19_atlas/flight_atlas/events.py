"""Raw-UMI annotation audit and isoform-derived splicing events for all19."""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
from collections import defaultdict
import json
from itertools import combinations
from pathlib import Path
import re

import anndata as ad
from anndata.io import sparse_dataset
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


HERE = Path(__file__).resolve().parents[1]
RESULTS = HERE / "results"
BASE = Path(f"{_FLIGHTSEQ_DATA}/flightcollapse_dev")
CACHE = BASE / (
    "organoid_shared_063/fc_atlas_pipeline/hybrid_chain_std13_vs_all19_comparison/"
    "19a9f8e5b8"
)
ATLAS = CACHE / "cache/all19_qc_atlas.h5ad"
LABELS = CACHE / "tables/all19_celltype_labels.tsv.gz"
POOL = BASE / "organoid_pooled_all19_063"
CATALOGUE = POOL / (
    "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial/catalogue/"
    "organoids_pooled_3endfilt_stagefilt_joint_splice_chains.gtf"
)
RGC = "Retinal_ganglion_cells"
RGC_ANCHORS = ["RBPMS", "POU4F1", "POU4F2", "POU4F3"]
RGC_SUPPORT = RGC_ANCHORS + ["SLC17A6", "SNCG"]
AC_EXCLUSION = ["TFAP2A", "TFAP2B", "GAD1", "GAD2", "SLC6A9"]
MARKERS = {
    RGC: RGC_SUPPORT + ["ISL1", "GAP43", "NEFL"],
    "Amacrine_cells": AC_EXCLUSION + ["PAX6"],
    "Horizontal_cells": ["ONECUT1", "ONECUT2", "LHX1", "PROX1"],
    "Precursors": ["OTX2", "CRX", "NEUROD1", "THRB"],
    "Progenitors": ["VSX2", "SOX2", "HES1", "SFRP2", "ATOH7"],
    "Cycling_cells": ["MKI67", "TOP2A", "PCNA"],
    "Rod_photoreceptors": ["NRL", "NR2E3", "RHO", "GNAT1"],
    "Cone_photoreceptors": ["ARR3", "GNAT2", "PDE6H", "OPN1SW"],
    "Bipolar_cells": ["VSX2", "VSX1", "GRM6", "PRKCA", "CABP5"],
    "Muller_glia": ["RLBP1", "GLUL", "SLC1A3", "VIM", "SOX9"],
    "Glia": ["SOX9", "VIM", "SLC1A3", "GFAP", "FABP7"],
    "RPE_cells": ["RPE65", "MITF", "BEST1", "TTR", "PMEL"],
    "Vascular": ["PECAM1", "VWF", "KDR", "CLDN5", "RGS5", "PDGFRB"],
}


def load_metadata(atlas_path, labels_path):
    atlas = ad.read_h5ad(atlas_path, backed="r")
    try:
        obs = atlas.obs.copy()
        var = atlas.var.copy()
        comparison = dict(atlas.uns["comparison"])
    finally:
        atlas.file.close()
    labels = pd.read_csv(labels_path, sep="\t", index_col="cell_id")
    if not obs.index.is_unique or not labels.index.is_unique:
        raise ValueError("Cell IDs must be unique in both sources")
    labels = labels.reindex(obs.index)
    for col in ("sample", "week"):
        if not (obs[col].astype(str) == labels[col].astype(str)).all():
            raise ValueError(f"Atlas and labels disagree on {col}")
    obs = obs.drop(columns="cell_type").join(labels.drop(columns=["sample", "week"]))
    manifest = pd.read_csv(POOL / "samples.tsv", sep="\t").set_index("sample")
    if set(obs["sample"]) != set(manifest.index) or len(manifest) != 19:
        raise ValueError("Expected the 19 libraries in the all19 manifest")
    obs["in_std13"] = obs["cohort_membership"].astype(str).eq("shared std13")
    if obs.loc[obs["in_std13"], "sample"].nunique() != 13:
        raise ValueError("Atlas std13 subset does not contain 13 libraries")
    obs["library_is_independent_of_bd180c"] = obs["sample"].ne("BD180c_ribodepleted")
    return obs, var, comparison


def assignment_counts(atlas_path, obs, var):
    genes = sorted(set().union(*map(set, MARKERS.values())))
    marker_indices = {gene: idx for idx, gene in enumerate(genes)}
    marker_gene = var["associated_gene"].map(marker_indices).dropna()
    marker_map = sparse.csr_matrix(
        (np.ones(len(marker_gene), dtype=np.int64),
         (var.index.get_indexer(marker_gene.index), marker_gene.astype(int))),
        shape=(len(var), len(genes)),
    )
    marker_counts = np.zeros((len(obs), len(genes)), dtype=np.int64)

    # Only small chunks of the raw layer are materialized. X is log-normalized.
    with h5py.File(atlas_path, "r") as handle:
        counts = sparse_dataset(handle["layers/counts"])
        for start in range(0, len(obs), 2048):
            stop = min(start + 2048, len(obs))
            marker_counts[start:stop] = (counts[start:stop] @ marker_map).toarray()
    available = set(marker_gene.map(lambda idx: genes[int(idx)]))
    return pd.DataFrame(marker_counts, index=obs.index, columns=genes), available


def annotation_audit(atlas_path, obs, var, out):
    marker_counts, available = assignment_counts(atlas_path, obs, var)
    detected = marker_counts.gt(0)
    confident_source = obs["outlier_annotation_source"].eq("exact_reference") | (
        obs["outlier_annotation_confidence"].ge(0.60)
    )
    candidate = obs["outlier_cell_type"].eq(RGC)
    # This rules in marker-supported candidates for review. Dropout and
    # uncertainty stay visible in the conservative labels.
    anchor_count = detected[RGC_ANCHORS].sum(axis=1)
    support_count = detected[RGC_SUPPORT].sum(axis=1)
    ac_count = detected[AC_EXCLUSION].sum(axis=1)
    provisional = (
        candidate & confident_source & anchor_count.ge(1)
        & support_count.ge(2) & ac_count.lt(2)
    )
    obs["annotation_review"] = np.select(
        [provisional, candidate, ~confident_source],
        ["RGC-like (marker supported)", "RGC label unresolved", "Low-confidence transfer"],
        default="Inherited label",
    )
    obs["analysis_cell_type"] = obs["outlier_cell_type"].astype(str)
    obs.loc[~confident_source | candidate, "analysis_cell_type"] = "Unresolved"
    obs.loc[provisional, "analysis_cell_type"] = "RGC-like"
    obs["rgc_anchor_genes_detected"] = anchor_count
    obs["rgc_support_genes_detected"] = support_count
    obs["amacrine_genes_detected"] = ac_count

    obs.to_csv(out / "cell_label_audit.tsv.gz", sep="\t", compression="gzip")
    pd.concat([obs.loc[candidate], marker_counts.loc[candidate].add_prefix("UMI_")], axis=1).to_csv(
        out / "rgc_candidate_cells.tsv.gz", sep="\t", compression="gzip"
    )
    detection_tables = []
    marker_long = detected.assign(label=obs["outlier_cell_type"].to_numpy())
    for label, block in marker_long.groupby("label", observed=True):
        detection_tables.append(pd.DataFrame({
            "inherited_label": label, "cells": len(block),
            "gene": marker_counts.columns, "cells_detected": block[marker_counts.columns].sum().to_numpy(),
        }))
    detection = pd.concat(detection_tables, ignore_index=True)
    detection["observed_in_atlas_features"] = detection["gene"].isin(available)
    detection["pct_detected"] = 100 * detection["cells_detected"] / detection["cells"]
    detection.to_csv(out / "marker_detection_by_inherited_label.tsv", sep="\t", index=False)

    for group in ("week", "sample", "leiden_integrated", "outlier_annotation_source"):
        stats = obs.assign(inherited_rgc=candidate, provisional_rgc=provisional).groupby(
            group, observed=True
        ).agg(
            cells=("outlier_cell_type", "size"), inherited_rgc=("inherited_rgc", "sum"),
            provisional_rgc=("provisional_rgc", "sum"),
        )
        for col in ("inherited_rgc", "provisional_rgc"):
            stats[f"pct_{col}"] = 100 * stats[col] / stats["cells"]
        stats.to_csv(out / f"rgc_by_{group}.tsv", sep="\t")
    print(f"RGC audit: {candidate.sum():,} inherited, {provisional.sum():,} marker-supported provisional")
    return obs


def pseudobulk(atlas_path, obs, n_features):
    keys = ["sample", "week", "group", "batch", "chemistry", "in_std13",
            "library_is_independent_of_bd180c", "analysis_cell_type"]
    groups, idx = np.unique(
        obs.groupby(keys, observed=True, sort=True).ngroup().to_numpy(), return_inverse=True
    )
    info = obs.assign(group_id=idx).groupby("group_id")[keys].first().loc[groups]
    info["n_cells"] = np.bincount(idx)
    totals = sparse.csr_matrix((len(info), n_features), dtype=np.int64)
    with h5py.File(atlas_path, "r") as handle:
        counts = sparse_dataset(handle["layers/counts"])
        for start in range(0, len(obs), 2048):
            stop = min(start + 2048, len(obs))
            chunk = counts[start:stop]
            if not (np.isfinite(chunk.data).all() and (chunk.data >= 0).all()
                    and np.equal(chunk.data, np.rint(chunk.data)).all()):
                raise ValueError("Expected nonnegative integer-valued UMI counts")
            membership = sparse.csr_matrix(
                (np.ones(stop - start, dtype=np.int64), (idx[start:stop], np.arange(stop - start))),
                shape=(len(info), stop - start),
            )
            totals += membership @ chunk.astype(np.int64)
    expected = obs["total_counts_retained"].astype("int64").sum()
    if totals.sum() != expected:
        raise ValueError("Pseudobulk UMI total differs from the saved retained atlas count")
    return info, totals


def read_models(gtf, var):
    by_id = {model: i for i, model in enumerate(var.index)}
    pattern = re.compile(r'transcript_id "([^"]+)"')
    models = defaultdict(list)
    with gtf.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            if f[2] != "exon":
                continue
            model = pattern.search(f[8]).group(1)
            if model in by_id:
                models[by_id[model]].append((int(f[3]) - 1, int(f[4])))
    if len(models) != len(var):
        missing = set(range(len(var))) - models.keys()
        raise ValueError(f"GTF missing {len(missing)} atlas models, e.g. {var.index[min(missing)]}")
    loci = defaultdict(dict)
    for i, row in enumerate(var.itertuples()):
        if pd.isna(row.associated_gene):
            continue
        gene_key = str(row.gene_id).split(".")[0] if pd.notna(row.gene_id) else str(row.associated_gene)
        locus = (str(row.associated_gene), gene_key, row.chrom, row.strand)
        exons = tuple(sorted(set(models[i])))
        if any(left[1] >= right[0] for left, right in zip(exons, exons[1:])):
            raise ValueError(f"Invalid adjacent exons for {row.Index}")
        loci[locus][i] = exons
    return loci


def event_models(loci, min_site_shift=6, retention_flank=10):
    """Return local contrasts as disjoint chain-index sets (0-based boundaries)."""
    for locus, transcripts in loci.items():
        if len(transcripts) < 2:
            continue
        introns = defaultdict(set)
        triples = defaultdict(set)
        for idx, exons in transcripts.items():
            for left, right in zip(exons, exons[1:]):
                introns[(left[1], right[0])].add(idx)
            for left, middle, right in zip(exons, exons[1:], exons[2:]):
                triples[(left[1], right[0], middle)].add(idx)

        by_flank = defaultdict(list)
        for (left_end, right_start, middle), include in triples.items():
            skip = introns.get((left_end, right_start))
            if skip:
                yield locus, "SE", (left_end, *middle, right_start), include, skip
            by_flank[(left_end, right_start)].append((middle, include))
        for (left_end, right_start), middles in by_flank.items():
            for (m1, a), (m2, b) in combinations(sorted(middles), 2):
                # Remove pairs with observed co-inclusion in this context.
                if m1[1] <= m2[0]:
                    joint = (introns.get((left_end, m1[0]), set())
                             & introns.get((m2[1], right_start), set()))
                    if not joint:
                        yield locus, "MXE_candidate", (left_end, *m1, *m2, right_start), a, b

        for fixed in (0, 1):
            by_site = defaultdict(list)
            for intron in introns:
                by_site[intron[fixed]].append(intron)
            kind = "A5SS" if (fixed == 1) == (locus[3] == "+") else "A3SS"
            for group in by_site.values():
                for a, b in combinations(sorted(group), 2):
                    if b[1 - fixed] - a[1 - fixed] >= min_site_shift:
                        # Inclusion denotes the longer exon / shorter intron.
                        inc, exc = (b, a) if fixed == 1 else (a, b)
                        yield locus, kind, (*inc, *exc), introns[inc], introns[exc]

        for (a, b), spliced in introns.items():
            retained = {
                idx for idx, exons in transcripts.items()
                if any(s <= a - retention_flank and e >= b + retention_flank for s, e in exons[1:-1])
            }
            if retained:
                yield locus, "IR_candidate", (a, b), retained, spliced


def quantify_events(loci, var, bulk, min_arm_umi, min_arm_libraries, groups):
    totals = np.asarray(bulk.sum(axis=0)).ravel()
    sample_idx, samples = pd.factorize(groups["sample"])
    sample_map = sparse.csr_matrix(
        (np.ones(len(groups), dtype=np.int64), (sample_idx, np.arange(len(groups)))),
        shape=(len(samples), len(groups)),
    )
    independent = ~samples.isin(["BD180c_ribodepleted"])
    library = (sample_map @ bulk).toarray()[independent]
    sources = var["chain_source_class"].astype(str).to_numpy()
    metadata = []
    arms = [[], []]
    for locus, kind, coords, raw_a, raw_b in event_models(loci):
        a, b = sorted(raw_a - raw_b), sorted(raw_b - raw_a)
        if not a or not b or min(totals[a].sum(), totals[b].sum()) < min_arm_umi:
            continue
        lib_counts = [library[:, ids].sum(axis=1) for ids in (a, b)]
        arm_totals = [x.sum() for x in lib_counts]
        arm_libraries = [np.count_nonzero(x >= 3) for x in lib_counts]
        if min(arm_totals) < min_arm_umi or min(arm_libraries) < min_arm_libraries:
            continue
        gene, gene_id, chrom, strand = locus
        event_id = "|".join((kind, gene, gene_id, chrom, strand, *map(str, coords)))
        rec = dict(event_id=event_id, gene=gene, gene_id=gene_id, chrom=chrom, strand=strand,
                   event_type=kind, coordinates=",".join(map(str, coords)))
        for prefix, ids, n, libs in zip(("inclusion", "exclusion"), (a, b), arm_totals, arm_libraries):
            rec[f"{prefix}_chains"] = ",".join(var.index[ids])
            rec[f"{prefix}_umi"] = n
            rec[f"{prefix}_supported_libraries"] = libs
            rec[f"{prefix}_sources"] = ",".join(sorted(set(sources[ids])))
        for arm, ids in zip(arms, (a, b)):
            arm.append(ids)
        metadata.append(rec)
    event_table = pd.DataFrame(metadata)
    if event_table.empty or not event_table["event_id"].is_unique:
        raise ValueError("Expected nonempty event table with unique events")
    event_counts = []
    for memberships in arms:
        model_idx = np.concatenate(memberships)
        event_idx = np.repeat(np.arange(len(memberships)), list(map(len, memberships)))
        assignment = sparse.csr_matrix(
            (np.ones(len(model_idx), dtype=np.int64), (model_idx, event_idx)),
            shape=(len(var), len(memberships)),
        )
        event_counts.append(bulk @ assignment)
    return event_table, event_counts


def run(atlas, labels, gtf, out, min_arm_umi=20, min_arm_libraries=2):
    out.mkdir(parents=True, exist_ok=True)
    obs, var, comparison = load_metadata(atlas, labels)
    obs = annotation_audit(atlas, obs, var, out)
    groups, bulk = pseudobulk(atlas, obs, len(var))
    print(f"Quantifying events in {len(groups)} library by label groups from {bulk.sum():,} UMIs")
    loci = read_models(gtf, var)
    metadata, (inclusion, exclusion) = quantify_events(
        loci, var, bulk, min_arm_umi, min_arm_libraries, groups
    )
    metadata.to_csv(out / "events.tsv.gz", sep="\t", index=False, compression="gzip")
    groups.to_csv(out / "pseudobulk_groups.tsv", sep="\t")
    sparse.save_npz(out / "inclusion_umi.npz", inclusion)
    sparse.save_npz(out / "exclusion_umi.npz", exclusion)
    summary = {
        "atlas": str(atlas), "labels": str(labels), "gtf": str(gtf),
        "manifest": str(POOL / "samples.tsv"), "cells": len(obs), "chains": len(var),
        "libraries": int(obs["sample"].nunique()), "pseudobulk_umi": int(bulk.sum()),
        "min_arm_umi": min_arm_umi, "min_arm_libraries": min_arm_libraries,
        "min_umi_per_supporting_library": 3, "min_alt_site_shift_bp": 6,
        "events_by_type": {str(k): int(v) for k, v in metadata.event_type.value_counts().items()},
        "atlas_comparison_metadata": comparison,
    }
    (out / "run_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    print(metadata.event_type.value_counts().to_string())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", default=ATLAS, type=Path)
    parser.add_argument("--labels", default=LABELS, type=Path)
    parser.add_argument("--gtf", default=CATALOGUE, type=Path)
    parser.add_argument("--out", default=RESULTS, type=Path)
    parser.add_argument("--min-arm-umi", type=int, default=20)
    parser.add_argument("--min-arm-libraries", type=int, default=2)
    args = parser.parse_args()
    run(args.atlas, args.labels, args.gtf, args.out, args.min_arm_umi, args.min_arm_libraries)


if __name__ == "__main__":
    main()
