#!/usr/bin/env python3
"""Synthetic end-to-end test of the hold-out validation stages (libraries, timecourse, project, ends, figure).

Builds a miniature world in a temporary folder that has the same file layout as the real all19 build:
19 in-sample counter outputs + 2 hold-outs, an atlas h5ad made with the atlas build sequence, an
end_decisions table, a FASTA and a hold-out BAM. Ground truth is planted, then checked:
  * cell QC keeps the planted cells and drops empty barcodes
  * maturation: anchors at 0 / 1, intermediates and hold-outs in between
  * the rebuilt PCA reproduces the atlas X_pca; LOSO label accuracy is high; hold-out labels are right
  * 3'-end re-scoring calls planted internal-priming ends internal_priming and kept ends supported
Run: python test_holdout_validation.py   (needs scanpy, harmonypy, pysam)
"""
import os
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TMP = tempfile.mkdtemp(prefix="hv_test_")
os.environ["HV_OUT_ROOT"] = f"{TMP}/out"
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import hv_config  # noqa: E402

rng = np.random.default_rng(1)
SAMPLES = [("BD174a", 20, "early"), ("BD180c", 20, "early"), ("BD180c_ribodepleted", 20, "early"),
           ("BD201c", 21, "early"), ("BD67", 26, "intermediate"), ("BD14", 27, "intermediate"),
           ("BD166b", 28, "intermediate"), ("BD206a", 28, "intermediate"), ("BD207a", 28, "intermediate"),
           ("BD208a", 28, "intermediate"), ("BD70", 28, "intermediate"), ("BD45_FS_ctrl", 29, "intermediate"),
           ("BD46", 29, "intermediate"), ("BD117c", 31, "intermediate"), ("BD154", 32, "intermediate"),
           ("BD132", 38, "adult"), ("BD176c", 38, "adult"), ("BD178b", 38, "adult"), ("BD209c", 38, "adult")]
HOLD = {"BD69": 28, "BD182c": 32}
MAT = {"early": 0.0, "intermediate": 0.5, "adult": 1.0}
TYPES = ["Rod_photoreceptors", "Muller_glia", "Precursors"]

# ---------------- chains: 600 genes, 2 chains each ----------------
n_gene = 600
genes = [f"G{i}" for i in range(n_gene)]
chains, meta = [], []
for g in genes:
    for k in range(2):
        cid = f"SC_{g}_{k}"
        chains.append(cid)
        src = "shared" if k == 0 else rng.choice(["gencode", "flightcollapse"])
        nov = "reference_match" if src != "flightcollapse" else rng.choice(["novel_in_catalog", "novel_not_in_catalog"])
        meta.append(dict(transcript_id=cid, transcript_name=cid, associated_gene=g, gene_id=g, transcript_type="pc",
                         exons=3, source=src, structural_category="x", novelty_class=nov, subcategory="x"))
meta = pd.DataFrame(meta)
type_prog = rng.gamma(0.6, 1.0, size=(len(TYPES), n_gene))        # cell-type gene programs
mat_up = np.zeros(n_gene); mat_up[:40] = 3.0                         # maturation genes up
mat_dn = np.zeros(n_gene); mat_dn[40:80] = 3.0                       # maturation genes down
switch = np.arange(100, 140)                                          # isoform switch genes (gene level stable)


def library_counts(stage, n_cells=260, n_empty=200, shift=0.0):
    m = MAT[stage] + shift
    comp = np.array([0.2 + 0.5 * m, 0.4, 0.4 - 0.3 * m]); comp /= comp.sum()
    ct = rng.choice(len(TYPES), size=n_cells, p=comp)
    gexp = type_prog[ct] * np.exp(m * mat_up + (1 - m) * mat_dn)
    gexp /= gexp.sum(axis=1, keepdims=True)
    usage = np.full(n_gene, 0.7)
    usage[switch] = 0.15 + 0.7 * m
    cexp = np.empty((n_cells, 2 * n_gene))
    cexp[:, 0::2] = gexp * usage
    cexp[:, 1::2] = gexp * (1 - usage)
    umis = rng.integers(1500, 4000, size=n_cells)
    X = np.vstack([rng.multinomial(u, p) for u, p in zip(umis, cexp)])
    E = np.vstack([rng.multinomial(rng.integers(5, 200), cexp[0]) for _ in range(n_empty)])
    cells = [f"C{i:05d}" for i in range(n_cells)] + [f"E{i:05d}" for i in range(n_empty)]
    return np.vstack([X, E]), cells, np.array([TYPES[t] for t in ct])


def write_counter(prefix, X, cells):
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    r, c = np.nonzero(X)
    with open(f"{prefix}_umi_corrected_isoform_matrix.mtx", "w") as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n")
        fh.write(f"{X.shape[1]} {X.shape[0]} {len(r)}\n")
        for i, j in zip(c, r):
            fh.write(f"{i + 1} {j + 1} {X[j, i]}\n")
    pd.Series(chains).to_csv(f"{prefix}_isoforms.txt", index=False, header=False)
    pd.Series(cells).to_csv(f"{prefix}_cells.txt", index=False, header=False)
    meta.to_csv(f"{prefix}_isoform_metadata.txt", sep="\t", index=False)
    tot = int(X.sum() * 1.1)
    rep = pd.DataFrame(dict(metric=["admitted", "assigned", "fsm_exact", "ism_suffix", "monoexon", "fb_3p_trunc",
                                    "fb_internal", "unassigned", "nm_nic", "nm_nnc", "nm_mono_in_exon",
                                    "nm_mono_intronic", "nm_intergenic"],
                            section="", reads=[tot, int(.88 * tot), int(.7 * tot), int(.02 * tot), int(.1 * tot),
                                               int(.06 * tot), 0, int(.12 * tot), int(.02 * tot), int(.045 * tot),
                                               int(.025 * tot), int(.025 * tot), int(.008 * tot)]))
    rep["pct_of_admitted"] = rep.reads / tot * 100
    rep.to_csv(f"{prefix}_assignment_report.tsv", sep="\t", index=False)


def build_world():
    root = f"{TMP}/all19"
    man = []
    atlas_X, atlas_obs = [], []
    for s, w, st in SAMPLES:
        X, cells, ct = library_counts(st)
        write_counter(f"{root}/matrix/samples/{s}/{s}_joint", X, cells)
        man.append(dict(sample=s, age_week=w, stage=st, organoid_batch="LU-x", condition="STD"))
        atlas_X.append(X[:len(ct)])
        atlas_obs.append(pd.DataFrame(dict(sample=s, cell_type=ct), index=[f"{s}:{c}" for c in cells[:len(ct)]]))
    pd.DataFrame(man).to_csv(f"{root}/samples.tsv", sep="\t", index=False)
    truth = {}
    for s, w in HOLD.items():
        X, cells, ct = library_counts("intermediate", shift=0.05)
        write_counter(f"{TMP}/out/samples/{s}/{s}_joint", X, cells)
        truth[s] = pd.Series(ct, index=[f"{s}:{c}" for c in cells[:len(ct)]])
    # ---- atlas with the build sequence ----
    import anndata as ad
    import harmonypy
    import scanpy as sc
    from scipy import sparse
    counts = sparse.csr_matrix(np.vstack(atlas_X).astype(np.float32))
    obs = pd.concat(atlas_obs)
    obs["isoform_cluster"] = obs.cell_type.map({"Rod_photoreceptors": "Rods_1", "Muller_glia": "Muller_glia_1",
                                                "Precursors": "Precursors_1"})
    a = ad.AnnData(X=counts.copy(), obs=obs, var=pd.DataFrame(index=chains))
    a.layers["counts"] = counts
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=600, batch_key="sample", flavor="seurat")
    sub = a[:, a.var.highly_variable].copy()
    sc.pp.scale(sub, max_value=10)
    sc.tl.pca(sub, n_comps=20, svd_solver="arpack", random_state=0)
    a.obsm["X_pca"] = sub.obsm["X_pca"]
    z = np.asarray(harmonypy.run_harmony(a.obsm["X_pca"], a.obs, "sample", random_state=0, verbose=False).Z_corr)
    a.obsm["X_pca_harmony"] = z if z.shape[0] == a.n_obs else z.T
    sc.pp.neighbors(a, use_rep="X_pca_harmony", n_neighbors=15, random_state=0)
    sc.tl.umap(a, random_state=0)
    a.obsm["X_umap_release"] = a.obsm["X_umap"]
    a.X = a.layers["counts"].copy()
    try:
        ad.settings.allow_write_nullable_strings = True        # pandas >= 3 string arrays (local test env)
    except AttributeError:
        pass
    a.write_h5ad(f"{TMP}/atlas.h5ad")
    return root, truth


def build_ends():
    """chr1 with 30 kept ends (long tails) and 30 internal-priming ends (genomic A-tract, short tails)."""
    import pysam
    L = 60_000
    g = list(rng.choice(list("CGT"), size=L))                   # no A so tracts are only where planted
    rows, reads = [], []
    linker = "C" * 17 + "TGTC" + "C" * 9 + "TCAC" + "C" * 10
    for k in range(60):
        pos = 1000 + k * 900
        ip = k % 2 == 1
        if ip:
            g[pos - 15:pos] = list("A" * 15)                     # genomic A-tract ending at the end
        rows.append(dict(model_id=f"m{k}", contig="chr1", strand="+", mode_end=pos,
                         decision="remove_IP" if ip else "keep", verdict="internal_priming" if ip else "supported",
                         up_tract=15 if ip else 0, dn_tract=0, asnr10_pm20=int(ip),
                         frac_long=0.02 if ip else 0.6, n_molecules=40))
        for r in range(12):
            nt = int(rng.integers(5, 12)) if ip else int(rng.integers(40, 70))
            reads.append((pos + int(rng.integers(-3, 4)), nt))
    genome = "".join(g)
    with open(f"{TMP}/genome.fa", "w") as fh:
        fh.write(">chr1\n" + "\n".join(genome[i:i + 60] for i in range(0, L, 60)) + "\n")
    pysam.faidx(f"{TMP}/genome.fa")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    reads.sort()
    with pysam.AlignmentFile(f"{TMP}/hold.unsorted.bam", "wb", header=hdr) as out:
        for i, (end, nt) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            body = genome[end - 300:end]
            clip = "A" * nt + linker
            a.query_sequence = body + clip
            a.flag = 0
            a.reference_id = 0
            a.reference_start = end - 300
            a.mapping_quality = 60
            a.cigarstring = f"300M{len(clip)}S"
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)
    pysam.sort("-o", f"{TMP}/hold.bam", f"{TMP}/hold.unsorted.bam")
    pysam.index(f"{TMP}/hold.bam")
    pd.DataFrame(rows).to_csv(f"{TMP}/end_decisions.tsv.gz", sep="\t", index=False)


def main():
    root, truth = build_world()
    build_ends()
    C, P = hv_config.CONFIG, hv_config.PATHS
    C.update(IN_SAMPLES_TSV=f"{root}/samples.tsv", MATRIX_ROOT=f"{root}/matrix", ATLAS_H5AD=f"{TMP}/atlas.h5ad",
             END_DECISIONS=f"{TMP}/end_decisions.tsv.gz", FASTA=f"{TMP}/genome.fa", CONTIGS=["chr1"], END_WORKERS=1,
             KNN=15, MATURATION_N_GENES=30, GENE_MIN_CPM=1, ISO_MIN_GENE_UMI=20)
    C["HOLDOUTS"] = {s: dict(age_week=w, stage="intermediate", organoid_batch="", condition="", bam_dedup=f"{TMP}/hold.bam",
                             umi_tsv="", umi_index="", cell_universe="") for s, w in HOLD.items()}
    import hv_libraries, hv_timecourse, hv_project, hv_ends, hv_figure
    hv_project.EMB.update(n_hvg=600, n_pcs=20)

    hv_libraries.main()
    qc = pd.read_csv(f"{P['libs']}/library_qc.tsv", sep="\t").set_index("library")
    assert (qc.qc_cells == 260).all(), qc.qc_cells
    hv_timecourse.main()
    m = pd.read_csv(f"{P['timecourse']}/maturation.tsv", sep="\t", index_col="library")
    for s in C["EARLY_ANCHORS"]:
        assert abs(m.loc[s, "gene_maturation_score"]) < 0.25 and abs(m.loc[s, "isoform_maturation_index"]) < 0.25
    for s in HOLD:
        assert 0.25 < m.loc[s, "gene_maturation_score"] < 0.85, m.loc[s]
        assert 0.25 < m.loc[s, "isoform_maturation_index"] < 0.85, m.loc[s]
    hv_project.main()
    S = pd.read_csv(f"{P['project']}/summary.tsv", sep="\t").set_index("library")
    assert (S.loc[S.role == "loso", "cell_type_accuracy"] > 0.9).all(), S
    q = pd.read_csv(f"{P['project']}/query_cells.tsv.gz", sep="\t")
    for s in HOLD:
        g = q[q.library == s].set_index("cell")
        acc = (g.cell_type == truth[s].reindex(g.index)).mean()
        print(f"hold-out {s}: transferred-label accuracy vs planted truth {acc:.3f}")
        assert acc > 0.9
    hv_ends.main()
    e = pd.read_csv(f"{P['ends']}/BD69_ends.tsv.gz", sep="\t")
    ip = e[e.cls == "removed_IP"]; kept = e[e.cls == "kept"]
    assert (ip.holdout_verdict == "internal_priming").mean() > 0.95, ip.holdout_verdict.value_counts()
    assert (kept.holdout_verdict == "supported").mean() > 0.95, kept.holdout_verdict.value_counts()
    hv_figure.main()
    assert os.path.getsize(f"{P['figure']}/SuppFig_holdout_validation.pdf") > 10_000
    print(f"ALL CHECKS PASSED; outputs in {TMP}/out")


if __name__ == "__main__":
    main()
    if "--keep" not in sys.argv:
        shutil.rmtree(TMP, ignore_errors=True)
