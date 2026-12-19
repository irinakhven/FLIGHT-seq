"""
ed9_span_audit.py
=================
Audit of the Fig. 5 / Extended Data Fig. 9 claims against SPANNING-READ junction counts.

The retina comparison (nova04/05, fig08, splicing_correlation_maps) counts an organoid junction as the UMIs of every
splice chain that contains it (chain-assignment counts, from the joint chain matrix). The flightcollapse pooled run
also writes read-level junction counts: molecules whose alignment contains the junction (organoids_pooled.junctions.tsv.gz,
n_mols; all 19 libraries and all barcodes pooled). Here every organoid quantity that drives a claim is recomputed from
those spanning molecules and compared with the chain-assignment value (pooled over the 18 replicate libraries):

  1. novel junctions: organoid PSI vs the annotated shared-site partner; nova04 rule re-applied with a pooled
     reference (spanning vs chain-assignment, same rule) -> classes of the 4,338 key junctions and of the 733 organoid-biased
  2. annotated-isoform switches (nova05, 430 with a shared-site junction pair): organoid PSI of the retina-top junction
  3. Fig. 5b events: event-junction PSI within its donor/acceptor group (6 nt)
  4. annotated-site PCA (approximation of Fig. 5a on the junctions of the retina count table): where the pooled
     organoid profile lands when built from spanning reads instead of chain-assignment counts
Outputs (OUT): span_novel_junctions.tsv.gz, span_switches.tsv, span_events.tsv, span_pca.tsv, span_summary.json
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
AN = Path(os.environ.get("ANALYSIS_DIR", ROOT / "organoid_vs_retina_all19"))
# ============================== CONFIG ======================================
CONFIG = {
    "SPAN": Path(os.environ.get("SPAN_JUNCTIONS", ROOT / "pooled/flightcollapse_063_dedup_no3p/organoids_pooled.junctions.tsv.gz")),
    "PREP": Path(os.environ.get("PREP_PKL", HERE / "data/prep.pkl")),        # rv/prep.py: retina (R) and organoid (O) junction counts
    "R4_DIR": Path(os.environ.get("R4_DIR", AN / "results")),
    "RK_DIR": Path(os.environ.get("RK_DIR", AN / "results_known_isoforms")),
    "OUT": Path(os.environ.get("ED9_CHECK", HERE / "data/fsm_check")),
    "EXCLUDE_LIBS": ["BD180c_ribodepleted"],
    "SHIFT_NT": 6, "MIN_COV": 20, "SWITCH_DPSI": 0.3,
    "EVENTS": {"STX3": "chr11:59803301-59803839(+)", "SAMD11": "chr1:933974-935771(+)",
               "CAMK1D": "chr10:12432034-12553224(+)", "CACNA2D4": "chr12:1797536-1799999(-)",
               "KIF21A": "chr12:39311554-39318072(-)", "GABBR2": "chr9:98389005-98394174(-)"},
}
# ============================================================================
import json
import pickle
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(HERE))
import ed9_fsm_check as fc  # noqa: E402

PAT = re.compile(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)")


def key(j):
    c, a, b, s = PAT.match(j).groups(); return (c, s, int(a) - 1, int(b))


def load_span(cfg):
    S = pd.read_csv(cfg["SPAN"], sep="\t", usecols=["contig", "strand", "donor", "acceptor", "n_mols"])
    S = S[S.strand.isin(["+", "-"])]
    return pd.Series(S.n_mols.to_numpy(float), index=pd.MultiIndex.from_arrays([S.contig, S.strand, S.donor, S.acceptor]))


def get(series, keys):
    return series.reindex(pd.MultiIndex.from_tuples(keys)).fillna(0).to_numpy()


def novel(cfg, SP, O):
    P = pd.read_csv(cfg["R4_DIR"] / "retina_novel_junction_fidelity.tsv.gz", sep="\t")
    P = P[P.shared_site_annotated_control.notna()].copy()
    kn = [key(j) for j in P.junction]; kc = [key(j) for j in P.shared_site_annotated_control]
    P["span_n"], P["span_c"] = get(SP, kn), get(SP, kc)
    P["mat_n"], P["mat_c"] = get(O, kn), get(O, kc)
    for arm in ["span", "mat"]:
        ref, cls = fc.classify(P[f"{arm}_n"].to_numpy(), P[f"{arm}_c"].to_numpy(), P.ret_n.fillna(0).to_numpy(),
                               P.ret_c.fillna(0).to_numpy(), fc.CONFIG)
        P[f"psi_{arm}"], P[f"cls_{arm}"] = ref, cls
    return P


def switches(cfg, SP, O):
    S = pd.read_csv(cfg["RK_DIR"] / "known_isoform_switches.tsv", sep="\t")
    S = S[S.identifiable_and_covered & (S.category != "3prime_bias_risk")].copy()
    W = S[S.ret_top_junction.notna() & (S.ret_top_junction != "")].copy()
    kr = [key(j) for j in W.ret_top_junction]; ko = [key(j) for j in W.org_top_junction]
    for arm, ser in [("span", SP), ("mat", O)]:
        r, o = get(ser, kr), get(ser, ko)
        W[f"psi_ret_junction_{arm}"] = np.where(r + o >= cfg["MIN_COV"], r / np.maximum(r + o, 1), np.nan)
    W["holds_span"] = (W.pair_psi_ret - W.psi_ret_junction_span) >= cfg["SWITCH_DPSI"]
    return S, W


def events(cfg, SP, O):
    rows = []
    for g, j in cfg["EVENTS"].items():
        c, s, a, b = key(j); t = cfg["SHIFT_NT"]
        for arm, ser in [("span", SP), ("mat", O)]:
            ix = ser.index
            sel = (ix.get_level_values(0) == c) & (ix.get_level_values(1) == s)
            L = ix.get_level_values(2)[sel].to_numpy(); Rr = ix.get_level_values(3)[sel].to_numpy(); v = ser.to_numpy()[sel]
            grp = (np.abs(L - a) <= t) | (np.abs(Rr - b) <= t); ev = (np.abs(L - a) <= t) & (np.abs(Rr - b) <= t)
            num, den = v[ev].sum(), v[grp].sum()
            rows.append(dict(gene=g, junction=j, arm=arm, event=num, site=den, psi=num / den if den else np.nan))
    return pd.DataFrame(rows)


def pca_check(cfg, R, O_lib, SP, annotated):
    """annotated splice-site features as in splicing_correlation_maps.psi_features (exact coordinates)"""
    keys = list(R.index)
    tot = R.sum(axis=1).to_numpy() + O_lib.sum(axis=1).to_numpy()
    groups = defaultdict(list)
    for i, (c, s, a, b) in enumerate(keys):
        if tot[i] > 0:
            groups[(c, s, "d", a)].append(i); groups[(c, s, "a", b)].append(i)
    feats = []
    for ks in groups.values():
        if len(ks) < 2:
            continue
        isann = np.array([keys[k] in annotated for k in ks])
        if not isann.all():          # annotated features: groups of annotated junctions only
            continue
        major = ks[int(np.argmax(tot[ks]))]
        feats += [(k, ks) for k in ks if k != major]
    X = pd.concat([R, O_lib], axis=1)
    Xn = X.to_numpy()
    sp = get(SP, keys); mat = O_lib.sum(axis=1).to_numpy()
    num = np.vstack([Xn[k] for k, ks in feats]); den = np.vstack([Xn[ks].sum(0) for k, ks in feats])
    PSI = np.where(den >= cfg["MIN_COV"], num / np.maximum(den, 1e-12), np.nan)
    keep = ~np.isnan(PSI).any(1)
    psi_sp = np.array([sp[k] / max(sp[ks].sum(), 1e-12) for k, ks in feats])
    psi_mat = np.array([mat[k] / max(mat[ks].sum(), 1e-12) for k, ks in feats])
    covs = np.array([sp[ks].sum() for k, ks in feats]) >= cfg["MIN_COV"]
    keep &= covs
    Xk = PSI[keep]; mu = Xk.mean(1, keepdims=True); Xc = (Xk - mu).T
    _, Sv, Vt = np.linalg.svd(Xc, full_matrices=False); ve = Sv ** 2 / (Sv ** 2).sum()
    sc = pd.DataFrame(Xc @ Vt[:2].T, index=list(X.columns), columns=["PC1", "PC2"])
    for nm_, v in [("organoids pooled, chain-assignment", psi_mat), ("organoids pooled, spanning reads", psi_sp)]:
        sc.loc[nm_] = (v[keep] - mu.ravel()) @ Vt[:2].T
    sc["kind"] = ["retina"] * R.shape[1] + ["organoid"] * O_lib.shape[1] + ["pooled", "pooled"]
    if sc.loc[sc.kind == "retina", "PC1"].mean() < 0:
        sc[["PC1"]] *= -1
    diff = np.abs(psi_sp[keep] - psi_mat[keep])
    return sc, dict(features=int(keep.sum()), pc1_var=round(float(ve[0]), 3),
                    psi_spearman_span_vs_mat=round(float(stats.spearmanr(psi_sp[keep], psi_mat[keep])[0]), 3),
                    median_abs_diff=round(float(np.median(diff)), 4), frac_diff_gt_0_2=round(float((diff > 0.2).mean()), 4))


def main(cfg=CONFIG):
    out = cfg["OUT"]; out.mkdir(parents=True, exist_ok=True)
    SP = load_span(cfg)
    D = pickle.load(open(cfg["PREP"], "rb"))
    olibs = [l for l in D["O"].columns if l not in cfg["EXCLUDE_LIBS"]]
    O_lib = D["O"][olibs]; O = pd.Series(O_lib.sum(axis=1).to_numpy(), index=pd.MultiIndex.from_tuples(list(O_lib.index)))
    S = {}
    # 1 novel junctions
    P = novel(cfg, SP, O)
    ok = ~(P.psi_span.isna() | P.psi_mat.isna())
    S["novel_psi_spearman_span_vs_mat"] = round(float(stats.spearmanr(P.psi_span[ok], P.psi_mat[ok])[0]), 3)
    S["novel_psi_median_abs_diff"] = round(float((P.psi_span - P.psi_mat)[ok].abs().median()), 4)
    CS = pd.read_csv(cfg["R4_DIR"] / "retina_chain_status.tsv.gz", sep="\t", low_memory=False)
    K = CS[CS.key_junction.notna() & CS.confidence.isin(["high", "medium"])].drop_duplicates("key_junction")
    K = K[K.retina_chain_class.isin(["retina_supported", "partly_supported", "reduced", "organoid_biased", "early_only"])]
    K = K[["chain_name", "associated_gene", "retina_chain_class", "event_type", "key_junction"]].merge(
        P[["junction", "psi_span", "psi_mat", "cls_span", "cls_mat", "span_n", "span_c"]], left_on="key_junction", right_on="junction", how="left")
    for arm in ["mat", "span"]:
        v = K[f"cls_{arm}"].fillna("untestable").value_counts(); t = v.drop("untestable", errors="ignore").sum()
        S[f"key_{arm}"] = dict(testable=int(t), used=round(float(v.get("retina_supported", 0) / t), 3),
                               biased=round(float(v.get("organoid_biased", 0) / t), 3))
    both = K[(K.cls_mat.fillna("untestable") != "untestable") & (K.cls_span.fillna("untestable") != "untestable")]
    S["key_class_agreement_span_vs_mat"] = round(float((both.cls_mat == both.cls_span).mean()), 3)
    b = K[K.retina_chain_class == "organoid_biased"]
    S["nova04_biased_733_under_span"] = b.cls_span.fillna("untestable").value_counts().to_dict()
    S["nova04_biased_span_psi_lt_0.05"] = int((b.psi_span < 0.05).sum())
    K.to_csv(out / "span_key_junctions.tsv", sep="\t", index=False)
    P.to_csv(out / "span_novel_junctions.tsv.gz", sep="\t", index=False)
    # 2 switches
    Sw, W = switches(cfg, SP, O)
    ok = W.psi_ret_junction_span.notna()
    S["switches"] = dict(total=int(len(Sw)), with_pair=int(len(W)), span_covered=int(ok.sum()),
                         holds=int(W.holds_span[ok].sum()), holds_frac=round(float(W.holds_span[ok].mean()), 3),
                         spearman_span_vs_mat=round(float(stats.spearmanr(W.psi_ret_junction_span[ok], W.psi_ret_junction_mat[ok], nan_policy="omit")[0]), 3),
                         nova05_pair_psi_vs_mat_spearman=round(float(stats.spearmanr(W.pair_psi_org[ok], W.psi_ret_junction_mat[ok], nan_policy="omit")[0]), 3),
                         by_category=W[ok].groupby("category").holds_span.mean().round(3).to_dict())
    W.to_csv(out / "span_switches.tsv", sep="\t", index=False)
    # 3 events
    E = events(cfg, SP, O); E.to_csv(out / "span_events.tsv", sep="\t", index=False)
    # 4 PCA
    JD = pickle.load(open(cfg["PREP"].with_name("jx_detect.pkl"), "rb"))
    annotated = set(JD.index[JD.annot.to_numpy()]) if "k" not in JD.columns else set(JD.k[JD.annot])
    sc, pinfo = pca_check(cfg, D["R"], D["O"][olibs].reindex(D["R"].index).fillna(0), SP, annotated)
    sc.to_csv(out / "span_pca.tsv", sep="\t"); S["pca"] = pinfo
    S["pca_pc1"] = dict(retina_median=round(float(sc[sc.kind == "retina"].PC1.median()), 2),
                        organoid_median=round(float(sc[sc.kind == "organoid"].PC1.median()), 2),
                        pooled_chain=round(float(sc.loc["organoids pooled, chain-assignment", "PC1"]), 2),
                        pooled_span=round(float(sc.loc["organoids pooled, spanning reads", "PC1"]), 2))
    json.dump(S, open(out / "span_summary.json", "w"), indent=1, default=str)
    print(json.dumps(S, indent=1, default=str)); print(E.pivot(index="gene", columns="arm", values="psi").round(3))


if __name__ == "__main__":
    main()
