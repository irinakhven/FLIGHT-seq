"""
corr_fetal.py
=============
Sample-by-sample Spearman correlation of splice-site usage (PSI) as in splicing_correlation_maps.py, with the 13 fetal
whole-retina libraries (Hoshino 2017, recount3 SRP119766, D52-D136) added as extra columns.

Features and their splice-site groups are defined exactly as before (adult retina + Iso-Seq + organoid counts; covered
in >= 70% of retina and of organoid libraries), so every existing value is unchanged; fetal PSI is computed on the same
features (>= MIN_COV reads in the splice-site group). Organoid composition matching does not apply to fetal libraries.
Outputs: RES_DIR/correlation_maps/spearman_psi_{annotated,novel}_{allcells,matched}_with_fetal.tsv,
fetal_vs_retina_median_spearman.tsv and corr_with_fetal.json.
"""
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("FIG_NUCLEI", "")
os.environ.setdefault("FIG_FETAL", "1")
import fig08_isoform_fidelity as f8     # noqa: E402
sc = f8.sc

# ============================== CONFIG ======================================
CONFIG = dict(f8.CONFIG)
CONFIG.update({
    "MIN_COV_FETAL": 20,
    "OUT_JSON": Path(os.environ.get("OUT_JSON", f8.CONFIG["RES_DIR"] / "correlation_maps/corr_with_fetal.json")),
    "BASE_JSON": Path(os.environ["BASE_JSON"]) if "BASE_JSON" in os.environ else None,
    "FETAL_GROUP": "Fetal retina D52–136",
})
# ============================================================================

import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402


def fetal_counts(cfg, FL, CL, index):
    stem = cfg["RECOUNT_DIR"] / f"sra.junctions.{cfg['FETAL_PROJECT']}.ALL"
    rr = pd.read_csv(f"{stem}.RR.gz", sep="\t", usecols=[0, 1, 2, 4], low_memory=False)
    kmap = np.array([(CL.lookup(c, st, a, b) if st in "+-" else None) for c, a, b, st in rr.itertuples(index=False, name=None)], dtype=object)
    mm = pd.read_csv(f"{stem}.MM.gz", sep=r"\s+", comment="%", header=None, names=["r", "c", "v"]).iloc[1:]
    col2id = dict(zip(FL.matrix_col, FL.index))
    mm = mm[mm.c.isin(col2id)]; mm["k"] = kmap[mm.r.to_numpy() - 1]; mm = mm[mm.k.notna()]
    X = mm.groupby(["k", "c"]).v.sum().unstack(fill_value=0).rename(columns=col2id)
    JF = X.reindex(index=range(CL.n), columns=list(FL.index), fill_value=0).astype(float); JF.index = index
    return JF


def psi_with_fetal(cfg, JR, JL, JO, JOM, JF, ann, rep):
    """splicing_correlation_maps.psi_features; groups and keep from retina + Iso-Seq + organoid only"""
    X = pd.concat([JR, JL, JO], axis=1); XM = pd.concat([JR, JL, JOM], axis=1)
    Xn, XMn, Fn = X.to_numpy(), XM.to_numpy(), JF.to_numpy()
    groups = defaultdict(list)
    for k in np.where(Xn.sum(1) > 0)[0]:
        c, s, a, b = rep[k]; groups[(c, s, "d", a)].append(k); groups[(c, s, "a", b)].append(k)
    feats, nov = [], []
    for ks in groups.values():
        if len(ks) < 2:
            continue
        ks = np.array(ks); isann = np.array([k in ann for k in ks])
        if not isann.any():
            continue
        major = ks[np.argmax(np.where(isann, Xn[ks].sum(1), -1))]
        for k, an in zip(ks, isann):
            if k != major:
                feats.append((k, ks)); nov.append(not an)
    num = np.vstack([np.r_[Xn[k], Fn[k]] for k, ks in feats]); den = np.vstack([np.r_[Xn[ks].sum(0), Fn[ks].sum(0)] for k, ks in feats])
    numM = np.vstack([np.r_[XMn[k], Fn[k]] for k, ks in feats]); denM = np.vstack([np.r_[XMn[ks].sum(0), Fn[ks].sum(0)] for k, ks in feats])
    cols = list(X.columns) + list(JF.columns)
    mincov = np.array([cfg["MIN_COV_ISOSEQ"] if c in JL.columns else cfg["MIN_COV_FETAL"] if c in JF.columns else cfg["MIN_COV"] for c in cols])
    ok = den >= mincov
    PSI = np.where(ok, num / np.maximum(den, 1e-12), np.nan); PSIM = np.where(ok, numM / np.maximum(denM, 1e-12), np.nan)
    ri = [cols.index(c) for c in JR.columns]; oi = [cols.index(c) for c in JO.columns]
    base = [cols.index(c) for c in X.columns]
    keep = (ok[:, ri].mean(1) >= cfg["MIN_FRAC_COVERED"]) & (ok[:, oi].mean(1) >= cfg["MIN_FRAC_COVERED"]) & (np.nanstd(PSI[:, base], 1) > cfg["MIN_SD"])
    return PSI, PSIM, np.array(nov), keep, cols, ok


def main(cfg=CONFIG):
    out = cfg["RES_DIR"] / "correlation_maps"; out.mkdir(parents=True, exist_ok=True)
    orig = sc.nv.Clusters; sc.nv.Clusters = f8._RecClusters
    try:
        JR, JL, JO, JOM, ann, rep, libs = sc.junction_counts(cfg)
    finally:
        sc.nv.Clusters = orig
    FL = f8.fetal_libs(cfg)
    JF = fetal_counts(cfg, FL, f8._RecClusters.last, JL.index)
    PSI, PSIM, nov, keep, cols, ok = psi_with_fetal(cfg, JR, JL, JO, JOM, JF, ann, rep)
    corr = lambda P, sel: pd.DataFrame(P[sel], columns=cols).corr(method="spearman", min_periods=cfg["MIN_PAIRS"])
    R = {"annotated_allcells": corr(PSI, keep & ~nov), "novel_allcells": corr(PSI, keep & nov),
         "annotated_matched": corr(PSIM, keep & ~nov), "novel_matched": corr(PSIM, keep & nov)}
    ret_cols, lr_cols, org_cols, fet_cols = list(JR.columns), list(JL.columns), list(JO.columns), list(FL.index)
    week = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t").set_index("sample").age_week.to_dict()
    lib = libs.set_index("external_id")

    def rinfo(e):          # as splicing_correlation_maps.main
        t, p = lib.loc[e, "experiment_title"], lib.loc[e, "project"]
        if p == "SRP015336":
            return "Farkas 2013", "Farkas 2013", t.split(":")[1].split(";")[0].strip()
        if p == "SRP098761":
            d = t.split(":")[1].split(";")[0].strip(); reg = "macula" if "Macular" in d else "periphery"
            return "Li 2014", f"Li 2014 {reg}", f"Li {d.split()[0]} {reg[0].upper()}"
        reg = "macula" if t.startswith("Macular") else "periphery"
        return "Schumacker 2020", f"Schumacker {reg}", f"Schumacker {reg[0].upper()}{t.split('retina')[1]}"
    RI = pd.DataFrame([dict(sample=e, group=rinfo(e)[1], label=rinfo(e)[2]) for e in ret_cols]).sort_values(["group", "label"])
    OI = pd.DataFrame([dict(sample=l, week=week[l]) for l in org_cols]).sort_values(["week", "sample"])
    og = lambda w: "Organoid w20–21" if w <= 21 else "Organoid w26–29" if w <= 29 else "Organoid w31–32" if w <= 32 else "Organoid w38"
    FI = FL.sort_values(["age_days"]).reset_index()
    order = list(RI["sample"]) + lr_cols + list(FI.external_id) + list(OI["sample"])
    labels = (dict(zip(RI["sample"], RI.label)) | {s: f"Iso-Seq donor {s[-1]}" for s in lr_cols}
              | {r.external_id: f"Fetal D{r.age_days} {r.external_id}" for r in FI.itertuples()} | {s: f"w{week[s]} {s}" for s in OI["sample"]})
    groups = list(RI.group) + ["Iso-Seq retina"] * len(lr_cols) + [cfg["FETAL_GROUP"]] * len(FI) + [og(w) for w in OI.week]
    for nm, r in R.items():
        r.loc[order, order].rename(index=labels, columns=labels).round(4).to_csv(out / f"spearman_psi_{nm}_with_fetal.tsv", sep="\t")
    md = lambda nm, s, ref: float(np.nanmedian(R[nm].loc[s, ref]))
    FW = pd.DataFrame([dict(sample=r.external_id, day=int(r.age_days), ann_all=md("annotated_allcells", r.external_id, ret_cols),
                            nov_all=md("novel_allcells", r.external_id, ret_cols),
                            cover_ann=float(ok[keep & ~nov][:, cols.index(r.external_id)].mean()),
                            cover_nov=float(ok[keep & nov][:, cols.index(r.external_id)].mean())) for r in FI.itertuples()])
    FW.round(4).to_csv(out / "fetal_vs_retina_median_spearman.tsv", sep="\t", index=False)
    base_json = cfg.get("BASE_JSON")
    old = json.loads(base_json.read_text()) if base_json else {}
    mat = lambda r: [[None if not np.isfinite(v) else round(float(v), 3) for v in row] for row in r.loc[order, order].to_numpy()]
    new = dict(old)
    new.update(labels=[labels[s] for s in order], groups=groups, mats={k: mat(v) for k, v in R.items()},
               fetal={k: FW[k].round(3).tolist() if k != "sample" else FW[k].tolist() for k in FW.columns})
    stats = dict(nfeat_annotated=int((keep & ~nov).sum()), nfeat_novel=int((keep & nov).sum()),
                 fetal=FW.round(3).to_dict("records"))
    if base_json:
        keep_idx = [i for i, g in enumerate(groups) if g != cfg["FETAL_GROUP"]]
        baseline = np.asarray(old["mats"]["annotated_allcells"], dtype=float)
        updated = np.asarray(new["mats"]["annotated_allcells"], dtype=float)[np.ix_(keep_idx, keep_idx)]
        stats["max_abs_diff_existing"] = float(np.nanmax(np.abs(baseline - updated)))
    output = cfg["OUT_JSON"]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(new, separators=(",", ":")))
    return stats


if __name__ == "__main__":
    print(main())
