
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import f, t

work = Path(__file__).parent
base = Path(f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled")
package = Path(str(base) + "_package")
fc = Path(f"{_FLIGHTSEQ_DATA}/flightcollapse_dev")
folders = dict(std13="organoid_pooled_std13_063", std11="organoid_pooled_tc11_063", std19="organoid_pooled_all19_063")
hybrid = "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
early, mid, late = "early", "intermediate", "week38"
stage_names = [early, mid, late]
contrasts = {
    "intermediate_minus_early": np.array([-1,1,0]),
    "week38_minus_intermediate": np.array([0,-1,1]),
    "week38_minus_early": np.array([-1,0,1]),
}
spec = importlib.util.spec_from_file_location("timecourse", package/"code/lr_isoform_timecourse.py")
tc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tc)
annot_cols = ["transcript_id","transcript_name","associated_gene","transcript_type","exons","length","mane_select","source","structural_category","representative","gencode_enst"]
root = work/"stage_models"
root.mkdir(exist_ok=True)

def read_counts(s, path, cells, types):
    d = path/"samples"/s
    iso = pd.Index((d/f"{s}_joint_isoforms.txt").read_text().splitlines())
    barcodes = pd.Index((d/f"{s}_joint_cells.txt").read_text().splitlines())
    csel = cells[cells["sample"].eq(s)]
    idx = barcodes.get_indexer(csel.barcode)
    assert min(idx)>=0 and csel.barcode.is_unique and iso.is_unique
    classes = np.full(len(barcodes), -1, dtype=np.int16)
    classes[idx] = types.get_indexer(csel.cell_type)
    rec = pd.read_csv(d/f"{s}_joint_umi_corrected_isoform_matrix.mtx", skiprows=3, sep=" ", header=None,
                      dtype=np.int32).to_numpy()
    ct = classes[rec[:,1]-1]
    keep = ct>=0
    flat = (rec[keep,0] - 1).astype(np.int64) + len(iso) * ct[keep].astype(np.int64)
    z = np.bincount(flat, weights=rec[keep,2], minlength=len(types)*len(iso))
    n = pd.Series(np.bincount(classes[classes>=0], minlength=len(types)),index=types,name=s)
    b = pd.DataFrame(z.reshape(len(types),len(iso)).astype(np.int32), index=types, columns=iso)
    r = pd.read_csv(d/f"{s}_joint_isoform_reason_counts.tsv",sep="\t",
                    usecols=["transcript_id","fsm_exact","monoexon","total"]).set_index("transcript_id")
    print(f"  {s}: {len(iso)} chains, {n.sum()} cells",flush=True)
    return s,(b,n,r)

def fit(values, stage, mean_depth):
    X = np.equal.outer(stage,np.arange(3)).astype(float)
    n = X.sum(0)
    means = (X.T @ values) / n[:,None]
    rv = np.square(values-X@means).sum(0)
    df = len(stage)-3
    s2, prior_df, _ = tc.squeeze_var(np.maximum(rv/df,1e-12),df,covariate=np.log1p(mean_depth))
    denom_df = min(df+prior_df, df*values.shape[1])
    ss = (np.square(means-values.mean(0)) * n[:,None]).sum(0)
    p = f.sf(ss/(2*s2),2,denom_df)
    return means, s2, denom_df, p

def fit_stage(iso, meta, stage, info):
    iso = iso.reindex(columns=iso.columns.intersection(meta.index))
    assoc = meta.loc[iso.columns,"associated_gene"].astype(str)
    gene_counts = iso.T.groupby(assoc.values).sum().T
    Y0 = iso.to_numpy()
    M0 = gene_counts.loc[:,assoc.values].to_numpy()
    q0 = Y0 / np.maximum(M0,1)
    ok = ((Y0>=10).sum(0)>=np.ceil(len(stage)/2)) & (q0.mean(0)>=.05) & ((M0>=20).all(0))
    ok &= pd.Series(ok).groupby(assoc.values).transform("sum").to_numpy()>=2
    Y,M,U = [z[:,ok].astype(float) for z in (Y0,M0,q0)]
    annot = meta.loc[iso.columns[ok]].copy()
    if len(annot)==0:
        return pd.DataFrame()
    y = tc.empirical_logit(Y,M)
    means,s2,df,p = fit(y,stage,M.mean(0))
    n = np.bincount(stage,minlength=3)
    mu = expit(means)
    out = annot.rename_axis("transcript_id").reset_index().rename(columns={"associated_gene":"gene"})
    joined = [f"fit_{s}" for s in stage_names]
    out[joined] = mu.T
    out[[f"mean_observed_{s}" for s in stage_names]] = np.stack([U[stage==j].mean(0) for j in range(3)],axis=1)
    out["p_stage"] = p
    out["q_stage"] = tc.bh(p)
    out["max_stage_change"] = np.ptp(mu,axis=0)
    out["min_gene_umis_per_library"] = M.min(0).astype(int)
    out["mean_isoform_umis_per_library"] = Y.mean(0)
    delta, qcols = [], []
    for key,c in contrasts.items():
        eff = c @ mu
        pv = t.sf(np.abs(c@means)/np.sqrt(s2*np.sum(c**2/n)),df)*2
        out[f"delta_{key}"] = eff
        out[f"p_{key}"] = pv
        out[f"q_{key}"] = tc.bh(pv)
        delta.append(eff)
        qcols.append(f"q_{key}")
    ds = np.stack(delta)
    main = np.argmax(np.abs(ds),axis=0)
    col = np.arange(len(annot))
    out["largest_contrast"] = np.array(list(contrasts))[main]
    out["largest_contrast_delta"] = ds[main,col]
    out["largest_contrast_q"] = out[qcols].to_numpy()[col,main]
    out["stage_shape"] = np.select(
        [(mu[1]>np.maximum(mu[0],mu[2])),(mu[1]<np.minimum(mu[0],mu[2])),(mu[2]>mu[0])],
        ["intermediate_peak","intermediate_trough","rises"],default="falls")
    out["intermediate_outside_endpoints"] = np.maximum(mu[1]-np.maximum(mu[0],mu[2]), np.minimum(mu[0],mu[2])-mu[1])
    for j,key in enumerate(stage_names):
        out[f"n_libraries_{key}"] = n[j]
        out[f"isoform_umis_{key}"] = Y[stage==j].sum(0).astype(int)
        out[f"libraries_detected_{key}"] = (Y[stage==j]>0).sum(0)
        out[f"biggest_library_fraction_{key}"] = Y[stage==j].max(0)/np.maximum(Y[stage==j].sum(0),1)
    for s_i,s in enumerate(info.index):
        out[f"usage_{s}"] = U[s_i]
        out[f"count_{s}"] = Y[s_i].astype(int)
        out[f"gene_umis_{s}"] = M[s_i].astype(int)
    for axis, vals in [("library", info.index.to_numpy()), ("batch",info.batch.to_numpy())]:
        unique = np.unique(vals)
        alt_d=[]
        for k in unique:
            inc = vals!=k
            if np.min(np.bincount(stage[inc],minlength=3))<2:
                continue
            p_ = expit(np.stack([y[(stage==j)&inc].mean(0) for j in range(3)]))
            d_ = np.stack([c@p_ for c in contrasts.values()])[main,col]
            alt_d.append(d_)
        a = np.stack(alt_d)
        same = np.sign(a)==np.sign(ds[main,col])
        out[f"drop_{axis}_direction_stable"] = same.all(0)
        out[f"drop_{axis}_min_signed_abs_effect"] = (a*np.sign(ds[main,col])).min(0)
        out[f"n_drop_{axis}_fits"] = len(a)
    # Stage trends of parent-gene abundance, evaluated on log2(CPM + 1).
    C = gene_counts.loc[:,(gene_counts>=10).sum(0)>=np.ceil(len(stage)/2)]
    lib = np.maximum(1,iso.sum(1).to_numpy())
    log_cpm = np.log2(1e6*C.to_numpy()/lib[:,None]+1.)
    gmeans, _, _, p_gene = fit(log_cpm, stage, C.to_numpy().mean(0))
    out["gene_total_q_stage"] = out.gene.map(pd.Series(tc.bh(p_gene), index=C.columns))
    out["gene_total_max_log2CPM_change"] = out.gene.map(pd.Series(np.ptp(gmeans,axis=0),index=C.columns))
    out["passes_stage_screen"] = (out.q_stage<=.10) & (out.max_stage_change>=.10)
    return out

def run(group):
    print(group,flush=True)
    target=root/group
    target.mkdir(exist_ok=True)
    tables=package/"tables"/group
    meta=pd.read_csv(base/"annotation"/f"{group}_isoform_annotation.tsv.gz", sep="\t",usecols=annot_cols).set_index("transcript_id")
    qc=pd.read_csv(tables/"qc_per_sample.csv").set_index("sample")
    qc=qc[qc.test.eq(True)].copy()
    qc["stage3"]=np.select([qc.week.isin([20,21]),qc.week.between(26,32),qc.week.eq(38)],stage_names, default="exclude")
    assert not qc.stage3.eq("exclude").any()
    obs=pd.read_csv(tables/"cells.csv.gz",usecols=["sample","barcode","cell_type","label_source","predicted_doublet"])
    units=tc.unit_definitions(obs)
    types=pd.Index(units["All_cells"])
    path=fc/folders[group]/(hybrid+("_refined3p_v2" if group=="std13" else ""))
    with ThreadPoolExecutor(4) as ex:
        raw=dict(ex.map(lambda s: read_counts(s,path,obs,types),qc.index))
    ncell=pd.DataFrame({s: b[1] for s,b in raw.items()}).T
    old=pd.read_csv(tables/"pseudobulk_cells_per_unit.csv",index_col=0)
    reports=[]
    for unit, members in units.items():
        cnt=ncell[members].sum(1)
        assert np.array_equal(cnt.loc[qc.index], old.loc[unit,qc.index]), (group,unit)
        sam=qc.loc[cnt>=30].copy()
        stage=sam.stage3.map(dict(zip(stage_names,range(3)))).to_numpy(int)
        counts=np.bincount(stage,minlength=3)
        row=dict(cohort=group,unit=unit,n_early=counts[0],n_intermediate=counts[1],n_week38=counts[2],
                 n_libraries=len(sam),samples=" ".join(sam.index),n_batches=sam.batch.nunique())
        if len(sam)<max(5,int(np.ceil(.6*len(qc)))) or min(counts)<2:
            reports.append(dict(row,tested=False))
            continue
        iso=pd.concat([raw[s][0].loc[members].sum(axis=0).rename(s) for s in sam.index],axis=1).T.fillna(0)
        out=fit_stage(iso,meta,stage,sam)
        assert not out.empty and out.q_stage.between(0,1).all()
        hits=out[out.passes_stage_screen]
        # Exact splice-chain assignment evidence is a whole-library QC check.
        ea=pd.DataFrame({s: raw[s][2]["fsm_exact"].reindex(out.transcript_id).fillna(0).to_numpy() for s in sam.index})
        et=pd.DataFrame({s: raw[s][2]["total"].reindex(out.transcript_id).fillna(0).to_numpy() for s in sam.index})
        out["whole_library_exact_chain_fraction"]=ea.sum(axis=1)/et.sum(axis=1).where(lambda x:x>0)
        for i,k in enumerate(stage_names):
            out[f"whole_library_exact_molecules_{k}"]=ea.loc[:,stage==i].sum(axis=1)
            out[f"whole_library_exact_libraries_{k}"]=(ea.loc[:,stage==i]>0).sum(axis=1)
        rows_ = dict(row,tested=True,n_transcripts_tested=len(out),n_hits=len(hits),n_genes_hit=hits.gene.nunique(),
                     n_q05_effect15=int(((out.q_stage<=.05)&(out.max_stage_change>=.15)).sum()),
                     n_nic_nnc_hits=int(hits.structural_category.isin(["novel_in_catalog","novel_not_in_catalog"]).sum()))
        reports.append(rows_)
        out.sort_values(["q_stage","max_stage_change"],ascending=[True,False]).to_csv(target/f"{unit}.csv.gz",index=False)
        print(f"  {unit}: {len(out)} tests, {len(hits)} and {rows_['n_nic_nnc_hits']} novel, libraries {counts}",flush=True)
    qc.to_csv(target/"libraries.csv")
    pd.DataFrame(reports).to_csv(target/"summary.csv",index=False)

if __name__=="__main__":
    for g in sys.argv[1:]:
        run(g)
