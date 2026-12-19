"""Source cells for the retained all19 atlas panels, in historical run order.

Use the frozen panel tables and release renderers for figure replay. The numbered
cells preserve the screening and extraction steps that used the production data.
The archived E_bsg_ensembl_exons.json and V3_chain_labels.json supply the frozen
transcript lookup results. Extended Data Fig. 6g has its own biotype workflow.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import os
import json
import shutil

# %% ===== cell 2: Rebuild the retained all19 cells × chains count matrix from per-sample matrices =====
import numpy as np, pandas as pd, os, time, gc
from scipy import sparse
U=f"{_FLIGHTSEQ_DATA}"
M=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
W=os.environ["CS_WORKDIR"]; os.makedirs(f"{W}/.cache",exist_ok=True)
obs=pd.read_csv(f"{_FLIGHTSEQ_DATA}/all19_atlas/release/final_cell_annotations.tsv.gz",sep="\t",index_col=0, low_memory=False)
joint=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoforms.txt",header=None)[0].to_numpy()
jidx=pd.Index(joint); nJ=len(joint)
cpos=pd.Series(np.arange(len(obs)),index=obs.index)
samples=obs["sample"].unique().tolist()
raw_chain_cells=np.zeros(nJ,np.int64)
rows,cols,vals=[],[],[]
qc_check=[]
per_sample_lib_cells={}
t0=time.time()
for s in sorted(os.listdir(f"{M}/samples")):
    d=f"{M}/samples/{s}"
    cells=pd.read_csv(f"{d}/{s}_joint_cells.txt",header=None)[0].to_numpy()
    isos=pd.read_csv(f"{d}/{s}_joint_isoforms.txt",header=None)[0]
    imap=jidx.get_indexer(isos); assert (imap>=0).all()
    df=pd.read_csv(f"{d}/{s}_joint_umi_corrected_isoform_matrix.mtx",sep=" ",comment="%",header=None,skiprows=1,
                   names=["i","c","v"],dtype={"i":np.int32,"c":np.int32,"v":np.int32})
    # first non-comment line is the header (dims) -> drop it
    df=df.iloc[1:] if df.iloc[0,2]>1000 else df
    i=imap[df.i.to_numpy()-1]; c=df.c.to_numpy()-1; v=df.v.to_numpy()
    nC=len(cells)
    tot=np.bincount(c,weights=v,minlength=nC); nd=np.bincount(c,minlength=nC)
    keep=(tot>500)&(tot<50000)&(nd>200)&(nd<10000)
    raw_chain_cells+=np.bincount(i,minlength=nJ)
    ids=np.array([f"{s}:{b}" for b in cells])
    r=cpos.reindex(ids).to_numpy()
    qc_ids=set(ids[keep]); rel=set(obs.index[obs["sample"]==s])
    qc_check.append((s,keep.sum(),len(rel),len(qc_ids^rel)))
    m=~np.isnan(r[c])
    rows.append(r[c][m].astype(np.int32)); cols.append(i[m].astype(np.int32)); vals.append(v[m].astype(np.float32))
    del df,i,c,v; gc.collect()
    print(s, nC, keep.sum(), f"{time.time()-t0:.0f}s", flush=True)
print(pd.DataFrame(qc_check,columns=["sample","qc_cells","release_cells","symdiff"]).to_string())
R=np.concatenate(rows);C=np.concatenate(cols);V=np.concatenate(vals); del rows,cols,vals; gc.collect()
X=sparse.csr_matrix((V,(R,C)),shape=(len(obs),nJ),dtype=np.float32); del R,C,V; gc.collect()
prelim=raw_chain_cells>=20
keepc=np.zeros(nJ,bool)
for s in samples:
    sr=(obs["sample"]==s).to_numpy()
    keepc|= np.asarray((X[sr]>0).sum(0)).ravel()>=20
ret=prelim&keepc
print("retained chains", ret.sum(), "nnz", X.nnz)
# also save per-sample pseudobulk of ALL joint isoforms for QC cells
Xr=X[:,ret].tocsr()
var_ids=joint[ret]
sparse.save_npz(f"{W}/.cache/X_retained.npz",Xr)
pd.Series(var_ids).to_csv(f"{W}/.cache/var_retained.tsv",index=False,header=False)
print("total check", np.allclose(np.asarray(Xr.sum(1)).ravel(), obs.total_counts_retained.to_numpy()))



# %% ===== cell 3: Load isoform metadata and summarise categories, sources and biotypes of retained chains =====
meta=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoform_metadata.txt",sep="\t",low_memory=False).set_index("transcript_id")
print(meta.shape, meta.index.equals(pd.Index(joint)))
for c in ["source","structural_category","novelty_class","subcategory","transcript_type"]:
    print(c, meta[c].value_counts(dropna=False).head(15).to_dict())
print(pd.crosstab(meta.source, meta.structural_category))
vm=meta.loc[var_ids]
print(pd.crosstab(vm.source, vm.structural_category))
print(vm.subcategory.value_counts().head(20))


# %% ===== cell 4: Cross-tabulate source by structural category for all and retained chains =====
pd.set_option("display.width",250); pd.set_option("display.max_columns",30)
print(pd.crosstab(meta.source, meta.structural_category).to_string())
print(pd.crosstab(vm.source, vm.structural_category).to_string())
print(pd.crosstab(meta.source, meta.transcript_type.fillna("NA")).T.to_string())


# %% ===== cell 5: Panel C data: per-sample read/UMI share by assignment class =====
def assign_class(meta):
    src=meta.source; sc=meta.structural_category
    cls=pd.Series("FC other (fusion / intergenic / genic / FC-only ISM)",index=meta.index)
    cls[src.isin(["gencode","shared"])]="GENCODE chain"
    cls[(src=="flightcollapse")&(sc=="novel_in_catalog")]="FC NIC"
    cls[(src=="flightcollapse")&(sc=="novel_not_in_catalog")]="FC NNC"
    return cls
cls=assign_class(meta)
rc_cols=["fsm_exact","ism_suffix","monoexon","fb_3p_trunc","fb_internal","fb_mono_in_exon","fb_nic","fb_nnc","fb_exonic","fb_bestmatch"]
def classify_reads(rc):
    rc=rc.set_index("transcript_id"); c=cls.reindex(rc.index)
    out={}
    g=c=="GENCODE chain"
    out["GENCODE chain · exact splice match"]=rc.loc[g,"fsm_exact"].sum()
    out["GENCODE chain · partial (ISM / 3′-truncated)"]=rc.loc[g,["ism_suffix","fb_3p_trunc","fb_internal"]].sum().sum()
    out["Mono-exon"]=rc["monoexon"].sum()+rc["fb_mono_in_exon"].sum()
    for k in ["FC NIC","FC NNC","FC other (fusion / intergenic / genic / FC-only ISM)"]:
        m=c==k; out[k]=rc.loc[m,["fsm_exact","ism_suffix","fb_3p_trunc","fb_internal","fb_nic","fb_nnc","fb_exonic","fb_bestmatch"]].sum().sum()
    s=pd.Series(out); 
    assert abs(s.sum()-rc["total"].sum())<=0.001*rc["total"].sum(), (s.sum(), rc.total.sum())
    return s
rows={}
pooled=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoform_reason_counts.tsv",sep="\t")
rows["Pooled"]=classify_reads(pooled)
for s in sorted(os.listdir(f"{M}/samples")):
    rc=pd.read_csv(f"{M}/samples/{s}/{s}_joint_isoform_reason_counts.tsv",sep="\t")
    rows[s]=classify_reads(rc)
assign=pd.DataFrame(rows).T
assign_frac=assign.div(assign.sum(1),axis=0)
print(assign.loc["Pooled"].astype(int).to_dict())
print((assign_frac*100).round(2).to_string())
# monoexon by source
print(pd.crosstab(cls.reindex(pooled.transcript_id).values, pooled.monoexon>0))


# %% ===== cell 6: Gene and isoform group statistics per cell type and per isoform cluster, with per-sample pseudobulks =====
X=Xr; vmeta=meta.loc[var_ids].copy()
gene_of=vmeta.associated_gene.astype(str).to_numpy()
glev,gidx=np.unique(gene_of,return_inverse=True)
P=sparse.csr_matrix((np.ones(len(var_ids),np.float32),(np.arange(len(var_ids)),gidx)),shape=(len(var_ids),len(glev)))
G=(X@P).tocsr()
lib=obs.total_counts_retained.to_numpy(np.float32)
def lognorm(A):
    B=A.multiply((1e4/lib)[:,None]).tocsr(); np.log1p(B.data,out=B.data); return B
LX=lognorm(X); LG=lognorm(G)
print(X.shape,G.shape)
def group_stats(L,raw,labels,order):
    idx=pd.Index(order).get_indexer(labels); sel=idx>=0
    Mm=sparse.csr_matrix((np.ones(sel.sum(),np.float32),(idx[sel],np.flatnonzero(sel))),shape=(len(order),L.shape[0]))
    n=np.asarray(Mm.sum(1)).ravel()
    s=(Mm@L).toarray(); B=raw.copy(); B.data[:]=1; d=(Mm@B).toarray()
    mean=s/n[:,None]; pct=d/n[:,None]
    tot_s=s.sum(0); tot_d=d.sum(0); N=n.sum()
    mean_out=(tot_s-s)/(N-n)[:,None]; pct_out=(tot_d-d)/(N-n)[:,None]
    return dict(mean=mean,pct=pct,mean_out=mean_out,pct_out=pct_out,n=n)
CT_ORDER=["Progenitors","Precursors","Rod_photoreceptors","Cone_photoreceptors","Bipolar_cells","Amacrine_cells","Horizontal_cells","Muller_glia","Glia","RPE_cells","Cycling_cells"]
ct=obs.cell_type.astype(str).to_numpy()
st_iso=group_stats(LX,X,ct,CT_ORDER); st_gene=group_stats(LG,G,ct,CT_ORDER)
print(dict(zip(CT_ORDER,st_iso["n"].astype(int))))
# per-sample consistency: within each sample with >=10 cells in target, target mean > mean of other marker cells of that sample
samples_l=sorted(obs["sample"].unique())
def sample_consistency(L,labels,order,min_cells=10):
    lab_idx=pd.Index(order).get_indexer(labels)
    wins=np.zeros((len(order),L.shape[1])); cnt=np.zeros(len(order))
    for s in samples_l:
        r=(obs["sample"].to_numpy()==s)&(lab_idx>=0)
        li=lab_idx[r]; Ls=L[r]
        Mm=sparse.csr_matrix((np.ones(len(li),np.float32),(li,np.arange(len(li)))),shape=(len(order),len(li)))
        n=np.asarray(Mm.sum(1)).ravel(); sm=(Mm@Ls).toarray()
        tot=sm.sum(0)
        for k in range(len(order)):
            if n[k]>=min_cells and (n.sum()-n[k])>=min_cells:
                wins[k]+= (sm[k]/n[k] > (tot-sm[k])/(n.sum()-n[k])); cnt[k]+=1
    return wins/np.maximum(cnt,1)[:,None], cnt
cons_iso,cnt_ct=sample_consistency(LX,ct,CT_ORDER); cons_gene,_=sample_consistency(LG,ct,CT_ORDER)
print("samples per type",dict(zip(CT_ORDER,cnt_ct.astype(int))))


# %% ===== cell 7: Screen isoform-specific markers (isoform specific, parent gene not) for cell types =====
LN2=np.log(2)
def screen(st_i,st_g,cons_i,order,labels):
    # pseudobulk usage per group
    idx=pd.Index(order).get_indexer(labels); sel=idx>=0
    Mm=sparse.csr_matrix((np.ones(sel.sum(),np.float32),(idx[sel],np.flatnonzero(sel))),shape=(len(order),X.shape[0]))
    iso_sum=(Mm@X).toarray(); gene_sum=(Mm@G).toarray()[:,gidx]
    usage=np.divide(iso_sum,gene_sum,out=np.full_like(iso_sum,np.nan),where=gene_sum>=50)
    rows=[]
    lfc_i=(st_i["mean"]-st_i["mean_out"])/LN2
    lfc_g=((st_g["mean"]-st_g["mean_out"])/LN2)[:,gidx]
    gpct=st_g["pct"][:,gidx]
    for k,lab in enumerate(order):
        others=[j for j in range(len(order)) if j!=k]
        u_other=np.nanmedian(usage[others],axis=0)
        m=((lfc_i[k]>=1)&(st_i["pct"][k]>=0.25)&(st_i["pct"][k]-st_i["pct_out"][k]>=0.15)&(cons_i[k]>=0.8)
           &(np.abs(lfc_g[k])<0.5)&(np.nanmin(gpct[:,:],axis=0)>=0.15))
        for j in np.flatnonzero(m):
            rows.append(dict(group=lab,chain=var_ids[j],gene=gene_of[j],iso_lfc=lfc_i[k,j],gene_lfc=lfc_g[k,j],
                             pct_in=st_i["pct"][k,j],pct_out=st_i["pct_out"][k,j],cons=cons_i[k,j],
                             usage_in=usage[k,j],usage_other=u_other[j],min_gene_pct=gpct[:,j].min()))
    df=pd.DataFrame(rows)
    df["d_usage"]=df.usage_in-df.usage_other
    df["score"]=df.d_usage*(df.pct_in-df.pct_out)
    return df.sort_values(["group","score"],ascending=[True,False]),usage
cand_ct,usage_ct=screen(st_iso,st_gene,cons_iso,CT_ORDER,ct)
cand_ct=cand_ct[~cand_ct.gene.str.startswith("novel")]
cand_ct=cand_ct.join(vmeta[["transcript_name","source","structural_category","subcategory","associated_transcript"]],on="chain")
print(cand_ct.groupby("group").size())
cols=["gene","transcript_name","source","structural_category","iso_lfc","gene_lfc","pct_in","pct_out","usage_in","usage_other","d_usage","score"]
for g,d in cand_ct.groupby("group"):
    print("==",g); print(d.drop_duplicates("gene").head(8)[cols].round(2).to_string())


# %% ===== cell 8: Relaxed isoform-usage-switch marker screen per cell type =====
def screen2(st_i,st_g,cons_i,order,labels,min_umi=50):
    idx=pd.Index(order).get_indexer(labels); sel=idx>=0
    Mm=sparse.csr_matrix((np.ones(sel.sum(),np.float32),(idx[sel],np.flatnonzero(sel))),shape=(len(order),X.shape[0]))
    iso_sum=(Mm@X).toarray(); gene_sum=(Mm@G).toarray()[:,gidx]
    usage=np.divide(iso_sum,gene_sum,out=np.full_like(iso_sum,np.nan),where=gene_sum>=min_umi)
    lfc_i=(st_i["mean"]-st_i["mean_out"])/LN2
    lfc_g=((st_g["mean"]-st_g["mean_out"])/LN2)[:,gidx]
    gpct=st_g["pct"][:,gidx]
    rows=[]
    for k,lab in enumerate(order):
        others=[j for j in range(len(order)) if j!=k]
        with np.errstate(all="ignore"):
            u_other=np.nanmedian(usage[others],axis=0); u_max_other=np.nanmax(usage[others],axis=0)
        broad=(gpct[others]>=0.10).mean(0)>=0.5
        m=((lfc_i[k]>=1)&(st_i["pct"][k]>=0.25)&(cons_i[k]>=0.8)&(np.abs(lfc_g[k])<1)&(gpct[k]>=0.3)&broad
           &((usage[k]-u_other)>=0.3))
        for j in np.flatnonzero(m):
            rows.append(dict(group=lab,chain=var_ids[j],gene=gene_of[j],iso_lfc=lfc_i[k,j],gene_lfc=lfc_g[k,j],
                             pct_in=st_i["pct"][k,j],pct_out=st_i["pct_out"][k,j],cons=cons_i[k,j],
                             usage_in=usage[k,j],usage_med_other=u_other[j],usage_max_other=u_max_other[j]))
    df=pd.DataFrame(rows)
    df["d_usage"]=df.usage_in-df.usage_med_other
    df["score"]=df.d_usage*df.pct_in*(1-df.gene_lfc.abs()/2)
    df=df[~df.gene.str.startswith("novel")]
    df=df.join(vmeta[["transcript_name","source","structural_category","subcategory","associated_transcript"]],on="chain")
    return df.sort_values(["group","score"],ascending=[True,False]),usage
cand_ct,usage_ct=screen2(st_iso,st_gene,cons_iso,CT_ORDER,ct)
print(cand_ct.groupby("group").size())
cols=["gene","chain","source","structural_category","subcategory","iso_lfc","gene_lfc","pct_in","usage_in","usage_med_other","usage_max_other","score"]
for g,d in cand_ct.groupby("group"):
    print("==",g); print(d.drop_duplicates("gene").head(10)[cols].round(2).to_string(index=False))


# %% ===== cell 9: Tau specificity of isoforms vs their genes across cell types; pick isoform-only markers =====
def lin_means(A,labels,order):
    idx=pd.Index(order).get_indexer(labels); sel=idx>=0
    Mm=sparse.csr_matrix((np.ones(sel.sum(),np.float32),(idx[sel],np.flatnonzero(sel))),shape=(len(order),A.shape[0]))
    n=np.asarray(Mm.sum(1)).ravel()
    N=A.multiply((1e4/lib)[:,None]).tocsr()
    return (Mm@N).toarray()/n[:,None]
def tau(m):
    mx=m.max(0); r=np.divide(m,mx,out=np.zeros_like(m),where=mx>0)
    return (1-r).sum(0)/(m.shape[0]-1)
def tau_screen(order,labels,st_i,st_g,cons_i,usage):
    mi=lin_means(X,labels,order); mg=lin_means(G,labels,order)
    ti=tau(mi); tg=tau(mg)[gidx]
    top=mi.argmax(0)
    df=pd.DataFrame(dict(chain=var_ids,gene=gene_of,group=np.array(order)[top],tau_iso=ti,tau_gene=tg,
        mean_top=mi.max(0),pct_top=st_i["pct"][top,np.arange(len(var_ids))],
        cons=cons_i[top,np.arange(len(var_ids))],
        gene_pct_top=st_g["pct"][top,gidx],
        usage_top=usage[top,np.arange(len(var_ids))]))
    with np.errstate(all="ignore"):
        df["usage_med_other"]=[np.nanmedian(np.delete(usage[:,j],top[j])) for j in range(len(var_ids))]
    df["d_tau"]=df.tau_iso-df.tau_gene; df["d_usage"]=df.usage_top-df.usage_med_other
    df=df[~df.gene.str.startswith("novel")]
    return df, mi, mg
usage_ct_full=usage_ct
tdf,mi_ct,mg_ct=tau_screen(CT_ORDER,ct,st_iso,st_gene,cons_iso,usage_ct)
sel=tdf[(tdf.pct_top>=0.25)&(tdf.cons>=0.8)&(tdf.gene_pct_top>=0.3)&(tdf.d_tau>=0.25)&(tdf.d_usage>=0.25)&(tdf.tau_gene<0.6)]
sel=sel.join(vmeta[["source","structural_category","subcategory"]],on="chain")
sel["score"]=sel.d_tau*sel.pct_top
print(sel.groupby("group").size())
for g,d in sel.sort_values("score",ascending=False).groupby("group"):
    print("==",g); print(d.drop_duplicates("gene").head(8)[["gene","chain","source","structural_category","subcategory","tau_iso","tau_gene","pct_top","usage_top","usage_med_other","score"]].round(2).to_string(index=False))


# %% ===== cell 10: Repeat the isoform-only marker screen on isoform-derived Leiden clusters and compare =====
ic=obs.isoform_cluster.astype(str).to_numpy()
IC_ORDER=[c for c in obs.isoform_cluster.value_counts().index if (ic==c).sum()>=100]
st_iso_ic=group_stats(LX,X,ic,IC_ORDER); st_gene_ic=group_stats(LG,G,ic,IC_ORDER)
cons_iso_ic,_=sample_consistency(LX,ic,IC_ORDER)
_,usage_ic=screen2(st_iso_ic,st_gene_ic,cons_iso_ic,IC_ORDER,ic)
tdf_ic,mi_ic,mg_ic=tau_screen(IC_ORDER,ic,st_iso_ic,st_gene_ic,cons_iso_ic,usage_ic)
def passing(t): 
    s=t[(t.pct_top>=0.25)&(t.cons>=0.8)&(t.gene_pct_top>=0.3)&(t.d_tau>=0.25)&(t.d_usage>=0.25)&(t.tau_gene<0.6)]
    return s
s_ic=passing(tdf_ic)
print("cell types: n groups",len(CT_ORDER),"passing isoforms",len(sel),"genes",sel.gene.nunique(),"median d_tau",sel.d_tau.median().round(3),"median d_usage",sel.d_usage.median().round(3))
print("isoform clusters: n groups",len(IC_ORDER),"passing isoforms",len(s_ic),"genes",s_ic.gene.nunique(),"median d_tau",s_ic.d_tau.median().round(3),"median d_usage",s_ic.d_usage.median().round(3))
print(s_ic.groupby("group").size().sort_values(ascending=False).to_string())
# overlap
print("chains shared", len(set(sel.chain)&set(s_ic.chain)))
s_ic=s_ic.assign(score=s_ic.d_tau*s_ic.pct_top).sort_values("score",ascending=False)
print(s_ic.drop_duplicates("gene").head(25)[["group","gene","chain","tau_iso","tau_gene","pct_top","usage_top","usage_med_other"]].round(2).to_string(index=False))


# %% ===== cell 11: SE splicing marker screen across seven main cell types (library-paired ΔPSI) =====
R=f"{_FLIGHTSEQ_DATA}/all19_atlas/results"
events=pd.read_csv(f"{R}/events.tsv.gz",sep="\t").set_index("event_id")
groups=pd.read_csv(f"{R}/pseudobulk_groups.tsv",sep="\t").set_index("group_id").sort_index()
INC=sparse.load_npz(f"{R}/inclusion_umi.npz").tocsc(); EXC=sparse.load_npz(f"{R}/exclusion_umi.npz").tocsc()
print(INC.shape, len(groups), len(events))
# check group cell counts against released labels
chk=obs.groupby(["sample","analysis_cell_type"]).size()
exp=groups.set_index(["sample","analysis_cell_type"]).n_cells
print("groups match labels:", chk.reindex(exp.index).eq(exp).all())
F_TYPES=["Progenitors","Precursors","Rod_photoreceptors","Cone_photoreceptors","Amacrine_cells","Horizontal_cells","Muller_glia"]
def lib_psi_tensor(types, cols, min_umis=20):
    keep=groups.library_is_independent_of_bd180c & groups.analysis_cell_type.isin(types)
    g=groups[keep]; libs=pd.Index(sorted(g["sample"].unique()))
    inc=INC[g.index.to_numpy()][:,cols].toarray(); tot=inc+EXC[g.index.to_numpy()][:,cols].toarray()
    psi=np.divide(inc,tot,out=np.full(inc.shape,np.nan,np.float32),where=tot>=min_umis)
    T=np.full((len(libs),len(types),len(cols)),np.nan,np.float32)
    T[libs.get_indexer(g["sample"]),pd.Index(types).get_indexer(g.analysis_cell_type)]=psi
    batches=g.drop_duplicates("sample").set_index("sample").loc[libs,"batch"]
    return T,libs,batches
se_cols=np.flatnonzero(events.event_type.eq("SE"))
T,libs,batches=lib_psi_tensor(F_TYPES,se_cols)
meas=np.isfinite(T); tsum=np.nansum(T,1); tcnt=meas.sum(1)
rows=[]
for i,lab in enumerate(F_TYPES):
    tgt=T[:,i]; n_o=tcnt-meas[:,i]
    oth=np.divide(tsum-np.nan_to_num(tgt),n_o,out=np.full_like(tgt,np.nan),where=n_o>=3)
    d=tgt-oth; pr=np.isfinite(d); npair=pr.sum(0)
    sup=np.flatnonzero(npair>=4)
    eff=np.nanmedian(d[:,sup],0); same=((d[:,sup]*np.sign(eff))>0).sum(0)/npair[sup]
    nb=np.sum([pr[batches.to_numpy()==b][:,sup].any(0) for b in batches.unique()],0)
    k=(np.abs(eff)>=0.2)&(same>=0.8)&(nb>=3)
    for j,e,s,b,n in zip(sup[k],eff[k],same[k],nb[k],npair[sup][k]):
        rows.append(dict(event_id=events.index[se_cols[j]],col=j,target=lab,dpsi=e,consistency=s,batches=b,paired=n))
semk=pd.DataFrame(rows).join(events[["gene","coordinates","inclusion_umi","exclusion_umi","inclusion_sources","exclusion_sources"]],on="event_id")
semk["min_arm"]=semk[["inclusion_umi","exclusion_umi"]].min(1)
print(semk.groupby(["target",np.sign(semk.dpsi)]).size())
for t,d in semk.groupby("target"):
    d=d.reindex(d.dpsi.abs().sort_values(ascending=False).index)
    print("==",t); print(d.drop_duplicates("gene").head(10)[["gene","dpsi","consistency","batches","paired","min_arm","inclusion_sources","exclusion_sources"]].round(2).to_string(index=False))


# %% ===== cell 12: Median library PSI per cell type for strong SE candidates =====
ALL_T=["Progenitors","Precursors","Rod_photoreceptors","Cone_photoreceptors","Bipolar_cells","Amacrine_cells","Horizontal_cells","Muller_glia","Glia","RPE_cells"]
def med_psi(event_ids,types=ALL_T,min_umis=20,min_lib=4):
    cols=events.index.get_indexer(event_ids)
    Tt,_,_=lib_psi_tensor(types,cols,min_umis)
    n=np.isfinite(Tt).sum(0)
    with np.errstate(all="ignore"):
        m=np.nanmedian(Tt,0)
    m[n<min_lib]=np.nan
    return pd.DataFrame(m.T,index=event_ids,columns=[t[:6] for t in types]),pd.DataFrame(n.T,index=event_ids,columns=[t[:6] for t in types])
semk_sorted=semk.reindex(semk.dpsi.abs().sort_values(ascending=False).index)
genes_check=["BSG","SFT2D1","CHCHD3","DYNC1I2","SSR1","SGCE","FAIM","BAK1","GRAMD1A","ATP1B2","PLD3","SEPTIN6","DCTN1","CADM2","ABLIM1","CLTA"]
ids=[semk_sorted[semk_sorted.gene==g].event_id.iloc[0] for g in genes_check]
m,n=med_psi(ids)
m.index=genes_check; print(m.round(2).to_string())
print(events.loc[ids,["coordinates","inclusion_umi","exclusion_umi"]].assign(g=genes_check).to_string())


# %% ===== cell 13: BSG isoforms: totals, categories, usage by cell type and stage =====
def gene_iso_table(gene, order=ALL_T):
    js=np.flatnonzero(gene_of==gene)
    tot=np.asarray(X[:,js].sum(0)).ravel()
    t=vmeta.iloc[js][["source","structural_category","subcategory","associated_transcript","length","exons","transcript_type"]].copy()
    t["umi"]=tot; t=t.sort_values("umi",ascending=False)
    lab=obs.cell_type.astype(str).to_numpy()
    for c in order:
        r=lab==c; s=np.asarray(X[r][:,js].sum(0)).ravel(); t[c[:6]]=pd.Series(s/s.sum(),index=var_ids[js]).reindex(t.index)
    for stg in ["early","intermediate","adult"]:
        r=obs.group.to_numpy()==stg; s=np.asarray(X[r][:,js].sum(0)).ravel(); t[stg]=pd.Series(s/s.sum(),index=var_ids[js]).reindex(t.index)
    return t
bsg=gene_iso_table("BSG")
cm=pd.read_csv(f"{M}/catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains_chain_metadata.tsv",sep="\t",index_col=0,low_memory=False)
bsg=bsg.join(cm[["representative_transcript_id","member_count","sources","min_tss","max_tss","min_tts","max_tts"]])
print(bsg.round(2).to_string())
mem=pd.read_csv(f"{M}/catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains_chain_members.tsv",sep="\t",low_memory=False)
print(mem[mem.chain_id.isin(bsg.index[:8])][["chain_id","member_transcript_id","member_source","tss","tts","exons"]].to_string())


# %% ===== cell 15: Load the frozen isoform UMAP in atlas cell order =====
import h5py

release_atlas = os.environ.get(
    "ALL19_H5AD",
    f"{_FLIGHTSEQ_DATA}/all19_atlas/release/all19_final_atlas.h5ad",
)
with h5py.File(release_atlas, "r") as atlas:
    h5obs = atlas["obs"]
    cell_ids = h5obs[h5obs.attrs["_index"]].asstr()[:]
    UM = pd.DataFrame(atlas["obsm/X_umap_release"][:], index=cell_ids).loc[obs.index].to_numpy()


# %% ===== cell 19: Relaxed candidates for sparse cell types and novel-chain markers =====
t2=tdf.join(vmeta[["source","structural_category","subcategory"]],on="chain")
t2["score"]=t2.d_tau*t2.pct_top
r=t2[(t2.pct_top>=0.2)&(t2.cons>=0.7)&(t2.gene_pct_top>=0.25)&(t2.d_tau>=0.2)&(t2.d_usage>=0.2)]
for g in ["Progenitors","Precursors","Bipolar_cells","Horizontal_cells","Rod_photoreceptors"]:
    print("==",g); print(r[r.group==g].sort_values("score",ascending=False).drop_duplicates("gene").head(6)[["gene","chain","source","structural_category","tau_iso","tau_gene","pct_top","usage_top","usage_med_other","cons"]].round(2).to_string(index=False))
print("== novel FC chains overall")
print(r[r.source=="flightcollapse"].sort_values("score",ascending=False).head(12)[["group","gene","chain","structural_category","tau_iso","tau_gene","pct_top","usage_top","usage_med_other"]].round(2).to_string(index=False))


# %% ===== cell 20: Median PSI matrix for candidate SE rows in the seven main cell types =====
pick={"Progenitors":["SNX2","TPD52","ASPH"],"Precursors":["MRPL42","TPD52L2","SEPTIN6"],"Rod_photoreceptors":["PLD3","ATP1B2","MYO6","PLEKHB2"],
      "Cone_photoreceptors":["GMPPA","CLUAP1","INTS13","PAICS"],"Amacrine_cells":["DCTN1","CADM2","GPHN","MEIS2","ABLIM1"],
      "Horizontal_cells":["VWA5A","MSI2","GTF2I"],"Muller_glia":["DYNC1I2","SFT2D1","CHCHD3","SSR1","SGCE"]}
rows=[]
for t,gl in pick.items():
    d=semk[semk.target==t]
    for g in gl:
        x=d[d.gene==g]
        x=x.reindex(x.dpsi.abs().sort_values(ascending=False).index).iloc[0]
        rows.append(dict(target=t,gene=g,event_id=x.event_id,dpsi=x.dpsi,paired=x.paired,batches=x.batches,
                         inc_src=x.inclusion_sources,exc_src=x.exclusion_sources))
fsel=pd.DataFrame(rows)
mm,nn=med_psi(fsel.event_id.tolist(),types=F_TYPES)
mm.index=fsel.target.str[:5]+" "+fsel.gene; print(mm.round(2).to_string()); print(nn.min(1).values)
print(fsel[["gene","dpsi","paired","batches","inc_src","exc_src"]].round(2).to_string())


# %% ===== cell 21: Panel E data for BSG: per-cell expression, isoform expression, PSI and per-library usage =====
os.makedirs("panel_data",exist_ok=True)
BSG_ISO={"SC_BSG_d968ec487f883d":"BSG-201","SC_BSG_c35f057a1848d5":"BSG-225","SC_BSG_083fbf79a25779":"BSG-203","SC_BSG_0ba84b8f9c15e4":"BSG-218"}
jsb=np.flatnonzero(gene_of=="BSG"); ids_b=var_ids[jsb]
Xb=X[:,jsb].toarray()
gene_umi=Xb.sum(1)
cellE=pd.DataFrame(index=obs.index)
cellE["umap1"],cellE["umap2"]=UM[:,0],UM[:,1]
cellE["cell_type"]=obs.cell_type.astype(str).values
cellE["gene_logcp10k"]=np.log1p(gene_umi/lib*1e4)
for cid,nm_ in BSG_ISO.items():
    j=list(ids_b).index(cid); cellE[nm_+"_logcp10k"]=np.log1p(Xb[:,j]/lib*1e4)
ev=events.loc["SE|BSG|ENSG00000172270|chr19|+|572701|577773|578121|579499"]
inc_ids=ev.inclusion_chains.split(","); exc_ids=ev.exclusion_chains.split(",")
inc=Xb[:,[list(ids_b).index(c) for c in inc_ids]].sum(1); exc=Xb[:,[list(ids_b).index(c) for c in exc_ids]].sum(1)
cellE["inc_umi"]=inc; cellE["exc_umi"]=exc
cellE["psi"]=np.where(inc+exc>=2, inc/np.maximum(inc+exc,1), np.nan)
cellE["gene_umi"]=gene_umi
cellE.to_csv("panel_data/E_bsg_cells.csv.gz")
print("cells with PSI:", np.isfinite(cellE.psi).sum(), "inc arms",inc_ids,"exc arms",exc_ids)
# usage per cell type (pseudobulk of all cells)
rows=[]
for c in ALL_T:
    r=(obs.cell_type.astype(str)==c).to_numpy(); s=Xb[r].sum(0); tot=s.sum()
    d={"cell_type":c,"gene_umi":tot,"n_cells":r.sum()}
    for cid,nm_ in BSG_ISO.items(): d[nm_]=s[list(ids_b).index(cid)]/tot
    d["other"]=1-sum(d[n] for n in BSG_ISO.values()); rows.append(d)
useE=pd.DataFrame(rows); useE.to_csv("panel_data/E_bsg_usage_celltype.csv",index=False); print(useE.round(3).to_string())
# per library BSG-201 usage (exon-2 isoforms: 201+225) per lineage, >=20 gene UMIs, >=20 cells
rows=[]
wk=obs.week.astype(int).to_numpy()
for s in samples_l:
    for c in ["Precursors","Rod_photoreceptors","Cone_photoreceptors","Muller_glia","Amacrine_cells","Bipolar_cells"]:
        r=((obs["sample"]==s)&(obs.cell_type.astype(str)==c)).to_numpy()
        if r.sum()<20: continue
        tot=Xb[r].sum(); 
        if tot<20: continue
        rows.append(dict(sample=s,week=wk[r][0],stage=obs.group[r].iloc[0],cell_type=c,n_cells=r.sum(),gene_umi=tot,
                         psi=inc[r].sum()/(inc[r].sum()+exc[r].sum()),
                         gene_mean_logcp10k=cellE.gene_logcp10k.values[r].mean()))
devE=pd.DataFrame(rows); devE.to_csv("panel_data/E_bsg_by_library.csv",index=False)
print(devE.groupby(["cell_type","stage"]).psi.median().unstack().round(2))


# %% ===== cell 22: Panel D data: selected isoform-only markers, gene vs isoform group means, transcript names =====
D_TYPES=["Progenitors","Precursors","Rod_photoreceptors","Cone_photoreceptors","Bipolar_cells","Amacrine_cells","Horizontal_cells","Muller_glia","Glia","RPE_cells"]
D_ROWS=[("Precursors","SC_ALDOA_68cb0a5f91b595"),
        ("Rod_photoreceptors","SC_BSG_d968ec487f883d"),("Rod_photoreceptors","SC_ATP1B2_32e97f370661ad"),
        ("Cone_photoreceptors","SC_RTN4_78a4cdeb58f9f0"),("Cone_photoreceptors","SC_CLTA_b4aa538e48ee96"),("Cone_photoreceptors","SC_CD47_1049221edac68a"),
        ("Bipolar_cells","SC_DCTN2_0702b5dd0434aa"),
        ("Amacrine_cells","SC_EWSR1_33c6a208fa2be4"),("Amacrine_cells","SC_NSFL1C_5736aa868e5dcd"),("Amacrine_cells","SC_CLTA_afa9cd82227210"),
        ("Horizontal_cells","SC_CD47_4fcb5937aef0fc"),("Horizontal_cells","SC_USP5_61895b8c06df82"),
        ("Muller_glia","SC_SNX2_20ffbe7cac9fbb"),("Glia","SC_PFN2_d0415e5bcd7eed"),
        ("RPE_cells","SC_ERGIC3_63a735d13ea587"),("RPE_cells","SC_UROS_cb85987382003b")]
mi_d=lin_means(X,ct,D_TYPES); mg_d=lin_means(G,ct,D_TYPES)
st_i_d=group_stats(LX,X,ct,D_TYPES); st_g_d=group_stats(LG,G,ct,D_TYPES)
selection_tau=sel.set_index("chain")[["tau_iso", "tau_gene"]]
vpos=pd.Index(var_ids); gpos=pd.Index(glev)
ens_names={}
for gname in sorted({gene_of[vpos.get_loc(c)] for _,c in D_ROWS}):
    rr=ensembl_lookup(gname,expand=True)["record"]
    for t in rr["Transcript"]: ens_names[t["id"]]=t.get("display_name")
rows=[]
for tgt,cid in D_ROWS:
    j=vpos.get_loc(cid); g=gene_of[j]; gi=gpos.get_loc(g)
    m=vmeta.loc[cid]; at=str(m.associated_transcript).split(".")[0] if pd.notna(m.associated_transcript) else ""
    if m.source=="flightcollapse":
        lab={"novel_in_catalog":"NIC","novel_not_in_catalog":"NNC"}.get(m.structural_category,m.structural_category)+" (novel)"
    else:
        rep=str(cm.loc[cid,"representative_transcript_id"]).replace("flightcollapse:","").split("|")[0].split(".")[0]
        lab=ens_names.get(rep, ens_names.get(at, rep))
    scores=selection_tau.loc[cid]
    d=dict(target=tgt,chain=cid,gene=g,isoform_label=lab,source=m.source,structural_category=m.structural_category,
           tau_iso=scores.tau_iso,tau_gene=scores.tau_gene)
    for k,c in enumerate(D_TYPES):
        d[f"iso_lin:{c}"]=mi_d[k,j]; d[f"gene_lin:{c}"]=mg_d[k,gi]
        d[f"iso_log:{c}"]=st_i_d["mean"][k,j]; d[f"gene_log:{c}"]=st_g_d["mean"][k,gi]
        d[f"iso_pct:{c}"]=st_i_d["pct"][k,j]; d[f"gene_pct:{c}"]=st_g_d["pct"][k,gi]
    rows.append(d)
Dtab=pd.DataFrame(rows); Dtab.to_csv("panel_data/D_isoform_markers.csv",index=False)
print(Dtab[["target","gene","isoform_label","source","tau_iso","tau_gene"]].round(2).to_string())
# comparison summary of cell types vs isoform clusters screen
cmp_tab=pd.DataFrame([dict(grouping="Revised cell types",n_groups=len(CT_ORDER),passing_isoforms=len(sel),genes=sel.gene.nunique(),median_dtau=sel.d_tau.median(),median_dusage=sel.d_usage.median()),
                      dict(grouping="Isoform Leiden clusters",n_groups=len(IC_ORDER),passing_isoforms=len(s_ic),genes=s_ic.gene.nunique(),median_dtau=s_ic.d_tau.median(),median_dusage=s_ic.d_usage.median())])
cmp_tab.to_csv("panel_data/D_celltype_vs_isoformcluster_screen.csv",index=False)
sel.to_csv("panel_data/D_all_passing_isoform_markers_celltype.csv",index=False); s_ic.to_csv("panel_data/D_all_passing_isoform_markers_isoclusters.csv",index=False)
print(cmp_tab.round(3).to_string())


# %% ===== cell 23: Save tables for catalogue, cassette exons and BSG structures =====
import shutil
# C1: catalogue composition (from flightcollapse report table)
shutil.copy(f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/pooled_3endfilt_catalogue_pipeline/summary_figures/all19/fig1_category_composition.tsv","panel_data/C_catalogue_category_composition.tsv")
# C2: assigned reads by class, pooled + per sample
assign.to_csv("panel_data/C_assigned_reads_by_class.csv")
# F: selected SE events with per-type median PSI and coverage
F_ROWS=[("Progenitors","SNX2"),("Progenitors","TPD52"),("Precursors","MRPL42"),("Precursors","SEPTIN6"),
        ("Rod_photoreceptors","PLD3"),("Rod_photoreceptors","ATP1B2"),("Cone_photoreceptors","GMPPA"),("Cone_photoreceptors","INTS13"),
        ("Amacrine_cells","MEIS2"),("Amacrine_cells","DCTN1"),("Amacrine_cells","ABLIM1"),("Horizontal_cells","VWA5A"),("Horizontal_cells","GTF2I"),
        ("Muller_glia","DYNC1I2"),("Muller_glia","SFT2D1"),("Muller_glia","CHCHD3")]
fr=[]
for t,g in F_ROWS:
    x=fsel[(fsel.target==t)&(fsel.gene==g)].iloc[0]; fr.append(x)
Ftab=pd.DataFrame(fr).reset_index(drop=True)
mm,nn=med_psi(Ftab.event_id.tolist(),types=F_TYPES)
for k,c in enumerate(F_TYPES):
    Ftab[f"psi:{c}"]=mm.iloc[:,k].values; Ftab[f"nlib:{c}"]=nn.iloc[:,k].values
Ftab["novel_arm"]=(Ftab.inc_src=="flightcollapse")|(Ftab.exc_src=="flightcollapse")
co=events.loc[Ftab.event_id,"coordinates"].str.split(",",expand=True).astype(int)
Ftab["exon_len"]=(co[2]-co[1]).values
Ftab.to_csv("panel_data/F_SE_events.csv",index=False)
print(Ftab[["target","gene","dpsi","paired","batches","novel_arm","exon_len"]].round(2).to_string())
# BSG structures (Ensembl GRCh38 exons) + flightcollapse 3' ends per chain
mem_b=mem[mem.chain_id.isin(list(BSG_ISO))][["chain_id","member_transcript_id","member_source","tss","tts","exons"]]
mem_b.to_csv("panel_data/E_bsg_chain_members.csv",index=False)


# %% ===== cell 31: Rebuild the retained matrix and compute BSG-215 data =====
import numpy as np, pandas as pd, os, gc, json
from scipy import sparse
U=f"{_FLIGHTSEQ_DATA}"; M=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
obs=pd.read_csv(f"{_FLIGHTSEQ_DATA}/all19_atlas/release/final_cell_annotations.tsv.gz",sep="\t",index_col=0,low_memory=False)
joint=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoforms.txt",header=None)[0].to_numpy()
jidx=pd.Index(joint); cpos=pd.Series(np.arange(len(obs)),index=obs.index)
var_ids=pd.read_csv(f"{os.environ['CS_WORKDIR']}/.cache/var_retained.tsv",header=None)[0].to_numpy()
keep_col=pd.Index(var_ids); colmap=np.full(len(joint),-1,np.int32); colmap[jidx.get_indexer(var_ids)]=np.arange(len(var_ids))
rows,cols,vals=[],[],[]
for s in sorted(os.listdir(f"{M}/samples")):
    d=f"{M}/samples/{s}"
    cells=pd.read_csv(f"{d}/{s}_joint_cells.txt",header=None)[0].to_numpy()
    imap=colmap[jidx.get_indexer(pd.read_csv(f"{d}/{s}_joint_isoforms.txt",header=None)[0])]
    df=pd.read_csv(f"{d}/{s}_joint_umi_corrected_isoform_matrix.mtx",sep=" ",comment="%",header=None,skiprows=2,names=["i","c","v"],dtype=np.int32)
    i=imap[df.i.to_numpy()-1]; r=cpos.reindex([f"{s}:{b}" for b in cells]).to_numpy()[df.c.to_numpy()-1]
    m=(i>=0)&~np.isnan(r)
    rows.append(r[m].astype(np.int32)); cols.append(i[m]); vals.append(df.v.to_numpy()[m].astype(np.float32))
    del df; gc.collect()
X=sparse.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(obs),len(var_ids)),dtype=np.float32)
del rows,cols,vals; gc.collect()
print(X.shape, X.nnz, np.allclose(np.asarray(X.sum(1)).ravel(),obs.total_counts_retained.to_numpy()))
meta=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoform_metadata.txt",sep="\t",low_memory=False,usecols=["transcript_id","associated_gene","source","transcript_type"]).set_index("transcript_id")
vm=meta.loc[var_ids]
ct=obs.cell_type.astype(str)
G_TYPES=ALL_T
# BSG-215 (cf21) per cell + full usage table with top-5 isoforms
TOP5={"SC_BSG_083fbf79a25779":"BSG-203","SC_BSG_d968ec487f883d":"BSG-201","SC_BSG_0ba84b8f9c15e4":"BSG-218","SC_BSG_c35f057a1848d5":"BSG-225","SC_BSG_cf21b79edf6ad4":"BSG-215"}
jb=np.flatnonzero(vm.associated_gene.astype(str).to_numpy()=="BSG"); ids_b=var_ids[jb]; Xb=X[:,jb].toarray()
rows=[]
for c in G_TYPES:
    r=(ct==c).to_numpy(); s_=Xb[r].sum(0); d={"cell_type":c,"gene_umi":s_.sum()}
    for cid,n in TOP5.items(): d[n]=s_[list(ids_b).index(cid)]/s_.sum()
    d["other"]=1-sum(d[n] for n in TOP5.values()); rows.append(d)
pd.DataFrame(rows).to_csv("panel_data/E_bsg_usage_celltype.csv",index=False)
print(pd.DataFrame(rows).round(3).to_string())
lib=obs.total_counts_retained.to_numpy(np.float32)
cE=pd.read_csv("panel_data/E_bsg_cells.csv.gz",index_col=0)
for cid,n in TOP5.items(): cE[f"{n}_logcp10k"]=np.log1p(Xb[:,list(ids_b).index(cid)]/lib*1e4)
cE.to_csv("panel_data/E_bsg_cells.csv.gz")
mem=pd.read_csv(f"{M}/catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains_chain_members.tsv",sep="\t",low_memory=False)
mem[mem.chain_id.isin(list(TOP5))][["chain_id","member_transcript_id","member_source","tss","tts","exons"]].to_csv("panel_data/E_bsg_chain_members.csv",index=False)
ex=json.load(open("panel_data/E_bsg_ensembl_exons.json"))
ex["ENST00000618006"]={"name":"BSG-215","biotype":"protein_coding","exons":[[572529,572701],[580646,580782],[581315,581591],[582306,582330],[582514,582582],[582750,583487]],"canon":0}
json.dump(ex,open("panel_data/E_bsg_ensembl_exons.json","w"))
del X; gc.collect()


# %% ===== cell 38: Rebuild matrix and extract per-cell values for CLTA, CD47, DYNC1I2 and CHCHD3 examples =====
import numpy as np, pandas as pd, os, gc, json
from scipy import sparse
U=f"{_FLIGHTSEQ_DATA}"; M=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
N=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/novel_isoforms_all19"
obs=pd.read_csv(f"{_FLIGHTSEQ_DATA}/all19_atlas/release/final_cell_annotations.tsv.gz",sep="\t",index_col=0,low_memory=False)
joint=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoforms.txt",header=None)[0].to_numpy()
meta=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoform_metadata.txt",sep="\t",low_memory=False,usecols=["transcript_id","associated_gene","source","structural_category","associated_transcript"]).set_index("transcript_id")
GENES=["CLTA","CD47","DYNC1I2","CHCHD3","RTN4"]
keep=np.flatnonzero(meta.reindex(joint).associated_gene.isin(GENES).to_numpy())
jid=joint[keep]; colmap=np.full(len(joint),-1,np.int32); colmap[keep]=np.arange(len(keep))
jidx=pd.Index(joint); cpos=pd.Series(np.arange(len(obs)),index=obs.index)
rows,cols,vals=[],[],[]
for s in sorted(os.listdir(f"{M}/samples")):
    d=f"{M}/samples/{s}"
    cells=pd.read_csv(f"{d}/{s}_joint_cells.txt",header=None)[0].to_numpy()
    imap=colmap[jidx.get_indexer(pd.read_csv(f"{d}/{s}_joint_isoforms.txt",header=None)[0])]
    df=pd.read_csv(f"{d}/{s}_joint_umi_corrected_isoform_matrix.mtx",sep=" ",comment="%",header=None,skiprows=2,names=["i","c","v"],dtype=np.int32)
    i=imap[df.i.to_numpy()-1]; m=i>=0
    r=cpos.reindex([f"{s}:{b}" for b in cells]).to_numpy()[df.c.to_numpy()[m]-1]
    ok=~np.isnan(r)
    rows.append(r[ok].astype(np.int32)); cols.append(i[m][ok]); vals.append(df.v.to_numpy()[m][ok])
    del df; gc.collect()
Xg=sparse.csr_matrix((np.concatenate(vals).astype(np.float32),(np.concatenate(rows),np.concatenate(cols))),shape=(len(obs),len(jid)))
lib=obs.total_counts_retained.to_numpy(np.float32)
print(Xg.shape, Xg.nnz)
gm=meta.loc[jid]
tot=pd.Series(np.asarray(Xg.sum(0)).ravel(),index=jid)
for g in GENES:
    t=gm[gm.associated_gene==g].assign(umi=tot).sort_values("umi",ascending=False).head(8)
    print("==",g); print(t[["source","structural_category","associated_transcript","umi"]].to_string())
sparse.save_npz(os.environ["CS_WORKDIR"]+"/.cache/X_examples.npz",Xg); pd.Series(jid).to_csv(os.environ["CS_WORKDIR"]+"/.cache/X_examples_cols.tsv",index=False,header=False)


# %% ===== cell 39: Per-cell values, structures and novelty flags for the four miniature examples =====
import numpy as np, pandas as pd, os, json
from scipy import sparse
U=f"{_FLIGHTSEQ_DATA}"; M=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"; N=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/novel_isoforms_all19"
WD=os.environ["CS_WORKDIR"]
Xg=sparse.load_npz(f"{WD}/.cache/X_examples.npz").tocsc(); cols=pd.read_csv(f"{WD}/.cache/X_examples_cols.tsv",header=None)[0].tolist()
obs=pd.read_csv(f"{_FLIGHTSEQ_DATA}/all19_atlas/release/final_cell_annotations.tsv.gz",sep="\t",index_col=0,low_memory=False)
lib=obs.total_counts_retained.to_numpy(np.float32)
meta=pd.read_csv(f"{M}/matrix/organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoform_metadata.txt",sep="\t",low_memory=False,usecols=["transcript_id","associated_gene","source","structural_category"]).set_index("transcript_id")
gm=meta.loc[cols]
def col(c): return np.asarray(Xg[:,cols.index(c)].todense()).ravel()
def gene_sum(g, retained=None):
    idx=[i for i,c in enumerate(cols) if gm.loc[c,"associated_gene"]==g and (retained is None or c in retained)]
    return np.asarray(Xg[:,idx].sum(1)).ravel()
retained=set(pd.read_csv(f"{WD}/.cache/var_retained.tsv",header=None)[0])
out=pd.DataFrame(index=obs.index)
lc=lambda v: np.log1p(v/lib*1e4)
out["CLTA_201"]=lc(col("SC_CLTA_b4aa538e48ee96")); out["CLTA_203"]=lc(col("SC_CLTA_afa9cd82227210"))
out["CD47_gene"]=lc(gene_sum("CD47",retained)); out["CD47_NNC"]=lc(col("SC_CD47_1049221edac68a"))
events=pd.read_csv(f"{_FLIGHTSEQ_DATA}/all19_atlas/results/events.tsv.gz",sep="\t").set_index("event_id")
EV={"DYNC1I2":"SE|DYNC1I2|ENSG00000077380|chr2|+|171744189|171745801|171745882|171747775","CHCHD3":"SE|CHCHD3|ENSG00000106554|chr7|-|132885745|132886973|132886988|132975168"}
arms={}
for g,e in EV.items():
    r=events.loc[e]; inc=r.inclusion_chains.split(","); exc=r.exclusion_chains.split(",")
    a=sum(col(c) for c in inc); b=sum(col(c) for c in exc)
    out[f"{g}_psi"]=np.where(a+b>=2,a/np.maximum(a+b,1),np.nan)
    tot={c:col(c).sum() for c in inc+exc}
    arms[g]=dict(inc_top=max(inc,key=tot.get),exc_top=max(exc,key=tot.get),coords=r.coordinates,n_cells=int(np.isfinite(out[f"{g}_psi"]).sum()),
                 inc_umi=int(a.sum()),exc_umi=int(b.sum()))
    print(g, arms[g], {c:int(v) for c,v in tot.items()})
os.makedirs("panel_data",exist_ok=True)
out.to_csv("panel_data/V3_miniature_cells.csv.gz")
# structures
st=pd.read_csv(f"{N}/chain_structures.tsv.gz",sep="\t")
st=st[st.chain_id.str.match(r"SC_(CLTA|CD47|DYNC1I2|CHCHD3)_")]
names=pd.read_csv(f"{N}/chain_names.tsv",sep="\t").set_index("chain_id")
allmeta=meta[meta.associated_gene.isin(["CLTA","CD47","DYNC1I2","CHCHD3"])]
def exons(c):
    r=st.set_index("chain_id").loc[c]; return list(zip(map(int,r.starts.split(",")),map(int,r.ends.split(","))))
def annotated_sets(g):
    J=set(); E=[]
    for c in allmeta.index[(allmeta.associated_gene==g)&allmeta.source.isin(["gencode","shared"])]:
        if c not in set(st.chain_id): continue
        ex=exons(c); E+=ex; J|={(ex[i][1],ex[i+1][0]) for i in range(len(ex)-1)}
    return J,E
SHOW={"CLTA":["SC_CLTA_b4aa538e48ee96","SC_CLTA_afa9cd82227210"],"CD47":["SC_CD47_4fcb5937aef0fc","SC_CD47_1049221edac68a"],
      "DYNC1I2":[arms["DYNC1I2"]["inc_top"],arms["DYNC1I2"]["exc_top"]],"CHCHD3":[arms["CHCHD3"]["inc_top"],arms["CHCHD3"]["exc_top"]]}
rows=[]
for g,chs in SHOW.items():
    J,E=annotated_sets(g); donors={a for a,b in J}; accs={b for a,b in J}
    for c in chs:
        ex=exons(c); r=st.set_index("chain_id").loc[c]
        for k,(a,b) in enumerate(ex):
            novel_exon=not any(a<=e2 and b>=e1 for e1,e2 in E)
            rows.append(dict(gene=g,chain=c,name=names.chain_name.get(c,c),strand=r.strand,chrom=r.chrom,kind="exon",start=a,end=b,novel=novel_exon))
        for k in range(len(ex)-1):
            j=(ex[k][1],ex[k+1][0]); nj=j not in J
            rows.append(dict(gene=g,chain=c,name=names.chain_name.get(c,c),strand=r.strand,chrom=r.chrom,kind="junction",start=j[0],end=j[1],novel=nj,
                             novel_donor=j[0] not in donors, novel_acceptor=j[1] not in accs))
S=pd.DataFrame(rows); S.to_csv("panel_data/V3_miniature_structures.csv",index=False)
print(S[S.novel].to_string())
print(S.groupby("chain").name.first())
json.dump(arms,open("panel_data/V3_event_arms.json","w"),indent=1)


# %% ===== cell 40: Gene-class table for current Fig. 3d =====
E=pd.read_csv(f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/gene_class_enrichment.tsv",sep="\t")
show=[("UniProt subcellular location","Golgi apparatus","Golgi apparatus"),("UniProt keyword","Protein transport","Protein transport"),
      ("UniProt keyword","ER-Golgi transport","ER–Golgi transport"),("UniProt subcellular location","Endoplasmic reticulum membrane","ER membrane"),
      ("UniProt keyword","Glycoprotein","Glycoprotein"),("UniProt keyword","Signal","Signal peptide"),("UniProt keyword","Secreted","Secreted")]
H=[]
for s,c,l in show:
    x=E[(E.source==s)&(E.cls==c)].iloc[0]
    H.append(dict(label=l,source=s,cls=c,n_genes=int(x.n_genes),strict_n=int(x.strict_n_cand),strict_or=x.strict_adj_or,lo=x.strict_adj_ci_lo,hi=x.strict_adj_ci_hi,
                  fdr=x.strict_adj_fdr,all_or=x.adj_or,all_fdr=x.adj_fdr))
H=pd.DataFrame(H); H.to_csv("panel_data/H_gene_class_strict.csv",index=False); print(H.round(3).to_string())


