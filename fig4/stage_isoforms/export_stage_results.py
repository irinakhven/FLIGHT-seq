from pathlib import Path
import json
import numpy as np
import pandas as pd

work=Path(__file__).parent
root=work/"stage_models"
out=work.parent/"outputs"
groups=["std13","std11","std19"]
ref=pd.read_csv(work/"stage_verified_structures.csv")
ids=pd.read_csv(work/"stage_candidate_ids.csv")
drop=pd.read_csv(work/"stage_candidate_sensitivity.csv")
stages=["early","intermediate","week38"]
fit_cols=["fit_"+s for s in stages]
qs=["q_intermediate_minus_early","q_week38_minus_intermediate","q_week38_minus_early"]
src_cols=["gene","transcript_name","transcript_id","gencode_enst","structural_category","transcript_type","exons","n_libraries_early","n_libraries_intermediate","n_libraries_week38",
          *fit_cols,"q_stage",*qs,"max_stage_change","largest_contrast","largest_contrast_delta","stage_shape",
          "gene_total_q_stage","gene_total_max_log2CPM_change","mean_isoform_umis_per_library","min_gene_umis_per_library",
          "whole_library_exact_chain_fraction","drop_library_min_signed_abs_effect","drop_batch_min_signed_abs_effect","passes_stage_screen"]
novelty={"novel_in_catalog":"NIC","novel_not_in_catalog":"NNC","full-splice_match":"FSM","reference":"Reference","incomplete-splice_match":"ISM"}
notes={
"SC_ATP1B2_cb4ee108e95ff3":"21-nt internal cassette exon. New combination of known splice sites. The NNC_8 display name is historical.",
"SC_ATP1B2_32e97f370661ad":"21-nt and 27-nt internal exons in the same transcript. The two-exon combination is absent from GENCODE v49.",
"SC_RBP4_094c534e2f3ac3":"New GT–AG junction at chr10:93602311–93612154 (GRCh38 exon boundaries). Part of a multi-isoform redistribution.",
"SC_RBP4_a92f653061b273":"Shares a novel GT–AG junction with the cone candidate. This is a distinct splice chain.",
"SC_NBEA_eae1757ee40262":"New GT–AG junction from an alternative first exon. Most fitted usage gain is already seen at the intermediate stage.",
"SC_NSMCE2_a7b6158d4daf89":"Short two-exon model with a new GT–AG junction. Treat as an RNA structural candidate.",
"SC_ANO2_be3c822a7019ad":"Chain lacks a 3-nt internal exon present in ANO2-210. The full combination is absent from v49.",
"SC_PLCH2_a9f19f131a954a":"Novel combination of known junctions. Cell-composition sensitivity applies to the pooled comparison.",
"SC_CD47_1049221edac68a":"New GT–AG junction joining to a different terminal exon than CD47-202. Strong pooled shift.",
"SC_APLP2_aefce5ca4ab1ae":"Catalogue NIC label, but the complete internal splice chain matches current GENCODE v49 ENST00000881671.",
"SC_RORB_94bd353e2d8b6f":"RORβ2, 470 aa. Alternative first coding exon and N-terminus.",
"SC_RORB_88be9ca472b6e5":"RORβ1, 459 aa. Alternative first coding exon and N-terminus.",
"SC_BSG_d968ec487f883d":"385-aa basigin-1 relative to 269-aa BSG-203. A 348-nt cassette adds the extra extracellular Ig-like domain.",
"SC_REEP6_6e5b021ff401c2":"211-aa retina-associated REEP6.1. An 81-nt exon adds 27 aa relative to REEP6-201.",
"SC_GNB5_5712244972decb":"Long Gβ5 transcript. The 42-aa N-terminal extension is annotated. Omnibus and endpoint contrast q-values are reported separately.",
"SC_MYL6_20cd1cf83129d3":"Both reference proteins are 151 aa. The isoforms have different last nine residues.",
"SC_MAPT_961331d38e30e4":"0N4R tau, 383 aa. The 93-nt cassette adds a 31-aa microtubule-binding repeat relative to MAPT-202 (0N3R, 352 aa).",
"SC_CRB1_f28f47a5bf61ad":"Incomplete splice match to a shorter CRB1 reference model. Internal structure alone does not establish an intact coding transcript.",
"SC_CRB1_795a59a7e8832e":"Full splice-chain match to ENST00000681519, whose reference protein is 1003 aa. The captured transcript has a different 3′ end.",
}
raw_file=work/"stage_targeted_read_support.csv"
raw=pd.read_csv(raw_file) if raw_file.exists() else None
if raw is not None:
    raw["stage"]=np.select([raw.week.isin([20,21]),raw.week.between(26,32),raw.week.eq(38)],stages,default="")
    su=raw.pivot(index=["unit","transcript_id"],columns="sample",values="unique_UMIs_matching_entire_intron_chain")
    su.columns=[f"exact_chain_UMIs_{x}" for x in su]
    qq=raw.groupby(["unit","transcript_id","stage"]).agg(
       raw_exact_chain_UMIs=("unique_UMIs_matching_entire_intron_chain","sum"),
       raw_libraries_with_exact_chain=("unique_UMIs_matching_entire_intron_chain",lambda s: s.gt(0).sum()))
    raw_stat=qq.unstack().reset_index()
    raw_stat.columns=[f"{a}_{b}" if b else a for a,b in raw_stat]
    raw_stat=raw_stat.merge(su.reset_index(),on=["unit","transcript_id"],how="left")

records = []
for g in groups:
    tables=[]
    for f in sorted((root/g).glob("*.csv.gz")):
        unit=f.name.removesuffix(".csv.gz")
        z=pd.read_csv(f,usecols=src_cols)
        z.insert(0,"unit",unit)
        tables.append(z)
    rec=pd.concat(tables,ignore_index=True)
    rec.insert(0,"cohort",g)
    rec["catalogue_class"]=rec.structural_category.map(novelty).fillna(rec.structural_category)
    records.append(rec)
allx=pd.concat(records,ignore_index=True)
allx[allx.passes_stage_screen].sort_values(["cohort","unit","q_stage","gene"]).to_csv(out/"stage_grouped_isoform_hits.csv",index=False)

short = ids[["unit","transcript_id"]].drop_duplicates().merge(records[0],on=["unit","transcript_id"],validate="one_to_one")
short["structure_notes"]=short.transcript_id.map(notes)
for group, tbl in zip(groups[1:],records[1:]):
    w=tbl[["unit","transcript_id",*fit_cols,"q_stage","passes_stage_screen"]]
    short=short.merge(w.rename(columns={k:f"{group}_{k}" for k in [*fit_cols,"q_stage","passes_stage_screen"]}),
                      on=["unit","transcript_id"],how="left",validate="one_to_one")
short=short.merge(ref[["unit","transcript_id","subcategory","full_gencode_v49_chain_match","partial_gencode_v49_chain_match",
                      "novel_junctions_vs_gene_v49","junctions_with_novel_site_vs_gene_v49",
                      "comparison_transcript_id","nearest_reference_protein_aa","query_only_exons_vs_comparator"]],
                  on=["unit","transcript_id"],how="left",validate="one_to_one")
for setting,t in drop.groupby("scenario"):
    y=t[["unit","transcript_id","q_stage","refit_change_for_primary_comparison"]]
    short=short.merge(y.rename(columns={k:f"{setting}_{k}" for k in ["q_stage","refit_change_for_primary_comparison"]}),
                      on=["unit","transcript_id"],how="left",validate="one_to_one")
if raw is not None: short=short.merge(raw_stat,on=["unit","transcript_id"],how="left",validate="one_to_one")
short.insert(0,"selected_for_review",True)
short.to_csv(out/"stage_grouped_candidate_evidence.csv",index=False)

sample_cols=[]
for u,m in ids.groupby("unit"):
    fs=pd.read_csv(root/"std13"/f"{u}.csv.gz",low_memory=False)
    use=list(set(m.transcript_id)|set(m.comparison_id.dropna()))
    for _,rr in fs[fs.transcript_id.isin(use)].iterrows():
        for k in [c.removeprefix("usage_") for c in fs if c.startswith("usage_")]:
            sample_cols.append(dict(unit=u,sample=k,transcript_id=rr.transcript_id,gene=rr.gene,transcript_name=rr.transcript_name,
                                    observed_isoform_fraction=rr["usage_"+k],isoform_umis=rr["count_"+k],gene_umis=rr["gene_umis_"+k]))
per=pd.DataFrame(sample_cols)
lib=pd.read_csv(root/"std13"/"libraries.csv")[["sample","batch","week","stage3","chem"]]
per=per.merge(lib,on="sample",validate="many_to_one")
if raw is not None:
    per=per.merge(raw[["unit","sample","transcript_id","unique_UMIs_at_diagnostic_junction",
                       "unique_UMIs_matching_entire_intron_chain","cells_matching_entire_intron_chain"]],
                  on=["unit","sample","transcript_id"],how="left",validate="one_to_one")
per.to_csv(out/"stage_grouped_candidate_libraries.csv",index=False)

summary=pd.concat([pd.read_csv(root/g/"summary.csv") for g in groups],ignore_index=True)
tab=allx[allx.passes_stage_screen].groupby(["cohort","unit"]).size().rename("actual")
qc=summary.set_index(["cohort","unit"]).join(tab)
assert np.all(qc.n_hits.fillna(0).eq(qc.actual.fillna(0)))
assert len(short)==ids[["unit","transcript_id"]].drop_duplicates().shape[0]
summary.to_csv(work/"stage_grouped_summary.csv",index=False)
print(f"{int(allx.passes_stage_screen.sum())} hits, {len(short)} curated rows, {len(per)} library rows")
