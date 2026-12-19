
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
from pathlib import Path
import re
import numpy as np
import pandas as pd
import pysam

w=Path(__file__).parent
r=w/"stage_models/std13"
selected = [
    ("Cone_photoreceptors","SC_ATP1B2_cb4ee108e95ff3","SC_ATP1B2_c2ab56f5faa020"),
    ("Photoreceptor_lineage","SC_ATP1B2_32e97f370661ad","SC_ATP1B2_c2ab56f5faa020"),
    ("Cone_photoreceptors","SC_RBP4_094c534e2f3ac3","SC_RBP4_9c8da552096f97"),
    ("Photoreceptor_lineage","SC_RBP4_a92f653061b273","SC_RBP4_9c8da552096f97"),
    ("Cone_photoreceptors","SC_RBP4_a92f653061b273","SC_RBP4_9c8da552096f97"),
    ("Cone_photoreceptors","SC_RBP4_ad0ba0840f1537","SC_RBP4_9c8da552096f97"),
    ("Rod_photoreceptors","SC_NBEA_eae1757ee40262","SC_NBEA_e64c603cda55cc"),
    ("Rod_photoreceptors","SC_NSMCE2_a7b6158d4daf89","SC_NSMCE2_4b41c66fe592e5"),
    ("Photoreceptor_lineage","SC_ANO2_be3c822a7019ad","SC_ANO2_bad8bff3cff9a2"),
    ("Photoreceptor_lineage","SC_PLCH2_a9f19f131a954a","SC_PLCH2_bc7e7098dd6082"),
    ("Photoreceptor_lineage","SC_CD47_1049221edac68a","SC_CD47_4fcb5937aef0fc"),
    ("Bipolar_cells","SC_APLP2_aefce5ca4ab1ae",None),
    ("Photoreceptor_precursors","SC_RBMX_b8d15712b81dda",None),
    ("Rod_photoreceptors","SC_HSPA4_10f8ee01a4121f",None),
    ("Rod_photoreceptors","SC_RORB_94bd353e2d8b6f","SC_RORB_88be9ca472b6e5"),
    ("Photoreceptor_precursors","SC_RORB_94bd353e2d8b6f","SC_RORB_88be9ca472b6e5"),
    ("Photoreceptor_lineage","SC_RORB_94bd353e2d8b6f","SC_RORB_88be9ca472b6e5"),
    ("Cone_photoreceptors","SC_BSG_d968ec487f883d","SC_BSG_083fbf79a25779"),
    ("Rod_photoreceptors","SC_REEP6_6e5b021ff401c2","SC_REEP6_edd8748da6ef46"),
    ("Photoreceptor_precursors","SC_REEP6_6e5b021ff401c2","SC_REEP6_edd8748da6ef46"),
    ("Cone_photoreceptors","SC_GNB5_5712244972decb","SC_GNB5_fd1937919a8dca"),
    ("Photoreceptor_lineage","SC_GNB5_5712244972decb","SC_GNB5_fd1937919a8dca"),
    ("Cone_photoreceptors","SC_SNAP25_bb3e9a5c018af9","SC_SNAP25_022903af065868"),
    ("Cone_photoreceptors","SC_MYL6_20cd1cf83129d3","SC_MYL6_8c9539fe57fd1c"),
    ("Photoreceptor_lineage","SC_MAPT_961331d38e30e4","SC_MAPT_761a06b2dce7ad"),
    ("Photoreceptor_lineage","SC_CRB1_f28f47a5bf61ad","SC_CRB1_9acad6ed732ec1"),
    ("Rod_photoreceptors","SC_CRB1_795a59a7e8832e",None),
    ("Photoreceptor_lineage","SC_RGS20_b7da57c102a5c7","SC_RGS20_fc2a4dd91c93b7"),
    ("Rod_photoreceptors","SC_PARP6_70e7f47ef09685",None),
]
pd.DataFrame(selected,columns=["unit","transcript_id","comparison_id"]).to_csv(w/"stage_candidate_ids.csv",index=False)

def models(sources):
    out={}
    for path in sources:
        with path.open() as f:
            for line in f:
                ct,src, kind,a,b,score,strand,ph,attrs=line.rstrip().split("\t")
                if kind not in ["transcript","exon","CDS"]:
                    continue
                attr=dict(re.findall(r'(\w+) "([^"]+)"',attrs))
                tx=attr.get("transcript_id")
                if not tx:
                    continue
                tx=tx.split(".")[0] if tx.startswith("ENST") else tx
                d=out.setdefault(tx,dict(chr=ct,strand=strand,gene=attr.get("gene_name",""),attr={},exon=[],CDS=[]))
                if kind=="transcript":
                    d["attr"]=attr
                else:
                    d[kind].append((int(a),int(b)))
    for d in out.values():
        d["exon"]=sorted(set(d["exon"]))
        d["CDS"]=sorted(set(d["CDS"]))
        d["J"]=tuple((a[1],b[0]) for a,b in zip(d["exon"],d["exon"][1:]))
    return out
query=models([w/"stage_structures_flight.gtf",w/"stage_more_flight.gtf"])
ref=models([w/"stage_structures_gencode.gtf",w/"stage_more_gencode.gtf"])
fa=pysam.FastaFile(f"{_FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa")
def motif(d,x):
    end,start=x
    left=fa.fetch(d["chr"],end,end+2).upper()
    right=fa.fetch(d["chr"],start-3,start-1).upper()
    rc=lambda x:x.translate(str.maketrans("ACGT","TGCA"))[::-1]
    return left+"-"+right if d["strand"]=="+" else rc(right)+"-"+rc(left)
def jtext(d,z):
    return " | ".join(f'{d["chr"]}:{x[0]}–{x[1]} ({motif(d,x)})' for x in sorted(z))
def etext(d,x):
    return " | ".join(f'{d["chr"]}:{a}–{b}' for a,b in sorted(x))
allrows=[]
for unit,tx,comp in selected:
    f=pd.read_csv(r/f"{unit}.csv.gz",low_memory=False).set_index("transcript_id")
    assert tx in f.index
    vals=f.loc[tx]
    gene=vals.gene
    q=query[tx]
    refs={i:d for i,d in ref.items() if d["gene"]==gene and d["chr"]==q["chr"] and d["strand"]==q["strand"]}
    rs=set(j for d in refs.values() for j in d["J"])
    qj=set(q["J"])
    new=qj-rs
    ends=[set(t) for t in zip(*rs)] if rs else [set(),set()]
    nss=set((a,b) for a,b in qj if a not in ends[0] or b not in ends[1])
    exact="_".join(i for i,d in refs.items() if len(qj)>0 and q["J"]==d["J"])
    suffix="_".join(i for i,d in refs.items() if len(qj)>0 and len(qj)<len(d["J"]) and
                    (q["J"] in tuple(d["J"][k:k+len(qj)] for k in range(len(d["J"])-len(qj)+1))))
    assoc=ref.get(str(vals.gencode_enst),{})
    cmp=query.get(comp,assoc)
    v=dict(unit=unit,gene=gene,transcript_id=tx,transcript_name=vals.transcript_name,
           category=q["attr"].get("structural_category"),subcategory=q["attr"].get("subcategory"),
           strand=q["strand"],n_exons=len(q["exon"]),nearest_reference=vals.gencode_enst,
           nearest_reference_protein_aa=sum(b-a+1 for a,b in assoc.get("CDS",[]))//3 or np.nan,
           full_gencode_v49_chain_match=exact,partial_gencode_v49_chain_match=suffix,
           novel_junctions_vs_gene_v49=jtext(q,new),junctions_with_novel_site_vs_gene_v49=jtext(q,nss),
           comparison_transcript_id=comp or vals.gencode_enst,
           query_only_junctions_vs_comparator=jtext(q,qj-set(cmp["J"])) if cmp else None,
           comparator_only_junctions=jtext(q,set(cmp["J"])-qj) if cmp else None,
           query_only_exons_vs_comparator=etext(q,set(q["exon"])-set(cmp["exon"])) if cmp else None,
           comparator_only_exons=etext(q,set(cmp["exon"])-set(q["exon"])) if cmp else None,
           nearest_reference_cds_exons=etext(q,assoc.get("CDS",[])),
           fit_early=vals.fit_early,fit_intermediate=vals.fit_intermediate,fit_week38=vals.fit_week38,q_stage=vals.q_stage)
    print(tx,vals.transcript_name,unit,v["subcategory"],"AA",v["nearest_reference_protein_aa"],"full",exact,"novel",v["novel_junctions_vs_gene_v49"],"add",v["query_only_exons_vs_comparator"],"lose",v["comparator_only_exons"],flush=True)
    allrows.append(v)
pd.DataFrame(allrows).to_csv(w/"stage_verified_structures.csv",index=False)
