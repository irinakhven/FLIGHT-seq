
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import re
import struct
import zipfile

import numpy as np
import pandas as pd
import pysam

work=Path(__file__).parent
models=work/"stage_structures_flight.gtf"
meta=Path(f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063/samples.tsv")
labels=Path(f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled_package/tables/std13/cells.csv.gz")
ids = {
    "SC_ATP1B2_cb4ee108e95ff3": ["Cone_photoreceptors"],
    "SC_RBP4_094c534e2f3ac3": ["Cone_photoreceptors"],
    "SC_RBP4_a92f653061b273": ["Photoreceptor_lineage"],
    "SC_NBEA_eae1757ee40262": ["Rod_photoreceptors"],
    "SC_NSMCE2_a7b6158d4daf89": ["Rod_photoreceptors"],
    "SC_ANO2_be3c822a7019ad": ["Photoreceptor_lineage"],
    "SC_PLCH2_a9f19f131a954a": ["Photoreceptor_lineage"],
    "SC_CD47_1049221edac68a": ["Photoreceptor_lineage"],
}
genes=pd.read_csv(work/"stage_verified_structures.csv").drop_duplicates("transcript_id").set_index("transcript_id")
ex={}
for line in models.open():
    col=line.split("\t")
    if col[2]!="exon": continue
    tx=re.search(r'(?:^|; )transcript_id "([^"]+)"',col[8]).group(1)
    if tx in ids:
        a=ex.setdefault(tx,{"chrom":col[0],"strand":col[6],"exon":[]})
        a["exon"].append((int(col[3]),int(col[4])))

def load_npz_mmap(z, k):
    zi=z.getinfo(k+".npy")
    assert zi.compress_type==zipfile.ZIP_STORED
    with open(z.filename,"rb") as f:
        f.seek(zi.header_offset)
        hdr=f.read(30)
        n,x=struct.unpack_from("<HH",hdr,26)
        f.seek(n+x,1)
        ver=np.lib.format.read_magic(f)
        assert ver==(1,0)
        shape,col_major,dtype=np.lib.format.read_array_header_1_0(f)
        assert not dtype.hasobject
        return np.memmap(z.filename,dtype=dtype,shape=shape,offset=f.tell(),mode="r",order="F" if col_major else "C")

def hash_name(t):
    return int.from_bytes(hashlib.blake2b(t.encode("ascii","ignore"),digest_size=8).digest(),"little")

def alignment_junctions(a):
    pos=a.reference_start
    js=[]
    for op,n in a.cigartuples:
        if op==3: js.append((pos,pos+n+1))
        if op in (0,2,3,7,8): pos+=n
    return tuple(js)

def analyze(row):
    samp=row.sample
    oo=obs[obs["sample"].eq(samp)].set_index("barcode").cell_type.to_dict()
    results=[]
    with pysam.AlignmentFile(row.bam_dedup) as b, zipfile.ZipFile(row.umi_index) as z:
        h,ci,um=[load_npz_mmap(z,k) for k in ["read_hash","cell_id","umi_code"]]
        # This trusted, local array contains the pipeline's barcode strings.
        with z.open("barcodes.npy") as f: bars=np.lib.format.read_array(f,allow_pickle=True)
        with z.open("normalise.npy") as f: assert np.lib.format.read_array(f,allow_pickle=True).item()=="none"
        for tx,e in ex.items():
            xs=sorted(set(e["exon"]))
            jp=tuple((a[1],b[0]) for a,b in zip(xs,xs[1:]))
            nv=genes.loc[tx,"novel_junctions_vs_gene_v49"]
            ev=tuple(map(int,re.search(r":(\d+)–(\d+)",nv).groups())) if isinstance(nv,str) else jp[len(jp)//2]
            candidates=[]
            for a in b.fetch(e["chrom"],ev[0]-18,ev[0]+18):
                if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality<20:
                    continue
                if a.has_tag("ts"):
                    # minimap2 'ts' encodes transcript strand relative to alignment orientation.
                    ts=a.get_tag("ts")
                    if a.is_reverse and ts in ("+","-"): ts="-" if ts=="+" else "+"
                    if ts not in (e["strand"],"."):
                        continue
                j=alignment_junctions(a)
                if ev in j or j==jp:
                    candidates.append((a.query_name,j==jp))
            hh=np.fromiter((hash_name(t) for t,_ in candidates),dtype=np.uint64,count=len(candidates))
            ix=np.searchsorted(h,hh).clip(max=len(h)-1)
            exact=h[ix]==hh
            hits=pd.DataFrame({"barcode":bars[ci[ix[exact]]],"umi_code":um[ix[exact]],
                               "full_chain":np.asarray([q for _,q in candidates],dtype=bool)[exact]})
            hits["cell_type"]=hits.barcode.map(oo)
            mask=hits.cell_type.isin(["Cone_photoreceptors","Rod_photoreceptors","Photoreceptor_precursors"])
            for unit in ids[tx]:
                sel=hits[mask if unit=="Photoreceptor_lineage" else hits.cell_type.eq(unit)]
                unique=lambda x:x.drop_duplicates(["barcode","umi_code"])
                ev_umi=unique(sel)
                full_umi=unique(sel[sel.full_chain])
                results.append(dict(sample=samp,week=row.age_week,organoid_batch=row.organoid_batch,unit=unit,
                                    transcript_id=tx,gene=genes.loc[tx,"gene"],
                                    unique_UMIs_at_diagnostic_junction=len(ev_umi),cells_at_junction=ev_umi.barcode.nunique(),
                                    unique_UMIs_matching_entire_intron_chain=len(full_umi),cells_matching_entire_intron_chain=full_umi.barcode.nunique(),
                                    index_found=int(exact.sum()),candidate_reads=len(candidates)))
    print(samp,[(a["gene"],a["unique_UMIs_matching_entire_intron_chain"]) for a in results],flush=True)
    return results
obs=pd.read_csv(labels,usecols=["sample","barcode","cell_type"])
manifest=pd.read_csv(meta,sep="\t")
with ThreadPoolExecutor(3) as pool:
    details=list(pool.map(analyze,manifest.itertuples(index=False)))
a=pd.DataFrame([d for sample in details for d in sample])
a.to_csv(work/"stage_targeted_read_support.csv",index=False)
