from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from stage_isoforms import root,fit,tc
target=root/"std13"
ids=pd.read_csv("work/stage_candidate_ids.csv")
s=pd.read_csv(target/"libraries.csv").set_index("sample")
mapping={"early":0,"intermediate":1,"week38":2}
scenarios={"minus_LU30":["BD45_FS_ctrl","BD46"],"minus_BD201c":["BD201c"]}
rows=[]
for u,targets in ids.groupby("unit"):
    d=pd.read_csv(target/f"{u}.csv.gz",low_memory=False)
    select=list(set(targets.transcript_id).union(targets.comparison_id.dropna()))
    obs=d[d.transcript_id.isin(select)]
    for scenario,skip in scenarios.items():
        eligible=[x for x in s.index if x not in skip and f"count_{x}" in d]
        y=d[[f"count_{x}" for x in eligible]].to_numpy(float).T
        m=d[[f"gene_umis_{x}" for x in eligible]].to_numpy(float).T
        z=s.loc[eligible,"stage3"].map(mapping).to_numpy()
        means,_,_,p=fit(tc.empirical_logit(y,m),z,m.mean(0))
        predicted=expit(means)
        stage_q=tc.bh(p)
        full_mu=d[["fit_early","fit_intermediate","fit_week38"]].to_numpy().T
        ids_=[i for i in obs.index]
        for i in ids_:
            j=np.argmax(full_mu[:,i]); k=np.argmin(full_mu[:,i])
            rows.append(dict(unit=u,transcript_id=d.transcript_id[i],transcript_name=d.transcript_name[i],scenario=scenario,
                             q_stage=stage_q[i],refit_max_stage_change=np.ptp(predicted[:,i]),
                             refit_change_for_primary_comparison=predicted[j,i]-predicted[k,i],
                             fit_early=predicted[0,i],fit_intermediate=predicted[1,i],fit_week38=predicted[2,i]))
pd.DataFrame(rows).to_csv("work/stage_candidate_sensitivity.csv",index=False)
