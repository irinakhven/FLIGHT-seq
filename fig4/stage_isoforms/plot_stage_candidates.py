from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D

out=Path(__file__).resolve().parent.parent/"outputs"
per=pd.read_csv(out/"stage_grouped_candidate_libraries.csv")
base=Path(__file__).parent/"stage_models"/"std13"
panels=[
 ("ATP1B2","Cone_photoreceptors","Cones", [("SC_ATP1B2_cb4ee108e95ff3","21-nt exon chain"),("SC_ATP1B2_c2ab56f5faa020","Reference -201")]),
 ("RBP4","Cone_photoreceptors","Cones",[("shared_RBP4_junction","Three NNC chains with shared junction"),("SC_RBP4_9c8da552096f97","Reference -201")]),
 ("NBEA","Rod_photoreceptors","Rods",[("SC_NBEA_eae1757ee40262","NNC_1")]),
 ("RORB","Rod_photoreceptors","Rods",[("SC_RORB_94bd353e2d8b6f","-202 · RORβ2"),("SC_RORB_88be9ca472b6e5","-201 · RORβ1")]),
 ("BSG","Cone_photoreceptors","Cones",[("SC_BSG_d968ec487f883d","-201 · three Ig domains"),("SC_BSG_083fbf79a25779","-203 · two Ig domains")]),
 ("MAPT","Photoreceptor_lineage","Pooled photoreceptors",[("SC_MAPT_961331d38e30e4","-208 · 4R tau"),("SC_MAPT_761a06b2dce7ad","-202 · 3R tau")]),
]
colors=["#176C83","#B05231"]
stages=["early","intermediate","week38"]
fg="#202934"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":fg,
                     "axes.labelcolor":fg,"xtick.color":"#394550","ytick.color":"#394550",
                     "axes.spines.right":False,"axes.spines.top":False,"axes.edgecolor":"#929AA2"})
fig,axes=plt.subplots(2,3,figsize=(13,8),sharex=True)
fig.subplots_adjust(left=.084,right=.979,bottom=.156,top=.817,hspace=.51,wspace=.27)
fig.text(.084,.946,"Isoform usage across three stages of retinal organoid maturation",fontweight="bold",size=19)
fig.text(.084,.909,"Standard-protocol cohort (std13) · 3 early, 7 intermediate and 3 week-38 libraries",color="#4D5B69",size=11.4)
fig.text(.084,.05,"Points are libraries. Diamonds mark LU30. Bars show stage fits or the stage mean for the combined RBP4 chains.",color="#4D5B69",size=9.5)
xt=["Early\nw20–21","Intermediate\nw26–32","Week 38"]
ymax=[1,1,.53,1,1,1]
for j,(ax,(gene,unit,label,entries)) in enumerate(zip(axes.flat,panels)):
    t=pd.read_csv(base/f"{unit}.csv.gz",usecols=["transcript_id","q_stage","fit_early","fit_intermediate","fit_week38"]).set_index("transcript_id")
    v=per[per.unit.eq(unit)&per.gene.eq(gene)]
    ax.text(0.,1.246,f"{gene}",fontstyle="italic",weight="bold",transform=ax.transAxes,fontsize=13)
    ax.text(.995,1.246,label,ha="right",transform=ax.transAxes,fontsize=9,color="#4D5B69")
    leg=[]
    for k,(tx,name) in enumerate(entries):
        color=colors[k]
        if tx=="shared_RBP4_junction":
            names=["SC_RBP4_094c534e2f3ac3","SC_RBP4_a92f653061b273","SC_RBP4_ad0ba0840f1537"]
            subset=v[v.transcript_id.isin(names)]
            assert subset.transcript_id.nunique()==3
            assert subset.groupby("sample").size().eq(3).all()
            x=(subset.groupby(["sample","batch","stage3"],as_index=False)
                .observed_isoform_fraction.sum())
            f=x.groupby("stage3").observed_isoform_fraction.mean().rename(index=lambda v:"fit_"+v)
            label_text=name
        else:
            f=t.loc[tx]
            x=v[v.transcript_id.eq(tx)]
            label_text=f"{name}  q={f.q_stage:.3g}"
        leg.append(Line2D([0],[0],color=color,lw=2,label=label_text))
        for i,s in enumerate(stages):
            vv=x[x.stage3.eq(s)].sort_values(["batch","sample"])
            offs=np.linspace(-.115,.115,len(vv))
            center=i+(-.16 if k==0 and len(entries)==2 else .16 if k==1 else 0)
            for zz,rr in zip(offs,vv.itertuples()):
                ax.scatter(center+zz,rr.observed_isoform_fraction,color=color,s=33,alpha=.83,
                           marker="D" if rr.batch=="LU-30" else "o",edgecolor="white",linewidth=.6,zorder=3)
            ax.hlines(f["fit_"+s],center-.104,center+.104,color=color,linewidth=3,zorder=4)
    ax.legend(handles=leg,loc="lower left",bbox_to_anchor=(-.025,1.012),ncol=1,
              frameon=False,fontsize=8.4,labelspacing=.3,handlelength=1.2,handletextpad=.45)
    ax.set_xlim(-.51,2.51)
    ax.set_ylim(0,ymax[j])
    ax.set_yticks(np.arange(0,1.01,.25) if ymax[j]==1 else np.arange(0,.51,.1))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xticks(range(3),xt)
    ax.tick_params(axis="x",labelbottom=True,labelsize=9.5)
    ax.grid(axis="y",color="#E3E9EE",lw=.8)
    ax.set_axisbelow(True)
    if j%3==0: ax.set_ylabel("Share of parent-gene UMIs",fontsize=10.2)
fig.savefig(out/"stage_grouped_isoform_examples.png",dpi=200,facecolor="white")
