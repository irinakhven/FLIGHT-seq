"""Reconstruct Fig. 2d,f from the whole-genome caller archive."""
import json
from pathlib import Path
import tarfile
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch

ARCHIVE = Path(__file__).resolve().parents[1]/'fig2/cross_caller_reproducibility/bench_062_tables.tar.gz'
NAMES = {'flightcollapse':'FlightCollapse', 'isoseq':'Iso-Seq collapse', 'isoseq_pigeon':'Iso-Seq + Pigeon',
         'isoquant':'IsoQuant','bambu':'Bambu','flames':'FLAMES','isosceles':'Isosceles','flair':'FLAIR'}
plt.rcParams.update({'font.size':8,'pdf.fonttype':42})

def main():
    with tarfile.open(ARCHIVE,'r:gz') as archive:
        def table(name):
            return json.load(archive.extractfile('./'+name+'.json'))
        comp = table('composition')
        venn = {name:table('threeway.'+name)['grid']['r20_c20']
                for name in ('bambu','flightcollapse','isoseq_pigeon')}
    fig,axes = plt.subplots(1,3,figsize=(7.1,2.7))
    colors = ['#3366cc','#ef6027','#009955']
    labels = ['BD144_kin','BD144_HM','BD144_ND']
    records = []
    for ax,(caller,d) in zip(axes,venn.items()):
        r = d['regions']
        assert sum(r.values())==d['structures'] and r['hm,kin,nd']==d['all_three']
        for k in ('kin','hm','nd'):
            assert sum(v for name,v in r.items() if k in name.split(','))==d['totals'][k]
        records.append(dict(caller=caller,**r,union=d['structures'],pct_common=d['pct_all_three']))
        for (x,y),col in zip([(0,.49),(.44,-.27),(-.44,-.27)],colors):
            ax.add_patch(Circle((x,y),.86,facecolor=col+'1d',edgecolor=col,lw=1))
        for k,x,y in [('kin',0,.95),('nd',-.88,-.43),('hm',.88,-.43),('kin,nd',-.48,.36),
                      ('hm,kin',.48,.36),('hm,nd',0,-.8),('hm,kin,nd',0,-.04)]:
            ax.text(x,y,f'{r[k]:,}',ha='center',va='center',fontsize=7.6,weight='bold' if k.count(',')==2 else 'normal')
        ax.set_title(f"{NAMES[caller]}\n{d['structures']:,} structures",fontsize=9)
        ax.text(0,-1.34,f"Shared by all three   {d['pct_all_three']:.1f}%",ha='center')
        ax.set(xlim=(-1.36,1.36),ylim=(-1.47,1.42),aspect='equal')
        ax.axis('off')
    fig.legend(handles=[Patch(facecolor=c+'22',edgecolor=c,label=l) for c,l in zip(colors,labels)],
               loc='lower center',frameon=False,ncol=3)
    fig.subplots_adjust(left=.01,right=.99,top=.81,bottom=.15,wspace=.02)
    fig.savefig('Fig2d_overlap.pdf',bbox_inches='tight')
    pd.DataFrame(records).to_csv('Fig2d_overlap.tsv',sep='\t',index=False)
    assert [r['hm,kin,nd'] for r in records]==[17003,37525,34336]
    print('Shared structures:',[r['hm,kin,nd'] for r in records])
    counts = pd.DataFrame({c:comp['data'][c]['kin']['models'] for c in NAMES}).T[comp['order']]
    assert counts.shape==(8,15) and counts.notna().all().all()
    counts.to_csv('Fig2f_BD144_kin_models.tsv',sep='\t',index_label='caller')
    pct = counts.div(counts.sum(axis=1),axis=0)*100
    pct.to_csv('Fig2f_BD144_kin_percent.tsv',sep='\t',index_label='caller')
    np.testing.assert_allclose(pct.sum(axis=1),100)
    palette = ['#223f6e','#376cb9','#508ed2','#7bb2e4','#2a7a69','#49ab92','#82d4ba','#db9418',
               '#c6362b','#723ea4','#975aba','#b68ad4','#899aa9','#35914b','#acb3bc']
    fig,ax = plt.subplots(figsize=(7.1,3.8))
    left = np.zeros(len(counts))
    for k,color in zip(pct,palette):
        v = pct[k].to_numpy()
        ax.barh(list(NAMES.values()),v,left=left,color=color,label=k,height=.68)
        left += v
    ax.set_xlim(0,100)
    ax.set_xticks(range(0,101,25),[f'{x}%' for x in range(0,101,25)])
    ax.invert_yaxis()
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    ax.set_title('Called transcript models in BD144_kin',loc='left',size=10,weight='bold')
    ax.legend(loc='upper right',bbox_to_anchor=(1,-.12),ncol=3,fontsize=7.4,frameon=False)
    fig.savefig('Fig2f_composition.pdf',bbox_inches='tight')

if __name__=='__main__':
    main()
