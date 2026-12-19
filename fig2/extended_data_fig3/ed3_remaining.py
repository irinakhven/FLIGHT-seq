"""Reconstruct ED3a,c,e,f from saved reads, models and matched-library tallies.

Supply --read-root to rebuild the small panel f tally from four read-detail TSVs.
Outputs are analytical components in the order of the 180-mm plate.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from ed3_panels_b_d import CONFIG, load_libraries, ends

CLASSES = ['Exact','5′ truncated','3′ end off','Structural']
COLORS = ['#2166ac','#8c6bb1','#e08214','#b2182b','#404040']
SAMPLES = ['BD206a','Lib1471','BD209c','Lib1472']
LABELS = ['FLIGHT-seq, w28','10x, w28','FLIGHT-seq, w38','10x, w38']
BINS = ['<1','1–2','2–3.5','4','6','8','10','12']
TOLS = [0,50,100,200,300,500,750,1000,2000]


def save(fig,letter):
    fig.savefig(f'EDFig3{letter}.pdf',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)


def read_class(r,truth):
    if r['c'] in (0,3):
        return r['c']
    target = truth[r['b']]
    pos = r['e'] if r['st']=='+' else r['s']
    return 1 if abs(pos-ends(target['ex'],target['st'])[1])<=50 else 2


def stack(ax,shares):
    left = np.zeros(len(shares))
    for k,color in enumerate(COLORS[:4]):
        ax.barh(range(len(shares)),shares[:,k],left=left,color=color,label=CLASSES[k],height=.73)
        left += shares[:,k]
    ax.set_xlim(0,100)
    ax.set_xticks([0,50,100])
    ax.invert_yaxis()


def length_panel(data):
    rows = []
    for sample,lib in data.items():
        for c in lib['contigs']:
            truth = {t['id']:t for t in c['truth']}
            shown = Counter(r['c'] for r in c['reads'])
            for r in c['reads']:
                t = truth.get(r['b'])
                if t is None:
                    # Structural reads on spliced contigs have no assigned transcript length.
                    if c['conv']:
                        continue
                    t = c['truth'][0]
                length = sum(b-a for a,b in t['ex'])
                weight = c['cat'][str(r['c'])]/shown[r['c']]
                rows.append((sample,length,read_class(r,truth),weight))
    df = pd.DataFrame(rows,columns=['sample','length','class','reads'])
    df['bin'] = pd.cut(df.length,[0,1000,2000,3501,5000,7000,9000,11000,13000],right=False,labels=BINS)
    assert df.bin.notna().all()
    counts = df.pivot_table(index=['sample','bin'],columns='class',values='reads',
                            aggfunc='sum',fill_value=0,observed=True)
    counts.columns = CLASSES
    counts.to_csv('ED3a_weighted_counts.csv')
    pct = counts.div(counts.sum(axis=1),axis=0).groupby(level='bin',observed=True).mean().loc[BINS]*100
    pct.to_csv('ED3a_mean_percent.csv')
    np.testing.assert_allclose(pct.Exact,[93.75,75.95,46.49,16.45,.55,0,0,0],atol=.01,rtol=0)
    fig,ax=plt.subplots(figsize=(3.6,2.4))
    stack(ax,pct.to_numpy())
    ax.set_yticks(range(8),BINS)
    ax.set(ylabel='SIRV transcript length (kb)',xlabel='Reads (%)',title='Read classes by SIRV transcript length')
    ax.axhline(2.5,color='.35',ls=':',lw=.7)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.21),ncol=4,frameon=False,handlelength=1)
    save(fig,'a')


def models_panel(data,src):
    c = next(c for c in data['BD144_kin']['contigs'] if c['id']=='SIRV5')
    truth = {t['id']:t for t in c['truth']}
    groups = dict(read=c['reads'],truth=c['truth'],**c['models']['annotation_free'])
    order = json.loads((src/'SIRV5_track_order.json').read_text())
    names = ['Reads, BD144_kin','SIRV5 truth','FlightCollapse','Bambu','IsoQuant','FLAIR','Iso-Seq collapse']
    expected = [(11,9),(2,2),(9,8),(39,16),(402,7)]
    y=0
    ticks,labels,records=[],[],[]
    fig,ax=plt.subplots(figsize=(6.6,3.8))
    for j,(key,indices) in enumerate(order.items()):
        group = groups[key]
        if j==0:
            assert len(indices)==18 and c['nreads']==15214
            note = f'{len(indices)} of {c["nreads"]:,}'
        elif j==1:
            assert len(indices)==len(group)==12
            note = '12 isoforms'
        else:
            exact = sum(t['k']==0 for t in group)
            assert (len(group),exact)==expected[j-2]
            assert sorted((group[i]['n'] for i in indices),reverse=True)==sorted(
                (t['n'] for t in group),reverse=True)[:12]
            note=f'{len(group)} models, {exact} exact'
            if len(group)>12:
                note+='\n12 best supported'
        ticks.append(y+(len(indices)-1)/2)
        labels.append(names[j]+'\n('+note+')')
        for i in indices:
            t=group[i]
            blocks=t['bl'] if j==0 else t['ex']
            color = read_class(t,truth) if j==0 else 4 if j==1 else [0,2,1,3,3][t['k']]
            ax.hlines(y,blocks[0][0],blocks[-1][1],lw=.35,color=COLORS[color])
            ax.broken_barh([(a,b-a) for a,b in blocks],(y-.36,.72),facecolors=COLORS[color])
            records.append([key,i,t.get('n') if j==0 else t['id'],color,json.dumps(blocks)])
            y+=1
        y+=2
    pd.DataFrame(records,columns=['track','browser_index','representative_id','colour_index','blocks']).to_csv('ED3c_tracks.csv',index=False)
    ax.set_yticks(ticks,labels)
    ax.set(xlabel='Position on SIRV5 (nt)',title='SIRV5 without annotation',ylim=(y-2,-1),xlim=(700,13800))
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
    for col,name in zip(COLORS,['Exact','Truncated / fragment','Off / wrong ends','Structural / novel junction','Truth']):
        ax.plot([],[],color=col,lw=3,label=name)
    ax.legend(ncol=5,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.1),handlelength=1)
    save(fig,'c')


def tolerance_panel(data):
    rows=[]
    for sample,lib in data.items():
        for n in TOLS:
            counts=Counter(t['k'] for c in lib['contigs'] if c['conv']
                           for t in c['models']['annotation_free'][f'FC060_N{n}'])
            rows.append((sample,n,counts[0],counts[1]))
    df=pd.DataFrame(rows,columns=['sample','tolerance','exact','wrong_ends'])
    df.to_csv('ED3e_models.csv',index=False)
    fig,ax=plt.subplots(figsize=(3,2))
    for col,color,lab in [('exact',COLORS[0],'Exact'),('wrong_ends',COLORS[2],'Wrong ends')]:
        mat=df.pivot(index='tolerance',columns='sample',values=col).loc[TOLS]
        ax.plot(mat.to_numpy(),lw=.5,color=color,alpha=.5)
        ax.plot(mat.mean(axis=1).to_numpy(),lw=1.6,marker='o',ms=3,color=color,label=lab)
    assert df.shape==(27,4) and df.query('tolerance==500').wrong_ends.sum()==28
    ax.set_xticks(range(len(TOLS)),TOLS,rotation=45)
    ax.set(xlabel='3′ end tolerance N (bp)',ylabel='FlightCollapse models',ylim=(0,64))
    ax.legend(frameon=False,loc='center right')
    save(fig,'e')


def tally(source,contigs):
    # Read-detail end coordinates use the convention of the original alignment exports.
    end3 = {t['id']:ends(t['ex'],t['st'])[1] for c in contigs if c['conv'] for t in c['truth']}
    rows=[]
    for sample in SAMPLES:
        path=source/sample/'read_fidelity'/f'{sample}.trim3p.read_detail.tsv'
        use=['contig','strand','start','end','category','best_truth']
        for t in pd.read_csv(path,sep='\t',usecols=use,chunksize=200000):
            t=t[t.contig.str.fullmatch('SIRV[1-7]')].copy()
            delta=(t.end.where(t.strand=='+',t.start)-t.best_truth.map(end3)).abs()
            t['end_within_50']=delta.le(50)
            t['sample']=sample
            rows.append(t.groupby(['sample','contig','category','end_within_50']).size())
    return pd.concat(rows).groupby(level=[0,1,2,3]).sum().rename('reads').reset_index()


def paired_panel(t):
    t=t.copy()
    t['class']=np.select([t.category.eq('exact_model_50bp'),
        ~t.category.isin(['compatible_partial_structure','exact_model_100bp_only','annotated_chain_end_discordant']),
        t.end_within_50],[0,3,1],default=2)
    by_gene=t.pivot_table(index=['sample','contig'],columns='class',values='reads',aggfunc='sum',fill_value=0)
    by_gene.columns=CLASSES
    tab=by_gene.groupby(level='sample').sum().loc[SAMPLES]
    shares=tab.div(tab.sum(axis=1),axis=0)*100
    genes=(by_gene.Exact/by_gene.sum(axis=1)*100).unstack().loc[SAMPLES]
    assert genes.shape==(4,7) and tab.sum(axis=1).tolist()==[102918,906813,137395,623610]
    assert shares.Exact.round().tolist()==[81,55,83,58]
    shares.to_csv('ED3f_library_percent.csv')
    genes.to_csv('ED3f_gene_exact_percent.csv')
    by_gene.to_csv('ED3f_counts.csv')
    fig,(ax,bx)=plt.subplots(1,2,figsize=(6,1.8),gridspec_kw={'width_ratios':[1.35,1],'wspace':.45})
    stack(ax,shares.to_numpy())
    ax.set_yticks(range(4),LABELS)
    ax.set(xlabel='Reads on spliced SIRVs (%)',title='Organoid cell libraries')
    for i,v in enumerate(shares.Exact):
        ax.text(2,i,f'{v:.0f}%',va='center',color='white')
    x=np.arange(1,8)
    for i in (0,2):
        a,b=genes.iloc[i:i+2].to_numpy()
        bx.plot([x-.12,x+.12],[a,b],lw=.55,color='.65')
        for dx,v,col,name in [(-.12,a,'#357be0','FLIGHT-seq'),(.12,b,'#e9562d','10x')]:
            bx.scatter(x+dx,v,s=10,color=col,label=name if not i else None)
    bx.set(ylim=(0,100),xlabel='SIRV gene',ylabel='Exact reads (%)',xticks=x,title='Exact reads per SIRV gene')
    bx.legend(ncol=2,frameon=False,loc='lower center')
    save(fig,'f')


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--read-root',type=Path)
    opt=arg.parse_args()
    plt.rcParams.update({'font.size':7,'axes.titlesize':9,'axes.spines.top':False,
        'axes.spines.right':False,'pdf.fonttype':42,'legend.fontsize':6})
    data=load_libraries(CONFIG)
    src=Path(CONFIG['json_dir'])
    if opt.read_root:
        table=tally(opt.read_root,data['BD144_kin']['contigs'])
        table.to_csv('organoid_read_counts.csv',index=False)
    else:
        table=pd.read_csv(src/'organoid_read_counts.csv')
    length_panel(data)
    models_panel(data,src)
    tolerance_panel(data)
    paired_panel(table)
    print('ED3a,c,e,f verified for three BD144 libraries and four organoid libraries.')
