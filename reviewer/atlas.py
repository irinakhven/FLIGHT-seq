"""Analytical redraws for Fig. 3b and ED4. Use the supplied coordinates and counts."""
import sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'pdf.fonttype':42,'font.size':8,'axes.spines.top':False,'axes.spines.right':False})
COLORS = {'Precursors':'mediumpurple','Progenitors':'darkmagenta','Cycling_cells':'mediumvioletred',
          'Rod_photoreceptors':'seagreen','Cone_photoreceptors':'tomato','Bipolar_cells':'darkorange',
          'Amacrine_cells':'gold','Horizontal_cells':'olive','Muller_glia':'royalblue','Glia':'teal',
          'RPE_cells':'saddlebrown','Vascular':'slategray','RGC-like':'black','Unresolved':'silver'}

def scatter(ax,xy,labels,palette,title):
    ax.scatter(*xy.T,c=[palette[x] for x in labels],s=.36,linewidths=0,rasterized=True)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title(title,loc='left',size=10,weight='bold')

def key(palette):
    return [Line2D([],[],marker='o',ms=5,color=c,ls='',label=str(k).replace('_',' ')) for k,c in palette.items()]

def atlas(root):
    with h5py.File(root/'atlases/all19/all19_final_atlas.h5ad') as h:
        obs = read_elem(h['obs'])
        u = h['obsm/X_umap_unintegrated'][:]
        y = h['obsm/X_umap_integrated'][:]
        np.testing.assert_array_equal(y,h['obsm/X_umap_release'][:])
    gene = pd.read_csv(root/'figure3/panel_data/gene_umap.csv.gz',index_col=0)
    assert len(gene)==len(obs)==51923 and gene.index.is_unique
    fig,axs=plt.subplots(1,2,figsize=(7.1,4.2))
    scatter(axs[0],gene.loc[obs.index].values,obs.cell_type,COLORS,'b   Gene-based UMAP')
    scatter(axs[1],y,obs.cell_type,COLORS,'Splice-chain UMAP')
    fig.legend(handles=key(COLORS),loc='lower center',ncol=4,frameon=False,handletextpad=.1,columnspacing=.8)
    fig.subplots_adjust(bottom=.24,top=.93,wspace=.04,left=.02,right=.98)
    fig.savefig('Fig3b_embeddings.pdf',bbox_inches='tight',dpi=350)
    design = pd.read_csv(root/'atlases/all19/sample_design.tsv',sep='\t',index_col=0)
    group = obs['sample'].astype(str).map(design.organoid_batch).where(lambda s:s.str.startswith('LU-'),'External')
    week = obs.week.astype(int)
    wp = dict(zip(sorted(week.unique()),plt.cm.viridis(np.linspace(.04,.93,week.nunique()))))
    bp = dict(zip(sorted(group.unique()),plt.cm.tab10(np.linspace(0,1,group.nunique()))))
    fig,axes = plt.subplots(2,2,figsize=(8,6.1))
    for k,(xy,values,palette) in enumerate([(u,week,wp),(y,week,wp),(u,group,bp),(y,group,bp)]):
        scatter(axes.flat[k],xy,values,palette,'cdef'[k]+'   '+('Unintegrated' if k%2==0 else 'Harmony'))
    for i,(pal,title) in enumerate([(wp,'Week'),(bp,'Organoid batch')]):
        axes[i,1].legend(handles=key(pal),title=title,loc='center left',bbox_to_anchor=(1,.5),frameon=False)
    fig.subplots_adjust(left=.01,right=.77,bottom=.02,top=.95,hspace=.22,wspace=.04)
    fig.savefig('ED4c-f_embeddings.pdf',bbox_inches='tight',dpi=350)
    qc = obs.groupby('sample',observed=True).agg(cells=('week','size'),median_umis=('total_counts_raw','median'),
                                              median_chains=('n_isoforms_raw','median')).loc[design.index]
    assert qc.cells.sum()==51923
    qc.to_csv('ED4g_library_qc.tsv',sep='\t')
    fig,axs = plt.subplots(1,3,figsize=(6,4.5),sharey=True,layout='constrained')
    col = design.stage.map(dict(early='#9ecae1',intermediate='#3182bd',adult='#08306b'))
    for ax,k,label in zip(axs,qc,['Cells (k)','Median UMIs (k)','Median chains (k)']):
        ax.barh(qc.index,qc[k]/1000,color=col)
        ax.set_xlabel(label)
    axs[0].invert_yaxis()
    axs[0].set_title('g   Library QC',loc='left',weight='bold')
    axs[1].set_title('Early / intermediate / late',fontsize=8)
    fig.savefig('ED4g_library_qc.pdf',bbox_inches='tight')

def catalogue(root):
    d = root/'figure3/ED4m'
    verdict = pd.read_csv(d/'merge_verdicts.tsv.gz',sep='\t',index_col=0)
    counts = pd.read_csv(d/'presence.tsv.gz',sep='\t',index_col='model_id',
        usecols=['model_id','keep','total_umi','pass_early','pass_intermediate','pass_adult'])
    keep = counts.keep==1
    assert set(counts.index[keep])==set(verdict.index) and verdict.index.is_unique
    end = pd.read_csv(d/'end_decision_totals.tsv',sep='\t')
    assert (end.loc[end.decision=='keep','models'].sum()==len(counts))
    vc = verdict.verdict.value_counts()
    n = [end.models.sum(),len(counts),int(keep.sum()),len(verdict)-vc['redundant_with_gencode']]
    assert n==[630877,315363,169869,138317]
    share = end.loc[end.decision=='keep','molecules'].sum()/end.molecules.sum()
    print('Models:',n,'molecule retention:',share,'pass all stages:',int(counts.filter(like='pass_').all(axis=1).sum()),
          'UMI fraction removed at stage filter:',counts.total_umi[~keep].sum()/counts.total_umi.sum())
    print(vc)
    labels = ['Pooled models','3′-end filter','Stage filter','After GENCODE overlap']
    pd.DataFrame({'stage':labels,'models':n}).to_csv('ED4a_funnel.tsv',sep='\t',index=False)
    fig,axs=plt.subplots(2,1,figsize=(6,5.1),layout='constrained')
    ax=axs[0]
    ax.barh(range(3),n[:3],color='#4d4d4d',height=.6)
    left=0
    for cat,col in zip(['alternative_ends','novel_chain','novel_monoexon'],['#e68613','#c41d32','#835a78']):
        ax.barh(3,vc[cat],left=left,color=col,label=cat.replace('_',' '),height=.6)
        left+=vc[cat]
    for i,val in enumerate(n): ax.text(val+5500,i,f'{val:,}',va='center')
    ax.set_yticks(range(4),labels)
    ax.set_xlim(0,750000)
    ax.invert_yaxis()
    ax.set_title('a   Catalogue construction',loc='left',weight='bold')
    ax.legend(loc='lower right',frameon=False,fontsize=7)
    ax.set_xlabel('Transcript models')
    cat = ['NIC','monoexon_internal','monoexon_intergenic','NNC','end3_novel','end5_novel','IR','FSM']
    q = end.pivot(index='category',columns='decision',values='molecules').loc[cat]
    tot = q.sum(axis=1)
    pct = q.div(tot,axis=0)*100
    pct.assign(denominator=tot).to_csv('ED4b_molecules.tsv',sep='\t')
    ax=axs[1]
    ax.barh(range(8),pct.remove_IP,color='#e68613',label='Internal priming')
    ax.barh(range(8),pct.remove_unsupported,left=pct.remove_IP,color='#bdbdbd',label='Unsupported')
    ax.set_yticks(range(8),['NIC','Mono-exon, internal','Mono-exon, intergenic','NNC','Novel 3′ end','Novel 5′ end','Intron retention','FSM'])
    ax.invert_yaxis()
    ax.legend(loc='lower right',frameon=False)
    ax.set_title('b   3′-end filter by structural category',loc='left',weight='bold')
    ax.set_xlabel('Molecules removed (%)')
    fig.savefig('ED4ab_catalogue.pdf',bbox_inches='tight')

def assignment(root):
    a=pd.read_csv(root/'holdouts/panel_data/assignment.tsv',sep='\t',index_col=0)
    samples=pd.read_csv(root/'atlases/all19/sample_design.tsv',sep='\t')['sample']
    data=pd.DataFrame({'Exact chain':a.fsm_exact,'5′ truncated':a.ism_suffix,
                      '3′ truncated / internal rescue':a.fb_3p_trunc+a.fb_internal,
                      'Mono-exon':a.monoexon,'Unassigned':a.unassigned})
    np.testing.assert_array_equal(data.sum(axis=1),a.admitted)
    pct=100*data.div(a.admitted,axis=0)
    tab=pd.concat([pct.loc[samples].mean().to_frame('In-sample').T,pct.loc[['BD69','BD182c']]])
    rates=100-tab.Unassigned
    np.testing.assert_array_equal(rates.round(),[87,89,88])
    print(rates)
    tab.assign(assigned=rates).to_csv('ED4j_read_assignment.tsv',sep='\t')
    fig,ax=plt.subplots(figsize=(4.2,2.4))
    left=np.zeros(3)
    for k,color in zip(tab,['#1f4e9d','#6ba3d8','#cee5f3','#a6a6a6','#515151']):
        ax.barh(tab.index,tab[k],left=left,height=.6,color=color,label=k)
        left+=tab[k].to_numpy()
    for i,x in enumerate(rates): ax.text(102,i,f'{x:.0f}%',va='center')
    ax.invert_yaxis()
    ax.set_xlim(0,115)
    ax.set_xlabel('Reads (%)')
    ax.set_title('j   Reads assigned',loc='left',weight='bold')
    ax.legend(loc='upper left',bbox_to_anchor=(0,-.3),frameon=False,ncol=2,fontsize=7)
    fig.savefig('ED4j_read_assignment.pdf',bbox_inches='tight')

if __name__=='__main__':
    {'catalogue':catalogue,'atlas':atlas,'assignment':assignment}[sys.argv[2]](Path(sys.argv[1]))
