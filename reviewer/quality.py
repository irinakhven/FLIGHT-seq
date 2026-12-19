"""Replot archived read-level summaries. The data are independent of both H5ADs."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

base = Path(__file__).resolve().parents[1]
def quality(root, out):
    sys.path[:0] = [str(base/'fig1'/d) for d in ('read_length','read_assignability')]
    import fig1d_medians_kinnex as lengths
    import fig_protocol_comparison as assignment
    df = pd.read_csv(root/'figure1/Fig1c_medians.tsv',sep='\t')
    means = lengths.plot(dict(lengths.CONFIG,OUT_DIR=str(out)),df)
    for f in out.glob('fig1d_medians_kinnex.*'):
        f.rename(out/('Fig1c_medians'+f.suffix))
    for kit in ['v1','v2']:
        print(kit,means['flight',kit]/means['10x',kit])
    tab = pd.read_csv(base/'fig1/read_assignability/fig1ef_archived_source_data.tsv',sep='\t')
    comp = tab.iloc[:,:10].copy()
    comp.columns = ['sample','group','admitted']+[k for k,_,_ in assignment.COMP]
    gc = pd.concat([tab[['sample','group']].assign(bin_idx=i,one_consistent_chain_of_multi=tab['one_isoform_left · '+b+' isoforms']) for i,b in enumerate(assignment.GCLASS)])
    assignment.CONFIG['display_names']={'BD45_FS_ctrl':'BD45'}
    assignment.style(assignment.CONFIG)
    for name,fn,source in [('Fig1e',assignment.panel_composition,comp),('Fig1f',assignment.panel_complexity,gc)]:
        fig,ax = plt.subplots(figsize=(7 if name=='Fig1e' else 5.5,4.7))
        fn(ax,source,assignment.CONFIG)
        if name=='Fig1f': ax.set_title('One compatible splice chain by gene complexity',loc='left')
        fig.savefig(out/(name+'.pdf'),bbox_inches='tight')
        plt.close(fig)
    print(gc[gc.bin_idx==4].groupby('group').one_consistent_chain_of_multi.median())

def extended(root, out):
    sys.path.insert(0,str(base/'fig1'))
    import build_suppl_fig1_v4 as qc
    qc.CFG.update(PI=str(root/'figure1/ED1'),LR=str(root/'figure1/ED2'))
    for tag,fn in [('ED1b',qc.panel_d),('ED1c_depth_UMIs_coverage',qc.panel_c),('ED2c',qc.panel_b),('ED2d',qc.panel_e)]:
        fig=plt.figure(figsize=(qc.W/72,qc.H/72))
        fn(fig)
        fig.savefig(out/(tag+'.pdf'),bbox_inches='tight',pad_inches=.08)
        plt.close(fig)
    genes = pd.read_csv(root/'figure1/ED1/SF1C_2_genes_at_5000_raw_reads.csv')
    fig,axes = plt.subplots(1,2,figsize=(6,2.4),layout='constrained')
    for ax,col,title in zip(axes,['genes_exon','genes_exonintron'],['Exonic reads','Exonic and intronic reads']):
        qc.violins(ax,genes,col,[m for m,_,_ in qc.METHODS])
        ax.set_title(title)
        ax.set_ylabel('Genes per cell at 5,000 raw reads')
        qc.thousands(ax)
    fig.savefig(out/'ED1c_genes.pdf',bbox_inches='tight')

def benchmark(root, out):
    sys.path.insert(0,str(base/'fig2/sirv_benchmark/sirv-collapse-benchmark/figures'))
    import make_pub_figures as pub
    import sirv_holdout
    sirv_holdout.run(root,out)
    src = out
    pub.CONFIG.update(bench=src/'bench.json',holdout=src/'holdout.json',out=out,
                      font='DejaVu Sans',width_15col_mm=190,width_1col_mm=115)
    plt.rcParams['savefig.bbox']='tight'
    sys.argv=sys.argv[:1]
    pub.main()
    names={'fig1_read_fidelity_by_length':'Fig2a_fidelity','fig2_leg1_full_annotation_pr':'Fig2c_full',
           'fig4_leg3_no_annotation_pr':'Fig2c_no_annotation','fig3_holdout_recovery':'Fig2e_holdout',
           'fig5_flightcollapse_configurations':'additional_caller_configurations'}
    for f in out.iterdir():
        if f.stem in names: f.rename(out/(names[f.stem]+f.suffix))

if __name__=='__main__':
    {'read-qc':quality,'extended-qc':extended,'sirv':benchmark}[sys.argv[2]](Path(sys.argv[1]),Path.cwd())
