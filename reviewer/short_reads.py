"""Fig. 1b and ED2a,b, starting after the short-read embedding and model fits."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox

FIG = Path(__file__).resolve().parents[1] / 'fig1'
sys.path.insert(0,str(FIG/'short_read_atlas'))


def figure1b(src):
    import make_atlas_panels as a
    from bd_retorg.config import RELEASE_SAMPLES
    cfg = dict(a.CONFIG, joint_dirs={'raw':str(src)}, dataset='raw',
               embeddings=[e for e in a.CONFIG['embeddings'] if e[0]=='uncorrected'])
    a.style(cfg)
    cells = a.load(cfg)
    assert len(cells)==246309 and cells['sample'].nunique()==132
    assert cells.index.is_unique and set(cells['sample']) == RELEASE_SAMPLES
    colors, types = a.celltype_colours(cells)
    key, x, y, label = cfg['embeddings'][0]
    umap = a.umap_panel(cells,x,y,'predicted_cell_type',colors,types,'Cell type — '+label,cfg)
    groups = [f'{name}\n{lab}' for name,lab,_ in cfg['stages']]
    cells['group']=cells.age_week_nominal.map(lambda w:a.stage_of(w,cfg))
    bars = a.stacked_bars_h(cells,groups,types,colors,cfg,cfg['bar_size_stage_h'],'','Cell type composition per stage')
    tab = pd.crosstab(cells.group,cells.predicted_cell_type).loc[groups,types]
    pd.testing.assert_frame_equal(tab,pd.read_csv(src/'composition_by_stage.csv',index_col=0),check_names=False)
    assert tab.sum(axis=1).tolist()==[34307,177391,34611]
    tab.to_csv('composition_by_stage.csv')
    tab.div(tab.sum(axis=1),axis=0).mul(100).to_csv('composition_by_stage_percent.csv')
    dot,(means,pct,genes) = a.marker_dotplot(cells,src,types,cfg)
    gene_table = pd.DataFrame(genes,columns=['cell_type','gene'])
    pd.testing.assert_frame_equal(gene_table,pd.read_csv(src/'marker_dotplot_genes.csv'))
    gene_table.to_csv('marker_dotplot_genes.csv',index=False)
    means.to_csv('marker_dotplot_mean.csv')
    pct.to_csv('marker_dotplot_pct.csv')
    for fig,name in [(umap,'umap_uncorrected'),(bars,'composition'),(dot,'markers')]:
        fig.savefig('Fig1b_'+name+'.pdf',bbox_inches='tight',dpi=cfg['raster_dpi'])
        plt.close(fig)
    print('Stage totals',tab.sum(axis=1).to_list(),'marker genes',len(genes))


def protocol(src):
    from bd_retorg import joint
    sys.path.insert(0,str(FIG/'extended_data_fig2/variance_and_protocol'))
    from mofaliana import fig1c_panel as f
    ref = pd.read_csv(src/'factor_ranking_pseudobulk.csv')
    pb = pd.read_csv(src/'pseudobulk_table.csv',index_col='sample')
    var = pd.read_csv(src/'pseudobulk_variance_ratio.csv',index_col=0).variance_ratio
    scores = pd.read_csv(src/'factor_scores.csv',index_col=0)
    assert len(pb)==len(scores)==132 and pb.index.is_unique and set(pb.index)==set(scores.index)
    assert set(pb.index) == f.C.RELEASE_SAMPLES
    for name in ('raw.csv', 'ds3000.csv'):
        ids = pd.read_csv(src/name, usecols=['sample'])['sample']
        assert ids.is_unique and set(ids)==set(pb.index)
    factors = dict(zip(ref.factor,ref.kind))
    assoc = joint.pc_factor_association(pb[var.index].to_numpy(),pb,factors,var.to_numpy(),len(var))
    rank = joint.rank_factors(assoc)
    pd.testing.assert_frame_equal(rank,ref,atol=1e-10,rtol=0)
    rank.to_csv('ED2a_ranking.csv',index=False)
    assoc.to_csv('ED2a_associations.csv',index=False)
    f.C.SAMPLES_SUMMARY = src/'raw.csv'
    f.C.STD_SAMPLES_FILE = FIG/'short_read_atlas/std_samples.txt'
    f.CFG.update(n_libraries=len(pb),summary_raw=src/'raw.csv',summary_ds=src/'ds3000.csv',
                 factor_ranking='ED2a_ranking.csv',mofa_dir=src)
    aliases = {'aCat715 (± aptamer)':'Non-commercial RT 1','aCat607':'Non-commercial RT 2'}
    f.CFG['rows'] = [(g,aliases.get(label,label),samples,loaded)
                     for g,label,samples,loaded in f.CFG['rows']]
    t = f.load_tables()
    z,w = f.shift_vectors()
    eff = f.effects(t,z,w)
    floor = f.noise_floor(t,z,w)
    summ = f.summarise(eff)
    fr,part = f.variance_tables()
    shares = (fr.share_of_captured_variance*100).round().astype(int).tolist()
    assert shares==[65,41,38,25,18,18,16,13] and len(summ)==27 and len(eff)==88
    for name,table in [('comparisons',eff),('forest',summ),('noise_floor',floor)]:
        table.to_csv('ED2b_'+name+'.csv',index=False)
    fig = f.draw(eff,summ,floor,fr,part)
    # Isolate the two components used in the 180-mm plate.
    for text in fig.texts:
        text.set_visible(False)
    Path('ED2b_notes.txt').write_text('\n'.join(f.CFG['footnotes'])+'\n')
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for name,axes in [('a',fig.axes[4:5]),('b',fig.axes[:4])]:
        for ax in fig.axes:
            ax.set_visible(ax in axes)
        bbox=Bbox.union([ax.get_tightbbox(renderer) for ax in axes])
        fig.savefig('ED2'+name+'.pdf',bbox_inches=bbox.transformed(fig.dpi_scale_trans.inverted()).padded(.055))
    plt.close(fig)
    print('132-library rerun on fixed fits. See the ED2 guide for differences from print.')
    print('PCA shares (%)',shares,'protocol rows',len(summ),'comparisons',len(eff))


if __name__=='__main__':
    data=Path(sys.argv[1])/'figure1'
    if sys.argv[2]=='figure1b':
        figure1b(data/'short_reads')
    else:
        protocol(data/'protocol')
