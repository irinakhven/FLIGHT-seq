"""
FLIGHT-seq Fig. 6 (spatial) and its Extended Data figure, one function per panel.

Main figure (Fig6_spatial_main.pdf)
  a  panel_main_a_schematic     experimental workflow schematic
  b  panel_main_b_populations   BD114 section coloured by neuronal populations + Bergmann glia; BD113 FLIGHT-seq UMAP
  c  panel_main_c_ntrk2         Ntrk2 TrkB-FL / TrkB-T1 structures and measured strict usage per BD113 Leiden cluster
  d  panel_main_d_merfish       atlas-projected TrkB-FL / TrkB-T1 on two MERFISH sections

Extended Data figure (ED_spatial_Fig6_support.pdf)
  a  panel_ed_a_positions       reviewed positions vs direct tag calls; positions per nucleus
  b  panel_ed_b_recovery        nuclei in matrix -> single position -> placed and passing QC
  c  panel_ed_c_validation      held-out log loss: pooled usage vs cell-type model
  d  panel_ed_d_myl6            BD114 usage screen, Myl6 maps, strict cerebellum close-up, Myl6 structures
  e  panel_ed_closeup(... Psap) cerebellum close-up for Psap with structures
  f  panel_ed_closeup(... App)  cerebellum close-up for App with structures

Also writes cerebellum_celltype_chain_screen.csv (the strict-matrix screen that picked Psap).

Run:  python fig6_spatial_figures.py            (paths in CONFIG)
Needs: numpy, pandas, scipy, matplotlib.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[1]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os, json
import numpy as np, pandas as pd, scipy.io
from scipy.ndimage import gaussian_filter
from scipy.stats import chi2_contingency, false_discovery_control
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle, Polygon, Ellipse

# =====================================================================================
# CONFIG
# =====================================================================================
CONFIG = dict(
    # analysis outputs folder (BD113_results, BD113_BD114_native_results, BD114_spatial_isoform_usage_screen, ...)
    OUTPUTS_DIR=f'{_FLIGHTSEQ_DATA}/spatial/processed',
    # Allen-transferred annotations (atlas_labels.csv)
    ANNOT_DIR=f'{_FLIGHTSEQ_DATA}/spatial/source_tables',
    # strict hybrid splice-chain matrix (FSM + ISM + contiguous partial rescue)
    MATRIX_DIR=f'{_FLIGHTSEQ_DATA}/spatial/BD113_hybrid_fsm_ism_partial',
    MATRIX_PREFIX='BD113_hybrid_fsm_ism_partial_',
    OUT_DIR='./Fig6_spatial',
    MAIN_PDF='Fig6_spatial_main.pdf',
    ED_PDF='ED_spatial_Fig6_support.pdf',
    # chains
    NTRK2_FL='SC_Ntrk2_b8426c0dfd831a', NTRK2_T1='SC_Ntrk2_0b0994ee8a1a30',
    MYL6_C1='SC_Myl6_156c1d6f5507c6', MYL6_C2='SC_Myl6_85ef85e9b2e953',          # Myl6-201 / Myl6-206 (+45-nt exon)
    PSAP_C1='SC_Psap_14478b4dcaea52', PSAP_C2='SC_Psap_fdc1f31e16444b',          # Psap-201 / Psap-204 (+9-nt exon)
    APP_C1='SC_App_b3e13e3c76fd9e',  APP_C2='SC_App_dd4af92c542ec4',             # App-201 APP695 / App-202 APP751 (+168-nt KPI)
    MERFISH_SECTIONS=['Zhuang-ABCA-3.011', 'Zhuang-ABCA-3.015'],
    MERFISH_VMAX=0.7,
    MIN_NUCLEI_PROFILE=5,          # BD113 nuclei per Allen subclass (else Allen class) for BD113 -> BD114 transfer
    SCREEN_MIN_GC_UMIS=40, SCREEN_MIN_GROUP_UMIS=15, SCREEN_MIN_CHAIN_UMIS=10,
    SEED=0,
)

# Ensembl (GRCm39) exons of the transcripts matched by the Psap and App chains (full-splice matches); 1-based inclusive
ENSEMBL_EXONS = {
 "Psap": {"strand": 1, "tx": {
   "ENSMUST00000105465": [[60113444,60113604],[60127421,60127554],[60128285,60128359],[60129129,60129254],[60130313,60130510],[60130745,60130888],[60131726,60131782],[60134877,60135008],[60135243,60135338],[60135558,60135837],[60135927,60136084],[60136317,60136397],[60136553,60136660],[60137473,60138373]],
   "ENSMUST00000179238": [[60113444,60113604],[60127421,60127554],[60128285,60128359],[60129129,60129254],[60130313,60130510],[60130745,60130888],[60131726,60131782],[60133317,60133325],[60134877,60135008],[60135243,60135338],[60135558,60135837],[60135927,60136084],[60136317,60136397],[60136553,60136660],[60137473,60138376]]}},
 "App": {"strand": -1, "tx": {
   "ENSMUST00000005406": [[84746573,84752320],[84759610,84759756],[84762558,84762658],[84768296,84768349],[84774952,84775173],[84810515,84810614],[84812120,84812248],[84821741,84821899],[84822311,84822385],[84827120,84827253],[84853212,84853414],[84876728,84876921],[84879664,84879776],[84900094,84900223],[84917418,84917585],[84970390,84971126]],
   "ENSMUST00000226232": [[84746573,84752320],[84759610,84759756],[84762558,84762658],[84768296,84768349],[84774952,84775173],[84810515,84810614],[84812120,84812248],[84821741,84821899],[84822311,84822385],[84827120,84827253],[84840464,84840631],[84853212,84853414],[84876728,84876921],[84879664,84879776],[84900094,84900223],[84917418,84917585],[84970390,84971126]]}},
}
PSAP_ALT_EXON = (60133317, 60133325); APP_ALT_EXON = (84840464, 84840631); MYL6_ALT_EXON = (128327589, 128327633)

# =====================================================================================
# Style and shared constants
# =====================================================================================
STYLE = {'axes.labelsize': 8.0, 'axes.linewidth': 0.6, 'axes.spines.right': False, 'axes.spines.top': False,
         'axes.titlelocation': 'left', 'axes.titlesize': 8.0, 'font.family': ['sans-serif'], 'font.size': 8.0,
         'legend.fontsize': 7.0, 'legend.frameon': False, 'patch.linewidth': 0.6, 'pdf.fonttype': 42, 'ps.fonttype': 42,
         'savefig.bbox': 'tight', 'savefig.dpi': 400.0, 'xtick.labelsize': 7.0, 'xtick.major.size': 3.0,
         'xtick.major.width': 0.6, 'ytick.labelsize': 7.0, 'ytick.major.size': 3.0, 'ytick.major.width': 0.6}
MM = 1/25.4; META = '#6b6b6b'
CFL = '#2c6db5'; CT1 = '#c0392b'; COTH = '#cfcfcf'          # Ntrk2 chains
CC1 = '#1469b6'; CC2 = '#d65322'                             # chain 1 / chain 2 in close-ups and structures
BG = '#e2e2e2'
CLN = {0:'Excitatory (c0)',2:'Inhibitory (c2)',5:'Excitatory (c5)',6:'Striatal MSN (c6)',8:'OPCs (c8)',11:'Cb granule (c11)',12:'Inhibitory (c12)',
       14:'Astrocytes (c14)',13:'Oligodendro. (c13)',1:'Excitatory DG (c1)',9:'Oligodendro. (c9)',7:'Endothelial (c7)',10:'Microglia (c10)'}
# Fig. 6b populations: family -> (population, legend label, colour)
FAM = [('Cortex and hippocampus, excitatory',[('Cortex layer 2/3','L2/3','#9fd0f5'),('Cortex layer 4/5 (Scnn1a)','L4/5 (Scnn1a)','#5aaee8'),('Cortex layer 5','L5','#1f78c8'),
         ('Cortex layer 5 near-projecting and 6b','L5 NP / L6b','#0b3d91'),('Cortex layer 6','L6','#6a7fe0'),('Subiculum and retrohippocampal cortex','Subiculum','#a9b4f0'),
         ('Hippocampus CA pyramidal cells','CA pyramidal','#103f6e'),('Dentate gyrus granule cells','DG granule','#27b2dc')]),
       ('Telencephalic GABAergic',[('Striatal medium spiny neurons','Striatal MSN','#f28c38'),('Cortical and hippocampal interneurons','Ctx/Hip interneurons','#c9471a'),('Lateral septum neurons','Lateral septum','#f9c08a')]),
       ('Thalamus, midbrain, hindbrain glut.',[('Hypothalamus, midbrain and hindbrain, glutamatergic','HY/MB/HB glut.','#62c9a6'),('Thalamus','Thalamus','#0f8a6e'),
         ('Midbrain colliculus, glutamatergic','MB colliculus glut.','#a3dd8a'),('Thalamic nucleus (Foxp2, Cbln4)','Th. nucleus (Foxp2)','#0a4f42')]),
       ('Subcortical inhibitory and modulatory',[('Hypothalamus, midbrain and hindbrain, GABAergic','HY/MB/HB GABA','#f2c230'),('Hindbrain neurons (glycinergic)','HB glycinergic','#c88516'),
         ('Cholinergic motor neurons','Cholinergic motor','#7a4a10'),('Dopaminergic neurons','Dopaminergic','#f7e48a'),('Midbrain GABAergic (Gata3, Tal1)','MB GABA (Gata3)','#9c8a12')]),
       ('Cerebellum',[('Cerebellar granule cells','Granule cells','#f28dc0'),('Cerebellar molecular-layer interneurons','MLIs','#c2187a'),('Purkinje cells','Purkinje cells','#5e0a40'),('Bergmann glia','Bergmann glia','#8e6cd9')])]
POPC = {p: c for _, L in FAM for p, _, c in L}
# cerebellar cell types (Allen subclasses) for close-ups
CBT = {'CB Granule Glut':'Granule cells','CBX Purkinje Gaba':'Purkinje cells','CBX MLI Megf11 Gaba':'MLIs','CBX MLI Cdh22 Gaba':'MLIs','Bergmann NN':'Bergmann glia',
       'CBX Golgi Gly-Gaba':'Golgi/PLI','CB PLI Gly-Gaba':'Golgi/PLI','Oligo NN':'Oligodendrocytes','OPC NN':'Oligodendrocytes'}
CTC = {'Granule cells':'#e0559f','MLIs':'#7a1047','Purkinje cells':'#f0a020','Golgi/PLI':'#2f7fc1','Bergmann glia':'#7b3fbf','Oligodendrocytes':'#4daf4a','Other':'#d4d4d4'}
CTSUB = {'Granule cells':['314 CB Granule Glut'],'MLIs':['311 CBX MLI Megf11 Gaba','312 CBX MLI Cdh22 Gaba'],'Golgi/PLI':['310 CBX Golgi Gly-Gaba','309 CB PLI Gly-Gaba'],
         'Bergmann glia':['316 Bergmann NN'],'Purkinje cells':['313 CBX Purkinje Gaba'],'Oligodendrocytes':['327 Oligo NN']}
# groups for the strict cerebellum screen
SCREEN_GROUPS = {'GC':['314 CB Granule Glut'],
                 'ML':['311 CBX MLI Megf11 Gaba','312 CBX MLI Cdh22 Gaba','313 CBX Purkinje Gaba','310 CBX Golgi Gly-Gaba','309 CB PLI Gly-Gaba','316 Bergmann NN'],
                 'WM':['327 Oligo NN']}

# =====================================================================================
# Data loading
# =====================================================================================
def load_inputs(cfg):
    O = cfg['OUTPUTS_DIR'] + '/'; D = {}
    rd = lambda p, **k: pd.read_csv(O + p, sep='\t', **k)
    # BD113 nuclei, labels, QC, coordinates, FLIGHT-seq UMAP
    D['nu'] = rd('BD113_results/tables/04_nuclei_labels_qc_coordinates.tsv')
    D['cnt'] = rd('Figure_6/source_data/01_nucleus_and_spatial_match_counts.tsv').set_index('stage').nuclei
    D['ba'] = rd('Figure_6/source_data/02_barcode_match_audit.tsv.gz')
    # Ntrk2 chain exons and measured strict usage per Leiden cluster
    ex = rd('Figure_6/source_data/12_chain_exons.tsv')
    D['E'] = {c: sorted(map(tuple, ex[ex.chain_id == c][['start0','end_exclusive']].values.tolist())) for c in [cfg['NTRK2_FL'], cfg['NTRK2_T1']]}
    f5 = rd('Figure_6/source_data/05_measured_usage_by_source_cluster.tsv')
    us = f5[(f5['mode'] == 'Strict') & (f5.gene == 'Ntrk2')].copy()
    us['fl'] = us.chain1_UMIs/us.gene_UMIs; us['t1'] = us.chain2_UMIs/us.gene_UMIs; us['ot'] = us.other_UMIs/us.gene_UMIs
    D['ub'] = us[us.gene_UMIs >= 10].sort_values('t1')
    # MERFISH atlas projection
    T = 'BD113_cell_type_atlas_results/tables/'
    D['mb'] = rd(T + '09_MERFISH_native_bin_projections.tsv.gz')
    D['covd'] = rd(T + '08_MERFISH_native_sections_coverage.tsv').set_index('section')
    # held-out benchmark
    D['bench'] = rd('BD113_MERFISH_results/tables/06_BD113_heldout_chain_fraction_benchmark.tsv')
    # BD114 nuclei (display core) + Allen labels
    al = pd.read_csv(cfg['ANNOT_DIR'] + '/atlas_labels.csv', index_col=0); D['al'] = al
    ml = rd('BD113_BD114_native_results/tables/07_BD114_mapped_cluster_labels.tsv')
    D['b'] = ml[ml.display_core].set_index('Unnamed: 0').join(al)
    nb = D['nu'].set_index('nucleus_id').join(al, rsuffix='_al')
    D['nq'] = nb[nb.qc_pass].copy()
    # BD114 usage screen (Myl6)
    S = 'BD114_spatial_isoform_usage_screen/tables/'
    cn = rd(S + '12_candidate_nucleus_projections.tsv.gz'); D['my'] = cn[cn.gene == 'Myl6']
    gex = rd(S + '08_plotted_GTF_exons.tsv')
    D['MYE'] = {c: sorted([(int(a)+1, int(b_)) for a, b_ in gex[gex.chain_id == c][['start0','end_exclusive']].values], reverse=True)
                for c in [cfg['MYL6_C1'], cfg['MYL6_C2']]}          # chain GTF starts are 0-based -> 1-based
    # strict chain matrix (chains x nuclei)
    M = cfg['MATRIX_DIR'] + '/' + cfg['MATRIX_PREFIX']
    X = scipy.io.mmread(M + 'umi_corrected_isoform_matrix.mtx').tocsr()
    cells = pd.read_csv(M + 'cells.txt', header=None)[0].tolist(); isos = pd.read_csv(M + 'isoforms.txt', header=None)[0].tolist()
    im = pd.read_csv(M + 'isoform_metadata.txt', sep='\t', usecols=['transcript_id','associated_gene','gene_id','exons','structural_category','associated_transcript'])
    D['im'] = im.set_index('transcript_id').loc[isos].reset_index(); D['isos'] = isos
    D['Xc'] = X.T.tocsr()                                                     # nuclei x chains
    D['ci'] = {('BD113_' + c.replace('-', '')): i for i, c in enumerate(cells)}
    D['tot'] = np.asarray(D['Xc'].sum(1)).ravel()                             # all UMIs per nucleus
    D['qn'] = D['nu'][D['nu'].qc_pass].set_index('nucleus_id').drop(columns=['atlas_subclass']).join(al[['atlas_subclass']])
    return D

def derive_cerebellum(cfg, D):
    """Cerebellum box on BD114, BD113 nuclei inside it, and strict per-nucleus counts for the close-up genes."""
    b = D['b']; cb = b[b.in_cerebellum]
    D['box_lim'] = (cb.x.min()-0.1, cb.x.max()+0.1, cb.y.min()-0.1, cb.y.max()+0.1)
    x0, x1, y0, y1 = D['box_lim']
    box = b[b.x.between(x0, x1) & b.y.between(y0, y1)].copy()
    box['ct'] = box.atlas_subclass.str[4:].map(CBT).fillna('Other'); D['box'] = box
    nu = D['nu']; m13 = nu[nu.qc_pass & nu.placed & nu.x.between(x0, x1) & nu.y.between(y0, y1)].set_index('nucleus_id')[['x','y']]
    D['m13'] = m13
    qrows = [D['ci'][n] for n in D['qn'].index]; Y = D['Xc'][qrows]; um = D['tot'][qrows]
    def gene_chains(gene): return [k for k, a in enumerate(D['im'].associated_gene) if a == gene and D['isos'][k].startswith('SC_')]
    def counts(c1, c2, gene):
        pp = pd.DataFrame({'p1': Y[:, D['isos'].index(c1)].toarray().ravel(), 'p2': Y[:, D['isos'].index(c2)].toarray().ravel(),
                           'pg': np.asarray(Y[:, gene_chains(gene)].sum(1)).ravel()}, index=D['qn'].index)
        pp['umis'] = um; pp = pp.join(D['al'][['atlas_class','atlas_subclass']])
        for k in ['p1','p2','pg']: pp[k + '_cp'] = pp[k]/pp.umis*1e4
        return pp
    D['pq'] = counts(cfg['PSAP_C1'], cfg['PSAP_C2'], 'Psap')
    D['pa'] = counts(cfg['APP_C1'], cfg['APP_C2'], 'App')
    D['pm'] = counts(cfg['MYL6_C1'], cfg['MYL6_C2'], 'Myl6')
    n = cfg['MIN_NUCLEI_PROFILE']
    def project(pp, prefix):
        agg = dict(n=('p1','size'), c1=('p1_cp','mean'), c2=('p2_cp','mean'), g=('pg_cp','mean'))
        s = pp.groupby('atlas_subclass').agg(**agg); k = pp.groupby('atlas_class').agg(**agg)
        s = s[s.n >= n]; k = k[k.n >= n]
        for c in ['c1','c2','g']:
            box[prefix + c] = np.where(box.atlas_subclass.isin(s.index), box.atlas_subclass.map(s[c]), box.atlas_class.map(k[c]))
    project(D['pq'], 'ps_'); project(D['pa'], 'ap_'); project(D['pm'], 'my_')
    box['my_share'] = box.my_c2/box.my_g*100
    def meas(pp):
        out = []
        for ct, ss in CTSUB.items():
            qq = pp[pp.atlas_subclass.isin(ss)]
            out.append(dict(ct=ct, n=len(qq), c1=qq.p1_cp.mean(), c2=qq.p2_cp.mean(), u1=int(qq.p1.sum()), u2=int(qq.p2.sum()), ug=int(qq.pg.sum())))
        return pd.DataFrame(out)
    D['measP'] = meas(D['pq']); D['measA'] = meas(D['pa'])
    D['m13ps'] = D['pq'].loc[m13.index].join(m13); D['m13a'] = D['pa'].loc[m13.index].join(m13)
    return D

def cerebellum_screen(cfg, D):
    """Strict-matrix screen: chain usage across granule cells (GC), molecular/Purkinje-layer cells (ML) and oligodendrocytes (WM)."""
    qn, ci, Xc, tot, im, isos = D['qn'], D['ci'], D['Xc'], D['tot'], D['im'], D['isos']
    gidx = {g: [ci[n] for n in qn.index[qn.atlas_subclass.isin(s)]] for g, s in SCREEN_GROUPS.items()}
    G = {g: np.asarray(Xc[v].sum(0)).ravel() for g, v in gidx.items()}; tots = {g: tot[v].sum() for g, v in gidx.items()}
    df = im.copy()
    for g in G: df[g] = G[g]
    df = df[np.array([i.startswith('SC_') for i in isos])]
    gs = df.groupby('associated_gene')[list(G)].transform('sum')
    for g in G: df[g+'_gene'] = gs[g]; df[g+'_share'] = df[g]/df[g+'_gene'].replace(0, np.nan)
    df = df[df.groupby('associated_gene')['transcript_id'].transform('size') >= 2]
    df['GC_cp10k'] = df.GC_gene/tots['GC']*1e4
    res = []
    for gname, d in df.groupby('associated_gene'):
        if d.GC_gene.iloc[0] < cfg['SCREEN_MIN_GC_UMIS']: continue
        okg = [g for g in G if d[g+'_gene'].iloc[0] >= cfg['SCREEN_MIN_GROUP_UMIS']]
        if len(okg) < 2: continue
        for _, r in d.iterrows():
            if r[okg].sum() < cfg['SCREEN_MIN_CHAIN_UMIS']: continue
            tab = np.array([[r[g], r[g+'_gene']-r[g]] for g in okg])
            if (tab.sum(0) == 0).any(): continue
            p = chi2_contingency(tab)[1]; sh = {g: r[g+'_share'] for g in okg}
            res.append(dict(gene=gname, chain=r.transcript_id, ref=r.associated_transcript, cat=r.structural_category, exons=r.exons, groups=''.join(okg),
                            GC_gene=r.GC_gene, ML_gene=r.ML_gene, WM_gene=r.WM_gene, GC_cp10k=r.GC_cp10k, **{g+'_sh': sh.get(g, np.nan) for g in G},
                            delta=max(sh.values())-min(sh.values()), p=p))
    R_ = pd.DataFrame(res); R_['q'] = false_discovery_control(R_.p.values, method='bh')
    return R_.sort_values('p')

# =====================================================================================
# Shared drawing helpers
# =====================================================================================
def frame(H):
    fig = plt.figure(figsize=(183*MM, H*MM))
    R = lambda x, y, w, h: [x/183, 1-(y+h)/H, w/183, h/H]          # mm from top-left -> figure fraction
    return fig, R

def map_ax(fig, rect, x, y, c, cmap, vmin, vmax, s=1.0, bg=None, marker='o'):
    ax = fig.add_axes(rect); ax.set_aspect('equal'); ax.axis('off')
    if bg is not None: ax.scatter(bg[0], bg[1], c='#e6e6e6', s=s, lw=0, marker=marker, rasterized=True)
    o = np.argsort(np.nan_to_num(c, nan=-1))
    ax.scatter(np.asarray(x)[o], np.asarray(y)[o], c=np.asarray(c)[o], s=s, lw=0, cmap=cmap, vmin=vmin, vmax=vmax, marker=marker, rasterized=True)
    return ax

def cbar(fig, rect, cmap, vmin, vmax, ticks, label=None):
    cax = fig.add_axes(rect); cb = mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=mpl.colors.Normalize(vmin, vmax), orientation='horizontal')
    cb.set_ticks(ticks); cb.outline.set_visible(False)
    if label: cb.set_label(label, fontsize=7, labelpad=1)

def raster_bins(ax, qq, qd, col, cmap, vmax, step=0.075, grey='#e3e3e3'):
    """MERFISH 75-um bins drawn as one image pixel each (no gaps between markers)."""
    x0_, y0_ = qq.x_mm.min(), qq.y_mm.min()
    ix = np.rint((qq.x_mm-x0_)/step).astype(int); iy = np.rint((qq.y_mm-y0_)/step).astype(int)
    img = np.zeros((iy.max()+1, ix.max()+1, 4)); img[iy, ix] = mpl.colors.to_rgba(grey)
    jx = np.rint((qd.x_mm-x0_)/step).astype(int); jy = np.rint((qd.y_mm-y0_)/step).astype(int)
    img[jy, jx] = mpl.colormaps[cmap](np.clip(qd[col].values/vmax, 0, 1))
    h = step/2
    ax.imshow(img, origin='upper', interpolation='nearest', extent=(x0_-h, x0_+ix.max()*step+h, -(y0_+iy.max()*step+h), -(y0_-h)))

def structure_strip(fig, R, rect, exA, exB, labA, labB, alt, alt_label, strand, colA=CC1, colB=CC2, note=True):
    """Two transcript models, 5'->3' left to right, introns compressed; the alternative exon in black. Exons 1-based inclusive."""
    segs = []
    for a_, b_ in sorted(set(exA) | set(exB)):
        if segs and a_ <= segs[-1][1]: segs[-1][1] = max(segs[-1][1], b_)
        else: segs.append([a_, b_])
    if strand == -1: segs = segs[::-1]
    SC = lambda w: max(w**0.75, 6.0); gap = 30.0
    def d(x):
        p = 0.0
        for a_, b_ in segs:
            if a_ <= x <= b_:
                f = (x-a_)/max(b_-a_, 1) if strand == 1 else (b_-x)/max(b_-a_, 1)
                return p + f*SC(b_-a_)
            p += SC(b_-a_) + gap
        return p
    tot = sum(SC(b_-a_) for a_, b_ in segs) + gap*(len(segs)-1)
    ax = fig.add_axes(R(*rect))
    for yy, (ex, col, lab) in zip([1.4, 0], [(exA, colA, labA), (exB, colB, labB)]):
        xs = [d(v) for e in ex for v in e]; ax.plot([min(xs), max(xs)], [yy, yy], color=col, lw=0.6)
        for a_, b_ in ex:
            l, r_ = sorted([d(a_), d(b_)])
            ax.add_patch(Rectangle((l, yy-0.22), max(r_-l, 2.0), 0.44, color='#111111' if (a_, b_) == tuple(alt) else col, lw=0))
        ax.text(0, yy+0.3, lab, fontsize=7, color=col, va='bottom')
    xa = (d(alt[0]) + d(alt[1]))/2
    ax.annotate(alt_label, xy=(xa, -0.25), xytext=(xa, -0.65), ha='center', va='top', fontsize=7, arrowprops=dict(arrowstyle='-', lw=0.6, color='k'))
    if note: ax.text(0, -0.95, "5′ → 3′, introns shortened", fontsize=7, color=META, ha='left', va='top')
    ax.set_xlim(-tot*0.01, tot*1.01); ax.set_ylim(-1.3, 2.2); ax.axis('off')

def letters(fig, H, spec):
    for x, y_, l in spec: fig.text(x/183, 1-y_/H, l, fontweight='bold', fontsize=9, va='top')

# =====================================================================================
# Main figure panels
# =====================================================================================
def panel_main_a_schematic(fig, R, H, D):
    b = D['b']
    # brain outline traced from BD114 nucleus positions (largest contour of a smoothed occupancy mask)
    h_, xe, ye = np.histogram2d(b.x, b.y, bins=[np.arange(-6.3, 5.3, 0.12), np.arange(-4.6, 4.1, 0.12)])
    tmp = plt.figure(); c_ = plt.contour((xe[:-1]+xe[1:])/2, (ye[:-1]+ye[1:])/2, gaussian_filter((h_ > 0).astype(float), 2.0).T, levels=[0.35]); plt.close(tmp)
    brain = max(c_.allsegs[0], key=len)
    def fit(poly, x0_, y0_, w, h):
        p = np.asarray(poly); mn = p.min(0); mx = p.max(0); s = min(w/(mx[0]-mn[0]), h/(mx[1]-mn[1]))
        q = (p-mn)*s; q[:, 1] = -q[:, 1]; return q + np.array([x0_+(w-(mx[0]-mn[0])*s)/2, y0_+h-(h-(mx[1]-mn[1])*s)/2])
    ax = fig.add_axes(R(0, 9, 43, 53)); ax.set_xlim(0, 43); ax.set_ylim(53, 0); ax.axis('off')
    rng = np.random.default_rng(3); BEAD = ['#9ecae1','#fdae6b','#a1d99b','#bcbddc','#fc9272','#fdd0a2']
    # 1 section on Trekker tile
    ax.add_patch(FancyBboxPatch((1, 1.5), 15, 9, boxstyle='round,pad=0.2,rounding_size=0.6', fc='#f2f2f2', ec='#8c8c8c', lw=0.5))
    gx_, gy_ = np.meshgrid(np.arange(2.0, 15.6, 0.75), np.arange(2.3, 10.4, 0.75))
    ax.scatter(gx_.ravel(), gy_.ravel(), s=1.6, c=rng.choice(BEAD, gx_.size), lw=0)
    ax.add_patch(Polygon(fit(brain, 2.2, 2.6, 12.6, 7.0), closed=True, fc='#e8a0b4', ec='#b5527a', lw=0.6, alpha=0.75))
    # 2 UV releases barcodes into nuclei
    ax.add_patch(Rectangle((1, 17.8), 15, 1.0, fc='#f2f2f2', ec='#8c8c8c', lw=0.4))
    for xb in np.arange(1.8, 15.6, 1.2): ax.add_patch(Circle((xb, 18.3), 0.4, fc=rng.choice(BEAD), ec='none'))
    for xc in [4.5, 11.5]:
        ax.add_patch(Ellipse((xc, 14.6), 4.6, 3.4, fc='#fbe3ea', ec='#b5527a', lw=0.5)); ax.add_patch(Circle((xc, 14.6), 1.1, fc='#c76b8f', ec='none'))
        for dx in [-1.6, -0.6, 0.6, 1.6]:
            ax.annotate('', xy=(xc+dx*0.8, 15.9), xytext=(xc+dx, 17.6), arrowprops=dict(arrowstyle='-|>,head_width=0.12,head_length=0.25', lw=0.5, color='#3182bd'))
    ax.text(3.2, 12.4, 'UV', ha='center', va='center', fontsize=7, color='#6a51a3', fontweight='bold')
    # 3 tube with tagged nuclei
    ax.add_patch(Polygon(np.array([[4,24.2],[12,24.2],[12,31.5],[8,36.5],[4,31.5]]), closed=True, fc='#ffffff', ec='#636363', lw=0.6))
    ax.add_patch(Rectangle((3.4, 23.2), 9.2, 1.2, fc='#bdbdbd', ec='#636363', lw=0.5))
    ax.add_patch(Polygon(np.array([[4.2,28.5],[11.8,28.5],[11.8,31.4],[8,36.2],[4.2,31.4]]), closed=True, fc='#deebf7', ec='none'))
    for _ in range(14):
        xx, yy = rng.uniform(5, 11), rng.uniform(29, 32.5); ax.add_patch(Circle((xx, yy), 0.45, fc='#c76b8f', ec='none'))
        ax.plot([xx+0.3, xx+0.8], [yy-0.3, yy-0.7], color=rng.choice(['#3182bd','#e6550d','#31a354']), lw=0.8, solid_capstyle='round')
    # 4 FLIGHT-seq: bead wells + long reads
    ax.add_patch(Rectangle((1, 40), 15, 4.2, fc='#f7f7f7', ec='#8c8c8c', lw=0.5))
    for xw in np.arange(2.0, 15.6, 1.4):
        ax.add_patch(Rectangle((xw-0.5, 40.6), 1.0, 3.0, fc='white', ec='#bdbdbd', lw=0.3)); ax.add_patch(Circle((xw, 42.6), 0.38, fc='#756bb1', ec='none'))
    for k, (st, ex_) in enumerate([((1.5, 15.5), [(1.5, 3.5), (5, 7), (9.5, 11), (13, 15.5)]), ((2.5, 15.5), [(2.5, 4), (5, 7), (13, 15.5)])]):
        yy = 46.5 + k*2.6; ax.plot(st, [yy, yy], color='#525252', lw=0.5)
        for a_, b_ in ex_: ax.add_patch(Rectangle((a_, yy-0.55), b_-a_, 1.1, fc=CFL if k == 0 else CT1, ec='none'))
    for y_a, y_b in [(11.3, 12.3), (19.2, 22.8), (37, 39.6)]:
        ax.annotate('', xy=(8.5, y_b), xytext=(8.5, y_a), arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.35', lw=0.7, color='#636363'))
    for y_, t in [(3.5, 'Brain section on a\nTrekker (Slide-tags) tile'), (14.8, 'UV releases spatial\nbarcodes into nuclei'),
                  (28.5, 'Tissue melted into a\ntube; tagged nuclei\nisolated'), (41.6, 'FLIGHT-seq: BD beads,\nfull-length cDNA'), (48.9, 'PacBio long reads:\nposition + isoforms')]:
        ax.text(17.5, y_, t, fontsize=7, va='center', ha='left')
    fig.text(1/183, 1-5/H, 'Experimental workflow', fontsize=8, va='top')

def panel_main_b_populations(fig, R, H, D):
    b, nq = D['b'], D['nq']
    axb = fig.add_axes(R(44, 10, 76, 52)); axb.set_aspect('equal'); axb.axis('off')
    bg = b[~b.population.isin(POPC)]; fg = b[b.population.isin(POPC)].sample(frac=1, random_state=0)
    axb.scatter(bg.x, bg.y, s=0.5, c=BG, lw=0, rasterized=True)
    axb.scatter(fg.x, fg.y, s=0.9, c=fg.population.map(POPC), lw=0, rasterized=True)
    axb.plot([-5.9, -4.9], [-4.35, -4.35], color='k', lw=1.2); axb.text(-5.4, -4.5, '1 mm', ha='center', va='top', fontsize=7)
    axu = fig.add_axes(R(131, 14, 31, 31)); axu.set_xticks([]); axu.set_yticks([])
    o = nq.sample(frac=1, random_state=0); ob = o[~o.population.isin(POPC)]; of = o[o.population.isin(POPC)]
    axu.scatter(ob.gene_umap_1, ob.gene_umap_2, s=1.0, c=BG, lw=0, rasterized=True)
    axu.scatter(of.gene_umap_1, of.gene_umap_2, s=1.5, c=of.population.map(POPC), lw=0, rasterized=True)
    axu.set_xlabel('UMAP 1', labelpad=1); axu.set_ylabel('UMAP 2', labelpad=1); axu.margins(0.04)
    fig.text(44/183, 1-5/H, 'BD114 section: neuronal populations and Bergmann glia', fontsize=8, va='top')
    fig.text(128/183, 1-5/H, 'FLIGHT-seq UMAP (BD113)', fontsize=8, va='top')
    fig.text(128/183, 1-51/H, f'{len(fg):,} of {len(b):,} BD114 and\n{len(of):,} of {len(o):,} BD113 nuclei coloured;\ngrey, other glia and unassigned', fontsize=7, va='top', color=META)
    cols = [(2, 'Cortex/hippocampus glut.', FAM[0][1][:4]), (25, None, FAM[0][1][4:]), (50, 'Telencephalic GABA', FAM[1][1]),
            (82, 'Th./MB/HB glut.', FAM[2][1]), (116, 'Subcortical inhibitory', FAM[3][1]), (152, 'Cerebellum', FAM[4][1])]
    y0 = 66
    for x, hdr, L in cols:
        if hdr: fig.text(x/183, 1-y0/H, hdr, fontsize=7, va='top', fontweight='bold')
        for k, (p, lab, c) in enumerate(L):
            yy = y0 + 4 + k*3.1
            fig.add_artist(Line2D([(x+1)/183], [1-(yy+1.2)/H], marker='o', ms=3.6, color=c, ls='', transform=fig.transFigure))
            fig.text((x+2.8)/183, 1-yy/H, lab, fontsize=7, va='top')

def panel_main_c_ntrk2(fig, R, H, D, cfg):
    E, ub, FL, T1 = D['E'], D['ub'], cfg['NTRK2_FL'], cfg['NTRK2_T1']
    segs = []
    for a, b_ in sorted(set(E[FL]) | set(E[T1])):
        if segs and a <= segs[-1][1]: segs[-1][1] = max(segs[-1][1], b_)
        else: segs.append([a, b_])
    SC = lambda w: max(w**0.7, 8); gap = 40.0
    def d(x):
        p = 0.0
        for a, b_ in segs:
            if a <= x <= b_: return p + (x-a)*SC(b_-a)/(b_-a)
            p += SC(b_-a) + gap
        return p
    tot = sum(SC(b_-a) for a, b_ in segs) + gap*(len(segs)-1)
    axs = fig.add_axes(R(3, 97, 58, 13))
    for yy, (c, col, lab) in zip([1.15, 0], [(FL, CFL, 'TrkB-FL · 18 exons, 821 aa'), (T1, CT1, 'TrkB-T1 · 12 exons, 476 aa')]):
        xs = [d(v) for e in E[c] for v in e]; axs.plot([min(xs), max(xs)], [yy, yy], color=col, lw=0.6)
        for a, b_ in E[c]: axs.add_patch(Rectangle((d(a), yy-0.2), max(d(b_)-d(a), 1.5), 0.4, color=col, lw=0))
        axs.text(0, yy+0.28, lab, fontsize=7, color=col, va='bottom')
    axs.set_xlim(-tot*0.01, tot*1.01); axs.set_ylim(-0.4, 2.0); axs.axis('off')
    fig.text(1/183, 1-90/H, 'Ntrk2: TrkB-T1 dominates in astrocytes', fontsize=8, va='top')
    axu = fig.add_axes(R(24, 117, 22, 40)); yy = np.arange(len(ub))
    axu.barh(yy, ub.fl, color=CFL, height=0.7); axu.barh(yy, ub.t1, left=ub.fl, color=CT1, height=0.7); axu.barh(yy, ub.ot, left=ub.fl+ub.t1, color=COTH, height=0.7)
    axu.set_yticks(yy); axu.set_yticklabels([CLN[c] for c in ub.leiden]); axu.set_xlim(0, 1); axu.set_xticks([0, 0.5, 1]); axu.set_xticklabels(['0','50','100'])
    axu.set_ylim(len(ub)-0.5, -1.3); axu.set_xlabel('Measured Ntrk2 UMIs (%)'); axu.tick_params(axis='y', length=0)
    for i, (n, g) in enumerate(zip(ub.gene_UMIs, ub.gene_positive)): axu.text(1.04, i, f'{n} ({g})', va='center', fontsize=7)
    axu.text(1.04, -1.0, 'UMIs (nuclei)', fontsize=7, color=META, va='center')

def panel_main_d_merfish(fig, R, H, D, cfg):
    mb, covd, vmax, FL, T1 = D['mb'], D['covd'], cfg['MERFISH_VMAX'], cfg['NTRK2_FL'], cfg['NTRK2_T1']
    for j, s in enumerate(cfg['MERFISH_SECTIONS']):
        qq = mb[mb.section == s]; qd = qq[qq.displayed]
        for i, (F, cm, lab) in enumerate([(FL, 'Blues', 'TrkB-FL'), (T1, 'Reds', 'TrkB-T1')]):
            ax = fig.add_axes(R(72+j*52, 104+i*30, 50, 28)); ax.set_aspect('equal'); ax.axis('off')
            raster_bins(ax, qq, qd, 'raw_'+F, cm, vmax)
            if j == 0: ax.text(-0.03, 0.5, lab, transform=ax.transAxes, rotation=90, ha='right', va='center', fontsize=8, color=CFL if i == 0 else CT1)
            if i == 0: ax.set_title(f'{s.replace("Zhuang-","")} · {covd.native_ml_mm[s]:.1f} mm lat.', fontsize=7, loc='center', pad=2)
    for i, cm in enumerate(['Blues', 'Reds']):
        cax = fig.add_axes(R(177, 108+i*30, 2.0, 18)); cb = mpl.colorbar.ColorbarBase(cax, cmap=cm, norm=mpl.colors.Normalize(0, vmax))
        cb.set_ticks([0, vmax/2, vmax]); cb.outline.set_visible(False)
    fig.text(170/183, 1-103/H, 'log1p\nCP10k', fontsize=7, va='bottom', ha='left')
    fig.text(70/183, 1-90/H, 'Atlas-projected, not measured: TrkB isoforms on MERFISH', fontsize=8, va='top')
    fig.text(70/183, 1-94.5/H, 'BD113 cell-type profiles × atlas cell identities; grey, <50% of cells mapped', fontsize=7, va='top', color=META)

def draw_main(cfg, D):
    H = 166; fig, R = frame(H)
    panel_main_a_schematic(fig, R, H, D)
    panel_main_b_populations(fig, R, H, D)
    panel_main_c_ntrk2(fig, R, H, D, cfg)
    panel_main_d_merfish(fig, R, H, D, cfg)
    letters(fig, H, [(1, 1, 'a'), (43, 1, 'b'), (1, 86, 'c'), (67, 86, 'd')])
    return fig

# =====================================================================================
# Extended Data panels
# =====================================================================================
def panel_ed_a_positions(fig, R, H, D):
    nu, ba = D['nu'], D['ba']; allp = nu[nu.placed]
    tag = np.where(ba.set_index('nucleus_id').loc[allp.nucleus_id].direct_FLIGHT_tag.values, 1.0, 0.0)
    ax = map_ax(fig, R(2, 10, 40, 36), allp.x, allp.y, tag, mpl.colors.ListedColormap(['#bdbdbd','#1f4e79']), 0, 1, s=1.6)
    fig.text(2/183, 1-5/H, 'Positions from two tag-calling routes', fontsize=8, va='top')
    n_both = int(tag.sum())
    ax.legend(handles=[Line2D([], [], marker='o', ls='', ms=3.5, color='#1f4e79', label=f'also a direct tag call ({n_both:,})'),
                       Line2D([], [], marker='o', ls='', ms=3.5, color='#bdbdbd', label=f'reviewed only ({len(tag)-n_both:,})')],
              loc='upper left', bbox_to_anchor=(0, 0.02), borderaxespad=0, handletextpad=0.1)
    axm = fig.add_axes(R(54, 18, 14, 20))
    mlt = [('no position', 560), ('one', 1348), ('two or more', 427)]     # from Figure_6/source_data/03_reviewed_position_multiplicity.tsv
    axm.barh(range(3), [v for _, v in mlt], color=['#d9d9d9','#1f4e79','#9a9a9a'], height=0.6); axm.set_yticks(range(3)); axm.set_yticklabels([l for l, _ in mlt]); axm.set_ylim(2.5, -0.5)
    for i, (_, v) in enumerate(mlt): axm.text(v+40, i, f'{v:,}', va='center', fontsize=7)
    axm.set_xlim(0, 1900); axm.set_xticks([0, 1000]); axm.set_xlabel('Nuclei'); axm.tick_params(axis='y', length=0)
    axm.set_title('Positions\nper nucleus', loc='left', fontsize=7)

def panel_ed_b_recovery(fig, R, H, D):
    cnt = D['cnt']; axf = fig.add_axes(R(103, 12, 18, 26))
    steps = [('FLIGHT-seq\nnuclei', cnt['FLIGHT nuclei in matrix']), ('Single spatial\nposition', cnt['Reviewed single positions']),
             ('Placed,\npassing QC', cnt['Reviewed single positions passing strict QC'])]
    y = np.arange(3); axf.barh(y, [s[1] for s in steps], color=['#9a9a9a','#5b8db8','#1f4e79'], height=0.6)
    for i, (l, v) in enumerate(steps): axf.text(v+80, i, f'{v:,}', va='center', fontsize=7)
    axf.set_yticks(y); axf.set_yticklabels([s[0] for s in steps]); axf.set_ylim(2.5, -0.5); axf.set_xlim(0, 3300); axf.set_xticks([0, 2000])
    axf.set_xlabel('Nuclei'); axf.tick_params(axis='y', length=0)
    fig.text(82/183, 1-5/H, '58% of nuclei placed', fontsize=8, va='top')
    fig.text(82/183, 1-48/H, '1,850 pass QC (3.1 M UMIs); 408 direct\ntag calls, 301 also reviewed', fontsize=7, color=META, va='top')

def panel_ed_c_validation(fig, R, H, D):
    bench = D['bench']; axv = fig.add_axes(R(152, 12, 28, 24))
    g = bench.gene.tolist(); yy = np.arange(len(g))
    axv.barh(yy-0.18, bench.pooled_log_loss_per_UMI, height=0.34, color='#bdbdbd', label='pooled usage')
    axv.barh(yy+0.18, bench.taxonomy_log_loss_per_UMI, height=0.34, color='#1f4e79', label='cell-type model')
    axv.set_yticks(yy); axv.set_yticklabels(g, fontstyle='italic'); axv.set_ylim(len(g)-0.5, -0.6); axv.set_xlabel('Held-out log loss per UMI'); axv.tick_params(axis='y', length=0)
    axv.legend(loc='upper center', bbox_to_anchor=(0.45, -0.42), frameon=False, handlelength=1, ncol=1)
    fig.text(142/183, 1-5/H, 'Cell-type model predicts\nheld-out chain choice', fontsize=8, va='top')

def panel_ed_d_myl6(fig, R, H, D, cfg, Y0=56):
    my, box = D['my'], D['box']; x0, x1, y0, y1 = D['box_lim']
    fig.text(2/183, 1-Y0/H, 'BD114 isoform-usage screen: Myl6 usage varies while total Myl6 is flat', fontsize=8, va='top')
    axs2 = fig.add_axes(R(30, Y0+9, 24, 22))
    fun = [('Genes scored', 5472), ('Pass usage screen', 197), ('Gene total P90/P10 ≤ 1.5', 48), ('Robust to strict\nassignment', 29)]   # BD114 screen run_manifest / 10_*.tsv
    axs2.barh(range(4), [v for _, v in fun], color='#1f4e79', height=0.6); axs2.set_xscale('log'); axs2.set_yticks(range(4)); axs2.set_yticklabels([l for l, _ in fun]); axs2.set_ylim(3.5, -0.5)
    for i, (_, v) in enumerate(fun): axs2.text(v*1.25, i, f'{v:,}', va='center', fontsize=7)
    axs2.set_xlim(10, 40000); axs2.set_xlabel('Genes'); axs2.tick_params(axis='y', length=0)
    for k, (val, cm, vmin, vmax, lab) in enumerate([(my.gene_CP10k, 'Greys', 0, 4, 'Myl6 total (CP10k)'), (my.chain2_share*100, 'magma_r', 0, 60, '45-nt exon chain share (%)')]):
        ax = map_ax(fig, R(64+k*44, Y0+8.5, 42, 24), my.x, my.y, val, cm, vmin, vmax, s=0.5, bg=(my.x, my.y)); ax.set_title(lab, fontsize=7)
        cbar(fig, R(71+k*44, Y0+34.5, 28, 2.0), cm, vmin, vmax, [vmin, (vmin+vmax)/2, vmax])
    axz = fig.add_axes(R(155, Y0+6, 22, 28)); axz.set_aspect('equal'); axz.axis('off'); axz.set(xlim=(x0, x1), ylim=(y0, y1))
    oz = box.sort_values('my_share', na_position='first')
    axz.scatter(oz.x, oz.y, s=0.9, c=oz.my_share, cmap='magma_r', vmin=0, vmax=60, lw=0, rasterized=True)
    axz.set_title('Cerebellum (strict)', fontsize=7, pad=2)
    pm = D['pm']; ol = pm[pm.atlas_subclass.isin(CTSUB['Oligodendrocytes'])]; gc = pm[pm.atlas_subclass.isin(CTSUB['Granule cells'])]
    fig.text(152/183, 1-(Y0+35)/H, f'45-nt chain / Myl6 UMIs:\noligodendrocytes {int(ol.p2.sum())}/{int(ol.pg.sum())}\ngranule cells {int(gc.p2.sum())}/{int(gc.pg.sum())}',
             fontsize=7, va='top', color=META)
    structure_strip(fig, R, (30, Y0+43, 118, 12), D['MYE'][cfg['MYL6_C1']], D['MYE'][cfg['MYL6_C2']],
                    'Myl6-201: skips the 45-nt exon (non-muscle C-terminus)', 'Myl6-206: includes the 45-nt exon (smooth-muscle-type C-terminus)',
                    MYL6_ALT_EXON, '45-nt exon', -1)

def panel_ed_closeup(fig, R, H, D, y0r, title, c1key, c2key, lab1, lab2, vmax1, vmax2, mm_, meas_, gene, exons, struct_labels, alt, alt_label, strand):
    """Cerebellum close-up: Allen cell types, BD113->BD114 projected chain CP10k, measured BD113 nuclei, measured bars, structures."""
    b, box = D['b'], D['box']; x0, x1, y0, y1 = D['box_lim']
    fig.text(2/183, 1-y0r/H, title, fontsize=8, va='top')
    loc = fig.add_axes(R(2, y0r+8, 22, 16)); loc.set_aspect('equal'); loc.axis('off')
    loc.scatter(b.x, b.y, s=0.05, c='#cfcfcf', lw=0, rasterized=True); loc.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fill=False, ec='k', lw=0.6))
    def cax_(xx, t):
        a = fig.add_axes(R(xx, y0r+7, 23, 33)); a.set_aspect('equal'); a.axis('off'); a.set(xlim=(x0, x1), ylim=(y0, y1)); a.set_title(t, fontsize=7, pad=2); return a
    a1 = cax_(26, 'Allen cell types')
    oo = box.sample(frac=1, random_state=0); oo = pd.concat([oo[oo.ct == 'Other'], oo[oo.ct != 'Other']])
    a1.scatter(oo.x, oo.y, s=0.9, c=oo.ct.map(CTC), lw=0, rasterized=True)
    a1.plot([x1-0.55, x1-0.05], [y0+0.02, y0+0.02], color='k', lw=1.0); a1.text(x1-0.3, y0-0.04, '0.5 mm', ha='center', va='top', fontsize=7)
    a1.legend(handles=[Line2D([], [], marker='o', ls='', ms=3.3, color=c, label=k) for k, c in CTC.items()], loc='upper left', bbox_to_anchor=(-1.16, 0.40),
              handletextpad=0.05, borderaxespad=0, labelspacing=0.15, fontsize=7)
    ocm = mpl.colors.LinearSegmentedColormap.from_list('o', ['#fbeee6', CC2, '#6b2306'])
    for k, (col, cm, vmax, lab) in enumerate([(c1key, 'Blues', vmax1, lab1), (c2key, ocm, vmax2, lab2)]):
        a = cax_(51+k*25, lab + ' (CP10k)'); oo2 = box.sort_values(col, na_position='first')
        a.scatter(oo2.x, oo2.y, s=0.9, c=oo2[col], cmap=cm, vmin=0, vmax=vmax, lw=0, rasterized=True)
        cbar(fig, R(53+k*25, y0r+41.5, 19, 1.8), cm, 0, vmax, [0, vmax/2 if vmax % 2 else vmax//2, vmax])
    a4 = cax_(101, 'Measured BD113')
    a4.scatter(box.x, box.y, s=0.5, c='#e6e6e6', lw=0, rasterized=True)
    a4.scatter(mm_.x, mm_.y, s=2.5, c='#9a9a9a', lw=0)
    p1 = mm_[mm_.p1 > 0]; a4.scatter(p1.x, p1.y, s=3+3*p1.p1.clip(upper=4), c=CC1, lw=0, alpha=0.85)
    p2 = mm_[mm_.p2 > 0]; a4.scatter(p2.x, p2.y, s=3+3*p2.p2.clip(upper=4), facecolors='none', edgecolors=CC2, lw=0.8)
    nneither = int(((mm_.p1 == 0) & (mm_.p2 == 0)).sum())
    a4.legend(handles=[Line2D([], [], marker='o', ls='', ms=3.3, color=CC1, label=f'{lab1} ({len(p1)})'), Line2D([], [], marker='o', ls='', ms=3.3, mfc='none', mec=CC2, label=f'{lab2} ({len(p2)})'),
                       Line2D([], [], marker='o', ls='', ms=2.5, color='#9a9a9a', label=f'neither ({nneither})')],
              loc='upper left', bbox_to_anchor=(0.0, -0.01), borderaxespad=0, handletextpad=0.05, labelspacing=0.15, fontsize=7)
    ab = fig.add_axes(R(149, y0r+9, 18, 28)); mt = meas_
    yy = np.arange(len(mt)); ab.barh(yy, mt.c1, color=CC1, height=0.7); ab.barh(yy, mt.c2, left=mt.c1, color=CC2, height=0.7)
    xm = np.nanmax((mt.c1+mt.c2).values)*1.15
    ab.set_yticks(yy); ab.set_yticklabels(mt.ct); ab.set_ylim(len(mt)-0.5, -1.2); ab.set_xlim(0, xm); ab.tick_params(axis='y', length=0)
    ab.set_xlabel(f'Measured {gene} (CP10k)')
    for i, (n, u1, u2) in enumerate(zip(mt.n, mt.u1, mt.u2)): ab.text(np.nan_to_num(mt.c1[i]+mt.c2[i])+xm*0.03, i, f'{u1}/{u2} ({n})', va='center', fontsize=7)
    ab.text(xm*0.03, -1.0, 'UMIs per chain (nuclei)', fontsize=7, color=META, va='center')
    k1, k2 = list(exons)
    structure_strip(fig, R, (28, y0r+50, 94, 11), exons[k1], exons[k2], struct_labels[0], struct_labels[1], alt, alt_label, strand, note=False)

def ens_exons(gene, tid):
    d = ENSEMBL_EXONS[gene]; return sorted([tuple(x) for x in d['tx'][tid]], reverse=(d['strand'] == -1))

def draw_ed(cfg, D):
    H = 241; fig, R = frame(H)
    panel_ed_a_positions(fig, R, H, D)
    panel_ed_b_recovery(fig, R, H, D)
    panel_ed_c_validation(fig, R, H, D)
    panel_ed_d_myl6(fig, R, H, D, cfg)
    panel_ed_closeup(fig, R, H, D, 114, 'Cerebellum close-up: Psap 9-nt exon is included in the granule layer, skipped in white matter',
                     'ps_c1', 'ps_c2', 'Psap-201', 'Psap-204', 8, 14, D['m13ps'], D['measP'], 'Psap',
                     {'Psap-201': ens_exons('Psap', 'ENSMUST00000105465'), 'Psap-204': ens_exons('Psap', 'ENSMUST00000179238')},
                     ('Psap-201: skips the 9-nt exon (554 aa)', 'Psap-204: includes the 9-nt exon (557 aa)'), PSAP_ALT_EXON, '9-nt exon', 1)
    panel_ed_closeup(fig, R, H, D, 177, 'Cerebellum close-up: App KPI exon (APP751) is used at a similar share in granule cells and white matter',
                     'ap_c1', 'ap_c2', 'APP695', 'APP751', 16, 8, D['m13a'], D['measA'], 'App',
                     {'App-201': ens_exons('App', 'ENSMUST00000005406'), 'App-202': ens_exons('App', 'ENSMUST00000226232')},
                     ('App-201 (APP695): skips the KPI exon', 'App-202 (APP751): includes the 168-nt KPI exon'), APP_ALT_EXON, '168-nt KPI exon', -1)
    letters(fig, H, [(0, 1, 'a'), (80, 1, 'b'), (140, 1, 'c'), (0, 52, 'd'), (0, 110, 'e'), (0, 173, 'f')])
    return fig

# =====================================================================================
def main(cfg=CONFIG):
    mpl.rcParams.update(STYLE)
    os.makedirs(cfg['OUT_DIR'], exist_ok=True)
    D = load_inputs(cfg); derive_cerebellum(cfg, D)
    cerebellum_screen(cfg, D).to_csv(os.path.join(cfg['OUT_DIR'], 'cerebellum_celltype_chain_screen.csv'), index=False)
    fig = draw_main(cfg, D); fig.savefig(os.path.join(cfg['OUT_DIR'], cfg['MAIN_PDF'])); plt.close(fig)
    fig = draw_ed(cfg, D); fig.savefig(os.path.join(cfg['OUT_DIR'], cfg['ED_PDF'])); plt.close(fig)
    return D

if __name__ == '__main__':
    main()
