"""Recheck Fig. 3c,e,f from all19 and frozen event definitions."""
from pathlib import Path
import sys
import warnings
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse
TYPES = ['Progenitors','Precursors','Rod_photoreceptors','Cone_photoreceptors','Bipolar_cells',
         'Amacrine_cells','Horizontal_cells','Muller_glia','Glia','RPE_cells','Cycling_cells']

def groups(codes):
    i = np.flatnonzero(codes >= 0)
    return sparse.csr_matrix((np.ones(len(i),np.float32),(codes[i],i)),shape=(len(TYPES),len(codes)))

def run(root, out):
    src = root/'figure3/panel_data'
    with h5py.File(root/'atlases/all19/all19_final_atlas.h5ad') as f:
        obs = read_elem(f['obs'])
        var = read_elem(f['var'])
        x = read_elem(f['layers/counts']).astype(np.float32)
    lib = obs.total_counts_retained.to_numpy(np.float32)
    names = var.associated_gene.astype(str).to_numpy()
    genes, ix = np.unique(names, return_inverse=True)
    g = x @ sparse.csr_matrix((np.ones(len(ix),np.float32),(np.arange(len(ix)),ix)))
    code = pd.Index(TYPES).get_indexer(obs.cell_type)
    M = groups(code)
    n = M.sum(1).A
    def stats(A):
        z = A.multiply((1e4/lib)[:,None]).tocsr()
        means = (M @ z).toarray()/n
        best = means.max(0)
        tau = (1-np.divide(means,best,out=np.zeros_like(means),where=best>0)).sum(0)/(len(n)-1)
        pct = (M @ (A>0)).toarray()/n
        return means, tau, pct, (M @ A).toarray()
    mi, ti, pi, si = stats(x)
    mg, tg, pg, sg = stats(g)
    top = mi.argmax(0)
    den = sg[:,ix]
    use = np.divide(si,den,out=np.full_like(si,np.nan),where=den>=50)
    k = (top,np.arange(x.shape[1]))
    delta = ti-tg[ix]
    use_top = use[k].copy()
    use[k] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        du = use_top-np.nanmedian(use,axis=0)
    eligible = ((pi[k]>=.25)&(pg[top,ix]>=.3)&(delta>=.25)&(du>=.25)&(tg[ix]<.6)
                & ~pd.Index(names).str.startswith('novel'))
    # Compute consistency only for candidates that passed every other gate.
    j = np.flatnonzero(eligible)
    log = x[:,j].multiply((1e4/lib)[:,None]).tocsr()
    np.log1p(log.data,out=log.data)
    wins = np.zeros(len(j)); tested = np.zeros(len(j))
    for sample in sorted(obs['sample'].unique()):
        ok = (obs['sample'].to_numpy()==sample)&(code>=0)
        B = groups(code[ok])
        totals = (B @ log[ok]).toarray()
        sizes = B.sum(1).A.ravel()
        z = sizes[top[j]]
        other = sizes.sum()-z
        a = totals[top[j],np.arange(len(j))]
        test = (z>=10)&(other>=10)
        wins += test & (a/z.clip(1) > (totals.sum(0)-a)/other.clip(1))
        tested += test
    consistency = wins/tested.clip(1)
    tab = pd.DataFrame(dict(chain=var.index[j],gene=names[j],group=np.array(TYPES)[top[j]],tau_iso=ti[j],
                            tau_gene=tg[ix[j]],cons=consistency,d_tau=delta[j],d_usage=du[j]))
    tab = tab[tab.cons>=.8].set_index('chain').sort_index()
    tab.to_csv(out/'Fig3c_screen.csv')
    ref = pd.read_csv(src/'D_all_passing_isoform_markers_celltype.csv',index_col='chain').sort_index()
    pd.testing.assert_frame_equal(tab,ref[tab.columns],check_dtype=False,rtol=2e-5,atol=2e-6)
    shown = pd.read_csv(src/'D_isoform_markers.csv',index_col='chain')
    pick = var.index.get_indexer(shown.index)
    np.testing.assert_allclose(tab.loc[shown.index,['tau_iso','tau_gene']],shown[['tau_iso','tau_gene']],atol=2e-6)
    for t,ct in enumerate(TYPES[:-1]):
        np.testing.assert_allclose(mi[t,pick],shown['iso_lin:'+ct],rtol=2e-5)
        np.testing.assert_allclose(mg[t,ix[pick]],shown['gene_lin:'+ct],rtol=2e-5)
    print(f'Fig. 3c: {len(tab)} markers in {tab.gene.nunique()} genes, {len(shown)} displayed, minimum Δτ {delta[pick].min():.4f}',flush=True)
    mini = pd.read_csv(src/'V3_miniature_cells.csv.gz',index_col=0).loc[obs.index]
    def total(ids):
        cols = var.index.get_indexer(ids)
        if (cols<0).any(): raise ValueError(f'Absent chains: {np.array(ids)[cols<0]}')
        return x[:,cols].sum(1).A1
    def gene(name):
        return g[:,pd.Index(genes).get_loc(name)].toarray().ravel()
    def check_norm(values, expected):
        np.testing.assert_allclose(np.log1p(values/lib*1e4), expected, atol=1e-6)
    for label,chain in [('CLTA_201','SC_CLTA_b4aa538e48ee96'),('CLTA_203','SC_CLTA_afa9cd82227210'),
                        ('CD47_NNC','SC_CD47_1049221edac68a')]:
        check_norm(total([chain]),mini[label])
    check_norm(gene('CD47'),mini.CD47_gene)
    bsg = pd.read_csv(src/'E_bsg_cells.csv.gz',index_col=0).loc[obs.index]
    np.testing.assert_array_equal(gene('BSG'),bsg.gene_umi)
    check_norm(gene('BSG'),bsg.gene_logcp10k)
    usage = pd.read_csv(src/'E_bsg_usage_celltype.csv',index_col=0)
    for suffix,chain in [('203','083fbf79a25779'),('201','d968ec487f883d'),('218','0ba84b8f9c15e4'),
                         ('225','c35f057a1848d5'),('215','cf21b79edf6ad4')]:
        v = total(['SC_BSG_'+chain])
        check_norm(v,bsg['BSG-'+suffix+'_logcp10k'])
        np.testing.assert_allclose((M@v)[:10]/(M@gene('BSG'))[:10],usage.loc[TYPES[:10],'BSG-'+suffix],atol=1e-6)
    refs = pd.read_csv(src/'F_SE_events.csv',index_col='event_id')
    types = [k.split(':')[1] for k in refs if k.startswith('psi:')]
    rows = []
    for arm in pd.read_csv(src/'cassette_arms.tsv',sep='\t').itertuples():
        i = total(arm.inclusion_chains.split(','))
        e = total(arm.exclusion_chains.split(','))
        psi = np.where(i+e>=2,i/np.maximum(i+e,1),np.nan)
        if arm.gene=='BSG':
            np.testing.assert_array_equal(i,bsg.inc_umi)
            np.testing.assert_array_equal(e,bsg.exc_umi)
            np.testing.assert_allclose(psi,bsg.psi,atol=1e-6)
            groups_bsg = pd.DataFrame(dict(inc=i, informative=i+e, gene_umi=gene('BSG'),
                                          sample=obs['sample'],cell_type=obs.cell_type))
            totals = groups_bsg.groupby(['sample','cell_type'],observed=True).agg(
                inc=('inc','sum'),n=('informative','sum'),gene_umi=('gene_umi','sum'),n_cells=('inc','size'))
            types_bsg = ['Precursors','Rod_photoreceptors','Cone_photoreceptors',
                         'Muller_glia','Amacrine_cells','Bipolar_cells']
            totals = totals.loc[(totals.gene_umi>=20)&(totals.n_cells>=20)&
                                totals.index.get_level_values(1).isin(types_bsg)].copy()
            totals['psi'] = totals.inc/totals.n
            expected = pd.read_csv(src/'E_bsg_by_library.csv',index_col=['sample','cell_type'])
            assert set(totals.index)==set(expected.index)
            for column in ('n_cells','gene_umi','psi'):
                np.testing.assert_allclose(totals.loc[expected.index,column],expected[column],atol=1e-6)
            totals.to_csv(out/'Fig3e_BSG_by_library.csv')
            print(f'Fig. 3e: {len(totals)} library-by-type points checked.')
            print(f'Fig. 3e: {np.isfinite(psi).sum()} informative BSG cells',flush=True)
            continue
        if arm.gene in ('DYNC1I2','CHCHD3'):
            np.testing.assert_allclose(psi,mini[arm.gene+'_psi'],atol=1e-6)
        df = pd.DataFrame(dict(i=i,n=i+e,sample=obs['sample'],ct=obs.analysis_cell_type))
        sums = df[df['sample']!='BD180c_ribodepleted'].groupby(['sample','ct'],observed=True)[['i','n']].sum()
        mat = (sums.i/sums.n).where(sums.n>=20).unstack().reindex(columns=types)
        row = refs.loc[arm.event_id]
        for ct in types:
            assert mat[ct].count()==row['nlib:'+ct], (arm.gene,ct,mat[ct].count(),row['nlib:'+ct])
            median = mat[ct].median() if mat[ct].count()>=4 else np.nan
            np.testing.assert_allclose(median,row['psi:'+ct],atol=1e-6,equal_nan=True)
        other = mat.drop(columns=row.target)
        diff = (mat[row.target]-other.mean(axis=1)).where(other.count(axis=1)>=3).dropna()
        np.testing.assert_allclose(diff.median(),row.dpsi,atol=1e-6)
        rows.append([arm.gene,row.target,len(diff),diff.median()])
    pd.DataFrame(rows,columns=['gene','target','libraries','dpsi']).to_csv(out/'Fig3f_paired.csv',index=False)
    print(f'Fig. 3f: {len(rows)} selected events across {len(types)} types and both example PSI maps.')
if __name__=='__main__':
    run(Path(sys.argv[1]),Path.cwd())
