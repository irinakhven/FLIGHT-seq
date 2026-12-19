"""Recalculate the Fig. 4d–e and ED8d–e quantities from all19 retained counts."""
from pathlib import Path
import sys
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem

def run(root, out):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'fig4/extended_data_fig8'))
    import ed8_panels_d_e as ed
    src = root / 'figure4/ED8'
    panel = root / 'figure4/panel_data'
    pairs = pd.read_csv(src / 'candidate_pairs.tsv', sep='\t')
    regs = ed.CONFIG['regulators_counted']
    with h5py.File(root / 'atlases/all19/all19_final_atlas.h5ad') as f:
        obs = read_elem(f['obs'])
        names = read_elem(f['var']).index
        genes = np.array([ed.chain_gene(c) for c in names])
        keep = np.isin(genes, regs) | names.isin(set(pairs.inc) | set(pairs.skip))
        x = read_elem(f['layers/counts'])
        np.testing.assert_array_equal(np.asarray(x.sum(1)).ravel(), obs.total_counts_retained)
        a = pd.DataFrame(x[:,keep].toarray().astype('int64'), index=obs.index, columns=names[keep])
        del x
    # Retain exact atlas labels and sum across chains before normalising.
    cnt = obs[['sample','cell_type','total_counts_retained']].astype({'sample':str,'cell_type':str}).rename(
        columns={'total_counts_retained':'total_umis_retained'})
    for gene in regs:
        cnt[gene] = a.loc[:,genes[keep] == gene].sum(axis=1)
    frozen = pd.read_csv(src/'regulator_umis_per_cell.tsv.gz', sep='\t', index_col=0)
    pd.testing.assert_frame_equal(cnt, frozen.loc[cnt.index], check_dtype=False, check_exact=True)
    cnt.to_csv(out/'regulator_umis_per_cell.tsv.gz', sep='\t')
    # ED8d counts each directed pair once. An arm shared by several pairs contributes once per pair.
    by_type = a.groupby(cnt.cell_type).sum()
    pools = pd.DataFrame({'inc_umis':by_type[pairs.inc].sum(axis=1),
                          'skip_umis':by_type[pairs.skip].sum(axis=1)}).loc[sorted(ed.CTO)]
    pools['inclusion_index'] = pools.inc_umis/(pools.inc_umis+pools.skip_umis)
    ref = pd.read_csv(src/'microexon_inclusion_index_by_celltype.tsv',sep='\t',index_col=0)
    pd.testing.assert_frame_equal(pools, ref, check_dtype=False, atol=1e-12,rtol=0)
    pools.to_csv(out/'microexon_inclusion_index_by_celltype.tsv',sep='\t')
    # Fig. 4d and ED8e count each chain once, with inclusion taking precedence for shared roles.
    inc = sorted(set(pairs.inc))
    skip = sorted(set(pairs.skip)-set(inc))
    grp = [cnt['sample'], cnt.cell_type]
    pb = a.groupby(grp).sum()
    tab = pd.DataFrame({'inc':pb[inc].sum(axis=1),'skip':pb[skip].sum(axis=1),
                        'n_cells':a.groupby(grp).size()})
    tab = tab[(tab.n_cells>=20) & (tab.inc+tab.skip>=200)].copy()
    tab['index'] = tab.inc/(tab.inc+tab.skip)
    design = pd.read_csv(root/'atlases/all19/sample_design.tsv',sep='\t',index_col=0)
    tab = tab.reset_index()
    tab['age_week'] = tab['sample'].map(design.age_week)
    tab.to_csv(out/'microexon_index_by_sample.tsv', sep='\t',index=False)
    ref = pd.read_csv(panel/'D_microexon_index_by_sample.tsv',sep='\t')
    pd.testing.assert_frame_equal(tab, ref, check_dtype=False, atol=1e-12,rtol=0)
    # Fig. 4e drops the second aliquot of the same cDNA before pooling by stage.
    col = pd.read_csv(panel/'E_columns.tsv',sep='\t')
    rows = pd.read_csv(panel/'E_microexon_rows.tsv',sep='\t')
    independent = design[design.same_cdna_as.isna()]
    stage = cnt['sample'].map(independent.stage)
    pb = a.groupby([cnt.cell_type,stage]).sum()
    arms = pairs.groupby(['gene','microexon']).agg({'inc':set,'skip':set})
    entries = []
    for c in col.itertuples():
        y = pb.loc[(c.cell_type,c.stage)]
        ab = y[inc].sum(), y[skip].sum()
        np.testing.assert_allclose(ab[0]/sum(ab), c.index_all,atol=1e-12,rtol=0)
        key = c.cell_type+'_'+c.stage
        for _, row in rows.iterrows():
            arm = arms.loc[(row.gene,row.microexon)]
            i, s = y[sorted(arm.inc)].sum(), y[sorted(arm.skip)].sum()
            psi = i/(i+s) if i+s>=20 else np.nan
            assert i+s==row['umis_'+key]
            np.testing.assert_allclose(psi, row['inc_'+key], atol=1e-12,rtol=0,equal_nan=True)
            entries.append([row.gene,row.microexon,c.cell_type,c.stage,i,s,psi,ab[0]/sum(ab)])
    pd.DataFrame(entries,columns=['gene','microexon','cell_type','stage','inc','skip','psi','index_all']).to_csv(
        out/'figure4e_check.tsv',sep='\t',index=False)
    print(f'Validated {len(cnt)} cells, {len(pairs)} pairs, {len(arms)} events, {len(tab)} groups, {len(entries)} heatmap entries.')
    ed.main(dict(ed.CONFIG, regulator_counts=out/'regulator_umis_per_cell.tsv.gz',
                 index_by_sample=out/'microexon_index_by_sample.tsv',
                 index_by_celltype=out/'microexon_inclusion_index_by_celltype.tsv',out_dir=out))
if __name__ == '__main__':
    run(Path(sys.argv[1]), Path.cwd())
