"""Recompute ED6a–e from all19 retained counts with fixed structures and pair annotations."""
import json
import shutil
import sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fig3/extended_data_fig6'))
import ed6_panels_a_e as ed


def run(root, out):
    src = root/'figure3/ED6'
    arms = json.loads((src/'nogoC_arms.json').read_text())
    assert arms['event_id']==ed.CONFIG['nogoC_event']
    domains = pd.read_csv(src/'H1_domain_switches_by_celltype.tsv',sep='\t')
    selected = domains[domains.shown & domains.strict].copy()
    needed = set(selected.transcript_id) | set(selected.partner_id) | set(arms['inclusion']+arms['exclusion'])
    with h5py.File(root/'atlases/all19/all19_final_atlas.h5ad') as f:
        obs = read_elem(f['obs'])
        var = read_elem(f['var'])
        xy = f['obsm/X_umap_integrated'][:]
        gene = var.index[var.associated_gene.eq('RTN4')]
        keep = var.index.isin(needed.union(gene))
        x = read_elem(f['layers/counts'])
        np.testing.assert_array_equal(np.asarray(x.sum(axis=1)).ravel(),obs.total_counts_retained)
        counts = pd.DataFrame(x[:,keep].toarray().astype('int64'),index=obs.index,columns=var.index[keep])
        del x
    assert needed.issubset(counts)
    # The source of a–c predates the ganglion-cell review. Its two legacy
    # groups are needed to reproduce the full usage table, including hidden rows.
    labels = obs.cell_type.astype(str).replace({'Unresolved':'low_confidence','RGC-like':'low_confidence'})
    labels.loc[(src/'original_rgc_cells.txt').read_text().splitlines()] = 'Retinal_ganglion_cells'
    top = counts[gene].sum().nlargest(5)
    assert top.tolist()==[147932,99813,47205,10611,9269]
    by_type = counts[gene].groupby(labels).sum()
    u = by_type[top.index].copy()
    u['other'] = by_type.drop(columns=top.index).sum(axis=1)
    usage = u.div(u.sum(axis=1),axis=0)
    usage['umi'] = u.sum(axis=1)
    usage.index.name = 'ct'
    usage.columns.name = None
    ref = pd.read_csv(src/'rtn4_usage_celltype.csv',index_col=0)
    pd.testing.assert_frame_equal(usage,ref,atol=5e-7,rtol=0,check_dtype=False)
    usage.to_csv(out/'rtn4_usage_celltype.csv')
    shutil.copyfile(src/'rtn4_structures.json',out/'rtn4_structures.json')
    inc,exc = [counts[arms[key]].sum(axis=1) for key in ('inclusion','exclusion')]
    tot = obs.total_counts_retained.astype(float)
    cells = pd.DataFrame(dict(sample=obs['sample'],cell_type=labels,umap1=xy[:,0],umap2=xy[:,1],
        RTN4_gene=np.log1p(counts[gene].sum(axis=1)/tot*1e4), afe_inc=inc,afe_exc=exc,
        afe_psi=inc/(inc+exc).where(inc+exc>=2)))
    for chain,name in zip(top.index,ed.NAMES5):
        cells[name] = np.log1p(counts[chain]/tot*1e4)
    cells.to_csv(out/'rtn4_cells.csv.gz',index_label='cell_id')
    # Panel d uses the reviewed labels and the original group order for jitter.
    keys = ['sample','analysis_cell_type']
    groups = cells.assign(analysis_cell_type=obs.analysis_cell_type).groupby(keys,observed=True)
    lib = groups.agg(inc=('afe_inc','sum'),exc=('afe_exc','sum'),n_cells=('afe_inc','size'))
    lib = lib[(lib.inc+lib.exc>=20)&(lib.n_cells>=20)].copy()
    lib['psi'] = lib.inc/(lib.inc+lib.exc)
    fname = 'rtn4_nogoC_first_exon_psi_by_library.csv'
    archived = pd.read_csv(src/fname).set_index(keys)
    assert len(lib)==len(archived)==187 and lib.index.is_unique
    lib = lib.reindex(archived.index)
    pd.testing.assert_frame_equal(lib,archived[lib.columns],atol=1e-12,rtol=0,check_dtype=False)
    lib.to_csv(out/fname)
    # Recalculate the shares used for colour, retaining the archived Pfam
    # annotation, directional calls, and selection of the 20 displayed pairs.
    pb = counts.groupby(obs.cell_type,observed=True).sum()
    assert len(selected)==20
    for ct in ed.H1CT:
        a = pb.loc[ct,selected.transcript_id].to_numpy()
        b = pb.loc[ct,selected.partner_id].to_numpy()
        share = np.divide(a,a+b,out=np.full(len(a),np.nan),where=a+b>=20)
        np.testing.assert_array_equal(a+b,selected['umis_'+ct])
        np.testing.assert_allclose(share,selected['share_'+ct],atol=1e-12,rtol=0,equal_nan=True)
        selected['share_'+ct] = share
    selected.to_csv(out/'panel_e_domains.tsv',sep='\t',index=False)
    ed.main(dict(ed.CONFIG,rtn4_dir=out,h1_table=out/'panel_e_domains.tsv',out_dir=out))


if __name__=='__main__':
    run(Path(sys.argv[1]),Path.cwd())
