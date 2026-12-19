"""Re-extract Fig. 4a–c from the frozen std13 trajectory payload."""
from pathlib import Path
import sys
import h5py
import pandas as pd
import numpy as np
from anndata.io import read_elem
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fig4/figure4_panels'))
import prep_figure4_data as prep

def run(root, out):
    src = root/'figure4'
    with h5py.File(root/'atlases/std13/std13_qc_atlas.h5ad') as f:
        obs = read_elem(f['obs'])
        counts = read_elem(f['layers/counts'])
        assert counts.shape==(33884,69030)
        np.testing.assert_array_equal(counts.sum(1).A1,obs.total_counts_retained)
        print(f'std13 retained count matrix: {counts.shape}, {int(counts.sum())} UMIs.')
    cells = pd.read_csv(src/'std13/results/cells.csv.gz',index_col=0)
    assert cells.index.is_unique and set(cells.index)==set(obs.index)
    prep.CONFIG.update(lineages_json=src/'std13/lineages.json',out=out)
    prep.main(trajectory_only=True)
    for name in ['A_umap_cells.csv.gz','B_batches.csv','B_bin_strips.csv','B_usage_heatmaps.csv',
                 'C_gene_shares.csv','C_structures.csv']:
        a = pd.read_csv(out/name)
        b = pd.read_csv(src/'panel_data'/name)
        pd.testing.assert_frame_equal(a,b,check_exact=True)
        print(name,len(a),'rows matched')
    a = pd.read_csv(out/'A_umap_cells.csv.gz')
    pd.testing.assert_series_equal(a.groupby(['sample','cell_type']).size(),cells.groupby(['sample','cell_type']).size())
    print(a.filter(like='pos_').count())
if __name__=='__main__':
    run(Path(sys.argv[1]),Path.cwd())
