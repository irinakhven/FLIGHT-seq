"""ED7 from stored Scanpy scores, full five-gene UMI counts and versioned structures."""
from pathlib import Path
import sys
import json
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from anndata.io import read_elem
import matplotlib.pyplot as plt

folder = Path(__file__).resolve().parents[1]/'fig4/extended_data_fig7'
sys.path.insert(0,str(folder))
import ed7_cellcycle_isoforms as ed

def run(root, out):
    src = root/'figure4/ED7'
    cfg = dict(ed.CONFIG, OUT_DIR=str(out))
    obs = pd.read_csv(root/'figure4/std13/results/cells.csv.gz',index_col=0)
    with h5py.File(root/'atlases/std13/std13_qc_atlas.h5ad') as h:
        atlas = read_elem(h['obs'])
        assert atlas.index.is_unique and obs.index.is_unique
        assert set(atlas.index)==set(obs.index) and len(obs)==33884
        assert list(atlas.loc[obs.index,'sample'].astype(str))==list(obs['sample'])
    obs = obs[~obs.cell_type.isin(cfg['EXCLUDE_LABELS'])]
    scores = pd.read_csv(src/'scores.csv.gz', index_col=0, float_precision='round_trip')
    pd.testing.assert_index_equal(scores.index,obs.index,check_names=False)
    scored = ~obs.cell_type.isin(cfg['SCORE_EXCLUDE']).values
    assert (scores.notna().all(axis=1).to_numpy()==scored).all()
    cc, cutoffs = ed.call_phases(cfg,obs,scored,scores.S_score.values[scored],scores.G2M_score.values[scored])
    assert cc.phase_AB.value_counts().to_dict()=={'G1':31445,'S':854,'G2M':455}
    cc.to_csv(out/'cell_cycle_calls.csv')
    features = pd.read_csv(src/'features.tsv',sep='\t',keep_default_na=False)
    x = sparse.load_npz(src/'five_gene_counts.npz')
    assert x.shape==(len(obs),len(features))
    data = dict(obs=obs,X=x,gene=features.gene.values,tname=features.tname.values)
    shares = ed.panel_d_shares(cfg,data,cc)
    pd.testing.assert_frame_equal(shares,pd.read_csv(folder/'panel_D_shares.csv'),atol=1e-12,rtol=0)
    shares.to_csv(out/'panel_D_shares.csv',index=False)
    models = {}
    for info in json.loads((folder/'gencode_v49_transcript_structures.json').read_text()).values():
        for tx in info['transcripts']:
            models[tx['id'].split('.')[0]] = dict(chrom=info['chrom'],strand=info['strand'],
                exon=[tuple(y) for y in tx['exons']],CDS=[tuple(y) for y in tx['cds']])
    fig, tab = ed.make_figure(cfg,obs,cc,shares,models)
    assert len(tab)==151
    tab.to_csv(out/'panel_C_models.csv',index=False)
    fig.savefig(out/'ED7_cellcycle_isoforms.pdf',bbox_inches='tight',dpi=400)
    plt.close(fig)
    ed.save_single_panels(cfg,obs,cc,shares,models)
    print('Matched 33,884 std13 IDs, 32,754 analysis cells, 30 shares and 60 percentile bounds.')

if __name__=='__main__':
    run(Path(sys.argv[1]), Path.cwd())
