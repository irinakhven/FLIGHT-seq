"""Run an offline workflow with the FLIGHT-seq reviewer package."""
import argparse
import hashlib
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CODE = HERE.parent
WORKFLOWS = {
    'verify':'Verify every data file and the code snapshot using SHA-256',
    'figure1b':'Fig. 1b from 132-library coordinates, cell scores and marker expression',
    'protocol':'ED2a,b from short-read PCA scores, library data and a saved MOFAcell fit',
    'ed6':'ED6a–e from all19, RTN4 structures, event arms and domain annotations',
    'read-qc':'Fig. 1c,e,f from saved medians and assignment tables',
    'extended-qc':'ED1b,c and ED2c,d from saved source CSVs',
    'callers':'Fig. 2d,f overlaps and BD144_kin model composition from archived counts',
    'sirv':'Fig. 2a,c,e from BD144 target counts, predicted models and three holdout folds',
    'cassettes':'ED6f and Fig. 3f shared cassette-exon screen from all19',
    'figure1d':'Fig. 1d from GENCODE v44 source counts',
    'figure2g':'Fig. 2g matched-cell benchmark from archived results',
    'ed3':'ED3a–f from browser reads, models, reference and four organoid tallies',
    'figure3':'Fig. 3c–f and ED5c component plots from source tables',
    'markers':'Fig. 3c,e,f specificity, expression and exon checks from all19',
    'atlas':'Fig. 3b and ED4c–g from coordinates and all19 metadata',
    'catalogue':'ED4a,b from decision summaries, stage counts and merge verdicts',
    'holdout-figure':'ED4i from frozen query positions',
    'holdout-projection':'ED4i independent reprojection of BD69 and BD182c',
    'assignment':'ED4j from pre-QC library read counts',
    'ed4-reads':'ED4h,k,l from per-library read classifications',
    'ed5':'ED5a,b marker heatmaps from all19 and the archived panel and candidate lists',
    'ed8-examples':'ED8a–c pair classes and event PSI from all19',
    'ed4m':'ED4m from pre-stage-filter model UMIs for all barcodes',
    'ed6g':'ED6g biotype contributions from all19 and GENCODE v49',
    'trajectories':'Fig. 4a–c from frozen std13 lineage payload, plus atlas QC',
    'figure4':'Fig. 4a–f from trajectory and microexon source tables',
    'figure4f-counts':'Fig. 4f per-cell counts from all19 and event arms',
    'ed7':'ED7a–d from stored scores, transcript structures and five-gene counts',
    'ed8':'ED8d,e from regulator and inclusion tables',
    'microexons':'Fig. 4d,e and ED8d,e from all19 and the directed pair list',
    'figure5':'Fig. 5a–c from the released source tables',
    'ed9':'ED9a–f from the released source tables',
}

def main():
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='\n'.join(f'{k:20} {v}' for k,v in WORKFLOWS.items()))
    parser.add_argument('workflow',choices=WORKFLOWS)
    parser.add_argument('--data',type=Path,default=Path(os.environ.get('FLIGHTSEQ_DATA',CODE.parent)))
    parser.add_argument('--out',type=Path,help='New directory for results (required except for verify)')
    args = parser.parse_args()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE','') not in ('','0'):
        parser.error('Use Python with assertions enabled for the package checks.')
    root = args.data.resolve()
    job = args.workflow
    if not (root/'DATA_MANIFEST.tsv').exists(): parser.error('Pass --data with the reviewer package root.')
    if job=='verify':
        for name in ['DATA_MANIFEST.tsv','CODE_MANIFEST.tsv']:
            with (root/name).open(encoding='utf-8') as fp:
                rows = list(csv.DictReader(fp,delimiter='\t'))
            for row in rows:
                path = root/row['path']
                with path.open('rb') as f:
                    if path.stat().st_size != int(row['bytes']) or hashlib.file_digest(f,'sha256').hexdigest()!=row['sha256']:
                        raise SystemExit(f'File mismatch: {path}')
            print(f'{name}: {len(rows)} files verified')
        return
    if args.out is None or args.out.exists(): parser.error('Choose a new directory with --out.')
    out = args.out.resolve()
    out.mkdir(parents=True)
    env = dict(os.environ,FLIGHTSEQ_DATA=str(root),FLIGHTSEQ_ROOT=str(CODE),MPLBACKEND='Agg',
               PYTHONDONTWRITEBYTECODE='1',FIG3_TABLES=str(root/'figure3/panel_data'),FIG3_OUT=str(out),
               FIG4_ATLAS=str(root/'atlases/all19/all19_final_atlas.h5ad'),FIG4_TABLES=str(root/'figure4/panel_data'),FIG4_OUT=str(out),FIG_DIR=str(out),
               FIG5_TABLES=str(CODE/'fig5/extended_data_fig9/figures'),
               ED9_DATA=str(CODE/'fig5/extended_data_fig9/data'),ED3_INPUT=str(root/'figure2/ED3'),
               ED3_OUT=str(out),ED8_OUT=str(out),OUT_DIR=str(out),INDEX_LOG='',
               PRESENCE=str(root/'figure3/ED4m/presence.tsv.gz'),SAMPLES=str(root/'atlases/all19/sample_design.tsv'))
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
        env[key]=os.environ.get('REVIEWER_THREADS','4')
    for key in ('BINS','N_HVG','MIN_MEAN_CPM','ISO_MIN_GENE_UMI','ISO_MIN_USAGE'):
        env.pop(key,None)
    def run(script,*args):
        subprocess.run([sys.executable,CODE/script,*args],cwd=out,env=env,check=True)
    atlas = root/'atlases/all19/all19_final_atlas.h5ad'
    if job in ('figure1b','protocol'):
        run(HERE/'short_reads.py',root,job)
    elif job=='ed6':
        run(HERE/'ed6.py',root)
    elif job=='figure1d':
        d=CODE/'fig1/isoform_classification'
        run(d/'fig1d.py','plot',d/'fig1d_source_data.tsv',out/'Fig1d.pdf','--analysis','archived_v44','--measure','flnc_support')
    elif job in ('read-qc','extended-qc','sirv'):
        run(HERE/'quality.py',root,job)
    elif job=='callers':
        run(HERE/'callers.py')
    elif job=='figure2g':
        d=CODE/'fig2/platform_comparison/sirv_newsamples_callers'
        run(d/'pages/make_platform_figures.py','--bench',d/'build/bench.json','--out',out)
    elif job=='ed3':
        run('fig2/extended_data_fig3/ed3_panels_b_d.py')
        run('fig2/extended_data_fig3/ed3_remaining.py')
        assert json.loads((out/'summary_panels_b_d.json').read_text())==json.loads((root/'figure2/ED3/reference_summary.json').read_text())
    elif job=='figure3':
        for script in ('make_figure3_CG_v2.py','make_figure3_v3_additions.py'):
            run(CODE/'fig3/figure3_panels'/script)
        run(HERE/'components.py')
    elif job in ('markers','microexons','ed7','trajectories','cassettes'):
        run(HERE/(job+'.py'),root)
    elif job in ('atlas','assignment','catalogue'):
        run(HERE/'atlas.py',root,job)
    elif job=='holdout-figure':
        run(HERE/'holdouts/plot_holdouts.py')
    elif job=='holdout-projection':
        run(HERE/'holdouts/run_projection.py')
    elif job=='ed4-reads':
        env['ED4_OUT'] = str(out)
        run('fig3/extended_data_fig4/ed4_panels_h_k_l.py')
    elif job=='ed5':
        run('fig3/extended_data_fig5/ed5_markers.py')
    elif job=='ed8-examples':
        env.pop('ALL19_RESULTS',None)
        run('fig4/extended_data_fig8/ed8_panels_a_c.py')
    elif job=='ed4m':
        run('fig3/extended_data_fig4/sample_consistency_qc.py')
        d=root/'figure3/ED4m'
        for f in ('gene_corr.tsv','isoform_usage_dist.tsv'):
            if (out/f).read_bytes()!=(d/f).read_bytes(): raise ValueError(f'Archive mismatch: {f}')
        assert json.loads((out/'config_used.json').read_text())==json.loads((d/'reference_parameters.json').read_text())
    elif job=='ed6g':
        run('fig3/extended_data_fig6/plot_biotypes.py','--atlas',atlas,'--out',out)
    elif job=='figure4':
        run('fig4/figure4_panels/make_figure4.py')
    elif job=='figure4f-counts':
        run('fig4/figure4_panels/extract_microexon_cells.py')
        name='F_microexon_cells.csv.gz'
        with gzip.open(root/'figure4/panel_data'/name) as ref, gzip.open(out/name) as obs:
            if hashlib.file_digest(obs,'sha256').digest()!=hashlib.file_digest(ref,'sha256').digest():
                raise ValueError('The recomputed Fig. 4f counts differ from the reference.')
    elif job=='ed8':
        run('fig4/extended_data_fig8/ed8_panels_d_e.py')
    elif job in ('figure5','ed9'):
        run('fig5/extended_data_fig9/'+('ed9_fig5_layout.py' if job=='figure5' else 'ed9_figure.py'))
    if job=='ed4-reads':
        import numpy as np
        import pandas as pd
        h = pd.read_csv(out/'panel_h_read_categories_by_group.csv')
        k = pd.read_csv(out/'panel_k_one_unit_by_read_length_median.csv')
        l = pd.read_csv(out/'panel_l_one_unit_per_library.csv')
        np.testing.assert_array_equal((h.complete * 100).round(), [70,75,70,76,39,43])
        np.testing.assert_array_equal(h.fc_only_pct.dropna().round(1), [5.8,5.9,4.2])
        assert k.shape == (4,8) and len(l)==78
        assert set(l.loc[l.G.eq('FLIGHT-seq, held out'),'sample']) == {'BD69','BD182c'}
        top = k.loc[k.catalogue.eq('hybrid')].set_index('group')['3k+']
        np.testing.assert_allclose(top.loc[['FLIGHT-seq','10x']], [.76853,.53507])
        med = l.groupby([l.G.str.startswith('FLIGHT'), 'catalogue']).one_unit.median().unstack()
        np.testing.assert_allclose(med.reindex(index=[False,True], columns=['gencode','fc','hybrid']).values,
                                   [[.42332,.46849,.45265],[.71438,.76897,.76488]])
    if job=='ed8-examples':
        import pandas as pd
        summary = json.loads((out/'summary_panels_a_c.json').read_text())['panel_a']
        assert {k:(v['pairs'],v['genes']) for k,v in summary.items()} == {
            'in frame, inside Pfam domain':(18,13), 'in frame, outside domains':(16,14),
            'frameshift, NMD isoform':(4,4), 'pair also differs elsewhere':(28,21)}
        pairs = pd.read_csv(out/'panel_a_microexon_pairs_classified.csv')
        candidates = pd.read_csv(root/'figure4/ED8/candidate_pairs.tsv',sep='\t')
        keys = ['gene','transcript_id','partner_id']
        assert sorted(map(tuple,pairs[keys].values)) == sorted(map(tuple,candidates[keys].values))
        points = pd.read_csv(out/'panel_bc_microexon_psi_by_library.csv')
        assert points.groupby('gene').size().to_dict()=={'ERGIC3':160,'SFT2D1':133}
    if job in ('microexons','ed8'):
        import numpy as np
        a=json.loads((out/'summary_panels_d_e.json').read_text())
        b=json.loads((root/'figure4/ED8/reference_summary.json').read_text())
        for key in ('e_spearman_SRRM3+4','e_spearman_PTBP1'):
            np.testing.assert_allclose(a[key].pop('p'),b[key].pop('p'),rtol=1e-8,atol=0)
        assert a==b
    print(f'Completed {job} in {out}')

if __name__=='__main__':
    main()
