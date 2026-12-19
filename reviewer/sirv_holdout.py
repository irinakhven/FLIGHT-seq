"""Rescore Fig. 2e from the conventional SIRV caller GTFs, without rerunning the callers."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile
import pandas as pd
import numpy as np

BENCH=Path(__file__).resolve().parents[1]/'fig2/sirv_benchmark/sirv-collapse-benchmark'
sys.path.insert(0,str(BENCH/'pages'))
import build_holdout_data as build
sys.path.insert(0,str(BENCH/'lib'))
import evaluate_structures as ev

# Same labels as the holdout_eval step of 02_benchmark.sh.
CALLERS={
    'FlightCollapse_051_end3_30':'flightcollapse_051/end3_30',
    'FlightCollapse_060_N500':'flightcollapse_060/N500',
    'FlightCollapse_060_N200':'flightcollapse_060/N200',
    'Bambu':'bambu','IsoQuant':'isoquant_v2','FLAIR':'flair_transcriptome',
    'FLAIR_correct_collapse':'flair','FLAMES':'flames','Isosceles_min1':'isosceles_min1',
    'Isosceles_min50':'isosceles_min50','IsoSeq_Pigeon':'isoseq_pigeon'}


def score_primary(root,out):
    """Update plotted values in the historical JSON schema and check each value."""
    src=root/'figure2/BD144'
    bench=json.loads((src/'bench.json').read_text())
    df=pd.read_csv(src/'fidelity_by_target.csv')
    records=[]
    def model(c,t):
        ex=[(a+1,b) for a,b in t['ex']]
        return dict(contig=c['id'],strand=t['st'],start=ex[0][0],end=ex[-1][1],
                    introns=[(l[1]+1,r[0]-1) for l,r in zip(ex,ex[1:])])
    for sample,entry in bench['samples'].items():
        totals=df[df['sample']==sample].groupby('length_bin_kb')[['reads','exact_reads']].sum()
        for row in entry['fidelity']['bins']:
            t=totals.loc[row['length_bin_kb']]
            pct=100*t.exact_reads/t.reads
            assert int(row['reads'])==t.reads
            np.testing.assert_allclose(float(row['exact_percent']),pct,rtol=0,atol=1e-10)
            row['exact_percent']=str(pct)
        with gzip.open(root/'figure2/ED3'/(sample+'.json.gz'),'rt') as fp:
            cs=[c for c in json.load(fp)['contigs'] if c['conv']]
        tr={t['id']:model(c,t) for c in cs for t in c['truth']}
        assert len(tr)==69
        for arm,arms in entry['metrics'].items():
            for key,cell in arms['native'].items():
                if key.startswith('FC_') and key!='FC_060':
                    continue
                variants=[('FC060_N'+n,cell[n]) for n in ('200','500')] if key=='FC_060' else [(key,cell)]
                for name,ref in variants:
                    preds=[model(c,t) for c in cs for t in c['models'][arm][name]]
                    z=ev.metric_block(dict(enumerate(preds)),tr,lambda p,t:ev.criteria_match(p,t,5,50))
                    values=[z[k] for k in ['predicted_models','matched_predictions','recovered_truth_models','truth_models']]
                    values.extend(round(z[k],5) for k in ['precision','recall','f1'])
                    assert values==ref['exact']['conv'], (sample,arm,name,values,ref['exact']['conv'])
                    ref['exact']['conv']=values
                    records.append(dict(sample=sample,arm=arm,caller=name,**z))
    pd.DataFrame(records).to_csv(out/'Fig2c_native_metrics.csv',index=False)
    (out/'bench.json').write_text(json.dumps(bench))
    print('All Fig. 2a length bins and Fig. 2c native exact-model scores match the published inputs.')


def run(root,out):
    score_primary(root,out)
    src=root/'figure2/BD144'
    with gzip.open(root/'figure2/ED3/BD144_kin.json.gz','rt') as fp:
        contigs=[c for c in json.load(fp)['contigs'] if c['conv']]
    folds=BENCH/'reference/holdout_folds.tsv'
    with folds.open() as fp:
        rows=list(csv.DictReader(fp,delimiter='\t'))
    assert len({r['transcript_id'] for r in rows})==len(rows)==39
    def write_truth(path,omit):
        with path.open('w') as f:
            for c in contigs:
                for t in c['truth']:
                    if t['id'] not in omit:
                        print(c['id'],'SIRV','transcript',t['ex'][0][0]+1,t['ex'][-1][1],'.',t['st'],'.',
                              f'gene_id "{c["id"]}"; transcript_id "{t["id"]}";',sep='\t',file=f)
                        for start,end in t['ex']:
                            print(c['id'],'SIRV','exon',start+1,end,'.',t['st'],'.',
                                  f'gene_id "{c["id"]}"; transcript_id "{t["id"]}";',sep='\t',file=f)
    with tempfile.TemporaryDirectory() as work,zipfile.ZipFile(src/'holdout_models.zip') as archive:
        tmp=Path(work)
        write_truth(tmp/'truth.gtf',set())
        for fold in build.CONFIG['folds']:
            write_truth(tmp/'reduced.gtf',{r['transcript_id'] for r in rows if r['fold']==fold})
            for sample in build.CONFIG['samples']:
                args=[sys.executable,BENCH/'lib/holdout_eval.py','--evaluator',BENCH/'lib/evaluate_structures.py',
                      '--truth',tmp/'truth.gtf','--folds',folds,'--fold',fold,'--sample',sample,
                      '--annotation',tmp/'reduced.gtf','--out',out/sample/fold/'evaluation/holdout.summary.json']
                for label,rel in CALLERS.items():
                    target=tmp/(label+'.gtf')
                    target.write_bytes(archive.read(f'{sample}/{fold}/runs/reference_supplied/{rel}/models.gtf'))
                    args.extend(['--pred',f'{label}={target}'])
                subprocess.run(args,check=True)
    build.CONFIG.update(root=out,folds_tsv=folds,out=out/'holdout.json')
    build.main()
    actual=json.loads((out/'holdout.json').read_text())
    reference=json.loads((src/'holdout.json').read_text())
    assert actual==reference, 'Recomputed fold evaluation differs from the publication input'
    print('All nine sample/fold outputs match the archived Fig. 2e input.')


if __name__=='__main__':
    run(Path(sys.argv[1]),Path.cwd())
