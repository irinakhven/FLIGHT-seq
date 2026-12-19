#!/usr/bin/env python3
"""Hold-out leg (Fig. 2e): FlightCollapse 0.6.0 vs 0.6.3 consolidation of the same 0.5.1 output.

For every sample x fold: consolidate flightcollapse_051/end3_30 with posthoc.end5_window = 100
(0.6.0) and -1 (0.6.3) at N = 200 / 500, write GTFs, score with the benchmark's holdout_eval.py
against the fold's reduced annotation. The 0.6.0 rows are checked against the stored summary.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import argparse, csv, json, subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from compare_060_063 import load_models, consolidate  # noqa: E402

CONFIG = {
    "repo": Path(f"{_FLIGHTSEQ_ROOT}/fig2/sirv_benchmark/sirv-collapse-benchmark"),
    "truth": f"{_FLIGHTSEQ_DATA}/sirv_benchmark/reference/set4_structural_truth.gtf",
    "ref_fc": f"{_FLIGHTSEQ_DATA}/sirv_benchmark/reference/set4_annotation.pigeon.gtf",
    "samples": ["BD144_kin", "BD144_HM", "BD144_ND"], "folds": ["f1", "f2", "f3"], "tols": [200, 500],
    "settings": {"060": 100, "063": -1},
}

def write_gtf(preds, path):
    with open(path, "w") as f:
        for k, p in preds.items():
            a = f'gene_id "{k}"; transcript_id "{k}"; n_reads "{p.get("support", -1)}";'
            f.write(f'{p["contig"]}\tfc\ttranscript\t{p["start"]}\t{p["end"]}\t.\t{p["strand"]}\t.\t{a}\n')
            for s, e in p["exons"]:
                f.write(f'{p["contig"]}\tfc\texon\t{s}\t{e}\t.\t{p["strand"]}\t.\t{a}\n')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--holdout", type=Path, required=True, help="directory containing holdout_folds.tsv and per-library hold-out results")
    parser.add_argument("--truth", default=CONFIG["truth"])
    parser.add_argument("--reference-gtf", default=CONFIG["ref_fc"])
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        run(CONFIG["repo"], args.holdout, Path(tmp), args.truth, args.reference_gtf)


def run(R, H, tmp, truth, reference_gtf):
    print("sample\tfold\tN\tversion\thidden_exact\tn_hidden\tn_novel\tnovel_real_exact\tn_pred\tstored_060_hidden_exact\tstored_060_n_novel")
    for f in CONFIG["folds"]:
        ref_dir = tmp / f
        subprocess.run([sys.executable, str(R / "lib/make_holdout_refs.py"), "--folds", str(H / "holdout_folds.tsv"), "--fold", f,
                        "--out-dir", str(ref_dir), reference_gtf], check=True, capture_output=True)
        ann = ref_dir / Path(reference_gtf).name
        for s in CONFIG["samples"]:
            src = H / s / f / "runs/reference_supplied/flightcollapse_051/end3_30/models.gtf.gz"
            stored = json.load(open(H / s / f / "evaluation/holdout.summary.json"))["callers"]
            for n in CONFIG["tols"]:
                for ver, e5 in CONFIG["settings"].items():
                    preds = consolidate(load_models(str(src)), n, e5)
                    g = tmp / f"{s}_{f}_{n}_{ver}.gtf"; write_gtf(preds, g)
                    out = tmp / f"{s}_{f}_{n}_{ver}.json"
                    subprocess.run([sys.executable, str(R / "lib/holdout_eval.py"), "--evaluator", str(R / "lib/evaluate_structures.py"),
                                    "--truth", truth, "--folds", str(H / "holdout_folds.tsv"), "--fold", f,
                                    "--annotation", str(ann), "--pred", f"FC={g}", "--sample", s, "--out", str(out)],
                                   check=True, capture_output=True)
                    d = json.load(open(out)); c = d["callers"]["FC"]["native"]
                    st = stored[f"FlightCollapse_060_N{n}"]["native"]
                    print(f"{s}\t{f}\t{n}\t{ver}\t{len(c['hidden_exact'])}\t{d['n_hidden']}\t{c['n_novel']}\t{c['novel_real_exact']}\t{c['n_pred']}\t{len(st['hidden_exact'])}\t{st['n_novel']}")

if __name__ == "__main__":
    main()
