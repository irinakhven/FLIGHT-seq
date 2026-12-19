#!/usr/bin/env bash
# Isoform-switch function analysis on the latest all19 atlas (scanpy env).
# Inputs: ../../isoform_function_export (export_isoform_function_inputs_v2.py, run_pfam_scan_latest.py)
# Pfam hit tables present in the export folder are merged automatically (previous + delta [+ delta2]).
set -euo pipefail
cd "$(dirname "$0")"
rm -f ../cache/pfam_hits.tsv.gz          # re-seed Pfam cache from the export folder
python isoform_pair_features.py           # pairs, ORFs, Pfam/UniProt/disorder/UTR features
python pair_replication.py                # std13 + per-sample sign test, strict flag
python pair_statistics.py                 # consequence enrichment (adjusted, strict, CMH)
python gene_class_enrichment.py           # gene classes (adjusted for #isoforms, UMIs; strict)
python make_figures.py                    # figures A-E
python - <<'P'
import gzip, pandas as pd
pd.read_csv("../cache/pfam_hits.tsv.gz", sep="\t").to_csv("../tables/pfam_hits_merged.tsv.gz", sep="\t", index=False, compression="gzip")
P
python isoform_switch_panels.py           # per-gene panels + regulator page (needs the h5ad)
