
from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
# Depth-matched run: every cell downsampled to 3,000 UMIs (as bd_retorg ds3000).
#   MOFALIANA_CONFIG=fig1/extended_data_fig2/variance_and_protocol/config_ds3000.py bash run_all.sh
import os
OUT_ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_mofa_liana/results_ds3000"
DOWNSAMPLE_TO = 3000
