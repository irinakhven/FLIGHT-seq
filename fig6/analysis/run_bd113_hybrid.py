#!/usr/bin/env python3
"""Build the standalone BD113 hybrid matrix with optional legacy bestmatch."""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import csv
import fcntl
from itertools import islice
from math import isclose, isfinite
from pathlib import Path
import re
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pysam


BASE = Path(f'{_FLIGHTSEQ_DATA}/analysis_PB555_1_r0936/Read_Segmentation/PB555_1_sreads_bcM0001--bcM0001')
SOURCE = BASE / 'BD113_ctrl_minimap2_fc063'
FC = SOURCE / 'flightcollapse_063_end3tol500' / 'BD113_ctrl'
BAM = SOURCE / 'preprocess/BD113_ctrl.dedup.untrimmed.bam'
UMI_TSV = BASE / 'BD113_ctrl_strict_barcode_umi.tsv'
UMI_INDEX = UMI_TSV.with_suffix('.tsv.fcidx.none.npz')
SPATIAL = SOURCE / 'BD113_ctrl_spatial_to_longread_barcodes.csv'
NUCLEI = Path(f'{_FLIGHTSEQ_DATA}/spatial/source_tables/nuclei_table.csv')
GENCODE = Path(f'{_FLIGHTSEQ_DATA}/references/gencode.vM33.annotation.gtf')
FAI = Path(f'{_FLIGHTSEQ_DATA}/references/GRCm39.primary_assembly.genome.fa.fai')
PIPELINE = Path(__file__).resolve().parents[2] / '00_preprocessing/05_hybrid_splice_chain_matrix'
MERGE = PIPELINE / 'build_merged_catalogue.py'
COUNT = PIPELINE / 'isoform_matrix_builder_gencode.py'
COLLAPSE = PIPELINE / 'splice_chain_collapser/collapse_gtf_to_splice_chains.py'
CONTIGS = tuple(f'chr{chrom}' for chrom in (*range(1, 20), 'X', 'Y', 'M'))
DEFAULT_OUTPUT = Path(_FLIGHTSEQ_DATA) / 'spatial/BD113_hybrid_fsm_ism_partial'
BESTMATCH_OUTPUT = DEFAULT_OUTPUT.with_name(f'{DEFAULT_OUTPUT.name}_legacy_bestmatch')
COORDINATES = ('x_tile', 'y_tile', 'x', 'y')


def preflight(nuclei=NUCLEI):
    inputs = (MERGE, COLLAPSE, COUNT, GENCODE, FAI, BAM, BAM.with_suffix('.bam.bai'),
              UMI_TSV, UMI_INDEX, SPATIAL, nuclei, FC.with_suffix('.gtf'),
              FC.with_suffix('.models.tsv'), FC.with_suffix('.flnc_count.txt'),
              FC.with_name('BD113_ctrl_cells.txt'))
    for path in inputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f'Missing or empty input: {path}')

    with GENCODE.open() as handle:
        if 'mouse genome (GRCm39), version M33' not in handle.readline():
            raise ValueError(f'Unexpected GENCODE assembly or release: {GENCODE}')
    with FAI.open() as handle:
        lengths = {row[0]: int(row[1]) for row in csv.reader(handle, delimiter='\t')}
    with pysam.AlignmentFile(BAM, 'rb', require_index=True) as bam:
        if any(lengths.get(chrom) != size for chrom, size in zip(bam.references, bam.lengths)):
            raise ValueError(f'BAM sequence lengths differ from GRCm39: {BAM}')
        if set(CONTIGS) - set(bam.references):
            raise ValueError('Requested mouse chromosomes are missing from the BAM')
        sample_names = [read.query_name for chrom in ('chr1', 'chr19', 'chrX', 'chrM')
                        for read in islice(bam.fetch(chrom), 500)]

    with SPATIAL.open(newline='') as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        spatial = list(reader)
    with nuclei.open(newline='') as handle:
        short = {row['barcode']: row for row in csv.DictReader(handle)
                 if row['library'] == 'BD113'}
    cells = [row['lr_barcode'] for row in spatial]
    placed = sum(row['placed'] == 'True' for row in spatial)
    if (len(cells), len(set(cells)), len(short), placed) != (2335, 2335, 2335, 1348):
        raise ValueError('Unexpected BD113 barcode universe or placed-nucleus count')
    for row in spatial:
        barcode = row['lr_barcode']
        raw = row['barcode']
        if not re.fullmatch(r'[ACGT]{9}(?:-[ACGT]{9}){2}', barcode) or barcode.replace('-', '') != raw:
            raise ValueError(f'Invalid BD barcode pair: {barcode}, {raw}')
        original = short[raw]
        if (row['nucleus_id'] != original[''] or row['placed'] not in {'True', 'False'}
                or any(row[key] != original[key]
                       for key in ('bd_cell_index', 'placed', 'leiden', 'population', 'group'))):
            raise ValueError(f'Short-read annotations disagree for {barcode}')
        for key in COORDINATES:
            value = row[key]
            expected = original[key]
            if row['placed'] == 'True':
                if not (value and expected and isfinite(float(value))
                        and isclose(float(value), float(expected), rel_tol=0, abs_tol=1e-8)):
                    raise ValueError(f'Spatial coordinate {key} disagrees for {barcode}')
            elif value or expected:
                raise ValueError(f'Unexpected coordinates for unplaced nucleus {barcode}')

    if set(cells) - set(FC.with_name('BD113_ctrl_cells.txt').read_text().splitlines()):
        raise ValueError('One or more nuclei are absent from the FlightCollapse cell list')
    sys.path.insert(0, str(PIPELINE))
    sys.dont_write_bytecode = True
    from isoform_matrix_builder_gencode import BarcodeIndex

    index = BarcodeIndex().build(str(UMI_TSV), cache=str(UMI_INDEX), verbose=False)
    if set(cells) - set(index.cells):
        raise ValueError('One or more nuclei are absent from the barcode/UMI index')
    found, _, _ = index.lookup(index.hash_names(sample_names))
    if len(found) != 2000 or not np.all(found):
        raise ValueError(f'BAM/UMI join matched only {found.sum()} of 2,000 sampled reads')
    print('GRCm39/vM33 checked. BAM/UMI join matched 2,000 of 2,000 sampled reads.', flush=True)
    print(f'BD113: {len(cells):,} nuclei, {placed:,} placed and {len(cells) - placed:,} unplaced.', flush=True)
    return fields, spatial, cells


def run(output, fields, spatial, cells, *, legacy_bestmatch=False, reuse_catalogue=None, threads=1):
    output.parent.mkdir(parents=True, exist_ok=True)
    with (output.parent / f'.{output.name}.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if output.exists():
            raise FileExistsError(f'Output already exists: {output}')
        # Publish only after the catalogue, matrix, and spatial metadata pass checks.
        with TemporaryDirectory(prefix=f'.{output.name}.', dir=output.parent) as temp:
            stage = Path(temp) / output.name
            stage.mkdir()
            build(stage, fields, spatial, cells, legacy_bestmatch=legacy_bestmatch,
                  reuse_catalogue=reuse_catalogue, threads=threads)
            stage.rename(output)
    print(f'Completed {output}', flush=True)


def build(stage, fields, spatial, cells, *, legacy_bestmatch, reuse_catalogue, threads):
    variant = BESTMATCH_OUTPUT.name if legacy_bestmatch else DEFAULT_OUTPUT.name
    prefix = stage / variant
    cell_file = stage / 'BD113_cell_universe.txt'
    cell_file.write_text('\n'.join(cells) + '\n')
    tiers = ('3p_trunc', 'internal', 'bestmatch') if legacy_bestmatch else ('3p_trunc', 'internal')
    commands = []
    if reuse_catalogue is None:
        catalogue = stage / 'catalogue'
        catalogue.mkdir()
        combined = catalogue / 'BD113_all_models'
        chains = catalogue / 'BD113_hybrid_splice_chains'
        support = catalogue / 'flightcollapse_support.tsv'
        with FC.with_suffix('.flnc_count.txt').open() as source, support.open('w') as dest:
            dest.write(next(source))
            for line in source:
                dest.write(line)
                dest.write(f'flightcollapse:{line}')
        commands.extend([
            [MERGE, GENCODE, FC.with_suffix('.gtf'), '--db-name', 'flightcollapse',
             '--db-classification', FC.with_suffix('.models.tsv'), '--db-support',
             FC.with_suffix('.flnc_count.txt'), '--fuzzy', '5', '--keep-redundant', '-o', combined],
            [COLLAPSE, combined.with_suffix('.gtf'), '-o', chains,
             '--source-priority', 'flightcollapse,gencode', '--support', support],
        ])
        chain_gtf = chains.with_suffix('.gtf')
    else:
        chain_gtf = reuse_catalogue
        if not chain_gtf.is_file() or chain_gtf.stat().st_size == 0:
            raise ValueError(f'Missing or empty catalogue: {chain_gtf}')
    commands.append(
        [COUNT, UMI_TSV, BAM, chain_gtf, '-o', prefix, '-t', str(threads),
         '--isolate-contigs', '--fuzzy', '5', '--allow-ism', '--fallback-tiers', *tiers,
         '--mono-max-3p-diff', '1000000000', '--umi-index', UMI_INDEX,
         '--cell-universe', cell_file, '--chroms', *CONTIGS]
    )
    with (stage / 'run.log').open('w') as log:
        log.write(f'Pass 1: exact FSM, suffix ISM, monoexonic match. Pass 2: {", ".join(tiers)}.\n'
                  'Assignment read tallies cover the BAM scan. Matrix counts cover the BD113 cell list.\n')
        for args in commands:
            command = [sys.executable, '-B', '-u', *map(str, args)]
            print(f'Running {args[0].name} (log: {log.name})', flush=True)
            log.write(f'\n{shlex.join(command)}\n')
            log.flush()
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
            if result.returncode:
                diagnostic = Path(log.name).read_text().splitlines()[-25:]
                raise ValueError(f'{args[0].name} exited with status {result.returncode}\n'
                                 + '\n'.join(diagnostic))

    finish_matrix(prefix, fields, spatial, cells, tiers)


def finish_matrix(prefix, fields, spatial, cells, tiers=('3p_trunc', 'internal')):
    matrix_cells = prefix.with_name(f'{prefix.name}_cells.txt').read_text().splitlines()
    isoforms = prefix.with_name(f'{prefix.name}_isoforms.txt').read_text().splitlines()
    matrix = prefix.with_name(f'{prefix.name}_umi_corrected_isoform_matrix.mtx')
    with matrix.open() as handle:
        dims = next(line for line in handle if not line.startswith('%'))
    rows, cols, entries = map(int, dims.split())
    if matrix_cells != cells or (rows, cols) != (len(isoforms), len(cells)) or entries <= 0:
        raise ValueError(f'Unexpected matrix axes or empty matrix: {matrix}')

    report = prefix.with_name(f'{prefix.name}_assignment_report.tsv')
    with report.open(newline='') as handle:
        tally = {row['metric']: int(row['reads']) for row in csv.DictReader(handle, delimiter='\t')}
    allowed = {f'fb_{tier}' for tier in tiers}
    if any(n for name, n in tally.items() if name.startswith('fb_') and name not in allowed):
        raise ValueError(f'Unexpected recovery tier in {report}')

    # The shared counter labels every run with its historical best-match defaults.
    summary = prefix.with_name(f'{prefix.name}_umi_correction_summary.txt')
    method = 'FSM_ISM_partial on splice-chain features'
    recovery = '3p_trunc and internal contiguous-chain rescue'
    if 'bestmatch' in tiers:
        method += ' with legacy bestmatch'
        recovery += ', then legacy span bestmatch for remaining unmatched reads'
    text = summary.read_text().replace(
        'Reference: GENCODE GTF', 'Catalogue: mouse GENCODE vM33 + BD113 FlightCollapse 0.6.3'
    ).replace(
        'Method: TWO-PASS exact splice-chain then best-match (mode=flightcollapse)',
        f'Method: {method}'
    ).replace(
        '- pass 2: historical best-match scorer, only for reads still unassigned after pass 1',
        f'- pass 2: {recovery}'
    ).replace(
        'Read accounting:', 'Read accounting for the BAM scan, before restricting matrix columns:'
    )
    summary.write_text(text)

    metadata = prefix.with_name(f'{prefix.name}_cell_metadata.tsv')
    with metadata.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['matrix_column', 'sample', *fields], delimiter='\t')
        writer.writeheader()
        for i, row in enumerate(spatial, start=1):
            writer.writerow({'matrix_column': i, 'sample': 'BD113', **row})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('check', 'run'))
    parser.add_argument('--nuclei', type=Path, default=NUCLEI,
                        help='Short-read nuclei_table.csv used for spatial metadata checks')
    parser.add_argument('--legacy-bestmatch', action='store_true',
                        help='Use legacy bestmatch after contiguous-chain recovery')
    parser.add_argument('--reuse-catalogue', type=Path, help='Existing BD113 splice-chain catalogue GTF')
    parser.add_argument('--threads', type=int, default=1, help='Parallel chromosome workers')
    parser.add_argument('--out', type=Path, help='New directory for run results')
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be at least 1')
    output = args.out or (BESTMATCH_OUTPUT if args.legacy_bestmatch else DEFAULT_OUTPUT)
    try:
        fields, spatial, cells = preflight(args.nuclei)
        if args.action == 'run':
            run(output.resolve(), fields, spatial, cells, legacy_bestmatch=args.legacy_bestmatch,
                reuse_catalogue=args.reuse_catalogue, threads=args.threads)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f'Error: {error}\n')


if __name__ == '__main__':
    main()
