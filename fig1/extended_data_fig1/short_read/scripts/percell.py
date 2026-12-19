"""Per-cell metrics shared by the summary, figure and table scripts."""
import numpy as np
import polars as pl

from pipeline_config import CFG

D = CFG["DATA"]


def metrics(df):
    """per-cell metrics derived from the read counts of 07_depth_stats.py"""
    r = pl.col("reads")
    ex = pl.col("exonic").clip(lower_bound=1)
    return df.with_columns(
        (100 * pl.col("unique") / r).alias("unique_pct"),
        (100 * pl.col("multimapped") / r).alias("multi_pct"),
        (100 * pl.col("unmapped") / r).alias("unmapped_pct"),
        (100 * pl.col("exonic") / r).alias("exonic_pct"),
        (100 * pl.col("intronic") / r).alias("intronic_pct"),
        (100 * pl.col("ambiguous") / r).alias("ambiguous_pct"),       # uniquely mapped, overlaps more than one gene
        (100 * (pl.col("unique") - pl.col("exonic") - pl.col("intronic") - pl.col("ambiguous")) / r).alias("nogene_pct"),
        (100 * pl.col("mito_reads_exon") / ex).alias("mito_pct"),
        (100 * pl.col("ribo_reads_exon") / ex).alias("ribo_pct"),
        # share of gene-assigned reads that repeat a molecule already seen (UMIs after 1-mismatch correction)
        (100 * (1 - pl.col("umis_exon") / pl.col("umi_reads_exon").clip(lower_bound=1))).alias("dup_exon"),
        (100 * (1 - pl.col("umis_exonintron") / pl.col("umi_reads_exonintron").clip(lower_bound=1))).alias("dup_exonintron"),
    )


def qc_cells(lib):
    return np.loadtxt(f"{D}/cells/{lib}.qc_cells.txt", dtype=np.int64)


def called(lib):
    """all called cells of a library, every depth (exactly N raw reads per cell; depth 0 = all reads)"""
    return metrics(pl.read_parquet(f"{D}/percell/{lib}.called.exact.parquet")).with_columns(pl.lit(lib).alias("lib"))


def qc_exact(method, depth=None):
    """QC-passed cells of a method (libraries pooled), cut to exactly `depth` raw reads"""
    df = pl.concat([called(lib).filter(pl.col("cell").is_in(qc_cells(lib).tolist())) for lib in method["libs"]])
    return df if depth is None else df.filter(pl.col("depth") == depth)


def qc_mean(method):
    """QC-passed cells of a method at the same mean depth (every cell keeps the same share of its reads)"""
    return pl.concat([metrics(pl.read_parquet(f"{D}/percell/{lib}.qc.mean.parquet")).with_columns(pl.lit(lib).alias("lib")) for lib in method["libs"]])
