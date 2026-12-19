# Splice-chain matrix analysis

This is a parallel analysis. It does not replace or overwrite the existing
transcript-model matrices.

## What is collapsed

- Multi-exon transcripts are one unit when chromosome, strand and the complete
  snapped intron chain are identical. Differences confined to the 5′ and/or 3′
  outer ends are removed.
- Monoexonic transcripts have no intron chain. They are one unit only when they
  overlap on the same chromosome and strand. Their chain unit uses the
  union interval and disables the usual 100-bp monoexon 3′-end cap, so an outer-
  end difference cannot recreate the distinction that was deliberately removed.
- If identical structures carry different gene labels, all labels are retained
  in `chain_genes`; the matrix still has one observable genomic chain row.
- In the joint catalogue, all FLIGHTcollapse and GENCODE models are retained for
  the collapse step. If a chain contains both sources, a FLIGHTcollapse model is
  chosen as its representative. The source class is still written as `shared`
  so matrix mass is not misleadingly credited to only one catalogue.

The representative is needed only to provide a concrete exon span for the
best-match recovery pass. Exact-pass assignment is determined by the chain and
is unaffected by the representative's outer ends.

## Counting

The resulting chain GTF is passed to the established two-pass counter:

1. exact splice-chain matching (with the separate monoexon track);
2. best-match recovery for reads not assigned in pass 1.

Because the catalogue is collapsed before counting, UMI correction occurs per
cell and per chain. This prevents one molecule from being counted twice merely
because its reads selected different 3′/5′ variants of the same chain.

## Run

```bash
cd 00_preprocessing/05_hybrid_splice_chain_matrix

# Both GENCODE-only and joint chain matrices
./run_chain_matrices.sh all data/organoid_chain_matrices

# Complete 20-sample organoid cohort (recommended launcher)
./start_all_organoid_chain_matrices.sh

# One sample from a selected manifest
SAMPLE=BD69 MANIFEST=/path/to/samples.tsv ./run_chain_matrices.sh all data/organoid_chain_matrices

# The four recently completed samples, reusing their existing barcode indices
MANIFEST=$PWD/samples_late_four_chain.tsv \
EXISTING_CACHE_ROOT=data/retinal_organoid_minimap2/postprocess_BD69_BD182c_BD186a_1419_20261116 \
./run_chain_matrices.sh all data/retinal_organoid_minimap2/chain_matrices_late_four

# Dry-run / command audit
DRY_RUN=1 SAMPLE=BD69 ./run_chain_matrices.sh all data/organoid_chain_matrices

# Validate every selected input without starting the analysis
PREFLIGHT_ONLY=1 MANIFEST=$PWD/samples_all_organoids_chain.tsv \
  ./run_chain_matrices.sh all data/retinal_organoid_minimap2/chain_matrices_all_organoids
```

`MANIFEST` accepts the original six columns plus an optional seventh cache path:

```text
sample  barcode_tsv  bam  fc_gtf  fc_models  fc_support  umi_index
```

The seventh column lets a mixed-cohort run reuse caches stored in different
pipeline roots. The runner validates a supplied cache before using it. Completed
matrix outputs are validated and skipped, so rerunning the same command resumes
at the first incomplete sample/stage.

`samples_all_organoids_chain.tsv` contains the complete 20-sample cohort:
BD166b, BD174a, BD176c, BD178b, BD67, BD70, BD14, BD45, BD46, BD_FL,
BD117c, BD132, BD154, BD180c, 10x_FL, 10x_SC, BD69, BD182c, BD186a and
1419. Nineteen barcode/UMI indices are reused; BD_FL's index is built into its
output directory on first use. The launcher prevents two jobs from writing the
same output root and records a timestamped log under `logs/`.

## Catalogue audit files

For each collapsed catalogue, the pipeline writes:

- `*.gtf`: one representative record per chain unit;
- `*_chain_members.tsv`: every original transcript-to-chain mapping;
- `*_chain_metadata.tsv`: representative, source class, end range and members;
- `*_chain_collapse_summary.txt`: input/output and collapse statistics.

Matrix output filenames retain the counter's historical `isoform` wording for
compatibility, but each matrix row ID is an `SC_*` spliced-chain unit or an
`ME_*` monoexon-overlap unit.
