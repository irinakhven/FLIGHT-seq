# 10x PacBio retinal-organoid matrix pipeline

This workflow builds the missing GENCODE v49 gene, GENCODE v49 two-pass
isoform, and joint GENCODE v49 + FlightCollapse matrices for `10x_FL` and
`10x_SC`.

## Existing work that is reused

The workflow intentionally does **not** identify barcodes, trim, deduplicate,
or rerun FlightCollapse.

| Sample | Deduplicated aligned BAM | Molecule table | FlightCollapse 0.6.3 |
|---|---|---|---|
| 10x_FL | `data/retinal_organoid_minimap2/aligned/10x_FL.dedup.minimap2_allweeks_junc.aligned.bam` | `data/10x_FL_gtf/10x_FL_dedupkeyed_barcode_umi.tsv` | `data/flightcollapse_dev/runs_063/organoids/10x_FL` |
| 10x_SC | `data/retinal_organoid_minimap2/aligned/10x_SC.dedup.minimap2_allweeks_junc.aligned.bam` | `data/10x_SC_gtf/10x_SC_dedupkeyed_barcode_umi.tsv` | `data/flightcollapse_dev/runs_063/organoids/10x_SC` |

The large `data/10x_{FL,SC}_gtf/10x_{FL,SC}.dedup.bam` files are unmapped
molecule BAMs and are not matrix inputs. The earlier `*_barcodes*.tsv` tables
are keyed by original PacBio read names, whereas the aligned deduplicated BAMs
are keyed as `molecule/<id>`. The `*_dedupkeyed_barcode_umi.tsv` tables are the
correct pairing and resolve 100% of sampled BAM read names.

Both dedup-keyed tables contain 16-nt 10x cell barcodes and 12-nt UMIs. They
already have compact FlightCollapse indexes. The runner validates these facts,
the BAM sort/index/health, exact input paths recorded by FlightCollapse, and
the completed 0.6.3 post-hoc configuration before starting.

## Missing stages

1. Best-match gene matrix against GENCODE v49.
2. GENCODE v49 isoform matrix: exact snapped splice-chain assignment followed
   by best-match fallback for reads left unassigned.
3. Joint catalogue and matrix using the existing FlightCollapse 0.6.3 GTF,
   models table, and support table plus GENCODE v49.

The original gene builder requires a redundant `barcode_umi` column. The local
`gene_matrix_builder_10x.py` adapter accepts the native three-column table and
changes only its loader. All gene assignment, molecule counting, and output
logic is imported unchanged from the established builder.

## Commands

```bash
PIPE=00_preprocessing/01_lima_refine_minimap2/10x_pacbio_pipeline/run_10x_pacbio_matrices.sh

bash "$PIPE" check
bash "$PIPE" run
bash "$PIPE" status
```

The default output root is
`data/retinal_organoid_minimap2/postprocess_10x_20261012`. Both samples run in
parallel by default. Every stage writes to a temporary directory and is moved
into its final location only after output validation, making VM-interrupted
runs straightforward to resume.
