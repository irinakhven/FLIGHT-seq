# Upstream workflow of the spatial figures (Fig. 6, Extended Data Fig. 10)

The analysis of the spatial figures starts from three tables. This folder holds the scripts that write them from the
reads and the count matrices of the two libraries of the Trekker experiment (BD113 and BD114, one section of mouse brain).

| Table | Written by | One row per | Content |
| --- | --- | --- | --- |
| `nuclei_table.csv` | `scripts/04_annotate_and_map.py` | called nucleus (43,703) | cluster, population, group, QC values, doublet score, position on the tile |
| `atlas_labels.csv` | `scripts/09_atlas_summary.py` | called nucleus | class, subclass and cluster of the Allen Whole Mouse Brain taxonomy (CCN20230722) with their bootstrapping probabilities, region |
| `check1_positions_vs_doublets.csv` | `scripts/07_checks.py` | library and number of positions | nuclei with no, one, or two or more positions, against the doublet call from expression |

SHA-256 of the tables used for the figures, the same three files as under "Saved short-read inputs" in `../README.md`:

```
c4eff923ec2a21499211b307557a7ed82cecf588129aa242517a39bead5e8f67  nuclei_table.csv
c6e20b3e225f66c92783ffc126b2560e400a645dfe9907e049f2e0f88e587ad3  atlas_labels.csv
296ced9bcabc36241343ab5a872317fbe7c094891d564432dbcf2449c7d54ad0  check1_positions_vs_doublets.csv
```

## Steps

| Step | Script | What it does |
| --- | --- | --- |
| 1 | `01_prepare_tag_reads.py` | Keeps the read pairs of a spatial-barcode library that carry the Trekker linker in read 2. Where the linker lies further into the read, behind a copy of the amplification primer, the leading bases are removed (`--rescue-shifted`). Run once per FASTQ pair; the files of the two sequencing runs are then concatenated per library. |
| 2 | `02_run_trekker.sh` | Positions the nuclei of one library with the Trekker pipeline of Takara Bio (v1.4.6, Docker image `tbusaspatial/trekker:v1.4.6`). |
| 3 | `03_cluster.py` | Clusters the called nuclei of both libraries together from the RSEC molecule counts of the BD Rhapsody Sequence Analysis Pipeline: Scrublet per library, 3,000 highly variable genes, 40 principal components, 15 neighbours, Leiden at resolution 1.5. Positions are not used. |
| 4 | `04_annotate_and_map.py` | Names the clusters with `cluster_annotation.tsv` (cluster, population, group, evidence), joins the positions and writes `nuclei_table.csv`. |
| 5 | `07_checks.py` | Counts nuclei by number of positions and compares them with the doublet call: `check1_positions_vs_doublets.csv`. |
| 6 | `08_atlas_mapping.sh` | Labels every called nucleus with the Allen Whole Mouse Brain taxonomy, locally, with cell_type_mapper (Allen Institute, version 1.7.5, commit 5c49988; hierarchical mapping, default settings). Reference files `mouse_markers_230821.json` and `precomputed_stats_ABC_revision_230821.h5` from https://allen-brain-cell-atlas.s3-us-west-2.amazonaws.com/mapmycells/WMB-10X/20240831/ |
| 7 | `09_atlas_summary.py` | Joins the labels to the nuclei, calls a label confident when the class was chosen in at least 70% of the 100 bootstrap rounds, and writes `atlas_labels.csv`. |

## Commands, in order

```
# tag reads, once per FASTQ pair, then one file per library
python3 scripts/01_prepare_tag_reads.py --r1 <R1.fastq.gz> --r2 <R2.fastq.gz> --out-prefix tag_reads/<library>_<run> --rescue-shifted
cat tag_reads/BD113_<run 1>_tag_R1.fastq.gz tag_reads/BD113_<run 2>_tag_R1.fastq.gz > tag_reads/BD113_both_tag_R1.fastq.gz   # same for R2 and for BD114

# positions
bash scripts/02_run_trekker.sh BD113_both BD113 tag_reads/BD113_both_tag_R1.fastq.gz tag_reads/BD113_both_tag_R2.fastq.gz
bash scripts/02_run_trekker.sh BD114_both BD114 tag_reads/BD114_both_tag_R1.fastq.gz tag_reads/BD114_both_tag_R2.fastq.gz

# clusters, names, nuclei_table.csv
python scripts/03_cluster.py 1.5
python scripts/04_annotate_and_map.py final \
    trekker_out/BD113_both/<date>_BD113_both/trekker_BD113_both/output/BD113_both_Location_ConfPositionedNuclei.csv \
    trekker_out/BD114_both/<date>_BD114_both/trekker_BD114_both/output/BD114_both_Location_ConfPositionedNuclei.csv

# check1_positions_vs_doublets.csv
python scripts/07_checks.py final trekker_out/BD113_both/<date>_BD113_both/trekker_BD113_both \
    trekker_out/BD114_both/<date>_BD114_both/trekker_BD114_both

# atlas_labels.csv
bash scripts/08_atlas_mapping.sh
python scripts/09_atlas_summary.py final 0.7
```

## Inputs

- Reads of the spatial-barcode libraries of BD113 and BD114, two sequencing runs each: NCBI SRA, BioProject PRJNA1575622, BioSample SAMN66186800.
- Count matrices of the BD Rhapsody Sequence Analysis Pipeline 3.0 for both libraries (RSEC molecules per cell: `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`), in `input/bd_pipe/<library>/`.
- The bead file of the Trekker tile and the pipeline scripts, both from Takara Bio.

## Software

Python 3.12.2, Scanpy 1.12.6, anndata 0.13.5, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, scikit-learn 1.9.1, leidenalg 0.12.0,
igraph 1.0.0, Matplotlib 3.11.2; Trekker pipeline v1.4.6; cell_type_mapper 1.7.5.

The scripts expect the layout of the commands above under one working folder. The two shell scripts set that folder in
their line `W=...`; change it to yours.
