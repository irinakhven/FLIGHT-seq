# Per-cell metadata (cell type labels, QC-passed cells) of the two Seurat objects of Hahaut et al. 2022.
# usage: Rscript 06a_export_paper_metadata.R PAPER2022_DIR
suppressPackageStartupMessages(library(Seurat))
d <- commandArgs(trailingOnly = TRUE)[1]
x <- readRDS(file.path(d, "ORGANOIDS.all.ssce.rds"))            # FLASH-seq, 1,281 cells
write.csv(x@meta.data, file.path(d, "flash_all_ssce_coldata.csv"))
y <- readRDS(file.path(d, "ORGANOIDS_10x.processed.rds"))       # 10x v3.1, 5,561 cells
write.csv(y@meta.data[, c("nCount_RNA", "nFeature_RNA", "percent.mito", "isDoublet", "seurat_clusters", "cell_type")],
          file.path(d, "tenx_w18_processed_meta.csv"))
