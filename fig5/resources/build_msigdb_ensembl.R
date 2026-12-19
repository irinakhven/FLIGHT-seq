args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("usage: Rscript build_msigdb_ensembl.R sysdata.rda output.gmt.gz")
}

db <- new.env(parent = baseenv())
load(args[1], envir = db)
categories <- c("GO:BP", "GO:CC", "GO:MF", "CP:REACTOME", "CP:KEGG")
catalogue <- db$msigdbr_genesets
catalogue <- catalogue[catalogue$gs_subcat %in% categories, ]
members <- db$msigdbr_geneset_genes
set <- match(members$gs_id, catalogue$gs_id)
gene <- db$msigdbr_genes$human_ensembl_gene[match(members$gene_id, db$msigdbr_genes$gene_id)]
keep <- !is.na(set) & !is.na(gene) & nzchar(gene)
by_set <- split(gene[keep], catalogue$gs_name[set[keep]])
category <- setNames(catalogue$gs_subcat, catalogue$gs_name)

if (length(by_set) != 12203L) {
    stop("Expected 12,203 gene sets in the msigdbr 7.5.1 export")
}

out <- gzfile(args[2], open = "wt")
for (name in names(by_set)) {
    writeLines(paste(c(name, category[[name]], sort(unique(by_set[[name]]))), collapse = "\t"), out)
}
close(out)
