library(Seurat)
library(SeuratData)
library(SeuratDisk)
library(zellkonverter)
library(enrichR)
library(EnhancedVolcano)
library(ggVennDiagram)

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/posthoc_adata")
ad <- readH5AD("adata.h5ad")
gbm.seurat <- as.Seurat(ad, counts = "X", data = NULL)

gbm.seurat <- RenameAssays(gbm.seurat, assay.name = "originalexp", new.assay.name = "RNA")
gbm.seurat <- SCTransform(gbm.seurat, verbose = TRUE)

Idents(gbm.seurat) <- gbm.seurat$latent_leiden_0.4
c3.c7.de <- FindMarkers(gbm.seurat, ident.1 = "3", ident.2 = "7")
enrichr.genes <- DEenrichRPlot(gbm.seurat, ident.1 = '3', ident.2 = '7', max.genes = 200, enrich.database = "GO_Biological_Process_2023", return.gene.list = TRUE)
DEenrichRPlot(gbm.seurat, ident.1 = '3', ident.2 = '7', max.genes = 200, enrich.database = "GO_Biological_Process_2023")

EnhancedVolcano(c3.c7.de, lab = row.names(c3.c7.de), x = "avg_log2FC", y = "p_val_adj", title = 'Cluster 3 vs Cluster7', drawConnectors = TRUE, widthConnectors = 0.75, labSize = 6, pCutoff = 0.05, FCcutoff = 0.5)

x <- as.data.frame(enrichr.genes)
x <- x[, c("pos.GO_Biological_Process_2023.Term", "pos.GO_Biological_Process_2023.Adjusted.P.value", "pos.GO_Biological_Process_2023.Genes")]
write.table(x, file = "positive_GO_terms_3v7.tsv", row.names = FALSE, quote = FALSE, sep = "\t")

x <- as.data.frame(enrichr.genes)
x <- x[, c("neg.GO_Biological_Process_2023.Term", "neg.GO_Biological_Process_2023.Adjusted.P.value", "neg.GO_Biological_Process_2023.Genes")]
write.table(x, file = "negative_GO_terms_3v7.tsv", row.names = FALSE, quote = FALSE, sep = "\t")

c3.up <- c3.c7.de[c3.c7.de$avg_log2FC > 0, ]
c7.up <- c3.c7.de[c3.c7.de$avg_log2FC < 0, ]
c3.up <- c3.up[c3.up$p_val_adj < 0.05, ]
c7.up <- c7.up[c7.up$p_val_adj < 0.05, ]

ggVennDiagram(list(closest_genes_7$gene_name, rownames(c7.up)), category.names = c("ATAC", "RNA"))

colnames(gbm.seurat) <- gbm.seurat$barcode
gbm.seurat <- gbm.seurat[, colnames(gbm.seurat) %in% colnames(gbm.atac)]
gbm.rna <- gbm.seurat
DefaultAssay(gbm.rna) <- "RNA"
# Assuming gbm.rna and gbm.atac are your Seurat objects

# Extract SOX10 expression data
SOX10_gbm_rna <- FetchData(gbm.rna, vars = "SOX10")
SOX10_gbm_atac <- FetchData(gbm.atac, vars = "SOX10")

# Ensure both datasets have the same number of cells or use common cells
# For example, aligning by cell names
common_cells <- intersect(rownames(SOX10_gbm_rna), rownames(SOX10_gbm_atac))
SOX10_gbm_rna <- SOX10_gbm_rna[common_cells, , drop = FALSE]
SOX10_gbm_atac <- SOX10_gbm_atac[common_cells, , drop = FALSE]

# Calculate the correlation between SOX10 expression in both Seurat objects
correlation <- cor(SOX10_gbm_rna$SOX10, SOX10_gbm_atac$SOX10)

# Print the correlation value
print(correlation)
