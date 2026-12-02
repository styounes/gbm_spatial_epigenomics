library(Seurat)
library(SeuratWrappers)
library(SeuratDisk)
library(stringr)
library(loomR)
library(dplyr)
library(harmony)
library(biomaRt)
library(future)
library(EnhancedVolcano)
library(ggVennDiagram)
library(enrichR)

plan("multicore", workers = 28)
options(future.globals.maxSize = 100 * 1024 ^ 3)
future.seed = 42

seurat_spatial_rna_analysis <- function(sample_name) {
    
  setwd(paste("/media/styounes/WData/Bioinformatics/spatial_gbm/analysis/", sample_name, sep = ""))
  
  gbm.table <- read.table(paste(sample_name, "_stdata.tsv", sep = ""))
  barcodes <- read.table(paste("../../data/", sample_name, "/", sample_name, "_spatial/tissue_positions_list.csv", sep = ""), sep = ",")
  colnames(barcodes) <- c("barcode", "on_tissue", "tixel_row", "tixel_column", "y_coordinate", "x_coordinate")
  row.names(barcodes) <- barcodes$barcode
  barcodes <- barcodes[ , 2:6]
  
  barcodes_st <- read.table(paste("../../data/", sample_name, "/barcodes_stpipeline.txt", sep = ""))
  colnames(barcodes_st) <- c("barcode", "tixel_row", "tixel_column")
  barcodes_st$coordinates <- paste(barcodes_st$tixel_row, "x", barcodes_st$tixel_column, sep = "")
  row.names(barcodes_st) <- barcodes_st$coordinates
  
  oldnames <- row.names(gbm.table)
  newnames <- character()
  for(i in 1:length(oldnames)){
    newnames[i] <- barcodes_st[oldnames[i], "barcode"]
  }
  row.names(gbm.table) <- newnames
  
  ensembl_gene_ids <- colnames(gbm.table)
  ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  gene_info <- getBM(attributes = c('ensembl_gene_id', 'external_gene_name'), filters = 'ensembl_gene_id', values = ensembl_gene_ids, mart = ensembl)
  row.names(gene_info) <- gene_info$ensembl_gene_id
  
  oldnames <- colnames(gbm.table)
  newnames <- character()
  gene <- character()
  for(i in 1:length(oldnames)){
    gene[i] <- gene_info[oldnames[i], "external_gene_name"]
    if(is.na(gene[i])) {
      newnames[i] <- oldnames[i]
    } else if(gene[i] == "") {
      newnames[i] <- oldnames[i]
    } else {
      newnames[i] <- gene[i]
    }
  }
  colnames(gbm.table) <- newnames
  
  gbm.table <- gbm.table[sort(row.names(gbm.table)),]
  barcodes <- barcodes[sort(row.names(barcodes)), ]
  gbm.table <- t(as.sparse(gbm.table))
  gbm.table <- gbm.table[unique(row.names(gbm.table)), ]
  
  gbm.seurat <- CreateSeuratObject(counts = gbm.table, assay = "Spatial")
  gbm.seurat$on_tissue <- as.logical(barcodes$on_tissue)
  gbm.seurat$spatial_coordinate_row <- barcodes$tixel_row
  gbm.seurat$spatial_coordinate_column <- barcodes$tixel_column
  gbm.seurat <- gbm.seurat[, gbm.seurat$on_tissue]
  
  image <- Read10X_Image(image.dir = paste("../../data/", sample_name, "/", sample_name, "_spatial", sep = ""))
  DefaultAssay(gbm.seurat = image) <- "Spatial"
  gbm.seurat[["slice1"]] <- image
  
  gbm.seurat$sample_id <- sample_name
  
  if(sample_name == "SM4664") {
    colnames(gbm.seurat) <- paste(colnames(gbm.seurat), "1", sep = "_")
  } else if(sample_name == "SM4520") {
    colnames(gbm.seurat) <- paste(colnames(gbm.seurat), "2", sep = "_")
  } else if(sample_name == "SM4486") {
    colnames(gbm.seurat) <- paste(colnames(gbm.seurat), "3", sep = "_")
  }
  
  return(gbm.seurat)
}

sm4664 <- seurat_spatial_rna_analysis("SM4664")
sm4520 <- seurat_spatial_rna_analysis("SM4520")
sm4486 <- seurat_spatial_rna_analysis("SM4486")
gbm.seurat <- merge(sm4664, c(sm4520, sm4486))

setwd("/media/styounes/SData/projects/spatial_gbm/data")
cluster.table <- read.table("nichecompass_clusters.csv", header = TRUE, sep = ",")
cluster.table <- cluster.table[, c(2, 3)]
gbm.seurat <- gbm.seurat[, cluster.table$barcode]
row.names(cluster.table) <- cluster.table$barcode
cluster.table <- cluster.table[colnames(gbm.seurat), ]
gbm.seurat$niche <- cluster.table$nichecompass_cluster

gbm.seurat <- SCTransform(gbm.seurat, verbose = TRUE, assay = "Spatial")
gbm.seurat <- RunPCA(gbm.seurat, verbose = TRUE)
gbm.seurat <- RunUMAP(gbm.seurat, verbose = TRUE, reduction = 'pca', dims = 1:30)
gbm.seurat <- FindNeighbors(gbm.seurat, dims = 1:30)
gbm.seurat <- FindClusters(gbm.seurat, dims = 1:30)

DimPlot(gbm.seurat, reduction = "umap", group.by = "sample_id", pt.size = 3)
DimPlot(gbm.seurat, group.by = "niche", pt.size = 3)

slot(object = gbm.seurat@assays$SCT@SCTModel.list[[2]], name="umi.assay")<-"Spatial"
slot(object = gbm.seurat@assays$SCT@SCTModel.list[[3]], name="umi.assay")<-"Spatial"
gbm.seurat <- PrepSCTFindMarkers(gbm.seurat, verbose = TRUE, assay = "SCT")
Idents(gbm.seurat) <- gbm.seurat$niche

gbm.seurat <- readRDS("nichecompass_spatialRNA_samples_seurat_object.RDS")

all.markers <- FindAllMarkers(gbm.seurat, only.pos = TRUE)
all.markers <- all.markers[all.markers$p_val_adj < 0.05,]

c37.c0 <- FindMarkers(gbm.seurat, ident.1 = c("3", "7"), ident.2 = "0")
c3.7 <- FindMarkers(gbm.seurat, ident.1 = "3", ident.2 = "7")

library(EnhancedVolcano)
library(ggVennDiagram)
library(ggplot2)

EnhancedVolcano(c37.c0, lab = row.names(c37.c0), x = "avg_log2FC", y = "p_val_adj", title = 'Clusters 3 and 7 vs Cluster 0', drawConnectors = TRUE, widthConnectors = 0.75, labSize = 6, FCcutoff = 0.5)
enrichr.genes <- DEenrichRPlot(gbm.seurat, ident.1 = c("3", "7"), ident.2 = '0', max.genes = 200, enrich.database = "GO_Biological_Process_2023", return.gene.list = TRUE)
DEenrichRPlot(gbm.seurat, ident.1 = c("3", "7"), ident.2 = '0', max.genes = 200, enrich.database = "GO_Biological_Process_2023")
x <- as.data.frame(enrichr.genes)
x <- x[, c("pos.GO_Biological_Process_2023.Term", "pos.GO_Biological_Process_2023.Adjusted.P.value", "pos.GO_Biological_Process_2023.Genes")]
write.table(x, file = "positive_GO_terms_innerv0.csv", row.names = FALSE, quote = FALSE, sep = ",")
x <- as.data.frame(enrichr.genes)
x <- x[, c("neg.GO_Biological_Process_2023.Term", "neg.GO_Biological_Process_2023.Adjusted.P.value", "neg.GO_Biological_Process_2023.Genes")]
write.table(x, file = "negative_GO_terms_innerv0.csv", row.names = FALSE, quote = FALSE, sep = ",")

EnhancedVolcano(c3.7, lab = row.names(c3.7), x = "avg_log2FC", y = "p_val_adj", title = 'Clusters 3 vs Cluster 7', drawConnectors = TRUE, widthConnectors = 0.75, labSize = 6, pCutoff = 0.05, FCcutoff = 0.5)
DEenrichRPlot(gbm.seurat, ident.1 = "3", ident.2 = '7', max.genes = 200, enrich.database = "GO_Biological_Process_2023")

VlnPlot(gbm.seurat, features = "nCount_Spatial")

inner.up <- c37.c0[c37.c0$avg_log2FC > 0, ]
inner.up <- inner.up[inner.up$p_val_adj < 0.05, ]

outer.up <- c37.c0[c37.c0$avg_log2FC < 0, ]
ggVennDiagram(list(closest_genes_inner$gene_name, rownames(inner.up)), category.names = c("ATAC_inner", "RNA_inner"), label_size = 18) + 
    theme(text = element_text(size = 20)) +
    labs(title = "Inner Nest", subtitle = "Differential peaks and genes overlap") +
    scale_x_continuous(expand = expansion(mult = .2))

ggVennDiagram(list(closest_genes_outer$gene_name, rownames(outer.up)), category.names = c("ATAC_outer", "RNA_outer"), label_size = 18) + 
    theme(text = element_text(size = 20)) +
    labs(title = "Outer Nest", subtitle = "Differential peaks and genes overlap") +
    scale_x_continuous(expand = expansion(mult = .2))

common.inner <- intersect(closest_genes_inner$gene_name, rownames(inner.up))
common.outer <- intersect(closest_genes_outer$gene_name, rownames(outer.up))

common.inner.go <- enrichGO(gene = common.inner,
                keyType = "SYMBOL",
                OrgDb = org.Hs.eg.db,
                ont = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                qvalueCutoff = 0.05,
                readable = TRUE)
barplot(common.inner.go, showCategory = 10)

