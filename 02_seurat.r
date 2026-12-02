library(Seurat)
library(SeuratWrappers)
library(SeuratDisk)
library(stringr)
library(loomR)
library(dplyr)
library(harmony)
library(biomaRt)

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

gbm.seurat <- NormalizeData(gbm.seurat)
gbm.seurat <- ScaleData(gbm.seurat)
gbm.seurat <- FindVariableFeatures(gbm.seurat, selection.method = "vst", nfeatures = 2000)
gbm.seurat <- RunPCA(gbm.seurat)
gbm.seurat <- RunUMAP(gbm.seurat, dims = 1:20)
gbm.seurat <- FindNeighbors(gbm.seurat, dims = 1:20)
gbm.seurat <- FindClusters(gbm.seurat)

gbm.seurat$cluster_str <- paste(gbm.seurat$sample_id, "cluster", gbm.seurat$seurat_clusters, sep = "_")
gbm.seurat <- CellCycleScoring(gbm.seurat, g2m.features = cc.genes$g2m.genes, s.features = cc.genes$s.genes)

if(sample_name == "SM4664") {
  colnames(gbm.seurat) <- paste(colnames(gbm.seurat), "1", sep = "_")
} else if(sample_name == "SM4520") {
  colnames(gbm.seurat) <- paste(colnames(gbm.seurat), "2", sep = "_")
} else if(sample_name == "SM4486") {
  colnames(gbm.seurat) <- paste(colnames(gbm.seurat), "3", sep = "_")
}

setwd("/media/styounes/SData/projects/spatial_gbm/data")
gbm.seurat[["RNA3"]] <- as(object = gbm.seurat[["Spatial"]], Class = "Assay")
DefaultAssay(gbm.seurat) <- "RNA3"
gbm.seurat[["Spatial"]] <- NULL
gbm.seurat <- RenameAssays(object = gbm.seurat, RNA3 = 'Spatial')
SaveH5Seurat(gbm.seurat, filename = paste(sample_name, "_rna.h5seurat", sep = ""), overwrite = TRUE)
Convert(paste(sample_name, "_rna.h5seurat", sep = ""), dest = "h5ad", overwrite = TRUE)

return(gbm.seurat)
}

sm4664 <- seurat_spatial_rna_analysis("SM4664")
sm4520 <- seurat_spatial_rna_analysis("SM4520")
sm4486 <- seurat_spatial_rna_analysis("SM4486")
gbm.seurat <- merge(sm4664, c(sm4520, sm4486))
