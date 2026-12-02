library(Signac)
library(Seurat)
library(SeuratWrappers)
library(monocle3)
library(Matrix)
library(ggplot2)
library(patchwork)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_filtered.RDS")

gbm.cds <- as.cell_data_set(gbm.atac)
gbm.cds <- cluster_cells(gbm.cds, reduction_method = "UMAP")
gbm.cds <- learn_graph(gbm.cds, use_partition = TRUE)
gbm.cds <- order_cells(gbm.cds)
plot_cells(gbm.cds, graph_label_size = 8, cell_size = 1, trajectory_graph_segment_size = 4)

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
malig.signac <- readRDS("malignant.signac.RDS")

