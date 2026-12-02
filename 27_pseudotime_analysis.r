library(Signac)
library(Seurat)
library(ggplot2)
library(patchwork)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_filtered_pseudotime.RDS")

FeaturePlot(gbm.atac, features = "pseudotime", pt.size = 3) + scale_color_viridis_c()

setwd("/media/styounes/SData/MEGA/spatial_atac_pseudotime/")
samples <- unique(gbm.atac$sample_id)
for(sample in samples){
    working.atac <- gbm.atac[, gbm.atac$sample_id == sample]
    plot <- FeaturePlot(working.atac, features = "pseudotime", reduction = "spatial", pt.size = 1.5) + labs(title = sample) + scale_color_viridis_c()
    ggsave(sprintf("%s_pseudotime_spatial.jpg", sample), plot, width =5, height = 5)
}

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
malig.signac <- readRDS("malignant.signac.pseudotime.RDS")
FeaturePlot(malig.signac, features = "pseudotime", pt.size = 3) + scale_color_viridis_c()
FeaturePlot(malig.signac, features = c("PDGFRB"), pt.size = 3)

FeaturePlot(malig.signac, features = c("SOX2"), pt.size = 3)

DimPlot(malig.signac, group.by = "sample_id", pt.size = 3)
