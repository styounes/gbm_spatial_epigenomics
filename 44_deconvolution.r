library(Seurat)
library(Signac)
library(SpatialExperiment)
library(SingleCellExperiment)
library(spacexr)
library(tidyr)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(pheatmap)

library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomicRanges)
library(patchwork)
library(stringr)
library(future)
library(BiocParallel)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)
future.seed = TRUE

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
spatial.signac <- readRDS("spatial_gbm_seurat_objects_filtered.RDS")
DefaultAssay(spatial.signac) <- "peaks"
spatial.signac[["chromvar"]] <- NULL
spatial.signac[["RNA"]] <- NULL

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
sn.signac <- readRDS("combined_snATAC_multiome_signac_analyzed.RDS")
sox10.ga <- sn.signac[["RNA"]]@data["SOX10",]
sn.signac$gbm_state <- ifelse(sn.signac$celltype == "Glioblastoma", sox10.ga > 0.5, sn.signac$celltype)
sn.signac$cell_type <- ifelse(sn.signac$celltype != "Glioblastoma", sn.signac$celltype, 
                              ifelse(sn.signac$gbm_state, "Glioblastoma, OPC-like", "Glioblastoma, MES-like"))
sn.signac$cell_type <- ifelse(sn.signac$cell_type == "Myelinating oligodendrocyte", "Oligodendrocyte", sn.signac$cell_type)
DefaultAssay(sn.signac) <- "ATAC"
sn.signac[["chromvar"]] <- NULL
sn.signac[["RNA"]] <- NULL

peaks_spatial <- granges(spatial.signac)
peaks_sn <- granges(sn.signac)
all_peaks <- GenomicRanges::reduce(c(peaks_spatial, peaks_sn))
all_peaks <- all_peaks[width(all_peaks) < 10000 & width(all_peaks) > 20]

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_complete.RDS")

x <- colnames(spatial.signac) 
y <- paste(word(x, sep = "_"), "-1", "_", word(x, start = 2, sep = "_"), sep = "")
colnames(spatial.signac) <- y

sn_counts <- FeatureMatrix(fragments = Fragments(sn.signac), features = all_peaks, cells = colnames(sn.signac))
spatial_counts <- FeatureMatrix(fragments = Fragments(gbm.atac), features = all_peaks, cells = colnames(spatial.signac))

sn.signac[["ATAC"]] <- CreateChromatinAssay(sn_counts, fragments = Fragments(sn.signac))
spatial.signac[["ATAC"]] <- CreateChromatinAssay(spatial_counts, fragments = Fragments(gbm.atac))
DefaultAssay(sn.signac) <- "ATAC"
DefaultAssay(spatial.signac) <- "ATAC"
spatial.signac[["peaks"]] <- NULL

setwd("/media/styounes/SData/projects/spatial_gbm/data/deconvolution")
saveRDS(sn.signac, file = "sn.signac.RDS")
saveRDS(spatial.signac, file = "spatial.signac.RDS")

#####Running RCTD#####
setwd("/media/styounes/SData/projects/spatial_gbm/data/deconvolution")
sn.signac <- readRDS(file = "sn.signac.RDS")
spatial.signac <- readRDS(file = "spatial.signac.RDS")

sn.signac <- RunTFIDF(sn.signac)
total_peaks <- nrow(sn.signac)
n_desired <- 20000
q_cutoff <- (1 - (n_desired / total_peaks)) * 100

sn.signac <- FindTopFeatures(sn.signac, min.cutoff = paste("q", q_cutoff, sep = ""))
var.features <- VariableFeatures(sn.signac)[1:20000]

#DefaultAssay(sn.signac) <- "ATAC"
#pfm <- getMatrixSet(x= JASPAR2020, opts = list(species = 9606, all_versions = FALSE))
#sn.signac <- AddMotifs(sn.signac, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)
#sn.signac <- RunChromVAR(object = sn.signac, genome = BSgenome.Hsapiens.UCSC.hg38)

#setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
#saveRDS(sn.signac, "combined_snATAC_multiome_signac_analyzed.RDS")

seurat_to_spe <- function(seu_subset, sample_id) {
  # Usually one image per sample after subsetting
  if (length(seu_subset@images) != 1) {
    stop("Expected exactly one image in the subsetted Seurat object for sample: ", sample_id)
  }
  
  seu_subset <- DietSeurat(seu_subset)
  img_id <- names(seu_subset@images)[1]  # e.g. "slice1", "sampleX", etc.
  
  # Convert to SCE first (transfers assays, reductions, colData, etc.)
  sce <- as.SingleCellExperiment(seu_subset)
  
  # Extract spatial coordinates using the recommended Seurat method
  # Returns a data.frame with imagerow/imagecol (pixel space) by default
  coords_df <- GetTissueCoordinates(seu_subset)
  
  # Convert to matrix (SpatialExperiment expects numeric matrix with rownames = cell/spot names)
  spatialCoords <- as.matrix(coords_df[, c("x", "y")])
  rownames(spatialCoords) <- rownames(coords_df)
  img <- SpatialExperiment::SpatialImage(x = as.raster(seu_subset@images[[img_id]]@image))

  # Build imgData (one row per image/sample)
  img_df <- DataFrame(
    sample_id   = sample_id,
    image_id    = img_id,
    data        = I(list(img)),
    scaleFactor = seu_subset@images[[img_id]]@scale.factors$lowres  # or hires/fullres
  )
  sce <- sce[,colnames(sce) %in% rownames(spatialCoords)]
  # Create SpatialExperiment
  spe <- SpatialExperiment(
    assays       = assays(sce),
    rowData      = rowData(sce),
    colData      = colData(sce),
    metadata     = metadata(sce),
    reducedDims  = reducedDims(sce),
    altExps      = altExps(sce),
    spatialCoords = spatialCoords,
    sample_id    = sample_id,
    imgData      = img_df
  )
  
  # Common additions for Visium-like data
  spe$in_tissue <- 1L           # or extract from metadata/seu_subset if available (e.g., tissue == 1)
  spe$sample_id <- sample_id
  
  return(spe)
}

sample_col <- "sample_id"           # ← CHANGE THIS to match your object
all_samples <- unique(spatial.signac[[sample_col]][[1]])  # vector of sample IDs

spe_list <- lapply(all_samples, function(current_sample) {
  message("Processing sample: ", current_sample)
  seu_subset <- spatial.signac[var.features,spatial.signac$sample_id == current_sample]
  seurat_to_spe(seu_subset, sample_id = current_sample)
})

spatial.sce <- Reduce(cbind, spe_list)
sn.sce <- as.SingleCellExperiment(sn.signac[var.features,])

gc()
rctd_data <- createRctd(spatial.sce, sn.sce, cell_type_col = "cell_type", fc_cutoff = 0, gene_cutoff = 0, fc_cutoff_reg = 0, gene_cutoff_reg = 0, UMI_min = 0)
decon.res <- runRctd(rctd_data, rctd_mode = "multi", max_cores = 6, max_multi_types = 7)
saveRDS(decon.res, file = "decon.res.RDS")
#saveRDS(decon.res, file = "decon.res.dt10.ct2.5RDS")