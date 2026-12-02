library(Seurat)
library(SeuratWrappers)
library(SeuratDisk)
library(stringr)
library(loomR)
library(dplyr)
library(harmony)
library(biomaRt)
library(ggplot2)
library(dplyr)
library(patchwork)

setwd('/media/styounes/SData/projects/spatial_gbm/data/spatial_trancriptomic_Ravi/10XVisium')

file.list <- list.files()
file.list <- file.list[startsWith(file.list, "#UK")]
file.list <- paste(file.list, "/outs/", sep = "")

seurat.list <- list()
for(sample in file.list) {
    seurat.working <- Load10X_Spatial(data.dir = sample, slice = str_remove(word(sample, start = 1, sep = "/"), "#"))
    seurat.working$sample_id <- str_remove(word(sample, start = 1, sep = "/"), "#")
    seurat.list <- c(seurat.list, list(seurat.working))
}

x <- seurat.list[[15]]
count_data <- GetAssayData(x, assay = "Spatial", slot = "counts") 
zero_counts_cells <- colSums(count_data) == 0
x <- subset(x, cells = colnames(count_data)[!zero_counts_cells])
seurat.list[[15]] <- x

x <- seurat.list[[17]]
count_data <- GetAssayData(x, assay = "Spatial", slot = "counts") 
zero_counts_cells <- colSums(count_data) == 0
x <- subset(x, cells = colnames(count_data)[!zero_counts_cells])
seurat.list[[17]] <- x

gbm.seurat <- merge(x = seurat.list[[1]], y = seurat.list[2:length(seurat.list)])
tissuetype <- character()
for(i in 1:length(gbm.seurat$sample_id)){
    sample <- gbm.seurat$sample_id[i]
    if(str_detect(sample, "_C_")){
        tissuetype[i] <- "Normal Cortex"
    } else if(str_detect(sample, "_T_")){
        tissuetype[i] <- "Tumor"
    } else if(str_detect(sample, "_TC_")){
        tissuetype[i] <- "Tumor Core"
    } else if(str_detect(sample, "_TI_")){
        tissuetype[i] <- "Tumor Infiltrating"
    } else if(str_detect(sample, "_IDH_")){
        tissuetype[i] <- "IDH Tumor"
    }
}
gbm.seurat$tissue_type <- tissuetype
sox10.markers <- read.csv("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/sox10.markers.snATAC.csv")
sox10.negative <- read.csv("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/other.markers.snATAC.csv")
sox10.markers <- sox10.markers$gene
sox10.negative <- sox10.negative$gene

gbm.seurat <- SCTransform(gbm.seurat, verbose = TRUE, assay = "Spatial")
DefaultAssay(gbm.seurat) <- "SCT"
gbm.seurat <- RunPCA(gbm.seurat, assay = "SCT", verbose = TRUE)
gbm.seurat <- FindNeighbors(gbm.seurat, dims = 1:30, reduction = "pca")
gbm.seurat <- FindClusters(gbm.seurat, verbose = FALSE)
gbm.seurat <- RunUMAP(gbm.seurat, dims = 1:30)

DimPlot(gbm.seurat, reduction = "umap", group.by = "sample_id", pt.size = 1)
FeaturePlot(gbm.seurat, reduction = "umap", features = "SOX10", pt.size = 1.25)
FeaturePlot(gbm.seurat, reduction = "umap", features = "VEGFA", pt.size = 1.25)
FeaturePlot(gbm.seurat, reduction = "umap", features = "EGFR", pt.size = 1.25)

DefaultAssay(gbm.seurat) <- "Spatial"
gbm.seurat <- NormalizeData(gbm.seurat, verbose = TRUE)

gbm.seurat[["joined_spatial"]] <- JoinLayers(gbm.seurat[["Spatial"]])
DefaultAssay(gbm.seurat) <- "joined_spatial"
gbm.seurat <- AddModuleScore(gbm.seurat, features = list(sox10.markers), assay = "joined_spatial", name = "SOX10_Positive_Markers")
gbm.seurat <- AddModuleScore(gbm.seurat, features = list(sox10.negative), assay = "joined_spatial", name = "SOX10_Negative_Markers")

image.names <- str_remove(word(file.list, start = 1, sep = "/"), "#")
names(gbm.seurat@images) <- image.names

SpatialFeaturePlot(gbm.seurat, features = c("SOX10", "VEGFA"), ncol = 12, image.alpha = 0, pt.size.factor = 5)
SpatialFeaturePlot(gbm.seurat, features = "SOX10_Positive_Markers1", ncol = 12, image.alpha = 0, pt.size.factor = 5)
SpatialFeaturePlot(gbm.seurat, features = "SOX10_Negative_Markers1", ncol = 12, image.alpha = 0, pt.size.factor = 5)


SpatialFeaturePlotBlend <- function(object, features, combine = TRUE,
                                    feature_1_alt_name = NULL,
                                    feature_2_alt_name = NULL, assay = NULL,
                                    bottom_left = "#000000",
                                    bottom_right = "#FF0000",
                                    top_left = "#00FF00",
                                    top_right = "#FFFF00", ...)  {

    # Generate a grid of RGB color values given the requested corner colours.
    gen_color_grid <- function(side_length, bottom_left, bottom_right,
                               top_left, top_right) {

        grad_gen <- function(start, end, n = side_length) {
            colfunc <- colorRampPalette(c(start, end))
            return(colfunc(n))
        }

        # x_y = "x to y"; "bl" = "bottom left", etc
        bl_tl <- grad_gen(bottom_left, bottom_right)
        br_tr <- grad_gen(top_left, top_right)

        l <- lapply(seq_len(length(bl_tl)),
               function(i) {
                   start <- bl_tl[i]
                   end <- br_tr[i]
                   new_grad <- grad_gen(start, end)
               })

        return(t(matrix(unlist(l), ncol = side_length, nrow = side_length)))
    }

    if (length(features) != 2) {
        stop(paste(c("Incorrect number of features. ",
                     "Requires two features, received ",
                     length(features))))
    }

    if (!is.null(assay)) {
        DefaultAssay(object) <- assay
    }

    blend_plot_theme <- theme(legend.position = "none",
                              plot.title = element_text(hjust = 0.5))

    plot_list_outer <- list()

    for (i in Images(object)) {
        plot_list <- lapply(features,
                            function(feature) {
                                max_color <- ifelse(feature == features[1],
                                                    bottom_right, top_left)
                                SpatialFeaturePlot(object, feature,
                                                   images = i, image.alpha = 0, ...) +
                                    scale_fill_gradient(low = bottom_left,
                                                        high = max_color) +
                                    ggtitle(feature) +
                                    blend_plot_theme
                            })

        cell_barcodes <- Seurat:::CellsByImage(object, images = i,
                                               unlist = TRUE)
        cells_obj_sub <- object[, cell_barcodes]
        images_sub_list <- list(object[[i]])
        names(images_sub_list) <- i
        cells_obj_sub@images <- images_sub_list
        dat <- FetchData(cells_obj_sub, features)
        side_length <- 100
        col_grid <- gen_color_grid(side_length, bottom_left, bottom_right,
                                   top_left, top_right)
        dat_norm <- apply(dat, 2,
                          function(x) {
                              round((side_length - 1) * x / max(x)) + 1
                          })
        colors <- sapply(seq_len(nrow(dat_norm)),
                       function(x) {
                           col_grid[dat_norm[x, 1], dat_norm[x, 2]]
                       })

        new_md_column <- paste0(features[1], "_vs_", features[2])
        cells_obj_sub[[new_md_column]] <- colors
        names(colors) <- as.character(colors)

        plot_list[[3]] <- SpatialDimPlot(cells_obj_sub, new_md_column,
                                         cols = colors, images = i, image.alpha = 0, ...) +
                            ggtitle(paste0(features[1], "_", features[2])) +
                            blend_plot_theme

        legend_grid <- expand.grid(seq(from = min(dat[, features[1]]),
                                       to = max(dat[, features[1]]),
                                       length.out = side_length),
                                   seq(from = min(dat[, features[2]]),
                                       to = max(dat[, features[2]]),
                                       length.out = side_length))
        colnames(legend_grid) <- features
        legend_colors <- c(col_grid)
        legend_grid$color <- legend_colors
        names(legend_colors) <- legend_colors

        legend <- ggplot(legend_grid,
                         aes(x = .data[[features[1]]], y = .data[[features[2]]],
                             color = color)) +
                    geom_point(shape = 15, size = 1.9) +
                    scale_color_manual(values = legend_colors) +
                    coord_cartesian(expand = FALSE) +
                    theme(legend.position = "none", aspect.ratio = 1,
                          panel.background = element_blank(),
                          axis.text.x = element_text(angle = 45, hjust = 1)) +
                    xlab(ifelse(is.null(feature_1_alt_name),
                                features[1], feature_1_alt_name)) +
                    ylab(ifelse(is.null(feature_2_alt_name),
                                features[2], feature_2_alt_name))

        plot_list[[4]] <- wrap_plots(ggplot() + theme_void(), legend,
                                     ggplot() + theme_void(), ncol = 1,
                                     heights = c(0.2, 0.6, 0.2))

        plot_list_outer[[i]] <- plot_list
    }

    if (combine == FALSE) {
        return(plot_list_outer)
    } else {
        plot_list_outer <- lapply(plot_list_outer,
                                  function(p) {
                                      wrap_plots(p, nrow = 1,
                                                 widths = c(0.28, 0.28,
                                                            0.28, 0.16))
                                  })
        p <- wrap_plots(plot_list_outer, ncol = 1) + plot_annotation(title = unique(object$sample_id))

        return(p)
    }
}

SpatialFeaturePlotBlend(subset.seurat, features = c("SOX10", "VEGFA"), bottom_left = "lightgrey", top_left = "blue", bottom_right = "red", pt.size.factor = 2.5)

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/Riva_verification_sox10_vegfa_plots")
for(sample in unique(gbm.seurat$sample_id)) {
    subset.seurat <- gbm.seurat[, gbm.seurat$sample_id == sample]
    plot <- SpatialFeaturePlotBlend(subset.seurat, features = c("SOX10", "VEGFA"), bottom_left = "lightgrey", top_left = "blue", bottom_right = "red", pt.size.factor = 2.5)
    filename <- paste0(sample, "_SOX10_VEGFA_plot.png")
    ggsave(filename, plot = plot, width = 10, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/Ravi_sox10_vegfa_forpublication")
for(sample in unique(gbm.seurat$sample_id)) {
    subset.seurat <- gbm.seurat[, gbm.seurat$sample_id == sample]
    plot <- SpatialFeaturePlotBlend(subset.seurat, features = c("SOX10", "VEGFA"), bottom_left = "lightgrey", top_left = "blue", bottom_right = "red", pt.size.factor = 2.5)
    filename <- paste0(sample, "_SOX10_VEGFA_plot.png")
    ggsave(filename, plot = plot, width = 10, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/Ravi_gpi_amfr_spatialrna")
for(sample in unique(gbm.seurat$sample_id)) {
    subset.seurat <- gbm.seurat[, gbm.seurat$sample_id == sample]
    plot <- SpatialFeaturePlotBlend(subset.seurat, features = c("GPI", "AMFR"), bottom_left = "lightgrey", top_left = "blue", bottom_right = "red", pt.size.factor = 2.5)
    filename <- paste0(sample, "_GPI_AMFR_plot.png")
    ggsave(filename, plot = plot, width = 10, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/Ravi_pdgfb_pdgfra_spatialrna")
for(sample in unique(gbm.seurat$sample_id)) {
    subset.seurat <- gbm.seurat[, gbm.seurat$sample_id == sample]
    plot <- SpatialFeaturePlotBlend(subset.seurat, features = c("PDGFB", "PDGFRA"), bottom_left = "lightgrey", top_left = "blue", bottom_right = "red", pt.size.factor = 2.5)
    filename <- paste0(sample, "_PDGFB_PDGFRA_plot.png")
    ggsave(filename, plot = plot, width = 10, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/Ravi_sox10_gpi_spatialrna")
for(sample in unique(gbm.seurat$sample_id)) {
    subset.seurat <- gbm.seurat[, gbm.seurat$sample_id == sample]
    plot <- SpatialFeaturePlotBlend(subset.seurat, features = c("SOX10", "GPI"), bottom_left = "lightgrey", top_left = "blue", bottom_right = "red", pt.size.factor = 2.5)
    filename <- paste0(sample, "_SOX10_GPI_plot.png")
    ggsave(filename, plot = plot, width = 10, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/Ravi_sox10_pecam1")
for(sample in unique(gbm.seurat$sample_id)) {
    subset.seurat <- gbm.seurat[, gbm.seurat$sample_id == sample]
    plot <- SpatialFeaturePlotBlend(subset.seurat, features = c("SOX10", "PECAM1"), bottom_left = "lightgrey", top_left = "blue", bottom_right = "red", pt.size.factor = 2.5)
    filename <- paste0(sample, "_SOX10_PECAM1_plot.png")
    ggsave(filename, plot = plot, width = 10, height = 4)
}


setwd("/media/styounes/SData/projects/spatial_gbm/data/spatial_trancriptomic_Ravi")
saveRDS(gbm.seurat, file = "seurat_Ravi.RDS")
gbm.seurat <- readRDS("seurat_Ravi.RDS")

subset.seurat <- gbm.seurat[, gbm.seurat$sample_id == "UKF251_T_ST"]
GetTissueCoordinates(gbm.seurat)
