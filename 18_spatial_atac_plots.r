library(Seurat)
library(Signac)
library(stringr)
library(future)
library(BiocParallel)
library(clusterProfiler)
library(org.Hs.eg.db)
library(fields)
library(Matrix)
library(tidyr)
library(tibble)
library(ggplot2)
library(BSgenome.Hsapiens.UCSC.hg38)
library(JASPAR2020)
library(TFBSTools)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_spatial_atac")
gbm.atac <- readRDS(file = "unfiltered_spatial_atac_all_samples.RDS")
DefaultAssay(gbm.atac) <- "RNA"
tixel.row <- integer()
tixel.column <- integer()
cell.barcode <- colnames(gbm.atac)
seurat.metadata <- gbm.atac@meta.data
for(i in 1:length(cell.barcode)){
  tixel.row[i] <- seurat.metadata[cell.barcode[i], "spatial_coordinate_row"]
  tixel.column[i] <- seurat.metadata[cell.barcode[i], "spatial_coordinate_column"]
}
rm(seurat.metadata)

spatial.coordinates <- data.frame(row = tixel.row, column = tixel.column)
rownames(spatial.coordinates) <- cell.barcode
colnames(spatial.coordinates) <- c("spatial_1", "spatial_2")
spatial.coordinates <- as.matrix(spatial.coordinates)
gbm.atac@reductions[["spatial"]] <- CreateDimReducObject(embeddings = spatial.coordinates, key = "spatial", assay = DefaultAssay(gbm.atac))

###########Create ChromVAR#################
DefaultAssay(gbm.atac) <- "peaks"
pfm <- getMatrixSet(x= JASPAR2020, opts = list(species = 9606, all_versions = FALSE))
gbm.atac <- AddMotifs(gbm.atac, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)
gbm.atac <- RunChromVAR(object = gbm.atac, genome = BSgenome.Hsapiens.UCSC.hg38)

DefaultAssay(gbm.atac) <- "chromvar"
newnames <- ConvertMotifID(gbm.atac[["peaks"]], id = rownames(gbm.atac))
count_data <- LayerData(gbm.atac, layer = "data")
rownames(count_data) <- newnames
new_assay <- CreateAssayObject(counts = count_data, min.cells = 0, min.features = 0)
DefaultAssay(gbm.atac) <- "RNA"
gbm.atac[["chromvar"]] <- NULL
gbm.atac[["chromvar"]] <- new_assay
rownames(gbm.atac[["chromvar"]])

saveRDS(gbm.atac, file = "unfiltered_spatial_atac_all_samples.RDS")
#################################

################KLF15 gene program spatial plots#################
library(RColorBrewer)
subset.seurat <- gbm.atac[, gbm.atac$sample_id == "SM4520"]
plot1 <- FeaturePlot(subset.seurat, features = c("CD24", "SOX10", "WNT9A"), cols = c("gray90", "blue"), reduction = "spatial", pt.size = 3)

DefaultAssay(subset.seurat) <- "chromvar"
plot2 <- FeaturePlot(subset.seurat, features = "KLF15", reduction = "spatial", pt.size = 3, cols = c("green", "red")) + scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
plot1 + plot2

setwd("/media/styounes/SData/MEGA/spatial_gbm/KLF15_network")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    subset.seurat <- gbm.atac[, gbm.atac$sample_id == sample]
    plot1 <- FeaturePlot(subset.seurat, features = c("CD24", "SOX10", "WNT9A"), cols = c("gray90", "blue"), reduction = "spatial", pt.size = 1)
    DefaultAssay(subset.seurat) <- "chromvar"
    plot2 <- FeaturePlot(subset.seurat, features = "KLF15", reduction = "spatial", pt.size = 1, cols = c("green", "red")) + scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
    saveplot <- plot1 + plot2
    ggsave(filename = paste0(sample, "_KLF15_network.jpg"), plot = saveplot, width = 10, height = 8)
}
 
##################################################################

setwd("/media/styounes/SData/MEGA/")
subset.seurat <- gbm.atac[, gbm.atac$sample_id == "SM4548"]
plot <- FeaturePlot(subset.seurat, features = c("SOX10", "VEGFA"), blend = TRUE, reduction = "spatial", pt.size = 1.25, cols = c("lightgrey", "red", "#00ac00"))
filename <- paste0("SM4548", "_SOX10_VEGFA_plot.png")
ggsave(filename, plot = plot, width = 15, height = 4)

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/spatial_atac_all_spots_sox10_vegfa")
for(sample in unique(gbm.atac$sample_id)) {
    subset.seurat <- gbm.atac[, gbm.atac$sample_id == sample]
    plot <- FeaturePlot(subset.seurat, features = c("SOX10", "VEGFA"), blend = TRUE, reduction = "spatial", pt.size = 1.25, cols = c("lightgrey", "red", "#00ac00"))
    filename <- paste0(sample, "_SOX10_VEGFA_plot.png")
    ggsave(filename, plot = plot, width = 15, height = 4)
}

#starts w DF with Barcode,Xcoord,Ycoord,Value of interest (e.g. VEGF)
smooth_matrix<-function(inputDataFrame,xcoord,ycoord,value)
{
  temp_matrix=sparseMatrix(i=inputDataFrame[,ycoord]+1,j=inputDataFrame[,xcoord]+1,x=inputDataFrame[,value])
  temp_matrix<-image.smooth(as.matrix(temp_matrix))
  unmatrix<-rownames_to_column(data.frame(as.matrix(temp_matrix$z)),var="Y")  %>% pivot_longer(cols=starts_with("X"),names_to = "X") %>% mutate(X=as.numeric(str_remove(X,"X")),Y=as.numeric(Y))
  unmatrix$xy <- paste(unmatrix$X, unmatrix$Y, sep = "_")
  unmatrix <- unmatrix[unmatrix$xy %in% inputDataFrame$xy, ]
  return(unmatrix)
  #return(0)
}

for(sample in unique(gbm.atac$sample_id)) {
    subset.seurat <- gbm.atac[, gbm.atac$sample_id == sample]
    plot <- FeaturePlot(subset.seurat, features = c("SOX10", "VEGFA"), blend = TRUE, reduction = "spatial", pt.size = 1.25, cols = c("lightgrey", "red", "#00ac00"))
    filename <- paste0(sample, "_SOX10_VEGFA_plot.png")
    ggsave(filename, plot = plot, width = 15, height = 4)
    feature_data <- FetchData(subset.seurat, vars = c("SOX10", "VEGFA"))
    # Create a data frame for ggplot
    smooth_data <- data.frame(
        xcoord = Embeddings(subset.seurat, "spatial")[, 1],
        ycoord = Embeddings(subset.seurat, "spatial")[, 2],
        SOX10 = feature_data$SOX10,
        VEGFA = feature_data$VEGFA
    )
    smooth_data$xy <- paste(smooth_data$xcoord, smooth_data$ycoord, sep = "_")

    smoothed_matrix_sox10 <- smooth_matrix(smooth_data, "xcoord", "ycoord", "SOX10")
    smoothed_matrix_vegfa <- smooth_matrix(smooth_data, "xcoord", "ycoord", "VEGFA")
    subset.seurat$SOX10_smoothed <- smoothed_matrix_sox10$value
    subset.seurat$VEGFA_smoothed <- smoothed_matrix_vegfa$value
    FeaturePlot(subset.seurat, features = c("SOX10_smoothed", "VEGFA_smoothed"), blend = TRUE, blend.threshold = 0.01, keep.scale = "all", reduction = "spatial", pt.size = 2)
}

library(Seurat)
library(ggplot2)
library(patchwork)
library(Seurat)
library(ggplot2)
library(patchwork)

subset.seurat <- gbm.atac[, gbm.atac$sample_id == "SM4548"]


library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

FeaturePlotBlend <- function(object, features, reduction = "umap", combine = TRUE,
                              feature_1_alt_name = NULL,
                              feature_2_alt_name = NULL, assay = NULL,
                              bottom_left = "lightgrey",
                              bottom_right = "#FF0000",
                              top_left = "blue",
                              top_right = "#FFFF00", 
                              point_size = 3, ...) {  # Added point_size parameter

    # Generate a grid of RGB color values given the requested corner colours.
    gen_color_grid <- function(side_length, bottom_left, bottom_right,
                               top_left, top_right) {
        grad_gen <- function(start, end, n = side_length) {
            colfunc <- colorRampPalette(c(start, end))
            return(colfunc(n))
        }

        bl_tl <- grad_gen(bottom_left, bottom_right)
        br_tr <- grad_gen(top_left, top_right)

        l <- lapply(seq_len(length(bl_tl)), function(i) {
            start <- bl_tl[i]
            end <- br_tr[i]
            new_grad <- grad_gen(start, end)
        })

        return(t(matrix(unlist(l), ncol = side_length, nrow = side_length)))
    }

    if (length(features) != 2) {
        stop("Requires two features.")
    }

    if (!is.null(assay)) {
        DefaultAssay(object) <- assay
    }

    blend_plot_theme <- theme(legend.position = "none",
                              plot.title = element_text(hjust = 0.5))

    # Get the embeddings for the specified reduction
    embeddings <- Embeddings(object, reduction)

    # Fetch data for the specified features
    dat <- FetchData(object, vars = features)

    side_length <- 100
    col_grid <- gen_color_grid(side_length, bottom_left, bottom_right,
                               top_left, top_right)

    dat_norm <- apply(dat, 2, function(x) {
        round((side_length - 1) * x / max(x, na.rm = TRUE)) + 1
    })

    colors <- sapply(seq_len(nrow(dat_norm)), function(x) {
        col_grid[dat_norm[x, 1], dat_norm[x, 2]]
    })

    new_md_column <- paste0(features[1], "_vs_", features[2])
    object[[new_md_column]] <- colors

    # Create the individual feature plots
    plot_list <- lapply(features, function(feature) {
        max_color <- ifelse(feature == features[1], bottom_right, top_left)
        p <- FeaturePlot(object, features = feature, reduction = reduction, ...) +
            scale_color_gradient(low = bottom_left, high = max_color) +
            ggtitle(feature) +
            blend_plot_theme +
            geom_point(aes_string(color = feature, x = "spatial_1", y = "spatial_2"), size = point_size, shape = 15)  # Changed shape to 15 for squares
        return(p)
    })

    # Create the combined plot for the blended features
    embeddings_df <- as.data.frame(embeddings)
    colnames(embeddings_df) <- c("x", "y")  # Rename for clarity

    plot_list[[3]] <- ggplot(embeddings_df, aes(x = x, y = y)) +
        geom_point(aes(color = colors), size = point_size, shape = 15) +  # Use point_size parameter and shape 15
        scale_color_identity() +
        ggtitle(paste0(features[1], "_", features[2])) +
        blend_plot_theme +
        theme(panel.background = element_blank(), 
              axis.line = element_line(colour = "black"))  # Add axis lines

    # Create the legend
    legend_grid <- expand.grid(seq(from = min(dat[, features[1]], na.rm = TRUE),
                                   to = max(dat[, features[1]], na.rm = TRUE),
                                   length.out = side_length),
                               seq(from = min(dat[, features[2]], na.rm = TRUE),
                                   to = max(dat[, features[2]], na.rm = TRUE),
                                   length.out = side_length))
    colnames(legend_grid) <- features
    legend_colors <- as.vector(col_grid)  # Flatten the color grid for legend
    legend_grid$color <- legend_colors

    legend <- ggplot(legend_grid, aes(x = .data[[features[1]]], y = .data[[features[2]]], color = color)) +
        geom_point(shape = 15, size = 2) +  # Use shape 15 for squares in the legend
        scale_color_identity() +  # Use color directly
        coord_cartesian(expand = FALSE) +
        theme(legend.position = "none", aspect.ratio = 1,
              panel.background = element_blank(),
              axis.text.x = element_text(angle = 45, hjust = 1),
              axis.line = element_line(colour = "black")) +  # Add axis lines
        xlab(ifelse(is.null(feature_1_alt_name), features[1], feature_1_alt_name)) +
        ylab(ifelse(is.null(feature_2_alt_name), features[2], feature_2_alt_name))

    plot_list[[4]] <- wrap_plots(ggplot() + theme_void(), legend, ggplot() + theme_void(), ncol = 1, heights = c(0.2, 0.6, 0.2))

    if (combine == FALSE) {
        return(plot_list)
    } else {
        p <- wrap_plots(plot_list, nrow = 1, widths = c(0.28, 0.28, 0.28, 0.16)) +
            theme_void() +  # Remove background grid and axes
            theme(plot.background = element_blank()) +  # Remove any background color
            plot_annotation(title = unique(object$sample_id))
        return(p)
    }
}


setwd("/media/styounes/SData/projects/spatial_gbm/analysis/spatial_atac_allspots_sox10_vegfa_unsmoothed_FeaturePlotBlend")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("SOX10", "VEGFA")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial") + ggtitle(label = sample)
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/spatial_atac_allspots_sox10_vegfa_unsmoothed_forpublication")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("SOX10", "VEGFA")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 13, height = 4.2)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/gpi_amfr_spatial_atac")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("GPI", "AMFR")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/pdgfb_pdgfra_spatial_atac")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("PDGFB", "PDGFRA")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/gpi_sox10_spatial_atac")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("SOX10", "GPI")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/amfr_sox10_spatial_atac")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("SOX10", "AMFR")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/hladrb1")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    plot <- FeaturePlot(sample_object, features = "HLA-DRB1", pt.size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 5, height = 4)
}

RenameGenesSeurat <- function(obj = ls.Seurat[[i]], newnames = HGNC.updated[[i]]$Suggested.Symbol) { # Replace gene names in different slots of a Seurat object. Run this before integration. Run this before integration. It only changes obj@assays$RNA@counts, @data and @scale.data.
  print("Run this before integration. It only changes obj@assays$RNA@counts, @data and @scale.data.")
  RNA <- obj@assays$RNA

  if (nrow(RNA) == length(newnames)) {
    if (length(RNA@counts)) RNA@counts@Dimnames[[1]]            <- newnames
    if (length(RNA@data)) RNA@data@Dimnames[[1]]                <- newnames
    if (length(RNA@scale.data)) RNA@scale.data@Dimnames[[1]]    <- newnames
  } else {"Unequal gene sets: nrow(RNA) != nrow(newnames)"}
  obj@assays$RNA <- RNA
  return(obj)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/hladrb1_sox10")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("SOX10", "HLA-DRB1")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/bmp7_bmpr1a")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("BMP7", "BMPR1A")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/spatial_atac_allspots_sox10_pcam1_unsmoothed")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("SOX10", "PECAM1")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}
