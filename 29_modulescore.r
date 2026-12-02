library(Seurat)
library(Signac)
library(stringr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_filtered.RDS")
DefaultAssay(gbm.atac) <- "RNA"

setwd("/media/styounes/SData/projects/dynamo_gbm/data/petrecca_gbm/")
gbm.seurat <- readRDS("petrecca_gbm_seurat.RDS")
dyn.metadata <- read.csv("./petrecca_gbm_dynamo_csv/obs.csv")
dyn.obsm <- read.csv("./petrecca_gbm_dynamo_csv/obsm.csv")
gbm.seurat <- gbm.seurat[, colnames(gbm.seurat) %in% dyn.metadata$CellID]
dyn.metadata.merge <- dyn.metadata[, c("curl_umap", "pca_ddhodge_potential", "umap_ddhodge_potential")]
gbm.seurat$cluster_dyn <- dyn.metadata$cluster_dyn
gbm.seurat$celltype <- dyn.metadata$celltype
gbm.seurat$curl_umap <- dyn.metadata$curl_umap
gbm.seurat$umap_ddhodge_potential <- dyn.metadata$umap_ddhodge_potential
umap <- data.frame(X_umap1 = dyn.obsm[, "X_umap1"], X_umap2 = dyn.obsm[, "X_umap2"])
umap <- as.matrix(umap)
row.names(umap) <- colnames(gbm.seurat)
gbm.seurat[["dyn_umap"]] <- CreateDimReducObject(embeddings = as.matrix(umap))

Idents(gbm.seurat) <- gbm.seurat$celltype
cell.markers <- FindAllMarkers(gbm.seurat, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 1)
npc.markers <- cell.markers[cell.markers$cluster == "NPC", ]
opc.markers <- cell.markers[cell.markers$cluster == "OPC", ]
ac.markers <- cell.markers[cell.markers$cluster == "AC", ]
mes.markers <- cell.markers[cell.markers$cluster == "MES", ]
intermediate.markers <- cell.markers[cell.markers$cluster == "Intermediate", ]
cycling.markers <- cell.markers[cell.markers$cluster == "Cycling", ]

View(opc.markers)
View(mes.markers)
View(intermediate.markers)

DimPlot(gbm.seurat, reduction = "dyn_umap", group.by = "celltype", pt.size = 3, label =  TRUE, label.box = TRUE, label.size = 18)

FeaturePlot(gbm.atac, features = "VGF", pt.size = 3)
FeaturePlot(gbm.seurat, features = "VGF", pt.size = 2, reduction = "dyn_umap") + theme(text = element_text(size = 28))

mes.scoring <- mes.markers$gene[1:20]
opc.scoring <- opc.markers$gene[1:20]
intermediate.scoring <- row.names(intermediate.markers)[1:20]

gbm.atac <- AddModuleScore(gbm.atac, features = list(mes.scoring), name = "MES")
gbm.atac <- AddModuleScore(gbm.atac, features = list(opc.scoring), name = "OPC")
gbm.atac <- AddModuleScore(gbm.atac, features = list(intermediate.scoring), name = "Intermediate")

FeaturePlot(gbm.atac, features = "MES1", pt.size = 2)
FeaturePlot(gbm.atac, features = "OPC1", pt.size = 2)
FeaturePlot(gbm.atac, features = "Intermediate1", pt.size = 2)
FeaturePlot(gbm.atac, features = "VGF", pt.size = 2)

sox10_cutoff <- 0.5
vegfa_cutoff <- 0.5
vgf_cutoff <- 0.5
gbm.atac$SOX10_positive <- FetchData(gbm.atac, vars = "SOX10") > sox10_cutoff
gbm.atac$VEGFA_positive <- FetchData(gbm.atac, vars = "VEGFA") > vegfa_cutoff
gbm.atac$VGF_positive <- FetchData(gbm.atac, vars = "VGF") > vgf_cutoff
gbm.atac$Expression_Category <- with(
  gbm.atac@meta.data,
  ifelse(SOX10_positive, "SOX10 Positive", 
         ifelse(VEGFA_positive, "VEGFA Positive", 
                ifelse(VGF_positive, "VGF Positive", 
                       "Other")))  # If none of the above, category is "Other"
)
Idents(gbm.atac) <- gbm.atac$Expression_Category

sox10_cutoff <- 0.5
vegfa_cutoff <- 0.5
gbm.atac$SOX10_positive <- FetchData(gbm.atac, vars = "SOX10") > sox10_cutoff
gbm.atac$VEGFA_positive <- FetchData(gbm.atac, vars = "VEGFA") > vegfa_cutoff
gbm.atac$Expression_Category <- with(gbm.atac@meta.data, 
  ifelse(SOX10_positive & VEGFA_positive, "Positive for Both", 
    ifelse(SOX10_positive, "SOX10 Positive", 
      ifelse(VEGFA_positive, "VEGFA Positive", "Negative for Both"))))

Idents(gbm.atac) <- gbm.atac$Expression_Category

VlnPlot(gbm.atac, features = "MES1")
VlnPlot(gbm.atac, features = "OPC1")
VlnPlot(gbm.atac, features = "Intermediate1")
VlnPlot(gbm.atac, features = "VGF") + theme(text = element_text(size = 36), axis.text.x = element_text(size = 24), axis.title.x = element_blank())

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(ggsignif)

# Assign the new identity labels
module_data <- gbm.atac@meta.data
module_data$identity <- Idents(gbm.atac)

# Define the color map for the identities
color.map <- c( "#984EA3", "#E41A1C", "#377EB8", "#4DAF4A")
names(color.map) <- c( "Positive for Both", "SOX10 Positive", "VEGFA Positive", "Negative for Both")

# Calculate mean and standard deviation for each identity
summary_data <- module_data %>%
  group_by(identity) %>%
  summarise(
    mean_score = mean(Intermediate1, na.rm = TRUE),
    sd_score = sd(Intermediate1, na.rm = TRUE),
    n = n()
  )

# Perform pairwise Wilcoxon tests (non-parametric test for Kruskal-Wallis)
pairwise_result <- pairwise.wilcox.test(module_data$Intermediate1, module_data$identity, p.adjust.method = "bonferroni")

# Display the pairwise p-values
pairwise_result$p.value

# Create the filled bar plot with error bars (SD)
ggplot(summary_data, aes(x = identity, y = mean_score, fill = identity)) +
  geom_bar(stat = "identity", position = "dodge", show.legend = FALSE) +  # Bar plot with mean scores
  geom_errorbar(aes(ymin = mean_score - sd_score, ymax = mean_score + sd_score), width = 0.2) +  # Error bars for SD
  labs(title = "Comparison of Intermediate1 Module Scores Across Identities",
       x = "Identity", y = "Mean Module Score") +
  scale_fill_manual(values = color.map) +  # Apply the custom colors from the color map
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  
  # Add pairwise significance annotations (use the actual p-values from the pairwise test)
  geom_signif(
    comparisons = list(c("VEGFA Positive", "SOX10 Positive"),
                       c("VEGFA Positive", "Positive for Both"),
                       c("SOX10 Positive", "Positive for Both")),  # All pairwise comparisons
    annotations = c("p = 0.03", "p = 0.01", "p = 0.005"),  # Replace with actual p-values
    map_signif_level = TRUE
  )

setwd("/media/styounes/SData/projects/spatial_gbm/data")
gbm.spatial.multiome <- readRDS("nichecompass_spatial_atac_signac_object.RDS")
DefaultAssay(gbm.spatial.multiome) <- "RNA"
VlnPlot(gbm.spatial.multiome, features = "VGF") + theme(text = element_text(size = 36), axis.text.x = element_text(size = 24)) + labs(x = "Nichecompass Cluster")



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

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/intermediate_mes")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("VGF", "VEGFA")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial")
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 13, height = 4.2)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/identity")
unique_samples <- unique(gbm.atac$sample_id)
color.map <- c("SOX10 Positive" = "black", "VEGFA Positive" = "#377EB8", "VGF Positive" = "#ff00bf", "Other" = "lightgray")

unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
  sample_object <- subset(gbm.atac, sample_id == sample)
  plot <- DimPlot(sample_object, reduction = "spatial", pt.size = 1.5, group.by = "Expression_Category", cols = color.map)
  ggsave(filename = paste0(sample, "_identity.jpg"), plot = plot, width = 6, height = 4.5)
}


for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    plot <- DimPlot(sample_object, reduction = "spatial", pt.size = 1.5)
    ggsave(filename = paste0(sample, "_identity.jpg"), plot = plot, width = 6, height = 4)
}
DimPlot(sample_object, reduction = "spatial", pt.size = 10, group.by = "Expression_Category", color = )

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/opc_intermediate")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    if(sample == "D_1031N"){
        next()
    }
    plot <- FeaturePlot(sample_object, features = c("OPC1", "Intermediate1"), blend = TRUE, reduction = "spatial", pt.size = 1.5)
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 17, height = 4.5)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/opc_mes")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    if(sample == "D_1031N"){
        next()
    }
    plot <- FeaturePlot(sample_object, features = c("OPC1", "MES1"), blend = TRUE, reduction = "spatial", pt.size = 1.5)
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 17, height = 4.5)
}

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/intermediate_mes")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    if(sample == "D_1031N"){
        next()
    }
    plot <- FeaturePlot(sample_object, features = c("Intermediate1", "MES1"), blend = TRUE, reduction = "spatial", pt.size = 1.5)
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 17, height = 4.5)
}



FeaturePlot(sample_object, features = c("OPC1", "Intermediate1"), shape = 2, blend = TRUE, reduction = "spatial", pt.size = 1.5)


FeaturePlot(sample_object, features = c("OPC1", "Intermediate1"), blend = TRUE, reduction = "spatial")
