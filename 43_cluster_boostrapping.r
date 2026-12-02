library(Seurat)
library(Signac)
library(stringr)
library(clusterProfiler)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(msigdbr)
library(harmony)
library(mclust)
library(ggrepel)

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")

malig.signac <- readRDS("malignant.signac.RDS")

#####Peak based clustering#####
DefaultAssay(malig.signac) <- "ATAC"
malig.signac <- RunUMAP(malig.signac, dims = 1:30, reduction = 'harmony')
malig.signac <- FindNeighbors(malig.signac, reduction = 'harmony', dims = 1:30)
malig.signac <- FindClusters(malig.signac, resolution = 0.05)
DimPlot(malig.signac, pt.size = 3) + NoAxes()

da_peaks <- FindAllMarkers(malig.signac, only.pos = TRUE)
da_peaks <- da_peaks[da_peaks$p_val_adj < 0.05, ]

c0.peaks <- da_peaks[da_peaks$cluster == "0",]
c1.peaks <- da_peaks[da_peaks$cluster == "1",]
c2.peaks <- da_peaks[da_peaks$cluster == "2",]

c0.motifs <- FindMotifs(object = malig.signac, features = c0.peaks$gene)
View(c0.motifs)
MotifPlot(object = malig.signac, motifs = head(rownames(c0.motifs))[1:6]) +
  ggtitle(label = "Cluster 0", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

c1.motifs <- FindMotifs(object = malig.signac, features = c1.peaks$gene)
View(c1.motifs)
MotifPlot(object = malig.signac, motifs = head(rownames(c1.motifs))[1:6]) +
  ggtitle(label = "Cluster 1", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

c2.motifs <- FindMotifs(object = malig.signac, features = c2.peaks$gene)
View(c2.motifs)
MotifPlot(object = malig.signac, motifs = head(rownames(c2.motifs))[1:6]) +
  ggtitle(label = "Cluster 2", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle
        
#####ChromVAR based clustering#####
DefaultAssay(malig.signac) <- "chromvar"

mat <- GetAssayData(malig.signac, layer = "data")
motif.name <- ConvertMotifID(malig.signac, id = rownames(mat), assay = "ATAC")
rownames(mat) <- motif.name

# Put the matrix back into the object
malig.signac[["chromvar"]] <- CreateAssayObject(data = mat)

malig.signac <- ScaleData(malig.signac)
malig.signac <- RunPCA(malig.signac, assay = "chromvar", features = rownames(malig.signac), reduction.name = "chromvar_pca")
malig.signac <- RunHarmony(object = malig.signac, group.by.vars = 'sample_id', reduction.use = 'chromvar_pca', assay.use = 'chromvar', project.dim = FALSE)
malig.signac <- RunUMAP(malig.signac, dims = 1:30, reduction = 'harmony')

malig.signac <- FindNeighbors(malig.signac, reduction = 'harmony', dims = 1:30)
malig.signac <- FindClusters(malig.signac, resolution = 0.1)

DimPlot(malig.signac, pt.size = 3) + NoAxes()
DimPlot(malig.signac, pt.size = 3, reduction = "chromvar_pca") + NoAxes()

all.markers <- FindAllMarkers(malig.signac, mean.fxn = rowMeans, fc.name = "avg_diff", only.pos = TRUE)
all.markers <- all.markers[all.markers$p_val_adj < 0.05,]
c0.markers <- all.markers[all.markers$cluster == "0",]
c1.markers <- all.markers[all.markers$cluster == "1",]
c2.markers <- all.markers[all.markers$cluster == "2",]
c3.markers <- all.markers[all.markers$cluster == "3",]

DefaultAssay(malig.signac) <- "ATAC"
MotifPlot(object = malig.signac, motifs = rownames(c0.markers)[1:12]) +
  ggtitle(label = "Cluster 0", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

MotifPlot(object = malig.signac, motifs = rownames(c1.markers)[1:12]) +
  ggtitle(label = "Cluster 1", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

MotifPlot(object = malig.signac, motifs = rownames(c2.markers)[1:12]) +
  ggtitle(label = "Cluster 2", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

MotifPlot(object = malig.signac, motifs = c3.markers$gene[1:12]) +
  ggtitle(label = "Cluster 3", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

# NR3C2: MA0727.1
# ASCL1: MA1100.2
# BATF: MA1634.1
DefaultAssay(malig.signac) <- "chromvar"
RidgePlot(malig.signac, features = c("NR3C2", "ASCL1", "BATF"))
RidgePlot(malig.signac, features = c("ASCL1"))

FeaturePlot(malig.signac, features = "ASCL1", pt.size = 3, cols = c("white", "darkblue"))

MotifPlot(object = malig.signac, motifs = c(rownames(vegfa.enriched.motifs)[1:5], "MA0727.1"))
MotifPlot(malig.signac, motifs = "STAT3", assay = "ATAC")

#####GA based Clustering#####
DefaultAssay(malig.signac) <- "RNA"

malig.signac <- ScaleData(malig.signac)
malig.signac <- RunPCA(malig.signac, assay = "RNA", features = rownames(malig.signac), reduction.name = "GA_pca")
malig.signac <- RunHarmony(object = malig.signac, group.by.vars = 'sample_id', reduction.use = 'GA_pca', assay.use = 'RNA', project.dim = FALSE)
malig.signac <- RunUMAP(malig.signac, dims = 1:30, reduction = 'harmony')

malig.signac <- FindNeighbors(malig.signac, reduction = 'harmony', dims = 1:30)
malig.signac <- FindClusters(malig.signac, resolution = 0.05)

DimPlot(malig.signac, pt.size = 3) + NoAxes()
da_ga <- FindAllMarkers(malig.signac, only.pos = TRUE)
da_ga <- da_ga[da_ga$p_val_adj < 0.05, ]

c0.ga <- da_ga[da_ga$cluster == "0",]
c1.ga <- da_ga[da_ga$cluster == "1",]
c2.ga <- da_ga[da_ga$cluster == "2",]
c3.ga <- da_ga[da_ga$cluster == "3",]

VlnPlot(malig.signac, features = original_names)
DimPlot(malig.signac, pt.size = 4)
FeaturePlot(malig.signac, features = "Diaz_Mesenchymal", pt.size = 2)
FeaturePlot(malig.signac, features = "Diaz_Proneural", pt.size = 2)
FeaturePlot(malig.signac, features = "Dirks_Developmental", pt.size = 2)
FeaturePlot(malig.signac, features = "Dirks_Injury_Response", pt.size = 2)

Idents(malig.signac) <- "GBM"
RidgePlot(malig.signac, features = "Dirks_Developmental")
RidgePlot(malig.signac, features = "Dirks_Injury_Response")

#####Neftel cell state#####
DefaultAssay(malig.signac) <- "RNA"
MES <- c("VEGFA", "CD44", "FABP7")
AC <- c("S100B", "AQP1", "TTYH1")
OPC <- c("SOX10", "BCAN", "BCAS1")
NPC <- c("INA", "NELL2", "DCX", "STMN2")
malig.signac <- AddModuleScore(malig.signac, features = list(MES), name = "MES")
malig.signac <- AddModuleScore(malig.signac, features = list(AC), name = "AC")
malig.signac <- AddModuleScore(malig.signac, features = list(OPC), name = "OPC")
malig.signac <- AddModuleScore(malig.signac, features = list(NPC), name = "NPC")

malig.signac$MES <- malig.signac$MES1
malig.signac$MES1 <- NULL
malig.signac$AC <- malig.signac$AC1
malig.signac$AC1 <- NULL
malig.signac$OPC <- malig.signac$OPC1
malig.signac$OPC1 <- NULL
malig.signac$NPC <- malig.signac$NPC1
malig.signac$NPC1 <- NULL

VlnPlot(malig.signac, features = c("MES", "AC", "OPC", "NPC"))
FeaturePlot(malig.signac, features = "MES", pt.size = 5, cols = c("white", "darkblue")) + theme(text = element_text(size = 36), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = "AC", pt.size = 5, cols = c("white", "darkblue")) + theme(text = element_text(size = 36), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = "OPC", pt.size = 5, cols = c("white", "darkblue")) + theme(text = element_text(size = 36), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = "NPC", pt.size = 5, cols = c("white", "darkblue")) + theme(text = element_text(size = 36), legend.key.size = unit(2, "cm"))

gbm_gmt <- read.gmt("/media/styounes/SData/projects/spatial_gbm/analysis/gsea_gmt/combined_gbm_celltype.gmt")

verhaak_df <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CGP") %>%
  filter(grepl("VERHAAK_GLIOBLASTOMA", gs_name)) %>%
  select(gs_name, gene_symbol)

verhaak_gmt <- data.frame(term = verhaak_df$gs_name, gene = verhaak_df$gene_symbol)
verhaak_gmt <- verhaak_gmt[verhaak_gmt$term != "VERHAAK_GLIOBLASTOMA_NEURAL",]

cellstate_list <- split(gbm_gmt$gene, gbm_gmt$term)
verhaak_list <- split(verhaak_gmt$gene, verhaak_gmt$term)

DefaultAssay(malig.signac) <- "RNA"
malig.signac <- AddModuleScore(object = malig.signac, features = cellstate_list, name = "Module")
original_names <- names(cellstate_list)

for (i in 1:length(original_names)) {
  old_col <- paste0("Module", i)
  new_col <- original_names[i]
  
  malig.signac[[new_col]] <- malig.signac[[old_col]]
  malig.signac[[old_col]] <- NULL
}

VlnPlot(malig.signac, features = original_names)
FeaturePlot(malig.signac, features = "Diaz_Proneural", pt.size = 4)

plot_data <- FetchData(malig.signac, vars = c(original_names, "sox10.positive"))
plot_data$Ident <- Idents(malig.signac)

plot_data_long <- pivot_longer(
  plot_data, 
  cols = all_of(original_names), 
  names_to = "Signature", 
  values_to = "Score"
)

plot_data <- plot_data_long[str_detect(plot_data_long$Signature, "Neftel", negate = TRUE),]
# Plotting with Signature on X and grouped by SOX10 status
ggplot(plot_data, aes(x = Signature, y = Score, fill = Ident)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_minimal() +
  theme(text = element_text(size = 42), axis.text.x = element_text(size = 24, angle = 45, hjust = 1)) +
  labs(x = "", fill = "")

Idents(malig.signac) <- malig.signac$orig.ident
RidgePlot(malig.signac, features = original_names)

# 1. Extract the scores
scores <- FetchData(malig.signac, vars = c("Dirks_Developmental", "Dirks_Injury_Response"))

# 2. Define thresholds (using median is standard, but you can use 0.75 for stricter)
thresh_dev <- median(scores$Dirks_Developmental)
thresh_inj <- median(scores$Dirks_Injury_Response)

# 3. Assign buckets using nested ifelse or case_when
library(dplyr)
classification <- scores %>%
  mutate(Dirks_Status = case_when(
    Dirks_Developmental > thresh_dev & Dirks_Injury_Response <= thresh_inj ~ "Developmental",
    Dirks_Injury_Response > thresh_inj & Dirks_Developmental <= thresh_dev ~ "Injury_Response",
    Dirks_Developmental > thresh_dev & Dirks_Injury_Response > thresh_inj ~ "Hybrid",
    TRUE ~ "Low_Both"
  ))

# 4. Add back to Seurat object
malig.signac$Dirks_Bucket <- classification$Dirks_Status
DimPlot(malig.signac, group.by = "Dirks_Bucket", pt.size = 4)

sprmn_res <- cor.test(malig.signac$Dirks_Developmental, malig.signac$Dirks_Injury_Response, method = "spearman")
sprmn_res$estimate

FeatureScatter(malig.signac, 
               feature1 = "Dirks_Developmental", 
               feature2 = "Dirks_Injury_Response", 
               group.by = "Dirks_mclust") +
  geom_vline(xintercept = thresh_dev, linetype = "dashed") +
  geom_hline(yintercept = thresh_inj, linetype = "dashed")

p <- FeatureScatter(malig.signac, feature1 = "Dirks_Developmental", feature2 = "Dirks_Injury_Response", group.by = "celltype", cols = "black", pt.size = 1) +
  theme(text = element_text(size = 42), axis.text = element_text(size = 42)) + NoLegend() +
  geom_smooth(method = "lm", color = "red", size = 2) + 
  labs(title = paste("Spearman R2 =", sprmn_res$estimate, "\n", "P-value =", sprmn_res$p.value), x = "Dirks/Pugh Developmental", y = "Dirks/Pugh Injury Response")

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf("dirks_score.pdf", width = 12, height = 9)
print(p)
dev.off()

#####MClust#####
scores <- FetchData(malig.signac, vars = c("Dirks_Developmental", "Dirks_Injury_Response"))
model <- Mclust(scores, G = 2)
malig.signac$Dirks_mclust <- ifelse(model$classification == 1, "Injury_Response", "Developmental")
malig.signac$mclust_uncertainty <- model$uncertainty # Higher means less confident


get_ellipses <- function(model) {
  df_ellipses <- data.frame()
  for(i in 1:model$G) {
    # Extract mean and covariance for cluster i
    mu <- model$parameters$mean[, i]
    sigma <- model$parameters$variance$sigma[, , i]
    
    # Calculate eigen values/vectors for tilt and size
    ed <- eigen(sigma)
    half_width <- sqrt(ed$values[1])
    half_height <- sqrt(ed$values[2])
    angle <- atan2(ed$vectors[2, 1], ed$vectors[1, 1])
    
    # Create rows for 1, 2, and 3 standard deviations (confidence levels)
    for(level in 1) {
      df_ellipses <- rbind(df_ellipses, data.frame(
        x0 = mu[1], y0 = mu[2],
        a = half_width * level, b = half_height * level,
        angle = angle, cluster = as.character(i), level = level
      ))
    }
  }
  return(df_ellipses)
}

ellipse_df <- get_ellipses(model)

model$celltype <- ifelse(model$classification == 1, "Injury_Response", "Developmental")
# 3. Create the Plot
p <- ggplot() +
  # The actual cells
  geom_point(data = scores, aes(x = Dirks_Developmental, y = Dirks_Injury_Response, color = as.factor(model$celltype)), 
             alpha = 1, size = 1) +
  geom_ellipse(data = ellipse_df, 
               aes(x0 = x0, y0 = y0, a = a, b = b, angle = angle, group = interaction(cluster, level)), color = "black", linetype = "dashed", size = 2) +
  scale_color_manual(values = c("Injury_Response" = "#00BFC4", "Developmental" = "#F8766D"), name = "") +
  theme_minimal() +
  theme(text = element_text(size = 42)) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(title = "Dashed lines represent 1 Standard Deviation", subtitle = "",
       x = "Dirks/Pugh Developmental Score", y = "Dirks/Pugh Injury Response Score")

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf("mclust_model.pdf", width = 12, height = 9)
print(p)
dev.off()

# 3. Plot 1: Classification with Ellipses
# Using the built-in mclust plot (shows ellipses)
plot(model, what = "classification")

# 4. Plot 2: Confidence (Uncertainty)
FeaturePlot(malig.signac, features = "mclust_uncertainty", pt.size = 3) + 
  scale_colour_gradient(low = "lightgrey", high = "red") +
  ggtitle("Classification Uncertainty")

# Check Devel score for Cluster 1 only
cluster1_devel <- scores$Dirks_Injury_Response[model$classification == 2]
qqnorm(cluster1_devel)
qqline(cluster1_devel, col = "red")

#####Scaled Score#####
dev_scaled <- scale(malig.signac$Dirks_Developmental)
inj_scaled <- scale(malig.signac$Dirks_Injury_Response)

# Assign based on the higher Z-score
malig.signac$Dirks_Winner <- ifelse(dev_scaled > inj_scaled, "Developmental", "Injury_Response")
DimPlot(malig.signac, group.by = "Dirks_Winner", pt.size = 4)

# 2. Extract and Classify
plot_data <- FetchData(malig.signac, vars = c("Dirks_Developmental", "Dirks_Injury_Response"))

plot_data$Binary_Class <- ifelse(
  (plot_data$Dirks_Injury_Response - thresh_inj) > (plot_data$Dirks_Developmental - thresh_dev), 
  "Injury_Response", 
  "Developmental")

# 3. Add back to Seurat
malig.signac$Dirks_Binary <- plot_data$Binary_Class

FeatureScatter(malig.signac, 
               feature1 = "Dirks_Developmental", 
               feature2 = "Dirks_Injury_Response", 
               group.by = "Dirks_Binary") +
  geom_vline(xintercept = thresh_dev, linetype = "dashed") +
  geom_hline(yintercept = thresh_inj, linetype = "dashed")

DimPlot(malig.signac, group.by = "Dirks_mclust", pt.size = 3)

#####Dirks Motif#####
Idents(malig.signac) <- "Dirks_mclust"
DefaultAssay(malig.signac) <- "chromvar"

all.markers <- FindAllMarkers(malig.signac, group.by = "Dirks_mclust", mean.fxn = rowMeans, fc.name = "avg_diff", only.pos = TRUE)
all.markers$motif_name <- ConvertMotifID(malig.signac, id = all.markers$gene, assay = "ATAC")
all.markers <- all.markers[all.markers$p_val_adj < 0.05,]
devel.markers <- all.markers[all.markers$cluster == "Developmental",]
ir.markers <- all.markers[all.markers$cluster == "Injury_Response",]
View(ir.markers)
View(devel.markers)

# 1. Prep the data
goi <- c("ASCL1", "HES1", "CTCFL", "PLAGL2", "KLF17", "HINFP")
plot_data <- devel.markers %>%
  mutate(rank = rank(avg_diff), log_p = -log10(p_val_adj + 1e-300)) %>%
  mutate(group = ifelse(motif_name %in% goi, "Highlighted", "Typical")) %>%
  arrange(rank)

# 2. Define which motifs to label (e.g., top 10)
top_labels <- plot_data[plot_data$motif_name %in% goi,]

# 3. Create the "Hockey Stick" Plot
p <- ggplot(plot_data, aes(x = rank, y = avg_diff, color = p_val_adj, shape = group)) + geom_point(size = 10) +
  scale_color_viridis_c(option = "viridis", name = "Adj P-value") +
  scale_shape_manual(values = c("Highlighted" = 8, "Typical" = 16)) +
  geom_text_repel(size = 12, data = top_labels, aes(label = motif_name), box.padding = 0.5, max.overlaps = Inf, color = "black") +
  theme_minimal() +
  labs(title = "Developmental TF Motif Enrichment", x = "Motif Rank", y = "Average Difference (Deviation Score)") +
  theme(text = element_text(size = 42)) +
  geom_hline(yintercept = 0, linetype = "solid") + NoLegend()

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf("devel_hockey.pdf", width = 12, height = 9)
print(p)
dev.off()

goi <- c("FOS", "FOSL2", "FOS::JUN", "FOS::JUND", "NR3C2")
plot_data <- ir.markers %>%
  mutate(rank = rank(avg_diff), log_p = -log10(p_val_adj + 1e-300)) %>%
  mutate(group = ifelse(motif_name %in% goi, "Highlighted", "Typical")) %>%
  arrange(rank)

# 2. Define which motifs to label (e.g., top 10)
top_labels <- plot_data[plot_data$motif_name %in% goi,]

# 3. Create the "Hockey Stick" Plot
p <- ggplot(plot_data, aes(x = rank, y = avg_diff, color = p_val_adj, shape = group)) + geom_point(size = 10) +
  scale_color_viridis_c(option = "viridis", name = "Adj P-value") +
  scale_shape_manual(values = c("Highlighted" = 8, "Typical" = 16)) +
  geom_text_repel(size = 12, data = top_labels, aes(label = motif_name), box.padding = 0.5, max.overlaps = Inf, color = "black") +
  theme_minimal() +
  labs(title = "Injury-Response TF Motif Enrichment", x = "Motif Rank", y = "Average Difference (Deviation Score)") +
  theme(text = element_text(size = 42)) +
  geom_hline(yintercept = 0, linetype = "solid") + NoLegend()

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf("ir_hockey.pdf", width = 12, height = 9)
print(p)
dev.off()