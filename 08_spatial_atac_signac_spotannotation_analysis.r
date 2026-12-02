library(Seurat)
library(Signac)
library(stringr)
library(GenomicRanges)
library(EnsDb.Hsapiens.v86)
library(future)
library(BiocParallel)
library(harmony)
library(clusterProfiler)
library(org.Hs.eg.db)
library(harmony)
library(paletteer)
library(ggplot2)
library(BSgenome.Hsapiens.UCSC.hg38)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)

# Assuming you have 17 clusters and your Seurat object has a 'seurat_clusters' column
# Extract 17 colors from the 'ggsci::default_igv' palette
cluster_colors <- paletteer_d("ggsci::category20c_d3", n = 17)

# Create a named vector for the color mapping. 
# Replace 'cluster1', 'cluster2', etc. with your actual cluster names or IDs.
cluster_names <- as.character(0:16)  # Assuming clusters are numbered 0 to 16
cluster_color_map <- setNames(cluster_colors, cluster_names)

# Now you have a reusable color mapping object
print(cluster_color_map)

DimPlot(gbm.atac, cols = cluster_colors, pt.size = 3, group.by = "seurat_clusters")

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_filtered.RDS")

setwd("./yale_new_annotations")
sample_ids <- unique(gbm.atac$sample_id)
sample_ids <- sample_ids[str_detect(sample_ids, "D_")]
old.annotations <- gbm.atac$spot_annotation
names(old.annotations) <- colnames(gbm.atac)

for(working.sample in sample_ids){
  atac.subset <- gbm.atac[, gbm.atac$sample_id == working.sample]
  new.annotations <- read.csv(file = sprintf("./%s/tissue_positions_list_annotated.csv", working.sample))
  rownames(new.annotations) <- new.annotations$barcode
  old.names <- colnames(atac.subset)
  colnames(atac.subset) <- word(old.names, sep = "-")
  new.annotations <- new.annotations[new.annotations$barcode %in% colnames(atac.subset), ]
  spot.annotations <- data.frame(name = old.names, annotation = new.annotations$class)
  old.annotations[spot.annotations$name] <- spot.annotations$annotation
}

gbm.atac$spot_annotation <- old.annotations

Idents(gbm.atac) <- gbm.atac$spot_annotation
gbm.annot <- gbm.atac[, gbm.atac$spot_annotation != "Unknown"]
saveRDS(gbm.atac, file = "gbm_atac_filtered.RDS")

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_filtered.RDS")

library(dplyr)
library(viridis)
library(paletteer)

df <- gbm.atac@meta.data
# Calculate the counts of each Seurat cluster per sample
cluster_counts <- df %>%
  group_by(sample_id, seurat_clusters) %>%
  summarise(count = n()) %>%
  ungroup()

# Calculate the total counts per sample
total_counts <- cluster_counts %>%
  group_by(sample_id) %>%
  summarise(total = sum(count)) %>%
  ungroup()

# Join to get percentages
cluster_percentages <- cluster_counts %>%
  left_join(total_counts, by = "sample_id") %>%
  mutate(percentage = count / total * 100)

library(ggplot2)

# Create the stacked bar plot
library(ggplot2)
library(paletteer)

# Create the stacked bar plot with ggsci category20c_d3 palette
ggplot(cluster_percentages, aes(x = sample_id, y = percentage, fill = as.factor(seurat_clusters))) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Sample ID", y = "Percentage of Cells", fill = "Seurat Cluster") +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +  # Show percentages
  scale_fill_paletteer_d("ggsci::default_igv") +  # Use ggsci category20c_d3 color palette
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 16),  # Increase X-axis text size
    axis.text.y = element_text(size = 16),  # Increase Y-axis text size
    axis.title.x = element_text(size = 16),  # Increase X-axis title size
    axis.title.y = element_text(size = 16),  # Increase Y-axis title size
    legend.text = element_text(size = 16),    # Increase legend text size
    legend.title = element_text(size = 16)     # Increase legend title size
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate X labels if needed

#########################By Annotation########################
# Calculate the counts of each spot_annotation per sample
annotation_counts <- df %>%
  group_by(sample_id, ivygap_annotation) %>%
  summarise(count = n()) %>%
  ungroup()

# Calculate the total counts per sample
total_counts <- annotation_counts %>%
  group_by(sample_id) %>%
  summarise(total = sum(count)) %>%
  ungroup()

# Join to get percentages
annotation_percentages <- annotation_counts %>%
  left_join(total_counts, by = "sample_id") %>%
  mutate(percentage = count / total * 100)

# Create the stacked bar plot with ggsci category20c_d3 palette
p <- ggplot(annotation_percentages, aes(x = sample_id, y = percentage, fill = as.factor(ivygap_annotation))) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Sample ID", y = "Percentage of Pixels", fill = "Spot Annotation") +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +  # Show percentages
  scale_fill_brewer(palette = "Dark2") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 24),  # Increase X-axis text size
    axis.text.y = element_text(size = 24),  # Increase Y-axis text size
    axis.title.x = element_text(size = 24),  # Increase X-axis title size
    axis.title.y = element_text(size = 24),  # Increase Y-axis title size
    legend.text = element_text(size = 24),    # Increase legend text size
    legend.title = element_text(size = 24)     # Increase legend title size
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate X labels if needed

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf(file = "spot_annotation.pdf", width = 12, height = 9)
print(p)
dev.off()

# Install if needed: install.packages("viridis")
library(viridis)

ggplot(annotation_percentages, aes(x = sample_id, y = percentage, fill = as.factor(ivygap_annotation))) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Sample ID", y = "Percentage of Pixels", fill = "Pixel Annotation") +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  scale_fill_viridis_d(option = "viridis") +  # Viridis discrete palette
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 16)
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

##########################Annotation by Cluster######################

# Calculate the counts of each spot_annotation per seurat_cluster
annotation_by_cluster_counts <- df %>%
  group_by(seurat_clusters, ivygap_annotation) %>%
  summarise(count = n()) %>%
  ungroup()

# Calculate the total counts per seurat_cluster
total_counts_by_cluster <- annotation_by_cluster_counts %>%
  group_by(seurat_clusters) %>%
  summarise(total = sum(count)) %>%
  ungroup()

# Join to get percentages
annotation_by_cluster_percentages <- annotation_by_cluster_counts %>%
  left_join(total_counts_by_cluster, by = "seurat_clusters") %>%
  mutate(percentage = count / total * 100)

library(ggplot2)
library(paletteer)

# Create the stacked bar plot with ggsci category20c_d3 palette
ggplot(annotation_by_cluster_percentages, aes(x = seurat_clusters, y = percentage, fill = as.factor(ivygap_annotation))) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Seurat Cluster", y = "Percentage of Spot Annotations", fill = "Spot Annotation") +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +  # Show percentages
  scale_fill_brewer("Dark2") +  # Use ggsci category20c_d3 color palette
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 16),  # Increase X-axis text size
    axis.text.y = element_text(size = 16),  # Increase Y-axis text size
    axis.title.x = element_text(size = 16),  # Increase X-axis title size
    axis.title.y = element_text(size = 16),  # Increase Y-axis title size
    legend.text = element_text(size = 16),    # Increase legend text size
    legend.title = element_text(size = 16)     # Increase legend title size
  ) +
  coord_flip()

#####Motif Enrichment#####
DefaultAssay(gbm.annot) <- "peaks"
da_peaks <- FindAllMarkers(gbm.annot, only.pos = TRUE)
da_peaks <- da_peaks[da_peaks$p_val_adj < 0.05, ]

cell.tumor.da.peaks <- da_peaks[da_peaks$cluster == "Cellular tumour",]
celltumor.enriched.motifs <- FindMotifs(object = gbm.annot, features = row.names(cell.tumor.da.peaks))
View(celltumor.enriched.motifs)
celltumor.motifnames <- rownames(celltumor.enriched.motifs)
MotifPlot(object = gbm.annot, motifs = head(rownames(celltumor.enriched.motifs))) +
  ggtitle(label = "Cellular tumor", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())   # Increase and center subtitle

infiltumor.da.peaks <- da_peaks[da_peaks$cluster == "Infiltrating tumour",]
infiltumor.enriched.motifs <- FindMotifs(object = gbm.annot, features = row.names(infiltumor.da.peaks))
View(infiltumor.enriched.motifs)
MotifPlot(object = gbm.annot, motifs = head(rownames(infiltumor.enriched.motifs))) +
  ggtitle(label = "Infiltrating tumor", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())    # Increase and center subtitle

le.da.peaks <- da_peaks[da_peaks$cluster == "Leading edge",]
le.enriched.motifs <- FindMotifs(object = gbm.annot, features = row.names(le.da.peaks))
View(le.enriched.motifs)
MotifPlot(object = gbm.annot, motifs = head(rownames(le.enriched.motifs))) +
  ggtitle(label = "Leading edge", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank()) # Increase and center subtitle

necrosis.da.peaks <- da_peaks[da_peaks$cluster == "Necrosis",]
necrosis.enriched.motifs <- FindMotifs(object = gbm.annot, features = row.names(necrosis.da.peaks))
View(necrosis.enriched.motifs)
MotifPlot(object = gbm.annot, motifs = head(rownames(necrosis.enriched.motifs))) +
  ggtitle(label = "Necrosis", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank()) # Increase and center subtitle
#######################################Motif Scores#################
DefaultAssay(gbm.atac) <- "chromvar"
gbm.atac <- RunChromVAR(object = gbm.atac, genome = BSgenome.Hsapiens.UCSC.hg38)

#HINFP: MA0131.2
#ZBTB33: MA0527.1
#NRF1: MA0506.1
#KLF15: MA1513.1
#JUN(var.2): MA0489.1
#FOS::JUND: MA1141.1
#FOSB::JUNB: MA1135.1
#HOXA1: MA1495.1
#CEBPD: MA0836.2
#SOX15: MA1152.1
#CEBPA: MA0102.4

DimPlot(gbm.atac, group.by = "spot_annotation", pt.size = 2)
FeaturePlot(gbm.atac, features = "MA0131.2")
subset.atac <- gbm.atac[, gbm.atac$sample_id == "SM4513"]
DimPlot(subset.atac, reduction = "spatial", group.by = "spot_annotation", pt.size = 10)
FeaturePlot(subset.atac, reduction = "spatial", features = c("MA1495.1", "MA0102.4"), blend = TRUE, pt.size = 5)
FeaturePlot(subset.atac, reduction = "spatial", features = "MA1495.1", pt.size = 10)


DefaultAssay(gbm.atac) <- "chromvar"
Idents(gbm.atac) <- gbm.atac$ivygap_annotation

da_chromvar <- FindAllMarkers(gbm.atac, only.pos = TRUE)

DefaultAssay(gbm.atac) <- "peaks"
da_chromvar$motif.name <- ConvertMotifID(gbm.atac, id = da_chromvar$gene)

celltumor.motifs <- da_chromvar[da_chromvar$cluster == "Cellular tumor", ]
infiltumor.motifs <- da_chromvar[da_chromvar$cluster == "Infiltrating tumor", ]
le.motifs <- da_chromvar[da_chromvar$cluster == "Leading edge", ]
necrosis.motifs <- da_chromvar[da_chromvar$cluster == "Necrosis", ]

VlnPlot(gbm.atac, features = "MA1513.1")

DefaultAssay(gbm.atac) <- "peaks"
MotifPlot(object = gbm.atac, motifs = head(celltumor.motifs$gene, n = 10)) +
  ggtitle(label = "Cellular tumor", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())   # Increase and center subtitle

MotifPlot(object = gbm.atac, motifs = head(infiltumor.motifs$gene)) +
  ggtitle(label = "Infiltrating tumor", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())   # Increase and center subtitle

MotifPlot(object = gbm.atac, motifs = head(le.motifs$gene)) +
  ggtitle(label = "Leading edge", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())   # Increase and center subtitle

MotifPlot(object = gbm.atac, motifs = head(necrosis.motifs$gene)) +
  ggtitle(label = "Necrosis", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())   # Increase and center subtitle

View(necrosis.ga)
celltumor.ga["EMX1", ]

DefaultAssay(gbm.atac) <- "RNA"
VlnPlot(gbm.atac, features = c("HOXA1", "KLF15", "SOX15", "CEBPA"), idents = c("Cellular tumour", "Infiltrating tumour", "Leading edge", "Necrosis"), pt.size = 0)

#MA1634.1 BATF
#MA0727.1 NR3C2
#MA1513.1 KLF15
#MA0102.4 CEBPA

DefaultAssay(gbm.atac) <- "chromvar"

p <- VlnPlot(gbm.atac, features = c("MA1634.1", "MA0727.1", "MA1513.1", "MA0102.4"), pt.size = 0, stack = TRUE, flip = TRUE, fill.by = "ident") + 
        theme(axis.text = element_text(size = 42), axis.title.x = element_blank(),
              axis.text.y = element_text(size = 42), axis.title.y = element_text(size = 42)) + NoLegend()
ConvertMotifID(gbm.atac, id = c("MA1634.1", "MA0727.1", "MA1513.1", "MA0102.4"))

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
pdf("annotation_motif.pdf", width = 12, height = 9)
print(p)
dev.off()

motif_features <- c("MA1634.1", "MA0727.1", "MA1513.1", "MA0102.4")

# VlnPlot uses the active assay unless you specify another one.
DefaultAssay(gbm.atac)

plot_data <- FetchData(
  gbm.atac,
  vars = motif_features,
  layer = "data"
)

plot_data$cell <- rownames(plot_data)
plot_data$ident <- as.character(Idents(gbm.atac)[plot_data$cell])
plot_data <- plot_data[, c("cell", "ident", motif_features)]

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data")
write.csv(plot_data, "1f_motif_violin_data.csv", row.names = FALSE)

DefaultAssay(gbm.annot) <- "RNA"
da_ga <- FindAllMarkers(gbm.annot, only.pos = FALSE)
celltumor.ga <- da_ga[da_ga$cluster == "Cellular tumour", ]
infiltumor.ga <- da_ga[da_ga$cluster == "Infiltrating tumour", ]
le.ga <- da_ga[da_ga$cluster == "Leading edge", ]
necrosis.ga <- da_ga[da_ga$cluster == "Necrosis", ]

library(EnhancedVolcano)

EnhancedVolcano(celltumor.ga, lab = celltumor.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Cellular Tumor vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 0.5, max.overlaps = 5)
EnhancedVolcano(infiltumor.ga, lab = infiltumor.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Infiltrating Tumor vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 1, max.overlaps = 15)
EnhancedVolcano(le.ga, lab = le.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Leading edge vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 1, max.overlaps = 5)
EnhancedVolcano(necrosis.ga, lab = necrosis.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Necrosis vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 1, max.overlaps = 5)

DefaultAssay(gbm.annot) <- "RNA"
da_ga <- FindAllMarkers(gbm.annot, only.pos = TRUE)
da_ga <- da_ga[da_ga$p_val_adj < 0.05, ]
celltumor.ga <- da_ga[da_ga$cluster == "Cellular tumour", ]
infiltumor.ga <- da_ga[da_ga$cluster == "Infiltrating tumour", ]
le.ga <- da_ga[da_ga$cluster == "Leading edge", ]
necrosis.ga <- da_ga[da_ga$cluster == "Necrosis", ]

library(enrichR)
dbs <- c("GO_Molecular_Function_2023", "GO_Cellular_Component_2023", "GO_Biological_Process_2023")

celltumor.enrichr <- enrichr(celltumor.ga$gene[1:100], dbs)
plotEnrich(celltumor.enrichr[[1]], showTerms = 1, numChar = 30, y = "Count", orderBy = "P.value", title = "Cellular Tumor - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(celltumor.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cellular Tumor - GO Cellular Component Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(size = 48, hjust = 0.8))
plotEnrich(celltumor.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cellular Tumor - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

infiltumor.enrichr <- enrichr(infiltumor.ga$gene[1:100], dbs)
plotEnrich(infiltumor.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Infiltrating tumor - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(infiltumor.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Infiltrating tumor - GO Cellular Component Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(size = 48, hjust = 0.8))
plotEnrich(infiltumor.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Infiltrating tumor - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))

le.enrichr <- enrichr(le.ga$gene[1:100], dbs)
plotEnrich(le.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Leading edge - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(le.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Leading edge - GO Cellular Component Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(size = 48, hjust = 0.8))
plotEnrich(le.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Leading edge - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

necrosis.enrichr <- enrichr(necrosis.ga$gene[1:100], dbs)
plotEnrich(necrosis.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Necrosis - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(necrosis.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Necrosis - GO Cellular Component Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(necrosis.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Necrosis - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

library(ComplexHeatmap)
library(pheatmap)
library(tidyverse)
library(viridis)

da_ga <- FindAllMarkers(gbm.annot, only.pos = TRUE)

clusters_of_interest <- c("Cellular tumour", "Infiltrating tumour", "Leading edge", "Necrosis")
filtered_data <- da_ga %>%
  filter(cluster %in% clusters_of_interest)

# Sort the genes by p_val_adj and select the top 5 genes per cluster
top_genes_per_cluster <- filtered_data %>%
  group_by(cluster) %>%
  arrange(cluster, p_val_adj) %>%  # Sort by p_val_adj (ascending, smaller p-values are more significant)
  slice_head(n = 15)  # Select the top 5 genes based on the sorted p_val_adj

# Reshape the data to have clusters as rows and genes as columns
heatmap_data <- top_genes_per_cluster %>%
  select(gene, avg_log2FC, cluster) %>%
  pivot_wider(names_from = gene, values_from = avg_log2FC)

# Create a matrix for the heatmap
heatmap_matrix <- as.matrix(heatmap_data[,-1])  # Exclude the 'cluster' column
rownames(heatmap_matrix) <- heatmap_data$cluster

pheatmap(heatmap_matrix,   # Exclude the 'cluster' column (since it's row labels)
         scale = "none",
         color = viridis(100),         # Scale the rows (optional, but useful for heatmap visualization)
         cluster_rows = FALSE,   # Cluster the rows (optional)
         cluster_cols = FALSE,   # Cluster the columns (optional)
         show_rownames = TRUE,  # Show row names (clusters)
         show_colnames = TRUE,
         fontsize_col = 18,
         fontsize_row = 32,
         na_col = "gray",
         fontfamily = "Arial",  # Show column names (genes)
         main = "Heatmap of Top 5 avg_log2FC values per Cluster")

Heatmap(heatmap_matrix, 
        name = "avg_log2FC",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        col = viridis(100), # Color for NAs
        row_title_gp = gpar(fontsize = 28, family = "Arial"),
        row_names_gp = gpar(fontsize = 28, family = "Arial"),    # Increase row names font size
        column_names_gp = gpar(fontsize = 14, family = "Arial") # Increase heatmap legend font size
)





setwd("/media/styounes/WData/Bioinformatics/reference/genehancer")

genehancer <- read.table("20221101_02.02_geneHancer_separated.sorted.bed", sep = "\t")
colnames(genehancer) <- c("chr", "start", "end", "type", "id", "score.1", "gene", "score.2")
genehancer$score.1 <- NULL
genehancer$score.2 <- NULL

ct.geneformeme <- str_split_1(celltumor.enrichr[[3]][1, "Genes"], pattern = ";")
ct.geneformeme <- c(ct.geneformeme, str_split_1(celltumor.enrichr[[3]][6, "Genes"], pattern = ";"))
ct.genehancer <- genehancer[genehancer$gene %in% ct.geneformeme, ]
setwd("/media/styounes/SData/MEGA/spatial_gbm/motif_enrichment/")
write.table(ct.genehancer, "ct.genehancer.bed", sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)
ct.results <- read.table("ct_genehancer_fimo_output.tsv", header = TRUE, sep = "\t")
sig.ct.results <- ct.results[ct.results$q.value < 0.05, ]

infiltumor.geneformeme <- str_split_1(infiltumor.enrichr[[3]][1, "Genes"], pattern = ";")
infiltumor.geneformeme <- c(infiltumor.geneformeme, str_split_1(infiltumor.enrichr[[3]][3, "Genes"], pattern = ";"))
infiltumor.geneformeme <- c(infiltumor.geneformeme, str_split_1(infiltumor.enrichr[[3]][4, "Genes"], pattern = ";"))
infiltumor.geneformeme <- c(infiltumor.geneformeme, str_split_1(infiltumor.enrichr[[3]][7, "Genes"], pattern = ";"))
infiltumor.geneformeme <- c(infiltumor.geneformeme, str_split_1(infiltumor.enrichr[[3]][11, "Genes"], pattern = ";"))
infiltumor.geneformeme <- infiltumor.ga$gene[1:100]
infil.genehancer <- genehancer[genehancer$gene %in% infiltumor.geneformeme, ]
setwd("/media/styounes/SData/MEGA/spatial_gbm/motif_enrichment/")
write.table(infil.genehancer, "infil.genehancer.bed", sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)
infil.results <- read.table("infil_genehancer_fimo_output.tsv", header = TRUE, sep = "\t")
sig.infil.results <- infil.results[infil.results$q.value < 0.05, ]

le.geneformeme <- str_split_1(le.enrichr[[3]][1, "Genes"], pattern = ";")
le.geneformeme <- c(le.geneformeme, str_split_1(le.enrichr[[3]][2, "Genes"], pattern = ";"))
le.geneformeme <- c(le.geneformeme, str_split_1(le.enrichr[[3]][4, "Genes"], pattern = ";"))
le.geneformeme <- c(le.geneformeme, str_split_1(le.enrichr[[3]][6, "Genes"], pattern = ";"))
le.geneformeme <- le.ga$gene[1:100]
le.genehancer <- genehancer[genehancer$gene %in% le.geneformeme, ]
setwd("/media/styounes/SData/MEGA/spatial_gbm/motif_enrichment/")
write.table(le.genehancer, "le.genehancer.bed", sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)
le.results <- read.table("le_genehancer_fimo_output.tsv", header = TRUE, sep = "\t")
sig.le.results <- le.results[le.results$q.value < 0.05, ]

necrosis.geneformeme <- str_split_1(necrosis.enrichr[[3]][1, "Genes"], pattern = ";")
necrosis.geneformeme <- c(necrosis.geneformeme, str_split_1(necrosis.enrichr[[3]][2, "Genes"], pattern = ";"))
necrosis.geneformeme <- c(necrosis.geneformeme, str_split_1(necrosis.enrichr[[3]][3, "Genes"], pattern = ";"))
necrosis.geneformeme <- c(necrosis.geneformeme, str_split_1(necrosis.enrichr[[3]][4, "Genes"], pattern = ";"))
necrosis.geneformeme <- c(necrosis.geneformeme, str_split_1(necrosis.enrichr[[3]][5, "Genes"], pattern = ";"))

necrosis.geneformeme <- necrosis.ga$gene[1:100]
necrosis.genehancer <- genehancer[genehancer$gene %in% necrosis.geneformeme, ]
setwd("/media/styounes/SData/MEGA/spatial_gbm/motif_enrichment/")
write.table(necrosis.genehancer, "necrosis.genehancer.bed", sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)
necrosis.results <- read.table("necrosis_genehancer_fimo_output.tsv", header = TRUE, sep = "\t")
sig.necrosis.results <- necrosis.results[necrosis.results$q.value < 0.05, ]

DefaultAssay(gbm.annot) <- "peaks"
footprint.obj <- Footprint(object = gbm.annot,  motif.name = c("EGR1", "KLF15"), genome = BSgenome.Hsapiens.UCSC.hg38)
PlotFootprint(footprint.obj, features = "KLF15", idents = c("Cellular tumour", "Infiltrating tumour", "Necrosis"), label = FALSE) & theme(text = element_text(size = 24)) & geom_line(size = 2)
PlotFootprint(footprint.obj, features = "EGR1", idents = c("Cellular tumour", "Infiltrating tumour", "Necrosis"), label = FALSE) & theme(text = element_text(size = 24)) & geom_line(size = 2)

library(stringr)
colnames(gbm.atac@meta.data)
annotation.table <- gbm.atac@meta.data
annotation.table <- annotation.table[, c("spot_annotation", "sample_id")]
goal.names <- word(rownames(annotation.table), sep = "-")
goal.names <- paste(annotation.table$sample_id, goal.names, sep = "#")
row.names(annotation.table) <- goal.names

setwd("~/Downloads")
write.table(annotation.table, file = "spot_annotation.csv", quote = FALSE, sep = ",")
