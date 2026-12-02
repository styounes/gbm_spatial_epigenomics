library(Seurat)
library(Signac)
library(stringr)
library(GenomicRanges)
library(EnsDb.Hsapiens.v86)
library(future)
library(BiocParallel)
library(harmony)
library(clusterProfiler)
library(ggplot2)
library(org.Hs.eg.db)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")

gbm.atac <- readRDS("gbm_atac_complete.RDS")
gbm.atac <- NucleosomeSignal(gbm.atac)
gbm.atac <- TSSEnrichment(gbm.atac)
gbm.atac$blacklist_ratio <- FractionCountsInRegion(object = gbm.atac, assay = 'peaks', regions = blacklist_hg38_unified)
gbm.atac <- FRiP(gbm.atac, assay = "peaks", total.fragments = "nCount_fragments", col.name = "fraction_reads_in_peaks")

DensityScatter(gbm.atac, x = 'nCount_peaks', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE) + theme(text = element_text(size = 28))
VlnPlot(object = gbm.atac, features = c('nCount_peaks', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal'), pt.size = 0.1, ncol = 4)
FragmentHistogram(gbm.atac) + theme(text = element_text(size = 42))

# 1. Per-cell QC metrics + filter flags (same thresholds as your subset())
qc <- data.frame(
  cell = colnames(gbm.atac),
  nCount_peaks = gbm.atac$nCount_peaks,
  TSS.enrichment = gbm.atac$TSS.enrichment,
  blacklist_ratio = gbm.atac$blacklist_ratio,
  nucleosome_signal = gbm.atac$nucleosome_signal,
  fraction_reads_in_peaks = gbm.atac$fraction_reads_in_peaks,
  row.names = NULL
)

qc$pass_nCount_peaks       <- qc$nCount_peaks > 500 & qc$nCount_peaks < 15000
qc$pass_blacklist_ratio    <- qc$blacklist_ratio < 0.02
qc$pass_TSS.enrichment     <- qc$TSS.enrichment > 1.5
qc$pass_nucleosome_signal  <- qc$nucleosome_signal < 0.75 & qc$nucleosome_signal > 0.15
qc$pass_QC <- with(qc, pass_nCount_peaks & pass_blacklist_ratio &
                       pass_TSS.enrichment & pass_nucleosome_signal)
# NA metric values are dropped by subset(), so treat them as failing
qc$pass_QC[is.na(qc$pass_QC)] <- FALSE
qc$QC_filtered <- !qc$pass_QC   # TRUE = removed by QC

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data")
write.csv(qc, "e1c_qc_metrics_per_cell.csv", row.names = FALSE)

# Binned counts equivalent to the plotted histogram (100 bins, per group)
p <- FragmentHistogram(gbm.atac)
hist_df <- ggplot_build(p)$data[[1]]
hist_df <- hist_df[, c("PANEL", "x", "xmin", "xmax", "count")]
panel_map <- ggplot_build(p)$layout$layout
hist_df$group <- panel_map$group[match(hist_df$PANEL, panel_map$PANEL)]
write.csv(hist_df, "e1d_fragment_histogram_bins.csv", row.names = FALSE)

#######Quality Control###########
gbm.atac <- subset(gbm.atac, subset = nCount_peaks > 500 & nCount_peaks < 15000 & blacklist_ratio < 0.02 & TSS.enrichment > 1.5 & nucleosome_signal < 0.75 & nucleosome_signal > 0.15)
FragmentHistogram(gbm.atac)
VlnPlot(object = gbm.atac, features = c('nCount_peaks', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal'), pt.size = 0.1, ncol = 4)

gbm.atac <- RunTFIDF(gbm.atac)
gbm.atac <- FindTopFeatures(gbm.atac, min.cutoff = 'q0')
gbm.atac <- RunSVD(gbm.atac)
gbm.atac <- RunUMAP(object = gbm.atac, reduction = 'lsi', dims = 2:30)
DimPlot(object = gbm.atac, label = TRUE, pt.size = 3, group.by = "sample_id", label.size = 10, label.box = TRUE, repel = TRUE) + theme(text = element_text(size = 24)) + NoLegend()

DimPlot(object = gbm.atac, pt.size = 3, group.by = "sample_id") + theme(text = element_text(size = 24)) + NoLegend()

#Harmony will almost certainly be required
gbm.atac <- RunHarmony(object = gbm.atac, group.by.vars = 'sample_id', reduction.use = 'lsi', assay.use = 'peaks', project.dim = FALSE)
gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'harmony')
DimPlot(gbm.atac, group.by = 'sample_id', pt.size = 0.5, label = FALSE)

gene.activities <- GeneActivity(gbm.atac)
gbm.atac[["RNA"]] <- CreateAssayObject(counts = gene.activities)
gbm.atac <- NormalizeData(gbm.atac, assay = "RNA", normalization.method = "LogNormalize", scale.factor = median(gbm.atac$nCount_RNA))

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

library(TFBSTools)
library(patchwork)
library(JASPAR2020)
library(BSgenome.Hsapiens.UCSC.hg38)
DefaultAssay(gbm.atac) <- "peaks"
pfm <- getMatrixSet(x= JASPAR2020, opts = list(species = 9606, all_versions = FALSE))
gbm.atac <- AddMotifs(gbm.atac, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)

saveRDS(gbm.atac, file = "gbm_atac_filtered.RDS")

########################Add Spatial Coordinates#################
gbm.atac <- readRDS("gbm_atac_filtered.RDS")
DimPlot(gbm.atac, group.by = 'seurat_clusters', pt.size = 2, label = FALSE)

gbm.atac

#########################Clustering#########################
DefaultAssay(gbm.atac) <- "peaks"
gbm.atac <- FindNeighbors(gbm.atac, reduction = "harmony")
gbm.atac <- FindClusters(gbm.atac, verbose = TRUE, algorithm = 3, resolution = 0.4)
DimPlot(gbm.atac, reduction = "umap", group.by = "sample_id", pt.size = 1) + theme(text = element_text(size = 24))
Idents(gbm.atac) <- gbm.atac$seurat_clusters
DimPlot(gbm.atac, reduction = "umap", group.by = "seurat_clusters", pt.size = 1) + theme(text = element_text(size = 24))

DefaultAssay(gbm.atac) <- "RNA"
FeaturePlot(gbm.atac, features = c("SOX10", "VEGFA", "MKI67"), pt.size = 0.5)
VlnPlot(gbm.atac, features = c("SOX10", "VEGFA", "MKI67"))
sox10.ga <- gbm.atac[["RNA"]]@data["SOX10", ]
sox10.positive <- sox10.ga > 0.5
gbm.atac$sox10.positive <- sox10.positive
Idents(gbm.atac) <- gbm.atac$sox10.positive
sox10vsOther <- FindMarkers(gbm.atac, ident.1 = TRUE, ident.2 = FALSE)
sox10vsOther$gene <- rownames(sox10vsOther)
EnhancedVolcano(sox10vsOther, lab = sox10vsOther$gene, x = "avg_log2FC", y = "p_val_adj", title = 'SOX10-positive vs Other; spatialATAC data', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 1)
sox10vsOther["MKI67", ]

################Differential Expression######################
Idents(gbm.atac) <- gbm.atac$seurat_clusters

DefaultAssay(gbm.atac) <- "RNA"
da_ga <- FindAllMarkers(gbm.atac, only.pos = FALSE, min.pct = 0.05)
c0.ga <- da_ga[da_ga$cluster == "0", ]
c1.ga <- da_ga[da_ga$cluster == "1", ]
c2.ga <- da_ga[da_ga$cluster == "2", ]
c3.ga <- da_ga[da_ga$cluster == "3", ]
library(EnhancedVolcano)

EnhancedVolcano(c0.ga, lab = c0.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Cluster 0 vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 0.5)
EnhancedVolcano(c1.ga, lab = c1.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Cluster 1 vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 0.5)
EnhancedVolcano(c2.ga, lab = c2.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Cluster 2 vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 0.5)
EnhancedVolcano(c3.ga, lab = c3.ga$gene, x = "avg_log2FC", y = "p_val_adj", title = 'Cluster 3 vs. Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 0.5)

da_ga <- FindAllMarkers(gbm.atac, only.pos = TRUE, min.pct = 0.05)
da_ga <- da_ga[da_ga$p_val_adj < 0.05, ]
c0.ga <- da_ga[da_ga$cluster == "0", ]
c1.ga <- da_ga[da_ga$cluster == "1", ]
c2.ga <- da_ga[da_ga$cluster == "2", ]
c3.ga <- da_ga[da_ga$cluster == "3", ]

library(enrichR)
dbs <- c("GO_Molecular_Function_2023", "GO_Cellular_Component_2023", "GO_Biological_Process_2023")

c0.enrichr <- enrichr(c0.ga$gene[1:100], dbs)
plotEnrich(c0.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 0 - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(c0.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 0 - GO Cellular Component Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(c0.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 0 - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

c1.enrichr <- enrichr(c1.ga$gene[1:100], dbs)
plotEnrich(c1.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 1 - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(c1.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 1 - GO Cellular Component Function", xlab = "")  + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(c1.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 1 - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))

c2.enrichr <- enrichr(c2.ga$gene[1:100], dbs)
plotEnrich(c2.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 2 - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(c2.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 2 - GO Cellular Component Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(c2.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 2 - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

c3.enrichr <- enrichr(c3.ga$gene[1:100], dbs)
plotEnrich(c3.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 3 - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(c3.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 3 - GO Cellular Component Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(c3.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Cluster 3 - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))


c0vsc1 <- FindMarkers(gbm.atac, ident.1 = "0", ident.2 = "1")
EnhancedVolcano(c0vsc1, lab = rownames(c0vsc1), x = "avg_log2FC", y = "p_val_adj", title = 'Cluster 0 vs. Cluster 1', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 0.5)


DefaultAssay(gbm.atac) <- "peaks"
da_peaks <- FindAllMarkers(gbm.atac, min.pct = 0.05, only.pos = TRUE)
da_peaks <- da_peaks[da_peaks$p_val_adj < 0.05, ]

c0.peaks <- da_peaks[da_peaks$cluster == "0",]
c0.enriched.motifs <- FindMotifs(object = gbm.atac, features = row.names(c0.peaks))
View(c0.enriched.motifs)
MotifPlot(object = gbm.atac, motifs = head(rownames(c0.enriched.motifs))) +
  ggtitle(label = "Cluster 0", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())   # Increase and center subtitle

c1.peaks <- da_peaks[da_peaks$cluster == "1",]
c1.enriched.motifs <- FindMotifs(object = gbm.atac, features = row.names(c1.peaks))
View(c1.enriched.motifs)
MotifPlot(object = gbm.atac, motifs = head(rownames(c1.enriched.motifs))) +
  ggtitle(label = "Cluster 1", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())   # Increase and center subtitle

c2.peaks <- da_peaks[da_peaks$cluster == "2",]
c2.enriched.motifs <- FindMotifs(object = gbm.atac, features = row.names(c2.peaks))
View(c2.enriched.motifs)
MotifPlot(object = gbm.atac, motifs = head(rownames(c2.enriched.motifs))) +
  ggtitle(label = "Cluster 2", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())    # Increase and center subtitle

c3.peaks <- da_peaks[da_peaks$cluster == "3",]
c3.enriched.motifs <- FindMotifs(object = gbm.atac, features = row.names(c3.peaks))
View(c3.enriched.motifs)
MotifPlot(object = gbm.atac, motifs = head(rownames(c3.enriched.motifs))) +
  ggtitle(label = "Cluster 3", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank()) 

#######################SOX10 vs Other##################

DefaultAssay(gbm.atac) <- "RNA"
sox10.ga <- gbm.atac[["RNA"]]@data["SOX10", ]
sox10.positive <- sox10.ga > 0.5
gbm.atac$sox10.positive <- sox10.positive
Idents(gbm.atac) <- gbm.atac$sox10.positive
Idents(gbm.atac) <- factor(Idents(gbm.atac), levels = c(TRUE, FALSE), labels = c("SOX10-Positive", "SOX10-Negative"))

DefaultAssay(gbm.atac) <- "RNA"
vegfa.ga <- gbm.atac[["RNA"]]@data["VEGFA", ]
vegfa.positive <- vegfa.ga > 0.5
gbm.atac$vegfa.positive <- vegfa.positive
Idents(gbm.atac) <- gbm.atac$vegfa.positive
Idents(gbm.atac) <- factor(Idents(gbm.atac), levels = c(TRUE, FALSE), labels = c("VEGFA-Positive", "VEGFA-Negative"))

DefaultAssay(gbm.atac) <- "peaks"
footprint.obj <- Footprint(object = gbm.atac,  motif.name = "SOX10", genome = BSgenome.Hsapiens.UCSC.hg38)

# plot the footprint data for each group of cells
p2 <- PlotFootprint(footprint.obj, features = "SOX10")
p2 + patchwork::plot_layout(ncol = 1)

gbm.atac <- CellCycleScoring(gbm.atac, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
cycling.genes <- c("MKI67", "RRM2")
gbm.atac <- AddModuleScore(gbm.atac, features = list(cycling.genes), name = "Cycling")
VlnPlot(gbm.atac, features = "MKI67")
VlnPlot(gbm.atac, features = "RRM2")
FeaturePlot(gbm.atac, features = "Cycling1", pt.size = 2)

# Load necessary libraries
library(Seurat)
library(ggplot2)
library(dplyr)

df <- data.frame(
  Idents = Idents(gbm.atac),
  Cycling1 = gbm.atac$Cycling1
)

# Calculate the mean and standard error for each group
summary_stats <- df %>%
  group_by(Idents) %>%
  summarise(
    mean_Cycling1 = mean(Cycling1, na.rm = TRUE),
    se_Cycling1 = sd(Cycling1, na.rm = TRUE) / sqrt(n())
  )

p <- ggplot(summary_stats, aes(x = Idents, y = mean_Cycling1)) +
  geom_bar(stat = "identity", fill = "lightblue", width = 0.6) +
  geom_errorbar(aes(ymin = mean_Cycling1 - se_Cycling1, ymax = mean_Cycling1 + se_Cycling1),
                width = 0.2) +
  labs(title = "Cycling1 Score by Identity", y = "Mean Cycling1 Score", x = "Identity") +
  theme_minimal()

print(p)

t_test_results <- t.test(Cycling1 ~ Idents, data = df)
print(t_test_results)


sox10_cutoff <- 0.5
vegfa_cutoff <- 0.5
gbm.atac$SOX10_positive <- FetchData(gbm.atac, vars = "SOX10") > sox10_cutoff
gbm.atac$VEGFA_positive <- FetchData(gbm.atac, vars = "VEGFA") > vegfa_cutoff
gbm.atac$Expression_Category <- with(
  gbm.atac@meta.data,
  ifelse(SOX10_positive & VEGFA_positive, "Positive for Both",
         ifelse(SOX10_positive & !VEGFA_positive, "SOX10 Positive",
                ifelse(!SOX10_positive & VEGFA_positive, "VEGFA Positive",
                       "Negative for Both")))
)
Idents(gbm.atac) <- gbm.atac$Expression_Category

cell_counts <- table(Idents(gbm.atac))
cell_counts_df <- as.data.frame(cell_counts)
colnames(cell_counts_df) <- c("Identity", "Cell_Count")
library(ggplot2)

ggplot(cell_counts_df, aes(x = Identity, y = Cell_Count, fill = Identity)) +
  geom_bar(stat = "identity") +
  labs(title = "Number of Cells per Identity", x = "Identity", y = "Cell Count") +
  theme_minimal() +
  scale_fill_manual(values = c("Negative for Both" = "#6d6d6d", "VEGFA Positive" = "blue", "SOX10 Positive" = "red", "Positive for Both" = "purple")) +
  theme(text = element_text(size = 24), axis.text.x = element_text(angle = 45, hjust = 1, size = 24), axis.title.x = element_blank())  # Rotate x-axis labels for readability

cell_percentages <- (cell_counts / sum(cell_counts)) * 100
cell_percentages_df <- as.data.frame(cell_percentages)
colnames(cell_percentages_df) <- c("Identity", "Percentage")
library(ggplot2)

ggplot(cell_percentages_df, aes(x = Identity, y = Percentage, fill = Identity)) +
  geom_bar(stat = "identity") +
  labs(title = "Percentage of Cells per Identity", x = "Identity", y = "Percentage") +
  theme_minimal() +
  scale_fill_manual(values = c("Negative for Both" = "#6d6d6d", "VEGFA Positive" = "blue", "SOX10 Positive" = "red", "Positive for Both" = "yellow2")) +
  theme(text = element_text(size = 32), axis.text.x = element_text(angle = 45, hjust = 1, size = 24), axis.title.x = element_blank())  # Rotate x-axis labels for readability

#################Correlation#########################
DefaultAssay(gbm.atac) <- "RNA"
# Load required packages
library(Seurat)
library(ggplot2)

# Extract expression data for VEGFA and SOX10
vegfa_expr <- FetchData(gbm.atac, vars = "VEGFA")
sox10_expr <- FetchData(gbm.atac, vars = "SOX10")

# Ensure they are in the same order and not missing
vegfa_values <- vegfa_expr$VEGFA
sox10_values <- sox10_expr$SOX10

# Perform Pearson correlation test
cor_test <- cor.test(vegfa_values, sox10_values, method = "pearson")

# Extract the correlation coefficient and p-value
correlation <- cor_test$estimate
p_value <- cor_test$p.value

# Create a scatter plot
p <- ggplot(data = data.frame(VEGFA = vegfa_values, SOX10 = sox10_values), aes(x = VEGFA, y = SOX10)) +
  geom_point(color = 'blue', alpha = 0.6) +   # Scatter points
  geom_smooth(method = "lm", color = 'red', se = FALSE) +  # Linear regression line
  labs(title = "Scatter Plot of VEGFA vs SOX10 Expression",
       x = "VEGFA Expression",
       y = "SOX10 Expression") +
  theme_minimal() + theme(text = element_text(size = 28))

# Add a text box with correlation and p-value information
p <- p + annotate("text", x = Inf, y = Inf, 
                  label = paste0("Pearson correlation: ", round(correlation, 2), 
                                 "\nP-value: ", signif(p_value, 3)),
                  hjust = 1.1, vjust = 2, size = 12, color = "black", fontface = "italic")

print(p)
# Print the plot
# Load required packages
library(Seurat)
library(dplyr)

# Ensure your Seurat object has a sample identifier in its metadata (e.g., sample_id)
# Fetch expression data for VEGFA and SOX10 and combine with sample IDs
expr_data <- FetchData(gbm.atac, vars = c("VEGFA", "SOX10"))
expr_data$sample_id <- gbm.atac$sample_id  # Ensure sample_id is present in metadata

# Calculate Pearson correlation for each sample
cor_results <- expr_data %>%
  group_by(sample_id) %>%
  summarize(correlation = cor(VEGFA, SOX10, method = "pearson"))

# View the correlation results
print(cor_results)

# Load ggplot2 for visualization
library(ggplot2)

# Create a boxplot or violin plot of correlations across samples
p <- ggplot(cor_results, aes(x = sample_id, y = correlation)) +
  geom_boxplot(fill = "#000000", color = "black", alpha = 0.7) +  # Boxplot
  # You can replace with geom_violin() if you prefer a violin plot
  labs(title = "Pearson Correlation of VEGFA and SOX10 per Sample",
       x = "Sample ID",
       y = "Pearson Correlation") +
  theme_minimal() +
  theme(text = element_text(size = 24), axis.text.x = element_text(angle = 90, hjust = 1))

p <- ggplot(cor_results, aes(x = sample_id, y = correlation)) +
  geom_boxplot(fill = "lightblue", color = "black", alpha = 0.7, outlier.shape = NA) +  # Boxplot without default outliers
  geom_jitter(width = 0.2, size = 3, color = "red", alpha = 0.8) +  # Add jittered points to show individual sample correlations
  labs(title = "Pearson Correlation of VEGFA and SOX10 per Sample",
       x = "Sample ID",
       y = "Pearson Correlation") +
  theme_minimal(base_size = 16) +  # Increase base size for all text elements
  theme(
    plot.title = element_text(size = 20, face = "bold"),   # Title text size
    axis.title.x = element_text(size = 18),  # X-axis title text size
    axis.title.y = element_text(size = 18),  # Y-axis title text size
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1)      # X and Y axis tick label size
  )


# Print the plot
print(p)


#######################Smoothing########################

library(fields)
library(Matrix)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggnewscale)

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
temp_matrix[i]

signac.tmp <- gbm.atac[, gbm.atac$sample_id == "SM4396"]
feature_data <- FetchData(signac.tmp, vars = c("SOX10", "VEGFA"))
# Create a data frame for ggplot
smooth_data <- data.frame(
    xcoord = Embeddings(signac.tmp, "spatial")[, 1],
    ycoord = Embeddings(signac.tmp, "spatial")[, 2],
    SOX10 = feature_data$SOX10,
    VEGFA = feature_data$VEGFA
)
smooth_data$xy <- paste(smooth_data$xcoord, smooth_data$ycoord, sep = "_")

smoothed_matrix_sox10 <- smooth_matrix(smooth_data, "xcoord", "ycoord", "SOX10")
smoothed_matrix_vegfa <- smooth_matrix(smooth_data, "xcoord", "ycoord", "VEGFA")
smoothed_matrix <- smoothed_matrix_sox10
smoothed_matrix$value2 <- smoothed_matrix_vegfa$value

ggplot(smoothed_matrix) +
    geom_point(aes(x = X, y = Y, color = value), alpha = 0.5, size = 7, shape = 15) +
    scale_color_gradient2(low = "yellow", mid = "#e7e7e7", high = "blue", name = "SOX10") +
    new_scale_color() +
    geom_point(aes(x = X, y = Y, color = value2), alpha = 0.5, size = 7, shape = 15) +
    scale_color_gradient2(low = "yellow", mid = "#e7e7e7", high = "yellow", name = "VEGFA", midpoint = 0) +
    theme_minimal() +
    labs(title = sprintf("SM4396")) +
    theme(legend.position = "right", 
        legend.title = element_text(size = 12)) +
    coord_fixed()

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/signac_all")
for(sample_id in unique(gbm.atac$sample_id)){
    signac.tmp <- gbm.atac[, gbm.atac$sample_id == sample_id]
    feature_data <- FetchData(signac.tmp, vars = c("SOX10", "VEGFA"))
    # Create a data frame for ggplot
    smooth_data <- data.frame(
        xcoord = Embeddings(signac.tmp, "spatial")[, 1],
        ycoord = Embeddings(signac.tmp, "spatial")[, 2],
        SOX10 = feature_data$SOX10,
        VEGFA = feature_data$VEGFA
    )
    smooth_data$xy <- paste(smooth_data$xcoord, smooth_data$ycoord, sep = "_")

    smoothed_matrix_sox10 <- smooth_matrix(smooth_data, "xcoord", "ycoord", "SOX10")
    smoothed_matrix_vegfa <- smooth_matrix(smooth_data, "xcoord", "ycoord", "VEGFA")
    smoothed_matrix <- smoothed_matrix_sox10
    smoothed_matrix$value2 <- smoothed_matrix_vegfa$value

    combined_plot <- ggplot(smoothed_matrix) +
        geom_point(aes(x = X, y = Y, color = value), alpha = 0.5, size = 3, shape = 15) +
        scale_color_gradient2(low = "yellow", mid = "#e7e7e7", high = "blue", name = "SOX10") +
        new_scale_color() +
        geom_point(aes(x = X, y = Y, color = value2), alpha = 0.5, size = 3, shape = 15) +
        scale_color_gradient2(low = "yellow", mid = "#e7e7e7", high = "yellow", name = "VEGFA", midpoint = 0) +
        theme_minimal() +
        labs(title = sprintf("%s", sample_id)) +
        theme(legend.position = "right", 
            legend.title = element_text(size = 12)) +
        coord_fixed()

    ggsave(filename = sprintf("%s_vegfa_sox10_spatial_plot.jpg", sample_id), plot = combined_plot, width = 8, height = 6, dpi = 300)
}

############################CNV######################

sm4486.signac <- gbm.atac[, gbm.atac$sample_id == "SM4486"]
colnames(sm4486.signac) <- word(colnames(sm4486.signac), sep = "-", start = 1)

chr7.cellularity <- read.table("../SM4486_chr7_cellularity.tsv", sep = "\t", row.names = 1)
rownames(chr7.cellularity) <- str_remove(rownames(chr7.cellularity), ".1")
chr7.cellularity$barcode <- rownames(chr7.cellularity)
chr7.cellularity <- chr7.cellularity[sort(chr7.cellularity$barcode), ]
chr7.cellularity <- chr7.cellularity[chr7.cellularity$barcode %in% colnames(sm4486.signac), ]

sm4486.signac <- sm4486.signac[, colnames(sm4486.signac) %in% chr7.cellularity$barcode]
sm4486.signac$chr7_cellularity <- chr7.cellularity$cellularity_chr7q

View(chr7.cellularity)
FeaturePlot(sm4486.signac, features = c("SOX10", "chr7_cellularity"), pt.size = 3, reduction = "spatial")
sm4486.signac$sox10 <- ifelse(FetchData(sm4486.signac, vars = "SOX10") > 0.5, "Positive", "Negative")
DimPlot(sm4486.signac, group.by = "sox10", reduction = "spatial", pt.size = 5)

library(ggplot2)
VlnPlot(sm4486.signac, features = "chr7_cellularity", group.by = "sox10", pt.size = 2) + labs(x = "SOX10")

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_spatial_atac")
saveRDS(gbm.atac, file = "unfiltered_spatial_atac_all_samples.RDS")
gbm.atac <- readRDS("unfiltered_spatial_atac_all_samples.RDS")

##########ChromVar Motif Spatial Plots########
library(viridis)
library(RColorBrewer)
DefaultAssay(gbm.atac) <- "chromvar"

#HOXA1: MA1495.1
#KLF15: MA1513.1
#SOX15: MA1152.1
#CEBPA: MA0102.4

setwd("/media/styounes/SData/MEGA/spatial_gbm/spatial_plots/motif_scores")
unique_samples <- unique(gbm.atac$sample_id)
colors <- scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
for(sample in unique_samples) {
  subset.atac <- subset(gbm.atac, sample_id == sample)
  plot <- FeaturePlot(subset.atac, features = "MA1495.1", reduction = "spatial", pt.size = 1.25) + ggtitle(label = paste0(sample, " - HOXA1")) + theme(text = element_text(size = 20)) + colors
  ggsave(filename = paste0(sample, "_HOXA1.jpg"), plot = plot, width = 4.5, height = 4)
  plot <- FeaturePlot(subset.atac, features = "MA1513.1", reduction = "spatial", pt.size = 1.25) + ggtitle(label = paste0(sample, " - KLF15")) + theme(text = element_text(size = 20)) + colors
  ggsave(filename = paste0(sample, "_KLF15.jpg"), plot = plot, width = 4.5, height = 4)
  plot <- FeaturePlot(subset.atac, features = "MA1152.1", reduction = "spatial", pt.size = 1.25) + ggtitle(label = paste0(sample, " - SOX15")) + theme(text = element_text(size = 20)) + colors
  ggsave(filename = paste0(sample, "_SOX15.jpg"), plot = plot, width = 4.5, height = 4)
  plot <- FeaturePlot(subset.atac, features = "MA0102.4", reduction = "spatial", pt.size = 1.25) + ggtitle(label = paste0(sample, " - CEBPA")) + theme(text = element_text(size = 20)) + colors
  ggsave(filename = paste0(sample, "_CEBPA.jpg"), plot = plot, width = 4.5, height = 4)
}

subset.atac <- gbm.atac[, gbm.atac$sample_id == "SM4664"]

colors <- scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
FeaturePlot(subset.atac, features = "MA1495.1", reduction = "spatial", pt.size = 8) + colors

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/spatial_atac_allspots_sox10_vegfa_unsmoothed_FeaturePlotBlend")
unique_samples <- unique(gbm.atac$sample_id)
for (sample in unique_samples) {
    sample_object <- subset(gbm.atac, sample_id == sample)
    features <- c("SOX10", "VEGFA")
    plot <- FeaturePlotBlend(sample_object, features = features, point_size = 1.5, reduction = "spatial") + ggtitle(label = sample)
    ggsave(filename = paste0(sample, "_FeaturePlotBlend.jpg"), plot = plot, width = 14, height = 4)
}

###########KLF15 Network#############
library(dplyr)
gbm.atac <- readRDS("spatialATAC_seurat.RDS")

DefaultAssay(gbm.atac) <- "RNA"
gbm.atac <- ScaleData(gbm.atac)

klf15_scores <- FetchData(gbm.atac, vars = "KLF15", assay = "chromvar")
gbm.atac$klf15_bin <- ntile(klf15_scores$KLF15, n = 4)  # Divides into 4 groups (1 = lowest, 4 = highest)
gbm.atac$klf15_bin <- factor(gbm.atac$klf15_bin, 
                               levels = 1:4, 
                               labels = c("Q1_negatively_enriched", "Q2", "Q3", "Q4_enriched"))

table(gbm.atac$klf15_bin)

Idents(gbm.atac) <- gbm.atac$klf15_bin

klf15.ga <- FindMarkers(gbm.atac, ident.1 = "Q4_enriched", ident.2 = "Q1_negatively_enriched")

genes_to_plot <- c("CD24", "SOX10", "WNT9A")
klf15.ga[genes_to_plot, ]
VlnPlot(gbm.atac, features = genes_to_plot)
