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
library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(dplyr)
library(ggrepel)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)
future.seed = TRUE

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")

gbm.atac <- readRDS("combined_snATAC_multiome_signac.RDS")
peaks.keep <- seqnames(granges(gbm.atac)) %in% standardChromosomes(granges(gbm.atac))
gbm.atac <- gbm.atac[as.vector(peaks.keep), ]

annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "hg38"
Annotation(gbm.atac) <- annotations

gbm.atac <- NucleosomeSignal(gbm.atac)
gbm.atac <- TSSEnrichment(gbm.atac)
gbm.atac$pct_reads_in_peaks <- gbm.atac$peak_region_fragments / gbm.atac$passed_filters * 100
gbm.atac$blacklist_ratio <- FractionCountsInRegion(object = gbm.atac, assay = 'ATAC', regions = blacklist_hg38_unified)

DensityScatter(gbm.atac, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE) + theme(text = element_text(size = 28))
VlnPlot(object = gbm.atac, features = c('nCount_ATAC', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal', 'pct_reads_in_peaks'), pt.size = 0.1, ncol = 5)
VlnPlot(object = gbm.atac, features = 'pct_reads_in_peaks', pt.size = 0.1) + theme(text = element_text(size = 32), axis.text.y = element_text(size = 36), axis.title = element_blank(), axis.text.x = element_blank()) + NoLegend()

frag.hist <- FragmentHistogram(gbm.atac)
frag.hist + theme(text = element_text(size = 42))
dir.create("/media/styounes/AData/gdrive/spatial_gbm/source_data/", showWarnings = FALSE, recursive = TRUE)
write.csv(frag.hist$data, "/media/styounes/AData/gdrive/spatial_gbm/source_data/snATAC_multiome_fragment_histogram.csv", row.names = FALSE)

qc.metrics <- c("nCount_ATAC", "TSS.enrichment", "blacklist_ratio", "nucleosome_signal", "pct_reads_in_peaks")
qc.table <- data.frame(barcode = colnames(gbm.atac), gbm.atac@meta.data[, qc.metrics])
qc.fail <- cbind(
  nCount_ATAC = !(qc.table$nCount_ATAC > 10000),
  TSS.enrichment = !(qc.table$TSS.enrichment > 3),
  blacklist_ratio = !(qc.table$blacklist_ratio < 0.01),
  nucleosome_signal = !(qc.table$nucleosome_signal < 2),
  pct_reads_in_peaks = !(qc.table$pct_reads_in_peaks > 25)
)
qc.table$qc_filtered <- rowSums(qc.fail) > 0
qc.table$failed_metrics <- apply(qc.fail, 1, function(x) paste(colnames(qc.fail)[x], collapse = ";"))
dir.create("/media/styounes/AData/gdrive/spatial_gbm/source_data/", showWarnings = FALSE, recursive = TRUE)
write.csv(qc.table, "/media/styounes/AData/gdrive/spatial_gbm/source_data/snATAC_multiome_qc_metrics.csv", row.names = FALSE)

gbm.atac <- subset(gbm.atac, subset = nCount_ATAC > 10000 & TSS.enrichment > 3 & blacklist_ratio < 0.01 & nucleosome_signal < 2 & pct_reads_in_peaks > 25)
gbm.atac <- RunTFIDF(gbm.atac)
gbm.atac <- FindTopFeatures(gbm.atac, min.cutoff = 20)
gbm.atac <- RunSVD(gbm.atac)
gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'lsi')
DimPlot(gbm.atac, group.by = "sample_id", pt.size = 2)

gbm.atac <- RunHarmony(object = gbm.atac, group.by.vars = 'sample_id', reduction.use = 'lsi', assay.use = 'peaks', project.dim = FALSE)
gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'harmony')
DimPlot(gbm.atac, group.by = "sample_id", pt.size = 3) + theme(text = element_text(size = 24))
gbm.atac <- FindNeighbors(gbm.atac, reduction = 'harmony', dims = 2:30)
gbm.atac <- FindClusters(gbm.atac, verbose = TRUE, algorithm = 3, resolution = 0.4)
DimPlot(gbm.atac, group.by = "seurat_clusters", pt.size = 3, label = TRUE, label.size = 8, label.box = TRUE) + theme(text = element_text(size = 24))

DimPlot(gbm.atac, group.by = "vegfa.positive") + 
  theme(
    legend.text = element_text(size = 14),        # Adjust text size
    legend.key.size = unit(1.5, "cm")             # Adjust key (point) size
  )

gene.activities <- GeneActivity(gbm.atac)
gbm.atac[["RNA"]] <- CreateAssayObject(counts = gene.activities)
gbm.atac <- NormalizeData(object = gbm.atac, assay = 'RNA', normalization.method = 'LogNormalize', scale.factor = median(gbm.atac$nCount_RNA))

DefaultAssay(gbm.atac) <- "RNA"
all.markers <- FindAllMarkers(gbm.atac, only.pos = TRUE)
all.markers <- all.markers[all.markers$p_val_adj < 0.05, ]
all.markers <- all.markers[all.markers$avg_log2FC > 1.5, ]

FeaturePlot(gbm.atac, features = "SOX10", pt.size = 3)
FeaturePlot(gbm.atac, features = "VEGFA", pt.size = 3)

diff.features <- c("EGFR", "S100A16", "AQP1", "SOX10", "ASCL1", "PDGFRA", "GFAP", "NTRK2", "HES4", "IKZF3", "DSP", "ERG", "C1QA", "CD163", "IL4", "CD3D", "IFNG", "MOG", "MAG", "MOBP", "KCNA4", "GABRA1", "NEUROD6", "KCNV1")
DotPlot(gbm.atac, features = diff.features, dot.scale = 8, cluster.idents = TRUE) + RotatedAxis() + theme(text = element_text(size = 24), axis.text = element_text(size = 20)) + ylab("Seurat Cluster")
seurat.clusters <- gbm.atac$seurat_clusters
celltype <- character()
for(i in 1:length(seurat.clusters)){
    if(seurat.clusters[i] == "5" | seurat.clusters[i] == "8"){
        celltype[i] <- "Microglia"
    } else if(seurat.clusters[i] == "14") {
        celltype[i] <- "T-cell"
    } else if(seurat.clusters[i] == "17") {
        celltype[i] <- "Vasculature"
    }  else if(seurat.clusters[i] == "1" | seurat.clusters[i] == "7") {
        celltype[i] <- "Myelinating oligodendrocyte"
    }  else if(seurat.clusters[i] == "13" | seurat.clusters[i] == "16" | seurat.clusters[i] == "12") {
        celltype[i] <- "Neuron"
    } else {
        celltype[i] <- "Glioblastoma"
    }
}

gbm.atac$celltype <- celltype
umap_palette <- str_replace(palette(), "black", "blue")
DimPlot(gbm.atac, group.by = "celltype", pt.size = 3, cols = umap_palette) + theme(text = element_text(size = 24))
saveRDS(gbm.atac, file = "combined_snATAC_multiome_signac_analyzed.RDS")

#############ANALYZED##################
gbm.atac <- readRDS(file = "combined_snATAC_multiome_signac_analyzed.RDS")

malig.signac <- gbm.atac[, gbm.atac$celltype == "Glioblastoma"]

malig.signac <- RunUMAP(malig.signac, dims = 2:30, reduction = 'harmony')
DimPlot(malig.signac, group.by = "seurat_clusters", pt.size = 3, label = TRUE, label.size = 6)
DimPlot(malig.signac, group.by = "sample_id", pt.size = 3, label = TRUE, label.size = 6)
FeaturePlot(malig.signac, features = "SOX10", pt.size = 5, alpha = 1, cols = c("lightgray", "darkred")) + labs(color = "SOX10") + theme(text = element_text(size = 36), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = "MKI67", pt.size = 3)
FeaturePlot(malig.signac, features = "EGFR", pt.size = 3)
FeaturePlot(malig.signac, features = "VEGFA", pt.size = 6, alpha = 0.7) + labs(color = "VEGFA") + theme(text = element_text(size = 28), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = c("SOX10", "VEGFA", "MKI67"), pt.size = 2)


FeaturePlot(malig.signac, features = "AMFR", pt.size = 6, alpha = 0.7) + labs(color = "SOX10") + theme(text = element_text(size = 28), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = "GPI", pt.size = 6, alpha = 0.7) + labs(color = "SOX10") + theme(text = element_text(size = 28), legend.key.size = unit(2, "cm"))

FeaturePlot(malig.signac, features = "PDGFB", pt.size = 6, alpha = 0.7) + labs(color = "SOX10") + theme(text = element_text(size = 28), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = "PDGFRA", pt.size = 6, alpha = 0.7) + labs(color = "SOX10") + theme(text = element_text(size = 28), legend.key.size = unit(2, "cm"))
FeaturePlot(malig.signac, features = "PDGFRB", pt.size = 6, alpha = 0.7) + labs(color = "SOX10") + theme(text = element_text(size = 28), legend.key.size = unit(2, "cm"))

VlnPlot(malig.signac, features = "SOX10")
VlnPlot(malig.signac, features = "VEGFA")
VlnPlot(malig.signac, features = "EGFR")

VlnPlot(malig.signac, features = "BMP7", pt.size = 2) + coord_flip()

VlnPlot(malig.signac, features = c("SOX10", "VEGFA", "MKI67"))

library(EnhancedVolcano)
library(enrichR)

DefaultAssay(malig.signac) <- "RNA"
malig.signac$cluster10 <- ifelse(malig.signac$seurat_clusters == "10", "cluster10", "Other")
Idents(malig.signac) <- malig.signac$cluster10
c10vsOther <- FindMarkers(malig.signac, ident.1 = "cluster10", ident.2 = "Other")
c10vsOther$gene <- rownames(c10vsOther)
EnhancedVolcano(c10vsOther, lab = row.names(c10vsOther), x = "avg_log2FC", y = "p_val_adj", title = 'Cluster 10 vs Other', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 1)
DEenrichRPlot(malig.signac, ident.1 = "cluster10", ident.2 = "Other", max.genes = 200, enrich.database = "GO_Biological_Process_2023")

sox10.ga <- malig.signac[["RNA"]]@data["SOX10", ]
sox10.positive <- sox10.ga > 0.5
malig.signac$sox10.positive <- sox10.positive
Idents(malig.signac) <- malig.signac$sox10.positive
Idents(malig.signac) <- factor(Idents(malig.signac),
                           levels = c(TRUE, FALSE),
                           labels = c("SOX10-Positive", "SOX10-Negative"))

sox10vsOther <- FindMarkers(malig.signac, ident.1 = "SOX10-Positive", ident.2 = "SOX10-Negative")
sox10vsOther$gene <- rownames(sox10vsOther)
EnhancedVolcano(sox10vsOther, lab = sox10vsOther$gene, x = "avg_log2FC", y = "p_val_adj", title = 'SOX10-positive vs SOX10-negative', subtitle = "snATAC gene activity scores", 
                drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 4, FCcutoff = 1, boxedLabels = TRUE,
                titleLabSize = 32, subtitleLabSize = 24, legendLabSize = 24, axisLabSize = 24, pointSize = 6, max.overlaps = 0)

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.table(sox10vsOther, file = "sox10vsOther.snATAC.csv", row.names = FALSE, quote = FALSE, sep = ",")


sox10.markers

goi <- c("EGFR", "EMX1", "GSX2", "NKX2-1", "MBP", "CSPG4", "THRA", "THRB")
goi.vascular <- c("PECAM1", "VCAM1", "VWF", "CD34", "ETV2", "CXCR4", "CXCL12", "ENG", "ANGPT1", "ANGPT2", "ANGPTL4", "CDH11", "FLT1")
sox10vsOther[goi, ]
sox10vsOther[goi.vascular, ]

EnhancedVolcano(sox10vsOther, x = "avg_log2FC", y = "p_val_adj", lab = rownames(sox10vsOther), selectLab = goi, boxedLabels = TRUE, labSize = 8, pCutoff = 0.05, drawConnectors = TRUE, widthConnectors = 2, colConnectors = "orange", title = 'SOX10-positive vs SOX10-negative', subtitle = "snATAC gene activity scores")
EnhancedVolcano(sox10vsOther, lab = sox10vsOther$gene, x = "avg_log2FC", y = "p_val_adj", title = 'SOX10-positive vs SOX10-negative', subtitle = "snATAC gene activity scores", 
                drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 8, FCcutoff = 1, boxedLabels = TRUE,
                titleLabSize = 32, subtitleLabSize = 24, legendLabSize = 24, axisLabSize = 24, pointSize = 6, selectLab = goi)

sox10vsOther[c("THRA", "THRB"), ]

library(enrichR)
dbs <- c("GO_Molecular_Function_2023", "GO_Cellular_Component_2023", "GO_Biological_Process_2023")

sox10.genes <- sox10vsOther[sox10vsOther$p_val_adj < 0.05 & sox10vsOther$avg_log2FC > 0, ]
sox10.genes <- sox10.genes[3:nrow(sox10.genes), ]

sox10.enrichr <- enrichr(sox10.genes$gene[1:100], dbs)
plotEnrich(sox10.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "SOX10-Positive GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(sox10.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "SOX10-Positive GO Cellular Component", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(sox10.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "SOX10-Positive GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

vegfa.genes <- sox10vsOther[sox10vsOther$p_val_adj < 0.05 & sox10vsOther$avg_log2FC < 0, ]
vegfa.enrichr <- enrichr(vegfa.genes$gene[1:100], dbs)
plotEnrich(vegfa.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "SOX10-Negative GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(vegfa.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "SOX10-Negative GO Cellular Component", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(vegfa.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "SOX10-Negative GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

sox10.markers <- sox10vsOther[sox10vsOther$p_val_adj < 0.05, ]
sox10.markers <- sox10.markers[sox10.markers$avg_log2FC > 0, ]
write.table(sox10.markers, "sox10.markers.snATAC.csv", row.names = FALSE, quote = FALSE, sep = ",")

other.markers <- sox10vsOther[sox10vsOther$p_val_adj < 0.05, ]
other.markers <- other.markers[other.markers$avg_log2FC < 0, ]
write.table(other.markers, file = "other.markers.snATAC.csv", row.names = FALSE, quote = FALSE, sep = ",")

all.markers <- sox10vsOther[sox10vsOther$p_val_adj < 0.05, ]
write.table(all.markers, file = "all.markers.snATAC.csv", row.names = FALSE, quote = FALSE, sep = ",")

library(JASPAR2020)
library(TFBSTools)
library(patchwork)
library(stringr)
DefaultAssay(malig.signac) <- "ATAC"
pfm <- getMatrixSet(x= JASPAR2020, opts = list(species = 9606, all_versions = FALSE))
malig.signac <- AddMotifs(malig.signac, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)

da_peaks <- FindMarkers(malig.signac, ident.1 = "OPC-like", ident.2 = "MES-like")
da_peaks <- da_peaks[da_peaks$p_val_adj < 0.05, ]

sox10.peaks <- da_peaks[da_peaks$avg_log2FC > 0, ]
vegfa.peaks <- da_peaks[da_peaks$avg_log2FC < 0, ]

wnt9a_peaks <- sox10.peaks[str_detect(rownames(sox10.peaks), "chr1-2279"), ]
bmp7_peaks <- sox10.peaks[str_detect(rownames(sox10.peaks), "chr20-572"), ]

sox10.enriched.motifs <- FindMotifs(object = malig.signac, features = row.names(sox10.peaks))
View(sox10.enriched.motifs)
MotifPlot(object = malig.signac, motifs = c(head(rownames(sox10.enriched.motifs))[1:4], "MA1100.2", "MA1513.1")) +
  ggtitle(label = "SOX10-Positive", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

ggplot(sox10.enriched.motifs[1:20, ], aes(x = fold.enrichment, y = reorder(motif.name, fold.enrichment))) +
  geom_bar(stat = "identity", fill = "skyblue", color = "black") + # Adjust the label position if necessary
  theme_minimal() +
  labs(x = "Fold Enrichment", y = "Motif Name", title = "OPC-like TF Motifs") +
  theme(text = element_text(size = 42), axis.title.y = element_blank()) # Adjust text size of motif names

library(dplyr)
df <- sox10.enriched.motifs
df <- df[df$p.adjust < 0.05, ]
genes_to_highlight <- c("HINFP", "KLF15", "CTCFL", "HES1", "ASCL1", "PLAGL2")
df_sorted <- df %>%
  arrange(desc(fold.enrichment)) %>%
  mutate(rank = row_number() %>% rev()) %>%  # Reverse rank: n down to 1
  mutate(group = ifelse(motif.name %in% genes_to_highlight, "Highlighted SE", "Typical SE"))

ggplot(df_sorted, aes(x = rank, y = fold.enrichment, color = group)) +
  geom_point(size = 10) +
  scale_color_manual(values = c("Highlighted SE" = "red", "Typical SE" = "gray")) +
  # Add labels with connecting lines for highlighted genes
  geom_label_repel(data = subset(df_sorted, group == "Highlighted SE"),
                   aes(label = motif.name),
                   size = 8,  # Increased text size
                   color = "red",
                   force = 5,
                   box.padding = 1,
                   segment.color = "red",  # Color of the connecting line
                   segment.size = 0.5,  # Thickness of the connecting line
                   max.overlaps = Inf,  # Allow all labels to appear
                   min.segment.length = 0,
                   fill = "white") +  # Ensure lines are drawn even for close points
  labs(x = "TF Motif Enrichment",
       y = "Fold Enrichment",
       title = "OPC-specific TF Motif Enrichment") +
  theme_minimal() +
  theme(legend.position = "none",  # Remove legend
        text = element_text(size = 36))  # Adjust plot title

ggplot(df_sorted, aes(x = rank, y = fold.enrichment, color = group)) +
  geom_point(size = 10) +
  scale_color_manual(values = c("Highlighted SE" = "red", "Typical SE" = "gray")) +
  labs(x = "Ranked TF Motif Enrichment",
       y = "Fold Enrichment",
       title = "OPC-specific TF Motif Enrichment") +
  theme_minimal() +
  theme(legend.position = "none",  # Remove legend
        text = element_text(size = 36))  # Adjust plot title

ggplot(df_sorted, aes(x = rank, y = fold.enrichment, color = p.adjust, shape = group)) +
  geom_point(size = 10) + scale_color_viridis_c() +
  scale_shape_manual(values = c("Highlighted SE" = 8, "Typical SE" = 16)) +
  labs(x = "Ranked TF Motif Enrichment",
       y = "Fold Enrichment",
       title = "OPC-specific TF Motif Enrichment") +
  theme_minimal() +
  theme(legend.position = "bottom",  # Remove legend
        text = element_text(size = 36), legend.text = element_text(size = 12))  # Adjust plot title

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.csv(df_sorted, file = "4h_enriched.motifs.snATAC.csv", row.names = FALSE, quote = FALSE)

sox.genes <- c("SOX1", "SOX2", "SOX3", "SOX4", "SOX5", "SOX6", "SOX7", "SOX8", "SOX9", "SOX10")
sox.motifs <- sox10.enriched.motifs[sox10.enriched.motifs$motif.name %in% sox.genes, ]

vegfa.enriched.motifs <- FindMotifs(object = malig.signac, features = row.names(vegfa.peaks))
View(vegfa.enriched.motifs)
MotifPlot(object = malig.signac, motifs = head(rownames(vegfa.enriched.motifs))) +
  ggtitle(label = "SOX10-Negative", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

MotifPlot(object = malig.signac, motifs = c(rownames(vegfa.enriched.motifs)[1:5], "MA0727.1")) +
  ggtitle(label = "SOX10-Negative", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())  # Increase and center subtitle

ggplot(vegfa.enriched.motifs[1:20, ], aes(x = fold.enrichment, y = reorder(motif.name, fold.enrichment))) +
  geom_bar(stat = "identity", fill = "skyblue", color = "black") + # Adjust the label position if necessary
  theme_minimal() +
  labs(x = "Fold Enrichment", y = "Motif Name", title = "MES-like TF Motifs") +
  theme(text = element_text(size = 42), axis.title.y = element_blank()) # Adjust text size of motif names

df <- vegfa.enriched.motifs
df <- df[df$p.adjust < 0.05, ]
genes_to_highlight <- c("NR3C2", "FOSL2", "FOS::JUND", "FOS", "FOS::JUN")
df_sorted <- df %>%
  arrange(desc(fold.enrichment)) %>%
  mutate(rank = row_number() %>% rev()) %>%  # Reverse rank: n down to 1
  mutate(group = ifelse(motif.name %in% genes_to_highlight, "Highlighted SE", "Typical SE"))

View(vegfa.enriched.motifs)
ggplot(df_sorted, aes(x = rank, y = fold.enrichment, color = p.adjust, shape = group)) +
  geom_point(size = 10) + scale_color_viridis_c() +
  scale_shape_manual(values = c("Highlighted SE" = 8, "Typical SE" = 16)) +
  labs(x = "Ranked TF Motif Enrichment",
       y = "Fold Enrichment",
       title = "MES-specific TF Motif Enrichment") +
  theme_minimal() +
  theme(legend.position = "bottom",  # Remove legend
        text = element_text(size = 36), legend.text = element_text(size = 8))

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.csv(df_sorted, file = "4i_enriched.motifs.snATAC.csv", row.names = FALSE, quote = FALSE)


setwd("/media/styounes/WData/Bioinformatics/reference/genehancer")
genehancer <- read.table("20221101_02.02_geneHancer_separated.sorted.bed", sep = "\t")
colnames(genehancer) <- c("chr", "start", "end", "type", "id", "score.1", "gene", "score.2")
genehancer$score.1 <- NULL
genehancer$score.2 <- NULL

sox10.geneformeme <- str_split_1(sox10.enrichr[[3]][1, "Genes"], pattern = ";")
sox10.geneformeme <- c(sox10.geneformeme, str_split_1(sox10.enrichr[[3]][2, "Genes"], pattern = ";"))
sox10.geneformeme <- c(sox10.geneformeme, str_split_1(sox10.enrichr[[3]][3, "Genes"], pattern = ";"))
sox10.geneformeme <- c(sox10.geneformeme, str_split_1(sox10.enrichr[[3]][4, "Genes"], pattern = ";"))
sox10.geneformeme <- c(sox10.geneformeme, str_split_1(sox10.enrichr[[3]][5, "Genes"], pattern = ";"))
sox10.genehancer <- genehancer[genehancer$gene %in% sox10.geneformeme, ]
sox10.genehancer$chr <- str_remove(sox10.genehancer$chr, "chr")
setwd("/media/styounes/SData/projects/spatial_gbm/analysis/motif_enrichment/")
write.table(sox10.genehancer, "sox10.genehancer.bed", sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)

sox10.genehancer <- read.table("sox10.genehancer.bed", sep = "\t")
colnames(sox10.genehancer) <- c("chr", "start", "end", "type", "id", "gene")

sox10.results <- read.table("./ascl1_klf15_opc-like_fimoresults/fimo.tsv", header = TRUE, sep = "\t")
sox10.results <- sox10.results[sox10.results$q.value < 0.05, ]

/media/styounes/SData/projects/spatial_gbm/analysis/motif_enrichment/ascl1_sox10_genehancer_fimo_results

vegfa.geneformeme <- str_split_1(vegfa.enrichr[[3]][1, "Genes"], pattern = ";")
vegfa.geneformeme <- c(vegfa.geneformeme, str_split_1(vegfa.enrichr[[3]][2, "Genes"], pattern = ";"))
vegfa.geneformeme <- c(vegfa.geneformeme, str_split_1(vegfa.enrichr[[3]][3, "Genes"], pattern = ";"))
vegfa.geneformeme <- c(vegfa.geneformeme, str_split_1(vegfa.enrichr[[3]][4, "Genes"], pattern = ";"))

vegfa.geneformeme <- vegfa.genes$gene[1:100]
vegfa.genehancer <- genehancer[genehancer$gene %in% vegfa.geneformeme, ]
vegfa.genehancer$chr <- str_remove(vegfa.genehancer$chr, "chr")

setwd("/media/styounes/SData/MEGA/spatial_gbm/motif_enrichment/")
write.table(vegfa.genehancer, "vegfa.genehancer.bed", sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)
vegfa.results <- read.table("./vegfa_fimoresults/fimo.tsv", header = TRUE, sep = "\t")
vegfa.results <- vegfa.results[vegfa.results$q.value < 0.05, ]
vegfa.results

for(i in 1:nrow(sox10.results)){
  working.result <- sox10.results[i, ]
  chrom <- sox10.results$sequence_name[i]
  start <- sox10.results$start[i]
  end <- sox10.results$stop[i]
  genehancer.entry <- sox10.genehancer[sox10.genehancer$chr == chrom & sox10.genehancer$start <= end & sox10.genehancer$end >= start, ]
  if(i == 1){
    fimo.results <- cbind(working.result, genehancer.entry)
  }
  working.final <- cbind(working.result, genehancer.entry)
  fimo.results <- rbind(fimo.results, working.final)
}

final.go.term <- character()
for(i in 1:nrow(fimo.results)){
  working.gene <- fimo.results[i, "gene"]
  go.table <- sox10.enrichr[[3]][c(1, 2, 3, 4, 5), ]
  for(i in c(5, 4, 3, 2, 1)){
    if(str_detect(go.table[i, "Genes"], working.gene)){
      working.go.term <- go.table[i, "Term"]
    }
  }
  final.go.term <- c(final.go.term, working.go.term)
}
fimo.results$go_term <- final.go.term
library(igraph)
library(NetPathMiner)
library(fields)

edge_list <- data.frame(from = fimo.results$motif_alt_id, to = fimo.results$gene, weight = fimo.results$q.value, binding_region = fimo.results$type, go_term = fimo.results$go_term)
transcription_factors <- unique(fimo.results$motif_alt_id)

g <- graph_from_data_frame(edge_list, directed = TRUE)
E(g)$binding_region <- edge_list$binding_region
E(g)$q_value <- edge_list$weight

edge_colors <- colorRampPalette(c("gray80", "gray22"))(100)
edge_linetypes <- ifelse(E(g)$binding_region == "Promoter", 2, ifelse(E(g)$binding_region == "Enhancer", 1, 3))

V(g)$is_transcription_factor <- V(g)$name %in% transcription_factors
V(g)$color <- ifelse(V(g)$is_transcription_factor, "deepskyblue", "gold")
V(g)$go_term <- fimo.results$go_term[match(V(g)$name, fimo.results$gene)]
g <- setAttribute(g, "go_term", V(g)$go_term)

set.seed(24)
layout_matrix <- layoutVertexByAttr(g, "go_term", cluster.strength = 50, layout = layout_with_fr)
plot(g, layout = layout_matrix, vertex.size = 25, vertex.label.cex = 1.2, edge.width = 3, vertex.shape = "rectangle", edge.color = colorRampPalette(c("blue", "red"))(100), edge.lty = edge_linetypes, vertex.color = V(g)$color,
      vertex.label.color = "black", main = "SOX10-Positive Cells \n Transcription Factor and Gene Network by GO Term")

layout_matrix <- layout_nicely(g)
plot(g, layout = layout_matrix, vertex.size = 50, vertex.label.cex = 2.5, edge.width = 3, vertex.shape = "rectangle", edge.color = colorRampPalette(c("blue", "red"))(100), edge.lty = edge_linetypes, vertex.color = V(g)$color,
      vertex.label.color = "black", main = "SOX10-Positive Cells \n Transcription Factor and Gene Network by GO Term")

svg("ascl1_klf15_opc-like.svg", width = 8, height = 6)
plot(g, layout = layout_matrix, vertex.size = 40, vertex.label.cex = 2, edge.width = 3, vertex.shape = "rectangle", edge.color = colorRampPalette(c("blue", "red"))(100), edge.lty = edge_linetypes, vertex.color = V(g)$color,
      vertex.label.color = "black", main = "SOX10-Positive Cells \n Transcription Factor and Gene Network by GO Term")
dev.off()

legend("topleft", legend = c("Promoter", "Enhancer", "Promoter/Enhancer"), lty = c(2, 1, 3), title = "Binding Regions", col = "black", cex = 1.5, box.lwd = 1, lwd = 5)
legend("bottomleft", legend = c("Transcription Factor", "Gene"), fill = c("lightblue", "lightcoral"), title = "Node Types", cex = 1.5, box.lwd = 1)
color_gradient <- colorRampPalette(c("blue", "red"))(100)
image.plot(zlim = c(min(E(g)$q_value), max(E(g)$q_value)), col = color_gradient, legend.only = TRUE, horizontal = FALSE, legend.width = 1, legend.shrink = 0.8, axis.args = list(cex.axis = 2), main = "q-value")

enriched.motifs <- FindMotifs(object = malig.signac, features = top.da.peak)
MotifPlot(object = malig.signac, motifs = head(rownames(enriched.motifs)))

footprint.obj <- Footprint(object = malig.signac,  motif.name = c("FOS", "ASCL1", "OLIG1"), genome = BSgenome.Hsapiens.UCSC.hg38, in.peaks = TRUE)
PlotFootprint(footprint.obj, features = "FOS", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)
PlotFootprint(footprint.obj, features = "ASCL1", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)
PlotFootprint(footprint.obj, features = "OLIG1", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)

footprint.obj <- Footprint(object = malig.signac,  motif.name = c("KLF15", "CTCFL", "ZBTB14", "FOSL2", "FOS::JUND"), genome = BSgenome.Hsapiens.UCSC.hg38, in.peaks = TRUE, upstream = 100, downstream = 100)
saveRDS(footprint.obj, file = "malig.signac.with.footprint.RDS")

p2 <- PlotFootprint(footprint.obj, features = c("KLF15", "CTCFL", "ZBTB14")) & theme(text = element_text(size = 18)) & geom_line(size = 1.5)

PlotFootprint(footprint.obj, features = "KLF15", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)
PlotFootprint(footprint.obj, features = "CTCFL", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)
PlotFootprint(footprint.obj, features = "ZBTB14", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)
PlotFootprint(footprint.obj, features = "FOS::JUND", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)
PlotFootprint(footprint.obj, features = "FOSL2", label = FALSE) & theme(text = element_text(size = 36)) & geom_line(size = 3)

p2 + patchwork::plot_layout(ncol = 1, nrow = 3)

footprint.obj2 <- Footprint(object = malig.signac,  motif.name = c("FOS::JUN"), genome = BSgenome.Hsapiens.UCSC.hg38)

malig.signac <- CellCycleScoring(malig.signac, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
VlnPlot(malig.signac, features = "S.Score", pt.size = 2, alpha = 0.8) + theme(axis.text = element_text(size = 42), axis.title = element_blank(), title = element_text(size = 42)) + NoLegend()
VlnPlot(malig.signac, features = "S.Score")

# Load necessary libraries
# Load necessary libraries
library(Seurat)
library(ggplot2)
library(dplyr)

# Assuming your Seurat object is named `seurat.obj` and has metadata "G2M.Score"
# Convert the Idents and G2M.Score into a data frame for easier manipulation
df <- data.frame(Idents = Idents(malig.signac), G2M.Score = malig.signac$G2M.Score)

# Calculate the mean and standard error for each group
summary_stats <- df %>% group_by(Idents) %>% summarise(mean_G2M_Score = mean(G2M.Score, na.rm = TRUE), se_G2M_Score = sd(G2M.Score, na.rm = TRUE) / sqrt(n()))

# Run t-test to compare the G2M.Score between the two groups
t_test_results <- t.test(G2M.Score ~ Idents, data = df)

# Extract the t-test statistic and p-value
t_stat <- round(t_test_results$statistic, 3)
p_value <- round(t_test_results$p.value, 3)

# Plotting the bar plot with error bars and t-test statistic annotation
ggplot(summary_stats, aes(x = Idents, y = mean_G2M_Score)) +
  geom_bar(stat = "identity", fill = "gray42", width = 0.6) +
  geom_errorbar(aes(ymin = mean_G2M_Score - se_G2M_Score, ymax = mean_G2M_Score + se_G2M_Score),
                width = 0.2) +
  labs(title = "G2M Score by Identity", y = "Mean G2M Score", x = NULL) +
  theme_minimal() +
  annotate("text", x = 2.1, y = 0.015, label = paste("t =", t_stat, "\np =", 3.509e-12), size = 20) + theme(text = element_text(size = 42), axis.text.x = element_text(size = 50))

df <- data.frame(Idents = Idents(malig.signac), S.Score = malig.signac$S.Score)
# Calculate the mean and standard error for each group
summary_stats <- df %>% group_by(Idents) %>% summarise(mean_S_Score = mean(S.Score, na.rm = TRUE), se_S_Score = sd(S.Score, na.rm = TRUE) / sqrt(n()))

# Run t-test to compare the S.Score between the two groups
t_test_results <- t.test(S.Score ~ Idents, data = df)

# Extract the t-test statistic and p-value
t_stat <- round(t_test_results$statistic, 3)
p_value <- round(t_test_results$p.value, 3)

# Plotting the bar plot with error bars and t-test statistic annotation
ggplot(summary_stats, aes(x = Idents, y = mean_S_Score)) +
  geom_bar(stat = "identity", fill = "gray42", width = 0.6) +
  geom_errorbar(aes(ymin = mean_S_Score - se_S_Score, ymax = mean_S_Score + se_S_Score),
                width = 0.2) +
  labs(title = "S Score by Identity", y = "Mean S Score", x = NULL) +
  theme_minimal() +
  annotate("text", x = 2.1, y = 0.0042, label = paste("t =", t_stat, "\np =", 2.2e-12), size = 20) + theme(text = element_text(size = 42), axis.text.x = element_text(size = 50))

print(t_test_results)
#################Correlation#########################
DefaultAssay(malig.signac) <- "RNA"
# Load required packages
library(Seurat)
library(ggplot2)

# Extract expression data for VEGFA and SOX10
vegfa_expr <- FetchData(malig.signac, vars = "VEGFA")
sox10_expr <- FetchData(malig.signac, vars = "SOX10")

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
  geom_smooth(method = "lm", color = 'red', se = TRUE) +  # Linear regression line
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

##############Suva Scoring################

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

all_genes <- c(MES, AC, OPC, NPC)
expression_data <- FetchData(malig.signac, vars = all_genes)
gene_labels <- c(rep("MES", length(MES)), 
                 rep("AC", length(AC)), 
                 rep("OPC", length(OPC)), 
                 rep("NPC", length(NPC)))

col_annotation <- data.frame(Gene_Set = gene_labels)
rownames(col_annotation) <- all_genes
library(ComplexHeatmap)
Heatmap(expression_data, 
        name = "Gene Expression",  # Title for the heatmap legend
        row_title = "Idents",  # Label for row titles
        column_title = "Genes",  # Label for column titles
        row_split = Idents(malig.signac),  # Split rows by cell identities
        column_split = col_annotation$Gene_Set,  # Split columns by gene sets
        show_row_names = FALSE,  # Show row names (identities)
        show_column_names = TRUE,  # Show column names (genes)
        cluster_rows = FALSE,  # Cluster rows (optional)
        cluster_columns = FALSE,  # Cluster columns (optional)
        col = viridis(100),  # Color gradient
        heatmap_legend_param = list(title = "Expression")  # Adjust legend title
)

pheatmap(expression_data, 
         cluster_rows = FALSE,  # Optional, depending on whether you want to cluster the rows
         cluster_cols = FALSE,  # Optional, depending on whether you want to cluster the columns
         annotation_col = col_annotation,  # Annotate columns based on the gene sets
         show_rownames = FALSE,  # Show row names (identities)
         show_colnames = TRUE,  # Show column names (genes)
         color = viridis(100),  # Use the viridis color scale with 100 shades
         main = "Gene Expression Heatmap",
         border_color = NA,  # No borders around cells  # Adjust the height of cells
         fontsize = 12,  # Font size for the labels
         annotation_names_col = TRUE  # Display the gene set labels on top of the columns
)

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(broom)

df <- data.frame(
  Idents = Idents(malig.signac),
  MES = malig.signac$MES,
  AC = malig.signac$AC,
  OPC = malig.signac$OPC,
  NPC = malig.signac$NPC
)

# Gather the scores into a long format
df_long <- df %>%
  gather(key = "Score", value = "Value", MES, AC, OPC, NPC)

# Calculate summary statistics (mean and standard error)
summary_stats <- df_long %>%
  group_by(Idents, Score) %>%
  summarise(
    mean_value = mean(Value, na.rm = TRUE),
    se_value = sd(Value, na.rm = TRUE) / sqrt(n())
  )

# Perform t-tests for each score (MES, AC, OPC, NPC)
t_test_results <- df_long %>%
  group_by(Score) %>%
  do(tidy(t.test(Value ~ Idents, data = .))) %>%
  select(Score, statistic, p.value) %>%
  mutate(
    statistic = round(statistic, 3),
    p_value = round(p.value, 3)
  )

# Merge t-test results with summary statistics
final_stats <- summary_stats %>%
  left_join(t_test_results, by = "Score")

# Create the bar plot with error bars
ggplot(final_stats, aes(x = Score, y = mean_value, fill = Idents, group = Idents)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_errorbar(aes(ymin = mean_value - se_value, ymax = mean_value + se_value), 
                position = position_dodge(width = 0.7), width = 0.2) +
  labs(title = "Gene Expression Scores by Identity",
       x = "Score", 
       y = "Module Score") +
  theme_minimal() +
  theme(text = element_text(size = 36), axis.text.x = element_text(size = 24), axis.title.y = element_blank())

###################WNT9A Exploration#################
saveRDS(malig.signac, "malignant.signac.RDS")

malig.signac <- readRDS("malignant.signac.RDS")

wnt9a.sites <- fimo.results[fimo.results$gene == "WNT9A", ]
wnt9a.sites$chr <- paste("chr", wnt9a.sites$chr, sep = "")
wnt9a.sites <- wnt9a.sites[, -c(12, 13)]
wnt9a.sites <- wnt9a.sites[wnt9a.sites$start > 227875000, ]
wnt9a.sites <- wnt9a.sites[wnt9a.sites$stop < 227975000, ]

wnt9a.granges <- GRanges(
  seqnames = wnt9a.sites$chr,          # Column for chromosome names
  ranges = IRanges(start = wnt9a.sites$start, end = wnt9a.sites$stop), # Column for start and end positions
  color = "black"
)

wnt9a.granges <- resize(wnt9a.granges, width = width(wnt9a.granges) + 200, fix = "center")

DefaultAssay(malig.signac) <- "ATAC"
CoveragePlot(malig.signac, region = "WNT9A", extend.upstream = 34000, extend.downstream = 8000, region.highlight = wnt9a.granges) + theme(text = element_text(size = 56))

covplot <- CoveragePlot(malig.signac, region = "chr1-227886000-227955000", annotation = FALSE, peaks = FALSE, links = FALSE, region.highlight = wnt9a.granges) + theme(text = element_text(size = 30))
geneplot <- AnnotationPlot(malig.signac, region = "chr1-227886000-227955000") + theme(text = element_text(size = 30))
peakplot <- PeakPlot(malig.signac, region = "chr1-227886000-227955000") + theme(text = element_text(size = 24))
linkplot <- LinkPlot(malig.signac, region = "chr1-227886000-227955000") + theme(text = element_text(size = 24))
CombineTracks(plotlist = list(covplot, geneplot, peakplot, linkplot), heights = c(10, 6, 1, 2), widths = c(10, 3))

DefaultAssay(malig.signac) <- "ATAC"

VlnPlot(malig.signac, features = c("TGFB1", "TGFB2", "TGFB3"))
Idents(malig.signac) <- ifelse(Idents(malig.signac) == "SOX10-Positive", "OPC-like", "MES-like")
CoveragePlot(malig.signac, region = "TGFB2")

# Define the regions as a vector
regions <- rownames(wnt9a_peaks)
region_parts <- strsplit(regions, "-")
chrom <- sapply(region_parts, `[`, 1)  # Extract chromosome
start <- as.numeric(sapply(region_parts, `[`, 2))  # Extract start
end <- as.numeric(sapply(region_parts, `[`, 3))  # Extract end

# Create the GRanges object
gr <- GRanges(
  seqnames = chrom,
  ranges = IRanges(start = start, end = end)
)

gr_manual <- GRanges(seqnames = "chr1", ranges = IRanges(start = 227946155, end = 227947149), color = "black")
gr_manual2 <- GRanges(seqnames = "chr1", ranges = IRanges(start = 227914059, end = 227914964))
# View the GRanges object
print(gr)
CoveragePlot(malig.signac, region = "WNT9A", extend.upstream = 10000, extend.downstream = 10000, region.highlight = gr_manual)
CoveragePlot(malig.signac, region = "WNT9A", extend.upstream = 10000, extend.downstream = 10000, region.highlight = gr_manual2)

###########BMP7########
bmp7_peaks
CoveragePlot(malig.signac, region = "BMP7")
bmp7_peaks <- sox10.peaks[str_detect(rownames(sox10.peaks), "chr20-572"), ]
bmp7_peaks


# Define the regions as a vector
regions <- rownames(bmp7_peaks)
region_parts <- strsplit(regions, "-")
chrom <- sapply(region_parts, `[`, 1)  # Extract chromosome
start <- as.numeric(sapply(region_parts, `[`, 2))  # Extract start
end <- as.numeric(sapply(region_parts, `[`, 3))  # Extract end

# Create the GRanges object
gr <- GRanges(
  seqnames = chrom,
  ranges = IRanges(start = start, end = end)
)
gr_manual <- GRanges(seqnames = "chr20", ranges = IRanges(start = 57258917, end = 578259822), color = "black")


CoveragePlot(malig.signac, region = "BMP7", region.highlight = gr_manual, extend.downstream = 10000, extend.upstream = 10000)
##################Motif scores/ChromVAR###############

malig.signac <- RunChromVAR(object = malig.signac, genome = BSgenome.Hsapiens.UCSC.hg38)
saveRDS(malig.signac, "malignant.signac.RDS")

DefaultAssay(malig.signac) <- "chromvar"
Idents(malig.signac)

VlnPlot(malig.signac, features = "MA0513.1")
VlnPlot(malig.signac, features = "MA1557.1")

##############Coverage Plots##################

malig.signac <- readRDS("malignant.signac.RDS")
Idents(malig.signac) <- ifelse(Idents(malig.signac) == "SOX10-Positive", "OPC-like", "MES-like")

CoveragePlot(malig.signac, region = "ASCL1", extend.upstream = 1000, extend.downstream = 1000)
CoveragePlot(malig.signac, region = "FOS", extend.upstream = 1000, extend.downstream = 1000)

covplot <- CoveragePlot(malig.signac, region = "FOS", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "FOS") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "FOS", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "WNT9A", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "WNT9A") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "WNT9A", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "FOS", annotation = FALSE, peaks = FALSE, links = FALSE, extend.upstream = 2000) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "FOS") + theme(text = element_text(size = 24), title = element_text(size = 32))
CombineTracks(plotlist = list(covplot, geneplot), heights = c(8 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "ASCL1", annotation = FALSE, peaks = FALSE, links = FALSE, extend.upstream = 2000) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "ASCL1") + theme(text = element_text(size = 24), title = element_text(size = 32))
CombineTracks(plotlist = list(covplot, geneplot), heights = c(6, 2), widths = c(10, 3))
