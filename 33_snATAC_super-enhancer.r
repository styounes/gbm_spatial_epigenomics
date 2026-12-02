library(Seurat)
library(Signac)
library(CREAM)
library(GenomicRanges)
library(ggplot2)
library(dplyr)
library(stringr)
library(ggrepel)

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
malig.signac <- readRDS("malignant.signac.RDS")
Idents(malig.signac) <- ifelse(Idents(malig.signac) == "SOX10-Positive", "OPC-like", "MES-like")

DefaultAssay(malig.signac) <- "ATAC"
da_peaks <- FindMarkers(malig.signac, ident.1 = "OPC-like", ident.2 = "MES-like")
da_peaks <- da_peaks[da_peaks$p_val_adj < 0.05, ]
opc_peaks <- da_peaks[da_peaks$avg_log2FC > 0, ]
mes_peaks <- da_peaks[da_peaks$avg_log2FC < 0, ]
nrow(opc_peaks)
nrow(mes_peaks)

opc_closest_feature <- ClosestFeature(malig.signac, regions = rownames(opc_peaks))
mes_closest_feature <- ClosestFeature(malig.signac, regions = rownames(mes_peaks))

opc_peaks$nearest_gene <- opc_closest_feature$gene_name
opc_peaks$gene_distance <- opc_closest_feature$distance

mes_peaks$nearest_gene <- mes_closest_feature$gene_name
mes_peaks$gene_distance <- mes_closest_feature$distance

write.table(opc_peaks, file = "opc_differential_peaks.tsv", quote = FALSE, sep = "\t")
write.table(mes_peaks, file = "mes_differential_peaks.tsv", quote = FALSE, sep = "\t")

#######CREAM########
setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/super-enhancer")
opc_peak_names <- str_replace_all(rownames(opc_peaks), "-", "\t")
opc_peak_names <- sort(opc_peak_names)
write.table(opc_peak_names, file = "opc_peaks.bed", quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t") 

mes_peak_names <- str_replace_all(rownames(mes_peaks), "-", "\t")
mes_peak_names <- sort(mes_peak_names)
write.table(mes_peak_names, file = "mes_peaks.bed", quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")

cream_opc <- CREAM(in_path = "opc_peaks.bed", WScutoff = 1.5, MinLength = 1000, peakNumMin = 2)
cream_mes <- CREAM(in_path = "mes_peaks.bed", WScutoff = 1.5, MinLength = 1000, peakNumMin = 2)

opc_cores <- paste(cream_opc[, 1], cream_opc[, 2], cream_opc[, 3], sep = "-")
mes_cores <- paste(cream_mes[, 1], cream_mes[, 2], cream_mes[, 3], sep = "-")

opc_core_genes <- ClosestFeature(malig.signac, regions = opc_cores) 
mes_core_genes <- ClosestFeature(malig.signac, regions = mes_cores)

colnames(cream_opc) <- c("chr", "start", "end")
colnames(cream_mes) <- c("chr", "start", "end")
cream_opc <- data.frame(cream_opc)
cream_mes <- data.frame(cream_mes)

cream_opc$start <- as.integer(cream_opc$start)
cream_opc$end <- as.integer(cream_opc$end)
cream_opc$length <- cream_opc$end - cream_opc$start
cream_opc$nearest_gene <- opc_core_genes$gene_name
write.table(cream_opc, file = "opc_cream_cores.tsv", quote = FALSE, row.names = FALSE, sep = "\t")

cream_mes$start <- as.integer(cream_mes$start)
cream_mes$end <- as.integer(cream_mes$end)
cream_mes$length <- cream_mes$end - cream_mes$start
cream_mes$nearest_gene <- mes_core_genes$gene_name
write.table(cream_mes, file = "mes_cream_cores.tsv", quote = FALSE, row.names = FALSE, sep = "\t")

library(enrichR)
dbs <- c("GO_Molecular_Function_2023", "GO_Cellular_Component_2023", "GO_Biological_Process_2023")

opc.enrichr <- enrichr(cream_opc$nearest_gene, dbs)
plotEnrich(opc.enrichr[[1]], showTerms = 15, numChar = 50, y = "Count", orderBy = "P.Value", title = "GO Molecular Function from genes nearest to OPC-specific CORES") +theme(text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(opc.enrichr[[2]], showTerms = 15, numChar = 50, y = "Count", orderBy = "P.Value", title = "GO Cellular Component from genes nearest to OPC-specific CORES") +theme(text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(opc.enrichr[[3]], showTerms = 15, numChar = 50, y = "Count", orderBy = "P.Value", title = "GO Biological Process from genes nearest to OPC-specific CORES") +theme(text = element_text(size = 24), plot.title = element_text(hjust = 0.8))

mes.enrichr <- enrichr(cream_mes$nearest_gene, dbs)
plotEnrich(mes.enrichr[[1]], showTerms = 15, numChar = 50, y = "Count", orderBy = "P.Value", title = "GO Molecular Function from genes nearest to MES-specific CORES") +theme(text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(mes.enrichr[[2]], showTerms = 15, numChar = 50, y = "Count", orderBy = "P.Value", title = "GO Cellular Component from genes nearest to MES-specific CORES") +theme(text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(mes.enrichr[[3]], showTerms = 15, numChar = 50, y = "Count", orderBy = "P.Value", title = "GO Biological Process from genes nearest to MES-specific CORES") +theme(text = element_text(size = 24), plot.title = element_text(hjust = 0.8))

DefaultAssay(malig.signac) <- "ATAC"
gr_manual <- GRanges(seqnames = "chr1", ranges = IRanges(start = 227910196, end = 227920690), color = "black")
CoveragePlot(malig.signac, region = "WNT9A", extend.upstream = 5000, extend.downstream = 5000, region.highlight = gr_manual)

CoveragePlot(malig.signac, region = "ASCL1", extend.upstream = 100000, extend.downstream = 100000)

covplot <- CoveragePlot(malig.signac, region = "WNT9A", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "WNT9A") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "WNT9A", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), heights = c(10, 2), widths = c(10, 3))

gr_manual <- GRanges(seqnames = "chr4", ranges = IRanges(start = 54226380, end = 54234879), color = "black") 	
CoveragePlot(malig.signac, region = "PDGFRA", extend.upstream = 10000, extend.downstream = 10000, region.highlight = gr_manual)

gr_manual <- GRanges(seqnames = "chr12", ranges = IRanges(start = 102957199, end = 102965928), color = "black")
CoveragePlot(malig.signac, region = "ASCL1", extend.upstream = 10000, extend.downstream = 10000, region.highlight = gr_manual)

########Motif Enrichment#######
peaks <- GetAssayData(malig.signac, assay = "ATAC", layer = "ranges")
opc_gr <- makeGRangesFromDataFrame(cream_opc[, c("chr", "start", "end")])
mes_gr <- makeGRangesFromDataFrame(cream_mes[, c("chr", "start", "end")])

opc_overlaps <- findOverlaps(opc_gr, peaks, type = "any")
opc_intersecting_peaks <- peaks[subjectHits(opc_overlaps)]
opc_intersecting_peaks <- paste(seqnames(opc_intersecting_peaks), start(opc_intersecting_peaks), end(opc_intersecting_peaks), sep = "-")
opc_core_motifs <- FindMotifs(object = malig.signac, features = opc_intersecting_peaks)

mes_overlaps <- findOverlaps(mes_gr, peaks, type = "any")
mes_intersecting_peaks <- peaks[subjectHits(mes_overlaps)]
mes_intersecting_peaks <- paste(seqnames(mes_intersecting_peaks), start(mes_intersecting_peaks), end(mes_intersecting_peaks), sep = "-")
mes_core_motifs <- FindMotifs(object = malig.signac, features = mes_intersecting_peaks)

ggplot(opc_core_motifs[1:20, ], aes(x = fold.enrichment, y = reorder(motif.name, fold.enrichment))) +
  geom_bar(stat = "identity", fill = "skyblue", color = "black") + # Adjust the label position if necessary
  theme_minimal() +
  labs(x = "Fold Enrichment", y = "Motif Name", title = "OPC-like TF Motifs in COREs") +
  theme(text = element_text(size = 42), axis.title.y = element_blank()) # Adjust text size of motif names

ggplot(mes_core_motifs[1:20, ], aes(x = fold.enrichment, y = reorder(motif.name, fold.enrichment))) +
  geom_bar(stat = "identity", fill = "skyblue", color = "black") + # Adjust the label position if necessary
  theme_minimal() +
  labs(x = "Fold Enrichment", y = "Motif Name", title = "MES-like TF Motifs in COREs") +
  theme(text = element_text(size = 42), axis.title.y = element_blank()) # Adjust text size of motif names

#####Plots########
opc_core_results <- data.frame(CORE = character(), peaks = character())

for(i in 1:length(opc_gr)){
  temp_ipeaks <- findOverlaps(opc_gr[i], peaks, type = "any")
  temp_ipeaks <- peaks[subjectHits(temp_ipeaks)]
  temp_ipeaks <- paste(seqnames(temp_ipeaks), start(temp_ipeaks), end(temp_ipeaks), sep = "-")
  temp_core <- paste(seqnames(opc_gr[i]), start(opc_gr[i]), end(opc_gr[i]), sep = "-")

  temp_df <- data.frame(CORE = temp_core, peaks = temp_ipeaks)
  opc_core_results <- rbind(opc_core_results, temp_df)
}

opc_core_results$log2FC <- opc_peaks[opc_core_results$peaks, "avg_log2FC"]
opc_core_results$p_value_adj <- opc_peaks[opc_core_results$peaks, "p_val_adj"]
opc_core_results <- opc_core_results[!is.na(opc_core_results$log2FC), ]

final_opc_results <- data.frame(CORE = character(), avg_log2fc = double(), avg_pval = double())
for(core in unique(opc_core_results$CORE)){
  temp_results <- opc_core_results[opc_core_results$CORE == core,]
  avg_log2fc <- mean(as.double(temp_results$log2FC))
  avg_pval <- mean(as.double(temp_results$p_value_adj))
  temp_df <- data.frame(CORE = core, avg_log2fc = avg_log2fc, avg_pval = avg_pval)
  final_opc_results <- rbind(final_opc_results, temp_df)
}

cream_opc$avg_log2fc_contr_peaks <- final_opc_results$avg_log2fc
cream_opc$avg_pval_contr_peaks <- final_opc_results$avg_pval
final_opc_results$nearest_gene <- cream_opc$nearest_gene
df <- final_opc_results

genes_to_highlight <- c("MBP", "PDGFRA", "WNT9A", "IGF2", "BCAN", "ASCL1")

df_sorted <- df %>%
  arrange(desc(avg_log2fc)) %>%
  mutate(rank = row_number() %>% rev()) %>%  # Reverse rank: n down to 1
  mutate(group = ifelse(nearest_gene %in% genes_to_highlight, "Highlighted SE", "Typical SE"))

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.csv(df_sorted, file = "4f-super_enhancer_ranked.csv", row.names = FALSE, quote = FALSE)

ggplot(df_sorted, aes(x = rank, y = avg_log2fc, color = group)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("Highlighted SE" = "red", "Typical SE" = "gray")) +
  # Add labels with connecting lines for highlighted genes
  geom_label_repel(data = subset(df_sorted, group == "Highlighted SE"),
                  aes(label = nearest_gene),
                  size = 18,  # Increased text size
                  color = "red",
                  force = 5,
                  box.padding = 1,
                  segment.color = "red",  # Color of the connecting line
                  segment.size = 0.5,  # Thickness of the connecting line
                  max.overlaps = Inf,  # Allow all labels to appear
                  min.segment.length = 0,
                  fill = "white") +  # Ensure lines are drawn even for close points
  labs(x = "SEs/COREs ranked by decreasing log2FC",
       y = "Average log2FC of contributing peaks",
       title = "OPC-specific Super-enhancers/Cores") +
  theme_minimal() +
  theme(legend.position = "none",  # Remove legend
        text = element_text(size = 36))  # Adjust plot title

ggplot(df_sorted, aes(x = rank, y = avg_log2fc, color = group)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("Highlighted SE" = "red", "Typical SE" = "gray")) +
  labs(x = "SEs/COREs ranked by decreasing log2FC",
       y = "Average log2FC of contributing peaks",
       title = "OPC-specific Super-enhancers/Cores") +
  theme_minimal() +
  theme(legend.position = "none",  # Remove legend
        text = element_text(size = 36))  # Adjust plot title

ggplot(df_sorted, aes(x = rank, y = avg_log2fc, color = group)) +
  geom_bar(stat = "identity", fill = "gray", width = 0.5) + 
  scale_color_manual(values = c("Highlighted SE" = "red", "Typical SE" = "gray")) +
  theme_minimal() + labs(x = "Rank", y = "Average log2 Fold Change") + NoLegend()

library(pheatmap)
mat <- as.matrix(df_sorted$avg_log2fc)  # Column matrix of FC
rownames(mat) <- df_sorted$nearest_gene
annotation_row <- data.frame(Gene = df_sorted$nearest_gene)  # For side labels
pheatmap(t(mat), cluster_rows = FALSE, cluster_cols = FALSE, show_rownames = FALSE,  # Hide all row names
         main = "Ranked Super-Enhancers by log2FC")

mes_core_results <- data.frame(CORE = character(), peaks = character())

for(i in 1:length(mes_gr)){
  temp_ipeaks <- findOverlaps(mes_gr[i], peaks, type = "any")
  temp_ipeaks <- peaks[subjectHits(temp_ipeaks)]
  temp_ipeaks <- paste(seqnames(temp_ipeaks), start(temp_ipeaks), end(temp_ipeaks), sep = "-")
  temp_core <- paste(seqnames(mes_gr[i]), start(mes_gr[i]), end(mes_gr[i]), sep = "-")

  temp_df <- data.frame(CORE = temp_core, peaks = temp_ipeaks)
  mes_core_results <- rbind(mes_core_results, temp_df)
}

mes_core_results$log2FC <- mes_peaks[mes_core_results$peaks, "avg_log2FC"]
mes_core_results$p_value_adj <- mes_peaks[mes_core_results$peaks, "p_val_adj"]
mes_core_results <- mes_core_results[!is.na(mes_core_results$log2FC), ]

final_mes_results <- data.frame(CORE = character(), avg_log2fc = double(), avg_pval = double())
for(core in unique(mes_core_results$CORE)){
  temp_results <- mes_core_results[mes_core_results$CORE == core,]
  avg_log2fc <- mean(as.double(temp_results$log2FC))
  avg_pval <- mean(as.double(temp_results$p_value_adj))
  temp_df <- data.frame(CORE = core, avg_log2fc = avg_log2fc, avg_pval = avg_pval)
  final_mes_results <- rbind(final_mes_results, temp_df)
}

cream_mes$avg_log2fc_contr_peaks <- final_mes_results$avg_log2fc
cream_mes$avg_pval_contr_peaks <- final_mes_results$avg_pval
final_mes_results$nearest_gene <- cream_mes$nearest_gene
df <- final_mes_results

df$avg_log2fc <- df$avg_log2fc * -1
genes_to_highlight <- c("GLI2", "CD99", "ARID1A", "GFAP", "SMAD3")

df_sorted <- df %>%
  arrange(desc(avg_log2fc)) %>%
  mutate(rank = row_number() %>% rev()) %>%  # Reverse rank: n down to 1
  mutate(group = ifelse(nearest_gene %in% genes_to_highlight, "Highlighted SE", "Typical SE"))

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.csv(df_sorted, file = "4g-super_enhancer_ranked.csv", row.names = FALSE, quote = FALSE)

ggplot(df_sorted, aes(x = rank, y = avg_log2fc, color = group)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("Highlighted SE" = "red", "Typical SE" = "gray")) +
  # Add labels with connecting lines for highlighted genes
  geom_label_repel(data = subset(df_sorted, group == "Highlighted SE"),
                   aes(label = nearest_gene),
                   size = 18,  # Increased text size
                   color = "red",
                   force = 5,
                   box.padding = 1,
                   segment.color = "red",  # Color of the connecting line
                   segment.size = 0.5,  # Thickness of the connecting line
                   max.overlaps = Inf,  # Allow all labels to appear
                   min.segment.length = 0,
                   fill = "white") +  # Ensure lines are drawn even for close points
  labs(x = "SEs/COREs ranked by decreasing log2FC",
       y = "Average log2FC of contributing peaks",
       title = "MES-specific Super-enhancers/Cores") +
  theme_minimal() +
  theme(legend.position = "none",  # Remove legend
        text = element_text(size = 36))  # Adjust plot title


ggplot(df_sorted, aes(x = rank, y = avg_log2fc, color = group)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("Highlighted SE" = "#1C75BC", "Typical SE" = "gray")) +
  labs(x = "SEs/COREs ranked by decreasing log2FC",
       y = "Average log2FC of contributing peaks",
       title = "MES-specific Super-enhancers/Cores") +
  theme_minimal() +
  theme(legend.position = "none",  # Remove legend
        text = element_text(size = 36))  # Adjust plot title

#########All Peaks#####
DefaultAssay(malig.signac) <- "ATAC"
opc.signac <- malig.signac[, malig.signac$cell_type == "OPC-like"]
mes.signac <- malig.signac[, malig.signac$cell_type == "MES-like"]

opc_counts <- GetAssayData(opc.signac, slot = "counts")
opc_peaks <- rownames(opc_counts)[rowSums(opc_counts) > 0]

mes_counts <- GetAssayData(mes.signac, slot = "counts")
mes_peaks <- rownames(mes_counts)[rowSums(mes_counts) > 0]

#######CREAM########
setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/super-enhancer")
opc_peak_names <- str_replace_all(opc_peaks, "-", "\t")
opc_peak_names <- sort(opc_peak_names)
write.table(opc_peak_names, file = "opc_all_peaks.bed", quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t") 

mes_peak_names <- str_replace_all(mes_peaks, "-", "\t")
mes_peak_names <- sort(mes_peak_names)
write.table(mes_peak_names, file = "mes_all_peaks.bed", quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")

cream_opc <- CREAM(in_path = "opc_all_peaks.bed", WScutoff = 1.5, MinLength = 1000, peakNumMin = 2)
cream_mes <- CREAM(in_path = "mes_all_peaks.bed", WScutoff = 1.5, MinLength = 1000, peakNumMin = 2)

opc_cores <- paste(cream_opc[, 1], cream_opc[, 2], cream_opc[, 3], sep = "-")
mes_cores <- paste(cream_mes[, 1], cream_mes[, 2], cream_mes[, 3], sep = "-")

opc_core_genes <- ClosestFeature(malig.signac, regions = opc_cores) 
mes_core_genes <- ClosestFeature(malig.signac, regions = mes_cores)

colnames(cream_opc) <- c("chr", "start", "end")
colnames(cream_mes) <- c("chr", "start", "end")
cream_opc <- data.frame(cream_opc)
cream_mes <- data.frame(cream_mes)

cream_opc$start <- as.integer(cream_opc$start)
cream_opc$end <- as.integer(cream_opc$end)
cream_opc$length <- cream_opc$end - cream_opc$start
cream_opc$nearest_gene <- opc_core_genes$gene_name
write.table(cream_opc, file = "opc_cream_all_cores.tsv", quote = FALSE, row.names = FALSE, sep = "\t")

cream_mes$start <- as.integer(cream_mes$start)
cream_mes$end <- as.integer(cream_mes$end)
cream_mes$length <- cream_mes$end - cream_mes$start
cream_mes$nearest_gene <- mes_core_genes$gene_name
write.table(cream_mes, file = "mes_cream_all_cores.tsv", quote = FALSE, row.names = FALSE, sep = "\t")

opc_gr <- makeGRangesFromDataFrame(cream_opc[, c("chr", "start", "end")])
mes_gr <- makeGRangesFromDataFrame(cream_mes[, c("chr", "start", "end")])

overlaps <- findOverlaps(opc_gr, mes_gr, type = "any")
opc_non_overlapping <- seq_along(opc_gr)[-queryHits(overlaps)]
mes_non_overlapping <- seq_along(mes_gr)[-subjectHits(overlaps)]

# Subset the GenomicRanges objects to keep only non-overlapping COREs
opc_gr_non_overlapping <- opc_gr[opc_non_overlapping]
mes_gr_non_overlapping <- mes_gr[mes_non_overlapping]

# Subset the corresponding data frames
cream_opc_non_overlapping <- cream_opc[opc_non_overlapping, ]
cream_mes_non_overlapping <- cream_mes[mes_non_overlapping, ]
cat("Original OPC COREs:", nrow(cream_opc), "\n")
cat("Non-overlapping OPC COREs:", nrow(cream_opc_non_overlapping), "\n")
cat("Original MES COREs:", nrow(cream_mes), "\n")
cat("Non-overlapping MES COREs:", nrow(cream_mes_non_overlapping), "\n")

