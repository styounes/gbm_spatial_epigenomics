library(Seurat)
library(Signac)
library(stringr)
library(BSgenome.Hsapiens.UCSC.hg38)
library(JASPAR2020)
library(TFBSTools)
library(dplyr)
library(igraph)
library(ggplot2)
library(CREAM)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")

gbm.atac <- readRDS("spatial_gbm_seurat_objects_filtered.RDS")
tumor_score <- readRDS("2025-aug-10-tumor-cellularity-by-spot.Rds")

# Extract gene activity data
activity_data <- GetAssayData(gbm.atac, assay = "RNA", layer = "data")

# Define thresholds (adjust based on your data distribution)
sox10_threshold <- median(activity_data["SOX10", ])

gbm.atac$SOX10_status <- ifelse(activity_data["SOX10",] > sox10_threshold, "positive", "negative")

suffix <- character()
for(s in unique(gbm.atac$sample_id)){
    subset.atac <- gbm.atac[,gbm.atac$sample_id == s]
    cell_name <- colnames(subset.atac)[1]
    suffix_number <- word(cell_name, start = 2, sep = "_")
    suffix <- c(suffix, suffix_number)
}
names(suffix) <- unique(gbm.atac$sample_id)

new_barcodes <- character()
for(s in unique(tumor_score$Sample)){
    subset.t <- tumor_score[tumor_score$Sample == s,]
    subset.t$barcode <- word(subset.t$barcode, sep = "-")
    s_number <- suffix[s]
    subset.t$barcode <- paste(subset.t$barcode, s_number, sep = "_")
    new_barcodes <- c(new_barcodes, subset.t$barcode)
}

tumor_spot <- ifelse(tumor_score$tumorSpot, "tumor", "non-tumor")
names(tumor_spot) <- new_barcodes
s_tumor <- data.frame(barcode = colnames(gbm.atac))

s_tumorspot <- character()
for(i in 1:length(s_tumor$barcode)){
    is_tumor_spot <- tumor_spot[s_tumor$barcode[i]]
    if(is.na(is_tumor_spot)){
        s_tumorspot[i] <- "not_calculated"
        next()
    } else {
        s_tumorspot[i] <- is_tumor_spot
    }
}

gbm.atac$is_tumor_spot <- s_tumorspot

cell_counts <- gbm.atac@meta.data %>%
  group_by(SOX10_status) %>%
  summarise(count = n()) %>%
  ungroup()

ggplot(cell_counts, aes(x = SOX10_status, y = count, fill = SOX10_status)) +
  geom_bar(stat = "identity") +
  labs(x = "Cell Class", 
       y = "Number of Cells", 
       title = "Cell Counts by Class (All Samples)") +  # Colors for each class
  theme_minimal() +
  theme(axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1))

gbm.atac$cell_class <- case_when(
  gbm.atac$is_tumor_spot == "tumor" & gbm.atac$SOX10_status == "positive" ~ "OPC-like",
  gbm.atac$is_tumor_spot == "tumor" & gbm.atac$SOX10_status == "negative" ~ "MES-like",
  TRUE ~ "non_tumor"
)

cell_counts <- gbm.atac@meta.data %>%
  group_by(cell_class) %>%
  summarise(count = n()) %>%
  ungroup()

ggplot(cell_counts, aes(x = cell_class, y = count, fill = cell_class)) +
  geom_bar(stat = "identity") +
  labs(x = "Cell Class", 
       y = "Number of Cells", 
       title = "Cell Counts by Class (All Samples)") +  # Colors for each class
  theme_minimal() +
  theme(axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1))

Idents(gbm.atac) <- gbm.atac$cell_class
DefaultAssay(gbm.atac) <- "peaks"
da_peaks <- FindMarkers(gbm.atac, ident.1 = "OPC-like", ident.2 = "MES-like")
da_peaks <- da_peaks[da_peaks$p_val_adj < 0.05, ]
opc_peaks <- da_peaks[da_peaks$avg_log2FC > 0, ]
mes_peaks <- da_peaks[da_peaks$avg_log2FC < 0, ]
nrow(opc_peaks)
nrow(mes_peaks)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments/super_enhancer")
opc_peak_names <- str_replace_all(rownames(opc_peaks), "-", "\t")
opc_peak_names <- sort(opc_peak_names)
write.table(opc_peak_names, file = "opc_peaks.bed", quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t") 

mes_peak_names <- str_replace_all(rownames(mes_peaks), "-", "\t")
mes_peak_names <- sort(mes_peak_names)
write.table(mes_peak_names, file = "mes_peaks.bed", quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")

cream_opc <- CREAM(in_path = "opc_peaks.bed", WScutoff = , MinLength = 100, peakNumMin = 2)
cream_mes <- CREAM(in_path = "mes_peaks.bed", WScutoff = 1, MinLength = 100, peakNumMin = 2)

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
print(cream_opc)

cream_mes$start <- as.integer(cream_mes$start)
cream_mes$end <- as.integer(cream_mes$end)
cream_mes$length <- cream_mes$end - cream_mes$start
cream_mes$nearest_gene <- mes_core_genes$gene_name
write.table(cream_mes, file = "mes_cream_cores.tsv", quote = FALSE, row.names = FALSE, sep = "\t")
print(cream_mes)
