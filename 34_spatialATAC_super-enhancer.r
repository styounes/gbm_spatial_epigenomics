library(Seurat)
library(Signac)
library(stringr)
library(BSgenome.Hsapiens.UCSC.hg38)
library(JASPAR2020)
library(TFBSTools)
library(dplyr)
library(igraph)
library(ggplot2)
library(RANN)
library(MERINGUE)
library(metap)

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

# Example: Define your regions (replace with your actual peak strings)
setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/super-enhancer")
opc_cream <- read.table(file = "opc_cream_cores.tsv", header = TRUE)
mes_cream <- read.table(file = "mes_cream_cores.tsv", header = TRUE)

peaks <- GetAssayData(gbm.atac, assay = "peaks", layer = "ranges")
opc_gr <- makeGRangesFromDataFrame(opc_cream[, c("chr", "start", "end")])
mes_gr <- makeGRangesFromDataFrame(mes_cream[, c("chr", "start", "end")])

opc_overlaps <- findOverlaps(opc_gr, peaks, type = "any")
opc_intersecting_peaks <- peaks[subjectHits(opc_overlaps)]
opc_intersecting_peaks <- paste(seqnames(opc_intersecting_peaks), start(opc_intersecting_peaks), end(opc_intersecting_peaks), sep = "-")

mes_overlaps <- findOverlaps(mes_gr, peaks, type = "any")
mes_intersecting_peaks <- peaks[subjectHits(mes_overlaps)]
mes_intersecting_peaks <- paste(seqnames(mes_intersecting_peaks), start(mes_intersecting_peaks), end(mes_intersecting_peaks), sep = "-")

cores_for_chromvar <- list(opc_intersecting_peaks, mes_intersecting_peaks)  # Add your regions here
names(cores_for_chromvar) <- c("OPC_Cores", "MES_Cores")

# Add the chromatin module (assumes 'peaks' assay; adjust if different)
gbm.atac <- AddChromatinModule(
  object = gbm.atac,
  features = cores_for_chromvar,  # List of lists if multiple modules
  genome = BSgenome.Hsapiens.UCSC.hg38,
  assay = "peaks",  # Prefix for the metadata column
  verbose = TRUE)

DefaultAssay(gbm.atac) <- "RNA"
gbm.atac <- AddModuleScore(gbm.atac, features = list("SOX10"), name = "SOX10")
# The score is now in metadata as 'MyChromModule' (deviation score)
head(gbm.atac@meta.data)
subset.atac <- gbm.atac[,gbm.atac$sample_id == "SM4486"]

SpatialFeaturePlot(subset.atac, feature = c("OPC-Cores"), pt.size.factor = 3, min.cutoff = 1, shape = 22, image.alpha = 0)

# Define max lag (adjust as needed)
max_lag <- 5

# Prepare metadata and coordinates
data_df <- gbm.atac@meta.data
data_df$cell <- rownames(gbm.atac@meta.data)

# Function to generate neighbor coordinates at a given order (distance)
iterate_neighbor <- function(cells_oi_row, cells_oi_col, n_order) {
  neighbor <- c()
  for (i in 1:length(cells_oi_row)) {
    r <- cells_oi_row[i]
    c <- cells_oi_col[i]
    for (dx in -n_order:n_order) {
      abs_dx <- abs(dx)
      dy_abs <- n_order - abs_dx
      if (dy_abs == 0) {
        if (abs_dx == 0) next # Skip center
        neighbor <- c(neighbor, paste(r + dx, c, sep = ","))
      } else {
        neighbor <- c(neighbor, paste(r + dx, c + dy_abs, sep = ","))
        neighbor <- c(neighbor, paste(r + dx, c - dy_abs, sep = ","))
      }
    }
  }
  neighbor <- unique(neighbor)
  return(neighbor)
}

# Function to build adjacency lists for cells of a specified class
adjacency_list_builder <- function(sample_df, cell_class, max_lag = 5) {
  sample_df$coords <- paste(sample_df$spatial_coordinate_row, sample_df$spatial_coordinate_column, sep = ",")

  cells_oi <- sample_df$cell[sample_df$cell_class == cell_class]
  cells_oi_row <- sample_df$spatial_coordinate_row[match(cells_oi, sample_df$cell)]
  cells_oi_col <- sample_df$spatial_coordinate_column[match(cells_oi, sample_df$cell)]
  excluded_coords <- sample_df$coords[match(cells_oi, sample_df$cell)]

  adj_list <- list(zero_n = cells_oi)
  
  for (k in 1:max_lag) {
    k_neighbor <- iterate_neighbor(cells_oi_row, cells_oi_col, k)
    k_neighbor <- k_neighbor[!k_neighbor %in% excluded_coords]
    cells_kn <- sample_df$cell[sample_df$coords %in% k_neighbor]
    adj_list[[paste0("n_", k)]] <- cells_kn
    excluded_coords <- c(excluded_coords, k_neighbor)
  }

  return(adj_list)
}

# Function to get spots at exact min-distance k
get_spots_at_distance <- function(adj_list, k) {
  if (k == 0) return(adj_list$zero_n)
  return(adj_list[[paste0("n_", k)]])
}

# Function to compute spatial lags for a given cell class
compute_spatial_lags <- function(data_df, gbm.atac, max_lag, cell_class) {
  results <- list()
  results_scc <- list() # Store per sample or aggregate
  unique_samples <- unique(gbm.atac$sample_id)

  for (sample in unique_samples) {
    sample_df <- data_df %>% filter(sample_id == sample)
    sample_dp_cells <- sample_df$cell[sample_df$cell_class == cell_class]
    
    if (length(sample_dp_cells) == 0) next  # Skip if no cells of the specified class
    
    # Build adjacency list for this sample
    adj_list <- adjacency_list_builder(sample_df, cell_class, max_lag)
    
    # For each lag, compute mean and sd over the group
    lag_results <- data.frame(lag = 0:max_lag, mean = NA, sd = NA)
    
    for (k in 0:max_lag) {
      neighbors_k <- get_spots_at_distance(adj_list, k)
      if (length(neighbors_k) == 0) next
      scores_k <- sample_df$'MES-Spatial-Cores'[match(neighbors_k, sample_df$cell)]
      if (length(scores_k) > 0) {
        lag_results$mean[lag_results$lag == k] <- mean(scores_k, na.rm = TRUE)
        lag_results$sd[lag_results$lag == k] <- sd(scores_k, na.rm = TRUE)
      }
    }
    
    results[[sample]] <- lag_results
  }
  
  return(results)
}

# Example usage
results <- compute_spatial_lags(data_df, gbm.atac, max_lag = 5, cell_class = "OPC-like")

# To aggregate across samples (if desired, e.g., weighted average)
aggregate_results <- bind_rows(results, .id = "sample") %>%
  group_by(lag) %>%
  summarise(overall_mean = mean(mean, na.rm = TRUE),
            overall_sd = mean(sd, na.rm = TRUE))  # Or use pooled variance if preferred
print(aggregate_results)

# Create the plot
ggplot(aggregate_results, aes(x = lag, y = overall_mean)) +
  geom_line(color = "#1F77B4", linewidth = 1) +  # Line connecting points
  geom_point(size = 15, color = "#1F77B4") +      # Points at each lag
  geom_errorbar(aes(ymin = overall_mean - overall_sd, 
                    ymax = overall_mean + overall_sd), 
                width = 0.2, color = "#1F77B4") +  # Error bars (±1 SD)
  labs(x = "Spatial Lag (Spot Distance)", 
       y = "Mean Chromatin Module Score", 
       title = "OPC-Core Module Score by Spatial Lag (Aggregated Across Samples)") +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 24),
    plot.title = element_text(size = 36, hjust = 0.5)
  )

# Combine per-sample results
sample_results_df <- bind_rows(results, .id = "sample")

# Plot with facets
ggplot(sample_results_df, aes(x = lag, y = mean)) +
  geom_line(color = "#1F77B4", linewidth = 1) +
  geom_point(size = 2, color = "#1F77B4") +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), 
                width = 0.1, color = "#1F77B4") +
  facet_wrap(~ sample, ncol = 5) +  # Adjust ncol for layout (5 columns for 27 samples)
  labs(x = "Spatial Lag (Spot Distance)", 
       y = "Mean Chromatin Module Score", 
       title = "OPC-Core Module Score by Spatial Lag (Per Sample)") +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 24),
    plot.title = element_text(size = 36, hjust = 0.5),
    strip.text = element_text(size = 10)
  )

# Optional: Save
# Load required library
library(dplyr)

# Get counts of cells per cell_class (overall)
cell_counts <- gbm.atac@meta.data %>%
  group_by(cell_class) %>%
  summarise(count = n()) %>%
  ungroup()

ggplot(cell_counts, aes(x = cell_class, y = count, fill = cell_class)) +
  geom_bar(stat = "identity") +
  labs(x = "Cell Class", 
       y = "Number of Cells", 
       title = "Cell Counts by Class (All Samples)") +
  scale_fill_manual(values = c("SOX2+SOX10+" = "#1F77B4", 
                               "SOX2+SOX10-" = "#FF7F0E", 
                               "non_tumor" = "#2CA02C")) +  # Colors for each class
  theme_minimal() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1)  # Rotate x-axis labels for readability
  )
cell_counts_per_sample <- gbm.atac@meta.data %>%
  group_by(sample_id, cell_class) %>%
  summarise(count = n()) %>%
  ungroup()

# Plot with facets
ggplot(cell_counts_per_sample, aes(x = cell_class, y = count, fill = cell_class)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ sample_id, ncol = 5) +  # Adjust ncol for layout
  labs(x = "Cell Class", 
       y = "Number of Cells", 
       title = "Cell Counts by Class (Per Sample)") +
  scale_fill_manual(values = c("SOX2+SOX10+" = "#1F77B4", 
                               "SOX2+SOX10-" = "#FF7F0E", 
                               "non_tumor" = "#2CA02C")) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 10)
  )


#########Spatial based Super-enhancers###########

# Example: Define your regions (replace with your actual peak strings)
setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments/super_enhancer")
opc_cream <- read.table(file = "opc_cream_cores.tsv", header = TRUE)
mes_cream <- read.table(file = "mes_cream_cores.tsv", header = TRUE)

peaks <- GetAssayData(gbm.atac, assay = "peaks", layer = "ranges")
opc_gr <- makeGRangesFromDataFrame(opc_cream[, c("chr", "start", "end")])
mes_gr <- makeGRangesFromDataFrame(mes_cream[, c("chr", "start", "end")])

opc_overlaps <- findOverlaps(opc_gr, peaks, type = "any")
opc_intersecting_peaks <- peaks[subjectHits(opc_overlaps)]
opc_intersecting_peaks <- paste(seqnames(opc_intersecting_peaks), start(opc_intersecting_peaks), end(opc_intersecting_peaks), sep = "-")

mes_overlaps <- findOverlaps(mes_gr, peaks, type = "any")
mes_intersecting_peaks <- peaks[subjectHits(mes_overlaps)]
mes_intersecting_peaks <- paste(seqnames(mes_intersecting_peaks), start(mes_intersecting_peaks), end(mes_intersecting_peaks), sep = "-")

cores_for_chromvar <- list(opc_intersecting_peaks, mes_intersecting_peaks)  # Add your regions here
names(cores_for_chromvar) <- c("OPC_Spatial_Cores", "MES_Spatial_Cores")

# Add the chromatin module (assumes 'peaks' assay; adjust if different)
gbm.atac <- AddChromatinModule(
  object = gbm.atac,
  features = cores_for_chromvar,  # List of lists if multiple modules
  genome = BSgenome.Hsapiens.UCSC.hg38,
  assay = "peaks",  # Prefix for the metadata column
  verbose = TRUE)

subset.atac <- gbm.atac[,gbm.atac$sample_id == "SM4486"]
SpatialFeaturePlot(subset.atac, feature = c("OPC-Spatial-Cores"), pt.size.factor = 3, min.cutoff = 1, shape = 22, image.alpha = 0)
