library(spacexr)
library(SingleCellExperiment)
library(Seurat)
library(Signac)
library(stringr)
library(purrr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(reshape2)
library(pheatmap)
library(RColorBrewer)
library(MetBrewer)
library(ggalluvial)

source_dir <- "/media/styounes/AData/gdrive/spatial_gbm/source_data/"
dir.create(source_dir, showWarnings = FALSE, recursive = TRUE)

spatial_plot_data <- function(obj, cols) {
  coords <- GetTissueCoordinates(obj)
  coords$barcode <- if ("cell" %in% colnames(coords)) coords$cell else rownames(coords)
  meta <- obj@meta.data[, cols, drop = FALSE]
  meta$barcode <- rownames(meta)
  merge(coords, meta, by = "barcode")
}

setwd("/media/styounes/SData/projects/spatial_gbm/data/deconvolution")
decon.res <- readRDS(file = "decon.res.RDS")

sn.signac <- readRDS(file = "sn.signac.RDS")
spatial.signac <- readRDS(file = "spatial.signac.RDS")

###Add GA matrix####
setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("spatial_gbm_seurat_objects_filtered.RDS")

DefaultAssay(gbm.atac) <- "RNA"
sox10.ga <- gbm.atac[["RNA"]]@data["SOX10", ]
sox10.positive <- sox10.ga > 0
gbm.atac$sox10.positive <- sox10.positive
Idents(gbm.atac) <- gbm.atac$sox10.positive
Idents(gbm.atac) <- factor(Idents(gbm.atac), levels = c(TRUE, FALSE), labels = c("SOX10-Positive", "SOX10-Negative"))

DefaultAssay(gbm.atac) <- "RNA"
vegfa.ga <- gbm.atac[["RNA"]]@data["VEGFA", ]
vegfa.positive <- vegfa.ga > 0
gbm.atac$vegfa.positive <- vegfa.positive
Idents(gbm.atac) <- gbm.atac$vegfa.positive

gbm.atac@meta.data <- gbm.atac@meta.data %>%
  mutate(sox10.type = case_when(
    sox10.positive & vegfa.positive   ~ "Double Positive",
    !sox10.positive & !vegfa.positive ~ "Double Negative",
    sox10.positive & !vegfa.positive  ~ "SOX10 Positive",
    !sox10.positive & vegfa.positive  ~ "VEGFA Positive",
    TRUE                              ~ "Unknown" # Catch-all for NAs
  ))

x <- colnames(gbm.atac) 
y <- paste(word(x, sep = "_"), "-1", "_", word(x, start = 2, sep = "_"), sep = "")
colnames(gbm.atac) <- y
summary(colnames(spatial.signac) %in% colnames(gbm.atac))

spatial.signac$sox10.type <- gbm.atac@meta.data[colnames(spatial.signac), "sox10.type"]
spatial.signac[["GA"]] <- gbm.atac[["RNA"]]

levels_order <- c("Double Positive", "SOX10 Positive", "VEGFA Positive", "Double Negative")
spatial.signac$sox10.type <- factor(spatial.signac$sox10.type, levels = levels_order)
saveRDS(spatial.signac, "spatial.signac.RDS")

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
tumor_score <- readRDS("2025-aug-10-tumor-cellularity-by-spot.Rds")

suffix <- character()
for(s in unique(spatial.signac$sample_id)){
    subset.atac <- spatial.signac[,spatial.signac$sample_id == s]
    cell_name <- colnames(subset.atac)[1]
    suffix_number <- word(cell_name, start = 2, sep = "_")
    suffix <- c(suffix, suffix_number)
}
names(suffix) <- unique(spatial.signac$sample_id)

new_barcodes <- character()
for(s in unique(tumor_score$Sample)){
    subset.t <- tumor_score[tumor_score$Sample == s,]
    s_number <- suffix[s]
    subset.t$barcode <- paste(subset.t$barcode, s_number, sep = "_")
    new_barcodes <- c(new_barcodes, subset.t$barcode)
}

tumor_spot <- ifelse(tumor_score$tumorSpot, "Tumor", "Non-tumor")
names(tumor_spot) <- new_barcodes
s_tumor <- data.frame(barcode = colnames(spatial.signac))

s_tumorspot <- character()
for(i in 1:length(s_tumor$barcode)){
    is_tumor_spot <- tumor_spot[s_tumor$barcode[i]]
    if(is.na(is_tumor_spot)){
        s_tumorspot[i] <- "Not Calculated"
        next()
    } else {
        s_tumorspot[i] <- is_tumor_spot
    }
}

spatial.signac$is_tumor_spot <- s_tumorspot
spatial.signac$is_tumor_spot <- ifelse(spatial.signac$is_tumor_spot == "tumor", TRUE, FALSE)

#####Analyze deconvolution data#####
decon.data <- data.frame(barcode = colnames(decon.res))
decon.data$cell_types <- decon.res$cell_type_list
n_cells <- integer()
cont_tumor <- character()
decon_tumor <- character()

bi.gbm <- c("Glioblastoma, OPC-like", "Glioblastoma, MES-like")
# We use map_chr to iterate over the list column 'cell_types'
decon.data$decon_tumor <- map_chr(decon.data$cell_types, function(cells) {
  
  # 1. Identify which elements are tumor
  is_tumor <- str_detect(cells, "Glioblastoma")
  
  # 2. Logic Branching
  if (!any(is_tumor)) {
    return("Non-tumor")
  }
  
  # If all elements in the vector are within our 'bi.gbm' list, 
  # then the spot is "Pure tumor" (regardless of length 1 or 2)
  if (all(cells %in% bi.gbm)) {
    return("Pure tumor")
  }
  
  # Otherwise, it's a mix of tumor and non-tumor
  return("Mixed")
})

for(i in 1:length(decon.data$cell_types)){
  cells <- decon.data$cell_types[i][[1]]
  n_cells[i] <- length(cells)
}

decon.data$n_cell_types <- n_cells
decon.data$sample_id <- spatial.signac$sample_id[rownames(colData(decon.res))]
decon.data$ivygap <- spatial.signac$ivygap_annotation[rownames(colData(decon.res))]

#####Total counts#####

all_cell_types <- unlist(decon.data$cell_types)
cell_type_counts <- table(all_cell_types)
counts_df <- as.data.frame(cell_type_counts)
colnames(counts_df) <- c("Cell_Type", "Frequency")
print(counts_df) 

sum(counts_df$Frequency)


# 1. Clean and Flatten the data
# We assume 'df' has one row per sample, with 'cell_types' as a list-column
all_cells <- decon.data %>%
  mutate(cell_label = map(cell_types, ~ as.character(.x))) %>%
  dplyr::select(sample_id, cell_label) %>%
  unnest(cell_label)

sum(all_cells$cell_label)

# 2. Calculate Per-Sample Percentages (for the dots)
sample_stats <- all_cells %>%
  group_by(sample_id, cell_label) %>%
  summarize(n = n(), .groups = "drop_last") %>%
  mutate(sample_pct = (n / sum(n)) * 100) %>%
  ungroup()

# 3. Calculate Cohort-Wide Percentages (for the bars)
# Total count of each type across ALL samples / Total cells in entire dataset
cohort_stats <- all_cells %>%
  group_by(cell_label) %>%
  summarize(total_n = n(), .groups = "drop") %>%
  mutate(cohort_pct = (total_n / sum(total_n)) * 100)

# 4. Create the Plot
# We use 'cohort_stats' for the bars and 'sample_stats' for the dots
p <- ggplot() +
  # The Bar Layer (Cohort %)
  geom_col(data = cohort_stats, fill = "gray50", color = "black",
           aes(x = reorder(cell_label, -cohort_pct), y = cohort_pct), 
           alpha = 0.6, width = 0.7) +
  # The Dot Layer (Individual Sample %)
  geom_jitter(data = sample_stats, aes(x = cell_label, y = sample_pct), color = "black", width = 0.2, height = 0, size = 2) +
  scale_y_continuous(limits = c(0, 100)) +
  theme_minimal() +
  labs(x = "Cell Type", y = "Percentage of Total Cells (%)") +
  theme(text = element_text(size = 12), axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank())

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
write.csv(cohort_stats, file.path(source_dir, "decon_total_cells_cohort.csv"), row.names = FALSE)
write.csv(sample_stats, file.path(source_dir, "decon_total_cells_per_sample.csv"), row.names = FALSE)
pdf(file = "decon_total_cells.pdf", width = 6, height = 4.5)
print(p)
dev.off()

#####Number of cell types per pixel#####
# 1. Calculate the total number of pixels per sample
sample_totals <- decon.data %>%
  group_by(sample_id) %>%
  summarise(total_pixels = n(), .groups = "drop")

# 2. Calculate count per sample and per number of cell types
sample_counts <- decon.data %>%
  group_by(sample_id, n_cell_types) %>%
  summarise(Count = n(), .groups = "drop")

# 3. Create a complete grid to ensure 0% values are included in the average
all_combinations <- expand.grid(
  sample_id = unique(decon.data$sample_id),
  n_cell_types = 1:max(decon.data$n_cell_types))

# 4. Merge and calculate percentages
plot_data <- all_combinations %>%
  left_join(sample_counts, by = c("sample_id", "n_cell_types")) %>%
  left_join(sample_totals, by = "sample_id") %>%
  mutate(Count = ifelse(is.na(Count), 0, Count), Percentage = (Count / total_pixels) * 100)

# 5. Plot
p <- ggplot(plot_data, aes(x = factor(n_cell_types), y = Percentage)) +
  stat_summary(fun = "mean", geom = "bar", fill = "gray50", color = "black", alpha = 0.7, width = 0.7) +
  geom_jitter(width = 0.2, height = 0, size = 3) +
  labs(x = "Number of unique cell types per pixel", y = "% of Total Pixels in Sample") +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  theme_minimal() +
  theme(text = element_text(size = 18),
    panel.grid.major.x = element_blank(),
    axis.ticks.x = element_line(linewidth = 0.4),
    legend.position = "right")

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
write.csv(plot_data, file.path(source_dir, "deconv_cell_per_pixel.csv"), row.names = FALSE)
pdf(file = "deconv_cell_per_pixel.pdf", width = 6, height = 4.5)
print(p)
dev.off()

#####Cell type co-occurrence heatmap#####
all_cell_types <- unlist(decon.data$cell_types)
cell_type_counts <- table(all_cell_types)

# Convert to a clean data frame for viewing
counts_df <- as.data.frame(cell_type_counts)
colnames(counts_df) <- c("Cell_Type", "Frequency")
print(counts_df)

# 1. Define your 7 cell types (or extract them automatically)
unique_types <- sort(unique(unlist(decon.data$cell_types)))

# 2. Initialize an empty 7x7 matrix
co_occ_matrix <- matrix(0, nrow = length(unique_types), ncol = length(unique_types), dimnames = list(unique_types, unique_types))

# 3. Populate the matrix
# We loop through each list entry (pixel/spot)
for (entry in decon.data$cell_types) {
  # Get unique types in this specific spot to avoid double-counting 
  # if a spot has the same type twice (though RCTD usually doesn't do this)
  types_in_spot <- intersect(unique_types, unlist(entry))
  
  if (length(types_in_spot) > 1) {
    # Generate all possible pairs within this spot
    pairs <- combn(types_in_spot, 2)
    
    # Increment the matrix for each pair found
    for (i in 1:ncol(pairs)) {
      type_a <- pairs[1, i]
      type_b <- pairs[2, i]
      
      co_occ_matrix[type_a, type_b] <- co_occ_matrix[type_a, type_b] + 1
      co_occ_matrix[type_b, type_a] <- co_occ_matrix[type_b, type_a] + 1
    }
  }
  
  # Optional: Fill the diagonal with the total count of that cell type
  # so you can see how often it appears at all
  for (type in types_in_spot) {
    co_occ_matrix[type, type] <- co_occ_matrix[type, type] + 1
  }
}

pheatmap(co_occ_matrix, display_numbers = TRUE, cluster_rows = TRUE, cluster_cols = TRUE, color = colorRampPalette(c("white", "blue", "red"))(100))

# Convert matrix to a long format data frame
melted_matrix <- melt(co_occ_matrix)
colnames(melted_matrix) <- c("CellType_A", "CellType_B", "Count")

# Plot using ggplot
ggplot(melted_matrix, aes(x = CellType_A, y = CellType_B, fill = Count)) +
  geom_tile() +
  geom_text(aes(label = Count), color = "black") + # Adds the numbers
  scale_fill_gradient(low = "white", high = "steelblue") +
  theme_minimal() +
  labs(x = "Cell Type", y = "Cell Type") +
  theme(text = element_text(size = 42), axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

# Initialize Jaccard matrix
jaccard_matrix <- matrix(0, nrow = length(unique_types), ncol = length(unique_types),
                         dimnames = list(unique_types, unique_types))

for (i in unique_types) {
  for (j in unique_types) {
    intersection <- co_occ_matrix[i, j]
    # Union = Count(A) + Count(B) - Intersection
    union <- co_occ_matrix[i, i] + co_occ_matrix[j, j] - intersection
    jaccard_matrix[i, j] <- ifelse(union > 0, intersection / union, 0)
  }
}

p <- pheatmap(jaccard_matrix, fontsize = 12, display_numbers = TRUE, 
         color = colorRampPalette(rev(brewer.pal(n = 7, name = "Spectral")))(100),
         main = "Cell Type Co-occurrence (Jaccard Index)")

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
write.csv(jaccard_matrix, file.path(source_dir, "deconvolution_jaccard.csv"))
pdf(file = "deconvolution_jaccard.pdf", width = 12, height = 9)
print(p)
dev.off()

#####Tumor cell content per histopathology#####
sample_totals <- decon.data %>%
  group_by(ivygap, decon_tumor) %>%
  summarise(total_pixels = n(), .groups = "drop") 

sample_totals$decon_tumor <- factor(sample_totals$decon_tumor, levels = c("Non-tumor", "Mixed", "Pure tumor"))
sample_totals$ivygap <- factor(sample_totals$ivygap, levels = c("Cellular tumor", "Necrosis", "Infiltrating tumor", "Leading edge"))

p <- ggplot(sample_totals, aes(x = ivygap, y = total_pixels, fill = decon_tumor)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("gray75", "gray35", "black")) +
  theme_minimal() +
  labs(x = element_blank(),
    y = "Percentage",
    fill = "Tumor State") +
  theme(text = element_text(size = 18), axis.text.x = element_text(angle = 45, hjust = 1))

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
write.csv(sample_totals, file.path(source_dir, "ivygap_by_decontumor.csv"), row.names = FALSE)
pdf(file = "ivygap_by_decontumor.pdf", width = 6, height = 4.5)
print(p)
dev.off()

#####Deconvolutional cell state and plotting#####
# Define the specific strings to look for
opc_str <- "Glioblastoma, OPC-like"
mes_str <- "Glioblastoma, MES-like"

# Create the new column
decon.data$tumor_state <- map_chr(decon.data$cell_types, function(cells) {
  has_opc <- opc_str %in% cells
  has_mes <- mes_str %in% cells
  case_when(
    has_opc & has_mes  ~ "Both",
    has_opc            ~ "Developmental",
    has_mes            ~ "Injury Response",
    TRUE               ~ "Non-malignant"
  )
})

# Add to your Seurat object
spatial.signac$tumor_state <- decon.data$tumor_state

collapsed_types <- sapply(decon.data$cell_types, function(x) paste(x, collapse = "; "))
cell_types <- ifelse(colnames(spatial.signac) %in% decon.data$barcode, collapsed_types, NA)
spatial.signac$n_celltypes <- ifelse(colnames(spatial.signac) %in% decon.data$barcode, decon.data$n_cell_types, NA)
spatial.signac$decon_celltypes <- cell_types
spatial.signac$decon_tumor_state <- ifelse(colnames(spatial.signac) %in% decon.data$barcode, decon.data$tumor_state, NA)
spatial.signac$decon_contumor <- ifelse(colnames(spatial.signac) %in% decon.data$barcode, decon.data$decon_tumor, NA)

Idents(spatial.signac) <- spatial.signac$decon_tumor_state
VlnPlot(spatial.signac, features = "SOX10")

plot_data <- spatial.signac@meta.data %>%
  # Select only relevant columns to keep it clean
  dplyr::select(decon_contumor, is_tumor_spot, sox10.type, decon_tumor_state) %>%
  # Group and count the occurrences of each pair
  group_by(decon_contumor, is_tumor_spot, sox10.type, decon_tumor_state) %>%
  tally() %>%
  ungroup()
plot_data$decon_contumor <- ifelse(is.na(plot_data$decon_contumor), "Not Calculated", plot_data$decon_contumor)
plot_data$decon_contumor <- factor(plot_data$decon_contumor, levels = c("Pure tumor", "Mixed", "Non-tumor", "Not Calculated"))
plot_data$is_tumor_spot <- factor(plot_data$is_tumor_spot, levels = c("Tumor", "Non-tumor", "Not Calculated"))
plot_data$decon_tumor_state <- ifelse(is.na(plot_data$decon_tumor_state), "Not Calculated", plot_data$decon_tumor_state)

ggplot(plot_data, aes(y = n, axis1 = sox10.type, axis2 = decon_tumor_state)) +
  geom_alluvium(aes(fill = sox10.type), width = 1/12) +
  geom_stratum(width = 1/3, fill = "grey80", color = "black") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 8) +
  scale_x_discrete(limits = c("SOX10/VEGFA", "Deconvolution"), expand = c(.05, .05)) +
  scale_fill_viridis_d(option = "viridis") + # Professional color palette
  theme_minimal() +
  labs(y = "Number of Cells/Pixels",
       fill = "Primary Decon Type") +
  theme(text = element_text(size = 36)) + NoLegend()

my_cols <- c("Developmental" = "#F8766D", 
  "Injury Response" = "#00BFC4", 
  "Both"     = "#938CB6", 
  "Non-malignant" = "gray")

# 2. Run the SpatialPlot with the 'cols' argument
s <- spatial.signac[,spatial.signac$sample_id == "SM4615"]
p <- SpatialPlot(s, group.by = "decon_tumor_state", pt.size.factor = 3, image.alpha = 0, shape = 22, cols = my_cols)
p

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
write.csv(spatial_plot_data(s, "decon_tumor_state"), file.path(source_dir, "tumor_cell_state_sm4615.csv"), row.names = FALSE)
pdf(file = "tumor_cell_state_sm4615.pdf", width = 12, height = 9)
print(p)
dev.off()

tumor_col <- c("Pure tumor" = "darkgreen", 
  "Non-tumor" = "tan1", 
  "Mixed"     = "green3")

p <- SpatialPlot(s, group.by = "decon_contumor", pt.size.factor = 3, image.alpha = 0, shape = 22, cols = tumor_col)

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
write.csv(spatial_plot_data(s, "decon_contumor"), file.path(source_dir, "decon_tumor_sm4368.csv"), row.names = FALSE)
pdf(file = "decon_tumor_sm4368.pdf", width = 12, height = 9)
print(p)
dev.off()

metadata <- spatial.signac@meta.data
sample_totals <- metadata %>%
  group_by(sample_id, decon_tumor_state) %>%
  summarise(total_pixels = n(), .groups = "drop") 

sample_totals <- metadata %>%
  filter(!is.na(decon_tumor_state)) %>%
  mutate(decon_tumor_state = factor(decon_tumor_state, 
                                    levels = c("Injury Response", 
                                               "Developmental", 
                                               "Both", 
                                               "Non-malignant", 
                                               "NA"))) %>%
  group_by(sample_id, decon_tumor_state) %>%
  summarise(total_pixels = n(), .groups = "drop")

p <- ggplot(sample_totals, aes(x = sample_id, y = total_pixels, fill = decon_tumor_state)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = my_cols) +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal() +
  labs(x = element_blank(),
    y = "Percentage",
    fill = "Cell State in Pixel") +
  theme(text = element_text(size = 32), axis.text.x = element_text(angle = 45, hjust = 1))
p

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
write.csv(sample_totals, file.path(source_dir, "tumor_cell_state_bargraph.csv"), row.names = FALSE)
pdf(file = "tumor_cell_state_bargraph.pdf", width = 12, height = 6)
print(p)
dev.off()

ggplot(sample_totals, aes(x = sample_id, y = total_pixels, fill = decon_tumor_state)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = my_cols) +
  theme_minimal() +
  labs(x = element_blank(),
    y = "Total Number of Pixels",
    fill = "Tumor State") +
  theme(text = element_text(size = 36), axis.text.x = element_text(angle = 45, hjust = 1))

