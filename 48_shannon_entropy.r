library(Seurat)
library(Signac)
library(stringr)
library(GenomicRanges)
library(future)
library(BiocParallel)
library(harmony)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(ggpubr)
library(scales)
library(ggdist)
library(tidyquant)

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
malig.seurat <- readRDS("malignant.signac.RDS")

malig.seurat$dirks_type <- ifelse(malig.seurat$sox10.positive == TRUE, "Developmental", "Injury_Response")
Idents(malig.seurat) <- malig.seurat$dirks_type
my_cols <- c("Developmental" = "#F8766D", "Injury_Response" = "#00BFC4")

# --- 1 & 2. Calculate Detected Peaks per Cell ---
# Fetch the counts matrix from the "peaks" assay (change assay name if yours differs)
peak_mat <- GetAssayData(malig.seurat, layer = "counts", assay = "ATAC")

# Binarize matrix (>0) and sum per cell
peaks_per_cell <- Matrix::colSums(peak_mat > 0)

# --- 3. Add Metric and Extract Metadata ---
# Add the new metric to the Seurat object
malig.seurat$DetectedPeaks <- peaks_per_cell

# Extract metadata into a dataframe and set cell_type to the active Idents
df_metrics <- malig.seurat@meta.data %>%
  mutate(cell_type = Idents(malig.seurat)) %>%
  filter(cell_type %in% c("Developmental", "Injury_Response")) %>%
  mutate(cell_type = factor(cell_type, levels = c("Developmental", "Injury_Response")))

# Define asinh transformation for ggplot
asinh_trans <- trans_new(
  name = "asinh", 
  transform = function(x) asinh(x),
  inverse = function(x) sinh(x)
)

# --- 4. Boxplot ---
ggplot(df_metrics, aes(x = cell_type, y = DetectedPeaks, fill = cell_type)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.8, color = "black") + 
  scale_fill_manual(values = my_cols) + 
  theme_bw() +
  labs(
    title = "Active Peaks by Cell Type",
    x = NULL, fill = NULL,
    y = "Active Peaks (arcsinh transformed)" 
  ) + 
  scale_y_continuous(transform = "asinh") +
  theme(
    text = element_text(size = 32),
    plot.title = element_text(size = 36, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 24),
    axis.text.y = element_text(size = 36),
    legend.position = "right", 
    panel.grid.minor = element_blank()
  )

# --- Statistical Testing ---
t_test_res <- t.test(DetectedPeaks ~ cell_type, data = df_metrics, var.equal = TRUE)
print(t_test_res)

# Tabular output with ggpubr
stat.test <- compare_means(
  DetectedPeaks ~ cell_type, 
  data = df_metrics, 
  method = "t.test",
  method.args = list(var.equal = TRUE)
)
print(stat.test)

# --- Raincloud Plot ---
p <- ggplot(df_metrics, aes(x = cell_type, y = DetectedPeaks)) +
  stat_slab(
    aes(fill = cell_type), 
    adjust = 0.8, 
    justification = 0.05, 
    .width = 0, 
    point_colour = NA, 
    scale = 0.9
  ) +
  geom_boxplot(
    aes(fill = cell_type), 
    width = 0.1, 
    outlier.color = NA, 
    alpha = 1, 
    color = "black", 
    position = position_nudge(x = -0.12)
  ) +
  scale_fill_manual(values = my_cols) +
  scale_y_continuous(transform = "asinh", breaks = c(1000, 10000, 20000)) + 
  coord_flip() + 
  theme_tq() +
  labs(
    title = "Distribution of active peaks (arcsinh scale)",
    x = NULL, fill = NULL,
    y = "Active Peaks (arcsinh transformed)"
  ) +
  theme(
    text = element_text(size = 36), 
    plot.title = element_text(size = 24, hjust = 0.5),
    legend.position = "left", 
    panel.grid.major.y = element_blank()
  )

print(p)

library(Matrix)
library(Seurat)
library(Signac)

calc_sparse_entropy <- function(mat, base = 2) {
  # mat should be a dgCMatrix (features x cells)
  
  # Total counts per cell (column)
  col_sums <- Matrix::colSums(mat)
  
  # Avoid division by zero for empty cells
  valid_cells <- col_sums > 0
  
  # Create relative abundance matrix p
  p_mat <- mat
  p_mat@x <- p_mat@x / rep(col_sums, diff(p_mat@p))
  
  # Compute -p * log(p) only on non-zero entries
  p_mat@x <- -p_mat@x * log(p_mat@x) / log(base)
  
  # Sum per cell to get entropy
  entropy <- Matrix::colSums(p_mat)
  entropy[!valid_cells] <- 0
  
  return(entropy)
}

# 1. Fetch count matrix from active assay
counts_mat <- GetAssayData(malig.seurat, layer = "counts", assay = "ATAC")

# 2. Compute entropy per cell efficiently
cell_entropy <- calc_sparse_entropy(counts_mat)

# 3. Add to metadata
malig.seurat$Shannon_Entropy <- cell_entropy

# 4. View results for your groups
df_entropy <- malig.seurat@meta.data %>%
  mutate(cell_type = Idents(malig.seurat)) %>%
  filter(cell_type %in% c("Developmental", "Injury_Response")) %>%
  mutate(cell_type = factor(cell_type, levels = c("Developmental", "Injury_Response")))

# --- 3. Run Student's t-test ---

# Option A: Standard Base R Student's t-test
t_test_res <- t.test(Shannon_Entropy ~ cell_type, data = df_entropy, var.equal = TRUE)
print(t_test_res)

# Option B: ggpubr formatted output (great for tidy tables)
stat.test <- compare_means(
  Shannon_Entropy ~ cell_type, 
  data = df_entropy, 
  method = "t.test",
  method.args = list(var.equal = TRUE)
)
print(stat.test)

VlnPlot(malig.seurat, features = "Shannon_Entropy", group.by = "dirks_type", pt.size = 0) + 
  scale_fill_manual(values = my_cols) + 
  theme_bw() +
  labs(
    title = "Shannon Entropy by Cell Type",
    x = NULL, fill = NULL,
    y = "Shannon Entropy"
  ) + 
  theme(
    text = element_text(size = 32),
    plot.title = element_text(size = 36, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 24),
    axis.text.y = element_text(size = 36),
    legend.position = "right", 
    panel.grid.minor = element_blank()
  )

p_entropy <- ggplot(df_entropy, aes(x = cell_type, y = Shannon_Entropy)) +
  stat_slab(
    aes(fill = cell_type), 
    adjust = 0.8, 
    justification = 0.05, 
    .width = 0, 
    point_colour = NA, 
    scale = 0.9
  ) +
  geom_boxplot(
    aes(fill = cell_type), 
    width = 0.1, 
    outlier.color = NA, 
    alpha = 0.8, 
    color = "black", 
    position = position_nudge(x = -0.12)
  ) +
  scale_fill_manual(values = my_cols) +
  coord_flip() + 
  theme_tq() +
  labs(
    title = "Shannon Entropy by Cell Type",
    x = NULL, 
    fill = NULL,
    y = "Shannon Entropy (bits)"
  ) +
  theme(
    text = element_text(size = 20), 
    plot.title = element_text(size = 22, hjust = 0.5),
    legend.position = "none", 
    panel.grid.major.y = element_blank()
  )

print(p_entropy)
