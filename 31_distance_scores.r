library(Seurat)
library(dplyr)
library(ggplot2)

# Extract the spatial coordinates and SOX10 expression values
setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_filtered.RDS")
DefaultAssay(gbm.atac) <- "RNA"

library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)

# Function to process a single sample
process_sample <- function(gbm_sample) {
  spatial_coords <- Embeddings(gbm_sample, reduction = "spatial")
  vgf_expression <- FetchData(gbm_sample, vars = "VGF")
  sox10_expression <- FetchData(gbm_sample, vars = "SOX10")
  sox10_positive <- which(sox10_expression > 0.5)
  gbm_sample$VGF_expression <- vgf_expression$VGF
  
  euclidean_distance <- function(x1, y1, x2, y2) {
    sqrt((x1 - x2)^2 + (y1 - y2)^2)
  }

  sox10_coords <- spatial_coords[sox10_positive, ]
  
  distances <- vector("numeric", length = nrow(spatial_coords))
  
  for (i in 1:nrow(spatial_coords)) {
    pixel_coords <- spatial_coords[i, ]
    distance_to_sox10 <- min(sapply(1:nrow(sox10_coords), function(j) 
      euclidean_distance(pixel_coords[1], pixel_coords[2], sox10_coords[j, 1], sox10_coords[j, 2])))
    distances[i] <- distance_to_sox10
  }

  gbm_sample$distances_to_sox10 <- distances

  gbm_sample$distance_group <- cut(gbm_sample$distances_to_sox10,
                                    breaks = c(0, 1, 2, 3, 4, Inf),
                                    labels = c("0", "1", "2", "3", "4"),
                                    right = FALSE)

  return(as.data.frame(gbm_sample@meta.data))
}

sox10_cutoff <- 0.5
vegfa_cutoff <- 0.5
gbm.atac$SOX10_positive <- FetchData(gbm.atac, vars = "SOX10") > sox10_cutoff
gbm.atac$VEGFA_positive <- FetchData(gbm.atac, vars = "VEGFA") > vegfa_cutoff
gbm.atac$Expression_Category <- with(gbm.atac@meta.data, 
  ifelse(SOX10_positive & VEGFA_positive, "Positive for Both", 
    ifelse(SOX10_positive, "SOX10 Positive", 
      ifelse(VEGFA_positive, "VEGFA Positive", "Negative for Both"))))
Idents(gbm.atac) <- gbm.atac$Expression_Category

gbm.atac <- gbm.atac[, !str_detect(gbm.atac$sample_id, "D_")]
gbm.atac <- gbm.atac[, gbm.atac$sample_id != "D_1031C"]
gbm.atac <- gbm.atac[, gbm.atac$sample_id != "D_1031N"]

# Process each sample in the larger Seurat object (for example, you have multiple samples in gbm.seurat)
sample_metadata_list <- lapply(unique(gbm.atac$sample_id), function(sample_id) {
  # Subset the Seurat object by sample_id
  print(sprintf("Processsing sample %s", sample_id))
  gbm_sample <- gbm.atac[, gbm.atac$sample_id == sample_id]
  # Process the sample and return metadata
  process_sample(gbm_sample)
})

# Combine metadata across all samples into one data frame
all_metadata_df <- do.call(rbind, sample_metadata_list)

# Convert VGF_expression to numeric if necessary
all_metadata_df$VGF_expression <- as.numeric(all_metadata_df$VGF_expression)

# Plotting a violin plot with dot plot overlaid for all samples
ggplot(all_metadata_df, aes(x = distance_group, y = VGF_expression)) +
  geom_violin(fill = "skyblue", color = "black", alpha = 0.7) +  # Violin plot
  geom_dotplot(binaxis = 'y', stackdir = 'center', dotsize = 0.01, color = "black", alpha = 0.7) +  # Dot plot
  theme_minimal() +
  labs(x = "Distance to SOX10-positive Pixels (in pixels)",
       y = "VGF Expression") +
  theme(text = element_text(size = 18), axis.text.x = element_text(hjust = 1)) +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12))

barplot_data <- all_metadata_df %>%
  group_by(distance_group) %>%
  summarize(
    mean_vgf = mean(VGF_expression, na.rm = TRUE),  # Mean VGF expression
    sd_vgf = sd(VGF_expression, na.rm = TRUE),  # Standard deviation of VGF expression
    se_vgf = sd(VGF_expression, na.rm = TRUE) / sqrt(n()),  # Standard error of VGF expression
    
    mean_mes1 = mean(MES1, na.rm = TRUE),  # Mean MES1 score
    sd_mes1 = sd(MES1, na.rm = TRUE),  # Standard deviation of MES1 score
    se_mes1 = sd(MES1, na.rm = TRUE) / sqrt(n()),  # Standard error of MES1 score
    
    mean_opc1 = mean(OPC1, na.rm = TRUE),  # Mean OPC1 score
    sd_opc1 = sd(OPC1, na.rm = TRUE),  # Standard deviation of OPC1 score
    se_opc1 = sd(OPC1, na.rm = TRUE) / sqrt(n()),  # Standard error of OPC1 score
    
    mean_intermediate1 = mean(Intermediate1, na.rm = TRUE),  # Mean Intermediate1 score
    sd_intermediate1 = sd(Intermediate1, na.rm = TRUE),  # Standard deviation of Intermediate1 score
    se_intermediate1 = sd(Intermediate1, na.rm = TRUE) / sqrt(n())  # Standard error of Intermediate1 score
  )

ggplot(barplot_data, aes(x = distance_group, y = mean_vgf)) +
  geom_bar(stat = "identity", fill = "skyblue", color = "black") +  # Bar plot
  geom_errorbar(aes(ymin = mean_vgf - sd_vgf, ymax = mean_vgf + sd_vgf), width = 0.2) +  # Error bars for SD
  theme_minimal() +
  labs(x = "Distance to SOX10-positive Pixels (in pixels)",
       y = "Average VGF Expression") +
  theme(
    text = element_text(size = 24),  # Adjust font size for readability
    axis.text.x = element_text(hjust = 1)  # Rotate x-axis labels
  )

library(tidyr)

# Reshape the data to long format so that each score (VGF, MES1, OPC1, Intermediate1) can be plotted on the same graph
barplot_data_long <- barplot_data %>%
  pivot_longer(cols = starts_with("mean_"),  # Select columns that start with "mean_"
               names_to = "score",  # Name of the new column for the scores
               values_to = "mean_value")  # Values for the mean of each score

# Reshape the error data for each score (standard error)
barplot_data_long <- barplot_data_long %>%
  mutate(
    se_value = case_when(
      score == "mean_vgf" ~ se_vgf,
      score == "mean_mes1" ~ se_mes1,
      score == "mean_opc1" ~ se_opc1,
      score == "mean_intermediate1" ~ se_intermediate1
    )
  )

# Plot the barplot with error bars for each score
ggplot(barplot_data_long, aes(x = distance_group, y = mean_value, fill = score)) +
  geom_bar(stat = "identity", color = "black", position = position_dodge(width = 0.8), show.legend = FALSE) +  # Bar plot
  geom_errorbar(aes(ymin = mean_value - se_value, ymax = mean_value + se_value), 
                position = position_dodge(width = 0.8), width = 0.25) +  # Error bars for SE
  facet_wrap(~score, scales = "free_y") +  # Separate plots for each score
  theme_minimal() +
  labs(x = "Distance to SOX10-positive Pixels (in pixels)",
       y = "Mean Expression Score") +
  theme(
    text = element_text(size = 24),  # Adjust font size
    axis.text.x = element_text(hjust = 1),  # Rotate x-axis labels
    axis.title = element_text(size = 24),
    strip.text = element_text(size = 24)
  )

distance_counts <- all_metadata_df %>%
  group_by(distance_group) %>%
  summarize(count = n())

# Plot the bar graph
ggplot(distance_counts, aes(x = distance_group, y = count)) +
  geom_bar(stat = "identity", fill = "skyblue", color = "black") +  # Bar plot with border
  theme_minimal() +
  labs(x = "Distance to SOX10-positive Pixels",
       y = "Number of Cells",
       title = "Number of Cells at Each Distance to SOX10-positive Pixels") +
  theme(
    text = element_text(size = 24),  # Adjust font size
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
