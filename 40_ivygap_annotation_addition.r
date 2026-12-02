library(Seurat)
library(Signac)
library(stringr)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
#gbm.atac <- readRDS("gbm_atac_filtered.RDS")

gbm.atac <- readRDS("spatial_gbm_seurat_objects_filtered.RDS")
gbm.atac <- UpdateSeuratObject(gbm.atac)

sample_id <- gbm.atac$sample_id
new_annotation <- gbm.atac$spot_annotation

for(i in 1:length(sample_id)){
    curr.sample <- sample_id[i]
    if(curr.sample == "SM4683"){
        new_annotation[i] <- "Leading edge"
    } else if(curr.sample == "SM4688") {
        new_annotation[i] <- "Leading edge"
    } else if(curr.sample == "SM4702") {
        new_annotation[i] <- "Infiltrating tumor"
    } else if(curr.sample == "SM4546") {
        new_annotation[i] <- "Infiltrating tumor"
    } else if(curr.sample == "D_1027C") {
        new_annotation[i] <- "Leading edge"
    } else if(curr.sample == "D_1031N") {
        new_annotation[i] <- "Leading edge"
    } else if(curr.sample == "D_1031C") {
        new_annotation[i] <- "Infiltrating tumor"
    } else if(curr.sample == "D_1102N") {
        new_annotation[i] <- "Leading edge"
    } else if(curr.sample == "SM4250") {
        new_annotation[i] <- "Leading edge"
    } else if(curr.sample == "D_1110C") {
        if(new_annotation[i] == "Vessels"){
            new_annotation[i] <- "Cellular tumor"
        }
    } else if(curr.sample == "SM4218") {
        if(new_annotation[i] == "Vessels"){
            new_annotation[i] <- "Cellular tumor"
        }
    } else if(curr.sample == "SM4486") {
        if(new_annotation[i] == "Vessels"){
            new_annotation[i] <- "Cellular tumor"
        }
    } else if(curr.sample == "SM4520") {
        if(new_annotation[i] == "Vessels"){
            new_annotation[i] <- "Cellular tumor"
        }
    } else if(curr.sample == "SM4615") {
        if(new_annotation[i] == "Vessels"){
            new_annotation[i] <- "Cellular tumor"
        }
    } else if(curr.sample == "SM4664") {
        if(new_annotation[i] == "Vessels"){
            new_annotation[i] <- "Infiltrating tumor"
        }
    } else if(curr.sample == "SM4702") {
        if(new_annotation[i] == "Vessels"){
            new_annotation[i] <- "Cellular tumor"
        }
    }
}

new_annotation <- str_replace_all(new_annotation, "tumour", "tumor")
new_annotation <- str_replace_all(new_annotation, "Macrophages", "Cellular tumor")
new_annotation <- str_replace_all(new_annotation, "Inflammatory cells", "Leading edge")

gbm.atac$ivygap_annotation <- new_annotation
#saveRDS(gbm.atac, file = "gbm_atac_filtered.RDS")
saveRDS(gbm.atac, file = "spatial_gbm_seurat_objects_filtered.RDS")

library(Signac)
library(Seurat)
library(dplyr)
library(tidyr)
library(paletteer)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("spatial_gbm_seurat_objects_filtered.RDS")

DefaultAssay(gbm.atac) <- "chromvar"
gbm.atac[["peaks"]] <- NULL

library(ggplot2)
my_legend <-  guides(color = guide_legend(override.aes = list(size = 18)))
gbm.sub <- gbm.atac[,gbm.atac$sample_id == "SM4486"]
SpatialPlot(gbm.sub, group.by = "ivygap_annotation") + my_legend

df <- gbm.atac@meta.data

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

my_palette <- c("#DF8F44", "#374E55", "#00A1D5", "#B24745")

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data")
write.csv(annotation_percentages, "1e_annotation_percentages.csv", row.names = FALSE)

p <- ggplot(annotation_percentages, aes(x = sample_id, y = percentage, fill = as.factor(ivygap_annotation))) +
  geom_bar(stat = "identity", position = "stack") +
  # Apply the custom palette
  scale_fill_manual(values = my_palette) +
  labs(x = "Sample ID", y = "Percentage of Pixels", fill = "Spot Annotation") +
  # Use label_suffix to add the % symbol if the data is 0-100
  scale_y_continuous(labels = scales::label_percent(scale = 1)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 24, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 24),
    axis.title.x = element_text(size = 24, margin = margin(t = 20)),
    axis.title.y = element_text(size = 24, margin = margin(r = 20)),
    legend.text = element_text(size = 24),
    legend.title = element_text(size = 24)
  )

# Create the stacked bar plot with ggsci category20c_d3 palette
ggplot(annotation_percentages, aes(x = sample_id, y = percentage, fill = as.factor(ivygap_annotation))) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Sample ID", y = "Percentage of Pixels", fill = "Spot Annotation") +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +  # Show percentages
  scale_fill_paletteer_d("ggsci::default_uchicago") +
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
p

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf(file = "spot_annotation.pdf", width = 12, height = 9)
print(p)
dev.off()
