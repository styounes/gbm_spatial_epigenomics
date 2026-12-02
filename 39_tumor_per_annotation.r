library(Seurat)
library(Signac)
library(stringr)
library(dplyr)
library(igraph)
library(ggplot2)
library(viridis)
library(scales)
library(tidyr)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")

gbm.atac <- readRDS("spatial_gbm_seurat_objects_filtered.RDS")
tumor_score <- readRDS("2025-aug-10-tumor-cellularity-by-spot.Rds")
gbm.atac <- UpdateSeuratObject(gbm.atac)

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
gbm.atac <- gbm.atac[,gbm.atac$is_tumor_spot != "not_calculated"]
gbm.atac$is_tumor_spot <- ifelse(gbm.atac$is_tumor_spot == "tumor", TRUE, FALSE)

#####Graph#####
meta <- gbm.atac@meta.data
meta$spot_annotation <- meta$ivygap_annotation

prop_data <- meta %>%
    mutate(
     is_tumor = case_when(
        is.na(is_tumor_spot)                          ~ "Unknown",
        is_tumor_spot %in% c(TRUE, "TRUE", "Tumor", 
                         "tumor", "Yes", "yes", 1) ~ "Tumor",
        TRUE                                          ~ "Non-tumor / Mixed"
  )
  ) %>%
  count(spot_annotation, is_tumor, name = "count") %>%
  group_by(spot_annotation) %>%
  mutate(
    total   = sum(count),
    percent = count / total * 100
  ) %>%
  ungroup()

# Now create a helper table with % tumor per annotation
tumor_prop <- prop_data %>%
  filter(is_tumor == "Tumor") %>%
  select(spot_annotation, percent_tumor = percent) %>%
  # If some annotations have 0% tumor, add them with 0
  right_join(distinct(prop_data, spot_annotation), by = "spot_annotation") %>%
  mutate(percent_tumor = replace_na(percent_tumor, 0))

# Join back and reorder using the pre-computed % tumor
prop_data <- prop_data %>%
  left_join(tumor_prop, by = "spot_annotation") %>%
  mutate(spot_annotation = reorder(spot_annotation, percent_tumor, decreasing = TRUE))

p <- ggplot(prop_data, aes(x = spot_annotation, y = percent, fill = is_tumor)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format(scale = 100)) +
  scale_fill_manual(values = c("Tumor" = "black", "Non-tumor / Mixed" = "gray75")) +
  labs(y = "Percentage", x = "", fill = "Classification") +
  theme_minimal() +
  theme(text = element_text(size = 42), axis.text.x = element_text(angle = 60, hjust = 1))

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf(file = "tumor_per_annotation.pdf", width = 12, height = 9)
print(p)
dev.off()

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data")
write.csv(prop_data, file = "e1h_prop_tumor.csv", row.names = FALSE)