library(Seurat)
library(Signac)
library(stringr)
library(tidyr)
library(tidyverse)
library(purrr)
library(pheatmap)
library(dplyr)
library(ggplot2)
library(viridis)
library(clusterProfiler)
library(EnhancedVolcano)
library(enrichplot)
library(msigdbr)

gbm_gmt <- read.gmt("/media/styounes/SData/projects/spatial_gbm/analysis/gsea_gmt/combined_gbm_celltype.gmt")

verhaak_df <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CGP") %>%
  filter(grepl("VERHAAK_GLIOBLASTOMA", gs_name)) %>%
  select(gs_name, gene_symbol)

verhaak_gmt <- data.frame(term = verhaak_df$gs_name, gene = verhaak_df$gene_symbol)
verhaak_gmt <- verhaak_gmt[verhaak_gmt$term != "VERHAAK_GLIOBLASTOMA_NEURAL",]

niche_cols <- c("6" = "#66C5CC",
  "1" = "#F6CF71",
  "2" = "#F89C74",
  "3" = "#DCB0F2",
  "5" = "#87C55F",
  "0" = "#9EB9F3",
  "7" = "#FE88B1",
  "4" = "#C9DB74")

setwd("/media/styounes/SData/projects/spatial_gbm/data")
gbm.atac <- readRDS("nichecompass_spatial_atac_signac_object.RDS")
DefaultAssay(gbm.atac) <- "RNA"

old_niche <- gbm.atac$niche
new_niche <- ifelse(old_niche %in% c(0,6), "IR",
                    ifelse(old_niche %in% c(2,5), "IR-trash/normal",
                        ifelse(old_niche %in% c(1,4), "Trash",
                            ifelse(old_niche %in% c(3,7), "Devel", old_niche))))
gbm.atac$new_niche <- new_niche
Idents(gbm.atac) <- gbm.atac$new_niche

all.markers <- FindAllMarkers(gbm.atac)
all.markers <- all.markers[all.markers$p_val_adj < 0.05,]

markers <- all.markers[all.markers$cluster == "Devel",]
gene_list <- markers$avg_log2FC
names(gene_list) <- markers$gene
gene_list <- sort(gene_list, decreasing = TRUE)
sc_res <- GSEA(gene_list, TERM2GENE = gbm_gmt, pvalueCutoff = 0.2)
sc_res
v_res <- GSEA(gene_list, TERM2GENE = verhaak_gmt, pvalueCutoff = 0.05)
v_res

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
pdf(file = "devel_AC.pdf", width = 12, height = 9)
gseaplot2(sc_res, geneSetID = "Neftel_AC", base_size = 42, title = "Devel - Neftel AC")
dev.off()

pdf(file = "devel_mes2.pdf", width = 12, height = 9)
gseaplot2(sc_res, geneSetID = "Neftel_MES2", base_size = 42, title = "Devel - Neftel MES2")
dev.off()

markers <- all.markers[all.markers$cluster == "IR",]
gene_list <- markers$avg_log2FC
names(gene_list) <- markers$gene
gene_list <- sort(gene_list, decreasing = TRUE)
sc_res <- GSEA(gene_list, TERM2GENE = gbm_gmt, pvalueCutoff = 0.2)
sc_res
v_res <- GSEA(gene_list, TERM2GENE = verhaak_gmt, pvalueCutoff = 0.05)
v_res

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
pdf(file = "ir_mes1.pdf", width = 12, height = 9)
gseaplot2(sc_res, geneSetID = "Neftel_MES1", base_size = 42, title = "IR - Neftel MES1")
dev.off()

pdf(file = "ir_mes2.pdf", width = 12, height = 9)
gseaplot2(sc_res, geneSetID = "Neftel_MES2", base_size = 42, title = "IR - Neftel MES2")
dev.off()

gseaplot2(sc_res, geneSetID = "Neftel_MES1", base_size = 42, title = "IR - Neftel MES1")
gseaplot2(sc_res, geneSetID = "Neftel_MES2", base_size = 42, title = "IR - Neftel MES2")

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
pdf(file = "niche_latent_space.pdf", width = 12, height = 5)
DimPlot(gbm.seurat, reduction = "nicheumap", pt.size = 4, cols = niche_cols) + NoAxes()
dev.off()
gseaplot2(sc_res, geneSetID = "Neftel_MES1", base_size = 42, title = "IR - Neftel MES1")
gseaplot2(sc_res, geneSetID = "Neftel_MES2", base_size = 42, title = "IR - Neftel MES2")

p <- VlnPlot(gbm.atac, features = "nCount_RNA", cols = niche_cols, sort = TRUE) + 
        theme(text = element_text(size = 42), axis.text = element_text(size = 42),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.title = element_blank()) + NoLegend()

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
pdf(file = "violin_nCount_GA.pdf", width = 10, height = 8)
print(p)
dev.off()

setwd("/media/styounes/SData/projects/spatial_gbm/data")
gbm.seurat <- readRDS("nichecompass_spatialRNA_samples_seurat_object.RDS")

DefaultAssay(gbm.seurat) <- "SCT"

old_niche <- gbm.seurat$niche
new_niche <- ifelse(old_niche %in% c(0,6), "Niches 0 and 6",
                    ifelse(old_niche %in% c(2,5), "Niches 2 and 5",
                        ifelse(old_niche %in% c(1,4), "Niches 1 and 4",
                            ifelse(old_niche %in% c(3,7), "Niches 3 and 7", old_niche))))
gbm.seurat$new_niche <- new_niche
Idents(gbm.seurat) <- gbm.seurat$new_niche

p <- VlnPlot(gbm.seurat, features = "nCount_Spatial", pt.size = 1, sort = TRUE, cols = "#f6cf72", idents = "Niches 1 and 4") + 
        theme(text = element_text(size = 42), axis.text = element_text(size = 42),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.title = element_blank()) + NoLegend()

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
pdf(file = "violin_nCount_Spatial.pdf", width = 6, height = 8)
print(p)
dev.off()

RidgePlot(gbm.seurat, features = "nCount_Spatial", idents = "Niches 1 and 4") +
        theme(text = element_text(size = 42), axis.text = element_text(size = 42),
        axis.title = element_blank()) + NoLegend()
all.markers <- FindAllMarkers(gbm.seurat)
all.markers <- all.markers[all.markers$p_val_adj < 0.05,]

c0.markers <- all.markers[all.markers$cluster == "2",]
gene_list <- c0.markers$avg_log2FC
names(gene_list) <- c0.markers$gene
gene_list <- sort(gene_list, decreasing = TRUE)

res <- GSEA(gene_list, TERM2GENE = gbm_gmt, pvalueCutoff = 0.05)
res
res <- GSEA(gene_list, TERM2GENE = verhaak_gmt, pvalueCutoff = 0.05)
res
gseaplot2(res, geneSetID = "Diaz_Proneural", base_size = 42)

setwd("/media/styounes/SData/projects/spatial_gbm/data/artifacts/multimodal/14092024_220019/model/")
nichecompass <- read.csv("nichecompass_obs.csv")
summary(nichecompass$barcode %in% colnames(gbm.atac))
nichecompass <- nichecompass[nichecompass$barcode %in% colnames(gbm.atac),]
rownames(nichecompass) <- nichecompass$barcode

umap <- data.frame(X_umap1 = nichecompass[, "UMAP_1"], X_umap2 = nichecompass[, "UMAP_2"])
umap <- as.matrix(umap)
row.names(umap) <- colnames(gbm.atac)
gbm.atac[["nicheumap"]] <- CreateDimReducObject(embeddings = as.matrix(umap))
DimPlot(gbm.atac, reduction = "nicheumap", pt.size = 3)

pca <- data.frame(X_umap1 = nichecompass[, "PCA_1"], X_umap2 = nichecompass[, "PCA_2"])
pca <- as.matrix(pca)
row.names(pca) <- colnames(gbm.atac)
gbm.atac[["nichepca"]] <- CreateDimReducObject(embeddings = as.matrix(pca))
DimPlot(gbm.atac, reduction = "nichepca", pt.size = 3)

setwd("/media/styounes/SData/projects/spatial_gbm/data/artifacts/multimodal/14092024_220019/model/")
nichecompass <- read.csv("nichecompass_obs.csv")
summary(nichecompass$barcode %in% colnames(gbm.seurat))
nichecompass <- nichecompass[nichecompass$barcode %in% colnames(gbm.seurat),]
rownames(nichecompass) <- nichecompass$barcode

umap <- data.frame(X_umap1 = nichecompass[, "UMAP_1"], X_umap2 = nichecompass[, "UMAP_2"])
umap <- as.matrix(umap)
row.names(umap) <- colnames(gbm.seurat)
gbm.seurat[["nicheumap"]] <- CreateDimReducObject(embeddings = as.matrix(umap))
DimPlot(gbm.seurat, reduction = "nicheumap", pt.size = 4, cols = niche_cols) + NoAxes()
FeaturePlot(gbm.seurat, reduction = "nicheumap", features = "nCount_Spatial", pt.size = 4, cols = c("gray97", "darkblue")) + NoAxes()

VlnPlot(gbm.atac, features = "nCount_RNA", cols = niche_cols)

FeaturePlot(gbm.atac, reduction = "nicheumap", features = "nCount_RNA", pt.size = 4, cols = c("gray97", "darkblue")) + NoAxes()

setwd("/home/styounes/MEGA/spatial_gbm/pdf/")
pdf(file = "niche_latent_space.pdf", width = 12, height = 5)
DimPlot(gbm.seurat, reduction = "nicheumap", pt.size = 3, cols = niche_cols) + NoAxes()
dev.off()

pdf(file = "nCount_GA_latent_space.pdf", width = 12, height = 9)
FeaturePlot(gbm.atac, reduction = "nicheumap", features = "nCount_RNA", pt.size = 4, cols = c("gray97", "darkblue")) + NoAxes()
dev.off()

pca <- data.frame(X_umap1 = nichecompass[, "PCA_1"], X_umap2 = nichecompass[, "PCA_2"])
pca <- as.matrix(pca)
row.names(pca) <- colnames(gbm.seurat)
gbm.seurat[["nichepca"]] <- CreateDimReducObject(embeddings = as.matrix(pca))
DimPlot(gbm.seurat, reduction = "nichepca", pt.size = 3)

#####Gene Program Enrichment#####
setwd("/media/styounes/SData/projects/spatial_gbm/analysis/nichecompass_rna_atac")
egp <- read.csv("enriched_gp_1.3_all_niches.csv")
egp$X <- NULL
unique(egp$category)

# 1. Identify the top 5 positively enriched gene programs per category
top_programs <- egp %>%
  filter(log_bayes_factor > 0) %>%           # Only positive enrichment
  group_by(category) %>%
  slice_max(order_by = log_bayes_factor, n = 10) %>%
  pull(gene_program)                          # Get unique list of these programs

# 2. Subset the original data to include only these programs
# This allows you to see how the "top programs" of one category perform in others
plot_data <- egp %>%
  filter(gene_program %in% top_programs) %>%
  select(category, gene_program, log_bayes_factor)

# 3. Pivot the data from "long" to "wide" format (Matrix)
# Rows = Gene Programs, Columns = Categories
heatmap_matrix <- plot_data %>%
  pivot_wider(names_from = category, values_from = log_bayes_factor) %>%
  column_to_rownames("gene_program") %>%
  as.matrix()

# Replace NA values with 0 (optional, depending on if NAs represent 0 enrichment)
heatmap_matrix[is.na(heatmap_matrix)] <- 0

# 4. Generate the heatmap
pheatmap(
  heatmap_matrix,
  color = colorRampPalette(c("blue", "white", "red"))(100), # Enrichment palette
  clustering_method = "ward.D2",                             # Better clustering
  main = "Top 5 Enriched Gene Programs per Category",
  display_numbers = FALSE,
  angle_col = 45)

my_colors <- colorRampPalette(c("darkblue", "white", "darkred"))(100)
max_abs_val <- max(abs(heatmap_matrix), na.rm = TRUE)
my_breaks <- seq(-max_abs_val, max_abs_val, length.out = 101)

pheatmap(heatmap_matrix,
  color = my_colors,
  breaks = my_breaks,
  clustering_method = "ward.D2",
  main = "Top Programs (Log Bayes Factor)",
  display_numbers = FALSE,
  angle_col = 0, fontsize = 8)

top_programs <- egp[egp$category == "0",]

gpsum <- read.csv("enriched_gp_summary_1.3.csv")
summary(top_programs$gene_program %in% gpsum$gp_name)
rownames(gpsum) <- gpsum$gp_name
gpsum$genes <- str_remove_all(gpsum$gp_target_genes, "\\[")
gpsum$genes <- str_remove_all(gpsum$genes, "]")
gpsum$genes <- str_remove_all(gpsum$genes, "'")

# 1. Expand gpsum to create the 1:1 gene rows
gpsum_expanded <- gpsum %>%
  select(gp_name, genes) %>%
  separate_rows(genes, sep = ", ") %>%
  mutate(genes = trimws(genes))

# 2. Join with egp and clean duplicates within each category
ranked_lists <- gpsum_expanded %>%
  inner_join(egp, by = c("gp_name" = "gene_program")) %>%
  arrange(category, desc(log_bayes_factor)) %>%
  group_split(category) %>%
  map(~ {
    # Extract the values and names
    vec <- .x$log_bayes_factor
    names(vec) <- .x$genes
    
    # --- REMOVE DUPLICATES ---
    # We check the names(vec). !duplicated() keeps the first occurrence.
    clean_vec <- vec[!duplicated(names(vec))]
    return(clean_vec)
  })

# 3. Name the categories
names(ranked_lists) <- paste0("Category_", seq_along(ranked_lists) - 1)

res <- GSEA(ranked_lists[["Category_0"]], TERM2GENE = gbm_gmt)
gseaplot2(res, geneSetID = "Dirks_Injury_Response", base_size = 42)

#####Module Score#####
cellstate_list <- split(gbm_gmt$gene, gbm_gmt$term)
verhaak_list <- split(verhaak_gmt$gene, verhaak_gmt$term)

gbm.atac <- AddModuleScore(gbm.atac, features = cellstate_list, name = names(cellstate_list))
scores <- paste(names(cellstate_list), 1:10, sep = "")
vscores <- paste(names(verhaak_list), 1:3, sep = "")

FeaturePlot(gbm.atac, features = scores, pt.size = 1, cols = c("gray98", "darkblue"))
FeaturePlot(gbm.atac, features = "Neftel_OPC5", pt.size = 5, cols = c("gray98", "darkblue")) + NoAxes()
FeaturePlot(gbm.atac, features = "Diaz_Proneural3", pt.size = 5, cols = c("gray98", "darkblue")) + NoAxes()
FeaturePlot(gbm.atac, features = "Diaz_Mesenchymal4", pt.size = 5, cols = c("gray98", "darkblue")) + NoAxes()
FeaturePlot(gbm.atac, features = "Diaz_Proneural3", pt.size = 5, cols = c("gray98", "darkblue")) + NoAxes()
FeaturePlot(gbm.atac, features = "Diaz_Mesenchymal4", pt.size = 5, cols = c("gray98", "darkblue")) + NoAxes()
FeaturePlot(gbm.atac, features = "Diaz_Proneural3", pt.size = 5, cols = c("gray98", "darkblue")) + NoAxes()
VlnPlot(gbm.atac, features = scores[5:10])

FeaturePlot(gbm.atac, features = scores, pt.size = 1, cols = c("gray98", "darkblue"), reduction = "nichepca") + NoAxes()
FeaturePlot(gbm.atac, features = scores[5:10], pt.size = 3, cols = c("gray98", "darkblue"), reduction = "nichepca") + NoAxes()
FeaturePlot(gbm.atac, features = scores[2], pt.size = 3, cols = c("gray98", "darkblue"), reduction = "nichepca") + NoAxes()

DefaultAssay(gbm.seurat) <- "SCT"
gbm.seurat <- AddModuleScore(gbm.seurat, features = cellstate_list, name = names(cellstate_list), assay = "SCT")
gbm.seurat <- AddModuleScore(gbm.seurat, features = verhaak_list, name = names(verhaak_list), assay = "SCT")
FeaturePlot(gbm.seurat, features = c(scores, vscores), pt.size = 1, cols = c("gray98", "darkblue"), reduction = "nicheumap", ncol = 3)

VlnPlot(gbm.seurat, features = scores[3:4])

DefaultAssay(gbm.seurat) <- "Spatial"
gbm.seurat <- AddModuleScore(gbm.seurat, features = cellstate_list, name = names(cellstate_list), assay = "Spatial")
gbm.seurat <- AddModuleScore(gbm.seurat, features = verhaak_list, name = names(verhaak_list), assay = "Spatial")
FeaturePlot(gbm.seurat, features = c(scores, vscores), pt.size = 1, cols = c("gray98", "darkblue"), reduction = "nicheumap")
VlnPlot(gbm.seurat, features = scores[5:10])

FeaturePlot(gbm.seurat, features = scores, pt.size = 1, cols = c("gray98", "darkblue"), reduction = "nichepca")

DimPlot(gbm.seurat, )

####Niche Tumor Content#####

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
tumor_score <- readRDS("2025-aug-10-tumor-cellularity-by-spot.Rds")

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
  count(new_niche, is_tumor, name = "count") %>%
  group_by(new_niche) %>%
  mutate(
    total   = sum(count),
    percent = count / total * 100
  ) %>%
  ungroup()

# Now create a helper table with % tumor per annotation
tumor_prop <- prop_data %>%
  filter(is_tumor == "Tumor") %>%
  select(new_niche, percent_tumor = percent) %>%
  # If some annotations have 0% tumor, add them with 0
  right_join(distinct(prop_data, new_niche), by = "spot_annotation") %>%
  mutate(percent_tumor = replace_na(percent_tumor, 0))

# Join back and reorder using the pre-computed % tumor
prop_data <- prop_data %>%
  left_join(tumor_prop, by = "new_niche") %>%
  mutate(new_niche = reorder(niche, percent_tumor, decreasing = TRUE))

ggplot(prop_data, aes(x = new_niche, y = percent, fill = is_tumor)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format(scale = 100)) +
  scale_fill_manual(values = c("Tumor" = "black", "Non-tumor / Mixed" = "gray75")) +
  labs(y = "Percentage", x = "", fill = "Classification") +
  theme_minimal() +
  theme(text = element_text(size = 42))
