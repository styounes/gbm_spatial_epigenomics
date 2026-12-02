library(Voyager)
library(dplyr)
library(stringr)
library(future)
library(Matrix)
library(Seurat)
library(Signac)
library(ggplot2)
library(GGally)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
sample_ids <- read.table("./samples.txt")
sample_ids <- sample_ids[!(sample_ids == "SM4719")]

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_spatial_atac")
gbm.atac <- readRDS(file = "unfiltered_spatial_atac_all_samples.RDS")
DefaultAssay(gbm.atac) <- "RNA"

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
for(sample in sample_ids) {
    temp.signac <- gbm.atac[, gbm.atac$sample_id == sample]
    processed.matrix <- temp.signac@assays$RNA$data
    colnames(processed.matrix) <- word(colnames(processed.matrix), start = 1, sep = "_")
    processed.matrix <- as.matrix(processed.matrix)
    write.table(processed.matrix, file = sprintf("%s_gene_activity_matrix.tsv", sample), quote = FALSE, sep = "\t")
}

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
for (samp in sample_ids)
{
  spatial_coord <- read.csv(sprintf("./%s/spatial/tissue_positions_list.csv", samp), header = FALSE)
  colnames(spatial_coord) <- c("barcode","blank","x","y","xcoord","ycoord")
  
  spatial_scores <- read.delim(sprintf("%s_gene_activity_matrix.tsv", samp))
  colnames(spatial_scores) <- str_remove(colnames(spatial_scores), ".1")
  spatial_coord <- spatial_coord[spatial_coord$barcode %in% colnames(spatial_scores), ]
  colnames(spatial_scores) <- paste(colnames(spatial_scores), samp, sep = "_")
  
  tmp <- SpatialFeatureExperiment(sample_id = samp, assays = list(counts = as.sparse(spatial_scores)), colData = spatial_coord[, c("x", "y")], spatialCoordsNames=c("x","y"), rowData = row.names(spatial_scores), spotDiameter = 0.85)
  if (!exists("gbm.voyager"))
  {
    gbm.voyager <- tmp
  }
  else
  {
    gbm.voyager <- cbind(gbm.voyager, tmp)
  }
}

gbm.voyager <- removeEmptySpace(gbm.voyager)
g1 <- findSpatialNeighbors(gbm.voyager)

for (sampName in unique(gbm.voyager$sample_id))
{
  colGraph(gbm.voyager, "tri2nb",sample_id =sampName) <- g1[[sampName]]
}

#moran I
gbm.voyager <- runUnivariate(gbm.voyager, type = "moran.test", features = "VEGFA", colGraphName = "tri2nb", name = "vegfa_global_moransI", exprs_values = "counts")
gbm.voyager <- runUnivariate(gbm.voyager, type = "moran.test", features = "SOX10", colGraphName = "tri2nb", name = "sox10_global_moransI", exprs_values = "counts")

moransi.table <- as.data.frame(rowData(gbm.voyager))
moransi.table <- moransi.table[c("SOX10", "VEGFA"), ]

global.moransi.vegfa <- as.data.frame(t(moransi.table["VEGFA", str_detect(colnames(moransi.table), "vegfa_global_moransI_p.value")]))
global.moransi.vegfa$vegfa_statistically_significant <- global.moransi.vegfa$VEGFA < 0.05
global.moransi.vegfa$vegfa_moransI_statistic <- as.character(moransi.table["VEGFA", str_detect(colnames(moransi.table), "vegfa_global_moransI_Moran")])
colnames(global.moransi.vegfa) <- c("vegfa_global_moransI_p.value", "vegfa_statistically_significant", "vegfa_moransI_statistic")
row.names(global.moransi.vegfa) <- unique(gbm.voyager$sample_id)

global.moransi.sox10 <- as.data.frame(t(moransi.table["SOX10", str_detect(colnames(moransi.table), "sox10_global_moransI_p.value")]))
global.moransi.sox10$statistically_significant <- global.moransi.sox10$SOX10 < 0.05
global.moransi.sox10$sox10_moransI_statistic <- as.character(moransi.table["SOX10", str_detect(colnames(moransi.table), "sox10_global_moransI_Moran")])
colnames(global.moransi.sox10) <- c("sox10_global_moransI_p.value", "sox10_statistically_significant", "sox10_moransI_statistic")
row.names(global.moransi.sox10) <- unique(gbm.voyager$sample_id)

summary.moransi <- cbind(global.moransi.sox10, global.moransi.vegfa)
write.table(summary.moransi, "moransI_summary.csv", sep = ",")

data <- summary.moransi

library(tidyr)
library(ggrepel)

# Create a long format data frame
long_data <- data.frame(
  sample = rownames(data),
  moran_I = as.numeric(c(data$sox10_moransI_statistic, data$vegfa_moransI_statistic)),
  p_value = as.numeric(c(data$sox10_global_moransI_p.value, data$vegfa_global_moransI_p.value)),
  variable = rep(c("sox10", "vegfa"), each = nrow(data))
)
# Create the scatter plot
# Create a scatter plot with inverted Y-axis, labels, and significance line
ggplot(long_data, aes(x = moran_I, y = p_value, color = variable)) +
  geom_point(size = 3) +
  geom_text(aes(label = sample), vjust = -0.5, size = 3) +  # Add sample labels
  geom_hline(yintercept = 0.05, linetype = "solid", color = "black", size = 1.2) +  # Add significance line
  scale_color_manual(values = c("sox10" = "red", "vegfa" = "blue")) +
  scale_y_reverse() +  # Invert the Y-axis
  theme_minimal() +
  labs(title = "Scatter Plot of Moran's I Statistics vs. p-values",
       x = "Moran's I Statistic",
       y = "p-value") +
  theme(legend.title = element_blank())


# Create a scatter plot with inverted Y-axis, labels, significance line, and repel
# Create a scatter plot with inverted Y-axis, labels, significance line, and repel
ggplot(long_data, aes(x = moran_I, y = p_value, color = variable)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = sample), size = 3, 
                  box.padding = 0.5,    # Increase box padding
                  point.padding = 0.5,  # Increase point padding
                  max.overlaps = Inf) +   # Allow all overlaps
  geom_hline(yintercept = 0.05, linetype = "solid", color = "black", size = 1.2) +  # Add significance line
  scale_color_manual(values = c("sox10" = "red", "vegfa" = "blue")) +
  scale_y_reverse() +  # Invert the Y-axis
  theme_minimal() +
  labs(title = "Scatter Plot of Moran's I Statistics vs. p-values",
       x = "Moran's I Statistic",
       y = "p-value") +
  theme(legend.title = element_blank())



#compute local moran I
gbm.voyager <- runUnivariate(gbm.voyager, type = "localmoran", features = "VEGFA", colGraphName = "tri2nb", name = "vegfa_local_moransI", exprs_values = "counts", swap_rownames = "symbol")
gbm.voyager <- runUnivariate(gbm.voyager, type = "localmoran", features = "SOX10", colGraphName = "tri2nb", name = "sox10_local_moransI", exprs_values = "counts")

moransi.table <- as.data.frame(rowData(gbm.voyager))
moransi.table <- moransi.table[c("SOX10", "VEGFA"), ]

local.moransi.vegfa.pvalue <- t(moransi.table["VEGFA", str_detect(colnames(moransi.table), "vegfa_local_moransI_p.value")])
local.moransi.sox10.pvalue <- t(moransi.table["SOX10", str_detect(colnames(moransi.table), "sox10_local_moransI_p.value")])

#plot results
for (targetCol in rownames(gbm.voyager))
{
  pdf(sprintf("sall_samps_wgcna_moran_i_%s.pdf",targetCol),width=10,height=10)
  print(plotLocalResult(gbm.voyager, "moranI", features = targetCol, 
                        colGeometryName = "spotPoly",divergent = TRUE,
                        diverge_center = 0, 
                        color = "black", #swap_rownames = "symbol",
                        linewidth = 0.1))
  dev.off()
}
