# sample -> global Moran's I heatmap -> local Moran's I maps per sample), but reading the
# per-spot motif module TAUC values instead of max_cellularity (CNV).
# Outputs (this folder, all suffixed _motif so Fig 2L/P/Q files are not overwritten):
#   global_moran_i_per_sample_heatmap_motif.pdf
#   global_moran_i_per_sample_motif.csv
#   local_moran_i_<sample>_motif.pdf          one page per sample, all modules
#   motif_modules_local_moran_sfe.rds

suppressPackageStartupMessages({
  library(tidyverse)
  library(Matrix)
  library(SpatialFeatureExperiment)
  library(SingleCellExperiment)
  library(Voyager)
  library(scuttle)
  library(BiocParallel)
  library(sf)
  library(pheatmap)
})

motif_dir  <- "~/scaffold_shiny/motif_module"   # identical to ~/2024-dec-peak-pseudo/motif_vals
coords_dir <- "~/2024-jul-spatial-atac-nmf-merge/coords"
out_dir    <- "~/2026-oct-motif-autocorrelation"
setwd(out_dir)

# WGCNA colour -> figure label (Fig 2L names). red/turquoise were not in the figure;
# set include_unlabelled <- TRUE to keep them under their colour names.
module_labels <- c(blue    = "whitematter",
                   brown   = "cortex_gliosis",
                   green   = "myeloid",
                   pink    = "AP-1",
                   purple  = "ASCL1/NPC-like",
                   yellow  = "HOX-like",
                   magenta = "neuron",
                   black   = "oligodendrocyte")
include_unlabelled <- FALSE
if (include_unlabelled) module_labels <- c(module_labels, red = "red", turquoise = "turquoise")

# Feature names inside the SFE must be syntactic: with more than one sample, Voyager merges
# localResults through make.names(), so "AP-1" / "ASCL1/NPC-like" / "HOX-like" get split into
# mangled + broken entries and plotLocalResult() fails ("incorrect number of dimensions").
# Use safe ids in the object and map back to the figure labels for the heatmap.
module_ids <- setNames(gsub("[^A-Za-z0-9_]", "_", module_labels), names(module_labels))
id_to_label <- setNames(unname(module_labels), module_ids)

min_spots        <- 700
excluded_samples <- c("SM4719")
graph_style      <- "W"   # "W" matches Fig 2L; the Aug 2024 CNV run used style = "C"

# ---- build one SFE across samples (was: loop over all_samps with max_cellularity) ----
build_sample <- function(f) {
  samp <- str_remove(basename(f), "_tauc_motif_values.tsv$")
  if (samp %in% excluded_samples) return(NULL)

  spatial_coord <- read.csv(file.path(coords_dir, sprintf("%s_tissue_positions_list.csv", samp)),
                            header = FALSE,
                            col.names = c("barcode", "in_tissue", "x", "y", "xcoord", "ycoord"))

  motif <- read.delim(f, check.names = FALSE)
  motif <- motif[, names(module_labels), drop = FALSE]
  # row names look like "<sample>#<barcode>-1"
  rownames(motif) <- str_remove(str_remove(rownames(motif), "^.*#"), "-[0-9]+$")

  for_image <- inner_join(spatial_coord, rownames_to_column(motif, "barcode"), by = "barcode")
  if (nrow(for_image) <= min_spots) {
    message(sprintf("%-8s %4d spots with values - skipped (<= %d)", samp, nrow(for_image), min_spots))
    return(NULL)
  }
  for_image <- for_image %>% mutate(in_tissue = in_tissue == 1)

  for_matrix <- for_image %>%
    select(barcode, all_of(names(module_labels))) %>%
    column_to_rownames("barcode") %>%
    as.matrix()
  colnames(for_matrix) <- module_ids[colnames(for_matrix)]

  # drop spots with no signal; filter both tables with the same index
  keep <- rowSums(for_matrix) != 0
  for_matrix <- for_matrix[keep, , drop = FALSE]
  for_image  <- for_image[keep, ]

  message(sprintf("%-8s %4d spots with values, %4d on tissue", samp, nrow(for_image), sum(for_image$in_tissue)))

  SpatialFeatureExperiment(sample_id = samp,
                           assays = list(counts = Matrix(t(for_matrix), sparse = TRUE)),
                           colData = for_image %>% select(x, y, in_tissue),
                           spatialCoordsNames = c("x", "y"),
                           spotDiameter = 0.85)
}

sfe_list <- Sys.glob(file.path(motif_dir, "*_tauc_motif_values.tsv")) %>% map(build_sample) %>% compact()
spatial_obj <- do.call(cbind, sfe_list)
spatial_obj <- spatial_obj[, colData(spatial_obj)$in_tissue]
spatial_obj <- removeEmptySpace(spatial_obj)
spatial_obj <- logNormCounts(spatial_obj, size.factors = rep(1, ncol(spatial_obj)))

samples  <- unique(spatial_obj$sample_id)
features <- rownames(spatial_obj)
message(length(samples), " samples: ", paste(samples, collapse = ", "))

# ---- tri2nb neighbour graph per sample ----
for (s in samples) {
  colGraph(spatial_obj, "tri2nb", sample_id = s) <-
    findSpatialNeighbors(spatial_obj, sample_id = s, method = "tri2nb", style = graph_style)
}

# ---- global Moran's I ----
spatial_obj <- runMoransI(spatial_obj, features = features, colGraphName = "tri2nb",
                          sample_id = "all", BPPARAM = MulticoreParam(2))

global_moran <- rowData(spatial_obj) %>% as.data.frame() %>%
  select(starts_with("moran_")) %>%
  rename_with(~ str_remove(.x, "^moran_")) %>%
  as.matrix()
global_moran <- global_moran[, sort(colnames(global_moran))]
rownames(global_moran) <- id_to_label[rownames(global_moran)]

ph <- pheatmap(global_moran, clustering_method = "ward.D", angle_col = 90,
               filename = "global_moran_i_per_sample_heatmap_motif.pdf", width = 7, height = 4)
write.csv(global_moran[ph$tree_row$order, ph$tree_col$order] %>% as.data.frame() %>%
            rownames_to_column("module"),
          "global_moran_i_per_sample_motif.csv", row.names = FALSE)

# ---- local Moran's I per sample ----
for (s in samples) {
  spatial_obj <- runUnivariate(spatial_obj, type = "localmoran", features = features,
                               colGraphName = "tri2nb", sample_id = s, name = "moranI")
}

for (s in samples) {
  pdf(sprintf("local_moran_i_%s_motif.pdf", s), width = 10, height = 10)
  print(plotLocalResult(spatial_obj, "moranI", features = features,
                        sample_id = s,
                        colGeometryName = "spotPoly",
                        divergent = TRUE, diverge_center = 0,
                        color = "black", linewidth = 0.1))
  dev.off()
}

saveRDS(spatial_obj, "motif_modules_local_moran_sfe.rds")
message("Done.")
