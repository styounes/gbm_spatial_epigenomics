# Global Moran's I heatmap (Fig 2L) and Moran's I correlograms (Fig 2P, 2Q)
# for the spatial ATAC motif WGCNA modules.
#
# Rebuilt from the backed-up Voyager scripts in ~/2026-aug-autocorrelation-redos/
# (update_spatial_object.R, analysis_prep_v2_autocorrelation_gene_spatial_clusters_wgcna.R),
# swapping the gene-module TAUC input for the raw motif-module TAUC values.
#
# Object construction follows the originals:
#   - spots with motif values joined to coords; in_tissue = coords column 2 == 1
#   - samples with <= 700 spots skipped (drops D_0103N, D_1031C); SM4719 removed
#   - removeEmptySpace(); logNormCounts() with size factors = 1 (i.e. log2(x + 1))
#   - tri2nb neighbour graph per sample (findSpatialNeighbors default, style "W")
#
# Outputs (this folder):
#   motif_modules_sfe.rds                     SpatialFeatureExperiment with results
#   global_moran_i_per_sample.csv             8 modules x 24 samples (values behind Fig L)
#   global_moran_i_per_sample_heatmap.pdf     Fig L
#   correlogram_D_1110C.pdf / _D_1110N.pdf    Fig P / Q
#   correlogram_values.csv                    Moran's I, SD, p, BH-adjusted p per lag

suppressPackageStartupMessages({
  library(tidyverse)
  library(Matrix)
  library(SpatialFeatureExperiment)
  library(SingleCellExperiment)
  library(Voyager)
  library(scuttle)
  library(BiocParallel)
  library(pheatmap)
  library(RColorBrewer)
})

motif_dir  <- "~/scaffold_shiny/motif_module"       # identical to ~/2024-dec-peak-pseudo/motif_vals
coords_dir <- "~/2024-jul-spatial-atac-nmf-merge/coords"
out_dir    <- "~/2026-oct-motif-autocorrelation"
setwd(out_dir)

# WGCNA colour -> label. Order sets correlogram line colours (Voyager default palette).
# Names as used in Fig L (set in R in the original, not Illustrator).
module_labels <- c(blue    = "whitematter",
                   brown   = "cortex_gliosis",
                   green   = "myeloid",
                   pink    = "AP-1",
                   purple  = "ASCL1/NPC-like",
                   yellow  = "HOX-like",
                   magenta = "neuron",
                   black   = "oligodendrocyte")
# red and turquoise were not used in the figure

min_spots        <- 700        # as in the original scripts
excluded_samples <- "SM4719"   # removed explicitly in update_spatial_object.R

# ---- build one SFE across samples ----
build_sample <- function(f) {
  samp <- str_remove(basename(f), "_tauc_motif_values.tsv$")
  if (samp %in% excluded_samples) return(NULL)
  coords <- read.csv(file.path(coords_dir, sprintf("%s_tissue_positions_list.csv", samp)), header = FALSE,
                     col.names = c("barcode", "in_tissue", "x", "y", "pxl_row", "pxl_col"))
  scores <- read.delim(f, check.names = FALSE)
  scores <- scores[, names(module_labels)]
  rownames(scores) <- str_remove(str_remove(rownames(scores), "^.*#"), "-[0-9]+$")

  spots <- inner_join(coords, rownames_to_column(scores, "barcode"), by = "barcode")
  if (nrow(spots) <= min_spots) {
    message(sprintf("%-8s %4d spots with values - skipped (<= %d)", samp, nrow(spots), min_spots))
    return(NULL)
  }
  spots <- spots %>% mutate(in_tissue = in_tissue == 1)
  mat <- spots %>% select(barcode, all_of(names(module_labels))) %>% column_to_rownames("barcode") %>% as.matrix()
  colnames(mat) <- module_labels[colnames(mat)]
  message(sprintf("%-8s %4d spots with values, %4d on tissue", samp, nrow(spots), sum(spots$in_tissue)))

  SpatialFeatureExperiment(sample_id = samp,
                           assays = list(counts = Matrix(t(mat), sparse = TRUE)),
                           colData = spots %>% select(x, y, in_tissue),
                           spatialCoordsNames = c("x", "y"),
                           spotDiameter = 0.85)
}

sfe_list <- Sys.glob(file.path(motif_dir, "*_tauc_motif_values.tsv")) %>% map(build_sample) %>% compact()
sfe <- do.call(cbind, sfe_list)
sfe <- sfe[, colData(sfe)$in_tissue]
sfe <- removeEmptySpace(sfe)
sfe <- logNormCounts(sfe, size.factors = rep(1, ncol(sfe)))   # do not adjust size factors

samples <- unique(sfe$sample_id)
message(length(samples), " samples: ", paste(samples, collapse = ", "))

for (s in samples) {
  colGraph(sfe, "tri2nb", sample_id = s) <- findSpatialNeighbors(sfe, sample_id = s, method = "tri2nb")
}

# ---- global Moran's I (Fig L) ----
sfe <- runMoransI(sfe, features = rownames(sfe), colGraphName = "tri2nb",
                  sample_id = "all", BPPARAM = MulticoreParam(2))

moran_mat <- rowData(sfe) %>% as.data.frame() %>%
  select(starts_with("moran_")) %>%
  rename_with(~ str_remove(.x, "^moran_")) %>%
  as.matrix()
# input row order = column order of the TSVs; with ward.D this reproduces Fig L's dendrogram
tsv_order <- c("red", "brown", "blue", "turquoise", "yellow", "purple", "magenta", "pink", "green", "black")
moran_mat <- moran_mat[unname(module_labels[intersect(tsv_order, names(module_labels))]),
                       sort(colnames(moran_mat))]

breaks <- c(seq(min(moran_mat), 0, length.out = 50),
            seq(0.00001, max(moran_mat), length.out = 50))
ph <- pheatmap(moran_mat,
               breaks = breaks,
               clustering_method = "ward.D",
               angle_col = 90,
               filename = "global_moran_i_per_sample_heatmap.pdf", width = 7, height = 4)

moran_out <- moran_mat[ph$tree_row$order, ph$tree_col$order] %>% as.data.frame() %>%
  rownames_to_column("module") %>%
  mutate(wgcna_colour = names(module_labels)[match(module, module_labels)], .after = module)
write.csv(moran_out, "global_moran_i_per_sample.csv", row.names = FALSE)

# ---- Moran's I correlograms (Fig P, Q) ----
corr_features <- unname(module_labels[c("blue", "brown", "green", "pink", "purple", "yellow")])
corr_samples  <- c("D_1110C", "D_1110N")   # Fig P, Fig Q

# legend labels and colours as in the figure (Okabe-Ito / Voyager default palette)
corr_style <- tibble(feature = corr_features,
                     label   = c("white matter", "cortex", "myeloid", "AP-1/hypoxia", "ASCL1-NeuroD", "HOX"),
                     colour  = c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00"))

corr_values <- list()
for (s in corr_samples) {
  sfe <- runUnivariate(sfe, type = "sp.correlogram", features = corr_features,
                       colGraphName = "tri2nb", sample_id = s, order = 10, method = "I")
  p <- plotCorrelogram(sfe, features = corr_features, sample_id = s, method = "I") +
    scale_color_manual(name = "Module", values = setNames(corr_style$colour, corr_style$feature),
                       breaks = corr_style$feature, labels = corr_style$label) +
    labs(title = s, x = "Spatial lag") +
    theme_classic() +
    theme(axis.text = element_text(color = "black"))
  ggsave(sprintf("correlogram_%s.pdf", s), p, width = 4.5, height = 3.5)
  ggsave(sprintf("correlogram_%s_nolegend.pdf", s), p + theme(legend.position = "none"),
         width = 2.8, height = 3.5)

  # values: the sp.correlogram result stores a matrix (lag x [I, expectation, variance]) per feature
  res <- setNames(rowData(sfe)[[sprintf("sp.correlogram_I_%s", s)]], rownames(sfe))[corr_features]
  corr_values[[s]] <- imap_dfr(res, function(r, f) {
    tibble(sample = s, module = f, lag = seq_len(nrow(r)),
           moran_I = r[, 1], expected = r[, 2], variance = r[, 3])
  })
}
log10_p_two_sided <- function(z) (log(2) + pnorm(abs(z), lower.tail = FALSE, log.p = TRUE)) / log(10)

log10_bh <- function(log10_p) {            # BH: min_{j >= i} p_(j) * m / j, capped at 1
  m <- length(log10_p)
  o <- order(log10_p, decreasing = TRUE)
  adj <- log10_p[o] + log10(m) - log10(m:1)
  adj <- pmin(cummin(adj), 0)
  out <- numeric(m); out[o] <- adj
  out
}

format_log10_p <- function(l10, digits = 3) {   # exact scientific notation from log10(p)
  e <- floor(l10)
  mant <- 10^(l10 - e)
  bump <- round(mant, digits - 1) >= 10
  mant[bump] <- mant[bump] / 10; e[bump] <- e[bump] + 1
  ifelse(l10 > -4, formatC(10^l10, digits = digits, format = "g"),
         sprintf("%.*fe%d", digits - 1, mant, as.integer(e)))
}

corr_tbl <- bind_rows(corr_values) %>%
  left_join(corr_style %>% select(module = feature, figure_label = label), by = "module") %>%
  relocate(figure_label, .after = module) %>%
  mutate(sd = sqrt(variance),
         z = (moran_I - expected) / sd,
         log10_p = log10_p_two_sided(z)) %>%
  group_by(sample) %>%
  mutate(log10_p_BH = log10_bh(log10_p)) %>%
  ungroup() %>%
  mutate(p = format_log10_p(log10_p),
         p_BH = format_log10_p(log10_p_BH),
         signif = as.character(symnum(10^log10_p_BH, corr = FALSE, na = FALSE,
                                      cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
                                      symbols = c("***", "**", "*", ".", ""))))
write.csv(corr_tbl, "correlogram_values.csv", row.names = FALSE)

saveRDS(sfe, "motif_modules_sfe.rds")
message("Done.")
