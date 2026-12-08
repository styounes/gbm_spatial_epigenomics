suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
  library(RColorBrewer)
})

motif_dir  <- "~/scaffold_shiny/motif_module"
coords_dir <- "~/2024-jul-spatial-atac-nmf-merge/coords"
out_dir    <- "~/2026-oct-motif-module-heatmap"
setwd(out_dir)

module_labels <- c("AP-1"             = "pink",
                   "neuron"           = "magenta",
                   "cortical/gliosis" = "brown",
                   "ASCL1/NPC-like"   = "purple",
                   "white matter"     = "blue",
                   "myeloid"          = "green",
                   "HOX-like"         = "yellow",
                   "oligodendrocyte"  = "black")

excluded_samples <- c("D_0103N", "D_1031C", "SM4719")

read_sample <- function(f) {
  samp <- str_remove(basename(f), "_tauc_motif_values.tsv$")
  coord_file <- file.path(coords_dir, sprintf("%s_tissue_positions_list.csv", samp))
  if (!file.exists(coord_file)) {
    warning(sprintf("No coords for %s - skipped", samp))
    return(NULL)
  }
  motif <- read.delim(f, check.names = FALSE) %>%
    rownames_to_column("cell_id") %>%
    mutate(barcode = str_remove(str_remove(cell_id, "^.*#"), "-1$"))
  coords <- read.csv(coord_file, header = FALSE,
                     col.names = c("barcode", "in_tissue", "row", "col", "pxl_row", "pxl_col"))
  joined <- inner_join(motif, coords, by = "barcode")
  n_matched <- nrow(joined)
  joined <- joined %>% filter(in_tissue == 1)
  message(sprintf("%-8s cells=%4d matched_coords=%4d on_tissue=%4d",
                  samp, nrow(motif), n_matched, nrow(joined)))
  joined %>% mutate(sample = samp, .before = 1)
}

all_spots <- Sys.glob(file.path(motif_dir, "*_tauc_motif_values.tsv")) %>%
  map(read_sample) %>% compact() %>% bind_rows()

colour_modules <- setdiff(colnames(all_spots),
                          c("sample", "cell_id", "barcode", "in_tissue", "row", "col", "pxl_row", "pxl_col"))

write.table(all_spots, "motif_modules_on_tissue_long.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

summary_tbl <- all_spots %>%
  pivot_longer(all_of(colour_modules), names_to = "module", values_to = "value") %>%
  group_by(sample, module) %>%
  summarise(mean = mean(value, na.rm = TRUE), median = median(value, na.rm = TRUE),
            n_spots = sum(!is.na(value)), .groups = "drop")
write.table(summary_tbl, "motif_module_sample_summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- panel B matrix: per-sample means, 8 modules x 24 samples ----
mean_mat <- summary_tbl %>%
  filter(!sample %in% excluded_samples) %>%
  select(sample, module, mean) %>%
  pivot_wider(names_from = sample, values_from = mean) %>%
  column_to_rownames("module") %>%
  as.matrix()
mean_mat <- mean_mat[module_labels, sort(colnames(mean_mat))]
rownames(mean_mat) <- names(module_labels)

# ---- heatmap ----
breaks  <- seq(-3, 3, length.out = 101)
palette <- colorRampPalette(rev(brewer.pal(9, "RdBu")))(100)

ph <- pheatmap(mean_mat,
               scale = "row",
               clustering_method = "ward.D2",
               clustering_distance_rows = "euclidean",
               clustering_distance_cols = "euclidean",
               color = palette, breaks = breaks,
               border_color = "grey60",
               angle_col = 90,
               filename = "panelB_reproduction.pdf", width = 6, height = 3.6)

# ---- exports (in plotted order) ----
row_order <- rownames(mean_mat)[ph$tree_row$order]
col_order <- colnames(mean_mat)[ph$tree_col$order]

raw_out <- mean_mat[row_order, col_order] %>% as.data.frame() %>%
  rownames_to_column("module") %>%
  mutate(wgcna_colour = module_labels[module], .after = module)
write.csv(raw_out, "panelB_raw_values.csv", row.names = FALSE)

z_out <- t(scale(t(mean_mat)))[row_order, col_order] %>% as.data.frame() %>%
  rownames_to_column("module") %>%
  mutate(wgcna_colour = module_labels[module], .after = module)
write.csv(z_out, "panelB_row_zscores.csv", row.names = FALSE)

message("Column order: ", paste(col_order, collapse = ", "))
message("Row order:    ", paste(row_order, collapse = ", "))
message("Done: ", normalizePath("panelB.pdf"))
