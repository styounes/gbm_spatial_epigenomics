library(Seurat)
library(Signac)
library(stringr)
library(GenomicRanges)
library(EnsDb.Hsapiens.v86)
library(future)
library(BiocParallel)
library(harmony)
library(clusterProfiler)
library(org.Hs.eg.db)
library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(dplyr)
library(ggrepel)

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
malig.signac <- readRDS("malignant.signac.RDS")

Idents(malig.signac) <- ifelse(Idents(malig.signac) == "SOX10-Positive", "Developmental", "Injury_Response")

DefaultAssay(malig.signac) <- "RNA"
malig.signac <- CellCycleScoring(malig.signac, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
df <- data.frame(Idents = Idents(malig.signac), G2M.Score = malig.signac$G2M.Score, S.Score = malig.signac$S.Score)

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.table(df, file = "4d-e_proliferation_scores.csv", row.names = FALSE, quote = FALSE, sep = ",")

t_test_results <- t.test(G2M.Score ~ Idents, data = df)
t_stat <- round(t_test_results$statistic, 3)
p_value <- format(t_test_results$p.value, scientific = TRUE, digits = 4) 

my_cols <- c("Developmental" = "#F8766D", "Injury_Response" = "#00BFC4")
ggplot(df, aes(x = Idents, y = G2M.Score, fill = Idents)) +
  geom_boxplot(width = 0.8, color = "black", outlier.size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  scale_fill_manual(values = my_cols) +
  labs(title = NULL, x = NULL, y = "G2M Score") +
  theme_classic() +
  theme(
    text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

g2m <- ggplot(df, aes(x = Idents, y = G2M.Score, fill = Idents)) +
  stat_summary(fun = "mean", geom = "bar", width = 0.8, color = "black") +
  stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.12, linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 1) +
  scale_fill_manual(values = my_cols) +
  labs(title = NULL, x = NULL, y = "G2M Score") +
  theme_classic() +
  theme(
    text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/snatac_proliferation")
pdf(file = "g2m.pdf", width = 4, height = 8)
print(g2m)
dev.off()

s <- ggplot(df, aes(x = Idents, y = S.Score, fill = Idents)) +
  stat_summary(fun = "mean", geom = "bar", width = 0.8, color = "black") +
  stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.12, linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 1) +
  scale_fill_manual(values = my_cols) +
  labs(title = NULL, x = NULL, y = "S Score") +
  theme_classic() +
  theme(
    text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1))    

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/snatac_proliferation")
pdf(file = "s.pdf", width = 4, height = 8)
print(s)
dev.off()

library(ggplot2)
library(scales)

my_cols <- c("Developmental" = "#F8766D", "Injury_Response" = "#00BFC4")

make_violin_plot <- function(data, score_column, y_label) {
  ggplot(data, aes(x = Idents, y = .data[[score_column]], fill = Idents)) +
    # Violin: the density of cells at each score value, trimmed to the observed range
    geom_violin(trim = TRUE, scale = "width", width = 0.9,
                color = "black", linewidth = 0.8) +
    # Narrow boxplot inside each violin: median and interquartile range
    geom_boxplot(width = 0.12, fill = "white", color = "black",
                 outlier.shape = NA, linewidth = 0.7) +
    # Reference line at zero, drawn after the violins so that it remains visible on top of them
    geom_hline(yintercept = 0, linetype = "dashed",
               color = "black", linewidth = 1.2) +
    scale_fill_manual(values = my_cols) +
    scale_y_continuous(breaks = pretty_breaks(n = 6)) +
    labs(title = NULL, x = NULL, y = y_label) +
    theme_classic() +
    theme(
      text = element_text(size = 32),
      legend.position = "none",
      plot.title = element_text(size = 32, hjust = 0.5),
      axis.text.x = element_text(size = 32, angle = 45, hjust = 1)
    )
}

g2m_violin <- make_violin_plot(df, "G2M.Score", "G2M Score")
s_violin   <- make_violin_plot(df, "S.Score", "S Score")

setwd("/media/styounes/AData/gdrive/spatial_gbm/")

pdf(file = "g2m_violin.pdf", width = 4, height = 8)
print(g2m_violin)
dev.off()

pdf(file = "s_violin.pdf", width = 4, height = 8)
print(s_violin)
dev.off()
