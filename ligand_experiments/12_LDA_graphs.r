library(tidyverse)
library(data.table)
library(statmod)
library(stringr)
library(scales)
library(ggsignif)

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/250902_01_LDA_GSC003-GSC016/250902_01_LDA_GSC003-GSC016/")
knitr::opts_chunk$set(dev = "png", dpi = 300)


df <- read.csv("250923_02.01_Rinput_LDA.csv")

df

# GSC003
GSC003 <- df %>%
  filter(Line == "GSC003")
  
res_GSC003 <- elda(
  GSC003$Response,
  GSC003$Dose,
  GSC003$Tested,
  GSC003$Group,
  test.unit.slope = TRUE
)

test.diff <- res_GSC003$test.difference
CI.stem.freq <- res_GSC003$CI

pal <- c(Ctrl = "#cccccb", BMP7 = "#00BFC4")
elda_rows <- rownames(res_GSC003$CI)
simple_names <- sub("^Group\\s+", "", elda_rows)
col_vec <- unname(pal[simple_names])

plot(res_GSC003, col = col_vec, lwd = 5, pch = 1, cex = 2.5, cex.axis = 1.5, cex.lab = 1.5, legend = "topright")
title(main = "GSC3")

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/ELDA/")
pdf(file = "GSC3_ELDA.pdf", width = 12, height = 9)
plot(res_GSC003, col = col_vec, lwd = 5, pch = 1, cex = 2.5, cex.axis = 1.5, cex.lab = 1.5, legend = "topright")
title(main = "GSC3")
dev.off()

ci_tbl <- as.data.frame(res_GSC003$CI)
ci_tbl$Group <- rownames(ci_tbl)
rownames(ci_tbl) <- NULL

plot_df <- ci_tbl %>%
  mutate(
    Group = str_replace(Group, "^Group\\s+", ""),
    Group = factor(Group, levels = c("Ctrl", "BMP7")),
    frac_est = 1 / Estimate,
    frac_low = 1 / Lower,
    frac_high = 1 / Upper,
    pct_est = 100 * frac_est,
    pct_low = 100 * frac_low,
    pct_high = 100 * frac_high
  )

plot_df_clean <- plot_df %>%
  mutate(Group = recode(Group, "Ctrl" = "Control"))

plot_df_clean$Group <- factor(plot_df_clean$Group, levels = c("Control", "BMP7"))
p <- ggplot(plot_df_clean, aes(x = Group, y = pct_est, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_errorbar(aes(ymin = pct_low, ymax = pct_high), width = 0.12, size = 0.8) +
  labs(title = "GSC3", x = NULL, y = "Sphere-forming frequency (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.csv(plot_df_clean, file = "GSC3_ELDA_graph_data.csv", row.names = FALSE, quote = FALSE)

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/ELDA/")
pdf(file = "GSC3_graph.pdf", width = 3, height = 9)
print(p)
dev.off()

# GSC016
GSC016 <- df %>%
  filter(Line == "GSC016")

res_GSC016 <- elda(
  GSC016$Response,
  GSC016$Dose,
  GSC016$Tested,
  GSC016$Group,
  test.unit.slope = TRUE
)

test.diff <- res_GSC016$test.difference

test.diff

CI.stem.freq <- res_GSC016$CI

CI.stem.freq

pal <- c(Ctrl = "#cccccb", BMP7 = "#00BFC4")

elda_rows <- rownames(res_GSC016$CI)
simple_names <- sub("^Group\\s+", "", elda_rows)
col_vec <- unname(pal[simple_names])

plot(res_GSC016, col = col_vec, lwd = 5, pch = 1, cex = 2.5, cex.axis = 1.5, cex.lab = 1.5, legend = "topright")
title(main = "GSC16")

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/ELDA/")
pdf(file = "GSC16_ELDA.pdf", width = 12, height = 9)
plot(res_GSC016, col = col_vec, lwd = 5, pch = 1, cex = 2.5, cex.axis = 1.5, cex.lab = 1.5, legend = "topright")
title(main = "GSC16")
dev.off()

# extract CI from res_GSC016
# convert to proportion stem-like
# then tidy for barplot
ci_tbl <- as.data.frame(res_GSC016$CI)
ci_tbl$Group <- rownames(ci_tbl)
rownames(ci_tbl) <- NULL

ci_tbl

plot_df <- ci_tbl %>%
  mutate(
    Group = str_replace(Group, "^Group\\s+", ""),
    Group = factor(Group, levels = c("Ctrl", "BMP7")),
    frac_est = 1 / Estimate,
    frac_low = 1 / Lower,
    frac_high = 1 / Upper,
    pct_est = 100 * frac_est,
    pct_low = 100 * frac_low,
    pct_high = 100 * frac_high
  )

plot_df

pval <- unname(test.diff["P.value"])
ann  <- sprintf("p = %.2g", pval)
plot_df_clean <- plot_df %>%
  mutate(Group = recode(Group, "Ctrl" = "Control"))

plot_df_clean$Group <- factor(plot_df_clean$Group, levels = c("Control", "BMP7"))
p <- ggplot(plot_df_clean, aes(x = Group, y = pct_est, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_errorbar(aes(ymin = pct_low, ymax = pct_high), width = 0.12, size = 0.8) +
  labs(title = "GSC16", x = NULL, y = "Sphere-forming frequency (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.csv(plot_df_clean, file = "GSC16_ELDA_graph_data.csv", row.names = FALSE, quote = FALSE)

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/ELDA/")
pdf(file = "GSC16_graph.pdf", width = 3, height = 9)
print(p)
dev.off()

# Per-dose implied frequencies (only doses with 0 < proportion responding < 1)
raw_df <- df %>%
  filter(Line == "GSC016") %>%
  mutate(
    Group = recode(Group, "Ctrl" = "Control"),
    Group = factor(Group, levels = c("Control", "BMP7")),
    prop  = Response / Tested
  ) %>%
  filter(Response > 0, Response < Tested) %>%
  mutate(pct = 100 * (-log(1 - prop) / Dose))

p <- ggplot(plot_df_clean, aes(x = Group, y = pct_est, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_errorbar(aes(ymin = pct_low, ymax = pct_high),
                width = 0.12, linewidth = 0.8) +
  geom_point(
    data = raw_df,
    aes(x = Group, y = pct),
    inherit.aes = FALSE,
    position = position_jitter(width = 0.12, height = 0, seed = 1),
    shape = 16, color = "black", size = 4
  ) +
  labs(title = "GSC16", x = NULL, y = "Sphere-forming frequency (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(text = element_text(size = 32),
        legend.position = "none",
        plot.title = element_text(size = 32, hjust = 0.5),
        axis.text.x = element_text(size = 32, angle = 45, hjust = 1))
print(p)
