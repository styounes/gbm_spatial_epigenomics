library(EnhancedVolcano)
library(ggplot2)

setwd("/media/styounes/SData/projects/spatial_gbm/data/GSE87617")
rna.table <- read.table("GSE87617_DOX_vs_Control_DE_RPKM_All.txt", sep = "\t", header = TRUE)

EnhancedVolcano(rna.table, x = "logFC", y = "FDR", lab = rna.table$GeneName, selectLab = "FOS", FCcutoff = 0.5,
                drawConnectors = TRUE)

fos.table <- rna.table[rna.table$GeneName == "FOS", ]

control <- c(fos.table$CTRL1, fos.table$CTRL2, fos.table$CTRL3)
mean_control <- mean(control)
sd_control <- sd(control)

dox <- c(fos.table$DOX1, fos.table$DOX2, fos.table$DOX3)
mean_dox <- mean(dox)
sd_dox <- sd(dox)

data <- data.frame(
  Group = c("Control", "Dox"),
  Mean = c(mean_control, mean_dox),
  SD = c(sd_control, sd_dox)
)

ggplot(data, aes(x = Group, y = Mean, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), width = 0.2, size = 0.5) +
  labs(title = "Mean Values with Standard Deviation",
       x = "Group",
       y = "Value") +
  scale_fill_manual(values = c("Control" = "#979797", "Dox" = "#cccccb")) +
  theme_minimal() +
  theme(legend.position = "none", text = element_text(size = 42))  # Hide legend since colors are clear

library(ggplot2)

# Extract the individual replicate values for each condition.
control <- c(fos.table$CTRL1, fos.table$CTRL2, fos.table$CTRL3)
dox     <- c(fos.table$DOX1,  fos.table$DOX2,  fos.table$DOX3)

# Compute the summary statistics for each condition.
mean_control <- mean(control)
sd_control   <- sd(control)
mean_dox     <- mean(dox)
sd_dox       <- sd(dox)

# Summary data frame used for the bars and error bars.
data <- data.frame(
  Group = factor(c("Control", "Dox"), levels = c("Control", "Dox")),
  Mean  = c(mean_control, mean_dox),
  SD    = c(sd_control, sd_dox)
)

# Raw data frame used for the individual points, with one row per replicate.
raw.data <- data.frame(
  Group = factor(rep(c("Control", "Dox"), each = 3), levels = c("Control", "Dox")),
  Value = c(control, dox)
)

p <- ggplot(data, aes(x = Group, y = Mean, fill = Group)) +
  # Bars are drawn with a solid black outline.
  geom_bar(stat = "identity", position = position_dodge(),
           colour = "black", linewidth = 0.5) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                width = 0.2, linewidth = 0.5) +
  # Individual replicate values are drawn as solid black dots.
  geom_point(data = raw.data,
             aes(x = Group, y = Value),
             inherit.aes = FALSE,
             shape = 16, colour = "black", size = 3,
             position = position_jitter(width = 0.1, height = 0, seed = 1)) +
  labs(title = "Mean Values with Standard Deviation",
       x = "Group",
       y = "Value") +
  scale_fill_manual(values = c("Control" = "#979797", "Dox" = "#cccccb")) +
  # Reverse the group order so that Control appears at the top after flipping.
  scale_x_discrete(limits = rev) +
  # Swap the axes so that the bars extend horizontally.
  coord_flip() +
  # The classic theme contains no grid; the grid is also removed explicitly.
  theme_classic() +
  theme(legend.position = "none",
        text = element_text(size = 28),
        panel.grid = element_blank())
print(p)

setwd("/media/styounes/AData/gdrive/spatial_gbm/")
pdf("6c_rnaseq_barplot.pdf", width = 6, height = 3)
print(p)
dev.off()

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data/")
write.csv(raw.data, file = "6c_rnaseq.csv", row.names = FALSE, quote = FALSE)
