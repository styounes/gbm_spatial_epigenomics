library(tidyverse)
library(ggpubr)
library(patchwork)

df <- tribble(
  ~Line, ~Experiment, ~Treatment, ~Well, ~OLIG2, ~DAPI, ~Perc_Pos,
  "GSC003", "A", "Ctrl", "A1", 75, 975, 0.077,
  "GSC003", "A", "Ctrl", "B1", 94, 1047, 0.090,
  "GSC003", "A", "BMP7", "A2", 2, 551, 0.004,
  "GSC003", "A", "BMP7", "A3", 5, 546, 0.009,
  "GSC003", "A", "BMP7", "A4", 12, 607, 0.020,
  "GSC003", "B", "Ctrl", "A1", 125, 1076, 0.116,
  "GSC003", "B", "Ctrl", "A2", 136, 1200, 0.113,
  "GSC003", "B", "Ctrl", "B1", 137, 1058, 0.129,
  "GSC003", "B", "BMP7", "B2", 13, 931, 0.014,
  "GSC016", "A", "Ctrl", "A1", 257, 573, 0.449,
  "GSC016", "A", "Ctrl", "B1", 372, 710, 0.524,
  "GSC016", "A", "BMP7", "A2", 89, 422, 0.211,
  "GSC016", "A", "BMP7", "A3", 102, 433, 0.236,
  "GSC016", "A", "BMP7", "A4", 68, 439, 0.155,
  "GSC016", "B", "Ctrl", "A1", 421, 776, 0.543,
  "GSC016", "B", "Ctrl", "A2", 469, 835, 0.562,
  "GSC016", "B", "Ctrl", "B1", 520, 897, 0.580,
  "GSC016", "B", "BMP7", "B2", 347, 844, 0.411)

df_clean <- df %>%
  filter(!is.na(Perc_Pos)) %>%
  mutate(Treatment = recode(Treatment, "Ctrl" = "Control"),
    Value = Perc_Pos * 100
  )

# 2. Calculate Mean and SEM per Line and Treatment
df_summary <- df_clean %>%
  group_by(Line, Treatment) %>%
  summarize(
    Mean = mean(Value),
    SEM = sd(Value) / sqrt(n()),
    .groups = "drop")

# Set the factor level ordering for the x-axis
levels_order <- c("Control", "BMP7")
df_summary$Treatment <- factor(df_summary$Treatment, levels = levels_order)
df_clean$Treatment <- factor(df_clean$Treatment, levels = levels_order)

# Filter specifically for GSC003
gsc003_summary <- df_summary %>% filter(Line == "GSC003")
gsc003_clean   <- df_clean %>% filter(Line == "GSC003")

t_test_gsc003 <- t.test(Value ~ Treatment, data = gsc003_clean, var.equal = TRUE)
print(t_test_gsc003)

# Plot GSC003 Standalone
p<- ggplot(gsc003_summary, aes(x = Treatment, y = Mean, fill = Treatment)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_point(data = gsc003_clean, aes(x = Treatment, y = Value), 
             color = "black", size = 3, position = position_jitter(width = 0.1, seed = 42)) +
  geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.12, size = 0.8) +
  labs(title = "GSC3", x = NULL, y = "OLIG2 Positive Cells (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(
    text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1)
  )

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/OLIG2/")
pdf(file = "GSC3_OLIG2_pos.pdf", width = 3, height = 9)
print(p)
dev.off()

gsc16_summary <- df_summary %>% filter(Line == "GSC016")
gsc16_clean   <- df_clean %>% filter(Line == "GSC016")
t_test_gsc016 <- t.test(Value ~ Treatment, data = gsc16_clean, var.equal = TRUE)
print(t_test_gsc016)

# Plot GSC016 Standalone
p <- ggplot(gsc16_summary, aes(x = Treatment, y = Mean, fill = Treatment)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_point(data = gsc16_clean, aes(x = Treatment, y = Value), 
             color = "black", size = 3, position = position_jitter(width = 0.1, seed = 42)) +
  geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.12, size = 0.8) +
  labs(title = "GSC16", x = NULL, y = "OLIG2 Positive Cells (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(
    text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1)
  )

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/OLIG2/")
pdf(file = "GSC16_OLIG2_pos.pdf", width = 3, height = 9)
print(p)
dev.off()
