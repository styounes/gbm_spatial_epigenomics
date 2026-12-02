library(ggplot2)
library(dplyr)
library(tidyr)

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/")

gsc3 <- read.csv("./EdU_GSC3_percent_positive.csv")
gsc16 <- read.csv("./EdU_GSC16_percent_positive.csv")

gsc3_t <- t.test(gsc3$Control, gsc3$BMP7, var.equal = TRUE)
gsc3_t

gsc3_summary <- gsc3 %>%
  pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  group_by(Group) %>%
  summarize(
    Mean = mean(Value),
    SEM = sd(Value) / sqrt(n()))

gsc3_summary$Group <- factor(gsc3_summary$Group, levels = c("Control", "BMP7"))
ggplot(gsc3_summary, aes(x = Group, y = Mean, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_point(data = gsc3 %>% pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>% filter(!is.na(Value)),
             aes(x = Group, y = Value), color = "black", size = 3, position = position_jitter(width = 0.1)) +
  geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.12, size = 0.8) +
  labs(title = "GSC3", x = NULL, y = "EdU Positive Cells (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(text = element_text(size = 32), legend.position = "none", plot.title = element_text(size = 32, hjust = 0.5),
        axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

p <- ggplot(gsc3_summary, aes(x = Group, y = Mean, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_point(data = gsc3 %>% pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>% filter(!is.na(Value)),
             aes(x = Group, y = Value), color = "black", size = 3, position = position_jitter(width = 0.1)) +
  geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.12, size = 0.8) +
  labs(title = "GSC3", x = NULL, y = "EdU Positive Cells (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(text = element_text(size = 32), legend.position = "none", plot.title = element_text(size = 32, hjust = 0.5),
        axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/bmp7_alone/")
pdf(file = "GSC3_EdU_BMP7.pdf", width = 3, height = 9)
print(p)
dev.off()

gsc16_t <- t.test(gsc16$Control, gsc16$BMP7, var.equal = TRUE)
gsc16_t

gsc16_summary <- gsc16 %>%
  pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  group_by(Group) %>%
  summarize(
    Mean = mean(Value),
    SEM = sd(Value) / sqrt(n()))

gsc16_summary$Group <- factor(gsc16_summary$Group, levels = c("Control", "BMP7"))
ggplot(gsc16_summary, aes(x = Group, y = Mean, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_point(data = gsc16 %>% pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>% filter(!is.na(Value)),
             aes(x = Group, y = Value), color = "black", size = 3, position = position_jitter(width = 0.1)) +
  geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.12, size = 0.8) +
  labs(title = "GSC16", x = NULL, y = "EdU Positive Cells (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(text = element_text(size = 32), legend.position = "none", plot.title = element_text(size = 32, hjust = 0.5),
        axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

p <- ggplot(gsc16_summary, aes(x = Group, y = Mean, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8, color = "black", alpha = 0.8) +
  geom_point(data = gsc16 %>% pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>% filter(!is.na(Value)),
             aes(x = Group, y = Value), color = "black", size = 3, position = position_jitter(width = 0.1)) +
  geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.12, size = 0.8) +
  labs(title = "GSC16", x = NULL, y = "EdU Positive Cells (%)") +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(text = element_text(size = 32), legend.position = "none", plot.title = element_text(size = 32, hjust = 0.5),
        axis.text.x = element_text(size = 32, angle = 45, hjust = 1))

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/bmp7_alone/")
pdf(file = "GSC16_EdU_BMP7.pdf", width = 3, height = 9)
print(p)
dev.off()
