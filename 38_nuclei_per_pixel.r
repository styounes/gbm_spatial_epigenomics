library(ggplot2)
library(tidyverse)
library(dplyr)

setwd("/media/styounes/SData/projects/spatial_gbm/data/nuclei_per_pixel/ROI")

SM4368 <- read.delim("SM4368_ROI.txt")
SM4396 <- read.delim("SM4396_ROI.txt")
SM4430 <- read.delim("SM4430_ROI.txt")
SM4449 <- read.delim("SM4449_ROI.txt")
SM4486 <- read.delim("SM4486_ROI.txt")
SM4489 <- read.delim("SM4489_ROI.txt")
SM4513 <- read.delim("SM4513_ROI.txt")
SM4520 <- read.delim("SM4520_ROI.txt")
SM4537 <- read.delim("SM4537_ROI.txt")

comb.table <- rbind(SM4368, SM4396, SM4430, SM4449, SM4486, SM4489, SM4513, SM4520, SM4537)
comb.table$Sample <- word(comb.table$Image, sep = "_")
summary(comb.table$Num.Detections)
comb.table <- comb.table[comb.table$Num.Detections < 1000,]

freq_table <- comb.table %>%
  count(Num.Detections, name = "Count") %>%
  arrange(Num.Detections)

print(freq_table)

ggplot(freq_table, aes(x = Num.Detections, y = Count)) +
  geom_bar(stat = "identity", fill = "#1f77b4", color = "black", width = 0.7) +
  labs(x = "Number of Nuclei Per Pixel", y = "Number of Pixels") +
  scale_x_continuous(breaks = seq(0, max(freq_table$Num.Detections, na.rm = TRUE), by = 1)) +  # show every integer
  theme_minimal(base_size = 14) +
  theme(text = element_text(size = 52))
  theme(panel.grid.major.x = element_blank(), axis.ticks.x = element_line(size = 0.4))

freq_table_perc <- comb.table %>%
  filter(Num.Detections > 0) %>%
  group_by(Sample, Num.Detections) %>%
  summarise(Count = n(), .groups = 'drop_last') %>% # Grouped by Sample
  mutate(Percentage = (Count / sum(Count)) * 100) %>%
  ungroup()

ggplot(freq_table_perc, aes(x = Num.Detections, y = Percentage, color = Sample)) +
  geom_line(aes(group = Sample), size = 1, alpha = 0.5) + # Lines help visualize the trend
  geom_point(size = 3) +
  labs(title = "", x = "Number of Nuclei Per Pixel", y = "Percentage of Total Pixels (%)") +
  scale_x_continuous(breaks = seq(0, max(freq_table_perc$Num.Detections), by = 1)) +
  theme_minimal() +
  theme(text = element_text(size = 42))

avg_table <- freq_table_perc %>%
  group_by(Num.Detections) %>%
  summarise(MeanPerc = mean(Percentage), .groups = 'drop')

p <- ggplot() +
  geom_bar(data = avg_table, 
           aes(x = Num.Detections, y = MeanPerc), 
           stat = "identity", 
           fill = "gray50",     # Light grey for transparency effect
           alpha = 0.7,         # Semi-transparent
           width = 0.7, color = "black") +
  geom_point(data = freq_table_perc, 
             aes(x = Num.Detections, y = Percentage),
             size = 3, 
             alpha = 1,
             position = position_jitter(width = 0.1, height = 0)) + # Subtle jitter to prevent overlap
  labs(title = "", x = "Number of Nuclei Per Pixel", y = "Percentage of Total Pixels (%)") +
  scale_x_continuous(breaks = seq(0, max(freq_table_perc$Num.Detections), by = 1)) +
  theme_minimal() +
  theme(text = element_text(size = 18))

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data")
write.csv(freq_table_perc, "e1a_nuclei_per_pixel.csv", row.names = FALSE)

setwd("/home/styounes/MEGA/spatial_gbm/pdf")
pdf(file = "nuclei_per_pixel.pdf", width = 6, height = 4.5)
print(p)
dev.off()
