library(readxl)
library(stringr)
library(ggplot2)
library(viridis)

setwd("/media/styounes/SData/projects/spatial_gbm/data/bmp7_xenograft/")

volume <- as.data.frame(read_xlsx("clean_tumor_volume_quantification.xlsx"))

#Extract just the digits and rebuild the string uniformally
mouse_numbers <- str_extract(as.character(volume$Mouse), "\\d+")
volume$Mouse <- paste("Mouse", mouse_numbers)
volume$Condition <- factor(volume$Condition, levels = c("Control", "BMP7"))
volume$Mouse <- factor(volume$Mouse)

volume$Volume <- volume$Volume / 1e6

# Define the custom color vector for the mice
mouse_colors <- c(
  "Mouse 1" = "#1A1A1A", # Near Black
  "Mouse 2" = "#4D4D4D", # Dark Charcoal
  "Mouse 3" = "#737373", # Muted Grey
  "Mouse 4" = "#999999", # Medium Grey
  "Mouse 5" = "#032B30", # Deep Midnight Teal
  "Mouse 6" = "#004D5A", # Dark Petrol Cyan
  "Mouse 7" = "#007A8C"  # Rich Deep Turquoise
)

# Plot using built-in statistical summaries
p <- ggplot(volume, aes(x = Condition, y = Volume, fill = Condition)) +
  stat_summary(fun = "mean", geom = "bar", width = 0.8, color = "black", alpha = 0.8) +
  stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.12, size = 0.8) +
  geom_point(aes(color = Mouse), size = 3, position = position_jitter(width = 0.1, seed = 42)) +
  labs(title = NULL, x = NULL, y = "Tumor area") +
  scale_color_manual(values = mouse_colors) +
  scale_fill_manual(values = c("Control" = "#cccccb", "BMP7" = "#00BFC4")) +
  theme_classic() +
  theme(
    text = element_text(size = 32), 
    legend.position = "none", 
    plot.title = element_text(size = 32, hjust = 0.5),
    axis.text.x = element_text(size = 32, angle = 45, hjust = 1)
  )

t_test <- t.test(Volume ~ Condition, data = volume, var.equal = TRUE)
print(t_test)

setwd("/media/styounes/SData/projects/spatial_gbm/data/bmp7_xenograft/")
pdf(file = "tumor_area.pdf", width = 3, height = 9)
print(p)
dev.off()
