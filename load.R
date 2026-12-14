setwd("~/Desktop/Gene-browser/cross-species")
meta <- read.delim("data/li2025/scRNA-seq-regeneration.meta.txt")
dim(meta)
colnames(meta)
View(meta)



# Basic statistics
table(meta$time_points)

sort(table(meta$annotation), decreasing = TRUE)


table(meta$LibID, meta$time_points)

meta$major <- sub(" \\(.*\\)$", "", meta$annotation)

sort(table(meta$major), decreasing = TRUE)


# puting the stages in biological orders

time_order <- c("uninjured", "6 hpa", "12 hpa", "1 dpa", "3 dpa", "7 dpa", "14 dpa", "28 dpa")
meta$time_points <- factor(meta$time_points, levels = time_order)
#check
any(is.na(meta$time_points))


# Visualization
library(ggplot2)

p1 <- ggplot(meta, aes(x = time_points, fill = major)) +
  geom_bar(position = "fill") +
  labs(x = NULL, y = "Fraction of cells")
ggsave("figure/composition_by_stage.png", p1, width = 9, height = 5)


