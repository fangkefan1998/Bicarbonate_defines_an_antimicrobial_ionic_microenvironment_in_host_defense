library(Seurat)
library(dplyr)
library(ggplot2)
library(future)

# multi_core calculation
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 4)

# set working path
setwd("/data/single_cell_data/")
cat("Workers:", nbrOfWorkers(), "\n")


combined <- readRDS("/data/single_cell_data/all_samples_seurat.rds")

# find and save makers
markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers,"all_markers.csv")
saveRDS(markers, "all_markers.rds")

# show top10 makers
top10 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10)

write.csv(top10, "top10_markers.csv")


pdf("all_markers.pdf", width = 8, height = 6)

print(
  DoHeatmap(combined, features = top10$gene, size = 3)
)

dev.off()















