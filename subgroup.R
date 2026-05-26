library(Seurat)
library(future)
library(ggplot2)

# multi_core calculation
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 4)

# set working path
setwd("/data/single_cell_data/all_result/")
cat("Workers:", nbrOfWorkers(), "\n")

# reading data
combined <- readRDS("/data/single_cell_data/all_samples_seurat_cycle.rds")

# sub-group
celltype <- as.character(combined$seurat_clusters)

celltype[celltype %in% c(14,20)] <- "B_cell"
celltype[celltype %in% c(15,22,25)] <- "Endothelial_cell"
celltype[celltype %in% c(0,1,2,3,5,7,8,9,12,17,21,23,27)] <- "Epithelial_cell"
celltype[celltype %in% c(4,11,16,24)] <- "Myeloid_cell"
celltype[celltype %in% c(10,13,18,19,26)] <- "Stromal_cell"
celltype[celltype %in% c(6)] <- "T_cell"

combined$celltype <- celltype

# ploting
pdf("cluster_umap.pdf", width = 8, height = 6)

print(
  DimPlot(combined,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()

# calcuate cell ratio
prop.table(table(combined$celltype))
prop.table(table(combined$orig.ident, combined$celltype),1)


# save annoted data
saveRDS(combined, "combined_annotated_cycle.rds")











