library(Seurat)
library(future)
library(ggplot2)

# multi_core calculation
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 4)

# set working path
setwd("/data/single_cell_data/")
cat("Workers:", nbrOfWorkers(), "\n")


# reading data
combined <- readRDS("/data/single_cell_data/combined_annotated.rds")


# na_wt plot
samples.use <- c("na_1", "na_3","wt_1", "wt_2", "wt_3")

seu_sub <- subset(combined, subset = orig.ident %in% samples.use)


# ploting
pdf("all_Na_WT_umap.pdf", width = 8, height = 6)

print(
  DimPlot(seu_sub,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()

# Slc_wt ploting
samples.use <- c("slc_1", "slc_2", "slc_3", "wt_1", "wt_2", "wt_3")
seu_sub <- subset(combined, subset = orig.ident %in% samples.use)
# ploting
pdf("all_Slc_WT_umap.pdf", width = 8, height = 6)

print(
  DimPlot(seu_sub,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()


# epi
combined <- readRDS("/data/single_cell_data/epi_cell_annotated.rds")
# na_wt plot 
samples.use <- c("na_1", "na_3","wt_1", "wt_2", "wt_3")

seu_sub <- subset(combined, subset = orig.ident %in% samples.use)


# ploting
pdf("epi_Na_WT_umap.pdf", width = 8, height = 6)

print(
  DimPlot(seu_sub,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()

# Slc_wt ploting
samples.use <- c("slc_1", "slc_2", "slc_3", "wt_1", "wt_2", "wt_3")
seu_sub <- subset(combined, subset = orig.ident %in% samples.use)
# ploting
pdf("epi_Slc_WT_umap.pdf", width = 8, height = 6)

print(
  DimPlot(seu_sub,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()


# meyloid
combined <- readRDS("/data/single_cell_data/myeloid_result/myeloid_cell_annotated.rds")
# na_wt plot
samples.use <- c("na_1", "na_3","wt_1", "wt_2", "wt_3")

seu_sub <- subset(combined, subset = orig.ident %in% samples.use)


# ploting
pdf("myeloid_Na_WT_umap.pdf", width = 8, height = 6)

print(
  DimPlot(seu_sub,group.by = "celltype",label = TRUE,repel = TRUE)
)

# Slc_wt ploting
samples.use <- c("slc_1", "slc_2", "slc_3", "wt_1", "wt_2", "wt_3")
seu_sub <- subset(combined, subset = orig.ident %in% samples.use)
# ploting
pdf("myeloid_Slc_WT_umap.pdf", width = 8, height = 6)

print(
  DimPlot(seu_sub,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()
























