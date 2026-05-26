library(Seurat)
library(future)
library(ggplot2)

# multi_core calculation
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 4)

# set working path
setwd("/data/single_cell_data/Bcell_result")
cat("Workers:", nbrOfWorkers(), "\n")


# reading data
combined <- readRDS("/data/single_cell_data/all_result/combined_annotated_cycle.rds")

Bcell <- subset(combined, celltype == "B_cell")


# clean SCT
Bcell[["SCT"]] <- NULL
DefaultAssay(Bcell) <- "RNA"

Bcell <- SCTransform(Bcell, verbose = FALSE)

Bcell <- RunPCA(Bcell)
Bcell <- FindNeighbors(Bcell, dims=1:30)
Bcell <- FindClusters(Bcell, resolution=0.5)
Bcell <- RunUMAP(Bcell, dims=1:30)


# ploting UMAP
pdf("Bcell_UMAP.pdf", width = 8, height = 6)

print(
  DimPlot(Bcell, label=TRUE)
)

dev.off()

cat("print UMAP!\n")


# marlers
bcell_markers <- list(
  Naive_B = c("Cd79a","Cd79b","Ms4a1","Cd19","Ighm","Ighd","Cd74","H2-Aa"),
  GC_B = c("Bcl6","Aicda","Mki67","Pcna","Hmgb2","Cd69"),
  IgA_switched_B = c("Igha","Jchain","Mzb1","Aicda","Xbp1","Irf4"),
  Plasma_B = c("Sdc1","Jchain","Mzb1","Xbp1","Prdm1","Derl3","Igha"),
  Memory_B = c("Cd27","Bank1","Cd80","Ms4a1","Cd74"),
  B1_like_B = c("Cd5","Cd9","Cd1d1","Ccr6","Il10")
)
features <- unique(unlist(bcell_markers, use.names = FALSE))


p <- DotPlot(Bcell, features = features)

# plot dotplot
pdf("Bcell_dotplot.pdf", width = 8, height = 20)
print(p + coord_flip())
dev.off()

cat("print dotplot!\n")


# sub_B_annotation
B_type <- as.character(Bcell$seurat_clusters)
B_type[B_type %in% c(0,1,4,8,2)] <- "Naive_B"
B_type[B_type %in% c(3,5,6,7)] <- "Plasma_B"

Bcell$celltype <- B_type


# ploting
pdf("Bcell_annotation_cluster.pdf", width = 8, height = 6)

print(
  DimPlot(Bcell,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()

prop.table(table(Bcell$celltype))
prop.table(table(Bcell$orig.ident, Bcell$celltype),1)


# save annoted data
saveRDS(myeloid, "Bcell_annotated.rds")




















