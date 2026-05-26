library(Seurat)
library(future)
library(ggplot2)

# multi_core calculation
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 4)

# set working path
setwd("/data/single_cell_data/Tcell_result")
cat("Workers:", nbrOfWorkers(), "\n")


# reading data
combined <- readRDS("/data/single_cell_data/all_result/combined_annotated_cycle.rds")

Tcell <- subset(combined, celltype == "T_cell")

# clean SCT
Tcell[["SCT"]] <- NULL
DefaultAssay(Tcell) <- "RNA"

Tcell <- SCTransform(Tcell, verbose = FALSE)

Tcell <- RunPCA(Tcell)
Tcell <- FindNeighbors(Tcell, dims=1:30)
Tcell <- FindClusters(Tcell, resolution=0.5)
Tcell <- RunUMAP(Tcell, dims=1:30)

# ploting UMAP
pdf("Tcell_UMAP.pdf", width = 8, height = 6)

print(
  DimPlot(Tcell, label=TRUE)
)

dev.off()

cat("print UMAP!\n")

# markers
T_markers <- list(
T_all = c('Cd3d','Cd3e','Cd4','Cd8a','Trdc'),
naive = c('Ccr7','Sell','Tcf7'),
effector_memory = c('Cd44','Cd69'),
memory_like = c('Il7r','Icos'),
cytotoxic_effector = c('Eomes', 'Nkg7', 'Prf1', 'Fasl', 'Gzmb', 'Gzmk'),
inhibitory = c('Havcr2', 'Pdcd1', 'Lag3', 'Tigit'),
Treg = c('Il2ra', 'Foxp3', 'Ikzf2','Ctla4'),
Proliferation = c('Mki67', 'Cdk1', 'Stmn1')
)

features <- unlist(T_markers, use.names = FALSE)

p <- DotPlot(Tcell, features = features)

# plot dotplot
pdf("Tcell_dotplot.pdf", width = 8, height = 16)
print(p + coord_flip())
dev.off()

cat("print dotplot!\n")

# sub_myeloid_annotation
Tcell_type <- as.character(Tcell$seurat_clusters)
Tcell_type[Tcell_type %in% c(0,1,3,4,5,8)] <- "cytotoxic"
Tcell_type[Tcell_type %in% c(12)] <- "effector_memory"
Tcell_type[Tcell_type %in% c(6,11)] <- "memory"
Tcell_type[Tcell_type %in% c(10)] <- "naive"
Tcell_type[Tcell_type %in% c(9)] <- "Proliferation"
Tcell_type[Tcell_type %in% c(2,7)] <- "Treg"

Tcell$celltype <- Tcell_type


# ploting
pdf("Tcell_annotation_cluster.pdf", width = 8, height = 6)

print(
  DimPlot(Tcell,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()

# save annoted data
saveRDS(myeloid, "T_cell_annotated.rds")


























