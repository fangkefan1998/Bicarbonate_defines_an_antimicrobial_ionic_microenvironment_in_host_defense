library(Seurat)
library(future)
library(ggplot2)

# multi_core calculation
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 4)

# set working path
setwd("/data/single_cell_data/myeloid_result")
cat("Workers:", nbrOfWorkers(), "\n")


# reading data
combined <- readRDS("/data/single_cell_data/all_result/combined_annotated_cycle.rds")

myeloid <- subset(combined, celltype == "Myeloid_cell")


# clean SCT
myeloid[["SCT"]] <- NULL
DefaultAssay(myeloid) <- "RNA"

myeloid <- SCTransform(myeloid, verbose = FALSE)

myeloid <- RunPCA(myeloid)
myeloid <- FindNeighbors(myeloid, dims=1:30)
myeloid <- FindClusters(myeloid, resolution=0.5)
myeloid <- RunUMAP(myeloid, dims=1:30)


# ploting UMAP
pdf("myeloid_UMAP.pdf", width = 8, height = 6)

print(
  DimPlot(myeloid, label=TRUE)
)

dev.off()

cat("print UMAP!\n")

# marlers
myeloid_markers <- list(
Resident_macrophage = c("Adgre1","Csf1r","Cd68","Lyz2","Mafb","Fcgr1","Aif1","Cx3cr1","Mrc1","Cd163"),
Inflammatory_macrophage = c("Il1b","Tnf","Nos2","Cxcl2","Cxcl3","Nfkbia","Ptgs2","Acod1","Cybb","Ncf1","Ncf2"),
Monocyte = c("Ly6c2","Ccr2","S100a8","S100a9","Plac8","Ctss"),
Neutrophil = c("S100a8","S100a9","Ly6g","Cxcr2","Camp","Mmp8","Mmp9","Lcn2","Ngp"),
cDC1 = c("Clec9a","Xcr1","Batf3","Irf8","Cadm1"),
cDC2 = c("Cd209a","Sirpa","Itgam","Fcera1","Clec10a","Irf4"),
Mast_cell = c("Kit","Kitl","Ms4a2","Fcer1a","Mcpt1","Mcpt2","Tpsb2","Cma1"),
Eosinophil = c("Siglecf","Ccr3","Prg2","Epx","Il5ra"))

features <- unique(unlist(myeloid_markers, use.names = FALSE))


p <- DotPlot(myeloid, features = features)

# plot dotplot
pdf("myeloid_dotplot.pdf", width = 8, height = 30)
print(p + coord_flip())
dev.off()

cat("print dotplot!\n")

# sub_myeloid_annotation
myeloid_type <- as.character(myeloid$seurat_clusters)
myeloid_type[myeloid_type %in% c(3,4,8,10,11)] <- "Resident_macrophage"
myeloid_type[myeloid_type %in% c(0,2,7)] <- "Inflammatory_macrophage"
myeloid_type[myeloid_type %in% c(5,6)] <- "Neutrophil"
myeloid_type[myeloid_type %in% c(12)] <- "DC"
myeloid_type[myeloid_type %in% c(9)] <- "Mast_cell"
myeloid_type[myeloid_type %in% c(1)] <- "Monocyte"

myeloid$celltype <- myeloid_type

# ploting
pdf("myeloid_annotation_cluster.pdf", width = 8, height = 6)

print(
  DimPlot(myeloid,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()

# save annoted data
saveRDS(myeloid, "myeloid_cell_annotated.rds")
















