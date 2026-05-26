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

epi <- subset(combined, celltype == "Epithelial_cell")

# clean SCT
epi[["SCT"]] <- NULL
DefaultAssay(epi) <- "RNA"

epi <- SCTransform(epi, verbose = FALSE)

epi <- RunPCA(epi)
epi <- FindNeighbors(epi, dims=1:30)
epi <- FindClusters(epi, resolution=0.5)
epi <- RunUMAP(epi, dims=1:30)

# ploting UMAP
pdf("epithelial_UMAP.pdf", width = 8, height = 6)

print(
  DimPlot(epi, label=TRUE)
)

dev.off()

cat("print UMAP!\n")


# epi marker list

epi_markers <- list(
  Enterocyte = c("Alpi","Fabp1","Fabp2","Slc26a3","Tmem37"),
  Goblet = c("Muc2","Spdef","Atoh1","Clca1","Tff3","Zg16","Ffar4"),
  Stem = c("Lgr5","Olfm4","Smoc2","Rgmb"),
  TA = c("Mki67","Top2a","Pcna","Ccna2","Mcm5"),
  Enteroendocrine = c("Chga","Chgb","Neurod1","Gcg","Cpe"),
  Tuft = c("Dclk1","Pou2f3","Trpm5","Ptprc"),
  Inflammatory = c("Reg3b", "Reg3g", "Saa1", "Saa3", "Lcn2", "Isg15", "Ifit1")  
)

features <- unlist(epi_markers, use.names = FALSE)

p <- DotPlot(epi, features = features)

# plot dotplot
pdf("epithelial_dotplot.pdf", width = 8, height = 14)
print(p + coord_flip())
dev.off()

cat("print dotplot!\n")


# clean 18 and 19
epi_clean <- subset(epi, idents = c(18,19), invert = TRUE)
epi_clean <- RunPCA(epi_clean)
epi_clean <- FindNeighbors(epi_clean, dims=1:30)
epi_clean <- FindClusters(epi_clean, resolution=0.5)
epi_clean <- RunUMAP(epi_clean, dims = 1:30)

cat("clean 18 19!\n")

# plot clean UMAP
pdf("Clean_epithelial_UMAP.pdf", width = 8, height = 6)

print(
  DimPlot(epi_clean, label=TRUE)
)

dev.off()

cat("print clean UMAP!\n")

# clean dotplot
p <- DotPlot(epi_clean, features = features)
pdf("Clean_epithelial_dotplot.pdf", width = 8, height = 14)
print(p + coord_flip())
dev.off()

# sub_epi_annotation
epi_type <- as.character(epi_clean$seurat_clusters)
epi_type[epi_type %in% c(1,2,3,5,6,7,9,13)] <- "Enterocyte"
epi_type[epi_type %in% c(12)] <- "Enteroendocrine"
epi_type[epi_type %in% c(8,10,14)] <- "Goblet"
epi_type[epi_type %in% c(17)] <- "Inflammatory_epithelial"
epi_type[epi_type %in% c(4)] <- "Stem"
epi_type[epi_type %in% c(0,11,16)] <- "TA"
epi_type[epi_type %in% c(15)] <- "Tuft"

epi_clean$celltype <- epi_type


# ploting
pdf("epi_annotation_cluster.pdf", width = 8, height = 8)

print(
  DimPlot(epi_clean,group.by = "celltype",label = TRUE,repel = TRUE)
)

dev.off()

# save annoted data
saveRDS(epi_clean, "epi_cell_annotated.rds")









cat("finished!\n")













