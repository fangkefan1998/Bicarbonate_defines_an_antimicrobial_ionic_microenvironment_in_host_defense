library(Seurat)
library(future)
library(ggplot2)

# multi_core calculation
options(future.globals.maxSize = 64 * 1024^3)
plan("multicore", workers = 8)

# set working path
setwd("/data/single_cell_data/")
cat("Workers:", nbrOfWorkers(), "\n")

# my data path
data_dir <- "/data/single_cell_data/seuart_filtered_na_slc_wt/"
sample_names <- c("na_1", "na_3", "slc_1", "slc_2", "slc_3", "wt_1", "wt_2", "wt_3")

seurat_list <- list()

for (s in sample_names) {

  cat("Reading:", s, "\n")

  mat <- Read10X(data.dir = file.path(data_dir, s))

  obj <- CreateSeuratObject(counts = mat,
    project = s,
    min.cells = 3,
    min.features = 200)

  
  obj[["percent.mt"]] <- PercentageFeatureSet(obj,pattern = "^MT-")

  seurat_list[[s]] <- obj
}


# quality control
for (i in 1:length(seurat_list)) {

  seurat_list[[i]] <- subset(seurat_list[[i]], subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & percent.mt < 15)
}


# normalize
cycle_data <- readRDS("/data/single_cell_data/all_cell_cycle_genes.rds")

s.genes <- cycle_data[["s_gene"]]

g2m.genes <- cycle_data[["gm_gene"]]

# normalize + regress cell cycle
for (i in 1:length(seurat_list)) {

  # temporary normalization for cell cycle scoring
  seurat_list[[i]] <- NormalizeData(seurat_list[[i]], verbose = FALSE)

  # only keep genes existing in object
  s.use <- intersect(s.genes, rownames(seurat_list[[i]]))
  g2m.use <- intersect(g2m.genes, rownames(seurat_list[[i]]))

  # cell cycle scoring
  seurat_list[[i]] <- CellCycleScoring(
    seurat_list[[i]],
    s.features = s.use,
    g2m.features = g2m.use
  )

  # SCTransform regression
  seurat_list[[i]] <- SCTransform(
    seurat_list[[i]],
    vars.to.regress = c("S.Score", "G2M.Score"),
    verbose = FALSE
  )
}





# all in one
features <- SelectIntegrationFeatures(
  seurat_list,
  nfeatures = 3000
)

seurat_list <- PrepSCTIntegration(
  seurat_list,
  anchor.features = features
)

anchors <- FindIntegrationAnchors(
  seurat_list,
  normalization.method = "SCT",
  anchor.features = features
)

combined <- IntegrateData(
  anchors,
  normalization.method = "SCT"
)

# cluster
combined <- RunPCA(combined)

combined <- FindNeighbors(
  combined,
  dims = 1:30
)

combined <- FindClusters(
  combined,
  resolution = 0.5
)

combined <- RunUMAP(
  combined,
  dims = 1:30
)

# save file
saveRDS(combined, file = "all_samples_seurat_cycle.rds")

pdf("umap_clusters.pdf", width = 8, height = 6)

print(
  DimPlot(combined, group.by = "seurat_clusters", label = TRUE)
)

print(
  DimPlot(combined, group.by = "orig.ident")
)

dev.off()


cat("Analysis finished!\n")

















