library(yaml)
library(Seurat)

cfg <- read_yaml("config.yaml")
dir.create(cfg$plot_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(cfg$rds_dir, "seurat_doublet.rds"))

df_col <- grep("DF.classifications", colnames(obj@meta.data),
               value = TRUE)[1]
obj <- obj[, obj@meta.data[[df_col]] == "Singlet"]

obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
obj <- subset(obj,
              nFeature_RNA > cfg$nFeature_min &
              nFeature_RNA < cfg$nFeature_max &
              percent.mt < cfg$mt_cutoff)

obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = cfg$nfeatures, verbose = FALSE)
obj <- ScaleData(obj, features = rownames(obj), verbose = FALSE)
obj <- RunPCA(obj, npcs = cfg$pc_num, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:cfg$pc_num, verbose = FALSE)
obj <- FindClusters(obj, resolution = cfg$resolution, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:cfg$pc_num, verbose = FALSE)

pdf(file.path(cfg$plot_dir, "umap_clusters.pdf"), width = 7, height = 6)
print(DimPlot(obj, label = TRUE, repel = TRUE))
dev.off()

saveRDS(obj, file.path(cfg$rds_dir, "seurat_clustered.rds"))
