library(yaml)
library(Seurat)
library(DoubletFinder)

cfg <- read_yaml("config.yaml")
dir.create(cfg$rds_dir, recursive = TRUE, showWarnings = FALSE)

counts <- Read10X(data.dir = cfg$raw_data_dir)
obj <- CreateSeuratObject(counts = counts, project = "scRNA",
                          min.cells = cfg$min_cells,
                          min.features = cfg$min_features)

obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = cfg$pc_num, verbose = FALSE)

sweep <- paramSweep_v3(obj, PCs = 1:cfg$pc_num, sct = FALSE)
stats <- summarizeSweep(sweep, GT = FALSE)
pk <- as.numeric(as.character(find.pK(stats)$pK))

nExp <- round(ncol(obj) * cfg$doublet_rate)
obj <- doubletFinder_v3(obj, PCs = 1:cfg$pc_num, pN = 0.25,
                        pK = pk, nExp = nExp,
                        reuse.pANN = FALSE, sct = FALSE)

saveRDS(obj, file.path(cfg$rds_dir, "seurat_doublet.rds"))
