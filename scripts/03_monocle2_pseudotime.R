library(yaml)
library(Seurat)
library(monocle)

cfg <- read_yaml("config.yaml")
seu <- readRDS(file.path(cfg$rds_dir, "seurat_clustered.rds"))

expr <- GetAssayData(seu, assay = "RNA", slot = "counts")
pd <- new("AnnotatedDataFrame", data = seu@meta.data)
fd <- new("AnnotatedDataFrame",
          data = data.frame(gene_short_name = rownames(expr),
                            row.names = rownames(expr)))
cds <- newCellDataSet(as(expr, "sparseMatrix"),
                      phenoData = pd, featureData = fd,
                      expressionFamily = negbinomial.size())

cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

cds <- setOrderingFilter(cds, VariableFeatures(seu))
cds <- reduceDimension(cds, max_components = 2, method = "DDRTree")
cds <- orderCells(cds)

pdf(file.path(cfg$plot_dir, "monocle_trajectory.pdf"),
    width = 8, height = 5)
print(plot_cell_trajectory(cds, color_by = "Pseudotime"))
print(plot_cell_trajectory(cds, color_by = "seurat_clusters"))
dev.off()

saveRDS(cds, file.path(cfg$rds_dir, "monocle2_pseudotime.rds"))
