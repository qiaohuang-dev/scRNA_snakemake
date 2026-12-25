library(yaml)
library(Seurat)
library(clusterProfiler)

cfg <- read_yaml("config.yaml")
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$plot_dir, recursive = TRUE, showWarnings = FALSE)
seu <- readRDS(file.path(cfg$rds_dir, "seurat_clustered.rds"))

markers <- FindMarkers(seu, ident.1 = cfg$enrich_cluster, only.pos = TRUE,
                       min.pct = 0.25, logfc.threshold = 0.25)
genes <- rownames(markers)

eg <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID",
           OrgDb = cfg$orgdb)
if (nrow(eg) == 0) {
  stop("基因符号未能映射到 Entrez ID，请核对物种与注释包")
}

go <- enrichGO(gene = eg$ENTREZID, OrgDb = cfg$orgdb,
               keyType = "ENTREZID", ont = "BP",
               pAdjustMethod = "BH", qvalueCutoff = 0.05)
kegg <- enrichKEGG(gene = eg$ENTREZID, organism = cfg$organism,
                   pvalueCutoff = 0.05)

pdf(file.path(cfg$plot_dir, "go_dotplot.pdf"), width = 8, height = 6)
print(dotplot(go, showCategory = 15))
dev.off()
pdf(file.path(cfg$plot_dir, "kegg_dotplot.pdf"), width = 8, height = 6)
print(dotplot(kegg, showCategory = 15))
dev.off()

writeLines("done", file.path(cfg$out_dir, "enrichment_done.txt"))
