options(repos = c(CRAN = "https://cloud.r-project.org"))
options(timeout = 600)

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# CRAN 包：按版本号安装
remotes::install_version("Seurat", version = "4.1.0", upgrade = "never")
remotes::install_version("DoubletFinder", version = "2.0.3",
                         upgrade = "never")

# Bioconductor 3.14 对应 R 4.1，含 monocle 2.22.0 与 clusterProfiler 4.2.0
BiocManager::install(version = "3.14", ask = FALSE, update = FALSE)
BiocManager::install(c("monocle", "clusterProfiler",
                       "org.Hs.eg.db", "org.Mm.eg.db"),
                     version = "3.14", ask = FALSE, update = FALSE)

file.create(snakemake@output[[1]])
