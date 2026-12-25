# scRNA-seq analysis pipeline

基于 Snakemake 的 10x Genomics 单细胞转录组分析工作流：DoubletFinder 双细胞识别 → Seurat 质控与聚类 → Monocle 2 拟时序 → clusterProfiler GO/KEGG 富集。

详细设计说明、参数含义、各模块实现与常见问题见 [docs/使用文档.md](docs/使用文档.md)。

## Software versions

| 软件 | 版本 | 来源 |
|---|---|---|
| R | 4.1 | conda `r-base=4.1` |
| Bioconductor | 3.14 | `BiocManager::install(version = "3.14")` |
| Seurat | 4.1.0 | CRAN 归档，`remotes::install_version` |
| DoubletFinder | 2.0.3 | CRAN 归档，`remotes::install_version` |
| Monocle 2 | 2.22.0 | Bioconductor 3.14 |
| clusterProfiler | 4.2.0 | Bioconductor 3.14 |
| Snakemake | 7.x（>=7, <8） | conda `snakemake-minimal` |

> 版本边界：R 脚本使用 Snakemake 7 的 `snakemake@output` 接口，Snakemake 8 有变动，请固定 7.x。`r-matrix=1.4_1` 为有意锁定，避免 Seurat 4.1.0 与 Matrix >=1.5 的 S4 方法分派冲突。

## Workflow

1. Doublet detection with DoubletFinder (`01_doublet_detection.R`)
2. QC, clustering and UMAP with Seurat (`02_seurat_qc_clustering.R`)
3. Pseudotime trajectory with Monocle 2 (`03_monocle2_pseudotime.R`)
4. GO and KEGG enrichment with clusterProfiler (`04_enrichment.R`)

全部规则由 `Snakefile` 按输入输出文件依赖自动串联，支持断点续跑；改动 `config.yaml` 或任一脚本会触发对应规则重跑。依赖安装（`00_install_packages.R`）成功后写出 `results/r_packages.stamp`，只执行一次。

## Directory structure

```text
scRNA_snakemake/
├── Snakefile
├── config.yaml
├── envs/
│   └── scRNA_env.yaml
├── scripts/
│   ├── 00_install_packages.R
│   ├── 01_doublet_detection.R
│   ├── 02_seurat_qc_clustering.R
│   ├── 03_monocle2_pseudotime.R
│   └── 04_enrichment.R
├── docs/
│   └── 使用文档.md
├── raw_data/          # 运行前放入 10x 矩阵，不入库
├── results/           # 运行产物，不入库（session_info.txt 除外）
├── README.md
└── .gitignore
```

## Usage

1. 准备目录并放入 CellRanger 输出的三个文件：
   ```bash
   mkdir -p raw_data results
   # 将 barcodes.tsv.gz、features.tsv.gz、matrix.mtx.gz 放入 raw_data/
   ```
2. 按样本修改 `config.yaml`（尤其物种相关的 `organism`、`orgdb`，以及 `scripts/02_seurat_qc_clustering.R` 中的线粒体基因前缀 `^MT-` / `^mt-`）。
3. 安装 Snakemake 7.x（例如 `conda create -n snakemake -c conda-forge -c bioconda "snakemake-minimal>=7,<8"`，然后 `conda activate snakemake`）。
   > 规则通过 `--use-conda` 按 `envs/scRNA_env.yaml` 自动创建并复用分析环境，**不需要**提前手工 `conda env create -f envs/scRNA_env.yaml`；若想在流程外单独调试 R 脚本，可手动创建该环境，但它与 Snakemake 自动创建的环境相互独立。
4. 试运行，确认依赖图与路径无误：
   ```bash
   snakemake -n --use-conda
   ```
5. 正式执行全流程：
   ```bash
   snakemake --cores 4 --use-conda
   ```
   服务器后台长时间运行可加 `--keep-going`；中断后残留不完整文件时加 `--rerun-incomplete`。

## Outputs

| 路径 | 内容 |
|---|---|
| `results/rds/seurat_doublet.rds` | 含 DoubletFinder 打分与分类的 Seurat 对象，未过滤 |
| `results/rds/seurat_clustered.rds` | 过滤 Singlet 与低质量细胞后的聚类对象 |
| `results/rds/monocle2_pseudotime.rds` | CellDataSet 对象，含伪时间、分支与树结构 |
| `results/plots/umap_clusters.pdf` | 按聚类着色的 UMAP 图 |
| `results/plots/monocle_trajectory.pdf` | 按伪时间与按聚类着色的轨迹图 |
| `results/plots/go_dotplot.pdf` | GO 生物学过程富集气泡图 |
| `results/plots/kegg_dotplot.pdf` | KEGG 通路富集气泡图 |
| `results/enrichment_done.txt` | 富集完成标记，作为 `rule all` 目标 |
| `results/session_info.txt` | 运行结束时的 R 会话与包版本记录 |

`results/session_info.txt` 是复现的关键凭据，已通过 `.gitignore` 例外规则纳入版本库，投稿或开源时可与代码一同提交。

## Notes

- 原始测序数据与大型 `.rds` 对象不入库（见 `.gitignore`）；如需附带示例数据，请只保留细胞数很少的子集并单独注明来源与许可。
- 默认参数为与所列软件版本相匹配的**通用示例实现**，不等同于任何特定论文的原始分析代码。阈值、基因集与聚类参数均可替换，复现具体研究结论时须按原文方法调整并在 README 中说明取值来源。
- KEGG 富集需联网从 KEGG 接口拉取通路数据；无网络环境可改用本地 KEGG 注释或预先下载的 GMT 文件。
- Monocle 2 轨迹起点由算法随机确定，判读时需结合标记基因或起点细胞确认方向，不能默认伪时间由小到大对应发育先后。

## License

尚未指定开源许可证，发布前请补充 LICENSE 文件（如 MIT 或 GPL-3.0）。
