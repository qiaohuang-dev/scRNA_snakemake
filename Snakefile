import os
import yaml

with open("config.yaml") as f:
    CFG = yaml.safe_load(f)

RDS = CFG["rds_dir"]
PLOT = CFG["plot_dir"]
OUT = CFG["out_dir"]

STAMP   = os.path.join(OUT, "r_packages.stamp")
DOUBLET = os.path.join(RDS, "seurat_doublet.rds")
CLUSTER = os.path.join(RDS, "seurat_clustered.rds")
MONOCLE = os.path.join(RDS, "monocle2_pseudotime.rds")
ENRICH  = os.path.join(OUT, "enrichment_done.txt")
SESSION = os.path.join(OUT, "session_info.txt")


rule all:
    input:
        ENRICH,
        MONOCLE,
        SESSION


rule install_r_packages:
    input:
        "config.yaml",
        "scripts/00_install_packages.R"
    output:
        STAMP
    conda:
        "envs/scRNA_env.yaml"
    script:
        "scripts/00_install_packages.R"


rule doublet_detection:
    input:
        "config.yaml",
        "scripts/01_doublet_detection.R",
        STAMP
    output:
        DOUBLET
    conda:
        "envs/scRNA_env.yaml"
    script:
        "scripts/01_doublet_detection.R"


rule seurat_cluster:
    input:
        "config.yaml",
        "scripts/02_seurat_qc_clustering.R",
        DOUBLET
    output:
        CLUSTER
    conda:
        "envs/scRNA_env.yaml"
    script:
        "scripts/02_seurat_qc_clustering.R"


rule monocle2_trajectory:
    input:
        "config.yaml",
        "scripts/03_monocle2_pseudotime.R",
        CLUSTER
    output:
        MONOCLE
    conda:
        "envs/scRNA_env.yaml"
    script:
        "scripts/03_monocle2_pseudotime.R"


rule clusterprofiler_enrich:
    input:
        "config.yaml",
        "scripts/04_enrichment.R",
        CLUSTER
    output:
        ENRICH
    conda:
        "envs/scRNA_env.yaml"
    script:
        "scripts/04_enrichment.R"


rule session_info:
    input:
        ENRICH
    output:
        SESSION
    conda:
        "envs/scRNA_env.yaml"
    shell:
        "Rscript -e 'sink(\"{output}\"); sessionInfo(); sink()'"
