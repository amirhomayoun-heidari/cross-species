# li2025_explore.R
# Explore the processed scRNA-seq object from Li et al. 2025 (Nat Commun)
# Data: Zenodo 14991776, file scRNA-seq-regeneration.rds

# 1. Setup ------------------------------------------------------------
setwd("/ceph/ibmi/it/projects/Amir_li2025/cross-species/li2025/01_explore_published")

library(Seurat)
library(ggplot2)

# 2. Load the object and look at it -----------------------------------
obj <- readRDS("../../data/li2025/scRNA-seq-regeneration.rds")
obj                        # cells, genes, layers, reductions
head(rownames(obj))        # how genes are named
colnames(obj@meta.data)    # what is recorded per cell

# 3. Check the authors' QC --------------------------------------------
summary(obj$nFeature_RNA)  # genes per cell (min should be >= 200)
summary(obj$nCount_RNA)    # molecules (UMIs) per cell

# 4. UMAP plots -------------------------------------------------------
p1 <- DimPlot(obj, reduction = "umap", group.by = "annotation",
              label = TRUE, repel = TRUE)
ggsave("figure/umap_annotation.png", p1, width = 12, height = 8, bg = "white")

p2 <- DimPlot(obj, reduction = "umap", group.by = "time_points")
ggsave("figure/umap_timepoints.png", p2, width = 10, height = 8, bg = "white")

# 5. Marker dot plot --------------------------------------------------
markers <- c("myh7", "nppa", "kdrl", "spock3", "tcf21", "col1a2",
             "col12a1a", "mpeg1.1", "mpx", "ptprc", "hbba1", "acta2")
p3 <- DotPlot(obj, features = markers, group.by = "annotation") + RotatedAxis()
ggsave("figure/dotplot_markers.png", p3, width = 10, height = 8, bg = "white")

# 6. Gene expression on the UMAP --------------------------------------
p4 <- FeaturePlot(obj, features = c("nppa", "col12a1a"))
ggsave("figure/featureplot_nppa_col12a1a.png", p4, width = 12, height = 5, bg = "white")


# 7. QC per library -----------------------------------------------------
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
p5 <- VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
              group.by = "LibID", pt.size = 0, ncol = 1)
ggsave("figure/qc_violin_per_library.png", p5, width = 12, height = 12, bg = "white")



p6 <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "annotation",
  split.by = "time_points",
  ncol = 4
)

ggsave("figure/gp.png", p6, width = 12, height = 12, bg = "white")


p7 <- FeaturePlot(
  obj,
  features = "col12a1a",
  split.by = "time_points",
  ncol = 4
)
ggsave("figure/one_gene_over_time.png", p7, width = 20, height = 20, bg = "white")
