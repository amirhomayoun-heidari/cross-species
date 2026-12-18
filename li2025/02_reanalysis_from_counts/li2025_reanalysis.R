# li2025_reanalysis.R
# Re-processing from raw counts: standard Seurat workflow on one stage,
# then comparison with the authors' annotation.

setwd("/ceph/ibmi/it/projects/Amir_li2025/cross-species/li2025/02_reanalysis_from_counts")
library(Seurat)
library(ggplot2)


# 1. I Kept only the raw counts of the uninjured cells 
obj    <- readRDS("../../data/li2025/scRNA-seq-regeneration.rds")
uninj  <- subset(obj, subset = time_points == "uninjured")
counts <- LayerData(uninj, assay = "RNA", layer = "counts")
sub    <- CreateSeuratObject(counts = counts, meta.data = uninj@meta.data)
sub

dim(obj)

dim(uninj)

table(uninj$LibID)

table(uninj$annotation)
# 2. Normalize
#For each cell, this divides every gene's count by the cell's total count, multiplies by 10,000, and takes log(x + 1).
#This makes cells with different sequencing depth comparable

sub <- NormalizeData(sub)
sub

LayerData(sub,   layer = "data")[c("nppa", "myh7"), 1:5]
LayerData(uninj, layer = "data")[c("nppa", "myh7"), 1:5]


# 3. Variable genes

sub <- FindVariableFeatures(sub, nfeatures = 2000)
top10 <- head(VariableFeatures(sub), 10)
p1 <- VariableFeaturePlot(sub)
p1 <- LabelPoints(plot = p1, points = top10, repel = TRUE)
ggsave("figure/variable_features.png", p1, width = 8, height = 5, bg = "white")


# 4. Scale 
# Center and scale each variable gene across cells.
# This puts genes on comparable scales before PCA
# and reduces the influence of differences in variance.

sub <- ScaleData(sub)

# 5. PCA 
sub <- RunPCA(sub)
p2 <- ElbowPlot(sub, ndims = 50)
ggsave("figure/elbow_plot.png", p2, width = 7, height = 4, bg = "white")
p3 <- DimPlot(sub, reduction = "pca", group.by = "annotation")
ggsave("figure/pca_annotation.png", p3, width = 10, height = 7, bg = "white")




# 6. Neighbours, clusters, UMAP ----------------------------------------------
n_pcs <- 30
sub <- FindNeighbors(sub, dims = 1:n_pcs)
sub <- FindClusters(sub, resolution = 1.0)
sub <- RunUMAP(sub, dims = 1:n_pcs)