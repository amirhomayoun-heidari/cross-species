library(Seurat)

obj <- readRDS(
  "/ceph/ibmi/it/projects/Amir_li2025/cross-species/data/li2025/scRNA-seq-regeneration.rds"
)


class(obj)

obj

dim(obj)

slotNames(obj)

obj@commands
obj@reductions
obj@version

DefaultAssay(obj)

obj[["RNA"]]
length(Layers(obj[["RNA"]]))

#########################


counts <- LayerData(
  obj,
  assay = "RNA",
  layer = "counts"
)

dim(counts)



normalized <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

dim(normalized)


scaled <- LayerData(
  obj,
  assay = "RNA",
  layer = "scale.data"
)

dim(scaled)


example <- as.matrix(counts[1:10, 1:5])

example
head(rownames(counts), 30)

head(colnames(counts), 20)

genes <- c(
  "myh7",
  "nppa",
  "col1a2",
  "col12a1a",
  "mpeg1.1",
  "mpx"
)

as.matrix(counts[genes, 1:10])

ids <- colnames(counts)[1:10]

round(
  as.matrix(normalized[genes, ids]),
  3
)

meta <- obj[[]]
dim(meta)
colnames(meta)

head(colnames(counts))
head(rownames(meta))

identical(
  colnames(counts),
  rownames(meta)
)
