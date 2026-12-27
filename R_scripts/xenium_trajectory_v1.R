library(Seurat)
library(SeuratWrappers)
library(monocle3)
library(ggplot2)
library(gridExtra)
library(scCustomize)
set.seed(1234)
###################################################################################
# Trajectory and pseudotime analysis with Monocle3
# Input: a clustered Seurat object
###################################################################################
# parameters
seurat.file <- "MY_SEURAT_OBJECT.rds"
cluster.col <- "RNA_snn_res.1.5"   # metadata column with the clusters
root.cluster <- "10"               # cluster of the earliest embryonic stage
save.dir <- "."
experiment_name <- "Notochord"
###################################################################################
seurat.obj <- readRDS(seurat.file)
Idents(seurat.obj) <- cluster.col
DimPlot_scCustom(seurat.obj, pt.size = 1)
###################################################################################
# convert to a Monocle3 cell data set
seurat.obj <- JoinLayers(seurat.obj)
cds <- as.cell_data_set(seurat.obj, assay = "RNA", group.by = cluster.col)
fData(cds)$gene_short_name <- rownames(fData(cds))
# assign all cells to one partition, to get one shared trajectory graph
recreate.partitions <- rep(1, ncol(cds))
names(recreate.partitions) <- colnames(cds)
cds@clusters@listData[["UMAP"]][["partitions"]] <- as.factor(recreate.partitions)
# use the Seurat clusters and the Seurat UMAP
cds@clusters@listData[["UMAP"]][["clusters"]] <- Idents(seurat.obj)
cds@int_colData@listData[["reducedDims"]]@listData[["UMAP"]] <- Embeddings(seurat.obj, reduction = "umap")
###################################################################################
# learn the trajectory
cds <- learn_graph(cds, use_partition = TRUE)
# order the cells, starting from the root cluster
root.cells <- colnames(cds)[clusters(cds) == root.cluster]
if (length(root.cells) == 0) stop("No cells found in the root cluster: ", root.cluster)
cds <- order_cells(cds, reduction_method = "UMAP", root_cells = root.cells)
###################################################################################
# plots
p1 <- plot_cells(cds, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE,
                 label_branch_points = TRUE, label_roots = FALSE, label_leaves = FALSE,
                 cell_size = 1, graph_label_size = 6) +
  ggtitle("Pseudotime Trajectory, branch points are labeled")
p2 <- plot_cells(cds, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE,
                 label_branch_points = FALSE, label_roots = FALSE, label_leaves = TRUE,
                 cell_size = 1, graph_label_size = 3) +
  ggtitle("Pseudotime Trajectory, final states are labeled")
p3 <- DimPlot_scCustom(seurat.obj, group.by = cluster.col) + ggtitle("clusters")
p4 <- DimPlot_scCustom(seurat.obj, group.by = "stage", label = FALSE) + ggtitle("stage")
trajectory_plot <- grid.arrange(p1, p2, p3, p4, nrow = 2, ncol = 2)
ggsave(paste(save.dir, "/", experiment_name, "_trajectory.png", sep = ""),
       plot = trajectory_plot, width = 20, height = 13, dpi = 150)
###################################################################################
# save the pseudotime in the Seurat object
seurat.obj$pseudotime <- pseudotime(cds)[colnames(seurat.obj)]
FeaturePlot_scCustom(seurat.obj, features = "pseudotime", pt.size = 0.5)
saveRDS(seurat.obj, file = paste(save.dir, "/", experiment_name, "_pseudotime.rds", sep = ""))
