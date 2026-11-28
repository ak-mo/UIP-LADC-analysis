library(Seurat)
library(SeuratWrappers)
library(monocle3)
library(ggplot2)
library(patchwork)
library(dplyr)
library(viridis)

dir.create("~/Documents/Xenium_monocle3_Output", showWarnings = FALSE, recursive = TRUE)
setwd("~/Documents/Xenium_monocle3_Output")

lung <- readRDS(file = "/path/to/result_directory/")


cds <- as.cell_data_set(lung)


reducedDims(cds)$UMAP <- lung@reductions$umap@cell.embeddings


recreate.partition <- c(rep(1, length(cds@colData@rownames)))
names(recreate.partition) <- cds@colData@rownames
recreate.partition <- as.factor(recreate.partition)

cds@clusters$UMAP$partitions <- recreate.partition

list_cluster <- lung@active.ident
cds@clusters$UMAP$clusters <- list_cluster

cds <- learn_graph(cds, 
                   use_partition = FALSE,  
                   close_loop = FALSE,    
                   learn_graph_control = list(
                     prune_graph = FALSE  
                   ))

# plot
pdf("monocle3_1_no_graph.pdf", width =5, height = 4)

plot_cells(
  cds,
  color_cells_by = "cluster",
  label_groups_by_cluster = TRUE,
  group_label_size = 5,
  show_trajectory_graph = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  label_roots = FALSE
)

dev.off()


root_cluster <- "1" 

get_earliest_principal_node <- function(cds, cluster_name){
  cell_ids <- which(colData(cds)[, "seurat_clusters"] == cluster_name)
  
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))]
  
  return(root_pr_nodes)
}

root_node <- get_earliest_principal_node(cds, root_cluster)

cds <- order_cells(cds, root_pr_nodes = root_node)

pdf("monocle3_2.pdf", width = 6, height = 4)
plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups = FALSE,
           label_leaves = FALSE,
           label_branch_points = FALSE,
           graph_label_size = 1.5)
dev.off()

lung <- AddMetaData(
  object = lung,
  metadata = pseudotime(cds, reduction_method = "UMAP"),
  col.name = "monocle3_pseudotime"
)

pdf("monocle3_3.pdf", width = 6, height = 4)
ImageFeaturePlot(lung, 
                 features = "monocle3_pseudotime",  # group.by ではなく features を使います
                 size = 0.7) + 
  scale_fill_viridis_c(option = "viridis") + 
  ggtitle("Spatial Trajectory Map")
dev.off()
