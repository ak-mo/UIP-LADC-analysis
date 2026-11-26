

library(future)
options(future.globals.maxSize = 150 * 1024^3)
library(glmGamPoi) 
plan("sequential") 

setwd("/path/to/results/Sample_ID/")

library(Seurat) 
library(patchwork)
library(ggplot2)
library(tidyverse)

set.seed(1234)

# Tumor sample
DIR = "/path/to/XeniumAnalyzer/output_directory/Tumor"

# Load output of Xenium Analayzer
assay <- 'Xenium'
fov <- 'fov'

data <- ReadXenium(
  data.dir = DIR,
  type = c("centroids", "segmentations"),
)
segmentations.data <- list(
  "centroids" = CreateCentroids(data$centroids),
  "segmentation" = CreateSegmentation(data$segmentations)
)
coords <- CreateFOV(
  coords = segmentations.data,
  type = c("segmentation", "centroids"),
  molecules = data$microns,
  assay = assay
)

xenium.obj <- CreateSeuratObject(counts = data$matrix[["Gene Expression"]], assay = assay)
#xenium.obj[["BlankCodeword"]] <- CreateAssayObject(counts = data$matrix[["Blank Codeword"]])
xenium.obj[["BlankCodeword"]] <- CreateAssayObject(counts = data$matrix[["Unassigned Codeword"]])
xenium.obj[["ControlCodeword"]] <- CreateAssayObject(counts = data$matrix[["Negative Control Codeword"]])
xenium.obj[["ControlProbe"]] <- CreateAssayObject(counts = data$matrix[["Negative Control Probe"]])

xenium.obj[[fov]] <- coords

lung <- xenium.obj

rm(data)
rm(coords)
rm(segmentations.data)
rm(fov)
rm(xenium.obj)

lung <- subset(lung, subset = nCount_Xenium > 0)

# QC plot
pdf("Xenium_nCount.pdf")
VlnPlot(lung, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0)
dev.off()


#IP sample
DIR = "/path/to/XeniumAnalyzer/output_directory/IP"

# Load output of Xenium Analayzer
assay <- 'Xenium'
fov <- 'fov'

data <- ReadXenium(
  data.dir = DIR,
  type = c("centroids", "segmentations"),
)
segmentations.data <- list(
  "centroids" = CreateCentroids(data$centroids),
  "segmentation" = CreateSegmentation(data$segmentations)
)
coords <- CreateFOV(
  coords = segmentations.data,
  type = c("segmentation", "centroids"),
  molecules = data$microns,
  assay = assay
)

xenium.obj <- CreateSeuratObject(counts = data$matrix[["Gene Expression"]], assay = assay)
#xenium.obj[["BlankCodeword"]] <- CreateAssayObject(counts = data$matrix[["Blank Codeword"]])
xenium.obj[["BlankCodeword"]] <- CreateAssayObject(counts = data$matrix[["Unassigned Codeword"]])
xenium.obj[["ControlCodeword"]] <- CreateAssayObject(counts = data$matrix[["Negative Control Codeword"]])
xenium.obj[["ControlProbe"]] <- CreateAssayObject(counts = data$matrix[["Negative Control Probe"]])

xenium.obj[[fov]] <- coords

lung_ip <- xenium.obj

rm(data)
rm(coords)
rm(segmentations.data)
rm(fov)
rm(xenium.obj)

lung_ip <- subset(lung_ip, subset = nCount_Xenium > 0)


# サンプルごとにSCTransform（merge前）
lung <- SCTransform(lung, assay = "Xenium", verbose = FALSE)
lung_ip <- SCTransform(lung_ip, assay = "Xenium", verbose = FALSE)

lung@meta.data$orig.ident = '{Sample_ID}T'
lung_ip@meta.data$orig.ident = '{Sample_ID}IP'

#merge slices
merge = merge(lung, lung_ip, add.cell.ids = c("tumor", "ip"))

# QC plot
pdf("Xenium_nCount_ip.pdf")
VlnPlot(merge, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0)
dev.off()

saveRDS(merge, file = "{Sample_ID}T_IP_merge_lung_xenium_post_normalization.rds")


#merge <- readRDS(file = "{Sample_ID}T_IP_merge_lung_xenium_post_normalization.rds")

# Normalization, dimentional reduction, clustering and UMAP
#merge <- SCTransform(merge, assay = "Xenium")
merge <- RunPCA(merge, npcs = 30, features = rownames(merge))
merge <- RunUMAP(merge, dims = 1:30)

merge <- FindNeighbors(merge, reduction = "pca", dims = 1:30)
merge <- FindClusters(merge, resolution = 0.3)

pdf("{Sample_ID}T_IP_merge_UMAP_cluster.pdf", width = 18, height = 8)
p1 <- DimPlot(merge, reduction = "umap", label = TRUE)
p2 <- ImageDimPlot(merge, size = 0.3, border.size = NA, axes = TRUE) + NoGrid()
p2 <- p2 & coord_flip() & theme(aspect.ratio = max(p2$data$y)/max(p2$data$x)) & scale_x_reverse() & ggtitle(NULL)
p1 + p2
dev.off()

saveRDS(merge, file = "{Sample_ID}T_IP_merge_lung_xenium.rds")

merged_obj <- PrepSCTFindMarkers(merge)

lung.markers <- FindAllMarkers(merged_obj , only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
lung.markers_all<- FindAllMarkers(merged_obj , only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0)
top10 <- lung.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.table(top10, "{Sample_ID}T_IP_merge_top10_xenium.txt", append = FALSE, quote = TRUE, sep = "\t", row.names = TRUE, col.names = TRUE)
write.table(lung.markers_all, "{Sample_ID}T_IP_merge_all_xenium.txt", append = FALSE, quote = TRUE, sep = "\t", row.names = TRUE, col.names = TRUE)

saveRDS(lung.markers, file = "{Sample_ID}T_IP_merge_lung_marker.rds")


#clustering result save
cell_clusters = as.data.frame(Idents(merged_obj ))
cell_clusters$Barcode = as.integer(rownames(cell_clusters))
cell_clusters$Cluster = as.integer(cell_clusters[,1])

cell_clusters = cell_clusters[,2:3]
write.csv(cell_clusters, "{Sample_ID}T_IP_merge_clusters.txt", quote=FALSE, row.names = TRUE)


# split the object
corrected.data <- SplitObject(merged_obj, split.by = "orig.ident")

# Save the objects
saveRDS(corrected.data[["lung_{Sample_ID}T"]], file = "lung_merge_{Sample_ID}T.rds")
saveRDS(corrected.data[["lung_{Sample_ID}IP"]], file = "lung_merge_{Sample_ID}IP.rds")


#save cluster
write.csv(merged_obj@active.ident, file = paste("all_merge_seurat_visium.txt",sep=""))

filtered_data_lung_IST_ST_6T <- subset(merged_obj, orig.ident == "lung_{Sample_ID}T")
write.table( filtered_data_lung_IST_ST6_T@meta.data,"./lung_{Sample_ID}T_seurat_clusters.txt", sep = "\t")

filtered_data_lung_IST_ST_6IP <- subset(merged_obj, orig.ident == "{Sample_ID}IP")
write.table( filtered_data_lung_IST_ST_6IP@meta.data,"./lung_{Sample_ID}IP_seurat_clusters.txt", sep = "\t")