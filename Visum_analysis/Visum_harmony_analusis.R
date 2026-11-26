library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(harmony)
library(RColorBrewer)
set.seed(1234)

setwd("/Volumes/My Passport for Mac/Spatial transcriptomics/Visium_new/all_merge_harmony_paper_4cases_070206/")


lung_TMDU_010 <- Load10X_Spatial(data.dir = "/Volumes/My Passport for Mac/Xenium_Visium/VisiumCytassist/Spaceranger/TMDU_010/")

lung_TMDU_004 <- Load10X_Spatial(data.dir = "/Volumes/My Passport for Mac/Xenium_Visium/VisiumCytassist/Spaceranger/TMDU_004T_all/")

lung_TMDU_008 <- Load10X_Spatial(data.dir = "/Volumes/My Passport for Mac/Xenium_Visium/VisiumCytassist/Spaceranger/TMDU_008T_all/")

lung_TMDU_MS_009 <- Load10X_Spatial(data.dir = "/Volumes/My Passport for Mac/Xenium_Visium/VisiumCytassist/Spaceranger/TMDU_MS_009/")

lung_TMDU_010[["orig.ident"]] <- "lung_TMDU_010"
lung_TMDU_004[["orig.ident"]] <- "lung_TMDU_004"
lung_TMDU_008[["orig.ident"]] <- "lung_TMDU_008"
lung_TMDU_MS_009[["orig.ident"]] <- "lung_TMDU_MS_009"

#rename slice key
lung_TMDU_010@images$lung_TMDU_010T <- lung_TMDU_010@images$slice1
lung_TMDU_010@images$slice1 <- NULL

lung_TMDU_004@images$lung_TMDU_004T <- lung_TMDU_004@images$slice1
lung_TMDU_004@images$slice1 <- NULL

lung_TMDU_008@images$lung_TMDU_008T <- lung_TMDU_008@images$slice1
lung_TMDU_008@images$slice1 <- NULL

lung_TMDU_MS_009@images$lung_TMDU_MS_009T <- lung_TMDU_MS_009@images$slice1
lung_TMDU_MS_009@images$slice1 <- NULL



lung.merge <- merge(x = lung_TMDU_010, y = c(lung_TMDU_004,lung_TMDU_008,lung_TMDU_MS_009), 
                    add.cell.ids = c("lung_TMDU_010","lung_TMDU_004","lung_TMDU_008","lung_TMDU_MS_009"), project = "Visium")

options(future.globals.maxSize = 1024 * 1024 * 1024)  


lung.merge <- NormalizeData(lung.merge) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose = FALSE)

pdf("qc_metrics.pdf", width = 12, height = 8)
VlnPlot(lung.merge, 
        features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt"), 
        ncol = 3,
        pt.size = 0)
dev.off()


lung.merge <- RunPCA(lung.merge, verbose = FALSE)
lung.merge <- RunUMAP(lung.merge, dims = 1:30)
DimPlot(lung.merge, group.by = "orig.ident")

# UMAP plot
pdf("Dimplot_merge_before_harmony.pdf", width = 8, height = 8)
DimPlot(lung.merge, group.by = "orig.ident")
dev.off()

#Run harmony
lung.merge <- RunHarmony(lung.merge, group.by.vars = "orig.ident")
lung.merge <- RunUMAP(lung.merge, reduction = "harmony", dims = 1:30)
lung.merge <- FindNeighbors(lung.merge, reduction = "harmony", dims = 1:30) %>% FindClusters()

DimPlot(lung.merge, group.by = "orig.ident")

DimPlot(lung.merge, group.by = "ident", split.by = 'orig.ident')

# UMAP plot
pdf("Dimplot_merge_harmony.pdf", width = 8, height = 8)
DimPlot(lung.merge, group.by = "orig.ident")
dev.off()

pdf("Dimplot_merge_harmony_all_sample.pdf", width = 20, height = 5)
DimPlot(lung.merge, group.by = "ident", split.by = 'orig.ident')
dev.off()

# UMAP plot
pdf("UMAP_cluster_crop.pdf", width = 8, height = 8)
p1 <- DimPlot(lung.merge, reduction = "umap", label = TRUE)
p1 
dev.off()


# DEG analysis pos_negative
lung.merge <- JoinLayers(lung.merge)
lung.markers <- FindAllMarkers(lung.merge, only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0)
top10 <- lung.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.table(top10, "./top10_visium.txt",append = FALSE, quote = TRUE, sep = "\t" ,row.names = TRUE, col.names = TRUE)
write.table(lung.markers, "./DEG_fc_pos_all.txt",append = FALSE, quote = TRUE, sep = "\t" ,row.names = TRUE, col.names = TRUE)



top5 <- lung.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
DoHeatmap(lung.merge, features = top5$gene) + NoLegend()

pdf("./lung_visium_merge_clustering_heatmap.pdf",width=18,height = 9)
DoHeatmap(lung.merge, features = top5$gene, label = FALSE) 
dev.off()

pdf("./lung_visium_merge_clustering_heatmap.pdf", width=18, height=9)
DoHeatmap(lung.merge, features = top5$gene, label = FALSE)+
  theme(axis.text.y = element_text(size = 14), axis.title.y = element_text(size = 14))+
  theme(legend.text = element_text(size = 14))+
  theme(legend.title = element_blank())
dev.off()

# Save the objects
saveRDS(lung.merge, file = "./lung_merge_visium.rds")
saveRDS(lung.markers, file = "./lung_merge_marker_visium.rds")

# split the object
corrected.data <- SplitObject(lung.merge, split.by = "orig.ident")

# Save the objects
saveRDS(corrected.data[["lung_TMDU_010"]], file = "lung_merge_visium_TMDU_010.rds")
saveRDS(corrected.data[["lung_TMDU_004"]], file = "lung_merge_visium_TMDU_004.rds")
saveRDS(corrected.data[["lung_TMDU_008"]], file = "lung_merge_visium_TMDU_008.rds")
saveRDS(corrected.data[["lung_TMDU_MS_009"]], file = "lung_merge_visium_TMDU_MS_009.rds")

#save cluster
write.csv(lung.merge@active.ident, file = paste("all_merge_seurat_visium.csv",sep=""))

filtered_data_lung_TMDU_010 <- subset(lung.merge, orig.ident == "lung_TMDU_010")
write.table( filtered_data_lung_TMDU_010@meta.data,"./TMUD_010_seurat_clusters.txt", sep = "\t")

filtered_data_lung_TMDU_004 <- subset(lung.merge, orig.ident == "lung_TMDU_004")
write.table( filtered_data_lung_TMDU_004@meta.data,"./TMUD_004_seurat_clusters.txt", sep = "\t")

filtered_data_lung_TMDU_008 <- subset(lung.merge, orig.ident == "lung_TMDU_008")
write.table( filtered_data_lung_TMDU_008@meta.data,"./TMUD_008_seurat_clusters.txt", sep = "\t")

filtered_data_lung_TMDU_MS_009 <- subset(lung.merge, orig.ident == "lung_TMDU_MS_009")
write.table( filtered_data_lung_TMDU_MS_009@meta.data,"./TMUD_MS_009_seurat_clusters.txt", sep = "\t")
