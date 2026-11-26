
library(reticulate)
path_to_python <- "/opt/anaconda3/bin/python"
use_python(path_to_python)
py_config()

library(Giotto)
library(patchwork)
library(ggplot2)
library(dplyr)

set.seed(1234)

source("~/Desktop/R_package/Giotto/SUB_function.R")


SRanger <-  commandArgs(trailingOnly=TRUE)[1]  # Space Ranger result
Dir     <-  commandArgs(trailingOnly=TRUE)[2]   # output Dir name 
Pname   <-  commandArgs(trailingOnly=TRUE)[3]  # Sample name

xmax    <- as.numeric(commandArgs(trailingOnly=TRUE)[4])
xmin    <- as.numeric(commandArgs(trailingOnly=TRUE)[5])
ymax    <- as.numeric(commandArgs(trailingOnly=TRUE)[6])
ymin    <- as.numeric(commandArgs(trailingOnly=TRUE)[7])


temp_dir = Dir
instrs = createGiottoInstructions(save_dir = temp_dir, save_plot = TRUE, show_plot = FALSE, python_path = path_to_python)
results_folder <- paste0(SRanger)

GiottoOBJ = createGiottoVisiumObject(visium_dir = results_folder, expr_data = 'raw',
                                     png_name = 'tissue_lowres_image.png',
                                     gene_column_index = 2, instructions = instrs)


large_image_names <- "image"

showGiottoImageNames(GiottoOBJ)


spatPlot(
  gobject = GiottoOBJ,
  cell_color = "in_tissue",
  show_image = TRUE,
  largeImage_name = large_image_names[1],
  point_alpha = 0.5,
  save_param = list(save_name = "spatplot_image")
)

## Subset on spots that were covered by the tissue
metadata = pDataDT(GiottoOBJ)
in_tissue_barcodes = metadata[in_tissue == 1]$cell_ID
GiottoOBJ = subsetGiotto(GiottoOBJ, cell_ids = in_tissue_barcodes)

## Spot filter
GiottoOBJ <- filterGiotto(gobject = GiottoOBJ,
                          expression_threshold = 1,
                          gene_det_in_min_cells = 1,
                          min_det_genes_per_cell = 10,
                          expression_values = c('raw'),
                          verbose = T)


## Normalization
GiottoOBJ <- normalizeGiotto(gobject = GiottoOBJ, scalefactor = 10000, verbose = T)


## Add gene & cell statistics
GiottoOBJ <- addStatistics(gobject = GiottoOBJ)
gene_metadata = fDataDT(GiottoOBJ)

print(head(gene_metadata))

print(length(gene_metadata$feat_ID))


# Read Marker data
cellMaker <- read.table("/Volumes/My Passport for Mac/Spatial transcriptomics/Visium/giotto_signature/Cancer_TypeMarker2.txt", sep="\t", header= T)
cellMaker[!cellMaker$Gene %in% gene_metadata$feat_ID,]

cellMaker <- cellMaker[cellMaker$Gene %in% gene_metadata$gene_ID,]

print(head(gene_metadata$feat_ID))

print(head(cellMaker$Gene))

print(intersect(gene_metadata$feat_ID, cellMaker$Gene))


print(cellMaker)

sign_lsit <- list()
for(i in unique(cellMaker$Celltype) ) { sign_lsit <- c( sign_lsit , list(cellMaker[cellMaker$Celltype == i , 1 ] ))    }

print(length(sign_lsit))


# PAGE
signature_matrix = makeSignMatrixPAGE(sign_names = unique(cellMaker$Celltype), sign_list =sign_lsit )
GiottoOBJ = runPAGEEnrich(gobject = GiottoOBJ, sign_matrix = signature_matrix, min_overlap_genes =2)

File <- paste0(Dir, "/", Pname, "_PAGEscore_Type_Marker.txt")
write.table(as.data.frame(GiottoOBJ@spatial_enrichment$PAGE), file=File, sep="\t", col.names=NA, row.names=T, quote=F)

typeCol <- read.table("/Volumes/My Passport for Mac/Spatial transcriptomics/Visium/giotto_signature/Cancer_Type_Col2.txt", sep="\t", header= T)
col_names <- typeCol$col
names(col_names) <- typeCol$CellType

Annot <- as.data.frame(GiottoOBJ@spatial_enrichment$PAGE)
Annot$Annotation <- apply(Annot, 1, function(x){names(x)[which.max(x)]})
GiottoOBJ@cell_metadata$Celltype <- Annot$Annotation
GiottoOBJ@cell_metadata$sample <- Pname

Celltype <- c("Macrophage", "Fibroblast", "Tumor", "CD8+ T cell")

# plot scores with custom function
theme_update <- theme(
  axis.title = element_text(size = 12),  
  axis.text = element_text(size = 12),   
  plot.title = element_text(size = 16),   
  plot.subtitle = element_text(size = 16), 
  legend.title = element_text(size = 12),  
  legend.text = element_text(size = 12)    
)

p1 <- MyspatPlot2D_single(gobject = GiottoOBJ, cell_color_gradient=c("white","blue"), spat_enr_names = 'PAGE',
                          gradient_limits = c(-4,5), gradient_midpoint = 0, point_border_col = "gray",
                          return_plot = T, cell_color  = Celltype[1], color_as_factor = F , point_size = 3) +theme_update
p2 <- MyspatPlot2D_single(gobject = GiottoOBJ ,  cell_color_gradient=c("white","red"), spat_enr_names = 'PAGE',
                          gradient_limits = c(-4,5), gradient_midpoint = 0 , point_border_col ="gray",
                          return_plot =T, cell_color = Celltype[2], color_as_factor = F, point_size = 3)+theme_update
p3 <- MyspatPlot2D_single(gobject = GiottoOBJ,  cell_color_gradient = c("white","#005731"), spat_enr_names = 'PAGE',
                          gradient_limits = c(-4,5), gradient_midpoint = 0 , point_border_col ="gray",
                          return_plot = T, cell_color = Celltype[3], color_as_factor = F, point_size = 3)+theme_update
p4 <- MyspatPlot2D_single(gobject = GiottoOBJ,  cell_color_gradient = c("white","orange"), spat_enr_names = 'PAGE',
                          gradient_limits = c(-2,2), gradient_midpoint = 0 , point_border_col ="gray",
                          return_plot = T, cell_color = Celltype[4], color_as_factor = F, point_size = 3)+theme_update
p <- p1 + p2 + p3 + p4

filePath <- paste0(Dir, "/Mode_Page_result_", Pname, ".pdf")
ggsave(file = filePath, plot = p, dpi = 800, width = 10, height = 6)

