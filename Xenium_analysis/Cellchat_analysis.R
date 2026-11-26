
cc_cfg <- list(
  mode = "analyze",                 # "analyze" または "plots_only"
  input_rds = "",                    # 分かっていれば転記済みRDSのフルパス
  input_dir = "/path/to/input_directory/",
  sample_name = "{Sample_id}",
  input_pattern = "^{Sample_id}_lung_xenium.*_fibro_annotated_.*\\.rds$",
  output_dir = path.expand("~/Documents/Xenium_CellChat_Output"),
  analyzed_rds = "",                 # plots_onlyの場合のCellChat RDS
  assay = "Xenium",
  base_group_column = "seurat_clusters", # 元cell type列があればその列名に変更できる
  base_prefix = "Original_C",
  fibro_cluster_column = "fibro_subcluster_final",
  fibro_annotation_column = "fibro_annotation_final",
  fibro_matched_column = "fibro_annotation_matched",
  fov = "",                          # FOVが1つなら自動。複数なら明示
  centroid_boundary = "centroids",
  coordinate_ratio = 1,
  tol_um = 5,
  interaction_range_um = 250,
  contact_range_um = 20,
  scale_distance = 0.15,
  k_min = 10L,
  min_cells = 10L,
  mean_type = "truncatedMean",
  trim = 0.1,
  normalization_scale = 10000,
  nboot = 100L,
  seed = 1234L,
  p_threshold = 0.05,
  db_categories = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"),
  pathways_to_plot = NULL,           # NULL=検出された全経路。例 c("TGFb","ncWNT")
  plot_spatial = TRUE,
  spatial_rasterize = TRUE,
  plot_chord = TRUE,
  plot_heatmap = TRUE,
  plot_gene_expression = TRUE,
  plot_lr_contribution = TRUE,
  plot_bubble = TRUE,
  compress_rds = TRUE
)

.xc_version <- "2026-09-14-v1"
.xc_blank <- function(x) is.na(x) | !nzchar(trimws(as.character(x)))
.xc_csv <- function(x,p) utils::write.csv(x,p,row.names=FALSE,na="",fileEncoding="UTF-8")
.xc_sort <- function(x) {
  x <- unique(as.character(x)); n <- suppressWarnings(as.numeric(x))
  if (all(is.finite(n))) x[order(n)] else sort(x)
}
.xc_save <- function(x,p,compress=TRUE) {
  if (file.exists(p)) stop("Output already exists: ",p)
  tmp <- tempfile(".writing_",tmpdir=dirname(p),fileext=".rds")
  on.exit(if(file.exists(tmp)) unlink(tmp),add=TRUE)
  saveRDS(x,tmp,compress=compress,version=3)
  if (!file.rename(tmp,p)) stop("Cannot finalize RDS: ",p)
  invisible(p)
}
.xc_require_formals <- function(fun, needed, label) {
  absent <- setdiff(needed,names(formals(fun)))
  if(length(absent)) stop("Installed API incompatible: ",label," lacks ",paste(absent,collapse=", "),
                          ". Use a CellChat v2 release supporting spatial.factors; see https://github.com/jinworks/CellChat .")
}
.xc_check_api <- function() {
  .xc_require_formals(CellChat::createCellChat,c("object","meta","group.by","datatype","coordinates","spatial.factors"),"createCellChat")
  .xc_require_formals(CellChat::computeCommunProb,c("type","trim","raw.use","population.size","distance.use",
                                                    "interaction.range","scale.distance","k.min","contact.dependent","contact.range","nboot","seed.use"),"computeCommunProb")
  .xc_require_formals(CellChat::computeRegionDistance,c("coordinates","ratio","tol","interaction.range","k.min",
                                                        "contact.dependent","contact.range"),"computeRegionDistance")
  if(!any(c("meta","group") %in% names(formals(CellChat::computeRegionDistance))))
    stop("computeRegionDistance requires an unsupported grouping interface.")
}
.xc_resolve_rds <- function(cfg) {
  p <- path.expand(cfg$input_rds)
  if(!nzchar(p)) {
    paths <- list.files(path.expand(cfg$input_dir),pattern=cfg$input_pattern,full.names=TRUE,ignore.case=TRUE)
    if(length(paths)==1L) p <- paths else {
      cat("Input candidates:\n"); print(paths)
      if(interactive()) {cat("Select the ANNOTATED original sample RDS.\n"); p <- file.choose()}
      else stop("Set cc_cfg$input_rds to one annotated sample RDS; found ",length(paths)," candidates.")
    }
  }
  if(tolower(tools::file_ext(p))!="rds") stop("Input must be an RDS file.")
  normalizePath(p,mustWork=TRUE)
}
.xc_labels <- function(md,cfg) {
  needed <- c(cfg$base_group_column,cfg$fibro_cluster_column,cfg$fibro_matched_column)
  if(!all(needed %in% names(md))) stop("Annotated RDS metadata is missing: ",paste(setdiff(needed,names(md)),collapse=", "))
  flag <- md[[cfg$fibro_matched_column]]
  if(!is.logical(flag) || anyNA(flag)) stop("fibro_annotation_matched must be a non-missing logical column.")
  base <- as.character(md[[cfg$base_group_column]])
  sub <- as.character(md[[cfg$fibro_cluster_column]])
  if(any(.xc_blank(base[!flag]))) stop("Missing original group for a non-transferred cell.")
  if(any(.xc_blank(sub[flag])) || any(!.xc_blank(sub[!flag]))) stop("Fibroblast transfer flag/cluster labels disagree.")
  if(!any(flag)) stop("No transferred fibroblast cells in this RDS; verify the input sample.")
  label <- paste0(cfg$base_prefix,base)
  label[flag] <- paste0("Fibro_SC",sub[flag])
  base_levels <- paste0(cfg$base_prefix,.xc_sort(base[!flag]))
  fibro_levels <- paste0("Fibro_SC",.xc_sort(sub[flag]))
  if(length(intersect(base_levels,fibro_levels))) stop("Original and fibroblast label prefixes collide.")
  annotation <- rep(NA_character_,nrow(md))
  if(cfg$fibro_annotation_column %in% names(md)) annotation <- as.character(md[[cfg$fibro_annotation_column]])
  out <- data.frame(CellChat_ID=factor(label,levels=c(base_levels,fibro_levels)),
                    original_group=base,fibro_subcluster=sub,fibro_annotation=annotation,
                    is_transferred_fibro=flag,samples=factor(rep(cfg$sample_name,nrow(md))),row.names=rownames(md))
  if(nlevels(out$CellChat_ID)<2L) stop("At least two cell groups are required.")
  out
}
.xc_align_coordinates <- function(co,cells) {
  if(!all(c("x","y") %in% names(co))) stop("Centroid coordinates must have x and y columns.")
  ids <- if("cell" %in% names(co)) as.character(co$cell) else if("cell_id" %in% names(co)) as.character(co$cell_id) else rownames(co)
  if(is.null(ids) || any(.xc_blank(ids)) || anyDuplicated(ids)) stop("Missing/duplicate centroid cell IDs; check the centroids boundary.")
  at <- match(cells,ids)
  if(anyNA(at)) stop("Centroid coordinates missing for ",sum(is.na(at))," cells. All cells must have coordinates; none were removed.")
  xy <- as.matrix(co[at,c("x","y"),drop=FALSE]); storage.mode(xy) <- "double"
  rownames(xy) <- cells
  if(any(!is.finite(xy))) stop("Non-finite centroid coordinates.")
  if(anyDuplicated(data.frame(x=xy[,1],y=xy[,2])))
    stop("Duplicate centroid positions found. Verify FOV/segmentation; coordinates are not jittered automatically.")
  xy
}
.xc_counts <- function(object,cfg) {
  if(!cfg$assay %in% names(object@assays)) stop("Assay not found: ",cfg$assay)
  assay <- object[[cfg$assay]]
  layers <- SeuratObject::Layers(assay,search="^counts($|\\.)")
  if(!length(layers)) stop("No raw counts layer in ",cfg$assay)
  cells <- colnames(object); parts <- list()
  for(nm in layers) {
    m <- SeuratObject::LayerData(assay,layer=nm)
    if(!inherits(m,"sparseMatrix")) stop("Expected sparse raw counts; found ",paste(class(m),collapse="/"),". No automatic dense conversion.")
    parts[[nm]] <- methods::as(m,"dgCMatrix")
  }
  ids <- unlist(lapply(parts,colnames),use.names=FALSE)
  if(anyDuplicated(ids) || !setequal(ids,cells)) stop("Counts layers overlap or do not cover all Seurat cells.")
  genes <- rownames(parts[[1]])
  if(any(.xc_blank(genes)) || anyDuplicated(genes)) stop("Invalid feature names.")
  for(i in seq_along(parts)) {
    if(!setequal(rownames(parts[[i]]),genes)) stop("Different feature panels across counts layers.")
    parts[[i]] <- parts[[i]][genes,,drop=FALSE]
  }
  m <- if(length(parts)==1L) parts[[1]] else do.call(cbind,unname(parts))
  m <- m[,cells,drop=FALSE]
  if(any(!is.finite(m@x)) || any(m@x<0)) stop("Raw counts contain invalid values.")
  if(any(Matrix::colSums(m)<=0)) stop("Zero-count cells found; resolve their QC before analysis. No cells were dropped.")
  m
}
.xc_read_input <- function(path,cfg,directory) {
  object <- readRDS(path)
  if(!inherits(object,"Seurat")) stop("Input is not a Seurat object.")
  cells <- colnames(object); md <- object[[]]
  if(anyDuplicated(cells) || !identical(cells,rownames(md))) stop("Invalid Seurat cell names/metadata order.")
  meta <- .xc_labels(md,cfg)
  fovs <- names(object@images)
  fov <- cfg$fov
  if(!nzchar(fov)) {
    if(length(fovs)!=1L) stop("Specify cc_cfg$fov; available: ",paste(fovs,collapse=", "))
    fov <- fovs[1]
  }
  if(!fov %in% fovs) stop("FOV not found: ",fov)
  co <- SeuratObject::GetTissueCoordinates(object[[fov]],which=cfg$centroid_boundary)
  coords <- .xc_align_coordinates(co,cells)
  counts <- .xc_counts(object,cfg)
  if(!identical(colnames(counts),rownames(meta)) || !identical(rownames(meta),rownames(coords))) stop("Data/metadata/coordinate order differs.")
  group_counts <- as.data.frame(table(meta$CellChat_ID),stringsAsFactors=FALSE)
  names(group_counts) <- c("CellChat_ID","n_cells")
  group_counts$small_group_at_or_below_cutoff <- group_counts$n_cells <= cfg$min_cells
  .xc_csv(group_counts,file.path(directory,"01_group_counts.csv"))
  label_map <- unique(meta[c("CellChat_ID","original_group","fibro_subcluster","fibro_annotation","is_transferred_fibro")])
  .xc_csv(label_map,file.path(directory,"02_label_mapping.csv"))
  .xc_csv(data.frame(cell_id=cells,meta,x_um=coords[,1]*cfg$coordinate_ratio,
                     y_um=coords[,2]*cfg$coordinate_ratio),file.path(directory,"03_cell_groups_and_coordinates.csv"))
  cat("Cells:",length(cells),"; fibroblast subcluster cells:",sum(meta$is_transferred_fibro),"; FOV:",fov,"\n")
  print(group_counts,row.names=FALSE)
  rm(object,md,co); invisible(gc())
  list(counts=counts,meta=meta,coordinates=coords)
}
.xc_normalize <- function(m,scale) {
  # Standard library-size normalization across the complete measured gene panel.
  n <- Matrix::colSums(m)
  if(any(!is.finite(n) | n<=0)) stop("Invalid per-cell library sizes.")
  out <- m %*% Matrix::Diagonal(x=scale/n)
  out@x <- log1p(out@x)
  dimnames(out) <- dimnames(m)
  methods::as(out,"dgCMatrix")
}
.xc_members <- function(name,table) {
  if(.xc_blank(name)) return(character())
  if(name %in% rownames(table)) {
    z <- unlist(table[name,,drop=FALSE],use.names=FALSE)
    unique(as.character(z[!.xc_blank(z)]))
  } else as.character(name)
}
.xc_panel_db <- function(db,panel,categories) {
  it <- db$interaction
  if(!all(c("ligand","receptor","annotation","pathway_name") %in% names(it))) stop("Unsupported CellChatDB structure.")
  it <- it[it$annotation %in% categories,,drop=FALSE]
  if(!nrow(it)) stop("No DB interactions in configured categories.")
  rows <- lapply(seq_len(nrow(it)),function(i) {
    lig <- .xc_members(as.character(it$ligand[i]),db$complex)
    rec <- .xc_members(as.character(it$receptor[i]),db$complex)
    cfcols <- intersect(c("agonist","antagonist","co_A_receptor","co_I_receptor"),names(it))
    cof <- unique(unlist(lapply(cfcols,function(nm) .xc_members(as.character(it[[nm]][i]),db$cofactor)),use.names=FALSE))
    missing <- setdiff(c(lig,rec),panel)
    data.frame(interaction=rownames(it)[i],pathway=it$pathway_name[i],category=it$annotation[i],
               ligand_genes=paste(lig,collapse=";"),receptor_genes=paste(rec,collapse=";"),
               missing_LR_genes=paste(unique(missing),collapse=";"),missing_cofactor_genes=paste(setdiff(cof,panel),collapse=";"),
               LR_complete_on_panel=length(missing)==0L,stringsAsFactors=FALSE)
  })
  audit <- do.call(rbind,rows)
  db$interaction <- it[audit$LR_complete_on_panel,,drop=FALSE]
  list(db=db,audit=audit)
}
.xc_load_db <- function() {
  e <- new.env(parent=emptyenv())
  utils::data("CellChatDB.human",package="CellChat",envir=e)
  if(!exists("CellChatDB.human",envir=e,inherits=FALSE)) stop("CellChatDB.human could not be loaded.")
  e$CellChatDB.human
}
.xc_region_args <- function(fun,coordinates,meta,cfg) {
  a <- list(coordinates=coordinates,interaction.range=cfg$interaction_range_um,
            ratio=cfg$coordinate_ratio,tol=cfg$tol_um,k.min=cfg$k_min,
            contact.dependent=TRUE,contact.range=cfg$contact_range_um)
  if("meta" %in% names(formals(fun))) a$meta <- data.frame(group=meta$CellChat_ID,samples=meta$samples,row.names=rownames(meta))
  else if("group" %in% names(formals(fun))) a$group <- meta$CellChat_ID
  else stop("Unsupported computeRegionDistance group interface.")
  a
}
.xc_distance_check <- function(d,scale,directory) {
  if(!is.matrix(d) || nrow(d)!=ncol(d)) stop("Unexpected group-distance result.")
  utils::write.csv(d,file.path(directory,"05_group_spatial_distances_um.csv"),na="NA")
  diag(d) <- NA_real_
  vals <- d[is.finite(d)]
  if(any(vals<=0)) stop("Non-positive off-diagonal group distances. Inspect centroid/FOV data and 05_group_spatial_distances_um.csv; scale.distance cannot fix zero distances.")
  if(!length(vals)) stop("No finite off-diagonal group distances within configured spatial constraints. Inspect group sizes, spatial distances and k_min.")
  min_d <- min(vals); lower <- 1/min_d
  info <- data.frame(min_group_distance_um=min_d,scale_distance=scale,min_scaled_distance=min_d*scale,
                     minimum_scale_distance=lower,suggested_single_dataset_scale=1.5/min_d)
  .xc_csv(info,file.path(directory,"06_scale_distance_check.csv")); print(info,row.names=FALSE)
  if(min_d*scale<1) stop("scale_distance is too small. Inspect 06_scale_distance_check.csv. A value >= ",signif(lower,6),
                         " is required for this sample. For comparisons, choose ONE shared value that works for all samples and rerun consistently.")
  invisible(info)
}
.xc_probability_args <- function(cfg) list(type=cfg$mean_type,trim=cfg$trim,raw.use=TRUE,population.size=FALSE,
                                           distance.use=TRUE,interaction.range=cfg$interaction_range_um,scale.distance=cfg$scale_distance,k.min=cfg$k_min,
                                           contact.dependent=TRUE,contact.range=cfg$contact_range_um,nboot=cfg$nboot,seed.use=cfg$seed)

.xc_expression_summary <- function(m,labels) {
  labels <- droplevels(labels)
  if(ncol(m)!=length(labels)) stop("Expression summary cell count mismatch.")
  membership <- Matrix::sparseMatrix(i=seq_along(labels),j=as.integer(labels),x=1,
                                     dims=c(length(labels),nlevels(labels)))
  sizes <- as.numeric(table(labels))
  avg <- sweep(as.matrix(m %*% membership),2,sizes,"/")
  pct <- 100*sweep(as.matrix((m>0) %*% membership),2,sizes,"/")
  dimnames(avg) <- dimnames(pct) <- list(rownames(m),levels(labels))
  list(mean=avg,pct=pct)
}
.xc_long_prob <- function(prob,pval=NULL,threshold=0.05,third="pathway_name") {
  if(length(dim(prob))!=3L || dim(prob)[3]==0L) {
    d <- data.frame(source=character(),target=character(),name=character(),prob=numeric(),stringsAsFactors=FALSE)
    names(d)[3] <- third
    if(!is.null(pval)) d$pval <- numeric()
    return(d)
  }
  keep <- is.finite(prob) & prob>0
  if(!is.null(pval)) keep <- keep & is.finite(pval) & pval<threshold
  idx <- which(keep,arr.ind=TRUE); dn <- dimnames(prob)
  d <- data.frame(source=dn[[1]][idx[,1]],target=dn[[2]][idx[,2]],name=dn[[3]][idx[,3]],
                  prob=prob[idx],stringsAsFactors=FALSE)
  names(d)[3] <- third
  if(!is.null(pval)) d$pval <- pval[idx]
  d
}
.xc_finalize_network <- function(cc,threshold,
                                 pathway_fun=CellChat::computeCommunProbPathway,aggregate_fun=CellChat::aggregateNet) {
  # CellChat functions differ at p == thresh. Apply one explicit rule (p < thresh)
  # before all downstream aggregation/plots. Original probabilities are checkpointed.
  bad <- !is.finite(cc@net$pval) | cc@net$pval>=threshold | !is.finite(cc@net$prob)
  cc@net$prob[bad] <- 0
  if(any(cc@net$prob>0)) {
    cc <- pathway_fun(cc,thresh=threshold)
    # Some v2 implementations drop the pathway dimension when only one survives.
    if(length(dim(cc@netP$prob))!=3L && length(cc@netP$pathways)==1L) {
      cc@netP$prob <- array(cc@netP$prob,dim=c(dim(cc@net$prob)[1:2],1L),
                            dimnames=c(dimnames(cc@net$prob)[1:2],list(cc@netP$pathways)))
    }
  } else {
    cc@net$LRs <- character()
    cc@netP <- list(pathways=character(),prob=array(numeric(),
                                                    dim=c(dim(cc@net$prob)[1:2],0L),dimnames=c(dimnames(cc@net$prob)[1:2],list(character()))))
  }
  aggregate_fun(cc,thresh=threshold,remove.isolate=FALSE)
}
.xc_export <- function(cc,cfg,directory) {
  for(nm in c("count","weight")) utils::write.table(cc@net[[nm]],file.path(directory,paste0("Interaction_",tools::toTitleCase(nm),"_Matrix.txt")),
                                                    quote=FALSE,col.names=NA,sep="\t")
  lr <- .xc_long_prob(cc@net$prob,cc@net$pval,cfg$p_threshold,"interaction_name")
  info <- cc@LR$LRsig
  at <- match(lr$interaction_name,rownames(info))
  for(nm in intersect(c("ligand","receptor","pathway_name","annotation","interaction_name_2"),names(info))) lr[[nm]] <- info[[nm]][at]
  pw <- .xc_long_prob(cc@netP$prob,third="pathway_name")
  .xc_csv(lr,file.path(directory,"Interaction_LR_List.csv"))
  .xc_csv(pw,file.path(directory,"Interaction_Pathway_List.csv"))
  .xc_csv(lr[startsWith(lr$source,"Fibro_SC") | startsWith(lr$target,"Fibro_SC"),,drop=FALSE],
          file.path(directory,"Fibroblast_Involving_LR_List.csv"))
  levels <- levels(cc@idents)
  wide <- expand.grid(source=levels,target=levels,stringsAsFactors=FALSE)
  wide$Pair <- paste(wide$source,wide$target,sep=" -> ")
  wide <- wide[c("Pair","source","target")]
  if(length(dim(cc@netP$prob))==3L) for(p in dimnames(cc@netP$prob)[[3]]) {
    mat <- cc@netP$prob[,,p,drop=TRUE]
    wide[[p]] <- mat[cbind(match(wide$source,rownames(mat)),match(wide$target,colnames(mat)))]
  }
  .xc_csv(wide,file.path(directory,"Interaction_Pathway_Wide_Table.csv"))
  list(lr=lr,pathway=pw)
}
.xc_print_spatial <- function(p,rasterize=TRUE) {
  if(!rasterize) {print(p); return(invisible(NULL))}
  tmp <- tempfile(fileext=".png"); device <- NULL
  on.exit({
    if(!is.null(device) && device %in% grDevices::dev.list()) grDevices::dev.off(device)
    if(file.exists(tmp)) unlink(tmp)
  },add=TRUE)
  grDevices::png(tmp,width=1800,height=1800,res=180)
  device <- grDevices::dev.cur(); print(p); grDevices::dev.off(device); device <- NULL
  grid::grid.newpage(); grid::grid.raster(png::readPNG(tmp),width=grid::unit(1,"npc"),height=grid::unit(1,"npc"))
  invisible(NULL)
}
.xc_plot_all <- function(cc,tables,cfg,directory) {
  errors <- data.frame(plot=character(),pathway=character(),message=character())
  record <- function(kind,path,expr) {
    old_warn <- getOption("warn"); on.exit(options(warn=old_warn),add=TRUE); options(warn=1)
    tryCatch(force(expr),error=function(e) {
      errors <<- rbind(errors,data.frame(plot=kind,pathway=path,message=conditionMessage(e)))
      cat("[PLOT ERROR]",kind,path,conditionMessage(e),"\n")
      .xc_csv(errors,file.path(directory,"Plot_Errors.csv")); invisible(NULL)
    })
  }
  pdf_do <- function(name,width,height,fun) {
    grDevices::pdf(file.path(directory,name),width=width,height=height,useDingbats=FALSE)
    device <- grDevices::dev.cur()
    on.exit(if(device %in% grDevices::dev.list()) grDevices::dev.off(device),add=TRUE)
    fun()
  }
  levels <- levels(cc@idents); size <- as.numeric(table(cc@idents)[levels])
  .xc_csv(data.frame(CellChat_ID=levels,n_cells=size),file.path(directory,"Plot_group_sizes.csv"))
  paths <- cc@netP$pathways
  if(!is.null(cfg$pathways_to_plot)) {
    absent <- setdiff(cfg$pathways_to_plot,paths)
    if(length(absent)) cat("Requested pathways absent from inferred results:",paste(absent,collapse=", "),"\n")
    paths <- intersect(cfg$pathways_to_plot,paths)
  }
  if(!nrow(tables$lr)) {cat("No significant LR interactions; network plots skipped.\n"); return(errors)}
  record("global_network","",pdf_do("Global_Aggregated_Network.pdf",12,6,function() {
    graphics::par(mfrow=c(1,2),xpd=TRUE)
    CellChat::netVisual_circle(cc@net$count,vertex.weight=size,weight.scale=TRUE,label.edge=FALSE,title.name="Number of interactions")
    CellChat::netVisual_circle(cc@net$weight,vertex.weight=size,weight.scale=TRUE,label.edge=FALSE,title.name="Interaction weights")
  }))
  record("source_networks","",pdf_do("Global_Cluster_Separate_Network.pdf",15,15,function() {
    graphics::par(mfrow=c(3,3),mar=c(1,1,2,1))
    mat <- cc@net$weight
    for(i in seq_len(nrow(mat))) {
      one <- mat*0; one[i,] <- mat[i,]
      record("source_circle",rownames(mat)[i],CellChat::netVisual_circle(one,vertex.weight=size,weight.scale=TRUE,
                                                                         edge.weight.max=max(mat),title.name=rownames(mat)[i]))
    }
  }))
  record("signaling_role","",pdf_do("Global_Signaling_Role_Scatter.pdf",8,7,function()
    print(CellChat::netAnalysis_signalingRole_scatter(cc))))
  record("pathway_circle_pdf","",pdf_do("Pathway_Network_Circle.pdf",8,8,function() {
    graphics::par(mfrow=c(1,1),oma=c(0,0,3,0),xpd=NA)
    for(p in paths) record("circle",p,{
      mat <- cc@netP$prob[,,p]
      if(sum(mat)>0) {
        CellChat::netVisual_circle(mat,vertex.weight=size,
                                   weight.scale=TRUE,edge.weight.max=max(mat),title.name=NULL)
        graphics::mtext(p,side=3,outer=TRUE,line=0.8,cex=1.5,font=2,col="black")
      }
    })
  }))
  if(cfg$plot_spatial) record("spatial_pdf","",pdf_do("Pathway_Network_Spatial.pdf",10,10,function()
    for(p in paths) record("spatial",p,.xc_print_spatial(CellChat::netVisual_aggregate(cc,signaling=p,layout="spatial",
                                                                                       edge.width.max=2,vertex.size.max=3,alpha.image=0.15,vertex.label.cex=2,thresh=cfg$p_threshold),cfg$spatial_rasterize))))
  if(cfg$plot_chord) record("chord_pdf","",pdf_do("Pathway_Network_Chord.pdf",10,10,function()
    for(p in paths) record("chord",p,CellChat::netVisual_aggregate(cc,signaling=p,layout="chord",thresh=cfg$p_threshold))))
  if(cfg$plot_heatmap) record("heatmap_pdf","",pdf_do("Pathway_Network_Heatmap.pdf",10,10,function()
    for(p in paths) record("heatmap",p,ComplexHeatmap::draw(CellChat::netVisual_heatmap(cc,signaling=p,color.heatmap="Reds")))))
  if(cfg$plot_gene_expression && length(paths)) record("gene_expression_pdf","",{
    es <- .xc_expression_summary(cc@data.signaling,cc@idents)
    pdf_do("Pathway_Gene_Expression.pdf",max(10,0.27*length(levels)),9,function() for(p in paths) record("gene_expression",p,{
      it <- cc@DB$interaction[cc@DB$interaction$pathway_name %in% p,,drop=FALSE]
      genes <- unique(unlist(lapply(unique(c(as.character(it$ligand),as.character(it$receptor))),
                                    .xc_members,table=cc@DB$complex),use.names=FALSE))
      genes <- intersect(genes,rownames(es$mean))
      if(length(genes)) for(start in seq(1,length(genes),by=30)) {
        pagegenes <- genes[start:min(length(genes),start+29)]
        d <- expand.grid(gene=pagegenes,group=levels,stringsAsFactors=FALSE)
        idx <- cbind(match(d$gene,rownames(es$mean)),match(d$group,colnames(es$mean)))
        d$mean_log_expression <- es$mean[idx]; d$percent_detected <- es$pct[idx]
        d$gene <- factor(d$gene,levels=rev(pagegenes)); d$group <- factor(d$group,levels=levels)
        plot <- ggplot2::ggplot(d,ggplot2::aes(x=group,y=gene,size=percent_detected,color=mean_log_expression))+
          ggplot2::geom_point()+ggplot2::scale_color_gradient(low="grey90",high="#C42D48")+
          ggplot2::scale_size(range=c(0,5),limits=c(0,100))+ggplot2::theme_bw()+
          ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90,hjust=1,vjust=0.5))+
          ggplot2::labs(title=p,x=NULL,y=NULL,color="Mean log expression",size="% detected")
        print(plot)
      }
    }))
  })
  if(cfg$plot_lr_contribution) record("LR_contribution_pdf","",pdf_do("Pathway_LR_Contribution.pdf",10,9,function()
    for(p in paths) record("LR_contribution",p,print(CellChat::netAnalysis_contribution(cc,signaling=p,thresh=cfg$p_threshold)))))
  if(cfg$plot_bubble) record("bubble_pdf","",pdf_do("Global_Bubble_Plot_by_Source.pdf",max(10,length(levels)*0.3),20,function()
    for(src in levels) {
      ids <- unique(tables$lr$interaction_name[tables$lr$source==src])
      if(length(ids)) for(start in seq(1,length(ids),by=50)) record("bubble",src,print(CellChat::netVisual_bubble(cc,
                                                                                                                  sources.use=src,targets.use=levels,pairLR.use=data.frame(interaction_name=ids[start:min(length(ids),start+49)]),
                                                                                                                  remove.isolate=FALSE,font.size=8,title.name=paste(src,"LR",start,"-",min(length(ids),start+49)),thresh=cfg$p_threshold)))
    }))
  .xc_csv(errors,file.path(directory,"Plot_Errors.csv"))
  errors
}

run_xenium_cellchat <- function(cfg=cc_cfg) {
  started <- Sys.time()
  root <- path.expand(cfg$output_dir)
  directory <- file.path(root,paste0(cfg$sample_name,"_",format(started,"%Y%m%d_%H%M%S"),"_",basename(tempfile())))
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(directory)) stop("Cannot create output directory: ",directory)
  log_path <- file.path(directory,"Analysis_Log.txt")
  con <- file(log_path,"wt",encoding="UTF-8")
  old_sink <- sink.number(); old_message_sink <- sink.number(type="message")
  sink(con,split=TRUE); sink(con,type="message")
  old_warn <- getOption("warn"); old_plan <- NULL
  status <- "RUNNING"; stage <- "start"; final_rds <- ""
  progress <- function(x) {
    stage <<- x
    writeLines(c(paste("Status:",status),paste("Stage:",stage),paste("Updated:",Sys.time()),paste("Log:",log_path)),file.path(directory,"status.txt"))
    cat("\n[",format(Sys.time(),"%H:%M:%S"),"] ",x,"\n",sep=""); flush(con); flush.console()
  }
  on.exit({
    cat("\nExecution status:",status,"\nLast stage:",stage,"\nFinished:",as.character(Sys.time()),
        "\nElapsed minutes:",round(as.numeric(difftime(Sys.time(),started,units="mins")),2),
        "\nOutput:",directory,"\nAnalyzed RDS:",final_rds,"\nLog:",log_path,"\n")
    try(writeLines(c(paste("Status:",status),paste("Stage:",stage),paste("Final RDS:",final_rds)),file.path(directory,"status.txt")),silent=TRUE)
    try(print(utils::sessionInfo()),silent=TRUE)
    if(!is.null(old_plan)) try(future::plan(old_plan),silent=TRUE)
    options(warn=old_warn)
    if(old_message_sink==2L) sink(type="message") else sink(getConnection(old_message_sink),type="message")
    while(sink.number()>old_sink) sink()
    close(con)
  },add=TRUE)
  cat("XENIUM SPATIAL CELLCHAT WITH FIBROBLAST SUBCLUSTERS\nVersion:",.xc_version,"\nStarted:",as.character(started),"\nLog:",log_path,"\n")
  tryCatch(withCallingHandlers({
    progress("package_and_configuration_check")
    pkgs <- c("SeuratObject","Matrix","CellChat","ggplot2","future","ComplexHeatmap")
    if(cfg$plot_spatial && cfg$spatial_rasterize) pkgs <- c(pkgs,"png")
    for(p in pkgs) if(!requireNamespace(p,quietly=TRUE)) stop("Missing R package: ",p)
    print(vapply(pkgs,function(p) as.character(utils::packageVersion(p)),character(1)))
    .xc_check_api()
    if(!cfg$mode %in% c("analyze","plots_only")) stop("mode must be analyze or plots_only.")
    for(nm in c("coordinate_ratio","interaction_range_um","contact_range_um","scale_distance","normalization_scale"))
      if(length(cfg[[nm]])!=1L || !is.finite(cfg[[nm]]) || cfg[[nm]]<=0) stop("Invalid setting: ",nm)
    if(!is.finite(cfg$tol_um) || cfg$tol_um<0 || cfg$trim<0 || cfg$trim>=0.5 || cfg$nboot<20 ||
       cfg$k_min<1 || cfg$min_cells<0 || cfg$p_threshold<=0 || cfg$p_threshold>=1) stop("Invalid tolerance/trim/nboot/k_min/min_cells/p_threshold.")
    old_plan <- future::plan(); future::plan(future::sequential)
    options(warn=1); set.seed(cfg$seed)
    dput(cfg,file=file.path(directory,"configuration.R"))
    if(cfg$mode=="analyze") {
      path <- .xc_resolve_rds(cfg)
      cat("Annotated input RDS:",path,"\nNo cell downsampling; sequential CellChat inference.\n")
      .xc_csv(data.frame(input_rds=path,size_bytes=file.info(path)$size,mtime=as.character(file.info(path)$mtime)),file.path(directory,"00_input_RDS.csv"))
      progress("read_RDS_labels_counts_and_centroids")
      input <- .xc_read_input(path,cfg,directory)
      progress("normalize_Xenium_counts")
      data <- .xc_normalize(input$counts,cfg$normalization_scale)
      input$counts <- NULL; invisible(gc())
      progress("database_panel_coverage")
      db <- .xc_panel_db(.xc_load_db(),rownames(data),cfg$db_categories)
      .xc_csv(db$audit,file.path(directory,"04_DB_panel_coverage.csv"))
      .xc_csv(data.frame(gene=rownames(data)),file.path(directory,"04_measured_panel_genes.csv"))
      cat("DB interactions with complete measured ligand/receptor subunits:",nrow(db$db$interaction),"/",nrow(db$audit),"\n")
      if(!nrow(db$db$interaction)) stop("No complete ligand/receptor interactions covered by this panel.")
      progress("create_spatial_CellChat")
      cc <- CellChat::createCellChat(object=data,meta=input$meta,group.by="CellChat_ID",datatype="spatial",
                                     coordinates=input$coordinates,spatial.factors=data.frame(ratio=cfg$coordinate_ratio,tol=cfg$tol_um))
      cc@DB <- db$db
      cc <- CellChat::subsetData(cc)
      if(!identical(colnames(cc@data.signaling),rownames(cc@meta)) ||
         !identical(rownames(cc@images$coordinates),rownames(cc@meta))) stop("CellChat cell alignment changed unexpectedly.")
      rm(input,data,db); invisible(gc())
      cat("Signaling genes:",nrow(cc@data.signaling),"; cells:",ncol(cc@data.signaling),
          "; one dense signaling matrix (GiB):",round(as.double(nrow(cc@data.signaling))*ncol(cc@data.signaling)*8/1024^3,2),
          ". CellChat can allocate several copies internally.\n")
      progress("spatial_distance_preflight")
      fun <- CellChat::computeRegionDistance
      set.seed(cfg$seed)
      res <- do.call(fun,.xc_region_args(fun,cc@images$coordinates,cc@meta,cfg))
      d <- if(is.list(res)) res$d.spatial else res
      .xc_distance_check(d,cfg$scale_distance,directory)
      rm(res,d); invisible(gc())
      progress("identify_overexpressed_genes_and_interactions")
      cc <- CellChat::identifyOverExpressedGenes(cc)
      cc <- CellChat::identifyOverExpressedInteractions(cc)
      if(!nrow(cc@LR$LRsig)) stop("No overexpressed LR interactions remain; inspect panel coverage, expression and labels.")
      cc@options$xenium_run <- list(version=.xc_version,config=cfg,input_rds=path)
      .xc_save(cc,file.path(directory,"CellChat_pre_probability.rds"),cfg$compress_rds)
      progress("computeCommunProb_all_cells")
      set.seed(cfg$seed)
      cc <- do.call(CellChat::computeCommunProb,c(list(object=cc),.xc_probability_args(cfg)))
      .xc_save(cc,file.path(directory,"CellChat_after_probability.rds"),cfg$compress_rds)
      progress("filter_and_aggregate_communication")
      cc <- CellChat::filterCommunication(cc,min.cells=cfg$min_cells)
      cc <- .xc_finalize_network(cc,cfg$p_threshold)
      # Save inference before optional centrality/plots so their errors cannot lose the result.
      final_rds <- file.path(directory,"Xenium_CellChat_Analyzed.rds")
      centrality_error <- ""
      if(length(cc@netP$pathways)) {
        cc <- tryCatch(CellChat::netAnalysis_computeCentrality(cc,slot.name="netP"),error=function(e) {
          centrality_error <<- conditionMessage(e); cat("[CENTRALITY ERROR]",centrality_error,"\n"); cc
        })
      }
      if(nzchar(centrality_error)) writeLines(centrality_error,file.path(directory,"Centrality_Error.txt"))
      cc@options$xenium_run$centrality_error <- centrality_error
      .xc_save(cc,final_rds,cfg$compress_rds)
    } else {
      progress("read_analyzed_CellChat_RDS")
      final_rds <- normalizePath(path.expand(cfg$analyzed_rds),mustWork=TRUE)
      cc <- readRDS(final_rds)
      if(!inherits(cc,"CellChat") || is.null(cc@net$count) || is.null(cc@net$weight)) stop("Use an analyzed CellChat RDS, not an annotated Seurat RDS or pre-probability checkpoint.")
      # Use the inference threshold originally recorded for table export.
      if(!is.null(cc@options$xenium_run$config$p_threshold)) cfg$p_threshold <- cc@options$xenium_run$config$p_threshold
    }
    progress("export_tables")
    tables <- .xc_export(cc,cfg,directory)
    progress("plot_networks_and_pathways")
    plot_errors <- .xc_plot_all(cc,tables,cfg,directory)
    centrality_error <- cc@options$xenium_run$centrality_error
    status <- if(nrow(plot_errors) || (!is.null(centrality_error) && nzchar(centrality_error))) "SUCCESS_WITH_PLOT_ERRORS" else
      if(!nrow(tables$lr)) "SUCCESS_NO_SIGNIFICANT_INTERACTIONS" else "SUCCESS"
    progress("completed")
    invisible(list(status=status,output_dir=directory,rds=final_rds,log=log_path))
  },message=function(m) {
    cat("[MESSAGE]",conditionMessage(m),"\n"); flush(con); tryInvokeRestart("muffleMessage")
  },warning=function(w) {
    cat("[WARNING]",conditionMessage(w),"\n"); flush(con); tryInvokeRestart("muffleWarning")
  }),error=function(e) {
    status <<- "FAILED"; cat("\nERROR at:",stage,"\nMessage:",conditionMessage(e),"\n")
    if(!is.null(conditionCall(e))) {
      call_text <- deparse(conditionCall(e),width.cutoff=100)
      cat("Call:",paste(head(call_text,5L),collapse="\n"),if(length(call_text)>5L) "\n[call truncated]" else "","\n")
    }
    flush(con); stop(e)
  })
}

if(isTRUE(getOption("xenium.cellchat.autorun",TRUE))) {
  xenium_cellchat_result <- run_xenium_cellchat(cc_cfg)
}
