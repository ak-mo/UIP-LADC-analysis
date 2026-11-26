
sample_ids <- c(
  "IST_ST_1T_IP", "IST_ST_2T_IP", "IST_ST_5T_IP", "IST_ST_6T_IP",
  "TMDU_004T_IP", "TMDU_008T_IP", "TMDU_009T_IP", "TMDU_010T_IP"
)
resolutions <- c(0.2, 0.4, 0.6, 0.8, 1)
chosen_resolution <- 0.6
seed <- 1234L

run_analysis <- function(rds_dir, selection_csv, output_root) {
  if (!file.exists(selection_csv)) stop("Supply the completed per-case cluster selection CSV.")
  selection <- read_selection(selection_csv)
  packages <- c("Seurat", "SeuratObject", "Matrix", "harmony", "irlba", "uwot", "future",
                "ggplot2", "scattermore", "digest")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
  has_presto <- requireNamespace("presto", quietly = TRUE)
  if (utils::packageVersion("Seurat") < "5.0.0") stop("Seurat 5 or later is required.")
  old_options <- options(Seurat.object.assay.version = "v5")
  on.exit(options(old_options), add = TRUE)
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  set.seed(seed)
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  directory <- tempfile("fibroblast_run_", tmpdir = output_root)
  if (!dir.create(directory)) stop("Could not create ", directory)
  message("Output: ", directory)
  utils::write.csv(selection, file.path(directory, "00_selected_clusters.csv"), row.names = FALSE)
  versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1))
  versions["presto"] <- if (has_presto) as.character(utils::packageVersion("presto")) else "not_installed"
  utils::write.csv(data.frame(package = names(versions), version = unname(versions)),
                   file.path(directory, "package_versions.csv"), row.names = FALSE)

  # 1. Extract all cells in the selected clusters of each case and merge their counts.
  files <- list.files(rds_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
  objects <- setNames(vector("list", length(sample_ids)), sample_ids)
  for (sid in sample_ids) {
    path <- files[grepl(paste0("^", sid, "(_|\\.|$)"), basename(files))]
    if (length(path) != 1L) stop(sid, ": expected one input RDS, found ", length(path))
    objects[[sid]] <- extract_candidates(path, sid, selection$cluster[selection$sample_id == sid])
  }
  genes <- rownames(objects[[1]][["Xenium"]])
  stopifnot(all(vapply(objects, function(x) setequal(rownames(x[["Xenium"]]), genes), logical(1))))
  per_case <- vapply(objects, ncol, integer(1))
  fibro <- merge(x = objects[[1]], y = objects[-1], add.cell.ids = names(objects),
                 merge.data = FALSE, project = "Xenium5K_Fibroblast_AllCells")
  rm(objects)
  invisible(gc())
  stopifnot(ncol(fibro) == sum(per_case))
  SeuratObject::DefaultAssay(fibro) <- "Xenium"
  layers <- SeuratObject::Layers(fibro[["Xenium"]], search = "^counts($|\\.)")
  if (length(layers) == 1L) {
    fibro[["Xenium"]] <- split(fibro[["Xenium"]], f = fibro$sample_id, layers = "counts")
  }
  cell_ids <- colnames(fibro)
  source_keys <- paste(fibro$sample_id, fibro$original_cell_id, sep = "\t")
  utils::write.csv(data.frame(sample_id = names(per_case), n_candidates = unname(per_case)),
                   file.path(directory, "01_candidate_cell_counts_by_sample.csv"), row.names = FALSE)

  # 2. Log normalize each case, choose consensus variable features and fit sparse PCA.
  fibro <- Seurat::NormalizeData(fibro, assay = "Xenium", normalization.method = "LogNormalize",
                                scale.factor = 10000, verbose = TRUE)
  fibro <- Seurat::FindVariableFeatures(fibro, assay = "Xenium", selection.method = "vst",
                                       nfeatures = min(3000L, nrow(fibro[["Xenium"]])), verbose = TRUE)
  features <- SeuratObject::VariableFeatures(fibro[["Xenium"]])
  for (layer in c("counts", "data")) {
    layers <- SeuratObject::Layers(fibro[["Xenium"]], search = paste0("^", layer, "($|\\.)"))
    if (!identical(layers, layer)) {
      fibro[["Xenium"]] <- SeuratObject::JoinLayers(fibro[["Xenium"]], layers = layer, new = layer)
    }
    m <- SeuratObject::LayerData(fibro[["Xenium"]], layer = layer)
    stopifnot(inherits(m, "dgCMatrix"), identical(colnames(m), cell_ids))
    rm(m)
  }
  SeuratObject::VariableFeatures(fibro[["Xenium"]]) <- features
  fit <- fit_sparse_pca(SeuratObject::LayerData(fibro[["Xenium"]], layer = "data")[features, , drop = FALSE])
  fibro[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = fit$embeddings,
    loadings = fit$loadings, stdev = fit$stdev, key = "PC_", assay = "Xenium")
  SeuratObject::VariableFeatures(fibro[["Xenium"]]) <- rownames(fit$loadings)
  utils::write.csv(data.frame(gene = rownames(fit$loadings), mean_log_expression = fit$center,
                              sd_log_expression = fit$scale), file.path(directory, "02_PCA_features.csv"),
                   row.names = FALSE)
  utils::write.csv(data.frame(gene = fit$excluded, reason = rep("Zero variance", length(fit$excluded))),
                   file.path(directory, "02_PCA_excluded_features.csv"), row.names = FALSE)
  fibro@misc$Xenium_normalization <- list(method = "LogNormalize", scale_factor = 10000, all_cells = TRUE)
  fibro@misc$PCA_normalization <- list(method = "LogNormalize + implicitly scaled sparse PCA",
    assay_used_for_fitting = "Xenium", scale_factor = 10000, features = rownames(fit$loadings),
    center = fit$center, scale = fit$scale, clipping = FALSE, all_cells = TRUE, iterations = fit$iterations)
  rm(fit)
  invisible(gc())

  # 3. Correct PCs 1-30 by case, construct the SNN graph and retain each resolution.
  set.seed(seed + 1L)
  fibro <- run_case_harmony(fibro)
  set.seed(seed + 2L)
  fibro <- Seurat::FindNeighbors(fibro, reduction = "integrated.harmony", dims = 1:30,
    k.param = 30L, nn.method = "annoy", n.trees = 50L, prune.SNN = 1/15,
    graph.name = c("fibro_nn", "fibro_snn"), verbose = TRUE)
  fibro[["fibro_nn"]] <- NULL
  for (res in resolutions) {
    fibro <- Seurat::FindClusters(fibro, graph.name = "fibro_snn", algorithm = 1L,
                                  resolution = res, random.seed = seed, verbose = TRUE)
  }
  fibro$fibro_cluster <- as.character(fibro@meta.data[[paste0("fibro_snn_res.", chosen_resolution)]])
  SeuratObject::Idents(fibro) <- "fibro_cluster"

  # 4. Compute UMAP from the corrected coordinates and export the candidate partition.
  set.seed(seed + 3L)
  e <- SeuratObject::Embeddings(fibro[["integrated.harmony"]])
  u <- uwot::umap(e, n_neighbors = 30L, n_components = 2L, metric = "cosine", min_dist = 0.3,
    n_epochs = 200L, init = "pca", init_sdev = 1e-4, nn_method = "annoy", n_trees = 50L,
    n_threads = 2L, n_sgd_threads = 1L, ret_model = FALSE, verbose = TRUE)
  stopifnot(nrow(u) == nrow(e))
  rownames(u) <- rownames(e)
  colnames(u) <- c("harmonyUMAP_1", "harmonyUMAP_2")
  fibro[["umap.harmony"]] <- SeuratObject::CreateDimReducObject(
    embeddings = u, key = "harmonyUMAP_", assay = "Xenium")
  rm(e, u)
  stopifnot(identical(colnames(fibro), cell_ids),
            identical(paste(fibro$sample_id, fibro$original_cell_id, sep = "\t"), source_keys))
  fibro <- apply_annotation_table(fibro, directory)
  path <- file.path(directory, "Xenium5K_8sample_fibroblast_integrated_reclustered.rds")
  save_result(fibro, path)
  for (field in intersect(c("fibro_cluster", "sample_id", "region"), names(fibro@meta.data))) {
    p <- Seurat::DimPlot(fibro, reduction = "umap.harmony", group.by = field,
                         raster = TRUE, label = field == "fibro_cluster")
    ggplot2::ggsave(file.path(directory, paste0("04_UMAP_", field, ".pdf")), p, width = 9, height = 7)
  }
  write_cluster_summaries(fibro, directory)
  test_cluster_markers(fibro, directory)
  writeLines(capture.output(utils::sessionInfo()), file.path(directory, "sessionInfo.txt"))
  invisible(path)
}

# Supporting functions

save_result <- function(object, path) {
  temporary <- tempfile(tmpdir = dirname(path), fileext = ".partial")
  saveRDS(object, temporary, compress = FALSE)
  if (!file.rename(temporary, path)) stop("Could not finalize RDS; completed file: ", temporary)
}

read_selection <- function(path) {
  tab <- utils::read.csv(path, colClasses = "character", check.names = FALSE)
  required <- c("sample_id", "cluster", "include")
  if (!all(required %in% names(tab))) stop("Selection CSV requires: ", paste(required, collapse = ", "))
  tab$sample_id <- trimws(tab$sample_id)
  tab$cluster <- trimws(tab$cluster)
  flags <- tolower(trimws(ifelse(is.na(tab$include), "", tab$include)))
  if (any(!flags %in% c("", "true", "t", "1", "yes", "y", "false", "f", "0", "no", "n"))) {
    stop("Invalid include flag in selection CSV. Use TRUE or FALSE.")
  }
  tab <- tab[flags %in% c("true", "t", "1", "yes", "y"), required, drop = FALSE]
  if (anyNA(tab$sample_id) || anyNA(tab$cluster) || any(tab$cluster == "")) stop("Blank selection IDs.")
  if (!setequal(unique(tab$sample_id), sample_ids)) stop("Select clusters for every configured sample, and no others.")
  tab <- unique(tab[, c("sample_id", "cluster"), drop = FALSE])
  tab <- tab[order(tab$sample_id, tab$cluster), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

extract_candidates <- function(path, sid, selected_clusters) {
  object <- readRDS(path)
  md <- object@meta.data
  assay <- object[["Xenium"]]
  stopifnot(!anyDuplicated(rownames(md)), "seurat_clusters" %in% names(md))
  labels <- as.character(md$seurat_clusters)
  stopifnot(!anyNA(labels), length(selected_clusters) > 0L, all(selected_clusters %in% labels))
  keep <- rownames(md)[labels %in% selected_clusters]
  layers <- SeuratObject::Layers(assay, search = "^counts($|\\.)")
  if (!length(layers)) stop(sid, ": no raw counts layer.")
  parts <- list()
  for (layer in layers) {
    m <- SeuratObject::LayerData(assay, layer = layer)
    in_layer <- intersect(keep, colnames(m))
    if (!length(in_layer)) next
    m <- m[, in_layer, drop = FALSE]
    if (!inherits(m, "sparseMatrix")) stop(sid, ": raw counts must be sparse.")
    parts[[layer]] <- m
  }
  if (!length(parts)) stop(sid, ": candidates absent from raw counts.")
  ids <- unlist(lapply(parts, colnames), use.names = FALSE)
  if (anyDuplicated(ids) || !setequal(ids, keep)) stop(sid, ": overlapping/missing count-layer cells.")
  genes <- rownames(parts[[1]])
  if (anyNA(genes) || anyDuplicated(genes)) stop(sid, ": invalid gene names.")
  for (j in seq_along(parts)) {
    if (!setequal(rownames(parts[[j]]), genes)) stop(sid, ": panels differ between count layers.")
    parts[[j]] <- parts[[j]][genes, , drop = FALSE]
  }
  counts <- if (length(parts) == 1L) parts[[1]] else do.call(cbind, unname(parts))
  counts <- counts[, keep, drop = FALSE]
  md <- md[keep, , drop = FALSE]
  md$sample_id <- sid
  md$original_cell_id <- keep
  md$original_cluster <- as.character(md$seurat_clusters)
  if (any(Matrix::colSums(counts) == 0)) stop(sid, ": selected cell with zero counts.")
  rm(object, assay, parts, m)
  invisible(gc())
  obj <- SeuratObject::CreateSeuratObject(counts = counts, assay = "Xenium",
    meta.data = md, project = sid, min.cells = 0, min.features = 0)
  stopifnot(identical(colnames(obj), keep), setequal(rownames(obj[["Xenium"]]), genes))
  obj
}

fit_sparse_pca <- function(x) {
  # x: genes x ALL cells, normalized sparse data. Do not use as.matrix/scale.
  if (!inherits(x, "dgCMatrix")) stop("PCA input must remain a sparse dgCMatrix.")
  if (any(!is.finite(x@x)) || ncol(x) < 3L) stop("Invalid normalized PCA input.")
  n <- ncol(x)
  center <- Matrix::rowMeans(x)
  squared <- x
  squared@x <- squared@x^2
  variance <- (Matrix::rowSums(squared) - n * center^2) / (n - 1)
  rm(squared)
  keep <- is.finite(variance) & variance > .Machine$double.eps
  excluded <- rownames(x)[!keep]
  if (min(sum(keep), n) <= 40L + 1L) stop("Too few variable genes/cells for configured npcs.")
  x <- x[keep, , drop = FALSE]
  center <- center[keep]
  scale <- sqrt(variance[keep])
  genes <- rownames(x)
  cells <- colnames(x)
  a <- methods::as(Matrix::t(x), "dgCMatrix")
  rm(x)
  invisible(gc())
  set.seed(seed)
  fit <- withCallingHandlers(
    irlba::irlba(a, nv = 40L, nu = 40L,
                center = as.numeric(center), scale = as.numeric(scale),
                work = min(40L + 20L, min(dim(a)) - 1L),
                maxit = 1000L, tol = 1e-5, verbose = TRUE),
    warning = function(w) {
      if (grepl("did not converge|failed to converge", conditionMessage(w), ignore.case = TRUE)) {
        stop("Sparse PCA did not converge. Review the PCA input and convergence settings.",
             call. = FALSE)
      }
    })
  rm(a)
  if (any(!is.finite(fit$d)) || any(!is.finite(fit$u)) || any(!is.finite(fit$v))) {
    stop("Non-finite sparse PCA result.")
  }
  embeddings <- sweep(fit$u, 2L, fit$d, "*")
  loadings <- fit$v
  rownames(embeddings) <- cells
  rownames(loadings) <- genes
  colnames(embeddings) <- colnames(loadings) <- paste0("PC_", seq_len(40L))
  list(embeddings = embeddings, loadings = loadings, stdev = fit$d / sqrt(n - 1),
       center = setNames(as.numeric(center), genes), scale = setNames(as.numeric(scale), genes),
       excluded = excluded, iterations = fit$iter)
}

run_case_harmony <- function(object) {
  pca <- SeuratObject::Embeddings(object[["pca"]])[, seq_len(30L), drop = FALSE]
  meta <- data.frame(sample_id = as.character(object@meta.data[rownames(pca), "sample_id"]),
                     row.names = rownames(pca))
  if (anyNA(meta$sample_id) || length(unique(meta$sample_id)) < 2L) stop("Invalid Harmony batch labels.")
  # Matrix API avoids passing a multi-GB expression object through Harmony.
  # Inspect exact formals: Harmony releases differ in max_iter/.options support.
  fun <- utils::getS3method("RunHarmony", "default", envir = asNamespace("harmony"))
  f <- names(formals(fun))
  args <- list(data_mat = pca, meta_data = meta, vars_use = "sample_id",
               theta = 2, lambda = 1,
               nclust = min(100L, max(2L, floor(nrow(pca) / 30))),
               return_object = FALSE, verbose = TRUE)
  if ("max_iter" %in% f) args$max_iter <- 20L else
    if ("max.iter.harmony" %in% f) args$max.iter.harmony <- 20L else
      stop("Unsupported Harmony iteration API; inspect package version.")
  if ("ncores" %in% f) args$ncores <- 1L
  if (".options" %in% f && exists("harmony_options", envir = asNamespace("harmony"), inherits = FALSE)) {
    option_fun <- get("harmony_options", envir = asNamespace("harmony"))
    if (!"block.size" %in% names(formals(option_fun))) stop("Unsupported harmony_options API.")
    args$.options <- option_fun(block.size = 0.05)
  } else if ("block.size" %in% f) {
    args$block.size <- 0.05
  } else stop("Unsupported Harmony block API; no ignored arguments supplied.")
  cat("Harmony input:", nrow(pca), "cells x", ncol(pca), "PCs; nclust:", args$nclust, "\n")
  corrected <- do.call(fun, args)
  if (identical(dim(corrected), rev(dim(pca)))) corrected <- t(corrected)
  if (!identical(dim(corrected), dim(pca))) stop("Unexpected Harmony output dimensions.")
  # The matrix API preserves input cell order; enforce names when supplied.
  if (!is.null(rownames(corrected))) {
    if (!setequal(rownames(corrected), rownames(pca))) stop("Unexpected Harmony cell names.")
    corrected <- corrected[rownames(pca), , drop = FALSE]
  }
  rownames(corrected) <- rownames(pca)
  colnames(corrected) <- paste0("harmony_", seq_len(ncol(corrected)))
  object[["integrated.harmony"]] <- SeuratObject::CreateDimReducObject(
    embeddings = corrected, key = "harmony_", assay = "Xenium")
  object
}

test_cluster_markers <- function(object, directory) {
  data <- SeuratObject::LayerData(object[["Xenium"]], layer = "data")
  labels <- as.character(object$fibro_cluster)
  if (length(labels) != ncol(object) || anyNA(labels)) stop("Missing cluster labels before marker testing.")
  names(labels) <- colnames(object)
  groups <- sort(unique(labels))
  features <- rownames(data)
  blocks <- split(features, ceiling(seq_along(features) / 128L))
  results <- list()
  skipped <- list()
  # Gene blocking bounds test matrices even if an installed Wilcoxon backend
  # internally densifies its input. Cell counts are never limited.
  for (b in seq_along(blocks)) {
    message("Marker block ", b, " of ", length(blocks))
    genes <- blocks[[b]]
    assay <- SeuratObject::CreateAssayObject(data = data[genes, , drop = FALSE])
    for (k in seq_along(groups)) {
      cl <- groups[[k]]
      cells1 <- names(labels)[labels == cl]
      cells2 <- names(labels)[labels != cl]
      if (min(length(cells1), length(cells2)) < 3L) {
        skipped[[cl]] <- data.frame(cluster = cl, reason = "Fewer than 3 cells in a test group")
        next
      }
      result <- Seurat::FindMarkers(
        object = assay, slot = "data", cells.1 = cells1, cells.2 = cells2,
        features = genes, test.use = "wilcox", only.pos = TRUE,
        min.pct = 0.10, logfc.threshold = 0.15,
        max.cells.per.ident = Inf, densify = FALSE, random.seed = 1234L, verbose = FALSE
      )
      if (nrow(result)) {
        result$gene <- rownames(result)
        result$cluster <- cl
        # Correct over the ENTIRE measured panel, never just this gene block.
        result$p_val_adj <- stats::p.adjust(result$p_val, method = "bonferroni", n = length(features))
        rownames(result) <- NULL
      }
      if (nrow(result)) results[[paste(b, k)]] <- result
    }
    rm(assay)
    invisible(gc())
  }
  empty <- data.frame(p_val = numeric(), avg_log2FC = numeric(), pct.1 = numeric(),
                      pct.2 = numeric(), p_val_adj = numeric(), gene = character(), cluster = character())
  out <- if (length(results)) do.call(rbind, results) else empty
  if (nrow(out)) out <- out[order(out$cluster, out$p_val, -out$avg_log2FC), , drop = FALSE]
  utils::write.csv(out, file.path(directory, "08_all_tested_positive_markers.csv"), row.names = FALSE)
  selected <- out[!is.na(out$p_val) & out$p_val < 0.01, , drop = FALSE]
  utils::write.csv(selected, file.path(directory, "08_fibroblast_cluster_markers_cell_level.csv"), row.names = FALSE)
  utils::write.csv(if (length(skipped)) do.call(rbind, skipped) else
                    data.frame(cluster = character(), reason = character()),
                  file.path(directory, "08_marker_groups_not_testable.csv"), row.names = FALSE)
  invisible(NULL)
}

apply_annotation_table <- function(object, directory) {
  clusters <- sort(unique(as.character(object$fibro_cluster)))
  cluster_hash <- digest::digest(list(colnames(object), as.character(object$fibro_cluster)))
  path <- file.path(directory, "12_cluster_annotation_manual.csv")
  if (!file.exists(path)) {
    utils::write.csv(data.frame(fibro_cluster = clusters, fibro_subtype = "",
                                cluster_hash = cluster_hash, notes = ""),
                      path, row.names = FALSE)
  }
  tab <- utils::read.csv(path, colClasses = "character", check.names = FALSE)
  if (!all(c("fibro_cluster", "fibro_subtype", "cluster_hash") %in% names(tab)) ||
      anyDuplicated(tab$fibro_cluster) || !setequal(tab$fibro_cluster, clusters) ||
      anyNA(tab$cluster_hash) || any(tab$cluster_hash != cluster_hash)) {
    stop("Annotation CSV belongs to another cluster partition or has invalid/duplicate IDs: ", path)
  }
  map <- setNames(trimws(tab$fibro_subtype), tab$fibro_cluster)
  labels <- unname(map[as.character(object$fibro_cluster)])
  labels[is.na(labels) | labels == ""] <- NA_character_
  object$fibro_subtype <- labels
  utils::write.csv(data.frame(
    integrated_cell_id = colnames(object), original_cell_id = object$original_cell_id,
    sample_id = object$sample_id, original_cluster = object$original_cluster,
    fibro_cluster = object$fibro_cluster, fibro_subtype = object$fibro_subtype
  ), file.path(directory, "13_cell_level_fibroblast_labels.csv"), row.names = FALSE)
  object
}

reference_markers <- function() list(
  Pan_fibroblast = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL6A1", "PDGFRA"),
  Resident_fibroblast = c("PI16", "DPT", "COL15A1", "CFD", "APOD", "C7", "PDGFRA"),
  CTHRC1_myCAF = c("CTHRC1", "POSTN", "COL11A1", "MMP11", "FAP", "COL1A1", "ACTA2"),
  CTHRC1_WNT5A_myCAF = c("CTHRC1", "WNT5A", "POSTN", "COL11A1", "MMP11", "ACTA2"),
  iCAF = c("IL6", "CXCL12", "CXCL14", "CFD", "C7", "APOD", "CCL2"),
  apCAF = c("CD74", "HLA-DRA", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1"),
  Contractile = c("ACTA2", "TAGLN", "MYL9", "TPM2", "CALD1"),
  Pericyte = c("RGS5", "CSPG4", "MCAM", "PDGFRB", "NOTCH3", "KCNJ8"),
  Smooth_muscle = c("MYH11", "ACTG2", "CNN1", "DES", "LMOD1"),
  Epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "SFTPB", "NKX2-1"),
  Endothelial = c("PECAM1", "VWF", "EMCN", "KDR"),
  Immune = c("PTPRC", "CD3D", "CD68", "LST1", "C1QC")
)

summarize_expression <- function(object, genes, group_col, assay) {
  present <- intersect(genes, rownames(object[[assay]]))
  if (!length(present)) return(data.frame())
  m <- SeuratObject::LayerData(object[[assay]], layer = "data")[present, , drop = FALSE]
  labels <- as.character(object@meta.data[colnames(m), group_col])
  if (anyNA(labels)) stop("Missing groups in expression summary.")
  groups <- sort(unique(labels))
  membership <- Matrix::sparseMatrix(i = seq_along(labels), j = match(labels, groups),
                       x = 1, dims = c(length(labels), length(groups)))
  sizes <- tabulate(match(labels, groups), nbins = length(groups))
  log_average <- sweep(as.matrix(m %*% membership), 2, sizes, "/")
  linear_average <- sweep(as.matrix(expm1(m) %*% membership), 2, sizes, "/")
  percent <- 100 * sweep(as.matrix((m > 0) %*% membership), 2, sizes, "/")
  # Only gene x group matrices are densified; never gene x all-cell counts.
  do.call(rbind, lapply(seq_along(groups), function(k) data.frame(
    cluster = groups[[k]], gene = present, n_cells = sizes[[k]],
    average_log_normalized_expression = log_average[, k],
    average_normalized_expression = linear_average[, k],
    percent_expressing = percent[, k], row.names = NULL)))
}

plot_marker_expression <- function(summary, genes, path, title) {
  if (!nrow(summary)) return(invisible(NULL))
  summary$gene <- factor(summary$gene, levels = intersect(genes, unique(summary$gene)))
  summary$z <- ave(log1p(summary$average_normalized_expression), summary$gene, FUN = function(v) {
    s <- stats::sd(v)
    if (!is.finite(s) || s == 0) rep(0, length(v)) else pmax(-2.5, pmin(2.5, (v - mean(v)) / s))
  })
  p <- ggplot2::ggplot(summary, ggplot2::aes(x = gene, y = cluster)) +
    ggplot2::geom_point(ggplot2::aes(size = percent_expressing, colour = z)) +
    ggplot2::scale_size_area(max_size = 6, limits = c(0, 100), name = "% detected") +
    ggplot2::scale_colour_gradient2(low = "#4575B4", mid = "white", high = "#D73027",
                                  limits = c(-2.5, 2.5), name = "Mean expression\nz-score") +
    ggplot2::theme_bw() + ggplot2::labs(x = NULL, y = "Cluster", title = title) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8))
  ggplot2::ggsave(path, p, width = max(12, 0.25 * length(levels(summary$gene))),
                 height = max(5, 0.28 * length(unique(summary$cluster)) + 2), limitsize = FALSE)
}

write_cluster_summaries <- function(object, directory) {
  tab <- as.data.frame(table(cluster = object$fibro_cluster, sample_id = object$sample_id))
  tab$fraction_within_cluster <- tab$Freq / ave(tab$Freq, tab$cluster, FUN = sum)
  tab$fraction_within_sample <- tab$Freq / ave(tab$Freq, tab$sample_id, FUN = sum)
  utils::write.csv(tab, file.path(directory, "07_cluster_composition_by_sample.csv"), row.names = FALSE)
  genes <- unique(unlist(reference_markers(), use.names = FALSE))
  present <- intersect(genes, rownames(object[["Xenium"]]))
  utils::write.csv(data.frame(missing_from_xenium_panel = setdiff(genes, present)),
                   file.path(directory, "09_marker_genes_missing_from_Xenium.csv"), row.names = FALSE)
  s <- summarize_expression(object, present, "fibro_cluster", "Xenium")
  utils::write.csv(s, file.path(directory, "11_marker_expression_by_cluster.csv"), row.names = FALSE)
  plot_marker_expression(s, present, file.path(directory, "10_fibroblast_annotation_DotPlot.pdf"),
              "Fibroblast-lineage candidates: all cells")
}

apply_saved_annotations <- function(path) {
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Install Seurat to load the integrated RDS.")
  directory <- dirname(normalizePath(path, mustWork = TRUE))
  fibro <- apply_annotation_table(readRDS(path), directory)
  save_result(fibro, file.path(directory, "Xenium5K_8sample_fibroblast_annotated.rds"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 2L && identical(args[1], "annotate")) {
    apply_saved_annotations(args[2])
  } else {
    if (length(args) != 3L) stop("Usage: Rscript xenium5k_fibroblast_integration.R RDS_DIR SELECTION_CSV OUTPUT_DIR")
    run_analysis(args[1], args[2], args[3])
  }
}
