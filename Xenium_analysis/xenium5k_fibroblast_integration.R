# Default: source() starts exactly one run. Set FALSE to load functions only.
XENIUM_AUTORUN <- getOption("xenium.autorun", TRUE)
# For resuming, replace NULL with an absolute checkpoint path (keep quotes).
XENIUM_RESUME_FROM <- getOption("xenium.resume_from", NULL)

xenium_config <- function() {
  root <- path.expand("~/Desktop/xenium5k_new/fibroblast_8sample_integration")
  list(
    rds_dir = "/Volumes/G-DRIVE/Spatial transcriptomics/Xenium5k_new/rds_file_post_merged/",
    output_root = root,
    sample_ids = c(
      "IST_ST_1T_IP", "IST_ST_2T_IP", "IST_ST_5T_IP", "IST_ST_6T_IP",
      "TMDU_004T_IP", "TMDU_008T_IP", "TMDU_009T_IP", "TMDU_010T_IP"
    ),
    assay = "Xenium",
    selection_mode = "clusters", # "clusters" or "metadata"
    selection_file = file.path(root, "00_fibroblast_cluster_selection.csv"),
    cluster_column = "seurat_clusters",
    celltype_column = "celltype_final", # only used with selection_mode="metadata"
    fibro_labels = c("Fibroblast", "Myofibroblast", "CAF", "myCAF", "iCAF",
                     "Resident fibroblast"),
    region_column = "region", # missing column is allowed
    seed = 1234L,
    expected_ram_gib = 128,
    mac_vector_heap_gib = 96, # macOS only; not a process/RSS allocation limit
    n_variable_features = 3000L,
    normalization_scale_factor = 10000,
    pca_maxit = 1000L,
    pca_work_extra = 20L,
    pca_tolerance = 1e-5,
    npcs = 40L,
    dims = 1:30,
    harmony_theta = 2,
    harmony_lambda = 1, # explicit: do not switch silently to automatic lambda
    harmony_nclust = 100L, # internal soft clusters, NOT the final subtype count
    harmony_max_iter = 20L,
    harmony_block_size = 0.05, # update fraction, NOT a bound on total memory
    k_param = 30L,
    annoy_trees = 50L,
    prune_snn = 1/15,
    resolutions = c(0.2, 0.4, 0.6, 0.8, 1),
    chosen_resolution = 0.6,
    umap_neighbors = 30L,
    umap_min_dist = 0.3,
    umap_epochs = 200L,
    umap_threads = 2L, # native threads; no duplicate R worker processes
    marker_gene_block = 128L, # every block uses EVERY cell
    marker_min_pct = 0.10,
    marker_logfc_threshold = 0.15,
    marker_return_p = 0.01
  )
}

.xf_version <- "all_cells_128gb_v3_sparse_logpca"
.xf_logging_revision <- "2026-09-07-autostart-logging"
.xf_stages <- c("merged", "lognormalized", "pca", "harmony", "neighbors", "clusters", "umap", "normalized")

.xf_marker_sets <- function() list(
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

.xf_require <- function() {
  packages <- c("Seurat", "SeuratObject", "Matrix", "harmony", "irlba",
                "uwot", "future", "ggplot2", "scattermore", "digest")
  absent <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop(
    "Missing packages. Install before running:\ninstall.packages(c(",
    paste(sprintf('"%s"', absent), collapse = ", "), "))", call. = FALSE
  )
  if (utils::packageVersion("Seurat") < "5.0.0") stop("Seurat >= 5.0 is required.")
  versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1))
  # Installing Presto between runs changes the Wilcoxon backend; do not mix
  # marker caches produced by different backends.
  versions["presto"] <- if (requireNamespace("presto", quietly = TRUE))
    as.character(utils::packageVersion("presto")) else "not_installed"
  versions
}

.xf_validate_config <- function(cfg) {
  if (!all(names(xenium_config()) %in% names(cfg))) stop("Incomplete configuration.")
  if (length(cfg$sample_ids) < 2L || anyDuplicated(cfg$sample_ids) ||
      anyNA(cfg$sample_ids) || any(!grepl("^[A-Za-z0-9_]+$", cfg$sample_ids))) {
    stop("sample_ids must contain at least two unique alphanumeric/underscore IDs.")
  }
  if (!cfg$selection_mode %in% c("clusters", "metadata")) stop("Invalid selection_mode.")
  positive <- c("seed", "npcs", "n_variable_features", "pca_maxit", "pca_work_extra",
                "harmony_nclust", "harmony_max_iter", "k_param", "annoy_trees",
                "umap_neighbors", "umap_epochs", "umap_threads", "marker_gene_block")
  for (nm in positive) {
    x <- cfg[[nm]]
    if (length(x) != 1L || !is.finite(x) || x < 1 || x != floor(x)) {
      stop(nm, " must be a positive integer.")
    }
  }
  if (length(cfg$dims) < 2L || anyNA(cfg$dims) || any(cfg$dims != floor(cfg$dims)) ||
      anyDuplicated(cfg$dims) || min(cfg$dims) < 1 || max(cfg$dims) > cfg$npcs) {
    stop("dims must be unique PC indices between 1 and npcs.")
  }
  if (!length(cfg$resolutions) || any(!is.finite(cfg$resolutions)) ||
      any(cfg$resolutions <= 0) || anyDuplicated(cfg$resolutions) ||
      !cfg$chosen_resolution %in% cfg$resolutions) stop("Invalid clustering resolutions.")
  if (cfg$harmony_theta < 0 || cfg$harmony_lambda <= 0 ||
      cfg$harmony_block_size <= 0 || cfg$harmony_block_size > 1) stop("Invalid Harmony settings.")
  if (cfg$marker_min_pct < 0 || cfg$marker_min_pct > 1 ||
      cfg$marker_return_p <= 0 || cfg$marker_return_p > 1) stop("Invalid marker settings.")
  if (cfg$mac_vector_heap_gib <= 0 ||
      cfg$mac_vector_heap_gib >= cfg$expected_ram_gib) stop("Leave RAM outside the vector heap.")
  for (nm in c("normalization_scale_factor", "pca_tolerance")) {
    if (length(cfg[[nm]]) != 1L || !is.finite(cfg[[nm]]) || cfg[[nm]] <= 0) {
      stop(nm, " must be finite and positive.")
    }
  }
  invisible(TRUE)
}

.xf_inputs <- function(cfg) {
  if (!dir.exists(cfg$rds_dir)) stop("RDS directory does not exist: ", cfg$rds_dir)
  files <- list.files(cfg$rds_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
  paths <- vapply(cfg$sample_ids, function(sid) {
    hits <- files[grepl(paste0("^", sid, "(_|\\.|$)"), basename(files))]
    if (length(hits) != 1L) stop(sid, ": expected one matching RDS; found ",
                                length(hits), "\n", paste(hits, collapse = "\n"))
    normalizePath(hits, mustWork = TRUE)
  }, character(1))
  fi <- file.info(paths)
  data.frame(sample_id = cfg$sample_ids, rds_file = unname(paths),
             size_bytes = fi$size, mtime = as.numeric(fi$mtime), stringsAsFactors = FALSE)
}

.xf_selection <- function(cfg) {
  if (cfg$selection_mode == "metadata") return(NULL)
  if (!file.exists(cfg$selection_file)) return(NULL)
  tab <- utils::read.csv(cfg$selection_file, colClasses = "character", check.names = FALSE)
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
  if (!setequal(unique(tab$sample_id), cfg$sample_ids)) stop("Select clusters for every configured sample, and no others.")
  tab <- unique(tab[, c("sample_id", "cluster"), drop = FALSE])
  tab <- tab[order(tab$sample_id, tab$cluster), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

.xf_atomic_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = paste0(basename(path), "."), tmpdir = dirname(path), fileext = ".partial")
  saveRDS(x, temporary, compress = FALSE)
  # On the target macOS filesystem rename replaces an older result atomically.
  # No prior valid checkpoint is removed before serialization succeeds.
  if (!file.rename(temporary, path)) stop("Cannot finalize RDS. Completed temporary file: ", temporary)
  invisible(path)
}

.xf_memory <- function(label, path, object = NULL) {
  g <- gc()
  rss <- NA_real_
  if (.Platform$OS.type == "unix") {
    z <- tryCatch(system2("ps", c("-o", "rss=", "-p", as.character(Sys.getpid())),
                           stdout = TRUE, stderr = FALSE), error = function(e) character())
    if (length(z)) rss <- suppressWarnings(as.numeric(trimws(z[[1]]))) / 1024^2
  }
  row <- data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stage = label,
                    R_heap_GiB = sum(g[, 2]) / 1024, RSS_GiB = rss,
                    object_GiB = if (is.null(object)) NA_real_ else as.numeric(object.size(object)) / 1024^3)
  utils::write.table(row, path, sep = ",", row.names = FALSE,
                     col.names = !file.exists(path), append = file.exists(path))
  cat(sprintf("[%s] %s; R heap %.2f GiB; RSS %.2f GiB\n",
              row$time, label, row$R_heap_GiB, rss))
  invisible(row)
}

.xf_extract <- function(path, sid, cfg, selection, review = FALSE) {
  object <- readRDS(path)
  if (!inherits(object, "Seurat")) stop(sid, ": input is not a Seurat object.")
  # Access metadata/counts directly: avoid validating or subsetting old FOVs
  # and avoid copying pre-existing SCT/scale.data, graphs and embeddings.
  md <- object@meta.data
  if (is.null(rownames(md)) || anyDuplicated(rownames(md))) stop(sid, ": invalid cell IDs.")
  assay <- object[[cfg$assay]]
  if (is.null(assay)) stop(sid, ": missing assay ", cfg$assay)
  label_col <- if (cfg$selection_mode == "clusters" || review) cfg$cluster_column else cfg$celltype_column
  if (!label_col %in% names(md)) stop(sid, ": metadata column not found: ", label_col)
  labels <- as.character(md[[label_col]])
  if (anyNA(labels)) stop(sid, ": missing labels in ", label_col, "; none silently excluded.")
  if (review) {
    keep <- rownames(md)
  } else {
    wanted <- if (cfg$selection_mode == "clusters") selection$cluster[selection$sample_id == sid] else cfg$fibro_labels
    if (cfg$selection_mode == "clusters" && length(setdiff(wanted, labels))) {
      stop(sid, ": selected cluster absent: ", paste(setdiff(wanted, labels), collapse = ", "))
    }
    keep <- rownames(md)[labels %in% wanted]
  }
  if (!length(keep)) stop(sid, ": no candidate cells.")
  layers <- SeuratObject::Layers(assay, search = "^counts($|\\.)")
  if (!length(layers)) stop(sid, ": no raw counts layer.")
  parts <- list()
  for (layer in layers) {
    m <- SeuratObject::LayerData(assay, layer = layer)
    in_layer <- intersect(keep, colnames(m))
    if (!length(in_layer)) next
    m <- m[, in_layer, drop = FALSE]
    if (!inherits(m, "sparseMatrix")) {
      stop(sid, ": expected sparse raw counts; found ", paste(class(m), collapse = "/"),
           ". A dense/on-disk input needs a separate reader; no cells removed.")
    }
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
  md$original_cluster <- if (cfg$cluster_column %in% names(md))
    as.character(md[[cfg$cluster_column]]) else rep(NA_character_, nrow(md))
  rm(object, assay, m, parts)
  invisible(gc())
  out <- SeuratObject::CreateSeuratObject(counts = counts, assay = cfg$assay,
                  meta.data = md, project = sid, min.cells = 0, min.features = 0)
  if (!identical(colnames(out), keep) || !setequal(rownames(out[[cfg$assay]]), genes)) {
    stop(sid, ": cell/feature names changed during extraction.")
  }
  zero <- keep[Matrix::colSums(counts) == 0]
  if (length(zero)) {
    utils::write.csv(data.frame(sample_id = sid, cell_id = zero),
                     file.path(cfg$output_root, paste0("ERROR_zero_counts_", sid, ".csv")),
                     row.names = FALSE)
    stop(sid, ": zero-count cells found; reported without silently dropping them.")
  }
  out
}

.xf_summary <- function(object, genes, group_col, assay) {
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

.xf_dotplot <- function(summary, genes, path, title) {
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

.xf_review <- function(cfg, inputs) {
  rows <- list()
  genes <- unique(unlist(.xf_marker_sets(), use.names = FALSE))
  for (i in seq_len(nrow(inputs))) {
    sid <- inputs$sample_id[[i]]
    cat("Review using all cells:", sid, "\n")
    obj <- .xf_extract(inputs$rds_file[[i]], sid, cfg, NULL, review = TRUE)
    # Input can have legacy Assay or v5 Assay5. Extraction creates one counts layer.
    obj <- Seurat::NormalizeData(obj, assay = cfg$assay, verbose = FALSE)
    counts <- table(as.character(obj@meta.data[[cfg$cluster_column]]))
    rows[[sid]] <- data.frame(sample_id = sid, cluster = names(counts),
                             n_cells = as.numeric(counts), include = "", notes = "")
    s <- .xf_summary(obj, genes, cfg$cluster_column, cfg$assay)
    .xf_dotplot(s, genes, file.path(cfg$output_root, paste0("00_cluster_review_", sid, ".pdf")), sid)
    utils::write.csv(s, file.path(cfg$output_root, paste0("00_cluster_review_", sid, ".csv")), row.names = FALSE)
    rm(obj, s)
    invisible(gc())
  }
  if (file.exists(cfg$selection_file)) stop("Selection CSV appeared during review; not overwritten.")
  utils::write.csv(do.call(rbind, rows), cfg$selection_file, row.names = FALSE)
  cat("Review complete. Set include=TRUE in:\n", cfg$selection_file, "\nThen run_analysis() again.\n")
}

.xf_assert_cells <- function(object, state, cfg) {
  if (!identical(colnames(object), state$cell_ids) ||
      !identical(rownames(object@meta.data), state$cell_ids) ||
      !setequal(rownames(object[[cfg$assay]]), state$genes)) {
    stop("Cell IDs/order or original gene panel changed. No silent cell loss is allowed.")
  }
  key <- paste(object$sample_id, object$original_cell_id, sep = "\t")
  if (!identical(digest::digest(key), state$cell_key_hash)) stop("Sample/cell mapping changed.")
  for (r in intersect(c("pca", "integrated.harmony", "umap.harmony"), names(object@reductions))) {
    e <- SeuratObject::Embeddings(object[[r]])
    if (!identical(rownames(e), state$cell_ids) || any(!is.finite(e))) {
      stop("Missing/reordered/non-finite cell embeddings: ", r)
    }
  }
  invisible(TRUE)
}

.xf_validate_merged_import <- function(bundle, cfg, inputs, selection, metadata) {
  # Only raw, pre-normalization v2 data may cross a scientific-method change.
  if (!is.list(bundle) || !identical(bundle$version, "all_cells_128gb_v2") ||
      !identical(bundle$stage, "merged")) {
    stop("Only the v2 checkpoint_merged.rds can be imported into v3.")
  }
  keys <- c("assay", "sample_ids", "selection_mode", "cluster_column",
            "celltype_column", "fibro_labels", "region_column")
  if (is.null(bundle$config) || !all(keys %in% names(bundle$config)) ||
      !identical(bundle$config[keys], cfg[keys]) || !identical(bundle$inputs, inputs)) {
    stop("Merged checkpoint input files or cell-extraction settings differ from this run.")
  }
  if (!all(c("sample_id", "original_cluster", "original_cell_id") %in% names(metadata)) ||
      !setequal(as.character(unique(metadata$sample_id)), cfg$sample_ids)) {
    stop("Merged checkpoint lacks the required sample/cell provenance.")
  }
  if (cfg$selection_mode == "clusters") {
    actual <- unique(data.frame(sample_id = as.character(metadata$sample_id),
                               cluster = as.character(metadata$original_cluster)))
    actual <- actual[order(actual$sample_id, actual$cluster), , drop = FALSE]
    rownames(actual) <- NULL
    if (!identical(actual, selection)) {
      stop("Selected clusters differ from the merged checkpoint. Restore the selection CSV or start a new run.")
    }
  }
  invisible(TRUE)
}

.xf_join_sparse_layer <- function(object, cfg, layer) {
  layers <- SeuratObject::Layers(object[[cfg$assay]], search = paste0("^", layer, "($|\\.)"))
  if (!length(layers)) stop("Missing ", layer, " layer.")
  nnz <- sum(vapply(layers, function(l) {
    m <- SeuratObject::LayerData(object[[cfg$assay]], layer = l)
    if (!inherits(m, "dgCMatrix")) stop("Expected sparse dgCMatrix in layer ", l)
    as.numeric(length(m@x))
  }, numeric(1)))
  if (nnz > .Machine$integer.max) {
    stop(layer, " exceeds dgCMatrix index capacity; a disk-backed workflow is required.")
  }
  if (length(layers) > 1L || !identical(layers, layer)) {
    object[[cfg$assay]] <- SeuratObject::JoinLayers(object[[cfg$assay]], layers = layer, new = layer)
  }
  m <- SeuratObject::LayerData(object[[cfg$assay]], layer = layer)
  if (!inherits(m, "dgCMatrix") || !identical(colnames(m), colnames(object)) ||
      nrow(m) != nrow(object[[cfg$assay]]) || length(m@x) != nnz) {
    stop("Sparse-layer join changed cells, features or nonzero entries: ", layer)
  }
  object
}

.xf_fit_sparse_pca <- function(x, cfg) {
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
  if (min(sum(keep), n) <= cfg$npcs + 1L) stop("Too few variable genes/cells for configured npcs.")
  x <- x[keep, , drop = FALSE]
  center <- center[keep]
  scale <- sqrt(variance[keep])
  genes <- rownames(x)
  cells <- colnames(x)
  a <- methods::as(Matrix::t(x), "dgCMatrix")
  rm(x)
  invisible(gc())
  cat("Sparse PCA:", nrow(a), "cells x", ncol(a), "genes;",
      length(a@x), "nonzero entries; input", round(as.numeric(object.size(a)) / 1024^3, 2), "GiB\n")
  cat("Implicit centering and unit-variance scaling; no dense scale.data and no clipping.\n")
  cat("PCA computation is running; the next checkpoint is written when it completes.\n")
  flush.console()
  set.seed(cfg$seed)
  fit <- withCallingHandlers(
    irlba::irlba(a, nv = cfg$npcs, nu = cfg$npcs,
                center = as.numeric(center), scale = as.numeric(scale),
                work = min(cfg$npcs + cfg$pca_work_extra, min(dim(a)) - 1L),
                maxit = cfg$pca_maxit, tol = cfg$pca_tolerance, verbose = TRUE),
    warning = function(w) {
      if (grepl("did not converge|failed to converge", conditionMessage(w), ignore.case = TRUE)) {
        stop("Sparse PCA did not converge. Increase pca_maxit/pca_work_extra and start a new run, or re-import the v2 merged checkpoint.",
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
  colnames(embeddings) <- colnames(loadings) <- paste0("PC_", seq_len(cfg$npcs))
  list(embeddings = embeddings, loadings = loadings, stdev = fit$d / sqrt(n - 1),
       center = setNames(as.numeric(center), genes), scale = setNames(as.numeric(scale), genes),
       excluded = excluded, iterations = fit$iter)
}

.xf_harmony <- function(object, cfg) {
  pca <- SeuratObject::Embeddings(object[["pca"]])[, cfg$dims, drop = FALSE]
  meta <- data.frame(sample_id = as.character(object@meta.data[rownames(pca), "sample_id"]),
                     row.names = rownames(pca))
  if (anyNA(meta$sample_id) || length(unique(meta$sample_id)) < 2L) stop("Invalid Harmony batch labels.")
  # Matrix API avoids passing a multi-GB expression object through Harmony.
  # Inspect exact formals: Harmony releases differ in max_iter/.options support.
  fun <- utils::getS3method("RunHarmony", "default", envir = asNamespace("harmony"))
  f <- names(formals(fun))
  args <- list(data_mat = pca, meta_data = meta, vars_use = "sample_id",
               theta = cfg$harmony_theta, lambda = cfg$harmony_lambda,
               nclust = min(cfg$harmony_nclust, max(2L, floor(nrow(pca) / 30))),
               return_object = FALSE, verbose = TRUE)
  if ("max_iter" %in% f) args$max_iter <- cfg$harmony_max_iter else
    if ("max.iter.harmony" %in% f) args$max.iter.harmony <- cfg$harmony_max_iter else
      stop("Unsupported Harmony iteration API; inspect package version.")
  if ("ncores" %in% f) args$ncores <- 1L
  if (".options" %in% f && exists("harmony_options", envir = asNamespace("harmony"), inherits = FALSE)) {
    option_fun <- get("harmony_options", envir = asNamespace("harmony"))
    if (!"block.size" %in% names(formals(option_fun))) stop("Unsupported harmony_options API.")
    args$.options <- option_fun(block.size = cfg$harmony_block_size)
  } else if ("block.size" %in% f) {
    args$block.size <- cfg$harmony_block_size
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
    embeddings = corrected, key = "harmony_", assay = cfg$assay)
  object
}

.xf_markers <- function(object, cfg, directory, state, log_progress) {
  cache_dir <- file.path(directory, "marker_blocks")
  dir.create(cache_dir, showWarnings = FALSE)
  data <- SeuratObject::LayerData(object[[cfg$assay]], layer = "data")
  labels <- as.character(object$fibro_cluster)
  if (length(labels) != ncol(object) || anyNA(labels)) stop("Missing cluster labels before marker testing.")
  names(labels) <- colnames(object)
  groups <- sort(unique(labels))
  features <- rownames(data)
  blocks <- split(features, ceiling(seq_along(features) / cfg$marker_gene_block))
  token <- digest::digest(list(state$signature, state$cell_key_hash, labels, features,
                              cfg$marker_gene_block, cfg$marker_min_pct, cfg$marker_logfc_threshold))
  results <- list()
  skipped <- list()
  # Gene blocking bounds test matrices even if an installed Wilcoxon backend
  # internally densifies its input. Cell counts are never limited.
  for (b in seq_along(blocks)) {
    log_progress(paste0("markers_gene_block_", b, "_of_", length(blocks)))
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
      path <- file.path(cache_dir, sprintf("block_%04d_cluster_%04d.rds", b, k))
      if (file.exists(path)) {
        cached <- readRDS(path)
        if (!identical(cached$token, token)) stop("Marker cache mismatch: ", path)
        result <- cached$result
      } else {
        result <- Seurat::FindMarkers(
          object = assay, slot = "data", cells.1 = cells1, cells.2 = cells2,
          features = genes, test.use = "wilcox", only.pos = TRUE,
          min.pct = cfg$marker_min_pct, logfc.threshold = cfg$marker_logfc_threshold,
          max.cells.per.ident = Inf, densify = FALSE, random.seed = cfg$seed, verbose = FALSE
        )
        if (nrow(result)) {
          result$gene <- rownames(result)
          result$cluster <- cl
          # Correct over the ENTIRE measured panel, never just this gene block.
          result$p_val_adj <- stats::p.adjust(result$p_val, method = "bonferroni", n = length(features))
          rownames(result) <- NULL
        }
        .xf_atomic_rds(list(token = token, result = result), path)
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
  selected <- out[!is.na(out$p_val) & out$p_val < cfg$marker_return_p, , drop = FALSE]
  utils::write.csv(selected, file.path(directory, "08_fibroblast_cluster_markers_cell_level.csv"), row.names = FALSE)
  utils::write.csv(if (length(skipped)) do.call(rbind, skipped) else
                    data.frame(cluster = character(), reason = character()),
                  file.path(directory, "08_marker_groups_not_testable.csv"), row.names = FALSE)
  invisible(NULL)
}

.xf_annotation <- function(object, directory, cfg) {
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

.xf_plots <- function(object, cfg, directory) {
  # Sequential PDF pages avoid keeping several million-point plots in memory.
  path <- file.path(directory, "03_resolution_comparison.pdf")
  grDevices::pdf(path, width = 8, height = 7)
  device <- grDevices::dev.cur()
  tryCatch({
    for (res in cfg$resolutions) {
      col <- paste0("fibro_snn_res.", res)
      print(Seurat::DimPlot(object, reduction = "umap.harmony", group.by = col,
                            raster = TRUE, label = TRUE) + ggplot2::ggtitle(paste("Resolution", res)))
    }
  }, finally = grDevices::dev.off(device))
  for (col in c("fibro_cluster", "sample_id", cfg$region_column)) {
    if (is.null(col) || !col %in% names(object@meta.data)) next
    p <- Seurat::DimPlot(object, reduction = "umap.harmony", group.by = col,
                         raster = TRUE, label = col == "fibro_cluster")
    ggplot2::ggsave(file.path(directory, paste0("04_UMAP_", col, ".pdf")),
                   p, width = 9, height = 7)
    rm(p)
  }
  # Before/after PCA views use every candidate, not a randomly sampled QC set.
  for (r in c("pca", "integrated.harmony")) {
    p <- Seurat::DimPlot(object, reduction = r, group.by = "sample_id", dims = c(1, 2), raster = TRUE)
    ggplot2::ggsave(file.path(directory, paste0("05_batch_QC_", r, ".pdf")), p, width = 9, height = 7)
  }
  tab <- as.data.frame(table(cluster = object$fibro_cluster, sample_id = object$sample_id))
  tab$fraction_within_cluster <- tab$Freq / ave(tab$Freq, tab$cluster, FUN = sum)
  tab$fraction_within_sample <- tab$Freq / ave(tab$Freq, tab$sample_id, FUN = sum)
  utils::write.csv(tab, file.path(directory, "07_cluster_composition_by_sample.csv"), row.names = FALSE)
  genes <- unique(unlist(.xf_marker_sets(), use.names = FALSE))
  present <- intersect(genes, rownames(object[[cfg$assay]]))
  utils::write.csv(data.frame(missing_from_xenium_panel = setdiff(genes, present)),
                   file.path(directory, "09_marker_genes_missing_from_Xenium.csv"), row.names = FALSE)
  s <- .xf_summary(object, present, "fibro_cluster", cfg$assay)
  utils::write.csv(s, file.path(directory, "11_marker_expression_by_cluster.csv"), row.names = FALSE)
  .xf_dotplot(s, present, file.path(directory, "10_fibroblast_annotation_DotPlot.pdf"),
              "Fibroblast-lineage candidates: all cells")
}

.xf_open_startup_log <- function(root, run_id) {
  candidates <- unique(c(
    file.path(path.expand(root), "logs"),
    path.expand("~/xenium5k_logs"),
    file.path(tempdir(), "xenium5k_logs")
  ))
  failures <- character()
  for (directory in candidates) {
    opened <- tryCatch(suppressWarnings({
      dir.create(directory, recursive = TRUE, showWarnings = FALSE)
      directory <- normalizePath(directory, mustWork = TRUE)
      path <- tempfile(paste0("Xenium5K_all_cells_", run_id, "_"),
                       tmpdir = directory, fileext = ".log")
      con <- file(path, open = "wt", encoding = "UTF-8")
      list(path = path, con = con)
    }), error = function(e) e)
    if (!inherits(opened, "error")) {
      opened$failures <- failures
      return(opened)
    }
    failures <- c(failures, paste(directory, conditionMessage(opened), sep = ": "))
  }
  stop("Cannot create a log file in any location:\n", paste(failures, collapse = "\n"))
}

run_analysis <- function(resume_from = NULL, config = xenium_config()) {
  started <- Sys.time()
  run_id <- paste0(gsub("\\.", "", format(started, "%Y%m%d_%H%M%OS3")), "_", Sys.getpid())
  # Capture errors while evaluating a user-edited config, then report them
  # AFTER opening a log using a fallback root. No package is needed here.
  config_error <- NULL
  cfg <- tryCatch(config, error = function(e) { config_error <<- e; NULL })
  root <- if (is.list(cfg) && is.character(cfg$output_root) &&
              length(cfg$output_root) == 1L && !is.na(cfg$output_root) &&
              nzchar(cfg$output_root)) cfg$output_root else
    path.expand("~/Desktop/xenium5k_new/fibroblast_8sample_integration")
  opened <- .xf_open_startup_log(root, run_id)
  log_path <- opened$path
  con <- opened$con
  status_path <- paste0(log_path, ".status.txt")
  output_sinks <- sink.number()
  old_options <- options(warn = 1, Seurat.object.assay.version = "v5")
  status <- "FAILED"
  current_stage <- "initializing"
  error_trace <- character()
  old_plan <- NULL
  original_devices <- grDevices::dev.list()
  record_status <- function(value = "RUNNING") {
    writeLines(c(paste("Execution status:", value), paste("Last stage:", current_stage),
                 paste("Updated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
                 paste("PID:", Sys.getpid()), paste("Log:", log_path)),
               status_path, useBytes = TRUE)
  }
  on.exit({
    try({
      record_status(status)
      cat("\nExecution status:", status, "\nLast stage:", current_stage,
          "\nFinished:", format(Sys.time()), "\nElapsed minutes:",
          round(as.numeric(difftime(Sys.time(), started, units = "mins")), 2),
          "\nLog:", log_path, "\n")
      print(utils::sessionInfo())
      flush(con)
    }, silent = TRUE)
    # Restore only our output sink; do not change the user's message sink.
    while (sink.number() > output_sinks) sink()
    try(close(con), silent = TRUE)
    options(old_options)
    if (!is.null(old_plan)) try(future::plan(old_plan), silent = TRUE)
    for (d in setdiff(grDevices::dev.list(), original_devices)) try(grDevices::dev.off(d), silent = TRUE)
    cat("[", status, "] LOG FILE: ", log_path, "\n", sep = "")
  }, add = TRUE)
  sink(con, split = TRUE)
  cat("============================================================\n",
      "XENIUM ANALYSIS STARTED\nStarted: ", format(started),
      "\nLOG FILE: ", log_path, "\nSTATUS FILE: ", status_path,
      "\nLogging revision: ", .xf_logging_revision,
      "\nWorking directory: ", getwd(), "\nR: ", R.version.string, "\n",
      "============================================================\n", sep = "")
  flush(con)
  record_status()

  tryCatch(withCallingHandlers({
    current_stage <- "config_validation"
    record_status()
    if (length(opened$failures)) cat("Log location fallbacks:\n", paste(opened$failures, collapse = "\n"), "\n")
    if (!is.null(config_error)) stop(config_error)
    .xf_validate_config(cfg)
    dir.create(cfg$output_root, recursive = TRUE, showWarnings = FALSE)
    cfg$output_root <- normalizePath(cfg$output_root, mustWork = TRUE)
    cat("RDS directory:", cfg$rds_dir, "\nOutput root:", cfg$output_root,
        "\nResume checkpoint:", if (is.null(resume_from)) "none (new run)" else resume_from, "\n")
    flush(con)
    cat("Xenium 5K |", .xf_version, "| expected RAM", cfg$expected_ram_gib, "GiB\n")
    current_stage <- "package_check"
    record_status()
    versions <- .xf_require()
    print(versions)
    old_plan <- future::plan()
    future::plan(future::sequential)
    # Do not increase future.globals.maxSize: this is not a RAM limit and
    # there are no multisession workers in this workflow.
    if (identical(Sys.info()[["sysname"]], "Darwin") &&
        exists("mem.maxVSize", envir = baseenv())) {
      before <- mem.maxVSize()
      after <- mem.maxVSize(cfg$mac_vector_heap_gib * 1024)
      cat("macOS vector heap limit MiB:", before, "->", after,
          "\nThis is not a cap on native allocations or total process RSS.\n")
    }
    cat("Presto installed:", requireNamespace("presto", quietly = TRUE),
        "(optional Wilcoxon acceleration)\n")
    set.seed(cfg$seed)
    current_stage <- "input_file_check"
    record_status()
    inputs <- .xf_inputs(cfg)
    print(inputs, row.names = FALSE)
    selection <- .xf_selection(cfg)
    if (cfg$selection_mode == "clusters" && is.null(selection)) {
      if (!is.null(resume_from)) stop("Selection CSV required to validate a checkpoint.")
      current_stage <- "cluster_review"
      record_status()
      .xf_review(cfg, inputs)
      status <- "REVIEW_READY"
      return(invisible(list(log = log_path, selection_file = cfg$selection_file)))
    }
    # Include every analysis parameter and relevant package/R version.
    # Annotation CSV content is deliberately excluded: editing labels does not
    # change the numerical analysis.
    signature <- digest::digest(list(version = .xf_version, config = cfg, inputs = inputs,
                                     selection = selection, packages = versions,
                                     R_version = as.character(getRversion())))
    imported_v2 <- FALSE
    if (is.null(resume_from)) {
      directory <- file.path(cfg$output_root, paste0("all_cells_128GB_", run_id))
      dir.create(directory, recursive = TRUE, showWarnings = FALSE)
      state <- list(version = .xf_version, signature = signature, stage = "start",
                    directory = normalizePath(directory), config = cfg, inputs = inputs)
      fibro <- NULL
    } else {
      current_stage <- "checkpoint_read"
      record_status()
      cat("Reading checkpoint:", resume_from, "\n")
      flush(con)
      bundle <- readRDS(resume_from)
      legacy <- is.list(bundle) && identical(bundle$version, "all_cells_128gb_v2") &&
        identical(bundle$stage, "merged")
      if (!legacy && (!is.list(bundle) || !identical(bundle$version, .xf_version) ||
          !identical(bundle$signature, signature) || length(bundle$stage) != 1L ||
          !bundle$stage %in% .xf_stages)) {
        stop("Checkpoint is incompatible with this script/configuration/inputs/packages. ",
             "Only a v2 merged checkpoint may be imported; v3 resumes require the same settings.")
      }
      fibro <- bundle$object
      bundle$object <- NULL
      if (!inherits(fibro, "Seurat")) stop("Checkpoint does not contain a Seurat object.")
      .xf_assert_cells(fibro, bundle, cfg)
      if (legacy) {
        .xf_validate_merged_import(bundle, cfg, inputs, selection, fibro@meta.data)
        layers <- SeuratObject::Layers(fibro[[cfg$assay]])
        if (any(!grepl("^counts($|\\.)", layers)) ||
            length(fibro@reductions) || length(fibro@graphs) ||
            !identical(names(fibro@assays), cfg$assay)) {
          stop("The v2 merged checkpoint must contain raw counts only, with no fitted reductions.")
        }
        directory <- file.path(cfg$output_root, paste0("all_cells_128GB_", run_id))
        dir.create(directory, recursive = TRUE, showWarnings = FALSE)
        bundle$imported_from <- normalizePath(resume_from, mustWork = TRUE)
        bundle$previous_version <- bundle$version
        bundle$version <- .xf_version
        bundle$signature <- signature
        bundle$config <- cfg
        bundle$inputs <- inputs
        bundle$directory <- normalizePath(directory, mustWork = TRUE)
        set.seed(cfg$seed)
        bundle$rng <- get(".Random.seed", envir = .GlobalEnv)
        imported_v2 <- TRUE
        cat("Imported v2 raw merged checkpoint:", ncol(fibro), "cells; no original RDS reload needed.\n",
            "Normalization changed to LogNormalize + implicitly scaled sparse PCA.\n",
            "New output directory:", directory, "\n")
      }
      state <- bundle
      rm(bundle)
      directory <- state$directory
      if (!dir.exists(directory)) stop("Original run directory no longer exists: ", directory)
      assign(".Random.seed", state$rng, envir = .GlobalEnv)
      .xf_assert_cells(fibro, state, cfg)
    }
    cat("Results:", directory, "\nResume stage:", state$stage, "\n")
    utils::write.csv(inputs, file.path(directory, "00_inputs.csv"), row.names = FALSE)
    if (!is.null(selection)) utils::write.csv(selection, file.path(directory, "00_selected_clusters.csv"), row.names = FALSE)
    .xf_atomic_rds(list(config = cfg, signature = signature, versions = versions),
                    file.path(directory, "00_analysis_settings.rds"))
    memory_path <- file.path(directory, "memory_usage.csv")
    progress <- function(label) {
      current_stage <<- label
      record_status()
      .xf_memory(label, memory_path)
      writeLines(c(paste("Stage:", label), paste("Time:", Sys.time())),
                 file.path(directory, "LAST_STAGE.txt"))
      flush(con)
    }
    completed <- function(s) match(state$stage, c("start", .xf_stages)) >= match(s, c("start", .xf_stages))
    checkpoint <- function(object, s) {
      .xf_assert_cells(object, state, cfg)
      state$stage <<- s
      state$rng <<- get(".Random.seed", envir = .GlobalEnv)
      path <- file.path(directory, paste0("checkpoint_", s, ".rds"))
      progress(paste0("saving_", s))
      .xf_atomic_rds(c(state, list(object = object)), path)
      cat("CHECKPOINT:", path, "\n")
      flush(con)
      invisible(NULL)
    }
    if (imported_v2) checkpoint(fibro, "merged")

    if (!completed("merged")) {
      progress("extract_all_candidates")
      objects <- setNames(vector("list", nrow(inputs)), inputs$sample_id)
      for (i in seq_len(nrow(inputs))) {
        sid <- inputs$sample_id[[i]]
        cat("Loading:", sid, "\n")
        objects[[sid]] <- .xf_extract(inputs$rds_file[[i]], sid, cfg, selection)
        cat("Retained all selected cells:", sid, ncol(objects[[sid]]), "\n")
        invisible(gc())
      }
      genes <- rownames(objects[[1]][[cfg$assay]])
      for (sid in names(objects)) {
        if (!setequal(rownames(objects[[sid]][[cfg$assay]]), genes)) {
          stop("Different gene panels across samples: ", sid, ". Unmeasured genes cannot be treated as zero.")
        }
      }
      n_by_sample <- vapply(objects, function(o) as.numeric(ncol(o)), numeric(1))
      utils::write.csv(data.frame(sample_id = names(n_by_sample), n_candidates = n_by_sample),
                       file.path(directory, "01_candidate_cell_counts_by_sample.csv"), row.names = FALSE)
      # Independent sample layers are retained for per-sample HVG selection.
      fibro <- merge(x = objects[[1]], y = objects[-1], add.cell.ids = names(objects),
                     merge.data = FALSE, project = "Xenium5K_Fibroblast_AllCells")
      rm(objects)
      invisible(gc())
      if (ncol(fibro) != sum(n_by_sample)) stop("Cell count changed at merge.")
      SeuratObject::DefaultAssay(fibro) <- cfg$assay
      count_layers <- SeuratObject::Layers(fibro[[cfg$assay]], search = "^counts($|\\.)")
      if (length(count_layers) == 1L) {
        fibro[[cfg$assay]] <- split(fibro[[cfg$assay]], f = fibro$sample_id, layers = "counts")
      }
      state$cell_ids <- colnames(fibro)
      state$genes <- genes
      state$cell_key_hash <- digest::digest(paste(fibro$sample_id, fibro$original_cell_id, sep = "\t"))
      utils::write.csv(data.frame(integrated_cell_id = colnames(fibro), sample_id = fibro$sample_id,
                                  original_cell_id = fibro$original_cell_id),
                       file.path(directory, "01_all_candidate_cell_ids.csv"), row.names = FALSE)
      checkpoint(fibro, "merged")
    }
    if (!completed("lognormalized")) {
      progress("LogNormalize_all_cells")
      fibro <- Seurat::NormalizeData(fibro, assay = cfg$assay,
                 normalization.method = "LogNormalize",
                 scale.factor = cfg$normalization_scale_factor, verbose = TRUE)
      progress("variable_features_by_sample")
      nf <- min(cfg$n_variable_features, nrow(fibro[[cfg$assay]]))
      # Assay5 computes VST features per counts layer and a consensus feature set.
      fibro <- Seurat::FindVariableFeatures(fibro, assay = cfg$assay,
                 selection.method = "vst", nfeatures = nf, verbose = TRUE)
      features <- SeuratObject::VariableFeatures(fibro[[cfg$assay]])
      if (length(features) <= cfg$npcs + 1L) stop("Too few consensus variable features for PCA.")
      progress("join_sparse_counts_and_data")
      fibro <- .xf_join_sparse_layer(fibro, cfg, "counts")
      invisible(gc())
      fibro <- .xf_join_sparse_layer(fibro, cfg, "data")
      SeuratObject::VariableFeatures(fibro[[cfg$assay]]) <- features
      fibro@misc$Xenium_normalization <- list(method = "LogNormalize",
                           scale_factor = cfg$normalization_scale_factor, all_cells = TRUE)
      invisible(gc())
      checkpoint(fibro, "lognormalized")
    }
    if (!completed("pca")) {
      progress("sparse_PCA_all_cells")
      features <- SeuratObject::VariableFeatures(fibro[[cfg$assay]])
      cat("All selected cells used for PCA:", ncol(fibro), "\n")
      fit <- .xf_fit_sparse_pca(
        SeuratObject::LayerData(fibro[[cfg$assay]], layer = "data")[features, , drop = FALSE], cfg)
      fibro[["pca"]] <- SeuratObject::CreateDimReducObject(
        embeddings = fit$embeddings, loadings = fit$loadings, stdev = fit$stdev,
        key = "PC_", assay = cfg$assay)
      pca_genes <- rownames(fit$loadings)
      SeuratObject::VariableFeatures(fibro[[cfg$assay]]) <- pca_genes
      utils::write.csv(data.frame(gene = pca_genes, mean_log_expression = fit$center,
                                  sd_log_expression = fit$scale),
                       file.path(directory, "02_PCA_features.csv"), row.names = FALSE)
      utils::write.csv(data.frame(gene = fit$excluded, reason = rep("Zero variance", length(fit$excluded))),
                       file.path(directory, "02_PCA_excluded_features.csv"), row.names = FALSE)
      fibro@misc$PCA_normalization <- list(method = "LogNormalize + implicitly scaled sparse PCA",
         assay_used_for_fitting = cfg$assay, scale_factor = cfg$normalization_scale_factor,
         features = pca_genes, center = fit$center, scale = fit$scale, clipping = FALSE,
         all_cells = TRUE, iterations = fit$iterations)
      SeuratObject::DefaultAssay(fibro) <- cfg$assay
      rm(fit)
      invisible(gc())
      checkpoint(fibro, "pca")
    }
    if (!completed("harmony")) {
      progress("Harmony_all_cells")
      set.seed(cfg$seed + 1L)
      fibro <- .xf_harmony(fibro, cfg)
      checkpoint(fibro, "harmony")
    }
    if (!completed("neighbors")) {
      progress("neighbors_all_cells")
      set.seed(cfg$seed + 2L)
      fibro <- Seurat::FindNeighbors(fibro, reduction = "integrated.harmony",
                 dims = seq_along(cfg$dims), k.param = cfg$k_param, nn.method = "annoy",
                 n.trees = cfg$annoy_trees, prune.SNN = cfg$prune_snn,
                 graph.name = c("fibro_nn", "fibro_snn"), verbose = TRUE)
      # The SNN graph is needed for clustering; the NN adjacency is redundant.
      fibro[["fibro_nn"]] <- NULL
      invisible(gc())
      checkpoint(fibro, "neighbors")
    }
    if (!completed("clusters")) {
      progress("clustering_all_cells")
      for (res in cfg$resolutions) {
        cat("Clustering resolution:", res, "\n")
        fibro <- Seurat::FindClusters(fibro, graph.name = "fibro_snn", algorithm = 1L,
                                      resolution = res, random.seed = cfg$seed, verbose = TRUE)
        invisible(gc())
      }
      col <- paste0("fibro_snn_res.", cfg$chosen_resolution)
      if (!col %in% names(fibro@meta.data)) stop("Chosen resolution metadata missing: ", col)
      fibro$fibro_cluster <- as.character(fibro@meta.data[[col]])
      SeuratObject::Idents(fibro) <- "fibro_cluster"
      checkpoint(fibro, "clusters")
    }
    if (!completed("umap")) {
      progress("UMAP_all_cells")
      set.seed(cfg$seed + 3L)
      e <- SeuratObject::Embeddings(fibro[["integrated.harmony"]])
      # Direct uwot API exposes native threading explicitly; PCA initialization
      # avoids spectral decomposition of a million-cell graph.
      u <- uwot::umap(e, n_neighbors = cfg$umap_neighbors, n_components = 2L,
               metric = "cosine", min_dist = cfg$umap_min_dist, n_epochs = cfg$umap_epochs,
               init = "pca", init_sdev = 1e-4, nn_method = "annoy", n_trees = cfg$annoy_trees,
               n_threads = cfg$umap_threads, n_sgd_threads = 1L,
               ret_model = FALSE, verbose = TRUE)
      if (nrow(u) != nrow(e)) stop("UMAP changed the number of cells.")
      rownames(u) <- rownames(e)
      colnames(u) <- c("harmonyUMAP_1", "harmonyUMAP_2")
      fibro[["umap.harmony"]] <- SeuratObject::CreateDimReducObject(
        embeddings = u, key = "harmonyUMAP_", assay = cfg$assay)
      rm(e, u)
      checkpoint(fibro, "umap")
    }
    if (!completed("normalized")) {
      progress("verify_normalized_Xenium_for_markers")
      # Reuse the same all-cell normalized expression; Harmony changes embeddings only.
      fibro <- .xf_join_sparse_layer(fibro, cfg, "counts")
      fibro <- .xf_join_sparse_layer(fibro, cfg, "data")
      SeuratObject::DefaultAssay(fibro) <- cfg$assay
      checkpoint(fibro, "normalized")
    }

    # Save the all-cell result and ID mapping BEFORE plots/marker tests.
    # Blank annotations are intentional; no automatic subtype assignment or
    # non-fibroblast exclusion is performed.
    progress("save_core_result")
    fibro <- .xf_annotation(fibro, directory, cfg)
    .xf_assert_cells(fibro, state, cfg)
    final_path <- file.path(directory, "Xenium5K_8sample_fibroblast_integrated_reclustered.rds")
    .xf_atomic_rds(fibro, final_path)
    progress("QC_and_annotation_plots")
    .xf_plots(fibro, cfg, directory)
    progress("markers_all_cells")
    .xf_markers(fibro, cfg, directory, state, progress)
    progress("completed")
    writeLines(capture.output(utils::sessionInfo()), file.path(directory, "sessionInfo.txt"))
    cat("All candidate cells retained:", ncol(fibro), "\nFinal RDS:", final_path,
        "\nManual annotation:", file.path(directory, "12_cluster_annotation_manual.csv"), "\n")
    status <- "SUCCESS"
    invisible(list(output_dir = directory, rds = final_path, log = log_path,
                    resume_from = file.path(directory, "checkpoint_normalized.rds")))
  }, message = function(m) {
    # A message sink hides progress from the console. Instead, echo the
    # condition through the split OUTPUT sink, then muffle the duplicate.
    cat("[MESSAGE] ", conditionMessage(m),
        if (endsWith(conditionMessage(m), "\n")) "" else "\n", sep = "")
    flush(con)
    tryInvokeRestart("muffleMessage")
  }, warning = function(w) {
    cat("[WARNING] ", conditionMessage(w), "\n", sep = "")
    if (!is.null(conditionCall(w))) cat("Call:", paste(deparse(conditionCall(w)), collapse = " "), "\n")
    flush(con)
    tryInvokeRestart("muffleWarning")
  }, error = function(e) {
    # Capture calls here, before tryCatch unwinds the failing analysis stack.
    error_trace <<- vapply(sys.calls(), function(x) {
      text <- paste(deparse(x, width.cutoff = 120L, nlines = 4L), collapse = " ")
      if (nchar(text) > 500L) paste0(substr(text, 1L, 500L), " ...") else text
    }, character(1))
  }), error = function(e) {
    cat("\nERROR at", current_stage, "\nMessage:", conditionMessage(e), "\n")
    if (!is.null(conditionCall(e))) cat("Call:", paste(deparse(conditionCall(e)), collapse = " "), "\n")
    if (length(error_trace)) cat("Call stack at failure:\n", paste(error_trace, collapse = "\n"), "\n")
    flush(con)
    stop(e)
  }, interrupt = function(e) {
    status <<- "INTERRUPTED"
    cat("\nINTERRUPTED at", current_stage, "\n")
    flush(con)
    stop(e)
  })
}

# Apply edited subtype names without repeating normalization/integration/markers.
# Usage: apply_fibro_annotations("/actual/run/final_object.rds")
# The original expression object is retained; a new annotated RDS is written.
apply_fibro_annotations <- function(rds_file) {
  .xf_require()
  object <- readRDS(rds_file)
  directory <- dirname(normalizePath(rds_file, mustWork = TRUE))
  object <- .xf_annotation(object, directory, xenium_config())
  path <- file.path(directory, "Xenium5K_8sample_fibroblast_annotated.rds")
  .xf_atomic_rds(object, path)
  cat("Saved annotated object:", path, "\n")
  invisible(path)
}

# Default entry point: sourcing the entire file starts exactly one analysis.
# For manual use: options(xenium.autorun = FALSE); source("this_file.R")
# Then call run_analysis(...) or apply_fibro_annotations(...).
if (isTRUE(XENIUM_AUTORUN)) {
  cat("[START] Starting the all-cell analysis; creating the log now.\n")
  xenium_result <- run_analysis(resume_from = XENIUM_RESUME_FROM)
} else {
  cat("[READY] Functions loaded. Automatic start is disabled. Call run_analysis() to begin.\n")
}
