# AML_glycome_complete_pipeline.R
#
# Reproducible analysis workflow for:
# "Normal-Referenced Multi-Omic Mapping Defines Subtype-Associated
#  Glycosylation Programs in Acute Myeloid Leukemia"
#
# This monolithic deposit script consolidates the project's helper functions,
# data acquisition, normal-reference construction, BeatAML2 discovery,
# TCGA-LAML cross-cohort consistency analyses, methylation and chromatin
# annotations, CPTAC metabolic context, revision sensitivity analyses, and
# final reviewer-safe figure generation.
#
# IMPORTANT INTERPRETIVE BOUNDARY
# The workflow estimates transcriptome-inferred glycosylation programs. It does
# not directly measure glycan structures, glycan occupancy, linkages, carrier
# molecules, or cell-surface presentation. Methylation, chromatin, metabolic,
# lipidomic, and GlycoMaple results are supportive annotations rather than
# functional validation.
#
# USAGE
# 1. Start R in the project root.
# 2. Run the entire pipeline:
#      source("AML_glycome_complete_pipeline.R")
# 3. Or select comma-separated stages before sourcing, for example:
#      Sys.setenv(AML_GLYCOME_STAGES = "32_blast_purity,33_locked_tcga,34_corrected_panels,35_clean_figure5c")
#      source("AML_glycome_complete_pipeline.R")
#
# The optional Lee/DISCO acquisition and scoring branch from the development
# workflow is intentionally excluded because it is not part of the final
# normal-reference analysis reported in the revised manuscript. Generic import
# helpers remain for backward compatibility but are not called by this pipeline.

options(stringsAsFactors = FALSE)

.aml_requested_stages <- trimws(strsplit(
  Sys.getenv("AML_GLYCOME_STAGES", unset = "all"), ",", fixed = TRUE
)[[1]])

# GlycoMaple panel standardization requires manually downloaded pathway images
# and is therefore not included in the default "all" run. Request it explicitly
# with AML_GLYCOME_STAGES when those inputs are present.
.aml_optional_stages <- c("30_glycomaple_panels")

.aml_should_run <- function(stage_id) {
  ("all" %in% .aml_requested_stages && !stage_id %in% .aml_optional_stages) ||
    stage_id %in% .aml_requested_stages
}

.aml_stage <- function(stage_id, description, code) {
  if (!.aml_should_run(stage_id)) return(invisible(FALSE))
  cat("\n", strrep("=", 78), "\n", sep = "")
  cat("AML glycome stage:", stage_id, "-", description, "\n")
  cat(strrep("=", 78), "\n", sep = "")
  force(code)
  invisible(TRUE)
}


# ============================================================================
# Stage 00_install: Install and check dependencies
# Original component: 00_install.R
# ============================================================================
.aml_stage("00_install", "Install and check dependencies", local({
# Install R/Bioconductor/GitHub dependencies for GlycoBM Phase I.
# Run from project root: source("scripts/00_install.R")

options(repos = c(CRAN = "https://cloud.r-project.org"))

message("R version: ", as.character(getRversion()))

cran_pkgs <- c(
  "yaml", "data.table", "dplyr", "tidyr", "stringr", "purrr", "readr",
  "ggplot2", "pheatmap", "matrixStats", "remotes", "fs", "here", "curl",
  "ggrepel", "patchwork", "tibble", "R.utils", "Seurat", "readxl"
)

bioc_pkgs <- c(
  "SingleCellExperiment", "SummarizedExperiment", "S4Vectors", "scuttle", "scater",
  "scran", "zellkonverter", "BiocParallel", "HCAData", "rhdf5",
  "AnnotationDbi", "org.Hs.eg.db", "EnsDb.Hsapiens.v86"
)

github_pkgs <- character(0)

# Note: synapser is intentionally NOT installed by default. On Windows/R 4.4+
# it often fails because of reticulate ephemeral Python environments lacking pip.
# Hay annotation downloads are handled in R/utils.R via either existing files,
# synapser if already available, or a Python synapseclient fallback.

install_cran_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing)) {
    message("Installing CRAN packages: ", paste(missing, collapse = ", "))
    install.packages(missing, dependencies = TRUE)
  }
}

install_cran_if_missing(cran_pkgs)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# R 4.5 should use a Bioconductor 3.22/3.21 branch, not the current R 4.6 branch.
# Prefer 3.22 for R 4.5; fall back to BiocManager's own choice if that fails.
rver <- getRversion()
bioc_version <- NULL
if (rver >= "4.6.0") {
  bioc_version <- "3.23"
} else if (rver >= "4.5.0") {
  bioc_version <- "3.22"
}

if (!is.null(bioc_version)) {
  message("Configuring Bioconductor version ", bioc_version, " for R ", as.character(rver))
  tryCatch(
    BiocManager::install(version = bioc_version, ask = FALSE, update = FALSE),
    error = function(e) {
      message("Bioconductor version configuration warning: ", conditionMessage(e))
      message("Continuing with BiocManager's default version for this R installation.")
    }
  )
}

missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing_bioc)) {
  message("Installing Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

# GitHub/auxiliary packages. These are useful but some workflows have manual fallbacks.
for (repo in github_pkgs) {
  pkg <- basename(repo)
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing GitHub package: ", repo)
    tryCatch(
      remotes::install_github(repo, upgrade = "never", dependencies = TRUE),
      error = function(e) {
        message("Could not install ", repo, ": ", conditionMessage(e))
        message("This is not fatal if you use the corresponding manual dataset download fallback.")
      }
    )
  }
}

# Final check for critical packages.
critical <- c("SingleCellExperiment", "SummarizedExperiment", "S4Vectors", "scuttle", "zellkonverter")
still_missing <- critical[!vapply(critical, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(still_missing)) {
  stop(
    "Critical packages are still missing: ", paste(still_missing, collapse = ", "), "\n",
    "Try restarting R/RStudio and rerun source('scripts/00_install.R').\n",
    "If the problem persists on R 4.5, run manually:\n",
    "install.packages('BiocManager')\n",
    "BiocManager::install(version = '3.22')\n",
    "BiocManager::install(c('", paste(still_missing, collapse = "','"), "'), ask = FALSE, update = FALSE)"
  )
}

message("Dependency installation complete.")
}))
# ============================================================================
# Embedded helper functions
# ============================================================================

# ---- BEGIN EMBEDDED HELPER: utils.R ----
# Utility functions for GlycoBM Phase I

required_pkgs <- c(
  "data.table", "dplyr", "tidyr", "stringr", "purrr", "Matrix",
  "SingleCellExperiment", "SummarizedExperiment", "S4Vectors",
  "matrixStats"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing_pkgs)) {
  stop(
    "Missing required packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Run the 00_install stage of AML_glycome_complete_pipeline.R first. ",
    "Note: several dependencies are Bioconductor packages, not CRAN packages. ",
    "For a minimal manual fix, run: install.packages('BiocManager'); ",
    "BiocManager::install(c('", paste(missing_pkgs, collapse = "','"), "'), ask = FALSE, update = FALSE)"
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(Matrix)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(matrixStats)
})


# Explicit dplyr/tidyselect aliases. This protects the workflow from
# user-session package masking, especially plyr::count versus dplyr::count.
filter <- dplyr::filter
distinct <- dplyr::distinct
count <- dplyr::count
arrange <- dplyr::arrange
mutate <- dplyr::mutate
group_by <- dplyr::group_by
summarise <- dplyr::summarise
summarize <- dplyr::summarize
select <- dplyr::select
left_join <- dplyr::left_join
bind_rows <- dplyr::bind_rows
slice_head <- dplyr::slice_head
n_distinct <- dplyr::n_distinct
desc <- dplyr::desc
row_number <- dplyr::row_number
n <- dplyr::n
case_when <- dplyr::case_when
all_of <- dplyr::all_of

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || all(is.na(x))) y else x

project_root <- function() {
  wd <- getwd()
  if (file.exists(file.path(wd, "config", "config.yml"))) return(wd)
  stop("Please run from project root containing config/config.yml")
}

load_config <- function(path = file.path(project_root(), "config", "config.yml")) {
  yaml::read_yaml(path)
}

ensure_dirs <- function() {
  dirs <- c(
    "data/raw/hay_hca", "data/raw/hay_manual", "data/raw/lee_disco", "data/raw/lee_disco_manual",
    "data/raw/glyco", "data/processed", "results/tables", "results/figures", "logs"
  )
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
}

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
  message(msg)
  dir.create("logs", showWarnings = FALSE)
  cat(msg, "\n", file = file.path("logs", "workflow.log"), append = TRUE)
}

safe_download <- function(url, destfile, overwrite = FALSE, quiet = FALSE) {
  dir.create(dirname(destfile), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(destfile) && !overwrite) {
    log_msg("Using existing file: ", destfile)
    return(destfile)
  }
  log_msg("Downloading: ", url)
  ok <- FALSE
  try({
    utils::download.file(url, destfile, mode = "wb", quiet = quiet)
    ok <- file.exists(destfile) && file.info(destfile)$size > 0
  }, silent = TRUE)
  if (!ok && requireNamespace("curl", quietly = TRUE)) {
    try({
      curl::curl_download(url, destfile, quiet = quiet)
      ok <- file.exists(destfile) && file.info(destfile)$size > 0
    }, silent = TRUE)
  }
  if (!ok) stop("Download failed: ", url)
  destfile
}

clean_gene_symbols <- function(x) {
  x <- as.character(x)
  x <- sub("^.*\\|", "", x)
  x <- sub("\\..*$", "", x)
  toupper(trimws(x))
}

make_unique_symbols <- function(symbols) {
  symbols <- as.character(symbols)
  symbols[is.na(symbols) | symbols == ""] <- paste0("UNKNOWN_", seq_len(sum(is.na(symbols) | symbols == "")))
  make.unique(symbols)
}

first_existing_assay <- function(sce, candidates = c("counts", "X", "logcounts", "data")) {
  an <- SummarizedExperiment::assayNames(sce)
  hit <- candidates[candidates %in% an][1]
  if (is.na(hit) || length(hit) == 0) hit <- an[1]
  hit
}


inspect_h5_structure <- function(path, out_dir = "results/tables/h5_structure") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(out_dir, paste0(tools::file_path_sans_ext(basename(path)), "_h5ls.tsv"))
  if (!requireNamespace("rhdf5", quietly = TRUE)) {
    log_msg("rhdf5 is not installed; cannot inspect H5 structure for ", path)
    return(invisible(NULL))
  }
  h5 <- tryCatch(rhdf5::h5ls(path, recursive = TRUE), error = function(e) NULL)
  if (is.null(h5)) return(invisible(NULL))
  data.table::fwrite(as.data.frame(h5), out, sep = "\t")
  log_msg("Wrote H5 structure: ", out)
  invisible(out)
}

h5_path_join <- function(group, name) {
  group <- ifelse(group == "/", "", group)
  paste0(group, "/", name)
}

h5_read_if_exists <- function(path, dataset) {
  tryCatch(rhdf5::h5read(path, dataset), error = function(e) NULL)
}

as_character_h5 <- function(x) {
  if (is.null(x)) return(NULL)
  x <- as.vector(x)
  if (is.raw(x)) x <- rawToChar(x)
  x <- as.character(x)
  x
}

find_h5_dataset <- function(h5, patterns, dims_match = NULL, dclass_pattern = NULL) {
  ds <- h5[h5$otype == "H5I_DATASET", , drop = FALSE]
  if (!is.null(dclass_pattern) && "dclass" %in% colnames(ds)) {
    ds <- ds[grepl(dclass_pattern, ds$dclass, ignore.case = TRUE), , drop = FALSE]
  }
  ds$full <- h5_path_join(ds$group, ds$name)
  for (p in patterns) {
    hit <- ds[grepl(p, ds$full, ignore.case = TRUE), , drop = FALSE]
    if (!is.null(dims_match) && nrow(hit)) {
      hit <- hit[vapply(hit$dim, function(d) any(grepl(dims_match, d, fixed = TRUE)), logical(1)), , drop = FALSE]
    }
    if (nrow(hit)) return(hit$full[1])
  }
  NA_character_
}


read_sparse_h5_group <- function(path, group) {
  if (!requireNamespace("rhdf5", quietly = TRUE)) stop("rhdf5 required")

  data <- h5_read_if_exists(path, paste0(group, "/data"))
  indices <- h5_read_if_exists(path, paste0(group, "/indices"))
  indptr <- h5_read_if_exists(path, paste0(group, "/indptr"))
  shape <- h5_read_if_exists(path, paste0(group, "/shape"))
  if (is.null(data) || is.null(indices) || is.null(indptr) || is.null(shape)) return(NULL)

  shape <- as.integer(shape)
  data <- as.numeric(data)
  indices <- as.integer(indices)
  indptr <- as.integer(indptr)

  # Prefer orientation inferred from 10X-style barcodes/features when present.
  barcodes <- as_character_h5(h5_read_if_exists(path, paste0(group, "/barcodes")))
  genes <- as_character_h5(h5_read_if_exists(path, paste0(group, "/features/name")))
  if (is.null(genes)) genes <- as_character_h5(h5_read_if_exists(path, paste0(group, "/features/id")))

  n_cells <- length(barcodes)
  n_genes <- length(genes)

  # 10X CSC: genes x cells, p length = n_cells + 1.
  if (n_genes > 0 && n_cells > 0 && length(shape) == 2 &&
      shape[1] == n_genes && shape[2] == n_cells && length(indptr) == n_cells + 1) {
    mat <- methods::new(
      "dgCMatrix",
      i = indices,
      p = indptr,
      x = data,
      Dim = as.integer(c(n_genes, n_cells))
    )
    rownames(mat) <- make_unique_symbols(clean_gene_symbols(genes))
    colnames(mat) <- make.unique(as.character(barcodes))
    return(mat)
  }

  # CSR-like: cells x genes, p length = n_cells + 1; convert to genes x cells.
  if (n_genes > 0 && n_cells > 0 && length(shape) == 2 &&
      shape[1] == n_cells && shape[2] == n_genes && length(indptr) == n_cells + 1) {
    row_index <- rep.int(seq_len(n_cells), diff(indptr))
    mat_cg <- Matrix::sparseMatrix(
      i = row_index,
      j = indices + 1L,
      x = data,
      dims = as.integer(c(n_cells, n_genes))
    )
    mat <- Matrix::t(mat_cg)
    rownames(mat) <- make_unique_symbols(clean_gene_symbols(genes))
    colnames(mat) <- make.unique(as.character(barcodes))
    return(mat)
  }

  # Generic fallback when barcodes/features were absent.
  if (length(indptr) == shape[2] + 1) {
    mat <- Matrix::sparseMatrix(
      i = indices + 1L,
      p = indptr,
      x = data,
      dims = shape
    )
  } else if (length(indptr) == shape[1] + 1) {
    row_index <- rep.int(seq_len(shape[1]), diff(indptr))
    mat <- Matrix::sparseMatrix(
      i = row_index,
      j = indices + 1L,
      x = data,
      dims = shape
    )
    mat <- Matrix::t(mat)
  } else {
    return(NULL)
  }
  mat
}

read_10x_like_h5 <- function(path, group = "/matrix") {
  mat <- read_sparse_h5_group(path, group)
  if (is.null(mat)) stop("No 10X-like sparse matrix found at ", group)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mat))
  SummarizedExperiment::rowData(sce)$gene_symbol <- rownames(mat)
  sce
}


read_disco_h5_generic <- function(path) {
  if (!requireNamespace("rhdf5", quietly = TRUE)) stop("rhdf5 required for generic DISCO H5 parser")
  h5 <- rhdf5::h5ls(path, recursive = TRUE)
  data_paths <- h5_path_join(h5$group, h5$name)

  # Try sparse matrix groups first: /X, /matrix, /raw/X, or any group containing data/indices/indptr/shape.
  groups <- unique(h5$group)
  candidate_groups <- unique(c("/X", "/matrix", "/raw/X", groups))
  mat <- NULL
  used_group <- NA_character_
  for (g in candidate_groups) {
    if (all(paste0(g, c("/data", "/indices", "/indptr", "/shape")) %in% data_paths)) {
      mat <- tryCatch(read_sparse_h5_group(path, g), error = function(e) NULL)
      if (!is.null(mat)) { used_group <- g; break }
    }
  }

  # Fallback: largest 2D numeric dataset.
  if (is.null(mat)) {
    ds <- h5[h5$otype == "H5I_DATASET" & grepl("FLOAT|INTEGER", h5$dclass, ignore.case = TRUE), , drop = FALSE]
    ds$full <- h5_path_join(ds$group, ds$name)
    ds$ndim <- vapply(strsplit(as.character(ds$dim), " x ", fixed = TRUE), length, integer(1))
    ds <- ds[ds$ndim == 2, , drop = FALSE]
    if (nrow(ds)) {
      dims <- strsplit(as.character(ds$dim), " x ", fixed = TRUE)
      sizes <- vapply(dims, function(x) prod(as.numeric(x)), numeric(1))
      chosen <- ds$full[which.max(sizes)]
      dense <- rhdf5::h5read(path, chosen)
      mat <- Matrix::Matrix(as.matrix(dense), sparse = TRUE)
      used_group <- dirname(chosen)
    }
  }
  if (is.null(mat)) stop("Generic H5 parser did not identify an expression matrix.")

  nr <- nrow(mat); nc <- ncol(mat)
  char_ds <- h5[h5$otype == "H5I_DATASET" & grepl("STRING", h5$dclass, ignore.case = TRUE), , drop = FALSE]
  char_ds$full <- h5_path_join(char_ds$group, char_ds$name)
  gene_patterns <- c("/var/.+name$", "/var/.+symbol$", "/var/gene", "/features/name$", "/genes$", "/gene_names$", "/features/id$")
  cell_patterns <- c("/obs/.+name$", "/obs/barcode", "/barcodes$", "/cell", "/cells$")

  read_first_len <- function(patterns, target_len) {
    for (p in patterns) {
      hits <- char_ds$full[grepl(p, char_ds$full, ignore.case = TRUE)]
      for (hp in hits) {
        val <- as_character_h5(h5_read_if_exists(path, hp))
        if (!is.null(val) && length(val) == target_len) return(val)
      }
    }
    NULL
  }
  genes <- read_first_len(gene_patterns, nr)
  cells <- read_first_len(cell_patterns, nc)
  if (is.null(genes)) genes <- paste0("GENE_", seq_len(nr))
  if (is.null(cells)) cells <- paste0("CELL_", seq_len(nc))
  rownames(mat) <- make_unique_symbols(clean_gene_symbols(genes))
  colnames(mat) <- make.unique(as.character(cells))

  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mat))

  # Attach any obs-level string/numeric metadata with length equal to nc.
  obs_hits <- h5[h5$otype == "H5I_DATASET" & grepl("^/obs|metadata|meta|cell", h5_path_join(h5$group, h5$name), ignore.case = TRUE), , drop = FALSE]
  if (nrow(obs_hits)) {
    obs_hits$full <- h5_path_join(obs_hits$group, obs_hits$name)
    for (hp in unique(obs_hits$full)) {
      val <- h5_read_if_exists(path, hp)
      if (is.null(val)) next
      val <- as.vector(val)
      if (length(val) == nc) {
        nm <- make.names(basename(hp), unique = TRUE)
        SummarizedExperiment::colData(sce)[[nm]] <- as.character(val)
      }
    }
  }
  log_msg("Parsed generic H5 as SingleCellExperiment using group/dataset: ", used_group,
          " [", nr, " genes x ", nc, " cells].")
  sce
}

read_any_sc_object <- function(path) {
  log_msg("Reading single-cell object: ", path)
  ext <- tolower(tools::file_ext(path))
  if (grepl("h5ad$", path, ignore.case = TRUE)) {
    if (!requireNamespace("zellkonverter", quietly = TRUE)) stop("zellkonverter required for h5ad")
    return(zellkonverter::readH5AD(path))
  }
  if (grepl("rds$", path, ignore.case = TRUE)) {
    obj <- readRDS(path)
    if (inherits(obj, "SingleCellExperiment")) return(obj)
    if (inherits(obj, "Seurat")) {
      if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat required to convert Seurat object")
      return(Seurat::as.SingleCellExperiment(obj))
    }
    stop("RDS is not SingleCellExperiment or Seurat: ", path)
  }
  if (grepl("h5$|hdf5$", path, ignore.case = TRUE)) {
    # Try common formats. DISCO H5 files may be h5ad-like or 10X-like depending on release.
    if (requireNamespace("zellkonverter", quietly = TRUE)) {
      sce <- tryCatch(zellkonverter::readH5AD(path), error = function(e) NULL)
      if (!is.null(sce)) return(sce)
    }
    if (requireNamespace("Seurat", quietly = TRUE)) {
      mat <- tryCatch(Seurat::Read10X_h5(path), error = function(e) NULL)
      if (!is.null(mat)) {
        if (is.list(mat)) mat <- mat[[1]]
        sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mat))
        return(sce)
      }
    }
    sce <- tryCatch(read_disco_h5_generic(path), error = function(e) NULL)
    if (!is.null(sce)) return(sce)
    inspect_h5_structure(path)
    stop("Could not parse H5 file. H5 structure was written to results/tables/h5_structure if rhdf5 is installed: ", path)
  }
  stop("Unsupported file extension: ", path)
}


has_informative_celltype <- function(sce) {
  md <- as.data.frame(SummarizedExperiment::colData(sce))
  if (!ncol(md)) return(FALSE)
  cn <- tolower(colnames(md))
  cell_cols <- colnames(md)[grepl("cell.?type|annotation|cluster.?label|label|population|predicted|celltype", cn)]
  if (!length(cell_cols)) return(FALSE)
  vals <- unique(unlist(lapply(cell_cols, function(cc) as.character(md[[cc]]))))
  vals <- vals[!is.na(vals) & vals != "" & vals != "unannotated"]
  length(vals) > 1
}

annotate_with_disco_cellid_if_needed <- function(sce, cfg, dataset_label = "Lee_DISCO") {
  if (!isTRUE(cfg$lee_annotate_unannotated_with_cellid %||% FALSE)) return(sce)
  if (has_informative_celltype(sce)) return(sce)
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    log_msg("Seurat not installed; cannot run CELLiD annotation. Keeping cells as unannotated.")
    return(sce)
  }
  if (!requireNamespace("DISCOtoolkit", quietly = TRUE)) {
    log_msg("DISCOtoolkit not installed; cannot run CELLiD annotation. Keeping cells as unannotated.")
    return(sce)
  }

  assay_name <- first_existing_assay(sce, c("counts", "X"))
  counts <- SummarizedExperiment::assay(sce, assay_name)
  log_msg(dataset_label, ": running Seurat clustering before DISCO CELLiD annotation.")
  seu <- tryCatch({
    obj <- Seurat::CreateSeuratObject(counts = counts, project = dataset_label, min.cells = 0, min.features = 0)
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
    npcs <- min(30, max(5, ncol(obj) - 1))
    obj <- Seurat::RunPCA(obj, npcs = npcs, verbose = FALSE)
    obj <- Seurat::FindNeighbors(obj, dims = seq_len(min(20, npcs)), verbose = FALSE)
    obj <- Seurat::FindClusters(obj, resolution = cfg$lee_cluster_resolution %||% 0.6, verbose = FALSE)
    obj
  }, error = function(e) {
    log_msg(dataset_label, ": Seurat clustering failed: ", conditionMessage(e))
    NULL
  })
  if (is.null(seu)) return(sce)

  atlas <- cfg$lee_cellid_atlas %||% "blood"
  pred <- tryCatch({
    DISCOtoolkit::CELLiDCluster(seu, atlas = atlas)
  }, error = function(e) {
    log_msg(dataset_label, ": DISCO CELLiD annotation failed: ", conditionMessage(e))
    NULL
  })
  if (is.null(pred) || !nrow(as.data.frame(pred))) return(sce)

  pred <- as.data.frame(pred)
  cluster_col <- colnames(pred)[tolower(colnames(pred)) %in% c("cluster", "seurat_clusters")][1]
  type_col <- colnames(pred)[grepl("predicted|cell.*type|label", tolower(colnames(pred)))][1]
  if (is.na(cluster_col) || is.na(type_col)) {
    log_msg(dataset_label, ": CELLiD returned predictions but expected columns were not found.")
    return(sce)
  }

  cluster_map <- stats::setNames(as.character(pred[[type_col]]), as.character(pred[[cluster_col]]))
  cl <- as.character(Seurat::Idents(seu))
  sce$cell_type_cellid <- unname(cluster_map[cl])
  sce$seurat_cluster <- cl
  sce$cell_type <- sce$cell_type_cellid
  log_msg(dataset_label, ": assigned CELLiD labels to ", sum(!is.na(sce$cell_type)), " cells using atlas=", atlas, ".")
  sce
}

standardize_sce <- function(sce, dataset_id) {
  # Ensure gene symbols are rownames where possible.
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  symbol_candidates <- c("gene_symbol", "Gene", "gene", "Symbol", "symbol", "feature_name", "name", "ID")
  symbol_col <- symbol_candidates[symbol_candidates %in% colnames(rd)][1]
  if (!is.na(symbol_col) && length(symbol_col) > 0) {
    syms <- rd[[symbol_col]]
    if (sum(!is.na(syms) & syms != "") > nrow(sce) * 0.5) rownames(sce) <- make_unique_symbols(syms)
  }
  rownames(sce) <- make_unique_symbols(clean_gene_symbols(rownames(sce)))
  sce$dataset_id <- dataset_id
  sce
}

infer_metadata_columns <- function(sce, dataset_id = NA_character_) {
  md <- as.data.frame(SummarizedExperiment::colData(sce))
  cn <- colnames(md)
  cn_lower <- tolower(cn)

  find_col <- function(patterns) {
    idx <- which(vapply(patterns, function(p) any(grepl(p, cn_lower)), logical(1)))[1]
    if (!is.na(idx)) {
      p <- patterns[idx]
      return(cn[grepl(p, cn_lower)][1])
    }
    NA_character_
  }

  donor_col <- find_col(c("^donor$", "donor", "individual", "patient", "subject", "sample", "orig.ident", "batch"))
  cell_col <- find_col(c("cell.?type", "annotation", "cluster.?label", "label", "population", "predicted", "celltype", "cell_type"))

  if (is.na(donor_col)) {
    md$donor_auto <- dataset_id
    donor_col <- "donor_auto"
  }
  if (is.na(cell_col)) {
    # Last resort: use existing colLabels, otherwise create a placeholder.
    lbl <- tryCatch(SingleCellExperiment::colLabels(sce), error = function(e) NULL)
    if (!is.null(lbl)) {
      md$celltype_auto <- as.character(lbl)
    } else {
      md$celltype_auto <- "unannotated"
    }
    cell_col <- "celltype_auto"
  }
  list(metadata = md, donor_col = donor_col, celltype_col = cell_col)
}

add_qc_metrics <- function(sce) {
  assay_name <- first_existing_assay(sce, c("counts", "X"))
  mat <- SummarizedExperiment::assay(sce, assay_name)
  if (!inherits(mat, "dgCMatrix")) mat <- methods::as(mat, "dgCMatrix")

  detected <- Matrix::colSums(mat > 0)
  total <- Matrix::colSums(mat)
  mt <- grepl("^MT-", rownames(mat), ignore.case = FALSE)
  mito_total <- if (any(mt)) Matrix::colSums(mat[mt, , drop = FALSE]) else rep(0, ncol(mat))
  mito_percent <- ifelse(total > 0, 100 * mito_total / total, NA_real_)

  SummarizedExperiment::colData(sce)$detected <- as.numeric(detected)
  SummarizedExperiment::colData(sce)$sum <- as.numeric(total)
  SummarizedExperiment::colData(sce)$subsets_Mito_sum <- as.numeric(mito_total)
  SummarizedExperiment::colData(sce)$subsets_Mito_percent <- as.numeric(mito_percent)
  sce
}

qc_filter_sce <- function(sce, cfg) {
  sce <- add_qc_metrics(sce)
  keep <- sce$detected >= (cfg$min_genes_detected_per_cell %||% 200)
  mito_col <- "subsets_Mito_percent"
  if (mito_col %in% colnames(SummarizedExperiment::colData(sce))) {
    keep <- keep & (sce[[mito_col]] <= (cfg$max_mito_percent %||% 25) | is.na(sce[[mito_col]]))
  }
  log_msg("QC retained ", sum(keep), " / ", length(keep), " cells.")
  sce[, keep]
}

normalize_sce_logcounts <- function(sce) {
  if (!"logcounts" %in% SummarizedExperiment::assayNames(sce)) {
    assay_name <- first_existing_assay(sce, c("counts", "X"))
    mat <- SummarizedExperiment::assay(sce, assay_name)
    if (!inherits(mat, "dgCMatrix")) mat <- methods::as(mat, "dgCMatrix")
    lib <- Matrix::colSums(mat)
    sf <- lib / stats::median(lib[lib > 0], na.rm = TRUE)
    sf[!is.finite(sf) | sf <= 0] <- 1
    logcounts <- log2(t(t(mat) / sf) + 1)
    SummarizedExperiment::assay(sce, "logcounts") <- logcounts
  }
  sce
}


# Version-stable sparse pseudobulk aggregation.
# Avoids scuttle::aggregateAcrossCells(), whose argument names changed across
# Bioconductor releases and can fail with: unused argument (assay.type=...).
aggregate_counts_by_group <- function(counts, groups) {
  groups <- as.character(groups)
  if (length(groups) != ncol(counts)) {
    stop("Length of groups must equal number of cells/columns in counts.")
  }
  f <- factor(groups, levels = unique(groups))
  if (!inherits(counts, "dgCMatrix")) {
    counts <- methods::as(counts, "dgCMatrix")
  }
  design <- Matrix::sparseMatrix(
    i = seq_along(f),
    j = as.integer(f),
    x = 1,
    dims = c(length(f), nlevels(f)),
    dimnames = list(colnames(counts), levels(f))
  )
  out <- counts %*% design
  colnames(out) <- levels(f)
  rownames(out) <- rownames(counts)
  methods::as(out, "dgCMatrix")
}

metadata_column_summary <- function(sce, dataset_label, out_dir = "results/tables/metadata_diagnostics") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  md <- as.data.frame(SummarizedExperiment::colData(sce))
  if (!ncol(md)) return(invisible(NULL))
  out <- data.frame(
    dataset = dataset_label,
    column = colnames(md),
    class = vapply(md, function(x) paste(class(x), collapse = ";"), character(1)),
    n_unique = vapply(md, function(x) length(unique(as.character(x))), integer(1)),
    n_missing = vapply(md, function(x) sum(is.na(x) | as.character(x) == ""), integer(1)),
    example_values = vapply(md, function(x) paste(utils::head(unique(as.character(x)), 8), collapse = " | "), character(1)),
    stringsAsFactors = FALSE
  )
  data.table::fwrite(out, file.path(out_dir, paste0(gsub("[^A-Za-z0-9_]+", "_", dataset_label), "_coldata_summary.tsv")), sep = "\t")
  invisible(out)
}

config_metadata_override <- function(cfg, dataset_label, what = c("donor", "celltype")) {
  what <- match.arg(what)
  key <- paste0(tolower(gsub("[^A-Za-z0-9]+", "_", dataset_label)), "_", what, "_col")
  val <- cfg[[key]]
  if (!is.null(val) && length(val) == 1 && !is.na(val) && nzchar(val)) return(val)
  # Friendly aliases for the two built-in datasets.
  aliases <- switch(
    dataset_label,
    Hay_HCA_2018 = c(paste0("hay_", what, "_col")),
    Lee_DISCO = c(paste0("lee_", what, "_col")),
    character()
  )
  for (a in aliases) {
    val <- cfg[[a]]
    if (!is.null(val) && length(val) == 1 && !is.na(val) && nzchar(val)) return(val)
  }
  NA_character_
}

make_pseudobulk <- function(sce, dataset_label, cfg) {
  sce <- standardize_sce(sce, dataset_label)
  metadata_column_summary(sce, dataset_label)
  meta_info <- infer_metadata_columns(sce, dataset_label)
  md <- meta_info$metadata
  donor_col <- meta_info$donor_col
  cell_col <- meta_info$celltype_col

  donor_override <- config_metadata_override(cfg, dataset_label, "donor")
  cell_override <- config_metadata_override(cfg, dataset_label, "celltype")
  if (!is.na(donor_override) && donor_override %in% colnames(md)) donor_col <- donor_override
  if (!is.na(cell_override) && cell_override %in% colnames(md)) cell_col <- cell_override

  donor <- as.character(md[[donor_col]])
  celltype <- as.character(md[[cell_col]])
  donor[is.na(donor) | donor == ""] <- dataset_label
  celltype[is.na(celltype) | celltype == ""] <- "unannotated"

  if (length(unique(celltype)) <= 1) {
    log_msg(dataset_label, ": WARNING - only one cell-type label detected ('", unique(celltype)[1], "'). Check results/tables/metadata_diagnostics and set hay_celltype_col/lee_celltype_col in config.yml if needed.")
  }

  sce$glycobm_donor <- donor
  sce$glycobm_celltype <- celltype
  sce$glycobm_group <- paste(dataset_label, donor, celltype, sep = "__")

  tab <- as.data.frame(table(group = sce$glycobm_group), stringsAsFactors = FALSE)
  keep_groups <- tab$group[tab$Freq >= (cfg$min_cells_per_pseudobulk %||% 20)]
  sce <- sce[, sce$glycobm_group %in% keep_groups]
  tab <- tab[tab$group %in% keep_groups, , drop = FALSE]
  log_msg(dataset_label, ": retained ", length(unique(sce$glycobm_group)), " pseudobulk groups after min-cell filter.")

  if (!ncol(sce)) stop(dataset_label, ": no cells left after pseudobulk min-cell filter.")

  assay_name <- first_existing_assay(sce, c("counts", "X"))
  counts <- SummarizedExperiment::assay(sce, assay_name)
  pb_counts <- aggregate_counts_by_group(counts, sce$glycobm_group)

  # Parse metadata back out.
  group_ids <- colnames(pb_counts)
  parsed <- strsplit(group_ids, "__", fixed = TRUE)
  pb_meta <- data.frame(
    pseudobulk_id = group_ids,
    dataset = vapply(parsed, `[`, character(1), 1),
    donor = vapply(parsed, function(x) paste(x[2], collapse = ""), character(1)),
    cell_type = vapply(parsed, function(x) paste(x[-c(1, 2)], collapse = "__"), character(1)),
    stringsAsFactors = FALSE
  )
  pb_meta$n_cells <- as.integer(tab$Freq[match(group_ids, tab$group)])
  pb_meta$donor_col_used <- donor_col
  pb_meta$celltype_col_used <- cell_col

  lib <- Matrix::colSums(pb_counts)
  logcpm <- log2(t(t(pb_counts) / pmax(lib, 1)) * (cfg$normalization_scale_factor %||% 1e6) + 1)

  pb <- SingleCellExperiment::SingleCellExperiment(
    assays = list(sum = pb_counts, logcpm = logcpm),
    rowData = SummarizedExperiment::rowData(sce),
    colData = S4Vectors::DataFrame(pb_meta)
  )
  pb
}

load_glyco_modules <- function(path = "resources/glyco_modules_curated.tsv") {
  tbl <- data.table::fread(path) |> as.data.frame()
  tbl$gene_symbol <- clean_gene_symbols(tbl$gene_symbol)
  tbl <- unique(tbl[, c("module", "gene_symbol", "role_note")])
  split(tbl$gene_symbol, tbl$module)
}

score_modules_mean_z <- function(expr, modules, z_within_dataset = TRUE) {
  # expr: genes x samples log-scale expression. Coerce immediately because
  # some Bioconductor assay backends are S4 objects that do not implement
  # direct base subsetting reliably in all package-version combinations.
  mat <- as.matrix(expr)
  rownames(mat) <- clean_gene_symbols(rownames(mat))

  # Collapse duplicated symbols by selecting the row with maximal mean expression.
  if (anyDuplicated(rownames(mat))) {
    rn <- rownames(mat)
    keep <- tapply(seq_along(rn), rn, function(idx) idx[which.max(rowMeans(mat[idx, , drop = FALSE], na.rm = TRUE))])
    mat <- mat[unlist(keep, use.names = FALSE), , drop = FALSE]
  }

  if (z_within_dataset) {
    z <- t(scale(t(mat)))
    z[is.na(z)] <- 0
  } else {
    z <- mat
  }

  out <- lapply(names(modules), function(m) {
    genes <- intersect(clean_gene_symbols(modules[[m]]), rownames(z))
    if (length(genes) < 2) {
      score <- rep(NA_real_, ncol(z))
    } else {
      score <- colMeans(z[genes, , drop = FALSE], na.rm = TRUE)
    }
    data.frame(sample_id = colnames(z), module = m, score = score, n_genes_used = length(genes))
  })
  dplyr::bind_rows(out)
}

score_top_genes <- function(expr, modules, top_n = 20) {
  mat0 <- as.matrix(expr)
  rownames(mat0) <- clean_gene_symbols(rownames(mat0))
  if (anyDuplicated(rownames(mat0))) {
    rn <- rownames(mat0)
    keep <- tapply(seq_along(rn), rn, function(idx) idx[which.max(rowMeans(mat0[idx, , drop = FALSE], na.rm = TRUE))])
    mat0 <- mat0[unlist(keep, use.names = FALSE), , drop = FALSE]
  }
  all_genes <- unique(unlist(modules))
  all_genes <- intersect(clean_gene_symbols(all_genes), rownames(mat0))
  if (!length(all_genes)) return(data.frame())
  mat <- mat0[all_genes, , drop = FALSE]
  gene_mean <- rowMeans(mat, na.rm = TRUE)
  gene_sd <- matrixStats::rowSds(mat, na.rm = TRUE)
  gene_cv <- gene_sd / pmax(abs(gene_mean), 1e-6)
  data.frame(gene_symbol = rownames(mat), mean_logcpm = gene_mean, sd_logcpm = gene_sd, cv = gene_cv) |>
    dplyr::arrange(dplyr::desc(sd_logcpm)) |>
    dplyr::slice_head(n = top_n)
}

broad_celltype_map <- function(cell_type) {
  x <- tolower(cell_type)
  dplyr::case_when(
    str_detect(x, "hsc|stem|mpp") ~ "HSC_MPP",
    str_detect(x, "cmp|gmp|mep|progen|cd34") ~ "HSPC_PROGENITOR",
    str_detect(x, "mono|macroph") ~ "MONOCYTIC",
    str_detect(x, "gran|neut|myeloid|promyel|eosino|basophil|mast") ~ "GRANULOCYTIC_MYELOID",
    str_detect(x, "dc|dendritic|pdc") ~ "DC",
    str_detect(x, "eryth|rbc|red") ~ "ERYTHROID",
    str_detect(x, "mega|platelet") ~ "MEGAKARYOCYTIC",
    str_detect(x, "b cell|b_cell|\\bb\\b|plasma") ~ "B_LINEAGE",
    str_detect(x, "t cell|t_cell|\\bt\\b|nk|nkt") ~ "T_NK",
    str_detect(x, "strom|fibro|msc|mesench|osteo|endo") ~ "STROMAL_NICHE",
    TRUE ~ "OTHER_UNMAPPED"
  )
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(as.data.frame(x), path, sep = "\t")
}


# -------------------------------------------------------------------------
# Hay/HCA annotation attachment utilities
# -------------------------------------------------------------------------

normalize_cell_id_for_match <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub('"', '', x, fixed = TRUE)
  x <- gsub("'", '', x, fixed = TRUE)
  x <- gsub("\\s+", '', x)
  tolower(x)
}

strip_hay_bm_suffix <- function(x) {
  # Hay/MarrowAtlas annotation files often append donor suffixes such as .BM1
  # to barcodes, while the HCAData object usually stores the same IDs without
  # that suffix.  Remove only a final dot-suffix, preserving 10x -1 suffixes.
  sub('\\.[Bb][Mm][A-Za-z0-9_\\-]+$', '', as.character(x))
}

cell_id_variants <- function(x) {
  x0 <- as.character(x)
  x0_nodot <- strip_hay_bm_suffix(x0)
  x1 <- normalize_cell_id_for_match(x0)
  x1_nodot <- normalize_cell_id_for_match(x0_nodot)
  # Keep barcode portion after final underscore. For Hay IDs this often retains
  # the sequencing-lane prefix plus the 10x barcode, e.g. 2-AAAC...-1.
  x3 <- normalize_cell_id_for_match(sub('^.*_', '', x0_nodot))
  # Keep barcode portion after the first hyphen, preserving the 10x -1 suffix.
  # This is useful when donor/run prefixes differ between annotation resources.
  x4 <- normalize_cell_id_for_match(sub('^[^-]+-', '', x0_nodot))
  cbind(
    exact = x1,
    exact_without_dot_suffix = x1_nodot,
    after_last_underscore = x3,
    after_first_hyphen = x4
  )
}

looks_like_cell_id_values <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != '']
  if (!length(x)) return(FALSE)
  x <- utils::head(x, min(2000, length(x)))
  # Hay/MarrowAtlas IDs frequently include MantonBM, HiSeq, and a 10x barcode suffix.
  mean(grepl('MantonBM|HiSeq|[-_][ACGT]{8,}[-_]?1(\\.|$)', x, ignore.case = TRUE)) >= 0.05
}

read_annotation_file_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  out <- list()
  if (ext %in% c('xlsx', 'xls')) {
    if (!requireNamespace('readxl', quietly = TRUE)) {
      log_msg('readxl not installed; cannot read ', path)
      return(out)
    }
    sheets <- tryCatch(readxl::excel_sheets(path), error = function(e) character())
    if (!length(sheets)) return(out)
    for (sh in sheets) {
      dat <- tryCatch(as.data.frame(readxl::read_excel(path, sheet = sh)), error = function(e) NULL)
      if (!is.null(dat) && nrow(dat)) out[[paste0(basename(path), '__', make.names(sh))]] <- dat
    }
  } else if (ext %in% c('txt', 'tsv', 'csv')) {
    dat <- tryCatch(data.table::fread(path, data.table = FALSE), error = function(e) NULL)
    if (!is.null(dat) && nrow(dat)) out[[basename(path)]] <- dat
  }
  out
}

find_best_cell_id_column <- function(ann, sce_ids) {
  if (!nrow(ann) || !length(sce_ids)) return(NULL)
  ann <- as.data.frame(ann)
  sce_var <- cell_id_variants(sce_ids)
  n_cells <- length(sce_ids)

  best <- list(
    column = NA_character_, sce_variant = NA_character_, ann_variant = NA_character_,
    variant = NA_character_, n_match = 0L, match_index = integer(), score = -Inf
  )

  for (cc in colnames(ann)) {
    vals <- ann[[cc]]
    if (is.factor(vals)) vals <- as.character(vals)
    if (is.list(vals) || length(vals) != nrow(ann)) next

    id_name <- grepl('(^|_)(barcode|cell|uid|cell.?id)($|_)|barcode|cell|uid|cell.?id', cc, ignore.case = TRUE)

    # Skip numeric columns unless their name strongly suggests true cell IDs.
    if (is.numeric(vals) && !id_name) next

    vals_chr <- as.character(vals)
    vals_nonempty <- vals_chr[!is.na(vals_chr) & vals_chr != '']
    if (!length(vals_nonempty)) next

    # Do not treat ordinary gene-symbol/marker columns as cell IDs.  A candidate
    # ID column must either be named like a cell/barcode/uid column or contain
    # values that look like Hay/Manton/10x cell identifiers.
    if (!id_name && !looks_like_cell_id_values(vals_nonempty)) next

    ann_var <- cell_id_variants(vals_chr)

    for (sv in colnames(sce_var)) {
      sce_norm <- sce_var[, sv]
      sce_nonempty <- sce_norm[!is.na(sce_norm) & sce_norm != '']
      sce_unique <- length(unique(sce_nonempty))
      # Reject degenerate SCE variants such as extracting only the final 10x suffix.
      if (sce_unique < max(100L, floor(0.10 * length(sce_nonempty)))) next

      for (av in colnames(ann_var)) {
        ann_norm <- ann_var[, av]
        ann_nonempty <- ann_norm[!is.na(ann_norm) & ann_norm != '']
        ann_unique <- length(unique(ann_nonempty))
        if (ann_unique < max(100L, floor(0.10 * length(ann_nonempty)))) next

        # Duplicate-heavy annotation keys create false full matches via match().
        dup_frac <- 1 - ann_unique / max(1, length(ann_nonempty))
        if (dup_frac > 0.25) next

        match_index <- match(sce_norm, ann_norm)
        n_match <- sum(!is.na(match_index))
        if (n_match == 0L) next

        # Prefer full-ID matches over lossy variants when match counts are close.
        variant_bonus <- 0
        if (sv == 'exact' && av == 'exact') variant_bonus <- variant_bonus + 30
        if (sv == 'exact' && av == 'exact_without_dot_suffix') variant_bonus <- variant_bonus + 25
        if (sv == 'exact_without_dot_suffix' && av == 'exact_without_dot_suffix') variant_bonus <- variant_bonus + 20
        if (grepl('after_first_hyphen|after_last_underscore', sv) || grepl('after_first_hyphen|after_last_underscore', av)) variant_bonus <- variant_bonus - 5
        if (id_name) variant_bonus <- variant_bonus + 10
        score <- n_match + variant_bonus

        if (score > best$score) {
          best <- list(
            column = cc,
            sce_variant = sv,
            ann_variant = av,
            variant = paste0('sce:', sv, '/ann:', av),
            n_match = as.integer(n_match),
            match_index = match_index,
            score = score
          )
        }
      }
    }
  }
  if (best$n_match == 0L) return(NULL)
  best
}

simplify_annotation_column_name <- function(file_label, col) {
  prefix <- tools::file_path_sans_ext(gsub('[^A-Za-z0-9]+', '_', file_label))
  col <- gsub('[^A-Za-z0-9]+', '_', col)
  paste0('hay_ann_', prefix, '__', col)
}


find_python_for_synapse <- function() {
  # Prefer explicit override, then Windows py launcher, then python/python3 on PATH.
  override <- Sys.getenv('GLYCOBM_PYTHON', unset = '')
  if (nzchar(override) && file.exists(override)) return(list(cmd = override, args_prefix = character()))

  py <- Sys.which('py')
  if (nzchar(py)) return(list(cmd = py, args_prefix = c('-3')))

  python <- Sys.which('python')
  if (nzchar(python)) return(list(cmd = python, args_prefix = character()))

  python3 <- Sys.which('python3')
  if (nzchar(python3)) return(list(cmd = python3, args_prefix = character()))

  NULL
}

system2_capture <- function(command, args, ...) {
  out <- tryCatch(system2(command, args = args, stdout = TRUE, stderr = TRUE, ...), error = function(e) structure(character(), status = 1, condition = e))
  status <- attr(out, 'status')
  if (is.null(status)) status <- 0L
  list(status = status, output = out)
}

download_hay_annotation_with_python <- function(ids, out_dir) {
  py <- find_python_for_synapse()
  if (is.null(py)) {
    log_msg('No Python executable found for synapseclient fallback. Set GLYCOBM_PYTHON to a Python path or download Hay annotation files manually.')
    return(character())
  }

  log_msg('Trying Python synapseclient fallback using: ', paste(c(py$cmd, py$args_prefix), collapse = ' '))

  # Ensure pip is present where possible.
  invisible(system2_capture(py$cmd, c(py$args_prefix, '-m', 'ensurepip', '--upgrade')))

  # Install/upgrade synapseclient. Keep this outside reticulate to avoid reticulate ephemeral-env issues.
  pip <- system2_capture(py$cmd, c(py$args_prefix, '-m', 'pip', 'install', '--user', '--upgrade', 'synapseclient'))
  if (pip$status != 0L) {
    log_msg('Python pip install synapseclient failed. Output: ', paste(utils::tail(pip$output, 8), collapse = ' | '))
    return(character())
  }

  script <- file.path(tempdir(), 'glycobm_download_synapse_annotations.py')
  ids_py <- paste(sprintf('%s', ids), collapse = ',')
  py_code <- paste0(
"import os, sys\n",
"out_dir = sys.argv[1]\n",
"ids = sys.argv[2].split(',') if len(sys.argv) > 2 and sys.argv[2] else []\n",
"os.makedirs(out_dir, exist_ok=True)\n",
"import synapseclient\n",
"syn = synapseclient.Synapse()\n",
"token = os.environ.get('SYNAPSE_AUTH_TOKEN', '')\n",
"try:\n",
"    if token:\n",
"        syn.login(authToken=token, silent=True)\n",
"    else:\n",
"        syn.login(silent=True)\n",
"except Exception as e:\n",
"    print('Synapse login warning:', repr(e))\n",
"for sid in ids:\n",
"    try:\n",
"        ent = syn.get(sid, downloadLocation=out_dir)\n",
"        print('DOWNLOADED', sid, getattr(ent, 'path', None))\n",
"    except Exception as e:\n",
"        print('FAILED', sid, repr(e))\n"
  )
  writeLines(py_code, script)
  res <- system2_capture(py$cmd, c(py$args_prefix, script, out_dir, ids_py))
  if (length(res$output)) log_msg('Python synapseclient output: ', paste(utils::tail(res$output, 20), collapse = ' | '))
  list.files(out_dir, pattern = '\\.(xlsx|xls|txt|tsv|csv)$', full.names = TRUE, ignore.case = TRUE)
}

download_hay_annotation_synapse_files <- function(cfg) {
  out_dir <- cfg$hay_annotation_dir %||% 'data/raw/hay_hca_annotations'
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ids <- unlist(cfg$hay_annotation_synapse_ids %||% character())
  if (!length(ids)) return(character())

  existing <- list.files(out_dir, pattern = '\\.(xlsx|xls|txt|tsv|csv)$', full.names = TRUE, ignore.case = TRUE)
  if (length(existing) >= 1L) {
    log_msg('Using existing Hay annotation files: ', length(existing), ' file(s) in ', out_dir)
    return(existing)
  }

  # First use synapser only if the user already has it installed. Do not require it.
  if (requireNamespace('synapser', quietly = TRUE)) {
    log_msg('Trying Hay annotation download via existing synapser installation.')
    tryCatch({
      token <- Sys.getenv('SYNAPSE_AUTH_TOKEN', unset = NA_character_)
      if (!is.na(token) && nzchar(token)) synapser::synLogin(authToken = token, silent = TRUE) else synapser::synLogin(silent = TRUE)
    }, error = function(e) {
      log_msg('Synapse login warning for Hay annotations: ', conditionMessage(e))
    })
    for (sid in ids) {
      tryCatch({
        ent <- synapser::synGet(sid, downloadLocation = out_dir)
        log_msg('Downloaded Hay annotation entity ', sid, ': ', ent$path)
      }, error = function(e) {
        log_msg('Could not download Hay annotation entity ', sid, ': ', conditionMessage(e))
      })
    }
    existing <- list.files(out_dir, pattern = '\\.(xlsx|xls|txt|tsv|csv)$', full.names = TRUE, ignore.case = TRUE)
    if (length(existing)) return(existing)
  } else {
    log_msg('synapser not installed; using Python synapseclient fallback instead.')
  }

  # Python fallback avoids the reticulate/synapser install failure on Windows.
  py_files <- download_hay_annotation_with_python(ids, out_dir)
  if (length(py_files)) return(py_files)

  log_msg('No Hay annotation files downloaded. Manual fallback: download Synapse entities ', paste(ids, collapse = ', '), ' into ', out_dir)
  character()
}

attach_hay_annotations_from_files <- function(sce, cfg, dataset_label = 'Hay_HCA_2018') {
  if (!isTRUE(cfg$hay_attach_synapse_annotations %||% TRUE)) return(sce)

  # Remove stale Hay annotation columns from earlier failed/pilot matching runs.
  # This prevents numeric cluster IDs from an earlier run being promoted again.
  cd0 <- S4Vectors::DataFrame(SummarizedExperiment::colData(sce))
  stale <- grepl('^hay_ann_', colnames(cd0)) | colnames(cd0) %in% c('cell_type_hay_annotation', 'cell_type')
  if (any(stale)) {
    SummarizedExperiment::colData(sce) <- cd0[, !stale, drop = FALSE]
  }

  files <- download_hay_annotation_synapse_files(cfg)
  if (!length(files)) {
    log_msg(dataset_label, ': no Hay annotation files available to attach.')
    return(sce)
  }
  sce_ids <- as.character(colnames(sce))
  if ('Barcode' %in% colnames(as.data.frame(SummarizedExperiment::colData(sce)))) {
    sce_ids <- as.character(SummarizedExperiment::colData(sce)$Barcode)
  }
  report <- list()
  attached_cols <- 0L
  for (fp in files) {
    tabs <- read_annotation_file_any(fp)
    if (!length(tabs)) next
    for (nm in names(tabs)) {
      # Marker-gene and centroid sheets are not cell-level metadata.  They may
      # contain high-cardinality gene symbols that can create spurious barcode
      # matches under permissive normalization, so skip them explicitly.
      if (grepl('MarkerGenes|MarkerFinder|centroid', nm, ignore.case = TRUE)) next
      ann <- as.data.frame(tabs[[nm]])
      best <- find_best_cell_id_column(ann, sce_ids)
      used_by_order <- FALSE
      if (is.null(best) && isTRUE(cfg$hay_allow_annotation_by_order %||% FALSE) && nrow(ann) == ncol(sce)) {
        best <- list(column = '<row_order>', variant = '<row_order>', n_match = ncol(sce), match_index = seq_len(ncol(sce)))
        used_by_order <- TRUE
      }
      if (is.null(best)) {
        report[[length(report) + 1L]] <- data.frame(file = basename(fp), table = nm, matched = 0L, id_column = NA_character_, used_by_order = FALSE)
        next
      }
      # Attach all low/moderate cardinality annotation columns and all ID/cluster/label/population columns.
      idx <- best$match_index
      keep_cols <- colnames(ann)[vapply(ann, function(x) {
        ux <- length(unique(as.character(x)))
        ux <= 500 || grepl('cluster|label|group|population|cell|type|annot|lineage|barcode|id', deparse(substitute(x)), ignore.case = TRUE)
      }, logical(1))]
      # The deparse/substitute trick above is not useful inside vapply; do explicit name pass.
      keep_cols <- colnames(ann)[vapply(colnames(ann), function(cc) {
        ux <- length(unique(as.character(ann[[cc]])))
        ux <= 500 || grepl('cluster|label|group|population|cell|type|annot|lineage|barcode|id', cc, ignore.case = TRUE)
      }, logical(1))]
      for (cc in keep_cols) {
        if (cc == best$column && !used_by_order) next
        vals <- rep(NA_character_, ncol(sce))
        ok <- !is.na(idx) & idx >= 1 & idx <= nrow(ann)
        vals[ok] <- as.character(ann[[cc]][idx[ok]])
        if (sum(!is.na(vals) & vals != '') == 0L) next
        new_col <- simplify_annotation_column_name(nm, cc)
        SummarizedExperiment::colData(sce)[[new_col]] <- vals
        attached_cols <- attached_cols + 1L
      }
      report[[length(report) + 1L]] <- data.frame(
        file = basename(fp), table = nm, matched = best$n_match,
        id_column = best$column, id_variant = best$variant,
        sce_variant = best$sce_variant %||% NA_character_,
        ann_variant = best$ann_variant %||% NA_character_,
        match_score = best$score %||% NA_real_,
        used_by_order = used_by_order
      )
      log_msg(dataset_label, ': matched ', best$n_match, ' cells from ', nm, ' using column ', best$column, ' / ', best$variant)
    }
  }
  if (length(report)) {
    rep <- dplyr::bind_rows(report)
    dir.create('results/tables/metadata_diagnostics', recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(rep, 'results/tables/metadata_diagnostics/Hay_HCA_annotation_attach_report.tsv', sep = '\t')
  }
  # Auto-promote a likely Hay cell-type/population column if one was attached.
  # Strongly prefer biological names (e.g. Cluster Name / name / Cell State) over
  # numeric cluster IDs (e.g. 1, 2, 3...).
  md <- as.data.frame(SummarizedExperiment::colData(sce))
  candidates <- colnames(md)[grepl('population|cell.?type|celltype|label|annotation|grouping|cluster|name|state', colnames(md), ignore.case = TRUE)]
  candidates <- candidates[vapply(candidates, function(cc) {
    vals <- as.character(md[[cc]])
    vals <- vals[!is.na(vals) & vals != '']
    length(unique(vals)) >= 5 && length(unique(vals)) <= 100
  }, logical(1))]
  if (length(candidates)) {
    score <- vapply(candidates, function(cc) {
      vals <- as.character(md[[cc]])
      vals <- vals[!is.na(vals) & vals != '']
      u <- unique(vals)
      # Numeric-only cluster labels are useful for diagnostics but should not be
      # promoted to biological cell_type when named labels are available.
      numeric_like <- length(u) > 0 && mean(grepl('^[-+]?[0-9]+(\\.[0-9]+)?$', u)) > 0.95
      sc <- 0
      if (grepl('cluster.*name|name|cell.*state|state|population|cell.?type|celltype|label|annotation|grouping', cc, ignore.case = TRUE)) sc <- sc + 10
      if (grepl('cluster.*name', cc, ignore.case = TRUE)) sc <- sc + 20
      if (grepl('cell_associations|cell.associations|table_s5|table.s5', cc, ignore.case = TRUE)) sc <- sc + 15
      if (grepl('Cluster_Name', cc, ignore.case = FALSE)) sc <- sc + 25
      if (grepl('consolidated.*name', cc, ignore.case = TRUE)) sc <- sc + 8
      if (!numeric_like) sc <- sc + 10 else sc <- sc - 100
      # Prefer columns that annotate more cells.
      sc <- sc + min(sum(!is.na(md[[cc]]) & as.character(md[[cc]]) != '') / max(1, nrow(md)), 1) * 5
      sc
    }, numeric(1))
    chosen <- candidates[which.max(score)]
    sce$cell_type_hay_annotation <- as.character(md[[chosen]])
    sce$cell_type <- sce$cell_type_hay_annotation
    log_msg(dataset_label, ': promoted Hay annotation column to cell_type: ', chosen,
            ' [', length(unique(na.omit(sce$cell_type))), ' labels].')
    dir.create('results/tables/metadata_diagnostics', recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(
      data.frame(candidate = candidates, score = as.numeric(score), stringsAsFactors = FALSE),
      'results/tables/metadata_diagnostics/Hay_HCA_celltype_candidate_scores.tsv',
      sep = '\t'
    )
  } else {
    log_msg(dataset_label, ': no attached annotation column looked like a 35-population cell-type label. Inspect Hay_HCA_annotation_attach_report.tsv and colData diagnostics.')
  }
  sce
}
# ---- END EMBEDDED HELPER: utils.R ----

# ---- BEGIN EMBEDDED HELPER: phase2_aml_utils.R ----
# ==============================================================================
# R/phase2_aml_utils.R
# Utility functions for Phase II AML glycosylation analyses.
# Designed to run inside the glycoBM Phase I project folder.
# v2: safer metadata export and mutation-flag recovery from TCGA marker-paper columns.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(matrixStats)
  library(SummarizedExperiment)
})

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

as_fwrite_safe <- function(dt) {
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  dt
}

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- as_fwrite_safe(dt)
  data.table::fwrite(dt, file, sep = sep)
  invisible(file)
}

load_glyco_modules <- function(module_file = "resources/glyco_modules_curated.tsv",
                               min_genes_per_module = 3) {
  if (!file.exists(module_file)) {
    stop("Glycosylation module file not found: ", module_file)
  }
  dt <- data.table::fread(module_file)
  cn <- colnames(dt)

  module_col <- intersect(c("module", "pathway", "module_name", "glyco_module"), cn)[1]
  gene_col <- intersect(c("gene_symbol", "gene", "symbol", "Gene", "Symbol"), cn)[1]
  if (is.na(module_col) || is.na(gene_col)) {
    stop("Could not identify module/gene columns in ", module_file,
         ". Expected columns such as module and gene_symbol.")
  }

  dt <- dt[
    !is.na(get(module_col)) & !is.na(get(gene_col)) &
      get(module_col) != "" & get(gene_col) != ""
  ]
  dt[, module := as.character(get(module_col))]
  dt[, gene_symbol := toupper(as.character(get(gene_col)))]
  dt <- unique(dt[, .(module, gene_symbol)])

  module_sizes <- dt[, .N, by = module]
  keep_modules <- module_sizes[N >= min_genes_per_module, module]
  dt <- dt[module %in% keep_modules]

  split(dt$gene_symbol, dt$module)
}

selected_aml_glycogenes <- function() {
  c(
    "B4GALT1", "C1GALT1", "CD44", "FUT4", "FUT7", "FUT8",
    "GALNT1", "GCNT1", "MGAT5", "SELPLG", "SLC35A1", "SLC35C1",
    "SPN", "ST3GAL4", "ST3GAL5", "ST6GAL1", "ST6GALNAC4", "UGCG"
  )
}

extract_gene_symbols_from_se <- function(se) {
  rn <- rownames(se)
  if (!is.null(rn) && length(rn) == nrow(se)) {
    if (mean(grepl("^ENSG", rn), na.rm = TRUE) < 0.8) {
      return(as.character(rn))
    }
  }

  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  candidate_cols <- c(
    "gene_name", "gene_symbol", "external_gene_name", "symbol", "Symbol",
    "name", "Name", "features.name", "feature_name"
  )
  candidate_cols <- intersect(candidate_cols, colnames(rd))
  for (cc in candidate_cols) {
    vals <- as.character(rd[[cc]])
    if (length(vals) == nrow(se) && sum(!is.na(vals) & vals != "") > 0.5 * nrow(se)) {
      return(vals)
    }
  }

  if (!is.null(rn) && length(rn) == nrow(se)) return(as.character(rn))
  stop("Could not extract gene symbols from SummarizedExperiment.")
}

find_count_assay <- function(se) {
  an <- SummarizedExperiment::assayNames(se)
  preferred <- c("unstranded", "counts", "raw_counts", "count", "HTSeq - Counts")
  hit <- intersect(preferred, an)
  if (length(hit) > 0) return(hit[1])
  if (length(an) >= 1) return(an[1])
  stop("No assays found in SummarizedExperiment.")
}

clean_gene_symbols <- function(x) {
  x <- as.character(x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\..*$", "", x)
  toupper(x)
}

collapse_matrix_by_gene <- function(mat, genes, fun = c("sum", "mean")) {
  fun <- match.arg(fun)
  genes <- clean_gene_symbols(genes)
  keep <- !is.na(genes) & genes != "" & genes != "NA"
  mat <- mat[keep, , drop = FALSE]
  genes <- genes[keep]

  if (anyDuplicated(genes) == 0) {
    rownames(mat) <- genes
    return(mat)
  }

  if (inherits(mat, "dgCMatrix") || inherits(mat, "Matrix")) {
    f <- factor(genes)
    design <- Matrix::sparse.model.matrix(~ 0 + f)
    colnames(design) <- levels(f)
    collapsed <- Matrix::t(design) %*% mat
    rownames(collapsed) <- levels(f)
    if (fun == "mean") {
      n_per_gene <- as.numeric(table(f))[rownames(collapsed)]
      collapsed <- collapsed / n_per_gene
    }
    return(collapsed)
  }

  mat <- as.matrix(mat)
  if (fun == "sum") {
    collapsed <- rowsum(mat, group = genes, reorder = FALSE)
  } else {
    collapsed <- rowsum(mat, group = genes, reorder = FALSE)
    n_per_gene <- as.numeric(table(genes))[rownames(collapsed)]
    collapsed <- collapsed / n_per_gene
  }
  collapsed
}

logcpm_from_counts <- function(counts) {
  counts <- as.matrix(counts)
  lib <- colSums(counts, na.rm = TRUE)
  lib[lib <= 0] <- NA_real_
  log2(t(t(counts) / lib) * 1e6 + 1)
}

score_modules_from_logcpm <- function(logcpm,
                                      modules,
                                      min_genes = 3,
                                      center_scale = TRUE,
                                      dataset_label = NA_character_) {
  rownames(logcpm) <- clean_gene_symbols(rownames(logcpm))
  modules <- lapply(modules, clean_gene_symbols)

  all_module_genes <- unique(unlist(modules))
  used_all <- intersect(all_module_genes, rownames(logcpm))
  if (length(used_all) < min_genes) {
    stop("Too few module genes found in expression matrix.")
  }

  expr <- as.matrix(logcpm[used_all, , drop = FALSE])

  if (center_scale) {
    expr <- t(scale(t(expr)))
    expr[is.na(expr)] <- 0
  }

  out <- lapply(names(modules), function(m) {
    genes <- intersect(modules[[m]], rownames(expr))
    if (length(genes) < min_genes) return(NULL)
    data.table(
      sample_id = colnames(expr),
      module = m,
      score = as.numeric(colMeans(expr[genes, , drop = FALSE], na.rm = TRUE)),
      n_genes_used = length(genes),
      dataset = dataset_label
    )
  })

  data.table::rbindlist(out, use.names = TRUE, fill = TRUE)
}

wide_from_scores <- function(scores_dt, value_col = "score") {
  data.table::dcast(
    scores_dt,
    sample_id ~ module,
    value.var = value_col
  )
}

extract_tcga_sample_short <- function(x) {
  substr(as.character(x), 1, 16)
}

extract_tcga_patient <- function(x) {
  substr(as.character(x), 1, 12)
}

add_mutation_flags_to_metadata <- function(metadata, maf,
                                           genes = c("NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2",
                                                     "RUNX1", "TP53", "TET2", "ASXL1", "CEBPA",
                                                     "NRAS", "KRAS", "KIT", "WT1")) {
  metadata <- as.data.table(metadata)
  if (!"patient_id" %in% colnames(metadata)) {
    metadata[, patient_id := extract_tcga_patient(sample_id)]
  }

  for (g in genes) {
    if (!paste0("mut_", g) %in% colnames(metadata)) {
      metadata[, paste0("mut_", g) := FALSE]
    }
  }

  if (is.null(maf) || nrow(maf) == 0) return(metadata)

  maf <- as.data.table(maf)
  if (!all(c("Hugo_Symbol", "Tumor_Sample_Barcode") %in% colnames(maf))) {
    warning("MAF lacks Hugo_Symbol/Tumor_Sample_Barcode; mutation flags not added from MAF.")
    return(metadata)
  }

  maf[, patient_id := extract_tcga_patient(Tumor_Sample_Barcode)]
  maf[, Hugo_Symbol := toupper(as.character(Hugo_Symbol))]

  for (g in genes) {
    pats <- unique(maf[Hugo_Symbol == g, patient_id])
    metadata[patient_id %in% pats, paste0("mut_", g) := TRUE]
  }

  metadata
}

# Recover mutation flags from TCGAbiolinks/GDCprepare marker-paper colData columns
# when MAF retrieval fails. This is intentionally conservative.
add_mutation_flags_from_metadata_columns <- function(metadata,
                                                    genes = c("NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2",
                                                              "RUNX1", "TP53", "TET2", "ASXL1", "CEBPA",
                                                              "NRAS", "KRAS", "KIT", "WT1")) {
  metadata <- as.data.table(metadata)

  true_pattern <- "(mut|mutation|mutated|pos|positive|itd|altered|abnormal|yes|present)"
  false_pattern <- "(wild|wt|negative|neg|normal|not|none|no mutation|absent)"

  for (g in genes) {
    flag_col <- paste0("mut_", g)
    if (!flag_col %in% colnames(metadata)) metadata[, (flag_col) := FALSE]

    candidates <- grep(g, colnames(metadata), ignore.case = TRUE, value = TRUE)
    if (length(candidates) == 0) next

    # Do not use our existing flag column as input.
    candidates <- setdiff(candidates, flag_col)
    if (length(candidates) == 0) next

    flag <- rep(FALSE, nrow(metadata))
    for (cc in candidates) {
      vals <- tolower(as.character(metadata[[cc]]))
      vals[is.na(vals)] <- ""

      # Numeric marker-paper columns sometimes use 1/0.
      suppressWarnings(num_vals <- as.numeric(vals))
      numeric_flag <- !is.na(num_vals) & num_vals == 1

      text_true <- grepl(true_pattern, vals) & !grepl(false_pattern, vals)
      text_direct_gene <- vals %in% c("mut", "mutated", "positive", "pos", "yes", "present", "itd")
      flag <- flag | numeric_flag | text_true | text_direct_gene
    }

    metadata[, (flag_col) := as.logical(get(flag_col)) | flag]
  }

  metadata
}

priority_mutation_group <- function(dt) {
  dt <- as.data.table(dt)
  out <- rep("Other_or_no_priority_mutation", nrow(dt))
  isTRUE_col <- function(d, col) {
    if (!col %in% colnames(d)) return(rep(FALSE, nrow(d)))
    as.logical(d[[col]]) %in% TRUE
  }
  set_group <- function(flag, label) {
    idx <- which(isTRUE_col(dt, flag) & out == "Other_or_no_priority_mutation")
    out[idx] <<- label
  }
  set_group("mut_TP53", "TP53_mut")
  set_group("mut_RUNX1", "RUNX1_mut")
  set_group("mut_NPM1", "NPM1_mut")
  set_group("mut_FLT3", "FLT3_mut")
  set_group("mut_IDH1", "IDH1_mut")
  set_group("mut_IDH2", "IDH2_mut")
  set_group("mut_DNMT3A", "DNMT3A_mut")
  out
}

safe_wilcox <- function(x, y = NULL, mu = 0) {
  x <- x[is.finite(x)]
  if (is.null(y)) {
    if (length(x) < 3) return(NA_real_)
    return(tryCatch(stats::wilcox.test(x, mu = mu)$p.value, error = function(e) NA_real_))
  }
  y <- y[is.finite(y)]
  if (length(x) < 3 || length(y) < 3) return(NA_real_)
  tryCatch(stats::wilcox.test(x, y)$p.value, error = function(e) NA_real_)
}
# ---- END EMBEDDED HELPER: phase2_aml_utils.R ----

# ---- BEGIN EMBEDDED HELPER: beataml2_memory_utils.R ----
# ==============================================================================
# R/beataml2_memory_utils.R
# Memory-efficient utilities for BeatAML2 glycosylation-residual analysis.
# This module assumes Phase I Hay/HCA normal reference has already been generated.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
})

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  data.table::fwrite(dt, file, sep = sep)
  invisible(file)
}

clean_gene_symbols <- function(x) {
  x <- as.character(x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\..*$", "", x)
  toupper(x)
}


# ------------------------------------------------------------------------------
# Gene identifier mapping helpers
# ------------------------------------------------------------------------------

install_bioc_if_missing_local <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0) return(invisible(TRUE))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing, ask = FALSE, update = FALSE)
  invisible(TRUE)
}

map_symbols_to_ensembl <- function(symbols) {
  symbols <- unique(clean_gene_symbols(symbols))
  symbols <- symbols[!is.na(symbols) & symbols != ""]
  if (length(symbols) == 0) return(data.table(SYMBOL = character(), ENSEMBL = character()))

  ok <- tryCatch({
    install_bioc_if_missing_local(c("AnnotationDbi", "org.Hs.eg.db"))
    TRUE
  }, error = function(e) {
    warning("Could not install/load AnnotationDbi/org.Hs.eg.db for SYMBOL->ENSEMBL mapping: ", conditionMessage(e))
    FALSE
  })
  if (!ok) return(data.table(SYMBOL = symbols, ENSEMBL = NA_character_))

  suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
  })

  out <- tryCatch({
    as.data.table(AnnotationDbi::select(
      org.Hs.eg.db,
      keys = symbols,
      keytype = "SYMBOL",
      columns = c("SYMBOL", "ENSEMBL")
    ))
  }, error = function(e) {
    warning("SYMBOL->ENSEMBL mapping failed: ", conditionMessage(e))
    data.table(SYMBOL = symbols, ENSEMBL = NA_character_)
  })

  out <- unique(out[!is.na(SYMBOL)])
  out[, SYMBOL := clean_gene_symbols(SYMBOL)]
  out[, ENSEMBL := clean_gene_symbols(ENSEMBL)]
  out
}

map_ensembl_to_symbols <- function(ids) {
  ids_clean <- clean_gene_symbols(ids)
  is_ens <- grepl("^ENSG[0-9]+$", ids_clean)
  if (!any(is_ens)) return(ids_clean)

  ens <- unique(ids_clean[is_ens])
  ok <- tryCatch({
    install_bioc_if_missing_local(c("AnnotationDbi", "org.Hs.eg.db"))
    TRUE
  }, error = function(e) {
    warning("Could not install/load AnnotationDbi/org.Hs.eg.db for ENSEMBL->SYMBOL mapping: ", conditionMessage(e))
    FALSE
  })
  if (!ok) return(ids_clean)

  suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
  })

  mp <- tryCatch({
    as.data.table(AnnotationDbi::select(
      org.Hs.eg.db,
      keys = ens,
      keytype = "ENSEMBL",
      columns = c("ENSEMBL", "SYMBOL")
    ))
  }, error = function(e) {
    warning("ENSEMBL->SYMBOL mapping failed: ", conditionMessage(e))
    data.table(ENSEMBL = character(), SYMBOL = character())
  })

  if (nrow(mp) == 0) return(ids_clean)
  mp <- mp[!is.na(ENSEMBL) & !is.na(SYMBOL)]
  mp[, ENSEMBL := clean_gene_symbols(ENSEMBL)]
  mp[, SYMBOL := clean_gene_symbols(SYMBOL)]
  mp <- unique(mp, by = "ENSEMBL")

  out <- ids_clean
  idx <- match(ids_clean, mp$ENSEMBL)
  replace <- !is.na(idx)
  out[replace] <- mp$SYMBOL[idx[replace]]
  out
}

expand_target_gene_identifiers <- function(symbols) {
  symbols_clean <- unique(clean_gene_symbols(symbols))
  mp <- map_symbols_to_ensembl(symbols_clean)
  ids <- unique(c(symbols_clean, mp$ENSEMBL))
  ids <- ids[!is.na(ids) & ids != ""]
  ids
}

selected_aml_glycogenes <- function() {
  c(
    "B4GALT1", "C1GALT1", "CD44", "FUT4", "FUT7", "FUT8",
    "GALNT1", "GCNT1", "MGAT5", "SELPLG", "SLC35A1", "SLC35C1",
    "SPN", "ST3GAL4", "ST3GAL5", "ST6GAL1", "ST6GALNAC4", "UGCG"
  )
}

load_glyco_modules <- function(module_file = "resources/glyco_modules_curated.tsv",
                               min_genes_per_module = 3) {
  if (!file.exists(module_file)) stop("Missing module file: ", module_file)
  dt <- data.table::fread(module_file)
  module_col <- intersect(c("module", "pathway", "module_name", "glyco_module"), colnames(dt))[1]
  gene_col <- intersect(c("gene_symbol", "gene", "symbol", "Gene", "Symbol"), colnames(dt))[1]
  if (is.na(module_col) || is.na(gene_col)) {
    stop("Could not identify module/gene columns in ", module_file)
  }
  dt <- dt[
    !is.na(get(module_col)) & !is.na(get(gene_col)) &
      get(module_col) != "" & get(gene_col) != ""
  ]
  dt[, module := as.character(get(module_col))]
  dt[, gene_symbol := clean_gene_symbols(get(gene_col))]
  dt <- unique(dt[, .(module, gene_symbol)])
  sizes <- dt[, .N, by = module]
  dt <- dt[module %in% sizes[N >= min_genes_per_module, module]]
  split(dt$gene_symbol, dt$module)
}

is_lfs_pointer <- function(file) {
  if (!file.exists(file) || file.info(file)$size == 0) return(TRUE)
  x <- tryCatch(readLines(file, n = 3, warn = FALSE), error = function(e) character())
  any(grepl("git-lfs", x, ignore.case = TRUE)) || any(grepl("oid sha256", x, ignore.case = TRUE))
}

download_first_working <- function(urls, destfile, quiet = FALSE) {
  safe_mkdir(dirname(destfile))
  if (file.exists(destfile) && file.info(destfile)$size > 0 && !is_lfs_pointer(destfile)) {
    message_ts("Already present: ", destfile)
    return(TRUE)
  }
  if (file.exists(destfile)) unlink(destfile)

  for (u in urls) {
    message_ts("Trying download: ", u)
    ok <- tryCatch({
      utils::download.file(u, destfile = destfile, mode = "wb", quiet = quiet)
      file.exists(destfile) && file.info(destfile)$size > 0 && !is_lfs_pointer(destfile)
    }, error = function(e) {
      message_ts("Download failed: ", conditionMessage(e))
      FALSE
    })
    if (isTRUE(ok)) {
      message_ts("Downloaded: ", destfile, " [", round(file.info(destfile)$size / 1024^2, 2), " MB]")
      return(TRUE)
    }
    if (file.exists(destfile)) unlink(destfile)
  }
  FALSE
}

# Stream a very large gene x sample TSV expression file and keep only target genes.
# This avoids loading the full BeatAML2 expression matrix.
stream_subset_expression_by_gene <- function(infile,
                                             outfile,
                                             target_genes,
                                             chunk_lines = 50000,
                                             gene_col = 1,
                                             sep = "\t") {
  if (!file.exists(infile)) stop("Input expression file not found: ", infile)
  target <- unique(clean_gene_symbols(target_genes))
  target <- target[!is.na(target) & target != ""]
  safe_mkdir(dirname(outfile))
  if (file.exists(outfile)) unlink(outfile)

  con_in <- file(infile, open = "rt")
  on.exit(close(con_in), add = TRUE)
  con_out <- gzfile(outfile, open = "wt")
  on.exit(close(con_out), add = TRUE)

  header <- readLines(con_in, n = 1, warn = FALSE)
  if (length(header) != 1) stop("Expression file appears empty: ", infile)
  writeLines(header, con_out)

  n_read <- 0L
  n_kept <- 0L

  repeat {
    lines <- readLines(con_in, n = chunk_lines, warn = FALSE)
    if (length(lines) == 0) break
    n_read <- n_read + length(lines)

    first_fields <- sub(paste0("^([^", sep, "]*).*"), "\\1", lines)
    first_fields_clean <- clean_gene_symbols(first_fields)
    keep <- first_fields_clean %in% target

    if (any(keep)) {
      writeLines(lines[keep], con_out)
      n_kept <- n_kept + sum(keep)
    }

    if (n_read %% (chunk_lines * 5L) == 0L) {
      message_ts("Scanned ", n_read, " expression rows; kept ", n_kept, ".")
    }
  }

  message_ts("Finished stream subset. Rows scanned=", n_read, "; rows kept=", n_kept)
  if (n_kept == 0L) warning("No target genes were found in expression file.")
  invisible(data.table(rows_scanned = n_read, rows_kept = n_kept, outfile = outfile))
}

read_subset_expression_matrix <- function(file) {
  if (!file.exists(file)) stop("Subset expression file not found: ", file)
  dt <- data.table::fread(file)
  if (ncol(dt) < 6) stop("Expression subset has too few columns.")

  cn <- names(dt)

  # BeatAML2 normalized-expression files have:
  # stable_id, display_label, description, biotype, then sample columns.
  # Prefer display_label as the gene symbol; fall back to stable_id and map Ensembl IDs.
  if ("display_label" %in% cn) {
    genes <- clean_gene_symbols(dt[["display_label"]])
  } else if ("gene_symbol" %in% cn) {
    genes <- clean_gene_symbols(dt[["gene_symbol"]])
  } else if ("symbol" %in% cn) {
    genes <- clean_gene_symbols(dt[["symbol"]])
  } else if ("Symbol" %in% cn) {
    genes <- clean_gene_symbols(dt[["Symbol"]])
  } else if ("stable_id" %in% cn) {
    genes <- map_ensembl_to_symbols(dt[["stable_id"]])
  } else {
    genes <- clean_gene_symbols(dt[[1]])
  }

  annotation_cols <- intersect(
    c(
      "stable_id", "display_label", "description", "biotype",
      "gene_id", "gene", "gene_symbol", "symbol", "Symbol",
      "Name", "name", "feature", "feature_id"
    ),
    cn
  )

  candidate_cols <- setdiff(cn, annotation_cols)
  if (length(candidate_cols) == 0) {
    # Conservative fallback: first four columns are annotation in BeatAML2.
    candidate_cols <- cn[seq.int(min(5L, length(cn)), length(cn))]
  }

  # Convert candidate sample columns robustly and keep columns with mostly numeric values.
  expr_list <- list()
  kept_cols <- character()

  for (cc in candidate_cols) {
    x <- dt[[cc]]
    if (is.numeric(x)) {
      num <- as.numeric(x)
    } else {
      x_chr <- trimws(as.character(x))
      x_chr[x_chr %in% c("", "NA", "NaN", "NULL", "null", "None", "none", ".", "missing")] <- NA_character_
      # Handle occasional decimal comma without disturbing ordinary decimals.
      comma_decimal <- grepl("^-?[0-9]+,[0-9]+$", x_chr)
      x_chr[comma_decimal] <- gsub(",", ".", x_chr[comma_decimal], fixed = TRUE)
      suppressWarnings(num <- as.numeric(x_chr))
    }

    numeric_fraction <- mean(is.finite(num), na.rm = TRUE)
    if (is.nan(numeric_fraction)) numeric_fraction <- 0

    # A real expression sample column should be numeric in most rows.
    if (numeric_fraction >= 0.50) {
      expr_list[[cc]] <- num
      kept_cols <- c(kept_cols, cc)
    }
  }

  if (length(expr_list) == 0) {
    stop(
      "No numeric sample columns detected in subset expression file. ",
      "Inspect the first rows with: data.table::fread(file, nrows=5)"
    )
  }

  mat <- do.call(cbind, expr_list)
  storage.mode(mat) <- "double"
  colnames(mat) <- kept_cols
  rownames(mat) <- genes

  keep_rows <- !is.na(rownames(mat)) & rownames(mat) != "" & rownames(mat) != "NA"
  mat <- mat[keep_rows, , drop = FALSE]

  # Collapse duplicated gene symbols by mean, because normalized expression is already scaled.
  if (anyDuplicated(rownames(mat))) {
    f <- factor(rownames(mat))
    collapsed <- rowsum(mat, group = f, reorder = FALSE, na.rm = TRUE)
    n <- as.numeric(table(f))[rownames(collapsed)]
    mat <- collapsed / n
  }

  # Diagnostics as attribute for downstream debugging.
  attr(mat, "n_numeric_sample_columns") <- ncol(mat)
  attr(mat, "sample_column_examples") <- paste(head(colnames(mat), 10), collapse = " | ")
  mat
}

score_modules_from_expression <- function(expr,
                                          modules,
                                          min_genes = 3,
                                          center_scale = TRUE,
                                          dataset_label = "BeatAML2") {
  rownames(expr) <- clean_gene_symbols(rownames(expr))
  modules <- lapply(modules, clean_gene_symbols)

  all_module_genes <- unique(unlist(modules))
  used <- intersect(all_module_genes, rownames(expr))
  if (length(used) < min_genes) {
    stop("Too few module genes found in expression matrix.")
  }

  x <- as.matrix(expr[used, , drop = FALSE])
  if (center_scale) {
    x <- t(scale(t(x)))
    x[is.na(x)] <- 0
  }

  out <- lapply(names(modules), function(m) {
    genes <- intersect(modules[[m]], rownames(x))
    if (length(genes) < min_genes) return(NULL)
    data.table(
      sample_id = colnames(x),
      module = m,
      score = as.numeric(colMeans(x[genes, , drop = FALSE], na.rm = TRUE)),
      n_genes_used = length(genes),
      dataset = dataset_label
    )
  })
  rbindlist(out, use.names = TRUE, fill = TRUE)
}

find_overlap_column <- function(dt, sample_ids, min_overlap = 5) {
  dt <- as.data.table(dt)
  sample_ids <- as.character(sample_ids)
  scores <- lapply(names(dt), function(cc) {
    vals <- as.character(dt[[cc]])
    vals <- vals[!is.na(vals) & vals != ""]
    data.table(column = cc, overlap = length(intersect(vals, sample_ids)))
  })
  scores <- rbindlist(scores)
  scores <- scores[order(-overlap)]
  if (nrow(scores) == 0 || scores$overlap[1] < min_overlap) return(NA_character_)
  scores$column[1]
}

read_first_sheet_xlsx <- function(file) {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    install.packages("readxl")
  }
  sheets <- readxl::excel_sheets(file)
  as.data.table(readxl::read_excel(file, sheet = sheets[1]))
}

read_all_sheets_xlsx <- function(file) {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    install.packages("readxl")
  }
  sheets <- readxl::excel_sheets(file)
  out <- lapply(sheets, function(sh) {
    dt <- as.data.table(readxl::read_excel(file, sheet = sh))
    dt[, source_sheet := sh]
    dt
  })
  rbindlist(out, use.names = TRUE, fill = TRUE)
}

safe_wilcox <- function(x, y = NULL, mu = 0) {
  x <- x[is.finite(x)]
  if (is.null(y)) {
    if (length(x) < 3) return(NA_real_)
    return(tryCatch(stats::wilcox.test(x, mu = mu)$p.value, error = function(e) NA_real_))
  }
  y <- y[is.finite(y)]
  if (length(x) < 3 || length(y) < 3) return(NA_real_)
  tryCatch(stats::wilcox.test(x, y)$p.value, error = function(e) NA_real_)
}

make_mutation_flags <- function(sample_ids,
                                mutation_dt,
                                genes = c("NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2",
                                          "RUNX1", "TP53", "TET2", "ASXL1", "CEBPA",
                                          "NRAS", "KRAS", "KIT", "WT1")) {
  meta <- data.table(sample_id = sample_ids)
  for (g in genes) meta[, paste0("mut_", g) := FALSE]
  if (is.null(mutation_dt) || nrow(mutation_dt) == 0) return(meta)

  mutation_dt <- as.data.table(mutation_dt)
  gene_col <- intersect(c("Gene", "gene", "Hugo_Symbol", "symbol", "Symbol", "GENE"), colnames(mutation_dt))[1]
  if (is.na(gene_col)) {
    gene_col <- grep("gene|symbol|hugo", colnames(mutation_dt), ignore.case = TRUE, value = TRUE)[1]
  }
  sample_col <- find_overlap_column(mutation_dt, sample_ids, min_overlap = 5)

  if (is.na(gene_col) || is.na(sample_col)) {
    warning("Could not identify gene/sample columns in mutation file.")
    return(meta)
  }

  mut <- mutation_dt[, .(
    sample_id = as.character(get(sample_col)),
    gene = clean_gene_symbols(get(gene_col))
  )]
  mut <- mut[gene %in% genes & sample_id %in% sample_ids]

  for (g in genes) {
    s <- unique(mut[gene == g, sample_id])
    meta[sample_id %in% s, paste0("mut_", g) := TRUE]
  }
  meta
}

priority_mutation_group <- function(dt) {
  dt <- as.data.table(dt)
  out <- rep("Other_or_no_priority_mutation", nrow(dt))
  isTRUE_col <- function(d, col) {
    if (!col %in% colnames(d)) return(rep(FALSE, nrow(d)))
    as.logical(d[[col]]) %in% TRUE
  }
  set_group <- function(flag, label) {
    idx <- which(isTRUE_col(dt, flag) & out == "Other_or_no_priority_mutation")
    out[idx] <<- label
  }
  set_group("mut_TP53", "TP53_mut")
  set_group("mut_RUNX1", "RUNX1_mut")
  set_group("mut_NPM1", "NPM1_mut")
  set_group("mut_FLT3", "FLT3_mut")
  set_group("mut_IDH1", "IDH1_mut")
  set_group("mut_IDH2", "IDH2_mut")
  set_group("mut_DNMT3A", "DNMT3A_mut")
  out
}


# ------------------------------------------------------------------------------
# BeatAML2 expression-orientation helpers
# ------------------------------------------------------------------------------

infer_expression_orientation <- function(infile, target_genes, n_preview = 200, sep = "\t") {
  # target_genes may be gene symbols; expand to Ensembl IDs as well.
  target <- unique(clean_gene_symbols(target_genes))
  target_ids <- expand_target_gene_identifiers(target)

  con <- file(infile, open = "rt")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1, warn = FALSE)
  preview <- readLines(con, n = n_preview, warn = FALSE)
  if (length(header) != 1) stop("Cannot read expression header: ", infile)

  header_fields <- strsplit(header, split = sep, fixed = TRUE)[[1]]
  header_clean <- clean_gene_symbols(header_fields)

  row_first <- if (length(preview) > 0) {
    vapply(strsplit(preview, split = sep, fixed = TRUE), function(x) if (length(x) >= 1) x[1] else NA_character_, character(1))
  } else character()
  row_first_clean <- clean_gene_symbols(row_first)

  row_overlap_symbol <- length(intersect(row_first_clean, target))
  col_overlap_symbol <- length(intersect(header_clean[-1], target))
  row_overlap_any <- length(intersect(row_first_clean, target_ids))
  col_overlap_any <- length(intersect(header_clean[-1], target_ids))

  orientation <- if (row_overlap_any >= max(5, col_overlap_any)) {
    "genes_in_rows"
  } else if (col_overlap_any >= 5) {
    "genes_in_columns"
  } else {
    "uncertain"
  }

  data.table(
    orientation = orientation,
    row_first_overlap_with_target_symbols = row_overlap_symbol,
    header_overlap_with_target_symbols = col_overlap_symbol,
    row_first_overlap_with_target_ids = row_overlap_any,
    header_overlap_with_target_ids = col_overlap_any,
    n_header_fields = length(header_fields),
    n_preview_rows = length(preview),
    first_header_fields = paste(head(header_fields, 10), collapse = " | "),
    first_row_ids = paste(head(row_first, 10), collapse = " | ")
  )
}

prepare_target_expression_matrix <- function(infile,
                                             outfile_rds,
                                             target_genes,
                                             subset_tsv_gz = NULL,
                                             chunk_lines = 50000,
                                             sep = "\t") {
  target_symbols <- unique(clean_gene_symbols(target_genes))
  target_ids <- expand_target_gene_identifiers(target_symbols)

  diag <- infer_expression_orientation(infile, target_symbols, sep = sep)
  orientation <- diag$orientation[1]
  row_any <- if ("row_first_overlap_with_target_ids" %in% names(diag)) diag$row_first_overlap_with_target_ids[1] else NA
  col_any <- if ("header_overlap_with_target_ids" %in% names(diag)) diag$header_overlap_with_target_ids[1] else NA

  message_ts("BeatAML2 expression orientation inferred as: ", orientation,
             " [row-target-ID-overlap=", row_any,
             "; header-target-ID-overlap=", col_any, "]")

  if (orientation == "genes_in_rows") {
    if (is.null(subset_tsv_gz)) subset_tsv_gz <- tempfile(fileext = ".tsv.gz")
    stream_subset_expression_by_gene(
      infile = infile,
      outfile = subset_tsv_gz,
      target_genes = target_ids,
      chunk_lines = chunk_lines,
      sep = sep
    )
    mat <- read_subset_expression_matrix(subset_tsv_gz)

    if (anyDuplicated(rownames(mat))) {
      f <- factor(rownames(mat))
      collapsed <- rowsum(mat, group = f, reorder = FALSE)
      n <- as.numeric(table(f))[rownames(collapsed)]
      mat <- collapsed / n
    }

    mat <- mat[rownames(mat) != "" & !is.na(rownames(mat)), , drop = FALSE]
    saveRDS(mat, outfile_rds)
    diag[, subset_file := subset_tsv_gz]
    diag[, matrix_file := outfile_rds]
    diag[, n_matrix_genes := nrow(mat)]
    diag[, n_matrix_samples := ncol(mat)]
    return(list(matrix = mat, diagnostics = diag))
  }

  if (orientation == "genes_in_columns") {
    header <- strsplit(readLines(infile, n = 1, warn = FALSE), split = sep, fixed = TRUE)[[1]]
    header_clean <- clean_gene_symbols(header)
    keep_idx <- which(header_clean %in% target_ids)
    keep_idx <- unique(c(1L, keep_idx))

    if (length(keep_idx) <= 1) {
      stop("Orientation suggests genes are in columns, but no target gene columns were identified.")
    }

    message_ts("Reading ", length(keep_idx) - 1, " target gene columns plus sample-ID column using fread(select=...).")
    dt <- data.table::fread(infile, select = keep_idx)

    sample_ids <- as.character(dt[[1]])
    expr_dt <- dt[, -1, with = FALSE]

    for (cc in names(expr_dt)) {
      if (!is.numeric(expr_dt[[cc]])) {
        suppressWarnings(expr_dt[[cc]] <- as.numeric(as.character(expr_dt[[cc]])))
      }
    }

    mat_samples_x_genes <- as.matrix(expr_dt)
    storage.mode(mat_samples_x_genes) <- "double"
    col_gene_ids <- clean_gene_symbols(names(expr_dt))
    col_gene_symbols <- map_ensembl_to_symbols(col_gene_ids)

    mat <- t(mat_samples_x_genes)
    rownames(mat) <- col_gene_symbols
    colnames(mat) <- sample_ids

    if (anyDuplicated(rownames(mat))) {
      f <- factor(rownames(mat))
      collapsed <- rowsum(mat, group = f, reorder = FALSE)
      n <- as.numeric(table(f))[rownames(collapsed)]
      mat <- collapsed / n
    }

    mat <- mat[rownames(mat) != "" & !is.na(rownames(mat)), , drop = FALSE]
    saveRDS(mat, outfile_rds)

    diag[, subset_file := NA_character_]
    diag[, matrix_file := outfile_rds]
    diag[, n_matrix_genes := nrow(mat)]
    diag[, n_matrix_samples := ncol(mat)]
    return(list(matrix = mat, diagnostics = diag))
  }

  # Write a small preview to help diagnose wrong file or uncommon identifier scheme.
  preview_file <- "results/tables/BeatAML2_expression_file_preview.txt"
  safe_mkdir(dirname(preview_file))
  writeLines(readLines(infile, n = 8, warn = FALSE), preview_file)

  stop(
    "Could not infer BeatAML2 expression orientation even after SYMBOL/ENSEMBL expansion. ",
    "Inspect results/tables/BeatAML2_expression_file_preview.txt and ",
    "results/tables/BeatAML2_expression_orientation_diagnostics.tsv."
  )
}

plot_heatmap <- function(df, x_col, y_col, fill_col, title, outfile_base,
                         width = 10, height = 6) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
  library(ggplot2)
  p <- ggplot(as.data.frame(df), aes(x = .data[[x_col]], y = .data[[y_col]], fill = .data[[fill_col]])) +
    geom_tile(color = "grey85", linewidth = 0.2) +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C7342D", midpoint = 0) +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
  ggsave(paste0(outfile_base, ".pdf"), p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(outfile_base, ".png"), p, width = width, height = height, dpi = 300)
  invisible(p)
}
# ---- END EMBEDDED HELPER: beataml2_memory_utils.R ----

# ============================================================================
# Stage 01_resources: Download glycosylation resources
# Original component: 01_download_glyco_resources.R
# ============================================================================
.aml_stage("01_resources", "Download glycosylation resources", local({
# Download GlyCosmos gene resources and prepare glycosylation modules.
# Helper source call omitted: helper code is embedded in this file.
ensure_dirs()
cfg <- load_config()

log_msg("Step 01: glycosylation resource download and module preparation")

glycosmos_genes_url <- "https://download.glycosmos.org/glycosmos_genes_list.csv"
ggdb_url <- "https://download.glycosmos.org/glycosmos_ggdbs_pubmed.csv"

safe_download(glycosmos_genes_url, "data/raw/glyco/glycosmos_genes_list.csv")
safe_download(ggdb_url, "data/raw/glyco/glycosmos_ggdbs_pubmed.csv")

curated <- data.table::fread("resources/glyco_modules_curated.tsv") |> as.data.frame()
curated$gene_symbol <- clean_gene_symbols(curated$gene_symbol)

# Optional broad GlyCosmos human gene universe.
glycosmos <- tryCatch(data.table::fread("data/raw/glyco/glycosmos_genes_list.csv"), error = function(e) NULL)
if (!is.null(glycosmos)) {
  cn <- tolower(colnames(glycosmos))
  gene_col <- colnames(glycosmos)[match(TRUE, cn %in% c("gene symbol", "gene_symbol", "genesymbol", "symbol"))]
  species_col <- colnames(glycosmos)[match(TRUE, cn %in% c("species", "organism"))]
  if (!is.na(gene_col)) {
    gs <- glycosmos[[gene_col]]
    if (!is.na(species_col)) {
      human <- grepl("homo sapiens|human", glycosmos[[species_col]], ignore.case = TRUE)
      gs <- gs[human]
    }
    glycosmos_human <- data.frame(gene_symbol = unique(clean_gene_symbols(gs))) |>
      dplyr::filter(!is.na(gene_symbol), gene_symbol != "")
    write_tsv(glycosmos_human, "results/tables/glycosmos_human_gene_universe.tsv")
  }
}

module_summary <- curated |>
  dplyr::distinct(module, gene_symbol) |>
  dplyr::count(module, name = "n_curated_genes") |>
  dplyr::arrange(module)
write_tsv(curated, "results/tables/glyco_modules_curated_used.tsv")
write_tsv(module_summary, "results/tables/glyco_modules_summary.tsv")

log_msg("Prepared ", dplyr::n_distinct(curated$module), " curated glycosylation modules using ", dplyr::n_distinct(curated$gene_symbol), " unique genes.")
}))

# ============================================================================
# Stage 02_hay_hca: Acquire the Hay HCA marrow reference
# Original component: 02_download_hay_hca.R
# ============================================================================
.aml_stage("02_hay_hca", "Acquire the Hay HCA marrow reference", local({
# Download/load Hay et al. / HCA bone marrow reference.
# Helper source call omitted: helper code is embedded in this file.
ensure_dirs()
cfg <- load_config()

log_msg("Step 02: Hay/HCA bone marrow dataset")

hay_out <- "data/processed/hay_hca_sce.rds"
if (file.exists(hay_out)) {
  log_msg("Using existing processed Hay SCE: ", hay_out)
  if (isTRUE(cfg$hay_force_reannotate_existing %||% FALSE)) {
    sce_existing <- readRDS(hay_out)
    sce_existing <- attach_hay_annotations_from_files(sce_existing, cfg, dataset_label = "Hay_HCA_2018")
    metadata_column_summary(sce_existing, "Hay_HCA_2018_after_annotation")
    saveRDS(sce_existing, hay_out)
    log_msg("Updated existing Hay SCE with available annotations: ", hay_out)
  }
} else {
  sce <- NULL
  # Priority 0: manually provided h5ad/h5/rds files.
  manual_dir <- cfg$hay_manual_dir %||% "data/raw/hay_manual"
  manual_files <- list.files(manual_dir, pattern = "\\.(h5ad|h5|hdf5|rds)$", full.names = TRUE, ignore.case = TRUE)
  if (length(manual_files) > 0) {
    log_msg("Found manual Hay file: ", manual_files[1])
    sce <- read_any_sc_object(manual_files[1])
  }

  # Priority 1: Synapse h5ad object.
  if (is.null(sce) && isTRUE(cfg$hay_use_synapse)) {
    if (!requireNamespace("synapser", quietly = TRUE)) {
      log_msg("synapser not available. Install with scripts/00_install.R or provide manual file.")
    } else {
      log_msg("Trying Synapse download for ", cfg$hay_synapse_id)
      syn_file <- tryCatch({
        # Token login if supplied; otherwise synLogin() may prompt interactively.
        token <- Sys.getenv("SYNAPSE_AUTH_TOKEN", unset = NA_character_)
        if (!is.na(token) && nzchar(token)) {
          synapser::synLogin(authToken = token, silent = TRUE)
        } else {
          synapser::synLogin(silent = TRUE)
        }
        ent <- synapser::synGet(cfg$hay_synapse_id, downloadLocation = "data/raw/hay_hca")
        ent$path
      }, error = function(e) {
        log_msg("Synapse download failed: ", conditionMessage(e))
        NULL
      })
      if (!is.null(syn_file) && file.exists(syn_file)) {
        sce <- read_any_sc_object(syn_file)
      }
    }
  }

  # Priority 2: Bioconductor HCAData fallback.
  if (is.null(sce) && isTRUE(cfg$hay_use_hcadata_fallback_if_synapse_fails)) {
    log_msg("Trying HCAData fallback: HCAData('ica_bone_marrow', as.sparse=TRUE)")
    if (!requireNamespace("HCAData", quietly = TRUE)) stop("HCAData not available. Run scripts/00_install.R")
    sce <- HCAData::HCAData("ica_bone_marrow", as.sparse = TRUE)
    # Derive donor from barcode as in the OSCA workflow when possible.
    md <- as.data.frame(colData(sce))
    if ("Barcode" %in% colnames(md)) sce$Donor <- sub("_.*", "", sce$Barcode)
    sce$dataset_note <- "HCAData fallback; confirm equivalence to Hay 2018 before final analysis"
  }

  if (is.null(sce)) {
    stop("No Hay/HCA dataset could be loaded. Provide h5ad/rds in ", manual_dir, " or configure Synapse access.")
  }

  sce <- standardize_sce(sce, "Hay_HCA_2018")
  sce <- attach_hay_annotations_from_files(sce, cfg, dataset_label = "Hay_HCA_2018")
  metadata_column_summary(sce, "Hay_HCA_2018_after_annotation")
  # Preserve raw object with standardized symbols; QC/filter later at pseudobulk step if desired.
  saveRDS(sce, hay_out)
  log_msg("Saved Hay/HCA SCE: ", hay_out, " | cells=", ncol(sce), " genes=", nrow(sce))
}
}))

# ============================================================================
# Stage 02b_hay_annotations: Attach Hay HCA annotations
# Original component: 02b_attach_hay_annotations.R
# ============================================================================
.aml_stage("02b_hay_annotations", "Attach Hay HCA annotations", local({
# Attach Hay/HCA MarrowAtlas annotation files to an existing processed Hay SCE.
# Run from project root after scripts/02_download_hay_hca.R.
# Helper source call omitted: helper code is embedded in this file.
ensure_dirs()
cfg <- load_config()

log_msg("Step 02b: attach Hay/HCA Synapse annotation metadata")

hay_out <- "data/processed/hay_hca_sce.rds"
if (!file.exists(hay_out)) {
  stop("Hay SCE not found: ", hay_out, ". Run source('scripts/02_download_hay_hca.R') first.")
}

hay <- readRDS(hay_out)
hay <- attach_hay_annotations_from_files(hay, cfg, dataset_label = "Hay_HCA_2018")
metadata_column_summary(hay, "Hay_HCA_2018_after_annotation")
saveRDS(hay, hay_out)
log_msg("Saved annotated Hay/HCA SCE: ", hay_out)

# Print likely cell-type columns for immediate inspection.
md <- as.data.frame(SummarizedExperiment::colData(hay))
likely <- colnames(md)[grepl("cell|type|anno|label|cluster|population|group", colnames(md), ignore.case = TRUE)]
if (length(likely)) {
  print(data.frame(
    column = likely,
    n_unique = vapply(likely, function(cc) length(unique(as.character(md[[cc]]))), integer(1)),
    examples = vapply(likely, function(cc) paste(utils::head(unique(as.character(md[[cc]])), 10), collapse = " | "), character(1)),
    row.names = NULL
  ))
} else {
  message("No likely annotation columns detected yet.")
}
}))

# ============================================================================
# Stage 04_normal_scoring: Create normal-reference pseudobulk scores
# Original component: 04_score_dataset.R
# ============================================================================
.aml_stage("04_normal_scoring", "Create normal-reference pseudobulk scores", local({
# Build pseudobulk profiles and compute glycosylation module scores.
# Helper source call omitted: helper code is embedded in this file.
ensure_dirs()
cfg <- load_config()

log_msg("Step 04: pseudobulk and glycosylation module scoring")

modules <- load_glyco_modules()

pb_list <- list()

# Hay/HCA
hay_path <- "data/processed/hay_hca_sce.rds"
if (file.exists(hay_path)) {
  log_msg("Scoring Hay/HCA dataset.")
  hay <- readRDS(hay_path)
  # QC on very large SCE may be slow; apply but keep simple.
  hay <- tryCatch(qc_filter_sce(hay, cfg), error = function(e) {
    log_msg("Hay QC skipped due to error: ", conditionMessage(e)); hay
  })
  pb_list[["Hay_HCA_2018"]] <- make_pseudobulk(hay, "Hay_HCA_2018", cfg)
} else {
  log_msg("Hay/HCA processed object not found; skipping Hay.")
}

# The development-only Lee/DISCO scoring branch was excluded from the final analysis.

if (!length(pb_list)) stop("No pseudobulk objects were generated.")

# Save individual pseudobulk objects and create combined score table.
if (isTRUE(cfg$save_intermediate_rds)) saveRDS(pb_list, "data/processed/pseudobulk_sce_list.rds")

score_all <- list()
meta_all <- list()
top_gene_all <- list()

for (nm in names(pb_list)) {
  pb <- pb_list[[nm]]
  expr <- SummarizedExperiment::assay(pb, "logcpm")
  meta <- as.data.frame(SummarizedExperiment::colData(pb))
  meta$broad_cell_type <- broad_celltype_map(meta$cell_type)
  meta$source_object <- nm
  meta_all[[nm]] <- meta

  scores <- score_modules_mean_z(
    expr,
    modules,
    z_within_dataset = isTRUE(cfg$zscore_within_dataset)
  ) |>
    left_join(meta, by = c("sample_id" = "pseudobulk_id"))
  score_all[[nm]] <- scores

  tg <- score_top_genes(expr, modules, top_n = 250)
  if (nrow(tg)) {
    tg$source_object <- nm
    top_gene_all[[nm]] <- tg
  }
}

scores_long <- bind_rows(score_all)
meta_tbl <- bind_rows(meta_all)
top_genes <- bind_rows(top_gene_all)

scores_wide <- scores_long |>
  select(sample_id, dataset, donor, cell_type, broad_cell_type, n_cells, module, score, n_genes_used) |>
  tidyr::pivot_wider(names_from = module, values_from = score)

write_tsv(meta_tbl, "results/tables/pseudobulk_metadata.tsv")
write_tsv(scores_long, "results/tables/glyco_scores_long.tsv")
write_tsv(scores_wide, "results/tables/glyco_scores_wide.tsv")
write_tsv(top_genes, "results/tables/top_variable_glycogenes_overall.tsv")

log_msg("Saved glycosylation scores: ", nrow(scores_long), " rows.")
}))

# ============================================================================
# Stage 06_phase1_figures: Generate normal-reference overview figures
# Original component: 06_figures_phase1.R
# ============================================================================
.aml_stage("06_phase1_figures", "Generate normal-reference overview figures", local({
# Generate Phase I figures.
# Helper source call omitted: helper code is embedded in this file.
ensure_dirs()
cfg <- load_config()

suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(tidyr)
  library(dplyr)
})

log_msg("Step 06: figures")

scores_path <- "results/tables/glyco_scores_long.tsv"
if (!file.exists(scores_path)) stop("Missing scores table. Run scripts/04_score_dataset.R first.")
scores <- data.table::fread(scores_path) |> as.data.frame()

# Figure 1: Heatmap of median module scores by broad cell type.
heat_tbl <- scores |>
  filter(!is.na(score)) |>
  group_by(broad_cell_type, module) |>
  summarise(median_score = median(score, na.rm = TRUE), .groups = "drop") |>
  tidyr::pivot_wider(names_from = broad_cell_type, values_from = median_score)

mat <- as.data.frame(heat_tbl)
rownames(mat) <- mat$module
mat$module <- NULL
mat <- as.matrix(mat)
mat[is.na(mat)] <- 0

pdf("results/figures/Fig1_glyco_module_heatmap_by_celltype.pdf", width = cfg$figure_width %||% 11, height = cfg$figure_height %||% 8)
pheatmap::pheatmap(
  mat,
  scale = "row",
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  main = "Transcriptome-derived glycosylation module scores across normal BM cell types"
)
dev.off()

# The development-only Hay-versus-Lee concordance figure was excluded.

# Figure 3: selected glycogene dot plot.
gene_path <- "results/tables/glycogene_expression_by_broad_celltype.tsv"
selected_genes <- c(
  "ST3GAL4", "ST6GAL1", "ST6GALNAC4", "FUT4", "FUT7", "FUT8",
  "GALNT1", "C1GALT1", "GCNT1", "MGAT5", "UGCG", "ST3GAL5",
  "B4GALT1", "SLC35A1", "SLC35C1", "SPN", "SELPLG", "CD44"
)
if (file.exists(gene_path)) {
  gex <- data.table::fread(gene_path) |> as.data.frame()
  gex2 <- gex |>
    filter(gene_symbol %in% selected_genes) |>
    group_by(broad_cell_type, gene_symbol) |>
    summarise(median_logcpm = median(median_logcpm, na.rm = TRUE), .groups = "drop")
  p <- ggplot(gex2, aes(x = broad_cell_type, y = gene_symbol, size = median_logcpm)) +
    geom_point(alpha = 0.75) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = "Selected AML-relevant glycogenes across normal BM compartments",
      x = "Broad normal BM cell type",
      y = "Gene",
      size = "Median logCPM"
    )
  ggsave("results/figures/Fig3_selected_glycogene_dotplot.pdf", p, width = 12, height = 7)
}

# Figure 4: PCA of pseudobulk glyco-program scores.
wide_path <- "results/tables/glyco_scores_wide.tsv"
if (file.exists(wide_path)) {
  wide <- data.table::fread(wide_path) |> as.data.frame()
  module_cols <- setdiff(colnames(wide), c("sample_id", "dataset", "donor", "cell_type", "broad_cell_type", "n_cells", "n_genes_used"))
  module_cols <- module_cols[vapply(wide[module_cols], is.numeric, logical(1))]
  if (length(module_cols) >= 3 && nrow(wide) >= 5) {
    x <- as.matrix(wide[, module_cols, drop = FALSE])
    x[is.na(x)] <- 0
    pc <- prcomp(x, center = TRUE, scale. = TRUE)
    pdat <- data.frame(wide[, c("sample_id", "dataset", "cell_type", "broad_cell_type", "n_cells")], pc$x[, 1:2, drop = FALSE])
    var_exp <- summary(pc)$importance[2, 1:2] * 100
    p <- ggplot(pdat, aes(x = PC1, y = PC2)) +
      geom_point(aes(shape = broad_cell_type, size = n_cells), alpha = 0.75) +
      theme_bw(base_size = 11) +
      labs(
        title = "PCA of normal BM glycosylation programs",
        x = paste0("PC1 (", round(var_exp[1], 1), "% variance)"),
        y = paste0("PC2 (", round(var_exp[2], 1), "% variance)"),
        shape = "Broad cell type",
        size = "Cells per pseudobulk"
      )
    ggsave("results/figures/Fig4_glyco_program_pca.pdf", p, width = 10, height = 7)
  }
}

log_msg("Figures complete.")
}))

# ============================================================================
# Stage 06b_fine_celltypes: Generate fine-cell-type reference figures
# Original component: 06b_figures_hay_fine_celltypes.R
# ============================================================================
.aml_stage("06b_fine_celltypes", "Generate fine-cell-type reference figures", local({
# ==============================================================================
# 06b_figures_hay_fine_celltypes.R
# Refined Phase I figures for Hay/HCA fine bone marrow cell populations
#
# Inputs expected:
#   - results/tables/glyco_scores_long.tsv
#   - data/processed/hay_hca_sce.rds
#
# Outputs:
#   - results/tables/Hay_HCA_celltype_support.tsv
#   - results/tables/glyco_scores_Hay_HCA_main_celltypes.tsv
#   - results/tables/Hay_HCA_fine_module_medians.tsv
#   - results/tables/Hay_HCA_selected_glycogene_logCPM_long.tsv
#   - results/figures/Fig1_Hay_fine_celltype_glyco_module_heatmap.pdf/png
#   - results/figures/Fig2_Hay_AML_relevant_module_heatmap.pdf/png
#   - results/figures/Fig3_Hay_selected_AML_relevant_glycogene_heatmap.pdf/png
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(Matrix)
  library(SummarizedExperiment)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

# ------------------------------------------------------------------------------
# User-editable settings
# ------------------------------------------------------------------------------

score_file <- "results/tables/glyco_scores_long.tsv"
hay_sce_file <- "data/processed/hay_hca_sce.rds"

# Minimum donor-level pseudobulks required for inclusion in main figures.
# 5 is conservative. Use 3 if you want to retain rarer populations.
min_pseudobulk_main <- 5

excluded_celltypes <- c("unannotated", NA_character_)

preferred_celltype_order <- c(
  "CD34+ HSC",
  "CD34+ HSC-cycle",
  "CD34+ MultiLin",
  "CD34+ LMPP",
  "CD34+ CLP",
  "CD34+ Lymphoid UNK",
  "CD34+ pre-B",
  "CD34+ pre-B cycling",
  "CD34+ pre-PC",
  "Pro-B",
  "Follicular B cell",
  "Plasma Cell",
  "CD34+ pre-T",
  "Naive T-cell",
  "CD8 T-cell",
  "NK cells",
  "CD34+ MDP-1",
  "CD34+ MDP-2",
  "Pre-Dendritic",
  "Dendritic Cell",
  "Monocyte",
  "CD34+ Gran",
  "Granulocytic-UNK",
  "Immature-Neutrophil",
  "Neutrophil",
  "Eosinophil",
  "CD34+ Eo/B/Mast",
  "CD34+ MEP",
  "CD34+ MKP",
  "CD34+ ERP-Early",
  "CD34+ ERP",
  "Early-Erythroblast",
  "Erythroblast",
  "Platelet",
  "Stromal"
)

preferred_module_order <- c(
  "NUCLEOTIDE_SUGAR_SYNTHESIS_TRANSPORT",
  "N_GLYCAN_ER_DOLICHOL_ASSEMBLY",
  "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING",
  "MUCIN_TYPE_O_GLYCAN_INITIATION_EXTENSION",
  "SIALYLATION_GLOBAL",
  "FUCOSYLATION_GLOBAL",
  "SELECTIN_LIGAND_SLEX_AXIS",
  "GLYCO_IMMUNE_SURFACE_SCAFFOLDS",
  "GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS",
  "GAG_HEPARAN_SULFATE_AXIS",
  "GAG_CHONDROITIN_DERMATAN_AXIS",
  "HYALURONAN_AXIS",
  "O_GLCNAC_AND_HEXOSAMINE_AXIS",
  "LYSOSOMAL_GLYCAN_DEGRADATION"
)

aml_relevant_modules <- c(
  "SIALYLATION_GLOBAL",
  "FUCOSYLATION_GLOBAL",
  "SELECTIN_LIGAND_SLEX_AXIS",
  "MUCIN_TYPE_O_GLYCAN_INITIATION_EXTENSION",
  "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING",
  "GLYCO_IMMUNE_SURFACE_SCAFFOLDS",
  "GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS",
  "GAG_HEPARAN_SULFATE_AXIS",
  "GAG_CHONDROITIN_DERMATAN_AXIS"
)

selected_genes <- c(
  "B4GALT1", "C1GALT1", "CD44", "FUT4", "FUT7", "FUT8",
  "GALNT1", "GCNT1", "MGAT5", "SELPLG", "SLC35A1", "SLC35C1",
  "SPN", "ST3GAL4", "ST3GAL5", "ST6GAL1", "ST6GALNAC4", "UGCG"
)

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

scale_rows <- function(mat) {
  mat <- as.matrix(mat)
  out <- t(scale(t(mat)))
  out[is.na(out)] <- 0
  out
}

ordered_intersect <- function(preferred, observed) {
  c(intersect(preferred, observed), setdiff(observed, preferred))
}

plot_heatmap <- function(df, x_col, y_col, fill_col, x_order, y_order,
                         title, fill_title, outfile_base,
                         width = 13, height = 7) {
  df <- copy(as.data.table(df))
  df[[x_col]] <- factor(df[[x_col]], levels = x_order)
  df[[y_col]] <- factor(df[[y_col]], levels = rev(y_order))

  p <- ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], fill = .data[[fill_col]])) +
    geom_tile(color = "grey85", linewidth = 0.25) +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C7342D",
                         midpoint = 0, name = fill_title) +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 8),
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "right"
    )

  ggsave(paste0(outfile_base, ".pdf"), p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(outfile_base, ".png"), p, width = width, height = height, dpi = 300)
  invisible(p)
}

find_counts_assay <- function(sce) {
  an <- SummarizedExperiment::assayNames(sce)
  if ("counts" %in% an) return("counts")
  if ("X" %in% an) return("X")
  if (length(an) >= 1) return(an[1])
  stop("No assay found in SCE.")
}

get_gene_symbols <- function(sce) {
  rn <- rownames(sce)
  if (!is.null(rn) && length(rn) == nrow(sce)) {
    if (mean(grepl("^ENSG", rn), na.rm = TRUE) < 0.8) return(rn)
  }

  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  candidate_cols <- c("gene_symbol", "symbol", "Symbol", "gene_name", "name", "Name",
                      "features.name", "feature_name")
  candidate_cols <- intersect(candidate_cols, colnames(rd))
  for (cc in candidate_cols) {
    vals <- as.character(rd[[cc]])
    if (length(vals) == nrow(sce) && sum(!is.na(vals) & vals != "") > 0.5 * nrow(sce)) {
      return(vals)
    }
  }

  rn
}

# ------------------------------------------------------------------------------
# 1. Load and clean glycosylation scores
# ------------------------------------------------------------------------------

message_ts("Loading glycosylation scores: ", score_file)
if (!file.exists(score_file)) stop("Score file not found: ", score_file)

scores <- data.table::fread(score_file)

required_cols <- c("sample_id", "module", "score", "dataset", "donor", "cell_type", "n_cells")
missing_cols <- setdiff(required_cols, colnames(scores))
if (length(missing_cols) > 0) {
  stop("Missing required columns in score file: ", paste(missing_cols, collapse = ", "))
}

scores_clean <- scores[
  !(dataset == "Hay_HCA_2018" & (is.na(cell_type) | cell_type %in% excluded_celltypes))
]

# ------------------------------------------------------------------------------
# 2. Hay/HCA cell-type support table
# ------------------------------------------------------------------------------

message_ts("Calculating Hay/HCA cell-type support.")

pb_support <- unique(
  scores_clean[
    dataset == "Hay_HCA_2018",
    .(dataset, sample_id, donor, cell_type, broad_cell_type, n_cells)
  ]
)

support <- pb_support[
  ,
  .(
    n_pseudobulk = as.integer(uniqueN(sample_id)),
    n_donors = as.integer(uniqueN(donor)),
    total_cells = as.numeric(sum(as.numeric(n_cells), na.rm = TRUE)),
    median_cells_per_pseudobulk = as.numeric(median(as.numeric(n_cells), na.rm = TRUE)),
    min_cells_per_pseudobulk = as.numeric(min(as.numeric(n_cells), na.rm = TRUE)),
    max_cells_per_pseudobulk = as.numeric(max(as.numeric(n_cells), na.rm = TRUE))
  ),
  by = cell_type
][order(n_pseudobulk, total_cells)]

data.table::fwrite(support, "results/tables/Hay_HCA_celltype_support.tsv", sep = "\t")
message_ts("Wrote support table: results/tables/Hay_HCA_celltype_support.tsv")

main_celltypes <- support[n_pseudobulk >= min_pseudobulk_main, cell_type]
if (length(main_celltypes) == 0) {
  stop("No Hay/HCA cell types passed min_pseudobulk_main = ", min_pseudobulk_main)
}

scores_hay_main <- scores_clean[
  dataset == "Hay_HCA_2018" &
    cell_type %in% main_celltypes
]

data.table::fwrite(
  scores_hay_main,
  "results/tables/glyco_scores_Hay_HCA_main_celltypes.tsv",
  sep = "\t"
)

message_ts("Retained ", length(main_celltypes), " Hay/HCA cell types for main figures.")

# ------------------------------------------------------------------------------
# 3. Fine Hay/HCA module heatmap
# ------------------------------------------------------------------------------

message_ts("Generating fine Hay/HCA module heatmap.")

module_medians <- scores_hay_main[
  ,
  .(
    median_score = median(score, na.rm = TRUE),
    mean_score = mean(score, na.rm = TRUE),
    n_pseudobulk = uniqueN(sample_id)
  ),
  by = .(cell_type, module)
]

wide_mod <- dcast(module_medians, module ~ cell_type, value.var = "median_score")
mat_mod <- as.matrix(wide_mod[, -1, with = FALSE])
rownames(mat_mod) <- wide_mod$module
mat_mod_z <- scale_rows(mat_mod)

module_medians_z <- as.data.table(as.table(mat_mod_z))
setnames(module_medians_z, c("module", "cell_type", "module_z"))
module_medians_z[, module := as.character(module)]
module_medians_z[, cell_type := as.character(cell_type)]

module_medians <- merge(module_medians, module_medians_z,
                        by = c("module", "cell_type"), all.x = TRUE)

data.table::fwrite(module_medians, "results/tables/Hay_HCA_fine_module_medians.tsv", sep = "\t")

celltype_order <- ordered_intersect(preferred_celltype_order, unique(module_medians$cell_type))
module_order <- ordered_intersect(preferred_module_order, unique(module_medians$module))

plot_heatmap(
  df = module_medians,
  x_col = "cell_type",
  y_col = "module",
  fill_col = "module_z",
  x_order = celltype_order,
  y_order = module_order,
  title = "Transcriptome-derived glycosylation programs across fine Hay/HCA bone marrow cell types",
  fill_title = "Row z-score",
  outfile_base = "results/figures/Fig1_Hay_fine_celltype_glyco_module_heatmap",
  width = 15,
  height = 7.5
)

# ------------------------------------------------------------------------------
# 4. Focused AML-relevant module heatmap
# ------------------------------------------------------------------------------

message_ts("Generating AML-relevant module heatmap.")

focus_df <- module_medians[module %in% aml_relevant_modules]
focus_module_order <- ordered_intersect(aml_relevant_modules, unique(focus_df$module))

plot_heatmap(
  df = focus_df,
  x_col = "cell_type",
  y_col = "module",
  fill_col = "module_z",
  x_order = celltype_order,
  y_order = focus_module_order,
  title = "AML-relevant glycosylation axes across normal Hay/HCA bone marrow cell types",
  fill_title = "Row z-score",
  outfile_base = "results/figures/Fig2_Hay_AML_relevant_module_heatmap",
  width = 15,
  height = 5.5
)

# ------------------------------------------------------------------------------
# 5. Selected AML-relevant glycogene heatmap from Hay/HCA SCE
# ------------------------------------------------------------------------------

if (!file.exists(hay_sce_file)) {
  warning("Hay SCE file not found; skipping selected-glycogene heatmap: ", hay_sce_file)
} else {
  message_ts("Loading Hay/HCA SCE for selected-glycogene expression: ", hay_sce_file)
  hay <- readRDS(hay_sce_file)

  cd <- as.data.table(as.data.frame(SummarizedExperiment::colData(hay)))
  cd[, cell_index := seq_len(.N)]

  if (!all(c("Donor", "cell_type") %in% colnames(cd))) {
    warning("Hay SCE lacks required colData columns Donor and cell_type. Skipping selected-glycogene heatmap.")
  } else {
    keep_cells <- which(
      !is.na(cd$cell_type) &
        !(cd$cell_type %in% excluded_celltypes) &
        cd$cell_type %in% main_celltypes
    )

    assay_name <- find_counts_assay(hay)
    message_ts("Using Hay/HCA assay: ", assay_name)

    counts <- SummarizedExperiment::assay(hay, assay_name)
    counts <- counts[, keep_cells, drop = FALSE]

    cd_keep <- cd[keep_cells]
    cd_keep[, pb_id := paste(Donor, cell_type, sep = "__")]

    gene_symbols <- get_gene_symbols(hay)
    gene_symbols <- make.unique(as.character(gene_symbols))
    rownames(counts) <- gene_symbols

    genes_present <- intersect(selected_genes, rownames(counts))
    genes_missing <- setdiff(selected_genes, genes_present)
    if (length(genes_missing) > 0) {
      message_ts("Selected genes not found and skipped: ", paste(genes_missing, collapse = ", "))
    }

    if (length(genes_present) < 2) {
      warning("Fewer than 2 selected genes found. Skipping selected-glycogene heatmap.")
    } else {
      pb_factor <- factor(cd_keep$pb_id)
      design <- sparse.model.matrix(~ 0 + pb_factor)
      colnames(design) <- levels(pb_factor)

      pb_counts <- counts[genes_present, , drop = FALSE] %*% design
      pb_counts <- as.matrix(pb_counts)

      pb_ncells <- as.integer(table(pb_factor)[colnames(pb_counts)])
      names(pb_ncells) <- colnames(pb_counts)

      lib_size <- colSums(pb_counts)
      lib_size[lib_size == 0] <- NA_real_
      logcpm <- log2(t(t(pb_counts) / lib_size) * 1e6 + 1)

      pb_meta <- data.table(pb_id = colnames(logcpm))
      pb_meta[, donor := sub("__.*$", "", pb_id)]
      pb_meta[, cell_type := sub("^.*?__", "", pb_id)]
      pb_meta[, n_cells := pb_ncells[pb_id]]

      gene_long <- as.data.table(as.table(logcpm))
      setnames(gene_long, c("gene", "pb_id", "logCPM"))
      gene_long[, gene := as.character(gene)]
      gene_long[, pb_id := as.character(pb_id)]
      gene_long <- merge(gene_long, pb_meta, by = "pb_id", all.x = TRUE)

      data.table::fwrite(
        gene_long,
        "results/tables/Hay_HCA_selected_glycogene_logCPM_long.tsv",
        sep = "\t"
      )

      gene_medians <- gene_long[
        ,
        .(
          median_logCPM = median(logCPM, na.rm = TRUE),
          mean_logCPM = mean(logCPM, na.rm = TRUE),
          n_pseudobulk = uniqueN(pb_id)
        ),
        by = .(gene, cell_type)
      ]

      wide_gene <- dcast(gene_medians, gene ~ cell_type, value.var = "median_logCPM")
      mat_gene <- as.matrix(wide_gene[, -1, with = FALSE])
      rownames(mat_gene) <- wide_gene$gene
      mat_gene_z <- scale_rows(mat_gene)

      gene_medians_z <- as.data.table(as.table(mat_gene_z))
      setnames(gene_medians_z, c("gene", "cell_type", "gene_z"))
      gene_medians_z[, gene := as.character(gene)]
      gene_medians_z[, cell_type := as.character(cell_type)]

      gene_medians <- merge(gene_medians, gene_medians_z,
                            by = c("gene", "cell_type"), all.x = TRUE)

      data.table::fwrite(
        gene_medians,
        "results/tables/Hay_HCA_selected_glycogene_medians.tsv",
        sep = "\t"
      )

      gene_order <- ordered_intersect(selected_genes, unique(gene_medians$gene))

      plot_heatmap(
        df = gene_medians,
        x_col = "cell_type",
        y_col = "gene",
        fill_col = "gene_z",
        x_order = celltype_order,
        y_order = gene_order,
        title = "Selected AML-relevant glycogenes across fine Hay/HCA bone marrow cell types",
        fill_title = "Gene row z-score",
        outfile_base = "results/figures/Fig3_Hay_selected_AML_relevant_glycogene_heatmap",
        width = 15,
        height = 6.5
      )
    }
  }
}

message_ts("Done.")
}))

# ============================================================================
# Stage 07_tcga_download: Acquire TCGA-LAML transcriptomes
# Original component: 07_download_tcga_laml.R
# ============================================================================
.aml_stage("07_tcga_download", "Acquire TCGA-LAML transcriptomes", local({
# ==============================================================================
# scripts/07_download_tcga_laml.R
# Download/load TCGA-LAML RNA-seq counts and create robust sample metadata.
# v2: avoids failure on list columns and continues if clinical/MAF APIs fail.
#
# Output:
#   data/raw/tcga_laml/tcga_laml_star_counts_se.rds
#   data/raw/tcga_laml/tcga_laml_clinical.tsv
#   data/raw/tcga_laml/tcga_laml_maf.rds
#   data/processed/tcga_laml_metadata.rds
#   data/processed/tcga_laml_metadata.tsv
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("data/raw/tcga_laml")
safe_mkdir("data/processed")
safe_mkdir("results/tables")

install_bioc_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0) return(invisible(TRUE))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing, ask = FALSE, update = FALSE)
}

install_bioc_if_missing(c("TCGAbiolinks", "SummarizedExperiment"))

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(data.table)
})

se_file <- "data/raw/tcga_laml/tcga_laml_star_counts_se.rds"
clinical_file <- "data/raw/tcga_laml/tcga_laml_clinical.tsv"
maf_file <- "data/raw/tcga_laml/tcga_laml_maf.rds"

# ------------------------------------------------------------------------------
# RNA-seq STAR counts
# ------------------------------------------------------------------------------

if (file.exists(se_file)) {
  message_ts("TCGA-LAML SummarizedExperiment already exists: ", se_file)
  se <- readRDS(se_file)
} else {
  message_ts("Querying TCGA-LAML STAR - Counts from GDC via TCGAbiolinks.")
  query <- TCGAbiolinks::GDCquery(
    project = "TCGA-LAML",
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )

  message_ts("Downloading TCGA-LAML RNA-seq files. This may take time.")
  TCGAbiolinks::GDCdownload(query, method = "api", files.per.chunk = 20)

  message_ts("Preparing TCGA-LAML SummarizedExperiment.")
  se <- TCGAbiolinks::GDCprepare(query)
  saveRDS(se, se_file)
  message_ts("Saved: ", se_file)
}

# ------------------------------------------------------------------------------
# Clinical metadata
# ------------------------------------------------------------------------------

if (file.exists(clinical_file) && file.info(clinical_file)$size > 0) {
  clinical <- data.table::fread(clinical_file)
} else {
  message_ts("Downloading TCGA-LAML clinical metadata.")
  clinical <- tryCatch(
    as.data.table(TCGAbiolinks::GDCquery_clinic(project = "TCGA-LAML", type = "clinical")),
    error = function(e) {
      warning("Clinical download failed: ", conditionMessage(e))
      data.table()
    }
  )
  safe_fwrite(clinical, clinical_file, sep = "\t")
}

# ------------------------------------------------------------------------------
# Open somatic mutation MAF.
# This is optional for script completion because GDC/TCGAbiolinks APIs vary by version.
# Mutation flags can also be recovered from GDCprepare marker-paper columns.
# ------------------------------------------------------------------------------

if (file.exists(maf_file)) {
  maf <- readRDS(maf_file)
} else {
  message_ts("Trying to download TCGA-LAML open somatic MAF.")
  maf <- data.table()

  # Older TCGAbiolinks versions may contain a non-exported or exported helper.
  maf <- tryCatch({
    if (exists("GDCquery_Maf", envir = asNamespace("TCGAbiolinks"), inherits = FALSE)) {
      fn <- getFromNamespace("GDCquery_Maf", "TCGAbiolinks")
      as.data.table(fn(tumor = "LAML", pipelines = "mutect2"))
    } else {
      data.table()
    }
  }, error = function(e) {
    warning("GDCquery_Maf route failed: ", conditionMessage(e))
    data.table()
  })

  # Fallback through ordinary GDCquery for masked somatic mutation.
  if (nrow(maf) == 0) {
    maf <- tryCatch({
      qmaf <- TCGAbiolinks::GDCquery(
        project = "TCGA-LAML",
        data.category = "Simple Nucleotide Variation",
        data.type = "Masked Somatic Mutation",
        workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
      )
      TCGAbiolinks::GDCdownload(qmaf, method = "api")
      as.data.table(TCGAbiolinks::GDCprepare(qmaf))
    }, error = function(e) {
      warning("Masked somatic mutation GDCquery route failed: ", conditionMessage(e))
      data.table()
    })
  }

  saveRDS(maf, maf_file)
  message_ts("Saved MAF object: ", maf_file, " [rows=", nrow(maf), "]")
}

# ------------------------------------------------------------------------------
# Base sample metadata
# ------------------------------------------------------------------------------

sample_id <- colnames(se)
metadata <- as.data.table(as.data.frame(SummarizedExperiment::colData(se)))
metadata[, sample_id := sample_id]
metadata[, sample_short := extract_tcga_sample_short(sample_id)]
metadata[, patient_id := extract_tcga_patient(sample_id)]

# Add mutation flags from MAF if available, then supplement from marker-paper columns.
metadata <- add_mutation_flags_to_metadata(metadata, maf)
metadata <- add_mutation_flags_from_metadata_columns(metadata)
metadata[, mutation_priority_group := priority_mutation_group(metadata)]

# Merge selected clinical fields if possible.
if (nrow(clinical) > 0) {
  clinical <- as.data.table(clinical)
  clinical_id_col <- intersect(c("submitter_id", "case_submitter_id", "bcr_patient_barcode"), colnames(clinical))[1]
  if (!is.na(clinical_id_col)) {
    clinical[, patient_id := substr(as.character(get(clinical_id_col)), 1, 12)]
    keep_clin_cols <- unique(c(
      "patient_id",
      grep("age|gender|sex|vital|days|fab|cyto|risk|blast", colnames(clinical),
           ignore.case = TRUE, value = TRUE)
    ))
    clinical_sub <- unique(clinical[, ..keep_clin_cols])
    metadata <- merge(metadata, clinical_sub, by = "patient_id", all.x = TRUE)
  }
}

saveRDS(metadata, "data/processed/tcga_laml_metadata.rds")
safe_fwrite(metadata, "data/processed/tcga_laml_metadata.tsv", sep = "\t")

# Diagnostics for mutation flags.
mutation_cols <- grep("^mut_", colnames(metadata), value = TRUE)
mut_counts <- data.table(
  mutation_col = mutation_cols,
  n_mutated = vapply(mutation_cols, function(cc) sum(as.logical(metadata[[cc]]) %in% TRUE, na.rm = TRUE), integer(1)),
  n_total = nrow(metadata)
)
safe_fwrite(mut_counts, "results/tables/TCGA_LAML_mutation_flag_counts.tsv", sep = "\t")

message_ts("Saved TCGA-LAML metadata:")
message_ts("  data/processed/tcga_laml_metadata.rds")
message_ts("  data/processed/tcga_laml_metadata.tsv")
message_ts("  results/tables/TCGA_LAML_mutation_flag_counts.tsv")
message_ts("Done.")
}))

# ============================================================================
# Stage 08_tcga_scoring: Score TCGA-LAML glycosylation programs
# Original component: 08_score_tcga_laml_glycosylation.R
# ============================================================================
.aml_stage("08_tcga_scoring", "Score TCGA-LAML glycosylation programs", local({
# ==============================================================================
# scripts/08_score_tcga_laml_glycosylation.R
# Convert TCGA-LAML counts to gene-symbol logCPM and compute preliminary AML
# glycosylation module scores.
#
# Output:
#   data/processed/tcga_laml_counts_gene_symbol.rds
#   data/processed/tcga_laml_logcpm_gene_symbol.rds
#   results/tables/AML_TCGA_module_scores_within_aml_scale.tsv
#   results/tables/AML_TCGA_selected_glycogene_logCPM.tsv
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("data/processed")
safe_mkdir("results/tables")

suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
})

se_file <- "data/raw/tcga_laml/tcga_laml_star_counts_se.rds"
if (!file.exists(se_file)) {
  stop("TCGA-LAML SE not found. Run source('scripts/07_download_tcga_laml.R') first.")
}

message_ts("Loading TCGA-LAML SE: ", se_file)
se <- readRDS(se_file)

assay_name <- find_count_assay(se)
message_ts("Using assay: ", assay_name)

counts <- SummarizedExperiment::assay(se, assay_name)
gene_symbols <- extract_gene_symbols_from_se(se)

message_ts("Collapsing counts to gene symbols.")
counts_gene <- collapse_matrix_by_gene(counts, gene_symbols, fun = "sum")
counts_gene <- as.matrix(counts_gene)

# Remove non-informative genes.
keep <- rowSums(counts_gene, na.rm = TRUE) > 0
counts_gene <- counts_gene[keep, , drop = FALSE]

message_ts("Computing logCPM.")
logcpm_gene <- logcpm_from_counts(counts_gene)

saveRDS(counts_gene, "data/processed/tcga_laml_counts_gene_symbol.rds")
saveRDS(logcpm_gene, "data/processed/tcga_laml_logcpm_gene_symbol.rds")

modules <- load_glyco_modules()
message_ts("Scoring AML glycosylation modules on AML-only scale.")
aml_scores <- score_modules_from_logcpm(
  logcpm = logcpm_gene,
  modules = modules,
  min_genes = 3,
  center_scale = TRUE,
  dataset_label = "TCGA_LAML"
)

metadata <- if (file.exists("data/processed/tcga_laml_metadata.rds")) {
  as.data.table(readRDS("data/processed/tcga_laml_metadata.rds"))
} else {
  data.table(sample_id = colnames(logcpm_gene),
             sample_short = extract_tcga_sample_short(colnames(logcpm_gene)),
             patient_id = extract_tcga_patient(colnames(logcpm_gene)))
}

aml_scores <- merge(aml_scores, metadata, by = "sample_id", all.x = TRUE)
safe_fwrite(
  aml_scores,
  "results/tables/AML_TCGA_module_scores_within_aml_scale.tsv",
  sep = "\t"
)

sel <- selected_aml_glycogenes()
genes_present <- intersect(sel, rownames(logcpm_gene))
gene_dt <- as.data.table(as.table(logcpm_gene[genes_present, , drop = FALSE]))
setnames(gene_dt, c("gene", "sample_id", "logCPM"))
gene_dt[, gene := as.character(gene)]
gene_dt[, sample_id := as.character(sample_id)]
gene_dt <- merge(gene_dt, metadata, by = "sample_id", all.x = TRUE)
safe_fwrite(
  gene_dt,
  "results/tables/AML_TCGA_selected_glycogene_logCPM.tsv",
  sep = "\t"
)

message_ts("Saved:")
message_ts("  data/processed/tcga_laml_counts_gene_symbol.rds")
message_ts("  data/processed/tcga_laml_logcpm_gene_symbol.rds")
message_ts("  results/tables/AML_TCGA_module_scores_within_aml_scale.tsv")
message_ts("  results/tables/AML_TCGA_selected_glycogene_logCPM.tsv")
message_ts("Done.")
}))

# ============================================================================
# Stage 09_tcga_matching: Match TCGA-LAML to normal marrow states
# Original component: 09_match_tcga_aml_to_hay_reference.R
# ============================================================================
.aml_stage("09_tcga_matching", "Match TCGA-LAML to normal marrow states", local({
# ==============================================================================
# scripts/09_match_tcga_aml_to_hay_reference.R
# Match each TCGA-LAML AML sample to the nearest normal Hay/HCA marrow counterpart
# using non-glycogene variable genes, then compute matched-normal glycosylation
# residuals.
#
# Output:
#   data/processed/Hay_HCA_normal_pseudobulk_logcpm_gene_symbol.rds
#   data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds
#   results/tables/AML_TCGA_nearest_Hay_normal_counterpart.tsv
#   results/tables/AML_TCGA_Hay_correlation_matrix.tsv
#   results/tables/AML_TCGA_module_scores_combined_scale.tsv
#   results/tables/Hay_HCA_normal_module_scores_combined_scale.tsv
#   results/tables/AML_TCGA_glyco_residuals_long.tsv
#   results/tables/AML_TCGA_glyco_residuals_wide.tsv
#   results/tables/AML_TCGA_selected_glycogene_residuals_long.tsv
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("data/processed")
safe_mkdir("results/tables")

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(SummarizedExperiment)
})

# User settings
min_cells_per_normal_pseudobulk <- 50
min_normal_donors_per_celltype <- 5
n_matching_genes <- 2000

aml_logcpm_file <- "data/processed/tcga_laml_logcpm_gene_symbol.rds"
hay_sce_file <- "data/processed/hay_hca_sce.rds"

if (!file.exists(aml_logcpm_file)) {
  stop("AML logCPM matrix not found. Run source('scripts/08_score_tcga_laml_glycosylation.R') first.")
}
if (!file.exists(hay_sce_file)) {
  stop("Hay/HCA SCE not found. Run Phase I and source('scripts/02b_attach_hay_annotations.R') first.")
}

message_ts("Loading AML logCPM: ", aml_logcpm_file)
aml_logcpm <- readRDS(aml_logcpm_file)
rownames(aml_logcpm) <- clean_gene_symbols(rownames(aml_logcpm))

message_ts("Loading Hay/HCA SCE: ", hay_sce_file)
hay <- readRDS(hay_sce_file)
cd <- as.data.table(as.data.frame(SummarizedExperiment::colData(hay)))
if (!all(c("Donor", "cell_type") %in% colnames(cd))) {
  stop("Hay/HCA SCE must contain colData columns Donor and cell_type.")
}

keep_cells <- which(!is.na(cd$cell_type) & cd$cell_type != "unannotated")
cd_keep <- cd[keep_cells]
cd_keep[, pb_id := paste(Donor, cell_type, sep = "__")]

# Cell-count filter per donor x cell type.
pb_counts_cells <- cd_keep[, .N, by = pb_id]
valid_pb <- pb_counts_cells[N >= min_cells_per_normal_pseudobulk, pb_id]
keep_cells2 <- keep_cells[cd_keep$pb_id %in% valid_pb]
cd_keep2 <- cd[keep_cells2]
cd_keep2[, pb_id := paste(Donor, cell_type, sep = "__")]

support <- cd_keep2[, .(n_donors = uniqueN(Donor), total_cells = .N), by = cell_type]
valid_celltypes <- support[n_donors >= min_normal_donors_per_celltype, cell_type]
keep_cells3 <- keep_cells2[cd_keep2$cell_type %in% valid_celltypes]
cd_keep3 <- cd[keep_cells3]
cd_keep3[, pb_id := paste(Donor, cell_type, sep = "__")]

message_ts("Hay/HCA retained cells for normal reference: ", nrow(cd_keep3))
message_ts("Hay/HCA retained cell types: ", length(unique(cd_keep3$cell_type)))

assay_name <- find_count_assay(hay)
message_ts("Using Hay/HCA assay: ", assay_name)
hay_counts <- SummarizedExperiment::assay(hay, assay_name)
hay_counts <- hay_counts[, keep_cells3, drop = FALSE]

hay_genes <- extract_gene_symbols_from_se(hay)
hay_genes <- clean_gene_symbols(hay_genes)
rownames(hay_counts) <- make.unique(hay_genes)

pb_factor <- factor(cd_keep3$pb_id)
design <- Matrix::sparse.model.matrix(~ 0 + pb_factor)
colnames(design) <- levels(pb_factor)

message_ts("Aggregating Hay/HCA donor x cell-type pseudobulk counts.")
normal_pb_counts <- hay_counts %*% design
normal_pb_counts <- as(normal_pb_counts, "dgCMatrix")

# Collapse duplicated gene symbols after pseudobulk aggregation.
normal_pb_counts <- collapse_matrix_by_gene(normal_pb_counts, sub("\\.\\d+$", "", rownames(normal_pb_counts)), fun = "sum")
normal_pb_counts <- as.matrix(normal_pb_counts)
normal_pb_counts <- normal_pb_counts[rowSums(normal_pb_counts) > 0, , drop = FALSE]
normal_pb_logcpm <- logcpm_from_counts(normal_pb_counts)

pb_meta <- data.table(sample_id = colnames(normal_pb_logcpm))
pb_meta[, donor := sub("__.*$", "", sample_id)]
pb_meta[, cell_type := sub("^.*?__", "", sample_id)]
safe_fwrite(pb_meta, "results/tables/Hay_HCA_normal_reference_pseudobulk_metadata.tsv", sep = "\t")

saveRDS(normal_pb_logcpm, "data/processed/Hay_HCA_normal_pseudobulk_logcpm_gene_symbol.rds")

# Cell-type centroids: median logCPM across donor pseudobulks.
message_ts("Computing Hay/HCA cell-type centroids.")
celltypes <- unique(pb_meta$cell_type)
centroids <- sapply(celltypes, function(ct) {
  cols <- pb_meta[cell_type == ct, sample_id]
  matrixStats::rowMedians(normal_pb_logcpm[, cols, drop = FALSE], na.rm = TRUE)
})
rownames(centroids) <- rownames(normal_pb_logcpm)
colnames(centroids) <- celltypes
saveRDS(centroids, "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds")

# Matching genes: shared non-glycogene variable genes.
modules <- load_glyco_modules()
glyco_genes <- unique(unlist(modules))
common <- intersect(rownames(aml_logcpm), rownames(centroids))
common <- setdiff(common, glyco_genes)

if (length(common) < 500) {
  warning("Fewer than 500 non-glycogene common genes available for matching.")
}
normal_var <- matrixStats::rowVars(as.matrix(centroids[common, , drop = FALSE]), na.rm = TRUE)
names(normal_var) <- common
matching_genes <- names(sort(normal_var, decreasing = TRUE))[seq_len(min(n_matching_genes, length(normal_var)))]
safe_fwrite(
  data.table(gene = matching_genes, normal_centroid_variance = normal_var[matching_genes]),
  "results/tables/AML_TCGA_Hay_matching_genes.tsv",
  sep = "\t"
)

message_ts("Matching AML samples to Hay/HCA cell-type centroids using ", length(matching_genes), " non-glycogene variable genes.")
# Correlate each AML sample with each normal Hay/HCA cell-type centroid across
# matching genes. In stats::cor(), rows are observations and columns are variables,
# so matrices must be genes x samples/celltypes, not transposed.
aml_match_mat <- as.matrix(aml_logcpm[matching_genes, , drop = FALSE])
normal_match_mat <- as.matrix(centroids[matching_genes, , drop = FALSE])

# Remove genes with missing or non-finite values in either matrix.
finite_genes <- rowSums(!is.finite(aml_match_mat)) == 0 &
  rowSums(!is.finite(normal_match_mat)) == 0

aml_match_mat <- aml_match_mat[finite_genes, , drop = FALSE]
normal_match_mat <- normal_match_mat[finite_genes, , drop = FALSE]

if (nrow(aml_match_mat) < 100) {
  stop("Too few finite matching genes remain for AML-to-normal matching: ", nrow(aml_match_mat))
}

cor_mat <- cor(
  x = aml_match_mat,
  y = normal_match_mat,
  method = "spearman",
  use = "pairwise.complete.obs"
)

cor_dt <- as.data.table(cor_mat, keep.rownames = "sample_id")
safe_fwrite(cor_dt, "results/tables/AML_TCGA_Hay_correlation_matrix.tsv", sep = "\t")

best_idx <- max.col(cor_mat, ties.method = "first")
match_dt <- data.table(
  sample_id = rownames(cor_mat),
  matched_normal_cell_type = colnames(cor_mat)[best_idx],
  matched_normal_correlation = cor_mat[cbind(seq_len(nrow(cor_mat)), best_idx)]
)

metadata <- if (file.exists("data/processed/tcga_laml_metadata.rds")) {
  as.data.table(readRDS("data/processed/tcga_laml_metadata.rds"))
} else {
  data.table(sample_id = colnames(aml_logcpm),
             sample_short = extract_tcga_sample_short(colnames(aml_logcpm)),
             patient_id = extract_tcga_patient(colnames(aml_logcpm)))
}
match_dt <- merge(match_dt, metadata, by = "sample_id", all.x = TRUE)
safe_fwrite(match_dt, "results/tables/AML_TCGA_nearest_Hay_normal_counterpart.tsv", sep = "\t")

# Combined-scale glycosylation module scores for AML and normal centroids.
message_ts("Computing combined-scale module scores for AML samples and Hay/HCA normal centroids.")
common_module_genes <- intersect(rownames(aml_logcpm), rownames(centroids))
combined_expr <- cbind(
  aml_logcpm[common_module_genes, , drop = FALSE],
  centroids[common_module_genes, , drop = FALSE]
)

combined_scores <- score_modules_from_logcpm(
  logcpm = combined_expr,
  modules = modules,
  min_genes = 3,
  center_scale = TRUE,
  dataset_label = "combined_AML_normal"
)

aml_samples <- colnames(aml_logcpm)
normal_samples <- colnames(centroids)

aml_scores <- combined_scores[sample_id %in% aml_samples]
aml_scores[, dataset := "TCGA_LAML"]
normal_scores <- combined_scores[sample_id %in% normal_samples]
normal_scores[, dataset := "Hay_HCA_normal_centroid"]
setnames(normal_scores, "sample_id", "matched_normal_cell_type")

safe_fwrite(aml_scores, "results/tables/AML_TCGA_module_scores_combined_scale.tsv", sep = "\t")
safe_fwrite(normal_scores, "results/tables/Hay_HCA_normal_module_scores_combined_scale.tsv", sep = "\t")

# Residual = AML module score - matched normal module score.
res <- merge(
  aml_scores[, .(sample_id, module, aml_score = score, n_genes_used)],
  match_dt[, .(sample_id, matched_normal_cell_type, matched_normal_correlation)],
  by = "sample_id",
  all.x = TRUE
)

res <- merge(
  res,
  normal_scores[, .(matched_normal_cell_type, module, matched_normal_score = score)],
  by = c("matched_normal_cell_type", "module"),
  all.x = TRUE
)

res[, glyco_residual := aml_score - matched_normal_score]
res <- merge(res, metadata, by = "sample_id", all.x = TRUE)

safe_fwrite(res, "results/tables/AML_TCGA_glyco_residuals_long.tsv", sep = "\t")

res_wide <- dcast(
  res,
  sample_id + matched_normal_cell_type + matched_normal_correlation ~ module,
  value.var = "glyco_residual"
)
safe_fwrite(res_wide, "results/tables/AML_TCGA_glyco_residuals_wide.tsv", sep = "\t")

# Selected gene residuals on combined gene-level z-score scale.
sel <- selected_aml_glycogenes()
sel_present <- intersect(sel, rownames(combined_expr))
if (length(sel_present) >= 2) {
  gene_z <- t(scale(t(as.matrix(combined_expr[sel_present, , drop = FALSE]))))
  gene_z[is.na(gene_z)] <- 0

  aml_gene_z <- gene_z[, aml_samples, drop = FALSE]
  normal_gene_z <- gene_z[, normal_samples, drop = FALSE]

  gene_res <- rbindlist(lapply(aml_samples, function(sid) {
    mct <- match_dt[sample_id == sid, matched_normal_cell_type][1]
    data.table(
      sample_id = sid,
      matched_normal_cell_type = mct,
      gene = sel_present,
      aml_gene_z = as.numeric(aml_gene_z[sel_present, sid]),
      matched_normal_gene_z = as.numeric(normal_gene_z[sel_present, mct])
    )
  }))
  gene_res[, gene_residual := aml_gene_z - matched_normal_gene_z]
  gene_res <- merge(gene_res, metadata, by = "sample_id", all.x = TRUE)
  safe_fwrite(gene_res, "results/tables/AML_TCGA_selected_glycogene_residuals_long.tsv", sep = "\t")
}

message_ts("Saved matched-normal AML glycosylation residual outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 10_tcga_subtypes: Test TCGA-LAML subtype associations
# Original component: 10_tcga_aml_subtype_glyco_residuals.R
# ============================================================================
.aml_stage("10_tcga_subtypes", "Test TCGA-LAML subtype associations", local({
# ==============================================================================
# scripts/10_tcga_aml_subtype_glyco_residuals.R
# Identify AML subtype-associated glycosylation residual patterns.
#
# v5 patch:
#   - Handles the current TCGA-LAML state where mutation flags are all zero.
#   - Still writes AML-vs-matched-normal residual tests.
#   - Writes empty but schema-valid mutation-association tables if no usable
#     mutation flags are available.
#
# Output:
#   results/tables/AML_TCGA_module_residual_vs_zero.tsv
#   results/tables/AML_TCGA_module_residual_mutation_associations.tsv
#   results/tables/AML_TCGA_module_residual_priority_group_medians.tsv
#   results/tables/AML_TCGA_module_residual_priority_group_pairwise.tsv
#   results/tables/AML_TCGA_sample_annotation_for_residuals.tsv
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")

suppressPackageStartupMessages({
  library(data.table)
})

res_file <- "results/tables/AML_TCGA_glyco_residuals_long.tsv"
if (!file.exists(res_file)) {
  stop("Residual file not found. Run source('scripts/09_match_tcga_aml_to_hay_reference.R') first.")
}

res <- data.table::fread(res_file)

if (!"patient_id" %in% colnames(res)) {
  res[, patient_id := extract_tcga_patient(sample_id)]
}
if (!"mutation_priority_group" %in% colnames(res)) {
  res[, mutation_priority_group := priority_mutation_group(res)]
}

sample_annot_cols <- unique(c(
  "sample_id", "patient_id", "matched_normal_cell_type", "matched_normal_correlation",
  grep("^mut_", colnames(res), value = TRUE),
  "mutation_priority_group"
))
sample_annot_cols <- intersect(sample_annot_cols, colnames(res))
sample_annot <- unique(res[, ..sample_annot_cols])
safe_fwrite(sample_annot, "results/tables/AML_TCGA_sample_annotation_for_residuals.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# 1. AML vs matched-normal residual significantly different from zero.
# ------------------------------------------------------------------------------

message_ts("Testing module residuals against zero.")

vs_zero <- res[
  ,
  .(
    n = sum(is.finite(glyco_residual)),
    median_residual = median(glyco_residual, na.rm = TRUE),
    mean_residual = mean(glyco_residual, na.rm = TRUE),
    sd_residual = sd(glyco_residual, na.rm = TRUE),
    p_value = safe_wilcox(glyco_residual, mu = 0)
  ),
  by = module
]
vs_zero[, fdr := p.adjust(p_value, method = "BH")]
vs_zero <- vs_zero[order(fdr, -abs(median_residual))]
safe_fwrite(vs_zero, "results/tables/AML_TCGA_module_residual_vs_zero.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# 2. Mutation-associated residuals.
# ------------------------------------------------------------------------------

mutation_cols <- grep("^mut_", colnames(res), value = TRUE)
mutation_cols <- mutation_cols[vapply(mutation_cols, function(cc) {
  vals <- unique(na.omit(as.logical(res[[cc]])))
  length(vals) > 1
}, logical(1))]

message_ts("Testing mutation associations for ", length(mutation_cols), " mutation flags.")

assoc_schema <- data.table(
  mutation = character(),
  mutation_col = character(),
  module = character(),
  n_mut = integer(),
  n_wt = integer(),
  median_mut = numeric(),
  median_wt = numeric(),
  delta_median = numeric(),
  p_value = numeric(),
  fdr = numeric()
)

if (length(mutation_cols) == 0) {
  warning(
    "No usable mutation flags found. Writing empty mutation-association table. ",
    "This is expected if TCGA mutation annotations were not recovered."
  )
  assoc <- assoc_schema
} else {
  assoc <- rbindlist(lapply(mutation_cols, function(mut_col) {
    rbindlist(lapply(unique(res$module), function(mod) {
      dt <- res[module == mod]
      flag <- as.logical(dt[[mut_col]])
      x <- dt[flag %in% TRUE, glyco_residual]
      y <- dt[flag %in% FALSE, glyco_residual]
      data.table(
        mutation = sub("^mut_", "", mut_col),
        mutation_col = mut_col,
        module = mod,
        n_mut = sum(flag %in% TRUE, na.rm = TRUE),
        n_wt = sum(flag %in% FALSE, na.rm = TRUE),
        median_mut = median(x, na.rm = TRUE),
        median_wt = median(y, na.rm = TRUE),
        delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
        p_value = safe_wilcox(x, y)
      )
    }))
  }), use.names = TRUE, fill = TRUE)

  assoc[n_mut < 5 | n_wt < 10, p_value := NA_real_]
  assoc[, fdr := p.adjust(p_value, method = "BH")]
  assoc <- assoc[order(fdr, -abs(delta_median))]
}

safe_fwrite(assoc, "results/tables/AML_TCGA_module_residual_mutation_associations.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# 3. Priority mutation group medians and pairwise comparisons.
# ------------------------------------------------------------------------------

if (!"mutation_priority_group" %in% colnames(res)) {
  res[, mutation_priority_group := priority_mutation_group(res)]
}

group_medians <- res[
  ,
  .(
    n = .N,
    n_samples = uniqueN(sample_id),
    median_residual = median(glyco_residual, na.rm = TRUE),
    mean_residual = mean(glyco_residual, na.rm = TRUE)
  ),
  by = .(mutation_priority_group, module)
][order(module, mutation_priority_group)]

safe_fwrite(
  group_medians,
  "results/tables/AML_TCGA_module_residual_priority_group_medians.tsv",
  sep = "\t"
)

groups <- sort(unique(res$mutation_priority_group))
pairs <- if (length(groups) >= 2) combn(groups, 2, simplify = FALSE) else list()

pairwise_schema <- data.table(
  module = character(),
  group1 = character(),
  group2 = character(),
  n1 = integer(),
  n2 = integer(),
  median1 = numeric(),
  median2 = numeric(),
  delta_median = numeric(),
  p_value = numeric(),
  fdr = numeric()
)

if (length(pairs) == 0) {
  warning(
    "Only one mutation_priority_group is present. Writing empty pairwise group table. ",
    "This is expected when mutation flags are unavailable."
  )
  pairwise <- pairwise_schema
} else {
  pairwise <- rbindlist(lapply(unique(res$module), function(mod) {
    dtm <- res[module == mod]
    rbindlist(lapply(pairs, function(pp) {
      x <- dtm[mutation_priority_group == pp[1], glyco_residual]
      y <- dtm[mutation_priority_group == pp[2], glyco_residual]
      data.table(
        module = mod,
        group1 = pp[1],
        group2 = pp[2],
        n1 = length(x),
        n2 = length(y),
        median1 = median(x, na.rm = TRUE),
        median2 = median(y, na.rm = TRUE),
        delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
        p_value = safe_wilcox(x, y)
      )
    }))
  }), use.names = TRUE, fill = TRUE)

  pairwise[n1 < 5 | n2 < 5, p_value := NA_real_]
  pairwise[, fdr := p.adjust(p_value, method = "BH")]
  pairwise <- pairwise[order(fdr, -abs(delta_median))]
}

safe_fwrite(
  pairwise,
  "results/tables/AML_TCGA_module_residual_priority_group_pairwise.tsv",
  sep = "\t"
)

message_ts("Saved subtype/residual association tables.")
message_ts("Done.")
}))

# ============================================================================
# Stage 11_tcga_figures: Generate TCGA-LAML figures
# Original component: 11_figures_phase2_tcga_aml.R
# ============================================================================
.aml_stage("11_tcga_figures", "Generate TCGA-LAML figures", local({
# ==============================================================================
# scripts/11_figures_phase2_tcga_aml.R
# Generate Phase II TCGA-LAML AML glycosylation residual figures.
#
# Output:
#   results/figures/Fig5_AML_TCGA_nearest_normal_counterpart_distribution.pdf/png
#   results/figures/Fig6_AML_TCGA_residual_module_heatmap_by_sample.pdf/png
#   results/figures/Fig7_AML_TCGA_residual_module_medians_by_mutation_group.pdf/png
#   results/figures/Fig8_AML_TCGA_top_mutation_association_boxplots.pdf/png
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/figures")
safe_mkdir("results/tables")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

res_file <- "results/tables/AML_TCGA_glyco_residuals_long.tsv"
match_file <- "results/tables/AML_TCGA_nearest_Hay_normal_counterpart.tsv"
assoc_file <- "results/tables/AML_TCGA_module_residual_mutation_associations.tsv"
group_median_file <- "results/tables/AML_TCGA_module_residual_priority_group_medians.tsv"

if (!file.exists(res_file)) stop("Missing residual file: ", res_file)
if (!file.exists(match_file)) stop("Missing match file: ", match_file)

res <- data.table::fread(res_file)
match_dt <- data.table::fread(match_file)

if (!"mutation_priority_group" %in% colnames(res)) {
  res[, mutation_priority_group := priority_mutation_group(res)]
}
if (!"mutation_priority_group" %in% colnames(match_dt)) {
  match_dt[, mutation_priority_group := priority_mutation_group(match_dt)]
}

# ------------------------------------------------------------------------------
# Figure 5: nearest normal counterpart distribution
# ------------------------------------------------------------------------------

p5 <- ggplot(match_dt, aes(x = reorder(matched_normal_cell_type, matched_normal_cell_type, function(x) length(x)))) +
  geom_bar() +
  coord_flip() +
  labs(
    x = "Matched normal Hay/HCA cell type",
    y = "Number of TCGA-LAML samples",
    title = "Nearest normal Hay/HCA counterpart for TCGA-LAML samples"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/figures/Fig5_AML_TCGA_nearest_normal_counterpart_distribution.pdf", p5, width = 8, height = 6, useDingbats = FALSE)
ggsave("results/figures/Fig5_AML_TCGA_nearest_normal_counterpart_distribution.png", p5, width = 8, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 6: residual module heatmap by sample
# ------------------------------------------------------------------------------

# Order samples by matched normal cell type, then mutation priority group.
sample_order <- unique(match_dt[order(matched_normal_cell_type, mutation_priority_group, -matched_normal_correlation), sample_id])
module_order <- c(
  "SIALYLATION_GLOBAL",
  "FUCOSYLATION_GLOBAL",
  "SELECTIN_LIGAND_SLEX_AXIS",
  "MUCIN_TYPE_O_GLYCAN_INITIATION_EXTENSION",
  "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING",
  "GLYCO_IMMUNE_SURFACE_SCAFFOLDS",
  "GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS",
  "GAG_HEPARAN_SULFATE_AXIS",
  "GAG_CHONDROITIN_DERMATAN_AXIS",
  "NUCLEOTIDE_SUGAR_SYNTHESIS_TRANSPORT",
  "O_GLCNAC_AND_HEXOSAMINE_AXIS",
  "LYSOSOMAL_GLYCAN_DEGRADATION"
)
module_order <- c(intersect(module_order, unique(res$module)), setdiff(unique(res$module), module_order))

plot_res <- copy(res)
plot_res[, sample_id := factor(sample_id, levels = sample_order)]
plot_res[, module := factor(module, levels = rev(module_order))]

p6 <- ggplot(plot_res, aes(x = sample_id, y = module, fill = glyco_residual)) +
  geom_tile() +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C7342D", midpoint = 0, name = "AML - normal\nresidual") +
  labs(
    x = "TCGA-LAML sample",
    y = NULL,
    title = "Matched-normal glycosylation residuals across TCGA-LAML samples"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

ggsave("results/figures/Fig6_AML_TCGA_residual_module_heatmap_by_sample.pdf", p6, width = 13, height = 5.5, useDingbats = FALSE)
ggsave("results/figures/Fig6_AML_TCGA_residual_module_heatmap_by_sample.png", p6, width = 13, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 7: mutation-priority-group median residual heatmap
# ------------------------------------------------------------------------------

if (!file.exists(group_median_file)) {
  warning("Group median file not found. Run script 10 first: ", group_median_file)
} else {
  gm <- data.table::fread(group_median_file)
  group_order <- gm[, .(n_samples = max(n_samples, na.rm = TRUE)), by = mutation_priority_group][order(-n_samples), mutation_priority_group]
  gm[, mutation_priority_group := factor(mutation_priority_group, levels = group_order)]
  gm[, module := factor(module, levels = rev(module_order))]

  p7 <- ggplot(gm, aes(x = mutation_priority_group, y = module, fill = median_residual)) +
    geom_tile(color = "grey85", linewidth = 0.2) +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C7342D", midpoint = 0, name = "Median\nresidual") +
    labs(
      x = "Priority AML mutation group",
      y = NULL,
      title = "AML subtype-associated glycosylation residual patterns"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig7_AML_TCGA_residual_module_medians_by_mutation_group.pdf", p7, width = 9, height = 5.5, useDingbats = FALSE)
  ggsave("results/figures/Fig7_AML_TCGA_residual_module_medians_by_mutation_group.png", p7, width = 9, height = 5.5, dpi = 300)
}

# ------------------------------------------------------------------------------
# Figure 8: top mutation association boxplots
# ------------------------------------------------------------------------------

if (!file.exists(assoc_file)) {
  warning("Association file not found. Run script 10 first: ", assoc_file)
} else {
  assoc <- data.table::fread(assoc_file)
  top <- assoc[is.finite(fdr) & n_mut >= 5 & n_wt >= 10][order(fdr, -abs(delta_median))]
  if (nrow(top) == 0) {
    top <- assoc[is.finite(p_value) & n_mut >= 5 & n_wt >= 10][order(p_value, -abs(delta_median))]
  }
  top <- head(top, 6)

  if (nrow(top) > 0) {
    box_dt <- rbindlist(lapply(seq_len(nrow(top)), function(i) {
      mut_col <- top$mutation_col[i]
      mod <- top$module[i]
      dt <- res[module == mod]
      if (!mut_col %in% colnames(dt)) return(NULL)
      dt[, comparison := paste0(top$mutation[i], ": ", mod)]
      dt[, mutation_status := ifelse(as.logical(get(mut_col)) %in% TRUE, "Mutated", "Wild-type")]
      dt
    }), use.names = TRUE, fill = TRUE)

    if (nrow(box_dt) > 0) {
      box_dt[, comparison := factor(comparison, levels = unique(comparison))]

      p8 <- ggplot(box_dt, aes(x = mutation_status, y = glyco_residual)) +
        geom_boxplot(outlier.shape = NA) +
        geom_jitter(width = 0.15, alpha = 0.45, size = 0.8) +
        facet_wrap(~ comparison, scales = "free_y", ncol = 3) +
        labs(
          x = NULL,
          y = "AML - matched normal glycosylation residual",
          title = "Top AML mutation-associated glycosylation residuals"
        ) +
        theme_minimal(base_size = 10) +
        theme(
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(face = "bold", hjust = 0.5)
        )

      ggsave("results/figures/Fig8_AML_TCGA_top_mutation_association_boxplots.pdf", p8, width = 11, height = 7, useDingbats = FALSE)
      ggsave("results/figures/Fig8_AML_TCGA_top_mutation_association_boxplots.png", p8, width = 11, height = 7, dpi = 300)
    }
  } else {
    warning("No mutation associations passed minimum sample thresholds for boxplots.")
  }
}

message_ts("Saved Phase II AML figures.")
message_ts("Done.")
}))

# ============================================================================
# Stage 12_beataml_download: Acquire BeatAML2 data
# Original component: 12_download_beataml2_memory_efficient.R
# ============================================================================
.aml_stage("12_beataml_download", "Acquire BeatAML2 data", local({
# ==============================================================================
# scripts/12_download_beataml2_memory_efficient.R
# Download BeatAML2 public files with robust URL fallbacks.
#
# Files downloaded:
#   data/raw/beataml2/beataml_waves1to4_norm_exp_dbgap.txt
#   data/raw/beataml2/beataml_wes_wv1to4_mutations_dbgap.txt
#   data/raw/beataml2/beataml_wv1to4_clinical.xlsx
#   data/raw/beataml2/beataml_waves1to4_sample_mapping.xlsx
#   data/raw/beataml2/beataml_probit_curve_fits_v4_dbgap.txt
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("data/raw/beataml2")
safe_mkdir("results/tables")

repo_raw <- "https://raw.githubusercontent.com/biodev/beataml2.0_data/main"
repo_media <- "https://media.githubusercontent.com/media/biodev/beataml2.0_data/main"

files <- data.table::data.table(
  name = c(
    "beataml_waves1to4_norm_exp_dbgap.txt",
    "beataml_wes_wv1to4_mutations_dbgap.txt",
    "beataml_wv1to4_clinical.xlsx",
    "beataml_waves1to4_sample_mapping.xlsx",
    "beataml_probit_curve_fits_v4_dbgap.txt"
  )
)

files[, destfile := file.path("data/raw/beataml2", name)]
files[, url_media := paste(repo_media, name, sep = "/")]
files[, url_raw := paste(repo_raw, name, sep = "/")]

download_report <- files[, {
  ok <- download_first_working(
    urls = c(url_media, url_raw),
    destfile = destfile,
    quiet = FALSE
  )
  .(
    downloaded = ok,
    path = destfile,
    size_mb = if (file.exists(destfile)) round(file.info(destfile)$size / 1024^2, 3) else NA_real_,
    lfs_pointer = if (file.exists(destfile)) is_lfs_pointer(destfile) else NA
  )
}, by = name]

safe_fwrite(download_report, "results/tables/BeatAML2_download_report.tsv", sep = "\t")
print(download_report)

if (any(!download_report$downloaded)) {
  warning(
    "Some BeatAML2 files could not be downloaded automatically. ",
    "Download them manually from https://biodev.github.io/BeatAML2/ or the biodev/beataml2.0_data GitHub repository ",
    "and place them in data/raw/beataml2."
  )
}

message_ts("Done.")
}))

# ============================================================================
# Stage 13_beataml_prepare: Prepare BeatAML2 target expression
# Original component: 13_prepare_beataml2_target_expression.R
# ============================================================================
.aml_stage("13_beataml_prepare", "Prepare BeatAML2 target expression", local({
# ==============================================================================
# scripts/13_prepare_beataml2_target_expression.R
# Memory-efficiently subset BeatAML2 normalized expression to:
#   - glycosylation-module genes
#   - selected AML-relevant glycogenes
#   - Hay/HCA normal-reference matching genes
#
# v2 patch:
#   - detects whether BeatAML2 expression is genes x samples or samples x genes.
#   - if genes are columns, uses fread(select=...) to read only target gene columns.
#
# Outputs:
#   results/tables/BeatAML2_target_genes.tsv
#   results/tables/BeatAML2_expression_orientation_diagnostics.tsv
#   data/processed/beataml2_norm_exp_target_genes.tsv.gz          [only if genes are rows]
#   data/processed/beataml2_norm_exp_target_genes_matrix.rds
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("data/processed")
safe_mkdir("results/tables")

expr_file <- "data/raw/beataml2/beataml_waves1to4_norm_exp_dbgap.txt"
normal_centroid_file <- "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds"

if (!file.exists(expr_file)) {
  stop("BeatAML2 normalized expression file not found. Run script 12 first.")
}
if (!file.exists(normal_centroid_file)) {
  stop(
    "Normal Hay/HCA centroid file not found: ", normal_centroid_file, "\n",
    "Run TCGA script 09 once, or generate the Hay normal centroid object first."
  )
}

modules <- load_glyco_modules()
glyco_genes <- unique(unlist(modules))
selected_genes <- selected_aml_glycogenes()

message_ts("Loading normal Hay/HCA centroids: ", normal_centroid_file)
centroids <- readRDS(normal_centroid_file)
rownames(centroids) <- clean_gene_symbols(rownames(centroids))

common_normal <- setdiff(rownames(centroids), glyco_genes)
normal_var <- matrixStats::rowVars(as.matrix(centroids[common_normal, , drop = FALSE]), na.rm = TRUE)
names(normal_var) <- common_normal
matching_genes <- names(sort(normal_var, decreasing = TRUE))[seq_len(min(3000, length(normal_var)))]

target_genes <- unique(clean_gene_symbols(c(glyco_genes, selected_genes, matching_genes)))
target_dt <- data.table::data.table(
  gene = target_genes,
  role = paste(
    ifelse(target_genes %in% glyco_genes, "glyco_module", ""),
    ifelse(target_genes %in% selected_genes, "selected_glycogene", ""),
    ifelse(target_genes %in% matching_genes, "normal_matching", ""),
    sep = ";"
  )
)
target_dt[, role := gsub("^;+|;+$", "", role)]
target_dt[, role := gsub(";+", ";", role)]

safe_fwrite(target_dt, "results/tables/BeatAML2_target_genes.tsv", sep = "\t")

subset_file <- "data/processed/beataml2_norm_exp_target_genes.tsv.gz"
matrix_file <- "data/processed/beataml2_norm_exp_target_genes_matrix.rds"

# Remove stale matrix generated by older scripts, if present.
if (file.exists(matrix_file)) {
  message_ts("Removing prior target-expression matrix to avoid stale orientation/parsing: ", matrix_file)
  file.remove(matrix_file)
}
if (file.exists(subset_file)) {
  message_ts("Removing prior target-expression subset to avoid stale row filtering: ", subset_file)
  file.remove(subset_file)
}

message_ts("Preparing memory-efficient BeatAML2 target-expression matrix.")
prep <- prepare_target_expression_matrix(
  infile = expr_file,
  outfile_rds = matrix_file,
  target_genes = target_genes,
  subset_tsv_gz = subset_file,
  chunk_lines = 50000
)

safe_fwrite(prep$diagnostics, "results/tables/BeatAML2_expression_orientation_diagnostics.tsv", sep = "\t")

expr <- prep$matrix
safe_fwrite(
  data.table(
    n_genes = nrow(expr),
    n_samples = ncol(expr),
    matrix_file = matrix_file,
    n_glyco_genes_present = length(intersect(glyco_genes, rownames(expr))),
    n_selected_genes_present = length(intersect(selected_genes, rownames(expr))),
    n_matching_genes_present = length(intersect(matching_genes, rownames(expr))),
    n_finite_values = sum(is.finite(expr)),
    fraction_finite_values = mean(is.finite(expr)),
    min_value = suppressWarnings(min(expr, na.rm = TRUE)),
    median_value = suppressWarnings(median(as.numeric(expr), na.rm = TRUE)),
    max_value = suppressWarnings(max(expr, na.rm = TRUE)),
    sample_column_examples = attr(expr, "sample_column_examples")
  ),
  "results/tables/BeatAML2_target_expression_summary.tsv",
  sep = "\t"
)

message_ts("Saved target expression matrix: ", matrix_file)
message_ts("Dimensions: ", nrow(expr), " genes x ", ncol(expr), " samples")
message_ts("Done.")
}))

# ============================================================================
# Stage 14_beataml_matching: Match BeatAML2 to normal marrow states
# Original component: 14_score_match_beataml2_to_hay_reference.R
# ============================================================================
.aml_stage("14_beataml_matching", "Match BeatAML2 to normal marrow states", local({
# ==============================================================================
# scripts/14_score_match_beataml2_to_hay_reference.R
# Score BeatAML2 glycosylation modules, match samples to Hay/HCA normal centroids,
# and compute AML-minus-matched-normal residuals.
#
# v4 patch:
#   - permits missing/non-finite BeatAML2 expression values during matching.
#   - removes only genes with too little finite information.
#   - median-imputes remaining missing values for stable Spearman correlation.
#   - writes diagnostics for matching-gene missingness.
#
# Outputs:
#   results/tables/BeatAML2_module_scores_combined_scale.tsv
#   results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv
#   results/tables/BeatAML2_matching_gene_diagnostics.tsv
#   results/tables/BeatAML2_matching_gene_missingness.tsv
#   results/tables/BeatAML2_glyco_residuals_long.tsv
#   results/tables/BeatAML2_glyco_residuals_wide.tsv
#   results/tables/BeatAML2_selected_glycogene_residuals_long.tsv
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")

expr_file <- "data/processed/beataml2_norm_exp_target_genes_matrix.rds"
normal_centroid_file <- "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds"
target_file <- "results/tables/BeatAML2_target_genes.tsv"

if (!file.exists(expr_file)) stop("Missing BeatAML2 target expression matrix. Run script 13 first.")
if (!file.exists(normal_centroid_file)) stop("Missing Hay/HCA normal centroid object.")
if (!file.exists(target_file)) stop("Missing target gene table. Run script 13 first.")

message_ts("Loading BeatAML2 target expression matrix.")
beat_expr <- readRDS(expr_file)
rownames(beat_expr) <- clean_gene_symbols(rownames(beat_expr))

message_ts("Loading normal Hay/HCA centroids.")
centroids <- readRDS(normal_centroid_file)
rownames(centroids) <- clean_gene_symbols(rownames(centroids))

modules <- load_glyco_modules()
glyco_genes <- unique(clean_gene_symbols(unlist(modules)))

target_dt <- data.table::fread(target_file)
target_dt[, gene := clean_gene_symbols(gene)]

common_all <- intersect(rownames(beat_expr), rownames(centroids))
common_non_glyco <- setdiff(common_all, glyco_genes)

matching_genes_from_role <- target_dt[grepl("normal_matching", role), gene]
matching_genes_from_role <- intersect(matching_genes_from_role, common_non_glyco)

if (length(matching_genes_from_role) >= 200) {
  matching_genes <- matching_genes_from_role
  matching_source <- "target_file_normal_matching_role"
} else {
  if (length(common_non_glyco) >= 200) {
    normal_var <- matrixStats::rowVars(as.matrix(centroids[common_non_glyco, , drop = FALSE]), na.rm = TRUE)
    names(normal_var) <- common_non_glyco
    matching_genes <- names(sort(normal_var, decreasing = TRUE))[seq_len(min(2000, length(normal_var)))]
    matching_source <- "fallback_common_non_glycogene_normal_variable"
  } else {
    matching_genes <- character()
    matching_source <- "none"
  }
}

diag <- data.table(
  n_beat_genes = nrow(beat_expr),
  n_beat_samples = ncol(beat_expr),
  n_centroid_genes = nrow(centroids),
  n_centroid_celltypes = ncol(centroids),
  n_common_all_genes = length(common_all),
  n_common_non_glyco_genes = length(common_non_glyco),
  n_matching_genes_from_role = length(matching_genes_from_role),
  n_matching_genes_final_initial = length(matching_genes),
  matching_source = matching_source,
  beat_gene_examples = paste(head(rownames(beat_expr), 20), collapse = " | "),
  centroid_gene_examples = paste(head(rownames(centroids), 20), collapse = " | "),
  common_gene_examples = paste(head(common_all, 20), collapse = " | ")
)

if (length(matching_genes) < 100) {
  safe_fwrite(diag, "results/tables/BeatAML2_matching_gene_diagnostics.tsv", sep = "\t")
  stop(
    "Too few matching genes found before finite filtering: ", length(matching_genes), ". ",
    "Check results/tables/BeatAML2_expression_orientation_diagnostics.tsv and ",
    "results/tables/BeatAML2_matching_gene_diagnostics.tsv."
  )
}

message_ts("Preparing matching matrices with ", length(matching_genes),
           " candidate non-glycogene genes [", matching_source, "].")

beat_match <- as.matrix(beat_expr[matching_genes, , drop = FALSE])
normal_match <- as.matrix(centroids[matching_genes, , drop = FALSE])

storage.mode(beat_match) <- "double"
storage.mode(normal_match) <- "double"

beat_match[!is.finite(beat_match)] <- NA_real_
normal_match[!is.finite(normal_match)] <- NA_real_

missing_dt <- data.table(
  gene = matching_genes,
  beat_finite_n = rowSums(is.finite(beat_match)),
  beat_total_n = ncol(beat_match),
  normal_finite_n = rowSums(is.finite(normal_match)),
  normal_total_n = ncol(normal_match),
  beat_missing_fraction = rowMeans(!is.finite(beat_match)),
  normal_missing_fraction = rowMeans(!is.finite(normal_match))
)

# Keep genes present in most BeatAML2 samples and at least most normal centroids.
keep_gene <- missing_dt$beat_finite_n >= max(20, floor(0.50 * ncol(beat_match))) &
  missing_dt$normal_finite_n >= max(5, floor(0.50 * ncol(normal_match)))

beat_match <- beat_match[keep_gene, , drop = FALSE]
normal_match <- normal_match[keep_gene, , drop = FALSE]
missing_dt[, retained_for_matching := keep_gene]

safe_fwrite(missing_dt, "results/tables/BeatAML2_matching_gene_missingness.tsv", sep = "\t")

diag[, n_matching_genes_after_missingness_filter := nrow(beat_match)]
diag[, median_beat_missing_fraction_retained := if (nrow(beat_match) > 0) median(rowMeans(!is.finite(beat_match)), na.rm = TRUE) else NA_real_]
diag[, median_normal_missing_fraction_retained := if (nrow(normal_match) > 0) median(rowMeans(!is.finite(normal_match)), na.rm = TRUE) else NA_real_]
safe_fwrite(diag, "results/tables/BeatAML2_matching_gene_diagnostics.tsv", sep = "\t")

if (nrow(beat_match) < 100) {
  stop(
    "Too few matching genes remain after missingness filtering: ", nrow(beat_match), ". ",
    "Inspect results/tables/BeatAML2_matching_gene_missingness.tsv. ",
    "If BeatAML2 expression has systematic missingness, lower the filter thresholds in script 14."
  )
}

# Median-impute within each gene separately in BeatAML2 and normal matrices.
# This is used only for matching correlations; module scoring below still uses the original values.
impute_row_median <- function(mat) {
  mat <- as.matrix(mat)
  for (i in seq_len(nrow(mat))) {
    bad <- !is.finite(mat[i, ])
    if (any(bad)) {
      med <- stats::median(mat[i, !bad], na.rm = TRUE)
      if (!is.finite(med)) med <- 0
      mat[i, bad] <- med
    }
  }
  mat
}

beat_match_imp <- impute_row_median(beat_match)
normal_match_imp <- impute_row_median(normal_match)

# Remove zero-variance genes across both matrices, because they cannot help Spearman matching.
combined_var <- matrixStats::rowVars(cbind(beat_match_imp, normal_match_imp), na.rm = TRUE)
var_keep <- is.finite(combined_var) & combined_var > 0
beat_match_imp <- beat_match_imp[var_keep, , drop = FALSE]
normal_match_imp <- normal_match_imp[var_keep, , drop = FALSE]

if (nrow(beat_match_imp) < 100) {
  stop("Too few matching genes remain after variance filtering: ", nrow(beat_match_imp))
}

message_ts("Matching BeatAML2 samples to Hay/HCA centroids using ", nrow(beat_match_imp),
           " finite/imputed non-glycogene genes.")

# Spearman correlation across genes. Matrices are genes x samples/celltypes.
cor_mat <- cor(beat_match_imp, normal_match_imp, method = "spearman", use = "pairwise.complete.obs")

best_idx <- max.col(cor_mat, ties.method = "first")
match_dt <- data.table(
  sample_id = rownames(cor_mat),
  matched_normal_cell_type = colnames(cor_mat)[best_idx],
  matched_normal_correlation = cor_mat[cbind(seq_len(nrow(cor_mat)), best_idx)]
)

second_best <- apply(cor_mat, 1, function(x) sort(x, decreasing = TRUE)[2])
match_dt[, second_best_correlation := as.numeric(second_best[sample_id])]
match_dt[, match_margin := matched_normal_correlation - second_best_correlation]

safe_fwrite(match_dt, "results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv", sep = "\t")

# Combined expression for module scoring.
common <- intersect(rownames(beat_expr), rownames(centroids))
combined <- cbind(
  beat_expr[common, , drop = FALSE],
  centroids[common, , drop = FALSE]
)

# Replace non-finite values gene-wise before module scoring to avoid NA propagation.
combined <- as.matrix(combined)
storage.mode(combined) <- "double"
combined[!is.finite(combined)] <- NA_real_
combined <- impute_row_median(combined)

message_ts("Scoring glycosylation modules on combined BeatAML2 + normal-centroid scale.")
combined_scores <- score_modules_from_expression(
  expr = combined,
  modules = modules,
  min_genes = 3,
  center_scale = TRUE,
  dataset_label = "combined_BeatAML2_Hay"
)

beat_samples <- colnames(beat_expr)
normal_samples <- colnames(centroids)

beat_scores <- combined_scores[sample_id %in% beat_samples]
beat_scores[, dataset := "BeatAML2"]

normal_scores <- combined_scores[sample_id %in% normal_samples]
normal_scores[, dataset := "Hay_HCA_normal_centroid"]
setnames(normal_scores, "sample_id", "matched_normal_cell_type")

safe_fwrite(beat_scores, "results/tables/BeatAML2_module_scores_combined_scale.tsv", sep = "\t")
safe_fwrite(normal_scores, "results/tables/BeatAML2_Hay_normal_module_scores_combined_scale.tsv", sep = "\t")

res <- merge(
  beat_scores[, .(sample_id, module, aml_score = score, n_genes_used)],
  match_dt,
  by = "sample_id",
  all.x = TRUE
)
res <- merge(
  res,
  normal_scores[, .(matched_normal_cell_type, module, matched_normal_score = score)],
  by = c("matched_normal_cell_type", "module"),
  all.x = TRUE
)
res[, glyco_residual := aml_score - matched_normal_score]

safe_fwrite(res, "results/tables/BeatAML2_glyco_residuals_long.tsv", sep = "\t")

res_wide <- data.table::dcast(
  res,
  sample_id + matched_normal_cell_type + matched_normal_correlation + match_margin ~ module,
  value.var = "glyco_residual"
)
safe_fwrite(res_wide, "results/tables/BeatAML2_glyco_residuals_wide.tsv", sep = "\t")

# Selected gene residuals on combined gene-level z-score scale.
sel <- selected_aml_glycogenes()
sel_present <- intersect(sel, rownames(combined))
if (length(sel_present) >= 2) {
  gene_z <- t(scale(t(as.matrix(combined[sel_present, , drop = FALSE]))))
  gene_z[is.na(gene_z)] <- 0

  beat_gene_z <- gene_z[, beat_samples, drop = FALSE]
  normal_gene_z <- gene_z[, normal_samples, drop = FALSE]

  gene_res <- rbindlist(lapply(beat_samples, function(sid) {
    mct <- match_dt[sample_id == sid, matched_normal_cell_type][1]
    data.table(
      sample_id = sid,
      matched_normal_cell_type = mct,
      gene = sel_present,
      aml_gene_z = as.numeric(beat_gene_z[sel_present, sid]),
      matched_normal_gene_z = as.numeric(normal_gene_z[sel_present, mct])
    )
  }))
  gene_res[, gene_residual := aml_gene_z - matched_normal_gene_z]
  safe_fwrite(gene_res, "results/tables/BeatAML2_selected_glycogene_residuals_long.tsv", sep = "\t")
}

message_ts("Saved BeatAML2 matched-normal residual outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 15_beataml_subtypes: Test BeatAML2 subtype associations
# Original component: 15_beataml2_subtype_glyco_associations.R
# ============================================================================
.aml_stage("15_beataml_subtypes", "Test BeatAML2 subtype associations", local({
# ==============================================================================
# scripts/15_beataml2_subtype_glyco_associations.R
# Attach BeatAML2 mutation/clinical metadata and test subtype-associated
# glycosylation residuals.
#
# v6 patch:
#   - Derives mutation flags directly from BeatAML2 clinical/summary columns:
#       FLT3-ITD, NPM1, RUNX1, ASXL1, TP53, CEBPA_Biallelic, variantSummary.
#   - Adds selected fusion/diagnostic subtype flags.
#   - Tests module residuals against mutation flags.
#   - Writes mutation and clinical-subtype association tables.
#
# Outputs:
#   results/tables/BeatAML2_metadata_merged.tsv
#   results/tables/BeatAML2_mutation_flag_counts.tsv
#   results/tables/BeatAML2_module_residual_vs_zero.tsv
#   results/tables/BeatAML2_module_residual_mutation_associations.tsv
#   results/tables/BeatAML2_module_residual_priority_group_medians.tsv
#   results/tables/BeatAML2_module_residual_priority_group_pairwise.tsv
#   results/tables/BeatAML2_module_residual_clinical_group_medians.tsv
#   results/tables/BeatAML2_module_residual_clinical_group_pairwise.tsv
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")

suppressPackageStartupMessages({
  library(data.table)
})

res_file <- "results/tables/BeatAML2_glyco_residuals_long.tsv"
if (!file.exists(res_file)) stop("Missing residual file. Run script 14 first.")

res <- data.table::fread(res_file)
sample_ids <- unique(res$sample_id)

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

is_positive_text <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[is.na(x)] <- ""
  x %in% c("positive", "pos", "yes", "y", "mutated", "mut", "present", "1", "true")
}

is_mutation_text <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[is.na(x)] <- ""
  !(x %in% c("", "na", "nan", "negative", "neg", "no", "n", "wt", "wildtype", "wild-type", "false", "0"))
}

has_token <- function(x, token) {
  x <- toupper(as.character(x))
  x[is.na(x)] <- ""
  grepl(paste0("(^|[^A-Z0-9])", token, "([^A-Z0-9]|$)"), x, perl = TRUE)
}

derive_beataml2_flags <- function(metadata) {
  metadata <- as.data.table(metadata)
  genes <- c(
    "NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2", "RUNX1", "TP53",
    "TET2", "ASXL1", "CEBPA", "NRAS", "KRAS", "KIT", "WT1"
  )

  for (g in genes) {
    metadata[, paste0("mut_", g) := FALSE]
  }

  # Direct curated clinical fields
  if ("FLT3-ITD" %in% names(metadata)) {
    metadata[, mut_FLT3 := mut_FLT3 | is_positive_text(`FLT3-ITD`)]
  }
  if ("NPM1" %in% names(metadata)) {
    metadata[, mut_NPM1 := mut_NPM1 | is_positive_text(NPM1)]
  }
  if ("CEBPA_Biallelic" %in% names(metadata)) {
    metadata[, mut_CEBPA := mut_CEBPA | tolower(as.character(CEBPA_Biallelic)) %in% c("mono", "bi", "biallelic", "monoallelic")]
  }

  # Gene-named columns that contain variant strings.
  for (g in genes) {
    if (g %in% names(metadata) && !(g %in% c("NPM1"))) {
      vals <- metadata[[g]]
      metadata[, paste0("mut_", g) := get(paste0("mut_", g)) | is_mutation_text(vals)]
    }
  }

  # variantSummary is rich and should be parsed for all genes.
  if ("variantSummary" %in% names(metadata)) {
    for (g in genes) {
      metadata[, paste0("mut_", g) := get(paste0("mut_", g)) | has_token(variantSummary, g)]
    }
  }

  # Diagnostic labels for selected entities. Avoid RUNX1 because RUNX1-RUNX1T1
  # is a fusion category, not a RUNX1 point mutation.
  dx_cols <- intersect(c("specificDxAtInclusion", "specificDxAtAcquisition", "dxAtInclusion", "dxAtSpecimenAcquisition"), names(metadata))
  if (length(dx_cols) > 0) {
    dx_text <- apply(metadata[, ..dx_cols], 1, function(v) paste(v, collapse = " | "))
    metadata[, mut_NPM1 := mut_NPM1 | grepl("mutated NPM1", dx_text, ignore.case = TRUE)]
    metadata[, mut_CEBPA := mut_CEBPA | grepl("mutated CEBPA", dx_text, ignore.case = TRUE)]
  }

  # Fusion/diagnostic subtype flags.
  fusion_cols <- intersect(c("consensusAMLFusions", "specificDxAtInclusion", "specificDxAtAcquisition", "variantSummary"), names(metadata))
  fusion_text <- if (length(fusion_cols) > 0) {
    apply(metadata[, ..fusion_cols], 1, function(v) paste(v, collapse = " | "))
  } else {
    rep("", nrow(metadata))
  }

  metadata[, fusion_PML_RARA := grepl("PML.?RARA|t\\(15;17\\)", fusion_text, ignore.case = TRUE)]
  metadata[, fusion_CBFB_MYH11 := grepl("CBFB.?MYH11|inv\\(16\\)|t\\(16;16\\)", fusion_text, ignore.case = TRUE)]
  metadata[, fusion_RUNX1_RUNX1T1 := grepl("RUNX1.?RUNX1T1|t\\(8;21\\)", fusion_text, ignore.case = TRUE)]
  metadata[, fusion_KMT2A := grepl("KMT2A|MLL|t\\(9;11\\)", fusion_text, ignore.case = TRUE)]
  metadata[, fusion_DEK_NUP214 := grepl("DEK.?NUP214|t\\(6;9\\)", fusion_text, ignore.case = TRUE)]
  metadata[, fusion_MECOM_EVI1 := grepl("MECOM|EVI1|inv\\(3\\)|t\\(3;3\\)", fusion_text, ignore.case = TRUE)]

  # Simplified ELN group.
  if ("ELN2017" %in% names(metadata)) {
    metadata[, ELN2017_simple := fifelse(
      grepl("favorable", ELN2017, ignore.case = TRUE), "ELN_favorable",
      fifelse(grepl("adverse", ELN2017, ignore.case = TRUE), "ELN_adverse",
              fifelse(grepl("intermediate", ELN2017, ignore.case = TRUE), "ELN_intermediate", "ELN_other_or_missing"))
    )]
  } else {
    metadata[, ELN2017_simple := "ELN_missing"]
  }

  # Simplified diagnostic category.
  dx_source <- if ("specificDxAtAcquisition" %in% names(metadata)) {
    metadata$specificDxAtAcquisition
  } else if ("specificDxAtInclusion" %in% names(metadata)) {
    metadata$specificDxAtInclusion
  } else {
    rep(NA_character_, nrow(metadata))
  }
  dx_lower <- tolower(as.character(dx_source))
  # Diagnostic group assignment. Use fcase instead of deeply nested fifelse,
  # which is easier to read and avoids parenthesis errors.
  metadata[, dx_group := data.table::fcase(
    grepl("mutated NPM1", dx_lower), "Dx_NPM1",
    grepl("myelodysplasia-related", dx_lower), "Dx_MRC",
    grepl("therapy-related", dx_lower), "Dx_therapy_related",
    grepl("inv\\(16\\)|cbfb", dx_lower), "Dx_CBFB_MYH11",
    grepl("t\\(8;21\\)|runx1-runx1t1", dx_lower), "Dx_RUNX1_RUNX1T1",
    grepl("monoblastic|monocytic|myelomonocytic", dx_lower), "Dx_monocytic_myelomonocytic",
    grepl("promyelocytic|pml-rara|t\\(15;17\\)", dx_lower), "Dx_APL_PML_RARA",
    grepl("mutated cebpa", dx_lower), "Dx_CEBPA",
    grepl("minimal differentiation", dx_lower), "Dx_minimal_differentiation",
    grepl("without maturation", dx_lower), "Dx_without_maturation",
    grepl("with maturation", dx_lower), "Dx_with_maturation",
    default = "Dx_other_or_missing"
  )]

  # Priority mutation group. This determines mutually exclusive group heatmap.
  metadata[, mutation_priority_group := priority_mutation_group(metadata)]
  metadata
}

test_binary_associations <- function(res, flag_cols, min_mut = 10, min_wt = 20, prefix_strip = "^mut_") {
  schema <- data.table(
    group = character(),
    group_col = character(),
    module = character(),
    n_positive = integer(),
    n_negative = integer(),
    median_positive = numeric(),
    median_negative = numeric(),
    delta_median = numeric(),
    p_value = numeric(),
    fdr = numeric()
  )

  usable <- flag_cols[vapply(flag_cols, function(cc) {
    vals <- unique(na.omit(as.logical(res[[cc]])))
    length(vals) > 1
  }, logical(1))]

  if (length(usable) == 0) return(schema)

  out <- rbindlist(lapply(usable, function(flag_col) {
    rbindlist(lapply(unique(res$module), function(mod) {
      dt <- res[module == mod]
      flag <- as.logical(dt[[flag_col]])
      x <- dt[flag %in% TRUE, glyco_residual]
      y <- dt[flag %in% FALSE, glyco_residual]
      data.table(
        group = sub(prefix_strip, "", flag_col),
        group_col = flag_col,
        module = mod,
        n_positive = sum(flag %in% TRUE, na.rm = TRUE),
        n_negative = sum(flag %in% FALSE, na.rm = TRUE),
        median_positive = median(x, na.rm = TRUE),
        median_negative = median(y, na.rm = TRUE),
        delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
        p_value = safe_wilcox(x, y)
      )
    }))
  }), use.names = TRUE, fill = TRUE)

  out[n_positive < min_mut | n_negative < min_wt, p_value := NA_real_]
  out[, fdr := p.adjust(p_value, method = "BH")]
  out[order(fdr, -abs(delta_median))]
}

test_categorical_group <- function(res, group_col, min_group_n = 10) {
  if (!group_col %in% names(res)) return(list(medians = data.table(), pairwise = data.table()))

  dt <- copy(res)
  dt <- dt[!is.na(get(group_col)) & get(group_col) != ""]
  if (nrow(dt) == 0) return(list(medians = data.table(), pairwise = data.table()))

  med <- dt[
    ,
    .(
      n = .N,
      n_samples = uniqueN(sample_id),
      median_residual = median(glyco_residual, na.rm = TRUE),
      mean_residual = mean(glyco_residual, na.rm = TRUE)
    ),
    by = c(group_col, "module")
  ]
  setnames(med, group_col, "group")

  groups <- med[, .(n_samples = max(n_samples)), by = group][n_samples >= min_group_n, group]
  groups <- sort(unique(groups))
  pairs <- if (length(groups) >= 2) combn(groups, 2, simplify = FALSE) else list()

  schema_pair <- data.table(
    grouping = character(),
    module = character(),
    group1 = character(),
    group2 = character(),
    n1 = integer(),
    n2 = integer(),
    median1 = numeric(),
    median2 = numeric(),
    delta_median = numeric(),
    p_value = numeric(),
    fdr = numeric()
  )

  if (length(pairs) == 0) {
    pair <- schema_pair
  } else {
    pair <- rbindlist(lapply(unique(dt$module), function(mod) {
      dm <- dt[module == mod]
      rbindlist(lapply(pairs, function(pp) {
        x <- dm[get(group_col) == pp[1], glyco_residual]
        y <- dm[get(group_col) == pp[2], glyco_residual]
        data.table(
          grouping = group_col,
          module = mod,
          group1 = pp[1],
          group2 = pp[2],
          n1 = length(x),
          n2 = length(y),
          median1 = median(x, na.rm = TRUE),
          median2 = median(y, na.rm = TRUE),
          delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
          p_value = safe_wilcox(x, y)
        )
      }))
    }), use.names = TRUE, fill = TRUE)
    pair[n1 < min_group_n | n2 < min_group_n, p_value := NA_real_]
    pair[, fdr := p.adjust(p_value, method = "BH")]
    pair <- pair[order(fdr, -abs(delta_median))]
  }

  med[, grouping := group_col]
  list(medians = med, pairwise = pair)
}

# ------------------------------------------------------------------------------
# Load BeatAML2 metadata files
# ------------------------------------------------------------------------------

clinical_file <- "data/raw/beataml2/beataml_wv1to4_clinical.xlsx"
mapping_file <- "data/raw/beataml2/beataml_waves1to4_sample_mapping.xlsx"

metadata <- data.table(sample_id = sample_ids)

if (file.exists(mapping_file) && !is_lfs_pointer(mapping_file)) {
  mapping <- read_all_sheets_xlsx(mapping_file)
  sample_col <- find_overlap_column(mapping, sample_ids, min_overlap = 5)
  if (!is.na(sample_col)) {
    setnames(mapping, sample_col, "sample_id")
    metadata <- merge(metadata, unique(mapping), by = "sample_id", all.x = TRUE)
    message_ts("Merged sample mapping using column: ", sample_col)
  } else {
    warning("No overlap column found in sample mapping file.")
  }
}

if (file.exists(clinical_file) && !is_lfs_pointer(clinical_file)) {
  clinical <- read_all_sheets_xlsx(clinical_file)
  sample_col <- find_overlap_column(clinical, sample_ids, min_overlap = 5)
  if (!is.na(sample_col)) {
    setnames(clinical, sample_col, "sample_id")
    metadata <- merge(metadata, unique(clinical), by = "sample_id", all.x = TRUE)
    message_ts("Merged clinical metadata using column: ", sample_col)
  } else {
    warning("No overlap column found in clinical file.")
  }
}

metadata <- derive_beataml2_flags(metadata)
safe_fwrite(metadata, "results/tables/BeatAML2_metadata_merged.tsv", sep = "\t")

mutation_cols <- grep("^mut_", colnames(metadata), value = TRUE)
mut_counts <- data.table(
  mutation_col = mutation_cols,
  n_mutated = vapply(mutation_cols, function(cc) sum(as.logical(metadata[[cc]]) %in% TRUE, na.rm = TRUE), integer(1)),
  n_total = nrow(metadata)
)
safe_fwrite(mut_counts, "results/tables/BeatAML2_mutation_flag_counts.tsv", sep = "\t")

fusion_cols <- grep("^fusion_", colnames(metadata), value = TRUE)
fusion_counts <- data.table(
  fusion_col = fusion_cols,
  n_positive = vapply(fusion_cols, function(cc) sum(as.logical(metadata[[cc]]) %in% TRUE, na.rm = TRUE), integer(1)),
  n_total = nrow(metadata)
)
safe_fwrite(fusion_counts, "results/tables/BeatAML2_fusion_flag_counts.tsv", sep = "\t")

# Attach metadata to residual table.
res <- merge(res, metadata, by = "sample_id", all.x = TRUE)

# ------------------------------------------------------------------------------
# AML vs matched-normal residuals.
# ------------------------------------------------------------------------------

vs_zero <- res[
  ,
  .(
    n = sum(is.finite(glyco_residual)),
    median_residual = median(glyco_residual, na.rm = TRUE),
    mean_residual = mean(glyco_residual, na.rm = TRUE),
    sd_residual = sd(glyco_residual, na.rm = TRUE),
    p_value = safe_wilcox(glyco_residual, mu = 0)
  ),
  by = module
]
vs_zero[, fdr := p.adjust(p_value, method = "BH")]
vs_zero <- vs_zero[order(fdr, -abs(median_residual))]
safe_fwrite(vs_zero, "results/tables/BeatAML2_module_residual_vs_zero.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Mutation and fusion associations.
# ------------------------------------------------------------------------------

message_ts("Testing BeatAML2 mutation associations for ", length(mutation_cols), " mutation flags.")
mutation_assoc <- test_binary_associations(
  res,
  flag_cols = mutation_cols,
  min_mut = 10,
  min_wt = 20,
  prefix_strip = "^mut_"
)
setnames(
  mutation_assoc,
  old = c("group", "group_col", "n_positive", "n_negative", "median_positive", "median_negative"),
  new = c("mutation", "mutation_col", "n_mut", "n_wt", "median_mut", "median_wt")
)
safe_fwrite(mutation_assoc, "results/tables/BeatAML2_module_residual_mutation_associations.tsv", sep = "\t")

message_ts("Testing BeatAML2 fusion/diagnostic associations for ", length(fusion_cols), " fusion flags.")
fusion_assoc <- test_binary_associations(
  res,
  flag_cols = fusion_cols,
  min_mut = 10,
  min_wt = 20,
  prefix_strip = "^fusion_"
)
safe_fwrite(fusion_assoc, "results/tables/BeatAML2_module_residual_fusion_associations.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Priority mutation group medians and pairwise tests.
# ------------------------------------------------------------------------------

group_medians <- res[
  ,
  .(
    n = .N,
    n_samples = uniqueN(sample_id),
    median_residual = median(glyco_residual, na.rm = TRUE),
    mean_residual = mean(glyco_residual, na.rm = TRUE)
  ),
  by = .(mutation_priority_group, module)
][order(module, mutation_priority_group)]
safe_fwrite(group_medians, "results/tables/BeatAML2_module_residual_priority_group_medians.tsv", sep = "\t")

priority_pair <- test_categorical_group(res, "mutation_priority_group", min_group_n = 10)$pairwise
safe_fwrite(priority_pair, "results/tables/BeatAML2_module_residual_priority_group_pairwise.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Clinical subtype groupings.
# ------------------------------------------------------------------------------

clinical_groupings <- c("ELN2017_simple", "dx_group", "matched_normal_cell_type")
clinical_medians <- list()
clinical_pairwise <- list()

for (gc in clinical_groupings) {
  if (!gc %in% names(res)) next
  tmp <- test_categorical_group(res, gc, min_group_n = 10)
  if (nrow(tmp$medians) > 0) {
    clinical_medians[[gc]] <- tmp$medians
  }
  if (nrow(tmp$pairwise) > 0) {
    clinical_pairwise[[gc]] <- tmp$pairwise
  }
}

clinical_medians <- rbindlist(clinical_medians, use.names = TRUE, fill = TRUE)
clinical_pairwise <- rbindlist(clinical_pairwise, use.names = TRUE, fill = TRUE)

safe_fwrite(clinical_medians, "results/tables/BeatAML2_module_residual_clinical_group_medians.tsv", sep = "\t")
safe_fwrite(clinical_pairwise, "results/tables/BeatAML2_module_residual_clinical_group_pairwise.tsv", sep = "\t")

message_ts("Saved BeatAML2 subtype association outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 16_beataml_figures: Generate BeatAML2 figures
# Original component: 16_figures_beataml2_memory_efficient.R
# ============================================================================
.aml_stage("16_beataml_figures", "Generate BeatAML2 figures", local({
# ==============================================================================
# scripts/16_figures_beataml2_memory_efficient.R
# Generate memory-light BeatAML2 residual figures from already summarized tables.
#
# Outputs:
#   results/figures/Fig9_BeatAML2_nearest_normal_counterpart_distribution.pdf/png
#   results/figures/Fig10_BeatAML2_residual_module_heatmap_by_mutation_group.pdf/png
#   results/figures/Fig11_BeatAML2_top_mutation_association_boxplots.pdf/png
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/figures")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

match_file <- "results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv"
res_file <- "results/tables/BeatAML2_glyco_residuals_long.tsv"
metadata_file <- "results/tables/BeatAML2_metadata_merged.tsv"
assoc_file <- "results/tables/BeatAML2_module_residual_mutation_associations.tsv"
group_file <- "results/tables/BeatAML2_module_residual_priority_group_medians.tsv"

if (!file.exists(match_file)) stop("Missing match file. Run script 14.")
if (!file.exists(res_file)) stop("Missing residual file. Run script 14.")

match_dt <- fread(match_file)
res <- fread(res_file)

if (file.exists(metadata_file)) {
  metadata <- fread(metadata_file)
  res <- merge(res, metadata, by = "sample_id", all.x = TRUE)
  match_dt <- merge(match_dt, metadata, by = "sample_id", all.x = TRUE)
}

if (!"mutation_priority_group" %in% colnames(res)) {
  res[, mutation_priority_group := "Unannotated"]
}
if (!"mutation_priority_group" %in% colnames(match_dt)) {
  match_dt[, mutation_priority_group := "Unannotated"]
}

# Figure 9: nearest normal counterpart distribution.
p9 <- ggplot(match_dt, aes(x = matched_normal_cell_type)) +
  geom_bar() +
  coord_flip() +
  labs(
    x = "Matched normal Hay/HCA cell type",
    y = "BeatAML2 sample count",
    title = "Nearest normal Hay/HCA counterpart for BeatAML2 AML specimens"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/figures/Fig9_BeatAML2_nearest_normal_counterpart_distribution.pdf", p9, width = 8, height = 6, useDingbats = FALSE)
ggsave("results/figures/Fig9_BeatAML2_nearest_normal_counterpart_distribution.png", p9, width = 8, height = 6, dpi = 300)

# Figure 10: group median heatmap.
if (file.exists(group_file)) {
  gm <- fread(group_file)
  module_order <- c(
    "SIALYLATION_GLOBAL",
    "FUCOSYLATION_GLOBAL",
    "SELECTIN_LIGAND_SLEX_AXIS",
    "MUCIN_TYPE_O_GLYCAN_INITIATION_EXTENSION",
    "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING",
    "GLYCO_IMMUNE_SURFACE_SCAFFOLDS",
    "GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS",
    "GAG_HEPARAN_SULFATE_AXIS",
    "GAG_CHONDROITIN_DERMATAN_AXIS",
    "NUCLEOTIDE_SUGAR_SYNTHESIS_TRANSPORT",
    "O_GLCNAC_AND_HEXOSAMINE_AXIS",
    "LYSOSOMAL_GLYCAN_DEGRADATION",
    "LYSOSOMAL_GLYCAN_DEGRADATION"
  )
  module_order <- unique(c(intersect(module_order, unique(gm$module)), setdiff(unique(gm$module), module_order)))
  group_order <- gm[, .(n_samples = max(n_samples, na.rm = TRUE)), by = mutation_priority_group][order(-n_samples), mutation_priority_group]

  gm[, module := factor(module, levels = rev(module_order))]
  gm[, mutation_priority_group := factor(mutation_priority_group, levels = group_order)]

  p10 <- ggplot(gm, aes(x = mutation_priority_group, y = module, fill = median_residual)) +
    geom_tile(color = "grey85", linewidth = 0.2) +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C7342D", midpoint = 0, name = "Median\nresidual") +
    labs(
      x = "BeatAML2 mutation group",
      y = NULL,
      title = "BeatAML2 subtype-associated glycosylation residual patterns"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig10_BeatAML2_residual_module_heatmap_by_mutation_group.pdf", p10, width = 9, height = 5.5, useDingbats = FALSE)
  ggsave("results/figures/Fig10_BeatAML2_residual_module_heatmap_by_mutation_group.png", p10, width = 9, height = 5.5, dpi = 300)
}

# Figure 11: top mutation association boxplots.
if (file.exists(assoc_file)) {
  assoc <- fread(assoc_file)
  top <- assoc[is.finite(fdr) & n_mut >= 10 & n_wt >= 20][order(fdr, -abs(delta_median))]
  if (nrow(top) == 0) {
    top <- assoc[is.finite(p_value) & n_mut >= 10 & n_wt >= 20][order(p_value, -abs(delta_median))]
  }
  top <- head(top, 6)

  if (nrow(top) > 0) {
    box_dt <- rbindlist(lapply(seq_len(nrow(top)), function(i) {
      mut_col <- top$mutation_col[i]
      mod <- top$module[i]
      dt <- res[module == mod]
      if (!mut_col %in% colnames(dt)) return(NULL)
      dt[, comparison := paste0(top$mutation[i], ": ", mod)]
      dt[, mutation_status := ifelse(as.logical(get(mut_col)) %in% TRUE, "Mutated", "Wild-type")]
      dt
    }), use.names = TRUE, fill = TRUE)

    if (nrow(box_dt) > 0) {
      box_dt[, comparison := factor(comparison, levels = unique(comparison))]

      p11 <- ggplot(box_dt, aes(x = mutation_status, y = glyco_residual)) +
        geom_boxplot(outlier.shape = NA) +
        geom_jitter(width = 0.15, alpha = 0.45, size = 0.8) +
        facet_wrap(~ comparison, scales = "free_y", ncol = 3) +
        labs(
          x = NULL,
          y = "BeatAML2 AML - matched normal glycosylation residual",
          title = "Top BeatAML2 mutation-associated glycosylation residuals"
        ) +
        theme_minimal(base_size = 10) +
        theme(
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(face = "bold", hjust = 0.5)
        )

      ggsave("results/figures/Fig11_BeatAML2_top_mutation_association_boxplots.pdf", p11, width = 11, height = 7, useDingbats = FALSE)
      ggsave("results/figures/Fig11_BeatAML2_top_mutation_association_boxplots.png", p11, width = 11, height = 7, dpi = 300)
    }
  } else {
    warning("No usable mutation associations found for boxplots.")
  }
}

message_ts("Saved BeatAML2 figures.")
message_ts("Done.")
}))

# ============================================================================
# Stage 17_multivariable: Fit multivariable glycosylation models
# Original component: 17_beataml2_multivariable_glyco_models.R
# ============================================================================
.aml_stage("17_multivariable", "Fit multivariable glycosylation models", local({
# ==============================================================================
# scripts/17_beataml2_multivariable_glyco_models.R
# Multivariable BeatAML2 mutation/subtype models for AML-minus-normal
# glycosylation residuals.
#
# Purpose:
#   Convert univariable mutation/fusion associations into independent
#   glycosylation-subtype effects.
#
# Inputs:
#   results/tables/BeatAML2_glyco_residuals_long.tsv
#   results/tables/BeatAML2_metadata_merged.tsv
#   results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv
#
# Outputs:
#   results/tables/BeatAML2_module_residual_multivariable_mutation_models.tsv
#   results/tables/BeatAML2_module_residual_multivariable_fusion_models.tsv
#   results/tables/BeatAML2_module_residual_multivariable_clinical_models.tsv
#   results/tables/BeatAML2_module_residual_multivariable_model_qc.tsv
#   results/figures/Fig12_BeatAML2_multivariable_mutation_module_heatmap.pdf/png
#   results/figures/Fig13_BeatAML2_multivariable_fusion_module_heatmap.pdf/png
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")
safe_mkdir("results/figures")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

min_positive <- 10
min_negative <- 20

core_mutation_order <- c(
  "mut_NPM1", "mut_FLT3", "mut_DNMT3A", "mut_IDH1", "mut_IDH2",
  "mut_RUNX1", "mut_TP53", "mut_TET2", "mut_ASXL1", "mut_CEBPA",
  "mut_NRAS", "mut_KRAS", "mut_KIT", "mut_WT1"
)

core_fusion_order <- c(
  "fusion_PML_RARA",
  "fusion_CBFB_MYH11",
  "fusion_RUNX1_RUNX1T1",
  "fusion_KMT2A",
  "fusion_MECOM_EVI1",
  "fusion_DEK_NUP214"
)

preferred_module_order <- c(
  "SIALYLATION_GLOBAL",
  "FUCOSYLATION_GLOBAL",
  "SELECTIN_LIGAND_SLEX_AXIS",
  "MUCIN_TYPE_O_GLYCAN_INITIATION_EXTENSION",
  "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING",
  "N_GLYCAN_ER_DOLICHOL_ASSEMBLY",
  "NUCLEOTIDE_SUGAR_SYNTHESIS_TRANSPORT",
  "GLYCO_IMMUNE_SURFACE_SCAFFOLDS",
  "GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS",
  "GAG_HEPARAN_SULFATE_AXIS",
  "GAG_CHONDROITIN_DERMATAN_AXIS",
  "HYALURONAN_AXIS",
  "O_GLCNAC_AND_HEXOSAMINE_AXIS",
  "LYSOSOMAL_GLYCAN_DEGRADATION"
)

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

clean_term_name <- function(x) {
  x <- sub("^factor\\((.*)\\)", "\\1", x)
  x <- sub("^as\\.factor\\((.*)\\)", "\\1", x)
  x
}

fit_lm_extract_terms <- function(dt, module_name, predictors, covariates = character(),
                                 model_label = "model") {
  needed <- unique(c("sample_id", "glyco_residual", predictors, covariates))
  needed <- intersect(needed, names(dt))
  d <- copy(dt[, ..needed])
  d <- d[is.finite(glyco_residual)]

  if (nrow(d) < 50) return(NULL)

  # Drop predictors with insufficient support or no variance.
  kept_predictors <- predictors[predictors %in% names(d)]
  kept_predictors <- kept_predictors[vapply(kept_predictors, function(cc) {
    x <- d[[cc]]
    if (is.logical(x)) {
      n_pos <- sum(x %in% TRUE, na.rm = TRUE)
      n_neg <- sum(x %in% FALSE, na.rm = TRUE)
      return(n_pos >= min_positive && n_neg >= min_negative)
    }
    if (is.numeric(x)) {
      return(length(unique(na.omit(x))) > 2)
    }
    length(unique(na.omit(as.character(x)))) > 1
  }, logical(1))]

  kept_covariates <- covariates[covariates %in% names(d)]
  kept_covariates <- kept_covariates[vapply(kept_covariates, function(cc) {
    x <- d[[cc]]
    if (is.numeric(x)) return(length(unique(na.omit(x))) > 2)
    length(unique(na.omit(as.character(x)))) > 1
  }, logical(1))]

  if (length(kept_predictors) == 0) return(NULL)

  # Convert logical predictors to numeric 0/1 for clean coefficients.
  for (cc in kept_predictors) {
    if (is.logical(d[[cc]])) d[[cc]] <- as.integer(d[[cc]] %in% TRUE)
  }

  # Encode categorical covariates as factors.
  for (cc in kept_covariates) {
    if (!is.numeric(d[[cc]])) d[[cc]] <- factor(as.character(d[[cc]]))
  }

  rhs <- c(kept_predictors, kept_covariates)
  form <- as.formula(paste("glyco_residual ~", paste(rhs, collapse = " + ")))

  fit <- tryCatch(lm(form, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  sm <- summary(fit)
  co <- as.data.table(sm$coefficients, keep.rownames = "term")
  setnames(co, c("term", "estimate", "std_error", "t_value", "p_value"))

  co <- co[term %in% kept_predictors]
  if (nrow(co) == 0) return(NULL)

  co[, module := module_name]
  co[, model := model_label]
  co[, n_samples := nobs(fit)]
  co[, r_squared := sm$r.squared]
  co[, adj_r_squared := sm$adj.r.squared]

  # Add positive/negative counts for binary predictors.
  counts <- rbindlist(lapply(kept_predictors, function(cc) {
    x <- d[[cc]]
    if (all(x %in% c(0, 1, NA), na.rm = TRUE)) {
      data.table(
        term = cc,
        n_positive = sum(x == 1, na.rm = TRUE),
        n_negative = sum(x == 0, na.rm = TRUE)
      )
    } else {
      data.table(term = cc, n_positive = NA_integer_, n_negative = NA_integer_)
    }
  }), use.names = TRUE, fill = TRUE)

  co <- merge(co, counts, by = "term", all.x = TRUE)
  co[]
}

plot_coefficient_heatmap <- function(dt, term_col, value_col, fdr_col, title, outfile_base) {
  if (nrow(dt) == 0) {
    warning("No rows for heatmap: ", outfile_base)
    return(invisible(NULL))
  }

  pdt <- copy(dt)
  pdt[, module := factor(module, levels = rev(c(intersect(preferred_module_order, unique(module)), setdiff(unique(module), preferred_module_order))))]
  term_order <- pdt[, .(max_abs = max(abs(get(value_col)), na.rm = TRUE)), by = term][order(-max_abs), term]
  pdt[, term := factor(term, levels = term_order)]
  pdt[, sig_label := fifelse(is.finite(get(fdr_col)) & get(fdr_col) < 0.001, "***",
                     fifelse(is.finite(get(fdr_col)) & get(fdr_col) < 0.01, "**",
                     fifelse(is.finite(get(fdr_col)) & get(fdr_col) < 0.05, "*", "")))]

  p <- ggplot(pdt, aes(x = term, y = module, fill = get(value_col))) +
    geom_tile(color = "grey85", linewidth = 0.2) +
    geom_text(aes(label = sig_label), size = 3) +
    scale_fill_gradient2(
      low = "#3B6FB6",
      mid = "white",
      high = "#C7342D",
      midpoint = 0,
      name = "Adjusted\ncoefficient"
    ) +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave(paste0(outfile_base, ".pdf"), p, width = 11, height = 6, useDingbats = FALSE)
  ggsave(paste0(outfile_base, ".png"), p, width = 11, height = 6, dpi = 300)
  invisible(p)
}

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------

res_file <- "results/tables/BeatAML2_glyco_residuals_long.tsv"
meta_file <- "results/tables/BeatAML2_metadata_merged.tsv"
match_file <- "results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv"

if (!file.exists(res_file)) stop("Missing: ", res_file)
if (!file.exists(meta_file)) stop("Missing: ", meta_file, ". Run script 15 first.")
if (!file.exists(match_file)) stop("Missing: ", match_file)

res <- fread(res_file)
meta <- fread(meta_file)
match_dt <- fread(match_file)

# Avoid duplicated match columns if present.
match_keep <- intersect(c("sample_id", "matched_normal_cell_type", "matched_normal_correlation", "match_margin"), names(match_dt))
match_dt <- unique(match_dt[, ..match_keep])

# Merge metadata and match diagnostics into residual table.
res <- merge(res, meta, by = "sample_id", all.x = TRUE, suffixes = c("", ".meta"))
res <- merge(res, match_dt, by = "sample_id", all.x = TRUE, suffixes = c("", ".match"))

# Repair possible duplicate columns after merge.
if (!"matched_normal_cell_type" %in% names(res) && "matched_normal_cell_type.match" %in% names(res)) {
  setnames(res, "matched_normal_cell_type.match", "matched_normal_cell_type")
}
if (!"matched_normal_correlation" %in% names(res) && "matched_normal_correlation.match" %in% names(res)) {
  setnames(res, "matched_normal_correlation.match", "matched_normal_correlation")
}
if (!"match_margin" %in% names(res) && "match_margin.match" %in% names(res)) {
  setnames(res, "match_margin.match", "match_margin")
}

# ------------------------------------------------------------------------------
# Model 1: independent mutation effects adjusted for normal counterpart.
# ------------------------------------------------------------------------------

mutation_cols <- intersect(core_mutation_order, names(res))
mutation_cols <- mutation_cols[vapply(mutation_cols, function(cc) {
  n_pos <- sum(as.logical(res[[cc]]) %in% TRUE, na.rm = TRUE)
  n_neg <- sum(as.logical(res[[cc]]) %in% FALSE, na.rm = TRUE)
  n_pos >= min_positive && n_neg >= min_negative
}, logical(1))]

covars_base <- intersect(c("matched_normal_cell_type", "matched_normal_correlation", "match_margin"), names(res))

message_ts("Fitting multivariable mutation models with predictors: ", paste(mutation_cols, collapse = ", "))
message_ts("Base covariates: ", paste(covars_base, collapse = ", "))

mut_models <- rbindlist(lapply(unique(res$module), function(mod) {
  dtm <- res[module == mod]
  fit_lm_extract_terms(
    dt = dtm,
    module_name = mod,
    predictors = mutation_cols,
    covariates = covars_base,
    model_label = "mutation_adjusted_for_normal_counterpart"
  )
}), use.names = TRUE, fill = TRUE)

if (nrow(mut_models) > 0) {
  mut_models[, fdr := p.adjust(p_value, method = "BH")]
  mut_models[, term_clean := sub("^mut_", "", term)]
  setcolorder(mut_models, c(
    "model", "module", "term", "term_clean", "estimate", "std_error",
    "t_value", "p_value", "fdr", "n_positive", "n_negative",
    "n_samples", "r_squared", "adj_r_squared"
  ))
  mut_models <- mut_models[order(fdr, -abs(estimate))]
}

safe_fwrite(mut_models, "results/tables/BeatAML2_module_residual_multivariable_mutation_models.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Model 2: independent fusion effects adjusted for normal counterpart.
# ------------------------------------------------------------------------------

fusion_cols <- intersect(core_fusion_order, names(res))
fusion_cols <- fusion_cols[vapply(fusion_cols, function(cc) {
  n_pos <- sum(as.logical(res[[cc]]) %in% TRUE, na.rm = TRUE)
  n_neg <- sum(as.logical(res[[cc]]) %in% FALSE, na.rm = TRUE)
  n_pos >= min_positive && n_neg >= min_negative
}, logical(1))]

message_ts("Fitting multivariable fusion models with predictors: ", paste(fusion_cols, collapse = ", "))

fusion_models <- rbindlist(lapply(unique(res$module), function(mod) {
  dtm <- res[module == mod]
  fit_lm_extract_terms(
    dt = dtm,
    module_name = mod,
    predictors = fusion_cols,
    covariates = covars_base,
    model_label = "fusion_adjusted_for_normal_counterpart"
  )
}), use.names = TRUE, fill = TRUE)

if (nrow(fusion_models) > 0) {
  fusion_models[, fdr := p.adjust(p_value, method = "BH")]
  fusion_models[, term_clean := sub("^fusion_", "", term)]
  setcolorder(fusion_models, c(
    "model", "module", "term", "term_clean", "estimate", "std_error",
    "t_value", "p_value", "fdr", "n_positive", "n_negative",
    "n_samples", "r_squared", "adj_r_squared"
  ))
  fusion_models <- fusion_models[order(fdr, -abs(estimate))]
}

safe_fwrite(fusion_models, "results/tables/BeatAML2_module_residual_multivariable_fusion_models.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Model 3: combined compact model for robust top predictors.
# Avoids including too many rare features together.
# ------------------------------------------------------------------------------

combined_predictors <- intersect(
  c("mut_NPM1", "mut_FLT3", "mut_DNMT3A", "mut_RUNX1", "mut_TP53",
    "mut_IDH1", "mut_IDH2", "mut_ASXL1", "mut_CEBPA",
    "fusion_CBFB_MYH11", "fusion_KMT2A", "fusion_PML_RARA", "fusion_RUNX1_RUNX1T1"),
  names(res)
)

combined_predictors <- combined_predictors[vapply(combined_predictors, function(cc) {
  n_pos <- sum(as.logical(res[[cc]]) %in% TRUE, na.rm = TRUE)
  n_neg <- sum(as.logical(res[[cc]]) %in% FALSE, na.rm = TRUE)
  n_pos >= min_positive && n_neg >= min_negative
}, logical(1))]

message_ts("Fitting compact combined mutation/fusion models with predictors: ", paste(combined_predictors, collapse = ", "))

combined_models <- rbindlist(lapply(unique(res$module), function(mod) {
  dtm <- res[module == mod]
  fit_lm_extract_terms(
    dt = dtm,
    module_name = mod,
    predictors = combined_predictors,
    covariates = covars_base,
    model_label = "compact_mutation_fusion_adjusted"
  )
}), use.names = TRUE, fill = TRUE)

if (nrow(combined_models) > 0) {
  combined_models[, fdr := p.adjust(p_value, method = "BH")]
  combined_models[, term_clean := sub("^mut_", "", term)]
  combined_models[, term_clean := sub("^fusion_", "", term_clean)]
  setcolorder(combined_models, c(
    "model", "module", "term", "term_clean", "estimate", "std_error",
    "t_value", "p_value", "fdr", "n_positive", "n_negative",
    "n_samples", "r_squared", "adj_r_squared"
  ))
  combined_models <- combined_models[order(fdr, -abs(estimate))]
}

safe_fwrite(combined_models, "results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Clinical models: ELN and diagnostic group adjusted for normal counterpart.
# These are not used as primary mutation claims, but useful for manuscript context.
# ------------------------------------------------------------------------------

clinical_terms <- intersect(c("ELN2017_simple", "dx_group"), names(res))

clinical_models <- rbindlist(lapply(clinical_terms, function(clin_col) {
  rbindlist(lapply(unique(res$module), function(mod) {
    dtm <- copy(res[module == mod])
    if (length(unique(na.omit(dtm[[clin_col]]))) < 2) return(NULL)
    dtm[[clin_col]] <- factor(as.character(dtm[[clin_col]]))

    covars <- covars_base
    for (cc in covars) {
      if (cc %in% names(dtm) && !is.numeric(dtm[[cc]])) dtm[[cc]] <- factor(as.character(dtm[[cc]]))
    }

    rhs <- c(clin_col, covars)
    form <- as.formula(paste("glyco_residual ~", paste(rhs, collapse = " + ")))
    fit <- tryCatch(lm(form, data = dtm), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    sm <- summary(fit)
    co <- as.data.table(sm$coefficients, keep.rownames = "term")
    setnames(co, c("term", "estimate", "std_error", "t_value", "p_value"))
    co <- co[grepl(paste0("^", clin_col), term)]
    if (nrow(co) == 0) return(NULL)
    co[, module := mod]
    co[, model := paste0("clinical_", clin_col, "_adjusted")]
    co[, n_samples := nobs(fit)]
    co[, r_squared := sm$r.squared]
    co[, adj_r_squared := sm$adj.r.squared]
    co
  }), use.names = TRUE, fill = TRUE)
}), use.names = TRUE, fill = TRUE)

if (nrow(clinical_models) > 0) {
  clinical_models[, fdr := p.adjust(p_value, method = "BH")]
  clinical_models <- clinical_models[order(fdr, -abs(estimate))]
}

safe_fwrite(clinical_models, "results/tables/BeatAML2_module_residual_multivariable_clinical_models.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# QC summary
# ------------------------------------------------------------------------------

qc <- rbindlist(list(
  data.table(
    model = "mutation_adjusted_for_normal_counterpart",
    n_terms = nrow(mut_models),
    n_significant_fdr_0_05 = if (nrow(mut_models) > 0) sum(mut_models$fdr < 0.05, na.rm = TRUE) else 0,
    median_adj_r_squared = if (nrow(mut_models) > 0) median(unique(mut_models[, .(module, adj_r_squared)])$adj_r_squared, na.rm = TRUE) else NA_real_
  ),
  data.table(
    model = "fusion_adjusted_for_normal_counterpart",
    n_terms = nrow(fusion_models),
    n_significant_fdr_0_05 = if (nrow(fusion_models) > 0) sum(fusion_models$fdr < 0.05, na.rm = TRUE) else 0,
    median_adj_r_squared = if (nrow(fusion_models) > 0) median(unique(fusion_models[, .(module, adj_r_squared)])$adj_r_squared, na.rm = TRUE) else NA_real_
  ),
  data.table(
    model = "compact_mutation_fusion_adjusted",
    n_terms = nrow(combined_models),
    n_significant_fdr_0_05 = if (nrow(combined_models) > 0) sum(combined_models$fdr < 0.05, na.rm = TRUE) else 0,
    median_adj_r_squared = if (nrow(combined_models) > 0) median(unique(combined_models[, .(module, adj_r_squared)])$adj_r_squared, na.rm = TRUE) else NA_real_
  )
), use.names = TRUE, fill = TRUE)

safe_fwrite(qc, "results/tables/BeatAML2_module_residual_multivariable_model_qc.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------------------

if (nrow(mut_models) > 0) {
  plot_coefficient_heatmap(
    dt = copy(mut_models)[, term := term_clean],
    term_col = "term",
    value_col = "estimate",
    fdr_col = "fdr",
    title = "Independent mutation effects on BeatAML2 AML glycosylation residuals",
    outfile_base = "results/figures/Fig12_BeatAML2_multivariable_mutation_module_heatmap"
  )
}

if (nrow(fusion_models) > 0) {
  plot_coefficient_heatmap(
    dt = copy(fusion_models)[, term := term_clean],
    term_col = "term",
    value_col = "estimate",
    fdr_col = "fdr",
    title = "Independent fusion effects on BeatAML2 AML glycosylation residuals",
    outfile_base = "results/figures/Fig13_BeatAML2_multivariable_fusion_module_heatmap"
  )
}

message_ts("Saved BeatAML2 multivariable model outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 18_driver_models: Fit glycogene driver models
# Original component: 18_beataml2_glycogene_driver_models.R
# ============================================================================
.aml_stage("18_driver_models", "Fit glycogene driver models", local({
# ==============================================================================
# scripts/18_beataml2_glycogene_driver_models.R
# v2 patch: fixes heatmap FDR-column bug after driver models are fitted.
# Gene-level driver analysis for BeatAML2 AML glycosylation subtype signatures.
#
# Purpose:
#   Identify individual glycogenes that drive significant module-level
#   mutation/fusion glycosylation residual signatures.
#
# Inputs:
#   data/processed/beataml2_norm_exp_target_genes_matrix.rds
#   data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds
#   results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv
#   results/tables/BeatAML2_metadata_merged.tsv
#   results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv
#   resources/glyco_modules_curated.tsv
#
# Outputs:
#   results/tables/BeatAML2_glycogene_residuals_long.tsv
#   results/tables/BeatAML2_glycogene_driver_models.tsv
#   results/tables/BeatAML2_glycogene_driver_top_by_signature.tsv
#   results/tables/BeatAML2_glycogene_driver_signature_summary.tsv
#   results/figures/Fig14_BeatAML2_top_glycogene_driver_heatmap.pdf/png
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")
safe_mkdir("results/figures")

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

fdr_cutoff_module_signature <- 0.05
min_gene_finite_fraction <- 0.80
min_positive <- 10
min_negative <- 20
write_full_gene_residual_table <- TRUE

preferred_module_order <- c(
  "SIALYLATION_GLOBAL",
  "FUCOSYLATION_GLOBAL",
  "SELECTIN_LIGAND_SLEX_AXIS",
  "MUCIN_TYPE_O_GLYCAN_INITIATION_EXTENSION",
  "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING",
  "N_GLYCAN_ER_DOLICHOL_ASSEMBLY",
  "NUCLEOTIDE_SUGAR_SYNTHESIS_TRANSPORT",
  "GLYCO_IMMUNE_SURFACE_SCAFFOLDS",
  "GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS",
  "GAG_HEPARAN_SULFATE_AXIS",
  "GAG_CHONDROITIN_DERMATAN_AXIS",
  "HYALURONAN_AXIS",
  "O_GLCNAC_AND_HEXOSAMINE_AXIS",
  "LYSOSOMAL_GLYCAN_DEGRADATION"
)

compact_predictor_order <- c(
  "mut_NPM1", "mut_FLT3", "mut_DNMT3A", "mut_RUNX1", "mut_TP53",
  "mut_IDH1", "mut_IDH2", "mut_ASXL1", "mut_CEBPA",
  "fusion_CBFB_MYH11", "fusion_KMT2A", "fusion_PML_RARA", "fusion_RUNX1_RUNX1T1"
)

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

impute_row_median <- function(mat) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  mat[!is.finite(mat)] <- NA_real_
  for (i in seq_len(nrow(mat))) {
    bad <- !is.finite(mat[i, ])
    if (any(bad)) {
      med <- stats::median(mat[i, !bad], na.rm = TRUE)
      if (!is.finite(med)) med <- 0
      mat[i, bad] <- med
    }
  }
  mat
}

fit_gene_driver_model <- function(dt, gene_name, module_name, term_name,
                                  predictors, covariates) {
  needed <- unique(c("sample_id", "gene_residual", predictors, covariates))
  needed <- intersect(needed, names(dt))
  d <- copy(dt[, ..needed])
  d <- d[is.finite(gene_residual)]

  if (nrow(d) < 50 || !term_name %in% names(d)) return(NULL)

  kept_predictors <- predictors[predictors %in% names(d)]
  kept_predictors <- kept_predictors[vapply(kept_predictors, function(cc) {
    x <- d[[cc]]
    if (is.logical(x)) {
      n_pos <- sum(x %in% TRUE, na.rm = TRUE)
      n_neg <- sum(x %in% FALSE, na.rm = TRUE)
      return(n_pos >= min_positive && n_neg >= min_negative)
    }
    if (is.numeric(x)) return(length(unique(na.omit(x))) > 2)
    length(unique(na.omit(as.character(x)))) > 1
  }, logical(1))]

  if (!term_name %in% kept_predictors) return(NULL)

  kept_covariates <- covariates[covariates %in% names(d)]
  kept_covariates <- kept_covariates[vapply(kept_covariates, function(cc) {
    x <- d[[cc]]
    if (is.numeric(x)) return(length(unique(na.omit(x))) > 2)
    length(unique(na.omit(as.character(x)))) > 1
  }, logical(1))]

  for (cc in kept_predictors) {
    if (is.logical(d[[cc]])) d[[cc]] <- as.integer(d[[cc]] %in% TRUE)
  }
  for (cc in kept_covariates) {
    if (!is.numeric(d[[cc]])) d[[cc]] <- factor(as.character(d[[cc]]))
  }

  rhs <- c(kept_predictors, kept_covariates)
  form <- as.formula(paste("gene_residual ~", paste(rhs, collapse = " + ")))
  fit <- tryCatch(lm(form, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  sm <- summary(fit)
  co <- as.data.table(sm$coefficients, keep.rownames = "term")
  setnames(co, c("term", "estimate", "std_error", "t_value", "p_value"))
  co <- co[term == term_name]
  if (nrow(co) == 0) return(NULL)

  x <- d[[term_name]]
  co[, gene := gene_name]
  co[, module := module_name]
  co[, target_term := term_name]
  co[, term_clean := sub("^mut_", "", sub("^fusion_", "", term_name))]
  co[, n_positive := if (all(x %in% c(0, 1, NA), na.rm = TRUE)) sum(x == 1, na.rm = TRUE) else NA_integer_]
  co[, n_negative := if (all(x %in% c(0, 1, NA), na.rm = TRUE)) sum(x == 0, na.rm = TRUE) else NA_integer_]
  co[, n_samples := nobs(fit)]
  co[, r_squared := sm$r.squared]
  co[, adj_r_squared := sm$adj.r.squared]
  co[]
}

plot_driver_heatmap <- function(dt, outfile_base) {
  if (nrow(dt) == 0) {
    warning("No driver rows available for heatmap.")
    return(invisible(NULL))
  }

  pdt <- copy(dt)

  # v2 patch: script output uses fdr_within_signature and fdr_global, not fdr.
  # Prefer within-signature FDR for driver interpretation.
  fdr_col <- if ("fdr_within_signature" %in% names(pdt)) {
    "fdr_within_signature"
  } else if ("fdr" %in% names(pdt)) {
    "fdr"
  } else if ("fdr_global" %in% names(pdt)) {
    "fdr_global"
  } else {
    stop("No FDR column found in driver table.")
  }

  pdt[, signature := paste(term_clean, module, sep = " | ")]

  sig_order <- pdt[
    ,
    .(
      best_fdr = min(get(fdr_col), na.rm = TRUE),
      max_abs = max(abs(estimate), na.rm = TRUE)
    ),
    by = signature
  ][order(best_fdr, -max_abs), signature]

  gene_order <- pdt[
    ,
    .(
      max_abs = max(abs(estimate), na.rm = TRUE),
      best_fdr = min(get(fdr_col), na.rm = TRUE)
    ),
    by = gene
  ][order(best_fdr, -max_abs), gene]

  # Cap for readable figure.
  sig_order <- head(sig_order, 25)
  gene_order <- head(gene_order, 40)

  pdt <- pdt[signature %in% sig_order & gene %in% gene_order]
  if (nrow(pdt) == 0) return(invisible(NULL))

  pdt[, signature := factor(signature, levels = rev(sig_order))]
  pdt[, gene := factor(gene, levels = gene_order)]
  pdt[, sig_label := fifelse(is.finite(get(fdr_col)) & get(fdr_col) < 0.001, "***",
                     fifelse(is.finite(get(fdr_col)) & get(fdr_col) < 0.01, "**",
                     fifelse(is.finite(get(fdr_col)) & get(fdr_col) < 0.05, "*", "")))]

  p <- ggplot(pdt, aes(x = gene, y = signature, fill = estimate)) +
    geom_tile(color = "grey85", linewidth = 0.2) +
    geom_text(aes(label = sig_label), size = 2.6) +
    scale_fill_gradient2(
      low = "#3B6FB6",
      mid = "white",
      high = "#C7342D",
      midpoint = 0,
      name = "Adjusted\ngene effect"
    ) +
    labs(
      x = "Glycogene",
      y = "Subtype | module signature",
      title = "Top glycogene drivers of BeatAML2 subtype glycosylation signatures"
    ) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave(paste0(outfile_base, ".pdf"), p, width = 14, height = 8.5, useDingbats = FALSE)
  ggsave(paste0(outfile_base, ".png"), p, width = 14, height = 8.5, dpi = 300)
  invisible(p)
}

# ------------------------------------------------------------------------------
# Load inputs
# ------------------------------------------------------------------------------

beat_file <- "data/processed/beataml2_norm_exp_target_genes_matrix.rds"
cent_file <- "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds"
match_file <- "results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv"
meta_file <- "results/tables/BeatAML2_metadata_merged.tsv"
compact_file <- "results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv"

if (!file.exists(beat_file)) stop("Missing: ", beat_file)
if (!file.exists(cent_file)) stop("Missing: ", cent_file)
if (!file.exists(match_file)) stop("Missing: ", match_file)
if (!file.exists(meta_file)) stop("Missing: ", meta_file)
if (!file.exists(compact_file)) stop("Missing: ", compact_file, ". Run script 17 first.")

message_ts("Loading BeatAML2 target expression matrix.")
beat_expr <- readRDS(beat_file)
rownames(beat_expr) <- clean_gene_symbols(rownames(beat_expr))

message_ts("Loading Hay/HCA normal cell-type centroids.")
cent <- readRDS(cent_file)
rownames(cent) <- clean_gene_symbols(rownames(cent))

match_dt <- fread(match_file)
meta <- fread(meta_file)
compact <- fread(compact_file)

modules <- load_glyco_modules()
module_dt <- rbindlist(lapply(names(modules), function(m) {
  data.table(module = m, gene = clean_gene_symbols(modules[[m]]))
}), use.names = TRUE, fill = TRUE)
module_dt <- unique(module_dt)

# Significant module-level subtype signatures to decompose.
sig <- compact[fdr < fdr_cutoff_module_signature]
sig <- sig[term %in% compact_predictor_order]
sig <- unique(sig[, .(module, target_term = term, term_clean)])
if (nrow(sig) == 0) {
  stop("No significant compact mutation/fusion module signatures found at FDR < ", fdr_cutoff_module_signature)
}
safe_fwrite(sig, "results/tables/BeatAML2_glycogene_driver_signatures_tested.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Compute all module-gene residuals
# ------------------------------------------------------------------------------

module_genes <- unique(module_dt$gene)
common_genes <- intersect(module_genes, intersect(rownames(beat_expr), rownames(cent)))
message_ts("Module genes available in both BeatAML2 and Hay/HCA centroids: ", length(common_genes))

if (length(common_genes) < 10) {
  stop("Too few module genes available for gene-level residual analysis.")
}

combined <- cbind(
  beat_expr[common_genes, , drop = FALSE],
  cent[common_genes, , drop = FALSE]
)
combined <- impute_row_median(combined)

# Remove genes with no variance after combining.
rv <- matrixStats::rowVars(combined, na.rm = TRUE)
keep_var <- is.finite(rv) & rv > 0
combined <- combined[keep_var, , drop = FALSE]
common_genes <- rownames(combined)

gene_z <- t(scale(t(combined)))
gene_z[!is.finite(gene_z)] <- 0

beat_samples <- colnames(beat_expr)
normal_celltypes <- colnames(cent)

beat_z <- gene_z[, beat_samples, drop = FALSE]
normal_z <- gene_z[, normal_celltypes, drop = FALSE]

match_dt <- match_dt[sample_id %in% beat_samples]
match_dt <- match_dt[!is.na(matched_normal_cell_type) & matched_normal_cell_type %in% normal_celltypes]

message_ts("Computing gene-level AML-minus-matched-normal residuals.")

gene_res_list <- lapply(seq_len(nrow(match_dt)), function(i) {
  sid <- match_dt$sample_id[i]
  mct <- match_dt$matched_normal_cell_type[i]
  data.table(
    sample_id = sid,
    matched_normal_cell_type = mct,
    gene = common_genes,
    gene_residual = as.numeric(beat_z[common_genes, sid] - normal_z[common_genes, mct])
  )
})
gene_res <- rbindlist(gene_res_list, use.names = TRUE, fill = TRUE)

# Add module membership. Genes can belong to more than one module.
gene_res <- merge(
  gene_res,
  module_dt[gene %in% common_genes],
  by = "gene",
  allow.cartesian = TRUE
)

# Attach metadata.
meta_keep <- unique(meta, by = "sample_id")
gene_res <- merge(gene_res, meta_keep, by = "sample_id", all.x = TRUE)

# Add match diagnostics if present.
match_keep <- unique(match_dt[, intersect(c("sample_id", "matched_normal_correlation", "match_margin"), names(match_dt)), with = FALSE], by = "sample_id")
gene_res <- merge(gene_res, match_keep, by = "sample_id", all.x = TRUE)

# Filter genes with mostly finite residuals.
finite_support <- gene_res[
  ,
  .(
    n_finite = sum(is.finite(gene_residual)),
    n_total = .N,
    finite_fraction = mean(is.finite(gene_residual))
  ),
  by = .(module, gene)
]
keep_mg <- finite_support[finite_fraction >= min_gene_finite_fraction, .(module, gene)]
gene_res <- merge(gene_res, keep_mg, by = c("module", "gene"))

safe_fwrite(finite_support, "results/tables/BeatAML2_glycogene_residual_support.tsv", sep = "\t")

if (write_full_gene_residual_table) {
  safe_fwrite(gene_res[, .(sample_id, module, gene, gene_residual, matched_normal_cell_type)],
              "results/tables/BeatAML2_glycogene_residuals_long.tsv",
              sep = "\t")
}

# ------------------------------------------------------------------------------
# Fit gene-level driver models for significant module-level signatures
# ------------------------------------------------------------------------------

predictors <- intersect(compact_predictor_order, names(gene_res))
covariates <- intersect(c("matched_normal_cell_type", "matched_normal_correlation", "match_margin"), names(gene_res))

message_ts("Fitting gene-level driver models for ", nrow(sig), " significant subtype-module signatures.")
message_ts("Predictors: ", paste(predictors, collapse = ", "))
message_ts("Covariates: ", paste(covariates, collapse = ", "))

driver_rows <- list()
counter <- 0L

for (ii in seq_len(nrow(sig))) {
  mod <- sig$module[ii]
  term <- sig$target_term[ii]
  genes <- unique(module_dt[module == mod & gene %in% common_genes, gene])

  if (length(genes) == 0) next

  dtm <- gene_res[module == mod & gene %in% genes]

  for (g in genes) {
    counter <- counter + 1L
    dgene <- dtm[gene == g]
    fit_row <- fit_gene_driver_model(
      dt = dgene,
      gene_name = g,
      module_name = mod,
      term_name = term,
      predictors = predictors,
      covariates = covariates
    )
    if (!is.null(fit_row)) {
      fit_row[, signature := paste(term_clean, module, sep = " | ")]
      driver_rows[[length(driver_rows) + 1L]] <- fit_row
    }
  }

  if (ii %% 10L == 0L) {
    message_ts("Completed ", ii, " / ", nrow(sig), " signatures.")
  }
}

drivers <- rbindlist(driver_rows, use.names = TRUE, fill = TRUE)

if (nrow(drivers) == 0) {
  warning("No gene-level driver models were fitted.")
  safe_fwrite(data.table(), "results/tables/BeatAML2_glycogene_driver_models.tsv", sep = "\t")
} else {
  # FDR within each module-level signature. This is the most interpretable correction.
  drivers[, fdr_within_signature := p.adjust(p_value, method = "BH"), by = signature]

  # Global FDR across all gene-driver tests.
  drivers[, fdr_global := p.adjust(p_value, method = "BH")]
  drivers[, direction := fifelse(estimate > 0, "positive_driver", "negative_driver")]

  setcolorder(drivers, c(
    "signature", "module", "gene", "target_term", "term_clean",
    "estimate", "std_error", "t_value", "p_value",
    "fdr_within_signature", "fdr_global", "direction",
    "n_positive", "n_negative", "n_samples", "r_squared", "adj_r_squared"
  ))

  drivers <- drivers[order(fdr_within_signature, fdr_global, -abs(estimate))]
  safe_fwrite(drivers, "results/tables/BeatAML2_glycogene_driver_models.tsv", sep = "\t")

  # Top drivers per signature.
  top_by_sig <- drivers[
    ,
    head(.SD[order(fdr_within_signature, -abs(estimate))], 10),
    by = signature
  ]
  safe_fwrite(top_by_sig, "results/tables/BeatAML2_glycogene_driver_top_by_signature.tsv", sep = "\t")

  summary_dt <- drivers[
    ,
    .(
      n_genes_tested = .N,
      n_fdr_within_0_05 = sum(fdr_within_signature < 0.05, na.rm = TRUE),
      n_global_fdr_0_05 = sum(fdr_global < 0.05, na.rm = TRUE),
      top_gene = gene[which.min(fdr_within_signature)],
      top_gene_estimate = estimate[which.min(fdr_within_signature)],
      top_gene_fdr_within = min(fdr_within_signature, na.rm = TRUE)
    ),
    by = .(signature, term_clean, module)
  ][order(top_gene_fdr_within)]

  safe_fwrite(summary_dt, "results/tables/BeatAML2_glycogene_driver_signature_summary.tsv", sep = "\t")

  # Heatmap of strongest driver genes.
  plot_dt <- drivers[fdr_within_signature < 0.05]
  if (nrow(plot_dt) == 0) {
    plot_dt <- head(drivers[order(fdr_within_signature, -abs(estimate))], 300)
  }
  plot_driver_heatmap(
    plot_dt,
    outfile_base = "results/figures/Fig14_BeatAML2_top_glycogene_driver_heatmap"
  )
}

message_ts("Saved BeatAML2 glycogene driver outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 19_classifiers: Fit internal consistency classifiers
# Original component: 19_beataml2_glyco_subtype_classifiers.R
# ============================================================================
.aml_stage("19_classifiers", "Fit internal consistency classifiers", local({
# ==============================================================================
# scripts/19_beataml2_glyco_subtype_classifiers.R
# v2 patch: fixes auc_overall column naming for plotting/output assembly.
# Cross-validated glycosylation-residual classifiers for BeatAML2 AML subtypes.
#
# Purpose:
#   Test whether normal-referenced glycosylation module residuals and
#   subtype-specific glycogene residuals classify AML molecular subtypes.
#
# Inputs:
#   results/tables/BeatAML2_glyco_residuals_wide.tsv
#   results/tables/BeatAML2_metadata_merged.tsv
#   results/tables/BeatAML2_glycogene_residuals_long.tsv
#   results/tables/BeatAML2_glycogene_driver_models.tsv
#
# Outputs:
#   results/tables/BeatAML2_glyco_classifier_auc_summary.tsv
#   results/tables/BeatAML2_glyco_classifier_predictions.tsv
#   results/tables/BeatAML2_glyco_classifier_selected_features.tsv
#   results/tables/BeatAML2_glyco_classifier_target_feature_sets.tsv
#   results/figures/Fig15_BeatAML2_glyco_classifier_auc_barplot.pdf/png
#   results/figures/Fig16_BeatAML2_glyco_classifier_roc_facets.pdf/png
#
# Notes:
#   - Uses glmnet elastic-net logistic regression if glmnet is available.
#   - Installs glmnet automatically if missing.
#   - Uses stratified repeated cross-validation.
#   - For rare labels, number of folds is reduced automatically.
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")
safe_mkdir("results/figures")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

set.seed(20260607)

n_repeats <- 10
max_folds <- 5
alpha_glmnet <- 0.50
min_positive <- 15
min_negative <- 30
max_driver_features_per_target <- 40
max_gene_features_total <- 80

targets <- data.table(
  target = c(
    "NPM1_mut",
    "FLT3_mut",
    "CEBPA_mut",
    "RUNX1_mut",
    "TP53_mut",
    "CBFB_MYH11",
    "PML_RARA",
    "RUNX1_RUNX1T1",
    "KMT2A"
  ),
  label_col = c(
    "mut_NPM1",
    "mut_FLT3",
    "mut_CEBPA",
    "mut_RUNX1",
    "mut_TP53",
    "fusion_CBFB_MYH11",
    "fusion_PML_RARA",
    "fusion_RUNX1_RUNX1T1",
    "fusion_KMT2A"
  ),
  target_kind = c(
    "mutation", "mutation", "mutation", "mutation", "mutation",
    "fusion", "fusion", "fusion", "fusion"
  )
)

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

install_if_missing_cran <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
  invisible(TRUE)
}

install_if_missing_cran(c("glmnet"))

suppressPackageStartupMessages({
  library(glmnet)
})

make_stratified_folds <- function(y, k = 5, seed = 1) {
  set.seed(seed)
  y <- as.integer(y)
  pos <- which(y == 1)
  neg <- which(y == 0)

  k_eff <- min(k, length(pos), length(neg))
  if (k_eff < 2) stop("Too few positive/negative samples for cross-validation.")

  pos <- sample(pos)
  neg <- sample(neg)

  folds <- vector("list", k_eff)
  for (i in seq_len(k_eff)) folds[[i]] <- integer()

  for (i in seq_along(pos)) {
    folds[[((i - 1L) %% k_eff) + 1L]] <- c(folds[[((i - 1L) %% k_eff) + 1L]], pos[i])
  }
  for (i in seq_along(neg)) {
    folds[[((i - 1L) %% k_eff) + 1L]] <- c(folds[[((i - 1L) %% k_eff) + 1L]], neg[i])
  }

  folds
}

auc_rank <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

roc_points <- function(y, p, n_points = 200) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  if (length(unique(y)) < 2) {
    return(data.table(threshold = numeric(), sensitivity = numeric(), specificity = numeric(), fpr = numeric(), tpr = numeric()))
  }

  thresholds <- unique(quantile(p, probs = seq(0, 1, length.out = n_points), na.rm = TRUE, type = 7))
  thresholds <- sort(unique(c(-Inf, thresholds, Inf)), decreasing = TRUE)

  out <- rbindlist(lapply(thresholds, function(th) {
    pred <- as.integer(p >= th)
    tp <- sum(pred == 1 & y == 1)
    fp <- sum(pred == 1 & y == 0)
    tn <- sum(pred == 0 & y == 0)
    fn <- sum(pred == 0 & y == 1)
    sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
    data.table(
      threshold = th,
      sensitivity = sens,
      specificity = spec,
      fpr = 1 - spec,
      tpr = sens
    )
  }))

  out[order(fpr, tpr)]
}

median_impute_matrix <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"

  for (j in seq_len(ncol(x))) {
    bad <- !is.finite(x[, j])
    if (any(bad)) {
      med <- stats::median(x[!bad, j], na.rm = TRUE)
      if (!is.finite(med)) med <- 0
      x[bad, j] <- med
    }
  }
  x
}

fit_cv_glmnet_classifier <- function(df, feature_cols, label_col, target_name,
                                     feature_set_name,
                                     n_repeats = 10,
                                     max_folds = 5,
                                     alpha = 0.5) {
  needed <- c("sample_id", label_col, feature_cols)
  needed <- intersect(needed, names(df))
  d <- copy(df[, ..needed])

  d <- d[!is.na(get(label_col))]
  d[, y := as.integer(as.logical(get(label_col)) %in% TRUE)]

  n_pos <- sum(d$y == 1)
  n_neg <- sum(d$y == 0)
  if (n_pos < min_positive || n_neg < min_negative) {
    warning("Skipping ", target_name, " / ", feature_set_name, ": insufficient class size.")
    return(list(pred = data.table(), features = data.table(), auc = data.table()))
  }

  feature_cols <- intersect(feature_cols, names(d))
  feature_cols <- feature_cols[vapply(feature_cols, function(cc) {
    vals <- d[[cc]]
    vals <- vals[is.finite(vals)]
    length(vals) > 5 && stats::sd(vals, na.rm = TRUE) > 0
  }, logical(1))]

  if (length(feature_cols) < 2) {
    warning("Skipping ", target_name, " / ", feature_set_name, ": too few usable features.")
    return(list(pred = data.table(), features = data.table(), auc = data.table()))
  }

  x_all <- median_impute_matrix(d[, ..feature_cols])
  y_all <- d$y
  sample_ids <- d$sample_id

  pred_rows <- list()
  feature_rows <- list()

  for (rr in seq_len(n_repeats)) {
    folds <- make_stratified_folds(y_all, k = max_folds, seed = 1000 + rr)
    for (ff in seq_along(folds)) {
      test_idx <- folds[[ff]]
      train_idx <- setdiff(seq_along(y_all), test_idx)

      x_train <- x_all[train_idx, , drop = FALSE]
      y_train <- y_all[train_idx]
      x_test <- x_all[test_idx, , drop = FALSE]
      y_test <- y_all[test_idx]

      # glmnet internal CV on training set.
      nfolds_inner <- min(5, sum(y_train == 1), sum(y_train == 0))
      if (nfolds_inner < 2) next

      fit <- tryCatch({
        glmnet::cv.glmnet(
          x = x_train,
          y = y_train,
          family = "binomial",
          alpha = alpha,
          nfolds = nfolds_inner,
          type.measure = "auc",
          standardize = TRUE
        )
      }, error = function(e) NULL)

      if (is.null(fit)) next

      p <- as.numeric(predict(fit, newx = x_test, s = "lambda.1se", type = "response"))

      pred_rows[[length(pred_rows) + 1L]] <- data.table(
        target = target_name,
        label_col = label_col,
        feature_set = feature_set_name,
        repeat_id = rr,
        fold_id = ff,
        sample_id = sample_ids[test_idx],
        y_true = y_test,
        y_pred = p,
        n_positive = n_pos,
        n_negative = n_neg,
        n_features = length(feature_cols),
        lambda_1se = fit$lambda.1se,
        lambda_min = fit$lambda.min
      )

      co <- as.matrix(coef(fit, s = "lambda.1se"))
      co_dt <- data.table(
        feature = rownames(co),
        coefficient = as.numeric(co[, 1])
      )
      co_dt <- co_dt[feature != "(Intercept)" & coefficient != 0]
      if (nrow(co_dt) > 0) {
        co_dt[, target := target_name]
        co_dt[, label_col := label_col]
        co_dt[, feature_set := feature_set_name]
        co_dt[, repeat_id := rr]
        co_dt[, fold_id := ff]
        feature_rows[[length(feature_rows) + 1L]] <- co_dt
      }
    }
  }

  pred <- rbindlist(pred_rows, use.names = TRUE, fill = TRUE)
  features <- rbindlist(feature_rows, use.names = TRUE, fill = TRUE)

  if (nrow(pred) == 0) {
    return(list(pred = pred, features = features, auc = data.table()))
  }

  auc_overall <- pred[
    ,
    .(
      auc_overall = auc_rank(y_true, y_pred),
      n_predictions = .N,
      n_positive = unique(n_positive)[1],
      n_negative = unique(n_negative)[1],
      n_features = unique(n_features)[1]
    ),
    by = .(target, label_col, feature_set)
  ]

  auc_by_repeat <- pred[
    ,
    .(auc = auc_rank(y_true, y_pred)),
    by = .(target, label_col, feature_set, repeat_id)
  ]

  auc_summary <- auc_by_repeat[
    ,
    .(
      auc_mean = mean(auc, na.rm = TRUE),
      auc_sd = sd(auc, na.rm = TRUE),
      auc_median = median(auc, na.rm = TRUE),
      auc_q025 = as.numeric(quantile(auc, 0.025, na.rm = TRUE)),
      auc_q975 = as.numeric(quantile(auc, 0.975, na.rm = TRUE))
    ),
    by = .(target, label_col, feature_set)
  ]

  auc <- merge(auc_overall, auc_summary, by = c("target", "label_col", "feature_set"), all.x = TRUE)
  list(pred = pred, features = features, auc = auc)
}

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------

module_file <- "results/tables/BeatAML2_glyco_residuals_wide.tsv"
metadata_file <- "results/tables/BeatAML2_metadata_merged.tsv"
gene_res_file <- "results/tables/BeatAML2_glycogene_residuals_long.tsv"
drivers_file <- "results/tables/BeatAML2_glycogene_driver_models.tsv"

if (!file.exists(module_file)) stop("Missing: ", module_file)
if (!file.exists(metadata_file)) stop("Missing: ", metadata_file)
if (!file.exists(gene_res_file)) stop("Missing: ", gene_res_file, ". Run script 18 first.")
if (!file.exists(drivers_file)) stop("Missing: ", drivers_file, ". Run script 18 first.")

message_ts("Loading module residuals.")
module_wide <- fread(module_file)
metadata <- fread(metadata_file)

message_ts("Loading gene residuals.")
gene_long <- fread(gene_res_file)
drivers <- fread(drivers_file)

# Merge metadata into module table.
dt <- merge(module_wide, metadata, by = "sample_id", all.x = TRUE)

# Module feature columns are numeric columns from module_wide excluding identifiers.
id_cols <- c("sample_id", "matched_normal_cell_type", "matched_normal_correlation", "match_margin")
module_features <- setdiff(names(module_wide), id_cols)
module_features <- module_features[vapply(module_wide[, ..module_features], is.numeric, logical(1))]

# Build driver-gene residual wide matrix. Use gene + module to avoid ambiguity.
message_ts("Building gene-driver residual matrix.")
gene_long[, driver_feature := paste0("gene__", gene, "__", module)]
gene_wide <- dcast(
  gene_long,
  sample_id ~ driver_feature,
  value.var = "gene_residual",
  fun.aggregate = mean,
  fill = NA_real_
)

dt <- merge(dt, gene_wide, by = "sample_id", all.x = TRUE)

# Candidate driver features per target are selected from significant gene-driver models.
drivers[, target_label := term_clean]
drivers[, driver_feature := paste0("gene__", gene, "__", module)]

# Feature-set table for reproducibility.
feature_set_rows <- list()

get_driver_features_for_target <- function(target_clean) {
  d <- drivers[term_clean == target_clean]
  if ("fdr_within_signature" %in% names(d)) {
    d <- d[order(fdr_within_signature, fdr_global, -abs(estimate))]
  } else {
    d <- d[order(p_value, -abs(estimate))]
  }
  feats <- unique(d$driver_feature)
  feats <- feats[feats %in% names(dt)]
  head(feats, max_driver_features_per_target)
}

# A generic top-driver panel can help targets with few target-specific drivers.
generic_top_driver_features <- drivers[
  ,
  .(
    best_fdr = min(if ("fdr_global" %in% names(drivers)) fdr_global else p_value, na.rm = TRUE),
    max_abs = max(abs(estimate), na.rm = TRUE)
  ),
  by = driver_feature
][order(best_fdr, -max_abs), head(driver_feature, max_gene_features_total)]

generic_top_driver_features <- intersect(generic_top_driver_features, names(dt))

all_results <- list()
all_predictions <- list()
all_selected_features <- list()

for (i in seq_len(nrow(targets))) {
  target_name <- targets$target[i]
  label_col <- targets$label_col[i]
  target_clean <- sub("_mut$", "", target_name)

  if (!label_col %in% names(dt)) {
    warning("Skipping target because label column is absent: ", label_col)
    next
  }

  n_pos <- sum(as.logical(dt[[label_col]]) %in% TRUE, na.rm = TRUE)
  n_neg <- sum(as.logical(dt[[label_col]]) %in% FALSE, na.rm = TRUE)

  if (n_pos < min_positive || n_neg < min_negative) {
    warning("Skipping target ", target_name, ": n_pos=", n_pos, ", n_neg=", n_neg)
    next
  }

  # Feature set 1: module residuals only.
  fs_module <- module_features

  feature_set_rows[[length(feature_set_rows) + 1L]] <- data.table(
    target = target_name,
    label_col = label_col,
    feature_set = "module_residuals",
    feature = fs_module
  )

  # Feature set 2: target-specific driver gene residuals.
  driver_feats <- get_driver_features_for_target(target_clean)
  if (length(driver_feats) < 3) {
    driver_feats <- generic_top_driver_features
  }

  feature_set_rows[[length(feature_set_rows) + 1L]] <- data.table(
    target = target_name,
    label_col = label_col,
    feature_set = "target_driver_gene_residuals",
    feature = driver_feats
  )

  # Feature set 3: module + target/generic driver gene residuals.
  fs_combined <- unique(c(module_features, driver_feats))
  feature_set_rows[[length(feature_set_rows) + 1L]] <- data.table(
    target = target_name,
    label_col = label_col,
    feature_set = "module_plus_driver_gene_residuals",
    feature = fs_combined
  )

  feature_sets <- list(
    module_residuals = fs_module,
    target_driver_gene_residuals = driver_feats,
    module_plus_driver_gene_residuals = fs_combined
  )

  for (fs_name in names(feature_sets)) {
    message_ts("Classifying ", target_name, " using ", fs_name,
               " [n_pos=", n_pos, ", n_neg=", n_neg,
               ", n_features=", length(feature_sets[[fs_name]]), "].")

    res <- fit_cv_glmnet_classifier(
      df = dt,
      feature_cols = feature_sets[[fs_name]],
      label_col = label_col,
      target_name = target_name,
      feature_set_name = fs_name,
      n_repeats = n_repeats,
      max_folds = max_folds,
      alpha = alpha_glmnet
    )

    if (nrow(res$auc) > 0) all_results[[length(all_results) + 1L]] <- res$auc
    if (nrow(res$pred) > 0) all_predictions[[length(all_predictions) + 1L]] <- res$pred
    if (nrow(res$features) > 0) all_selected_features[[length(all_selected_features) + 1L]] <- res$features
  }
}

auc_summary <- rbindlist(all_results, use.names = TRUE, fill = TRUE)

# v2 safety: earlier script versions named the overall AUC column "auc".
# Downstream plotting expects "auc_overall".
if (nrow(auc_summary) > 0 && !"auc_overall" %in% names(auc_summary) && "auc" %in% names(auc_summary)) {
  setnames(auc_summary, "auc", "auc_overall")
}

predictions <- rbindlist(all_predictions, use.names = TRUE, fill = TRUE)
selected_features <- rbindlist(all_selected_features, use.names = TRUE, fill = TRUE)
feature_sets <- rbindlist(feature_set_rows, use.names = TRUE, fill = TRUE)

if (nrow(selected_features) > 0) {
  selected_summary <- selected_features[
    ,
    .(
      selected_n = .N,
      selected_fraction = .N / (n_repeats * max_folds),
      median_coefficient = median(coefficient, na.rm = TRUE),
      mean_abs_coefficient = mean(abs(coefficient), na.rm = TRUE)
    ),
    by = .(target, label_col, feature_set, feature)
  ][order(target, feature_set, -selected_fraction, -mean_abs_coefficient)]
} else {
  selected_summary <- data.table()
}

safe_fwrite(auc_summary, "results/tables/BeatAML2_glyco_classifier_auc_summary.tsv", sep = "\t")
safe_fwrite(predictions, "results/tables/BeatAML2_glyco_classifier_predictions.tsv", sep = "\t")
safe_fwrite(selected_features, "results/tables/BeatAML2_glyco_classifier_selected_features_raw.tsv", sep = "\t")
safe_fwrite(selected_summary, "results/tables/BeatAML2_glyco_classifier_selected_features.tsv", sep = "\t")
safe_fwrite(feature_sets, "results/tables/BeatAML2_glyco_classifier_target_feature_sets.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------------------

if (nrow(auc_summary) > 0) {
  auc_summary[, target := factor(target, levels = unique(auc_summary[order(-auc_overall)]$target))]
  auc_summary[, feature_set := factor(
    feature_set,
    levels = c("module_residuals", "target_driver_gene_residuals", "module_plus_driver_gene_residuals")
  )]

  p_auc <- ggplot(auc_summary, aes(x = target, y = auc_overall, fill = feature_set)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_errorbar(
      aes(ymin = auc_q025, ymax = auc_q975),
      position = position_dodge(width = 0.8),
      width = 0.2
    ) +
    geom_hline(yintercept = 0.5, linetype = "dashed") +
    coord_cartesian(ylim = c(0.45, 1.0)) +
    labs(
      x = NULL,
      y = "Cross-validated AUC",
      fill = "Feature set",
      title = "BeatAML2 glycosylation-residual classifiers for AML subtypes"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig15_BeatAML2_glyco_classifier_auc_barplot.pdf", p_auc, width = 11, height = 6, useDingbats = FALSE)
  ggsave("results/figures/Fig15_BeatAML2_glyco_classifier_auc_barplot.png", p_auc, width = 11, height = 6, dpi = 300)
}

# ROC facets: use module_plus_driver_gene_residuals where available, otherwise best feature set.
if (nrow(predictions) > 0 && nrow(auc_summary) > 0) {
  best_sets <- auc_summary[
    order(target, -auc_overall),
    .SD[1],
    by = target
  ][, .(target, feature_set)]

  roc_pred <- merge(predictions, best_sets, by = c("target", "feature_set"))
  roc_dt <- roc_pred[
    ,
    roc_points(y_true, y_pred),
    by = .(target, feature_set)
  ]

  auc_labels <- auc_summary[
    ,
    .SD[which.max(auc_overall)],
    by = target
  ][, .(target, auc_label = paste0("AUC=", sprintf("%.2f", auc_overall)))]

  roc_dt <- merge(roc_dt, auc_labels, by = "target", all.x = TRUE)
  roc_dt[, facet_label := paste(target, auc_label, sep = "\n")]

  p_roc <- ggplot(roc_dt, aes(x = fpr, y = tpr)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_line(linewidth = 0.8) +
    facet_wrap(~ facet_label, ncol = 3) +
    coord_equal() +
    labs(
      x = "False-positive rate",
      y = "True-positive rate",
      title = "Cross-validated ROC curves for best BeatAML2 glycosylation classifiers"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig16_BeatAML2_glyco_classifier_roc_facets.pdf", p_roc, width = 10, height = 8, useDingbats = FALSE)
  ggsave("results/figures/Fig16_BeatAML2_glyco_classifier_roc_facets.png", p_roc, width = 10, height = 8, dpi = 300)
}

message_ts("Saved BeatAML2 glycosylation classifier outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 20_classifier_robustness: Evaluate classifier robustness
# Original component: 20_beataml2_classifier_roc_pr_robustness.R
# ============================================================================
.aml_stage("20_classifier_robustness", "Evaluate classifier robustness", local({
# ==============================================================================
# scripts/20_beataml2_classifier_roc_pr_robustness.R
# Manuscript-ready ROC/PR curves and robustness metrics for BeatAML2
# glycosylation-residual AML subtype classifiers.
#
# Purpose:
#   Convert script 19 cross-validated predictions into publication-ready
#   ROC and precision-recall outputs, bootstrap confidence intervals,
#   permutation-label p-values, and threshold-based metrics.
#
# Inputs:
#   results/tables/BeatAML2_glyco_classifier_predictions.tsv
#   results/tables/BeatAML2_glyco_classifier_auc_summary.tsv
#
# Outputs:
#   results/tables/BeatAML2_glyco_classifier_sample_mean_predictions.tsv
#   results/tables/BeatAML2_glyco_classifier_roc_curve_points.tsv
#   results/tables/BeatAML2_glyco_classifier_pr_curve_points.tsv
#   results/tables/BeatAML2_glyco_classifier_robust_metrics.tsv
#   results/tables/BeatAML2_glyco_classifier_bootstrap_metrics.tsv
#   results/tables/BeatAML2_glyco_classifier_permutation_tests.tsv
#   results/tables/BeatAML2_glyco_classifier_threshold_metrics.tsv
#
#   results/figures/Fig17_BeatAML2_classifier_ROC_best_feature_sets.pdf/png
#   results/figures/Fig18_BeatAML2_classifier_PR_best_feature_sets.pdf/png
#   results/figures/Fig19_BeatAML2_classifier_AUC_PRAUC_summary.pdf/png
#   results/figures/Fig20_BeatAML2_classifier_ROC_all_feature_sets.pdf/png
#
# Notes:
#   - Predictions from script 19 contain repeated CV predictions.
#   - This script aggregates to one mean out-of-fold probability per
#     sample/target/feature-set before ROC/PR analysis.
#   - For rare fusions, PR-AUC and bootstrap CIs are more informative than
#     ROC-AUC alone.
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")
safe_mkdir("results/figures")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

set.seed(20260607)

n_boot <- 1000
n_perm <- 1000

feature_set_order <- c(
  "module_residuals",
  "target_driver_gene_residuals",
  "module_plus_driver_gene_residuals"
)

feature_set_labels <- c(
  module_residuals = "Modules",
  target_driver_gene_residuals = "Driver genes",
  module_plus_driver_gene_residuals = "Modules + drivers"
)

# ------------------------------------------------------------------------------
# Metric helpers
# ------------------------------------------------------------------------------

auc_rank <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

roc_points <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  if (length(unique(y)) < 2) {
    return(data.table(threshold = numeric(), fpr = numeric(), tpr = numeric(), specificity = numeric(), sensitivity = numeric()))
  }

  ord <- order(p, decreasing = TRUE)
  y <- y[ord]
  p <- p[ord]

  thresholds <- unique(p)
  out <- rbindlist(lapply(thresholds, function(th) {
    pred <- as.integer(p >= th)
    tp <- sum(pred == 1 & y == 1)
    fp <- sum(pred == 1 & y == 0)
    tn <- sum(pred == 0 & y == 0)
    fn <- sum(pred == 0 & y == 1)
    sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
    data.table(
      threshold = th,
      fpr = 1 - spec,
      tpr = sens,
      specificity = spec,
      sensitivity = sens
    )
  }))

  # Ensure endpoints.
  out <- rbind(
    data.table(threshold = Inf, fpr = 0, tpr = 0, specificity = 1, sensitivity = 0),
    out,
    data.table(threshold = -Inf, fpr = 1, tpr = 1, specificity = 0, sensitivity = 1),
    use.names = TRUE,
    fill = TRUE
  )
  unique(out[order(fpr, tpr)])
}

pr_points <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  if (length(unique(y)) < 2) {
    return(data.table(threshold = numeric(), recall = numeric(), precision = numeric(), f1 = numeric()))
  }

  ord <- order(p, decreasing = TRUE)
  y <- y[ord]
  p <- p[ord]

  tp <- cumsum(y == 1)
  fp <- cumsum(y == 0)
  n_pos <- sum(y == 1)

  recall <- tp / n_pos
  precision <- tp / pmax(tp + fp, 1)

  out <- data.table(
    threshold = p,
    recall = recall,
    precision = precision,
    f1 = ifelse((precision + recall) > 0, 2 * precision * recall / (precision + recall), NA_real_)
  )

  # Include starting point at recall 0, precision 1.
  out <- rbind(
    data.table(threshold = Inf, recall = 0, precision = 1, f1 = NA_real_),
    out,
    use.names = TRUE,
    fill = TRUE
  )

  # Keep best precision for duplicate recalls.
  out <- out[
    ,
    .(
      threshold = threshold[which.max(precision)],
      precision = max(precision, na.rm = TRUE),
      f1 = max(f1, na.rm = TRUE)
    ),
    by = recall
  ][order(recall)]

  out
}

average_precision <- function(y, p) {
  pr <- pr_points(y, p)
  if (nrow(pr) < 2) return(NA_real_)
  pr <- pr[order(recall)]
  # Stepwise average precision.
  dr <- diff(pr$recall)
  prec <- pr$precision[-1]
  sum(dr * prec, na.rm = TRUE)
}

best_threshold_metrics <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  if (length(unique(y)) < 2) return(data.table())

  thresholds <- sort(unique(p), decreasing = TRUE)
  dt <- rbindlist(lapply(thresholds, function(th) {
    pred <- as.integer(p >= th)
    tp <- sum(pred == 1 & y == 1)
    fp <- sum(pred == 1 & y == 0)
    tn <- sum(pred == 0 & y == 0)
    fn <- sum(pred == 0 & y == 1)
    sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
    ppv <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
    npv <- if ((tn + fn) > 0) tn / (tn + fn) else NA_real_
    acc <- (tp + tn) / (tp + fp + tn + fn)
    bal <- mean(c(sens, spec), na.rm = TRUE)
    f1 <- if ((2 * tp + fp + fn) > 0) 2 * tp / (2 * tp + fp + fn) else NA_real_
    data.table(
      threshold = th,
      tp = tp, fp = fp, tn = tn, fn = fn,
      sensitivity = sens,
      specificity = spec,
      ppv = ppv,
      npv = npv,
      accuracy = acc,
      balanced_accuracy = bal,
      f1 = f1,
      youden = sens + spec - 1
    )
  }))

  dt[which.max(youden)]
}

bootstrap_metrics <- function(y, p, n_boot = 1000) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  n <- length(y)
  if (length(unique(y)) < 2) return(data.table())

  out <- rbindlist(lapply(seq_len(n_boot), function(b) {
    idx <- sample.int(n, size = n, replace = TRUE)
    yy <- y[idx]
    pp <- p[idx]
    if (length(unique(yy)) < 2) {
      return(data.table(iter = b, auc = NA_real_, pr_auc = NA_real_))
    }
    data.table(
      iter = b,
      auc = auc_rank(yy, pp),
      pr_auc = average_precision(yy, pp)
    )
  }))

  out
}

permutation_test <- function(y, p, n_perm = 1000) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  if (length(unique(y)) < 2) return(data.table())

  obs_auc <- auc_rank(y, p)
  obs_pr <- average_precision(y, p)

  null_auc <- numeric(n_perm)
  null_pr <- numeric(n_perm)

  for (i in seq_len(n_perm)) {
    yy <- sample(y)
    null_auc[i] <- auc_rank(yy, p)
    null_pr[i] <- average_precision(yy, p)
  }

  data.table(
    auc_observed = obs_auc,
    pr_auc_observed = obs_pr,
    auc_perm_mean = mean(null_auc, na.rm = TRUE),
    pr_auc_perm_mean = mean(null_pr, na.rm = TRUE),
    auc_perm_p = (1 + sum(null_auc >= obs_auc, na.rm = TRUE)) / (n_perm + 1),
    pr_auc_perm_p = (1 + sum(null_pr >= obs_pr, na.rm = TRUE)) / (n_perm + 1)
  )
}

# ------------------------------------------------------------------------------
# Load predictions
# ------------------------------------------------------------------------------

pred_file <- "results/tables/BeatAML2_glyco_classifier_predictions.tsv"
auc_file <- "results/tables/BeatAML2_glyco_classifier_auc_summary.tsv"

if (!file.exists(pred_file)) stop("Missing: ", pred_file, ". Run script 19 first.")
if (!file.exists(auc_file)) warning("AUC summary from script 19 not found: ", auc_file)

message_ts("Loading cross-validated classifier predictions.")
pred <- fread(pred_file)

required_cols <- c("target", "label_col", "feature_set", "sample_id", "y_true", "y_pred")
missing_cols <- setdiff(required_cols, names(pred))
if (length(missing_cols) > 0) stop("Prediction file is missing columns: ", paste(missing_cols, collapse = ", "))

pred[, feature_set := factor(feature_set, levels = feature_set_order)]

# Aggregate repeated CV predictions to sample-level mean probabilities.
sample_pred <- pred[
  ,
  .(
    y_true = unique(y_true)[1],
    y_pred = mean(y_pred, na.rm = TRUE),
    y_pred_sd = sd(y_pred, na.rm = TRUE),
    n_cv_predictions = .N,
    n_positive = unique(n_positive)[1],
    n_negative = unique(n_negative)[1],
    n_features = unique(n_features)[1]
  ),
  by = .(target, label_col, feature_set, sample_id)
]

safe_fwrite(sample_pred, "results/tables/BeatAML2_glyco_classifier_sample_mean_predictions.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# ROC, PR, bootstrap, permutation, threshold metrics
# ------------------------------------------------------------------------------

message_ts("Computing ROC/PR curves, bootstrap CIs, and permutation tests.")

groups <- unique(sample_pred[, .(target, label_col, feature_set)])

roc_list <- list()
pr_list <- list()
metric_list <- list()
boot_list <- list()
perm_list <- list()
threshold_list <- list()

for (i in seq_len(nrow(groups))) {
  g <- groups[i]
  d <- sample_pred[target == g$target & label_col == g$label_col & feature_set == g$feature_set]
  y <- d$y_true
  p <- d$y_pred

  roc <- roc_points(y, p)
  if (nrow(roc) > 0) {
    roc[, target := g$target]
    roc[, label_col := g$label_col]
    roc[, feature_set := as.character(g$feature_set)]
    roc_list[[length(roc_list) + 1L]] <- roc
  }

  pr <- pr_points(y, p)
  if (nrow(pr) > 0) {
    pr[, target := g$target]
    pr[, label_col := g$label_col]
    pr[, feature_set := as.character(g$feature_set)]
    pr_list[[length(pr_list) + 1L]] <- pr
  }

  obs_auc <- auc_rank(y, p)
  obs_pr <- average_precision(y, p)
  prevalence <- mean(y == 1)

  metric_list[[length(metric_list) + 1L]] <- data.table(
    target = g$target,
    label_col = g$label_col,
    feature_set = as.character(g$feature_set),
    auc = obs_auc,
    pr_auc = obs_pr,
    prevalence = prevalence,
    pr_lift_over_prevalence = obs_pr / prevalence,
    n_samples = length(y),
    n_positive = sum(y == 1),
    n_negative = sum(y == 0)
  )

  b <- bootstrap_metrics(y, p, n_boot = n_boot)
  if (nrow(b) > 0) {
    b[, target := g$target]
    b[, label_col := g$label_col]
    b[, feature_set := as.character(g$feature_set)]
    boot_list[[length(boot_list) + 1L]] <- b
  }

  pp <- permutation_test(y, p, n_perm = n_perm)
  if (nrow(pp) > 0) {
    pp[, target := g$target]
    pp[, label_col := g$label_col]
    pp[, feature_set := as.character(g$feature_set)]
    perm_list[[length(perm_list) + 1L]] <- pp
  }

  th <- best_threshold_metrics(y, p)
  if (nrow(th) > 0) {
    th[, target := g$target]
    th[, label_col := g$label_col]
    th[, feature_set := as.character(g$feature_set)]
    threshold_list[[length(threshold_list) + 1L]] <- th
  }
}

roc_dt <- rbindlist(roc_list, use.names = TRUE, fill = TRUE)
pr_dt <- rbindlist(pr_list, use.names = TRUE, fill = TRUE)
metrics <- rbindlist(metric_list, use.names = TRUE, fill = TRUE)
boot <- rbindlist(boot_list, use.names = TRUE, fill = TRUE)
perm <- rbindlist(perm_list, use.names = TRUE, fill = TRUE)
thresholds <- rbindlist(threshold_list, use.names = TRUE, fill = TRUE)

if (nrow(boot) > 0) {
  boot_summary <- boot[
    ,
    .(
      auc_boot_mean = mean(auc, na.rm = TRUE),
      auc_boot_q025 = as.numeric(quantile(auc, 0.025, na.rm = TRUE)),
      auc_boot_q975 = as.numeric(quantile(auc, 0.975, na.rm = TRUE)),
      pr_auc_boot_mean = mean(pr_auc, na.rm = TRUE),
      pr_auc_boot_q025 = as.numeric(quantile(pr_auc, 0.025, na.rm = TRUE)),
      pr_auc_boot_q975 = as.numeric(quantile(pr_auc, 0.975, na.rm = TRUE))
    ),
    by = .(target, label_col, feature_set)
  ]
  metrics <- merge(metrics, boot_summary, by = c("target", "label_col", "feature_set"), all.x = TRUE)
}

if (nrow(perm) > 0) {
  metrics <- merge(metrics, perm, by = c("target", "label_col", "feature_set"), all.x = TRUE)
}

metrics <- metrics[order(-auc)]

safe_fwrite(roc_dt, "results/tables/BeatAML2_glyco_classifier_roc_curve_points.tsv", sep = "\t")
safe_fwrite(pr_dt, "results/tables/BeatAML2_glyco_classifier_pr_curve_points.tsv", sep = "\t")
safe_fwrite(metrics, "results/tables/BeatAML2_glyco_classifier_robust_metrics.tsv", sep = "\t")
safe_fwrite(boot, "results/tables/BeatAML2_glyco_classifier_bootstrap_metrics.tsv", sep = "\t")
safe_fwrite(perm, "results/tables/BeatAML2_glyco_classifier_permutation_tests.tsv", sep = "\t")
safe_fwrite(thresholds, "results/tables/BeatAML2_glyco_classifier_threshold_metrics.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Best feature set per target for manuscript ROC/PR facets
# ------------------------------------------------------------------------------

best_sets <- metrics[
  order(target, -auc),
  .SD[1],
  by = target
][, .(target, label_col, feature_set, auc, pr_auc, prevalence)]

best_roc <- merge(roc_dt, best_sets[, .(target, feature_set, auc)], by = c("target", "feature_set"))
best_pr <- merge(pr_dt, best_sets[, .(target, feature_set, pr_auc, prevalence)], by = c("target", "feature_set"))

best_roc[, facet_label := paste0(target, "\nAUC=", sprintf("%.2f", auc))]
best_pr[, facet_label := paste0(target, "\nPR-AUC=", sprintf("%.2f", pr_auc), "; prev=", sprintf("%.2f", prevalence))]

# ------------------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------------------

message_ts("Saving manuscript ROC/PR figures.")

if (nrow(best_roc) > 0) {
  p_roc_best <- ggplot(best_roc, aes(x = fpr, y = tpr)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_line(linewidth = 0.85) +
    facet_wrap(~ facet_label, ncol = 3) +
    coord_equal() +
    labs(
      x = "False-positive rate",
      y = "True-positive rate",
      title = "Best glycosylation-residual classifiers for BeatAML2 AML subtypes"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig17_BeatAML2_classifier_ROC_best_feature_sets.pdf", p_roc_best, width = 10, height = 8, useDingbats = FALSE)
  ggsave("results/figures/Fig17_BeatAML2_classifier_ROC_best_feature_sets.png", p_roc_best, width = 10, height = 8, dpi = 300)
}

if (nrow(best_pr) > 0) {
  p_pr_best <- ggplot(best_pr, aes(x = recall, y = precision)) +
    geom_line(linewidth = 0.85) +
    facet_wrap(~ facet_label, ncol = 3) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      x = "Recall",
      y = "Precision",
      title = "Precision-recall performance of best BeatAML2 glycosylation classifiers"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig18_BeatAML2_classifier_PR_best_feature_sets.pdf", p_pr_best, width = 10, height = 8, useDingbats = FALSE)
  ggsave("results/figures/Fig18_BeatAML2_classifier_PR_best_feature_sets.png", p_pr_best, width = 10, height = 8, dpi = 300)
}

if (nrow(metrics) > 0) {
  plot_metrics <- copy(metrics)
  plot_metrics[, feature_set := factor(feature_set, levels = feature_set_order)]
  plot_metrics[, feature_set_label := factor(feature_set_labels[as.character(feature_set)], levels = feature_set_labels[feature_set_order])]
  target_order <- best_sets[order(-auc), target]
  plot_metrics[, target := factor(target, levels = target_order)]

  p_aucpr <- ggplot(plot_metrics, aes(x = target, y = auc, fill = feature_set_label)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    geom_errorbar(
      aes(ymin = auc_boot_q025, ymax = auc_boot_q975),
      position = position_dodge(width = 0.8),
      width = 0.18
    ) +
    geom_hline(yintercept = 0.5, linetype = "dashed") +
    coord_cartesian(ylim = c(0.45, 1.0)) +
    labs(
      x = NULL,
      y = "ROC-AUC with bootstrap 95% CI",
      fill = "Feature set",
      title = "Cross-validated BeatAML2 classifier performance"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig19_BeatAML2_classifier_AUC_PRAUC_summary.pdf", p_aucpr, width = 11, height = 6, useDingbats = FALSE)
  ggsave("results/figures/Fig19_BeatAML2_classifier_AUC_PRAUC_summary.png", p_aucpr, width = 11, height = 6, dpi = 300)
}

if (nrow(roc_dt) > 0 && nrow(metrics) > 0) {
  roc_annot <- metrics[, .(target, feature_set, auc)]
  roc_plot <- merge(roc_dt, roc_annot, by = c("target", "feature_set"))
  roc_plot[, feature_set := factor(feature_set, levels = feature_set_order)]
  roc_plot[, feature_set_label := factor(feature_set_labels[as.character(feature_set)], levels = feature_set_labels[feature_set_order])]
  roc_plot[, facet_label := target]

  p_roc_all <- ggplot(roc_plot, aes(x = fpr, y = tpr, linetype = feature_set_label)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_line(linewidth = 0.75) +
    facet_wrap(~ facet_label, ncol = 3) +
    coord_equal() +
    labs(
      x = "False-positive rate",
      y = "True-positive rate",
      linetype = "Feature set",
      title = "ROC curves for module, driver-gene, and combined glycosylation classifiers"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/figures/Fig20_BeatAML2_classifier_ROC_all_feature_sets.pdf", p_roc_all, width = 10, height = 8, useDingbats = FALSE)
  ggsave("results/figures/Fig20_BeatAML2_classifier_ROC_all_feature_sets.png", p_roc_all, width = 10, height = 8, dpi = 300)
}

message_ts("Saved classifier ROC/PR robustness outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 21_tcga_consistency: Assess cross-cohort consistency in TCGA-LAML
# Original component: 21_validate_beataml2_signatures_in_tcga.R
# ============================================================================
.aml_stage("21_tcga_consistency", "Assess cross-cohort consistency in TCGA-LAML", local({
# ==============================================================================
# scripts/21_validate_beataml2_signatures_in_tcga.R
# TCGA-LAML validation/projection of BeatAML2 glycosylation signatures.
#
# Purpose:
#   Validate whether BeatAML2 AML-vs-normal glycosylation residual directions and
#   multivariable subtype signatures are reproducible in TCGA-LAML.
#
# This script is deliberately robust to the current TCGA state:
#   - If TCGA mutation labels are unavailable/all zero, it still performs:
#       1) module-level BeatAML2-vs-TCGA residual direction validation
#       2) projection of BeatAML2 subtype signatures into TCGA samples
#   - If usable TCGA mutation/fusion labels are later added to
#     data/processed/tcga_laml_metadata.tsv or .rds, it also performs:
#       3) TCGA label-based signature validation, Wilcoxon tests, AUCs, ROC plots
#
# Inputs:
#   results/tables/BeatAML2_glyco_residuals_long.tsv
#   results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv
#   results/tables/BeatAML2_glycogene_driver_models.tsv
#   results/tables/AML_TCGA_glyco_residuals_long.tsv
#   optional: results/tables/AML_TCGA_glyco_residuals_wide.tsv
#   optional: data/processed/tcga_laml_metadata.tsv or .rds
#
# Outputs:
#   results/tables/TCGA_validation_module_residual_direction.tsv
#   results/tables/TCGA_validation_signature_scores.tsv
#   results/tables/TCGA_validation_signature_score_tests.tsv
#   results/tables/TCGA_validation_signature_auc.tsv
#   results/tables/TCGA_validation_available_labels.tsv
#
#   results/figures/Fig21_TCGA_validation_module_direction_scatter.pdf/png
#   results/figures/Fig22_TCGA_validation_signature_score_heatmap.pdf/png
#   results/figures/Fig23_TCGA_validation_signature_score_boxplots.pdf/png [if labels]
#   results/figures/Fig24_TCGA_validation_signature_ROC.pdf/png [if labels]
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
safe_mkdir("results/tables")
safe_mkdir("results/figures")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

auc_rank <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

roc_points <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  if (length(unique(y)) < 2) {
    return(data.table(threshold = numeric(), fpr = numeric(), tpr = numeric()))
  }

  thresholds <- sort(unique(p), decreasing = TRUE)
  out <- rbindlist(lapply(thresholds, function(th) {
    pred <- as.integer(p >= th)
    tp <- sum(pred == 1 & y == 1)
    fp <- sum(pred == 1 & y == 0)
    tn <- sum(pred == 0 & y == 0)
    fn <- sum(pred == 0 & y == 1)
    sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
    data.table(threshold = th, fpr = 1 - spec, tpr = sens)
  }))

  rbind(
    data.table(threshold = Inf, fpr = 0, tpr = 0),
    out,
    data.table(threshold = -Inf, fpr = 1, tpr = 1),
    use.names = TRUE,
    fill = TRUE
  )[order(fpr, tpr)]
}

safe_wilcox_2group <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 3 || length(y) < 3) return(NA_real_)
  tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_)
}

zscore_cols <- function(mat) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  for (j in seq_len(ncol(mat))) {
    bad <- !is.finite(mat[, j])
    if (any(bad)) {
      med <- median(mat[!bad, j], na.rm = TRUE)
      if (!is.finite(med)) med <- 0
      mat[bad, j] <- med
    }
    s <- sd(mat[, j], na.rm = TRUE)
    m <- mean(mat[, j], na.rm = TRUE)
    if (!is.finite(s) || s == 0) {
      mat[, j] <- 0
    } else {
      mat[, j] <- (mat[, j] - m) / s
    }
  }
  mat
}

load_tcga_metadata <- function() {
  rds_file <- "data/processed/tcga_laml_metadata.rds"
  tsv_file <- "data/processed/tcga_laml_metadata.tsv"

  if (file.exists(rds_file)) {
    x <- readRDS(rds_file)
    x <- as.data.table(x)
  } else if (file.exists(tsv_file)) {
    x <- fread(tsv_file)
  } else {
    return(data.table())
  }

  # Create sample_id if possible.
  if (!"sample_id" %in% names(x)) {
    sample_cols <- grep("sample|barcode|submitter|case", names(x), ignore.case = TRUE, value = TRUE)
    if (length(sample_cols) > 0) {
      x[, sample_id := as.character(get(sample_cols[1]))]
    }
  }

  if ("sample_id" %in% names(x)) {
    x[, patient_id := substr(sample_id, 1, 12)]
  } else if (!"patient_id" %in% names(x)) {
    patient_cols <- grep("patient|case|submitter", names(x), ignore.case = TRUE, value = TRUE)
    if (length(patient_cols) > 0) x[, patient_id := substr(as.character(get(patient_cols[1])), 1, 12)]
  }

  x
}

label_candidates <- data.table(
  signature = c(
    "NPM1", "FLT3", "DNMT3A", "RUNX1", "TP53", "IDH1", "IDH2", "ASXL1", "CEBPA",
    "CBFB_MYH11", "PML_RARA", "RUNX1_RUNX1T1", "KMT2A"
  ),
  preferred_label_col = c(
    "mut_NPM1", "mut_FLT3", "mut_DNMT3A", "mut_RUNX1", "mut_TP53", "mut_IDH1", "mut_IDH2", "mut_ASXL1", "mut_CEBPA",
    "fusion_CBFB_MYH11", "fusion_PML_RARA", "fusion_RUNX1_RUNX1T1", "fusion_KMT2A"
  )
)

# ------------------------------------------------------------------------------
# Load BeatAML2 and TCGA residuals
# ------------------------------------------------------------------------------

beat_res_file <- "results/tables/BeatAML2_glyco_residuals_long.tsv"
beat_compact_file <- "results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv"
driver_file <- "results/tables/BeatAML2_glycogene_driver_models.tsv"

tcga_long_file <- "results/tables/AML_TCGA_glyco_residuals_long.tsv"
tcga_wide_file <- "results/tables/AML_TCGA_glyco_residuals_wide.tsv"

if (!file.exists(beat_res_file)) stop("Missing: ", beat_res_file)
if (!file.exists(beat_compact_file)) stop("Missing: ", beat_compact_file)
if (!file.exists(tcga_long_file)) stop("Missing: ", tcga_long_file, ". Run TCGA script 09 first.")

message_ts("Loading BeatAML2 and TCGA residuals.")
beat_res <- fread(beat_res_file)
compact <- fread(beat_compact_file)
tcga_long <- fread(tcga_long_file)

if (!"patient_id" %in% names(tcga_long)) {
  tcga_long[, patient_id := substr(sample_id, 1, 12)]
}

# ------------------------------------------------------------------------------
# 1. Module-level direction validation
# ------------------------------------------------------------------------------

message_ts("Comparing module-level AML-minus-normal residual directions.")

beat_module <- beat_res[
  ,
  .(
    beat_n = .N,
    beat_median = median(glyco_residual, na.rm = TRUE),
    beat_mean = mean(glyco_residual, na.rm = TRUE)
  ),
  by = module
]

tcga_module <- tcga_long[
  ,
  .(
    tcga_n = .N,
    tcga_median = median(glyco_residual, na.rm = TRUE),
    tcga_mean = mean(glyco_residual, na.rm = TRUE),
    tcga_p_vs_zero = tryCatch(wilcox.test(glyco_residual, mu = 0)$p.value, error = function(e) NA_real_)
  ),
  by = module
]
tcga_module[, tcga_fdr_vs_zero := p.adjust(tcga_p_vs_zero, method = "BH")]

module_compare <- merge(beat_module, tcga_module, by = "module", all = FALSE)
module_compare[, same_direction_median := sign(beat_median) == sign(tcga_median)]
module_compare[, abs_delta_median := abs(beat_median - tcga_median)]

if (nrow(module_compare) >= 3) {
  module_compare[, spearman_all_modules := suppressWarnings(cor(beat_median, tcga_median, method = "spearman", use = "complete.obs"))]
  module_compare[, pearson_all_modules := suppressWarnings(cor(beat_median, tcga_median, method = "pearson", use = "complete.obs"))]
} else {
  module_compare[, spearman_all_modules := NA_real_]
  module_compare[, pearson_all_modules := NA_real_]
}

module_compare <- module_compare[order(-abs(beat_median))]
safe_fwrite(module_compare, "results/tables/TCGA_validation_module_residual_direction.tsv", sep = "\t")

if (!requireNamespace("ggrepel", quietly = TRUE)) {
  install.packages("ggrepel", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(library(ggrepel))

p_dir <- ggplot(module_compare, aes(x = beat_median, y = tcga_median, label = module)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = 50) +
  labs(
    x = "BeatAML2 median AML-minus-normal residual",
    y = "TCGA-LAML median AML-minus-normal residual",
    title = "Validation of module-level glycosylation residual directions in TCGA-LAML"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

ggsave("results/figures/Fig21_TCGA_validation_module_direction_scatter.pdf", p_dir, width = 7.5, height = 6, useDingbats = FALSE)
ggsave("results/figures/Fig21_TCGA_validation_module_direction_scatter.png", p_dir, width = 7.5, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# 2. Project BeatAML2 compact subtype signatures into TCGA
# ------------------------------------------------------------------------------

message_ts("Projecting BeatAML2 subtype signatures into TCGA-LAML module residuals.")

# TCGA module residual wide matrix.
tcga_wide <- dcast(
  tcga_long,
  sample_id + patient_id ~ module,
  value.var = "glyco_residual",
  fun.aggregate = mean,
  fill = NA_real_
)

module_cols <- intersect(unique(compact$module), names(tcga_wide))
if (length(module_cols) < 3) {
  stop("Too few compact-model modules are present in TCGA residual table.")
}

# Standardize TCGA module residuals within TCGA.
tcga_mat <- as.matrix(tcga_wide[, ..module_cols])
tcga_z <- zscore_cols(tcga_mat)
rownames(tcga_z) <- tcga_wide$sample_id

# Use compact model estimates as signature weights.
weights <- compact[is.finite(estimate)]
weights[, signature := term_clean]
weights <- weights[module %in% module_cols]

score_list <- lapply(unique(weights$signature), function(sig) {
  w <- weights[signature == sig]
  mods <- intersect(w$module, module_cols)
  if (length(mods) < 2) return(NULL)
  ww <- w[match(mods, module), estimate]
  score <- as.numeric(tcga_z[, mods, drop = FALSE] %*% ww)
  data.table(
    sample_id = rownames(tcga_z),
    patient_id = substr(rownames(tcga_z), 1, 12),
    signature = sig,
    signature_score = score,
    n_modules_used = length(mods),
    sum_abs_weights = sum(abs(ww), na.rm = TRUE)
  )
})

signature_scores <- rbindlist(score_list, use.names = TRUE, fill = TRUE)

safe_fwrite(signature_scores, "results/tables/TCGA_validation_signature_scores.tsv", sep = "\t")

# Heatmap of TCGA signature scores across samples, ordered by first principal-like row sum.
score_wide <- dcast(signature_scores, sample_id + patient_id ~ signature, value.var = "signature_score")
sig_cols <- setdiff(names(score_wide), c("sample_id", "patient_id"))
plot_mat <- as.matrix(score_wide[, ..sig_cols])
rownames(plot_mat) <- score_wide$sample_id
plot_mat <- zscore_cols(plot_mat)

# Long form for ggplot heatmap.
hm <- as.data.table(plot_mat, keep.rownames = "sample_id")
hm <- melt(hm, id.vars = "sample_id", variable.name = "signature", value.name = "z_score")
sample_order <- hm[, .(mean_abs = mean(abs(z_score), na.rm = TRUE)), by = sample_id][order(-mean_abs), sample_id]
sig_order <- hm[, .(sd_score = sd(z_score, na.rm = TRUE)), by = signature][order(-sd_score), signature]
hm[, sample_id := factor(sample_id, levels = sample_order)]
hm[, signature := factor(signature, levels = rev(sig_order))]

p_hm <- ggplot(hm, aes(x = sample_id, y = signature, fill = z_score)) +
  geom_tile() +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C7342D", midpoint = 0, name = "z score") +
  labs(
    x = "TCGA-LAML samples",
    y = "BeatAML2 subtype signature",
    title = "Projection of BeatAML2 glycosylation subtype signatures into TCGA-LAML"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

ggsave("results/figures/Fig22_TCGA_validation_signature_score_heatmap.pdf", p_hm, width = 10, height = 5.5, useDingbats = FALSE)
ggsave("results/figures/Fig22_TCGA_validation_signature_score_heatmap.png", p_hm, width = 10, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------------
# 3. Optional label-based validation if TCGA labels exist
# ------------------------------------------------------------------------------

message_ts("Checking for usable TCGA mutation/fusion labels.")
tcga_meta <- load_tcga_metadata()

if (nrow(tcga_meta) > 0) {
  # Merge by sample_id if available; otherwise by patient_id.
  if ("sample_id" %in% names(tcga_meta)) {
    signature_scores <- merge(signature_scores, tcga_meta, by = "sample_id", all.x = TRUE)
  } else if ("patient_id" %in% names(tcga_meta)) {
    signature_scores <- merge(signature_scores, unique(tcga_meta, by = "patient_id"), by = "patient_id", all.x = TRUE)
  }
}

available_labels <- rbindlist(lapply(seq_len(nrow(label_candidates)), function(i) {
  sig <- label_candidates$signature[i]
  col <- label_candidates$preferred_label_col[i]
  if (!col %in% names(signature_scores)) {
    return(data.table(signature = sig, label_col = col, available = FALSE, n_positive = NA_integer_, n_negative = NA_integer_))
  }
  vals <- as.logical(signature_scores[[col]])
  data.table(
    signature = sig,
    label_col = col,
    available = TRUE,
    n_positive = sum(vals %in% TRUE, na.rm = TRUE) / max(1, uniqueN(signature_scores$signature)),
    n_negative = sum(vals %in% FALSE, na.rm = TRUE) / max(1, uniqueN(signature_scores$signature))
  )
}), use.names = TRUE, fill = TRUE)

safe_fwrite(available_labels, "results/tables/TCGA_validation_available_labels.tsv", sep = "\t")

usable_labels <- available_labels[available == TRUE & n_positive >= 5 & n_negative >= 10]

if (nrow(usable_labels) == 0) {
  message_ts("No usable TCGA mutation/fusion labels found. Skipping label-based TCGA validation.")
  # Still save an empty schema.
  safe_fwrite(data.table(), "results/tables/TCGA_validation_signature_score_tests.tsv", sep = "\t")
  safe_fwrite(data.table(), "results/tables/TCGA_validation_signature_auc.tsv", sep = "\t")
} else {
  message_ts("Running label-based TCGA validation for ", nrow(usable_labels), " signatures.")

  tests <- rbindlist(lapply(seq_len(nrow(usable_labels)), function(i) {
    sig <- usable_labels$signature[i]
    lab <- usable_labels$label_col[i]
    dt <- signature_scores[signature == sig]
    if (!lab %in% names(dt)) return(NULL)
    y <- as.logical(dt[[lab]])
    x_pos <- dt[y %in% TRUE, signature_score]
    x_neg <- dt[y %in% FALSE, signature_score]
    data.table(
      signature = sig,
      label_col = lab,
      n_positive = length(x_pos),
      n_negative = length(x_neg),
      median_positive = median(x_pos, na.rm = TRUE),
      median_negative = median(x_neg, na.rm = TRUE),
      delta_median = median(x_pos, na.rm = TRUE) - median(x_neg, na.rm = TRUE),
      p_value = safe_wilcox_2group(x_pos, x_neg),
      auc = auc_rank(as.integer(y), dt$signature_score)
    )
  }), use.names = TRUE, fill = TRUE)

  tests[, fdr := p.adjust(p_value, method = "BH")]
  tests <- tests[order(fdr, -abs(delta_median))]
  safe_fwrite(tests, "results/tables/TCGA_validation_signature_score_tests.tsv", sep = "\t")
  safe_fwrite(tests[, .(signature, label_col, n_positive, n_negative, auc, p_value, fdr)], "results/tables/TCGA_validation_signature_auc.tsv", sep = "\t")

  # Boxplots.
  box_dt <- rbindlist(lapply(seq_len(nrow(usable_labels)), function(i) {
    sig <- usable_labels$signature[i]
    lab <- usable_labels$label_col[i]
    dt <- signature_scores[signature == sig]
    if (!lab %in% names(dt)) return(NULL)
    dt[, label_status := ifelse(as.logical(get(lab)) %in% TRUE, "Positive", "Negative")]
    dt[, validation_label := paste0(sig, "\n", lab)]
    dt
  }), use.names = TRUE, fill = TRUE)

  if (nrow(box_dt) > 0) {
    p_box <- ggplot(box_dt, aes(x = label_status, y = signature_score)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.15, alpha = 0.45, size = 0.8) +
      facet_wrap(~ validation_label, scales = "free_y", ncol = 3) +
      labs(
        x = NULL,
        y = "Projected BeatAML2 glycosylation signature score",
        title = "TCGA-LAML validation of BeatAML2 subtype signature scores"
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5)
      )

    ggsave("results/figures/Fig23_TCGA_validation_signature_score_boxplots.pdf", p_box, width = 10, height = 7, useDingbats = FALSE)
    ggsave("results/figures/Fig23_TCGA_validation_signature_score_boxplots.png", p_box, width = 10, height = 7, dpi = 300)
  }

  # ROC plot.
  roc_dt <- rbindlist(lapply(seq_len(nrow(usable_labels)), function(i) {
    sig <- usable_labels$signature[i]
    lab <- usable_labels$label_col[i]
    dt <- signature_scores[signature == sig]
    if (!lab %in% names(dt)) return(NULL)
    y <- as.integer(as.logical(dt[[lab]]) %in% TRUE)
    roc <- roc_points(y, dt$signature_score)
    if (nrow(roc) == 0) return(NULL)
    roc[, signature := sig]
    roc[, label_col := lab]
    roc[, auc := auc_rank(y, dt$signature_score)]
    roc
  }), use.names = TRUE, fill = TRUE)

  if (nrow(roc_dt) > 0) {
    roc_dt[, facet_label := paste0(signature, "\nAUC=", sprintf("%.2f", auc))]
    p_roc <- ggplot(roc_dt, aes(x = fpr, y = tpr)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
      geom_line(linewidth = 0.8) +
      facet_wrap(~ facet_label, ncol = 3) +
      coord_equal() +
      labs(
        x = "False-positive rate",
        y = "True-positive rate",
        title = "TCGA-LAML ROC validation of BeatAML2 glycosylation signatures"
      ) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5)
      )

    ggsave("results/figures/Fig24_TCGA_validation_signature_ROC.pdf", p_roc, width = 10, height = 7, useDingbats = FALSE)
    ggsave("results/figures/Fig24_TCGA_validation_signature_ROC.png", p_roc, width = 10, height = 7, dpi = 300)
  }
}

message_ts("Saved TCGA validation outputs.")
message_ts("Done.")
}))

# ============================================================================
# Stage 22_tcga_labels: Import TCGA molecular labels
# Original component: 22_import_tcga_laml_cbioportal_labels.R
# ============================================================================
.aml_stage("22_tcga_labels", "Import TCGA molecular labels", local({
# ==============================================================================
# scripts/22_import_tcga_laml_cbioportal_labels.R
# Import TCGA-LAML mutation/fusion labels from cBioPortal/DataHub and make them
# usable by script 21 validation.
#
# Purpose:
#   The GDC/TCGAbiolinks expression workflow can leave TCGA mutation labels empty.
#   This script imports TCGA-LAML labels from public cBioPortal/DataHub staging
#   files, maps them to TCGA sample/patient barcodes, and updates:
#
#     data/processed/tcga_laml_metadata.tsv
#     data/processed/tcga_laml_metadata.rds
#
#   with usable columns:
#     mut_NPM1, mut_FLT3, mut_DNMT3A, mut_IDH1, mut_IDH2, mut_RUNX1,
#     mut_TP53, mut_TET2, mut_ASXL1, mut_CEBPA, mut_NRAS, mut_KRAS,
#     mut_KIT, mut_WT1,
#     fusion_CBFB_MYH11, fusion_PML_RARA, fusion_RUNX1_RUNX1T1,
#     fusion_KMT2A, fusion_DEK_NUP214, fusion_MECOM_EVI1
#
# Main outputs:
#   data/raw/tcga_laml_cbioportal/<study_id>/*
#   data/processed/tcga_laml_cbioportal_labels.tsv
#   data/processed/tcga_laml_metadata.tsv
#   data/processed/tcga_laml_metadata.rds
#   results/tables/TCGA_LAML_cbioportal_download_report.tsv
#   results/tables/TCGA_LAML_cbioportal_label_counts.tsv
#   results/tables/TCGA_LAML_cbioportal_label_source_audit.tsv
#
# Then rerun:
#   source("scripts/21_validate_beataml2_signatures_in_tcga.R")
#
# Notes:
#   - Uses cBioPortal DataHub public study folders when possible.
#   - If automatic download fails, manually download the study files from
#     cBioPortal/DataHub and place them in data/raw/tcga_laml_cbioportal/<study_id>/.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------------------------------------------------------
# Small local utilities
# ------------------------------------------------------------------------------

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  data.table::fwrite(dt, file, sep = sep)
  invisible(file)
}

is_lfs_pointer <- function(file) {
  if (!file.exists(file) || file.info(file)$size == 0) return(TRUE)
  x <- tryCatch(readLines(file, n = 3, warn = FALSE), error = function(e) character())
  any(grepl("git-lfs", x, ignore.case = TRUE)) || any(grepl("oid sha256", x, ignore.case = TRUE))
}

download_first_working <- function(urls, destfile, quiet = FALSE) {
  safe_mkdir(dirname(destfile))
  if (file.exists(destfile) && file.info(destfile)$size > 0 && !is_lfs_pointer(destfile)) {
    return(TRUE)
  }
  if (file.exists(destfile)) unlink(destfile)

  for (u in urls) {
    ok <- tryCatch({
      utils::download.file(u, destfile = destfile, mode = "wb", quiet = quiet)
      file.exists(destfile) && file.info(destfile)$size > 0 && !is_lfs_pointer(destfile)
    }, error = function(e) FALSE)

    if (isTRUE(ok)) return(TRUE)
    if (file.exists(destfile)) unlink(destfile)
  }
  FALSE
}

clean_names <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  make.unique(x)
}

clean_gene <- function(x) {
  x <- as.character(x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\..*$", "", x)
  toupper(trimws(x))
}

extract_tcga_patient <- function(x) {
  x <- as.character(x)
  out <- substr(x, 1, 12)
  out[!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", out)] <- NA_character_
  out
}

read_cbio_tsv <- function(file) {
  if (!file.exists(file) || is_lfs_pointer(file)) return(data.table())
  dt <- tryCatch(
    data.table::fread(file, comment.char = "#", fill = TRUE, quote = "", na.strings = c("", "NA", "N/A", "NaN", "[Not Available]", "Not Available")),
    error = function(e) data.table()
  )
  if (nrow(dt) == 0 && file.exists(file)) {
    dt <- tryCatch(
      data.table::fread(file, fill = TRUE, quote = "", na.strings = c("", "NA", "N/A", "NaN", "[Not Available]", "Not Available")),
      error = function(e) data.table()
    )
  }
  dt
}

positive_value <- function(x) {
  x0 <- trimws(as.character(x))
  xl <- tolower(x0)
  xl[is.na(xl)] <- ""

  neg <- xl %in% c(
    "", "na", "n/a", "nan", "not available", "unknown", "not reported",
    "negative", "neg", "no", "n", "false", "0",
    "wt", "wildtype", "wild-type", "none", "not mutated", "unmutated",
    "normal", "absent"
  )

  pos_words <- grepl("positive|mutated|mutation|variant|altered|present|yes|detected|itd|tkd|biallelic|monoallelic|mono|bi|fusion|rearranged", xl)

  # Variant-like strings such as p.R882H, R882H, c.123A>G.
  variant_like <- grepl("(^p\\.|[A-Z][0-9]+[A-Z*]|c\\.[0-9]+|fs|del|ins|dup|splice|stop|nonsense|missense)", x0, ignore.case = TRUE)

  (!neg) & (pos_words | variant_like | nchar(x0) > 2)
}

has_pattern <- function(x, pattern) {
  x <- toupper(as.character(x))
  x[is.na(x)] <- ""
  grepl(pattern, x, perl = TRUE)
}

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

safe_mkdir("data/raw/tcga_laml_cbioportal")
safe_mkdir("data/processed")
safe_mkdir("results/tables")

study_ids <- c("laml_tcga_pub", "aml_tcga_gdc")

candidate_files <- c(
  "data_mutations.txt",
  "data_mutations_extended.txt",
  "data_clinical_sample.txt",
  "data_clinical_patient.txt",
  "data_sv.txt",
  "data_structural_variants.txt",
  "data_fusions.txt",
  "data_cna.txt",
  "case_lists/cases_all.txt",
  "meta_study.txt"
)

genes <- c(
  "NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2", "RUNX1", "TP53",
  "TET2", "ASXL1", "CEBPA", "NRAS", "KRAS", "KIT", "WT1"
)

fusion_labels <- c(
  "CBFB_MYH11",
  "PML_RARA",
  "RUNX1_RUNX1T1",
  "KMT2A",
  "DEK_NUP214",
  "MECOM_EVI1"
)

# ------------------------------------------------------------------------------
# Download cBioPortal DataHub study files
# ------------------------------------------------------------------------------

message_ts("Downloading cBioPortal/DataHub TCGA-LAML files if not already present.")

download_report <- rbindlist(lapply(study_ids, function(study) {
  rbindlist(lapply(candidate_files, function(fname) {
    dest <- file.path("data/raw/tcga_laml_cbioportal", study, fname)
    urls <- c(
      paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/", study, "/", fname),
      paste0("https://raw.githubusercontent.com/cBioPortal/datahub/master/public/", study, "/", fname)
    )
    ok <- download_first_working(urls, destfile = dest, quiet = TRUE)
    data.table(
      study_id = study,
      file = fname,
      path = dest,
      downloaded_or_present = ok,
      size_bytes = if (file.exists(dest)) file.info(dest)$size else NA_real_,
      lfs_pointer = if (file.exists(dest)) is_lfs_pointer(dest) else NA
    )
  }))
}), use.names = TRUE, fill = TRUE)

safe_fwrite(download_report, "results/tables/TCGA_LAML_cbioportal_download_report.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Parse mutation files
# ------------------------------------------------------------------------------

message_ts("Parsing cBioPortal mutation, clinical, and structural-variant files.")

mutation_labels <- list()
clinical_tables <- list()
sv_tables <- list()
source_audit <- list()

for (study in study_ids) {
  study_dir <- file.path("data/raw/tcga_laml_cbioportal", study)

  # Mutations
  mut_files <- file.path(study_dir, c("data_mutations.txt", "data_mutations_extended.txt"))
  for (mf in mut_files[file.exists(mut_files)]) {
    mut <- read_cbio_tsv(mf)
    if (nrow(mut) == 0) next
    setnames(mut, names(mut), clean_names(names(mut)))

    gene_col <- intersect(c("Hugo_Symbol", "HUGO_SYMBOL", "Gene", "gene", "SYMBOL", "Symbol"), names(mut))[1]
    sample_col <- intersect(c("Tumor_Sample_Barcode", "Sample_ID", "SAMPLE_ID", "sample_id", "Tumor_Sample"), names(mut))[1]

    if (!is.na(gene_col) && !is.na(sample_col)) {
      tmp <- mut[
        ,
        .(
          sample_id_cbio = as.character(get(sample_col)),
          patient_id = extract_tcga_patient(get(sample_col)),
          gene = clean_gene(get(gene_col))
        )
      ]
      tmp <- tmp[!is.na(patient_id) & gene %in% genes]
      if (nrow(tmp) > 0) {
        mutation_labels[[length(mutation_labels) + 1L]] <- tmp[, .(study_id = study, sample_id_cbio, patient_id, gene, source = basename(mf))]
        source_audit[[length(source_audit) + 1L]] <- data.table(study_id = study, source = basename(mf), label_type = "mutation_file", n_rows = nrow(tmp))
      }
    }
  }

  # Clinical sample / patient
  clinical_files <- file.path(study_dir, c("data_clinical_sample.txt", "data_clinical_patient.txt"))
  for (cf in clinical_files[file.exists(clinical_files)]) {
    clin <- read_cbio_tsv(cf)
    if (nrow(clin) == 0) next
    setnames(clin, names(clin), clean_names(names(clin)))

    if (!"PATIENT_ID" %in% names(clin)) {
      pid_col <- intersect(c("Patient_ID", "patient_id", "CASE_ID", "Case_ID"), names(clin))[1]
      if (!is.na(pid_col)) setnames(clin, pid_col, "PATIENT_ID")
    }
    if (!"SAMPLE_ID" %in% names(clin)) {
      sid_col <- intersect(c("Sample_ID", "sample_id", "Tumor_Sample_Barcode"), names(clin))[1]
      if (!is.na(sid_col)) setnames(clin, sid_col, "SAMPLE_ID")
    }

    if ("PATIENT_ID" %in% names(clin)) {
      clin[, patient_id := extract_tcga_patient(PATIENT_ID)]
    } else if ("SAMPLE_ID" %in% names(clin)) {
      clin[, patient_id := extract_tcga_patient(SAMPLE_ID)]
    } else {
      next
    }

    clin <- clin[!is.na(patient_id)]
    if (nrow(clin) > 0) {
      clin[, study_id := study]
      clin[, source_file := basename(cf)]
      clinical_tables[[length(clinical_tables) + 1L]] <- clin
      source_audit[[length(source_audit) + 1L]] <- data.table(study_id = study, source = basename(cf), label_type = "clinical_file", n_rows = nrow(clin))
    }
  }

  # Structural variants / fusions
  sv_files <- file.path(study_dir, c("data_sv.txt", "data_structural_variants.txt", "data_fusions.txt"))
  for (sf in sv_files[file.exists(sv_files)]) {
    sv <- read_cbio_tsv(sf)
    if (nrow(sv) == 0) next
    setnames(sv, names(sv), clean_names(names(sv)))

    sample_col <- intersect(c("Sample_ID", "SAMPLE_ID", "sample_id", "Tumor_Sample_Barcode", "Tumor_Sample"), names(sv))[1]
    patient_col <- intersect(c("Patient_ID", "PATIENT_ID", "patient_id"), names(sv))[1]

    if (!is.na(sample_col)) {
      sv[, patient_id := extract_tcga_patient(get(sample_col))]
    } else if (!is.na(patient_col)) {
      sv[, patient_id := extract_tcga_patient(get(patient_col))]
    } else {
      next
    }

    sv <- sv[!is.na(patient_id)]
    if (nrow(sv) > 0) {
      sv[, study_id := study]
      sv[, source_file := basename(sf)]
      sv_tables[[length(sv_tables) + 1L]] <- sv
      source_audit[[length(source_audit) + 1L]] <- data.table(study_id = study, source = basename(sf), label_type = "structural_variant_file", n_rows = nrow(sv))
    }
  }
}

mutation_dt <- rbindlist(mutation_labels, use.names = TRUE, fill = TRUE)
clinical_dt <- rbindlist(clinical_tables, use.names = TRUE, fill = TRUE)
sv_dt <- rbindlist(sv_tables, use.names = TRUE, fill = TRUE)
audit_dt <- rbindlist(source_audit, use.names = TRUE, fill = TRUE)
safe_fwrite(audit_dt, "results/tables/TCGA_LAML_cbioportal_label_source_audit.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# Build patient-level labels
# ------------------------------------------------------------------------------

# Determine target TCGA samples from the existing TCGA residual table if available.
tcga_res_file <- "results/tables/AML_TCGA_glyco_residuals_long.tsv"
if (file.exists(tcga_res_file)) {
  tcga_samples <- unique(fread(tcga_res_file, select = "sample_id")$sample_id)
  target_patients <- unique(extract_tcga_patient(tcga_samples))
  target_patients <- target_patients[!is.na(target_patients)]
} else {
  tcga_samples <- character()
  target_patients <- unique(c(mutation_dt$patient_id, clinical_dt$patient_id, sv_dt$patient_id))
  target_patients <- target_patients[!is.na(target_patients)]
}

labels <- data.table(patient_id = sort(unique(target_patients)))

for (g in genes) {
  labels[, paste0("mut_", g) := FALSE]
}
for (f in fusion_labels) {
  labels[, paste0("fusion_", f) := FALSE]
}

label_source_records <- list()

# Mutation-file labels
if (nrow(mutation_dt) > 0) {
  for (g in genes) {
    pids <- unique(mutation_dt[gene == g, patient_id])
    labels[patient_id %in% pids, paste0("mut_", g) := TRUE]
    if (length(pids) > 0) {
      label_source_records[[length(label_source_records) + 1L]] <- data.table(
        label = paste0("mut_", g),
        source_type = "mutation_file",
        n_positive = length(intersect(pids, labels$patient_id))
      )
    }
  }
}

# Clinical labels
if (nrow(clinical_dt) > 0) {
  # Collapse all clinical rows per patient into one text blob for fusion/cytogenetic parsing.
  clinical_dt[, row_text := do.call(paste, c(.SD, sep = " | ")), .SDcols = names(clinical_dt)]
  clinical_patient_text <- clinical_dt[
    ,
    .(clinical_text = paste(unique(row_text), collapse = " | ")),
    by = patient_id
  ]

  # Gene-specific clinical columns. Use column name to find likely mutation-status fields.
  for (g in genes) {
    gene_cols <- grep(g, names(clinical_dt), ignore.case = TRUE, value = TRUE)
    gene_cols <- setdiff(gene_cols, c("patient_id", "study_id", "source_file", "row_text"))
    if (length(gene_cols) == 0) next

    gflags <- clinical_dt[
      ,
      .(clinical_positive = any(vapply(.SD, function(v) any(positive_value(v), na.rm = TRUE), logical(1)))),
      by = patient_id,
      .SDcols = gene_cols
    ]
    pids <- gflags[clinical_positive == TRUE, patient_id]
    labels[patient_id %in% pids, paste0("mut_", g) := TRUE]
    if (length(pids) > 0) {
      label_source_records[[length(label_source_records) + 1L]] <- data.table(
        label = paste0("mut_", g),
        source_type = "clinical_gene_column",
        n_positive = length(intersect(pids, labels$patient_id))
      )
    }
  }

  # Special FLT3 ITD/TKD columns/clinical text
  flt3_cols <- grep("FLT3|ITD|TKD", names(clinical_dt), ignore.case = TRUE, value = TRUE)
  flt3_cols <- setdiff(flt3_cols, c("patient_id", "study_id", "source_file", "row_text"))
  if (length(flt3_cols) > 0) {
    flt3_flags <- clinical_dt[
      ,
      .(positive = any(vapply(.SD, function(v) any(positive_value(v), na.rm = TRUE), logical(1)))),
      by = patient_id,
      .SDcols = flt3_cols
    ]
    labels[patient_id %in% flt3_flags[positive == TRUE, patient_id], mut_FLT3 := TRUE]
  }

  # Clinical fusion/cytogenetic text
  clinical_patient_text[, fusion_CBFB_MYH11 := has_pattern(clinical_text, "CBFB.?MYH11|INV\\(16\\)|T\\(16;16\\)")]
  clinical_patient_text[, fusion_PML_RARA := has_pattern(clinical_text, "PML.?RARA|T\\(15;17\\)|PROMYELOCYTIC|APL")]
  clinical_patient_text[, fusion_RUNX1_RUNX1T1 := has_pattern(clinical_text, "RUNX1.?RUNX1T1|AML1.?ETO|T\\(8;21\\)")]
  clinical_patient_text[, fusion_KMT2A := has_pattern(clinical_text, "KMT2A|MLL|11Q23|T\\(9;11\\)|T\\(11;")]
  clinical_patient_text[, fusion_DEK_NUP214 := has_pattern(clinical_text, "DEK.?NUP214|T\\(6;9\\)")]
  clinical_patient_text[, fusion_MECOM_EVI1 := has_pattern(clinical_text, "MECOM|EVI1|INV\\(3\\)|T\\(3;3\\)")]

  for (f in fusion_labels) {
    col <- paste0("fusion_", f)
    pids <- clinical_patient_text[get(col) == TRUE, patient_id]
    labels[patient_id %in% pids, (col) := TRUE]
    if (length(pids) > 0) {
      label_source_records[[length(label_source_records) + 1L]] <- data.table(
        label = col,
        source_type = "clinical_text",
        n_positive = length(intersect(pids, labels$patient_id))
      )
    }
  }
}

# Structural-variant/fusion labels
if (nrow(sv_dt) > 0) {
  sv_dt[, sv_text := do.call(paste, c(.SD, sep = " | ")), .SDcols = names(sv_dt)]
  sv_patient_text <- sv_dt[
    ,
    .(sv_text = paste(unique(sv_text), collapse = " | ")),
    by = patient_id
  ]

  sv_patient_text[, fusion_CBFB_MYH11 := has_pattern(sv_text, "CBFB.?MYH11|INV\\(16\\)|T\\(16;16\\)")]
  sv_patient_text[, fusion_PML_RARA := has_pattern(sv_text, "PML.?RARA|T\\(15;17\\)")]
  sv_patient_text[, fusion_RUNX1_RUNX1T1 := has_pattern(sv_text, "RUNX1.?RUNX1T1|AML1.?ETO|T\\(8;21\\)")]
  sv_patient_text[, fusion_KMT2A := has_pattern(sv_text, "KMT2A|MLL|11Q23|T\\(9;11\\)|T\\(11;")]
  sv_patient_text[, fusion_DEK_NUP214 := has_pattern(sv_text, "DEK.?NUP214|T\\(6;9\\)")]
  sv_patient_text[, fusion_MECOM_EVI1 := has_pattern(sv_text, "MECOM|EVI1|INV\\(3\\)|T\\(3;3\\)")]

  for (f in fusion_labels) {
    col <- paste0("fusion_", f)
    pids <- sv_patient_text[get(col) == TRUE, patient_id]
    labels[patient_id %in% pids, (col) := TRUE]
    if (length(pids) > 0) {
      label_source_records[[length(label_source_records) + 1L]] <- data.table(
        label = col,
        source_type = "structural_variant_text",
        n_positive = length(intersect(pids, labels$patient_id))
      )
    }
  }
}

# ------------------------------------------------------------------------------
# Expand labels to existing TCGA samples and update metadata
# ------------------------------------------------------------------------------

if (length(tcga_samples) > 0) {
  sample_labels <- data.table(
    sample_id = tcga_samples,
    patient_id = extract_tcga_patient(tcga_samples)
  )
  sample_labels <- merge(sample_labels, labels, by = "patient_id", all.x = TRUE)
} else {
  sample_labels <- copy(labels)
  sample_labels[, sample_id := patient_id]
}

# Replace NA logical flags by FALSE.
label_cols <- c(paste0("mut_", genes), paste0("fusion_", fusion_labels))
for (cc in label_cols) {
  if (!cc %in% names(sample_labels)) sample_labels[, (cc) := FALSE]
  sample_labels[is.na(get(cc)), (cc) := FALSE]
}

safe_fwrite(sample_labels, "data/processed/tcga_laml_cbioportal_labels.tsv", sep = "\t")

# Merge into existing metadata if available.
metadata_rds <- "data/processed/tcga_laml_metadata.rds"
metadata_tsv <- "data/processed/tcga_laml_metadata.tsv"

if (file.exists(metadata_rds)) {
  meta <- as.data.table(readRDS(metadata_rds))
} else if (file.exists(metadata_tsv)) {
  meta <- fread(metadata_tsv)
} else {
  meta <- data.table()
}

if (nrow(meta) == 0) {
  meta <- copy(sample_labels)
} else {
  if (!"sample_id" %in% names(meta)) {
    sample_col <- grep("sample|barcode|submitter", names(meta), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(sample_col)) {
      meta[, sample_id := as.character(get(sample_col))]
    }
  }
  if (!"patient_id" %in% names(meta)) {
    if ("sample_id" %in% names(meta)) {
      meta[, patient_id := extract_tcga_patient(sample_id)]
    } else {
      patient_col <- grep("patient|case|submitter", names(meta), ignore.case = TRUE, value = TRUE)[1]
      if (!is.na(patient_col)) meta[, patient_id := extract_tcga_patient(get(patient_col))]
    }
  }

  # If metadata sample IDs are not TCGA aliquot barcodes, merge by patient.
  merge_key <- if ("sample_id" %in% names(meta) && length(intersect(meta$sample_id, sample_labels$sample_id)) >= 5) {
    "sample_id"
  } else {
    "patient_id"
  }

  # Drop old label columns to avoid retaining all-zero labels.
  meta[, intersect(label_cols, names(meta)) := NULL]

  label_subset <- unique(sample_labels[, c(merge_key, label_cols), with = FALSE])
  meta <- merge(meta, label_subset, by = merge_key, all.x = TRUE)

  for (cc in label_cols) {
    if (!cc %in% names(meta)) meta[, (cc) := FALSE]
    meta[is.na(get(cc)), (cc) := FALSE]
  }
}

# Make a backup before overwrite.
if (file.exists(metadata_tsv)) {
  backup_tsv <- paste0(metadata_tsv, ".before_cbioportal_labels_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".bak")
  file.copy(metadata_tsv, backup_tsv, overwrite = FALSE)
}
if (file.exists(metadata_rds)) {
  backup_rds <- paste0(metadata_rds, ".before_cbioportal_labels_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".bak")
  file.copy(metadata_rds, backup_rds, overwrite = FALSE)
}

safe_fwrite(meta, metadata_tsv, sep = "\t")
saveRDS(meta, metadata_rds)

# Counts and audit tables.
counts <- rbindlist(lapply(label_cols, function(cc) {
  data.table(
    label = cc,
    n_positive_sample_level = sum(as.logical(sample_labels[[cc]]) %in% TRUE, na.rm = TRUE),
    n_total_sample_level = nrow(sample_labels),
    n_positive_metadata = if (cc %in% names(meta)) sum(as.logical(meta[[cc]]) %in% TRUE, na.rm = TRUE) else NA_integer_,
    n_total_metadata = nrow(meta)
  )
}), use.names = TRUE, fill = TRUE)

safe_fwrite(counts, "results/tables/TCGA_LAML_cbioportal_label_counts.tsv", sep = "\t")

source_records <- rbindlist(label_source_records, use.names = TRUE, fill = TRUE)
if (nrow(source_records) == 0) source_records <- data.table(label = character(), source_type = character(), n_positive = integer())
safe_fwrite(source_records, "results/tables/TCGA_LAML_cbioportal_label_source_contributions.tsv", sep = "\t")

message_ts("TCGA cBioPortal label import complete.")
message_ts("Label counts:")
print(counts[order(-n_positive_sample_level)])

message_ts("Next step:")
message_ts("source('scripts/21_validate_beataml2_signatures_in_tcga.R')")
}))

# ============================================================================
# Stage 22b_tcga_label_fix: Harmonize TCGA molecular labels
# Original component: 22b_fix_tcga_laml_cbioportal_metadata_merge.R
# ============================================================================
.aml_stage("22b_tcga_label_fix", "Harmonize TCGA molecular labels", local({
# ==============================================================================
# scripts/22b_fix_tcga_laml_cbioportal_metadata_merge.R
# Fix TCGA-LAML cBioPortal label merge after script 22.
#
# Problem fixed:
#   Script 22 may correctly create sample-level labels in:
#       data/processed/tcga_laml_cbioportal_labels.tsv
#   but fail to merge them into:
#       data/processed/tcga_laml_metadata.tsv / .rds
#   if the existing metadata sample IDs use a different identifier format.
#
# This script makes the cBioPortal label table the canonical TCGA validation
# metadata source, while preserving the previous metadata as backups.
#
# Run after:
#   source("scripts/22_import_tcga_laml_cbioportal_labels.R")
#
# Then rerun:
#   source("scripts/21_validate_beataml2_signatures_in_tcga.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  fwrite(dt, file, sep = sep)
  invisible(file)
}

extract_tcga_patient <- function(x) {
  x <- as.character(x)
  out <- substr(x, 1, 12)
  out[!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", out)] <- NA_character_
  out
}

safe_mkdir("data/processed")
safe_mkdir("results/tables")

label_file <- "data/processed/tcga_laml_cbioportal_labels.tsv"
metadata_tsv <- "data/processed/tcga_laml_metadata.tsv"
metadata_rds <- "data/processed/tcga_laml_metadata.rds"
residual_file <- "results/tables/AML_TCGA_glyco_residuals_long.tsv"

if (!file.exists(label_file)) {
  stop(
    "Missing ", label_file, ". Run source('scripts/22_import_tcga_laml_cbioportal_labels.R') first."
  )
}

message_ts("Loading cBioPortal TCGA-LAML labels: ", label_file)
labels <- fread(label_file)

if (!"sample_id" %in% names(labels)) {
  stop("Label file lacks sample_id column: ", label_file)
}
if (!"patient_id" %in% names(labels)) {
  labels[, patient_id := extract_tcga_patient(sample_id)]
}

label_cols <- grep("^(mut_|fusion_)", names(labels), value = TRUE)
if (length(label_cols) == 0) {
  stop("No mut_* or fusion_* columns found in label file.")
}

# Normalize label columns to logical.
for (cc in label_cols) {
  labels[, (cc) := as.logical(get(cc)) %in% TRUE]
}

# Restrict and order to TCGA residual samples if available.
if (file.exists(residual_file)) {
  residual_samples <- unique(fread(residual_file, select = "sample_id")$sample_id)
  residual_dt <- data.table(
    sample_id = residual_samples,
    patient_id = extract_tcga_patient(residual_samples)
  )
  labels <- merge(
    residual_dt,
    labels[, c("sample_id", "patient_id", label_cols), with = FALSE],
    by = c("sample_id", "patient_id"),
    all.x = TRUE
  )

  # If sample-level merge fails, fall back to patient-level merge.
  if (sum(rowSums(as.data.frame(labels[, ..label_cols]), na.rm = TRUE) > 0, na.rm = TRUE) == 0) {
    message_ts("Sample-level merge gave no positives; retrying patient-level merge.")
    labels <- merge(
      residual_dt,
      unique(labels[, c("patient_id", label_cols), with = FALSE], by = "patient_id"),
      by = "patient_id",
      all.x = TRUE
    )
  }
}

# Replace missing label values by FALSE.
for (cc in label_cols) {
  if (!cc %in% names(labels)) labels[, (cc) := FALSE]
  labels[is.na(get(cc)), (cc) := FALSE]
}

# Load old metadata only to preserve extra columns if there is a real matching key.
old_meta <- data.table()
if (file.exists(metadata_rds)) {
  old_meta <- as.data.table(readRDS(metadata_rds))
} else if (file.exists(metadata_tsv)) {
  old_meta <- fread(metadata_tsv)
}

# Backup old metadata.
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
if (file.exists(metadata_tsv)) {
  file.copy(metadata_tsv, paste0(metadata_tsv, ".before_22b_fix_", stamp, ".bak"), overwrite = FALSE)
}
if (file.exists(metadata_rds)) {
  file.copy(metadata_rds, paste0(metadata_rds, ".before_22b_fix_", stamp, ".bak"), overwrite = FALSE)
}

# Canonical validation metadata starts from labels so script 21 can merge by sample_id.
canonical <- unique(labels, by = "sample_id")

# Try to append old metadata columns without disturbing canonical labels.
if (nrow(old_meta) > 0) {
  if (!"sample_id" %in% names(old_meta)) {
    sample_col <- grep("sample|barcode|submitter", names(old_meta), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(sample_col)) old_meta[, sample_id := as.character(get(sample_col))]
  }
  if (!"patient_id" %in% names(old_meta)) {
    if ("sample_id" %in% names(old_meta)) {
      old_meta[, patient_id := extract_tcga_patient(sample_id)]
    } else {
      patient_col <- grep("patient|case|submitter", names(old_meta), ignore.case = TRUE, value = TRUE)[1]
      if (!is.na(patient_col)) old_meta[, patient_id := extract_tcga_patient(get(patient_col))]
    }
  }

  # Remove old label columns to prevent all-zero stale values.
  old_meta[, intersect(label_cols, names(old_meta)) := NULL]

  # Merge extra metadata only if there is overlap.
  if ("sample_id" %in% names(old_meta) && length(intersect(canonical$sample_id, old_meta$sample_id)) >= 5) {
    extra_cols <- setdiff(names(old_meta), names(canonical))
    if (length(extra_cols) > 0) {
      canonical <- merge(
        canonical,
        unique(old_meta[, c("sample_id", extra_cols), with = FALSE], by = "sample_id"),
        by = "sample_id",
        all.x = TRUE
      )
    }
  } else if ("patient_id" %in% names(old_meta) && length(intersect(canonical$patient_id, old_meta$patient_id)) >= 5) {
    extra_cols <- setdiff(names(old_meta), names(canonical))
    if (length(extra_cols) > 0) {
      canonical <- merge(
        canonical,
        unique(old_meta[, c("patient_id", extra_cols), with = FALSE], by = "patient_id"),
        by = "patient_id",
        all.x = TRUE
      )
    }
  } else {
    message_ts("Old metadata did not share sample_id/patient_id with cBioPortal labels; saving labels as canonical metadata.")
  }
}

# Ensure labels remain logical after any merge.
for (cc in label_cols) {
  canonical[, (cc) := as.logical(get(cc)) %in% TRUE]
}

# Write canonical metadata.
safe_fwrite(canonical, metadata_tsv, sep = "\t")
saveRDS(canonical, metadata_rds)

counts <- rbindlist(lapply(label_cols, function(cc) {
  data.table(
    label = cc,
    n_positive_metadata = sum(as.logical(canonical[[cc]]) %in% TRUE, na.rm = TRUE),
    n_total_metadata = nrow(canonical)
  )
}), use.names = TRUE, fill = TRUE)

safe_fwrite(counts, "results/tables/TCGA_LAML_cbioportal_label_counts_after_22b_fix.tsv", sep = "\t")

message_ts("Fixed TCGA metadata label merge.")
print(counts[order(-n_positive_metadata)])

# The next validation stage is included directly below.
}))

# ============================================================================
# Stage 23_integration: Integrate core manuscript outputs
# Original component: 23_integrate_final_manuscript_outputs.R
# ============================================================================
.aml_stage("23_integration", "Integrate core manuscript outputs", local({
# ==============================================================================
# scripts/23_integrate_final_manuscript_outputs.R
# v3 patch: recovers classifier n_features when script 20 robust metrics omit it.
# v2 patch: fixes evidence_tier parenthesis error by using data.table::fcase().
# Final integration of GlycoBM / BeatAML2 / TCGA AML glycosylation analyses.
#
# Purpose:
#   Create manuscript-ready integrated tables and figures from completed outputs:
#     - BeatAML2 AML-minus-normal module residuals
#     - BeatAML2 multivariable mutation/fusion signatures
#     - BeatAML2 glycogene driver models
#     - BeatAML2 classifier ROC/PR robustness
#     - TCGA-LAML external validation
#
# Main outputs:
#   results/final_tables/Table_1_AML_vs_normal_module_residuals_BeatAML2_TCGA.tsv
#   results/final_tables/Table_2_BeatAML2_independent_subtype_module_signatures.tsv
#   results/final_tables/Table_3_BeatAML2_glycogene_driver_summary.tsv
#   results/final_tables/Table_4_BeatAML2_classifier_performance.tsv
#   results/final_tables/Table_5_TCGA_external_validation.tsv
#   results/final_tables/Table_6_integrated_signature_evidence_tiers.tsv
#   results/final_tables/Supplementary_Table_integrated_all_signatures_long.tsv
#
#   results/final_figures/Fig_Final_1_AML_vs_normal_module_residuals_BeatAML2_TCGA.pdf/png
#   results/final_figures/Fig_Final_2_BeatAML2_independent_subtype_module_heatmap.pdf/png
#   results/final_figures/Fig_Final_3_BeatAML2_top_glycogene_driver_dotplot.pdf/png
#   results/final_figures/Fig_Final_4_Classifier_and_TCGA_validation_summary.pdf/png
#   results/final_figures/Fig_Final_5_Integrated_signature_evidence_heatmap.pdf/png
#
# Run:
#   source("scripts/23_integrate_final_manuscript_outputs.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# Local utilities
# ------------------------------------------------------------------------------

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  data.table::fwrite(dt, file, sep = sep)
  invisible(file)
}

read_optional <- function(file) {
  if (!file.exists(file)) {
    warning("Missing optional file: ", file)
    return(data.table())
  }
  data.table::fread(file)
}

p_stars <- function(fdr) {
  fifelse(is.finite(fdr) & fdr < 0.001, "***",
  fifelse(is.finite(fdr) & fdr < 0.01, "**",
  fifelse(is.finite(fdr) & fdr < 0.05, "*", "")))
}

clean_signature_name <- function(x) {
  x <- as.character(x)
  x <- sub("_mut$", "", x)
  x <- sub("^mut_", "", x)
  x <- sub("^fusion_", "", x)
  x
}

feature_set_label <- function(x) {
  d <- c(
    module_residuals = "Modules",
    target_driver_gene_residuals = "Driver genes",
    module_plus_driver_gene_residuals = "Modules + drivers"
  )
  out <- d[as.character(x)]
  out[is.na(out)] <- as.character(x[is.na(out)])
  unname(out)
}

pretty_module <- function(x) {
  x <- gsub("_", " ", x)
  x <- gsub("GLYCOSPHINGOLIPID GANGLIOSIDE", "Glycosphingolipid/ganglioside", x)
  x <- gsub("SELECTIN LIGAND SLEX", "Selectin ligand/sLeX", x)
  x <- gsub("N GLYCAN", "N-glycan", x)
  x <- gsub("O GLCNAC", "O-GlcNAc", x)
  x <- tools::toTitleCase(tolower(x))
  x <- gsub("Slex", "sLeX", x)
  x <- gsub("Glcnac", "GlcNAc", x)
  x
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  min(x)
}

safe_first <- function(x) {
  if (length(x) == 0) return(NA_character_)
  as.character(x[1])
}

safe_collapse <- function(x, n = 5) {
  x <- unique(as.character(na.omit(x)))
  x <- x[x != ""]
  if (length(x) == 0) return(NA_character_)
  paste(head(x, n), collapse = "; ")
}

# ------------------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------------------

safe_mkdir("results/final_tables")
safe_mkdir("results/final_figures")

files <- list(
  beat_residuals = "results/tables/BeatAML2_glyco_residuals_long.tsv",
  tcga_module_validation = "results/tables/TCGA_validation_module_residual_direction.tsv",
  compact_models = "results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv",
  driver_models = "results/tables/BeatAML2_glycogene_driver_models.tsv",
  driver_top = "results/tables/BeatAML2_glycogene_driver_top_by_signature.tsv",
  driver_summary = "results/tables/BeatAML2_glycogene_driver_signature_summary.tsv",
  classifier_metrics = "results/tables/BeatAML2_glyco_classifier_robust_metrics.tsv",
  classifier_sample_predictions = "results/tables/BeatAML2_glyco_classifier_sample_mean_predictions.tsv",
  classifier_auc_summary = "results/tables/BeatAML2_glyco_classifier_auc_summary.tsv",
  classifier_features = "results/tables/BeatAML2_glyco_classifier_selected_features.tsv",
  tcga_auc = "results/tables/TCGA_validation_signature_auc.tsv",
  tcga_tests = "results/tables/TCGA_validation_signature_score_tests.tsv"
)

# ------------------------------------------------------------------------------
# Load inputs
# ------------------------------------------------------------------------------

message_ts("Loading integrated analysis inputs.")

beat_res <- read_optional(files$beat_residuals)
tcga_module <- read_optional(files$tcga_module_validation)
compact <- read_optional(files$compact_models)
drivers <- read_optional(files$driver_models)
driver_top <- read_optional(files$driver_top)
driver_summary <- read_optional(files$driver_summary)
clf <- read_optional(files$classifier_metrics)
clf_sample_predictions <- read_optional(files$classifier_sample_predictions)
clf_auc_summary <- read_optional(files$classifier_auc_summary)
clf_features <- read_optional(files$classifier_features)
tcga_auc <- read_optional(files$tcga_auc)
tcga_tests <- read_optional(files$tcga_tests)

# Normalize names for downstream.
if (nrow(compact) > 0) {
  if (!"term_clean" %in% names(compact)) compact[, term_clean := clean_signature_name(term)]
  compact[, signature := term_clean]
}

if (nrow(clf) > 0) {
  clf[, signature := clean_signature_name(target)]
  if (!"auc" %in% names(clf) && "auc_overall" %in% names(clf)) setnames(clf, "auc_overall", "auc")
  clf[, feature_set_pretty := feature_set_label(feature_set)]
}

if (nrow(tcga_auc) > 0) {
  tcga_auc[, signature := clean_signature_name(signature)]
}

if (nrow(drivers) > 0) {
  if (!"term_clean" %in% names(drivers)) drivers[, term_clean := clean_signature_name(target_term)]
  drivers[, signature_name := term_clean]
}

# ------------------------------------------------------------------------------
# Table 1: AML-vs-normal module residuals in BeatAML2 and TCGA
# ------------------------------------------------------------------------------

message_ts("Creating Table 1: AML-vs-normal module residuals.")

beat_module <- data.table()
if (nrow(beat_res) > 0) {
  beat_module <- beat_res[
    ,
    .(
      beataml2_n = .N,
      beataml2_median_residual = median(glyco_residual, na.rm = TRUE),
      beataml2_mean_residual = mean(glyco_residual, na.rm = TRUE),
      beataml2_sd_residual = sd(glyco_residual, na.rm = TRUE),
      beataml2_p_vs_zero = tryCatch(wilcox.test(glyco_residual, mu = 0)$p.value, error = function(e) NA_real_)
    ),
    by = module
  ]
  beat_module[, beataml2_fdr_vs_zero := p.adjust(beataml2_p_vs_zero, method = "BH")]
}

if (nrow(tcga_module) > 0) {
  keep <- intersect(
    c("module", "tcga_n", "tcga_median", "tcga_mean", "tcga_p_vs_zero", "tcga_fdr_vs_zero",
      "same_direction_median", "spearman_all_modules", "pearson_all_modules"),
    names(tcga_module)
  )
  tcga_mod <- tcga_module[, ..keep]
  setnames(tcga_mod, old = intersect(c("tcga_median", "tcga_mean"), names(tcga_mod)),
           new = c("tcga_median_residual", "tcga_mean_residual")[seq_along(intersect(c("tcga_median", "tcga_mean"), names(tcga_mod)))])
} else {
  tcga_mod <- data.table(module = character())
}

table1 <- merge(beat_module, tcga_mod, by = "module", all = TRUE)
if (nrow(table1) > 0) {
  table1[, module_pretty := pretty_module(module)]
  setcolorder(table1, c("module", "module_pretty", setdiff(names(table1), c("module", "module_pretty"))))
  table1 <- table1[order(-abs(beataml2_median_residual))]
}

safe_fwrite(table1, "results/final_tables/Table_1_AML_vs_normal_module_residuals_BeatAML2_TCGA.tsv")

# ------------------------------------------------------------------------------
# Table 2: BeatAML2 independent subtype-module signatures
# ------------------------------------------------------------------------------

message_ts("Creating Table 2: independent subtype-module signatures.")

table2 <- copy(compact)
if (nrow(table2) > 0) {
  table2[, module_pretty := pretty_module(module)]
  table2[, direction := fifelse(estimate > 0, "higher residual in subtype", "lower residual in subtype")]
  table2[, validated_compact_fdr_0_05 := fdr < 0.05]
  table2 <- table2[
    order(fdr, -abs(estimate)),
    .(
      signature = term_clean,
      predictor = term,
      module,
      module_pretty,
      estimate,
      std_error,
      p_value,
      fdr,
      direction,
      n_positive,
      n_negative,
      n_samples,
      adj_r_squared,
      validated_compact_fdr_0_05
    )
  ]
}
safe_fwrite(table2, "results/final_tables/Table_2_BeatAML2_independent_subtype_module_signatures.tsv")

# ------------------------------------------------------------------------------
# Table 3: glycogene driver summary
# ------------------------------------------------------------------------------

message_ts("Creating Table 3: glycogene driver summary.")

table3 <- data.table()
if (nrow(drivers) > 0) {
  drivers_work <- copy(drivers)
  if (!"fdr_within_signature" %in% names(drivers_work)) {
    drivers_work[, fdr_within_signature := p.adjust(p_value, method = "BH"), by = signature]
  }
  drivers_work[, module_pretty := pretty_module(module)]
  drivers_work[, driver_direction := fifelse(estimate > 0, "positive driver", "negative driver")]

  table3 <- drivers_work[
    ,
    .(
      n_genes_tested = .N,
      n_driver_genes_fdr_0_05 = sum(fdr_within_signature < 0.05, na.rm = TRUE),
      top_driver_gene = gene[which.min(fdr_within_signature)],
      top_driver_estimate = estimate[which.min(fdr_within_signature)],
      top_driver_fdr_within_signature = min(fdr_within_signature, na.rm = TRUE),
      top_positive_drivers = safe_collapse(gene[estimate > 0][order(fdr_within_signature[estimate > 0])], 6),
      top_negative_drivers = safe_collapse(gene[estimate < 0][order(fdr_within_signature[estimate < 0])], 6)
    ),
    by = .(signature = signature_name, module, module_pretty)
  ][order(top_driver_fdr_within_signature)]
}

safe_fwrite(table3, "results/final_tables/Table_3_BeatAML2_glycogene_driver_summary.tsv")

# ------------------------------------------------------------------------------
# Table 4: classifier performance
# ------------------------------------------------------------------------------

message_ts("Creating Table 4: classifier performance.")

table4 <- data.table()
if (nrow(clf) > 0) {
  table4 <- copy(clf)
  if (!"auc_boot_q025" %in% names(table4)) table4[, auc_boot_q025 := NA_real_]
  if (!"auc_boot_q975" %in% names(table4)) table4[, auc_boot_q975 := NA_real_]
  if (!"pr_auc" %in% names(table4)) table4[, pr_auc := NA_real_]
  if (!"pr_auc_boot_q025" %in% names(table4)) table4[, pr_auc_boot_q025 := NA_real_]
  if (!"pr_auc_boot_q975" %in% names(table4)) table4[, pr_auc_boot_q975 := NA_real_]
  if (!"auc_perm_p" %in% names(table4)) table4[, auc_perm_p := NA_real_]
  if (!"pr_auc_perm_p" %in% names(table4)) table4[, pr_auc_perm_p := NA_real_]

  # v3 patch: script 20 robust metrics may not contain n_features.
  # Recover n_features from sample-level classifier predictions or from script 19 AUC summary.
  if (!"n_features" %in% names(table4)) {
    nf <- data.table()
    if (exists("clf_sample_predictions") && nrow(clf_sample_predictions) > 0 &&
        all(c("target", "label_col", "feature_set", "n_features") %in% names(clf_sample_predictions))) {
      nf <- clf_sample_predictions[
        ,
        .(n_features = suppressWarnings(as.integer(unique(n_features)[1]))),
        by = .(target, label_col, feature_set)
      ]
    } else if (exists("clf_auc_summary") && nrow(clf_auc_summary) > 0 &&
               all(c("target", "label_col", "feature_set", "n_features") %in% names(clf_auc_summary))) {
      nf <- clf_auc_summary[
        ,
        .(n_features = suppressWarnings(as.integer(unique(n_features)[1]))),
        by = .(target, label_col, feature_set)
      ]
    }

    if (nrow(nf) > 0) {
      table4 <- merge(table4, nf, by = c("target", "label_col", "feature_set"), all.x = TRUE)
    } else {
      table4[, n_features := NA_integer_]
    }
  }

  table4 <- table4[
    order(signature, -auc),
    .(
      signature,
      target,
      label_col,
      feature_set,
      feature_set_pretty,
      n_samples,
      n_positive,
      n_negative,
      prevalence,
      n_features,
      roc_auc = auc,
      roc_auc_ci_low = auc_boot_q025,
      roc_auc_ci_high = auc_boot_q975,
      pr_auc,
      pr_auc_ci_low = pr_auc_boot_q025,
      pr_auc_ci_high = pr_auc_boot_q975,
      pr_lift_over_prevalence,
      auc_perm_p,
      pr_auc_perm_p
    )
  ]

  # Mark best classifier per target.
  table4[, best_feature_set_for_signature := FALSE]
  table4[order(-roc_auc), best_feature_set_for_signature := seq_len(.N) == 1, by = signature]
}
safe_fwrite(table4, "results/final_tables/Table_4_BeatAML2_classifier_performance.tsv")

# ------------------------------------------------------------------------------
# Table 5: TCGA external validation
# ------------------------------------------------------------------------------

message_ts("Creating Table 5: TCGA external validation.")

table5 <- copy(tcga_auc)
if (nrow(table5) > 0) {
  table5[, validation_call := fifelse(
    fdr < 0.05 & auc >= 0.70 & n_positive >= 10,
    "validated",
    fifelse(fdr < 0.05 & auc >= 0.70 & n_positive < 10,
            "validated_rare_positive_group",
    fifelse(fdr < 0.05 & auc >= 0.65,
            "moderate_validation",
    fifelse(fdr < 0.15 & auc >= 0.60,
            "suggestive",
            "not_validated")))
  )]
  table5 <- table5[
    order(fdr, -auc),
    .(
      signature,
      label_col,
      n_positive,
      n_negative,
      tcga_auc = auc,
      tcga_p_value = p_value,
      tcga_fdr = fdr,
      validation_call
    )
  ]
}
safe_fwrite(table5, "results/final_tables/Table_5_TCGA_external_validation.tsv")

# ------------------------------------------------------------------------------
# Table 6: integrated signature evidence tiers
# ------------------------------------------------------------------------------

message_ts("Creating Table 6: integrated evidence tiers.")

# Best BeatAML2 classifier per signature.
best_clf <- data.table()
if (nrow(table4) > 0) {
  best_clf <- table4[
    order(signature, -roc_auc),
    .SD[1],
    by = signature
  ][
    ,
    .(
      signature,
      best_classifier_feature_set = feature_set_pretty,
      beataml2_roc_auc = roc_auc,
      beataml2_pr_auc = pr_auc,
      classifier_n_positive = n_positive,
      classifier_n_negative = n_negative
    )
  ]
}

# Significant module signatures per predictor.
module_summary <- data.table()
if (nrow(table2) > 0) {
  module_summary <- table2[
    fdr < 0.05,
    .(
      n_independent_modules_fdr_0_05 = .N,
      top_modules = safe_collapse(module_pretty[order(fdr)], 6),
      strongest_module = module_pretty[which.min(fdr)],
      strongest_module_estimate = estimate[which.min(fdr)],
      strongest_module_fdr = min(fdr, na.rm = TRUE)
    ),
    by = signature
  ]
}

# Driver summaries by signature.
driver_sig <- data.table()
if (nrow(table3) > 0) {
  driver_sig <- table3[
    ,
    .(
      n_module_gene_signatures = .N,
      n_total_driver_genes_fdr_0_05 = sum(n_driver_genes_fdr_0_05, na.rm = TRUE),
      top_driver_genes = safe_collapse(top_driver_gene[order(top_driver_fdr_within_signature)], 10),
      strongest_driver_signature = paste(signature[which.min(top_driver_fdr_within_signature)],
                                         module_pretty[which.min(top_driver_fdr_within_signature)],
                                         sep = " | "),
      strongest_driver_fdr = min(top_driver_fdr_within_signature, na.rm = TRUE)
    ),
    by = signature
  ]
}

tcga_sig <- data.table()
if (nrow(table5) > 0) {
  tcga_sig <- table5[
    ,
    .(
      signature,
      tcga_auc,
      tcga_fdr,
      tcga_n_positive = n_positive,
      tcga_validation_call = validation_call
    )
  ]
}

all_sigs <- unique(c(best_clf$signature, module_summary$signature, driver_sig$signature, tcga_sig$signature))
table6 <- data.table(signature = all_sigs)
table6 <- merge(table6, best_clf, by = "signature", all.x = TRUE)
table6 <- merge(table6, module_summary, by = "signature", all.x = TRUE)
table6 <- merge(table6, driver_sig, by = "signature", all.x = TRUE)
table6 <- merge(table6, tcga_sig, by = "signature", all.x = TRUE)

if (nrow(table6) > 0) {
  table6[is.na(n_independent_modules_fdr_0_05), n_independent_modules_fdr_0_05 := 0L]
  table6[is.na(n_total_driver_genes_fdr_0_05), n_total_driver_genes_fdr_0_05 := 0L]

  # v2 patch: use fcase instead of deeply nested fifelse to avoid parenthesis errors.
  table6[, evidence_tier := data.table::fcase(
    !is.na(tcga_fdr) & tcga_fdr < 0.05 & tcga_auc >= 0.70 &
      beataml2_roc_auc >= 0.80 & n_independent_modules_fdr_0_05 > 0,
    "Tier 1: externally validated strong signature",

    !is.na(tcga_fdr) & tcga_fdr < 0.05 & tcga_auc >= 0.65 &
      beataml2_roc_auc >= 0.70,
    "Tier 2: externally supported moderate signature",

    !is.na(tcga_fdr) & tcga_fdr < 0.15 & tcga_auc >= 0.60,
    "Tier 3: suggestive TCGA support",

    beataml2_roc_auc >= 0.80 & n_independent_modules_fdr_0_05 > 0,
    "Tier 4: BeatAML2 discovery only",

    default = "Tier 5: weak or unresolved"
  )]

  tier_order <- c(
    "Tier 1: externally validated strong signature",
    "Tier 2: externally supported moderate signature",
    "Tier 3: suggestive TCGA support",
    "Tier 4: BeatAML2 discovery only",
    "Tier 5: weak or unresolved"
  )
  table6[, evidence_tier := factor(evidence_tier, levels = tier_order)]
  table6 <- table6[order(evidence_tier, -beataml2_roc_auc, -tcga_auc)]
}

safe_fwrite(table6, "results/final_tables/Table_6_integrated_signature_evidence_tiers.tsv")

# Long supplemental master table.
supp_long <- rbindlist(list(
  if (nrow(table2) > 0) copy(table2)[, evidence_layer := "BeatAML2_multivariable_module"],
  if (nrow(table3) > 0) copy(table3)[, evidence_layer := "BeatAML2_glycogene_driver"],
  if (nrow(table4) > 0) copy(table4)[, evidence_layer := "BeatAML2_classifier"],
  if (nrow(table5) > 0) copy(table5)[, evidence_layer := "TCGA_validation"]
), use.names = TRUE, fill = TRUE)

safe_fwrite(supp_long, "results/final_tables/Supplementary_Table_integrated_all_signatures_long.tsv")

# ------------------------------------------------------------------------------
# Final figures
# ------------------------------------------------------------------------------

message_ts("Creating final manuscript figures.")

# Fig Final 1: BeatAML2 vs TCGA module residual directions.
if (nrow(table1) > 0 && all(c("beataml2_median_residual", "tcga_median_residual") %in% names(table1))) {
  if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel", repos = "https://cloud.r-project.org")
  suppressPackageStartupMessages(library(ggrepel))

  p1 <- ggplot(table1, aes(x = beataml2_median_residual, y = tcga_median_residual, label = module_pretty)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_point(size = 2.4) +
    ggrepel::geom_text_repel(size = 3, max.overlaps = 50) +
    labs(
      x = "BeatAML2 median AML-minus-normal residual",
      y = "TCGA-LAML median AML-minus-normal residual",
      title = "AML glycosylation module residuals are directionally conserved in TCGA-LAML"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/final_figures/Fig_Final_1_AML_vs_normal_module_residuals_BeatAML2_TCGA.pdf", p1, width = 7.8, height = 6, useDingbats = FALSE)
  ggsave("results/final_figures/Fig_Final_1_AML_vs_normal_module_residuals_BeatAML2_TCGA.png", p1, width = 7.8, height = 6, dpi = 300)
}

# Fig Final 2: Heatmap of independent subtype-module signatures.
if (nrow(table2) > 0) {
  hm2 <- table2[fdr < 0.05]
  if (nrow(hm2) == 0) hm2 <- head(table2[order(fdr)], 80)
  hm2[, sig_order_score := min(fdr, na.rm = TRUE), by = signature]
  sig_order <- hm2[, .(best = min(fdr, na.rm = TRUE), max_abs = max(abs(estimate), na.rm = TRUE)), by = signature][order(best, -max_abs), signature]
  mod_order <- hm2[, .(best = min(fdr, na.rm = TRUE)), by = module_pretty][order(best), module_pretty]

  hm2[, signature := factor(signature, levels = sig_order)]
  hm2[, module_pretty := factor(module_pretty, levels = rev(mod_order))]
  hm2[, star := p_stars(fdr)]

  p2 <- ggplot(hm2, aes(x = signature, y = module_pretty, fill = estimate)) +
    geom_tile(color = "grey85", linewidth = 0.2) +
    geom_text(aes(label = star), size = 3) +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C7342D", midpoint = 0, name = "Adjusted\ncoefficient") +
    labs(
      x = "AML subtype lesion",
      y = "Glycosylation module",
      title = "Independent BeatAML2 subtype-associated glycosylation residuals"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/final_figures/Fig_Final_2_BeatAML2_independent_subtype_module_heatmap.pdf", p2, width = 11, height = 6.5, useDingbats = FALSE)
  ggsave("results/final_figures/Fig_Final_2_BeatAML2_independent_subtype_module_heatmap.png", p2, width = 11, height = 6.5, dpi = 300)
}

# Fig Final 3: Top glycogene driver dotplot.
if (nrow(drivers) > 0) {
  drv <- copy(drivers)
  if (!"fdr_within_signature" %in% names(drv)) drv[, fdr_within_signature := p.adjust(p_value, method = "BH"), by = signature]
  drv[, signature_module := paste(term_clean, pretty_module(module), sep = " | ")]
  drv <- drv[is.finite(fdr_within_signature)]
  drv <- drv[order(fdr_within_signature, -abs(estimate))]
  drv_top <- drv[, head(.SD, 5), by = signature_module]
  drv_top <- head(drv_top, 150)

  sig_order <- drv_top[, .(best = min(fdr_within_signature), max_abs = max(abs(estimate))), by = signature_module][order(best, -max_abs), signature_module]
  gene_order <- drv_top[, .(best = min(fdr_within_signature), max_abs = max(abs(estimate))), by = gene][order(best, -max_abs), gene]

  drv_top[, signature_module := factor(signature_module, levels = rev(head(sig_order, 30)))]
  drv_top[, gene := factor(gene, levels = head(gene_order, 45))]
  drv_top <- drv_top[!is.na(signature_module) & !is.na(gene)]

  p3 <- ggplot(drv_top, aes(x = gene, y = signature_module, size = -log10(fdr_within_signature), color = estimate)) +
    geom_point(alpha = 0.9) +
    scale_color_gradient2(low = "#3B6FB6", mid = "grey90", high = "#C7342D", midpoint = 0, name = "Adjusted\ngene effect") +
    scale_size_continuous(name = "-log10 FDR", range = c(1.2, 5.0)) +
    labs(
      x = "Glycogene",
      y = "Subtype | module",
      title = "Top glycogene drivers of subtype-associated glycosylation signatures"
    ) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/final_figures/Fig_Final_3_BeatAML2_top_glycogene_driver_dotplot.pdf", p3, width = 14, height = 8.5, useDingbats = FALSE)
  ggsave("results/final_figures/Fig_Final_3_BeatAML2_top_glycogene_driver_dotplot.png", p3, width = 14, height = 8.5, dpi = 300)
}

# Fig Final 4: Classifier and TCGA validation summary.
if (nrow(table6) > 0) {
  plot4 <- copy(table6)
  plot4[, signature := factor(signature, levels = rev(signature))]
  plot4_long <- melt(
    plot4,
    id.vars = c("signature", "evidence_tier"),
    measure.vars = intersect(c("beataml2_roc_auc", "beataml2_pr_auc", "tcga_auc"), names(plot4)),
    variable.name = "metric",
    value.name = "value"
  )
  plot4_long[, metric := factor(
    metric,
    levels = c("beataml2_roc_auc", "beataml2_pr_auc", "tcga_auc"),
    labels = c("BeatAML2 ROC-AUC", "BeatAML2 PR-AUC", "TCGA ROC-AUC")
  )]

  p4 <- ggplot(plot4_long[is.finite(value)], aes(x = value, y = signature, shape = metric)) +
    geom_vline(xintercept = 0.5, linetype = "dashed") +
    geom_point(size = 2.6, position = position_dodge(width = 0.55)) +
    facet_grid(evidence_tier ~ ., scales = "free_y", space = "free_y") +
    coord_cartesian(xlim = c(0.0, 1.0)) +
    labs(
      x = "Performance metric",
      y = "AML subtype lesion",
      shape = NULL,
      title = "Integrated classifier performance and TCGA validation of glycosylation signatures"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      strip.text.y = element_text(angle = 0, face = "bold"),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/final_figures/Fig_Final_4_Classifier_and_TCGA_validation_summary.pdf", p4, width = 10, height = 8, useDingbats = FALSE)
  ggsave("results/final_figures/Fig_Final_4_Classifier_and_TCGA_validation_summary.png", p4, width = 10, height = 8, dpi = 300)
}

# Fig Final 5: Integrated evidence heatmap.
if (nrow(table6) > 0) {
  ev <- copy(table6)
  ev[, module_evidence := pmin(n_independent_modules_fdr_0_05 / max(n_independent_modules_fdr_0_05, na.rm = TRUE), 1)]
  ev[, driver_evidence := pmin(n_total_driver_genes_fdr_0_05 / max(n_total_driver_genes_fdr_0_05, na.rm = TRUE), 1)]
  ev[, beataml_classifier_evidence := beataml2_roc_auc]
  ev[, tcga_validation_evidence := fifelse(is.finite(tcga_auc), tcga_auc, NA_real_)]

  ev_long <- melt(
    ev,
    id.vars = c("signature", "evidence_tier"),
    measure.vars = c("module_evidence", "driver_evidence", "beataml_classifier_evidence", "tcga_validation_evidence"),
    variable.name = "evidence_layer",
    value.name = "evidence_score"
  )
  ev_long[, evidence_layer := factor(
    evidence_layer,
    levels = c("module_evidence", "driver_evidence", "beataml_classifier_evidence", "tcga_validation_evidence"),
    labels = c("Subtype-module models", "Glycogene drivers", "BeatAML2 classifier", "TCGA validation")
  )]
  sig_order <- ev[order(evidence_tier, -beataml2_roc_auc, -tcga_auc), signature]
  ev_long[, signature := factor(signature, levels = rev(sig_order))]

  p5 <- ggplot(ev_long, aes(x = evidence_layer, y = signature, fill = evidence_score)) +
    geom_tile(color = "grey85", linewidth = 0.25) +
    scale_fill_gradient(low = "white", high = "#2C6AA0", na.value = "grey90", limits = c(0, 1), name = "Evidence\nscore") +
    labs(
      x = NULL,
      y = "AML subtype lesion",
      title = "Integrated evidence map for AML glycosylation subtype signatures"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 30, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )

  ggsave("results/final_figures/Fig_Final_5_Integrated_signature_evidence_heatmap.pdf", p5, width = 9, height = 7, useDingbats = FALSE)
  ggsave("results/final_figures/Fig_Final_5_Integrated_signature_evidence_heatmap.png", p5, width = 9, height = 7, dpi = 300)
}

# ------------------------------------------------------------------------------
# Final short text summary for manuscript drafting
# ------------------------------------------------------------------------------

summary_lines <- c(
  "GlycoBM final integrated analysis summary",
  "========================================",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  paste0("Modules summarized: ", if (nrow(table1) > 0) nrow(table1) else 0),
  paste0("Independent BeatAML2 subtype-module signatures at FDR < 0.05: ",
         if (nrow(table2) > 0) sum(table2$fdr < 0.05, na.rm = TRUE) else 0),
  paste0("Integrated subtype signatures: ", if (nrow(table6) > 0) nrow(table6) else 0),
  "",
  "Evidence tiers:",
  if (nrow(table6) > 0) {
    paste(capture.output(print(table6[, .N, by = evidence_tier][order(evidence_tier)])), collapse = "\n")
  } else {
    "No integrated signature table generated."
  },
  "",
  "Recommended manuscript framing:",
  "- Treat BeatAML2 as the discovery cohort.",
  "- Use multivariable subtype-module models as the primary association analysis.",
  "- Use glycogene-driver models as the mechanistic decomposition layer.",
  "- Use classifier ROC/PR analyses as discriminative/translational support.",
  "- Use TCGA as external validation, emphasizing labels with FDR < 0.05 and AUC >= 0.65."
)

writeLines(summary_lines, "results/final_tables/FINAL_ANALYSIS_SUMMARY.txt")

message_ts("Final integrated manuscript outputs saved in:")
message_ts("  results/final_tables")
message_ts("  results/final_figures")
message_ts("Done.")
}))

# ============================================================================
# Stage 24_glycomaple_inputs: Prepare GlycoMaple inputs
# Original component: 24_prepare_glycomaple_pathway_inputs.R
# ============================================================================
.aml_stage("24_glycomaple_inputs", "Prepare GlycoMaple inputs", local({
# ==============================================================================
# scripts/24_prepare_glycomaple_pathway_inputs.R
# Prepare GlycoMaple-ready input files and interpretation tables for selected
# AML subtype glycosylation pathway stories.
#
# Purpose:
#   Convert the BeatAML2/normal-reference analyses into small files that can be
#   uploaded to GlycoMaple for pathway visualization and comparison.
#
# GlycoMaple upload format:
#   CSV with two columns:
#       Gene ID, TPM value
#
# Recommended visualization use:
#   1) Upload AML subtype profile and matched-normal profile as two GlycoMaple tabs.
#   2) Use GlycoMaple Compare for Sample A vs Sample B.
#   3) Focus on the pathway maps listed in:
#        results/glycomaple_inputs/GlycoMaple_comparison_plan.md
#
# Important caveat:
#   These files are for pathway visualization and hypothesis display. The
#   inferential results remain the residual models/classifiers/TCGA validation.
#   BeatAML2 and Hay/HCA normal reference are different RNA-seq resources, so
#   rank-scaled inputs are provided for cross-dataset AML-vs-normal plotting.
#
# Inputs expected:
#   data/processed/beataml2_norm_exp_target_genes_matrix.rds
#   data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds
#   results/tables/BeatAML2_metadata_merged.tsv
#   results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv
#   results/tables/BeatAML2_glycogene_driver_models.tsv
#   results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv
#   R/beataml2_memory_utils.R or resources/glyco_modules_curated.tsv
#
# Outputs:
#   results/glycomaple_inputs/native_csv/*.csv
#   results/glycomaple_inputs/rankscaled_csv/*.csv
#   results/glycomaple_inputs/focus_tables/*.tsv
#   results/glycomaple_inputs/GlycoMaple_upload_manifest.tsv
#   results/glycomaple_inputs/GlycoMaple_expected_glycostructure_hypotheses.tsv
#   results/glycomaple_inputs/GlycoMaple_comparison_plan.md
#
# Run:
#   source("scripts/24_prepare_glycomaple_pathway_inputs.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------------------------------------------------------
# Utilities
# ------------------------------------------------------------------------------

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  data.table::fwrite(dt, file, sep = sep)
  invisible(file)
}

clean_gene <- function(x) {
  x <- as.character(x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\..*$", "", x)
  toupper(trimws(x))
}

pretty_module <- function(x) {
  y <- gsub("_", " ", x)
  y <- gsub("GLYCOSPHINGOLIPID GANGLIOSIDE", "Glycosphingolipid/ganglioside", y)
  y <- gsub("SELECTIN LIGAND SLEX", "Selectin ligand/sLeX", y)
  y <- gsub("N GLYCAN", "N-glycan", y)
  y <- gsub("O GLCNAC", "O-GlcNAc", y)
  y <- tools::toTitleCase(tolower(y))
  y <- gsub("Slex", "sLeX", y)
  y <- gsub("Glcnac", "GlcNAc", y)
  y
}

safe_collapse <- function(x, n = 8) {
  x <- unique(as.character(na.omit(x)))
  x <- x[x != ""]
  if (length(x) == 0) return(NA_character_)
  paste(head(x, n), collapse = "; ")
}

# Load glycosylation modules either from the project utility or from TSV.
load_modules_safe <- function() {
  if (exists("load_glyco_modules")) {
    mods <- load_glyco_modules()
    mods <- lapply(mods, clean_gene)
    return(mods)
  }

  candidate_files <- c(
    "resources/glyco_modules_curated.tsv",
    "results/tables/glyco_modules_curated.tsv"
  )
  f <- candidate_files[file.exists(candidate_files)][1]
  if (is.na(f)) {
    stop("Cannot find glyco module definitions. Source R/beataml2_memory_utils.R first or provide resources/glyco_modules_curated.tsv.")
  }

  dt <- fread(f)
  if (!all(c("module", "gene_symbol") %in% names(dt))) {
    gene_col <- intersect(c("gene", "gene_symbol", "Gene", "SYMBOL", "symbol"), names(dt))[1]
    if (is.na(gene_col) || !"module" %in% names(dt)) {
      stop("Module file must contain module and gene/gene_symbol columns: ", f)
    }
    setnames(dt, gene_col, "gene_symbol")
  }
  split(clean_gene(dt$gene_symbol), dt$module)
}

# Transform expression-like values to nonnegative GlycoMaple-compatible TPM-like values.
# This does not claim measured TPM; it is a visualization input.
to_native_glycomaple_value <- function(x, scale = c("auto", "identity", "log2_plus1")) {
  scale <- match.arg(scale)
  x <- as.numeric(x)
  x[!is.finite(x)] <- NA_real_

  if (scale == "auto") {
    q99 <- suppressWarnings(as.numeric(quantile(x, 0.99, na.rm = TRUE)))
    med <- suppressWarnings(median(x, na.rm = TRUE))
    if (is.finite(q99) && q99 <= 30 && is.finite(med) && med <= 15) {
      scale <- "log2_plus1"
    } else {
      scale <- "identity"
    }
  }

  if (scale == "log2_plus1") {
    y <- 2^x - 1
  } else {
    y <- x
  }

  y[!is.finite(y)] <- 0
  y <- pmax(y, 0)
  y
}

# Rank-scaled pseudo-TPM: useful for cross-resource AML-vs-Hay/HCA plots.
# Preserves within-profile gene ordering and maps values to a common 0.1-100 scale.
to_rankscaled_tpm <- function(x, min_value = 0.1, max_value = 100) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  y <- rep(min_value, length(x))
  if (sum(ok) <= 2) return(y)
  r <- rank(x[ok], ties.method = "average")
  p <- (r - 0.5) / length(r)
  # Slightly nonlinear mapping to give stronger contrast for highly expressed genes.
  y[ok] <- min_value + (max_value - min_value) * (p^1.5)
  y[!is.finite(y)] <- min_value
  y
}

write_glycomaple_csv <- function(genes, values, file) {
  dt <- data.table(
    `Gene ID` = clean_gene(genes),
    `TPM value` = round(as.numeric(values), 5)
  )
  dt <- dt[!is.na(`Gene ID`) & `Gene ID` != ""]
  dt <- dt[is.finite(`TPM value`)]
  dt <- dt[, .(`TPM value` = mean(`TPM value`, na.rm = TRUE)), by = `Gene ID`]
  data.table::fwrite(dt, file)
  invisible(dt)
}

make_profile <- function(expr_mat, samples) {
  samples <- intersect(samples, colnames(expr_mat))
  if (length(samples) == 0) {
    return(rep(NA_real_, nrow(expr_mat)))
  }
  stats::setNames(matrixStats::rowMedians(as.matrix(expr_mat[, samples, drop = FALSE]), na.rm = TRUE), rownames(expr_mat))
}

make_matched_normal_profile <- function(cent_mat, match_dt, positive_samples) {
  md <- match_dt[sample_id %in% positive_samples]
  md <- md[!is.na(matched_normal_cell_type) & matched_normal_cell_type %in% colnames(cent_mat)]
  if (nrow(md) == 0) return(rep(NA_real_, nrow(cent_mat)))

  # Repeat normal centroids according to the matched normal-cell-type distribution
  # of subtype-positive AML samples.
  norm_mat <- cent_mat[, md$matched_normal_cell_type, drop = FALSE]
  stats::setNames(matrixStats::rowMedians(as.matrix(norm_mat), na.rm = TRUE), rownames(cent_mat))
}

make_focus_table <- function(case, genes, aml_native, normal_native, other_native,
                             aml_rank, normal_rank, other_rank,
                             module_dt, compact, drivers) {
  focus_mods <- case$focus_modules
  focus_genes <- unique(module_dt[module %in% focus_mods, gene])
  focus_genes <- intersect(clean_gene(focus_genes), genes)

  dt <- data.table(gene = focus_genes)
  dt <- merge(dt, module_dt[module %in% focus_mods, .(gene, module)], by = "gene", all.x = TRUE, allow.cartesian = TRUE)

  dt[, AML_positive_native := aml_native[gene]]
  dt[, matched_normal_native := normal_native[gene]]
  dt[, other_AML_native := other_native[gene]]
  dt[, AML_positive_rankscaled := aml_rank[gene]]
  dt[, matched_normal_rankscaled := normal_rank[gene]]
  dt[, other_AML_rankscaled := other_rank[gene]]

  dt[, log2FC_AML_vs_matched_normal_native := log2((AML_positive_native + 1) / (matched_normal_native + 1))]
  dt[, log2FC_AML_vs_otherAML_native := log2((AML_positive_native + 1) / (other_AML_native + 1))]
  dt[, log2FC_AML_vs_matched_normal_rankscaled := log2((AML_positive_rankscaled + 1) / (matched_normal_rankscaled + 1))]
  dt[, log2FC_AML_vs_otherAML_rankscaled := log2((AML_positive_rankscaled + 1) / (other_AML_rankscaled + 1))]

  # Add module-level compact effect for the target.
  if (nrow(compact) > 0) {
    cw <- copy(compact)
    if (!"term_clean" %in% names(cw)) {
      if ("term" %in% names(cw)) {
        cw[, term_clean := sub("^mut_", "", sub("^fusion_", "", term))]
      } else {
        cw[, term_clean := NA_character_]
      }
    }
    cw <- cw[term_clean == case$signature & module %in% focus_mods]
    if (nrow(cw) > 0) {
      cw <- cw[, .(module, module_model_estimate = estimate, module_model_fdr = fdr)]
      dt <- merge(dt, cw, by = "module", all.x = TRUE)
    } else {
      dt[, module_model_estimate := NA_real_]
      dt[, module_model_fdr := NA_real_]
    }
  } else {
    dt[, module_model_estimate := NA_real_]
    dt[, module_model_fdr := NA_real_]
  }

  # Add gene-driver model if available.
  if (nrow(drivers) > 0) {
    dw <- copy(drivers)
    if (!"term_clean" %in% names(dw)) {
      if ("target_term" %in% names(dw)) {
        dw[, term_clean := sub("^mut_", "", sub("^fusion_", "", target_term))]
      } else {
        dw[, term_clean := NA_character_]
      }
    }
    if (!"fdr_within_signature" %in% names(dw)) {
      dw[, fdr_within_signature := p.adjust(p_value, method = "BH"), by = signature]
    }
    dw <- dw[term_clean == case$signature & module %in% focus_mods]
    if (nrow(dw) > 0) {
      dw <- dw[, .(
        gene,
        module,
        driver_estimate = estimate,
        driver_p_value = p_value,
        driver_fdr_within_signature = fdr_within_signature,
        driver_direction = fifelse(estimate > 0, "positive_driver", "negative_driver")
      )]
      dt <- merge(dt, dw, by = c("gene", "module"), all.x = TRUE)
    } else {
      dt[, driver_estimate := NA_real_]
      dt[, driver_p_value := NA_real_]
      dt[, driver_fdr_within_signature := NA_real_]
      dt[, driver_direction := NA_character_]
    }
  } else {
    dt[, driver_estimate := NA_real_]
    dt[, driver_p_value := NA_real_]
    dt[, driver_fdr_within_signature := NA_real_]
    dt[, driver_direction := NA_character_]
  }

  dt[, module_pretty := pretty_module(module)]
  setcolorder(dt, c(
    "gene", "module", "module_pretty",
    "AML_positive_native", "matched_normal_native", "other_AML_native",
    "AML_positive_rankscaled", "matched_normal_rankscaled", "other_AML_rankscaled",
    "log2FC_AML_vs_matched_normal_native", "log2FC_AML_vs_otherAML_native",
    "log2FC_AML_vs_matched_normal_rankscaled", "log2FC_AML_vs_otherAML_rankscaled",
    "module_model_estimate", "module_model_fdr",
    "driver_estimate", "driver_p_value", "driver_fdr_within_signature", "driver_direction"
  ))
  dt[order(module, -abs(log2FC_AML_vs_matched_normal_rankscaled), driver_fdr_within_signature)]
}

# ------------------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------------------

output_root <- "results/glycomaple_inputs"
native_dir <- file.path(output_root, "native_csv")
rank_dir <- file.path(output_root, "rankscaled_csv")
focus_dir <- file.path(output_root, "focus_tables")

safe_mkdir(output_root)
safe_mkdir(native_dir)
safe_mkdir(rank_dir)
safe_mkdir(focus_dir)

# For BeatAML2, "auto" usually detects log2-like normalized expression.
# For Hay/HCA centroids made from logCPM, log2_plus1 is appropriate.
aml_expression_scale <- "auto"
normal_expression_scale <- "log2_plus1"

# Set TRUE if you also want RUNX1::RUNX1T1 as a fourth optional case.
include_optional_runx1_runx1t1 <- FALSE

selected_cases <- list(
  list(
    case_id = "CBFB_MYH11_GAG_HS_HA",
    case_name = "CBFB::MYH11 AML - GAG/heparan-sulfate/hyaluronan program",
    signature = "CBFB_MYH11",
    label_col = "fusion_CBFB_MYH11",
    focus_modules = c("GAG_HEPARAN_SULFATE_AXIS", "GAG_CHONDROITIN_DERMATAN_AXIS", "HYALURONAN_AXIS"),
    suggested_glycomaple_maps = "Heparan sulfate; Chondroitin/dermatan sulfate; Hyaluronan",
    expected_glycostructures = "Higher sulfated heparan-sulfate/chondroitin-dermatan GAG remodeling and HA/CD44-axis remodeling; expected enrichment of extended/sulfated GAG-chain synthetic capacity rather than a single terminal glycan.",
    expected_key_drivers = "CHST12; DSE; XYLT1; CHPF; CHST15; HS3ST3A1; NDST3; HS3ST1; EXT1; EXT2; HYAL2; HYAL1; HAS3; CD44"
  ),
  list(
    case_id = "NPM1_FUCOSYLATION_SLEX_GANGLIOSIDE_NGLYCAN",
    case_name = "NPM1-mutated AML - fucosylation/selectin-ligand gain with ganglioside/N-glycan reduction",
    signature = "NPM1",
    label_col = "mut_NPM1",
    focus_modules = c("FUCOSYLATION_GLOBAL", "SELECTIN_LIGAND_SLEX_AXIS", "GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS", "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING"),
    suggested_glycomaple_maps = "Fucosylation; Selectin ligand/sLeX; Glycosphingolipid/ganglioside; N-glycan processing",
    expected_glycostructures = "Relative enrichment of fucosylated/selectin-ligand-like programs, potentially including sLeX-like terminal structures; relative reduction of ganglioside-extension and complex N-glycan branching programs.",
    expected_key_drivers = "GMDS; GCNT1; FUT-family genes if expressed; MAN1A1 negative driver; B4GALT6 negative driver"
  ),
  list(
    case_id = "PML_RARA_NGLYCAN_NUCLEOTIDE_SUGAR_GAG",
    case_name = "PML::RARA AML - broad nucleotide-sugar/N-glycan/GAG remodeling",
    signature = "PML_RARA",
    label_col = "fusion_PML_RARA",
    focus_modules = c("NUCLEOTIDE_SUGAR_SYNTHESIS_TRANSPORT", "N_GLYCAN_ER_DOLICHOL_ASSEMBLY", "N_GLYCAN_PROCESSING_COMPLEX_BRANCHING", "GAG_CHONDROITIN_DERMATAN_AXIS", "FUCOSYLATION_GLOBAL", "SIALYLATION_GLOBAL"),
    suggested_glycomaple_maps = "Nucleotide-sugar metabolism/transport; N-glycan precursor assembly; N-glycan processing; Chondroitin/dermatan sulfate; Fucosylation; Sialylation",
    expected_glycostructures = "Broad increase in precursor-supply and N-glycan-processing capacity with GAG and terminal glycosylation remodeling; expected enrichment of complex N-glycan and sulfated-GAG potential rather than a single glycan class.",
    expected_key_drivers = "UGP2; RPN1; CHST11; additional ALG/DPM/MGAT/FUT/ST genes depending on focus table"
  )
)

if (include_optional_runx1_runx1t1) {
  selected_cases[[length(selected_cases) + 1L]] <- list(
    case_id = "RUNX1_RUNX1T1_SELECTIN_HA",
    case_name = "RUNX1::RUNX1T1 AML - altered selectin-ligand and hyaluronan balance",
    signature = "RUNX1_RUNX1T1",
    label_col = "fusion_RUNX1_RUNX1T1",
    focus_modules = c("FUCOSYLATION_GLOBAL", "SELECTIN_LIGAND_SLEX_AXIS", "HYALURONAN_AXIS", "GAG_CHONDROITIN_DERMATAN_AXIS"),
    suggested_glycomaple_maps = "Fucosylation; Selectin ligand/sLeX; Hyaluronan; Chondroitin/dermatan sulfate",
    expected_glycostructures = "Reduced FUT7/selectin-ligand-like program with altered HA/GAG balance.",
    expected_key_drivers = "FUT7 negative driver; HA/GAG-axis genes depending on focus table"
  )
}

# ------------------------------------------------------------------------------
# Load inputs
# ------------------------------------------------------------------------------

message_ts("Loading project data.")

# The BeatAML2 memory helper is embedded above.

beat_file <- "data/processed/beataml2_norm_exp_target_genes_matrix.rds"
normal_file <- "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds"
metadata_file <- "results/tables/BeatAML2_metadata_merged.tsv"
match_file <- "results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv"
drivers_file <- "results/tables/BeatAML2_glycogene_driver_models.tsv"
compact_file <- "results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv"

if (!file.exists(beat_file)) stop("Missing: ", beat_file)
if (!file.exists(normal_file)) stop("Missing: ", normal_file)
if (!file.exists(metadata_file)) stop("Missing: ", metadata_file)
if (!file.exists(match_file)) stop("Missing: ", match_file)

beat_expr <- readRDS(beat_file)
rownames(beat_expr) <- clean_gene(rownames(beat_expr))

normal_cent <- readRDS(normal_file)
rownames(normal_cent) <- clean_gene(rownames(normal_cent))

metadata <- fread(metadata_file)
match_dt <- fread(match_file)

drivers <- if (file.exists(drivers_file)) fread(drivers_file) else data.table()
compact <- if (file.exists(compact_file)) fread(compact_file) else data.table()

modules <- load_modules_safe()
module_dt <- rbindlist(lapply(names(modules), function(m) {
  data.table(module = m, gene = clean_gene(modules[[m]]))
}), use.names = TRUE, fill = TRUE)
module_dt <- unique(module_dt[!is.na(gene) & gene != ""])

all_module_genes <- unique(module_dt$gene)
available_genes <- intersect(all_module_genes, intersect(rownames(beat_expr), rownames(normal_cent)))
message_ts("Available shared glycosylation-module genes: ", length(available_genes))

if (length(available_genes) < 50) {
  warning("Few shared module genes available. GlycoMaple inputs may be sparse.")
}

# Restrict expression matrices to shared glyco genes.
beat_expr <- beat_expr[available_genes, , drop = FALSE]
normal_cent <- normal_cent[available_genes, , drop = FALSE]

# ------------------------------------------------------------------------------
# Generate GlycoMaple inputs
# ------------------------------------------------------------------------------

manifest <- list()
hypotheses <- list()

for (case in selected_cases) {
  message_ts("Preparing GlycoMaple inputs for: ", case$case_id)

  label_col <- case$label_col
  if (!label_col %in% names(metadata)) {
    warning("Skipping ", case$case_id, ": metadata label column not found: ", label_col)
    next
  }

  pos_samples <- metadata[as.logical(get(label_col)) %in% TRUE, sample_id]
  pos_samples <- intersect(pos_samples, colnames(beat_expr))

  neg_samples <- metadata[as.logical(get(label_col)) %in% FALSE, sample_id]
  neg_samples <- intersect(neg_samples, colnames(beat_expr))

  if (length(pos_samples) < 5) {
    warning("Skipping ", case$case_id, ": fewer than 5 positive samples.")
    next
  }
  if (length(neg_samples) < 10) {
    warning("Comparator other-AML profile for ", case$case_id, " has fewer than 10 negative samples.")
  }

  aml_profile_raw <- make_profile(beat_expr, pos_samples)
  other_profile_raw <- make_profile(beat_expr, neg_samples)
  normal_profile_raw <- make_matched_normal_profile(normal_cent, match_dt, pos_samples)

  # Align names.
  genes <- intersect(names(aml_profile_raw), intersect(names(other_profile_raw), names(normal_profile_raw)))
  genes <- intersect(genes, available_genes)

  aml_profile_raw <- aml_profile_raw[genes]
  other_profile_raw <- other_profile_raw[genes]
  normal_profile_raw <- normal_profile_raw[genes]

  # Native nonnegative TPM-like values.
  aml_native <- to_native_glycomaple_value(aml_profile_raw, scale = aml_expression_scale)
  other_native <- to_native_glycomaple_value(other_profile_raw, scale = aml_expression_scale)
  normal_native <- to_native_glycomaple_value(normal_profile_raw, scale = normal_expression_scale)

  names(aml_native) <- genes
  names(other_native) <- genes
  names(normal_native) <- genes

  # Rank-scaled values on a common 0.1-100 range.
  aml_rank <- to_rankscaled_tpm(aml_profile_raw)
  other_rank <- to_rankscaled_tpm(other_profile_raw)
  normal_rank <- to_rankscaled_tpm(normal_profile_raw)

  names(aml_rank) <- genes
  names(other_rank) <- genes
  names(normal_rank) <- genes

  # File names.
  files <- list(
    native_aml = file.path(native_dir, paste0(case$case_id, "__AML_positive.csv")),
    native_normal = file.path(native_dir, paste0(case$case_id, "__matched_normal.csv")),
    native_other = file.path(native_dir, paste0(case$case_id, "__other_AML.csv")),
    rank_aml = file.path(rank_dir, paste0(case$case_id, "__AML_positive_rankscaled.csv")),
    rank_normal = file.path(rank_dir, paste0(case$case_id, "__matched_normal_rankscaled.csv")),
    rank_other = file.path(rank_dir, paste0(case$case_id, "__other_AML_rankscaled.csv"))
  )

  write_glycomaple_csv(genes, aml_native, files$native_aml)
  write_glycomaple_csv(genes, normal_native, files$native_normal)
  write_glycomaple_csv(genes, other_native, files$native_other)
  write_glycomaple_csv(genes, aml_rank, files$rank_aml)
  write_glycomaple_csv(genes, normal_rank, files$rank_normal)
  write_glycomaple_csv(genes, other_rank, files$rank_other)

  # Matched normal-cell-type composition.
  mct_comp <- match_dt[sample_id %in% pos_samples, .N, by = matched_normal_cell_type][order(-N)]
  mct_txt <- paste(paste0(mct_comp$matched_normal_cell_type, "=", mct_comp$N), collapse = "; ")

  # Focus table.
  focus <- make_focus_table(
    case = case,
    genes = genes,
    aml_native = aml_native,
    normal_native = normal_native,
    other_native = other_native,
    aml_rank = aml_rank,
    normal_rank = normal_rank,
    other_rank = other_rank,
    module_dt = module_dt,
    compact = compact,
    drivers = drivers
  )

  focus_file <- file.path(focus_dir, paste0(case$case_id, "__focus_genes_and_contrasts.tsv"))
  safe_fwrite(focus, focus_file, sep = "\t")

  # Compact ranked focus table for quick inspection.
  top_focus <- focus[
    order(driver_fdr_within_signature, -abs(log2FC_AML_vs_matched_normal_rankscaled)),
    .(
      gene,
      module,
      module_pretty,
      log2FC_AML_vs_matched_normal_rankscaled,
      log2FC_AML_vs_otherAML_rankscaled,
      driver_estimate,
      driver_fdr_within_signature,
      driver_direction
    )
  ]
  safe_fwrite(
    top_focus,
    file.path(focus_dir, paste0(case$case_id, "__top_focus_gene_ranking.tsv")),
    sep = "\t"
  )

  manifest[[length(manifest) + 1L]] <- data.table(
    case_id = case$case_id,
    case_name = case$case_name,
    signature = case$signature,
    label_col = label_col,
    n_positive_samples = length(pos_samples),
    n_other_AML_samples = length(neg_samples),
    n_glyco_genes_in_csv = length(genes),
    matched_normal_celltype_composition = mct_txt,
    focus_modules = paste(case$focus_modules, collapse = "; "),
    suggested_glycomaple_maps = case$suggested_glycomaple_maps,
    native_AML_positive_csv = files$native_aml,
    native_matched_normal_csv = files$native_normal,
    native_other_AML_csv = files$native_other,
    rankscaled_AML_positive_csv = files$rank_aml,
    rankscaled_matched_normal_csv = files$rank_normal,
    rankscaled_other_AML_csv = files$rank_other,
    focus_gene_table = focus_file
  )

  # Hypothesis table.
  # Pull top driver genes directly from focus table when possible.
  driver_hits <- focus[is.finite(driver_fdr_within_signature)][order(driver_fdr_within_signature)]
  top_positive <- driver_hits[driver_estimate > 0, safe_collapse(gene, 10)]
  top_negative <- driver_hits[driver_estimate < 0, safe_collapse(gene, 10)]

  hypotheses[[length(hypotheses) + 1L]] <- data.table(
    case_id = case$case_id,
    case_name = case$case_name,
    signature = case$signature,
    focus_modules = paste(case$focus_modules, collapse = "; "),
    suggested_glycomaple_maps = case$suggested_glycomaple_maps,
    expected_glycostructures = case$expected_glycostructures,
    expected_key_drivers_from_prior_models = case$expected_key_drivers,
    top_positive_driver_genes_in_focus_table = top_positive,
    top_negative_driver_genes_in_focus_table = top_negative,
    recommended_primary_comparison = "rankscaled AML_positive vs matched_normal for cross-resource visualization",
    recommended_secondary_comparison = "native AML_positive vs other_AML for within-BeatAML2 subtype specificity"
  )
}

manifest_dt <- rbindlist(manifest, use.names = TRUE, fill = TRUE)
hypotheses_dt <- rbindlist(hypotheses, use.names = TRUE, fill = TRUE)

safe_fwrite(manifest_dt, file.path(output_root, "GlycoMaple_upload_manifest.tsv"), sep = "\t")
safe_fwrite(hypotheses_dt, file.path(output_root, "GlycoMaple_expected_glycostructure_hypotheses.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# Markdown comparison plan
# ------------------------------------------------------------------------------

plan_lines <- c(
  "# GlycoMaple upload and comparison plan",
  "",
  "## Purpose",
  "",
  "These files are intended for visualizing selected AML subtype glycosylation pathway stories in GlycoMaple.",
  "Use the model and classifier outputs for statistical inference; use GlycoMaple pathway maps for visual/mechanistic illustration.",
  "",
  "## Which files to upload",
  "",
  "Each CSV has exactly two columns: `Gene ID` and `TPM value`.",
  "",
  "Two value modes are provided:",
  "",
  "1. `rankscaled_csv/`: recommended for AML subtype vs matched normal visualization because BeatAML2 and Hay/HCA normal data come from different sources.",
  "2. `native_csv/`: recommended for AML subtype vs other AML comparisons within BeatAML2.",
  "",
  "## Recommended figures",
  "",
  "### Figure option A: CBFB::MYH11 GAG / heparan sulfate / hyaluronan remodeling",
  "",
  "Upload:",
  "- `rankscaled_csv/CBFB_MYH11_GAG_HS_HA__AML_positive_rankscaled.csv`",
  "- `rankscaled_csv/CBFB_MYH11_GAG_HS_HA__matched_normal_rankscaled.csv`",
  "",
  "Use Compare in GlycoMaple and focus on:",
  "- Heparan sulfate",
  "- Chondroitin/dermatan sulfate",
  "- Hyaluronan",
  "",
  "Expected interpretation:",
  "CBFB::MYH11 AML should show increased GAG/heparan sulfate/hyaluronan pathway usage, with drivers such as CHST12, HS3ST3A1, NDST3, EXT1/EXT2, HYAL2, HAS3, and CD44.",
  "",
  "### Figure option B: NPM1 fucosylation/selectin-ligand remodeling",
  "",
  "Upload:",
  "- `rankscaled_csv/NPM1_FUCOSYLATION_SLEX_GANGLIOSIDE_NGLYCAN__AML_positive_rankscaled.csv`",
  "- `rankscaled_csv/NPM1_FUCOSYLATION_SLEX_GANGLIOSIDE_NGLYCAN__matched_normal_rankscaled.csv`",
  "",
  "Use Compare and focus on:",
  "- Fucosylation",
  "- Selectin ligand / sLeX",
  "- Glycosphingolipid / ganglioside",
  "- N-glycan processing",
  "",
  "Expected interpretation:",
  "NPM1-mutated AML should show relative fucosylation/selectin-ligand gain with relative reduction of ganglioside/N-glycan branching programs.",
  "",
  "### Figure option C: PML::RARA broad nucleotide-sugar / N-glycan / GAG remodeling",
  "",
  "Upload:",
  "- `rankscaled_csv/PML_RARA_NGLYCAN_NUCLEOTIDE_SUGAR_GAG__AML_positive_rankscaled.csv`",
  "- `rankscaled_csv/PML_RARA_NGLYCAN_NUCLEOTIDE_SUGAR_GAG__matched_normal_rankscaled.csv`",
  "",
  "Use Compare and focus on:",
  "- Nucleotide-sugar synthesis / transport",
  "- N-glycan ER/dolichol assembly",
  "- N-glycan processing",
  "- Chondroitin/dermatan sulfate",
  "- Fucosylation / sialylation",
  "",
  "Expected interpretation:",
  "PML::RARA AML should show broad pathway activation involving precursor supply, N-glycan processing, GAG remodeling, and terminal glycosylation potential.",
  "",
  "## Recommended controls",
  "",
  "For subtype specificity within BeatAML2, compare:",
  "- `native_csv/<case>__AML_positive.csv`",
  "- `native_csv/<case>__other_AML.csv`",
  "",
  "## Output interpretation caveat",
  "",
  "GlycoMaple estimates pathway potential from enzyme/glycogene expression. These files do not prove final glycan abundance; they visualize predicted pathway usage and expected structural tendencies for manuscript illustration."
)

writeLines(plan_lines, file.path(output_root, "GlycoMaple_comparison_plan.md"))

message_ts("Saved GlycoMaple input files in: ", output_root)
message_ts("Primary manifest: ", file.path(output_root, "GlycoMaple_upload_manifest.tsv"))
message_ts("Comparison plan: ", file.path(output_root, "GlycoMaple_comparison_plan.md"))
message_ts("Done.")
}))

# ============================================================================
# Stage 24b_glycomaple_matrix: Prepare GlycoMaple comparison matrices
# Original component: 24b_prepare_glycomaple_single_matrix.R
# ============================================================================
.aml_stage("24b_glycomaple_matrix", "Prepare GlycoMaple comparison matrices", local({
# ==============================================================================
# scripts/24b_prepare_glycomaple_single_matrix.R
# Prepare one GlycoMaple-oriented expression matrix:
#   rows = all glycorelevant genes
#   columns = AML subtype profiles, matched-normal profiles, and simple controls
#
# This replaces the multi-file version of script 24 with a simpler manuscript
# workflow. The single CSV can be inspected in Excel/R and individual columns can
# be exported/uploaded to GlycoMaple if needed.
#
# Main outputs:
#   results/glycomaple_inputs_single/GlycoMaple_single_matrix_rankscaled.csv
#   results/glycomaple_inputs_single/GlycoMaple_single_matrix_native.csv
#   results/glycomaple_inputs_single/GlycoMaple_single_matrix_column_dictionary.tsv
#   results/glycomaple_inputs_single/GlycoMaple_simple_comparison_plan.tsv
#   results/glycomaple_inputs_single/GlycoMaple_expected_structure_notes.tsv
#   results/glycomaple_inputs_single/GlycoMaple_focus_gene_table.tsv
#
# Optional convenience:
#   results/glycomaple_inputs_single/two_column_exports/*.csv
#
# Recommended comparisons for manuscript illustration:
#   1. CBFB::MYH11 AML vs matched normal: HS/GAG/hyaluronan remodeling
#   2. NPM1-mutated AML vs matched normal and non-NPM1 AML: fucosylation/sLeX axis
#   3. PML::RARA AML vs matched normal: nucleotide-sugar/N-glycan/GAG remodeling
#   4. Optional RUNX1::RUNX1T1 AML vs matched normal/non-fusion AML: FUT7/sLeX reduction
#
# Run:
#   source("scripts/24b_prepare_glycomaple_single_matrix.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  fwrite(dt, file, sep = sep)
  invisible(file)
}

clean_gene <- function(x) {
  x <- as.character(x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\..*$", "", x)
  toupper(trimws(x))
}

pretty_module <- function(x) {
  y <- gsub("_", " ", x)
  y <- gsub("GLYCOSPHINGOLIPID GANGLIOSIDE", "Glycosphingolipid/ganglioside", y)
  y <- gsub("SELECTIN LIGAND SLEX", "Selectin ligand/sLeX", y)
  y <- gsub("N GLYCAN", "N-glycan", y)
  y <- gsub("O GLCNAC", "O-GlcNAc", y)
  y <- tools::toTitleCase(tolower(y))
  y <- gsub("Slex", "sLeX", y)
  y <- gsub("Glcnac", "GlcNAc", y)
  y
}

safe_collapse <- function(x, n = 10) {
  x <- unique(as.character(na.omit(x)))
  x <- x[x != ""]
  if (length(x) == 0) return(NA_character_)
  paste(head(x, n), collapse = "; ")
}

load_modules_safe <- function() {
  if (exists("load_glyco_modules")) {
    mods <- load_glyco_modules()
    mods <- lapply(mods, clean_gene)
    return(mods)
  }

  candidate_files <- c(
    "resources/glyco_modules_curated.tsv",
    "results/tables/glyco_modules_curated.tsv"
  )
  f <- candidate_files[file.exists(candidate_files)][1]
  if (is.na(f)) {
    stop("Cannot find glyco module definitions. Source R/beataml2_memory_utils.R first or provide resources/glyco_modules_curated.tsv.")
  }

  dt <- fread(f)
  gene_col <- intersect(c("gene_symbol", "gene", "Gene", "SYMBOL", "symbol"), names(dt))[1]
  if (is.na(gene_col) || !"module" %in% names(dt)) {
    stop("Module file must contain module and gene/gene_symbol columns: ", f)
  }
  setnames(dt, gene_col, "gene_symbol")
  split(clean_gene(dt$gene_symbol), dt$module)
}

make_profile <- function(expr_mat, samples) {
  samples <- intersect(samples, colnames(expr_mat))
  out <- rep(NA_real_, nrow(expr_mat))
  names(out) <- rownames(expr_mat)
  if (length(samples) == 0) return(out)
  out <- matrixStats::rowMedians(as.matrix(expr_mat[, samples, drop = FALSE]), na.rm = TRUE)
  names(out) <- rownames(expr_mat)
  out
}

make_centroid_profile <- function(expr_mat, columns) {
  columns <- intersect(columns, colnames(expr_mat))
  out <- rep(NA_real_, nrow(expr_mat))
  names(out) <- rownames(expr_mat)
  if (length(columns) == 0) return(out)
  out <- matrixStats::rowMedians(as.matrix(expr_mat[, columns, drop = FALSE]), na.rm = TRUE)
  names(out) <- rownames(expr_mat)
  out
}

make_matched_normal_profile <- function(cent_mat, match_dt, samples) {
  md <- match_dt[sample_id %in% samples]
  md <- md[!is.na(matched_normal_cell_type) & matched_normal_cell_type %in% colnames(cent_mat)]
  out <- rep(NA_real_, nrow(cent_mat))
  names(out) <- rownames(cent_mat)
  if (nrow(md) == 0) return(out)

  # Repeat centroids according to matched-normal distribution among subtype-positive samples.
  out <- matrixStats::rowMedians(as.matrix(cent_mat[, md$matched_normal_cell_type, drop = FALSE]), na.rm = TRUE)
  names(out) <- rownames(cent_mat)
  out
}

to_native_nonnegative <- function(x, scale = c("auto", "identity", "log2_plus1")) {
  scale <- match.arg(scale)
  x <- as.numeric(x)
  x[!is.finite(x)] <- NA_real_

  if (scale == "auto") {
    q99 <- suppressWarnings(as.numeric(quantile(x, 0.99, na.rm = TRUE)))
    med <- suppressWarnings(median(x, na.rm = TRUE))
    # BeatAML2 normalized values appear log-like in this project.
    if (is.finite(q99) && q99 <= 30 && is.finite(med) && med <= 15) {
      scale <- "log2_plus1"
    } else {
      scale <- "identity"
    }
  }

  y <- if (scale == "log2_plus1") 2^x - 1 else x
  y[!is.finite(y)] <- 0
  pmax(y, 0)
}

rankscale_matrix_columns <- function(mat, min_value = 0.1, max_value = 100) {
  mat <- as.matrix(mat)
  out <- matrix(min_value, nrow = nrow(mat), ncol = ncol(mat))
  rownames(out) <- rownames(mat)
  colnames(out) <- colnames(mat)

  for (j in seq_len(ncol(mat))) {
    x <- as.numeric(mat[, j])
    ok <- is.finite(x)
    if (sum(ok) <= 2) next
    r <- rank(x[ok], ties.method = "average")
    p <- (r - 0.5) / length(r)
    out[ok, j] <- min_value + (max_value - min_value) * (p^1.5)
  }

  out
}

write_two_column_exports <- function(mat, out_dir) {
  safe_mkdir(out_dir)
  for (cc in colnames(mat)) {
    dt <- data.table(
      `Gene ID` = rownames(mat),
      `TPM value` = round(as.numeric(mat[, cc]), 5)
    )
    file <- file.path(out_dir, paste0(gsub("[^A-Za-z0-9_]+", "_", cc), ".csv"))
    fwrite(dt, file)
  }
}

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

out_root <- "results/glycomaple_inputs_single"
safe_mkdir(out_root)
safe_mkdir(file.path(out_root, "two_column_exports", "rankscaled"))
safe_mkdir(file.path(out_root, "two_column_exports", "native"))

# Keep this FALSE unless you want a fourth optional comparison.
include_optional_runx1_runx1t1 <- FALSE

# Selected columns/stories.
selected_cases <- data.table(
  case_id = c(
    "CBFB_MYH11",
    "NPM1",
    "PML_RARA",
    "RUNX1_RUNX1T1"
  ),
  label_col = c(
    "fusion_CBFB_MYH11",
    "mut_NPM1",
    "fusion_PML_RARA",
    "fusion_RUNX1_RUNX1T1"
  ),
  include_case = c(TRUE, TRUE, TRUE, include_optional_runx1_runx1t1),
  case_name = c(
    "CBFB::MYH11 AML",
    "NPM1-mutated AML",
    "PML::RARA AML",
    "RUNX1::RUNX1T1 AML"
  ),
  focus_modules = c(
    "GAG_HEPARAN_SULFATE_AXIS;GAG_CHONDROITIN_DERMATAN_AXIS;HYALURONAN_AXIS",
    "FUCOSYLATION_GLOBAL;SELECTIN_LIGAND_SLEX_AXIS;GLYCOSPHINGOLIPID_GANGLIOSIDE_AXIS;N_GLYCAN_PROCESSING_COMPLEX_BRANCHING",
    "NUCLEOTIDE_SUGAR_SYNTHESIS_TRANSPORT;N_GLYCAN_ER_DOLICHOL_ASSEMBLY;N_GLYCAN_PROCESSING_COMPLEX_BRANCHING;GAG_CHONDROITIN_DERMATAN_AXIS;FUCOSYLATION_GLOBAL;SIALYLATION_GLOBAL",
    "FUCOSYLATION_GLOBAL;SELECTIN_LIGAND_SLEX_AXIS;HYALURONAN_AXIS;GAG_CHONDROITIN_DERMATAN_AXIS"
  ),
  expected_story = c(
    "GAG/heparan-sulfate/chondroitin-dermatan/hyaluronan remodeling, driven by CHST12, DSE, HS3ST3A1, NDST3, EXT1/EXT2, HYAL2/HAS/CD44-axis genes.",
    "Fucosylation/selectin-ligand/sLeX gain with relative ganglioside and N-glycan branching reduction; key drivers include GMDS, GCNT1, MAN1A1 and B4GALT6.",
    "Broad nucleotide-sugar, N-glycan, GAG and terminal glycosylation remodeling; key drivers include UGP2, RPN1, CHST11 and pathway-specific ALG/DPM/MGAT/FUT/ST genes.",
    "Reduced FUT7/selectin-ligand-like program with altered hyaluronan/GAG balance."
  )
)[include_case == TRUE]

# Normal reference columns to include as independent columns in the matrix.
# Only columns present in Hay/HCA centroids will be used.
normal_reference_columns <- c(
  "CD34+ HSC",
  "CD34+ MultiLin",
  "CD34+ Gran",
  "Neutrophil",
  "Monocyte",
  "Dendritic Cell"
)

# ------------------------------------------------------------------------------
# Load inputs
# ------------------------------------------------------------------------------

message_ts("Loading project data.")

# The BeatAML2 memory helper is embedded above.

beat_file <- "data/processed/beataml2_norm_exp_target_genes_matrix.rds"
normal_file <- "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds"
metadata_file <- "results/tables/BeatAML2_metadata_merged.tsv"
match_file <- "results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv"
driver_file <- "results/tables/BeatAML2_glycogene_driver_models.tsv"
compact_file <- "results/tables/BeatAML2_module_residual_multivariable_compact_mutation_fusion_models.tsv"

if (!file.exists(beat_file)) stop("Missing: ", beat_file)
if (!file.exists(normal_file)) stop("Missing: ", normal_file)
if (!file.exists(metadata_file)) stop("Missing: ", metadata_file)
if (!file.exists(match_file)) stop("Missing: ", match_file)

beat_expr <- readRDS(beat_file)
rownames(beat_expr) <- clean_gene(rownames(beat_expr))

normal_cent <- readRDS(normal_file)
rownames(normal_cent) <- clean_gene(rownames(normal_cent))

metadata <- fread(metadata_file)
match_dt <- fread(match_file)
drivers <- if (file.exists(driver_file)) fread(driver_file) else data.table()
compact <- if (file.exists(compact_file)) fread(compact_file) else data.table()

modules <- load_modules_safe()
module_dt <- rbindlist(lapply(names(modules), function(m) {
  data.table(module = m, gene = clean_gene(modules[[m]]))
}), use.names = TRUE, fill = TRUE)
module_dt <- unique(module_dt[!is.na(gene) & gene != ""])

glyco_genes <- sort(unique(module_dt$gene))
shared_genes <- intersect(glyco_genes, intersect(rownames(beat_expr), rownames(normal_cent)))

message_ts("Total glycorelevant module genes: ", length(glyco_genes))
message_ts("Shared BeatAML2/Hay-HCA glycorelevant genes: ", length(shared_genes))

if (length(shared_genes) < 50) {
  warning("Fewer than 50 shared glycorelevant genes found. Check gene-symbol mapping.")
}

beat_expr <- beat_expr[shared_genes, , drop = FALSE]
normal_cent <- normal_cent[shared_genes, , drop = FALSE]

# ------------------------------------------------------------------------------
# Build profile matrix
# ------------------------------------------------------------------------------

message_ts("Building single GlycoMaple profile matrix.")

profile_list_raw <- list()
profile_meta <- list()

# Broad / reference normal profiles.
present_normals <- intersect(normal_reference_columns, colnames(normal_cent))
for (ct in present_normals) {
  colname <- paste0("NORMAL__", gsub("[^A-Za-z0-9]+", "_", ct))
  profile_list_raw[[colname]] <- normal_cent[, ct]
  profile_meta[[length(profile_meta) + 1L]] <- data.table(
    column_name = colname,
    profile_type = "normal_reference_cell_type",
    case_id = NA_character_,
    label_col = NA_character_,
    n_samples_or_centroids = 1L,
    description = paste0("Hay/HCA normal reference centroid: ", ct),
    focus_modules = NA_character_
  )
}

# Global AML and matched-normal reference.
all_aml_samples <- intersect(metadata$sample_id, colnames(beat_expr))
profile_list_raw[["AML__ALL_BEATAML2"]] <- make_profile(beat_expr, all_aml_samples)
profile_meta[[length(profile_meta) + 1L]] <- data.table(
  column_name = "AML__ALL_BEATAML2",
  profile_type = "all_AML",
  case_id = "ALL_AML",
  label_col = NA_character_,
  n_samples_or_centroids = length(all_aml_samples),
  description = "Median BeatAML2 profile across all AML samples",
  focus_modules = NA_character_
)

# Case-specific AML, other-AML, and matched-normal profiles.
for (i in seq_len(nrow(selected_cases))) {
  case <- selected_cases[i]
  label_col <- case$label_col

  if (!label_col %in% names(metadata)) {
    warning("Skipping ", case$case_id, ": label column absent: ", label_col)
    next
  }

  pos_samples <- metadata[as.logical(get(label_col)) %in% TRUE, sample_id]
  neg_samples <- metadata[as.logical(get(label_col)) %in% FALSE, sample_id]
  pos_samples <- intersect(pos_samples, colnames(beat_expr))
  neg_samples <- intersect(neg_samples, colnames(beat_expr))

  if (length(pos_samples) < 5) {
    warning("Skipping ", case$case_id, ": fewer than 5 positive BeatAML2 samples.")
    next
  }

  pos_col <- paste0("AML__", case$case_id, "__POSITIVE")
  neg_col <- paste0("AML__", case$case_id, "__OTHER_AML")
  norm_col <- paste0("NORMAL_MATCHED__", case$case_id)

  profile_list_raw[[pos_col]] <- make_profile(beat_expr, pos_samples)
  profile_list_raw[[neg_col]] <- make_profile(beat_expr, neg_samples)
  profile_list_raw[[norm_col]] <- make_matched_normal_profile(normal_cent, match_dt, pos_samples)

  mct_comp <- match_dt[sample_id %in% pos_samples, .N, by = matched_normal_cell_type][order(-N)]
  mct_txt <- paste(paste0(mct_comp$matched_normal_cell_type, "=", mct_comp$N), collapse = "; ")

  profile_meta[[length(profile_meta) + 1L]] <- data.table(
    column_name = pos_col,
    profile_type = "AML_subtype_positive",
    case_id = case$case_id,
    label_col = label_col,
    n_samples_or_centroids = length(pos_samples),
    description = paste0(case$case_name, " positive median profile"),
    focus_modules = case$focus_modules
  )
  profile_meta[[length(profile_meta) + 1L]] <- data.table(
    column_name = neg_col,
    profile_type = "AML_subtype_negative_comparator",
    case_id = case$case_id,
    label_col = label_col,
    n_samples_or_centroids = length(neg_samples),
    description = paste0("Other BeatAML2 AML samples excluding ", case$case_name),
    focus_modules = case$focus_modules
  )
  profile_meta[[length(profile_meta) + 1L]] <- data.table(
    column_name = norm_col,
    profile_type = "matched_normal_comparator",
    case_id = case$case_id,
    label_col = label_col,
    n_samples_or_centroids = nrow(mct_comp),
    description = paste0("Matched normal Hay/HCA profile using subtype-positive nearest-normal distribution: ", mct_txt),
    focus_modules = case$focus_modules
  )
}

raw_mat <- do.call(cbind, profile_list_raw)
rownames(raw_mat) <- shared_genes

# Native nonnegative matrix:
# BeatAML2 and Hay/HCA are log-like. Convert log2-ish values to nonnegative TPM-like
# for pathway visualization, not for statistical inference.
native_mat <- raw_mat
aml_cols <- grep("^AML__", colnames(native_mat), value = TRUE)
normal_cols <- grep("^NORMAL", colnames(native_mat), value = TRUE)

for (cc in aml_cols) {
  native_mat[, cc] <- to_native_nonnegative(native_mat[, cc], scale = "auto")
}
for (cc in normal_cols) {
  native_mat[, cc] <- to_native_nonnegative(native_mat[, cc], scale = "log2_plus1")
}

# Rank-scaled matrix, recommended for subtype-vs-normal across data resources.
rank_mat <- rankscale_matrix_columns(raw_mat, min_value = 0.1, max_value = 100)

# Write single matrices.
native_dt <- data.table(`Gene ID` = rownames(native_mat), as.data.table(round(native_mat, 5)))
rank_dt <- data.table(`Gene ID` = rownames(rank_mat), as.data.table(round(rank_mat, 5)))

fwrite(native_dt, file.path(out_root, "GlycoMaple_single_matrix_native.csv"))
fwrite(rank_dt, file.path(out_root, "GlycoMaple_single_matrix_rankscaled.csv"))

profile_meta_dt <- rbindlist(profile_meta, use.names = TRUE, fill = TRUE)
safe_fwrite(profile_meta_dt, file.path(out_root, "GlycoMaple_single_matrix_column_dictionary.tsv"), sep = "\t")

# Optional two-column exports if needed for direct GlycoMaple upload.
write_two_column_exports(rank_mat, file.path(out_root, "two_column_exports", "rankscaled"))
write_two_column_exports(native_mat, file.path(out_root, "two_column_exports", "native"))

# ------------------------------------------------------------------------------
# Focus gene table and simple comparison list
# ------------------------------------------------------------------------------

message_ts("Creating focus gene and comparison tables.")

# Prepare driver and compact columns.
if (nrow(drivers) > 0) {
  if (!"term_clean" %in% names(drivers)) {
    if ("target_term" %in% names(drivers)) {
      drivers[, term_clean := sub("^mut_", "", sub("^fusion_", "", target_term))]
    } else {
      drivers[, term_clean := NA_character_]
    }
  }
  if (!"fdr_within_signature" %in% names(drivers)) {
    drivers[, fdr_within_signature := p.adjust(p_value, method = "BH"), by = signature]
  }
}

if (nrow(compact) > 0) {
  if (!"term_clean" %in% names(compact)) {
    if ("term" %in% names(compact)) {
      compact[, term_clean := sub("^mut_", "", sub("^fusion_", "", term))]
    } else {
      compact[, term_clean := NA_character_]
    }
  }
}

focus_rows <- list()
comparison_rows <- list()
notes_rows <- list()

for (i in seq_len(nrow(selected_cases))) {
  case <- selected_cases[i]
  focus_modules <- strsplit(case$focus_modules, ";", fixed = TRUE)[[1]]
  pos_col <- paste0("AML__", case$case_id, "__POSITIVE")
  neg_col <- paste0("AML__", case$case_id, "__OTHER_AML")
  norm_col <- paste0("NORMAL_MATCHED__", case$case_id)

  if (!all(c(pos_col, neg_col, norm_col) %in% colnames(rank_mat))) next

  genes_case <- unique(module_dt[module %in% focus_modules, gene])
  genes_case <- intersect(genes_case, rownames(rank_mat))

  dt <- data.table(gene = genes_case)
  dt <- merge(dt, module_dt[module %in% focus_modules, .(gene, module)], by = "gene", all.x = TRUE, allow.cartesian = TRUE)
  dt[, case_id := case$case_id]
  dt[, case_name := case$case_name]
  dt[, module_pretty := pretty_module(module)]

  # Expression/rankscaled contrasts.
  dt[, AML_positive_rankscaled := rank_mat[gene, pos_col]]
  dt[, matched_normal_rankscaled := rank_mat[gene, norm_col]]
  dt[, other_AML_rankscaled := rank_mat[gene, neg_col]]
  dt[, AML_positive_native := native_mat[gene, pos_col]]
  dt[, matched_normal_native := native_mat[gene, norm_col]]
  dt[, other_AML_native := native_mat[gene, neg_col]]

  dt[, log2FC_rankscaled_AML_vs_matched_normal := log2((AML_positive_rankscaled + 1) / (matched_normal_rankscaled + 1))]
  dt[, log2FC_rankscaled_AML_vs_other_AML := log2((AML_positive_rankscaled + 1) / (other_AML_rankscaled + 1))]
  dt[, log2FC_native_AML_vs_other_AML := log2((AML_positive_native + 1) / (other_AML_native + 1))]

  # Add module model effects.
  if (nrow(compact) > 0) {
    cc <- compact[term_clean == case$case_id & module %in% focus_modules]
    cc <- cc[, .(module, module_model_estimate = estimate, module_model_fdr = fdr)]
    dt <- merge(dt, cc, by = "module", all.x = TRUE)
  } else {
    dt[, module_model_estimate := NA_real_]
    dt[, module_model_fdr := NA_real_]
  }

  # Add gene-driver effects.
  if (nrow(drivers) > 0) {
    dd <- drivers[term_clean == case$case_id & module %in% focus_modules]
    dd <- dd[, .(
      gene,
      module,
      driver_estimate = estimate,
      driver_p_value = p_value,
      driver_fdr_within_signature = fdr_within_signature,
      driver_direction = fifelse(estimate > 0, "positive_driver", "negative_driver")
    )]
    dt <- merge(dt, dd, by = c("gene", "module"), all.x = TRUE)
  } else {
    dt[, driver_estimate := NA_real_]
    dt[, driver_p_value := NA_real_]
    dt[, driver_fdr_within_signature := NA_real_]
    dt[, driver_direction := NA_character_]
  }

  focus_rows[[length(focus_rows) + 1L]] <- dt

  comparison_rows[[length(comparison_rows) + 1L]] <- data.table(
    priority = c("Primary", "Secondary"),
    case_id = case$case_id,
    case_name = case$case_name,
    comparison = c(
      paste0(pos_col, " vs ", norm_col),
      paste0(pos_col, " vs ", neg_col)
    ),
    matrix_to_use = c(
      "GlycoMaple_single_matrix_rankscaled.csv",
      "GlycoMaple_single_matrix_native.csv"
    ),
    glycomaple_upload_columns = c(
      paste(pos_col, norm_col, sep = "; "),
      paste(pos_col, neg_col, sep = "; ")
    ),
    focus_modules = case$focus_modules,
    expected_story = case$expected_story,
    suggested_use = c(
      "Main subtype-vs-normal pathway illustration",
      "Subtype-specificity within BeatAML2 AML"
    )
  )

  notes_rows[[length(notes_rows) + 1L]] <- data.table(
    case_id = case$case_id,
    case_name = case$case_name,
    focus_modules = case$focus_modules,
    expected_structure_or_pathway_usage = case$expected_story,
    positive_column = pos_col,
    matched_normal_column = norm_col,
    other_AML_column = neg_col
  )
}

focus_dt <- rbindlist(focus_rows, use.names = TRUE, fill = TRUE)
comparison_dt <- rbindlist(comparison_rows, use.names = TRUE, fill = TRUE)
notes_dt <- rbindlist(notes_rows, use.names = TRUE, fill = TRUE)

if (nrow(focus_dt) > 0) {
  focus_dt <- focus_dt[order(case_id, module, driver_fdr_within_signature, -abs(log2FC_rankscaled_AML_vs_matched_normal))]
}

safe_fwrite(focus_dt, file.path(out_root, "GlycoMaple_focus_gene_table.tsv"), sep = "\t")
safe_fwrite(comparison_dt, file.path(out_root, "GlycoMaple_simple_comparison_plan.tsv"), sep = "\t")
safe_fwrite(notes_dt, file.path(out_root, "GlycoMaple_expected_structure_notes.tsv"), sep = "\t")

# A very short markdown guide.
guide <- c(
  "# GlycoMaple single-matrix guide",
  "",
  "## Main file",
  "",
  "`GlycoMaple_single_matrix_rankscaled.csv` contains all glycorelevant genes as rows and all selected AML/normal profiles as columns.",
  "",
  "Use rank-scaled values for subtype-vs-normal comparisons because BeatAML2 and Hay/HCA are different data resources.",
  "",
  "Use `GlycoMaple_single_matrix_native.csv` mainly for subtype-positive AML vs other AML within BeatAML2.",
  "",
  "## Recommended comparisons",
  "",
  "1. `AML__CBFB_MYH11__POSITIVE` vs `NORMAL_MATCHED__CBFB_MYH11`",
  "   - Focus: heparan sulfate, chondroitin/dermatan sulfate, hyaluronan.",
  "",
  "2. `AML__NPM1__POSITIVE` vs `NORMAL_MATCHED__NPM1`, and optionally vs `AML__NPM1__OTHER_AML`",
  "   - Focus: fucosylation, selectin-ligand/sLeX, ganglioside, N-glycan processing.",
  "",
  "3. `AML__PML_RARA__POSITIVE` vs `NORMAL_MATCHED__PML_RARA`",
  "   - Focus: nucleotide-sugar synthesis/transport, N-glycan precursor assembly/processing, GAG, fucosylation/sialylation.",
  "",
  "Optional:",
  "",
  "4. `AML__RUNX1_RUNX1T1__POSITIVE` vs `NORMAL_MATCHED__RUNX1_RUNX1T1` if optional RUNX1::RUNX1T1 is enabled in the script.",
  "",
  "## Practical note",
  "",
  "If GlycoMaple requires a two-column file, use the files in `two_column_exports/rankscaled/` or `two_column_exports/native/`.",
  "They are automatically generated from the same single matrix."
)

writeLines(guide, file.path(out_root, "GlycoMaple_single_matrix_guide.md"))

message_ts("Saved single-matrix GlycoMaple inputs in: ", out_root)
message_ts("Main rank-scaled matrix: ", file.path(out_root, "GlycoMaple_single_matrix_rankscaled.csv"))
message_ts("Main native matrix: ", file.path(out_root, "GlycoMaple_single_matrix_native.csv"))
message_ts("Simple comparison plan: ", file.path(out_root, "GlycoMaple_simple_comparison_plan.tsv"))
message_ts("Done.")
}))

# ============================================================================
# Stage 25_literature_axes: Construct literature-guided candidate axes
# Original component: 25_literature_guided_glyco_axes_and_glycomaple_extensions.R
# ============================================================================
.aml_stage("25_literature_axes", "Construct literature-guided candidate axes", local({
# ==============================================================================
# scripts/25_literature_guided_glyco_axes_and_glycomaple_extensions.R
# Literature-guided targeted glycosylation analyses for GlycoBM AML manuscript.
#
# v4 update, 2026-08-17:
#   - Fixes data.table cartesian join/dcast issue during axis-module correlations by
#     explicitly collapsing duplicate sample_id-axis_id and sample_id-module entries.
#   - Replaces Unicode Delta in plot labels with ASCII "Delta" for Windows devices.
#
# Purpose:
#   Adds manuscript-oriented analyses motivated by recent AML glycosylation papers:
#     - ST3GAL4/Siglec-9 N-sialoglycan immune-evasion axis
#     - CD43/SPN sialomucin glyco-immune barrier axis
#     - E-selectin/sLeX/fucosylation niche-resistance axis
#     - FLT3/KIT N-glycan maturation and drug-vulnerability axis
#     - glycosphingolipid/ganglioside differentiation axis
#     - GAG/hyaluronan ECM/niche axis
#     - O-GlcNAc/hexosamine/chromatin-linked axis
#
# Main outputs:
#   results/literature_guided_axes/Targeted_glyco_literature_axis_gene_definitions.tsv
#   results/literature_guided_axes/Targeted_glyco_axis_score_by_sample_BeatAML2.tsv
#   results/literature_guided_axes/Targeted_glyco_axis_score_subtype_tests_BeatAML2.tsv
#   results/literature_guided_axes/Targeted_glyco_gene_residual_subtype_tests_BeatAML2.tsv
#   results/literature_guided_axes/Targeted_glyco_axis_module_correlations_BeatAML2.tsv
#   results/literature_guided_axes/Literature_supported_glyco_vulnerability_axes.tsv
#
#   results/literature_guided_axes/figures/Fig25A_axis_score_heatmap_BeatAML2.pdf/png
#   results/literature_guided_axes/figures/Fig25B_axis_module_correlation_heatmap_BeatAML2.pdf/png
#   results/literature_guided_axes/figures/Fig25C_target_gene_residual_heatmap_BeatAML2.pdf/png
#   results/literature_guided_axes/figures/Fig25D_selected_axis_boxplots_BeatAML2.pdf/png
#   results/literature_guided_axes/CD43_sialomucin_barrier_axis_gene_definitions.tsv
#   results/literature_guided_axes/CD43_sialomucin_barrier_axis_subtype_tests_BeatAML2.tsv
#   results/literature_guided_axes/CD43_sialomucin_barrier_axis_gene_subtype_tests_BeatAML2.tsv
#   results/literature_guided_axes/figures/Fig25F_CD43_barrier_axis_boxplots_BeatAML2.pdf/png
#   results/literature_guided_axes/figures/Fig25G_CD43_barrier_gene_heatmap_BeatAML2.pdf/png
#   results/literature_guided_axes/figures/Fig25H_CD43_barrier_module_correlations_BeatAML2.pdf/png
#
# Optional TCGA outputs if TCGA matrix/metadata exist:
#   results/literature_guided_axes/Targeted_glyco_axis_score_by_sample_TCGA.tsv
#   results/literature_guided_axes/Targeted_glyco_axis_score_subtype_tests_TCGA.tsv
#   results/literature_guided_axes/figures/Fig25E_axis_score_heatmap_TCGA.pdf/png
#
# Extended GlycoMaple helper outputs:
#   results/glycomaple_inputs_extended/GlycoMaple_extended_literature_subtype_matrix_rankscaled.csv
#   results/glycomaple_inputs_extended/GlycoMaple_extended_literature_subtype_matrix_native.csv
#   results/glycomaple_inputs_extended/GlycoMaple_extended_column_dictionary.tsv
#   results/glycomaple_inputs_extended/GlycoMaple_extended_comparison_plan.tsv
#   results/glycomaple_inputs_extended/two_column_exports/rankscaled/*.csv
#   results/glycomaple_inputs_extended/two_column_exports/native/*.csv
#
# Run after scripts 14/15/17/18/21/22b and 24b:
#   source("scripts/25_literature_guided_glyco_axes_and_glycomaple_extensions.R")
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(matrixStats)
})

# ------------------------------------------------------------------------------
# Utilities
# ------------------------------------------------------------------------------

message_ts <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
message_ts("Running script 25 v4 no-cartesian patch.")

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

safe_fwrite <- function(dt, file, sep = "\t") {
  safe_mkdir(dirname(file))
  dt <- as.data.table(dt)
  for (cc in names(dt)) {
    if (is.list(dt[[cc]]) && !is.data.frame(dt[[cc]])) {
      dt[[cc]] <- vapply(dt[[cc]], function(x) {
        if (is.null(x) || length(x) == 0) return(NA_character_)
        paste(as.character(unlist(x)), collapse = ";")
      }, character(1))
    }
  }
  fwrite(dt, file, sep = sep)
  invisible(file)
}

read_optional <- function(file) {
  if (!file.exists(file)) {
    warning("Missing optional file: ", file)
    return(data.table())
  }
  fread(file)
}

clean_gene <- function(x) {
  x <- as.character(x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\..*$", "", x)
  toupper(trimws(x))
}

as_flag <- function(x) {
  if (is.logical(x)) return(ifelse(is.na(x), FALSE, x))
  if (is.numeric(x) || is.integer(x)) return(ifelse(is.na(x), FALSE, x != 0))
  xx <- toupper(trimws(as.character(x)))
  xx %in% c("TRUE", "T", "YES", "Y", "1", "POS", "POSITIVE", "MUT", "MUTATED", "FUSION", "REARRANGED")
}

clean_signature_name <- function(x) {
  y <- as.character(x)
  y <- sub("^mut_", "", y)
  y <- sub("^fusion_", "", y)
  y <- gsub("_rearranged$", "", y, ignore.case = TRUE)
  y <- gsub("_", "::", y)
  y <- gsub("::POSITIVE$", "", y, ignore.case = TRUE)
  y
}

pretty_axis <- function(x) {
  y <- gsub("_", " ", as.character(x))
  y <- tools::toTitleCase(tolower(y))
  y <- gsub("Siglec9", "Siglec-9", y)
  y <- gsub("Slex", "sLeX", y)
  y <- gsub("N Glycan", "N-glycan", y)
  y <- gsub("O Glcnac", "O-GlcNAc", y)
  y <- gsub("Gsl", "GSL", y)
  y <- gsub("Gag", "GAG", y)
  y
}

p_stars <- function(fdr) {
  fifelse(is.finite(fdr) & fdr < 0.001, "***",
  fifelse(is.finite(fdr) & fdr < 0.01, "**",
  fifelse(is.finite(fdr) & fdr < 0.05, "*", "")))
}

safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 5 || length(y) < 5) return(NA_real_)
  tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_)
}

save_plot <- function(p, base, width = 12, height = 7) {
  safe_mkdir(dirname(base))
  ggsave(paste0(base, ".pdf"), p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(base, ".png"), p, width = width, height = height, dpi = 300)
  invisible(base)
}

safe_cor <- function(x, y, method = "spearman") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}

rankscale_matrix_columns <- function(mat, min_value = 0.1, max_value = 100) {
  mat <- as.matrix(mat)
  out <- matrix(min_value, nrow = nrow(mat), ncol = ncol(mat))
  rownames(out) <- rownames(mat)
  colnames(out) <- colnames(mat)
  for (j in seq_len(ncol(mat))) {
    x <- as.numeric(mat[, j])
    ok <- is.finite(x)
    if (sum(ok) <= 2) next
    r <- rank(x[ok], ties.method = "average")
    p <- (r - 0.5) / length(r)
    out[ok, j] <- min_value + (max_value - min_value) * (p ^ 1.5)
  }
  out
}

write_two_column_exports <- function(mat, out_dir) {
  safe_mkdir(out_dir)
  for (cc in colnames(mat)) {
    dt <- data.table(`Gene ID` = rownames(mat), `TPM value` = round(as.numeric(mat[, cc]), 5))
    fn <- file.path(out_dir, paste0(gsub("[^A-Za-z0-9_]+", "_", cc), ".csv"))
    fwrite(dt, fn)
  }
}

make_profile <- function(expr_mat, samples) {
  samples <- intersect(samples, colnames(expr_mat))
  out <- rep(NA_real_, nrow(expr_mat)); names(out) <- rownames(expr_mat)
  if (length(samples) == 0) return(out)
  out <- matrixStats::rowMedians(as.matrix(expr_mat[, samples, drop = FALSE]), na.rm = TRUE)
  names(out) <- rownames(expr_mat)
  out
}

make_matched_normal_profile <- function(cent_mat, match_dt, samples) {
  if (!"matched_normal_cell_type" %in% names(match_dt)) return(rep(NA_real_, nrow(cent_mat)))
  md <- match_dt[sample_id %in% samples]
  md <- md[!is.na(matched_normal_cell_type) & matched_normal_cell_type %in% colnames(cent_mat)]
  out <- rep(NA_real_, nrow(cent_mat)); names(out) <- rownames(cent_mat)
  if (nrow(md) == 0) return(out)
  out <- matrixStats::rowMedians(as.matrix(cent_mat[, md$matched_normal_cell_type, drop = FALSE]), na.rm = TRUE)
  names(out) <- rownames(cent_mat)
  out
}

# ------------------------------------------------------------------------------
# Output roots
# ------------------------------------------------------------------------------

out_root <- "results/literature_guided_axes"
fig_root <- file.path(out_root, "figures")
gm_root <- "results/glycomaple_inputs_extended"
safe_mkdir(out_root)
safe_mkdir(fig_root)
safe_mkdir(gm_root)

# ------------------------------------------------------------------------------
# Literature-guided axis definitions
# ------------------------------------------------------------------------------

axis_def <- rbindlist(list(
  data.table(
    axis_id = "ST3GAL4_SIGLEC9_N_SIALOGLYCAN_AXIS",
    axis_label = "ST3GAL4/Siglec-9 N-sialoglycan immune-evasion axis",
    literature_anchor = "ST3GAL4-Siglec-9 AML immune-evasion; N-linked sialoglycans and macrophage phagocytosis",
    manuscript_role = "Mechanistic glyco-immune axis for sialylation/glyco-immune surface residuals",
    gene = c("ST3GAL4", "ST3GAL3", "ST6GAL1", "ST6GALNAC4", "CMAS", "GNE", "NANS", "NANP", "SLC35A1", "MGAT1", "MGAT2", "MGAT5", "B4GALT1", "B4GALT5", "B4GALT6", "GCNT1", "SPN", "CD44", "SELPLG", "MUC1")
  ),

  data.table(
    axis_id = "CD43_SIALOMUCIN_GLYCOIMMUNE_BARRIER_AXIS",
    axis_label = "CD43/SPN sialomucin glyco-immune barrier axis",
    literature_anchor = "CD43/SPN O-glycosylation and sialylation form a glyco-immune barrier restraining macrophage, NK-cell, and T-cell antileukemic activity",
    manuscript_role = "Functional glyco-immune barrier axis for mucin-type O-glycan, sialylation, and glyco-immune surface residuals",
    gene = c("SPN", "GALNT1", "GALNT2", "GALNT3", "GALNT6", "GALNT10", "GALNT12", "GALNT14", "GALNT18",
             "C1GALT1", "C1GALT1C1", "GCNT1", "GCNT2", "B3GNT3", "B3GNT6",
             "ST3GAL1", "ST3GAL2", "ST3GAL3", "ST3GAL4",
             "ST6GALNAC1", "ST6GALNAC2", "ST6GALNAC4",
             "CMAS", "GNE", "NANS", "NANP", "SLC35A1", "MUC1", "SELPLG", "CD44")
  ),
  data.table(
    axis_id = "SELECTIN_SLEX_ESELECTIN_NICHE_AXIS",
    axis_label = "Fucosylation/sLeX/E-selectin marrow-niche axis",
    literature_anchor = "sLeX-decorated AML ligands, E-selectin niche adhesion, chemotherapy resistance, uproleselan",
    manuscript_role = "Therapeutic/niche interpretation for NPM1/FLT3 fucosylation and selectin-ligand residuals",
    gene = c("FUT4", "FUT7", "FUT9", "SLC35C1", "FPGT", "GMDS", "GCNT1", "B3GNT5", "B4GALT1", "B4GALT5", "ST3GAL4", "ST3GAL6", "SELPLG", "CD44", "SPN")
  ),
  data.table(
    axis_id = "FLT3_KIT_N_GLYCAN_MATURATION_AXIS",
    axis_label = "FLT3/KIT N-glycan maturation and drug-vulnerability axis",
    literature_anchor = "FLT3/KIT receptor glycosylation, ER/Golgi localization, 2-DG/tunicamycin/fluvastatin sensitivity",
    manuscript_role = "Mechanistic interpretation for FLT3 and KIT-associated N-glycan/fucosylation residuals",
    gene = c("ALG3", "ALG5", "ALG6", "ALG8", "ALG9", "ALG12", "DPM1", "DPM2", "DPM3", "DPAGT1", "DOLK", "MPI", "PMM2", "MOGS", "GANAB", "PRKCSH", "MAN1A1", "MAN1A2", "MAN2A1", "MAN2A2", "MGAT1", "MGAT2", "MGAT5", "RPN1", "RPN2", "STT3A", "STT3B")
  ),
  data.table(
    axis_id = "GSL_GANGLIOSIDE_DIFFERENTIATION_AXIS",
    axis_label = "Glycosphingolipid/ganglioside differentiation axis",
    literature_anchor = "AML cell-line GSL-glycan MS: gangliosides and lacto/neolacto/Lewis structures reflect hematopoietic differentiation",
    manuscript_role = "Primary support for GSL/ganglioside residual interpretation, especially CEBPA vs NPM1/FLT3",
    gene = c("UGCG", "B4GALT5", "B4GALT6", "B3GNT5", "ST3GAL2", "ST3GAL5", "ST8SIA1", "ST8SIA4", "B4GALNT1", "A4GALT", "FUT7", "FUT9", "NEU3", "GLB1")
  ),
  data.table(
    axis_id = "GAG_HA_ECM_NICHE_AXIS",
    axis_label = "GAG/hyaluronan ECM and marrow-niche remodeling axis",
    literature_anchor = "Glycosylation-dependent homing/adhesion and ECM/niche remodeling; CBFB::MYH11 residual program",
    manuscript_role = "Mechanistic interpretation for CBFB::MYH11 HA/HS/CS-DS GlycoMaple panels",
    gene = c("HAS1", "HAS2", "HAS3", "HYAL1", "HYAL2", "CD44", "EXT1", "EXT2", "EXTL2", "EXTL3", "NDST1", "NDST2", "NDST3", "HS2ST1", "HS3ST1", "HS3ST3A1", "HS6ST1", "XYLT1", "XYLT2", "B4GALT7", "B3GAT3", "CHSY1", "CHPF", "CHPF2", "CHST3", "CHST11", "CHST12", "CHST15", "DSE", "DSEL")
  ),
  data.table(
    axis_id = "O_GLCNAC_HEXOSAMINE_CHROMATIN_AXIS",
    axis_label = "O-GlcNAc/hexosamine/chromatin-linked axis",
    literature_anchor = "O-GlcNAc links nutrient/glycosylation metabolism to transcription/chromatin and myeloid biology",
    manuscript_role = "Cautious interpretation for O-GlcNAc/hexosamine residuals; mainly hypothesis-generating",
    gene = c("OGT", "MGEA5", "GFPT1", "GFPT2", "UAP1", "PGM3", "GNPNAT1", "GNPDA1", "GNPDA2", "SLC35B4")
  )
), use.names = TRUE, fill = TRUE)

axis_def[, gene := clean_gene(gene)]
axis_def <- unique(axis_def)
safe_fwrite(axis_def, file.path(out_root, "Targeted_glyco_literature_axis_gene_definitions.tsv"))

lit_table <- unique(axis_def[, .(axis_id, axis_label, literature_anchor, manuscript_role)])
lit_table[, suggested_manuscript_location := fifelse(axis_id %in% c("ST3GAL4_SIGLEC9_N_SIALOGLYCAN_AXIS", "SELECTIN_SLEX_ESELECTIN_NICHE_AXIS"),
                                                    "Main Discussion and Supplementary Table",
                                                    fifelse(axis_id %in% c("GAG_HA_ECM_NICHE_AXIS", "GSL_GANGLIOSIDE_DIFFERENTIATION_AXIS"),
                                                            "Main Results/Discussion if supported by data; otherwise Supplement",
                                                            "Discussion/Future directions"))]
safe_fwrite(lit_table, file.path(out_root, "Literature_supported_glyco_vulnerability_axes.tsv"))

# ------------------------------------------------------------------------------
# Load project inputs
# ------------------------------------------------------------------------------

beat_expr_file <- "data/processed/beataml2_norm_exp_target_genes_matrix.rds"
centroid_file <- "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds"
beat_match_file <- "results/tables/BeatAML2_nearest_Hay_normal_counterpart.tsv"
beat_meta_file <- "results/tables/BeatAML2_metadata_merged.tsv"
beat_module_res_file <- "results/tables/BeatAML2_glyco_residuals_long.tsv"

tcga_expr_file <- "data/processed/tcga_laml_logcpm_gene_symbol.rds"
tcga_match_file <- "results/tables/AML_TCGA_nearest_Hay_normal_counterpart.tsv"
tcga_meta_file <- "data/processed/tcga_laml_metadata.tsv"
tcga_module_res_file <- "results/tables/AML_TCGA_glyco_residuals_long.tsv"

if (!all(file.exists(c(beat_expr_file, centroid_file, beat_match_file, beat_meta_file)))) {
  stop("Missing BeatAML2 inputs. Required: ", paste(c(beat_expr_file, centroid_file, beat_match_file, beat_meta_file), collapse = ", "))
}

message_ts("Loading BeatAML2 expression, matched-normal centroids, matching table, and metadata.")
beat_expr <- readRDS(beat_expr_file)
cent <- readRDS(centroid_file)
rownames(beat_expr) <- clean_gene(rownames(beat_expr))
rownames(cent) <- clean_gene(rownames(cent))
beat_match <- fread(beat_match_file)
beat_meta <- fread(beat_meta_file)

if (!"sample_id" %in% names(beat_meta)) stop("BeatAML2 metadata must contain sample_id.")
if (!"sample_id" %in% names(beat_match)) stop("BeatAML2 match table must contain sample_id.")

# Harmonize sample IDs.
common_samples <- intersect(colnames(beat_expr), beat_meta$sample_id)
beat_expr <- beat_expr[, common_samples, drop = FALSE]
beat_meta <- beat_meta[sample_id %in% common_samples]
beat_match <- beat_match[sample_id %in% common_samples]

# ------------------------------------------------------------------------------
# Targeted gene residuals from combined AML + normal z-scale
# ------------------------------------------------------------------------------

compute_target_gene_residuals <- function(expr_mat, cent_mat, match_dt, target_genes, cohort_label) {
  rownames(expr_mat) <- clean_gene(rownames(expr_mat))
  rownames(cent_mat) <- clean_gene(rownames(cent_mat))
  genes <- intersect(clean_gene(target_genes), intersect(rownames(expr_mat), rownames(cent_mat)))
  if (length(genes) == 0) return(data.table())
  expr_mat <- expr_mat[genes, , drop = FALSE]
  cent_mat <- cent_mat[genes, , drop = FALSE]
  combined <- cbind(expr_mat, cent_mat)
  z <- t(scale(t(as.matrix(combined))))
  z[!is.finite(z)] <- 0
  expr_z <- z[, colnames(expr_mat), drop = FALSE]
  cent_z <- z[, colnames(cent_mat), drop = FALSE]
  out <- rbindlist(lapply(colnames(expr_mat), function(sid) {
    mct <- match_dt[sample_id == sid, matched_normal_cell_type][1]
    if (is.na(mct) || !mct %in% colnames(cent_z)) return(NULL)
    data.table(
      cohort = cohort_label,
      sample_id = sid,
      matched_normal_cell_type = mct,
      gene = genes,
      aml_gene_z = as.numeric(expr_z[genes, sid]),
      matched_normal_gene_z = as.numeric(cent_z[genes, mct])
    )
  }), use.names = TRUE, fill = TRUE)
  if (nrow(out) == 0) return(out)
  out[, gene_residual := aml_gene_z - matched_normal_gene_z]
  out
}

target_genes <- unique(axis_def$gene)
beat_gene_res <- compute_target_gene_residuals(beat_expr, cent, beat_match, target_genes, "BeatAML2")
if (nrow(beat_gene_res) == 0) stop("No targeted gene residuals could be computed in BeatAML2.")

# Attach axis labels. Allow genes in multiple axes.
beat_gene_axis <- merge(beat_gene_res, axis_def, by = "gene", allow.cartesian = TRUE)
safe_fwrite(beat_gene_axis, file.path(out_root, "Targeted_glyco_gene_residuals_long_BeatAML2.tsv"))

beat_axis_scores <- beat_gene_axis[
  is.finite(gene_residual),
  .(
    axis_score = mean(gene_residual, na.rm = TRUE),
    median_gene_residual = median(gene_residual, na.rm = TRUE),
    n_genes_observed = uniqueN(gene),
    genes_observed = paste(sort(unique(gene)), collapse = ";")
  ),
  by = .(cohort, sample_id, matched_normal_cell_type, axis_id, axis_label)
]
beat_axis_scores <- merge(beat_axis_scores, unique(beat_meta, by = "sample_id"), by = "sample_id", all.x = TRUE)
safe_fwrite(beat_axis_scores, file.path(out_root, "Targeted_glyco_axis_score_by_sample_BeatAML2.tsv"))

# ------------------------------------------------------------------------------
# Subtype tests in BeatAML2
# ------------------------------------------------------------------------------

priority_flags <- c(
  "mut_FLT3", "mut_NPM1", "mut_DNMT3A", "mut_RUNX1", "mut_ASXL1", "mut_TP53",
  "mut_IDH2", "mut_TET2", "mut_CEBPA", "mut_IDH1", "mut_NRAS", "mut_KRAS", "mut_KIT", "mut_WT1",
  "fusion_KMT2A", "fusion_CBFB_MYH11", "fusion_PML_RARA", "fusion_RUNX1_RUNX1T1",
  "fusion_DEK_NUP214", "fusion_MECOM", "fusion_EVI1"
)

pick_flag_cols <- function(meta) {
  all_flags <- grep("^(mut_|fusion_)", names(meta), value = TRUE)
  c(intersect(priority_flags, all_flags), setdiff(all_flags, priority_flags))
}

run_axis_tests <- function(axis_scores, meta, flag_cols, score_col = "axis_score") {
  rows <- list(); k <- 0L
  for (ff in flag_cols) {
    pos <- as_flag(meta[[ff]])
    mm <- data.table(sample_id = meta$sample_id, is_positive = pos)
    dt <- merge(axis_scores[, .(sample_id, axis_id, axis_label, score = get(score_col))], mm, by = "sample_id", allow.cartesian = TRUE)
    for (aa in unique(dt$axis_id)) {
      dd <- dt[axis_id == aa]
      x <- dd[is_positive == TRUE, score]
      y <- dd[is_positive == FALSE, score]
      k <- k + 1L
      rows[[k]] <- data.table(
        signature_col = ff,
        signature = clean_signature_name(ff),
        axis_id = aa,
        axis_label = dd$axis_label[1],
        n_positive = sum(dd$is_positive == TRUE, na.rm = TRUE),
        n_negative = sum(dd$is_positive == FALSE, na.rm = TRUE),
        median_positive = median(x, na.rm = TRUE),
        median_negative = median(y, na.rm = TRUE),
        delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
        p_value = safe_wilcox(x, y)
      )
    }
  }
  out <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  out[, fdr := p.adjust(p_value, method = "BH")]
  out[, stars := p_stars(fdr)]
  out[order(fdr, -abs(delta_median))]
}

run_gene_tests <- function(gene_axis, meta, flag_cols) {
  rows <- list(); k <- 0L
  for (ff in flag_cols) {
    pos <- as_flag(meta[[ff]])
    mm <- data.table(sample_id = meta$sample_id, is_positive = pos)
    dt <- merge(gene_axis[, .(sample_id, axis_id, axis_label, gene, gene_residual)], mm, by = "sample_id", allow.cartesian = TRUE)
    by_cols <- unique(dt[, .(axis_id, axis_label, gene)])
    for (ii in seq_len(nrow(by_cols))) {
      aa <- by_cols$axis_id[ii]; gg <- by_cols$gene[ii]
      dd <- dt[axis_id == aa & gene == gg]
      x <- dd[is_positive == TRUE, gene_residual]
      y <- dd[is_positive == FALSE, gene_residual]
      k <- k + 1L
      rows[[k]] <- data.table(
        signature_col = ff,
        signature = clean_signature_name(ff),
        axis_id = aa,
        axis_label = by_cols$axis_label[ii],
        gene = gg,
        n_positive = sum(is.finite(x)),
        n_negative = sum(is.finite(y)),
        median_positive = median(x, na.rm = TRUE),
        median_negative = median(y, na.rm = TRUE),
        delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
        p_value = safe_wilcox(x, y)
      )
    }
  }
  out <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  out[, fdr := p.adjust(p_value, method = "BH")]
  out[, stars := p_stars(fdr)]
  out[order(fdr, -abs(delta_median))]
}

beat_flag_cols <- pick_flag_cols(beat_meta)
message_ts("BeatAML2 flag columns tested: ", paste(head(beat_flag_cols, 30), collapse = ", "), ifelse(length(beat_flag_cols) > 30, " ...", ""))

beat_axis_tests <- run_axis_tests(beat_axis_scores, beat_meta, beat_flag_cols)
safe_fwrite(beat_axis_tests, file.path(out_root, "Targeted_glyco_axis_score_subtype_tests_BeatAML2.tsv"))

beat_gene_tests <- run_gene_tests(beat_gene_axis, beat_meta, beat_flag_cols)
safe_fwrite(beat_gene_tests, file.path(out_root, "Targeted_glyco_gene_residual_subtype_tests_BeatAML2.tsv"))

# ------------------------------------------------------------------------------
# Axis-module correlations in BeatAML2
# ------------------------------------------------------------------------------

axis_module_cor <- data.table()
if (file.exists(beat_module_res_file)) {
  message_ts("Computing BeatAML2 axis-module correlations with duplicate-safe pairwise matching.")
  mod_res <- fread(beat_module_res_file)
  if (all(c("sample_id", "module", "glyco_residual") %in% names(mod_res))) {

    axis_long_unique <- beat_axis_scores[
      is.finite(axis_score),
      .(axis_score = mean(axis_score, na.rm = TRUE)),
      by = .(sample_id, axis_id)
    ]

    mod_long_unique <- mod_res[
      is.finite(glyco_residual),
      .(glyco_residual = mean(glyco_residual, na.rm = TRUE)),
      by = .(sample_id, module)
    ]

    if (nrow(axis_long_unique) == 0 || nrow(mod_long_unique) == 0) {
      warning("No finite values available for BeatAML2 axis-module correlations.")
    } else {
      # v4: do NOT join the two long tables by sample_id. That creates an intended
      # axis x module expansion per sample and can trigger data.table's cartesian
      # join guard. Instead, correlate each axis-module pair by matching sample IDs.
      axis_cols <- sort(unique(axis_long_unique$axis_id))
      module_cols <- sort(unique(mod_long_unique$module))

      axis_module_cor <- rbindlist(lapply(axis_cols, function(a) {
        ax <- axis_long_unique[axis_id == a]
        rbindlist(lapply(module_cols, function(m) {
          mo <- mod_long_unique[module == m]
          idx <- match(ax$sample_id, mo$sample_id)
          keep <- !is.na(idx) & is.finite(ax$axis_score) & is.finite(mo$glyco_residual[idx])
          xv <- ax$axis_score[keep]
          yv <- mo$glyco_residual[idx[keep]]
          data.table(
            axis_id = a,
            axis_label = unique(axis_def[axis_id == a, axis_label])[1],
            module = m,
            n_complete = length(xv),
            spearman_rho = safe_cor(xv, yv, method = "spearman"),
            pearson_r = safe_cor(xv, yv, method = "pearson")
          )
        }), use.names = TRUE, fill = TRUE)
      }), use.names = TRUE, fill = TRUE)

      safe_fwrite(axis_module_cor, file.path(out_root, "Targeted_glyco_axis_module_correlations_BeatAML2.tsv"))
    }
  } else {
    warning("BeatAML2 module residual file exists, but required columns sample_id, module, glyco_residual were not found.")
  }
}

# ------------------------------------------------------------------------------
# Figures: BeatAML2 targeted axes
# ------------------------------------------------------------------------------

theme_pub <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(linewidth = 0.2, color = "grey90"),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

plot_flags <- intersect(c("mut_NPM1", "mut_FLT3", "mut_CEBPA", "mut_RUNX1", "mut_TP53", "mut_IDH1", "mut_IDH2", "fusion_CBFB_MYH11", "fusion_RUNX1_RUNX1T1", "fusion_PML_RARA", "fusion_KMT2A"), names(beat_meta))
if (length(plot_flags) == 0) plot_flags <- head(beat_flag_cols, 12)
plot_sigs <- clean_signature_name(plot_flags)

hm_dt <- beat_axis_tests[signature_col %in% plot_flags]
hm_dt[, axis_label_short := gsub(" axis$", "", axis_label)]
hm_dt[, signature := factor(signature, levels = plot_sigs)]
hm_dt[, axis_label_short := factor(axis_label_short, levels = rev(unique(hm_dt$axis_label_short)))]

p1 <- ggplot(hm_dt, aes(x = signature, y = axis_label_short, fill = delta_median)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = stars), size = 3) +
  scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, na.value = "grey90") +
  labs(
    title = "Literature-guided glycosylation-axis residuals across BeatAML2 subtypes",
    x = "Genomic group", y = NULL, fill = "Delta median\nresidual"
  ) +
  theme_pub(9)
save_plot(p1, file.path(fig_root, "Fig25A_axis_score_heatmap_BeatAML2"), width = 12, height = 6.8)

if (nrow(axis_module_cor) > 0) {
  corr_dt <- copy(axis_module_cor)
  corr_dt[, axis_label_short := gsub(" axis$", "", axis_label)]
  corr_dt[, module_short := gsub("_", " ", module)]
  corr_dt[, module_short := tools::toTitleCase(tolower(module_short))]
  p2 <- ggplot(corr_dt, aes(x = module_short, y = axis_label_short, fill = spearman_rho)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, limits = c(-1, 1), na.value = "grey90") +
    labs(title = "Correlation of targeted literature axes with canonical glycosylation modules",
         x = "Canonical module residual", y = NULL, fill = "Spearman\nrho") +
    theme_pub(8) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1))
  save_plot(p2, file.path(fig_root, "Fig25B_axis_module_correlation_heatmap_BeatAML2"), width = 14, height = 6.5)
}

# Top gene residual heatmap: keep literature-priority genes and strongest subtype deltas.
gene_plot_dt <- beat_gene_tests[signature_col %in% plot_flags]
gene_plot_dt[, rank_abs := frank(-abs(delta_median), ties.method = "first"), by = .(axis_id)]
keep_genes <- unique(gene_plot_dt[rank_abs <= 12 | fdr < 0.05, gene])
keep_genes <- head(keep_genes, 80)
gene_plot_dt <- gene_plot_dt[gene %in% keep_genes]
gene_plot_dt[, gene_axis := paste0(gene, "\n", gsub(" axis$", "", axis_label))]
gene_plot_dt[, signature := factor(signature, levels = plot_sigs)]

if (nrow(gene_plot_dt) > 0) {
  # Order by axis then mean delta.
  gene_order <- gene_plot_dt[, .(mean_abs = mean(abs(delta_median), na.rm = TRUE), axis_label = axis_label[1]), by = gene_axis][order(axis_label, -mean_abs), gene_axis]
  gene_plot_dt[, gene_axis := factor(gene_axis, levels = rev(gene_order))]
  p3 <- ggplot(gene_plot_dt, aes(x = signature, y = gene_axis, fill = delta_median)) +
    geom_tile(color = "white", linewidth = 0.25) +
    geom_text(aes(label = stars), size = 2.4) +
    scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, na.value = "grey90") +
    labs(title = "Targeted glycogene residuals supporting literature-guided AML glycosylation axes",
         x = "Genomic group", y = "Gene / literature axis", fill = "Delta median\nresidual") +
    theme_pub(7.5)
  save_plot(p3, file.path(fig_root, "Fig25C_target_gene_residual_heatmap_BeatAML2"), width = 12, height = max(7, min(16, 0.18 * length(gene_order) + 2)))
}

# Boxplots for a small number of manuscript-relevant axes and subtypes.
box_flags <- intersect(c("mut_NPM1", "mut_FLT3", "mut_CEBPA", "fusion_CBFB_MYH11", "mut_RUNX1", "mut_TP53", "fusion_RUNX1_RUNX1T1", "fusion_PML_RARA"), names(beat_meta))
box_axes <- c("ST3GAL4_SIGLEC9_N_SIALOGLYCAN_AXIS", "CD43_SIALOMUCIN_GLYCOIMMUNE_BARRIER_AXIS", "SELECTIN_SLEX_ESELECTIN_NICHE_AXIS", "FLT3_KIT_N_GLYCAN_MATURATION_AXIS", "GSL_GANGLIOSIDE_DIFFERENTIATION_AXIS", "GAG_HA_ECM_NICHE_AXIS")
if (length(box_flags) > 0) {
  mm <- rbindlist(lapply(box_flags, function(ff) data.table(sample_id = beat_meta$sample_id, signature = clean_signature_name(ff), group = fifelse(as_flag(beat_meta[[ff]]), "Positive", "Other AML"))))
  box_dt <- merge(beat_axis_scores[axis_id %in% box_axes, .(sample_id, axis_id, axis_label, axis_score)], mm, by = "sample_id", allow.cartesian = TRUE)
  box_dt[, signature := factor(signature, levels = clean_signature_name(box_flags))]
  box_dt[, group := factor(group, levels = c("Other AML", "Positive"))]
  p4 <- ggplot(box_dt, aes(x = signature, y = axis_score, fill = group)) +
    geom_boxplot(outlier.size = 0.3, linewidth = 0.25, position = position_dodge(width = 0.75)) +
    facet_wrap(~ axis_label, scales = "free_y", ncol = 1) +
    labs(title = "Selected literature-guided axis scores by AML genomic group",
         x = "Genomic group", y = "Mean gene residual score", fill = NULL) +
    theme_pub(8)
  save_plot(p4, file.path(fig_root, "Fig25D_selected_axis_boxplots_BeatAML2"), width = 12, height = 10)
}


# ------------------------------------------------------------------------------
# Dedicated CD43/SPN sialomucin glyco-immune barrier outputs
# ------------------------------------------------------------------------------

cd43_axis_id <- "CD43_SIALOMUCIN_GLYCOIMMUNE_BARRIER_AXIS"
cd43_priority_genes <- c(
  "SPN", "GALNT1", "GALNT2", "GALNT3", "GALNT6", "GALNT10", "GALNT12", "GALNT14", "GALNT18",
  "C1GALT1", "C1GALT1C1", "GCNT1", "GCNT2", "B3GNT3", "B3GNT6",
  "ST3GAL1", "ST3GAL2", "ST3GAL3", "ST3GAL4", "ST6GALNAC1", "ST6GALNAC2", "ST6GALNAC4",
  "CMAS", "GNE", "NANS", "NANP", "SLC35A1", "MUC1", "SELPLG", "CD44"
)

if (cd43_axis_id %in% axis_def$axis_id) {
  safe_fwrite(axis_def[axis_id == cd43_axis_id], file.path(out_root, "CD43_sialomucin_barrier_axis_gene_definitions.tsv"))
  safe_fwrite(beat_axis_tests[axis_id == cd43_axis_id], file.path(out_root, "CD43_sialomucin_barrier_axis_subtype_tests_BeatAML2.tsv"))
  safe_fwrite(beat_gene_tests[axis_id == cd43_axis_id], file.path(out_root, "CD43_sialomucin_barrier_axis_gene_subtype_tests_BeatAML2.tsv"))

  # Figure F: one compact panel emphasizing the CD43-axis score by manuscript-relevant groups.
  cd43_flags <- intersect(c("mut_NPM1", "mut_FLT3", "mut_CEBPA", "mut_RUNX1", "mut_TP53",
                            "fusion_CBFB_MYH11", "fusion_RUNX1_RUNX1T1", "fusion_PML_RARA", "fusion_KMT2A"), names(beat_meta))
  if (length(cd43_flags) > 0 && cd43_axis_id %in% beat_axis_scores$axis_id) {
    mm_cd43 <- rbindlist(lapply(cd43_flags, function(ff) {
      data.table(sample_id = beat_meta$sample_id,
                 signature = clean_signature_name(ff),
                 group = fifelse(as_flag(beat_meta[[ff]]), "Positive", "Other AML"))
    }))
    cd43_box_dt <- merge(
      beat_axis_scores[axis_id == cd43_axis_id, .(sample_id, axis_score)],
      mm_cd43,
      by = "sample_id",
      allow.cartesian = TRUE
    )
    cd43_box_dt[, signature := factor(signature, levels = clean_signature_name(cd43_flags))]
    cd43_box_dt[, group := factor(group, levels = c("Other AML", "Positive"))]
    p_cd43_box <- ggplot(cd43_box_dt, aes(x = signature, y = axis_score, fill = group)) +
      geom_boxplot(outlier.size = 0.35, linewidth = 0.25, position = position_dodge(width = 0.75)) +
      geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, color = "grey45") +
      labs(
        title = "CD43/SPN sialomucin glyco-immune barrier axis across AML genomic groups",
        subtitle = "Mean residual score for SPN/CD43, mucin-type O-glycan, core-extension, and sialylation genes",
        x = "Genomic group", y = "CD43-axis mean gene residual", fill = NULL
      ) +
      theme_pub(9)
    save_plot(p_cd43_box, file.path(fig_root, "Fig25F_CD43_barrier_axis_boxplots_BeatAML2"), width = 12, height = 5.8)
  }

  # Figure G: targeted heatmap of CD43-axis gene residuals by subtype.
  cd43_gene_hm <- beat_gene_tests[axis_id == cd43_axis_id & signature_col %in% plot_flags & gene %in% cd43_priority_genes]
  if (nrow(cd43_gene_hm) > 0) {
    cd43_gene_hm[, gene := factor(gene, levels = rev(intersect(cd43_priority_genes, unique(cd43_gene_hm$gene))))]
    cd43_gene_hm[, signature := factor(signature, levels = plot_sigs)]
    p_cd43_gene <- ggplot(cd43_gene_hm, aes(x = signature, y = gene, fill = delta_median)) +
      geom_tile(color = "white", linewidth = 0.25) +
      geom_text(aes(label = stars), size = 2.6) +
      scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, na.value = "grey90") +
      labs(
        title = "CD43/SPN sialomucin barrier genes: subtype-associated residuals in BeatAML2",
        subtitle = "Positive values indicate higher expression than other AML after normal-reference residualization",
        x = "Genomic group", y = "CD43/sialomucin barrier gene", fill = "Delta median\nresidual"
      ) +
      theme_pub(8.5)
    save_plot(p_cd43_gene, file.path(fig_root, "Fig25G_CD43_barrier_gene_heatmap_BeatAML2"), width = 11.5, height = 7.8)
  }

  # Figure H: correlation of the CD43-axis score with canonical glycosylation modules.
  if (nrow(axis_module_cor) > 0 && cd43_axis_id %in% axis_module_cor$axis_id) {
    cd43_cor <- axis_module_cor[axis_id == cd43_axis_id]
    cd43_cor[, module_short := tools::toTitleCase(tolower(gsub("_", " ", module)))]
    cd43_cor <- cd43_cor[order(spearman_rho)]
    cd43_cor[, module_short := factor(module_short, levels = module_short)]
    p_cd43_cor <- ggplot(cd43_cor, aes(x = module_short, y = spearman_rho, fill = spearman_rho)) +
      geom_col(width = 0.75) +
      coord_flip() +
      geom_hline(yintercept = 0, linewidth = 0.25, color = "grey30") +
      scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, limits = c(-1, 1), na.value = "grey80") +
      labs(
        title = "CD43/SPN sialomucin barrier axis correlation with canonical glycosylation modules",
        x = NULL, y = "Spearman rho", fill = "Spearman\nrho"
      ) +
      theme_pub(9) +
      theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
    save_plot(p_cd43_cor, file.path(fig_root, "Fig25H_CD43_barrier_module_correlations_BeatAML2"), width = 9.5, height = 6.5)
  }
}

# ------------------------------------------------------------------------------
# Optional TCGA targeted axes
# ------------------------------------------------------------------------------

if (all(file.exists(c(tcga_expr_file, centroid_file, tcga_match_file, tcga_meta_file)))) {
  message_ts("TCGA inputs found. Computing optional TCGA targeted-axis outputs.")
  tcga_expr <- readRDS(tcga_expr_file)
  rownames(tcga_expr) <- clean_gene(rownames(tcga_expr))
  tcga_match <- fread(tcga_match_file)
  tcga_meta <- fread(tcga_meta_file)
  if ("sample_id" %in% names(tcga_meta) && "sample_id" %in% names(tcga_match)) {
    common_tcga <- intersect(colnames(tcga_expr), tcga_meta$sample_id)
    tcga_expr <- tcga_expr[, common_tcga, drop = FALSE]
    tcga_meta <- tcga_meta[sample_id %in% common_tcga]
    tcga_match <- tcga_match[sample_id %in% common_tcga]
    tcga_gene_res <- compute_target_gene_residuals(tcga_expr, cent, tcga_match, target_genes, "TCGA_LAML")
    if (nrow(tcga_gene_res) > 0) {
      tcga_gene_axis <- merge(tcga_gene_res, axis_def, by = "gene", allow.cartesian = TRUE)
      safe_fwrite(tcga_gene_axis, file.path(out_root, "Targeted_glyco_gene_residuals_long_TCGA.tsv"))
      tcga_axis_scores <- tcga_gene_axis[
        is.finite(gene_residual),
        .(
          axis_score = mean(gene_residual, na.rm = TRUE),
          median_gene_residual = median(gene_residual, na.rm = TRUE),
          n_genes_observed = uniqueN(gene),
          genes_observed = paste(sort(unique(gene)), collapse = ";")
        ),
        by = .(cohort, sample_id, matched_normal_cell_type, axis_id, axis_label)
      ]
      tcga_axis_scores <- merge(tcga_axis_scores, unique(tcga_meta, by = "sample_id"), by = "sample_id", all.x = TRUE)
      safe_fwrite(tcga_axis_scores, file.path(out_root, "Targeted_glyco_axis_score_by_sample_TCGA.tsv"))
      tcga_flag_cols <- pick_flag_cols(tcga_meta)
      if (length(tcga_flag_cols) > 0) {
        tcga_axis_tests <- run_axis_tests(tcga_axis_scores, tcga_meta, tcga_flag_cols)
        safe_fwrite(tcga_axis_tests, file.path(out_root, "Targeted_glyco_axis_score_subtype_tests_TCGA.tsv"))
        tcga_plot_flags <- intersect(c("mut_NPM1", "mut_FLT3", "mut_CEBPA", "mut_RUNX1", "mut_TP53", "mut_IDH1", "mut_IDH2", "fusion_CBFB_MYH11", "fusion_RUNX1_RUNX1T1", "fusion_PML_RARA", "fusion_KMT2A"), names(tcga_meta))
        if (length(tcga_plot_flags) == 0) tcga_plot_flags <- head(tcga_flag_cols, 12)
        tcga_hm <- tcga_axis_tests[signature_col %in% tcga_plot_flags]
        tcga_hm[, axis_label_short := gsub(" axis$", "", axis_label)]
        tcga_hm[, signature := factor(signature, levels = clean_signature_name(tcga_plot_flags))]
        tcga_hm[, axis_label_short := factor(axis_label_short, levels = rev(unique(tcga_hm$axis_label_short)))]
        p5 <- ggplot(tcga_hm, aes(x = signature, y = axis_label_short, fill = delta_median)) +
          geom_tile(color = "white", linewidth = 0.35) +
          geom_text(aes(label = stars), size = 3) +
          scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, na.value = "grey90") +
          labs(title = "Literature-guided glycosylation-axis residuals across TCGA-LAML subtypes",
               x = "Genomic group", y = NULL, fill = "Delta median\nresidual") +
          theme_pub(9)
        save_plot(p5, file.path(fig_root, "Fig25E_axis_score_heatmap_TCGA"), width = 12, height = 6.8)
      }
    }
  } else {
    warning("TCGA metadata or match table lacks sample_id; skipping TCGA targeted-axis tests.")
  }
} else {
  message_ts("TCGA targeted-axis inputs not all present; skipping optional TCGA outputs.")
}

# ------------------------------------------------------------------------------
# Extended GlycoMaple input matrix for additional manuscript/supplemental maps
# ------------------------------------------------------------------------------

message_ts("Preparing extended GlycoMaple matrix for additional literature-guided subtype comparisons.")

# Try to include all curated module genes; if unavailable, use targeted axis genes only.
module_genes <- character()
if (exists("load_glyco_modules")) {
  mods <- load_glyco_modules()
  module_genes <- clean_gene(unique(unlist(mods)))
} else {
  module_file_candidates <- c("resources/glyco_modules_curated.tsv", "results/tables/glyco_modules_curated.tsv")
  mf <- module_file_candidates[file.exists(module_file_candidates)][1]
  if (!is.na(mf)) {
    mdt <- fread(mf)
    gc <- intersect(c("gene", "gene_symbol", "Gene", "SYMBOL", "symbol"), names(mdt))[1]
    if (!is.na(gc)) module_genes <- clean_gene(mdt[[gc]])
  }
}
all_glyco_genes <- unique(c(module_genes, target_genes))
all_glyco_genes <- intersect(all_glyco_genes, intersect(rownames(beat_expr), rownames(cent)))
if (length(all_glyco_genes) < 50) warning("Extended GlycoMaple matrix has fewer than 50 genes; check module definitions.")

subtype_plan <- data.table(
  case_id = c("CBFB_MYH11", "NPM1", "PML_RARA", "RUNX1_RUNX1T1", "CEBPA", "FLT3", "RUNX1", "TP53", "IDH1", "IDH2"),
  label_col_candidates = I(list(
    c("fusion_CBFB_MYH11"),
    c("mut_NPM1"),
    c("fusion_PML_RARA"),
    c("fusion_RUNX1_RUNX1T1"),
    c("mut_CEBPA"),
    c("mut_FLT3"),
    c("mut_RUNX1"),
    c("mut_TP53"),
    c("mut_IDH1"),
    c("mut_IDH2")
  )),
  main_or_supplement = c("main", "main", "supplement", "supplement", "main_or_supplement", "main_or_supplement", "supplement", "supplement", "supplement", "supplement"),
  recommended_glycomaple_maps = c(
    "Hyaluronic acid; Heparan sulfate; Chondroitin sulfate/Dermatan sulfate",
    "Complex capping; N-glycan processing; optional Lewis/sLeX-related capping if available",
    "N-glycan processing; Complex capping; Chondroitin sulfate/Dermatan sulfate; optional O-glycan/C-Man",
    "Complex capping or fucosylation/selectin-ligand maps if clear; optional hyaluronan if supported",
    "Glycosphingolipid/ganglioside maps; lacto/neolacto-series; N-glycan processing/branching",
    "N-glycan processing; Complex capping/sialylation; optional fucosylation/sLeX-related capping",
    "Complex capping/fucosylation maps showing reduced program; use only if visually clear",
    "N-glycan processing/branching and glyco-immune/sialylation-related maps if colored reactions are strong",
    "N-glycan processing if TCGA/BeatAML2 support remains strong",
    "N-glycan processing or mucin/O-glycan-related maps only if visually convincing"
  )
)

profiles <- list()
col_dict <- list(); ccounter <- 0L
expr_use <- beat_expr[all_glyco_genes, , drop = FALSE]
cent_use <- cent[all_glyco_genes, , drop = FALSE]

for (ii in seq_len(nrow(subtype_plan))) {
  case_id <- subtype_plan$case_id[ii]
  cand <- subtype_plan$label_col_candidates[[ii]]
  label_col <- intersect(cand, names(beat_meta))[1]
  if (is.na(label_col)) next
  flag <- as_flag(beat_meta[[label_col]])
  pos_samples <- beat_meta[flag == TRUE, sample_id]
  neg_samples <- beat_meta[flag == FALSE, sample_id]
  if (length(pos_samples) < 5) next

  p_pos <- make_profile(expr_use, pos_samples)
  p_neg <- make_profile(expr_use, neg_samples)
  p_norm <- make_matched_normal_profile(cent_use, beat_match, pos_samples)

  col_pos <- paste0("AML__", case_id, "__POSITIVE")
  col_neg <- paste0("AML__", case_id, "__OTHER_AML")
  col_norm <- paste0("NORMAL_MATCHED__", case_id)
  profiles[[col_pos]] <- p_pos
  profiles[[col_neg]] <- p_neg
  profiles[[col_norm]] <- p_norm

  ccounter <- ccounter + 1L
  col_dict[[ccounter]] <- data.table(profile_column = col_pos, case_id = case_id, label_col = label_col, profile_type = "AML subtype-positive", n_samples = length(pos_samples), main_or_supplement = subtype_plan$main_or_supplement[ii])
  ccounter <- ccounter + 1L
  col_dict[[ccounter]] <- data.table(profile_column = col_neg, case_id = case_id, label_col = label_col, profile_type = "Other AML", n_samples = length(neg_samples), main_or_supplement = subtype_plan$main_or_supplement[ii])
  ccounter <- ccounter + 1L
  col_dict[[ccounter]] <- data.table(profile_column = col_norm, case_id = case_id, label_col = label_col, profile_type = "Matched normal reference", n_samples = length(pos_samples), main_or_supplement = subtype_plan$main_or_supplement[ii])
}

if (length(profiles) > 0) {
  gm_mat <- do.call(cbind, profiles)
  rownames(gm_mat) <- all_glyco_genes
  gm_mat <- gm_mat[rowSums(is.finite(gm_mat)) > 0, , drop = FALSE]
  native_mat <- pmax(2 ^ gm_mat - 1, 0)
  native_mat[!is.finite(native_mat)] <- 0
  rank_mat <- rankscale_matrix_columns(gm_mat)
  fwrite(data.table(Gene = rownames(rank_mat), as.data.table(rank_mat)), file.path(gm_root, "GlycoMaple_extended_literature_subtype_matrix_rankscaled.csv"))
  fwrite(data.table(Gene = rownames(native_mat), as.data.table(native_mat)), file.path(gm_root, "GlycoMaple_extended_literature_subtype_matrix_native.csv"))
  safe_fwrite(rbindlist(col_dict, use.names = TRUE, fill = TRUE), file.path(gm_root, "GlycoMaple_extended_column_dictionary.tsv"))
  write_two_column_exports(rank_mat, file.path(gm_root, "two_column_exports", "rankscaled"))
  write_two_column_exports(native_mat, file.path(gm_root, "two_column_exports", "native"))
}

# Recommended comparison plan for GlycoMaple map generation.
gm_plan <- data.table(
  priority = c(
    "MAIN-1", "MAIN-1", "MAIN-1", "MAIN-2", "MAIN-2", "MAIN-3 optional",
    "SUPP-1", "SUPP-1", "SUPP-1", "SUPP-2", "SUPP-2", "SUPP-3", "SUPP-4"
  ),
  comparison = c(
    "AML__CBFB_MYH11__POSITIVE vs NORMAL_MATCHED__CBFB_MYH11",
    "AML__CBFB_MYH11__POSITIVE vs NORMAL_MATCHED__CBFB_MYH11",
    "AML__CBFB_MYH11__POSITIVE vs NORMAL_MATCHED__CBFB_MYH11",
    "AML__NPM1__POSITIVE vs AML__NPM1__OTHER_AML",
    "AML__NPM1__POSITIVE vs AML__NPM1__OTHER_AML",
    "AML__CEBPA__POSITIVE vs AML__CEBPA__OTHER_AML",
    "AML__PML_RARA__POSITIVE vs NORMAL_MATCHED__PML_RARA",
    "AML__PML_RARA__POSITIVE vs NORMAL_MATCHED__PML_RARA",
    "AML__PML_RARA__POSITIVE vs NORMAL_MATCHED__PML_RARA",
    "AML__FLT3__POSITIVE vs AML__FLT3__OTHER_AML",
    "AML__FLT3__POSITIVE vs AML__FLT3__OTHER_AML",
    "AML__RUNX1__POSITIVE vs AML__RUNX1__OTHER_AML",
    "AML__RUNX1_RUNX1T1__POSITIVE vs AML__RUNX1_RUNX1T1__OTHER_AML"
  ),
  glycomaple_map_to_export = c(
    "Hyaluronic acid", "Heparan sulfate", "Chondroitin sulfate/Dermatan sulfate",
    "Complex capping", "N-glycan processing", "Glycosphingolipid/ganglioside or lacto/neolacto-series map",
    "N-glycan processing", "Complex capping", "Chondroitin sulfate/Dermatan sulfate",
    "N-glycan processing", "Complex capping/sialylation-related map if clear",
    "Complex capping/fucosylation/selectin-related map if visually clear",
    "Hyaluronan or fucosylation/selectin-related map if supported"
  ),
  rationale = c(
    "Strong CBFB::MYH11 HA/GAG driver coherence: HAS/HYAL/CD44 plus HS and CS/DS genes.",
    "Strong CBFB::MYH11 HS driver coherence: NDST/EXT/HSST genes.",
    "Strong CBFB::MYH11 CS/DS driver coherence: CHST12/DSE/XYLT1/CHPF/CHST15.",
    "NPM1 fucosylation/selectin-ligand/terminal capping program; links to sLeX/E-selectin and glyco-immune literature.",
    "NPM1 N-glycan processing/branching residuals; supports terminal capping interpretation.",
    "CEBPA ganglioside/GSL signal and ST8SIA1 driver; direct support from AML GSL-glycomics literature.",
    "PML::RARA broad N-glycan/nucleotide-sugar remodeling; use as supplementary due weaker external support.",
    "PML::RARA terminal capping/fucosylation/sialylation remodeling; supplementary.",
    "PML::RARA GAG signal; supplementary.",
    "FLT3 glycosylation-sensitive RTK biology; potentially relevant to N-glycan maturation and drug vulnerability.",
    "FLT3 fucosylation/glyco-immune surface residuals and sialylation/capping literature.",
    "RUNX1 reduced fucosylation/selectin-ligand programs; include only if maps are clean.",
    "RUNX1::RUNX1T1 validated subtype; include only if map supports the signature visually."
  ),
  manuscript_destination = c("Main Figure", "Main Figure", "Main Figure", "Main Figure", "Main Figure", "Main or Supplement", "Supplement", "Supplement", "Supplement", "Supplement", "Supplement", "Supplement", "Supplement")
)

# Additional CD43/SPN glyco-immune barrier-related GlycoMaple suggestions.
gm_plan <- rbindlist(list(
  gm_plan,
  data.table(
    priority = c("SUPP-CD43", "SUPP-CD43"),
    comparison = c(
      "AML__NPM1__POSITIVE vs AML__NPM1__OTHER_AML",
      "AML__FLT3__POSITIVE vs AML__FLT3__OTHER_AML"
    ),
    glycomaple_map_to_export = c(
      "Mucin-type O-glycan / core 1-core 2 O-glycan extension / sialylation-related map if available and visually clear",
      "Mucin-type O-glycan / core 1-core 2 O-glycan extension / sialylation-related map if available and visually clear"
    ),
    rationale = c(
      "CD43/SPN sialomucin barrier literature supports focused evaluation of O-glycan and sialylation pathway potential in NPM1-associated glyco-immune residuals.",
      "CD43/SPN sialomucin barrier literature supports focused evaluation of O-glycan and sialylation pathway potential in FLT3-associated glyco-immune residuals."
    ),
    manuscript_destination = c("Supplement", "Supplement")
  )
), use.names = TRUE, fill = TRUE)

safe_fwrite(gm_plan, file.path(gm_root, "GlycoMaple_extended_comparison_plan.tsv"))

message_ts("Done. Main output root: ", out_root)
message_ts("Extended GlycoMaple input root: ", gm_root)
}))

# ============================================================================
# Stage 26_tcga_methylation: Add TCGA methylation-expression annotations
# Original component: 26_tcga_laml_core_glycogene_methylation_expression.R
# ============================================================================
.aml_stage("26_tcga_methylation", "Add TCGA methylation-expression annotations", local({
# ==============================================================================
# scripts/26_tcga_laml_core_glycogene_methylation_expression.R
# Version v4 patch: safe support-table joins to avoid data.table cartesian expansion
# Targeted methylation-expression analysis of core glycome-related genes in TCGA-LAML
#
# Purpose
# -------
# Adds a focused regulatory layer to the GlycoBM AML manuscript by asking whether
# subtype-associated glycome/glycogene programs are accompanied by DNA methylation
# changes at the corresponding core glycogene loci in TCGA-LAML.
#
# Main analyses
# -------------
# 1. Download or load TCGA-LAML Illumina 450K methylation beta values.
# 2. Map methylation probes to core glycome-related genes and genomic regions
#    (promoter, gene body, all mapped probes).
# 3. Test subtype-associated methylation differences for core genes/regions.
# 4. Merge methylation with TCGA-LAML glycogene-expression residuals.
# 5. Test methylation-expression correlations and flag promoter-inverse evidence.
# 6. Summarize methylation support for literature-guided glycome axes.
#
# Required prior project outputs
# ------------------------------
# Preferred expression-residual input from script 25:
#   results/literature_guided_axes/Targeted_glyco_gene_residuals_long_TCGA.tsv
#
# If that file is unavailable, this script can recompute TCGA gene residuals from:
#   data/processed/tcga_laml_logcpm_gene_symbol.rds
#   data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds
#   results/tables/AML_TCGA_nearest_Hay_normal_counterpart.tsv
#
# TCGA labels are loaded from one of:
#   data/processed/tcga_laml_metadata.tsv
#   data/processed/tcga_laml_metadata.rds
#   data/processed/tcga_laml_cbioportal_labels.tsv
#   results/tables/AML_TCGA_sample_annotation_for_residuals.tsv
#
# Methylation data handling
# ------------------------
# Preferred cached inputs, if already prepared:
#   data/processed/tcga_laml_methylation_beta_matrix.rds
#   data/processed/tcga_laml_methylation_probe_annotation.tsv
#
# Otherwise, the script attempts to download TCGA-LAML 450K methylation data via
# TCGAbiolinks. If your workstation has no internet/GDC access, first prepare the
# two cached files above and rerun this script.
#
# Outputs
# -------
#   results/tcga_methylation_glycome/tables/*.tsv
#   results/tcga_methylation_glycome/figures/*.pdf/png
# ==============================================================================

# ---------------------------- user options ------------------------------------
AUTO_INSTALL <- FALSE
DOWNLOAD_METHYLATION_IF_MISSING <- TRUE
PROJECT_ID <- "TCGA-LAML"
METH_PLATFORM <- "Illumina Human Methylation 450"
# Robust GDC download options. On Windows, large TCGAbiolinks tar chunks can fail
# with truncated archives. Use 1 file per chunk by default. This is slower but safer.
METH_DOWNLOAD_METHOD <- "api"      # "api", "client", or "auto"
METH_FILES_PER_CHUNK <- 1L          # safer than 20 on unstable connections
METH_DOWNLOAD_RETRY_N <- 3L
GDC_DOWNLOAD_DIR <- file.path("data", "GDCdata_script26_methylation")
CLEAN_FAILED_GDC_ARCHIVES <- TRUE
MIN_POS <- 5L
MIN_NEG <- 10L
TOP_N_HEATMAP_GENES <- 70L

# ---------------------------- helpers -----------------------------------------
message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

safe_mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

ensure_pkg <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!AUTO_INSTALL) {
      stop(
        "Required package not installed: ", pkg, ".\n",
        "Install it manually or set AUTO_INSTALL <- TRUE at the top of the script."
      )
    }
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg)
    }
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

ensure_pkg("data.table")
ensure_pkg("ggplot2")
ensure_pkg("matrixStats")

safe_fwrite <- function(dt, file, sep = "\t") {
  dt <- data.table::as.data.table(dt)
  safe_mkdir(dirname(file))
  data.table::fwrite(dt, file, sep = sep)
  invisible(file)
}

clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[x %in% c("", "NA", "NAN", "NULL")] <- NA_character_
  x
}

extract_tcga_patient <- function(x) {
  x <- as.character(x)
  out <- substr(x, 1, 12)
  out[!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", out)] <- NA_character_
  out
}

auc_rank <- function(y, p) {
  y <- as.integer(y)
  keep <- is.finite(p) & !is.na(y)
  y <- y[keep]
  p <- p[keep]
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

safe_wilcox_2group <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 3 || length(y) < 3) return(NA_real_)
  tryCatch(stats::wilcox.test(x, y)$p.value, error = function(e) NA_real_)
}

safe_spearman <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) < 8 || length(unique(x)) < 3 || length(unique(y)) < 3) {
    return(list(rho = NA_real_, p = NA_real_, n = length(x)))
  }
  z <- tryCatch(stats::cor.test(x, y, method = "spearman", exact = FALSE), error = function(e) NULL)
  if (is.null(z)) return(list(rho = NA_real_, p = NA_real_, n = length(x)))
  list(rho = unname(z$estimate), p = z$p.value, n = length(x))
}

save_plot <- function(plot, stem, width = 10, height = 7, dpi = 300) {
  safe_mkdir(dirname(stem))
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = width, height = height, useDingbats = FALSE)
  ggplot2::ggsave(paste0(stem, ".png"), plot, width = width, height = height, dpi = dpi)
  invisible(stem)
}

split_multi <- function(x) {
  x <- as.character(x)
  if (length(x) == 0 || is.na(x) || x == "") return(character())
  y <- unlist(strsplit(x, "[;,]", perl = TRUE), use.names = FALSE)
  y <- trimws(y)
  y <- y[y != ""]
  y
}

classify_methyl_region <- function(groups) {
  groups <- toupper(groups)
  if (any(groups %in% c("TSS200", "TSS1500", "5'UTR", "1STEXON", "1ST_EXON", "FIRSTEXON"))) {
    return("promoter")
  }
  if (any(groups %in% c("BODY", "GENEBODY", "GENE_BODY"))) {
    return("gene_body")
  }
  "other_gene_region"
}

# ---------------------------- output roots ------------------------------------
out_root <- "results/tcga_methylation_glycome"
tab_root <- file.path(out_root, "tables")
fig_root <- file.path(out_root, "figures")
cache_root <- "data/processed"
safe_mkdir(tab_root)
safe_mkdir(fig_root)
safe_mkdir(cache_root)

message_ts("Running script 26 v4: targeted TCGA-LAML core glycogene methylation-expression analysis with robust GDC download and safe support-table joins.")

# ------------------------- core glycome gene sets -----------------------------
axis_def <- data.table::rbindlist(list(
  data.table::data.table(
    axis_id = "ST3GAL4_SIGLEC9_N_SIALOGLYCAN_AXIS",
    axis_label = "ST3GAL4/Siglec-9 N-sialoglycan immune-evasion axis",
    gene = c("ST3GAL4", "ST3GAL3", "ST6GAL1", "ST6GALNAC4", "CMAS", "GNE", "NANS", "NANP", "SLC35A1", "MGAT1", "MGAT2", "MGAT5", "B4GALT1", "B4GALT5", "B4GALT6", "GCNT1", "SPN", "CD44", "SELPLG", "MUC1")
  ),
  data.table::data.table(
    axis_id = "CD43_SIALOMUCIN_GLYCOIMMUNE_BARRIER_AXIS",
    axis_label = "CD43/SPN sialomucin glyco-immune barrier axis",
    gene = c("SPN", "GALNT1", "GALNT2", "GALNT3", "GALNT6", "GALNT10", "GALNT12", "GALNT14", "GALNT18", "C1GALT1", "C1GALT1C1", "GCNT1", "GCNT2", "B3GNT3", "B3GNT6", "ST3GAL1", "ST3GAL2", "ST3GAL3", "ST3GAL4", "ST6GALNAC1", "ST6GALNAC2", "ST6GALNAC4", "CMAS", "GNE", "NANS", "NANP", "SLC35A1", "MUC1", "SELPLG", "CD44")
  ),
  data.table::data.table(
    axis_id = "SELECTIN_SLEX_ESELECTIN_NICHE_AXIS",
    axis_label = "Fucosylation/sLeX/E-selectin marrow-niche axis",
    gene = c("FUT4", "FUT7", "FUT8", "FUT9", "SLC35C1", "FPGT", "GMDS", "GCNT1", "GCNT2", "B3GNT5", "B4GALT1", "B4GALT5", "ST3GAL4", "ST3GAL6", "SELPLG", "CD44", "SPN")
  ),
  data.table::data.table(
    axis_id = "FLT3_KIT_N_GLYCAN_MATURATION_AXIS",
    axis_label = "FLT3/KIT N-glycan maturation and drug-vulnerability axis",
    gene = c("FLT3", "KIT", "ALG1", "ALG2", "ALG3", "ALG5", "ALG6", "ALG8", "ALG9", "ALG10", "ALG11", "ALG12", "ALG13", "ALG14", "DPM1", "DPM2", "DPM3", "DPAGT1", "DOLK", "MPI", "PMM2", "MOGS", "GANAB", "PRKCSH", "MAN1A1", "MAN1A2", "MAN2A1", "MAN2A2", "MGAT1", "MGAT2", "MGAT4A", "MGAT4B", "MGAT5", "RPN1", "RPN2", "DDOST", "STT3A", "STT3B", "DAD1", "MAGT1", "TUSC3", "FUT8")
  ),
  data.table::data.table(
    axis_id = "GSL_GANGLIOSIDE_DIFFERENTIATION_AXIS",
    axis_label = "Glycosphingolipid/ganglioside differentiation axis",
    gene = c("UGCG", "B4GALT5", "B4GALT6", "B3GNT5", "ST3GAL2", "ST3GAL5", "ST8SIA1", "ST8SIA3", "ST8SIA4", "B4GALNT1", "A4GALT", "FUT7", "FUT9", "NEU3", "GLB1")
  ),
  data.table::data.table(
    axis_id = "GAG_HA_ECM_NICHE_AXIS",
    axis_label = "GAG/hyaluronan ECM and marrow-niche remodeling axis",
    gene = c("HAS1", "HAS2", "HAS3", "HYAL1", "HYAL2", "HYAL3", "HYAL4", "CD44", "HMMR", "EXT1", "EXT2", "EXTL2", "EXTL3", "NDST1", "NDST2", "NDST3", "NDST4", "HS2ST1", "HS3ST1", "HS3ST2", "HS3ST3A1", "HS3ST3B1", "HS6ST1", "HS6ST2", "HS6ST3", "XYLT1", "XYLT2", "B4GALT7", "B3GALT6", "B3GAT3", "CHSY1", "CHSY3", "CHPF", "CHPF2", "CHST3", "CHST7", "CHST11", "CHST12", "CHST13", "CHST15", "DSE", "DSEL", "UST")
  ),
  data.table::data.table(
    axis_id = "O_GLCNAC_HEXOSAMINE_CHROMATIN_AXIS",
    axis_label = "O-GlcNAc/hexosamine/chromatin-linked axis",
    gene = c("OGT", "MGEA5", "GFPT1", "GFPT2", "UAP1", "PGM3", "GNPNAT1", "GNPDA1", "GNPDA2", "SLC35B4")
  )
), use.names = TRUE, fill = TRUE)
axis_def[, gene := clean_gene(gene)]
axis_def <- unique(axis_def[!is.na(gene)])
core_genes <- sort(unique(axis_def$gene))

axis_priority <- data.table::data.table(
  axis_id = c(
    "SELECTIN_SLEX_ESELECTIN_NICHE_AXIS",
    "ST3GAL4_SIGLEC9_N_SIALOGLYCAN_AXIS",
    "CD43_SIALOMUCIN_GLYCOIMMUNE_BARRIER_AXIS",
    "GAG_HA_ECM_NICHE_AXIS",
    "GSL_GANGLIOSIDE_DIFFERENTIATION_AXIS",
    "FLT3_KIT_N_GLYCAN_MATURATION_AXIS",
    "O_GLCNAC_HEXOSAMINE_CHROMATIN_AXIS"
  ),
  manuscript_priority = c("main", "main/supplement", "supplement", "main/supplement", "main/supplement", "supplement", "exploratory")
)
axis_def <- merge(axis_def, axis_priority, by = "axis_id", all.x = TRUE)
safe_fwrite(axis_def, file.path(tab_root, "Core_glycome_axis_gene_definitions.tsv"))
message_ts("Core glycome genes defined: ", length(core_genes), " unique genes across ", uniqueN(axis_def$axis_id), " axes.")

# ------------------------- labels ---------------------------------------------
load_tcga_labels <- function() {
  candidates <- c(
    "data/processed/tcga_laml_metadata.tsv",
    "data/processed/tcga_laml_metadata.rds",
    "data/processed/tcga_laml_cbioportal_labels.tsv",
    "results/tables/AML_TCGA_sample_annotation_for_residuals.tsv"
  )
  x <- NULL
  used <- NA_character_
  for (f in candidates) {
    if (!file.exists(f)) next
    used <- f
    x <- if (grepl("\\.rds$", f)) data.table::as.data.table(readRDS(f)) else data.table::fread(f)
    break
  }
  if (is.null(x)) stop("No TCGA label/metadata file found. Run scripts 22 and 22b first.")
  if (!"sample_id" %in% names(x)) {
    sc <- grep("sample|barcode|submitter", names(x), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(sc)) x[, sample_id := as.character(get(sc))]
  }
  if (!"patient_id" %in% names(x)) {
    if ("sample_id" %in% names(x)) x[, patient_id := extract_tcga_patient(sample_id)]
  }
  if (!"patient_id" %in% names(x)) stop("Could not derive patient_id from ", used)
  label_cols <- grep("^(mut_|fusion_)", names(x), value = TRUE)
  if (length(label_cols) == 0) stop("No mut_* or fusion_* columns found in ", used)
  for (cc in label_cols) x[, (cc) := as.logical(get(cc)) %in% TRUE]
  x <- unique(x[!is.na(patient_id), c("patient_id", "sample_id", label_cols), with = FALSE], by = "patient_id")
  attr(x, "source_file") <- used
  x
}

labels <- load_tcga_labels()
label_cols <- grep("^(mut_|fusion_)", names(labels), value = TRUE)
message_ts("Loaded TCGA labels from: ", attr(labels, "source_file"), "; label columns: ", paste(label_cols, collapse = ", "))

label_map <- data.table::data.table(
  genomic_group = c("NPM1", "FLT3", "DNMT3A", "RUNX1", "ASXL1", "TP53", "IDH2", "TET2", "CEBPA", "IDH1", "NRAS", "KRAS", "KIT", "WT1", "KMT2A", "CBFB_MYH11", "PML_RARA", "RUNX1_RUNX1T1"),
  label_col = c("mut_NPM1", "mut_FLT3", "mut_DNMT3A", "mut_RUNX1", "mut_ASXL1", "mut_TP53", "mut_IDH2", "mut_TET2", "mut_CEBPA", "mut_IDH1", "mut_NRAS", "mut_KRAS", "mut_KIT", "mut_WT1", "fusion_KMT2A", "fusion_CBFB_MYH11", "fusion_PML_RARA", "fusion_RUNX1_RUNX1T1")
)
label_map <- label_map[label_col %in% label_cols]
# Only keep labels with at least one positive and negative.
label_map <- label_map[vapply(label_col, function(cc) {
  n_pos <- sum(labels[[cc]] %in% TRUE, na.rm = TRUE)
  n_neg <- sum(labels[[cc]] %in% FALSE, na.rm = TRUE)
  n_pos >= MIN_POS && n_neg >= MIN_NEG
}, logical(1))]
safe_fwrite(label_map, file.path(tab_root, "TCGA_LAML_labels_used_for_methylation_tests.tsv"))

# ------------------------- expression residuals -------------------------------
compute_tcga_gene_residuals_if_needed <- function(target_genes) {
  expr_file <- "data/processed/tcga_laml_logcpm_gene_symbol.rds"
  centroid_file <- "data/processed/Hay_HCA_normal_celltype_centroid_logcpm_gene_symbol.rds"
  match_file <- "results/tables/AML_TCGA_nearest_Hay_normal_counterpart.tsv"
  if (!all(file.exists(c(expr_file, centroid_file, match_file)))) {
    stop(
      "Could not find TCGA gene residual file and cannot recompute residuals because one or more inputs are missing:\n",
      paste(c(expr_file, centroid_file, match_file), collapse = "\n")
    )
  }
  expr <- readRDS(expr_file)
  cent <- readRDS(centroid_file)
  match_dt <- data.table::fread(match_file)
  rownames(expr) <- clean_gene(rownames(expr))
  rownames(cent) <- clean_gene(rownames(cent))
  genes <- intersect(clean_gene(target_genes), intersect(rownames(expr), rownames(cent)))
  if (length(genes) == 0) stop("None of the target genes are present in TCGA expression and normal centroid matrices.")
  expr <- expr[genes, , drop = FALSE]
  cent <- cent[genes, , drop = FALSE]
  combined <- cbind(expr, cent)
  z <- t(scale(t(as.matrix(combined))))
  z[!is.finite(z)] <- 0
  expr_z <- z[, colnames(expr), drop = FALSE]
  cent_z <- z[, colnames(cent), drop = FALSE]
  out <- data.table::rbindlist(lapply(colnames(expr_z), function(sid) {
    mct <- match_dt[sample_id == sid, matched_normal_cell_type][1]
    if (is.na(mct) || !mct %in% colnames(cent_z)) return(NULL)
    data.table::data.table(
      cohort = "TCGA_LAML",
      sample_id = sid,
      patient_id = extract_tcga_patient(sid),
      matched_normal_cell_type = mct,
      gene = genes,
      aml_gene_z = as.numeric(expr_z[genes, sid]),
      matched_normal_gene_z = as.numeric(cent_z[genes, mct]),
      gene_residual = as.numeric(expr_z[genes, sid]) - as.numeric(cent_z[genes, mct])
    )
  }), use.names = TRUE, fill = TRUE)
  out
}

load_tcga_gene_residuals <- function(target_genes) {
  candidates <- c(
    "results/literature_guided_axes/Targeted_glyco_gene_residuals_long_TCGA.tsv",
    "results/tables/Targeted_glyco_gene_residuals_long_TCGA.tsv",
    "results/tcga_methylation_glycome/tables/TCGA_LAML_core_gene_expression_residuals.tsv"
  )
  x <- NULL
  used <- NA_character_
  for (f in candidates) {
    if (!file.exists(f)) next
    x <- data.table::fread(f)
    used <- f
    break
  }
  if (is.null(x)) {
    message_ts("No cached TCGA targeted gene residual file found. Recomputing from expression and normal centroids.")
    x <- compute_tcga_gene_residuals_if_needed(target_genes)
    used <- "computed_in_script_26"
  }
  if (!"sample_id" %in% names(x)) stop("Expression residual table lacks sample_id.")
  if (!"patient_id" %in% names(x)) x[, patient_id := extract_tcga_patient(sample_id)]
  if (!"gene" %in% names(x)) {
    gc <- grep("gene|symbol", names(x), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(gc)) setnames(x, gc, "gene") else stop("Expression residual table lacks a gene column.")
  }
  if (!"gene_residual" %in% names(x)) {
    rc <- grep("gene_residual|residual|expr", names(x), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(rc)) setnames(x, rc, "gene_residual") else stop("Expression residual table lacks gene_residual or residual-like column.")
  }
  x[, gene := clean_gene(gene)]
  x <- x[gene %in% target_genes & !is.na(patient_id)]
  attr(x, "source_file") <- used
  x
}

expr_res <- load_tcga_gene_residuals(core_genes)
message_ts("Loaded TCGA gene residuals from: ", attr(expr_res, "source_file"), "; rows: ", nrow(expr_res))
safe_fwrite(expr_res, file.path(tab_root, "TCGA_LAML_core_gene_expression_residuals.tsv"))

# Collapse RNA residuals to patient/gene for methylation-expression integration.
expr_pat <- expr_res[
  is.finite(gene_residual) & !is.na(patient_id) & !is.na(gene),
  .(
    expr_residual = mean(gene_residual, na.rm = TRUE),
    expr_residual_median = median(gene_residual, na.rm = TRUE),
    n_expr_samples = uniqueN(sample_id)
  ),
  by = .(patient_id, gene)
]
expr_pat <- merge(expr_pat, labels[, c("patient_id", label_cols), with = FALSE], by = "patient_id", all.x = TRUE)

# ------------------------- methylation download/load --------------------------
find_col <- function(nms, candidates_regex) {
  for (pat in candidates_regex) {
    hit <- grep(pat, nms, ignore.case = TRUE, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  NA_character_
}

annotation_from_minfi_450k <- function(probe_ids) {
  if (!requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE)) {
    if (AUTO_INSTALL) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install("IlluminaHumanMethylation450kanno.ilmn12.hg19", ask = FALSE, update = FALSE)
    }
  }
  if (!requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE)) {
    return(data.table::data.table())
  }
  if (!requireNamespace("minfi", quietly = TRUE)) {
    if (AUTO_INSTALL) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install("minfi", ask = FALSE, update = FALSE)
    }
  }
  if (!requireNamespace("minfi", quietly = TRUE)) {
    return(data.table::data.table())
  }
  anno <- minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19::IlluminaHumanMethylation450kanno.ilmn12.hg19)
  anno <- data.table::as.data.table(anno, keep.rownames = "probe_id")
  anno <- anno[probe_id %in% probe_ids]
  anno
}

extract_methylation_from_tcga <- function(se_or_dt) {
  # Returns list(beta = matrix, anno = data.table)
  if (inherits(se_or_dt, "SummarizedExperiment")) {
    ensure_pkg("SummarizedExperiment", bioc = TRUE)
    beta <- SummarizedExperiment::assay(se_or_dt)
    beta <- as.matrix(beta)
    anno <- data.table::as.data.table(SummarizedExperiment::rowData(se_or_dt), keep.rownames = "probe_id")
    if (!"probe_id" %in% names(anno)) anno[, probe_id := rownames(beta)]
    if (is.null(rownames(beta))) rownames(beta) <- anno$probe_id
    return(list(beta = beta, anno = anno))
  }
  if (is.data.frame(se_or_dt) || data.table::is.data.table(se_or_dt)) {
    dt <- data.table::as.data.table(se_or_dt)
    probe_col <- find_col(names(dt), c("^Composite.Element.REF$", "Composite", "probe", "cg[0-9]"))
    if (is.na(probe_col)) probe_col <- names(dt)[1]
    probe_id <- as.character(dt[[probe_col]])
    sample_cols <- grep("^TCGA-", names(dt), value = TRUE)
    if (length(sample_cols) == 0) {
      sample_cols <- setdiff(names(dt)[vapply(dt, is.numeric, logical(1))], probe_col)
    }
    beta <- as.matrix(dt[, ..sample_cols])
    storage.mode(beta) <- "double"
    rownames(beta) <- probe_id
    anno <- data.table::data.table(probe_id = probe_id)
    return(list(beta = beta, anno = anno))
  }
  stop("Unsupported methylation object class: ", paste(class(se_or_dt), collapse = ", "))
}

clean_failed_gdc_archives <- function(directory) {
  if (!isTRUE(CLEAN_FAILED_GDC_ARCHIVES) || !dir.exists(directory)) return(invisible(FALSE))
  bad <- list.files(
    directory,
    pattern = "\\.tar\\.gz$|\\.partial$|\\.tmp$",
    full.names = TRUE,
    recursive = TRUE
  )
  if (length(bad) > 0) {
    message_ts("Removing potentially incomplete GDC archive/temp files: ", length(bad))
    unlink(bad, force = TRUE)
  }
  invisible(TRUE)
}

robust_gdc_download <- function(query) {
  safe_mkdir(GDC_DOWNLOAD_DIR)
  methods <- if (identical(METH_DOWNLOAD_METHOD, "auto")) c("api", "client") else METH_DOWNLOAD_METHOD
  last_error <- NULL
  for (method in methods) {
    for (attempt in seq_len(METH_DOWNLOAD_RETRY_N)) {
      message_ts(
        "GDCdownload attempt ", attempt, "/", METH_DOWNLOAD_RETRY_N,
        " using method=", method,
        if (method == "api") paste0(", files.per.chunk=", METH_FILES_PER_CHUNK) else "",
        "; directory=", GDC_DOWNLOAD_DIR
      )
      clean_failed_gdc_archives(GDC_DOWNLOAD_DIR)
      ok <- tryCatch({
        if (method == "api") {
          TCGAbiolinks::GDCdownload(
            query,
            method = "api",
            files.per.chunk = METH_FILES_PER_CHUNK,
            directory = GDC_DOWNLOAD_DIR
          )
        } else if (method == "client") {
          TCGAbiolinks::GDCdownload(
            query,
            method = "client",
            directory = GDC_DOWNLOAD_DIR
          )
        } else {
          stop("Unsupported METH_DOWNLOAD_METHOD: ", method)
        }
        TRUE
      }, error = function(e) {
        last_error <<- conditionMessage(e)
        message_ts("GDCdownload failed: ", last_error)
        FALSE
      })
      if (isTRUE(ok)) return(invisible(TRUE))
      Sys.sleep(5)
    }
  }
  stop(
    "GDCdownload failed after robust retries. Last error: ", last_error, "\n",
    "Recommended fixes:\n",
    "1) Keep METH_FILES_PER_CHUNK <- 1 and rerun; TCGAbiolinks will usually skip files already downloaded.\n",
    "2) If GDC client is installed, set METH_DOWNLOAD_METHOD <- 'client'.\n",
    "3) Or manually prepare cached files:\n",
    "   data/processed/tcga_laml_methylation_beta_matrix.rds\n",
    "   data/processed/tcga_laml_methylation_probe_annotation.tsv"
  )
}

load_or_download_methylation <- function() {
  beta_rds <- file.path(cache_root, "tcga_laml_methylation_beta_matrix.rds")
  anno_tsv <- file.path(cache_root, "tcga_laml_methylation_probe_annotation.tsv")
  if (file.exists(beta_rds) && file.exists(anno_tsv)) {
    message_ts("Loading cached methylation beta matrix and annotation.")
    beta <- readRDS(beta_rds)
    anno <- data.table::fread(anno_tsv)
    return(list(beta = beta, anno = anno, source = "cached"))
  }
  if (!DOWNLOAD_METHYLATION_IF_MISSING) {
    stop("Methylation cache not found and DOWNLOAD_METHYLATION_IF_MISSING is FALSE.")
  }
  ensure_pkg("TCGAbiolinks", bioc = TRUE)
  ensure_pkg("SummarizedExperiment", bioc = TRUE)
  message_ts("Downloading TCGA-LAML 450K methylation data using TCGAbiolinks robust mode. This may take time.")
  message_ts("Using smaller chunks to avoid Windows/GDC truncated tar archive errors.")
  query <- tryCatch({
    TCGAbiolinks::GDCquery(
      project = PROJECT_ID,
      data.category = "DNA Methylation",
      data.type = "Methylation Beta Value",
      platform = METH_PLATFORM
    )
  }, error = function(e) {
    message_ts("GDCquery with data.type failed; retrying without data.type. Error: ", conditionMessage(e))
    TCGAbiolinks::GDCquery(
      project = PROJECT_ID,
      data.category = "DNA Methylation",
      platform = METH_PLATFORM
    )
  })
  robust_gdc_download(query)
  se <- tryCatch({
    TCGAbiolinks::GDCprepare(query, directory = GDC_DOWNLOAD_DIR)
  }, error = function(e) {
    stop(
      "GDCprepare failed after download. Error: ", conditionMessage(e), "\n",
      "If the download was interrupted, delete ", GDC_DOWNLOAD_DIR,
      " and rerun, or switch METH_DOWNLOAD_METHOD to 'client'."
    )
  })
  ext <- extract_methylation_from_tcga(se)
  beta <- ext$beta
  anno <- ext$anno
  saveRDS(beta, beta_rds)
  safe_fwrite(anno, anno_tsv)
  list(beta = beta, anno = anno, source = paste0("TCGAbiolinks_GDC_", METH_DOWNLOAD_METHOD, "_chunk", METH_FILES_PER_CHUNK))
}

meth <- load_or_download_methylation()
beta <- meth$beta
anno <- data.table::as.data.table(meth$anno)
if (is.null(rownames(beta))) {
  if ("probe_id" %in% names(anno)) rownames(beta) <- anno$probe_id else stop("Methylation beta matrix lacks rownames/probe IDs.")
}
message_ts("Methylation beta matrix loaded: ", nrow(beta), " probes x ", ncol(beta), " samples; source: ", meth$source)

# ------------------------- probe-to-gene mapping ------------------------------
make_probe_gene_map <- function(anno, beta_probe_ids, target_genes) {
  anno <- data.table::as.data.table(anno)
  if (!"probe_id" %in% names(anno)) anno[, probe_id := beta_probe_ids[seq_len(.N)]]
  # Try rowData/GDC columns first.
  gene_col <- find_col(names(anno), c("^UCSC_RefGene_Name$", "UCSC.*Gene.*Name", "RefGene.*Name", "gene.*symbol", "Gene.*Symbol", "symbol"))
  group_col <- find_col(names(anno), c("^UCSC_RefGene_Group$", "UCSC.*Gene.*Group", "RefGene.*Group", "gene.*group", "feature"))
  if (is.na(gene_col) || all(is.na(anno[[gene_col]]) | anno[[gene_col]] == "")) {
    message_ts("No usable probe gene mapping in GDC object. Trying minfi/450K annotation package.")
    minfi_anno <- annotation_from_minfi_450k(beta_probe_ids)
    if (nrow(minfi_anno) > 0) {
      anno <- minfi_anno
      gene_col <- find_col(names(anno), c("^UCSC_RefGene_Name$", "UCSC.*Gene.*Name", "RefGene.*Name"))
      group_col <- find_col(names(anno), c("^UCSC_RefGene_Group$", "UCSC.*Gene.*Group", "RefGene.*Group"))
    }
  }
  if (is.na(gene_col)) {
    stop(
      "Could not identify a probe-to-gene annotation column. ",
      "Please provide data/processed/tcga_laml_methylation_probe_annotation.tsv ",
      "with columns probe_id, UCSC_RefGene_Name, and UCSC_RefGene_Group."
    )
  }
  if (is.na(group_col)) {
    warning("No UCSC_RefGene_Group-like column found; all mapped probes will be region='all' only.")
  }
  rows <- data.table::rbindlist(lapply(seq_len(nrow(anno)), function(i) {
    pid <- as.character(anno$probe_id[i])
    genes <- clean_gene(split_multi(anno[[gene_col]][i]))
    genes <- genes[!is.na(genes) & genes %in% target_genes]
    if (length(genes) == 0) return(NULL)
    groups <- if (!is.na(group_col)) split_multi(anno[[group_col]][i]) else character()
    region <- if (length(groups) == 0) "all" else classify_methyl_region(groups)
    data.table::data.table(probe_id = pid, gene = unique(genes), region_probe = region)
  }), use.names = TRUE, fill = TRUE)
  if (nrow(rows) == 0) stop("No methylation probes mapped to core glycome genes.")
  rows <- unique(rows[probe_id %in% beta_probe_ids])
  rows
}

probe_map <- make_probe_gene_map(anno, rownames(beta), core_genes)
safe_fwrite(probe_map, file.path(tab_root, "TCGA_LAML_core_glycome_probe_gene_map.tsv"))
message_ts("Mapped ", uniqueN(probe_map$probe_id), " methylation probes to ", uniqueN(probe_map$gene), " core glycome genes.")

# ------------------------- summarize beta by gene/region/sample ---------------
make_gene_region_methylation <- function(beta, probe_map) {
  keep_probes <- intersect(rownames(beta), unique(probe_map$probe_id))
  beta_core <- beta[keep_probes, , drop = FALSE]
  beta_dt <- data.table::as.data.table(beta_core, keep.rownames = "probe_id")
  beta_long <- data.table::melt(
    beta_dt,
    id.vars = "probe_id",
    variable.name = "sample_id",
    value.name = "beta",
    variable.factor = FALSE
  )
  beta_long[, beta := as.numeric(beta)]
  beta_long <- beta_long[is.finite(beta)]
  pm <- probe_map[probe_id %in% keep_probes]
  # Probe-level mapped region.
  by_region <- merge(beta_long, pm, by = "probe_id", allow.cartesian = TRUE)
  by_region <- by_region[region_probe %in% c("promoter", "gene_body", "other_gene_region")]
  region_summary <- by_region[
    ,
    .(
      methylation_beta = mean(beta, na.rm = TRUE),
      methylation_beta_median = median(beta, na.rm = TRUE),
      n_probes = uniqueN(probe_id)
    ),
    by = .(sample_id, gene, region = region_probe)
  ]
  # All mapped probes per gene.
  all_summary <- merge(beta_long, unique(pm[, .(probe_id, gene)]), by = "probe_id", allow.cartesian = TRUE)[
    ,
    .(
      methylation_beta = mean(beta, na.rm = TRUE),
      methylation_beta_median = median(beta, na.rm = TRUE),
      n_probes = uniqueN(probe_id)
    ),
    by = .(sample_id, gene)
  ]
  all_summary[, region := "all"]
  out <- data.table::rbindlist(list(region_summary, all_summary), use.names = TRUE, fill = TRUE)
  out[, patient_id := extract_tcga_patient(sample_id)]
  out <- out[!is.na(patient_id)]
  out[]
}

methyl_long <- make_gene_region_methylation(beta, probe_map)
safe_fwrite(methyl_long, file.path(tab_root, "TCGA_LAML_core_glycome_methylation_by_gene_region_sample.tsv"))
message_ts("Gene-region methylation table rows: ", nrow(methyl_long))

# Collapse to patient/gene/region to match RNA patient IDs.
meth_pat <- methyl_long[
  is.finite(methylation_beta),
  .(
    methylation_beta = mean(methylation_beta, na.rm = TRUE),
    methylation_beta_median = median(methylation_beta_median, na.rm = TRUE),
    n_methylation_samples = uniqueN(sample_id),
    n_probes = max(n_probes, na.rm = TRUE)
  ),
  by = .(patient_id, gene, region)
]
meth_pat <- merge(meth_pat, labels[, c("patient_id", label_cols), with = FALSE], by = "patient_id", all.x = TRUE)
safe_fwrite(meth_pat, file.path(tab_root, "TCGA_LAML_core_glycome_methylation_by_gene_region_patient.tsv"))

# ------------------------- subtype tests functions ----------------------------
run_subtype_tests <- function(dt, value_col, feature_cols = NULL, id_cols, label_map, min_pos = 5L, min_neg = 10L) {
  # Robust subtype testing helper.
  # v3 fix: avoid split(...$V1) construction that can fail when data.table
  # returns an atomic vector, especially for one-column id_cols.
  dt <- data.table::as.data.table(dt)
  label_map <- data.table::as.data.table(label_map)

  required_cols <- unique(c(value_col, id_cols, label_map$label_col))
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0) {
    stop("run_subtype_tests: input table is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  if (!nrow(dt)) {
    empty <- data.table::data.table()
    return(empty)
  }

  # Keep values numeric and finite for tests, but preserve grouping columns.
  dt[, (value_col) := suppressWarnings(as.numeric(get(value_col)))]
  dt <- dt[is.finite(get(value_col))]
  if (!nrow(dt)) return(data.table::data.table())

  # Standardize id columns as character for stable output and grouping.
  for (cc in id_cols) dt[, (cc) := as.character(get(cc))]

  # Construct a stable group key. .SD can be one or multiple columns.
  dt[, .grp_key := do.call(paste, c(lapply(.SD, as.character), sep = "|||")), .SDcols = id_cols]
  group_keys <- unique(dt$.grp_key)

  out_list <- list()
  k <- 0L

  for (i in seq_len(nrow(label_map))) {
    lab <- as.character(label_map$label_col[i])
    grp <- as.character(label_map$genomic_group[i])
    if (!lab %in% names(dt)) next

    for (gkey in group_keys) {
      dd <- dt[.grp_key == gkey]
      if (!nrow(dd)) next

      raw_flag <- dd[[lab]]
      if (is.logical(raw_flag)) {
        flag <- raw_flag %in% TRUE
      } else if (is.numeric(raw_flag) || is.integer(raw_flag)) {
        flag <- is.finite(raw_flag) & raw_flag == 1
      } else {
        flag <- toupper(trimws(as.character(raw_flag))) %in% c("1", "TRUE", "T", "YES", "Y", "POS", "POSITIVE")
      }
      flag[is.na(flag)] <- FALSE

      x <- dd[flag == TRUE][[value_col]]
      y <- dd[flag == FALSE][[value_col]]
      x <- x[is.finite(x)]
      y <- y[is.finite(y)]
      n_pos <- length(x)
      n_neg <- length(y)

      p <- if (n_pos < min_pos || n_neg < min_neg) NA_real_ else safe_wilcox_2group(x, y)
      med_pos <- if (n_pos > 0) median(x, na.rm = TRUE) else NA_real_
      med_neg <- if (n_neg > 0) median(y, na.rm = TRUE) else NA_real_
      auc_val <- auc_rank(as.integer(flag), dd[[value_col]])

      id_vals <- as.list(dd[1, ..id_cols])
      k <- k + 1L
      out_list[[k]] <- data.table::as.data.table(c(
        id_vals,
        list(
          genomic_group = grp,
          label_col = lab,
          n_positive = n_pos,
          n_negative = n_neg,
          median_positive = med_pos,
          median_negative = med_neg,
          delta_median = med_pos - med_neg,
          p_value = p,
          auc = auc_val
        )
      ))
    }
  }

  out <- data.table::rbindlist(out_list, use.names = TRUE, fill = TRUE)
  if (!nrow(out)) return(out)

  for (cc in id_cols) out[, (cc) := as.character(get(cc))]
  out[, fdr := stats::p.adjust(p_value, method = "BH"), by = genomic_group]
  data.table::setcolorder(
    out,
    c(id_cols, "genomic_group", "label_col", "n_positive", "n_negative",
      "median_positive", "median_negative", "delta_median", "p_value", "fdr", "auc")
  )
  out[order(fdr, -abs(delta_median))]
}

# ------------------------- methylation subtype tests --------------------------
message_ts("Testing subtype-associated methylation differences for core genes.")
methyl_tests <- run_subtype_tests(
  meth_pat[region %in% c("promoter", "gene_body", "all")],
  value_col = "methylation_beta",
  feature_cols = NULL,
  id_cols = c("gene", "region"),
  label_map = label_map,
  min_pos = MIN_POS,
  min_neg = MIN_NEG
)
safe_fwrite(methyl_tests, file.path(tab_root, "TCGA_LAML_methylation_subtype_tests_core_glycogenes.tsv"))

message_ts("Testing subtype-associated expression-residual differences for core genes.")
expr_tests <- run_subtype_tests(
  expr_pat,
  value_col = "expr_residual",
  feature_cols = NULL,
  id_cols = c("gene"),
  label_map = label_map,
  min_pos = MIN_POS,
  min_neg = MIN_NEG
)
safe_fwrite(expr_tests, file.path(tab_root, "TCGA_LAML_expression_residual_subtype_tests_core_glycogenes.tsv"))

# ------------------------- methylation-expression correlations ----------------
message_ts("Computing methylation-expression correlations by gene and region.")
me <- merge(
  meth_pat[, .(patient_id, gene, region, methylation_beta, n_probes)],
  expr_pat[, .(patient_id, gene, expr_residual)],
  by = c("patient_id", "gene"),
  allow.cartesian = TRUE
)
me <- me[is.finite(methylation_beta) & is.finite(expr_residual)]
safe_fwrite(me, file.path(tab_root, "TCGA_LAML_methylation_expression_merged_core_glycogenes.tsv"))

cor_tests <- me[
  ,
  {
    z <- safe_spearman(methylation_beta, expr_residual)
    .(n = z$n, spearman_rho = z$rho, p_value = z$p)
  },
  by = .(gene, region)
]
cor_tests[, fdr := p.adjust(p_value, method = "BH"), by = region]

# Keep one correlation row per gene-region for downstream integration before
# adding axis annotations. Genes can belong to multiple glycome axes; joining an
# already axis-expanded correlation table to an already axis-expanded support
# table causes a many-to-many cartesian join. v4 avoids that by storing a core
# correlation table first and only adding axis labels for the standalone output.
cor_tests_core <- unique(cor_tests[, .(gene, region, spearman_rho, p_value, fdr)])

cor_tests_out <- merge(cor_tests_core, unique(axis_def[, .(gene, axis_id, axis_label)]), by = "gene", all.x = TRUE, allow.cartesian = TRUE)
safe_fwrite(cor_tests_out[order(fdr, -abs(spearman_rho))], file.path(tab_root, "TCGA_LAML_methylation_expression_correlations_core_glycogenes.tsv"))

# ------------------------- integrated support table ---------------------------
message_ts("Integrating methylation, expression-residual, and axis information.")
expr_summary <- unique(expr_tests[, .(
  gene,
  genomic_group,
  expr_n_positive = n_positive,
  expr_n_negative = n_negative,
  expr_delta_median = delta_median,
  expr_p_value = p_value,
  expr_fdr = fdr,
  expr_auc = auc
)])

meth_summary <- unique(methyl_tests[, .(
  gene,
  region,
  genomic_group,
  meth_n_positive = n_positive,
  meth_n_negative = n_negative,
  meth_delta_median = delta_median,
  meth_p_value = p_value,
  meth_fdr = fdr,
  meth_auc = auc
)])

# First create the gene-group-region support backbone and add correlations.
# Add axis annotations only at the end, because multiple axis memberships are expected.
support <- merge(expr_summary, meth_summary, by = c("gene", "genomic_group"), allow.cartesian = TRUE)
support <- merge(
  support,
  cor_tests_core[, .(gene, region, spearman_rho, cor_p_value = p_value, cor_fdr = fdr)],
  by = c("gene", "region"),
  all.x = TRUE
)
support <- merge(support, unique(axis_def[, .(gene, axis_id, axis_label, manuscript_priority)]), by = "gene", all.x = TRUE, allow.cartesian = TRUE)
support[, methylation_expression_pattern := fifelse(
  region == "promoter" & is.finite(expr_delta_median) & is.finite(meth_delta_median) & expr_delta_median > 0 & meth_delta_median < 0,
  "promoter_hypomethylation_with_higher_expression",
  fifelse(
    region == "promoter" & is.finite(expr_delta_median) & is.finite(meth_delta_median) & expr_delta_median < 0 & meth_delta_median > 0,
    "promoter_hypermethylation_with_lower_expression",
    fifelse(
      region == "gene_body" & is.finite(expr_delta_median) & is.finite(meth_delta_median) & sign(expr_delta_median) == sign(meth_delta_median),
      "gene_body_same_direction_expression_methylation",
      "not_canonical_or_unclear"
    )
  )
)]
support[, has_subtype_expression_signal := is.finite(expr_fdr) & expr_fdr < 0.10]
support[, has_subtype_methylation_signal := is.finite(meth_fdr) & meth_fdr < 0.10]
support[, has_inverse_promoter_correlation := region == "promoter" & is.finite(spearman_rho) & spearman_rho < 0 & is.finite(cor_fdr) & cor_fdr < 0.10]
support[, regulatory_support_tier := fifelse(
  methylation_expression_pattern %in% c("promoter_hypomethylation_with_higher_expression", "promoter_hypermethylation_with_lower_expression") &
    has_subtype_expression_signal & has_subtype_methylation_signal & has_inverse_promoter_correlation,
  "Tier 1: subtype expression + promoter methylation + inverse correlation",
  fifelse(
    methylation_expression_pattern %in% c("promoter_hypomethylation_with_higher_expression", "promoter_hypermethylation_with_lower_expression") &
      has_subtype_expression_signal & has_subtype_methylation_signal,
    "Tier 2: subtype expression + promoter methylation",
    fifelse(
      has_subtype_expression_signal & has_inverse_promoter_correlation,
      "Tier 3: subtype expression + inverse promoter correlation",
      fifelse(
        has_subtype_methylation_signal | has_inverse_promoter_correlation,
        "Tier 4: methylation support only/exploratory",
        "No clear methylation support"
      )
    )
  )
)]
support <- support[order(regulatory_support_tier, genomic_group, region, -abs(expr_delta_median), -abs(meth_delta_median))]
safe_fwrite(support, file.path(tab_root, "TCGA_LAML_methylation_expression_epigenetic_support.tsv"))

# ------------------------- axis-level methylation scores ----------------------
message_ts("Computing axis-level methylation scores and correlations.")
axis_meth <- merge(
  meth_pat[region %in% c("promoter", "gene_body", "all"), .(patient_id, gene, region, methylation_beta)],
  unique(axis_def[, .(axis_id, axis_label, gene)]),
  by = "gene",
  allow.cartesian = TRUE
)[
  ,
  .(
    axis_methylation_beta = mean(methylation_beta, na.rm = TRUE),
    median_gene_methylation_beta = median(methylation_beta, na.rm = TRUE),
    n_axis_genes_measured = uniqueN(gene)
  ),
  by = .(patient_id, axis_id, axis_label, region)
]
axis_meth <- merge(axis_meth, labels[, c("patient_id", label_cols), with = FALSE], by = "patient_id", all.x = TRUE)
safe_fwrite(axis_meth, file.path(tab_root, "TCGA_LAML_axis_methylation_scores_by_patient.tsv"))

axis_expr <- merge(
  expr_pat[, .(patient_id, gene, expr_residual)],
  unique(axis_def[, .(axis_id, axis_label, gene)]),
  by = "gene",
  allow.cartesian = TRUE
)[
  ,
  .(
    axis_expr_residual = mean(expr_residual, na.rm = TRUE),
    median_gene_expr_residual = median(expr_residual, na.rm = TRUE),
    n_axis_genes_measured = uniqueN(gene)
  ),
  by = .(patient_id, axis_id, axis_label)
]
axis_expr <- merge(axis_expr, labels[, c("patient_id", label_cols), with = FALSE], by = "patient_id", all.x = TRUE)
safe_fwrite(axis_expr, file.path(tab_root, "TCGA_LAML_axis_expression_residual_scores_by_patient.tsv"))

axis_meth_tests <- run_subtype_tests(
  axis_meth,
  value_col = "axis_methylation_beta",
  feature_cols = NULL,
  id_cols = c("axis_id", "axis_label", "region"),
  label_map = label_map,
  min_pos = MIN_POS,
  min_neg = MIN_NEG
)
safe_fwrite(axis_meth_tests, file.path(tab_root, "TCGA_LAML_axis_methylation_subtype_tests.tsv"))

axis_expr_tests <- run_subtype_tests(
  axis_expr,
  value_col = "axis_expr_residual",
  feature_cols = NULL,
  id_cols = c("axis_id", "axis_label"),
  label_map = label_map,
  min_pos = MIN_POS,
  min_neg = MIN_NEG
)
safe_fwrite(axis_expr_tests, file.path(tab_root, "TCGA_LAML_axis_expression_residual_subtype_tests.tsv"))

axis_me <- merge(
  axis_meth[, .(patient_id, axis_id, axis_label, region, axis_methylation_beta)],
  axis_expr[, .(patient_id, axis_id, axis_expr_residual)],
  by = c("patient_id", "axis_id"),
  allow.cartesian = TRUE
)
axis_cor <- axis_me[
  ,
  {
    z <- safe_spearman(axis_methylation_beta, axis_expr_residual)
    .(n = z$n, spearman_rho = z$rho, p_value = z$p)
  },
  by = .(axis_id, axis_label, region)
]
axis_cor[, fdr := p.adjust(p_value, method = "BH"), by = region]
safe_fwrite(axis_cor[order(fdr, -abs(spearman_rho))], file.path(tab_root, "TCGA_LAML_axis_methylation_expression_correlations.tsv"))

# ------------------------- plotting prep --------------------------------------
# Main subtypes/order to emphasize in manuscripts.
plot_groups <- intersect(
  c("NPM1", "FLT3", "RUNX1_RUNX1T1", "CBFB_MYH11", "PML_RARA", "CEBPA", "TP53", "IDH1", "IDH2", "RUNX1", "DNMT3A", "KMT2A"),
  label_map$genomic_group
)

# Figure 26A: axis promoter methylation by subtype.
axis_heat <- axis_meth_tests[region == "promoter" & genomic_group %in% plot_groups]
if (nrow(axis_heat) > 0) {
  axis_heat[, star := fifelse(is.finite(fdr) & fdr < 0.001, "***", fifelse(is.finite(fdr) & fdr < 0.01, "**", fifelse(is.finite(fdr) & fdr < 0.05, "*", "")))]
  axis_heat[, genomic_group := factor(genomic_group, levels = plot_groups)]
  axis_order <- unique(axis_def[, .(axis_id, axis_label)])
  axis_heat <- merge(axis_heat, axis_order, by = c("axis_id", "axis_label"), all.x = TRUE)
  pA <- ggplot2::ggplot(axis_heat, ggplot2::aes(x = genomic_group, y = axis_label, fill = delta_median)) +
    ggplot2::geom_tile(color = "grey85", linewidth = 0.25) +
    ggplot2::geom_text(ggplot2::aes(label = star), size = 3) +
    ggplot2::scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, na.value = "grey95") +
    ggplot2::labs(
      title = "Promoter methylation of literature-guided glycome axes in TCGA-LAML",
      subtitle = "Positive values indicate higher promoter methylation in the indicated genomic group",
      x = "Genomic group", y = NULL, fill = "Delta median\nbeta"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid = ggplot2::element_blank())
  save_plot(pA, file.path(fig_root, "Fig26A_axis_promoter_methylation_heatmap_TCGA"), width = 11, height = 6)
}

# Figure 26B: matched expression residual heatmap for same axes.
axis_expr_heat <- axis_expr_tests[genomic_group %in% plot_groups]
if (nrow(axis_expr_heat) > 0) {
  axis_expr_heat[, star := fifelse(is.finite(fdr) & fdr < 0.001, "***", fifelse(is.finite(fdr) & fdr < 0.01, "**", fifelse(is.finite(fdr) & fdr < 0.05, "*", "")))]
  axis_expr_heat[, genomic_group := factor(genomic_group, levels = plot_groups)]
  pB <- ggplot2::ggplot(axis_expr_heat, ggplot2::aes(x = genomic_group, y = axis_label, fill = delta_median)) +
    ggplot2::geom_tile(color = "grey85", linewidth = 0.25) +
    ggplot2::geom_text(ggplot2::aes(label = star), size = 3) +
    ggplot2::scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, na.value = "grey95") +
    ggplot2::labs(
      title = "Expression residuals of literature-guided glycome axes in TCGA-LAML",
      subtitle = "Positive values indicate higher expression than matched normal state in the indicated genomic group",
      x = "Genomic group", y = NULL, fill = "Delta median\nresidual"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid = ggplot2::element_blank())
  save_plot(pB, file.path(fig_root, "Fig26B_axis_expression_residual_heatmap_TCGA"), width = 11, height = 6)
}

# Figure 26C: gene-level promoter methylation heatmap for top informative genes.
promoter_support <- support[region == "promoter"]
rank_genes <- promoter_support[
  ,
  .(
    best_tier = min(match(regulatory_support_tier, c(
      "Tier 1: subtype expression + promoter methylation + inverse correlation",
      "Tier 2: subtype expression + promoter methylation",
      "Tier 3: subtype expression + inverse promoter correlation",
      "Tier 4: methylation support only/exploratory",
      "No clear methylation support"
    )), na.rm = TRUE),
    max_abs_expr = max(abs(expr_delta_median), na.rm = TRUE),
    max_abs_meth = max(abs(meth_delta_median), na.rm = TRUE)
  ),
  by = gene
][order(best_tier, -max_abs_expr, -max_abs_meth)]
heat_genes <- head(rank_genes$gene, TOP_N_HEATMAP_GENES)
if (length(heat_genes) > 1) {
  gh <- methyl_tests[region == "promoter" & gene %in% heat_genes & genomic_group %in% plot_groups]
  gh[, star := fifelse(is.finite(fdr) & fdr < 0.001, "***", fifelse(is.finite(fdr) & fdr < 0.01, "**", fifelse(is.finite(fdr) & fdr < 0.05, "*", "")))]
  gh[, genomic_group := factor(genomic_group, levels = plot_groups)]
  gh[, gene := factor(gene, levels = rev(heat_genes))]
  pC <- ggplot2::ggplot(gh, ggplot2::aes(x = genomic_group, y = gene, fill = delta_median)) +
    ggplot2::geom_tile(color = "grey85", linewidth = 0.15) +
    ggplot2::geom_text(ggplot2::aes(label = star), size = 2.2) +
    ggplot2::scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0, na.value = "grey95") +
    ggplot2::labs(
      title = "Promoter methylation differences in core glycome-related genes",
      subtitle = "Top genes prioritized by methylation-expression support",
      x = "Genomic group", y = "Core glycogene", fill = "Delta median\nbeta"
    ) +
    ggplot2::theme_bw(base_size = 8) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid = ggplot2::element_blank())
  save_plot(pC, file.path(fig_root, "Fig26C_core_gene_promoter_methylation_heatmap_TCGA"), width = 11, height = max(7, min(15, length(heat_genes) * 0.18 + 2)))
}

# Figure 26D: methylation-expression correlation examples.
example_genes <- c("ST3GAL4", "SPN", "GCNT1", "FUT7", "FUT4", "SELPLG", "CD44", "HAS2", "HYAL2", "EXT1", "CHST12", "ST8SIA1", "UGCG", "B4GALT6")
example_corr <- cor_tests[region == "promoter" & gene %in% example_genes]
if (nrow(example_corr) > 0) {
  example_corr <- example_corr[order(fdr, -abs(spearman_rho))]
  plot_genes <- head(unique(example_corr$gene[is.finite(example_corr$spearman_rho)]), 8)
  sc <- me[region == "promoter" & gene %in% plot_genes]
  if (nrow(sc) > 0 && length(plot_genes) > 0) {
    pD <- ggplot2::ggplot(sc, ggplot2::aes(x = methylation_beta, y = expr_residual)) +
      ggplot2::geom_point(alpha = 0.75, size = 1.6) +
      ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.4) +
      ggplot2::facet_wrap(~gene, scales = "free", ncol = 4) +
      ggplot2::labs(
        title = "Promoter methylation versus glycogene-expression residuals",
        subtitle = "Selected core glycome-related genes in TCGA-LAML",
        x = "Promoter methylation beta", y = "Expression residual"
      ) +
      ggplot2::theme_bw(base_size = 8)
    save_plot(pD, file.path(fig_root, "Fig26D_promoter_methylation_expression_scatter_examples_TCGA"), width = 11, height = 7)
  }
}

# Figure 26E: integrated support tile.
support_plot <- support[
  region == "promoter" & genomic_group %in% plot_groups & regulatory_support_tier != "No clear methylation support"
]
if (nrow(support_plot) > 0) {
  support_plot <- support_plot[order(regulatory_support_tier, genomic_group, gene)]
  support_plot[, gene_group := paste(gene, genomic_group, sep = " | ")]
  support_plot <- head(support_plot, 80)
  support_plot[, regulatory_support_tier := factor(regulatory_support_tier, levels = c(
    "Tier 1: subtype expression + promoter methylation + inverse correlation",
    "Tier 2: subtype expression + promoter methylation",
    "Tier 3: subtype expression + inverse promoter correlation",
    "Tier 4: methylation support only/exploratory"
  ))]
  pE <- ggplot2::ggplot(support_plot, ggplot2::aes(x = genomic_group, y = gene, fill = regulatory_support_tier)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.25) +
    ggplot2::facet_wrap(~axis_label, scales = "free_y", ncol = 2) +
    ggplot2::labs(
      title = "Integrated methylation-expression support for subtype-associated core glycogenes",
      subtitle = "Promoter-focused support tiers; exploratory screen for regulatory candidates",
      x = "Genomic group", y = "Core glycogene", fill = "Support tier"
    ) +
    ggplot2::theme_bw(base_size = 8) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "bottom")
  save_plot(pE, file.path(fig_root, "Fig26E_integrated_methylation_expression_support_tile_TCGA"), width = 12, height = 8)
}

# ------------------------- manifest and summary -------------------------------
manifest <- data.table::data.table(
  output_type = c(rep("table", 12), rep("figure", 5)),
  file = c(
    file.path(tab_root, "Core_glycome_axis_gene_definitions.tsv"),
    file.path(tab_root, "TCGA_LAML_labels_used_for_methylation_tests.tsv"),
    file.path(tab_root, "TCGA_LAML_core_glycome_probe_gene_map.tsv"),
    file.path(tab_root, "TCGA_LAML_core_gene_expression_residuals.tsv"),
    file.path(tab_root, "TCGA_LAML_core_glycome_methylation_by_gene_region_sample.tsv"),
    file.path(tab_root, "TCGA_LAML_core_glycome_methylation_by_gene_region_patient.tsv"),
    file.path(tab_root, "TCGA_LAML_methylation_subtype_tests_core_glycogenes.tsv"),
    file.path(tab_root, "TCGA_LAML_expression_residual_subtype_tests_core_glycogenes.tsv"),
    file.path(tab_root, "TCGA_LAML_methylation_expression_merged_core_glycogenes.tsv"),
    file.path(tab_root, "TCGA_LAML_methylation_expression_correlations_core_glycogenes.tsv"),
    file.path(tab_root, "TCGA_LAML_methylation_expression_epigenetic_support.tsv"),
    file.path(tab_root, "TCGA_LAML_axis_methylation_subtype_tests.tsv"),
    file.path(fig_root, "Fig26A_axis_promoter_methylation_heatmap_TCGA.pdf/png"),
    file.path(fig_root, "Fig26B_axis_expression_residual_heatmap_TCGA.pdf/png"),
    file.path(fig_root, "Fig26C_core_gene_promoter_methylation_heatmap_TCGA.pdf/png"),
    file.path(fig_root, "Fig26D_promoter_methylation_expression_scatter_examples_TCGA.pdf/png"),
    file.path(fig_root, "Fig26E_integrated_methylation_expression_support_tile_TCGA.pdf/png")
  ),
  description = c(
    "Core glycome axis gene definitions used for methylation analysis.",
    "TCGA-LAML binary labels used for subtype tests.",
    "Methylation probe-to-core-glycogene map with promoter/gene-body labels.",
    "TCGA-LAML normal-referenced expression residuals for core glycome genes.",
    "Sample-level methylation beta summaries by gene and region.",
    "Patient-level methylation beta summaries by gene and region.",
    "Subtype-associated methylation tests for core glycome genes.",
    "Subtype-associated expression residual tests for core glycome genes.",
    "Merged patient-level methylation-expression table.",
    "Methylation-expression Spearman correlations by gene and region.",
    "Integrated methylation-expression regulatory-support table.",
    "Subtype-associated axis-level methylation tests.",
    "Axis-level promoter methylation heatmap.",
    "Axis-level expression residual heatmap.",
    "Core glycogene promoter methylation heatmap.",
    "Promoter methylation-expression scatter examples.",
    "Integrated support tile plot for regulatory candidates."
  )
)
safe_fwrite(manifest, file.path(out_root, "script26_output_manifest.tsv"))

summary_txt <- c(
  "Script 26 completed.",
  paste0("Methylation source: ", meth$source),
  paste0("Core genes requested: ", length(core_genes)),
  paste0("Core genes with methylation probes: ", uniqueN(meth_pat$gene)),
  paste0("Core genes with expression residuals: ", uniqueN(expr_pat$gene)),
  paste0("Integrated methylation-expression rows: ", nrow(support)),
  "Primary interpretation: use this as targeted regulatory support, not causal proof.",
  "Prioritize Tier 1/Tier 2 rows in TCGA_LAML_methylation_expression_epigenetic_support.tsv."
)
writeLines(summary_txt, file.path(out_root, "SCRIPT26_RUN_SUMMARY.txt"))

message_ts("Done. Output root: ", out_root)
message_ts("Review the integrated support table: ", file.path(tab_root, "TCGA_LAML_methylation_expression_epigenetic_support.tsv"))
}))

# ============================================================================
# Stage 27_echroma: Add eCHROMA chromatin annotations
# Original component: 27_eCHROMA_core_glycome_chromatin_screen.R
# ============================================================================
.aml_stage("27_echroma", "Add eCHROMA chromatin annotations", local({
# 27_eCHROMA_core_glycome_chromatin_screen.R
# Targeted screen of eCHROMA AML chromatin supplementary tables for core glycome-related genes.
# Input: Nature eCHROMA supplementary workbook 41586_2026_10703_MOESM3_ESM.xlsx
# Output: results/eCHROMA_glycome_chromatin/

suppressPackageStartupMessages({
  if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
  if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
  library(readxl)
  library(data.table)
})

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")

find_input <- function() {
  candidates <- c(
    "data/external/eCHROMA/41586_2026_10703_MOESM3_ESM.xlsx",
    "data/eCHROMA/41586_2026_10703_MOESM3_ESM.xlsx",
    "41586_2026_10703_MOESM3_ESM.xlsx",
    file.path("data", "41586_2026_10703_MOESM3_ESM.xlsx")
  )
  hit <- candidates[file.exists(candidates)][1]
  if (is.na(hit)) stop("Could not find 41586_2026_10703_MOESM3_ESM.xlsx. Put it in project root or data/external/eCHROMA/.")
  hit
}

input_xlsx <- find_input()
out_root <- file.path("results", "eCHROMA_glycome_chromatin")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# Literature-guided core glycome axes used in the manuscript.
axis_list <- list(
  ST3GAL4_SIGLEC9_N_SIALOGLYCAN_AXIS = c("ST3GAL4","ST3GAL3","ST6GAL1","SLC35A1","CMAS","GNE","NANS","NANP","MGAT1","MGAT5","B4GALT1"),
  CD43_SIALOMUCIN_BARRIER_AXIS = c("SPN","GALNT1","GALNT2","GALNT3","GALNT6","GALNT10","GALNT12","GALNT14","GALNT18","C1GALT1","C1GALT1C1","GCNT1","GCNT2","B3GNT3","B3GNT6","ST3GAL1","ST3GAL2","ST3GAL3","ST3GAL4","ST6GALNAC1","ST6GALNAC2","ST6GALNAC4","CMAS","GNE","NANS","NANP","SLC35A1","MUC1","SELPLG","CD44"),
  SLEX_E_SELECTIN_FUCOSYLATION_AXIS = c("FUT4","FUT7","FUT8","FUT9","SLC35C1","GCNT1","B3GNT3","B3GNT5","B4GALT1","SELPLG","SPN","CD44","ST3GAL4","ST3GAL5"),
  FLT3_KIT_N_GLYCAN_MATURATION_AXIS = c("MGAT1","MGAT2","MGAT3","MGAT5","MAN1A1","MAN1A2","MAN2A1","MAN2A2","RPN1","RPN2","STT3A","STT3B","DAD1","ALG1","ALG2","ALG3","ALG5","ALG6","ALG8","ALG9","ALG10","ALG11","ALG12","DPAGT1","DOLK","FUT8"),
  GAG_HYALURONAN_ECM_NICHE_AXIS = c("HAS1","HAS2","HAS3","HYAL1","HYAL2","CD44","EXT1","EXT2","EXTL2","EXTL3","HS2ST1","HS3ST1","HS3ST3A1","NDST1","NDST2","NDST3","CHST11","CHST12","CHST15","DSE","DSEL","XYLT1","XYLT2","CHPF","CHPF2","B3GAT3","B4GALT7"),
  GSL_GANGLIOSIDE_DIFFERENTIATION_AXIS = c("UGCG","ST3GAL2","ST3GAL5","ST8SIA1","ST8SIA4","B4GALNT1","B4GALT5","B4GALT6","A4GALT","B3GNT5","B3GALT4","GALC","GLA"),
  O_GLCNAC_HEXOSAMINE_CHROMATIN_AXIS = c("OGT","OGA","MGEA5","GFPT1","GFPT2","GNPNAT1","PGM3","UAP1","UAP1L1","NAGK")
)
core_genes <- sort(unique(unlist(axis_list)))
gene_axes <- rbindlist(lapply(names(axis_list), function(ax) data.table(Axis = ax, Gene = axis_list[[ax]])))
gene_axes <- gene_axes[, .(Axes = paste(unique(Axis), collapse = ";")), by = Gene]
fwrite(gene_axes, file.path(out_root, "core_glycome_gene_axis_membership.tsv"), sep = "\t")

read_sheet_raw <- function(sheet) {
  as.data.table(readxl::read_excel(input_xlsx, sheet = sheet, col_names = FALSE, guess_max = 5000))
}

# ST6: super-enhancer list.
log_msg("Reading ST6 super-enhancer list.")
st6_raw <- read_sheet_raw("ST6")
st6_header <- as.character(unlist(st6_raw[3, ]))
st6_header[is.na(st6_header)] <- ""
keep <- which(st6_header != "")
st6 <- st6_raw[4:.N, ..keep]
setnames(st6, st6_header[keep])
st6[, Gene_norm := toupper(trimws(as.character(Gene)))]
subgroup_cols <- intersect(LETTERS[1:16], names(st6))
st6_hits <- st6[Gene_norm %in% core_genes]
st6_hits[, Present_subgroups := apply(.SD, 1, function(x) paste(subgroup_cols[as.character(x) == "1"], collapse = ";")), .SDcols = subgroup_cols]
st6_hits[, N_subgroups := lengths(strsplit(Present_subgroups, ";", fixed = TRUE))]
st6_hits[Present_subgroups == "", N_subgroups := 0L]
st6_hits <- merge(st6_hits, gene_axes, by.x = "Gene_norm", by.y = "Gene", all.x = TRUE)
fwrite(st6_hits, file.path(out_root, "eCHROMA_ST6_superenhancer_core_glycome_hits.tsv"), sep = "\t")

# ST8: differentially expressed genes per ATAC subgroup.
log_msg("Reading ST8 differentially expressed genes.")
st8_raw <- read_sheet_raw("ST8")
st8_header <- as.character(unlist(st8_raw[3, ])); st8_header[is.na(st8_header)] <- ""
st8_rows <- st8_raw[4:.N]
deg_list <- list()
for (j in seq_along(st8_header)) {
  m <- regexec("^([A-P]) Gene$", st8_header[j])
  hit <- regmatches(st8_header[j], m)[[1]]
  if (length(hit) == 2) {
    sg <- hit[2]
    tmp <- data.table(
      Gene = toupper(trimws(as.character(st8_rows[[j]]))),
      ATAC_subgroup = sg,
      Rank = st8_rows[[1]],
      logFC = suppressWarnings(as.numeric(st8_rows[[j + 1]])),
      FDR = suppressWarnings(as.numeric(st8_rows[[j + 2]]))
    )
    deg_list[[length(deg_list) + 1]] <- tmp[Gene %in% core_genes]
  }
}
st8_hits <- rbindlist(deg_list, fill = TRUE)
st8_hits <- merge(st8_hits, gene_axes, by = "Gene", all.x = TRUE)
fwrite(st8_hits, file.path(out_root, "eCHROMA_ST8_DEG_core_glycome_hits.tsv"), sep = "\t")

# ST9: differentially accessible regions per ATAC subgroup.
log_msg("Reading ST9 differentially accessible chromatin regions.")
st9_raw <- read_sheet_raw("ST9")
st9_header <- as.character(unlist(st9_raw[3, ])); st9_header[is.na(st9_header)] <- ""
st9_rows <- st9_raw[4:.N]
dar_list <- list()
for (j in seq_along(st9_header)) {
  m <- regexec("^([A-P]) Region$", st9_header[j])
  hit <- regmatches(st9_header[j], m)[[1]]
  if (length(hit) == 2) {
    sg <- hit[2]
    tmp <- data.table(
      Gene = toupper(trimws(as.character(st9_rows[[j + 1]]))),
      ATAC_subgroup = sg,
      Rank = st9_rows[[1]],
      Region = as.character(st9_rows[[j]]),
      Annotation = as.character(st9_rows[[j + 2]]),
      logFC = suppressWarnings(as.numeric(st9_rows[[j + 3]])),
      FDR = suppressWarnings(as.numeric(st9_rows[[j + 4]]))
    )
    dar_list[[length(dar_list) + 1]] <- tmp[Gene %in% core_genes]
  }
}
st9_hits <- rbindlist(dar_list, fill = TRUE)
st9_hits <- merge(st9_hits, gene_axes, by = "Gene", all.x = TRUE)
fwrite(st9_hits, file.path(out_root, "eCHROMA_ST9_DAR_core_glycome_hits.tsv"), sep = "\t")

# ST3: ATAC subgroup sample summary.
log_msg("Reading ST3 sample summary.")
st3_raw <- read_sheet_raw("ST3")
st3_header <- as.character(unlist(st3_raw[3, ])); st3_header[is.na(st3_header)] <- ""
st3 <- st3_raw[4:.N]
setnames(st3, make.unique(st3_header))
st3 <- st3[!is.na(ID) & ID != ""]
st3[, ChIP_H3K27ac := as.integer(as.character(ChIP_H3K27ac))]
st3_summary <- st3[, .(
  n_total_samples = .N,
  n_H3K27ac_ChIP = sum(ChIP_H3K27ac == 1, na.rm = TRUE),
  top_WHO_labels = paste(names(sort(table(WHO), decreasing = TRUE))[1:min(5, length(table(WHO)))], collapse = ";")
), by = .(ATAC_subgroup = `ATAC subgroup`)]
fwrite(st3_summary, file.path(out_root, "eCHROMA_ST3_ATAC_subgroup_sample_summary.tsv"), sep = "\t")

# Gene-level summary.
se_genes <- unique(st6_hits$Gene_norm)
deg_genes <- unique(st8_hits$Gene)
dar_genes <- unique(st9_hits$Gene)
gene_summary <- data.table(Gene = sort(unique(c(se_genes, deg_genes, dar_genes))))
gene_summary <- merge(gene_summary, gene_axes, by = "Gene", all.x = TRUE)
gene_summary[, Superenhancer_hit := Gene %in% se_genes]
gene_summary[, SE_category := sapply(Gene, function(g) paste(unique(st6_hits[Gene_norm == g, Category]), collapse = ";"))]
gene_summary[, SE_subgroups := sapply(Gene, function(g) paste(unique(unlist(strsplit(st6_hits[Gene_norm == g, Present_subgroups], ";", fixed = TRUE))), collapse = ";"))]
gene_summary[, N_DEG_hits := sapply(Gene, function(g) nrow(st8_hits[Gene == g]))]
gene_summary[, DEG_subgroups := sapply(Gene, function(g) paste(sort(unique(st8_hits[Gene == g, ATAC_subgroup])), collapse = ";"))]
gene_summary[, N_DAR_hits := sapply(Gene, function(g) nrow(st9_hits[Gene == g]))]
gene_summary[, DAR_subgroups := sapply(Gene, function(g) paste(sort(unique(st9_hits[Gene == g, ATAC_subgroup])), collapse = ";"))]
fwrite(gene_summary, file.path(out_root, "eCHROMA_core_glycome_gene_summary.tsv"), sep = "\t")

# Axis-level summary.
axis_summary <- rbindlist(lapply(names(axis_list), function(ax) {
  genes <- axis_list[[ax]]
  data.table(
    Axis = ax,
    N_genes_in_axis = length(genes),
    N_with_superenhancer = sum(genes %in% se_genes),
    SE_genes = paste(genes[genes %in% se_genes], collapse = ";"),
    N_with_DEG_hit = sum(genes %in% deg_genes),
    DEG_genes = paste(genes[genes %in% deg_genes], collapse = ";"),
    N_with_DAR_hit = sum(genes %in% dar_genes),
    DAR_genes = paste(genes[genes %in% dar_genes], collapse = ";")
  )
}))
fwrite(axis_summary, file.path(out_root, "eCHROMA_core_glycome_axis_summary.tsv"), sep = "\t")

writeLines(c(
  "# eCHROMA core glycome chromatin screen",
  "",
  paste0("Input workbook: ", input_xlsx),
  "Parsed ST6 super-enhancers, ST8 differentially expressed genes, ST9 differentially accessible regions, and ST3 sample summary.",
  "This is a targeted annotation layer for core glycome-related genes, not a full chromatin reanalysis.",
  "",
  "Main output files:",
  "- eCHROMA_core_glycome_axis_summary.tsv",
  "- eCHROMA_core_glycome_gene_summary.tsv",
  "- eCHROMA_ST6_superenhancer_core_glycome_hits.tsv",
  "- eCHROMA_ST8_DEG_core_glycome_hits.tsv",
  "- eCHROMA_ST9_DAR_core_glycome_hits.tsv",
  "- eCHROMA_ST3_ATAC_subgroup_sample_summary.tsv"
), file.path(out_root, "README_eCHROMA_core_glycome_screen.md"))

log_msg("Done. Output root:", out_root)
log_msg("Super-enhancer core glycome genes:", paste(se_genes, collapse = ", "))
}))

# ============================================================================
# Stage 28a_cptac_files: Acquire CPTAC-AML files
# Original component: 28A_auto_download_CPTAC_AML_PDC_files.R
# ============================================================================
.aml_stage("28a_cptac_files", "Acquire CPTAC-AML files", local({
# 28A_auto_download_CPTAC_AML_PDC_files.R
#
# Purpose:
#   Automatically query NCI Proteomic Data Commons (PDC) for CPTAC-AML
#   glycoproteome/metabolome/lipidome studies and download candidate
#   processed/supplementary files needed for GlycoBM script 28.
#
# Studies queried:
#   PDC000560 — CPTAC AML Study - Glycoproteome
#   PDC000561 — CPTAC AML Study - Metabolome
#   PDC000562 — CPTAC AML Study - Lipidome
#
# Output:
#   data/external/CPTAC_AML/pdc_downloads/
#   data/external/CPTAC_AML/pdc_file_manifests/
#
# Notes:
#   - This script intentionally avoids downloading obvious raw mass-spectrometry files.
#   - It first writes complete and filtered manifests.
#   - It downloads only files that look like processed abundance, annotation,
#     metadata, mapping, supplementary, or harmonized matrix files.
#   - PDC signed URLs can expire; if a download fails, rerun the script.
#
# Version: v1, 2026-08-23

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
  if (!requireNamespace("httr", quietly = TRUE)) install.packages("httr")
  if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
  library(data.table)
  library(httr)
  library(jsonlite)
})

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")

# -------------------------------------------------------------------------
# User configuration
# -------------------------------------------------------------------------

PDC_ENDPOINT <- "https://pdc.cancer.gov/graphql"

STUDIES <- data.table(
  pdc_study_id = c("PDC000560", "PDC000561", "PDC000562"),
  study_short  = c("glycoproteome", "metabolome", "lipidome")
)

OUT_ROOT <- Sys.getenv("CPTAC_AML_INPUT_ROOT", "data/external/CPTAC_AML")
MANIFEST_DIR <- file.path(OUT_ROOT, "pdc_file_manifests")
DOWNLOAD_DIR <- file.path(OUT_ROOT, "pdc_downloads")

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(MANIFEST_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DOWNLOAD_DIR, recursive = TRUE, showWarnings = FALSE)

# Default TRUE because the script is specifically for downloading.
DOWNLOAD_NOW <- toupper(Sys.getenv("PDC_DOWNLOAD_NOW", "TRUE")) %in% c("TRUE", "1", "YES", "Y")

# Conservative size limit for automatic download.
# Raw files can be enormous; processed/supplemental matrix files are usually much smaller.
MAX_FILE_SIZE_GB <- as.numeric(Sys.getenv("PDC_MAX_FILE_SIZE_GB", "2"))
if (!is.finite(MAX_FILE_SIZE_GB) || MAX_FILE_SIZE_GB <= 0) MAX_FILE_SIZE_GB <- 2

QUERY_LIMIT <- as.integer(Sys.getenv("PDC_QUERY_LIMIT", "500"))
if (!is.finite(QUERY_LIMIT) || QUERY_LIMIT < 10) QUERY_LIMIT <- 500

# Set TRUE if you deliberately want the script to download raw mzML/vendor files.
ALLOW_RAW_DOWNLOAD <- toupper(Sys.getenv("PDC_ALLOW_RAW_DOWNLOAD", "FALSE")) %in% c("TRUE", "1", "YES", "Y")

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

sanitize_filename <- function(x) {
  x <- gsub("[/\\\\:*?\"<>|]+", "_", x)
  x <- gsub("\\s+", "_", x)
  x
}

as_bytes <- function(x) {
  x <- as.character(x)
  x <- gsub(",", "", x)
  out <- suppressWarnings(as.numeric(x))
  out
}

query_pdc_files <- function(pdc_study_id, limit = QUERY_LIMIT) {
  msg("Querying PDC filesPerStudy for", pdc_study_id)

  gql <- '
  query($pdc_study_id: String!, $offset: Int!, $limit: Int!) {
    filesPerStudy(pdc_study_id: $pdc_study_id, offset: $offset, limit: $limit) {
      study_id
      pdc_study_id
      study_submitter_id
      study_name
      file_id
      file_name
      file_submitter_id
      file_type
      md5sum
      file_location
      file_size
      data_category
      file_format
      signedUrl { url }
    }
  }'

  offset <- 0L
  chunks <- list()

  repeat {
    body <- list(
      query = gql,
      variables = list(
        pdc_study_id = pdc_study_id,
        offset = offset,
        limit = limit
      )
    )

    resp <- httr::POST(
      PDC_ENDPOINT,
      body = body,
      encode = "json",
      httr::timeout(120),
      httr::user_agent("GlycoBM-CPTAC-AML-PDC-downloader/1.0")
    )

    if (httr::http_error(resp)) {
      stop("PDC GraphQL HTTP error for ", pdc_study_id, ": ", httr::status_code(resp), "\n",
           httr::content(resp, as = "text", encoding = "UTF-8"))
    }

    txt <- httr::content(resp, as = "text", encoding = "UTF-8")
    js <- jsonlite::fromJSON(txt, flatten = TRUE)

    if (!is.null(js$errors)) {
      stop("PDC GraphQL returned errors for ", pdc_study_id, ":\n", paste(capture.output(str(js$errors)), collapse = "\n"))
    }

    dat <- js$data$filesPerStudy
    if (is.null(dat) || !nrow(as.data.frame(dat))) break

    dt <- as.data.table(dat)

    # signedUrl may be flattened as signedUrl.url or a nested data.frame/list.
    if (!"signedUrl.url" %in% names(dt)) {
      if ("signedUrl" %in% names(dt)) {
        dt[, signedUrl.url := vapply(signedUrl, function(z) {
          if (is.null(z)) return(NA_character_)
          if (is.data.frame(z) && "url" %in% names(z) && nrow(z) > 0) return(as.character(z$url[1]))
          if (is.list(z) && !is.null(z$url)) return(as.character(z$url[1]))
          NA_character_
        }, character(1))]
      } else {
        dt[, signedUrl.url := NA_character_]
      }
    }

    chunks[[length(chunks) + 1]] <- dt
    msg("  Retrieved", nrow(dt), "records at offset", offset)

    if (nrow(dt) < limit) break
    offset <- offset + limit
  }

  out <- rbindlist(chunks, use.names = TRUE, fill = TRUE)
  if (!nrow(out)) {
    warning("No file records returned for ", pdc_study_id)
  }
  out[]
}

flag_candidate_files <- function(files) {
  if (!nrow(files)) return(files)

  files[, file_size_bytes := as_bytes(file_size)]
  files[, file_size_gb := file_size_bytes / 1024^3]

  text <- tolower(paste(
    files$file_name,
    files$file_type,
    files$file_format,
    files$data_category,
    files$file_submitter_id,
    sep = " "
  ))

  raw_pattern <- paste(
    "\\.raw$",
    "\\.raw\\.",
    "\\.mzml$",
    "\\.mzml\\.gz$",
    "\\.mzxml$",
    "\\.mzxml\\.gz$",
    "\\.wiff$",
    "\\.d$",
    "raw mass spectra",
    "open standard",
    "vendor",
    sep = "|"
  )

  processed_pattern <- paste(
    "processed",
    "supplement",
    "abundance",
    "quant",
    "quantification",
    "normalized",
    "matrix",
    "ratio",
    "metadata",
    "meta",
    "annotation",
    "sample",
    "aliquot",
    "biospecimen",
    "clinical",
    "mapping",
    "harmonized",
    "metabol",
    "lipid",
    "glyco",
    "xlsx",
    "xls",
    "csv",
    "tsv",
    "txt",
    sep = "|"
  )

  files[, is_obvious_raw := grepl(raw_pattern, text, ignore.case = TRUE)]
  files[, has_processed_keyword := grepl(processed_pattern, text, ignore.case = TRUE)]
  files[, has_download_url := !is.na(signedUrl.url) & nzchar(signedUrl.url)]
  files[, under_size_limit := is.na(file_size_gb) | file_size_gb <= MAX_FILE_SIZE_GB]

  if (ALLOW_RAW_DOWNLOAD) {
    files[, download_candidate := has_download_url & under_size_limit]
  } else {
    files[, download_candidate := has_download_url & under_size_limit & has_processed_keyword & !is_obvious_raw]
  }

  files[]
}

download_one <- function(url, dest, retries = 3L) {
  if (file.exists(dest) && file.info(dest)$size > 0) {
    msg("  Exists, skipping:", dest)
    return(TRUE)
  }

  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)

  for (attempt in seq_len(retries)) {
    msg("  Download attempt", attempt, ":", basename(dest))
    ok <- tryCatch({
      utils::download.file(url, destfile = dest, mode = "wb", quiet = FALSE, method = "libcurl")
      file.exists(dest) && file.info(dest)$size > 0
    }, error = function(e) {
      msg("  Download failed:", conditionMessage(e))
      FALSE
    })

    if (isTRUE(ok)) return(TRUE)
    if (file.exists(dest)) unlink(dest)
    Sys.sleep(2 * attempt)
  }
  FALSE
}

# -------------------------------------------------------------------------
# Query all studies
# -------------------------------------------------------------------------

all_files <- list()
for (sid in STUDIES$pdc_study_id) {
  dt <- query_pdc_files(sid)
  if (nrow(dt)) {
    dt <- merge(dt, STUDIES, by = "pdc_study_id", all.x = TRUE)
    all_files[[sid]] <- dt
  }
}

files <- rbindlist(all_files, use.names = TRUE, fill = TRUE)
if (!nrow(files)) stop("No PDC files were retrieved. Check internet connection or PDC API availability.")

files <- flag_candidate_files(files)

# Manifests
complete_manifest <- file.path(MANIFEST_DIR, "PDC000560_561_562_complete_file_manifest.tsv")
candidate_manifest <- file.path(MANIFEST_DIR, "PDC000560_561_562_candidate_processed_file_manifest.tsv")

fwrite(files[order(pdc_study_id, data_category, file_type, file_name)], complete_manifest, sep = "\t")
fwrite(files[download_candidate == TRUE][order(pdc_study_id, data_category, file_type, file_name)], candidate_manifest, sep = "\t")

msg("Complete manifest written:", complete_manifest)
msg("Candidate processed-file manifest written:", candidate_manifest)

summary_dt <- files[, .(
  n_files = .N,
  n_with_url = sum(has_download_url, na.rm = TRUE),
  n_candidates = sum(download_candidate, na.rm = TRUE),
  total_size_gb_all = round(sum(file_size_gb, na.rm = TRUE), 3),
  total_size_gb_candidates = round(sum(file_size_gb[download_candidate == TRUE], na.rm = TRUE), 3)
), by = .(pdc_study_id, study_short, data_category, file_type, file_format)]

summary_file <- file.path(MANIFEST_DIR, "PDC000560_561_562_file_summary.tsv")
fwrite(summary_dt[order(pdc_study_id, data_category, file_type, file_format)], summary_file, sep = "\t")

msg("Summary written:", summary_file)

# Print candidates to console
cands <- files[download_candidate == TRUE]
msg("Candidate files selected for automatic download:", nrow(cands))
if (nrow(cands)) {
  print(cands[, .(pdc_study_id, study_short, data_category, file_type, file_format, file_size_gb = round(file_size_gb, 4), file_name)])
} else {
  msg("No candidate processed/supplementary files identified under the current rules.")
  msg("Inspect the complete manifest and, if needed, adjust PDC_MAX_FILE_SIZE_GB or PDC_ALLOW_RAW_DOWNLOAD.")
}

# -------------------------------------------------------------------------
# Download candidates
# -------------------------------------------------------------------------

if (DOWNLOAD_NOW && nrow(cands)) {
  msg("Downloading selected candidate files to:", DOWNLOAD_DIR)

  cands[, local_dir := file.path(DOWNLOAD_DIR, pdc_study_id, study_short)]
  cands[, local_file := file.path(local_dir, sanitize_filename(file_name))]

  cands[, download_success := FALSE]

  for (i in seq_len(nrow(cands))) {
    cands[i, download_success := download_one(signedUrl.url, local_file)]
  }

  download_report <- file.path(MANIFEST_DIR, "PDC000560_561_562_download_report.tsv")
  fwrite(cands, download_report, sep = "\t")
  msg("Download report written:", download_report)
} else if (!DOWNLOAD_NOW) {
  msg("PDC_DOWNLOAD_NOW is FALSE; only manifests were generated.")
}

# -------------------------------------------------------------------------
# Quick post-download scan for tabular files that could feed script 28
# -------------------------------------------------------------------------

downloaded <- list.files(DOWNLOAD_DIR, recursive = TRUE, full.names = TRUE)
if (length(downloaded)) {
  tabular <- downloaded[grepl("\\.(tsv|txt|csv|xlsx|xls)(\\.gz)?$", downloaded, ignore.case = TRUE)]
  tabscan <- data.table(
    path = tabular,
    file = basename(tabular),
    size_mb = round(file.info(tabular)$size / 1024^2, 3)
  )
  tabscan[, likely_matrix_or_metadata := grepl(
    "abundance|quant|matrix|normalized|metabol|lipid|glyco|sample|aliquot|metadata|clinical|mapping|annotation",
    tolower(file)
  )]
  scan_file <- file.path(MANIFEST_DIR, "downloaded_tabular_file_scan.tsv")
  fwrite(tabscan[order(-likely_matrix_or_metadata, file)], scan_file, sep = "\t")
  msg("Downloaded tabular file scan written:", scan_file)
}

readme <- c(
  "PDC automatic download results",
  "",
  "Studies queried:",
  "  PDC000560 — CPTAC AML Study - Glycoproteome",
  "  PDC000561 — CPTAC AML Study - Metabolome",
  "  PDC000562 — CPTAC AML Study - Lipidome",
  "",
  "Important files:",
  paste0("  ", complete_manifest),
  paste0("  ", candidate_manifest),
  paste0("  ", summary_file),
  "",
  "Downloaded files, if any:",
  paste0("  ", DOWNLOAD_DIR),
  "",
  "Next step:",
  "  Inspect pdc_file_manifests/downloaded_tabular_file_scan.tsv.",
  "  If true metabolome/lipidome abundance matrices were downloaded, copy/rename them to:",
  "    data/external/CPTAC_AML/metabolome_matrix.tsv",
  "    data/external/CPTAC_AML/lipidome_matrix.tsv",
  "    data/external/CPTAC_AML/metadata.tsv",
  "  Then rerun:",
  "    source('scripts/28_cptac_aml_metabolome_glycome_precursor_axis.R')",
  "",
  "If no processed files were detected:",
  "  PDC may expose only raw or non-matrix files for the study through the API.",
  "  Use the complete manifest to locate the relevant files manually, or download via the PDC client."
)
writeLines(readme, file.path(OUT_ROOT, "README_PDC_auto_download_results.txt"))

msg("Done.")
}))

# ============================================================================
# Stage 28c_cptac_metadata: Acquire CPTAC-AML metadata
# Original component: 28C_auto_download_CPTAC_AML_metadata.R
# ============================================================================
.aml_stage("28c_cptac_metadata", "Acquire CPTAC-AML metadata", local({

# 28C_auto_download_CPTAC_AML_metadata.R
#
# Purpose:
#   Download and assemble CPTAC-AML project metadata needed for the optional
#   metabolome/lipidome glycome substrate-potential layer.
#
# What it does:
#   1. Reads local CPTAC-AML metabolome/lipidome matrices, if present.
#   2. Queries PDC GraphQL for biospecimen metadata from:
#        PDC000560 — Glycoproteome
#        PDC000561 — Metabolome
#        PDC000562 — Lipidome
#   3. Queries the GDC REST API for CPTAC-3 case/clinical/biospecimen metadata.
#   4. Attempts to map local metabolome/lipidome sample columns to PDC/GDC
#      case/sample/aliquot identifiers.
#   5. Writes a script-28-compatible metadata file.
#
# Important:
#   PDC/GDC case and biospecimen metadata usually provide sample/case mapping
#   and clinical annotations. They may NOT contain mutation/fusion labels.
#   If mut_NPM1, mut_FLT3, fusion_CBFB_MYH11, etc. are absent, subtype testing
#   in script 28 cannot be performed until a molecular annotation table is added.
#
# Output:
#   data/external/CPTAC_AML/metadata_downloads/
#   data/external/CPTAC_AML/metadata.tsv
#
# Version: v1, 2026-08-23

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
  if (!requireNamespace("httr", quietly = TRUE)) install.packages("httr")
  if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
  library(data.table)
  library(httr)
  library(jsonlite)
})

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")

# -------------------------------------------------------------------------
# User configuration
# -------------------------------------------------------------------------

INPUT_ROOT <- Sys.getenv("CPTAC_AML_INPUT_ROOT", "data/external/CPTAC_AML")

METABOLOME_FILE <- Sys.getenv(
  "CPTAC_AML_METABOLOME_FILE",
  file.path(INPUT_ROOT, "metabolome_matrix.tsv")
)

LIPIDOME_FILE <- Sys.getenv(
  "CPTAC_AML_LIPIDOME_FILE",
  file.path(INPUT_ROOT, "lipidome_matrix.tsv")
)

OUT_DIR <- file.path(INPUT_ROOT, "metadata_downloads")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PDC_ENDPOINT <- "https://pdc.cancer.gov/graphql"
GDC_CASES_ENDPOINT <- "https://api.gdc.cancer.gov/cases"

PDC_STUDIES <- data.table(
  pdc_study_id = c("PDC000560", "PDC000561", "PDC000562"),
  study_layer = c("glycoproteome", "metabolome", "lipidome")
)

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

clean_id <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "-", x)
  x <- gsub("\\s+", "", x)
  x
}

safe_fread <- function(path) {
  if (!file.exists(path)) return(NULL)
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") return(fread(path))
  fread(path, sep = "\t")
}

guess_matrix_sample_ids <- function(path) {
  dt <- safe_fread(path)
  if (is.null(dt) || !nrow(dt)) return(character(0))
  nms <- names(dt)
  first_col <- nms[1]
  first_vals <- clean_id(dt[[first_col]])
  col_vals <- clean_id(nms[-1])

  # PDC/CPTAC sample IDs frequently start with C3L or C3N.
  row_like <- mean(grepl("^C3[LN][-_.]?", first_vals), na.rm = TRUE)
  col_like <- mean(grepl("^C3[LN][-_.]?", col_vals), na.rm = TRUE)

  if (is.finite(row_like) && row_like > col_like) {
    unique(first_vals[grepl("^C3[LN][-_.]?", first_vals)])
  } else {
    unique(col_vals[grepl("^C3[LN][-_.]?", col_vals)])
  }
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

safe_post_json <- function(url, body, timeout_sec = 120) {
  resp <- httr::POST(
    url,
    body = body,
    encode = "json",
    httr::timeout(timeout_sec),
    httr::user_agent("GlycoBM-CPTAC-AML-metadata-downloader/1.0")
  )
  if (httr::http_error(resp)) {
    stop("HTTP error ", httr::status_code(resp), " from ", url, "\n",
         httr::content(resp, as = "text", encoding = "UTF-8"))
  }
  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  jsonlite::fromJSON(txt, flatten = TRUE)
}

# -------------------------------------------------------------------------
# Local matrix sample IDs
# -------------------------------------------------------------------------

msg("Reading local metabolome/lipidome matrix sample IDs, if available.")

met_ids <- guess_matrix_sample_ids(METABOLOME_FILE)
lip_ids <- guess_matrix_sample_ids(LIPIDOME_FILE)
all_local_ids <- sort(unique(c(met_ids, lip_ids)))

local_samples <- data.table(
  sample_id = all_local_ids,
  in_metabolome = all_local_ids %in% met_ids,
  in_lipidome = all_local_ids %in% lip_ids
)

fwrite(local_samples, file.path(OUT_DIR, "local_CPTAC_AML_metabolome_lipidome_sample_ids.tsv"), sep = "\t")
msg("Local sample IDs detected:", nrow(local_samples),
    "; metabolome:", length(met_ids), "; lipidome:", length(lip_ids))

# -------------------------------------------------------------------------
# PDC biospecimen metadata
# -------------------------------------------------------------------------

query_pdc_biospecimen <- function(pdc_study_id) {
  msg("Querying PDC biospecimenPerStudy for", pdc_study_id)

  # biospecimenPerStudy is documented in the PDC public API. We keep fields conservative.
  gql <- '
  query($pdc_study_id: String!) {
    biospecimenPerStudy(pdc_study_id: $pdc_study_id, acceptDUA: true) {
      aliquot_id
      sample_id
      case_id
      aliquot_submitter_id
      sample_submitter_id
      case_submitter_id
      aliquot_status
      sample_status
      case_status
      project_name
      sample_type
      disease_type
      primary_site
      pool
      taxon
      externalReferences {
        external_reference_id
        reference_resource_shortname
        reference_resource_name
        reference_entity_location
      }
    }
  }'

  js <- safe_post_json(PDC_ENDPOINT, list(query = gql, variables = list(pdc_study_id = pdc_study_id)))
  if (!is.null(js$errors)) {
    warning("PDC biospecimen query returned errors for ", pdc_study_id, ": ",
            paste(capture.output(str(js$errors)), collapse = "\n"))
    return(data.table())
  }

  dat <- js$data$biospecimenPerStudy
  if (is.null(dat)) return(data.table())
  dt <- as.data.table(dat)

  # Remove nested external references into a compact text field if present.
  if ("externalReferences" %in% names(dt)) {
    dt[, externalReferences_text := vapply(externalReferences, function(x) {
      if (is.null(x)) return(NA_character_)
      paste(capture.output(print(x)), collapse = " ")
    }, character(1))]
    dt[, externalReferences := NULL]
  }

  dt[, pdc_study_id := pdc_study_id]
  dt[]
}

pdc_bios <- rbindlist(lapply(PDC_STUDIES$pdc_study_id, query_pdc_biospecimen), use.names = TRUE, fill = TRUE)
if (nrow(pdc_bios)) {
  pdc_bios <- merge(pdc_bios, PDC_STUDIES, by = "pdc_study_id", all.x = TRUE)
  for (cc in c("aliquot_submitter_id", "sample_submitter_id", "case_submitter_id")) {
    if (cc %in% names(pdc_bios)) pdc_bios[, paste0(cc, "_clean") := clean_id(get(cc))]
  }
}
fwrite(pdc_bios, file.path(OUT_DIR, "PDC000560_561_562_biospecimen_metadata.tsv"), sep = "\t")
msg("PDC biospecimen rows:", nrow(pdc_bios))

# -------------------------------------------------------------------------
# Optional PDC clinical metadata attempts
# -------------------------------------------------------------------------

# PDC clinical endpoint names have changed across documentation versions.
# We try a small set of likely endpoints and keep any successful results.
try_pdc_query <- function(query_name, pdc_study_id) {
  gql <- switch(
    query_name,
    "clinicalPerStudy" = '
      query($pdc_study_id: String!) {
        clinicalPerStudy(pdc_study_id: $pdc_study_id, acceptDUA: true) {
          case_submitter_id
          disease_type
          primary_site
          consent_type
          days_to_birth
          days_to_death
          ethnicity
          gender
          race
          vital_status
          year_of_birth
          year_of_death
        }
      }',
    "clinicalMetadataPerStudy" = '
      query($pdc_study_id: String!) {
        clinicalMetadataPerStudy(pdc_study_id: $pdc_study_id, acceptDUA: true) {
          case_submitter_id
          disease_type
          primary_site
          gender
          race
          ethnicity
          vital_status
        }
      }',
    return(NULL)
  )
  if (is.null(gql)) return(data.table())

  out <- tryCatch({
    js <- safe_post_json(PDC_ENDPOINT, list(query = gql, variables = list(pdc_study_id = pdc_study_id)))
    if (!is.null(js$errors)) return(data.table())
    dat <- js$data[[query_name]]
    if (is.null(dat)) return(data.table())
    dt <- as.data.table(dat)
    dt[, pdc_study_id := pdc_study_id]
    dt[, pdc_clinical_endpoint := query_name]
    dt
  }, error = function(e) data.table())
  out[]
}

pdc_clin <- rbindlist(
  lapply(PDC_STUDIES$pdc_study_id, function(sid) {
    rbindlist(list(
      try_pdc_query("clinicalPerStudy", sid),
      try_pdc_query("clinicalMetadataPerStudy", sid)
    ), use.names = TRUE, fill = TRUE)
  }),
  use.names = TRUE, fill = TRUE
)

if (nrow(pdc_clin)) {
  pdc_clin <- unique(pdc_clin)
  if ("case_submitter_id" %in% names(pdc_clin)) pdc_clin[, case_submitter_id_clean := clean_id(case_submitter_id)]
}
fwrite(pdc_clin, file.path(OUT_DIR, "PDC000560_561_562_clinical_metadata_if_available.tsv"), sep = "\t")
msg("PDC clinical rows from optional endpoints:", nrow(pdc_clin))

# -------------------------------------------------------------------------
# GDC CPTAC-3 cases/clinical/biospecimen metadata
# -------------------------------------------------------------------------

msg("Querying GDC cases endpoint for project CPTAC-3.")

gdc_fields <- paste(c(
  "case_id",
  "submitter_id",
  "project.project_id",
  "project.program.name",
  "primary_site",
  "disease_type",
  "demographic.gender",
  "demographic.race",
  "demographic.ethnicity",
  "demographic.vital_status",
  "demographic.year_of_birth",
  "diagnoses.diagnosis_id",
  "diagnoses.submitter_id",
  "diagnoses.primary_diagnosis",
  "diagnoses.classification_of_tumor",
  "diagnoses.tumor_stage",
  "diagnoses.tumor_grade",
  "diagnoses.days_to_diagnosis",
  "diagnoses.days_to_last_follow_up",
  "diagnoses.days_to_last_known_disease_status",
  "diagnoses.days_to_recurrence",
  "diagnoses.age_at_diagnosis",
  "diagnoses.treatments.treatment_id",
  "diagnoses.treatments.therapeutic_agents",
  "diagnoses.treatments.treatment_type",
  "diagnoses.treatments.treatment_or_therapy",
  "samples.sample_id",
  "samples.submitter_id",
  "samples.sample_type",
  "samples.tissue_type",
  "samples.portions.portion_id",
  "samples.portions.submitter_id",
  "samples.portions.analytes.analyte_id",
  "samples.portions.analytes.submitter_id",
  "samples.portions.analytes.aliquots.aliquot_id",
  "samples.portions.analytes.aliquots.submitter_id"
), collapse = ",")

gdc_filter <- list(
  op = "in",
  content = list(
    field = "project.project_id",
    value = list("CPTAC-3")
  )
)

# pull large enough number; CPTAC-3 case count is not huge.
gdc_body <- list(
  filters = jsonlite::toJSON(gdc_filter, auto_unbox = TRUE),
  fields = gdc_fields,
  format = "JSON",
  size = 5000
)

gdc_js <- tryCatch(
  safe_post_json(GDC_CASES_ENDPOINT, gdc_body, timeout_sec = 180),
  error = function(e) {
    warning("GDC case metadata query failed: ", conditionMessage(e))
    NULL
  }
)

gdc_cases <- data.table()
gdc_sample_map <- data.table()

if (!is.null(gdc_js) && !is.null(gdc_js$data$hits)) {
  hits <- gdc_js$data$hits
  gdc_cases <- as.data.table(hits)
  fwrite(gdc_cases, file.path(OUT_DIR, "GDC_CPTAC3_cases_raw_flattened.tsv"), sep = "\t")

  # Manually extract nested sample/aliquot tree where available.
  raw_hits <- jsonlite::fromJSON(
    httr::content(httr::POST(
      GDC_CASES_ENDPOINT,
      body = gdc_body,
      encode = "form",
      httr::timeout(180),
      httr::user_agent("GlycoBM-CPTAC-AML-metadata-downloader/1.0")
    ), as = "text", encoding = "UTF-8"),
    simplifyVector = FALSE
  )

  rows <- list()
  for (case in raw_hits$data$hits) {
    case_submitter_id <- case$submitter_id %||% NA_character_
    case_id <- case$case_id %||% NA_character_
    disease_type <- case$disease_type %||% NA_character_
    primary_site <- case$primary_site %||% NA_character_
    samples <- case$samples
    if (length(samples)) {
      for (s in samples) {
        sample_submitter_id <- s$submitter_id %||% NA_character_
        sample_id <- s$sample_id %||% NA_character_
        sample_type <- s$sample_type %||% NA_character_
        portions <- s$portions
        if (length(portions)) {
          for (p in portions) {
            analytes <- p$analytes
            if (length(analytes)) {
              for (a in analytes) {
                aliquots <- a$aliquots
                if (length(aliquots)) {
                  for (al in aliquots) {
                    rows[[length(rows) + 1]] <- data.table(
                      case_id = case_id,
                      case_submitter_id = case_submitter_id,
                      sample_id_gdc = sample_id,
                      sample_submitter_id = sample_submitter_id,
                      aliquot_id_gdc = al$aliquot_id %||% NA_character_,
                      aliquot_submitter_id = al$submitter_id %||% NA_character_,
                      sample_type = sample_type,
                      disease_type = disease_type,
                      primary_site = primary_site
                    )
                  }
                } else {
                  rows[[length(rows) + 1]] <- data.table(
                    case_id = case_id,
                    case_submitter_id = case_submitter_id,
                    sample_id_gdc = sample_id,
                    sample_submitter_id = sample_submitter_id,
                    aliquot_id_gdc = NA_character_,
                    aliquot_submitter_id = NA_character_,
                    sample_type = sample_type,
                    disease_type = disease_type,
                    primary_site = primary_site
                  )
                }
              }
            }
          }
        }
      }
    }
  }
  gdc_sample_map <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  if (nrow(gdc_sample_map)) {
    for (cc in c("case_submitter_id", "sample_submitter_id", "aliquot_submitter_id")) {
      gdc_sample_map[, paste0(cc, "_clean") := clean_id(get(cc))]
    }
    fwrite(unique(gdc_sample_map), file.path(OUT_DIR, "GDC_CPTAC3_sample_aliquot_case_map.tsv"), sep = "\t")
  }
}

msg("GDC case rows:", nrow(gdc_cases), "; GDC sample/aliquot map rows:", nrow(gdc_sample_map))

# -------------------------------------------------------------------------
# Build script-28-compatible metadata.tsv
# -------------------------------------------------------------------------

metadata <- copy(local_samples)

# helper joins against multiple possible cleaned IDs
add_mapping <- function(metadata, map, source_label) {
  if (!nrow(metadata) || !nrow(map)) return(metadata)
  out <- copy(metadata)
  out[, sample_id_clean := clean_id(sample_id)]

  keys <- intersect(
    c("aliquot_submitter_id_clean", "sample_submitter_id_clean", "case_submitter_id_clean"),
    names(map)
  )

  joined_all <- list()
  for (k in keys) {
    tmp <- merge(
      out,
      map,
      by.x = "sample_id_clean",
      by.y = k,
      all.x = FALSE,
      allow.cartesian = TRUE
    )
    if (nrow(tmp)) {
      tmp[, matched_by := k]
      tmp[, metadata_source := source_label]
      joined_all[[length(joined_all) + 1]] <- tmp
    }
  }
  joins <- rbindlist(joined_all, use.names = TRUE, fill = TRUE)
  if (!nrow(joins)) return(metadata)

  # one row per local sample, prefer aliquot > sample > case match
  joins[, match_rank := fifelse(matched_by == "aliquot_submitter_id_clean", 1L,
                         fifelse(matched_by == "sample_submitter_id_clean", 2L, 3L))]
  setorder(joins, sample_id, match_rank)
  joins <- joins[, .SD[1], by = sample_id]

  # keep useful columns
  keep <- intersect(
    c("sample_id", "in_metabolome", "in_lipidome",
      "case_submitter_id", "sample_submitter_id", "aliquot_submitter_id",
      "sample_type", "disease_type", "primary_site",
      "pdc_study_id", "study_layer", "metadata_source", "matched_by"),
    names(joins)
  )
  mapped <- joins[, ..keep]

  # avoid name collisions by coalescing
  base_cols <- names(metadata)
  extra_cols <- setdiff(names(mapped), base_cols)
  res <- merge(metadata, mapped[, c("sample_id", extra_cols), with = FALSE], by = "sample_id", all.x = TRUE)
  res[]
}

if (nrow(pdc_bios)) {
  metadata <- add_mapping(metadata, pdc_bios, "PDC_biospecimen")
}
if (nrow(gdc_sample_map)) {
  metadata <- add_mapping(metadata, gdc_sample_map, "GDC_CPTAC3")
}

# Add blank molecular columns expected by script 28 if not present.
expected_flags <- c(
  "mut_NPM1", "mut_FLT3", "mut_DNMT3A", "mut_IDH1", "mut_IDH2",
  "mut_RUNX1", "mut_TP53", "mut_TET2", "mut_ASXL1", "mut_CEBPA",
  "mut_NRAS", "mut_KRAS", "mut_KIT", "mut_WT1",
  "fusion_CBFB_MYH11", "fusion_PML_RARA", "fusion_RUNX1_RUNX1T1",
  "fusion_KMT2A", "fusion_DEK_NUP214", "fusion_MECOM_EVI1"
)

for (ff in expected_flags) {
  if (!ff %in% names(metadata)) metadata[, (ff) := NA_integer_]
}

# Save outputs.
metadata_out <- file.path(INPUT_ROOT, "metadata.tsv")
fwrite(metadata, metadata_out, sep = "\t")
fwrite(metadata, file.path(OUT_DIR, "CPTAC_AML_script28_metadata_assembled.tsv"), sep = "\t")

# Also write an annotation status.
status <- data.table(
  item = c(
    "local_samples",
    "local_metabolome_samples",
    "local_lipidome_samples",
    "pdc_biospecimen_rows",
    "gdc_case_rows",
    "gdc_sample_aliquot_map_rows",
    "metadata_rows",
    "molecular_flags_present_nonmissing"
  ),
  value = c(
    nrow(local_samples),
    length(met_ids),
    length(lip_ids),
    nrow(pdc_bios),
    nrow(gdc_cases),
    nrow(gdc_sample_map),
    nrow(metadata),
    sum(sapply(expected_flags, function(ff) ff %in% names(metadata) && any(!is.na(metadata[[ff]]))))
  )
)
fwrite(status, file.path(OUT_DIR, "CPTAC_AML_metadata_download_status.tsv"), sep = "\t")

readme <- c(
  "CPTAC-AML metadata download results",
  "",
  paste0("Script-28-compatible metadata written to: ", metadata_out),
  "",
  "Metadata download folder:",
  OUT_DIR,
  "",
  "Key files:",
  "  local_CPTAC_AML_metabolome_lipidome_sample_ids.tsv",
  "  PDC000560_561_562_biospecimen_metadata.tsv",
  "  PDC000560_561_562_clinical_metadata_if_available.tsv",
  "  GDC_CPTAC3_cases_raw_flattened.tsv",
  "  GDC_CPTAC3_sample_aliquot_case_map.tsv",
  "  CPTAC_AML_script28_metadata_assembled.tsv",
  "  CPTAC_AML_metadata_download_status.tsv",
  "",
  "Important:",
  "  If molecular flag columns are all NA, project metadata did not include",
  "  mutation/fusion labels. In that case script 28 can compute metabolome/lipidome",
  "  glycome-axis scores but cannot run subtype tests until a molecular annotation",
  "  table is added."
)
writeLines(readme, file.path(OUT_DIR, "README_CPTAC_AML_metadata_download.txt"))

msg("Metadata written:", metadata_out)
msg("Download status:")
print(status)
msg("Done.")
}))

# ============================================================================
# Stage 28d_cptac_extract: Extract CPTAC-AML molecular metadata
# Original component: 28D_extract_CPTAC_AML_molecular_metadata_from_supplement.R
# ============================================================================
.aml_stage("28d_cptac_extract", "Extract CPTAC-AML molecular metadata", local({
# 28D_extract_CPTAC_AML_molecular_metadata_from_supplement.R
#
# Purpose:
#   Extract script-28-compatible CPTAC-AML molecular metadata from the
#   Nature Cancer CPTAC-AML Supplementary Tables workbook.
#
# Input workbook:
#   43018_2026_1175_MOESM3_ESM.xlsx
#
# Tables used:
#   Table1  Clinical characteristics: Case_ID, WHO_classification, AML-8, ELN, FAB
#   Table2  Omics availability: metabolomics/lipidomics/RNA/proteome availability
#   Table8  Somatic mutation MAF-like table: Patient_ID, Hugo_Symbol
#   Table9  FLT3-ITD table
#   Table10 Structural-variant/fusion candidate table
#   Table11 Structural-variant/fusion candidate table
#   Table12 AML-8 numeric subtype labels
#   Table13 Stemness / primitive-committed scores
#
# Output:
#   data/external/CPTAC_AML/metadata.tsv
#   data/external/CPTAC_AML/metadata_downloads/CPTAC_AML_molecular_flag_counts_from_supplement.tsv
#
# Version: v1, 2026-08-23

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
  if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
  library(data.table)
  library(readxl)
})

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")

INPUT_ROOT <- Sys.getenv("CPTAC_AML_INPUT_ROOT", "data/external/CPTAC_AML")
OUT_DIR <- file.path(INPUT_ROOT, "metadata_downloads")
dir.create(INPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SUPP_XLSX <- Sys.getenv("CPTAC_AML_SUPPLEMENT_XLSX", file.path(INPUT_ROOT, "43018_2026_1175_MOESM3_ESM.xlsx"))

if (!file.exists(SUPP_XLSX)) {
  candidates <- unique(c(
    list.files(INPUT_ROOT, pattern = "MOESM3.*\\.xlsx$", full.names = TRUE, ignore.case = TRUE),
    list.files(INPUT_ROOT, pattern = "Supplement.*\\.xlsx$", full.names = TRUE, ignore.case = TRUE),
    list.files(".", pattern = "43018_2026_1175_MOESM3_ESM\\.xlsx$", full.names = TRUE, recursive = TRUE)
  ))
  if (length(candidates)) SUPP_XLSX <- candidates[1]
}

if (!file.exists(SUPP_XLSX)) {
  stop(
    "Could not find CPTAC-AML Supplementary Tables workbook. Put 43018_2026_1175_MOESM3_ESM.xlsx in ",
    INPUT_ROOT,
    " or set Sys.setenv(CPTAC_AML_SUPPLEMENT_XLSX='path/to/workbook.xlsx')."
  )
}

msg("Reading CPTAC-AML supplementary workbook:", SUPP_XLSX)

read_sheet <- function(sheet) {
  as.data.table(readxl::read_xlsx(SUPP_XLSX, sheet = sheet, .name_repair = "unique"))
}

norm_id <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "-", x)
  x <- trimws(x)
  out <- rep(NA_character_, length(x))
  hit <- grepl("C3[NL][-_. ]?\\d{5}", x)
  out[hit] <- sub(".*(C3[NL])[-_. ]?(\\d{5}).*", "\\1-\\2", x[hit])
  out[!hit] <- x[!hit]
  out
}

yes_avail <- function(x) tolower(trimws(as.character(x))) == "available"
as01 <- function(x) as.integer(!is.na(x) & x %in% c(TRUE, 1, "1", "TRUE", "true", "True", "yes", "YES"))

# Core tables
t1 <- read_sheet("Table1")
t2 <- read_sheet("Table2")
t8 <- read_sheet("Table8")
t9 <- read_sheet("Table9")
t10 <- read_sheet("Table10")
t11 <- read_sheet("Table11")
t12 <- read_sheet("Table12")
t13 <- read_sheet("Table13")

# Clinical
t1[, sample_id := norm_id(Case_ID)]
meta <- unique(t1[, .(
  sample_id,
  case_id = sample_id,
  Age,
  Sex,
  Race,
  Ethnicity,
  Country,
  FAB,
  ELN_classification,
  WHO_classification,
  `AML-8`,
  Blast_Percent
)])

# Availability
t2[, sample_id := norm_id(Case_ID)]
avail <- unique(t2[, .(
  sample_id,
  in_metabolome = as.integer(yes_avail(Metabolomics)),
  in_lipidome = as.integer(yes_avail(Lipidomics)),
  has_rna = as.integer(yes_avail(RNA)),
  has_proteomics = as.integer(yes_avail(Proteomics)),
  has_wgs_tumor = as.integer(yes_avail(WGS_Tumor)),
  has_wes_tumor = as.integer(yes_avail(WES_Tumor))
)])
meta <- merge(meta, avail, by = "sample_id", all = TRUE)

flag_genes <- c("NPM1","FLT3","DNMT3A","IDH1","IDH2","RUNX1","TP53","TET2","ASXL1","CEBPA","NRAS","KRAS","KIT","WT1")
fusion_labels <- c("CBFB_MYH11","PML_RARA","RUNX1_RUNX1T1","KMT2A","DEK_NUP214","MECOM_EVI1")

for (g in flag_genes) meta[, paste0("mut_", g) := 0L]
meta[, mut_FLT3_ITD := 0L]
for (ff in fusion_labels) meta[, paste0("fusion_", ff) := 0L]

# MAF / SNV-indel flags
t8[, sample_id := norm_id(Patient_ID)]
t8[, Hugo_Symbol := toupper(as.character(Hugo_Symbol))]
for (g in flag_genes) {
  pos <- unique(t8[Hugo_Symbol == g, sample_id])
  meta[sample_id %in% pos, paste0("mut_", g) := 1L]
}

# FLT3 ITD
t9[, sample_id := norm_id(Patient_ID)]
t9[, Hugo_Symbol := toupper(as.character(Hugo_Symbol))]
flt3_itd <- unique(t9[Hugo_Symbol == "FLT3", sample_id])
meta[sample_id %in% flt3_itd, `:=`(mut_FLT3 = 1L, mut_FLT3_ITD = 1L)]

# Fusions / structural variants
split_genes <- function(x) {
  x <- toupper(as.character(x))
  x[is.na(x)] <- ""
  unlist(strsplit(paste(x, collapse = " "), "[,;/[:space:]]+"))
}

set_fusion_flags <- function(dt, id_col, gene_cols) {
  if (!nrow(dt)) return(invisible(NULL))
  dt[, sample_id := norm_id(get(id_col))]
  for (i in seq_len(nrow(dt))) {
    sid <- dt$sample_id[i]
    genes <- unique(split_genes(unlist(dt[i, ..gene_cols], use.names = FALSE)))
    genes <- genes[nzchar(genes) & genes != "NA"]
    if (!length(genes) || is.na(sid)) next
    if (all(c("CBFB","MYH11") %in% genes)) meta[sample_id == sid, fusion_CBFB_MYH11 := 1L]
    if (all(c("PML","RARA") %in% genes)) meta[sample_id == sid, fusion_PML_RARA := 1L]
    if (all(c("RUNX1","RUNX1T1") %in% genes)) meta[sample_id == sid, fusion_RUNX1_RUNX1T1 := 1L]
    if ("KMT2A" %in% genes || "MLL" %in% genes) meta[sample_id == sid, fusion_KMT2A := 1L]
    if (all(c("DEK","NUP214") %in% genes)) meta[sample_id == sid, fusion_DEK_NUP214 := 1L]
    if (all(c("MECOM","EVI1") %in% genes) || all(c("MECOM","RPN1") %in% genes)) meta[sample_id == sid, fusion_MECOM_EVI1 := 1L]
  }
}

gene_cols10 <- intersect(c("gene_names.5.1","gene_names.3.1","gene_names.5.2","gene_names.3.2"), names(t10))
if (length(gene_cols10)) set_fusion_flags(t10, "id", gene_cols10)

gene_cols11 <- intersect(c("SYMBOL1","SYMBOL2"), names(t11))
if (length(gene_cols11)) set_fusion_flags(t11, "id", gene_cols11)

# WHO classification fallback for major defining lesions
meta[, WHO_upper := toupper(gsub("::", "-", as.character(WHO_classification)))]
meta[grepl("NPM1", WHO_upper), mut_NPM1 := 1L]
meta[grepl("CEBPA", WHO_upper), mut_CEBPA := 1L]
meta[grepl("RUNX1[- ]RUNX1T1", WHO_upper), fusion_RUNX1_RUNX1T1 := 1L]
meta[grepl("CBFB[- ]MYH11", WHO_upper), fusion_CBFB_MYH11 := 1L]
meta[grepl("PML[- ]RARA", WHO_upper), fusion_PML_RARA := 1L]
meta[grepl("KMT2A", WHO_upper), fusion_KMT2A := 1L]
meta[grepl("DEK[- ]NUP214", WHO_upper), fusion_DEK_NUP214 := 1L]
meta[grepl("MECOM|EVI1", WHO_upper), fusion_MECOM_EVI1 := 1L]
meta[, WHO_upper := NULL]

# AML-8 numeric subtype
t12[, sample_id := norm_id(ID)]
t12_small <- unique(t12[, .(sample_id, AML8_numeric_subtype = Subtype)])
meta <- merge(meta, t12_small, by = "sample_id", all.x = TRUE)

# Stemness and primitive/committed scores
t13[, sample_id := norm_id(patientID)]
score_cols <- intersect(
  c("LSC17_score","iScore","LinClass_7","HLAII_score","cytolytic_score","primitive_score","committed_score"),
  names(t13)
)
if (length(score_cols)) {
  score_dt <- unique(t13[, c("sample_id", score_cols), with = FALSE])
  meta <- merge(meta, score_dt, by = "sample_id", all.x = TRUE)
}

# Replace missing availability with 0 where appropriate.
for (cc in c("in_metabolome","in_lipidome","has_rna","has_proteomics","has_wgs_tumor","has_wes_tumor")) {
  if (cc %in% names(meta)) meta[is.na(get(cc)), (cc) := 0L]
}

setorder(meta, sample_id)

metadata_out <- file.path(INPUT_ROOT, "metadata.tsv")
fwrite(meta, metadata_out, sep = "\t")
fwrite(meta, file.path(OUT_DIR, "CPTAC_AML_molecular_metadata_from_supplement.tsv"), sep = "\t")

flag_cols <- c(paste0("mut_", flag_genes), "mut_FLT3_ITD", paste0("fusion_", fusion_labels))
flag_summary <- rbindlist(lapply(flag_cols, function(cc) {
  data.table(field = cc, n_positive_or_count = sum(as.integer(meta[[cc]]) == 1L, na.rm = TRUE))
}))
flag_summary <- rbind(
  flag_summary,
  data.table(field = c("n_cases","n_metabolome_available","n_lipidome_available"),
             n_positive_or_count = c(nrow(meta), sum(meta$in_metabolome == 1L, na.rm = TRUE), sum(meta$in_lipidome == 1L, na.rm = TRUE)))
)
fwrite(flag_summary, file.path(OUT_DIR, "CPTAC_AML_molecular_flag_counts_from_supplement.tsv"), sep = "\t")

msg("Wrote:", metadata_out)
msg("Flag summary:")
print(flag_summary)
msg("Done. Now rerun: source('scripts/28_cptac_aml_metabolome_glycome_precursor_axis.R')")
}))

# ============================================================================
# Stage 28e_cptac_check: Check CPTAC-AML metadata
# Original component: 28E_check_CPTAC_AML_metadata_for_script28.R
# ============================================================================
.aml_stage("28e_cptac_check", "Check CPTAC-AML metadata", local({
# 28E_check_CPTAC_AML_metadata_for_script28.R
#
# Purpose:
#   Diagnose why script 28 did not produce subtype tests.
#   It checks whether data/external/CPTAC_AML/metadata.tsv contains
#   mutation/fusion flags and whether its sample IDs overlap the metabolome/
#   lipidome axis-score sample IDs.
#
# Run after script 28:
#   source("scripts/28E_check_CPTAC_AML_metadata_for_script28.R")

suppressPackageStartupMessages({
  library(data.table)
})

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")

INPUT_ROOT <- Sys.getenv("CPTAC_AML_INPUT_ROOT", "data/external/CPTAC_AML")
METADATA_FILE <- Sys.getenv("CPTAC_AML_METADATA_FILE", file.path(INPUT_ROOT, "metadata.tsv"))
AXIS_SCORE_FILE <- "results/metabolome_glycome_axis/tables/Metabolome_glycome_axis_score_by_sample.tsv"
OUT_DIR <- file.path("results", "metabolome_glycome_axis", "metadata_diagnostic")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "-", x)
  x <- gsub("\\s+", "", x)
  x
}

msg("Metadata file expected at:", METADATA_FILE)

if (!file.exists(METADATA_FILE)) {
  stop("metadata.tsv was not found at ", METADATA_FILE,
       "\nCopy the ready metadata.tsv to data/external/CPTAC_AML/metadata.tsv and rerun script 28.")
}

if (!file.exists(AXIS_SCORE_FILE)) {
  stop("Axis score file was not found: ", AXIS_SCORE_FILE,
       "\nRun script 28 first.")
}

meta <- fread(METADATA_FILE)
axis_scores <- fread(AXIS_SCORE_FILE)

names(meta) <- trimws(names(meta))
if (!"sample_id" %in% names(meta)) {
  stop("metadata.tsv has no sample_id column. Current columns are:\n", paste(names(meta), collapse = ", "))
}

meta[, sample_id_clean := clean_id(sample_id)]
axis_scores[, sample_id_clean := clean_id(sample_id)]

flag_cols <- names(meta)[grepl("^(mut_|fusion_)", names(meta))]
if (!length(flag_cols)) {
  msg("No mutation/fusion flag columns found. This is why no subtype tests were produced.")
} else {
  for (cc in flag_cols) {
    meta[[cc]] <- as.integer(as.character(meta[[cc]]) %in% c("1", "TRUE", "True", "true", "YES", "Yes", "yes"))
  }
}

flag_summary <- data.table(
  flag = flag_cols,
  n_positive_in_metadata = sapply(flag_cols, function(cc) sum(meta[[cc]] == 1L, na.rm = TRUE))
)
flag_summary[, usable_by_script28 := n_positive_in_metadata >= 3L]

overlap_ids <- intersect(meta$sample_id_clean, axis_scores$sample_id_clean)
meta_overlap <- meta[sample_id_clean %in% overlap_ids]
overlap_flag_summary <- data.table(
  flag = flag_cols,
  n_positive_in_axis_score_samples = sapply(flag_cols, function(cc) sum(meta_overlap[[cc]] == 1L, na.rm = TRUE))
)
overlap_flag_summary[, usable_after_overlap := n_positive_in_axis_score_samples >= 3L]

status <- data.table(
  item = c(
    "metadata_rows",
    "axis_score_rows",
    "axis_score_unique_samples",
    "metadata_axis_sample_overlap",
    "n_flag_columns",
    "n_flags_positive_ge3_in_metadata",
    "n_flags_positive_ge3_after_overlap"
  ),
  value = c(
    nrow(meta),
    nrow(axis_scores),
    uniqueN(axis_scores$sample_id_clean),
    length(overlap_ids),
    length(flag_cols),
    sum(flag_summary$usable_by_script28, na.rm = TRUE),
    sum(overlap_flag_summary$usable_after_overlap, na.rm = TRUE)
  )
)

fwrite(status, file.path(OUT_DIR, "script28_metadata_status.tsv"), sep = "\t")
fwrite(flag_summary, file.path(OUT_DIR, "script28_metadata_flag_counts.tsv"), sep = "\t")
fwrite(overlap_flag_summary, file.path(OUT_DIR, "script28_metadata_flag_counts_after_sample_overlap.tsv"), sep = "\t")

msg("Status:")
print(status)
msg("Flag counts in metadata:")
print(flag_summary[order(-n_positive_in_metadata)])
msg("Flag counts after overlap with axis-score samples:")
print(overlap_flag_summary[order(-n_positive_in_axis_score_samples)])

if (sum(overlap_flag_summary$usable_after_overlap, na.rm = TRUE) == 0) {
  msg("Diagnosis: script 28 will not produce subtype tests with the current metadata.")
  msg("Most likely cause: the ready molecular metadata.tsv was not copied to data/external/CPTAC_AML/metadata.tsv, or sample IDs do not overlap.")
} else {
  msg("Diagnosis: metadata is suitable for subtype tests. Rerun script 28. If subtype tables are still absent, upload the full log.")
}

msg("Diagnostic files written to:", OUT_DIR)
}))

# ============================================================================
# Stage 28_cptac_context: Add CPTAC metabolic and lipid context
# Original component: 28_cptac_aml_metabolome_glycome_precursor_axis.R
# ============================================================================
.aml_stage("28_cptac_context", "Add CPTAC metabolic and lipid context", local({
# 28_cptac_aml_metabolome_glycome_precursor_axis.R
#
# Purpose:
#   Targeted metabolome/lipidome support layer for the GlycoBM AML project.
#   The script screens AML metabolomics/lipidomics matrices for metabolite groups
#   that can plausibly constrain glycosylation pathway potential:
#   hexosamine/UDP-GlcNAc, sialic-acid/CMP-Neu5Ac, GDP-fucose,
#   UDP-galactose/UDP-glucose, GAG/HA precursor metabolism, and
#   sphingolipid/GSL precursor pools.
#
# Recommended input:
#   Processed CPTAC-AML metabolome and/or lipidome matrices downloaded from
#   PDC/GDC and a metadata file with sample IDs and AML alteration labels.
#
# The script is intentionally flexible because PDC/GDC processed metabolomics
# files can differ in orientation and column naming.
#
# Output root:
#   results/metabolome_glycome_axis/
#
# Author: ChatGPT handoff script for GlycoBM project
# Version: v3, 2026-08-23
# Patches:
#   v2: lower-case feature names before removing non-alphanumeric characters.
#   v3: standardize subtype-test output columns for plotting; axis tests now
#       expose axis_id and axis_label columns, avoiding geom_tile axis_label errors.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

message_ts("Running script 28 v3: CPTAC/AML metabolome-glycome precursor axis screen with corrected feature-name cleaning and plotting column patch.")

# -------------------------------------------------------------------------
# User configuration
# -------------------------------------------------------------------------

INPUT_ROOT <- Sys.getenv("CPTAC_AML_INPUT_ROOT", "data/external/CPTAC_AML")
OUT_ROOT   <- Sys.getenv("GLYCOBM_METABOLOME_OUT", "results/metabolome_glycome_axis")

# Set these explicitly if your filenames differ.
METABOLOME_FILE <- Sys.getenv(
  "CPTAC_AML_METABOLOME_FILE",
  file.path(INPUT_ROOT, "metabolome_matrix.tsv")
)

LIPIDOME_FILE <- Sys.getenv(
  "CPTAC_AML_LIPIDOME_FILE",
  file.path(INPUT_ROOT, "lipidome_matrix.tsv")
)

METADATA_FILE <- Sys.getenv(
  "CPTAC_AML_METADATA_FILE",
  file.path(INPUT_ROOT, "metadata.tsv")
)

# Optional: sample-level glyco-axis scores from another CPTAC AML expression/proteome layer.
# Only used if sample IDs overlap with the metabolome/lipidome matrix.
OPTIONAL_GLYCO_AXIS_SCORE_FILE <- Sys.getenv(
  "CPTAC_AML_GLYCO_AXIS_SCORE_FILE",
  file.path(INPUT_ROOT, "cptac_glyco_axis_scores.tsv")
)

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_ROOT, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_ROOT, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(INPUT_ROOT, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

clean_id <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "-", x)
  x <- gsub("\\s+", "", x)
  x <- gsub("^X", "", x)
  x
}

zscore_vec <- function(x) {
  x <- as.numeric(x)
  s <- sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - m) / s
}

safe_fread <- function(path) {
  if (!file.exists(path)) return(NULL)
  message_ts("Reading:", path)
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("csv")) {
    return(fread(path))
  }
  if (ext %in% c("tsv", "txt", "tab")) {
    return(fread(path, sep = "\t"))
  }
  stop("Unsupported input file extension for ", path, ". Please provide CSV/TSV/TXT.")
}

guess_sample_id_col <- function(dt) {
  candidates <- c("sample_id", "Sample_ID", "SampleID", "case_id", "Case_ID",
                  "aliquot_id", "Aliquot_ID", "participant_id", "Participant_ID",
                  "submitter_id", "Submitter_ID", "Patient_ID", "patient_id")
  hit <- candidates[candidates %in% names(dt)]
  if (length(hit)) return(hit[1])
  return(names(dt)[1])
}

numeric_fraction <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  mean(is.finite(x), na.rm = TRUE)
}

# Convert a generic feature-by-sample or sample-by-feature table to:
# feature, sample_id, value, omics_source
standardize_matrix <- function(dt, metadata = NULL, source_label = "metabolome") {
  if (is.null(dt) || !nrow(dt)) return(NULL)

  names(dt) <- make.names(names(dt), unique = TRUE)

  meta_ids <- character(0)
  if (!is.null(metadata) && nrow(metadata)) {
    sid <- guess_sample_id_col(metadata)
    meta_ids <- clean_id(metadata[[sid]])
  }

  first_col <- names(dt)[1]
  first_vals <- clean_id(dt[[first_col]])
  col_ids <- clean_id(names(dt)[-1])

  overlap_cols_meta <- length(intersect(col_ids, meta_ids))
  overlap_rows_meta <- length(intersect(first_vals, meta_ids))

  # If first column looks like sample IDs and rows overlap metadata more than columns,
  # treat table as sample-by-feature and transpose via melt directly.
  if (length(meta_ids) > 0 && overlap_rows_meta > overlap_cols_meta) {
    message_ts(source_label, ": detected sample-by-feature orientation.")
    sample_col <- first_col
    long <- melt(
      dt,
      id.vars = sample_col,
      variable.name = "feature_name",
      value.name = "value"
    )
    setnames(long, sample_col, "sample_id")
    long[, sample_id := clean_id(sample_id)]
  } else {
    message_ts(source_label, ": detected feature-by-sample orientation.")
    feature_col <- first_col
    long <- melt(
      dt,
      id.vars = feature_col,
      variable.name = "sample_id",
      value.name = "value"
    )
    setnames(long, feature_col, "feature_name")
    long[, sample_id := clean_id(sample_id)]
  }

  long[, value := suppressWarnings(as.numeric(value))]
  long <- long[is.finite(value)]
  long[, feature_name := as.character(feature_name)]
  long[, feature_clean := gsub("[^a-z0-9]+", " ", tolower(feature_name))]
  long[, omics_source := source_label]
  long[]
}

write_input_templates <- function() {
  axis_template <- data.table(
    feature_name = c("UDP-N-acetylglucosamine", "N-acetylneuraminic acid", "Fucose", "Ceramide d18:1/16:0"),
    AML001 = c(0.12, 0.22, -0.15, 1.20),
    AML002 = c(-0.10, 0.15, 0.42, 0.80)
  )
  meta_template <- data.table(
    sample_id = c("AML001", "AML002"),
    mut_NPM1 = c(1, 0),
    mut_FLT3 = c(1, 0),
    mut_CEBPA = c(0, 1),
    fusion_CBFB_MYH11 = c(0, 0),
    fusion_PML_RARA = c(0, 0),
    fusion_RUNX1_RUNX1T1 = c(0, 0)
  )
  fwrite(axis_template, file.path(INPUT_ROOT, "metabolome_matrix_template.tsv"), sep = "\t")
  fwrite(axis_template, file.path(INPUT_ROOT, "lipidome_matrix_template.tsv"), sep = "\t")
  fwrite(meta_template, file.path(INPUT_ROOT, "metadata_template.tsv"), sep = "\t")

  readme <- c(
    "Script 28 input instructions",
    "",
    "Place processed CPTAC-AML metabolomics/lipidomics matrices in:",
    normalizePath(INPUT_ROOT, winslash = "/", mustWork = FALSE),
    "",
    "Expected default filenames:",
    "  metabolome_matrix.tsv",
    "  lipidome_matrix.tsv",
    "  metadata.tsv",
    "",
    "Matrix orientation is flexible:",
    "  features x samples: first column should be metabolite/lipid names.",
    "  samples x features: first column should be sample IDs.",
    "",
    "Metadata should include sample_id and any available alteration flags, e.g.:",
    "  mut_NPM1, mut_FLT3, mut_DNMT3A, mut_IDH1, mut_IDH2, mut_RUNX1,",
    "  mut_TP53, mut_CEBPA, fusion_CBFB_MYH11, fusion_PML_RARA,",
    "  fusion_RUNX1_RUNX1T1, fusion_KMT2A.",
    "",
    "The script will match metabolites/lipids to curated glycome-precursor axes",
    "by feature-name synonyms and keywords, then perform subtype tests if labels exist."
  )
  writeLines(readme, file.path(INPUT_ROOT, "README_script28_inputs.txt"))
}

# -------------------------------------------------------------------------
# Curated glycome-precursor metabolite/lipid axes
# -------------------------------------------------------------------------

axis_keywords <- data.table::rbindlist(list(
  data.table(axis_id = "HBP_UDP_GLCNAC_SUBSTRATE_AXIS",
             axis_label = "Hexosamine / UDP-GlcNAc substrate axis",
             keyword = c("udp n acetylglucosamine", "udp glcnac", "udp-glcnac",
                         "n acetylglucosamine", "glcnac", "glucosamine",
                         "glucosamine 6 phosphate", "fructose 6 phosphate",
                         "fructose-6-phosphate", "glutamine", "glutamate",
                         "acetyl coa", "acetyl-coa", "utp", "uridine triphosphate")),
  data.table(axis_id = "SIALIC_ACID_CMP_NEU5AC_AXIS",
             axis_label = "Sialic-acid / CMP-Neu5Ac substrate axis",
             keyword = c("n acetylneuraminic acid", "neu5ac", "sialic acid",
                         "cmp n acetylneuraminic", "cmp-neu5ac", "cmp neu5ac",
                         "n acetylmannosamine", "mannac", "mannac 6 phosphate",
                         "cytidine monophosphate", "ctp")),
  data.table(axis_id = "GDP_FUCOSE_FUCOSYLATION_AXIS",
             axis_label = "GDP-fucose / fucosylation substrate axis",
             keyword = c("gdp fucose", "gdp-fucose", "fucose", "l fucose",
                         "gdp mannose", "gdp-mannose", "mannose 1 phosphate",
                         "mannose-1-phosphate", "mannose 6 phosphate",
                         "mannose-6-phosphate", "mannose", "fructose 6 phosphate")),
  data.table(axis_id = "UDP_GALACTOSE_GALACTOSYLATION_AXIS",
             axis_label = "UDP-galactose / galactosylation substrate axis",
             keyword = c("udp galactose", "udp-galactose", "udp glucose",
                         "udp-glucose", "galactose", "galactose 1 phosphate",
                         "galactose-1-phosphate", "glucose 1 phosphate",
                         "glucose-1-phosphate", "glucose 6 phosphate")),
  data.table(axis_id = "GAG_HA_UDP_GLCUA_XYLOSE_AXIS",
             axis_label = "GAG / hyaluronan precursor axis",
             keyword = c("udp glucuronic acid", "udp-glucuronic acid",
                         "udp glucuronate", "udp-glca", "glucuronic acid",
                         "glucuronate", "udp xylose", "udp-xylose", "xylose",
                         "xylulose", "paps", "phosphoadenosine phosphosulfate",
                         "sulfate", "sulphate")),
  data.table(axis_id = "GSL_CERAMIDE_GANGLIOSIDE_AXIS",
             axis_label = "GSL / ceramide / ganglioside precursor axis",
             keyword = c("ceramide", "hexosylceramide", "glucosylceramide",
                         "lactosylceramide", "sphingosine", "sphinganine",
                         "sphingomyelin", "ganglioside", "gm3", "gd3",
                         "lactosyl ceramide", "glucosyl ceramide")),
  data.table(axis_id = "METHYL_ACETYL_REGULATORY_METABOLISM_AXIS",
             axis_label = "Methyl/acetyl regulatory metabolism axis",
             keyword = c("s adenosyl methionine", "s-adenosylmethionine", "sam",
                         "s adenosyl homocysteine", "sah", "methionine",
                         "acetyl coa", "acetyl-coa", "coenzyme a", "alpha ketoglutarate",
                         "2 oxoglutarate", "succinate", "fumarate", "itaconate"))
))

fwrite(axis_keywords, file.path(OUT_ROOT, "tables", "Metabolome_glycome_axis_keyword_dictionary.tsv"), sep = "\t")

# -------------------------------------------------------------------------
# Load inputs or create templates
# -------------------------------------------------------------------------

meta <- safe_fread(METADATA_FILE)
metab_dt <- safe_fread(METABOLOME_FILE)
lipid_dt <- safe_fread(LIPIDOME_FILE)

if (is.null(metab_dt) && is.null(lipid_dt)) {
  message_ts("No metabolome/lipidome matrix found. Writing templates and stopping gracefully.")
  write_input_templates()
  stop(
    "No input matrix found. Templates written to ", INPUT_ROOT,
    ". Put processed CPTAC-AML metabolome/lipidome files there or set environment variables:\n",
    "  CPTAC_AML_METABOLOME_FILE\n",
    "  CPTAC_AML_LIPIDOME_FILE\n",
    "  CPTAC_AML_METADATA_FILE"
  )
}

if (!is.null(meta)) {
  sid <- guess_sample_id_col(meta)
  setnames(meta, sid, "sample_id")
  meta[, sample_id := clean_id(sample_id)]
}

metab_long <- standardize_matrix(metab_dt, meta, "metabolome")
lipid_long <- standardize_matrix(lipid_dt, meta, "lipidome")
long <- rbindlist(list(metab_long, lipid_long), use.names = TRUE, fill = TRUE)

if (!nrow(long)) stop("No numeric metabolome/lipidome values after parsing input files.")

message_ts("Parsed metabolome/lipidome long table rows:", nrow(long),
           "; features:", uniqueN(long$feature_name),
           "; samples:", uniqueN(long$sample_id))

# -------------------------------------------------------------------------
# Match features to axes
# -------------------------------------------------------------------------

feature_table <- unique(long[, .(omics_source, feature_name, feature_clean)])
match_list <- list()

for (i in seq_len(nrow(axis_keywords))) {
  ax <- axis_keywords[i]
  pattern <- paste0("\\b", gsub("\\s+", "\\\\s+", ax$keyword), "\\b")
  hit <- feature_table[grepl(pattern, feature_clean, ignore.case = TRUE)]
  if (nrow(hit)) {
    hit[, `:=`(axis_id = ax$axis_id, axis_label = ax$axis_label, matched_keyword = ax$keyword)]
    match_list[[length(match_list) + 1]] <- hit
  }
}

matches <- unique(rbindlist(match_list, use.names = TRUE, fill = TRUE))
if (!nrow(matches)) {
  fwrite(feature_table, file.path(OUT_ROOT, "tables", "All_parsed_metabolome_lipidome_features.tsv"), sep = "\t")
  stop("No metabolites/lipids matched the curated glycome-axis keywords. Inspect All_parsed_metabolome_lipidome_features.tsv and update keyword dictionary.")
}

fwrite(matches[order(axis_id, omics_source, feature_name)],
       file.path(OUT_ROOT, "tables", "Matched_metabolites_lipids_to_glycome_axes.tsv"),
       sep = "\t")

# -------------------------------------------------------------------------
# Compute metabolite z-scores and axis scores
# -------------------------------------------------------------------------

# Deduplicate same feature/sample/source values by mean.
long2 <- long[, .(value = mean(value, na.rm = TRUE)), by = .(omics_source, feature_name, sample_id)]

long2 <- merge(
  long2,
  unique(matches[, .(omics_source, feature_name, axis_id, axis_label)]),
  by = c("omics_source", "feature_name"),
  allow.cartesian = TRUE
)

# Feature-wise z-score across samples.
long2[, z_value := zscore_vec(value), by = .(omics_source, feature_name)]

# Axis score = median z-score of matched metabolites/lipids per axis per sample.
axis_scores <- long2[
  ,
  .(
    axis_score = median(z_value, na.rm = TRUE),
    n_features_axis = sum(is.finite(z_value))
  ),
  by = .(sample_id, axis_id, axis_label)
]
axis_scores[!is.finite(axis_score), axis_score := NA_real_]

fwrite(axis_scores,
       file.path(OUT_ROOT, "tables", "Metabolome_glycome_axis_score_by_sample.tsv"),
       sep = "\t")

# Feature-level z table.
fwrite(long2,
       file.path(OUT_ROOT, "tables", "Metabolome_glycome_matched_feature_long.tsv"),
       sep = "\t")

# -------------------------------------------------------------------------
# Subtype testing if metadata labels exist
# -------------------------------------------------------------------------

flag_cols <- character(0)
if (!is.null(meta)) {
  possible_flags <- names(meta)[grepl("^(mut_|fusion_)", names(meta))]
  # Coerce to 0/1 when possible.
  for (cc in possible_flags) {
    meta[[cc]] <- as.integer(as.character(meta[[cc]]) %in% c("1", "TRUE", "True", "true", "YES", "Yes", "yes"))
  }
  flag_cols <- possible_flags[colSums(as.data.frame(meta[, ..possible_flags]), na.rm = TRUE) >= 3]
}

run_wilcox_tests <- function(dt, value_col, id_cols = c("axis_id", "axis_label"), min_pos = 5, min_neg = 10) {
  if (!length(flag_cols) || is.null(meta)) return(data.table())
  d <- merge(dt, meta[, c("sample_id", flag_cols), with = FALSE], by = "sample_id")
  out <- list()
  for (flag in flag_cols) {
    for (key in unique(d[[id_cols[1]]])) {
      sub <- d[get(id_cols[1]) == key]
      vals_pos <- sub[get(flag) == 1, get(value_col)]
      vals_neg <- sub[get(flag) == 0 | is.na(get(flag)), get(value_col)]
      vals_pos <- vals_pos[is.finite(vals_pos)]
      vals_neg <- vals_neg[is.finite(vals_neg)]
      if (length(vals_pos) < min_pos || length(vals_neg) < min_neg) next
      wt <- tryCatch(wilcox.test(vals_pos, vals_neg), error = function(e) NULL)
      out[[length(out) + 1]] <- data.table(
        feature_id = key,
        feature_label = if (length(id_cols) > 1) unique(sub[[id_cols[2]]])[1] else key,
        alteration = flag,
        n_pos = length(vals_pos),
        n_neg = length(vals_neg),
        median_pos = median(vals_pos, na.rm = TRUE),
        median_neg = median(vals_neg, na.rm = TRUE),
        delta_median = median(vals_pos, na.rm = TRUE) - median(vals_neg, na.rm = TRUE),
        p_value = if (is.null(wt)) NA_real_ else wt$p.value
      )
    }
  }
  res <- rbindlist(out, use.names = TRUE, fill = TRUE)
  if (nrow(res)) res[, fdr := p.adjust(p_value, method = "BH")]
  res[]
}

axis_tests <- run_wilcox_tests(axis_scores, "axis_score", c("axis_id", "axis_label"))
if (nrow(axis_tests)) {
  # run_wilcox_tests() returns generic feature_id/feature_label columns.
  # For axis-level downstream plotting and readability, expose axis_id/axis_label too.
  axis_tests[, axis_id := feature_id]
  axis_tests[, axis_label := feature_label]
  setcolorder(axis_tests, c("axis_id", "axis_label", setdiff(names(axis_tests), c("axis_id", "axis_label"))))
  fwrite(axis_tests[order(fdr, -abs(delta_median))],
         file.path(OUT_ROOT, "tables", "Metabolome_glycome_axis_subtype_tests.tsv"),
         sep = "\t")
}

feature_tests_dt <- unique(long2[, .(sample_id, feature_name, omics_source, z_value)])
feature_tests_dt[, feature_id := paste(omics_source, feature_name, sep = "::")]
feature_tests <- run_wilcox_tests(feature_tests_dt, "z_value", c("feature_id", "feature_name"), min_pos = 5, min_neg = 10)
if (nrow(feature_tests)) {
  fwrite(feature_tests[order(fdr, -abs(delta_median))],
         file.path(OUT_ROOT, "tables", "Metabolome_glycome_feature_subtype_tests.tsv"),
         sep = "\t")
}

# -------------------------------------------------------------------------
# Optional correlation with sample-matched glyco-axis scores if supplied
# -------------------------------------------------------------------------

if (file.exists(OPTIONAL_GLYCO_AXIS_SCORE_FILE)) {
  gly <- fread(OPTIONAL_GLYCO_AXIS_SCORE_FILE)
  names(gly) <- make.names(names(gly), unique = TRUE)
  sid <- guess_sample_id_col(gly)
  setnames(gly, sid, "sample_id")
  gly[, sample_id := clean_id(sample_id)]

  # Try to detect long format:
  gly_axis_col <- names(gly)[grepl("axis|module", names(gly), ignore.case = TRUE)][1]
  gly_value_col <- names(gly)[grepl("score|residual|value", names(gly), ignore.case = TRUE)][1]

  corr_out <- data.table()
  if (!is.na(gly_axis_col) && !is.na(gly_value_col)) {
    merged <- merge(axis_scores, gly, by = "sample_id", allow.cartesian = TRUE)
    corr_out <- merged[
      is.finite(axis_score) & is.finite(get(gly_value_col)),
      {
        if (.N >= 10) {
          ct <- suppressWarnings(cor.test(axis_score, get(gly_value_col), method = "spearman"))
          list(n = .N, rho = unname(ct$estimate), p_value = ct$p.value)
        } else list(n = .N, rho = NA_real_, p_value = NA_real_)
      },
      by = .(metabolome_axis_id = axis_id, metabolome_axis_label = axis_label, glyco_axis = get(gly_axis_col))
    ]
    if (nrow(corr_out)) {
      corr_out[, fdr := p.adjust(p_value, method = "BH")]
      fwrite(corr_out[order(fdr)],
             file.path(OUT_ROOT, "tables", "Metabolome_axis_vs_glyco_axis_correlations_optional.tsv"),
             sep = "\t")
    }
  }
}

# -------------------------------------------------------------------------
# Figures
# -------------------------------------------------------------------------

theme_glyco <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(face = "bold")
    )
}

# Axis-subtype heatmap
if (nrow(axis_tests)) {
  plot_dt <- copy(axis_tests)
  if (!"axis_label" %in% names(plot_dt) && "feature_label" %in% names(plot_dt)) plot_dt[, axis_label := feature_label]
  if (!"axis_id" %in% names(plot_dt) && "feature_id" %in% names(plot_dt)) plot_dt[, axis_id := feature_id]
  plot_dt[, sig := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", "")))]
  p <- ggplot(plot_dt, aes(x = alteration, y = axis_label, fill = delta_median)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sig), size = 3) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, na.value = "grey90") +
    labs(
      title = "Metabolome/lipidome glycome-precursor axes by AML genomic group",
      x = NULL, y = NULL, fill = "Delta median\naxis score"
    ) +
    theme_glyco(9)
  ggsave(file.path(OUT_ROOT, "figures", "Fig28A_metabolome_glycome_axis_subtype_heatmap.png"), p, width = 11, height = 6, dpi = 300)
  ggsave(file.path(OUT_ROOT, "figures", "Fig28A_metabolome_glycome_axis_subtype_heatmap.pdf"), p, width = 11, height = 6)
}

# Axis score boxplots for top significant axes
if (nrow(axis_tests) && !is.null(meta)) {
  top_pairs <- copy(axis_tests)
  if (!"axis_label" %in% names(top_pairs) && "feature_label" %in% names(top_pairs)) top_pairs[, axis_label := feature_label]
  if (!"axis_id" %in% names(top_pairs) && "feature_id" %in% names(top_pairs)) top_pairs[, axis_id := feature_id]
  top_pairs <- top_pairs[is.finite(fdr)][order(fdr)][1:min(.N, 8), .(axis_id, axis_label, alteration)]
  d <- merge(axis_scores, meta[, c("sample_id", flag_cols), with = FALSE], by = "sample_id")
  box_list <- list()
  for (ii in seq_len(nrow(top_pairs))) {
    rr <- top_pairs[ii]
    tmp <- d[axis_id == rr$axis_id]
    tmp[, alteration := rr$alteration]
    tmp[, positive := factor(ifelse(get(rr$alteration) == 1, "Altered", "Other AML"), levels = c("Other AML", "Altered"))]
    tmp[, panel := paste0(rr$alteration, "\n", rr$axis_label)]
    box_list[[ii]] <- tmp[, .(sample_id, axis_score, positive, panel)]
  }
  box_dt <- rbindlist(box_list, use.names = TRUE, fill = TRUE)
  if (nrow(box_dt)) {
    p <- ggplot(box_dt, aes(x = positive, y = axis_score)) +
      geom_boxplot(outlier.shape = NA, width = 0.6) +
      geom_jitter(width = 0.15, alpha = 0.45, size = 0.8) +
      facet_wrap(~ panel, scales = "free_y", ncol = 2) +
      labs(
        title = "Top subtype-associated glycome-precursor metabolite axes",
        x = NULL, y = "Metabolome/lipidome axis score"
      ) +
      theme_glyco(9)
    ggsave(file.path(OUT_ROOT, "figures", "Fig28B_top_metabolome_axis_boxplots.png"), p, width = 9, height = 8, dpi = 300)
    ggsave(file.path(OUT_ROOT, "figures", "Fig28B_top_metabolome_axis_boxplots.pdf"), p, width = 9, height = 8)
  }
}

# Feature heatmap: top matched features by subtype effect
if (nrow(feature_tests)) {
  top_features <- unique(feature_tests[is.finite(fdr)][order(fdr)][1:min(.N, 50)]$feature_id)
  ft <- feature_tests[feature_id %in% top_features]
  ft[, sig := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", "")))]
  ft[, feature_short := gsub("^.*::", "", feature_id)]
  p <- ggplot(ft, aes(x = alteration, y = feature_short, fill = delta_median)) +
    geom_tile(color = "white", linewidth = 0.25) +
    geom_text(aes(label = sig), size = 2.3) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, na.value = "grey90") +
    labs(
      title = "Top glycome-relevant metabolites/lipids by AML genomic group",
      x = NULL, y = NULL, fill = "Delta median\nz-score"
    ) +
    theme_glyco(8)
  ggsave(file.path(OUT_ROOT, "figures", "Fig28C_top_metabolite_feature_subtype_heatmap.png"), p, width = 10, height = 10, dpi = 300)
  ggsave(file.path(OUT_ROOT, "figures", "Fig28C_top_metabolite_feature_subtype_heatmap.pdf"), p, width = 10, height = 10)
}

# Axis feature matching overview
overview <- matches[, .(n_matched_features = uniqueN(feature_name)), by = .(axis_id, axis_label, omics_source)]
fwrite(overview[order(axis_id, omics_source)],
       file.path(OUT_ROOT, "tables", "Metabolome_glycome_axis_match_summary.tsv"),
       sep = "\t")

p <- ggplot(overview, aes(x = axis_label, y = n_matched_features, fill = omics_source)) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(
    title = "Matched metabolome/lipidome features per glycome-precursor axis",
    x = NULL, y = "Matched features", fill = "Input layer"
  ) +
  theme_glyco(9) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(OUT_ROOT, "figures", "Fig28D_axis_feature_match_summary.png"), p, width = 9, height = 5, dpi = 300)
ggsave(file.path(OUT_ROOT, "figures", "Fig28D_axis_feature_match_summary.pdf"), p, width = 9, height = 5)

# -------------------------------------------------------------------------
# README and finish
# -------------------------------------------------------------------------

readme <- c(
  "Script 28 output summary",
  "",
  "Main tables:",
  "  tables/Metabolome_glycome_axis_keyword_dictionary.tsv",
  "  tables/Matched_metabolites_lipids_to_glycome_axes.tsv",
  "  tables/Metabolome_glycome_axis_score_by_sample.tsv",
  "  tables/Metabolome_glycome_axis_subtype_tests.tsv",
  "  tables/Metabolome_glycome_feature_subtype_tests.tsv",
  "  tables/Metabolome_glycome_axis_match_summary.tsv",
  "",
  "Main figures:",
  "  figures/Fig28A_metabolome_glycome_axis_subtype_heatmap.png/pdf",
  "  figures/Fig28B_top_metabolome_axis_boxplots.png/pdf",
  "  figures/Fig28C_top_metabolite_feature_subtype_heatmap.png/pdf",
  "  figures/Fig28D_axis_feature_match_summary.png/pdf",
  "",
  "Interpretation:",
  "  This layer should be considered metabolome/lipidome support for glycosylation",
  "  substrate availability or precursor-state differences. It does not directly",
  "  measure glycan abundance. Strong claims require direct glycomic or glycoproteomic",
  "  validation, ideally in the CPTAC-AML glycosylation PTM data if accessible."
)
writeLines(readme, file.path(OUT_ROOT, "README_script28_outputs.txt"))

message_ts("Done. Output root:", OUT_ROOT)
}))

# ============================================================================
# Stage 32_blast_purity: Run blast-purity sensitivity analyses
# Original component: 32_cancers_revision_blast_purity_sensitivity.R
# ============================================================================
.aml_stage("32_blast_purity", "Run blast-purity sensitivity analyses", local({
# ==============================================================================
# 32_cancers_revision_blast_purity_sensitivity.R
# Cancers revision: assess whether subtype-associated glycosylation axes,
# especially the CBFB::MYH11 GAG/hyaluronan/ECM signal, are explained by blast
# percentage or non-leukemic admixture.
#
# Run from the GlycoBM project root after scripts 15 and 25.
# Inputs:
#   results/tables/BeatAML2_metadata_merged.tsv
#   results/literature_guided_axes/Targeted_glyco_axis_score_by_sample_BeatAML2.tsv
# Outputs:
#   results/revision_cancers/purity/*
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
suppressPackageStartupMessages({
  library(data.table)
})

out_dir <- "results/revision_cancers/purity"
safe_mkdir(out_dir)

meta_file <- "results/tables/BeatAML2_metadata_merged.tsv"
axis_file <- "results/literature_guided_axes/Targeted_glyco_axis_score_by_sample_BeatAML2.tsv"
if (!file.exists(meta_file)) stop("Missing ", meta_file, ". Run script 15 first.")
if (!file.exists(axis_file)) stop("Missing ", axis_file, ". Run script 25 first.")

meta <- fread(meta_file)
axis <- fread(axis_file)
if (!"sample_id" %in% names(meta) || !"sample_id" %in% names(axis)) stop("sample_id is required.")

numeric_percent <- function(x) {
  z <- trimws(as.character(x))
  z[z %in% c("", "NA", "N/A", "na", "unknown", "Unknown", ".")] <- NA_character_
  z <- gsub("%", "", z, fixed = TRUE)
  z <- gsub(",", ".", z, fixed = TRUE)
  suppressWarnings(v <- as.numeric(z))
  # Convert proportions to percentages only if all plausible finite values are <=1.
  fin <- v[is.finite(v)]
  if (length(fin) && max(fin, na.rm = TRUE) <= 1) v <- 100 * v
  v[v < 0 | v > 100] <- NA_real_
  v
}

# Audit every column whose name plausibly denotes marrow/peripheral blast burden.
candidate_cols <- grep("blast|leukemic.*cell|tumou?r.*purity|sample.*purity|marrow.*percent|bm.*percent",
                       names(meta), ignore.case = TRUE, value = TRUE)
if (!length(candidate_cols)) {
  stop("No blast-percentage/purity column was found in BeatAML2_metadata_merged.tsv. ",
       "Inspect beataml_wv1to4_clinical.xlsx and add the appropriate field before rerunning.")
}

audit <- rbindlist(lapply(candidate_cols, function(cc) {
  v <- numeric_percent(meta[[cc]])
  data.table(
    column = cc,
    n_nonmissing = sum(is.finite(v)),
    fraction_nonmissing = mean(is.finite(v)),
    min = suppressWarnings(min(v, na.rm = TRUE)),
    median = suppressWarnings(median(v, na.rm = TRUE)),
    max = suppressWarnings(max(v, na.rm = TRUE)),
    n_unique = uniqueN(v[is.finite(v)])
  )
}), fill = TRUE)
audit[!is.finite(min), `:=`(min = NA_real_, median = NA_real_, max = NA_real_)]
audit <- audit[order(-n_nonmissing, -n_unique)]
safe_fwrite(audit, file.path(out_dir, "BeatAML2_blast_purity_candidate_columns.tsv"))

# Prefer marrow/blast fields, then the best-covered remaining candidate.
preferred <- audit[grepl("bone.*marrow|marrow|bm", column, ignore.case = TRUE) & n_unique >= 3]
if (!nrow(preferred)) preferred <- audit[n_unique >= 3]
if (!nrow(preferred)) stop("Candidate purity columns exist but none contains usable numeric variation; see audit output.")
purity_col <- preferred$column[1]

pur <- copy(meta[, .(sample_id, blast_percent = numeric_percent(get(purity_col)))])
pur <- pur[, .(blast_percent = blast_percent[which.max(is.finite(blast_percent))]), by = sample_id]
pur[, blast_source_column := purity_col]
safe_fwrite(pur, file.path(out_dir, "BeatAML2_blast_percentage_by_sample.tsv"))

# Avoid duplicate metadata columns already carried by the axis file.
d <- merge(axis[, .(sample_id, axis_id, axis_label, axis_score,
                    matched_normal_cell_type = if ("matched_normal_cell_type" %in% names(axis)) matched_normal_cell_type else NA_character_)],
           pur, by = "sample_id", all.x = TRUE)
label_cols <- intersect(c("fusion_CBFB_MYH11", "fusion_RUNX1_RUNX1T1", "fusion_PML_RARA",
                          "mut_NPM1", "mut_FLT3", "mut_CEBPA", "mut_KIT"), names(meta))
d <- merge(d, unique(meta[, c("sample_id", label_cols), with = FALSE], by = "sample_id"),
           by = "sample_id", all.x = TRUE)

as_binary <- function(x) as.integer(as.logical(x) %in% TRUE)
for (cc in label_cols) d[, (cc) := as_binary(get(cc))]

hc3_coefs <- function(fit) {
  sm <- summary(fit)$coefficients
  out <- data.table(term = rownames(sm), estimate = sm[, 1], std_error = sm[, 2],
                    statistic = sm[, 3], p_value = sm[, 4], se_type = "ordinary")
  if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
    # HC3 can become undefined when a sparse matched-state category has unit
    # leverage. Prefer HC3, but fall back to HC1 and then ordinary model-based
    # inference rather than writing an all-NA inferential table.
    for (robust_type in c("HC3", "HC1")) {
      z <- tryCatch(
        lmtest::coeftest(fit, vcov. = sandwich::vcovHC(fit, type = robust_type)),
        error = function(e) NULL
      )
      if (!is.null(z) && nrow(z) && all(is.finite(z[, 2])) && all(is.finite(z[, 4]))) {
        out <- data.table(term = rownames(z), estimate = z[, 1], std_error = z[, 2],
                          statistic = z[, 3], p_value = z[, 4], se_type = robust_type)
        break
      }
    }
  }
  out
}

run_one <- function(dt, label_col) {
  dd <- copy(dt[is.finite(axis_score) & is.finite(blast_percent) & !is.na(get(label_col))])
  if (nrow(dd) < 20 || sum(dd[[label_col]] == 1) < 3 || sum(dd[[label_col]] == 0) < 10) return(NULL)
  dd[, blast_percent_10 := blast_percent / 10]

  # Main adjustment: subtype and blast burden, with matched normal state as a
  # fixed effect when estimable. The subtype coefficient is the requested
  # purity-adjusted sensitivity estimate.
  use_match <- uniqueN(dd$matched_normal_cell_type[!is.na(dd$matched_normal_cell_type)]) >= 2
  f <- if (use_match) {
    as.formula(paste("axis_score ~", label_col, "+ blast_percent_10 + factor(matched_normal_cell_type)"))
  } else {
    as.formula(paste("axis_score ~", label_col, "+ blast_percent_10"))
  }
  fit <- lm(f, data = dd)
  co <- hc3_coefs(fit)
  co[, `:=`(axis_id = dd$axis_id[1], axis_label = dd$axis_label[1], label_col = label_col,
             n = nrow(dd), n_positive = sum(dd[[label_col]] == 1), n_negative = sum(dd[[label_col]] == 0),
             purity_column = purity_col, model_includes_matched_state = use_match,
             adjusted_r_squared = summary(fit)$adj.r.squared)]

  # High-purity subset analysis. Thresholds are prespecified and reported
  # together to avoid selecting a favorable cutoff.
  hp <- rbindlist(lapply(c(60, 70, 80), function(th) {
    z <- dd[blast_percent >= th]
    x <- z[get(label_col) == 1, axis_score]
    y <- z[get(label_col) == 0, axis_score]
    data.table(axis_id = dd$axis_id[1], axis_label = dd$axis_label[1], label_col = label_col,
               threshold = th, n = nrow(z), n_positive = length(x), n_negative = length(y),
               median_positive = median(x, na.rm = TRUE), median_negative = median(y, na.rm = TRUE),
               delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
               p_value = if (length(x) >= 3 && length(y) >= 10) tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_) else NA_real_)
  }), fill = TRUE)
  list(coef = co, high_purity = hp)
}

jobs <- CJ(axis_id = unique(d$axis_id), label_col = label_cols)
ans <- lapply(seq_len(nrow(jobs)), function(i) run_one(d[axis_id == jobs$axis_id[i]], jobs$label_col[i]))
coef_dt <- rbindlist(lapply(ans, `[[`, "coef"), fill = TRUE)
hp_dt <- rbindlist(lapply(ans, `[[`, "high_purity"), fill = TRUE)

if (nrow(coef_dt)) {
  coef_dt[, fdr := p.adjust(p_value, method = "BH"), by = .(label_col, term)]
  setcolorder(coef_dt, c("axis_id", "axis_label", "label_col", "term", "estimate", "std_error", "statistic", "p_value", "fdr"))
}
if (nrow(hp_dt)) hp_dt[, fdr := p.adjust(p_value, method = "BH"), by = .(label_col, threshold)]

safe_fwrite(coef_dt, file.path(out_dir, "BeatAML2_axis_associations_adjusted_for_blast_percentage.tsv"))
safe_fwrite(hp_dt, file.path(out_dir, "BeatAML2_axis_associations_high_purity_subsets.tsv"))

focus_coef <- coef_dt[
  axis_id == "GAG_HA_ECM_NICHE_AXIS" & label_col == "fusion_CBFB_MYH11" &
    term %in% c("fusion_CBFB_MYH11", "blast_percent_10"),
  .(analysis = "blast_adjusted_linear_model", axis_id, axis_label, label_col,
    term, estimate, std_error, statistic, p_value, fdr, se_type, n,
    n_positive, n_negative, purity_column, model_includes_matched_state,
    adjusted_r_squared, threshold = NA_real_, median_positive = NA_real_,
    median_negative = NA_real_, delta_median = NA_real_)
]
focus_hp <- hp_dt[
  axis_id == "GAG_HA_ECM_NICHE_AXIS" & label_col == "fusion_CBFB_MYH11",
  .(analysis = "high_purity_subset", axis_id, axis_label, label_col,
    term = NA_character_, estimate = NA_real_, std_error = NA_real_,
    statistic = NA_real_, p_value, fdr, se_type = NA_character_, n,
    n_positive, n_negative, purity_column = NA_character_,
    model_includes_matched_state = NA, adjusted_r_squared = NA_real_,
    threshold, median_positive, median_negative, delta_median)
]
focus <- rbindlist(list(focus_coef, focus_hp), use.names = TRUE, fill = TRUE)
safe_fwrite(focus, file.path(out_dir, "CBFB_MYH11_GAG_ECM_purity_sensitivity_focus.tsv"))

manifest <- data.table(
  output = c("BeatAML2_blast_purity_candidate_columns.tsv", "BeatAML2_blast_percentage_by_sample.tsv",
             "BeatAML2_axis_associations_adjusted_for_blast_percentage.tsv",
             "BeatAML2_axis_associations_high_purity_subsets.tsv", "CBFB_MYH11_GAG_ECM_purity_sensitivity_focus.tsv")
)
# data.table() does not make a newly created column available to another
# argument in the same constructor call. Add the derived path afterwards.
manifest[, path := file.path(out_dir, output)]
safe_fwrite(manifest, file.path(out_dir, "script32_output_manifest.tsv"))
message_ts("Cancers purity sensitivity complete. Blast field: ", purity_col)
}))

# ============================================================================
# Stage 33_locked_tcga: Run locked TCGA classifier consistency checks
# Original component: 33_cancers_revision_locked_tcga_classifier_validation.R
# ============================================================================
.aml_stage("33_locked_tcga", "Run locked TCGA classifier consistency checks", local({
# ==============================================================================
# 33_cancers_revision_locked_tcga_classifier_validation.R
# Cancers revision: train module-residual elastic-net classifiers exclusively
# in BeatAML2 and apply them unchanged to TCGA-LAML.
#
# This is an external validation analysis, not a refit in TCGA. All imputation,
# centering, scaling, feature filtering, coefficients and lambda are estimated
# in BeatAML2 only. TCGA labels are used only for evaluation.
#
# Run from the GlycoBM project root after scripts 19, 20, 21 and 22b.
# ==============================================================================
# Helper source call omitted: helper code is embedded in this file.
suppressPackageStartupMessages({
  library(data.table)
  library(glmnet)
})

set.seed(20261130)
out_dir <- "results/revision_cancers/tcga_locked_classifier"
safe_mkdir(out_dir)

beat_x_file <- "results/tables/BeatAML2_glyco_residuals_wide.tsv"
beat_m_file <- "results/tables/BeatAML2_metadata_merged.tsv"
tcga_x_file <- "results/tables/AML_TCGA_glyco_residuals_wide.tsv"
tcga_m_file <- "data/processed/tcga_laml_metadata.tsv"
for (f in c(beat_x_file, beat_m_file, tcga_x_file, tcga_m_file)) if (!file.exists(f)) stop("Missing ", f)

bx <- fread(beat_x_file); bm <- fread(beat_m_file)
tx <- fread(tcga_x_file); tm <- fread(tcga_m_file)

targets <- data.table(
  target = c("NPM1_mut", "FLT3_mut", "CEBPA_mut", "RUNX1_mut", "TP53_mut",
             "CBFB_MYH11", "PML_RARA", "RUNX1_RUNX1T1", "KMT2A"),
  label_col = c("mut_NPM1", "mut_FLT3", "mut_CEBPA", "mut_RUNX1", "mut_TP53",
                "fusion_CBFB_MYH11", "fusion_PML_RARA", "fusion_RUNX1_RUNX1T1", "fusion_KMT2A")
)

nonfeatures <- c("sample_id", "patient_id", "matched_normal_cell_type", "matched_normal_correlation",
                 "second_best_correlation", "match_margin")
features <- intersect(setdiff(names(bx), nonfeatures), setdiff(names(tx), nonfeatures))
features <- features[vapply(features, function(cc) is.numeric(bx[[cc]]) && is.numeric(tx[[cc]]), logical(1))]
if (length(features) < 3) stop("Fewer than three shared module-residual features were found.")

prepare_train <- function(dt, feats) {
  x <- as.matrix(dt[, ..feats]); storage.mode(x) <- "double"
  med <- apply(x, 2, median, na.rm = TRUE); med[!is.finite(med)] <- 0
  for (j in seq_len(ncol(x))) x[!is.finite(x[, j]), j] <- med[j]
  mu <- colMeans(x); sig <- apply(x, 2, sd); sig[!is.finite(sig) | sig == 0] <- 1
  z <- sweep(sweep(x, 2, mu, "-"), 2, sig, "/")
  list(x = z, median = med, mean = mu, sd = sig)
}
apply_train_transform <- function(dt, feats, pp) {
  x <- as.matrix(dt[, ..feats]); storage.mode(x) <- "double"
  for (j in seq_len(ncol(x))) x[!is.finite(x[, j]), j] <- pp$median[j]
  sweep(sweep(x, 2, pp$mean, "-"), 2, pp$sd, "/")
}

auc_rank <- function(y, p) {
  keep <- !is.na(y) & is.finite(p); y <- as.integer(y[keep]); p <- p[keep]
  np <- sum(y == 1); nn <- sum(y == 0); if (!np || !nn) return(NA_real_)
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1]) - np * (np + 1) / 2) / (np * nn)
}
average_precision <- function(y, p) {
  keep <- !is.na(y) & is.finite(p); y <- as.integer(y[keep]); p <- p[keep]
  if (length(unique(y)) < 2) return(NA_real_)
  o <- order(p, decreasing = TRUE); y <- y[o]
  tp <- cumsum(y == 1); fp <- cumsum(y == 0)
  rec <- tp / sum(y == 1); prec <- tp / pmax(tp + fp, 1)
  sum(c(rec[1], diff(rec)) * prec, na.rm = TRUE)
}
bootstrap_ci <- function(y, p, B = 2000) {
  n <- length(y)
  z <- rbindlist(lapply(seq_len(B), function(i) {
    ii <- sample.int(n, n, replace = TRUE); yy <- y[ii]; pp <- p[ii]
    if (length(unique(yy[!is.na(yy)])) < 2) return(data.table(auc = NA_real_, pr_auc = NA_real_))
    data.table(auc = auc_rank(yy, pp), pr_auc = average_precision(yy, pp))
  }))
  data.table(auc_lcl = quantile(z$auc, .025, na.rm = TRUE), auc_ucl = quantile(z$auc, .975, na.rm = TRUE),
             pr_auc_lcl = quantile(z$pr_auc, .025, na.rm = TRUE), pr_auc_ucl = quantile(z$pr_auc, .975, na.rm = TRUE))
}
perm_test <- function(y, p, B = 5000) {
  oa <- auc_rank(y, p); op <- average_precision(y, p)
  na <- np <- numeric(B)
  for (i in seq_len(B)) { yy <- sample(y); na[i] <- auc_rank(yy, p); np[i] <- average_precision(yy, p) }
  data.table(auc_perm_p = (1 + sum(na >= oa, na.rm = TRUE))/(B + 1),
             pr_auc_perm_p = (1 + sum(np >= op, na.rm = TRUE))/(B + 1), n_permutations = B)
}

# Merge IDs conservatively. TCGA residual files may use aliquot/sample barcodes,
# whereas metadata can be sample- or patient-level.
bx <- merge(bx, unique(bm, by = "sample_id"), by = "sample_id", all.x = TRUE, suffixes = c("", ".meta"))
tx[, patient_id := substr(sample_id, 1, 12)]
if (!"patient_id" %in% names(tm)) {
  if ("sample_id" %in% names(tm)) tm[, patient_id := substr(sample_id, 1, 12)] else stop("TCGA metadata lacks sample_id/patient_id.")
}
tx <- merge(tx, unique(tm, by = "patient_id"), by = "patient_id", all.x = TRUE, suffixes = c("", ".meta"))

pred_all <- list(); metric_all <- list(); coef_all <- list(); audit_all <- list()
for (i in seq_len(nrow(targets))) {
  target <- targets$target[i]; lab <- targets$label_col[i]
  if (!lab %in% names(bx) || !lab %in% names(tx)) next
  bd <- bx[!is.na(get(lab))]; td <- tx[!is.na(get(lab))]
  by <- as.integer(as.logical(bd[[lab]]) %in% TRUE)
  ty <- as.integer(as.logical(td[[lab]]) %in% TRUE)
  audit_all[[length(audit_all)+1L]] <- data.table(target, label_col = lab,
    beat_n = length(by), beat_positive = sum(by), beat_negative = sum(by == 0),
    tcga_n = length(ty), tcga_positive = sum(ty), tcga_negative = sum(ty == 0),
    n_shared_features = length(features))
  if (sum(by) < 10 || sum(by == 0) < 20 || sum(ty) < 3 || sum(ty == 0) < 10) next

  pp <- prepare_train(bd, features); xtrain <- pp$x
  xtest <- apply_train_transform(td, features, pp)
  nfolds <- min(5, sum(by), sum(by == 0))
  foldid <- integer(length(by))
  pos <- sample(which(by == 1)); neg <- sample(which(by == 0))
  foldid[pos] <- rep(seq_len(nfolds), length.out = length(pos))
  foldid[neg] <- rep(seq_len(nfolds), length.out = length(neg))
  cv <- cv.glmnet(xtrain, by, family = "binomial", alpha = .5, foldid = foldid,
                  type.measure = "auc", standardize = FALSE)
  fit <- glmnet(xtrain, by, family = "binomial", alpha = .5,
                lambda = cv$lambda.1se, standardize = FALSE)
  p <- as.numeric(predict(fit, newx = xtest, type = "response"))
  pred_all[[length(pred_all)+1L]] <- data.table(target, label_col = lab,
    sample_id = td$sample_id, patient_id = td$patient_id, y_true = ty, y_pred = p)
  ci <- bootstrap_ci(ty, p); pm <- perm_test(ty, p)
  metric_all[[length(metric_all)+1L]] <- cbind(data.table(target, label_col = lab,
    feature_set = "shared_module_residuals_locked", n = length(ty), n_positive = sum(ty), n_negative = sum(ty == 0),
    prevalence = mean(ty), roc_auc = auc_rank(ty, p), pr_auc = average_precision(ty, p),
    lambda_1se = cv$lambda.1se), ci, pm)
  co <- as.matrix(coef(fit)); coef_all[[length(coef_all)+1L]] <- data.table(target, label_col = lab,
    feature = rownames(co), coefficient = as.numeric(co[,1]), lambda_1se = cv$lambda.1se)
}

pred <- rbindlist(pred_all, fill = TRUE); metrics <- rbindlist(metric_all, fill = TRUE)
coefs <- rbindlist(coef_all, fill = TRUE); audit <- rbindlist(audit_all, fill = TRUE)
safe_fwrite(audit, file.path(out_dir, "TCGA_locked_classifier_class_size_audit.tsv"))
safe_fwrite(pred, file.path(out_dir, "TCGA_locked_classifier_predictions.tsv"))
safe_fwrite(metrics, file.path(out_dir, "TCGA_locked_classifier_performance.tsv"))
safe_fwrite(coefs, file.path(out_dir, "BeatAML2_locked_classifier_coefficients.tsv"))
safe_fwrite(data.table(feature = features), file.path(out_dir, "locked_shared_module_features.tsv"))
safe_fwrite(data.table(output = c("TCGA_locked_classifier_class_size_audit.tsv", "TCGA_locked_classifier_predictions.tsv",
                                  "TCGA_locked_classifier_performance.tsv", "BeatAML2_locked_classifier_coefficients.tsv",
                                  "locked_shared_module_features.tsv")),
            file.path(out_dir, "script33_output_manifest.tsv"))
message_ts("Locked TCGA classifier validation complete.")
}))

# ============================================================================
# Stage 34_corrected_panels: Generate reviewer-safe figure panes
# Original component: 34_cancers_revision_regenerate_corrected_figure_panes.R
# ============================================================================
.aml_stage("34_corrected_panels", "Generate reviewer-safe figure panes", local({
# 34_cancers_revision_regenerate_corrected_figure_panes.R
# Cancers revision patch: reviewer-safe terminology for regenerated figure panes.
# This script preserves all numerical analyses and changes only plot wording,
# standardized gene labels, output names, and the interpretation manifest.
# Unified NPG-style panel generator for the GlycoBM AML manuscript
# v5 patch: removes visible panel labels/tags such as 1A, 2A, S1A, etc.; filenames and manifests retain panel IDs.
# v4 patch: robust factor levels and manual point shapes; fixes duplicated factor-level errors.
# v3 goals:
#   - remove large/tall titles, subtitles, and “Suggested use ...” captions
#   - harmonize main and supplementary panes in one visual language
#   - label every pane according to the current figure plan
#   - use larger fonts and the ggsci NPG palette throughout
#   - keep GlycoMaple pathway panels separate (handled by script 30)

options(stringsAsFactors = FALSE)

pkg_needed <- c(
  "data.table", "ggplot2", "ggsci", "patchwork", "dplyr", "tidyr",
  "stringr", "forcats", "scales", "grid", "gridExtra"
)
install_if_missing <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
}
install_if_missing(pkg_needed)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggsci)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(scales)
  library(grid)
  library(gridExtra)
})

ROOT <- getwd()
OUT_DIR <- file.path("results", "cancers_revision_panels_v6")
FIG_MAIN_DIR <- file.path(OUT_DIR, "main_figures")
FIG_SUPP_DIR <- file.path(OUT_DIR, "supplementary_figures")
TAB_DIR <- file.path(OUT_DIR, "tables")
META_DIR <- file.path(OUT_DIR, "metadata")
DIRS <- c(OUT_DIR, FIG_MAIN_DIR, FIG_SUPP_DIR, TAB_DIR, META_DIR)
invisible(lapply(DIRS, dir.create, recursive = TRUE, showWarnings = FALSE))

npg_cols <- ggsci::pal_npg("nrc")(10)

log_message <- function(...) {
  txt <- paste(...)
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", txt, "\n")
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  min(x, na.rm = TRUE)
}

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  max(x, na.rm = TRUE)
}

short_axis <- function(x) {
  x <- gsub("lipidone", "lipidome", x, ignore.case = TRUE)
  x <- gsub("glycolbiology", "glycobiology", x, ignore.case = TRUE)
  x <- gsub("CD43/SPN ", "CD43 ", x)
  x <- gsub("Fucosylation/sLeX/E-selectin marrow-niche axis", "sLeX / E-selectin niche", x, fixed = TRUE)
  x <- gsub("FLT3/KIT N-glycan maturation and drug-vulnerability axis", "FLT3/KIT N-glycan axis", x, fixed = TRUE)
  x <- gsub("ST3GAL4/Siglec-9 N-sialoglycan immune-evasion axis", "ST3GAL4 / Siglec-9 axis", x, fixed = TRUE)
  x <- gsub("CD43 sialomucin glyco-immune barrier axis", "CD43 barrier axis", x, fixed = TRUE)
  x <- gsub("CD43/SPN sialomucin glyco-immune barrier axis", "CD43 barrier axis", x, fixed = TRUE)
  x <- gsub("GAG/hyaluronan ECM and marrow-niche remodeling axis", "ECM / hyaluronan axis", x, fixed = TRUE)
  x <- gsub("Ganglioside/glycosphingolipid and ceramide axis", "Ganglioside / ceramide axis", x, fixed = TRUE)
  x <- gsub("Methyl/acetyl regulatory metabolism axis", "Methyl-acetyl metabolism", x, fixed = TRUE)
  x <- gsub("GDP-fucose / fucosylation substrate axis", "GDP-fucose axis", x, fixed = TRUE)
  x
}

standardize_gene <- function(x) {
  x <- as.character(x)
  x[x == "XYL1"] <- "XYLT1"
  x[x == "B3GNTS"] <- "B3GNT5"
  x
}

pretty_group <- function(x) {
  x <- gsub("fusion_", "", x)
  x <- gsub("mut_", "", x)
  x <- gsub("_", "::", x)
  x <- gsub("FLT3::ITD", "FLT3-ITD", x, fixed = TRUE)
  x
}


make_unique_levels <- function(x) {
  x <- as.character(x)
  unique(x[!is.na(x) & nzchar(x)])
}

shape_values <- c(16, 17, 15, 18, 3, 4, 8, 7, 9, 10, 11, 12)


panel_theme <- function(base_size = 15) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.tag = element_blank(),
      plot.tag.position = c(0, 1),
      legend.title = element_text(face = "bold", size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      axis.title = element_text(face = "bold", size = base_size),
      axis.text = element_text(color = "black", size = base_size - 1),
      strip.text = element_text(face = "bold", size = base_size),
      strip.background = element_rect(fill = alpha(npg_cols[1], 0.10), color = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey88", linewidth = 0.30),
      plot.margin = margin(12, 12, 12, 12)
    )
}

panelize <- function(p, tag = NULL, base_size = 15) {
  # v5: keep panel IDs in file names/manifests, but do not print visible labels on panes.
  p +
    labs(tag = NULL, title = NULL, subtitle = NULL, caption = NULL) +
    panel_theme(base_size = base_size)
}

save_panel <- function(p, stem, which = c("main", "supplementary"), width = 10, height = 7) {
  which <- match.arg(which)
  dir_use <- if (which == "main") FIG_MAIN_DIR else FIG_SUPP_DIR
  ggsave(file.path(dir_use, paste0(stem, ".png")), p, width = width, height = height, dpi = 400, bg = "white")
  ggsave(file.path(dir_use, paste0(stem, ".pdf")), p, width = width, height = height, device = grDevices::pdf, bg = "white")
}

read_tsv_any <- function(paths) {
  for (p in paths) {
    if (grepl("::", p, fixed = TRUE)) {
      parts <- strsplit(p, "::", fixed = TRUE)[[1]]
      zip_file <- parts[1]
      inner <- parts[2]
      if (file.exists(zip_file)) {
        log_message("Reading from zip:", zip_file, "::", inner)
        return(as.data.table(read.delim(unz(zip_file, inner), sep = "\t", check.names = FALSE)))
      }
    } else if (file.exists(p)) {
      log_message("Reading:", p)
      return(fread(p))
    }
  }
  NULL
}

# -----------------------------
# Locate core inputs
# -----------------------------
beat_axis <- read_tsv_any(c(
  file.path("results", "literature_guided_axes", "Targeted_glyco_axis_score_subtype_tests_BeatAML2.tsv"),
  "script25_literature_guided_outputs.zip::results/literature_guided_axes/Targeted_glyco_axis_score_subtype_tests_BeatAML2.tsv"
))

beat_corr <- read_tsv_any(c(
  file.path("results", "literature_guided_axes", "Targeted_glyco_axis_module_correlations_BeatAML2.tsv"),
  "script25_literature_guided_outputs.zip::results/literature_guided_axes/Targeted_glyco_axis_module_correlations_BeatAML2.tsv"
))

beat_gene <- read_tsv_any(c(
  file.path("results", "literature_guided_axes", "Targeted_glyco_gene_residual_subtype_tests_BeatAML2.tsv"),
  "script25_literature_guided_outputs.zip::results/literature_guided_axes/Targeted_glyco_gene_residual_subtype_tests_BeatAML2.tsv"
))

tcga_axis_meth <- read_tsv_any(c(
  file.path("results", "tcga_methylation_glycome", "tables", "TCGA_LAML_axis_methylation_subtype_tests.tsv"),
  "tcga_methylation_glycome.zip::tcga_methylation_glycome/tables/TCGA_LAML_axis_methylation_subtype_tests.tsv"
))

tcga_axis_expr <- read_tsv_any(c(
  file.path("results", "tcga_methylation_glycome", "tables", "TCGA_LAML_axis_expression_residual_subtype_tests.tsv"),
  "tcga_methylation_glycome.zip::tcga_methylation_glycome/tables/TCGA_LAML_axis_expression_residual_subtype_tests.tsv"
))

tcga_priority_hits <- read_tsv_any(c(
  file.path("results", "tcga_methylation_glycome", "tables", "TCGA_LAML_methylation_supported_priority_hits.tsv"),
  file.path("tcga_methylation_interpretation", "TCGA_methylation_manuscript_candidate_hits.tsv"),
  "tcga_methylation_glycome.zip::tcga_methylation_glycome/tables/TCGA_LAML_methylation_supported_priority_hits.tsv"
))

echroma_axis <- read_tsv_any(c(
  file.path("eCHROMA_metabolome_interpretation", "tables", "eCHROMA_axis_summary_with_fractions.tsv"),
  file.path("results", "eCHROMA_glycome_chromatin", "eCHROMA_core_glycome_axis_summary.tsv"),
  file.path("eCHROMA_glycome_chromatin", "eCHROMA_core_glycome_axis_summary.tsv"),
  "eCHROMA_glycome_chromatin.zip::eCHROMA_glycome_chromatin/eCHROMA_core_glycome_axis_summary.tsv"
))

echroma_candidates <- read_tsv_any(c(
  file.path("eCHROMA_metabolome_interpretation", "tables", "Focused_manuscript_regulatory_candidates_eCHROMA_methylation.tsv"),
  file.path("eCHROMA_metabolome_interpretation", "tables", "Integrated_eCHROMA_TCGA_methylation_core_glycome_support.tsv"),
  file.path("results", "eCHROMA_metabolome_interpretation", "tables", "Focused_manuscript_regulatory_candidates_eCHROMA_methylation.tsv"),
  file.path("results", "eCHROMA_metabolome_interpretation", "tables", "Integrated_eCHROMA_TCGA_methylation_core_glycome_support.tsv")
))

met_axis <- read_tsv_any(c(
  file.path("results", "metabolome_glycome_axis", "tables", "Metabolome_glycome_axis_subtype_tests.tsv"),
  "metabolome_glycome_axis(3).zip::metabolome_glycome_axis/tables/Metabolome_glycome_axis_subtype_tests.tsv",
  "metabolome_glycome_axis(2).zip::metabolome_glycome_axis/tables/Metabolome_glycome_axis_subtype_tests.tsv"
))

met_feat <- read_tsv_any(c(
  file.path("results", "metabolome_glycome_axis", "tables", "Metabolome_glycome_feature_subtype_tests.tsv"),
  "metabolome_glycome_axis(3).zip::metabolome_glycome_axis/tables/Metabolome_glycome_feature_subtype_tests.tsv",
  "metabolome_glycome_axis(2).zip::metabolome_glycome_axis/tables/Metabolome_glycome_feature_subtype_tests.tsv"
))

# -----------------------------
# Support-table preparation
# -----------------------------
prepare_tcga_priority_summary <- function(dt) {
  if (is.null(dt)) return(NULL)
  df <- as.data.table(dt)
  if ("n_genes" %in% names(df) && "max_abs_rho" %in% names(df)) {
    if (!"axis_label" %in% names(df) && "axis_label_short" %in% names(df)) df[, axis_label := axis_label_short]
    return(unique(df))
  }
  if (!"axis_id" %in% names(df)) return(NULL)
  if (!"axis_label" %in% names(df)) df[, axis_label := axis_id]
  if (!"regulatory_support_tier" %in% names(df)) df[, regulatory_support_tier := "Support"]
  if (!"gene" %in% names(df)) df[, gene := paste0("row_", .I)]
  if (!"cor_fdr" %in% names(df)) df[, cor_fdr := NA_real_]
  if (!"spearman_rho" %in% names(df)) df[, spearman_rho := NA_real_]

  out <- df[, .(
    n_rows = .N,
    n_genes = uniqueN(gene),
    genes = paste(sort(unique(gene)), collapse = "; "),
    best_cor_fdr = safe_min(cor_fdr),
    max_abs_rho = safe_max(abs(spearman_rho))
  ), by = .(axis_id, axis_label, regulatory_support_tier)]
  out[]
}

tcga_priority_axis <- prepare_tcga_priority_summary(tcga_priority_hits)

# -----------------------------
# Generic plot helpers
# -----------------------------
heatmap_signed <- function(df, x, y, fill, tag, stem, which = "main",
                           low = npg_cols[1], high = npg_cols[2], midpoint = 0,
                           fill_label = NULL, width = 10, height = 7,
                           base_size = 15) {
  if (is.null(fill_label)) fill_label <- fill
  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]], fill = .data[[fill]])) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = alpha(low, 0.95), mid = "white", high = alpha(high, 0.95), midpoint = midpoint, name = fill_label) +
    labs(x = NULL, y = NULL) +
    theme(panel.grid = element_blank())
  p <- panelize(p, tag = tag, base_size = base_size) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1), legend.position = "right")
  save_panel(p, stem, which = which, width = width, height = height)
}

# -----------------------------
# Figure 1 panes
# -----------------------------
make_fig1A_workflow <- function() {
  steps <- data.frame(
    x = c(1, 3.2, 5.4, 7.6, 9.8, 12.0, 14.2, 16.4),
    y = c(3, 3, 3, 3, 3, 3, 3, 3),
    step = c(
      "Normal BM atlas",
      "BeatAML2 discovery",
      "Literature-guided axes",
      "TCGA consistency",
      "TCGA methylation annotation",
      "eCHROMA chromatin annotation",
      "CPTAC metabolic context",
      "Integrated candidate axes"
    ),
    detail = c(
      "reference states",
      "subtype associations",
      "core axes",
      "cross-cohort assessment",
      "promoter concordance",
      "supportive SE / DEG / DAR",
      "precursor and lipid context",
      "supportive synthesis"
    ),
    class = c("Reference", "Discovery", "Discovery", "Consistency", "Supportive annotation", "Supportive annotation", "Supportive annotation", "Synthesis"),
    stringsAsFactors = FALSE
  )
  class_cols <- c(
    Reference = npg_cols[1],
    Discovery = npg_cols[2],
    Consistency = npg_cols[3],
    `Supportive annotation` = npg_cols[4],
    Synthesis = npg_cols[5]
  )
  arrows_df <- data.frame(x = steps$x[-nrow(steps)] + 0.62, xend = steps$x[-1] - 0.62, y = 3, yend = 3)

  p <- ggplot() +
    geom_segment(
      data = arrows_df,
      aes(x = x, xend = xend, y = y, yend = yend),
      arrow = arrow(length = unit(0.14, "inches"), type = "closed"),
      linewidth = 0.75, color = "grey35"
    ) +
    geom_label(
      data = steps,
      aes(x = x, y = y, fill = class, label = paste0(step, "\n", detail)),
      size = 4.3, linewidth = 0.25, label.padding = unit(0.20, "lines"), lineheight = 1.0
    ) +
    scale_fill_manual(values = class_cols, name = "Layer") +
    coord_cartesian(xlim = c(0, 17.4), ylim = c(2.2, 3.8), clip = "off") +
    theme_void(base_size = 16) +
    theme(
      plot.tag = element_blank(),
      plot.tag.position = c(0, 1),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 11),
      plot.margin = margin(12, 12, 12, 12)
    ) +
    labs(tag = NULL)
  save_panel(p, "Fig1A_workflow_multilayer", which = "main", width = 15.5, height = 4.6)
}

make_fig1B_design_schematic <- function() {
  nodes <- data.frame(
    x = c(1.6, 5.0, 8.4, 11.8, 15.2),
    y = c(3.6, 3.6, 3.6, 3.6, 3.6),
    block = c("Reference", "Discovery", "Cross-cohort assessment", "Supportive annotation", "Pathway projection"),
    detail = c(
      "normal BM atlas\ncell-state baseline",
      "BeatAML2\nsubtype-linked programs",
      "TCGA-LAML\nexpression consistency + methylation",
      "eCHROMA + CPTAC-AML\nchromatin + metabolic context",
      "GlycoMaple\nexpression-derived projections"
    ),
    fill = c(npg_cols[1], npg_cols[2], npg_cols[3], npg_cols[4], npg_cols[5]),
    stringsAsFactors = FALSE
  )
  arrows <- data.frame(x = nodes$x[-nrow(nodes)] + 1.05, xend = nodes$x[-1] - 1.05, y = 3.6, yend = 3.6)

  p <- ggplot() +
    geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend),
                 linewidth = 0.8, color = "grey40",
                 arrow = arrow(length = unit(0.14, "inches"), type = "closed")) +
    geom_label(data = nodes,
               aes(x = x, y = y, label = paste0(block, "\n", detail)),
               fill = nodes$fill, color = "black",
               size = 4.3, linewidth = 0.25, label.padding = unit(0.23, "lines"), lineheight = 1.02) +
    theme_void(base_size = 16) +
    theme(
      plot.tag = element_blank(),
      plot.tag.position = c(0, 1),
      plot.margin = margin(12, 12, 12, 12)
    ) +
    coord_cartesian(xlim = c(0.3, 16.6), ylim = c(3.0, 4.2), clip = "off") +
    labs(tag = NULL)
  save_panel(p, "Fig1B_design_discovery_validation_mechanistic_schematic", which = "main", width = 14.6, height = 4.4)
}

make_fig1C_discovery_heatmap <- function(top_sig = 10, top_axis = 8, tag = "2A", stem = "Fig2A_BeatAML2_axis_subtype_heatmap", which = "main") {
  if (is.null(beat_axis)) return(invisible(NULL))
  df <- as.data.table(beat_axis)
  df[, signature := if ("signature" %in% names(df)) as.character(signature) else pretty_group(signature_col)]
  df[, signature := pretty_group(signature)]
  df[, axis_label_short := short_axis(axis_label)]
  df[, score := sign(delta_median) * -log10(pmax(fdr, 1e-300))]
  keep_sig <- df[, .(best = safe_min(fdr)), by = signature][order(best)][1:min(top_sig, .N), signature]
  keep_axis <- df[, .(best = safe_min(fdr)), by = axis_label_short][order(best)][1:min(top_axis, .N), axis_label_short]
  df <- df[signature %in% keep_sig & axis_label_short %in% keep_axis]
  df[, signature := factor(signature, levels = rev(keep_sig))]
  df[, axis_label_short := factor(axis_label_short, levels = keep_axis)]
  heatmap_signed(df, x = "signature", y = "axis_label_short", fill = "score", fill_label = "Signed\n-log10(FDR)",
                 tag = tag, stem = stem, which = which, width = 9.8, height = 6.4)
}

make_fig1D_axis_module_heatmap <- function(top_axis = 8, tag = "2B", stem = "Fig2B_BeatAML2_axis_module_correlation_heatmap", which = "main") {
  if (is.null(beat_corr)) return(invisible(NULL))
  df <- as.data.table(beat_corr)
  df[, axis_label_short := short_axis(axis_label)]
  keep_axis <- df[, .(best = safe_max(abs(spearman_rho))), by = axis_label_short][order(-best)][1:min(top_axis, .N), axis_label_short]
  df <- df[axis_label_short %in% keep_axis]
  df[, module := factor(module, levels = unique(module))]
  df[, axis_label_short := factor(axis_label_short, levels = keep_axis)]
  heatmap_signed(df, x = "module", y = "axis_label_short", fill = "spearman_rho", fill_label = "Spearman\nrho",
                 tag = tag, stem = stem, which = which, width = 10.2, height = 6.5)
}

# -----------------------------
# Figure 2 panes
# -----------------------------
make_fig2A_tcga_expression <- function(top_sig = 10, top_axis = 8, tag = "3A", stem = "Fig3A_TCGA_axis_expression_heatmap", which = "main") {
  if (is.null(tcga_axis_expr)) return(invisible(NULL))
  df <- as.data.table(tcga_axis_expr)
  if (!"signature" %in% names(df) && "genomic_group" %in% names(df)) df[, signature := pretty_group(genomic_group)]
  if (!"signature" %in% names(df) && "signature_col" %in% names(df)) df[, signature := pretty_group(signature_col)]
  df[, signature := pretty_group(signature)]
  df[, axis_label_short := short_axis(axis_label)]
  if (!"delta_median" %in% names(df) && all(c("median_positive", "median_negative") %in% names(df))) df[, delta_median := median_positive - median_negative]
  df[, score := sign(delta_median) * -log10(pmax(fdr, 1e-300))]
  keep_sig <- df[, .(best = safe_min(fdr)), by = signature][order(best)][1:min(top_sig, .N), signature]
  keep_axis <- df[, .(best = safe_min(fdr)), by = axis_label_short][order(best)][1:min(top_axis, .N), axis_label_short]
  df <- df[signature %in% keep_sig & axis_label_short %in% keep_axis]
  df[, signature := factor(signature, levels = rev(keep_sig))]
  df[, axis_label_short := factor(axis_label_short, levels = keep_axis)]
  heatmap_signed(df, x = "signature", y = "axis_label_short", fill = "score", fill_label = "Signed\n-log10(FDR)",
                 tag = tag, stem = stem, which = which, width = 9.8, height = 6.4)
}

make_fig2B_tcga_methylation <- function(top_sig = 10, top_axis = 8, tag = "3B", stem = "Fig3B_TCGA_axis_methylation_heatmap", which = "main") {
  if (is.null(tcga_axis_meth)) return(invisible(NULL))
  df <- as.data.table(tcga_axis_meth)
  if (!"signature" %in% names(df) && "genomic_group" %in% names(df)) df[, signature := pretty_group(genomic_group)]
  if (!"signature" %in% names(df) && "signature_col" %in% names(df)) df[, signature := pretty_group(signature_col)]
  df[, signature := pretty_group(signature)]
  df[, axis_label_short := short_axis(axis_label)]
  if (!"delta_median" %in% names(df) && all(c("median_positive", "median_negative") %in% names(df))) df[, delta_median := median_positive - median_negative]
  df[, score := sign(delta_median) * -log10(pmax(fdr, 1e-300))]
  keep_sig <- df[, .(best = safe_min(fdr)), by = signature][order(best)][1:min(top_sig, .N), signature]
  keep_axis <- df[, .(best = safe_min(fdr)), by = axis_label_short][order(best)][1:min(top_axis, .N), axis_label_short]
  df <- df[signature %in% keep_sig & axis_label_short %in% keep_axis]
  df[, signature := factor(signature, levels = rev(keep_sig))]
  df[, axis_label_short := factor(axis_label_short, levels = keep_axis)]
  heatmap_signed(df, x = "signature", y = "axis_label_short", fill = "score", fill_label = "Signed\n-log10(FDR)",
                 tag = tag, stem = stem, which = which, width = 9.8, height = 6.4)
}

make_fig2C_tcga_support_bubble <- function(tag = "3C", stem = "Fig3C_TCGA_priority_methylation_support_bubble", which = "main") {
  if (is.null(tcga_priority_axis) || !nrow(tcga_priority_axis)) return(invisible(NULL))
  df <- copy(tcga_priority_axis)
  if ("gene" %in% names(df)) df[, gene := standardize_gene(gene)]
  df[, axis_label_short := short_axis(axis_label)]
  df[is.na(n_genes), n_genes := 0]
  df[is.na(max_abs_rho), max_abs_rho := 0]
  df[, tier_short := gsub("^Tier ([0-9]+):.*$", "Tier \\1", regulatory_support_tier)]
  df[tier_short == regulatory_support_tier, tier_short := str_trunc(regulatory_support_tier, 28)]
  df <- df[order(tier_short, -n_genes, best_cor_fdr)]
  keep_axis <- df[, .(max_genes = max(n_genes, na.rm = TRUE)), by = axis_label_short][order(-max_genes)][1:min(10, .N), axis_label_short]
  df <- df[axis_label_short %in% keep_axis]
  df[, axis_label_short := factor(axis_label_short, levels = rev(keep_axis))]
  p <- ggplot(df, aes(x = tier_short, y = axis_label_short)) +
    geom_point(aes(size = pmax(1, n_genes), color = max_abs_rho), alpha = 0.92) +
    scale_size_area(max_size = 13, name = "N genes") +
    scale_color_gradient(low = npg_cols[1], high = npg_cols[2], name = "Max |rho|") +
    labs(x = NULL, y = NULL)
  p <- panelize(p, tag = tag, base_size = 14) + theme(axis.text.x = element_text(angle = 28, hjust = 1))
  fwrite(df, file.path(TAB_DIR, paste0(stem, ".tsv")), sep = "\t")
  save_panel(p, stem, which = which, width = 11.4, height = 5.8)
}

make_fig2D_beat_gene_examples <- function(n_show = 18, tag = "2C", stem = "Fig2C_BeatAML2_top_gene_examples_dotplot", which = "main") {
  if (is.null(beat_gene)) return(invisible(NULL))
  df <- as.data.table(beat_gene)
  df[, gene := standardize_gene(gene)]
  df[, axis_label_short := short_axis(axis_label)]
  df[, signature := pretty_group(signature)]
  df <- df[order(fdr, -abs(delta_median))][1:min(n_show, .N)]
  df[, gene := factor(gene, levels = rev(make_unique_levels(gene)))]
  p <- ggplot(df, aes(x = delta_median, y = gene)) +
    geom_segment(aes(x = 0, xend = delta_median, y = gene, yend = gene), color = alpha("grey45", 0.65), linewidth = 0.8) +
    geom_point(aes(size = -log10(pmax(fdr, 1e-300)), color = axis_label_short, shape = signature), alpha = 0.95) +
    scale_color_manual(values = setNames(rep(npg_cols, length.out = uniqueN(df$axis_label_short)), unique(df$axis_label_short))) +
    scale_shape_manual(values = setNames(rep(shape_values, length.out = uniqueN(df$signature)), unique(df$signature))) +
    scale_size_continuous(range = c(2.5, 7.8), name = "-log10(FDR)") +
    labs(x = "Delta median expression residual", y = NULL, color = "Axis", shape = "Subtype")
  p <- panelize(p, tag = tag, base_size = 14)
  save_panel(p, stem, which = which, width = 11.0, height = 7.2)
}

# -----------------------------
# Figure 3 panes
# -----------------------------
make_fig3A_echroma_axis <- function(tag = "4A", stem = "Fig4A_eCHROMA_axis_support_heatmap", which = "main") {
  if (is.null(echroma_axis)) return(invisible(NULL))
  df <- as.data.table(echroma_axis)
  if (all(c("Axis", "N_with_superenhancer", "N_with_DEG_hit", "N_with_DAR_hit") %in% names(df))) {
    long <- melt(
      df,
      id.vars = c("Axis", "N_genes_in_axis"),
      measure.vars = c("N_with_superenhancer", "N_with_DEG_hit", "N_with_DAR_hit"),
      variable.name = "evidence_class",
      value.name = "n_hits"
    )
    long[, axis_label_short := short_axis(gsub("_", " ", Axis))]
    long[, evidence_class := factor(evidence_class,
                                    levels = c("N_with_superenhancer", "N_with_DEG_hit", "N_with_DAR_hit"),
                                    labels = c("Super-enhancer", "DEG", "DAR"))]
    p <- ggplot(long, aes(x = evidence_class, y = fct_rev(axis_label_short), fill = n_hits)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = n_hits), size = 4.0, fontface = "bold") +
      scale_fill_gradient(low = "white", high = npg_cols[3], name = "Gene hits") +
      labs(x = NULL, y = NULL)
    p <- panelize(p, tag = tag, base_size = 15) + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 22, hjust = 1))
    save_panel(p, stem, which = which, width = 9.8, height = 6.0)
  }
}

make_fig3B_echroma_candidates <- function(n_show = 20, tag = "4B", stem = "Fig4B_eCHROMA_integrated_candidate_dotplot", which = "main") {
  if (is.null(echroma_candidates)) return(invisible(NULL))
  df <- as.data.table(echroma_candidates)
  if (!all(c("Gene", "chromatin_score") %in% names(df))) return(invisible(NULL))
  df[, Gene := standardize_gene(Gene)]
  if (!"N_DAR_hits" %in% names(df)) df[, N_DAR_hits := 1]
  if (!"integrated_evidence_label" %in% names(df)) df[, integrated_evidence_label := "Integrated"]
  df <- df[order(-chromatin_score, -N_DAR_hits)][1:min(n_show, .N)]
  df[, Gene := factor(Gene, levels = rev(make_unique_levels(Gene)))]
  color_levels <- unique(df$integrated_evidence_label)
  color_map <- setNames(rep(npg_cols, length.out = length(color_levels)), color_levels)
  p <- ggplot(df, aes(x = chromatin_score, y = Gene)) +
    geom_segment(aes(x = 0, xend = chromatin_score, y = Gene, yend = Gene), linewidth = 0.9, color = alpha("grey40", 0.55)) +
    geom_point(aes(size = pmax(1, N_DAR_hits), color = integrated_evidence_label), alpha = 0.95) +
    scale_color_manual(values = color_map, name = "Concordant support") +
    scale_size_continuous(range = c(2.5, 8), name = "DAR hits") +
    labs(x = "Chromatin annotation score", y = NULL)
  p <- panelize(p, tag = tag, base_size = 14)
  save_panel(p, stem, which = which, width = 10.8, height = 7.0)
}

make_fig3C_echroma_focus_heatmap <- function(n_show = 12, tag = "4C", stem = "Fig4C_eCHROMA_focus_gene_evidence_heatmap", which = "main") {
  if (is.null(echroma_candidates)) return(invisible(NULL))
  df <- as.data.table(echroma_candidates)
  if (!all(c("Gene", "chromatin_score") %in% names(df))) return(invisible(NULL))
  df[, Gene := standardize_gene(Gene)]
  if (!"N_DEG_hits" %in% names(df)) df[, N_DEG_hits := 0]
  if (!"N_DAR_hits" %in% names(df)) df[, N_DAR_hits := 0]
  if (!"best_methylation_cor_fdr" %in% names(df)) df[, best_methylation_cor_fdr := NA_real_]
  if (!"max_methylation_abs_rho" %in% names(df)) df[, max_methylation_abs_rho := NA_real_]
  if (!"Superenhancer_hit" %in% names(df)) df[, Superenhancer_hit := NA]

  top <- df[order(-chromatin_score, best_methylation_cor_fdr)][1:min(n_show, .N)]
  plot_df <- top[, .(
    Gene,
    `Chromatin annotation score` = chromatin_score,
    `DEG hits` = N_DEG_hits,
    `DAR hits` = N_DAR_hits,
    `SE annotation` = as.integer(tolower(as.character(Superenhancer_hit)) %in% c("true", "t", "1", "yes")),
    `Max |rho|` = max_methylation_abs_rho
  )]
  long <- melt(plot_df, id.vars = "Gene", variable.name = "metric", value.name = "value")
  long[, Gene := factor(Gene, levels = rev(top$Gene))]
  p <- ggplot(long, aes(x = metric, y = Gene, fill = value)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = ifelse(metric == "SE annotation", ifelse(value > 0, "Yes", "No"), sprintf("%.2f", value))), size = 3.5) +
    scale_fill_gradient(low = "white", high = npg_cols[4], name = "Value") +
    labs(x = NULL, y = NULL)
  p <- panelize(p, tag = tag, base_size = 14) + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 28, hjust = 1))
  save_panel(p, stem, which = which, width = 10.2, height = 6.8)
}

# -----------------------------
# Figure 4 panes
# -----------------------------
make_fig4A_met_axis <- function(top_alt = 10, top_axis = 8, tag = "5A", stem = "Fig5A_CPTAC_metabolome_axis_heatmap", which = "main") {
  if (is.null(met_axis)) return(invisible(NULL))
  df <- as.data.table(met_axis)
  df[, alteration := pretty_group(alteration)]
  df[, axis_label_short := short_axis(axis_label)]
  df[, score := sign(delta_median) * -log10(pmax(fdr, 1e-300))]
  keep_alt <- df[, .(best = safe_min(fdr)), by = alteration][order(best)][1:min(top_alt, .N), alteration]
  keep_axis <- df[, .(best = safe_min(fdr)), by = axis_label_short][order(best)][1:min(top_axis, .N), axis_label_short]
  df <- df[alteration %in% keep_alt & axis_label_short %in% keep_axis]
  df[, alteration := factor(alteration, levels = rev(keep_alt))]
  df[, axis_label_short := factor(axis_label_short, levels = keep_axis)]
  heatmap_signed(df, x = "alteration", y = "axis_label_short", fill = "score", fill_label = "Signed\n-log10(FDR)",
                 tag = tag, stem = stem, which = which, width = 10.4, height = 6.4)
}

make_fig4B_met_feature <- function(n_show = 25, tag = "5B", stem = "Fig5B_CPTAC_top_metabolite_feature_heatmap", which = "main") {
  if (is.null(met_feat)) return(invisible(NULL))
  df <- as.data.table(met_feat)
  df[, alteration := pretty_group(alteration)]
  df[, score := sign(delta_median) * -log10(pmax(fdr, 1e-300))]
  df <- df[order(fdr, -abs(delta_median))][1:min(n_show, .N)]
  df[, feature_label := str_trunc(feature_label, 38)]
  heatmap_signed(df, x = "alteration", y = "feature_label", fill = "score", fill_label = "Signed\n-log10(FDR)",
                 tag = tag, stem = stem, which = which, width = 10.8, height = 8.0)
}

make_fig4C_integrated_multiomic <- function(n_show = 18, tag = "5C", stem = "Fig5C_integrated_multiomic_evidence", which = "main") {
  if (is.null(echroma_candidates)) return(invisible(NULL))
  chrom <- as.data.table(echroma_candidates)
  if (!all(c("Gene", "chromatin_score") %in% names(chrom))) return(invisible(NULL))
  chrom[, Gene := standardize_gene(Gene)]
  if (!"integrated_evidence_label" %in% names(chrom)) chrom[, integrated_evidence_label := "Integrated"]
  chrom <- chrom[order(-chromatin_score)][1:min(n_show, .N), .(Gene, chromatin_score, integrated_evidence_label)]

  if (!is.null(tcga_priority_hits)) {
    meth <- as.data.table(tcga_priority_hits)[, .(
      tcga_group_count = uniqueN(genomic_group),
      best_cor_fdr = safe_min(cor_fdr),
      max_abs_rho = safe_max(abs(spearman_rho))
    ), by = gene]
    setnames(meth, "gene", "Gene")
    chrom <- merge(chrom, meth, by = "Gene", all.x = TRUE)
  } else {
    chrom[, `:=`(tcga_group_count = NA_real_, best_cor_fdr = NA_real_, max_abs_rho = NA_real_)]
  }

  met_overlap <- NULL
  if (!is.null(met_axis) && !is.null(beat_gene) && all(c("axis_id", "gene") %in% names(beat_gene))) {
    axis_gene <- unique(as.data.table(beat_gene)[, .(axis_id, gene)])
    met_axis_use <- unique(as.data.table(met_axis)[, .(axis_id)])
    met_overlap <- merge(axis_gene, met_axis_use, by = "axis_id")[, .N, by = gene]
    setnames(met_overlap, c("gene", "N"), c("Gene", "met_axis_overlap_n"))
    chrom <- merge(chrom, met_overlap, by = "Gene", all.x = TRUE)
  }
  if (!"met_axis_overlap_n" %in% names(chrom)) chrom[, met_axis_overlap_n := 0]
  chrom[is.na(tcga_group_count), tcga_group_count := 0]
  chrom[is.na(max_abs_rho), max_abs_rho := 0]
  chrom[is.na(met_axis_overlap_n), met_axis_overlap_n := 0]
  chrom[, Gene := factor(Gene, levels = rev(make_unique_levels(Gene[order(chromatin_score)])))]

  cols <- setNames(rep(npg_cols, length.out = uniqueN(chrom$integrated_evidence_label)), unique(chrom$integrated_evidence_label))

  p1 <- ggplot(chrom, aes(x = tcga_group_count, y = Gene)) +
    geom_segment(aes(x = 0, xend = tcga_group_count, y = Gene, yend = Gene), color = alpha("grey40", 0.5), linewidth = 0.85) +
    geom_point(aes(size = pmax(0.5, max_abs_rho), color = integrated_evidence_label), alpha = 0.95) +
    scale_size_continuous(range = c(2.6, 7), name = "Max |rho|") +
    scale_color_manual(values = cols, name = "Concordant support") +
    labs(x = "TCGA subtype groups with concordant support", y = NULL)
  p1 <- panelize(p1, tag = tag, base_size = 14)

  # Only display the metabolome-overlap subplot when the axis-to-gene join
  # produces actual non-zero information. Reserving space for an all-zero
  # vector creates a misleading empty panel with a -0.05 to 0.05 x-axis.
  if (any(is.finite(chrom$met_axis_overlap_n) & chrom$met_axis_overlap_n > 0)) {
    p2 <- ggplot(chrom, aes(x = met_axis_overlap_n, y = Gene)) +
      geom_col(fill = npg_cols[3], alpha = 0.85) +
      labs(x = "Overlap with metabolome-linked candidate axes", y = NULL) +
      panel_theme(14) +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

    p <- p1 + p2 + plot_layout(widths = c(2.8, 1.4))
    save_panel(p, stem, which = which, width = 13.4, height = 7.6)
  } else {
    warning("Figure 5C: no non-zero metabolome-axis overlaps; exporting the supported single-panel plot.")
    save_panel(p1, stem, which = which, width = 10.8, height = 7.0)
  }
}

# -----------------------------
# Supplementary panes
# -----------------------------
make_supp_S1A_discovery_extended <- function() {
  make_fig1C_discovery_heatmap(top_sig = 16, top_axis = 12, tag = "S1A", stem = "FigS1A_BeatAML2_axis_subtype_heatmap_extended", which = "supplementary")
}

make_supp_S1B_module_extended <- function() {
  make_fig1D_axis_module_heatmap(top_axis = 12, tag = "S1B", stem = "FigS1B_BeatAML2_axis_module_correlation_extended", which = "supplementary")
}

make_supp_S1C_gene_extended <- function() {
  make_fig2D_beat_gene_examples(n_show = 32, tag = "S1C", stem = "FigS1C_BeatAML2_gene_examples_extended", which = "supplementary")
}

make_supp_S2A_tcga_expression_extended <- function() {
  make_fig2A_tcga_expression(top_sig = 16, top_axis = 12, tag = "S2A", stem = "FigS2A_TCGA_axis_expression_extended", which = "supplementary")
}

make_supp_S2B_tcga_methylation_extended <- function() {
  make_fig2B_tcga_methylation(top_sig = 16, top_axis = 12, tag = "S2B", stem = "FigS2B_TCGA_axis_methylation_extended", which = "supplementary")
}

make_supp_S2C_tcga_hits <- function(n_show = 24) {
  if (is.null(tcga_priority_hits)) return(invisible(NULL))
  df <- as.data.table(tcga_priority_hits)
  df[, gene := standardize_gene(gene)]
  df[, axis_label_short := short_axis(axis_label)]
  df[, hit_score := fifelse(is.na(cor_fdr), 0, -log10(pmax(cor_fdr, 1e-300))) + abs(fifelse(is.na(spearman_rho), 0, spearman_rho))]
  df <- df[order(-hit_score)][1:min(n_show, .N)]
  df[, gene_region_label := paste0(gene, " (", region, ")")]
  df[, gene_region := factor(gene_region_label, levels = rev(make_unique_levels(gene_region_label)))]
  p <- ggplot(df, aes(x = pretty_group(genomic_group), y = gene_region)) +
    geom_point(aes(size = abs(spearman_rho), color = spearman_rho), alpha = 0.95) +
    scale_color_gradient2(low = npg_cols[1], mid = "white", high = npg_cols[2], midpoint = 0, name = "Rho") +
    scale_size_continuous(range = c(2.5, 7.5), name = "|rho|") +
    labs(x = NULL, y = NULL)
  p <- panelize(p, tag = "S2C", base_size = 14) + theme(axis.text.x = element_text(angle = 38, hjust = 1))
  save_panel(p, "FigS2C_TCGA_methylation_supported_priority_hits", which = "supplementary", width = 11.6, height = 8.2)
}

make_supp_S3A_echroma_extended <- function() {
  make_fig3A_echroma_axis(tag = "S3A", stem = "FigS3A_eCHROMA_axis_support_extended", which = "supplementary")
}

make_supp_S3B_echroma_candidates_extended <- function() {
  make_fig3B_echroma_candidates(n_show = 35, tag = "S3B", stem = "FigS3B_eCHROMA_integrated_candidates_extended", which = "supplementary")
}

make_supp_S3C_echroma_focus_extended <- function() {
  make_fig3C_echroma_focus_heatmap(n_show = 20, tag = "S3C", stem = "FigS3C_eCHROMA_focus_candidates_extended", which = "supplementary")
}

make_supp_S4A_met_axis_extended <- function() {
  make_fig4A_met_axis(top_alt = 16, top_axis = 12, tag = "S4A", stem = "FigS4A_CPTAC_metabolome_axis_extended", which = "supplementary")
}

make_supp_S4B_met_feature_extended <- function() {
  make_fig4B_met_feature(n_show = 40, tag = "S4B", stem = "FigS4B_CPTAC_metabolite_feature_extended", which = "supplementary")
}

make_supp_S4C_met_feature_dotplot <- function(n_show = 24) {
  if (is.null(met_feat)) return(invisible(NULL))
  df <- as.data.table(met_feat)
  df[, alteration := pretty_group(alteration)]
  df <- df[order(fdr, -abs(delta_median))][1:min(n_show, .N)]
  df[, feature_label_short := str_trunc(feature_label, 36)]
  df[, feature_label_short := factor(feature_label_short, levels = rev(make_unique_levels(feature_label_short)))]
  p <- ggplot(df, aes(x = alteration, y = feature_label_short)) +
    geom_point(aes(size = -log10(pmax(fdr, 1e-300)), color = delta_median), alpha = 0.95) +
    scale_size_continuous(range = c(2.5, 7.5), name = "-log10(FDR)") +
    scale_color_gradient2(low = npg_cols[1], mid = "white", high = npg_cols[2], midpoint = 0, name = "Delta") +
    labs(x = NULL, y = NULL)
  p <- panelize(p, tag = "S4C", base_size = 14) + theme(axis.text.x = element_text(angle = 38, hjust = 1))
  save_panel(p, "FigS4C_CPTAC_top_feature_dotplot", which = "supplementary", width = 11.6, height = 8.4)
}

# -----------------------------
# Run all panels
# -----------------------------
log_message("Generating Cancers revision panels (v6 reviewer-safe terminology; no panel labels)...")

# Main
make_fig1A_workflow()
make_fig1B_design_schematic()
make_fig1C_discovery_heatmap()
make_fig1D_axis_module_heatmap()
make_fig2A_tcga_expression()
make_fig2B_tcga_methylation()
make_fig2C_tcga_support_bubble()
make_fig2D_beat_gene_examples()
make_fig3A_echroma_axis()
make_fig3B_echroma_candidates()
make_fig3C_echroma_focus_heatmap()
make_fig4A_met_axis()
make_fig4B_met_feature()
make_fig4C_integrated_multiomic()

# Supplementary
make_supp_S1A_discovery_extended()
make_supp_S1B_module_extended()
make_supp_S1C_gene_extended()
make_supp_S2A_tcga_expression_extended()
make_supp_S2B_tcga_methylation_extended()
make_supp_S2C_tcga_hits()
make_supp_S3A_echroma_extended()
make_supp_S3B_echroma_candidates_extended()
make_supp_S3C_echroma_focus_extended()
make_supp_S4A_met_axis_extended()
make_supp_S4B_met_feature_extended()
make_supp_S4C_met_feature_dotplot()

manifest_main <- data.table(file = list.files(FIG_MAIN_DIR, pattern = "\\.png$", full.names = FALSE))
manifest_main[, panel := sub("_.*$", "", sub("\\.png$", "", file))]
manifest_main[, section := "main"]
manifest_supp <- data.table(file = list.files(FIG_SUPP_DIR, pattern = "\\.png$", full.names = FALSE))
manifest_supp[, panel := sub("_.*$", "", sub("\\.png$", "", file))]
manifest_supp[, section := "supplementary"]
manifest <- rbindlist(list(manifest_main, manifest_supp), fill = TRUE)
manifest <- unique(manifest)
fwrite(manifest, file.path(META_DIR, "panel_manifest.tsv"), sep = "\t")

figure_plan <- data.table(
  figure = c(
    rep("Figure 1", 2), rep("Figure 2", 3), rep("Figure 3", 3), rep("Figure 4", 3), rep("Figure 5", 3),
    rep("Supplementary Figure S1", 3), rep("Supplementary Figure S2", 3), rep("Supplementary Figure S3", 3), rep("Supplementary Figure S4", 3)
  ),
  panel = c(
    "1A", "1B",
    "2A", "2B", "2C",
    "3A", "3B", "3C",
    "4A", "4B", "4C",
    "5A", "5B", "5C",
    "S1A", "S1B", "S1C",
    "S2A", "S2B", "S2C",
    "S3A", "S3B", "S3C",
    "S4A", "S4B", "S4C"
  ),
  description = c(
    "Workflow with added methylation/chromatin/metabolome layers",
    "Discovery-validation-mechanistic design schematic",
    "BeatAML2 axis subtype heatmap",
    "BeatAML2 axis-module correlation heatmap",
    "BeatAML2 top gene examples",
    "TCGA axis expression heatmap",
    "TCGA axis methylation heatmap",
    "TCGA methylation-expression concordance summary",
    "eCHROMA axis annotation heatmap",
    "Integrated eCHROMA candidate-support dotplot",
    "Focused eCHROMA candidate-support heatmap",
    "CPTAC metabolome axis heatmap",
    "Top metabolite/lipid feature heatmap",
    "Integrated multi-omic concordant-support panel",
    "Extended BeatAML2 discovery heatmap",
    "Extended BeatAML2 axis-module heatmap",
    "Extended BeatAML2 gene-level examples",
    "Extended TCGA expression heatmap",
    "Extended TCGA methylation heatmap",
    "TCGA methylation-supported priority hits",
    "Extended eCHROMA axis annotation",
    "Extended eCHROMA integrated candidate support",
    "Extended eCHROMA focused candidate support",
    "Extended CPTAC metabolome axis heatmap",
    "Extended CPTAC feature heatmap",
    "CPTAC top feature dotplot"
  )
)
fwrite(figure_plan, file.path(META_DIR, "figure_plan_manifest.tsv"), sep = "\t")

if (!is.null(tcga_priority_axis) && "regulatory_support_tier" %in% names(tcga_priority_axis)) {
  tier_definitions <- unique(as.data.table(tcga_priority_axis)[, .(
    tier = gsub("^Tier ([0-9]+):.*$", "Tier \\1", regulatory_support_tier),
    source_definition = as.character(regulatory_support_tier)
  )])
  fwrite(tier_definitions, file.path(META_DIR, "Figure3C_tier_definitions_from_source.tsv"), sep = "\t")
}

readme_lines <- c(
  "Cancers revision panel output summary (v6, no visible panel labels)",
  "",
  paste("Project root:", normalizePath(ROOT, winslash = "/", mustWork = FALSE)),
  paste("Output folder:", normalizePath(OUT_DIR, winslash = "/", mustWork = FALSE)),
  "",
  "Key styling changes:",
  "- validation language replaced with cross-cohort consistency terminology",
  "- mechanistic/evidence language replaced with supportive annotation or concordant support",
  "- target/vulnerability wording replaced with candidate-axis terminology",
  "- XYL1 and B3GNTS labels standardized to XYLT1 and B3GNT5",
  "- plot titles removed",
  "- plot subtitles removed",
  "- plot captions removed",
  "- all main and supplementary panes use the same NPG color language",
  "- larger fonts retained for axis text, legends, and strip labels",
  "- visible panel labels/tags are removed from the graphics",
  "- panel IDs are retained in filenames and manifests for manual assembly",
  "",
  "Output structure:",
  paste("- Main figures:", normalizePath(FIG_MAIN_DIR, winslash = "/", mustWork = FALSE)),
  paste("- Supplementary figures:", normalizePath(FIG_SUPP_DIR, winslash = "/", mustWork = FALSE)),
  paste("- Tables / manifests:", normalizePath(TAB_DIR, winslash = "/", mustWork = FALSE)),
  paste("- Metadata / panel plans:", normalizePath(META_DIR, winslash = "/", mustWork = FALSE)),
  "",
  "Important note:",
  "- GlycoMaple pathway panels remain outside this script and should be standardized with script 30.",
  "- Use this version when you want completely clean panes with no printed 1A/2A/etc. labels.",
  "- This script is intended to regenerate non-GlycoMaple main and supplementary panes in a unified house style."
)
writeLines(readme_lines, con = file.path(OUT_DIR, "README_unified_panels_v3.txt"))

log_message("Done. Unified panels written to:", OUT_DIR)
}))

# ============================================================================
# Stage 30_glycomaple_panels: Standardize downloaded GlycoMaple panels
# Original component: 30_standardize_glycomaple_download_panels.R
# ============================================================================
.aml_stage("30_glycomaple_panels", "Standardize downloaded GlycoMaple panels", local({
# 30_standardize_glycomaple_download_panels.R
# Standardize and optionally assemble GlycoMaple pathway exports into a unified
# manuscript-ready style.
#
# Assumption:
#   GlycoMaple pathway maps are already available as standard exported images
#   (e.g., PNG) downloaded/generated outside this script.
#
# Main goals:
#   1) Apply consistent outer formatting (titles, subtitles, label bands,
#      border, white canvas, larger fonts).
#   2) Create both individual standardized pathway panels and optional
#      assembled composites.
#   3) Keep the underlying GlycoMaple pathway artwork unchanged.

options(stringsAsFactors = FALSE)

pkgs <- c("magick", "data.table", "stringr", "ggsci")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(magick)
  library(data.table)
  library(stringr)
  library(ggsci)
})

log_message <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", paste(...), "\n")
}

# ---- Configuration ---------------------------------------------------------
INPUT_DIR_CANDIDATES <- c(
  file.path("results", "glycomaple_downloads"),
  file.path("data", "external", "GlycoMaple"),
  file.path("data", "external", "GlycoMaple_standard_exports"),
  file.path("results", "glycomaple_standard_exports")
)

OUTPUT_ROOT <- file.path("results", "glycomaple_standardized_panels")
OUT_STD <- file.path(OUTPUT_ROOT, "standardized_single_panels")
OUT_COMP <- file.path(OUTPUT_ROOT, "assembled_composites")
OUT_META <- file.path(OUTPUT_ROOT, "metadata")
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_STD, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_COMP, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_META, recursive = TRUE, showWarnings = FALSE)

MANIFEST_FILE <- file.path(OUT_META, "glycomaple_panel_manifest.tsv")
FIGURE_PLAN_FILE <- file.path(OUT_META, "glycomaple_figure_plan_suggestions.tsv")

NPG <- ggsci::pal_npg("nrc")(10)
COL_HEADER <- NPG[1]
COL_SUBHEADER <- NPG[2]
COL_ACCENT <- NPG[3]
COL_BORDER <- "#D9D9D9"
COL_TEXT <- "#1A1A1A"
BG <- "white"

# ---- Helpers ---------------------------------------------------------------
find_first_dir <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (!length(hit)) return(NULL)
  hit[1]
}

slugify <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

infer_title <- function(fname) {
  base <- tools::file_path_sans_ext(basename(fname))
  base <- gsub("[_-]+", " ", base)
  base <- gsub("\bpng\b|\btiff\b|\bjpg\b|\bjpeg\b", "", base, ignore.case = TRUE)
  str_trim(str_to_title(base))
}

create_template_manifest <- function(input_dir) {
  files <- list.files(input_dir, pattern = "\\.(png|jpg|jpeg|tif|tiff)$", full.names = TRUE, ignore.case = TRUE)
  if (!length(files)) return(invisible(NULL))
  dt <- data.table(
    input_file = normalizePath(files, winslash = "/", mustWork = FALSE),
    panel_id = paste0("GM", seq_along(files)),
    short_title = vapply(files, infer_title, character(1)),
    subtitle = "",
    comparison = "",
    pathway_family = "",
    manuscript_role = "main_or_supplement",
    preferred_composite = "",
    preferred_order = seq_along(files),
    include = TRUE
  )
  fwrite(dt, MANIFEST_FILE, sep = "\t")
  dt
}

create_default_figure_plan <- function() {
  plan <- data.table(
    figure = c(
      "Figure 5", "Figure 5", "Figure 5",
      "Figure 6", "Figure 6", "Figure 6", "Figure 6"
    ),
    composite_id = c(
      "GM_MAIN_A", "GM_MAIN_A", "GM_MAIN_A",
      "GM_SUPP_B", "GM_SUPP_B", "GM_SUPP_C", "GM_SUPP_C"
    ),
    suggested_panel_letter = c("A", "B", "C", "A", "B", "C", "D"),
    intended_content = c(
      "Three strongest main-text GlycoMaple mechanisms (e.g., heparan sulfate, N-glycan branching, terminal glyco-epitopes)",
      "Alternative main-text comparison if one pathway is weak",
      "Optional disease-vs-normal pathway pair",
      "Supplementary pathway set 1",
      "Supplementary pathway set 1",
      "Supplementary pathway set 2",
      "Supplementary pathway set 2"
    )
  )
  fwrite(plan, FIGURE_PLAN_FILE, sep = "\t")
}

safe_annotate <- function(img, text, gravity = "northwest", size = 42,
                          color = COL_TEXT, font = "Arial", location = "+0+0",
                          weight = 700) {
  if (is.na(text) || !nzchar(text)) return(img)
  image_annotate(img, text = text, gravity = gravity, size = size, color = color,
                 font = font, location = location, weight = weight)
}

standardize_single_panel <- function(input_file, panel_id, short_title,
                                     subtitle = "", comparison = "",
                                     pathway_family = "") {
  img <- image_read(input_file)
  img <- image_trim(img)
  info <- image_info(img)

  target_width <- max(2200, info$width)
  # top header and bottom meta strip
  top_h <- 220
  sub_h <- if (nzchar(subtitle) || nzchar(comparison) || nzchar(pathway_family)) 140 else 70
  pad_lr <- 50
  pad_tb <- 30

  img <- image_background(img, BG, flatten = TRUE)
  img <- image_border(img, color = BG, geometry = paste0(pad_lr, "x", pad_tb))
  img <- image_resize(img, geometry = paste0(target_width - 2 * pad_lr))
  info2 <- image_info(img)

  canvas_h <- top_h + info2$height + sub_h
  canvas <- image_blank(width = target_width, height = canvas_h, color = BG)

  # Header blocks
  header <- image_blank(width = target_width, height = top_h, color = COL_HEADER)
  header <- safe_annotate(header, text = panel_id, gravity = "northwest",
                          size = 40, color = "white", location = "+35+28", weight = 700)
  header <- safe_annotate(header, text = short_title, gravity = "northwest",
                          size = 58, color = "white", location = "+35+88", weight = 700)

  subhead <- image_blank(width = target_width, height = sub_h, color = "#F7F7F7")
  if (nzchar(subtitle)) {
    subhead <- safe_annotate(subhead, subtitle, gravity = "northwest",
                             size = 34, color = COL_TEXT, location = "+35+25", weight = 500)
  }
  meta_bits <- c()
  if (nzchar(comparison)) meta_bits <- c(meta_bits, paste0("Comparison: ", comparison))
  if (nzchar(pathway_family)) meta_bits <- c(meta_bits, paste0("Family: ", pathway_family))
  meta_line <- paste(meta_bits, collapse = "   •   ")
  if (nzchar(meta_line)) {
    subhead <- safe_annotate(subhead, meta_line, gravity = "northwest",
                             size = 28, color = COL_ACCENT, location = "+35+82", weight = 600)
  }

  canvas <- image_composite(canvas, header, offset = "+0+0")
  canvas <- image_composite(canvas, img, offset = paste0("+", pad_lr, "+", top_h))
  canvas <- image_composite(canvas, subhead, offset = paste0("+0+", top_h + info2$height))
  canvas <- image_border(canvas, color = COL_BORDER, geometry = "2x2")
  canvas
}

assemble_composite <- function(manifest_dt, composite_id, ncol = 2) {
  sub <- manifest_dt[preferred_composite == composite_id & isTRUE(include)]
  if (!nrow(sub)) return(NULL)
  sub <- sub[order(preferred_order)]
  files <- file.path(OUT_STD, paste0(sub$panel_id, "_", slugify(sub$short_title), ".png"))
  files <- files[file.exists(files)]
  if (!length(files)) return(NULL)
  imgs <- lapply(files, image_read)
  # normalize widths
  widths <- vapply(imgs, function(x) image_info(x)$width, numeric(1))
  target_w <- max(widths)
  imgs <- lapply(imgs, function(x) image_resize(x, geometry = paste0(target_w)))
  rows <- split(imgs, ceiling(seq_along(imgs) / ncol))
  row_imgs <- lapply(rows, function(xx) image_append(do.call(c, xx), stack = FALSE))
  comp <- image_append(do.call(c, row_imgs), stack = TRUE)

  title_bar <- image_blank(width = image_info(comp)$width, height = 170, color = COL_SUBHEADER)
  title_bar <- safe_annotate(title_bar, paste0(composite_id, "  |  GlycoMaple pathway composite"),
                             gravity = "northwest", size = 54, color = "white",
                             location = "+35+45", weight = 700)
  title_bar <- safe_annotate(title_bar,
                             "Standardized outer formatting; core GlycoMaple pathway graphics preserved unchanged.",
                             gravity = "northwest", size = 26, color = "white",
                             location = "+35+105", weight = 500)
  comp_final <- image_append(c(title_bar, comp), stack = TRUE)
  comp_final <- image_border(comp_final, color = COL_BORDER, geometry = "2x2")
  out <- file.path(OUT_COMP, paste0(composite_id, ".png"))
  image_write(comp_final, out, format = "png")
  out
}

# ---- Main ------------------------------------------------------------------
log_message("Starting GlycoMaple standardization script.")
input_dir <- find_first_dir(INPUT_DIR_CANDIDATES)
if (is.null(input_dir)) {
  log_message("No GlycoMaple input directory detected.")
  log_message("Please place standard GlycoMaple PNG/JPG/TIFF exports into one of:")
  for (x in INPUT_DIR_CANDIDATES) log_message("  -", x)
  stop("GlycoMaple panel standardization could not continue; see the preceding message.")
}
log_message("Using input directory:", input_dir)

if (!file.exists(MANIFEST_FILE)) {
  log_message("No manifest found. Creating template manifest at:", MANIFEST_FILE)
  manifest <- create_template_manifest(input_dir)
} else {
  log_message("Reading existing manifest:", MANIFEST_FILE)
  manifest <- fread(MANIFEST_FILE)
}

if (is.null(manifest) || !nrow(manifest)) {
  log_message("No manifest entries available. Stopping.")
  stop("GlycoMaple panel standardization could not continue; see the preceding message.")
}

if (!file.exists(FIGURE_PLAN_FILE)) create_default_figure_plan()

manifest[, include := as.logical(include)]
manifest <- manifest[isTRUE(include)]
if (!nrow(manifest)) {
  log_message("No rows marked for inclusion in manifest. Stopping.")
  stop("GlycoMaple panel standardization could not continue; see the preceding message.")
}

# Build standardized single panels
outputs <- character(0)
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i]
  if (!file.exists(row$input_file)) {
    log_message("Missing input file, skipping:", row$input_file)
    next
  }
  img <- standardize_single_panel(
    input_file = row$input_file,
    panel_id = row$panel_id,
    short_title = row$short_title,
    subtitle = row$subtitle,
    comparison = row$comparison,
    pathway_family = row$pathway_family
  )
  out_name <- paste0(row$panel_id, "_", slugify(row$short_title), ".png")
  out_file <- file.path(OUT_STD, out_name)
  image_write(img, out_file, format = "png")
  outputs <- c(outputs, out_file)
}

# Optional composites
comp_ids <- unique(na.omit(manifest$preferred_composite))
comp_ids <- comp_ids[nzchar(comp_ids)]
comp_out <- character(0)
if (length(comp_ids)) {
  for (cid in comp_ids) {
    out <- assemble_composite(manifest, cid, ncol = 2)
    if (!is.null(out)) comp_out <- c(comp_out, out)
  }
}

summary_dt <- data.table(
  standardized_panels = length(outputs),
  composite_panels = length(comp_out),
  input_directory = normalizePath(input_dir, winslash = "/", mustWork = FALSE),
  output_directory = normalizePath(OUTPUT_ROOT, winslash = "/", mustWork = FALSE)
)
fwrite(summary_dt, file.path(OUT_META, "run_summary.tsv"), sep = "\t")

readme <- c(
  "GlycoMaple standardized panel outputs",
  "",
  paste("Input directory:", normalizePath(input_dir, winslash = "/", mustWork = FALSE)),
  paste("Output root:", normalizePath(OUTPUT_ROOT, winslash = "/", mustWork = FALSE)),
  "",
  "How to use:",
  "1) Review and edit the manifest file to improve panel titles, subtitles, and grouping.",
  "2) Set preferred_composite values (e.g., GM_MAIN_A, GM_SUPP_B) for panels you want assembled together.",
  "3) Re-run the script after editing the manifest.",
  "",
  "This script preserves the underlying GlycoMaple artwork and only standardizes the external presentation."
)
writeLines(readme, file.path(OUT_META, "README_glycomaple_standardized_panels.txt"))

log_message("Done. Standardized single panels:", length(outputs), "; composites:", length(comp_out))
log_message("Output root:", OUTPUT_ROOT)
}))

# ============================================================================
# Stage 35_clean_figure5c: Generate the corrected single-panel Figure 5C
# Original component: 35_cancers_revision_make_clean_Figure5C.R
# ============================================================================
.aml_stage("35_clean_figure5c", "Generate the corrected single-panel Figure 5C", local({
# 35_cancers_revision_make_clean_Figure5C.R
# Corrected Cancers-revision replacement for Figure 5C.
#
# Purpose:
#   Generate a single clean lollipop/bubble plot for integrated multi-omic
#   concordant support, avoiding the empty right-hand metabolome-overlap panel
#   Figure 5C.
#
# Style:
#   - no main title
#   - no subtitle
#   - no caption
#   - no visible panel label
#   - NPG palette from ggsci
#   - larger fonts
#
# Output:
#   results/cancers_revision_panels_v6/main_figures/
#     Fig5C_integrated_multiomic_evidence_clean.png
#     Fig5C_integrated_multiomic_evidence_clean.pdf
#
# Input tables expected in project root:
#   results/eCHROMA_metabolome_interpretation/tables/
#     Focused_manuscript_regulatory_candidates_eCHROMA_methylation.tsv
#     OR Integrated_eCHROMA_TCGA_methylation_core_glycome_support.tsv
#
#   results/tcga_methylation_glycome/tables/
#     TCGA_LAML_methylation_supported_priority_hits.tsv
#
# This script is intentionally standalone and does not require rerunning script 29.

options(stringsAsFactors = FALSE)

pkg_needed <- c("data.table", "ggplot2", "ggsci", "scales", "stringr", "forcats")
miss <- pkg_needed[!vapply(pkg_needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggsci)
  library(scales)
  library(stringr)
  library(forcats)
})

message_ts <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", paste(...), "\n")
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  min(x, na.rm = TRUE)
}

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  max(x, na.rm = TRUE)
}

make_unique_levels <- function(x) {
  x <- as.character(x)
  unique(x[!is.na(x) & nzchar(x)])
}

read_first_existing <- function(paths) {
  for (p in paths) {
    if (file.exists(p)) {
      message_ts("Reading:", p)
      return(fread(p))
    }
  }
  stop("None of the expected input files were found:\n", paste(paths, collapse = "\n"))
}

OUT_DIR <- file.path("results", "cancers_revision_panels_v6", "main_figures")
TAB_DIR <- file.path("results", "cancers_revision_panels_v6", "tables")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

npg_cols <- ggsci::pal_npg("nrc")(10)

standardize_gene <- function(x) {
  x <- as.character(x)
  x[x == "XYL1"] <- "XYLT1"
  x[x == "B3GNTS"] <- "B3GNT5"
  x
}

# -------------------------------------------------------------------------
# Read inputs
# -------------------------------------------------------------------------
echroma_candidates <- read_first_existing(c(
  file.path("results", "eCHROMA_metabolome_interpretation", "tables",
            "Focused_manuscript_regulatory_candidates_eCHROMA_methylation.tsv"),
  file.path("results", "eCHROMA_metabolome_interpretation", "tables",
            "Integrated_eCHROMA_TCGA_methylation_core_glycome_support.tsv"),
  file.path("eCHROMA_metabolome_interpretation", "tables",
            "Focused_manuscript_regulatory_candidates_eCHROMA_methylation.tsv"),
  file.path("eCHROMA_metabolome_interpretation", "tables",
            "Integrated_eCHROMA_TCGA_methylation_core_glycome_support.tsv")
))

tcga_hits <- read_first_existing(c(
  file.path("results", "tcga_methylation_glycome", "tables",
            "TCGA_LAML_methylation_supported_priority_hits.tsv"),
  file.path("tcga_methylation_interpretation", "TCGA_methylation_manuscript_candidate_hits.tsv")
))

# -------------------------------------------------------------------------
# Normalize required columns
# -------------------------------------------------------------------------
if (!"Gene" %in% names(echroma_candidates) && "gene" %in% names(echroma_candidates)) {
  setnames(echroma_candidates, "gene", "Gene")
}

if (!"Gene" %in% names(echroma_candidates)) {
  stop("eCHROMA candidate table must contain Gene or gene column.")
}
echroma_candidates[, Gene := standardize_gene(Gene)]

if (!"chromatin_score" %in% names(echroma_candidates)) {
  echroma_candidates[, chromatin_score := 1]
}

if (!"integrated_evidence_label" %in% names(echroma_candidates)) {
  echroma_candidates[, integrated_evidence_label := "Integrated evidence"]
}

if (!"N_DAR_hits" %in% names(echroma_candidates)) {
  echroma_candidates[, N_DAR_hits := 1]
}

if (!"gene" %in% names(tcga_hits) && "Gene" %in% names(tcga_hits)) {
  setnames(tcga_hits, "Gene", "gene")
}

if (!"gene" %in% names(tcga_hits)) {
  stop("TCGA methylation hit table must contain gene or Gene column.")
}
tcga_hits[, gene := standardize_gene(gene)]

if (!"genomic_group" %in% names(tcga_hits)) {
  tcga_hits[, genomic_group := NA_character_]
}

if (!"cor_fdr" %in% names(tcga_hits)) {
  if ("best_methylation_cor_fdr" %in% names(tcga_hits)) {
    tcga_hits[, cor_fdr := best_methylation_cor_fdr]
  } else {
    tcga_hits[, cor_fdr := NA_real_]
  }
}

if (!"spearman_rho" %in% names(tcga_hits)) {
  if ("max_methylation_abs_rho" %in% names(tcga_hits)) {
    tcga_hits[, spearman_rho := max_methylation_abs_rho]
  } else if ("max_abs_rho" %in% names(tcga_hits)) {
    tcga_hits[, spearman_rho := max_abs_rho]
  } else {
    tcga_hits[, spearman_rho := NA_real_]
  }
}

# -------------------------------------------------------------------------
# Summarize TCGA methylation-expression support by gene
# -------------------------------------------------------------------------
meth_by_gene <- tcga_hits[
  ,
  .(
    tcga_group_count = uniqueN(genomic_group[!is.na(genomic_group) & nzchar(as.character(genomic_group))]),
    best_cor_fdr = safe_min(cor_fdr),
    max_abs_rho = safe_max(abs(spearman_rho))
  ),
  by = gene
]
setnames(meth_by_gene, "gene", "Gene")

# Fallback from eCHROMA candidate table when necessary
if ("methylation_groups" %in% names(echroma_candidates)) {
  fallback_groups <- echroma_candidates[
    ,
    .(
      methylation_group_count_fallback = vapply(
        strsplit(as.character(methylation_groups), ";", fixed = TRUE),
        function(z) length(unique(z[!is.na(z) & nzchar(z)])),
        numeric(1)
      )
    ),
    by = Gene
  ]
} else {
  fallback_groups <- unique(echroma_candidates[, .(Gene)])
  fallback_groups[, methylation_group_count_fallback := 0]
}

# -------------------------------------------------------------------------
# Select top integrated candidates and merge support
# -------------------------------------------------------------------------
plot_dt <- copy(echroma_candidates)
plot_dt <- merge(plot_dt, meth_by_gene, by = "Gene", all.x = TRUE)
plot_dt <- merge(plot_dt, fallback_groups, by = "Gene", all.x = TRUE)

plot_dt[is.na(tcga_group_count) | tcga_group_count == 0,
        tcga_group_count := methylation_group_count_fallback]
plot_dt[is.na(tcga_group_count), tcga_group_count := 0]

if ("max_methylation_abs_rho" %in% names(plot_dt)) {
  plot_dt[is.na(max_abs_rho) | !is.finite(max_abs_rho),
          max_abs_rho := max_methylation_abs_rho]
}
plot_dt[is.na(max_abs_rho) | !is.finite(max_abs_rho), max_abs_rho := 0.5]

# one row per gene, prioritizing higher chromatin score and methylation support
plot_dt <- plot_dt[
  order(-chromatin_score, -tcga_group_count, -max_abs_rho)
][
  ,
  .SD[1],
  by = Gene
]

N_SHOW <- 18
plot_dt <- plot_dt[order(-chromatin_score, -tcga_group_count, -max_abs_rho)][1:min(N_SHOW, .N)]

# Make labels/order stable and unique
plot_dt[, Gene := factor(Gene, levels = rev(make_unique_levels(Gene[order(chromatin_score)])))]

# Preserve expected evidence colors
evidence_levels <- make_unique_levels(plot_dt$integrated_evidence_label)
evidence_colors <- setNames(rep(npg_cols, length.out = length(evidence_levels)), evidence_levels)

manual_map <- c(
  "Methylation + eCHROMA DEG/DAR" = npg_cols[4],
  "SE + manuscript methylation candidate" = npg_cols[2],
  "SE + promoter methylation support" = npg_cols[1],
  "Super-enhancer supported" = npg_cols[3]
)
for (nm in names(manual_map)) {
  if (nm %in% names(evidence_colors)) evidence_colors[nm] <- manual_map[nm]
}

# Save the exact plotting table
fwrite(
  plot_dt,
  file.path(TAB_DIR, "Fig5C_integrated_multiomic_evidence_clean_plot_data.tsv"),
  sep = "\t"
)

# -------------------------------------------------------------------------
# Plot: one clean panel, no empty right-hand subplot
# -------------------------------------------------------------------------
x_max <- max(plot_dt$tcga_group_count, na.rm = TRUE)
if (!is.finite(x_max) || x_max <= 0) x_max <- 1

p <- ggplot(plot_dt, aes(y = Gene)) +
  geom_segment(
    aes(x = 0, xend = tcga_group_count, yend = Gene),
    color = alpha("grey45", 0.65),
    linewidth = 0.85
  ) +
  geom_point(
    aes(
      x = tcga_group_count,
      size = max_abs_rho,
      color = integrated_evidence_label
    ),
    alpha = 0.96
  ) +
  scale_color_manual(
    values = evidence_colors,
    name = "Concordant support"
  ) +
  scale_size_continuous(
    range = c(3.0, 9.5),
    breaks = pretty_breaks(n = 5),
    name = "Max |rho|"
  ) +
  scale_x_continuous(
    limits = c(0, x_max + 1),
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  labs(
    x = "TCGA subtype groups with concordant support",
    y = NULL,
    title = NULL,
    subtitle = NULL,
    caption = NULL
  ) +
  theme_minimal(base_size = 17) +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.35),
    panel.grid.major.x = element_line(color = "grey88", linewidth = 0.35),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 16),
    axis.text.x = element_text(size = 15),
    axis.title.x = element_text(face = "bold", size = 17, margin = margin(t = 8)),
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 14),
    legend.position = "right",
    legend.box = "vertical",
    legend.spacing.y = unit(0.35, "cm"),
    plot.margin = margin(12, 18, 12, 12)
  ) +
  guides(
    color = guide_legend(order = 1, override.aes = list(size = 4.2)),
    size = guide_legend(order = 2)
  )

out_png <- file.path(OUT_DIR, "Fig5C_integrated_multiomic_evidence_clean.png")
out_pdf <- file.path(OUT_DIR, "Fig5C_integrated_multiomic_evidence_clean.pdf")

ggsave(out_png, p, width = 10.8, height = 7.0, dpi = 450, bg = "white")
ggsave(out_pdf, p, width = 10.8, height = 7.0, device = grDevices::pdf, bg = "white")

message_ts("Wrote:", out_png)
message_ts("Wrote:", out_pdf)
}))

cat("\nAML glycome pipeline completed for requested stages: ",
    paste(.aml_requested_stages, collapse = ", "), "\n", sep = "")
