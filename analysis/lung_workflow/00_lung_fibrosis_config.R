# ============================================================
# 00_lung_fibrosis_config.R
# Franzen human IPF Visium data: shared paths and helper functions
# ============================================================

project_root <- normalizePath(Sys.getenv("COSR_WORK_ROOT", unset = getwd()), mustWork = TRUE)

data_root <- file.path(project_root, "data_lung_fibrosis_Franzen")
script_root <- file.path(project_root, "newscripts_lung_fibrosis_Franzen")
processed_root <- file.path(project_root, "processed_data_lung_fibrosis_Franzen")
results_root   <- file.path(project_root, "newresults_lung_fibrosis_Franzen")

spaceranger_root <- file.path(data_root, "hs_visium_spaceranger_output")
fullres_he_root  <- file.path(data_root, "hs_he_fullres_images")
align_json_root  <- file.path(data_root, "hs_image_alignment_jsons")
metadata_file    <- file.path(data_root, "hs_visium_metadata.tsv")

dir.create(script_root, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_root, recursive = TRUE, showWarnings = FALSE)
dir.create(results_root, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# package check
# -----------------------------
check_required_packages <- function(pkgs) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "缺少 R 包：", paste(missing_pkgs, collapse = ", "),
      "\n请先 install.packages() 或 BiocManager::install() 安装后再运行。",
      call. = FALSE
    )
  }
}

safe_name <- function(x) {
  x <- as.character(x)
  x <- enc2utf8(x)
  
  # 尽量把特殊字符转成 ASCII；转不了的用下划线代替
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "_")
  
  # 只保留字母、数字、下划线、点、短横线
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x, perl = TRUE)
  
  # 合并连续下划线，去掉开头和结尾下划线
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  
  ifelse(is.na(x) | x == "", "unknown", x)
}

safe_bw <- function(x) {
  gsub("\\.", "p", as.character(x))
}

# -----------------------------
# robust sample id extraction
# -----------------------------
extract_sample_id_from_h5 <- function(h5_file) {
  # 常见结构：sample_id/outs/filtered_feature_bc_matrix.h5
  d1 <- dirname(h5_file)
  if (basename(d1) == "outs") {
    return(basename(dirname(d1)))
  }
  basename(d1)
}

find_spatial_dir_from_h5 <- function(h5_file) {
  out_dir <- dirname(h5_file)
  if (basename(out_dir) != "outs") {
    # 有些解压结构可能 h5 不在 outs 下，尝试向上找 spatial
    candidates <- c(
      file.path(out_dir, "spatial"),
      file.path(dirname(out_dir), "spatial")
    )
  } else {
    candidates <- c(file.path(out_dir, "spatial"))
  }
  candidates <- candidates[dir.exists(candidates)]
  if (length(candidates) == 0) return(NA_character_)
  candidates[1]
}

read_tissue_positions <- function(spatial_dir) {
  p_csv  <- file.path(spatial_dir, "tissue_positions.csv")
  p_list <- file.path(spatial_dir, "tissue_positions_list.csv")

  if (file.exists(p_csv)) {
    pos <- read.csv(p_csv, stringsAsFactors = FALSE, check.names = FALSE)
    # 新版 Space Ranger 通常有表头
    if (!"barcode" %in% colnames(pos)) {
      # 如果没有表头，则按旧格式处理
      pos <- read.csv(p_csv, header = FALSE, stringsAsFactors = FALSE)
      colnames(pos) <- c(
        "barcode", "in_tissue", "array_row", "array_col",
        "pxl_row_in_fullres", "pxl_col_in_fullres"
      )
    }
  } else if (file.exists(p_list)) {
    pos <- read.csv(p_list, header = FALSE, stringsAsFactors = FALSE)
    colnames(pos) <- c(
      "barcode", "in_tissue", "array_row", "array_col",
      "pxl_row_in_fullres", "pxl_col_in_fullres"
    )
  } else {
    stop("找不到 tissue_positions.csv 或 tissue_positions_list.csv: ", spatial_dir)
  }

  # 统一列名
  if ("pxl_col_in_fullres" %in% colnames(pos)) {
    pos$pixel_x_fullres <- pos$pxl_col_in_fullres
  }
  if ("pxl_row_in_fullres" %in% colnames(pos)) {
    pos$pixel_y_fullres <- pos$pxl_row_in_fullres
  }

  pos
}

read_scalefactors <- function(spatial_dir) {
  sf_file <- file.path(spatial_dir, "scalefactors_json.json")
  if (!file.exists(sf_file)) stop("找不到 scalefactors_json.json: ", spatial_dir)
  jsonlite::fromJSON(sf_file)
}

# -----------------------------
# sparse logCPM
# -----------------------------
calc_logcpm_sparse <- function(counts) {
  if (!inherits(counts, "dgCMatrix")) counts <- methods::as(counts, "dgCMatrix")
  lib_size <- Matrix::colSums(counts)
  lib_size[lib_size == 0] <- NA_real_

  logcpm <- counts
  # dgCMatrix 的 @x 按列存储；diff(@p) 是每一列非零元素个数
  col_rep <- rep(seq_along(lib_size), diff(logcpm@p))
  logcpm@x <- log1p(logcpm@x / lib_size[col_rep] * 1e6)
  logcpm@x[!is.finite(logcpm@x)] <- 0
  logcpm
}

# -----------------------------
# H&E plotting coordinate conversion
# -----------------------------
add_plot_xy <- function(df, img_h) {
  df |>
    dplyr::mutate(
      plot_x = pixel_x_lowres,
      plot_y = img_h - pixel_y_lowres
    )
}

# -----------------------------
# module score helpers
# -----------------------------
match_genes_case_insensitive <- function(mat_genes, gene_set) {
  idx <- which(toupper(mat_genes) %in% toupper(gene_set))
  unique(idx)
}

compute_gene_set_score <- function(logcpm, gene_set, min_genes = 3) {
  idx <- match_genes_case_insensitive(rownames(logcpm), gene_set)
  if (length(idx) < min_genes) {
    return(list(score = rep(NA_real_, ncol(logcpm)), n_genes = length(idx), genes_used = rownames(logcpm)[idx]))
  }
  score <- Matrix::colMeans(logcpm[idx, , drop = FALSE], na.rm = TRUE)
  list(score = as.numeric(score), n_genes = length(idx), genes_used = rownames(logcpm)[idx])
}

