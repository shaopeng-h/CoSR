# ============================================================
# 01_lung_fibrosis_preprocessing.R
# Human IPF / HC Visium data from Franzen et al.
# Purpose:
#   1) 从 Space Ranger 原始输出读取 counts + spatial + H&E lowres
#   2) 过滤 tissue spots
#   3) 生成 sparse counts/logCPM RDS 和坐标 CSV
#   4) 为每张切片建立 H&E-aligned tissue axes: u_tissue / v_tissue
#   5) 生成 H&E spot overlay QC 图
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

check_required_packages(c(
  "Seurat", "Matrix", "jsonlite", "png", "ggplot2", "dplyr", "tibble", "readr"
))

library(Matrix)
library(ggplot2)
library(dplyr)
library(tibble)

cat("\n[01] Lung fibrosis Visium preprocessing starts...\n")

# 输出目录
out_sample_dir <- file.path(processed_root, "01_preprocessed_samples")
out_qc_dir     <- file.path(processed_root, "01_preprocessing_qc")
out_table_dir  <- file.path(processed_root, "tables")
dir.create(out_sample_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)

# 参数
min_detect_spots <- 3

# 读取 metadata
if (file.exists(metadata_file)) {
  metadata <- read.delim(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)
  write.csv(metadata, file.path(out_table_dir, "hs_visium_metadata_copy.csv"), row.names = FALSE)
  cat("Metadata columns:\n")
  print(colnames(metadata))
} else {
  warning("没有找到 metadata_file: ", metadata_file)
  metadata <- data.frame()
}

# 找 Space Ranger h5 文件
h5_files <- list.files(
  spaceranger_root,
  pattern = "filtered_feature_bc_matrix\\.h5$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(h5_files) == 0) {
  stop("没有在 spaceranger_root 中找到 filtered_feature_bc_matrix.h5: ", spaceranger_root)
}

cat("Found", length(h5_files), "filtered_feature_bc_matrix.h5 files.\n")
print(h5_files)

sample_summary_list <- list()

for (h5_file in h5_files) {

  sample_id <- extract_sample_id_from_h5(h5_file)
  sample_safe <- safe_name(sample_id)
  sample_out <- file.path(out_sample_dir, sample_safe)
  dir.create(sample_out, recursive = TRUE, showWarnings = FALSE)

  cat("\nProcessing sample:", sample_id, "\n")
  cat("H5:", h5_file, "\n")

  spatial_dir <- find_spatial_dir_from_h5(h5_file)
  if (is.na(spatial_dir)) {
    warning("找不到 spatial 目录，跳过 sample: ", sample_id)
    next
  }

  # 读取 counts
  counts_raw <- Seurat::Read10X_h5(h5_file)
  if (is.list(counts_raw)) {
    if ("Gene Expression" %in% names(counts_raw)) {
      counts_raw <- counts_raw[["Gene Expression"]]
    } else {
      counts_raw <- counts_raw[[1]]
    }
  }
  counts_raw <- methods::as(counts_raw, "dgCMatrix")

  # 读取坐标
  pos <- read_tissue_positions(spatial_dir)
  pos <- pos %>% filter(in_tissue == 1)

  # barcode 对齐
  common_bc <- intersect(colnames(counts_raw), pos$barcode)
  if (length(common_bc) == 0) {
    warning("counts barcode 和 tissue_positions barcode 没有交集，跳过 sample: ", sample_id)
    next
  }

  counts <- counts_raw[, common_bc, drop = FALSE]
  pos <- pos[match(common_bc, pos$barcode), , drop = FALSE]
  stopifnot(identical(colnames(counts), pos$barcode))

  # 基因过滤：只去掉几乎完全不表达的基因
  detect_spots <- Matrix::rowSums(counts > 0)
  keep_gene <- detect_spots >= min_detect_spots
  counts <- counts[keep_gene, , drop = FALSE]

  # logCPM sparse matrix
  logcpm <- calc_logcpm_sparse(counts)

  # scale factors + lowres image
  scalef <- read_scalefactors(spatial_dir)
  lowres_scale <- scalef$tissue_lowres_scalef
  lowres_img_file <- file.path(spatial_dir, "tissue_lowres_image.png")
  has_lowres <- file.exists(lowres_img_file)

  if (has_lowres) {
    he_img <- png::readPNG(lowres_img_file)
    img_h <- dim(he_img)[1]
    img_w <- dim(he_img)[2]
  } else {
    he_img <- NULL
    img_h <- NA_real_
    img_w <- NA_real_
  }

  # 坐标整理
  coords <- pos %>%
    transmute(
      sample = sample_id,
      barcode = barcode,
      in_tissue = in_tissue,
      array_row = array_row,
      array_col = array_col,
      pixel_x_fullres = pixel_x_fullres,
      pixel_y_fullres = pixel_y_fullres,
      pixel_x_lowres = pixel_x_fullres * lowres_scale,
      pixel_y_lowres = pixel_y_fullres * lowres_scale,
      x_HE_raw = pixel_x_fullres,
      y_HE_raw = -pixel_y_fullres
    )

  # PCA-based tissue intrinsic axes
  pca <- prcomp(coords[, c("x_HE_raw", "y_HE_raw")], center = TRUE, scale. = FALSE)
  coords$u_tissue_raw <- pca$x[, 1]
  coords$v_tissue_raw <- pca$x[, 2]
  coords$u_tissue <- as.numeric(scale(coords$u_tissue_raw))
  coords$v_tissue <- as.numeric(scale(coords$v_tissue_raw))

  # 兼容后续一般坐标名称
  coords$x_model <- coords$u_tissue
  coords$y_model <- coords$v_tissue
  coords$x <- coords$array_col
  coords$y <- coords$array_row

  # 保存
  saveRDS(counts, file.path(sample_out, "filtered_counts_sparse.rds"))
  saveRDS(logcpm, file.path(sample_out, "filtered_logCPM_sparse.rds"))
  write.csv(coords, file.path(sample_out, "filtered_coords_with_tissue_axes.csv"), row.names = FALSE)

  pca_info <- data.frame(
    sample = sample_id,
    component = c("u_tissue_major_axis", "v_tissue_minor_axis"),
    rotation_x_HE = pca$rotation[, 1:2]["x_HE_raw", ],
    rotation_y_HE = pca$rotation[, 1:2]["y_HE_raw", ],
    variance_explained = (pca$sdev^2 / sum(pca$sdev^2))[1:2]
  )
  write.csv(pca_info, file.path(sample_out, "tissue_intrinsic_coordinate_PCA_info.csv"), row.names = FALSE)

  # H&E overlay QC
  if (has_lowres) {
    coords_plot <- add_plot_xy(coords, img_h)

    p_qc <- ggplot() +
      annotation_raster(he_img, xmin = 0, xmax = img_w, ymin = 0, ymax = img_h) +
      geom_point(
        data = coords_plot,
        aes(x = plot_x, y = plot_y),
        shape = 21,
        size = 0.45,
        stroke = 0.22,
        color = "black",
        fill = NA,
        alpha = 0.65
      ) +
      coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
      labs(title = paste0(sample_id, " tissue spots over H&E lowres")) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))

    ggsave(
      file.path(out_qc_dir, paste0(sample_safe, "_spots_over_HE_lowres.png")),
      p_qc, width = 6.4, height = 6.0, dpi = 300, bg = "white"
    )

    # u / v QC map
    p_u <- ggplot() +
      annotation_raster(he_img, xmin = 0, xmax = img_w, ymin = 0, ymax = img_h) +
      geom_point(data = coords_plot, aes(x = plot_x, y = plot_y, color = u_tissue), size = 0.85, alpha = 0.85) +
      coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
      scale_color_viridis_c(option = "viridis", name = "u") +
      labs(title = paste0(sample_id, " tissue major axis u")) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
    ggsave(file.path(out_qc_dir, paste0(sample_safe, "_HE_tissue_major_axis_u.png")), p_u, width = 6.4, height = 6, dpi = 300, bg = "white")

    p_v <- ggplot() +
      annotation_raster(he_img, xmin = 0, xmax = img_w, ymin = 0, ymax = img_h) +
      geom_point(data = coords_plot, aes(x = plot_x, y = plot_y, color = v_tissue), size = 0.85, alpha = 0.85) +
      coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
      scale_color_viridis_c(option = "magma", name = "v") +
      labs(title = paste0(sample_id, " tissue minor axis v")) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
    ggsave(file.path(out_qc_dir, paste0(sample_safe, "_HE_tissue_minor_axis_v.png")), p_v, width = 6.4, height = 6, dpi = 300, bg = "white")
  }

  sample_summary_list[[length(sample_summary_list) + 1]] <- data.frame(
    sample = sample_id,
    sample_safe = sample_safe,
    h5_file = h5_file,
    spatial_dir = spatial_dir,
    n_genes_raw = nrow(counts_raw),
    n_genes_filtered = nrow(counts),
    n_tissue_spots = ncol(counts),
    has_lowres_image = has_lowres,
    lowres_scale = lowres_scale,
    stringsAsFactors = FALSE
  )
}

sample_summary <- bind_rows(sample_summary_list)
write.csv(sample_summary, file.path(out_table_dir, "lung_fibrosis_preprocessing_sample_summary.csv"), row.names = FALSE)

cat("\n[01] Done. Outputs:\n")
cat("Processed samples:", out_sample_dir, "\n")
cat("QC figures:", out_qc_dir, "\n")
cat("Summary:", file.path(out_table_dir, "lung_fibrosis_preprocessing_sample_summary.csv"), "\n")
