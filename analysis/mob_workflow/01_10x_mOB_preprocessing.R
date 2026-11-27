# ============================================================
# 01_10x_mOB_preprocessing.R
# 目的：
# 1. 读取 10x Visium Adult Mouse Olfactory Bulb 的 filtered H5 表达矩阵
# 2. 读取 spatial/tissue_positions.csv 空间坐标
# 3. 只保留 in_tissue spots
# 4. 输出 CoSR 后续脚本可直接读取的：
#    - filtered_counts_final.csv
#    - filtered_logCPM_final.csv
#    - filtered_coords_final.csv
#    - preprocessing_10x_mOB_qc.csv
# 5. 输出 spot 坐标检查图和 H&E 低分辨率叠加检查图
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ------------------------------0. 路径设置------------------------------

project_root <- normalizePath(Sys.getenv("COSR_WORK_ROOT", unset = getwd()), mustWork = TRUE)

# 你刚刚下载并解压的 10x 数据目录
data_dir <- file.path(project_root, "data_10x_mOB")

# 10x spatial 文件夹
spatial_dir <- file.path(data_dir, "spatial")

# 10x 预处理结果单独放这里，不覆盖原 MERINGUE 的 processed_data
processed_10x_dir <- file.path(project_root, "processed_data_10x_mOB")

# 新版 10x 结果后面统一放这里
newresults_10x_root <- file.path(project_root, "newresults_10x_mOB")

if (dir.exists(processed_10x_dir)) {
  unlink(processed_10x_dir, recursive = TRUE, force = TRUE)
}

for (d in c(processed_10x_dir, newresults_10x_root)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

cat("10x mOB preprocessing 输出目录：\n")
cat(processed_10x_dir, "\n\n")

# ------------------------------1. 加载包------------------------------

cran_pkgs <- c("Matrix", "dplyr", "ggplot2", "png", "jsonlite")

for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
  library(p, character.only = TRUE)
}

# rhdf5 是 Bioconductor 包，用来直接读取 10x H5
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

if (!requireNamespace("rhdf5", quietly = TRUE)) {
  BiocManager::install("rhdf5", ask = FALSE, update = FALSE)
}

library(rhdf5)

# ------------------------------2. 自动寻找 H5 表达矩阵------------------------------

h5_files <- list.files(
  data_dir,
  pattern = "\\.h5$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(h5_files) == 0) {
  stop("在 data_10x_mOB 中找不到 .h5 文件，请确认 filtered HDF5 文件已下载。")
}

# 优先选择名字里含 filtered 的 H5
filtered_h5 <- h5_files[grepl("filtered", basename(h5_files), ignore.case = TRUE)]

if (length(filtered_h5) >= 1) {
  h5_file <- filtered_h5[1]
} else {
  h5_file <- h5_files[1]
}

cat("使用 H5 表达矩阵：\n")
cat(h5_file, "\n\n")

# ------------------------------3. 读取 10x H5 sparse matrix------------------------------

read_10x_h5_sparse <- function(h5_path) {
  
  data <- h5read(h5_path, "matrix/data")
  indices <- h5read(h5_path, "matrix/indices")
  indptr <- h5read(h5_path, "matrix/indptr")
  shape <- h5read(h5_path, "matrix/shape")
  barcodes <- h5read(h5_path, "matrix/barcodes")
  
  # 10x feature 名称可能在 features/name，也可能旧版本在 genes/name
  feature_names <- tryCatch(
    h5read(h5_path, "matrix/features/name"),
    error = function(e) NULL
  )
  
  if (is.null(feature_names)) {
    feature_names <- tryCatch(
      h5read(h5_path, "matrix/genes/name"),
      error = function(e) NULL
    )
  }
  
  if (is.null(feature_names)) {
    stop("无法在 H5 中读取 feature/gene names。")
  }
  
  feature_names <- make.unique(as.character(feature_names))
  barcodes <- as.character(barcodes)
  
  mat <- sparseMatrix(
    i = as.integer(indices) + 1,
    p = as.integer(indptr),
    x = as.numeric(data),
    dims = as.integer(shape),
    dimnames = list(feature_names, barcodes)
  )
  
  return(mat)
}

counts_mat <- read_10x_h5_sparse(h5_file)

cat("读取表达矩阵完成：\n")
cat("  genes/features:", nrow(counts_mat), "\n")
cat("  barcodes:", ncol(counts_mat), "\n\n")

# ------------------------------4. 读取 spatial positions------------------------------

if (!dir.exists(spatial_dir)) {
  stop("找不到 spatial 文件夹：", spatial_dir)
}

position_candidates <- c(
  file.path(spatial_dir, "tissue_positions.csv"),
  file.path(spatial_dir, "tissue_positions_list.csv")
)

position_file <- position_candidates[file.exists(position_candidates)][1]

if (is.na(position_file)) {
  stop("spatial 文件夹中找不到 tissue_positions.csv 或 tissue_positions_list.csv。")
}

cat("使用 spot 坐标文件：\n")
cat(position_file, "\n\n")

first_line <- readLines(position_file, n = 1)
has_header <- grepl("barcode", first_line, ignore.case = TRUE)

positions <- read.csv(
  position_file,
  header = has_header,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!has_header) {
  colnames(positions) <- c(
    "barcode",
    "in_tissue",
    "array_row",
    "array_col",
    "pxl_row_in_fullres",
    "pxl_col_in_fullres"
  )
}

required_cols <- c(
  "barcode",
  "in_tissue",
  "array_row",
  "array_col",
  "pxl_row_in_fullres",
  "pxl_col_in_fullres"
)

missing_cols <- setdiff(required_cols, colnames(positions))

if (length(missing_cols) > 0) {
  stop("tissue_positions 文件缺少这些列：", paste(missing_cols, collapse = ", "))
}

positions$barcode <- as.character(positions$barcode)

# 只保留组织内 spot
positions_tissue <- positions %>%
  filter(as.integer(in_tissue) == 1)

cat("spot 数量检查：\n")
cat("  所有 positions spots:", nrow(positions), "\n")
cat("  in_tissue spots:", nrow(positions_tissue), "\n\n")

# ------------------------------5. 匹配表达矩阵和 spatial 坐标------------------------------

common_barcodes <- intersect(colnames(counts_mat), positions_tissue$barcode)

cat("表达矩阵与 tissue positions 匹配情况：\n")
cat("  expression barcodes:", ncol(counts_mat), "\n")
cat("  tissue spots:", nrow(positions_tissue), "\n")
cat("  matched tissue barcodes:", length(common_barcodes), "\n\n")

if (length(common_barcodes) == 0) {
  stop("表达矩阵 barcode 和 spatial barcode 没有交集，请检查数据是否来自同一个样本。")
}

# 坐标顺序按表达矩阵列顺序排列，保证 counts/logCPM 列名和 coords$sample 完全一致
counts_mat <- counts_mat[, common_barcodes, drop = FALSE]

coords_df <- positions_tissue %>%
  filter(barcode %in% common_barcodes) %>%
  arrange(match(barcode, common_barcodes)) %>%
  transmute(
    sample = barcode,
    
    # 用 Visium array 坐标作为 GWR/CoSR 的空间坐标
    # array_col = x，array_row = y
    x = as.numeric(array_col),
    y = as.numeric(array_row),
    
    array_row = as.numeric(array_row),
    array_col = as.numeric(array_col),
    
    # full-resolution H&E 像素坐标，后面做 H&E overlay 用
    pixel_x_fullres = as.numeric(pxl_col_in_fullres),
    pixel_y_fullres = as.numeric(pxl_row_in_fullres),
    
    in_tissue = as.integer(in_tissue)
  )

stopifnot(all(colnames(counts_mat) == coords_df$sample))

cat("最终用于 CoSR 的 spot 数：", ncol(counts_mat), "\n\n")

# ------------------------------6. 基因过滤和 logCPM 归一化------------------------------

# 删除完全没有 reads 的基因
gene_total_counts <- Matrix::rowSums(counts_mat)
keep_genes <- gene_total_counts > 0

counts_mat <- counts_mat[keep_genes, , drop = FALSE]

cat("保留非零表达基因数：", nrow(counts_mat), "\n\n")

lib_size <- Matrix::colSums(counts_mat)

if (any(lib_size <= 0)) {
  stop("存在 library size <= 0 的 spot，请检查表达矩阵。")
}

# CPM + log1p
# 对 sparse matrix 直接做列归一化，避免不必要的大内存开销
cpm_mat <- t(t(counts_mat) / lib_size * 1e6)
logcpm_mat <- log1p(cpm_mat)

# ------------------------------7. 保存 CSV 结果------------------------------

# 注意：write.csv 会把 sparse matrix 转成普通矩阵，1185 spots 规模可以接受
counts_out <- as.matrix(counts_mat)
logcpm_out <- as.matrix(logcpm_mat)

write.csv(
  counts_out,
  file.path(processed_10x_dir, "filtered_counts_final.csv"),
  quote = FALSE
)

write.csv(
  logcpm_out,
  file.path(processed_10x_dir, "filtered_logCPM_final.csv"),
  quote = FALSE
)

write.csv(
  coords_df,
  file.path(processed_10x_dir, "filtered_coords_final.csv"),
  row.names = FALSE,
  quote = FALSE
)

qc_df <- data.frame(
  dataset = "10x_Visium_Adult_Mouse_Olfactory_Bulb",
  h5_file = basename(h5_file),
  position_file = basename(position_file),
  n_genes_nonzero = nrow(counts_mat),
  n_expression_barcodes = ncol(counts_mat),
  n_tissue_spots = nrow(coords_df),
  median_UMI_per_spot = median(lib_size),
  mean_UMI_per_spot = mean(lib_size),
  median_genes_per_spot = median(Matrix::colSums(counts_mat > 0)),
  mean_genes_per_spot = mean(Matrix::colSums(counts_mat > 0)),
  counts_coords_perfectly_matched = all(colnames(counts_mat) == coords_df$sample),
  stringsAsFactors = FALSE
)

write.csv(
  qc_df,
  file.path(processed_10x_dir, "preprocessing_10x_mOB_qc.csv"),
  row.names = FALSE
)

cat("QC summary:\n")
print(qc_df)
cat("\n")

# ------------------------------8. 输出坐标检查图------------------------------

p_array <- ggplot(coords_df, aes(x = x, y = y)) +
  geom_point(size = 1.2, alpha = 0.8) +
  coord_fixed() +
  scale_y_reverse() +
  labs(
    title = "10x mOB tissue spots in array coordinates",
    x = "Array column / Spatial Coordinate X",
    y = "Array row / Spatial Coordinate Y"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  file.path(processed_10x_dir, "check_10x_array_coordinates.png"),
  p_array,
  width = 5.5,
  height = 5,
  dpi = 300,
  bg = "white"
)

# ------------------------------9. 输出 H&E 低分辨率叠加检查图------------------------------

lowres_img_file <- file.path(spatial_dir, "tissue_lowres_image.png")
scalefactors_file <- file.path(spatial_dir, "scalefactors_json.json")

if (file.exists(lowres_img_file) && file.exists(scalefactors_file)) {
  
  scalefactors <- jsonlite::fromJSON(scalefactors_file)
  
  # Space Ranger 里通常有 tissue_lowres_scalef
  lowres_scale <- scalefactors$tissue_lowres_scalef
  
  if (is.null(lowres_scale)) {
    warning("scalefactors_json.json 中没有 tissue_lowres_scalef，跳过 H&E overlay。")
  } else {
    
    img <- png::readPNG(lowres_img_file)
    img_h <- dim(img)[1]
    img_w <- dim(img)[2]
    
    coords_lowres <- coords_df %>%
      mutate(
        pixel_x_lowres = pixel_x_fullres * lowres_scale,
        pixel_y_lowres = pixel_y_fullres * lowres_scale,
        plot_x = pixel_x_lowres,
        plot_y = img_h - pixel_y_lowres
      )
    
    p_he <- ggplot() +
      annotation_raster(
        img,
        xmin = 0,
        xmax = img_w,
        ymin = 0,
        ymax = img_h
      ) +
      geom_point(
        data = coords_lowres,
        aes(x = plot_x, y = plot_y),
        shape = 21,
        size = 0.45,
        stroke = 0.25,
        color = "black",
        fill = NA,
        alpha = 0.65
      ) +
      coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
      labs(
        title = "10x mOB spots over H&E low-resolution image",
        x = "Image pixel X",
        y = "Image pixel Y"
      ) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    ggsave(
      file.path(processed_10x_dir, "check_10x_spots_on_HE_lowres.png"),
      p_he,
      width = 6,
      height = 6,
      dpi = 300,
      bg = "white"
    )
  }
  
} else {
  warning("未找到 tissue_lowres_image.png 或 scalefactors_json.json，跳过 H&E overlay 检查图。")
}

# ------------------------------10. 完成提示------------------------------

cat("\n🎉 10x mOB preprocessing completed!\n")
cat("输出文件：\n")
cat(file.path(processed_10x_dir, "filtered_counts_final.csv"), "\n")
cat(file.path(processed_10x_dir, "filtered_logCPM_final.csv"), "\n")
cat(file.path(processed_10x_dir, "filtered_coords_final.csv"), "\n")
cat(file.path(processed_10x_dir, "preprocessing_10x_mOB_qc.csv"), "\n")
cat("\n下一步：用 processed_data_10x_mOB 作为输入，运行 10x 版 CoSR screening。\n")

