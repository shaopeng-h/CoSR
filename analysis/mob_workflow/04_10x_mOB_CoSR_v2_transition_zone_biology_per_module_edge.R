# ============================================================
# 04_10x_mOB_CoSR_v2_transition_zone_biology.R
# ============================================================
# 直接替换版：per-module expression-domain boundary validation
# ============================================================
#
# CoSR v2 的创新定位：
#   CoSR is a histology-aligned local spatial expression-change coefficient field.
#   它不是简单表达量图，也不是直接因果调控强度；
#   它用于描述基因/功能模块活性在组织空间中“哪里变化最强、沿什么方向变化、哪里模型可信”。
#
# 本脚本保留：
#   实验 2：已知 mOB marker modules 的表达空间图
#   实验 3：对 marker modules 计算 CoSR v2
#
# 本脚本重写：
#   实验 4：不再使用 global dominant-module boundary。
#   改为每个 module 单独定义 expression-domain boundary：
#     1. 对每个 module score 做空间平滑
#     2. 定义该 module 的 high-expression domain = smoothed score top 30%
#     3. 定义该 module 自己的 expression-domain edge / edge band
#     4. 验证该 module 的 CoSR magnitude 是否在自己的 domain edge 附近升高
#     5. 比较 CoSR-high 与 expression-high 是否低重叠，以及 CoSR-high 是否更靠近 domain edge
#
# 输入：
#   C:/app_yingyong/RStudio/d/GWR/processed_data_10x_mOB/filtered_logCPM_final.csv
#   C:/app_yingyong/RStudio/d/GWR/processed_data_10x_mOB/filtered_coords_final.csv
#   C:/app_yingyong/RStudio/d/GWR/data_10x_mOB/spatial/tissue_lowres_image.png
#   C:/app_yingyong/RStudio/d/GWR/data_10x_mOB/spatial/scalefactors_json.json
#
# 可选输入：
#   C:/app_yingyong/RStudio/d/GWR/newresults_10x_mOB/Histology_aligned_local_CoSR_v2/
#     01_tissue_coordinate_system/coords_with_HE_and_tissue_axes.csv
#
# 输出：
#   C:/app_yingyong/RStudio/d/GWR/newresults_10x_mOB/CoSR_v2_mOB_transition_biology/
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ------------------------------0. 路径与参数------------------------------

project_root <- normalizePath(Sys.getenv("COSR_WORK_ROOT", unset = getwd()), mustWork = TRUE)

processed_dir <- file.path(project_root, "processed_data_10x_mOB")
spatial_dir <- file.path(project_root, "data_10x_mOB", "spatial")

v2_root <- file.path(
  project_root,
  "newresults_10x_mOB",
  "Histology_aligned_local_CoSR_v2"
)

coords_v2_file <- file.path(
  v2_root,
  "01_tissue_coordinate_system",
  "coords_with_HE_and_tissue_axes.csv"
)

out_root <- file.path(
  project_root,
  "newresults_10x_mOB",
  "CoSR_v2_mOB_transition_biology"
)

dir_tables <- file.path(out_root, "tables")
dir_module_expr <- file.path(out_root, "01_marker_module_expression")
dir_module_cosr <- file.path(out_root, "02_marker_module_CoSR_v2")
dir_transition <- file.path(out_root, "03_per_module_domain_edge_validation")
dir_summary <- file.path(out_root, "04_summary_figures")

# 直接覆盖旧输出，不保留阶段性备份
if (dir.exists(out_root)) {
  unlink(out_root, recursive = TRUE, force = TRUE)
}

for (d in c(out_root, dir_tables, dir_module_expr, dir_module_cosr, dir_transition, dir_summary)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# CoSR v2 bandwidth
adapt_values <- c(0.03, 0.05, 0.075, 0.10)
main_adapt <- 0.05

# 每个 module 单独定义 expression-domain edge 的参数
domain_top_fraction <- 0.30       # high-expression domain = top 30% smoothed module score
expression_high_fraction <- 0.20  # expression-high = top 20%，用于和 CoSR-high 比较
cosr_high_fraction <- 0.20        # CoSR-high = top 20%

smooth_k <- 18                    # 平滑 module score 的邻居数
edge_k <- 8                       # 判断 domain edge 的邻居数
distance_edge_k <- 8              # 用于空间邻居和边界距离

# domain edge 定义：
# high domain spot 如果邻居里有一定比例 non-high，则认为处于 high-domain 内侧边缘；
# non-domain spot 如果邻居里有一定比例 high，则认为处于 high-domain 外侧边缘。
edge_neighbor_frac_min <- 0.20

# interior 定义：
# high domain spot 如果邻居几乎都还是 high，则认为是 expression-domain interior。
interior_high_neighbor_frac_min <- 0.85

# CoSR 局部回归参数
min_neighbors <- 30

# filtered vector plot
vector_localR2_cutoff <- 0.10
vector_top_fraction <- 0.30
max_arrows <- 180

cat("输出目录：", out_root, "\n")
cat("主展示 bandwidth main_adapt =", main_adapt, "\n")
cat("per-module domain top fraction =", domain_top_fraction, "\n")
cat("module score smoothing k =", smooth_k, "\n\n")

# ------------------------------1. 加载包------------------------------

pkgs <- c(
  "dplyr", "tibble", "tidyr", "ggplot2", "viridis",
  "png", "jsonlite", "grid", "scales"
)

for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
  library(p, character.only = TRUE)
}

# ------------------------------2. 读取表达矩阵和坐标------------------------------

logcpm_file <- file.path(processed_dir, "filtered_logCPM_final.csv")
coords_file <- file.path(processed_dir, "filtered_coords_final.csv")

if (!file.exists(logcpm_file)) stop("找不到表达矩阵：", logcpm_file)
if (!file.exists(coords_file)) stop("找不到坐标文件：", coords_file)

expr_df <- read.csv(
  logcpm_file,
  row.names = 1,
  check.names = FALSE
)

coords_raw <- read.csv(
  coords_file,
  check.names = FALSE
)

colnames(expr_df) <- tolower(colnames(expr_df))
coords_raw$sample <- tolower(coords_raw$sample)

if (!all(colnames(expr_df) == coords_raw$sample)) {
  stop("表达矩阵列名和 coords_raw$sample 不一致，请先检查 01 预处理。")
}

expr_mat <- as.matrix(expr_df)

cat("读取表达矩阵完成：\n")
cat("  genes =", nrow(expr_mat), "\n")
cat("  spots =", ncol(expr_mat), "\n\n")

# ------------------------------3. 读取或重建 H&E-aligned tissue coordinates------------------------------

if (file.exists(coords_v2_file)) {

  coords_df <- read.csv(coords_v2_file, check.names = FALSE)
  coords_df$sample <- tolower(coords_df$sample)

  coords_df <- coords_df[match(colnames(expr_mat), coords_df$sample), ]

  if (!all(coords_df$sample == colnames(expr_mat))) {
    stop("coords_v2_file 的 sample 和表达矩阵列名无法匹配。")
  }

  cat("已读取 CoSR v2 坐标文件：\n", coords_v2_file, "\n\n")

} else {

  cat("未找到 CoSR v2 坐标文件，重新构建 tissue coordinates。\n")

  coords_df <- coords_raw %>%
    mutate(
      x_HE_raw = as.numeric(pixel_x_fullres),
      y_HE_raw = -as.numeric(pixel_y_fullres)
    )

  he_xy <- as.matrix(coords_df[, c("x_HE_raw", "y_HE_raw")])
  he_center <- colMeans(he_xy, na.rm = TRUE)
  he_xy_centered <- sweep(he_xy, 2, he_center, "-")

  pca_he <- prcomp(he_xy_centered, center = FALSE, scale. = FALSE)
  pc_scores <- pca_he$x[, 1:2, drop = FALSE]
  colnames(pc_scores) <- c("u_raw", "v_raw")

  if (cor(pc_scores[, 1], coords_df$x_HE_raw, use = "complete.obs") < 0) {
    pc_scores[, 1] <- -pc_scores[, 1]
  }
  if (cor(pc_scores[, 2], coords_df$y_HE_raw, use = "complete.obs") < 0) {
    pc_scores[, 2] <- -pc_scores[, 2]
  }

  coords_df$u_tissue <- as.numeric(scale(pc_scores[, 1]))
  coords_df$v_tissue <- as.numeric(scale(pc_scores[, 2]))
  coords_df$x_HE <- as.numeric(scale(coords_df$x_HE_raw))
  coords_df$y_HE <- as.numeric(scale(coords_df$y_HE_raw))
}

lowres_img_file <- file.path(spatial_dir, "tissue_lowres_image.png")
scalefactors_file <- file.path(spatial_dir, "scalefactors_json.json")

has_he <- file.exists(lowres_img_file) && file.exists(scalefactors_file)

if (has_he) {
  he_img <- png::readPNG(lowres_img_file)
  img_h <- dim(he_img)[1]
  img_w <- dim(he_img)[2]
  scalefactors <- jsonlite::fromJSON(scalefactors_file)
  lowres_scale <- scalefactors$tissue_lowres_scalef

  if (!"pixel_x_lowres" %in% colnames(coords_df)) {
    coords_df$pixel_x_lowres <- coords_df$pixel_x_fullres * lowres_scale
  }
  if (!"pixel_y_lowres" %in% colnames(coords_df)) {
    coords_df$pixel_y_lowres <- coords_df$pixel_y_fullres * lowres_scale
  }
  add_plot_xy <- function(df) {
    df %>%
      mutate(
        plot_x = pixel_x_lowres,
        plot_y = img_h - pixel_y_lowres
      )
  }
  
  coords_df <- add_plot_xy(coords_df)
} else {
  warning("没有找到 H&E image 或 scalefactors，H&E overlay 图会被跳过。")
}

write.csv(
  coords_df,
  file.path(dir_tables, "coords_used_for_transition_biology.csv"),
  row.names = FALSE
)

# ------------------------------4. mOB marker modules------------------------------

marker_modules <- list(
  Olfactory_sensory_input = c(
    "Omp", "Gnal", "Adcy3", "Cnga2", "Cnga4", "Ano2", "Gng13", "Rtp1", "Rtp2"
  ),
  Mitral_tufted_neuron = c(
    "Tbx21", "Slc17a7", "Pcp4", "Reln", "Tbr1", "Neurod6", "Satb2"
  ),
  GABAergic_interneuron = c(
    "Gad1", "Gad2", "Slc6a1", "Dlx1", "Dlx2", "Calb2", "Th", "Pax6", "Sst"
  ),
  Astrocyte_glia = c(
    "Aldoc", "Gfap", "Aqp4", "Slc1a3", "S100b", "Sox9", "Fgfr3"
  ),
  Oligodendrocyte_myelin = c(
    "Mbp", "Plp1", "Mog", "Mobp", "Sox10", "Cnp", "Mag"
  ),
  Endothelial_vascular = c(
    "Cldn5", "Pecam1", "Kdr", "Flt1", "Vwf", "Rgs5", "Acta2"
  )
)

present_genes <- rownames(expr_mat)

module_gene_table <- bind_rows(lapply(names(marker_modules), function(m) {
  genes <- marker_modules[[m]]
  data.frame(
    module = m,
    gene = genes,
    present = genes %in% present_genes,
    stringsAsFactors = FALSE
  )
}))

write.csv(
  module_gene_table,
  file.path(dir_tables, "marker_module_gene_presence.csv"),
  row.names = FALSE
)

module_genes_used <- lapply(marker_modules, function(g) intersect(g, present_genes))
module_genes_used <- module_genes_used[sapply(module_genes_used, length) >= 2]

if (length(module_genes_used) < 3) {
  stop("可用 marker modules 少于 3 个。请检查基因名大小写或调整 marker genes。")
}

cat("实际使用的 marker modules：\n")
print(sapply(module_genes_used, length))
cat("\n")

write.csv(
  bind_rows(lapply(names(module_genes_used), function(m) {
    data.frame(module = m, gene = module_genes_used[[m]])
  })),
  file.path(dir_tables, "marker_module_genes_used.csv"),
  row.names = FALSE
)

# ------------------------------5. 计算 marker module scores------------------------------

compute_module_score <- function(expr_mat, genes) {

  sub <- expr_mat[genes, , drop = FALSE]

  gene_sd <- apply(sub, 1, sd, na.rm = TRUE)
  sub <- sub[is.finite(gene_sd) & gene_sd > 0, , drop = FALSE]

  if (nrow(sub) == 0) {
    return(rep(NA_real_, ncol(expr_mat)))
  }

  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

module_score_mat <- sapply(names(module_genes_used), function(m) {
  compute_module_score(expr_mat, module_genes_used[[m]])
})

module_score_mat <- as.matrix(module_score_mat)
rownames(module_score_mat) <- colnames(expr_mat)

module_names <- colnames(module_score_mat)

module_scores_df <- data.frame(
  sample = rownames(module_score_mat),
  module_score_mat,
  check.names = FALSE
)

write.csv(
  module_scores_df,
  file.path(dir_tables, "marker_module_scores_by_spot.csv"),
  row.names = FALSE
)

# ------------------------------6. 空间邻居和空间平滑函数------------------------------

coords_model <- as.matrix(coords_df[, c("u_tissue", "v_tissue")])
dist_mat <- as.matrix(dist(coords_model))

get_knn_indices <- function(dist_mat, k = 6, include_self = FALSE) {
  n <- nrow(dist_mat)
  lapply(seq_len(n), function(i) {
    ord <- order(dist_mat[i, ], decreasing = FALSE)
    if (include_self) {
      ord[1:min(k, n)]
    } else {
      ord[2:min(k + 1, n)]
    }
  })
}

smooth_vector_knn <- function(x, dist_mat, k = 18) {
  idx_list <- get_knn_indices(dist_mat, k = k, include_self = TRUE)
  sapply(idx_list, function(idx) mean(x[idx], na.rm = TRUE))
}

smooth_scores_mat <- sapply(module_names, function(m) {
  smooth_vector_knn(module_score_mat[, m], dist_mat, k = smooth_k)
})
smooth_scores_mat <- as.matrix(smooth_scores_mat)
rownames(smooth_scores_mat) <- rownames(module_score_mat)
colnames(smooth_scores_mat) <- paste0(module_names, "_smooth")

smooth_scores_df <- data.frame(
  sample = rownames(smooth_scores_mat),
  smooth_scores_mat,
  check.names = FALSE
)

write.csv(
  smooth_scores_df,
  file.path(dir_tables, "smoothed_marker_module_scores_by_spot.csv"),
  row.names = FALSE
)

# ------------------------------7. 绘图函数------------------------------

safe_name <- function(x) {
  gsub("[^A-Za-z0-9_\\-]", "_", x)
}

safe_bw <- function(a) {
  gsub("\\.", "p", as.character(a))
}

plot_he_overlay_continuous <- function(df, value_col, title, legend_title, file_path,
                                       option = "viridis", point_size = 1.05) {
  if (!has_he) return(NULL)
  
  df_plot <- add_plot_xy(df)
  
  p <- ggplot() +
    annotation_raster(
      he_img,
      xmin = 0,
      xmax = img_w,
      ymin = 0,
      ymax = img_h
    ) +
    geom_point(
      data = df_plot,
      aes(x = plot_x, y = plot_y, color = .data[[value_col]]),
      size = point_size,
      alpha = 0.88
    ) +
    coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
    scale_color_viridis(option = option, name = legend_title) +
    labs(title = title) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )
  
  ggsave(file_path, p, width = 6.4, height = 6, dpi = 300, bg = "white")
}

plot_he_overlay_discrete <- function(df, value_col, title, file_path, point_size = 1.05) {
  if (!has_he) return(NULL)
  
  df_plot <- add_plot_xy(df)
  
  p <- ggplot() +
    annotation_raster(
      he_img,
      xmin = 0,
      xmax = img_w,
      ymin = 0,
      ymax = img_h
    ) +
    geom_point(
      data = df_plot,
      aes(x = plot_x, y = plot_y, color = .data[[value_col]]),
      size = point_size,
      alpha = 0.88
    ) +
    coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
    labs(title = title, color = value_col) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )
  
  ggsave(file_path, p, width = 6.4, height = 6, dpi = 300, bg = "white")
}

# ------------------------------8. 实验 2：marker module expression maps------------------------------

cat("实验 2：绘制 marker module expression maps 和 smoothed expression-domain maps...\n")

plot_df_base <- coords_df %>%
  left_join(module_scores_df, by = "sample") %>%
  left_join(smooth_scores_df, by = "sample")

for (m in module_names) {

  sm <- safe_name(m)
  smooth_col <- paste0(m, "_smooth")

  plot_he_overlay_continuous(
    df = plot_df_base,
    value_col = m,
    title = paste0(m, " module score over H&E"),
    legend_title = "module\nscore",
    file_path = file.path(dir_module_expr, paste0("HE_module_score_", sm, ".png")),
    option = "viridis",
    point_size = 1.05
  )

  plot_he_overlay_continuous(
    df = plot_df_base,
    value_col = smooth_col,
    title = paste0(m, " smoothed module score over H&E"),
    legend_title = "smoothed\nscore",
    file_path = file.path(dir_module_expr, paste0("HE_smoothed_module_score_", sm, ".png")),
    option = "viridis",
    point_size = 1.05
  )
}

cat("✅ marker module expression maps finished.\n\n")

# ------------------------------9. CoSR v2 local centered regression for module scores------------------------------

precompute_neighbors <- function(dist_mat, adapt, min_neighbors = 30) {

  n <- nrow(dist_mat)
  k <- max(min_neighbors, ceiling(adapt * n))
  k <- min(k, n)

  idx_list <- vector("list", n)
  w_list <- vector("list", n)

  for (i in seq_len(n)) {
    ord <- order(dist_mat[i, ], decreasing = FALSE)
    idx <- ord[1:k]
    d <- dist_mat[i, idx]
    h <- max(d)

    if (!is.finite(h) || h == 0) {
      w <- rep(1, length(idx))
    } else {
      w <- exp(-0.5 * (d / h)^2)
    }

    idx_list[[i]] <- idx
    w_list[[i]] <- w
  }

  list(k = k, idx = idx_list, w = w_list)
}

neighbor_cache <- lapply(adapt_values, function(a) {
  precompute_neighbors(dist_mat, a, min_neighbors = min_neighbors)
})
names(neighbor_cache) <- as.character(adapt_values)

weighted_local_r2 <- function(y, yhat, w) {
  ybar <- weighted.mean(y, w, na.rm = TRUE)
  sse <- sum(w * (y - yhat)^2, na.rm = TRUE)
  sst <- sum(w * (y - ybar)^2, na.rm = TRUE)
  if (!is.finite(sst) || sst <= 0) return(NA_real_)
  1 - sse / sst
}

run_local_cosr_for_vector <- function(value_vec, name, adapt, coords_df, neighbor_cache) {

  cat("  CoSR module:", name, "| adapt =", adapt, "\n")

  n <- length(value_vec)
  cache <- neighbor_cache[[as.character(adapt)]]
  idx_list <- cache$idx
  w_list <- cache$w

  CoSRu <- rep(NA_real_, n)
  CoSRv <- rep(NA_real_, n)
  intercept <- rep(NA_real_, n)
  localR2 <- rep(NA_real_, n)

  u <- coords_df$u_tissue
  v <- coords_df$v_tissue

  for (i in seq_len(n)) {

    idx <- idx_list[[i]]
    w <- w_list[[i]]

    y <- value_vec[idx]
    du <- u[idx] - u[i]
    dv <- v[idx] - v[i]

    good <- is.finite(y) & is.finite(du) & is.finite(dv) & is.finite(w) & w > 0

    if (sum(good) < 8) next

    X <- cbind(
      intercept = 1,
      du = du[good],
      dv = dv[good]
    )

    y_good <- y[good]
    w_good <- w[good]

    fit <- tryCatch(
      lm.wfit(x = X, y = y_good, w = w_good),
      error = function(e) NULL
    )

    if (is.null(fit)) next
    if (length(fit$coefficients) < 3) next

    coefs <- fit$coefficients
    intercept[i] <- coefs[1]
    CoSRu[i] <- coefs[2]
    CoSRv[i] <- coefs[3]

    yhat <- as.vector(X %*% coefs)
    localR2[i] <- weighted_local_r2(y_good, yhat, w_good)
  }

  CoSR_magnitude <- sqrt(CoSRu^2 + CoSRv^2)
  CoSR_direction <- atan2(CoSRv, CoSRu)

  full_df <- data.frame(
    sample = coords_df$sample,
    module = name,
    adapt_value = adapt,
    module_score = value_vec,
    CoSRu = CoSRu,
    CoSRv = CoSRv,
    CoSR_magnitude = CoSR_magnitude,
    CoSR_direction = CoSR_direction,
    localR2 = localR2,
    n_neighbors = cache$k,
    u_tissue = coords_df$u_tissue,
    v_tissue = coords_df$v_tissue,
    x = coords_df$x,
    y = coords_df$y,
    pixel_x_lowres = coords_df$pixel_x_lowres,
    pixel_y_lowres = coords_df$pixel_y_lowres,
    stringsAsFactors = FALSE
  )

  summary_df <- data.frame(
    module = name,
    adapt_value = adapt,
    n_neighbors = cache$k,
    mean_module_score = mean(value_vec, na.rm = TRUE),
    sd_module_score = sd(value_vec, na.rm = TRUE),
    mean_localR2 = mean(localR2, na.rm = TRUE),
    median_localR2 = median(localR2, na.rm = TRUE),
    mean_CoSR_magnitude = mean(CoSR_magnitude, na.rm = TRUE),
    median_CoSR_magnitude = median(CoSR_magnitude, na.rm = TRUE),
    sd_CoSR_magnitude = sd(CoSR_magnitude, na.rm = TRUE),
    iqr_CoSR_magnitude = IQR(CoSR_magnitude, na.rm = TRUE),
    cor_score_CoSR_magnitude = suppressWarnings(cor(value_vec, CoSR_magnitude, use = "complete.obs")),
    r2_CoSR_magnitude_explained_by_score = tryCatch(
      summary(lm(CoSR_magnitude ~ value_vec))$r.squared,
      error = function(e) NA_real_
    ),
    stringsAsFactors = FALSE
  )

  list(full = full_df, summary = summary_df)
}

# ------------------------------10. 实验 3：marker module CoSR v2------------------------------

cat("实验 3：对 marker modules 计算 CoSR v2...\n")

module_cosr_list <- list()
counter <- 1

for (m in module_names) {
  vec <- module_score_mat[, m]
  for (a in adapt_values) {
    module_cosr_list[[counter]] <- run_local_cosr_for_vector(
      value_vec = vec,
      name = m,
      adapt = a,
      coords_df = coords_df,
      neighbor_cache = neighbor_cache
    )
    counter <- counter + 1
  }
}

module_cosr_full <- bind_rows(lapply(module_cosr_list, `[[`, "full"))
module_cosr_summary <- bind_rows(lapply(module_cosr_list, `[[`, "summary"))

write.csv(
  module_cosr_full,
  file.path(dir_tables, "marker_module_CoSR_v2_full.csv"),
  row.names = FALSE
)

write.csv(
  module_cosr_summary,
  file.path(dir_tables, "marker_module_CoSR_v2_summary_by_module_bw.csv"),
  row.names = FALSE
)

module_cosr_main <- module_cosr_full %>%
  filter(adapt_value == main_adapt)

for (m in module_names) {

  df_m <- module_cosr_main %>% filter(module == m)
  sm <- safe_name(m)

  plot_he_overlay_continuous(
    df = df_m,
    value_col = "CoSR_magnitude",
    title = paste0(m, " module local CoSR magnitude, adapt = ", main_adapt),
    legend_title = "|CoSR|",
    file_path = file.path(dir_module_cosr, paste0("HE_module_CoSR_magnitude_", sm, "_adapt_", safe_bw(main_adapt), ".png")),
    option = "magma",
    point_size = 1.05
  )

  plot_he_overlay_continuous(
    df = df_m,
    value_col = "localR2",
    title = paste0(m, " module local R², adapt = ", main_adapt),
    legend_title = "local R²",
    file_path = file.path(dir_module_cosr, paste0("HE_module_localR2_", sm, "_adapt_", safe_bw(main_adapt), ".png")),
    option = "cividis",
    point_size = 1.05
  )

  if (has_he) {
    df_arrow <- df_m %>%
      filter(is.finite(CoSRu), is.finite(CoSRv), is.finite(CoSR_magnitude), is.finite(localR2)) %>%
      mutate(
        high_mag_cutoff = quantile(CoSR_magnitude, probs = 1 - vector_top_fraction, na.rm = TRUE),
        use_arrow = localR2 >= vector_localR2_cutoff & CoSR_magnitude >= high_mag_cutoff,
        vec_norm = sqrt(CoSRu^2 + CoSRv^2),
        au = ifelse(vec_norm > 0, CoSRu / vec_norm, 0),
        av = ifelse(vec_norm > 0, CoSRv / vec_norm, 0)
      ) %>%
      filter(use_arrow)

    set.seed(123)
    if (nrow(df_arrow) > max_arrows) {
      df_arrow <- df_arrow %>% slice_sample(n = max_arrows)
    }

    arrow_len_pixel <- 10

    df_m_plot <- add_plot_xy(df_m)
    df_arrow_plot <- add_plot_xy(df_arrow)
    
    p_vec <- ggplot() +
      annotation_raster(he_img, xmin = 0, xmax = img_w, ymin = 0, ymax = img_h) +
      geom_point(
        data = df_m_plot,
        aes(x = plot_x, y = plot_y, color = CoSR_magnitude),
        size = 0.85,
        alpha = 0.78
      ) +
      geom_segment(
        data = df_arrow_plot,
        aes(
          x = plot_x,
          y = plot_y,
          xend = plot_x + arrow_len_pixel * av,
          yend = plot_y + arrow_len_pixel * au
        ),
        arrow = arrow(length = unit(0.045, "inches")),
        linewidth = 0.25,
        alpha = 0.75,
        inherit.aes = FALSE
      ) +
      coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
      scale_color_viridis(option = "magma", name = "|CoSR|") +
      labs(
        title = paste0(m, " module filtered CoSR vector over H&E, adapt = ", main_adapt)
      ) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right"
      )

    ggsave(
      file.path(dir_module_cosr, paste0("HE_module_filtered_vector_", sm, "_adapt_", safe_bw(main_adapt), ".png")),
      p_vec,
      width = 6.4,
      height = 6,
      dpi = 300,
      bg = "white"
    )
  }
}

cat("✅ marker module CoSR v2 finished.\n\n")

# ------------------------------11. 方案 B：per-module expression-domain edge------------------------------

cat("实验 4：per-module expression-domain edge validation...\n")

edge_idx <- get_knn_indices(dist_mat, k = edge_k, include_self = FALSE)

compute_domain_edge_for_module <- function(module_name) {

  raw_score <- module_score_mat[, module_name]
  smooth_score <- smooth_scores_mat[, paste0(module_name, "_smooth")]

  domain_cut <- quantile(smooth_score, probs = 1 - domain_top_fraction, na.rm = TRUE)
  expr_high_cut <- quantile(smooth_score, probs = 1 - expression_high_fraction, na.rm = TRUE)

  in_domain <- smooth_score >= domain_cut
  expression_high <- smooth_score >= expr_high_cut

  neighbor_high_fraction <- sapply(seq_along(in_domain), function(i) {
    mean(in_domain[edge_idx[[i]]], na.rm = TRUE)
  })

  neighbor_non_domain_fraction <- 1 - neighbor_high_fraction

  domain_inner_edge <- in_domain & neighbor_non_domain_fraction >= edge_neighbor_frac_min
  domain_outer_edge <- (!in_domain) & neighbor_high_fraction >= edge_neighbor_frac_min
  domain_edge_band <- domain_inner_edge | domain_outer_edge

  domain_interior <- in_domain & neighbor_high_fraction >= interior_high_neighbor_frac_min
  non_domain_background <- (!in_domain) & neighbor_high_fraction <= edge_neighbor_frac_min

  # 每个 spot 到最近 edge band 的距离
  edge_coords <- coords_model[domain_edge_band, , drop = FALSE]
  distance_to_domain_edge <- rep(NA_real_, nrow(coords_model))

  if (nrow(edge_coords) > 0) {
    for (i in seq_len(nrow(coords_model))) {
      d <- sqrt(rowSums((sweep(edge_coords, 2, coords_model[i, ], "-"))^2))
      distance_to_domain_edge[i] <- min(d, na.rm = TRUE)
    }
  }

  data.frame(
    sample = coords_df$sample,
    module = module_name,
    module_score = raw_score,
    smoothed_module_score = smooth_score,
    domain_cutoff_top30 = as.numeric(domain_cut),
    expression_high_cutoff_top20 = as.numeric(expr_high_cut),
    in_expression_domain_top30 = in_domain,
    expression_high_top20 = expression_high,
    neighbor_high_domain_fraction = neighbor_high_fraction,
    domain_inner_edge = domain_inner_edge,
    domain_outer_edge = domain_outer_edge,
    domain_edge_band = domain_edge_band,
    domain_interior = domain_interior,
    non_domain_background = non_domain_background,
    domain_region = case_when(
      domain_inner_edge ~ "inner_edge",
      domain_outer_edge ~ "outer_edge",
      domain_interior ~ "domain_interior",
      non_domain_background ~ "non_domain_background",
      in_domain ~ "domain_non_edge",
      TRUE ~ "non_domain_other"
    ),
    edge_vs_interior_group = case_when(
      domain_edge_band ~ "domain_edge_band",
      domain_interior ~ "domain_interior",
      TRUE ~ NA_character_
    ),
    edge_vs_nonedge_group = case_when(
      domain_edge_band ~ "domain_edge_band",
      !domain_edge_band ~ "non_edge_area"
    ),
    distance_to_domain_edge = distance_to_domain_edge,
    stringsAsFactors = FALSE
  )
}

domain_edge_df <- bind_rows(lapply(module_names, compute_domain_edge_for_module))

write.csv(
  domain_edge_df,
  file.path(dir_tables, "per_module_expression_domain_edge_by_spot.csv"),
  row.names = FALSE
)

domain_edge_summary <- domain_edge_df %>%
  group_by(module) %>%
  summarise(
    n_spots = n(),
    n_expression_domain_top30 = sum(in_expression_domain_top30, na.rm = TRUE),
    n_expression_high_top20 = sum(expression_high_top20, na.rm = TRUE),
    n_domain_inner_edge = sum(domain_inner_edge, na.rm = TRUE),
    n_domain_outer_edge = sum(domain_outer_edge, na.rm = TRUE),
    n_domain_edge_band = sum(domain_edge_band, na.rm = TRUE),
    n_domain_interior = sum(domain_interior, na.rm = TRUE),
    n_non_domain_background = sum(non_domain_background, na.rm = TRUE),
    edge_band_fraction = mean(domain_edge_band, na.rm = TRUE),
    domain_interior_fraction = mean(domain_interior, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  domain_edge_summary,
  file.path(dir_tables, "per_module_expression_domain_edge_summary.csv"),
  row.names = FALSE
)

# 绘制每个 module 的 smoothed score / expression domain / domain edge
for (m in module_names) {

  sm <- safe_name(m)
  df_m <- coords_df %>%
    left_join(domain_edge_df %>% filter(module == m), by = "sample")

  plot_he_overlay_continuous(
    df = df_m,
    value_col = "smoothed_module_score",
    title = paste0(m, " smoothed expression score"),
    legend_title = "smoothed\nscore",
    file_path = file.path(dir_transition, paste0("HE_", sm, "_smoothed_expression_score.png")),
    option = "viridis",
    point_size = 1.05
  )

  plot_he_overlay_discrete(
    df = df_m,
    value_col = "domain_region",
    title = paste0(m, " per-module expression-domain edge"),
    file_path = file.path(dir_transition, paste0("HE_", sm, "_expression_domain_edge_regions.png")),
    point_size = 1.05
  )

  plot_he_overlay_continuous(
    df = df_m,
    value_col = "distance_to_domain_edge",
    title = paste0(m, " distance to expression-domain edge"),
    legend_title = "distance",
    file_path = file.path(dir_transition, paste0("HE_", sm, "_distance_to_domain_edge.png")),
    option = "viridis",
    point_size = 1.05
  )
}

cat("Domain edge summary:\n")
print(domain_edge_summary)
cat("\n")

# ------------------------------12. Edge enrichment: CoSR magnitude at each module's own domain edge------------------------------

cat("实验 4A：比较 domain edge vs domain interior / non-edge...\n")

cosr_edge_df <- module_cosr_main %>%
  left_join(
    domain_edge_df %>%
      select(
        sample, module,
        smoothed_module_score,
        in_expression_domain_top30,
        expression_high_top20,
        neighbor_high_domain_fraction,
        domain_inner_edge,
        domain_outer_edge,
        domain_edge_band,
        domain_interior,
        non_domain_background,
        domain_region,
        edge_vs_interior_group,
        edge_vs_nonedge_group,
        distance_to_domain_edge
      ),
    by = c("sample", "module")
  )

write.csv(
  cosr_edge_df,
  file.path(dir_tables, "module_CoSR_with_per_module_domain_edge.csv"),
  row.names = FALSE
)

edge_enrichment_stats <- cosr_edge_df %>%
  group_by(module) %>%
  summarise(
    n_edge_band = sum(domain_edge_band, na.rm = TRUE),
    n_domain_interior = sum(domain_interior, na.rm = TRUE),
    n_non_edge_area = sum(!domain_edge_band, na.rm = TRUE),

    median_CoSR_edge_band =
      median(CoSR_magnitude[domain_edge_band], na.rm = TRUE),
    median_CoSR_domain_interior =
      median(CoSR_magnitude[domain_interior], na.rm = TRUE),
    median_CoSR_non_edge_area =
      median(CoSR_magnitude[!domain_edge_band], na.rm = TRUE),

    mean_CoSR_edge_band =
      mean(CoSR_magnitude[domain_edge_band], na.rm = TRUE),
    mean_CoSR_domain_interior =
      mean(CoSR_magnitude[domain_interior], na.rm = TRUE),
    mean_CoSR_non_edge_area =
      mean(CoSR_magnitude[!domain_edge_band], na.rm = TRUE),

    median_diff_edge_minus_interior =
      median_CoSR_edge_band - median_CoSR_domain_interior,
    median_diff_edge_minus_non_edge =
      median_CoSR_edge_band - median_CoSR_non_edge_area,

    wilcox_p_edge_vs_interior = tryCatch(
      wilcox.test(
        CoSR_magnitude[edge_vs_interior_group == "domain_edge_band"],
        CoSR_magnitude[edge_vs_interior_group == "domain_interior"]
      )$p.value,
      error = function(e) NA_real_
    ),

    wilcox_p_edge_vs_non_edge = tryCatch(
      wilcox.test(CoSR_magnitude ~ edge_vs_nonedge_group)$p.value,
      error = function(e) NA_real_
    ),

    .groups = "drop"
  ) %>%
  mutate(
    wilcox_p_edge_vs_interior_adj =
      p.adjust(wilcox_p_edge_vs_interior, method = "BH"),
    wilcox_p_edge_vs_non_edge_adj =
      p.adjust(wilcox_p_edge_vs_non_edge, method = "BH"),
    edge_enriched_vs_interior =
      median_diff_edge_minus_interior > 0 & wilcox_p_edge_vs_interior_adj < 0.05,
    edge_enriched_vs_non_edge =
      median_diff_edge_minus_non_edge > 0 & wilcox_p_edge_vs_non_edge_adj < 0.05
  ) %>%
  arrange(wilcox_p_edge_vs_interior_adj)

write.csv(
  edge_enrichment_stats,
  file.path(dir_tables, "per_module_domain_edge_CoSR_enrichment_stats.csv"),
  row.names = FALSE
)

p_edge_box <- ggplot(
  cosr_edge_df %>% filter(edge_vs_interior_group %in% c("domain_edge_band", "domain_interior")),
  aes(x = edge_vs_interior_group, y = CoSR_magnitude, fill = edge_vs_interior_group)
) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.78) +
  facet_wrap(~ module, scales = "free_y", ncol = 3) +
  labs(
    title = "Module CoSR magnitude at each module's own expression-domain edge",
    x = NULL,
    y = "CoSR magnitude"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none",
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_transition, "boxplot_per_module_edge_vs_domain_interior_CoSR_magnitude.png"),
  p_edge_box,
  width = 9,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

p_edge_nonedge_box <- ggplot(
  cosr_edge_df,
  aes(x = edge_vs_nonedge_group, y = CoSR_magnitude, fill = edge_vs_nonedge_group)
) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.78) +
  facet_wrap(~ module, scales = "free_y", ncol = 3) +
  labs(
    title = "Module CoSR magnitude at expression-domain edge band vs non-edge area",
    x = NULL,
    y = "CoSR magnitude"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none",
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_transition, "boxplot_per_module_edge_band_vs_non_edge_CoSR_magnitude.png"),
  p_edge_nonedge_box,
  width = 9,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

cat("Edge enrichment stats:\n")
print(edge_enrichment_stats)
cat("\n")

# ------------------------------13. Distance-to-domain-edge curve------------------------------

cat("实验 4B：distance-to-domain-edge curve...\n")

distance_curve_df <- cosr_edge_df %>%
  filter(is.finite(distance_to_domain_edge), is.finite(CoSR_magnitude)) %>%
  group_by(module) %>%
  mutate(
    distance_bin = ntile(distance_to_domain_edge, 6)
  ) %>%
  group_by(module, distance_bin) %>%
  summarise(
    mean_distance_to_domain_edge = mean(distance_to_domain_edge, na.rm = TRUE),
    median_distance_to_domain_edge = median(distance_to_domain_edge, na.rm = TRUE),
    mean_CoSR_magnitude = mean(CoSR_magnitude, na.rm = TRUE),
    median_CoSR_magnitude = median(CoSR_magnitude, na.rm = TRUE),
    n_spots = n(),
    .groups = "drop"
  )

write.csv(
  distance_curve_df,
  file.path(dir_tables, "distance_to_per_module_domain_edge_CoSR_curve.csv"),
  row.names = FALSE
)

distance_stats <- cosr_edge_df %>%
  filter(is.finite(distance_to_domain_edge), is.finite(CoSR_magnitude)) %>%
  group_by(module) %>%
  summarise(
    spearman_cor_distance_CoSR =
      suppressWarnings(cor(distance_to_domain_edge, CoSR_magnitude, method = "spearman", use = "complete.obs")),
    pearson_cor_distance_CoSR =
      suppressWarnings(cor(distance_to_domain_edge, CoSR_magnitude, method = "pearson", use = "complete.obs")),
    lm_p_distance = tryCatch(
      summary(lm(CoSR_magnitude ~ distance_to_domain_edge))$coefficients[2, 4],
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    lm_p_distance_adj = p.adjust(lm_p_distance, method = "BH"),
    distance_negative_association =
      spearman_cor_distance_CoSR < 0 & lm_p_distance_adj < 0.05
  )

write.csv(
  distance_stats,
  file.path(dir_tables, "distance_to_domain_edge_CoSR_association_stats.csv"),
  row.names = FALSE
)

p_distance <- ggplot(
  distance_curve_df,
  aes(x = mean_distance_to_domain_edge, y = mean_CoSR_magnitude, color = module)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  labs(
    title = "CoSR magnitude versus distance to each module's expression-domain edge",
    x = "Distance to expression-domain edge",
    y = "Mean CoSR magnitude"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  file.path(dir_transition, "distance_to_per_module_domain_edge_CoSR_magnitude_curve.png"),
  p_distance,
  width = 7.5,
  height = 5.2,
  dpi = 300,
  bg = "white"
)

p_distance_facet <- ggplot(
  distance_curve_df,
  aes(x = mean_distance_to_domain_edge, y = mean_CoSR_magnitude)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_wrap(~ module, scales = "free_y", ncol = 3) +
  labs(
    title = "Distance-to-expression-domain-edge curves by marker module",
    x = "Distance to expression-domain edge",
    y = "Mean CoSR magnitude"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_transition, "distance_to_per_module_domain_edge_CoSR_magnitude_curve_faceted.png"),
  p_distance_facet,
  width = 9,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

# ------------------------------14. CoSR-high vs expression-high at expression-domain edge------------------------------

cat("实验 4C：CoSR-high vs expression-high edge enrichment...\n")

high_region_records <- list()

for (m in module_names) {

  df_m <- cosr_edge_df %>% filter(module == m)

  cosr_cut <- quantile(df_m$CoSR_magnitude, probs = 1 - cosr_high_fraction, na.rm = TRUE)
  expr_cut <- quantile(df_m$smoothed_module_score, probs = 1 - expression_high_fraction, na.rm = TRUE)

  df_m <- df_m %>%
    mutate(
      CoSR_high = CoSR_magnitude >= cosr_cut,
      expression_high = smoothed_module_score >= expr_cut
    )

  tab_cosr <- table(df_m$CoSR_high, df_m$domain_edge_band)
  fisher_cosr <- tryCatch(fisher.test(tab_cosr), error = function(e) NULL)

  tab_expr <- table(df_m$expression_high, df_m$domain_edge_band)
  fisher_expr <- tryCatch(fisher.test(tab_expr), error = function(e) NULL)

  high_region_records[[m]] <- data.frame(
    module = m,
    cosr_high_fraction = cosr_high_fraction,
    expression_high_fraction = expression_high_fraction,

    n_CoSR_high = sum(df_m$CoSR_high, na.rm = TRUE),
    n_expression_high = sum(df_m$expression_high, na.rm = TRUE),

    edge_fraction_CoSR_high =
      mean(df_m$domain_edge_band[df_m$CoSR_high], na.rm = TRUE),
    edge_fraction_CoSR_low =
      mean(df_m$domain_edge_band[!df_m$CoSR_high], na.rm = TRUE),

    edge_fraction_expression_high =
      mean(df_m$domain_edge_band[df_m$expression_high], na.rm = TRUE),
    edge_fraction_expression_low =
      mean(df_m$domain_edge_band[!df_m$expression_high], na.rm = TRUE),

    fisher_OR_CoSR_high_edge =
      if (!is.null(fisher_cosr)) unname(fisher_cosr$estimate) else NA_real_,
    fisher_p_CoSR_high_edge =
      if (!is.null(fisher_cosr)) fisher_cosr$p.value else NA_real_,

    fisher_OR_expression_high_edge =
      if (!is.null(fisher_expr)) unname(fisher_expr$estimate) else NA_real_,
    fisher_p_expression_high_edge =
      if (!is.null(fisher_expr)) fisher_expr$p.value else NA_real_,

    jaccard_CoSR_high_expression_high =
      sum(df_m$CoSR_high & df_m$expression_high, na.rm = TRUE) /
      sum(df_m$CoSR_high | df_m$expression_high, na.rm = TRUE),

    median_distance_CoSR_high =
      median(df_m$distance_to_domain_edge[df_m$CoSR_high], na.rm = TRUE),
    median_distance_expression_high =
      median(df_m$distance_to_domain_edge[df_m$expression_high], na.rm = TRUE),

    stringsAsFactors = FALSE
  )
}

high_region_stats <- bind_rows(high_region_records) %>%
  mutate(
    fisher_p_CoSR_high_edge_adj =
      p.adjust(fisher_p_CoSR_high_edge, method = "BH"),
    fisher_p_expression_high_edge_adj =
      p.adjust(fisher_p_expression_high_edge, method = "BH"),
    CoSR_high_more_edge_than_expression_high =
      edge_fraction_CoSR_high > edge_fraction_expression_high
  ) %>%
  arrange(fisher_p_CoSR_high_edge_adj)

write.csv(
  high_region_stats,
  file.path(dir_tables, "CoSR_high_vs_expression_high_per_module_edge_enrichment.csv"),
  row.names = FALSE
)

edge_fraction_long <- high_region_stats %>%
  select(
    module,
    edge_fraction_CoSR_high,
    edge_fraction_expression_high
  ) %>%
  pivot_longer(
    cols = starts_with("edge_fraction"),
    names_to = "region_type",
    values_to = "edge_fraction"
  ) %>%
  mutate(
    region_type = recode(
      region_type,
      edge_fraction_CoSR_high = "CoSR-high spots",
      edge_fraction_expression_high = "Expression-high spots"
    )
  )

p_edge_fraction <- ggplot(
  edge_fraction_long,
  aes(x = module, y = edge_fraction, fill = region_type)
) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  coord_flip() +
  labs(
    title = "CoSR-high versus expression-high enrichment at each module's domain edge",
    x = NULL,
    y = "Fraction of spots located at expression-domain edge",
    fill = NULL
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  file.path(dir_transition, "barplot_edge_fraction_CoSR_high_vs_expression_high.png"),
  p_edge_fraction,
  width = 8,
  height = 5.5,
  dpi = 300,
  bg = "white"
)

p_jaccard <- ggplot(
  high_region_stats,
  aes(x = reorder(module, jaccard_CoSR_high_expression_high), y = jaccard_CoSR_high_expression_high)
) +
  geom_col(width = 0.65) +
  coord_flip() +
  labs(
    title = "Overlap between CoSR-high and expression-high regions",
    x = NULL,
    y = "Jaccard index"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  file.path(dir_transition, "barplot_overlap_CoSR_high_expression_high_jaccard.png"),
  p_jaccard,
  width = 7,
  height = 4.8,
  dpi = 300,
  bg = "white"
)

p_distance_high <- high_region_stats %>%
  select(module, median_distance_CoSR_high, median_distance_expression_high) %>%
  pivot_longer(
    cols = starts_with("median_distance"),
    names_to = "region_type",
    values_to = "median_distance"
  ) %>%
  mutate(
    region_type = recode(
      region_type,
      median_distance_CoSR_high = "CoSR-high spots",
      median_distance_expression_high = "Expression-high spots"
    )
  ) %>%
  ggplot(aes(x = module, y = median_distance, fill = region_type)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  coord_flip() +
  labs(
    title = "Distance of CoSR-high versus expression-high spots to module domain edge",
    x = NULL,
    y = "Median distance to expression-domain edge",
    fill = NULL
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  file.path(dir_transition, "barplot_distance_CoSR_high_vs_expression_high_to_edge.png"),
  p_distance_high,
  width = 8,
  height = 5.5,
  dpi = 300,
  bg = "white"
)

# ------------------------------15. 汇总结果------------------------------

final_summary <- module_cosr_summary %>%
  filter(adapt_value == main_adapt) %>%
  left_join(domain_edge_summary, by = "module") %>%
  left_join(edge_enrichment_stats, by = "module") %>%
  left_join(distance_stats, by = "module") %>%
  left_join(high_region_stats, by = "module") %>%
  arrange(wilcox_p_edge_vs_interior_adj)

write.csv(
  final_summary,
  file.path(dir_tables, "final_mOB_module_CoSR_per_module_edge_summary.csv"),
  row.names = FALSE
)

summary_long <- final_summary %>%
  select(
    module,
    mean_localR2,
    median_CoSR_magnitude,
    median_diff_edge_minus_interior,
    median_diff_edge_minus_non_edge,
    spearman_cor_distance_CoSR,
    edge_fraction_CoSR_high,
    edge_fraction_expression_high,
    fisher_OR_CoSR_high_edge,
    jaccard_CoSR_high_expression_high
  ) %>%
  pivot_longer(
    cols = -module,
    names_to = "metric",
    values_to = "value"
  )

p_summary <- ggplot(summary_long, aes(x = module, y = value)) +
  geom_col(width = 0.65) +
  coord_flip() +
  facet_wrap(~ metric, scales = "free_x", ncol = 2) +
  labs(
    title = "Summary of per-module expression-domain-edge CoSR evidence",
    x = NULL,
    y = "Value"
  ) +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_summary, "summary_mOB_module_CoSR_per_module_edge_evidence.png"),
  p_summary,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

representative_modules <- final_summary %>%
  arrange(wilcox_p_edge_vs_interior_adj) %>%
  pull(module) %>%
  unique() %>%
  head(3)

write.csv(
  data.frame(module = representative_modules),
  file.path(dir_tables, "representative_modules_for_summary_figures.csv"),
  row.names = FALSE
)

# ------------------------------16. 完成提示------------------------------

cat("\n🎉 per-module expression-domain edge CoSR validation completed!\n\n")

cat("最重要的结果表：\n")
cat(file.path(dir_tables, "final_mOB_module_CoSR_per_module_edge_summary.csv"), "\n")
cat(file.path(dir_tables, "per_module_expression_domain_edge_summary.csv"), "\n")
cat(file.path(dir_tables, "per_module_domain_edge_CoSR_enrichment_stats.csv"), "\n")
cat(file.path(dir_tables, "distance_to_domain_edge_CoSR_association_stats.csv"), "\n")
cat(file.path(dir_tables, "CoSR_high_vs_expression_high_per_module_edge_enrichment.csv"), "\n\n")

cat("最重要的图：\n")
cat(file.path(dir_transition, "boxplot_per_module_edge_vs_domain_interior_CoSR_magnitude.png"), "\n")
cat(file.path(dir_transition, "boxplot_per_module_edge_band_vs_non_edge_CoSR_magnitude.png"), "\n")
cat(file.path(dir_transition, "distance_to_per_module_domain_edge_CoSR_magnitude_curve.png"), "\n")
cat(file.path(dir_transition, "distance_to_per_module_domain_edge_CoSR_magnitude_curve_faceted.png"), "\n")
cat(file.path(dir_transition, "barplot_edge_fraction_CoSR_high_vs_expression_high.png"), "\n")
cat(file.path(dir_transition, "barplot_overlap_CoSR_high_expression_high_jaccard.png"), "\n")
cat(file.path(dir_summary, "summary_mOB_module_CoSR_per_module_edge_evidence.png"), "\n\n")

cat("推荐优先查看 representative modules：\n")
print(representative_modules)
