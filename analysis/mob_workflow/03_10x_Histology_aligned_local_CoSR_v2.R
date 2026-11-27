# ============================================================
# 03_10x_Histology_aligned_local_CoSR_v2.R
# ============================================================
# 目的：
# 1. 不再粗糙使用 array_col / array_row 作为唯一 CoSR 坐标。
# 2. 使用 H&E 图像坐标 pixel_x_fullres / pixel_y_fullres 建立 H&E-aligned 坐标系。
# 3. 进一步用组织 spot 形态的 PCA 建立 tissue-intrinsic 坐标：
#       u_tissue = 组织主轴
#       v_tissue = 组织副轴
# 4. 不再只输出 CoSRx，而是输出局部 CoSR 向量：
#       CoSRu, CoSRv, CoSR_magnitude, CoSR_direction, localR2
# 5. 使用更局部的 bandwidth：
#       adapt = 0.03, 0.05, 0.075, 0.10
# 6. 使用局部中心化 weighted local regression：
#       expr_j ~ du_j + dv_j
#    其中 du_j = u_j - u_i, dv_j = v_j - v_i。
#    这样 CoSR 更接近“局部表达量随空间位置变化的系数”。
# 7. 增加坐标模板诊断：
#       CoSR 是否主要由组织坐标本身解释？
#       不同基因 CoSR map 是否高度相似？
#
# 输入：
#   processed_data_10x_mOB/filtered_logCPM_final.csv
#   processed_data_10x_mOB/filtered_coords_final.csv
#   newresults_10x_mOB/multi_bandwidth_CoSR_screening/final_scale_aware_CoSR_recommendation.csv
#   data_10x_mOB/spatial/tissue_lowres_image.png
#   data_10x_mOB/spatial/scalefactors_json.json
#
# 输出：
#   newresults_10x_mOB/Histology_aligned_local_CoSR_v2/
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ------------------------------0. 路径与参数------------------------------

project_root <- normalizePath(Sys.getenv("COSR_WORK_ROOT", unset = getwd()), mustWork = TRUE)

processed_dir <- file.path(project_root, "processed_data_10x_mOB")
data_dir <- file.path(project_root, "data_10x_mOB")
spatial_dir <- file.path(data_dir, "spatial")

old_screen_dir <- file.path(
  project_root,
  "newresults_10x_mOB",
  "multi_bandwidth_CoSR_screening"
)

old_recommend_file <- file.path(
  old_screen_dir,
  "final_scale_aware_CoSR_recommendation.csv"
)

out_root <- file.path(
  project_root,
  "newresults_10x_mOB",
  "Histology_aligned_local_CoSR_v2"
)

dir_tables <- file.path(out_root, "tables")
dir_coords <- file.path(out_root, "01_tissue_coordinate_system")
dir_maps <- file.path(out_root, "02_local_CoSR_maps")
dir_he <- file.path(out_root, "03_HE_overlay_maps")
dir_diag <- file.path(out_root, "04_template_diagnosis")
dir_bw <- file.path(out_root, "05_bandwidth_comparison")

# 每次运行覆盖旧 v2 结果
if (dir.exists(out_root)) {
  unlink(out_root, recursive = TRUE, force = TRUE)
}

for (d in c(out_root, dir_tables, dir_coords, dir_maps, dir_he, dir_diag, dir_bw)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ------------------------------0.1 核心参数------------------------------

# local bandwidth：这次主打局部尺度，而不是 0.20 的组织级平滑尺度
adapt_values <- c(0.03, 0.05, 0.075, 0.10)

# 用前面 02 中的 top candidates 做 v2 诊断。
# 先不要全基因跑 v2，否则会很慢。
top_gene_n <- 12

# 主图重点展示多少基因
top_plot_n <- 6

# 是否做 permutation。
# 这一版 03 主要用于“坐标系与局部 CoSR v2 诊断”；
# permutation 先默认 FALSE，等图和模板诊断通过后再开启正式验证。
do_permutation <- FALSE
n_perm <- 20
perm_gene_n <- 5

# 局部回归最少邻居数保护
min_neighbors <- 30

# 坐标模板诊断阈值。
# 如果 CoSR_magnitude ~ u + v + u² + v² + u:v 的 R² 很高，
# 说明 CoSR map 主要是坐标模板，需要谨慎解释。
template_r2_warning <- 0.70

# 不同基因 CoSR map 相似性阈值。
# 如果很多基因 CoSR map 相关性 > 0.90，说明共享模板过强。
map_similarity_warning <- 0.90

cat("CoSR v2 输出目录：\n", out_root, "\n\n")
cat("adapt_values =", paste(adapt_values, collapse = ", "), "\n")
cat("top_gene_n =", top_gene_n, "\n")
cat("do_permutation =", do_permutation, "\n\n")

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

# ------------------------------2. 读取数据------------------------------

logcpm_file <- file.path(processed_dir, "filtered_logCPM_final.csv")
coords_file <- file.path(processed_dir, "filtered_coords_final.csv")

if (!file.exists(logcpm_file)) {
  stop("找不到 filtered_logCPM_final.csv: ", logcpm_file)
}
if (!file.exists(coords_file)) {
  stop("找不到 filtered_coords_final.csv: ", coords_file)
}

expr_df <- read.csv(
  logcpm_file,
  row.names = 1,
  check.names = FALSE
)

coords_df <- read.csv(
  coords_file,
  check.names = FALSE
)

# 为了和前面保持一致，barcode 全部转小写匹配
colnames(expr_df) <- tolower(colnames(expr_df))
coords_df$sample <- tolower(coords_df$sample)

if (!all(colnames(expr_df) == coords_df$sample)) {
  stop("表达矩阵列名和 coords_df$sample 不完全一致，请检查 01 预处理。")
}

expr_mat <- as.matrix(expr_df)

cat("读取数据完成：\n")
cat("  genes:", nrow(expr_mat), "\n")
cat("  spots:", ncol(expr_mat), "\n")
cat("  coords matched:", all(colnames(expr_mat) == coords_df$sample), "\n\n")

# ------------------------------3. 选择 v2 分析基因------------------------------

if (file.exists(old_recommend_file)) {

  recommend_df <- read.csv(old_recommend_file, check.names = FALSE)

  if (!"gene" %in% colnames(recommend_df)) {
    stop("final_scale_aware_CoSR_recommendation.csv 中没有 gene 列。")
  }

  # 优先使用 scale_robust / multi_bw / fine_scale candidates
  if ("final_CoSR_class" %in% colnames(recommend_df)) {
    selected_genes <- recommend_df %>%
      filter(final_CoSR_class != "not_supported_after_permutation") %>%
      pull(gene) %>%
      unique()
  } else {
    selected_genes <- recommend_df$gene %>% unique()
  }

  selected_genes <- selected_genes[selected_genes %in% rownames(expr_mat)]
  selected_genes <- head(selected_genes, top_gene_n)

} else {

  warning("没有找到旧推荐表，使用默认候选基因。")
  selected_genes <- c(
    "S100a5", "Penk", "Tyro3", "Prkcg", "Fam102b",
    "Kcnmb4", "Lamp5", "Rgs12", "Myo16", "Gprin1",
    "Necab2", "Rbfox3"
  )
  selected_genes <- selected_genes[selected_genes %in% rownames(expr_mat)]
}

if (length(selected_genes) == 0) {
  stop("没有可用于 v2 分析的候选基因。")
}

write.csv(
  data.frame(gene = selected_genes),
  file.path(dir_tables, "genes_selected_for_CoSR_v2.csv"),
  row.names = FALSE
)

cat("进入 CoSR v2 的基因：\n")
print(selected_genes)
cat("\n")

# ------------------------------4. 构建 H&E-aligned / tissue-intrinsic 坐标系------------------------------

# H&E 图像坐标：
# pixel_x_fullres 向右增大。
# pixel_y_fullres 图像中向下增大；为了数学解释，定义 y_HE 向上为正，所以取负号。
coords_df <- coords_df %>%
  mutate(
    x_HE_raw = as.numeric(pixel_x_fullres),
    y_HE_raw = -as.numeric(pixel_y_fullres)
  )

# 用组织内 spot 的 H&E 坐标做 PCA，建立组织内在坐标系
he_xy <- as.matrix(coords_df[, c("x_HE_raw", "y_HE_raw")])

he_center <- colMeans(he_xy, na.rm = TRUE)
he_xy_centered <- sweep(he_xy, 2, he_center, "-")

pca_he <- prcomp(he_xy_centered, center = FALSE, scale. = FALSE)

pc_scores <- pca_he$x[, 1:2, drop = FALSE]
colnames(pc_scores) <- c("u_raw", "v_raw")

# 方向固定：让 u_tissue 与 H&E x 方向大体正相关，方便复现
if (cor(pc_scores[, 1], coords_df$x_HE_raw, use = "complete.obs") < 0) {
  pc_scores[, 1] <- -pc_scores[, 1]
  pca_he$rotation[, 1] <- -pca_he$rotation[, 1]
}

# 方向固定：让 v_tissue 与 H&E y_HE 大体正相关
if (cor(pc_scores[, 2], coords_df$y_HE_raw, use = "complete.obs") < 0) {
  pc_scores[, 2] <- -pc_scores[, 2]
  pca_he$rotation[, 2] <- -pca_he$rotation[, 2]
}

# 标准化后用于局部回归，避免坐标尺度影响系数
u_center <- mean(pc_scores[, 1])
v_center <- mean(pc_scores[, 2])
u_scale <- sd(pc_scores[, 1])
v_scale <- sd(pc_scores[, 2])

coords_df$u_tissue <- as.numeric((pc_scores[, 1] - u_center) / u_scale)
coords_df$v_tissue <- as.numeric((pc_scores[, 2] - v_center) / v_scale)

# 同时保留 H&E pixel 坐标的标准化版本用于诊断
coords_df$x_HE <- as.numeric(scale(coords_df$x_HE_raw))
coords_df$y_HE <- as.numeric(scale(coords_df$y_HE_raw))

tissue_coord_info <- data.frame(
  component = c("u_tissue_major_axis", "v_tissue_minor_axis"),
  rotation_x_HE = pca_he$rotation[, 1:2][1, ],
  rotation_y_HE = pca_he$rotation[, 1:2][2, ],
  variance_explained = (pca_he$sdev[1:2]^2) / sum(pca_he$sdev^2)
)

write.csv(
  tissue_coord_info,
  file.path(dir_coords, "tissue_intrinsic_coordinate_PCA_info.csv"),
  row.names = FALSE
)

write.csv(
  coords_df,
  file.path(dir_coords, "coords_with_HE_and_tissue_axes.csv"),
  row.names = FALSE
)

cat("H&E-aligned tissue coordinate system built.\n")
print(tissue_coord_info)
cat("\n")

# ------------------------------5. H&E 图像读取------------------------------

lowres_img_file <- file.path(spatial_dir, "tissue_lowres_image.png")
scalefactors_file <- file.path(spatial_dir, "scalefactors_json.json")

has_he <- file.exists(lowres_img_file) && file.exists(scalefactors_file)

if (has_he) {
  he_img <- png::readPNG(lowres_img_file)
  img_h <- dim(he_img)[1]
  img_w <- dim(he_img)[2]
  scalefactors <- jsonlite::fromJSON(scalefactors_file)
  lowres_scale <- scalefactors$tissue_lowres_scalef

  if (is.null(lowres_scale)) {
    has_he <- FALSE
    warning("scalefactors_json.json 中没有 tissue_lowres_scalef，跳过 H&E overlay。")
  } else {
    coords_df <- coords_df %>%
      mutate(
        pixel_x_lowres = pixel_x_fullres * lowres_scale,
        pixel_y_lowres = pixel_y_fullres * lowres_scale
      )
    add_plot_xy <- function(df) {
      df %>%
        mutate(
          plot_x = pixel_x_lowres,
          plot_y = img_h - pixel_y_lowres
        )
    }
    
    coords_df <- add_plot_xy(coords_df)
  }
} else {
  warning("未找到 H&E lowres image 或 scalefactors_json.json，跳过 H&E overlay。")
}

# ------------------------------6. 坐标系检查图------------------------------

p_u <- ggplot(coords_df, aes(x = plot_x, y = plot_y, color = u_tissue)) +
  annotation_raster(
    if (has_he) he_img else array(1, dim = c(10, 10, 3)),
    xmin = if (has_he) 0 else min(coords_df$plot_x),
    xmax = if (has_he) img_w else max(coords_df$plot_x),
    ymin = if (has_he) 0 else min(coords_df$plot_y),
    ymax = if (has_he) img_h else max(coords_df$plot_y)
  ) +
  geom_point(size = 1.05, alpha = 0.88) +
  coord_fixed(
    xlim = if (has_he) c(0, img_w) else range(coords_df$plot_x),
    ylim = if (has_he) c(0, img_h) else range(coords_df$plot_y),
    expand = FALSE
  ) +
  scale_color_viridis(option = "viridis", name = "u") +
  labs(title = "Tissue major axis coordinate u over H&E") +
  theme_void(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_v <- ggplot(coords_df, aes(x = plot_x, y = plot_y, color = v_tissue)) +
  annotation_raster(
    if (has_he) he_img else array(1, dim = c(10, 10, 3)),
    xmin = if (has_he) 0 else min(coords_df$plot_x),
    xmax = if (has_he) img_w else max(coords_df$plot_x),
    ymin = if (has_he) 0 else min(coords_df$plot_y),
    ymax = if (has_he) img_h else max(coords_df$plot_y)
  ) +
  geom_point(size = 1.05, alpha = 0.88) +
  coord_fixed(
    xlim = if (has_he) c(0, img_w) else range(coords_df$plot_x),
    ylim = if (has_he) c(0, img_h) else range(coords_df$plot_y),
    expand = FALSE
  ) +
  scale_color_viridis(option = "magma", name = "v") +
  labs(title = "Tissue minor axis coordinate v over H&E") +
  theme_void(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(dir_coords, "HE_tissue_major_axis_u.png"), p_u, width = 6, height = 6, dpi = 300, bg = "white")
ggsave(file.path(dir_coords, "HE_tissue_minor_axis_v.png"), p_v, width = 6, height = 6, dpi = 300, bg = "white")

p_uv <- ggplot(coords_df, aes(x = u_tissue, y = v_tissue)) +
  geom_point(size = 1.1, alpha = 0.75) +
  coord_fixed() +
  labs(
    title = "Tissue-intrinsic coordinate system",
    x = "u_tissue: major tissue axis",
    y = "v_tissue: minor tissue axis"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(dir_coords, "tissue_intrinsic_uv_coordinate_system.png"), p_uv, width = 5.5, height = 5, dpi = 300, bg = "white")

# ------------------------------7. 局部中心化 WLS CoSR 函数------------------------------

# 预先计算 tissue coordinate 距离矩阵
coords_model <- as.matrix(coords_df[, c("u_tissue", "v_tissue")])
dist_mat <- as.matrix(dist(coords_model))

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

    # bandwidth = 第 k 个邻居的距离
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

run_local_cosr_one_gene_bw <- function(gene_name, adapt, expr_mat, coords_df, neighbor_cache) {

  cat("  Local CoSR v2:", gene_name, "| adapt =", adapt, "\n")

  expr_vec <- as.numeric(expr_mat[gene_name, ])
  n <- length(expr_vec)

  cache <- neighbor_cache[[as.character(adapt)]]
  idx_list <- cache$idx
  w_list <- cache$w

  CoSRu <- rep(NA_real_, n)
  CoSRv <- rep(NA_real_, n)
  intercept <- rep(NA_real_, n)
  localR2 <- rep(NA_real_, n)
  n_neighbors <- rep(cache$k, n)

  u <- coords_df$u_tissue
  v <- coords_df$v_tissue

  for (i in seq_len(n)) {

    idx <- idx_list[[i]]
    w <- w_list[[i]]

    y <- expr_vec[idx]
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

  # 把 CoSR vector 从 tissue PCA 坐标大致转换回 H&E pixel 坐标，用于画 vector 方向。
  # 注意：CoSRu/CoSRv 是对标准化 u/v 的导数，因此要除以 u_scale/v_scale 再乘 PCA rotation。
  vx_HE <- (CoSRu / u_scale) * pca_he$rotation[1, 1] + (CoSRv / v_scale) * pca_he$rotation[1, 2]
  vy_HE <- (CoSRu / u_scale) * pca_he$rotation[2, 1] + (CoSRv / v_scale) * pca_he$rotation[2, 2]

  # 图像 pixel y 方向向下，而 y_HE 向上，所以绘图向量 y 需要取负
  vx_pixel <- vx_HE
  vy_pixel <- -vy_HE

  full_df <- data.frame(
    sample = coords_df$sample,
    gene = gene_name,
    adapt_value = adapt,
    expr = expr_vec,
    CoSRu = CoSRu,
    CoSRv = CoSRv,
    CoSR_magnitude = CoSR_magnitude,
    CoSR_direction = CoSR_direction,
    localR2 = localR2,
    n_neighbors = n_neighbors,

    u_tissue = coords_df$u_tissue,
    v_tissue = coords_df$v_tissue,
    x_HE = coords_df$x_HE,
    y_HE = coords_df$y_HE,

    x = coords_df$x,
    y = coords_df$y,
    pixel_x_fullres = coords_df$pixel_x_fullres,
    pixel_y_fullres = coords_df$pixel_y_fullres,
    pixel_x_lowres = coords_df$pixel_x_lowres,
    pixel_y_lowres = coords_df$pixel_y_lowres,

    vx_pixel = vx_pixel,
    vy_pixel = vy_pixel,
    stringsAsFactors = FALSE
  )

  summary_df <- data.frame(
    gene = gene_name,
    adapt_value = adapt,
    n_neighbors = cache$k,
    mean_expr = mean(expr_vec, na.rm = TRUE),
    sd_expr = sd(expr_vec, na.rm = TRUE),

    mean_localR2 = mean(localR2, na.rm = TRUE),
    median_localR2 = median(localR2, na.rm = TRUE),

    mean_CoSR_magnitude = mean(CoSR_magnitude, na.rm = TRUE),
    median_CoSR_magnitude = median(CoSR_magnitude, na.rm = TRUE),
    sd_CoSR_magnitude = sd(CoSR_magnitude, na.rm = TRUE),
    iqr_CoSR_magnitude = IQR(CoSR_magnitude, na.rm = TRUE),

    sd_CoSRu = sd(CoSRu, na.rm = TRUE),
    iqr_CoSRu = IQR(CoSRu, na.rm = TRUE),
    sd_CoSRv = sd(CoSRv, na.rm = TRUE),
    iqr_CoSRv = IQR(CoSRv, na.rm = TRUE),

    cor_expr_CoSR_magnitude = suppressWarnings(cor(expr_vec, CoSR_magnitude, use = "complete.obs")),
    r2_CoSR_magnitude_explained_by_expr = tryCatch(
      summary(lm(CoSR_magnitude ~ expr_vec))$r.squared,
      error = function(e) NA_real_
    ),

    stringsAsFactors = FALSE
  )

  list(full = full_df, summary = summary_df)
}

# ------------------------------8. 运行 CoSR v2------------------------------

cat("\nRunning histology-aligned local CoSR v2...\n")

cosr_result_list <- list()
counter <- 1

for (g in selected_genes) {
  for (a in adapt_values) {
    cosr_result_list[[counter]] <- run_local_cosr_one_gene_bw(
      gene_name = g,
      adapt = a,
      expr_mat = expr_mat,
      coords_df = coords_df,
      neighbor_cache = neighbor_cache
    )
    counter <- counter + 1
  }
}

cosr_full <- bind_rows(lapply(cosr_result_list, `[[`, "full"))
cosr_summary <- bind_rows(lapply(cosr_result_list, `[[`, "summary"))

write.csv(
  cosr_full,
  file.path(dir_tables, "histology_aligned_local_CoSR_v2_full.csv"),
  row.names = FALSE
)

write.csv(
  cosr_summary,
  file.path(dir_tables, "histology_aligned_local_CoSR_v2_summary_by_gene_bw.csv"),
  row.names = FALSE
)

cat("✅ CoSR v2 maps computed.\n\n")

# ------------------------------9. 坐标模板诊断------------------------------

cat("Running coordinate-template diagnosis...\n")

calc_r2_safe <- function(formula, data) {
  tryCatch(
    summary(lm(formula, data = data))$r.squared,
    error = function(e) NA_real_
  )
}

template_diag <- cosr_full %>%
  group_by(gene, adapt_value) %>%
  group_modify(function(df, key) {

    data.frame(
      template_r2_CoSRu_linear =
        calc_r2_safe(CoSRu ~ u_tissue + v_tissue, df),
      template_r2_CoSRu_quadratic =
        calc_r2_safe(CoSRu ~ u_tissue + v_tissue + I(u_tissue^2) + I(v_tissue^2) + I(u_tissue * v_tissue), df),

      template_r2_CoSRv_linear =
        calc_r2_safe(CoSRv ~ u_tissue + v_tissue, df),
      template_r2_CoSRv_quadratic =
        calc_r2_safe(CoSRv ~ u_tissue + v_tissue + I(u_tissue^2) + I(v_tissue^2) + I(u_tissue * v_tissue), df),

      template_r2_CoSRmag_linear =
        calc_r2_safe(CoSR_magnitude ~ u_tissue + v_tissue, df),
      template_r2_CoSRmag_quadratic =
        calc_r2_safe(CoSR_magnitude ~ u_tissue + v_tissue + I(u_tissue^2) + I(v_tissue^2) + I(u_tissue * v_tissue), df)
    )
  }) %>%
  ungroup() %>%
  mutate(
    template_warning_CoSRu =
      template_r2_CoSRu_quadratic >= template_r2_warning,
    template_warning_CoSRmag =
      template_r2_CoSRmag_quadratic >= template_r2_warning
  )

write.csv(
  template_diag,
  file.path(dir_diag, "coordinate_template_diagnosis_by_gene_bw.csv"),
  row.names = FALSE
)

# CoSR map similarity：每个 bandwidth 分别计算基因之间 CoSR_magnitude 相关性和 CoSRu 相关性
make_similarity_matrix <- function(df, value_col) {

  wide <- df %>%
    select(sample, gene, all_of(value_col)) %>%
    pivot_wider(names_from = gene, values_from = all_of(value_col))

  mat <- as.matrix(wide[, -1, drop = FALSE])
  cor(mat, use = "pairwise.complete.obs")
}

similarity_records <- list()

for (a in adapt_values) {

  df_a <- cosr_full %>% filter(adapt_value == a)

  sim_mag <- make_similarity_matrix(df_a, "CoSR_magnitude")
  sim_u <- make_similarity_matrix(df_a, "CoSRu")
  sim_v <- make_similarity_matrix(df_a, "CoSRv")

  write.csv(sim_mag, file.path(dir_diag, paste0("CoSR_magnitude_gene_similarity_adapt_", gsub("\\.", "p", a), ".csv")))
  write.csv(sim_u, file.path(dir_diag, paste0("CoSRu_gene_similarity_adapt_", gsub("\\.", "p", a), ".csv")))
  write.csv(sim_v, file.path(dir_diag, paste0("CoSRv_gene_similarity_adapt_", gsub("\\.", "p", a), ".csv")))

  sim_mag_long <- as.data.frame(as.table(sim_mag)) %>%
    rename(gene1 = Var1, gene2 = Var2, similarity = Freq) %>%
    mutate(adapt_value = a, map_type = "CoSR_magnitude")

  sim_u_long <- as.data.frame(as.table(sim_u)) %>%
    rename(gene1 = Var1, gene2 = Var2, similarity = Freq) %>%
    mutate(adapt_value = a, map_type = "CoSRu")

  sim_v_long <- as.data.frame(as.table(sim_v)) %>%
    rename(gene1 = Var1, gene2 = Var2, similarity = Freq) %>%
    mutate(adapt_value = a, map_type = "CoSRv")

  similarity_records[[length(similarity_records) + 1]] <- bind_rows(sim_mag_long, sim_u_long, sim_v_long)

  p_sim_mag <- ggplot(sim_mag_long, aes(x = gene1, y = gene2, fill = similarity)) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_viridis(option = "plasma", limits = c(-1, 1), name = "r") +
    labs(
      title = paste0("CoSR magnitude map similarity, adapt = ", a),
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 9, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  ggsave(
    file.path(dir_diag, paste0("heatmap_CoSR_magnitude_similarity_adapt_", gsub("\\.", "p", a), ".png")),
    p_sim_mag,
    width = 6.5,
    height = 5.8,
    dpi = 300,
    bg = "white"
  )

  p_sim_u <- ggplot(sim_u_long, aes(x = gene1, y = gene2, fill = similarity)) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_viridis(option = "plasma", limits = c(-1, 1), name = "r") +
    labs(
      title = paste0("CoSRu map similarity, adapt = ", a),
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 9, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  ggsave(
    file.path(dir_diag, paste0("heatmap_CoSRu_similarity_adapt_", gsub("\\.", "p", a), ".png")),
    p_sim_u,
    width = 6.5,
    height = 5.8,
    dpi = 300,
    bg = "white"
  )
}

similarity_all <- bind_rows(similarity_records)

similarity_summary <- similarity_all %>%
  filter(as.character(gene1) != as.character(gene2)) %>%
  group_by(adapt_value, map_type) %>%
  summarise(
    mean_abs_similarity = mean(abs(similarity), na.rm = TRUE),
    median_abs_similarity = median(abs(similarity), na.rm = TRUE),
    max_abs_similarity = max(abs(similarity), na.rm = TRUE),
    n_pairs_high_similarity = sum(abs(similarity) >= map_similarity_warning, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  similarity_all,
  file.path(dir_diag, "all_pairwise_CoSR_map_similarity_long.csv"),
  row.names = FALSE
)

write.csv(
  similarity_summary,
  file.path(dir_diag, "summary_CoSR_map_similarity_by_bw.csv"),
  row.names = FALSE
)

# 综合 gene-level recommendation for v2
v2_gene_summary <- cosr_summary %>%
  left_join(template_diag, by = c("gene", "adapt_value")) %>%
  group_by(gene) %>%
  summarise(
    n_bw_tested = n(),
    n_bw_localR2_ge_005 = sum(mean_localR2 >= 0.05, na.rm = TRUE),
    n_bw_localR2_ge_010 = sum(mean_localR2 >= 0.10, na.rm = TRUE),

    best_mean_localR2 = max(mean_localR2, na.rm = TRUE),
    median_mean_localR2 = median(mean_localR2, na.rm = TRUE),

    best_median_CoSR_magnitude = max(median_CoSR_magnitude, na.rm = TRUE),
    median_CoSR_magnitude_across_bw = median(median_CoSR_magnitude, na.rm = TRUE),

    max_expr_redundancy_R2 = max(r2_CoSR_magnitude_explained_by_expr, na.rm = TRUE),
    median_expr_redundancy_R2 = median(r2_CoSR_magnitude_explained_by_expr, na.rm = TRUE),

    max_template_r2_CoSRmag = max(template_r2_CoSRmag_quadratic, na.rm = TRUE),
    median_template_r2_CoSRmag = median(template_r2_CoSRmag_quadratic, na.rm = TRUE),

    max_template_r2_CoSRu = max(template_r2_CoSRu_quadratic, na.rm = TRUE),
    median_template_r2_CoSRu = median(template_r2_CoSRu_quadratic, na.rm = TRUE),

    .groups = "drop"
  ) %>%
  mutate(
    local_CoSR_v2_class = case_when(
      n_bw_localR2_ge_010 >= 2 &
        median_expr_redundancy_R2 < 0.30 &
        median_template_r2_CoSRmag < template_r2_warning ~
        "local_vector_CoSR_candidate",

      n_bw_localR2_ge_005 >= 2 &
        median_expr_redundancy_R2 < 0.30 &
        median_template_r2_CoSRmag < template_r2_warning ~
        "moderate_local_vector_CoSR_candidate",

      n_bw_localR2_ge_005 >= 2 &
        median_template_r2_CoSRmag >= template_r2_warning ~
        "coordinate_template_dominated_CoSR",

      TRUE ~ "weak_local_CoSR_support"
    )
  ) %>%
  arrange(
    desc(local_CoSR_v2_class == "local_vector_CoSR_candidate"),
    desc(local_CoSR_v2_class == "moderate_local_vector_CoSR_candidate"),
    desc(n_bw_localR2_ge_010),
    desc(median_mean_localR2),
    desc(median_CoSR_magnitude_across_bw)
  )

write.csv(
  v2_gene_summary,
  file.path(dir_tables, "final_local_vector_CoSR_v2_recommendation.csv"),
  row.names = FALSE
)

cat("✅ Template diagnosis finished.\n")
cat("v2 gene summary:\n")
print(v2_gene_summary)
cat("\n")

# ------------------------------10. 绘图函数------------------------------

safe_gene_name <- function(gene) {
  gsub("[^A-Za-z0-9_\\-]", "_", gene)
}

safe_bw <- function(a) {
  gsub("\\.", "p", as.character(a))
}

plot_array_map <- function(df, value_col, title, legend_title, file_path, option = "viridis") {

  p <- ggplot(df, aes(x = x, y = y, color = .data[[value_col]])) +
    geom_point(size = 1.1, alpha = 0.88) +
    coord_fixed() +
    scale_y_reverse() +
    scale_color_viridis(option = option, name = legend_title) +
    labs(
      title = title,
      x = "Array column",
      y = "Array row"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  ggsave(file_path, p, width = 5.8, height = 5.2, dpi = 300, bg = "white")
}

plot_he_overlay <- function(df, value_col, title, legend_title, file_path, option = "viridis") {
  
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
      size = 1.05,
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
  
  ggsave(file_path, p, width = 6.3, height = 6, dpi = 300, bg = "white")
}
plot_he_overlay_signed <- function(df, value_col, title, legend_title, file_path) {
  
  if (!has_he) return(NULL)
  
  df_plot <- add_plot_xy(df)
  
  lim <- max(abs(df_plot[[value_col]]), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1
  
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
      size = 1.05,
      alpha = 0.88
    ) +
    coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
    scale_color_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-lim, lim),
      name = legend_title
    ) +
    labs(title = title) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )
  
  ggsave(file_path, p, width = 6.3, height = 6, dpi = 300, bg = "white")
}

plot_vector_tissue <- function(df, title, file_path) {
  
  df_arrow <- df %>%
    filter(is.finite(CoSRu), is.finite(CoSRv)) %>%
    mutate(
      vec_norm = sqrt(CoSRu^2 + CoSRv^2),
      au = ifelse(vec_norm > 0, CoSRu / vec_norm, 0),
      av = ifelse(vec_norm > 0, CoSRv / vec_norm, 0)
    )
  
  arrow_len <- 0.08
  
  p <- ggplot(df, aes(x = u_tissue, y = v_tissue)) +
    geom_point(aes(color = CoSR_magnitude), size = 1.0, alpha = 0.75) +
    geom_segment(
      data = df_arrow,
      aes(
        x = u_tissue,
        y = v_tissue,
        xend = u_tissue + arrow_len * au,
        yend = v_tissue + arrow_len * av
      ),
      arrow = arrow(length = unit(0.045, "inches")),
      linewidth = 0.25,
      alpha = 0.65,
      inherit.aes = FALSE
    ) +
    coord_fixed() +
    scale_color_viridis(option = "magma", name = "|CoSR|") +
    labs(
      title = title,
      x = "u_tissue",
      y = "v_tissue"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(file_path, p, width = 5.8, height = 5.2, dpi = 300, bg = "white")
}
plot_vector_he <- function(df, title, file_path, background_col = "expr",
                           background_label = "logCPM", background_option = "viridis") {
  
  if (!has_he) return(NULL)
  
  df_plot <- add_plot_xy(df)
  
  df_arrow <- df_plot %>%
    filter(is.finite(vx_pixel), is.finite(vy_pixel), is.finite(CoSR_magnitude)) %>%
    mutate(
      vec_norm = sqrt(vx_pixel^2 + vy_pixel^2),
      ax = ifelse(vec_norm > 0, vx_pixel / vec_norm, 0),
      ay = ifelse(vec_norm > 0, vy_pixel / vec_norm, 0)
    )
  
  arrow_len_pixel <- 10
  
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
      aes(x = plot_x, y = plot_y, color = .data[[background_col]]),
      size = 0.85,
      alpha = 0.78
    ) +
    geom_segment(
      data = df_arrow,
      aes(
        x = plot_x,
        y = plot_y,
        xend = plot_x + arrow_len_pixel * ax,
        yend = plot_y - arrow_len_pixel * ay
      ),
      arrow = arrow(length = unit(0.04, "inches")),
      linewidth = 0.25,
      alpha = 0.68,
      inherit.aes = FALSE
    ) +
    coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
    scale_color_viridis(option = background_option, name = background_label) +
    labs(title = title) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )
  
  ggsave(file_path, p, width = 6.3, height = 6, dpi = 300, bg = "white")
}

# ------------------------------11. 输出 top genes 的主图------------------------------

plot_genes <- v2_gene_summary %>%
  pull(gene) %>%
  unique() %>%
  head(top_plot_n)

write.csv(
  data.frame(gene = plot_genes),
  file.path(dir_tables, "genes_plotted_in_CoSR_v2.csv"),
  row.names = FALSE
)

# 主展示 bandwidth：优先 0.05；如果不存在则用最小 adapt
main_adapt <- if (0.05 %in% adapt_values) 0.05 else min(adapt_values)

for (g in plot_genes) {

  df_g <- cosr_full %>%
    filter(gene == g, adapt_value == main_adapt)

  if (nrow(df_g) == 0) next

  sg <- safe_gene_name(g)
  sbw <- safe_bw(main_adapt)

  plot_array_map(
    df_g,
    value_col = "expr",
    title = paste0(g, " expression map, adapt = ", main_adapt),
    legend_title = "logCPM",
    file_path = file.path(dir_maps, paste0("array_expr_", sg, "_adapt_", sbw, ".png")),
    option = "viridis"
  )

  plot_array_map(
    df_g,
    value_col = "CoSR_magnitude",
    title = paste0(g, " local CoSR magnitude, adapt = ", main_adapt),
    legend_title = "|CoSR|",
    file_path = file.path(dir_maps, paste0("array_CoSR_magnitude_", sg, "_adapt_", sbw, ".png")),
    option = "magma"
  )

  plot_array_map(
    df_g,
    value_col = "CoSRu",
    title = paste0(g, " CoSRu, adapt = ", main_adapt),
    legend_title = "CoSRu",
    file_path = file.path(dir_maps, paste0("array_CoSRu_", sg, "_adapt_", sbw, ".png")),
    option = "plasma"
  )

  plot_array_map(
    df_g,
    value_col = "CoSRv",
    title = paste0(g, " CoSRv, adapt = ", main_adapt),
    legend_title = "CoSRv",
    file_path = file.path(dir_maps, paste0("array_CoSRv_", sg, "_adapt_", sbw, ".png")),
    option = "plasma"
  )

  plot_array_map(
    df_g,
    value_col = "localR2",
    title = paste0(g, " local R², adapt = ", main_adapt),
    legend_title = "local R²",
    file_path = file.path(dir_maps, paste0("array_localR2_", sg, "_adapt_", sbw, ".png")),
    option = "cividis"
  )

  plot_vector_tissue(
    df_g,
    title = paste0(g, " local CoSR vector in tissue coordinates, adapt = ", main_adapt),
    file_path = file.path(dir_maps, paste0("tissue_vector_CoSR_", sg, "_adapt_", sbw, ".png"))
  )

  plot_he_overlay(
    df_g,
    value_col = "expr",
    title = paste0(g, " expression over H&E, adapt = ", main_adapt),
    legend_title = "logCPM",
    file_path = file.path(dir_he, paste0("HE_expr_", sg, "_adapt_", sbw, ".png")),
    option = "viridis"
  )
  
  plot_he_overlay_signed(
    df_g,
    value_col = "CoSRu",
    title = paste0(g, " signed CoSRu over H&E, adapt = ", main_adapt),
    legend_title = expression(CoSR[u]),
    file_path = file.path(dir_he, paste0("HE_signed_CoSRu_", sg, "_adapt_", sbw, ".png"))
  )
  
  plot_he_overlay_signed(
    df_g,
    value_col = "CoSRv",
    title = paste0(g, " signed CoSRv over H&E, adapt = ", main_adapt),
    legend_title = expression(CoSR[v]),
    file_path = file.path(dir_he, paste0("HE_signed_CoSRv_", sg, "_adapt_", sbw, ".png"))
  )
  
  plot_he_overlay(
    df_g,
    value_col = "CoSR_magnitude",
    title = paste0(g, " local CoSR magnitude over H&E, adapt = ", main_adapt),
    legend_title = "|CoSR|",
    file_path = file.path(dir_he, paste0("HE_CoSR_magnitude_", sg, "_adapt_", sbw, ".png")),
    option = "magma"
  )
  
  plot_he_overlay(
    df_g,
    value_col = "localR2",
    title = paste0(g, " local R² over H&E, adapt = ", main_adapt),
    legend_title = "local R²",
    file_path = file.path(dir_he, paste0("HE_localR2_", sg, "_adapt_", sbw, ".png")),
    option = "cividis"
  )
  
  plot_vector_he(
    df_g,
    title = paste0(g, " expression with CoSR vector over H&E, adapt = ", main_adapt),
    file_path = file.path(dir_he, paste0("HE_vector_CoSR_", sg, "_adapt_", sbw, ".png")),
    background_col = "expr",
    background_label = "logCPM",
    background_option = "viridis"
  )
}

# ------------------------------12. 同一基因不同 bandwidth 对比图------------------------------

# 选择前 3 个基因做 bandwidth 对比
bw_plot_genes <- head(plot_genes, 3)

for (g in bw_plot_genes) {

  df_g_all <- cosr_full %>%
    filter(gene == g)

  sg <- safe_gene_name(g)

  p_bw_mag <- ggplot(df_g_all, aes(x = x, y = y, color = CoSR_magnitude)) +
    geom_point(size = 0.85, alpha = 0.85) +
    coord_fixed() +
    scale_y_reverse() +
    facet_wrap(~ adapt_value, nrow = 1) +
    scale_color_viridis(option = "magma", name = "|CoSR|") +
    labs(
      title = paste0(g, " local CoSR magnitude across bandwidths"),
      x = "Array column",
      y = "Array row"
    ) +
    theme_classic(base_size = 10, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  ggsave(
    file.path(dir_bw, paste0("bandwidth_comparison_CoSR_magnitude_", sg, ".png")),
    p_bw_mag,
    width = 11,
    height = 3.4,
    dpi = 300,
    bg = "white"
  )

  p_bw_r2 <- ggplot(df_g_all, aes(x = x, y = y, color = localR2)) +
    geom_point(size = 0.85, alpha = 0.85) +
    coord_fixed() +
    scale_y_reverse() +
    facet_wrap(~ adapt_value, nrow = 1) +
    scale_color_viridis(option = "cividis", name = "local R²") +
    labs(
      title = paste0(g, " local R² across bandwidths"),
      x = "Array column",
      y = "Array row"
    ) +
    theme_classic(base_size = 10, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  ggsave(
    file.path(dir_bw, paste0("bandwidth_comparison_localR2_", sg, ".png")),
    p_bw_r2,
    width = 11,
    height = 3.4,
    dpi = 300,
    bg = "white"
  )
}

# ------------------------------13. summary plots------------------------------

p_localR2 <- ggplot(cosr_summary, aes(x = adapt_value, y = mean_localR2, group = gene, color = gene)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_hline(yintercept = 0.10, linetype = "dotted") +
  labs(
    title = "CoSR v2 mean local R² across local bandwidths",
    x = "Adaptive local bandwidth",
    y = "Mean local R²"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(dir_diag, "CoSR_v2_mean_localR2_across_bandwidths.png"), p_localR2, width = 7, height = 4.8, dpi = 300, bg = "white")

p_template <- ggplot(template_diag, aes(x = adapt_value, y = template_r2_CoSRmag_quadratic, group = gene, color = gene)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  geom_hline(yintercept = template_r2_warning, linetype = "dashed") +
  labs(
    title = "Coordinate-template explainability of CoSR magnitude",
    x = "Adaptive local bandwidth",
    y = "R²: CoSR magnitude explained by tissue coordinates"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(dir_diag, "CoSR_v2_coordinate_template_R2.png"), p_template, width = 7, height = 4.8, dpi = 300, bg = "white")

p_expr_redundancy <- ggplot(cosr_summary, aes(x = adapt_value, y = r2_CoSR_magnitude_explained_by_expr, group = gene, color = gene)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  labs(
    title = "Expression-CoSR magnitude redundancy in CoSR v2",
    x = "Adaptive local bandwidth",
    y = "R² of CoSR magnitude explained by expression"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(dir_diag, "CoSR_v2_expression_redundancy_R2.png"), p_expr_redundancy, width = 7, height = 4.8, dpi = 300, bg = "white")

# ------------------------------14. 可选 permutation for CoSR magnitude------------------------------

if (do_permutation) {

  cat("\nRunning optional permutation validation for CoSR v2 magnitude...\n")

  perm_genes <- head(v2_gene_summary$gene, perm_gene_n)
  perm_records <- list()
  pcounter <- 1

  for (g in perm_genes) {
    for (a in adapt_values) {

      cat("  Permutation v2:", g, "| adapt =", a, "\n")

      real_df <- cosr_full %>% filter(gene == g, adapt_value == a)
      obs_sd_mag <- sd(real_df$CoSR_magnitude, na.rm = TRUE)
      obs_iqr_mag <- IQR(real_df$CoSR_magnitude, na.rm = TRUE)
      obs_mean_mag <- mean(real_df$CoSR_magnitude, na.rm = TRUE)

      perm_sd <- c()
      perm_iqr <- c()
      perm_mean <- c()

      expr_original <- as.numeric(expr_mat[g, ])

      for (pi in seq_len(n_perm)) {
        expr_perm <- expr_original[sample(seq_along(expr_original))]

        expr_tmp <- expr_mat
        expr_tmp[g, ] <- expr_perm

        perm_res <- run_local_cosr_one_gene_bw(
          gene_name = g,
          adapt = a,
          expr_mat = expr_tmp,
          coords_df = coords_df,
          neighbor_cache = neighbor_cache
        )$full

        perm_sd <- c(perm_sd, sd(perm_res$CoSR_magnitude, na.rm = TRUE))
        perm_iqr <- c(perm_iqr, IQR(perm_res$CoSR_magnitude, na.rm = TRUE))
        perm_mean <- c(perm_mean, mean(perm_res$CoSR_magnitude, na.rm = TRUE))
      }

      perm_records[[pcounter]] <- data.frame(
        gene = g,
        adapt_value = a,
        n_perm = n_perm,
        observed_sd_mag = obs_sd_mag,
        perm_mean_sd_mag = mean(perm_sd, na.rm = TRUE),
        p_empirical_sd_mag = (sum(perm_sd >= obs_sd_mag, na.rm = TRUE) + 1) / (length(perm_sd) + 1),
        observed_iqr_mag = obs_iqr_mag,
        perm_mean_iqr_mag = mean(perm_iqr, na.rm = TRUE),
        p_empirical_iqr_mag = (sum(perm_iqr >= obs_iqr_mag, na.rm = TRUE) + 1) / (length(perm_iqr) + 1),
        observed_mean_mag = obs_mean_mag,
        perm_mean_mean_mag = mean(perm_mean, na.rm = TRUE),
        p_empirical_mean_mag = (sum(perm_mean >= obs_mean_mag, na.rm = TRUE) + 1) / (length(perm_mean) + 1)
      )

      pcounter <- pcounter + 1
    }
  }

  perm_v2_summary <- bind_rows(perm_records)

  write.csv(
    perm_v2_summary,
    file.path(dir_tables, "optional_permutation_CoSR_v2_magnitude_summary.csv"),
    row.names = FALSE
  )
}

# ------------------------------15. 完成提示------------------------------

cat("\n🎉 Histology-aligned local CoSR v2 completed!\n")
cat("输出目录：\n")
cat(out_root, "\n\n")

cat("最重要的结果表：\n")
cat(file.path(dir_tables, "final_local_vector_CoSR_v2_recommendation.csv"), "\n")
cat(file.path(dir_diag, "coordinate_template_diagnosis_by_gene_bw.csv"), "\n")
cat(file.path(dir_diag, "summary_CoSR_map_similarity_by_bw.csv"), "\n\n")

cat("最重要的图：\n")
cat(file.path(dir_coords, "HE_tissue_major_axis_u.png"), "\n")
cat(file.path(dir_coords, "HE_tissue_minor_axis_v.png"), "\n")
cat(file.path(dir_diag, "CoSR_v2_coordinate_template_R2.png"), "\n")
cat(file.path(dir_diag, "CoSR_v2_mean_localR2_across_bandwidths.png"), "\n")
cat(file.path(dir_he), "\n")
