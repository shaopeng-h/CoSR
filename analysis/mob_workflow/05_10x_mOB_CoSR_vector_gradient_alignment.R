# ============================================================
# 05_10x_mOB_CoSR_vector_gradient_alignment.R
# ============================================================
# 目的：
# 在 04 per-module expression-domain edge 分析之后，
# 进一步补强 CoSR 的核心定义：
#
#   CoSR is a histology-aligned local spatial expression-change coefficient field.
#   CoSR 不是单纯表达量图，也不是单纯边界检测；
#   它应当反映基因/模块活性相对于组织坐标的局部变化斜率。
#
# 本脚本验证三个问题：
#
#   1. CoSR vector 是否与独立计算的 smoothed expression gradient 方向一致？
#      即 CoSRu/CoSRv 的方向是否接近局部表达梯度方向。
#
#   2. CoSR magnitude 是否与独立 gradient magnitude 有正相关？
#      即 CoSR 高值是否确实对应表达变化强的位置。
#
#   3. 这些关系在 local R² 较高的可信区域是否更明显？
#      即 CoSR 解释应优先发生在局部模型拟合较好的区域。
#
# 输入依赖：
#   需要先运行新版 04：
#   C:/app_yingyong/RStudio/d/GWR/newresults_10x_mOB/
#     CoSR_v2_mOB_transition_biology/
#
# 主要读取：
#   tables/coords_used_for_transition_biology.csv
#   tables/marker_module_scores_by_spot.csv
#   tables/smoothed_marker_module_scores_by_spot.csv
#   tables/marker_module_CoSR_v2_full.csv
#   tables/per_module_expression_domain_edge_by_spot.csv
#   tables/final_mOB_module_CoSR_per_module_edge_summary.csv
#
# 输出：
#   C:/app_yingyong/RStudio/d/GWR/newresults_10x_mOB/
#     CoSR_v2_mOB_vector_gradient_alignment/
#
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ------------------------------0. 路径和参数------------------------------

project_root <- normalizePath(Sys.getenv("COSR_WORK_ROOT", unset = getwd()), mustWork = TRUE)

biology_root <- file.path(
  project_root,
  "newresults_10x_mOB",
  "CoSR_v2_mOB_transition_biology"
)

spatial_dir <- file.path(project_root, "data_10x_mOB", "spatial")

out_root <- file.path(
  project_root,
  "newresults_10x_mOB",
  "CoSR_v2_mOB_vector_gradient_alignment"
)

dir_tables <- file.path(out_root, "tables")
dir_figures <- file.path(out_root, "figures")
dir_he <- file.path(out_root, "HE_alignment_maps")
dir_vectors <- file.path(out_root, "vector_overlay_maps")

if (dir.exists(out_root)) {
  unlink(out_root, recursive = TRUE, force = TRUE)
}

for (d in c(out_root, dir_tables, dir_figures, dir_he, dir_vectors)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# 与 04 主结果一致
main_adapt <- 0.05

# 用于“独立表达梯度”的平滑梯度邻域
# 注意：这里不是重新计算 CoSR，而是用 smoothed module score 的局部平面梯度
gradient_k <- 30

# localR² 可信区域阈值
localR2_cutoffs <- c(0.05, 0.10, 0.15, 0.20)
main_localR2_cutoff <- 0.10

# 只在 CoSR-high 区域也进行重点验证
cosr_high_fraction <- 0.20
gradient_high_fraction <- 0.20

# HE 上画箭头时的参数
max_arrows <- 150
arrow_len_pixel <- 10
point_size <- 0.95

cat("输出目录：", out_root, "\n")
cat("主 adapt =", main_adapt, "\n")
cat("gradient_k =", gradient_k, "\n")
cat("main localR² cutoff =", main_localR2_cutoff, "\n\n")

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

# ------------------------------2. 读取 04 输出------------------------------

coords_file <- file.path(biology_root, "tables", "coords_used_for_transition_biology.csv")
module_scores_file <- file.path(biology_root, "tables", "marker_module_scores_by_spot.csv")
smooth_scores_file <- file.path(biology_root, "tables", "smoothed_marker_module_scores_by_spot.csv")
cosr_file <- file.path(biology_root, "tables", "marker_module_CoSR_v2_full.csv")
edge_file <- file.path(biology_root, "tables", "per_module_expression_domain_edge_by_spot.csv")
summary04_file <- file.path(biology_root, "tables", "final_mOB_module_CoSR_per_module_edge_summary.csv")

required_files <- c(coords_file, module_scores_file, smooth_scores_file, cosr_file, edge_file)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "缺少 04 的输出文件，请先运行新版 04 脚本。缺少：\n",
    paste(missing_files, collapse = "\n")
  )
}

coords_df <- read.csv(coords_file, check.names = FALSE)
module_scores_df <- read.csv(module_scores_file, check.names = FALSE)
smooth_scores_df <- read.csv(smooth_scores_file, check.names = FALSE)
cosr_full <- read.csv(cosr_file, check.names = FALSE)
domain_edge_df <- read.csv(edge_file, check.names = FALSE)

coords_df$sample <- tolower(coords_df$sample)
module_scores_df$sample <- tolower(module_scores_df$sample)
smooth_scores_df$sample <- tolower(smooth_scores_df$sample)
cosr_full$sample <- tolower(cosr_full$sample)
domain_edge_df$sample <- tolower(domain_edge_df$sample)

module_names <- setdiff(colnames(module_scores_df), "sample")

cat("读取 module 数量：", length(module_names), "\n")
cat("modules:\n")
print(module_names)
cat("\n")

# 只分析 main_adapt 的 CoSR
cosr_main <- cosr_full %>%
  filter(abs(adapt_value - main_adapt) < 1e-9)

if (nrow(cosr_main) == 0) {
  stop("在 marker_module_CoSR_v2_full.csv 中找不到 adapt_value = ", main_adapt, " 的结果。")
}

# HE 图像
lowres_img_file <- file.path(spatial_dir, "tissue_lowres_image.png")
scalefactors_file <- file.path(spatial_dir, "scalefactors_json.json")

has_he <- file.exists(lowres_img_file) && file.exists(scalefactors_file)

if (has_he) {
  he_img <- png::readPNG(lowres_img_file)
  img_h <- dim(he_img)[1]
  img_w <- dim(he_img)[2]
} else {
  warning("没有找到 H&E image 或 scalefactors，H&E overlay 图会被跳过。")
}
add_plot_xy <- function(df) {
  df %>%
    mutate(
      plot_x = pixel_x_lowres,
      plot_y = img_h - pixel_y_lowres
    )
}
# ------------------------------3. 工具函数------------------------------

safe_name <- function(x) {
  gsub("[^A-Za-z0-9_\\-]", "_", x)
}

get_knn_indices <- function(dist_mat, k = 30, include_self = TRUE) {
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

weighted_local_r2 <- function(y, yhat, w) {
  ybar <- weighted.mean(y, w, na.rm = TRUE)
  sse <- sum(w * (y - yhat)^2, na.rm = TRUE)
  sst <- sum(w * (y - ybar)^2, na.rm = TRUE)
  if (!is.finite(sst) || sst <= 0) return(NA_real_)
  1 - sse / sst
}

# 计算 smoothed module score 的独立局部梯度：
# 在每个 spot 周围，用 smoothed score ~ du + dv 拟合局部平面。
# 输出 gradient_u / gradient_v / gradient_magnitude / gradient_localR2。
compute_local_gradient <- function(score_vec, coords_df, dist_mat, k = 30) {

  n <- length(score_vec)
  idx_list <- get_knn_indices(dist_mat, k = k, include_self = TRUE)

  gu <- rep(NA_real_, n)
  gv <- rep(NA_real_, n)
  gmag <- rep(NA_real_, n)
  gr2 <- rep(NA_real_, n)

  u <- coords_df$u_tissue
  v <- coords_df$v_tissue

  for (i in seq_len(n)) {

    idx <- idx_list[[i]]
    d <- dist_mat[i, idx]
    h <- max(d, na.rm = TRUE)

    if (!is.finite(h) || h == 0) {
      w <- rep(1, length(idx))
    } else {
      w <- exp(-0.5 * (d / h)^2)
    }

    y <- score_vec[idx]
    du <- u[idx] - u[i]
    dv <- v[idx] - v[i]

    good <- is.finite(y) & is.finite(du) & is.finite(dv) & is.finite(w) & w > 0

    if (sum(good) < 8) next

    X <- cbind(
      intercept = 1,
      du = du[good],
      dv = dv[good]
    )

    fit <- tryCatch(
      lm.wfit(x = X, y = y[good], w = w[good]),
      error = function(e) NULL
    )

    if (is.null(fit)) next
    if (length(fit$coefficients) < 3) next

    coefs <- fit$coefficients
    gu[i] <- coefs[2]
    gv[i] <- coefs[3]
    gmag[i] <- sqrt(gu[i]^2 + gv[i]^2)

    yhat <- as.vector(X %*% coefs)
    gr2[i] <- weighted_local_r2(y[good], yhat, w[good])
  }

  data.frame(
    gradient_u = gu,
    gradient_v = gv,
    gradient_magnitude = gmag,
    gradient_localR2 = gr2,
    stringsAsFactors = FALSE
  )
}

# 角度差：0 = 完全同向，pi = 完全反向
angle_difference <- function(theta1, theta2) {
  diff <- abs(theta1 - theta2)
  pmin(diff, 2 * pi - diff)
}

# 为了斜率方向验证，方向有两种理解：
# 1) signed alignment：CoSR vector 是否和表达增高方向一致；
# 2) axis alignment：如果只关注“变化轴”而不关心正负方向，可用 abs(cosine)。
#
# 这里两个都输出：
# cosine_similarity     = signed direction similarity
# abs_cosine_similarity = axis similarity
compute_alignment_metrics <- function(CoSRu, CoSRv, gu, gv) {

  cosr_mag <- sqrt(CoSRu^2 + CoSRv^2)
  grad_mag <- sqrt(gu^2 + gv^2)

  dot <- CoSRu * gu + CoSRv * gv
  denom <- cosr_mag * grad_mag

  cosine <- ifelse(is.finite(denom) & denom > 0, dot / denom, NA_real_)
  cosine <- pmax(pmin(cosine, 1), -1)

  abs_cosine <- abs(cosine)

  angle_rad <- acos(cosine)
  angle_deg <- angle_rad * 180 / pi

  axis_angle_deg <- acos(abs_cosine) * 180 / pi

  data.frame(
    cosine_similarity = cosine,
    abs_cosine_similarity = abs_cosine,
    angle_deg = angle_deg,
    axis_angle_deg = axis_angle_deg,
    stringsAsFactors = FALSE
  )
}

plot_he_overlay_continuous <- function(df, value_col, title, legend_title, file_path,
                                       option = "viridis", point_size = 0.95) {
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

# ------------------------------4. 计算每个 module 的独立 expression gradient------------------------------

cat("计算 smoothed expression gradient...\n")

coords_model <- as.matrix(coords_df[, c("u_tissue", "v_tissue")])
dist_mat <- as.matrix(dist(coords_model))

gradient_list <- list()

for (m in module_names) {

  smooth_col <- paste0(m, "_smooth")

  if (!smooth_col %in% colnames(smooth_scores_df)) {
    stop("找不到 smoothed score 列：", smooth_col)
  }

  score_vec <- smooth_scores_df[[smooth_col]]

  grad_df <- compute_local_gradient(
    score_vec = score_vec,
    coords_df = coords_df,
    dist_mat = dist_mat,
    k = gradient_k
  )

  gradient_list[[m]] <- data.frame(
    sample = coords_df$sample,
    module = m,
    smoothed_module_score = score_vec,
    grad_df,
    stringsAsFactors = FALSE
  )
}

gradient_df <- bind_rows(gradient_list)

write.csv(
  gradient_df,
  file.path(dir_tables, "independent_smoothed_expression_gradient_by_spot.csv"),
  row.names = FALSE
)

cat("✅ gradient finished.\n\n")

# ------------------------------5. 合并 CoSR 和 gradient，计算 alignment------------------------------

cat("计算 CoSR-gradient alignment...\n")

alignment_df <- cosr_main %>%
  select(
    sample, module, adapt_value, module_score,
    CoSRu, CoSRv, CoSR_magnitude, CoSR_direction, localR2,
    pixel_x_lowres, pixel_y_lowres, u_tissue, v_tissue
  ) %>%
  left_join(
    gradient_df,
    by = c("sample", "module")
  ) %>%
  left_join(
    domain_edge_df %>%
      select(
        sample, module,
        in_expression_domain_top30,
        expression_high_top20,
        domain_edge_band,
        domain_interior,
        domain_region,
        distance_to_domain_edge
      ),
    by = c("sample", "module")
  )

align_metrics <- compute_alignment_metrics(
  alignment_df$CoSRu,
  alignment_df$CoSRv,
  alignment_df$gradient_u,
  alignment_df$gradient_v
)

alignment_df <- bind_cols(alignment_df, align_metrics) %>%
  group_by(module) %>%
  mutate(
    CoSR_high_top20 =
      CoSR_magnitude >= quantile(CoSR_magnitude, probs = 1 - cosr_high_fraction, na.rm = TRUE),
    gradient_high_top20 =
      gradient_magnitude >= quantile(gradient_magnitude, probs = 1 - gradient_high_fraction, na.rm = TRUE),
    localR2_ge_0p05 = localR2 >= 0.05,
    localR2_ge_0p10 = localR2 >= 0.10,
    localR2_ge_0p15 = localR2 >= 0.15,
    localR2_ge_0p20 = localR2 >= 0.20
  ) %>%
  ungroup()

write.csv(
  alignment_df,
  file.path(dir_tables, "module_CoSR_gradient_alignment_by_spot.csv"),
  row.names = FALSE
)

# ------------------------------6. 总体 summary：每个 module 的方向一致性和幅度相关------------------------------

summarise_alignment_subset <- function(df, subset_name) {

  df %>%
    group_by(module) %>%
    summarise(
      subset = subset_name,
      n_spots = n(),
      n_valid = sum(is.finite(abs_cosine_similarity), na.rm = TRUE),

      mean_localR2 = mean(localR2, na.rm = TRUE),
      median_localR2 = median(localR2, na.rm = TRUE),

      mean_CoSR_magnitude = mean(CoSR_magnitude, na.rm = TRUE),
      median_CoSR_magnitude = median(CoSR_magnitude, na.rm = TRUE),

      mean_gradient_magnitude = mean(gradient_magnitude, na.rm = TRUE),
      median_gradient_magnitude = median(gradient_magnitude, na.rm = TRUE),

      mean_cosine_similarity = mean(cosine_similarity, na.rm = TRUE),
      median_cosine_similarity = median(cosine_similarity, na.rm = TRUE),
      mean_abs_cosine_similarity = mean(abs_cosine_similarity, na.rm = TRUE),
      median_abs_cosine_similarity = median(abs_cosine_similarity, na.rm = TRUE),

      mean_axis_angle_deg = mean(axis_angle_deg, na.rm = TRUE),
      median_axis_angle_deg = median(axis_angle_deg, na.rm = TRUE),

      cor_CoSRmag_gradientmag_pearson =
        suppressWarnings(cor(CoSR_magnitude, gradient_magnitude, method = "pearson", use = "complete.obs")),
      cor_CoSRmag_gradientmag_spearman =
        suppressWarnings(cor(CoSR_magnitude, gradient_magnitude, method = "spearman", use = "complete.obs")),

      lm_p_CoSRmag_gradientmag = tryCatch(
        summary(lm(CoSR_magnitude ~ gradient_magnitude))$coefficients[2, 4],
        error = function(e) NA_real_
      ),

      # angle 是否明显小于 45 度：越多越支持斜率方向一致
      fraction_axis_angle_lt_30 = mean(axis_angle_deg < 30, na.rm = TRUE),
      fraction_axis_angle_lt_45 = mean(axis_angle_deg < 45, na.rm = TRUE),
      fraction_abs_cosine_gt_0p7 = mean(abs_cosine_similarity > 0.7, na.rm = TRUE),

      .groups = "drop"
    )
}

summary_all <- summarise_alignment_subset(alignment_df, "all_spots")

summary_cosr_high <- summarise_alignment_subset(
  alignment_df %>% filter(CoSR_high_top20),
  "CoSR_high_top20"
)

summary_edge <- summarise_alignment_subset(
  alignment_df %>% filter(domain_edge_band),
  "domain_edge_band"
)

summary_cosr_high_edge <- summarise_alignment_subset(
  alignment_df %>% filter(CoSR_high_top20, domain_edge_band),
  "CoSR_high_top20_and_edge"
)

summary_high_localR2 <- summarise_alignment_subset(
  alignment_df %>% filter(localR2 >= main_localR2_cutoff),
  paste0("localR2_ge_", main_localR2_cutoff)
)

summary_cosr_high_high_localR2 <- summarise_alignment_subset(
  alignment_df %>% filter(CoSR_high_top20, localR2 >= main_localR2_cutoff),
  paste0("CoSR_high_top20_and_localR2_ge_", main_localR2_cutoff)
)

alignment_summary_by_subset <- bind_rows(
  summary_all,
  summary_cosr_high,
  summary_edge,
  summary_cosr_high_edge,
  summary_high_localR2,
  summary_cosr_high_high_localR2
) %>%
  group_by(subset) %>%
  mutate(
    lm_p_CoSRmag_gradientmag_adj =
      p.adjust(lm_p_CoSRmag_gradientmag, method = "BH")
  ) %>%
  ungroup()

write.csv(
  alignment_summary_by_subset,
  file.path(dir_tables, "module_CoSR_gradient_alignment_summary_by_subset.csv"),
  row.names = FALSE
)

# localR² 阈值系列
localR2_cutoff_summary <- bind_rows(lapply(localR2_cutoffs, function(cutoff) {

  df_cut <- alignment_df %>% filter(localR2 >= cutoff)

  summarise_alignment_subset(
    df_cut,
    paste0("localR2_ge_", cutoff)
  ) %>%
    mutate(localR2_cutoff = cutoff)
}))

write.csv(
  localR2_cutoff_summary,
  file.path(dir_tables, "module_CoSR_gradient_alignment_by_localR2_cutoff.csv"),
  row.names = FALSE
)

# 结合 04 的 edge enrichment summary，生成最终推荐表
summary_main <- alignment_summary_by_subset %>%
  filter(subset == paste0("CoSR_high_top20_and_localR2_ge_", main_localR2_cutoff)) %>%
  select(
    module,
    alignment_subset = subset,
    n_valid_alignment = n_valid,
    mean_abs_cosine_similarity,
    median_abs_cosine_similarity,
    mean_axis_angle_deg,
    median_axis_angle_deg,
    cor_CoSRmag_gradientmag_spearman,
    fraction_axis_angle_lt_45,
    fraction_abs_cosine_gt_0p7
  )

if (file.exists(summary04_file)) {
  summary04 <- read.csv(summary04_file, check.names = FALSE)

  final_recommendation <- summary04 %>%
    left_join(summary_main, by = "module") %>%
    mutate(
      vector_gradient_support = case_when(
        median_abs_cosine_similarity >= 0.70 &
          cor_CoSRmag_gradientmag_spearman > 0 &
          fraction_axis_angle_lt_45 >= 0.50 ~ "strong_vector_gradient_support",

        median_abs_cosine_similarity >= 0.55 &
          fraction_axis_angle_lt_45 >= 0.35 ~ "moderate_vector_gradient_support",

        TRUE ~ "weak_or_module_specific_support"
      ),
      mOB_CoSR_interpretation_class = case_when(
        module %in% c("Oligodendrocyte_myelin", "Olfactory_sensory_input") &
          vector_gradient_support != "weak_or_module_specific_support" ~ "primary_mOB_CoSR_slope_case",

        module %in% c("Astrocyte_glia", "Endothelial_vascular") &
          vector_gradient_support != "weak_or_module_specific_support" ~ "supporting_mOB_CoSR_case",

        TRUE ~ "not_primary_for_mOB_slope_claim"
      )
    )
} else {
  final_recommendation <- summary_main %>%
    mutate(
      vector_gradient_support = case_when(
        median_abs_cosine_similarity >= 0.70 &
          cor_CoSRmag_gradientmag_spearman > 0 &
          fraction_axis_angle_lt_45 >= 0.50 ~ "strong_vector_gradient_support",
        median_abs_cosine_similarity >= 0.55 &
          fraction_axis_angle_lt_45 >= 0.35 ~ "moderate_vector_gradient_support",
        TRUE ~ "weak_or_module_specific_support"
      ),
      mOB_CoSR_interpretation_class = case_when(
        module %in% c("Oligodendrocyte_myelin", "Olfactory_sensory_input") &
          vector_gradient_support != "weak_or_module_specific_support" ~ "primary_mOB_CoSR_slope_case",
        module %in% c("Astrocyte_glia", "Endothelial_vascular") &
          vector_gradient_support != "weak_or_module_specific_support" ~ "supporting_mOB_CoSR_case",
        TRUE ~ "not_primary_for_mOB_slope_claim"
      )
    )
}

write.csv(
  final_recommendation,
  file.path(dir_tables, "final_CoSR_slope_interpretation_recommendation.csv"),
  row.names = FALSE
)

cat("✅ alignment summary finished.\n\n")

# ------------------------------7. 可视化：方向一致性和幅度相关------------------------------

cat("绘制 summary plots...\n")

# 7.1 abs cosine by subset
plot_subset_df <- alignment_df %>%
  mutate(
    subset_group = case_when(
      CoSR_high_top20 & localR2 >= main_localR2_cutoff & domain_edge_band ~ "CoSR-high + high localR² + edge",
      CoSR_high_top20 & localR2 >= main_localR2_cutoff ~ "CoSR-high + high localR²",
      CoSR_high_top20 ~ "CoSR-high",
      TRUE ~ "all other spots"
    ),
    subset_group = factor(
      subset_group,
      levels = c(
        "all other spots",
        "CoSR-high",
        "CoSR-high + high localR²",
        "CoSR-high + high localR² + edge"
      )
    )
  )

p_cosine_box <- ggplot(
  plot_subset_df,
  aes(x = subset_group, y = abs_cosine_similarity, fill = subset_group)
) +
  geom_boxplot(outlier.size = 0.25, alpha = 0.78) +
  facet_wrap(~ module, ncol = 3) +
  labs(
    title = "CoSR vector aligns with independent local expression-gradient direction",
    x = NULL,
    y = "|cosine similarity|"
  ) +
  theme_classic(base_size = 9, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none",
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_figures, "boxplot_abs_cosine_similarity_by_module_and_subset.png"),
  p_cosine_box,
  width = 11,
  height = 7,
  dpi = 300,
  bg = "white"
)

# 7.2 axis angle distribution
p_angle_density <- ggplot(
  alignment_df %>% filter(is.finite(axis_angle_deg)),
  aes(x = axis_angle_deg)
) +
  geom_histogram(bins = 36, fill = "grey65", color = "white") +
  geom_vline(xintercept = 45, linetype = "dashed", linewidth = 0.5) +
  facet_wrap(~ module, ncol = 3, scales = "free_y") +
  labs(
    title = "Distribution of CoSR-gradient axis angle",
    x = "Axis angle between CoSR vector and expression gradient (degrees)",
    y = "Number of spots"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_figures, "histogram_CoSR_gradient_axis_angle_by_module.png"),
  p_angle_density,
  width = 10,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

# 7.3 CoSR magnitude vs independent gradient magnitude
p_mag_scatter <- ggplot(
  alignment_df,
  aes(x = gradient_magnitude, y = CoSR_magnitude)
) +
  geom_point(size = 0.55, alpha = 0.35) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.7) +
  facet_wrap(~ module, scales = "free", ncol = 3) +
  labs(
    title = "CoSR magnitude compared with independent local expression-gradient magnitude",
    x = "Independent gradient magnitude of smoothed module score",
    y = "CoSR magnitude"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_figures, "scatter_CoSR_magnitude_vs_gradient_magnitude_by_module.png"),
  p_mag_scatter,
  width = 10,
  height = 6.5,
  dpi = 300,
  bg = "white"
)

# 7.4 localR² threshold effect
p_localR2_effect <- localR2_cutoff_summary %>%
  ggplot(
    aes(x = localR2_cutoff, y = median_abs_cosine_similarity, color = module)
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  labs(
    title = "Vector-gradient alignment after local R² filtering",
    x = "local R² cutoff",
    y = "Median |cosine similarity|"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  file.path(dir_figures, "lineplot_alignment_vs_localR2_cutoff.png"),
  p_localR2_effect,
  width = 7.8,
  height = 5.2,
  dpi = 300,
  bg = "white"
)

# 7.5 final recommendation summary
p_final <- final_recommendation %>%
  select(
    module,
    median_abs_cosine_similarity,
    cor_CoSRmag_gradientmag_spearman,
    fraction_axis_angle_lt_45
  ) %>%
  pivot_longer(
    cols = -module,
    names_to = "metric",
    values_to = "value"
  ) %>%
  ggplot(aes(x = module, y = value)) +
  geom_col(width = 0.65) +
  coord_flip() +
  facet_wrap(~ metric, scales = "free_x", ncol = 1) +
  labs(
    title = "Summary of CoSR slope-interpretation evidence",
    x = NULL,
    y = "Value"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(dir_figures, "summary_CoSR_slope_interpretation_evidence.png"),
  p_final,
  width = 8,
  height = 7,
  dpi = 300,
  bg = "white"
)

cat("✅ summary plots finished.\n\n")

# ------------------------------8. HE maps：alignment / gradient / vector overlay------------------------------

cat("绘制 HE alignment maps...\n")

# 代表 module：优先用 04/05 推荐，否则默认
if ("mOB_CoSR_interpretation_class" %in% colnames(final_recommendation)) {
  representative_modules <- final_recommendation %>%
    filter(mOB_CoSR_interpretation_class %in% c("primary_mOB_CoSR_slope_case", "supporting_mOB_CoSR_case")) %>%
    arrange(desc(median_abs_cosine_similarity)) %>%
    pull(module) %>%
    unique() %>%
    head(4)
} else {
  representative_modules <- character(0)
}

if (length(representative_modules) == 0) {
  representative_modules <- intersect(
    c("Oligodendrocyte_myelin", "Olfactory_sensory_input", "Astrocyte_glia", "Endothelial_vascular"),
    module_names
  )
}

write.csv(
  data.frame(module = representative_modules),
  file.path(dir_tables, "representative_modules_for_HE_alignment_maps.csv"),
  row.names = FALSE
)

for (m in representative_modules) {

  sm <- safe_name(m)
  df_m <- alignment_df %>% filter(module == m)

  # 8.1 alignment map
  plot_he_overlay_continuous(
    df = df_m,
    value_col = "abs_cosine_similarity",
    title = paste0(m, " CoSR-gradient alignment over H&E"),
    legend_title = "|cosine|",
    file_path = file.path(dir_he, paste0("HE_", sm, "_CoSR_gradient_abs_cosine_alignment.png")),
    option = "plasma",
    point_size = point_size
  )

  # 8.2 axis angle map
  plot_he_overlay_continuous(
    df = df_m,
    value_col = "axis_angle_deg",
    title = paste0(m, " CoSR-gradient axis angle over H&E"),
    legend_title = "axis angle\n(deg)",
    file_path = file.path(dir_he, paste0("HE_", sm, "_CoSR_gradient_axis_angle.png")),
    option = "magma",
    point_size = point_size
  )

  # 8.3 gradient magnitude map
  plot_he_overlay_continuous(
    df = df_m,
    value_col = "gradient_magnitude",
    title = paste0(m, " independent expression-gradient magnitude"),
    legend_title = "|gradient|",
    file_path = file.path(dir_he, paste0("HE_", sm, "_independent_gradient_magnitude.png")),
    option = "viridis",
    point_size = point_size
  )

  # 8.4 vector overlay：同时画 CoSR vector 和 gradient vector
  #      只画 CoSR-high + localR² 高的点，避免太乱。
  if (has_he) {

    df_arrow <- df_m %>%
      filter(
        is.finite(CoSRu), is.finite(CoSRv),
        is.finite(gradient_u), is.finite(gradient_v),
        is.finite(CoSR_magnitude), is.finite(localR2)
      ) %>%
      filter(CoSR_high_top20, localR2 >= main_localR2_cutoff) %>%
      mutate(
        cosr_norm = sqrt(CoSRu^2 + CoSRv^2),
        grad_norm = sqrt(gradient_u^2 + gradient_v^2),

        cosr_au = ifelse(cosr_norm > 0, CoSRu / cosr_norm, 0),
        cosr_av = ifelse(cosr_norm > 0, CoSRv / cosr_norm, 0),

        grad_au = ifelse(grad_norm > 0, gradient_u / grad_norm, 0),
        grad_av = ifelse(grad_norm > 0, gradient_v / grad_norm, 0)
      )

    set.seed(123)
    if (nrow(df_arrow) > max_arrows) {
      df_arrow <- df_arrow %>% slice_sample(n = max_arrows)
    }

    # 注意：
    # 在 H&E 图上，这里的箭头是方向示意。
    # v 近似映射到左右，u 近似映射到上下；
    # 图像 y 轴向下，所以 u 方向在 y 上取负号。
    df_m_plot <- add_plot_xy(df_m)
    df_arrow_plot <- add_plot_xy(df_arrow)
    
    p_overlay <- ggplot() +
      annotation_raster(
        he_img,
        xmin = 0,
        xmax = img_w,
        ymin = 0,
        ymax = img_h
      ) +
      geom_point(
        data = df_m_plot,
        aes(x = plot_x, y = plot_y, color = abs_cosine_similarity),
        size = 0.85,
        alpha = 0.75
      ) +
      # CoSR vector：黑色实线箭头
      geom_segment(
        data = df_arrow_plot,
        aes(
          x = plot_x,
          y = plot_y,
          xend = plot_x + arrow_len_pixel * cosr_av,
          yend = plot_y + arrow_len_pixel * cosr_au
        ),
        arrow = arrow(length = unit(0.045, "inches")),
        linewidth = 0.28,
        alpha = 0.78,
        color = "black",
        inherit.aes = FALSE
      ) +
      # gradient vector：灰色虚线箭头
      geom_segment(
        data = df_arrow_plot,
        aes(
          x = plot_x,
          y = plot_y,
          xend = plot_x + arrow_len_pixel * grad_av,
          yend = plot_y + arrow_len_pixel * grad_au
        ),
        arrow = arrow(length = unit(0.045, "inches")),
        linewidth = 0.28,
        alpha = 0.70,
        color = "grey45",
        linetype = "dashed",
        inherit.aes = FALSE
      ) +
      coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
      scale_color_viridis(option = "plasma", name = "|cosine|") +
      labs(
        title = paste0(m, " CoSR vector vs expression-gradient vector")
      ) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right"
      )

    ggsave(
      file.path(dir_vectors, paste0("HE_", sm, "_CoSR_vector_vs_expression_gradient_vector.png")),
      p_overlay,
      width = 6.8,
      height = 6.2,
      dpi = 300,
      bg = "white"
    )
  }
}

cat("✅ HE alignment maps finished.\n\n")

# ------------------------------9. 输出说明表------------------------------

readme_lines <- c(
  "05 CoSR vector-gradient alignment analysis",
  "",
  "Main purpose:",
  "This analysis directly supports the interpretation of CoSR as a local spatial expression-change slope/coefficient.",
  "",
  "Key tables:",
  "1. module_CoSR_gradient_alignment_by_spot.csv",
  "   Spot-level CoSR, independent gradient, cosine similarity, axis angle, localR2, and edge labels.",
  "",
  "2. module_CoSR_gradient_alignment_summary_by_subset.csv",
  "   Module-level summary for all spots, CoSR-high spots, edge spots, high-localR2 spots, etc.",
  "",
  "3. module_CoSR_gradient_alignment_by_localR2_cutoff.csv",
  "   Shows whether CoSR-gradient alignment improves after localR2 filtering.",
  "",
  "4. final_CoSR_slope_interpretation_recommendation.csv",
  "   Combined table recommending which marker modules are suitable primary/supporting mOB CoSR slope cases.",
  "",
  "Key figures:",
  "1. boxplot_abs_cosine_similarity_by_module_and_subset.png",
  "2. histogram_CoSR_gradient_axis_angle_by_module.png",
  "3. scatter_CoSR_magnitude_vs_gradient_magnitude_by_module.png",
  "4. lineplot_alignment_vs_localR2_cutoff.png",
  "5. summary_CoSR_slope_interpretation_evidence.png",
  "6. HE_*_CoSR_vector_vs_expression_gradient_vector.png",
  "",
  "Interpretation:",
  "High abs_cosine_similarity means CoSR vector is directionally aligned with the local expression-gradient axis.",
  "Low axis_angle_deg means CoSR vector direction is close to the independent gradient direction.",
  "Positive CoSR magnitude-gradient magnitude correlation supports CoSR as a local slope/change-strength coefficient.",
  "Improved alignment after localR2 filtering supports localR2 as a QC criterion for CoSR interpretation."
)

writeLines(
  readme_lines,
  con = file.path(out_root, "README_05_CoSR_vector_gradient_alignment.txt")
)

# ------------------------------10. 完成提示------------------------------

cat("\n🎉 05 CoSR vector-gradient alignment analysis completed!\n\n")

cat("最重要的结果表：\n")
cat(file.path(dir_tables, "final_CoSR_slope_interpretation_recommendation.csv"), "\n")
cat(file.path(dir_tables, "module_CoSR_gradient_alignment_summary_by_subset.csv"), "\n")
cat(file.path(dir_tables, "module_CoSR_gradient_alignment_by_localR2_cutoff.csv"), "\n")
cat(file.path(dir_tables, "module_CoSR_gradient_alignment_by_spot.csv"), "\n\n")

cat("最重要的图：\n")
cat(file.path(dir_figures, "boxplot_abs_cosine_similarity_by_module_and_subset.png"), "\n")
cat(file.path(dir_figures, "histogram_CoSR_gradient_axis_angle_by_module.png"), "\n")
cat(file.path(dir_figures, "scatter_CoSR_magnitude_vs_gradient_magnitude_by_module.png"), "\n")
cat(file.path(dir_figures, "lineplot_alignment_vs_localR2_cutoff.png"), "\n")
cat(file.path(dir_figures, "summary_CoSR_slope_interpretation_evidence.png"), "\n")
cat(file.path(dir_vectors, "HE_<module>_CoSR_vector_vs_expression_gradient_vector.png"), "\n\n")

cat("推荐优先查看代表模块：\n")
print(representative_modules)

