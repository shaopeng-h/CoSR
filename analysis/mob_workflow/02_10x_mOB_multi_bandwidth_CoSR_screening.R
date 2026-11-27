# ============================================================
# 02_10x_mOB_multi_bandwidth_CoSR_screening.R
# 目的：
# 1. 在 10x Visium Adult Mouse Olfactory Bulb 数据上进行 CoSR 主分析
# 2. 不再使用“自动 bandwidth 先筛选、事后 fixed bandwidth 验证”的旧逻辑
# 3. 直接在多个 fixed adaptive bandwidth 下进行 multi-bandwidth CoSR screening
# 4. 用 permutation 验证 top candidates 的 CoSRx amplitude 是否强于随机
# 5. 不把 p_moran 作为一票否决项，而是用 observed Moran's I + moran_delta_vs_perm 判断空间结构
# 6. 输出 scale-aware CoSR-positive candidate genes 以及 H&E overlay 图
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ------------------------------0. 路径设置------------------------------

project_root <- normalizePath(Sys.getenv("COSR_WORK_ROOT", unset = getwd()), mustWork = TRUE)

# 01_10x_mOB_preprocessing.R 输出目录
processed_dir <- file.path(project_root, "processed_data_10x_mOB")

# 原始 10x 数据目录，用于读取 H&E 图像
data_dir <- file.path(project_root, "data_10x_mOB")
spatial_dir <- file.path(data_dir, "spatial")

# 10x 新主线结果目录
newresults_root <- file.path(project_root, "newresults_10x_mOB")
screen_dir <- file.path(newresults_root, "multi_bandwidth_CoSR_screening")

dir_prescreen <- file.path(screen_dir, "01_prescreen_expression_spatial")
dir_gwr <- file.path(screen_dir, "02_multi_bandwidth_gwr")
dir_perm <- file.path(screen_dir, "03_permutation_validation")
dir_fig <- file.path(screen_dir, "04_figures_top_candidates")
dir_he <- file.path(screen_dir, "05_HE_overlay_top_candidates")

# 每次运行覆盖旧的 10x CoSR screening 结果，避免旧图旧表残留
if (dir.exists(screen_dir)) {
  unlink(screen_dir, recursive = TRUE, force = TRUE)
}

for (d in c(newresults_root, screen_dir, dir_prescreen, dir_gwr, dir_perm, dir_fig, dir_he)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

cat("10x multi-bandwidth CoSR screening 输出目录：\n")
cat(screen_dir, "\n\n")

# ------------------------------0.1 参数设置------------------------------

# run_mode:
# quick    = 先测试流程，速度快，但不作为正式结果
# standard = 正式筛选的第一版，运行时间会明显更久
run_mode <- "standard"

if (run_mode == "quick") {
  min_detect_frac <- 0.05
  top_var_n <- 800
  top_moran_n <- 30
  top_perm_n <- 5
  n_perm <- 20
} else {
  min_detect_frac <- 0.05
  top_var_n <- 2500
  top_moran_n <- 100
  top_perm_n <- 15
  n_perm <- 50
}

# fixed adaptive bandwidth values
# 10x mOB 约 1185 spots：
# 0.05 ≈ 59 个邻近 spot
# 0.10 ≈ 119 个邻近 spot
# 0.15 ≈ 178 个邻近 spot
# 0.20 ≈ 237 个邻近 spot
adapt_values <- c(0.05, 0.10, 0.15, 0.20)

# Moran's I 邻居数
k_neighbors <- 8

# 筛选与验证阈值
min_mean_localR2 <- 0.05
min_abs_moran_CoSRx <- 0.30
max_expr_CoSRx_R2 <- 0.70

# permutation 证据阈值
perm_p_cutoff <- 0.05

# 最终图中展示前几个代表基因
top_plot_n <- 6

cat("运行模式：", run_mode, "\n")
cat("top_var_n =", top_var_n, "\n")
cat("top_moran_n =", top_moran_n, "\n")
cat("top_perm_n =", top_perm_n, "\n")
cat("n_perm =", n_perm, "\n")
cat("adapt_values =", paste(adapt_values, collapse = ", "), "\n\n")

# ------------------------------1. 加载包------------------------------

pkgs <- c(
  "dplyr", "tibble", "ggplot2", "viridis",
  "sf", "sp", "spgwr", "spdep", "scales",
  "tidyr", "png", "jsonlite"
)

for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
  library(p, character.only = TRUE)
}

# ------------------------------2. 读取 10x processed data------------------------------

logcpm_file <- file.path(processed_dir, "filtered_logCPM_final.csv")
coords_file <- file.path(processed_dir, "filtered_coords_final.csv")

if (!file.exists(logcpm_file)) {
  stop("找不到 filtered_logCPM_final.csv，请先运行 01_10x_mOB_preprocessing.R：", logcpm_file)
}

if (!file.exists(coords_file)) {
  stop("找不到 filtered_coords_final.csv，请先运行 01_10x_mOB_preprocessing.R：", coords_file)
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

# 统一 barcode 大小写，避免大小写引起匹配失败
colnames(expr_df) <- tolower(colnames(expr_df))
coords_df$sample <- tolower(coords_df$sample)

cat("输入检查：\n")
cat("  logCPM matrix:", nrow(expr_df), "genes ×", ncol(expr_df), "spots\n")
cat("  coords:", nrow(coords_df), "spots\n")
cat("  expression 与 coords 是否完全对齐：",
    all(colnames(expr_df) == coords_df$sample), "\n\n")

if (!all(colnames(expr_df) == coords_df$sample)) {
  stop("expr_df 列名和 coords_df$sample 不一致，请重新运行 01 预处理。")
}

expr_mat <- as.matrix(expr_df)

# GWR 使用标准化后的 array 坐标，避免坐标单位影响 CoSR 数值
coords_df$x_model <- as.numeric(scale(coords_df$x))
coords_df$y_model <- as.numeric(scale(coords_df$y))

cat("CoSR/GWR 将使用标准化空间坐标：x_model, y_model。\n")
cat("输出图仍使用 array 坐标和 H&E pixel 坐标。\n\n")

# ------------------------------3. 构建空间邻接矩阵和工具函数------------------------------

coords_mat <- as.matrix(coords_df[, c("x", "y")])
nb <- knn2nb(knearneigh(coords_mat, k = k_neighbors))
lw <- nb2listw(nb, style = "W")

calc_moran_i_safe <- function(values, lw_obj) {
  out <- tryCatch(
    moran.test(values, lw_obj)$estimate[["Moran I statistic"]],
    error = function(e) NA_real_
  )
  return(as.numeric(out))
}

safe_cor <- function(a, b, method = "pearson") {
  out <- tryCatch(
    cor(a, b, use = "complete.obs", method = method),
    error = function(e) NA_real_
  )
  return(as.numeric(out))
}

safe_lm_r2 <- function(y, x) {
  out <- tryCatch({
    fit <- lm(y ~ x)
    summary(fit)$r.squared
  }, error = function(e) NA_real_)
  return(as.numeric(out))
}

scale01 <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2])) return(rep(NA_real_, length(x)))
  if (diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / diff(rng)
}

safe_gene_name <- function(gene) {
  gsub("[^A-Za-z0-9_\\-]", "_", gene)
}

# ------------------------------4. Step 1：表达 + spatial Moran 预筛选------------------------------

cat("\nStep 1: expression-level and spatial pre-screening...\n")

gene_basic_stats <- data.frame(
  gene = rownames(expr_mat),
  mean_expr = rowMeans(expr_mat, na.rm = TRUE),
  sd_expr = apply(expr_mat, 1, sd, na.rm = TRUE),
  detect_frac = rowMeans(expr_mat > 0, na.rm = TRUE),
  stringsAsFactors = FALSE
)

gene_basic_filtered <- gene_basic_stats %>%
  filter(detect_frac >= min_detect_frac) %>%
  arrange(desc(sd_expr))

gene_var_candidates <- gene_basic_filtered %>%
  slice_head(n = min(top_var_n, nrow(gene_basic_filtered)))

candidate_pre_moran_genes <- unique(gene_var_candidates$gene)

cat("  genes after expression filtering:", nrow(gene_basic_filtered), "\n")
cat("  genes for expression Moran pre-screen:", length(candidate_pre_moran_genes), "\n")

expr_moran_list <- lapply(seq_along(candidate_pre_moran_genes), function(i) {
  g <- candidate_pre_moran_genes[i]
  if (i %% 200 == 0) cat("  Moran pre-screen:", i, "/", length(candidate_pre_moran_genes), "\n")

  vals <- as.numeric(expr_mat[g, ])
  data.frame(
    gene = g,
    expr_moran_I = calc_moran_i_safe(vals, lw),
    cor_expr_x = safe_cor(vals, coords_df$x_model),
    cor_expr_y = safe_cor(vals, coords_df$y_model),
    stringsAsFactors = FALSE
  )
})

expr_moran_df <- bind_rows(expr_moran_list)

pre_screen_all <- gene_basic_stats %>%
  left_join(expr_moran_df, by = "gene") %>%
  mutate(
    pre_screen_score =
      0.45 * scale01(expr_moran_I) +
      0.35 * scale01(sd_expr) +
      0.20 * scale01(mean_expr)
  ) %>%
  arrange(desc(pre_screen_score))

write.csv(
  pre_screen_all,
  file.path(dir_prescreen, "pre_screen_all_genes_expression_spatial.csv"),
  row.names = FALSE
)

candidate_gwr_genes <- pre_screen_all %>%
  filter(!is.na(expr_moran_I)) %>%
  arrange(desc(expr_moran_I), desc(sd_expr)) %>%
  pull(gene) %>%
  head(top_moran_n)

candidate_gwr_table <- pre_screen_all %>%
  filter(gene %in% candidate_gwr_genes) %>%
  arrange(desc(expr_moran_I), desc(sd_expr))

write.csv(
  candidate_gwr_table,
  file.path(dir_prescreen, "candidate_genes_for_multi_bandwidth_GWR.csv"),
  row.names = FALSE
)

cat("✅ Step 1 done. Multi-bandwidth GWR candidate genes:", length(candidate_gwr_genes), "\n")

# ------------------------------5. Step 2：多 bandwidth GWR-CoSR screening------------------------------

cat("\nStep 2: multi-bandwidth GWR-CoSR screening...\n")

run_gwr_fixed_bw_one <- function(gene_name, adapt_value, expr_mat, coords_data, lw_obj) {

  cat("  GWR:", gene_name, "| adapt =", adapt_value, "\n")

  expr_vec <- as.numeric(expr_mat[gene_name, ])

  spatial_data <- data.frame(
    sample = coords_data$sample,
    gene = gene_name,
    expr = expr_vec,
    x_model = coords_data$x_model,
    y_model = coords_data$y_model,
    x = coords_data$x,
    y = coords_data$y,
    pixel_x_fullres = coords_data$pixel_x_fullres,
    pixel_y_fullres = coords_data$pixel_y_fullres
  )

  sp_df <- spatial_data %>%
    column_to_rownames("sample") %>%
    st_as_sf(coords = c("x_model", "y_model"), remove = FALSE) %>%
    as("Spatial")

  result <- tryCatch({

    gwr_model <- gwr(
      expr ~ x_model + y_model,
      data = sp_df,
      bandwidth = adapt_value,
      adapt = adapt_value,
      hatmatrix = TRUE
    )

    x_coef <- gwr_model$SDF@data$x_model
    y_coef <- gwr_model$SDF@data$y_model

    if ("localR2" %in% colnames(gwr_model$SDF@data)) {
      localR2 <- gwr_model$SDF@data$localR2
    } else {
      localR2 <- rep(NA_real_, length(x_coef))
    }

    full_df <- data.frame(
      sample = coords_data$sample,
      gene = gene_name,
      adapt_value = adapt_value,
      expr = expr_vec,
      x_coef = x_coef,
      y_coef = y_coef,
      localR2 = localR2,
      x = coords_data$x,
      y = coords_data$y,
      x_model = coords_data$x_model,
      y_model = coords_data$y_model,
      pixel_x_fullres = coords_data$pixel_x_fullres,
      pixel_y_fullres = coords_data$pixel_y_fullres
    )

    summary_df <- data.frame(
      gene = gene_name,
      adapt_value = adapt_value,
      n_spots = nrow(full_df),
      mean_expr = mean(expr_vec, na.rm = TRUE),
      sd_expr = sd(expr_vec, na.rm = TRUE),
      expr_moran_I = calc_moran_i_safe(expr_vec, lw_obj),

      mean_localR2 = mean(localR2, na.rm = TRUE),
      median_localR2 = median(localR2, na.rm = TRUE),

      sd_CoSRx = sd(x_coef, na.rm = TRUE),
      range_CoSRx = max(x_coef, na.rm = TRUE) - min(x_coef, na.rm = TRUE),
      iqr_CoSRx = IQR(x_coef, na.rm = TRUE),
      moran_CoSRx = calc_moran_i_safe(x_coef, lw_obj),

      sd_CoSRy = sd(y_coef, na.rm = TRUE),
      range_CoSRy = max(y_coef, na.rm = TRUE) - min(y_coef, na.rm = TRUE),
      iqr_CoSRy = IQR(y_coef, na.rm = TRUE),
      moran_CoSRy = calc_moran_i_safe(y_coef, lw_obj),

      cor_expr_CoSRx = safe_cor(expr_vec, x_coef, method = "pearson"),
      spearman_expr_CoSRx = safe_cor(expr_vec, x_coef, method = "spearman"),
      r2_CoSRx_explained_by_expr = safe_lm_r2(x_coef, expr_vec),

      status = "ok",
      stringsAsFactors = FALSE
    )

    list(full = full_df, summary = summary_df)

  }, error = function(e) {

    message("    GWR failed for ", gene_name, " adapt=", adapt_value, ": ", e$message)

    summary_df <- data.frame(
      gene = gene_name,
      adapt_value = adapt_value,
      n_spots = nrow(spatial_data),
      mean_expr = mean(expr_vec, na.rm = TRUE),
      sd_expr = sd(expr_vec, na.rm = TRUE),
      expr_moran_I = calc_moran_i_safe(expr_vec, lw_obj),
      mean_localR2 = NA_real_,
      median_localR2 = NA_real_,
      sd_CoSRx = NA_real_,
      range_CoSRx = NA_real_,
      iqr_CoSRx = NA_real_,
      moran_CoSRx = NA_real_,
      sd_CoSRy = NA_real_,
      range_CoSRy = NA_real_,
      iqr_CoSRy = NA_real_,
      moran_CoSRy = NA_real_,
      cor_expr_CoSRx = NA_real_,
      spearman_expr_CoSRx = NA_real_,
      r2_CoSRx_explained_by_expr = NA_real_,
      status = paste0("failed: ", e$message),
      stringsAsFactors = FALSE
    )

    list(full = NULL, summary = summary_df)
  })

  return(result)
}

gwr_results_list <- list()
counter <- 1

for (g in candidate_gwr_genes) {
  for (bw in adapt_values) {
    gwr_results_list[[counter]] <- run_gwr_fixed_bw_one(g, bw, expr_mat, coords_df, lw)
    counter <- counter + 1
  }
}

gwr_summary_by_bw <- bind_rows(lapply(gwr_results_list, `[[`, "summary"))
gwr_full_by_bw <- bind_rows(lapply(gwr_results_list, `[[`, "full"))

# 计算每个 gene-bw 的 multi-bandwidth screening score
gwr_summary_by_bw <- gwr_summary_by_bw %>%
  mutate(
    nonredundant_expr_CoSRx = !is.na(r2_CoSRx_explained_by_expr) & r2_CoSRx_explained_by_expr < max_expr_CoSRx_R2,
    spatial_structure_CoSRx = !is.na(moran_CoSRx) & abs(moran_CoSRx) >= min_abs_moran_CoSRx,
    fit_supported = !is.na(mean_localR2) & mean_localR2 >= min_mean_localR2,

    screen_supported_at_bw =
      status == "ok" &
      nonredundant_expr_CoSRx &
      spatial_structure_CoSRx &
      fit_supported,

    multi_bw_score =
      0.30 * scale01(mean_localR2) +
      0.25 * scale01(sd_CoSRx) +
      0.20 * scale01(iqr_CoSRx) +
      0.15 * scale01(abs(moran_CoSRx)) +
      0.10 * scale01(1 - r2_CoSRx_explained_by_expr)
  )

gene_screen_summary <- gwr_summary_by_bw %>%
  group_by(gene) %>%
  summarise(
    n_bw_tested = sum(status == "ok", na.rm = TRUE),
    n_screen_supported_bw = sum(screen_supported_at_bw, na.rm = TRUE),
    n_screen_supported_bw_ge_010 = sum(screen_supported_at_bw & adapt_value >= 0.10, na.rm = TRUE),

    max_screen_supported_adapt = if (any(screen_supported_at_bw, na.rm = TRUE)) {
      max(adapt_value[screen_supported_at_bw], na.rm = TRUE)
    } else {
      NA_real_
    },

    best_multi_bw_score = if (all(is.na(multi_bw_score))) NA_real_ else max(multi_bw_score, na.rm = TRUE),
    mean_multi_bw_score = mean(multi_bw_score, na.rm = TRUE),

    best_mean_localR2 = if (all(is.na(mean_localR2))) NA_real_ else max(mean_localR2, na.rm = TRUE),
    median_mean_localR2 = median(mean_localR2, na.rm = TRUE),

    best_moran_CoSRx = if (all(is.na(abs(moran_CoSRx)))) NA_real_ else max(abs(moran_CoSRx), na.rm = TRUE),
    median_moran_CoSRx = median(abs(moran_CoSRx), na.rm = TRUE),

    median_r2_CoSRx_explained_by_expr = median(r2_CoSRx_explained_by_expr, na.rm = TRUE),
    max_r2_CoSRx_explained_by_expr = if (all(is.na(r2_CoSRx_explained_by_expr))) NA_real_ else max(r2_CoSRx_explained_by_expr, na.rm = TRUE),

    .groups = "drop"
  ) %>%
  mutate(
    preliminary_scale_class = case_when(
      n_screen_supported_bw_ge_010 >= 2 ~ "scale_aware_screen_candidate",
      n_screen_supported_bw >= 1 ~ "fine_scale_or_scale_sensitive_screen_candidate",
      TRUE ~ "not_supported_in_screen"
    )
  ) %>%
  arrange(
    desc(preliminary_scale_class == "scale_aware_screen_candidate"),
    desc(preliminary_scale_class == "fine_scale_or_scale_sensitive_screen_candidate"),
    desc(n_screen_supported_bw_ge_010),
    desc(n_screen_supported_bw),
    desc(mean_multi_bw_score)
  )

write.csv(
  gwr_summary_by_bw,
  file.path(dir_gwr, "multi_bandwidth_gwr_summary_by_gene_bw.csv"),
  row.names = FALSE
)

write.csv(
  gwr_full_by_bw,
  file.path(dir_gwr, "multi_bandwidth_gwr_full_by_gene_bw.csv"),
  row.names = FALSE
)

write.csv(
  gene_screen_summary,
  file.path(dir_gwr, "multi_bandwidth_gene_screen_summary.csv"),
  row.names = FALSE
)

cat("✅ Step 2 done. Multi-bandwidth GWR finished.\n")
cat("Top screen candidates:\n")
print(head(gene_screen_summary, 20))

# ------------------------------6. Step 3：对 top genes 做 permutation validation------------------------------

cat("\nStep 3: permutation validation for top multi-bandwidth candidates...\n")

top_perm_genes <- gene_screen_summary %>%
  filter(preliminary_scale_class != "not_supported_in_screen") %>%
  arrange(
    desc(preliminary_scale_class == "scale_aware_screen_candidate"),
    desc(n_screen_supported_bw_ge_010),
    desc(n_screen_supported_bw),
    desc(mean_multi_bw_score)
  ) %>%
  pull(gene) %>%
  head(top_perm_n)

if (length(top_perm_genes) == 0) {
  top_perm_genes <- gene_screen_summary %>%
    arrange(desc(mean_multi_bw_score)) %>%
    pull(gene) %>%
    head(top_perm_n)
}

write.csv(
  data.frame(gene = top_perm_genes),
  file.path(dir_perm, "genes_selected_for_permutation_validation.csv"),
  row.names = FALSE
)

cat("进入 permutation validation 的基因：\n")
print(top_perm_genes)

run_permutation_one_gene_bw <- function(gene_name, adapt_value, expr_mat, coords_data, lw_obj, n_perm = 50, seed_base = 123) {

  cat("  Permutation:", gene_name, "| adapt =", adapt_value, "\n")

  expr_vec <- as.numeric(expr_mat[gene_name, ])

  real_df <- data.frame(
    sample = coords_data$sample,
    gene = gene_name,
    expr = expr_vec,
    x_model = coords_data$x_model,
    y_model = coords_data$y_model,
    x = coords_data$x,
    y = coords_data$y,
    pixel_x_fullres = coords_data$pixel_x_fullres,
    pixel_y_fullres = coords_data$pixel_y_fullres
  )

  sp_real <- real_df %>%
    column_to_rownames("sample") %>%
    st_as_sf(coords = c("x_model", "y_model"), remove = FALSE) %>%
    as("Spatial")

  gwr_real <- tryCatch({
    gwr(
      expr ~ x_model + y_model,
      data = sp_real,
      bandwidth = adapt_value,
      adapt = adapt_value,
      hatmatrix = TRUE
    )
  }, error = function(e) NULL)

  if (is.null(gwr_real)) {
    return(NULL)
  }

  x_coef <- gwr_real$SDF@data$x_model

  if ("localR2" %in% colnames(gwr_real$SDF@data)) {
    localR2 <- gwr_real$SDF@data$localR2
  } else {
    localR2 <- rep(NA_real_, length(x_coef))
  }

  observed_stats <- data.frame(
    gene = gene_name,
    adapt_value = adapt_value,
    statistic_type = "observed",
    perm_id = 0,
    sd_CoSRx = sd(x_coef, na.rm = TRUE),
    range_CoSRx = max(x_coef, na.rm = TRUE) - min(x_coef, na.rm = TRUE),
    iqr_CoSRx = IQR(x_coef, na.rm = TRUE),
    moran_CoSRx = calc_moran_i_safe(x_coef, lw_obj),
    mean_localR2 = mean(localR2, na.rm = TRUE)
  )

  gene_row_index <- match(gene_name, rownames(expr_mat))
  if (is.na(gene_row_index)) gene_row_index <- 1

  set.seed(seed_base + gene_row_index %% 10000 + as.integer(adapt_value * 1000))

  perm_stats_list <- list()

  for (i in seq_len(n_perm)) {

    perm_df <- real_df %>%
      mutate(expr_perm = sample(expr))

    sp_perm <- perm_df %>%
      select(sample, expr_perm, x_model, y_model) %>%
      column_to_rownames("sample") %>%
      st_as_sf(coords = c("x_model", "y_model"), remove = FALSE) %>%
      as("Spatial")

    gwr_perm <- tryCatch({
      gwr(
        expr_perm ~ x_model + y_model,
        data = sp_perm,
        bandwidth = adapt_value,
        adapt = adapt_value,
        hatmatrix = FALSE
      )
    }, error = function(e) NULL)

    if (is.null(gwr_perm)) next

    x_coef_perm <- gwr_perm$SDF@data$x_model

    perm_stats_list[[length(perm_stats_list) + 1]] <- data.frame(
      gene = gene_name,
      adapt_value = adapt_value,
      statistic_type = "permuted",
      perm_id = i,
      sd_CoSRx = sd(x_coef_perm, na.rm = TRUE),
      range_CoSRx = max(x_coef_perm, na.rm = TRUE) - min(x_coef_perm, na.rm = TRUE),
      iqr_CoSRx = IQR(x_coef_perm, na.rm = TRUE),
      moran_CoSRx = calc_moran_i_safe(x_coef_perm, lw_obj),
      mean_localR2 = NA_real_
    )
  }

  perm_stats <- bind_rows(perm_stats_list)

  if (nrow(perm_stats) == 0) {
    return(NULL)
  }

  p_sd <- (sum(perm_stats$sd_CoSRx >= observed_stats$sd_CoSRx, na.rm = TRUE) + 1) / (nrow(perm_stats) + 1)
  p_iqr <- (sum(perm_stats$iqr_CoSRx >= observed_stats$iqr_CoSRx, na.rm = TRUE) + 1) / (nrow(perm_stats) + 1)
  p_range <- (sum(perm_stats$range_CoSRx >= observed_stats$range_CoSRx, na.rm = TRUE) + 1) / (nrow(perm_stats) + 1)
  p_moran <- (sum(perm_stats$moran_CoSRx >= observed_stats$moran_CoSRx, na.rm = TRUE) + 1) / (nrow(perm_stats) + 1)

  perm_mean_sd <- mean(perm_stats$sd_CoSRx, na.rm = TRUE)
  perm_mean_iqr <- mean(perm_stats$iqr_CoSRx, na.rm = TRUE)
  perm_mean_moran <- mean(perm_stats$moran_CoSRx, na.rm = TRUE)

  validation_summary <- data.frame(
    gene = gene_name,
    adapt_value = adapt_value,
    n_perm = nrow(perm_stats),

    observed_sd_CoSRx = observed_stats$sd_CoSRx,
    perm_mean_sd_CoSRx = perm_mean_sd,
    p_empirical_sd = p_sd,

    observed_range_CoSRx = observed_stats$range_CoSRx,
    perm_mean_range_CoSRx = mean(perm_stats$range_CoSRx, na.rm = TRUE),
    p_empirical_range = p_range,

    observed_iqr_CoSRx = observed_stats$iqr_CoSRx,
    perm_mean_iqr_CoSRx = perm_mean_iqr,
    p_empirical_iqr = p_iqr,

    observed_moran_CoSRx = observed_stats$moran_CoSRx,
    perm_mean_moran_CoSRx = perm_mean_moran,
    moran_delta_vs_perm = observed_stats$moran_CoSRx - perm_mean_moran,
    p_empirical_moran = p_moran,

    mean_localR2 = observed_stats$mean_localR2,

    sd_ratio_vs_perm = observed_stats$sd_CoSRx / perm_mean_sd,
    iqr_ratio_vs_perm = observed_stats$iqr_CoSRx / perm_mean_iqr,

    cor_expr_CoSRx = safe_cor(expr_vec, x_coef, method = "pearson"),
    spearman_expr_CoSRx = safe_cor(expr_vec, x_coef, method = "spearman"),
    r2_CoSRx_explained_by_expr = safe_lm_r2(x_coef, expr_vec),

    stringsAsFactors = FALSE
  )

  all_stats <- bind_rows(observed_stats, perm_stats)

  safe_g <- safe_gene_name(gene_name)
  safe_bw <- gsub("\\.", "p", as.character(adapt_value))

  write.csv(
    all_stats,
    file.path(dir_perm, paste0("permutation_all_stats_", safe_g, "_adapt_", safe_bw, ".csv")),
    row.names = FALSE
  )

  write.csv(
    validation_summary,
    file.path(dir_perm, paste0("permutation_summary_", safe_g, "_adapt_", safe_bw, ".csv")),
    row.names = FALSE
  )

  return(validation_summary)
}

perm_summary_list <- list()
counter <- 1

for (g in top_perm_genes) {
  for (bw in adapt_values) {
    perm_summary_list[[counter]] <- run_permutation_one_gene_bw(
      gene_name = g,
      adapt_value = bw,
      expr_mat = expr_mat,
      coords_data = coords_df,
      lw_obj = lw,
      n_perm = n_perm,
      seed_base = 123
    )
    counter <- counter + 1
  }
}

perm_summary_by_bw <- bind_rows(perm_summary_list)

write.csv(
  perm_summary_by_bw,
  file.path(dir_perm, "permutation_validation_summary_by_gene_bw.csv"),
  row.names = FALSE
)

# ------------------------------7. Step 4：综合 multi-bandwidth screening 和 permutation validation------------------------------

cat("\nStep 4: final scale-aware CoSR recommendation...\n")

validated_by_bw <- perm_summary_by_bw %>%
  mutate(
    amplitude_pass =
      !is.na(p_empirical_sd) &
      !is.na(p_empirical_iqr) &
      p_empirical_sd < perm_p_cutoff &
      p_empirical_iqr < perm_p_cutoff,

    spatial_structure_pass =
      !is.na(observed_moran_CoSRx) &
      abs(observed_moran_CoSRx) >= min_abs_moran_CoSRx &
      !is.na(moran_delta_vs_perm) &
      moran_delta_vs_perm > 0,

    fit_pass =
      !is.na(mean_localR2) &
      mean_localR2 >= min_mean_localR2,

    nonredundant_pass =
      !is.na(r2_CoSRx_explained_by_expr) &
      r2_CoSRx_explained_by_expr < max_expr_CoSRx_R2,

    # 注意：这里不要求 p_empirical_moran < 0.05
    # 原因：GWR coefficient surface 本身会空间平滑，permutation CoSRx 也可能有较高 Moran's I。
    # 因此 Moran's I 用 observed structure + delta over permutation 判断，而不是一票否决。
    validated_at_bw =
      amplitude_pass &
      spatial_structure_pass &
      fit_pass &
      nonredundant_pass
  )

write.csv(
  validated_by_bw,
  file.path(dir_perm, "validated_by_gene_bw_with_evidence_flags.csv"),
  row.names = FALSE
)

validated_gene_summary_core <- validated_by_bw %>%
  group_by(gene) %>%
  summarise(
    n_bw_validated = sum(validated_at_bw, na.rm = TRUE),
    n_bw_validated_ge_010 = sum(validated_at_bw & adapt_value >= 0.10, na.rm = TRUE),
    max_validated_adapt = if (any(validated_at_bw, na.rm = TRUE)) {
      max(adapt_value[validated_at_bw], na.rm = TRUE)
    } else {
      NA_real_
    },
    
    n_bw_amplitude_pass = sum(amplitude_pass, na.rm = TRUE),
    n_bw_spatial_structure_pass = sum(spatial_structure_pass, na.rm = TRUE),
    n_bw_fit_pass = sum(fit_pass, na.rm = TRUE),
    n_bw_nonredundant_pass = sum(nonredundant_pass, na.rm = TRUE),
    
    best_mean_localR2 = if (all(is.na(mean_localR2))) {
      NA_real_
    } else {
      max(mean_localR2, na.rm = TRUE)
    },
    
    best_observed_moran_CoSRx = if (all(is.na(abs(observed_moran_CoSRx)))) {
      NA_real_
    } else {
      max(abs(observed_moran_CoSRx), na.rm = TRUE)
    },
    
    best_sd_ratio_vs_perm = if (all(is.na(sd_ratio_vs_perm))) {
      NA_real_
    } else {
      max(sd_ratio_vs_perm, na.rm = TRUE)
    },
    
    best_iqr_ratio_vs_perm = if (all(is.na(iqr_ratio_vs_perm))) {
      NA_real_
    } else {
      max(iqr_ratio_vs_perm, na.rm = TRUE)
    },
    
    median_r2_CoSRx_explained_by_expr = if (all(is.na(r2_CoSRx_explained_by_expr))) {
      NA_real_
    } else {
      median(r2_CoSRx_explained_by_expr, na.rm = TRUE)
    },
    
    max_r2_CoSRx_explained_by_expr = if (all(is.na(r2_CoSRx_explained_by_expr))) {
      NA_real_
    } else {
      max(r2_CoSRx_explained_by_expr, na.rm = TRUE)
    },
    
    min_p_sd = if (all(is.na(p_empirical_sd))) {
      NA_real_
    } else {
      min(p_empirical_sd, na.rm = TRUE)
    },
    
    min_p_iqr = if (all(is.na(p_empirical_iqr))) {
      NA_real_
    } else {
      min(p_empirical_iqr, na.rm = TRUE)
    },
    
    min_p_moran = if (all(is.na(p_empirical_moran))) {
      NA_real_
    } else {
      min(p_empirical_moran, na.rm = TRUE)
    },
    
    .groups = "drop"
  ) %>%
  mutate(
    final_CoSR_class = case_when(
      n_bw_validated_ge_010 >= 2 ~ "scale_robust_CoSR_positive",
      n_bw_validated >= 2 ~ "multi_bw_fine_scale_CoSR_positive",
      n_bw_validated >= 1 ~ "fine_scale_or_scale_sensitive_CoSR_positive",
      n_bw_amplitude_pass >= 2 & n_bw_nonredundant_pass >= 2 ~ "amplitude_supported_nonredundant_candidate",
      TRUE ~ "not_supported_after_permutation"
    )
  )

# 关键修复：
# gene_screen_summary 里如果有和 validated_gene_summary_core 同名的列，
# 先删掉，避免 left_join 后自动生成 .x / .y 后缀。
gene_screen_summary_for_join <- gene_screen_summary %>%
  select(
    gene,
    any_of(setdiff(colnames(gene_screen_summary), colnames(validated_gene_summary_core)))
  )

validated_gene_summary <- validated_gene_summary_core %>%
  left_join(gene_screen_summary_for_join, by = "gene")

# 如果 mean_multi_bw_score 不存在，补一列，避免 arrange 报错
if (!"mean_multi_bw_score" %in% colnames(validated_gene_summary)) {
  validated_gene_summary$mean_multi_bw_score <- NA_real_
}

validated_gene_summary <- validated_gene_summary %>%
  arrange(
    desc(final_CoSR_class == "scale_robust_CoSR_positive"),
    desc(final_CoSR_class == "multi_bw_fine_scale_CoSR_positive"),
    desc(final_CoSR_class == "fine_scale_or_scale_sensitive_CoSR_positive"),
    desc(final_CoSR_class == "amplitude_supported_nonredundant_candidate"),
    desc(n_bw_validated_ge_010),
    desc(n_bw_validated),
    desc(mean_multi_bw_score)
  )

write.csv(
  validated_gene_summary,
  file.path(screen_dir, "final_scale_aware_CoSR_recommendation.csv"),
  row.names = FALSE
)

cat("最终 CoSR 推荐结果：\n")

print_cols <- c(
  "gene",
  "final_CoSR_class",
  "n_bw_validated",
  "n_bw_validated_ge_010",
  "max_validated_adapt",
  "best_mean_localR2",
  "best_observed_moran_CoSRx",
  "best_sd_ratio_vs_perm",
  "best_iqr_ratio_vs_perm",
  "median_r2_CoSRx_explained_by_expr"
)

print(validated_gene_summary[, print_cols])

# ------------------------------8. Step 5：输出 summary figures------------------------------

cat("\nStep 5: plotting summary figures...\n")

p_screen_tile <- ggplot(
  gwr_summary_by_bw,
  aes(x = factor(adapt_value), y = gene, fill = screen_supported_at_bw)
) +
  geom_tile(color = "white", linewidth = 0.25) +
  labs(
    title = "Multi-bandwidth CoSR screening support",
    x = "Adaptive bandwidth",
    y = "Gene",
    fill = "Supported"
  ) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 5)
  )

ggsave(
  file.path(dir_fig, "multi_bandwidth_screen_support_tilemap.png"),
  p_screen_tile,
  width = 7,
  height = 9,
  dpi = 300,
  bg = "white"
)

p_valid_tile <- ggplot(
  validated_by_bw,
  aes(x = factor(adapt_value), y = gene, fill = validated_at_bw)
) +
  geom_tile(color = "white", linewidth = 0.3) +
  labs(
    title = "Permutation-validated CoSR support across bandwidths",
    x = "Adaptive bandwidth",
    y = "Gene",
    fill = "Validated"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  file.path(dir_fig, "permutation_validated_support_tilemap.png"),
  p_valid_tile,
  width = 7,
  height = 5,
  dpi = 300,
  bg = "white"
)

p_localR2 <- ggplot(
  validated_by_bw,
  aes(x = adapt_value, y = mean_localR2, group = gene, color = gene)
) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  geom_hline(yintercept = min_mean_localR2, linetype = "dashed") +
  labs(
    title = "Mean local R² across bandwidths",
    x = "Adaptive bandwidth",
    y = "Mean local R²"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  file.path(dir_fig, "validated_candidates_mean_localR2.png"),
  p_localR2,
  width = 7,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

p_nonred <- ggplot(
  validated_by_bw,
  aes(x = adapt_value, y = r2_CoSRx_explained_by_expr, group = gene, color = gene)
) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  geom_hline(yintercept = max_expr_CoSRx_R2, linetype = "dashed") +
  labs(
    title = "Expression-CoSRx non-redundancy across bandwidths",
    x = "Adaptive bandwidth",
    y = "R² of CoSRx explained by expression"
  ) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(
  file.path(dir_fig, "validated_candidates_expression_CoSRx_R2.png"),
  p_nonred,
  width = 7,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

# ------------------------------9. Step 6：代表基因 expression map / CoSRx map / H&E overlay------------------------------

cat("\nStep 6: plotting top candidate maps and H&E overlays...\n")

# 选择用于画图的 top genes
top_plot_genes <- validated_gene_summary %>%
  arrange(
    desc(final_CoSR_class == "scale_robust_CoSR_positive"),
    desc(final_CoSR_class == "multi_bw_fine_scale_CoSR_positive"),
    desc(final_CoSR_class == "fine_scale_or_scale_sensitive_CoSR_positive"),
    desc(final_CoSR_class == "amplitude_supported_nonredundant_candidate"),
    desc(n_bw_validated_ge_010),
    desc(n_bw_validated),
    desc(mean_multi_bw_score)
  ) %>%
  pull(gene) %>%
  unique() %>%
  head(top_plot_n)

write.csv(
  data.frame(gene = top_plot_genes),
  file.path(dir_fig, "genes_plotted_top_candidates.csv"),
  row.names = FALSE
)

# 为每个基因选择代表 bandwidth：
# 优先用该基因 validated_at_bw 中最大的 adapt；
# 如果没有 validated_at_bw，则用 multi_bw_score 最大的 adapt。
choose_representative_bw <- function(gene_name) {

  v <- validated_by_bw %>%
    filter(gene == gene_name, validated_at_bw)

  if (nrow(v) > 0) {
    return(max(v$adapt_value, na.rm = TRUE))
  }

  s <- gwr_summary_by_bw %>%
    filter(gene == gene_name) %>%
    arrange(desc(multi_bw_score))

  if (nrow(s) > 0) {
    return(s$adapt_value[1])
  }

  return(adapt_values[1])
}

# 读取 H&E lowres image
lowres_img_file <- file.path(spatial_dir, "tissue_lowres_image.png")
scalefactors_file <- file.path(spatial_dir, "scalefactors_json.json")

has_he <- file.exists(lowres_img_file) && file.exists(scalefactors_file)

if (has_he) {
  he_img <- png::readPNG(lowres_img_file)
  img_h <- dim(he_img)[1]
  img_w <- dim(he_img)[2]
  scalefactors <- jsonlite::fromJSON(scalefactors_file)
  lowres_scale <- scalefactors$tissue_lowres_scalef
  if (is.null(lowres_scale)) has_he <- FALSE
}

plot_gene_maps <- function(gene_name, bw_value) {

  plot_df <- gwr_full_by_bw %>%
    filter(gene == gene_name, adapt_value == bw_value)

  if (nrow(plot_df) == 0) return(NULL)

  safe_g <- safe_gene_name(gene_name)
  safe_bw <- gsub("\\.", "p", as.character(bw_value))

  # array coordinate expression map
  p_expr_array <- ggplot(plot_df, aes(x = x, y = y, color = expr)) +
    geom_point(size = 1.15, alpha = 0.85) +
    coord_fixed() +
    scale_y_reverse() +
    scale_color_viridis(option = "viridis", name = "logCPM") +
    labs(
      title = paste0(gene_name, " expression map"),
      subtitle = paste0("adapt = ", bw_value),
      x = "Array column / Spatial Coordinate X",
      y = "Array row / Spatial Coordinate Y"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )

  p_cosr_array <- ggplot(plot_df, aes(x = x, y = y, color = x_coef)) +
    geom_point(size = 1.15, alpha = 0.85) +
    coord_fixed() +
    scale_y_reverse() +
    scale_color_viridis(option = "plasma", name = expression(CoSR[x])) +
    labs(
      title = paste0(gene_name, " CoSRx map"),
      subtitle = paste0("fixed adaptive bandwidth = ", bw_value),
      x = "Array column / Spatial Coordinate X",
      y = "Array row / Spatial Coordinate Y"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )

  ggsave(
    file.path(dir_fig, paste0("expr_", safe_g, "_adapt_", safe_bw, "_array.png")),
    p_expr_array,
    width = 6,
    height = 5.5,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(dir_fig, paste0("CoSRx_", safe_g, "_adapt_", safe_bw, "_array.png")),
    p_cosr_array,
    width = 6,
    height = 5.5,
    dpi = 300,
    bg = "white"
  )

  # expression vs CoSRx scatter
  p_scatter <- ggplot(plot_df, aes(x = expr, y = x_coef)) +
    geom_point(size = 1.3, alpha = 0.55) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.55) +
    labs(
      title = paste0(gene_name, ": expression vs CoSRx"),
      subtitle = paste0(
        "adapt = ", bw_value,
        "; Pearson r = ", signif(safe_cor(plot_df$expr, plot_df$x_coef), 3),
        "; R² = ", signif(safe_lm_r2(plot_df$x_coef, plot_df$expr), 3)
      ),
      x = "Expression (logCPM)",
      y = expression(CoSR[x])
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )

  ggsave(
    file.path(dir_fig, paste0("expr_vs_CoSRx_", safe_g, "_adapt_", safe_bw, ".png")),
    p_scatter,
    width = 5.5,
    height = 4.2,
    dpi = 300,
    bg = "white"
  )

  # H&E overlay
  if (has_he) {

    he_df <- plot_df %>%
      mutate(
        pixel_x_lowres = pixel_x_fullres * lowres_scale,
        pixel_y_lowres = pixel_y_fullres * lowres_scale,
        plot_x = pixel_x_lowres,
        plot_y = img_h - pixel_y_lowres
      )

    p_expr_he <- ggplot() +
      annotation_raster(
        he_img,
        xmin = 0,
        xmax = img_w,
        ymin = 0,
        ymax = img_h
      ) +
      geom_point(
        data = he_df,
        aes(x = plot_x, y = plot_y, color = expr),
        size = 1.05,
        alpha = 0.88
      ) +
      coord_fixed(xlim = c(0, img_w), ylim = c(0, img_h), expand = FALSE) +
      scale_color_viridis(option = "viridis", name = "logCPM") +
      labs(
        title = paste0(gene_name, " expression over H&E"),
        subtitle = paste0("adapt = ", bw_value)
      ) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "right"
      )

    p_cosr_he <- ggplot() +
      annotation_raster(
        he_img,
        xmin = 0,
        xmax = img_w,
        ymin = img_h,
        ymax = 0
      ) +
      geom_point(
        data = he_df,
        aes(x = plot_x, y = plot_y, color = x_coef),
        size = 1.05,
        alpha = 0.88
      ) +
      coord_fixed(xlim = c(0, img_w), ylim = c(img_h, 0), expand = FALSE) +
      scale_color_viridis(option = "plasma", name = expression(CoSR[x])) +
      labs(
        title = paste0(gene_name, " CoSRx over H&E"),
        subtitle = paste0("fixed adaptive bandwidth = ", bw_value)
      ) +
      theme_void(base_size = 11, base_family = "Arial") +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "right"
      )

    ggsave(
      file.path(dir_he, paste0("HE_expr_", safe_g, "_adapt_", safe_bw, ".png")),
      p_expr_he,
      width = 6.5,
      height = 6,
      dpi = 300,
      bg = "white"
    )

    ggsave(
      file.path(dir_he, paste0("HE_CoSRx_", safe_g, "_adapt_", safe_bw, ".png")),
      p_cosr_he,
      width = 6.5,
      height = 6,
      dpi = 300,
      bg = "white"
    )
  }

  return(TRUE)
}

rep_bw_df <- data.frame(
  gene = top_plot_genes,
  representative_adapt = sapply(top_plot_genes, choose_representative_bw),
  stringsAsFactors = FALSE
)

write.csv(
  rep_bw_df,
  file.path(dir_fig, "representative_bandwidth_for_top_plots.csv"),
  row.names = FALSE
)

for (i in seq_len(nrow(rep_bw_df))) {
  plot_gene_maps(rep_bw_df$gene[i], rep_bw_df$representative_adapt[i])
}

# ------------------------------10. 完成提示------------------------------

cat("\n🎉 10x multi-bandwidth CoSR screening completed!\n")
cat("输出目录：\n")
cat(screen_dir, "\n\n")

cat("最重要的结果表：\n")
cat(file.path(screen_dir, "final_scale_aware_CoSR_recommendation.csv"), "\n")
cat(file.path(dir_perm, "validated_by_gene_bw_with_evidence_flags.csv"), "\n")
cat(file.path(dir_gwr, "multi_bandwidth_gene_screen_summary.csv"), "\n\n")

cat("建议优先查看图：\n")
cat(file.path(dir_fig, "permutation_validated_support_tilemap.png"), "\n")
cat(file.path(dir_fig, "validated_candidates_expression_CoSRx_R2.png"), "\n")
cat(file.path(dir_he), "\n")

