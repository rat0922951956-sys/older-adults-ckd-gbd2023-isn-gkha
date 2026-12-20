# ==============================================================================
# 00_setup_and_utils.R
# 通用环境配置、Segi–Doll / GBD 标化权重、APC、MIR/MPR 及期刊级绘图主题
# 适配：方案一（老年CKD）、方案二（老年肾癌）、方案三（CKM肾功能受损全口径）
# ==============================================================================

#' 检查并加载所需 CRAN 包
load_required_packages <- function(pkgs = c(
  "dplyr", "tidyr", "readr", "purrr", "ggplot2", "tibble", "stringr",
  "data.table", "mgcv", "forecast", "broom",
  "patchwork", "scales", "viridis", "ggrepel", "sf", "rnaturalearth"
)) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    warning(
      "以下 R 包尚未安装，部分功能可能受限，请先运行 install.packages(c(",
      paste0('"', missing_pkgs, '"', collapse = ", "),
      "))：\n  ", paste(missing_pkgs, collapse = ", ")
    )
  }
  loaded <- pkgs[vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  invisible(lapply(loaded, function(p) {
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }))
}

# ------------------------------------------------------------------------------
# 标准人口权重表
# ------------------------------------------------------------------------------

#' 获取 1966 Segi–Doll 世界标准人口权重（适用于肿瘤/GLOBOCAN 65+ 截断标化）
#' 对应 65-69, 70-74, 75-79, 80-84, 85+ 权重之和 = 7000（占比 7%）
get_segi_doll_weights_65plus <- function() {
  tibble::tibble(
    age_group = c("65-69", "70-74", "75-79", "80-84", "85+"),
    std_weight = c(3000, 2000, 1000, 500, 500)
  )
}

#' 获取 GBD 标准人口权重（占位与参考表，可按实际 GBD 2023 人口权重表更新）
#' 注：GBD 2023 官方年龄标化率 (ASR) 可直接从 VizHub 下载；
#' 若需自行计算 65+ 截断 ASR，推荐使用统一标准人口权重做加权平均。
get_gbd_std_weights_65plus <- function() {
  tibble::tibble(
    age_group = c("65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95+"),
    std_weight = c(0.0396, 0.0321, 0.0242, 0.0155, 0.0080, 0.0029, 0.0007)
  )
}

#' 计算 65+ 截断年龄标化率 (Truncated ASR, per 100,000)
#'
#' @param df 数据框，需包含分组列、age_group、crude_rate（或 cases 与 population）
#' @param group_cols 分组列名字符向量，如 c("location", "sex", "year", "cause")
#' @param weights_df 标准人口权重表（含 age_group 和 std_weight）
#' @param rate_col 粗率列名（每 10 万人口），若为 NULL 则自动用 cases_col / pop_col * 1e5
#' @param cases_col 例数列名
#' @param pop_col 人口列名
#' @return 返回含分组列、total_cases、total_pop、crude_rate_65plus、asr_65plus 的 tibble
calc_truncated_asr <- function(df,
                               group_cols,
                               weights_df = get_segi_doll_weights_65plus(),
                               rate_col = "crude_rate",
                               cases_col = "cases",
                               pop_col = "population") {
  work_df <- df
  if (is.null(rate_col) || !(rate_col %in% names(work_df))) {
    stopifnot(cases_col %in% names(work_df), pop_col %in% names(work_df))
    work_df <- work_df |>
      dplyr::mutate(.rate = (.data[[cases_col]] / .data[[pop_col]]) * 1e5)
  } else {
    work_df <- work_df |>
      dplyr::mutate(.rate = .data[[rate_col]])
  }

  joined <- work_df |>
    dplyr::inner_join(weights_df, by = "age_group")

  if (nrow(joined) == 0) {
    stop("calc_truncated_asr: age_group 与标准人口权重表不匹配，请检查标签格式（如 '65-69' vs '65-69 years'）。")
  }

  has_cases <- cases_col %in% names(joined)
  has_pop   <- pop_col %in% names(joined)

  joined |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarise(
      total_cases = if (has_cases) sum(.data[[cases_col]], na.rm = TRUE) else NA_real_,
      total_pop   = if (has_pop)   sum(.data[[pop_col]], na.rm = TRUE)   else NA_real_,
      asr_65plus  = sum(.rate * std_weight, na.rm = TRUE) / sum(std_weight[!is.na(.rate)]),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      crude_rate_65plus = ifelse(!is.na(total_cases) & !is.na(total_pop) & total_pop > 0,
                                 (total_cases / total_pop) * 1e5, NA_real_)
    )
}

# ------------------------------------------------------------------------------
# 衍生流行病学指标与时间趋势 (APC)
# ------------------------------------------------------------------------------

#' 计算衍生效率/公平性比率：MIR (ASMR/ASIR) 或 MPR (ASMR/ASPR) 及 YLD 占比
#'
#' @param df 数据框
#' @param num_col 分子列名（通常为 ASMR 或 YLDs）
#' @param den_col 分母列名（肿瘤用 ASIR，CKD 用 ASPR 或 DALYs）
#' @param out_col 输出列名（如 "MIR", "MPR", "YLD_ratio"）
calc_ratio_indicator <- function(df, num_col = "asmr", den_col = "asir", out_col = "MIR") {
  stopifnot(num_col %in% names(df), den_col %in% names(df))
  df |>
    dplyr::mutate(
      !!out_col := dplyr::if_else(.data[[den_col]] > 0,
                                  .data[[num_col]] / .data[[den_col]],
                                  NA_real_)
    )
}

#' 单段对数线性模型计算年度变化百分比 (APC) 及 95% CI
#' 复刻范文：ln(Rate) = alpha + beta * year; APC = (exp(beta) - 1) * 100
#'
#' @param df 含 year 与率值列的数据框
#' @param group_cols 分组列名向量
#' @param year_col 年份列名
#' @param value_col 率值列名（需 > 0）
#' @return 含 APC、APC_lower、APC_upper、p_value、trend_label 的数据框
calc_apc_loglinear <- function(df, group_cols, year_col = "year", value_col = "asr") {
  df |>
    dplyr::filter(!is.na(.data[[value_col]]), .data[[value_col]] > 0) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::group_modify(~ {
      if (nrow(.x) < 3) {
        return(tibble::tibble(
          APC = NA_real_, APC_lower = NA_real_, APC_upper = NA_real_,
          p_value = NA_real_, trend_label = "Insufficient data"
        ))
      }
      fit <- stats::lm(stats::as.formula(paste0("log(", value_col, ") ~ ", year_col)), data = .x)
      sm  <- broom::tidy(fit, conf.int = TRUE)
      row <- sm[sm$term == year_col, , drop = FALSE]
      apc       <- (exp(row$estimate) - 1) * 100
      apc_low   <- (exp(row$conf.low) - 1) * 100
      apc_high  <- (exp(row$conf.high) - 1) * 100
      trend_lbl <- dplyr::case_when(
        apc_low > 0  ~ "Increasing",
        apc_high < 0 ~ "Decreasing",
        TRUE         ~ "Stable"
      )
      tibble::tibble(
        APC = apc,
        APC_lower = apc_low,
        APC_upper = apc_high,
        p_value = row$p.value,
        trend_label = trend_lbl
      )
    }) |>
    dplyr::ungroup()
}

# ------------------------------------------------------------------------------
# Spearman 相关性 + LOESS 散点拟合图（复刻范文 Fig 4C）
# ------------------------------------------------------------------------------

#' 绘制 HDI / UHC / 医疗资源指标 与 疾病负担指标 的 Spearman + LOESS 拟合图
#'
#' @param df 数据框（每行一个国家/地区）
#' @param x_col 横坐标列名（如 "hdi" 或 "nephrologist_density"）
#' @param y_col 纵坐标列名（如 "mir", "mpr", "asir", "asmr"）
#' @param color_col 可选着色分类列（如 "hdi_group" 或 "who_region"）
#' @param x_lab X 轴标签
#' @param y_lab Y 轴标签
#' @param title 图标题
plot_hdi_loess <- function(df,
                           x_col = "hdi",
                           y_col = "mir",
                           color_col = NULL,
                           x_lab = "Human Development Index (HDI)",
                           y_lab = "Mortality-to-Incidence Ratio (MIR)",
                           title = NULL) {
  plot_df <- df |>
    dplyr::filter(!is.na(.data[[x_col]]), !is.na(.data[[y_col]]))

  cor_res <- stats::cor.test(plot_df[[x_col]], plot_df[[y_col]], method = "spearman", exact = FALSE)
  r_txt <- sprintf("rs = %.3f", unname(cor_res$estimate))
  p_txt <- ifelse(cor_res$p.value < 0.001, "P < 0.001", sprintf("P = %.3f", cor_res$p.value))
  anno_txt <- paste0(r_txt, "\n", p_txt)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]]))

  if (!is.null(color_col) && color_col %in% names(plot_df)) {
    p <- p + ggplot2::geom_point(ggplot2::aes(color = .data[[color_col]]), alpha = 0.72, size = 2.1)
  } else {
    p <- p + ggplot2::geom_point(color = "#2B6CB0", alpha = 0.70, size = 2.1)
  }

  p +
    ggplot2::geom_smooth(method = "loess", se = TRUE, color = "#C53030",
                         fill = "#FEB2B2", alpha = 0.25, linewidth = 1.0) +
    ggplot2::annotate("text",
                      x = -Inf, y = Inf, label = anno_txt,
                      hjust = -0.15, vjust = 1.35, size = 3.8, fontface = "bold") +
    ggplot2::labs(x = x_lab, y = y_lab, title = title, color = NULL) +
    theme_pub_kidney()
}

# ------------------------------------------------------------------------------
# 统一期刊级 ggplot2 主题与配色
# ------------------------------------------------------------------------------

theme_pub_kidney <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.35),
      strip.background = ggplot2::element_rect(fill = "grey95", color = "grey70"),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = base_size + 1.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, color = "grey30", size = base_size - 1),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold")
    )
}

#' 常用发散/分类调色板
kidney_palette_main <- function() {
  c(
    "Diabetic nephropathy (T2DM)" = "#D62728",
    "Diabetic nephropathy (T1DM)" = "#FF7F0E",
    "Hypertensive nephropathy"    = "#1F77B4",
    "Glomerulonephritis"          = "#2CA02C",
    "Other and unspecified CKD"   = "#9467BD",
    "CKD"                         = "#1F77B4",
    "Ischemic heart disease"      = "#D62728",
    "Stroke"                      = "#FF7F0E",
    "Peripheral artery disease"   = "#8C564B"
  )
}
