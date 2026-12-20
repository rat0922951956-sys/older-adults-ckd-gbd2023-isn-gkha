# ==============================================================================
# 01_das_gupta_decomposition.R
# 精确 Das Gupta 三因素分解（老龄人口规模增长 + 内部高龄化结构 + 流行病学变化）
# 严格满足恒等式：delta_population + delta_aging + delta_epidemiology == N2 - N1
# 参考范文：Jiang et al. (2026) Supplementary Methods 3 & Wang et al. (2025)
# ==============================================================================

#' 对单一分组执行 Das Gupta 三因素分解
#'
#' 数学公式：
#' 设时间点 1 与时间点 2 的各年龄段人数为 n_i^(t)，总人数 P^(t) = sum_i n_i^(t)，
#' 年龄结构占比 s_i^(t) = n_i^(t) / P^(t)，年龄别率 r_i^(t) = cases_i^(t) / n_i^(t)。
#' 则总例数 N^(t) = sum_i P^(t) * s_i^(t) * r_i^(t)。
#' Das Gupta (1993) 对三因子乘积在两个时间点之间的对称分解为：
#'   Delta_P = sum_i [ (s_i1*r_i1 + s_i2*r_i2)/3 + (s_i1*r_i2 + s_i2*r_i1)/6 ] * (P2 - P1)
#'   Delta_s = sum_i [ (P1*r_i1 + P2*r_i2)/3 + (P1*r_i2 + P2*r_i1)/6 ] * (s_i2 - s_i1)
#'   Delta_r = sum_i [ (P1*s_i1 + P2*s_i2)/3 + (P1*s_i2 + P2*s_i1)/6 ] * (r_i2 - r_i1)
#'
#' @param age_df 单一分组在起始年 (t1) 和终止年 (t2) 的年龄分层数据框
#' @param t1 起始年份（如 2000 或 1990）
#' @param t2 终止年份（如 2023）
#' @param year_col 年份列名
#' @param age_col 年龄组列名
#' @param cases_col 例数列名（Deaths / Incident cases / DALYs）
#' @param pop_col 人口列名
#' @param tol 恒等式校验容差，默认 1e-6
#' @return 单行 tibble，包含 N1, N2, total_change 及三要素绝对贡献与相对贡献百分比
das_gupta_single <- function(age_df,
                             t1 = 2000,
                             t2 = 2023,
                             year_col = "year",
                             age_col = "age_group",
                             cases_col = "cases",
                             pop_col = "population",
                             tol = 1e-6) {
  d1 <- age_df |>
    dplyr::filter(.data[[year_col]] == t1) |>
    dplyr::select(age = dplyr::all_of(age_col), cases1 = dplyr::all_of(cases_col), pop1 = dplyr::all_of(pop_col))
  d2 <- age_df |>
    dplyr::filter(.data[[year_col]] == t2) |>
    dplyr::select(age = dplyr::all_of(age_col), cases2 = dplyr::all_of(cases_col), pop2 = dplyr::all_of(pop_col))

  merged <- dplyr::full_join(d1, d2, by = "age")
  if (anyNA(merged$cases1) || anyNA(merged$cases2) || anyNA(merged$pop1) || anyNA(merged$pop2)) {
    stop("das_gupta_single: 起始年或终止年存在缺失的年龄组或 NA 值。")
  }
  if (any(merged$pop1 <= 0) || any(merged$pop2 <= 0)) {
    stop("das_gupta_single: 存在 <= 0 的人口数，无法计算年龄别率。")
  }

  P1 <- sum(merged$pop1)
  P2 <- sum(merged$pop2)
  N1 <- sum(merged$cases1)
  N2 <- sum(merged$cases2)

  s1 <- merged$pop1 / P1
  s2 <- merged$pop2 / P2
  r1 <- merged$cases1 / merged$pop1
  r2 <- merged$cases2 / merged$pop2

  # Das Gupta 对称权重分解
  w_P <- (s1 * r1 + s2 * r2) / 3 + (s1 * r2 + s2 * r1) / 6
  w_s <- (P1 * r1 + P2 * r2) / 3 + (P1 * r2 + P2 * r1) / 6
  w_r <- (P1 * s1 + P2 * s2) / 3 + (P1 * s2 + P2 * s1) / 6

  delta_population   <- sum(w_P * (P2 - P1))
  delta_aging        <- sum(w_s * (s2 - s1))
  delta_epidemiology <- sum(w_r * (r2 - r1))

  total_change <- N2 - N1
  decomp_sum   <- delta_population + delta_aging + delta_epidemiology

  # 严格代数恒等式自检
  if (abs(decomp_sum - total_change) > tol * max(1, abs(total_change))) {
    stop(sprintf(
      "Das Gupta 分解恒等式校验失败！decomp_sum = %.6f, N2 - N1 = %.6f",
      decomp_sum, total_change
    ))
  }

  denom <- ifelse(abs(total_change) > 1e-12, abs(total_change), NA_real_)
  # 注：若报告相对于 N1 的贡献百分比或相对于总变化量的贡献百分比，此处同时输出两种常用口径
  tibble::tibble(
    year_start = t1,
    year_end = t2,
    N_start = N1,
    N_end = N2,
    total_change = total_change,
    pct_change_overall = (total_change / N1) * 100,
    delta_population = delta_population,
    delta_aging = delta_aging,
    delta_epidemiology = delta_epidemiology,
    pct_contrib_pop_of_change   = (delta_population / total_change) * 100,
    pct_contrib_aging_of_change = (delta_aging / total_change) * 100,
    pct_contrib_epi_of_change   = (delta_epidemiology / total_change) * 100,
    pct_relative_pop_to_start   = (delta_population / N1) * 100,
    pct_relative_aging_to_start = (delta_aging / N1) * 100,
    pct_relative_epi_to_start   = (delta_epidemiology / N1) * 100,
    residual_error = decomp_sum - total_change
  )
}

#' 批量按分组执行 Das Gupta 三因素分解
#'
#' @param df 完整数据框（至少包含 group_cols, year_col, age_col, cases_col, pop_col）
#' @param group_cols 分组列向量，如 c("location", "sex", "cause")
#' @param t1 起始年
#' @param t2 终止年
run_das_gupta_decomposition <- function(df,
                                        group_cols,
                                        t1 = 2000,
                                        t2 = 2023,
                                        year_col = "year",
                                        age_col = "age_group",
                                        cases_col = "cases",
                                        pop_col = "population") {
  df |>
    dplyr::filter(.data[[year_col]] %in% c(t1, t2)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::group_modify(~ das_gupta_single(
      age_df = .x,
      t1 = t1,
      t2 = t2,
      year_col = year_col,
      age_col = age_col,
      cases_col = cases_col,
      pop_col = pop_col
    )) |>
    dplyr::ungroup()
}

#' 可视化 Das Gupta 三因素分解结果（堆叠柱 + 净变化黑点，复刻顶刊 Fig S5A 风格）
#'
#' @param decomp_df `run_das_gupta_decomposition()` 的输出
#' @param x_col 横/纵轴分类列（如 "location" 或 "cause"）
#' @param facet_col 可选分面列（如 "sex"）
#' @param title 图标题
plot_decomposition <- function(decomp_df,
                               x_col = "location",
                               facet_col = NULL,
                               title = "Decomposition of burden change (Population growth, Aging, Epidemiological change)") {
  long_df <- decomp_df |>
    dplyr::select(
      dplyr::all_of(c(x_col, facet_col)),
      `Population growth` = delta_population,
      `Advanced aging` = delta_aging,
      `Epidemiological change` = delta_epidemiology
    ) |>
    tidyr::pivot_longer(
      cols = c("Population growth", "Advanced aging", "Epidemiological change"),
      names_to = "driver",
      values_to = "contribution"
    ) |>
    dplyr::mutate(
      driver = factor(driver, levels = c("Population growth", "Advanced aging", "Epidemiological change"))
    )

  p <- ggplot2::ggplot() +
    ggplot2::geom_col(
      data = long_df,
      ggplot2::aes(x = stats::reorder(.data[[x_col]], contribution), y = contribution, fill = driver),
      width = 0.68, alpha = 0.9
    ) +
    ggplot2::geom_point(
      data = decomp_df,
      ggplot2::aes(x = .data[[x_col]], y = total_change, shape = "Net change"),
      color = "black", size = 2.6
    ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = c(
      "Population growth" = "#2B6CB0",
      "Advanced aging" = "#ED8936",
      "Epidemiological change" = "#38A169"
    )) +
    ggplot2::scale_shape_manual(values = c("Net change" = 18)) +
    ggplot2::scale_y_continuous(labels = scales::label_comma()) +
    ggplot2::labs(x = NULL, y = "Absolute change in burden", fill = "Driver", shape = NULL, title = title) +
    theme_pub_kidney()

  if (!is.null(facet_col) && facet_col %in% names(decomp_df)) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_col)), scales = "free_x")
  }
  p
}
