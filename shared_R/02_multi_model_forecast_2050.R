# ==============================================================================
# 02_multi_model_forecast_2050.R
# 范文核心方法学引擎：
# 1. 5 模型竞技（ARIMA, Poisson, GAM, Log-linear, Linear）+ 留出验证综合评分选优
# 2. 滚动原点验证 (Rolling-origin validation)
# 3. COVID-19 年份 (2019-2021) 敏感性分析
# 4. 阻尼增长区间 (Damped growth uncertainty) 外推至 2050
# 5. UN WPP 2024 纯人口学情景预测 (Demographic projection)
# ==============================================================================

#' 统一拟合 5 类候选时间序列模型之一
#'
#' @param train_df 含 year 与 y（绝对例数或标化率，需非负）的训练集
#' @param future_years 需要预测的年份向量
#' @param model_name "ARIMA" | "Poisson" | "GAM" | "Log-linear" | "Linear"
#' @param gam_k GAM 样条基函数自由度（默认依据样本量自适应）
#' @return 含 year, pred, se, converged 的数据框
fit_and_predict_single_model <- function(train_df,
                                         future_years,
                                         model_name = c("ARIMA", "Poisson", "GAM", "Log-linear", "Linear"),
                                         gam_k = NULL) {
  model_name <- match.arg(model_name)
  train_df <- train_df |>
    dplyr::arrange(year) |>
    dplyr::filter(!is.na(y))

  n_obs <- nrow(train_df)
  if (n_obs < 6) {
    return(tibble::tibble(year = future_years, pred = NA_real_, se = NA_real_, converged = FALSE))
  }

  out <- tryCatch({
    if (model_name == "ARIMA") {
      ts_y <- stats::ts(train_df$y, start = min(train_df$year), frequency = 1)
      fit  <- forecast::auto.arima(ts_y, stepwise = FALSE, approximation = FALSE)
      # 找出对应 future_years 需要的最大步长
      h_max <- max(future_years) - max(train_df$year)
      if (h_max <= 0) {
        # 历史期内插值（极少出现）
        fitted_vals <- as.numeric(stats::fitted(fit))
        idx <- match(future_years, train_df$year)
        pred_v <- fitted_vals[idx]
        se_v   <- rep(stats::sd(stats::residuals(fit), na.rm = TRUE), length(future_years))
      } else {
        fc <- forecast::forecast(fit, h = h_max)
        all_years <- (max(train_df$year) + 1):max(future_years)
        idx <- match(future_years, all_years)
        pred_v <- as.numeric(fc$mean)[idx]
        # 从 95% 区间反推近似标准误
        se_all <- (as.numeric(fc$upper[, 2]) - as.numeric(fc$lower[, 2])) / (2 * 1.96)
        se_v   <- se_all[idx]
      }
      tibble::tibble(year = future_years, pred = pmax(0, pred_v), se = se_v, converged = TRUE)

    } else if (model_name == "Poisson") {
      # 为避免非整数报错，采用 quasipoisson 或对数链接泊松拟合趋势
      fit <- stats::glm(round(pmax(0, y)) ~ year, data = train_df, family = stats::quasipoisson(link = "log"))
      pr  <- stats::predict(fit, newdata = tibble::tibble(year = future_years), type = "link", se.fit = TRUE)
      pred_v <- exp(pr$fit)
      # Delta 法近似响应尺度标准误
      se_v   <- pred_v * pr$se.fit
      tibble::tibble(year = future_years, pred = pmax(0, pred_v), se = se_v, converged = isTRUE(fit$converged))

    } else if (model_name == "GAM") {
      k_use <- if (is.null(gam_k)) min(8L, max(4L, floor(n_obs / 3))) else gam_k
      fit <- mgcv::gam(y ~ s(year, k = k_use, bs = "cr"), data = train_df, method = "REML")
      pr  <- stats::predict(fit, newdata = tibble::tibble(year = future_years), se.fit = TRUE)
      res_sd <- sqrt(fit$sig2)
      se_tot <- sqrt(as.numeric(pr$se.fit)^2 + res_sd^2)
      tibble::tibble(year = future_years, pred = pmax(0, as.numeric(pr$fit)), se = se_tot, converged = isTRUE(fit$converged))

    } else if (model_name == "Log-linear") {
      sub_df <- train_df |> dplyr::mutate(log_y = log(pmax(1e-6, y)))
      fit <- stats::lm(log_y ~ year, data = sub_df)
      pr  <- stats::predict(fit, newdata = tibble::tibble(year = future_years), se.fit = TRUE)
      res_sd <- summary(fit)$sigma
      pred_v <- exp(pr$fit)
      se_v   <- pred_v * sqrt(as.numeric(pr$se.fit)^2 + res_sd^2)
      tibble::tibble(year = future_years, pred = pmax(0, pred_v), se = se_v, converged = TRUE)

    } else if (model_name == "Linear") {
      fit <- stats::lm(y ~ year, data = train_df)
      pr  <- stats::predict(fit, newdata = tibble::tibble(year = future_years), se.fit = TRUE)
      res_sd <- summary(fit)$sigma
      se_tot <- sqrt(as.numeric(pr$se.fit)^2 + res_sd^2)
      tibble::tibble(year = future_years, pred = pmax(0, as.numeric(pr$fit)), se = se_tot, converged = TRUE)
    }
  }, error = function(e) {
    tibble::tibble(year = future_years, pred = NA_real_, se = NA_real_, converged = FALSE)
  })

  out
}

#' 评估单条时间序列在留出验证集上的 5 模型性能（复刻范文 Table S2–S4）
#'
#' @param series_df 含 year 和 y 列的数据框
#' @param train_end 训练集截止年份（默认 2018）
#' @param test_years 验证集年份向量（默认 2019:2023）
#' @return 各模型 RMSE、MAPE、convergence_fail_rate 评估表
evaluate_models_holdout <- function(series_df,
                                    train_end = 2018,
                                    test_years = 2019:2023,
                                    gam_k = NULL) {
  models <- c("ARIMA", "Poisson", "GAM", "Log-linear", "Linear")
  train_df <- series_df |> dplyr::filter(year <= train_end)
  test_df  <- series_df |> dplyr::filter(year %in% test_years)

  purrr::map_dfr(models, function(m) {
    pr <- fit_and_predict_single_model(train_df, future_years = test_df$year, model_name = m, gam_k = gam_k)
    joined <- test_df |>
      dplyr::inner_join(pr, by = "year")
    if (nrow(joined) == 0 || any(!joined$converged) || anyNA(joined$pred)) {
      return(tibble::tibble(
        model = m,
        RMSE = NA_real_,
        MAPE = NA_real_,
        converged = FALSE
      ))
    }
    err  <- joined$y - joined$pred
    rmse <- sqrt(mean(err^2))
    mape <- mean(abs(err) / pmax(1e-6, abs(joined$y))) * 100
    tibble::tibble(
      model = m,
      RMSE = rmse,
      MAPE = mape,
      converged = TRUE
    )
  })
}

#' 跨多个序列汇总 5 模型验证表现并计算归一化综合评分（越小越好）
#' Composite Score = mean(norm(RMSE_mean), norm(RMSE_sd), norm(MAPE_mean), norm(fail_rate))
#'
#' @param df 完整历史数据框（1990-2023）
#' @param group_cols 序列分组列（如 c("sex", "cause")）
#' @param year_col 年份列名
#' @param value_col 观测值列名
#' @param train_end 训练集截止年份
#' @param test_years 验证集年份
#' @return list(per_series_metrics, model_ranking_table, best_model)
benchmark_five_models <- function(df,
                                  group_cols,
                                  year_col = "year",
                                  value_col = "y",
                                  train_end = 2018,
                                  test_years = 2019:2023,
                                  gam_k = NULL) {
  per_series <- df |>
    dplyr::rename(year = dplyr::all_of(year_col), y = dplyr::all_of(value_col)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::group_modify(~ evaluate_models_holdout(.x, train_end = train_end, test_years = test_years, gam_k = gam_k)) |>
    dplyr::ungroup()

  minmax_norm <- function(x) {
    if (all(is.na(x))) return(rep(1, length(x)))
    rng <- range(x, na.rm = TRUE)
    if (diff(rng) < 1e-12) return(rep(0, length(x)))
    (x - rng[1]) / diff(rng)
  }

  summary_tbl <- per_series |>
    dplyr::group_by(model) |>
    dplyr::summarise(
      n_series = dplyr::n(),
      convergence_failure_rate = mean(!converged, na.rm = TRUE),
      mean_RMSE = mean(RMSE, na.rm = TRUE),
      sd_RMSE   = stats::sd(RMSE, na.rm = TRUE),
      mean_MAPE = mean(MAPE, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      sd_RMSE = tidyr::replace_na(sd_RMSE, 0),
      norm_mean_RMSE = minmax_norm(mean_RMSE),
      norm_sd_RMSE   = minmax_norm(sd_RMSE),
      norm_mean_MAPE = minmax_norm(mean_MAPE),
      norm_fail_rate = minmax_norm(convergence_failure_rate),
      composite_score = (norm_mean_RMSE + norm_sd_RMSE + norm_mean_MAPE + norm_fail_rate) / 4
    ) |>
    dplyr::arrange(composite_score)

  best_model <- summary_tbl$model[1]
  list(
    per_series_metrics = per_series,
    model_ranking_table = summary_tbl,
    best_model = best_model
  )
}

#' 滚动原点验证 (Rolling-origin validation, 复刻范文 Table S5)
#' 默认评估多个截止年份（如 2015, 2016, 2017, 2018）向后预测 3-5 年的误差
run_rolling_origin_validation <- function(series_df,
                                          model_name = "GAM",
                                          origins = c(2014, 2016, 2018),
                                          horizon = 5,
                                          gam_k = NULL) {
  purrr::map_dfr(origins, function(orig) {
    tr <- series_df |> dplyr::filter(year <= orig)
    te <- series_df |> dplyr::filter(year > orig, year <= orig + horizon)
    if (nrow(te) == 0) return(tibble::tibble())
    pr <- fit_and_predict_single_model(tr, future_years = te$year, model_name = model_name, gam_k = gam_k)
    joined <- te |> dplyr::inner_join(pr, by = "year")
    tibble::tibble(
      origin = orig,
      horizon = max(joined$year) - orig,
      model = model_name,
      RMSE = sqrt(mean((joined$y - joined$pred)^2)),
      MAPE = mean(abs(joined$y - joined$pred) / pmax(1e-6, abs(joined$y))) * 100
    )
  })
}

#' 使用选定模型全周期拟合，外推至 2050（含阻尼增长不确定性区间 & COVID-19 敏感性分析）
#'
#' @param df 完整历史数据（含 group_cols, year_col, value_col）
#' @param group_cols 分组列
#' @param model_name 胜出的模型名称（通常为 "GAM"）
#' @param target_end 目标预测终点年（2050）
#' @param covid_years COVID-19 敏感性需剔除的年份（默认 2019:2021）
#' @param damping_factor 预测区间阻尼系数（避免远期区间无限爆炸，默认 0.96）
forecast_to_2050_with_sensitivity <- function(df,
                                              group_cols,
                                              year_col = "year",
                                              value_col = "y",
                                              model_name = "GAM",
                                              target_end = 2050,
                                              covid_years = 2019:2021,
                                              damping_factor = 0.96,
                                              gam_k = NULL) {
  work_df <- df |>
    dplyr::rename(year = dplyr::all_of(year_col), y = dplyr::all_of(value_col))

  last_hist_year <- max(work_df$year, na.rm = TRUE)
  future_years   <- (last_hist_year + 1):target_end

  # 主预测（全时段）
  main_fc <- work_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::group_modify(~ {
      pr <- fit_and_predict_single_model(.x, future_years = future_years, model_name = model_name, gam_k = gam_k)
      pr |>
        dplyr::mutate(
          horizon_h = year - last_hist_year,
          # 阻尼增长扩展预测区间：有效步长 = sum_{j=1}^h damping^(j-1)
          damped_scale = sqrt((1 - damping_factor^(2 * horizon_h)) / (1 - damping_factor^2)) / sqrt(pmax(1, horizon_h)),
          adj_se = se * pmax(1, damped_scale * sqrt(horizon_h) * 0.35),
          lower_95 = pmax(0, pred - 1.96 * adj_se),
          upper_95 = pred + 1.96 * adj_se,
          scenario = paste0(model_name, "_full_period")
        )
    }) |>
    dplyr::ungroup()

  # COVID-19 敏感性分析（剔除 2019-2021）
  nocovid_fc <- work_df |>
    dplyr::filter(!(year %in% covid_years)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::group_modify(~ {
      pr <- fit_and_predict_single_model(.x, future_years = future_years, model_name = model_name, gam_k = gam_k)
      pr |> dplyr::select(year, pred_nocovid = pred)
    }) |>
    dplyr::ungroup()

  # 合并主预测与无 COVID 敏感性对比表
  combined <- main_fc |>
    dplyr::left_join(nocovid_fc, by = c(group_cols, "year")) |>
    dplyr::mutate(
      covid_diff_pct = ((pred_nocovid - pred) / pmax(1e-6, pred)) * 100
    )

  combined
}

#' UN WPP 2024 纯人口学情景预测 (Demographic Projection)
#' 假设：年龄别发病/死亡/患病率恒定在基线年 (baseline_year)，仅人口规模与年龄结构按 UN WPP 2024 演变
#'
#' @param baseline_rates_df 基线年各分组与年龄别粗率（含 group_cols, age_group, baseline_rate_per_100k）
#' @param un_pop_proj_df UN WPP 2024 人口预测（含 location, sex, age_group, year, pop_proj）
#' @param group_cols 合并分组键（如 c("location", "sex", "age_group")）
#' @return 逐年及按非年龄分组汇总的人口学情景预测结果
run_demographic_projection <- function(baseline_rates_df,
                                       un_pop_proj_df,
                                       join_cols = c("location", "sex", "age_group"),
                                       summary_cols = c("location", "sex", "year")) {
  detailed <- un_pop_proj_df |>
    dplyr::inner_join(baseline_rates_df, by = join_cols) |>
    dplyr::mutate(projected_cases = (baseline_rate_per_100k / 1e5) * pop_proj)

  detailed |>
    dplyr::group_by(dplyr::across(dplyr::all_of(summary_cols))) |>
    dplyr::summarise(
      projected_cases = sum(projected_cases, na.rm = TRUE),
      projected_pop   = sum(pop_proj, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(scenario = "Demographic_projection_UN_WPP2024")
}
