# ==============================================================================
# run_peer_review_revisions.R
# P0 & P1 Peer-Review Statistical & 95% UI Verification Script
# Reads raw GBD 2023 / GLOBOCAN 2024 data and derived country tables (read-only),
# writes NEW supplementary verification tables, and prints exact values.
# ==============================================================================

base_dir <- getwd()
setwd(base_dir)

source(file.path(base_dir, "shared_R", "00_setup_and_utils.R"), encoding = "UTF-8")
source(file.path(base_dir, "shared_R", "02_multi_model_forecast_2050.R"), encoding = "UTF-8")
load_required_packages(c("dplyr", "tidyr", "readr", "purrr", "tibble", "stringr", "data.table", "mgcv", "forecast"))

who_raw_names <- c(
  "African Region", "Eastern Mediterranean Region", "European Region",
  "Region of the Americas", "South-East Asia Region", "Western Pacific Region"
)

standardize_who_region <- function(x) {
  dplyr::case_when(
    x %in% c("WHO Africa region (AFRO)", "African Region") ~ "WHO Africa",
    x %in% c("WHO Americas region (PAHO)", "Region of the Americas") ~ "WHO Americas",
    x %in% c("WHO East Mediterranean region (EMRO)", "Eastern Mediterranean Region") ~ "WHO Eastern Mediterranean",
    x %in% c("WHO Europe region (EURO)", "European Region") ~ "WHO Europe",
    x %in% c("WHO South-East Asia region (SEARO)", "South-East Asia Region") ~ "WHO South-East Asia",
    x %in% c("WHO Western Pacific region (WPRO)", "Western Pacific Region") ~ "WHO Western Pacific",
    TRUE ~ x
  )
}

segi_w <- get_segi_doll_weights_65plus()

calc_asr_with_ui <- function(df, group_cols, weights_df = segi_w) {
  df |>
    dplyr::mutate(
      rate_val   = (cases_val / population) * 1e5,
      rate_lower = (cases_lower / population) * 1e5,
      rate_upper = (cases_upper / population) * 1e5
    ) |>
    dplyr::inner_join(weights_df, by = "age_group") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarise(
      total_cases       = sum(cases_val, na.rm = TRUE),
      total_cases_lower = sum(cases_lower, na.rm = TRUE),
      total_cases_upper = sum(cases_upper, na.rm = TRUE),
      total_pop         = sum(population, na.rm = TRUE),
      asr_val           = sum(rate_val * std_weight, na.rm = TRUE) / sum(std_weight),
      asr_lower         = sum(rate_lower * std_weight, na.rm = TRUE) / sum(std_weight),
      asr_upper         = sum(rate_upper * std_weight, na.rm = TRUE) / sum(std_weight),
      .groups = "drop"
    )
}

diag_arima_and_constrained <- function(df_series, series_col = "series_name") {
  future_years <- 2024:2050
  groups <- unique(df_series[[series_col]])
  purrr::map_dfr(groups, function(g) {
    sub <- df_series |> dplyr::filter(.data[[series_col]] == g) |> dplyr::arrange(year)
    y_full <- stats::ts(sub$y, start = min(sub$year), frequency = 1)
    sub_nc <- sub |> dplyr::filter(!(year %in% 2019:2021))
    y_nc   <- stats::ts(sub_nc$y, start = min(sub_nc$year), frequency = 1)

    # Unconstrained auto.arima
    fit_u_full <- forecast::auto.arima(y_full, stepwise = FALSE, approximation = FALSE)
    fc_u_full  <- forecast::forecast(fit_u_full, h = 27)
    p2050_u_f  <- pmax(0, as.numeric(fc_u_full$mean)[27])
    lo2050_u_f <- pmax(0, as.numeric(fc_u_full$lower[27, 2]))
    hi2050_u_f <- pmax(0, as.numeric(fc_u_full$upper[27, 2]))
    ord_u_f    <- paste(forecast::arimaorder(fit_u_full), collapse = ",")

    fit_u_nc <- forecast::auto.arima(y_nc, stepwise = FALSE, approximation = FALSE)
    fc_u_nc  <- forecast::forecast(fit_u_nc, h = 27)
    p2050_u_nc <- pmax(0, as.numeric(fc_u_nc$mean)[27])
    ord_u_nc   <- paste(forecast::arimaorder(fit_u_nc), collapse = ",")

    # Constrained d = 1 auto.arima
    fit_d1_full <- forecast::auto.arima(y_full, d = 1, stepwise = FALSE, approximation = FALSE)
    fc_d1_full  <- forecast::forecast(fit_d1_full, h = 27)
    p2050_d1_f  <- pmax(0, as.numeric(fc_d1_full$mean)[27])
    lo2050_d1_f <- pmax(0, as.numeric(fc_d1_full$lower[27, 2]))
    hi2050_d1_f <- pmax(0, as.numeric(fc_d1_full$upper[27, 2]))
    ord_d1_f    <- paste(forecast::arimaorder(fit_d1_full), collapse = ",")

    fit_d1_nc <- forecast::auto.arima(y_nc, d = 1, stepwise = FALSE, approximation = FALSE)
    fc_d1_nc  <- forecast::forecast(fit_d1_nc, h = 27)
    p2050_d1_nc <- pmax(0, as.numeric(fc_d1_nc$mean)[27])
    ord_d1_nc   <- paste(forecast::arimaorder(fit_d1_nc), collapse = ",")

    # GAM comparison
    k_u <- min(8L, max(4L, floor(nrow(sub) / 3)))
    gam_f <- mgcv::gam(y ~ s(year, k = k_u, bs = "cr"), data = sub, method = "REML")
    p2050_gam_f <- pmax(0, as.numeric(stats::predict(gam_f, newdata = tibble::tibble(year = 2050))))
    k_nc <- min(8L, max(4L, floor(nrow(sub_nc) / 3)))
    gam_nc <- mgcv::gam(y ~ s(year, k = k_nc, bs = "cr"), data = sub_nc, method = "REML")
    p2050_gam_nc <- pmax(0, as.numeric(stats::predict(gam_nc, newdata = tibble::tibble(year = 2050))))

    tibble::tibble(
      series = g,
      unconstrained_order_full = ord_u_f,
      unconstrained_order_nocovid = ord_u_nc,
      unconstrained_2050_full = p2050_u_f,
      unconstrained_2050_nocovid = p2050_u_nc,
      unconstrained_diff_pct = (p2050_u_nc - p2050_u_f) / p2050_u_f * 100,
      constrained_d1_order_full = ord_d1_f,
      constrained_d1_order_nocovid = ord_d1_nc,
      constrained_d1_2050_full = p2050_d1_f,
      constrained_d1_2050_lower = lo2050_d1_f,
      constrained_d1_2050_upper = hi2050_d1_f,
      constrained_d1_2050_nocovid = p2050_d1_nc,
      constrained_d1_diff_pct = (p2050_d1_nc - p2050_d1_f) / p2050_d1_f * 100,
      gam_2050_full = p2050_gam_f,
      gam_2050_nocovid = p2050_gam_nc,
      gam_diff_pct = (p2050_gam_nc - p2050_gam_f) / p2050_gam_f * 100
    )
  })
}

# ==============================================================================
# PART 1: PROPOSAL 1 (Elderly CKD + ISN-GKHA)
# ==============================================================================
message("\n================ PROPOSAL 1 CHECKS ================")
p1_dir <- base_dir
p1_tbl <- file.path(p1_dir, "outputs", "tables")

ihme_cols_2a <- c("location_name", "sex_name", "age_name", "cause_name",
                  "measure_name", "metric_name", "year", "val", "upper", "lower")
files_2a <- c(
  file.path(p1_dir, "data", "GBD2023_增补_20261217_03", "gbd2023_ckd_elderly.csv"),
  file.path(p1_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-e13a5467-1.csv"),
  file.path(p1_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-964eb837-1.csv"),
  file.path(p1_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-96f79f30-1.csv"),
  file.path(p1_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-8fddc988-1.csv"),
  file.path(p1_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-de6aff4b-1.csv"),
  file.path(p1_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-f357e388-1.csv")
)
raw_2a <- data.table::rbindlist(
  lapply(files_2a, function(f) data.table::fread(f, select = ihme_cols_2a)),
  use.names = TRUE
)
raw_2a <- unique(raw_2a, by = c("location_name", "year", "sex_name", "age_name",
                                "cause_name", "measure_name", "metric_name")) |>
  tibble::as_tibble()

short_ckd_cause <- function(x) {
  dplyr::case_when(
    x == "Chronic kidney disease" ~ "All CKD",
    x == "Chronic kidney disease due to diabetes mellitus type 2" ~ "T2DM nephropathy",
    x == "Chronic kidney disease due to diabetes mellitus type 1" ~ "T1DM nephropathy",
    x == "Chronic kidney disease due to hypertension" ~ "Hypertensive nephropathy",
    x == "Chronic kidney disease due to glomerulonephritis" ~ "Glomerulonephritis",
    x == "Chronic kidney disease due to other and unspecified causes" ~ "Other/unspecified CKD",
    TRUE ~ x
  )
}

clean_2a <- raw_2a |>
  dplyr::mutate(
    measure_std = dplyr::recode(
      measure_name,
      "DALYs (Disability-Adjusted Life Years)" = "DALYs",
      "YLDs (Years Lived with Disability)"     = "YLDs",
      "YLLs (Years of Life Lost)"              = "YLLs",
      "Deaths" = "Deaths", "Prevalence" = "Prevalence", "Incidence" = "Incidence"
    ),
    age_raw = stringr::str_remove(age_name, " years$"),
    location_std = standardize_who_region(location_name),
    cause_short = short_ckd_cause(cause_name)
  )

# Exact official population from val Number / Rate
p1_wide_val <- clean_2a |>
  dplyr::select(location_name, location_std, year, sex = sex_name, age_raw,
                cause_name, cause_short, measure_std, metric = metric_name, val) |>
  tidyr::pivot_wider(names_from = metric, values_from = val)

p1_pop_age7 <- p1_wide_val |>
  dplyr::filter(!is.na(Number), !is.na(Rate), Rate > 0) |>
  dplyr::mutate(pop_est = (Number / Rate) * 1e5) |>
  dplyr::group_by(location_name, location_std, year, sex, age_raw) |>
  dplyr::summarise(population = stats::median(pop_est, na.rm = TRUE), .groups = "drop")

# Global 2023 UI table (65+ counts + Segi-Doll ASRs)
p1_global_5age <- clean_2a |>
  dplyr::filter(location_name == "Global", year == 2023, metric_name == "Number",
                measure_std %in% c("Prevalence", "Incidence", "Deaths", "DALYs", "YLDs")) |>
  dplyr::left_join(p1_pop_age7, by = c("location_name", "location_std", "year", "sex_name" = "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(sex = sex_name, age_group, cause_name, cause_short, measure_std) |>
  dplyr::summarise(
    cases_val = sum(val, na.rm = TRUE),
    cases_lower = sum(lower, na.rm = TRUE),
    cases_upper = sum(upper, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups = "drop"
  )

p1_t1_ui <- calc_asr_with_ui(p1_global_5age, c("cause_name", "cause_short", "sex", "measure_std"))
readr::write_csv(p1_t1_ui, file.path(p1_tbl, "Table1_Global_Elderly_CKD_2023_with_95UI.csv"))
cat("\n--- Proposal 1 Global 2023 Both-sex Table 1 (with 95% UI) ---\n")
print(as.data.frame(p1_t1_ui |> dplyr::filter(sex == "Both", measure_std %in% c("Prevalence", "Deaths", "DALYs")) |>
        dplyr::select(cause_short, measure_std, total_cases, total_cases_lower, total_cases_upper, asr_val, asr_lower, asr_upper)))

# Proposal 1 Risks 2023 with 95% UI
ihme_cols_2b <- c("location_name", "sex_name", "age_name", "cause_name", "rei_name",
                  "measure_name", "metric_name", "year", "val", "upper", "lower")
files_2b <- c(
  file.path(p1_dir, "data", "GBD2023_增补_20261217_03", "gbd2023_ckd_risks.csv"),
  file.path(p1_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-d1e16bae-1.csv")
)
raw_2b <- data.table::rbindlist(
  lapply(files_2b, function(f) data.table::fread(f, select = ihme_cols_2b)),
  use.names = TRUE
)
raw_2b <- unique(raw_2b, by = c("location_name", "year", "sex_name", "age_name",
                                "cause_name", "rei_name", "measure_name", "metric_name")) |>
  tibble::as_tibble()

p1_risk_5age <- raw_2b |>
  dplyr::filter(location_name == "Global", year == 2023, metric_name == "Number") |>
  dplyr::mutate(
    measure_std = dplyr::recode(measure_name, "DALYs (Disability-Adjusted Life Years)" = "DALYs", "Deaths" = "Deaths"),
    age_raw = stringr::str_remove(age_name, " years$")
  ) |>
  dplyr::left_join(p1_pop_age7 |> dplyr::filter(location_name == "Global", year == 2023),
                   by = c("location_name", "year", "sex_name" = "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(sex = sex_name, age_group, measure_std, risk = rei_name) |>
  dplyr::summarise(
    cases_val = sum(val, na.rm = TRUE),
    cases_lower = sum(lower, na.rm = TRUE),
    cases_upper = sum(upper, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups = "drop"
  )

p1_risk_ui <- calc_asr_with_ui(p1_risk_5age, c("sex", "measure_std", "risk"))
readr::write_csv(p1_risk_ui, file.path(p1_tbl, "Table_Risk_Factors_CKD_2023_with_95UI.csv"))
cat("\n--- Proposal 1 Risk Factors 2023 Both-sex Deaths (with 95% UI) ---\n")
print(as.data.frame(p1_risk_ui |> dplyr::filter(sex == "Both", measure_std == "Deaths") |>
        dplyr::arrange(dplyr::desc(asr_val)) |>
        dplyr::select(risk, total_cases, asr_val, asr_lower, asr_upper)))

# Proposal 1 Partial Spearman Correlation (HDI-adjusted)
p1_ctry <- readr::read_csv(file.path(p1_tbl, "Table_Country_204_CKD_GKHA_2023.csv"), show_col_types = FALSE)

run_partial_spearman <- function(df, y_col, x_col, z_col = "hdi") {
  sub <- df |> dplyr::select(y = dplyr::all_of(y_col), x = dplyr::all_of(x_col), z = dplyr::all_of(z_col)) |>
    dplyr::filter(!is.na(y), !is.na(x), !is.na(z))
  n <- nrow(sub)
  raw_ct <- stats::cor.test(sub$x, sub$y, method = "spearman", exact = FALSE)
  ry <- stats::lm(rank(y) ~ rank(z), data = sub)$residuals
  rx <- stats::lm(rank(x) ~ rank(z), data = sub)$residuals
  r_part <- stats::cor(rx, ry, method = "pearson")
  t_part <- r_part * sqrt((n - 3) / pmax(1e-12, 1 - r_part^2))
  p_part <- 2 * stats::pt(-abs(t_part), df = n - 3)
  tibble::tibble(
    outcome = y_col,
    predictor = x_col,
    covariate = z_col,
    n = n,
    unadjusted_rs = as.numeric(raw_ct$estimate),
    unadjusted_p = as.numeric(raw_ct$p.value),
    partial_rs_hdi_adj = r_part,
    partial_t = t_part,
    partial_p = p_part
  )
}

p1_partial_tbl <- dplyr::bind_rows(
  run_partial_spearman(p1_ctry, "MPR", "nephrologist_pmp"),
  run_partial_spearman(p1_ctry, "asr_65plus_Deaths", "nephrologist_pmp"),
  run_partial_spearman(p1_ctry, "asr_65plus_Prevalence", "nephrologist_pmp"),
  run_partial_spearman(p1_ctry, "MPR", "hd_centers_pmp"),
  run_partial_spearman(p1_ctry, "asr_65plus_Deaths", "hd_centers_pmp")
)
readr::write_csv(p1_partial_tbl, file.path(p1_tbl, "TableS9_Partial_Correlation_GKHA_HDI_Adjusted.csv"))
cat("\n--- Proposal 1 HDI-Adjusted Partial Spearman Correlations ---\n")
print(as.data.frame(p1_partial_tbl))

# Proposal 1 ARIMA diagnosis (Global Both All CKD Prevalence & Deaths, 1990-2023)
p1_hist <- clean_2a |>
  dplyr::filter(location_name == "Global", sex_name == "Both", cause_short == "All CKD",
                measure_std %in% c("Prevalence", "Deaths"), metric_name == "Number") |>
  dplyr::group_by(measure_std, year) |>
  dplyr::summarise(y = sum(val, na.rm = TRUE), .groups = "drop")

p1_arima_diag <- diag_arima_and_constrained(p1_hist, "measure_std")
readr::write_csv(p1_arima_diag, file.path(p1_tbl, "TableS10_ARIMA_Constrained_Sensitivity_CKD.csv"))
cat("\n--- Proposal 1 ARIMA Unconstrained vs Constrained d=1 vs GAM ---\n")
print(as.data.frame(p1_arima_diag))

# ==============================================================================
