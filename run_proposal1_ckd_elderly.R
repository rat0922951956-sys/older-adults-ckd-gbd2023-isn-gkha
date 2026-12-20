# ==============================================================================
# run_proposal1_ckd_elderly.R
# 方案一：老年 CKD（65+）病因谱演变 + ISN-GKHA 2023 资源公平性 + 2050 双情景预测
# 自动合并去重：
#   - 2A: GBD2023_增补_20261217_03/gbd2023_ckd_elderly.csv + 6 个 source_IHME_2023 新包
#   - 2B: GBD2023_增补_20261217_03/gbd2023_ckd_risks.csv + d1e16bae
#   - 占比补丁: GBD2023_2A_Global_CKD_65plus_share_2023.csv
#   - 外源库: ISN-GKHA 2023 + UNDP HDI + UN WPP 2024
# ==============================================================================

# 1. 加载共用引擎 --------------------------------------------------------------
shared_dir <- if (dir.exists("shared_R")) "shared_R" else file.path("..", "shared_R")
source(file.path(shared_dir, "00_setup_and_utils.R"), encoding = "UTF-8")
source(file.path(shared_dir, "01_das_gupta_decomposition.R"), encoding = "UTF-8")
source(file.path(shared_dir, "02_multi_model_forecast_2050.R"), encoding = "UTF-8")

load_required_packages()

# 2. 路径配置与输出目录 --------------------------------------------------------
data_dir        <- "data"
shared_data_dir <- "shared_data"
output_dir      <- "outputs"
fig_dir         <- file.path(output_dir, "figures")
tbl_dir         <- file.path(output_dir, "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tbl_dir, showWarnings = FALSE, recursive = TRUE)

save_pub_plot <- function(plot_obj, stem, width = 12, height = 8) {
  ggplot2::ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot_obj, width = width, height = height)
  ggplot2::ggsave(file.path(fig_dir, paste0(stem, ".png")), plot_obj, width = width, height = height, dpi = 300)
}

# 3. 辅助映射（WHO 区域、204 国 ISO3、CKD 病因简名） ---------------------------
who_raw_names <- c(
  "African Region", "Eastern Mediterranean Region", "European Region",
  "Region of the Americas", "South-East Asia Region", "Western Pacific Region"
)
gbd21_names <- c(
  "Andean Latin America", "Australasia", "Caribbean", "Central Asia", "Central Europe",
  "Central Latin America", "Central Sub-Saharan Africa", "East Asia", "Eastern Europe",
  "Eastern Sub-Saharan Africa", "High-income Asia Pacific", "High-income North America",
  "North Africa and Middle East", "Oceania", "South Asia", "Southeast Asia",
  "Southern Latin America", "Southern Sub-Saharan Africa", "Tropical Latin America",
  "Western Europe", "Western Sub-Saharan Africa"
)

standardize_who_region <- function(x) {
  dplyr::case_when(
    x == "African Region"               ~ "WHO Africa",
    x == "Region of the Americas"       ~ "WHO Americas",
    x == "Eastern Mediterranean Region" ~ "WHO Eastern Mediterranean",
    x == "European Region"              ~ "WHO Europe",
    x == "South-East Asia Region"       ~ "WHO South-East Asia",
    x == "Western Pacific Region"       ~ "WHO Western Pacific",
    TRUE ~ x
  )
}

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

# 4. 读取并严格合并去重 GBD 2023 (2A + 2B) 与外源底表 -------------------------
ihme_cols_2a <- c("location_name", "sex_name", "age_name", "cause_name",
                  "measure_name", "metric_name", "year", "val", "upper", "lower")
ihme_cols_2b <- c("location_name", "sex_name", "age_name", "cause_name", "rei_name",
                  "measure_name", "metric_name", "year", "val", "upper", "lower")

files_2a <- c(
  file.path(data_dir, "GBD2023_增补_20261217_03", "gbd2023_ckd_elderly.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-e13a5467-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-964eb837-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-96f79f30-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-8fddc988-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-de6aff4b-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-f357e388-1.csv")
)
stopifnot(all(file.exists(files_2a)))

message("[合并去重] 读取 2A 共 ", length(files_2a), " 个数据文件...")
raw_2a <- data.table::rbindlist(
  lapply(files_2a, function(f) data.table::fread(f, select = ihme_cols_2a)),
  use.names = TRUE
)
raw_2a <- unique(raw_2a, by = c("location_name", "year", "sex_name", "age_name",
                                "cause_name", "measure_name", "metric_name")) |>
  tibble::as_tibble()
message("[2A 去重完成] 总行数: ", nrow(raw_2a), " | 地点数: ", dplyr::n_distinct(raw_2a$location_name))

files_2b <- c(
  file.path(data_dir, "GBD2023_增补_20261217_03", "gbd2023_ckd_risks.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-d1e16bae-1.csv")
)
stopifnot(all(file.exists(files_2b)))

message("[合并去重] 读取 2B 共 ", length(files_2b), " 个数据文件...")
raw_2b <- data.table::rbindlist(
  lapply(files_2b, function(f) data.table::fread(f, select = ihme_cols_2b)),
  use.names = TRUE
)
raw_2b <- unique(raw_2b, by = c("location_name", "year", "sex_name", "age_name",
                                "cause_name", "rei_name", "measure_name", "metric_name")) |>
  tibble::as_tibble()
message("[2B 去重完成] 总行数: ", nrow(raw_2b), " | 地点数: ", dplyr::n_distinct(raw_2b$location_name))

share_df <- data.table::fread(file.path(data_dir, "GBD2023_2A_Global_CKD_65plus_share_2023.csv")) |> tibble::as_tibble()
gkha_df  <- data.table::fread(file.path(data_dir, "isn_gkha_2023_countries.csv")) |> tibble::as_tibble()
hdi_df   <- data.table::fread(file.path(shared_data_dir, "undp_hdi_latest.csv")) |> tibble::as_tibble()
un_pop   <- data.table::fread(file.path(shared_data_dir, "un_wpp2024_pop_65plus.csv")) |> tibble::as_tibble()

# 构建 204 国 GBD location_name -> iso3 精确映射表
un_iso_map <- un_pop |>
  dplyr::filter(!is.na(iso3), iso3 != "") |>
  dplyr::distinct(location, iso3)

extra_iso_map <- tibble::tibble(
  location = c(
    "Democratic People's Republic of Korea",
    "Micronesia (Federated States of)",
    "Palestine",
    "Taiwan"
  ),
  iso3 = c("PRK", "FSM", "PSE", "TWN")
)
gbd_iso_lookup <- dplyr::bind_rows(un_iso_map, extra_iso_map) |>
  dplyr::distinct(location, .keep_all = TRUE)

# 5. GBD 隐含人口精确还原 & 85+ 无损合并 ---------------------------------------
clean_2a_wide <- raw_2a |>
  dplyr::mutate(
    measure_std = dplyr::recode(
      measure_name,
      "DALYs (Disability-Adjusted Life Years)" = "DALYs",
      "YLDs (Years Lived with Disability)"     = "YLDs",
      "YLLs (Years of Life Lost)"              = "YLLs",
      "Deaths" = "Deaths",
      "Prevalence" = "Prevalence",
      "Incidence" = "Incidence"
    ),
    age_raw = stringr::str_remove(age_name, " years$"),
    region_type = dplyr::case_when(
      location_name == "Global" ~ "Global",
      location_name %in% who_raw_names ~ "WHO region",
      location_name %in% gbd21_names ~ "GBD region",
      TRUE ~ "Country"
    ),
    location_std = standardize_who_region(location_name),
    cause_short  = short_ckd_cause(cause_name)
  ) |>
  dplyr::left_join(gbd_iso_lookup, by = c("location_name" = "location")) |>
  dplyr::mutate(iso3 = dplyr::if_else(region_type == "Country", iso3, NA_character_)) |>
  dplyr::select(location_name, location_std, region_type, iso3, year, sex = sex_name,
                age_raw, cause_name, cause_short, measure_std, metric = metric_name, val) |>
  tidyr::pivot_wider(names_from = metric, values_from = val)

# 校验 204 国 iso3 无缺失
missing_iso_c <- clean_2a_wide |>
  dplyr::filter(region_type == "Country", is.na(iso3)) |>
  dplyr::distinct(location_name)
if (nrow(missing_iso_c) > 0) {
  stop("存在未匹配 ISO3 的 GBD 国家：", paste(missing_iso_c$location_name, collapse = ", "))
}

# 由 Number / Rate * 1e5 还原每个 (location, year, sex, age_raw) 的官方隐含人口分母
gbd_pop_age7 <- clean_2a_wide |>
  dplyr::filter(!is.na(Number), !is.na(Rate), Rate > 0) |>
  dplyr::mutate(pop_est = (Number / Rate) * 1e5) |>
  dplyr::group_by(location_name, location_std, year, sex, age_raw) |>
  dplyr::summarise(population = stats::median(pop_est, na.rm = TRUE), .groups = "drop")

if (anyNA(gbd_pop_age7$population)) stop("GBD 2A 隐含人口还原出现 NA。")

# 合并 85-89, 90-94, 95+ 为 85+
gbd2a_5age <- clean_2a_wide |>
  dplyr::left_join(gbd_pop_age7, by = c("location_name", "location_std", "year", "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(location_name, location_std, region_type, iso3, year, sex, age_group, cause_name, cause_short, measure_std) |>
  dplyr::summarise(
    cases      = sum(Number, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups    = "drop"
  ) |>
  dplyr::mutate(crude_rate = (cases / population) * 1e5)

# 计算全部 65+ 截断标化率（1966 Segi-Doll 标准人口）
asr_2a <- gbd2a_5age |>
  calc_truncated_asr(
    group_cols = c("location_name", "location_std", "region_type", "iso3", "year", "sex", "cause_name", "cause_short", "measure_std"),
    weights_df = get_segi_doll_weights_65plus(),
    rate_col   = NULL,
    cases_col  = "cases",
    pop_col    = "population"
  )

# ==============================================================================
# 6. Table 1（Global 2023 总 CKD + 5 亚型）& Fig 1（年龄/性别/病因迁移）
# ==============================================================================
table1_global <- asr_2a |>
  dplyr::filter(region_type == "Global", year == 2023,
                measure_std %in% c("Prevalence", "Incidence", "Deaths", "DALYs", "YLDs")) |>
  dplyr::select(cause_name, cause_short, sex, measure_std, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = c(measure_std, sex), values_from = c(total_cases, asr_65plus))

readr::write_csv(table1_global, file.path(tbl_dir, "Table1_Global_Elderly_CKD_2023.csv"))

# Fig 1A: 全球 65-69 至 85+ 分性别总 CKD 患病/死亡柱折图
p1a_df <- gbd2a_5age |>
  dplyr::filter(region_type == "Global", year == 2023, cause_short == "All CKD",
                measure_std %in% c("Prevalence", "Deaths"), sex != "Both") |>
  dplyr::mutate(age_group = factor(age_group, levels = c("65-69", "70-74", "75-79", "80-84", "85+")))

# 对 Prevalence (百万级) 和 Deaths (十万级) 分开做独立比例尺，用两个小图拼合以保持双轴精确
make_p1a_sub <- function(meas, bar_div, bar_unit, title_txt) {
  sub <- p1a_df |> dplyr::filter(measure_std == meas)
  sc  <- max(sub$cases) / max(sub$crude_rate)
  ggplot2::ggplot(sub, ggplot2::aes(x = age_group)) +
    ggplot2::geom_col(ggplot2::aes(y = cases / bar_div, fill = sex), position = "dodge", alpha = 0.85, width = 0.66) +
    ggplot2::geom_line(ggplot2::aes(y = (crude_rate * sc) / bar_div, color = sex, group = sex), linewidth = 1.05) +
    ggplot2::geom_point(ggplot2::aes(y = (crude_rate * sc) / bar_div, color = sex), size = 2.1) +
    ggplot2::scale_y_continuous(
      name = paste0("Number (", bar_unit, ")"),
      sec.axis = ggplot2::sec_axis(~ . * bar_div / sc, name = "Rate (per 100,000)")
    ) +
    ggplot2::scale_fill_manual(values = c("Male" = "#2B6CB0", "Female" = "#E53E3E")) +
    ggplot2::scale_color_manual(values = c("Male" = "#1A365D", "Female" = "#9B2C2C")) +
    ggplot2::labs(x = "Age group (years)", fill = "Count (Bar)", color = "Rate (Line)", title = title_txt) +
    theme_pub_kidney()
}

p1a <- (make_p1a_sub("Prevalence", 1e6, "millions", "A1. Global elderly CKD prevalence (2023)") |
        make_p1a_sub("Deaths",     1e3, "thousands", "A2. Global elderly CKD deaths (2023)")) +
  patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")

# Fig 1B: 5 大病因男女 ASPR / ASMR 镜像对比
p1b_df <- asr_2a |>
  dplyr::filter(region_type == "Global", year == 2023, cause_short != "All CKD",
                sex != "Both", measure_std %in% c("Prevalence", "Deaths")) |>
  dplyr::mutate(
    measure_lbl = dplyr::recode(measure_std, "Prevalence" = "ASPR (per 100,000)", "Deaths" = "ASMR (per 100,000)"),
    val_plot    = dplyr::if_else(sex == "Male", -asr_65plus, asr_65plus)
  )

p1b <- ggplot2::ggplot(p1b_df, ggplot2::aes(x = stats::reorder(cause_short, asr_65plus), y = val_plot, fill = sex)) +
  ggplot2::geom_col(width = 0.65, alpha = 0.9) +
  ggplot2::geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  ggplot2::coord_flip() +
  ggplot2::facet_wrap(~ measure_lbl, scales = "free_x") +
  ggplot2::scale_y_continuous(labels = function(x) format(abs(x), big.mark = ",")) +
  ggplot2::scale_fill_manual(values = c("Male" = "#2B6CB0", "Female" = "#E53E3E")) +
  ggplot2::labs(x = NULL, y = "Left: Male | Right: Female", fill = "Sex",
                title = "B. Etiologic subtypes by sex (Global, 2023)") +
  theme_pub_kidney()

# Fig 1C: 65-69 至 85+ 内部 5 病因构成比迁移堆叠图
p1c_df <- gbd2a_5age |>
  dplyr::filter(region_type == "Global", year == 2023, cause_short != "All CKD",
                sex != "Both", measure_std %in% c("Prevalence", "Deaths")) |>
  dplyr::group_by(sex, age_group, measure_std) |>
  dplyr::mutate(pct = (cases / sum(cases)) * 100) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    age_group = factor(age_group, levels = c("65-69", "70-74", "75-79", "80-84", "85+")),
    cause_short = factor(cause_short, levels = c("T2DM nephropathy", "Hypertensive nephropathy",
                                                 "Glomerulonephritis", "T1DM nephropathy", "Other/unspecified CKD"))
  )

p1c <- ggplot2::ggplot(p1c_df, ggplot2::aes(x = age_group, y = pct, fill = cause_short)) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::facet_grid(measure_std ~ sex) +
  ggplot2::scale_fill_manual(values = c(
    "T2DM nephropathy" = "#D62728", "Hypertensive nephropathy" = "#1F77B4",
    "Glomerulonephritis" = "#2CA02C", "T1DM nephropathy" = "#FF7F0E", "Other/unspecified CKD" = "#9467BD"
  )) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2)) +
  ggplot2::labs(x = "Age group (years)", y = "Proportion (%)", fill = "Etiology",
                title = "C. Within-elderly shift in CKD etiology spectrum (2023)") +
  theme_pub_kidney()

fig1 <- p1a / (p1b | p1c) + patchwork::plot_layout(heights = c(0.95, 1.15))
save_pub_plot(fig1, "Fig1_Elderly_CKD_Age_Sex_Etiology_2023", width = 14.5, height = 10.5)

# ==============================================================================
# 7. Fig 2（27 区域对比与排名热图）& Table_Regional_27_CKD_2023.csv
# ==============================================================================
reg27_2023 <- asr_2a |>
  dplyr::filter(region_type %in% c("WHO region", "GBD region"), year == 2023,
                measure_std %in% c("Prevalence", "Deaths", "DALYs", "YLDs"))

reg27_wide <- reg27_2023 |>
  dplyr::filter(sex == "Both") |>
  dplyr::select(region_type, location_std, cause_short, measure_std, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = measure_std, values_from = c(total_cases, asr_65plus)) |>
  calc_ratio_indicator("asr_65plus_Deaths", "asr_65plus_Prevalence", "MPR") |>
  calc_ratio_indicator("total_cases_YLDs", "total_cases_DALYs", "YLD_DALY_ratio")

readr::write_csv(reg27_wide, file.path(tbl_dir, "Table_Regional_27_CKD_2023.csv"))

# 统一 27 区域的 Y 轴排序（按 All CKD ASMR 从低到高，使 2A/2B/2C 严格对齐）
reg_order <- reg27_wide |>
  dplyr::filter(cause_short == "All CKD") |>
  dplyr::arrange(asr_65plus_Deaths) |>
  dplyr::pull(location_std)

p2a_df <- reg27_wide |>
  dplyr::filter(cause_short == "All CKD") |>
  dplyr::mutate(location_std = factor(location_std, levels = reg_order))

p2a <- ggplot2::ggplot(p2a_df) +
  ggplot2::geom_col(ggplot2::aes(x = location_std, y = -asr_65plus_Prevalence / 100, fill = "ASPR (÷100)"), width = 0.7) +
  ggplot2::geom_col(ggplot2::aes(x = location_std, y = asr_65plus_Deaths, fill = "ASMR"), width = 0.7) +
  ggplot2::geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  ggplot2::coord_flip() +
  ggplot2::facet_grid(region_type ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_y_continuous(labels = function(x) abs(x)) +
  ggplot2::scale_fill_manual(values = c("ASPR (÷100)" = "#3182CE", "ASMR" = "#E53E3E")) +
  ggplot2::labs(x = NULL, y = "Left: ASPR ÷ 100 (/100k) | Right: ASMR (/100k)", fill = NULL,
                title = "A. Regional elderly CKD ASPR and ASMR (2023)") +
  theme_pub_kidney()

p2b_df <- reg27_2023 |>
  dplyr::filter(sex == "Both", cause_short != "All CKD", measure_std == "Deaths") |>
  dplyr::group_by(region_type, location_std) |>
  dplyr::mutate(pct = (total_cases / sum(total_cases)) * 100) |>
  dplyr::ungroup() |>
  dplyr::mutate(location_std = factor(location_std, levels = reg_order))

p2b <- ggplot2::ggplot(p2b_df, ggplot2::aes(x = location_std, y = pct, fill = cause_short)) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::coord_flip() +
  ggplot2::facet_grid(region_type ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_fill_manual(values = c(
    "T2DM nephropathy" = "#D62728", "Hypertensive nephropathy" = "#1F77B4",
    "Glomerulonephritis" = "#2CA02C", "T1DM nephropathy" = "#FF7F0E", "Other/unspecified CKD" = "#9467BD"
  )) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2)) +
  ggplot2::labs(x = NULL, y = "Proportion of CKD deaths (%)", fill = "Etiology",
                title = "B. Etiology share of CKD deaths (2023)") +
  theme_pub_kidney() +
  ggplot2::theme(axis.text.y = ggplot2::element_blank())

p2c_df <- reg27_2023 |>
  dplyr::filter(sex == "Both", cause_short != "All CKD", measure_std == "Deaths") |>
  dplyr::group_by(region_type, location_std) |>
  dplyr::mutate(rk = rank(-asr_65plus, ties.method = "first")) |>
  dplyr::ungroup() |>
  dplyr::mutate(location_std = factor(location_std, levels = reg_order))

p2c <- ggplot2::ggplot(p2c_df, ggplot2::aes(x = cause_short, y = location_std, fill = factor(rk))) +
  ggplot2::geom_tile(color = "white", linewidth = 0.4) +
  ggplot2::geom_text(ggplot2::aes(label = rk), size = 3, fontface = "bold") +
  ggplot2::facet_grid(region_type ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_fill_brewer(palette = "YlOrRd", direction = -1) +
  ggplot2::labs(x = NULL, y = NULL, fill = "ASMR Rank",
                title = "C. Regional ASMR rank by etiology") +
  theme_pub_kidney() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
    axis.text.y = ggplot2::element_blank(),
    legend.position = "none"
  )

fig2 <- (p2a | p2b | p2c) + patchwork::plot_layout(widths = c(1.25, 1, 0.85))
save_pub_plot(fig2, "Fig2_Regional_CKD_Burden_Heatmap_2023", width = 16, height = 10.5)

# ==============================================================================
# 8. Fig 3（204 国四联地图）& Fig 4（HDI + ISN-GKHA 公平性）
# ==============================================================================
c204_all <- asr_2a |>
  dplyr::filter(region_type == "Country", year == 2023, sex == "Both", cause_short == "All CKD",
                measure_std %in% c("Prevalence", "Deaths", "DALYs", "YLDs")) |>
  dplyr::select(location_name, iso3, measure_std, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = measure_std, values_from = c(total_cases, asr_65plus)) |>
  calc_ratio_indicator("asr_65plus_Deaths", "asr_65plus_Prevalence", "MPR") |>
  calc_ratio_indicator("total_cases_YLDs", "total_cases_DALYs", "YLD_DALY_ratio")

c204_lead_prev <- asr_2a |>
  dplyr::filter(region_type == "Country", year == 2023, sex == "Both",
                cause_short != "All CKD", measure_std == "Prevalence") |>
  dplyr::group_by(iso3) |>
  dplyr::slice_max(order_by = asr_65plus, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(iso3, leading_prevalence_etiology = cause_short)

c204_lead_death <- asr_2a |>
  dplyr::filter(region_type == "Country", year == 2023, sex == "Both",
                cause_short != "All CKD", measure_std == "Deaths") |>
  dplyr::group_by(iso3) |>
  dplyr::slice_max(order_by = asr_65plus, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(iso3, leading_death_etiology = cause_short)

country_204 <- c204_all |>
  dplyr::left_join(c204_lead_prev, by = "iso3") |>
  dplyr::left_join(c204_lead_death, by = "iso3") |>
  dplyr::left_join(hdi_df |> dplyr::select(iso3, hdi, hdi_group), by = "iso3") |>
  dplyr::left_join(gkha_df, by = "iso3") |>
  dplyr::mutate(
    krt_funding_tier = dplyr::case_when(
      public_funding_krt_hd == "Publicly funded (fully)" ~ "Full public",
      public_funding_krt_hd == "Publicly funded with partial fees" ~ "Partial public",
      public_funding_krt_hd == "Mixed funding systems" ~ "Mixed",
      public_funding_krt_hd %in% c("Privately funded out-of-pocket", "Privately funded via health insurance", "Other funding systems") ~ "Private/OOP/Other",
      TRUE ~ NA_character_
    ),
    krt_funding_tier = factor(krt_funding_tier, levels = c("Full public", "Partial public", "Mixed", "Private/OOP/Other"))
  )

readr::write_csv(country_204, file.path(tbl_dir, "Table_Country_204_CKD_GKHA_2023.csv"))

# Fig 3 四联地图
world_sf <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
  dplyr::filter(continent != "Antarctica") |>
  dplyr::mutate(iso3_clean = dplyr::case_when(
    !is.na(iso_a3) & iso_a3 != "-99" ~ iso_a3,
    !is.na(adm0_a3) & adm0_a3 != "-99" ~ adm0_a3,
    TRUE ~ NA_character_
  ))

map_p1 <- world_sf |> dplyr::left_join(country_204, by = c("iso3_clean" = "iso3"))

m3a <- ggplot2::ggplot(map_p1) +
  ggplot2::geom_sf(ggplot2::aes(fill = asr_65plus_Prevalence), color = "grey45", linewidth = 0.1) +
  viridis::scale_fill_viridis(
    option = "D", na.value = "grey90", name = "ASPR (/100k)",
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ggplot2::coord_sf(expand = FALSE) + ggplot2::labs(title = "A. Elderly CKD ASPR (2023)") +
  ggplot2::theme_void(base_size = 10) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
                 legend.position = "bottom", legend.key.width = grid::unit(1.4, "cm"))

m3b <- ggplot2::ggplot(map_p1) +
  ggplot2::geom_sf(ggplot2::aes(fill = asr_65plus_Deaths), color = "grey45", linewidth = 0.1) +
  viridis::scale_fill_viridis(option = "C", na.value = "grey90", name = "ASMR (/100k)") +
  ggplot2::coord_sf(expand = FALSE) + ggplot2::labs(title = "B. Elderly CKD ASMR (2023)") +
  ggplot2::theme_void(base_size = 10) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
                 legend.position = "bottom", legend.key.width = grid::unit(1.4, "cm"))

etio_cols <- c("T2DM nephropathy" = "#D62728", "Hypertensive nephropathy" = "#1F77B4",
               "Glomerulonephritis" = "#2CA02C", "T1DM nephropathy" = "#FF7F0E", "Other/unspecified CKD" = "#9467BD")

m3c <- ggplot2::ggplot(map_p1) +
  ggplot2::geom_sf(ggplot2::aes(fill = leading_prevalence_etiology), color = "grey45", linewidth = 0.1) +
  ggplot2::scale_fill_manual(values = etio_cols, na.value = "grey90", name = "Leading etiology") +
  ggplot2::coord_sf(expand = FALSE) + ggplot2::labs(title = "C. Leading CKD etiology by ASPR (2023)") +
  ggplot2::theme_void(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5), legend.position = "bottom")

m3d <- ggplot2::ggplot(map_p1) +
  ggplot2::geom_sf(ggplot2::aes(fill = leading_death_etiology), color = "grey45", linewidth = 0.1) +
  ggplot2::scale_fill_manual(values = etio_cols, na.value = "grey90", name = "Leading etiology") +
  ggplot2::coord_sf(expand = FALSE) + ggplot2::labs(title = "D. Leading CKD etiology by ASMR (2023)") +
  ggplot2::theme_void(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5), legend.position = "bottom")

fig3 <- (m3a | m3b) / (m3c | m3d)
save_pub_plot(fig3, "Fig3_Global_Maps_204_Countries_CKD_2023", width = 15, height = 10.5)

# Fig 4: HDI 三联 + ISN-GKHA 资源公平性三联
c_hdi <- country_204 |> dplyr::filter(!is.na(hdi), !is.na(hdi_group)) |>
  dplyr::mutate(hdi_group = factor(hdi_group, levels = c("Low", "Medium", "High", "Very high")))

p4a <- (
  plot_hdi_loess(c_hdi, "hdi", "asr_65plus_Prevalence", "hdi_group", y_lab = "ASPR per 100,000 (65+)", title = "A1. ASPR vs. HDI") |
  plot_hdi_loess(c_hdi, "hdi", "asr_65plus_Deaths",     "hdi_group", y_lab = "ASMR per 100,000 (65+)", title = "A2. ASMR vs. HDI") |
  plot_hdi_loess(c_hdi, "hdi", "MPR",                   "hdi_group", y_lab = "MPR (ASMR / ASPR)",      title = "A3. MPR vs. HDI")
) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")

c_gkha_neph <- country_204 |> dplyr::filter(!is.na(nephrologist_pmp)) |>
  dplyr::mutate(log_neph = log10(nephrologist_pmp + 0.1))
c_gkha_hd <- country_204 |> dplyr::filter(!is.na(hd_centers_pmp)) |>
  dplyr::mutate(log_hd = log10(hd_centers_pmp + 0.1))
c_gkha_krt <- country_204 |> dplyr::filter(!is.na(krt_funding_tier), !is.na(YLD_DALY_ratio))

kw_res <- stats::kruskal.test(YLD_DALY_ratio ~ krt_funding_tier, data = c_gkha_krt)
kw_lbl <- ifelse(kw_res$p.value < 0.001, "Kruskal-Wallis P < 0.001", sprintf("Kruskal-Wallis P = %.3f", kw_res$p.value))

p4b1 <- plot_hdi_loess(c_gkha_neph, "log_neph", "MPR", "hdi_group",
                       x_lab = "log10(Nephrologists PMP + 0.1)", y_lab = "Elderly CKD MPR",
                       title = "B1. MPR vs. Nephrologist Density")
p4b2 <- plot_hdi_loess(c_gkha_hd,   "log_hd",   "MPR", "hdi_group",
                       x_lab = "log10(HD centers PMP + 0.1)", y_lab = "Elderly CKD MPR",
                       title = "B2. MPR vs. HD Center Density")
p4b3 <- ggplot2::ggplot(c_gkha_krt, ggplot2::aes(x = krt_funding_tier, y = YLD_DALY_ratio * 100, fill = krt_funding_tier)) +
  ggplot2::geom_boxplot(alpha = 0.85, outlier.size = 1.2, show.legend = FALSE) +
  ggplot2::annotate("text", x = Inf, y = Inf, label = kw_lbl, hjust = 1.1, vjust = 1.5, size = 3.5, fontface = "bold") +
  ggplot2::scale_fill_brewer(palette = "Blues", direction = -1) +
  ggplot2::labs(x = "Public HD funding (ISN-GKHA 2023)", y = "YLD / DALY share (%)",
                title = "B3. Non-fatal Burden Share vs. KRT Funding") +
  theme_pub_kidney() +
  ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))

p4b <- (p4b1 | p4b2 | p4b3) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
fig4 <- p4a / p4b
save_pub_plot(fig4, "Fig4_HDI_and_ISN_GKHA_Disparities_2023", width = 14.5, height = 10)

# 相关性数值存档
cor_p1 <- list(
  aspr_hdi = stats::cor.test(c_hdi$hdi, c_hdi$asr_65plus_Prevalence, method = "spearman", exact = FALSE),
  asmr_hdi = stats::cor.test(c_hdi$hdi, c_hdi$asr_65plus_Deaths,     method = "spearman", exact = FALSE),
  mpr_hdi  = stats::cor.test(c_hdi$hdi, c_hdi$MPR,                   method = "spearman", exact = FALSE),
  mpr_neph = stats::cor.test(c_gkha_neph$nephrologist_pmp, c_gkha_neph$MPR, method = "spearman", exact = FALSE),
  mpr_hd   = stats::cor.test(c_gkha_hd$hd_centers_pmp,     c_gkha_hd$MPR,   method = "spearman", exact = FALSE)
)

# ==============================================================================
# 9. Fig 5：1990-2023 趋势 (APC)、Das Gupta 分解、7 项风险演变 (2B)
# ==============================================================================
trend_locs <- c("Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
                "WHO Europe", "WHO South-East Asia", "WHO Western Pacific",
                "China", "India", "United States of America")
full_series_locs <- c("Global", "China", "India", "United States of America")

apc_2000 <- asr_2a |>
  dplyr::filter(
    (location_std %in% full_series_locs) | (location_std %in% trend_locs & cause_short == "All CKD"),
    year >= 2000,
    measure_std %in% c("Prevalence", "Deaths", "DALYs")
  ) |>
  calc_apc_loglinear(group_cols = c("location_std", "sex", "cause_name", "cause_short", "measure_std"),
                     year_col = "year", value_col = "asr_65plus")

pct_2000 <- asr_2a |>
  dplyr::filter(
    (location_std %in% full_series_locs) | (location_std %in% trend_locs & cause_short == "All CKD"),
    year %in% c(2000, 2023),
    measure_std %in% c("Prevalence", "Deaths", "DALYs")
  ) |>
  dplyr::select(location_std, sex, cause_short, measure_std, year, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = year, values_from = c(total_cases, asr_65plus)) |>
  dplyr::mutate(cases_pct_change_2000_2023 = ((total_cases_2023 - total_cases_2000) / total_cases_2000) * 100)

apc_out <- apc_2000 |> dplyr::left_join(pct_2000, by = c("location_std", "sex", "cause_short", "measure_std"))
readr::write_csv(apc_out, file.path(tbl_dir, "Table_APC_2000_2023_CKD.csv"))

# Das Gupta 分解 (2000 -> 2023)：仅对完整覆盖 2000 与 2023 双截面的 (地点 × 病因) 组合执行
decomp_res <- gbd2a_5age |>
  dplyr::filter(
    (location_std %in% full_series_locs) | (location_std %in% trend_locs & cause_short == "All CKD"),
    measure_std %in% c("Prevalence", "Deaths", "DALYs")
  ) |>
  run_das_gupta_decomposition(
    group_cols = c("location_std", "sex", "cause_name", "cause_short", "measure_std"),
    t1 = 2000, t2 = 2023,
    year_col = "year", age_col = "age_group", cases_col = "cases", pop_col = "population"
  )
stopifnot(max(abs(decomp_res$residual_error)) < 1e-6)
readr::write_csv(decomp_res, file.path(tbl_dir, "Table_DasGupta_Decomposition_CKD_2000_2023.csv"))

# 2B 归因风险处理（保留负值，仅对全正序列算对数线性 APC）
clean_2b <- raw_2b |>
  dplyr::mutate(
    measure_std = dplyr::recode(measure_name, "DALYs (Disability-Adjusted Life Years)" = "DALYs", "Deaths" = "Deaths"),
    location_std = standardize_who_region(location_name),
    age_raw = stringr::str_remove(age_name, " years$")
  ) |>
  dplyr::filter(metric_name == "Number") |>
  dplyr::select(location_name, location_std, year, sex = sex_name, age_raw,
                measure_std, risk = rei_name, cases = val) |>
  dplyr::left_join(gbd_pop_age7, by = c("location_name", "location_std", "year", "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(location_name, location_std, year, sex, age_group, measure_std, risk) |>
  dplyr::summarise(cases = sum(cases, na.rm = TRUE), population = sum(population, na.rm = TRUE), .groups = "drop")

asr_2b <- clean_2b |>
  calc_truncated_asr(
    group_cols = c("location_std", "sex", "year", "measure_std", "risk"),
    weights_df = get_segi_doll_weights_65plus(),
    rate_col   = NULL, cases_col = "cases", pop_col = "population"
  )

# 筛选 2000-2023 全正值序列算 APC，含负值序列标注
pos_2b_keys <- asr_2b |>
  dplyr::filter(year >= 2000) |>
  dplyr::group_by(location_std, sex, measure_std, risk) |>
  dplyr::summarise(all_pos = all(asr_65plus > 0, na.rm = TRUE), .groups = "drop")

apc_2b <- asr_2b |>
  dplyr::inner_join(pos_2b_keys |> dplyr::filter(all_pos), by = c("location_std", "sex", "measure_std", "risk")) |>
  dplyr::filter(year >= 2000) |>
  calc_apc_loglinear(group_cols = c("location_std", "sex", "measure_std", "risk"),
                     year_col = "year", value_col = "asr_65plus")

risk_2023_tbl <- asr_2b |>
  dplyr::filter(year == 2023) |>
  dplyr::left_join(pos_2b_keys, by = c("location_std", "sex", "measure_std", "risk")) |>
  dplyr::left_join(apc_2b, by = c("location_std", "sex", "measure_std", "risk")) |>
  dplyr::mutate(trend_label = dplyr::if_else(!all_pos, "Includes negative values (skip log-APC)", trend_label))
readr::write_csv(risk_2023_tbl, file.path(tbl_dir, "Table_Risk_Factors_CKD_2023.csv"))

# 绘图 Fig 5
make_p5a <- function(meas, div_num, unit_lbl, title_txt) {
  d <- asr_2a |> dplyr::filter(region_type == "Global", cause_short == "All CKD", measure_std == meas)
  sc <- max(d$total_cases[d$sex == "Both"]) / max(d$asr_65plus)
  ggplot2::ggplot(d, ggplot2::aes(x = year)) +
    ggplot2::geom_col(data = d |> dplyr::filter(sex == "Both"), ggplot2::aes(y = total_cases / div_num), fill = "grey82", width = 0.7) +
    ggplot2::geom_line(ggplot2::aes(y = (asr_65plus * sc) / div_num, color = sex), linewidth = 1.05) +
    ggplot2::scale_y_continuous(
      name = paste0("Both-sex count (", unit_lbl, ")"),
      sec.axis = ggplot2::sec_axis(~ . * div_num / sc, name = "Truncated ASR (/100,000)")
    ) +
    ggplot2::scale_color_manual(values = c("Both" = "#1A202C", "Male" = "#2B6CB0", "Female" = "#E53E3E")) +
    ggplot2::labs(x = "Year", color = "ASR (Line)", title = title_txt) +
    theme_pub_kidney()
}
p5a <- (make_p5a("Prevalence", 1e6, "millions", "A1. Global elderly CKD prevalence (1990-2023)") |
        make_p5a("Deaths",     1e3, "thousands", "A2. Global elderly CKD deaths (1990-2023)")) +
  patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")

p5b_df <- apc_2000 |>
  dplyr::filter(location_std %in% c("Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
                                    "WHO Europe", "WHO South-East Asia", "WHO Western Pacific"),
                sex == "Both", cause_short == "All CKD", measure_std %in% c("Prevalence", "Deaths"))
p5b <- ggplot2::ggplot(p5b_df, ggplot2::aes(x = stats::reorder(location_std, APC), y = APC, fill = trend_label)) +
  ggplot2::geom_col(width = 0.65) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::coord_flip() +
  ggplot2::facet_wrap(~ measure_std, scales = "free_x") +
  ggplot2::scale_fill_manual(values = c("Increasing" = "#C53030", "Decreasing" = "#2B6CB0", "Stable" = "#A0AEC0")) +
  ggplot2::labs(x = NULL, y = "APC (%, 2000-2023)", fill = "Trend",
                title = "B. Global and WHO regional APC of elderly CKD (2000-2023)") +
  theme_pub_kidney()

p5c1 <- decomp_res |>
  dplyr::filter(location_std %in% c("Global", "China", "India", "United States of America"),
                sex == "Both", cause_short == "All CKD", measure_std == "Deaths") |>
  plot_decomposition(x_col = "location_std", title = "C1. Das Gupta decomposition of CKD deaths (2000-2023)") +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2), shape = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::theme(legend.box = "vertical")

p5c2 <- asr_2b |>
  dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths") |>
  ggplot2::ggplot(ggplot2::aes(x = year, y = asr_65plus, color = risk)) +
  ggplot2::geom_line(linewidth = 1.0) +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 3)) +
  ggplot2::labs(x = "Year", y = "Attributable ASMR (/100,000)", color = "Risk factor",
                title = "C2. Global CKD risk-attributable ASMR (1990-2023)") +
  theme_pub_kidney()

fig5 <- p5a / p5b / (p5c1 | p5c2) + patchwork::plot_layout(heights = c(0.95, 0.95, 1.15))
save_pub_plot(fig5, "Fig5_Trends_Decomposition_Risks_CKD_2000_2023", width = 14.8, height = 14.2)

# ==============================================================================
# 10. 5 模型竞技 + 滚动验证 + COVID 敏感性 + 2050 双情景预测 (Fig 6)
# ==============================================================================
ts_global_bench <- asr_2a |>
  dplyr::filter(region_type == "Global", cause_short == "All CKD",
                measure_std %in% c("Prevalence", "Deaths")) |>
  dplyr::select(sex, measure_std, year, total_cases)

bm <- benchmark_five_models(
  ts_global_bench, group_cols = c("sex", "measure_std"),
  year_col = "year", value_col = "total_cases",
  train_end = 2018, test_years = 2019:2023
)
readr::write_csv(bm$model_ranking_table, file.path(tbl_dir, "TableS2_Five_Model_Benchmark_CKD.csv"))
best_mod <- bm$best_model
message("[方案一 5 模型胜出]: ", best_mod)

rolling_tbl <- ts_global_bench |>
  dplyr::group_by(sex, measure_std) |>
  dplyr::group_modify(~ run_rolling_origin_validation(
    .x |> dplyr::rename(y = total_cases), model_name = best_mod, origins = c(2014, 2016, 2018), horizon = 5
  )) |>
  dplyr::ungroup()
readr::write_csv(rolling_tbl, file.path(tbl_dir, "TableS5_Rolling_Origin_Validation_CKD.csv"))

# 批量预测：Global (6 病因) + 6 WHO (All CKD) + 中印美 (All CKD)
ts_fc_all <- asr_2a |>
  dplyr::filter(
    (region_type == "Global") |
    (location_std %in% setdiff(trend_locs, "Global") & cause_short == "All CKD"),
    measure_std %in% c("Prevalence", "Deaths")
  ) |>
  dplyr::select(location_std, sex, cause_short, measure_std, year, total_cases)

fc_gbd_2050 <- forecast_to_2050_with_sensitivity(
  ts_fc_all,
  group_cols = c("location_std", "sex", "cause_short", "measure_std"),
  year_col = "year", value_col = "total_cases",
  model_name = best_mod, target_end = 2050, covid_years = 2019:2021
)
readr::write_csv(fc_gbd_2050, file.path(tbl_dir, "TableS7_CKD_2050_Forecast_COVID_Sensitivity.csv"))

# UN WPP 2024 纯人口学情景预测 (Global 6 病因 + 中印美 All CKD)
base_2023_global <- gbd2a_5age |>
  dplyr::filter(region_type == "Global", year == 2023,
                measure_std %in% c("Prevalence", "Deaths")) |>
  dplyr::mutate(baseline_rate_per_100k = (cases / population) * 1e5) |>
  dplyr::select(location = location_std, sex, cause_short, measure_std, age_group, baseline_rate_per_100k)

fc_demo_global <- run_demographic_projection(
  baseline_rates_df = base_2023_global,
  un_pop_proj_df    = un_pop |> dplyr::filter(location == "Global", year >= 2024, year <= 2050),
  join_cols         = c("location", "sex", "age_group"),
  summary_cols      = c("location", "sex", "cause_short", "measure_std", "year")
)

base_2023_nat <- gbd2a_5age |>
  dplyr::filter(region_type == "Country", year == 2023, cause_short == "All CKD",
                measure_std %in% c("Prevalence", "Deaths")) |>
  dplyr::mutate(baseline_rate_per_100k = (cases / population) * 1e5) |>
  dplyr::select(iso3, sex, cause_short, measure_std, age_group, baseline_rate_per_100k)

fc_demo_nat <- run_demographic_projection(
  baseline_rates_df = base_2023_nat,
  un_pop_proj_df    = un_pop |> dplyr::filter(!is.na(iso3), iso3 != "", year >= 2024, year <= 2050),
  join_cols         = c("iso3", "sex", "age_group"),
  summary_cols      = c("location", "iso3", "sex", "cause_short", "measure_std", "year")
)

fc_demo_all <- dplyr::bind_rows(fc_demo_global |> dplyr::mutate(iso3 = "GLOBAL"), fc_demo_nat)
readr::write_csv(fc_demo_all, file.path(tbl_dir, "TableS8_CKD_2050_Demographic_Projection.csv"))

# Fig 6: 双情景折线 (Global Deaths & Prevalence) + 2050 增幅对比
make_p6a <- function(meas, div_num, unit_lbl, title_txt) {
  d_demo <- fc_demo_global |> dplyr::filter(cause_short == "All CKD", measure_std == meas)
  d_gbd  <- fc_gbd_2050    |> dplyr::filter(location_std == "Global", cause_short == "All CKD", measure_std == meas)
  ymax   <- max(c(d_demo$projected_cases, d_gbd$upper_95), na.rm = TRUE) / div_num * 1.06

  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = d_gbd, ggplot2::aes(x = year, ymin = lower_95 / div_num, ymax = upper_95 / div_num, fill = sex),
                         alpha = 0.14, show.legend = FALSE) +
    ggplot2::geom_line(data = d_gbd, ggplot2::aes(x = year, y = pred / div_num, color = sex, linetype = paste0(best_mod, " trend")),
                       linewidth = 1.05) +
    ggplot2::geom_line(data = d_demo, ggplot2::aes(x = year, y = projected_cases / div_num, color = sex, linetype = "UN demographic"),
                       linewidth = 1.05) +
    ggplot2::scale_y_continuous(limits = c(0, ymax)) +
    ggplot2::scale_color_manual(values = c("Both" = "#1A202C", "Male" = "#2B6CB0", "Female" = "#E53E3E")) +
    ggplot2::scale_fill_manual(values = c("Both" = "#718096", "Male" = "#63B3ED", "Female" = "#FEB2B2")) +
    ggplot2::labs(x = "Year", y = paste0("Projected count (", unit_lbl, ")"), color = "Sex", linetype = "Scenario", title = title_txt) +
    theme_pub_kidney()
}

p6a <- (make_p6a("Prevalence", 1e6, "millions", "A1. Global elderly CKD prevalence to 2050") |
        make_p6a("Deaths",     1e6, "millions", "A2. Global elderly CKD deaths to 2050")) +
  patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")

base_2023_fc <- asr_2a |>
  dplyr::filter((region_type == "Global" & cause_short != "All CKD") |
                (location_std %in% setdiff(trend_locs, "Global") & cause_short == "All CKD"),
                year == 2023, sex == "Both", measure_std %in% c("Prevalence", "Deaths")) |>
  dplyr::mutate(item_lbl = dplyr::if_else(region_type == "Global", paste0("Global: ", cause_short), location_std)) |>
  dplyr::select(location_std, cause_short, measure_std, item_lbl, cases_2023 = total_cases)

p6b_df <- fc_gbd_2050 |>
  dplyr::filter(year == 2050, sex == "Both") |>
  dplyr::inner_join(base_2023_fc, by = c("location_std", "cause_short", "measure_std")) |>
  dplyr::mutate(pct_growth = ((pred - cases_2023) / cases_2023) * 100)

p6b <- ggplot2::ggplot(p6b_df, ggplot2::aes(x = stats::reorder(item_lbl, pct_growth), y = pct_growth, fill = measure_std)) +
  ggplot2::geom_col(position = "dodge", width = 0.7) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("Prevalence" = "#3182CE", "Deaths" = "#E53E3E")) +
  ggplot2::labs(x = NULL, y = "Projected growth from 2023 to 2050 (%)", fill = "Measure",
                title = paste0("B. Projected percentage increase by 2050 across etiologies & regions (", best_mod, ")")) +
  theme_pub_kidney()

fig6 <- p6a / p6b + patchwork::plot_layout(heights = c(1, 1.15))
save_pub_plot(fig6, "Fig6_Dual_Scenario_Projections_CKD_2050", width = 13.5, height = 11)

# ==============================================================================
# 11. 生成方案一核心结果汇总文档 Proposal1_Results_Summary.md
# ==============================================================================
g_all_b <- asr_2a |> dplyr::filter(region_type == "Global", year == 2023, sex == "Both", cause_short == "All CKD")
sh_b    <- share_df |> dplyr::filter(sex == "Both")

get_val <- function(df, m, col) df[[col]][df$measure_std == m][1]

fc_demo_2050 <- fc_demo_global |> dplyr::filter(sex == "Both", cause_short == "All CKD", year == 2050)
fc_gbd_2050_b <- fc_gbd_2050   |> dplyr::filter(location_std == "Global", sex == "Both", cause_short == "All CKD", year == 2050)

g_apc_prev <- apc_2000 |> dplyr::filter(location_std == "Global", sex == "Both", cause_short == "All CKD", measure_std == "Prevalence")
g_apc_mor  <- apc_2000 |> dplyr::filter(location_std == "Global", sex == "Both", cause_short == "All CKD", measure_std == "Deaths")
g_dec_mor  <- decomp_res |> dplyr::filter(location_std == "Global", sex == "Both", cause_short == "All CKD", measure_std == "Deaths")

r_2023_b <- risk_2023_tbl |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths") |>
  dplyr::arrange(dplyr::desc(asr_65plus))

summary_p1 <- c(
  "# 方案一（全球老年 CKD + ISN-GKHA 2023 资源公平性）全量实证结果汇总",
  "",
  sprintf("- 运行时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("- 覆盖范围：204 国 + 6 WHO 区域 + 21 GBD 亚区（1990–2023），成功关联 %d 国 HDI 与 %d 国 ISN-GKHA 肾科资源数据",
          nrow(c_hdi), nrow(c_gkha_neph)),
  "",
  "## 1. 2023 年全球 65+ 老年 CKD 负担及占全年龄比例",
  sprintf("- **患病**：**%s** 例（占全年龄 **%.2f%%**），65+ ASPR = **%.2f**/10万",
          format(round(get_val(g_all_b, "Prevalence", "total_cases")), big.mark = ","),
          sh_b$share_65plus_percent[sh_b$measure == "Prevalence"],
          get_val(g_all_b, "Prevalence", "asr_65plus")),
  sprintf("- **死亡**：**%s** 例（占全年龄 **%.2f%%**），65+ ASMR = **%.2f**/10万",
          format(round(get_val(g_all_b, "Deaths", "total_cases")), big.mark = ","),
          sh_b$share_65plus_percent[sh_b$measure == "Deaths"],
          get_val(g_all_b, "Deaths", "asr_65plus")),
  sprintf("- **DALYs**：**%s** 人年（占全年龄 **%.2f%%**），65+ ASDR = **%.2f**/10万",
          format(round(get_val(g_all_b, "DALYs", "total_cases")), big.mark = ","),
          sh_b$share_65plus_percent[sh_b$measure == "DALYs"],
          get_val(g_all_b, "DALYs", "asr_65plus")),
  "",
  "## 2. HDI 与 ISN-GKHA 2023 肾科医疗资源公平性（Spearman 相关）",
  sprintf("- **ASPR vs. HDI** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_hdi), cor_p1$aspr_hdi$estimate, cor_p1$aspr_hdi$p.value),
  sprintf("- **ASMR vs. HDI** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_hdi), cor_p1$asmr_hdi$estimate, cor_p1$asmr_hdi$p.value),
  sprintf("- **MPR (ASMR/ASPR) vs. HDI** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_hdi), cor_p1$mpr_hdi$estimate, cor_p1$mpr_hdi$p.value),
  sprintf("- **MPR vs. 肾科医师密度 (PMP)** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_gkha_neph), cor_p1$mpr_neph$estimate, cor_p1$mpr_neph$p.value),
  sprintf("- **MPR vs. 血透中心密度 (PMP)** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_gkha_hd), cor_p1$mpr_hd$estimate, cor_p1$mpr_hd$p.value),
  sprintf("- **YLD/DALY 非致死占比 vs. KRT 公共财政报销等级** (n=%d): %s", nrow(c_gkha_krt), kw_lbl),
  "",
  "## 3. 2000–2023 年全球趋势与 Das Gupta 分解",
  sprintf("- **ASPR APC (2000–2023)**：**%.2f%%** (95%% CI: %.2f%% to %.2f%%, %s)",
          g_apc_prev$APC, g_apc_prev$APC_lower, g_apc_prev$APC_upper, g_apc_prev$trend_label),
  sprintf("- **ASMR APC (2000–2023)**：**%.2f%%** (95%% CI: %.2f%% to %.2f%%, %s)",
          g_apc_mor$APC, g_apc_mor$APC_lower, g_apc_mor$APC_upper, g_apc_mor$trend_label),
  sprintf("- **死亡增量分解 (2000→2023)**：净增 **%s** 例（+%.1f%%）；人口增长贡献 **%.1f%%**，内部高龄化贡献 **%.1f%%**，流行病学变化贡献 **%.1f%%**（恒等式最大残差 %.2e）",
          format(round(g_dec_mor$total_change), big.mark = ","), g_dec_mor$pct_change_overall,
          g_dec_mor$pct_contrib_pop_of_change, g_dec_mor$pct_contrib_aging_of_change, g_dec_mor$pct_contrib_epi_of_change,
          max(abs(decomp_res$residual_error))),
  "",
  "## 4. 2023 年全球老年 CKD 归因死亡七大风险（2B）",
  paste0("- **", r_2023_b$risk, "**：ASMR = ", round(r_2023_b$asr_65plus, 2), "/10万（2000–2023 APC = ",
         round(r_2023_b$APC, 2), "%, ", r_2023_b$trend_label, "）"),
  "",
  "## 5. 5 模型竞技选优与 2050 双情景预测",
  sprintf("- **最优模型**：**%s**（见 `TableS2_Five_Model_Benchmark_CKD.csv`）", best_mod),
  sprintf("- **UN WPP 2024 纯人口学情景 2050 预测**：全球 65+ CKD 患病 **%s** 例、死亡 **%s** 例",
          format(round(fc_demo_2050$projected_cases[fc_demo_2050$measure_std == "Prevalence"]), big.mark = ","),
          format(round(fc_demo_2050$projected_cases[fc_demo_2050$measure_std == "Deaths"]), big.mark = ",")),
  sprintf("- **GBD 2023 %s 外推情景 2050 预测**：全球 65+ CKD 患病 **%s** 例（95%% PI: %s–%s；去 COVID 偏差 **%.2f%%**），死亡 **%s** 例（95%% PI: %s–%s；去 COVID 偏差 **%.2f%%**）",
          best_mod,
          format(round(fc_gbd_2050_b$pred[fc_gbd_2050_b$measure_std == "Prevalence"]), big.mark = ","),
          format(round(fc_gbd_2050_b$lower_95[fc_gbd_2050_b$measure_std == "Prevalence"]), big.mark = ","),
          format(round(fc_gbd_2050_b$upper_95[fc_gbd_2050_b$measure_std == "Prevalence"]), big.mark = ","),
          fc_gbd_2050_b$covid_diff_pct[fc_gbd_2050_b$measure_std == "Prevalence"],
          format(round(fc_gbd_2050_b$pred[fc_gbd_2050_b$measure_std == "Deaths"]), big.mark = ","),
          format(round(fc_gbd_2050_b$lower_95[fc_gbd_2050_b$measure_std == "Deaths"]), big.mark = ","),
          format(round(fc_gbd_2050_b$upper_95[fc_gbd_2050_b$measure_std == "Deaths"]), big.mark = ","),
          fc_gbd_2050_b$covid_diff_pct[fc_gbd_2050_b$measure_std == "Deaths"])
)

writeLines(summary_p1, file.path(output_dir, "Proposal1_Results_Summary.md"), useBytes = FALSE)
message("方案一全量流水线执行完毕！结果已保存至: ", normalizePath(output_dir))
