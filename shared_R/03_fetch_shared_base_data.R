# ==============================================================================
# 03_fetch_shared_base_data.R
# 自动下载并清洗三课题共用的三套公共底表，保存至 ../shared_data/：
#   1. undp_hdi_latest.csv       (UNDP HDI 最新版国家级指标与 4 分层)
#   2. who_uhc_index.csv         (WHO GHO OData API: UHC_INDEX_REPORTED)
#   3. un_wpp2024_pop_65plus.csv (UN WPP 2024 1990-2050 老年 5 岁年龄段人口)
# ==============================================================================

shared_dir <- if (dir.exists("shared_R")) "shared_R" else file.path("..", "shared_R")
source(file.path(shared_dir, "00_setup_and_utils.R"), encoding = "UTF-8")
load_required_packages(c("dplyr", "tidyr", "readr", "stringr", "data.table", "jsonlite"))

root_dir   <- if (dir.exists("shared_R")) "." else ".."
out_dir    <- file.path(root_dir, "shared_data")
raw_dir    <- file.path(out_dir, "raw")
dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)

options(timeout = 600)

download_with_fallback <- function(urls, dest_file) {
  if (file.exists(dest_file) && file.info(dest_file)$size > 1000) {
    message("[复用本地缓存] ", dest_file)
    return(TRUE)
  }
  for (u in urls) {
    message("[尝试下载] ", u)
    ok <- tryCatch({
      status <- utils::download.file(u, destfile = dest_file, mode = "wb", quiet = FALSE)
      identical(status, 0L) && file.exists(dest_file) && file.info(dest_file)$size > 1000
    }, error = function(e) {
      message("  下载失败: ", conditionMessage(e))
      FALSE
    })
    if (ok) {
      message("[下载成功] ", dest_file)
      return(TRUE)
    }
    if (file.exists(dest_file)) unlink(dest_file)
  }
  FALSE
}

# ==============================================================================
# 1. UNDP HDI (2025 HDR 主链 -> 2023-24 HDR 备用链)
# ==============================================================================
fetch_undp_hdi <- function() {
  hdi_raw_path <- file.path(raw_dir, "undp_hdi_composite_raw.csv")
  hdi_urls <- c(
    "https://hdr.undp.org/sites/default/files/2025_HDR/HDR25_Composite_indices_complete_time_series.csv",
    "https://hdr.undp.org/sites/default/files/2023-24_HDR/HDR23-24_Composite_indices_complete_time_series.csv"
  )
  if (!download_with_fallback(hdi_urls, hdi_raw_path)) {
    warning("UNDP HDI 自动下载失败，请手动下载放至: ", hdi_raw_path)
    return(invisible(NULL))
  }

  raw <- data.table::fread(hdi_raw_path, encoding = "Latin-1") |> tibble::as_tibble()
  hdi_cols <- grep("^hdi_[0-9]{4}$", names(raw), value = TRUE)
  if (length(hdi_cols) == 0) stop("未在 UNDP CSV 中找到 hdi_YYYY 列。")

  # 选取非缺失国家数最多且年份最新的 hdi_YYYY 列
  years <- as.integer(sub("^hdi_", "", hdi_cols))
  ord <- order(years, decreasing = TRUE)
  latest_col <- NULL
  latest_yr  <- NA_integer_
  for (idx in ord) {
    col_nm <- hdi_cols[idx]
    if (sum(!is.na(raw[[col_nm]])) >= 150) {
      latest_col <- col_nm
      latest_yr  <- years[idx]
      break
    }
  }
  if (is.null(latest_col)) {
    latest_col <- hdi_cols[ord[1]]
    latest_yr  <- years[ord[1]]
  }

  hdi_clean <- raw |>
    dplyr::transmute(
      iso3     = trimws(enc2utf8(as.character(iso3))),
      country  = trimws(enc2utf8(as.character(country))),
      hdi_year = latest_yr,
      hdi      = suppressWarnings(as.numeric(.data[[latest_col]]))
    ) |>
    # 排除区域汇总编码（如 ZZA.VHHD, ZZB 等）及空值
    dplyr::filter(
      !is.na(iso3),
      grepl("^[A-Z]{3}$", iso3),
      !grepl("^ZZ", iso3),
      !is.na(hdi)
    ) |>
    dplyr::mutate(
      hdi_group = dplyr::case_when(
        hdi < 0.550  ~ "Low",
        hdi < 0.700  ~ "Medium",
        hdi < 0.800  ~ "High",
        hdi >= 0.800 ~ "Very high",
        TRUE         ~ NA_character_
      ),
      hdi_group = factor(hdi_group, levels = c("Low", "Medium", "High", "Very high"))
    )

  out_file <- file.path(out_dir, "undp_hdi_latest.csv")
  readr::write_csv(hdi_clean, out_file)
  message(sprintf("[HDI 完成] %d 个国家/地区（年份 %d），范围 [%.3f, %.3f] -> %s",
                  nrow(hdi_clean), latest_yr, min(hdi_clean$hdi), max(hdi_clean$hdi), out_file))
  invisible(hdi_clean)
}

# ==============================================================================
# 2. WHO GHO OData API: UHC Service Coverage Index (UHC_INDEX_REPORTED)
# ==============================================================================
fetch_who_uhc <- function() {
  uhc_raw_path <- file.path(raw_dir, "who_uhc_raw.json")
  uhc_url <- "https://ghoapi.azureedge.net/api/UHC_INDEX_REPORTED"

  if (!download_with_fallback(uhc_url, uhc_raw_path)) {
    warning("WHO UHC OData API 下载失败，请检查网络或手动保存至: ", uhc_raw_path)
    return(invisible(NULL))
  }

  js <- jsonlite::fromJSON(uhc_raw_path, flatten = TRUE)
  if (is.null(js$value) || nrow(js$value) == 0) {
    warning("WHO UHC JSON 返回为空。")
    return(invisible(NULL))
  }

  uhc_clean <- tibble::as_tibble(js$value) |>
    dplyr::filter(SpatialDimType == "COUNTRY", !is.na(NumericValue)) |>
    dplyr::transmute(
      iso3     = trimws(as.character(SpatialDim)),
      uhc_year = as.integer(TimeDim),
      uhc_sci  = as.numeric(NumericValue)
    ) |>
    dplyr::group_by(iso3) |>
    dplyr::slice_max(order_by = uhc_year, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()

  out_file <- file.path(out_dir, "who_uhc_index.csv")
  readr::write_csv(uhc_clean, out_file)
  message(sprintf("[WHO UHC 完成] %d 个国家（最新年份范围 %d-%d，指数范围 [%.1f, %.1f]） -> %s",
                  nrow(uhc_clean), min(uhc_clean$uhc_year), max(uhc_clean$uhc_year),
                  min(uhc_clean$uhc_sci), max(uhc_clean$uhc_sci), out_file))
  invisible(uhc_clean)
}

# ==============================================================================
# 3. UN WPP 2024: 1990-2050 65+ 五岁组人口预测
# ==============================================================================
fetch_un_wpp2024 <- function() {
  wpp_raw_gz  <- file.path(raw_dir, "WPP2024_PopulationByAge5GroupSex_Medium.csv.gz")
  wpp_raw_csv <- file.path(raw_dir, "WPP2024_PopulationByAge5GroupSex_Medium.csv")

  wpp_urls <- c(
    "https://population.un.org/wpp/assets/Excel%20Files/1_Indicator%20(Standard)/CSV_FILES/WPP2024_PopulationByAge5GroupSex_Medium.csv.gz",
    "https://population.un.org/wpp/assets/Excel%20Files/1_Indicator%20(Standard)/CSV_FILES/WPP2024_Population1JanuaryByAge5GroupSex_Medium.csv.gz",
    "https://population.un.org/wpp/Download/Files/1_Indicator%20(Standard)/CSV_FILES/WPP2024_PopulationByAge5GroupSex_Medium.csv.gz"
  )

  target_raw <- NULL
  if (file.exists(wpp_raw_csv) && file.info(wpp_raw_csv)$size > 10000) {
    target_raw <- wpp_raw_csv
  } else if (download_with_fallback(wpp_urls, wpp_raw_gz)) {
    target_raw <- wpp_raw_gz
  } else {
    warning(paste0(
      "UN WPP 2024 大文件直链未能自动获取（常见于 UN CDN 地址调整或超时）。\n",
      "请从 https://population.un.org/wpp/ 下载 CSV 压缩包 WPP2024_PopulationByAge5GroupSex_Medium.csv.gz\n",
      "放入 ", raw_dir, " 后重跑本脚本即可自动清洗。"
    ))
    return(invisible(NULL))
  }

  message("[正在清洗 UN WPP 2024] 读取大文件中（可能需 10-30 秒）...")
  cols_keep <- c("Location", "ISO3_code", "LocTypeName", "Variant", "Time",
                 "AgeGrp", "PopMale", "PopFemale", "PopTotal")
  raw <- data.table::fread(target_raw, select = cols_keep) |> tibble::as_tibble()

  elder_ages_raw <- c("65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95-99", "100+")
  wpp_clean <- raw |>
    dplyr::filter(
      Variant == "Medium",
      Time >= 1990, Time <= 2050,
      AgeGrp %in% elder_ages_raw,
      LocTypeName %in% c("World", "Country/Area", "SDG region", "WHO region", "Income group") | Location == "World"
    ) |>
    dplyr::mutate(
      location = dplyr::if_else(Location == "World", "Global", trimws(as.character(Location))),
      iso3     = dplyr::na_if(trimws(as.character(ISO3_code)), ""),
      age_group = dplyr::if_else(AgeGrp %in% c("85-89", "90-94", "95-99", "100+"), "85+", as.character(AgeGrp)),
      year     = as.integer(Time)
    ) |>
    dplyr::select(location, iso3, year, age_group, Male = PopMale, Female = PopFemale, Both = PopTotal) |>
    tidyr::pivot_longer(cols = c("Male", "Female", "Both"), names_to = "sex", values_to = "pop_thousands") |>
    dplyr::mutate(pop_proj = as.numeric(pop_thousands) * 1000) |>
    dplyr::group_by(location, iso3, sex, age_group, year) |>
    dplyr::summarise(pop_proj = sum(pop_proj, na.rm = TRUE), .groups = "drop")

  out_file <- file.path(out_dir, "un_wpp2024_pop_65plus.csv")
  data.table::fwrite(wpp_clean, out_file)
  message(sprintf("[UN WPP 2024 完成] %d 行，覆盖 %d 个地区，年份 %d-%d -> %s",
                  nrow(wpp_clean), dplyr::n_distinct(wpp_clean$location),
                  min(wpp_clean$year), max(wpp_clean$year), out_file))
  invisible(wpp_clean)
}

# 执行全部下载与清洗
fetch_undp_hdi()
fetch_who_uhc()
fetch_un_wpp2024()
