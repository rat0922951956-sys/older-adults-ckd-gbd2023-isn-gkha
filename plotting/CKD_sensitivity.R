# Independent numerical check of the global CKD prevalence projections, age 65+.
# Run with Rscript --vanilla CKD_sensitivity.R. Only base R and stats are used.
# The input is read relative to this script. No project code is run or modified.
local({
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script <- if (length(script_arg)) sub("^--file=", "", script_arg[1]) else ""
  home <- if (nzchar(script) && file.exists(script)) dirname(script) else "."
  file <- file.path(home, "data", "CKD_sensitivity.csv")
  if (!file.exists(file)) stop("Keep data/CKD_sensitivity.csv beside the script directory.")

  fields <- c("n65_69","n70_74","n75_79","n80_84","n85_89","n90_94","n95plus")
  raw <- read.csv(file, na.strings = c("", "NA"), check.names = FALSE)
  stopifnot(identical(names(raw), c("year", fields, "s7_pred", "s10_pred")),
            identical(raw$year, 1990:2050))
  history <- raw$year <= 2023
  x <- as.matrix(raw[history, fields])
  ref7 <- raw$s7_pred[!history]
  ref10 <- raw$s10_pred[raw$year == 2050]
  stopifnot(all(is.finite(x)), all(x > 0), all(is.na(raw[!history, fields])),
            all(is.na(raw$s7_pred[history])), all(is.finite(ref7)),
            all(is.na(raw$s10_pred[raw$year != 2050])), is.finite(ref10))
  cat(R.version.string, "|", R.version$platform,
      "| long double size:", .Machine$sizeof.longdouble, "bytes\n")

  # Preserve the two summation paths. The 85+ subtotal rounds to a double
  # before the second sum in the main analysis.
  five <- apply(x, 1, function(v) sum(c(v[1:4], sum(v[5:7]))))
  seven <- apply(x, 1, sum)
  delta <- seven - five
  cat("Yearly counts from seven age bands minus counts from five bands:\n")
  print(data.frame(year = raw$year[history], difference = delta)[delta != 0, ],
        digits = 16, row.names = FALSE)
  cat(sprintf("Largest absolute difference: %.16g persons\n", max(abs(delta))))

  # The reference forecasts are never used for fitting. Fixed-order
  # candidates test the numerical explanation without automatic model search.
  fit_candidate <- function(values, q, label) {
    order <- c(1L, 2L, as.integer(q))
    cat(sprintf("\n%s, ARIMA(1,2,%d)\n", label, q))
    tryCatch({
      model <- stats::arima(stats::ts(values, start = 1990, frequency = 1),
                            order = order, method = "CSS-ML")
      projection <- as.numeric(stats::predict(model, n.ahead = 27)$pred)
      cat(sprintf("  Optimiser code: %d, 2050 estimate: %.10f\n",
                  model$code, projection[27]))
      cat(sprintf("  Largest absolute difference from S7, 2024-2050: %.10g\n",
                  max(abs(projection - ref7))))
      cat(sprintf("  Difference from S10 in 2050: %+.10g\n", projection[27]-ref10))
      list(series = projection, status = model$code, error = "")
    }, error = function(e) {
      cat("  Candidate failed:", conditionMessage(e), "\n")
      list(series = rep(NA_real_, 27), status = NA_integer_, error = conditionMessage(e))
    })
  }
  main0 <- fit_candidate(five, 0, "First pool ages 85+")
  main1 <- fit_candidate(five, 1, "First pool ages 85+")
  alt0  <- fit_candidate(seven, 0, "Sum seven age bands directly")
  alt1  <- fit_candidate(seven, 1, "Sum seven age bands directly")
  match7 <- isTRUE(main0$status == 0 && max(abs(main0$series - ref7)) < 0.5)
  match10 <- isTRUE(alt1$status == 0 && abs(alt1$series[27] - ref10) < 0.5)
  cat(sprintf("\nInput references: S7 %.10f, S10 %.10f, difference %+.1f (%+.4f%%)\n",
              ref7[27], ref10, ref10 - ref7[27], 100 * (ref10/ref7[27] - 1)))
  cat("S7 replication (all years, within half a case):", match7, "\n")
  cat("S10 replication (2050, within half a case):", match10, "\n")
  cat("Pooled ARIMA(1,2,1) failed:", nzchar(main1$error), "\n")
  if (!match7 || !match10 || !nzchar(main1$error)) {
    cat("This environment did not reproduce the full reference pattern.\n",
        "Review the printed candidate results and the computational notes.\n", sep = "")
  }
})
