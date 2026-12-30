################################################################################
# 16 STATISTICAL INFERENCE
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Assess the uncertainty in comparisons of spread forecasts, directional
# tail risk and statistical hedges. Test the calibration of Value-at-Risk
# (VaR) and Expected Shortfall (ES) separately and jointly.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Paired comparisons:
# Compare models on the same eligible observations. Keep all bidding
# zones, delivery hours and competing forecasts together when sampling
# a delivery date. The five spreads share the Germany-Luxembourg price.
# The main sample covers 310 dates and 37,190 eligible observations.
#
# Statistical tests:
# Use Diebold-Mariano tests with Newey-West standard errors and a
# paired moving-block bootstrap. The main lag and block length are
# seven days. Repeat the comparisons at 14 and 28 days. Apply the Holm
# correction within each test family and construct 90% and 95% model
# confidence sets using the range statistic.
#
# Hedging:
# Recalculate variance reduction and realised ES in each bootstrap
# sample. Compare fixed and weekly hedge ratios on the same price
# innovations to separate changes in the hedge from changes in the
# underlying exposure.
#
# Weekly GAS comparisons:
# Compare score-driven and static copulas across all 120 series, the
# 39 for which BIC selects GAS and the other 81. For 30 of the 39,
# the static copula can be matched by family and rotation.
# The console labels Sections 27-29 as 16.27-16.29.
#
# Interpretation:
# The tests condition on the fitted forecast paths. We selected the
# comparison families after reviewing the out-of-sample results, so
# the comparisons are exploratory. Heavy tails can make inference
# based on squared errors sensitive to individual observations.
#
# Reproducibility:
# Run this file after Script 15. Start in the project folder or set
# THESIS_PROJECT_ROOT to its absolute path. The required packages are
# data.table and ggplot2. Rcpp is optional for the hedge bootstrap.
# The main tests and Section 27 use 1,999 draws. Sections 28 and 29
# use 49,999 draws for the weekly GAS and copula log-score tests.
# A repeat run checks and reuses the main checkpoint. Sections 27-29
# run again when the full file is sourced.
#
# Inputs:
# Forecast, risk and hedging checkpoints and inference files from
# Scripts 13, 14 and 15, with their completion records in 07_Logs/.
# Sections 27 and 29 also use the saved forecasts from Scripts 12
# and 10, respectively.
#
# Outputs:
# 04_Results/16_StatisticalInference_Weekly365_v2/Tables/
# 04_Results/16_StatisticalInference_Weekly365_v2/Figures/
# 04_Results/16_StatisticalInference_Weekly365_v2/16_Weekly365_Review.txt
# 04_Results/16_StatisticalInference_Weekly365_v2/GAS_Extension/
# 06_Checkpoints/16_StatisticalInference_Weekly365_v2/
#     StatisticalInferenceCheckpoint.rds
# 07_Logs/16_StatisticalInference_Weekly365_v2_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# The console refers to these project settings as Section 16.1.
run_statistical_inference_weekly <- function(
    PROJECT_DIR = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
) {
  if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints")) &&
      dir.exists("06_Checkpoints")) {
    PROJECT_DIR <- getwd()
  }

  if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints"))) {
    stop("Check PROJECT_DIR in Section 16.1.")
  }

  previous_directory <- setwd(PROJECT_DIR)
  on.exit(setwd(previous_directory), add = TRUE)

  script_started <- Sys.time()

  cat("\nSCRIPT 16 | STATISTICAL INFERENCE | WEEKLY365 V2\n")
  cat("Project folder: ", getwd(), "\n", sep = "")

################################################################################
# 1.2 Packages and Threads
################################################################################

  packages <- c("data.table", "ggplot2")
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing_packages)) {
    stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
  }

  library(data.table)
  library(ggplot2)

  previous_threads <- data.table::getDTthreads()
  data.table::setDTthreads(2L)
  on.exit(data.table::setDTthreads(previous_threads), add = TRUE)

################################################################################
# 1.3 Random Seed
################################################################################

  # Restore the incoming random seed when the main function returns.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  }

  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

################################################################################
# 1.4 Inference Settings
################################################################################

  settings <- list(
    Script = "16_StatisticalInference_Weekly365",
    Version = "16_StatisticalInference_Weekly365_V2",
    RefitDays = 7L,
    WindowDays = 365L,
    ForecastHorizon = 1L,
    RefitFrequency = "Weekly",
    EstimationWindow = "Rolling",
    Seed = 2027L,
    BootstrapReplications = 1999L,
    PrimaryBlockLength = 7L,
    BlockLengths = c(7L, 14L, 28L),
    PrimaryHACLag = 7L,
    HACLags = c(7L, 14L, 28L),
    SignificanceLevel = 0.05,
    ConfidenceLevel = 0.95,
    MCSAlpha = c(0.10, 0.05),
    PrimaryMCSAlpha = 0.10,
    PrimaryTailProbability = 0.05,
    RiskTailProbabilities = c(0.10, 0.05, 0.01),
    TailProbabilities = c(0.05, 0.01),  # Realised hedge ES at 95% and 99%
    NumericalTolerance = 1e-10,
    DuplicateTolerance = 1e-10,
    AdditionalMarginalEstimations = 0L,
    AdditionalCopulaEstimations = 0L,
    AdditionalPredictiveSimulations = 0L
  )

  set.seed(settings$Seed)

################################################################################
# 1.5 Evaluation Dates
################################################################################

  forecast_dates <- seq.Date(as.Date("2026-01-01"), as.Date("2026-11-06"), by = "day")

  n_test <- length(forecast_dates)
  stopifnot(n_test == 310L)
  B <- settings$BootstrapReplications

################################################################################
# 1.6 Output Folders and Files
################################################################################

  out <- "04_Results/16_StatisticalInference_Weekly365_v2"
  tab <- file.path(out, "Tables")
  fig <- file.path(out, "Figures")

  cpdir <- "06_Checkpoints/16_StatisticalInference_Weekly365_v2"
  checkpoint_path <- file.path(cpdir, "StatisticalInferenceCheckpoint.rds")

  completion <- "07_Logs/16_StatisticalInference_Weekly365_v2_Completed.csv"

  for (d in c(out, tab, fig, cpdir, dirname(completion))) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    stopifnot(dir.exists(d))
  }


################################################################################
# 2. HELPER FUNCTIONS
################################################################################

################################################################################
# 2.1 Console Output, Checksums and File Storage
################################################################################

  announce <- function(x) {
    cat("\n", x, "\n", sep = "")
    flush.console()
  }

  md5 <- function(path) {
    stopifnot(all(file.exists(path)))
    result <- unname(tools::md5sum(path))
    stopifnot(!anyNA(result))
    result
  }

  write_table <- function(x, nm) {
    fwrite(x, file.path(tab, paste0(nm, ".csv")))
  }

  save_new <- function(x, path) {
    stopifnot(!file.exists(path))
    tmp <- tempfile(tmpdir = dirname(path), fileext = ".tmp")
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(x, tmp)
    stopifnot(file.rename(tmp, path))
    invisible(path)
  }

################################################################################
# 2.2 Ratios and Averages
################################################################################

  safe_ratio <- function(a, b) {
    ifelse(is.finite(b) & abs(b) > 1e-12, a / b, NA_real_)
  }

  safe_mean <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) {
      return(NA_real_)
    }
    mean(x)
  }

################################################################################
# 2.3 Holm Adjustment
################################################################################

  # Count unavailable tests in the size of the family.
  adjust_holm <- function(p) {
    result <- rep(NA_real_, length(p))
    valid <- is.finite(p)
    if (any(valid)) {
      result[valid] <- p.adjust(p[valid], method = "holm", n = length(p))
    }
    result
  }

################################################################################
# 2.4 Delivery Dates and Required Fields
################################################################################

  check_dates <- function(x) {
    stopifnot(
      length(x) == n_test,
      !anyDuplicated(x),
      identical(as.Date(x), forecast_dates)
    )
    invisible(TRUE)
  }

  get_required <- function(object, field) {
    if (is.null(object[[field]])) {
      stop("Required checkpoint field not found: ", field)
    }
    object[[field]]
  }


################################################################################
# 3. INPUT FILES AND CHECKPOINTS
################################################################################

################################################################################
# 3.1 Source Files and Completion Records
################################################################################

  source_paths <- c(
    ForecastEvaluation =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastEvaluationCheckpoint.rds",
    ForecastInference =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastInferenceInputs.rds",
    RiskManagement =
      "06_Checkpoints/14_RiskManagement_Weekly365_v2/RiskManagementCheckpoint.rds",
    RiskInference =
      "06_Checkpoints/14_RiskManagement_Weekly365_v2/RiskInferenceInputs.rds",
    Hedging = "06_Checkpoints/15_Hedging_Weekly365/HedgingCheckpoint.rds",
    HedgeInference = "06_Checkpoints/15_Hedging_Weekly365/HedgingInferenceInputs.rds"
  )

  source_logs <- c(
    ForecastEvaluation = "07_Logs/13_ForecastEvaluation_Weekly365_Completed.csv",
    RiskManagement = "07_Logs/14_RiskManagement_Weekly365_v2_Completed.csv",
    Hedging = "07_Logs/15_Hedging_Weekly365_Completed.csv"
  )

  needed <- c(source_paths, source_logs)

  if (!all(file.exists(needed))) {
    stop("Check that Scripts 13, 14 V2 and 15 finished. Missing files\n",
         paste(needed[!file.exists(needed)], collapse = "\n"))
  }

  source_hashes <- setNames(md5(source_paths), names(source_paths))
  source_log_hashes <- setNames(md5(source_logs), names(source_logs))

################################################################################
# 3.2 Verification of a Previous Run
################################################################################

  # Only reuse a completed run if the checkpoint and all input checksums agree.
  review_path <- file.path(out, "16_Weekly365_Review.txt")
  pending_log <- paste0(completion, ".pending")

  verified_run <- function(path) {
    if (!all(file.exists(c(path, checkpoint_path)))) return(FALSE)
    r <- read.csv(path, colClasses = "character")
    nrow(r) == 1L && identical(r$Script, settings$Script) &&
      identical(r$Version, settings$Version) &&
      identical(r$Completed, "TRUE") &&
      identical(r$CheckpointMD5, md5(checkpoint_path))
  }

  if (file.exists(checkpoint_path) && !file.exists(completion)) {
    if (!verified_run(pending_log)) {
      stop("Existing Script 16 checkpoint has no matching completion record. Files preserved.")
    }
    stopifnot(file.rename(pending_log, completion))
  }

  if (file.exists(completion)) {
    if (!verified_run(completion)) {
      stop("Script 16 checkpoint and log disagree. Files preserved.")
    }
    previous <- readRDS(checkpoint_path)
    if (!identical(previous$SourceMD5, source_hashes) ||
        !identical(previous$SourceLogMD5, source_log_hashes)) {
      stop("Sources changed since Script 16 completed. Existing output preserved.")
    }
    if (!file.exists(review_path)) writeLines(previous$ReviewLines, review_path)
    stopifnot(
      identical(previous$Settings$Version, settings$Version),
      identical(previous$Settings$BootstrapReplications, B),
      identical(previous$Settings$Seed, settings$Seed),
      isTRUE(previous$StatisticalInferenceCompleted)
    )
    cat(
      "\nScript 16 already completed and verified.\nReview file: ",
      review_path, "\n", sep = ""
    )
    verified_summary <- previous$Summary
    verified_record <- read.csv(completion, colClasses = "character")
    verified_summary$RuntimeSeconds <- as.numeric(verified_record$RuntimeSeconds)
    verified_summary$CheckpointSizeMB <- as.numeric(verified_record$CheckpointSizeMB)
    verified_summary$CheckpointMD5 <- verified_record$CheckpointMD5
    return(invisible(verified_summary))
  }

################################################################################
# 3.3 Checksums for Scripts 13-15
################################################################################

  source_registry <- data.table(
    Source = c(
      "ForecastEvaluation",
      "ForecastInference",
      "RiskManagement",
      "RiskInference",
      "Hedging",
      "HedgeInference"
    ),
    Log = c(
      "ForecastEvaluation",
      "ForecastEvaluation",
      "RiskManagement",
      "RiskManagement",
      "Hedging",
      "Hedging"
    ),
    ChecksumField = c(
      "CheckpointMD5",
      "InferenceInputsMD5",
      "CheckpointMD5",
      "RiskInferenceInputsMD5",
      "CheckpointMD5",
      "HedgeInferenceInputsMD5"
    )
  )

  source_validation <- vector("list", nrow(source_registry))

  for (i in seq_len(nrow(source_registry))) {
    a <- source_registry[i]
    record <- read.csv(source_logs[[a$Log]], colClasses = "character")
    stopifnot(
      nrow(record) == 1L,
      identical(toupper(record$Completed), "TRUE"),
      a$ChecksumField %in% names(record),
      identical(
        tolower(as.character(record[[a$ChecksumField]])),
        tolower(source_hashes[[a$Source]])
      )
    )
    source_validation[[i]] <- data.table(
      Source = a$Source,
      Path = source_paths[[a$Source]],
      MD5 = source_hashes[[a$Source]],
      ChecksumVerified = TRUE,
      CompletionVerified = TRUE
    )
  }

  source_validation <- rbindlist(source_validation)
  write_table(source_validation, "01_SourceCheckpointValidation")

  announce("All six source checkpoints validated.")

################################################################################
# 3.4 Weekly Refit Schedule and Model Selections
################################################################################

  # The 310 dates form 44 seven-day periods and a final two-day period.
  block_id <- 1L + (seq_len(n_test) - 1L) %/% settings$RefitDays
  week_starts <- forecast_dates[!duplicated(block_id)]
  weekly_schedule <- data.frame(
    Block = seq_along(week_starts),
    Week = as.character(week_starts),
    ForecastStart = week_starts,
    ForecastEnd = forecast_dates[!duplicated(block_id, fromLast = TRUE)],
    ForecastObservations = tabulate(block_id),
    EstimationStart = week_starts - settings$WindowDays,
    EstimationEnd = week_starts - 1L,
    EstimationObservations = settings$WindowDays
  )

  validate_weekly <- function(x, label) {
    cfg <- x$Settings
    if (!identical(as.data.frame(x$WeeklySchedule), weekly_schedule) ||
        !identical(as.Date(x$ForecastDates), forecast_dates) ||
        !identical(cfg$RefitFrequency, "Weekly") ||
        !identical(cfg$EstimationWindow, "Rolling") ||
        !isTRUE(cfg$WindowDays == 365L) || !isTRUE(cfg$RefitDays == 7L) ||
        !isTRUE(cfg$ForecastHorizon == 1L)) {
      stop("Incompatible forecast calendar in ", label)
    }
    audit <- as.data.frame(x$WeeklyInputAudit)
    gas <- as.data.frame(x$WeeklyGASSelectionAudit)
    stopifnot(
      nrow(audit) == 2L,
      all(audit$Valid),
      all(audit$ScheduledRefits == c(12960L, 10800L)),
      all(audit$SuccessfulRefits + audit$FallbackBlocks == audit$ScheduledRefits),
      nrow(gas) == 39L,
      !anyDuplicated(gas$PairID),
      all(gas$Unchanged),
      all(gas$FixedModel == gas$WeeklyModel),
      all(gas$FixedFamily == gas$WeeklyFamily)
    )
    gas <- gas[order(gas$PairID), c("PairID", "FixedModel", "WeeklyModel",
                                     "FixedFamily", "WeeklyFamily")]
    rownames(gas) <- NULL
    list(Audit = audit, GAS = gas)
  }

  match_weekly <- function(x, label) {
    test <- validate_weekly(x, label)
    if (!isTRUE(all.equal(test, weekly_reference, check.attributes = FALSE))) {
      stop("Weekly audit or GAS selections differ in ", label)
    }
    invisible(TRUE)
  }

  check_close <- function(a, b, label) {
    if (!length(a) || length(a) != length(b) ||
        any(!is.finite(a)) || any(!is.finite(b)) ||
        any(abs(a - b) > 1e-7 * pmax(1, abs(a), abs(b)))) {
      stop("Failed reconciliation for ", label)
    }
    invisible(TRUE)
  }

################################################################################
# 3.5 Forecast Evaluation
################################################################################

  forecast_checkpoint <- readRDS(source_paths[["ForecastEvaluation"]])
  stopifnot(
    isTRUE(forecast_checkpoint$ForecastEvaluationCompleted),
    isTRUE(forecast_checkpoint$StatisticalInferenceInputsCompleted),
    identical(
      forecast_checkpoint$InferenceInputsMD5,
      source_hashes[["ForecastInference"]]
    )
  )
  forecast_summary <- forecast_checkpoint$Summary
  benchmark_forecasts <- as.data.table(
    get_required(forecast_checkpoint, "BenchmarkForecasts")
  )
  stopifnot(
    nrow(benchmark_forecasts) == 297600L,
    uniqueN(benchmark_forecasts$Benchmark) == 8L
  )
  benchmark_forecasts[, Date := as.Date(Date)]
  weekly_reference <- validate_weekly(forecast_checkpoint, "Script 13")
  source13 <- forecast_checkpoint$SourceMD5

  rm(forecast_checkpoint)
  invisible(gc())

  announce("Script 13 forecast evaluation checkpoint validated.")

################################################################################
# 3.6 Risk Management
################################################################################

  risk_checkpoint <- readRDS(source_paths[["RiskManagement"]])
  stopifnot(
    isTRUE(risk_checkpoint$RiskManagementCompleted),
    isTRUE(risk_checkpoint$RiskInferenceInputsCompleted),
    isTRUE(risk_checkpoint$OriginalVaRForecastsRetained),
    identical(
      risk_checkpoint$RiskInferenceInputsMD5,
      source_hashes[["RiskInference"]]
    )
  )
  risk_summary <- risk_checkpoint$Summary
  original_aggregate_calibration <- as.data.table(
    risk_checkpoint$AggregateCalibration
  )
  risk_overall <- as.data.table(risk_checkpoint$RiskOverall)
  match_weekly(risk_checkpoint, "Script 14 V2")
  source14 <- risk_checkpoint$SourceMD5
  stopifnot(
    identical(risk_checkpoint$Settings$Version, "14_RiskManagement_Weekly365_V2"),
    identical(source14[["ForecastEvaluation"]], source_hashes[["ForecastEvaluation"]]),
    identical(source14[["ForecastInferenceInputs"]], source_hashes[["ForecastInference"]]),
    setequal(risk_checkpoint$Settings$TailProbabilities, settings$RiskTailProbabilities),
    nrow(risk_checkpoint$CoverageReconciliation) == 48L
  )

  rm(risk_checkpoint)
  invisible(gc())

  announce("Script 14 risk management checkpoint validated.")

################################################################################
# 3.7 Hedging
################################################################################

  hedge_checkpoint <- readRDS(source_paths[["Hedging"]])
  stopifnot(
    isTRUE(hedge_checkpoint$HedgingCompleted),
    isTRUE(hedge_checkpoint$HedgeInferenceInputsCompleted),
    isTRUE(hedge_checkpoint$CommonExposureComparisonsCompleted),
    identical(
      hedge_checkpoint$HedgeInferenceInputsMD5,
      source_hashes[["HedgeInference"]]
    )
  )
  hedge_summary <- hedge_checkpoint$Summary
  hedge_overall <- as.data.table(hedge_checkpoint$PrimaryOverall)
  same_family_hedge_models <- as.data.table(
    hedge_checkpoint$SameFamilyGASComparison$Models
  )
  hedge_recovery_pair <- hedge_checkpoint$Settings$RecoveryPairID
  match_weekly(hedge_checkpoint, "Script 15")
  source15 <- hedge_checkpoint$SourceMD5
  stopifnot(
    identical(source15[["RiskManagement"]], source_hashes[["RiskManagement"]]),
    identical(source15[["RiskInferenceInputs"]], source_hashes[["RiskInference"]]),
    identical(source15[["ForecastEvaluation"]], source_hashes[["ForecastEvaluation"]]),
    identical(source15[["ForecastInferenceInputs"]], source_hashes[["ForecastInference"]])
  )
  hedge_reference <- list(
    ExposureEquivalence = hedge_checkpoint$ExposureEquivalence,
    RouteOverall = hedge_checkpoint$RouteOverall
  )

  rm(hedge_checkpoint)
  invisible(gc())

  announce("Script 15 hedging checkpoint validated.")


################################################################################
# 4. DAILY LOSS DIFFERENCES
################################################################################

################################################################################
# 4.1 Inference Files
################################################################################

  forecast_inputs <- readRDS(source_paths[["ForecastInference"]])
  risk_inputs <- readRDS(source_paths[["RiskInference"]])
  hedge_inputs <- readRDS(source_paths[["HedgeInference"]])
  match_weekly(forecast_inputs, "Script 13 inference inputs")
  match_weekly(risk_inputs, "Script 14 V2 inference inputs")
  match_weekly(hedge_inputs, "Script 15 inference inputs")
  stopifnot(
    identical(forecast_inputs$SourceMD5, source13),
    identical(risk_inputs$SourceMD5, source14),
    identical(hedge_inputs$SourceMD5, source15)
  )

  cat("\nForecast inference checkpoint fields:\n")
  print(names(forecast_inputs))

  cat("\nRisk inference checkpoint fields:\n")
  print(names(risk_inputs))

  cat("\nHedge inference checkpoint fields:\n")
  print(names(hedge_inputs))

################################################################################
# 4.2 Daily Forecast Losses
################################################################################

  forecast_table_name <- "DailyAggregatedDifferences"
  forecast_daily <- copy(as.data.table(get_required(forecast_inputs, forecast_table_name)))

  announce("Script 13 aggregated daily loss differences recovered.")

################################################################################
# 4.3 Daily Risk and Hedging Losses
################################################################################

  risk_daily <- copy(
    as.data.table(get_required(risk_inputs, "DailyAggregatedRiskDifferences"))
  )

  hedge_daily <- copy(
    as.data.table(get_required(hedge_inputs, "DailyHedgeInference"))
  )
  stopifnot(
    nrow(forecast_daily) == 26350L,
    nrow(risk_daily) == 124620L,
    nrow(hedge_daily) == 45880L
  )
  forecast_daily[, Date := as.Date(Date)]
  risk_daily[, Date := as.Date(Date)]
  hedge_daily[, Date := as.Date(Date)]

  if (!"ComparisonFamily" %in% names(forecast_daily)) {
    family_candidates <- intersect(
      c("Family", "Category", "ComparisonType", "InferenceFamily", "ComparisonGroup"),
      names(forecast_daily)
    )
    if (length(family_candidates) == 1L) {
      forecast_daily[, ComparisonFamily := as.character(get(family_candidates))]
    } else {
      forecast_daily[, ComparisonFamily := "ForecastComparison"]
    }
  }

  stopifnot(
    "ComparisonFamily" %in% names(risk_daily),
    "ComparisonFamily" %in% names(hedge_daily)
  )

################################################################################
# 4.4 Overlapping Weekly Comparisons
################################################################################

  # Two weekly hedge comparisons repeat existing tests. Check their losses
  # before appending the 19 additional comparisons.
  extra_forecast <- as.data.table(forecast_inputs$WeeklyGASAggregatedDifferences)
  extra_risk <- as.data.table(risk_inputs$WeeklyDailyRiskDifferences)
  extra_hedge <- as.data.table(hedge_inputs$WeeklyDailyHedgeInference)
  hedge_registry <- as.data.frame(hedge_inputs$WeeklyComparisonRegistry)
  stopifnot(
    nrow(extra_forecast) == 2L * n_test,
    nrow(extra_risk) == 30L * n_test,
    nrow(extra_hedge) == 21L * n_test,
    nrow(hedge_registry) == 21L,
    sum(hedge_registry$AdditionalContrast) == 19L,
    setequal(hedge_registry$Comparison, extra_hedge$Comparison)
  )
  risk_links <- data.frame(
    Weekly = paste0(c("Direct", "Bivariate", "Multivariate"), "Weekly_vs_Fixed"),
    Prefix = c("DirectBIC", "IndirectBivariateBIC", "IndirectMultivariateBIC"),
    Original = NA_character_,
    Direction = NA_integer_
  )

  for (k in seq_len(nrow(risk_links))) {
    prefix <- risk_links$Prefix[k]
    left <- paste0(prefix, "Fixed")
    right <- paste0(prefix, "Adaptive")
    labels <- c(paste0(right, "_vs_", left), paste0(left, "_vs_", right))
    found <- which(
      labels %in% risk_daily[ComparisonFamily == "AllBenchmarkPairs", Comparison]
    )
    stopifnot(length(found) == 1L)
    risk_links$Original[k] <- labels[found]
    risk_links$Direction[k] <- c(1L, -1L)[found]
    old <- risk_daily[
      ComparisonFamily == "AllBenchmarkPairs" & Comparison == risk_links$Original[k]
    ]
    new <- extra_risk[Comparison == risk_links$Weekly[k]]
    setorder(old, Exposure, TailProbability, Date)
    setorder(new, Exposure, TailProbability, Date)
    stopifnot(
      nrow(old) == 6L * n_test, nrow(new) == nrow(old),
      all(old$Exposure == new$Exposure), all(old$TailProbability == new$TailProbability),
      all(old$Date == new$Date), all(old$EligibleObservations == new$EligibleObservations)
    )
    for (metric in c("QuantileLoss", "FZScore", "FZScore25", "FZScore250")) {
      col <- paste0(metric, "ImprovementDailyMean")
      check_close(old[[col]] * risk_links$Direction[k], new[[col]], col)
    }
  }

  for (k in which(!hedge_registry$AdditionalContrast)) {
    old <- hedge_daily[Comparison == hedge_registry$AlreadyReportedAs[k]]
    new <- extra_hedge[Comparison == hedge_registry$Comparison[k]]
    setorder(old, Date)
    setorder(new, Date)
    stopifnot(nrow(old) == n_test, nrow(new) == n_test, all(old$Date == new$Date))
    for (metric in c("SquaredLossImprovementDailyMean", "AbsoluteLossImprovementDailyMean")) {
      check_close(old[[metric]], new[[metric]], metric)
    }
  }

  extra_hedge <- extra_hedge[
    Comparison %in% hedge_registry$Comparison[hedge_registry$AdditionalContrast]
  ]
  extra_hedge[, ComparisonFamily := fcase(
    grepl("^WeeklyGAS", Comparison), "WeeklyGAS",
    grepl("_vs_Fixed$", Comparison), "WeeklyHedgeRefits",
    grepl("Historical|UnitHedge", Comparison), "WeeklyHistoricalComparisons",
    default = "WeeklyDependence"
  )]
  forecast_daily <- rbindlist(
    list(forecast_daily, extra_forecast), use.names = TRUE, fill = TRUE
  )
  risk_daily <- rbindlist(
    list(risk_daily, extra_risk[ComparisonFamily == "WeeklyGAS"]),
    use.names = TRUE, fill = TRUE
  )
  hedge_daily <- rbindlist(
    list(hedge_daily, extra_hedge), use.names = TRUE, fill = TRUE
  )
  stopifnot(
    nrow(forecast_daily) == 87L * n_test,
    nrow(risk_daily) == 414L * n_test,
    nrow(hedge_daily) == 167L * n_test
  )
  write_table(risk_links, "01a_WeeklyRiskComparisonLinks")
  write_table(hedge_registry, "01b_WeeklyHedgeComparisonLinks")
  write_table(weekly_schedule, "01c_WeeklySchedule")

  announce("Weekly series aligned. Repeated risk and hedge comparisons matched.")

################################################################################
# 4.5 Available Loss Measures
################################################################################

  identify_loss_columns <- function(a, domain) {
    nm <- names(a)
    candidates <- nm[
      grepl("Improvement|LossDifference|LossDifferential", nm, ignore.case = TRUE)
    ]
    candidates <- candidates[vapply(a[, ..candidates], is.numeric, logical(1))]
    candidates <- candidates[
      !grepl(
        paste0(
          "Cumulative|Percent|Relative|Count|Frequency|",
          "Observations|Models|Rank|Turnover|Expected"
        ),
        candidates,
        ignore.case = TRUE
      )
    ]
    if (!length(candidates)) {
      stop("No daily loss improvement columns detected for ", domain)
    }
    registry <- data.table(SourceColumn = candidates)
    registry[,
      Metric := gsub(
        "_?(DailyMean|MeanDaily|DailyAverage|DailySum)$",
        "",
        SourceColumn,
        ignore.case = TRUE
      )
    ]
    registry[,
      ExplicitDailyMean := grepl(
        "DailyMean|MeanDaily|DailyAverage",
        SourceColumn,
        ignore.case = TRUE
      )
    ]
    registry[, ExplicitDailySum := grepl("DailySum", SourceColumn, ignore.case = TRUE)]
    setorder(registry, Metric, -ExplicitDailyMean, -ExplicitDailySum)
    registry <- registry[!duplicated(Metric)]
    registry[,
      Aggregation := fcase(
        ExplicitDailyMean,
        "DailyMean",
        ExplicitDailySum,
        "DailySumConvertedToMean",
        default = "OriginalDailyAggregation"
      )
    ]
    if (domain %in% c("Forecast", "Risk", "Hedge")) {
      registry <- registry[ExplicitDailyMean == TRUE]
    }
    stopifnot(nrow(registry) > 0L)
    registry
  }

  forecast_loss_registry <- identify_loss_columns(forecast_daily, "Forecast")
  risk_loss_registry <- identify_loss_columns(risk_daily, "Risk")
  hedge_loss_registry <- identify_loss_columns(hedge_daily, "Hedge")

  cat("\nFORECAST LOSS REGISTRY\n")
  print(forecast_loss_registry)

  cat("\nRISK LOSS REGISTRY\n")
  print(risk_loss_registry)

  cat("\nHEDGE LOSS REGISTRY\n")
  print(hedge_loss_registry)
  write_table(forecast_loss_registry, "02_ForecastLossMetricRegistry")
  write_table(risk_loss_registry, "03_RiskLossMetricRegistry")
  write_table(hedge_loss_registry, "04_HedgeLossMetricRegistry")

################################################################################
# 4.6 Common Format for Daily Comparisons
################################################################################

  standardize_daily <- function(a, registry, domain) {
    possible_keys <- c(
      "ComparisonFamily",
      "Comparison",
      "Framework",
      "Scheme",
      "Dimension",
      "Exposure",
      "TailProbability",
      "ConfidenceLevel",
      "Sample",
      "EvaluationBasis"
    )
    keys <- intersect(possible_keys, names(a))
    stopifnot(all(c("ComparisonFamily", "Comparison") %in% keys))
    if (anyDuplicated(a[, c(keys, "Date"), with = FALSE])) {
      stop(
        "Duplicate daily comparison keys detected for ",
        domain,
        ". Inspect source grouping fields."
      )
    }
    result <- vector("list", nrow(registry))
    for (i in seq_len(nrow(registry))) {
      definition <- registry[i]
      value <- a[[definition$SourceColumn]]
      if (definition$Aggregation == "DailySumConvertedToMean") {
        stopifnot(
          "EligibleObservations" %in% names(a),
          all(a$EligibleObservations > 0)
        )
        value <- value / a$EligibleObservations
      }
      r <- copy(a[, c(keys, "Date"), with = FALSE])
      if ("EligibleObservations" %in% names(a)) {
        r[, EligibleObservations := a$EligibleObservations]
      } else {
        r[, EligibleObservations := NA_integer_]
      }
      r[, Domain := domain]
      r[, Metric := definition$Metric]
      r[, SourceColumn := definition$SourceColumn]
      r[, DailyAggregation := definition$Aggregation]
      r[, LossImprovement := value]
      result[[i]] <- r
    }
    rbindlist(
      result,
      use.names = TRUE,
      fill = TRUE
    )
  }

  forecast_long <- standardize_daily(
    forecast_daily,
    forecast_loss_registry,
    "Forecast"
  )
  risk_long <- standardize_daily(risk_daily, risk_loss_registry, "Risk")
  hedge_long <- standardize_daily(hedge_daily, hedge_loss_registry, "Hedge")

  all_daily <- rbindlist(
    list(
      forecast_long,
      risk_long,
      hedge_long
    ),
    use.names = TRUE,
    fill = TRUE
  )

  rm(forecast_long, risk_long, hedge_long)
  invisible(gc())

  comparison_keys <- intersect(
    c(
      "Domain",
      "ComparisonFamily",
      "Comparison",
      "Framework",
      "Scheme",
      "Dimension",
      "Exposure",
      "TailProbability",
      "ConfidenceLevel",
      "Sample",
      "EvaluationBasis",
      "Metric",
      "SourceColumn",
      "DailyAggregation"
    ),
    names(all_daily)
  )

  all_daily[, AvailableMetric := any(is.finite(LossImprovement)), by = comparison_keys]
  unavailable_metrics <- unique(all_daily[
    AvailableMetric == FALSE, comparison_keys, with = FALSE
  ])
  all_daily <- all_daily[AvailableMetric == TRUE]
  all_daily[, AvailableMetric := NULL]
  all_daily[, SeriesID := .GRP, by = comparison_keys]
  setorder(all_daily, SeriesID, Date)

  inference_audit <- all_daily[,
    .(
      Days = .N,
      UniqueDates = uniqueN(Date),
      AllDatesPresent = .N == n_test && all(as.Date(Date) == forecast_dates),
      FiniteLossObservations = sum(is.finite(LossImprovement)),
      MissingLossObservations = sum(!is.finite(LossImprovement))
    ),
    by = c("SeriesID", comparison_keys)
  ]
  stopifnot(
    all(inference_audit$Days == 310L),
    all(inference_audit$UniqueDates == 310L),
    all(inference_audit$AllDatesPresent)
  )
  write_table(inference_audit, "05_StatisticalInferenceAlignmentAudit")

  configuration_audit <- unique(
    all_daily[,
      setdiff(comparison_keys, c("Metric", "SourceColumn", "DailyAggregation")),
      with = FALSE
    ]
  )[,
    .(Configurations = .N),
    by = Domain
  ]

  stopifnot(
    configuration_audit[Domain == "Forecast", Configurations] == 87L,
    configuration_audit[Domain == "Risk", Configurations] == 414L,
    configuration_audit[Domain == "Hedge", Configurations] == 167L
  )

  write_table(configuration_audit, "06_InferenceConfigurationCounts")

  cat("\nComparison configurations:\n")
  print(configuration_audit)
  cat("\nMetric-level comparison series:", nrow(inference_audit), "\n")

  announce("All daily inference inputs aligned.")

################################################################################
# 4.7 Fixed and Weekly Hedge Ratios on Common Innovations
################################################################################

  # Evaluate each hedge on both sets of forecast errors. Changing the
  # marginal forecast also changes the innovation being hedged.
  prepare_cross <- function(saved, inputs) {
    exposure <- as.data.frame(saved$ExposureEquivalence)
    fixed <- as.data.frame(inputs$HedgeBootstrapInputs)
    weekly <- as.data.frame(inputs$WeeklyHedgeBootstrapInputs)
    required <- c("PairID", "Date", "Scheme", "Framework", "Eligible",
                  "InnovationA", "InnovationDE")
    stopifnot(all(required %in% names(exposure)))
    fixed_errors <- exposure[
      exposure$Framework == "BIC" & exposure$Scheme == "Fixed" & exposure$Eligible,
      , drop = FALSE
    ]
    weekly_errors <- exposure[
      exposure$Framework == "BIC" & exposure$Scheme == "Adaptive" & exposure$Eligible,
      , drop = FALSE
    ]
    make_key <- function(x) {
      paste(x$PairID, as.character(as.Date(x$Date)), sep = "/")
    }
    key <- make_key(fixed_errors)
    stopifnot(
      length(key) == 37190L,
      !anyDuplicated(key),
      length(unique(fixed_errors$PairID)) == 120L,
      length(unique(fixed_errors$Date)) == 310L
    )
    align <- function(x) {
      candidate <- make_key(x)
      position <- match(key, candidate)
      stopifnot(
        length(candidate) == length(key),
        !anyDuplicated(candidate),
        !anyNA(position)
      )
      x[position, , drop = FALSE]
    }
    weekly_errors <- align(weekly_errors)
    pair <- sub("_PH[0-9]+$", "", as.character(fixed_errors$PairID))
    pair <- sub("_DE$", "-DE", pair)
    stopifnot(length(unique(pair)) == 5L, all(table(pair) == 7438L))
    matches <- function(x, y) {
      length(x) > 0L && length(x) == length(y) &&
        all(is.finite(x)) && all(is.finite(y)) &&
        all(abs(x - y) <= 1e-7 * pmax(1, abs(x), abs(y)))
    }
    path <- function(data, name) {
      a <- align(data[data$Strategy == name, , drop = FALSE])
      stopifnot(
        all(is.finite(a$HedgeRatio)),
        matches(a$InnovationA, fixed_errors$InnovationA),
        matches(a$InnovationDE, fixed_errors$InnovationDE),
        matches(a$HedgedInnovation, a$InnovationA - a$HedgeRatio * a$InnovationDE)
      )
      a$HedgeRatio
    }
    ratios <- list(
      Fixed2 = path(fixed, "BivariateFinalBIC"),
      Weekly2 = path(weekly, "WeeklyBivariateFinalBIC"),
      Fixed6 = path(fixed, "MultivariateFinalBIC"),
      Weekly6 = path(weekly, "WeeklyMultivariateFinalBIC"),
      EWMA = path(fixed, "EWMAHistorical"),
      Historical365 = path(weekly, "WeeklyHistorical365"),
      Unit = path(fixed, "UnitHedge")
    )
    evaluate <- function(errors, label, name, rows = seq_along(key)) {
      local <- errors$InnovationA[rows]
      german <- errors$InnovationDE[rows]
      hedged <- local - ratios[[name]][rows] * german
      stopifnot(all(is.finite(hedged)), var(local) > 0)
      data.frame(
        Exposure = label,
        Ratios = name,
        N = length(rows),
        UnhedgedVariance = var(local),
        HedgedVariance = var(hedged),
        HEpct = 100 * (1 - var(hedged) / var(local)),
        HedgedMSE = mean(hedged^2)
      )
    }
    score <- function(errors, label) {
      do.call(rbind, lapply(names(ratios), function(name) {
        evaluate(errors, label, name)
      }))
    }
    pooled <- rbind(score(fixed_errors, "Fixed"), score(weekly_errors, "Weekly"))
    route <- as.data.frame(saved$RouteOverall)
    for (dimension in c(2L, 6L)) {
      for (scheme in c("Fixed", "Adaptive")) {
        for (basis in c("CommonBICFixed", "FrameworkNative")) {
          target <- route[
            route$Framework == "BIC" & route$Dimension == dimension &
              route$Scheme == scheme & route$Route == "FinalBIC" &
              route$EvaluationBasis == basis,
            , drop = FALSE
          ]
          exposure_name <- if (scheme == "Adaptive" && basis == "FrameworkNative") {
            "Weekly"
          } else {
            "Fixed"
          }
          ratio_name <- paste0(if (scheme == "Adaptive") "Weekly" else "Fixed", dimension)
          result <- pooled[
            pooled$Exposure == exposure_name & pooled$Ratios == ratio_name,
            , drop = FALSE
          ]
          stopifnot(
            nrow(target) == 1L,
            nrow(result) == 1L,
            matches(result$HedgedVariance, target$HedgedVariance),
            matches(result$HedgedMSE, target$HedgedMSE),
            matches(result$HEpct, 100 * target$VarianceHedgeEffectiveness)
          )
        }
      }
    }
    ratios$FixedStatic <- path(fixed, "BivariateStaticBIC")
    ratios$WeeklyStatic <- path(weekly, "WeeklyBivariateStaticBIC")
    ratios$FixedGASOnly <- path(fixed, "BivariateGASOnlyBIC")
    ratios$WeeklyGASOnly <- path(weekly, "WeeklyBivariateGASOnlyBIC")

    # The static match must have the same copula family and rotation.
    same <- as.data.frame(inputs$WeeklySameFamilyBootstrapInputs)
    family_map <- as.data.frame(inputs$WeeklySameFamilyMap)
    same_index <- match(make_key(same), key)
    selected <- fixed_errors$PairID %in% inputs$WeeklyGASSelectionAudit$PairID
    matched <- fixed_errors$PairID %in% family_map$PairID
    stopifnot(
      nrow(family_map) == 30L, sum(matched) == nrow(same),
      !anyNA(same_index), !anyDuplicated(same_index),
      setequal(which(matched), same_index),
      all(!matched | selected),
      length(unique(fixed_errors$PairID[selected])) == 39L,
      matches(same$InnovationA, fixed_errors$InnovationA[same_index]),
      matches(same$InnovationDE, fixed_errors$InnovationDE[same_index])
    )
    same_path <- rep(NA_real_, length(key))
    same_path[same_index] <- same$HedgeRatio
    ratio_matrix <- as.matrix(as.data.frame(ratios))
    build_errors <- function(errors) {
      hedges <- errors$InnovationA - ratio_matrix * errors$InnovationDE
      stopifnot(all(is.finite(hedges)))
      cbind(
        hedges,
        Unhedged = errors$InnovationA,
        SameFamily = errors$InnovationA - same_path * errors$InnovationDE
      )
    }
    list(
      Pooled = pooled,
      Pair = pair,
      PairID = fixed_errors$PairID,
      Date = as.Date(fixed_errors$Date),
      GAS39 = selected,
      GAS30 = matched,
      Fixed = build_errors(fixed_errors),
      Weekly = build_errors(weekly_errors)
    )
  }

  crossed <- prepare_cross(hedge_reference, hedge_inputs)

  rm(hedge_reference)
  write_table(crossed$Pooled, "04a_CrossedExposureAndHedgeRatios")

################################################################################
# 4.8 Daily Moments and Loss Matrices by Exposure
################################################################################

  # Keep sums and counts by date. On the two clock-change dates fewer
  # observations enter the pooled comparisons.
  daily_moments <- function(x, dates) {
    x <- as.matrix(x)
    i <- match(as.Date(dates), forecast_dates)
    stopifnot(
      length(i) == nrow(x), !anyNA(i), all(is.finite(x)),
      length(unique(i)) == n_test
    )
    list(
      N = tabulate(i, nbins = n_test),
      Totals = rowsum(x, i, reorder = TRUE),
      Squares = rowsum(x^2, i, reorder = TRUE)
    )
  }

  full_paths <- setdiff(colnames(crossed$Fixed), "SameFamily")

  cross_matrices <- lapply(c("Fixed", "Weekly"), function(basis) {
    m <- daily_moments(crossed[[basis]][, full_paths, drop = FALSE], crossed$Date)
    loss <- m$Squares / m$N
    rownames(loss) <- as.character(forecast_dates)
    loss
  })
  names(cross_matrices) <- c("FixedErrorsMSE", "WeeklyErrorsMSE")

  announce("Fixed and weekly exposures reconciled with Script 15.")

################################################################################
# 4.9 Reconciliation with Script 15
################################################################################

  # Reconstruct each daily loss difference from the paired observations.
  replay_plan <- data.table(
    Comparison = c(
      "WeeklyBivariateFinalBIC_vs_Fixed",
      "WeeklyMultivariateFinalBIC_vs_Fixed",
      "WeeklyMultivariate_vs_Bivariate",
      "WeeklyFinal120_vs_StaticBIC",
      "WeeklyGAS39_vs_StaticBIC",
      "WeeklyGAS30_vs_SameFamilyStatic"
    ),
    Panel = c(rep("All", 4L), "GAS39", "GAS30"),
    Baseline = c("Fixed2", "Fixed6", "Weekly2", "WeeklyStatic", "WeeklyStatic", "SameFamily"),
    Alternative = c("Weekly2", "Weekly6", "Weekly6", "Weekly2", "Weekly2", "Weekly2")
  )

  replay_daily <- function(plan) {
    label <- plan$Comparison
    rows <- if (plan$Panel == "All") {
      rep(TRUE, length(crossed$Date))
    } else {
      crossed[[plan$Panel]]
    }
    left <- crossed$Fixed[rows, plan$Baseline]
    right <- crossed$Fixed[rows, plan$Alternative]
    index <- match(crossed$Date[rows], forecast_dates)
    counts <- tabulate(index, nbins = n_test)
    moments <- rowsum(
      cbind(left^2 - right^2, abs(left) - abs(right)),
      index,
      reorder = TRUE
    )
    actual <- hedge_inputs$WeeklyDailyHedgeInference
    actual <- as.data.table(actual)[Comparison == label]
    setorder(actual, Date)
    if (!identical(as.Date(actual$Date), forecast_dates) ||
        any(counts < 1L) || !all(counts == actual$EligibleObservations)) {
      stop("Script 15 date or sample mismatch for ", label)
    }
    squared <- moments[, 1L] / counts
    absolute <- moments[, 2L] / counts
    check_close(squared, actual$SquaredLossImprovementDailyMean, paste(label, "MSE"))
    check_close(absolute, actual$AbsoluteLossImprovementDailyMean, paste(label, "MAE"))
    data.table(
      Comparison = label,
      Panel = plan$Panel,
      Days = length(counts),
      Observations = sum(counts),
      MaximumMSEError = max(abs(squared - actual$SquaredLossImprovementDailyMean)),
      MaximumMAEError = max(abs(absolute - actual$AbsoluteLossImprovementDailyMean)),
      Valid = TRUE
    )
  }

  replay_audit <- rbindlist(lapply(seq_len(nrow(replay_plan)), function(i) {
    replay_daily(replay_plan[i])
  }))
  write_table(replay_audit, "06a_Script15DailyReconciliation")

  announce("Six Script 15 comparisons reconciled across all 310 delivery dates.")


################################################################################
# 5. HYPOTHESIS FAMILIES
################################################################################

################################################################################
# 5.1 Series Identifiers and Primary Loss Measures
################################################################################

  series_metadata <- unique(all_daily[, c("SeriesID", comparison_keys), with = FALSE])
  stopifnot(!anyDuplicated(series_metadata$SeriesID))

  series_metadata[,
    PrimaryMetric := fcase(
      Domain == "Forecast" &
        grepl("SquaredError|MSE|CRPS", Metric, ignore.case = TRUE),
      TRUE,
      Domain == "Risk" &
        Metric %in% c("QuantileLossImprovement", "FZScoreImprovement"),
      TRUE,
      Domain == "Hedge" & Metric == "SquaredLossImprovement",
      TRUE,
      default = FALSE
    )
  ]

################################################################################
# 5.2 Sensitivity Checks and Research Comparisons
################################################################################

  series_metadata[,
    RecoverySensitivity := grepl(
      "Recovery|Recovered|ExPost",
      paste(Comparison, ComparisonFamily),
      ignore.case = TRUE
    )
  ]

  series_metadata[,
    AdaptiveSensitivity := grepl(
      "Adaptive|Weekly|AIC",
      paste(Comparison, ComparisonFamily, Framework, Scheme),
      ignore.case = TRUE
    )
  ]

  series_metadata[,
    PrimaryRiskLevel := Domain != "Risk" |
      (!is.na(TailProbability) & abs(TailProbability - 0.05) < 1e-12)
  ]

  series_metadata[,
    MainResearchComparison := grepl(
      paste0(
        "PrimaryGAS|SameFamily|DirectIndirect|",
        "CopulaVersusHistorical|GASVersusHistorical|",
        "BivariateMultivariate|Independence|",
        "StudentT_vs_Gaussian"
      ),
      paste(Comparison, ComparisonFamily),
      ignore.case = TRUE
    )
  ]

################################################################################
# 5.3 Test Families for Multiple Comparisons
################################################################################

  series_metadata[,
    AnalysisStatus := fcase(
      RecoverySensitivity,
      "ExPostRecoverySensitivity",
      AdaptiveSensitivity,
      "AdaptiveOrAlternativeFramework",
      !PrimaryRiskLevel,
      "AlternativeRiskLevel",
      MainResearchComparison & PrimaryMetric,
      "MainResearchComparison",
      default = "SupplementaryComparison"
    )
  ]

  series_metadata[,
    MultiplicityFamily := paste(Domain, ComparisonFamily, Metric, sep = "__")
  ]

  write_table(series_metadata, "07_StatisticalHypothesisRegistry")


################################################################################
# 6. DIEBOLD-MARIANO TESTS
################################################################################

################################################################################
# 6.1 Long-Run Variance and Newey-West Standard Errors
################################################################################

  # Weight lag k by 1 - k / (L + 1) for bandwidth L. Divide the long-run
  # variance by the number of dates to obtain the variance of the mean.
  hac_mean_test <- function(x, lag, confidence = settings$ConfidenceLevel) {
    n <- length(x)
    result <- list(
      Observations = n,
      MeanImprovement = NA_real_,
      HACVariance = NA_real_,
      HACStandardError = NA_real_,
      DMStatistic = NA_real_,
      HACPValue = NA_real_,
      HACLower95 = NA_real_,
      HACUpper95 = NA_real_,
      HACStatus = "Unavailable"
    )
    if (n < 30L || any(!is.finite(x))) {
      result$HACStatus <- "NonfiniteOrInsufficientData"
      return(result)
    }
    mu <- mean(x)
    result$MeanImprovement <- mu
    centered <- x - mu
    scale <- max(abs(centered))
    if (scale == 0) {
      result$HACStatus <- if (mu == 0) {
        "IdenticalLossPaths"
      } else {
        "ConstantNonzeroDifference"
      }
      if (mu == 0) {
        result$HACVariance <- 0
        result$HACStandardError <- 0
        result$DMStatistic <- 0
        result$HACPValue <- 1
        result$HACLower95 <- 0
        result$HACUpper95 <- 0
      }
      return(result)
    }
    z <- centered / scale
    S <- sum(z^2) / n
    lag <- min(as.integer(lag), n - 1L)
    if (lag > 0L) {
      for (k in seq_len(lag)) {
        gamma <- sum(z[(k + 1L):n] * z[seq_len(n - k)]) / n
        weight <- 1 - k / (lag + 1)
        S <- S + 2 * weight * gamma
      }
    }
    if (!is.finite(S) || S <= 0) {
      result$HACStatus <- "NonpositiveLongRunVariance"
      return(result)
    }
    S <- S * scale^2

    se <- sqrt(S / n)
    statistic <- mu / se
    critical <- qnorm(1 - (1 - confidence) / 2)

    result$HACVariance <- S
    result$HACStandardError <- se
    result$DMStatistic <- statistic
    result$HACPValue <- 2 * pnorm(-abs(statistic))
    result$HACLower95 <- mu - critical * se
    result$HACUpper95 <- mu + critical * se
    result$HACStatus <- "Calculated"
    result
  }

################################################################################
# 6.2 Numerical Checks for the HAC Estimator
################################################################################

  set.seed(settings$Seed + 16001L)
  unit_series <- rnorm(310L)
  unit_hac <- hac_mean_test(unit_series, lag = 0L)
  expected_se <- sqrt(mean((unit_series - mean(unit_series))^2) / length(unit_series))
  stopifnot(abs(unit_hac$HACStandardError - expected_se) <= 1e-12)
  unit_zero <- hac_mean_test(rep(0, 310L), lag = 7L)
  stopifnot(unit_zero$HACPValue == 1, unit_zero$HACStatus == "IdenticalLossPaths")
  unit_positive <- hac_mean_test(unit_series + 1, lag = 7L)
  unit_negative <- hac_mean_test(-(unit_series + 1), lag = 7L)
  stopifnot(
    abs(unit_positive$DMStatistic + unit_negative$DMStatistic) <= 1e-10,
    abs(unit_positive$HACPValue - unit_negative$HACPValue) <= 1e-12
  )

  announce("HAC mean-test numerical unit checks: PASSED")


################################################################################
# 7. PAIRED MOVING-BLOCK BOOTSTRAP
################################################################################

################################################################################
# 7.1 Blocks of Consecutive Delivery Dates
################################################################################

  # Draw overlapping blocks with replacement. Trim the last block so
  # each sample has the same number of dates as the original series.
  make_block_indices <- function(n, block_length, replications, seed) {
    stopifnot(
      block_length >= 1L,
      block_length <= n,
      replications >= 1L
    )
    set.seed(seed)
    blocks_required <- ceiling(n / block_length)
    result <- matrix(NA_integer_, nrow = n, ncol = replications)

    for (b in seq_len(replications)) {
      starts <- sample.int(
        n - block_length + 1L,
        size = blocks_required,
        replace = TRUE
      )
      index <- unlist(
        lapply(
          starts,
          function(s) {
            seq.int(from = s, length.out = block_length)
          }
        ),
        use.names = FALSE
      )
      result[, b] <- index[seq_len(n)]
    }
    stopifnot(all(result >= 1L), all(result <= n))
    result
  }

################################################################################
# 7.2 Frequency of Each Date in a Bootstrap Sample
################################################################################

  # Each column counts how often each date enters one draw.
  # Use the same dates for every market, delivery hour and model.
  indices_to_counts <- function(index, n) {
    result <- vapply(
      seq_len(ncol(index)),
      function(b) {
        tabulate(index[, b], nbins = n)
      },
      integer(n)
    )
    stopifnot(all(colSums(result) == n))
    result
  }

  bootstrap_indices <- list()
  bootstrap_counts <- list()

  for (L in settings$BlockLengths) {
    key <- as.character(L)
    bootstrap_indices[[key]] <- make_block_indices(
      n = n_test,
      block_length = L,
      replications = B,
      seed = settings$Seed + 16000L + L
    )
    bootstrap_counts[[key]] <- indices_to_counts(bootstrap_indices[[key]], n_test)
    cat("Bootstrap indices generated:", L, "days |", B, "replications\n")
  }

  bootstrap_index_audit <- rbindlist(
    lapply(
      settings$BlockLengths,
      function(L) {
        M <- bootstrap_indices[[as.character(L)]]
        C <- bootstrap_counts[[as.character(L)]]
        data.table(
          BlockLength = L,
          Replications = ncol(M),
          ObservationsPerReplication = nrow(M),
          MinimumIndex = min(M),
          MaximumIndex = max(M),
          MaximumCountError = max(abs(colSums(C) - n_test)),
          Valid = TRUE
        )
      }
    )
  )

  write_table(bootstrap_index_audit, "08_BootstrapIndexValidation")

################################################################################
# 7.3 Tests and Confidence Intervals for Mean Differences
################################################################################

  # Centre the bootstrap means at their simulated average. End dates
  # appear in fewer of the available blocks than dates in the middle.
  bootstrap_mean_test <- function(x, counts, confidence = settings$ConfidenceLevel) {
    result <- list(
      BootstrapMean = NA_real_,
      BootstrapSE = NA_real_,
      BootstrapPValue = NA_real_,
      BootstrapLower95 = NA_real_,
      BootstrapUpper95 = NA_real_,
      BootstrapStatus = "Unavailable"
    )
    if (any(!is.finite(x))) {
      result$BootstrapStatus <- "NonfiniteInput"
      return(result)
    }
    mu <- mean(x)
    if (all(x == 0)) {
      result$BootstrapMean <- 0
      result$BootstrapSE <- 0
      result$BootstrapPValue <- 1
      result$BootstrapLower95 <- 0
      result$BootstrapUpper95 <- 0
      result$BootstrapStatus <- "IdenticalLossPaths"
      return(result)
    }
    if (max(x) == min(x)) {
      result$BootstrapStatus <- "ConstantNonzeroDifference"
      return(result)
    }
    boot_mean <- as.numeric(crossprod(x, counts)) / length(x)
    centered <- boot_mean - mean(boot_mean)
    alpha <- 1 - confidence
    q <- quantile(
      centered,
      probs = c(alpha / 2, 1 - alpha / 2),
      names = FALSE,
      type = 8
    )
    p <- (1 + sum(abs(centered) >= abs(mu))) / (length(centered) + 1)

    result$BootstrapMean <- mean(boot_mean)
    result$BootstrapSE <- sd(boot_mean)
    result$BootstrapPValue <- p
    result$BootstrapLower95 <- mu - q[2L]
    result$BootstrapUpper95 <- mu - q[1L]
    result$BootstrapStatus <- "Calculated"
    result
  }

################################################################################
# 7.4 Numerical Checks for the Bootstrap
################################################################################

  unit_indices <- make_block_indices(
    n = 310L,
    block_length = 7L,
    replications = 50L,
    seed = 2027L
  )
  unit_counts <- indices_to_counts(unit_indices, 310L)

  unit_direct <- vapply(
    seq_len(ncol(unit_indices)),
    function(b) {
      mean(unit_series[unit_indices[, b]])
    },
    numeric(1)
  )

  unit_weighted <- as.numeric(crossprod(unit_series, unit_counts)) / 310
  stopifnot(max(abs(unit_direct - unit_weighted)) <= 1e-12)
  unit_bootstrap <- bootstrap_mean_test(rep(0, 310L), unit_counts)
  stopifnot(unit_bootstrap$BootstrapPValue == 1)

  announce("Paired moving block bootstrap unit tests: PASSED")


################################################################################
# 8. PAIRED TESTS OF PREDICTIVE ACCURACY
################################################################################

################################################################################
# 8.1 HAC and Bootstrap Tests by Loss Measure
################################################################################

  # For each series, pair each HAC lag with the same block length.
  series_ids <- sort(unique(all_daily$SeriesID))
  test_results <- vector("list", length(series_ids))

  for (i in seq_along(series_ids)) {
    current_id <- series_ids[i]
    a <- all_daily[SeriesID == current_id]
    setorder(a, Date)
    check_dates(a$Date)
    x <- a$LossImprovement
    results <- vector("list", length(settings$BlockLengths))

    for (j in seq_along(settings$BlockLengths)) {
      L <- settings$BlockLengths[j]
      lag <- settings$HACLags[j]
      hac <- hac_mean_test(x, lag = lag)
      boot <- bootstrap_mean_test(x, bootstrap_counts[[as.character(L)]])
      results[[j]] <- as.data.table(
        c(
          list(
            SeriesID = current_id,
            BlockLength = L,
            HACLag = lag
          ),
          hac,
          boot
        )
      )
    }
    test_results[[i]] <- rbindlist(results)
    if (i %% 25L == 0L || i == length(series_ids)) {
      cat(
        sprintf(
          "[%05d/%05d] Metric-level inference series completed\n",
          i,
          length(series_ids)
        )
      )
      flush.console()
    }
  }

################################################################################
# 8.2 Test Results and Rejection Indicators
################################################################################

  inference_results <- rbindlist(test_results)

  rm(test_results)
  invisible(gc())

  inference_results <- merge(
    inference_results,
    series_metadata,
    by = "SeriesID",
    all.x = TRUE,
    sort = FALSE
  )
  stopifnot(nrow(inference_results) == length(series_ids) * 3L)
  inference_results[,
    SignificantHAC := !is.na(HACPValue) &
      HACPValue < settings$SignificanceLevel
  ]
  inference_results[,
    SignificantBootstrap := !is.na(BootstrapPValue) &
      BootstrapPValue < settings$SignificanceLevel
  ]

  announce("Complete daily HAC and bootstrap inference: PASSED")


################################################################################
# 9. MULTIPLE TESTING
################################################################################

################################################################################
# 9.1 Holm Adjustments by Family and Domain
################################################################################

  # Adjust separately within the specified comparison families and across
  # the wider sets of tests in each domain.
  inference_results[,
    HACPValueHolm := adjust_holm(HACPValue),
    by = .(MultiplicityFamily, BlockLength, HACLag)
  ]
  inference_results[,
    BootstrapPValueHolm := adjust_holm(BootstrapPValue),
    by = .(MultiplicityFamily, BlockLength, HACLag)
  ]
  inference_results[,
    HACPValueDomainHolm := adjust_holm(HACPValue),
    by = .(Domain, BlockLength, HACLag)
  ]
  inference_results[,
    BootstrapPValueDomainHolm := adjust_holm(BootstrapPValue),
    by = .(Domain, BlockLength, HACLag)
  ]

  inference_results[,
    Interpretation := fcase(
      !is.finite(MeanImprovement),
      "Unavailable",
      MeanImprovement > 0 & !is.na(BootstrapPValueHolm) &
        BootstrapPValueHolm < 0.05,
      "AlternativeSignificantlyBetter",
      MeanImprovement < 0 & !is.na(BootstrapPValueHolm) &
        BootstrapPValueHolm < 0.05,
      "BaselineSignificantlyBetter",
      default = "NoAdjustedSignificantDifference"
    )
  ]

################################################################################
# 9.2 Primary Seven-Day Comparisons
################################################################################

  primary_inference <- inference_results[
    BlockLength == settings$PrimaryBlockLength & HACLag == settings$PrimaryHACLag
  ]
  stopifnot(nrow(primary_inference) == length(series_ids))
  write_table(inference_results, "09_CompleteHACBootstrapInference")
  write_table(primary_inference, "10_PrimarySevenDayStatisticalInference")

################################################################################
# 9.3 Rejection Frequencies
################################################################################

  hypothesis_family_summary <- primary_inference[,
    .(
      Tests = .N,
      AvailableHACTests = sum(is.finite(HACPValue)),
      AvailableBootstrapTests = sum(is.finite(BootstrapPValue)),
      NominalHACRejections = sum(HACPValue < 0.05, na.rm = TRUE),
      NominalBootstrapRejections = sum(BootstrapPValue < 0.05, na.rm = TRUE),
      HolmHACRejections = sum(HACPValueHolm < 0.05, na.rm = TRUE),
      HolmBootstrapRejections = sum(BootstrapPValueHolm < 0.05, na.rm = TRUE),
      DomainHolmHACRejections = sum(HACPValueDomainHolm < 0.05, na.rm = TRUE),
      DomainHolmBootstrapRejections =
        sum(BootstrapPValueDomainHolm < 0.05, na.rm = TRUE),
      SignificantAlternativeImprovements =
        sum(Interpretation == "AlternativeSignificantlyBetter"),
      SignificantBaselineImprovements =
        sum(Interpretation == "BaselineSignificantlyBetter")
    ),
    by = .(Domain, ComparisonFamily, Metric)
  ]

  write_table(hypothesis_family_summary, "11_HypothesisFamilyRejectionSummary")

  significance_summary <- primary_inference[,
    .(
      Tests = .N,
      AvailableHACTests = sum(is.finite(HACPValue)),
      AvailableBootstrapTests = sum(is.finite(BootstrapPValue)),
      NominalHACRejections = sum(HACPValue < 0.05, na.rm = TRUE),
      NominalBootstrapRejections = sum(BootstrapPValue < 0.05, na.rm = TRUE),
      HolmHACRejections = sum(HACPValueHolm < 0.05, na.rm = TRUE),
      HolmBootstrapRejections = sum(BootstrapPValueHolm < 0.05, na.rm = TRUE)
    ),
    by = Domain
  ]

  write_table(significance_summary, "12_DomainStatisticalInferenceSummary")

  cat("\nSTATISTICAL INFERENCE SUMMARY BY DOMAIN\n")
  print(significance_summary)


################################################################################
# 10. SENSITIVITY TO LAG AND BLOCK LENGTH
################################################################################

################################################################################
# 10.1 Results for 7, 14 and 28 Days
################################################################################

  inference_sensitivity <- inference_results[,
    .(
      Specifications = .N,
      MeanImprovement = safe_mean(MeanImprovement),
      MinimumHACPValue = if (all(is.na(HACPValue))) {
        NA_real_
      } else {
        min(HACPValue, na.rm = TRUE)
      },
      MaximumHACPValue = if (all(is.na(HACPValue))) {
        NA_real_
      } else {
        max(HACPValue, na.rm = TRUE)
      },
      MinimumBootstrapPValue = if (all(is.na(BootstrapPValue))) {
        NA_real_
      } else {
        min(BootstrapPValue, na.rm = TRUE)
      },
      MaximumBootstrapPValue = if (all(is.na(BootstrapPValue))) {
        NA_real_
      } else {
        max(BootstrapPValue, na.rm = TRUE)
      },
      AvailableBootstrapSpecifications = sum(is.finite(BootstrapPValue)),
      SignificantAtAllBlockLengths =
        all(is.finite(BootstrapPValue) & BootstrapPValue < 0.05),
      HolmSignificantAtAllBlockLengths =
        all(is.finite(BootstrapPValueHolm) & BootstrapPValueHolm < 0.05),
      SignificanceChanges = uniqueN(SignificantBootstrap) > 1L
    ),
    by = SeriesID
  ]

################################################################################
# 10.2 Verification of All Three Specifications
################################################################################


  inference_sensitivity <- merge(
    inference_sensitivity,
    series_metadata,
    by = "SeriesID",
    all.x = TRUE
  )
  write_table(inference_sensitivity, "13_HACBootstrapSensitivity")
  stopifnot(all(inference_sensitivity$Specifications == 3L))


################################################################################
# 11. INFLUENCE OF INDIVIDUAL DELIVERY DATES
################################################################################

################################################################################
# 11.1 Largest Daily Loss Differences and Their Contributions
################################################################################

  # Check whether a small number of dates account for the difference in losses.
  influence_diagnostics <- all_daily[,
    {
      x <- as.double(LossImprovement)
      if (any(!is.finite(x)) || length(x) <= 5L) {
        list(
          MeanImprovement = NA_real_,
          MaximumAbsoluteDailyImprovement = NA_real_,
          MostInfluentialDate = NA_real_,
          LargestDayAbsoluteShare = NA_real_,
          TopFiveDaysAbsoluteShare = NA_real_,
          MeanExcludingLargestAbsoluteDay = NA_real_,
          MeanExcludingTopFiveAbsoluteDays = NA_real_,
          DirectionChangesWithoutLargestDay = NA,
          DirectionChangesWithoutTopFiveDays = NA
        )
      } else {
        order_index <- order(abs(x), decreasing = TRUE)
        total_absolute <- as.double(sum(abs(x)))
        original_mean <- as.double(mean(x))
        mean_one <- as.double(mean(x[-order_index[1L]]))
        mean_five <- as.double(mean(x[-order_index[1:5]]))
        list(
          MeanImprovement = original_mean,
          MaximumAbsoluteDailyImprovement = as.double(max(abs(x))),
          MostInfluentialDate = as.double(Date[order_index[1L]]),
          LargestDayAbsoluteShare =
            as.double(safe_ratio(abs(x[order_index[1L]]), total_absolute)),
          TopFiveDaysAbsoluteShare =
            as.double(safe_ratio(sum(abs(x[order_index[1:5]])), total_absolute)),
          MeanExcludingLargestAbsoluteDay = mean_one,
          MeanExcludingTopFiveAbsoluteDays = mean_five,
          DirectionChangesWithoutLargestDay =
            as.logical(sign(original_mean) != sign(mean_one)),
          DirectionChangesWithoutTopFiveDays =
            as.logical(sign(original_mean) != sign(mean_five))
        )
      }
    },
    by = SeriesID
  ]

################################################################################
# 11.2 Delivery Date Format
################################################################################

  influence_diagnostics[,
    MostInfluentialDate := as.Date(MostInfluentialDate, origin = "1970-01-01")
  ]

################################################################################
# 11.3 Verification of Influence Measures
################################################################################

  stopifnot(
    nrow(influence_diagnostics) == nrow(series_metadata),
    !anyDuplicated(influence_diagnostics$SeriesID),
    setequal(influence_diagnostics$SeriesID, series_metadata$SeriesID),
    is.double(influence_diagnostics$MeanImprovement),
    is.double(influence_diagnostics$MaximumAbsoluteDailyImprovement),
    inherits(influence_diagnostics$MostInfluentialDate, "Date"),
    all(
      influence_diagnostics$MostInfluentialDate[
        !is.na(influence_diagnostics$MostInfluentialDate)
      ] %in% forecast_dates
    ),
    is.logical(influence_diagnostics$DirectionChangesWithoutLargestDay),
    is.logical(influence_diagnostics$DirectionChangesWithoutTopFiveDays)
  )

  influence_diagnostics <- merge(
    influence_diagnostics,
    series_metadata,
    by = "SeriesID",
    all.x = TRUE
  )
  stopifnot(nrow(influence_diagnostics) == nrow(series_metadata))
  write_table(influence_diagnostics, "14_DailyLossInfluenceDiagnostics")

################################################################################
# 11.4 Summary of Influential Dates
################################################################################

  cat("\n============================================================\n")
  cat("DAILY LOSS INFLUENCE DIAGNOSTICS\n")
  cat("============================================================\n")
  cat("\nComparison series:", nrow(influence_diagnostics), "\n")
  cat(
    "Available influence diagnostics:",
    sum(is.finite(influence_diagnostics$MeanImprovement)),
    "\n"
  )
  cat(
    "Unavailable influence diagnostics:",
    sum(!is.finite(influence_diagnostics$MeanImprovement)),
    "\n"
  )
  cat(
    "Direction changes after excluding largest day:",
    sum(influence_diagnostics$DirectionChangesWithoutLargestDay, na.rm = TRUE),
    "\n"
  )
  cat(
    "Direction changes after excluding five largest days:",
    sum(influence_diagnostics$DirectionChangesWithoutTopFiveDays, na.rm = TRUE),
    "\n"
  )

  announce("Extreme daily loss influence analysis completed.")


################################################################################
# 12. LOSS MATRICES FOR MODEL CONFIDENCE SETS
################################################################################

################################################################################
# 12.1 Loss Matrices from Scripts 13-15
################################################################################

  collect_matrices <- function(object, prefix = "", depth = 0L, max_depth = 4L) {
    result <- list()
    if (is.matrix(object) && is.numeric(object)) {
      if (
        nrow(object) == n_test && ncol(object) >= 2L && !is.null(colnames(object))
      ) {
        result[[prefix]] <- object
      }
      return(result)
    }
    if (
      is.data.frame(object) ||
      !is.list(object) ||
      depth >= max_depth
    ) {
      return(result)
    }
    if (is.null(names(object))) {
      return(result)
    }
    for (nm in names(object)) {
      next_prefix <- if (nzchar(prefix)) {
        paste(prefix, nm, sep = "$")
      } else {
        nm
      }
      result <- c(
        result,
        collect_matrices(object[[nm]], next_prefix, depth + 1L, max_depth)
      )
    }
    result
  }

  forecast_matrix_candidates <- collect_matrices(forecast_inputs)

  forecast_matrices <- forecast_matrix_candidates[
    grepl(
      "LossMatrix|LossMatrices|MCS",
      names(forecast_matrix_candidates),
      ignore.case = TRUE
    )
  ]

  if (!length(forecast_matrices)) {
    stop("No forecast loss matrices identified. ", "Inspect names(forecast_inputs).")
  }
  risk_matrices <- get_required(risk_inputs, "RiskLossMatrices")
  route_risk_matrices <- get_required(risk_inputs, "RouteRiskLossMatrices")
  hedge_matrices <- get_required(hedge_inputs, "HedgeLossMatrices")
  stopifnot(
    length(risk_matrices) == 12L,
    length(route_risk_matrices) == 12L,
    length(hedge_matrices) == 2L
  )

  cat("\nForecast MCS matrices recovered:\n")
  print(names(forecast_matrices))

################################################################################
# 12.2 Benchmark Forecasts on Common Observations
################################################################################

  benchmark_eligible <- benchmark_forecasts[BacktestEligible == 1]
  stopifnot(
    nrow(benchmark_eligible) == 297520L,
    all(c("RealizedSpread", "PredictiveMean", "CRPS") %in% names(benchmark_eligible))
  )

  benchmark_eligible[, InferenceSquaredError := (RealizedSpread - PredictiveMean)^2]
  benchmark_eligible[, InferenceAbsoluteError := abs(RealizedSpread - PredictiveMean)]

  main_forecast_metrics <- c(
    "InferenceSquaredError",
    "InferenceAbsoluteError",
    "CRPS"
  )
  main_forecast_matrices <- list()

  for (metric in main_forecast_metrics) {
    daily <- benchmark_eligible[,
      .(DailyLoss = mean(get(metric))),
      by = .(Date, Benchmark)
    ]
    wide <- dcast(daily, Date ~ Benchmark, value.var = "DailyLoss")
    setorder(wide, Date)
    check_dates(wide$Date)
    M <- as.matrix(wide[, setdiff(names(wide), "Date"), with = FALSE])
    rownames(M) <- as.character(wide$Date)
    stopifnot(
      nrow(M) == 310L,
      ncol(M) == 8L,
      all(is.finite(M))
    )
    main_forecast_matrices[[metric]] <- M
  }

  rm(benchmark_forecasts, benchmark_eligible)
  invisible(gc())

################################################################################
# 12.3 Matrix Names, Dimensions and Delivery Dates
################################################################################

  prefix_list <- function(x, prefix) {
    names(x) <- paste(prefix, names(x), sep = "__")
    x
  }

  mcs_inputs <- c(
    prefix_list(main_forecast_matrices, "ForecastMain"),
    prefix_list(forecast_matrices, "ForecastSaved"),
    prefix_list(risk_matrices, "RiskBenchmark"),
    prefix_list(route_risk_matrices, "RiskRoute"),
    prefix_list(hedge_matrices, "Hedge")
  )

  mcs_inputs <- c(mcs_inputs, prefix_list(cross_matrices, "CrossedHedge"))
  stopifnot(!anyDuplicated(names(mcs_inputs)))

  mcs_input_audit <- rbindlist(
    lapply(
      names(mcs_inputs),
      function(nm) {
        M <- mcs_inputs[[nm]]
        stopifnot(
          is.matrix(M),
          nrow(M) == 310L,
          !anyDuplicated(colnames(M))
        )
        expected_dates <- as.character(forecast_dates)
        dates_verified <- identical(rownames(M), expected_dates)
        if (!dates_verified) {
          stop("MCS date alignment not established for ", nm)
        }
        data.table(
          Matrix = nm,
          Observations = nrow(M),
          OriginalModels = ncol(M),
          FiniteModels = sum(colSums(!is.finite(M)) == 0L),
          DateAlignmentVerified = dates_verified
        )
      }
    )
  )

  write_table(mcs_input_audit, "15_ModelConfidenceSetInputValidation")


################################################################################
# 13. MODEL CONFIDENCE SETS
################################################################################

################################################################################
# 13.1 Models with Identical Loss Paths
################################################################################

  # Keep one representative of each group with the same loss path.
  collapse_identical_models <- function(M, tolerance = settings$DuplicateTolerance) {
    representatives <- integer(0)
    representative_index <- integer(ncol(M))
    for (j in seq_len(ncol(M))) {
      match_index <- NA_integer_
      if (length(representatives)) {
        for (k in representatives) {
          scale <- max(1, abs(M[, j]), abs(M[, k]))
          difference <- max(abs(M[, j] - M[, k]))
          if (difference <= tolerance * scale) {
            match_index <- k
            break
          }
        }
      }
      if (is.na(match_index)) {
        representatives <- c(representatives, j)
        match_index <- j
      }
      representative_index[j] <- match_index
    }
    mapping <- data.table(
      Model = colnames(M),
      Representative = colnames(M)[representative_index],
      IsRepresentative = seq_len(ncol(M)) == representative_index
    )
    list(Matrix = M[, representatives, drop = FALSE], Mapping = mapping)
  }

################################################################################
# 13.2 Hansen-Lunde-Nason Range Statistic
################################################################################

  # The range statistic is the largest absolute standardised difference
  # in mean losses among the remaining models.
  mcs_range <- function(M, counts, matrix_name, block_length) {
    stopifnot(
      is.matrix(M),
      is.matrix(counts),
      nrow(M) == nrow(counts),
      ncol(M) >= 1L,
      ncol(counts) >= 1L,
      all(is.finite(M)),
      all(is.finite(counts)),
      all(counts >= 0),
      all(counts == floor(counts)),
      all(colSums(counts) == nrow(M)),
      !is.null(colnames(M)),
      !anyDuplicated(colnames(M))
    )
    n_observations <- nrow(M)
    n_bootstrap <- ncol(counts)
    collapsed <- collapse_identical_models(M)
    X <- collapsed$Matrix
    mapping <- collapsed$Mapping
    m <- ncol(X)
    model_names <- colnames(X)
    means <- colMeans(X)
    stopifnot(
      m >= 1L,
      length(means) == m,
      all(is.finite(means))
    )

    # Use the same date counts for every model in a bootstrap sample.
    boot_means <- crossprod(counts, X) / n_observations
    stopifnot(
      nrow(boot_means) == n_bootstrap,
      ncol(boot_means) == m,
      all(is.finite(boot_means))
    )
    centered_boot <- sweep(boot_means, 2L, colMeans(boot_means), "-")
    stopifnot(
      nrow(centered_boot) == n_bootstrap,
      ncol(centered_boot) == m,
      all(is.finite(centered_boot))
    )

    remaining <- seq_len(m)

    adjusted_p <- setNames(rep(NA_real_, m), model_names)
    elimination_order <- setNames(rep(NA_integer_, m), model_names)

    step_results <- list()

    running_p <- 0
    step <- 0L

    pairs <- if (m >= 2L) {
      combn(m, 2L)
    } else {
      matrix(integer(0), nrow = 2L)
    }
    n_pairs <- ncol(pairs)
    stopifnot(n_pairs == choose(m, 2L))
    observed_t <- numeric(n_pairs)

    # Rows index bootstrap draws and columns index pairs of models.
    bootstrap_t <- matrix(0, nrow = n_bootstrap, ncol = n_pairs)
    pair_available <- rep(TRUE, n_pairs)
    stopifnot(nrow(bootstrap_t) == ncol(counts), ncol(bootstrap_t) == n_pairs)

    if (n_pairs > 0L) {
      for (k in seq_len(n_pairs)) {
        i <- pairs[1L, k]
        j <- pairs[2L, k]
        boot_d <- centered_boot[, i] - centered_boot[, j]
        stopifnot(length(boot_d) == n_bootstrap)
        se <- sd(boot_d)
        observed_difference <- means[i] - means[j]
        if (!is.finite(se) || se <= 0) {
          # A non-zero constant loss difference has no estimable standard error.
          pair_available[k] <- FALSE
          observed_t[k] <- NA_real_
          bootstrap_t[, k] <- NA_real_
        } else {
          observed_t[k] <- observed_difference / se
          bootstrap_t[, k] <- boot_d / se
          stopifnot(is.finite(observed_t[k]), all(is.finite(bootstrap_t[, k])))
        }
      }
    }
    if (any(!pair_available)) {
      unavailable <- copy(mapping)
      unavailable[, Matrix := matrix_name]
      unavailable[, BlockLength := block_length]
      unavailable[, MCSPValue := NA_real_]
      unavailable[, EliminationOrder := NA_integer_]
      unavailable[, Included90 := NA]
      unavailable[, Included95 := NA]
      unavailable[, MCSStatus := "UnstudentizablePairwiseDifference"]
      return(
        list(
          Models = unavailable,
          Steps = data.table(
            Matrix = matrix_name,
            BlockLength = block_length,
            Step = NA_integer_,
            RemainingModels = m,
            Statistic = NA_real_,
            StepPValue = NA_real_,
            AdjustedPValue = NA_real_,
            EliminatedModel = NA_character_,
            Status = "UnstudentizablePairwiseDifference"
          ),
          Mapping = mapping
        )
      )
    }

    # Recompute the range over the remaining pairs after each elimination.
    while (length(remaining) > 1L) {
      step <- step + 1L
      active_pairs <- which(pairs[1L, ] %in% remaining & pairs[2L, ] %in% remaining)
      stopifnot(
        length(active_pairs) == choose(length(remaining), 2L),
        length(active_pairs) > 0L
      )
      statistic <- max(abs(observed_t[active_pairs]))
      stopifnot(is.finite(statistic), statistic >= 0)
      boot_max <- apply(abs(bootstrap_t[, active_pairs, drop = FALSE]), 1L, max)
      stopifnot(
        length(boot_max) == n_bootstrap,
        all(is.finite(boot_max)),
        all(boot_max >= 0)
      )

      # Add one to both the exceedance count and the number of draws.
      exceedances <- sum(boot_max >= statistic)
      p <- (1 + exceedances) / (n_bootstrap + 1L)
      stopifnot(
        exceedances >= 0L,
        exceedances <= n_bootstrap,
        is.finite(p),
        p >= 0,
        p <= 1
      )

      # The adjusted p-value cannot fall as the set becomes smaller.
      running_p <- max(running_p, p)

      # Eliminate the model with the largest standardised excess loss
      # against any other model still in the set.
      worst_statistics <- setNames(
        rep(-Inf, length(remaining)),
        as.character(remaining)
      )
      for (k in active_pairs) {
        i <- pairs[1L, k]
        j <- pairs[2L, k]
        worst_statistics[
          as.character(i)
        ] <- max(
          worst_statistics[as.character(i)],
          observed_t[k]
        )
        worst_statistics[
          as.character(j)
        ] <- max(
          worst_statistics[as.character(j)],
          -observed_t[k]
        )
      }
      stopifnot(all(is.finite(worst_statistics)))
      worst <- as.integer(names(worst_statistics)[which.max(worst_statistics)])
      stopifnot(length(worst) == 1L, worst %in% remaining)
      adjusted_p[model_names[worst]] <- running_p
      elimination_order[model_names[worst]] <- step
      step_results[[step]] <- data.table(
        Matrix = matrix_name,
        BlockLength = block_length,
        Step = step,
        RemainingModels = length(remaining),
        Statistic = statistic,
        StepPValue = p,
        AdjustedPValue = running_p,
        EliminatedModel = model_names[worst],
        Status = "Calculated"
      )
      remaining <- setdiff(remaining, worst)
    }
    stopifnot(length(remaining) == 1L)
    adjusted_p[model_names[remaining]] <- 1
    elimination_order[model_names[remaining]] <- m
    stopifnot(
      all(is.finite(adjusted_p)),
      all(adjusted_p >= 0),
      all(adjusted_p <= 1),
      !anyNA(elimination_order),
      setequal(unname(elimination_order), seq_len(m))
    )

    # Restore the identifiers of models that shared a loss path.
    result <- copy(mapping)
    result[, Matrix := matrix_name]
    result[, BlockLength := block_length]
    result[, MCSPValue := unname(adjusted_p[Representative])]
    result[, EliminationOrder := unname(elimination_order[Representative])]
    result[, Included90 := MCSPValue >= 0.10]
    result[, Included95 := MCSPValue >= 0.05]
    result[, MCSStatus := "Calculated"]
    result[, MeanLoss := colMeans(M)[match(Model, colnames(M))]]
    steps <- if (length(step_results)) {
      rbindlist(step_results)
    } else {
      data.table(
        Matrix = matrix_name,
        BlockLength = block_length,
        Step = 0L,
        RemainingModels = 1L,
        Statistic = 0,
        StepPValue = 1,
        AdjustedPValue = 1,
        EliminatedModel = NA_character_,
        Status = "AllModelsEquivalent"
      )
    }
    stopifnot(
      nrow(result) == ncol(M),
      !anyDuplicated(result$Model),
      all(is.finite(result$MCSPValue)),
      all(result$MCSPValue >= 0),
      all(result$MCSPValue <= 1),
      all(is.finite(result$MeanLoss)),
      all(result$Included95 | !result$Included90),
      any(result$Included90),
      any(result$Included95),
      all(steps$StepPValue >= 0),
      all(steps$StepPValue <= 1),
      all(steps$AdjustedPValue >= 0),
      all(steps$AdjustedPValue <= 1),
      all(diff(steps$AdjustedPValue) >= -1e-12)
    )
    list(
      Models = result,
      Steps = steps,
      Mapping = mapping
    )
  }

################################################################################
# 13.3 Numerical Checks for Model Elimination
################################################################################

  set.seed(settings$Seed + 16002L)
  unit_base <- rnorm(310L)

  unit_mcs_matrix <- cbind(
    ModelA = unit_base,
    ModelADuplicate = unit_base,
    ModelB = unit_base + rnorm(310L, mean = 2, sd = 0.2),
    ModelC = unit_base + rnorm(310L, mean = 4, sd = 0.2)
  )

  unit_mcs <- mcs_range(unit_mcs_matrix, bootstrap_counts[["7"]], "UnitTest", 7L)

  stopifnot(
    unit_mcs$Models[Model == "ModelA", Included90],
    unit_mcs$Models[Model == "ModelADuplicate", Included90],
    !unit_mcs$Models[Model == "ModelB", Included90],
    !unit_mcs$Models[Model == "ModelC", Included90],
    unit_mcs$Models[Model == "ModelADuplicate", Representative] == "ModelA"
  )

  unit_equivalent <- mcs_range(
    cbind(A = unit_base, B = unit_base),
    bootstrap_counts[["7"]],
    "EquivalentUnitTest",
    7L
  )

  stopifnot(all(unit_equivalent$Models$Included90))

  announce("Model Confidence Set numerical unit tests: PASSED")

################################################################################
# 13.4 Confidence Sets by Loss Measure and Block Length
################################################################################

  mcs_results <- list()
  mcs_steps <- list()
  mcs_duplicate_audit <- list()
  mcs_counter <- 0L
  total_mcs_tasks <- length(mcs_inputs) * length(settings$BlockLengths)

  for (nm in names(mcs_inputs)) {
    original_matrix <- mcs_inputs[[nm]]
    finite_columns <- colSums(!is.finite(original_matrix)) == 0L
    if (!all(finite_columns)) {
      # Skip a matrix with missing losses so all comparisons use common dates.
      for (L in settings$BlockLengths) {
        mcs_counter <- mcs_counter + 1L
        mcs_results[[mcs_counter]] <- data.table(
          Matrix = nm,
          BlockLength = L,
          Model = colnames(original_matrix),
          Representative = NA_character_,
          IsRepresentative = NA,
          MCSPValue = NA_real_,
          EliminationOrder = NA_integer_,
          Included90 = NA,
          Included95 = NA,
          MCSStatus = "NonfiniteMatrix"
        )
      }
      next
    }
    for (L in settings$BlockLengths) {
      mcs_counter <- mcs_counter + 1L
      result <- mcs_range(original_matrix, bootstrap_counts[[as.character(L)]], nm, L)
      mcs_results[[mcs_counter]] <- result$Models
      mcs_steps[[mcs_counter]] <- result$Steps
      mapping <- copy(result$Mapping)
      mapping[, Matrix := nm]
      mapping[, BlockLength := L]
      mcs_duplicate_audit[[mcs_counter]] <- mapping
      cat(
        sprintf(
          "[%03d/%03d] %s | Block %d | MCS completed\n",
          mcs_counter,
          total_mcs_tasks,
          nm,
          L
        )
      )
      flush.console()
      rm(result)
    }
  }

  mcs_results <- rbindlist(
    mcs_results,
    use.names = TRUE,
    fill = TRUE
  )
  mcs_steps <- rbindlist(
    mcs_steps,
    use.names = TRUE,
    fill = TRUE
  )
  mcs_duplicate_audit <- rbindlist(
    mcs_duplicate_audit,
    use.names = TRUE,
    fill = TRUE
  )
  stopifnot(mcs_counter == total_mcs_tasks)

  mcs_summary <- mcs_results[,
    .(
      OriginalModels = .N,
      UniqueRepresentativeModels = sum(IsRepresentative == TRUE, na.rm = TRUE),
      IncludedModels90 = if (all(is.na(Included90))) {
        NA_integer_
      } else {
        sum(Included90, na.rm = TRUE)
      },
      IncludedModels95 = if (all(is.na(Included95))) {
        NA_integer_
      } else {
        sum(Included95, na.rm = TRUE)
      },
      ConfidenceSet90 = paste(Model[which(Included90)], collapse = "; "),
      ConfidenceSet95 = paste(Model[which(Included95)], collapse = "; "),
      Status = paste(unique(MCSStatus), collapse = "; ")
    ),
    by = .(Matrix, BlockLength)
  ]

  write_table(mcs_results, "16_CompleteModelConfidenceSetResults")
  write_table(mcs_steps, "17_ModelConfidenceSetEliminationPaths")
  write_table(mcs_duplicate_audit, "18_ModelConfidenceSetDuplicateLossAudit")
  write_table(mcs_summary, "19_ModelConfidenceSetSummary")

  announce("Complete Model Confidence Set analysis completed.")


################################################################################
# 14. BOOTSTRAP ESTIMATES OF HEDGE RISK
################################################################################

################################################################################
# 14.1 Paired Hedged Innovations
################################################################################

  hedge_bootstrap <- as.data.table(get_required(hedge_inputs, "HedgeBootstrapInputs"))
  gas_bootstrap <- as.data.table(get_required(hedge_inputs, "GASBootstrapInputs"))
  hedge_bootstrap[, Date := as.Date(Date)]
  gas_bootstrap[, Date := as.Date(Date)]

  stopifnot(
    nrow(hedge_bootstrap) == 15L * 37190L,
    uniqueN(hedge_bootstrap$Strategy) == 15L,
    uniqueN(gas_bootstrap$PairID) == 39L,
    !anyDuplicated(hedge_bootstrap[, .(Strategy, PairID, Date)]),
    !anyDuplicated(gas_bootstrap[, .(Strategy, PairID, Date)])
  )

  announce("Original paired hedge realizations recovered.")

################################################################################
# 14.2 Weighted Tail Losses in C++
################################################################################

  # Sort the original losses once. Weight each observation by the number
  # of times its delivery date was drawn. Only the required fraction of
  # the boundary observation enters the tail average.
  cpp_source <- '
#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
#include <cmath>

using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix bootstrap_risk_cpp(
    NumericVector x,
    IntegerVector day,
    IntegerMatrix counts,
    NumericVector probabilities
) {

    int n = x.size();
    int T = counts.nrow();
    int B = counts.ncol();
    int P = probabilities.size();

    if (day.size() != n) {
        stop("Invalid day index length.");
    }

    std::vector<int> order(n);

    std::iota(order.begin(), order.end(), 0);

    std::sort(
        order.begin(),
        order.end(),
        [&](int i, int j) {
            return x[i] < x[j];
        }
    );

    std::vector<double> daily_n(T, 0.0);
    std::vector<double> daily_sum(T, 0.0);
    std::vector<double> daily_sum2(T, 0.0);

    for (int i = 0; i < n; ++i) {

        int d = day[i] - 1;

        if (d < 0 || d >= T) {
            stop("Day index outside valid range.");
        }

        if (!R_finite(x[i])) {
            stop("Nonfinite observation.");
        }

        daily_n[d] += 1.0;
        daily_sum[d] += x[i];
        daily_sum2[d] += x[i] * x[i];

    }

    NumericMatrix result(B, 3 + 2 * P);

    for (int b = 0; b < B; ++b) {

        double N = 0.0;
        double total = 0.0;
        double total2 = 0.0;

        for (int d = 0; d < T; ++d) {

            int w = counts(d, b);

            N += w * daily_n[d];
            total += w * daily_sum[d];
            total2 += w * daily_sum2[d];

        }

        if (N <= 1.0) {
            stop("Insufficient bootstrap observations.");
        }

        double mean = total / N;

        double variance =
            (total2 - total * total / N) /
            (N - 1.0);

        result(b, 0) = mean;
        result(b, 1) = variance;
        result(b, 2) = total2 / N;

        for (int p = 0; p < P; ++p) {

            double target_mass =
                probabilities[p] * N;

            double upper_remaining =
                target_mass;

            double lower_remaining =
                target_mass;

            double upper_total = 0.0;
            double lower_total = 0.0;

            for (
                int k = n - 1;
                k >= 0 && upper_remaining > 1e-10;
                --k
            ) {

                int i = order[k];

                int w = counts(day[i] - 1, b);

                if (w <= 0) {
                    continue;
                }

                double used = std::min(
                    upper_remaining,
                    static_cast<double>(w)
                );

                upper_total += used * x[i];

                upper_remaining -= used;

            }

            for (
                int k = 0;
                k < n && lower_remaining > 1e-10;
                ++k
            ) {

                int i = order[k];

                int w = counts(day[i] - 1, b);

                if (w <= 0) {
                    continue;
                }

                double used = std::min(
                    lower_remaining,
                    static_cast<double>(w)
                );

                lower_total += used * (-x[i]);

                lower_remaining -= used;

            }

            if (
                upper_remaining > 1e-7 ||
                lower_remaining > 1e-7
            ) {

                stop("Incomplete bootstrap tail mass.");

            }

            result(b, 3 + 2 * p) =
                upper_total / target_mass;

            result(b, 4 + 2 * p) =
                lower_total / target_mass;

        }

    }

    return result;

}
'

################################################################################
# 14.3 Weighted Tail Losses in R
################################################################################

  # The R version uses the same date counts and fractional tail weights.
  weighted_risk_r <- function(x, day, counts, probabilities) {
    stopifnot(
      length(x) == length(day), !anyNA(day), all(is.finite(x)),
      all(day >= 1L), all(day <= nrow(counts)),
      all(counts >= 0), all(counts == floor(counts))
    )
    by_day <- rowsum(cbind(x, x^2), day, reorder = TRUE)
    days <- as.integer(rownames(by_day))
    sums <- crossprod(counts[days, , drop = FALSE], by_day)
    n <- as.numeric(crossprod(counts, tabulate(day, nbins = nrow(counts))))
    stopifnot(all(n > 1))
    n_paths <- ncol(counts)
    values <- matrix(0, n_paths, 3L + 2L * length(probabilities))
    values[, 1L] <- sums[, 1L] / n
    values[, 2L] <- (sums[, 2L] - sums[, 1L]^2 / n) / (n - 1)
    values[, 3L] <- sums[, 2L] / n
    upper <- order(x, decreasing = TRUE)
    tail_mean <- function(loss, index, weights, mass) {
      size <- min(length(index), ceiling(2 * max(mass)) + 8L)
      repeat {
        j <- seq_len(size)
        w <- weights[index[j]]
        total <- cumsum(w)
        if (total[size] >= max(mass)) break
        if (size == length(index)) stop("Insufficient weighted observations.")
        size <- min(length(index), 2L * size)
      }
      k <- findInterval(mass, total)
      prefix <- c(0, cumsum(loss[j] * w))
      remaining <- mass - c(0, total)[k + 1L]
      (prefix[k + 1L] + remaining * loss[pmin(k + 1L, size)]) / mass
    }
    positive <- x[upper]
    negative <- -rev(positive)
    upper_day <- day[upper]
    lower_day <- rev(upper_day)
    positive_columns <- 2L + 2L * seq_along(probabilities)
    for (j in seq_len(n_paths)) {
      mass <- n[j] * probabilities
      values[j, positive_columns] <- tail_mean(positive, upper_day, counts[, j], mass)
      values[j, positive_columns + 1L] <- tail_mean(negative, lower_day, counts[, j], mass)
    }
    values
  }

  risk_engine <- weighted_risk_r
  engine_name <- "Base R"

################################################################################
# 14.4 Choice of Bootstrap Implementation
################################################################################

  if (requireNamespace("Rcpp", quietly = TRUE) && nzchar(Sys.which("make"))) {
    compiled <- new.env(parent = environment())
    available <- tryCatch({
      Rcpp::sourceCpp(
        code = cpp_source,
        env = compiled,
        rebuild = FALSE,
        showOutput = FALSE,
        verbose = FALSE
      )
      is.function(compiled$bootstrap_risk_cpp)
    }, error = function(e) {
      message("Using base R for the tail bootstrap. ", conditionMessage(e))
      FALSE
    })
    if (available) {
      risk_engine <- compiled$bootstrap_risk_cpp
      engine_name <- "Rcpp"
    }
  }

  announce(paste("Weighted risk bootstrap engine", engine_name))

  bootstrap_risk <- function(x, dates, counts) {
    stopifnot(length(x) == length(dates), all(is.finite(x)))
    day_index <- match(as.Date(dates), forecast_dates)
    stopifnot(!anyNA(day_index))
    result <- risk_engine(
      x,
      as.integer(day_index),
      counts,
      settings$TailProbabilities
    )
    colnames(result) <- c(
      "Mean",
      "Variance",
      "MSE",
      "PositiveES95",
      "NegativeES95",
      "PositiveES99",
      "NegativeES99"
    )
    stopifnot(all(is.finite(result)))
    result
  }

################################################################################
# 14.5 Reference Calculation of Empirical Expected Shortfall
################################################################################

  empirical_es_reference <- function(x, p) {
    n <- length(x)
    x <- sort(x, decreasing = TRUE)
    tail_mass <- n * p
    full <- floor(tail_mass)
    fractional <- tail_mass - full
    total <- if (full > 0L) {
      sum(x[seq_len(full)])
    } else {
      0
    }
    if (fractional > 0) {
      total <- total + fractional * x[full + 1L]
    }
    total / tail_mass
  }

  risk_statistics_reference <- function(x) {
    c(
      Mean = mean(x),
      Variance = var(x),
      MSE = mean(x^2),
      PositiveES95 = empirical_es_reference(x, 0.05),
      NegativeES95 = empirical_es_reference(-x, 0.05),
      PositiveES99 = empirical_es_reference(x, 0.01),
      NegativeES99 = empirical_es_reference(-x, 0.01)
    )
  }

################################################################################
# 14.6 Comparison with Explicitly Resampled Losses
################################################################################

  # Compare the weighted estimates with a sample that explicitly repeats
  # the observations for every date drawn.
  set.seed(settings$Seed + 16003L)
  unit_dates <- rep(forecast_dates, each = 5L)
  unit_values <- rt(length(unit_dates), df = 5)
  unit_counts <- bootstrap_counts[["7"]][, 1:20, drop = FALSE]
  unit_cpp <- bootstrap_risk(unit_values, unit_dates, unit_counts)

  unit_r <- t(
    vapply(
      seq_len(ncol(unit_counts)),
      function(b) {
        weight <- unit_counts[match(unit_dates, forecast_dates), b]
        resampled <- rep(unit_values, times = weight)
        risk_statistics_reference(resampled)
      },
      numeric(7)
    )
  )

  maximum_cpp_error <- max(abs(unit_cpp - unit_r))
  stopifnot(maximum_cpp_error <= 1e-8)
  cpp_unit_audit <- data.table(
    Replications = nrow(unit_cpp),
    Engine = engine_name,
    RiskMeasures = ncol(unit_cpp),
    MaximumAbsoluteError = maximum_cpp_error,
    Valid = TRUE
  )
  write_table(cpp_unit_audit, "20_NonlinearBootstrapCppValidation")

  announce("Independent nonlinear bootstrap validation: PASSED")


################################################################################
# 15. BOOTSTRAP SAMPLES FOR THE PRIMARY HEDGES
################################################################################

################################################################################
# 15.1 Strategies and Risk Measures
################################################################################

  hedge_strategies <- sort(unique(hedge_bootstrap$Strategy))
  stopifnot(
    length(hedge_strategies) == 15L,
    !anyNA(hedge_strategies),
    !anyDuplicated(hedge_strategies)
  )
  hedge_bootstrap_statistics <- list()
  hedge_observed_statistics <- list()
  hedge_bootstrap_audit_list <- list()
  bootstrap_counter <- 0L
  total_bootstrap_tasks <- length(hedge_strategies) * length(settings$BlockLengths)
  required_risk_statistics <- c(
    "Mean",
    "Variance",
    "MSE",
    "PositiveES95",
    "NegativeES95",
    "PositiveES99",
    "NegativeES99"
  )

################################################################################
# 15.2 Bootstrap Estimates by Strategy and Block Length
################################################################################

  # Recalculate each risk measure from the resampled innovations.
  for (i in seq_along(hedge_strategies)) {
    current_strategy <- hedge_strategies[i]
    a <- hedge_bootstrap[Strategy == current_strategy]
    setorder(a, PairID, Date)
    stopifnot(
      nrow(a) == 37190L,
      uniqueN(a$Date) == 310L,
      uniqueN(a$PairID) == 120L,
      all(is.finite(a$HedgedInnovation)),
      all(a$Date %in% forecast_dates),
      !anyDuplicated(a[, .(PairID, Date)])
    )
    observed <- risk_statistics_reference(a$HedgedInnovation)
    stopifnot(
      length(observed) == 7L,
      identical(names(observed), required_risk_statistics),
      all(is.finite(observed)),
      observed[["Variance"]] >= 0,
      observed[["MSE"]] >= 0
    )
    hedge_observed_statistics[[current_strategy]] <- observed
    strategy_bootstrap <- list()
    for (L in settings$BlockLengths) {
      key <- as.character(L)
      bootstrap_started <- Sys.time()
      counts <- bootstrap_counts[[key]]
      stopifnot(
        is.matrix(counts),
        nrow(counts) == 310L,
        ncol(counts) == settings$BootstrapReplications,
        all(is.finite(counts)),
        all(counts >= 0),
        all(colSums(counts) == 310L)
      )
      result <- bootstrap_risk(
        x = a$HedgedInnovation,
        dates = a$Date,
        counts = counts
      )
      stopifnot(
        is.matrix(result),
        nrow(result) == settings$BootstrapReplications,
        ncol(result) == 7L,
        identical(colnames(result), required_risk_statistics),
        all(is.finite(result)),
        all(result[, "Variance"] >= 0),
        all(result[, "MSE"] >= 0)
      )
      strategy_bootstrap[[key]] <- result
      bootstrap_counter <- bootstrap_counter + 1L
      bootstrap_runtime <- as.numeric(
        difftime(Sys.time(), bootstrap_started, units = "secs")
      )
      hedge_bootstrap_audit_list[[bootstrap_counter]] <-
        data.table(
          Strategy = current_strategy,
          BlockLength = as.integer(L),
          OriginalObservations = nrow(a),
          DeliveryDates = uniqueN(a$Date),
          MarketHourRelationships = uniqueN(a$PairID),
          BootstrapReplications = nrow(result),
          RiskMeasures = ncol(result),
          FiniteStatistics = sum(is.finite(result)),
          NonfiniteStatistics = sum(!is.finite(result)),
          MinimumBootstrapVariance = min(result[, "Variance"]),
          MaximumBootstrapVariance = max(result[, "Variance"]),
          MeanBootstrapVariance = mean(result[, "Variance"]),
          MeanBootstrapMSE = mean(result[, "MSE"]),
          RuntimeSeconds = bootstrap_runtime,
          Valid = TRUE
        )
      cat(
        sprintf(
          paste0(
            "[%02d/%02d] %s | ",
            "Block: %02d days | ",
            "Replications: %d | ",
            "Runtime: %.2f sec | PASSED\n"
          ),
          bootstrap_counter,
          total_bootstrap_tasks,
          current_strategy,
          L,
          nrow(result),
          bootstrap_runtime
        )
      )
      flush.console()
    }
    stopifnot(
      length(strategy_bootstrap) == length(settings$BlockLengths),
      setequal(names(strategy_bootstrap), as.character(settings$BlockLengths))
    )
    hedge_bootstrap_statistics[[current_strategy]] <- strategy_bootstrap
    cat(
      sprintf(
        "[%02d/15] %s | All nonlinear bootstrap statistics completed\n",
        i,
        current_strategy
      )
    )
    flush.console()
  }

################################################################################
# 15.3 Verification of Bootstrap Samples
################################################################################

  hedge_bootstrap_audit <- rbindlist(hedge_bootstrap_audit_list, use.names = TRUE)

  stopifnot(
    bootstrap_counter == 45L,
    nrow(hedge_bootstrap_audit) == 45L,
    length(hedge_bootstrap_statistics) == 15L,
    length(hedge_observed_statistics) == 15L,
    setequal(names(hedge_bootstrap_statistics), hedge_strategies),
    setequal(names(hedge_observed_statistics), hedge_strategies),
    all(hedge_bootstrap_audit$Valid),
    all(
      hedge_bootstrap_audit$BootstrapReplications == settings$BootstrapReplications
    ),
    all(hedge_bootstrap_audit$NonfiniteStatistics == 0L),
    !anyDuplicated(hedge_bootstrap_audit[, .(Strategy, BlockLength)])
  )

  write_table(hedge_bootstrap_audit, "20A_PrimaryHedgeBootstrapValidation")

################################################################################
# 15.4 Reconstruction of the Risk Measures in Script 15
################################################################################

  hedge_statistic_reconstruction <- rbindlist(
    lapply(
      hedge_strategies,
      function(nm) {
        reference <- hedge_overall[Strategy == nm]
        stopifnot(nrow(reference) == 1L)
        x <- hedge_observed_statistics[[nm]]
        stopifnot(all(is.finite(x)))
        data.table(
          Strategy = nm,
          VarianceError = abs(x[["Variance"]] - reference$HedgedVariance),
          MSEError = abs(x[["MSE"]] - reference$HedgedMSE),
          PositiveES95Error = abs(x[["PositiveES95"]] - reference$PositiveES95),
          NegativeES95Error = abs(x[["NegativeES95"]] - reference$NegativeES95),
          PositiveES99Error = abs(x[["PositiveES99"]] - reference$PositiveES99),
          NegativeES99Error = abs(x[["NegativeES99"]] - reference$NegativeES99)
        )
      }
    ),
    use.names = TRUE
  )

  error_columns <- setdiff(names(hedge_statistic_reconstruction), "Strategy")
  reconstruction_errors <- as.matrix(
    hedge_statistic_reconstruction[, ..error_columns]
  )
  maximum_hedge_statistic_reconstruction_error <- max(reconstruction_errors)

  stopifnot(
    nrow(hedge_statistic_reconstruction) == 15L,
    !anyDuplicated(hedge_statistic_reconstruction$Strategy),
    all(is.finite(reconstruction_errors)),
    maximum_hedge_statistic_reconstruction_error <= 1e-6
  )
  write_table(hedge_statistic_reconstruction, "21_HedgeRiskStatisticReconstruction")

################################################################################
# 15.5 Summary of the Hedge Bootstrap
################################################################################

  cat("\n============================================================\n")
  cat("PRIMARY NONLINEAR HEDGE BOOTSTRAP SUMMARY\n")
  cat("============================================================\n")
  cat("\nPrimary hedge strategies:", length(hedge_strategies), "\n")
  cat("Bootstrap block lengths:", paste(settings$BlockLengths, collapse = ", "), "\n")
  cat("Bootstrap replications per configuration:", settings$BootstrapReplications, "\n")
  cat("Completed bootstrap configurations:", nrow(hedge_bootstrap_audit), "\n")
  cat(
    "Total strategy-level bootstrap replications:",
    sum(hedge_bootstrap_audit$BootstrapReplications),
    "\n"
  )
  cat(
    "Total bootstrapped risk statistics:",
    sum(hedge_bootstrap_audit$FiniteStatistics),
    "\n"
  )
  cat(
    "Nonfinite bootstrap statistics:",
    sum(hedge_bootstrap_audit$NonfiniteStatistics),
    "\n"
  )
  cat(
    "Maximum original risk statistic reconstruction error:",
    format(
      maximum_hedge_statistic_reconstruction_error,
      scientific = TRUE,
      digits = 8
    ),
    "\n"
  )
  cat("Failed bootstrap configurations:", sum(!hedge_bootstrap_audit$Valid), "\n")
  cat(
    "Total nonlinear bootstrap runtime seconds:",
    round(sum(hedge_bootstrap_audit$RuntimeSeconds), 2),
    "\n"
  )
  cat("Original hedge statistics retained: TRUE\n")
  cat("Additional marginal estimations: 0\n")
  cat("Additional copula estimations: 0\n")
  cat("Additional predictive simulations: 0\n")

  announce("Original realized hedge risk measures reconstructed.")

  announce("All primary nonlinear hedge bootstrap configurations: PASSED")

################################################################################
# 15.6 Tests and Confidence Intervals for Nonlinear Statistics
################################################################################

  # Centre the nonlinear statistic separately for each comparison.
  nonlinear_bootstrap_inference <- function(
      observed,
      replications,
      confidence = settings$ConfidenceLevel
  ) {
    stopifnot(is.finite(observed), all(is.finite(replications)))
    alpha <- 1 - confidence
    centered <- replications - mean(replications)
    q <- quantile(
      centered,
      probs = c(alpha / 2, 1 - alpha / 2),
      names = FALSE,
      type = 8
    )
    p <- (1 + sum(abs(centered) >= abs(observed))) / (length(centered) + 1)
    data.table(
      ObservedImprovement = observed,
      BootstrapMeanImprovement = mean(replications),
      BootstrapSE = sd(replications),
      BootstrapPValue = p,
      BootstrapLower95 = observed - q[2L],
      BootstrapUpper95 = observed - q[1L],
      PercentileLower95 = unname(quantile(replications, alpha / 2, type = 8)),
      PercentileUpper95 = unname(quantile(replications, 1 - alpha / 2, type = 8))
    )
  }


################################################################################
# 16. HEDGE EFFECTIVENESS AND REALISED TAIL RISK
################################################################################

################################################################################
# 16.1 Paired Differences in Variance Reduction and Expected Shortfall
################################################################################

  nonlinear_pair_specs <- combn(hedge_strategies, 2L, simplify = FALSE)
  nonlinear_hedge_results <- list()
  counter <- 0L
  nonlinear_metrics <- c(
    "Variance",
    "MSE",
    "PositiveES95",
    "NegativeES95",
    "PositiveES99",
    "NegativeES99"
  )

  for (i in seq_along(nonlinear_pair_specs)) {
    baseline <- nonlinear_pair_specs[[i]][1L]
    alternative <- nonlinear_pair_specs[[i]][2L]
    original_a <- hedge_observed_statistics[[baseline]]
    original_b <- hedge_observed_statistics[[alternative]]
    for (L in settings$BlockLengths) {
      key <- as.character(L)
      a <- hedge_bootstrap_statistics[[baseline]][[key]]
      b <- hedge_bootstrap_statistics[[alternative]][[key]]
      unhedged <- hedge_bootstrap_statistics[["Unhedged"]][[key]]
      original_unhedged <- hedge_observed_statistics[["Unhedged"]]
      for (metric in nonlinear_metrics) {
        counter <- counter + 1L
        observed <- original_a[[metric]] - original_b[[metric]]
        boot <- a[, metric] - b[, metric]
        result <- nonlinear_bootstrap_inference(observed, boot)
        result[, Metric := metric]
        result[, BlockLength := L]
        result[, Baseline := baseline]
        result[, Alternative := alternative]
        result[, Comparison := paste0(alternative, "_vs_", baseline)]
        result[, ComparisonFamily := "AllPrimaryHedgePairs"]
        nonlinear_hedge_results[[counter]] <- result
      }
      observed_he <- (
        original_a[["Variance"]] - original_b[["Variance"]]
      ) / original_unhedged[["Variance"]]
      boot_he <- (a[, "Variance"] - b[, "Variance"]) / unhedged[, "Variance"]
      counter <- counter + 1L
      result <- nonlinear_bootstrap_inference(observed_he, boot_he)
      result[, Metric := "HedgeEffectiveness"]
      result[, BlockLength := L]
      result[, Baseline := baseline]
      result[, Alternative := alternative]
      result[, Comparison := paste0(alternative, "_vs_", baseline)]
      result[, ComparisonFamily := "AllPrimaryHedgePairs"]
      nonlinear_hedge_results[[counter]] <- result
    }
    if (i %% 10L == 0L || i == length(nonlinear_pair_specs)) {
      cat(sprintf("[%03d/105] Nonlinear hedge comparisons completed\n", i))
      flush.console()
    }
  }

  nonlinear_hedge_results <- rbindlist(nonlinear_hedge_results, use.names = TRUE)
  stopifnot(nrow(nonlinear_hedge_results) == 105L * 3L * 7L)
  nonlinear_hedge_results[,
    BootstrapPValueHolm := adjust_holm(BootstrapPValue),
    by = .(Metric, BlockLength, ComparisonFamily)
  ]
  write_table(nonlinear_hedge_results, "22_NonlinearVarianceAndESInference")

################################################################################
# 16.2 Confidence Intervals for Variance Reduction
################################################################################

  hedge_effectiveness_intervals <- list()
  counter <- 0L

  for (strategy in hedge_strategies) {
    original <- hedge_observed_statistics[[strategy]]
    original_unhedged <- hedge_observed_statistics[["Unhedged"]]
    for (L in settings$BlockLengths) {
      key <- as.character(L)
      a <- hedge_bootstrap_statistics[[strategy]][[key]]
      u <- hedge_bootstrap_statistics[["Unhedged"]][[key]]
      point <- 1 - original[["Variance"]] / original_unhedged[["Variance"]]
      boot <- 1 - a[, "Variance"] / u[, "Variance"]
      result <- nonlinear_bootstrap_inference(point, boot)
      result[, Strategy := strategy]
      result[, BlockLength := L]
      result[, VarianceEffectiveness := point]
      counter <- counter + 1L
      hedge_effectiveness_intervals[[counter]] <- result
    }
  }

  hedge_effectiveness_intervals <- rbindlist(hedge_effectiveness_intervals)
  write_table(hedge_effectiveness_intervals, "23_HedgeEffectivenessConfidenceIntervals")


################################################################################
# 17. GAS AND STATIC HEDGES
################################################################################

################################################################################
# 17.1 Selected Series and Sensitivity to Recovered Forecasts
################################################################################

  # Keep recovered forecasts in the main group. The second sample
  # excludes the recovered pair and hour as a sensitivity check.
  gas_sample_specs <- list(
    PrimaryGAS39 = unique(gas_bootstrap$PairID),
    ExPostRecoveryExclusion = setdiff(
      unique(gas_bootstrap$PairID),
      hedge_recovery_pair
    )
  )

  stopifnot(
    length(gas_sample_specs$PrimaryGAS39) == 39L,
    length(gas_sample_specs$ExPostRecoveryExclusion) == 38L
  )
  gas_nonlinear_results <- list()
  counter <- 0L

################################################################################
# 17.2 Bootstrap Comparisons by Sample
################################################################################

  for (sample_name in names(gas_sample_specs)) {
    pair_set <- gas_sample_specs[[sample_name]]
    a <- gas_bootstrap[Strategy == "StaticBIC" & PairID %in% pair_set]
    b <- gas_bootstrap[Strategy == "GAS" & PairID %in% pair_set]
    setorder(a, PairID, Date)
    setorder(b, PairID, Date)
    stopifnot(
      nrow(a) == nrow(b),
      identical(a$PairID, b$PairID),
      identical(a$Date, b$Date),
      max(abs(a$InnovationA - b$InnovationA)) <= 1e-10
    )
    original_a <- risk_statistics_reference(a$HedgedInnovation)
    original_b <- risk_statistics_reference(b$HedgedInnovation)
    original_unhedged <- risk_statistics_reference(a$InnovationA)
    for (L in settings$BlockLengths) {
      counts <- bootstrap_counts[[as.character(L)]]
      boot_a <- bootstrap_risk(a$HedgedInnovation, a$Date, counts)
      boot_b <- bootstrap_risk(b$HedgedInnovation, b$Date, counts)
      boot_u <- bootstrap_risk(a$InnovationA, a$Date, counts)
      for (metric in nonlinear_metrics) {
        result <- nonlinear_bootstrap_inference(
          original_a[[metric]] - original_b[[metric]],
          boot_a[, metric] - boot_b[, metric]
        )
        result[, Metric := metric]
        result[, Sample := sample_name]
        result[, BlockLength := L]
        result[, ComparedModels := length(pair_set)]
        counter <- counter + 1L
        gas_nonlinear_results[[counter]] <- result
      }
      result <- nonlinear_bootstrap_inference(
        (
          original_a[["Variance"]] - original_b[["Variance"]]
        ) /
          original_unhedged[["Variance"]],
        (boot_a[, "Variance"] - boot_b[, "Variance"]) / boot_u[, "Variance"]
      )
      result[, Metric := "HedgeEffectiveness"]
      result[, Sample := sample_name]
      result[, BlockLength := L]
      result[, ComparedModels := length(pair_set)]
      counter <- counter + 1L
      gas_nonlinear_results[[counter]] <- result
    }
    announce(paste("Nonlinear GAS inference completed:", sample_name))
  }

################################################################################
# 17.3 Adjusted Test Results
################################################################################

  gas_nonlinear_results <- rbindlist(gas_nonlinear_results)
  stopifnot(nrow(gas_nonlinear_results) == 2L * 3L * 7L)
  gas_nonlinear_results[,
    BootstrapPValueHolm := adjust_holm(BootstrapPValue),
    by = .(Sample, BlockLength)
  ]
  write_table(gas_nonlinear_results, "24_NonlinearGASHedgeInference")


################################################################################
# 18. RISK CALIBRATION AND HEDGE COMPARISONS
################################################################################

################################################################################
# 18.1 Daily VaR and Expected Shortfall Residuals
################################################################################

  daily_calibration <- as.data.table(
    get_required(risk_inputs, "DailyRiskCalibration")
  )
  daily_calibration[, Date := as.Date(Date)]
  stopifnot(nrow(daily_calibration) == 48L * 310L)

  calibration_series <- melt(
    daily_calibration,
    id.vars = c("Benchmark", "Exposure", "TailProbability", "Date"),
    measure.vars = c("DailyVaRResidual", "DailyESResidual"),
    variable.name = "ResidualType",
    value.name = "Residual",
    variable.factor = FALSE
  )

  calibration_series[,
    CalibrationID := .GRP,
    by = .(Benchmark, Exposure, TailProbability, ResidualType)
  ]
  calibration_ids <- unique(calibration_series$CalibrationID)
  stopifnot(length(calibration_ids) == 96L)
  calibration_results <- list()
  counter <- 0L

################################################################################
# 18.2 Separate Calibration Tests
################################################################################

  for (id in calibration_ids) {
    a <- calibration_series[CalibrationID == id]
    setorder(a, Date)
    check_dates(a$Date)
    x <- a$Residual
    for (L in settings$BlockLengths) {
      hac <- hac_mean_test(x, lag = L)
      boot <- bootstrap_mean_test(x, bootstrap_counts[[as.character(L)]])
      result <- as.data.table(
        c(
          list(
            CalibrationID = id,
            Benchmark = a$Benchmark[1L],
            Exposure = a$Exposure[1L],
            TailProbability = a$TailProbability[1L],
            ResidualType = a$ResidualType[1L],
            BlockLength = L,
            HACLag = L
          ),
          hac,
          boot
        )
      )
      counter <- counter + 1L
      calibration_results[[counter]] <- result
    }
  }

  calibration_results <- rbindlist(calibration_results)

  calibration_results[,
    HACPValueHolm := adjust_holm(HACPValue),
    by = .(Exposure, TailProbability, ResidualType, BlockLength)
  ]

  calibration_results[,
    BootstrapPValueHolm := adjust_holm(BootstrapPValue),
    by = .(Exposure, TailProbability, ResidualType, BlockLength)
  ]
  write_table(calibration_results, "25_DailyAggregateVaRESCalibrationInference")

################################################################################
# 18.3 Joint VaR and Expected Shortfall Test
################################################################################

  # Estimate the covariance matrix of the two residual means from the
  # paired bootstrap draws. Test whether both means are zero.
  joint_calibration_test <- function(X, counts) {
    stopifnot(
      ncol(X) == 2L,
      nrow(X) == nrow(counts),
      all(is.finite(X))
    )
    original <- colMeans(X)
    bootstrap_mean <- crossprod(counts, X) / nrow(X)
    centered <- sweep(bootstrap_mean, 2L, colMeans(bootstrap_mean), "-")
    S <- cov(centered)
    diagonal <- diag(S)
    if (any(!is.finite(diagonal)) || any(diagonal <= 0)) {
      return(
        data.table(
          JointStatistic = NA_real_,
          JointBootstrapPValue = NA_real_,
          Status = "DegenerateCovariance"
        )
      )
    }
    scaling <- 1 / sqrt(diagonal)
    standardized <- sweep(centered, 2L, scaling, "*")
    standardized_mean <- original * scaling
    R <- cov(standardized)
    eig <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig) <= 1e-9) {
      return(
        data.table(
          JointStatistic = NA_real_,
          JointBootstrapPValue = NA_real_,
          Status = "SingularCovariance"
        )
      )
    }
    inverse <- solve(R)
    observed_statistic <- as.numeric(
      crossprod(standardized_mean, inverse %*% standardized_mean)
    )
    bootstrap_statistic <- rowSums((standardized %*% inverse) * standardized)
    p <- (
      1 + sum(bootstrap_statistic >= observed_statistic)
    ) / (nrow(standardized) + 1
    )
    data.table(
      JointStatistic = observed_statistic,
      JointBootstrapPValue = p,
      Status = "Calculated"
    )
  }

################################################################################
# 18.4 Joint Calibration by Forecast and Loss Direction
################################################################################

  joint_calibration_results <- list()
  counter <- 0L

  calibration_groups <- unique(
    daily_calibration[, .(Benchmark, Exposure, TailProbability)]
  )

  for (i in seq_len(nrow(calibration_groups))) {
    definition <- calibration_groups[i]
    a <- daily_calibration[
      Benchmark == definition$Benchmark &
        Exposure == definition$Exposure &
        TailProbability == definition$TailProbability
    ]
    setorder(a, Date)
    check_dates(a$Date)
    X <- as.matrix(a[, .(DailyVaRResidual, DailyESResidual)])
    for (L in settings$BlockLengths) {
      result <- joint_calibration_test(X, bootstrap_counts[[as.character(L)]])
      result[, Benchmark := definition$Benchmark]
      result[, Exposure := definition$Exposure]
      result[, TailProbability := definition$TailProbability]
      result[, BlockLength := L]
      result[, MeanVaRResidual := mean(a$DailyVaRResidual)]
      result[, MeanESResidual := mean(a$DailyESResidual)]
      counter <- counter + 1L
      joint_calibration_results[[counter]] <- result
    }
  }

  joint_calibration_results <- rbindlist(joint_calibration_results)
  stopifnot(nrow(joint_calibration_results) == 48L * 3L)
  joint_calibration_results[,
    JointBootstrapPValueHolm := adjust_holm(JointBootstrapPValue),
    by = .(Exposure, TailProbability, BlockLength)
  ]
  write_table(joint_calibration_results, "26_JointVaRESBootstrapCalibration")

  announce("Daily aggregate joint VaR-ES inference completed.")

################################################################################
# 18.5 Pooled Hedge Comparisons on Common Innovations
################################################################################

  hedge_contrasts <- function(scope) {
    spec <- function(group, from, to, basis, other = basis) {
      data.frame(
        Family = group, BaseExposure = basis, AlternativeExposure = other,
        Baseline = from, Alternative = to, stringsAsFactors = FALSE
      )
    }
    selected <- c("Fixed2", "Fixed6")
    refit <- c("Weekly2", "Weekly6")
    if (scope %in% c("GAS39", "GAS30")) {
      static <- if (scope == "GAS39") "WeeklyStatic" else "SameFamily"
      return(spec("SelectedGAS", static, "Weekly2", c("Fixed", "Weekly")))
    }
    on_weekly <- spec("ChangeRatios", selected, refit, "Weekly")
    if (startsWith(scope, "Without_")) return(on_weekly)
    on_fixed <- spec("ChangeRatios", selected, refit, "Fixed")
    if (scope != "All") return(rbind(on_fixed, on_weekly))
    rbind(
      on_fixed,
      on_weekly,
      spec("ChangeErrors", selected, selected, "Fixed", "Weekly"),
      spec("ChangeErrors", refit, refit, "Fixed", "Weekly"),
      spec("CompleteSystem", selected, refit, "Fixed", "Weekly"),
      spec("Historical", "EWMA", "Historical365", c("Fixed", "Weekly")),
      spec("Historical", "Unit", "Historical365", c("Fixed", "Weekly")),
      spec("Historical", "Unit", "EWMA", c("Fixed", "Weekly")),
      spec("AgainstBenchmarks", c("Unit", "EWMA", "Historical365"), "Fixed2", "Weekly"),
      spec("AgainstBenchmarks", c("Unit", "EWMA", "Historical365"), "Weekly2", "Weekly"),
      spec("AgainstBenchmarks", c("Unit", "EWMA", "Historical365"), "Fixed6", "Weekly"),
      spec("AgainstBenchmarks", c("Unit", "EWMA", "Historical365"), "Weekly6", "Weekly"),
      spec("BivariateVsSixMarket", "Fixed6", "Fixed2", c("Fixed", "Weekly")),
      spec("BivariateVsSixMarket", "Weekly6", "Weekly2", c("Fixed", "Weekly")),
      spec("SelectedVsStatic", "WeeklyStatic", "Weekly2", c("Fixed", "Weekly")),
      spec("SelectedVsStatic", "FixedStatic", "Fixed2", c("Fixed", "Weekly"))
    )
  }

  pooled_moments <- function(x, counts) {
    n <- as.numeric(crossprod(counts, x$N))
    totals <- crossprod(counts, x$Totals)
    squares <- crossprod(counts, x$Squares)
    stopifnot(all(n > 1))
    variance <- (squares - totals^2 / n) / (n - 1)
    stopifnot(all(is.finite(variance)), all(variance[, "Unhedged"] > 0))
    list(
      MSE = squares / n,
      Variance = variance,
      HEpp = 100 * (1 - variance / variance[, "Unhedged"])
    )
  }

  pooled_tests <- function(panel, scope, rows, counts_by_length) {
    plan <- hedge_contrasts(scope)
    variables <- unique(c(plan$Baseline, plan$Alternative, "Unhedged"))
    paths <- lapply(c("Fixed", "Weekly"), function(basis) {
      daily_moments(panel[[basis]][rows, variables, drop = FALSE], panel$Date[rows])
    })
    names(paths) <- c("Fixed", "Weekly")
    observed <- lapply(paths, pooled_moments, counts = matrix(1, n_test, 1L))
    result <- list()
    for (block in names(counts_by_length)) {
      counts <- counts_by_length[[block]]
      draws <- lapply(paths, pooled_moments, counts = counts)
      for (j in seq_len(nrow(plan))) {
        row <- plan[j, ]
        from <- row$BaseExposure
        to <- row$AlternativeExposure
        a <- row$Baseline
        b <- row$Alternative
        metrics <- if (from == to) c("MSE", "Variance", "HEpp") else c("MSE", "Variance")
        for (metric in metrics) {
          base <- observed[[from]][[metric]][1L, a]
          alt <- observed[[to]][[metric]][1L, b]
          sign_gain <- if (metric == "HEpp") -1 else 1
          estimate <- sign_gain * (base - alt)
          resampled <- sign_gain * (draws[[from]][[metric]][, a] - draws[[to]][[metric]][, b])
          test <- nonlinear_bootstrap_inference(estimate, resampled)

          # Use the influence series for the ratio of sums. The number of
          # eligible observations can change on a daylight-saving transition.
          hac <- NA_real_
          if (metric == "MSE") {
            loss <- paths[[from]]$Squares[, a] - paths[[to]]$Squares[, b]
            n <- paths[[from]]$N
            check_close(sum(loss) / sum(n), estimate, "Pooled squared-loss gain")
            influence <- estimate + (loss - estimate * n) / mean(n)
            hac <- hac_mean_test(influence, as.integer(block))$HACPValue
          }
          result[[length(result) + 1L]] <- data.frame(
            Scope = scope, row,
            BlockLength = as.integer(block),
            Observations = sum(rows),
            Metric = metric,
            BaselineValue = base,
            AlternativeValue = alt,
            Gain = estimate,
            RelativeGainPct =
              if (metric == "HEpp") NA_real_ else 100 * safe_ratio(estimate, base),
            Lower95 = test$BootstrapLower95,
            Upper95 = test$BootstrapUpper95,
            BootstrapP = test$BootstrapPValue,
            HACP = hac,
            stringsAsFactors = FALSE,
            row.names = NULL
          )
        }
      }
    }
    do.call(rbind, result)
  }

################################################################################
# 18.6 Results by Market and Sensitivity to Market Exclusions
################################################################################

  market_names <- sort(unique(crossed$Pair))
  scopes <- list(
    All = rep(TRUE, length(crossed$Pair)),
    GAS39 = crossed$GAS39,
    GAS30 = crossed$GAS30
  )

  for (market in market_names) {
    scopes[[market]] <- crossed$Pair == market
    scopes[[paste0("Without_", market)]] <- crossed$Pair != market
  }
  pooled_hedges <- as.data.table(do.call(rbind, lapply(names(scopes), function(scope) {
    pooled_tests(crossed, scope, scopes[[scope]], bootstrap_counts)
  })))
  pooled_hedges[, ScopeFamily := fcase(
    Scope == "All", "All",
    Scope %in% c("GAS39", "GAS30"), "SelectedGAS",
    startsWith(Scope, "Without_"), "LeaveOneMarketOut",
    default = "IndividualMarket"
  )]
  pooled_hedges[, BootstrapHolm := adjust_holm(BootstrapP),
                by = .(Family, ScopeFamily, Metric, BlockLength)]
  pooled_hedges[, HACHolm := adjust_holm(HACP),
                by = .(Family, ScopeFamily, Metric, BlockLength)]
  pooled_primary <- pooled_hedges[BlockLength == settings$PrimaryBlockLength]
  stopifnot(
    all(is.finite(pooled_hedges$Gain)),
    all(is.finite(pooled_hedges$BootstrapP)),
    nrow(pooled_primary[ScopeFamily == "LeaveOneMarketOut" & Metric == "MSE"]) == 10L,
    nrow(pooled_hedges) == 3L * nrow(pooled_primary)
  )
  write_table(pooled_hedges, "37_CrossedHedgeInferenceAllBlocks")
  write_table(pooled_primary, "38_CrossedHedgeInferenceSevenDays")
  write_table(
    pooled_primary[ScopeFamily == "LeaveOneMarketOut"],
    "39_LeaveOneMarketOut"
  )

  announce("Paired inference for fixed and weekly exposures completed.")

################################################################################
# 18.7 Realised Tail Risk of Weekly GAS Hedges
################################################################################

  gas_tail_tests <- function(panel, scope, exposure, counts_by_length) {
    stopifnot(scope %in% c("GAS39", "GAS30"), exposure %in% c("Fixed", "Weekly"))
    rows <- panel[[scope]]
    baseline <- if (scope == "GAS39") "WeeklyStatic" else "SameFamily"
    x <- panel[[exposure]][rows, baseline]
    y <- panel[[exposure]][rows, "Weekly2"]
    dates <- panel$Date[rows]
    obs_x <- risk_statistics_reference(x)
    obs_y <- risk_statistics_reference(y)
    metrics <- c("PositiveES95", "NegativeES95", "PositiveES99", "NegativeES99")
    results <- list()
    for (block in names(counts_by_length)) {
      counts <- counts_by_length[[block]]
      boot_x <- bootstrap_risk(x, dates, counts)
      boot_y <- bootstrap_risk(y, dates, counts)
      for (metric in metrics) {
        gain <- obs_x[[metric]] - obs_y[[metric]]
        test <- nonlinear_bootstrap_inference(gain, boot_x[, metric] - boot_y[, metric])
        results[[length(results) + 1L]] <- data.frame(
          Scope = scope, Exposure = exposure, Baseline = baseline,
          Alternative = "Weekly2", Observations = length(x),
          Metric = metric, BlockLength = as.integer(block),
          StaticES = obs_x[[metric]], GASES = obs_y[[metric]],
          Gain = gain, Lower95 = test$BootstrapLower95,
          Upper95 = test$BootstrapUpper95, BootstrapP = test$BootstrapPValue
        )
      }
    }
    do.call(rbind, results)
  }

  weekly_tail_tests <- list()

  for (scope in c("GAS39", "GAS30")) {
    for (exposure_name in c("Fixed", "Weekly")) {
      weekly_tail_tests[[length(weekly_tail_tests) + 1L]] <- gas_tail_tests(
        crossed, scope, exposure_name, bootstrap_counts
      )
    }
  }
  weekly_tail_tests <- rbindlist(weekly_tail_tests)
  weekly_tail_tests[, BootstrapHolm := adjust_holm(BootstrapP), by = BlockLength]
  stopifnot(nrow(weekly_tail_tests) == 48L, all(is.finite(weekly_tail_tests$BootstrapHolm)))
  write_table(weekly_tail_tests, "43_WeeklyGASRealizedTailInference")

################################################################################
# 18.8 Decomposition of the Change in Hedged Mean Squared Error
################################################################################

  # Change the ratios first, then the forecast errors. Repeat the
  # decomposition in reverse order from the same fixed baseline.
  mse_breakdown <- function(dimension) {
    fixed_name <- paste0("Fixed", dimension)
    weekly_name <- paste0("Weekly", dimension)
    mse <- function(basis, strategy) {
      value <- crossed$Pooled$HedgedMSE[
        crossed$Pooled$Exposure == basis & crossed$Pooled$Ratios == strategy
      ]
      stopifnot(length(value) == 1L, is.finite(value))
      value
    }
    initial <- mse("Fixed", fixed_name)
    errors_first <- mse("Weekly", fixed_name)
    ratios_first <- mse("Fixed", weekly_name)
    final <- mse("Weekly", weekly_name)
    stopifnot(initial > 0)
    error_gain <- c(initial - errors_first, ratios_first - final)
    ratio_gain <- c(errors_first - final, initial - ratios_first)
    total_gain <- initial - final
    reported <- pooled_primary[
      Scope == "All" & Family == "CompleteSystem" &
        Metric == "MSE" & Baseline == fixed_name,
      Gain
    ]
    check_close(total_gain, reported, "Complete weekly system")
    check_close(error_gain + ratio_gain, rep(total_gain, 2L), "Two orders of MSE attribution")
    data.table(
      Markets = dimension,
      FirstChange = c("Forecast errors", "Hedge ratios"),
      FixedMSE = initial,
      IntermediateMSE = c(errors_first, ratios_first),
      WeeklyMSE = final,
      ErrorGain = error_gain,
      RatioGain = ratio_gain,
      TotalGain = total_gain,
      ErrorGainPctOfFixed = 100 * error_gain / initial,
      RatioGainPctOfFixed = 100 * ratio_gain / initial,
      TotalGainPctOfFixed = 100 * total_gain / initial
    )
  }

  decomposition <- rbindlist(lapply(c(2L, 6L), mse_breakdown))
  write_table(decomposition, "44_HedgedMSEBreakdown")


################################################################################
# 19. RESULTS BY RESEARCH QUESTION
################################################################################

################################################################################
# 19.1 GAS and Static Spread Forecasts
################################################################################

  gas_forecast_inference <- primary_inference[
    Domain == "Forecast" &
      grepl("GAS", paste(Comparison, ComparisonFamily), ignore.case = TRUE)
  ]
  write_table(gas_forecast_inference, "27_GASForecastStatisticalInference")

################################################################################
# 19.2 GAS and Static Tail Risk Forecasts
################################################################################

  gas_risk_inference <- primary_inference[
    Domain == "Risk" &
      ComparisonFamily %in% c(
        "PrimaryGAS",
        "SameFamilyGAS",
        "ExPostGASRecoverySensitivity"
      )
  ]
  write_table(gas_risk_inference, "28_GASRiskStatisticalInference")

################################################################################
# 19.3 GAS and Static Hedges
################################################################################

  gas_hedge_inference <- primary_inference[
    Domain == "Hedge" &
      ComparisonFamily %in% c(
        "PrimaryGAS",
        "SameFamilyGAS",
        "ExPostGASRecoverySensitivity",
        "GASVersusHistorical"
      )
  ]
  write_table(gas_hedge_inference, "29_GASHedgeStatisticalInference")

################################################################################
# 19.4 Copula and Historical Hedges
################################################################################

  historical_hedge_inference <- primary_inference[
    Domain == "Hedge" & ComparisonFamily == "CopulaVersusHistorical"
  ]
  write_table(historical_hedge_inference, "30_CopulaHistoricalStatisticalInference")

################################################################################
# 19.5 Direct and Indirect Risk Forecasts
################################################################################

  direct_indirect_risk_inference <- primary_inference[
    Domain == "Risk" & ComparisonFamily == "MatchedDirectIndirect"
  ]
  write_table(
    direct_indirect_risk_inference,
    "31_DirectIndirectRiskStatisticalInference"
  )

################################################################################
# 19.6 Main Comparisons
################################################################################

  main_research_results <- primary_inference[
    MainResearchComparison == TRUE & PrimaryMetric == TRUE
  ]
  write_table(main_research_results, "32_MainResearchHypothesisResults")
  fixed_primary_research <- main_research_results[
    AnalysisStatus == "MainResearchComparison"
  ]
  write_table(fixed_primary_research, "33_FixedPrimaryResearchResults")


################################################################################
# 20. SELECTED STATISTICAL COMPARISONS
################################################################################

################################################################################
# 20.1 Forecast, Risk and Hedging Tests
################################################################################

  headline_registry <- data.table(
    Domain = c(
      "Risk",
      "Risk",
      "Risk",
      "Risk",
      "Risk",
      "Risk",
      "Hedge",
      "Hedge",
      "Hedge",
      "Hedge",
      "Hedge",
      "Hedge"
    ),
    Comparison = c(
      "PrimaryGAS39_vs_StaticBIC",
      "PrimaryGAS39_vs_StaticBIC",
      "PrimaryGAS30_vs_SameFamilyStatic",
      "PrimaryGAS30_vs_SameFamilyStatic",
      "BivariateAdaptive_vs_DirectAdaptive",
      "BivariateAdaptive_vs_DirectAdaptive",
      "PrimaryGAS39_vs_StaticBIC",
      "PrimaryGAS30_vs_SameFamilyStatic",
      "BivariateFinalBIC_vs_EWMAHistorical",
      "BivariateFinalBIC_vs_RollingHistorical",
      "BivariateFinalBIC_vs_FixedHistorical",
      "Bivariate_vs_Multivariate"
    ),
    Metric = c(rep("FZScoreImprovement", 6L), rep("SquaredLossImprovement", 6L)),
    Exposure = c(rep("PositiveSpreadLoss", 6L), rep(NA_character_, 6L)),
    TailProbability = c(0.05, 0.01, 0.05, 0.01, 0.05, 0.01, rep(NA_real_, 6L))
  )

  headline_results <- list()

  for (i in seq_len(nrow(headline_registry))) {
    definition <- headline_registry[i]
    a <- primary_inference[
      Domain == definition$Domain &
        Comparison == definition$Comparison & Metric == definition$Metric
    ]
    if (definition$Domain == "Risk") {
      a <- a[
        Exposure == definition$Exposure &
          abs(TailProbability - definition$TailProbability) < 1e-12
      ]
    }
    if (nrow(a) != 1L) {
      stop(
        "Headline comparison is missing or ambiguous: ",
        definition$Comparison,
        " | ",
        definition$Metric
      )
    }
    headline_results[[i]] <- a
  }

  headline_results <- rbindlist(
    headline_results,
    use.names = TRUE,
    fill = TRUE
  )
  stopifnot(nrow(headline_results) == 12L)
  write_table(headline_results, "34_HeadlineStatisticalInferenceResults")

  cat("\n============================================================\n")
  cat("HEADLINE STATISTICAL INFERENCE RESULTS\n")
  cat("============================================================\n")

  print(
    headline_results[,
      .(
        Domain,
        Comparison,
        TailProbability,
        MeanImprovement,
        HACPValue,
        BootstrapPValue,
        BootstrapPValueHolm,
        BootstrapLower95,
        BootstrapUpper95
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 20.2 Results under Weekly Marginal Estimation
################################################################################

  weekly_risk_view <- rbindlist(lapply(seq_len(nrow(risk_links)), function(k) {
    d <- copy(primary_inference[
      Domain == "Risk" & ComparisonFamily == "AllBenchmarkPairs" &
        Comparison == risk_links$Original[k] &
        Metric %in% c("QuantileLossImprovement", "FZScoreImprovement"),
      .(SeriesID, Comparison, Exposure, TailProbability, Metric,
        MeanImprovement, BootstrapLower95, BootstrapUpper95,
        HACPValue, HACPValueHolm, BootstrapPValue, BootstrapPValueHolm)
    ])
    stopifnot(nrow(d) == 12L)
    d[, Comparison := risk_links$Weekly[k]]
    if (risk_links$Direction[k] == -1L) {
      d[, c("MeanImprovement", "BootstrapLower95", "BootstrapUpper95") :=
            list(-MeanImprovement, -BootstrapUpper95, -BootstrapLower95)]
    }
    d
  }))

  weekly_highlights <- primary_inference[
    (Domain == "Forecast" & Metric == "CRPSImprovement" &
       ComparisonFamily %in% c("WeeklyGAS", "PrimaryGAS", "AdaptiveFixed")) |
    (Domain == "Risk" & Metric == "FZScoreImprovement" &
       ComparisonFamily %in% c("WeeklyGAS", "PrimaryGAS", "SameFamilyGAS") &
       TailProbability == 0.05) |
    (Domain == "Hedge" & Metric == "SquaredLossImprovement" &
       (ComparisonFamily %in% c("WeeklyGAS", "PrimaryGAS", "SameFamilyGAS") |
          Comparison %in% c(
            "WeeklyFinal120_vs_StaticBIC", "WeeklyMultivariate_vs_Bivariate",
            "Bivariate_BIC_Adaptive_vs_Fixed", "Multivariate_BIC_Adaptive_vs_Fixed"
          )))
  ]
  stopifnot(
    nrow(weekly_risk_view) == 36L,
    nrow(weekly_highlights[Domain == "Forecast" & ComparisonFamily == "WeeklyGAS"]) == 2L,
    nrow(weekly_highlights[Domain == "Hedge" & ComparisonFamily == "WeeklyGAS"]) == 2L
  )
  write_table(weekly_risk_view, "40_WeeklyRiskRefitTests")
  write_table(weekly_highlights, "41_SelectedWeeklyInference")
  write_table(mcs_results[grepl("^CrossedHedge__", Matrix)], "42_MCSHedgesByExposure")


################################################################################
# 21. TABLES AND FIGURES
################################################################################

################################################################################
# 21.1 Figure Settings
################################################################################

  theme_thesis <- theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_blank(),
      legend.position = "bottom"
    )

  if (.Platform$OS.type == "unix" && isTRUE(capabilities("cairo")) &&
      identical(getOption("bitmapType"), "Xlib")) {
    old_bitmap <- options(bitmapType = "cairo")
    on.exit(options(old_bitmap), add = TRUE)
  }
  figure_log <- new.env(parent = emptyenv())

  save_figure <- function(plot, filename, width = 12, height = 8) {
    target <- file.path(fig, filename)
    export <- function(path) {
      ggsave(
        filename = path,
        plot = plot,
        width = width,
        height = height,
        units = "in",
        dpi = 300
      )
      stopifnot(file.exists(path), file.info(path)$size > 0)
      invisible(path)
    }
    saved <- tryCatch(
      export(target),
      error = function(e) {
        message("PNG export failed for ", filename, ". ", conditionMessage(e))
        message("Retrying this figure as a PDF.")
        export(paste0(tools::file_path_sans_ext(target), ".pdf"))
      }
    )
    figure_log[[filename]] <- saved
    invisible(saved)
  }

################################################################################
# 21.2 Confidence Intervals for Hedge Effectiveness
################################################################################

  hedge_ci_plot <- hedge_effectiveness_intervals[BlockLength == 7L]
  hedge_ci_plot[, Strategy := reorder(Strategy, VarianceEffectiveness)]

  p1 <- ggplot(hedge_ci_plot, aes(x = Strategy, y = 100 * VarianceEffectiveness)) +
    geom_point(size = 2.8, color = "#2166AC") +
    geom_errorbar(
      aes(ymin = 100 * BootstrapLower95, ymax = 100 * BootstrapUpper95),
      width = 0.18
    ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    labs(x = NULL, y = "Realized variance hedge effectiveness (%)") +
    theme_thesis

  save_figure(p1, "01_HedgeEffectivenessBootstrapConfidenceIntervals.png", 13, 9)

################################################################################
# 21.3 Changes in Variance Reduction with GAS
################################################################################

  gas_ci_plot <- gas_nonlinear_results[Metric == "HedgeEffectiveness"]

  p2 <- ggplot(
    gas_ci_plot,
    aes(x = factor(BlockLength), y = 100 * ObservedImprovement, color = Sample)
  ) +
    geom_point(position = position_dodge(0.4), size = 2.8) +
    geom_errorbar(
      aes(ymin = 100 * BootstrapLower95, ymax = 100 * BootstrapUpper95),
      position = position_dodge(0.4),
      width = 0.15
    ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(
      x = "Bootstrap block length (days)",
      y = "Incremental GAS hedge effectiveness (percentage points)",
      color = NULL
    ) +
    theme_thesis

  save_figure(p2, "02_GASHedgeEffectivenessBootstrapSensitivity.png", 12, 7)

################################################################################
# 21.4 Joint VaR and Expected Shortfall Scores
################################################################################

  gas_risk_plot <- gas_risk_inference[
    Metric == "FZScoreImprovement" & TailProbability %in% c(0.05, 0.01)
  ]
  gas_risk_plot[, Confidence := paste0(100 * (1 - TailProbability), "%")]

  p3 <- ggplot(
    gas_risk_plot,
    aes(x = Comparison, y = MeanImprovement, color = Confidence)
  ) +
    geom_point(position = position_dodge(0.4), size = 2.5) +
    geom_errorbar(
      aes(ymin = BootstrapLower95, ymax = BootstrapUpper95),
      width = 0.2,
      position = position_dodge(0.4)
    ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ Exposure, scales = "free_y") +
    coord_flip() +
    labs(
      x = NULL,
      y = "Mean daily Fissler-Ziegel score improvement",
      color = "Confidence level"
    ) +
    theme_thesis

  save_figure(p3, "03_GASRiskForecastConfidenceIntervals.png", 15, 8)

################################################################################
# 21.5 Copula and Historical Hedge Comparisons
################################################################################

  historical_plot <- historical_hedge_inference[Metric == "SquaredLossImprovement"]

  p4 <- ggplot(
    historical_plot,
    aes(x = reorder(Comparison, MeanImprovement), y = MeanImprovement)
  ) +
    geom_point(color = "#2166AC", size = 2.5) +
    geom_errorbar(
      aes(ymin = BootstrapLower95, ymax = BootstrapUpper95),
      width = 0.15
    ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    labs(x = NULL, y = "Mean daily squared hedge-loss improvement") +
    theme_thesis

  save_figure(p4, "04_CopulaHistoricalHedgeConfidenceIntervals.png", 15, 10)

################################################################################
# 21.6 Joint Calibration by Risk Level and Direction
################################################################################

  calibration_plot <- joint_calibration_results[BlockLength == 7L]
  calibration_plot[, Confidence := paste0(100 * (1 - TailProbability), "%")]

  p5 <- ggplot(
    calibration_plot,
    aes(x = Confidence, y = Benchmark, fill = JointBootstrapPValue)
  ) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.3f", JointBootstrapPValue)), size = 3.2) +
    facet_wrap(~ Exposure) +
    scale_fill_gradient(low = "#B2182B", high = "#2166AC", limits = c(0, 1)) +
    labs(x = "Risk confidence level", y = NULL, fill = "Bootstrap p-value") +
    theme_thesis

  save_figure(p5, "05_JointVaRESCalibrationBootstrapHeatmap.png", 14, 8)

################################################################################
# 21.7 Rejection Frequencies before and after Holm Adjustment
################################################################################

  rejection_plot <- melt(
    significance_summary,
    id.vars = c("Domain", "Tests"),
    measure.vars = c(
      "NominalHACRejections",
      "NominalBootstrapRejections",
      "HolmHACRejections",
      "HolmBootstrapRejections"
    ),
    variable.name = "Method",
    value.name = "Rejections"
  )

  rejection_plot[, RejectionFrequency := Rejections / Tests]

  p6 <- ggplot(
    rejection_plot,
    aes(x = Domain, y = 100 * RejectionFrequency, fill = Method)
  ) +
    geom_col(position = "dodge") +
    labs(
      x = NULL,
      y = "Rejections as share of all registered tests (%)",
      fill = NULL
    ) +
    theme_thesis

  save_figure(p6, "06_NominalAdjustedRejectionFrequencies.png", 13, 8)

################################################################################
# 21.8 Forecast Model Confidence Sets
################################################################################

  main_mcs_plot <- mcs_results[BlockLength == 7L & grepl("^ForecastMain__", Matrix)]

  p7 <- ggplot(main_mcs_plot, aes(x = Matrix, y = Model, fill = MCSPValue)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.3f", MCSPValue)), size = 3.5) +
    scale_fill_gradient(low = "#B2182B", high = "#2166AC", limits = c(0, 1)) +
    labs(x = NULL, y = NULL, fill = "MCS p-value") +
    theme_thesis + theme(axis.text.x = element_text(angle = 25, hjust = 1))

  save_figure(p7, "07_MainForecastModelConfidenceSet.png", 14, 8)

################################################################################
# 21.9 Hedge Model Confidence Sets
################################################################################

  hedge_mcs_plot <- mcs_results[BlockLength == 7L & grepl("^Hedge__", Matrix)]

  p8 <- ggplot(hedge_mcs_plot, aes(x = Matrix, y = Model, fill = MCSPValue)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.3f", MCSPValue)), size = 3.5) +
    scale_fill_gradient(low = "#B2182B", high = "#2166AC", limits = c(0, 1)) +
    labs(x = NULL, y = NULL, fill = "MCS p-value") +
    theme_thesis

  save_figure(p8, "08_HedgeModelConfidenceSet.png", 13, 10)

################################################################################
# 21.10 Sensitivity of the Main Results to Block Length
################################################################################

  headline_ids <- headline_results$SeriesID
  headline_sensitivity <- inference_results[SeriesID %in% headline_ids]

  headline_sensitivity[,
    Label := paste(
      Comparison,
      ifelse(is.na(TailProbability), "", paste0(100 * (1 - TailProbability), "%"))
    )
  ]

  p9 <- ggplot(
    headline_sensitivity,
    aes(x = factor(BlockLength), y = BootstrapPValue, color = Label, group = Label)
  ) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    geom_hline(yintercept = 0.05, linetype = "dashed") +
    facet_wrap(~ Domain) +
    labs(
      x = "Bootstrap block length (days)",
      y = "Nominal bootstrap p-value",
      color = NULL
    ) +
    theme_thesis

  save_figure(p9, "09_HeadlineBootstrapBlockSensitivity.png", 16, 9)

################################################################################
# 21.11 Expected Shortfall after Hedging
################################################################################

  tail_hedge_plot <- nonlinear_hedge_results[
    BlockLength == 7L & Metric %in% c("PositiveES99", "NegativeES99") &
      (Baseline == "EWMAHistorical" | Alternative == "EWMAHistorical") &
      (
        Baseline %in% c(
          "BivariateFinalBIC",
          "MultivariateFinalBIC",
          "MultivariateGaussian",
          "EWMAHistorical"
        ) &
          Alternative %in% c(
            "BivariateFinalBIC",
            "MultivariateFinalBIC",
            "MultivariateGaussian",
            "EWMAHistorical"
          )
      )
  ]

  p10 <- ggplot(tail_hedge_plot, aes(x = Comparison, y = ObservedImprovement)) +
    geom_point(size = 2.8, color = "#2166AC") +
    geom_errorbar(
      aes(ymin = BootstrapLower95, ymax = BootstrapUpper95),
      width = 0.18
    ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ Metric, scales = "free_y") +
    coord_flip() +
    labs(x = NULL, y = "Realized 99% ES improvement (EUR/MWh)") +
    theme_thesis

  save_figure(p10, "10_ExtremeHedgeESBootstrapInference.png", 15, 8)

################################################################################
# 21.12 Weekly and Fixed Ratios on Weekly Innovations
################################################################################

  gain_plot <- copy(pooled_primary[
    Family == "ChangeRatios" & Metric == "MSE" &
      BaseExposure == "Weekly" & ScopeFamily %in% c("All", "IndividualMarket")
  ])
  gain_plot[, Model := ifelse(Alternative == "Weekly2", "Bivariate", "Six-market")]
  gain_plot[, Market := factor(Scope, levels = rev(c("All", market_names)))]

  p11 <- ggplot(gain_plot, aes(x = Market, y = Gain)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "#667487") +
    geom_errorbar(aes(ymin = Lower95, ymax = Upper95), width = 0.14, colour = "#003366") +
    geom_point(size = 2.8, colour = "#00796B") +
    coord_flip() +
    facet_wrap(~ Model, ncol = 2) +
    labs(
      x = NULL,
      y = "Fixed minus weekly hedged MSE on weekly errors (EUR/MWh)^2",
      caption = "Positive values favour weekly ratios. Bars show pointwise 95% bootstrap intervals."
    ) +
    theme_thesis

  save_figure(p11, "11_WeeklyRatiosOnWeeklyInnovations.png", 13, 6)
  figure_files <- unname(unlist(as.list(figure_log)))
  stopifnot(length(figure_files) == 11L, all(file.exists(figure_files)))
  figure_files <- sort(figure_files)

  announce("Eleven statistical inference figures saved.")


################################################################################
# 22. FINAL VALIDATION
################################################################################

################################################################################
# 22.1 Source Files and Result Counts
################################################################################

  source_hashes_after <- setNames(md5(source_paths), names(source_paths))
  source_log_hashes_after <- setNames(md5(source_logs), names(source_logs))

  stopifnot(
    identical(source_hashes, source_hashes_after),
    identical(source_log_hashes, source_log_hashes_after),
    all(inference_audit$AllDatesPresent),
    nrow(primary_inference) == nrow(series_metadata),
    nrow(inference_results) == 3L * nrow(series_metadata),
    nrow(headline_results) == 12L,
    nrow(calibration_results) == 288L,
    nrow(joint_calibration_results) == 144L,
    nrow(nonlinear_hedge_results) == 2205L,
    nrow(hedge_effectiveness_intervals) == 45L,
    nrow(gas_nonlinear_results) == 42L,
    maximum_cpp_error <= 1e-8
  )

################################################################################
# 22.2 Validity of Test Probabilities and Input Checksums
################################################################################

  pvalue_columns <- c(
    "HACPValue",
    "BootstrapPValue",
    "HACPValueHolm",
    "BootstrapPValueHolm"
  )

  for (column in pvalue_columns) {
    p <- inference_results[[column]]
    stopifnot(all(p[is.finite(p)] >= 0), all(p[is.finite(p)] <= 1))
  }

  source_integrity_audit <- data.table(
    Source = names(source_hashes),
    OriginalMD5 = unname(source_hashes),
    FinalMD5 = unname(source_hashes_after),
    Unchanged = unname(source_hashes) == unname(source_hashes_after)
  )
  write_table(source_integrity_audit, "35_FinalSourceIntegrityValidation")

  announce("Final statistical inference validation: PASSED")


################################################################################
# 23. SUMMARY OF STATISTICAL RESULTS
################################################################################

################################################################################
# 23.1 Main Forecast, Risk and Hedging Comparisons
################################################################################

  get_headline <- function(
      domain,
      comparison,
      metric,
      column,
      exposure = NA_character_,
      tail_probability = NA_real_
  ) {
    a <- headline_results[
      Domain == domain & Comparison == comparison & Metric == metric
    ]
    if (domain == "Risk") {
      a <- a[Exposure == exposure & abs(TailProbability - tail_probability) <= 1e-12]
    }
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_hedge_headline <- function(comparison, column) {
    get_headline("Hedge", comparison, "SquaredLossImprovement", column)
  }

  get_risk_headline <- function(comparison, p, column) {
    get_headline(
      "Risk",
      comparison,
      "FZScoreImprovement",
      column,
      "PositiveSpreadLoss",
      p
    )
  }

  gas_primary_nonlinear <- gas_nonlinear_results[
    Sample == "PrimaryGAS39" & BlockLength == 7L & Metric == "HedgeEffectiveness"
  ]
  ewma_primary_ci <- hedge_effectiveness_intervals[
    Strategy == "EWMAHistorical" & BlockLength == 7L
  ]
  bivariate_primary_ci <- hedge_effectiveness_intervals[
    Strategy == "BivariateFinalBIC" & BlockLength == 7L
  ]
  main_mcs_summary <- mcs_summary[BlockLength == 7L]

################################################################################
# 23.2 Inference Summary
################################################################################

  summary16 <- data.frame(
    Script = settings$Script,
    Version = settings$Version,
    WindowDays = settings$WindowDays,
    RefitDays = settings$RefitDays,
    RefitBlocks = nrow(weekly_schedule),
    WeightedBootstrapEngine = engine_name,
    PooledHedgeRows = nrow(pooled_hedges),
    DailyHedgeReconciliations = nrow(replay_audit),
    MSEBreakdownRows = nrow(decomposition),
    FiguresSaved = length(figure_files),
    FiguresAsPDF = sum(grepl("[.]pdf$", figure_files)),
    CrossedExposureInferenceCompleted = TRUE,
    Completed = TRUE,
    ForecastComparisonConfigurations = 87L,
    RiskComparisonConfigurations = 414L,
    HedgeComparisonConfigurations = 167L,
    TotalComparisonConfigurations = sum(configuration_audit$Configurations),
    LegacyComparisonConfigurations = 635L,
    NewWeeklyConfigurations = 33L,
    OriginalDailyComparisonRecords = 635L * n_test,
    CombinedDailyComparisonRecords = nrow(forecast_daily) +
      nrow(risk_daily) +
      nrow(hedge_daily),
    MetricLevelInferenceSeries = nrow(series_metadata),
    ForecastMetricLevelSeries = sum(series_metadata$Domain == "Forecast"),
    RiskMetricLevelSeries = sum(series_metadata$Domain == "Risk"),
    HedgeMetricLevelSeries = sum(series_metadata$Domain == "Hedge"),
    ForecastEvaluationDays = n_test,
    BootstrapReplications = B,
    PrimaryBootstrapBlockLength = 7L,
    PrimaryHACLag = 7L,
    TotalHACBootstrapSpecifications = nrow(inference_results),
    AvailablePrimaryHACTests = sum(is.finite(primary_inference$HACPValue)),
    AvailablePrimaryBootstrapTests =
      sum(is.finite(primary_inference$BootstrapPValue)),
    NominalHACRejections = sum(primary_inference$HACPValue < 0.05, na.rm = TRUE),
    NominalBootstrapRejections =
      sum(primary_inference$BootstrapPValue < 0.05, na.rm = TRUE),
    HolmHACRejections = sum(primary_inference$HACPValueHolm < 0.05, na.rm = TRUE),
    HolmBootstrapRejections =
      sum(primary_inference$BootstrapPValueHolm < 0.05, na.rm = TRUE),
    DomainHolmBootstrapRejections =
      sum(primary_inference$BootstrapPValueDomainHolm < 0.05, na.rm = TRUE),
    RobustBootstrapRejectionsAllBlockLengths =
      sum(inference_sensitivity$SignificantAtAllBlockLengths),
    RobustHolmRejectionsAllBlockLengths =
      sum(inference_sensitivity$HolmSignificantAtAllBlockLengths),
    IdenticalLossPathTests = sum(primary_inference$HACStatus == "IdenticalLossPaths"),
    MCSLossMatrices = length(mcs_inputs),
    MCSConfigurations = nrow(mcs_summary),
    AvailableMCSConfigurations = sum(is.finite(mcs_summary$IncludedModels90)),
    NonlinearHedgeInferenceSpecifications = nrow(nonlinear_hedge_results),
    NonlinearGASInferenceSpecifications = nrow(gas_nonlinear_results),
    AggregateCalibrationSpecifications = nrow(calibration_results),
    JointCalibrationSpecifications = nrow(joint_calibration_results),
    MaximumWeightedBootstrapValidationError = maximum_cpp_error,
    MaximumCppBootstrapValidationError =
      if (engine_name == "Rcpp") maximum_cpp_error else NA_real_,
    GAS95FZMeanImprovement =
      get_risk_headline("PrimaryGAS39_vs_StaticBIC", 0.05, "MeanImprovement"),
    GAS95FZHACPValue =
      get_risk_headline("PrimaryGAS39_vs_StaticBIC", 0.05, "HACPValue"),
    GAS95FZBootstrapPValue =
      get_risk_headline("PrimaryGAS39_vs_StaticBIC", 0.05, "BootstrapPValue"),
    GAS95FZBootstrapHolmPValue =
      get_risk_headline("PrimaryGAS39_vs_StaticBIC", 0.05, "BootstrapPValueHolm"),
    GAS99FZBootstrapPValue =
      get_risk_headline("PrimaryGAS39_vs_StaticBIC", 0.01, "BootstrapPValue"),
    GAS99FZBootstrapHolmPValue =
      get_risk_headline("PrimaryGAS39_vs_StaticBIC", 0.01, "BootstrapPValueHolm"),
    SameFamilyGAS95FZBootstrapPValue =
      get_risk_headline("PrimaryGAS30_vs_SameFamilyStatic", 0.05, "BootstrapPValue"),
    SameFamilyGAS99FZBootstrapPValue =
      get_risk_headline("PrimaryGAS30_vs_SameFamilyStatic", 0.01, "BootstrapPValue"),
    AdaptiveBivariate95FZBootstrapPValue =
      get_risk_headline(
        "BivariateAdaptive_vs_DirectAdaptive",
        0.05,
        "BootstrapPValue"
      ),
    AdaptiveBivariate99FZBootstrapPValue =
      get_risk_headline(
        "BivariateAdaptive_vs_DirectAdaptive",
        0.01,
        "BootstrapPValue"
      ),
    GASHedgeMSEHACPValue =
      get_hedge_headline("PrimaryGAS39_vs_StaticBIC", "HACPValue"),
    GASHedgeMSEBootstrapPValue =
      get_hedge_headline("PrimaryGAS39_vs_StaticBIC", "BootstrapPValue"),
    GASHedgeMSEBootstrapHolmPValue =
      get_hedge_headline("PrimaryGAS39_vs_StaticBIC", "BootstrapPValueHolm"),
    SameFamilyGASHedgeMSEBootstrapPValue =
      get_hedge_headline("PrimaryGAS30_vs_SameFamilyStatic", "BootstrapPValue"),
    BivariateVersusEWMAMeanSquaredImprovement =
      get_hedge_headline("BivariateFinalBIC_vs_EWMAHistorical", "MeanImprovement"),
    BivariateVersusEWMAHACPValue =
      get_hedge_headline("BivariateFinalBIC_vs_EWMAHistorical", "HACPValue"),
    BivariateVersusEWMABootstrapPValue =
      get_hedge_headline("BivariateFinalBIC_vs_EWMAHistorical", "BootstrapPValue"),
    BivariateVersusEWMABootstrapHolmPValue =
      get_hedge_headline(
        "BivariateFinalBIC_vs_EWMAHistorical",
        "BootstrapPValueHolm"
      ),
    BivariateVersusRollingBootstrapPValue =
      get_hedge_headline("BivariateFinalBIC_vs_RollingHistorical", "BootstrapPValue"),
    BivariateVersusFixedHistoricalBootstrapPValue =
      get_hedge_headline("BivariateFinalBIC_vs_FixedHistorical", "BootstrapPValue"),
    BivariateMultivariateBootstrapPValue =
      get_hedge_headline("Bivariate_vs_Multivariate", "BootstrapPValue"),
    GASHedgeEffectivenessImprovement = gas_primary_nonlinear$ObservedImprovement,
    GASHedgeEffectivenessLower95 = gas_primary_nonlinear$BootstrapLower95,
    GASHedgeEffectivenessUpper95 = gas_primary_nonlinear$BootstrapUpper95,
    GASHedgeEffectivenessBootstrapPValue = gas_primary_nonlinear$BootstrapPValue,
    EWMAVarianceEffectivenessLower95 = ewma_primary_ci$BootstrapLower95,
    EWMAVarianceEffectivenessUpper95 = ewma_primary_ci$BootstrapUpper95,
    BivariateVarianceEffectivenessLower95 = bivariate_primary_ci$BootstrapLower95,
    BivariateVarianceEffectivenessUpper95 = bivariate_primary_ci$BootstrapUpper95,
    PrimaryForecastMCSCRPS90 = paste(
      main_mcs_summary[Matrix == "ForecastMain__CRPS", ConfidenceSet90],
      collapse = "; "
    ),
    PrimaryForecastMCSMSE90 = paste(
      main_mcs_summary[
        Matrix == "ForecastMain__InferenceSquaredError",
        ConfidenceSet90
      ],
      collapse = "; "
    ),
    PrimaryHedgeMCSMSE90 = paste(
      main_mcs_summary[
        Matrix == "Hedge__DailyMeanSquaredHedgedLoss",
        ConfidenceSet90
      ],
      collapse = "; "
    ),
    InferenceAlignmentFailures = sum(!inference_audit$AllDatesPresent),
    AdditionalMarginalEstimations = 0L,
    AdditionalCopulaEstimations = 0L,
    AdditionalPredictiveSimulations = 0L,
    OriginalPrimarySpecificationsRetained = TRUE,
    SourceCheckpointsChanged = FALSE,
    CrossMarketIndependenceAssumed = FALSE,
    CrossHourIndependenceAssumed = FALSE,
    ParameterUncertaintyFullyIncorporated = FALSE,
    PreregisteredConfirmatoryAnalysis = FALSE,
    FormalComparativeInferencePerformed = TRUE,
    ModelConfidenceSetAnalysisCompleted = TRUE,
    NonlinearHedgeBootstrapCompleted = TRUE,
    StatisticalInferenceCompleted = TRUE
  )

################################################################################
# 23.3 Weekly Results for the Text Review
################################################################################

  make_review <- function() {
    previous <- options(width = 220L, max.print = 20000L)
    on.exit(options(previous), add = TRUE)
    show <- function(title, x) {
      cat("\n", title, "\n\n", sep = "")
      print(as.data.frame(x), row.names = FALSE, digits = 6)
    }
    capture.output({
      cat("SCRIPT 16 | WEEKLY365 V2 | PAIRED STATISTICAL INFERENCE\n")
      cat("310 delivery dates, 45 refit blocks and 1,999 paired block draws per length.\n")
      cat("Primary block length and HAC lag are seven days. The alternatives are 14 and 28 days.\n")
      cat("Positive gains favour the alternative. HE changes are percentage points.\n")
      cat("Pooled estimates weight eligible observations. Daily tests give equal weight to dates.\n")
      cat("Two-sided tests use separate Holm adjustments within the reported families.\n")
      cat("Intervals are pointwise 95% basic bootstrap intervals. The analysis is exploratory.\n")
      cat("The results condition on fitted paths. No models are re-estimated in the bootstrap.\n")
      show("1. Comparison configurations", configuration_audit)
      show("2. Error and hedge-ratio combinations", crossed$Pooled)
      cat("\nFixed and weekly identify marginal estimation schedules. Ratios can change daily.\n")
      cat("Both orders use the original fixed-system MSE as denominator. These are descriptive changes.\n")
      show("2a. Change in MSE when each component is changed first", decomposition)
      show(
        "3. Pooled MSE differences and HE changes on the five markets",
        pooled_primary[
          Scope == "All" & Metric %in% c("MSE", "HEpp"),
          .(Family, BaseExposure, AlternativeExposure, Baseline, Alternative,
            Metric, Gain, RelativeGainPct, Lower95, Upper95, BootstrapP, BootstrapHolm)
        ]
      )
      show(
        "4. Weekly ratios on weekly errors by market and leaving each market out",
        pooled_primary[
          ScopeFamily %in% c("IndividualMarket", "LeaveOneMarketOut") &
            BaseExposure == "Weekly" & Metric == "MSE",
          .(Scope, Baseline, Alternative, Observations, Gain, RelativeGainPct,
            Lower95, Upper95, BootstrapP, BootstrapHolm)
        ]
      )
      show(
        "5. Selected GAS and same-family static hedges using weekly hedge ratios",
        pooled_primary[ScopeFamily == "SelectedGAS" & Metric %in% c("MSE", "HEpp"),
          .(Scope, BaseExposure, Baseline, Alternative, Metric, Gain, Lower95, Upper95,
            BootstrapP, BootstrapHolm)]
      )
      show(
        "6. Selected daily CRPS, joint VaR-ES scores and hedge loss differences",
        weekly_highlights[, .(Domain, ComparisonFamily, Comparison, Exposure, Metric,
          MeanImprovement, BootstrapLower95, BootstrapUpper95, HACPValue,
          BootstrapPValue, BootstrapPValueHolm)]
      )
      show(
        "7. Weekly versus fixed risk losses at 95% confidence",
        weekly_risk_view[TailProbability == 0.05]
      )
      show(
        "8. MSE sensitivity to block length on weekly innovations",
        pooled_hedges[Scope == "All" & Family == "ChangeRatios" &
          BaseExposure == "Weekly" & Metric == "MSE",
          .(Baseline, Alternative, BlockLength, Gain, Lower95, Upper95,
            HACP, HACHolm, BootstrapP, BootstrapHolm)]
      )
      show(
        "9. Daily MSE model confidence sets on matched errors",
        mcs_summary[grepl("^CrossedHedge__", Matrix),
          .(Matrix, BlockLength, ConfidenceSet90, ConfidenceSet95)]
      )
      show(
        "10. Original headline results",
        headline_results[, .(
          Domain, Comparison, Exposure, TailProbability, Metric, MeanImprovement,
          BootstrapLower95, BootstrapUpper95, BootstrapPValue, BootstrapPValueHolm
        )]
      )
      show("11. Selected weekly GAS hedges and realized tail risk",
           weekly_tail_tests[BlockLength == 7L])
      show("12. Sample and date checks for the Script 15 comparisons", replay_audit)
      cat("\nWeekly and fixed refer to the 365-day rolling and fixed marginal specifications.\n")
      cat("The VaR and ES forecast tables cover 90%, 95% and 99%. Realized hedge ES covers 95% and 99%.\n")
      cat("The weekly refit comparisons use the existing daily tests when the labels are reversed.\n")
      cat("HEpp is the percentage point change in variance hedge effectiveness.\n")
      cat("Report market exclusions as exploratory sensitivity checks.\n")
      cat("\nHistorical ratios retain their original D-2 paths on both exposures.\n")
      cat("Leaving out a market is a sensitivity check. All five markets remain in the main results.\n")
      cat("Use the full CSV tables to assess the other risk levels and robustness checks.\n")
    })
  }

  review_lines <- make_review()


################################################################################
# 24. STATISTICAL INFERENCE CHECKPOINT
################################################################################

################################################################################
# 24.1 Inference Results and Bootstrap Samples
################################################################################

  checkpoint <- list(
    WeeklySchedule = weekly_schedule,
    WeeklyInputAudit = weekly_reference$Audit,
    WeeklyGASSelectionAudit = weekly_reference$GAS,
    DailyHedgeReconciliation = replay_audit,
    MSEBreakdown = decomposition,
    FigureFiles = figure_files,
    WeeklyRiskLinks = risk_links,
    WeeklyHedgeRegistry = hedge_registry,
    WeeklyRiskRefits = weekly_risk_view,
    WeeklyHighlights = weekly_highlights,
    CrossedExposureResults = crossed$Pooled,
    PooledHedgeTests = pooled_hedges,
    PooledPrimaryTests = pooled_primary,
    WeeklyGASTailTests = weekly_tail_tests,
    UnavailableMetrics = unavailable_metrics,
    ReviewLines = review_lines,
    ReviewPath = review_path,
    Summary = summary16,
    Settings = settings,
    SourceValidation = source_validation,
    SourceIntegrityAudit = source_integrity_audit,
    ForecastLossRegistry = forecast_loss_registry,
    RiskLossRegistry = risk_loss_registry,
    HedgeLossRegistry = hedge_loss_registry,
    ForecastDailyTableName = forecast_table_name,
    ConfigurationAudit = configuration_audit,
    InferenceAudit = inference_audit,
    SeriesMetadata = series_metadata,
    DailyLossDifferentials = all_daily,
    InferenceResults = inference_results,
    PrimaryInference = primary_inference,
    HypothesisFamilySummary = hypothesis_family_summary,
    SignificanceSummary = significance_summary,
    InferenceSensitivity = inference_sensitivity,
    InfluenceDiagnostics = influence_diagnostics,
    BootstrapIndices = bootstrap_indices,
    BootstrapCounts = bootstrap_counts,
    BootstrapIndexAudit = bootstrap_index_audit,
    MCSInputAudit = mcs_input_audit,
    MCSResults = mcs_results,
    MCSSteps = mcs_steps,
    MCSDuplicateAudit = mcs_duplicate_audit,
    MCSSummary = mcs_summary,
    MainForecastLossMatrices = main_forecast_matrices,
    CppBootstrapSource = cpp_source,
    CppBootstrapUnitAudit = cpp_unit_audit,
    HedgeStatisticReconstruction = hedge_statistic_reconstruction,
    HedgeObservedStatistics = hedge_observed_statistics,
    HedgeBootstrapStatistics = hedge_bootstrap_statistics,
    NonlinearHedgeResults = nonlinear_hedge_results,
    HedgeEffectivenessIntervals = hedge_effectiveness_intervals,
    GASNonlinearResults = gas_nonlinear_results,
    CalibrationResults = calibration_results,
    JointCalibrationResults = joint_calibration_results,
    OriginalAggregateCalibration = original_aggregate_calibration,
    GASForecastInference = gas_forecast_inference,
    GASRiskInference = gas_risk_inference,
    GASHedgeInference = gas_hedge_inference,
    HistoricalHedgeInference = historical_hedge_inference,
    DirectIndirectRiskInference = direct_indirect_risk_inference,
    MainResearchResults = main_research_results,
    FixedPrimaryResearch = fixed_primary_research,
    HeadlineRegistry = headline_registry,
    HeadlineResults = headline_results,
    HeadlineSensitivity = headline_sensitivity,
    ForecastDates = forecast_dates,
    SourceMD5 = source_hashes,
    SourceLogMD5 = source_log_hashes,
    ForecastEvaluationCheckpointMD5 = source_hashes[["ForecastEvaluation"]],
    ForecastInferenceInputsMD5 = source_hashes[["ForecastInference"]],
    RiskManagementCheckpointMD5 = source_hashes[["RiskManagement"]],
    RiskInferenceInputsMD5 = source_hashes[["RiskInference"]],
    HedgingCheckpointMD5 = source_hashes[["Hedging"]],
    HedgeInferenceInputsMD5 = source_hashes[["HedgeInference"]],
    StatisticalInferenceCompleted = TRUE,
    NumericalValidationCompleted = TRUE,
    DailyAlignmentValidated = TRUE,
    HACInferenceCompleted = TRUE,
    BlockBootstrapCompleted = TRUE,
    MultipleTestingAdjustmentCompleted = TRUE,
    ModelConfidenceSetAnalysisCompleted = TRUE,
    NonlinearHedgeBootstrapCompleted = TRUE,
    JointCalibrationInferenceCompleted = TRUE,
    OriginalPrimarySpecificationsRetained = TRUE,
    OriginalModelParametersRetained = TRUE,
    SourceCheckpointsChanged = FALSE,
    AdditionalMarginalEstimations = 0L,
    AdditionalCopulaEstimations = 0L,
    AdditionalPredictiveSimulations = 0L,
    CrossMarketIndependenceAssumed = FALSE,
    CrossHourIndependenceAssumed = FALSE,
    ParameterUncertaintyFullyIncorporated = FALSE,
    PreregisteredConfirmatoryAnalysis = FALSE,
    OutOfSampleUsed = TRUE
  )

################################################################################
# 24.2 Temporary Checkpoint and Checksum
################################################################################

  announce("Saving final statistical inference checkpoint.")
  pending_checkpoint <- tempfile(
    pattern = "StatisticalInferenceValidated_",
    tmpdir = cpdir,
    fileext = ".rds"
  )
  on.exit(unlink(pending_checkpoint), add = TRUE)
  save_new(checkpoint, pending_checkpoint)
  checkpoint_hash <- md5(pending_checkpoint)

  rm(
    checkpoint,
    forecast_inputs,
    risk_inputs,
    hedge_inputs,
    hedge_bootstrap,
    gas_bootstrap,
    mcs_inputs,
    all_daily
  )
  invisible(gc())

################################################################################
# 24.3 Independent Verification of the Saved Results
################################################################################

  checkpoint_check <- readRDS(pending_checkpoint)

  stopifnot(
    identical(checkpoint_check$Settings$Version, settings$Version),
    identical(checkpoint_check$WeeklySchedule, weekly_schedule),
    identical(checkpoint_check$ReviewLines, review_lines),
    nrow(checkpoint_check$CrossedExposureResults) == 14L,
    nrow(checkpoint_check$PooledHedgeTests) == nrow(pooled_hedges),
    nrow(checkpoint_check$WeeklyGASTailTests) == 48L,
    nrow(checkpoint_check$DailyHedgeReconciliation) == 6L,
    all(checkpoint_check$DailyHedgeReconciliation$Valid),

    # Compare saved values independently of data.table memory addresses.
    identical(
      as.data.frame(checkpoint_check$MSEBreakdown),
      as.data.frame(decomposition)
    ),
    identical(checkpoint_check$FigureFiles, figure_files),
    nrow(checkpoint_check$WeeklyRiskRefits) == 36L,
    isTRUE(checkpoint_check$StatisticalInferenceCompleted),
    isTRUE(checkpoint_check$NumericalValidationCompleted),
    isTRUE(checkpoint_check$ModelConfidenceSetAnalysisCompleted),
    isTRUE(checkpoint_check$NonlinearHedgeBootstrapCompleted),
    isTRUE(checkpoint_check$MultipleTestingAdjustmentCompleted),
    identical(checkpoint_check$SourceMD5, source_hashes),
    nrow(checkpoint_check$HeadlineResults) == 12L,
    nrow(checkpoint_check$NonlinearHedgeResults) == 2205L,
    nrow(checkpoint_check$JointCalibrationResults) == 144L,
    all(checkpoint_check$InferenceAudit$AllDatesPresent)
  )

  rm(checkpoint_check)
  invisible(gc())

  announce("Independent final checkpoint validation: PASSED")

################################################################################
# 24.4 Completion Record and Text Review
################################################################################

  runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))
  summary16$RuntimeSeconds <- runtime
  summary16$CheckpointSizeMB <- file.info(pending_checkpoint)$size / 1024^2
  summary16$CheckpointMD5 <- checkpoint_hash

  stopifnot(
    identical(source_hashes, setNames(md5(source_paths), names(source_paths))),
    identical(source_log_hashes, setNames(md5(source_logs), names(source_logs)))
  )

  write_table(summary16, "36_FinalStatisticalInferenceSummary")
  write.csv(summary16, pending_log, row.names = FALSE)
  completion_check <- read.csv(pending_log, colClasses = "character")
  stopifnot(
    !file.exists(checkpoint_path), !file.exists(completion),
    identical(completion_check$CheckpointMD5, md5(pending_checkpoint)),
    identical(completion_check$Completed, "TRUE"),
    identical(completion_check$Version, settings$Version)
  )
  writeLines(review_lines, review_path)
  stopifnot(
    identical(readLines(review_path, warn = FALSE), review_lines),
    file.rename(pending_checkpoint, checkpoint_path),
    verified_run(pending_log),
    file.rename(pending_log, completion)
  )


################################################################################
# 25. RESULTS IN THE R CONSOLE
################################################################################

################################################################################
# 25.1 Rejections by Domain and Main Comparisons
################################################################################

  cat("\n============================================================\n")
  cat("FINAL STATISTICAL INFERENCE RESULTS\n")
  cat("============================================================\n")

  cat("\nSTATISTICAL INFERENCE BY DOMAIN\n")
  print(significance_summary, digits = 8)

  cat("\nHEADLINE STATISTICAL COMPARISONS\n")

  print(
    headline_results[,
      .(
        Domain,
        Comparison,
        Exposure,
        TailProbability,
        MeanImprovement,
        HACPValue,
        BootstrapPValue,
        BootstrapPValueHolm,
        BootstrapLower95,
        BootstrapUpper95
      )
    ],
    digits = 8,
    nrows = 100L
  )

################################################################################
# 25.2 GAS Forecast and Risk Comparisons
################################################################################

  cat("\nGAS FORECASTING STATISTICAL INFERENCE\n")

  print(
    gas_forecast_inference[,
      .(
        Comparison,
        Metric,
        MeanImprovement,
        HACPValue,
        BootstrapPValue,
        BootstrapPValueHolm
      )
    ],
    digits = 7,
    nrows = 100L
  )

  cat("\nGAS JOINT VAR-ES STATISTICAL INFERENCE\n")

  print(
    gas_risk_inference[
      Metric == "FZScoreImprovement" & TailProbability %in% c(0.05, 0.01),
      .(
        Comparison,
        Exposure,
        TailProbability,
        MeanImprovement,
        BootstrapPValue,
        BootstrapPValueHolm,
        BootstrapLower95,
        BootstrapUpper95
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 25.3 Hedge Effectiveness and Historical Benchmarks
################################################################################

  cat("\nNONLINEAR GAS HEDGE STATISTICAL INFERENCE\n")

  print(
    gas_nonlinear_results[
      BlockLength == 7L,
      .(
        Sample,
        Metric,
        ObservedImprovement,
        BootstrapPValue,
        BootstrapPValueHolm,
        BootstrapLower95,
        BootstrapUpper95
      )
    ],
    digits = 7,
    nrows = 100L
  )

  cat("\nCOPULA VERSUS HISTORICAL HEDGE INFERENCE\n")

  print(
    historical_hedge_inference[
      Metric == "SquaredLossImprovement",
      .(Comparison, MeanImprovement, HACPValue, BootstrapPValue, BootstrapPValueHolm)
    ],
    digits = 7,
    nrows = 100L
  )

  cat("\nHEDGE EFFECTIVENESS CONFIDENCE INTERVALS\n")

  print(
    hedge_effectiveness_intervals[
      BlockLength == 7L,
      .(Strategy, VarianceEffectiveness, BootstrapLower95, BootstrapUpper95)
    ][order(-VarianceEffectiveness)
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 25.4 Joint Calibration at the 95% Confidence Level
################################################################################

  cat("\nJOINT 95% VAR-ES BOOTSTRAP CALIBRATION\n")

  print(
    joint_calibration_results[
      BlockLength == 7L & TailProbability == 0.05,
      .(
        Benchmark,
        Exposure,
        MeanVaRResidual,
        MeanESResidual,
        JointBootstrapPValue,
        JointBootstrapPValueHolm
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 25.5 Model Confidence Sets
################################################################################

  cat("\nMAIN FORECAST MODEL CONFIDENCE SETS\n")

  print(
    mcs_summary[
      BlockLength == 7L & grepl("^ForecastMain__", Matrix),
      .(Matrix, OriginalModels, IncludedModels90, ConfidenceSet90, ConfidenceSet95)
    ],
    nrows = 100L
  )

  cat("\nHEDGE MODEL CONFIDENCE SETS\n")

  print(
    mcs_summary[
      BlockLength == 7L & grepl("^Hedge__", Matrix),
      .(Matrix, OriginalModels, IncludedModels90, ConfidenceSet90, ConfidenceSet95)
    ],
    nrows = 100L
  )

################################################################################
# 25.6 Final Summary and Validation
################################################################################

  cat("\n============================================================\n")
  cat("FINAL STATISTICAL INFERENCE SUMMARY\n")
  cat("============================================================\n")
  print(summary16, digits = 8, row.names = FALSE)

  cat("\nFINAL VALIDATION\n")
  cat("Original source checkpoints unchanged: TRUE\n")
  cat("Original primary specifications retained: TRUE\n")
  cat("Original model parameters retained: TRUE\n")
  cat("Daily forecast inference alignment: PASSED\n")
  cat("Daily risk inference alignment: PASSED\n")
  cat("Daily hedge inference alignment: PASSED\n")
  cat("HAC inference completed: TRUE\n")
  cat("Paired moving block bootstrap completed: TRUE\n")
  cat("Holm multiple-testing adjustments completed: TRUE\n")
  cat("Model Confidence Set analysis completed: TRUE\n")
  cat("Nonlinear variance and ES bootstrap completed: TRUE\n")
  cat("Joint VaR-ES calibration inference completed: TRUE\n")
  cat("Additional marginal estimations: 0\n")
  cat("Additional copula estimations: 0\n")
  cat("Additional predictive simulations: 0\n")
  cat("Cross-market independence assumed: FALSE\n")
  cat("Cross-hour independence assumed: FALSE\n")
  cat("Preregistered confirmatory analysis: FALSE\n")
  cat("\nRuntime seconds:", round(runtime, 2), "\n")
  cat("Runtime minutes:", round(runtime / 60, 2), "\n")
  cat("Final checkpoint size (MB):", round(summary16$CheckpointSizeMB, 2), "\n")
  cat("\nFinal checkpoint:", checkpoint_path, "\n")
  cat("Completion record:", completion, "\n")

  cat("\n============================================================\n")

################################################################################
# 25.7 Changes in Hedged Mean Squared Error
################################################################################

  cat("\nPOOLED MSE | RATIO CHANGES ON THE SAME PRICE ERRORS\n\n")
  print(
    pooled_primary[Scope == "All" & Family == "ChangeRatios" & Metric == "MSE",
      .(BaseExposure, Baseline, Alternative, Gain, RelativeGainPct, Lower95,
        Upper95, BootstrapP, BootstrapHolm)]
  )

  cat("\nHEDGED MSE | TWO ORDERS OF THE SAME COMPARISON\n\n")
  print(decomposition, digits = 6)

  cat("\nScript 16 completed and verified.\n")
  cat("Review file: ", review_path, "\n", sep = "")
  invisible(summary16)
}


################################################################################
# 26. RUN AND REVIEW THE MAIN TESTS
################################################################################

################################################################################
# 26.1 Run the Statistical Inference
################################################################################

# The main function restores the working directory when it returns.
run_statistical_inference_weekly()

################################################################################
# 26.2 Display the Weekly Review
################################################################################

# Locate the review in the same project as the completed analysis.
review_file <- local({
  project <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
  if (!dir.exists(file.path(project, "06_Checkpoints"))) {
    project <- getwd()
  }
  file.path(
    project,
    "04_Results",
    "16_StatisticalInference_Weekly365_v2",
    "16_Weekly365_Review.txt"
  )
})

stopifnot(file.exists(review_file))

cat(readLines(review_file, warn = FALSE), sep = "\n")

################################################################################
# 26.3 Verify the Saved Results before Comparing Block Lengths
################################################################################

local({
  project <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
  run <- "16_StatisticalInference_Weekly365_v2"

  if (!dir.exists(file.path(project, "06_Checkpoints", run))) {
    project <- getwd()
  }
  checkpoint <- file.path(
    project, "06_Checkpoints", run, "StatisticalInferenceCheckpoint.rds"
  )
  completion <- file.path(project, "07_Logs", paste0(run, "_Completed.csv"))

  if (!all(file.exists(c(checkpoint, completion)))) {
    stop("Check the project folder in Section 16.1 and the Script 16 V2 completion log.")
  }
  log_record <- read.csv(completion, colClasses = "character")
  stopifnot(
    nrow(log_record) == 1L,
    identical(log_record$Completed, "TRUE"),
    identical(log_record$Version, "16_StatisticalInference_Weekly365_V2"),
    identical(log_record$CheckpointMD5, unname(tools::md5sum(checkpoint)))
  )
  saved <- readRDS(checkpoint)
  blocks <- c(7L, 14L, 28L)
  stopifnot(
    isTRUE(saved$StatisticalInferenceCompleted),
    identical(saved$Settings$Version, log_record$Version),
    identical(as.integer(saved$Settings$BlockLengths), blocks),
    all(saved$DailyHedgeReconciliation$Valid)
  )

################################################################################
# 26.4 Adjusted Probabilities across Block Lengths
################################################################################

  # Read the adjusted results from the checkpoint. The three block lengths
  # refer to the same evaluation period.
  display <- function(title, label, block, gain, adjusted) {
    old_options <- options(width = max(160L, getOption("width")))
    on.exit(options(old_options), add = TRUE)
    d <- data.frame(
      Test = label,
      Block = block,
      Gain = gain,
      P = adjusted,
      stringsAsFactors = FALSE
    )
    stopifnot(
      nrow(d) > 0L,
      !anyNA(d$Test),
      !anyDuplicated(d[c("Test", "Block")]),
      all(d$Block %in% blocks)
    )
    keys <- unique(d$Test)
    by_block <- lapply(blocks, function(k) {
      a <- d[d$Block == k, , drop = FALSE]
      stopifnot(setequal(a$Test, keys))
      a[match(keys, a$Test), , drop = FALSE]
    })
    for (a in by_block) {
      stopifnot(isTRUE(all.equal(a$Gain, by_block[[1L]]$Gain, tolerance = 1e-8)))
    }
    p <- do.call(cbind, lapply(by_block, function(a) a$P))
    stopifnot(all(is.na(p) | (p >= 0 & p <= 1)))
    colnames(p) <- paste0("Holm_", blocks, "d")
    result <- data.frame(
      Comparison = keys,
      Gain = round(by_block[[1L]]$Gain, 5L),
      round(p, 5L),
      BlocksBelow05 = ifelse(rowSums(is.na(p)) > 0L, NA_integer_, rowSums(p < 0.05))
    )
    cat("\n", title, "\n\n", sep = "")
    print(result, row.names = FALSE)
  }

  cat("\nSCRIPT 16 V2 | BLOCK LENGTH SENSITIVITY\n")
  cat("Positive gains favour the first model named in each comparison.\n")
  cat("Fixed2 and Weekly2 are bivariate. Fixed6 and Weekly6 are six-market.\n")
  cat("The p-values retain their original Holm families from Script 16.\n")
  cat("BlocksBelow05 counts the block lengths with adjusted p below 0.05.\n")
  cat("The primary block length is 7 days. The checks use 14 and 28 days.\n")

################################################################################
# 26.5 Changes in Hedge Ratios and Price Innovations
################################################################################

  pooled <- as.data.frame(saved$PooledHedgeTests)
  core <- subset(
    pooled,
    Scope == "All" & Metric == "MSE" &
      (Family %in% c("CompleteSystem", "ChangeErrors") |
         (BaseExposure == "Weekly" & Family %in% c(
           "ChangeRatios", "Historical", "BivariateVsSixMarket", "AgainstBenchmarks"
         )))
  )
  display(
    "1. Pooled MSE reduction | ratio path and forecast errors in parentheses",
    paste0(core$Alternative, " (", core$AlternativeExposure, ") vs ",
           core$Baseline, " (", core$BaseExposure, ")"),
    core$BlockLength,
    core$Gain,
    core$BootstrapHolm
  )

################################################################################
# 26.6 Weekly GAS Hedges on Weekly Price Innovations
################################################################################

  selected <- subset(
    pooled,
    BaseExposure == "Weekly" & Alternative == "Weekly2" &
      Family %in% c("SelectedGAS", "SelectedVsStatic") &
      Metric %in% c("MSE", "HEpp")
  )
  display(
    "2. Weekly selection vs static | MSE reduction and HE gain in percentage points",
    paste(selected$Scope, selected$Alternative, "vs", selected$Baseline, selected$Metric),
    selected$BlockLength,
    selected$Gain,
    selected$BootstrapHolm
  )
  tail_tests <- subset(as.data.frame(saved$WeeklyGASTailTests), Exposure == "Weekly")
  display(
    "3. Realized ES reduction | weekly GAS vs static on weekly price errors",
    paste(tail_tests$Scope, "vs", tail_tests$Baseline, tail_tests$Metric),
    tail_tests$BlockLength,
    tail_tests$Gain,
    tail_tests$BootstrapHolm
  )

################################################################################
# 26.7 Spread and Joint Risk Scores
################################################################################

  daily <- as.data.frame(saved$InferenceResults)
  forecast <- subset(
    daily,
    Domain == "Forecast" & Metric == "CRPSImprovement" &
      ComparisonFamily %in% c("WeeklyGAS", "AdaptiveFixed", "PrimaryGAS")
  )
  display(
    "4. Daily CRPS reduction | Adaptive refers to weekly marginal fits",
    forecast$Comparison,
    forecast$BlockLength,
    forecast$MeanImprovement,
    forecast$BootstrapPValueHolm
  )
  risk <- subset(
    daily,
    Domain == "Risk" & Metric == "FZScoreImprovement" &
      TailProbability %in% c(0.05, 0.01) &
      (ComparisonFamily == "WeeklyGAS" |
         Comparison == "BivariateAdaptive_vs_DirectAdaptive")
  )
  display(
    "5. Joint VaR-ES score reduction | both spread directions",
    paste(risk$Comparison, risk$Exposure, paste0(round(100 * (1 - risk$TailProbability)), "%")),
    risk$BlockLength,
    risk$MeanImprovement,
    risk$BootstrapPValueHolm
  )

################################################################################
# 26.8 Calibration of the Risk Forecasts
################################################################################

  joint <- subset(
    as.data.frame(saved$JointCalibrationResults),
    TailProbability %in% c(0.05, 0.01)
  )

  cat("\n6. Joint calibration | rejection indicates evidence of miscalibration\n\n")

  calibration <- do.call(rbind, lapply(c(0.05, 0.01), function(alpha) {
    do.call(rbind, lapply(blocks, function(k) {
      a <- subset(joint, BlockLength == k & TailProbability == alpha)
      stopifnot(nrow(a) == 16L, !anyDuplicated(a[c("Benchmark", "Exposure")]))
      p <- a$JointBootstrapPValueHolm
      data.frame(
        Confidence = paste0(round(100 * (1 - alpha)), "%"),
        BlockDays = k,
        Available = sum(is.finite(p)),
        Rejected = sum(p < 0.05, na.rm = TRUE),
        Unavailable = sum(!is.finite(p))
      )
    }))
  }))

  print(calibration, row.names = FALSE)

  cat("\nReview complete. The original checkpoint and results are unchanged.\n")
})


################################################################################
# 27. GAS COMPARISONS WITH WEEKLY BIC MARGINS
################################################################################

################################################################################
# 27.1 Forecast Panels and Matched Static Copulas
################################################################################

# Use each series once per strategy. Retain the same observations
# when comparing GAS with a static copula of the same family and rotation.
gas16_panels <- function(sim, matched, selected) {
  routes <- c("StaticBIC", "FinalBIC", "FinalAIC", "GASOnlyBIC")
  m <- as.data.table(sim$RouteMap)[
    Framework == "BIC" & Scheme == "Adaptive" & Dimension == 2L & Route %in% routes
  ]
  x <- sim$Forecasts
  setDT(x)

  a <- x[
    Framework == "BIC" &
      Scheme == "Adaptive" & Dimension == 2L & BacktestEligible == 1,
    .(
      ForecastID,
      ModelID,
      PairID,
      Date = as.Date(Date),
      FamilyCode,
      Type,
      CRPS,
      RealizedSpread,
      RealizedInnovationA,
      RealizedInnovationB,
      HedgeRatio,
      Q01,
      Q05,
      Q10,
      Q90,
      Q95,
      Q99,
      ES01Lower,
      ES05Lower,
      ES10Lower,
      ES90Upper,
      ES95Upper,
      ES99Upper
    )
  ]

  setorder(a, PairID, Date)

  panels <- setNames(
    lapply(routes, function(r) {
      ids <- unique(m[Route == r, ForecastID])
      z <- a[ForecastID %in% ids]
      stopifnot(
        length(ids) == 120L,
        nrow(z) == 37190L,
        uniqueN(z$PairID) == 120L,
        !anyDuplicated(z, by = c("PairID", "Date")),
        uniqueN(z$ModelID) == 120L
      )
      z
    }),
    routes
  )

  base <- panels$StaticBIC
  final <- panels$FinalBIC
  gas <- panels$GASOnlyBIC
  use <- final$Type == "GAS"

  stopifnot(
    all(base$Type == "Static"),
    all(gas$Type == "GAS"),
    uniqueN(final$PairID[use]) == 39L,
    uniqueN(final$PairID[!use]) == 81L,
    setequal(final$PairID[use], selected),
    uniqueN(panels$FinalAIC[Type == "GAS", PairID]) == 106L,
    all(final$ForecastID[use] == gas$ForecastID[use]),
    all(final$ForecastID[!use] == base$ForecastID[!use])
  )

  for (z in panels) {
    stopifnot(identical(z$PairID, base$PairID), identical(z$Date, base$Date))
    for (k in c("RealizedSpread", "RealizedInnovationA", "RealizedInnovationB")) {
      stopifnot(max(abs(z[[k]] - base[[k]])) < 1e-7)
    }
  }

  same <- a[Type == "Static" & ModelID %in% matched$ModelID]
  ix <- gas$PairID %in% matched$PairID

  stopifnot(
    nrow(matched) == 30L,
    uniqueN(matched$PairID) == 30L,
    all(use[ix]),
    identical(same$PairID, gas$PairID[ix]),
    identical(same$Date, gas$Date[ix]),
    all(same$FamilyCode == gas$FamilyCode[ix]),
    all(same$ModelID == matched$ModelID[match(same$PairID, matched$PairID)])
  )

  list(
    panels = panels,
    same = same,
    selected = use,
    matched = ix
  )
}

################################################################################
# 27.2 Daily Forecast Losses and Hedge Moments
################################################################################

gas16_days <- function(z) {
  z <- copy(z)

  # Use the logistic Fissler-Ziegel score from Script 14 with a common
  # scale of 100 EUR/MWh for both loss directions.
  for (s in c(1, -1)) {
    for (q in c(10L, 5L, 1L)) {
      p <- q / 100
      code <- sprintf("%02d", if (s == 1) 100L - q else q)
      side <- if (s == 1) {
        "Upper"
      } else {
        "Lower"
      }
      label <- paste(if (s == 1) "Positive" else "Negative", 100 - q, sep = "_")
      loss <- s * z$RealizedSpread
      v <- s * z[[paste0("Q", code)]]
      e <- s * z[[paste0("ES", code, side)]]
      stopifnot(
        length(e) == nrow(z),
        length(v) == nrow(z),
        all(e >= v - 1e-6)
      )
      excess <- pmax(loss - v, 0)
      ql <- p * (v - loss) + excess
      fz <- ql + (1 + plogis(-e / 100)) * (v - e + excess / p) +
        e - 100 * log1p(exp(-abs(e / 100))) - pmax(-e, 0)
      set(z, j = paste0("VaR_", label), value = ql)
      set(z, j = paste0("JointFZ_", label), value = fz)
    }
  }

  # All hedge ratios in this comparison use the same weekly innovations.
  z[, hedge := RealizedInnovationA - HedgeRatio * RealizedInnovationB]
  z[, HedgeMSE := hedge^2]

  fields <- c(
    "CRPS",
    grep("^(VaR_|JointFZ_)", names(z), value = TRUE),
    "HedgeMSE",
    "hedge",
    "RealizedInnovationA"
  )
  z[, local2 := RealizedInnovationA^2]
  ans <- z[,
    c(list(N = .N), lapply(.SD, sum)),
    by = Date,
    .SDcols = c(fields, "local2")
  ]
  setorder(ans, Date)

  stopifnot(
    nrow(ans) == 310L,
    all(ans$Date == as.Date("2026-01-01") + 0:309),
    all(is.finite(as.matrix(ans[, -1])))
  )

  ans
}

################################################################################
# 27.3 Eight Comparisons of the Selection Rules
################################################################################

gas16_contrasts <- function(p) {
  a <- p$panels

  make <- function(b, w, idx = rep(TRUE, nrow(w))) {
    z <- w[idx]
    if (nrow(b) == nrow(w)) {
      b <- b[idx]
    }
    stopifnot(identical(b$Date, z$Date), identical(b$PairID, z$PairID))
    for (k in c("RealizedSpread", "RealizedInnovationA", "RealizedInnovationB")) {
      stopifnot(max(abs(b[[k]] - z[[k]])) < 1e-7)
    }
    list(
      base = gas16_days(b),
      alt = gas16_days(z),
      pairs = uniqueN(z$PairID)
    )
  }

  out <- list(
    GAS120_vs_Static = make(a$StaticBIC, a$GASOnlyBIC),
    GAS39_vs_Static = make(a$StaticBIC, a$GASOnlyBIC, p$selected),
    GAS81_vs_Static = make(a$StaticBIC, a$GASOnlyBIC, !p$selected),
    GAS30_vs_SameFamily = make(p$same, a$GASOnlyBIC, p$matched),
    FinalAIC_vs_FinalBIC = make(a$FinalBIC, a$FinalAIC),
    GASOnlyBIC_vs_FinalAIC = make(a$FinalAIC, a$GASOnlyBIC),
    FinalBIC_vs_Static = make(a$StaticBIC, a$FinalBIC),
    FinalAIC_vs_Static = make(a$StaticBIC, a$FinalAIC)
  )

  # The 39 selected series and the other 81 together cover all 120 series.
  for (k in c("base", "alt")) {
    err <-
      as.matrix(out[[1]][[k]][, -1]) -
      as.matrix(out[[2]][[k]][, -1]) - as.matrix(out[[3]][[k]][, -1])
    stopifnot(max(abs(err) / pmax(1, abs(as.matrix(out[[1]][[k]][, -1])))) < 1e-7)
  }

  out
}

################################################################################
# 27.4 Reconciliation with Scripts 13-15
################################################################################

gas16_check <- function(cs, f, r, h) {
  paths <- list(
    StaticBIC = cs[[1]]$base,
    GASOnlyBIC = cs[[1]]$alt,
    FinalBIC = cs[[5]]$base,
    FinalAIC = cs[[5]]$alt
  )
  audit <- list()

  for (route in names(paths)) {
    d <- paths[[route]]

    check <- function(z, metric, col) {
      z <- z[order(Date)]
      stopifnot(
        nrow(z) == 310L,
        all(as.Date(z$Date) == d$Date),
        all(z$EligibleObservations == d$N),
        col %in% names(z)
      )
      delta <- abs(z[[col]] - d[[metric]])
      stopifnot(all(delta <= 1e-7 * pmax(1, abs(z[[col]]))))
      data.table(Route = route, Metric = metric, MaxAbsDifference = max(delta))
    }
    id <- paste0("BIC__Adaptive__2__", route)
    rows <- list(
      check(f[EvaluationID == id], "CRPS", "CRPS"),
      check(
        h[
          Framework == "BIC" &
            Scheme == "Adaptive" &
            Dimension == 2L & EvaluationBasis == "FrameworkNative" & Route == route
        ],
        "HedgeMSE",
        "SquaredHedgedLoss"
      )
    )

    for (side in c("Positive", "Negative")) {
      for (q in c(10, 5, 1)) {
        z <- r[
          EvaluationID == id & Exposure == paste0(side, "SpreadLoss") &
            abs(TailProbability - q / 100) < 1e-10
        ]
        for (k in c("VaR", "JointFZ")) {
          rows[[length(rows) + 1L]] <-
            check(
              z,
              paste(k, side, 100 - q, sep = "_"),
              if (k == "VaR") {
                "QuantileLoss"
              } else {
                "FZScore"
              }
            )
        }
      }
    }
    audit[[route]] <- rbindlist(rows)
  }

  rbindlist(audit)
}

################################################################################
# 27.5 HAC and Paired Bootstrap Tests
################################################################################

# Recalculate the pooled denominators in each draw. For HAC inference
# use the daily influence series of the corresponding ratio.
gas16_tests <- function(cs, counts) {
  rows <- list()
  daily <- list()

  for (nm in names(cs)) {
    b <- cs[[nm]]$base
    a <- cs[[nm]]$alt
    stopifnot(identical(b$N, a$N), all(b$N > 0))
    daily[[nm]] <- rbindlist(list(Baseline = b, Alternative = a), idcol = "Method")
    fields <- setdiff(names(b), c("Date", "hedge", "RealizedInnovationA", "local2"))
    B <- as.matrix(b[, ..fields])
    A <- as.matrix(a[, ..fields])
    total <- sum(b$N)
    he <- function(z) {
      u <- z$RealizedInnovationA
      v <- z$hedge
      U <- sum(z$local2) / total - (sum(u) / total)^2
      V <- sum(z$HedgeMSE) / total - (sum(v) / total)^2
      stopifnot(U > 0)
      iu <- (
        z$local2 - 2 * sum(u) / total * u + ((sum(u) / total)^2 - U) * z$N
      ) / mean(z$N)
      iv <- (
        z$HedgeMSE - 2 * sum(v) / total * v + ((sum(v) / total)^2 - V) * z$N
      ) / mean(z$N)
      list(value = 100 * (1 - V / U), influence = -100 * (iv - V / U * iu) / U)
    }
    hb <- he(b)
    ha <- he(a)
    metric <- c(fields[-1], "HEpp")
    baseline <- c(colSums(B)[-1] / total, hb$value)
    alternative <- c(colSums(A)[-1] / total, ha$value)

    # A positive gain favours the alternative. Express the change in
    # variance reduction in percentage points.
    gain <- (baseline - alternative) * c(rep(1, length(metric) - 1), -1)
    dif <- (B - A)[, -1, drop = FALSE]
    influence <- cbind(
      (dif - outer(b$N, gain[-length(gain)])) / mean(b$N),
      ha$influence - hb$influence
    )
    stopifnot(max(abs(colMeans(influence))) < 1e-6)

    # Reuse the date counts from the main 1,999-draw bootstrap.
    for (key in names(counts)) {
      W <- counts[[key]]
      stopifnot(nrow(W) == 310L, all(colSums(W) == 310L))
      den <- drop(crossprod(W, b$N))

      variance <- function(x, x2) {
        drop(crossprod(W, x2)) / den - (drop(crossprod(W, x)) / den)^2
      }

      vu <- variance(b$RealizedInnovationA, b$local2)
      stopifnot(all(vu > 0))
      boot <- cbind(
        crossprod(W, dif) / den,
        100 * (variance(b$hedge, b$HedgeMSE) - variance(a$hedge, a$HedgeMSE)) / vu
      )
      stopifnot(all(is.finite(boot)))
      lag <- as.integer(key)

      for (j in seq_along(metric)) {
        g <- gain[j]
        y <- boot[, j] - mean(boot[, j])
        ci <- g - quantile(y, c(0.975, 0.025), names = FALSE, type = 8)
        x <- influence[, j]
        n <- length(x)
        lrv <- sum(x * x) / n
        for (k in seq_len(lag)) {
          lrv <- lrv + 2 * (1 - k / (lag + 1)) * sum(x[-(1:k)] * x[1:(n - k)]) / n
        }
        se <- sqrt(max(0, lrv) / n)
        hp <- if (se > 0) {
          2 * pnorm(-abs(g / se))
        } else if (g == 0) {
          1
        } else {
          NA_real_
        }
        bp <- if (diff(range(y)) == 0 && g != 0) {
          NA_real_
        } else {
          (1 + sum(abs(y) >= abs(g))) / (1 + length(y))
        }
        rows[[length(rows) + 1L]] <- data.table(
          Comparison = nm,
          PairHours = cs[[nm]]$pairs,
          Observations = total,
          Days = n,
          Metric = metric[j],
          BlockDays = lag,
          Baseline = baseline[j],
          Alternative = alternative[j],
          Gain = g,
          Lower95 = ci[1],
          Upper95 = ci[2],
          BootstrapP = bp,
          HACSE = se,
          HACP = hp
        )
      }
    }
  }

  ans <- rbindlist(rows)

  # Adjust within each outcome and across all eight comparisons for
  # each of the 15 outcomes, separately for each block length.
  ans[,
    `:=`(
      BootstrapHolm = p.adjust(BootstrapP, "holm"),
      HACHolm = p.adjust(HACP, "holm")
    ),
    by = .(BlockDays, Metric)
  ]

  ans[, BootstrapHolmAll := p.adjust(BootstrapP, "holm"), by = BlockDays]

  stopifnot(nrow(ans) == 360L, all(ans[, .N, by = .(BlockDays, Metric)]$N == 8L))
  list(results = ans, daily = rbindlist(daily, idcol = "Comparison"))
}

################################################################################
# 27.6 Saved Checkpoints and Bootstrap Counts
################################################################################

# The main checkpoint supplies the bootstrap counts and input checksums.
run_gas_extension16 <- function(
    PROJECT_DIR = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
) {
  if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints"))) {
    PROJECT_DIR <- getwd()
  }

  old <- setwd(PROJECT_DIR)
  on.exit(setwd(old), add = TRUE)

  library(data.table)
  nt <- setDTthreads(2L)
  on.exit(setDTthreads(nt), add = TRUE)

  target <- "04_Results/16_StatisticalInference_Weekly365_v2/GAS_Extension"
  cp <-
    "06_Checkpoints/16_StatisticalInference_Weekly365_v2/StatisticalInferenceCheckpoint.rds"
  s <- readRDS(cp)

  stopifnot(
    isTRUE(s$StatisticalInferenceCompleted),
    identical(s$Settings$PrimaryBlockLength, 7L)
  )

  counts <- s$BootstrapCounts
  stopifnot(setequal(names(counts), c("7", "14", "28")))
  hashes <- s$SourceMD5

  rm(s)
  gc()

  get_input <- function(k, file) {
    path <- file.path("06_Checkpoints", file)
    stopifnot(unname(tools::md5sum(path)) == hashes[[k]])
    readRDS(path)
  }

  h <- get_input("Hedging", "15_Hedging_Weekly365/HedgingCheckpoint.rds")
  simpath <-
    "06_Checkpoints/12_PredictiveSimulation_Weekly365/PredictiveSimulationCheckpoint.rds"
  stopifnot(unname(tools::md5sum(simpath)) == h$PredictiveSimulationCheckpointMD5)
  matched <- h$WeeklySameFamilyMap
  hd <- as.data.table(h$RouteDaily)

  rm(h)
  f <- get_input(
    "ForecastInference",
    "13_ForecastEvaluation_Weekly365/ForecastInferenceInputs.rds"
  )
  fd <- as.data.table(f$RouteDailyLosses)
  selected <- f$WeeklyGASSelectionAudit$PairID

  rm(f)
  r <- get_input(
    "RiskInference",
    "14_RiskManagement_Weekly365_v2/RiskInferenceInputs.rds"
  )
  rd <- as.data.table(r$RouteDailyRiskLosses)

  rm(r)
  gc()
  cat("\n16.27 | Reading existing weekly forecasts", "and matching pair-hours...\n")
  p <- gas16_panels(readRDS(simpath), matched, selected)
  gc()
  membership <- p$panels$FinalBIC[, .(PairID, ModelID, Type)]
  membership[, SameFamily30 := p$matched]
  membership <- unique(membership)
  cs <- gas16_contrasts(p)
  audit <- gas16_check(cs, fd, rd, hd)
  result <- gas16_tests(cs, counts)
  main <- result$results[BlockDays == 7L]

################################################################################
# 27.7 Summary of the GAS Comparisons
################################################################################

  review <- c(
    "Script 16 | Exploratory dependence comparisons, weekly BIC margins",
    "The first strategy in a label is the alternative.",
    "Positive gains favour the alternative.",
    "GAS81 covers the pair-hours where BIC chose static.",
    "GAS30 uses matched copula families.",
    "VaR is evaluated using quantile loss.",
    "JointFZ scores VaR and ES together at scale 100.",
    "Positive and negative refer to spread loss direction.",
    "Levels are confidence percentages.",
    "HedgeMSE and variance HE use weekly price errors.",
    "HE levels are percentages and gains are percentage points.",
    "Pooled observation weights.",
    "Whole delivery days resampled jointly.",
    "Primary block length is 7 days.",
    "Two-sided pointwise 95% bootstrap intervals.",
    "Holm adjustment across eight comparisons per metric.",
    "BootstrapHolmAll covers all 120 hypotheses per block length.",
    "HAC uses the same lag as the block length.",
    "These exploratory families and pooled weights differ from the original Script 16 tests.",
    "No new estimation or simulation.",
    "Inference is conditional on the fitted forecasts.",
    capture.output(
      print(
        as.data.frame(
          main[, .(Comparison, Metric, Gain, Lower95, Upper95, BootstrapHolm)]
        ),
        row.names = FALSE,
        digits = 6,
        max = 2000
      )
    )
  )

################################################################################
# 27.8 Supplementary Tables and Text Review
################################################################################

  dir.create(target, recursive = TRUE, showWarnings = FALSE)

  for (k in c("Primary", "Sensitivity", "Daily", "Audit", "Membership")) {
    obj <- switch(
      k,
      Primary = main,
      Sensitivity = result$results,
      Daily = result$daily,
      Audit = audit,
      Membership = membership
    )
    fwrite(obj, file.path(target, paste0(k, ".csv")))
  }

  writeLines(review, file.path(target, "16_GAS_Review.txt"))

################################################################################
# 27.9 Seven-Day CRPS Results
################################################################################

  cat("\n============================================================\n")
  cat("\nADDITIONAL GAS INFERENCE | WEEKLY BIC MARGINS\n\n")

  print(main[Metric == "CRPS", .(Comparison, Gain, Lower95, Upper95, BootstrapHolm)])

  cat("\n16.27 complete. Output:", normalizePath(target), "\n")
  invisible(main)
}

################################################################################
# 27.10 Run the Weekly GAS Comparisons
################################################################################

run_gas_extension16()

################################################################################
# 27.11 Display the GAS Review and Sensitivity Results
################################################################################

gas_results <- local({
  project <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
  if (!dir.exists(file.path(project, "06_Checkpoints"))) {
    project <- getwd()
  }

  folder <- file.path(
    project, "04_Results", "16_StatisticalInference_Weekly365_v2", "GAS_Extension"
  )
  cat(readLines(file.path(folder, "16_GAS_Review.txt")), sep = "\n")

  library(data.table)
  fread(file.path(folder, "Sensitivity.csv"))
})

print(
  gas_results[
    Metric %in% c(
      "CRPS",
      "VaR_Positive_95",
      "VaR_Negative_95",
      "JointFZ_Positive_95",
      "JointFZ_Negative_95",
      "HedgeMSE",
      "HEpp"
    ),
    .(Comparison, Metric, BlockDays, Gain, BootstrapHolm, BootstrapHolmAll, HACHolm)
  ][order(Metric, Comparison, BlockDays)],
  nrows = 200
)


################################################################################
# 28. EXTENDED BOOTSTRAP FOR WEEKLY GAS COMPARISONS
################################################################################

################################################################################
# 28.1 Settings and Input Files
################################################################################

run_1628 <- function(root = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())) {
  library(data.table)
  rel <- paste0(
    "04_Results/",
    "16_StatisticalInference_Weekly365_v2/",
    "GAS_Extension"
  )

  if (!file.exists(file.path(root, rel, "Daily.csv"))) {
    root <- getwd()
  }
  src <- file.path(root, rel)
  out <- file.path(src, "Bootstrap49999")

  B <- 49999L
  n <- 310L
  cat("\n============================================================\n")
  cat("\nSCRIPT 16.28 | EXTENDED GAS BOOTSTRAP INFERENCE\n")
  cat(
    "\nBootstrap replications:", B,
    "\nOut-of-sample days:", n,
    "\nPrimary block length: 7 days",
    "\nAlternative block lengths: 14 and 28 days",
    "\nConfidence level: 95%\n"
  )

################################################################################
# 28.2 Daily Results from Section 27
################################################################################

  d <- fread(file.path(src, "Daily.csv"))
  ref <- fread(file.path(src, "Primary.csv"))
  d[, Date := as.Date(Date)]
  ids <- unique(d$Comparison)
  g39 <- "GAS39_vs_Static"
  g81 <- "GAS81_vs_Static"
  gap <- "Gain39_minus_Gain81"
  metrics <- unique(ref$Metric)
  losses <- setdiff(metrics, "HEpp")

  cols <- c("N", losses, "hedge", "RealizedInnovationA", "local2")

################################################################################
# 28.3 Sample and Loss Measures
################################################################################

  stopifnot(
    length(ids) == 8L,
    all(c(g39, g81) %in% ids),
    length(losses) == 14L,
    "HEpp" %in% metrics,
    nrow(ref) == 120L,
    nrow(d) == 16L * n,
    all(cols %in% names(d))
  )

  cat(
    "\nOriginal comparisons:", length(ids),
    "\nEvaluation metrics:", length(metrics),
    "\nOriginal hypotheses:", nrow(ref),
    "\nDaily input records:", nrow(d),
    "\n"
  )
  cat("\nOriginal input structure: PASSED\n")

################################################################################
# 28.4 Daily Totals for Each Strategy
################################################################################

  read_panel <- function(id, method) {
    z <- d[Comparison == id & Method == method][order(Date)]
    x <- as.matrix(z[, ..cols])
    stopifnot(
      nrow(z) == n,
      all(z$Date == as.Date("2026-01-01") + 0:309),
      all(is.finite(x)),
      all(x[, "N"] > 0)
    )
    x
  }

  panels <- setNames(
    lapply(ids, function(id) {
      b <- read_panel(id, "Baseline")
      a <- read_panel(id, "Alternative")
      stopifnot(all(b[, "N"] == a[, "N"]))
      list(b = b, a = a)
    }),
    ids
  )

  cat("\nDaily baseline and alternative panels: PASSED\n")

################################################################################
# 28.5 Reconciliation of the 39 and 81 Series with the Full Sample
################################################################################

  for (side in c("a", "b")) {
    full <- panels[["GAS120_vs_Static"]][[side]]
    parts <- panels[[g39]][[side]] + panels[[g81]][[side]]
    stopifnot(all(abs(full - parts) <= 1e-6 * pmax(1, abs(full))))
  }

  cat("\nGAS39 + GAS81 reconstruction: PASSED\n")

################################################################################
# 28.6 Pooled Losses and Variance Reduction
################################################################################

  # Subtract the alternative loss from the baseline loss. For variance
  # reduction subtract the baseline from the alternative.
  gains <- function(b, a) {
    N <- b[, "N"]
    variance <- function(x, sq, first) {
      x[, sq] / N - (x[, first] / N)^2
    }
    he <- function(x) {
      u <- variance(x, "local2", "RealizedInnovationA")
      stopifnot(all(u > 0))
      100 * (1 - variance(x, "HedgeMSE", "hedge") / u)
    }
    cbind(
      (b[, losses, drop = FALSE] - a[, losses, drop = FALSE]) / N,
      HEpp = he(a) - he(b)
    )
  }

################################################################################
# 28.7 Difference in Gains between the Two Selection Groups
################################################################################

  # A positive difference means that GAS improves the outcome more
  # for the selected 39 series than for the other 81.
  evaluate <- function(total) {
    z <- lapply(
      panels,
      function(p) {
        gains(total(p$b), total(p$a))
      }
    )
    z[[gap]] <- z[[g39]] - z[[g81]]
    z
  }

  observed <- evaluate(
    function(x) {
      t(colSums(x))
    }
  )

################################################################################
# 28.8 Reconciliation of the Estimates with Section 27
################################################################################

  for (id in ids) {
    old <- ref[Comparison == id]
    v <- observed[[id]]
    stopifnot(
      nrow(old) == 15L,
      setequal(old$Metric, colnames(v)),
      all(abs(v[1, old$Metric] - old$Gain) < 1e-7 * pmax(1, abs(old$Gain)))
    )
  }

  cat("\nOriginal Section 16.27 reconciliation: PASSED\n")
  cat("\nObserved GAS39 minus GAS81 improvement differentials:\n\n")

  print(round(observed[[gap]], 6))

################################################################################
# 28.9 Moving-Block Bootstrap with 49,999 Draws
################################################################################

  run_block <- function(L) {
    message("16.28 | Block length ", L, " | ", B, " replications")
    set.seed(2027L + 16000L + L)
    k <- ceiling(n / L)

    # Use common block starts for all strategies. Truncate the final
    # block to keep the total length at 310 days.
    starts <- matrix(sample.int(n - L + 1L, k * B, replace = TRUE), nrow = k)
    widths <- pmin(L, n - (seq_len(k) - 1L) * L)
    total <- function(x) {
      cs <- rbind(0, apply(x, 2, cumsum))
      ans <- matrix(
        0,
        B,
        ncol(x),
        dimnames = list(NULL, colnames(x))
      )
      for (j in seq_len(k)) {
        i <- starts[j, ]
        ans <- ans + (cs[i + widths[j], , drop = FALSE] - cs[i, , drop = FALSE])
      }
      ans
    }
    boot <- evaluate(total)

    # Recompute each pooled gain and centre its bootstrap draws at
    # their simulated mean before calculating two-sided p-values.
    rbindlist(
      lapply(names(observed), function(id) {
        rbindlist(
          lapply(
            colnames(observed[[id]]),
            function(m) {
              est <- observed[[id]][1, m]
              x <- boot[[id]][, m]
              stopifnot(all(is.finite(x)))
              y <- x - mean(x)
              ci <- est - quantile(y, c(0.975, 0.025), type = 8, names = FALSE)
              hits <- sum(abs(y) >= abs(est))
              p <- (hits + 1) / (B + 1)
              if (sd(y) == 0 && est != 0) {
                p <- NA_real_
              }
              data.table(
                Comparison = id,
                Metric = m,
                BlockDays = L,
                Draws = B,
                Gain = est,
                Lower95 = ci[1],
                Upper95 = ci[2],
                BootstrapSE = sd(x),
                Exceedances = hits,
                BootstrapP = p,
                ApproxMCSE = sqrt(p * (1 - p) / B)
              )
            }
          )
        )
      })
    )
  }

################################################################################
# 28.10 Results for the Three Block Lengths
################################################################################

  ans <- rbindlist(lapply(c(7L, 14L, 28L), run_block))

  stopifnot(nrow(ans) == 405L)
  cat("\nExtended bootstrap estimation: COMPLETED\n")
  cat("\nTotal inference results:", nrow(ans), "\n")

################################################################################
# 28.11 Holm Adjustments by Outcome and Test Family
################################################################################

  # Within each block length, adjust over eight comparisons per outcome,
  # all 120 comparisons, the 15 differences between groups and all 135 tests.
  ans[
    Comparison != gap,
    Holm8 := p.adjust(BootstrapP, method = "holm"),
    by = .(BlockDays, Metric)
  ]

  ans[
    Comparison != gap,
    Holm120 := p.adjust(BootstrapP, method = "holm"),
    by = BlockDays
  ]

  ans[
    Comparison == gap,
    HolmGap15 := p.adjust(BootstrapP, method = "holm"),
    by = BlockDays
  ]

  ans[, Holm135 := p.adjust(BootstrapP, method = "holm"), by = BlockDays]

################################################################################
# 28.12 Results by Block Length, Outcome and Selection Group
################################################################################

  setorder(ans, Comparison, Metric, BlockDays)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  fwrite(ans, file.path(out, "Sensitivity.csv"))

  fwrite(ans[BlockDays == 7L], file.path(out, "Primary.csv"))

  fwrite(ans[Comparison == gap], file.path(out, "GAS39_vs_GAS81.csv"))

################################################################################
# 28.13 Primary CRPS Results
################################################################################

  cat("\n============================================================\n")
  cat("\nCRPS | 49,999 BOOTSTRAP REPLICATIONS\n\n")

  print(
    ans[
      Metric == "CRPS" & BlockDays == 7L,
      .(
        Comparison,
        Gain,
        Lower95,
        Upper95,
        BootstrapP,
        Holm8,
        Holm120,
        HolmGap15,
        Holm135
      )
    ]
  )

################################################################################
# 28.14 Differences in CRPS and Hedging Gains between Selection Groups
################################################################################

  cat("\n============================================================\n")
  cat("\nDIRECT GAS39 VERSUS GAS81 IMPROVEMENT TEST\n\n")

  print(
    ans[
      Comparison == gap & Metric %in% c("CRPS", "HEpp", "HedgeMSE"),
      .(Metric, BlockDays, Gain, Lower95, Upper95, BootstrapP, HolmGap15, Holm135)
    ]
  )

################################################################################
# 28.15 Output Location
################################################################################

  cat("\n============================================================\n")
  message("16.28 complete | ", normalizePath(out))
  invisible(ans)
}

################################################################################
# 28.16 Run the Extended GAS Bootstrap
################################################################################

gas_1628 <- run_1628()


################################################################################
# 29. OUT-OF-SAMPLE COPULA LOG SCORES
################################################################################

################################################################################
# 29.1 Weekly Forecasts and Source Files
################################################################################

run_1629 <- function(root = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())) {
  library(data.table)
  id <- "10_DependenceForecasting_Weekly365"
  ext <- "04_Results/16_StatisticalInference_Weekly365_v2/GAS_Extension"
  cp <- file.path("06_Checkpoints", id, "DependenceForecastingCheckpoint.rds")

  if (!file.exists(file.path(root, cp))) root <- getwd()
  paths <- file.path(
    root,
    c(
      cp,
      paste0("07_Logs/", id, "_Completed.csv"),
      "06_Checkpoints/15_Hedging_Weekly365/HedgingInferenceInputs.rds",
      file.path(ext, "Membership.csv")
    )
  )

  if (!all(file.exists(paths))) {
    stop("Missing inputs\n", paste(paths[!file.exists(paths)], collapse = "\n"))
  }

################################################################################
# 29.2 Model Selections and Pair-Hour Membership
################################################################################

  message("16.29 | Checking Script 10 and loading weekly forecasts")
  log10 <- fread(paths[2])
  stopifnot(
    nrow(log10) == 1L,
    isTRUE(log10$Completed),
    unname(tools::md5sum(paths[1])) == log10$CheckpointMD5
  )
  fam <- as.data.table(readRDS(paths[3])$WeeklySameFamilyMap)
  mem <- fread(paths[4])
  stopifnot(
    nrow(mem) == 120L,
    !anyDuplicated(mem$PairID),
    nrow(fam) == 30L,
    !anyDuplicated(fam$PairID),
    setequal(fam$PairID, mem$PairID[as.logical(mem$SameFamily30)])
  )

  gc()
  d <- readRDS(paths[1])
  stopifnot(
    isTRUE(d$DependenceForecastingCompleted),
    isTRUE(d$NumericalValidationCompleted),
    isTRUE(d$TemporalValidationCompleted),
    isTRUE(d$SimulationInputs$UsesPreUpdateCopulaParameters),
    d$SimulationInputs$MarginalWindowDays == 365,
    d$SimulationInputs$MarginalRefitDays == 7
  )
  routes <- c("StaticBIC", "GASOnlyBIC", "FinalBIC", "FinalAIC")
  map <- as.data.table(d$RouteMap)[
    Framework == "BIC" & Scheme == "Adaptive" & Dimension == 2L & Route %in% routes
  ]

  grid <- as.data.table(d$ModelGrid)[
    Framework == "BIC" & Scheme == "Adaptive" & Dimension == 2L,
    .(ForecastID, ModelID, PairID, FamilyCode, Type)
  ]
  matched <- grid[Type == "Static" & ModelID %in% fam$ModelID]
  stopifnot(
    nrow(matched) == 30L,
    !anyDuplicated(grid$ForecastID),
    all(matched$ModelID == fam$ModelID[match(matched$PairID, fam$PairID)])
  )
  ids <- unique(c(as.character(map$ForecastID), as.character(matched$ForecastID)))
  f <- d$Forecasts
  setDT(f)

  x <- f[
    ForecastID %in% ids & BacktestEligible == 1,
    .(ForecastID, Date = as.Date(Date), Valid, CopulaLogDensity, JointLogDensity)
  ]

  rm(d, f)
  gc()
  x <- merge(x, grid, by = "ForecastID", all.x = TRUE)
  setorder(x, PairID, Date)
  stopifnot(
    !anyNA(x),
    all(x$Valid),
    all(is.finite(x$CopulaLogDensity)),
    all(is.finite(x$JointLogDensity)),
    setequal(ids, x$ForecastID)
  )

################################################################################
# 29.3 Common Eligible Observations
################################################################################

  panels <- lapply(
    routes,
    function(r) {
      z <- x[ForecastID %in% map[Route == r, ForecastID]]
      stopifnot(
        nrow(z) == 37190L,
        uniqueN(z$PairID) == 120L,
        uniqueN(z$ForecastID) == 120L,
        !anyDuplicated(z, by = c("PairID", "Date"))
      )
      z
    }
  )

  s <- panels[[1]]
  g <- panels[[2]]
  b <- panels[[3]]
  a <- panels[[4]]
  use <- b$Type == "GAS"
  ix <- g$PairID %in% fam$PairID
  h <- x[ForecastID %in% matched$ForecastID]

  aligned <- function(u, v) {
    stopifnot(
      nrow(u) == nrow(v),
      all(u$PairID == v$PairID),
      all(u$Date == v$Date),
      max(
        abs(
          (u$JointLogDensity - u$CopulaLogDensity) -
            (v$JointLogDensity - v$CopulaLogDensity)
        )
      ) < 1e-7
    )
  }

  for (z in panels) {
    aligned(s, z)
  }
  aligned(h, g[ix])

  stopifnot(
    all(s$Type == "Static"),
    all(g$Type == "GAS"),
    all(use[ix]),
    all(h$FamilyCode == g$FamilyCode[ix]),
    uniqueN(b$PairID[use]) == 39L,
    uniqueN(b$PairID[!use]) == 81L,
    uniqueN(a$PairID[a$Type == "GAS"]) == 106L,
    all(b$ModelID == mem$ModelID[match(b$PairID, mem$PairID)]),
    all(b$ForecastID[use] == g$ForecastID[use]),
    all(b$ForecastID[!use] == s$ForecastID[!use])
  )

################################################################################
# 29.4 Daily Differences in Copula Log Scores
################################################################################

  # Subtract the baseline log density from the alternative log density.
  # The log density of the independence copula is zero.
  day <- function(alt, base = NULL) {
    z <- data.table(
      Date = alt$Date,
      A = alt$CopulaLogDensity,
      B = if (is.null(base)) 0 else base$CopulaLogDensity
    )
    z[, .(N = .N, AltSum = sum(A), BaseSum = sum(B)), by = Date][order(Date)]
  }

  cs <- list(
    GAS120_vs_Static = day(g, s),
    GAS39_vs_Static = day(g[use], s[use]),
    GAS81_vs_Static = day(g[!use], s[!use]),
    GAS30_vs_SameFamily = day(g[ix], h),
    FinalAIC_vs_FinalBIC = day(a, b),
    GASOnlyBIC_vs_FinalAIC = day(g, a),
    FinalBIC_vs_Static = day(b, s),
    FinalAIC_vs_Static = day(a, s),
    Static_vs_Independence = day(s),
    GAS120_vs_Independence = day(g),
    FinalBIC_vs_Independence = day(b)
  )

  n <- 310L

  for (z in cs) {
    stopifnot(nrow(z) == n, all(z$Date == as.Date("2026-01-01") + 0:309))
  }
  daily <- rbindlist(cs, idcol = "Comparison")
  N <- sapply(cs, function(z) z$N)
  D <- sapply(cs, function(z) z$AltSum - z$BaseSum)

  stopifnot(all(N[, 1] == N[, 2] + N[, 3]), max(abs(D[, 1] - D[, 2] - D[, 3])) < 1e-7)
  gap <- "Gain39_minus_Gain81"
  labels <- c(names(cs), gap)

  # Weight each eligible observation equally. Use the daily counts
  # when calculating the influence series for the pooled gains.
  gain <- colSums(D) / colSums(N)
  influence <- D - sweep(N, 2, gain, "*")
  influence <- sweep(influence, 2, colMeans(N), "/")
  influence <- cbind(influence, influence[, 2] - influence[, 3])
  gain <- unname(c(gain, gain[2] - gain[3]))

################################################################################
# 29.5 Moving-Block Bootstrap and Newey-West Standard Errors
################################################################################

  B <- 49999L
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()

  on.exit({
    do.call(RNGkind, as.list(kind))
    if (is.null(old)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old, envir = .GlobalEnv)
    }
  }, add = TRUE)

  sums <- rbind(0, apply(cbind(D, N), 2, cumsum))

  # Use identical blocks for every comparison, including the direct
  # difference in gains between the two selection groups.
  test <- function(L) {
    message("16.29 | Block length ", L, " days | ", B, " replications")
    set.seed(18027L + L, kind = "Mersenne-Twister", sample.kind = "Rejection")
    k <- ceiling(n / L)
    starts <- matrix(sample.int(n - L + 1L, k * B, replace = TRUE), nrow = k)
    total <- matrix(0, B, ncol(sums))

    for (j in seq_len(k)) {
      i <- starts[j, ]
      w <- min(L, n - (j - 1L) * L)
      total <- total + (sums[i + w, , drop = FALSE] - sums[i, , drop = FALSE])
    }

    p <- seq_along(cs)
    draws <- total[, p] / total[, p + length(p)]

    draws <- cbind(draws, draws[, 2] - draws[, 3])
    stopifnot(all(is.finite(draws)))
    rbindlist(
      lapply(
        seq_along(labels),
        function(j) {
          y <- draws[, j] - mean(draws[, j])
          est <- gain[j]
          ci <- est - quantile(y, c(.975, .025), type = 8, names = FALSE)
          u <- influence[, j]
          v <- sum(u * u)
          for (lag in seq_len(L)) {
            v <- v + 2 * (1 - lag / (L + 1)) * sum(u[(lag + 1):n] * u[1:(n - lag)])
          }
          se <- sqrt(max(0, v)) / n
          stopifnot(se > 0, sd(y) > 0)
          data.table(
            Comparison = labels[j],
            BlockDays = L,
            Draws = B,
            Observations = c(colSums(N), NA_real_)[j],
            Gain = est,
            Lower95 = ci[1],
            Upper95 = ci[2],
            BootstrapSE = sd(y),
            BootstrapP = (1 + sum(abs(y) >= abs(est))) / (B + 1),
            HACSE = se,
            HACP = 2 * pnorm(-abs(est / se))
          )
        }
      )
    )
  }

################################################################################
# 29.6 Adjustments for Eight and Twelve Comparisons
################################################################################

  # Eleven model comparisons and one difference between groups form
  # the twelve tests at each block length.
  ans <- rbindlist(lapply(c(7L, 14L, 28L), test))

  ans[,
    `:=`(Holm12 = p.adjust(BootstrapP, "holm"), HACHolm12 = p.adjust(HACP, "holm")),
    by = BlockDays
  ]

  ans[
    Comparison %in% names(cs)[1:8],
    Holm8 := p.adjust(BootstrapP, "holm"),
    by = BlockDays
  ]
  primary <- ans[BlockDays == 7L]

  stopifnot(
    nrow(ans) == 36L,
    nrow(primary) == 12L,
    !anyDuplicated(ans, by = c("Comparison", "BlockDays"))
  )

################################################################################
# 29.7 Tables and Saved Results for Script 18
################################################################################

  out <- file.path(root, ext, "CopulaLogScore")

  # On a repeat run, keep the first CopulaLogScore folder intact.
  # The new results go to a separate folder with a unique suffix.
  if (dir.exists(out)) {
    out <- tempfile("CopulaLogScore_", tmpdir = dirname(out))
  }
  stopifnot(dir.create(out, recursive = TRUE))
  fwrite(primary, file.path(out, "Primary.csv"))
  fwrite(ans, file.path(out, "Sensitivity.csv"))
  fwrite(daily, file.path(out, "Daily.csv"))

  result <- list(
    Primary = primary,
    Sensitivity = ans,
    Daily = daily,
    Checkpoint10MD5 = log10$CheckpointMD5,
    Output = out
  )
  saveRDS(result, file.path(out, "CopulaLogScore.rds"))

################################################################################
# 29.8 Seven-Day Results and Sensitivity to Block Length
################################################################################

  print(
    primary[, .(Comparison, Gain, Lower95, Upper95, BootstrapP, Holm8, Holm12, HACP)]
  )

  print(
    ans[Comparison == gap, .(BlockDays, Gain, Lower95, Upper95, BootstrapP, Holm12)]
  )

  message("16.29 complete | ", normalizePath(out, winslash = "/"))
  invisible(result)
}

################################################################################
# 29.9 Run the Copula Log-Score Comparisons
################################################################################

gas_1629 <- run_1629()
