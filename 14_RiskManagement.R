################################################################################
# 14 RISK MANAGEMENT
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Evaluate one-day-ahead Value-at-Risk (VaR) and Expected Shortfall (ES)
# forecasts for both directions of each area-price spread. Test coverage
# and calibration, compare forecast losses and prepare daily loss
# differences for the statistical tests in Script 16.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Spread definition:
# Subtract the Germany-Luxembourg (DE) price from the local price in
# DK1, DK2, BE, NL or FR for the same delivery hour. Use the spread
# as the loss for exposure to a local premium and its negative for
# exposure to a German premium. Both losses are in EUR/MWh.
#
# Risk forecasts:
# Use 95% confidence for the main comparison and 90% and 99% for
# sensitivity checks. Retain the original VaR forecasts. Calculate ES
# analytically for the fixed and weekly direct Student-t and skewed
# Student-t forecasts. Keep the simulated and empirical ES forecasts.
#
# Evaluation:
# Compare eight benchmarks across 120 hourly spread series. Excluding
# the two daylight-saving adjustments per pair leaves 37,190 eligible
# observations per benchmark over 310 delivery dates.
# Use quantile loss for VaR and the Fissler-Ziegel score for VaR and ES
# jointly. Test whether the frequency and size of losses beyond VaR
# agree with the forecasts.
#
# Dependence comparisons:
# Compare independence, static copulas and GAS copulas using the same
# marginal forecasts. Joint BIC selects GAS in 39 of the 120 series.
# In 30 of these, Script 12 identifies a static model with the same
# copula family and rotation for a separate comparison.
#
# Reproducibility:
# Run the file after Scripts 09-13, including Section 40 of Script 12.
# The script requires data.table, ggplot2 and rugarch. It uses saved
# forecasts throughout. A repeat run verifies both output files and
# the source checksums before returning the saved summary.
#
# Inputs:
# Weekly365 checkpoints for Scripts 09-13 in 06_Checkpoints/
# 04_Results/12_PredictiveSimulation_Weekly365/Supplementary/
# Corresponding completion records in 07_Logs/
#
# Outputs:
# 04_Results/14_RiskManagement_Weekly365_v2/Tables/
# 04_Results/14_RiskManagement_Weekly365_v2/Figures/
# 04_Results/14_RiskManagement_Weekly365_v2/14_Weekly365_Review.txt
# 06_Checkpoints/14_RiskManagement_Weekly365_v2/
#   RiskManagementCheckpoint.rds
#   RiskInferenceInputs.rds
# 07_Logs/14_RiskManagement_Weekly365_v2_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# Start in the project folder or set THESIS_PROJECT_ROOT to its absolute path.
# The original console messages refer to this setup as Section 14.1.
run_risk_management_weekly <- function(
    PROJECT_DIR = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
) {
  if (!dir.exists(PROJECT_DIR) && dir.exists("06_Checkpoints")) {
    PROJECT_DIR <- getwd()
  }

  if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints"))) {
    stop("Check PROJECT_DIR in Section 14.1. Cannot find 06_Checkpoints.")
  }

  previous_directory <- setwd(PROJECT_DIR)
  on.exit(setwd(previous_directory), add = TRUE)

  script_started <- Sys.time()

  cat("\nSCRIPT 14 | RISK MANAGEMENT | WEEKLY365 V2\n")
  cat("Project folder: ", getwd(), "\n", sep = "")

################################################################################
# 1.2 Packages and Threads
################################################################################

  packages <- c("data.table", "ggplot2", "rugarch")
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing_packages)) {
    stop("Required R packages missing: ", paste(missing_packages, collapse = ", "))
  }

  library(data.table)
  library(ggplot2)

  previous_threads <- data.table::getDTthreads()
  data.table::setDTthreads(2L)
  on.exit(data.table::setDTthreads(previous_threads), add = TRUE)

################################################################################
# 1.3 Evaluation Settings
################################################################################

  # The fixed BIC margins and FinalBIC copulas define the reference forecast.
  # Adaptive denotes weekly re-estimation on a rolling 365-day window.
  settings <- list(
    Script = "14_RiskManagement_Weekly365",
    Version = "14_RiskManagement_Weekly365_V2",
    RefitFrequency = "Weekly",
    EstimationWindow = "Rolling",
    WindowDays = 365L,
    RefitDays = 7L,
    ForecastHorizon = 1L,
    Tolerance = 1e-8,
    AbsoluteTolerance = 1e-6,
    RelativeTolerance = 1e-6,
    ImprovementTolerance = 1e-10,
    TailProbabilities = c(0.10, 0.05, 0.01),
    PrimaryTailProbability = 0.05,
    SignificanceLevel = 0.05,
    DQLags = 4L,
    HACLag = 7L,
    MinimumExpectedViolationsDQ = 5,
    MinimumExpectedViolationsAsymptotic = 5,
    FZScale = 100,
    AlternativeFZScales = c(25, 250),
    PrimaryFramework = "BIC",
    PrimaryScheme = "Fixed",
    PrimaryRoute = "FinalBIC",
    RecoveryPairID = "BE_DE_PH17",
    ExpectedObservations = 37200L,
    ExpectedEligibleObservations = 37190L,
    AdditionalEstimations = 0L,
    AdditionalSimulations = 0L
  )

################################################################################
# 1.4 Bidding Zones and Sample Dates
################################################################################

  zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
  reference_zone <- "DE"
  local_zones <- setdiff(zones, reference_zone)

  forecast_dates <- seq.Date(
    as.Date("2026-01-01"),
    as.Date("2026-11-06"),
    by = "day"
  )

  estimation_dates <- seq.Date(
    as.Date("2024-01-01"),
    as.Date("2025-12-31"),
    by = "day"
  )
  n_test <- length(forecast_dates)

  stopifnot(n_test == 310L, length(estimation_dates) == 731L)

################################################################################
# 1.5 Weekly Refit Schedule
################################################################################

  # The first window covers 2025. The first 44 blocks have seven delivery
  # dates each and the final block has two. GAS states continue across refits.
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

  validate_weekly_input <- function(simulation) {
    cfg <- simulation$Settings
    audit <- as.data.frame(simulation$WeeklyInputAudit)
    stopifnot(
      identical(cfg$RefitFrequency, settings$RefitFrequency),
      identical(cfg$EstimationWindow, settings$EstimationWindow),
      isTRUE(cfg$WindowDays == settings$WindowDays),
      isTRUE(cfg$RefitDays == settings$RefitDays),
      isTRUE(cfg$ForecastHorizon == settings$ForecastHorizon),
      isTRUE(cfg$Simulations == 10000L),
      identical(cfg$PrimaryMarginalFramework, settings$PrimaryFramework),
      identical(cfg$PrimaryMarginalScheme, settings$PrimaryScheme),
      identical(cfg$PrimaryDependenceRoute, settings$PrimaryRoute),
      identical(simulation$GASStatesResetAtWeeklyRefit, FALSE),
      isTRUE(simulation$PreUpdateDependenceParametersUsed),
      isTRUE(simulation$OriginalMarginalSpecificationsRetained),
      isTRUE(simulation$OriginalCopulaSpecificationsRetained),
      identical(simulation$WeeklySchedule, weekly_schedule),
      identical(as.Date(simulation$EstimationDates), estimation_dates),
      nrow(weekly_schedule) == 45L,
      all(weekly_schedule$ForecastObservations == c(rep(7L, 44L), 2L)),
      nrow(audit) == 2L,
      all(c(
        "Script", "AdaptiveRoutes", "ScheduledRefits", "SuccessfulRefits",
        "FallbackBlocks", "FallbackForecasts", "MaximumAgeDays", "Valid"
      ) %in% names(audit)),
      all(as.integer(as.character(audit$Script)) == c(9L, 11L)),
      all(audit$Valid),
      all(audit$AdaptiveRoutes == c(288L, 240L)),
      all(audit$ScheduledRefits == nrow(weekly_schedule) * audit$AdaptiveRoutes),
      all(audit$ScheduledRefits == audit$SuccessfulRefits + audit$FallbackBlocks),
      all(audit$FallbackForecasts >= 0),
      all(audit$FallbackForecasts <= settings$RefitDays * audit$FallbackBlocks)
    )
    audit
  }

  validate_calendar <- function(cp, label) {
    cfg <- cp$Settings
    if (!identical(cfg$RefitFrequency, settings$RefitFrequency) ||
        !identical(cfg$EstimationWindow, settings$EstimationWindow) ||
        !isTRUE(cfg$WindowDays == settings$WindowDays) ||
        !isTRUE(cfg$RefitDays == settings$RefitDays) ||
        !isTRUE(cfg$ForecastHorizon == settings$ForecastHorizon) ||
        !identical(as.data.frame(cp$WeeklySchedule), weekly_schedule)) {
      stop(label, " has a different weekly schedule or estimation window.")
    }
    invisible(TRUE)
  }

################################################################################
# 1.6 Output Folders and Files
################################################################################

  # Scripts 15-18 use the Weekly365 v2 output names.
  out <- "04_Results/14_RiskManagement_Weekly365_v2"
  tab <- file.path(out, "Tables")
  fig <- file.path(out, "Figures")
  cpdir <- "06_Checkpoints/14_RiskManagement_Weekly365_v2"

  checkpoint_path <- file.path(cpdir, "RiskManagementCheckpoint.rds")
  completion <- "07_Logs/14_RiskManagement_Weekly365_v2_Completed.csv"

  for (d in c(out, tab, fig, cpdir, dirname(completion))) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    stopifnot(dir.exists(d))
  }


################################################################################
# 2. HELPER FUNCTIONS
################################################################################

################################################################################
# 2.1 Checksums, Console Output and File Storage
################################################################################

  md5 <- function(path) {
    stopifnot(all(file.exists(path)))
    result <- unname(tools::md5sum(path))
    stopifnot(!anyNA(result))
    result
  }

  announce <- function(x) {
    cat("\n", x, "\n", sep = "")
    flush.console()
  }

  write_table <- function(x, nm) {
    data.table::fwrite(x, file.path(tab, paste0(nm, ".csv")))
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
# 2.2 Ratios and Summary Statistics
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

  safe_max <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) {
      return(NA_real_)
    }
    max(x)
  }

################################################################################
# 2.3 Delivery Hours and Numerical Checks
################################################################################

  normalize_ph <- function(x) {
    as.integer(sub("^PH", "", as.character(x)))
  }

  assert_numeric_equal <- function(x, y, label) {
    stopifnot(
      length(x) == length(y),
      all(is.finite(x)),
      all(is.finite(y))
    )
    tolerance <-
      settings$AbsoluteTolerance + settings$RelativeTolerance * pmax(abs(x), abs(y))
    if (any(abs(x - y) > tolerance)) {
      stop(label, " failed. Maximum absolute error: ", max(abs(x - y)))
    }
    invisible(TRUE)
  }

  count_improvements <- function(x) {
    sum(x > settings$ImprovementTolerance, na.rm = TRUE)
  }

  tail_label <- function(p) {
    sprintf("%02d", round(100 * p))
  }


################################################################################
# 3. INPUT FILES AND CHECKPOINTS
################################################################################

################################################################################
# 3.1 Source Files and Completion Records
################################################################################

  source_paths <- c(
    MarginalForecasting =
      "06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds",
    DependenceForecasting =
      "06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingCheckpoint.rds",
    DirectSpreadForecasting =
      "06_Checkpoints/11_DirectSpreadForecasting_Weekly365/DirectSpreadForecastingCheckpoint.rds",
    PredictiveSimulation =
      "06_Checkpoints/12_PredictiveSimulation_Weekly365/PredictiveSimulationCheckpoint.rds",
    ForecastEvaluation =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastEvaluationCheckpoint.rds",
    ForecastInferenceInputs =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastInferenceInputs.rds",
    SupplementarySimulation =
      paste0(
        "04_Results/12_PredictiveSimulation_Weekly365/Supplementary/",
        "SupplementaryPredictiveSimulationResults.rds"
      )
  )

  source_logs <- c(
    MarginalForecasting = "07_Logs/09_MarginalForecasting_Weekly365_Completed.csv",
    DependenceForecasting =
      "07_Logs/10_DependenceForecasting_Weekly365_Completed.csv",
    DirectSpreadForecasting =
      "07_Logs/11_DirectSpreadForecasting_Weekly365_Completed.csv",
    PredictiveSimulation = "07_Logs/12_PredictiveSimulation_Weekly365_Completed.csv",
    ForecastEvaluation = "07_Logs/13_ForecastEvaluation_Weekly365_Completed.csv",
    SupplementarySimulation =
      "07_Logs/12_PredictiveSimulation_Weekly365_Supplementary_Completed.csv"
  )

  required_files <- c(source_paths, source_logs)

  if (any(!file.exists(required_files))) {
    stop(
      "Missing Weekly365 inputs. Check the project directory and completed runs.\n",
      paste(required_files[!file.exists(required_files)], collapse = "\n")
    )
  }

  source_hashes <- setNames(md5(source_paths), names(source_paths))

  source_log_hashes <- setNames(md5(source_logs), names(source_logs))

################################################################################
# 3.2 Verification of a Previous Run
################################################################################

  inference_path <- file.path(cpdir, "RiskInferenceInputs.rds")
  review_path <- file.path(out, "14_Weekly365_Review.txt")

  pending_log <- paste0(completion, ".pending")

  verified_run <- function(log_path) {
    if (!all(file.exists(c(log_path, checkpoint_path, inference_path)))) {
      return(FALSE)
    }
    record <- read.csv(log_path, colClasses = "character")
    nrow(record) == 1L && identical(record$Script, settings$Script) &&
      identical(record$Version, settings$Version) &&
      identical(record$Completed, "TRUE") &&
      identical(record$CheckpointMD5, md5(checkpoint_path)) &&
      identical(record$RiskInferenceInputsMD5, md5(inference_path))
  }

  # Restore a pending completion record only if both saved files match it.
  if (file.exists(checkpoint_path) && !file.exists(completion)) {
    if (!verified_run(pending_log)) {
      stop("Unpaired Script 14 checkpoint. Existing files preserved in ", cpdir)
    }
    stopifnot(file.rename(pending_log, completion))
  }

  if (file.exists(completion)) {
    if (!verified_run(completion)) {
      stop("Script 14 log and output checksums disagree. Existing files preserved.")
    }
    previous <- readRDS(checkpoint_path)
    if (!identical(previous$SourceMD5, source_hashes) ||
        !identical(previous$SourceLogMD5, source_log_hashes)) {
      stop("Sources changed since Script 14 completed. Prior results preserved.")
    }
    if (!file.exists(review_path) && length(previous$ReviewLines)) {
      writeLines(previous$ReviewLines, review_path)
    }
    cat("\nScript 14 already completed. Both saved files verified.\n")
    cat("Review file: ", review_path, "\n", sep = "")
    return(invisible(previous$Summary))
  }

################################################################################
# 3.3 Source Checksums
################################################################################

  source_validation <- list()

  for (nm in names(source_logs)) {
    record <- read.csv(source_logs[[nm]], colClasses = "character")
    stopifnot(nrow(record) == 1L, identical(toupper(record$Completed), "TRUE"))
    field <- if (nm == "SupplementarySimulation") {
      "SupplementaryResultsMD5"
    } else {
      "CheckpointMD5"
    }
    stopifnot(
      field %in% names(record),
      identical(as.character(record[[field]]), source_hashes[[nm]])
    )
    if (nm == "ForecastEvaluation") {
      stopifnot(
        identical(record$InferenceInputsMD5, source_hashes[["ForecastInferenceInputs"]])
      )
    }
    if (nm == "SupplementarySimulation") {
      stopifnot(
        identical(record$PredictiveSimulationCheckpointMD5,
                  source_hashes[["PredictiveSimulation"]])
      )
    }
    source_validation[[nm]] <- data.table(
      Source = nm,
      MD5 = source_hashes[[nm]],
      CompletionVerified = TRUE,
      ChecksumVerified = TRUE
    )
  }

  source_validation <- rbindlist(source_validation)
  write_table(source_validation, "01_SourceCheckpointValidation")

  announce("Source completion records validated.")

################################################################################
# 3.4 Benchmark Forecasts from Script 13
################################################################################

  # Use the same eight benchmark forecasts and eligibility flags as Script 13.
  evaluation <- readRDS(source_paths[["ForecastEvaluation"]])

  stopifnot(
    isTRUE(evaluation$ForecastEvaluationCompleted),
    isTRUE(evaluation$NumericalValidationCompleted),
    isTRUE(evaluation$StatisticalInferenceInputsCompleted),
    identical(
      evaluation$PredictiveSimulationCheckpointMD5,
      source_hashes[["PredictiveSimulation"]]
    ),
    identical(
      evaluation$DirectSpreadForecastingCheckpointMD5,
      source_hashes[["DirectSpreadForecasting"]]
    ),
    identical(
      evaluation$InferenceInputsMD5,
      source_hashes[["ForecastInferenceInputs"]]
    )
  )

  benchmarks <- as.data.table(evaluation$BenchmarkForecasts)
  benchmark_metadata <- as.data.table(evaluation$BenchmarkDefinitions)
  forecast_evaluation_summary <- evaluation$Summary
  validate_calendar(evaluation, "Script 13")
  upstream <- setdiff(names(source_logs), "ForecastEvaluation")
  stopifnot(
    identical(evaluation$SourceMD5[upstream], source_hashes[upstream]),
    identical(evaluation$SourceLogMD5[upstream], source_log_hashes[upstream]),
    identical(evaluation$Settings$PrimaryScheme, settings$PrimaryScheme),
    identical(evaluation$Settings$PrimaryFramework, settings$PrimaryFramework),
    identical(evaluation$Settings$PrimaryRoute, settings$PrimaryRoute)
  )

  weekly_input_audit <- as.data.frame(evaluation$WeeklyInputAudit)
  fallback_exposure <- as.data.table(evaluation$FallbackExposure)
  fallback_exposure[, Date := as.Date(Date)]
  gas_selection <- as.data.table(evaluation$WeeklyGASSelectionAudit)
  distribution_reference <- as.data.table(evaluation$DistributionOverall)
  variance_reference <- as.data.table(evaluation$VarianceOverall)
  stopifnot(
    nrow(fallback_exposure) == settings$ExpectedEligibleObservations,
    !anyDuplicated(fallback_exposure, by = c("PairID", "Date")),
    nrow(gas_selection) == 39L,
    !anyDuplicated(gas_selection$PairID),
    all(gas_selection$Unchanged),
    nrow(distribution_reference) == 8L
  )

  rm(evaluation)
  invisible(gc())
  stopifnot(nrow(benchmarks) == 297600L, uniqueN(benchmarks$Benchmark) == 8L)

  announce("Script 13 benchmark forecasts recovered.")

################################################################################
# 3.5 Simulated Spread Forecasts from Script 12
################################################################################

  simulation <- readRDS(source_paths[["PredictiveSimulation"]])

  stopifnot(
    isTRUE(simulation$PredictiveSimulationCompleted),
    isTRUE(simulation$RiskForecastInputsCompleted),
    isTRUE(simulation$NumericalValidationCompleted),
    identical(
      simulation$DirectSpreadForecastingCheckpointMD5,
      source_hashes[["DirectSpreadForecasting"]]
    ),
    nrow(simulation$Forecasts) == 1249920L,
    nrow(simulation$RouteMap) == 4800L,
    nrow(simulation$ModelGrid) == 2880L
  )

  validate_calendar(simulation, "Script 12")
  stopifnot(
    isTRUE(all.equal(validate_weekly_input(simulation), weekly_input_audit,
                     check.attributes = FALSE))
  )
  write_table(weekly_schedule, "01a_WeeklyForecastSchedule")
  write_table(weekly_input_audit, "01b_WeeklyInputAudit")

  required_indirect_columns <- c(
    "ForecastID",
    "ModelID",
    "Week",
    "AnyMarginalFallback",
    "Framework",
    "Scheme",
    "Dimension",
    "Type",
    "FamilyCode",
    "Family",
    "PairID",
    "Pair",
    "PH",
    "Date",
    "RealizedSpread",
    "PredictiveMean",
    "Q01",
    "Q05",
    "Q10",
    "Q90",
    "Q95",
    "Q99",
    "ES01Lower",
    "ES05Lower",
    "ES10Lower",
    "ES90Upper",
    "ES95Upper",
    "ES99Upper",
    "PrimarySelected",
    "NumericallyRecovered",
    "BacktestEligible",
    "DSTAdjusted",
    "Valid"
  )

  forecast_source <- simulation$Forecasts
  setDT(forecast_source)
  stopifnot(all(required_indirect_columns %in% names(forecast_source)))
  indirect_forecasts <- forecast_source[, ..required_indirect_columns]

  route_map <- as.data.table(simulation$RouteMap)
  model_grid <- as.data.table(simulation$ModelGrid)
  direct_primary <- as.data.table(simulation$PrimaryDirectForecasts)
  recovered_ids <- as.character(simulation$NumericallyRecoveredForecastIDs)

  rm(simulation, forecast_source)
  invisible(gc())

  announce("Script 12 risk forecast inputs recovered.")

################################################################################
# 3.6 Direct Spread Parameters from Script 11
################################################################################

  direct <- readRDS(source_paths[["DirectSpreadForecasting"]])
  stopifnot(
    isTRUE(direct$DirectSpreadForecastingCompleted),
    isTRUE(direct$NumericalValidationCompleted),
    isTRUE(direct$DistributionInputsCompleted)
  )
  validate_calendar(direct, "Script 11")

  parametric_parameters <- as.data.table(direct$DistributionStore$Parametric)

  required_parameter_columns <- c(
    "ForecastID",
    "PairID",
    "Date",
    "Distribution",
    "Scheme",
    "Week",
    "AdaptiveFallback",
    "ParameterAgeDays",
    "PredictiveMean",
    "PredictiveSigma",
    "Shape",
    "Skew"
  )

  stopifnot(
    all(required_parameter_columns %in% names(parametric_parameters)),
    nrow(parametric_parameters) == 148800L
  )
  parametric_parameters <- parametric_parameters[, ..required_parameter_columns]
  direct_forecast_grid <- as.data.table(direct$ForecastGrid)

  rm(direct)
  invisible(gc())

  announce("Original direct distribution parameters recovered.")

################################################################################
# 3.7 Static Comparators from Script 12
################################################################################

  supplementary <- readRDS(source_paths[["SupplementarySimulation"]])

  stopifnot(
    isTRUE(supplementary$Settings$WindowDays == settings$WindowDays),
    isTRUE(supplementary$Settings$RefitDays == settings$RefitDays),
    isTRUE(supplementary$SupplementaryAnalysisCompleted),
    identical(
      supplementary$SourceMD5[["PredictiveSimulation"]],
      source_hashes[["PredictiveSimulation"]]
    )
  )
  same_family_audit <- as.data.table(supplementary$SameFamilyComparatorAudit)
  supplementary_summary <- supplementary$Summary

  rm(supplementary)
  invisible(gc())

  announce("Supplementary dependence comparators recovered.")


################################################################################
# 4. RISK FORECAST ALIGNMENT
################################################################################

################################################################################
# 4.1 Dates, Delivery Hours and Forecast Identifiers
################################################################################

  benchmarks[, Date := as.Date(Date)]
  benchmarks[, PH := normalize_ph(PH)]
  indirect_forecasts[, Date := as.Date(Date)]
  indirect_forecasts[, PH := normalize_ph(PH)]
  direct_primary[, Date := as.Date(Date)]
  direct_primary[, PH := normalize_ph(PH)]
  parametric_parameters[, Date := as.Date(Date)]

  stopifnot(
    all(c("Block", "Week", "PredictiveVariance", "SquaredError",
          "Q01", "Q05", "Q10", "Q90", "Q95", "Q99",
          "ES01Lower", "ES05Lower", "ES10Lower",
          "ES90Upper", "ES95Upper", "ES99Upper") %in% names(benchmarks)),
    all(benchmarks$Block == block_id[match(benchmarks$Date, forecast_dates)]),
    all(benchmarks$Week == weekly_schedule$Week[benchmarks$Block]),
    all(indirect_forecasts$Week ==
          weekly_schedule$Week[block_id[match(indirect_forecasts$Date, forecast_dates)]]),
    all(benchmarks$BacktestEligible == (benchmarks$DSTAdjusted == 0)),
    all(benchmarks[, .N, by = .(Benchmark, PairID)]$N == n_test)
  )

  stopifnot(
    !anyDuplicated(benchmarks[, .(Benchmark, PairID, Date)]),
    !anyDuplicated(parametric_parameters[, .(ForecastID, PairID, Date)]),
    !anyDuplicated(indirect_forecasts[, .(ForecastID, PairID, Date)]),
    all(indirect_forecasts$Valid)
  )

################################################################################
# 4.2 Common Eligible Sample
################################################################################

  # Exclude the two adjusted delivery hours per pair. Keep forecasts that
  # use earlier coefficients after an unsuccessful weekly refit.
  eligible <- benchmarks[BacktestEligible == 1]
  stopifnot(nrow(eligible) == 297520L, !any(eligible$DSTAdjusted == 1))

  alignment_audit <- eligible[,
    .(
      Models = .N,
      MaximumRealizedSpreadDifference = max(RealizedSpread) - min(RealizedSpread)
    ),
    by = .(PairID, Date)
  ]
  stopifnot(
    nrow(alignment_audit) == 37190L,
    all(alignment_audit$Models == 8L),
    all(alignment_audit$MaximumRealizedSpreadDifference <= settings$Tolerance)
  )
  write_table(alignment_audit, "02_RiskForecastAlignmentAudit")
  setkey(indirect_forecasts, ForecastID, PairID, Date)

  announce("Risk forecast alignment: PASSED")


################################################################################
# 5. ANALYTICAL EXPECTED SHORTFALL FOR DIRECT FORECASTS
################################################################################

################################################################################
# 5.1 Student-t Tail First Moment
################################################################################

  # Integrate t times the Student-t density from x to infinity. Dividing by
  # the tail probability gives the corresponding conditional mean.
  student_tail_moment <- function(x, nu) {
    stopifnot(
      all(nu > 1),
      all(is.finite(x)),
      all(is.finite(nu))
    )
    ((nu + x^2) / (nu - 1)) * dt(x, df = nu)
  }

################################################################################
# 5.2 Standardised Student-t Quantiles and Tail Means
################################################################################

  # Scale the ordinary Student-t variable to unit variance before applying
  # the forecast mean and standard deviation.
  student_quantile_es <- function(probability, mu, sigma, nu, upper = TRUE) {
    stopifnot(
      all(probability > 0),
      all(probability < 0.5),
      all(sigma > 0),
      all(nu > 2)
    )
    alpha <- if (upper) {
      1 - probability
    } else {
      probability
    }

    q_raw <- qt(alpha, df = nu)
    scale <- sqrt((nu - 2) / nu)
    q_standardized <- scale * q_raw
    moment <- student_tail_moment(q_raw, nu)
    es_standardized <- scale * moment / probability
    if (!upper) {
      es_standardized <- -es_standardized
    }
    list(Quantile = mu + sigma * q_standardized, ES = mu + sigma * es_standardized)
  }

################################################################################
# 5.3 Moments of the Fernandez-Steel Skewed Student-t Distribution
################################################################################

  # The skew parameter sets the scale on each side of zero. Compute the
  # mean and variance before standardising the distribution.
  fs_moments <- function(nu, xi) {
    stopifnot(
      all(is.finite(nu)),
      all(nu > 2),
      all(is.finite(xi)),
      all(xi > 0)
    )
    K <- 2 / (xi + 1 / xi)
    half_first_moment <- student_tail_moment(rep(0, length(nu)), nu)
    raw_mean <- K * (xi^2 - xi^(-2)) * half_first_moment
    raw_second_moment <- K * (xi^3 + xi^(-3)) * nu / (2 * (nu - 2))
    raw_variance <- raw_second_moment - raw_mean^2
    stopifnot(
      all(is.finite(raw_mean)),
      all(is.finite(raw_variance)),
      all(raw_variance > 0)
    )
    list(
      K = K,
      Mean = raw_mean,
      SD = sqrt(raw_variance),
      HalfFirstMoment = half_first_moment,
      NegativeProbability = 1 / (1 + xi^2)
    )
  }

################################################################################
# 5.4 Quantiles before Standardisation
################################################################################

  # The probability of a negative draw determines which side contains the
  # quantile. Only the symmetric case splits the mass equally at zero.
  fs_raw_quantile <- function(alpha, nu, xi, moments) {
    n <- length(nu)
    alpha <- rep_len(alpha, n)
    w <- moments$NegativeProbability
    result <- numeric(n)
    negative <- alpha <= w
    if (any(negative)) {
      p <- alpha[negative] / (2 * w[negative])
      result[negative] <- qt(p, df = nu[negative]) / xi[negative]
    }
    positive <- !negative
    if (any(positive)) {
      p <- 0.5 + (alpha[positive] - w[positive]) / (2 * (1 - w[positive]))
      result[positive] <- xi[positive] * qt(p, df = nu[positive])
    }
    stopifnot(all(is.finite(result)))
    result
  }

################################################################################
# 5.5 Skewed Student-t Tail Means
################################################################################

  # Integrate each tail on the original scale, then centre and rescale the
  # tail mean in the same way as the quantile.
  fs_quantile_es <- function(probability, mu, sigma, nu, xi, upper = TRUE) {
    stopifnot(
      length(nu) == length(xi),
      length(nu) == length(mu),
      length(nu) == length(sigma),
      all(sigma > 0),
      probability > 0,
      probability < 0.5
    )
    moments <- fs_moments(nu, xi)
    alpha <- if (upper) {
      1 - probability
    } else {
      probability
    }
    q_raw <- fs_raw_quantile(alpha, nu, xi, moments)
    lower_moment <- numeric(length(nu))
    upper_moment <- numeric(length(nu))

    negative <- q_raw < 0
    positive <- !negative
    if (any(negative)) {
      lower_moment[negative] <-
        -moments$K[negative] /
        xi[negative]^2 *
        student_tail_moment(q_raw[negative] * xi[negative], nu[negative])
    }
    if (any(positive)) {
      lower_moment[positive] <-
        -moments$K[positive] /
        xi[positive]^2 *
        moments$HalfFirstMoment[positive] +
        moments$K[positive] *
        xi[positive]^2 *
        (
          moments$HalfFirstMoment[positive] -
            student_tail_moment(q_raw[positive] / xi[positive], nu[positive])
        )
    }

    # Integrate the upper tail directly to avoid cancellation.
    if (any(positive)) {
      upper_moment[positive] <-
        moments$K[positive] *
        xi[positive]^2 *
        student_tail_moment(q_raw[positive] / xi[positive], nu[positive])
    }
    if (any(negative)) {
      upper_moment[negative] <- moments$Mean[negative] - lower_moment[negative]
    }

    tail_moment <- if (upper) {
      upper_moment
    } else {
      lower_moment
    }

    q_standardized <- (q_raw - moments$Mean) / moments$SD
    es_standardized <- (tail_moment / probability - moments$Mean) / moments$SD
    result <- list(
      Quantile = mu + sigma * q_standardized,
      ES = mu + sigma * es_standardized
    )
    stopifnot(all(is.finite(result$Quantile)), all(is.finite(result$ES)))
    result
  }

################################################################################
# 5.6 Parametric VaR and ES in Price Units
################################################################################

  exact_parametric_risk <- function(a, probability, upper = TRUE) {
    q <- rep(NA_real_, nrow(a))
    es <- rep(NA_real_, nrow(a))
    symmetric <- a$Distribution == "std"
    skewed <- a$Distribution == "sstd"
    stopifnot(all(symmetric | skewed))
    if (any(symmetric)) {
      result <- student_quantile_es(
        probability = probability,
        mu = a$PredictiveMean[symmetric],
        sigma = a$PredictiveSigma[symmetric],
        nu = a$Shape[symmetric],
        upper = upper
      )
      q[symmetric] <- result$Quantile
      es[symmetric] <- result$ES
    }
    if (any(skewed)) {
      result <- fs_quantile_es(
        probability = probability,
        mu = a$PredictiveMean[skewed],
        sigma = a$PredictiveSigma[skewed],
        nu = a$Shape[skewed],
        xi = a$Skew[skewed],
        upper = upper
      )
      q[skewed] <- result$Quantile
      es[skewed] <- result$ES
    }
    stopifnot(all(is.finite(q)), all(is.finite(es)))
    if (upper) {
      stopifnot(all(es >= q - settings$AbsoluteTolerance))
    } else {
      stopifnot(all(es <= q + settings$AbsoluteTolerance))
    }
    list(Quantile = q, ES = es)
  }

################################################################################
# 5.7 Test Distributions
################################################################################

  test_grid <- CJ(
    Shape = c(2.05, 2.20, 3.50, 8, 20),
    Skew = c(0.50, 0.80, 1, 1.30, 2)
  )
  test_grid[, Distribution := "sstd"]
  test_grid[, PredictiveMean := 15]
  test_grid[, PredictiveSigma := 20]

  test_grid <- rbindlist(
    list(
      test_grid,
      data.table(
        Shape = c(2.05, 3.50, 8, 20),
        Skew = 1,
        Distribution = "std",
        PredictiveMean = 15,
        PredictiveSigma = 20
      )
    ),
    use.names = TRUE
  )

################################################################################
# 5.8 Numerical Integration of the Tail Density
################################################################################

  # Integrate the fitted density independently of the analytical formulas.
  reference_density_es <- function(
      distribution,
      probability,
      mu,
      sigma,
      shape,
      skew,
      upper
  ) {
    alpha <- if (upper) {
      1 - probability
    } else {
      probability
    }
    q_standardized <- rugarch::qdist(
      distribution = distribution,
      p = alpha,
      mu = 0,
      sigma = 1,
      shape = shape,
      skew = skew
    )
    density_function <- function(z) {
      rugarch::ddist(
        distribution = distribution,
        y = z,
        mu = 0,
        sigma = 1,
        shape = shape,
        skew = skew
      )
    }
    lower_limit <- if (upper) {
      q_standardized
    } else {
      -Inf
    }
    upper_limit <- if (upper) {
      Inf
    } else {
      q_standardized
    }

    probability_integral <- integrate(
      density_function,
      lower = lower_limit,
      upper = upper_limit,
      subdivisions = 5000L,
      rel.tol = 1e-8,
      abs.tol = 1e-10,
      stop.on.error = TRUE
    )
    stopifnot(
      is.finite(probability_integral$value),
      abs(probability_integral$value - probability) <= 1e-7
    )

    moment_integral <- integrate(
      function(z) {
        z * density_function(z)
      },
      lower = lower_limit,
      upper = upper_limit,
      subdivisions = 5000L,
      rel.tol = 1e-8,
      abs.tol = 1e-9,
      stop.on.error = TRUE
    )
    stopifnot(is.finite(moment_integral$value), is.finite(moment_integral$abs.error))

    reference_es <- mu + sigma * moment_integral$value / probability
    list(
      Quantile = mu + sigma * q_standardized,
      ES = reference_es,
      IntegratedProbability = probability_integral$value,
      ProbabilityError = abs(probability_integral$value - probability),
      IntegrationErrorEstimate = sigma * moment_integral$abs.error / probability
    )
  }

################################################################################
# 5.9 Validation of Analytical Quantiles and ES
################################################################################

  # Check the quantiles against rugarch and the tail means against numerical
  # integration for both distributions and both loss directions.
  es_unit_audit <- list()
  counter <- 0L
  total_tests <- nrow(test_grid) * length(settings$TailProbabilities) * 2L

  for (i in seq_len(nrow(test_grid))) {
    a <- test_grid[i]
    for (p in settings$TailProbabilities) {
      for (upper in c(FALSE, TRUE)) {
        exact <- exact_parametric_risk(a, p, upper)
        reference <- reference_density_es(
          distribution = a$Distribution,
          probability = p,
          mu = a$PredictiveMean,
          sigma = a$PredictiveSigma,
          shape = a$Shape,
          skew = a$Skew,
          upper = upper
        )
        reference_q <- reference$Quantile
        reference_es <- reference$ES
        assert_numeric_equal(
          exact$Quantile,
          reference_q,
          "Analytical quantile validation"
        )
        es_error <- abs(exact$ES - reference_es)
        es_tolerance <- 1e-5 + 1e-5 * abs(reference_es)
        if (es_error > es_tolerance) {
          stop(
            sprintf(
              paste0(
                "Analytical ES validation failed | ",
                "Distribution: %s | ",
                "Shape: %.6f | ",
                "Skew: %.6f | ",
                "Tail probability: %.4f | ",
                "Upper tail: %s | ",
                "Analytical ES: %.10f | ",
                "Reference ES: %.10f | ",
                "Absolute error: %.10f"
              ),
              a$Distribution,
              a$Shape,
              a$Skew,
              p,
              upper,
              exact$ES,
              reference_es,
              es_error
            )
          )
        }
        counter <- counter + 1L
        es_unit_audit[[counter]] <- data.table(
          Distribution = a$Distribution,
          Shape = a$Shape,
          Skew = a$Skew,
          TailProbability = p,
          UpperTail = upper,
          AnalyticalVaR = exact$Quantile,
          ReferenceVaR = reference_q,
          AnalyticalES = exact$ES,
          IntegratedES = reference_es,
          QuantileError = abs(exact$Quantile - reference_q),
          ESError = es_error,
          IntegratedProbability = reference$IntegratedProbability,
          ProbabilityError = reference$ProbabilityError,
          IntegrationErrorEstimate = reference$IntegrationErrorEstimate,
          ESTolerance = es_tolerance,
          ValidationMethod = "DensityBasedTailMoment",
          Valid = TRUE
        )
        cat(
          sprintf(
            paste0(
              "[%03d/%03d] %s | ",
              "Shape %.2f | ",
              "Skew %.2f | ",
              "Tail %.0f%% | ",
              "%s | ",
              "ES error %.3e | PASSED\n"
            ),
            counter,
            total_tests,
            a$Distribution,
            a$Shape,
            a$Skew,
            100 * p,
            if (upper) "Upper" else "Lower",
            es_error
          )
        )
        flush.console()
      }
    }
  }

  es_unit_audit <- rbindlist(es_unit_audit)

  stopifnot(
    nrow(es_unit_audit) == 174L,
    all(es_unit_audit$Valid),
    all(is.finite(es_unit_audit$ESError)),
    all(es_unit_audit$ProbabilityError <= 1e-7),
    all(es_unit_audit$ESError <= es_unit_audit$ESTolerance)
  )

  write_table(es_unit_audit, "03_AnalyticalExpectedShortfallUnitValidation")

  cat("\n============================================================\n")
  cat("ANALYTICAL EXPECTED SHORTFALL VALIDATION\n")
  cat("============================================================\n")
  cat("\nAnalytical ES validation tests:", nrow(es_unit_audit), "\n")
  cat("Failed validation tests:", sum(!es_unit_audit$Valid), "\n")
  cat("Maximum quantile validation error:", max(es_unit_audit$QuantileError), "\n")
  cat("Maximum ES integration discrepancy:", max(es_unit_audit$ESError), "\n")
  cat(
    "Maximum integrated probability error:",
    max(es_unit_audit$ProbabilityError),
    "\n"
  )
  cat(
    "Maximum numerical integration error estimate:",
    max(es_unit_audit$IntegrationErrorEstimate),
    "\n"
  )

  announce("Exact Student-t and skewed Student-t ES: PASSED")

################################################################################
# 5.10 Alignment of Direct Forecasts and Parameters
################################################################################

  # Match the distribution parameters and forecasts by delivery date,
  # market pair, hour and estimation scheme.
  required_direct_columns <- c(
    "Benchmark",
    "PairID",
    "Date",
    "ForecastID",
    "PITRandomizer",
    "RandomizedPITRaw",
    "PITLower",
    "PITUpper"
  )
  stopifnot(all(required_direct_columns %in% names(direct_primary)))

  direct_parametric_keys <- direct_primary[
    Benchmark %in% c("DirectBICFixed", "DirectBICAdaptive"),
    .(Benchmark, ForecastID, PairID, Date)
  ]

  stopifnot(
    nrow(direct_parametric_keys) == 74400L,
    !anyDuplicated(direct_parametric_keys[, .(Benchmark, PairID, Date)])
  )

  direct_parameter_records <- merge(
    direct_parametric_keys,
    parametric_parameters,
    by = c("ForecastID", "PairID", "Date"),
    all.x = TRUE,
    sort = FALSE
  )

  stopifnot(
    nrow(direct_parameter_records) == 74400L,
    !anyNA(direct_parameter_records$Distribution),
    all(direct_parameter_records$Distribution %in% c("std", "sstd")),
    all(is.finite(direct_parameter_records$PredictiveSigma)),
    all(direct_parameter_records$PredictiveSigma > 0),
    all(direct_parameter_records$Shape > 2)
  )

  direct_reference <- benchmarks[
    Benchmark %in% c("DirectBICFixed", "DirectBICAdaptive")
  ]
  setkey(direct_parameter_records, Benchmark, PairID, Date)
  setkey(direct_reference, Benchmark, PairID, Date)

  stopifnot(
    all(direct_parameter_records$Benchmark == direct_reference$Benchmark),
    all(direct_parameter_records$PairID == direct_reference$PairID),
    all(direct_parameter_records$Date == direct_reference$Date)
  )

  assert_numeric_equal(
    direct_parameter_records$PredictiveMean,
    direct_reference$PredictiveMean,
    "Direct conditional mean alignment"
  )
  assert_numeric_equal(
    direct_parameter_records$PredictiveSigma^2,
    direct_reference$PredictiveVariance,
    "Direct conditional variance alignment"
  )

  announce("Primary direct distribution parameter alignment: PASSED")

################################################################################
# 5.11 Direct Forecast Variances and QLIKE Contributions
################################################################################

  # Small forecast variances can produce large QLIKE contributions. Retain
  # the original variances and identify the largest contributions.
  direct_names <- c("DirectBICFixed", "DirectBICAdaptive")
  variance_rows <- direct_reference[,
    .(
      Benchmark, PairID, Pair, PH, Date, Block, Week, BacktestEligible,
      RealizedSpread, PredictiveMean, PredictiveVariance, SquaredError
    )
  ]
  variance_rows[, `:=`(
    ForecastID = direct_parameter_records$ForecastID,
    Distribution = direct_parameter_records$Distribution,
    PredictiveSigma = direct_parameter_records$PredictiveSigma,
    Shape = direct_parameter_records$Shape,
    Skew = direct_parameter_records$Skew,
    AdaptiveFallback = direct_parameter_records$AdaptiveFallback,
    ParameterAgeDays = direct_parameter_records$ParameterAgeDays
  )]
  variance_rows <- variance_rows[BacktestEligible == 1]
  stopifnot(
    nrow(variance_rows) == 2L * settings$ExpectedEligibleObservations,
    all(is.finite(variance_rows$PredictiveVariance)),
    all(variance_rows$PredictiveVariance > 0)
  )
  variance_rows[, StandardizedError :=
    (RealizedSpread - PredictiveMean) / PredictiveSigma]
  variance_rows[, QLIKE := log(PredictiveVariance) + SquaredError / PredictiveVariance]
  stopifnot(all(is.finite(variance_rows$QLIKE)))
  setorder(variance_rows, Benchmark, -QLIKE, PairID, Date)
  variance_rows[, ContributionRank := seq_len(.N), by = Benchmark]

  variance_audit <- variance_rows[,
    .(
      Observations = .N,
      MinSigma = min(PredictiveSigma),
      MedianSigma = median(PredictiveSigma),
      SigmaBelow_0_001 = sum(PredictiveSigma < 0.001),
      SigmaBelow_0_01 = sum(PredictiveSigma < 0.01),
      SigmaBelow_0_1 = sum(PredictiveSigma < 0.1),
      SigmaBelow_1 = sum(PredictiveSigma < 1),
      MeanQLIKE = mean(QLIKE),
      MedianQLIKE = median(QLIKE),
      MaxQLIKE = max(QLIKE),
      Top1PctOfSum = 100 * safe_ratio(QLIKE[1L], sum(QLIKE)),
      Top10PctOfSum = 100 * safe_ratio(sum(head(QLIKE, 10L)), sum(QLIKE)),
      Top100PctOfSum = 100 * safe_ratio(sum(head(QLIKE, 100L)), sum(QLIKE))
    ),
    by = Benchmark
  ]

  variance_audit[, Script13MeanQLIKE :=
    variance_reference$MeanQLIKE[match(Benchmark, variance_reference$Benchmark)]]
  assert_numeric_equal(
    variance_audit$MeanQLIKE,
    variance_audit$Script13MeanQLIKE,
    "Script 13 mean QLIKE"
  )
  qlike_top <- variance_rows[ContributionRank <= 25L]
  stopifnot(nrow(qlike_top) == 50L)
  write_table(variance_audit, "02a_DirectVarianceAndQLIKE")
  write_table(qlike_top, "02b_Top25QLIKEByDirectBenchmark")

  rm(variance_rows)

  announce("Direct QLIKE reproduced. Section 14.7.1 links these rows to VaR and ES.")

################################################################################
# 5.12 Analytical ES by Tail and Confidence Level
################################################################################

  risk_specs <- data.table(
    TailProbability = c(0.01, 0.05, 0.10),
    LowerQuantile = c("Q01", "Q05", "Q10"),
    UpperQuantile = c("Q99", "Q95", "Q90"),
    LowerES = c("ES01Lower", "ES05Lower", "ES10Lower"),
    UpperES = c("ES99Upper", "ES95Upper", "ES90Upper")
  )

  direct_es_refinement <- direct_parameter_records[,
    .(
      Benchmark,
      ForecastID,
      PairID,
      Date,
      Distribution,
      Shape,
      Skew,
      PredictiveMean,
      PredictiveSigma
    )
  ]

  es_refinement_list <- list()
  counter <- 0L

  for (j in seq_len(nrow(risk_specs))) {
    p <- risk_specs$TailProbability[j]
    for (upper in c(FALSE, TRUE)) {
      quantile_column <- if (upper) {
        risk_specs$UpperQuantile[j]
      } else {
        risk_specs$LowerQuantile[j]
      }
      es_column <- if (upper) {
        risk_specs$UpperES[j]
      } else {
        risk_specs$LowerES[j]
      }
      exact <- exact_parametric_risk(direct_parameter_records, p, upper)
      original_q <- direct_reference[[quantile_column]]
      original_es <- direct_reference[[es_column]]

      # Check the analytical quantile against Script 11. Keep the saved VaR.
      assert_numeric_equal(
        exact$Quantile,
        original_q,
        paste("Original direct VaR reconstruction", p, upper)
      )
      exact_es_column <- paste0(es_column, "Exact")
      direct_es_refinement[, (exact_es_column) := exact$ES]
      counter <- counter + 1L
      es_refinement_list[[counter]] <- data.table(
        Benchmark = direct_parameter_records$Benchmark,
        ForecastID = direct_parameter_records$ForecastID,
        PairID = direct_parameter_records$PairID,
        Date = direct_parameter_records$Date,
        Distribution = direct_parameter_records$Distribution,
        Shape = direct_parameter_records$Shape,
        Skew = direct_parameter_records$Skew,
        TailProbability = p,
        UpperTail = upper,
        OriginalVaR = original_q,
        ReconstructedVaR = exact$Quantile,
        OriginalES = original_es,
        ExactES = exact$ES,
        VaRReconstructionError = abs(original_q - exact$Quantile),
        AbsoluteESAdjustment = abs(exact$ES - original_es),
        SignedESAdjustment = exact$ES - original_es,
        RelativeESAdjustment = abs(exact$ES - original_es) / pmax(1, abs(exact$ES))
      )
      cat("Exact direct ES completed:", p, "|", if (upper) "Upper" else "Lower", "\n")
    }
  }

  es_refinement_audit <- rbindlist(es_refinement_list)
  stopifnot(nrow(es_refinement_audit) == 74400L * 6L)

  es_refinement_summary <- es_refinement_audit[,
    .(
      Forecasts = .N,
      MeanOriginalES = mean(OriginalES),
      MeanExactES = mean(ExactES),
      MeanAbsoluteESAdjustment = mean(AbsoluteESAdjustment),
      MedianAbsoluteESAdjustment = median(AbsoluteESAdjustment),
      MaximumAbsoluteESAdjustment = max(AbsoluteESAdjustment),
      MeanRelativeESAdjustment = mean(RelativeESAdjustment),
      MaximumRelativeESAdjustment = max(RelativeESAdjustment),
      MaximumVaRReconstructionError = max(VaRReconstructionError)
    ),
    by = .(Benchmark, Distribution, TailProbability, UpperTail)
  ]

  write_table(es_refinement_summary, "04_DirectExpectedShortfallRefinementSummary")
  largest_es_adjustments <- copy(es_refinement_audit)
  setorder(largest_es_adjustments, -AbsoluteESAdjustment)
  write_table(
    head(largest_es_adjustments, 100L),
    "05_LargestDirectExpectedShortfallAdjustments"
  )

  rm(es_refinement_list, largest_es_adjustments)
  invisible(gc())

  announce("Analytical refinement of direct ES forecasts: COMPLETED")

################################################################################
# 5.13 Original and Analytical ES Forecasts
################################################################################

  # Keep the original ES alongside the analytical value for each direct
  # parametric model. The remaining benchmarks retain their saved ES.
  risk_benchmarks <- copy(benchmarks)
  es_columns <- c(
    "ES01Lower",
    "ES05Lower",
    "ES10Lower",
    "ES90Upper",
    "ES95Upper",
    "ES99Upper"
  )

  for (column in es_columns) {
    original_column <- paste0(column, "Original")
    risk_benchmarks[, (original_column) := get(column)]
    exact_column <- paste0(column, "Exact")
    updates <- direct_es_refinement[,
      c("Benchmark", "PairID", "Date", exact_column),
      with = FALSE
    ]
    setnames(updates, exact_column, "UpdatedES")
    risk_benchmarks[updates, on = .(Benchmark, PairID, Date), (column) := i.UpdatedES]
  }

  risk_benchmarks[,
    ESMethod := fcase(
      Benchmark %in% c("DirectBICFixed", "DirectBICAdaptive"),
      "ExactParametric",
      Benchmark == "HistoricalEmpirical",
      "ExactEmpirical",
      Benchmark == "MixedConvergence",
      "ExactWeightedMixed",
      default = "MonteCarlo10000"
    )
  ]

  stopifnot(
    all(is.finite(risk_benchmarks$ES99Upper)),
    all(is.finite(risk_benchmarks$ES01Lower))
  )

  announce("Original and refined ES forecasts retained separately.")


################################################################################
# 6. LOSS DIRECTIONS AND RISK SCORES
################################################################################

################################################################################
# 6.1 Direct Forecast CDF Bounds
################################################################################

  # The difference between the CDF and its left limit gives the mass at
  # the realised spread.
  direct_pit_bounds <- direct_primary[,
    .(Benchmark, PairID, Date, PITLower, PITUpper)
  ]

  stopifnot(
    nrow(direct_pit_bounds) == 148800L,
    all(is.finite(direct_pit_bounds$PITLower)),
    all(is.finite(direct_pit_bounds$PITUpper)),
    all(
      direct_pit_bounds$PITLower <=
        direct_pit_bounds$PITUpper + settings$Tolerance
    ),
    all(direct_pit_bounds$PITLower >= -settings$Tolerance),
    all(direct_pit_bounds$PITUpper <= 1 + settings$Tolerance)
  )

  risk_benchmarks <- merge(
    risk_benchmarks,
    direct_pit_bounds,
    by = c("Benchmark", "PairID", "Date"),
    all.x = TRUE,
    sort = FALSE
  )

  risk_benchmarks[,
    AtomicDistribution := Benchmark %in% c("HistoricalEmpirical", "MixedConvergence")
  ]

  stopifnot(
    all(is.finite(risk_benchmarks[AtomicDistribution == TRUE, PITLower])),
    all(is.finite(risk_benchmarks[AtomicDistribution == TRUE, PITUpper]))
  )

################################################################################
# 6.2 Stored Random Draws for Ties
################################################################################

  # Use the same draw for both directions of a given spread. An observation
  # cannot fall in both tails at the same confidence level.
  atom_randomizers <- unique(
    direct_primary[, .(PairID, Date, Randomizer = PITRandomizer)]
  )
  setorder(atom_randomizers, PairID, Date)
  assert_numeric_equal(
    direct_primary$RandomizedPITRaw,
    direct_primary$PITLower + direct_primary$PITRandomizer *
      (direct_primary$PITUpper - direct_primary$PITLower),
    "Script 11 randomized PIT reconstruction"
  )
  stopifnot(
    nrow(atom_randomizers) == 37200L,
    all(atom_randomizers$Randomizer > 0),
    all(atom_randomizers$Randomizer < 1)
  )
  risk_benchmarks[
    atom_randomizers,
    on = .(PairID, Date),
    AtomRandomizer := i.Randomizer
  ]
  stopifnot(!anyNA(risk_benchmarks$AtomRandomizer))

################################################################################
# 6.3 Fissler-Ziegel Score for VaR and ES
################################################################################

  # Negate the loss, VaR and ES to use the lower-tail scoring formula.
  # Evaluate log(1 + exp(x)) without overflow for large positive x.
  softplus <- function(x) {
    pmax(x, 0) +
      log1p(exp(-abs(x)))
  }

  fz_score <- function(loss, var, es, p, scale) {
    stopifnot(
      p > 0,
      p < 0.5,
      scale > 0,
      all(is.finite(loss)),
      all(is.finite(var)),
      all(is.finite(es)),
      all(es >= var - settings$AbsoluteTolerance)
    )
    y <- -loss
    v <- -var
    e <- -es
    hit <- as.numeric(y <= v)
    G2 <- 1 + plogis(e / scale)
    primitive <- e + scale * softplus(e / scale)
    quantile_component <- (hit - p) * (v - y)
    joint_component <- G2 * (e - v + pmax(v - y, 0) / p) - primitive
    score <- quantile_component + joint_component
    stopifnot(all(is.finite(score)))
    score
  }

################################################################################
# 6.4 Normal Distribution Check
################################################################################

  # For standard normal losses, compare the correct forecasts with deliberate
  # changes to VaR and ES. Lower scores indicate greater accuracy.
  p_test <- 0.05
  normal_var <- qnorm(1 - p_test)
  normal_es <- dnorm(normal_var) / p_test
  u_test <- (seq_len(100000L) - 0.5) / 100000L
  y_test <- qnorm(u_test)

  test_scores <- c(
    Correct = mean(fz_score(y_test, normal_var, normal_es, p_test, 100)),
    HigherES = mean(fz_score(y_test, normal_var, normal_es + 1, p_test, 100)),
    HigherVaR = mean(fz_score(y_test, normal_var + 0.2, normal_es, p_test, 100)),
    LowerVaR = mean(fz_score(y_test, normal_var - 0.2, normal_es, p_test, 100))
  )

  stopifnot(
    test_scores["Correct"] < test_scores["HigherES"],
    test_scores["Correct"] < test_scores["HigherVaR"],
    test_scores["Correct"] < test_scores["LowerVaR"]
  )

  normal_es_residual <-
    normal_es - normal_var - mean(pmax(y_test - normal_var, 0)) / p_test
  stopifnot(abs(normal_es_residual) < 0.002)
  score_unit_audit <- data.table(
    Test = names(test_scores),
    MeanScore = unname(test_scores),
    Valid = TRUE
  )
  write_table(score_unit_audit, "06_JointRiskScoreUnitValidation")

  announce("Fissler-Ziegel score validation: PASSED")

################################################################################
# 6.5 Randomised Exceptions at a Probability Mass
################################################################################

  # Place each tie within its CDF jump using the saved uniform draw.
  # For the reverse position, count a hit when the PIT falls below p.
  randomized_atom_hit <- function(lower, upper, draw, p, positive) {
    stopifnot(
      all(is.finite(draw)), all(draw > 0 & draw < 1),
      all(upper > lower), length(draw) == length(lower),
      length(lower) == length(upper)
    )
    pit <- lower + draw * (upper - lower)
    if (positive) {
      return(as.integer(pit > 1 - p))
    }
    as.integer(pit < p)
  }

################################################################################
# 6.6 VaR, ES and Losses in Both Directions
################################################################################

  # Treat each position as an upper-tail loss. Negating the spread also
  # reverses the signs of its lower quantile and lower tail mean.
  construct_risk_records <- function(data, p, direction) {
    stopifnot(direction %in% c("PositiveSpreadLoss", "NegativeSpreadLoss"))
    specification <- risk_specs[abs(TailProbability - p) <= 1e-12]
    stopifnot(nrow(specification) == 1L)
    positive <- direction == "PositiveSpreadLoss"
    q_column <- if (positive) {
      specification$UpperQuantile
    } else {
      specification$LowerQuantile
    }
    es_column <- if (positive) {
      specification$UpperES
    } else {
      specification$LowerES
    }
    sign_multiplier <- if (positive) {
      1
    } else {
      -1
    }

    a <- data.table(
      PairID = data$PairID,
      Pair = data$Pair,
      PH = data$PH,
      Date = data$Date,
      Loss = sign_multiplier * data$RealizedSpread,
      VaR = sign_multiplier * data[[q_column]],
      ES = sign_multiplier * data[[es_column]],
      BacktestEligible = data$BacktestEligible
    )

    a[, TailProbability := p]
    a[, ConfidenceLevel := 1 - p]
    a[, Exposure := direction]

    a[, StrictHit := as.integer(Loss > VaR)]
    a[, WeakHit := as.integer(Loss >= VaR)]
    a[, VaRTie := Loss == VaR]
    a[, RandomizedHit := StrictHit]
    a[, TieHitProbability := NA_real_]
    a[, AtomRandomized := FALSE]

    if ("AtomicDistribution" %in% names(data)) {
      a[, AtomicDistribution := data$AtomicDistribution]
    } else {
      a[, AtomicDistribution := FALSE]
    }

    tie_index <- which(a$VaRTie & a$AtomicDistribution)
    if (length(tie_index)) {
      lower <- data$PITLower[tie_index]
      upper <- data$PITUpper[tie_index]
      atom_mass <- upper - lower
      stopifnot(all(is.finite(atom_mass)), all(atom_mass > 0))

      # A strict hit excludes a tie and a weak hit includes it. Randomisation
      # assigns only the fraction of the mass needed to fill the tail.
      tie_probability <- if (positive) {
        (upper - (1 - p)) / atom_mass
      } else {
        (p - lower) / atom_mass
      }
      stopifnot(
        all(tie_probability >= -settings$Tolerance),
        all(tie_probability <= 1 + settings$Tolerance)
      )
      tie_probability <- pmax(0, pmin(1, tie_probability))
      a[tie_index, TieHitProbability := tie_probability]
      randomized_hits <- randomized_atom_hit(
        lower, upper, data$AtomRandomizer[tie_index], p, positive
      )
      a[tie_index, RandomizedHit := randomized_hits]
      a[tie_index, AtomRandomized := TRUE]
    }

    a[, QuantileLoss := p * (VaR - Loss) + pmax(Loss - VaR, 0)]
    a[, ExcessLoss := pmax(Loss - VaR, 0)]

    # Under joint calibration both residuals have conditional mean zero.
    # A tie contributes zero excess loss to the ES residual.
    a[, VaRResidual := RandomizedHit - p]
    a[, ESResidual := ES - VaR - ExcessLoss / p]

    a[, FZScore := fz_score(Loss, VaR, ES, p, settings$FZScale)]
    a[,
      FZScore25 := fz_score(Loss, VaR, ES, p, settings$AlternativeFZScales[1L])
    ]
    a[,
      FZScore250 := fz_score(Loss, VaR, ES, p, settings$AlternativeFZScales[2L])
    ]

    if ("Benchmark" %in% names(data)) {
      a[, Benchmark := data$Benchmark]
    }
    if ("ForecastID" %in% names(data)) {
      a[, ForecastID := data$ForecastID]
    }
    if ("ESMethod" %in% names(data)) {
      a[, ESMethod := data$ESMethod]
    }

    original_es_column <- paste0(es_column, "Original")
    if (original_es_column %in% names(data)) {
      a[, OriginalES := sign_multiplier * data[[original_es_column]]]
      a[, OriginalFZScore := fz_score(Loss, VaR, OriginalES, p, settings$FZScale)]
    }
    stopifnot(
      all(is.finite(a$Loss)),
      all(is.finite(a$VaR)),
      all(is.finite(a$ES)),
      all(a$QuantileLoss >= -1e-10),
      all(a$StrictHit <= a$RandomizedHit),
      all(a$RandomizedHit <= a$WeakHit),
      all(a$ES >= a$VaR - settings$AbsoluteTolerance),
      all(is.finite(a$FZScore)),
      all(is.finite(a$ESResidual))
    )
    a
  }

################################################################################
# 6.7 Ties in a Discrete Distribution
################################################################################

  # With 90% probability at zero and 5% each at -10 and 10, the 90% VaR
  # is zero. A zero spread must count as a hit with probability 1/18.
  atom_test <- data.table(
    PairID = "TEST",
    Pair = "TEST",
    PH = 1L,
    Date = as.Date("2026-01-01"),
    RealizedSpread = 0,
    BacktestEligible = TRUE,
    Q10 = 0,
    Q90 = 0,
    ES10Lower = -5,
    ES90Upper = 5,
    AtomicDistribution = TRUE,
    PITLower = 0.05,
    PITUpper = 0.95,
    AtomRandomizer = 0.01
  )

  atom_upper_test <- construct_risk_records(atom_test, 0.10, "PositiveSpreadLoss")
  atom_lower_test <- construct_risk_records(atom_test, 0.10, "NegativeSpreadLoss")

  stopifnot(
    abs(atom_upper_test$TieHitProbability - 1 / 18) <= 1e-10,
    abs(atom_lower_test$TieHitProbability - 1 / 18) <= 1e-10,
    atom_upper_test$StrictHit == 0L,
    atom_upper_test$WeakHit == 1L,
    atom_upper_test$RandomizedHit == 0L,
    atom_lower_test$RandomizedHit == 1L
  )

  atom_test$AtomRandomizer <- 0.99
  stopifnot(
    construct_risk_records(atom_test, 0.10, "PositiveSpreadLoss")$RandomizedHit == 1L,
    construct_risk_records(atom_test, 0.10, "NegativeSpreadLoss")$RandomizedHit == 0L
  )
  atom_test$AtomRandomizer <- 0.50
  stopifnot(
    construct_risk_records(atom_test, 0.10, "PositiveSpreadLoss")$RandomizedHit == 0L,
    construct_risk_records(atom_test, 0.10, "NegativeSpreadLoss")$RandomizedHit == 0L
  )

  announce("Atom-aware VaR violation validation: PASSED")

################################################################################
# 6.8 Risk Records for the Eight Benchmarks
################################################################################

  risk_records_list <- list()
  counter <- 0L
  eligible_risk_benchmarks <- risk_benchmarks[BacktestEligible == 1]

  for (p in settings$TailProbabilities) {
    for (direction in c("PositiveSpreadLoss", "NegativeSpreadLoss")) {
      counter <- counter + 1L
      risk_records_list[[counter]] <-
        construct_risk_records(eligible_risk_benchmarks, p, direction)
      cat(
        sprintf(
          "[%d/6] Confidence %.0f%% | %s | Completed\n",
          counter,
          100 * (1 - p),
          direction
        )
      )
      flush.console()
    }
  }

  risk_records <- rbindlist(risk_records_list, use.names = TRUE)

  rm(risk_records_list)
  invisible(gc())

  stopifnot(
    nrow(risk_records) == 297520L * 6L,
    uniqueN(risk_records$Benchmark) == 8L,
    !anyDuplicated(
      risk_records[, .(Benchmark, PairID, Date, Exposure, TailProbability)]
    )
  )

  setkey(risk_records, Benchmark, Exposure, TailProbability, PairID, Date)

  announce("All benchmark VaR and ES forecasts constructed.")


################################################################################
# 7. VaR AND ES CALIBRATION
################################################################################

################################################################################
# 7.1 Exception Rates, Tail Averages and Forecast Losses
################################################################################

  # Multiply the tail probability by the number of eligible rows in each
  # group to obtain its expected exception count.
  check_coverage <- function(x, require_ratio = FALSE) {
    fields <- c(
      "Observations", "TailProbability", "ExpectedViolations",
      "RandomizedViolations", "RandomizedViolationFrequency"
    )
    stopifnot(
      nrow(x) > 0L,
      all(fields %in% names(x)),
      all(x$Observations > 0),
      all(x$TailProbability %in% settings$TailProbabilities),
      all(x$RandomizedViolations >= 0),
      all(x$RandomizedViolations <= x$Observations)
    )
    expected <- x$Observations * x$TailProbability
    frequency <- x$RandomizedViolations / x$Observations
    stopifnot(
      all(abs(x$ExpectedViolations - expected) <= settings$Tolerance),
      all(abs(x$RandomizedViolationFrequency - frequency) <= settings$Tolerance)
    )
    if (require_ratio) {
      stopifnot(
        "ActualExpectedRatio" %in% names(x),
        all(abs(x$ActualExpectedRatio - frequency / x$TailProbability) <=
              settings$Tolerance)
      )
    }
    invisible(TRUE)
  }

  risk_evaluation <- function(a, groups) {
    stopifnot("TailProbability" %in% groups)
    result <- a[,
      .(
        Observations = .N,
        ExpectedViolations = .N * TailProbability[1L],
        StrictViolations = sum(StrictHit),
        WeakViolations = sum(WeakHit),
        RandomizedViolations = sum(RandomizedHit),
        StrictViolationFrequency = mean(StrictHit),
        WeakViolationFrequency = mean(WeakHit),
        RandomizedViolationFrequency = mean(RandomizedHit),
        VaRTies = sum(VaRTie),
        RandomizedAtomTies = sum(AtomRandomized),
        MeanVaR = mean(VaR),
        MeanES = mean(ES),
        MeanESVaRGap = mean(ES - VaR),
        MeanRealizedLoss = mean(Loss),
        MeanQuantileLoss = mean(QuantileLoss),
        MeanFZScore = mean(FZScore),
        MeanFZScore25 = mean(FZScore25),
        MeanFZScore250 = mean(FZScore250),
        MeanVaRResidual = mean(VaRResidual),
        MeanESResidual = mean(ESResidual),
        RealizedTailSeverity = {
          hit <- RandomizedHit == 1L
          if (any(hit)) {
            mean(Loss[hit])
          } else {
            NA_real_
          }
        },
        ForecastESTailSeverity = {
          hit <- RandomizedHit == 1L
          if (any(hit)) {
            mean(ES[hit])
          } else {
            NA_real_
          }
        }
      ),
      by = groups
    ]
    check_coverage(result)
    result
  }

  risk_overall <- risk_evaluation(
    risk_records,
    c("Benchmark", "Exposure", "TailProbability", "ConfidenceLevel")
  )

################################################################################
# 7.2 Reconciliation with Script 13
################################################################################

  # The console refers to this section as 14.7.1. Compare both tails with
  # Script 13 for each benchmark and confidence level. The lower spread
  # quantile determines VaR for exposure to a German premium.
  quantile_audit <- risk_overall[,
    .(Benchmark, Exposure, TailProbability, Observations, MeanQuantileLoss)
  ]
  quantile_audit[, Metric := sprintf(
    "QLoss%02d",
    as.integer(round(100 * ifelse(
      Exposure == "PositiveSpreadLoss", 1 - TailProbability, TailProbability
    )))
  )]
  quantile_audit[, Script13Mean := vapply(
    seq_len(.N),
    function(k) {
      idx <- match(quantile_audit$Benchmark[k], distribution_reference$Benchmark)
      distribution_reference[[quantile_audit$Metric[k]]][idx]
    },
    numeric(1)
  )]
  quantile_audit[, AbsoluteDifference := abs(MeanQuantileLoss - Script13Mean)]
  stopifnot(
    nrow(quantile_audit) == 48L,
    all(quantile_audit$Observations == settings$ExpectedEligibleObservations),
    all(quantile_audit$AbsoluteDifference <= settings$Tolerance)
  )
  check_tails <- risk_records[
    AtomicDistribution == TRUE & RandomizedHit == 1L,
    .(Benchmark, PairID, Date, TailProbability)
  ]
  stopifnot(!anyDuplicated(check_tails))

  rm(check_tails)

  # ES is a tail mean. There is no target frequency for losses above ES.
  qlike_risk <- merge(
    qlike_top,
    risk_records[
      Benchmark %in% direct_names & TailProbability %in% c(0.05, 0.01),
      .(Benchmark, PairID, Date, Exposure, TailProbability, Loss, VaR, ES,
        StrictHit, QuantileLoss, FZScore, ESResidual, LossAboveES = Loss > ES)
    ],
    by = c("Benchmark", "PairID", "Date"),
    allow.cartesian = TRUE
  )
  setorder(qlike_risk, Benchmark, ContributionRank, Exposure, -TailProbability)
  stopifnot(nrow(qlike_risk) == 200L)
  write_table(quantile_audit, "06a_QuantileLossAgreementWithScript13")
  write_table(qlike_risk, "06b_LargestQLIKEAndRealizedTailLosses")

  announce("All 48 quantile loss averages agree with Script 13.")

################################################################################
# 7.3 Calibration by Market Pair and Delivery Hour
################################################################################

  risk_market <- risk_evaluation(
    risk_records,
    c("Benchmark", "Exposure", "TailProbability", "ConfidenceLevel", "Pair")
  )

  risk_pair_hour <- risk_evaluation(
    risk_records,
    c(
      "Benchmark",
      "Exposure",
      "TailProbability",
      "ConfidenceLevel",
      "PairID",
      "Pair",
      "PH"
    )
  )

  risk_overall[, ActualExpectedRatio := RandomizedViolations / ExpectedViolations]
  check_coverage(risk_overall, require_ratio = TRUE)
  stopifnot(
    all(risk_overall$Observations == settings$ExpectedEligibleObservations),
    all(abs(risk_overall$ExpectedViolations -
          settings$ExpectedEligibleObservations * risk_overall$TailProbability) <=
          settings$Tolerance)
  )

  risk_overall[,
    AbsoluteCoverageError := abs(RandomizedViolationFrequency - TailProbability)
  ]

  risk_overall[,
    QuantileLossRank := frank(MeanQuantileLoss, ties.method = "min"),
    by = .(Exposure, TailProbability)
  ]

  risk_overall[,
    FZScoreRank := frank(MeanFZScore, ties.method = "min"),
    by = .(Exposure, TailProbability)
  ]

  stopifnot(
    nrow(risk_overall) == 48L,
    nrow(risk_market) == 240L,
    nrow(risk_pair_hour) == 5760L
  )
  write_table(risk_overall, "07_OverallVaRESForecastEvaluation")
  write_table(risk_market, "08_MarketVaRESForecastEvaluation")
  write_table(risk_pair_hour, "09_PairHourVaRESForecastEvaluation")

  cat("\nOVERALL 95% RISK FORECAST PERFORMANCE\n")

  print(
    risk_overall[
      TailProbability == 0.05,
      .(
        Benchmark,
        Exposure,
        RandomizedViolationFrequency,
        MeanVaR,
        MeanES,
        MeanQuantileLoss,
        MeanFZScore,
        MeanESResidual
      )
    ],
    digits = 7
  )


################################################################################
# 8. KUPIEC UNCONDITIONAL COVERAGE TEST
################################################################################

################################################################################
# 8.1 Binomial Log Likelihood
################################################################################

  # Allow zero exceptions without adding an artificial observation.
  binomial_loglik <- function(successes, observations, probability) {
    stopifnot(
      successes >= 0,
      observations >= successes,
      probability >= 0,
      probability <= 1
    )
    if (observations == 0) {
      return(0)
    }
    failures <- observations - successes
    ll_success <- if (successes == 0) {
      0
    } else {
      successes * log(probability)
    }
    ll_failure <- if (failures == 0) {
      0
    } else {
      failures * log1p(-probability)
    }
    ll_success + ll_failure
  }

################################################################################
# 8.2 Exact Binomial and Likelihood Ratio Tests
################################################################################

  kupiec_test <- function(hits, p) {
    n <- length(hits)
    x <- sum(hits)
    observed_p <- x / n
    ll_null <- binomial_loglik(x, n, p)
    ll_alternative <- binomial_loglik(x, n, observed_p)
    statistic <- max(0, 2 * (ll_alternative - ll_null))
    exact <- binom.test(x, n, p = p, alternative = "two.sided", conf.level = 0.95)
    list(
      Observations = n,
      Violations = x,
      ExpectedViolations = n * p,
      ObservedProbability = observed_p,
      KupiecStatistic = statistic,
      KupiecPValue = pchisq(statistic, df = 1, lower.tail = FALSE),
      ExactBinomialPValue = exact$p.value,
      ExactLower95 = exact$conf.int[1L],
      ExactUpper95 = exact$conf.int[2L],
      SparseExpectedViolations = n * p < settings$MinimumExpectedViolationsAsymptotic
    )
  }


################################################################################
# 9. CHRISTOFFERSEN INDEPENDENCE AND CONDITIONAL COVERAGE TESTS
################################################################################

  # Count only transitions between consecutive dates. In particular, never
  # bridge an hour omitted at a daylight-saving transition.
  christoffersen_test <- function(hits, dates, p) {
    order_index <- order(dates)
    hits <- hits[order_index]
    dates <- as.Date(dates[order_index])
    n <- length(hits)
    previous <- hits[seq_len(n - 1L)]
    current <- hits[2:n]
    adjacent <- as.integer(diff(dates)) == 1L
    previous <- previous[adjacent]
    current <- current[adjacent]
    n00 <- sum(previous == 0 & current == 0)
    n01 <- sum(previous == 0 & current == 1)
    n10 <- sum(previous == 1 & current == 0)
    n11 <- sum(previous == 1 & current == 1)
    transitions <- n00 + n01 + n10 + n11
    result <- list(
      Transitions = transitions,
      N00 = n00,
      N01 = n01,
      N10 = n10,
      N11 = n11,
      IndependenceStatistic = NA_real_,
      IndependencePValue = NA_real_,
      ConditionalCoverageStatistic = NA_real_,
      ConditionalCoveragePValue = NA_real_,
      SparseTransitionCells = any(c(n00, n01, n10, n11) < 5),
      IndependenceIdentified = FALSE
    )
    if (transitions == 0L || (n00 + n01) == 0L || (n10 + n11) == 0L) {
      return(result)
    }
    pooled_probability <- (n01 + n11) / transitions
    p01 <- n01 / (n00 + n01)
    p11 <- n11 / (n10 + n11)
    ll_independent <- binomial_loglik(n01 + n11, transitions, pooled_probability)
    ll_markov <- binomial_loglik(n01, n00 + n01, p01) +
      binomial_loglik(n11, n10 + n11, p11)
    independence_statistic <- max(0, 2 * (ll_markov - ll_independent))

    # Use the same transition sample for both likelihood ratio components.
    ll_conditional_null <- binomial_loglik(n01 + n11, transitions, p)
    cc_statistic <- max(0, 2 * (ll_markov - ll_conditional_null))
    result$IndependenceStatistic <- independence_statistic
    result$IndependencePValue <-
      pchisq(independence_statistic, df = 1, lower.tail = FALSE)
    result$ConditionalCoverageStatistic <- cc_statistic
    result$ConditionalCoveragePValue <-
      pchisq(cc_statistic, df = 2, lower.tail = FALSE)
    result$IndependenceIdentified <- TRUE
    result
  }


################################################################################
# 10. DYNAMIC QUANTILE TEST
################################################################################

################################################################################
# 10.1 Test Regression and Sample Requirements
################################################################################

  # Regress centred hits on a constant, four calendar lags and VaR divided
  # by 100. Require full rank and at least five expected exceptions.
  # Even before lagging, 310 dates imply only 3.1 exceptions at 99%.
  dq_test <- function(hits, var, dates, p, lags = settings$DQLags) {
    index <- order(dates)
    dates <- as.Date(dates[index])
    centered_hits <- hits[index] - p
    var <- var[index]

    lag_matrix <- sapply(
      seq_len(lags),
      function(k) {
        centered_hits[match(dates - k, dates)]
      }
    )
    if (is.null(dim(lag_matrix))) {
      lag_matrix <- matrix(lag_matrix, ncol = lags)
    }
    available <- complete.cases(lag_matrix)
    n <- sum(available)
    result <- list(
      DQObservations = n,
      DQStatistic = NA_real_,
      DQDegreesFreedom = NA_integer_,
      DQPValue = NA_real_,
      DQStatus = "Unavailable"
    )

    if (n * p < settings$MinimumExpectedViolationsDQ) {
      result$DQStatus <- "SparseExpectedViolations"
      return(result)
    }

    y <- centered_hits[available]
    current_var <- var[available]
    X <- cbind(
      Intercept = 1,
      lag_matrix[available, , drop = FALSE],
      VaR = current_var / 100
    )

    qr_x <- qr(X, tol = 1e-9)
    if (qr_x$rank < ncol(X)) {
      result$DQStatus <- "RankDeficientDesign"
      return(result)
    }
    projected <- qr.fitted(qr_x, y)
    statistic <- sum(projected^2) / (p * (1 - p))
    result$DQStatistic <- statistic
    result$DQDegreesFreedom <- ncol(X)
    result$DQPValue <- pchisq(statistic, df = ncol(X), lower.tail = FALSE)
    result$DQStatus <- "Calculated"
    result
  }

################################################################################
# 10.2 Numerical Checks for the VaR Backtests
################################################################################

  test_hits <- rep(c(0, 0, 0, 1), 25L)
  test_dates <- seq.Date(
    as.Date("2026-01-01"),
    by = "day",
    length.out = length(test_hits)
  )
  uc_test <- kupiec_test(test_hits, 0.25)
  stopifnot(
    abs(uc_test$KupiecStatistic) <= 1e-10,
    abs(uc_test$KupiecPValue - 1) <= 1e-10
  )
  zero_hit_test <- kupiec_test(rep(0, 100), 0.05)
  stopifnot(is.finite(zero_hit_test$KupiecStatistic))
  cc_test <- christoffersen_test(test_hits, test_dates, 0.25)
  stopifnot(
    cc_test$Transitions == 99L,
    cc_test$ConditionalCoverageStatistic >= cc_test$IndependenceStatistic - 1e-10
  )
  gap_test <- christoffersen_test(test_hits[-10L], test_dates[-10L], 0.25)
  stopifnot(gap_test$Transitions == 97L)

  announce("VaR coverage and transition tests: PASSED")


################################################################################
# 11. INDIVIDUAL VaR BACKTESTS
################################################################################

################################################################################
# 11.1 Tests by Market Pair and Delivery Hour
################################################################################

  backtest_one <- function(a, p) {
    hits <- a$RandomizedHit
    uc <- kupiec_test(hits, p)
    cc <- christoffersen_test(hits, a$Date, p)
    dq <- dq_test(hits, a$VaR, a$Date, p)
    as.data.table(
      c(
        uc,
        cc,
        dq,
        list(
          StrictViolations = sum(a$StrictHit),
          WeakViolations = sum(a$WeakHit),
          VaRTies = sum(a$VaRTie),
          RandomizedAtomTies = sum(a$AtomRandomized)
        )
      )
    )
  }

  backtest_results_list <- list()
  benchmark_names <- sort(unique(risk_records$Benchmark))

  for (i in seq_along(benchmark_names)) {
    current_benchmark <- benchmark_names[i]
    a <- risk_records[Benchmark == current_benchmark]
    backtest_results_list[[i]] <- a[,
      backtest_one(.SD, TailProbability[1L]),
      by = .(Benchmark, Exposure, TailProbability, ConfidenceLevel, PairID, Pair, PH)
    ]
    cat(sprintf("[%d/8] %s | VaR backtests completed\n", i, current_benchmark))
    flush.console()
    rm(a)
  }

  var_backtests <- rbindlist(backtest_results_list)

  rm(backtest_results_list)
  stopifnot(nrow(var_backtests) == 5760L)

################################################################################
# 11.2 Reconciliation of Exception Counts
################################################################################

  # Compare the totals from the individual tests with the pooled counts.
  coverage_totals <- var_backtests[,
    .(
      PairHours = .N,
      TestedObservations = sum(Observations),
      TestedHits = sum(Violations),
      TestedExpected = sum(ExpectedViolations)
    ),
    by = .(Benchmark, Exposure, TailProbability)
  ]
  coverage_audit <- merge(
    risk_overall[,
      .(Benchmark, Exposure, TailProbability, Observations, RandomizedViolations,
        ExpectedViolations, RandomizedViolationFrequency, ActualExpectedRatio)
    ],
    coverage_totals,
    by = c("Benchmark", "Exposure", "TailProbability"),
    all = TRUE
  )
  check_coverage(coverage_audit, require_ratio = TRUE)
  stopifnot(
    nrow(coverage_audit) == 48L,
    all(coverage_audit$PairHours == 120L),
    all(coverage_audit$Observations == coverage_audit$TestedObservations),
    all(coverage_audit$RandomizedViolations == coverage_audit$TestedHits),
    all(abs(coverage_audit$ExpectedViolations - coverage_audit$TestedExpected) <=
          settings$Tolerance)
  )
  write_table(coverage_audit, "10a_CoverageReconciliation")

  announce("All 48 coverage summaries agree with the 5,760 individual backtests.")

################################################################################
# 11.3 Holm Adjustment and Rejection Counts
################################################################################

  # Apply Holm's correction across market-hour series within each test,
  # benchmark, loss direction and tail probability.
  test_columns <- c(
    "KupiecPValue",
    "ExactBinomialPValue",
    "IndependencePValue",
    "ConditionalCoveragePValue",
    "DQPValue"
  )

  for (column in test_columns) {
    adjusted_column <- paste0(column, "Holm")
    var_backtests[,
      (adjusted_column) :=
        p.adjust(get(column), method = "holm"),
      by = .(Benchmark, Exposure, TailProbability)
    ]
  }

  write_table(var_backtests, "10_IndividualVaRBacktests")

  var_backtest_summary <- rbindlist(
    lapply(
      test_columns,
      function(column) {
        adjusted_column <- paste0(column, "Holm")
        var_backtests[,
          .(
            Test = column,
            Models = .N,
            AvailableTests = sum(is.finite(get(column))),
            NominalRejections =
              sum(get(column) < settings$SignificanceLevel, na.rm = TRUE),
            HolmRejections =
              sum(get(adjusted_column) < settings$SignificanceLevel, na.rm = TRUE),
            SparseExpectedViolations = sum(SparseExpectedViolations),
            SparseTransitionTables = sum(SparseTransitionCells)
          ),
          by = .(Benchmark, Exposure, TailProbability)
        ]
      }
    )
  )

  var_backtest_summary[,
    NominalRejectionFrequency := safe_ratio(NominalRejections, AvailableTests)
  ]

  var_backtest_summary[,
    HolmRejectionFrequency := safe_ratio(HolmRejections, AvailableTests)
  ]
  write_table(var_backtest_summary, "11_VaRBacktestRejectionSummary")

  announce("Individual VaR backtesting: COMPLETED")


################################################################################
# 12. VaR EXCEPTIONS AT PROBABILITY MASSES
################################################################################

  atom_summary <- risk_records[,
    .(
      Observations = .N,
      AtomicDistribution = all(AtomicDistribution),
      VaRTies = sum(VaRTie),
      AtomRandomizations = sum(AtomRandomized),
      StrictViolationFrequency = mean(StrictHit),
      WeakViolationFrequency = mean(WeakHit),
      RandomizedViolationFrequency = mean(RandomizedHit),
      NominalProbability = mean(TailProbability),
      AtomAwareExpectedFrequency =
        mean(fifelse(AtomRandomized, TieHitProbability, as.numeric(StrictHit)))
    ),
    by = .(Benchmark, Exposure, TailProbability)
  ]

  atom_summary[,
    NominalWithinStrictWeakBounds :=
      NominalProbability >= StrictViolationFrequency &
      NominalProbability <= WeakViolationFrequency
  ]
  write_table(atom_summary, "12_AtomAwareVaRCalibration")


################################################################################
# 13. EXPECTED SHORTFALL AND JOINT CALIBRATION
################################################################################

################################################################################
# 13.1 Bartlett Estimate of Long-Run Covariance
################################################################################

  # Match observations by calendar date. Use seven daily lags with
  # Bartlett weights that decrease as the lag increases.
  hac_covariance <- function(X, dates, lag = settings$HACLag) {
    X <- as.matrix(X)
    dates <- as.Date(dates)
    stopifnot(
      nrow(X) == length(dates),
      !anyDuplicated(dates),
      all(is.finite(X))
    )
    n <- nrow(X)
    centered <- sweep(X, 2L, colMeans(X), "-")
    S <- crossprod(centered) / n

    for (k in seq_len(lag)) {
      previous <- match(dates - k, dates)
      valid <- !is.na(previous)
      if (!any(valid)) {
        next
      }
      Gamma <- crossprod(
        centered[valid, , drop = FALSE],
        centered[previous[valid], , drop = FALSE]
      ) / n
      weight <- 1 - k / (lag + 1)
      S <- S + weight * (Gamma + t(Gamma))
    }
    (S + t(S)) / 2
  }

################################################################################
# 13.2 Individual and Joint HAC Tests
################################################################################

  # Test the mean VaR and ES residuals separately and jointly using their
  # estimated long-run covariance.
  hac_calibration <- function(var_residual, es_residual, dates) {
    X <- cbind(VaRResidual = var_residual, ESResidual = es_residual)
    n <- nrow(X)
    mean_vector <- colMeans(X)
    S <- hac_covariance(X, dates)
    diagonal <- diag(S)
    se <- sqrt(pmax(0, diagonal) / n)
    z <- rep(NA_real_, 2L)
    valid <- is.finite(se) & se > 1e-12
    z[valid] <- mean_vector[valid] / se[valid]
    p_values <- 2 * pnorm(-abs(z))

    joint_statistic <- NA_real_
    joint_pvalue <- NA_real_
    joint_available <- FALSE

    # Standardise the covariance before inversion. The VaR residual is
    # dimensionless and the ES residual is in EUR/MWh.
    if (all(diagonal > 1e-12)) {
      D <- diag(1 / sqrt(diagonal), nrow = 2L)
      standardized_covariance <- D %*% S %*% D
      eig <- eigen(
        standardized_covariance,
        symmetric = TRUE,
        only.values = TRUE
      )$values
      if (all(is.finite(eig)) && min(eig) > 1e-9) {
        standardized_mean <- D %*% mean_vector
        joint_statistic <- as.numeric(
          n *
            crossprod(
              standardized_mean,
              solve(standardized_covariance, standardized_mean)
            )
        )
        joint_statistic <- max(0, joint_statistic)
        joint_pvalue <- pchisq(joint_statistic, df = 2, lower.tail = FALSE)
        joint_available <- TRUE
      }
    }
    data.table(
      Observations = n,
      MeanVaRResidual = mean_vector[1L],
      MeanESResidual = mean_vector[2L],
      VaRHACSE = se[1L],
      ESHACSE = se[2L],
      VaRHACStatistic = z[1L],
      ESHACStatistic = z[2L],
      VaRHACPValue = p_values[1L],
      ESHACPValue = p_values[2L],
      JointHACStatistic = joint_statistic,
      JointHACPValue = joint_pvalue,
      JointTestAvailable = joint_available,
      HACLag = settings$HACLag
    )
  }

################################################################################
# 13.3 Calibration by Market Pair and Delivery Hour
################################################################################

  es_calibration_list <- list()

  for (i in seq_along(benchmark_names)) {
    current_benchmark <- benchmark_names[i]
    a <- risk_records[Benchmark == current_benchmark]
    es_calibration_list[[i]] <- a[,
      {
        result <- hac_calibration(VaRResidual, ESResidual, Date)
        result$ObservedViolations <- sum(RandomizedHit)
        # Count the full group. A 310-day series expects 15.5 hits at 95%.
        result$ExpectedViolations <- .N * TailProbability[1L]
        result
      },
      by = .(Benchmark, Exposure, TailProbability, ConfidenceLevel, PairID, Pair, PH)
    ]
    cat(sprintf("[%d/8] %s | ES calibration completed\n", i, current_benchmark))
    flush.console()
    rm(a)
  }

  es_calibration <- rbindlist(es_calibration_list)

  rm(es_calibration_list)
  stopifnot(nrow(es_calibration) == 5760L)
  es_calibration[,
    SparseExpectedViolations :=
      ExpectedViolations < settings$MinimumExpectedViolationsAsymptotic
  ]

################################################################################
# 13.4 Sample Checks and Holm Adjustment
################################################################################

  calibration_counts <- merge(
    es_calibration[, .(Benchmark, PairID, Exposure, TailProbability,
                       ObservedViolations, ExpectedViolations, SparseExpectedViolations)],
    var_backtests[, .(Benchmark, PairID, Exposure, TailProbability,
                      VaRCount = Violations, VaRExpected = ExpectedViolations)],
    by = c("Benchmark", "PairID", "Exposure", "TailProbability"),
    all = TRUE
  )
  stopifnot(
    nrow(calibration_counts) == 5760L,
    all(calibration_counts$ObservedViolations == calibration_counts$VaRCount),
    all(abs(calibration_counts$ExpectedViolations -
            calibration_counts$VaRExpected) <= settings$Tolerance),
    all(calibration_counts$SparseExpectedViolations ==
          (calibration_counts$TailProbability == 0.01))
  )
  write_table(calibration_counts, "13a_VaRAndESCountReconciliation")

  for (column in c("VaRHACPValue", "ESHACPValue", "JointHACPValue")) {
    adjusted_column <- paste0(column, "Holm")
    es_calibration[,
      (adjusted_column) :=
        p.adjust(get(column), method = "holm"),
      by = .(Benchmark, Exposure, TailProbability)
    ]
  }

  write_table(es_calibration, "13_IndividualExpectedShortfallCalibration")

  es_calibration_summary <- es_calibration[,
    .(
      Models = .N,
      AvailableESTests = sum(is.finite(ESHACPValue)),
      AvailableJointTests = sum(is.finite(JointHACPValue)),
      NominalESRejections = sum(ESHACPValue < 0.05, na.rm = TRUE),
      HolmESRejections = sum(ESHACPValueHolm < 0.05, na.rm = TRUE),
      NominalJointRejections = sum(JointHACPValue < 0.05, na.rm = TRUE),
      HolmJointRejections = sum(JointHACPValueHolm < 0.05, na.rm = TRUE),
      SparseExpectedViolations = sum(SparseExpectedViolations),
      MeanModelESResidual = mean(MeanESResidual)
    ),
    by = .(Benchmark, Exposure, TailProbability)
  ]

  write_table(es_calibration_summary, "14_ESCalibrationRejectionSummary")

################################################################################
# 13.5 Daily Calibration across Markets and Hours
################################################################################

  # Average across eligible markets and hours within each date before
  # testing the daily series. Each delivery date receives the same weight.
  daily_risk_calibration <- risk_records[,
    .(
      EligibleObservations = .N,
      DailyVaRResidual = mean(VaRResidual),
      DailyESResidual = mean(ESResidual),
      DailyStrictViolationFrequency = mean(StrictHit),
      DailyRandomizedViolationFrequency = mean(RandomizedHit),
      DailyVaR = mean(VaR),
      DailyES = mean(ES)
    ),
    by = .(Benchmark, Exposure, TailProbability, Date)
  ]

  stopifnot(nrow(daily_risk_calibration) == 8L * 6L * 310L)

  aggregate_calibration <- daily_risk_calibration[,
    hac_calibration(DailyVaRResidual, DailyESResidual, Date),
    by = .(Benchmark, Exposure, TailProbability)
  ]
  stopifnot(
    nrow(aggregate_calibration) == 48L,
    all(aggregate_calibration$Observations == 310L)
  )

  for (column in c("VaRHACPValue", "ESHACPValue", "JointHACPValue")) {
    adjusted_column <- paste0(column, "Holm")
    aggregate_calibration[,
      (adjusted_column) :=
        p.adjust(get(column), method = "holm"),
      by = .(Exposure, TailProbability)
    ]
  }

  write_table(daily_risk_calibration, "15_DailyRiskCalibrationResiduals")
  write_table(aggregate_calibration, "16_AggregatedVaRESCalibration")

  cat("\nAGGREGATE 95% VAR AND ES CALIBRATION\n")

  print(
    aggregate_calibration[
      TailProbability == 0.05,
      .(
        Benchmark,
        Exposure,
        MeanVaRResidual,
        MeanESResidual,
        VaRHACPValue,
        ESHACPValue,
        JointHACPValue
      )
    ],
    digits = 6
  )

  announce("VaR-ES calibration diagnostics: COMPLETED")


################################################################################
# 14. JOINT VaR AND ES SCORES
################################################################################

################################################################################
# 14.1 Sensitivity to the Fissler-Ziegel Scale
################################################################################

  # Rank forecasts separately at each scale. Joint scores can be negative,
  # so compare differences in score units.
  fz_ranking <- melt(
    risk_overall,
    id.vars = c("Benchmark", "Exposure", "TailProbability", "ConfidenceLevel"),
    measure.vars = c("MeanFZScore", "MeanFZScore25", "MeanFZScore250"),
    variable.name = "ScoringFunction",
    value.name = "MeanScore",
    variable.factor = FALSE
  )

  fz_ranking[,
    Rank := frank(MeanScore, ties.method = "min"),
    by = .(Exposure, TailProbability, ScoringFunction)
  ]
  setorder(fz_ranking, Exposure, TailProbability, ScoringFunction, Rank)
  stopifnot(nrow(fz_ranking) == 144L)
  write_table(fz_ranking, "17_FisslerZiegelScoreSensitivity")
  best_fz_models <- fz_ranking[Rank == 1L]
  write_table(best_fz_models, "18_BestRiskModelByScoringFunction")

################################################################################
# 14.2 Scores before and after the Direct ES Adjustment
################################################################################

  direct_es_score_sensitivity <- risk_records[
    Benchmark %in% c("DirectBICFixed", "DirectBICAdaptive"),
    .(
      Observations = .N,
      MeanOriginalES = mean(OriginalES),
      MeanExactES = mean(ES),
      MeanOriginalFZScore = mean(OriginalFZScore),
      MeanExactFZScore = mean(FZScore),
      MeanFZScoreAdjustment = mean(OriginalFZScore - FZScore),
      MeanAbsoluteESAdjustment = mean(abs(OriginalES - ES))
    ),
    by = .(Benchmark, Exposure, TailProbability)
  ]

  write_table(direct_es_score_sensitivity, "19_ExactESRiskScoreSensitivity")

################################################################################
# 14.3 Rankings by Market Pair and Delivery Hour
################################################################################

  risk_pair_hour[,
    QuantileLossRank := frank(MeanQuantileLoss, ties.method = "min"),
    by = .(PairID, Exposure, TailProbability)
  ]

  risk_pair_hour[,
    FZScoreRank := frank(MeanFZScore, ties.method = "min"),
    by = .(PairID, Exposure, TailProbability)
  ]

  risk_rank_summary <- risk_pair_hour[,
    .(
      MarketHourModels = .N,
      BestQuantileLossModels = sum(QuantileLossRank == 1L),
      BestFZScoreModels = sum(FZScoreRank == 1L),
      MeanQuantileLossRank = mean(QuantileLossRank),
      MeanFZScoreRank = mean(FZScoreRank)
    ),
    by = .(Benchmark, Exposure, TailProbability)
  ]

  write_table(risk_rank_summary, "20_MarketHourRiskForecastRankings")

  announce("Joint VaR-ES scoring: COMPLETED")


################################################################################
# 15. RISK FORECASTS BY DEPENDENCE MODEL
################################################################################

################################################################################
# 15.1 Marginal Forecasts and Copula Selection Rules
################################################################################

  route_definitions <- unique(route_map[, .(Framework, Scheme, Dimension, Route)])
  setorder(route_definitions, Framework, Scheme, Dimension, Route)
  route_definitions[,
    EvaluationID := paste(Framework, Scheme, Dimension, Route, sep = "__")
  ]
  stopifnot(nrow(route_definitions) == 56L)

  get_route_forecasts <- function(
      framework_name,
      scheme_name,
      dimension_value,
      route_name
  ) {
    ids <- route_map[
      Framework == framework_name &
        Scheme == scheme_name & Dimension == dimension_value & Route == route_name,
      unique(ForecastID)
    ]
    expected <- if (dimension_value == 2L) {
      120L
    } else {
      24L
    }
    stopifnot(length(ids) == expected)
    a <- indirect_forecasts[ForecastID %in% ids & BacktestEligible == 1]
    stopifnot(
      nrow(a) == 37190L,
      uniqueN(a$PairID) == 120L,
      !anyDuplicated(a[, .(PairID, Date)])
    )
    a
  }

################################################################################
# 15.2 Evaluation of Indirect Risk Forecasts
################################################################################

  route_risk_summary_list <- list()
  route_risk_pair_hour_list <- list()
  route_risk_daily_list <- list()

  for (i in seq_len(nrow(route_definitions))) {
    definition <- route_definitions[i]
    a <- get_route_forecasts(
      definition$Framework,
      definition$Scheme,
      definition$Dimension,
      definition$Route
    )
    summaries <- list()
    pair_hour_results <- list()
    daily_results <- list()
    j <- 0L
    for (p in settings$TailProbabilities) {
      for (direction in c("PositiveSpreadLoss", "NegativeSpreadLoss")) {
        j <- j + 1L
        r <- construct_risk_records(a, p, direction)
        summaries[[j]] <- risk_evaluation(r, c("Exposure", "TailProbability"))
        pair_hour_results[[j]] <-
          risk_evaluation(r, c("Exposure", "TailProbability", "PairID", "Pair", "PH"))
        daily_results[[j]] <- r[,
          .(
            EligibleObservations = .N,
            QuantileLoss = sum(QuantileLoss),
            FZScore = sum(FZScore),
            FZScore25 = sum(FZScore25),
            FZScore250 = sum(FZScore250),
            VaRResidual = sum(VaRResidual),
            ESResidual = sum(ESResidual)
          ),
          by = .(Date, Exposure, TailProbability)
        ]
        rm(r)
      }
    }
    route_risk_summary_list[[i]] <- rbindlist(summaries)
    route_risk_pair_hour_list[[i]] <- rbindlist(pair_hour_results)
    route_risk_daily_list[[i]] <- rbindlist(daily_results)
    for (column in c("Framework", "Scheme", "Dimension", "Route", "EvaluationID")) {
      route_risk_summary_list[[i]][, (column) := definition[[column]][1L]]
      route_risk_pair_hour_list[[i]][, (column) := definition[[column]][1L]]
      route_risk_daily_list[[i]][, (column) := definition[[column]][1L]]
    }
    cat(
      sprintf(
        "[%02d/56] %s | Risk evaluation completed\n",
        i,
        definition$EvaluationID
      )
    )
    flush.console()
    rm(a, summaries, pair_hour_results, daily_results)
  }

  route_risk_summary <- rbindlist(route_risk_summary_list)
  route_risk_pair_hour <- rbindlist(route_risk_pair_hour_list)
  route_risk_daily <- rbindlist(route_risk_daily_list)

  rm(route_risk_summary_list, route_risk_pair_hour_list, route_risk_daily_list)
  invisible(gc())
  stopifnot(
    nrow(route_risk_summary) == 56L * 6L,
    nrow(route_risk_pair_hour) == 56L * 6L * 120L,
    nrow(route_risk_daily) == 56L * 6L * 310L
  )
  write_table(route_risk_summary, "21_AllDependenceRouteRiskEvaluation")
  write_table(route_risk_pair_hour, "22_PairHourDependenceRouteRiskEvaluation")

  announce("All 56 indirect risk forecasting configurations evaluated.")


################################################################################
# 16. MATCHED RISK FORECAST COMPARISONS
################################################################################

################################################################################
# 16.1 Paired Loss Differences
################################################################################

  # Match each pair, hour and date. Subtract the alternative loss from the
  # baseline loss, so a positive difference favours the alternative.
  compare_risk_forecasts <- function(
      baseline,
      alternative,
      label,
      framework,
      scheme
  ) {
    summaries <- list()
    market_summaries <- list()
    model_summaries <- list()
    daily_summaries <- list()
    counter <- 0L
    for (p in settings$TailProbabilities) {
      for (direction in c("PositiveSpreadLoss", "NegativeSpreadLoss")) {
        counter <- counter + 1L
        a <- construct_risk_records(baseline, p, direction)
        b <- construct_risk_records(alternative, p, direction)
        keep <- c(
          "PairID",
          "Pair",
          "PH",
          "Date",
          "Loss",
          "QuantileLoss",
          "FZScore",
          "FZScore25",
          "FZScore250"
        )

        matched <- merge(
          a[, ..keep],
          b[, ..keep],
          by = c("PairID", "Pair", "PH", "Date"),
          suffixes = c("_Baseline", "_Alternative"),
          all = FALSE,
          sort = FALSE
        )
        stopifnot(
          nrow(matched) == nrow(a),
          nrow(matched) == nrow(b),
          max(
            abs(matched$Loss_Baseline - matched$Loss_Alternative)
          ) <= settings$Tolerance
        )

        matched[,
          QuantileLossImprovement := QuantileLoss_Baseline - QuantileLoss_Alternative
        ]
        matched[, FZScoreImprovement := FZScore_Baseline - FZScore_Alternative]
        matched[, FZScore25Improvement := FZScore25_Baseline - FZScore25_Alternative]
        matched[, FZScore250Improvement := FZScore250_Baseline - FZScore250_Alternative]

        model_results <- matched[,
          .(
            Observations = .N,
            BaselineQuantileLoss = mean(QuantileLoss_Baseline),
            AlternativeQuantileLoss = mean(QuantileLoss_Alternative),
            MeanQuantileLossImprovement = mean(QuantileLossImprovement),
            BaselineFZScore = mean(FZScore_Baseline),
            AlternativeFZScore = mean(FZScore_Alternative),
            MeanFZScoreImprovement = mean(FZScoreImprovement),
            MeanFZScore25Improvement = mean(FZScore25Improvement),
            MeanFZScore250Improvement = mean(FZScore250Improvement)
          ),
          by = .(PairID, Pair, PH)
        ]
        summaries[[counter]] <-
          model_results[,
            .(
              ComparedModels = .N,
              Observations = sum(Observations),
              BaselineQuantileLoss =
                weighted.mean(BaselineQuantileLoss, Observations),
              AlternativeQuantileLoss =
                weighted.mean(AlternativeQuantileLoss, Observations),
              MeanQuantileLossImprovement =
                weighted.mean(MeanQuantileLossImprovement, Observations),
              BaselineFZScore = weighted.mean(BaselineFZScore, Observations),
              AlternativeFZScore = weighted.mean(AlternativeFZScore, Observations),
              MeanFZScoreImprovement =
                weighted.mean(MeanFZScoreImprovement, Observations),
              MeanFZScore25Improvement =
                weighted.mean(MeanFZScore25Improvement, Observations),
              MeanFZScore250Improvement =
                weighted.mean(MeanFZScore250Improvement, Observations),
              ImprovedQuantileModels =
                count_improvements(MeanQuantileLossImprovement),
              ImprovedFZModels = count_improvements(MeanFZScoreImprovement)
            )
          ]
        market_summaries[[counter]] <-
          model_results[,
            .(
              ComparedModels = .N,
              Observations = sum(Observations),
              MeanQuantileLossImprovement =
                weighted.mean(MeanQuantileLossImprovement, Observations),
              MeanFZScoreImprovement =
                weighted.mean(MeanFZScoreImprovement, Observations),
              ImprovedQuantileModels =
                count_improvements(MeanQuantileLossImprovement),
              ImprovedFZModels = count_improvements(MeanFZScoreImprovement)
            ),
            by = Pair
          ]
        model_summaries[[counter]] <- model_results
        daily_summaries[[counter]] <- matched[,
          .(
            EligibleObservations = .N,
            QuantileLossImprovement = sum(QuantileLossImprovement),
            FZScoreImprovement = sum(FZScoreImprovement),
            FZScore25Improvement = sum(FZScore25Improvement),
            FZScore250Improvement = sum(FZScore250Improvement)
          ),
          by = Date
        ]
        for (
          nm in c(
            "summaries",
            "market_summaries",
            "model_summaries",
            "daily_summaries"
          )
        ) {
          object <- get(nm)
          object[[counter]][, Exposure := direction]
          object[[counter]][, TailProbability := p]
          assign(nm, object)
        }
      }
    }
    result <- list(
      Summary = rbindlist(summaries),
      Market = rbindlist(market_summaries),
      Models = rbindlist(model_summaries),
      Daily = rbindlist(daily_summaries)
    )
    for (nm in names(result)) {
      result[[nm]][, Comparison := label]
      result[[nm]][, Framework := framework]
      result[[nm]][, Scheme := scheme]
    }
    result$Summary[,
      QuantileLossImprovementPercent :=
        100 * safe_ratio(MeanQuantileLossImprovement, BaselineQuantileLoss)
    ]
    result
  }

################################################################################
# 16.2 GAS and BIC-Selected Static Copulas
################################################################################

  # The preferred static model may differ from GAS in family or rotation.
  primary_gas <- indirect_forecasts[
    PrimarySelected == TRUE & Dimension == 2L & Type == "GAS" & BacktestEligible == 1
  ]
  gas_pairs <- unique(primary_gas$PairID)
  stopifnot(length(gas_pairs) == 39L)
  static_primary <- get_route_forecasts("BIC", "Fixed", 2L, "StaticBIC")
  matched_static <- static_primary[PairID %in% gas_pairs]

  gas_risk_comparison <- compare_risk_forecasts(
    matched_static,
    primary_gas,
    "PrimaryGAS39_vs_StaticBIC",
    "BIC",
    "Fixed"
  )
  stopifnot(all(gas_risk_comparison$Summary$ComparedModels == 39L))
  write_table(gas_risk_comparison$Summary, "23_PrimaryGASRiskComparison")
  write_table(gas_risk_comparison$Models, "24_PrimaryGASRiskComparisonByModel")

  announce("Primary GAS versus static risk forecasting: COMPLETED")

################################################################################
# 16.3 GAS and Static Copulas of the Same Family and Rotation
################################################################################

  # Use the matches from Script 12. The comparison holds the family and
  # rotation fixed while each model retains its own estimates.
  available_static <- same_family_audit[!is.na(SelectedStaticForecastID)]
  stopifnot(nrow(available_static) == 30L)
  same_family_static <- indirect_forecasts[
    ForecastID %in% available_static$SelectedStaticForecastID & BacktestEligible == 1
  ]
  same_family_gas <- primary_gas[PairID %in% available_static$PairID]
  stopifnot(
    uniqueN(same_family_static$PairID) == 30L,
    uniqueN(same_family_gas$PairID) == 30L
  )

  same_family_risk <- compare_risk_forecasts(
    same_family_static,
    same_family_gas,
    "PrimaryGAS30_vs_SameFamilyStatic",
    "BIC",
    "Fixed"
  )
  write_table(same_family_risk$Summary, "25_SameFamilyGASRiskComparison")
  write_table(same_family_risk$Models, "26_SameFamilyGASRiskComparisonByModel")

################################################################################
# 16.4 Sensitivity to the Recovered BE-DE Forecasts
################################################################################

  # Keep BE-DE at PH17 in the main results. Omit it here to measure its
  # influence on the comparison.
  gas_recovery_excluded <- compare_risk_forecasts(
    matched_static[PairID != settings$RecoveryPairID],
    primary_gas[PairID != settings$RecoveryPairID],
    "PrimaryGAS38_ExPostRecoveryExclusion",
    "BIC",
    "Fixed"
  )

  gas_recovered_only <- compare_risk_forecasts(
    matched_static[PairID == settings$RecoveryPairID],
    primary_gas[PairID == settings$RecoveryPairID],
    "RecoveredGASModelOnly",
    "BIC",
    "Fixed"
  )

  gas_risk_sensitivity <- rbindlist(
    list(
      gas_risk_comparison$Summary,
      gas_recovery_excluded$Summary,
      gas_recovered_only$Summary
    )
  )
  write_table(gas_risk_sensitivity, "27_GASRiskRecoverySensitivity")

################################################################################
# 16.5 Comparisons across Dependence Models
################################################################################

  dependence_risk_results <- list()
  counter <- 0L

  for (framework in c("BIC", "AIC")) {
    for (scheme in c("Fixed", "Adaptive")) {
      biv_final <- get_route_forecasts(framework, scheme, 2L, "FinalBIC")
      biv_static <- get_route_forecasts(framework, scheme, 2L, "StaticBIC")
      biv_independence <- get_route_forecasts(framework, scheme, 2L, "Independence")
      biv_gaussian <- get_route_forecasts(framework, scheme, 2L, "Gaussian")
      biv_student <- get_route_forecasts(framework, scheme, 2L, "StudentT")
      mv_final <- get_route_forecasts(framework, scheme, 6L, "FinalBIC")
      mv_independence <- get_route_forecasts(framework, scheme, 6L, "Independence")
      mv_gaussian <- get_route_forecasts(framework, scheme, 6L, "Gaussian")
      mv_student <- get_route_forecasts(framework, scheme, 6L, "StudentT")
      specifications <- list(
        list(
          Baseline = biv_static,
          Alternative = biv_final,
          Label = "BivariateFinalBIC_vs_StaticBIC"
        ),
        list(
          Baseline = biv_independence,
          Alternative = biv_final,
          Label = "BivariateFinalBIC_vs_Independence"
        ),
        list(
          Baseline = biv_independence,
          Alternative = biv_gaussian,
          Label = "BivariateGaussian_vs_Independence"
        ),
        list(
          Baseline = biv_gaussian,
          Alternative = biv_student,
          Label = "BivariateStudentT_vs_Gaussian"
        ),
        list(
          Baseline = mv_independence,
          Alternative = mv_final,
          Label = "MultivariateFinalBIC_vs_Independence"
        ),
        list(
          Baseline = mv_independence,
          Alternative = mv_gaussian,
          Label = "MultivariateGaussian_vs_Independence"
        ),
        list(
          Baseline = mv_gaussian,
          Alternative = mv_student,
          Label = "MultivariateStudentT_vs_Gaussian"
        ),
        list(
          Baseline = mv_final,
          Alternative = biv_final,
          Label = "Bivariate_vs_Multivariate"
        )
      )
      for (spec in specifications) {
        counter <- counter + 1L
        dependence_risk_results[[counter]] <-
          compare_risk_forecasts(
            spec$Baseline,
            spec$Alternative,
            spec$Label,
            framework,
            scheme
          )
        cat(
          sprintf(
            "[%02d/32] %s | %s | %s | Completed\n",
            counter,
            framework,
            scheme,
            spec$Label
          )
        )
        flush.console()
      }
      rm(
        biv_final,
        biv_static,
        biv_independence,
        biv_gaussian,
        biv_student,
        mv_final,
        mv_independence,
        mv_gaussian,
        mv_student,
        specifications,
        spec
      )
      invisible(gc())
    }
  }

  combine_comparison_component <- function(results, component) {
    rbindlist(
      lapply(
        results,
        function(x) {
          x[[component]]
        }
      )
    )
  }

  dependence_risk_summary <-
    combine_comparison_component(dependence_risk_results, "Summary")
  dependence_risk_market <-
    combine_comparison_component(dependence_risk_results, "Market")
  dependence_risk_models <-
    combine_comparison_component(dependence_risk_results, "Models")
  dependence_risk_daily <-
    combine_comparison_component(dependence_risk_results, "Daily")

  rm(dependence_risk_results)
  invisible(gc())
  stopifnot(
    counter == 32L,
    nrow(dependence_risk_summary) == 32L * 6L,
    nrow(dependence_risk_models) == 32L * 6L * 120L,
    nrow(dependence_risk_daily) == 32L * 6L * 310L
  )
  write_table(dependence_risk_summary, "28_MatchedDependenceRiskComparisons")
  write_table(dependence_risk_market, "29_MarketDependenceRiskComparisons")
  write_table(dependence_risk_models, "30_PairHourDependenceRiskComparisons")

  announce("Complete matched dependence risk comparisons: PASSED")

################################################################################
# 16.6 Direct and Indirect Spread Forecasts
################################################################################

  direct_indirect_specifications <- list(
    list(
      Baseline = "DirectBICFixed",
      Alternative = "IndirectBivariateBICFixed",
      Label = "BivariateFixed_vs_DirectFixed",
      Scheme = "Fixed"
    ),
    list(
      Baseline = "DirectBICFixed",
      Alternative = "IndirectMultivariateBICFixed",
      Label = "MultivariateFixed_vs_DirectFixed",
      Scheme = "Fixed"
    ),
    list(
      Baseline = "DirectBICAdaptive",
      Alternative = "IndirectBivariateBICAdaptive",
      Label = "BivariateAdaptive_vs_DirectAdaptive",
      Scheme = "Adaptive"
    ),
    list(
      Baseline = "DirectBICAdaptive",
      Alternative = "IndirectMultivariateBICAdaptive",
      Label = "MultivariateAdaptive_vs_DirectAdaptive",
      Scheme = "Adaptive"
    )
  )

  direct_indirect_risk_results <- list()

  for (i in seq_along(direct_indirect_specifications)) {
    spec <- direct_indirect_specifications[[i]]
    baseline_name <- spec$Baseline
    alternative_name <- spec$Alternative
    direct_indirect_risk_results[[i]] <-
      compare_risk_forecasts(
        eligible_risk_benchmarks[Benchmark == baseline_name],
        eligible_risk_benchmarks[Benchmark == alternative_name],
        spec$Label,
        "BIC",
        spec$Scheme
      )
  }

  direct_indirect_risk_summary <-
    combine_comparison_component(direct_indirect_risk_results, "Summary")
  direct_indirect_risk_market <-
    combine_comparison_component(direct_indirect_risk_results, "Market")
  direct_indirect_risk_models <-
    combine_comparison_component(direct_indirect_risk_results, "Models")
  direct_indirect_risk_daily <-
    combine_comparison_component(direct_indirect_risk_results, "Daily")

  rm(direct_indirect_risk_results)
  write_table(direct_indirect_risk_summary, "31_DirectIndirectVaRESComparison")
  write_table(direct_indirect_risk_market, "32_MarketDirectIndirectVaRESComparison")
  write_table(direct_indirect_risk_models, "33_PairHourDirectIndirectVaRESComparison")

  cat("\nMATCHED DIRECT VERSUS INDIRECT RISK PERFORMANCE\n")

  print(
    direct_indirect_risk_summary[
      TailProbability %in% c(0.05, 0.01),
      .(
        Comparison,
        Exposure,
        TailProbability,
        QuantileLossImprovementPercent,
        MeanFZScoreImprovement,
        ImprovedQuantileModels,
        ImprovedFZModels
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 16.7 Fixed and Weekly Estimation
################################################################################

  # Changing the estimation scheme changes both the window length and the
  # frequency of coefficient updates.
  weekly_pairs <- data.table(
    Model = c("Direct", "Bivariate", "Multivariate"),
    Fixed = c("DirectBICFixed", "IndirectBivariateBICFixed",
              "IndirectMultivariateBICFixed"),
    Weekly = c("DirectBICAdaptive", "IndirectBivariateBICAdaptive",
               "IndirectMultivariateBICAdaptive")
  )
  weekly_pairs[, Comparison := paste0(Model, "Weekly_vs_Fixed")]

  weekly_results <- lapply(seq_len(nrow(weekly_pairs)), function(k) {
    fixed_id <- weekly_pairs$Fixed[k]
    weekly_id <- weekly_pairs$Weekly[k]
    compare_risk_forecasts(
      eligible_risk_benchmarks[Benchmark == fixed_id],
      eligible_risk_benchmarks[Benchmark == weekly_id],
      weekly_pairs$Comparison[k],
      "BIC",
      "Weekly_vs_Fixed"
    )
  })

################################################################################
# 16.8 Weekly GAS and Static Forecasts
################################################################################

  # Retain the original BIC selections when changing the margins.
  weekly_final <- get_route_forecasts("BIC", "Adaptive", 2L, "FinalBIC")
  weekly_selected <- weekly_final[Type == "GAS"]
  weekly_static <- get_route_forecasts("BIC", "Adaptive", 2L, "StaticBIC")
  fixed_index <- match(primary_gas$PairID, gas_selection$PairID)
  weekly_index <- match(weekly_selected$PairID, gas_selection$PairID)
  stopifnot(
    setequal(gas_pairs, gas_selection$PairID),
    setequal(weekly_selected$PairID, gas_pairs),
    all(primary_gas$ModelID == gas_selection$FixedModel[fixed_index]),
    all(primary_gas$FamilyCode == gas_selection$FixedFamily[fixed_index]),
    all(weekly_selected$ModelID == gas_selection$WeeklyModel[weekly_index]),
    all(weekly_selected$FamilyCode == gas_selection$WeeklyFamily[weekly_index]),
    all(weekly_static$Type == "Static")
  )
  family_map <- unique(same_family_static[, .(PairID, ModelID, FamilyCode)])
  weekly_counterparts <- indirect_forecasts[
    Framework == "BIC" & Scheme == "Adaptive" &
      Dimension == 2L & Type == "Static" & BacktestEligible == 1 &
      ModelID %in% family_map$ModelID
  ]
  family_index <- match(weekly_counterparts$PairID, family_map$PairID)
  stopifnot(
    nrow(family_map) == 30L,
    !anyDuplicated(family_map$PairID),
    setequal(weekly_counterparts$PairID, available_static$PairID),
    all(weekly_counterparts$ModelID == family_map$ModelID[family_index]),
    all(weekly_counterparts$FamilyCode == family_map$FamilyCode[family_index]),
    all(family_map$FamilyCode ==
          gas_selection$WeeklyFamily[match(family_map$PairID, gas_selection$PairID)])
  )
  weekly_results[[4L]] <- compare_risk_forecasts(
    weekly_static[PairID %in% gas_pairs],
    weekly_selected,
    "WeeklyGAS39_vs_StaticBIC",
    "BIC",
    "Adaptive"
  )
  weekly_results[[5L]] <- compare_risk_forecasts(
    weekly_counterparts,
    weekly_selected[PairID %in% family_map$PairID],
    "WeeklyGAS30_vs_SameFamilyStatic",
    "BIC",
    "Adaptive"
  )
  weekly_summary <- combine_comparison_component(weekly_results, "Summary")
  weekly_market <- combine_comparison_component(weekly_results, "Market")
  weekly_models <- combine_comparison_component(weekly_results, "Models")
  weekly_daily <- combine_comparison_component(weekly_results, "Daily")
  stopifnot(
    nrow(weekly_summary) == 30L,
    nrow(weekly_models) == (3L * 120L + 39L + 30L) * 6L,
    all(weekly_results[[4L]]$Summary$ComparedModels == 39L),
    all(weekly_results[[5L]]$Summary$ComparedModels == 30L),
    all(weekly_summary[Scheme == "Weekly_vs_Fixed", Observations] ==
          settings$ExpectedEligibleObservations)
  )
  write_table(gas_selection, "33a_WeeklyGASSelectionAudit")
  write_table(weekly_summary, "33b_WeeklyRiskComparisons")
  write_table(weekly_market, "33c_WeeklyRiskByMarket")
  write_table(weekly_models, "33d_WeeklyRiskByPairHour")

  rm(weekly_results, weekly_final, weekly_selected, weekly_static, weekly_counterparts)
  invisible(gc())

  announce("Weekly risk comparisons completed on matched observations.")

################################################################################
# 16.9 Contribution of the 39 GAS Selections
################################################################################

  # For the other 81 series, joint BIC and static BIC give the same forecast.
  gas_contribution <- merge(
    dependence_risk_summary[
      Framework == "BIC" & Scheme == "Adaptive" &
        Comparison == "BivariateFinalBIC_vs_StaticBIC",
      .(Exposure, TailProbability, FullModels = ComparedModels,
        FullN = Observations, FullQLGain = MeanQuantileLossImprovement,
        FullFZGain = MeanFZScoreImprovement)
    ],
    weekly_summary[
      Comparison == "WeeklyGAS39_vs_StaticBIC",
      .(Exposure, TailProbability, GASModels = ComparedModels,
        GASN = Observations, GASQLGain = MeanQuantileLossImprovement,
        GASFZGain = MeanFZScoreImprovement)
    ],
    by = c("Exposure", "TailProbability"),
    all = TRUE
  )

  stopifnot(
    nrow(gas_contribution) == 6L,
    all(gas_contribution$FullModels == 120L),
    all(gas_contribution$GASModels == 39L)
  )
  gas_contribution[, ReconstructedQLGain := GASQLGain * GASN / FullN]
  gas_contribution[, ReconstructedFZGain := GASFZGain * GASN / FullN]
  assert_numeric_equal(
    gas_contribution$FullQLGain, gas_contribution$ReconstructedQLGain,
    "Weekly GAS quantile loss contribution"
  )
  assert_numeric_equal(
    gas_contribution$FullFZGain, gas_contribution$ReconstructedFZGain,
    "Weekly GAS joint score contribution"
  )
  write_table(gas_contribution, "33e_WeeklyGASContribution")


################################################################################
# 17. SENSITIVITY ANALYSIS
################################################################################

################################################################################
# 17.1 Monthly Risk Forecast Performance
################################################################################

  risk_records[, ForecastMonth := format(Date, "%Y-%m")]

  monthly_risk_evaluation <- risk_evaluation(
    risk_records,
    c("Benchmark", "Exposure", "TailProbability", "ForecastMonth")
  )
  stopifnot(nrow(monthly_risk_evaluation) == 8L * 6L * 11L)
  write_table(monthly_risk_evaluation, "34_MonthlyRiskForecastEvaluation")

################################################################################
# 17.2 Sensitivity to BE-DE at PH17
################################################################################

  risk_recovery_sensitivity <- rbindlist(
    list(
      risk_overall[,
        .(
          Benchmark,
          Exposure,
          TailProbability,
          Observations,
          MeanQuantileLoss,
          MeanFZScore,
          MeanESResidual,
          Sample = "FullSample"
        )
      ],
      risk_records[
        PairID != settings$RecoveryPairID,
        .(
          Observations = .N,
          MeanQuantileLoss = mean(QuantileLoss),
          MeanFZScore = mean(FZScore),
          MeanESResidual = mean(ESResidual),
          Sample = "ExcludingRecoveredPair"
        ),
        by = .(Benchmark, Exposure, TailProbability)
      ],
      risk_records[
        PairID == settings$RecoveryPairID,
        .(
          Observations = .N,
          MeanQuantileLoss = mean(QuantileLoss),
          MeanFZScore = mean(FZScore),
          MeanESResidual = mean(ESResidual),
          Sample = "RecoveredPairOnly"
        ),
        by = .(Benchmark, Exposure, TailProbability)
      ]
    ),
    use.names = TRUE
  )

  write_table(risk_recovery_sensitivity, "35_RiskForecastRecoveryPairSensitivity")

################################################################################
# 17.3 Expected Exceptions and Sample Size
################################################################################

  backtest_power_summary <- var_backtests[,
    .(
      MarketHourModels = .N,
      MeanExpectedViolations = mean(ExpectedViolations),
      MinimumExpectedViolations = min(ExpectedViolations),
      MaximumExpectedViolations = max(ExpectedViolations),
      SparseExpectedViolationModels = sum(SparseExpectedViolations),
      ZeroViolationModels = sum(Violations == 0L),
      UnidentifiedIndependenceTests = sum(!IndependenceIdentified),
      UnavailableDQTests = sum(!is.finite(DQPValue))
    ),
    by = .(Benchmark, Exposure, TailProbability)
  ]

  write_table(backtest_power_summary, "36_BacktestFiniteSampleLimitations")
  risk_records[, Block := block_id[match(Date, forecast_dates)]]

################################################################################
# 17.4 Risk Forecasts by Weekly Refit Block
################################################################################

  weekly_risk <- risk_evaluation(
    risk_records,
    c("Benchmark", "Exposure", "TailProbability", "Block")
  )
  weekly_risk[, Week := weekly_schedule$Week[Block]]
  weekly_risk[, DeliveryDays := weekly_schedule$ForecastObservations[Block]]
  weekly_reconstruction <- weekly_risk[,
    .(
      Blocks = uniqueN(Block),
      Observations = sum(Observations),
      Hits = sum(RandomizedViolations),
      QL = weighted.mean(MeanQuantileLoss, Observations),
      FZ = weighted.mean(MeanFZScore, Observations)
    ),
    by = .(Benchmark, Exposure, TailProbability)
  ]
  weekly_reconstruction <- merge(
    weekly_reconstruction,
    risk_overall[, .(Benchmark, Exposure, TailProbability, RandomizedViolations,
                     MeanQuantileLoss, MeanFZScore)],
    by = c("Benchmark", "Exposure", "TailProbability"),
    all = TRUE
  )
  stopifnot(
    nrow(weekly_risk) == 2160L,
    nrow(weekly_reconstruction) == 48L,
    all(weekly_reconstruction$Blocks == 45L),
    all(weekly_reconstruction$Observations == settings$ExpectedEligibleObservations),
    all(weekly_reconstruction$Hits == weekly_reconstruction$RandomizedViolations)
  )
  assert_numeric_equal(weekly_reconstruction$QL, weekly_reconstruction$MeanQuantileLoss,
                       "Block quantile loss aggregation")
  assert_numeric_equal(weekly_reconstruction$FZ, weekly_reconstruction$MeanFZScore,
                       "Block FZ aggregation")

  block_comparisons <- rbindlist(lapply(seq_len(nrow(weekly_pairs)), function(k) {
    fixed_id <- weekly_pairs$Fixed[k]
    weekly_id <- weekly_pairs$Weekly[k]
    matched <- merge(
      weekly_risk[Benchmark == fixed_id],
      weekly_risk[Benchmark == weekly_id],
      by = c("Exposure", "TailProbability", "Block", "Week", "DeliveryDays"),
      all = TRUE,
      suffixes = c("Fixed", "Weekly")
    )
    stopifnot(
      nrow(matched) == 45L * 6L,
      all(matched$ObservationsFixed == matched$ObservationsWeekly)
    )
    matched[,
      .(
        Model = weekly_pairs$Model[k],
        Comparison = weekly_pairs$Comparison[k],
        Exposure, TailProbability, Block, Week, DeliveryDays,
        Observations = ObservationsFixed,
        FixedRate = RandomizedViolationFrequencyFixed,
        WeeklyRate = RandomizedViolationFrequencyWeekly,
        FixedQL = MeanQuantileLossFixed,
        WeeklyQL = MeanQuantileLossWeekly,
        QLGain = MeanQuantileLossFixed - MeanQuantileLossWeekly,
        FZGain = MeanFZScoreFixed - MeanFZScoreWeekly
      )
    ]
  }))

  write_table(weekly_risk, "36a_RiskByRefitBlock")
  write_table(weekly_reconstruction, "36b_WeeklyScoreReconstruction")
  write_table(block_comparisons, "36c_WeeklyVsFixedByBlock")

################################################################################
# 17.5 Comparisons after Unsuccessful Refits
################################################################################

  # Compare forecasts within each subset. These subsets can overlap.
  fallback_fields <- c("DirectFallback", "PairFallback", "AnySixFallback")

  fallback_risk <- rbindlist(lapply(seq_len(nrow(weekly_pairs)), function(k) {
    ids <- c(weekly_pairs$Fixed[k], weekly_pairs$Weekly[k])
    flag <- fallback_fields[k]
    status <- fallback_exposure[, .(PairID, Date, Fallback = get(flag))]
    panel <- risk_records[
      Benchmark %in% ids,
      .(PairID, Date, Benchmark, Exposure, TailProbability,
        RandomizedHit, QuantileLoss, FZScore, ESResidual)
    ]
    panel[status, on = .(PairID, Date), Fallback := i.Fallback]
    stopifnot(
      nrow(panel) == 12L * settings$ExpectedEligibleObservations,
      !anyNA(panel$Fallback),
      sum(panel$Fallback) == 12L * sum(status$Fallback)
    )
    panel[,
      .(
        Model = weekly_pairs$Model[k],
        FallbackDefinition = flag,
        Observations = .N,
        ExpectedViolations = .N * TailProbability[1L],
        Violations = sum(RandomizedHit),
        Rate = mean(RandomizedHit),
        QL = mean(QuantileLoss),
        FZ = mean(FZScore),
        MeanESResidual = mean(ESResidual)
      ),
      by = .(Benchmark, Exposure, TailProbability, Fallback)
    ]
  }))

  fallback_check <- fallback_risk[
    , .(Benchmarks = .N, Matched = uniqueN(Observations) == 1L),
    by = .(Model, Exposure, TailProbability, Fallback)
  ]
  stopifnot(all(fallback_check$Benchmarks == 2L), all(fallback_check$Matched))
  setorder(fallback_risk, Model, Exposure, -TailProbability, Fallback, Benchmark)
  write_table(fallback_risk, "36d_MatchedWeeklyFallbackRisk")

  announce("Risk scores reconstructed from all 45 refit blocks.")


################################################################################
# 18. DAILY LOSSES FOR STATISTICAL INFERENCE
################################################################################

################################################################################
# 18.1 Daily Benchmark Losses
################################################################################

  # Keep all five spreads and all eligible hours together by delivery date.
  risk_loss_metrics <- c("QuantileLoss", "FZScore", "FZScore25", "FZScore250")

  benchmark_daily_risk_losses <- risk_records[,
    c(list(EligibleObservations = .N), lapply(.SD, sum)),
    by = .(Benchmark, Exposure, TailProbability, Date),
    .SDcols = risk_loss_metrics
  ]

  stopifnot(nrow(benchmark_daily_risk_losses) == 8L * 6L * 310L)

  for (metric in risk_loss_metrics) {
    new_column <- paste0(metric, "DailyMean")
    benchmark_daily_risk_losses[, (new_column) := get(metric) / EligibleObservations]
  }

  write_table(benchmark_daily_risk_losses, "37_DailyBenchmarkRiskLosses")

################################################################################
# 18.2 Pairwise Benchmark Comparisons
################################################################################

  # Eight benchmarks give 28 distinct pairs for each direction and level.
  benchmark_pairs <- combn(benchmark_names, 2L, simplify = FALSE)
  benchmark_pairwise_daily <- list()

  for (i in seq_along(benchmark_pairs)) {
    baseline_name <- benchmark_pairs[[i]][1L]
    alternative_name <- benchmark_pairs[[i]][2L]
    a <- benchmark_daily_risk_losses[Benchmark == baseline_name]
    b <- benchmark_daily_risk_losses[Benchmark == alternative_name]
    a[, Benchmark := NULL]
    b[, Benchmark := NULL]
    matched <- merge(
      a,
      b,
      by = c("Exposure", "TailProbability", "Date"),
      suffixes = c("_Baseline", "_Alternative")
    )
    stopifnot(
      nrow(matched) == 6L * 310L,
      all(
        matched$EligibleObservations_Baseline ==
          matched$EligibleObservations_Alternative
      )
    )
    result <- matched[,
      .(
        Date,
        Exposure,
        TailProbability,
        EligibleObservations = EligibleObservations_Baseline
      )
    ]
    for (metric in risk_loss_metrics) {
      baseline_column <- paste0(metric, "_Baseline")
      alternative_column <- paste0(metric, "_Alternative")
      improvement_column <- paste0(metric, "Improvement")
      result[,
        (improvement_column) :=
          matched[[baseline_column]] - matched[[alternative_column]]
      ]
    }
    result[, Comparison := paste0(alternative_name, "_vs_", baseline_name)]
    result[, Framework := "BenchmarkComparison"]
    result[, Scheme := "Matched"]
    benchmark_pairwise_daily[[i]] <- result
  }

  benchmark_pairwise_daily <- rbindlist(benchmark_pairwise_daily)
  stopifnot(nrow(benchmark_pairwise_daily) == 28L * 6L * 310L)

################################################################################
# 18.3 Daily Loss Differences
################################################################################

  benchmark_pairwise_daily[, ComparisonFamily := "AllBenchmarkPairs"]
  dependence_risk_daily[, ComparisonFamily := "DependenceSpecification"]
  direct_indirect_risk_daily[, ComparisonFamily := "MatchedDirectIndirect"]
  gas_risk_daily <- copy(gas_risk_comparison$Daily)
  gas_risk_daily[, ComparisonFamily := "PrimaryGAS"]
  same_family_risk_daily <- copy(same_family_risk$Daily)
  same_family_risk_daily[, ComparisonFamily := "SameFamilyGAS"]
  gas_recovery_daily <- copy(gas_recovery_excluded$Daily)
  gas_recovery_daily[, ComparisonFamily := "ExPostGASRecoverySensitivity"]

  daily_risk_inference <- rbindlist(
    list(
      benchmark_pairwise_daily,
      dependence_risk_daily,
      direct_indirect_risk_daily,
      gas_risk_daily,
      same_family_risk_daily,
      gas_recovery_daily
    ),
    use.names = TRUE
  )

  for (metric in risk_loss_metrics) {
    column <- paste0(metric, "Improvement")
    new_column <- paste0(column, "DailyMean")
    daily_risk_inference[, (new_column) := get(column) / EligibleObservations]
  }

  setorder(
    daily_risk_inference,
    ComparisonFamily,
    Comparison,
    Framework,
    Scheme,
    Exposure,
    TailProbability,
    Date
  )

  risk_inference_audit <- daily_risk_inference[,
    .(
      Days = .N,
      UniqueDates = uniqueN(Date),
      EligibleObservations = sum(EligibleObservations),
      MinimumDailyObservations = min(EligibleObservations),
      AllDatesPresent = setequal(Date, forecast_dates)
    ),
    by = .(ComparisonFamily, Comparison, Framework, Scheme, Exposure, TailProbability)
  ]

  expected_inference_series <- (28L + 32L + 4L + 1L + 1L + 1L) * 6L

  stopifnot(
    expected_inference_series == 402L,
    nrow(risk_inference_audit) == expected_inference_series,
    all(risk_inference_audit$Days == 310L),
    all(risk_inference_audit$UniqueDates == 310L),
    all(risk_inference_audit$AllDatesPresent),
    all(risk_inference_audit$MinimumDailyObservations > 0)
  )

  write_table(daily_risk_inference, "38_DailyRiskForecastInferenceInputs")
  write_table(risk_inference_audit, "39_RiskInferenceInputValidation")

################################################################################
# 18.4 Additional Weekly Comparisons
################################################################################

  # Keep the 30 additional comparisons separate from the 402 original
  # series. Both sets contain daily losses, including for weekly refits.
  weekly_daily[, ComparisonFamily := ifelse(
    Scheme == "Weekly_vs_Fixed", "WeeklyRefit", "WeeklyGAS"
  )]

  for (metric in risk_loss_metrics) {
    column <- paste0(metric, "Improvement")
    daily_name <- paste0(column, "DailyMean")
    weekly_daily[, (daily_name) := get(column) / EligibleObservations]
  }
  setorder(weekly_daily, Comparison, Exposure, TailProbability, Date)

  weekly_inference_audit <- weekly_daily[,
    .(
      Days = .N,
      AllDatesPresent = setequal(Date, forecast_dates),
      MinCount = min(EligibleObservations),
      TotalCount = sum(EligibleObservations),
      QLGain = sum(QuantileLossImprovement) / sum(EligibleObservations),
      FZGain = sum(FZScoreImprovement) / sum(EligibleObservations)
    ),
    by = .(Comparison, Exposure, TailProbability)
  ]
  weekly_inference_audit <- merge(
    weekly_inference_audit,
    weekly_summary[, .(Comparison, Exposure, TailProbability, Observations,
                       MeanQuantileLossImprovement, MeanFZScoreImprovement)],
    by = c("Comparison", "Exposure", "TailProbability"),
    all = TRUE
  )
  stopifnot(
    nrow(weekly_inference_audit) == 30L,
    nrow(weekly_daily) == n_test * 30L,
    all(weekly_inference_audit$Days == n_test),
    all(weekly_inference_audit$AllDatesPresent),
    all(weekly_inference_audit$MinCount > 0),
    all(weekly_inference_audit$TotalCount == weekly_inference_audit$Observations)
  )
  assert_numeric_equal(
    weekly_inference_audit$QLGain,
    weekly_inference_audit$MeanQuantileLossImprovement,
    "Daily quantile loss differences"
  )
  assert_numeric_equal(
    weekly_inference_audit$FZGain,
    weekly_inference_audit$MeanFZScoreImprovement,
    "Daily joint score differences"
  )
  write_table(weekly_daily, "39a_WeeklyDailyRiskDifferences")
  write_table(weekly_inference_audit, "39b_WeeklyDailyRiskValidation")

################################################################################
# 18.5 Loss Matrices for the Model Confidence Set
################################################################################

  # Align benchmark losses by delivery date for the tests in Script 16.
  risk_loss_matrices <- list()
  route_risk_loss_matrices <- list()

  for (p in settings$TailProbabilities) {
    for (direction in c("PositiveSpreadLoss", "NegativeSpreadLoss")) {
      for (metric in c("QuantileLoss", "FZScore")) {
        key <- paste(direction, tail_label(p), metric, sep = "__")
        a <- benchmark_daily_risk_losses[
          Exposure == direction & TailProbability == p,
          .(Date, Benchmark, DailyLoss = get(metric) / EligibleObservations)
        ]
        wide <- dcast(a, Date ~ Benchmark, value.var = "DailyLoss")
        setorder(wide, Date)
        stopifnot(
          nrow(wide) == 310L,
          ncol(wide) == 9L,
          all(wide$Date == forecast_dates)
        )
        M <- as.matrix(wide[, setdiff(names(wide), "Date"), with = FALSE])
        rownames(M) <- as.character(wide$Date)
        stopifnot(all(is.finite(M)))
        risk_loss_matrices[[key]] <- M
        b <- route_risk_daily[
          Exposure == direction & TailProbability == p,
          .(Date, EvaluationID, DailyLoss = get(metric) / EligibleObservations)
        ]
        wide_route <- dcast(b, Date ~ EvaluationID, value.var = "DailyLoss")
        setorder(wide_route, Date)
        stopifnot(
          nrow(wide_route) == 310L,
          ncol(wide_route) == 57L,
          all(wide_route$Date == forecast_dates)
        )
        R <- as.matrix(wide_route[, setdiff(names(wide_route), "Date"), with = FALSE])
        rownames(R) <- as.character(wide_route$Date)
        stopifnot(all(is.finite(R)))
        route_risk_loss_matrices[[key]] <- R
      }
    }
  }

  stopifnot(
    length(risk_loss_matrices) == 12L,
    length(route_risk_loss_matrices) == 12L
  )

################################################################################
# 18.6 Cumulative Score Differences
################################################################################

  cumulative_risk <- copy(daily_risk_inference)

  for (metric in c("QuantileLossImprovement", "FZScoreImprovement")) {
    cumulative_column <- paste0("Cumulative", metric)
    cumulative_risk[,
      (cumulative_column) :=
        cumsum(get(metric)),
      by = .(
        ComparisonFamily,
        Comparison,
        Framework,
        Scheme,
        Exposure,
        TailProbability
      )
    ]
  }

  write_table(cumulative_risk, "40_CumulativeRiskScoreImprovements")

################################################################################
# 18.7 Inference Inputs for Script 16
################################################################################

  risk_inference_inputs <- list(
    WeeklySchedule = weekly_schedule,
    WeeklyInputAudit = weekly_input_audit,
    WeeklyGASSelectionAudit = gas_selection,
    WeeklyRiskComparisons = weekly_summary,
    WeeklyGASContribution = gas_contribution,
    WeeklyDailyRiskDifferences = weekly_daily,
    WeeklyInferenceAudit = weekly_inference_audit,
    DailyRiskCalibration = daily_risk_calibration,
    AggregateCalibration = aggregate_calibration,
    BenchmarkDailyRiskLosses = benchmark_daily_risk_losses,
    RouteDailyRiskLosses = route_risk_daily,
    AllPairwiseDailyRiskDifferences = benchmark_pairwise_daily,
    DependenceDailyRiskDifferences = dependence_risk_daily,
    DirectIndirectDailyRiskDifferences = direct_indirect_risk_daily,
    PrimaryGASDailyRiskDifferences = gas_risk_daily,
    SameFamilyGASDailyRiskDifferences = same_family_risk_daily,
    GASRecoverySensitivityDaily = gas_recovery_daily,
    DailyAggregatedRiskDifferences = daily_risk_inference,
    RiskLossMatrices = risk_loss_matrices,
    RouteRiskLossMatrices = route_risk_loss_matrices,
    InferenceAudit = risk_inference_audit,
    ForecastDates = forecast_dates,
    Settings = settings,
    SourceMD5 = source_hashes,
    DailyAggregation = TRUE,
    CrossMarketIndependenceAssumed = FALSE,
    CrossHourIndependenceAssumed = FALSE,
    ComparativeFormalInferencePerformed = FALSE
  )

  if (file.exists(inference_path)) {
    archive_path <- tempfile(
      pattern = "PreviousRiskInferenceInputs_",
      tmpdir = cpdir,
      fileext = ".archive"
    )
    stopifnot(file.rename(inference_path, archive_path))
  }

  save_new(risk_inference_inputs, inference_path)
  inference_hash <- md5(inference_path)

  rm(risk_inference_inputs)
  inference_check <- readRDS(inference_path)
  stopifnot(
    identical(inference_check$SourceMD5, source_hashes),
    nrow(inference_check$InferenceAudit) == 402L,
    nrow(inference_check$WeeklyInferenceAudit) == 30L,
    nrow(inference_check$WeeklyDailyRiskDifferences) == 30L * n_test,
    identical(inference_check$WeeklySchedule, weekly_schedule)
  )

  rm(inference_check)
  invisible(gc())

  announce("Risk management statistical inference inputs: COMPLETED")


################################################################################
# 19. TABLES AND FIGURES
################################################################################

################################################################################
# 19.1 Figure Settings
################################################################################

  theme_thesis <- theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_blank(),
      legend.position = "bottom"
    )

  save_figure <- function(plot, filename, width = 12, height = 8) {
    ggsave(
      filename = file.path(fig, filename),
      plot = plot,
      width = width,
      height = height,
      dpi = 300
    )
  }

  benchmark_labels <- c(
    DirectBICFixed = "Direct fixed",
    DirectBICAdaptive = "Direct weekly",
    HistoricalEmpirical = "Historical empirical",
    MixedConvergence = "Mixed convergence",
    IndirectBivariateBICFixed = "Bivariate fixed",
    IndirectBivariateBICAdaptive = "Bivariate weekly",
    IndirectMultivariateBICFixed = "Multivariate fixed",
    IndirectMultivariateBICAdaptive = "Multivariate weekly"
  )

  benchmark_colors <- c(
    DirectBICFixed = "#1B7837",
    DirectBICAdaptive = "#5AAE61",
    HistoricalEmpirical = "#777777",
    MixedConvergence = "#B8860B",
    IndirectBivariateBICFixed = "#2166AC",
    IndirectBivariateBICAdaptive = "#67A9CF",
    IndirectMultivariateBICFixed = "#762A83",
    IndirectMultivariateBICAdaptive = "#AF8DC3"
  )

################################################################################
# 19.2 Risk Forecast Tables
################################################################################

  thesis_risk_table <- merge(
    risk_overall[,
      .(
        Benchmark,
        Exposure,
        TailProbability,
        ConfidenceLevel,
        Observations,
        ExpectedViolations,
        RandomizedViolations,
        RandomizedViolationFrequency,
        ActualExpectedRatio,
        MeanVaR,
        MeanES,
        MeanQuantileLoss,
        MeanFZScore,
        MeanESResidual
      )
    ],
    aggregate_calibration[,
      .(
        Benchmark,
        Exposure,
        TailProbability,
        VaRHACPValue,
        ESHACPValue,
        JointHACPValue,
        VaRHACPValueHolm,
        ESHACPValueHolm,
        JointHACPValueHolm
      )
    ],
    by = c("Benchmark", "Exposure", "TailProbability")
  )

  thesis_risk_table[, Model := unname(benchmark_labels[Benchmark])]
  stopifnot(nrow(thesis_risk_table) == 48L)
  check_coverage(thesis_risk_table, require_ratio = TRUE)
  write_table(thesis_risk_table, "41_ThesisCompleteRiskForecastTable")
  write_table(
    thesis_risk_table[TailProbability == 0.05],
    "42_ThesisPrimary95PercentRiskTable"
  )
  write_table(
    thesis_risk_table[TailProbability == 0.01],
    "43_ThesisExtreme99PercentRiskTable"
  )

################################################################################
# 19.3 VaR Exceptions at 95% Confidence
################################################################################

  plot_data <- thesis_risk_table[TailProbability == 0.05]

  p1 <- ggplot(
    plot_data,
    aes(x = Model, y = 100 * RandomizedViolationFrequency, fill = Benchmark)
  ) +
    geom_col(show.legend = FALSE) +
    geom_hline(yintercept = 5, linetype = "dashed") +
    coord_flip() +
    facet_wrap(~ Exposure) +
    scale_fill_manual(values = benchmark_colors) +
    labs(x = NULL, y = "95% VaR violation frequency (%)") +
    theme_thesis

  save_figure(p1, "01_Primary95PercentVaRViolations.png", 14, 8)

################################################################################
# 19.4 VaR Exceptions at 99% Confidence
################################################################################

  p2 <- ggplot(
    thesis_risk_table[TailProbability == 0.01],
    aes(x = Model, y = 100 * RandomizedViolationFrequency, fill = Benchmark)
  ) +
    geom_col(show.legend = FALSE) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    coord_flip() +
    facet_wrap(~ Exposure) +
    scale_fill_manual(values = benchmark_colors) +
    labs(x = NULL, y = "99% VaR violation frequency (%)") +
    theme_thesis

  save_figure(p2, "02_Extreme99PercentVaRViolations.png", 14, 8)

################################################################################
# 19.5 Quantile Loss
################################################################################

  p3 <- ggplot(
    thesis_risk_table,
    aes(x = Model, y = MeanQuantileLoss, fill = Benchmark)
  ) +
    geom_col(show.legend = FALSE) +
    coord_flip() +
    facet_grid(Exposure ~ ConfidenceLevel, scales = "free_x") +
    scale_fill_manual(values = benchmark_colors) +
    labs(x = NULL, y = "Mean quantile loss") +
    theme_thesis

  save_figure(p3, "03_VaRQuantileLossComparison.png", 18, 10)

################################################################################
# 19.6 Joint VaR and ES Scores
################################################################################

  p4 <- ggplot(thesis_risk_table, aes(x = Model, y = MeanFZScore, fill = Benchmark)) +
    geom_col(show.legend = FALSE) +
    coord_flip() +
    facet_grid(Exposure ~ ConfidenceLevel, scales = "free_x") +
    scale_fill_manual(values = benchmark_colors) +
    labs(x = NULL, y = "Mean Fissler-Ziegel score") +
    theme_thesis

  save_figure(p4, "04_JointVaRESScoreComparison.png", 18, 10)

################################################################################
# 19.7 Expected Shortfall Calibration
################################################################################

  p5 <- ggplot(
    thesis_risk_table[TailProbability == 0.05],
    aes(x = Model, y = MeanESResidual, fill = Benchmark)
  ) +
    geom_col(show.legend = FALSE) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    facet_wrap(~ Exposure) +
    scale_fill_manual(values = benchmark_colors) +
    labs(x = NULL, y = "Mean ES identification residual (EUR/MWh)") +
    theme_thesis

  save_figure(p5, "05_ExpectedShortfallCalibration.png", 14, 8)

################################################################################
# 19.8 Direct and Indirect Forecasts
################################################################################

  risk_comparison_plot <- copy(direct_indirect_risk_summary)
  risk_comparison_plot[, Confidence := paste0(round(100 * (1 - TailProbability)), "%")]

  p6 <- ggplot(
    risk_comparison_plot,
    aes(x = Confidence, y = Comparison, fill = QuantileLossImprovementPercent)
  ) +
    geom_tile(color = "white") +
    geom_text(
      aes(label = sprintf("%.1f", QuantileLossImprovementPercent)),
      size = 3.5
    ) +
    facet_wrap(~ Exposure) +
    scale_fill_gradient2(
      low = "#B2182B",
      mid = "white",
      high = "#2166AC",
      midpoint = 0
    ) +
    labs(x = "VaR confidence level", y = NULL, fill = "Improvement (%)") +
    theme_thesis

  save_figure(p6, "06_DirectIndirectVaRImprovementHeatmap.png", 15, 8)

################################################################################
# 19.9 Contribution of GAS Copulas
################################################################################

  gas_plot <- gas_risk_sensitivity[Comparison != "RecoveredGASModelOnly"]

  p7 <- ggplot(
    gas_plot,
    aes(
      x = factor(100 * (1 - TailProbability)),
      y = MeanFZScoreImprovement,
      fill = Comparison
    )
  ) +
    geom_col(position = "dodge") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ Exposure) +
    labs(
      x = "Risk confidence level (%)",
      y = "GAS improvement in joint VaR-ES score",
      fill = NULL
    ) +
    theme_thesis

  save_figure(p7, "07_GASJointRiskForecastImprovement.png", 14, 8)

################################################################################
# 19.10 VaR and ES Forecasts at 95% Confidence
################################################################################

  selected_plot_models <- c(
    "DirectBICFixed",
    "IndirectBivariateBICFixed",
    "DirectBICAdaptive",
    "IndirectBivariateBICAdaptive"
  )
  risk_path_plot <- risk_records[
    PairID == "DK1_DE_PH12" &
      Exposure == "PositiveSpreadLoss" &
      TailProbability == 0.05 & Benchmark %in% selected_plot_models
  ]
  risk_path_plot[, Model := unname(benchmark_labels[Benchmark])]

  p8 <- ggplot(risk_path_plot, aes(x = Date)) +
    geom_line(aes(y = Loss, color = "Realized loss"), linewidth = 0.45) +
    geom_line(aes(y = VaR, color = "95% VaR"), linewidth = 0.6) +
    geom_line(aes(y = ES, color = "95% ES"), linewidth = 0.6) +
    geom_point(
      data = risk_path_plot[StrictHit == 1L],
      aes(y = Loss),
      color = "#B2182B",
      size = 0.9
    ) +
    facet_wrap(~ Model, ncol = 2) +
    scale_color_manual(
      values = c(
        "Realized loss" = "grey35",
        "95% VaR" = "#2166AC",
        "95% ES" = "#B2182B"
      )
    ) +
    labs(x = NULL, y = "Electricity spread loss (EUR/MWh)", color = NULL) +
    theme_thesis

  save_figure(p8, "08_DK1DEPH12_VaRESForecastPaths.png", 15, 10)

################################################################################
# 19.11 Cumulative Joint Score Differences
################################################################################

  p9 <- ggplot(
    cumulative_risk[
      ComparisonFamily == "MatchedDirectIndirect" & TailProbability == 0.05
    ],
    aes(x = Date, y = CumulativeFZScoreImprovement, color = Comparison)
  ) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ Exposure) +
    labs(x = NULL, y = "Cumulative joint VaR-ES score improvement", color = NULL) +
    theme_thesis

  save_figure(p9, "09_CumulativeJointRiskScoreImprovement.png", 15, 8)

################################################################################
# 19.12 VaR Backtest Rejections
################################################################################

  backtest_plot <- var_backtest_summary[
    Test == "ExactBinomialPValue" & TailProbability == 0.05
  ]
  backtest_plot[, Model := unname(benchmark_labels[Benchmark])]

  p10 <- ggplot(
    backtest_plot,
    aes(x = Exposure, y = Model, fill = NominalRejectionFrequency)
  ) +
    geom_tile(color = "white") +
    geom_text(
      aes(label = sprintf("%.1f%%", 100 * NominalRejectionFrequency)),
      size = 4
    ) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 1)) +
    labs(x = NULL, y = NULL, fill = "Nominal rejection frequency") +
    theme_thesis

  save_figure(p10, "10_VaRBacktestRejectionHeatmap.png", 12, 8)

################################################################################
# 19.13 Analytical Adjustments to Direct ES
################################################################################

  es_plot <- es_refinement_audit[TailProbability %in% c(0.05, 0.01)]

  p11 <- ggplot(
    es_plot,
    aes(x = Shape, y = 100 * RelativeESAdjustment, color = Distribution)
  ) +
    geom_point(alpha = 0.08, size = 0.6) +
    facet_wrap(~ TailProbability, scales = "free_y") +
    labs(
      x = "Estimated Student-t degrees of freedom",
      y = "Scaled absolute ES adjustment (%)",
      color = NULL
    ) +
    theme_thesis

  save_figure(p11, "11_DirectESNumericalRefinement.png", 13, 7)

################################################################################
# 19.14 Monthly Risk Forecasts at 99% Confidence
################################################################################

  monthly_plot <- monthly_risk_evaluation[
    Benchmark %in% selected_plot_models & TailProbability == 0.01
  ]

  p12 <- ggplot(
    monthly_plot,
    aes(x = ForecastMonth, y = MeanFZScore, group = Benchmark, color = Benchmark)
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    facet_wrap(~ Exposure, scales = "free_y") +
    scale_color_manual(values = benchmark_colors, labels = benchmark_labels) +
    labs(x = NULL, y = "Monthly 99% joint VaR-ES score", color = NULL) +
    theme_thesis + theme(axis.text.x = element_text(angle = 45, hjust = 1))

  save_figure(p12, "12_MonthlyExtremeRiskPerformance.png", 15, 8)

  announce("Thesis-ready risk tables and figures: COMPLETED")

################################################################################
# 19.15 Weekly and Fixed Quantile Loss at 95% Confidence
################################################################################

  block_plot <- copy(block_comparisons[TailProbability == settings$PrimaryTailProbability])
  block_plot[, Direction := ifelse(
    Exposure == "PositiveSpreadLoss", "Local minus DE", "DE minus local"
  )]
  block_plot[, Model := factor(Model, levels = weekly_pairs$Model)]

  p13 <- ggplot(block_plot, aes(x = Block, y = QLGain, fill = QLGain >= 0)) +
    geom_col(width = 0.85, show.legend = FALSE) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    facet_grid(Model ~ Direction, scales = "free_y") +
    scale_fill_manual(values = c("TRUE" = "#2166AC", "FALSE" = "#B35806")) +
    scale_x_continuous(breaks = c(1L, seq(5L, 45L, 5L))) +
    labs(
      x = "Refit block",
      y = "Fixed minus weekly 95% quantile loss (EUR/MWh)",
      caption = "Positive values favour weekly refitting. Block 45 covers two delivery days."
    ) +
    theme_thesis

  save_figure(p13, "13_WeeklyVsFixedQuantileLoss95.png", 13, 8)


################################################################################
# 20. VALIDATION AND OUTPUT FILES
################################################################################

################################################################################
# 20.1 Source File Integrity
################################################################################

  source_hashes_after <- setNames(md5(source_paths), names(source_paths))
  source_log_hashes_after <- setNames(md5(source_logs), names(source_logs))

  stopifnot(
    identical(source_hashes, source_hashes_after),
    identical(source_log_hashes, source_log_hashes_after),
    identical(inference_hash, md5(inference_path)),
    nrow(risk_records) == 1785120L,
    nrow(var_backtests) == 5760L,
    nrow(es_calibration) == 5760L,
    nrow(aggregate_calibration) == 48L,
    nrow(route_risk_summary) == 336L,
    nrow(risk_inference_audit) == 402L,
    all(risk_inference_audit$AllDatesPresent),
    all(es_unit_audit$Valid),
    all(risk_records$ES >= risk_records$VaR - settings$AbsoluteTolerance),
    all(risk_records$StrictHit <= risk_records$RandomizedHit),
    all(risk_records$RandomizedHit <= risk_records$WeakHit),
    all(is.finite(risk_records$FZScore))
  )

  source_integrity_audit <- data.table(
    Source = names(source_paths),
    OriginalMD5 = unname(source_hashes),
    FinalMD5 = unname(source_hashes_after),
    Unchanged = unname(source_hashes) == unname(source_hashes_after)
  )
  write_table(source_integrity_audit, "44_FinalRiskSourceIntegrityValidation")

  announce("Final source checkpoint integrity: PASSED")

################################################################################
# 20.2 Preservation of the Original VaR Forecasts
################################################################################

  # Compare each saved quantile with its original value before publishing
  # the risk forecasts.
  var_columns <- c("Q01", "Q05", "Q10", "Q90", "Q95", "Q99")
  preserved_columns <- c("Benchmark", "PairID", "Date", var_columns)
  original_var <- benchmarks[, ..preserved_columns]
  refined_var <- risk_benchmarks[, ..preserved_columns]
  setkey(original_var, Benchmark, PairID, Date)
  setkey(refined_var, Benchmark, PairID, Date)

  stopifnot(
    all(original_var$Benchmark == refined_var$Benchmark),
    all(original_var$PairID == refined_var$PairID),
    all(original_var$Date == refined_var$Date)
  )

  var_preservation_audit <- rbindlist(
    lapply(
      var_columns,
      function(column) {
        data.table(
          Quantile = column,
          MaximumChange = max(abs(original_var[[column]] - refined_var[[column]]))
        )
      }
    )
  )

  stopifnot(all(var_preservation_audit$MaximumChange == 0))
  write_table(var_preservation_audit, "45_OriginalVaRForecastPreservation")

  rm(original_var, refined_var)
  invisible(gc())

  announce("Original VaR forecasts preserved exactly.")

################################################################################
# 20.3 Summary Functions
################################################################################

  get_risk_metric <- function(benchmark_name, direction, p, column) {
    a <- risk_overall[
      Benchmark == benchmark_name & Exposure == direction & TailProbability == p
    ]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_best_risk_model <- function(direction, p, column) {
    a <- risk_overall[Exposure == direction & TailProbability == p]
    values <- a[[column]]
    best <- min(values, na.rm = TRUE)
    paste(
      a$Benchmark[abs(values - best) <= settings$ImprovementTolerance],
      collapse = "; "
    )
  }

  get_comparison_metric <- function(data, direction, p, column) {
    a <- data[Exposure == direction & TailProbability == p]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

################################################################################
# 20.4 Evaluation Summary
################################################################################

  summary14 <- data.frame(
    Script = settings$Script,
    Version = settings$Version,
    RefitFrequency = settings$RefitFrequency,
    WindowDays = settings$WindowDays,
    RefitDays = settings$RefitDays,
    ForecastHorizon = settings$ForecastHorizon,
    WeeklyBlocks = nrow(weekly_schedule),
    FinalBlockDays = tail(weekly_schedule$ForecastObservations, 1L),
    PairFallbackObservations = sum(fallback_exposure$PairFallback),
    DirectFallbackObservations = sum(fallback_exposure$DirectFallback),
    WeeklyInferenceSeries = nrow(weekly_inference_audit),
    WeeklyGASPairHours = nrow(gas_selection),
    WeeklySameFamilyPairHours = nrow(available_static),
    QuantileLossChecks = nrow(quantile_audit),
    Completed = TRUE,
    BenchmarkModels = length(benchmark_names),
    BenchmarkRiskForecastRecords = nrow(risk_records),
    RiskExposureDirections = uniqueN(risk_records$Exposure),
    RiskConfidenceLevels = uniqueN(risk_records$ConfidenceLevel),
    EligibleObservationsPerBenchmark = 37190L,
    ForecastEvaluationDays = 310L,
    MarketHourRelationships = 120L,
    PrimaryRiskConfidenceLevel = 0.95,
    ExactDirectESForecasts = nrow(es_refinement_audit),
    AnalyticalESUnitTests = nrow(es_unit_audit),
    AnalyticalESUnitFailures = sum(!es_unit_audit$Valid),
    MaximumAnalyticalESIntegrationError = max(es_unit_audit$ESError),
    MaximumDirectVaRReconstructionError =
      max(es_refinement_audit$VaRReconstructionError),
    MaximumOriginalVaRChange = max(var_preservation_audit$MaximumChange),
    MeanAbsoluteDirectESAdjustment = mean(es_refinement_audit$AbsoluteESAdjustment),
    MaximumAbsoluteDirectESAdjustment =
      max(es_refinement_audit$AbsoluteESAdjustment),
    MaximumScaledRelativeESAdjustment =
      max(es_refinement_audit$RelativeESAdjustment),
    IndividualVaRBacktests = nrow(var_backtests),
    AvailableKupiecTests = sum(is.finite(var_backtests$KupiecPValue)),
    AvailableExactBinomialTests = sum(is.finite(var_backtests$ExactBinomialPValue)),
    AvailableIndependenceTests = sum(is.finite(var_backtests$IndependencePValue)),
    AvailableConditionalCoverageTests =
      sum(is.finite(var_backtests$ConditionalCoveragePValue)),
    AvailableDQTests = sum(is.finite(var_backtests$DQPValue)),
    SparseExpectedViolationBacktests = sum(var_backtests$SparseExpectedViolations),
    AtomRandomizations = sum(risk_records$AtomRandomized),
    IndividualESCalibrationTests = nrow(es_calibration),
    AvailableIndividualESTests = sum(is.finite(es_calibration$ESHACPValue)),
    AvailableJointVaRESTests = sum(is.finite(es_calibration$JointHACPValue)),
    AggregateCalibrationTests = nrow(aggregate_calibration),
    BestPositive95VaRModel =
      get_best_risk_model("PositiveSpreadLoss", 0.05, "MeanQuantileLoss"),
    BestPositive99VaRModel =
      get_best_risk_model("PositiveSpreadLoss", 0.01, "MeanQuantileLoss"),
    BestNegative95VaRModel =
      get_best_risk_model("NegativeSpreadLoss", 0.05, "MeanQuantileLoss"),
    BestNegative99VaRModel =
      get_best_risk_model("NegativeSpreadLoss", 0.01, "MeanQuantileLoss"),
    BestPositive95JointRiskModel =
      get_best_risk_model("PositiveSpreadLoss", 0.05, "MeanFZScore"),
    BestPositive99JointRiskModel =
      get_best_risk_model("PositiveSpreadLoss", 0.01, "MeanFZScore"),
    BestNegative95JointRiskModel =
      get_best_risk_model("NegativeSpreadLoss", 0.05, "MeanFZScore"),
    BestNegative99JointRiskModel =
      get_best_risk_model("NegativeSpreadLoss", 0.01, "MeanFZScore"),
    DirectAdaptivePositive95ViolationFrequency =
      get_risk_metric(
        "DirectBICAdaptive",
        "PositiveSpreadLoss",
        0.05,
        "RandomizedViolationFrequency"
      ),
    BivariateAdaptivePositive95ViolationFrequency =
      get_risk_metric(
        "IndirectBivariateBICAdaptive",
        "PositiveSpreadLoss",
        0.05,
        "RandomizedViolationFrequency"
      ),
    DirectAdaptivePositive99ViolationFrequency =
      get_risk_metric(
        "DirectBICAdaptive",
        "PositiveSpreadLoss",
        0.01,
        "RandomizedViolationFrequency"
      ),
    BivariateAdaptivePositive99ViolationFrequency =
      get_risk_metric(
        "IndirectBivariateBICAdaptive",
        "PositiveSpreadLoss",
        0.01,
        "RandomizedViolationFrequency"
      ),
    DirectAdaptivePositive95ESResidual =
      get_risk_metric(
        "DirectBICAdaptive",
        "PositiveSpreadLoss",
        0.05,
        "MeanESResidual"
      ),
    BivariateAdaptivePositive95ESResidual =
      get_risk_metric(
        "IndirectBivariateBICAdaptive",
        "PositiveSpreadLoss",
        0.05,
        "MeanESResidual"
      ),
    DirectAdaptivePositive99ESResidual =
      get_risk_metric(
        "DirectBICAdaptive",
        "PositiveSpreadLoss",
        0.01,
        "MeanESResidual"
      ),
    BivariateAdaptivePositive99ESResidual =
      get_risk_metric(
        "IndirectBivariateBICAdaptive",
        "PositiveSpreadLoss",
        0.01,
        "MeanESResidual"
      ),
    GASPositive95FZImprovement =
      get_comparison_metric(
        gas_risk_comparison$Summary,
        "PositiveSpreadLoss",
        0.05,
        "MeanFZScoreImprovement"
      ),
    GASPositive99FZImprovement =
      get_comparison_metric(
        gas_risk_comparison$Summary,
        "PositiveSpreadLoss",
        0.01,
        "MeanFZScoreImprovement"
      ),
    GASNegative95FZImprovement =
      get_comparison_metric(
        gas_risk_comparison$Summary,
        "NegativeSpreadLoss",
        0.05,
        "MeanFZScoreImprovement"
      ),
    GASNegative99FZImprovement =
      get_comparison_metric(
        gas_risk_comparison$Summary,
        "NegativeSpreadLoss",
        0.01,
        "MeanFZScoreImprovement"
      ),
    SameFamilyGASPositive95FZImprovement =
      get_comparison_metric(
        same_family_risk$Summary,
        "PositiveSpreadLoss",
        0.05,
        "MeanFZScoreImprovement"
      ),
    SameFamilyGASPositive99FZImprovement =
      get_comparison_metric(
        same_family_risk$Summary,
        "PositiveSpreadLoss",
        0.01,
        "MeanFZScoreImprovement"
      ),
    GASPositive99FZImprovementExcludingRecovery =
      get_comparison_metric(
        gas_recovery_excluded$Summary,
        "PositiveSpreadLoss",
        0.01,
        "MeanFZScoreImprovement"
      ),
    AggregateDependenceConfigurations = nrow(route_definitions),
    MatchedDependenceRiskComparisons = 32L,
    PrimaryGASModels = 39L,
    SameFamilyGASModels = 30L,
    RiskInferenceComparisonSeries = nrow(risk_inference_audit),
    RiskInferenceDailyRecords = nrow(daily_risk_inference),
    RiskInferenceValidationFailures = sum(!risk_inference_audit$AllDatesPresent),
    NumericallyRecoveredModelsRetained = length(recovered_ids),
    AdditionalEstimations = 0L,
    AdditionalSimulations = 0L,
    SourceCheckpointsChanged = FALSE,
    PrimarySpecificationsChanged = FALSE,
    DirectESNumericallyRefined = TRUE,
    OriginalVaRForecastsChanged = FALSE,
    AtomAwareVaRBacktestingCompleted = TRUE,
    ESCalibrationCompleted = TRUE,
    JointRiskScoringCompleted = TRUE,
    ComparativeFormalInferencePerformed = FALSE,
    RiskManagementCompleted = TRUE,
    RiskInferenceInputsCompleted = TRUE,
    RiskInferenceInputsMD5 = inference_hash
  )

################################################################################
# 20.5 Text Review
################################################################################

  weekly_display <- weekly_summary[
    TailProbability %in% c(0.05, 0.01),
    .(
      Comparison, Exposure, Confidence = 1 - TailProbability, ComparedModels,
      Observations, BaselineQL = BaselineQuantileLoss,
      AlternativeQL = AlternativeQuantileLoss,
      QLGainPct = QuantileLossImprovementPercent,
      FZGain = MeanFZScoreImprovement,
      ImprovedQuantileModels, ImprovedFZModels
    )
  ]
  setorder(weekly_display, Confidence, Exposure, Comparison)

  build_review <- function() {
    previous_options <- options(width = 200L, max.print = 10000L)
    on.exit(options(previous_options), add = TRUE)
    show_table <- function(title, x) {
      cat("\n", title, "\n\n", sep = "")
      print(as.data.frame(x), row.names = FALSE, digits = 7)
    }
    capture.output({
      cat("SCRIPT 14 | SPREAD RISK | WEEKLY365 V2\n")
      cat("1 January to 6 November 2026 | 310 delivery days | 45 refit blocks\n")
      cat("Fixed BIC is the reference. Adaptive denotes weekly refitting.\n")
      cat("PositiveSpreadLoss = local minus DE. NegativeSpreadLoss = DE minus local.\n")
      cat("95% is primary. A 95% VaR implies a target hit rate of 5%.\n")
      cat("Each benchmark uses 37,190 observations after 10 DST exclusions.\n")
      cat("Positive gains indicate lower alternative loss. FZ gains are in levels.\n")
      cat("Original quantiles retained. Direct parametric ES evaluated analytically.\n")
      cat("All 48 mean quantile losses match Script 13. Maximum discrepancy = ",
          max(quantile_audit$AbsoluteDifference), "\n", sep = "")
      show_table("1. Weekly inputs", weekly_input_audit)
      show_table("2. Primary and extreme tails", risk_overall[
        TailProbability %in% c(0.05, 0.01),
        .(Benchmark, Exposure, ConfidenceLevel, ExpectedViolations,
          StrictViolations, RandomizedViolations, WeakViolations,
          ActualExpectedRatio, Rate = RandomizedViolationFrequency, QL = MeanQuantileLoss,
          FZ = MeanFZScore, MeanESResidual)
      ])
      show_table("3. Weekly refits and preselected GAS comparisons", weekly_display)
      show_table("4. Weekly dependence comparisons across all 120 pair-hours",
        dependence_risk_summary[
          Framework == "BIC" & Scheme == "Adaptive" & TailProbability == 0.05,
          .(Comparison, Exposure, ComparedModels, QuantileLossImprovementPercent,
            MeanFZScoreImprovement, ImprovedQuantileModels, ImprovedFZModels)
        ])
      show_table("4a. Contribution of 39 GAS selections to the 120 pair-hours",
                 gas_contribution)
      show_table("5. Individual VaR tests at 95%", var_backtest_summary[
        TailProbability == 0.05 &
          Test %in% c("KupiecPValue", "ExactBinomialPValue", "IndependencePValue",
                      "ConditionalCoveragePValue", "DQPValue"),
        .(Benchmark, Exposure, Test, AvailableTests, NominalRejections, HolmRejections)
      ])
      show_table("6. Individual ES and joint tests at 95%",
                 es_calibration_summary[TailProbability == 0.05])
      show_table("7. Aggregate daily calibration at 95%", aggregate_calibration[
        TailProbability == 0.05,
        .(Benchmark, Exposure, MeanVaRResidual, MeanESResidual, VaRHACPValue,
          ESHACPValue, JointHACPValue, ESHACPValueHolm, JointHACPValueHolm)
      ])
      cat("\nAt 99%, only about 3.1 violations are expected per pair-hour.\n")
      cat("Sparse samples limit the interpretation of asymptotic tests.\n")
      show_table("8. Matched fallback subsets at 95% (descriptive)",
                 fallback_risk[TailProbability == 0.05])
      show_table("9. Direct variance and QLIKE concentration", variance_audit)
      show_table("10. Largest five QLIKE contributions per direct model", qlike_top[
        ContributionRank <= 5L,
        .(Benchmark, PairID, Date, PredictiveSigma, PredictiveMean,
          RealizedSpread, StandardizedError, QLIKE, AdaptiveFallback, ParameterAgeDays)
      ])
      show_table("11. VaR outcomes for the top 25 QLIKE rows per model (descriptive)",
        qlike_risk[
          , .(N = .N, VaRHits = sum(StrictHit), MeanQL = mean(QuantileLoss),
              MeanFZ = mean(FZScore), MeanESResidual = mean(ESResidual)),
          by = .(Benchmark, Exposure, TailProbability)
        ])
      cat("\nThe extremes are selected after observing outcomes. No forecasts were dropped.\n")
      cat("All 402 original daily series verified. 30 labelled weekly series saved separately.\n")
      cat("Formal forecast comparisons are reserved for Script 16.\n")
    })
  }

  review_lines <- build_review()

################################################################################
# 20.6 Risk Management Checkpoint
################################################################################

  checkpoint <- list(
    WeeklySchedule = weekly_schedule,
    WeeklyInputAudit = weekly_input_audit,
    FallbackExposure = fallback_exposure,
    WeeklyFallbackRisk = fallback_risk,
    WeeklyRiskEvaluation = weekly_risk,
    WeeklyBlockComparisons = block_comparisons,
    WeeklyScoreReconstruction = weekly_reconstruction,
    WeeklyGASSelectionAudit = gas_selection,
    WeeklyRiskComparisons = weekly_summary,
    WeeklyGASContribution = gas_contribution,
    WeeklyRiskByMarket = weekly_market,
    WeeklyRiskByPairHour = weekly_models,
    WeeklyDailyRiskDifferences = weekly_daily,
    WeeklyInferenceAudit = weekly_inference_audit,
    DirectVarianceAudit = variance_audit,
    DirectQLIKETop = qlike_top,
    DirectQLIKERisk = qlike_risk,
    QuantileLossAudit = quantile_audit,
    CoverageReconciliation = coverage_audit,
    CalibrationCountAudit = calibration_counts,
    ReviewLines = review_lines,
    ReviewPath = review_path,
    Summary = summary14,
    RiskRecords = risk_records,
    RefinedBenchmarkForecasts = risk_benchmarks,
    BenchmarkDefinitions = benchmark_metadata,
    SourceValidation = source_validation,
    SourceIntegrityAudit = source_integrity_audit,
    RiskAlignmentAudit = alignment_audit,
    ESUnitAudit = es_unit_audit,
    ScoreUnitAudit = score_unit_audit,
    DirectESRefinement = direct_es_refinement,
    ESRefinementAudit = es_refinement_audit,
    ESRefinementSummary = es_refinement_summary,
    OriginalVaRPreservation = var_preservation_audit,
    AtomRandomizers = atom_randomizers,
    AtomAwareCalibration = atom_summary,
    RiskOverall = risk_overall,
    RiskMarket = risk_market,
    RiskPairHour = risk_pair_hour,
    VaRBacktests = var_backtests,
    VaRBacktestSummary = var_backtest_summary,
    BacktestPowerSummary = backtest_power_summary,
    ESCalibration = es_calibration,
    ESCalibrationSummary = es_calibration_summary,
    DailyRiskCalibration = daily_risk_calibration,
    AggregateCalibration = aggregate_calibration,
    FZScoreRanking = fz_ranking,
    BestFZModels = best_fz_models,
    DirectESScoreSensitivity = direct_es_score_sensitivity,
    RiskRankSummary = risk_rank_summary,
    RouteDefinitions = route_definitions,
    RouteRiskSummary = route_risk_summary,
    RouteRiskPairHour = route_risk_pair_hour,
    RouteRiskDaily = route_risk_daily,
    PrimaryGASRiskComparison = gas_risk_comparison,
    SameFamilyGASRiskComparison = same_family_risk,
    GASRiskRecoverySensitivity = gas_risk_sensitivity,
    GASExcludedRiskComparison = gas_recovery_excluded,
    GASRecoveredRiskComparison = gas_recovered_only,
    DependenceRiskSummary = dependence_risk_summary,
    DependenceRiskMarket = dependence_risk_market,
    DependenceRiskModels = dependence_risk_models,
    DirectIndirectRiskSummary = direct_indirect_risk_summary,
    DirectIndirectRiskMarket = direct_indirect_risk_market,
    DirectIndirectRiskModels = direct_indirect_risk_models,
    MonthlyRiskEvaluation = monthly_risk_evaluation,
    RiskRecoverySensitivity = risk_recovery_sensitivity,
    BenchmarkDailyRiskLosses = benchmark_daily_risk_losses,
    DailyRiskInference = daily_risk_inference,
    RiskInferenceAudit = risk_inference_audit,
    RiskLossMatrices = risk_loss_matrices,
    RouteRiskLossMatrices = route_risk_loss_matrices,
    CumulativeRisk = cumulative_risk,
    ThesisRiskTable = thesis_risk_table,
    RiskInferenceInputsPath = inference_path,
    RiskInferenceInputsMD5 = inference_hash,
    Settings = settings,
    SourceMD5 = source_hashes,
    SourceLogMD5 = source_log_hashes,
    DirectSpreadForecastingCheckpointMD5 = source_hashes[["DirectSpreadForecasting"]],
    PredictiveSimulationCheckpointMD5 = source_hashes[["PredictiveSimulation"]],
    ForecastEvaluationCheckpointMD5 = source_hashes[["ForecastEvaluation"]],
    ForecastInferenceInputsMD5 = source_hashes[["ForecastInferenceInputs"]],
    ForecastDates = forecast_dates,
    EstimationDates = estimation_dates,
    Zones = zones,
    ReferenceZone = reference_zone,
    NumericallyRecoveredForecastIDs = recovered_ids,
    RiskManagementCompleted = TRUE,
    NumericalValidationCompleted = TRUE,
    VaRBacktestingCompleted = TRUE,
    AtomAwareVaRBacktestingCompleted = TRUE,
    ExpectedShortfallCalibrationCompleted = TRUE,
    JointRiskScoringCompleted = TRUE,
    RiskInferenceInputsCompleted = TRUE,
    OriginalVaRForecastsRetained = TRUE,
    OriginalPrimarySpecificationsRetained = TRUE,
    OriginalModelParametersRetained = TRUE,
    DirectESNumericallyRefined = TRUE,
    MonteCarloESRecomputed = FALSE,
    IndividualBacktestPValuesNominal = TRUE,
    DailyAggregateHACCalibrationPerformed = TRUE,
    ComparativeFormalInferencePerformed = FALSE,
    ExPostRecoverySensitivityPerformed = TRUE,
    AdditionalEstimations = 0L,
    AdditionalSimulations = 0L,
    SourceCheckpointsChanged = FALSE,
    PrimarySpecificationsChanged = FALSE,
    OutOfSampleUsed = TRUE
  )

  announce("Saving final risk management checkpoint.")
  pending_checkpoint <- tempfile(
    pattern = "Weekly365_",
    tmpdir = cpdir,
    fileext = ".pending"
  )
  on.exit(unlink(pending_checkpoint), add = TRUE)
  save_new(checkpoint, pending_checkpoint)
  checkpoint_hash <- md5(pending_checkpoint)

################################################################################
# 20.7 Release of Large Objects
################################################################################

  rm(
    checkpoint,
    risk_records,
    indirect_forecasts,
    eligible_risk_benchmarks,
    risk_benchmarks,
    benchmarks,
    eligible,
    direct_primary,
    direct_reference,
    direct_parameter_records,
    parametric_parameters,
    es_refinement_audit,
    direct_es_refinement,
    primary_gas,
    matched_static,
    static_primary,
    same_family_static,
    same_family_gas,
    risk_path_plot,
    es_plot,
    p8,
    p11
  )

  invisible(gc())

################################################################################
# 20.8 Checkpoint Verification
################################################################################

  checkpoint_check <- readRDS(pending_checkpoint)

  for (field in c(
    "RiskOverall", "RiskMarket", "RiskPairHour", "RouteRiskSummary",
    "RouteRiskPairHour", "MonthlyRiskEvaluation", "WeeklyRiskEvaluation",
    "ThesisRiskTable", "CoverageReconciliation"
  )) {
    check_coverage(
      checkpoint_check[[field]],
      require_ratio = field %in% c("RiskOverall", "ThesisRiskTable", "CoverageReconciliation")
    )
  }

  stopifnot(
    identical(checkpoint_check$ReviewLines, review_lines),
    identical(checkpoint_check$WeeklySchedule, weekly_schedule),
    nrow(checkpoint_check$WeeklyInferenceAudit) == 30L,
    nrow(checkpoint_check$WeeklyRiskEvaluation) == 2160L,
    nrow(checkpoint_check$QuantileLossAudit) == 48L,
    nrow(checkpoint_check$DirectQLIKERisk) == 200L,
    isTRUE(checkpoint_check$RiskManagementCompleted),
    isTRUE(checkpoint_check$NumericalValidationCompleted),
    isTRUE(checkpoint_check$VaRBacktestingCompleted),
    isTRUE(checkpoint_check$RiskInferenceInputsCompleted),
    nrow(checkpoint_check$RiskRecords) == 1785120L,
    nrow(checkpoint_check$VaRBacktests) == 5760L,
    nrow(checkpoint_check$ESCalibration) == 5760L,
    nrow(checkpoint_check$RiskInferenceAudit) == 402L,
    identical(checkpoint_check$SourceMD5, source_hashes),
    identical(checkpoint_check$RiskInferenceInputsMD5, md5(inference_path))
  )

  rm(checkpoint_check)
  invisible(gc())

  announce("Independent final risk checkpoint validation: PASSED")

################################################################################
# 20.9 Completion Record
################################################################################

  runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

  summary14$RuntimeSeconds <- runtime
  summary14$CheckpointSizeMB <- file.info(pending_checkpoint)$size / 1024^2
  summary14$RiskInferenceInputsSizeMB <- file.info(inference_path)$size / 1024^2
  summary14$CheckpointMD5 <- checkpoint_hash

  stopifnot(
    identical(source_hashes, setNames(md5(source_paths), names(source_paths))),
    identical(source_log_hashes, setNames(md5(source_logs), names(source_logs)))
  )

  write_table(summary14, "46_FinalRiskManagementSummary")
  write.csv(summary14, pending_log, row.names = FALSE)
  completion_check <- read.csv(pending_log, colClasses = "character")
  stopifnot(
    !file.exists(checkpoint_path),
    !file.exists(completion),
    identical(completion_check$Completed, "TRUE"),
    identical(completion_check$CheckpointMD5, md5(pending_checkpoint)),
    identical(completion_check$RiskInferenceInputsMD5, md5(inference_path))
  )
  writeLines(review_lines, review_path)
  stopifnot(
    identical(readLines(review_path, warn = FALSE), review_lines),
    file.rename(pending_checkpoint, checkpoint_path),
    verified_run(pending_log),
    file.rename(pending_log, completion)
  )

  announce("Weekly risk management and inference inputs verified and saved.")


################################################################################
# 21. RESULTS IN THE R CONSOLE
################################################################################

  cat("\n============================================================\n")
  cat("FINAL RISK MANAGEMENT RESULTS\n")
  cat("============================================================\n")

################################################################################
# 21.1 VaR and ES at 95% Confidence
################################################################################

  cat("\nPRIMARY 95% VAR AND EXPECTED SHORTFALL\n")

  print(
    thesis_risk_table[
      TailProbability == 0.05,
      .(
        Model,
        Exposure,
        RandomizedViolationFrequency,
        ActualExpectedRatio,
        MeanVaR,
        MeanES,
        MeanQuantileLoss,
        MeanFZScore,
        MeanESResidual
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 21.2 VaR and ES at 99% Confidence
################################################################################

  cat("\nEXTREME 99% VAR AND EXPECTED SHORTFALL\n")

  print(
    thesis_risk_table[
      TailProbability == 0.01,
      .(
        Model,
        Exposure,
        RandomizedViolationFrequency,
        ActualExpectedRatio,
        MeanVaR,
        MeanES,
        MeanQuantileLoss,
        MeanFZScore,
        MeanESResidual
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 21.3 VaR Backtest Rejections
################################################################################

  cat("\n95% VAR BACKTEST REJECTION SUMMARY\n")

  print(
    var_backtest_summary[
      TailProbability == 0.05 &
        Test %in% c("ExactBinomialPValue", "ConditionalCoveragePValue", "DQPValue"),
      .(Benchmark, Exposure, Test, AvailableTests, NominalRejections, HolmRejections)
    ],
    nrows = 100L
  )

################################################################################
# 21.4 Expected Shortfall Calibration
################################################################################

  cat("\nAGGREGATE 95% EXPECTED SHORTFALL CALIBRATION\n")

  print(
    aggregate_calibration[
      TailProbability == 0.05,
      .(
        Benchmark,
        Exposure,
        MeanVaRResidual,
        MeanESResidual,
        VaRHACPValue,
        ESHACPValue,
        JointHACPValue
      )
    ],
    digits = 7
  )

################################################################################
# 21.5 Direct and Indirect Forecasts
################################################################################

  cat("\nDIRECT VERSUS INDIRECT VAR-ES FORECAST COMPARISON\n")

  print(
    direct_indirect_risk_summary[
      TailProbability %in% c(0.05, 0.01),
      .(
        Comparison,
        Exposure,
        TailProbability,
        QuantileLossImprovementPercent,
        MeanFZScoreImprovement,
        ImprovedQuantileModels,
        ImprovedFZModels
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 21.6 GAS and Static Copulas
################################################################################

  cat("\nGAS VERSUS STATIC RISK FORECAST PERFORMANCE\n")

  print(
    gas_risk_comparison$Summary[,
      .(
        Exposure,
        TailProbability,
        ComparedModels,
        MeanQuantileLossImprovement,
        MeanFZScoreImprovement,
        ImprovedQuantileModels,
        ImprovedFZModels
      )
    ],
    digits = 7
  )

################################################################################
# 21.7 Comparisons within the Same Copula Family
################################################################################

  cat("\nSAME-FAMILY GAS VERSUS STATIC RISK FORECAST PERFORMANCE\n")

  print(
    same_family_risk$Summary[,
      .(
        Exposure,
        TailProbability,
        ComparedModels,
        MeanQuantileLossImprovement,
        MeanFZScoreImprovement,
        ImprovedQuantileModels,
        ImprovedFZModels
      )
    ],
    digits = 7
  )

################################################################################
# 21.8 Dependence and Independence
################################################################################

  cat("\nPRIMARY DEPENDENCE RISK FORECAST COMPARISONS\n")

  print(
    dependence_risk_summary[
      Framework == "BIC" & Scheme == "Fixed" & TailProbability %in% c(0.05, 0.01),
      .(
        Comparison,
        Exposure,
        TailProbability,
        MeanQuantileLossImprovement,
        MeanFZScoreImprovement,
        ImprovedFZModels
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 21.9 Sensitivity to the Fissler-Ziegel Scale
################################################################################

  cat("\nBEST MODELS ACROSS JOINT RISK SCORING FUNCTIONS\n")
  print(best_fz_models, digits = 7, nrows = 100L)

################################################################################
# 21.10 Direct ES Adjustments
################################################################################

  cat("\nDIRECT EXPECTED SHORTFALL NUMERICAL REFINEMENT\n")
  print(es_refinement_summary, digits = 7, nrows = 100L)

################################################################################
# 21.11 Final Summary and Validation
################################################################################

  cat("\n============================================================\n")
  cat("FINAL RISK MANAGEMENT SUMMARY\n")
  cat("============================================================\n")
  print(summary14, digits = 8, row.names = FALSE)

  cat("\nFINAL VALIDATION\n")
  cat("Original source checkpoints unchanged: TRUE\n")
  cat("Original model parameters retained: TRUE\n")
  cat("Original VaR forecasts retained: TRUE\n")
  cat("Original primary specifications retained: TRUE\n")
  cat("Direct ES forecasts analytically refined: TRUE\n")
  cat("Monte Carlo ES forecasts unchanged: TRUE\n")
  cat("Atom-aware VaR backtesting completed: TRUE\n")
  cat("Expected Shortfall calibration completed: TRUE\n")
  cat("Joint VaR-ES scoring completed: TRUE\n")
  cat("Risk inference inputs completed: TRUE\n")
  cat("Additional parameter estimations: 0\n")
  cat("Additional predictive simulations: 0\n")
  cat("Comparative formal inference performed: FALSE\n")
  cat("\nRuntime seconds:", round(runtime, 2), "\n")
  cat("Runtime minutes:", round(runtime / 60, 2), "\n")
  cat("Final checkpoint size (MB):", round(summary14$CheckpointSizeMB, 2), "\n")
  cat(
    "Risk inference inputs size (MB):",
    round(summary14$RiskInferenceInputsSizeMB, 2),
    "\n"
  )
  cat("\nFinal checkpoint:", checkpoint_path, "\n")
  cat("Risk inference inputs:", inference_path, "\n")
  cat("Completion record:", completion, "\n")

  cat("\n============================================================\n")

  cat("\nWEEKLY VERSUS FIXED | 95% AND 99%\n")
  print(weekly_display, row.names = FALSE, digits = 6)

  cat("\nReview file: ", review_path, "\n", sep = "")

  cat("\nScript 14 V2 completed. Use the validated v2 outputs for the remaining scripts.\n")
  invisible(summary14)
}


################################################################################
# 22. RUN RISK MANAGEMENT
################################################################################

run_risk_management_weekly()
