################################################################################
# 15 HEDGING
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Measure how much a hedge based on the Germany-Luxembourg (DE)
# day-ahead price reduces unexpected price movements in DK1, DK2,
# BE, NL and FR. Compare historical hedge ratios with ratios from
# static and GAS copulas. Prepare daily losses for Script 16.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Hedged exposure:
# For each delivery hour, subtract the forecast price from the realised
# price in each bidding zone. With a German hedge ratio of b, the
# remaining innovation is the local innovation minus b times the DE
# innovation. A unit hedge leaves the unexpected part of the spread.
#
# Hedge ratios:
# Divide the conditional covariance of the two prices by the conditional
# variance of the DE price. The main copula hedge uses the simulated
# correlation and the fitted marginal standard deviations from Script 12.
# Compare it with the raw simulation estimate and with the main ratio
# constrained to the interval [0, 2].
#
# Historical benchmarks:
# Compare the unhedged and unit positions with fixed, expanding,
# rolling 730-day and exponentially weighted ratios. The EWMA decay
# factor is 0.94. A separate rolling 365-day hedge updates weekly.
# The fixed hedge uses data through 30 December 2025. Daily and weekly
# historical windows end two days before delivery and two days before
# the start of the block, respectively. Model forecasts can use the
# preceding day's prices.
#
# Evaluation:
# Apply the main strategies to the same fixed BIC innovations. Also
# evaluate each model on its own innovations. Excluding two adjusted
# daylight-saving hours per pair leaves 37,190 eligible observations
# across 120 hourly series and 310 dates.
# Report reductions in variance and mean squared error, realised VaR
# and Expected Shortfall in both directions at 95% and 99% confidence,
# and changes in hedge ratios. The exercise measures statistical risk
# reduction. It uses no derivative prices or transaction costs.
#
# Reproducibility:
# Run the file after Script 14 (Weekly365 v2). The script requires
# data.table and ggplot2. It uses the saved model forecasts and
# simulations. A repeat run verifies both output files and the source
# checksums before returning the saved summary.
#
# Inputs:
# 02_ProcessedData/electricity_data.rds
# 06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds
# Weekly365 checkpoints for Scripts 09-14 in 06_Checkpoints/
# 04_Results/12_PredictiveSimulation_Weekly365/Supplementary/
# Corresponding completion records in 07_Logs/
#
# Outputs:
# 04_Results/15_Hedging_Weekly365/Tables/
# 04_Results/15_Hedging_Weekly365/Figures/
# 04_Results/15_Hedging_Weekly365/15_Weekly365_Review.txt
# 06_Checkpoints/15_Hedging_Weekly365/HedgingCheckpoint.rds
# 06_Checkpoints/15_Hedging_Weekly365/HedgingInferenceInputs.rds
# 07_Logs/15_Hedging_Weekly365_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# Start in the project folder or set THESIS_PROJECT_ROOT to its absolute path.
# The original console messages refer to this setup as Section 15.1.
run_hedging_weekly <- function(
    PROJECT_DIR = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
) {
  if (!dir.exists(PROJECT_DIR) && dir.exists("06_Checkpoints")) {
    PROJECT_DIR <- getwd()
  }

  if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints"))) {
    stop("Check PROJECT_DIR in Section 15.1. Cannot find 06_Checkpoints.")
  }

  previous_directory <- setwd(PROJECT_DIR)
  on.exit(setwd(previous_directory), add = TRUE)

  script_started <- Sys.time()

  cat("\nSCRIPT 15 | HEDGING | WEEKLY365\n")
  cat("Project folder: ", getwd(), "\n", sep = "")

################################################################################
# 1.2 Packages and Threads
################################################################################

  packages <- c("data.table", "ggplot2")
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
# 1.3 Hedging Settings
################################################################################

  # Fixed BIC innovations define the common exposure. Adaptive denotes weekly
  # marginal refits on a rolling 365-day window.
  settings <- list(
    Script = "15_Hedging_Weekly365",
    Version = "15_Hedging_Weekly365_V1",
    RefitFrequency = "Weekly",
    EstimationWindow = "Rolling",
    WindowDays = 365L,
    RefitDays = 7L,
    ForecastHorizon = 1L,
    HistoricalLagDays = 2L,
    Seed = 2027L,
    Tolerance = 1e-8,
    AbsoluteTolerance = 1e-6,
    RelativeTolerance = 1e-6,
    ImprovementTolerance = 1e-10,
    PrimaryFramework = "BIC",
    PrimaryScheme = "Fixed",
    PrimaryRoute = "FinalBIC",
    ReferenceZone = "DE",
    RollingWindowDays = 730L,
    MinimumHistoricalObservations = 250L,
    EWMALambda = 0.94,
    HedgeLowerBound = 0,
    HedgeUpperBound = 2,
    TailProbabilities = c(0.05, 0.01),
    MainTailProbability = 0.05,
    RecoveryPairID = "BE_DE_PH17",
    ExpectedObservations = 37200L,
    ExpectedEligibleObservations = 37190L,
    ExpectedPairHours = 120L,
    AdditionalParametricEstimations = 0L,
    AdditionalPredictiveSimulations = 0L
  )

################################################################################
# 1.4 Bidding Zones and Sample Dates
################################################################################

  zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
  reference_zone <- settings$ReferenceZone
  local_zones <- setdiff(zones, reference_zone)

  estimation_dates <- seq.Date(
    as.Date("2024-01-01"),
    as.Date("2025-12-31"),
    by = "day"
  )

  forecast_dates <- seq.Date(as.Date("2026-01-01"), as.Date("2026-11-06"), by = "day")
  n_test <- length(forecast_dates)

  stopifnot(length(estimation_dates) == 731L, n_test == 310L)

################################################################################
# 1.5 Weekly Refit Schedule
################################################################################

  # Start the first block on 1 January. This gives 44 full weeks and two
  # final delivery dates. The first rolling window covers 2025.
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
# 1.6 Active Estimation Windows
################################################################################

  # After a failed refit, use the last successful window. Before the first
  # successful refit, the original 2024-2025 estimates remain in force.
  check_active_window <- function(a) {
    a <- as.data.frame(a)
    stopifnot(
      all(c("Date", "Week", "EstimationStart", "EstimationEnd",
            "WeeklyRefitSuccessful", "AdaptiveFallback", "ParameterAgeDays") %in% names(a)),
      nrow(a) == n_test,
      all(as.Date(a$Date) == forecast_dates),
      all(as.character(a$Week) == weekly_schedule$Week[block_id]),
      all(a$AdaptiveFallback == !a$WeeklyRefitSuccessful)
    )
    ok <- as.logical(a$WeeklyRefitSuccessful[!duplicated(block_id)])
    last <- cummax(ifelse(ok, seq_along(ok), 0L))
    active <- 1L + last[block_id]
    start <- c(min(estimation_dates), weekly_schedule$EstimationStart)
    end <- c(max(estimation_dates), weekly_schedule$EstimationEnd)
    stopifnot(
      all(a$WeeklyRefitSuccessful == ok[block_id]),
      all(as.Date(a$EstimationStart) == start[active]),
      all(as.Date(a$EstimationEnd) == end[active]),
      all(a$ParameterAgeDays == as.integer(forecast_dates - end[active]))
    )
    invisible(TRUE)
  }

################################################################################
# 1.7 Output Folders and Files
################################################################################

  out <- "04_Results/15_Hedging_Weekly365"
  tab <- file.path(out, "Tables")
  fig <- file.path(out, "Figures")
  cpdir <- "06_Checkpoints/15_Hedging_Weekly365"

  checkpoint_path <- file.path(cpdir, "HedgingCheckpoint.rds")
  completion <- "07_Logs/15_Hedging_Weekly365_Completed.csv"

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

################################################################################
# 2.4 Hedge Ratio Bounds and Counts of Improvements
################################################################################

  constrain_hedge <- function(h) {
    pmax(settings$HedgeLowerBound, pmin(settings$HedgeUpperBound, h))
  }

  count_improvements <- function(x) {
    sum(x > settings$ImprovementTolerance, na.rm = TRUE)
  }


################################################################################
# 3. INPUT FILES AND CHECKPOINTS
################################################################################

################################################################################
# 3.1 Source Files and Completion Records
################################################################################

  source_paths <- c(
    Data = "02_ProcessedData/electricity_data.rds",
    MarginalDiagnostics =
      "06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds",
    MarginalForecasting =
      "06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds",
    DependenceForecasting =
      "06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingCheckpoint.rds",
    DirectSpreadForecasting =
      "06_Checkpoints/11_DirectSpreadForecasting_Weekly365/DirectSpreadForecastingCheckpoint.rds",
    ForecastInferenceInputs =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastInferenceInputs.rds",
    RiskInferenceInputs =
      "06_Checkpoints/14_RiskManagement_Weekly365_v2/RiskInferenceInputs.rds",
    PredictiveSimulation =
      "06_Checkpoints/12_PredictiveSimulation_Weekly365/PredictiveSimulationCheckpoint.rds",
    ForecastEvaluation =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastEvaluationCheckpoint.rds",
    RiskManagement =
      "06_Checkpoints/14_RiskManagement_Weekly365_v2/RiskManagementCheckpoint.rds",
    SupplementarySimulation =
      paste0(
        "04_Results/12_PredictiveSimulation_Weekly365/Supplementary/",
        "SupplementaryPredictiveSimulationResults.rds"
      )
  )

  source_logs <- c(
    MarginalDiagnostics = "07_Logs/03_MarginalDiagnostics_Completed.csv",
    MarginalForecasting = "07_Logs/09_MarginalForecasting_Weekly365_Completed.csv",
    DependenceForecasting =
      "07_Logs/10_DependenceForecasting_Weekly365_Completed.csv",
    DirectSpreadForecasting =
      "07_Logs/11_DirectSpreadForecasting_Weekly365_Completed.csv",
    PredictiveSimulation = "07_Logs/12_PredictiveSimulation_Weekly365_Completed.csv",
    ForecastEvaluation = "07_Logs/13_ForecastEvaluation_Weekly365_Completed.csv",
    RiskManagement = "07_Logs/14_RiskManagement_Weekly365_v2_Completed.csv",
    SupplementarySimulation =
      "07_Logs/12_PredictiveSimulation_Weekly365_Supplementary_Completed.csv"
  )

  required_files <- c(source_paths, source_logs)

  if (any(!file.exists(required_files))) {
    stop(
      "Missing inputs. Check Script 12.40, Script 13 and Script 14 V2.\n",
      paste(required_files[!file.exists(required_files)], collapse = "\n")
    )
  }

  source_hashes <- setNames(md5(source_paths), names(source_paths))
  source_log_hashes <- setNames(md5(source_logs), names(source_logs))

################################################################################
# 3.2 Verification of a Previous Run
################################################################################

  inference_path <- file.path(cpdir, "HedgingInferenceInputs.rds")
  review_path <- file.path(out, "15_Weekly365_Review.txt")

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
      identical(record$HedgeInferenceInputsMD5, md5(inference_path))
  }

  # Restore a pending completion record only if both saved files match it.
  if (file.exists(checkpoint_path) && !file.exists(completion)) {
    if (!verified_run(pending_log)) {
      stop("Unpaired Script 15 checkpoint. Existing files preserved in ", cpdir)
    }
    stopifnot(file.rename(pending_log, completion))
  }

  if (file.exists(completion)) {
    if (!verified_run(completion)) {
      stop("Script 15 log and output checksums disagree. Existing files preserved.")
    }
    previous <- readRDS(checkpoint_path)
    if (!identical(previous$SourceMD5, source_hashes) ||
        !identical(previous$SourceLogMD5, source_log_hashes)) {
      stop("Sources changed since Script 15 completed. Prior results preserved.")
    }
    if (!file.exists(review_path) && length(previous$ReviewLines)) {
      writeLines(previous$ReviewLines, review_path)
    }
    cat("\nScript 15 already completed. Both saved files verified.\n")
    cat("Review file: ", review_path, "\n", sep = "")
    return(invisible(previous$Summary))
  }

################################################################################
# 3.3 Source Checksums
################################################################################

  source_validation_list <- list()

  for (nm in names(source_logs)) {
    record <- read.csv(source_logs[[nm]], colClasses = "character")
    stopifnot(nrow(record) == 1L, identical(toupper(record$Completed), "TRUE"))
    checksum_fields <- if (nm == "SupplementarySimulation") {
      intersect("SupplementaryResultsMD5", names(record))
    } else {
      intersect(
        c("CheckpointMD5", "FinalCheckpointMD5", "CheckpointHash"),
        names(record)
      )
    }
    if (nm != "MarginalDiagnostics" && !length(checksum_fields)) {
      stop("Missing saved checksum in ", source_logs[[nm]])
    }
    if (nm == "ForecastEvaluation") {
      stopifnot(
        identical(record$InferenceInputsMD5, source_hashes[["ForecastInferenceInputs"]])
      )
    }
    if (nm == "RiskManagement") {
      stopifnot(
        identical(record$Version, "14_RiskManagement_Weekly365_V2"),
        identical(record$RiskInferenceInputsMD5, source_hashes[["RiskInferenceInputs"]])
      )
    }
    if (nm == "SupplementarySimulation") {
      stopifnot(
        identical(record$PredictiveSimulationCheckpointMD5,
                  source_hashes[["PredictiveSimulation"]])
      )
    }
    for (field in checksum_fields) {
      stopifnot(
        identical(
          tolower(as.character(record[[field]])),
          tolower(source_hashes[[nm]])
        )
      )
    }
    source_validation_list[[nm]] <- data.table(
      Source = nm,
      MD5 = source_hashes[[nm]],
      CompletionVerified = TRUE,
      HistoricalChecksumVerified = length(checksum_fields) > 0L
    )
  }

  source_validation <- rbindlist(source_validation_list)

  stopifnot(
    all(
      source_validation[
        Source %in% c(
          "PredictiveSimulation",
          "ForecastEvaluation",
          "RiskManagement",
          "SupplementarySimulation"
        ),
        HistoricalChecksumVerified
      ]
    )
  )

  write_table(source_validation, "01_SourceCheckpointValidation")

  announce("Source completion records validated.")

################################################################################
# 3.4 Risk Management Results from Script 14
################################################################################

  # Use the v2 results from Script 14. Check the original forecast sources,
  # exception counts and weekly fallback flags before comparing hedges.
  risk_management <- readRDS(source_paths[["RiskManagement"]])

  stopifnot(
    isTRUE(risk_management$RiskManagementCompleted),
    isTRUE(risk_management$NumericalValidationCompleted),
    isTRUE(risk_management$RiskInferenceInputsCompleted),
    isTRUE(risk_management$OriginalPrimarySpecificationsRetained),
    identical(
      risk_management$PredictiveSimulationCheckpointMD5,
      source_hashes[["PredictiveSimulation"]]
    ),
    identical(
      risk_management$ForecastEvaluationCheckpointMD5,
      source_hashes[["ForecastEvaluation"]]
    )
  )

  risk_management_summary <- risk_management$Summary
  validate_calendar(risk_management, "Script 14 V2")
  upstream <- c(
    "MarginalForecasting", "DependenceForecasting", "DirectSpreadForecasting",
    "PredictiveSimulation", "ForecastEvaluation", "SupplementarySimulation"
  )
  files14 <- c(upstream, "ForecastInferenceInputs")
  coverage <- as.data.frame(risk_management$CoverageReconciliation)

  stopifnot(
    identical(risk_management$Settings$Version, "14_RiskManagement_Weekly365_V2"),
    identical(risk_management$SourceMD5[files14], source_hashes[files14]),
    identical(risk_management$SourceLogMD5[upstream], source_log_hashes[upstream]),
    identical(risk_management$RiskInferenceInputsMD5, source_hashes[["RiskInferenceInputs"]]),
    nrow(coverage) == 48L,
    all(coverage$Observations == settings$ExpectedEligibleObservations),
    all(coverage$TestedHits == coverage$RandomizedViolations),
    all(abs(coverage$ExpectedViolations - coverage$Observations *
            coverage$TailProbability) <= settings$Tolerance),
    all(abs(coverage$ActualExpectedRatio - coverage$TestedHits /
            coverage$ExpectedViolations) <= settings$Tolerance)
  )
  weekly_input_audit <- as.data.frame(risk_management$WeeklyInputAudit)
  gas_selection <- as.data.table(risk_management$WeeklyGASSelectionAudit)
  fallback_exposure <- as.data.table(risk_management$FallbackExposure)
  fallback_exposure[, Date := as.Date(Date)]
  stopifnot(
    nrow(fallback_exposure) == settings$ExpectedEligibleObservations,
    !anyDuplicated(fallback_exposure, by = c("PairID", "Date")),
    nrow(gas_selection) == 39L,
    !anyDuplicated(gas_selection$PairID),
    all(gas_selection$Unchanged)
  )

  rm(risk_management)
  invisible(gc())

  announce("Script 14 risk management checkpoint validated.")

################################################################################
# 3.5 Forecast Evaluation Results from Script 13
################################################################################

  forecast_evaluation <- readRDS(source_paths[["ForecastEvaluation"]])
  stopifnot(
    isTRUE(forecast_evaluation$ForecastEvaluationCompleted),
    isTRUE(forecast_evaluation$StatisticalInferenceInputsCompleted),
    identical(
      forecast_evaluation$PredictiveSimulationCheckpointMD5,
      source_hashes[["PredictiveSimulation"]]
    )
  )
  forecast_evaluation_summary <- forecast_evaluation$Summary
  validate_calendar(forecast_evaluation, "Script 13")
  stopifnot(
    identical(forecast_evaluation$SourceMD5[["Data"]], source_hashes[["Data"]]),
    identical(forecast_evaluation$DirectSpreadForecastingCheckpointMD5,
              source_hashes[["DirectSpreadForecasting"]]),
    isTRUE(all.equal(as.data.frame(forecast_evaluation$WeeklyInputAudit),
                     weekly_input_audit, check.attributes = FALSE))
  )

  rm(forecast_evaluation)
  invisible(gc())

  announce("Script 13 forecast evaluation checkpoint validated.")

################################################################################
# 3.6 Hedge Ratios and Price Innovations from Script 12
################################################################################

  # Each hedge ratio uses the information available before the delivery
  # price enters the GAS update. Weekly refits leave the GAS state intact.
  simulation <- readRDS(source_paths[["PredictiveSimulation"]])

  stopifnot(
    isTRUE(simulation$PredictiveSimulationCompleted),
    isTRUE(simulation$NumericalValidationCompleted),
    isTRUE(simulation$HedgeInputsCompleted),
    identical(
      simulation$MarginalForecastingCheckpointMD5,
      source_hashes[["MarginalForecasting"]]
    ),
    identical(
      simulation$DependenceForecastingCheckpointMD5,
      source_hashes[["DependenceForecasting"]]
    ),
    nrow(simulation$Forecasts) == 1249920L,
    nrow(simulation$ModelGrid) == 2880L,
    nrow(simulation$RouteMap) == 4800L
  )

  validate_calendar(simulation, "Script 12")
  stopifnot(
    identical(simulation$DirectSpreadForecastingCheckpointMD5,
              source_hashes[["DirectSpreadForecasting"]]),
    isTRUE(all.equal(validate_weekly_input(simulation), weekly_input_audit,
                     check.attributes = FALSE))
  )
  write_table(weekly_schedule, "01a_WeeklySchedule")
  write_table(weekly_input_audit, "01b_WeeklyInputAudit")

  required_simulation_columns <- c(
    "ForecastID",
    "ModelID",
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
    "PrimarySelected",
    "NumericallyRecovered",
    "RealizedSpread",
    "MarginalVarianceA",
    "MarginalVarianceB",
    "SimulatedMarginalVarianceA",
    "SimulatedMarginalVarianceB",
    "SimulatedCovariance",
    "SimulatedCorrelation",
    "MomentAdjustedCovariance",
    "VarianceRatioA",
    "VarianceRatioB",
    "HedgeRatio",
    "HedgeRatioRaw",
    "HedgeRatioConstrained",
    "RealizedInnovationA",
    "RealizedInnovationB",
    "RealizedHedgedInnovation",
    "RealizedConstrainedInnovation",
    "ConditionalHedgedVariance",
    "ConditionalConstrainedVariance",
    "Week", "ForecastOrigin", "StateInformationEnd", "Simulations",
    "BacktestEligible",
    "DSTAdjusted",
    "AnyMarginalFallback",
    "Valid"
  )

  forecast_source <- simulation$Forecasts
  setDT(forecast_source)
  missing_columns <- setdiff(required_simulation_columns, names(forecast_source))

  if (length(missing_columns)) {
    stop("Missing simulation hedge fields: ", paste(missing_columns, collapse = ", "))

  }
  hedge_source <- forecast_source[, ..required_simulation_columns]
  route_map <- as.data.table(simulation$RouteMap)
  model_grid <- as.data.table(simulation$ModelGrid)
  recovered_ids <- as.character(simulation$NumericallyRecoveredForecastIDs)

  rm(simulation, forecast_source)
  invisible(gc())

  hedge_source[, Date := as.Date(Date)]
  hedge_source[, PH := normalize_ph(PH)]
  setkey(
    hedge_source,
    ForecastID,
    PairID,
    Date
  )

  stopifnot(
    nrow(hedge_source) == 1249920L,
    all(hedge_source$Valid),
    !anyDuplicated(hedge_source[, .(ForecastID, PairID, Date)]),
    all(is.finite(hedge_source$HedgeRatio)),
    all(is.finite(hedge_source$HedgeRatioRaw)),
    all(hedge_source$MarginalVarianceA > 0),
    all(hedge_source$MarginalVarianceB > 0)
  )

  calendar_index <- match(hedge_source$Date, forecast_dates)
  stopifnot(
    !anyNA(calendar_index),
    all(as.character(hedge_source$Week) == weekly_schedule$Week[block_id[calendar_index]]),
    all(as.Date(hedge_source$ForecastOrigin) == hedge_source$Date - 1L),
    all(as.Date(hedge_source$StateInformationEnd) == hedge_source$Date - 1L),
    all(hedge_source$Simulations == 10000L),
    all(hedge_source$BacktestEligible == (hedge_source$DSTAdjusted == 0))
  )
  hedge_source[, c("Week", "ForecastOrigin", "StateInformationEnd", "Simulations") := NULL]

  rm(calendar_index)

  announce("Script 12 conditional covariance estimates recovered.")

################################################################################
# 3.7 Supplementary Hedging Results from Script 12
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
  supplementary_summary <- supplementary$Summary
  same_family_audit <- as.data.table(supplementary$SameFamilyComparatorAudit)
  preliminary_hedge_effectiveness <- as.data.table(
    supplementary$PreliminaryHedgeEffectiveness
  )
  monte_carlo_candidates <- as.data.table(
    supplementary$SimulationSensitivityCandidates
  )

  rm(supplementary)
  invisible(gc())

  announce("Supplementary realized hedge results recovered.")


################################################################################
# 4. VALIDATION OF HEDGE INPUTS
################################################################################

################################################################################
# 4.1 Adjusted, Raw and Constrained Hedge Ratios
################################################################################

  # A denotes the local price and B the German price. The raw ratio uses
  # the simulated covariance and German variance. The adjusted ratio uses
  # the simulated correlation and the fitted standard deviations.
  hedge_source[,
    ReconstructedAdjustedHedge := MomentAdjustedCovariance / MarginalVarianceB
  ]
  hedge_source[,
    ReconstructedRawHedge := SimulatedCovariance / SimulatedMarginalVarianceB
  ]
  hedge_source[, ReconstructedConstrainedHedge := constrain_hedge(HedgeRatio)]
  assert_numeric_equal(
    hedge_source$HedgeRatio,
    hedge_source$ReconstructedAdjustedHedge,
    "Adjusted hedge ratio reconstruction"
  )
  assert_numeric_equal(
    hedge_source$HedgeRatioRaw,
    hedge_source$ReconstructedRawHedge,
    "Raw hedge ratio reconstruction"
  )
  assert_numeric_equal(
    hedge_source$HedgeRatioConstrained,
    hedge_source$ReconstructedConstrainedHedge,
    "Constrained hedge ratio reconstruction"
  )
  maximum_adjusted_hedge_error <- max(
    abs(hedge_source$HedgeRatio - hedge_source$ReconstructedAdjustedHedge)
  )
  maximum_raw_hedge_error <- max(
    abs(hedge_source$HedgeRatioRaw - hedge_source$ReconstructedRawHedge)
  )
  maximum_constrained_hedge_error <- max(
    abs(hedge_source$HedgeRatioConstrained - hedge_source$ReconstructedConstrainedHedge)
  )

################################################################################
# 4.2 Realised Hedged Innovations
################################################################################

  adjusted_innovation_reconstruction <-
    hedge_source$RealizedInnovationA -
    hedge_source$HedgeRatio * hedge_source$RealizedInnovationB
  constrained_innovation_reconstruction <-
    hedge_source$RealizedInnovationA -
    hedge_source$HedgeRatioConstrained * hedge_source$RealizedInnovationB

  assert_numeric_equal(
    hedge_source$RealizedHedgedInnovation,
    adjusted_innovation_reconstruction,
    "Adjusted hedged innovation reconstruction"
  )
  assert_numeric_equal(
    hedge_source$RealizedConstrainedInnovation,
    constrained_innovation_reconstruction,
    "Constrained hedged innovation reconstruction"
  )

  maximum_hedged_innovation_error <- max(
    abs(hedge_source$RealizedHedgedInnovation - adjusted_innovation_reconstruction)
  )
  maximum_constrained_innovation_error <- max(
    abs(
      hedge_source$RealizedConstrainedInnovation -
        constrained_innovation_reconstruction
    )
  )

################################################################################
# 4.3 Conditional Hedged Variances
################################################################################

  # The conditional variance is Var(A) + b^2 Var(DE) - 2b Cov(A, DE).
  conditional_adjusted_variance <-
    hedge_source$MarginalVarianceA +
    hedge_source$HedgeRatio^2 * hedge_source$MarginalVarianceB -
    2 * hedge_source$HedgeRatio * hedge_source$MomentAdjustedCovariance

  conditional_constrained_variance <-
    hedge_source$MarginalVarianceA +
    hedge_source$HedgeRatioConstrained^2 * hedge_source$MarginalVarianceB -
    2 * hedge_source$HedgeRatioConstrained * hedge_source$MomentAdjustedCovariance

  assert_numeric_equal(
    hedge_source$ConditionalHedgedVariance,
    conditional_adjusted_variance,
    "Conditional adjusted hedge variance"
  )
  assert_numeric_equal(
    hedge_source$ConditionalConstrainedVariance,
    conditional_constrained_variance,
    "Conditional constrained hedge variance"
  )

  maximum_conditional_variance_error <- max(
    abs(hedge_source$ConditionalHedgedVariance - conditional_adjusted_variance)
  )

################################################################################
# 4.4 Covariance Bounds and Numerical Checks
################################################################################

  # Bound the covariance by the product of the standard deviations.
  covariance_limit <-
    sqrt(hedge_source$MarginalVarianceA) * sqrt(hedge_source$MarginalVarianceB)

  stopifnot(
    all(
      abs(hedge_source$MomentAdjustedCovariance) <=
        covariance_limit +
        settings$AbsoluteTolerance + settings$RelativeTolerance * covariance_limit
    ),
    all(hedge_source$ConditionalHedgedVariance >= -settings$AbsoluteTolerance)
  )

  hedge_numerical_audit <- data.table(
    ForecastRecords = nrow(hedge_source),
    MaximumAdjustedHedgeError = maximum_adjusted_hedge_error,
    MaximumRawHedgeError = maximum_raw_hedge_error,
    MaximumConstrainedHedgeError = maximum_constrained_hedge_error,
    MaximumHedgedInnovationError = maximum_hedged_innovation_error,
    MaximumConstrainedInnovationError = maximum_constrained_innovation_error,
    MaximumConditionalVarianceError = maximum_conditional_variance_error,
    Valid = TRUE
  )

  write_table(hedge_numerical_audit, "02_HedgeNumericalValidation")
  hedge_source[,
    c(
      "ReconstructedAdjustedHedge",
      "ReconstructedRawHedge",
      "ReconstructedConstrainedHedge"
    ) := NULL
  ]

  rm(
    adjusted_innovation_reconstruction,
    constrained_innovation_reconstruction,
    conditional_adjusted_variance,
    conditional_constrained_variance,
    covariance_limit
  )
  invisible(gc())

  announce("Conditional hedge ratios and variances: PASSED")


################################################################################
# 5. DEPENDENCE MODELS AND SELECTION RULES
################################################################################

################################################################################
# 5.1 Forecast Specifications
################################################################################

  route_definitions <- unique(route_map[, .(Framework, Scheme, Dimension, Route)])
  setorder(route_definitions, Framework, Scheme, Dimension, Route)
  route_definitions[,
    EvaluationID := paste(Framework, Scheme, Dimension, Route, sep = "__")
  ]
  stopifnot(nrow(route_definitions) == 56L)
  write_table(route_definitions, "03_HedgeRouteDefinitions")

################################################################################
# 5.2 Forecasts by Model and Delivery Date
################################################################################

  # Several selection rules can use the same fitted model. The route map
  # links each rule to its forecasts for the 120 hourly spread series.
  get_route <- function(framework_name, scheme_name, dimension_value, route_name) {
    ids <- route_map[
      Framework == framework_name &
        Scheme == scheme_name & Dimension == dimension_value & Route == route_name,
      unique(ForecastID)
    ]
    expected_models <- if (dimension_value == 2L) {
      120L
    } else {
      24L
    }
    if (length(ids) != expected_models) {
      stop(
        "Unexpected route count: ",
        framework_name,
        " | ",
        scheme_name,
        " | ",
        dimension_value,
        " | ",
        route_name
      )
    }
    a <- hedge_source[ForecastID %in% ids]
    stopifnot(
      nrow(a) == 37200L,
      uniqueN(a$PairID) == 120L,
      !anyDuplicated(a[, .(PairID, Date)])
    )
    a
  }


################################################################################
# 6. COMMON EXPOSURE FOR HEDGE COMPARISONS
################################################################################

################################################################################
# 6.1 Local and German Innovations under Fixed BIC
################################################################################

  # Hold the local and German price innovations fixed when comparing hedge
  # ratios. A change in the price forecast also changes the exposure.
  primary_source <- get_route("BIC", "Fixed", 2L, "FinalBIC")

  common_exposure <- primary_source[,
    .(
      PairID,
      Pair,
      PH,
      Date,
      RealizedSpread,
      InnovationA = RealizedInnovationA,
      InnovationDE = RealizedInnovationB,
      BacktestEligible,
      DSTAdjusted
    )
  ]

  setkey(common_exposure, PairID, Date)

  stopifnot(
    nrow(common_exposure) == 37200L,
    sum(common_exposure$BacktestEligible == 1) == 37190L,
    !anyDuplicated(common_exposure[, .(PairID, Date)])
  )

################################################################################
# 6.2 Agreement across Copulas with Common Margins
################################################################################

  # With common marginal forecasts, the copula changes the hedge ratio
  # while the two realised price innovations stay the same.
  exposure_equivalence <- hedge_source[,
    .(
      Forecasts = .N,
      PH = PH[1L],
      InnovationA = RealizedInnovationA[1L],
      InnovationDE = RealizedInnovationB[1L],
      PairFallback = as.logical(AnyMarginalFallback[1L]),
      Eligible = as.logical(BacktestEligible[1L]),
      EligibilityDisagreement = any(BacktestEligible != BacktestEligible[1L]),
      FallbackDisagreement = any(AnyMarginalFallback != AnyMarginalFallback[1L]),
      MaximumInnovationADifference =
        max(RealizedInnovationA) - min(RealizedInnovationA),
      MaximumInnovationDEDifference =
        max(RealizedInnovationB) - min(RealizedInnovationB),
      MaximumRealizedSpreadDifference = max(RealizedSpread) - min(RealizedSpread)
    ),
    by = .(Framework, Scheme, PairID, Date)
  ]

  stopifnot(
    nrow(exposure_equivalence) == 4L * 37200L,
    all(exposure_equivalence$MaximumInnovationADifference <= settings$Tolerance),
    all(exposure_equivalence$MaximumInnovationDEDifference <= settings$Tolerance),
    all(exposure_equivalence$MaximumRealizedSpreadDifference <= settings$Tolerance)
  )

  write_table(exposure_equivalence, "04_WithinFrameworkExposureEquivalence")

################################################################################
# 6.3 Verification against Marginal Forecasts from Script 09
################################################################################

  marginal_forecasting <- readRDS(source_paths[["MarginalForecasting"]])
  stopifnot(
    isTRUE(marginal_forecasting$ForecastingCompleted),
    isTRUE(marginal_forecasting$NumericalValidationCompleted),
    isTRUE(marginal_forecasting$OriginalModelSpecificationsRetained)
  )
  marginal_records <- as.data.table(marginal_forecasting$Forecasts)

  required_marginal_columns <- c(
    "ForecastID", "Week", "EstimationStart", "EstimationEnd",
    "ForecastOrigin", "StateInformationEnd", "ParameterAgeDays",
    "AdaptiveFallback", "WeeklyRefitSuccessful",
    "Framework",
    "Scheme",
    "Zone",
    "PH",
    "Date",
    "RealizedPrice",
    "ConditionalMean",
    "Innovation",
    "BacktestEligible"
  )

  stopifnot(all(required_marginal_columns %in% names(marginal_records)))
  marginal_records <- marginal_records[, ..required_marginal_columns]
  validate_calendar(marginal_forecasting, "Script 09")
  stopifnot(
    isTRUE(marginal_forecasting$TemporalAuditCompleted),
    identical(marginal_forecasting$SourceMD5[["Data"]], source_hashes[["Data"]]),
    identical(marginal_forecasting$MarginalDiagnosticsCheckpointMD5,
              source_hashes[["MarginalDiagnostics"]])
  )

  rm(marginal_forecasting)
  invisible(gc())
  marginal_records[, Date := as.Date(Date)]
  marginal_records[, PH := normalize_ph(PH)]
  assert_numeric_equal(
    marginal_records$Innovation,
    marginal_records$RealizedPrice - marginal_records$ConditionalMean,
    "Marginal forecast innovation reconstruction"
  )
  primary_marginal <- marginal_records[Framework == "BIC" & Scheme == "Fixed"]
  stopifnot(nrow(primary_marginal) == 6L * 24L * 310L)

  primary_local <- primary_marginal[
    Zone != reference_zone,
    .(
      PairID = paste0(Zone, "_DE_PH", sprintf("%02d", PH)),
      Date,
      IndependentInnovationA = Innovation
    )
  ]
  primary_german <- primary_marginal[
    Zone == reference_zone,
    .(PH, Date, IndependentInnovationDE = Innovation)
  ]

  exposure_validation <- merge(
    common_exposure,
    primary_local,
    by = c("PairID", "Date")
  )

  exposure_validation <- merge(
    exposure_validation,
    primary_german,
    by = c("PH", "Date")
  )
  stopifnot(nrow(exposure_validation) == 37200L)
  assert_numeric_equal(
    exposure_validation$InnovationA,
    exposure_validation$IndependentInnovationA,
    "Local exposure reconstruction"
  )
  assert_numeric_equal(
    exposure_validation$InnovationDE,
    exposure_validation$IndependentInnovationDE,
    "German exposure reconstruction"
  )

  maximum_exposure_error <- max(
    abs(exposure_validation$InnovationA - exposure_validation$IndependentInnovationA),
    abs(exposure_validation$InnovationDE - exposure_validation$IndependentInnovationDE)
  )

  write_table(
    data.table(
      Observations = nrow(exposure_validation),
      MaximumExposureError = maximum_exposure_error,
      Valid = TRUE
    ),
    "05_IndependentMarginalExposureValidation"
  )

  rm(primary_marginal, primary_local, primary_german, exposure_validation)
  invisible(gc())

  announce("Common realized hedge exposure: PASSED")

################################################################################
# 6.4 Fixed and Weekly Innovations under BIC and AIC
################################################################################

  # Reconstruct the active windows and fallback flags from the marginal
  # forecasts under both selection criteria and estimation schedules.
  setorder(marginal_records, ForecastID, Date)
  stopifnot(
    nrow(marginal_records) == 576L * n_test,
    !anyDuplicated(marginal_records, by = c("ForecastID", "Date")),
    all(as.Date(marginal_records$ForecastOrigin) == marginal_records$Date - 1L),
    all(as.Date(marginal_records$StateInformationEnd) == marginal_records$Date - 1L),
    !any(exposure_equivalence$EligibilityDisagreement),
    !any(exposure_equivalence$FallbackDisagreement)
  )
  active_check <- marginal_records[
    Scheme == "Adaptive",
    .(
      Valid = check_active_window(.SD),
      FallbackDays = sum(AdaptiveFallback),
      FallbackBlocks = sum(AdaptiveFallback[!duplicated(block_id)]),
      MaximumAgeDays = max(ParameterAgeDays)
    ),
    by = ForecastID
  ]
  stopifnot(
    nrow(active_check) == 288L,
    all(active_check$Valid),
    sum(active_check$FallbackDays) == weekly_input_audit$FallbackForecasts[1L],
    sum(active_check$FallbackBlocks) == weekly_input_audit$FallbackBlocks[1L],
    max(active_check$MaximumAgeDays) == weekly_input_audit$MaximumAgeDays[1L]
  )
  write_table(active_check, "05a_ActiveWeeklyWindows")

  margin_pairs <- merge(
    marginal_records[
      Zone != reference_zone,
      .(Framework, Scheme, PH, Date, PairID = sprintf("%s_DE_PH%02d", Zone, PH),
        LocalInnovation = Innovation, LocalFallback = AdaptiveFallback,
        EligibleLocal = BacktestEligible)
    ],
    marginal_records[
      Zone == reference_zone,
      .(Framework, Scheme, PH, Date, GermanInnovation = Innovation,
        GermanFallback = AdaptiveFallback, EligibleDE = BacktestEligible)
    ],
    by = c("Framework", "Scheme", "PH", "Date")
  )

  margin_check <- merge(
    exposure_equivalence,
    margin_pairs,
    by = c("Framework", "Scheme", "PH", "PairID", "Date"),
    all = TRUE
  )
  stopifnot(
    nrow(margin_check) == 4L * settings$ExpectedObservations,
    all(margin_check$PairFallback ==
          (margin_check$LocalFallback | margin_check$GermanFallback)),
    all(abs(margin_check$InnovationA - margin_check$LocalInnovation) <= settings$Tolerance),
    all(abs(margin_check$InnovationDE - margin_check$GermanInnovation) <= settings$Tolerance),
    all(margin_check$EligibleLocal == margin_check$EligibleDE),
    all(margin_check$Eligible == margin_check$EligibleLocal)
  )
  weekly_status <- margin_check[
    Framework == "BIC" & Scheme == "Adaptive" & EligibleLocal == 1,
    .(PairID, PH, Date, PairFallback)
  ]
  weekly_status[, AnySixFallback := any(PairFallback), by = .(PH, Date)]
  status_check <- merge(
    weekly_status,
    fallback_exposure[, .(PairID, Date, PairFallback, AnySixFallback)],
    by = c("PairID", "Date"),
    all = TRUE
  )
  stopifnot(
    nrow(status_check) == settings$ExpectedEligibleObservations,
    all(status_check$PairFallback.x == status_check$PairFallback.y),
    all(status_check$AnySixFallback.x == status_check$AnySixFallback.y)
  )

  rm(margin_pairs, margin_check, status_check)

  announce("Weekly windows, innovations and fallback indicators reconciled.")


################################################################################
# 7. IN-SAMPLE PRICE INNOVATIONS
################################################################################

################################################################################
# 7.1 BIC Residuals from Script 03
################################################################################

  # These are filtered residuals from the estimation sample. They provide
  # the initial history for the conventional hedge ratios.
  marginal_diagnostics <- readRDS(source_paths[["MarginalDiagnostics"]])
  stopifnot(isTRUE(marginal_diagnostics$PITDiagnosticsCompleted))
  historical_bic <- as.data.table(marginal_diagnostics$MarginalPIT)
  required_historical_columns <- c(
    "SeriesID",
    "Zone",
    "PH",
    "Date",
    "Price",
    "ConditionalMean",
    "Residual"
  )
  missing_historical_columns <- setdiff(
    required_historical_columns,
    names(historical_bic)
  )

  if (length(missing_historical_columns)) {
    stop(
      "Missing historical residual fields: ",
      paste(missing_historical_columns, collapse = ", ")
    )
  }
  historical_bic <- historical_bic[, ..required_historical_columns]

  rm(marginal_diagnostics)
  invisible(gc())
  historical_bic[, Date := as.Date(Date)]
  historical_bic[, PH := normalize_ph(PH)]

  stopifnot(
    nrow(historical_bic) == 105264L,
    uniqueN(historical_bic$SeriesID) == 144L,
    all(historical_bic$Date %in% estimation_dates),
    all(is.finite(historical_bic$Residual)),
    !anyDuplicated(historical_bic[, .(Zone, PH, Date)])
  )

  assert_numeric_equal(
    historical_bic$Residual,
    historical_bic$Price - historical_bic$ConditionalMean,
    "Original in-sample residual reconstruction"
  )

################################################################################
# 7.2 Daylight-Saving Adjustments
################################################################################

  # Use the delivery calendar to identify the adjusted hour on each
  # clock-change date.
  electricity_data <- as.data.table(readRDS(source_paths[["Data"]]))
  stopifnot(all(c("Date", "PH", "DSTAdjusted") %in% names(electricity_data)))
  electricity_data[, Date := as.Date(Date)]
  electricity_data[, PH := normalize_ph(PH)]
  historical_eligibility <- electricity_data[
    Date %in% estimation_dates,
    .(Date, PH, DSTAdjusted)
  ]

  stopifnot(
    nrow(historical_eligibility) == 17544L,
    !anyDuplicated(historical_eligibility[, .(Date, PH)])
  )

  historical_bic <- merge(
    historical_bic,
    historical_eligibility,
    by = c("Date", "PH"),
    all.x = TRUE
  )

  stopifnot(!anyNA(historical_bic$DSTAdjusted))
  historical_bic[, BacktestEligible := !DSTAdjusted]

################################################################################
# 7.3 Local and German Residuals by Delivery Hour
################################################################################

  historical_local <- historical_bic[
    Zone != reference_zone,
    .(
      PairID = paste0(Zone, "_DE_PH", sprintf("%02d", PH)),
      Pair = paste0(Zone, "-DE"),
      PH,
      Date,
      InnovationA = Residual,
      BacktestEligible
    )
  ]

  historical_german <- historical_bic[
    Zone == reference_zone,
    .(PH, Date, InnovationDE = Residual)
  ]

  historical_exposure <- merge(
    historical_local,
    historical_german,
    by = c("PH", "Date")
  )
  setorder(historical_exposure, PairID, Date)
  stopifnot(
    nrow(historical_exposure) == 120L * 731L,
    sum(historical_exposure$BacktestEligible) == 87700L,
    all(is.finite(historical_exposure$InnovationA)),
    all(is.finite(historical_exposure$InnovationDE))
  )

  historical_innovation_audit <- historical_exposure[,
    .(
      Observations = .N,
      EligibleObservations = sum(BacktestEligible),
      FirstDate = min(Date),
      LastDate = max(Date),
      MeanInnovationA = mean(InnovationA[BacktestEligible]),
      MeanInnovationDE = mean(InnovationDE[BacktestEligible])
    ),
    by = .(PairID, Pair, PH)
  ]

  write_table(historical_innovation_audit, "06_HistoricalInnovationValidation")

  rm(
    historical_bic,
    historical_local,
    historical_german,
    electricity_data,
    historical_eligibility
  )
  invisible(gc())

  announce("Original BIC in-sample innovations recovered.")


################################################################################
# 8. HISTORICAL HEDGE ESTIMATORS
################################################################################

################################################################################
# 8.1 Sample Covariance and Variance
################################################################################

  # Estimate the ratio from centred local and German innovations. Require
  # at least 250 eligible observations in the historical window.
  historical_covariance_hedge <- function(a, b) {
    stopifnot(
      length(a) == length(b),
      length(a) >= settings$MinimumHistoricalObservations,
      all(is.finite(a)),
      all(is.finite(b))
    )
    variance_b <- var(b)
    stopifnot(is.finite(variance_b), variance_b > 0)
    covariance_ab <- cov(a, b)
    result <- list(
      HedgeRatio = covariance_ab / variance_b,
      Covariance = covariance_ab,
      VarianceA = var(a),
      VarianceDE = variance_b,
      Observations = length(a)
    )
    stopifnot(is.finite(result$HedgeRatio))
    result
  }

################################################################################
# 8.2 Exponentially Weighted Second Moments
################################################################################

  # Treat innovations as having zero conditional means. Weight their
  # cross-products and the squared German innovations by calendar age.
  # An excluded hour leaves the age of earlier observations unchanged.
  ewma_covariance_hedge <- function(
      a,
      b,
      dates,
      origin,
      lambda = settings$EWMALambda
  ) {
    stopifnot(
      length(a) == length(b),
      length(a) == length(dates),
      length(a) >= settings$MinimumHistoricalObservations,
      all(dates < origin),
      lambda > 0,
      lambda < 1
    )

    ages <- as.numeric(origin - dates) - 1
    stopifnot(all(ages >= 0))
    weights <- lambda^ages
    weights <- weights / sum(weights)
    covariance_ab <- sum(weights * a * b)
    variance_a <- sum(weights * a^2)
    variance_b <- sum(weights * b^2)
    stopifnot(is.finite(variance_b), variance_b > 0)
    list(
      HedgeRatio = covariance_ab / variance_b,
      Covariance = covariance_ab,
      VarianceA = variance_a,
      VarianceDE = variance_b,
      Observations = length(a),
      EffectiveObservations = 1 / sum(weights^2)
    )
  }

################################################################################
# 8.3 Numerical Checks for the Historical Estimators
################################################################################

  # Check both estimators with a known relationship between the series.
  unit_b <- seq(-10, 10, length.out = 300L)
  unit_a <- 2 * unit_b
  unit_dates <- seq.Date(as.Date("2025-01-01"), by = "day", length.out = 300L)
  unit_covariance <- historical_covariance_hedge(unit_a, unit_b)
  unit_ewma <- ewma_covariance_hedge(unit_a, unit_b, unit_dates, max(unit_dates) + 1L)

  stopifnot(
    abs(unit_covariance$HedgeRatio - 2) <= 1e-10,
    abs(unit_ewma$HedgeRatio - 2) <= 1e-10,
    identical(constrain_hedge(c(-1, 0, 0.5, 2, 3)), c(0, 0, 0.5, 2, 2))
  )

  announce("Historical hedge estimator unit tests: PASSED")


################################################################################
# 9. OUT-OF-SAMPLE HISTORICAL HEDGE RATIOS
################################################################################

################################################################################
# 9.1 Combined History of Price Innovations
################################################################################

  # Append fixed BIC forecast errors to the in-sample residuals for each
  # pair and hour. Keep the calendar intact when defining rolling windows.
  historical_full <- rbindlist(
    list(
      historical_exposure[,
        .(PairID, Pair, PH, Date, InnovationA, InnovationDE, BacktestEligible)
      ],
      common_exposure[,
        .(PairID, Pair, PH, Date, InnovationA, InnovationDE, BacktestEligible)
      ]
    ),
    use.names = TRUE
  )

  setkey(historical_full, PairID, Date)

  stopifnot(
    nrow(historical_full) == 120L * 1041L,
    !anyDuplicated(historical_full[, .(PairID, Date)])
  )
  pair_ids <- sort(unique(common_exposure$PairID))
  stopifnot(length(pair_ids) == 120L)

################################################################################
# 9.2 Fixed, Expanding, Rolling and EWMA Hedge Ratios
################################################################################

  # The fixed hedge uses information through 30 December 2025. Daily
  # updates for delivery date D use eligible observations through D-2.
  historical_hedge_list <- list()
  historical_temporal_list <- list()
  fixed_estimation_end <- min(forecast_dates) - settings$HistoricalLagDays

  for (i in seq_along(pair_ids)) {
    current_pair <- pair_ids[i]
    a <- historical_full[PairID == current_pair]
    fixed_sample <- a[Date <= fixed_estimation_end & BacktestEligible == 1]
    fixed_hedge <- historical_covariance_hedge(
      fixed_sample$InnovationA,
      fixed_sample$InnovationDE
    )
    pair_results <- vector("list", n_test)
    temporal_results <- vector("list", n_test)
    for (j in seq_len(n_test)) {
      target_date <- forecast_dates[j]
      information_end <- target_date - settings$HistoricalLagDays
      available <- a[Date <= information_end & BacktestEligible == 1]
      rolling_sample <- available[
        Date >= information_end - settings$RollingWindowDays + 1L
      ]
      expanding <- historical_covariance_hedge(
        available$InnovationA,
        available$InnovationDE
      )
      rolling <- historical_covariance_hedge(
        rolling_sample$InnovationA,
        rolling_sample$InnovationDE
      )
      ewma <- ewma_covariance_hedge(
        available$InnovationA,
        available$InnovationDE,
        available$Date,
        information_end + 1L
      )
      stopifnot(
        max(available$Date) <=
          information_end,
        max(rolling_sample$Date) <=
          information_end,
        max(fixed_sample$Date) <=
          fixed_estimation_end
      )
      pair_results[[j]] <- data.table(
        PairID = current_pair,
        Date = target_date,
        FixedHistorical = fixed_hedge$HedgeRatio,
        ExpandingHistorical = expanding$HedgeRatio,
        RollingHistorical = rolling$HedgeRatio,
        EWMAHistorical = ewma$HedgeRatio,
        FixedObservations = fixed_hedge$Observations,
        ExpandingObservations = expanding$Observations,
        RollingObservations = rolling$Observations,
        EWMAEffectiveObservations = ewma$EffectiveObservations,
        FixedEstimationEnd = max(fixed_sample$Date),
        InformationEnd = information_end,
        ActualLatestObservation = max(available$Date)
      )

      # Change observations after the cutoff and verify that the hedge is
      # unchanged.
      if (j %in% c(1L, ceiling(n_test / 2), n_test)) {
        perturbed <- copy(a)
        perturbed[Date > information_end, InnovationA := InnovationA + 100000]
        perturbed[Date > information_end, InnovationDE := InnovationDE - 100000]
        history_test <- perturbed[Date <= information_end & BacktestEligible == 1]
        expanding_test <-
          historical_covariance_hedge(
            history_test$InnovationA,
            history_test$InnovationDE
          )
        rolling_test_sample <- history_test[
          Date >= information_end - settings$RollingWindowDays + 1L
        ]
        rolling_test <-
          historical_covariance_hedge(
            rolling_test_sample$InnovationA,
            rolling_test_sample$InnovationDE
          )
        ewma_test <- ewma_covariance_hedge(
          history_test$InnovationA,
          history_test$InnovationDE,
          history_test$Date,
          information_end + 1L
        )
        temporal_results[[j]] <- data.table(
          PairID = current_pair,
          Date = target_date,
          InformationEnd = information_end,
          ExpandingPerturbationError =
            abs(expanding$HedgeRatio - expanding_test$HedgeRatio),
          RollingPerturbationError =
            abs(rolling$HedgeRatio - rolling_test$HedgeRatio),
          EWMAPerturbationError = abs(ewma$HedgeRatio - ewma_test$HedgeRatio),
          Valid = TRUE
        )
      }
    }
    historical_hedge_list[[i]] <- rbindlist(pair_results)
    historical_temporal_list[[i]] <- rbindlist(temporal_results)
    cat(
      sprintf("[%03d/120] %s | Historical hedge paths completed\n", i, current_pair)
    )
    flush.console()
  }

################################################################################
# 9.3 Verification of Historical Information Cutoffs
################################################################################

  historical_hedges <- rbindlist(historical_hedge_list)
  historical_temporal_audit <- rbindlist(historical_temporal_list)

  rm(historical_hedge_list, historical_temporal_list, pair_results, temporal_results)
  invisible(gc())

  stopifnot(
    nrow(historical_hedges) == 37200L,
    nrow(historical_temporal_audit) == 360L,
    all(historical_temporal_audit$ExpandingPerturbationError <= settings$Tolerance),
    all(historical_temporal_audit$RollingPerturbationError <= settings$Tolerance),
    all(historical_temporal_audit$EWMAPerturbationError <= settings$Tolerance),
    all(historical_hedges$ActualLatestObservation <= historical_hedges$InformationEnd)
  )

  write_table(historical_temporal_audit, "07_HistoricalHedgeTemporalValidation")
  write_table(historical_hedges, "08_HistoricalHedgeRatioPaths")

  announce("Historical hedge estimation and temporal validation: PASSED")

################################################################################
# 9.4 Weekly Hedge Ratios over a Rolling 365-Day Window
################################################################################

  # End each 365-day window two days before the first delivery in the
  # block. Exclude adjusted hours after setting the calendar boundaries.
  # Hold the resulting ratio fixed for the entire block.
  weekly_history <- function(dates, local, german, eligible) {
    stopifnot(
      length(dates) == length(estimation_dates) + n_test,
      all(as.Date(dates) == c(estimation_dates, forecast_dates)),
      length(local) == length(dates),
      length(german) == length(dates),
      length(eligible) == length(dates),
      !anyNA(eligible)
    )
    last <- week_starts - settings$HistoricalLagDays
    first <- last - settings$WindowDays + 1L
    counts <- integer(length(last))
    ratios <- numeric(length(last))
    used_until <- last
    for (k in seq_along(last)) {
      window <- dates >= first[k] & dates <= last[k]
      use <- window & eligible == 1
      stopifnot(
        sum(window) == settings$WindowDays,
        max(dates[use]) < week_starts[k] - 1L
      )
      fit <- historical_covariance_hedge(local[use], german[use])
      counts[k] <- fit$Observations
      ratios[k] <- fit$HedgeRatio
      used_until[k] <- max(dates[use])

      # Verify the ratio using the last 365 calendar dates through the cutoff.
      index <- tail(which(dates <= last[k]), settings$WindowDays)
      index <- index[eligible[index] == 1]
      x <- local[index] - mean(local[index])
      y <- german[index] - mean(german[index])
      stopifnot(
        identical(index, which(use)),
        abs(sum(x * y) / sum(y^2) - ratios[k]) <= settings$Tolerance
      )
    }
    data.frame(
      Block = seq_along(last),
      Week = as.character(week_starts),
      WindowStart = first,
      WindowEnd = last,
      LastEligibleDate = used_until,
      Observations = counts,
      HedgeRatio = ratios
    )
  }

################################################################################
# 9.5 Alignment of Weekly Ratios with Delivery Dates
################################################################################

  weekly_history_audit <- rbindlist(lapply(pair_ids, function(key) {
    a <- historical_full[PairID == key]
    setorder(a, Date)
    result <- weekly_history(
      a$Date,
      a$InnovationA,
      a$InnovationDE,
      a$BacktestEligible
    )
    result$PairID <- key
    result
  }))

  weekly_keys <- common_exposure[,
    .(PairID, Block = block_id[match(Date, forecast_dates)])
  ]
  weekly_history_path <- weekly_history_audit[
    weekly_keys,
    on = .(PairID, Block),
    HedgeRatio
  ]
  stopifnot(
    nrow(weekly_history_audit) == length(pair_ids) * length(week_starts),
    !anyDuplicated(weekly_history_audit, by = c("PairID", "Block")),
    length(weekly_history_path) == nrow(common_exposure),
    all(is.finite(weekly_history_path))
  )
  write_table(weekly_history_audit, "08a_WeeklyHistoricalWindows")

  announce("Weekly historical hedge ratios verified for all 120 pair-hours.")


################################################################################
# 10. REALISED TAIL RISK
################################################################################

################################################################################
# 10.1 Empirical VaR and Expected Shortfall
################################################################################

  # VaR and ES describe the realised distribution of losses after hedging.
  # Weight the boundary observation by the share needed to fill the tail.
  empirical_upper_risk <- function(x, p) {
    stopifnot(
      length(x) > 0L,
      all(is.finite(x)),
      p > 0,
      p < 0.5
    )

    x_sorted <- sort(x)
    n <- length(x_sorted)
    index <- max(1L, min(n, ceiling((1 - p) * n)))
    var <- x_sorted[index]

    right <- seq_len(n) / n
    left <- (seq_len(n) - 1) / n
    overlap <- pmax(0, pmin(right, 1) - pmax(left, 1 - p))
    es <- sum(x_sorted * overlap) / p

    stopifnot(abs(sum(overlap) - p) <= 1e-10, es >= var - 1e-8)
    c(VaR = var, ES = es)
  }

################################################################################
# 10.2 Numerical Checks for Empirical Tail Losses
################################################################################

  tail_test <- empirical_upper_risk(c(0, 10, 20, 30), 0.10)
  stopifnot(abs(tail_test[["ES"]] - 30) <= 1e-10)

  # The largest observation fills 25% of the sample. The next one
  # contributes the remaining 5% of the requested 30% tail.
  tail_test2 <- empirical_upper_risk(c(0, 10, 20, 30), 0.30)
  stopifnot(abs(tail_test2[["ES"]] - (30 * 0.25 + 20 * 0.05) / 0.30) <= 1e-10)

  announce("Exact empirical realized tail risk functions: PASSED")


################################################################################
# 11. HEDGED INNOVATIONS AND TURNOVER
################################################################################

################################################################################
# 11.1 Hedged Innovations, Losses and Changes in Hedge Ratios
################################################################################

  # Compute turnover within each series. Include the change in the ratio
  # only when both adjacent calendar dates have eligible observations.
  construct_hedge_records <- function(
      exposure,
      ratios,
      strategy,
      estimator = "Adjusted",
      evaluation_basis = "CommonBICFixed",
      framework = "BIC",
      scheme = "Fixed",
      dimension = NA_integer_,
      route = NA_character_
  ) {
    stopifnot(
      nrow(exposure) == length(ratios),
      all(is.finite(ratios)),
      all(is.finite(exposure$InnovationA)),
      all(is.finite(exposure$InnovationDE))
    )
    result <- exposure[,
      .(
        PairID,
        Pair,
        PH,
        Date,
        InnovationA,
        InnovationDE,
        BacktestEligible,
        DSTAdjusted
      )
    ]

    result[, Strategy := strategy]
    result[, Estimator := estimator]
    result[, EvaluationBasis := evaluation_basis]
    result[, Framework := framework]
    result[, Scheme := scheme]
    result[, Dimension := dimension]
    result[, Route := route]

    result[, HedgeRatio := ratios]
    result[, HedgedInnovation := InnovationA - HedgeRatio * InnovationDE]
    result[, SquaredUnhedgedInnovation := InnovationA^2]
    result[, SquaredHedgedInnovation := HedgedInnovation^2]
    result[, AbsoluteHedgedInnovation := abs(HedgedInnovation)]
    result[,
      SquaredLossImprovement := SquaredUnhedgedInnovation - SquaredHedgedInnovation
    ]

    setorder(result, PairID, Date)
    result[, PreviousDate := shift(Date), by = PairID]
    result[, PreviousEligible := shift(BacktestEligible), by = PairID]
    result[, HedgeRatioChange := HedgeRatio - shift(HedgeRatio), by = PairID]
    result[,
      TurnoverEligible := !is.na(PreviousDate) &
        as.numeric(Date - PreviousDate) == 1 &
        BacktestEligible == 1 & PreviousEligible == 1
    ]
    result[is.na(TurnoverEligible), TurnoverEligible := FALSE]
    result[,
      AbsoluteHedgeRatioChange :=
        fifelse(TurnoverEligible, abs(HedgeRatioChange), NA_real_)
    ]

    result[, NegativeHedge := HedgeRatio < 0]
    result[, HedgeAboveTwo := HedgeRatio > 2]
    result[,
      BoundaryHedge :=
        abs(HedgeRatio - settings$HedgeLowerBound) <= 1e-10 |
        abs(HedgeRatio - settings$HedgeUpperBound) <= 1e-10
    ]
    result[, c("PreviousDate", "PreviousEligible") := NULL]
    stopifnot(
      all(is.finite(result$HedgedInnovation)),
      all(is.finite(result$SquaredHedgedInnovation))
    )
    result
  }

################################################################################
# 11.2 Alignment of Copula Hedge Ratios and Price Innovations
################################################################################

  # CommonBICFixed uses the same price innovations for every hedge.
  # FrameworkNative uses the innovations from the model being evaluated.
  construct_copula_hedge <- function(
      source,
      strategy,
      estimator = "Adjusted",
      evaluation_basis = "CommonBICFixed"
  ) {
    ratio_column <- switch(
      estimator,
      Adjusted = "HedgeRatio",
      Raw = "HedgeRatioRaw",
      Constrained = "HedgeRatioConstrained",
      stop("Unknown hedge ratio estimator.")
    )
    a <- copy(source)
    setorder(a, PairID, Date)
    stopifnot(!anyDuplicated(a[, .(PairID, Date)]))

    if (evaluation_basis == "CommonBICFixed") {
      exposure <- common_exposure[
        a,
        on = .(PairID, Date),
        .(
          PairID,
          Pair,
          PH,
          Date,
          InnovationA,
          InnovationDE,
          BacktestEligible,
          DSTAdjusted
        )
      ]
    } else if (evaluation_basis == "FrameworkNative") {
      exposure <- a[,
        .(
          PairID,
          Pair,
          PH,
          Date,
          InnovationA = RealizedInnovationA,
          InnovationDE = RealizedInnovationB,
          BacktestEligible,
          DSTAdjusted
        )
      ]
    } else {
      stop("Unknown realized exposure basis.")
    }
    stopifnot(
      nrow(exposure) == nrow(a),
      all(exposure$PairID == a$PairID),
      all(exposure$Date == a$Date),
      all(exposure$BacktestEligible == a$BacktestEligible)
    )

    result <- construct_hedge_records(
      exposure = exposure,
      ratios = a[[ratio_column]],
      strategy = strategy,
      estimator = estimator,
      evaluation_basis = evaluation_basis,
      framework = unique(a$Framework),
      scheme = unique(a$Scheme),
      dimension = unique(a$Dimension)
    )
    result[, ForecastID := a$ForecastID]
    result[, CopulaType := a$Type]
    result[, Family := a$Family]
    result[, NumericallyRecovered := a$NumericallyRecovered]
    result[, AnyMarginalFallback := a$AnyMarginalFallback]

    result[, ConditionalVarianceA := a$MarginalVarianceA]
    result[, ConditionalVarianceDE := a$MarginalVarianceB]
    result[, ConditionalCovariance := a$MomentAdjustedCovariance]
    result[,
      ModelImpliedHedgedVariance := ConditionalVarianceA +
        HedgeRatio^2 * ConditionalVarianceDE - 2 * HedgeRatio * ConditionalCovariance
    ]
    result[,
      ModelImpliedHedgeEffectiveness :=
        1 - ModelImpliedHedgedVariance / ConditionalVarianceA
    ]
    result
  }


################################################################################
# 12. HISTORICAL HEDGING STRATEGIES
################################################################################

################################################################################
# 12.1 Unhedged, Unit and Historical Positions
################################################################################

  # A ratio of zero leaves the local innovation unchanged. A ratio of one
  # subtracts the full German innovation.
  historical_strategy_source <- merge(
    common_exposure,
    historical_hedges,
    by = c("PairID", "Date"),
    all.x = TRUE
  )

  setorder(historical_strategy_source, PairID, Date)
  historical_strategy_names <- c(
    "Unhedged",
    "UnitHedge",
    "FixedHistorical",
    "ExpandingHistorical",
    "RollingHistorical",
    "EWMAHistorical"
  )
  historical_records_list <- list()

  for (strategy in historical_strategy_names) {
    ratios <- switch(
      strategy,
      Unhedged = rep(0, nrow(historical_strategy_source)),
      UnitHedge = rep(1, nrow(historical_strategy_source)),
      FixedHistorical = historical_strategy_source$FixedHistorical,
      ExpandingHistorical = historical_strategy_source$ExpandingHistorical,
      RollingHistorical = historical_strategy_source$RollingHistorical,
      EWMAHistorical = historical_strategy_source$EWMAHistorical
    )
    historical_records_list[[strategy]] <-
      construct_hedge_records(
        exposure = historical_strategy_source,
        ratios = ratios,
        strategy = strategy,
        estimator = "Unrestricted",
        evaluation_basis = "CommonBICFixed"
      )
    announce(paste("Historical hedge constructed:", strategy))
  }

  historical_records <- rbindlist(historical_records_list, use.names = TRUE)
  stopifnot(nrow(historical_records) == 6L * 37200L)

################################################################################
# 12.2 Historical Hedge Ratios with Bounds
################################################################################

  constrained_historical_list <- list()

  for (
    strategy in c(
      "FixedHistorical",
      "ExpandingHistorical",
      "RollingHistorical",
      "EWMAHistorical"
    )
  ) {
    constrained_historical_list[[strategy]] <-
      construct_hedge_records(
        exposure = historical_strategy_source,
        ratios = constrain_hedge(historical_strategy_source[[strategy]]),
        strategy = paste0(strategy, "_Constrained"),
        estimator = "Constrained",
        evaluation_basis = "CommonBICFixed"
      )
  }

  constrained_historical_records <- rbindlist(constrained_historical_list)

  announce("All conventional historical hedges constructed.")


################################################################################
# 13. COPULA HEDGING STRATEGIES
################################################################################

################################################################################
# 13.1 Bivariate and Six-Market Hedges
################################################################################

  # Use the original BIC margins and the dependence models from Script 12.
  # The nine copula strategies and six benchmarks form the primary panel.
  main_copula_specs <- list(
    list(
      Strategy = "BivariateIndependence",
      Dimension = 2L,
      Route = "Independence"
    ),
    list(
      Strategy = "BivariateGaussian",
      Dimension = 2L,
      Route = "Gaussian"
    ),
    list(
      Strategy = "BivariateStudentT",
      Dimension = 2L,
      Route = "StudentT"
    ),
    list(
      Strategy = "BivariateStaticBIC",
      Dimension = 2L,
      Route = "StaticBIC"
    ),
    list(
      Strategy = "BivariateFinalBIC",
      Dimension = 2L,
      Route = "FinalBIC"
    ),
    list(
      Strategy = "BivariateGASOnlyBIC",
      Dimension = 2L,
      Route = "GASOnlyBIC"
    ),
    list(
      Strategy = "MultivariateGaussian",
      Dimension = 6L,
      Route = "Gaussian"
    ),
    list(
      Strategy = "MultivariateStudentT",
      Dimension = 6L,
      Route = "StudentT"
    ),
    list(
      Strategy = "MultivariateFinalBIC",
      Dimension = 6L,
      Route = "FinalBIC"
    )
  )

  primary_copula_list <- list()

  for (i in seq_along(main_copula_specs)) {
    spec <- main_copula_specs[[i]]
    source <- get_route("BIC", "Fixed", spec$Dimension, spec$Route)
    result <- construct_copula_hedge(
      source,
      strategy = spec$Strategy,
      estimator = "Adjusted",
      evaluation_basis = "CommonBICFixed"
    )
    result[, Route := spec$Route]
    primary_copula_list[[i]] <- result
    cat(
      sprintf(
        "[%02d/%02d] %s | Completed\n",
        i,
        length(main_copula_specs),
        spec$Strategy
      )
    )
    flush.console()
  }

  primary_copula_records <- rbindlist(primary_copula_list, use.names = TRUE)
  stopifnot(nrow(primary_copula_records) == length(main_copula_specs) * 37200L)

################################################################################
# 13.2 Combined Set of Primary Strategies
################################################################################

  primary_hedges <- rbindlist(
    list(historical_records, primary_copula_records),
    use.names = TRUE,
    fill = TRUE
  )

  stopifnot(
    uniqueN(primary_hedges$Strategy) == 15L,
    nrow(primary_hedges) == 15L * 37200L
  )

################################################################################
# 13.3 Hedge Ratios under Independence
################################################################################

  # Independence implies a population hedge ratio of zero. Check the saved
  # simulation ratios separately from the unhedged position.
  independence_audit <- primary_hedges[
    Strategy == "BivariateIndependence",
    .(
      Observations = .N,
      MeanSimulatedHedge = mean(HedgeRatio),
      MeanAbsoluteSimulatedHedge = mean(abs(HedgeRatio)),
      MaximumAbsoluteSimulatedHedge = max(abs(HedgeRatio))
    )
  ]
  write_table(independence_audit, "09_IndependenceHedgeMonteCarloAudit")

################################################################################
# 13.4 Common Exposure across All Strategies
################################################################################

  primary_exposure_audit <- primary_hedges[,
    .(
      Strategies = .N,
      MaximumInnovationADifference = max(InnovationA) - min(InnovationA),
      MaximumInnovationDEDifference = max(InnovationDE) - min(InnovationDE)
    ),
    by = .(PairID, Date)
  ]

  stopifnot(
    nrow(primary_exposure_audit) == 37200L,
    all(primary_exposure_audit$Strategies == 15L),
    all(primary_exposure_audit$MaximumInnovationADifference <= settings$Tolerance),
    all(primary_exposure_audit$MaximumInnovationDEDifference <= settings$Tolerance)
  )

  write_table(primary_exposure_audit, "10_PrimaryHedgingExposureValidation")

  announce("Primary hedging strategies: PASSED")


################################################################################
# 14. REALISED HEDGING EFFECTIVENESS
################################################################################

################################################################################
# 14.1 Variance, Mean Squared Error, Tail Risk and Turnover
################################################################################

  # Calculate variance and mean squared error reductions relative to the
  # same unhedged local innovations. Evaluate tail losses for the hedged
  # innovation and its negative separately.
  hedge_evaluation <- function(a, groups) {
    a <- a[BacktestEligible == 1]
    result <- a[,
      {
        unhedged_var <- var(InnovationA)
        hedged_var <- var(HedgedInnovation)
        unhedged_mse <- mean(InnovationA^2)
        hedged_mse <- mean(HedgedInnovation^2)

        positive95 <- empirical_upper_risk(HedgedInnovation, 0.05)
        positive99 <- empirical_upper_risk(HedgedInnovation, 0.01)
        negative95 <- empirical_upper_risk(-HedgedInnovation, 0.05)
        negative99 <- empirical_upper_risk(-HedgedInnovation, 0.01)

        unhedged_positive95 <- empirical_upper_risk(InnovationA, 0.05)
        unhedged_positive99 <- empirical_upper_risk(InnovationA, 0.01)
        unhedged_negative95 <- empirical_upper_risk(-InnovationA, 0.05)
        unhedged_negative99 <- empirical_upper_risk(-InnovationA, 0.01)
        list(
          Observations = .N,
          MeanUnhedgedInnovation = mean(InnovationA),
          MeanHedgedInnovation = mean(HedgedInnovation),
          UnhedgedVariance = unhedged_var,
          HedgedVariance = hedged_var,
          UnhedgedSD = sqrt(unhedged_var),
          HedgedSD = sqrt(hedged_var),
          UnhedgedMSE = unhedged_mse,
          HedgedMSE = hedged_mse,
          HedgedRMSE = sqrt(hedged_mse),
          HedgedMAE = mean(abs(HedgedInnovation)),
          VarianceHedgeEffectiveness = 1 - safe_ratio(hedged_var, unhedged_var),
          MSEHedgeEffectiveness = 1 - safe_ratio(hedged_mse, unhedged_mse),
          PositiveVaR95 = positive95[["VaR"]],
          PositiveES95 = positive95[["ES"]],
          PositiveVaR99 = positive99[["VaR"]],
          PositiveES99 = positive99[["ES"]],
          NegativeVaR95 = negative95[["VaR"]],
          NegativeES95 = negative95[["ES"]],
          NegativeVaR99 = negative99[["VaR"]],
          NegativeES99 = negative99[["ES"]],
          PositiveVaR95Reduction = unhedged_positive95[["VaR"]] - positive95[["VaR"]],
          PositiveES95Reduction = unhedged_positive95[["ES"]] - positive95[["ES"]],
          PositiveVaR99Reduction = unhedged_positive99[["VaR"]] - positive99[["VaR"]],
          PositiveES99Reduction = unhedged_positive99[["ES"]] - positive99[["ES"]],
          NegativeVaR95Reduction = unhedged_negative95[["VaR"]] - negative95[["VaR"]],
          NegativeES95Reduction = unhedged_negative95[["ES"]] - negative95[["ES"]],
          NegativeVaR99Reduction = unhedged_negative99[["VaR"]] - negative99[["VaR"]],
          NegativeES99Reduction = unhedged_negative99[["ES"]] - negative99[["ES"]],
          MeanHedgeRatio = mean(HedgeRatio),
          MedianHedgeRatio = median(HedgeRatio),
          HedgeRatioSD = sd(HedgeRatio),
          MinimumHedgeRatio = min(HedgeRatio),
          MaximumHedgeRatio = max(HedgeRatio),
          NegativeHedgeFrequency = mean(NegativeHedge),
          AboveTwoFrequency = mean(HedgeAboveTwo),
          BoundaryHedgeFrequency = mean(BoundaryHedge),
          TurnoverObservations = sum(TurnoverEligible),
          MeanAbsoluteHedgeRatioChange = safe_mean(AbsoluteHedgeRatioChange),
          TotalAbsoluteHedgeRatioChange = sum(AbsoluteHedgeRatioChange, na.rm = TRUE)
        )
      },
      by = groups
    ]
    result
  }

################################################################################
# 14.2 Overall Results and Results by Market and Hour
################################################################################

  primary_overall <- hedge_evaluation(primary_hedges, "Strategy")
  primary_market <- hedge_evaluation(primary_hedges, c("Strategy", "Pair"))
  primary_pair_hour <- hedge_evaluation(
    primary_hedges,
    c("Strategy", "PairID", "Pair", "PH")
  )
  setorder(primary_overall, -VarianceHedgeEffectiveness)
  stopifnot(
    nrow(primary_overall) == 15L,
    nrow(primary_market) == 75L,
    nrow(primary_pair_hour) == 1800L,
    all(primary_overall$Observations == 37190L)
  )
  write_table(primary_overall, "11_PrimaryOverallHedgeEvaluation")
  write_table(primary_market, "12_PrimaryMarketHedgeEvaluation")
  write_table(primary_pair_hour, "13_PrimaryPairHourHedgeEvaluation")

  cat("\nPRIMARY REALIZED HEDGE PERFORMANCE\n")

  print(
    primary_overall[,
      .(
        Strategy,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness,
        HedgedSD,
        PositiveES95,
        PositiveES99,
        NegativeES95,
        NegativeES99,
        MeanHedgeRatio,
        MeanAbsoluteHedgeRatioChange
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 14.3 Equal Weights across Markets and Hourly Series
################################################################################

  # A pooled variance reduction can differ from the average reduction
  # across markets or across the 120 individual hourly series.
  aggregation_summary <- merge(
    primary_overall[,
      .(
        Strategy,
        PooledVarianceEffectiveness = VarianceHedgeEffectiveness,
        PooledMSEEffectiveness = MSEHedgeEffectiveness
      )
    ],
    primary_market[,
      .(
        MeanMarketVarianceEffectiveness = mean(VarianceHedgeEffectiveness),
        MeanMarketMSEEffectiveness = mean(MSEHedgeEffectiveness)
      ),
      by = Strategy
    ],
    by = "Strategy"
  )

  aggregation_summary <- merge(
    aggregation_summary,
    primary_pair_hour[,
      .(
        MeanPairHourVarianceEffectiveness = mean(VarianceHedgeEffectiveness),
        MedianPairHourVarianceEffectiveness = median(VarianceHedgeEffectiveness),
        PositiveVarianceEffectivenessModels = sum(VarianceHedgeEffectiveness > 0)
      ),
      by = Strategy
    ],
    by = "Strategy"
  )

  write_table(aggregation_summary, "14_HedgeEffectivenessAggregationSensitivity")

################################################################################
# 14.4 Reconciliation with Preliminary Results from Script 12
################################################################################

  original_bivariate <- supplementary_summary$BivariateMeanMarketHedgeEffectiveness
  original_multivariate <-
    supplementary_summary$MultivariateMeanMarketHedgeEffectiveness
  reconstructed_bivariate <- aggregation_summary[
    Strategy == "BivariateFinalBIC",
    MeanMarketVarianceEffectiveness
  ]
  reconstructed_multivariate <- aggregation_summary[
    Strategy == "MultivariateFinalBIC",
    MeanMarketVarianceEffectiveness
  ]

  stopifnot(
    abs(reconstructed_bivariate - original_bivariate) <= settings$Tolerance,
    abs(reconstructed_multivariate - original_multivariate) <= settings$Tolerance
  )

  preliminary_reconstruction <- data.table(
    Framework = c("Bivariate", "Multivariate"),
    OriginalEffectiveness = c(original_bivariate, original_multivariate),
    ReconstructedEffectiveness = c(
      reconstructed_bivariate,
      reconstructed_multivariate
    )
  )

  preliminary_reconstruction[,
    AbsoluteError := abs(OriginalEffectiveness - ReconstructedEffectiveness)
  ]
  write_table(
    preliminary_reconstruction,
    "15_PreliminaryHedgeEffectivenessReconstruction"
  )

  announce("Script 12 preliminary hedge effectiveness reproduced.")

  # Check each of the five market pairs under both dependence models.
  market_reconstruction <- merge(
    preliminary_hedge_effectiveness[, .(Dimension, Pair, AdjustedHedgeEffectiveness)],
    primary_market[
      Strategy %in% c("BivariateFinalBIC", "MultivariateFinalBIC"),
      .(Dimension = fifelse(Strategy == "BivariateFinalBIC", 2L, 6L),
        Pair, VarianceHedgeEffectiveness)
    ],
    by = c("Dimension", "Pair"),
    all = TRUE
  )
  stopifnot(nrow(market_reconstruction) == 10L)
  assert_numeric_equal(
    market_reconstruction$AdjustedHedgeEffectiveness,
    market_reconstruction$VarianceHedgeEffectiveness,
    "Script 12.40 market-level variance hedge effectiveness"
  )
  write_table(market_reconstruction, "15a_MarketHedgeReconstruction")


################################################################################
# 15. HEDGING ACROSS DEPENDENCE MODELS
################################################################################

################################################################################
# 15.1 Common and Model-Specific Innovations
################################################################################

  # Evaluate all 56 model specifications on both the common exposure and
  # their own marginal forecast errors.
  route_overall_list <- list()
  route_market_list <- list()
  route_pair_hour_list <- list()
  route_daily_list <- list()
  route_effectiveness_list <- list()
  counter <- 0L

  for (i in seq_len(nrow(route_definitions))) {
    def <- route_definitions[i]
    source <- get_route(def$Framework, def$Scheme, def$Dimension, def$Route)
    for (basis in c("CommonBICFixed", "FrameworkNative")) {
      counter <- counter + 1L
      a <- construct_copula_hedge(
        source,
        strategy = def$EvaluationID,
        estimator = "Adjusted",
        evaluation_basis = basis
      )
      a[, Route := def$Route]
      groups <- c(
        "Strategy",
        "Framework",
        "Scheme",
        "Dimension",
        "Route",
        "EvaluationBasis"
      )
      route_overall_list[[counter]] <- hedge_evaluation(a, groups)
      route_market_list[[counter]] <- hedge_evaluation(a, c(groups, "Pair"))
      route_pair_hour_list[[counter]] <-
        hedge_evaluation(a, c(groups, "PairID", "Pair", "PH"))
      route_daily_list[[counter]] <- a[
        BacktestEligible == 1,
        .(
          EligibleObservations = .N,
          SquaredHedgedLoss = sum(SquaredHedgedInnovation),
          AbsoluteHedgedLoss = sum(AbsoluteHedgedInnovation),
          SquaredUnhedgedLoss = sum(SquaredUnhedgedInnovation),
          SquaredLossImprovement = sum(SquaredLossImprovement),
          MeanHedgeRatio = mean(HedgeRatio),
          TotalAbsoluteHedgeRatioChange = sum(AbsoluteHedgeRatioChange, na.rm = TRUE)
        ),
        by = .(Strategy, Framework, Scheme, Dimension, Route, EvaluationBasis, Date)
      ]
      route_effectiveness_list[[counter]] <- a[
        BacktestEligible == 1,
        .(
          Observations = .N,
          MeanModelImpliedEffectiveness = mean(ModelImpliedHedgeEffectiveness),
          MeanConditionalVarianceA = mean(ConditionalVarianceA),
          MeanModelImpliedHedgedVariance = mean(ModelImpliedHedgedVariance)
        ),
        by = .(Strategy, Framework, Scheme, Dimension, Route, EvaluationBasis)
      ]
      rm(a)
    }
    cat(
      sprintf("[%02d/56] %s | Both exposure bases completed\n", i, def$EvaluationID)
    )
    flush.console()
  }

  route_overall <- rbindlist(route_overall_list)
  route_market <- rbindlist(route_market_list)
  route_pair_hour <- rbindlist(route_pair_hour_list)
  route_daily <- rbindlist(route_daily_list)
  route_model_implied <- rbindlist(route_effectiveness_list)

  rm(
    route_overall_list,
    route_market_list,
    route_pair_hour_list,
    route_daily_list,
    route_effectiveness_list
  )
  invisible(gc())
  stopifnot(
    counter == 112L,
    nrow(route_overall) == 112L,
    nrow(route_market) == 560L,
    nrow(route_pair_hour) == 13440L,
    nrow(route_daily) == 112L * 310L
  )
  write_table(route_overall, "16_CompleteCopulaHedgeRouteEvaluation")
  write_table(route_market, "17_MarketCopulaHedgeRouteEvaluation")
  write_table(route_pair_hour, "18_PairHourCopulaHedgeRouteEvaluation")
  write_table(route_model_implied, "19_ModelImpliedHedgeRouteEffectiveness")

  announce("Complete copula hedge route evaluation: PASSED")


################################################################################
# 16. SENSITIVITY TO THE HEDGE RATIO ESTIMATOR
################################################################################

################################################################################
# 16.1 Raw, Adjusted and Constrained Copula Hedge Ratios
################################################################################

  # The main estimator combines fitted variances with simulated correlation.
  # Compare the raw and bounded estimators on the same realised innovations.
  estimator_records_list <- list()
  counter <- 0L

  for (dimension in c(2L, 6L)) {
    for (scheme in c("Fixed", "Adaptive")) {
      source <- get_route("BIC", scheme, dimension, "FinalBIC")
      for (estimator in c("Raw", "Adjusted", "Constrained")) {
        counter <- counter + 1L
        strategy <- paste(
          if (dimension == 2L) {
            "Bivariate"
          } else {
            "Multivariate"
          },
          scheme,
          estimator,
          sep = "_"
        )
        estimator_records_list[[counter]] <-
          construct_copula_hedge(source, strategy, estimator, "CommonBICFixed")
        cat(sprintf("[%02d/12] %s | Completed\n", counter, strategy))
        flush.console()
      }
    }
  }

  estimator_records <- rbindlist(estimator_records_list, use.names = TRUE)

  rm(estimator_records_list)
  invisible(gc())
  stopifnot(nrow(estimator_records) == 12L * 37200L)

  estimator_overall <- hedge_evaluation(
    estimator_records,
    c("Strategy", "Dimension", "Scheme", "Estimator")
  )

  estimator_market <- hedge_evaluation(
    estimator_records,
    c("Strategy", "Dimension", "Scheme", "Estimator", "Pair")
  )

  estimator_pair_hour <- hedge_evaluation(
    estimator_records,
    c("Strategy", "Dimension", "Scheme", "Estimator", "PairID", "Pair", "PH")
  )

  write_table(estimator_overall, "20_RawAdjustedConstrainedHedgeEvaluation")
  write_table(estimator_market, "21_MarketHedgeEstimatorSensitivity")
  write_table(estimator_pair_hour, "22_PairHourHedgeEstimatorSensitivity")

################################################################################
# 16.2 Constrained Historical Benchmarks
################################################################################

  historical_constraint_overall <- hedge_evaluation(
    rbindlist(
      list(
        historical_records[
          Strategy %in% c(
            "FixedHistorical",
            "ExpandingHistorical",
            "RollingHistorical",
            "EWMAHistorical"
          )
        ],
        constrained_historical_records
      ),
      use.names = TRUE
    ),
    "Strategy"
  )

  write_table(historical_constraint_overall, "23_ConstrainedHistoricalHedgeSensitivity")

  cat("\nRAW, ADJUSTED AND CONSTRAINED HEDGES\n")

  print(
    estimator_overall[,
      .(
        Strategy,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness,
        PositiveES99,
        NegativeES99,
        MeanHedgeRatio,
        MeanAbsoluteHedgeRatioChange
      )
    ],
    digits = 7
  )


################################################################################
# 17. PAIRED COMPARISONS OF HEDGING STRATEGIES
################################################################################

################################################################################
# 17.1 Differences in Hedged Losses and Variance Reduction
################################################################################

  # Match each pair, hour and delivery date before subtracting losses.
  # Positive gains favour the alternative hedge.
  compare_hedges <- function(baseline, alternative, label) {
    a <- baseline[BacktestEligible == 1]
    b <- alternative[BacktestEligible == 1]
    keep <- c(
      "PairID",
      "Pair",
      "PH",
      "Date",
      "InnovationA",
      "InnovationDE",
      "HedgedInnovation",
      "SquaredHedgedInnovation",
      "AbsoluteHedgedInnovation",
      "HedgeRatio",
      "AbsoluteHedgeRatioChange"
    )
    stopifnot(
      !anyDuplicated(a[, .(PairID, Date)]),
      !anyDuplicated(b[, .(PairID, Date)])
    )

    matched <- merge(
      a[, ..keep],
      b[, ..keep],
      by = c("PairID", "Pair", "PH", "Date"),
      suffixes = c("_Baseline", "_Alternative"),
      all = FALSE
    )
    stopifnot(
      nrow(matched) == nrow(a),
      nrow(matched) == nrow(b),
      max(
        abs(matched$InnovationA_Baseline - matched$InnovationA_Alternative)
      ) <= settings$Tolerance,
      max(
        abs(matched$InnovationDE_Baseline - matched$InnovationDE_Alternative)
      ) <= settings$Tolerance
    )
    matched[,
      SquaredLossImprovement :=
        SquaredHedgedInnovation_Baseline - SquaredHedgedInnovation_Alternative
    ]
    matched[,
      AbsoluteLossImprovement :=
        AbsoluteHedgedInnovation_Baseline - AbsoluteHedgedInnovation_Alternative
    ]
    matched[,
      TurnoverImprovement :=
        AbsoluteHedgeRatioChange_Baseline - AbsoluteHedgeRatioChange_Alternative
    ]
    comparison_statistics <- function(x, groups) {
      x[,
        {
          base_var <- var(HedgedInnovation_Baseline)
          alt_var <- var(HedgedInnovation_Alternative)
          unhedged_var <- var(InnovationA_Baseline)
          base_mse <- mean(SquaredHedgedInnovation_Baseline)
          alt_mse <- mean(SquaredHedgedInnovation_Alternative)
          list(
            Observations = .N,
            BaselineVariance = base_var,
            AlternativeVariance = alt_var,
            BaselineMSE = base_mse,
            AlternativeMSE = alt_mse,
            MeanSquaredLossImprovement = mean(SquaredLossImprovement),
            MeanAbsoluteLossImprovement = mean(AbsoluteLossImprovement),
            RelativeVarianceImprovement = 1 - safe_ratio(alt_var, base_var),
            RelativeMSEImprovement = 1 - safe_ratio(alt_mse, base_mse),
            HedgeEffectivenessImprovement =
              safe_ratio(base_var - alt_var, unhedged_var),
            PositiveES95Improvement =
              empirical_upper_risk(
                HedgedInnovation_Baseline,
                0.05
              )[["ES"]] - empirical_upper_risk(HedgedInnovation_Alternative,
                0.05
              )[["ES"]],
            PositiveES99Improvement =
              empirical_upper_risk(
                HedgedInnovation_Baseline,
                0.01
              )[["ES"]] - empirical_upper_risk(HedgedInnovation_Alternative,
                0.01
              )[["ES"]],
            NegativeES95Improvement =
              empirical_upper_risk(
                -HedgedInnovation_Baseline,
                0.05
              )[["ES"]] - empirical_upper_risk(-HedgedInnovation_Alternative,
                0.05
              )[["ES"]],
            NegativeES99Improvement =
              empirical_upper_risk(
                -HedgedInnovation_Baseline,
                0.01
              )[["ES"]] - empirical_upper_risk(-HedgedInnovation_Alternative,
                0.01
              )[["ES"]],
            MeanTurnoverImprovement = safe_mean(TurnoverImprovement)
          )
        },
        by = groups
      ]
    }
    matched[, Comparison := label]
    overall <- comparison_statistics(matched, "Comparison")
    market <- comparison_statistics(matched, c("Comparison", "Pair"))
    models <- comparison_statistics(matched, c("Comparison", "PairID", "Pair", "PH"))
    overall[, ComparedModels := nrow(models)]
    overall[,
      ImprovedVarianceModels := count_improvements(models$RelativeVarianceImprovement)
    ]
    overall[,
      ImprovedMSEModels := count_improvements(models$MeanSquaredLossImprovement)
    ]
    overall[,
      ImprovedPositiveES95Models :=
        count_improvements(models$PositiveES95Improvement)
    ]
    overall[,
      ImprovedPositiveES99Models :=
        count_improvements(models$PositiveES99Improvement)
    ]
    daily <- matched[,
      .(
        EligibleObservations = .N,
        SquaredLossImprovement = sum(SquaredLossImprovement),
        AbsoluteLossImprovement = sum(AbsoluteLossImprovement),
        BaselineHedgedLoss = sum(SquaredHedgedInnovation_Baseline),
        AlternativeHedgedLoss = sum(SquaredHedgedInnovation_Alternative)
      ),
      by = .(Comparison, Date)
    ]
    daily[,
      SquaredLossImprovementDailyMean := SquaredLossImprovement / EligibleObservations
    ]
    daily[,
      AbsoluteLossImprovementDailyMean := AbsoluteLossImprovement / EligibleObservations
    ]
    setorder(daily, Date)
    list(
      Overall = overall,
      Market = market,
      Models = models,
      Daily = daily
    )
  }

################################################################################
# 17.2 Copula and Historical Hedges
################################################################################

  historical_comparison_names <- c(
    "Unhedged",
    "UnitHedge",
    "FixedHistorical",
    "ExpandingHistorical",
    "RollingHistorical",
    "EWMAHistorical"
  )
  copula_comparison_names <- c(
    "BivariateStaticBIC",
    "BivariateFinalBIC",
    "MultivariateFinalBIC"
  )
  historical_comparisons <- list()
  counter <- 0L

  for (baseline_name in historical_comparison_names) {
    for (alternative_name in copula_comparison_names) {
      counter <- counter + 1L
      label <- paste0(alternative_name, "_vs_", baseline_name)
      historical_comparisons[[counter]] <-
        compare_hedges(
          primary_hedges[Strategy == baseline_name],
          primary_hedges[Strategy == alternative_name],
          label
        )
      cat(sprintf("[%02d/18] %s | Completed\n", counter, label))
      flush.console()
    }
  }

  combine_component <- function(x, component) {
    rbindlist(
      lapply(
        x,
        function(z) {
          z[[component]]
        }
      ),
      use.names = TRUE,
      fill = TRUE
    )
  }

  historical_comparison_overall <-
    combine_component(historical_comparisons, "Overall")
  historical_comparison_market <- combine_component(historical_comparisons, "Market")
  historical_comparison_models <- combine_component(historical_comparisons, "Models")
  historical_comparison_daily <- combine_component(historical_comparisons, "Daily")
  stopifnot(nrow(historical_comparison_overall) == 18L)
  write_table(historical_comparison_overall, "24_CopulaVersusHistoricalHedgeComparison")
  write_table(historical_comparison_market, "25_MarketCopulaHistoricalComparison")
  write_table(historical_comparison_models, "26_PairHourCopulaHistoricalComparison")

  rm(historical_comparisons)
  invisible(gc())

################################################################################
# 17.3 Bivariate and Six-Market Hedges
################################################################################

  bivariate_multivariate_comparison <- compare_hedges(
    primary_hedges[Strategy == "MultivariateFinalBIC"],
    primary_hedges[Strategy == "BivariateFinalBIC"],
    "Bivariate_vs_Multivariate"
  )
  write_table(
    bivariate_multivariate_comparison$Overall,
    "27_BivariateMultivariateHedgeComparison"
  )
  write_table(
    bivariate_multivariate_comparison$Models,
    "28_PairHourBivariateMultivariateHedgeComparison"
  )


################################################################################
# 18. GAS AND STATIC COPULA HEDGES
################################################################################

################################################################################
# 18.1 Series Selected by Joint BIC
################################################################################

  # Compare the 39 GAS selections with the preferred static models. The
  # static choice can differ in family or rotation.
  gas_source <- primary_source[Type == "GAS"]
  gas_pairs <- unique(gas_source$PairID)
  stopifnot(length(gas_pairs) == 39L, nrow(gas_source) == 39L * 310L)
  gas_hedges <- primary_hedges[
    Strategy == "BivariateFinalBIC" & PairID %in% gas_pairs
  ]
  static_hedges <- primary_hedges[
    Strategy == "BivariateStaticBIC" & PairID %in% gas_pairs
  ]
  gas_comparison <- compare_hedges(
    static_hedges,
    gas_hedges,
    "PrimaryGAS39_vs_StaticBIC"
  )
  stopifnot(gas_comparison$Overall$ComparedModels == 39L)
  write_table(gas_comparison$Overall, "29_PrimaryGASStaticHedgeComparison")
  write_table(gas_comparison$Market, "30_MarketGASStaticHedgeComparison")
  write_table(gas_comparison$Models, "31_PairHourGASStaticHedgeComparison")

################################################################################
# 18.2 Comparisons within the Same Copula Family and Rotation
################################################################################

  # Use the 30 static matches identified in Script 12. Each pair of models
  # shares a family and rotation but has separate parameter estimates.
  available_same_family <- same_family_audit[!is.na(SelectedStaticForecastID)]
  stopifnot(nrow(available_same_family) == 30L)
  same_family_source <- hedge_source[
    ForecastID %in% available_same_family$SelectedStaticForecastID
  ]
  stopifnot(
    nrow(same_family_source) == 30L * 310L,
    uniqueN(same_family_source$PairID) == 30L
  )
  same_family_static <- construct_copula_hedge(
    same_family_source,
    "SameFamilyStatic",
    "Adjusted",
    "CommonBICFixed"
  )
  same_family_gas <- gas_hedges[PairID %in% available_same_family$PairID]
  same_family_comparison <- compare_hedges(
    same_family_static,
    same_family_gas,
    "PrimaryGAS30_vs_SameFamilyStatic"
  )
  stopifnot(same_family_comparison$Overall$ComparedModels == 30L)
  write_table(same_family_comparison$Overall, "32_SameFamilyGASHedgeComparison")
  write_table(same_family_comparison$Models, "33_PairHourSameFamilyGASHedgeComparison")

################################################################################
# 18.3 Sensitivity to BE-DE at PH17
################################################################################

  # Retain BE-DE at PH17 in the main comparison. Exclude it here to measure
  # the influence of the recovered forecasts.
  gas_excluded_comparison <- compare_hedges(
    static_hedges[PairID != settings$RecoveryPairID],
    gas_hedges[PairID != settings$RecoveryPairID],
    "PrimaryGAS38_ExPostRecoveryExclusion"
  )

  gas_recovered_comparison <- compare_hedges(
    static_hedges[PairID == settings$RecoveryPairID],
    gas_hedges[PairID == settings$RecoveryPairID],
    "RecoveredGASModelOnly"
  )

  gas_recovery_sensitivity <- rbindlist(
    list(
      gas_comparison$Overall,
      gas_excluded_comparison$Overall,
      gas_recovered_comparison$Overall
    )
  )
  write_table(gas_recovery_sensitivity, "34_GASHedgeRecoverySensitivity")

  cat("\nDYNAMIC GAS VERSUS STATIC HEDGING\n")

  print(
    gas_recovery_sensitivity[,
      .(
        Comparison,
        ComparedModels,
        RelativeVarianceImprovement,
        RelativeMSEImprovement,
        HedgeEffectivenessImprovement,
        PositiveES95Improvement,
        PositiveES99Improvement,
        ImprovedVarianceModels,
        ImprovedMSEModels
      )
    ],
    digits = 7
  )

  cat("\nSAME-FAMILY GAS VERSUS STATIC HEDGING\n")
  print(same_family_comparison$Overall, digits = 7)

################################################################################
# 18.4 Historical Hedges for the GAS Selections
################################################################################

  gas_historical_comparisons <- list()

  for (
    baseline_name in c(
      "FixedHistorical",
      "ExpandingHistorical",
      "RollingHistorical",
      "EWMAHistorical",
      "UnitHedge"
    )
  ) {
    gas_historical_comparisons[[baseline_name]] <-
      compare_hedges(
        primary_hedges[Strategy == baseline_name & PairID %in% gas_pairs],
        gas_hedges,
        paste0("PrimaryGAS39_vs_", baseline_name)
      )
  }

  gas_historical_overall <- combine_component(gas_historical_comparisons, "Overall")
  gas_historical_daily <- combine_component(gas_historical_comparisons, "Daily")
  write_table(gas_historical_overall, "35_GASHistoricalHedgingMatchedSubset")

  announce("Dynamic dependence hedge comparisons: COMPLETED")


################################################################################
# 19. MARGINAL MODEL SELECTION AND WEEKLY RE-ESTIMATION
################################################################################

################################################################################
# 19.1 Fixed and Weekly Estimates under BIC and AIC
################################################################################

  # Use fixed BIC innovations throughout to isolate differences in hedge
  # ratios from changes in the marginal mean forecasts.
  framework_comparisons <- list()
  counter <- 0L

  for (dimension in c(2L, 6L)) {
    architecture <- if (dimension == 2L) {
      "Bivariate"
    } else {
      "Multivariate"
    }
    for (framework in c("BIC", "AIC")) {
      fixed <- construct_copula_hedge(
        get_route(framework, "Fixed", dimension, "FinalBIC"),
        "Fixed",
        "Adjusted",
        "CommonBICFixed"
      )
      adaptive <- construct_copula_hedge(
        get_route(framework, "Adaptive", dimension, "FinalBIC"),
        "Adaptive",
        "Adjusted",
        "CommonBICFixed"
      )
      counter <- counter + 1L
      label <- paste(architecture, framework, "Adaptive_vs_Fixed", sep = "_")
      framework_comparisons[[counter]] <- compare_hedges(fixed, adaptive, label)
    }
    for (scheme in c("Fixed", "Adaptive")) {
      bic <- construct_copula_hedge(
        get_route("BIC", scheme, dimension, "FinalBIC"),
        "BIC",
        "Adjusted",
        "CommonBICFixed"
      )
      aic <- construct_copula_hedge(
        get_route("AIC", scheme, dimension, "FinalBIC"),
        "AIC",
        "Adjusted",
        "CommonBICFixed"
      )
      counter <- counter + 1L
      label <- paste(architecture, scheme, "AIC_vs_BIC", sep = "_")
      framework_comparisons[[counter]] <- compare_hedges(bic, aic, label)
    }
  }

  framework_comparison_overall <- combine_component(framework_comparisons, "Overall")
  framework_comparison_market <- combine_component(framework_comparisons, "Market")
  framework_comparison_models <- combine_component(framework_comparisons, "Models")
  framework_comparison_daily <- combine_component(framework_comparisons, "Daily")
  stopifnot(nrow(framework_comparison_overall) == 8L)
  write_table(framework_comparison_overall, "36_HedgeFrameworkSensitivity")
  write_table(framework_comparison_market, "37_MarketHedgeFrameworkSensitivity")
  write_table(framework_comparison_models, "38_PairHourHedgeFrameworkSensitivity")

  rm(framework_comparisons, fixed, adaptive, bic, aic)
  invisible(gc())

################################################################################
# 19.2 Weekly BIC Hedge Ratios on Fixed BIC Innovations
################################################################################

  # Weekly refers to the refit schedule. Copula hedge ratios can change
  # daily, even when the marginal coefficients stay fixed.
  weekly_columns <- c(
    "Strategy", "PairID", "Pair", "PH", "Date", "InnovationA", "InnovationDE",
    "HedgedInnovation", "SquaredUnhedgedInnovation", "SquaredHedgedInnovation",
    "AbsoluteHedgedInnovation", "HedgeRatio", "AbsoluteHedgeRatioChange",
    "TurnoverEligible", "NegativeHedge", "HedgeAboveTwo", "BoundaryHedge",
    "BacktestEligible"
  )
  weekly_rolling <- construct_hedge_records(
    exposure = common_exposure,
    ratios = weekly_history_path,
    strategy = "WeeklyHistorical365",
    estimator = "Unrestricted",
    scheme = "Weekly"
  )

  weekly_copulas <- lapply(main_copula_specs, function(item) {
    ratios <- get_route("BIC", "Adaptive", item$Dimension, item$Route)
    hedge <- construct_copula_hedge(
      source = ratios,
      strategy = paste0("Weekly", item$Strategy),
      estimator = "Adjusted",
      evaluation_basis = "CommonBICFixed"
    )
    hedge[, ..weekly_columns]
  })

  weekly_panel <- rbindlist(
    c(list(weekly_rolling[, ..weekly_columns]), weekly_copulas),
    use.names = TRUE
  )

  rm(weekly_rolling, weekly_copulas)
  setkey(weekly_panel, Strategy, PairID, Date)
  weekly_overall <- hedge_evaluation(weekly_panel, "Strategy")
  weekly_market <- hedge_evaluation(weekly_panel, c("Strategy", "Pair"))
  weekly_pair_hour <- hedge_evaluation(
    weekly_panel,
    c("Strategy", "PairID", "Pair", "PH")
  )
  stopifnot(
    nrow(weekly_panel) == 10L * settings$ExpectedObservations,
    !anyDuplicated(weekly_panel, by = c("Strategy", "PairID", "Date")),
    nrow(weekly_overall) == 10L,
    nrow(weekly_market) == 50L,
    nrow(weekly_pair_hour) == 1200L,
    all(weekly_overall$Observations == settings$ExpectedEligibleObservations)
  )

  # Reconcile the nine weekly copula strategies with Section 15.1.
  for (item in main_copula_specs) {
    original <- route_overall[
      Framework == "BIC" & Scheme == "Adaptive" &
        Dimension == item$Dimension & Route == item$Route &
        EvaluationBasis == "CommonBICFixed"
    ]
    weekly <- weekly_overall[Strategy == paste0("Weekly", item$Strategy)]
    stopifnot(nrow(original) == 1L, nrow(weekly) == 1L)
    assert_numeric_equal(
      c(original$HedgedVariance, original$HedgedMSE),
      c(weekly$HedgedVariance, weekly$HedgedMSE),
      item$Strategy
    )
  }

  write_table(weekly_overall, "58_WeeklyHedgeEffectiveness")
  write_table(weekly_market, "59_WeeklyHedgeEffectivenessByMarket")
  write_table(weekly_pair_hour, "60_WeeklyHedgeEffectivenessByPairHour")

################################################################################
# 19.3 Comparisons with Fixed and Historical Hedges
################################################################################

  # A gain of 0.01 in variance reduction equals one percentage point.
  weekly_comparisons <- list()

  for (item in main_copula_specs) {
    fixed_name <- item$Strategy
    weekly_name <- paste0("Weekly", fixed_name)
    label <- paste0(weekly_name, "_vs_Fixed")
    weekly_comparisons[[label]] <- compare_hedges(
      primary_hedges[Strategy == fixed_name],
      weekly_panel[Strategy == weekly_name],
      label
    )
  }

  weekly_final_names <- c("WeeklyBivariateFinalBIC", "WeeklyMultivariateFinalBIC")

  for (weekly_name in weekly_final_names) {
    for (benchmark in c("UnitHedge", "RollingHistorical", "EWMAHistorical",
                        "WeeklyHistorical365")) {
      base <- if (benchmark == "WeeklyHistorical365") {
        weekly_panel[Strategy == benchmark]
      } else {
        primary_hedges[Strategy == benchmark]
      }
      label <- paste0(weekly_name, "_vs_", benchmark)
      weekly_comparisons[[label]] <- compare_hedges(
        base,
        weekly_panel[Strategy == weekly_name],
        label
      )
    }
  }

  weekly_bivariate <- weekly_panel[Strategy == "WeeklyBivariateFinalBIC"]
  weekly_static <- weekly_panel[Strategy == "WeeklyBivariateStaticBIC"]
  weekly_comparisons[["WeeklyMultivariate_vs_Bivariate"]] <- compare_hedges(
    weekly_bivariate,
    weekly_panel[Strategy == "WeeklyMultivariateFinalBIC"],
    "WeeklyMultivariate_vs_Bivariate"
  )

################################################################################
# 19.4 Joint BIC, Static BIC and Matched GAS Hedges
################################################################################

  selected_weekly <- get_route("BIC", "Adaptive", 2L, "FinalBIC")
  selected_gas <- selected_weekly[Type == "GAS"]
  selection_index <- match(selected_gas$PairID, gas_selection$PairID)
  family_map <- unique(same_family_source[, .(PairID, ModelID, FamilyCode)])
  counterparts <- hedge_source[
    Framework == "BIC" & Scheme == "Adaptive" &
      Dimension == 2L & Type == "Static" & ModelID %in% family_map$ModelID
  ]
  family_index <- match(counterparts$PairID, family_map$PairID)

  stopifnot(
    setequal(gas_selection$PairID, gas_pairs),
    setequal(selected_gas$PairID, gas_pairs),
    all(selected_gas$ModelID == gas_selection$WeeklyModel[selection_index]),
    all(selected_gas$FamilyCode == gas_selection$WeeklyFamily[selection_index]),
    nrow(family_map) == 30L,
    !anyDuplicated(family_map$PairID),
    nrow(counterparts) == nrow(family_map) * n_test,
    setequal(counterparts$PairID, available_same_family$PairID),
    all(counterparts$ModelID == family_map$ModelID[family_index]),
    all(counterparts$FamilyCode == family_map$FamilyCode[family_index]),
    all(family_map$FamilyCode ==
          gas_selection$WeeklyFamily[match(family_map$PairID, gas_selection$PairID)])
  )

  weekly_same_family <- construct_copula_hedge(
    counterparts,
    "WeeklySameFamilyStatic"
  )[, ..weekly_columns]
  weekly_comparisons[["WeeklyFinal120_vs_StaticBIC"]] <- compare_hedges(
    weekly_static,
    weekly_bivariate,
    "WeeklyFinal120_vs_StaticBIC"
  )
  weekly_comparisons[["WeeklyGAS39_vs_StaticBIC"]] <- compare_hedges(
    weekly_static[PairID %in% gas_pairs],
    weekly_bivariate[PairID %in% gas_pairs],
    "WeeklyGAS39_vs_StaticBIC"
  )
  weekly_comparisons[["WeeklyGAS30_vs_SameFamilyStatic"]] <- compare_hedges(
    weekly_same_family,
    weekly_bivariate[PairID %in% family_map$PairID],
    "WeeklyGAS30_vs_SameFamilyStatic"
  )
  weekly_summary <- combine_component(weekly_comparisons, "Overall")
  weekly_comparison_market <- combine_component(weekly_comparisons, "Market")
  weekly_models <- combine_component(weekly_comparisons, "Models")
  weekly_daily <- combine_component(weekly_comparisons, "Daily")
  stopifnot(
    nrow(weekly_summary) == 21L,
    !anyDuplicated(weekly_summary$Comparison),
    sum(weekly_summary$ComparedModels == 120L) == 19L,
    weekly_summary[Comparison == "WeeklyGAS39_vs_StaticBIC", ComparedModels] == 39L,
    weekly_summary[Comparison == "WeeklyGAS30_vs_SameFamilyStatic", ComparedModels] == 30L,
    all(weekly_summary[ComparedModels == 120L, Observations] ==
          settings$ExpectedEligibleObservations),
    nrow(weekly_models) == sum(weekly_summary$ComparedModels)
  )

################################################################################
# 19.5 Contribution of the 39 GAS Selections to Squared Loss
################################################################################

  # Check the 81 unchanged ratios and recover the full-sample MSE gain
  # from the 39 GAS selections using their eligible observation count.
  unchanged <- merge(
    weekly_bivariate[!PairID %in% gas_pairs, .(PairID, Date, Final = HedgeRatio)],
    weekly_static[!PairID %in% gas_pairs, .(PairID, Date, Static = HedgeRatio)],
    by = c("PairID", "Date"),
    all = TRUE
  )
  stopifnot(nrow(unchanged) == 81L * n_test)
  assert_numeric_equal(unchanged$Final, unchanged$Static, "Unchanged static hedges")
  full_gain <- weekly_summary[Comparison == "WeeklyFinal120_vs_StaticBIC"]
  gas_gain <- weekly_summary[Comparison == "WeeklyGAS39_vs_StaticBIC"]
  gas_contribution <- data.table(
    FullObservations = full_gain$Observations,
    GASObservations = gas_gain$Observations,
    FullMSEGain = full_gain$MeanSquaredLossImprovement,
    ReconstructedMSEGain = gas_gain$MeanSquaredLossImprovement *
      gas_gain$Observations / full_gain$Observations
  )
  assert_numeric_equal(
    gas_contribution$FullMSEGain,
    gas_contribution$ReconstructedMSEGain,
    "Weekly GAS contribution to full-sample MSE"
  )
  write_table(weekly_summary, "61_WeeklyPairedComparisons")
  write_table(weekly_comparison_market, "62_WeeklyPairedComparisonsByMarket")
  write_table(weekly_models, "63_WeeklyPairedComparisonsByPairHour")
  write_table(gas_selection, "64_WeeklyGASSelectionAudit")
  write_table(gas_contribution, "65_WeeklyGASContribution")

  rm(weekly_comparisons, selected_gas, selected_weekly, counterparts, unchanged)
  invisible(gc())

################################################################################
# 19.6 Daily Losses and Refit Blocks
################################################################################

  # Retain daily sums and counts. Two daylight-saving dates have fewer
  # eligible observations than the other dates.
  weekly_daily[, Block := block_id[match(Date, forecast_dates)]]
  setorder(weekly_daily, Comparison, Date)

  weekly_inference_audit <- weekly_daily[,
    .(
      Days = .N,
      AllDatesPresent = .N == n_test && all(as.Date(Date) == forecast_dates),
      Blocks = uniqueN(Block),
      EligibleN = sum(EligibleObservations),
      Baseline = sum(BaselineHedgedLoss) / sum(EligibleObservations),
      Alternative = sum(AlternativeHedgedLoss) / sum(EligibleObservations),
      Gain = sum(SquaredLossImprovement) / sum(EligibleObservations)
    ),
    by = Comparison
  ]
  index <- match(weekly_summary$Comparison, weekly_inference_audit$Comparison)
  stopifnot(
    !anyNA(index),
    all(weekly_inference_audit$AllDatesPresent),
    all(weekly_inference_audit$Blocks == nrow(weekly_schedule)),
    all(weekly_inference_audit$EligibleN[index] == weekly_summary$Observations)
  )
  assert_numeric_equal(
    weekly_inference_audit$Baseline[index],
    weekly_summary$BaselineMSE,
    "Reconstructed baseline MSE"
  )
  assert_numeric_equal(
    weekly_inference_audit$Alternative[index],
    weekly_summary$AlternativeMSE,
    "Reconstructed weekly MSE"
  )
  assert_numeric_equal(
    weekly_inference_audit$Gain[index],
    weekly_summary$MeanSquaredLossImprovement,
    "Reconstructed weekly MSE gain"
  )

  weekly_blocks <- weekly_daily[,
    .(
      FirstDelivery = min(Date),
      LastDelivery = max(Date),
      Days = .N,
      Observations = sum(EligibleObservations),
      MeanSquaredLossImprovement = sum(SquaredLossImprovement) / sum(EligibleObservations),
      MeanAbsoluteLossImprovement = sum(AbsoluteLossImprovement) / sum(EligibleObservations)
    ),
    by = .(Comparison, Block)
  ]
  stopifnot(
    nrow(weekly_blocks) == nrow(weekly_summary) * nrow(weekly_schedule),
    all(weekly_blocks$Days == weekly_schedule$ForecastObservations[weekly_blocks$Block])
  )

################################################################################
# 19.7 Sensitivity to Unsuccessful Refits
################################################################################

  # A refit may fail more often in a volatile period. These comparisons
  # describe the affected dates without assigning a cause.
  fallback_results <- rbindlist(lapply(weekly_final_names, function(id) {
    fixed_id <- sub("^Weekly", "", id)
    joined <- merge(
      primary_hedges[Strategy == fixed_id & BacktestEligible == 1,
                     .(PairID, Date, FixedLoss = SquaredHedgedInnovation)],
      weekly_panel[Strategy == id & BacktestEligible == 1,
                   .(PairID, Date, WeeklyLoss = SquaredHedgedInnovation)],
      by = c("PairID", "Date"),
      all = TRUE
    )
    joined <- merge(joined, weekly_status, by = c("PairID", "Date"), all = TRUE)
    stopifnot(nrow(joined) == settings$ExpectedEligibleObservations, !anyNA(joined))
    joined[, Fallback := if (id == "WeeklyBivariateFinalBIC") PairFallback else AnySixFallback]
    joined[,
      .(
        Strategy = id,
        Scope = if (id == "WeeklyBivariateFinalBIC") "Either margin" else "Any of six",
        Observations = .N,
        FixedMSE = mean(FixedLoss),
        WeeklyMSE = mean(WeeklyLoss),
        MSEGain = mean(FixedLoss - WeeklyLoss)
      ),
      by = Fallback
    ]
  }))

  write_table(weekly_daily, "66_WeeklyComparisonsDailyLosses")
  write_table(weekly_inference_audit, "67_WeeklyInferenceAudit")
  write_table(weekly_blocks, "68_HedgePerformanceByRefitBlock")
  write_table(fallback_results, "69_WeeklyFallbackSensitivity")

  announce("Weekly hedges, matched comparisons and daily inference inputs verified.")


################################################################################
# 20. PAIRED COMPARISONS OF RAW AND ADJUSTED HEDGES
################################################################################

  estimator_comparisons <- list()
  counter <- 0L

  for (dimension in c(2L, 6L)) {
    for (scheme in c("Fixed", "Adaptive")) {
      raw <- estimator_records[
        Dimension == dimension & Scheme == scheme & Estimator == "Raw"
      ]
      adjusted <- estimator_records[
        Dimension == dimension & Scheme == scheme & Estimator == "Adjusted"
      ]
      constrained <- estimator_records[
        Dimension == dimension & Scheme == scheme & Estimator == "Constrained"
      ]
      counter <- counter + 1L
      estimator_comparisons[[counter]] <-
        compare_hedges(
          raw,
          adjusted,
          paste0("Dimension", dimension, "_", scheme, "_Adjusted_vs_Raw")
        )
      counter <- counter + 1L
      estimator_comparisons[[counter]] <-
        compare_hedges(
          adjusted,
          constrained,
          paste0("Dimension", dimension, "_", scheme, "_Constrained_vs_Adjusted")
        )
    }
  }

  estimator_comparison_overall <- combine_component(estimator_comparisons, "Overall")
  estimator_comparison_models <- combine_component(estimator_comparisons, "Models")
  estimator_comparison_daily <- combine_component(estimator_comparisons, "Daily")
  write_table(estimator_comparison_overall, "39_HedgeEstimatorEconomicComparison")
  write_table(
    estimator_comparison_models,
    "40_PairHourHedgeEstimatorEconomicComparison"
  )

  rm(estimator_comparisons, raw, adjusted, constrained)
  invisible(gc())


################################################################################
# 21. MODEL-IMPLIED AND REALISED VARIANCE REDUCTION
################################################################################

  # The mean of the conditional variance reductions and the reduction in
  # pooled realised variance measure different quantities.
  model_implied_market <- primary_copula_records[
    BacktestEligible == 1,
    .(
      Observations = .N,
      MeanModelImpliedEffectiveness = mean(ModelImpliedHedgeEffectiveness)
    ),
    by = .(Strategy, Pair)
  ]

  implied_realized_comparison <- merge(
    model_implied_market,
    primary_market[,
      .(
        Strategy,
        Pair,
        RealizedVarianceEffectiveness = VarianceHedgeEffectiveness,
        RealizedMSEEffectiveness = MSEHedgeEffectiveness
      )
    ],
    by = c("Strategy", "Pair")
  )

  implied_realized_comparison[,
    RealizedMinusImplied :=
      RealizedVarianceEffectiveness - MeanModelImpliedEffectiveness
  ]
  write_table(implied_realized_comparison, "41_ModelImpliedRealizedHedgeEffectiveness")


################################################################################
# 22. HEDGE RATIO STABILITY AND TURNOVER
################################################################################

################################################################################
# 22.1 Changes in Hedge Ratios
################################################################################

  hedge_turnover_summary <- primary_overall[,
    .(
      Strategy,
      MeanHedgeRatio,
      MedianHedgeRatio,
      HedgeRatioSD,
      MinimumHedgeRatio,
      MaximumHedgeRatio,
      NegativeHedgeFrequency,
      AboveTwoFrequency,
      BoundaryHedgeFrequency,
      TurnoverObservations,
      MeanAbsoluteHedgeRatioChange,
      TotalAbsoluteHedgeRatioChange
    )
  ]

  write_table(hedge_turnover_summary, "42_HedgeRatioStabilityAndTurnover")

################################################################################
# 22.2 Mean Squared Error and Turnover
################################################################################

  # Compare squared losses and turnover separately. A strategy is dominated
  # if another has no higher MSE or turnover and improves at least one.
  risk_turnover_frontier <- primary_overall[,
    .(
      Strategy,
      HedgedVariance,
      HedgedMSE,
      VarianceHedgeEffectiveness,
      MeanAbsoluteHedgeRatioChange
    )
  ]
  risk_turnover_frontier[, ParetoEfficient := TRUE]

  for (i in seq_len(nrow(risk_turnover_frontier))) {
    current <- risk_turnover_frontier[i]
    dominated <- risk_turnover_frontier[
      HedgedMSE <=
        current$HedgedMSE & MeanAbsoluteHedgeRatioChange <=
        current$MeanAbsoluteHedgeRatioChange &
        (
          HedgedMSE <
            current$HedgedMSE |
            MeanAbsoluteHedgeRatioChange < current$MeanAbsoluteHedgeRatioChange
        )
    ]
    risk_turnover_frontier[i, ParetoEfficient := nrow(dominated) == 0L]
  }

  write_table(risk_turnover_frontier, "43_RiskTurnoverParetoComparison")


################################################################################
# 23. HEDGE PERFORMANCE BY MARKET AND DELIVERY PERIOD
################################################################################

################################################################################
# 23.1 Strategy Rankings by Market Pair and Hour
################################################################################

  primary_pair_hour[,
    VarianceRank := frank(HedgedVariance, ties.method = "min"),
    by = PairID
  ]
  primary_pair_hour[, MSERank := frank(HedgedMSE, ties.method = "min"), by = PairID]
  primary_pair_hour[,
    PositiveES99Rank :=
      frank(PositiveES99, ties.method = "min"),
    by = PairID
  ]
  primary_pair_hour[,
    NegativeES99Rank :=
      frank(NegativeES99, ties.method = "min"),
    by = PairID
  ]

  hedge_ranking_summary <- primary_pair_hour[,
    .(
      Models = .N,
      PositiveVarianceEffectiveness = sum(VarianceHedgeEffectiveness > 0),
      PositiveMSEEffectiveness = sum(MSEHedgeEffectiveness > 0),
      MeanVarianceRank = mean(VarianceRank),
      MeanMSERank = mean(MSERank),
      MeanPositiveES99Rank = mean(PositiveES99Rank),
      MeanNegativeES99Rank = mean(NegativeES99Rank),
      BestVarianceModels = sum(VarianceRank == 1L),
      BestMSEModels = sum(MSERank == 1L)
    ),
    by = Strategy
  ]

  write_table(primary_pair_hour, "44_PairHourHedgeRankings")
  write_table(hedge_ranking_summary, "45_HedgeRankingSummary")

################################################################################
# 23.2 Hedging Effectiveness by Delivery Hour
################################################################################

  primary_hour <- hedge_evaluation(primary_hedges, c("Strategy", "PH"))
  write_table(primary_hour, "46_HourlyHedgeEffectiveness")

################################################################################
# 23.3 Monthly Hedging Effectiveness
################################################################################

  primary_hedges[, ForecastMonth := format(Date, "%Y-%m")]
  monthly_hedge_evaluation <- hedge_evaluation(
    primary_hedges,
    c("Strategy", "ForecastMonth")
  )
  stopifnot(nrow(monthly_hedge_evaluation) == 15L * 11L)
  write_table(monthly_hedge_evaluation, "47_MonthlyHedgeEffectiveness")


################################################################################
# 24. MONTE CARLO VARIATION IN HEDGE RATIOS
################################################################################

################################################################################
# 24.1 Forecasts Flagged in Script 12
################################################################################

  # Keep flagged forecasts in the main results. Check how sensitive the
  # hedges are to the simulation discrepancies identified in Script 12.
  primary_mc_keys <- unique(monte_carlo_candidates[, .(ForecastID, PairID, Date)])
  primary_mc_keys[, Date := as.Date(Date)]
  primary_mc <- estimator_records[Scheme == "Fixed"]
  primary_mc[, MonteCarloFlag := FALSE]
  primary_mc[
    primary_mc_keys,
    on = .(ForecastID, PairID, Date),
    MonteCarloFlag := TRUE
  ]

  mc_hedge_sensitivity <- primary_mc[
    BacktestEligible == 1,
    .(
      Observations = .N,
      HedgedMSE = mean(SquaredHedgedInnovation),
      UnhedgedMSE = mean(SquaredUnhedgedInnovation),
      MSEEffectiveness =
        1 -
        safe_ratio(mean(SquaredHedgedInnovation), mean(SquaredUnhedgedInnovation)),
      MeanHedgeRatio = mean(HedgeRatio)
    ),
    by = .(Dimension, Estimator, MonteCarloFlag)
  ]

  write_table(mc_hedge_sensitivity, "48_MonteCarloHedgeSensitivity")

################################################################################
# 24.2 Sensitivity to Excluding Flagged Observations
################################################################################

  # Apply the same exclusions to the raw, adjusted and bounded estimates.
  mc_exclusion_summary <- hedge_evaluation(
    primary_mc[MonteCarloFlag == FALSE],
    c("Strategy", "Dimension", "Estimator")
  )
  write_table(mc_exclusion_summary, "49_ExPostMonteCarloFlagExclusion")


################################################################################
# 25. DAILY HEDGE LOSSES FOR STATISTICAL INFERENCE
################################################################################

################################################################################
# 25.1 Daily Losses by Strategy
################################################################################

  # Keep all markets and delivery hours together by date. This preserves
  # the common German price shocks in the inputs for Script 16.
  primary_daily_losses <- primary_hedges[
    BacktestEligible == 1,
    .(
      EligibleObservations = .N,
      SquaredHedgedLoss = sum(SquaredHedgedInnovation),
      AbsoluteHedgedLoss = sum(AbsoluteHedgedInnovation),
      SquaredUnhedgedLoss = sum(SquaredUnhedgedInnovation),
      SquaredLossImprovement = sum(SquaredLossImprovement),
      MeanHedgeRatio = mean(HedgeRatio),
      TotalHedgeRatioChange = sum(AbsoluteHedgeRatioChange, na.rm = TRUE)
    ),
    by = .(Strategy, Date)
  ]

  primary_daily_losses[,
    DailyMeanSquaredHedgedLoss := SquaredHedgedLoss / EligibleObservations
  ]
  primary_daily_losses[,
    DailyMeanAbsoluteHedgedLoss := AbsoluteHedgedLoss / EligibleObservations
  ]
  stopifnot(nrow(primary_daily_losses) == 15L * 310L)
  write_table(primary_daily_losses, "50_DailyPrimaryHedgeLosses")

################################################################################
# 25.2 Pairwise Comparisons of the Primary Strategies
################################################################################

  # The 15 primary strategies yield 105 distinct pairs.
  strategy_names <- sort(unique(primary_hedges$Strategy))
  strategy_pairs <- combn(strategy_names, 2L, simplify = FALSE)
  pairwise_daily_list <- list()
  pairwise_registry_list <- list()

  for (i in seq_along(strategy_pairs)) {
    baseline_name <- strategy_pairs[[i]][1L]
    alternative_name <- strategy_pairs[[i]][2L]
    a <- primary_daily_losses[Strategy == baseline_name]
    b <- primary_daily_losses[Strategy == alternative_name]
    matched <- merge(a, b, by = "Date", suffixes = c("_Baseline", "_Alternative"))
    stopifnot(
      nrow(matched) == 310L,
      all(
        matched$EligibleObservations_Baseline ==
          matched$EligibleObservations_Alternative
      )
    )
    label <- paste0(alternative_name, "_vs_", baseline_name)
    pairwise_daily_list[[i]] <- matched[,
      .(
        Comparison = label,
        Date,
        EligibleObservations = EligibleObservations_Baseline,
        SquaredLossImprovement =
          SquaredHedgedLoss_Baseline - SquaredHedgedLoss_Alternative,
        AbsoluteLossImprovement =
          AbsoluteHedgedLoss_Baseline - AbsoluteHedgedLoss_Alternative,
        BaselineHedgedLoss = SquaredHedgedLoss_Baseline,
        AlternativeHedgedLoss = SquaredHedgedLoss_Alternative
      )
    ]
    pairwise_registry_list[[i]] <- data.table(
      Comparison = label,
      Baseline = baseline_name,
      Alternative = alternative_name,
      PositiveFavoursAlternative = TRUE
    )
    cat(
      sprintf(
        "[%03d/%03d] %s | Inference inputs completed\n",
        i,
        length(strategy_pairs),
        label
      )
    )
    flush.console()
  }

  pairwise_daily <- rbindlist(pairwise_daily_list)
  pairwise_registry <- rbindlist(pairwise_registry_list)
  stopifnot(nrow(pairwise_registry) == 105L, nrow(pairwise_daily) == 105L * 310L)
  pairwise_daily[,
    SquaredLossImprovementDailyMean := SquaredLossImprovement / EligibleObservations
  ]
  pairwise_daily[,
    AbsoluteLossImprovementDailyMean := AbsoluteLossImprovement / EligibleObservations
  ]
  write_table(pairwise_registry, "51_HedgeStatisticalComparisonRegistry")

################################################################################
# 25.3 Daily Loss Differences
################################################################################

  label_daily <- function(x, family) {
    a <- copy(x)
    a[, ComparisonFamily := family]
    a
  }

  daily_hedge_inference <- rbindlist(
    list(
      label_daily(pairwise_daily, "AllPrimaryHedgePairs"),
      label_daily(historical_comparison_daily, "CopulaVersusHistorical"),
      label_daily(bivariate_multivariate_comparison$Daily, "BivariateMultivariate"),
      label_daily(gas_comparison$Daily, "PrimaryGAS"),
      label_daily(same_family_comparison$Daily, "SameFamilyGAS"),
      label_daily(gas_excluded_comparison$Daily, "ExPostGASRecoverySensitivity"),
      label_daily(gas_historical_daily, "GASVersusHistorical"),
      label_daily(framework_comparison_daily, "MarginalFrameworkSensitivity"),
      label_daily(estimator_comparison_daily, "HedgeEstimatorSensitivity")
    ),
    use.names = TRUE,
    fill = TRUE
  )

  setorder(daily_hedge_inference, ComparisonFamily, Comparison, Date)

  hedge_inference_audit <- daily_hedge_inference[,
    .(
      Days = .N,
      UniqueDates = uniqueN(Date),
      EligibleObservations = sum(EligibleObservations),
      MinimumDailyObservations = min(EligibleObservations),
      AllDatesPresent = setequal(Date, forecast_dates)
    ),
    by = .(ComparisonFamily, Comparison)
  ]

  expected_hedge_inference_series <- 105L + 18L + 1L + 1L + 1L + 1L + 5L + 8L + 8L

  stopifnot(
    expected_hedge_inference_series == 148L,
    nrow(hedge_inference_audit) == 148L,
    nrow(daily_hedge_inference) == 148L * 310L,
    all(hedge_inference_audit$Days == 310L),
    all(hedge_inference_audit$UniqueDates == 310L),
    all(hedge_inference_audit$AllDatesPresent),
    all(hedge_inference_audit$MinimumDailyObservations > 0),
    all(is.finite(daily_hedge_inference$SquaredLossImprovementDailyMean))
  )

  write_table(daily_hedge_inference, "52_DailyHedgeStatisticalInferenceInputs")
  write_table(hedge_inference_audit, "53_HedgeStatisticalInferenceValidation")

################################################################################
# 25.4 Loss Matrices for the Model Confidence Set
################################################################################

  hedge_loss_matrices <- list()

  for (metric in c("DailyMeanSquaredHedgedLoss", "DailyMeanAbsoluteHedgedLoss")) {
    a <- primary_daily_losses[, .(Date, Strategy, DailyLoss = get(metric))]
    wide <- dcast(a, Date ~ Strategy, value.var = "DailyLoss")
    setorder(wide, Date)
    stopifnot(
      nrow(wide) == 310L,
      ncol(wide) == 16L,
      all(wide$Date == forecast_dates)
    )
    M <- as.matrix(wide[, setdiff(names(wide), "Date"), with = FALSE])
    rownames(M) <- as.character(wide$Date)
    stopifnot(all(is.finite(M)))
    hedge_loss_matrices[[metric]] <- M
  }

################################################################################
# 25.5 Paired Innovations for the Block Bootstrap
################################################################################

  # Retain paired innovations so Script 16 can recompute variance and
  # empirical Expected Shortfall within each bootstrap sample.
  hedge_bootstrap_inputs <- primary_hedges[
    BacktestEligible == 1,
    .(
      Strategy,
      PairID,
      Pair,
      PH,
      Date,
      InnovationA,
      InnovationDE,
      HedgeRatio,
      HedgedInnovation
    )
  ]

  stopifnot(nrow(hedge_bootstrap_inputs) == 15L * 37190L)

  gas_bootstrap_inputs <- rbindlist(
    list(
      static_hedges[
        BacktestEligible == 1,
        .(Strategy = "StaticBIC", PairID, Date, InnovationA, HedgedInnovation)
      ],
      gas_hedges[
        BacktestEligible == 1,
        .(Strategy = "GAS", PairID, Date, InnovationA, HedgedInnovation)
      ]
    )
  )

################################################################################
# 25.6 Cumulative Loss Differences
################################################################################

  cumulative_hedge <- copy(daily_hedge_inference)

  cumulative_hedge[,
    CumulativeSquaredLossImprovement := cumsum(SquaredLossImprovement),
    by = .(ComparisonFamily, Comparison)
  ]
  write_table(cumulative_hedge, "54_CumulativeHedgeLossImprovements")

################################################################################
# 25.7 Overlap between Weekly and Existing Comparisons
################################################################################

  # Two of the 21 weekly comparisons repeat earlier comparisons. Match
  # their daily losses before marking the other 19 as additional tests.
  weekly_registry <- weekly_summary[, .(Comparison, ComparedModels, Observations)]
  weekly_registry[, AlreadyReportedAs := NA_character_]

  for (architecture in c("Bivariate", "Multivariate")) {
    old_label <- paste0(architecture, "_BIC_Adaptive_vs_Fixed")
    new_label <- paste0("Weekly", architecture, "FinalBIC_vs_Fixed")
    original_days <- framework_comparison_daily[Comparison == old_label]
    new_days <- weekly_daily[Comparison == new_label]
    setorder(original_days, Date)
    setorder(new_days, Date)
    stopifnot(
      nrow(original_days) == n_test,
      identical(original_days$Date, new_days$Date),
      all(original_days$EligibleObservations == new_days$EligibleObservations)
    )
    for (metric in c("SquaredLossImprovement", "AbsoluteLossImprovement")) {
      assert_numeric_equal(original_days[[metric]], new_days[[metric]], new_label)
    }
    weekly_registry[Comparison == new_label, AlreadyReportedAs := old_label]
  }

  weekly_registry[, AdditionalContrast := is.na(AlreadyReportedAs)]
  stopifnot(sum(weekly_registry$AdditionalContrast) == 19L)
  write_table(weekly_registry, "70_WeeklyComparisonRegistry")

################################################################################
# 25.8 Inference Inputs for Script 16
################################################################################

  hedge_inference_inputs <- list(
    WeeklySchedule = weekly_schedule,
    WeeklyInputAudit = weekly_input_audit,
    WeeklyGASSelectionAudit = gas_selection,
    WeeklyComparisonRegistry = weekly_registry,
    WeeklyDailyHedgeInference = weekly_daily,
    WeeklyInferenceAudit = weekly_inference_audit,
    WeeklyFallbackExposure = weekly_status,
    WeeklyHistoryAudit = weekly_history_audit,
    WeeklyHedgeBootstrapInputs = weekly_panel[BacktestEligible == 1],
    WeeklySameFamilyBootstrapInputs = weekly_same_family[BacktestEligible == 1],
    WeeklySameFamilyMap = family_map,
    SourceLogMD5 = source_log_hashes,
    DailyPrimaryHedgeLosses = primary_daily_losses,
    DailyRouteHedgeLosses = route_daily,
    AllPairwiseDailyHedgeComparisons = pairwise_daily,
    DailyHedgeInference = daily_hedge_inference,
    HedgeLossMatrices = hedge_loss_matrices,
    HedgeBootstrapInputs = hedge_bootstrap_inputs,
    GASBootstrapInputs = gas_bootstrap_inputs,
    ComparisonRegistry = pairwise_registry,
    InferenceAudit = hedge_inference_audit,
    ForecastDates = forecast_dates,
    Settings = settings,
    SourceMD5 = source_hashes,
    DailyAggregation = TRUE,
    CommonExposureComparisons = TRUE,
    CrossMarketIndependenceAssumed = FALSE,
    CrossHourIndependenceAssumed = FALSE,
    FormalComparativeInferencePerformed = FALSE
  )

  # Archive an existing inference file before resuming an incomplete run.
  if (file.exists(inference_path)) {
    archive_path <- tempfile(
      pattern = "PreviousHedgeInferenceInputs_",
      tmpdir = cpdir,
      fileext = ".archive"
    )
    stopifnot(file.rename(inference_path, archive_path))
  }

  save_new(hedge_inference_inputs, inference_path)
  inference_hash <- md5(inference_path)

  rm(hedge_inference_inputs)
  invisible(gc())

################################################################################
# 25.9 Verification of Saved Inference Inputs
################################################################################

  inference_check <- readRDS(inference_path)

  stopifnot(
    identical(inference_check$WeeklySchedule, weekly_schedule),
    identical(inference_check$SourceMD5, source_hashes),
    nrow(inference_check$DailyHedgeInference) == 148L * n_test,
    nrow(inference_check$WeeklyDailyHedgeInference) == 21L * n_test,
    nrow(inference_check$WeeklyHedgeBootstrapInputs) ==
      10L * settings$ExpectedEligibleObservations,
    nrow(inference_check$WeeklySameFamilyBootstrapInputs) ==
      weekly_summary[Comparison == "WeeklyGAS30_vs_SameFamilyStatic", Observations],
    all(inference_check$WeeklyInferenceAudit$AllDatesPresent),
    sum(inference_check$WeeklyComparisonRegistry$AdditionalContrast) == 19L
  )

  rm(inference_check, weekly_panel, weekly_bivariate, weekly_static, weekly_same_family)
  invisible(gc())

  announce("Hedging statistical inference inputs: COMPLETED")


################################################################################
# 26. TABLES AND FIGURES
################################################################################

################################################################################
# 26.1 Figure Settings and Strategy Labels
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

  strategy_labels <- c(
    Unhedged = "Unhedged",
    UnitHedge = "Unit hedge",
    FixedHistorical = "Fixed historical",
    ExpandingHistorical = "Expanding historical",
    RollingHistorical = "Rolling historical",
    EWMAHistorical = "EWMA historical",
    BivariateIndependence = "Bivariate independence",
    BivariateGaussian = "Bivariate Gaussian",
    BivariateStudentT = "Bivariate Student-t",
    BivariateStaticBIC = "Bivariate selected static",
    BivariateFinalBIC = "Bivariate final BIC",
    BivariateGASOnlyBIC = "Bivariate GAS-only",
    MultivariateGaussian = "Multivariate Gaussian",
    MultivariateStudentT = "Multivariate Student-t",
    MultivariateFinalBIC = "Multivariate final BIC"
  )

################################################################################
# 26.2 Main Hedging Results
################################################################################

  thesis_hedge_table <- merge(
    primary_overall[,
      .(
        Strategy,
        Observations,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness,
        HedgedSD,
        HedgedRMSE,
        PositiveVaR95,
        PositiveES95,
        PositiveVaR99,
        PositiveES99,
        NegativeVaR95,
        NegativeES95,
        NegativeVaR99,
        NegativeES99,
        MeanHedgeRatio,
        HedgeRatioSD,
        MeanAbsoluteHedgeRatioChange
      )
    ],
    aggregation_summary[,
      .(
        Strategy,
        MeanMarketVarianceEffectiveness,
        MeanPairHourVarianceEffectiveness,
        PositiveVarianceEffectivenessModels
      )
    ],
    by = "Strategy"
  )

  thesis_hedge_table[, Model := unname(strategy_labels[Strategy])]
  setorder(thesis_hedge_table, -VarianceHedgeEffectiveness)
  write_table(thesis_hedge_table, "55_ThesisOverallHedgingPerformance")
  main_plot_models <- c(
    "Unhedged",
    "UnitHedge",
    "FixedHistorical",
    "ExpandingHistorical",
    "RollingHistorical",
    "EWMAHistorical",
    "BivariateStaticBIC",
    "BivariateFinalBIC",
    "MultivariateFinalBIC"
  )

################################################################################
# 26.3 Realised Variance Reduction
################################################################################

  p1 <- ggplot(
    thesis_hedge_table,
    aes(
      x = reorder(Model, VarianceHedgeEffectiveness),
      y = 100 * VarianceHedgeEffectiveness
    )
  ) +
    geom_col(fill = "#4477AA", width = 0.70) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    labs(x = NULL, y = "Realized variance reduction (%)") +
    theme_thesis

  save_figure(p1, "01_OverallVarianceHedgeEffectiveness.png", 12, 9)

################################################################################
# 26.4 Variance and Mean Squared Error Reduction
################################################################################

  effectiveness_plot <- melt(
    thesis_hedge_table[Strategy %in% main_plot_models],
    id.vars = c("Strategy", "Model"),
    measure.vars = c("VarianceHedgeEffectiveness", "MSEHedgeEffectiveness"),
    variable.name = "Measure",
    value.name = "Effectiveness"
  )

  p2 <- ggplot(
    effectiveness_plot,
    aes(x = Model, y = 100 * Effectiveness, fill = Measure)
  ) +
    geom_col(position = "dodge") +
    coord_flip() +
    labs(x = NULL, y = "Realized effectiveness (%)", fill = NULL) +
    theme_thesis

  save_figure(p2, "02_VarianceMSEHedgeEffectiveness.png", 13, 8)

################################################################################
# 26.5 Hedging Effectiveness by Market Pair
################################################################################

  market_plot <- primary_market[Strategy %in% main_plot_models]
  market_plot[, Model := unname(strategy_labels[Strategy])]

  p3 <- ggplot(
    market_plot,
    aes(x = Pair, y = Model, fill = 100 * VarianceHedgeEffectiveness)
  ) +
    geom_tile(color = "white") +
    geom_text(
      aes(label = sprintf("%.1f", 100 * VarianceHedgeEffectiveness)),
      size = 3.5
    ) +
    scale_fill_gradient2(
      low = "#B2182B",
      mid = "white",
      high = "#2166AC",
      midpoint = 0
    ) +
    labs(x = NULL, y = NULL, fill = "Variance reduction (%)") +
    theme_thesis

  save_figure(p3, "03_MarketHedgeEffectivenessHeatmap.png", 13, 8)

################################################################################
# 26.6 Hedging Effectiveness by Delivery Hour
################################################################################

  hour_plot <- primary_hour[
    Strategy %in% c(
      "UnitHedge",
      "FixedHistorical",
      "RollingHistorical",
      "EWMAHistorical",
      "BivariateStaticBIC",
      "BivariateFinalBIC",
      "MultivariateFinalBIC"
    )
  ]

  p4 <- ggplot(
    hour_plot,
    aes(x = PH, y = 100 * VarianceHedgeEffectiveness, color = Strategy)
  ) +
    geom_line(linewidth = 0.8) +
    scale_x_continuous(breaks = seq(1, 24, by = 2)) +
    scale_color_discrete(labels = strategy_labels) +
    labs(x = "Delivery hour", y = "Variance reduction (%)", color = NULL) +
    theme_thesis

  save_figure(p4, "04_HourlyHedgeEffectiveness.png", 14, 8)

################################################################################
# 26.7 Realised 99% Expected Shortfall in Both Directions
################################################################################

  es_plot <- melt(
    thesis_hedge_table[Strategy %in% main_plot_models],
    id.vars = c("Strategy", "Model"),
    measure.vars = c("PositiveES99", "NegativeES99"),
    variable.name = "Exposure",
    value.name = "ExpectedShortfall"
  )

  p5 <- ggplot(es_plot, aes(x = Model, y = ExpectedShortfall)) +
    geom_col(fill = "#4477AA") +
    coord_flip() +
    facet_wrap(~ Exposure, scales = "free_x") +
    labs(x = NULL, y = "Realized 99% ES (EUR/MWh)") +
    theme_thesis

  save_figure(p5, "05_RealizedExtremeHedgedExpectedShortfall.png", 15, 8)

################################################################################
# 26.8 Risk Reduction and Turnover
################################################################################

  turnover_plot <- risk_turnover_frontier[Strategy %in% main_plot_models]
  turnover_plot[, Model := unname(strategy_labels[Strategy])]

  p6 <- ggplot(
    turnover_plot,
    aes(
      x = MeanAbsoluteHedgeRatioChange,
      y = 100 * VarianceHedgeEffectiveness,
      color = Model
    )
  ) +
    geom_point(size = 3.5) +
    labs(
      x = "Mean absolute hedge ratio adjustment",
      y = "Realized variance reduction (%)",
      color = NULL
    ) +
    theme_thesis

  save_figure(p6, "06_HedgeRiskTurnoverTradeoff.png", 13, 8)

################################################################################
# 26.9 Changes in Hedging Effectiveness with GAS
################################################################################

  gas_plot <- gas_comparison$Models

  p7 <- ggplot(
    gas_plot,
    aes(
      x = reorder(PairID, HedgeEffectivenessImprovement),
      y = 100 * HedgeEffectivenessImprovement,
      fill = Pair
    )
  ) +
    geom_col() +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    labs(
      x = NULL,
      y = "GAS hedge effectiveness improvement (percentage points)",
      fill = NULL
    ) +
    theme_thesis

  save_figure(p7, "07_PrimaryGASStaticHedgeImprovement.png", 13, 11)

################################################################################
# 26.10 Sensitivity to the Hedge Ratio Estimator
################################################################################

  p8 <- ggplot(
    estimator_overall,
    aes(x = Estimator, y = 100 * VarianceHedgeEffectiveness, fill = Estimator)
  ) +
    geom_col(show.legend = FALSE) +
    facet_grid(Dimension ~ Scheme) +
    labs(x = NULL, y = "Realized variance reduction (%)") +
    theme_thesis

  save_figure(p8, "08_RawAdjustedConstrainedHedgeEffectiveness.png", 13, 8)

################################################################################
# 26.11 Hedge Ratios over Time
################################################################################

  path_plot <- primary_hedges[
    PairID == "DK1_DE_PH12" &
      Strategy %in% c(
        "FixedHistorical",
        "RollingHistorical",
        "EWMAHistorical",
        "BivariateStaticBIC",
        "BivariateFinalBIC"
      )
  ]

  p9 <- ggplot(path_plot, aes(x = Date, y = HedgeRatio, color = Strategy)) +
    geom_line(linewidth = 0.7) +
    scale_color_discrete(labels = strategy_labels) +
    labs(x = NULL, y = "Minimum-variance hedge ratio", color = NULL) +
    theme_thesis

  save_figure(p9, "09_DK1DEPH12_HedgeRatioPaths.png", 14, 8)

################################################################################
# 26.12 Hedged and Unhedged Price Innovations
################################################################################

  innovation_plot <- primary_hedges[
    PairID == "DK1_DE_PH12" &
      Strategy %in% c("Unhedged", "EWMAHistorical", "BivariateFinalBIC")
  ]
  innovation_plot[, Model := unname(strategy_labels[Strategy])]

  p10 <- ggplot(innovation_plot, aes(x = Date, y = HedgedInnovation)) +
    geom_line(color = "#4477AA", linewidth = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ Model, ncol = 1) +
    labs(x = NULL, y = "Realized innovation (EUR/MWh)") +
    theme_thesis

  save_figure(p10, "10_HedgedUnhedgedInnovationPaths.png", 14, 10)

################################################################################
# 26.13 Cumulative Differences in Hedged Losses
################################################################################

  p11 <- ggplot(
    cumulative_hedge[
      ComparisonFamily == "CopulaVersusHistorical" &
        Comparison %in% c(
          "BivariateFinalBIC_vs_Unhedged",
          "BivariateFinalBIC_vs_UnitHedge",
          "BivariateFinalBIC_vs_FixedHistorical",
          "BivariateFinalBIC_vs_EWMAHistorical",
          "BivariateFinalBIC_vs_RollingHistorical"
        )
    ],
    aes(x = Date, y = CumulativeSquaredLossImprovement, color = Comparison)
  ) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(x = NULL, y = "Cumulative squared hedging loss improvement", color = NULL) +
    theme_thesis

  save_figure(p11, "11_CumulativeCopulaHistoricalHedgeImprovement.png", 15, 8)

################################################################################
# 26.14 Monthly Hedge Performance
################################################################################

  monthly_plot <- monthly_hedge_evaluation[
    Strategy %in% c(
      "FixedHistorical",
      "RollingHistorical",
      "EWMAHistorical",
      "BivariateStaticBIC",
      "BivariateFinalBIC",
      "MultivariateFinalBIC"
    )
  ]

  p12 <- ggplot(
    monthly_plot,
    aes(
      x = ForecastMonth,
      y = 100 * VarianceHedgeEffectiveness,
      group = Strategy,
      color = Strategy
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_color_discrete(labels = strategy_labels) +
    labs(x = NULL, y = "Monthly variance reduction (%)", color = NULL) +
    theme_thesis + theme(axis.text.x = element_text(angle = 45, hjust = 1))

  save_figure(p12, "12_MonthlyHedgeEffectiveness.png", 14, 8)

################################################################################
# 26.15 Model-Implied and Realised Hedging Effectiveness
################################################################################

  implied_plot <- implied_realized_comparison[
    Strategy %in% c("BivariateStaticBIC", "BivariateFinalBIC", "MultivariateFinalBIC")
  ]

  implied_plot <- melt(
    implied_plot,
    id.vars = c("Strategy", "Pair"),
    measure.vars = c(
      "MeanModelImpliedEffectiveness",
      "RealizedVarianceEffectiveness"
    ),
    variable.name = "Measure",
    value.name = "Effectiveness"
  )

  p13 <- ggplot(
    implied_plot,
    aes(x = Pair, y = 100 * Effectiveness, fill = Measure)
  ) +
    geom_col(position = "dodge") +
    facet_wrap(~ Strategy) +
    labs(x = NULL, y = "Hedge effectiveness (%)", fill = NULL) +
    theme_thesis

  save_figure(p13, "13_ModelImpliedRealizedHedgeEffectiveness.png", 16, 8)

################################################################################
# 26.16 Weekly and Fixed Hedges by Market and Refit Block
################################################################################

  refit_labels <- c(
    WeeklyBivariateFinalBIC_vs_Fixed = "Bivariate",
    WeeklyMultivariateFinalBIC_vs_Fixed = "Six-market"
  )
  refit_plot <- copy(weekly_blocks[Comparison %in% names(refit_labels)])
  refit_plot[, Specification := unname(refit_labels[Comparison])]

  p14 <- ggplot(
    refit_plot,
    aes(x = FirstDelivery, y = MeanSquaredLossImprovement, fill = Specification)
  ) +
    geom_col(width = 5) +
    geom_hline(yintercept = 0, linewidth = 0.35) +
    facet_wrap(~ Specification, ncol = 1) +
    scale_fill_manual(values = c("Bivariate" = "#003366", "Six-market" = "#00796B")) +
    scale_x_date(date_breaks = "1 month", date_labels = "%b") +
    labs(
      x = "First delivery date of refit block, 2026",
      y = "Fixed MSE minus weekly MSE (EUR/MWh)^2",
      caption = "Positive values favour weekly refitting. The last block covers two days."
    ) +
    theme_thesis + theme(legend.position = "none")

  save_figure(p14, "14_WeeklyHedgeMSEByRefitBlock.png", 12, 7)
  market_plot <- copy(weekly_comparison_market[Comparison %in% names(refit_labels)])
  market_plot[, Specification := unname(refit_labels[Comparison])]

  p15 <- ggplot(
    market_plot,
    aes(x = Pair, y = 100 * HedgeEffectivenessImprovement, fill = Specification)
  ) +
    geom_col(position = position_dodge(0.75), width = 0.68) +
    geom_hline(yintercept = 0, linewidth = 0.35) +
    scale_fill_manual(values = c("Bivariate" = "#003366", "Six-market" = "#00796B")) +
    labs(
      x = NULL,
      y = "Weekly minus fixed variance reduction (percentage points)",
      fill = NULL,
      caption = "Both strategies hedge the same fixed BIC innovations."
    ) +
    theme_thesis

  save_figure(p15, "15_WeeklyHedgeEffectivenessGainByMarket.png", 11, 6)

  announce("Thesis-ready hedge tables and figures: COMPLETED")


################################################################################
# 27. FINAL VALIDATION
################################################################################

################################################################################
# 27.1 Source Files and Hedging Results
################################################################################

  source_hashes_after <- setNames(md5(source_paths), names(source_paths))
  source_log_hashes_after <- setNames(md5(source_logs), names(source_logs))

  stopifnot(
    identical(source_hashes, source_hashes_after),
    identical(source_log_hashes, source_log_hashes_after),
    identical(inference_hash, md5(inference_path)),
    nrow(primary_hedges) == 15L * 37200L,
    nrow(primary_overall) == 15L,
    nrow(primary_pair_hour) == 1800L,
    nrow(route_overall) == 112L,
    nrow(historical_temporal_audit) == 360L,
    nrow(hedge_inference_audit) == 148L,
    all(hedge_inference_audit$AllDatesPresent),
    all(primary_exposure_audit$MaximumInnovationADifference <= settings$Tolerance),
    all(primary_exposure_audit$MaximumInnovationDEDifference <= settings$Tolerance)
  )

################################################################################
# 27.2 Unhedged Benchmark and Source Checksums
################################################################################

  unhedged_audit <- primary_overall[Strategy == "Unhedged"]

  stopifnot(
    abs(unhedged_audit$VarianceHedgeEffectiveness) <= 1e-10,
    abs(unhedged_audit$MSEHedgeEffectiveness) <= 1e-10,
    all(primary_hedges[Strategy == "Unhedged", HedgeRatio] == 0),
    all(primary_hedges[Strategy == "UnitHedge", HedgeRatio] == 1)
  )

  source_integrity_audit <- data.table(
    Source = names(source_paths),
    OriginalMD5 = unname(source_hashes),
    FinalMD5 = unname(source_hashes_after),
    Unchanged = unname(source_hashes) == unname(source_hashes_after)
  )
  write_table(source_integrity_audit, "56_FinalHedgeSourceIntegrityValidation")

  announce("All final hedging numerical and integrity checks: PASSED")


################################################################################
# 28. SUMMARY OF HEDGING RESULTS
################################################################################

################################################################################
# 28.1 Summary Functions and Strategy Rankings
################################################################################

  get_primary_metric <- function(strategy_name, column) {
    a <- primary_overall[Strategy == strategy_name]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_aggregation_metric <- function(strategy_name, column) {
    a <- aggregation_summary[Strategy == strategy_name]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_comparison_metric <- function(comparison_name, column) {
    a <- historical_comparison_overall[Comparison == comparison_name]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  best_strategy <- function(metric, maximize = FALSE, historical_only = FALSE) {
    a <- if (historical_only) {
      primary_overall[Strategy %in% historical_strategy_names]
    } else {
      primary_overall
    }
    values <- a[[metric]]
    valid <- is.finite(values)
    if (!any(valid)) {
      return(NA_character_)
    }
    best_value <- if (maximize) {
      max(values[valid])
    } else {
      min(values[valid])
    }
    paste(
      a$Strategy[valid & abs(values - best_value) <= settings$ImprovementTolerance],
      collapse = "; "
    )
  }

################################################################################
# 28.2 Evaluation Summary
################################################################################

  summary15 <- data.frame(
    Script = settings$Script,
    Version = settings$Version,
    RefitFrequency = settings$RefitFrequency,
    EstimationWindow = settings$EstimationWindow,
    WindowDays = settings$WindowDays,
    RefitDays = settings$RefitDays,
    RefitBlocks = nrow(weekly_schedule),
    HistoricalLagDays = settings$HistoricalLagDays,
    PrimaryHistoricalWindowDays = settings$RollingWindowDays,
    WeeklyHedgeStrategies = nrow(weekly_overall),
    WeeklyHedgeComparisons = nrow(weekly_summary),
    AdditionalWeeklyComparisons = sum(weekly_registry$AdditionalContrast),
    BICPairFallbackObservations = sum(weekly_status$PairFallback),
    BICSixZoneFallbackObservations = sum(weekly_status$AnySixFallback),
    WeeklyBivariateHE = weekly_overall[Strategy == "WeeklyBivariateFinalBIC",
                                       VarianceHedgeEffectiveness],
    WeeklyMultivariateHE = weekly_overall[Strategy == "WeeklyMultivariateFinalBIC",
                                          VarianceHedgeEffectiveness],
    WeeklyHistoricalHE = weekly_overall[Strategy == "WeeklyHistorical365",
                                        VarianceHedgeEffectiveness],
    RiskInputVersion = "14_RiskManagement_Weekly365_V2",
    Completed = TRUE,
    PrimaryHedgeStrategies = uniqueN(primary_hedges$Strategy),
    HistoricalHedgeStrategies = length(historical_strategy_names),
    PrimaryCopulaHedgeStrategies = length(main_copula_specs),
    MarketHourRelationships = length(pair_ids),
    ForecastEvaluationDays = n_test,
    OriginalSimulationModels = nrow(model_grid),
    OriginalDependenceRoutes = nrow(route_map),
    AggregateDependenceConfigurations = nrow(route_definitions),
    CompleteRouteExposureEvaluations = nrow(route_overall),
    PrimaryHedgeForecastRecords = nrow(primary_hedges),
    EligiblePrimaryHedgeRecords = sum(primary_hedges$BacktestEligible == 1),
    HistoricalHedgeForecastDates = nrow(historical_hedges),
    HistoricalTemporalValidationChecks = nrow(historical_temporal_audit),
    HistoricalTemporalValidationFailures = sum(!historical_temporal_audit$Valid),
    MaximumHistoricalPerturbationError =
      max(
        historical_temporal_audit$ExpandingPerturbationError,
        historical_temporal_audit$RollingPerturbationError,
        historical_temporal_audit$EWMAPerturbationError
      ),
    MaximumAdjustedHedgeReconstructionError = maximum_adjusted_hedge_error,
    MaximumRawHedgeReconstructionError = maximum_raw_hedge_error,
    MaximumConstrainedHedgeReconstructionError = maximum_constrained_hedge_error,
    MaximumHedgedInnovationReconstructionError = maximum_hedged_innovation_error,
    MaximumConditionalVarianceReconstructionError =
      maximum_conditional_variance_error,
    MaximumCommonExposureError = maximum_exposure_error,
    MaximumPreliminaryReconstructionError =
      max(preliminary_reconstruction$AbsoluteError),
    BestVarianceHedge = best_strategy("VarianceHedgeEffectiveness", maximize = TRUE),
    BestMSEHedge = best_strategy("MSEHedgeEffectiveness", maximize = TRUE),
    BestHistoricalVarianceHedge =
      best_strategy(
        "VarianceHedgeEffectiveness",
        maximize = TRUE,
        historical_only = TRUE
      ),
    BestHistoricalMSEHedge =
      best_strategy("MSEHedgeEffectiveness", maximize = TRUE, historical_only = TRUE),
    BestPositive95ESStrategy = best_strategy("PositiveES95"),
    BestPositive99ESStrategy = best_strategy("PositiveES99"),
    BestNegative95ESStrategy = best_strategy("NegativeES95"),
    BestNegative99ESStrategy = best_strategy("NegativeES99"),
    UnitHedgeVarianceEffectiveness =
      get_primary_metric("UnitHedge", "VarianceHedgeEffectiveness"),
    FixedHistoricalVarianceEffectiveness =
      get_primary_metric("FixedHistorical", "VarianceHedgeEffectiveness"),
    ExpandingHistoricalVarianceEffectiveness =
      get_primary_metric("ExpandingHistorical", "VarianceHedgeEffectiveness"),
    RollingHistoricalVarianceEffectiveness =
      get_primary_metric("RollingHistorical", "VarianceHedgeEffectiveness"),
    EWMAVarianceEffectiveness =
      get_primary_metric("EWMAHistorical", "VarianceHedgeEffectiveness"),
    BivariateStaticVarianceEffectiveness =
      get_primary_metric("BivariateStaticBIC", "VarianceHedgeEffectiveness"),
    BivariateFinalVarianceEffectiveness =
      get_primary_metric("BivariateFinalBIC", "VarianceHedgeEffectiveness"),
    MultivariateFinalVarianceEffectiveness =
      get_primary_metric("MultivariateFinalBIC", "VarianceHedgeEffectiveness"),
    BivariateMeanMarketEffectiveness =
      get_aggregation_metric("BivariateFinalBIC", "MeanMarketVarianceEffectiveness"),
    MultivariateMeanMarketEffectiveness =
      get_aggregation_metric(
        "MultivariateFinalBIC",
        "MeanMarketVarianceEffectiveness"
      ),
    BivariateMeanPairHourEffectiveness =
      get_aggregation_metric(
        "BivariateFinalBIC",
        "MeanPairHourVarianceEffectiveness"
      ),
    MultivariateMeanPairHourEffectiveness =
      get_aggregation_metric(
        "MultivariateFinalBIC",
        "MeanPairHourVarianceEffectiveness"
      ),
    BivariateFinalMSEEffectiveness =
      get_primary_metric("BivariateFinalBIC", "MSEHedgeEffectiveness"),
    MultivariateFinalMSEEffectiveness =
      get_primary_metric("MultivariateFinalBIC", "MSEHedgeEffectiveness"),
    BivariatePositive99ESReduction =
      get_primary_metric("BivariateFinalBIC", "PositiveES99Reduction"),
    BivariateNegative99ESReduction =
      get_primary_metric("BivariateFinalBIC", "NegativeES99Reduction"),
    BivariateImprovementOverFixedHistorical =
      get_comparison_metric(
        "BivariateFinalBIC_vs_FixedHistorical",
        "RelativeMSEImprovement"
      ),
    BivariateImprovementOverRollingHistorical =
      get_comparison_metric(
        "BivariateFinalBIC_vs_RollingHistorical",
        "RelativeMSEImprovement"
      ),
    BivariateImprovementOverEWMA =
      get_comparison_metric(
        "BivariateFinalBIC_vs_EWMAHistorical",
        "RelativeMSEImprovement"
      ),
    PrimaryGASModels = length(gas_pairs),
    GASRelativeVarianceImprovement =
      gas_comparison$Overall$RelativeVarianceImprovement,
    GASRelativeMSEImprovement = gas_comparison$Overall$RelativeMSEImprovement,
    GASHedgeEffectivenessImprovement =
      gas_comparison$Overall$HedgeEffectivenessImprovement,
    GASImprovedVarianceModels = gas_comparison$Overall$ImprovedVarianceModels,
    GASImprovedMSEModels = gas_comparison$Overall$ImprovedMSEModels,
    GASPositive95ESImprovement = gas_comparison$Overall$PositiveES95Improvement,
    GASPositive99ESImprovement = gas_comparison$Overall$PositiveES99Improvement,
    GASNegative95ESImprovement = gas_comparison$Overall$NegativeES95Improvement,
    GASNegative99ESImprovement = gas_comparison$Overall$NegativeES99Improvement,
    SameFamilyGASModels = same_family_comparison$Overall$ComparedModels,
    SameFamilyGASVarianceImprovement =
      same_family_comparison$Overall$RelativeVarianceImprovement,
    SameFamilyGASMSEImprovement =
      same_family_comparison$Overall$RelativeMSEImprovement,
    SameFamilyGASPositive99ESImprovement =
      same_family_comparison$Overall$PositiveES99Improvement,
    GASVarianceImprovementExcludingRecovery =
      gas_excluded_comparison$Overall$RelativeVarianceImprovement,
    GASMSEImprovementExcludingRecovery =
      gas_excluded_comparison$Overall$RelativeMSEImprovement,
    BivariateMultivariateMSEImprovement =
      bivariate_multivariate_comparison$Overall$RelativeMSEImprovement,
    BivariateMeanHedgeRatio =
      get_primary_metric("BivariateFinalBIC", "MeanHedgeRatio"),
    BivariateMeanHedgeTurnover =
      get_primary_metric("BivariateFinalBIC", "MeanAbsoluteHedgeRatioChange"),
    EWMAMeanHedgeTurnover =
      get_primary_metric("EWMAHistorical", "MeanAbsoluteHedgeRatioChange"),
    HedgeInferenceComparisonSeries = nrow(hedge_inference_audit),
    HedgeInferenceDailyRecords = nrow(daily_hedge_inference),
    HedgeInferenceValidationFailures = sum(!hedge_inference_audit$AllDatesPresent),
    NumericallyRecoveredModelsRetained = length(recovered_ids),
    AdditionalMarginalEstimations = 0L,
    AdditionalCopulaEstimations = 0L,
    AdditionalPredictiveSimulations = 0L,
    HistoricalHedgeBenchmarksEstimated = TRUE,
    OriginalPrimarySpecificationsRetained = TRUE,
    CommonExposureComparisonsCompleted = TRUE,
    FrameworkNativeEvaluationsCompleted = TRUE,
    SourceCheckpointsChanged = FALSE,
    PrimarySpecificationsChanged = FALSE,
    DerivativePricesUsed = FALSE,
    ActualTradingCostsEstimated = FALSE,
    FormalComparativeInferencePerformed = FALSE,
    HedgingCompleted = TRUE,
    HedgeInferenceInputsCompleted = TRUE,
    HedgeInferenceInputsMD5 = inference_hash
  )

################################################################################
# 28.3 Weekly Results for the Text Review
################################################################################

  build_review <- function() {
    previous_options <- options(width = 210L, max.print = 10000L)
    on.exit(options(previous_options), add = TRUE)
    show_table <- function(title, x) {
      cat("\n", title, "\n\n", sep = "")
      print(as.data.frame(x), row.names = FALSE, digits = 7)
    }
    display <- rbindlist(
      list(primary_overall, weekly_overall),
      use.names = TRUE,
      fill = TRUE
    )
    capture.output({
      cat("SCRIPT 15 | REALIZED HEDGING | WEEKLY365\n")
      cat("1 January to 6 November 2026 | 310 delivery days | 45 refit blocks\n")
      cat("Each complete strategy covers 37,190 eligible pair-hour observations.\n")
      cat("Fixed BIC innovations define the common exposure for paired tests.\n")
      cat("Weekly means weekly marginal refits. State updates and forecasts are daily.\n")
      cat("Historical hedges use a two-day lag. Model inputs use the D-1 cutoff.\n")
      cat("HE and MSE reductions are percentages. HE gains are percentage points.\n")
      cat("A positive gain favours the first strategy named in a comparison.\n")
      cat("ES is the empirical upper tail of the hedged innovation or its negative.\n")
      cat("Turnover is mean absolute change in the hedge ratio on adjacent eligible days.\n")
      cat("No derivative prices, trading costs or statistical significance are inferred.\n")
      show_table("1. Weekly input audit", weekly_input_audit)
      show_table(
        "2. Common exposure across historical, fixed and weekly strategies",
        display[,
          .(Strategy, Observations, HEpct = 100 * VarianceHedgeEffectiveness,
            MSEreductionPct = 100 * MSEHedgeEffectiveness, HedgedMSE,
            HedgedSD, PositiveES95, NegativeES95, MeanHedgeRatio,
            Turnover = MeanAbsoluteHedgeRatioChange)
        ]
      )
      show_table(
        "3. Paired comparisons on identical observations",
        weekly_summary[,
          .(Comparison, ComparedModels, Observations,
            HEgainPP = 100 * HedgeEffectivenessImprovement,
            MSEgainPct = 100 * RelativeMSEImprovement,
            PositiveES95Improvement, NegativeES95Improvement,
            ImprovedVarianceModels, ImprovedMSEModels)
        ]
      )
      show_table(
        "4. Weekly versus fixed final BIC by local market",
        weekly_comparison_market[
          Comparison %in% paste0(weekly_final_names, "_vs_Fixed"),
          .(Pair, Comparison, Observations,
            HEgainPP = 100 * HedgeEffectivenessImprovement,
            MSEgainPct = 100 * RelativeMSEImprovement, MeanTurnoverImprovement)
        ]
      )
      show_table(
        "5. Native innovations for each framework, reported separately",
        route_overall[
          EvaluationBasis == "FrameworkNative" & Framework == "BIC" &
            Route == "FinalBIC",
          .(Scheme, Dimension, Observations, UnhedgedVariance, HedgedVariance,
            HEpct = 100 * VarianceHedgeEffectiveness, HedgedMSE)
        ]
      )
      show_table("6. Weekly BIC fallback sensitivity", fallback_results)
      show_table("7. Contribution of 39 GAS selections to overall MSE gain", gas_contribution)
      show_table("8. Independent market reconciliation with Script 12.40", market_reconstruction)
      cat("\nDaily inference inputs retain the original 148 series.\n")
      cat("The weekly panel contains 21 comparisons. Some overlap the original series.\n")
      cat("Use the comparison registry to avoid duplicate tests in Script 16.\n")
    })
  }

  review_lines <- build_review()


################################################################################
# 29. HEDGING CHECKPOINT
################################################################################

################################################################################
# 29.1 Hedging Results and Inference File References
################################################################################

  checkpoint <- list(
    WeeklySchedule = weekly_schedule,
    WeeklyInputAudit = weekly_input_audit,
    WeeklyGASSelectionAudit = gas_selection,
    WeeklyComparisonRegistry = weekly_registry,
    WeeklyDailyHedgeInference = weekly_daily,
    WeeklyInferenceAudit = weekly_inference_audit,
    WeeklyFallbackExposure = weekly_status,
    WeeklyHistoryAudit = weekly_history_audit,
    WeeklyActiveWindowAudit = active_check,
    WeeklyOverall = weekly_overall,
    WeeklyMarket = weekly_market,
    WeeklyPairHour = weekly_pair_hour,
    WeeklyComparisons = weekly_summary,
    WeeklyComparisonsByMarket = weekly_comparison_market,
    WeeklyComparisonsByPairHour = weekly_models,
    WeeklyFallbackResults = fallback_results,
    WeeklyRefitBlockResults = weekly_blocks,
    WeeklyGASContribution = gas_contribution,
    WeeklySameFamilyMap = family_map,
    MarketReconstruction = market_reconstruction,
    DependenceForecastingCheckpointMD5 = source_hashes[["DependenceForecasting"]],
    DirectSpreadForecastingCheckpointMD5 = source_hashes[["DirectSpreadForecasting"]],
    ReviewLines = review_lines,
    ReviewPath = review_path,
    Summary = summary15,
    SourceValidation = source_validation,
    SourceIntegrityAudit = source_integrity_audit,
    HedgeNumericalAudit = hedge_numerical_audit,
    CommonExposure = common_exposure,
    ExposureEquivalence = exposure_equivalence,
    HistoricalExposure = historical_exposure,
    HistoricalInnovationAudit = historical_innovation_audit,
    HistoricalHedges = historical_hedges,
    HistoricalTemporalAudit = historical_temporal_audit,
    HistoricalHedgeRecords = historical_records,
    PrimaryHedges = primary_hedges,
    PrimaryExposureAudit = primary_exposure_audit,
    PrimaryOverall = primary_overall,
    PrimaryMarket = primary_market,
    PrimaryPairHour = primary_pair_hour,
    PrimaryHour = primary_hour,
    AggregationSummary = aggregation_summary,
    PreliminaryReconstruction = preliminary_reconstruction,
    IndependenceAudit = independence_audit,
    RouteDefinitions = route_definitions,
    RouteOverall = route_overall,
    RouteMarket = route_market,
    RoutePairHour = route_pair_hour,
    RouteDaily = route_daily,
    RouteModelImplied = route_model_implied,
    EstimatorRecords = estimator_records,
    EstimatorOverall = estimator_overall,
    EstimatorMarket = estimator_market,
    EstimatorPairHour = estimator_pair_hour,
    HistoricalConstraintOverall = historical_constraint_overall,
    HistoricalComparisonOverall = historical_comparison_overall,
    HistoricalComparisonMarket = historical_comparison_market,
    HistoricalComparisonModels = historical_comparison_models,
    BivariateMultivariateComparison = bivariate_multivariate_comparison,
    GASComparison = gas_comparison,
    SameFamilyGASComparison = same_family_comparison,
    GASRecoverySensitivity = gas_recovery_sensitivity,
    GASExcludedComparison = gas_excluded_comparison,
    GASRecoveredComparison = gas_recovered_comparison,
    GASHistoricalOverall = gas_historical_overall,
    FrameworkComparisonOverall = framework_comparison_overall,
    FrameworkComparisonMarket = framework_comparison_market,
    FrameworkComparisonModels = framework_comparison_models,
    EstimatorComparisonOverall = estimator_comparison_overall,
    EstimatorComparisonModels = estimator_comparison_models,
    ImpliedRealizedComparison = implied_realized_comparison,
    HedgeTurnoverSummary = hedge_turnover_summary,
    RiskTurnoverFrontier = risk_turnover_frontier,
    HedgeRankingSummary = hedge_ranking_summary,
    MonthlyHedgeEvaluation = monthly_hedge_evaluation,
    MonteCarloHedgeSensitivity = mc_hedge_sensitivity,
    MonteCarloExclusionSummary = mc_exclusion_summary,
    MonteCarloSensitivityCandidates = monte_carlo_candidates,
    PrimaryDailyLosses = primary_daily_losses,
    DailyHedgeInference = daily_hedge_inference,
    HedgeInferenceAudit = hedge_inference_audit,
    HedgeLossMatrices = hedge_loss_matrices,
    ComparisonRegistry = pairwise_registry,
    CumulativeHedge = cumulative_hedge,
    ThesisHedgeTable = thesis_hedge_table,
    HedgeInferenceInputsPath = inference_path,
    HedgeInferenceInputsMD5 = inference_hash,
    Settings = settings,
    SourceMD5 = source_hashes,
    SourceLogMD5 = source_log_hashes,
    MarginalDiagnosticsCheckpointMD5 = source_hashes[["MarginalDiagnostics"]],
    MarginalForecastingCheckpointMD5 = source_hashes[["MarginalForecasting"]],
    PredictiveSimulationCheckpointMD5 = source_hashes[["PredictiveSimulation"]],
    ForecastEvaluationCheckpointMD5 = source_hashes[["ForecastEvaluation"]],
    RiskManagementCheckpointMD5 = source_hashes[["RiskManagement"]],
    NumericallyRecoveredForecastIDs = recovered_ids,
    ForecastDates = forecast_dates,
    EstimationDates = estimation_dates,
    Zones = zones,
    ReferenceZone = reference_zone,
    HedgingCompleted = TRUE,
    NumericalValidationCompleted = TRUE,
    TemporalValidationCompleted = TRUE,
    CommonExposureComparisonsCompleted = TRUE,
    HistoricalBenchmarksCompleted = TRUE,
    RealizedTailRiskEvaluationCompleted = TRUE,
    HedgeInferenceInputsCompleted = TRUE,
    OriginalPrimarySpecificationsRetained = TRUE,
    OriginalMarginalParametersRetained = TRUE,
    OriginalCopulaParametersRetained = TRUE,
    AdditionalMarginalEstimations = 0L,
    AdditionalCopulaEstimations = 0L,
    AdditionalPredictiveSimulations = 0L,
    SourceCheckpointsChanged = FALSE,
    PrimarySpecificationsChanged = FALSE,
    ActualDerivativeTradingEvaluated = FALSE,
    ActualTransactionCostsEstimated = FALSE,
    FormalComparativeInferencePerformed = FALSE,
    OutOfSampleUsed = TRUE
  )

  announce("Saving final hedging checkpoint.")
  pending_checkpoint <- tempfile(
    pattern = "HedgingValidated_",
    tmpdir = cpdir,
    fileext = ".rds"
  )
  on.exit(unlink(pending_checkpoint), add = TRUE)
  save_new(checkpoint, pending_checkpoint)
  checkpoint_hash <- md5(pending_checkpoint)

################################################################################
# 29.2 Release of Large Objects
################################################################################

  rm(
    checkpoint,
    hedge_source,
    primary_hedges,
    primary_copula_records,
    historical_full,
    estimator_records,
    primary_mc,
    hedge_bootstrap_inputs,
    gas_bootstrap_inputs,
    marginal_records
  )
  invisible(gc())

################################################################################
# 29.3 Checkpoint Verification
################################################################################

  checkpoint_check <- readRDS(pending_checkpoint)

  stopifnot(
    identical(checkpoint_check$Settings$Version, settings$Version),
    identical(checkpoint_check$WeeklySchedule, weekly_schedule),
    identical(checkpoint_check$ReviewLines, review_lines),
    nrow(checkpoint_check$WeeklyHistoryAudit) == 5400L,
    nrow(checkpoint_check$WeeklyOverall) == 10L,
    nrow(checkpoint_check$WeeklyPairHour) == 1200L,
    nrow(checkpoint_check$WeeklyComparisons) == 21L,
    nrow(checkpoint_check$WeeklyDailyHedgeInference) == 21L * n_test,
    all(checkpoint_check$WeeklyInferenceAudit$AllDatesPresent),
    isTRUE(checkpoint_check$HedgingCompleted),
    isTRUE(checkpoint_check$NumericalValidationCompleted),
    isTRUE(checkpoint_check$TemporalValidationCompleted),
    isTRUE(checkpoint_check$HedgeInferenceInputsCompleted),
    nrow(checkpoint_check$PrimaryOverall) == 15L,
    nrow(checkpoint_check$PrimaryPairHour) == 1800L,
    nrow(checkpoint_check$HedgeInferenceAudit) == 148L,
    identical(checkpoint_check$SourceMD5, source_hashes),
    identical(checkpoint_check$HedgeInferenceInputsMD5, md5(inference_path))
  )

  rm(checkpoint_check)
  invisible(gc())

  announce("Independent final hedging checkpoint validation: PASSED")

################################################################################
# 29.4 Runtime and File Checksums
################################################################################

  runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

  summary15$RuntimeSeconds <- runtime
  summary15$CheckpointSizeMB <- file.info(pending_checkpoint)$size / 1024^2
  summary15$HedgeInferenceInputsSizeMB <- file.info(inference_path)$size / 1024^2
  summary15$CheckpointMD5 <- checkpoint_hash

  stopifnot(
    identical(source_hashes, setNames(md5(source_paths), names(source_paths))),
    identical(source_log_hashes, setNames(md5(source_logs), names(source_logs)))
  )

  write_table(summary15, "57_FinalHedgingSummary")

################################################################################
# 29.5 Completion Record
################################################################################

  # Check the pending log against both saved files before publishing it.
  write.csv(summary15, pending_log, row.names = FALSE)
  completion_check <- read.csv(pending_log, colClasses = "character")
  stopifnot(
    !file.exists(checkpoint_path),
    !file.exists(completion),
    identical(completion_check$Completed, "TRUE"),
    identical(completion_check$CheckpointMD5, md5(pending_checkpoint)),
    identical(completion_check$HedgeInferenceInputsMD5, md5(inference_path))
  )
  writeLines(review_lines, review_path)
  stopifnot(
    identical(readLines(review_path, warn = FALSE), review_lines),
    file.rename(pending_checkpoint, checkpoint_path),
    verified_run(pending_log),
    file.rename(pending_log, completion)
  )

  announce("Weekly hedging and inference inputs verified and saved.")


################################################################################
# 30. RESULTS IN THE R CONSOLE
################################################################################

  cat("\n============================================================\n")
  cat("FINAL ECONOMIC HEDGING RESULTS\n")
  cat("============================================================\n")

################################################################################
# 30.1 Realised Hedging Effectiveness
################################################################################

  cat("\nOVERALL REALIZED HEDGE EFFECTIVENESS\n")

  print(
    thesis_hedge_table[,
      .(
        Model,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness,
        MeanMarketVarianceEffectiveness,
        MeanPairHourVarianceEffectiveness,
        PositiveVarianceEffectivenessModels,
        HedgedSD,
        MeanHedgeRatio
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 30.2 Realised Tail Risk after Hedging
################################################################################

  cat("\nREALIZED HEDGED VAR AND EXPECTED SHORTFALL\n")

  print(
    thesis_hedge_table[,
      .(
        Model,
        PositiveVaR95,
        PositiveES95,
        PositiveVaR99,
        PositiveES99,
        NegativeVaR95,
        NegativeES95,
        NegativeVaR99,
        NegativeES99
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 30.3 Copula and Historical Hedges
################################################################################

  cat("\nCOPULA VERSUS HISTORICAL HEDGING\n")

  print(
    historical_comparison_overall[,
      .(
        Comparison,
        RelativeVarianceImprovement,
        RelativeMSEImprovement,
        HedgeEffectivenessImprovement,
        PositiveES99Improvement,
        NegativeES99Improvement,
        ImprovedVarianceModels
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 30.4 GAS and Static Copulas
################################################################################

  cat("\nPRIMARY GAS VERSUS STATIC HEDGING\n")
  print(gas_comparison$Overall, digits = 7)

################################################################################
# 30.5 Comparisons within the Same Copula Family
################################################################################

  cat("\nSAME-FAMILY GAS VERSUS STATIC HEDGING\n")
  print(same_family_comparison$Overall, digits = 7)

################################################################################
# 30.6 Sensitivity to the Recovered GAS Forecasts
################################################################################

  cat("\nGAS NUMERICAL RECOVERY SENSITIVITY\n")

  print(
    gas_recovery_sensitivity[,
      .(
        Comparison,
        ComparedModels,
        RelativeVarianceImprovement,
        RelativeMSEImprovement,
        PositiveES99Improvement,
        NegativeES99Improvement
      )
    ],
    digits = 7
  )

################################################################################
# 30.7 Raw, Adjusted and Constrained Hedge Ratios
################################################################################

  cat("\nHEDGE RATIO ESTIMATOR SENSITIVITY\n")

  print(
    estimator_overall[,
      .(
        Strategy,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness,
        PositiveES99,
        NegativeES99,
        MeanAbsoluteHedgeRatioChange
      )
    ],
    digits = 7
  )

################################################################################
# 30.8 Sensitivity to the Marginal Forecasts
################################################################################

  cat("\nMARGINAL FRAMEWORK HEDGE SENSITIVITY\n")

  print(
    framework_comparison_overall[,
      .(
        Comparison,
        RelativeVarianceImprovement,
        RelativeMSEImprovement,
        PositiveES99Improvement,
        NegativeES99Improvement
      )
    ],
    digits = 7
  )

################################################################################
# 30.9 Hedge Turnover
################################################################################

  cat("\nHEDGE RATIO STABILITY AND TURNOVER\n")

  print(
    hedge_turnover_summary[,
      .(
        Strategy,
        MeanHedgeRatio,
        HedgeRatioSD,
        MeanAbsoluteHedgeRatioChange,
        NegativeHedgeFrequency,
        AboveTwoFrequency
      )
    ],
    digits = 7,
    nrows = 100L
  )

################################################################################
# 30.10 Final Summary and Validation
################################################################################

  cat("\n============================================================\n")
  cat("FINAL HEDGING SUMMARY\n")
  cat("============================================================\n")
  print(summary15, digits = 8, row.names = FALSE)

  cat("\nFINAL VALIDATION\n")
  cat("Original source checkpoints unchanged: TRUE\n")
  cat("Original primary specifications retained: TRUE\n")
  cat("Original marginal and copula parameters retained: TRUE\n")
  cat("Historical hedge benchmarks estimated: TRUE\n")
  cat("Historical target perturbation validation: PASSED\n")
  cat("Common realized exposure validation: PASSED\n")
  cat("Original preliminary hedge effectiveness reproduced: TRUE\n")
  cat("Additional marginal estimations: 0\n")
  cat("Additional copula estimations: 0\n")
  cat("Additional predictive simulations: 0\n")
  cat("Realized variance and MSE evaluation completed: TRUE\n")
  cat("Realized empirical VaR and ES evaluation completed: TRUE\n")
  cat("Historical hedge benchmark comparisons completed: TRUE\n")
  cat("Hedge inference inputs completed: TRUE\n")
  cat("Actual derivative trading evaluated: FALSE\n")
  cat("Formal comparative inference performed: FALSE\n")
  cat("\nRuntime seconds:", round(runtime, 2), "\n")
  cat("Runtime minutes:", round(runtime / 60, 2), "\n")
  cat("Final checkpoint size (MB):", round(summary15$CheckpointSizeMB, 2), "\n")
  cat(
    "Hedge inference inputs size (MB):",
    round(summary15$HedgeInferenceInputsSizeMB, 2),
    "\n"
  )
  cat("\nFinal checkpoint:", checkpoint_path, "\n")
  cat("Hedge inference inputs:", inference_path, "\n")
  cat("Completion record:", completion, "\n")

  cat("\n============================================================\n")

################################################################################
# 30.11 Weekly and Fixed Ratios on Common Innovations
################################################################################

  cat("\nWEEKLY VERSUS FIXED BIC ON COMMON INNOVATIONS\n\n")
  print(
    weekly_summary[
      Comparison %in% paste0(weekly_final_names, "_vs_Fixed"),
      .(Comparison, Observations, ComparedModels, ImprovedVarianceModels,
        HEgainPP = 100 * HedgeEffectivenessImprovement,
        MSEgainPct = 100 * RelativeMSEImprovement)
    ]
  )

  cat("\nScript 15 completed. Read the compact review before Script 16.\n")
  cat("Review file: ", review_path, "\n", sep = "")
  invisible(summary15)
}


################################################################################
# 31. RUN THE HEDGING ANALYSIS
################################################################################

################################################################################
# 31.1 Run the Evaluation
################################################################################

run_hedging_weekly()

################################################################################
# 31.2 Display the Weekly Hedging Review
################################################################################

# The evaluation restores the working directory before printing this file.
local({
  project_dir <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
  if (!dir.exists(project_dir) && dir.exists("06_Checkpoints")) {
    project_dir <- getwd()
  }

  review_path <- file.path(
    project_dir,
    "04_Results/15_Hedging_Weekly365/15_Weekly365_Review.txt"
  )
  cat(readLines(review_path), sep = "\n")
})
