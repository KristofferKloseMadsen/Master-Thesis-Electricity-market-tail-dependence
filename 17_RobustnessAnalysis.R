################################################################################
# 17 ROBUSTNESS ANALYSIS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Examine how the spread forecasts, tail risk estimates and statistical
# hedges depend on the marginal models, the evaluation sample and the
# precision of the bootstrap and Monte Carlo calculations.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Marginal models:
# Check fourth moments for all 144 hourly price models. Refit the models
# that fail the check using the estimation sample. For the out-of-sample
# comparison, retain the original forecasts and restrict the sample to
# pairs and hours where both fitted margins have finite fourth moments.
#
# Dependence:
# Compare the saved copula selections and check the sensitivity of the
# GAS results to parameter bounds, family choice and numerical limits.
# The label Adaptive denotes 365-day rolling marginal fits updated every
# seven days. Both Fixed and Adaptive forecasts are one day ahead.
#
# Hedging:
# Compare fixed and weekly hedge ratios on the same price innovations.
# Vary the historical information cutoff, the EWMA decay factor and the
# bounds on the German hedge ratio. Check sensitivity to the market pair,
# delivery period, refit failures and daylight saving time.
#
# Statistical inference and simulation:
# Repeat the seven-day block bootstrap with 49,999 draws. Compare 10,000
# and 50,000 simulations per forecast on 12 evenly spaced dates and on
# observations flagged by the original simulation checks.
#
# Interpretation:
# Recalibration applies to the marginal PITs. The simulation comparisons
# cover the selected dates and flagged observations. Checks motivated
# by the evaluation results are exploratory.
#
# Reproducibility:
# Run this file after Script 16 from the project folder or set
# THESIS_PROJECT_ROOT to its absolute path. The required packages are
# data.table, ggplot2, rugarch, VineCopula and parallel. The main run
# uses four workers by default. With the same settings and inputs,
# a repeat run can reuse completed refits and simulations.
#
# Run order:
# Sections 1-27 produce the main checkpoint (V1), print the review
# and list series for which none of the three solvers gave a valid fit.
# Section 28 retries failed V1 tasks and saves the revised checkpoint
# (V2). This step expects at least one failed V1 task. Script 18 checks
# both checkpoints.
# Section 29 reads the weekly GAS comparisons from Script 16 and records
# the V2 checksum. The console and saved results use the label 17.15.
#
# Inputs:
# 02_ProcessedData/electricity_data.rds
# Checkpoints and completion records from Scripts 03-07 and 09-16.
# Supplementary simulations from Script 12 and the sensitivity tables
# from Sections 16.27 and 16.28 of Script 16.
#
# Outputs:
# 04_Results/17_RobustnessAnalysis_Weekly365/
# 04_Results/17_RobustnessAnalysis_Weekly365_v2/
# 04_Results/17_RobustnessAnalysis_Weekly365_v2/17_15_Dependence/
# 06_Checkpoints/17_RobustnessAnalysis_Weekly365/
# 06_Checkpoints/17_RobustnessAnalysis_Weekly365_v2/
# 07_Logs/17_RobustnessAnalysis_Weekly365_Completed.csv
# 07_Logs/17_RobustnessAnalysis_Weekly365_v2_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# The console refers to these project settings as Section 17.1.
run_robustness_weekly <- function(
    PROJECT_DIR = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd()),
    workers = 4L
) {
  if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints")) &&
      dir.exists("06_Checkpoints")) {
    PROJECT_DIR <- getwd()
  }

  if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints"))) {
    stop("Check PROJECT_DIR in Section 17.1.")
  }

  previous_directory <- setwd(PROJECT_DIR)
  on.exit(setwd(previous_directory), add = TRUE)
  script_started <- Sys.time()

  cat("\nSCRIPT 17 | ROBUSTNESS ANALYSIS | WEEKLY365\n")
  cat("Project folder: ", getwd(), "\n", sep = "")

################################################################################
# 1.2 Packages and Threads
################################################################################

  packages <- c("data.table", "ggplot2", "rugarch", "VineCopula", "parallel")
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing_packages)) {
    stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
  }

  library(data.table)
  library(ggplot2)
  library(rugarch)
  library(VineCopula)
  library(parallel)

  previous_threads <- data.table::getDTthreads()
  data.table::setDTthreads(2L)
  on.exit(data.table::setDTthreads(previous_threads), add = TRUE)

################################################################################
# 1.3 Random Number Settings
################################################################################

  previous_rng <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  }

  on.exit({
    do.call(RNGkind, as.list(previous_rng))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

################################################################################
# 1.4 Parallel Workers and Graphics
################################################################################

  stopifnot(
    length(workers) == 1L,
    is.finite(workers),
    workers >= 1L,
    workers == as.integer(workers)
  )

  if (.Platform$OS.type == "unix" && isTRUE(capabilities("cairo"))) {
    old_bitmap <- options(bitmapType = "cairo")
    on.exit(options(old_bitmap), add = TRUE)
  }

  old_threads <- Sys.getenv(
    c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"),
    unset = NA_character_
  )

  on.exit({
    Sys.unsetenv(names(old_threads)[is.na(old_threads)])
    if (any(!is.na(old_threads))) {
      do.call(Sys.setenv, as.list(old_threads[!is.na(old_threads)]))
    }
  }, add = TRUE)
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

################################################################################
# 1.5 Robustness Settings
################################################################################

  settings <- list(
    Version = "17_RobustnessAnalysis_Weekly365_V1",
    PrecisionConvention = "Script12",
    RefitDays = 7L,
    WindowDays = 365L,
    ForecastHorizon = 1L,
    RefitFrequency = "Weekly",
    EstimationWindow = "Rolling",
    Seed = 2027L,
    Workers = as.integer(workers),
    OriginalSimulationDraws = 10000L,
    HighPrecisionDraws = 50000L,
    IndependentSimulationBatches = 2L,
    RegularSimulationDates = 12L,
    BootstrapReplications = 49999L,
    BootstrapBlockLength = 7L,
    BootstrapBatchSize = 1000L,
    SignificanceLevel = 0.05,
    ConfidenceLevel = 0.95,
    FourthMomentTolerance = 1e-6,
    RootTolerance = 1e-6,
    NumericalTolerance = 1e-8,
    AbsoluteTolerance = 1e-5,
    RelativeTolerance = 1e-6,
    RestrictedMomentUpperBound = 0.98,
    MinimumHistoricalObservations = 250L,
    RollingWindowDays = 730L,
    HistoricalInformationLags = c(1L, 2L),
    EWMALambdas = c(0.90, 0.94, 0.97, 0.99),
    HedgeLowerBound = 0,
    HedgeUpperBound = 2,
    TailProbabilities = c(0.05, 0.01),
    PITEpsilon = 1e-12,
    RecoveryPairID = "BE_DE_PH17",
    PrimaryFramework = "BIC",
    PrimaryScheme = "Fixed",
    PrimaryRoute = "FinalBIC"
  )

  # Use the same random streams even when another script ran first.
  set.seed(settings$Seed, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")

################################################################################
# 1.6 Bidding Zones and Sample Dates
################################################################################

  zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
  reference_zone <- "DE"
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
# 1.7 Weekly Refit Schedule
################################################################################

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
  stopifnot(
    nrow(weekly_schedule) == 45L,
    all(weekly_schedule$ForecastObservations == c(rep(7L, 44L), 2L))
  )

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

  # A failed weekly refit retains the last admissible coefficients. If the
  # first refit fails, the original 2024-2025 fit remains in use.
  check_active_window <- function(a) {
    a <- as.data.frame(a)
    stopifnot(
      all(c(
        "Date", "Week", "EstimationStart", "EstimationEnd",
        "WeeklyRefitSuccessful", "AdaptiveFallback", "ParameterAgeDays"
      ) %in% names(a)),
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
# 1.8 Output Folders and Files
################################################################################

  out <- "04_Results/17_RobustnessAnalysis_Weekly365"
  tab <- file.path(out, "Tables")
  fig <- file.path(out, "Figures")
  cpdir <- "06_Checkpoints/17_RobustnessAnalysis_Weekly365"
  cache_root <- file.path(cpdir, "ComputationCache")
  checkpoint_path <- file.path(cpdir, "RobustnessAnalysisCheckpoint.rds")
  completion <- "07_Logs/17_RobustnessAnalysis_Weekly365_Completed.csv"
  review_path <- file.path(out, "17_Weekly365_Review.txt")
  pending_path <- paste0(checkpoint_path, ".pending")
  pending_log <- paste0(completion, ".pending")

  for (d in c(out, tab, fig, cpdir, cache_root, dirname(completion))) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    stopifnot(dir.exists(d))
  }


################################################################################
# 2. HELPER FUNCTIONS
################################################################################

################################################################################
# 2.1 Checksums and File Management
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
# 2.2 Parallel Processing
################################################################################

  export_workers <- function(cl, varlist, envir) {
    env <- new.env(parent = emptyenv())
    for (key in varlist) {
      value <- get(key, envir = envir, inherits = FALSE)
      if (is.function(value)) environment(value) <- .GlobalEnv
      assign(key, value, envir = env)
    }
    parallel::clusterExport(cl, varlist, envir = env)
  }

  start_workers <- function() {
    cl <- parallel::makeCluster(settings$Workers)
    tryCatch({
      parallel::clusterCall(cl, base::setwd, getwd())
      cl
    }, error = function(e) {
      parallel::stopCluster(cl)
      stop(e)
    })
  }

################################################################################
# 2.3 Summary Statistics and Bounds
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

  normalize_ph <- function(x) {
    as.integer(sub("^PH", "", as.character(x)))
  }

  clip_pit <- function(u) {
    pmin(1 - settings$PITEpsilon, pmax(settings$PITEpsilon, u))
  }

  constrain_hedge <- function(h) {
    pmax(settings$HedgeLowerBound, pmin(settings$HedgeUpperBound, h))
  }

################################################################################
# 2.4 Holm Adjustments and Numerical Checks
################################################################################

  adjust_holm <- function(p) {
    result <- rep(NA_real_, length(p))
    valid <- is.finite(p)
    if (any(valid)) {
      result[valid] <- p.adjust(p[valid], method = "holm", n = length(p))
    }
    result
  }

  require_fields <- function(object, fields, label) {
    missing <- setdiff(fields, names(object))
    if (length(missing)) {
      stop(label, " is missing fields: ", paste(missing, collapse = ", "))
    }
    invisible(TRUE)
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
      stop(label, " failed. Maximum error: ", max(abs(x - y)))
    }
    invisible(TRUE)
  }

################################################################################
# 2.5 Empirical VaR and Expected Shortfall
################################################################################

  empirical_es <- function(x, p) {
    stopifnot(
      length(x) > 0L,
      all(is.finite(x)),
      p > 0,
      p < 1
    )
    x <- sort(x, decreasing = TRUE)
    mass <- length(x) * p
    full <- floor(mass)
    fraction <- mass - full
    total <- if (full > 0L) {
      sum(x[seq_len(full)])
    } else {
      0
    }
    if (fraction > 0) {
      total <- total + fraction * x[full + 1L]
    }
    total / mass
  }

  empirical_var <- function(x, p) {
    unname(quantile(x, probs = 1 - p, type = 1))
  }

  quantile_loss <- function(y, q, alpha) {
    (alpha - as.numeric(y < q)) * (y - q)
  }

################################################################################
# 2.6 Simulated Scores and Quantiles
################################################################################

  crps_sorted <- function(x_sorted, y) {
    n <- length(x_sorted)
    stopifnot(
      n > 0L,
      all(is.finite(x_sorted)),
      is.finite(y)
    )
    pairwise_term <- sum((2 * seq_len(n) - n - 1) * x_sorted) / as.numeric(n)^2
    score <- mean(abs(x_sorted - y)) - pairwise_term
    stopifnot(is.finite(score), score >= -1e-7)
    max(0, score)
  }

  quantile_sorted <- function(x_sorted, probabilities) {
    n <- length(x_sorted)
    index <- pmax(1L, pmin(n, ceiling(probabilities * n - 1e-10)))
    x_sorted[index]
  }

  es_sorted <- function(x_sorted, q, upper = TRUE) {
    n <- length(x_sorted)
    stopifnot(q > 0, q < 0.5)
    k <- q * n
    whole <- floor(k + 1e-10)
    fractional <- max(0, k - whole)
    if (upper) {
      total <- if (whole > 0L) {
        sum(tail(x_sorted, whole))
      } else {
        0
      }
      if (fractional > 0) {
        total <- total + fractional * x_sorted[n - whole]
      }
    } else {
      total <- if (whole > 0L) {
        sum(head(x_sorted, whole))
      } else {
        0
      }
      if (fractional > 0) {
        total <- total + fractional * x_sorted[whole + 1L]
      }
    }
    total / k
  }


################################################################################
# 3. SOURCE FILES AND CHECKPOINTS
################################################################################

################################################################################
# 3.1 Saved Inputs
################################################################################

  source_paths <- c(
    Data = "02_ProcessedData/electricity_data.rds",
    MarginalDiagnostics =
      "06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds",
    DirectSpread = "06_Checkpoints/04_DirectSpreadModels/DirectSpreadCheckpoint.rds",
    StaticDependence =
      "06_Checkpoints/05_StaticBivariateCopulas/StaticBivariateCopulaCheckpoint.rds",
    DynamicDependence =
      "06_Checkpoints/06_DynamicBivariateCopulas/DynamicBivariateCopulaCheckpoint.rds",
    MultivariateDependence =
      "06_Checkpoints/07_StaticMultivariateCopulas/StaticMultivariateCopulaCheckpoint.rds",
    MarginalForecasting =
      "06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds",
    DependenceForecasting =
      "06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingCheckpoint.rds",
    DirectForecasting =
      "06_Checkpoints/11_DirectSpreadForecasting_Weekly365/DirectSpreadForecastingCheckpoint.rds",
    PredictiveSimulation =
      "06_Checkpoints/12_PredictiveSimulation_Weekly365/PredictiveSimulationCheckpoint.rds",
    SupplementarySimulation =
      paste0(
        "04_Results/12_PredictiveSimulation_Weekly365/Supplementary/",
        "SupplementaryPredictiveSimulationResults.rds"
      ),
    ForecastEvaluation =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastEvaluationCheckpoint.rds",
    ForecastInference =
      "06_Checkpoints/13_ForecastEvaluation_Weekly365/ForecastInferenceInputs.rds",
    RiskManagement =
      "06_Checkpoints/14_RiskManagement_Weekly365_v2/RiskManagementCheckpoint.rds",
    RiskInference =
      "06_Checkpoints/14_RiskManagement_Weekly365_v2/RiskInferenceInputs.rds",
    Hedging = "06_Checkpoints/15_Hedging_Weekly365/HedgingCheckpoint.rds",
    HedgeInference = "06_Checkpoints/15_Hedging_Weekly365/HedgingInferenceInputs.rds",
    StatisticalInference =
      "06_Checkpoints/16_StatisticalInference_Weekly365_v2/StatisticalInferenceCheckpoint.rds"
  )

  if (!all(file.exists(source_paths))) {
    stop("Missing Script 17 inputs. Check the project folder and completed scripts.\n",
         paste(source_paths[!file.exists(source_paths)], collapse = "\n"))
  }
  source_hashes <- setNames(md5(source_paths), names(source_paths))

################################################################################
# 3.2 Completion Records
################################################################################

  source_logs <- c(
    MarginalDiagnostics = "07_Logs/03_MarginalDiagnostics_Completed.csv",
    DirectSpread = "07_Logs/04_DirectSpreadModels_Completed.csv",
    StaticDependence = "07_Logs/05_StaticBivariateCopulas_Completed.csv",
    DynamicDependence = "07_Logs/06_DynamicBivariateCopulas_Completed.csv",
    MultivariateDependence = "07_Logs/07_StaticMultivariateCopulas_Completed.csv",
    MarginalForecasting = "07_Logs/09_MarginalForecasting_Weekly365_Completed.csv",
    DependenceForecasting =
      "07_Logs/10_DependenceForecasting_Weekly365_Completed.csv",
    DirectForecasting = "07_Logs/11_DirectSpreadForecasting_Weekly365_Completed.csv",
    PredictiveSimulation = "07_Logs/12_PredictiveSimulation_Weekly365_Completed.csv",
    SupplementarySimulation =
      "07_Logs/12_PredictiveSimulation_Weekly365_Supplementary_Completed.csv",
    ForecastEvaluation = "07_Logs/13_ForecastEvaluation_Weekly365_Completed.csv",
    RiskManagement = "07_Logs/14_RiskManagement_Weekly365_v2_Completed.csv",
    Hedging = "07_Logs/15_Hedging_Weekly365_Completed.csv",
    StatisticalInference =
      "07_Logs/16_StatisticalInference_Weekly365_v2_Completed.csv"
  )

  if (!all(file.exists(source_logs))) {
    stop("Missing Script 17 inputs. Check the project folder and completed scripts.\n",
         paste(source_logs[!file.exists(source_logs)], collapse = "\n"))
  }
  source_log_hashes <- setNames(md5(source_logs), names(source_logs))
  source_validation_list <- list()

################################################################################
# 3.3 Source File Checks
################################################################################

  for (nm in names(source_logs)) {
    record <- fread(source_logs[[nm]])
    stopifnot(nrow(record) == 1L, isTRUE(as.logical(record$Completed)))
    fields <- if (nm == "SupplementarySimulation") {
      intersect("SupplementaryResultsMD5", names(record))
    } else {
      intersect(
        c("CheckpointMD5", "FinalCheckpointMD5", "CheckpointHash"),
        names(record)
      )
    }
    for (field in fields) {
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
      HistoricalChecksumVerified = length(fields) > 0L
    )
  }

  source_validation <- rbindlist(source_validation_list)

  extra_registry <- data.table(
    Source = c("ForecastInference", "RiskInference", "HedgeInference"),
    Log = c("ForecastEvaluation", "RiskManagement", "Hedging"),
    Field = c(
      "InferenceInputsMD5",
      "RiskInferenceInputsMD5",
      "HedgeInferenceInputsMD5"
    )
  )

  for (i in seq_len(nrow(extra_registry))) {
    a <- extra_registry[i]
    record <- fread(source_logs[[a$Log]])
    stopifnot(identical(as.character(record[[a$Field]]), source_hashes[[a$Source]]))
  }

  source_validation <- rbindlist(list(
    source_validation,
    data.table(Source = extra_registry$Source,
               MD5 = unname(source_hashes[extra_registry$Source]),
               CompletionVerified = TRUE, HistoricalChecksumVerified = TRUE),
    data.table(Source = "Data", MD5 = source_hashes[["Data"]],
               CompletionVerified = NA, HistoricalChecksumVerified = NA)
  ))
  stopifnot(setequal(source_validation$Source, names(source_paths)))

  announce("Original source checkpoints validated.")

################################################################################
# 3.4 Existing Robustness Results
################################################################################

  # A completed run can be reused only after checking the saved inputs,
  # weekly schedule and numerical checks.
  publish_results <- function(summary17, review_lines) {
    stopifnot(!file.exists(completion),
              identical(summary17$CheckpointMD5, md5(checkpoint_path)))
    writeLines(review_lines, review_path, useBytes = TRUE)
    write_table(summary17, "42_FinalRobustnessAnalysisSummary")
    write.csv(summary17, pending_log, row.names = FALSE)
    verified <- read.csv(pending_log, stringsAsFactors = FALSE)
    stopifnot(
      nrow(verified) == 1L,
      isTRUE(verified$Completed),
      identical(verified$CheckpointMD5, md5(checkpoint_path)),
      file.rename(pending_log, completion)
    )
    cat("\nReview saved in ", review_path, "\n", sep = "")
  }

  if (file.exists(completion) && !file.exists(checkpoint_path)) {
    stop("The completion log exists but the Script 17 checkpoint is missing.")
  }

  if (file.exists(checkpoint_path)) {
    saved <- readRDS(checkpoint_path)
    stopifnot(
      isTRUE(saved$RobustnessAnalysisCompleted),
      isTRUE(saved$NumericalValidationCompleted),
      identical(saved$Settings$Version, settings$Version),
      identical(saved$SourceMD5, source_hashes),
      identical(saved$SourceLogMD5, source_log_hashes),
      identical(saved$WeeklySchedule, weekly_schedule),
      nrow(saved$HighReplicationBootstrap) == saved$Summary$RegisteredSeries,
      nrow(saved$JointCalibrationReproduction) == 144L,
      nrow(saved$HighReplicationJointCalibration) == 48L,
      length(saved$ReviewLines) > 0L
    )
    hash <- md5(checkpoint_path)
    if (file.exists(completion)) {
      record <- fread(completion)
      stopifnot(nrow(record) == 1L, isTRUE(record$Completed),
                identical(record$CheckpointMD5, hash))
      if (!file.exists(review_path)) writeLines(saved$ReviewLines, review_path)
    } else {
      record <- saved$Summary
      record$CheckpointMD5 <- hash
      record$CheckpointSizeMB <- file.info(checkpoint_path)$size / 1024^2
      record$RuntimeSeconds <- saved$ElapsedBeforeSave
      record$RuntimeHours <- record$RuntimeSeconds / 3600
      publish_results(record, saved$ReviewLines)
    }
    cat("\nPreviously completed Script 17 verified.\n",
        paste(saved$ReviewLines, collapse = "\n"), "\n", sep = "")
    return(invisible(record))
  }

  if (file.exists(pending_path)) {
    stopifnot(file.rename(pending_path, tempfile("Interrupted17_", tmpdir = cpdir)))
  }

################################################################################
# 3.5 Settings and Input Checksums for Cached Results
################################################################################

  # Keep cached refits and simulations separate when inputs, settings or
  # software versions change.
  manifest <- list(
    Settings = settings,
    SourceMD5 = source_hashes,
    SourceLogMD5 = source_log_hashes,
    RVersion = R.version.string,
    PackageVersions = sapply(
      c("rugarch", "VineCopula", "data.table"),
      function(p) {
        as.character(packageVersion(p))
      }
    )
  )

  write_table(source_validation, "01_SourceCheckpointValidation")
  manifest_tmp <- tempfile()
  saveRDS(manifest, manifest_tmp, compress = FALSE)
  manifest_hash <- md5(manifest_tmp)
  unlink(manifest_tmp)
  run_dir <- file.path(cache_root, manifest_hash)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  manifest_path <- file.path(run_dir, "Manifest.rds")

  if (!file.exists(manifest_path)) {
    save_new(manifest, manifest_path)
  } else {
    stopifnot(identical(readRDS(manifest_path), manifest))
  }

  moment_cache <- file.path(run_dir, "FourthMomentRefits")
  simulation_cache <- file.path(run_dir, "SimulationBatches")
  bootstrap_cache <- file.path(run_dir, "HighReplicationBootstrap.rds")
  dir.create(moment_cache, recursive = TRUE, showWarnings = FALSE)
  dir.create(simulation_cache, recursive = TRUE, showWarnings = FALSE)

  announce(paste("Robustness computation manifest:", manifest_hash))


################################################################################
# 4. SAVED MODEL AND FORECAST RESULTS
################################################################################

################################################################################
# 4.1 Statistical Tests from Script 16
################################################################################

  inference <- readRDS(source_paths[["StatisticalInference"]])
  stopifnot(
    isTRUE(inference$StatisticalInferenceCompleted),
    isTRUE(inference$NumericalValidationCompleted),
    isTRUE(inference$MultipleTestingAdjustmentCompleted),
    isTRUE(inference$OriginalPrimarySpecificationsRetained)
  )
  original_inference <- copy(as.data.table(inference$PrimaryInference))
  original_headline <- copy(as.data.table(inference$HeadlineResults))
  daily_loss_differentials <- copy(as.data.table(inference$DailyLossDifferentials))
  series_metadata <- copy(as.data.table(inference$SeriesMetadata))
  original_mcs <- copy(as.data.table(inference$MCSSummary))
  original_inference_sensitivity <- copy(
    as.data.table(inference$InferenceSensitivity)
  )
  original_influence <- copy(as.data.table(inference$InfluenceDiagnostics))
  original_joint_calibration <- copy(as.data.table(inference$JointCalibrationResults))
  validate_calendar(inference, "Script 16 V2")

  check_parent_hashes <- function(hashes, label) {
    canonical <- names(hashes)
    canonical[canonical == "DirectSpreadForecasting"] <- "DirectForecasting"
    canonical[canonical == "ForecastInferenceInputs"] <- "ForecastInference"
    canonical[canonical == "RiskInferenceInputs"] <- "RiskInference"
    if (!length(hashes) || anyNA(match(canonical, names(source_hashes))) ||
        !identical(unname(hashes), unname(source_hashes[canonical]))) {
      stop("The input files differ from those used by ", label, ".")
    }
  }

  check_parent_hashes(inference$SourceMD5, "Script 16 V2")
  n_registered <- nrow(series_metadata)
  weekly_input_audit <- as.data.table(inference$WeeklyInputAudit)
  weekly_selection <- as.data.table(inference$WeeklyGASSelectionAudit)
  weekly_highlights <- as.data.table(inference$WeeklyHighlights)
  risk_refits <- as.data.table(inference$WeeklyRiskRefits)
  risk_links <- as.data.table(inference$WeeklyRiskLinks)
  original_cross <- as.data.table(inference$CrossedExposureResults)
  original_counts <- inference$BootstrapCounts
  original_pooled <- as.data.table(inference$PooledHedgeTests)
  original_gas_tail <- as.data.table(inference$WeeklyGASTailTests)

  stopifnot(
    identical(inference$Settings$Version, "16_StatisticalInference_Weekly365_V2"),
    identical(inference$SourceLogMD5, source_log_hashes[names(inference$SourceLogMD5)]),
    identical(as.Date(inference$ForecastDates), forecast_dates),
    length(inference$SourceMD5) == 6L,
    length(inference$SourceLogMD5) == 3L,
    isTRUE(inference$JointCalibrationInferenceCompleted),
    isTRUE(n_registered == inference$Summary$MetricLevelInferenceSeries),
    n_registered > 0L, nrow(original_inference) == n_registered,
    !anyNA(series_metadata$SeriesID), !anyDuplicated(series_metadata$SeriesID),
    !anyDuplicated(original_inference$SeriesID),
    setequal(series_metadata$SeriesID, original_inference$SeriesID),
    setequal(series_metadata$SeriesID, daily_loss_differentials$SeriesID),
    nrow(daily_loss_differentials) == n_registered * n_test,
    all(original_inference$BlockLength == settings$BootstrapBlockLength),
    nrow(original_headline) == 12L, nrow(original_cross) == 14L,
    nrow(weekly_selection) == 39L, !anyDuplicated(weekly_selection$PairID),
    all(weekly_selection$FixedFamily == weekly_selection$WeeklyFamily),
    all(weekly_selection$FixedModel == weekly_selection$WeeklyModel),
    nrow(original_joint_calibration) == 144L, nrow(risk_refits) == 36L,
    nrow(weekly_input_audit) == 2L, all(weekly_input_audit$Valid),
    all(weekly_input_audit$ScheduledRefits == c(12960L, 10800L)),
    setequal(names(original_counts), c("7", "14", "28"))
  )

  write_table(weekly_schedule, "01a_WeeklySchedule")
  write_table(weekly_input_audit, "01b_WeeklyInputAudit")

  cat("\nScript 16 V2 registered", n_registered, "daily loss series.\n")

  rm(inference)
  invisible(gc())

################################################################################
# 4.2 Hedge Ratios and Realised Innovations
################################################################################

  hedging <- readRDS(source_paths[["Hedging"]])
  stopifnot(isTRUE(hedging$HedgingCompleted))
  historical_exposure <- copy(as.data.table(hedging$HistoricalExposure))
  common_exposure <- copy(as.data.table(hedging$CommonExposure))
  original_hedges <- copy(as.data.table(hedging$PrimaryHedges))
  original_hedge_overall <- copy(as.data.table(hedging$PrimaryOverall))
  original_hedge_constraints <- copy(as.data.table(hedging$EstimatorOverall))
  original_gas_hedging <- copy(as.data.table(hedging$GASComparison$Overall))
  original_gas_recovery <- copy(as.data.table(hedging$GASRecoverySensitivity))
  original_route_hedging <- copy(as.data.table(hedging$RouteOverall))
  mc_candidates <- copy(as.data.table(hedging$MonteCarloSensitivityCandidates))
  validate_calendar(hedging, "Script 15")
  check_parent_hashes(hedging$SourceMD5, "Script 15")
  weekly_exposure <- copy(as.data.table(hedging$ExposureEquivalence))[
    Framework == "BIC" & Scheme == "Adaptive" & Eligible == TRUE,
    .(PairID, Date = as.Date(Date), InnovationA, InnovationDE)
  ]
  stopifnot(
    nrow(weekly_exposure) == 37190L,
    !anyDuplicated(weekly_exposure, by = c("PairID", "Date"))
  )

  rm(hedging)
  invisible(gc())
  historical_exposure[, Date := as.Date(Date)]
  common_exposure[, Date := as.Date(Date)]
  original_hedges[, Date := as.Date(Date)]
  stopifnot(
    nrow(common_exposure) == 37200L,
    nrow(original_hedges) == 558000L,
    uniqueN(original_hedges$Strategy) == 15L
  )

################################################################################
# 4.3 Marginal Price Models
################################################################################

  diagnostics <- readRDS(source_paths[["MarginalDiagnostics"]])
  stopifnot(isTRUE(diagnostics$PITDiagnosticsCompleted))
  original_fits <- diagnostics$SelectedFits
  selected_models <- as.data.table(diagnostics$SelectedModels)
  historical_pit <- copy(as.data.table(diagnostics$MarginalPIT))
  weekly_comparison <- diagnostics$WeeklyComparison
  weekly_diagnostics <- diagnostics$WeeklyDiagnostics
  stopifnot(
    length(original_fits) == 144L,
    nrow(selected_models) == 144L,
    nrow(historical_pit) == 105264L,
    !is.null(names(original_fits))
  )

  rm(diagnostics)
  invisible(gc())

################################################################################
# 4.4 Marginal Price Forecasts
################################################################################

  marginal_forecasting <- readRDS(source_paths[["MarginalForecasting"]])
  stopifnot(isTRUE(marginal_forecasting$ForecastingCompleted))
  marginal_records <- copy(as.data.table(marginal_forecasting$Forecasts))

  require_fields(
    marginal_records,
    c(
      "Framework",
      "Scheme",
      "SeriesID",
      "Zone",
      "PH",
      "Date",
      "Distribution",
      "Shape",
      "Skew",
      "ConditionalMean",
      "ConditionalSigma",
      "ConditionalVariance",
      "Innovation",
      "PIT",
      "RealizedPrice",
      "BacktestEligible"
    ),
    "Marginal forecast records"
  )

  marginal_records[, Date := as.Date(Date)]
  marginal_records[, PH := normalize_ph(PH)]
  stopifnot(
    nrow(marginal_records) == 178560L,
    all(marginal_records$ConditionalSigma > 0)
  )
  validate_calendar(marginal_forecasting, "Script 09")
  setorder(marginal_records, ForecastID, Date)
  stopifnot(
    isTRUE(marginal_forecasting$TemporalAuditCompleted),
    identical(marginal_forecasting$SourceMD5[["Data"]], source_hashes[["Data"]]),
    identical(marginal_forecasting$MarginalDiagnosticsCheckpointMD5,
              source_hashes[["MarginalDiagnostics"]]),
    !anyDuplicated(marginal_records, by = c("ForecastID", "Date")),
    all(as.Date(marginal_records$ForecastOrigin) == marginal_records$Date - 1L),
    all(as.Date(marginal_records$StateInformationEnd) == marginal_records$Date - 1L)
  )
  refit_audit <- marginal_records[
    Scheme == "Adaptive",
    .(
      Valid = check_active_window(.SD),
      FallbackDays = sum(AdaptiveFallback),
      FallbackBlocks = sum(AdaptiveFallback[!duplicated(block_id)]),
      MaximumAgeDays = max(ParameterAgeDays)
    ),
    by = .(ForecastID, Framework, Zone, PH)
  ]
  stopifnot(
    nrow(refit_audit) == 288L, all(refit_audit$Valid),
    sum(refit_audit$FallbackDays) == weekly_input_audit$FallbackForecasts[1L],
    sum(refit_audit$FallbackBlocks) == weekly_input_audit$FallbackBlocks[1L],
    max(refit_audit$MaximumAgeDays) == weekly_input_audit$MaximumAgeDays[1L]
  )
  write_table(refit_audit, "01c_WeeklyMarginalRefitHistory")

  rm(marginal_forecasting)
  invisible(gc())

################################################################################
# 4.5 Spread Forecast Evaluation
################################################################################

  forecast_evaluation <- readRDS(source_paths[["ForecastEvaluation"]])
  benchmark_forecasts <- copy(as.data.table(forecast_evaluation$BenchmarkForecasts))
  benchmark_forecasts[, Date := as.Date(Date)]
  stopifnot(
    nrow(benchmark_forecasts) == 297600L,
    uniqueN(benchmark_forecasts$Benchmark) == 8L
  )
  validate_calendar(forecast_evaluation, "Script 13")

  rm(forecast_evaluation)
  invisible(gc())

  announce("Original forecasting, inference and hedge results recovered.")


################################################################################
# 5. FOURTH-MOMENT CONDITIONS
################################################################################

################################################################################
# 5.1 Standardised Innovations
################################################################################

  # A Student-t innovation has a finite fourth moment only above four
  # degrees of freedom. Centre and rescale the skewed distribution first.
  innovation_fourth_moment <- function(
      distribution,
      shape = NA_real_,
      skew = NA_real_
  ) {
    if (distribution == "norm") {
      return(3)
    }
    if (!distribution %in% c("std", "sstd")) {
      stop("Unsupported marginal distribution: ", distribution)
    }
    stopifnot(is.finite(shape), shape > 2)
    if (shape <= 4) {
      return(Inf)
    }
    if (distribution == "std") {
      return(3 * (shape - 2) / (shape - 4))
    }
    stopifnot(is.finite(skew), skew > 0)
    k <- 1:4
    absolute_moments <- exp(
      k / 2 * log(shape - 2) +
        lgamma((k + 1) / 2) +
        lgamma((shape - k) / 2) - lgamma(shape / 2) - log(pi) / 2
    )
    raw_moments <-
      absolute_moments * (skew^(k + 1) + (-1)^k * skew^(-k - 1)) / (skew + 1 / skew)
    variance <- raw_moments[2L] - raw_moments[1L]^2
    stopifnot(is.finite(variance), variance > 0)
    fourth <-
      (
        raw_moments[4L] -
          4 *
          raw_moments[1L] *
          raw_moments[3L] +
          6 * raw_moments[1L]^2 * raw_moments[2L] - 3 * raw_moments[1L]^4
      ) /
      variance^2
    stopifnot(is.finite(fourth), fourth >= 1)
    fourth
  }

################################################################################
# 5.2 GARCH Variance Dynamics
################################################################################

  # The GARCH fourth-moment check uses the spectral radius of the expected
  # Kronecker product of the state matrix with itself.
  fourth_spectral_radius <- function(alpha, beta, kurtosis) {
    stopifnot(
      length(alpha) >= 1L,
      all(is.finite(alpha)),
      all(is.finite(beta)),
      all(alpha >= 0),
      all(beta >= 0)
    )
    if (!is.finite(kurtosis)) {
      return(Inf)
    }
    P <- length(alpha)
    Q <- length(beta)
    dimension <- P + Q
    parameters <- c(alpha, beta)
    A0 <- matrix(0, nrow = dimension, ncol = dimension)
    A1 <- matrix(0, nrow = dimension, ncol = dimension)
    A1[1L, ] <- parameters
    if (Q > 0L) A0[P + 1L, ] <- parameters
    if (P > 1L) {
      for (i in 2:P) {
        A0[i, i - 1L] <- 1
      }
    }
    if (Q > 1L) {
      for (j in 2:Q) {
        A0[P + j, P + j - 1L] <- 1
      }
    }
    expected_kronecker <- kronecker(A0, A0) +
      kronecker(A0, A1) +
      kronecker(A1, A0) +
      kurtosis * kronecker(A1, A1)
    eigenvalues <- eigen(expected_kronecker, only.values = TRUE)$values
    max(Mod(eigenvalues))
  }

################################################################################
# 5.3 Numerical Checks
################################################################################

  for (nu in c(4.5, 5, 8, 20, 100)) {
    a <- innovation_fourth_moment("std", nu, 1)
    b <- innovation_fourth_moment("sstd", nu, 1)
    assert_numeric_equal(a, b, "Symmetric skew-t fourth moment")
  }

  stopifnot(
    innovation_fourth_moment("norm") == 3,
    is.infinite(innovation_fourth_moment("std", 3))
  )
  unit_alpha <- 0.06
  unit_beta <- 0.90
  unit_kurtosis <- 6
  unit_reference <-
    unit_alpha^2 * unit_kurtosis + 2 * unit_alpha * unit_beta + unit_beta^2
  unit_general <- fourth_spectral_radius(unit_alpha, unit_beta, unit_kurtosis)
  assert_numeric_equal(
    unit_reference,
    unit_general,
    "GARCH(1,1) analytical fourth moment"
  )

  announce("Fourth-moment analytical unit tests: PASSED")

################################################################################
# 5.4 Fourth Moments of the Selected Price Models
################################################################################

  audit_fit_moments <- function(fit, id) {
    cf <- coef(fit)
    distribution <- fit@model$modeldesc$distribution
    alpha <- unname(cf[grepl("^alpha[0-9]+$", names(cf))])
    beta <- unname(cf[grepl("^beta[0-9]+$", names(cf))])
    shape <- if ("shape" %in% names(cf)) {
      unname(cf["shape"])
    } else {
      NA_real_
    }
    skew <- if ("skew" %in% names(cf)) {
      unname(cf["skew"])
    } else {
      1
    }
    kappa <- innovation_fourth_moment(distribution, shape, skew)
    rho4 <- fourth_spectral_radius(alpha, beta, kappa)
    persistence <- sum(alpha, beta)
    data.table(
      SeriesID = id,
      Distribution = distribution,
      Shape = shape,
      Skew = skew,
      GARCHOrderP = length(alpha),
      GARCHOrderQ = length(beta),
      Persistence = persistence,
      InnovationFourthMoment = kappa,
      FourthMomentSpectralRadius = rho4,
      FiniteInnovationFourth = is.finite(kappa),
      FiniteShockSecond = persistence < 1,
      FiniteShockFourth = is.finite(kappa) &
        rho4 < 1,
      NearFourthMomentBoundary = is.finite(rho4) &
        abs(rho4 - 1) <= settings$FourthMomentTolerance
    )
  }

  original_moment_audit <- rbindlist(
    lapply(
      names(original_fits),
      function(id) {
        audit_fit_moments(original_fits[[id]], id)
      }
    )
  )

  stopifnot(
    nrow(original_moment_audit) == 144L,
    all(original_moment_audit$FiniteShockSecond),
    !anyDuplicated(original_moment_audit$SeriesID)
  )

  model_identity <- unique(
    marginal_records[Framework == "BIC" & Scheme == "Fixed", .(SeriesID, Zone, PH)]
  )
  stopifnot(nrow(model_identity) == 144L)
  original_moment_audit <- merge(
    original_moment_audit,
    model_identity,
    by = "SeriesID",
    all.x = TRUE
  )
  stopifnot(!anyNA(original_moment_audit$Zone), !anyNA(original_moment_audit$PH))
  write_table(original_moment_audit, "02_OriginalMarginalFourthMomentAudit")

  moment_summary <- original_moment_audit[,
    .(
      Models = .N,
      FiniteSecondMoment = sum(FiniteShockSecond),
      FiniteInnovationFourthMoment = sum(FiniteInnovationFourth),
      FiniteShockFourthMoment = sum(FiniteShockFourth),
      InfiniteInnovationFourthMoment = sum(!FiniteInnovationFourth),
      FailedGARCHFourthMomentCondition =
        sum(FiniteInnovationFourth & !FiniteShockFourth)
    ),
    by = Zone
  ]

  write_table(moment_summary, "03_FourthMomentMarketSummary")

  cat("\nORIGINAL MARGINAL MOMENT CONDITIONS\n")
  print(moment_summary)
  moment_targets <- original_moment_audit[FiniteShockFourth == FALSE, SeriesID]
  cat("\nMarginal models requiring robustness refits:", length(moment_targets), "\n")


################################################################################
# 6. RESTRICTED MARGINAL REFITS
################################################################################

################################################################################
# 6.1 AR and MA Roots
################################################################################

  minimum_root_modulus <- function(parameters, ar = TRUE) {
    if (!length(parameters)) {
      return(Inf)
    }
    polynomial <- if (ar) {
      c(1, -parameters)
    } else {
      c(1, parameters)
    }
    roots <- polyroot(polynomial)
    if (!length(roots)) {
      return(Inf)
    }
    min(Mod(roots))
  }

################################################################################
# 6.2 Gaussian Innovations and GARCH Coefficient Bounds
################################################################################

  # Keep the original ARMA and GARCH orders and regressors. For Gaussian
  # innovations, impose sqrt(3) * sum(alpha) + sum(beta) <= 0.98 as a
  # sufficient condition for a finite fourth moment.
  make_restricted_specification <- function(original_fit) {
    cf <- coef(original_fit)
    alpha_names <- grep("^alpha[0-9]+$", names(cf), value = TRUE)
    beta_names <- grep("^beta[0-9]+$", names(cf), value = TRUE)
    ar_names <- grep("^ar[0-9]+$", names(cf), value = TRUE)
    ma_names <- grep("^ma[0-9]+$", names(cf), value = TRUE)
    P <- length(alpha_names)
    Q <- length(beta_names)
    p <- length(ar_names)
    q <- length(ma_names)
    original_spec <- getspec(original_fit)
    X <- original_spec@model$modeldata$mexdata
    if (is.null(X)) X <- original_fit@model$modeldata$mexdata
    if (sum(grepl("^mxreg", names(cf))) != (if (is.null(X)) 0L else NCOL(X))) {
      stop("Unable to recover all original mean regressors.")
    }
    if (!is.null(X)) {
      X <- as.matrix(X)
      if (ncol(X) == 0L) {
        X <- NULL
      }
    }
    data <- as.numeric(original_fit@model$modeldata$data)
    if (length(data) != 731L) {
      stop("Original estimation data length is not 731.")
    }
    if (!is.null(X)) {
      stopifnot(nrow(X) == 731L, all(is.finite(X)))
    }
    stopifnot(all(is.finite(data)), P >= 1L)
    alpha <- unname(cf[alpha_names])
    beta <- unname(cf[beta_names])
    weighted <- c(sqrt(3) * alpha, beta)
    weighted <- pmax(weighted, 1e-4)
    allocation <- weighted / sum(weighted)
    budget <- settings$RestrictedMomentUpperBound
    alpha_bounds <- budget * allocation[seq_len(P)] / sqrt(3)
    beta_bounds <- budget * allocation[P + seq_len(Q)]
    bounds <- list()
    for (j in seq_len(P)) {
      bounds[[alpha_names[j]]] <- c(0, alpha_bounds[j])
    }
    for (j in seq_len(Q)) {
      bounds[[beta_names[j]]] <- c(0, beta_bounds[j])
    }
    stopifnot(
      sqrt(3) * sum(alpha_bounds) +
        sum(beta_bounds) <=
        budget + 1e-12
    )
    spec <- ugarchspec(
      variance.model = list(model = "sGARCH", garchOrder = c(P, Q)),
      mean.model = list(
        armaOrder = c(p, q),
        include.mean = "mu" %in% names(cf),
        external.regressors = X
      ),
      distribution.model = "norm"
    )
    setbounds(spec) <- bounds
    start_parameters <- as.list(cf[!names(cf) %in% c("shape", "skew")])
    for (nm in names(bounds)) {
      start_parameters[[nm]] <-
        max(0, min(start_parameters[[nm]], 0.90 * bounds[[nm]][2L]))
    }
    setstart(spec) <- start_parameters
    list(
      Specification = spec,
      Data = data,
      X = X,
      Bounds = bounds,
      Orders = c(p = p, q = q, P = P, Q = Q)
    )
  }

################################################################################
# 6.3 Admissibility Checks
################################################################################

  validate_restricted_fit <- function(fit, id) {
    if (!inherits(fit, "uGARCHfit")) {
      return(list(Valid = FALSE, Reason = "NotUGARCHFit"))
    }
    if (!isTRUE(convergence(fit) == 0L)) {
      return(list(Valid = FALSE, Reason = "Nonconvergence"))
    }
    cf <- coef(fit)
    if (any(!is.finite(cf)) || !is.finite(likelihood(fit))) {
      return(list(Valid = FALSE, Reason = "NonfiniteParameters"))
    }
    moment <- audit_fit_moments(fit, id)
    ar <- unname(cf[grepl("^ar[0-9]+$", names(cf))])
    ma <- unname(cf[grepl("^ma[0-9]+$", names(cf))])
    min_ar_root <- minimum_root_modulus(ar, TRUE)
    min_ma_root <- minimum_root_modulus(ma, FALSE)
    valid <-
      moment$FiniteShockFourth &&
      moment$FiniteShockSecond &&
      min_ar_root >
      1 + settings$RootTolerance &&
      min_ma_root >
      1 + settings$RootTolerance &&
      unname(cf["omega"]) > 0 && all(is.finite(sigma(fit))) &&
      all(sigma(fit) > 0)
    list(
      Valid = valid,
      Reason = if (valid) {
        "Admissible"
      } else {
        "MomentOrRootRestrictionFailure"
      },
      Moment = moment,
      MinimumARRoot = min_ar_root,
      MinimumMARoot = min_ma_root
    )
  }

################################################################################
# 6.4 Estimation for One Price Series
################################################################################

  estimate_restricted_model <- function(id) {
    start <- Sys.time()
    original <- original_fits[[id]]
    attempts <- list()
    result <- tryCatch(
      {
        definition <- make_restricted_specification(original)
        successful_fits <- list()
        solvers <- c("nlminb", "solnp", "hybrid")
        for (j in seq_along(solvers)) {
          solver_name <- solvers[j]
          attempt_start <- Sys.time()
          fit <- tryCatch(
            suppressWarnings(
              ugarchfit(
                spec = definition$Specification,
                data = definition$Data,
                solver = solver_name,
                fit.control = list(
                  stationarity = 1,
                  scale = 0,
                  rec.init = "all"
                )
              )
            ),
            error = function(e) {
              e
            }
          )
          validation <- tryCatch(
            validate_restricted_fit(fit, id),
            error = function(e) {
              list(Valid = FALSE, Reason = conditionMessage(e))
            }
          )
          attempts[[j]] <- data.table(
            SeriesID = id,
            Solver = solver_name,
            Valid = isTRUE(validation$Valid),
            LogLikelihood = if (inherits(fit, "uGARCHfit")) {
              likelihood(fit)
            } else {
              NA_real_
            },
            Reason = validation$Reason,
            RuntimeSeconds = as.numeric(
              difftime(Sys.time(), attempt_start, units = "secs")
            )
          )
          if (isTRUE(validation$Valid)) {
            successful_fits[[solver_name]] <- fit
          }
        }
        if (!length(successful_fits)) {
          list(
            SeriesID = id,
            Valid = FALSE,
            Reason = "NoAdmissibleRestrictedRefit",
            Attempts = rbindlist(attempts),
            Fit = NULL,
            Summary = NULL
          )
        } else {
          ll <- vapply(successful_fits, likelihood, numeric(1))
          best_solver <- names(which.max(ll))
          best_fit <- successful_fits[[best_solver]]
          validation <- validate_restricted_fit(best_fit, id)
          stopifnot(isTRUE(validation$Valid))
          original_ll <- likelihood(original)
          restricted_ll <- likelihood(best_fit)
          n <- length(definition$Data)
          original_k <- length(coef(original))
          restricted_k <- length(coef(best_fit))
          summary <- data.table(
            SeriesID = id,
            Solver = best_solver,
            OriginalDistribution = original@model$modeldesc$distribution,
            RestrictedDistribution = "norm",
            OriginalLogLikelihood = original_ll,
            RestrictedLogLikelihood = restricted_ll,
            LogLikelihoodDifference = restricted_ll - original_ll,
            OriginalBIC = -2 * original_ll + original_k * log(n),
            RestrictedBIC = -2 * restricted_ll + restricted_k * log(n),
            RestrictedPersistence = validation$Moment$Persistence,
            RestrictedFourthMomentRadius =
              validation$Moment$FourthMomentSpectralRadius,
            FiniteShockFourth = validation$Moment$FiniteShockFourth,
            MinimumARRoot = validation$MinimumARRoot,
            MinimumMARoot = validation$MinimumMARoot,
            Valid = TRUE
          )
          summary[, BICDifference := RestrictedBIC - OriginalBIC]
          list(
            SeriesID = id,
            Valid = TRUE,
            Reason = "Admissible",
            Attempts = rbindlist(attempts),
            Fit = best_fit,
            Summary = summary
          )
        }
      },
      error = function(e) {
        list(
          SeriesID = id,
          Valid = FALSE,
          Reason = conditionMessage(e),
          Attempts = rbindlist(attempts, fill = TRUE),
          Fit = NULL,
          Summary = NULL
        )
      }
    )
    result$RuntimeSeconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    result
  }

################################################################################
# 6.5 Cached Refits
################################################################################

  moment_cache_path <- function(id) {
    file.path(moment_cache, paste0(gsub("[^A-Za-z0-9_-]", "_", id), ".rds"))
  }

  run_moment_task <- function(id) {
    path <- moment_cache_path(id)
    if (file.exists(path)) {
      existing <- readRDS(path)
      stopifnot(
        identical(existing$ManifestMD5, manifest_hash),
        identical(existing$SeriesID, id)
      )
      return(
        data.table(
          SeriesID = id,
          Valid = existing$Valid,
          Recovered = TRUE,
          Reason = existing$Reason,
          RuntimeSeconds = existing$RuntimeSeconds
        )
      )
    }
    set.seed(settings$Seed + match(id, names(original_fits)))
    result <- estimate_restricted_model(id)
    result$ManifestMD5 <- manifest_hash
    save_new(result, path)
    data.table(
      SeriesID = id,
      Valid = result$Valid,
      Recovered = FALSE,
      Reason = result$Reason,
      RuntimeSeconds = result$RuntimeSeconds
    )
  }

################################################################################
# 6.6 Estimation Across Series and Solver Results
################################################################################

  moment_task_results <- list()
  moment_batches <- split(
    moment_targets,
    ceiling(seq_along(moment_targets) / settings$Workers)
  )
  moment_counter <- 0L

  if (length(moment_targets)) {
    cl <- start_workers()
    tryCatch(
      {
        clusterEvalQ(
          cl,
          {
            library(rugarch)
            library(data.table)
            data.table::setDTthreads(1L)
            NULL
          }
        )
        export_workers(
          cl,
          c(
            "settings",
            "original_fits",
            "moment_cache",
            "manifest_hash",
            "save_new",
            "innovation_fourth_moment",
            "fourth_spectral_radius",
            "audit_fit_moments",
            "minimum_root_modulus",
            "make_restricted_specification",
            "validate_restricted_fit",
            "estimate_restricted_model",
            "moment_cache_path",
            "run_moment_task"
          ),
          envir = environment()
        )
        for (batch in moment_batches) {
          results <- parLapply(cl, batch, "run_moment_task")
          for (result in results) {
            moment_counter <- moment_counter + 1L
            moment_task_results[[moment_counter]] <- result
            cat(
              sprintf(
                paste0("[%03d/%03d] %s | ", "%s | Recovered: %s | %.2f sec\n"),
                moment_counter,
                length(moment_targets),
                result$SeriesID,
                if (result$Valid) {
                  "VALID"
                } else {
                  "FAILED"
                },
                result$Recovered,
                result$RuntimeSeconds
              )
            )
            flush.console()
          }
        }
      },
      finally = {
        stopCluster(cl)
      }
    )
  }

  moment_task_audit <- rbindlist(moment_task_results, fill = TRUE)
  stopifnot(nrow(moment_task_audit) == length(moment_targets))
  write_table(moment_task_audit, "04_RestrictedMomentRefitTaskAudit")

  moment_results <- lapply(
    moment_targets,
    function(id) {
      readRDS(moment_cache_path(id))
    }
  )
  names(moment_results) <- moment_targets
  successful_moment_results <- Filter(
    function(x) {
      isTRUE(x$Valid)
    },
    moment_results
  )

  restricted_moment_summary <- rbindlist(
    lapply(
      successful_moment_results,
      function(x) {
        x$Summary
      }
    ),
    fill = TRUE
  )

  restricted_moment_attempts <- rbindlist(
    lapply(
      moment_results,
      function(x) {
        x$Attempts
      }
    ),
    fill = TRUE
  )

  write_table(restricted_moment_summary, "05_RestrictedFourthMomentModelComparison")
  write_table(
    restricted_moment_attempts,
    "06_RestrictedFourthMomentOptimizationAttempts"
  )

  if (nrow(restricted_moment_summary)) {
    stopifnot(
      all(restricted_moment_summary$FiniteShockFourth),
      all(restricted_moment_summary$RestrictedFourthMomentRadius < 1)
    )
  }

  cat("\nRESTRICTED MARGINAL MODEL SUMMARY\n")
  cat("Requested robustness refits:", length(moment_targets), "\n")
  cat("Admissible robustness refits:", length(successful_moment_results), "\n")
  cat(
    "Failed robustness refits:",
    length(moment_targets) - length(successful_moment_results),
    "\n"
  )

  if (nrow(restricted_moment_summary)) {
    cat(
      "Mean restricted BIC difference:",
      mean(restricted_moment_summary$BICDifference),
      "\n"
    )
  }

  announce("Restricted marginal moment sensitivity completed.")


################################################################################
# 7. SAMPLE RESTRICTION BASED ON FOURTH MOMENTS
################################################################################

################################################################################
# 7.1 Eligible Market Pairs and Delivery Hours
################################################################################

  # Select series using the original 2024-2025 fits. The restricted refits
  # above serve only for the in-sample comparison.
  moment_local <- original_moment_audit[
    Zone != reference_zone,
    .(
      PairID = paste0(Zone, "_DE_PH", sprintf("%02d", PH)),
      Zone,
      PH,
      LocalFiniteFourth = FiniteShockFourth
    )
  ]

  moment_german <- original_moment_audit[
    Zone == reference_zone,
    .(PH, GermanFiniteFourth = FiniteShockFourth)
  ]
  pair_moment_audit <- merge(moment_local, moment_german, by = "PH")
  pair_moment_audit[, BothFiniteFourth := LocalFiniteFourth & GermanFiniteFourth]
  stopifnot(nrow(pair_moment_audit) == 120L)
  finite_pair_ids <- pair_moment_audit[BothFiniteFourth == TRUE, PairID]
  write_table(pair_moment_audit, "07_FiniteFourthMomentPairHourAudit")
  cat(
    "\nPair-hours with both original marginal fourth moments finite:",
    length(finite_pair_ids),
    "/120\n"
  )

################################################################################
# 7.2 Spread Forecast Accuracy
################################################################################

  finite_forecast_records <- benchmark_forecasts[
    BacktestEligible == TRUE & PairID %in% finite_pair_ids
  ]

  finite_forecast_evaluation <- finite_forecast_records[,
    .(
      Observations = .N,
      MarketHourRelationships = uniqueN(PairID),
      MSE = mean((RealizedSpread - PredictiveMean)^2),
      RMSE = sqrt(mean((RealizedSpread - PredictiveMean)^2)),
      MAE = mean(abs(RealizedSpread - PredictiveMean)),
      CRPS = mean(CRPS)
    ),
    by = Benchmark
  ]

  write_table(
    finite_forecast_evaluation,
    "08_FiniteFourthMomentSubsetForecastEvaluation"
  )

################################################################################
# 7.3 Hedging Effectiveness
################################################################################

  hedge_performance <- function(a, groups) {
    a <- a[BacktestEligible == TRUE]
    a[,
      .(
        Observations = .N,
        MarketHourRelationships = uniqueN(PairID),
        UnhedgedVariance = var(InnovationA),
        HedgedVariance = var(HedgedInnovation),
        HedgedMSE = mean(HedgedInnovation^2),
        HedgedMAE = mean(abs(HedgedInnovation)),
        VarianceHedgeEffectiveness =
          1 - safe_ratio(var(HedgedInnovation), var(InnovationA)),
        MSEHedgeEffectiveness =
          1 - safe_ratio(mean(HedgedInnovation^2), mean(InnovationA^2)),
        PositiveES95 = empirical_es(HedgedInnovation, 0.05),
        NegativeES95 = empirical_es(-HedgedInnovation, 0.05),
        PositiveES99 = empirical_es(HedgedInnovation, 0.01),
        NegativeES99 = empirical_es(-HedgedInnovation, 0.01),
        MeanHedgeRatio = mean(HedgeRatio)
      ),
      by = groups
    ]
  }

  finite_hedge_evaluation <- hedge_performance(
    original_hedges[PairID %in% finite_pair_ids],
    "Strategy"
  )
  write_table(finite_hedge_evaluation, "09_FiniteFourthMomentSubsetHedgeEvaluation")

  cat("\nFINITE-MOMENT SUBSET FORECAST RANKING\n")
  print(finite_forecast_evaluation[order(CRPS)])

  cat("\nFINITE-MOMENT SUBSET HEDGE RANKING\n")

  print(
    finite_hedge_evaluation[
      order(-VarianceHedgeEffectiveness),
      .(
        Strategy,
        Observations,
        MarketHourRelationships,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness
      )
    ]
  )


################################################################################
# 8. WEEKLY MARGINAL ESTIMATION
################################################################################

################################################################################
# 8.1 In-Sample Specification Comparison
################################################################################

  weekly_comparison_available <- !is.null(weekly_comparison)

  if (weekly_comparison_available) {
    if (is.data.frame(weekly_comparison)) {
      weekly_comparison_table <- as.data.table(weekly_comparison)
      write_table(weekly_comparison_table, "10_OriginalWeeklySpecificationComparison")
    } else {
      weekly_comparison_table <- data.table(
        Available = TRUE,
        StoredObjectClass = paste(class(weekly_comparison), collapse = "; ")
      )
    }
  } else {
    weekly_comparison_table <- data.table(Available = FALSE)
  }

  if (weekly_comparison_available) {
    announce("Original Script 03 specification comparison recovered.")
  } else {
    announce("Optional Script 03 comparison unavailable. Continuing with weekly OOS diagnostics.")
  }

################################################################################
# 8.2 Fixed and Weekly Hedge Ratios on Common Innovations
################################################################################

  # Hold the realised innovations fixed when comparing hedge ratios.
  # Check the effect of changing the innovations separately.
  weekly_hedge_checks <- function() {
    inputs <- readRDS(source_paths[["HedgeInference"]])
    validate_calendar(inputs, "Script 15 inference inputs")
    fixed <- as.data.table(inputs$HedgeBootstrapInputs)
    weekly <- as.data.table(inputs$WeeklyHedgeBootstrapInputs)
    fallback <- as.data.table(inputs$WeeklyFallbackExposure)
    base <- common_exposure[
      BacktestEligible == 1L,
      .(PairID, Date, InnovationA, InnovationDE)
    ]
    make_key <- function(d) paste(d$PairID, as.Date(d$Date), sep = "/")
    key <- make_key(base)
    stopifnot(length(key) == 37190L, !anyDuplicated(key))
    align <- function(x) {
      index <- match(key, make_key(x))
      stopifnot(nrow(x) == length(key), !anyNA(index), !anyDuplicated(index))
      x[index]
    }
    fallback <- align(fallback)
    updated <- align(weekly_exposure)
    path <- function(x, id) {
      rows <- align(x[Strategy == id])
      assert_numeric_equal(rows$InnovationA, base$InnovationA, id)
      assert_numeric_equal(rows$InnovationDE, base$InnovationDE, id)
      assert_numeric_equal(
        rows$HedgedInnovation, base$InnovationA - rows$HedgeRatio * base$InnovationDE, id
      )
      rows$HedgeRatio
    }
    ratios <- list(
      Fixed2 = path(fixed, "BivariateFinalBIC"),
      Weekly2 = path(weekly, "WeeklyBivariateFinalBIC"),
      Fixed6 = path(fixed, "MultivariateFinalBIC"),
      Weekly6 = path(weekly, "WeeklyMultivariateFinalBIC"),
      EWMA = path(fixed, "EWMAHistorical"),
      Historical365 = path(weekly, "WeeklyHistorical365"),
      Unit = path(fixed, "UnitHedge"),
      WeeklyStatic = path(weekly, "WeeklyBivariateStaticBIC")
    )
    same <- as.data.table(inputs$WeeklySameFamilyBootstrapInputs)
    same_index <- match(make_key(same), key)
    gas39 <- base$PairID %in% weekly_selection$PairID
    gas30 <- base$PairID %in% inputs$WeeklySameFamilyMap$PairID
    stopifnot(
      !anyNA(same_index), !anyDuplicated(same_index),
      setequal(same_index, which(gas30)), all(!gas30 | gas39),
      uniqueN(base$PairID[gas30]) == 30L, all(is.finite(same$HedgeRatio))
    )
    ratios$SameFamily <- rep(NA_real_, length(key))
    ratios$SameFamily[same_index] <- same$HedgeRatio
    pair <- sub("_PH[0-9]+$", "", base$PairID)
    pair <- sub("_DE$", "-DE", pair)
    stopifnot(length(unique(pair)) == 5L, all(table(pair) == 7438L))
    score <- function(errors, label) {
      x <- errors$InnovationA
      y <- errors$InnovationDE
      evaluate <- function(group, keep, models = names(ratios)[1:8]) {
        stopifnot(!anyNA(keep))
        if (sum(keep) < 2L) return(NULL)
        rbindlist(lapply(models, function(model) {
          e <- x[keep] - ratios[[model]][keep] * y[keep]
          stopifnot(all(is.finite(e)))
          data.table(
            Exposure = label, Subset = group, Ratios = model, N = length(e),
            UnhedgedVariance = var(x[keep]), HedgedVariance = var(e),
            HEpct = 100 * (1 - safe_ratio(var(e), var(x[keep]))),
            HedgedMSE = mean(e^2)
          )
        }))
      }
      rbindlist(c(
        list(
          evaluate("All", rep(TRUE, length(x))),
          evaluate("Jan-Jun", base$Date < as.Date("2026-07-01")),
          evaluate("Jul-Nov06", base$Date >= as.Date("2026-07-01")),
          evaluate("Both training fits finite fourth moment", base$PairID %in% finite_pair_ids),
          evaluate("No fallback in either margin", !fallback$PairFallback),
          evaluate("No fallback in six markets", !fallback$AnySixFallback),
          evaluate("GAS39", gas39, c("Weekly2", "WeeklyStatic")),
          evaluate("GAS30", gas30, c("Weekly2", "SameFamily"))
        ),
        lapply(sort(unique(pair)), function(p) evaluate(paste("Exclude", p), pair != p))
      ))
    }
    results <- rbind(score(base, "Fixed"), score(updated, "Weekly"))
    check <- results[Subset == "All" & Ratios != "WeeklyStatic"]
    setorder(check, Exposure, Ratios)
    saved <- copy(original_cross)
    setorder(saved, Exposure, Ratios)
    stopifnot(nrow(check) == 14L, all(check$Exposure == saved$Exposure),
              all(check$Ratios == saved$Ratios), all(check$N == saved$N))
    for (field in c("UnhedgedVariance", "HedgedVariance", "HEpct", "HedgedMSE")) {
      assert_numeric_equal(check[[field]], saved[[field]], paste("Script 16", field))
    }
    results
  }

  weekly_hedges <- weekly_hedge_checks()

  weekly_ratio_gain <- rbindlist(lapply(c("2", "6"), function(dimension) {
    a <- weekly_hedges[Ratios == paste0("Weekly", dimension)]
    b <- weekly_hedges[Ratios == paste0("Fixed", dimension)]
    merged <- merge(
      a, b, by = c("Exposure", "Subset", "N"), suffixes = c("Weekly", "Fixed")
    )
    stopifnot(nrow(merged) == nrow(b))
    merged[, .(
      Exposure, Subset, N, Dimension = as.integer(dimension),
      MSEGain = HedgedMSEFixed - HedgedMSEWeekly, HEGainPP = HEpctWeekly - HEpctFixed
    )]
  }))

  write_table(weekly_hedges, "43_MatchedHedgesByExposureAndSubset")
  write_table(weekly_ratio_gain, "44_WeeklyRatioGainsOnUnchangedErrors")
  write_table(original_route_hedging[Framework == "BIC" & Scheme == "Adaptive" &
                                     Dimension == 2L], "45_WeeklyDependenceRoutes")

  announce("All 14 crossed hedging results agree with Script 16 V2.")


################################################################################
# 9. MARGINAL PIT RECALIBRATION
################################################################################

################################################################################
# 9.1 Empirical Distribution of In-Sample PITs
################################################################################

  require_fields(
    historical_pit,
    c("SeriesID", "Date", "PIT"),
    "Original marginal PIT records"
  )
  historical_pit[, Date := as.Date(Date)]
  stopifnot(
    all(historical_pit$Date %in% estimation_dates),
    all(is.finite(historical_pit$PIT))
  )
  pit_maps <- split(historical_pit$PIT, historical_pit$SeriesID)
  pit_maps <- lapply(pit_maps, sort)
  stopifnot(length(pit_maps) == 144L)

  # With n in-sample PITs, map u to (number at or below u + 0.5) / (n + 1).
  recalibrate_pit <- function(u, training_pit) {
    stopifnot(
      all(is.finite(u)),
      length(training_pit) > 0L,
      all(is.finite(training_pit))
    )
    n <- length(training_pit)
    (findInterval(u, training_pit) + 0.5) / (n + 1)
  }

################################################################################
# 9.2 Out-of-Sample Calibration
################################################################################

  pit_recalibration <- copy(marginal_records[Framework == "BIC"])
  stopifnot(all(pit_recalibration$SeriesID %in% names(pit_maps)))

  pit_recalibration[,
    RecalibratedPIT := recalibrate_pit(PIT, pit_maps[[SeriesID[1L]]]),
    by = .(Scheme, SeriesID)
  ]

  stopifnot(
    all(is.finite(pit_recalibration$RecalibratedPIT)),
    all(pit_recalibration$RecalibratedPIT > 0),
    all(pit_recalibration$RecalibratedPIT < 1)
  )

  pit_calibration_statistics <- function(u) {
    u <- sort(u)
    n <- length(u)
    ks <- max(max(seq_len(n) / n - u), max(u - (seq_len(n) - 1) / n))
    cvm <- 1 / (12 * n) +
      sum((u - (2 * seq_len(n) - 1) / (2 * n))^2)
    list(
      MeanPIT = mean(u),
      KSStatistic = ks,
      CvMStatistic = cvm,
      Lower05 = mean(u <= 0.05),
      Upper05 = mean(u >= 0.95),
      Lower01 = mean(u <= 0.01),
      Upper01 = mean(u >= 0.99)
    )
  }

  pit_recalibration_evaluation <-
    pit_recalibration[
      BacktestEligible == TRUE,
      {
        a <- pit_calibration_statistics(PIT)
        b <- pit_calibration_statistics(RecalibratedPIT)
        list(
          Observations = .N,
          OriginalMeanPIT = a$MeanPIT,
          RecalibratedMeanPIT = b$MeanPIT,
          OriginalKS = a$KSStatistic,
          RecalibratedKS = b$KSStatistic,
          KSImprovement = a$KSStatistic - b$KSStatistic,
          OriginalCvM = a$CvMStatistic,
          RecalibratedCvM = b$CvMStatistic,
          OriginalLower05 = a$Lower05,
          RecalibratedLower05 = b$Lower05,
          OriginalUpper05 = a$Upper05,
          RecalibratedUpper05 = b$Upper05,
          OriginalLower01 = a$Lower01,
          RecalibratedLower01 = b$Lower01,
          OriginalUpper01 = a$Upper01,
          RecalibratedUpper01 = b$Upper01
        )
      },
      by = .(Scheme, SeriesID, Zone, PH)
    ]

  pit_recalibration_summary <-
    pit_recalibration_evaluation[,
      .(
        Models = .N,
        MeanOriginalKS = mean(OriginalKS),
        MeanRecalibratedKS = mean(RecalibratedKS),
        ImprovedKSModels = sum(KSImprovement > 0),
        MeanOriginalPIT = mean(OriginalMeanPIT),
        MeanRecalibratedPIT = mean(RecalibratedMeanPIT),
        OriginalLower05 = mean(OriginalLower05),
        RecalibratedLower05 = mean(RecalibratedLower05),
        OriginalUpper05 = mean(OriginalUpper05),
        RecalibratedUpper05 = mean(RecalibratedUpper05)
      ),
      by = Scheme
    ]

  write_table(pit_recalibration_evaluation, "11_MarginalPITRecalibrationEvaluation")
  write_table(pit_recalibration_summary, "12_MarginalPITRecalibrationSummary")

  cat("\nMARGINAL PIT RECALIBRATION SENSITIVITY\n")
  print(pit_recalibration_summary)

  announce("Training-only marginal PIT sensitivity completed.")


################################################################################
# 10. HISTORICAL HEDGE RATIOS
################################################################################

################################################################################
# 10.1 Historical Price Innovations
################################################################################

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
  pair_ids <- sort(unique(historical_full$PairID))

################################################################################
# 10.2 Rolling and Exponentially Weighted Covariances
################################################################################

  historical_ratio <- function(a, b) {
    stopifnot(
      length(a) == length(b),
      length(a) >= settings$MinimumHistoricalObservations,
      all(is.finite(a)),
      all(is.finite(b)),
      var(b) > 0
    )
    cov(a, b) / var(b)
  }

  ewma_ratio <- function(a, b, dates, origin, lambda) {
    stopifnot(
      length(a) == length(b),
      length(a) == length(dates),
      all(dates < origin),
      length(a) >= settings$MinimumHistoricalObservations
    )
    ages <- as.numeric(origin - dates) - 1
    weights <- lambda^ages
    weights <- weights / sum(weights)
    denominator <- sum(weights * b^2)
    stopifnot(is.finite(denominator), denominator > 0)
    sum(weights * a * b) / denominator
  }

################################################################################
# 10.3 Information Cutoffs and EWMA Decay Factors
################################################################################

  # For delivery on day t, compare histories ending at t-2 and t-1.
  # Apply both cutoffs to the 730-day window and the four EWMA estimates.
  history_for_pair <- function(id, lag) {
    a <- historical_full[PairID == id]
    setorder(a, Date)
    stopifnot(all(a$Date == c(estimation_dates, forecast_dates)))
    ok <- a$BacktestEligible == TRUE
    dates <- a$Date[ok]
    x <- a$InnovationA[ok]
    y <- a$InnovationDE[ok]
    end <- forecast_dates - lag
    right <- findInterval(end, dates)
    left <- findInterval(end - settings$RollingWindowDays, dates) + 1L
    stopifnot(
      all(right - left + 1L >= settings$MinimumHistoricalObservations),
      all(dates[right] <= end), all(dates[left] > end - settings$RollingWindowDays)
    )
    estimate <- function(lower, upper) {
      index <- seq.int(lower, upper)
      historical_ratio(x[index], y[index])
    }
    expanding <- vapply(right, function(j) estimate(1L, j), numeric(1L))
    rolling <- vapply(
      seq_len(n_test), function(j) estimate(left[j], right[j]), numeric(1L)
    )

    xy <- ifelse(ok, a$InnovationA * a$InnovationDE, 0)
    yy <- ifelse(ok, a$InnovationDE^2, 0)
    positions <- match(end, a$Date)
    ewma <- vapply(settings$EWMALambdas, function(lambda) {
      numerator <- stats::filter(xy, lambda, method = "recursive")
      denominator <- stats::filter(yy, lambda, method = "recursive")
      as.numeric(numerator[positions] / denominator[positions])
    }, numeric(n_test))
    stopifnot(all(is.finite(ewma)))

    paths <- cbind(rep(expanding[1L], n_test), expanding, rolling, ewma)
    result <- data.table(
      PairID = id,
      Date = rep(forecast_dates, ncol(paths)),
      InformationLag = lag,
      InformationEnd = rep(end, ncol(paths)),
      ActualLatestObservation = rep(dates[right], ncol(paths)),
      Strategy = rep(
        c(
          "FixedHistorical", "ExpandingHistorical", "RollingHistorical",
          rep("EWMAHistorical", length(settings$EWMALambdas))
        ),
        each = n_test
      ),
      Lambda = rep(c(rep(NA_real_, 3L), settings$EWMALambdas), each = n_test),
      HedgeRatio = as.vector(paths)
    )

    # Changing innovations from delivery day onwards should leave the
    # historical hedge ratio for that day unchanged.
    audit <- rbindlist(lapply(c(1L, ceiling(n_test / 2), n_test), function(j) {
      target <- forecast_dates[j]
      altered <- copy(a)
      altered[Date >= target, `:=`(InnovationA = InnovationA + 1e5,
                                  InnovationDE = InnovationDE - 1e5)]
      train <- altered[BacktestEligible == TRUE & Date <= end[j]]
      window <- train[Date > end[j] - settings$RollingWindowDays]
      first <- train[Date <= end[1L]]
      direct <- c(
        historical_ratio(first$InnovationA, first$InnovationDE),
        historical_ratio(train$InnovationA, train$InnovationDE),
        historical_ratio(window$InnovationA, window$InnovationDE),
        vapply(settings$EWMALambdas, function(lambda) {
          ewma_ratio(train$InnovationA, train$InnovationDE, train$Date, end[j] + 1L, lambda)
        }, numeric(1L))
      )
      difference <- max(abs(direct - paths[j, ]))
      data.table(
        PairID = id, Date = target, InformationLag = lag,
        PerturbationError = difference, Valid = difference <= settings$NumericalTolerance
      )
    }))
    list(Estimates = result, Audit = audit)
  }

  historical_checks <- lapply(pair_ids, function(id) {
    results <- lapply(
      settings$HistoricalInformationLags, function(lag) history_for_pair(id, lag)
    )
    cat(sprintf(
      "[%03d/120] %s | Historical timing and EWMA completed\n",
      match(id, pair_ids), id
    ))
    list(
      Estimates = rbindlist(lapply(results, `[[`, "Estimates")),
      Audit = rbindlist(lapply(results, `[[`, "Audit"))
    )
  })
  historical_sensitivity <- rbindlist(lapply(historical_checks, `[[`, "Estimates"))
  historical_timing_audit <- rbindlist(lapply(historical_checks, `[[`, "Audit"))

  rm(historical_checks)
  invisible(gc())

  stopifnot(
    nrow(historical_sensitivity) == 37200L * 2L * 7L,
    nrow(historical_timing_audit) == 720L,
    all(historical_timing_audit$PerturbationError <= settings$NumericalTolerance),
    all(
      historical_sensitivity$ActualLatestObservation <=
        historical_sensitivity$InformationEnd
    )
  )
  write_table(historical_timing_audit, "13_HistoricalInformationTemporalAudit")

################################################################################
# 10.4 Comparison with the Original Hedge Ratios
################################################################################

  original_historical_subset <- original_hedges[
    Strategy %in% c(
      "FixedHistorical",
      "ExpandingHistorical",
      "RollingHistorical",
      "EWMAHistorical"
    ),
    .(Strategy, PairID, Date, OriginalHedgeRatio = HedgeRatio)
  ]

  reference_historical <- historical_sensitivity[
    InformationLag == 2L & (is.na(Lambda) | abs(Lambda - 0.94) < 1e-12)
  ]

  reference_historical <- merge(
    reference_historical,
    original_historical_subset,
    by = c("Strategy", "PairID", "Date")
  )
  stopifnot(nrow(reference_historical) == 4L * 37200L)
  assert_numeric_equal(
    reference_historical$HedgeRatio,
    reference_historical$OriginalHedgeRatio,
    "Original historical hedge ratio reconstruction"
  )
  maximum_historical_reconstruction_error <- max(
    abs(reference_historical$HedgeRatio - reference_historical$OriginalHedgeRatio)
  )

  announce("Original historical hedge ratios reproduced.")

################################################################################
# 10.5 Hedging Effectiveness by Cutoff and Decay Factor
################################################################################

  historical_sensitivity <- merge(
    historical_sensitivity,
    common_exposure[,
      .(PairID, Pair, PH, Date, InnovationA, InnovationDE, BacktestEligible)
    ],
    by = c("PairID", "Date"),
    all.x = TRUE
  )

  stopifnot(!anyNA(historical_sensitivity$InnovationA))
  historical_sensitivity[, HedgedInnovation := InnovationA - HedgeRatio * InnovationDE]

  historical_sensitivity[,
    EvaluationID := paste0(
        Strategy,
        "_Lag",
        InformationLag,
        ifelse(is.na(Lambda), "", paste0("_Lambda", sprintf("%.2f", Lambda)))
      )
  ]

  historical_timing_evaluation <- hedge_performance(
    historical_sensitivity,
    c("EvaluationID", "Strategy", "InformationLag", "Lambda")
  )
  stopifnot(nrow(historical_timing_evaluation) == 14L)
  write_table(historical_timing_evaluation, "14_HistoricalTimingAndEWMASensitivity")

  historical_timing_market <- hedge_performance(
    historical_sensitivity,
    c("EvaluationID", "Strategy", "InformationLag", "Lambda", "Pair")
  )
  write_table(historical_timing_market, "15_MarketHistoricalTimingAndEWMASensitivity")

  cat("\nHISTORICAL INFORMATION AND EWMA SENSITIVITY\n")

  print(
    historical_timing_evaluation[
      order(-VarianceHedgeEffectiveness),
      .(
        EvaluationID,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness,
        PositiveES99,
        NegativeES99
      )
    ]
  )

################################################################################
# 10.6 Matched EWMA and Bivariate Hedge Losses
################################################################################

  bivariate_reference <- original_hedges[
    Strategy == "BivariateFinalBIC",
    .(PairID, Date, BivariateHedgedInnovation = HedgedInnovation)
  ]

  ewma_matched <- merge(
    historical_sensitivity[Strategy == "EWMAHistorical" & BacktestEligible == TRUE],
    bivariate_reference,
    by = c("PairID", "Date")
  )

  ewma_matched[,
    SquaredLossImprovement := BivariateHedgedInnovation^2 - HedgedInnovation^2
  ]

  ewma_daily <- ewma_matched[,
    .(DailyMeanImprovement = mean(SquaredLossImprovement), DailyObservations = .N),
    by = .(InformationLag, Lambda, Date)
  ]
  stopifnot(nrow(ewma_daily) == 8L * 310L)

  ewma_comparison <- ewma_matched[,
    .(
      Observations = .N,
      BivariateMSE = mean(BivariateHedgedInnovation^2),
      EWMAMSE = mean(HedgedInnovation^2),
      EWMARelativeMSEImprovement =
        1 - mean(HedgedInnovation^2) / mean(BivariateHedgedInnovation^2)
    ),
    by = .(InformationLag, Lambda)
  ]

  write_table(ewma_comparison, "16_EWMAVersusBivariateMatchedSensitivity")
  write_table(ewma_daily, "17_DailyEWMARobustnessLossDifferences")

  announce("Historical hedge timing and EWMA sensitivity completed.")


################################################################################
# 11. HEDGE RATIO CONSTRAINTS
################################################################################

################################################################################
# 11.1 Common Bounds Across Strategies
################################################################################

  # Apply the same bounds to each strategy before comparing hedged losses.
  constraint_grid <- data.table(
    Constraint = c(
      "Unrestricted",
      "ZeroToOne",
      "ZeroToTwo",
      "MinusOneToTwo",
      "ZeroToThree"
    ),
    Lower = c(-Inf, 0, 0, -1, 0),
    Upper = c(Inf, 1, 2, 2, 3)
  )

  constraint_strategies <- c(
    "EWMAHistorical",
    "RollingHistorical",
    "BivariateStaticBIC",
    "BivariateFinalBIC",
    "MultivariateFinalBIC"
  )
  constraint_results <- list()
  counter <- 0L

  for (i in seq_len(nrow(constraint_grid))) {
    definition <- constraint_grid[i]
    a <- copy(original_hedges[Strategy %in% constraint_strategies])
    a[, OriginalHedgeRatio := HedgeRatio]
    a[, HedgeRatio := pmax(definition$Lower, pmin(definition$Upper, HedgeRatio))]
    a[, HedgedInnovation := InnovationA - HedgeRatio * InnovationDE]
    a[, Constraint := definition$Constraint]
    result <- hedge_performance(a, c("Strategy", "Constraint"))
    clipped <- a[
      BacktestEligible == TRUE,
      .(ClippedFrequency = mean(abs(OriginalHedgeRatio - HedgeRatio) > 1e-12)),
      by = .(Strategy, Constraint)
    ]
    counter <- counter + 1L
    constraint_results[[counter]] <- merge(
      result,
      clipped,
      by = c("Strategy", "Constraint")
    )
  }

  constraint_evaluation <- rbindlist(constraint_results)
  stopifnot(nrow(constraint_evaluation) == 25L)
  write_table(constraint_evaluation, "18_AlternativeHedgeConstraintSensitivity")

  announce("Alternative hedge constraints evaluated.")


################################################################################
# 12. DAYLIGHT SAVING TIME
################################################################################

################################################################################
# 12.1 Inclusion of Adjusted Delivery Hours
################################################################################

  dst_forecast_results <- list()

  # The main comparison excludes hours adjusted for daylight saving time.
  # Include those hours here to measure their influence.
  for (sample in c("ObservedOnly", "RegularGrid")) {
    a <- if (sample == "ObservedOnly") {
      benchmark_forecasts[BacktestEligible == TRUE]
    } else {
      benchmark_forecasts
    }
    result <- a[,
      .(
        Observations = .N,
        RMSE = sqrt(mean((RealizedSpread - PredictiveMean)^2)),
        MAE = mean(abs(RealizedSpread - PredictiveMean)),
        CRPS = mean(CRPS)
      ),
      by = Benchmark
    ]
    result[, Sample := sample]
    dst_forecast_results[[sample]] <- result
  }

  dst_forecast_evaluation <- rbindlist(dst_forecast_results)
  dst_hedge_results <- list()

  for (sample in c("ObservedOnly", "RegularGrid")) {
    a <- copy(original_hedges)
    if (sample == "RegularGrid") {
      a[, BacktestEligible := TRUE]
    }
    result <- hedge_performance(a, "Strategy")
    result[, Sample := sample]
    dst_hedge_results[[sample]] <- result
  }

  dst_hedge_evaluation <- rbindlist(dst_hedge_results)
  write_table(dst_forecast_evaluation, "19_DSTForecastEvaluationSensitivity")
  write_table(dst_hedge_evaluation, "20_DSTHedgeEvaluationSensitivity")

  announce("DST evaluation sensitivity completed.")


################################################################################
# 13. GAS COPULA SPECIFICATIONS
################################################################################

################################################################################
# 13.1 Model Selection and Numerical Sensitivity
################################################################################

  # Use the saved dependence forecasts for each selection rule.
  gas_selection_sensitivity <- original_route_hedging[
    Framework == "BIC" &
      Scheme == "Fixed" &
      Dimension == 2L &
      EvaluationBasis == "CommonBICFixed" &
      Route %in% c("FinalBIC", "StaticBIC", "CoreBIC", "RelaxedBIC", "GASOnlyBIC")
  ]
  write_table(gas_selection_sensitivity, "21_GASSelectionHedgeSensitivity")
  write_table(original_gas_recovery, "22_GASNumericalRecoverySensitivity")
  gas_inference_sensitivity <- original_inference[
    grepl("GAS", paste(Comparison, ComparisonFamily), ignore.case = TRUE)
  ]
  write_table(gas_inference_sensitivity, "23_OriginalGASStatisticalSensitivity")
  write_table(
    original_inference_sensitivity,
    "24_OriginalBootstrapBlockLengthSensitivity"
  )
  write_table(original_joint_calibration, "25_OriginalJointVaRESCalibration")

  announce("Original GAS and calibration sensitivity recovered.")


################################################################################
# 14. BOOTSTRAP INFERENCE
################################################################################

################################################################################
# 14.1 Daily Loss Differences
################################################################################

  daily_loss_differentials[, Date := as.Date(Date)]
  setorder(daily_loss_differentials, SeriesID, Date)
  series_ids <- sort(unique(daily_loss_differentials$SeriesID))
  stopifnot(length(series_ids) == n_registered)

  series_date_audit <- daily_loss_differentials[,
    .(Days = .N, CorrectDates = identical(Date, forecast_dates)),
    by = SeriesID
  ]
  stopifnot(all(series_date_audit$Days == 310L), all(series_date_audit$CorrectDates))
  loss_matrix <- matrix(
    daily_loss_differentials$LossImprovement,
    nrow = n_test,
    ncol = length(series_ids)
  )
  colnames(loss_matrix) <- as.character(series_ids)
  finite_columns <- colSums(!is.finite(loss_matrix)) == 0L
  finite_matrix <- loss_matrix[, finite_columns, drop = FALSE]
  finite_ids <- series_ids[finite_columns]
  original_means <- colMeans(finite_matrix)
  constant_columns <- apply(
    finite_matrix,
    2L,
    function(x) {
      max(x) == min(x)
    }
  )
  zero_columns <- constant_columns & original_means == 0
  active_columns <- !constant_columns
  active_matrix <- finite_matrix[, active_columns, drop = FALSE]
  active_ids <- finite_ids[active_columns]
  active_means <- original_means[active_columns]
  stopifnot(all(is.finite(active_matrix)))

################################################################################
# 14.2 Expected Weights for Overlapping Blocks
################################################################################

  # Endpoint dates occur in fewer overlapping blocks. Account for the
  # short final block when centring the bootstrap distribution.
  expected_block_counts <- function(n, L) {
    number_starts <- n - L + 1L
    full_blocks <- n %/% L
    remainder <- n %% L
    expected <- numeric(n)
    for (s in seq_len(number_starts)) {
      full_index <- seq.int(s, length.out = L)
      expected[full_index] <- expected[full_index] + full_blocks / number_starts
      if (remainder > 0L) {
        partial_index <- seq.int(s, length.out = remainder)
        expected[partial_index] <- expected[partial_index] + 1 / number_starts
      }
    }
    stopifnot(abs(sum(expected) - n) <= 1e-8)
    expected
  }

  make_bootstrap_counts <- function(n, L, B) {
    blocks_required <- ceiling(n / L)
    result <- matrix(0L, nrow = n, ncol = B)
    for (b in seq_len(B)) {
      starts <- sample.int(n - L + 1L, blocks_required, replace = TRUE)
      index <- as.vector(outer(0:(L - 1L), starts, "+"))
      index <- index[seq_len(n)]
      result[, b] <- tabulate(index, nbins = n)
    }
    stopifnot(all(colSums(result) == n))
    result
  }

  expected_counts <- expected_block_counts(n_test, settings$BootstrapBlockLength)
  expected_means <- as.numeric(crossprod(expected_counts, active_matrix)) / n_test
  centered_matrix <- sweep(active_matrix, 2L, expected_means, "-")

################################################################################
# 14.3 Seven-Day Bootstrap with 49,999 Replications
################################################################################

  # Resample whole dates to keep all markets, hours and forecasts together.
  if (file.exists(bootstrap_cache)) {
    high_bootstrap_result <- readRDS(bootstrap_cache)
    stopifnot(
      identical(high_bootstrap_result$ManifestMD5, manifest_hash),
      identical(high_bootstrap_result$ActiveSeriesIDs, active_ids),
      high_bootstrap_result$Replications == settings$BootstrapReplications
    )
    announce("Higher-replication bootstrap recovered from cache.")
  } else {
    set.seed(settings$Seed + 17001L)
    remaining <- settings$BootstrapReplications
    exceedances <- numeric(length(active_ids))
    sum_boot <- numeric(length(active_ids))
    sum_boot2 <- numeric(length(active_ids))
    completed <- 0L
    bootstrap_started <- Sys.time()
    while (remaining > 0L) {
      batch_size <- min(settings$BootstrapBatchSize, remaining)
      counts <- make_bootstrap_counts(
        n = n_test,
        L = settings$BootstrapBlockLength,
        B = batch_size
      )
      boot <- crossprod(counts, centered_matrix) / n_test
      stopifnot(
        nrow(boot) == batch_size,
        ncol(boot) == length(active_ids),
        all(is.finite(boot))
      )
      threshold_matrix <- matrix(
        abs(active_means),
        nrow = batch_size,
        ncol = length(active_ids),
        byrow = TRUE
      )
      exceedances <- exceedances + colSums(abs(boot) >= threshold_matrix)
      sum_boot <- sum_boot + colSums(boot)
      sum_boot2 <- sum_boot2 + colSums(boot^2)
      completed <- completed + batch_size
      remaining <- remaining - batch_size
      cat(
        sprintf(
          paste0("High-replication bootstrap: ", "%05d/%05d | %.1f%% completed\n"),
          completed,
          settings$BootstrapReplications,
          100 * completed / settings$BootstrapReplications
        )
      )
      flush.console()
      rm(counts, boot, threshold_matrix)
      invisible(gc())
    }
    stopifnot(
      completed == settings$BootstrapReplications,
      all(exceedances >= 0),
      all(exceedances <= completed)
    )
    bootstrap_variance <- (sum_boot2 - sum_boot^2 / completed) / (completed - 1)
    high_bootstrap_result <- list(
      ManifestMD5 = manifest_hash,
      ActiveSeriesIDs = active_ids,
      Replications = completed,
      Exceedances = exceedances,
      BootstrapPValue = (1 + exceedances) / (completed + 1),
      BootstrapSE = sqrt(pmax(0, bootstrap_variance)),
      RuntimeSeconds =
        as.numeric(difftime(Sys.time(), bootstrap_started, units = "secs"))
    )
    save_new(high_bootstrap_result, bootstrap_cache)
  }

################################################################################
# 14.4 Matching Results to the Original Tests
################################################################################

  high_bootstrap_table <- data.table(
    SeriesID = series_ids,
    HighReplicationBootstrapPValue = NA_real_,
    HighReplicationBootstrapSE = NA_real_,
    BootstrapStatus = "Unavailable"
  )
  high_bootstrap_table[
    SeriesID %in% finite_ids[zero_columns],
    `:=`(
      HighReplicationBootstrapPValue = 1,
      HighReplicationBootstrapSE = 0,
      BootstrapStatus = "IdenticalLossPaths"
    )
  ]
  high_bootstrap_active <- data.table(
    SeriesID = high_bootstrap_result$ActiveSeriesIDs,
    PValue = high_bootstrap_result$BootstrapPValue,
    SE = high_bootstrap_result$BootstrapSE
  )

  high_bootstrap_table[
    high_bootstrap_active,
    on = "SeriesID",
    `:=`(
      HighReplicationBootstrapPValue = i.PValue,
      HighReplicationBootstrapSE = i.SE,
      BootstrapStatus = "Calculated"
    )
  ]

  high_bootstrap_table <- merge(
    original_inference[,
      .(
        SeriesID,
        Domain,
        ComparisonFamily,
        Comparison,
        Metric,
        Framework, Scheme, Exposure, TailProbability,
        MultiplicityFamily,
        MeanImprovement,
        BootstrapPValue,
        BootstrapPValueHolm,
        BootstrapPValueDomainHolm
      )
    ],
    high_bootstrap_table,
    by = "SeriesID",
    all.x = TRUE
  )

  stopifnot(nrow(high_bootstrap_table) == n_registered)

  high_bootstrap_table[,
    HighReplicationFamilyHolm := adjust_holm(HighReplicationBootstrapPValue),
    by = MultiplicityFamily
  ]

  high_bootstrap_table[,
    HighReplicationDomainHolm := adjust_holm(HighReplicationBootstrapPValue),
    by = Domain
  ]

  high_bootstrap_table[,
    NominalSignificanceChanged := (BootstrapPValue < 0.05) !=
      (HighReplicationBootstrapPValue < 0.05)
  ]

  high_bootstrap_table[,
    FamilyHolmSignificanceChanged := (BootstrapPValueHolm < 0.05) !=
      (HighReplicationFamilyHolm < 0.05)
  ]

  write_table(high_bootstrap_table, "26_HighReplicationBootstrapInference")

################################################################################
# 14.5 Rejection Rates and Holm Adjustments
################################################################################

  high_bootstrap_summary <- high_bootstrap_table[,
    .(
      RegisteredTests = .N,
      AvailableTests = sum(is.finite(HighReplicationBootstrapPValue)),
      OriginalNominalRejections = sum(BootstrapPValue < 0.05, na.rm = TRUE),
      HighReplicationNominalRejections =
        sum(HighReplicationBootstrapPValue < 0.05, na.rm = TRUE),
      OriginalFamilyHolmRejections = sum(BootstrapPValueHolm < 0.05, na.rm = TRUE),
      HighReplicationFamilyHolmRejections =
        sum(HighReplicationFamilyHolm < 0.05, na.rm = TRUE),
      OriginalDomainHolmRejections =
        sum(BootstrapPValueDomainHolm < 0.05, na.rm = TRUE),
      HighReplicationDomainHolmRejections =
        sum(HighReplicationDomainHolm < 0.05, na.rm = TRUE),
      ChangedNominalDecisions = sum(NominalSignificanceChanged, na.rm = TRUE),
      ChangedFamilyHolmDecisions = sum(FamilyHolmSignificanceChanged, na.rm = TRUE)
    ),
    by = Domain
  ]

  high_replication_headlines <- merge(
    original_headline[,
      .(SeriesID, Domain, Comparison, Metric, TailProbability, Exposure)
    ],
    high_bootstrap_table[,
      .(
        SeriesID,
        MeanImprovement,
        BootstrapPValue,
        BootstrapPValueHolm,
        BootstrapPValueDomainHolm,
        HighReplicationBootstrapPValue,
        HighReplicationFamilyHolm,
        HighReplicationDomainHolm
      )
    ],
    by = "SeriesID"
  )

  stopifnot(nrow(high_replication_headlines) == 12L)
  write_table(high_bootstrap_summary, "27_HighReplicationBootstrapSummary")
  write_table(high_replication_headlines, "28_HighReplicationHeadlineResults")

  cat("\nHIGH-REPLICATION BOOTSTRAP SUMMARY\n")
  print(high_bootstrap_summary)

  cat("\nHIGH-REPLICATION HEADLINE RESULTS\n")

  print(
    high_replication_headlines[,
      .(
        Domain,
        Comparison,
        TailProbability,
        BootstrapPValue,
        HighReplicationBootstrapPValue,
        HighReplicationFamilyHolm,
        HighReplicationDomainHolm
      )
    ],
    nrows = 100L
  )

  rm(loss_matrix, finite_matrix, active_matrix, centered_matrix)
  invisible(gc())

  announce("Higher-replication bootstrap completed.")

################################################################################
# 14.6 Weekly Comparisons and Influential Dates
################################################################################

  weekly_tests <- high_bootstrap_table[SeriesID %in% weekly_highlights$SeriesID]
  risk_tests <- high_bootstrap_table[SeriesID %in% risk_refits$SeriesID]
  stopifnot(nrow(weekly_tests) == nrow(weekly_highlights), nrow(risk_tests) == 36L)
  weekly_tests[, Direction := 1L]
  ix <- match(risk_tests$Comparison, risk_links$Original)
  stopifnot(!anyNA(ix), all(risk_links$Direction[ix] %in% c(-1L, 1L)))
  risk_tests[, Direction := as.integer(risk_links$Direction[ix])]
  risk_tests[, Comparison := risk_links$Weekly[ix]]
  risk_tests[, MeanImprovement := Direction * MeanImprovement]
  assert_numeric_equal(
    risk_tests$MeanImprovement,
    risk_refits$MeanImprovement[match(risk_tests$SeriesID, risk_refits$SeriesID)],
    "Direction of the weekly risk comparisons"
  )
  weekly_tests <- rbindlist(list(weekly_tests, risk_tests), use.names = TRUE)
  stopifnot(!anyDuplicated(weekly_tests$SeriesID))
  weekly_dates <- daily_loss_differentials[
    SeriesID %in% weekly_tests$SeriesID, .(SeriesID, Date, LossImprovement)
  ]
  weekly_dates[, Gain := LossImprovement * weekly_tests$Direction[
    match(SeriesID, weekly_tests$SeriesID)
  ]]

  weekly_stability <- weekly_dates[, {
    idx <- order(-abs(Gain), Date, na.last = TRUE)
    available <- all(is.finite(Gain))
    .(
      Days = .N, Available = available,
      OriginalMean = if (available) mean(Gain) else NA_real_,
      JanJun = if (available) mean(Gain[Date < as.Date("2026-07-01")]) else NA_real_,
      JulNov06 = if (available) mean(Gain[Date >= as.Date("2026-07-01")]) else NA_real_,
      LargestAbsoluteDay = if (available) Date[idx[1L]] else as.Date(NA),
      WithoutLargestDay = if (available) mean(Gain[-idx[1L]]) else NA_real_,
      WithoutLargestFive = if (available) mean(Gain[-idx[1:5]]) else NA_real_
    )
  }, by = SeriesID]

  weekly_stability <- merge(weekly_tests, weekly_stability, by = "SeriesID")
  assert_numeric_equal(
    weekly_stability[Available == TRUE, OriginalMean],
    weekly_stability[Available == TRUE, MeanImprovement],
    "Weekly daily loss means"
  )
  write_table(weekly_tests, "46_WeeklyHighReplicationTests")
  write_table(weekly_stability, "47_WeeklyGainStability")

################################################################################
# 14.7 Daily VaR and ES Residuals from Script 14
################################################################################

  recover_residuals <- function() {
    risk <- readRDS(source_paths[["RiskManagement"]])
    validate_calendar(risk, "Script 14 V2")
    stopifnot(
      identical(risk$Settings$Version, "14_RiskManagement_Weekly365_V2"),
      identical(risk$RiskInferenceInputsMD5, source_hashes[["RiskInference"]])
    )
    records <- as.data.table(risk$RiskRecords)
    stopifnot(
      nrow(records) == 48L * 37190L,
      !anyDuplicated(records, by = c("PairID", "Date", "Benchmark", "Exposure", "TailProbability")),
      all(records$StrictHit == as.integer(records$Loss > records$VaR)),
      all(records$StrictHit <= records$RandomizedHit),
      all(records$RandomizedHit <= as.integer(records$Loss >= records$VaR))
    )
    daily <- records[, .(
      N = .N,
      Strict = mean(Loss > VaR),
      Randomized = mean(RandomizedHit),
      Ties = sum(Loss == VaR),
      VaRGap = mean(RandomizedHit) - TailProbability[1L],
      ESGap = mean(ES - VaR - pmax(Loss - VaR, 0) / TailProbability[1L])
    ), by = .(Benchmark, Exposure, TailProbability, Date)]
    rm(records, risk)
    invisible(gc())
    inputs <- readRDS(source_paths[["RiskInference"]])
    other <- as.data.table(inputs$DailyRiskCalibration)
    daily[, Date := as.Date(Date)]
    other[, Date := as.Date(Date)]
    joins <- c("Benchmark", "Exposure", "TailProbability", "Date")
    stopifnot(!anyDuplicated(other, by = joins))
    daily <- merge(daily, other, by = joins, all = TRUE)
    stopifnot(
      nrow(daily) == 48L * n_test,
      all(daily$N == daily$EligibleObservations),
      sum(daily$N) == 48L * 37190L
    )
    assert_numeric_equal(daily$VaRGap, daily$DailyVaRResidual, "Daily VaR residuals")
    assert_numeric_equal(daily$ESGap, daily$DailyESResidual, "Daily ES residuals")
    assert_numeric_equal(daily$Strict, daily$DailyStrictViolationFrequency, "Strict hits")
    assert_numeric_equal(daily$Randomized, daily$DailyRandomizedViolationFrequency, "Randomized hits")
    daily
  }

  calibration_daily <- recover_residuals()

  calibration_profile <- calibration_daily[, {
    stopifnot(identical(as.Date(Date), forecast_dates), sum(N) == 37190L)
    index <- order(-abs(ESGap), Date)
    .(
      Days = .N, Observations = sum(N), VaRTies = sum(Ties),
      StrictPct = 100 * mean(Strict), RandomizedPct = 100 * mean(Randomized),
      VaRGapPP = 100 * mean(VaRGap), MeanESResidual = mean(ESGap),
      ESJanJun = mean(ESGap[Date < as.Date("2026-07-01")]),
      ESJulNov06 = mean(ESGap[Date >= as.Date("2026-07-01")]),
      LargestAbsoluteESDay = Date[index[1L]],
      ESWithoutLargestDay = mean(ESGap[-index[1L]]),
      ESWithoutLargestFive = mean(ESGap[-index[1:5]])
    )
  }, by = .(Benchmark, Exposure, TailProbability)]

  write_table(calibration_profile, "48_WeeklyCalibrationProfile")

################################################################################
# 14.8 Joint Calibration Tests
################################################################################

  # Check the original joint calibration results before increasing the
  # number of replications for the seven-day bootstrap.
  joint_check <- function(x, counts, exact_center = NULL) {
    observed <- colMeans(x)
    means <- crossprod(counts, x) / nrow(x)
    center <- if (is.null(exact_center)) colMeans(means) else
      as.numeric(crossprod(exact_center, x)) / nrow(x)
    z <- sweep(means, 2L, center, "-")
    p_value <- function(values, target) (1 + sum(values >= target)) / (length(values) + 1)
    scales <- apply(z, 2L, sd)
    ok <- is.finite(scales) & scales > 0
    rho <- if (all(ok)) cor(z[, 1L], z[, 2L]) else NA_real_
    status <- if (!all(ok)) "DegenerateCovariance" else if (1 - abs(rho) <= 1e-9)
      "SingularCovariance" else "Calculated"
    statistic <- p <- NA_real_
    if (status == "Calculated") {
      distance <- function(v, e) {
        a <- v / scales[1L]
        b <- e / scales[2L]
        (a^2 - 2 * rho * a * b + b^2) / (1 - rho^2)
      }
      statistic <- distance(observed[1L], observed[2L])
      p <- p_value(distance(z[, 1L], z[, 2L]), statistic)
    }
    list(
      CheckStatus = status, Statistic = statistic, JointP = p,
      VaRP = if (ok[1L]) p_value(abs(z[, 1L]), abs(observed[1L])) else NA_real_,
      ESP = if (ok[2L]) p_value(abs(z[, 2L]), abs(observed[2L])) else NA_real_,
      VaRMean = observed[1L], ESMean = observed[2L]
    )
  }

  test_calibration <- function(weights, L, center = NULL) {
    stopifnot(nrow(weights) == n_test, all(colSums(weights) == n_test))
    result <- calibration_daily[
      , joint_check(cbind(VaRGap, ESGap), weights, center),
      by = .(Benchmark, Exposure, TailProbability)
    ]
    result[, BlockLength := as.integer(L)]
    stopifnot(nrow(result) == 48L)
    result[, `:=`(
      JointHolm = adjust_holm(JointP),
      VaRHolm = adjust_holm(VaRP),
      ESHolm = adjust_holm(ESP)
    ), by = .(Exposure, TailProbability)]
    result
  }

  check_results <- rbindlist(lapply(names(original_counts), function(k) {
    test_calibration(original_counts[[k]], k)
  }))
  calibration_check <- merge(
    original_joint_calibration, check_results, all = TRUE,
    by = c("Benchmark", "Exposure", "TailProbability", "BlockLength")
  )
  stopifnot(
    nrow(calibration_check) == 144L,
    all(calibration_check$Status == calibration_check$CheckStatus)
  )

  for (pair in list(
    c("JointStatistic", "Statistic"), c("JointBootstrapPValue", "JointP"),
    c("JointBootstrapPValueHolm", "JointHolm"), c("MeanVaRResidual", "VaRMean"),
    c("MeanESResidual", "ESMean")
  )) {
    left <- calibration_check[[pair[1L]]]
    right <- calibration_check[[pair[2L]]]
    stopifnot(identical(is.finite(left), is.finite(right)))
    valid <- is.finite(left)
    if (any(valid)) assert_numeric_equal(left[valid], right[valid], pair[1L])
  }

  write_table(calibration_check, "49_JointCalibrationReproduction")
  set.seed(settings$Seed + 17001L)
  high_counts <- make_bootstrap_counts(n_test, settings$BootstrapBlockLength,
                                       settings$BootstrapReplications)
  calibration_high <- test_calibration(
    high_counts, settings$BootstrapBlockLength, expected_counts
  )

  rm(high_counts, original_counts, check_results)
  invisible(gc())
  calibration_high <- merge(calibration_high, calibration_profile,
                            by = c("Benchmark", "Exposure", "TailProbability"))
  stopifnot(nrow(calibration_high) == 48L)
  write_table(calibration_high, "50_HighReplicationJointAndComponentChecks")

  announce("Hourly risk residuals and all 144 Script 16 joint test records reconciled.")


################################################################################
# 15. ORIGINAL SIMULATION INPUTS
################################################################################

  dependence <- readRDS(source_paths[["DependenceForecasting"]])
  stopifnot(
    isTRUE(dependence$DependenceForecastingCompleted),
    isTRUE(dependence$SimulationInputsCompleted)
  )
  bivariate_parameters <- dependence$BivariateParameterStore
  multivariate_parameters <- dependence$MultivariateParameterStore
  dependence_route_map <- copy(as.data.table(dependence$RouteMap))
  stopifnot(!is.null(bivariate_parameters), !is.null(multivariate_parameters))
  stopifnot(identical(as.data.frame(dependence$WeeklySchedule), weekly_schedule))

  rm(dependence)
  invisible(gc())

################################################################################
# 15.1 Saved Predictive Distributions
################################################################################

  simulation <- readRDS(source_paths[["PredictiveSimulation"]])
  stopifnot(
    isTRUE(simulation$PredictiveSimulationCompleted),
    isTRUE(simulation$NumericalValidationCompleted)
  )
  simulation_fields <- c(
    "ForecastID", "Framework", "Scheme", "Dimension", "PairID", "Pair",
    "PH", "Date", "RealizedSpread", "SimulatedCovariance", "SimulatedCorrelation",
    "HedgeRatio", "HedgeRatioRaw", "HedgeRatioConstrained", "CRPS",
    "Q05", "Q95", "Q01", "Q99", "ES05Lower", "ES95Upper", "ES01Lower", "ES99Upper",
    "PredictiveMean", "PredictiveVariance", "SimulatedMean", "SimulatedVariance"
  )
  simulation_fields <- intersect(simulation_fields, names(simulation$Forecasts))
  simulation_forecasts <- as.data.table(
    setNames(lapply(simulation_fields, function(field) simulation$Forecasts[[field]]),
             simulation_fields)
  )
  simulation_route_map <- copy(as.data.table(simulation$RouteMap))
  simulation_forecasts[, Date := as.Date(Date)]
  simulation_forecasts[, PH := normalize_ph(PH)]

  require_fields(
    simulation_forecasts,
    c(
      "ForecastID",
      "Framework",
      "Scheme",
      "Dimension",
      "PairID",
      "Pair",
      "PH",
      "Date",
      "RealizedSpread",
      "SimulatedCovariance",
      "SimulatedCorrelation",
      "HedgeRatio",
      "HedgeRatioRaw",
      "HedgeRatioConstrained",
      "CRPS",
      "Q05",
      "Q95",
      "Q01",
      "Q99",
      "ES05Lower",
      "ES95Upper",
      "ES01Lower",
      "ES99Upper"
    ),
    "Original simulation forecasts"
  )

  stopifnot(nrow(simulation_forecasts) == 1249920L)
  stopifnot(
    identical(as.data.frame(simulation$WeeklySchedule), weekly_schedule),
    identical(simulation$GASStatesResetAtWeeklyRefit, FALSE),
    isTRUE(simulation$PreUpdateDependenceParametersUsed)
  )

  rm(simulation)
  invisible(gc())

################################################################################
# 15.2 Bivariate and Six-Market Forecasts
################################################################################

  simulation_specs <- data.table(
    Strategy = c(
      "BivariateFinalFixed", "BivariateStaticFixed", "MultivariateFinalFixed",
      "BivariateFinalAdaptive", "BivariateStaticAdaptive", "MultivariateFinalAdaptive"
    ),
    Framework = "BIC",
    Scheme = rep(c("Fixed", "Adaptive"), each = 3L),
    Dimension = rep(c(2L, 2L, 6L), 2L),
    Route = rep(c("FinalBIC", "StaticBIC", "FinalBIC"), 2L)
  )

  n_strategies <- nrow(simulation_specs)
  simulation_route_list <- list()

  for (i in seq_len(nrow(simulation_specs))) {
    spec <- simulation_specs[i]
    ids <- simulation_route_map[
      Framework == spec$Framework &
        Scheme == spec$Scheme & Dimension == spec$Dimension & Route == spec$Route,
      unique(ForecastID)
    ]
    a <- copy(simulation_forecasts[ForecastID %in% ids])
    stopifnot(
      nrow(a) == 37200L,
      uniqueN(a$PairID) == 120L,
      !anyDuplicated(a[, .(PairID, Date)])
    )
    a[, Strategy := spec$Strategy]
    simulation_route_list[[i]] <- a
  }

  simulation_routes <- rbindlist(simulation_route_list, fill = TRUE)

  rm(simulation_route_list, simulation_forecasts)
  invisible(gc())


################################################################################
# 16. MONTE CARLO SAMPLE
################################################################################

################################################################################
# 16.1 Regular and Flagged Observations
################################################################################

  regular_indices <- unique(
    round(seq(from = 1, to = n_test, length.out = settings$RegularSimulationDates))
  )

  regular_dates <- forecast_dates[regular_indices]
  regular_keys <- CJ(PairID = pair_ids, Date = regular_dates)
  regular_keys[, RegularSample := TRUE]
  require_fields(
    mc_candidates,
    c("PairID", "Date"),
    "Original Monte Carlo sensitivity candidates"
  )
  flagged_keys <- unique(mc_candidates[, .(PairID, Date = as.Date(Date))])
  flagged_keys <- flagged_keys[PairID %in% pair_ids & Date %in% forecast_dates]
  flagged_keys[, FlaggedSample := TRUE]

################################################################################
# 16.2 Common Sample Across Models
################################################################################

  # Keep both sample indicators when a flagged observation also falls on a
  # regular date. Simulate each market pair, hour and date once per model.
  simulation_keys <- merge(
    regular_keys,
    flagged_keys,
    by = c("PairID", "Date"),
    all = TRUE
  )

  simulation_keys[is.na(RegularSample), RegularSample := FALSE]
  simulation_keys[is.na(FlaggedSample), FlaggedSample := FALSE]

  simulation_keys <- merge(
    simulation_keys,
    common_exposure[, .(PairID, Date, BacktestEligible)],
    by = c("PairID", "Date"),
    all.x = TRUE
  )

  stopifnot(!anyNA(simulation_keys$BacktestEligible))
  simulation_keys <- simulation_keys[BacktestEligible == TRUE]
  simulation_keys[, BacktestEligible := NULL]

  simulation_targets <- merge(
    simulation_routes,
    simulation_keys,
    by = c("PairID", "Date")
  )
  setorder(simulation_targets, PairID, Date, Strategy)
  simulation_target_audit <- simulation_targets[,
    .(Strategies = .N),
    by = .(PairID, Date)
  ]
  stopifnot(
    all(simulation_target_audit$Strategies == n_strategies),
    nrow(simulation_targets) == n_strategies * nrow(simulation_keys)
  )
  simulation_targets[, TargetID := .I]
  write_table(simulation_keys, "29_HighPrecisionSimulationSample")

  write_table(
    simulation_targets[,
      .(TargetID, ForecastID, Strategy, PairID, Date, RegularSample, FlaggedSample)
    ],
    "30_HighPrecisionSimulationTargetRegistry"
  )

  cat(
    "\nRegular simulation pair-hour-date combinations:",
    sum(simulation_keys$RegularSample),
    "\n"
  )
  cat(
    "Flagged simulation pair-hour-date combinations:",
    sum(simulation_keys$FlaggedSample),
    "\n"
  )
  cat("Unique matched pair-hour-date combinations:", nrow(simulation_keys), "\n")
  cat("Total model-date simulation targets:", nrow(simulation_targets), "\n")

  cat(
    "Total planned high-precision scenario draws:",
    format(
      nrow(simulation_targets) *
        settings$HighPrecisionDraws * settings$IndependentSimulationBatches,
      scientific = FALSE,
      big.mark = ","
    ),
    "\n"
  )


################################################################################
# 17. CONDITIONAL SIMULATION
################################################################################

################################################################################
# 17.1 Marginal Quantile Functions
################################################################################

  marginal_quantile <- function(u, record) {
    u <- clip_pit(u)
    distribution <- as.character(record$Distribution)
    shape <- if (length(record$Shape) == 1L && is.finite(record$Shape)) {
      record$Shape
    } else {
      8
    }
    skew <- if (length(record$Skew) == 1L && is.finite(record$Skew)) {
      record$Skew
    } else {
      1
    }
    result <- rugarch::qdist(
      distribution = distribution,
      p = u,
      mu = record$ConditionalMean,
      sigma = record$ConditionalSigma,
      shape = shape,
      skew = skew
    )
    stopifnot(all(is.finite(result)))
    result
  }

################################################################################
# 17.2 Pairwise Copula Parameters
################################################################################

  recover_copula_parameters <- function(target) {
    id <- as.character(target$ForecastID)
    date <- as.Date(target$Date)
    if (target$Dimension == 2L) {
      model <- bivariate_parameters[[id]]
      if (is.null(model)) {
        stop("Missing bivariate parameter path: ", id)
      }
      require_fields(model, c("Dates", "FamilyCode", "Par", "Markets"), id)
      index <- match(date, as.Date(model$Dates))
      stopifnot(!is.na(index))
      family <- as.integer(model$FamilyCode)
      par <- model$Par[index]
      par2 <- if (family %in% c(2L, 7L, 17L, 27L, 37L)) {
        stopifnot(length(model$Par2) == length(model$Dates))
        model$Par2[index]
      } else {
        0
      }
      markets <- as.character(model$Markets)
      stopifnot(
        length(markets) == 2L,
        markets[2L] == "DE",
        markets[1L] == sub("_DE_PH.*$", "", target$PairID)
      )
      if (family == 0L) {
        par <- 0
        par2 <- 0
      }
      stopifnot(is.finite(par), is.finite(par2))
      return(
        list(
          Family = family,
          Par = par,
          Par2 = par2,
          Markets = markets,
          ExtractedMultivariateMargin = FALSE
        )
      )
    }
    model <- multivariate_parameters[[id]]
    if (is.null(model)) {
      stop("Missing multivariate parameter path: ", id)
    }
    require_fields(model, c("FamilyCode", "Markets", "R", "Nu"), id)
    markets <- as.character(model$Markets)
    local <- sub("_DE_PH.*$", "", target$PairID)
    i <- match(local, markets)
    j <- match("DE", markets)
    stopifnot(!is.na(i), !is.na(j))
    R <- as.matrix(model$R)
    stopifnot(nrow(R) == length(markets), ncol(R) == length(markets))
    family <- as.integer(model$FamilyCode)
    stopifnot(family %in% c(0L, 1L, 2L))
    rho <- if (family == 0L) {
      0
    } else {
      R[i, j]
    }
    nu <- if (family == 2L) {
      as.numeric(model$Nu)
    } else {
      0
    }
    stopifnot(
      is.finite(rho),
      abs(rho) < 1,
      is.finite(nu)
    )
    list(
      Family = family,
      Par = rho,
      Par2 = nu,
      Markets = c(local, "DE"),
      ExtractedMultivariateMargin = TRUE
    )
  }

################################################################################
# 17.3 Dependent Uniform Draws
################################################################################

  # For the six-market model, use the bivariate margin for the local zone
  # and Germany-Luxembourg.
  simulate_pair_uniforms <- function(u1, u2, family, par, par2) {
    u1 <- clip_pit(u1)
    u2 <- clip_pit(u2)
    if (family == 0L) {
      result <- cbind(u1, u2)
    } else if (family == 1L) {
      z1 <- qnorm(u1)
      z2 <- par * z1 + sqrt(1 - par^2) * qnorm(u2)
      result <- cbind(u1, pnorm(z2))
    } else if (family == 2L) {
      stopifnot(par2 > 2, abs(par) < 1)
      z1 <- qt(u1, df = par2)
      conditional_scale <- sqrt((par2 + z1^2) * (1 - par^2) / (par2 + 1))
      z2 <- par * z1 + conditional_scale * qt(u2, df = par2 + 1)
      result <- cbind(u1, pt(z2, df = par2))
    } else {
      conditional_u2 <- VineCopula::BiCopHinv1(
        u1 = u1,
        u2 = u2,
        family = family,
        par = par,
        par2 = par2,
        check.pars = FALSE
      )
      result <- cbind(u1, conditional_u2)
    }
    stopifnot(
      all(is.finite(result)),
      all(result >= 0),
      all(result <= 1)
    )
    result
  }

################################################################################
# 17.4 Numerical Checks by Copula Family
################################################################################

  set.seed(settings$Seed + 17002L)
  unit_u1 <- runif(10000L)
  unit_u2 <- runif(10000L)
  unit_independence <- simulate_pair_uniforms(unit_u1, unit_u2, 0L, 0, 0)
  stopifnot(max(abs(unit_independence[, 1L] - clip_pit(unit_u1))) <= 1e-12)

  for (family in c(1L, 2L, 3L, 4L)) {
    par <- if (family %in% c(1L, 2L)) {
      0.5
    } else {
      2
    }
    par2 <- if (family == 2L) {
      6
    } else {
      0
    }
    U <- simulate_pair_uniforms(unit_u1, unit_u2, family, par, par2)
    reconstructed <- VineCopula::BiCopHfunc1(
      u1 = U[, 1L],
      u2 = U[, 2L],
      family = family,
      par = par,
      par2 = par2,
      check.pars = FALSE
    )
    stopifnot(max(abs(reconstructed - unit_u2)) <= 1e-5)
  }

  announce("Conditional copula simulation unit tests: PASSED")

################################################################################
# 17.5 Simulated Moments, Quantiles and Tail Losses
################################################################################

  simulation_statistics <- function(
      A,
      DE,
      realized_spread,
      variance_a,
      variance_de,
      analytic_mean
  ) {
    stopifnot(
      length(A) == length(DE),
      all(is.finite(A)),
      all(is.finite(DE)),
      variance_a > 0,
      variance_de > 0
    )
    spread <- A - DE
    sample_variance_a <- var(A)
    sample_variance_de <- var(DE)
    sample_covariance <- cov(A, DE)
    sample_correlation <- cor(A, DE)
    stopifnot(
      sample_variance_a > 0,
      sample_variance_de > 0,
      is.finite(sample_correlation),
      abs(sample_correlation) <= 1 + 1e-10
    )
    adjusted_covariance <- sample_correlation * sqrt(variance_a) * sqrt(variance_de)
    raw_hedge <- sample_covariance / sample_variance_de
    adjusted_hedge <- adjusted_covariance / variance_de
    constrained_hedge <- constrain_hedge(adjusted_hedge)
    centered_a <- A - mean(A)
    centered_de <- DE - mean(DE)
    influence_a <- max(centered_a^2) / sum(centered_a^2)
    influence_de <- max(centered_de^2) / sum(centered_de^2)
    sorted_spread <- sort(spread, method = "quick")
    quantiles <- quantile_sorted(sorted_spread, c(0.01, 0.05, 0.95, 0.99))
    forecast_variance <- variance_a + variance_de - 2 * adjusted_covariance
    stopifnot(
      is.finite(analytic_mean),
      forecast_variance >= -1e-7 * max(1, variance_a + variance_de)
    )
    data.table(
      Draws = length(spread),
      PredictiveMean = analytic_mean,
      PredictiveVariance = max(0, forecast_variance),
      SimulatedMean = mean(spread),
      SimulatedVariance = var(spread),
      CRPS = crps_sorted(sorted_spread, realized_spread),
      Q01 = quantiles[1L],
      Q05 = quantiles[2L],
      Q95 = quantiles[3L],
      Q99 = quantiles[4L],
      ES01Lower = es_sorted(sorted_spread, 0.01, FALSE),
      ES05Lower = es_sorted(sorted_spread, 0.05, FALSE),
      ES95Upper = es_sorted(sorted_spread, 0.05, TRUE),
      ES99Upper = es_sorted(sorted_spread, 0.01, TRUE),
      SimulatedVarianceA = sample_variance_a,
      SimulatedVarianceDE = sample_variance_de,
      SimulatedCovariance = sample_covariance,
      SimulatedCorrelation = sample_correlation,
      MomentAdjustedCovariance = adjusted_covariance,
      HedgeRatioRaw = raw_hedge,
      HedgeRatio = adjusted_hedge,
      HedgeRatioConstrained = constrained_hedge,
      VarianceRatioA = sample_variance_a / variance_a,
      VarianceRatioDE = sample_variance_de / variance_de,
      MaximumAbsolutePriceA = max(abs(A)),
      MaximumAbsolutePriceDE = max(abs(DE)),
      LargestDrawVarianceShareA = influence_a,
      LargestDrawVarianceShareDE = influence_de
    )
  }


################################################################################
# 18. HIGH-PRECISION SIMULATION
################################################################################

################################################################################
# 18.1 Marginal Forecasts by Zone, Hour and Date
################################################################################

  marginal_lookup <- marginal_records[,
    .(
      Framework,
      Scheme,
      Zone,
      PH,
      Date,
      Distribution,
      Shape,
      Skew,
      ConditionalMean,
      ConditionalSigma,
      ConditionalVariance,
      Innovation,
      RealizedPrice
    )
  ]

  setkey(marginal_lookup, Framework, Scheme, Zone, PH, Date)

  stopifnot(!anyDuplicated(marginal_lookup[, .(Framework, Scheme, Zone, PH, Date)]))

  reduce_parameter_store <- function(store, dimension, columns) {
    keys <- simulation_targets[Dimension == dimension, unique(as.character(ForecastID))]
    stopifnot(length(keys) > 0L, all(keys %in% names(store)))
    lapply(store[keys], function(model) model[intersect(columns, names(model))])
  }
  bivariate_parameters <- reduce_parameter_store(
    bivariate_parameters, 2L, c("Markets", "FamilyCode", "Dates", "Par", "Par2")
  )
  multivariate_parameters <- reduce_parameter_store(
    multivariate_parameters, 6L, c("Markets", "FamilyCode", "R", "Nu")
  )

################################################################################
# 18.2 Common Random Numbers
################################################################################

  # Use common random numbers across strategies for the same pair, hour
  # and delivery date.
  seed_keys <- unique(simulation_targets[, .(PairID, Date)])
  setorder(seed_keys, PairID, Date)
  seed_keys[, CommonSeed := settings$Seed + 170000L + .I * 10L]

  simulation_targets <- merge(simulation_targets, seed_keys, by = c("PairID", "Date"))
  setorder(simulation_targets, TargetID)
  stopifnot(identical(simulation_targets$TargetID, seq_len(nrow(simulation_targets))))

################################################################################
# 18.3 Two Independent Batches for Each Forecast
################################################################################

  # Within each batch, use the first 10,000 draws again in the 50,000-draw
  # sample. The second batch provides an independent comparison.
  simulation_task_path <- function(id) {
    file.path(simulation_cache, sprintf("Simulation_%07d.rds", id))
  }

  run_simulation_task <- function(id) {
    target <- simulation_targets[TargetID == id]
    stopifnot(nrow(target) == 1L)
    path <- simulation_task_path(id)
    if (file.exists(path)) {
      existing <- readRDS(path)
      stopifnot(
        identical(existing$ManifestMD5, manifest_hash),
        existing$TargetID == id
      )
      if (isTRUE(existing$Valid)) {
        return(data.table(
          TargetID = id, Valid = TRUE, Recovered = TRUE, Strategy = target$Strategy,
          PairID = target$PairID, Date = target$Date, Reason = existing$Reason,
          RuntimeSeconds = existing$RuntimeSeconds
        ))
      }
      stopifnot(file.rename(path, tempfile("FailedTarget_", tmpdir = dirname(path))))
    }
    started <- Sys.time()
    result <- tryCatch(
      {
        copula <- recover_copula_parameters(target)
        local <- copula$Markets[1L]
        A <- marginal_lookup[
          .(target$Framework, target$Scheme, local, target$PH, target$Date)
        ]
        DE <- marginal_lookup[
          .(target$Framework, target$Scheme, "DE", target$PH, target$Date)
        ]
        stopifnot(
          nrow(A) == 1L,
          nrow(DE) == 1L,
          is.finite(A$ConditionalMean),
          is.finite(DE$ConditionalMean),
          A$ConditionalVariance > 0,
          DE$ConditionalVariance > 0
        )
        batch_results <- list()
        counter <- 0L
        for (batch in seq_len(settings$IndependentSimulationBatches)) {
          set.seed(target$CommonSeed + batch)
          n <- settings$HighPrecisionDraws
          u1 <- runif(n)
          u2 <- runif(n)
          U <- simulate_pair_uniforms(u1, u2, copula$Family, copula$Par, copula$Par2)
          price_a <- marginal_quantile(U[, 1L], A)
          price_de <- marginal_quantile(U[, 2L], DE)
          for (
            draw_count in c(
              settings$OriginalSimulationDraws,
              settings$HighPrecisionDraws
            )
          ) {
            indices <- seq_len(draw_count)
            stats <- simulation_statistics(
              price_a[indices],
              price_de[indices],
              target$RealizedSpread,
              A$ConditionalVariance,
              DE$ConditionalVariance,
              A$ConditionalMean - DE$ConditionalMean
            )
            stats[, Batch := batch]
            stats[, TargetID := id]
            stats[, ForecastID := target$ForecastID]
            stats[, Strategy := target$Strategy]
            stats[, Framework := target$Framework]
            stats[, Scheme := target$Scheme]
            stats[, Dimension := target$Dimension]
            stats[, PairID := target$PairID]
            stats[, Pair := target$Pair]
            stats[, PH := target$PH]
            stats[, Date := target$Date]
            stats[, FamilyCode := copula$Family]
            stats[, Par := copula$Par]
            stats[, Par2 := copula$Par2]
            stats[, RegularSample := target$RegularSample]
            stats[, FlaggedSample := target$FlaggedSample]
            stats[, ExtractedMultivariateMargin := copula$ExtractedMultivariateMargin]
            stats[, RealizedSpread := target$RealizedSpread]
            stats[, UniformBoundaryFrequency :=
                    mean(
                      U[indices, ] <=
                        settings$PITEpsilon | U[indices, ] >= 1 - settings$PITEpsilon
                    )
            ]
            counter <- counter + 1L
            batch_results[[counter]] <- stats
          }
        }
        records <- rbindlist(batch_results)
        stopifnot(nrow(records) == 2L * settings$IndependentSimulationBatches)
        list(
          TargetID = id,
          Valid = TRUE,
          Reason = "Completed",
          Records = records
        )
      },
      error = function(e) {
        list(
          TargetID = id,
          Valid = FALSE,
          Reason = conditionMessage(e),
          Records = NULL
        )
      }
    )
    result$ManifestMD5 <- manifest_hash
    result$RuntimeSeconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    save_new(result, path)
    data.table(
      TargetID = id,
      Valid = result$Valid,
      Recovered = FALSE,
      Strategy = target$Strategy,
      PairID = target$PairID,
      Date = target$Date,
      Reason = result$Reason,
      RuntimeSeconds = result$RuntimeSeconds
    )
  }

################################################################################
# 18.4 Parallel Simulation and Checkpoints
################################################################################

  simulation_ids <- simulation_targets$TargetID

  simulation_batches <- split(
    simulation_ids,
    ceiling(seq_along(simulation_ids) / settings$Workers)
  )
  simulation_task_results <- list()
  simulation_counter <- 0L
  cl <- start_workers()

  tryCatch(
    {
      clusterEvalQ(
        cl,
        {
          library(rugarch)
          library(VineCopula)
          library(data.table)
          data.table::setDTthreads(1L)
          NULL
        }
      )
      export_workers(
        cl,
        c(
          "settings",
          "manifest_hash",
          "simulation_cache",
          "simulation_targets",
          "marginal_lookup",
          "bivariate_parameters",
          "multivariate_parameters",
          "save_new",
          "require_fields",
          "clip_pit",
          "constrain_hedge",
          "empirical_es",
          "crps_sorted",
          "quantile_sorted",
          "es_sorted",
          "marginal_quantile",
          "recover_copula_parameters",
          "simulate_pair_uniforms",
          "simulation_statistics",
          "simulation_task_path",
          "run_simulation_task"
        ),
        envir = environment()
      )
      for (batch in simulation_batches) {
        results <- parLapply(cl, batch, "run_simulation_task")
        for (result in results) {
          simulation_counter <- simulation_counter + 1L
          simulation_task_results[[simulation_counter]] <- result
          cat(
            sprintf(
              paste0("[%05d/%05d] %s | %s | %s | ", "%s | %.2f sec\n"),
              simulation_counter,
              length(simulation_ids),
              result$Strategy,
              result$PairID,
              as.character(result$Date),
              if (result$Recovered) {
                if (result$Valid) {
                  "RECOVERED"
                } else {
                  "RECOVERED FAILURE"
                }
              } else {
                if (result$Valid) {
                  "VALID"
                } else {
                  "FAILED"
                }
              },
              result$RuntimeSeconds
            )
          )
          flush.console()
        }
      }
    },
    finally = {
      stopCluster(cl)
    }
  )

  simulation_task_audit <- rbindlist(simulation_task_results)
  stopifnot(nrow(simulation_task_audit) == length(simulation_ids))
  write_table(simulation_task_audit, "31_HighPrecisionSimulationTaskAudit")
  failed_simulation_tasks <- simulation_task_audit[Valid == FALSE]
  write_table(failed_simulation_tasks, "32_FailedHighPrecisionSimulationTasks")

  if (nrow(failed_simulation_tasks)) {
    print(
      failed_simulation_tasks[,
        .(
          TargetID,
          ForecastID = simulation_targets$ForecastID[
            match(TargetID, simulation_targets$TargetID)
          ],
          Strategy,
          PairID,
          Date,
          Reason
        )
      ]
    )
    stop(
      "Some simulations failed. Review Tables/32_FailedHighPrecisionSimulationTasks.csv. ",
      "Rerun to retry failed targets and reuse valid results."
    )
  }

  announce("All targeted simulation tasks processed.")

################################################################################
# 18.5 Completed Simulation Records
################################################################################

  valid_simulation_ids <- simulation_task_audit[Valid == TRUE, TargetID]
  stopifnot(length(valid_simulation_ids) > 0L)

  high_precision_records <- rbindlist(
    lapply(
      valid_simulation_ids,
      function(id) {
        result <- readRDS(simulation_task_path(id))
        stopifnot(isTRUE(result$Valid), identical(result$ManifestMD5, manifest_hash))
        result$Records
      }
    ),
    use.names = TRUE
  )

  stopifnot(
    nrow(high_precision_records) ==
      length(valid_simulation_ids) * 2L * settings$IndependentSimulationBatches,
    !anyDuplicated(high_precision_records[, .(TargetID, Batch, Draws)])
  )

  write_table(high_precision_records, "33_HighPrecisionSimulationForecastRecords")

  announce("High-precision predictive simulation records recovered.")


################################################################################
# 19. MONTE CARLO PRECISION
################################################################################

################################################################################
# 19.1 Nested Samples of 10,000 and 50,000 Draws
################################################################################

  simulation_metrics <- c(
    "SimulatedMean",
    "SimulatedVariance",
    "CRPS",
    "Q01",
    "Q05",
    "Q95",
    "Q99",
    "ES01Lower",
    "ES05Lower",
    "ES95Upper",
    "ES99Upper",
    "SimulatedCovariance",
    "SimulatedCorrelation",
    "HedgeRatioRaw",
    "HedgeRatio",
    "HedgeRatioConstrained",
    "PredictiveVariance"
  )

  simulation_long <- melt(
    high_precision_records,
    id.vars = c(
      "TargetID",
      "Strategy",
      "PairID",
      "Date",
      "Batch",
      "Draws",
      "RegularSample",
      "FlaggedSample"
    ),
    measure.vars = simulation_metrics,
    variable.name = "Metric",
    value.name = "Value",
    variable.factor = FALSE
  )

  nested_precision <- dcast(
    simulation_long,
    TargetID +
      Strategy +
      PairID + Date + Batch + RegularSample + FlaggedSample + Metric ~ Draws,
    value.var = "Value"
  )

  setnames(
    nested_precision,
    c(
      as.character(settings$OriginalSimulationDraws),
      as.character(settings$HighPrecisionDraws)
    ),
    c("OriginalDrawCount", "HighDrawCount")
  )

  nested_precision[, Difference := HighDrawCount - OriginalDrawCount]
  nested_precision[, AbsoluteDifference := abs(Difference)]
  nested_precision[,
    ScaledRelativeDifference := AbsoluteDifference / pmax(1, abs(HighDrawCount))
  ]

  nested_precision_summary <- nested_precision[,
    .(
      Observations = .N,
      MeanDifference = mean(Difference),
      MeanAbsoluteDifference = mean(AbsoluteDifference),
      MedianAbsoluteDifference = median(AbsoluteDifference),
      Q95AbsoluteDifference = unname(quantile(AbsoluteDifference, 0.95, type = 8)),
      MaximumAbsoluteDifference = max(AbsoluteDifference),
      MeanScaledRelativeDifference = mean(ScaledRelativeDifference)
    ),
    by = .(Strategy, Metric, RegularSample, FlaggedSample)
  ]

  write_table(nested_precision_summary, "34_NestedSimulationPrecisionSensitivity")

################################################################################
# 19.2 Differences Between Independent Batches
################################################################################

  # Hold the number of draws fixed and compare the two batches.
  independent_precision <- dcast(
    simulation_long,
    TargetID +
      Strategy +
      PairID + Date + Draws + RegularSample + FlaggedSample + Metric ~ Batch,
    value.var = "Value"
  )

  setnames(independent_precision, c("1", "2"), c("Batch1", "Batch2"))
  independent_precision[, AbsoluteBatchDifference := abs(Batch1 - Batch2)]

  independent_precision_summary <- independent_precision[,
    .(
      Observations = .N,
      MeanAbsoluteBatchDifference = mean(AbsoluteBatchDifference),
      MedianAbsoluteBatchDifference = median(AbsoluteBatchDifference),
      Q95AbsoluteBatchDifference =
        unname(quantile(AbsoluteBatchDifference, 0.95, type = 8)),
      MaximumAbsoluteBatchDifference = max(AbsoluteBatchDifference)
    ),
    by = .(Strategy, Draws, Metric, RegularSample, FlaggedSample)
  ]

  write_table(independent_precision_summary, "35_IndependentSimulationBatchSensitivity")

################################################################################
# 19.3 Comparison with the Original Forecasts
################################################################################

  original_simulation_reference <- simulation_targets[,
    c("TargetID", intersect(simulation_metrics, names(simulation_targets))),
    with = FALSE
  ]
  available_reference_metrics <- intersect(
    simulation_metrics,
    names(original_simulation_reference)
  )

  original_reference_long <- melt(
    original_simulation_reference,
    id.vars = "TargetID",
    measure.vars = available_reference_metrics,
    variable.name = "Metric",
    value.name = "OriginalStoredValue",
    variable.factor = FALSE
  )

  high_reference_long <- simulation_long[
    Draws == settings$HighPrecisionDraws,
    .(HighPrecisionValue = mean(Value)),
    by = .(TargetID, Strategy, PairID, Date, Metric, RegularSample, FlaggedSample)
  ]

  stored_simulation_comparison <- merge(
    original_reference_long,
    high_reference_long,
    by = c("TargetID", "Metric")
  )
  stored_simulation_comparison[, Difference := HighPrecisionValue - OriginalStoredValue]
  stored_simulation_comparison[, AbsoluteDifference := abs(Difference)]

  stored_simulation_summary <- stored_simulation_comparison[,
    .(
      Observations = .N,
      MeanDifference = mean(Difference),
      MeanAbsoluteDifference = mean(AbsoluteDifference),
      MaximumAbsoluteDifference = max(AbsoluteDifference)
    ),
    by = .(Strategy, Metric, RegularSample, FlaggedSample)
  ]

  write_table(
    stored_simulation_summary,
    "36_StoredVersusHighPrecisionSimulationSensitivity"
  )

################################################################################
# 19.4 Influence of Extreme Draws
################################################################################

  extreme_draw_summary <- high_precision_records[,
    .(
      Observations = .N,
      MeanLargestDrawVarianceShareA = mean(LargestDrawVarianceShareA),
      MeanLargestDrawVarianceShareDE = mean(LargestDrawVarianceShareDE),
      MaximumLargestDrawVarianceShareA = max(LargestDrawVarianceShareA),
      MaximumLargestDrawVarianceShareDE = max(LargestDrawVarianceShareDE),
      MaximumAbsolutePriceA = max(MaximumAbsolutePriceA),
      MaximumAbsolutePriceDE = max(MaximumAbsolutePriceDE),
      MeanUniformBoundaryFrequency = mean(UniformBoundaryFrequency)
    ),
    by = .(Strategy, Draws, FlaggedSample)
  ]

  write_table(extreme_draw_summary, "37_MonteCarloExtremeDrawInfluence")

  announce("Monte Carlo precision and extreme-draw sensitivity completed.")


################################################################################
# 20. MATCHED FORECAST AND HEDGE COMPARISONS
################################################################################

################################################################################
# 20.1 Spread and Tail Risk Scores
################################################################################

  complete_target_keys <- simulation_targets[
    TargetID %in% valid_simulation_ids,
    .(AvailableStrategies = uniqueN(Strategy)),
    by = .(PairID, Date)
  ][AvailableStrategies == n_strategies,
    .(PairID, Date)
  ]

  matched_high_precision <- high_precision_records[
    complete_target_keys,
    on = .(PairID, Date),
    nomatch = 0L
  ]
  stopifnot(
    nrow(matched_high_precision) ==
      nrow(complete_target_keys) *
      n_strategies * 2L * settings$IndependentSimulationBatches
  )
  matched_high_precision[, Lower01Loss := quantile_loss(RealizedSpread, Q01, 0.01)]
  matched_high_precision[, Lower05Loss := quantile_loss(RealizedSpread, Q05, 0.05)]
  matched_high_precision[, Upper95Loss := quantile_loss(RealizedSpread, Q95, 0.95)]
  matched_high_precision[, Upper99Loss := quantile_loss(RealizedSpread, Q99, 0.99)]
  matched_high_precision[, SquaredError := (RealizedSpread - PredictiveMean)^2]

  matched_precision_forecast_summary <- matched_high_precision[,
    .(
      Records = .N,
      PairHourDates = uniqueN(paste(PairID, Date)),
      RMSE = sqrt(mean(SquaredError)),
      CRPS = mean(CRPS),
      Lower01Loss = mean(Lower01Loss),
      Lower05Loss = mean(Lower05Loss),
      Upper95Loss = mean(Upper95Loss),
      Upper99Loss = mean(Upper99Loss)
    ),
    by = .(Strategy, Draws, Batch, RegularSample, FlaggedSample)
  ]

  write_table(matched_precision_forecast_summary, "38_MatchedTargetedForecastPrecision")

################################################################################
# 20.2 Hedging on Fixed Price Innovations
################################################################################

  # Evaluate the simulated hedge ratios against the same fixed innovations.
  matched_high_precision <- merge(
    matched_high_precision,
    common_exposure[, .(PairID, Date, InnovationA, InnovationDE, BacktestEligible)],
    by = c("PairID", "Date")
  )

  matched_high_precision[, HedgedInnovation := InnovationA - HedgeRatio * InnovationDE]

  targeted_hedging_summary <- hedge_performance(
    matched_high_precision,
    c("Strategy", "Draws", "Batch", "RegularSample", "FlaggedSample")
  )
  write_table(targeted_hedging_summary, "39_TargetedHighPrecisionHedgingSensitivity")

################################################################################
# 20.3 Hedging on Weekly Price Innovations
################################################################################

  # Keep the hedge ratios and change the price innovations.
  weekly_precision <- merge(
    matched_high_precision[, .(PairID, Date, Strategy, Draws, Batch,
                                RegularSample, FlaggedSample, HedgeRatio)],
    weekly_exposure, by = c("PairID", "Date"), all.x = TRUE
  )
  stopifnot(
    nrow(weekly_precision) == nrow(matched_high_precision),
    all(is.finite(weekly_precision$InnovationA)), all(is.finite(weekly_precision$InnovationDE))
  )
  weekly_precision[, BacktestEligible := TRUE]
  weekly_precision[, HedgedInnovation := InnovationA - HedgeRatio * InnovationDE]
  weekly_precision_summary <- hedge_performance(
    weekly_precision, c("Strategy", "Draws", "Batch", "RegularSample", "FlaggedSample")
  )
  write_table(weekly_precision_summary, "51_TargetedHedgesOnWeeklyErrors")

  rm(weekly_precision)

  announce("Matched high-precision forecast and hedging evaluation completed.")


################################################################################
# 21. MONTE CARLO RESULTS
################################################################################

################################################################################
# 21.1 Summary by Sample and Simulation Size
################################################################################

  precision_headlines <- independent_precision_summary[
    Metric %in% c("CRPS", "ES01Lower", "ES99Upper", "HedgeRatio", "HedgeRatioRaw")
  ]
  write_table(precision_headlines, "40_MainMonteCarloPrecisionResults")

  cat("\nHIGH-PRECISION SIMULATION SUMMARY\n")

  print(
    independent_precision_summary[
      Metric == "HedgeRatio",
      .(
        Strategy,
        Draws,
        RegularSample,
        FlaggedSample,
        MeanAbsoluteBatchDifference,
        MaximumAbsoluteBatchDifference
      )
    ],
    nrows = 100L
  )

  cat("\nSIMULATION TASK VALIDITY\n")
  cat("Requested tasks:", nrow(simulation_targets), "\n")
  cat("Successful tasks:", length(valid_simulation_ids), "\n")
  cat("Failed tasks:", nrow(failed_simulation_tasks), "\n")
  cat("Complete matched pair-hour-date groups:", nrow(complete_target_keys), "\n")


################################################################################
# 22. ROBUSTNESS FIGURES
################################################################################

################################################################################
# 22.1 Plot Settings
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

################################################################################
# 22.2 Marginal Fourth Moments
################################################################################

  moment_plot <- original_moment_audit[,
    .(Models = .N),
    by = .(Zone, FiniteShockFourth)
  ]

  p1 <- ggplot(moment_plot, aes(x = Zone, y = Models, fill = FiniteShockFourth)) +
    geom_col(position = "stack") +
    scale_fill_manual(
      values = c("FALSE" = "#B2182B", "TRUE" = "#2166AC"),
      labels = c("Fourth moment not finite", "Finite fourth moment")
    ) +
    labs(x = NULL, y = "Selected marginal models", fill = NULL) +
    theme_thesis

  save_figure(p1, "01_OriginalFourthMomentConditions.png")

################################################################################
# 22.3 BIC Differences for Restricted Refits
################################################################################

  if (nrow(restricted_moment_summary)) {
    moment_refit_plot <- merge(
      restricted_moment_summary,
      model_identity,
      by = "SeriesID"
    )
    p2 <- ggplot(moment_refit_plot, aes(x = Zone, y = BICDifference, fill = Zone)) +
      geom_boxplot(show.legend = FALSE) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      labs(x = NULL, y = "Restricted minus original BIC") +
      theme_thesis
    save_figure(p2, "02_RestrictedMarginalBICSensitivity.png")
  }

################################################################################
# 22.4 Historical Information Cutoffs
################################################################################

  timing_plot <- historical_timing_evaluation[
    is.na(Lambda) |
      abs(Lambda - 0.94) <= 1e-12
  ]

  p3 <- ggplot(
    timing_plot,
    aes(
      x = Strategy,
      y = 100 * VarianceHedgeEffectiveness,
      fill = factor(InformationLag)
    )
  ) +
    geom_col(position = "dodge") +
    coord_flip() +
    labs(x = NULL, y = "Realized variance reduction (%)", fill = "Information lag") +
    theme_thesis

  save_figure(p3, "03_HistoricalHedgeTimingSensitivity.png")

################################################################################
# 22.5 EWMA Decay Factors
################################################################################

  p4 <- ggplot(
    historical_timing_evaluation[Strategy == "EWMAHistorical"],
    aes(
      x = Lambda,
      y = 100 * VarianceHedgeEffectiveness,
      color = factor(InformationLag)
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.5) +
    geom_hline(
      yintercept = 100 *
        original_hedge_overall[
          Strategy == "BivariateFinalBIC",
          VarianceHedgeEffectiveness
        ],
      linetype = "dashed"
    ) +
    scale_x_continuous(breaks = settings$EWMALambdas) +
    labs(
      x = "EWMA decay parameter",
      y = "Realized variance reduction (%)",
      color = "Information lag"
    ) +
    theme_thesis

  save_figure(p4, "04_EWMADecayParameterSensitivity.png")

################################################################################
# 22.6 Hedging in the Finite Fourth-Moment Subset
################################################################################

  finite_hedge_plot <- merge(
    original_hedge_overall[, .(Strategy, FullSample = VarianceHedgeEffectiveness)],
    finite_hedge_evaluation[,
      .(Strategy, FiniteMomentSubset = VarianceHedgeEffectiveness)
    ],
    by = "Strategy"
  )

  finite_hedge_plot <- melt(
    finite_hedge_plot,
    id.vars = "Strategy",
    variable.name = "Sample",
    value.name = "Effectiveness"
  )

  p5 <- ggplot(
    finite_hedge_plot,
    aes(x = Strategy, y = 100 * Effectiveness, fill = Sample)
  ) +
    geom_col(position = "dodge") +
    coord_flip() +
    labs(x = NULL, y = "Realized variance reduction (%)", fill = NULL) +
    theme_thesis

  save_figure(p5, "05_FiniteFourthMomentHedgingSubset.png", 13, 10)

################################################################################
# 22.7 Marginal PIT Recalibration
################################################################################

  p6 <- ggplot(
    pit_recalibration_evaluation,
    aes(x = OriginalKS, y = RecalibratedKS, color = Zone)
  ) +
    geom_point(alpha = 0.7, size = 1.8) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    facet_wrap(~ Scheme) +
    labs(
      x = "Original PIT KS statistic",
      y = "Recalibrated PIT KS statistic",
      color = NULL
    ) +
    theme_thesis

  save_figure(p6, "06_MarginalPITRecalibrationSensitivity.png")

################################################################################
# 22.8 Bootstrap Replications and Test Results
################################################################################

  bootstrap_plot <- high_bootstrap_table[
    is.finite(BootstrapPValue) &
      is.finite(HighReplicationBootstrapPValue)
  ]

  p7 <- ggplot(
    bootstrap_plot,
    aes(x = BootstrapPValue, y = HighReplicationBootstrapPValue, color = Domain)
  ) +
    geom_point(alpha = 0.4, size = 1.4) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    scale_x_log10() +
    scale_y_log10() +
    labs(
      x = "Original 1,999-replication p-value",
      y = "49,999-replication p-value",
      color = NULL
    ) +
    theme_thesis

  save_figure(p7, "07_HighReplicationBootstrapPValueSensitivity.png")

################################################################################
# 22.9 Rejections After Holm Adjustment
################################################################################

  holm_plot <- melt(
    high_bootstrap_summary,
    id.vars = "Domain",
    measure.vars = c(
      "OriginalFamilyHolmRejections",
      "HighReplicationFamilyHolmRejections",
      "HighReplicationDomainHolmRejections"
    ),
    variable.name = "Specification",
    value.name = "Rejections"
  )

  p8 <- ggplot(holm_plot, aes(x = Domain, y = Rejections, fill = Specification)) +
    geom_col(position = "dodge") +
    labs(x = NULL, y = "Rejected hypotheses", fill = NULL) +
    theme_thesis

  save_figure(p8, "08_HolmBootstrapResolutionSensitivity.png")

################################################################################
# 22.10 Monte Carlo Precision of Hedge Ratios
################################################################################

  p9 <- ggplot(
    independent_precision[Metric == "HedgeRatio"],
    aes(x = factor(Draws), y = AbsoluteBatchDifference, fill = factor(Draws))
  ) +
    geom_boxplot(show.legend = FALSE, outlier.alpha = 0.2) +
    facet_wrap(~ Strategy, scales = "free_y") +
    labs(
      x = "Simulation draws per batch",
      y = "Absolute independent-batch hedge ratio difference"
    ) +
    theme_thesis

  save_figure(p9, "09_MonteCarloHedgeRatioPrecision.png", 15, 9)

################################################################################
# 22.11 Monte Carlo Precision of Expected Shortfall
################################################################################

  p10 <- ggplot(
    independent_precision[Metric %in% c("ES01Lower", "ES99Upper")],
    aes(x = factor(Draws), y = AbsoluteBatchDifference, fill = factor(Draws))
  ) +
    geom_boxplot(show.legend = FALSE, outlier.alpha = 0.2) +
    facet_grid(Metric ~ Strategy, scales = "free_y") +
    labs(
      x = "Simulation draws per batch",
      y = "Absolute independent-batch ES difference"
    ) +
    theme_thesis

  save_figure(p10, "10_MonteCarloExpectedShortfallPrecision.png", 18, 9)

################################################################################
# 22.12 Alternative Hedge Ratio Bounds
################################################################################

  p11 <- ggplot(
    constraint_evaluation,
    aes(x = Constraint, y = 100 * VarianceHedgeEffectiveness, fill = Strategy)
  ) +
    geom_col(position = "dodge") +
    labs(x = NULL, y = "Realized variance reduction (%)", fill = NULL) +
    theme_thesis

  save_figure(p11, "11_AlternativeHedgeConstraintSensitivity.png", 15, 8)

################################################################################
# 22.13 GAS Specifications
################################################################################

  p12 <- ggplot(
    gas_selection_sensitivity,
    aes(
      x = reorder(Route, VarianceHedgeEffectiveness),
      y = 100 * VarianceHedgeEffectiveness
    )
  ) +
    geom_col(fill = "#4477AA") +
    coord_flip() +
    labs(x = NULL, y = "Realized variance reduction (%)") +
    theme_thesis

  save_figure(p12, "12_GASSelectionRestrictionSensitivity.png")

################################################################################
# 22.14 Exclusion of Individual Market Pairs
################################################################################

  leave_one_out <- copy(weekly_ratio_gain[Subset == "All" | startsWith(Subset, "Exclude ")])
  leave_one_out[, ExposureLabel := paste(Exposure, "price errors")]
  leave_one_out[, Method := ifelse(Dimension == 2L, "Bivariate", "Six-market")]
  leave_one_out[, Sample := factor(Subset, levels = rev(c(
    "All", sort(unique(Subset[Subset != "All"]))
  )))]

  p13 <- ggplot(
    leave_one_out, aes(x = MSEGain, y = Sample, shape = Method, colour = Method)
  ) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
    geom_point(position = position_dodge(width = 0.46), size = 3.2) +
    facet_wrap(~ ExposureLabel, nrow = 1L) +
    scale_colour_manual(values = c("Bivariate" = "#003366", "Six-market" = "#BB4D23")) +
    labs(
      x = "Hedged MSE reduction from weekly ratios (positive favours weekly)",
      y = NULL, colour = NULL, shape = NULL
    ) +
    theme_thesis

  save_figure(p13, "13_WeeklyRatiosExcludingOneMarketPair.png", 12, 5)

################################################################################
# 22.15 Daily Coverage and Ties at VaR
################################################################################

  coverage_plot <- copy(calibration_profile[TailProbability %in% c(0.01, 0.05)])
  coverage_plot[, Model := sub("BICAdaptive$", " weekly", sub("BICFixed$", " fixed",
                            sub("^Indirect", "", Benchmark)))]
  coverage_plot[Benchmark == "MixedConvergence", Model := "Mixed convergence"]
  coverage_plot[Benchmark == "HistoricalEmpirical", Model := "Historical empirical"]
  coverage_plot[, Direction := ifelse(Exposure == "PositiveSpreadLoss",
                                     "Positive spread loss", "Negative spread loss")]
  coverage_plot[, Confidence := sprintf("%.0f%% VaR", 100 * (1 - TailProbability))]
  coverage_plot[, StrictGap := StrictPct - 100 * TailProbability]

  p14 <- ggplot(coverage_plot, aes(y = Model)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
    geom_segment(aes(x = StrictGap, xend = VaRGapPP, yend = Model), colour = "grey50") +
    geom_point(aes(x = StrictGap, colour = "Strict"), shape = 1, size = 3.5) +
    geom_point(aes(x = VaRGapPP, colour = "Randomized"), size = 2.2) +
    facet_grid(Confidence ~ Direction, scales = "fixed") +
    scale_colour_manual(values = c("Strict" = "#BB4D23", "Randomized" = "#003366")) +
    labs(
      x = "Mean daily violation frequency minus target (percentage points)",
      y = NULL, colour = NULL
    ) +
    theme_thesis

  save_figure(p14, "14_StrictAndRandomizedVaRCoverageGaps.png", 12, 7.5)

  announce("Thesis-ready robustness figures completed.")


################################################################################
# 23. SOURCE FILE INTEGRITY
################################################################################

################################################################################
# 23.1 Verification of Input Checksums
################################################################################

  source_hashes_after <- setNames(md5(source_paths), names(source_paths))
  source_log_hashes_after <- setNames(md5(source_logs), names(source_logs))

  stopifnot(
    identical(source_hashes, source_hashes_after),
    identical(source_log_hashes, source_log_hashes_after),
    nrow(original_moment_audit) == 144L,
    nrow(pair_moment_audit) == 120L,
    nrow(historical_timing_audit) == 720L,
    nrow(high_bootstrap_table) == n_registered,
    nrow(high_replication_headlines) == 12L,
    nrow(historical_timing_evaluation) == 14L,
    nrow(constraint_evaluation) == 25L
  )

  source_integrity_audit <- data.table(
    Source = names(source_paths),
    OriginalMD5 = unname(source_hashes),
    FinalMD5 = unname(source_hashes_after),
    Unchanged = unname(source_hashes) == unname(source_hashes_after)
  )

  write_table(source_integrity_audit, "41_FinalRobustnessSourceIntegrityAudit")

  announce("Final source checkpoint integrity validation: PASSED")


################################################################################
# 24. ROBUSTNESS SUMMARY
################################################################################

################################################################################
# 24.1 Summary Measures
################################################################################

  get_timing_effectiveness <- function(
      strategy_name,
      information_lag,
      lambda = NA_real_
  ) {
    a <- historical_timing_evaluation[
      Strategy == strategy_name & InformationLag == information_lag
    ]
    if (is.na(lambda)) {
      a <- a[is.na(Lambda)]
    } else {
      a <- a[abs(Lambda - lambda) < 1e-12]
    }
    stopifnot(nrow(a) == 1L)
    a$VarianceHedgeEffectiveness
  }

  get_best_model <- function(a, model_column, metric, maximize = FALSE) {
    if (!nrow(a)) {
      return(NA_character_)
    }
    values <- a[[metric]]
    valid <- is.finite(values)
    if (!any(valid)) {
      return(NA_character_)
    }
    target <- if (maximize) {
      max(values[valid])
    } else {
      min(values[valid])
    }
    paste(a[[model_column]][valid & abs(values - target) <= 1e-10], collapse = "; ")
  }

  get_high_replication_headline <- function(
      domain,
      comparison,
      metric,
      column,
      exposure = NA_character_,
      tail_probability = NA_real_
  ) {
    a <- high_replication_headlines[
      Domain == domain & Comparison == comparison & Metric == metric
    ]
    if (domain == "Risk") {
      a <- a[Exposure == exposure & abs(TailProbability - tail_probability) < 1e-12]
    }
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_risk_robustness_pvalue <- function(comparison, p, column) {
    get_high_replication_headline(
      "Risk",
      comparison,
      "FZScoreImprovement",
      column,
      "PositiveSpreadLoss",
      p
    )
  }

  get_hedge_robustness_pvalue <- function(comparison, column) {
    get_high_replication_headline(
      "Hedge",
      comparison,
      "SquaredLossImprovement",
      column
    )
  }

################################################################################
# 24.2 Results Across Robustness Checks
################################################################################

  simulation_complete <- nrow(failed_simulation_tasks) == 0L
  refit_complete <- length(successful_moment_results) == length(moment_targets)

  summary17 <- data.frame(
    Version = settings$Version,
    WindowDays = settings$WindowDays,
    RefitDays = settings$RefitDays,
    RefitBlocks = nrow(weekly_schedule),
    RegisteredSeries = n_registered,
    ReproducedJointTests = nrow(calibration_check),
    HighReplicationJointTests = nrow(calibration_high),
    Script = "17_RobustnessAnalysis_Weekly365",
    Completed = TRUE,
    OriginalMarginalModels = nrow(original_moment_audit),
    OriginalFiniteSecondMomentModels = sum(original_moment_audit$FiniteShockSecond),
    OriginalFiniteInnovationFourthModels =
      sum(original_moment_audit$FiniteInnovationFourth),
    OriginalFiniteShockFourthModels = sum(original_moment_audit$FiniteShockFourth),
    RestrictedMarginalRefitTargets = length(moment_targets),
    SuccessfulRestrictedMarginalRefits = length(successful_moment_results),
    FailedRestrictedMarginalRefits =
      length(moment_targets) - length(successful_moment_results),
    RestrictedOptimizationAttempts = nrow(restricted_moment_attempts),
    MaximumRestrictedFourthMomentRadius = if (nrow(restricted_moment_summary)) {
        max(restricted_moment_summary$RestrictedFourthMomentRadius)
      } else {
        NA_real_
      },
    MeanRestrictedBICDifference = if (nrow(restricted_moment_summary)) {
        mean(restricted_moment_summary$BICDifference)
      } else {
        NA_real_
      },
    FiniteFourthMomentPairHours = length(finite_pair_ids),
    FiniteMomentSubsetBestCRPSModel =
      get_best_model(finite_forecast_evaluation, "Benchmark", "CRPS"),
    FiniteMomentSubsetBestRMSEModel =
      get_best_model(finite_forecast_evaluation, "Benchmark", "RMSE"),
    FiniteMomentSubsetBestVarianceHedge =
      get_best_model(
        finite_hedge_evaluation,
        "Strategy",
        "VarianceHedgeEffectiveness",
        maximize = TRUE
      ),
    FiniteMomentSubsetBestMSEHedge =
      get_best_model(
        finite_hedge_evaluation,
        "Strategy",
        "MSEHedgeEffectiveness",
        maximize = TRUE
      ),
    OriginalWeeklyComparisonAvailable = weekly_comparison_available,
    WeeklySensitivityRecovered = TRUE,
    MarginalPITRecalibrationModels = nrow(pit_recalibration_evaluation),
    FixedPITRecalibrationImprovedModels =
      pit_recalibration_summary[Scheme == "Fixed", ImprovedKSModels],
    AdaptivePITRecalibrationImprovedModels =
      pit_recalibration_summary[Scheme == "Adaptive", ImprovedKSModels],
    HistoricalTimingConfigurations = nrow(historical_timing_evaluation),
    HistoricalTemporalValidationChecks = nrow(historical_timing_audit),
    MaximumHistoricalReconstructionError = maximum_historical_reconstruction_error,
    MaximumHistoricalPerturbationError =
      max(historical_timing_audit$PerturbationError),
    EWMALag1Lambda094Effectiveness =
      get_timing_effectiveness("EWMAHistorical", 1L, 0.94),
    EWMALag2Lambda094Effectiveness =
      get_timing_effectiveness("EWMAHistorical", 2L, 0.94),
    RollingLag1Effectiveness = get_timing_effectiveness("RollingHistorical", 1L),
    RollingLag2Effectiveness = get_timing_effectiveness("RollingHistorical", 2L),
    BestHistoricalRobustnessSpecification =
      get_best_model(
        historical_timing_evaluation,
        "EvaluationID",
        "VarianceHedgeEffectiveness",
        maximize = TRUE
      ),
    HedgeConstraintConfigurations = nrow(constraint_evaluation),
    DSTForecastConfigurations = nrow(dst_forecast_evaluation),
    DSTHedgeConfigurations = nrow(dst_hedge_evaluation),
    HighBootstrapReplications = settings$BootstrapReplications,
    MinimumAttainableBootstrapPValue = 1 / (settings$BootstrapReplications + 1),
    HighReplicationInferenceSeries = nrow(high_bootstrap_table),
    AvailableHighReplicationTests =
      sum(is.finite(high_bootstrap_table$HighReplicationBootstrapPValue)),
    HighReplicationNominalRejections =
      sum(high_bootstrap_table$HighReplicationBootstrapPValue < 0.05, na.rm = TRUE),
    HighReplicationFamilyHolmRejections =
      sum(high_bootstrap_table$HighReplicationFamilyHolm < 0.05, na.rm = TRUE),
    HighReplicationDomainHolmRejections =
      sum(high_bootstrap_table$HighReplicationDomainHolm < 0.05, na.rm = TRUE),
    GAS95FZHighReplicationPValue =
      get_risk_robustness_pvalue(
        "PrimaryGAS39_vs_StaticBIC",
        0.05,
        "HighReplicationBootstrapPValue"
      ),
    GAS95FZHighReplicationFamilyHolm =
      get_risk_robustness_pvalue(
        "PrimaryGAS39_vs_StaticBIC",
        0.05,
        "HighReplicationFamilyHolm"
      ),
    GAS95FZHighReplicationDomainHolm =
      get_risk_robustness_pvalue(
        "PrimaryGAS39_vs_StaticBIC",
        0.05,
        "HighReplicationDomainHolm"
      ),
    GAS99FZHighReplicationFamilyHolm =
      get_risk_robustness_pvalue(
        "PrimaryGAS39_vs_StaticBIC",
        0.01,
        "HighReplicationFamilyHolm"
      ),
    SameFamilyGAS95FZHighReplicationFamilyHolm =
      get_risk_robustness_pvalue(
        "PrimaryGAS30_vs_SameFamilyStatic",
        0.05,
        "HighReplicationFamilyHolm"
      ),
    SameFamilyGAS99FZHighReplicationFamilyHolm =
      get_risk_robustness_pvalue(
        "PrimaryGAS30_vs_SameFamilyStatic",
        0.01,
        "HighReplicationFamilyHolm"
      ),
    AdaptiveBivariate99FZHighReplicationFamilyHolm =
      get_risk_robustness_pvalue(
        "BivariateAdaptive_vs_DirectAdaptive",
        0.01,
        "HighReplicationFamilyHolm"
      ),
    GASHedgeHighReplicationPValue =
      get_hedge_robustness_pvalue(
        "PrimaryGAS39_vs_StaticBIC",
        "HighReplicationBootstrapPValue"
      ),
    GASHedgeHighReplicationFamilyHolm =
      get_hedge_robustness_pvalue(
        "PrimaryGAS39_vs_StaticBIC",
        "HighReplicationFamilyHolm"
      ),
    SameFamilyGASHedgeHighReplicationFamilyHolm =
      get_hedge_robustness_pvalue(
        "PrimaryGAS30_vs_SameFamilyStatic",
        "HighReplicationFamilyHolm"
      ),
    EWMAVersusBivariateHighReplicationFamilyHolm =
      get_hedge_robustness_pvalue(
        "BivariateFinalBIC_vs_EWMAHistorical",
        "HighReplicationFamilyHolm"
      ),
    EWMAVersusBivariateHighReplicationDomainHolm =
      get_hedge_robustness_pvalue(
        "BivariateFinalBIC_vs_EWMAHistorical",
        "HighReplicationDomainHolm"
      ),
    RegularSimulationPairHourDates = sum(simulation_keys$RegularSample),
    FlaggedSimulationPairHourDates = sum(simulation_keys$FlaggedSample),
    TargetedSimulationConfigurations = nrow(simulation_targets),
    SuccessfulSimulationConfigurations = length(valid_simulation_ids),
    FailedSimulationConfigurations = nrow(failed_simulation_tasks),
    CompleteMatchedSimulationPairHourDates = nrow(complete_target_keys),
    HighPrecisionDraws = settings$HighPrecisionDraws,
    IndependentSimulationBatches = settings$IndependentSimulationBatches,
    TotalSuccessfulScenarioDraws =
      length(valid_simulation_ids) *
      settings$HighPrecisionDraws * settings$IndependentSimulationBatches,
    MeanNestedHedgeRatioDifference =
      safe_mean(nested_precision[Metric == "HedgeRatio", AbsoluteDifference]),
    MaximumNestedHedgeRatioDifference =
      safe_max(nested_precision[Metric == "HedgeRatio", AbsoluteDifference]),
    MeanIndependentHedgeDifference10000 =
      safe_mean(
        independent_precision[
          Metric == "HedgeRatio" & Draws == 10000L,
          AbsoluteBatchDifference
        ]
      ),
    MeanIndependentHedgeDifference50000 =
      safe_mean(
        independent_precision[
          Metric == "HedgeRatio" & Draws == 50000L,
          AbsoluteBatchDifference
        ]
      ),
    MeanIndependentUpperES99Difference10000 =
      safe_mean(
        independent_precision[
          Metric == "ES99Upper" & Draws == 10000L,
          AbsoluteBatchDifference
        ]
      ),
    MeanIndependentUpperES99Difference50000 =
      safe_mean(
        independent_precision[
          Metric == "ES99Upper" & Draws == 50000L,
          AbsoluteBatchDifference
        ]
      ),
    AllRestrictedRefitsSuccessful = refit_complete,
    AllTargetedSimulationsSuccessful = simulation_complete,
    OriginalPrimarySpecificationsRetained = TRUE,
    OriginalPrimaryResultsChanged = FALSE,
    SourceCheckpointsChanged = FALSE,
    RestrictedMarginalModelsForecastOOS = FALSE,
    CopulasReestimated = FALSE,
    FullJointMultivariateResimulationPerformed = FALSE,
    MarginalPITRecalibrationPerformed = TRUE,
    CopulasReestimatedOnRecalibratedPITs = FALSE,
    RetrospectiveRobustnessAnalysis = TRUE,
    HigherReplicationBootstrapCompleted = TRUE,
    HistoricalHedgeSensitivityCompleted = TRUE,
    TargetedSimulationAnalysisCompleted = TRUE,
    RobustnessAnalysisCompleted = TRUE
  )


################################################################################
# 25. MAIN ROBUSTNESS CHECKPOINT
################################################################################

################################################################################
# 25.1 Checkpoint Contents
################################################################################

  checkpoint <- list(
    WeeklySchedule = weekly_schedule,
    WeeklyInputAudit = weekly_input_audit,
    WeeklyGASSelectionAudit = weekly_selection,
    WeeklyMarginalRefitAudit = refit_audit,
    WeeklyMatchedHedges = weekly_hedges,
    WeeklyRatioGains = weekly_ratio_gain,
    WeeklyGainStability = weekly_stability,
    WeeklyHighReplicationTests = weekly_tests,
    OriginalPooledHedgeTests = original_pooled,
    OriginalWeeklyGASTailTests = original_gas_tail,
    WeeklyTargetedHedgingSummary = weekly_precision_summary,
    CalibrationProfile = calibration_profile,
    JointCalibrationReproduction = calibration_check,
    HighReplicationJointCalibration = calibration_high,
    ReviewPath = review_path,
    Summary = summary17,
    Settings = settings,
    SourceValidation = source_validation,
    SourceIntegrityAudit = source_integrity_audit,
    SourceMD5 = source_hashes,
    SourceLogMD5 = source_log_hashes,
    ManifestMD5 = manifest_hash,
    ManifestPath = manifest_path,
    OriginalMomentAudit = original_moment_audit,
    MomentSummary = moment_summary,
    RestrictedMomentTaskAudit = moment_task_audit,
    RestrictedMomentSummary = restricted_moment_summary,
    RestrictedMomentAttempts = restricted_moment_attempts,
    RestrictedMomentFits =
      lapply(
        successful_moment_results,
        function(x) {
          x$Fit
        }
      ),
    PairMomentAudit = pair_moment_audit,
    FiniteMomentPairIDs = finite_pair_ids,
    FiniteMomentForecastEvaluation = finite_forecast_evaluation,
    FiniteMomentHedgeEvaluation = finite_hedge_evaluation,
    WeeklyComparison = weekly_comparison,
    WeeklyDiagnostics = weekly_diagnostics,
    PITRecalibrationEvaluation = pit_recalibration_evaluation,
    PITRecalibrationSummary = pit_recalibration_summary,
    HistoricalTimingAudit = historical_timing_audit,
    HistoricalTimingEvaluation = historical_timing_evaluation,
    HistoricalTimingMarket = historical_timing_market,
    EWMAMatchedComparison = ewma_comparison,
    EWMADailyLossDifferences = ewma_daily,
    ConstraintEvaluation = constraint_evaluation,
    DSTForecastEvaluation = dst_forecast_evaluation,
    DSTHedgeEvaluation = dst_hedge_evaluation,
    GASSelectionSensitivity = gas_selection_sensitivity,
    GASRecoverySensitivity = original_gas_recovery,
    GASInferenceSensitivity = gas_inference_sensitivity,
    OriginalJointCalibration = original_joint_calibration,
    OriginalInferenceSensitivity = original_inference_sensitivity,
    OriginalInfluenceDiagnostics = original_influence,
    OriginalMCS = original_mcs,
    HighReplicationBootstrap = high_bootstrap_table,
    HighReplicationBootstrapSummary = high_bootstrap_summary,
    HighReplicationHeadlineResults = high_replication_headlines,
    BootstrapExpectedCounts = expected_counts,
    SimulationSpecifications = simulation_specs,
    SimulationKeys = simulation_keys,
    SimulationTaskAudit = simulation_task_audit,
    FailedSimulationTasks = failed_simulation_tasks,
    CompleteMatchedSimulationKeys = complete_target_keys,
    HighPrecisionSimulationRecords = high_precision_records,
    NestedPrecision = nested_precision,
    NestedPrecisionSummary = nested_precision_summary,
    IndependentPrecision = independent_precision,
    IndependentPrecisionSummary = independent_precision_summary,
    StoredSimulationComparison = stored_simulation_comparison,
    StoredSimulationSummary = stored_simulation_summary,
    ExtremeDrawSummary = extreme_draw_summary,
    MatchedPrecisionForecastSummary = matched_precision_forecast_summary,
    TargetedHedgingSummary = targeted_hedging_summary,
    ForecastDates = forecast_dates,
    EstimationDates = estimation_dates,
    Zones = zones,
    ReferenceZone = reference_zone,
    RobustnessAnalysisCompleted = TRUE,
    NumericalValidationCompleted = TRUE,
    OriginalPrimarySpecificationsRetained = TRUE,
    OriginalPrimaryResultsChanged = FALSE,
    SourceCheckpointsChanged = FALSE,
    AllRestrictedRefitsSuccessful = refit_complete,
    AllTargetedSimulationsSuccessful = simulation_complete,
    RestrictedMarginalModelsForecastOOS = FALSE,
    FullJointMultivariateResimulationPerformed = FALSE,
    CopulasReestimatedOnRecalibratedPITs = FALSE,
    RetrospectiveRobustnessAnalysis = TRUE,
    OutOfSampleUsed = TRUE
  )

################################################################################
# 25.2 Review File
################################################################################

  review_lines <- local({
    old_options <- options(width = 190, digits = 6)
    on.exit(options(old_options), add = TRUE)
    display <- function(x) print(as.data.frame(x), row.names = FALSE)
    capture.output({
      cat("SCRIPT 17 | ROBUSTNESS ANALYSIS | WEEKLY365\n")
      cat("One day ahead, 310 dates, 45 scheduled refits and 365-day rolling windows.\n")
      cat("Adaptive denotes the weekly schedule. Positive gains favour the first model.\n")
      cat("The training-sample moment restriction is a separate sensitivity exercise.\n\n")
      display(weekly_input_audit)
      cat("\n1. Original marginal fourth moments and restricted training refits\n\n")
      display(moment_summary)
      cat("\nAdmissible refits", length(successful_moment_results), "of", length(moment_targets),
          "| Both training margins finite", length(finite_pair_ids), "of 120 pair-hours\n")
      if (!refit_complete) display(moment_task_audit[Valid == FALSE])
      display(finite_forecast_evaluation)
      cat("\n2. Marginal PIT sensitivity using training data only\n\n")
      display(pit_recalibration_summary)
      cat("\n3. Weekly versus fixed ratios on identical price forecast errors\n")
      cat("MSE gain = fixed MSE minus weekly MSE. HE gain is in percentage points.\n")
      cat("Subsets overlap and are descriptive. All 14 pooled results matched Script 16 V2.\n\n")
      display(weekly_ratio_gain[Exposure == "Weekly" | Subset == "All"])
      display(weekly_hedges[Exposure == "Weekly" & Subset %in% c("GAS39", "GAS30")])
      cat("\n4. Seven-day moving blocks with", settings$BootstrapReplications, "replications\n")
      cat("Daily means only. Holm adjustment uses the original full families.\n")
      cat("Pooled hedge MSE, HE and realized ES keep the original Script 16 tests.\n")
      cat("Date exclusions are descriptive. P-values refer to the full sample.\n\n")
      display(high_bootstrap_summary)
      display(weekly_stability[
        Domain != "Risk" | (Metric == "FZScoreImprovement" & TailProbability %in% c(0.05, 0.01)),
        .(Domain, Comparison, Exposure, TailProbability, MeanImprovement, JanJun,
          JulNov06, WithoutLargestFive, BootstrapPValueHolm, HighReplicationFamilyHolm)
      ])
      cat("\n5. Joint VaR-ES tests reproduced from the hourly risk records\n")
      cat("Rejection indicates miscalibration. Positive VaR gaps mean too many hits.\n")
      cat("ES residual = ES - VaR - positive excess loss divided by tail probability.\n")
      cat("The ES component also depends on the VaR forecast.\n\n")
      display(calibration_check[, .(
        Available = sum(is.finite(JointHolm)),
        Rejected = sum(JointHolm < 0.05, na.rm = TRUE)
      ), by = .(TailProbability, BlockLength)][order(-TailProbability, BlockLength)])
      cat("\nIncreased replications at seven days. Each component has its own Holm family.\n\n")
      display(calibration_high[TailProbability %in% c(0.05, 0.01),
        .(Benchmark, Exposure, TailProbability, VaRGapPP, MeanESResidual,
          ESWithoutLargestFive, JointHolm, VaRHolm, ESHolm)])
      cat("\n6. Targeted Monte Carlo checks on six matched routes\n")
      cat("Completed", length(valid_simulation_ids), "of", length(simulation_ids),
          "targets. Complete pair-hour-dates", nrow(complete_target_keys), "\n")
      cat("These are selected dates. The six-market check uses the implied pair margin.\n\n")
      cat("Mean absolute difference between the two independent batches.\n")
      cat("Detailed results for the regular dates and flagged cases are in Table 40.\n\n")
      display(dcast(
        independent_precision[
          Metric %in% c("CRPS", "HedgeRatio", "ES01Lower", "ES99Upper")
        ],
        Strategy + Draws ~ Metric, value.var = "AbsoluteBatchDifference",
        fun.aggregate = mean
      ))
      cat("\nSource checkpoints and logs verified unchanged.\n")
    })
  })

  checkpoint$ReviewLines <- review_lines
  checkpoint$ElapsedBeforeSave <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

  announce("Saving final robustness checkpoint.")
  save_new(checkpoint, pending_path)
  checkpoint_hash <- md5(pending_path)

################################################################################
# 25.3 Memory Management
################################################################################

  rm(
    checkpoint,
    original_fits,
    moment_results,
    successful_moment_results,
    marginal_records,
    marginal_lookup,
    bivariate_parameters,
    multivariate_parameters,
    historical_sensitivity,
    historical_full,
    simulation_routes,
    simulation_targets,
    matched_high_precision,
    simulation_long,
    benchmark_forecasts,
    original_hedges,
    daily_loss_differentials
  )

  invisible(gc())

################################################################################
# 25.4 Checkpoint Validation
################################################################################

  checkpoint_check <- readRDS(pending_path)

  stopifnot(
    isTRUE(checkpoint_check$RobustnessAnalysisCompleted),
    isTRUE(checkpoint_check$NumericalValidationCompleted),
    identical(checkpoint_check$SourceMD5, source_hashes),
    nrow(checkpoint_check$OriginalMomentAudit) == 144L,
    nrow(checkpoint_check$HighReplicationBootstrap) == n_registered,
    nrow(checkpoint_check$HighReplicationHeadlineResults) == 12L,
    identical(checkpoint_check$ManifestMD5, manifest_hash)
  )

  rm(checkpoint_check)
  invisible(gc())

  announce("Independent robustness checkpoint validation: PASSED")
  stopifnot(!file.exists(checkpoint_path), file.rename(pending_path, checkpoint_path))

################################################################################
# 25.5 Completion Record
################################################################################

  runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))
  summary17$RuntimeSeconds <- runtime
  summary17$RuntimeHours <- runtime / 3600
  summary17$CheckpointSizeMB <- file.info(checkpoint_path)$size / 1024^2
  summary17$CheckpointMD5 <- checkpoint_hash

  stopifnot(
    identical(source_hashes, setNames(md5(source_paths), names(source_paths))),
    identical(source_log_hashes, setNames(md5(source_logs), names(source_logs)))
  )

  write_table(summary17, "42_FinalRobustnessAnalysisSummary")
  publish_results(summary17, review_lines)


################################################################################
# 26. CONSOLE RESULTS
################################################################################

################################################################################
# 26.1 Fourth Moments and Restricted Samples
################################################################################

  cat("\n============================================================\n")
  cat("FINAL ROBUSTNESS ANALYSIS RESULTS\n")
  cat("============================================================\n")

  cat("\nORIGINAL FOURTH-MOMENT CONDITIONS\n")
  print(moment_summary, digits = 8)

  cat("\nRESTRICTED MARGINAL REFITS\n")
  print(moment_task_audit[, .(Models = .N), by = Valid])

  cat("\nFINITE-MOMENT SUBSET FORECAST PERFORMANCE\n")
  print(finite_forecast_evaluation[order(CRPS)], digits = 8)

  cat("\nFINITE-MOMENT SUBSET HEDGE PERFORMANCE\n")

  print(
    finite_hedge_evaluation[
      order(-VarianceHedgeEffectiveness),
      .(
        Strategy,
        Observations,
        MarketHourRelationships,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness
      )
    ],
    digits = 8,
    nrows = 100L
  )

################################################################################
# 26.2 Hedge Comparisons
################################################################################

  cat("\nHISTORICAL HEDGING TIMING AND EWMA SENSITIVITY\n")

  print(
    historical_timing_evaluation[
      order(-VarianceHedgeEffectiveness),
      .(
        EvaluationID,
        VarianceHedgeEffectiveness,
        MSEHedgeEffectiveness,
        PositiveES99,
        NegativeES99
      )
    ],
    digits = 8,
    nrows = 100L
  )

################################################################################
# 26.3 Bootstrap and Simulation Precision
################################################################################

  cat("\nHIGH-REPLICATION BOOTSTRAP SUMMARY\n")
  print(high_bootstrap_summary, digits = 8)

  cat("\nHIGH-REPLICATION HEADLINE RESULTS\n")

  print(
    high_replication_headlines[,
      .(
        Domain,
        Comparison,
        TailProbability,
        MeanImprovement,
        BootstrapPValue,
        HighReplicationBootstrapPValue,
        HighReplicationFamilyHolm,
        HighReplicationDomainHolm
      )
    ],
    digits = 8,
    nrows = 100L
  )

  cat("\nMONTE CARLO PRECISION SUMMARY\n")

  print(
    independent_precision[
      Metric %in% c("HedgeRatio", "ES99Upper"),
      .(
        Observations = .N,
        MeanAbsoluteBatchDifference = mean(AbsoluteBatchDifference),
        MaximumAbsoluteBatchDifference = max(AbsoluteBatchDifference)
      ),
      by = .(Metric, Draws)
    ],
    digits = 8
  )

################################################################################
# 26.4 Final Checks
################################################################################

  cat("\n============================================================\n")
  cat("FINAL ROBUSTNESS SUMMARY\n")
  cat("============================================================\n")
  print(summary17, digits = 8, row.names = FALSE)

  cat("\nFINAL VALIDATION\n")
  cat("Original source checkpoints unchanged: TRUE\n")
  cat("Original primary specifications retained: TRUE\n")
  cat("Original primary results changed: FALSE\n")
  cat("Original marginal and copula forecasts retained: TRUE\n")
  cat("Fourth-moment sensitivity completed: TRUE\n")
  cat("Historical timing sensitivity completed: TRUE\n")
  cat("Higher-replication bootstrap completed: TRUE\n")
  cat("Targeted simulation analysis completed: TRUE\n")
  cat("All restricted marginal refits successful:", refit_complete, "\n")
  cat("All targeted simulations successful:", simulation_complete, "\n")
  cat("Full joint multivariate resimulation performed: FALSE\n")
  cat("Restricted marginal models forecast OOS: FALSE\n")
  cat("Copulas reestimated on recalibrated PITs: FALSE\n")
  cat("Retrospective robustness analysis: TRUE\n")
  cat("\nRuntime seconds:", round(runtime, 2), "\n")
  cat("Runtime minutes:", round(runtime / 60, 2), "\n")
  cat("Runtime hours:", round(runtime / 3600, 3), "\n")
  cat("Final checkpoint size (MB):", round(summary17$CheckpointSizeMB, 2), "\n")
  cat("\nFinal checkpoint:", checkpoint_path, "\n")
  cat("Computation cache:", run_dir, "\n")
  cat("Completion record:", completion, "\n")

  cat("\n============================================================\n")
  cat(
    "\nScript 17 robustness analysis completed.",
    "\nReview all robustness results and failed-task audits.",
    "\nProceed to Script 18 after reviewing the robustness conclusions.",
    "\n"
  )
  invisible(summary17)
}


################################################################################
# 27. MAIN ROBUSTNESS ANALYSIS AND REFIT REVIEW
################################################################################

################################################################################
# 27.1 Run the Main Robustness Analysis
################################################################################

# Keep the V1 files for the comparison with the revised refits in Section 28.
run_robustness_weekly()

################################################################################
# 27.2 Review Files
################################################################################

project_dir <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())

results_dir <- file.path(
  project_dir,
  "04_Results",
  "17_RobustnessAnalysis_Weekly365"
)

tables_dir <- file.path(results_dir, "Tables")

################################################################################
# 27.3 Weekly Robustness Review
################################################################################

review_file <- file.path(results_dir, "17_Weekly365_Review.txt")
stopifnot(file.exists(review_file))

cat(readLines(review_file, warn = FALSE), sep = "\n")

################################################################################
# 27.4 Restricted Models Without a Valid Solver
################################################################################

# A V1 task can fail when saving the results even if one solver found
# an admissible fit. Here we count only series with no valid attempt.
# Section 28 uses the full set of failed tasks from the V1 checkpoint.
attempts_file <- file.path(
  tables_dir,
  "06_RestrictedFourthMomentOptimizationAttempts.csv"
)

stopifnot(file.exists(attempts_file))
attempts <- read.csv(attempts_file, stringsAsFactors = FALSE)

successful_models <- unique(attempts$SeriesID[attempts$Valid %in% TRUE])
failed_models <- setdiff(unique(attempts$SeriesID), successful_models)

failed_attempts <- attempts[
  attempts$SeriesID %in% failed_models,
  c("SeriesID", "Solver", "Valid", "Reason")
]

################################################################################
# 27.5 Failed Models and Reasons for Rejection
################################################################################

cat("\n\n", "UNSUCCESSFUL RESTRICTED MARGINAL MODELS", "\n\n")
print(failed_models)

cat("\n", "TOTAL UNSUCCESSFUL MODELS", length(failed_models), "\n\n")
print(failed_attempts, row.names = FALSE)

cat("\n", "DISTRIBUTION OF FAILURE REASONS", "\n\n")
print(table(failed_attempts$Reason, useNA = "ifany"))


################################################################################
# 28. RESTRICTED REFITS FOR FAILED MODELS
################################################################################

################################################################################
# 28.1 Working Directory and Session Settings
################################################################################

# The V2 console also refers to the project folder as Section 17.1.
repair_restricted_refits <- function(
    PROJECT_DIR = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
) {
  parent <- "17_RobustnessAnalysis_Weekly365"
  current <- paste0(parent, "_v2")
  version <- paste0(parent, "_V2")
  cp_name <- "RobustnessAnalysisCheckpoint.rds"
  parent_path <- file.path("06_Checkpoints", parent, cp_name)

  if (!file.exists(file.path(PROJECT_DIR, parent_path)) && file.exists(parent_path)) {
    PROJECT_DIR <- getwd()
  }

  if (!file.exists(file.path(PROJECT_DIR, parent_path))) {
    stop("Check PROJECT_DIR in Section 17.1. Required file is ", parent_path)
  }

  previous_directory <- setwd(PROJECT_DIR)
  on.exit(setwd(previous_directory), add = TRUE)
  started <- Sys.time()

  cat("\nSCRIPT 17 | WEEKLY365 | RESTRICTED REFIT REPAIR V2\n")
  cat("Project folder  ", getwd(), "\n", sep = "")
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(rugarch)
  })
  old_options <- options(width = 145, digits = 8)
  on.exit(options(old_options), add = TRUE)

  if (.Platform$OS.type == "unix" && isTRUE(capabilities("cairo"))) {
    old_bitmap <- options(bitmapType = "cairo")
    on.exit(options(old_bitmap), add = TRUE)
  }
  previous_threads <- data.table::getDTthreads()
  data.table::setDTthreads(2L)
  on.exit(data.table::setDTthreads(previous_threads), add = TRUE)
  previous_rng <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  }

  on.exit({
    do.call(RNGkind, as.list(previous_rng))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)


  old_threads <- Sys.getenv(
    c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"),
    unset = NA_character_
  )

  on.exit({
    Sys.unsetenv(names(old_threads)[is.na(old_threads)])
    if (any(!is.na(old_threads))) {
      do.call(Sys.setenv, as.list(old_threads[!is.na(old_threads)]))
    }
  }, add = TRUE)
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

################################################################################
# 28.2 File Locations and Output Checks
################################################################################

  source_paths <- c(
    Script17 = parent_path,
    Log17 = file.path("07_Logs", paste0(parent, "_Completed.csv")),
    MarginalDiagnostics = file.path(
      "06_Checkpoints", "03_MarginalDiagnostics", "MarginalDiagnosticsCheckpoint.rds"
    )
  )
  out <- file.path("04_Results", current)
  tab <- file.path(out, "Tables")
  fig <- file.path(out, "Figures")
  cpdir <- file.path("06_Checkpoints", current)
  checkpoint_path <- file.path(cpdir, cp_name)
  completion <- file.path("07_Logs", paste0(current, "_Completed.csv"))
  review_path <- file.path(out, "17_Weekly365_Review.txt")

  if (!all(file.exists(source_paths))) {
    stop("Missing input files\n", paste(source_paths[!file.exists(source_paths)], collapse = "\n"))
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

  show_results <- function(x) {
    cat("\nSCRIPT 17 V2 | RESTRICTED REFITS | FINAL CHECK\n\n")
    print(as.data.frame(x$RefitRepair$Audit), row.names = FALSE)
    cat("\nCounts and training-sample diagnostics\n\n")
    print(x$Summary[, c(
      "RestrictedMarginalRefitTargets", "SuccessfulRestrictedMarginalRefits",
      "FailedRestrictedMarginalRefits", "RestrictedOptimizationAttempts",
      "MaximumRestrictedFourthMomentRadius", "MeanRestrictedBICDifference",
      "FiniteFourthMomentPairHours"
    )], row.names = FALSE)
    failed <- x$RestrictedMomentTaskAudit[Valid == FALSE, SeriesID]
    if (length(failed)) {
      cat("\nChecks for series without admissible fits\n\n")
      print(as.data.frame(
        x$RestrictedMomentAttempts[
          SeriesID %in% failed,
          .(SeriesID, Solver, Reason, FailedChecks, MinimumARRoot,
            MinimumMARoot, FourthMomentRadius)
        ]
      ), row.names = FALSE)
    }
    cat("\nVerified the saved fits, solver decisions and unchanged input hashes.\n")
    cat("V2 checkpoint  ", checkpoint_path, "\n", sep = "")
    cat("V2 review      ", review_path, "\n", sep = "")
  }

################################################################################
# 28.3 Original Checkpoint and Estimation Sample
################################################################################

  input_hashes <- setNames(md5(source_paths), names(source_paths))

  check_inputs <- function() {
    stopifnot(identical(md5(source_paths), unname(input_hashes)))
  }
  record <- fread(source_paths[["Log17"]])
  stopifnot(
    nrow(record) == 1L,
    isTRUE(record$Completed),
    identical(record$CheckpointMD5, input_hashes[["Script17"]])
  )
  v1 <- readRDS(parent_path)
  settings <- v1$Settings

  stopifnot(
    isTRUE(v1$RobustnessAnalysisCompleted),
    isTRUE(v1$NumericalValidationCompleted),
    isTRUE(v1$AllTargetedSimulationsSuccessful),
    identical(settings$Version, paste0(parent, "_V1")),
    identical(v1$Summary$Version, settings$Version),
    identical(v1$SourceMD5[["MarginalDiagnostics"]], input_hashes[["MarginalDiagnostics"]]),
    settings$WindowDays == 365L, settings$RefitDays == 7L,
    settings$BootstrapReplications == 49999L,
    settings$RestrictedMomentUpperBound == 0.98,
    settings$Seed == 2027L,
    nrow(v1$WeeklySchedule) == 45L,
    nrow(v1$HighReplicationBootstrap) == v1$Summary$RegisteredSeries,
    nrow(v1$HighReplicationJointCalibration) == 48L,
    length(v1$FiniteMomentPairIDs) == v1$Summary$FiniteFourthMomentPairHours,
    isFALSE(v1$RestrictedMarginalModelsForecastOOS)
  )

  tasks <- copy(as.data.table(v1$RestrictedMomentTaskAudit))
  attempts <- copy(as.data.table(v1$RestrictedMomentAttempts))
  comparisons <- copy(as.data.table(v1$RestrictedMomentSummary))
  ids <- v1$OriginalMomentAudit[FiniteShockFourth == FALSE, SeriesID]
  keep <- tasks[Valid == TRUE, SeriesID]
  retry <- tasks[Valid == FALSE, SeriesID]
  solver_names <- c("nlminb", "solnp", "hybrid")

  validate_attempts <- function(a, target) {
    stopifnot(
      nrow(a) == length(target) * length(solver_names),
      setequal(a$SeriesID, target),
      all(a$Solver %in% solver_names),
      !anyDuplicated(a, by = c("SeriesID", "Solver")),
      is.logical(a$Valid), !anyNA(a$Valid),
      is.numeric(a$LogLikelihood),
      all(is.finite(a[Valid == TRUE, LogLikelihood]))
    )
  }
  validate_attempts(attempts, ids)
  with_valid <- unique(attempts[Valid == TRUE, SeriesID])
  stopifnot(
    length(ids) == v1$Summary$RestrictedMarginalRefitTargets,
    setequal(ids, tasks$SeriesID), !anyDuplicated(tasks$SeriesID),
    !anyNA(tasks$Valid), !anyDuplicated(ids),
    length(keep) == v1$Summary$SuccessfulRestrictedMarginalRefits,
    length(retry) == v1$Summary$FailedRestrictedMarginalRefits,
    setequal(keep, names(v1$RestrictedMomentFits)),
    setequal(keep, comparisons$SeriesID), !anyDuplicated(comparisons$SeriesID),
    all(keep %in% with_valid)
  )

  if (!length(retry)) stop("The source run has no failed refits.")

  cat("\nV1 saved fits                    ", length(keep),
      "\nV1 series with a valid solver    ", length(with_valid),
      "\nV1 valid series missing a fit    ", length(setdiff(with_valid, keep)),
      "\nV1 series with no valid solver   ", length(setdiff(ids, with_valid)),
      "\nFailed tasks to revisit          ", length(retry), "\n", sep = "")

  if (file.exists(completion) && !file.exists(checkpoint_path)) {
    stop("The V2 log exists without its checkpoint. Check the V2 folder.")
  }

  for (folder in c(cpdir, tab, fig)) {
    if (!dir.exists(folder)) {
      stopifnot(dir.create(folder, recursive = TRUE))
    }
  }
  diagnostics <- readRDS(source_paths[["MarginalDiagnostics"]])
  original_fits <- diagnostics$SelectedFits
  stopifnot(
    isTRUE(diagnostics$PITDiagnosticsCompleted),
    length(original_fits) == 144L,
    setequal(names(original_fits), v1$OriginalMomentAudit$SeriesID)
  )

  rm(diagnostics)
  invisible(gc())

################################################################################
# 28.4 Fourth Moments of Standardised Innovations
################################################################################

  innovation_fourth_moment <- function(
      distribution,
      shape = NA_real_,
      skew = NA_real_
  ) {
    if (distribution == "norm") {
      return(3)
    }
    if (!distribution %in% c("std", "sstd")) {
      stop("Unsupported marginal distribution: ", distribution)
    }
    stopifnot(is.finite(shape), shape > 2)
    if (shape <= 4) {
      return(Inf)
    }
    if (distribution == "std") {
      return(3 * (shape - 2) / (shape - 4))
    }
    stopifnot(is.finite(skew), skew > 0)
    k <- 1:4
    absolute_moments <- exp(
      k / 2 * log(shape - 2) +
        lgamma((k + 1) / 2) +
        lgamma((shape - k) / 2) - lgamma(shape / 2) - log(pi) / 2
    )
    raw_moments <-
      absolute_moments * (skew^(k + 1) + (-1)^k * skew^(-k - 1)) / (skew + 1 / skew)
    variance <- raw_moments[2L] - raw_moments[1L]^2
    stopifnot(is.finite(variance), variance > 0)
    fourth <-
      (
        raw_moments[4L] -
          4 *
          raw_moments[1L] *
          raw_moments[3L] +
          6 * raw_moments[1L]^2 * raw_moments[2L] - 3 * raw_moments[1L]^4
      ) /
      variance^2
    stopifnot(is.finite(fourth), fourth >= 1)
    fourth
  }

################################################################################
# 28.5 GARCH Fourth-Moment Condition
################################################################################

  fourth_spectral_radius <- function(alpha, beta, kurtosis) {
    stopifnot(
      length(alpha) >= 1L,
      all(is.finite(alpha)),
      all(is.finite(beta)),
      all(alpha >= 0),
      all(beta >= 0)
    )
    if (!is.finite(kurtosis)) {
      return(Inf)
    }
    P <- length(alpha)
    Q <- length(beta)
    dimension <- P + Q
    parameters <- c(alpha, beta)
    A0 <- matrix(0, nrow = dimension, ncol = dimension)
    A1 <- matrix(0, nrow = dimension, ncol = dimension)
    A1[1L, ] <- parameters
    if (Q > 0L) A0[P + 1L, ] <- parameters
    if (P > 1L) {
      for (i in 2:P) {
        A0[i, i - 1L] <- 1
      }
    }
    if (Q > 1L) {
      for (j in 2:Q) {
        A0[P + j, P + j - 1L] <- 1
      }
    }
    expected_kronecker <- kronecker(A0, A0) +
      kronecker(A0, A1) +
      kronecker(A1, A0) +
      kurtosis * kronecker(A1, A1)
    eigenvalues <- eigen(expected_kronecker, only.values = TRUE)$values
    max(Mod(eigenvalues))
  }

################################################################################
# 28.6 Moment Checks for Each Fit
################################################################################

  audit_fit_moments <- function(fit, id) {
    cf <- coef(fit)
    distribution <- fit@model$modeldesc$distribution
    alpha <- unname(cf[grepl("^alpha[0-9]+$", names(cf))])
    beta <- unname(cf[grepl("^beta[0-9]+$", names(cf))])
    shape <- if ("shape" %in% names(cf)) {
      unname(cf["shape"])
    } else {
      NA_real_
    }
    skew <- if ("skew" %in% names(cf)) {
      unname(cf["skew"])
    } else {
      1
    }
    kappa <- innovation_fourth_moment(distribution, shape, skew)
    rho4 <- fourth_spectral_radius(alpha, beta, kappa)
    persistence <- sum(alpha, beta)
    data.table(
      SeriesID = id,
      Distribution = distribution,
      Shape = shape,
      Skew = skew,
      GARCHOrderP = length(alpha),
      GARCHOrderQ = length(beta),
      Persistence = persistence,
      InnovationFourthMoment = kappa,
      FourthMomentSpectralRadius = rho4,
      FiniteInnovationFourth = is.finite(kappa),
      FiniteShockSecond = persistence < 1,
      FiniteShockFourth = is.finite(kappa) &
        rho4 < 1,
      NearFourthMomentBoundary = is.finite(rho4) &
        abs(rho4 - 1) <= settings$FourthMomentTolerance
    )
  }

################################################################################
# 28.7 AR and MA Roots
################################################################################

  minimum_root_modulus <- function(parameters, ar = TRUE) {
    if (!length(parameters)) {
      return(Inf)
    }
    polynomial <- if (ar) {
      c(1, -parameters)
    } else {
      c(1, parameters)
    }
    roots <- polyroot(polynomial)
    if (!length(roots)) {
      return(Inf)
    }
    min(Mod(roots))
  }

################################################################################
# 28.8 Restricted Marginal Specification
################################################################################

  make_restricted_specification <- function(original_fit) {
    cf <- coef(original_fit)
    alpha_names <- grep("^alpha[0-9]+$", names(cf), value = TRUE)
    beta_names <- grep("^beta[0-9]+$", names(cf), value = TRUE)
    ar_names <- grep("^ar[0-9]+$", names(cf), value = TRUE)
    ma_names <- grep("^ma[0-9]+$", names(cf), value = TRUE)
    P <- length(alpha_names)
    Q <- length(beta_names)
    p <- length(ar_names)
    q <- length(ma_names)
    original_spec <- getspec(original_fit)
    X <- original_spec@model$modeldata$mexdata
    if (is.null(X)) X <- original_fit@model$modeldata$mexdata
    if (sum(grepl("^mxreg", names(cf))) != (if (is.null(X)) 0L else NCOL(X))) {
      stop("Unable to recover all original mean regressors.")
    }
    if (!is.null(X)) {
      X <- as.matrix(X)
      if (ncol(X) == 0L) {
        X <- NULL
      }
    }
    data <- as.numeric(original_fit@model$modeldata$data)
    if (length(data) != 731L) {
      stop("Original estimation data length is not 731.")
    }
    if (!is.null(X)) {
      stopifnot(nrow(X) == 731L, all(is.finite(X)))
    }
    stopifnot(all(is.finite(data)), P >= 1L)
    alpha <- unname(cf[alpha_names])
    beta <- unname(cf[beta_names])
    weighted <- c(sqrt(3) * alpha, beta)
    weighted <- pmax(weighted, 1e-4)
    allocation <- weighted / sum(weighted)
    budget <- settings$RestrictedMomentUpperBound
    alpha_bounds <- budget * allocation[seq_len(P)] / sqrt(3)
    beta_bounds <- budget * allocation[P + seq_len(Q)]
    bounds <- list()
    for (j in seq_len(P)) {
      bounds[[alpha_names[j]]] <- c(0, alpha_bounds[j])
    }
    for (j in seq_len(Q)) {
      bounds[[beta_names[j]]] <- c(0, beta_bounds[j])
    }
    stopifnot(
      sqrt(3) * sum(alpha_bounds) +
        sum(beta_bounds) <=
        budget + 1e-12
    )
    spec <- ugarchspec(
      variance.model = list(model = "sGARCH", garchOrder = c(P, Q)),
      mean.model = list(
        armaOrder = c(p, q),
        include.mean = "mu" %in% names(cf),
        external.regressors = X
      ),
      distribution.model = "norm"
    )
    setbounds(spec) <- bounds
    start_parameters <- as.list(cf[!names(cf) %in% c("shape", "skew")])
    for (nm in names(bounds)) {
      start_parameters[[nm]] <-
        max(0, min(start_parameters[[nm]], 0.90 * bounds[[nm]][2L]))
    }
    setstart(spec) <- start_parameters
    list(
      Specification = spec,
      Data = data,
      X = X,
      Bounds = bounds,
      Orders = c(p = p, q = q, P = P, Q = Q)
    )
  }

################################################################################
# 28.9 Likelihood and Solver Records
################################################################################

  # A failed solver can return an empty likelihood. Record a single numeric
  # NA so that other solver attempts for the same series remain available.
  safe_likelihood <- function(fit) {
    value <- tryCatch(
      if (inherits(fit, "uGARCHfit")) as.numeric(likelihood(fit)) else NA_real_,
      error = function(e) NA_real_
    )
    if (length(value) == 1L && is.finite(value)) value else NA_real_
  }

  scalar_or_na <- function(value) {
    if (is.numeric(value) && length(value) == 1L) unname(value) else NA_real_
  }

  bind_attempts <- function(rows) {
    rbindlist(rows, use.names = TRUE, fill = TRUE)
  }

  validate_restricted_fit <- function(fit, id) {
    if (!inherits(fit, "uGARCHfit")) {
      return(
        list(
          Valid = FALSE,
          Reason = if (inherits(fit, "error")) conditionMessage(fit) else "NotUGARCHFit"
        )
      )
    }
    if (!isTRUE(convergence(fit) == 0L)) {
      return(list(Valid = FALSE, Reason = "Nonconvergence"))
    }
    cf <- coef(fit)
    if (any(!is.finite(cf)) || !is.finite(safe_likelihood(fit))) {
      return(list(Valid = FALSE, Reason = "NonfiniteParameters"))
    }
    moment <- audit_fit_moments(fit, id)
    ar <- unname(cf[grepl("^ar[0-9]+$", names(cf))])
    ma <- unname(cf[grepl("^ma[0-9]+$", names(cf))])
    min_ar_root <- minimum_root_modulus(ar, TRUE)
    min_ma_root <- minimum_root_modulus(ma, FALSE)
    checks <- c(
      FourthMoment = moment$FiniteShockFourth,
      SecondMoment = moment$FiniteShockSecond,
      ARRoots = min_ar_root > 1 + settings$RootTolerance,
      MARoots = min_ma_root > 1 + settings$RootTolerance,
      PositiveOmega = unname(cf["omega"]) > 0,
      FiniteSigma = all(is.finite(sigma(fit))),
      PositiveSigma = all(sigma(fit) > 0)
    )
    failed <- names(checks)[!checks | is.na(checks)]
    valid <- !length(failed)
    list(
      Valid = valid,
      FailedChecks = paste(failed, collapse = ", "),
      Reason = if (valid) {
        "Admissible"
      } else {
        "MomentOrRootRestrictionFailure"
      },
      Moment = moment,
      MinimumARRoot = min_ar_root,
      MinimumMARoot = min_ma_root
    )
  }

################################################################################
# 28.10 Estimation for One Failed Series
################################################################################

  estimate_restricted_model <- function(id) {
    start <- Sys.time()
    original <- original_fits[[id]]
    attempts <- list()
    result <- tryCatch(
      {
        definition <- make_restricted_specification(original)
        successful_fits <- list()
        solvers <- c("nlminb", "solnp", "hybrid")
        for (j in seq_along(solvers)) {
          solver_name <- solvers[j]
          attempt_start <- Sys.time()
          fit <- tryCatch(
            suppressWarnings(
              ugarchfit(
                spec = definition$Specification,
                data = definition$Data,
                solver = solver_name,
                fit.control = list(
                  stationarity = 1,
                  scale = 0,
                  rec.init = "all"
                )
              )
            ),
            error = function(e) {
              e
            }
          )
          validation <- tryCatch(
            validate_restricted_fit(fit, id),
            error = function(e) {
              list(Valid = FALSE, Reason = conditionMessage(e))
            }
          )
          attempts[[j]] <- data.table(
            SeriesID = id,
            Solver = solver_name,
            Valid = isTRUE(validation$Valid),
            LogLikelihood = safe_likelihood(fit),
            FailedChecks = if (is.null(validation$FailedChecks)) {
              validation$Reason
            } else {
              validation$FailedChecks
            },
            MinimumARRoot = scalar_or_na(validation$MinimumARRoot),
            MinimumMARoot = scalar_or_na(validation$MinimumMARoot),
            FourthMomentRadius = scalar_or_na(validation$Moment$FourthMomentSpectralRadius),
            Reason = validation$Reason,
            RuntimeSeconds = as.numeric(
              difftime(Sys.time(), attempt_start, units = "secs")
            )
          )
          if (isTRUE(validation$Valid)) {
            successful_fits[[solver_name]] <- fit
          }
        }
        if (!length(successful_fits)) {
          list(
            SeriesID = id,
            Valid = FALSE,
            Reason = "NoAdmissibleRestrictedRefit",
            Attempts = bind_attempts(attempts),
            Fit = NULL,
            Summary = NULL
          )
        } else {
          ll <- vapply(successful_fits, safe_likelihood, numeric(1))
          best_solver <- names(which.max(ll))
          best_fit <- successful_fits[[best_solver]]
          validation <- validate_restricted_fit(best_fit, id)
          stopifnot(isTRUE(validation$Valid))
          original_ll <- likelihood(original)
          restricted_ll <- likelihood(best_fit)
          n <- length(definition$Data)
          original_k <- length(coef(original))
          restricted_k <- length(coef(best_fit))
          summary <- data.table(
            SeriesID = id,
            Solver = best_solver,
            OriginalDistribution = original@model$modeldesc$distribution,
            RestrictedDistribution = "norm",
            OriginalLogLikelihood = original_ll,
            RestrictedLogLikelihood = restricted_ll,
            LogLikelihoodDifference = restricted_ll - original_ll,
            OriginalBIC = -2 * original_ll + original_k * log(n),
            RestrictedBIC = -2 * restricted_ll + restricted_k * log(n),
            RestrictedPersistence = validation$Moment$Persistence,
            RestrictedFourthMomentRadius =
              validation$Moment$FourthMomentSpectralRadius,
            FiniteShockFourth = validation$Moment$FiniteShockFourth,
            MinimumARRoot = validation$MinimumARRoot,
            MinimumMARoot = validation$MinimumMARoot,
            Valid = TRUE
          )
          summary[, BICDifference := RestrictedBIC - OriginalBIC]
          list(
            SeriesID = id,
            Valid = TRUE,
            Reason = "Admissible",
            Attempts = bind_attempts(attempts),
            Fit = best_fit,
            Summary = summary
          )
        }
      },
      error = function(e) {
        list(
          SeriesID = id,
          Valid = FALSE,
          Reason = conditionMessage(e),
          Attempts = bind_attempts(attempts),
          Fit = NULL,
          Summary = NULL
        )
      }
    )
    result$RuntimeSeconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    result
  }

################################################################################
# 28.11 Validation of Fits and Summaries
################################################################################

  close_enough <- function(a, b) {
    isTRUE(all.equal(
      as.numeric(a), as.numeric(b), tolerance = 1e-8, check.attributes = FALSE
    ))
  }

  verify_fit <- function(id, a, row, fit) {
    valid_rows <- a[Valid == TRUE]
    stopifnot(
      nrow(valid_rows) > 0L,
      isTRUE(validate_restricted_fit(fit, id)$Valid),
      nrow(row) == 1L, identical(row$SeriesID, id),
      isTRUE(row$Valid), isTRUE(row$FiniteShockFourth),
      identical(fit@model$modeldesc$distribution, "norm"),
      identical(row$Solver, valid_rows$Solver[which.max(valid_rows$LogLikelihood)]),
      close_enough(row$RestrictedLogLikelihood, max(valid_rows$LogLikelihood)),
      close_enough(row$RestrictedLogLikelihood, safe_likelihood(fit)),
      close_enough(row$OriginalLogLikelihood, safe_likelihood(original_fits[[id]])),
      close_enough(row$BICDifference, row$RestrictedBIC - row$OriginalBIC),
      is.finite(row$BICDifference), row$RestrictedFourthMomentRadius < 1
    )
  }

  verify_task <- function(result, id) {
    if (!identical(result$SeriesID, id) ||
        !result$Reason %in% c("Admissible", "NoAdmissibleRestrictedRefit")) {
      stop("Unexpected task error for ", id, "  ", result$Reason)
    }
    a <- result$Attempts
    validate_attempts(a, id)
    stopifnot(
      identical(result$Valid, any(a$Valid)),
      identical(result$Valid, !is.null(result$Fit)),
      identical(result$Valid, !is.null(result$Summary))
    )
    if (result$Valid) {
      verify_fit(id, a, result$Summary, result$Fit)
    } else {
      known <- c("Nonconvergence", "MomentOrRootRestrictionFailure",
                 "NonfiniteParameters")
      if (any(!a$Reason %in% known)) {
        print(a)
        stop("Review solver errors for ", id, " before publishing the repair.")
      }
    }
  }

  verify_checkpoint <- function(x) {
    t <- x$RestrictedMomentTaskAudit
    a <- x$RestrictedMomentAttempts
    b <- x$RestrictedMomentSummary
    fits <- x$RestrictedMomentFits
    ok <- t[Valid == TRUE, SeriesID]
    s <- x$Summary
    validate_attempts(a, ids)
    stopifnot(
      identical(x$RefitRepair$InputHashes, input_hashes),
      identical(x$Settings$Version, version), identical(s$Version, version),
      identical(x$SourceMD5, v1$SourceMD5),
      identical(x$SourceLogMD5, v1$SourceLogMD5),
      identical(x$FiniteMomentPairIDs, v1$FiniteMomentPairIDs),
      identical(x$HighReplicationBootstrap, v1$HighReplicationBootstrap),
      identical(x$HighReplicationJointCalibration, v1$HighReplicationJointCalibration),
      identical(x$WeeklyMatchedHedges, v1$WeeklyMatchedHedges),
      identical(x$WeeklyHighReplicationTests, v1$WeeklyHighReplicationTests),
      identical(s$TotalSuccessfulScenarioDraws, v1$Summary$TotalSuccessfulScenarioDraws),
      !anyDuplicated(t$SeriesID), !anyNA(t$Valid), setequal(ids, t$SeriesID),
      setequal(ok, a[Valid == TRUE, SeriesID]),
      setequal(ok, names(fits)), length(fits) == length(ok),
      setequal(ok, b$SeriesID), nrow(b) == length(ok),
      all(keep %in% ok),
      length(ok) == s$SuccessfulRestrictedMarginalRefits,
      sum(!t$Valid) == s$FailedRestrictedMarginalRefits,
      identical(x$AllRestrictedRefitsSuccessful, all(t$Valid)),
      identical(s$AllRestrictedRefitsSuccessful, all(t$Valid)),
      nrow(a) == s$RestrictedOptimizationAttempts,
      close_enough(s$MaximumRestrictedFourthMomentRadius, max(b$RestrictedFourthMomentRadius)),
      close_enough(s$MeanRestrictedBICDifference, mean(b$BICDifference)),
      file.exists(x$ManifestPath), identical(md5(x$ManifestPath), x$ManifestMD5)
    )
    for (id in ok) {
      verify_fit(id, a[SeriesID == id], b[SeriesID == id], fits[[id]])
    }
  }

################################################################################
# 28.12 Saved Results and Outstanding Refits
################################################################################

  # Retry only unsuccessful V1 refits. Check each saved retry before reuse.
  if (file.exists(checkpoint_path)) {
    updated <- readRDS(checkpoint_path)
    verify_checkpoint(updated)
    if (file.exists(completion)) {
      verified <- fread(completion)
      stopifnot(
        nrow(verified) == 1L, isTRUE(verified$Completed),
        identical(verified$CheckpointMD5, md5(checkpoint_path)),
        identical(verified$ParentCheckpointMD5, input_hashes[["Script17"]])
      )
      check_inputs()
      cat("\nPreviously completed V2 verified. No models were estimated.\n")
      show_results(updated)
      return(invisible(verified))
    }
    cat("\nResuming the export of the verified V2 checkpoint.\n")
  } else {
    settings$Version <- version
    manifest <- list(
      Settings = settings,
      InputHashes = input_hashes,
      SourceMD5 = v1$SourceMD5,
      SourceLogMD5 = v1$SourceLogMD5,
      ParentManifestMD5 = v1$ManifestMD5,
      ParentManifestPath = v1$ManifestPath,
      RepairSeries = retry,
      RepairWorkers = 1L,
      RNG = RNGkind(),
      RVersion = R.version.string,
      PackageVersions = sapply(
        c("rugarch", "Rsolnp", "data.table"),
        function(p) as.character(packageVersion(p))
      )
    )
    temp_manifest <- tempfile(tmpdir = cpdir)
    on.exit(unlink(temp_manifest), add = TRUE)
    saveRDS(manifest, temp_manifest, compress = FALSE)
    manifest_hash <- md5(temp_manifest)
    cache <- file.path(cpdir, "ComputationCache", manifest_hash)
    if (!dir.exists(cache)) stopifnot(dir.create(cache, recursive = TRUE))
    manifest_path <- file.path(cache, "Manifest.rds")
    if (!file.exists(manifest_path)) {
      stopifnot(file.rename(temp_manifest, manifest_path))
    }
    stopifnot(
      identical(md5(manifest_path), manifest_hash),
      identical(readRDS(manifest_path), manifest)
    )
    repaired <- setNames(vector("list", length(retry)), retry)
    resumed <- setNames(logical(length(retry)), retry)
    cat("\nRunning only previously unsuccessful training refits.\n")
    for (id in retry) {
      stopifnot(grepl("^[A-Za-z0-9_-]+$", id))
      path <- file.path(cache, paste0(id, ".rds"))
      resumed[id] <- file.exists(path)
      cat(sprintf("\n[%02d/%02d] %s  ", match(id, retry), length(retry), id))
      flush.console()
      if (resumed[id]) {
        result <- readRDS(path)
        stopifnot(identical(result$ManifestMD5, manifest_hash))
        verify_task(result, id)
      } else {
        set.seed(settings$Seed + match(id, names(original_fits)))
        result <- estimate_restricted_model(id)
        result$ManifestMD5 <- manifest_hash
        verify_task(result, id)
        save_new(result, path)
      }
      repaired[[id]] <- result
      cat(sprintf(
        "%s | %s | %.2f sec\n",
        if (resumed[id]) "RESUMED" else "RETRIED",
        if (result$Valid) result$Summary$Solver else result$Reason,
        result$RuntimeSeconds
      ))
      flush.console()
    }

################################################################################
# 28.13 Original Fits and Verified Retries
################################################################################

    # Keep the original successful fits. Save the combined results under V2
    # so that the first checkpoint remains available to Script 18.
    audit <- tasks[SeriesID %in% retry, .(
      SeriesID,
      V1BindingError = grepl("columns.*inconsistent|fill=TRUE", Reason),
      V1ValidSolver = SeriesID %in% with_valid
    )]
    audit[, V2ValidFit := vapply(repaired[SeriesID], function(x) x$Valid, logical(1))]
    audit[, V2Solver := vapply(
      repaired[SeriesID],
      function(x) if (x$Valid) x$Summary$Solver else NA_character_,
      character(1)
    )]
    if (any(audit$V1ValidSolver & !audit$V2ValidFit)) {
      print(audit)
      stop("A previously valid solver could not be reproduced. Review the V2 cache before proceeding.")
    }
    replacement_tasks <- rbindlist(lapply(repaired, function(x) {
      data.table(
        SeriesID = x$SeriesID,
        Valid = x$Valid,
        Recovered = unname(resumed[x$SeriesID]),
        Reason = x$Reason,
        RuntimeSeconds = x$RuntimeSeconds
      )
    }))
    new_tasks <- rbindlist(
      list(tasks[SeriesID %in% keep], replacement_tasks),
      use.names = TRUE
    )[match(ids, SeriesID)]
    new_attempts <- bind_attempts(list(
      attempts[SeriesID %in% keep],
      bind_attempts(lapply(repaired, function(x) x$Attempts))
    ))
    new_attempts <- new_attempts[
      order(match(SeriesID, ids), match(Solver, solver_names))
    ]
    successful <- Filter(function(x) isTRUE(x$Valid), repaired)
    new_fits <- c(v1$RestrictedMomentFits, lapply(successful, function(x) x$Fit))
    new_fits <- new_fits[new_tasks[Valid == TRUE, SeriesID]]
    new_summary <- rbindlist(
      c(list(comparisons), lapply(successful, function(x) x$Summary)),
      use.names = TRUE
    )
    new_summary <- new_summary[match(names(new_fits), SeriesID)]
    stopifnot(
      identical(new_fits[keep], v1$RestrictedMomentFits[keep]),
      !anyNA(new_summary$SeriesID)
    )
    updated <- v1
    updated$Settings <- settings
    updated$ManifestMD5 <- manifest_hash
    updated$ManifestPath <- manifest_path
    updated$ReviewPath <- review_path
    updated$RestrictedMomentTaskAudit <- new_tasks
    updated$RestrictedMomentAttempts <- new_attempts
    updated$RestrictedMomentSummary <- new_summary
    updated$RestrictedMomentFits <- new_fits
    updated$AllRestrictedRefitsSuccessful <- all(new_tasks$Valid)
    updated$RefitRepair <- list(
      InputHashes = input_hashes,
      ParentCheckpointPath = parent_path,
      ParentManifestPath = v1$ManifestPath,
      ParentManifestMD5 = v1$ManifestMD5,
      Audit = audit,
      RetryAttempts = length(retry) * length(solver_names),
      V1Saved = length(keep),
      V1ValidSolverSeries = length(with_valid)
    )
    s <- copy(v1$Summary)
    s$Script <- current
    s$Version <- version
    s$SuccessfulRestrictedMarginalRefits <- length(new_fits)
    s$FailedRestrictedMarginalRefits <- sum(!new_tasks$Valid)
    s$RestrictedOptimizationAttempts <- nrow(new_attempts)
    s$MaximumRestrictedFourthMomentRadius <- max(new_summary$RestrictedFourthMomentRadius)
    s$MeanRestrictedBICDifference <- mean(new_summary$BICDifference)
    s$AllRestrictedRefitsSuccessful <- all(new_tasks$Valid)
    s$ParentCheckpointMD5 <- input_hashes[["Script17"]]
    s$ParentRuntimeSeconds <- record$RuntimeSeconds
    s$RetriedSeries <- length(retry)
    s$RetryAttempts <- updated$RefitRepair$RetryAttempts
    updated$Summary <- s

################################################################################
# 28.14 Updated Review and Checkpoint
################################################################################

    old <- v1$ReviewLines
    start_row <- grep("^Admissible refits", old)
    end_row <- grep("^2[.] Marginal PIT", old)
    stopifnot(length(start_row) == 1L, length(end_row) == 1L, start_row < end_row)
    old[1L] <- "SCRIPT 17 | ROBUSTNESS ANALYSIS | WEEKLY365 | V2"
    old[old == "Source checkpoints and logs verified unchanged."] <-
      "V1 verified its original sources. V2 verified its three read-only inputs."
    replacement <- capture.output({
      cat("Admissible refits", length(new_fits), "of", length(ids),
          "| Both training margins finite", length(v1$FiniteMomentPairIDs), "of 120 pair-hours\n")
      cat("V1 saved", length(keep), "fits. V2 retried", length(retry), "failed tasks.\n\n")
      print(as.data.frame(audit), row.names = FALSE)
      if (any(!new_tasks$Valid)) {
        cat("\nRemaining failures\n")
        print(as.data.frame(new_tasks[Valid == FALSE]), row.names = FALSE)
      }
      cat("\nMean restricted minus original BIC  ", s$MeanRestrictedBICDifference,
          "\nMaximum fourth-moment radius       ", s$MaximumRestrictedFourthMomentRadius,
          "\n\nOriginal finite-moment subset\n", sep = "")
      print(as.data.frame(v1$FiniteMomentForecastEvaluation), row.names = FALSE)
      cat("\n")
    })
    updated$ReviewLines <- c(
      old[seq_len(start_row - 1L)], replacement, old[end_row:length(old)]
    )
    updated$RefitRepair$SecondsBeforeSave <- as.numeric(
      difftime(Sys.time(), started, units = "secs")
    )
    updated$ElapsedBeforeSave <-
      record$RuntimeSeconds + updated$RefitRepair$SecondsBeforeSave
    verify_checkpoint(updated)
    check_inputs()
    staged <- tempfile(tmpdir = cpdir, fileext = ".rds")
    on.exit(unlink(staged), add = TRUE)
    saveRDS(updated, staged)
    updated <- readRDS(staged)
    verify_checkpoint(updated)
    stopifnot(!file.exists(checkpoint_path), file.rename(staged, checkpoint_path))
  }

################################################################################
# 28.15 Revised Tables and BIC Figure
################################################################################

  write_table(updated$RestrictedMomentTaskAudit, "04_RestrictedMomentRefitTaskAudit")
  write_table(updated$RefitRepair$Audit, "04b_RestrictedRefitRepair")
  write_table(
    updated$RestrictedMomentSummary,
    "05_RestrictedFourthMomentModelComparison"
  )
  write_table(
    updated$RestrictedMomentAttempts,
    "06_RestrictedFourthMomentOptimizationAttempts"
  )
  writeLines(updated$ReviewLines, review_path)
  restricted_moment_summary <- updated$RestrictedMomentSummary
  model_identity <- updated$OriginalMomentAudit[, .(SeriesID, Zone, PH)]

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

  if (nrow(restricted_moment_summary)) {
    moment_refit_plot <- merge(
      restricted_moment_summary,
      model_identity,
      by = "SeriesID"
    )
    p2 <- ggplot(moment_refit_plot, aes(x = Zone, y = BICDifference, fill = Zone)) +
      geom_boxplot(show.legend = FALSE) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      labs(x = NULL, y = "Restricted minus original BIC") +
      theme_thesis
    save_figure(p2, "02_RestrictedMarginalBICSensitivity.png")
  }

################################################################################
# 28.16 Final Input Checks and Completion Record
################################################################################

  final <- copy(updated$Summary)
  final$RepairSecondsBeforeSave <- updated$RefitRepair$SecondsBeforeSave
  final$RuntimeSeconds <- updated$ElapsedBeforeSave
  final$RuntimeHours <- final$RuntimeSeconds / 3600
  final$CheckpointSizeMB <- file.info(checkpoint_path)$size / 1024^2
  final$CheckpointMD5 <- md5(checkpoint_path)
  write_table(final, "42_FinalRobustnessAnalysisSummary")
  staged_log <- tempfile(tmpdir = dirname(completion), fileext = ".csv")
  on.exit(unlink(staged_log), add = TRUE)
  fwrite(final, staged_log)
  verified <- fread(staged_log)
  check_inputs()
  stopifnot(
    nrow(verified) == 1L, isTRUE(verified$Completed),
    identical(verified$CheckpointMD5, md5(checkpoint_path)),
    verified$SuccessfulRestrictedMarginalRefits == length(updated$RestrictedMomentFits),
    !file.exists(completion),
    file.rename(staged_log, completion)
  )
  show_results(updated)
  invisible(final)
}

################################################################################
# 28.17 Run the Restricted Refits
################################################################################

repair_restricted_refits()


################################################################################
# 29. EXTENDED DEPENDENCE ROBUSTNESS
################################################################################

################################################################################
# 29.1 Project Folder and Numerical Checks
################################################################################

# The saved files and console retain the original section number 17.15.
run_1715 <- function(
    PROJECT_DIR = Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())
) {
  check <- function(ok, msg) {
    if (!isTRUE(ok)) stop("17.15 | ", msg, call. = FALSE)
  }

  same <- function(x, y, label, tol = 1e-8) {
    check(length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) &&
            all(abs(x-y) <= tol * pmax(1, abs(x), abs(y))),
          paste("Mismatch in", label))
  }

################################################################################
# 29.2 Sensitivity Tables from Script 16
################################################################################

  rel <- "04_Results/16_StatisticalInference_Weekly365_v2/GAS_Extension"

  if (!dir.exists(file.path(PROJECT_DIR, rel)) &&
      dir.exists(file.path(getwd(), rel))) PROJECT_DIR <- getwd()
  src <- file.path(PROJECT_DIR, rel)
  paths <- c(S16_27 = file.path(src, "Sensitivity.csv"),
             S16_28 = file.path(src, "Bootstrap49999", "Sensitivity.csv"))

  if (!all(file.exists(paths))) {
    stop("17.15 | Check PROJECT_DIR. Missing input(s)\n",
         paste(paths[!file.exists(paths)], collapse = "\n"), call. = FALSE)
  }
  v2 <- "17_RobustnessAnalysis_Weekly365_v2"
  out <- file.path(PROJECT_DIR, "04_Results", v2, "17_15_Dependence")

  hash <- function(p) unname(tools::md5sum(p))
  initial <- hash(paths)
  check(!anyNA(initial), "Cannot read sensitivity files.")
  message("17.15 | Reading saved estimates from ", normalizePath(src))

  read_table <- function(path) {
    utils::read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"),
                    check.names = FALSE)
  }
  a <- read_table(paths[1])
  b <- read_table(paths[2])

################################################################################
# 29.3 V2 Checkpoint and Completion Record
################################################################################

  cp <- file.path(PROJECT_DIR, "06_Checkpoints", v2, "RobustnessAnalysisCheckpoint.rds")
  log17 <- file.path(PROJECT_DIR, "07_Logs", paste0(v2, "_Completed.csv"))
  v2_record <- NULL
  v2_status <- "No V2 files present. Only the two Script 16 exports were checked."

  if (file.exists(cp) || file.exists(log17)) {
    check(file.exists(cp) && file.exists(log17),
          paste("Incomplete V2 file pair. Check", cp, "and", log17))
    v2_record <- read_table(log17)
    check(nrow(v2_record) == 1L && isTRUE(v2_record$Completed) &&
            identical(v2_record$Version, "17_RobustnessAnalysis_Weekly365_V2") &&
            identical(v2_record$CheckpointMD5, hash(cp)),
          "V2 completion record and checkpoint do not match.")
    v2_status <- "V2 completion record and checkpoint checksum verified."
  }
  message("17.15 | ", v2_status)

################################################################################
# 29.4 Comparisons, Outcomes and Block Lengths
################################################################################

  # Each block length has eight comparisons for each of 15 outcomes,
  # plus 15 tests of the gain difference between the two selection groups.
  groups <- c("GAS120_vs_Static", "GAS39_vs_Static", "GAS81_vs_Static",
              "GAS30_vs_SameFamily", "FinalBIC_vs_Static", "FinalAIC_vs_Static",
              "FinalAIC_vs_FinalBIC", "GASOnlyBIC_vs_FinalAIC")
  gap <- "Gain39_minus_Gain81"
  risk <- expand.grid(c("VaR", "JointFZ"), c("Positive", "Negative"),
                      c(90, 95, 99), stringsAsFactors = FALSE)
  metrics <- c("CRPS", "HEpp", "HedgeMSE", do.call(paste, c(risk, sep = "_")))
  blocks <- c(7L, 14L, 28L)

  key <- function(x) {
    paste(x$Comparison, x$Metric, x$BlockDays, sep = "|")
  }

  validate <- function(x, ids, fields, label) {
    grid <- expand.grid(Comparison = ids, Metric = metrics, BlockDays = blocks)
    check(!anyDuplicated(names(x)) && all(c(names(grid), fields) %in% names(x)),
          paste(label, "has missing or duplicate column names."))
    check(!anyDuplicated(key(x)) && setequal(key(x), key(grid)),
          paste(label, "has missing, duplicated or unexpected results."))
    check(all(vapply(x[fields], function(z) is.numeric(z) && all(is.finite(z)),
                     logical(1))), paste(label, "has invalid numeric results."))
  }
  validate(a, groups, c("Gain", "PairHours", "Observations", "Days", "Baseline",
                        "Alternative", "HACP", "HACHolm", "BootstrapHolm"), "16.27")
  validate(b, c(groups, gap), c("Gain", "Draws", "Lower95", "Upper95", "BootstrapSE",
                               "Exceedances", "BootstrapP", "Holm135"), "16.28")
  check(all(c("Holm8","Holm120","HolmGap15") %in% names(b)),
        "Missing Holm columns in 16.28.")
  check(all(a$Days == 310 & a$Observations > 0 & a$Observations <= a$Days*a$PairHours) &&
          all(a$PairHours == c(
            120, 39, 81, 30, 120, 120, 120, 120
          )[match(a$Comparison, groups)]),
        "Unexpected OOS sample or pair-hour counts.")
  check(all(b$Draws == 49999 & b$Lower95 <= b$Upper95 & b$BootstrapSE >= 0 &
              b$Exceedances >= 0 & b$Exceedances <= b$Draws &
              b$Exceedances == floor(b$Exceedances)) &&
          all(a$HACP >= 0 & a$HACP <= 1 & a$BootstrapHolm >= 0 & a$BootstrapHolm <= 1),
        "Check bootstrap draws, confidence intervals or p-values.")
  same(b$BootstrapP, (b$Exceedances + 1)/(b$Draws + 1), "bootstrap p-values", 1e-10)

################################################################################
# 29.5 Pooled Gains and Subgroup Differences
################################################################################

  # The 39 selected series and the other 81 together cover all 120 series.
  # The 30 matched series form a subset of the 39.
  b <- b[order(match(b$Comparison, c(groups, gap)), match(b$Metric, metrics),
               b$BlockDays), ]
  rownames(b) <- NULL
  is_gap <- b$Comparison == gap
  i <- match(key(b), key(a))
  same(a$Gain, ifelse(a$Metric == "HEpp", 1, -1)*(a$Alternative-a$Baseline),
       "gain orientation")
  same(b$Gain[!is_gap], a$Gain[i[!is_gap]], "16.27 and 16.28 gains")
  g39 <- b$Comparison == groups[2]
  g81 <- b$Comparison == groups[3]
  same(b$Gain[is_gap], b$Gain[g39]-b$Gain[g81], "GAS39 minus GAS81")
  same(a$Observations[i[b$Comparison == groups[1]]],
       a$Observations[i[g39]] + a$Observations[i[g81]], "GAS subgroup sizes")
  same(b$Gain, rep(b$Gain[b$BlockDays == 7], each = 3), "point estimates across blocks")

################################################################################
# 29.6 Holm Adjustments Within Each Block Length
################################################################################

  holm <- function(p) {
    stats::p.adjust(p, method = "holm")
  }

  check(all(is.na(b$Holm8[is_gap])) && all(is.na(b$Holm120[is_gap])) &&
          all(is.na(b$HolmGap15[!is_gap])), "Unexpected Holm family membership.")

  for (L in blocks) {
    at <- b$BlockDays == L
    regular <- at & !is_gap
    delta <- at & is_gap
    same(b$Holm135[at], holm(b$BootstrapP[at]), "Holm135")
    same(b$Holm120[regular], holm(b$BootstrapP[regular]), "Holm120")
    same(b$HolmGap15[delta], holm(b$BootstrapP[delta]), "HolmGap15")
    for (m in metrics) {
      j <- regular & b$Metric == m
      same(b$Holm8[j], holm(b$BootstrapP[j]), "Holm8")
      same(a$HACHolm[i[j]], holm(a$HACP[i[j]]), "HAC Holm8")
    }
  }

################################################################################
# 29.7 Sensitivity to Block Length and Test Family
################################################################################

  # Use the 49,999-draw estimates from Section 16.28 for inference. The
  # earlier estimates show whether the decision at 5% changed.
  b$Family <- ifelse(is_gap, "HolmGap15", "Holm8")
  b$FamilyP <- ifelse(is_gap, b$HolmGap15, b$Holm8)

  for (field in c(
    "PairHours", "Days", "Observations", "Baseline", "Alternative",
    "HACP", "HACHolm"
  )) {
    b[[field]] <- a[[field]][i]
  }

  b$Days[is_gap] <- 310L
  b$EarlierHolm8 <- a$BootstrapHolm[i]
  b$DecisionChanged <- (b$EarlierHolm8 <= 0.05) != (b$Holm8 <= 0.05)
  b$HACAgrees <- (b$HACHolm <= 0.05) == (b$Holm8 <= 0.05)
  primary <- b[b$BlockDays == 7, ]
  stability <- primary[c("Comparison", "Metric", "Gain", "Family")]
  rownames(stability) <- NULL

  across <- function(field) {
    vals <- matrix(b[[field]], ncol = 3, byrow = TRUE)
    colnames(vals) <- paste0(field, "_", blocks, "d")
    vals
  }

  count <- function(field) {
    rowSums(across(field) <= 0.05)
  }

  stability <- cbind(stability, across("FamilyP"), across("Holm135"))
  stability$BlocksRaw <- count("BootstrapP")
  stability$BlocksFamily <- count("FamilyP")
  stability$BlocksHolm120 <- count("Holm120")
  stability$BlocksHolm135 <- count("Holm135")
  stability$BlocksHACHolm8 <- count("HACHolm")
  stability$FamilyResult <- c("None", "One block length", "Two block lengths",
                              "All three block lengths")[1L + stability$BlocksFamily]
  stability$Direction <- ifelse(stability$Gain == 0, "Zero",
    ifelse(stability$Comparison == gap,
           ifelse(stability$Gain > 0, "Larger gain for GAS39", "Larger gain for GAS81"),
           ifelse(stability$Gain > 0, "Favours alternative", "Favours baseline")))
  direct <- b[is_gap, c("Metric","BlockDays","Gain","Lower95","Upper95",
                        "BootstrapP","HolmGap15","Holm135")]
  focus <- stability[stability$Metric %in% c("CRPS", "HEpp", "HedgeMSE"), ]
  check(nrow(primary) == 135L && nrow(direct) == 45L && nrow(focus) == 27L,
        "Unexpected output dimensions.")

################################################################################
# 29.8 Tables and Dependence Summary
################################################################################

  # Keep the sensitivity tables separate from the V2 checkpoint.
  notes <- c(
    "17.15 | Extended dependence robustness | Weekly365",
    v2_status,
    "All 360 overlapping gains and 45 subgroup differences reconciled.",
    "Seven days is the primary block length. Fourteen and 28 days are sensitivity checks.",
    "Each block length uses the existing 49,999 draws from 16.28.",
    "Positive gain favours the first strategy in a comparison label.",
    "Gains are baseline minus alternative loss, or alternative minus baseline HE in pp.",
    "The direct contrast is the GAS gain in the 39 BIC-selected pair-hours minus",
    "the GAS gain in the other 81. It compares gains across distinct groups.",
    "Use the direct test for the gap. Separate subgroup significance cannot test it.",
    "Lower95 and Upper95 are pointwise intervals. All tests are two-sided.",
    "Blocks columns count block lengths with p <= 0.05. These are sensitivity",
    "checks on the same data. The counts are not independent statistical tests.",
    "FamilyP uses Holm8 per metric for strategies and HolmGap15 for the direct gap.",
    "Holm120 covers the regular tests. Holm135 also includes the 15 gap tests.",
    "Each adjustment is within one block length. HAC uses matching lag lengths.",
    "Blank fields are inapplicable. No HAC gap test was supplied by 16.27.",
    "EarlierHolm8 comes from 16.27. DecisionChanged compares it to 16.28 Holm8.",
    "The results are exploratory and conditional on the fitted forecasts.",
    "",
    "Direct GAS39 minus GAS81 contrasts",
    capture.output(print(direct[direct$Metric %in% c("CRPS","HEpp","HedgeMSE"), ],
                         row.names = FALSE, digits = 6))
  )

  result <- list(
    Section = "17.15",
    Completed = TRUE,
    Inputs = data.frame(
      Source = names(paths), File = unname(paths), MD5 = initial
    ),
    V2Record = v2_record,
    Primary = primary,
    Sensitivity = b,
    Stability = stability,
    DirectGap = direct,
    Focus = focus,
    Review = notes
  )

  parent <- dirname(out)
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile("pending_1715_", tmpdir = parent)
  check(dir.create(stage), paste("Cannot write to", parent))
  on.exit(if (dir.exists(stage)) unlink(stage, recursive = TRUE), add = TRUE)

  for (nm in c("Focus", "Stability", "Primary", "DirectGap", "Sensitivity", "Inputs")) {
    dest <- file.path(stage, paste0(nm, ".csv"))
    utils::write.csv(result[[nm]], dest, row.names = FALSE, na = "")
    check(identical(dim(read_table(dest)), dim(result[[nm]])), paste("Verify", dest))
  }
  writeLines(notes, file.path(stage, "Review.txt"))
  bundle <- file.path(stage, "ExtendedDependence.rds")
  saveRDS(result, bundle)
  check(identical(readRDS(bundle), result), "RDS verification failed.")
  check(identical(initial, hash(paths)), "Input files changed during the run.")

  if (file.exists(out)) {
    if (file.exists(file.path(out, "ExtendedDependence.rds")) &&
        all(file.exists(file.path(out, list.files(stage)))) &&
        identical(
          hash(file.path(out, list.files(stage))),
          hash(list.files(stage, full.names = TRUE))
        )) {
      message("17.15 | Existing identical outputs verified.")
    } else {
      out <- tempfile("17_15_Dependence_", tmpdir = parent)
    }
  }

  if (!file.exists(out)) {
    check(file.rename(stage, out), paste("Cannot publish", out))
  }

  cat("\n17.15 | All sensitivity checks passed. 405 rows, 135 distinct tests.\n")
  print(focus[focus$Metric %in% c("CRPS","HEpp"),
              c("Comparison","Metric","Gain","Family","FamilyP_7d","FamilyP_14d",
                "FamilyP_28d","BlocksHolm135")], row.names = FALSE, digits = 5)

  cat("\n17.15 complete | ", normalizePath(out, winslash = "/"), "\n", sep = "")
  invisible(result)
}

################################################################################
# 29.9 Run the Dependence Checks
################################################################################

robustness_1715 <- run_1715()
