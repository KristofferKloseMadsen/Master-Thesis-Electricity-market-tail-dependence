################################################################################
# 12 PREDICTIVE SIMULATION
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Combine the marginal price forecasts from Script 09 with the copula
# parameters from Script 10 to simulate one-day-ahead prices and spreads.
# Compare the simulated distributions with the direct spread forecasts
# from Script 11 and calculate statistical hedge ratios.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Spread definition:
# Subtract the Germany-Luxembourg (DE) price from the local price in
# DK1, DK2, BE, NL or FR for the same delivery hour. The five pairs and
# 24 delivery hours give 120 hourly spread series.
#
# Forecasting schemes:
# Use fixed and weekly rolling forecasts under BIC and AIC. The weekly
# models use a 365-day window and refit every seven days. The reference
# combines fixed BIC margins with the FinalBIC dependence selection.
# For GAS copulas, use the parameter available before observing the
# day's prices. All estimates and state updates come from earlier scripts.
#
# Simulation:
# Draw 10,000 scenarios for each model, delivery date and hour. Competing
# models use common random numbers. Each bivariate model generates one
# spread. A six-market draw uses the same DE price for all five spreads.
# Simulate delivery hours separately. The 4,800 model selections refer
# to 2,592 distinct bivariate and 288 distinct six-market forecasts
# per date, giving 1,249,920 spread distributions over the 310 dates.
#
# Evaluation:
# Compare independence, static copulas and bivariate GAS copulas. Exclude
# daylight-saving adjustments from the primary comparison. Save the CRPS,
# quantiles, Expected Shortfall, PITs, hedge ratios and simulation inputs.
# Section 40 uses the saved results for supplementary comparisons.
#
# Reproducibility:
# Run the file in a fresh R session with rugarch, VineCopula, data.table
# and ggplot2 installed. Scripts 09 and 10 must be complete. Script 12
# can wait up to 72 hours for Script 11 and resume compatible simulations.
# To review saved results without starting a run, use Sections 1.1 and 41.
#
# Inputs:
# 02_ProcessedData/electricity_data.rds
# 02_ProcessedData/spreads_clean.rds
# Weekly365 checkpoints for Scripts 09-11 in 06_Checkpoints/
# Corresponding completion records in 07_Logs/
#
# Outputs:
# 04_Results/12_PredictiveSimulation_Weekly365/Tables/
# 04_Results/12_PredictiveSimulation_Weekly365/Figures/
# 04_Results/12_PredictiveSimulation_Weekly365/Supplementary/
# 06_Checkpoints/12_PredictiveSimulation_Weekly365/SimulationRuns/
# 06_Checkpoints/12_PredictiveSimulation_Weekly365/PredictiveSimulationCheckpoint.rds
# 07_Logs/12_PredictiveSimulation_Weekly365_Progress.log
# 07_Logs/12_PredictiveSimulation_Weekly365_Completed.csv
# 07_Logs/12_PredictiveSimulation_Weekly365_Supplementary_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# Start in the project folder or set THESIS_PROJECT_ROOT to its absolute path.
# The original console messages identify this setup step as Section 12.1.
PROJECT_DIR <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())

if (!dir.exists(PROJECT_DIR) && dir.exists("06_Checkpoints")) {
  PROJECT_DIR <- getwd()
}

if (!dir.exists(file.path(PROJECT_DIR, "06_Checkpoints"))) {
  stop("Check PROJECT_DIR in Section 12.1. Cannot find 06_Checkpoints.")
}

setwd(PROJECT_DIR)

################################################################################
# 1.2 Simulation Settings and Numerical Tolerances
################################################################################

cat("\nSCRIPT 12 | PREDICTIVE SIMULATION | WEEKLY365\n")
cat("Project folder: ", getwd(), "\n", sep = "")
script_started <- Sys.time()

Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

settings <- list(
  Version = "12_PredictiveSimulation_Weekly365_V1",
  Seed = 2027L,
  Workers = 4L,
  Simulations = 10000L,
  PITEpsilon = 1e-12,
  ProbabilityTolerance = 1e-10,
  MatrixTolerance = 1e-10,
  AbsoluteTolerance = 1e-7,
  RelativeTolerance = 1e-6,
  ZeroTolerance = 1e-8,
  QuantileLevels = c(0.01, 0.025, 0.05, 0.10, 0.50, 0.90, 0.95, 0.975, 0.99),
  TailLevels = c(0.01, 0.05, 0.10),
  HedgeLowerBound = 0,
  HedgeUpperBound = 2,
  WaitForScript11 = TRUE,
  WaitIntervalSeconds = 60,
  MaximumWaitingHours = 72,
  WindowDays = 365L,
  RefitDays = 7L,
  RefitFrequency = "Weekly",
  EstimationWindow = "Rolling",
  ForecastHorizon = 1L,
  StoreFullSimulations = FALSE,
  ReestimateModels = FALSE,
  PrimaryMarginalFramework = "BIC",
  PrimaryMarginalScheme = "Fixed",
  PrimaryDependenceRoute = "FinalBIC"
)

################################################################################
# 1.3 Bidding Zones, Delivery Hours and Sample Periods
################################################################################

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
reference_zone <- "DE"
local_zones <- setdiff(zones, reference_zone)
frameworks <- c("BIC", "AIC")
schemes <- c("Fixed", "Adaptive")
hours <- 1:24

estimation_dates <- seq.Date(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
forecast_dates <- seq.Date(as.Date("2026-01-01"), as.Date("2026-11-06"), by = "day")

n_test <- length(forecast_dates)

stopifnot(
  length(estimation_dates) == 731L,
  n_test == 310L,
  settings$Simulations == 10000L
)

################################################################################
# 1.4 Project Folders
################################################################################

out <- "04_Results/12_PredictiveSimulation_Weekly365"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")
cpdir <- "06_Checkpoints/12_PredictiveSimulation_Weekly365"
runs_dir <- file.path(cpdir, "SimulationRuns")
checkpoint_path <- file.path(cpdir, "PredictiveSimulationCheckpoint.rds")
completion <- "07_Logs/12_PredictiveSimulation_Weekly365_Completed.csv"
progress_file <- "07_Logs/12_PredictiveSimulation_Weekly365_Progress.log"
supplementary_log <-
  "07_Logs/12_PredictiveSimulation_Weekly365_Supplementary_Completed.csv"
supplementary_path <- file.path(
  out,
  "Supplementary",
  "SupplementaryPredictiveSimulationResults.rds"
)

for (

  d in c(out, tab, fig, cpdir, runs_dir, dirname(completion))
) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d))
}

################################################################################
# 1.5 Tables and Checkpoints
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

read_safe <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

save_new <- function(x, path) {
  stopifnot(!file.exists(path))
  tmp <- tempfile(tmpdir = dirname(path), fileext = ".tmp")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(x, tmp)
  stopifnot(file.rename(tmp, path))
  invisible(path)
}

combine_rows <- function(x) {
  x <- Filter(
    function(a) {
      is.data.frame(a) && nrow(a) > 0L
    },
    x
  )
  if (!length(x)) {
    return(data.frame())
  }
  as.data.frame(
    data.table::rbindlist(
      x,
      use.names = TRUE,
      fill = FALSE
    )
  )
}

################################################################################
# 1.6 Dates, Probabilities and Numerical Comparisons
################################################################################

dates_equal <- function(x, y) {
  x <- as.Date(x)
  y <- as.Date(y)
  length(x) == length(y) &&
    !anyNA(x) &&
    !anyNA(y) &&
    all(x == y)
}

max_error <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(
    length(x) == length(y),
    length(x) > 0L,
    all(is.finite(x)),
    all(is.finite(y))
  )
  max(abs(x - y))
}

assert_equal <- function(x, y, label) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(
    length(x) == length(y),
    length(x) > 0L,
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

clip_uniform <- function(x) {
  stopifnot(
    all(is.finite(x)),
    all(x >= -settings$ProbabilityTolerance),
    all(x <= 1 + settings$ProbabilityTolerance)
  )

  # Preserve the dimensions and zone names when clipping a matrix.
  result <- x
  result[result < settings$PITEpsilon] <- settings$PITEpsilon
  result[result > 1 - settings$PITEpsilon] <- 1 - settings$PITEpsilon
  result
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
# 2. PACKAGES AND STARTUP CHECKS
################################################################################

################################################################################
# 2.1 Packages and Random Seed
################################################################################

required_packages <- c("rugarch", "VineCopula", "data.table", "ggplot2")

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages)) {
  stop(
    "Missing packages. Install them before leaving, then restart Script 12.\n",
    "install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    "), repos = \"https://cloud.r-project.org\")"

  )
}

library(rugarch)
library(VineCopula)
library(data.table)

library(ggplot2)
data.table::setDTthreads(1L)
RNGkind("L'Ecuyer-CMRG")
set.seed(settings$Seed)

################################################################################
# 2.2 Progress Log and Completion Checks
################################################################################

record_progress <- function(message) {
  line <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), message, sep = " | ")
  cat(line, "\n")
  cat(line, "\n", file = progress_file, append = TRUE)
  flush.console()
}

verified_completion <- function(path, log_path, field = "CheckpointMD5") {
  if (!file.exists(path) || !file.exists(log_path)) return(FALSE)
  record <- read.csv(log_path, stringsAsFactors = FALSE, colClasses = "character")
  nrow(record) == 1L && all(c("Completed", field) %in% names(record)) &&
    identical(toupper(record$Completed), "TRUE") &&
    identical(tolower(record[[field]]), md5(path))
}

################################################################################
# 2.3 Recovery of Completed Results
################################################################################

# An interruption can leave the checkpoint with a pending completion log.
# Use that log only if its checksum matches the saved checkpoint.
pending_log <- paste0(completion, ".pending")

if (file.exists(checkpoint_path) && !file.exists(completion)) {
  if (!verified_completion(checkpoint_path, pending_log)) {
    stop("Unpaired Script 12 checkpoint. Existing output has been preserved.")
  }
  stopifnot(file.rename(pending_log, completion))
}

main_complete <- verified_completion(checkpoint_path, completion)

if (file.exists(completion) && !main_complete) {
  stop("The Script 12 completion log does not match the saved checkpoint.")
}

supplement_complete <- file.exists(supplementary_log)

if (supplement_complete) {
  stopifnot(
    main_complete,
    verified_completion(
      supplementary_path,
      supplementary_log,
      "SupplementaryResultsMD5"
    ),
    identical(
      read.csv(
        supplementary_log, colClasses = "character"
      )$PredictiveSimulationCheckpointMD5,
      md5(checkpoint_path)
    )
  )
  record_progress("Both stages are already complete. Existing results preserved.")
} else if (main_complete) {
  record_progress("Simulation already verified. Resuming at Section 12.40.")
}


################################################################################
# 3. FORECASTING INPUTS
################################################################################

if (!main_complete) {

################################################################################
# 3.1 Source Files and Completion Records
################################################################################

  script11_checkpoint <- paste0(
    "06_Checkpoints/11_DirectSpreadForecasting_Weekly365/",
    "DirectSpreadForecastingCheckpoint.rds"
  )
  script11_completion <- paste0(
    "07_Logs/",
    "11_DirectSpreadForecasting_Weekly365_Completed.csv"
  )

  source_paths <- c(
    Data = "02_ProcessedData/electricity_data.rds",
    Spreads = "02_ProcessedData/spreads_clean.rds",
    MarginalForecasting =
      "06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds",
    DependenceForecasting =
      "06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingCheckpoint.rds",
    DirectSpreadForecasting = script11_checkpoint
  )

  source_logs <- c(
    MarginalForecasting = "07_Logs/09_MarginalForecasting_Weekly365_Completed.csv",
    DependenceForecasting =
      "07_Logs/10_DependenceForecasting_Weekly365_Completed.csv",
    DirectSpreadForecasting = script11_completion
  )

  # Verify Scripts 09 and 10 before waiting for Script 11.
  for (nm in c("MarginalForecasting", "DependenceForecasting")) {
    if (!verified_completion(source_paths[[nm]], source_logs[[nm]])) {
      stop("Missing or inconsistent weekly input: ", source_paths[[nm]])
    }
  }
  stopifnot(
    all(file.exists(source_paths[c("Data", "Spreads")])),
    all(file.access(c(tab, fig, cpdir, runs_dir, dirname(completion)), 2L) == 0L)
  )

  record_progress(
    paste(
      "Startup checks passed. Packages and weekly Scripts 09 and 10 verified.",
      "Waiting up to", settings$MaximumWaitingHours, "hours for Script 11."
    )
  )
  cat("Required Script 11 log: ", script11_completion, "\n", sep = "")

################################################################################
# 3.2 Verification of Script 11
################################################################################

  check_script11_ready <- function() {
    if (!file.exists(script11_checkpoint) || !file.exists(script11_completion)) {
      return(FALSE)
    }

    # Allow time for Script 11 to finish writing its completion record.
    for (attempt in 1:3) {
      ready <- tryCatch(
        verified_completion(script11_checkpoint, script11_completion),
        error = function(e) FALSE
      )
      if (isTRUE(ready)) return(TRUE)
      if (attempt < 3L) Sys.sleep(5)
    }
    stop(
      "The weekly Script 11 checkpoint and completion log disagree. ",
      "Inspect Script 11. No simulation was started."
    )
  }

################################################################################
# 3.3 Waiting for the Direct Spread Forecasts
################################################################################

  waiting_started <- Sys.time()
  cat("\n============================================================\n")
  cat("SCRIPT 12: AUTOMATIC STARTUP\n")
  cat("============================================================\n")

  while (!check_script11_ready()) {
    if (!settings$WaitForScript11) {
      stop("Script 11 has not completed.")
    }
    elapsed_hours <- as.numeric(
      difftime(Sys.time(), waiting_started, units = "hours")
    )
    if (elapsed_hours >= settings$MaximumWaitingHours) {
      stop("Maximum waiting period reached. ", "Inspect Script 11 before restarting.")
    }
    cat(
      format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      " | Waiting for finalized Script 11 checkpoint.",
      " | Elapsed:",
      round(elapsed_hours, 3),
      "hours\n"
    )
    flush.console()
    if (elapsed_hours * 3600 < settings$WaitIntervalSeconds) {
      record_progress("Waiting for verified weekly Script 11 output.")
    }
    Sys.sleep(settings$WaitIntervalSeconds)
  }

  waiting_seconds <- as.numeric(difftime(Sys.time(), waiting_started, units = "secs"))
  computation_started <- Sys.time()

  record_progress("Weekly Script 11 completion and checksum verified.")

  announce("Predictive simulation startup initiated.")


################################################################################
# 4. SOURCE CHECKPOINTS
################################################################################

################################################################################
# 4.1 File Checksums
################################################################################

  stopifnot(all(file.exists(source_paths)), all(file.exists(source_logs)))
  source_hashes <- setNames(md5(source_paths), names(source_paths))
  source_validation <- list()

  for (nm in names(source_logs)) {
    record <- read.csv(source_logs[[nm]], stringsAsFactors = FALSE)
    stopifnot(
      nrow(record) == 1L,
      isTRUE(record$Completed)
    )
    fields <- intersect(
      c("CheckpointMD5", "CheckpointHash", "FinalCheckpointMD5"),
      names(record)
    )
    stopifnot(length(fields) > 0L)
    for (field in fields) {
      stopifnot(
        identical(
          tolower(as.character(record[[field]])),
          tolower(source_hashes[[nm]])
        )
      )
    }
    source_validation[[nm]] <- data.frame(
      Source = nm,
      MD5 = source_hashes[[nm]],
      HistoricalChecksumValidated = length(fields) > 0L,
      Valid = TRUE
    )
  }

  source_validation <- combine_rows(source_validation)

################################################################################
# 4.2 Weekly Estimation Windows and Fallbacks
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
    all(weekly_schedule$ForecastObservations == c(rep(7L, 44L), 2L)),
    weekly_schedule$EstimationStart[1L] == as.Date("2025-01-01")
  )

  validate_weekly_forecasts <- function(cp, script, routes) {
    f <- as.data.frame(cp$Forecasts)
    a <- as.data.frame(cp$RefitAudit)
    n_blocks <- nrow(weekly_schedule)
    stopifnot(
      identical(cp$Settings$EstimationWindow, "Rolling"),
      identical(cp$Settings$RefitFrequency, "Weekly"),
      isTRUE(cp$Settings$RefitDays == settings$RefitDays),
      isTRUE(cp$Settings$WindowDays == settings$WindowDays),
      isTRUE(cp$Settings$ForecastHorizon == 1L),
      identical(cp$WeeklySchedule, weekly_schedule),
      isTRUE(cp$RollingWindowAudit$Valid),
      nrow(a) == routes * n_blocks,
      all(c(
        "ForecastID", "Date", "Week", "Scheme", "EstimationStart",
        "EstimationEnd", "EstimationObservations", "ParameterAgeDays",
        "WeeklyRefitSuccessful", "AdaptiveFallback", "Valid"
      ) %in% names(f)),
      all(c(
        "ForecastID", "Week", "RefitAttempted", "RefitSuccessful",
        "ActualEstimationStart", "ActualEstimationEnd", "Fallback"
      ) %in% names(a)),
      all(f$Valid),
      all(a$RefitAttempted),
      all(a$Fallback == !a$RefitSuccessful),
      all(f$Scheme %in% schemes),
      !anyNA(f$AdaptiveFallback)
    )
    date_index <- match(f$Date, forecast_dates)
    fixed <- f$Scheme == "Fixed"
    stopifnot(
      !anyNA(date_index),
      !anyDuplicated(f[c("ForecastID", "Date")]),
      all(as.character(f$Week) == weekly_schedule$Week[block_id[date_index]]),
      all(f$EstimationEnd < f$Date),
      all(f$ParameterAgeDays == as.integer(f$Date - f$EstimationEnd)),
      all(f$EstimationStart + f$EstimationObservations - 1L == f$EstimationEnd),
      all(f$EstimationStart[fixed] == min(estimation_dates)),
      all(f$EstimationEnd[fixed] == max(estimation_dates)),
      !any(f$AdaptiveFallback[fixed]),
      all(is.na(f$WeeklyRefitSuccessful[fixed]))
    )

    # Track each series from its last successful refit. Until then, the
    # coefficients still come from the original 731-day window.
    a <- a[order(a$ForecastID, a$Week), , drop = FALSE]
    f <- f[!fixed, , drop = FALSE]
    f <- f[order(f$ForecastID, f$Date), , drop = FALSE]
    stopifnot(
      nrow(f) == routes * n_test,
      length(unique(a$ForecastID)) == routes,
      all(table(a$ForecastID) == n_blocks),
      all(as.character(a$Week) == rep(weekly_schedule$Week, routes)),
      all(f$Date == rep(forecast_dates, routes))
    )
    last_success <- as.vector(
      apply(
        matrix(a$RefitSuccessful, nrow = n_blocks),
        2L,
        function(ok) cummax(ifelse(ok, seq_len(n_blocks), 0L))
      )
    )
    start <- c(min(estimation_dates), weekly_schedule$EstimationStart)
    end <- c(max(estimation_dates), weekly_schedule$EstimationEnd)
    i <- rep(seq_len(nrow(a)), rep(weekly_schedule$ForecastObservations, routes))
    stopifnot(
      all(a$ActualEstimationStart == start[1L + last_success]),
      all(a$ActualEstimationEnd == end[1L + last_success]),
      all(as.character(f$ForecastID) == as.character(a$ForecastID[i])),
      all(f$WeeklyRefitSuccessful == a$RefitSuccessful[i]),
      all(f$AdaptiveFallback == a$Fallback[i]),
      all(f$EstimationStart == a$ActualEstimationStart[i]),
      all(f$EstimationEnd == a$ActualEstimationEnd[i])
    )
    data.frame(
      Script = script,
      AdaptiveRoutes = routes,
      ScheduledRefits = nrow(a),
      SuccessfulRefits = sum(a$RefitSuccessful),
      FallbackBlocks = sum(a$Fallback),
      FallbackForecasts = sum(f$AdaptiveFallback),
      MaximumAgeDays = max(f$ParameterAgeDays),
      Valid = TRUE
    )
  }

################################################################################
# 4.3 Forecasts from Scripts 09, 10 and 11
################################################################################

  marginal <- readRDS(source_paths[["MarginalForecasting"]])
  stopifnot(
    isTRUE(marginal$ForecastingCompleted),
    isTRUE(marginal$NumericalValidationCompleted),
    isTRUE(marginal$TemporalAuditCompleted),
    nrow(marginal$Forecasts) == 178560L,
    dates_equal(marginal$ForecastDates, forecast_dates)
  )
  marginal_window_audit <- validate_weekly_forecasts(marginal, "09", 288L)
  marginal_records <- as.data.frame(marginal$Forecasts)
  marginal_source_hashes <- marginal$SourceMD5
  rm(marginal)
  invisible(gc())

  announce("Script 09 marginal forecasting checkpoint loaded.")
  dependence <- readRDS(source_paths[["DependenceForecasting"]])

  stopifnot(
    isTRUE(dependence$DependenceForecastingCompleted),
    isTRUE(dependence$NumericalValidationCompleted),
    isTRUE(dependence$TemporalValidationCompleted),
    isTRUE(dependence$SimulationInputsCompleted),
    isTRUE(dependence$SimulationInputs$UsesPreUpdateCopulaParameters),
    nrow(dependence$RouteMap) == 4800L,
    nrow(dependence$ModelGrid) == 2880L,
    all(dependence$ForecastResults$Valid),
    identical(
      dependence$MarginalForecastingCheckpointMD5,
      source_hashes[["MarginalForecasting"]]
    )
  )

  route_map <- as.data.frame(dependence$RouteMap)
  model_grid <- as.data.frame(dependence$ModelGrid)
  simulation_inputs <- dependence$SimulationInputs
  recovered_ids <- as.character(dependence$RecoveredForecastIDs)

  stopifnot(
    identical(dependence$WeeklySchedule, weekly_schedule),
    identical(simulation_inputs$MarginalRefitFrequency, "Weekly"),
    isTRUE(simulation_inputs$MarginalWindowDays == settings$WindowDays),
    isTRUE(simulation_inputs$MarginalRefitDays == settings$RefitDays),
    identical(simulation_inputs$GASStatesResetAtWeeklyRefit, FALSE),
    identical(simulation_inputs$Zones, zones),
    identical(simulation_inputs$ReferenceZone, reference_zone),
    dates_equal(simulation_inputs$ForecastDates, forecast_dates),
    nrow(dependence$ForecastResults) == 2880L,
    !anyDuplicated(recovered_ids),
    all(recovered_ids %in% model_grid$ForecastID),
    setequal(recovered_ids, simulation_inputs$NumericallyRecoveredForecastIDs)
  )

  dependence_source_hashes <- dependence$SourceMD5
  rm(dependence)
  invisible(gc())

  announce("Script 10 dependence forecasting checkpoint loaded.")
  direct <- readRDS(source_paths[["DirectSpreadForecasting"]])

  stopifnot(
    isTRUE(direct$DirectSpreadForecastingCompleted),
    isTRUE(direct$NumericalValidationCompleted),
    isTRUE(direct$TemporalValidationCompleted),
    isTRUE(direct$DistributionInputsCompleted),
    nrow(direct$Forecasts) == 223200L,
    nrow(direct$ForecastResults) == 720L,
    all(direct$ForecastResults$Valid),
    identical(
      direct$MarginalForecastingCheckpointMD5,
      source_hashes[["MarginalForecasting"]]
    ),
    identical(
      direct$DependenceForecastingCheckpointMD5,
      source_hashes[["DependenceForecasting"]]
    ),
    dates_equal(direct$ForecastDates, forecast_dates)
  )

  direct_window_audit <- validate_weekly_forecasts(direct, "11", 240L)
  weekly_input_audit <- rbind(marginal_window_audit, direct_window_audit)
  write_table(weekly_schedule, "01a_WeeklyForecastSchedule")
  write_table(weekly_input_audit, "01b_WeeklyInputAudit")
  print(weekly_input_audit, row.names = FALSE)
  direct_benchmarks <- as.data.frame(direct$PrimaryBenchmarks)
  direct_source_hashes <- direct$SourceMD5
  stopifnot(nrow(direct_benchmarks) == 148800L)

################################################################################
# 4.4 Agreement Across Checkpoints
################################################################################

  for (nm in c("Data", "Spreads")) {
    stopifnot(
      nm %in% names(direct_source_hashes),
      identical(direct_source_hashes[[nm]], source_hashes[[nm]])
    )
  }

  # Verify that Script 11 used the same checkpoints from Scripts 09 and 10.
  for (nm in c("MarginalForecasting", "DependenceForecasting")) {
    stopifnot(identical(direct_source_hashes[[nm]], source_hashes[[nm]]))
  }

  source_validation$CrossCheckpointValidated <-
    source_validation$Source %in% c("MarginalForecasting", "DependenceForecasting")
  stopifnot(
    all(
      source_validation$HistoricalChecksumValidated |
        source_validation$CrossCheckpointValidated
    )
  )
  write_table(source_validation, "01_SourceCheckpointValidation")
  print(source_validation, row.names = FALSE)
  rm(direct)
  invisible(gc())

  announce("All three forecasting checkpoints validated.")


################################################################################
# 5. MARGINAL PRICE FORECASTS
################################################################################

################################################################################
# 5.1 Required Forecast Fields
################################################################################

  required_marginal_columns <- c(
    "Framework",
    "Scheme",
    "Zone",
    "PH",
    "Date",
    "ForecastOrigin",
    "StateInformationEnd",
    "ConditionalMean",
    "ConditionalSigma",
    "ConditionalVariance",
    "Distribution",
    "Shape",
    "Skew",
    "RealizedPrice",
    "DSTAdjusted",
    "BacktestEligible",
    "AdaptiveFallback",
    "Week",
    "EstimationStart",
    "EstimationEnd",
    "ParameterAgeDays",
    "WeeklyRefitSuccessful"
  )

  missing_columns <- setdiff(required_marginal_columns, names(marginal_records))

  if (length(missing_columns)) {
    stop(
      "Missing marginal forecast fields: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  marginal_records$Date <- as.Date(marginal_records$Date)
  marginal_records$PH <- as.integer(sub("^PH", "", as.character(marginal_records$PH)))

  stopifnot(
    !anyDuplicated(marginal_records[c("Framework", "Scheme", "Zone", "PH", "Date")]),
    all(is.finite(marginal_records$ConditionalMean)),
    all(is.finite(marginal_records$ConditionalSigma)),
    all(marginal_records$ConditionalSigma > 0),
    all(as.Date(marginal_records$ForecastOrigin) == marginal_records$Date - 1L),
    all(as.Date(marginal_records$StateInformationEnd) == marginal_records$Date - 1L),
    all(marginal_records$Distribution %in% c("norm", "std", "sstd"))
  )

  assert_equal(
    marginal_records$ConditionalSigma^2,
    marginal_records$ConditionalVariance,
    "Marginal conditional variance reconstruction"
  )
  marginal_store <- list()
  marginal_audit <- list()

################################################################################
# 5.2 Marginal Forecasts by Zone and Delivery Hour
################################################################################

  for (framework in frameworks) {
    for (scheme in schemes) {
      for (ph in hours) {
        key <- paste(framework, scheme, sprintf("PH%02d", ph), sep = "_")
        marginal_store[[key]] <- setNames(vector("list", length(zones)), zones)
        for (zone in zones) {
          a <- marginal_records[
            marginal_records$Framework == framework &
              marginal_records$Scheme == scheme &
              marginal_records$Zone == zone & marginal_records$PH == ph, ,
            drop = FALSE
          ]
          a <- a[order(a$Date), , drop = FALSE]
          stopifnot(nrow(a) == n_test, dates_equal(a$Date, forecast_dates))
          heavy_tail <- a$Distribution %in% c("std", "sstd")
          skewed <- a$Distribution == "sstd"
          stopifnot(
            all(is.finite(a$Shape[heavy_tail])),
            all(a$Shape[heavy_tail] > 2),
            all(is.finite(a$Skew[skewed])),
            all(a$Skew[skewed] > 0),
            !anyNA(a$AdaptiveFallback),
            !anyNA(a$BacktestEligible),
            !anyNA(a$DSTAdjusted)
          )
          marginal_store[[key]][[zone]] <- a[required_marginal_columns]
          marginal_audit[[length(marginal_audit) + 1L]] <-
            data.frame(
              Framework = framework,
              Scheme = scheme,
              Zone = zone,
              PH = ph,
              Observations = nrow(a),
              MinimumSigma = min(a$ConditionalSigma),
              MaximumSigma = max(a$ConditionalSigma),
              MinimumShape = if (any(heavy_tail)) {
                min(a$Shape[heavy_tail])
              } else {
                NA_real_
              },
              Valid = TRUE
            )
        }
      }
    }
  }

  marginal_audit <- combine_rows(marginal_audit)
  stopifnot(length(marginal_store) == 96L, nrow(marginal_audit) == 576L)
  write_table(marginal_audit, "02_MarginalSimulationInputValidation")
  rm(marginal_records)
  invisible(gc())

  announce("Marginal simulation inputs: PASSED")

################################################################################
# 5.3 Matching Direct and Indirect Forecasts
################################################################################

  # Verify the spread and eligibility for each pair, date and hour.
  benchmark_columns <- c(
    "Benchmark",
    "PairID",
    "Pair",
    "PH",
    "Date",
    "RealizedSpread",
    "PredictiveMean",
    "PredictiveVariance",
    "CRPS",
    "ForecastError",
    "AbsoluteError",
    "SquaredError",
    "Covered95",
    "IntervalWidth95",
    "Q01",
    "Q025",
    "Q05",
    "Q10",
    "Median",
    "Q90",
    "Q95",
    "Q975",
    "Q99",
    "ES01Lower",
    "ES05Lower",
    "ES10Lower",
    "ES90Upper",
    "ES95Upper",
    "ES99Upper",
    "BacktestEligible",
    "DSTAdjusted"
  )

  expected_benchmarks <- c(
    "DirectBICFixed",
    "DirectBICAdaptive",
    "HistoricalEmpirical",
    "MixedConvergence"
  )
  stopifnot(
    all(benchmark_columns %in% names(direct_benchmarks)),
    setequal(direct_benchmarks$Benchmark, expected_benchmarks),
    !anyDuplicated(direct_benchmarks[c("Benchmark", "PairID", "Date")])
  )
  direct_groups <- split(direct_benchmarks, direct_benchmarks$PairID)
  stopifnot(length(direct_groups) == 120L)

  for (ph in hours) {
    for (zone in local_zones) {
      pair_id <- sprintf("%s_DE_PH%02d", zone, ph)
      direct_pair <- direct_groups[[pair_id]]
      stopifnot(
        is.data.frame(direct_pair),
        nrow(direct_pair) == length(expected_benchmarks) * n_test,
        all(direct_pair$Date %in% forecast_dates)
      )
      j <- match(direct_pair$Date, forecast_dates)
      for (framework in frameworks) {
        for (scheme in schemes) {
          key <- paste(framework, scheme, sprintf("PH%02d", ph), sep = "_")
          local_input <- marginal_store[[key]][[zone]]
          de_input <- marginal_store[[key]][[reference_zone]]
          actual <- local_input$RealizedPrice - de_input$RealizedPrice
          actual[abs(actual) <= settings$ZeroTolerance] <- 0
          eligible <- local_input$BacktestEligible & de_input$BacktestEligible
          adjusted <- local_input$DSTAdjusted | de_input$DSTAdjusted
          if (
            max_error(actual[j], direct_pair$RealizedSpread) > settings$ZeroTolerance ||
            !all(eligible[j] == direct_pair$BacktestEligible) ||
            !all(adjusted[j] == direct_pair$DSTAdjusted)
          ) {
            stop("Script 09 and Script 11 disagree on ", pair_id, " | ", key)
          }
        }
      }
    }
  }

  rm(direct_groups, direct_pair)

  record_progress(
    "Direct and indirect targets and eligibility agree for all 120 pair-hours."
  )


################################################################################
# 6. DEPENDENCE FORECASTS
################################################################################

################################################################################
# 6.1 Model Selections and Simulation Grid
################################################################################

  bivariate_store <- simulation_inputs$Bivariate
  multivariate_store <- simulation_inputs$Multivariate

  stopifnot(
    length(bivariate_store) == 2592L,
    length(multivariate_store) == 288L,
    !anyDuplicated(model_grid$ForecastID),
    setequal(
      model_grid$ForecastID,
      c(names(bivariate_store), names(multivariate_store))
    ),
    sum(model_grid$Dimension == 2L) == 2592L,
    sum(model_grid$Dimension == 6L) == 288L,
    sum(route_map$Primary) == 144L
  )

  # Check the selections used in the supplementary comparisons.
  stopifnot(
    !anyDuplicated(route_map$RouteID),
    all(route_map$ForecastID %in% model_grid$ForecastID),
    all(route_map$Scheme[route_map$Primary] == settings$PrimaryMarginalScheme),
    all(route_map$Framework[route_map$Primary] == settings$PrimaryMarginalFramework),
    all(route_map$Route[route_map$Primary] == settings$PrimaryDependenceRoute)
  )

  for (framework in frameworks) {
    for (scheme in schemes) {
      for (dimension in c(2L, 6L)) {
        routes <- c("FinalBIC", "Independence", "Gaussian", "StudentT")
        if (dimension == 2L) routes <- c(routes, "StaticBIC")
        expected <- if (dimension == 2L) 120L else 24L
        for (route in routes) {
          selected <- with(
            route_map,
            Framework == framework & Scheme == scheme &
              Dimension == dimension & Route == route
          )
          ids <- unique(route_map$ForecastID[selected])
          if (length(ids) != expected) {
            stop("Missing simulation route: ", paste(framework, scheme, dimension, route))
          }
        }
      }
    }
  }

  primary_ids <- unique(route_map$ForecastID[route_map$Primary])
  model_grid$PrimarySelected <- model_grid$ForecastID %in% primary_ids
  model_grid$NumericallyRecovered <- model_grid$ForecastID %in% recovered_ids

  model_grid <- model_grid[
    order(
      !model_grid$PrimarySelected,
      model_grid$Dimension,
      model_grid$Framework,
      model_grid$Scheme,
      model_grid$PH,
      model_grid$ForecastID
    ), ,
    drop = FALSE
  ]
  rownames(model_grid) <- NULL
  two_parameter_families <- c(2L, 7L, 17L, 27L, 37L)

################################################################################
# 6.2 Bivariate Parameter Checks
################################################################################

  validate_bivariate_parameters <- function(code, theta, eta) {
    stopifnot(all(is.finite(theta)), all(is.finite(eta)))
    if (code == 0L) {
      stopifnot(all(theta == 0))
    } else if (code %in% c(1L, 2L)) {
      stopifnot(all(abs(theta) < 1))
      if (code == 2L) {
        stopifnot(all(eta > 2))
      }
    } else if (code == 5L) {
      stopifnot(all(theta != 0))
    } else if (code %in% c(3L, 13L)) {
      stopifnot(all(theta > 0))
    } else if (code %in% c(23L, 33L)) {
      stopifnot(all(theta < 0))
    } else if (code %in% c(4L, 6L, 14L, 16L)) {
      stopifnot(all(theta >= 1))
    } else if (code %in% c(24L, 26L, 34L, 36L)) {
      stopifnot(all(theta <= -1))
    } else if (code %in% c(7L, 17L)) {
      stopifnot(all(theta > 0), all(eta >= 1))
    } else if (code %in% c(27L, 37L)) {
      stopifnot(all(theta < 0), all(eta <= -1))
    } else {
      stop("Unsupported copula family: ", code)
    }
    invisible(TRUE)
  }

  dependence_audit <- list()

################################################################################
# 6.3 Marginal Inputs and Dependence Parameters by Model
################################################################################

  for (i in seq_len(nrow(model_grid))) {
    row <- model_grid[i, , drop = FALSE]
    id <- row$ForecastID
    if (row$Dimension == 2L) {
      model <- bivariate_store[[id]]

      # Set unused second parameters to a common value.
      if (!model$FamilyCode %in% two_parameter_families) {
        model$Par2 <- rep(0, n_test)
        bivariate_store[[id]]$Par2 <- model$Par2
      }
      stopifnot(
        dates_equal(model$Dates, forecast_dates),
        length(model$Par) == n_test,
        length(model$Par2) == n_test,
        length(model$Markets) == 2L,
        model$Markets[1L] %in% local_zones,
        model$Markets[2L] == reference_zone,
        model$FamilyCode == row$FamilyCode
      )
      validate_bivariate_parameters(model$FamilyCode, model$Par, model$Par2)
      eigen_min <- NA_real_
    } else {
      model <- multivariate_store[[id]]
      R <- model$R
      stopifnot(
        dates_equal(model$Dates, forecast_dates),
        identical(model$Markets, zones),
        identical(dim(R), c(6L, 6L)),
        all(is.finite(R)),
        max_error(R, t(R)) <= settings$MatrixTolerance,
        max_error(diag(R), rep(1, 6L)) <=
          settings$MatrixTolerance
      )
      eigen_min <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)
      stopifnot(
        eigen_min > settings$MatrixTolerance,
        model$FamilyCode %in% c(0L, 1L, 2L)
      )
      if (model$FamilyCode == 2L) {
        stopifnot(is.finite(model$Nu), model$Nu > 2)
      }
      dimnames(R) <- list(zones, zones)
      multivariate_store[[id]]$R <- R
    }

    # Check the marginal inputs against the markets used in Script 10.
    key <- paste(row$Framework, row$Scheme, sprintf("PH%02d", row$PH), sep = "_")
    inputs <- marginal_store[[key]][model$Markets]
    expected_fallbacks <- Reduce(
      `+`,
      lapply(inputs, function(x) as.integer(x$AdaptiveFallback))
    )
    expected_age <- Reduce(
      pmax,
      lapply(inputs, `[[`, "ParameterAgeDays")
    )
    expected_eligible <- Reduce(
      `&`,
      lapply(inputs, `[[`, "BacktestEligible")
    )
    stopifnot(
      isTRUE(row$Framework == model$Framework),
      isTRUE(row$Scheme == model$Scheme),
      isTRUE(row$PH == model$PH),
      isTRUE(row$FamilyCode == model$FamilyCode),
      length(model$MarginalRefitWeek) == n_test,
      length(model$MarginalFallbackCount) == n_test,
      length(model$AnyMarginalFallback) == n_test,
      length(model$MaximumMarginalParameterAgeDays) == n_test,
      length(model$BacktestEligible) == n_test,
      all(model$MarginalRefitWeek == weekly_schedule$Week[block_id]),
      all(model$MarginalFallbackCount == expected_fallbacks),
      all(model$AnyMarginalFallback == (expected_fallbacks > 0L)),
      all(model$MaximumMarginalParameterAgeDays == expected_age),
      all(model$BacktestEligible == expected_eligible)
    )
    dependence_audit[[i]] <- data.frame(
      ForecastID = id,
      Dimension = row$Dimension,
      Family = row$Family,
      Type = row$Type,
      Observations = n_test,
      NumericallyRecovered = row$NumericallyRecovered,
      FallbackDays = sum(model$AnyMarginalFallback),
      MaxParameterAgeDays = max(model$MaximumMarginalParameterAgeDays),
      MinimumEigenvalue = eigen_min,
      Valid = TRUE
    )
  }

  dependence_audit <- combine_rows(dependence_audit)
  write_table(dependence_audit, "03_DependenceSimulationInputValidation")
  write_table(model_grid, "04_UniquePredictiveSimulationGrid")
  write_table(route_map, "05_PredictiveSimulationRouteMap")

  announce("All dependence simulation inputs validated.")


################################################################################
# 7. COMMON RANDOM NUMBERS
################################################################################

  # Models for the same date and hour use the same draws on every worker.
  simulation_seed <- function(ph, day_index) {
    as.integer(settings$Seed + 10000L * ph + day_index)
  }

  make_common_random <- function(ph, day_index, n = settings$Simulations) {
    set.seed(simulation_seed(ph, day_index), kind = "L'Ecuyer-CMRG")
    U <- matrix(
      runif(n * length(zones)),
      nrow = n,
      ncol = length(zones),
      dimnames = list(NULL, zones)
    )
    radial_uniform <- runif(n)
    list(U = clip_uniform(U), Radial = clip_uniform(radial_uniform))
  }


################################################################################
# 8. BIVARIATE COPULA SIMULATION
################################################################################

  simulate_bivariate_uniforms <- function(base, markets, code, theta, eta) {
    validate_bivariate_parameters(code, theta, eta)
    u <- base$U[, markets[1L]]
    v <- base$U[, markets[2L]]
    if (code == 0L) {
      result <- cbind(u, v)
    } else if (code == 1L) {
      x <- qnorm(u)
      z <- qnorm(v)
      y <- theta * x + sqrt(1 - theta^2) * z
      result <- cbind(u, pnorm(y))
    } else if (code == 2L) {
      # Conditioning on the first draw adds one degree of freedom.
      x <- qt(u, df = eta)
      conditional_scale <- sqrt((eta + x^2) / (eta + 1) * (1 - theta^2))
      y <- theta * x + conditional_scale * qt(v, df = eta + 1)
      result <- cbind(u, pt(y, df = eta))
    } else {
      # Draw the second uniform conditional on the first.
      y <- VineCopula::BiCopHinv1(
        u1 = u,
        u2 = v,
        family = code,
        par = theta,
        par2 = eta,
        check.pars = FALSE
      )
      result <- cbind(u, y)
    }
    colnames(result) <- markets
    clipped <- sum(result < settings$PITEpsilon | result > 1 - settings$PITEpsilon)
    result <- clip_uniform(result)
    list(U = result, Clipped = clipped)
  }


################################################################################
# 9. SIX-MARKET COPULA SIMULATION
################################################################################

  simulate_multivariate_uniforms <- function(base, model) {
    code <- model$FamilyCode
    R <- model$R
    if (code == 0L) {
      result <- base$U
    } else {
      Z <- qnorm(base$U)
      # R returns the upper triangular Cholesky factor. Draws are in rows.
      X <- Z %*% chol(R)
      if (code == 1L) {
        result <- pnorm(X)
      } else if (code == 2L) {
        nu <- model$Nu
        # Use the same scale for all six prices within a scenario.
        radial <- sqrt(qchisq(base$Radial, df = nu) / nu)
        stopifnot(all(is.finite(radial)), all(radial > 0))
        T <- sweep(X, 1L, radial, "/")
        result <- pt(T, df = nu)
      } else {
        stop("Unsupported multivariate copula.")
      }
    }
    colnames(result) <- zones
    clipped <- sum(result < settings$PITEpsilon | result > 1 - settings$PITEpsilon)
    result <- clip_uniform(result)
    list(U = result, Clipped = clipped)
  }


################################################################################
# 10. INVERSE MARGINAL DISTRIBUTIONS
################################################################################

  inverse_marginal <- function(u, marginal_row) {
    distribution <- as.character(marginal_row$Distribution)
    mu <- as.numeric(marginal_row$ConditionalMean)
    sig <- as.numeric(marginal_row$ConditionalSigma)
    stopifnot(
      is.finite(mu),
      is.finite(sig),
      sig > 0,
      all(u > 0 & u < 1)
    )
    if (distribution == "norm") {
      z <- qnorm(u)
    } else if (distribution == "std") {
      nu <- as.numeric(marginal_row$Shape)
      stopifnot(is.finite(nu), nu > 2)
      # Scale the Student-t draw to unit variance before applying volatility.
      z <- sqrt((nu - 2) / nu) * qt(u, df = nu)
    } else if (distribution == "sstd") {
      nu <- as.numeric(marginal_row$Shape)
      skew <- as.numeric(marginal_row$Skew)
      stopifnot(
        is.finite(nu),
        nu > 2,
        is.finite(skew),
        skew > 0
      )
      z <- rugarch::qdist(
        distribution = "sstd",
        p = u,
        mu = 0,
        sigma = 1,
        shape = nu,
        skew = skew
      )
    } else {
      stop("Unsupported marginal distribution: ", distribution)
    }
    result <- mu + sig * z
    stopifnot(length(result) == length(u), all(is.finite(result)))
    result
  }


################################################################################
# 11. SIMULATION CHECKS
################################################################################

################################################################################
# 11.1 Common Draws and Bivariate Copulas
################################################################################

  test_base <- make_common_random(ph = 12L, day_index = 1L)
  test_base_repeat <- make_common_random(ph = 12L, day_index = 1L)
  stopifnot(identical(test_base, test_base_repeat))
  test_markets <- c("DK1", "DE")
  independent <- simulate_bivariate_uniforms(test_base, test_markets, 0L, 0, 0)
  stopifnot(identical(independent$U, test_base$U[, test_markets, drop = FALSE]))
  gaussian <- simulate_bivariate_uniforms(test_base, test_markets, 1L, 0.65, 0)
  student <- simulate_bivariate_uniforms(test_base, test_markets, 2L, 0.65, 7.35)
  expected_tau <- 2 / pi * asin(0.65)
  gaussian_tau <- cor(gaussian$U[, 1L], gaussian$U[, 2L], method = "kendall")
  student_tau <- cor(student$U[, 1L], student$U[, 2L], method = "kendall")
  stopifnot(
    abs(gaussian_tau - expected_tau) < 0.04,
    abs(student_tau - expected_tau) < 0.04
  )

  unit_audit <- data.frame(
    Test = c(
      "DeterministicCommonRandomNumbers",
      "IndependenceExactReconstruction",
      "GaussianKendallTau",
      "StudentTKendallTau"
    ),
    Error = c(
      0,
      0,
      abs(gaussian_tau - expected_tau),
      abs(student_tau - expected_tau)
    ),
    Tolerance = c(0, 0, 0.04, 0.04),
    Valid = TRUE
  )

################################################################################
# 11.2 Inverse Conditional Distributions for Archimedean Copulas
################################################################################

  test_families <- data.frame(
    FamilyCode = c(3, 13, 23, 33, 4, 14, 24, 34, 6, 16, 26, 36, 7, 17, 27, 37, 5),
    Par = c(2, 2, -2, -2, 2, 2, -2, -2, 2, 2, -2, -2, 1, 1, -1, -1, 5),
    Par2 = c(rep(0, 12), 2, 2, -2, -2, 0)
  )

  u_test <- c(0.05, 0.10, 0.30, 0.50, 0.70, 0.90, 0.95)
  v_test <- rev(u_test)
  archimedean_audit <- list()

  for (i in seq_len(nrow(test_families))) {
    a <- test_families[i, ]
    v <- VineCopula::BiCopHinv1(
      u1 = u_test,
      u2 = v_test,
      family = a$FamilyCode,
      par = a$Par,
      par2 = a$Par2,
      check.pars = FALSE
    )
    recovered <- VineCopula::BiCopHfunc1(
      u1 = u_test,
      u2 = v,
      family = a$FamilyCode,
      par = a$Par,
      par2 = a$Par2,
      check.pars = FALSE
    )
    error <- max_error(recovered, v_test)
    stopifnot(error <= 1e-5)
    archimedean_audit[[i]] <- data.frame(
      FamilyCode = a$FamilyCode,
      MaximumInversionError = error,
      Valid = TRUE
    )
  }

  archimedean_audit <- combine_rows(archimedean_audit)
  write_table(archimedean_audit, "06_ArchimedeanSimulationUnitValidation")

################################################################################
# 11.3 Marginal Quantiles
################################################################################

  p_test <- c(0.001, 0.01, 0.05, 0.50, 0.95, 0.99, 0.999)
  marginal_unit_audit <- list()

  test_distributions <- data.frame(
    Distribution = c("norm", "std", "std", "sstd", "sstd"),
    Shape = c(5, 2.10, 8, 3.50, 8),
    Skew = c(1, 1, 1, 0.70, 1.30),
    ConditionalMean = 30,
    ConditionalSigma = 15
  )

  for (i in seq_len(nrow(test_distributions))) {
    a <- test_distributions[i, ]
    x <- inverse_marginal(p_test, a)
    ref <- rugarch::qdist(
      distribution = a$Distribution,
      p = p_test,
      mu = a$ConditionalMean,
      sigma = a$ConditionalSigma,
      shape = a$Shape,
      skew = a$Skew
    )
    assert_equal(x, ref, "Marginal inverse distribution")
    marginal_unit_audit[[i]] <- data.frame(
      Distribution = a$Distribution,
      Shape = a$Shape,
      Skew = a$Skew,
      MaximumQuantileError = max_error(x, ref),
      Valid = TRUE
    )
  }

  marginal_unit_audit <- combine_rows(marginal_unit_audit)
  write_table(marginal_unit_audit, "07_MarginalSimulationUnitValidation")

################################################################################
# 11.4 Six-Market Scenarios
################################################################################

  test_R <- matrix(0.4, nrow = 6L, ncol = 6L)
  diag(test_R) <- 1
  dimnames(test_R) <- list(zones, zones)
  test_mv_model <- list(
    FamilyCode = 1L,
    R = test_R,
    Nu = NA_real_
  )
  test_mv <- simulate_multivariate_uniforms(test_base, test_mv_model)
  stopifnot(
    identical(dim(test_mv$U), c(settings$Simulations, 6L)),
    identical(colnames(test_mv$U), zones)
  )
  gaussian_matrix_error <- max_error(cor(qnorm(test_mv$U)), test_R)
  stopifnot(gaussian_matrix_error < 0.06)

  # Check the six-market Student-t simulation using a common radial draw.
  test_mv_model$FamilyCode <- 2L
  test_mv_model$Nu <- 7.35
  test_mv_t <- simulate_multivariate_uniforms(test_base, test_mv_model)
  student_matrix_error <- max_error(cor(qt(test_mv_t$U, df = 7.35)), test_R)
  stopifnot(student_matrix_error < 0.08)

  unit_audit <- rbind(
    unit_audit,
    data.frame(
      Test = c("MultivariateGaussianCorrelation", "MultivariateStudentTCorrelation"),
      Error = c(gaussian_matrix_error, student_matrix_error),
      Tolerance = c(0.06, 0.08),
      Valid = TRUE
    )
  )

  write_table(unit_audit, "08_GeneralSimulationUnitValidation")

  announce("Simulation unit validation: PASSED")


################################################################################
# 12. EMPIRICAL PREDICTIVE DISTRIBUTIONS
################################################################################

################################################################################
# 12.1 Continuous Ranked Probability Score
################################################################################

  # Use the order statistics to compute CRPS without a pairwise distance matrix.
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

################################################################################
# 12.2 Empirical Quantiles
################################################################################

  quantile_sorted <- function(x_sorted, probabilities) {
    n <- length(x_sorted)
    index <- pmax(1L, pmin(n, ceiling(probabilities * n - 1e-10)))
    x_sorted[index]
  }

################################################################################
# 12.3 Expected Shortfall
################################################################################

  # Include only the required fraction of the observation at the tail boundary.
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
# 12.4 Distribution Summaries
################################################################################

  # Sort each sample once for its quantiles, tail means and CRPS.
  distribution_summary <- function(x, y) {
    stopifnot(
      length(x) == settings$Simulations,
      all(is.finite(x)),
      is.finite(y)
    )
    s <- sort(x, method = "quick")
    q <- quantile_sorted(s, settings$QuantileLevels)
    result <- c(
      SimulatedMean = mean(x),
      SimulatedVariance = var(x),
      CRPS = crps_sorted(s, y),
      Q01 = q[1L],
      Q025 = q[2L],
      Q05 = q[3L],
      Q10 = q[4L],
      Median = q[5L],
      Q90 = q[6L],
      Q95 = q[7L],
      Q975 = q[8L],
      Q99 = q[9L],
      ES01Lower = es_sorted(s, 0.01, FALSE),
      ES05Lower = es_sorted(s, 0.05, FALSE),
      ES10Lower = es_sorted(s, 0.10, FALSE),
      ES90Upper = es_sorted(s, 0.10, TRUE),
      ES95Upper = es_sorted(s, 0.05, TRUE),
      ES99Upper = es_sorted(s, 0.01, TRUE),
      PITLower = mean(x < y),
      PITUpper = mean(x <= y),
      NearZeroProbability = mean(abs(x) <= settings$ZeroTolerance),
      MinimumSimulation = min(x),
      MaximumSimulation = max(x)
    )
    stopifnot(
      all(is.finite(result)),
      all(diff(q) >= 0),
      result["PITLower"] <= result["PITUpper"],
      result["ES01Lower"] <= result["Q01"] + 1e-7,
      result["ES05Lower"] <= result["Q05"] + 1e-7,
      result["ES10Lower"] <= result["Q10"] + 1e-7,
      result["ES90Upper"] >= result["Q90"] - 1e-7,
      result["ES95Upper"] >= result["Q95"] - 1e-7,
      result["ES99Upper"] >= result["Q99"] - 1e-7
    )
    result
  }

################################################################################
# 12.5 Checks on Quantiles, Tail Means and Scores
################################################################################

  test_x <- c(-10, -5, 0, 0, 10, 20)
  test_y <- 3
  reference_crps <- mean(
    abs(test_x - test_y)
  ) - 0.5 * mean(abs(outer(test_x, test_x, "-"))
  )
  crps_unit_error <- abs(crps_sorted(sort(test_x), test_y) - reference_crps)
  test_es <- sort(c(-20, -20, rep(0, 96), 10, 10))
  lower_es_error <- abs(es_sorted(test_es, 0.05, FALSE) - (-8))
  upper_es_error <- abs(es_sorted(test_es, 0.05, TRUE) - 4)
  stopifnot(
    crps_unit_error <= 1e-10,
    lower_es_error <= 1e-10,
    upper_es_error <= 1e-10
  )

  distribution_unit_audit <- data.frame(
    Test = c(
      "IndependentPairwiseCRPS",
      "LowerTailExpectedShortfall",
      "UpperTailExpectedShortfall"
    ),
    Error = c(crps_unit_error, lower_es_error, upper_es_error),
    Tolerance = 1e-10,
    Valid = TRUE
  )

  write_table(distribution_unit_audit, "08b_DistributionalScoringUnitValidation")

  announce("Distributional scoring validation: PASSED")


################################################################################
# 13. CONDITIONAL MOMENTS AND HEDGE RATIOS
################################################################################

################################################################################
# 13.1 Covariance, Spread Variance and Hedge Ratios
################################################################################

  # Combine the simulated price correlation with the fitted marginal scales.
  # Keep the raw Monte Carlo estimate for comparison.
  hedge_moments <- function(
      price_a,
      price_b,
      marginal_a,
      marginal_b,
      independent = FALSE
  ) {
    mu_a <- marginal_a$ConditionalMean
    mu_b <- marginal_b$ConditionalMean
    sig_a <- marginal_a$ConditionalSigma
    sig_b <- marginal_b$ConditionalSigma
    theoretical_var_a <- sig_a^2
    theoretical_var_b <- sig_b^2
    simulated_var_a <- var(price_a)
    simulated_var_b <- var(price_b)
    covariance_raw <- cov(price_a, price_b)
    correlation_raw <- covariance_raw / sqrt(simulated_var_a * simulated_var_b)
    stopifnot(
      simulated_var_a > 0,
      simulated_var_b > 0,
      is.finite(correlation_raw),
      abs(correlation_raw) <= 1 + 1e-10
    )
    correlation <- max(-1, min(1, correlation_raw))

    # Under independence the fitted covariance is exactly zero.
    covariance_adjusted <- if (independent) {
      0
    } else {
      correlation * sig_a * sig_b
    }
    spread_variance <- theoretical_var_a + theoretical_var_b - 2 * covariance_adjusted
    stopifnot(spread_variance >= -1e-7 * max(1, theoretical_var_a, theoretical_var_b))

    hedge_ratio <- covariance_adjusted / theoretical_var_b
    hedge_ratio_raw <- covariance_raw / simulated_var_b
    hedge_ratio_constrained <- max(
      settings$HedgeLowerBound,
      min(settings$HedgeUpperBound, hedge_ratio)
    )

    innovation_a <- price_a - mu_a
    innovation_b <- price_b - mu_b
    realized_a <- marginal_a$RealizedPrice - mu_a
    realized_b <- marginal_b$RealizedPrice - mu_b
    hedge_pnl <- innovation_a - hedge_ratio * innovation_b
    constrained_pnl <- innovation_a - hedge_ratio_constrained * innovation_b
    realized_hedged <- realized_a - hedge_ratio * realized_b
    realized_constrained <- realized_a - hedge_ratio_constrained * realized_b
    theoretical_hedged_variance <-
      theoretical_var_a +
      hedge_ratio^2 * theoretical_var_b - 2 * hedge_ratio * covariance_adjusted
    theoretical_constrained_variance <-
      theoretical_var_a +
      hedge_ratio_constrained^2 *
      theoretical_var_b - 2 * hedge_ratio_constrained * covariance_adjusted
    stopifnot(
      theoretical_hedged_variance >= -1e-7 * max(1, theoretical_var_a),
      theoretical_constrained_variance >= -1e-7 * max(1, theoretical_var_a)
    )
    list(
      Moments = c(
        MarginalMeanA = mu_a,
        MarginalMeanB = mu_b,
        MarginalVarianceA = theoretical_var_a,
        MarginalVarianceB = theoretical_var_b,
        SimulatedMarginalMeanA = mean(price_a),
        SimulatedMarginalMeanB = mean(price_b),
        SimulatedMarginalVarianceA = simulated_var_a,
        SimulatedMarginalVarianceB = simulated_var_b,
        SimulatedCovariance = covariance_raw,
        SimulatedCorrelation = correlation_raw,
        MomentAdjustedCovariance = covariance_adjusted,
        MomentAdjustedSpreadVariance = max(0, spread_variance),
        VarianceRatioA = simulated_var_a / theoretical_var_a,
        VarianceRatioB = simulated_var_b / theoretical_var_b,
        HedgeRatioRaw = hedge_ratio_raw,
        HedgeRatio = hedge_ratio,
        HedgeRatioConstrained = hedge_ratio_constrained,
        ConditionalHedgedVariance = max(0, theoretical_hedged_variance),
        ConditionalConstrainedVariance = max(0, theoretical_constrained_variance),
        RealizedInnovationA = realized_a,
        RealizedInnovationB = realized_b,
        RealizedSpreadInnovation = realized_a - realized_b,
        RealizedHedgedInnovation = realized_hedged,
        RealizedConstrainedInnovation = realized_constrained,
        SimulatedHedgedVariance = var(hedge_pnl),
        SimulatedConstrainedVariance = var(constrained_pnl)
      ),
      Hedge = hedge_pnl,
      ConstrainedHedge = constrained_pnl
    )
  }

################################################################################
# 13.2 Tail Risk of Hedged Innovations
################################################################################

  hedge_tail_summary <- function(x) {
    s <- sort(x, method = "quick")
    q <- quantile_sorted(s, c(0.01, 0.05, 0.95, 0.99))
    c(
      Q01 = q[1L],
      Q05 = q[2L],
      Q95 = q[3L],
      Q99 = q[4L],
      ES01Lower = es_sorted(s, 0.01, FALSE),
      ES05Lower = es_sorted(s, 0.05, FALSE),
      ES95Upper = es_sorted(s, 0.05, TRUE),
      ES99Upper = es_sorted(s, 0.01, TRUE)
    )
  }


################################################################################
# 14. FORECAST RECORDS FOR EACH MARKET PAIR AND HOUR
################################################################################

  summarize_pair <- function(
      price_a,
      price_b,
      marginal_a,
      marginal_b,
      independent,
      primary,
      clipped
  ) {
    spread <- price_a - price_b
    realized_spread <- marginal_a$RealizedPrice - marginal_b$RealizedPrice
    if (abs(realized_spread) <= settings$ZeroTolerance) {
      realized_spread <- 0
    }

    # The forecast mean follows directly from the two price forecasts.
    analytic_mean <- marginal_a$ConditionalMean - marginal_b$ConditionalMean
    d <- distribution_summary(spread, realized_spread)
    h <- hedge_moments(price_a, price_b, marginal_a, marginal_b, independent)

    # Save the tail summaries for primary hedges. The other draws can be replayed.
    hedge_tail <- rep(NA_real_, 8L)
    constrained_tail <- rep(NA_real_, 8L)
    tail_names <- c(
      "Q01",
      "Q05",
      "Q95",
      "Q99",
      "ES01Lower",
      "ES05Lower",
      "ES95Upper",
      "ES99Upper"
    )
    if (primary) {
      hedge_tail <- hedge_tail_summary(h$Hedge)
      constrained_tail <- hedge_tail_summary(h$ConstrainedHedge)
    }
    names(hedge_tail) <- paste0("Hedge", tail_names)
    names(constrained_tail) <- paste0("ConstrainedHedge", tail_names)
    forecast_error <- realized_spread - analytic_mean
    c(
      RealizedSpread = realized_spread,
      PredictiveMean = analytic_mean,
      PredictiveVariance = unname(h$Moments["MomentAdjustedSpreadVariance"]),
      d,
      h$Moments,
      hedge_tail,
      constrained_tail,
      ForecastError = forecast_error,
      AbsoluteError = abs(forecast_error),
      SquaredError = forecast_error^2,
      Covered95 = as.numeric(
        realized_spread >= d["Q025"] && realized_spread <= d["Q975"]
      ),
      IntervalWidth95 = unname(d["Q975"] - d["Q025"]),
      ZeroProbability = 0,
      RealizedZero = as.numeric(realized_spread == 0),
      SimulationClips = clipped,
      BacktestEligible = as.numeric(
        marginal_a$BacktestEligible && marginal_b$BacktestEligible
      ),
      DSTAdjusted = as.numeric(marginal_a$DSTAdjusted || marginal_b$DSTAdjusted),
      AnyMarginalFallback = as.numeric(
        marginal_a$AdaptiveFallback || marginal_b$AdaptiveFallback
      )
    )
  }


################################################################################
# 15. SIMULATION INPUTS BY MODEL
################################################################################

################################################################################
# 15.1 Marginal Forecasts
################################################################################

  get_marginal_inputs <- function(row) {
    key <- paste(row$Framework, row$Scheme, sprintf("PH%02d", row$PH), sep = "_")
    m <- marginal_store[[key]]
    stopifnot(length(m) == 6L, identical(names(m), zones))
    m
  }

################################################################################
# 15.2 Model Identifiers and Delivery Dates
################################################################################

  make_metadata <- function(row, zone, dates) {
    data.frame(
      ForecastID = row$ForecastID,
      ModelID = row$ModelID,
      Framework = row$Framework,
      Scheme = row$Scheme,
      Dimension = row$Dimension,
      Type = row$Type,
      FamilyCode = row$FamilyCode,
      Family = row$Family,
      PH = row$PH,
      Zone = zone,
      ReferenceZone = reference_zone,
      Pair = paste0(zone, "-DE"),
      PairID = sprintf("%s_DE_PH%02d", zone, row$PH),
      PrimarySelected = row$PrimarySelected,
      NumericallyRecovered = row$NumericallyRecovered,
      Date = dates,
      Week = as.character(
        forecast_dates[1L] +
          settings$RefitDays *
          (as.integer(dates - forecast_dates[1L]) %/% settings$RefitDays)
      ),
      ForecastOrigin = dates - 1L,
      StateInformationEnd = dates - 1L,
      Simulations = settings$Simulations
    )
  }


################################################################################
# 16. BIVARIATE PRICE AND SPREAD FORECASTS
################################################################################

  run_bivariate <- function(row) {
    model <- bivariate_store[[row$ForecastID]]
    marginals <- get_marginal_inputs(row)
    markets <- model$Markets
    zone <- markets[1L]
    a <- marginals[[markets[1L]]]
    b <- marginals[[markets[2L]]]
    records <- vector("list", n_test)
    for (j in seq_len(n_test)) {
      base <- make_common_random(row$PH, j)
      simulation <- simulate_bivariate_uniforms(
        base = base,
        markets = markets,
        code = model$FamilyCode,
        theta = model$Par[j],
        eta = model$Par2[j]
      )
      price_a <- inverse_marginal(simulation$U[, 1L], a[j, , drop = FALSE])
      price_b <- inverse_marginal(simulation$U[, 2L], b[j, , drop = FALSE])
      records[[j]] <- summarize_pair(
        price_a = price_a,
        price_b = price_b,
        marginal_a = a[j, , drop = FALSE],
        marginal_b = b[j, , drop = FALSE],
        independent = model$FamilyCode == 0L,
        primary = row$PrimarySelected,
        clipped = simulation$Clipped
      )
    }
    result <- as.data.frame(do.call(rbind, records))
    metadata <- make_metadata(row, zone, forecast_dates)
    result <- cbind(metadata, result)
    result$Par <- model$Par
    result$Par2 <- model$Par2
    result$Valid <- TRUE
    list(Forecasts = result, MultivariateCovariances = NULL)
  }


################################################################################
# 17. SIX-MARKET PRICE AND SPREAD FORECASTS
################################################################################

  # Each scenario uses one DE price for all five local spreads.
  run_multivariate <- function(row) {
    model <- multivariate_store[[row$ForecastID]]
    marginals <- get_marginal_inputs(row)
    records <- setNames(vector("list", length(local_zones)), local_zones)
    for (zone in local_zones) {
      records[[zone]] <- vector("list", n_test)
    }
    covariance_records <- vector("list", n_test)
    for (j in seq_len(n_test)) {
      base <- make_common_random(row$PH, j)
      simulation <- simulate_multivariate_uniforms(base, model)
      P <- matrix(
        NA_real_,
        nrow = settings$Simulations,
        ncol = length(zones),
        dimnames = list(NULL, zones)
      )
      for (zone in zones) {
        P[, zone] <- inverse_marginal(
          simulation$U[, zone],
          marginals[[zone]][j, , drop = FALSE]
        )
      }
      stopifnot(all(is.finite(P)))
      simulated_covariance <- cov(P)
      simulated_correlation <- cor(P)
      sigmas <- vapply(
        zones,
        function(zone) {
          marginals[[zone]]$ConditionalSigma[j]
        },
        numeric(1)
      )
      if (model$FamilyCode == 0L) {
        adjusted_covariance <- diag(sigmas^2)
      } else {
        adjusted_covariance <- diag(sigmas) %*%
          simulated_correlation %*%
          diag(sigmas)
      }
      dimnames(adjusted_covariance) <- list(zones, zones)
      covariance_eigenvalue <- min(
        eigen(adjusted_covariance, symmetric = TRUE, only.values = TRUE)$values
      )
      stopifnot(
        all(is.finite(adjusted_covariance)),
        covariance_eigenvalue >= -1e-7 * max(diag(adjusted_covariance))
      )
      covariance_records[[j]] <- list(
        Date = forecast_dates[j],
        SimulatedCovariance = simulated_covariance,
        SimulatedCorrelation = simulated_correlation,
        MomentAdjustedCovariance = adjusted_covariance,
        MinimumEigenvalue = covariance_eigenvalue,
        SimulationClips = simulation$Clipped
      )
      for (zone in local_zones) {
        records[[zone]][[j]] <- summarize_pair(
          price_a = P[, zone],
          price_b = P[, reference_zone],
          marginal_a = marginals[[zone]][j, , drop = FALSE],
          marginal_b = marginals[[reference_zone]][j, , drop = FALSE],
          independent = model$FamilyCode == 0L,
          primary = row$PrimarySelected,
          clipped = simulation$Clipped
        )
      }
    }
    result <- combine_rows(
      lapply(
        local_zones,
        function(zone) {
          a <- as.data.frame(do.call(rbind, records[[zone]]))
          metadata <- make_metadata(row, zone, forecast_dates)
          a <- cbind(metadata, a)
          a$Par <- if (model$FamilyCode == 0L) {
            0
          } else {
            model$R[zone, reference_zone]
          }
          a$Par2 <- if (model$FamilyCode == 2L) {
            model$Nu
          } else {
            0
          }
          a$Valid <- TRUE
          a
        }
      )
    )
    list(Forecasts = result, MultivariateCovariances = covariance_records)
  }


################################################################################
# 18. SIMULATION RESULTS FOR EACH MODEL
################################################################################

  run_model <- function(row) {
    started <- Sys.time()
    result <- if (row$Dimension == 2L) {
      run_bivariate(row)
    } else {
      run_multivariate(row)
    }
    a <- result$Forecasts
    expected <- if (row$Dimension == 2L) {
      n_test
    } else {
      n_test * length(local_zones)
    }
    stopifnot(
      nrow(a) == expected,
      all(a$Valid),
      all(is.finite(a$PredictiveMean)),
      all(is.finite(a$PredictiveVariance)),
      all(a$PredictiveVariance >= 0),
      all(is.finite(a$CRPS)),
      all(a$CRPS >= 0),
      all(is.finite(a$HedgeRatio)),
      all(a$HedgeRatioConstrained >= settings$HedgeLowerBound),
      all(a$HedgeRatioConstrained <= settings$HedgeUpperBound),
      all(a$PITLower >= 0),
      all(a$PITUpper <= 1),
      all(a$PITLower <= a$PITUpper),
      !anyDuplicated(a[c("PairID", "Date")])
    )
    for (pair in unique(a$PairID)) {
      stopifnot(dates_equal(a$Date[a$PairID == pair], forecast_dates))
    }
    eligible <- a[a$BacktestEligible == 1, , drop = FALSE]

    # Count clipped uniforms once per scenario, including the shared DE draw.
    clipping_count <- if (row$Dimension == 2L) {
      sum(a$SimulationClips)
    } else {
      sum(
        vapply(
          result$MultivariateCovariances,
          function(x) x$SimulationClips,
          numeric(1)
        )
      )
    }
    result$Summary <- cbind(
      row,
      data.frame(
        Observations = nrow(a),
        EligibleObservations = nrow(eligible),
        MeanForecastError = mean(eligible$ForecastError),
        MAE = mean(eligible$AbsoluteError),
        RMSE = sqrt(mean(eligible$SquaredError)),
        CRPS = mean(eligible$CRPS),
        Coverage95 = mean(eligible$Covered95),
        MeanPredictiveVariance = mean(eligible$PredictiveVariance),
        MeanSimulatedVariance = mean(eligible$SimulatedVariance),
        MeanHedgeRatio = mean(eligible$HedgeRatio),
        MeanConstrainedHedgeRatio = mean(eligible$HedgeRatioConstrained),
        MinimumVarianceRatioA = min(eligible$VarianceRatioA),
        MinimumVarianceRatioB = min(eligible$VarianceRatioB),
        MaximumVarianceRatioA = max(eligible$VarianceRatioA),
        MaximumVarianceRatioB = max(eligible$VarianceRatioB),
        MaximumAbsoluteHedgeRatio = max(abs(eligible$HedgeRatio)),
        ClippedUniformsReported = clipping_count,
        Valid = TRUE,
        RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
      )
    )
    result
  }


################################################################################
# 19. SIMULATION MANIFEST
################################################################################

################################################################################
# 19.1 Forecast Inputs, Settings and Functions
################################################################################

  # Reuse completed simulations only when the inputs, settings and functions match.
  simulation_function_names <- c(
    "combine_rows",
    "read_safe",
    "save_new",
    "dates_equal",
    "max_error",
    "assert_equal",
    "clip_uniform",
    "safe_mean",
    "safe_max",
    "validate_bivariate_parameters",
    "simulation_seed",
    "make_common_random",
    "simulate_bivariate_uniforms",
    "simulate_multivariate_uniforms",
    "inverse_marginal",
    "crps_sorted",
    "quantile_sorted",
    "es_sorted",
    "distribution_summary",
    "hedge_moments",
    "hedge_tail_summary",
    "summarize_pair",
    "get_marginal_inputs",
    "make_metadata",
    "run_bivariate",
    "run_multivariate",
    "run_model"
  )

  manifest <- list(
    SourceMD5 = source_hashes,
    Settings = settings,
    ModelGrid = model_grid,
    RouteMap = route_map,
    ForecastDates = forecast_dates,
    WeeklySchedule = weekly_schedule,
    Zones = zones,
    Functions = setNames(
      lapply(
        simulation_function_names,
        function(nm) {
          paste(deparse(get(nm)), collapse = "\n")
        }
      ),
      simulation_function_names
    ),
    RVersion = R.version.string,
    PackageVersions = sapply(
      required_packages,
      function(p) {
        as.character(packageVersion(p))
      }
    )
  )

################################################################################
# 19.2 Run Directory and Recovery
################################################################################

  manifest_tmp <- tempfile(fileext = ".rds")
  saveRDS(manifest, manifest_tmp, version = 3, compress = FALSE)
  manifest_id <- md5(manifest_tmp)
  run_dir <- file.path(runs_dir, manifest_id)
  cache_dir <- file.path(run_dir, "Candidates")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_dir <- normalizePath(cache_dir, winslash = "/", mustWork = TRUE)
  manifest_path <- file.path(run_dir, "PredictiveSimulationManifest.rds")

  if (file.exists(manifest_path)) {
    stopifnot(identical(readRDS(manifest_path), manifest))
    announce("Compatible simulation manifest recovered.")
  } else {
    stopifnot(file.copy(manifest_tmp, manifest_path, overwrite = FALSE))
    announce("New simulation manifest created.")
  }

  unlink(manifest_tmp)
  manifest_hash <- md5(manifest_path)
  stopifnot(identical(manifest_hash, manifest_id))
  cat(
    "\nExisting candidate checkpoints:",
    length(list.files(cache_dir, pattern = "\\.rds$")),
    "\n"
  )


################################################################################
# 20. INDIVIDUAL SIMULATION CHECKPOINTS
################################################################################

  run_simulation_task <- function(row) {
    id <- row$ForecastID
    path <- file.path(cache_dir, paste0(id, ".rds"))
    signature <- list(ManifestMD5 = manifest_hash, ForecastID = id)
    tryCatch({
      expected <- if (row$Dimension == 2L) {
        n_test
      } else {
        n_test * length(local_zones)
      }
      if (file.exists(path)) {
        previous <- read_safe(path)
        if (
          !is.null(previous) &&
          identical(previous$Signature, signature) &&
          isTRUE(previous$Result$Summary$Valid) &&
          nrow(previous$Result$Forecasts) == expected &&
          all(previous$Result$Forecasts$Valid)
        ) {
          return(
            list(
              Success = TRUE,
              Recovered = TRUE,
              Summary = previous$Result$Summary,
              Path = path
            )
          )
        }
        # Keep incompatible results in the run folder before trying again.
        archive <- tempfile(
          pattern = paste0(id, "_Invalid_"),
          tmpdir = cache_dir,
          fileext = ".archive"
        )
        stopifnot(file.rename(path, archive))
      }
      result <- run_model(row)
      stopifnot(isTRUE(result$Summary$Valid))
      save_new(list(Signature = signature, Result = result), path)
      list(
        Success = TRUE,
        Recovered = FALSE,
        Summary = result$Summary,
        Path = path
      )
    },
    error = function(e) {
      list(
        Success = FALSE,
        Recovered = FALSE,
        Error = conditionMessage(e)
      )
    })
  }


################################################################################
# 21. PARALLEL SIMULATION
################################################################################

################################################################################
# 21.1 Worker Setup and Simulation Batches
################################################################################

  run_simulation_grid <- function(grid) {
    workers <- min(settings$Workers, nrow(grid))
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(
      cl,
      function(paths) {
        .libPaths(paths)
        NULL
      },
      .libPaths()
    )
    parallel::clusterEvalQ(
      cl,
      {
        library(rugarch)
        library(VineCopula)
        library(data.table)
        data.table::setDTthreads(1L)
        Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
        NULL
      }
    )
    objects <- unique(c(
      simulation_function_names,
      "run_simulation_task",
      "settings",
      "zones",
      "reference_zone",
      "local_zones",
      "forecast_dates",
      "two_parameter_families",
      "n_test",
      "marginal_store",
      "bivariate_store",
      "multivariate_store",
      "cache_dir",
      "manifest_hash"
    ))
    parallel::clusterExport(cl, objects, envir = environment(run_model))
    summaries <- vector("list", nrow(grid))
    recovered <- logical(nrow(grid))
    paths <- setNames(rep(NA_character_, nrow(grid)), grid$ForecastID)
    failures <- list()
    started <- Sys.time()
    record_progress("Starting the simulation grid with per-model checkpoints.")
    batches <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid)) / workers))
    for (batch in batches) {
      rows <- lapply(
        batch,
        function(i) {
          grid[i, , drop = FALSE]
        }
      )
      results <- parallel::parLapplyLB(cl, rows, run_simulation_task)

      # Retry failed models once and keep the successful simulations.
      retry <- which(!vapply(results, function(x) isTRUE(x$Success), logical(1)))
      if (length(retry)) {
        record_progress(
          paste("Retrying", paste(grid$ForecastID[batch[retry]], collapse = ", "))
        )
        results[retry] <- parallel::parLapplyLB(cl, rows[retry], run_simulation_task)
      }
      for (j in seq_along(batch)) {
        i <- batch[j]
        row <- rows[[j]]
        r <- results[[j]]
        elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
        if (isTRUE(r$Success)) {
          summaries[[i]] <- r$Summary
          recovered[i] <- r$Recovered
          paths[[row$ForecastID]] <- r$Path
          cat(
            sprintf(
              paste0(
                "[%04d/%04d] %.2f%% | ",
                "%s | ",
                "D=%d | ",
                "CRPS=%.5f | ",
                "RMSE=%.5f | ",
                "%s | ",
                "%.2f min\n"
              ),
              i,
              nrow(grid),
              100 * i / nrow(grid),
              row$ForecastID,
              row$Dimension,
              r$Summary$CRPS,
              r$Summary$RMSE,
              if (r$Recovered) {
                "Recovered"
              } else {
                "Completed"
              },
              elapsed
            )
          )
        } else {
          failures[[length(failures) + 1L]] <-
            data.frame(
              ForecastID = row$ForecastID,
              ModelID = row$ModelID,
              Framework = row$Framework,
              Scheme = row$Scheme,
              Dimension = row$Dimension,
              Family = row$Family,
              PH = row$PH,
              PrimarySelected = row$PrimarySelected,
              Error = r$Error
            )
          cat(
            sprintf(
              "[%04d/%04d] FAILED | %s | %s\n",
              i,
              nrow(grid),
              row$ForecastID,
              r$Error
            )
          )
          write_table(combine_rows(failures), "09_UnresolvedSimulationModels")
        }
        flush.console()
      }
      if (max(batch) %% 40L == 0L || max(batch) == nrow(grid)) {
        record_progress(
          sprintf(
            "Processed %d/%d | Reused %d | Unresolved %d | %.1f min",
            max(batch),
            nrow(grid),
            sum(recovered),
            length(failures),
            elapsed
          )
        )
      }
    }
    list(
      Summaries = combine_rows(summaries),
      Paths = paths,
      Recovered = recovered,
      Failures = combine_rows(failures)
    )
  }

################################################################################
# 21.2 Execution of the Simulation Grid
################################################################################

  cat("\n============================================================\n")
  cat("COMPLETE PREDICTIVE SIMULATION GRID\n")
  cat("============================================================\n")
  cat("Unique simulation models: 2880\n")
  cat("Bivariate models: 2592\n")
  cat("Multivariate models: 288\n")
  cat("Simulations per distribution:", settings$Simulations, "\n")
  cat("Parallel workers:", settings$Workers, "\n\n")
  simulation_execution <- run_simulation_grid(model_grid)
  simulation_results <- simulation_execution$Summaries
  simulation_paths <- simulation_execution$Paths
  failed_models <- simulation_execution$Failures
  recovery_status <- simulation_execution$Recovered

################################################################################
# 21.3 Unresolved Simulations
################################################################################

  if (nrow(failed_models) > 0L) {
    write_table(failed_models, "09_UnresolvedSimulationModels")
    print(failed_models, row.names = FALSE)
    stop(
      "Simulation grid contains unresolved failures. ",
      "Successful candidates have been preserved."
    )
  }

  stopifnot(
    nrow(simulation_results) == 2880L,
    all(simulation_results$Valid),
    all(file.exists(simulation_paths))
  )
  simulation_results$RecoveredFromCheckpoint <-
    recovery_status[match(simulation_results$ForecastID, model_grid$ForecastID)]
  write_table(simulation_results, "10_UniqueSimulationModelResults")

  record_progress("All 2,880 simulation models verified. Collecting daily results.")

  # Clear the earlier failure report once every model has passed.
  if (file.exists(file.path(tab, "09_UnresolvedSimulationModels.csv"))) {
    write_table(
      data.frame(ForecastID = character(), Error = character()),
      "09_UnresolvedSimulationModels"
    )
  }


################################################################################
# 22. COMBINED SIMULATION RESULTS
################################################################################

  forecast_list <- vector("list", nrow(model_grid))
  names(forecast_list) <- model_grid$ForecastID
  multivariate_covariances <- list()

  # Combine the distribution summaries and covariance matrices.
  for (i in seq_len(nrow(model_grid))) {
    id <- model_grid$ForecastID[i]
    obj <- readRDS(simulation_paths[[id]])
    stopifnot(
      identical(obj$Signature$ManifestMD5, manifest_hash),
      identical(obj$Signature$ForecastID, id),
      isTRUE(obj$Result$Summary$Valid)
    )
    forecast_list[[i]] <- obj$Result$Forecasts
    if (model_grid$Dimension[i] == 6L) {
      multivariate_covariances[[id]] <- obj$Result$MultivariateCovariances
    }
    rm(obj)
    if (i %% 50L == 0L || i == nrow(model_grid)) {
      cat("Collected", i, "/", nrow(model_grid), "candidate checkpoints\n")
      flush.console()
    }
  }

  forecast_records <- data.table::rbindlist(
    forecast_list,
    use.names = TRUE,
    fill = FALSE
  )
  rm(forecast_list)
  invisible(gc())
  expected_bivariate_records <- 2592L * n_test
  expected_multivariate_records <- 288L * n_test * length(local_zones)
  expected_total_records <- expected_bivariate_records + expected_multivariate_records

  stopifnot(
    nrow(forecast_records) == expected_total_records,
    nrow(forecast_records[Dimension == 2L]) == expected_bivariate_records,
    nrow(forecast_records[Dimension == 6L]) == expected_multivariate_records,
    length(multivariate_covariances) == 288L,
    all(forecast_records$Valid),
    all(
      forecast_records$Week ==
        weekly_schedule$Week[block_id[match(forecast_records$Date, forecast_dates)]]
    )
  )
  data.table::setkey(forecast_records, ForecastID, PairID, Date)
  stopifnot(!anyDuplicated(forecast_records[, .(ForecastID, PairID, Date)]))
  cat("\nCombined predictive spread distributions:", nrow(forecast_records), "\n")


################################################################################
# 23. REALISED SPREADS AND FORECAST ORIGINS
################################################################################

  spreads <- readRDS(source_paths[["Spreads"]])
  spreads <- as.data.frame(spreads)
  spreads$Date <- as.Date(spreads$Date)
  spreads$PH <- as.integer(sub("^PH", "", as.character(spreads$PH)))

  realized <- data.table::as.data.table(
    spreads[
      spreads$Date %in% forecast_dates,
      c("Pair", "PH", "Date", "Spread", "BacktestEligible", "DSTAdjusted")
    ]
  )
  rm(spreads)
  realized[, PairID := paste0(sub("-DE$", "", Pair), "_DE_PH", sprintf("%02d", PH))]
  stopifnot(nrow(realized) == 37200L, !anyDuplicated(realized[, .(PairID, Date)]))
  realized_key <- paste(realized$PairID, realized$Date, sep = "|")
  forecast_key <- paste(forecast_records$PairID, forecast_records$Date, sep = "|")
  index <- match(forecast_key, realized_key)
  stopifnot(!anyNA(index))
  spread_error <- max_error(forecast_records$RealizedSpread, realized$Spread[index])

  stopifnot(
    spread_error <= settings$ZeroTolerance,
    all(
      as.logical(
        forecast_records$BacktestEligible
      ) ==
        realized$BacktestEligible[index]
    ),
    all(as.logical(forecast_records$DSTAdjusted) == realized$DSTAdjusted[index]),
    all(forecast_records$ForecastOrigin == forecast_records$Date - 1L),
    all(forecast_records$StateInformationEnd == forecast_records$Date - 1L)
  )

  rm(realized_key, forecast_key, index, realized)
  invisible(gc())

  announce("Realized spread and forecast origin validation: PASSED")


################################################################################
# 24. PRIMARY BIVARIATE AND SIX-MARKET FORECASTS
################################################################################

  primary_route_map <- route_map[route_map$Primary, , drop = FALSE]
  primary_ids <- primary_route_map$ForecastID
  primary_bivariate <- forecast_records[ForecastID %in% primary_ids & Dimension == 2L]
  primary_multivariate <- forecast_records[
    ForecastID %in% primary_ids & Dimension == 6L
  ]
  stopifnot(
    nrow(primary_bivariate) == 37200L,
    nrow(primary_multivariate) == 37200L,
    length(unique(primary_bivariate$ForecastID)) == 120L,
    length(unique(primary_multivariate$ForecastID)) == 24L
  )
  primary_bivariate[, Benchmark := "IndirectBivariateBICFixed"]
  primary_multivariate[, Benchmark := "IndirectMultivariateBICFixed"]
  primary_indirect <- data.table::rbindlist(
    list(primary_bivariate, primary_multivariate),
    use.names = TRUE
  )
  stopifnot(nrow(primary_indirect) == 74400L)


################################################################################
# 25. SUMMARIES BY MODEL SELECTION RULE
################################################################################

  # Map the 4,800 selections back to the 2,880 distinct models.
  summary_columns <- setdiff(names(simulation_results), names(route_map))

  route_results <- merge(
    route_map,
    simulation_results[c("ForecastID", summary_columns)],
    by = "ForecastID",
    all.x = TRUE,
    sort = FALSE
  )
  stopifnot(
    nrow(route_results) == 4800L,
    all(route_results$Valid),
    !anyDuplicated(route_results$RouteID)
  )
  write_table(route_results, "11_AllSimulationRouteResults")
  write_table(subset(route_results, Primary), "12_PrimarySimulationModelResults")


################################################################################
# 26. MONTE CARLO VARIANCE DIAGNOSTICS
################################################################################

################################################################################
# 26.1 Simulated and Fitted Variances
################################################################################

  variance_diagnostics <- forecast_records[,
    .(
      Observations = .N,
      MeanVarianceRatioA = mean(VarianceRatioA),
      MedianVarianceRatioA = median(VarianceRatioA),
      MeanVarianceRatioB = mean(VarianceRatioB),
      MedianVarianceRatioB = median(VarianceRatioB),
      VarianceRatioABelowHalf = sum(VarianceRatioA < 0.5),
      VarianceRatioBBelowHalf = sum(VarianceRatioB < 0.5),
      VarianceRatioAAboveTwo = sum(VarianceRatioA > 2),
      VarianceRatioBAboveTwo = sum(VarianceRatioB > 2),
      MeanSpreadVarianceRatio = mean(
        SimulatedVariance / pmax(PredictiveVariance, 1e-12)
      ),
      MaximumAbsoluteMeanDiscrepancy = max(abs(SimulatedMean - PredictiveMean)),
      MeanAbsoluteHedgeRatioDiscrepancy = mean(abs(HedgeRatioRaw - HedgeRatio))
    ),
    by = .(Framework, Scheme, Dimension, Type, PrimarySelected)
  ]

  write_table(variance_diagnostics, "13_MonteCarloVarianceDiagnostics")

################################################################################
# 26.2 Variance Ratios by Market Pair and Hour
################################################################################

  primary_variance_diagnostics <- primary_indirect[
    BacktestEligible == 1,
    .(
      MeanVarianceRatioA = mean(VarianceRatioA),
      MeanVarianceRatioB = mean(VarianceRatioB),
      MedianVarianceRatioA = median(VarianceRatioA),
      MedianVarianceRatioB = median(VarianceRatioB),
      MeanSimulatedSpreadVariance = mean(SimulatedVariance),
      MeanAdjustedSpreadVariance = mean(PredictiveVariance),
      MeanAbsoluteSpreadMeanDiscrepancy = mean(abs(SimulatedMean - PredictiveMean)),
      MeanAbsoluteHedgeRatioDiscrepancy = mean(abs(HedgeRatioRaw - HedgeRatio))
    ),
    by = .(Dimension, PairID, Pair, PH)
  ]

  write_table(primary_variance_diagnostics, "14_PrimaryVarianceDiagnostics")


################################################################################
# 27. RANDOMISED PROBABILITY INTEGRAL TRANSFORMS
################################################################################

  # Include the observation in its randomised rank. Tied values share the
  # interval between the lowest and highest possible ranks.
  pit_randomizers <- unique(forecast_records[, .(PairID, Date)])
  data.table::setorder(pit_randomizers, PairID, Date)
  set.seed(settings$Seed + 12000L, kind = "L'Ecuyer-CMRG")
  pit_randomizers[, Randomizer := runif(.N)]
  stopifnot(nrow(pit_randomizers) == 37200L)
  forecast_records[
    pit_randomizers,
    on = .(PairID, Date),
    PITRandomizer := i.Randomizer
  ]
  stopifnot(!anyNA(forecast_records$PITRandomizer))
  forecast_records[, PredictivePIT := (
    Simulations * PITLower + PITRandomizer * (Simulations * (PITUpper - PITLower) + 1)
  ) / (Simulations + 1)]
  stopifnot(
    all(forecast_records$PredictivePIT > 0),
    all(forecast_records$PredictivePIT < 1)
  )
  forecast_records[, PITMidpoint := (PITLower + PITUpper) / 2]

  # Refresh the primary forecasts after adding the PITs.
  primary_bivariate <- forecast_records[ForecastID %in% primary_ids & Dimension == 2L]
  primary_multivariate <- forecast_records[
    ForecastID %in% primary_ids & Dimension == 6L
  ]
  primary_bivariate[, Benchmark := "IndirectBivariateBICFixed"]
  primary_multivariate[, Benchmark := "IndirectMultivariateBICFixed"]
  primary_indirect <- data.table::rbindlist(
    list(primary_bivariate, primary_multivariate)
  )


################################################################################
# 28. MATCHED DIRECT AND INDIRECT BENCHMARKS
################################################################################

################################################################################
# 28.1 Primary Benchmarks
################################################################################

  stopifnot(
    all(benchmark_columns %in% names(direct_benchmarks)),
    all(benchmark_columns %in% names(primary_indirect))
  )
  direct_benchmarks <- as.data.frame(direct_benchmarks)
  direct_comparison <- data.table::as.data.table(direct_benchmarks[benchmark_columns])
  indirect_comparison <- primary_indirect[, ..benchmark_columns]
  benchmark_records <- data.table::rbindlist(
    list(direct_comparison, indirect_comparison),
    use.names = TRUE
  )

  stopifnot(
    nrow(benchmark_records) == 223200L,
    length(unique(benchmark_records$Benchmark)) == 6L,
    !anyDuplicated(benchmark_records[, .(Benchmark, PairID, Date)])
  )

  benchmark_audit <- benchmark_records[,
    .(
      Benchmarks = .N,
      SpreadDiscrepancy = max(RealizedSpread) - min(RealizedSpread),
      EligibilityDiscrepancy = length(unique(BacktestEligible)) - 1L
    ),
    by = .(PairID, Date)
  ]

  stopifnot(
    nrow(benchmark_audit) == 37200L,
    all(benchmark_audit$Benchmarks == 6L),
    all(benchmark_audit$SpreadDiscrepancy <= settings$ZeroTolerance),
    all(benchmark_audit$EligibilityDiscrepancy == 0L)
  )
  write_table(benchmark_audit, "15_MatchedBenchmarkValidation")

################################################################################
# 28.2 Weekly Rolling Benchmarks
################################################################################

  adaptive_routes <- route_map[
    route_map$Framework == "BIC" &
      route_map$Scheme == "Adaptive" & route_map$Route == "FinalBIC", ,
    drop = FALSE
  ]
  stopifnot(nrow(adaptive_routes) == 144L)
  adaptive_bivariate <- forecast_records[
    ForecastID %in% adaptive_routes$ForecastID & Dimension == 2L
  ]
  adaptive_multivariate <- forecast_records[
    ForecastID %in% adaptive_routes$ForecastID & Dimension == 6L
  ]
  stopifnot(nrow(adaptive_bivariate) == 37200L, nrow(adaptive_multivariate) == 37200L)
  adaptive_bivariate[, Benchmark := "IndirectBivariateBICAdaptive"]
  adaptive_multivariate[, Benchmark := "IndirectMultivariateBICAdaptive"]
  adaptive_indirect <- data.table::rbindlist(
    list(adaptive_bivariate, adaptive_multivariate)
  )
  adaptive_comparison_records <- adaptive_indirect[, ..benchmark_columns]
  extended_benchmarks <- data.table::rbindlist(
    list(benchmark_records, adaptive_comparison_records),
    use.names = TRUE
  )

  extended_benchmark_audit <- extended_benchmarks[,
    .(
      Benchmarks = .N,
      SpreadDiscrepancy = max(RealizedSpread) - min(RealizedSpread),
      EligibilityDiscrepancy = length(unique(BacktestEligible)) - 1L
    ),
    by = .(PairID, Date)
  ]

  stopifnot(
    nrow(extended_benchmarks) == 297600L,
    nrow(extended_benchmark_audit) == 37200L,
    !anyDuplicated(extended_benchmarks[, .(Benchmark, PairID, Date)]),
    all(extended_benchmark_audit$Benchmarks == 8L),
    all(extended_benchmark_audit$SpreadDiscrepancy <= settings$ZeroTolerance),
    all(extended_benchmark_audit$EligibilityDiscrepancy == 0L)
  )
  write_table(extended_benchmark_audit, "15b_ExtendedBenchmarkValidation")


################################################################################
# 29. POINT AND DISTRIBUTIONAL FORECAST ACCURACY
################################################################################

  benchmark_evaluation <- benchmark_records[
    BacktestEligible == 1,
    .(
      Observations = .N,
      MeanForecastError = mean(ForecastError),
      MAE = mean(AbsoluteError),
      RMSE = sqrt(mean(SquaredError)),
      CRPS = mean(CRPS),
      Coverage95 = mean(Covered95),
      MeanIntervalWidth95 = mean(IntervalWidth95)
    ),
    by = Benchmark
  ]

  extended_benchmark_evaluation <- extended_benchmarks[
    BacktestEligible == 1,
    .(
      Observations = .N,
      MeanForecastError = mean(ForecastError),
      MAE = mean(AbsoluteError),
      RMSE = sqrt(mean(SquaredError)),
      CRPS = mean(CRPS),
      Coverage95 = mean(Covered95),
      MeanIntervalWidth95 = mean(IntervalWidth95)
    ),
    by = Benchmark
  ]

  market_evaluation <- extended_benchmarks[
    BacktestEligible == 1,
    .(
      Observations = .N,
      MeanForecastError = mean(ForecastError),
      MAE = mean(AbsoluteError),
      RMSE = sqrt(mean(SquaredError)),
      CRPS = mean(CRPS),
      Coverage95 = mean(Covered95)
    ),
    by = .(Benchmark, Pair)
  ]

  hourly_evaluation <- extended_benchmarks[
    BacktestEligible == 1,
    .(
      Observations = .N,
      MeanForecastError = mean(ForecastError),
      MAE = mean(AbsoluteError),
      RMSE = sqrt(mean(SquaredError)),
      CRPS = mean(CRPS),
      Coverage95 = mean(Covered95)
    ),
    by = .(Benchmark, PairID, Pair, PH)
  ]

  data.table::setorder(benchmark_evaluation, CRPS)
  data.table::setorder(extended_benchmark_evaluation, CRPS)
  write_table(benchmark_evaluation, "16_PreliminaryBenchmarkEvaluation")
  write_table(extended_benchmark_evaluation, "16b_ExtendedBenchmarkEvaluation")
  write_table(market_evaluation, "17_PreliminaryMarketEvaluation")
  write_table(hourly_evaluation, "18_PreliminaryHourlyEvaluation")
  cat("\n============================================================\n")
  cat("PRELIMINARY DIRECT AND INDIRECT FORECAST PERFORMANCE\n")
  cat("============================================================\n")
  print(extended_benchmark_evaluation, digits = 7)


################################################################################
# 30. EQUIVALENCE OF POINT FORECASTS
################################################################################

  # With common margins, every copula gives the same expected spread.
  mean_equivalence <- forecast_records[,
    .(
      Forecasts = .N,
      MaximumMeanDifference = max(PredictiveMean) - min(PredictiveMean)
    ),
    by = .(Framework, Scheme, PairID, Date)
  ]

  stopifnot(
    nrow(mean_equivalence) == 4L * 37200L,
    all(mean_equivalence$MaximumMeanDifference <= 1e-10)
  )
  write_table(mean_equivalence, "19_AnalyticalSpreadMeanEquivalence")

  announce("Copula-invariant analytical spread means: PASSED")


################################################################################
# 31. DIRECTIONAL TAIL RISK
################################################################################

################################################################################
# 31.1 Forecast Quantiles and Tail Means
################################################################################

  tail_specifications <- data.frame(
    Alpha = c(0.01, 0.05, 0.10, 0.90, 0.95, 0.99),
    Quantile = c("Q01", "Q05", "Q10", "Q90", "Q95", "Q99"),
    ES = c(
      "ES01Lower",
      "ES05Lower",
      "ES10Lower",
      "ES90Upper",
      "ES95Upper",
      "ES99Upper"
    )
  )

  tail_results <- list()
  eligible_benchmarks <- extended_benchmarks[BacktestEligible == 1]
  stopifnot(
    all(tail_specifications$Quantile %in% names(eligible_benchmarks)),
    all(tail_specifications$ES %in% names(eligible_benchmarks))
  )

  for (j in seq_len(nrow(tail_specifications))) {
    alpha <- tail_specifications$Alpha[j]
    quantile_column <- tail_specifications$Quantile[j]
    es_column <- tail_specifications$ES[j]
    a <- eligible_benchmarks[, .(Benchmark, PairID, Pair, PH, Date, RealizedSpread)]
    var_values <- eligible_benchmarks[[quantile_column]]
    es_values <- eligible_benchmarks[[es_column]]
    stopifnot(
      length(var_values) == nrow(a),
      length(es_values) == nrow(a),
      all(is.finite(var_values)),
      all(is.finite(es_values))
    )
    a[, VaR := var_values]
    a[, ES := es_values]
    a[, QuantileLoss := (
      alpha - as.numeric(RealizedSpread < VaR)
    ) * (RealizedSpread - VaR)]

    # Record both definitions of an exception when a loss equals its quantile.
    a[, StrictTailEvent := if (alpha < 0.5) {
      RealizedSpread < VaR
    } else {
      RealizedSpread > VaR
    }]
    a[, WeakTailEvent := if (alpha < 0.5) {
      RealizedSpread <= VaR
    } else {
      RealizedSpread >= VaR
    }]
    if (alpha < 0.5) {
      stopifnot(all(a$ES <= a$VaR + 1e-7))
    } else {
      stopifnot(all(a$ES >= a$VaR - 1e-7))
    }
    tail_results[[j]] <- a[,
      .(
        Alpha = alpha,
        Observations = .N,
        MeanQuantileLoss = mean(QuantileLoss),
        StrictTailFrequency = mean(StrictTailEvent),
        WeakTailFrequency = mean(WeakTailEvent),
        MeanVaR = mean(VaR),
        MeanES = mean(ES)
      ),
      by = .(Benchmark, PairID, Pair, PH)
    ]
    cat(
      sprintf(
        "[%d/%d] Quantile %.1f%% | Evaluation completed\n",
        j,
        nrow(tail_specifications),
        alpha * 100
      )
    )
    flush.console()
  }

  rm(a, eligible_benchmarks, var_values, es_values)
  tail_evaluation <- data.table::rbindlist(tail_results)

  tail_summary <- tail_evaluation[,
    .(
      MeanQuantileLoss = weighted.mean(MeanQuantileLoss, Observations),
      StrictTailFrequency = weighted.mean(StrictTailFrequency, Observations),
      WeakTailFrequency = weighted.mean(WeakTailFrequency, Observations),
      MeanVaR = weighted.mean(MeanVaR, Observations),
      MeanES = weighted.mean(MeanES, Observations)
    ),
    by = .(Benchmark, Alpha)
  ]

################################################################################
# 31.2 Exception Rates and Nominal Tail Probabilities
################################################################################

  tail_summary[, NominalTailProbability := pmin(Alpha, 1 - Alpha)]
  data.table::setorder(tail_summary, Benchmark, Alpha)

  stopifnot(
    nrow(tail_evaluation) == 5760L,
    nrow(tail_summary) == 48L,
    all(is.finite(tail_evaluation$MeanQuantileLoss)),
    all(tail_evaluation$MeanQuantileLoss >= 0),
    all(tail_evaluation$StrictTailFrequency <= tail_evaluation$WeakTailFrequency),
    all(tail_evaluation$StrictTailFrequency >= 0),
    all(tail_evaluation$WeakTailFrequency <= 1),
    all(is.finite(tail_evaluation$MeanVaR)),
    all(is.finite(tail_evaluation$MeanES))
  )

  write_table(tail_evaluation, "20_PreliminaryTailRiskEvaluation")
  write_table(tail_summary, "21_PreliminaryTailRiskSummary")
  cat("\n============================================================\n")
  cat("PRELIMINARY TAIL-RISK FORECAST EVALUATION\n")
  cat("============================================================\n")
  print(tail_summary, digits = 7)
  cat("\nMarket-hour tail evaluation records:",
      nrow(tail_evaluation), "\n")
  cat("Aggregate tail evaluation records:",
      nrow(tail_summary), "\n")

  announce("Preliminary tail-risk forecast evaluation: PASSED")


################################################################################
# 32. HEDGE RATIO DIAGNOSTICS
################################################################################

  hedge_diagnostics <- primary_indirect[
    BacktestEligible == 1,
    .(
      Observations = .N,
      MeanHedgeRatio = mean(HedgeRatio),
      MedianHedgeRatio = median(HedgeRatio),
      MinimumHedgeRatio = min(HedgeRatio),
      MaximumHedgeRatio = max(HedgeRatio),
      NegativeHedgeRatios = sum(HedgeRatio < 0),
      HedgeRatiosAboveTwo = sum(HedgeRatio > 2),
      ConstrainedObservations = sum(abs(HedgeRatio - HedgeRatioConstrained) > 1e-10),
      MeanRawHedgeRatio = mean(HedgeRatioRaw),
      MeanAdjustedHedgeRatio = mean(HedgeRatio),
      MeanConditionalVarianceReduction =
        mean(1 - ConditionalHedgedVariance / MarginalVarianceA),
      MeanConditionalConstrainedReduction =
        mean(1 - ConditionalConstrainedVariance / MarginalVarianceA)
    ),
    by = .(Dimension, Pair)
  ]

  write_table(hedge_diagnostics, "22_PrimaryHedgeRatioDiagnostics")


################################################################################
# 33. REPRODUCIBILITY OF THE FIRST FORECAST
################################################################################

  # Reproduce the first forecast for each primary model from its saved inputs.
  reproducibility_audit <- list()
  primary_grid <- model_grid[model_grid$PrimarySelected, , drop = FALSE]

  for (i in seq_len(nrow(primary_grid))) {
    row <- primary_grid[i, , drop = FALSE]
    m <- get_marginal_inputs(row)
    base <- make_common_random(row$PH, 1L)
    if (row$Dimension == 2L) {
      model <- bivariate_store[[row$ForecastID]]
      U <- simulate_bivariate_uniforms(
        base,
        model$Markets,
        model$FamilyCode,
        model$Par[1L],
        model$Par2[1L]
      )

      relevant_markets <- model$Markets
      P <- cbind(
        inverse_marginal(U$U[, 1L], m[[relevant_markets[1L]]][1L, ]),
        inverse_marginal(U$U[, 2L], m[[relevant_markets[2L]]][1L, ])
      )
      colnames(P) <- relevant_markets
      local <- relevant_markets[1L]
    } else {
      model <- multivariate_store[[row$ForecastID]]
      U <- simulate_multivariate_uniforms(base, model)
      P <- do.call(
        cbind,
        lapply(
          zones,
          function(zone) {
            inverse_marginal(U$U[, zone], m[[zone]][1L, ])
          }
        )
      )
      colnames(P) <- zones
      local <- local_zones
    }
    for (zone in local) {
      current_id <- row$ForecastID
      current_zone <- zone
      first_date <- forecast_dates[1L]
      d <- forecast_records[
        ForecastID == current_id & Zone == current_zone & Date == first_date
      ]
      stopifnot(nrow(d) == 1L)
      simulated_spread <- P[, zone] - P[, reference_zone]
      recalculated <- distribution_summary(simulated_spread, d$RealizedSpread)
      reference <- c(d$SimulatedMean, d$SimulatedVariance, d$CRPS, d$Q95, d$ES95Upper)
      reproduced <- unname(
        recalculated[
          c("SimulatedMean", "SimulatedVariance", "CRPS", "Q95", "ES95Upper")
        ]
      )
      assert_equal(reference, reproduced, "Simulation reproducibility")
      reproducibility_audit[[length(reproducibility_audit) + 1L]] <- data.frame(
        ForecastID = row$ForecastID,
        Pair = paste0(zone, "-DE"),
        PH = row$PH,
        Date = forecast_dates[1L],
        MaximumError = max_error(reference, reproduced),
        Valid = TRUE
      )
    }
    cat(sprintf("[%03d/144] Primary reproducibility audit PASSED\n", i))
  }

  reproducibility_audit <- combine_rows(reproducibility_audit)
  stopifnot(nrow(reproducibility_audit) == 240L, all(reproducibility_audit$Valid))
  write_table(reproducibility_audit, "23_PrimarySimulationReproducibility")


################################################################################
# 34. FIGURES
################################################################################

################################################################################
# 34.1 Figure Settings
################################################################################

  theme_thesis <- theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_blank(),
      legend.position = "bottom"
    )

  save_figure <- function(plot, nm, width = 12, height = 8) {
    ggsave(file.path(fig, nm), plot = plot, width = width, height = height, dpi = 300)
  }

################################################################################
# 34.2 Benchmark CRPS
################################################################################

  p1 <- ggplot(
    extended_benchmark_evaluation,
    aes(x = reorder(Benchmark, CRPS), y = CRPS)
  ) +
    geom_col(fill = "#4477AA", width = 0.65) +
    coord_flip() +
    labs(x = NULL, y = "Mean CRPS (EUR/MWh)") +
    theme_thesis

  save_figure(p1, "01_PreliminaryBenchmarkCRPS.png", 12, 7)

################################################################################
# 34.3 Primary Spread Prediction Intervals
################################################################################

  p2 <- ggplot(primary_bivariate[PH == 12L], aes(x = Date)) +
    geom_ribbon(aes(ymin = Q025, ymax = Q975), fill = "#4477AA", alpha = 0.20) +
    geom_line(aes(y = PredictiveMean), color = "#4477AA", linewidth = 0.5) +
    geom_line(aes(y = RealizedSpread), color = "grey30", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ Pair, scales = "free_y", ncol = 2) +
    labs(x = NULL, y = "Electricity price spread (EUR/MWh)") +
    theme_thesis

  save_figure(p2, "02_PrimaryBivariateSpreadIntervalsPH12.png", 13, 9)

################################################################################
# 34.4 Spread PIT Histograms
################################################################################

  p3 <- ggplot(
    primary_indirect[BacktestEligible == 1],
    aes(x = PredictivePIT, y = after_stat(density))
  ) +
    geom_histogram(bins = 20, boundary = 0, fill = "#4477AA", color = "white") +
    geom_hline(yintercept = 1, linetype = "dashed") +
    facet_wrap(~ Dimension) +
    labs(x = "Monte Carlo predictive PIT", y = "Density") +
    theme_thesis

  save_figure(p3, "03_PrimaryIndirectPITHistograms.png", 12, 6)

################################################################################
# 34.5 Primary Hedge Ratios
################################################################################

  p4 <- ggplot(
    primary_indirect[BacktestEligible == 1],
    aes(x = Pair, y = HedgeRatio, fill = factor(Dimension))
  ) +
    geom_boxplot(outlier.alpha = 0.10) +
    labs(x = NULL, y = "Moment-adjusted hedge ratio", fill = "Copula dimension") +
    theme_thesis

  save_figure(p4, "04_PrimaryHedgeRatioDistributions.png", 12, 7)

################################################################################
# 34.6 Monte Carlo Variance Ratios
################################################################################

  p5 <- ggplot(
    primary_indirect[BacktestEligible == 1],
    aes(x = VarianceRatioA, fill = factor(Dimension))
  ) +
    geom_histogram(bins = 60, position = "identity", alpha = 0.5) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    coord_cartesian(xlim = c(0, 3)) +
    labs(
      x = "Simulated / analytical marginal variance",
      y = "Observations",
      fill = "Copula dimension"
    ) +
    theme_thesis

  save_figure(p5, "05_MonteCarloVarianceRatios.png", 12, 7)

################################################################################
# 34.7 Benchmark Accuracy by Market
################################################################################

  p6 <- ggplot(market_evaluation, aes(x = Benchmark, y = CRPS, fill = Benchmark)) +
    geom_col(show.legend = FALSE) +
    coord_flip() +
    facet_wrap(~ Pair, scales = "free_x", ncol = 2) +
    labs(x = NULL, y = "Mean CRPS (EUR/MWh)") +
    theme_thesis

  save_figure(p6, "06_MarketSpecificBenchmarkPerformance.png", 14, 10)


################################################################################
# 35. SOURCE AND SIMULATION FILE CHECKS
################################################################################

  source_hashes_after <- setNames(md5(source_paths), names(source_paths))

  stopifnot(
    identical(source_hashes, source_hashes_after),
    identical(manifest_hash, md5(manifest_path)),
    nrow(simulation_results) == 2880L,
    all(simulation_results$Valid),
    nrow(failed_models) == 0L,
    nrow(route_results) == 4800L,
    nrow(forecast_records) == expected_total_records,
    nrow(primary_bivariate) == 37200L,
    nrow(primary_multivariate) == 37200L,
    nrow(benchmark_records) == 223200L,
    nrow(extended_benchmarks) == 297600L,
    all(forecast_records$Valid),
    all(forecast_records$CRPS >= 0),
    all(is.finite(forecast_records$CRPS)),
    all(is.finite(forecast_records$PredictiveMean)),
    all(is.finite(forecast_records$PredictiveVariance)),
    all(forecast_records$PredictiveVariance >= 0),
    all(reproducibility_audit$Valid),
    all(unit_audit$Valid),
    all(marginal_unit_audit$Valid),
    all(archimedean_audit$Valid),
    all(distribution_unit_audit$Valid)
  )

  candidate_checksums <- data.frame(
    ForecastID = model_grid$ForecastID,
    Checkpoint = unname(simulation_paths[model_grid$ForecastID]),
    MD5 = md5(simulation_paths[model_grid$ForecastID])
  )
  write_table(candidate_checksums, "24_SimulationCandidateChecksums")

  announce("Final simulation integrity validation: PASSED")


################################################################################
# 36. PREDICTIVE DISTRIBUTION TABLES
################################################################################

  data.table::fwrite(
    primary_bivariate,
    file.path(tab, "25_PrimaryBivariatePredictiveDistributions.csv")
  )
  data.table::fwrite(
    primary_multivariate,
    file.path(tab, "26_PrimaryMultivariatePredictiveDistributions.csv")
  )
  data.table::fwrite(
    benchmark_records,
    file.path(tab, "27_PrimaryDirectIndirectBenchmarks.csv")
  )
  data.table::fwrite(
    extended_benchmarks,
    file.path(tab, "27b_ExtendedDirectIndirectBenchmarks.csv")
  )


################################################################################
# 37. PREDICTIVE SIMULATION CHECKPOINT
################################################################################

################################################################################
# 37.1 Forecasts, Simulation Inputs and Diagnostics
################################################################################

  # Save the inputs needed to reproduce the scenarios for any model and date.
  simulation_reproduction <- list(
    Seed = settings$Seed,
    Simulations = settings$Simulations,
    RNGKind = "L'Ecuyer-CMRG",
    ForecastDates = forecast_dates,
    Zones = zones,
    ReferenceZone = reference_zone,
    MarginalStore = marginal_store,
    BivariateStore = bivariate_store,
    MultivariateStore = multivariate_store,
    Functions = manifest$Functions,
    Settings = settings,
    CommonRandomNumbers = TRUE,
    FullSimulationMatricesStored = FALSE
  )

  checkpoint <- list(
    WeeklySchedule = weekly_schedule,
    WeeklyInputAudit = weekly_input_audit,
    GASStatesResetAtWeeklyRefit = FALSE,
    ModelGrid = model_grid,
    RouteMap = route_map,
    SimulationResults = simulation_results,
    ForecastResults = simulation_results,
    RouteResults = route_results,
    Forecasts = forecast_records,
    PrimaryBivariateForecasts = primary_bivariate,
    PrimaryMultivariateForecasts = primary_multivariate,
    PrimaryIndirectForecasts = primary_indirect,
    PrimaryDirectForecasts = direct_benchmarks,
    PrimaryBenchmarks = benchmark_records,
    AdaptiveBivariateForecasts = adaptive_bivariate,
    AdaptiveMultivariateForecasts = adaptive_multivariate,
    AdaptiveIndirectForecasts = adaptive_indirect,
    ExtendedBenchmarks = extended_benchmarks,
    MultivariateCovariances = multivariate_covariances,
    SimulationReproduction = simulation_reproduction,
    SourceValidation = source_validation,
    MarginalInputAudit = marginal_audit,
    DependenceInputAudit = dependence_audit,
    SimulationUnitAudit = unit_audit,
    MarginalUnitAudit = marginal_unit_audit,
    ArchimedeanUnitAudit = archimedean_audit,
    DistributionUnitAudit = distribution_unit_audit,
    ReproducibilityAudit = reproducibility_audit,
    VarianceDiagnostics = variance_diagnostics,
    PrimaryVarianceDiagnostics = primary_variance_diagnostics,
    BenchmarkValidation = benchmark_audit,
    ExtendedBenchmarkValidation = extended_benchmark_audit,
    BenchmarkEvaluation = benchmark_evaluation,
    ExtendedBenchmarkEvaluation = extended_benchmark_evaluation,
    MarketEvaluation = market_evaluation,
    HourlyEvaluation = hourly_evaluation,
    MeanEquivalence = mean_equivalence,
    TailEvaluation = tail_evaluation,
    TailSummary = tail_summary,
    HedgeDiagnostics = hedge_diagnostics,
    PITRandomizers = pit_randomizers,
    CandidateChecksums = candidate_checksums,
    Settings = settings,
    SourceMD5 = source_hashes,
    MarginalForecastingCheckpointMD5 = source_hashes[["MarginalForecasting"]],
    DependenceForecastingCheckpointMD5 = source_hashes[["DependenceForecasting"]],
    DirectSpreadForecastingCheckpointMD5 = source_hashes[["DirectSpreadForecasting"]],
    ManifestMD5 = manifest_hash,
    ManifestPath = manifest_path,
    EstimationDates = estimation_dates,
    ForecastDates = forecast_dates,
    Zones = zones,
    ReferenceZone = reference_zone,
    NumericallyRecoveredForecastIDs = recovered_ids,
    PredictiveSimulationCompleted = TRUE,
    SimulationCompleted = TRUE,
    NumericalValidationCompleted = TRUE,
    ReproducibilityValidationCompleted = TRUE,
    MatchedBenchmarkValidationCompleted = TRUE,
    RiskForecastInputsCompleted = TRUE,
    HedgeInputsCompleted = TRUE,
    OriginalMarginalSpecificationsRetained = TRUE,
    OriginalCopulaSpecificationsRetained = TRUE,
    PreUpdateDependenceParametersUsed = TRUE,
    CommonRandomNumbersUsed = TRUE,
    CoherentMultivariateScenarios = TRUE,
    JointAcrossHourScenarios = FALSE,
    FullSimulationMatricesStored = FALSE,
    AdditionalEstimations = 0L,
    SourceCheckpointsChanged = FALSE,
    OutOfSampleUsed = TRUE
  )

  stopifnot(!file.exists(checkpoint_path), !file.exists(completion))

  record_progress("Saving the simulation checkpoint for independent validation.")
  pending_checkpoint <- tempfile(
    pattern = "Weekly365_",
    tmpdir = cpdir,
    fileext = ".pending"
  )
  save_new(checkpoint, pending_checkpoint)
  checkpoint_hash <- md5(pending_checkpoint)
  total_forecast_records <- nrow(forecast_records)
  primary_bivariate_records <- nrow(primary_bivariate)
  primary_multivariate_records <- nrow(primary_multivariate)
  total_benchmark_records <- nrow(benchmark_records)
  total_extended_records <- nrow(extended_benchmarks)
  total_covariance_paths <- length(multivariate_covariances)

  rm(
    checkpoint,
    forecast_records,
    primary_bivariate,
    primary_multivariate,
    primary_indirect,
    benchmark_records,
    extended_benchmarks,
    adaptive_bivariate,
    adaptive_multivariate,
    adaptive_indirect,
    adaptive_comparison_records,
    direct_comparison,
    indirect_comparison,
    multivariate_covariances,
    simulation_reproduction,
    marginal_store,
    bivariate_store,
    multivariate_store,
    simulation_inputs
  )

  invisible(gc())

################################################################################
# 37.2 Verification of the Saved Checkpoint
################################################################################

  checkpoint_check <- readRDS(pending_checkpoint)

  stopifnot(
    isTRUE(checkpoint_check$PredictiveSimulationCompleted),
    isTRUE(checkpoint_check$NumericalValidationCompleted),
    isTRUE(checkpoint_check$ReproducibilityValidationCompleted),
    isTRUE(checkpoint_check$RiskForecastInputsCompleted),
    isTRUE(checkpoint_check$HedgeInputsCompleted),
    identical(checkpoint_check$WeeklySchedule, weekly_schedule),
    identical(checkpoint_check$WeeklyInputAudit, weekly_input_audit),
    nrow(checkpoint_check$Forecasts) == expected_total_records,
    nrow(checkpoint_check$SimulationResults) == 2880L,
    nrow(checkpoint_check$RouteMap) == 4800L,
    nrow(checkpoint_check$PrimaryBenchmarks) == 223200L,
    nrow(checkpoint_check$ExtendedBenchmarks) == 297600L,
    nrow(checkpoint_check$PrimaryBivariateForecasts) == 37200L,
    nrow(checkpoint_check$PrimaryMultivariateForecasts) == 37200L,
    identical(checkpoint_check$SourceMD5, source_hashes)
  )

  rm(checkpoint_check)
  invisible(gc())

  announce("Independent final checkpoint validation: PASSED")


################################################################################
# 38. SIMULATION SUMMARY
################################################################################

################################################################################
# 38.1 Benchmark Scores and Run Statistics
################################################################################

  get_benchmark_metric <- function(benchmark, metric) {
    a <- extended_benchmark_evaluation[Benchmark == benchmark]
    stopifnot(nrow(a) == 1L)
    a[[metric]][1L]
  }

  computation_seconds <- as.numeric(
    difftime(Sys.time(), computation_started, units = "secs")
  )
  total_runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

  summary12 <- data.frame(
    Script = "12_PredictiveSimulation_Weekly365",
    Completed = TRUE,
    WindowDays = settings$WindowDays,
    RefitDays = settings$RefitDays,
    WeeklyBlocks = nrow(weekly_schedule),
    MarginalFallbackForecasts = marginal_window_audit$FallbackForecasts,
    DirectFallbackForecasts = direct_window_audit$FallbackForecasts,
    UniqueSimulationModels = nrow(model_grid),
    ValidSimulationModels = nrow(simulation_results),
    FailedSimulationModels = nrow(failed_models),
    RecoveredCandidateModels = sum(recovery_status),
    OriginalDependenceRoutes = nrow(route_map),
    UniqueBivariateModels = sum(model_grid$Dimension == 2L),
    UniqueMultivariateModels = sum(model_grid$Dimension == 6L),
    SimulationsPerDistribution = settings$Simulations,
    BivariateScenarioVectors =
      sum(model_grid$Dimension == 2L) * as.numeric(n_test) * settings$Simulations,
    MultivariateScenarioVectors =
      sum(model_grid$Dimension == 6L) * as.numeric(n_test) * settings$Simulations,
    TotalScenarioVectors =
      nrow(model_grid) * as.numeric(n_test) * settings$Simulations,
    TotalPredictiveSpreadRecords = total_forecast_records,
    PrimaryBivariateForecasts = primary_bivariate_records,
    PrimaryMultivariateForecasts = primary_multivariate_records,
    PrimaryBenchmarkRecords = total_benchmark_records,
    ExtendedBenchmarkRecords = total_extended_records,
    MultivariateCovariancePaths = total_covariance_paths,
    NumericallyRecoveredDependenceModelsRetained =
      sum(model_grid$NumericallyRecovered),
    MaximumRealizedSpreadDiscrepancy = spread_error,
    MaximumAnalyticalSpreadMeanDifference =
      max(mean_equivalence$MaximumMeanDifference),
    SimulationReproducibilityChecks = nrow(reproducibility_audit),
    SimulationReproducibilityFailures = sum(!reproducibility_audit$Valid),
    MaximumSimulationReproducibilityError = max(reproducibility_audit$MaximumError),
    SimulationUnitValidationFailures = sum(!unit_audit$Valid) +
      sum(!archimedean_audit$Valid) +
      sum(!marginal_unit_audit$Valid) +
      sum(!distribution_unit_audit$Valid),
    TotalUniformClips = sum(simulation_results$ClippedUniformsReported),
    IndirectBivariateRMSE = get_benchmark_metric("IndirectBivariateBICFixed", "RMSE"),
    IndirectMultivariateRMSE =
      get_benchmark_metric("IndirectMultivariateBICFixed", "RMSE"),
    IndirectAdaptiveBivariateRMSE =
      get_benchmark_metric("IndirectBivariateBICAdaptive", "RMSE"),
    IndirectAdaptiveMultivariateRMSE =
      get_benchmark_metric("IndirectMultivariateBICAdaptive", "RMSE"),
    DirectFixedRMSE = get_benchmark_metric("DirectBICFixed", "RMSE"),
    DirectAdaptiveRMSE = get_benchmark_metric("DirectBICAdaptive", "RMSE"),
    HistoricalEmpiricalRMSE = get_benchmark_metric("HistoricalEmpirical", "RMSE"),
    MixedConvergenceRMSE = get_benchmark_metric("MixedConvergence", "RMSE"),
    IndirectBivariateCRPS = get_benchmark_metric("IndirectBivariateBICFixed", "CRPS"),
    IndirectMultivariateCRPS =
      get_benchmark_metric("IndirectMultivariateBICFixed", "CRPS"),
    IndirectAdaptiveBivariateCRPS =
      get_benchmark_metric("IndirectBivariateBICAdaptive", "CRPS"),
    IndirectAdaptiveMultivariateCRPS =
      get_benchmark_metric("IndirectMultivariateBICAdaptive", "CRPS"),
    DirectFixedCRPS = get_benchmark_metric("DirectBICFixed", "CRPS"),
    DirectAdaptiveCRPS = get_benchmark_metric("DirectBICAdaptive", "CRPS"),
    HistoricalEmpiricalCRPS = get_benchmark_metric("HistoricalEmpirical", "CRPS"),
    MixedConvergenceCRPS = get_benchmark_metric("MixedConvergence", "CRPS"),
    AdditionalEstimations = 0L,
    FullSimulationMatricesStored = FALSE,
    SourceCheckpointsChanged = FALSE,
    CommonRandomNumbersUsed = TRUE,
    OutOfSampleUsed = TRUE,
    WaitingSeconds = waiting_seconds,
    ComputationRuntimeSeconds = computation_seconds,
    RuntimeSeconds = total_runtime,
    CheckpointSizeMB = file.info(pending_checkpoint)$size / 1024^2,
    CheckpointMD5 = checkpoint_hash
  )

  write_table(summary12, "28_FinalPredictiveSimulationSummary")
  write.csv(summary12, pending_log, row.names = FALSE)
  stopifnot(
    !file.exists(checkpoint_path),
    !file.exists(completion),
    verified_completion(pending_checkpoint, pending_log),
    file.rename(pending_checkpoint, checkpoint_path),
    file.rename(pending_log, completion)
  )
  completion_check <- read.csv(completion, stringsAsFactors = FALSE)
  stopifnot(
    isTRUE(completion_check$Completed),
    identical(as.character(completion_check$CheckpointMD5), md5(checkpoint_path))
  )


################################################################################
# 39. PRINTED RESULTS
################################################################################

  cat("\n============================================================\n")
  cat("FINAL PREDICTIVE SIMULATION SUMMARY\n")
  cat("============================================================\n")
  cat("Unique simulation models:", summary12$UniqueSimulationModels, "\n")
  cat("Valid simulation models:", summary12$ValidSimulationModels, "/ 2880\n")
  cat("Failed simulation models:", summary12$FailedSimulationModels, "\n")
  cat(
    "Original dependence selection routes:",
    summary12$OriginalDependenceRoutes,
    "/ 4800\n"
  )
  cat("Simulations per distribution:", summary12$SimulationsPerDistribution, "\n")
  cat(
    "Total scenario vectors:",
    format(summary12$TotalScenarioVectors, scientific = FALSE, big.mark = ","),
    "\n"
  )
  cat(
    "Total predictive spread records:",
    summary12$TotalPredictiveSpreadRecords,
    "\n"
  )
  cat("Primary bivariate forecasts:", summary12$PrimaryBivariateForecasts, "\n")
  cat("Primary multivariate forecasts:", summary12$PrimaryMultivariateForecasts, "\n")
  cat("\nNUMERICAL VALIDATION\n")
  cat(
    "Maximum realized spread discrepancy:",
    summary12$MaximumRealizedSpreadDiscrepancy,
    "\n"
  )
  cat(
    "Maximum analytical spread mean difference:",
    summary12$MaximumAnalyticalSpreadMeanDifference,
    "\n"
  )
  cat(
    "Simulation reproducibility failures:",
    summary12$SimulationReproducibilityFailures,
    "\n"
  )
  cat(
    "Maximum reproducibility error:",
    summary12$MaximumSimulationReproducibilityError,
    "\n"
  )
  cat("\nPRELIMINARY FORECAST BENCHMARKS\n")
  print(extended_benchmark_evaluation, digits = 7)
  cat("\nMARKET-SPECIFIC FORECAST PERFORMANCE\n")
  print(market_evaluation, digits = 6)
  cat("\nMONTE CARLO VARIANCE DIAGNOSTICS\n")
  print(variance_diagnostics, digits = 6)
  cat("\nPRIMARY HEDGE RATIO DIAGNOSTICS\n")
  print(hedge_diagnostics, digits = 6)
  cat("\nPRELIMINARY TAIL-RISK FORECAST EVALUATION\n")
  print(tail_summary, digits = 6)
  cat("\nFINAL VALIDATION\n")
  cat("Original source checkpoints unchanged: TRUE\n")
  cat("Original marginal models retained: TRUE\n")
  cat("Original dependence models retained: TRUE\n")
  cat("Common random numbers used: TRUE\n")
  cat("Pre-update dependence parameters used: TRUE\n")
  cat("Coherent six-market hourly scenarios: TRUE\n")
  cat("Full simulation matrices stored: FALSE\n")
  cat("Additional parameter estimations: 0\n")
  cat("Predictive simulation completed: TRUE\n")
  cat("Risk management inputs completed: TRUE\n")
  cat("Hedging inputs completed: TRUE\n")
  cat("\nWaiting time (minutes):", round(waiting_seconds / 60, 2), "\n")
  cat("Computational runtime (minutes):", round(computation_seconds / 60, 2), "\n")
  cat("Computational runtime (hours):", round(computation_seconds / 3600, 2), "\n")
  cat(
    "Total runtime including waiting (hours):",
    round(total_runtime / 3600, 2),
    "\n"
  )
  cat("Final checkpoint size (MB):", round(summary12$CheckpointSizeMB, 2), "\n")
  cat("\nFinal checkpoint:", checkpoint_path, "\n")
  cat("Completion record:", completion, "\n")
  cat("\n============================================================\n")
  cat("COMPLETE FINAL SUMMARY\n")
  cat("============================================================\n")
  print(summary12, digits = 8, row.names = FALSE)
  cat("\n============================================================\n")

  record_progress("Main simulation completed and verified. Starting Section 12.40.")
}


################################################################################
# 40. SUPPLEMENTARY ANALYSIS
################################################################################

################################################################################
# 40.1 Settings and Sample Period
################################################################################

# The log labels this analysis as Section 12.40. All comparisons use saved
# forecasts. Script 16 performs the formal statistical tests.
if (!supplement_complete) {
  record_progress("Running supplementary predictive simulation analysis.")

  script_started <- Sys.time()
  library(data.table)
  library(ggplot2)
  data.table::setDTthreads(2L)

  settings <- list(
    Version = "12_40_SupplementaryPredictiveSimulation_Weekly365_V1",
    Tolerance = 1e-8,
    ImprovementTolerance = 1e-10,
    PrimaryFramework = "BIC",
    PrimaryScheme = "Fixed",
    PrimaryRoute = "FinalBIC",
    WindowDays = 365L,
    RefitDays = 7L,
    TailLevels = c(0.01, 0.05, 0.10, 0.90, 0.95, 0.99),
    VarianceRatioLower = 0.50,
    VarianceRatioUpper = 2,
    HedgeDiscrepancyThreshold = 0.25
  )

  reference_zone <- "DE"
  local_zones <- c("DK1", "DK2", "BE", "NL", "FR")
  forecast_dates <- seq.Date(as.Date("2026-01-01"), as.Date("2026-11-06"), by = "day")
  n_test <- length(forecast_dates)
  stopifnot(n_test == 310L)

################################################################################
# 40.2 Supplementary Output Folders
################################################################################

  out <- "04_Results/12_PredictiveSimulation_Weekly365"
  supp_out <- file.path(out, "Supplementary")
  tab <- file.path(supp_out, "Tables")
  fig <- file.path(supp_out, "Figures")

  for (d in c(supp_out, tab, fig)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    stopifnot(dir.exists(d))
  }
  supplementary_log <-
    "07_Logs/12_PredictiveSimulation_Weekly365_Supplementary_Completed.csv"

################################################################################
# 40.3 File Handling and Scoring Functions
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

  safe_ratio <- function(a, b) {
    ifelse(is.finite(b) & abs(b) > 1e-12, a / b, NA_real_)
  }

  quantile_loss <- function(y, q, alpha) {
    (alpha - as.numeric(y < q)) * (y - q)
  }

  interval_score <- function(y, lower, upper, alpha) {
    stopifnot(all(upper >= lower))
    (upper - lower) +
      (2 / alpha) * pmax(lower - y, 0) +
      (2 / alpha) * pmax(y - upper, 0)
  }

  count_improvements <- function(x) {
    sum(x > settings$ImprovementTolerance, na.rm = TRUE)
  }

################################################################################
# 40.4 Source Checkpoints
################################################################################

  checkpoint_path <-
    "06_Checkpoints/12_PredictiveSimulation_Weekly365/PredictiveSimulationCheckpoint.rds"
  completion_path <- "07_Logs/12_PredictiveSimulation_Weekly365_Completed.csv"
  dependence_path <-
    "06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingCheckpoint.rds"
  direct_path <-
    "06_Checkpoints/11_DirectSpreadForecasting_Weekly365/DirectSpreadForecastingCheckpoint.rds"
  marginal_path <-
    "06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds"

  protected_paths <- c(
    PredictiveSimulation = checkpoint_path,
    DependenceForecasting = dependence_path,
    DirectSpreadForecasting = direct_path,
    MarginalForecasting = marginal_path,
    SimulationCompletion = completion_path
  )
  stopifnot(all(file.exists(protected_paths)))
  protected_hashes <- setNames(md5(protected_paths), names(protected_paths))
  completion_record <- read.csv(completion_path, stringsAsFactors = FALSE)
  stopifnot(
    nrow(completion_record) == 1L,
    isTRUE(completion_record$Completed),
    identical(
      as.character(completion_record$CheckpointMD5),
      protected_hashes[["PredictiveSimulation"]]
    )
  )

  announce("Finalized Script 12 checkpoint checksum verified.")
  simulation <- readRDS(checkpoint_path)

  stopifnot(
    isTRUE(simulation$PredictiveSimulationCompleted),
    isTRUE(simulation$Settings$WindowDays == settings$WindowDays),
    isTRUE(simulation$Settings$RefitDays == settings$RefitDays),
    nrow(simulation$WeeklySchedule) == 45L,
    nrow(simulation$WeeklyInputAudit) == 2L,
    all(simulation$WeeklyInputAudit$Valid),
    isTRUE(simulation$NumericalValidationCompleted),
    isTRUE(simulation$ReproducibilityValidationCompleted),
    isTRUE(simulation$RiskForecastInputsCompleted),
    isTRUE(simulation$HedgeInputsCompleted),
    isTRUE(simulation$SourceCheckpointsChanged == FALSE),
    nrow(simulation$ModelGrid) == 2880L,
    nrow(simulation$RouteMap) == 4800L,
    nrow(simulation$Forecasts) == 1249920L,
    nrow(simulation$ExtendedBenchmarks) == 297600L,
    nrow(simulation$SimulationResults) == 2880L,
    all(simulation$SimulationResults$Valid),
    identical(
      simulation$DependenceForecastingCheckpointMD5,
      protected_hashes[["DependenceForecasting"]]
    ),
    identical(
      simulation$DirectSpreadForecastingCheckpointMD5,
      protected_hashes[["DirectSpreadForecasting"]]
    ),
    identical(
      simulation$MarginalForecastingCheckpointMD5,
      protected_hashes[["MarginalForecasting"]]
    )
  )

  source_validation <- data.table(
    Source = names(protected_paths),
    Path = unname(protected_paths),
    MD5 = unname(protected_hashes),
    Valid = TRUE
  )
  write_table(source_validation, "01_SourceCheckpointValidation")

  announce("All source checkpoint validations: PASSED")

################################################################################
# 40.5 Forecast Records and Model Identifiers
################################################################################

  # Load only the forecast fields needed for the comparisons below.
  required_columns <- c(
    "ForecastID",
    "ModelID",
    "Framework",
    "Scheme",
    "Dimension",
    "Type",
    "FamilyCode",
    "Family",
    "PH",
    "Zone",
    "Pair",
    "PairID",
    "Date",
    "PrimarySelected",
    "NumericallyRecovered",
    "RealizedSpread",
    "PredictiveMean",
    "PredictiveVariance",
    "SimulatedMean",
    "SimulatedVariance",
    "CRPS",
    "ForecastError",
    "AbsoluteError",
    "SquaredError",
    "Q01",
    "Q025",
    "Q05",
    "Q10",
    "Median",
    "Q90",
    "Q95",
    "Q975",
    "Q99",
    "ES01Lower",
    "ES05Lower",
    "ES10Lower",
    "ES90Upper",
    "ES95Upper",
    "ES99Upper",
    "PITLower",
    "PITUpper",
    "PredictivePIT",
    "Covered95",
    "IntervalWidth95",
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
    "RealizedSpreadInnovation",
    "RealizedHedgedInnovation",
    "RealizedConstrainedInnovation",
    "ConditionalHedgedVariance",
    "ConditionalConstrainedVariance",
    "BacktestEligible",
    "DSTAdjusted",
    "AnyMarginalFallback",
    "Valid"
  )

  forecast_source <- as.data.table(simulation$Forecasts)
  missing_columns <- setdiff(required_columns, names(forecast_source))

  if (length(missing_columns)) {
    stop(
      "Missing required forecast fields: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  forecasts <- forecast_source[, ..required_columns]
  route_map <- as.data.table(simulation$RouteMap)
  model_grid <- as.data.table(simulation$ModelGrid)
  benchmarks <- as.data.table(simulation$ExtendedBenchmarks)
  recovered_ids <- as.character(simulation$NumericallyRecoveredForecastIDs)

  stopifnot(
    all(
      c(
        "ForecastID",
        "Framework",
        "Scheme",
        "Dimension",
        "Route",
        "Primary"
      ) %in% names(route_map)
    ),
    !anyDuplicated(recovered_ids),
    setequal(recovered_ids, model_grid$ForecastID[model_grid$NumericallyRecovered])
  )

  # Release the full checkpoint before constructing the matched samples.
  rm(simulation, forecast_source)
  invisible(gc())
  forecasts[, Date := as.Date(Date)]
  benchmarks[, Date := as.Date(Date)]
  forecasts[, PH := as.integer(sub("^PH", "", as.character(PH)))]
  benchmarks[, PH := as.integer(sub("^PH", "", as.character(PH)))]
  setkey(forecasts, ForecastID, PairID, Date)

  stopifnot(
    nrow(forecasts) == 1249920L,
    all(forecasts$Valid),
    !anyDuplicated(forecasts[, .(ForecastID, PairID, Date)]),
    all(is.finite(forecasts$CRPS)),
    all(forecasts$CRPS >= 0),
    all(is.finite(forecasts$PredictiveMean)),
    all(is.finite(forecasts$PredictiveVariance)),
    all(forecasts$PredictiveVariance >= 0)
  )

  announce("Required predictive simulation records recovered.")

################################################################################
# 40.6 Available Model Selection Rules
################################################################################

  route_availability <- route_map[,
    .(Routes = .N, UniqueForecastIDs = uniqueN(ForecastID)),
    by = .(Framework, Scheme, Dimension, Route)
  ]
  setorder(route_availability, Framework, Scheme, Dimension, Route)
  write_table(route_availability, "02_AvailableDependenceRoutes")
  print(route_availability, nrows = 100L)

  get_route <- function(framework, scheme, dimension, route) {
    ids <- route_map[
      Framework == framework &
        Scheme == scheme & Dimension == dimension & Route == route,
      unique(ForecastID)
    ]
    expected_models <- if (dimension == 2L) {
      120L
    } else {
      24L
    }
    if (length(ids) != expected_models) {
      stop(
        "Unexpected route count: ",
        framework,
        " | ",
        scheme,
        " | Dimension ",
        dimension,
        " | ",
        route,
        " | Found ",
        length(ids),
        " | Expected ",
        expected_models
      )
    }
    a <- forecasts[ForecastID %in% ids]
    stopifnot(
      nrow(a) == 37200L,
      uniqueN(a$PairID) == 120L,
      !anyDuplicated(a[, .(PairID, Date)])
    )
    a
  }

################################################################################
# 40.7 Primary Forecast Sample
################################################################################

  primary_ids <- route_map[Primary == TRUE, unique(ForecastID)]
  stopifnot(length(primary_ids) == 144L)
  primary_bivariate <- forecasts[ForecastID %in% primary_ids & Dimension == 2L]
  primary_multivariate <- forecasts[ForecastID %in% primary_ids & Dimension == 6L]
  stopifnot(
    nrow(primary_bivariate) == 37200L,
    nrow(primary_multivariate) == 37200L,
    uniqueN(primary_bivariate$ForecastID) == 120L,
    uniqueN(primary_multivariate$ForecastID) == 24L,
    all(primary_bivariate$Framework == "BIC"),
    all(primary_multivariate$Framework == "BIC"),
    all(primary_bivariate$Scheme == "Fixed"),
    all(primary_multivariate$Scheme == "Fixed")
  )
  gas_primary <- primary_bivariate[Type == "GAS"]
  static_primary <- primary_bivariate[Type == "Static"]
  primary_gas_pairs <- unique(gas_primary$PairID)
  stopifnot(
    length(primary_gas_pairs) == 39L,
    nrow(gas_primary) == 12090L,
    nrow(static_primary) == 25110L
  )
  primary_recovery <- primary_bivariate[NumericallyRecovered == TRUE]
  recovery_pairs <- sort(unique(primary_recovery$PairID))
  recovered_gas_pairs <- intersect(primary_gas_pairs, recovery_pairs)
  settings$RecoveryPairIDs <- recovery_pairs
  recovery_scope <- unique(
    forecasts[
      NumericallyRecovered == TRUE,
      .(ForecastID, PairID, Framework, Scheme, PrimarySelected, Type)
    ]
  )
  write_table(recovery_scope, "02a_ActualNumericalRecoveryScope")

  announce("Primary forecasting universe: PASSED")

################################################################################
# 40.8 Matched Forecast Scores
################################################################################

################################################################################
# 40.8.1 Forecast Losses
################################################################################

  # Gains equal baseline loss minus alternative loss on the same observations.
  add_scores <- function(x) {
    a <- copy(x)
    a[, QLoss01 := quantile_loss(RealizedSpread, Q01, 0.01)]
    a[, QLoss05 := quantile_loss(RealizedSpread, Q05, 0.05)]
    a[, QLoss10 := quantile_loss(RealizedSpread, Q10, 0.10)]
    a[, QLoss90 := quantile_loss(RealizedSpread, Q90, 0.90)]
    a[, QLoss95 := quantile_loss(RealizedSpread, Q95, 0.95)]
    a[, QLoss99 := quantile_loss(RealizedSpread, Q99, 0.99)]
    a[, IntervalScore95 := interval_score(RealizedSpread, Q025, Q975, 0.05)]
    a[, IntervalScore90 := interval_score(RealizedSpread, Q05, Q95, 0.10)]
    a[, IntervalScore98 := interval_score(RealizedSpread, Q01, Q99, 0.02)]
    a
  }

  comparison_metrics <- c(
    "CRPS",
    "QLoss01",
    "QLoss05",
    "QLoss10",
    "QLoss90",
    "QLoss95",
    "QLoss99",
    "IntervalScore90",
    "IntervalScore95",
    "IntervalScore98"
  )
  quantile_metrics <- c(
    "QLoss01",
    "QLoss05",
    "QLoss10",
    "QLoss90",
    "QLoss95",
    "QLoss99"
  )

################################################################################
# 40.8.2 Pairwise Comparisons
################################################################################

  compare_forecasts <- function(
      baseline,
      alternative,
      label,
      framework,
      scheme,
      require_equal_means = TRUE
  ) {
    a <- add_scores(baseline)
    b <- add_scores(alternative)
    keys <- c("PairID", "Date")
    keep <- c(
      keys,
      "Pair",
      "PH",
      "ForecastID",
      "FamilyCode",
      "Family",
      "Type",
      "RealizedSpread",
      "PredictiveMean",
      "BacktestEligible",
      comparison_metrics
    )
    stopifnot(!anyDuplicated(a[, ..keys]), !anyDuplicated(b[, ..keys]))
    matched <- merge(
      a[, ..keep],
      b[, ..keep],
      by = keys,
      suffixes = c("_Baseline", "_Alternative"),
      all = FALSE,
      sort = FALSE
    )
    stopifnot(
      nrow(matched) == nrow(a),
      nrow(matched) == nrow(b),
      all(matched$BacktestEligible_Baseline == matched$BacktestEligible_Alternative),
      max(
        abs(matched$RealizedSpread_Baseline - matched$RealizedSpread_Alternative)
      ) <= settings$Tolerance
    )
    mean_difference <- max(
      abs(matched$PredictiveMean_Baseline - matched$PredictiveMean_Alternative)
    )
    if (require_equal_means) {
      stopifnot(mean_difference <= settings$Tolerance)
    }
    matched[, Comparison := label]
    matched[, Framework := framework]
    matched[, Scheme := scheme]
    matched[, Pair := Pair_Baseline]
    matched[, PH := PH_Baseline]
    matched[, BacktestEligible := BacktestEligible_Baseline]
    for (metric in comparison_metrics) {
      baseline_column <- paste0(metric, "_Baseline")
      alternative_column <- paste0(metric, "_Alternative")
      improvement_column <- paste0(metric, "Improvement")
      matched[,
        (improvement_column) :=
          get(baseline_column) - get(alternative_column)
      ]
    }
    attr(matched, "MaximumMeanDifference") <- mean_difference
    matched
  }

################################################################################
# 40.8.3 Summary of Matched Gains
################################################################################

  summarize_comparison <- function(x) {
    a <- x[BacktestEligible == 1]
    model_results <- rbindlist(
      lapply(
        comparison_metrics,
        function(metric) {
          baseline_column <- paste0(metric, "_Baseline")
          alternative_column <- paste0(metric, "_Alternative")
          improvement_column <- paste0(metric, "Improvement")
          a[,
            .(
              Metric = metric,
              Observations = .N,
              BaselineLoss = mean(get(baseline_column)),
              AlternativeLoss = mean(get(alternative_column)),
              MeanImprovement = mean(get(improvement_column))
            ),
            by = .(Comparison, Framework, Scheme, PairID, Pair, PH)
          ]
        }
      )
    )
    model_results[,
      RelativeImprovement :=
        100 * safe_ratio(MeanImprovement, BaselineLoss)
    ]
    summary <- model_results[,
      .(
        ComparedModels = .N,
        Observations = sum(Observations),
        BaselineLoss = weighted.mean(BaselineLoss, Observations),
        AlternativeLoss = weighted.mean(AlternativeLoss, Observations),
        MeanImprovement = weighted.mean(MeanImprovement, Observations),
        MedianModelImprovement = median(MeanImprovement),
        ImprovedModels = count_improvements(MeanImprovement),
        DeterioratedModels = sum(MeanImprovement < -settings$ImprovementTolerance),
        TiedModels = sum(abs(MeanImprovement) <= settings$ImprovementTolerance)
      ),
      by = .(Comparison, Framework, Scheme, Metric)
    ]
    summary[, RelativeImprovement := 100 * safe_ratio(MeanImprovement, BaselineLoss)]
    market_summary <- model_results[,
      .(
        ComparedModels = .N,
        Observations = sum(Observations),
        BaselineLoss = weighted.mean(BaselineLoss, Observations),
        AlternativeLoss = weighted.mean(AlternativeLoss, Observations),
        MeanImprovement = weighted.mean(MeanImprovement, Observations),
        ImprovedModels = count_improvements(MeanImprovement)
      ),
      by = .(Comparison, Framework, Scheme, Pair, Metric)
    ]
    market_summary[,
      RelativeImprovement :=
        100 * safe_ratio(MeanImprovement, BaselineLoss)
    ]
    list(
      ModelResults = model_results,
      Summary = summary,
      MarketSummary = market_summary
    )
  }

################################################################################
# 40.9 Selected GAS and Static Copulas
################################################################################

################################################################################
# 40.9.1 GAS and Static BIC Forecasts
################################################################################

  # A change from static BIC to GAS can also change the family or rotation.
  static_bic_fixed <- get_route(
    framework = "BIC",
    scheme = "Fixed",
    dimension = 2L,
    route = "StaticBIC"
  )
  matched_static <- static_bic_fixed[PairID %in% primary_gas_pairs]
  stopifnot(nrow(matched_static) == 12090L, all(matched_static$Type == "Static"))
  primary_gas_comparison <- compare_forecasts(
    baseline = matched_static,
    alternative = gas_primary,
    label = "PrimaryGAS_vs_StaticBIC",
    framework = "BIC",
    scheme = "Fixed"
  )
  primary_gas_results <- summarize_comparison(primary_gas_comparison)
  stopifnot(all(primary_gas_results$Summary$ComparedModels == 39L))
  write_table(
    primary_gas_results$ModelResults,
    "03_PrimaryGAS_StaticComparisonByModel"
  )
  write_table(primary_gas_results$Summary, "04_PrimaryGAS_StaticComparisonSummary")
  write_table(
    primary_gas_results$MarketSummary,
    "05_PrimaryGAS_StaticComparisonByMarket"
  )
  cat("\nPRIMARY GAS VERSUS SELECTED STATIC COPULAS\n")
  print(primary_gas_results$Summary, digits = 7)

################################################################################
# 40.9.2 Selected Copula Families
################################################################################

  gas_family_comparison <- unique(
    primary_gas_comparison[,
      .(
        PairID,
        Pair,
        PH,
        StaticForecastID = ForecastID_Baseline,
        GASForecastID = ForecastID_Alternative,
        StaticFamily = Family_Baseline,
        GASFamily = Family_Alternative,
        SameFamily = FamilyCode_Baseline == FamilyCode_Alternative
      )
    ]
  )

  stopifnot(nrow(gas_family_comparison) == 39L)
  write_table(gas_family_comparison, "06_PrimaryGAS_StaticFamilyMatching")
  cat("\nPrimary GAS models:", nrow(gas_family_comparison), "\n")
  cat(
    "StaticBIC comparator has same copula family:",
    sum(gas_family_comparison$SameFamily),
    "\n"
  )

################################################################################
# 40.10 Matching GAS and Static Copulas by Family and Rotation
################################################################################

  available_same_family <- list()
  same_family_audit <- list()

  # Use only static forecasts with the same family code, including rotation.
  primary_gas_models <- unique(
    gas_primary[, .(PairID, FamilyCode, Family, ForecastID)]
  )

  for (i in seq_len(nrow(primary_gas_models))) {
    g <- primary_gas_models[i]
    current_pair <- g$PairID
    current_family <- g$FamilyCode
    current_id <- g$ForecastID
    candidates <- forecasts[
      Framework == "BIC" &
        Scheme == "Fixed" &
        Dimension == 2L &
        Type == "Static" & PairID == current_pair & FamilyCode == current_family,
      unique(ForecastID)
    ]

    # Prefer the selected static model when its family code matches.
    selected_static_id <- gas_family_comparison[
      PairID == current_pair & SameFamily == TRUE,
      StaticForecastID
    ]
    chosen <- NA_character_
    status <- "Unavailable"
    if (length(selected_static_id) == 1L && selected_static_id %in% candidates) {
      chosen <- selected_static_id
      status <- "SameFamily_StaticBIC"
    } else if (length(candidates) == 1L) {
      chosen <- candidates[1L]
      status <- "UniqueSameFamilyStatic"
    } else if (length(candidates) > 1L) {
      status <- "AmbiguousStaticComparators"
    }
    same_family_audit[[i]] <- data.table(
      PairID = current_pair,
      GASForecastID = current_id,
      FamilyCode = current_family,
      Family = g$Family,
      AvailableStaticCandidates = length(candidates),
      SelectedStaticForecastID = chosen,
      Status = status
    )
    if (!is.na(chosen)) {
      available_same_family[[current_pair]] <-
        compare_forecasts(
          baseline = forecasts[ForecastID == chosen],
          alternative = forecasts[ForecastID == current_id],
          label = "PrimaryGAS_vs_SameFamilyStatic",
          framework = "BIC",
          scheme = "Fixed"
        )
    }
  }

  same_family_audit <- rbindlist(same_family_audit)
  write_table(same_family_audit, "07_SameFamilyStaticComparatorAvailability")
  same_family_count <- length(available_same_family)
  same_family_results <- NULL

  if (same_family_count > 0L) {
    same_family_daily <- rbindlist(available_same_family)
    same_family_results <- summarize_comparison(same_family_daily)
    write_table(same_family_results$ModelResults, "08_SameFamilyGASComparisonByModel")
    write_table(same_family_results$Summary, "09_SameFamilyGASComparisonSummary")
    write_table(
      same_family_results$MarketSummary,
      "10_SameFamilyGASComparisonByMarket"
    )
    cat("\nSAME-FAMILY GAS VERSUS STATIC COPULAS\n")
    print(same_family_results$Summary, digits = 7)
  }

  cat("\nSame-family static comparators available:", same_family_count, "/ 39\n")
  rm(available_same_family)
  invisible(gc())

################################################################################
# 40.11 Comparisons Across Dependence Models
################################################################################

  dependence_comparison_models <- list()
  dependence_comparison_summaries <- list()
  dependence_comparison_markets <- list()
  dependence_comparison_daily <- list()
  comparison_counter <- 0L

  # A positive gain favours the bivariate model over the six-market model.
  store_comparison <- function(baseline, alternative, label, framework, scheme) {
    comparison <- compare_forecasts(baseline, alternative, label, framework, scheme)
    result <- summarize_comparison(comparison)
    improvement_columns <- paste0(comparison_metrics, "Improvement")
    keep <- c(
      "Comparison",
      "Framework",
      "Scheme",
      "PairID",
      "Pair",
      "PH",
      "Date",
      "BacktestEligible",
      improvement_columns
    )
    daily <- comparison[, ..keep]
    list(
      ModelResults = result$ModelResults,
      Summary = result$Summary,
      MarketSummary = result$MarketSummary,
      Daily = daily
    )
  }

################################################################################
# 40.11.1 Comparisons by Marginal Criterion and Estimation Scheme
################################################################################

  for (framework in c("BIC", "AIC")) {
    for (scheme in c("Fixed", "Adaptive")) {
      biv_final <- get_route(framework, scheme, 2L, "FinalBIC")
      biv_static <- get_route(framework, scheme, 2L, "StaticBIC")
      biv_independence <- get_route(framework, scheme, 2L, "Independence")
      biv_gaussian <- get_route(framework, scheme, 2L, "Gaussian")
      biv_student <- get_route(framework, scheme, 2L, "StudentT")
      mv_final <- get_route(framework, scheme, 6L, "FinalBIC")
      mv_independence <- get_route(framework, scheme, 6L, "Independence")
      mv_gaussian <- get_route(framework, scheme, 6L, "Gaussian")
      mv_student <- get_route(framework, scheme, 6L, "StudentT")
      stopifnot(
        all(biv_static$Type == "Static"),
        all(biv_independence$FamilyCode == 0L),
        all(mv_independence$FamilyCode == 0L),
        all(biv_gaussian$FamilyCode == 1L),
        all(mv_gaussian$FamilyCode == 1L),
        all(biv_student$FamilyCode == 2L),
        all(mv_student$FamilyCode == 2L),
        all(biv_gaussian$Type == "Static"),
        all(biv_student$Type == "Static")
      )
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
        comparison_counter <- comparison_counter + 1L
        result <- store_comparison(
          baseline = spec$Baseline,
          alternative = spec$Alternative,
          label = spec$Label,
          framework = framework,
          scheme = scheme
        )
        dependence_comparison_models[[comparison_counter]] <- result$ModelResults
        dependence_comparison_summaries[[comparison_counter]] <- result$Summary
        dependence_comparison_markets[[comparison_counter]] <- result$MarketSummary
        dependence_comparison_daily[[comparison_counter]] <- result$Daily
        cat(
          sprintf(
            "[%02d/32] %s | %s | %s | Completed\n",
            comparison_counter,
            framework,
            scheme,
            spec$Label
          )
        )
        flush.console()
        rm(result)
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

  dependence_model_comparison <- rbindlist(dependence_comparison_models)
  dependence_comparison_summary <- rbindlist(dependence_comparison_summaries)
  dependence_market_comparison <- rbindlist(dependence_comparison_markets)
  daily_dependence_comparison <- rbindlist(dependence_comparison_daily)
  rm(
    dependence_comparison_models,
    dependence_comparison_summaries,
    dependence_comparison_markets,
    dependence_comparison_daily
  )
  invisible(gc())

  stopifnot(
    comparison_counter == 32L,
    nrow(dependence_comparison_summary) == 32L * length(comparison_metrics),
    nrow(dependence_model_comparison) == 32L * 120L * length(comparison_metrics),
    nrow(daily_dependence_comparison) == 32L * 37200L,
    all(dependence_comparison_summary$ComparedModels == 120L)
  )
  write_table(dependence_model_comparison, "11_CompleteDependenceComparisonByModel")
  write_table(dependence_comparison_summary, "12_CompleteDependenceComparisonSummary")
  write_table(dependence_market_comparison, "13_CompleteDependenceComparisonByMarket")

  announce("Complete matched dependence comparison: PASSED")

################################################################################
# 40.11.2 Primary Dependence Results
################################################################################

  primary_dependence_summary <-
    dependence_comparison_summary[Framework == "BIC" & Scheme == "Fixed"]
  primary_dependence_key_scores <-
    primary_dependence_summary[
      Metric %in% c(
        "CRPS",
        "QLoss01",
        "QLoss05",
        "QLoss95",
        "QLoss99",
        "IntervalScore95"
      )
    ]
  write_table(primary_dependence_summary, "14_PrimaryDependenceComparisonSummary")
  write_table(primary_dependence_key_scores, "15_PrimaryDependenceKeyScores")
  cat("\nPRIMARY DEPENDENCE COMPARISONS\n")

  print(
    primary_dependence_key_scores[,
      .(
        Comparison,
        Metric,
        BaselineLoss,
        AlternativeLoss,
        RelativeImprovement,
        ImprovedModels
      )
    ],
    digits = 6,
    nrows = 100L
  )

################################################################################
# 40.12 Daily and Cumulative Score Differences
################################################################################

  # Group differences by delivery date to keep markets and hours together.
  improvement_columns <- paste0(comparison_metrics, "Improvement")

  daily_aggregate <- daily_dependence_comparison[
    BacktestEligible == 1,
    c(list(EligibleObservations = .N), lapply(.SD, sum)),
    by = .(Comparison, Framework, Scheme, Date),
    .SDcols = improvement_columns
  ]

  setorder(daily_aggregate, Comparison, Framework, Scheme, Date)

  for (metric in improvement_columns) {
    cumulative_column <- paste0("Cumulative", metric)
    daily_aggregate[,
      (cumulative_column) :=
        cumsum(get(metric)),
      by = .(Comparison, Framework, Scheme)
    ]
  }

  stopifnot(nrow(daily_aggregate) == 32L * n_test)
  write_table(daily_aggregate, "16_CumulativeDependenceScoreImprovements")
  saveRDS(
    daily_dependence_comparison,
    file.path(supp_out, "MatchedDailyDependenceLossDifferences.rds")
  )
  rm(daily_dependence_comparison)
  invisible(gc())

################################################################################
# 40.13 Direct and Indirect Benchmark Scores
################################################################################

  benchmarks_scored <- add_scores(benchmarks)
  stopifnot(
    nrow(benchmarks_scored) == 297600L,
    uniqueN(benchmarks_scored$Benchmark) == 8L,
    !anyDuplicated(benchmarks_scored[, .(Benchmark, PairID, Date)])
  )
  eligible_benchmarks <- benchmarks_scored[BacktestEligible == 1]
  stopifnot(nrow(eligible_benchmarks) == 8L * 37190L)

  benchmark_score_summary <- eligible_benchmarks[,
    .(
      Observations = .N,
      MAE = mean(AbsoluteError),
      RMSE = sqrt(mean(SquaredError)),
      CRPS = mean(CRPS),
      QLoss01 = mean(QLoss01),
      QLoss05 = mean(QLoss05),
      QLoss10 = mean(QLoss10),
      QLoss90 = mean(QLoss90),
      QLoss95 = mean(QLoss95),
      QLoss99 = mean(QLoss99),
      IntervalScore90 = mean(IntervalScore90),
      IntervalScore95 = mean(IntervalScore95),
      IntervalScore98 = mean(IntervalScore98),
      Coverage95 = mean(Covered95),
      MeanIntervalWidth95 = mean(IntervalWidth95)
    ),
    by = Benchmark
  ]

  setorder(benchmark_score_summary, CRPS)
  write_table(benchmark_score_summary, "17_CompleteBenchmarkScoreSummary")

################################################################################
# 40.14 Rankings by Forecast Quantile
################################################################################

  quantile_specification <- data.table(
    Alpha = settings$TailLevels,
    Metric = quantile_metrics,
    QuantileColumn = c("Q01", "Q05", "Q10", "Q90", "Q95", "Q99")
  )

  quantile_rankings <- melt(
    benchmark_score_summary,
    id.vars = "Benchmark",
    measure.vars = quantile_metrics,
    variable.name = "Metric",
    value.name = "QuantileLoss",
    variable.factor = FALSE
  )

  quantile_rankings <- merge(
    quantile_rankings,
    quantile_specification[, .(Alpha, Metric)],
    by = "Metric",
    all.x = TRUE
  )

  quantile_rankings[, Rank := frank(QuantileLoss, ties.method = "min"), by = Alpha]
  setorder(quantile_rankings, Alpha, Rank)
  stopifnot(nrow(quantile_rankings) == 48L)
  write_table(quantile_rankings, "18_QuantileSpecificBenchmarkRankings")
  best_quantile_models <- quantile_rankings[Rank == 1L]
  write_table(best_quantile_models, "19_BestModelByPredictiveQuantile")
  cat("\nBEST DESCRIPTIVE MODEL AT EACH QUANTILE\n")
  print(best_quantile_models, digits = 7)

################################################################################
# 40.15 Tail Risk by Market
################################################################################

  market_tail_results <- list()

  for (i in seq_len(nrow(quantile_specification))) {
    alpha <- quantile_specification$Alpha[i]
    metric <- quantile_specification$Metric[i]
    q_column <- quantile_specification$QuantileColumn[i]
    a <- eligible_benchmarks[,
      .(
        Benchmark,
        PairID,
        Pair,
        PH,
        Date,
        RealizedSpread,
        VaR = get(q_column),
        QuantileLoss = get(metric)
      )
    ]
    a[,
      StrictViolation := if (alpha < 0.5) {
        RealizedSpread < VaR
      } else {
        RealizedSpread > VaR
      }
    ]
    a[,
      WeakViolation := if (alpha < 0.5) {
        RealizedSpread <= VaR
      } else {
        RealizedSpread >= VaR
      }
    ]
    market_tail_results[[i]] <- a[,
      .(
        Alpha = alpha,
        Observations = .N,
        MeanQuantileLoss = mean(QuantileLoss),
        StrictViolationFrequency = mean(StrictViolation),
        WeakViolationFrequency = mean(WeakViolation),
        VaRTieFrequency = mean(RealizedSpread == VaR),
        MeanVaR = mean(VaR)
      ),
      by = .(Benchmark, Pair)
    ]
  }

  market_tail_summary <- rbindlist(market_tail_results)
  market_tail_summary[, NominalViolationFrequency := pmin(Alpha, 1 - Alpha)]

  market_tail_summary[,
    QuantileLossRank :=
      frank(MeanQuantileLoss, ties.method = "min"),
    by = .(Pair, Alpha)
  ]
  setorder(market_tail_summary, Pair, Alpha, QuantileLossRank)
  stopifnot(
    nrow(market_tail_summary) == 8L * 5L * 6L,
    all(
      market_tail_summary$StrictViolationFrequency <=
        market_tail_summary$WeakViolationFrequency
    )
  )
  write_table(market_tail_summary, "20_MarketSpecificTailRiskEvaluation")
  write_table(
    market_tail_summary[QuantileLossRank == 1L],
    "21_BestTailRiskModelByMarket"
  )
  rm(a, market_tail_results)
  invisible(gc())

################################################################################
# 40.15.1 Matched Direct and Indirect Tail Losses
################################################################################

  # Compare direct and indirect forecasts under the same estimation schedule.
  direct_indirect_specifications <- list(
    list(
      Baseline = "DirectBICFixed",
      Alternative = "IndirectBivariateBICFixed",
      Label = "BivariateFixed_vs_DirectFixed"
    ),
    list(
      Baseline = "DirectBICFixed",
      Alternative = "IndirectMultivariateBICFixed",
      Label = "MultivariateFixed_vs_DirectFixed"
    ),
    list(
      Baseline = "DirectBICAdaptive",
      Alternative = "IndirectBivariateBICAdaptive",
      Label = "BivariateAdaptive_vs_DirectAdaptive"
    ),
    list(
      Baseline = "DirectBICAdaptive",
      Alternative = "IndirectMultivariateBICAdaptive",
      Label = "MultivariateAdaptive_vs_DirectAdaptive"
    )
  )

  direct_indirect_tail_comparison <- list()

  for (i in seq_along(direct_indirect_specifications)) {
    spec <- direct_indirect_specifications[[i]]
    baseline_name <- spec$Baseline
    alternative_name <- spec$Alternative
    a <- market_tail_summary[Benchmark == baseline_name]
    b <- market_tail_summary[Benchmark == alternative_name]
    matched <- merge(
      a[, .(Pair, Alpha, Observations, MeanQuantileLoss)],
      b[, .(Pair, Alpha, Observations, MeanQuantileLoss)],
      by = c("Pair", "Alpha"),
      suffixes = c("_Direct", "_Indirect")
    )
    stopifnot(
      nrow(matched) == 30L,
      all(matched$Observations_Direct == matched$Observations_Indirect)
    )
    matched[, Comparison := spec$Label]
    matched[,
      AbsoluteImprovement :=
        MeanQuantileLoss_Direct - MeanQuantileLoss_Indirect
    ]
    matched[,
      RelativeImprovement :=
        100 * safe_ratio(AbsoluteImprovement, MeanQuantileLoss_Direct)
    ]
    direct_indirect_tail_comparison[[i]] <- matched
  }

  direct_indirect_tail_comparison <- rbindlist(direct_indirect_tail_comparison)
  write_table(
    direct_indirect_tail_comparison,
    "22_MatchedDirectIndirectTailLossComparison"
  )

################################################################################
# 40.16 Prediction Interval Coverage, Width and Scores
################################################################################

  # The interval score penalises both width and the size of misses.
  interval_specifications <- list(
    list(
      Coverage = 0.90,
      Alpha = 0.10,
      Lower = "Q05",
      Upper = "Q95",
      Score = "IntervalScore90"
    ),
    list(
      Coverage = 0.95,
      Alpha = 0.05,
      Lower = "Q025",
      Upper = "Q975",
      Score = "IntervalScore95"
    ),
    list(
      Coverage = 0.98,
      Alpha = 0.02,
      Lower = "Q01",
      Upper = "Q99",
      Score = "IntervalScore98"
    )
  )

  interval_results <- list()
  interval_market_results <- list()

  for (i in seq_along(interval_specifications)) {
    spec <- interval_specifications[[i]]
    lower_column <- spec$Lower
    upper_column <- spec$Upper
    score_column <- spec$Score
    nominal_coverage <- spec$Coverage
    alpha <- spec$Alpha
    a <- eligible_benchmarks[,
      .(
        Benchmark,
        Pair,
        PairID,
        PH,
        Date,
        RealizedSpread,
        Lower = get(lower_column),
        Upper = get(upper_column),
        Score = get(score_column)
      )
    ]
    a[, Width := Upper - Lower]
    a[, Covered := RealizedSpread >= Lower & RealizedSpread <= Upper]
    a[, LowerViolation := RealizedSpread < Lower]
    a[, UpperViolation := RealizedSpread > Upper]
    a[, LowerPenalty := (2 / alpha) * pmax(Lower - RealizedSpread, 0)]
    a[, UpperPenalty := (2 / alpha) * pmax(RealizedSpread - Upper, 0)]
    stopifnot(
      max(
        abs(a$Score - a$Width - a$LowerPenalty - a$UpperPenalty)
      ) <= settings$Tolerance
    )
    interval_results[[i]] <- a[,
      .(
        NominalCoverage = nominal_coverage,
        Observations = .N,
        ActualCoverage = mean(Covered),
        MeanWidth = mean(Width),
        LowerViolationFrequency = mean(LowerViolation),
        UpperViolationFrequency = mean(UpperViolation),
        MeanLowerPenalty = mean(LowerPenalty),
        MeanUpperPenalty = mean(UpperPenalty),
        MeanIntervalScore = mean(Score)
      ),
      by = Benchmark
    ]
    interval_market_results[[i]] <- a[,
      .(
        NominalCoverage = nominal_coverage,
        Observations = .N,
        ActualCoverage = mean(Covered),
        MeanWidth = mean(Width),
        MeanIntervalScore = mean(Score)
      ),
      by = .(Benchmark, Pair)
    ]
  }

  interval_summary <- rbindlist(interval_results)
  interval_market_summary <- rbindlist(interval_market_results)
  interval_summary[, CoverageBias := ActualCoverage - NominalCoverage]
  interval_summary[,
    Rank := frank(MeanIntervalScore, ties.method = "min"),
    by = NominalCoverage
  ]
  setorder(interval_summary, NominalCoverage, Rank)
  stopifnot(nrow(interval_summary) == 24L, nrow(interval_market_summary) == 120L)
  write_table(interval_summary, "23_PredictiveIntervalScoreSummary")
  write_table(interval_market_summary, "24_MarketSpecificIntervalScores")
  cat("\n95% PREDICTIVE INTERVAL SCORE PERFORMANCE\n")
  print(interval_summary[NominalCoverage == 0.95], digits = 6)

################################################################################
# 40.17 Sensitivity to Recovered GAS Forecasts
################################################################################

################################################################################
# 40.17.1 GAS and Static Copulas
################################################################################

  # Separate recovered primary forecasts from recovered alternatives.
  split_recovery_sample <- function(x, affected) {
    samples <- list(FullSample = x)
    hit <- x$PairID %in% affected
    if (any(hit)) {
      if (any(!hit)) {
        samples$ExcludingRecovered <- x[which(!hit), , drop = FALSE]
      }
      samples$RecoveredModelOnly <- x[which(hit), , drop = FALSE]
    }
    samples
  }

  recovery_comparison <- function(x, affected) {
    samples <- split_recovery_sample(x, affected)
    rbindlist(
      lapply(
        names(samples),
        function(label) {
          part <- samples[[label]]
          result <- summarize_comparison(part)$Summary
          stopifnot(all(result$ComparedModels == uniqueN(part$PairID)))
          result[, Sample := label]
          result
        }
      )
    )
  }

  gas_recovery_sensitivity <- recovery_comparison(
    primary_gas_comparison,
    recovered_gas_pairs
  )
  write_table(gas_recovery_sensitivity, "25_GASRecoveredModelSensitivity")
  cat("\nRECOVERED GAS MODEL SENSITIVITY\n")

  print(
    gas_recovery_sensitivity[
      Metric %in% c("CRPS", "QLoss01", "QLoss95", "QLoss99", "IntervalScore95"),
      .(
        Sample,
        Metric,
        ComparedModels,
        BaselineLoss,
        AlternativeLoss,
        MeanImprovement,
        RelativeImprovement
      )
    ],
    digits = 7
  )

################################################################################
# 40.17.2 Bivariate and Six-Market Forecasts
################################################################################

  bivariate_multivariate_full <- compare_forecasts(
    baseline = primary_multivariate,
    alternative = primary_bivariate,
    label = "Bivariate_vs_Multivariate",
    framework = "BIC",
    scheme = "Fixed"
  )
  biv_mv_recovery_sensitivity <- recovery_comparison(
    bivariate_multivariate_full,
    recovery_pairs
  )
  write_table(
    biv_mv_recovery_sensitivity,
    "26_BivariateMultivariateRecoverySensitivity"
  )

################################################################################
# 40.17.3 Common Sample Across Benchmarks
################################################################################

  evaluate_benchmark_sample <- function(a, label) {
    a[,
      .(
        Sample = label,
        Observations = .N,
        RMSE = sqrt(mean(SquaredError)),
        CRPS = mean(CRPS),
        QLoss01 = mean(QLoss01),
        QLoss05 = mean(QLoss05),
        QLoss95 = mean(QLoss95),
        QLoss99 = mean(QLoss99),
        IntervalScore95 = mean(IntervalScore95),
        Coverage95 = mean(Covered95)
      ),
      by = Benchmark
    ]
  }

  benchmark_samples <- split_recovery_sample(eligible_benchmarks, recovery_pairs)
  benchmark_recovery_sensitivity <- rbindlist(
    lapply(
      names(benchmark_samples),
      function(label) evaluate_benchmark_sample(benchmark_samples[[label]], label)
    )
  )
  stopifnot(nrow(benchmark_recovery_sensitivity) == 8L * length(benchmark_samples))
  rm(benchmark_samples)
  write_table(
    benchmark_recovery_sensitivity,
    "27_DirectIndirectRecoveredPairSensitivity"
  )

################################################################################
# 40.17.4 Daily Losses with the Largest Effect on GAS Performance
################################################################################

  gas_influence <- primary_gas_comparison[
    BacktestEligible == 1,
    .(
      PairID,
      Pair,
      PH,
      Date,
      CRPS_Baseline,
      CRPS_Alternative,
      CRPSImprovement,
      QLoss01Improvement,
      QLoss95Improvement,
      QLoss99Improvement,
      IntervalScore95Improvement,
      NumericallyRecovered = ForecastID_Alternative %in% recovered_ids
    )
  ]

  setorder(gas_influence, CRPSImprovement)
  worst_gas_observations <- head(gas_influence, 100L)
  write_table(worst_gas_observations, "28_WorstDailyGAS_CRPS_Observations")

  gas_loss_concentration <- rbindlist(
    lapply(
      c(
        "CRPSImprovement",
        "QLoss01Improvement",
        "QLoss95Improvement",
        "QLoss99Improvement",
        "IntervalScore95Improvement"
      ),
      function(metric) {
        x <- gas_influence[,
          .(PairID, Date, NumericallyRecovered, Improvement = get(metric))
        ]
        x[, GrossLoss := pmax(-Improvement, 0)]
        setorder(x, -GrossLoss)
        total_loss <- sum(x$GrossLoss)
        data.table(
          Metric = metric,
          GrossAdverseLoss = total_loss,
          WorstObservationLoss = max(x$GrossLoss),
          WorstObservationPair = x$PairID[1L],
          WorstObservationDate = x$Date[1L],
          RecoveredModelGrossLossShare =
            safe_ratio(sum(x$GrossLoss[x$NumericallyRecovered]), total_loss),
          WorstFiveGrossLossShare =
            safe_ratio(sum(head(x$GrossLoss, 5L)), total_loss),
          WorstTenGrossLossShare = safe_ratio(sum(head(x$GrossLoss, 10L)), total_loss)
        )
      }
    )
  )

  write_table(gas_loss_concentration, "29_GASPredictiveLossConcentration")
  print(gas_loss_concentration, digits = 7)

################################################################################
# 40.18 Monte Carlo Diagnostics
################################################################################

################################################################################
# 40.18.1 Variance and Covariance Estimates
################################################################################

  # Heavy tails can make simulated variances sensitive to individual draws.
  primary_monte_carlo <- rbindlist(
    list(primary_bivariate, primary_multivariate),
    use.names = TRUE
  )
  primary_monte_carlo <- primary_monte_carlo[BacktestEligible == 1]
  primary_monte_carlo[,
    SpreadVarianceRatio :=
      safe_ratio(SimulatedVariance, PredictiveVariance)
  ]
  primary_monte_carlo[, HedgeRatioDiscrepancy := abs(HedgeRatioRaw - HedgeRatio)]
  primary_monte_carlo[,
    CovarianceDiscrepancy :=
      abs(SimulatedCovariance - MomentAdjustedCovariance)
  ]

  primary_monte_carlo[,
    StandardizedMeanDiscrepancy :=
      safe_ratio(abs(SimulatedMean - PredictiveMean), sqrt(PredictiveVariance))
  ]

  primary_monte_carlo[,
    MarginalVarianceFlag :=
      VarianceRatioA <
      settings$VarianceRatioLower |
      VarianceRatioA >
      settings$VarianceRatioUpper |
      VarianceRatioB <
      settings$VarianceRatioLower | VarianceRatioB > settings$VarianceRatioUpper
  ]
  primary_monte_carlo[,
    SpreadVarianceFlag :=
      !is.na(SpreadVarianceRatio) &
      (
        SpreadVarianceRatio <
          settings$VarianceRatioLower |
          SpreadVarianceRatio > settings$VarianceRatioUpper
      )
  ]
  primary_monte_carlo[,
    HedgeRatioFlag :=
      HedgeRatioDiscrepancy > settings$HedgeDiscrepancyThreshold
  ]
  primary_monte_carlo[,
    AnyMonteCarloFlag :=
      MarginalVarianceFlag | SpreadVarianceFlag | HedgeRatioFlag
  ]
  stopifnot(
    nrow(primary_monte_carlo) == 74380L,
    !anyNA(primary_monte_carlo$AnyMonteCarloFlag)
  )

  monte_carlo_summary <- primary_monte_carlo[,
    .(
      Observations = .N,
      MeanVarianceRatioA = mean(VarianceRatioA),
      MedianVarianceRatioA = median(VarianceRatioA),
      MeanVarianceRatioB = mean(VarianceRatioB),
      MedianVarianceRatioB = median(VarianceRatioB),
      MeanSpreadVarianceRatio = safe_mean(SpreadVarianceRatio),
      MarginalVarianceFlags = sum(MarginalVarianceFlag),
      SpreadVarianceFlags = sum(SpreadVarianceFlag),
      HedgeRatioFlags = sum(HedgeRatioFlag),
      AnyFlags = sum(AnyMonteCarloFlag),
      MeanHedgeRatioDiscrepancy = mean(HedgeRatioDiscrepancy),
      MaximumHedgeRatioDiscrepancy = max(HedgeRatioDiscrepancy),
      MeanCovarianceDiscrepancy = mean(CovarianceDiscrepancy),
      MaximumStandardizedMeanDiscrepancy = safe_max(StandardizedMeanDiscrepancy)
    ),
    by = .(Dimension, Type, Pair)
  ]

  monte_carlo_summary[, FlagFrequency := AnyFlags / Observations]
  write_table(monte_carlo_summary, "30_PrimaryMonteCarloDiagnosticSummary")

################################################################################
# 40.18.2 Observations for Sensitivity Checks
################################################################################

  simulation_sensitivity_candidates <-
    primary_monte_carlo[
      AnyMonteCarloFlag == TRUE,
      .(
        ForecastID,
        ModelID,
        PairID,
        Pair,
        PH,
        Date,
        Dimension,
        Type,
        Family,
        NumericallyRecovered,
        VarianceRatioA,
        VarianceRatioB,
        SpreadVarianceRatio,
        HedgeRatio,
        HedgeRatioRaw,
        HedgeRatioDiscrepancy,
        CovarianceDiscrepancy,
        StandardizedMeanDiscrepancy,
        MarginalVarianceFlag,
        SpreadVarianceFlag,
        HedgeRatioFlag
      )
    ]

  setorder(simulation_sensitivity_candidates, -HedgeRatioDiscrepancy)
  write_table(simulation_sensitivity_candidates, "31_MonteCarloSensitivityCandidates")

  # Keep flagged observations in the main comparison.
  monte_carlo_flag_summary <- primary_monte_carlo[,
    .(
      Observations = .N,
      MarginalVarianceFlags = sum(MarginalVarianceFlag),
      SpreadVarianceFlags = sum(SpreadVarianceFlag),
      HedgeRatioFlags = sum(HedgeRatioFlag),
      AnyFlags = sum(AnyMonteCarloFlag),
      FlagFrequency = mean(AnyMonteCarloFlag)
    ),
    by = .(Dimension, Type)
  ]

  write_table(monte_carlo_flag_summary, "32_MonteCarloFlagSummary")
  cat("\nMONTE CARLO SENSITIVITY FLAGS\n")
  print(monte_carlo_flag_summary, digits = 6)

################################################################################
# 40.19 Realised Hedging Effectiveness
################################################################################

################################################################################
# 40.19.1 Hedged Price Innovations
################################################################################

  # Subtract the German innovation times the hedge ratio from the local
  # innovation. The resulting price exposure is measured in EUR/MWh.
  hedge_data <- copy(primary_monte_carlo)
  hedge_data[,
    RawHedgedInnovation :=
      RealizedInnovationA - HedgeRatioRaw * RealizedInnovationB
  ]
  hedge_data[, UnitHedgedInnovation := RealizedInnovationA - RealizedInnovationB]

  maximum_hedge_reconstruction_error <- max(
    abs(
      hedge_data$RealizedHedgedInnovation -
        (
          hedge_data$RealizedInnovationA -
            hedge_data$HedgeRatio * hedge_data$RealizedInnovationB
        )
    )
  )

  maximum_constrained_reconstruction_error <- max(
    abs(
      hedge_data$RealizedConstrainedInnovation -
        (
          hedge_data$RealizedInnovationA -
            hedge_data$HedgeRatioConstrained * hedge_data$RealizedInnovationB
        )
    )
  )

  stopifnot(
    maximum_hedge_reconstruction_error <=
      settings$Tolerance,
    maximum_constrained_reconstruction_error <=
      settings$Tolerance
  )

################################################################################
# 40.19.2 Common Unhedged Exposure
################################################################################

  hedge_exposure_audit <- hedge_data[,
    .(
      Models = .N,
      MaximumLocalInnovationDifference =
        max(RealizedInnovationA) - min(RealizedInnovationA),
      MaximumGermanInnovationDifference =
        max(RealizedInnovationB) - min(RealizedInnovationB)
    ),
    by = .(PairID, Date)
  ]

  stopifnot(
    nrow(hedge_exposure_audit) == 37190L,
    all(hedge_exposure_audit$Models == 2L),
    all(hedge_exposure_audit$MaximumLocalInnovationDifference <= settings$Tolerance),
    all(hedge_exposure_audit$MaximumGermanInnovationDifference <= settings$Tolerance)
  )

  write_table(hedge_exposure_audit, "33_CommonHedgeExposureValidation")

################################################################################
# 40.19.3 Variance Reduction by Market
################################################################################

  hedge_effectiveness <- hedge_data[,
    .(
      Observations = .N,
      MeanHedgeRatio = mean(HedgeRatio),
      UnhedgedVariance = var(RealizedInnovationA),
      UnitHedgeVariance = var(UnitHedgedInnovation),
      RawHedgeVariance = var(RawHedgedInnovation),
      AdjustedHedgeVariance = var(RealizedHedgedInnovation),
      ConstrainedHedgeVariance = var(RealizedConstrainedInnovation),
      UnhedgedMSE = mean(RealizedInnovationA^2),
      UnitHedgeMSE = mean(UnitHedgedInnovation^2),
      RawHedgeMSE = mean(RawHedgedInnovation^2),
      AdjustedHedgeMSE = mean(RealizedHedgedInnovation^2),
      ConstrainedHedgeMSE = mean(RealizedConstrainedInnovation^2),
      MeanModelImpliedVarianceReduction =
        mean(1 - ConditionalHedgedVariance / MarginalVarianceA)
    ),
    by = .(Dimension, Pair)
  ]

  hedge_effectiveness[,
    UnitHedgeEffectiveness :=
      1 - safe_ratio(UnitHedgeVariance, UnhedgedVariance)
  ]
  hedge_effectiveness[,
    RawHedgeEffectiveness :=
      1 - safe_ratio(RawHedgeVariance, UnhedgedVariance)
  ]
  hedge_effectiveness[,
    AdjustedHedgeEffectiveness :=
      1 - safe_ratio(AdjustedHedgeVariance, UnhedgedVariance)
  ]
  hedge_effectiveness[,
    ConstrainedHedgeEffectiveness :=
      1 - safe_ratio(ConstrainedHedgeVariance, UnhedgedVariance)
  ]
  hedge_effectiveness[,
    AdjustedMSEEffectiveness :=
      1 - safe_ratio(AdjustedHedgeMSE, UnhedgedMSE)
  ]
  hedge_effectiveness[,
    ModelImpliedRealizedGap :=
      MeanModelImpliedVarianceReduction - AdjustedHedgeEffectiveness
  ]
  write_table(hedge_effectiveness, "34_PreliminaryRealizedHedgeEffectiveness")
  cat("\nPRELIMINARY REALIZED HEDGE EFFECTIVENESS\n")

  print(
    hedge_effectiveness[,
      .(
        Dimension,
        Pair,
        Observations,
        UnitHedgeEffectiveness,
        RawHedgeEffectiveness,
        AdjustedHedgeEffectiveness,
        ConstrainedHedgeEffectiveness,
        MeanModelImpliedVarianceReduction,
        ModelImpliedRealizedGap
      )
    ],
    digits = 6
  )

################################################################################
# 40.19.4 Variance Reduction by Market Pair and Hour
################################################################################

  hourly_hedge_effectiveness <- hedge_data[,
    .(
      Observations = .N,
      UnhedgedVariance = var(RealizedInnovationA),
      UnitHedgeVariance = var(UnitHedgedInnovation),
      RawHedgeVariance = var(RawHedgedInnovation),
      AdjustedHedgeVariance = var(RealizedHedgedInnovation),
      ConstrainedHedgeVariance = var(RealizedConstrainedInnovation)
    ),
    by = .(Dimension, PairID, Pair, PH)
  ]

  hourly_hedge_effectiveness[,
    UnitHedgeEffectiveness :=
      1 - safe_ratio(UnitHedgeVariance, UnhedgedVariance)
  ]
  hourly_hedge_effectiveness[,
    AdjustedHedgeEffectiveness :=
      1 - safe_ratio(AdjustedHedgeVariance, UnhedgedVariance)
  ]
  hourly_hedge_effectiveness[,
    RawHedgeEffectiveness :=
      1 - safe_ratio(RawHedgeVariance, UnhedgedVariance)
  ]
  hourly_hedge_effectiveness[,
    ConstrainedHedgeEffectiveness :=
      1 - safe_ratio(ConstrainedHedgeVariance, UnhedgedVariance)
  ]
  hourly_hedge_effectiveness[,
    AdjustedImprovesOverUnit :=
      AdjustedHedgeVariance < UnitHedgeVariance
  ]
  stopifnot(nrow(hourly_hedge_effectiveness) == 240L)
  write_table(hourly_hedge_effectiveness, "35_HourlyPreliminaryHedgeEffectiveness")

  hedge_hourly_summary <- hourly_hedge_effectiveness[,
    .(
      ComparedModels = .N,
      PositiveAdjustedEffectiveness =
        sum(AdjustedHedgeEffectiveness > 0, na.rm = TRUE),
      PositiveConstrainedEffectiveness =
        sum(ConstrainedHedgeEffectiveness > 0, na.rm = TRUE),
      AdjustedOutperformsUnitHedge = sum(AdjustedImprovesOverUnit),
      MeanAdjustedEffectiveness = safe_mean(AdjustedHedgeEffectiveness),
      MedianAdjustedEffectiveness = median(AdjustedHedgeEffectiveness, na.rm = TRUE)
    ),
    by = Dimension
  ]

  write_table(hedge_hourly_summary, "36_HourlyHedgeEffectivenessSummary")
  print(hedge_hourly_summary, digits = 6)

################################################################################
# 40.20 Supplementary Figures
################################################################################

  theme_thesis <- theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_blank(),
      legend.position = "bottom"
    )

  save_figure <- function(plot, nm, width = 12, height = 8) {
    ggsave(
      filename = file.path(fig, nm),
      plot = plot,
      width = width,
      height = height,
      dpi = 300
    )
  }

################################################################################
# 40.20.1 CRPS Gains from GAS by Market Pair and Hour
################################################################################

  gas_crps <- primary_gas_results$ModelResults[Metric == "CRPS"]

  p1 <- ggplot(
    gas_crps,
    aes(x = reorder(PairID, MeanImprovement), y = MeanImprovement, fill = Pair)
  ) +
    geom_col() +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    labs(x = NULL, y = "CRPS improvement over selected static copula", fill = NULL) +
    theme_thesis

  save_figure(p1, "01_PrimaryGAS_StaticCRPSImprovement.png", 12, 11)

################################################################################
# 40.20.2 Dependence Model Comparisons
################################################################################

  heatmap_data <- primary_dependence_summary[
    Metric %in% c(
      "CRPS",
      "QLoss01",
      "QLoss05",
      "QLoss10",
      "QLoss90",
      "QLoss95",
      "QLoss99",
      "IntervalScore95"
    )
  ]

  heatmap_data[, Metric := factor(
    Metric,
    levels = c(
      "CRPS",
      "QLoss01",
      "QLoss05",
      "QLoss10",
      "QLoss90",
      "QLoss95",
      "QLoss99",
      "IntervalScore95"
    )
  )]

  p2 <- ggplot(
    heatmap_data,
    aes(x = Metric, y = Comparison, fill = RelativeImprovement)
  ) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.1f", RelativeImprovement)), size = 3) +
    scale_fill_gradient2(
      low = "#B2182B",
      mid = "white",
      high = "#2166AC",
      midpoint = 0
    ) +
    labs(x = NULL, y = NULL, fill = "Improvement (%)") +
    theme_thesis

  save_figure(p2, "02_PrimaryDependenceComparisonHeatmap.png", 15, 8)

################################################################################
# 40.20.3 Rankings by Forecast Quantile
################################################################################

  p3 <- ggplot(
    quantile_rankings,
    aes(x = factor(Alpha), y = Rank, group = Benchmark, color = Benchmark)
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.2) +
    scale_y_reverse(breaks = 1:8) +
    labs(x = "Predictive quantile", y = "Quantile loss rank", color = NULL) +
    theme_thesis

  save_figure(p3, "03_QuantileSpecificBenchmarkRankings.png", 13, 8)

################################################################################
# 40.20.4 Tail Risk under Weekly Estimation
################################################################################

  adaptive_tail_plot <-
    direct_indirect_tail_comparison[
      Comparison == "BivariateAdaptive_vs_DirectAdaptive"
    ]

  p4 <- ggplot(
    adaptive_tail_plot,
    aes(x = factor(Alpha), y = Pair, fill = RelativeImprovement)
  ) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.1f", RelativeImprovement)), size = 4) +
    scale_fill_gradient2(
      low = "#B2182B",
      mid = "white",
      high = "#2166AC",
      midpoint = 0
    ) +
    labs(x = "Predictive quantile", y = NULL, fill = "Indirect improvement (%)") +
    theme_thesis

  save_figure(p4, "04_AdaptiveIndirectTailRiskImprovementByMarket.png", 12, 7)

################################################################################
# 40.20.5 Prediction Interval Coverage and Width
################################################################################

  p5 <- ggplot(
    interval_summary[NominalCoverage == 0.95],
    aes(x = MeanWidth, y = ActualCoverage, color = Benchmark)
  ) +
    geom_hline(yintercept = 0.95, linetype = "dashed") +
    geom_point(size = 3.5) +
    labs(
      x = "Mean predictive interval width (EUR/MWh)",
      y = "Realized 95% interval coverage",
      color = NULL
    ) +
    theme_thesis

  save_figure(p5, "05_PredictiveIntervalCoverageWidthTradeoff.png", 12, 8)

################################################################################
# 40.20.6 Prediction Interval Scores
################################################################################

  p6 <- ggplot(
    interval_summary[NominalCoverage == 0.95],
    aes(x = reorder(Benchmark, MeanIntervalScore), y = MeanIntervalScore)
  ) +
    geom_col(fill = "#4477AA", width = 0.70) +
    coord_flip() +
    labs(x = NULL, y = "Mean 95% interval score") +
    theme_thesis

  save_figure(p6, "06_PredictiveIntervalScoreComparison.png", 12, 7)

################################################################################
# 40.20.7 Sensitivity to Recovered GAS Forecasts
################################################################################

  p7 <- ggplot(
    gas_recovery_sensitivity[
      Sample != "RecoveredModelOnly" &
        Metric %in% c("CRPS", "QLoss01", "QLoss95", "QLoss99", "IntervalScore95")
    ],
    aes(x = Metric, y = RelativeImprovement, fill = Sample)
  ) +
    geom_col(position = "dodge") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(x = NULL, y = "GAS improvement over static benchmark (%)", fill = NULL) +
    theme_thesis

  save_figure(p7, "07_GASRecoverySensitivity.png", 12, 7)

################################################################################
# 40.20.8 Raw and Adjusted Hedge Ratios
################################################################################

  p8 <- ggplot(
    primary_monte_carlo,
    aes(x = HedgeRatioRaw, y = HedgeRatio, color = Pair)
  ) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    geom_point(alpha = 0.10, size = 0.7) +
    facet_wrap(~ Dimension) +
    labs(
      x = "Raw Monte Carlo hedge ratio",
      y = "Moment-adjusted hedge ratio",
      color = NULL
    ) +
    theme_thesis

  save_figure(p8, "08_RawAdjustedHedgeRatioComparison.png", 13, 7)

################################################################################
# 40.20.9 Model-Implied and Realised Hedging Effectiveness
################################################################################

  hedge_plot_data <- melt(
    hedge_effectiveness,
    id.vars = c("Dimension", "Pair"),
    measure.vars = c(
      "MeanModelImpliedVarianceReduction",
      "AdjustedHedgeEffectiveness"
    ),
    variable.name = "Measure",
    value.name = "Effectiveness"
  )

  p9 <- ggplot(
    hedge_plot_data,
    aes(x = Pair, y = 100 * Effectiveness, fill = Measure)
  ) +
    geom_col(position = "dodge") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ Dimension) +
    labs(x = NULL, y = "Variance reduction (%)", fill = NULL) +
    theme_thesis

  save_figure(p9, "09_ModelImpliedRealizedHedgeEffectiveness.png", 13, 8)

################################################################################
# 40.20.10 Cumulative CRPS Gains
################################################################################

  p10 <- ggplot(
    daily_aggregate[
      Framework == "BIC" &
        Scheme == "Fixed" &
        Comparison %in% c(
          "BivariateFinalBIC_vs_StaticBIC",
          "BivariateFinalBIC_vs_Independence",
          "BivariateStudentT_vs_Gaussian",
          "Bivariate_vs_Multivariate"
        )
    ],
    aes(x = Date, y = CumulativeCRPSImprovement, color = Comparison)
  ) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(x = NULL, y = "Cumulative CRPS improvement", color = NULL) +
    theme_thesis

  save_figure(p10, "10_CumulativePrimaryDependenceCRPS.png", 13, 8)

################################################################################
# 40.21 Final Source Checks
################################################################################

  protected_hashes_after <- setNames(md5(protected_paths), names(protected_paths))

  stopifnot(
    identical(protected_hashes, protected_hashes_after),
    nrow(primary_gas_results$Summary) == length(comparison_metrics),
    nrow(dependence_comparison_summary) == 32L * length(comparison_metrics),
    nrow(quantile_rankings) == 48L,
    nrow(interval_summary) == 24L,
    nrow(market_tail_summary) == 240L,
    nrow(hedge_effectiveness) == 10L,
    nrow(hourly_hedge_effectiveness) == 240L,
    all(is.finite(dependence_comparison_summary$MeanImprovement)),
    maximum_hedge_reconstruction_error <=
      settings$Tolerance,
    maximum_constrained_reconstruction_error <=
      settings$Tolerance
  )

  source_integrity_audit <- data.table(
    Source = names(protected_paths),
    OriginalMD5 = unname(protected_hashes),
    FinalMD5 = unname(protected_hashes_after),
    Unchanged = unname(protected_hashes) == unname(protected_hashes_after)
  )
  write_table(source_integrity_audit, "37_FinalSourceIntegrityValidation")

  announce("Finalized source checkpoints unchanged: TRUE")

################################################################################
# 40.22 Supplementary Summary Statistics
################################################################################

  get_gas_metric <- function(metric, sample, column) {
    a <- gas_recovery_sensitivity[Metric == metric & Sample == sample]
    if (!nrow(a) && sample != "FullSample" &&
        !(sample %in% gas_recovery_sensitivity$Sample)) {
      return(NA_real_)
    }
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_dependence_metric <- function(
      comparison,
      metric,
      column,
      framework = "BIC",
      scheme = "Fixed"
  ) {
    a <- dependence_comparison_summary[
      Comparison == comparison &
        Metric == metric & Framework == framework & Scheme == scheme
    ]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_same_family_metric <- function(metric, column) {
    if (is.null(same_family_results)) {
      return(NA_real_)
    }
    a <- same_family_results$Summary[Metric == metric]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  get_best_quantile_model <- function(alpha) {
    paste(
      best_quantile_models[abs(Alpha - alpha) <= 1e-12, Benchmark],
      collapse = "; "
    )
  }

  get_best_interval_model <- function(coverage) {
    paste(
      interval_summary[
        abs(NominalCoverage - coverage) <= 1e-12 & Rank == 1L,
        Benchmark
      ],
      collapse = "; "
    )
  }

  runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

  supplementary_summary12 <- data.frame(
    Script = "12_40_SupplementaryPredictiveSimulation_Weekly365",
    Completed = TRUE,
    ValidSimulationModels = nrow(model_grid),
    PredictiveSpreadRecords = nrow(forecasts),
    PrimaryGASModels = length(primary_gas_pairs),
    SameFamilyStaticComparators = same_family_count,
    SameFamilyStaticBICComparators = sum(gas_family_comparison$SameFamily),
    MatchedDependenceComparisons = comparison_counter,
    GASMeanCRPSImprovement = get_gas_metric("CRPS", "FullSample", "MeanImprovement"),
    GASImprovedCRPSModels = get_gas_metric("CRPS", "FullSample", "ImprovedModels"),
    GASLower01Improvement =
      get_gas_metric("QLoss01", "FullSample", "MeanImprovement"),
    GASUpper95Improvement =
      get_gas_metric("QLoss95", "FullSample", "MeanImprovement"),
    GASUpper99Improvement =
      get_gas_metric("QLoss99", "FullSample", "MeanImprovement"),
    GASSameFamilyCRPSImprovement = get_same_family_metric("CRPS", "MeanImprovement"),
    GASSameFamilyUpper99Improvement =
      get_same_family_metric("QLoss99", "MeanImprovement"),
    GASCRPSImprovementExcludingRecovery =
      get_gas_metric("CRPS", "ExcludingRecovered", "MeanImprovement"),
    GASUpper99ImprovementExcludingRecovery =
      get_gas_metric("QLoss99", "ExcludingRecovered", "MeanImprovement"),
    RecoveredGASModelCRPSImprovement =
      get_gas_metric("CRPS", "RecoveredModelOnly", "MeanImprovement"),
    RecoveredGASModelUpper99Improvement =
      get_gas_metric("QLoss99", "RecoveredModelOnly", "MeanImprovement"),
    BivariateIndependenceCRPSImprovement =
      get_dependence_metric(
        "BivariateFinalBIC_vs_Independence",
        "CRPS",
        "MeanImprovement"
      ),
    BivariateIndependenceUpper99Improvement =
      get_dependence_metric(
        "BivariateFinalBIC_vs_Independence",
        "QLoss99",
        "MeanImprovement"
      ),
    BivariateStudentTGaussianCRPSImprovement =
      get_dependence_metric(
        "BivariateStudentT_vs_Gaussian",
        "CRPS",
        "MeanImprovement"
      ),
    BivariateStudentTGaussianUpper99Improvement =
      get_dependence_metric(
        "BivariateStudentT_vs_Gaussian",
        "QLoss99",
        "MeanImprovement"
      ),
    MultivariateStudentTGaussianCRPSImprovement =
      get_dependence_metric(
        "MultivariateStudentT_vs_Gaussian",
        "CRPS",
        "MeanImprovement"
      ),
    MultivariateStudentTGaussianUpper99Improvement =
      get_dependence_metric(
        "MultivariateStudentT_vs_Gaussian",
        "QLoss99",
        "MeanImprovement"
      ),
    BivariateMultivariateCRPSImprovement =
      get_dependence_metric("Bivariate_vs_Multivariate", "CRPS", "MeanImprovement"),
    BivariateMultivariateUpper99Improvement =
      get_dependence_metric(
        "Bivariate_vs_Multivariate",
        "QLoss99",
        "MeanImprovement"
      ),
    BestLower01Model = get_best_quantile_model(0.01),
    BestLower05Model = get_best_quantile_model(0.05),
    BestLower10Model = get_best_quantile_model(0.10),
    BestUpper90Model = get_best_quantile_model(0.90),
    BestUpper95Model = get_best_quantile_model(0.95),
    BestUpper99Model = get_best_quantile_model(0.99),
    Best95IntervalScoreModel = get_best_interval_model(0.95),
    Best98IntervalScoreModel = get_best_interval_model(0.98),
    PrimaryMonteCarloObservations = nrow(primary_monte_carlo),
    MonteCarloFlaggedObservations = sum(primary_monte_carlo$AnyMonteCarloFlag),
    MonteCarloFlagFrequency = mean(primary_monte_carlo$AnyMonteCarloFlag),
    MaximumPrimaryHedgeRatioDiscrepancy =
      max(primary_monte_carlo$HedgeRatioDiscrepancy),
    BivariateMeanMarketHedgeEffectiveness =
      hedge_effectiveness[Dimension == 2L, mean(AdjustedHedgeEffectiveness)],
    MultivariateMeanMarketHedgeEffectiveness =
      hedge_effectiveness[Dimension == 6L, mean(AdjustedHedgeEffectiveness)],
    BivariatePositiveHedgeEffectivenessModels =
      hedge_hourly_summary[Dimension == 2L, PositiveAdjustedEffectiveness],
    MultivariatePositiveHedgeEffectivenessModels =
      hedge_hourly_summary[Dimension == 6L, PositiveAdjustedEffectiveness],
    MaximumHedgeReconstructionError = maximum_hedge_reconstruction_error,
    AdditionalEstimations = 0L,
    AdditionalSimulations = 0L,
    PrimaryResultsChanged = FALSE,
    RecoveredForecastIDs = length(recovered_ids),
    RecoveredPrimaryPairHours = length(recovery_pairs),
    ExPostRecoverySensitivityPerformed = length(recovery_pairs) > 0L,
    SourceCheckpointsChanged = FALSE,
    FormalInferencePerformed = FALSE,
    RuntimeSeconds = runtime,
    PredictiveSimulationCheckpointMD5 = protected_hashes[["PredictiveSimulation"]]
  )

  write_table(supplementary_summary12, "38_FinalSupplementarySimulationSummary")

################################################################################
# 40.23 Supplementary Results and Completion Record
################################################################################

  # Write the supplementary results separately from the main checkpoint.
  supplementary_results <- list(
    Summary = supplementary_summary12,
    SourceIntegrityAudit = source_integrity_audit,
    RouteAvailability = route_availability,
    PrimaryGASComparison = primary_gas_results,
    GASFamilyComparison = gas_family_comparison,
    SameFamilyComparatorAudit = same_family_audit,
    SameFamilyComparison = same_family_results,
    DependenceModelComparison = dependence_model_comparison,
    DependenceComparisonSummary = dependence_comparison_summary,
    DependenceMarketComparison = dependence_market_comparison,
    PrimaryDependenceSummary = primary_dependence_summary,
    CumulativeDependenceComparison = daily_aggregate,
    BenchmarkScoreSummary = benchmark_score_summary,
    QuantileRankings = quantile_rankings,
    BestQuantileModels = best_quantile_models,
    MarketTailSummary = market_tail_summary,
    DirectIndirectTailComparison = direct_indirect_tail_comparison,
    IntervalSummary = interval_summary,
    IntervalMarketSummary = interval_market_summary,
    RecoveryScope = recovery_scope,
    GASRecoverySensitivity = gas_recovery_sensitivity,
    BivariateMultivariateRecoverySensitivity = biv_mv_recovery_sensitivity,
    BenchmarkRecoverySensitivity = benchmark_recovery_sensitivity,
    WorstGASObservations = worst_gas_observations,
    GASLossConcentration = gas_loss_concentration,
    MonteCarloSummary = monte_carlo_summary,
    MonteCarloFlagSummary = monte_carlo_flag_summary,
    SimulationSensitivityCandidates = simulation_sensitivity_candidates,
    HedgeExposureAudit = hedge_exposure_audit,
    PreliminaryHedgeEffectiveness = hedge_effectiveness,
    HourlyHedgeEffectiveness = hourly_hedge_effectiveness,
    HedgeHourlySummary = hedge_hourly_summary,
    DailyMatchedLossFile =
      file.path(supp_out, "MatchedDailyDependenceLossDifferences.rds"),
    Settings = settings,
    SourceMD5 = protected_hashes,
    SupplementaryAnalysisCompleted = TRUE,
    AdditionalEstimations = 0L,
    AdditionalSimulations = 0L,
    SourceCheckpointsChanged = FALSE,
    PrimaryResultsChanged = FALSE,
    FormalInferencePerformed = FALSE
  )

  supplementary_path <- file.path(
    supp_out,
    "SupplementaryPredictiveSimulationResults.rds"
  )
  saveRDS(supplementary_results, supplementary_path)
  supplementary_summary12$SupplementaryResultsMD5 <- md5(supplementary_path)

  stopifnot(
    identical(
      protected_hashes,
      setNames(md5(protected_paths), names(protected_paths))
    )
  )

  supplementary_pending <- paste0(supplementary_log, ".pending")
  write.csv(supplementary_summary12, supplementary_pending, row.names = FALSE)
  stopifnot(
    !file.exists(supplementary_log),
    verified_completion(
      supplementary_path,
      supplementary_pending,
      "SupplementaryResultsMD5"
    ),
    file.rename(supplementary_pending, supplementary_log)
  )

################################################################################
# 40.24 Printed Results
################################################################################

  cat("\n============================================================\n")
  cat("SUPPLEMENTARY PREDICTIVE SIMULATION ANALYSIS\n")
  cat("============================================================\n")
  cat("\nPRIMARY GAS VERSUS STATIC COPULAS\n")

  print(
    primary_gas_results$Summary[
      ,
      .(
        Metric,
        ComparedModels,
        BaselineLoss,
        AlternativeLoss,
        MeanImprovement,
        RelativeImprovement,
        ImprovedModels
      )
    ],
    digits = 7
  )

  cat("\nSAME-FAMILY GAS VERSUS STATIC COPULAS\n")
  cat("Available same-family static models:", same_family_count, "/ 39\n")

  if (!is.null(same_family_results)) {
    print(
      same_family_results$Summary[
        ,
        .(
          Metric,
          ComparedModels,
          MeanImprovement,
          RelativeImprovement,
          ImprovedModels
        )
      ],
      digits = 7
    )
  }

  cat("\nSELECTED COPULAS VERSUS INDEPENDENCE\n")

  print(
    primary_dependence_summary[
      Comparison %in% c(
        "BivariateFinalBIC_vs_Independence",
        "MultivariateFinalBIC_vs_Independence"
      ) &
        Metric %in% c("CRPS", "QLoss01", "QLoss05", "QLoss95", "QLoss99"),
      .(
        Comparison,
        Metric,
        BaselineLoss,
        AlternativeLoss,
        MeanImprovement,
        RelativeImprovement,
        ImprovedModels
      )
    ],
    digits = 7
  )

  cat("\nSTUDENT-T VERSUS GAUSSIAN COPULAS\n")

  print(
    primary_dependence_summary[
      Comparison %in% c(
        "BivariateStudentT_vs_Gaussian",
        "MultivariateStudentT_vs_Gaussian"
      ) &
        Metric %in% c("CRPS", "QLoss01", "QLoss05", "QLoss95", "QLoss99"),
      .(
        Comparison,
        Metric,
        BaselineLoss,
        AlternativeLoss,
        MeanImprovement,
        RelativeImprovement,
        ImprovedModels
      )
    ],
    digits = 7
  )

  cat("\nBEST MODELS BY PREDICTIVE QUANTILE\n")
  print(best_quantile_models, digits = 7)
  cat("\n95% AND 98% PREDICTIVE INTERVAL SCORES\n")

  print(
    interval_summary[
      NominalCoverage %in% c(0.95, 0.98),
      .(
        Benchmark,
        NominalCoverage,
        ActualCoverage,
        MeanWidth,
        MeanIntervalScore,
        Rank
      )
    ],
    digits = 7
  )

  cat("\nPRIMARY NUMERICAL RECOVERY SENSITIVITY\n")

  print(
    gas_recovery_sensitivity[
      Metric %in% c("CRPS", "QLoss01", "QLoss95", "QLoss99"),
      .(
        Sample,
        Metric,
        ComparedModels,
        MeanImprovement,
        RelativeImprovement,
        ImprovedModels
      )
    ],
    digits = 7
  )

  cat("\nMONTE CARLO SENSITIVITY SUMMARY\n")
  print(monte_carlo_flag_summary, digits = 7)
  cat("\nPRELIMINARY REALIZED HEDGE EFFECTIVENESS\n")

  print(
    hedge_effectiveness[,
      .(
        Dimension,
        Pair,
        UnitHedgeEffectiveness,
        RawHedgeEffectiveness,
        AdjustedHedgeEffectiveness,
        ConstrainedHedgeEffectiveness,
        MeanModelImpliedVarianceReduction
      )
    ],
    digits = 7
  )

  print(hedge_hourly_summary, digits = 7)
  cat("\n============================================================\n")
  cat("FINAL SUPPLEMENTARY PREDICTIVE SIMULATION SUMMARY\n")
  cat("============================================================\n")
  print(supplementary_summary12, digits = 8, row.names = FALSE)
  cat("\nAdditional parameter estimations: 0\n")
  cat("Additional predictive simulations: 0\n")
  cat("Finalized source checkpoints unchanged: TRUE\n")
  cat("Original primary results changed: FALSE\n")
  cat("Recovered primary pair-hours:", length(recovery_pairs), "\n")
  cat("Formal statistical inference performed: FALSE\n")
  cat("\nRuntime seconds:", round(runtime, 2), "\n")
  cat("Runtime minutes:", round(runtime / 60, 2), "\n")
  cat("\nSupplementary output directory:", supp_out, "\n")
  cat("Supplementary results:", supplementary_path, "\n")
  cat("Completion record:", supplementary_log, "\n")
  cat("\nSupplementary predictive simulation analysis: COMPLETED\n")
  cat("\nProceed to Script 13: Forecast Evaluation.\n")

  record_progress("Script 12 and Section 12.40 completed. Both completion logs verified.")
}


################################################################################
# 41. REVIEW OF SAVED RESULTS
################################################################################

# Run Section 1.1 and this entire section to inspect a completed run.
# The console retains the original Script 12 report numbers.
local({

################################################################################
# 41.1 Project Folders
################################################################################

  project_dir <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())

  if (!dir.exists(project_dir)) {
    project_dir <- getwd()
  }
  results_dir <- file.path(
    project_dir,
    "04_Results",
    "12_PredictiveSimulation_Weekly365"
  )
  tables_dir <- file.path(results_dir, "Tables")
  supplementary_dir <- file.path(results_dir, "Supplementary")
  supplementary_tables <- file.path(supplementary_dir, "Tables")
  checkpoint_dir <- file.path(
    project_dir,
    "06_Checkpoints",
    "12_PredictiveSimulation_Weekly365"
  )
  checkpoint_path <- file.path(checkpoint_dir, "PredictiveSimulationCheckpoint.rds")
  supplementary_path <- file.path(
    supplementary_dir,
    "SupplementaryPredictiveSimulationResults.rds"
  )
  completion_path <- file.path(
    project_dir,
    "07_Logs",
    "12_PredictiveSimulation_Weekly365_Completed.csv"
  )
  supplementary_completion <- file.path(
    project_dir,
    "07_Logs",
    "12_PredictiveSimulation_Weekly365_Supplementary_Completed.csv"
  )
  progress_path <- file.path(
    project_dir,
    "07_Logs",
    "12_PredictiveSimulation_Weekly365_Progress.log"
  )

################################################################################
# 41.2 Reading and Printing Saved Tables
################################################################################

  print_section <- function(title) {
    cat(
      "\n\n",
      paste(rep("=", 80), collapse = ""),
      "\n",
      title,
      "\n",
      paste(rep("=", 80), collapse = ""),
      "\n\n",
      sep = ""
    )
  }

  read_result <- function(filename, supplementary = FALSE) {
    directory <- if (supplementary) {
      supplementary_tables
    } else {
      tables_dir
    }
    path <- file.path(directory, paste0(filename, ".csv"))
    if (!file.exists(path)) {
      cat("File unavailable:", filename, "\n")
      return(NULL)
    }
    tryCatch(
      read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) {
        cat("Unable to read:", filename, "\n", conditionMessage(e), "\n")
        NULL
      }
    )
  }

  read_log <- function(path) {
    if (!file.exists(path)) {
      return(NULL)
    }
    tryCatch(
      read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) {
        cat(conditionMessage(e), "\n")
        NULL
      }
    )
  }

  print_result <- function(x, maximum_rows = 100L) {
    if (is.null(x)) {
      return(invisible(NULL))
    }
    if (nrow(x) == 0L) {
      cat("No observations recorded.\n")
      return(invisible(NULL))
    }
    print(head(x, maximum_rows), digits = 7, row.names = FALSE)
    if (nrow(x) > maximum_rows) {
      cat("\nShowing", maximum_rows, "of", nrow(x), "observations.\n")
    }
  }

  select_columns <- function(x, columns) {
    if (is.null(x)) {
      return(NULL)
    }
    x[, intersect(columns, names(x)), drop = FALSE]
  }

################################################################################
# 41.3 Completion Status
################################################################################

  print_section("SCRIPT 12 REVIEW START")

  print_section("12.3 COMPLETION STATUS")
  cat("Project directory:", project_dir, "\n")
  cat("Results directory exists:", dir.exists(results_dir), "\n")
  cat("Main tables directory exists:", dir.exists(tables_dir), "\n")
  cat(
    "Supplementary tables directory exists:",
    dir.exists(supplementary_tables),
    "\n"
  )
  cat("Final simulation checkpoint exists:", file.exists(checkpoint_path), "\n")
  cat("Main completion record exists:", file.exists(completion_path), "\n")
  cat("Supplementary checkpoint exists:", file.exists(supplementary_path), "\n")
  cat(
    "Supplementary completion record exists:",
    file.exists(supplementary_completion),
    "\n"
  )

  if (file.exists(checkpoint_path)) {
    cat(
      "\nMain checkpoint size (MB):",
      round(file.info(checkpoint_path)$size / 1024^2, 2),
      "\n"
    )
    cat(
      "Main checkpoint last modified:",
      format(file.info(checkpoint_path)$mtime),
      "\n"
    )
  }

  if (file.exists(supplementary_path)) {
    cat(
      "\nSupplementary checkpoint size (MB):",
      round(file.info(supplementary_path)$size / 1024^2, 2),
      "\n"
    )
    cat(
      "Supplementary checkpoint last modified:",
      format(file.info(supplementary_path)$mtime),
      "\n"
    )
  }

################################################################################
# 41.4 Latest Simulation Progress
################################################################################

  print_section("12.4 LATEST SIMULATION PROGRESS")

  if (file.exists(progress_path)) {
    progress <- readLines(progress_path, warn = FALSE)
    cat(tail(progress, 20L), sep = "\n")
  } else {
    cat("No simulation progress log found.\n")
  }

################################################################################
# 41.5 Individual Simulation Checkpoints
################################################################################

  print_section("12.5 INDIVIDUAL SIMULATION CHECKPOINTS")
  runs_directory <- file.path(checkpoint_dir, "SimulationRuns")

  if (dir.exists(runs_directory)) {
    run_folders <- list.dirs(runs_directory, recursive = FALSE, full.names = TRUE)
    for (folder in run_folders) {
      candidate_directory <- file.path(folder, "Candidates")
      if (dir.exists(candidate_directory)) {
        candidate_files <- list.files(
          candidate_directory,
          pattern = "\\.rds$",
          full.names = TRUE
        )
        cat("Simulation run:", basename(folder), "\n")
        cat("Saved candidate files:", length(candidate_files), "/ 2880\n")
        cat(
          "Candidate file percentage:",
          round(100 * length(candidate_files) / 2880, 2),
          "%\n"
        )
        if (length(candidate_files) > 0L) {
          cat(
            "Latest candidate modification:",
            format(max(file.info(candidate_files)$mtime)),
            "\n"
          )
          cat(
            "Candidate storage (GB):",
            round(sum(file.info(candidate_files)$size, na.rm = TRUE) / 1024^3, 3),
            "\n\n"
          )
        }
      }
    }
  } else {
    cat("No simulation run directory found.\n")
  }

################################################################################
# 41.6 Unresolved Simulations
################################################################################

  print_section("12.6 UNRESOLVED SIMULATION FAILURES")
  failure_path <- file.path(tables_dir, "09_UnresolvedSimulationModels.csv")

  if (file.exists(failure_path)) {
    failures <- read_result("09_UnresolvedSimulationModels")
    print_result(failures, maximum_rows = 40L)
  } else {
    cat("No unresolved simulation failure file found.\n")
  }

################################################################################
# 41.7 Simulation Summary
################################################################################

  print_section("12.7 COMPLETE MAIN COMPUTATIONAL SUMMARY")
  summary12 <- read_log(completion_path)

  if (!is.null(summary12)) {
    print(t(summary12), quote = FALSE)
    if ("WaitingSeconds" %in% names(summary12)) {
      cat(
        "\nWaiting time for Script 11 (hours):",
        round(summary12$WaitingSeconds / 3600, 3),
        "\n"
      )
    }
    if ("ComputationRuntimeSeconds" %in% names(summary12)) {
      cat(
        "Simulation runtime (hours):",
        round(summary12$ComputationRuntimeSeconds / 3600, 3),
        "\n"
      )
    }
    if ("RuntimeSeconds" %in% names(summary12)) {
      cat(
        "Total runtime including waiting (hours):",
        round(summary12$RuntimeSeconds / 3600, 3),
        "\n"
      )
    }
  } else {
    cat("Main simulation completion record unavailable.\n")
  }

################################################################################
# 41.8 Supplementary Summary
################################################################################

  print_section("12.8 COMPLETE SUPPLEMENTARY COMPUTATIONAL SUMMARY")
  supplementary_summary <- read_log(supplementary_completion)

  if (!is.null(supplementary_summary)) {
    print(t(supplementary_summary), quote = FALSE)
    if ("RuntimeSeconds" %in% names(supplementary_summary)) {
      cat(
        "\nSupplementary runtime (minutes):",
        round(supplementary_summary$RuntimeSeconds / 60, 3),
        "\n"
      )
    }
  } else {
    cat("Supplementary completion record unavailable.\n")
  }

################################################################################
# 41.9 Checkpoint Integrity
################################################################################

  print_section("12.9 CHECKPOINT INTEGRITY")

  if (
    file.exists(checkpoint_path) &&
    !is.null(summary12) &&
    "CheckpointMD5" %in% names(summary12)
  ) {
    actual_hash <- unname(tools::md5sum(checkpoint_path))
    expected_hash <- as.character(summary12$CheckpointMD5)
    cat("Recorded main checkpoint MD5:", expected_hash, "\n")
    cat("Actual main checkpoint MD5:", actual_hash, "\n")
    cat(
      "Main checkpoint checksum validated:",
      identical(tolower(actual_hash), tolower(expected_hash)),
      "\n"
    )
  } else {
    cat("Main checkpoint integrity cannot yet be verified.\n")
  }

  if (
    file.exists(supplementary_path) &&
    !is.null(supplementary_summary) &&
    "SupplementaryResultsMD5" %in% names(supplementary_summary)
  ) {
    supplementary_hash <- unname(tools::md5sum(supplementary_path))
    expected_supplementary_hash <- as.character(
      supplementary_summary$SupplementaryResultsMD5
    )
    cat(
      "\nSupplementary checksum validated:",
      identical(tolower(supplementary_hash), tolower(expected_supplementary_hash)),
      "\n"
    )
  }

################################################################################
# 41.10 Weekly Forecast Inputs
################################################################################

  print_section("12.10 WEEKLY INPUT AND SOURCE VALIDATION")
  source_validation <- read_result("01_SourceCheckpointValidation")
  print_result(source_validation)
  weekly_validation <- read_result("01b_WeeklyInputAudit")
  print_result(weekly_validation)

################################################################################
# 41.11 Predictive Distribution Benchmarks
################################################################################

  print_section("12.11 PREDICTIVE DISTRIBUTION BENCHMARKS")
  benchmarks <- read_result("16b_ExtendedBenchmarkEvaluation")

  if (!is.null(benchmarks)) {
    benchmarks <- benchmarks[order(benchmarks$CRPS), , drop = FALSE]
    print_result(benchmarks)
  }

################################################################################
# 41.12 Benchmark Scores
################################################################################

  print_section("12.12 COMPLETE BENCHMARK SCORE SUMMARY")
  benchmark_scores <- read_result(
    "17_CompleteBenchmarkScoreSummary",
    supplementary = TRUE
  )

  if (!is.null(benchmark_scores)) {
    benchmark_scores <- benchmark_scores[order(benchmark_scores$CRPS), , drop = FALSE]
    print_result(benchmark_scores)
  }

################################################################################
# 41.13 Fixed and Weekly Forecasts
################################################################################

  print_section("12.13 FIXED VERSUS WEEKLY ADAPTIVE FORECASTS")

  compare_benchmarks <- function(data, baseline, alternative, label) {
    if (is.null(data)) {
      return(NULL)
    }
    a <- data[data$Benchmark == baseline, , drop = FALSE]
    b <- data[data$Benchmark == alternative, , drop = FALSE]
    if (nrow(a) != 1L || nrow(b) != 1L) {
      return(NULL)
    }
    metrics <- intersect(
      c(
        "RMSE",
        "MAE",
        "CRPS",
        "QLoss01",
        "QLoss05",
        "QLoss95",
        "QLoss99",
        "IntervalScore95"
      ),
      names(data)
    )
    do.call(
      rbind,
      lapply(
        metrics,
        function(metric) {
          baseline_value <- a[[metric]][1L]
          alternative_value <- b[[metric]][1L]
          data.frame(
            Comparison = label,
            Metric = metric,
            Baseline = baseline_value,
            Alternative = alternative_value,
            Improvement = baseline_value - alternative_value,
            ImprovementPct =
              if (is.finite(baseline_value) && abs(baseline_value) > 1e-12) {
                100 * (baseline_value - alternative_value) / baseline_value
              } else {
                NA_real_
              }
          )
        }
      )
    )
  }

  comparison_data <- if (!is.null(benchmark_scores)) {
    benchmark_scores
  } else {
    benchmarks
  }

  weekly_comparison <- do.call(
    rbind,
    list(
      compare_benchmarks(
        comparison_data,
        "DirectBICFixed",
        "DirectBICAdaptive",
        "Direct"
      ),
      compare_benchmarks(
        comparison_data,
        "IndirectBivariateBICFixed",
        "IndirectBivariateBICAdaptive",
        "Bivariate"
      ),
      compare_benchmarks(
        comparison_data,
        "IndirectMultivariateBICFixed",
        "IndirectMultivariateBICAdaptive",
        "Multivariate"
      )
    )
  )

  print_result(weekly_comparison)
  cat("\nPositive improvements favour weekly estimation.\n")

################################################################################
# 41.14 Direct and Indirect Forecasts
################################################################################

  print_section("12.14 DIRECT VERSUS INDIRECT FORECASTING")

  indirect_comparison <- do.call(
    rbind,
    list(
      compare_benchmarks(
        comparison_data,
        "DirectBICFixed",
        "IndirectBivariateBICFixed",
        "Bivariate_Fixed"
      ),
      compare_benchmarks(
        comparison_data,
        "DirectBICFixed",
        "IndirectMultivariateBICFixed",
        "Multivariate_Fixed"
      ),
      compare_benchmarks(
        comparison_data,
        "DirectBICAdaptive",
        "IndirectBivariateBICAdaptive",
        "Bivariate_Weekly"
      ),
      compare_benchmarks(
        comparison_data,
        "DirectBICAdaptive",
        "IndirectMultivariateBICAdaptive",
        "Multivariate_Weekly"
      )
    )
  )

  print_result(indirect_comparison)
  cat("\nPositive improvements favour indirect forecasting.\n")

################################################################################
# 41.15 Bivariate and Six-Market Forecasts
################################################################################

  print_section("12.15 BIVARIATE VERSUS MULTIVARIATE FORECASTING")

  dimension_comparison <- do.call(
    rbind,
    list(
      compare_benchmarks(
        comparison_data,
        "IndirectMultivariateBICFixed",
        "IndirectBivariateBICFixed",
        "Fixed"
      ),
      compare_benchmarks(
        comparison_data,
        "IndirectMultivariateBICAdaptive",
        "IndirectBivariateBICAdaptive",
        "Weekly"
      )
    )
  )

  print_result(dimension_comparison)
  cat("\nPositive improvements favour bivariate copulas.\n")

################################################################################
# 41.16 Forecast Accuracy by Market
################################################################################

  print_section("12.16 MARKET-SPECIFIC FORECASTING PERFORMANCE")
  market_evaluation <- read_result("17_PreliminaryMarketEvaluation")

  if (!is.null(market_evaluation)) {
    market_evaluation <- market_evaluation[
      order(market_evaluation$Pair, market_evaluation$CRPS), ,
      drop = FALSE
    ]
    print_result(market_evaluation)
  }

################################################################################
# 41.17 Selected GAS and Static Copulas
################################################################################

  print_section("12.17 PRIMARY GAS VERSUS STATIC COPULAS")
  gas_comparison <- read_result(
    "04_PrimaryGAS_StaticComparisonSummary",
    supplementary = TRUE
  )
  print_result(gas_comparison)

################################################################################
# 41.18 Matched GAS and Static Copulas
################################################################################

  print_section("12.18 MATCHED SAME-FAMILY GAS VERSUS STATIC COPULAS")
  same_family <- read_result(
    "09_SameFamilyGASComparisonSummary",
    supplementary = TRUE
  )
  print_result(same_family)

################################################################################
# 41.19 Dependence Model Comparisons
################################################################################

  print_section("12.19 COMPLETE DEPENDENCE MODEL COMPARISONS")
  dependence_comparison <- read_result(
    "12_CompleteDependenceComparisonSummary",
    supplementary = TRUE
  )

  if (!is.null(dependence_comparison)) {
    cat("\nBIC FRAMEWORK - FIXED AND WEEKLY CRPS COMPARISONS\n\n")
    bic_crps <- subset(dependence_comparison, Framework == "BIC" & Metric == "CRPS")
    print_result(
      select_columns(
        bic_crps,
        c(
          "Comparison",
          "Scheme",
          "ComparedModels",
          "BaselineLoss",
          "AlternativeLoss",
          "MeanImprovement",
          "RelativeImprovement",
          "ImprovedModels",
          "DeterioratedModels",
          "TiedModels"
        )
      )
    )
    cat("\nAIC FRAMEWORK - FIXED AND WEEKLY CRPS COMPARISONS\n\n")
    aic_crps <- subset(dependence_comparison, Framework == "AIC" & Metric == "CRPS")
    print_result(aic_crps)
    cat("\nBIC WEEKLY - UPPER AND LOWER TAIL COMPARISONS\n\n")
    weekly_tail <- subset(
      dependence_comparison,
      Framework == "BIC" &
        Scheme == "Adaptive" &
        Metric %in% c("QLoss01", "QLoss05", "QLoss95", "QLoss99")
    )
    print_result(
      select_columns(
        weekly_tail,
        c(
          "Comparison",
          "Metric",
          "ComparedModels",
          "MeanImprovement",
          "RelativeImprovement",
          "ImprovedModels",
          "DeterioratedModels",
          "TiedModels"
        )
      )
    )
  }

################################################################################
# 41.20 Value-at-Risk and Expected Shortfall
################################################################################

  print_section("12.20 VALUE-AT-RISK AND EXPECTED SHORTFALL")
  tail_summary <- read_result("21_PreliminaryTailRiskSummary")

  if (!is.null(tail_summary)) {
    tail_summary$StrictTailFrequencyPct <- 100 * tail_summary$StrictTailFrequency
    tail_summary$WeakTailFrequencyPct <- 100 * tail_summary$WeakTailFrequency
    tail_summary$NominalTailProbabilityPct <-
      100 * tail_summary$NominalTailProbability
    tail_summary$StrictCoverageDeviationPP <-
      tail_summary$StrictTailFrequencyPct - tail_summary$NominalTailProbabilityPct
    for (alpha in c(0.01, 0.05, 0.10, 0.90, 0.95, 0.99)) {
      cat("\nQUANTILE LEVEL:", 100 * alpha, "%\n\n")
      a <- tail_summary[abs(tail_summary$Alpha - alpha) < 1e-10, , drop = FALSE]
      a <- a[order(a$MeanQuantileLoss), , drop = FALSE]
      print_result(
        select_columns(
          a,
          c(
            "Benchmark",
            "MeanQuantileLoss",
            "StrictTailFrequencyPct",
            "WeakTailFrequencyPct",
            "NominalTailProbabilityPct",
            "StrictCoverageDeviationPP",
            "MeanVaR",
            "MeanES"
          )
        )
      )
    }
  }

################################################################################
# 41.21 Prediction Intervals
################################################################################

  print_section("12.21 PREDICTIVE INTERVAL CALIBRATION")
  interval_summary <- read_result(
    "23_PredictiveIntervalScoreSummary",
    supplementary = TRUE
  )

  if (!is.null(interval_summary)) {
    interval_summary <- interval_summary[
      order(interval_summary$NominalCoverage, interval_summary$Rank), ,
      drop = FALSE
    ]
    print_result(interval_summary)
  }

################################################################################
# 41.22 Rankings by Forecast Quantile
################################################################################

  print_section("12.22 QUANTILE-SPECIFIC MODEL RANKINGS")
  quantile_rankings <- read_result(
    "18_QuantileSpecificBenchmarkRankings",
    supplementary = TRUE
  )

  if (!is.null(quantile_rankings)) {
    if ("Rank" %in% names(quantile_rankings)) {
      best_quantiles <- subset(quantile_rankings, Rank <= 3L)
      print_result(best_quantiles)
    } else {
      print_result(quantile_rankings)
    }
  }

################################################################################
# 41.23 Sensitivity to Recovered GAS Forecasts
################################################################################

  print_section("12.23 NUMERICAL GAS RECOVERY SENSITIVITY")
  recovery_scope <- read_result(
    "02a_ActualNumericalRecoveryScope",
    supplementary = TRUE
  )
  print_result(recovery_scope, maximum_rows = 30L)
  gas_recovery <- read_result("25_GASRecoveredModelSensitivity", supplementary = TRUE)

  if (!is.null(gas_recovery)) {
    gas_recovery <- subset(
      gas_recovery,
      Metric %in% c(
        "CRPS",
        "QLoss01",
        "QLoss05",
        "QLoss95",
        "QLoss99",
        "IntervalScore95"
      )
    )
    print_result(gas_recovery)
  }

################################################################################
# 41.24 Monte Carlo Diagnostics
################################################################################

  print_section("12.24 MONTE CARLO NUMERICAL DIAGNOSTICS")
  monte_carlo_flags <- read_result("32_MonteCarloFlagSummary", supplementary = TRUE)
  print_result(monte_carlo_flags)
  monte_carlo_summary <- read_result(
    "30_PrimaryMonteCarloDiagnosticSummary",
    supplementary = TRUE
  )

  print_result(
    select_columns(
      monte_carlo_summary,
      c(
        "Dimension",
        "Type",
        "Pair",
        "Observations",
        "MeanVarianceRatioA",
        "MeanVarianceRatioB",
        "MeanSpreadVarianceRatio",
        "MarginalVarianceFlags",
        "SpreadVarianceFlags",
        "HedgeRatioFlags",
        "FlagFrequency",
        "MeanHedgeRatioDiscrepancy"
      )
    )
  )

################################################################################
# 41.25 Realised Hedging Effectiveness
################################################################################

  print_section("12.25 PRELIMINARY REALIZED HEDGE EFFECTIVENESS")
  hedge_effectiveness <- read_result(
    "34_PreliminaryRealizedHedgeEffectiveness",
    supplementary = TRUE
  )

  if (!is.null(hedge_effectiveness)) {
    hedging_metrics <- intersect(
      c(
        "UnitHedgeEffectiveness",
        "RawHedgeEffectiveness",
        "AdjustedHedgeEffectiveness",
        "ConstrainedHedgeEffectiveness"
      ),
      names(hedge_effectiveness)
    )
    for (metric in hedging_metrics) {
      hedge_effectiveness[[paste0(metric, "Pct")]] <- 100 * hedge_effectiveness[[metric]]
    }
    print_result(
      select_columns(
        hedge_effectiveness,
        c(
          "Dimension",
          "Pair",
          "Observations",
          "UnitHedgeEffectivenessPct",
          "RawHedgeEffectivenessPct",
          "AdjustedHedgeEffectivenessPct",
          "ConstrainedHedgeEffectivenessPct",
          "ModelImpliedRealizedGap"
        )
      )
    )
  }

################################################################################
# 41.26 Hedging Effectiveness by Hour
################################################################################

  print_section("12.26 HOURLY HEDGE EFFECTIVENESS")
  hourly_hedge_summary <- read_result(
    "36_HourlyHedgeEffectivenessSummary",
    supplementary = TRUE
  )
  print_result(hourly_hedge_summary)

################################################################################
# 41.27 Final Source Checks
################################################################################

  print_section("12.27 FINAL SOURCE INTEGRITY")
  final_integrity <- read_result(
    "37_FinalSourceIntegrityValidation",
    supplementary = TRUE
  )
  print_result(final_integrity)

################################################################################
# 41.28 Final Status
################################################################################

  print_section("12.28 FINAL COMPUTATIONAL STATUS")

  if (!is.null(summary12)) {
    cat("Main forecasting completed:", summary12$Completed, "\n")
    cat("Valid simulation models:", summary12$ValidSimulationModels, "/ 2880\n")
    cat("Failed simulation models:", summary12$FailedSimulationModels, "\n")
    cat(
      "Total predictive spread observations:",
      summary12$TotalPredictiveSpreadRecords,
      "/ 1249920\n"
    )
    cat("Simulations per distribution:", summary12$SimulationsPerDistribution, "\n")
    cat(
      "Simulation reproducibility failures:",
      summary12$SimulationReproducibilityFailures,
      "\n"
    )
    cat(
      "Simulation unit validation failures:",
      summary12$SimulationUnitValidationFailures,
      "\n"
    )
    cat(
      "Numerically recovered dependence models:",
      summary12$NumericallyRecoveredDependenceModelsRetained,
      "\n"
    )
  } else {
    cat("MAIN SIMULATION COMPLETION NOT CONFIRMED.\n")
  }

  if (!is.null(supplementary_summary)) {
    cat("\nSupplementary analysis completed:", supplementary_summary$Completed, "\n")
    cat("Primary GAS models:", supplementary_summary$PrimaryGASModels, "\n")
    cat(
      "Matched dependence comparisons:",
      supplementary_summary$MatchedDependenceComparisons,
      "\n"
    )
    cat(
      "Monte Carlo flagged observations:",
      supplementary_summary$MonteCarloFlaggedObservations,
      "\n"
    )
    cat(
      "Monte Carlo flag frequency (%):",
      round(100 * supplementary_summary$MonteCarloFlagFrequency, 4),
      "\n"
    )
    cat(
      "Source checkpoints changed:",
      supplementary_summary$SourceCheckpointsChanged,
      "\n"
    )
  } else {
    cat("SUPPLEMENTARY ANALYSIS COMPLETION NOT CONFIRMED.\n")
  }

  print_section("SCRIPT 12 REVIEW END")
})
