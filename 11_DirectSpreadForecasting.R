################################################################################
# 11 DIRECT SPREAD FORECASTING
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Forecast each area-price spread one day ahead. These direct forecasts
# provide benchmarks for the spreads simulated from joint electricity
# price distributions in Script 12.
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
# Parametric models:
# Retain both ARMAX(1,1)-GARCH(1,1) specifications from Script 04, with
# Student-t and skewed Student-t innovations. The fixed model selected
# by BIC in the estimation sample is the primary direct benchmark.
#
# Forecasting schemes:
# Fixed keeps the estimates from 2024-2025. Adaptive refits each model
# every seven days using the preceding 365 days, starting with the 2025
# sample. If a refit fails, the last admissible fit remains in use.
# Both schemes update the conditional mean and variance daily.
#
# Empirical benchmarks:
# The historical distribution uses the observed spreads for each pair
# and hour in the estimation sample. The mixed distribution updates the
# probability of a zero spread each day. The logit coefficients and the
# empirical distribution of non-zero spreads remain fixed.
#
# Forecast scores:
# Use 20,000 midpoint quantiles to approximate the continuous ranked
# probability score (CRPS) and Expected Shortfall for the parametric
# models. For the empirical benchmarks, use the exact probability weights.
#
# Evaluation:
# Each of the six methods covers 120 series and 310 dates. Retain
# daylight-saving adjustments in the recursions and exclude those hours
# from the primary comparison. This leaves 37,190 observations per method.
#
# Reproducibility:
# Run the file in a fresh R session with rugarch and ggplot2 installed.
# An interrupted run can reuse compatible forecasts. Some weekly fits
# can vary across runs when the hybrid solver uses random restarts.
# To inspect the saved results, run Sections 1.1 and 33 only.
#
# Inputs:
# 02_ProcessedData/electricity_data.rds
# 02_ProcessedData/spreads_clean.rds
# Model and forecast checkpoints for Scripts 02-10 in 06_Checkpoints/
# Completion records for Scripts 02-10 in 07_Logs/
#
# Outputs:
# 04_Results/11_DirectSpreadForecasting_Weekly365/Tables/
# 04_Results/11_DirectSpreadForecasting_Weekly365/Figures/
# 06_Checkpoints/11_DirectSpreadForecasting_Weekly365/ForecastingRuns/
# 06_Checkpoints/11_DirectSpreadForecasting_Weekly365/DirectSpreadForecastingCheckpoint.rds
# 07_Logs/11_DirectSpreadForecasting_Weekly365_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# Start in the project folder or set THESIS_PROJECT_ROOT as in Script 00.
PROJECT_DIR <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())

if (!dir.exists(PROJECT_DIR) && dir.exists("06_Checkpoints")) {
  PROJECT_DIR <- getwd()
}

setwd(PROJECT_DIR)

################################################################################
# 1.2 Protection of Completed Forecasts
################################################################################

# Stop if either the final checkpoint or the completion record exists.
if (
  file.exists(
    "06_Checkpoints/11_DirectSpreadForecasting_Weekly365/DirectSpreadForecastingCheckpoint.rds"
  ) ||
  file.exists("07_Logs/11_DirectSpreadForecasting_Weekly365_Completed.csv")
) {
  stop(
    "Finalized Script 11 results already exist. ",
    "Existing results have been preserved."
  )
}

################################################################################
# 1.3 Packages and Random Seed
################################################################################

cat("\014")
script_started <- Sys.time()
cat("\nSCRIPT 11 | DIRECT SPREAD FORECASTS | WEEKLY365\n")
set.seed(2027, kind = "L'Ecuyer-CMRG")
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

required_packages <- c("rugarch", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages)) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

library(rugarch)
library(ggplot2)

################################################################################
# 1.4 Forecast Settings and Numerical Tolerances
################################################################################

settings <- list(
  Version = "11_DirectSpreadForecasting_Weekly365_V1",
  Seed = 2027L,
  Workers = 4L,
  MidpointQuantiles = 20000L,
  PITEpsilon = 1e-12,
  ZeroTolerance = 1e-8,
  RootTolerance = 1e-6,
  AbsoluteTolerance = 1e-5,
  RelativeTolerance = 1e-6,
  SignificanceLevel = 0.05,
  QuantileLevels = c(0.01, 0.025, 0.05, 0.10, 0.50, 0.90, 0.95, 0.975, 0.99),
  TailLevels = c(0.01, 0.05, 0.10),
  AllowAdaptiveFallback = TRUE,
  RefitFrequency = "Weekly",
  RefitDays = 7L,
  WindowDays = 365L,
  ForecastHorizon = 1L,
  EstimationWindow = "Rolling",
  ReestimateConvergenceModels = FALSE,
  UpdateEmpiricalSupport = FALSE
)

################################################################################
# 1.5 Bidding Zones, Delivery Hours and Sample Periods
################################################################################

zones <- c("DK1", "DK2", "BE", "NL", "FR")
reference_zone <- "DE"
hours <- 1:24
distributions <- c("std", "sstd")
schemes <- c("Fixed", "Adaptive")
estimation_dates <- seq.Date(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
forecast_dates <- seq.Date(as.Date("2026-01-01"), as.Date("2026-11-06"), by = "day")
all_dates <- c(estimation_dates, forecast_dates)
n_train <- length(estimation_dates)
n_test <- length(forecast_dates)

################################################################################
# 1.6 Weekly Forecast Blocks
################################################################################

block_id <- 1L + (seq_len(n_test) - 1L) %/% settings$RefitDays
week_starts <- forecast_dates[!duplicated(block_id)]
weekly_blocks <- split(n_train + seq_len(n_test), block_id)
names(weekly_blocks) <- as.character(week_starts)
n_blocks <- length(weekly_blocks)

weekly_schedule <- data.frame(
  Block = seq_len(n_blocks),
  Week = names(weekly_blocks),
  ForecastStart = week_starts,
  ForecastEnd = forecast_dates[!duplicated(block_id, fromLast = TRUE)],
  ForecastObservations = unname(lengths(weekly_blocks)),
  EstimationStart = week_starts - settings$WindowDays,
  EstimationEnd = week_starts - 1L,
  EstimationObservations = settings$WindowDays
)

stopifnot(
  n_train == 731L,
  n_test == 310L,
  length(all_dates) == 1041L,
  n_blocks == 45L,
  all(diff(as.integer(all_dates)) == 1L),
  all(lengths(weekly_blocks) == c(rep(7L, 44L), 2L)),
  weekly_schedule$EstimationStart[1L] == as.Date("2025-01-01"),
  identical(unlist(weekly_blocks, use.names = FALSE), n_train + seq_len(n_test))
)

################################################################################
# 1.7 Project Folders
################################################################################

out <- "04_Results/11_DirectSpreadForecasting_Weekly365"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")
cpdir <- "06_Checkpoints/11_DirectSpreadForecasting_Weekly365"
runs_dir <- file.path(cpdir, "ForecastingRuns")

checkpoint_path <- file.path(cpdir, "DirectSpreadForecastingCheckpoint.rds")
completion <- "07_Logs/11_DirectSpreadForecasting_Weekly365_Completed.csv"

for (d in c(out, tab, fig, cpdir, runs_dir, dirname(completion))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d))
}

################################################################################
# 1.8 Tables and Checkpoints
################################################################################

md5 <- function(path) {
  stopifnot(all(file.exists(path)))
  result <- unname(tools::md5sum(path))
  stopifnot(!anyNA(result))
  result
}

combine_rows <- function(x) {
  label <- deparse(substitute(x))[1L]
  x <- Filter(
    function(a) {
      is.data.frame(a) && nrow(a) > 0L
    },
    x
  )
  if (!length(x)) {
    return(data.frame())
  }

  # Check the column names before combining records.
  template <- names(x[[1L]])
  for (i in seq_along(x)) {
    fields <- names(x[[i]])
    if (anyDuplicated(fields) || !setequal(fields, template)) {
      stop(
        "Incompatible columns in ", label,
        " at table ", i,
        ". Missing: ", paste(setdiff(template, fields), collapse = ", "),
        ". Extra: ", paste(setdiff(fields, template), collapse = ", ")
      )
    }
  }
  result <- do.call(rbind, unname(x))
  rownames(result) <- NULL
  result
}

write_table <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

save_new <- function(x, path) {
  stopifnot(!file.exists(path))
  tmp <- tempfile(tmpdir = dirname(path), fileext = ".tmp")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(x, tmp)
  stopifnot(file.rename(tmp, path))
  invisible(path)
}

read_safe <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

################################################################################
# 1.9 Dates, Probabilities and Numerical Comparisons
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
  if (
    length(x) != length(y) ||
    !length(x) ||
    any(!is.finite(x)) ||
    any(!is.finite(y))
  ) {
    stop(label, ": invalid comparison inputs.")
  }
  tolerance <- settings$AbsoluteTolerance +
    settings$RelativeTolerance * pmax(abs(x), abs(y))
  if (any(abs(x - y) > tolerance)) {
    stop(label, " failed. Maximum error: ", format(max(abs(x - y)), digits = 12))
  }
  invisible(TRUE)
}

clip_probability <- function(x) {
  stopifnot(all(is.finite(x)), all(x >= 0 & x <= 1))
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

announce <- function(x) {
  cat("\n", x, "\n", sep = "")
  flush.console()
}


################################################################################
# 2. INPUT DATA AND CHECKPOINTS
################################################################################

################################################################################
# 2.1 Processed Data and Model Files
################################################################################

source_paths <- c(
  Data = "02_ProcessedData/electricity_data.rds",
  Spreads = "02_ProcessedData/spreads_clean.rds",
  MarginalEstimation =
    "06_Checkpoints/02_MarginalModels/Windows_2027_fixed_seed/MarginalEstimationCheckpoint.rds",
  MarginalDiagnostics =
    "06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds",
  Direct = "06_Checkpoints/04_DirectSpreadModels/DirectSpreadCheckpoint.rds",
  Convergence = "06_Checkpoints/04_DirectSpreadModels/PriceConvergenceCheckpoint.rds",
  MixedFunctions =
    "06_Checkpoints/04_DirectSpreadModels/MixedDistributionFunctions.rds",
  Static =
    "06_Checkpoints/05_StaticBivariateCopulas/StaticBivariateCopulaCheckpoint.rds",
  Dynamic =
    "06_Checkpoints/06_DynamicBivariateCopulas/DynamicBivariateCopulaCheckpoint.rds",
  Multivariate =
    "06_Checkpoints/07_StaticMultivariateCopulas/StaticMultivariateCopulaCheckpoint.rds",
  DependenceDiagnostics =
    "06_Checkpoints/08_DependenceDiagnostics/DependenceDiagnosticsCheckpoint.rds",
  MarginalForecasting =
    "06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds",
  DependenceForecasting =
    "06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingCheckpoint.rds"
)

stopifnot(all(file.exists(source_paths)))
source_hashes <- setNames(md5(source_paths), names(source_paths))

################################################################################
# 2.2 Completion Records
################################################################################

source_logs <- c(
  MarginalEstimation = "07_Logs/02_MarginalModels_Completed.csv",
  MarginalDiagnostics = "07_Logs/03_MarginalDiagnostics_Completed.csv",
  Direct = "07_Logs/04_DirectSpreadModels_Completed.csv",
  Static = "07_Logs/05_StaticBivariateCopulas_Completed.csv",
  Dynamic = "07_Logs/06_DynamicBivariateCopulas_Completed.csv",
  Multivariate = "07_Logs/07_StaticMultivariateCopulas_Completed.csv",
  DependenceDiagnostics = "07_Logs/08_DependenceDiagnostics_Completed.csv",
  MarginalForecasting = "07_Logs/09_MarginalForecasting_Weekly365_Completed.csv",
  DependenceForecasting = "07_Logs/10_DependenceForecasting_Weekly365_Completed.csv"
)

stopifnot(all(file.exists(source_logs)))
provenance <- list()
log_audit <- list()

check_hash <- function(nm, expected, origin) {
  expected <- trimws(as.character(expected))
  stopifnot(
    length(expected) == 1L,
    !is.na(expected),
    grepl("^[A-Fa-f0-9]{32}$", expected)
  )
  if (!identical(tolower(expected), tolower(source_hashes[[nm]]))) {
    stop("Historical checksum mismatch: ", nm, " | ", origin)
  }
  data.frame(
    Source = nm,
    Origin = origin,
    RecordedMD5 = expected,
    ActualMD5 = source_hashes[[nm]],
    Valid = TRUE
  )
}

for (nm in names(source_logs)) {
  a <- read.csv(source_logs[[nm]], stringsAsFactors = FALSE)
  stopifnot(nrow(a) == 1L, isTRUE(a$Completed))
  fields <- intersect(
    c("CheckpointMD5", "CheckpointHash", "FinalCheckpointMD5"),
    names(a)
  )
  for (field in fields) {
    provenance[[length(provenance) + 1L]] <-
      check_hash(nm, a[[field]], paste("Completion log:", field))
  }
  log_audit[[nm]] <- data.frame(
    Source = nm,
    Completed = TRUE,
    ChecksumAvailable = length(fields) > 0L,
    ActualMD5 = source_hashes[[nm]]
  )
  cat(
    nm,
    "| Completed: TRUE",
    "| Log checksum:",
    if (length(fields)) "PASSED" else "Not recorded",
    "\n"
  )
}

################################################################################
# 2.3 Estimates and Forecasts from Earlier Scripts
################################################################################

direct <- readRDS(source_paths[["Direct"]])
convergence_cp <- readRDS(source_paths[["Convergence"]])
marginal_forecast <- readRDS(source_paths[["MarginalForecasting"]])
dependence_forecast <- readRDS(source_paths[["DependenceForecasting"]])
electricity <- readRDS(source_paths[["Data"]])
spreads <- readRDS(source_paths[["Spreads"]])

stopifnot(
  isTRUE(direct$EstimationCompleted),
  isTRUE(direct$BothDistributionsRetained),
  isTRUE(direct$FinalRefinementCompleted),
  isTRUE(direct$NestedLikelihoodValidated),
  isTRUE(convergence_cp$EstimationCompleted),
  isTRUE(marginal_forecast$ForecastingCompleted),
  isTRUE(marginal_forecast$TemporalAuditCompleted),
  isTRUE(dependence_forecast$DependenceForecastingCompleted),
  isTRUE(dependence_forecast$NumericalValidationCompleted),
  isTRUE(dependence_forecast$TemporalValidationCompleted),
  isTRUE(dependence_forecast$SimulationInputsCompleted),
  length(direct$Inputs) == 120L,
  length(direct$Fits) == 240L,
  length(direct$Empirical) == 120L,
  length(convergence_cp$Fits) == 5L,
  nrow(direct$Estimation) == 240L,
  all(direct$Estimation$Valid),
  nrow(marginal_forecast$Forecasts) == 178560L,
  nrow(dependence_forecast$RouteMap) == 4800L,
  nrow(dependence_forecast$ForecastResults) == 2880L,
  all(dependence_forecast$ForecastResults$Valid),
  dates_equal(marginal_forecast$ForecastDates, forecast_dates),
  dates_equal(dependence_forecast$ForecastDates, forecast_dates)
)

################################################################################
# 2.4 Weekly Forecast Schedule in Scripts 09 and 10
################################################################################

stopifnot(
  identical(marginal_forecast$Settings$EstimationWindow, "Rolling"),
  identical(marginal_forecast$Settings$RefitFrequency, "Weekly"),
  isTRUE(marginal_forecast$Settings$WindowDays == settings$WindowDays),
  isTRUE(marginal_forecast$Settings$RefitDays == settings$RefitDays),
  isTRUE(marginal_forecast$Settings$ForecastHorizon == 1L),
  isTRUE(dependence_forecast$Settings$MarginalWindowDays == settings$WindowDays),
  isTRUE(dependence_forecast$Settings$MarginalRefitDays == settings$RefitDays),
  identical(dependence_forecast$MarginalForecastingCheckpointMD5,
            source_hashes[["MarginalForecasting"]]),
  identical(dependence_forecast$WeeklySchedule, marginal_forecast$WeeklySchedule),
  identical(marginal_forecast$WeeklySchedule, weekly_schedule)
)

################################################################################
# 2.5 Source File Checksums
################################################################################

for (nm in names(dependence_forecast$SourceMD5)) {
  if (nm %in% names(source_paths)) {
    provenance[[length(provenance) + 1L]] <-
      check_hash(
        nm,
        dependence_forecast$SourceMD5[[nm]],
        "Script 10 source provenance"
      )
  }
}

for (nm in names(marginal_forecast$SourceMD5)) {
  if (nm %in% names(source_paths)) {
    provenance[[length(provenance) + 1L]] <-
      check_hash(nm, marginal_forecast$SourceMD5[[nm]], "Script 09 source provenance")
  }
}

provenance[[length(provenance) + 1L]] <-
  check_hash(
    "Direct",
    convergence_cp$DirectCheckpointMD5,
    "Price convergence checkpoint"
  )
direct_log <- read.csv(source_logs[["Direct"]], stringsAsFactors = FALSE)
# Check the convergence and mixture files when Script 04 recorded their hashes.
additional_checksum_fields <- list(
  Convergence = c(
    "ConvergenceCheckpointMD5",
    "PriceConvergenceCheckpointMD5",
    "ConvergenceMD5"
  ),
  MixedFunctions = c("MixedFunctionsMD5", "MixedDistributionFunctionsMD5")
)

for (nm in names(additional_checksum_fields)) {
  fields <- intersect(additional_checksum_fields[[nm]], names(direct_log))
  for (field in fields) {
    provenance[[length(provenance) + 1L]] <-
      check_hash(nm, direct_log[[field]], paste("Script 04 completion log:", field))
  }
}

provenance_validation <- combine_rows(provenance)
source_validation <- data.frame(
  Source = names(source_paths),
  MD5 = unname(source_hashes),
  HistoricalChecksumValidated = names(source_paths) %in% provenance_validation$Source
)
required_historical_sources <- setdiff(
  names(source_paths),
  c("Convergence", "MixedFunctions")
)
stopifnot(
  all(provenance_validation$Valid),
  all(required_historical_sources %in% provenance_validation$Source)
)
write_table(combine_rows(log_audit), "01_SourceCompletionValidation")
write_table(source_validation, "02_SourceChecksumValidation")
write_table(provenance_validation, "03_HistoricalSourceProvenance")
print(source_validation, row.names = FALSE)
rm(dependence_forecast, marginal_forecast)
invisible(gc())

announce("Source checkpoint validation: PASSED")


################################################################################
# 3. HOURLY SPREAD SERIES
################################################################################

################################################################################
# 3.1 Delivery Dates and Market Pairs
################################################################################

electricity$Date <- as.Date(electricity$Date)
spreads$Date <- as.Date(spreads$Date)
electricity$PH <- as.integer(sub("^PH", "", as.character(electricity$PH)))
spreads$PH <- as.integer(sub("^PH", "", as.character(spreads$PH)))
stopifnot(
  !anyDuplicated(electricity[c("Date", "PH")]),
  !anyDuplicated(spreads[c("Pair", "Date", "PH")]),
  nrow(electricity) == 24984L,
  nrow(spreads) == 124920L
)
pair_ids <- names(direct$Inputs)
stopifnot(length(pair_ids) == 120L, !anyDuplicated(pair_ids))
forecast_inputs <- setNames(vector("list", length(pair_ids)), pair_ids)
input_audit <- list()

################################################################################
# 3.2 Spreads and Regressors from Script 04
################################################################################

for (id in pair_ids) {
  original <- direct$Inputs[[id]]
  zone <- as.character(original$Zone)
  if (!length(zone)) {
    zone <- sub("-DE$", "", original$Pair)
  }
  ph <- as.integer(original$PH)
  pair <- as.character(original$Pair)
  stopifnot(
    zone %in% zones,
    ph %in% hours,
    pair == paste0(zone, "-DE")
  )
  d <- spreads[spreads$Pair == pair & spreads$PH == ph, , drop = FALSE]
  d <- d[match(all_dates, d$Date), , drop = FALSE]
  e <- electricity[electricity$PH == ph, , drop = FALSE]
  e <- e[match(all_dates, e$Date), , drop = FALSE]
  stopifnot(
    dates_equal(d$Date, all_dates),
    dates_equal(e$Date, all_dates),
    all(as.Date(e$AuctionDate) == all_dates - 1L),
    !anyNA(d$DSTAdjusted),
    !anyNA(d$BacktestEligible)
  )
  y <- as.numeric(d$Spread)
  y_raw <- as.numeric(e[[zone]] - e$DE)
  eligible <- as.logical(d$BacktestEligible) & !as.logical(d$DSTAdjusted)
  stopifnot(
    all(is.finite(y)),
    all(is.finite(y_raw)),
    max(abs(y - y_raw)) <= settings$ZeroTolerance,
    all((y == 0) == as.logical(d$Converged))
  )

  # Reconstruct the regressors used to fit each spread in Script 04.
  day <- as.integer(format(d$Date, "%u"))
  X <- data.frame(DOW2 = as.integer(day == 2L))
  for (j in 3:7) {
    X[[paste0("DOW", j)]] <- as.integer(day == j)
  }
  X$AnnualSin <- sin(2 * pi * as.numeric(d$Date) / 365.25)
  X$AnnualCos <- cos(2 * pi * as.numeric(d$Date) / 365.25)
  X$PostFlowBased <- as.numeric(e$PostFlowBased)
  X$Post15min <- as.numeric(e$Post15min)
  X$RL_Diff <- (e[[paste0(zone, "_RL")]] - e$DE_RL) / 1000
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  train <- seq_len(n_train)
  stopifnot(
    all(is.finite(X)),
    ncol(X) == 11L,
    identical(colnames(X), colnames(original$X)),
    dates_equal(original$Date, estimation_dates),
    max_error(y[train], original$Spread) <= settings$ZeroTolerance,
    max_error(X[train, , drop = FALSE], original$X) <= settings$ZeroTolerance,
    identical(eligible[train], as.logical(original$Eligible))
  )
  emp <- direct$Empirical[[id]]
  historical <- y[train][eligible[train]]
  stopifnot(
    length(emp$All) == length(historical),
    length(emp$Nonzero) == sum(historical != 0),
    max_error(sort(emp$All), sort(historical)) <= settings$ZeroTolerance,
    max_error(
      sort(emp$Nonzero),
      sort(historical[historical != 0])
    ) <= settings$ZeroTolerance,
    abs(emp$ZeroFrequency - mean(historical == 0)) <= 1e-12
  )
  forecast_inputs[[id]] <- list(
    PairID = id,
    Pair = pair,
    Zone = zone,
    ReferenceZone = reference_zone,
    PH = ph,
    Date = all_dates,
    AuctionDate = as.Date(e$AuctionDate),
    Spread = y,
    SpreadRaw = y_raw,
    X = X,
    Eligible = eligible,
    StartIndex = 1L,
    OmittedConstants = "",
    DSTAdjusted = as.logical(d$DSTAdjusted)
  )
  input_audit[[id]] <- data.frame(
    PairID = id,
    Pair = pair,
    PH = ph,
    InSampleObservations = n_train,
    OutOfSampleObservations = n_test,
    HistoricalEligibleObservations = sum(eligible[train]),
    ForecastEligibleObservations = sum(eligible[n_train + seq_len(n_test)]),
    MaximumSpreadReconstructionError = max_error(y[train], original$Spread),
    MaximumRegressorReconstructionError =
      max_error(X[train, , drop = FALSE], original$X),
    HistoricalZeroFrequency = emp$ZeroFrequency,
    Valid = TRUE
  )
}

################################################################################
# 3.3 Input Checks
################################################################################

input_audit <- combine_rows(input_audit)
stopifnot(
  nrow(input_audit) == 120L,
  all(input_audit$Valid),
  sum(input_audit$HistoricalEligibleObservations) == 87700L,
  sum(input_audit$OutOfSampleObservations) == 37200L
)
write_table(input_audit, "04_DirectSpreadInputValidation")

announce("Complete pair-hour input reconstruction: PASSED")


################################################################################
# 4. DIRECT SPREAD MODELS
################################################################################

################################################################################
# 4.1 Fitted Distributions
################################################################################

original_fits <- direct$Fits
empirical_distributions <- direct$Empirical
original_estimation <- direct$Estimation
stopifnot(
  all(c("PairID", "Distribution", "BIC", "Valid") %in% names(original_estimation))
)
original_estimation$ModelID <- paste(
  original_estimation$PairID,
  original_estimation$Distribution,
  sep = "_"
)
stopifnot(
  !anyDuplicated(original_estimation$ModelID),
  setequal(names(original_fits), original_estimation$ModelID),
  all(is.finite(original_estimation$BIC))
)

################################################################################
# 4.2 Original BIC Selection
################################################################################

# Keep the original BIC choice throughout the forecast period.
bic_selection <- combine_rows(
  lapply(
    pair_ids,
    function(id) {
      a <- original_estimation[original_estimation$PairID == id, , drop = FALSE]
      stopifnot(nrow(a) == 2L, setequal(a$Distribution, distributions))
      a <- a[order(a$BIC, match(a$Distribution, distributions)), , drop = FALSE]
      data.frame(
        PairID = id,
        SelectedModelID = a$ModelID[1L],
        SelectedDistribution = a$Distribution[1L],
        SelectedBIC = a$BIC[1L],
        AlternativeBIC = a$BIC[2L],
        BICGap = a$BIC[2L] - a$BIC[1L]
      )
    }
  )
)

stopifnot(nrow(bic_selection) == 120L)
write_table(bic_selection, "05_OriginalDirectBICSelection")
print(table(bic_selection$SelectedDistribution))

################################################################################
# 4.3 Model Admissibility
################################################################################

validate_direct_fit <- function(fit, distribution, n) {
  tryCatch({
    stopifnot(
      inherits(fit, "uGARCHfit"),
      fit@fit$convergence == 0L,
      fit@model$modeldesc$distribution == distribution
    )
    p <- coef(fit)
    required <- c("mu", "ar1", "ma1", "omega", "alpha1", "beta1", "shape")
    stopifnot(
      all(required %in% names(p)),
      all(is.finite(p)),
      is.finite(as.numeric(likelihood(fit))),
      abs(p["ar1"]) < 1 - settings$RootTolerance,
      abs(p["ma1"]) < 1 - settings$RootTolerance,
      p["omega"] > 0,
      p["alpha1"] >= 0,
      p["beta1"] >= 0,
      p["alpha1"] + p["beta1"] < 1,
      p["shape"] > 2,
      length(sigma(fit)) == n,
      all(is.finite(sigma(fit))),
      all(sigma(fit) > 0)
    )
    if (distribution == "sstd") {
      stopifnot(
        "skew" %in% names(p),
        is.finite(p["skew"]),
        p["skew"] > 0
      )
    }
    list(Valid = TRUE, Reason = "Admissible")
  },
  error = function(e) {
    list(Valid = FALSE, Reason = conditionMessage(e))
  })
}

################################################################################
# 4.4 Fit Checks
################################################################################

original_fit_audit <- list()

for (id in names(original_fits)) {
  fit <- original_fits[[id]]
  row <- original_estimation[original_estimation$ModelID == id, , drop = FALSE]
  input <- forecast_inputs[[row$PairID]]
  v <- validate_direct_fit(fit, as.character(row$Distribution), n_train)
  if (!v$Valid) {
    stop("Original direct model failed validation: ", id, " | ", v$Reason)
  }
  fitted_y <- as.numeric(fit@model$modeldata$data)
  fitted_X <- as.matrix(fit@model$modeldata$mexdata)
  stopifnot(
    length(fitted_y) == n_train,
    nrow(fitted_X) == n_train,
    ncol(fitted_X) == ncol(input$X),
    max_error(fitted_y, input$Spread[seq_len(n_train)]) <= settings$ZeroTolerance,
    max_error(
      fitted_X,
      input$X[seq_len(n_train), , drop = FALSE]
    ) <= settings$ZeroTolerance
  )
  original_fit_audit[[id]] <- data.frame(
    ModelID = id,
    PairID = row$PairID,
    Distribution = row$Distribution,
    OriginalLogLikelihood = as.numeric(likelihood(fit)),
    Persistence = as.numeric(persistence(fit)),
    Shape = unname(coef(fit)["shape"]),
    Skew = if (row$Distribution == "sstd") {
      unname(coef(fit)["skew"])
    } else {
      1
    },
    Valid = TRUE
  )
}

original_fit_audit <- combine_rows(original_fit_audit)
stopifnot(nrow(original_fit_audit) == 240L, all(original_fit_audit$Valid))
write_table(original_fit_audit, "06_OriginalDirectModelValidation")

announce("Original direct model recovery: PASSED")


################################################################################
# 5. FORECASTING GRID
################################################################################

################################################################################
# 5.1 Fixed and Weekly Parametric Models
################################################################################

parametric_grid <- combine_rows(
  lapply(
    schemes,
    function(scheme) {
      combine_rows(
        lapply(
          pair_ids,
          function(id) {
            d <- forecast_inputs[[id]]
            data.frame(
              PairID = id,
              Pair = d$Pair,
              Zone = d$Zone,
              PH = d$PH,
              ModelID = paste(id, distributions, sep = "_"),
              Distribution = distributions,
              Scheme = scheme,
              Strategy = paste("Direct", distributions, scheme, sep = "_"),
              Type = "Parametric"
            )
          }
        )
      )
    }
  )
)

################################################################################
# 5.2 Historical and Mixed Distributions
################################################################################

empirical_grid <- combine_rows(
  lapply(
    pair_ids,
    function(id) {
      d <- forecast_inputs[[id]]
      data.frame(
        PairID = id,
        Pair = d$Pair,
        Zone = d$Zone,
        PH = d$PH,
        ModelID = paste(id, c("Empirical", "Mixed"), sep = "_"),
        Distribution = c("Empirical", "Mixed"),
        Scheme = "Fixed",
        Strategy = c("HistoricalEmpirical", "MixedConvergence"),
        Type = "Empirical"
      )
    }
  )
)

################################################################################
# 5.3 Benchmark Labels and Refit Counts
################################################################################

forecast_grid <- rbind(parametric_grid, empirical_grid)
forecast_grid$ForecastID <- paste(
  forecast_grid$ModelID,
  forecast_grid$Scheme,
  sep = "__"
)
selected_ids <- bic_selection$SelectedModelID
forecast_grid$SelectedBIC <- with(
  forecast_grid,
  Type == "Parametric" & ModelID %in% selected_ids
)
forecast_grid$PrimaryParametric <- with(
  forecast_grid,
  SelectedBIC & Scheme == "Fixed"
)
forecast_grid$PrimaryAdaptiveParametric <- with(
  forecast_grid,
  SelectedBIC & Scheme == "Adaptive"
)
stopifnot(
  nrow(forecast_grid) == 720L,
  !anyDuplicated(forecast_grid$ForecastID),
  sum(forecast_grid$Type == "Parametric") == 480L,
  sum(forecast_grid$Scheme == "Adaptive") == 240L,
  sum(forecast_grid$PrimaryParametric) == 120L,
  sum(forecast_grid$PrimaryAdaptiveParametric) == 120L
)
scheduled_refits <- sum(forecast_grid$Scheme == "Adaptive") * n_blocks
stopifnot(scheduled_refits == 10800L)
write_table(forecast_grid, "07_DirectSpreadForecastGrid")
write_table(weekly_schedule, "08_WeeklyDirectEstimationSchedule")

announce("Forecasting grid constructed: 720 routes.")


################################################################################
# 6. PRICE CONVERGENCE
################################################################################

################################################################################
# 6.1 Regressors for the Probability of a Zero Spread
################################################################################

convergence_fits <- convergence_cp$Fits
stopifnot(
  length(convergence_fits) == 5L,
  all(vapply(convergence_fits, inherits, logical(1), what = "glm"))
)

make_convergence_data <- function(input) {
  lag_spread <- c(NA_real_, head(input$Spread, -1L))
  data.frame(
    PairID = input$PairID,
    Pair = input$Pair,
    PH = input$PH,
    Date = input$Date,
    Zero = as.integer(input$Spread == 0),
    Hour = factor(rep(input$PH, length(input$Date)), levels = 1:24),
    LagZero = as.integer(lag_spread == 0),
    LagSpread = lag_spread / 100,
    LagAbsSpread = log1p(abs(lag_spread)),
    input$X,
    Eligible = input$Eligible
  )
}

convergence_inputs <- lapply(forecast_inputs, make_convergence_data)

################################################################################
# 6.2 In-Sample Logit Fits
################################################################################

convergence_training <- combine_rows(
  lapply(
    convergence_inputs,
    function(a) {
      subset(a, Date <= max(estimation_dates) & Eligible & !is.na(LagZero))
    }
  )
)

stopifnot(
  nrow(convergence_training) == 87580L,
  sum(convergence_training$Zero) == 22291L
)
convergence_reconstruction <- list()

for (pair in unique(convergence_training$Pair)) {
  fit <- convergence_fits[[pair]]
  stopifnot(
    inherits(fit, "glm"),
    isTRUE(fit$converged),
    fit$family$family == "binomial",
    fit$family$link == "logit",
    all(is.finite(coef(fit)))
  )
  a <- convergence_training[convergence_training$Pair == pair, , drop = FALSE]

  # Recreate the logit design with the factor levels used in Script 04.
  X <- model.matrix(
    delete.response(terms(fit)),
    data = a,
    contrasts.arg = fit$contrasts,
    xlev = fit$xlevels
  )
  p <- plogis(as.numeric(X[, names(coef(fit)), drop = FALSE] %*% coef(fit)))
  ref <- as.numeric(predict(fit, newdata = a, type = "response"))
  assert_equal(p, ref, "Convergence probability reconstruction")
  p_safe <- clip_probability(p)
  ll <- sum(a$Zero * log(p_safe) + (1 - a$Zero) * log1p(-p_safe))
  original_ll <- as.numeric(logLik(fit))
  assert_equal(ll, original_ll, "Original logistic likelihood")
  stopifnot(nrow(a) == nobs(fit))
  convergence_reconstruction[[pair]] <-
    data.frame(
      Pair = pair,
      Observations = nrow(a),
      ZeroEvents = sum(a$Zero),
      OriginalLogLikelihood = original_ll,
      ReconstructedLogLikelihood = ll,
      LikelihoodError = abs(ll - original_ll),
      MaximumProbabilityError = max_error(p, ref),
      Valid = TRUE
    )
}

convergence_reconstruction <- combine_rows(convergence_reconstruction)
write_table(convergence_reconstruction, "09_ConvergenceModelReconstruction")

announce("Original price convergence models reconstructed.")

################################################################################
# 6.3 One-Day-Ahead Convergence Probabilities
################################################################################

convergence_forecasts <- list()

for (id in pair_ids) {
  d <- forecast_inputs[[id]]
  a <- convergence_inputs[[id]]
  target <- n_train + seq_len(n_test)
  newdata <- a[target, , drop = FALSE]
  fit <- convergence_fits[[d$Pair]]
  stopifnot(
    dates_equal(newdata$Date, forecast_dates),
    max_error(newdata$LagSpread, d$Spread[target - 1L] / 100) <= 1e-12,
    all(newdata$LagZero == as.integer(d$Spread[target - 1L] == 0))
  )
  probability <- as.numeric(predict(fit, newdata = newdata, type = "response"))
  stopifnot(
    length(probability) == n_test,
    all(is.finite(probability)),
    all(probability >= 0 & probability <= 1)
  )

  # Changing the current outcome should leave its forecast unchanged.
  altered <- newdata
  altered$Zero <- 1L - altered$Zero
  perturbed <- as.numeric(predict(fit, newdata = altered, type = "response"))
  assert_equal(probability, perturbed, "Convergence target-response perturbation")
  historical_probability <- empirical_distributions[[id]]$ZeroFrequency
  actual <- as.integer(d$Spread[target] == 0)
  p <- clip_probability(probability)
  hp <- clip_probability(historical_probability)
  convergence_forecasts[[id]] <- data.frame(
    PairID = id,
    Pair = d$Pair,
    Zone = d$Zone,
    PH = d$PH,
    Date = forecast_dates,
    ForecastOrigin = forecast_dates - 1L,
    StateInformationEnd = forecast_dates - 1L,
    EstimationEnd = max(estimation_dates),
    RealizedSpread = d$Spread[target],
    RealizedZero = actual,
    Probability = probability,
    HistoricalProbability = historical_probability,
    BrierScore = (actual - probability)^2,
    HistoricalBrierScore = (actual - historical_probability)^2,
    LogLoss = -(actual * log(p) + (1 - actual) * log1p(-p)),
    HistoricalLogLoss = -(actual * log(hp) + (1 - actual) * log1p(-hp)),
    ProbabilityClippedForLogScore = probability != p,
    HistoricalProbabilityClippedForLogScore = historical_probability != hp,
    TargetPerturbationError = max_error(probability, perturbed),
    DSTAdjusted = d$DSTAdjusted[target],
    BacktestEligible = d$Eligible[target],
    Valid = TRUE
  )
}

zero_forecasts <- combine_rows(convergence_forecasts)
stopifnot(
  nrow(zero_forecasts) == 37200L,
  all(zero_forecasts$Valid),
  !anyDuplicated(zero_forecasts[c("PairID", "Date")])
)
write_table(zero_forecasts, "10_OutOfSampleConvergenceProbabilities")

announce("Convergence probability forecasting: PASSED")


################################################################################
# 7. WEIGHTED EMPIRICAL DISTRIBUTIONS
################################################################################

################################################################################
# 7.1 Support Points and Probability Masses
################################################################################

# Combine the weights of repeated values, including zero.
make_distribution <- function(values, weights = NULL) {
  values <- as.numeric(values)
  if (is.null(weights)) {
    weights <- rep(1 / length(values), length(values))
  }
  weights <- as.numeric(weights)
  stopifnot(
    length(values) > 0L,
    length(values) == length(weights),
    all(is.finite(values)),
    all(is.finite(weights)),
    all(weights >= 0),
    sum(weights) > 0
  )
  positive <- weights > 0
  values <- values[positive]
  weights <- weights[positive]
  o <- order(values)
  values <- values[o]
  weights <- weights[o]
  group <- cumsum(c(TRUE, diff(values) != 0))
  support <- values[!duplicated(group)]
  mass <- as.numeric(rowsum(weights, group, reorder = FALSE))
  mass <- mass / sum(mass)
  cumulative <- cumsum(mass)
  cumulative[length(cumulative)] <- 1
  mean_value <- sum(support * mass)
  variance <- sum(mass * (support - mean_value)^2)

  # Half the expected distance between two independent draws enters the CRPS.
  pairwise_term <- sum(mass * support * (2 * cumulative - mass - 1))
  stopifnot(
    all(diff(support) > 0),
    all(mass > 0),
    abs(sum(mass) - 1) <= 1e-12,
    variance >= 0,
    pairwise_term >= -1e-8
  )
  list(
    Support = support,
    Mass = mass,
    Cumulative = cumulative,
    Mean = mean_value,
    Variance = variance,
    PairwiseTerm = max(0, pairwise_term),
    ZeroProbability = sum(mass[support == 0])
  )
}

################################################################################
# 7.2 Weighted Quantiles
################################################################################

weighted_quantile <- function(d, probabilities) {
  stopifnot(all(probabilities >= 0 & probabilities <= 1))
  vapply(
    probabilities,
    function(p) {
      if (p <= 0) {
        return(d$Support[1L])
      }
      if (p >= 1) {
        return(tail(d$Support, 1L))
      }
      index <- which(d$Cumulative >= p)[1L]
      d$Support[index]
    },
    numeric(1)
  )
}

################################################################################
# 7.3 Expected Shortfall
################################################################################

# Use only the fraction of the boundary mass needed to fill the tail.
weighted_es <- function(d, q, upper = TRUE) {
  stopifnot(
    length(q) == 1L,
    q > 0,
    q < 0.5
  )
  left <- c(0, head(d$Cumulative, -1L))
  right <- d$Cumulative
  if (upper) {
    overlap <- pmax(0, right - pmax(left, 1 - q))
  } else {
    overlap <- pmax(0, pmin(right, q) - left)
  }
  stopifnot(abs(sum(overlap) - q) <= 1e-10)
  sum(overlap * d$Support) / q
}

################################################################################
# 7.4 CRPS and PIT Bounds
################################################################################

weighted_crps <- function(d, y) {
  score <- sum(d$Mass * abs(d$Support - y)) - d$PairwiseTerm
  stopifnot(is.finite(score), score >= -1e-8)
  max(0, score)
}

weighted_pit <- function(d, y) {
  lower <- sum(d$Mass[d$Support < y])
  upper <- sum(d$Mass[d$Support <= y])
  stopifnot(
    lower >= -1e-12,
    upper <= 1 + 1e-12,
    lower <= upper + 1e-12
  )
  c(Lower = max(0, min(1, lower)), Upper = max(0, min(1, upper)))
}

################################################################################
# 7.5 Forecast Scores
################################################################################

score_weighted_distribution <- function(d, y) {
  q <- weighted_quantile(d, settings$QuantileLevels)
  lower_es <- vapply(
    settings$TailLevels,
    function(a) {
      weighted_es(d, a, upper = FALSE)
    },
    numeric(1)
  )
  upper_es <- vapply(
    settings$TailLevels,
    function(a) {
      weighted_es(d, a, upper = TRUE)
    },
    numeric(1)
  )
  pit <- weighted_pit(d, y)
  c(
    PredictiveMean = d$Mean,
    PredictiveVariance = d$Variance,
    PredictiveSigma = sqrt(d$Variance),
    CRPS = weighted_crps(d, y),
    Q01 = q[1L],
    Q025 = q[2L],
    Q05 = q[3L],
    Q10 = q[4L],
    Median = q[5L],
    Q90 = q[6L],
    Q95 = q[7L],
    Q975 = q[8L],
    Q99 = q[9L],
    ES01Lower = lower_es[1L],
    ES05Lower = lower_es[2L],
    ES10Lower = lower_es[3L],
    ES90Upper = upper_es[3L],
    ES95Upper = upper_es[2L],
    ES99Upper = upper_es[1L],
    PITLower = unname(pit["Lower"]),
    PITUpper = unname(pit["Upper"]),
    ZeroProbability = d$ZeroProbability
  )
}

################################################################################
# 7.6 Checks on Distributions with Point Masses
################################################################################

unit_tolerance <- 1e-10

# The two observations at zero have a combined probability of 0.70.
test_dist <- make_distribution(c(-10, 0, 0, 20), c(0.10, 0.30, 0.40, 0.20))
stopifnot(
  abs(test_dist$ZeroProbability - 0.70) <= unit_tolerance,
  abs(test_dist$Mean - 3) <= unit_tolerance,
  abs(weighted_quantile(test_dist, 0.50)) <= unit_tolerance,
  abs(weighted_es(test_dist, 0.05, FALSE) - (-10)) <= unit_tolerance,
  abs(weighted_es(test_dist, 0.05, TRUE) - 20) <= unit_tolerance
)

# The jump at zero spans the interval from 0.10 to 0.80.
test_pit <- weighted_pit(test_dist, 0)
stopifnot(
  abs(test_pit["Lower"] - 0.10) <= unit_tolerance,
  abs(test_pit["Upper"] - 0.80) <= unit_tolerance
)

# Each 5% tail includes the outer 2% and three percentage points at zero.
test_es <- make_distribution(c(-20, 0, 10), c(0.02, 0.96, 0.02))
stopifnot(
  abs(weighted_es(test_es, 0.05, FALSE) - (-8)) <= unit_tolerance,
  abs(weighted_es(test_es, 0.05, TRUE) - 4) <= unit_tolerance
)

# Check the CRPS against the pairwise definition.
test_y <- 5
crps_reference <- sum(test_dist$Mass * abs(test_dist$Support - test_y)) -
  0.5 * sum(
    outer(test_dist$Mass, test_dist$Mass) *
      abs(outer(test_dist$Support, test_dist$Support, "-"))
  )

stopifnot(abs(weighted_crps(test_dist, test_y) - crps_reference) <= unit_tolerance)

# A distribution concentrated at one value has zero variance.
point_mass <- make_distribution(0)
stopifnot(
  abs(weighted_crps(point_mass, 5) - 5) <= unit_tolerance,
  abs(point_mass$Variance) <= unit_tolerance,
  abs(point_mass$ZeroProbability - 1) <= unit_tolerance
)

distribution_unit_audit <- data.frame(
  Test = c(
    "DuplicateSupportAggregation",
    "PredictiveMean",
    "GeneralizedInverseQuantile",
    "LowerTailExpectedShortfall",
    "UpperTailExpectedShortfall",
    "PITAtomBounds",
    "LowerFractionalAtomES",
    "UpperFractionalAtomES",
    "IndependentPairwiseCRPS",
    "DegenerateDistribution"
  ),
  NumericalTolerance = unit_tolerance,
  Valid = TRUE
)

write_table(distribution_unit_audit, "11_WeightedDistributionUnitValidation")
cat("\n============================================================\n")
cat("EXACT WEIGHTED DISTRIBUTION VALIDATION\n")
cat("============================================================\n")
print(distribution_unit_audit, row.names = FALSE)
cat("\nExpected Shortfall reference checks:\n")

print(
  data.frame(
    Test = c(
      "LowerTailES",
      "UpperTailES",
      "LowerFractionalAtomES",
      "UpperFractionalAtomES"
    ),
    Calculated = c(
      weighted_es(test_dist, 0.05, FALSE),
      weighted_es(test_dist, 0.05, TRUE),
      weighted_es(test_es, 0.05, FALSE),
      weighted_es(test_es, 0.05, TRUE)
    ),
    Expected = c(-10, 20, -8, 4)
  ),
  digits = 16,
  row.names = FALSE
)

announce("Exact weighted distribution validation: PASSED")


################################################################################
# 8. CONTINUOUS PREDICTIVE DISTRIBUTIONS
################################################################################

################################################################################
# 8.1 Student-t and Skewed Student-t Innovations
################################################################################

innovation_parameters <- function(fit, distribution) {
  p <- coef(fit)
  shape <- unname(p["shape"])
  skew <- if (distribution == "sstd") {
    unname(p["skew"])
  } else {
    1
  }
  stopifnot(
    is.finite(shape),
    shape > 2,
    is.finite(skew),
    skew > 0
  )
  list(Shape = shape, Skew = skew)
}

innovation_quantile <- function(p, distribution, shape, skew) {
  rugarch::qdist(
    distribution = distribution,
    p = p,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = skew
  )
}

innovation_cdf <- function(z, distribution, shape, skew) {
  rugarch::pdist(
    distribution = distribution,
    q = z,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = skew
  )
}

innovation_logdensity <- function(z, distribution, shape, skew) {
  if (distribution == "std") {
    scale <- sqrt((shape - 2) / shape)
    return(dt(z / scale, df = shape, log = TRUE) - log(scale))
  }
  density <- rugarch::ddist(
    distribution = distribution,
    y = z,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = skew
  )
  stopifnot(all(is.finite(density)), all(density > 0))
  log(density)
}

################################################################################
# 8.2 Midpoint Quantile Grid
################################################################################

# Reuse the midpoint quantiles while the distribution parameters are fixed.
make_quantile_grid <- function(
    distribution,
    shape,
    skew,
    n = settings$MidpointQuantiles
) {
  p <- (seq_len(n) - 0.5) / n
  z <- innovation_quantile(p, distribution, shape, skew)
  stopifnot(
    length(z) == n,
    all(is.finite(z)),
    all(diff(z) >= 0)
  )
  d <- make_distribution(z)
  exact_q <- innovation_quantile(settings$QuantileLevels, distribution, shape, skew)
  lower_es <- vapply(
    settings$TailLevels,
    function(a) {
      weighted_es(d, a, upper = FALSE)
    },
    numeric(1)
  )
  upper_es <- vapply(
    settings$TailLevels,
    function(a) {
      weighted_es(d, a, upper = TRUE)
    },
    numeric(1)
  )
  list(
    Distribution = d,
    Quantiles = exact_q,
    LowerES = lower_es,
    UpperES = upper_es,
    GridMean = d$Mean,
    GridVariance = d$Variance,
    N = n
  )
}

################################################################################
# 8.3 Continuous Ranked Probability Score
################################################################################

# Compute the score on the standardised scale and rescale it to EUR/MWh.
continuous_crps <- function(z, sigma, d) {
  x <- d$Support
  w <- d$Mass
  cumulative_mass <- c(0, cumsum(w))
  cumulative_value <- c(0, cumsum(x * w))
  index <- findInterval(z, x) + 1L
  expected_absolute_error <-
    z * cumulative_mass[index] -
    cumulative_value[index] +
    (cumulative_value[length(cumulative_value)] - cumulative_value[index]) -
    z * (1 - cumulative_mass[index])
  result <- sigma * (expected_absolute_error - d$PairwiseTerm)
  stopifnot(all(is.finite(result)), all(result >= -1e-7))
  pmax(0, result)
}

################################################################################
# 8.4 Forecast Scores and Risk Measures
################################################################################

score_continuous <- function(y, mu, sig, distribution, shape, skew) {
  stopifnot(
    length(y) == length(mu),
    length(y) == length(sig),
    all(is.finite(y)),
    all(is.finite(mu)),
    all(is.finite(sig)),
    all(sig > 0)
  )
  z <- (y - mu) / sig
  grid <- make_quantile_grid(distribution, shape, skew)
  q <- grid$Quantiles
  pit <- innovation_cdf(z, distribution, shape, skew)
  logdensity <- innovation_logdensity(z, distribution, shape, skew) - log(sig)
  stopifnot(
    all(is.finite(pit)),
    all(pit >= 0 & pit <= 1),
    all(is.finite(logdensity))
  )
  data.frame(
    PredictiveMean = mu,
    PredictiveVariance = sig^2,
    PredictiveSigma = sig,
    CRPS = continuous_crps(z, sig, grid$Distribution),
    Q01 = mu + sig * q[1L],
    Q025 = mu + sig * q[2L],
    Q05 = mu + sig * q[3L],
    Q10 = mu + sig * q[4L],
    Median = mu + sig * q[5L],
    Q90 = mu + sig * q[6L],
    Q95 = mu + sig * q[7L],
    Q975 = mu + sig * q[8L],
    Q99 = mu + sig * q[9L],
    ES01Lower = mu + sig * grid$LowerES[1L],
    ES05Lower = mu + sig * grid$LowerES[2L],
    ES10Lower = mu + sig * grid$LowerES[3L],
    ES90Upper = mu + sig * grid$UpperES[3L],
    ES95Upper = mu + sig * grid$UpperES[2L],
    ES99Upper = mu + sig * grid$UpperES[1L],
    PITLower = pit,
    PITUpper = pit,
    ZeroProbability = 0,
    ContinuousLogDensity = logdensity,
    Shape = shape,
    Skew = skew,
    StandardizedInnovation = z,
    MidpointGridMean = grid$GridMean,
    MidpointGridVariance = grid$GridVariance
  )
}

################################################################################
# 8.5 Numerical Checks
################################################################################

test_parameters <- data.frame(
  Distribution = c("std", "std", "sstd", "sstd"),
  Shape = c(2.10, 8, 3.50, 8),
  Skew = c(1, 1, 0.70, 1.30)
)

continuous_unit_audit <- list()

for (i in seq_len(nrow(test_parameters))) {
  a <- test_parameters[i, ]
  probs <- c(0.001, 0.01, 0.05, 0.50, 0.95, 0.99, 0.999)
  z <- innovation_quantile(probs, a$Distribution, a$Shape, a$Skew)
  recovered <- innovation_cdf(z, a$Distribution, a$Shape, a$Skew)
  assert_equal(recovered, probs, "Continuous quantile-CDF reconstruction")
  grid <- make_quantile_grid(a$Distribution, a$Shape, a$Skew)
  test_z <- c(-2, 0, 2)
  fast <- continuous_crps(test_z, rep(1, 3), grid$Distribution)
  reference <- vapply(
    test_z,
    function(y) {
      weighted_crps(grid$Distribution, y)
    },
    numeric(1)
  )
  assert_equal(fast, reference, "Fast CRPS reference")
  continuous_unit_audit[[i]] <- data.frame(
    Distribution = a$Distribution,
    Shape = a$Shape,
    Skew = a$Skew,
    MaximumCDFError = max_error(recovered, probs),
    MaximumCRPSError = max_error(fast, reference),
    MidpointGridMean = grid$GridMean,
    MidpointGridVariance = grid$GridVariance,
    Valid = TRUE
  )
}

continuous_unit_audit <- combine_rows(continuous_unit_audit)
write_table(continuous_unit_audit, "12_ContinuousDistributionUnitValidation")

announce("Continuous distribution validation: PASSED")


################################################################################
# 9. DIRECT ARMAX-GARCH SPECIFICATION
################################################################################

################################################################################
# 9.1 Conditional Mean and Variance
################################################################################

make_direct_spec <- function(
    X,
    distribution,
    fixed_parameters = NULL,
    starting_parameters = NULL
) {
  ugarchspec(
    variance.model = list(
      model = "sGARCH",
      garchOrder = c(1L, 1L),
      variance.targeting = FALSE
    ),
    mean.model = list(
      armaOrder = c(1L, 1L),
      include.mean = TRUE,
      arfima = FALSE,
      archm = FALSE,
      external.regressors = X
    ),
    distribution.model = distribution,
    fixed.pars = if (is.null(fixed_parameters)) {
      list()
    } else {
      as.list(fixed_parameters)
    },
    start.pars = if (is.null(starting_parameters)) {
      list()
    } else {
      as.list(starting_parameters)
    }
  )
}

################################################################################
# 9.2 Filtering with Fixed Coefficients
################################################################################

filter_direct <- function(input, fit, distribution, estimation_end, filter_end) {
  stopifnot(
    estimation_end >= n_train,
    filter_end >= estimation_end,
    filter_end <= length(input$Spread)
  )
  index <- seq.int(input$StartIndex, filter_end)
  estimation_n <- estimation_end - input$StartIndex + 1L
  stopifnot(
    estimation_n %in% c(n_train, settings$WindowDays),
    length(sigma(fit)) == estimation_n
  )
  spec <- make_direct_spec(
    input$X[index, , drop = FALSE],
    distribution,
    fixed_parameters = coef(fit)
  )
  args <- list(
    spec = spec,
    data = input$Spread[index],
    rec.init = "all"
  )
  if (filter_end > estimation_end) {
    args$n.old <- estimation_n
  }
  filtered <- do.call(rugarch::ugarchfilter, args)
  mu <- as.numeric(fitted(filtered))
  sig <- as.numeric(sigma(filtered))
  residual <- as.numeric(residuals(filtered, standardize = FALSE))
  stopifnot(
    length(mu) == length(index),
    length(sig) == length(index),
    all(is.finite(mu)),
    all(is.finite(sig)),
    all(sig > 0)
  )
  assert_equal(residual, input$Spread[index] - mu, "Filtered residual reconstruction")

  # Align the filtered values with the original delivery dates.
  before <- rep(NA_real_, input$StartIndex - 1L)
  list(
    Mean = c(before, mu),
    Sigma = c(before, sig),
    Residual = c(before, residual)
  )
}

################################################################################
# 9.3 Reconstruction of the In-Sample Fits
################################################################################

direct_reconstruction <- list()

for (i in seq_len(nrow(original_estimation))) {
  row <- original_estimation[i, , drop = FALSE]
  fit <- original_fits[[row$ModelID]]
  input <- forecast_inputs[[row$PairID]]
  filtered <- filter_direct(
    input,
    fit,
    as.character(row$Distribution),
    n_train,
    n_train
  )
  assert_equal(filtered$Mean, fitted(fit), "Original direct conditional mean")
  assert_equal(filtered$Sigma, sigma(fit), "Original direct conditional volatility")
  assert_equal(
    filtered$Residual,
    residuals(fit, standardize = FALSE),
    "Original direct residuals"
  )
  direct_reconstruction[[row$ModelID]] <-
    data.frame(
      ModelID = row$ModelID,
      OriginalMeanError = max_error(filtered$Mean, fitted(fit)),
      OriginalSigmaError = max_error(filtered$Sigma, sigma(fit)),
      OriginalResidualError = max_error(
        filtered$Residual,
        residuals(fit, standardize = FALSE)
      ),
      Valid = TRUE
    )
  cat(sprintf("[%03d/240] %s | Reconstruction PASSED\n", i, row$ModelID))
}

direct_reconstruction <- combine_rows(direct_reconstruction)
stopifnot(nrow(direct_reconstruction) == 240L, all(direct_reconstruction$Valid))
write_table(direct_reconstruction, "13_OriginalDirectFilterReconstruction")


################################################################################
# 10. WEEKLY RE-ESTIMATION
################################################################################

################################################################################
# 10.1 Rolling Regressors and Starting Values
################################################################################

# The intercept absorbs any regressor that is constant within the window.
rolling_direct_input <- function(input, end_index) {
  start <- end_index - settings$WindowDays + 1L
  stopifnot(start >= 1L, end_index >= n_train, end_index < length(input$Spread))
  history <- input$X[seq.int(start, end_index), , drop = FALSE]
  constant <- apply(history, 2L, function(v) all(v == v[1L]))
  design <- cbind(1, history[, !constant, drop = FALSE])
  stopifnot(
    nrow(history) == settings$WindowDays,
    any(!constant),
    qr(design)$rank == ncol(design)
  )
  input$StartIndex <- start
  input$OmittedConstants <- paste(colnames(history)[constant], collapse = ",")
  input$X <- input$X[, !constant, drop = FALSE]
  input
}

direct_warm_start <- function(fit, previous, rolling, original) {
  pars <- coef(fit)
  old <- colnames(previous$X)
  new <- colnames(rolling$X)
  if (identical(old, new)) return(pars)
  terms <- paste0("mxreg", seq_along(old))
  stopifnot(all(terms %in% names(pars)))
  slopes <- setNames(unname(pars[terms]), old)
  omitted <- setdiff(old, new)
  if (length(omitted)) {
    levels <- original$X[rolling$StartIndex, omitted, drop = TRUE]
    pars["mu"] <- pars["mu"] + sum(levels * slopes[omitted])
  }
  beta <- slopes[new]
  beta[is.na(beta)] <- 0
  c(
    pars[!names(pars) %in% terms],
    setNames(unname(beta), paste0("mxreg", seq_along(new)))
  )
}

################################################################################
# 10.2 Individual Solver Attempts
################################################################################

attempt_refit <- function(
    input,
    distribution,
    end_index,
    solver,
    starting_parameters,
    seed
) {
  # This sets R's seed for the attempt. If the hybrid solver calls
  # gosolnp, its default restart seed can depend on the system clock.
  set.seed(seed, kind = "L'Ecuyer-CMRG")
  warnings <- character(0)
  index <- seq.int(input$StartIndex, end_index)
  stopifnot(length(index) == settings$WindowDays)
  fit <- tryCatch(
    withCallingHandlers({
      spec <- make_direct_spec(
        input$X[index, , drop = FALSE],
        distribution,
        starting_parameters = starting_parameters
      )
      ugarchfit(
        spec = spec,
        data = input$Spread[index],
        solver = solver,
        out.sample = 0L,
        solver.control = list(trace = 0),
        fit.control = list(
          stationarity = 1,
          scale = 0,
          rec.init = "all"
        )
      )
    },
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  validation <- if (inherits(fit, "error")) {
    list(Valid = FALSE, Reason = conditionMessage(fit))
  } else {
    validate_direct_fit(fit, distribution, length(index))
  }
  list(
    Fit = if (validation$Valid) fit else NULL,
    Audit = data.frame(
      Solver = solver,
      WarmStart = !is.null(starting_parameters),
      Valid = validation$Valid,
      Reason = validation$Reason,
      LogLikelihood = if (validation$Valid) {
        as.numeric(likelihood(fit))
      } else {
        NA_real_
      },
      Warnings = paste(unique(warnings), collapse = " | ")
    )
  )
}

################################################################################
# 10.3 Refit Selection and Fallbacks
################################################################################

refit_direct <- function(
    input,
    distribution,
    end_index,
    previous_fit,
    warm_parameters,
    seed
) {
  # Start from the last fit, then retry with the default starting values.
  methods <- data.frame(
    Solver = c("nlminb", "solnp", "hybrid", "nlminb", "hybrid"),
    WarmStart = c(TRUE, TRUE, TRUE, FALSE, FALSE)
  )
  attempts <- list()
  for (i in seq_len(nrow(methods))) {
    starting <- if (methods$WarmStart[i]) {
      warm_parameters
    } else {
      NULL
    }
    a <- attempt_refit(
      input,
      distribution,
      end_index,
      methods$Solver[i],
      starting,
      seed + i
    )
    attempts[[i]] <- a$Audit
    if (isTRUE(a$Audit$Valid)) {
      return(
        list(
          Fit = a$Fit,
          Success = TRUE,
          Solver = methods$Solver[i],
          Attempts = combine_rows(attempts)
        )
      )
    }
  }
  if (!settings$AllowAdaptiveFallback) {
    stop("All direct weekly refits failed.")
  }
  list(
    Fit = previous_fit,
    Success = FALSE,
    Solver = "PreviousAdmissibleFit",
    Attempts = combine_rows(attempts)
  )
}


################################################################################
# 11. ONE-DAY-AHEAD SPREAD FORECASTS
################################################################################

################################################################################
# 11.1 Conditional Means and Volatility
################################################################################

forecast_block <- function(input, fit, distribution, estimation_end, target) {
  stopifnot(
    length(target) > 0L,
    all(target > estimation_end),
    all(diff(target) == 1L)
  )
  filtered <- filter_direct(input, fit, distribution, estimation_end, max(target))
  train <- seq.int(input$StartIndex, estimation_end)
  assert_equal(
    filtered$Mean[train],
    fitted(fit),
    "Extended direct filter historical mean"
  )
  assert_equal(
    filtered$Sigma[train],
    sigma(fit),
    "Extended direct filter historical volatility"
  )
  reference_mean_error <- NA_real_
  reference_sigma_error <- NA_real_
  reference_validated <- FALSE

################################################################################
# 11.2 Reference Forecast from rugarch
################################################################################

  # Check the first date after estimation against a one-step rugarch forecast.
  if (min(target) == estimation_end + 1L) {
    reference <- ugarchforecast(
      fitORspec = fit,
      n.ahead = 1L,
      n.roll = 0L,
      external.forecasts = list(
        mregfor = input$X[min(target), , drop = FALSE],
        vregfor = NULL
      )
    )
    ref_mu <- as.numeric(fitted(reference))[1L]
    ref_sig <- as.numeric(sigma(reference))[1L]
    assert_equal(
      filtered$Mean[min(target)],
      ref_mu,
      "Independent direct mean forecast"
    )
    assert_equal(
      filtered$Sigma[min(target)],
      ref_sig,
      "Independent direct volatility forecast"
    )
    reference_mean_error <- abs(filtered$Mean[min(target)] - ref_mu)
    reference_sigma_error <- abs(filtered$Sigma[min(target)] - ref_sig)
    reference_validated <- TRUE
  }

################################################################################
# 11.3 Timing Checks
################################################################################

  # Check the forecast after changing the current spread and removing later dates.
  check_indices <- unique(target[c(1L, ceiling(length(target) / 2), length(target))])
  temporal_audit <- list()
  for (j in check_indices) {
    prefix <- filter_direct(input, fit, distribution, estimation_end, j)
    altered <- input
    altered$Spread[j] <- altered$Spread[j] + 1000
    perturbed <- filter_direct(altered, fit, distribution, estimation_end, j)
    assert_equal(prefix$Mean[j], filtered$Mean[j], "Direct mean temporal prefix")
    assert_equal(
      prefix$Sigma[j],
      filtered$Sigma[j],
      "Direct volatility temporal prefix"
    )
    assert_equal(perturbed$Mean[j], prefix$Mean[j], "Direct mean target perturbation")
    assert_equal(
      perturbed$Sigma[j],
      prefix$Sigma[j],
      "Direct volatility target perturbation"
    )
    temporal_audit[[length(temporal_audit) + 1L]] <-
      data.frame(
        Date = all_dates[j],
        EstimationEnd = all_dates[estimation_end],
        MeanPrefixError = abs(prefix$Mean[j] - filtered$Mean[j]),
        SigmaPrefixError = abs(prefix$Sigma[j] - filtered$Sigma[j]),
        MeanPerturbationError = abs(perturbed$Mean[j] - prefix$Mean[j]),
        SigmaPerturbationError = abs(perturbed$Sigma[j] - prefix$Sigma[j]),
        Valid = TRUE
      )
  }
  list(
    Mean = filtered$Mean[target],
    Sigma = filtered$Sigma[target],
    TemporalAudit = combine_rows(temporal_audit),
    ReferenceValidated = reference_validated,
    ReferenceMeanError = reference_mean_error,
    ReferenceSigmaError = reference_sigma_error
  )
}


################################################################################
# 12. COMMON FORECAST RECORDS
################################################################################

make_forecast_records <- function(
    row,
    input,
    target,
    scores,
    estimation_end,
    refit_success,
    fallback
) {
  n <- length(target)
  stopifnot(nrow(scores) == n)
  metadata <- data.frame(
    ForecastID = row$ForecastID,
    ModelID = row$ModelID,
    PairID = row$PairID,
    Pair = row$Pair,
    Zone = row$Zone,
    PH = row$PH,
    Distribution = row$Distribution,
    Scheme = row$Scheme,
    Strategy = row$Strategy,
    Type = row$Type,
    SelectedBIC = row$SelectedBIC,
    PrimaryParametric = row$PrimaryParametric,
    PrimaryAdaptiveParametric = row$PrimaryAdaptiveParametric,
    Date = all_dates[target],
    ForecastOrigin = input$AuctionDate[target],
    StateInformationEnd = all_dates[target] - 1L,
    EstimationEnd = all_dates[estimation_end],
    Week = as.character(week_starts[block_id[target - n_train]]),
    EstimationStart = all_dates[input$StartIndex],
    EstimationObservations = estimation_end - input$StartIndex + 1L,
    ParameterAgeDays = as.integer(all_dates[target] - all_dates[estimation_end]),
    OriginalFitFallback = fallback && input$StartIndex == 1L,
    ActiveOmittedConstants = input$OmittedConstants,
    ForecastMonth = format(all_dates[target], "%Y-%m"),
    RealizedSpread = input$Spread[target],
    RealizedSpreadRaw = input$SpreadRaw[target],
    RealizedZero = input$Spread[target] == 0,
    DSTAdjusted = input$DSTAdjusted[target],
    BacktestEligible = input$Eligible[target],
    WeeklyRefitSuccessful = refit_success,
    AdaptiveFallback = fallback
  )
  result <- cbind(metadata, scores)
  result$ForecastError <- result$RealizedSpread - result$PredictiveMean
  result$AbsoluteError <- abs(result$ForecastError)
  result$SquaredError <- result$ForecastError^2
  result$Covered95 <- with(result, RealizedSpread >= Q025 & RealizedSpread <= Q975)
  result$IntervalWidth95 <- result$Q975 - result$Q025
  result$PITMidpoint <- (result$PITLower + result$PITUpper) / 2
  result$ZeroBrierScore <- (
    as.integer(result$RealizedZero) - result$ZeroProbability
  )^2
  result$PITAtomWidth <- result$PITUpper - result$PITLower
  result$Valid <- TRUE
  quantile_names <- c(
    "Q01",
    "Q025",
    "Q05",
    "Q10",
    "Median",
    "Q90",
    "Q95",
    "Q975",
    "Q99"
  )
  Q <- as.matrix(result[quantile_names])
  stopifnot(
    all(is.finite(Q)),
    all(is.finite(result$PredictiveMean)),
    all(is.finite(result$PredictiveVariance)),
    all(result$PredictiveVariance >= 0),
    all(is.finite(result$CRPS)),
    all(result$CRPS >= 0),
    all(result$PITLower >= 0),
    all(result$PITUpper <= 1),
    all(result$PITLower <= result$PITUpper),
    all(result$ZeroProbability >= 0),
    all(result$ZeroProbability <= 1),
    all(result$EstimationEnd < result$Date),
    all(result$ForecastOrigin == result$Date - 1L),
    all(apply(Q, 1L, function(x) all(diff(x) >= -1e-8))),
    all(result$ES01Lower <= result$Q01 + 1e-7),
    all(result$ES05Lower <= result$Q05 + 1e-7),
    all(result$ES10Lower <= result$Q10 + 1e-7),
    all(result$ES99Upper >= result$Q99 - 1e-7),
    all(result$ES95Upper >= result$Q95 - 1e-7),
    all(result$ES90Upper >= result$Q90 - 1e-7)
  )
  result
}


################################################################################
# 13. PARAMETRIC FORECASTS
################################################################################

run_parametric_route <- function(row) {
  input <- forecast_inputs[[row$PairID]]
  distribution <- as.character(row$Distribution)
  original_fit <- original_fits[[row$ModelID]]
  active_fit <- original_fit
  active_input <- input
  active_end <- n_train

  # Fixed estimates cover all 310 dates. Weekly estimates cover at most seven.
  blocks <- if (row$Scheme == "Fixed") {
    list(Fixed = n_train + seq_len(n_test))
  } else {
    weekly_blocks
  }

  forecasts <- list()
  weekly_audit <- list()
  attempt_audit <- list()
  temporal_audit <- list()
  reference_audit <- list()
  coefficients <- list()
  distribution_parameters_store <- list()

  for (m in seq_along(blocks)) {
    key <- names(blocks)[m]
    target <- blocks[[m]]
    intended_end <- min(target) - 1L
    attempted <- row$Scheme == "Adaptive"
    success <- NA
    fallback <- FALSE
    solver <- "OriginalFit"

    if (attempted) {
      # Derive the R seed from the series, distribution and week.
      seed <- settings$Seed +
        match(row$PairID, pair_ids) * 1000L +
        match(distribution, distributions) * 1000000L +
        m * 10L

      rolling <- rolling_direct_input(input, intended_end)
      warm <- direct_warm_start(active_fit, active_input, rolling, input)
      refit <- refit_direct(
        rolling,
        distribution,
        intended_end,
        active_fit,
        warm,
        seed
      )

      success <- refit$Success
      fallback <- !success
      solver <- refit$Solver

      # Retain the previous fit and window if every solver fails.
      if (success) {
        active_fit <- refit$Fit
        active_input <- rolling
        active_end <- intended_end
      }

      attempt_audit[[key]] <- cbind(
        ForecastID = row$ForecastID,
        PairID = row$PairID,
        Distribution = distribution,
        Week = key,
        refit$Attempts
      )
    }

    block <- forecast_block(
      active_input,
      active_fit,
      distribution,
      active_end,
      target
    )
    dp <- innovation_parameters(active_fit, distribution)
    scores <- score_continuous(
      input$Spread[target],
      block$Mean,
      block$Sigma,
      distribution,
      dp$Shape,
      dp$Skew
    )

    forecasts[[key]] <- make_forecast_records(
      row,
      active_input,
      target,
      scores,
      active_end,
      success,
      fallback
    )

    pars <- coef(active_fit)
    coefficients[[key]] <- data.frame(
      ForecastID = row$ForecastID,
      ModelID = row$ModelID,
      EffectiveFrom = min(all_dates[target]),
      EffectiveUntil = max(all_dates[target]),
      EstimationStart = all_dates[active_input$StartIndex],
      EstimationEnd = all_dates[active_end],
      ActiveRegressors = paste(colnames(active_input$X), collapse = ","),
      Parameter = names(pars),
      Estimate = as.numeric(pars)
    )

    distribution_parameters_store[[key]] <- list(
      Dates = all_dates[target],
      EstimationStart = all_dates[active_input$StartIndex],
      EstimationEnd = all_dates[active_end],
      ActiveRegressors = paste(colnames(active_input$X), collapse = ","),
      Distribution = distribution,
      Shape = dp$Shape,
      Skew = dp$Skew,
      Parameters = pars
    )

    temporal_audit[[key]] <- cbind(
      ForecastID = row$ForecastID,
      PairID = row$PairID,
      Distribution = distribution,
      Scheme = row$Scheme,
      Week = key,
      block$TemporalAudit
    )
    reference_audit[[key]] <- data.frame(
      ForecastID = row$ForecastID,
      Week = key,
      ReferenceValidated = block$ReferenceValidated,
      ReferenceMeanError = block$ReferenceMeanError,
      ReferenceSigmaError = block$ReferenceSigmaError,
      Valid = TRUE
    )
    if (row$Scheme == "Adaptive") {
      weekly_audit[[key]] <- data.frame(
        ForecastID = row$ForecastID,
        PairID = row$PairID,
        Pair = row$Pair,
        PH = row$PH,
        Distribution = distribution,
        Week = key,
        RefitAttempted = attempted,
        RefitSuccessful = success,
        Fallback = fallback,
        Solver = solver,
        ForecastStart = min(all_dates[target]),
        ForecastEnd = max(all_dates[target]),
        IntendedEstimationStart = all_dates[rolling$StartIndex],
        ActualEstimationStart = all_dates[active_input$StartIndex],
        IntendedOmittedConstants = rolling$OmittedConstants,
        ActiveOmittedConstants = active_input$OmittedConstants,
        OriginalFitFallback = fallback && active_input$StartIndex == 1L,
        MaxParameterAgeDays = max(forecasts[[key]]$ParameterAgeDays),
        IntendedEstimationEnd = all_dates[intended_end],
        ActualEstimationEnd = all_dates[active_end],
        EstimationObservations = active_end - active_input$StartIndex + 1L,
        ForecastObservations = length(target),
        Persistence = as.numeric(persistence(active_fit)),
        Shape = dp$Shape,
        Skew = dp$Skew,
        LogLikelihood = as.numeric(likelihood(active_fit)),
        Valid = TRUE
      )
    }
  }

  result <- combine_rows(forecasts)
  refits <- combine_rows(weekly_audit)
  stopifnot(nrow(result) == n_test, dates_equal(result$Date, forecast_dates))
  if (row$Scheme == "Adaptive") {
    stopifnot(
      nrow(refits) == n_blocks,
      all(refits$RefitAttempted),
      all(refits$ForecastStart == week_starts),
      all(refits$ForecastObservations == lengths(weekly_blocks)),
      all(refits$IntendedEstimationStart == week_starts - settings$WindowDays),
      all(refits$IntendedEstimationEnd == week_starts - 1L),
      all(refits$Fallback == !refits$RefitSuccessful)
    )

    # Index zero refers to the original fit until the first successful refit.
    last_ok <- cummax(ifelse(refits$RefitSuccessful, seq_len(n_blocks), 0L))
    expected_start <-
      c(estimation_dates[1L], refits$IntendedEstimationStart)[last_ok + 1L]
    expected_end <-
      c(estimation_dates[n_train], refits$IntendedEstimationEnd)[last_ok + 1L]
    stopifnot(
      all(refits$ActualEstimationStart == expected_start),
      all(refits$ActualEstimationEnd == expected_end),
      all(result$EstimationStart == expected_start[block_id]),
      all(result$EstimationEnd == expected_end[block_id]),
      all(result$WeeklyRefitSuccessful == refits$RefitSuccessful[block_id]),
      all(result$AdaptiveFallback == refits$Fallback[block_id]),
      all(
        result$EstimationObservations ==
          ifelse(last_ok[block_id] == 0L, n_train, settings$WindowDays)
      ),
      all(result$ParameterAgeDays[!result$AdaptiveFallback] %in% 1:7)
    )
  }
  list(
    Forecasts = result,
    RefitAudit = refits,
    RefitAttempts = combine_rows(attempt_audit),
    TemporalAudit = combine_rows(temporal_audit),
    ReferenceAudit = combine_rows(reference_audit),
    Coefficients = combine_rows(coefficients),
    DistributionParameters = distribution_parameters_store
  )
}


################################################################################
# 14. HISTORICAL AND MIXED FORECASTS
################################################################################

run_empirical_route <- function(row) {
  input <- forecast_inputs[[row$PairID]]
  emp <- empirical_distributions[[row$PairID]]
  target <- n_train + seq_len(n_test)
  y <- input$Spread[target]

  probabilities <- convergence_forecasts[[row$PairID]]$Probability
  historical <- make_distribution(emp$All)
  nonzero <- make_distribution(emp$Nonzero)
  stopifnot(
    all(nonzero$Support != 0),
    abs(historical$ZeroProbability - emp$ZeroFrequency) <= 1e-12
  )

  records <- vector("list", n_test)
  for (j in seq_len(n_test)) {
    if (row$Distribution == "Empirical") {
      d <- historical
    } else {
      pi_t <- probabilities[j]

      # Assign the forecast probability to zero and rescale the non-zero weights.
      d <- make_distribution(
        c(nonzero$Support, 0),
        c((1 - pi_t) * nonzero$Mass, pi_t)
      )
      stopifnot(
        abs(d$ZeroProbability - pi_t) <= 1e-10,
        abs(d$Mean - (1 - pi_t) * nonzero$Mean) <= 1e-8
      )
      analytical_variance <-
        (1 - pi_t) * nonzero$Variance + pi_t * (1 - pi_t) * nonzero$Mean^2
      assert_equal(d$Variance, analytical_variance, "Mixed distribution variance")
    }

    z <- score_weighted_distribution(d, y[j])
    records[[j]] <- as.data.frame(as.list(z))
  }

  scores <- combine_rows(records)

  # A probability mass has no comparable continuous log density.
  scores$ContinuousLogDensity <- NA_real_
  scores$Shape <- NA_real_
  scores$Skew <- NA_real_
  scores$StandardizedInnovation <- NA_real_
  scores$MidpointGridMean <- NA_real_
  scores$MidpointGridVariance <- NA_real_

  forecasts <- make_forecast_records(row, input, target, scores, n_train, NA, FALSE)
  list(
    Forecasts = forecasts,
    RefitAudit = NULL,
    RefitAttempts = NULL,
    TemporalAudit = NULL,
    ReferenceAudit = NULL,
    Coefficients = NULL,
    DistributionParameters = list(
      Historical = historical,
      Nonzero = nonzero,
      ConvergenceProbabilities = if (row$Distribution == "Mixed") {
        probabilities
      } else {
        rep(emp$ZeroFrequency, n_test)
      }
    )
  )
}


################################################################################
# 15. INDIVIDUAL FORECAST CHECKS
################################################################################

run_route <- function(row) {
  started <- Sys.time()
  result <- if (row$Type == "Parametric") {
    run_parametric_route(row)
  } else {
    run_empirical_route(row)
  }
  forecasts <- result$Forecasts
  eligible <- forecasts[forecasts$BacktestEligible, , drop = FALSE]
  refits <- result$RefitAudit
  stopifnot(
    nrow(forecasts) == n_test,
    all(forecasts$Valid),
    nrow(eligible) > 0L,
    dates_equal(forecasts$Date, forecast_dates)
  )
  if (row$Type == "Parametric") {
    stopifnot(
      all(result$TemporalAudit$Valid),
      all(result$ReferenceAudit$Valid),
      all(is.finite(forecasts$ContinuousLogDensity))
    )
  }
  result$Summary <- cbind(
    row,
    data.frame(
      Observations = nrow(forecasts),
      EligibleObservations = nrow(eligible),
      MeanForecastError = mean(eligible$ForecastError),
      MAE = mean(eligible$AbsoluteError),
      MSE = mean(eligible$SquaredError),
      RMSE = sqrt(mean(eligible$SquaredError)),
      CRPS = mean(eligible$CRPS),
      NegativeContinuousLogScore = -safe_mean(eligible$ContinuousLogDensity),
      Coverage95 = mean(eligible$Covered95),
      MeanIntervalWidth95 = mean(eligible$IntervalWidth95),
      MeanZeroProbability = mean(eligible$ZeroProbability),
      RealizedZeroFrequency = mean(eligible$RealizedZero),
      ZeroBrierScore = mean(eligible$ZeroBrierScore),
      WeeklyRefits = sum(refits$RefitAttempted),
      SuccessfulRefits = sum(refits$RefitSuccessful, na.rm = TRUE),
      FailedRefits = sum(refits$Fallback),
      FallbackObservations = sum(forecasts$AdaptiveFallback),
      TemporalChecks = NROW(result$TemporalAudit),
      Valid = TRUE,
      RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
    )
  )
  result
}


################################################################################
# 16. FORECASTING CHECKPOINTS
################################################################################

################################################################################
# 16.1 Forecasting Functions and Manifest
################################################################################

# Use the manifest to identify forecasts that can be reused after a restart.
forecast_function_names <- c(
  "combine_rows",
  "save_new",
  "read_safe",
  "dates_equal",
  "max_error",
  "assert_equal",
  "clip_probability",
  "safe_mean",
  "safe_max",
  "validate_direct_fit",
  "make_distribution",
  "weighted_quantile",
  "weighted_es",
  "weighted_crps",
  "weighted_pit",
  "score_weighted_distribution",
  "innovation_parameters",
  "innovation_quantile",
  "innovation_cdf",
  "innovation_logdensity",
  "make_quantile_grid",
  "continuous_crps",
  "score_continuous",
  "make_direct_spec",
  "filter_direct",
  "rolling_direct_input",
  "direct_warm_start",
  "attempt_refit",
  "refit_direct",
  "forecast_block",
  "make_forecast_records",
  "run_parametric_route",
  "run_empirical_route",
  "run_route"
)

manifest <- list(
  SourceMD5 = source_hashes,
  Settings = settings,
  ForecastGrid = forecast_grid,
  WeeklySchedule = weekly_schedule,
  ForecastDates = forecast_dates,
  EstimationDates = estimation_dates,
  BICSelection = bic_selection,
  Functions = setNames(
    lapply(
      forecast_function_names,
      function(nm) {
        paste(deparse(get(nm)), collapse = "\n")
      }
    ),
    forecast_function_names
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
# 16.2 Run Directory and Recovery
################################################################################

manifest_tmp <- tempfile(fileext = ".rds")
saveRDS(manifest, manifest_tmp, version = 3, compress = FALSE)
manifest_id <- md5(manifest_tmp)
run_dir <- file.path(runs_dir, manifest_id)
cache_dir <- file.path(run_dir, "Candidates")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
cache_dir <- normalizePath(cache_dir, winslash = "/", mustWork = TRUE)
manifest_path <- file.path(run_dir, "DirectSpreadForecastingManifest.rds")

if (file.exists(manifest_path)) {
  stopifnot(identical(readRDS(manifest_path), manifest))
  announce("Compatible forecasting manifest recovered.")
} else {
  stopifnot(file.copy(manifest_tmp, manifest_path, overwrite = FALSE))
  announce("New forecasting manifest created.")
}

unlink(manifest_tmp)
manifest_hash <- md5(manifest_path)
stopifnot(identical(manifest_hash, manifest_id))
cat("\nForecasting run directory:", run_dir, "\n")
cat(
  "Existing candidate checkpoints:",
  length(list.files(cache_dir, pattern = "\\.rds$")),
  "\n"
)

################################################################################
# 16.3 Individual Forecast Files
################################################################################

run_forecast_task <- function(row) {
  id <- row$ForecastID
  path <- file.path(cache_dir, paste0(id, ".rds"))
  signature <- list(ManifestMD5 = manifest_hash, ForecastID = id)
  tryCatch({
    if (file.exists(path)) {
      previous <- read_safe(path)
      if (
        !is.null(previous) &&
        identical(previous$Signature, signature) &&
        isTRUE(previous$Result$Summary$Valid) &&
        nrow(previous$Result$Forecasts) == n_test &&
        all(previous$Result$Forecasts$Valid) &&
        dates_equal(previous$Result$Forecasts$Date, forecast_dates)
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
      # Keep the earlier candidate if it cannot be reused.
      archived <- tempfile(
        pattern = paste0(id, "_Invalid_"),
        tmpdir = cache_dir,
        fileext = ".archive"
      )
      stopifnot(file.rename(path, archived))
    }
    result <- run_route(row)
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
# 17. PARALLEL FORECASTING
################################################################################

################################################################################
# 17.1 Worker Setup and Forecast Batches
################################################################################

run_forecast_grid <- function(grid) {
  workers <- min(settings$Workers, nrow(grid))
  cl <- parallel::makePSOCKcluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(
    cl,
    {
      library(rugarch)
      Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
      NULL
    }
  )
  objects <- unique(c(
    forecast_function_names,
    "run_forecast_task",
    "settings",
    "forecast_inputs",
    "original_fits",
    "empirical_distributions",
    "convergence_forecasts",
    "pair_ids",
    "distributions",
    "forecast_dates",
    "estimation_dates",
    "all_dates",
    "week_starts", "block_id", "weekly_blocks", "n_blocks",
    "n_train",
    "n_test",
    "cache_dir",
    "manifest_hash"
  ))
  parallel::clusterExport(cl, objects, envir = .GlobalEnv)
  parallel::clusterSetRNGStream(cl, iseed = settings$Seed)
  summaries <- vector("list", nrow(grid))
  recovered <- logical(nrow(grid))
  paths <- setNames(rep(NA_character_, nrow(grid)), grid$ForecastID)
  failures <- list()
  started <- Sys.time()
  batches <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid)) / workers))
  for (batch in batches) {
    rows <- lapply(
      batch,
      function(i) {
        grid[i, , drop = FALSE]
      }
    )
    results <- parallel::parLapplyLB(cl, rows, run_forecast_task)
    for (j in seq_along(batch)) {
      i <- batch[j]
      row <- rows[[j]]
      r <- results[[j]]
      elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
      if (isTRUE(r$Success)) {
        summaries[[i]] <- r$Summary
        recovered[i] <- r$Recovered
        paths[[row$ForecastID]] <- r$Path
        sm <- r$Summary
        cat(
          sprintf(
            paste0(
              "[%03d/%03d] %s | ",
              "RMSE=%.4f | CRPS=%.4f | ",
              "Refits=%d/%d | ",
              "Fallbacks=%d | %s | %.2f min\n"
            ),
            i,
            nrow(grid),
            row$ForecastID,
            sm$RMSE,
            sm$CRPS,
            sm$SuccessfulRefits,
            sm$WeeklyRefits,
            sm$FailedRefits,
            if (r$Recovered) "Recovered" else "Completed",
            elapsed
          )
        )
      } else {
        failures[[length(failures) + 1L]] <-
          data.frame(
            ForecastID = row$ForecastID,
            PairID = row$PairID,
            Distribution = row$Distribution,
            Scheme = row$Scheme,
            Strategy = row$Strategy,
            Error = r$Error
          )
        cat(
          sprintf(
            "[%03d/%03d] FAILED | %s | %s\n",
            i,
            nrow(grid),
            row$ForecastID,
            r$Error
          )
        )
      }
      flush.console()
    }
    if (length(failures)) {
      write_table(combine_rows(failures), "14_UnresolvedDirectForecasts")
      stop(
        "Unresolved forecasting failure detected. ",
        "Completed candidates have been preserved."
      )
    }
  }
  list(
    Summaries = combine_rows(summaries),
    Paths = paths,
    Recovered = recovered
  )
}

################################################################################
# 17.2 Execution of the Forecast Grid
################################################################################

cat("\n============================================================\n")
cat("COMPLETE DIRECT SPREAD FORECASTING GRID\n")
cat("============================================================\n")
cat("\nForecasting routes: 720\n")
cat("Fixed parametric routes: 240\n")
cat("Adaptive parametric routes: 240\n")
cat("Empirical and mixed routes: 240\n")
cat("Scheduled weekly refits: 10800\n")
cat("Parallel workers:", settings$Workers, "\n\n")
forecast_execution <- run_forecast_grid(forecast_grid)
forecast_results <- forecast_execution$Summaries
forecast_paths <- forecast_execution$Paths
recovery_status <- forecast_execution$Recovered
stopifnot(
  nrow(forecast_results) == 720L,
  all(forecast_results$Valid),
  !anyNA(forecast_paths),
  all(file.exists(forecast_paths))
)
forecast_results$RecoveredFromCheckpoint <-
  recovery_status[match(forecast_results$ForecastID, forecast_grid$ForecastID)]
write_table(forecast_results, "15_DirectSpreadForecastResults")


################################################################################
# 18. COMBINED FORECASTS AND ESTIMATION RECORDS
################################################################################

################################################################################
# 18.1 Forecasts from Individual Files
################################################################################

forecast_list <- list()
refit_list <- list()
attempt_list <- list()
temporal_list <- list()
reference_list <- list()
coefficient_list <- list()
parameter_store <- list()

for (i in seq_len(nrow(forecast_grid))) {
  id <- forecast_grid$ForecastID[i]
  obj <- readRDS(forecast_paths[[id]])
  stopifnot(
    identical(obj$Signature$ManifestMD5, manifest_hash),
    identical(obj$Signature$ForecastID, id),
    isTRUE(obj$Result$Summary$Valid)
  )
  r <- obj$Result
  forecast_list[[id]] <- r$Forecasts
  refit_list[[id]] <- r$RefitAudit
  attempt_list[[id]] <- r$RefitAttempts
  temporal_list[[id]] <- r$TemporalAudit
  reference_list[[id]] <- r$ReferenceAudit
  coefficient_list[[id]] <- r$Coefficients
  parameter_store[[id]] <- r$DistributionParameters
  if (i %% 50L == 0L || i == nrow(forecast_grid)) {
    cat("Collected", i, "/", nrow(forecast_grid), "candidate checkpoints\n")
  }
  rm(obj, r)
}

forecast_records <- combine_rows(forecast_list)
refit_audit <- combine_rows(refit_list)
refit_attempts <- combine_rows(attempt_list)
temporal_audit <- combine_rows(temporal_list)
reference_audit <- combine_rows(reference_list)
coefficient_records <- combine_rows(coefficient_list)
rm(
  forecast_list,
  refit_list,
  attempt_list,
  temporal_list,
  reference_list,
  coefficient_list
)
invisible(gc())

################################################################################
# 18.2 Record Counts and Estimation Tables
################################################################################

stopifnot(
  nrow(forecast_records) == 223200L,
  all(forecast_records$Valid),
  nrow(refit_audit) == scheduled_refits,
  sum(refit_audit$RefitAttempted) == scheduled_refits,
  all(refit_audit$Valid),
  all(temporal_audit$Valid),
  all(reference_audit$Valid),
  !anyDuplicated(forecast_records[c("ForecastID", "Date")])
)
write_table(refit_audit, "16_WeeklyDirectRefitAudit")
write_table(refit_attempts, "17_DirectRefitOptimizationAttempts")
write_table(temporal_audit, "18_DirectTemporalValidation")
write_table(reference_audit, "19_IndependentDirectForecastValidation")
write_table(coefficient_records, "20_DirectForecastCoefficientPaths")

announce("Complete direct forecasting universe: PASSED")


################################################################################
# 19. ESTIMATION WINDOWS AND JANUARY FORECASTS
################################################################################

################################################################################
# 19.1 Fixed and Rolling Window Checks
################################################################################

weekly_rows <- subset(forecast_records, Scheme == "Adaptive")
fixed_rows <- subset(forecast_records, Scheme == "Fixed")
good <- !weekly_rows$AdaptiveFallback

stopifnot(
  nrow(weekly_rows) == 240L * n_test,
  all(fixed_rows$EstimationStart == estimation_dates[1L]),
  all(fixed_rows$EstimationEnd == estimation_dates[n_train]),
  all(fixed_rows$EstimationObservations == n_train),
  all(is.na(fixed_rows$WeeklyRefitSuccessful)),
  !any(fixed_rows$AdaptiveFallback),
  !anyNA(weekly_rows$WeeklyRefitSuccessful),
  all(weekly_rows$WeeklyRefitSuccessful == good),
  all(weekly_rows$EstimationStart[good] == as.Date(weekly_rows$Week[good]) - 365L),
  all(weekly_rows$EstimationEnd[good] == as.Date(weekly_rows$Week[good]) - 1L),
  all(weekly_rows$ParameterAgeDays[good] %in% 1:7),
  all(weekly_rows$EstimationStart + weekly_rows$EstimationObservations - 1L ==
        weekly_rows$EstimationEnd),
  sum(weekly_rows$AdaptiveFallback) ==
    sum(refit_audit$ForecastObservations[refit_audit$Fallback]),
  sum(reference_audit$ReferenceValidated) == 240L + sum(refit_audit$RefitSuccessful) +
    sum(refit_audit$Fallback & refit_audit$ForecastStart == forecast_dates[1L])
)

weekly_window_audit <- data.frame(
  WindowDays = settings$WindowDays,
  RefitDays = settings$RefitDays,
  Blocks = n_blocks,
  ScheduledRefits = scheduled_refits,
  SuccessfulRefits = sum(refit_audit$RefitSuccessful),
  FallbackBlocks = sum(refit_audit$Fallback),
  OriginalFitFallbacks = sum(refit_audit$OriginalFitFallback),
  FallbackForecasts = sum(weekly_rows$AdaptiveFallback),
  MaximumAgeDays = max(weekly_rows$ParameterAgeDays),
  Valid = TRUE
)
write_table(weekly_window_audit, "21a_DirectWeeklyWindowAudit")
rm(weekly_rows, fixed_rows, good)

################################################################################
# 19.2 Differences in January Forecasts
################################################################################

# The first rolling window covers 2025. Fixed estimates also use 2024.
january <- subset(forecast_records, Type == "Parametric" & ForecastMonth == "2026-01")
keys <- c("PairID", "Distribution", "Date")
metrics <- c(
  "PredictiveMean",
  "PredictiveVariance",
  "CRPS",
  "Q05",
  "Q95",
  "ES05Lower",
  "ES95Upper",
  "ContinuousLogDensity"
)

january_matched <- merge(
  subset(january, Scheme == "Fixed")[c(keys, metrics)],
  subset(january, Scheme == "Adaptive")[c(keys, metrics)],
  by = keys,
  suffixes = c("_Fixed", "_Adaptive")
)

stopifnot(nrow(january_matched) == 240L * 31L)

january_audit <- combine_rows(
  lapply(
    metrics,
    function(metric) {
      a <- january_matched[[paste0(metric, "_Fixed")]]
      b <- january_matched[[paste0(metric, "_Adaptive")]]
      stopifnot(all(is.finite(a)), all(is.finite(b)))
      data.frame(
        Metric = metric,
        ComparedObservations = length(a),
        EqualityRequired = FALSE,
        MeanAdaptiveMinusFixed = mean(b - a),
        MaximumDifference = max_error(a, b),
        Valid = TRUE
      )
    }
  )
)

write_table(january_audit, "21_JanuaryDirectForecastDifferences")

announce("Weekly estimation windows verified. January differences recorded.")


################################################################################
# 20. WEEKLY REFIT DIAGNOSTICS
################################################################################

################################################################################
# 20.1 Refit Success and Fallbacks
################################################################################

attempted <- subset(refit_audit, RefitAttempted)
failed_refits <- subset(attempted, Fallback)
stopifnot(
  nrow(attempted) == scheduled_refits,
  sum(attempted$RefitSuccessful) +
    nrow(failed_refits) == scheduled_refits,
  sum(forecast_results$FailedRefits) == nrow(failed_refits)
)

refit_summary <- aggregate(
  list(
    Successful = as.integer(attempted$RefitSuccessful),
    Failed = as.integer(attempted$Fallback)
  ),
  by = attempted[c("Distribution", "Week")],
  FUN = sum
)

refit_summary$Attempted <- refit_summary$Successful + refit_summary$Failed
refit_summary$SuccessRate <- refit_summary$Successful / refit_summary$Attempted

################################################################################
# 20.2 Parameter Stability and Volatility Persistence
################################################################################

parameter_stability <- refit_audit
parameter_stability$HighPersistence <- parameter_stability$Persistence > 0.99
parameter_stability$VeryHighPersistence <- parameter_stability$Persistence > 0.999
parameter_stability$ShapeNearTwo <- parameter_stability$Shape < 2.2
parameter_stability$InfiniteInnovationFourthMoment <- parameter_stability$Shape <= 4

parameter_stability_summary <- aggregate(
  parameter_stability[
    c(
      "HighPersistence",
      "VeryHighPersistence",
      "ShapeNearTwo",
      "InfiniteInnovationFourthMoment"
    )
  ],
  by = parameter_stability[c("Distribution", "Week")],
  FUN = sum
)

write_table(refit_summary, "22_WeeklyDirectRefitSummary")
write_table(failed_refits, "23_DirectRefitFallbacks")
write_table(parameter_stability_summary, "24_AdaptiveDirectParameterStability")
print(refit_summary, digits = 6, row.names = FALSE)


################################################################################
# 21. PRICE CONVERGENCE FORECAST ACCURACY
################################################################################

################################################################################
# 21.1 Brier Scores and Log Losses
################################################################################

eligible_zero <- subset(zero_forecasts, BacktestEligible)
eligible_zero$BrierImprovement <-
  eligible_zero$HistoricalBrierScore - eligible_zero$BrierScore
eligible_zero$LogLossImprovement <-
  eligible_zero$HistoricalLogLoss - eligible_zero$LogLoss
zero_metrics <- c(
  "RealizedZero",
  "Probability",
  "HistoricalProbability",
  "BrierScore",
  "HistoricalBrierScore",
  "BrierImprovement",
  "LogLoss",
  "HistoricalLogLoss",
  "LogLossImprovement"
)
zero_by_pair <- aggregate(
  eligible_zero[zero_metrics],
  by = eligible_zero["Pair"],
  FUN = mean
)
zero_by_hour <- aggregate(
  eligible_zero[zero_metrics],
  by = eligible_zero[c("Pair", "PH")],
  FUN = mean
)
eligible_zero$Month <- format(eligible_zero$Date, "%Y-%m")
zero_by_month <- aggregate(
  eligible_zero[zero_metrics],
  by = eligible_zero[c("Pair", "Month")],
  FUN = mean
)

zero_overall <- data.frame(
  Observations = nrow(eligible_zero),
  RealizedZeroFrequency = mean(eligible_zero$RealizedZero),
  MeanPredictedProbability = mean(eligible_zero$Probability),
  MeanHistoricalProbability = mean(eligible_zero$HistoricalProbability),
  BrierScore = mean(eligible_zero$BrierScore),
  HistoricalBrierScore = mean(eligible_zero$HistoricalBrierScore),
  BrierImprovement = mean(eligible_zero$BrierImprovement),
  LogLoss = mean(eligible_zero$LogLoss),
  HistoricalLogLoss = mean(eligible_zero$HistoricalLogLoss),
  LogLossImprovement = mean(eligible_zero$LogLossImprovement)
)

write_table(zero_by_pair, "25_ConvergenceForecastEvaluationByPair")
write_table(zero_by_hour, "26_ConvergenceForecastEvaluationByHour")
write_table(zero_by_month, "27_MonthlyConvergenceForecastEvaluation")
write_table(zero_overall, "28_OverallConvergenceForecastEvaluation")

################################################################################
# 21.2 Calibration by Probability Bin
################################################################################

eligible_zero$ProbabilityBin <- cut(
  eligible_zero$Probability,
  breaks = seq(0, 1, by = 0.10),
  include.lowest = TRUE
)

reliability <- combine_rows(
  lapply(
    split(eligible_zero, eligible_zero$ProbabilityBin, drop = TRUE),
    function(a) {
      data.frame(
        ProbabilityBin = as.character(a$ProbabilityBin[1L]),
        Observations = nrow(a),
        MeanPredictedProbability = mean(a$Probability),
        EmpiricalZeroFrequency = mean(a$RealizedZero),
        CalibrationBias = mean(a$Probability) - mean(a$RealizedZero)
      )
    }
  )
)

write_table(reliability, "29_ConvergenceReliabilityDiagram")
cat("\nPRICE CONVERGENCE FORECAST PERFORMANCE\n")
print(zero_by_pair, digits = 6, row.names = FALSE)
print(zero_overall, digits = 6, row.names = FALSE)


################################################################################
# 22. DIRECT SPREAD FORECAST ACCURACY
################################################################################

################################################################################
# 22.1 Overall, Market and Hourly Scores
################################################################################

eligible <- subset(forecast_records, BacktestEligible)
score_metrics <- c(
  "ForecastError",
  "AbsoluteError",
  "SquaredError",
  "CRPS",
  "Covered95",
  "IntervalWidth95",
  "ZeroBrierScore"
)

evaluate_forecasts <- function(data, groups) {
  a <- aggregate(data[score_metrics], by = data[groups], FUN = mean)
  names(a)[names(a) == "ForecastError"] <- "MeanForecastError"
  names(a)[names(a) == "AbsoluteError"] <- "MAE"
  names(a)[names(a) == "SquaredError"] <- "MSE"
  a$RMSE <- sqrt(a$MSE)
  a
}

overall_evaluation <- evaluate_forecasts(eligible, "Strategy")
market_evaluation <- evaluate_forecasts(eligible, c("Strategy", "Pair"))
hourly_evaluation <- evaluate_forecasts(
  eligible,
  c("Strategy", "PairID", "Pair", "PH")
)
stopifnot(
  nrow(overall_evaluation) == 6L,
  nrow(market_evaluation) == 30L,
  nrow(hourly_evaluation) == 720L
)
write_table(overall_evaluation, "30_OverallDirectForecastEvaluation")
write_table(market_evaluation, "31_DirectForecastEvaluationByMarket")
write_table(hourly_evaluation, "32_DirectForecastEvaluationByHour")

################################################################################
# 22.2 Primary Direct Benchmarks
################################################################################

primary_fixed <- subset(forecast_records, PrimaryParametric)
primary_adaptive <- subset(forecast_records, PrimaryAdaptiveParametric)
historical_forecasts <- subset(forecast_records, Strategy == "HistoricalEmpirical")
mixed_forecasts <- subset(forecast_records, Strategy == "MixedConvergence")
stopifnot(
  nrow(primary_fixed) == 37200L,
  nrow(primary_adaptive) == 37200L,
  nrow(historical_forecasts) == 37200L,
  nrow(mixed_forecasts) == 37200L
)

primary_benchmarks <- rbind(
  transform(primary_fixed, Benchmark = "DirectBICFixed"),
  transform(primary_adaptive, Benchmark = "DirectBICAdaptive"),
  transform(historical_forecasts, Benchmark = "HistoricalEmpirical"),
  transform(mixed_forecasts, Benchmark = "MixedConvergence")
)

primary_benchmark_evaluation <- evaluate_forecasts(
  subset(primary_benchmarks, BacktestEligible),
  "Benchmark"
)
write_table(primary_benchmark_evaluation, "33_PrimaryDirectBenchmarkEvaluation")
cat("\nPRIMARY DIRECT SPREAD BENCHMARKS\n")
print(primary_benchmark_evaluation, digits = 6, row.names = FALSE)

################################################################################
# 22.3 Fixed and Weekly Parametric Forecasts
################################################################################

parametric <- subset(forecast_results, Type == "Parametric")
comparison_keys <- c("PairID", "Pair", "PH", "Distribution")
comparison_metrics <- c("MAE", "MSE", "RMSE", "CRPS", "NegativeContinuousLogScore")

adaptive_comparison <- merge(
  subset(parametric, Scheme == "Fixed")[c(comparison_keys, comparison_metrics)],
  subset(parametric, Scheme == "Adaptive")[c(comparison_keys, comparison_metrics)],
  by = comparison_keys,
  suffixes = c("_Fixed", "_Adaptive")
)

stopifnot(nrow(adaptive_comparison) == 240L)

for (metric in comparison_metrics) {
  adaptive_comparison[[paste0(metric, "Improvement")]] <-
    adaptive_comparison[[paste0(metric, "_Fixed")]] -
    adaptive_comparison[[paste0(metric, "_Adaptive")]]
}

describe_improvements <- function(data, metrics, label) {
  combine_rows(
    lapply(
      metrics,
      function(metric) {
        x <- data[[metric]]
        stopifnot(all(is.finite(x)))
        data.frame(
          Comparison = label,
          Metric = metric,
          ComparedModels = length(x),
          MeanImprovement = mean(x),
          MedianImprovement = median(x),
          ImprovedModels = sum(x > 1e-10),
          DeterioratedModels = sum(x < -1e-10),
          TiedModels = sum(abs(x) <= 1e-10)
        )
      }
    )
  )
}

adaptive_improvement_summary <- combine_rows(
  lapply(
    distributions,
    function(distribution) {
      a <- subset(adaptive_comparison, Distribution == distribution)
      describe_improvements(
        a,
        paste0(comparison_metrics, "Improvement"),
        distribution
      )
    }
  )
)

write_table(adaptive_comparison, "34_DirectFixedAdaptiveComparison")
write_table(adaptive_improvement_summary, "35_DirectAdaptiveImprovementSummary")

################################################################################
# 22.4 Mixed and Historical Distributions
################################################################################

empirical_results <- subset(forecast_results, Type == "Empirical")
empirical_keys <- c("PairID", "Pair", "PH")
empirical_metrics <- c("MAE", "MSE", "RMSE", "CRPS", "ZeroBrierScore")

mixed_comparison <- merge(
  subset(
    empirical_results,
    Strategy == "HistoricalEmpirical"
  )[c(empirical_keys, empirical_metrics)],
  subset(
    empirical_results,
    Strategy == "MixedConvergence"
  )[c(empirical_keys, empirical_metrics)],
  by = empirical_keys,
  suffixes = c("_Historical", "_Mixed")
)

stopifnot(nrow(mixed_comparison) == 120L)

for (metric in empirical_metrics) {
  mixed_comparison[[paste0(metric, "Improvement")]] <-
    mixed_comparison[[paste0(metric, "_Historical")]] -
    mixed_comparison[[paste0(metric, "_Mixed")]]
}

mixed_improvement_summary <- describe_improvements(
  mixed_comparison,
  paste0(empirical_metrics, "Improvement"),
  "MixedVersusHistorical"
)
write_table(mixed_comparison, "36_MixedHistoricalComparison")
write_table(mixed_improvement_summary, "37_MixedHistoricalImprovementSummary")


################################################################################
# 23. DAILY BENCHMARK COMPARISONS
################################################################################

################################################################################
# 23.1 Matched Forecasts and Loss Differences
################################################################################

# Keep forecasts for the same market, hour and date together.
benchmark_keys <- c("PairID", "Pair", "PH", "Date")
benchmark_fields <- c(
  "RealizedSpread",
  "BacktestEligible",
  "AbsoluteError",
  "SquaredError",
  "CRPS"
)
baseline <- subset(primary_benchmarks, Benchmark == "DirectBICFixed")
daily_comparison <- list()

for (strategy in c("DirectBICAdaptive", "HistoricalEmpirical", "MixedConvergence")) {
  a <- baseline[c(benchmark_keys, benchmark_fields)]
  b <- subset(
    primary_benchmarks,
    Benchmark == strategy
  )[
    c(benchmark_keys, benchmark_fields)
  ]

  matched <- merge(
    a,
    b,
    by = benchmark_keys,
    suffixes = c("_Baseline", "_Alternative")
  )
  stopifnot(
    nrow(matched) == 37200L,
    max_error(
      matched$RealizedSpread_Baseline,
      matched$RealizedSpread_Alternative
    ) <= 1e-10,
    all(matched$BacktestEligible_Baseline == matched$BacktestEligible_Alternative)
  )
  daily_comparison[[strategy]] <- data.frame(
    matched[benchmark_keys],
    Alternative = strategy,
    MAEImprovement =
      matched$AbsoluteError_Baseline - matched$AbsoluteError_Alternative,
    MSEImprovement = matched$SquaredError_Baseline - matched$SquaredError_Alternative,
    CRPSImprovement = matched$CRPS_Baseline - matched$CRPS_Alternative,
    BacktestEligible = matched$BacktestEligible_Baseline
  )
}

daily_comparison <- combine_rows(daily_comparison)
stopifnot(nrow(daily_comparison) == 111600L)

################################################################################
# 23.2 Daily Averages and Cumulative Gains
################################################################################

daily_aggregate <- aggregate(
  cbind(MAEImprovement, MSEImprovement, CRPSImprovement) ~ Alternative + Date,
  data = subset(daily_comparison, BacktestEligible),
  FUN = sum
)

daily_aggregate <- daily_aggregate[
  order(daily_aggregate$Alternative, daily_aggregate$Date), ,
  drop = FALSE
]
daily_aggregate$CumulativeCRPSImprovement <- ave(
  daily_aggregate$CRPSImprovement,
  daily_aggregate$Alternative,
  FUN = cumsum
)
daily_aggregate$CumulativeSSEImprovement <- ave(
  daily_aggregate$MSEImprovement,
  daily_aggregate$Alternative,
  FUN = cumsum
)
write_table(daily_comparison, "38_MatchedDailyDirectForecastComparisons")
write_table(daily_aggregate, "39_CumulativeDirectBenchmarkImprovements")


################################################################################
# 24. PIT DIAGNOSTICS
################################################################################

################################################################################
# 24.1 Common Random Draws for Ties
################################################################################

# Use the same uniform draw across models for each observation.
pit_keys <- unique(forecast_records[c("PairID", "Date")])
pit_keys <- pit_keys[order(pit_keys$PairID, pit_keys$Date), , drop = FALSE]
set.seed(settings$Seed + 11000L, kind = "L'Ecuyer-CMRG")
pit_keys$PITRandomizer <- runif(nrow(pit_keys))
stopifnot(nrow(pit_keys) == 37200L)

make_key <- function(d) {
  paste(d$PairID, as.character(d$Date), sep = "|")
}

pit_match <- match(make_key(forecast_records), make_key(pit_keys))
stopifnot(!anyNA(pit_match))

################################################################################
# 24.2 Randomised PITs
################################################################################

# At a point mass, draw the PIT between the left and right limits of the CDF.
forecast_records$PITRandomizer <- pit_keys$PITRandomizer[pit_match]
forecast_records$RandomizedPITRaw <-
  forecast_records$PITLower +
  forecast_records$PITRandomizer *
  (forecast_records$PITUpper - forecast_records$PITLower)
forecast_records$RandomizedPIT <- clip_probability(forecast_records$RandomizedPITRaw)
forecast_records$PITClipped <- forecast_records$RandomizedPIT !=
  forecast_records$RandomizedPITRaw
stopifnot(
  all(forecast_records$RandomizedPIT > 0 & forecast_records$RandomizedPIT < 1)
)

################################################################################
# 24.3 Uniformity and Serial Dependence
################################################################################

pit_diagnostics <- combine_rows(
  lapply(
    split(forecast_records, forecast_records$ForecastID),
    function(a) {
      a <- a[order(a$Date), , drop = FALSE]
      u <- a$RandomizedPIT[a$BacktestEligible]

      # Serial tests use the complete sequence of delivery dates.
      z <- qnorm(a$RandomizedPIT)
      ks <- suppressWarnings(ks.test(u, "punif", exact = FALSE))
      lb <- Box.test(z, lag = 7L, type = "Ljung-Box")
      lb2 <- Box.test(z^2, lag = 7L, type = "Ljung-Box")
      data.frame(
        ForecastID = a$ForecastID[1L],
        PairID = a$PairID[1L],
        Pair = a$Pair[1L],
        PH = a$PH[1L],
        Strategy = a$Strategy[1L],
        Observations = length(u),
        MeanPIT = mean(u),
        VariancePIT = var(u),
        LowerTail05 = mean(u <= 0.05),
        UpperTail05 = mean(u > 0.95),
        KSPValue = ks$p.value,
        LB7PValue = lb$p.value,
        SquaredLB7PValue = lb2$p.value,
        AtomObservations = sum(a$PITAtomWidth > 0),
        PITClips = sum(a$PITClipped)
      )
    }
  )
)

################################################################################
# 24.4 Holm Adjustments and Rejection Counts
################################################################################

for (test in c("KS", "LB7", "SquaredLB7")) {
  p <- pit_diagnostics[[paste0(test, "PValue")]]
  stopifnot(all(is.finite(p)))
  adjusted <- ave(
    p,
    pit_diagnostics$Strategy,
    FUN = function(x) {
      p.adjust(x, method = "holm")
    }
  )
  pit_diagnostics[[paste0(test, "RawReject")]] <- p < settings$SignificanceLevel
  pit_diagnostics[[paste0(test, "HolmPValue")]] <- adjusted
  pit_diagnostics[[paste0(test, "HolmReject")]] <-
    adjusted < settings$SignificanceLevel
}

pit_summary <- aggregate(
  pit_diagnostics[
    c(
      "KSRawReject",
      "LB7RawReject",
      "SquaredLB7RawReject",
      "KSHolmReject",
      "LB7HolmReject",
      "SquaredLB7HolmReject",
      "AtomObservations",
      "PITClips"
    )
  ],
  by = pit_diagnostics["Strategy"],
  FUN = sum
)

write_table(pit_diagnostics, "40_DirectDistributionalPITDiagnostics")
write_table(pit_summary, "41_DirectPITDiagnosticSummary")


################################################################################
# 25. DIRECTIONAL TAIL RISK
################################################################################

################################################################################
# 25.1 Quantile Loss and Tail Levels
################################################################################

# The upper spread tail captures local premiums and the lower tail German
# premiums. Script 14 converts both to losses and tests the risk forecasts.
quantile_loss <- function(y, q, alpha) {
  (alpha - as.integer(y < q)) * (y - q)
}

tail_levels <- data.frame(
  Alpha = c(0.01, 0.05, 0.10, 0.90, 0.95, 0.99),
  Quantile = c("Q01", "Q05", "Q10", "Q90", "Q95", "Q99"),
  ES = c("ES01Lower", "ES05Lower", "ES10Lower", "ES90Upper", "ES95Upper", "ES99Upper")
)

################################################################################
# 25.2 Exceptions and Losses in Both Directions
################################################################################

tail_evaluation <- list()

for (i in seq_len(nrow(tail_levels))) {
  a <- tail_levels$Alpha[i]
  q <- forecast_records[[tail_levels$Quantile[i]]]
  es <- forecast_records[[tail_levels$ES[i]]]
  y <- forecast_records$RealizedSpread
  r <- data.frame(
    ForecastID = forecast_records$ForecastID,
    Strategy = forecast_records$Strategy,
    PairID = forecast_records$PairID,
    Pair = forecast_records$Pair,
    PH = forecast_records$PH,
    Date = forecast_records$Date,
    Alpha = a,
    VaR = q,
    ES = es,
    RealizedSpread = y,
    QuantileLoss = quantile_loss(y, q, a),
    BelowVaR = y < q,
    EqualVaR = y == q,
    AboveVaR = y > q,
    BacktestEligible = forecast_records$BacktestEligible
  )

  # Retain both strict and weak exceedances when the loss equals the threshold.
  if (a < 0.5) {
    r$StrictTailEvent <- r$BelowVaR
    r$WeakTailEvent <- r$BelowVaR | r$EqualVaR
    r$NominalTailProbability <- a
  } else {
    r$StrictTailEvent <- r$AboveVaR
    r$WeakTailEvent <- r$AboveVaR | r$EqualVaR
    r$NominalTailProbability <- 1 - a
  }
  eligible_r <- subset(r, BacktestEligible)
  tail_evaluation[[i]] <- aggregate(
    eligible_r[
      c(
        "QuantileLoss",
        "StrictTailEvent",
        "WeakTailEvent",
        "EqualVaR",
        "VaR",
        "ES",
        "NominalTailProbability"
      )
    ],
    by = eligible_r[c("ForecastID", "Strategy", "PairID", "Pair", "PH", "Alpha")],
    FUN = mean
  )
}

tail_evaluation <- combine_rows(tail_evaluation)
stopifnot(
  nrow(tail_evaluation) == 720L * 6L,
  all(tail_evaluation$QuantileLoss >= 0),
  all(tail_evaluation$StrictTailEvent <= tail_evaluation$WeakTailEvent)
)

################################################################################
# 25.3 Tail Risk Summaries
################################################################################

tail_summary <- aggregate(
  tail_evaluation[
    c(
      "QuantileLoss",
      "StrictTailEvent",
      "WeakTailEvent",
      "EqualVaR",
      "VaR",
      "ES",
      "NominalTailProbability"
    )
  ],
  by = tail_evaluation[c("Strategy", "Alpha")],
  FUN = mean
)

write_table(tail_evaluation, "42_DirectTailRiskForecastEvaluation")
write_table(tail_summary, "43_DirectTailRiskForecastSummary")


################################################################################
# 26. NUMERICAL PRECISION OF EXPECTED SHORTFALL AND CRPS
################################################################################

################################################################################
# 26.1 Representative Parameter Estimates
################################################################################

# Include small degrees of freedom because the tail means can be sensitive
# to the number of quantiles when the fitted shape approaches two.
parametric_records <- subset(forecast_records, Type == "Parametric")
parameter_combinations <- unique(
  parametric_records[
    c("ForecastID", "Distribution", "Shape", "Skew", "EstimationEnd")
  ]
)
parameter_combinations <- parameter_combinations[
  order(parameter_combinations$Shape), ,
  drop = FALSE
]

sensitivity_indices <- unique(c(
  head(which(parameter_combinations$Distribution == "std"), 5L),
  head(which(parameter_combinations$Distribution == "sstd"), 5L),
  round(seq(1, nrow(parameter_combinations), length.out = 10))
))

sensitivity_parameters <- parameter_combinations[sensitivity_indices, , drop = FALSE]

################################################################################
# 26.2 Finer Quantile Grids and Numerical Integration
################################################################################

numerical_sensitivity <- list()

for (i in seq_len(nrow(sensitivity_parameters))) {
  a <- sensitivity_parameters[i, , drop = FALSE]
  base <- make_quantile_grid(a$Distribution, a$Shape, a$Skew, n = 20000L)
  refined <- make_quantile_grid(a$Distribution, a$Shape, a$Skew, n = 100000L)
  test_z <- c(-5, -2, 0, 2, 5)
  crps_base <- continuous_crps(test_z, rep(1, length(test_z)), base$Distribution)
  crps_refined <- continuous_crps(
    test_z,
    rep(1, length(test_z)),
    refined$Distribution
  )
  numerical_sensitivity[[i]] <- data.frame(
    ForecastID = a$ForecastID,
    Distribution = a$Distribution,
    Shape = a$Shape,
    Skew = a$Skew,
    BaseNodes = 20000L,
    RefinedNodes = 100000L,
    BaseGridMean = base$GridMean,
    RefinedGridMean = refined$GridMean,
    BaseGridVariance = base$GridVariance,
    RefinedGridVariance = refined$GridVariance,
    MaximumStandardizedCRPSDifference = max_error(crps_base, crps_refined),
    LowerES01Difference = base$LowerES[1L] - refined$LowerES[1L],
    LowerES05Difference = base$LowerES[2L] - refined$LowerES[2L],
    UpperES99Difference = base$UpperES[1L] - refined$UpperES[1L],
    UpperES95Difference = base$UpperES[2L] - refined$UpperES[2L],
    Valid =
      all(is.finite(c(
        crps_base,
        crps_refined,
        base$LowerES,
        base$UpperES,
        refined$LowerES,
        refined$UpperES
      )))
  )
}

numerical_sensitivity <- combine_rows(numerical_sensitivity)
stopifnot(all(numerical_sensitivity$Valid))
write_table(numerical_sensitivity, "44_ContinuousDistributionNumericalSensitivity")

################################################################################
# 26.3 Analytical Student-t Expected Shortfall
################################################################################

# Compare numerical tail means with the analytical Student-t result.
student_es_audit <- list()

for (nu in c(2.05, 2.10, 3.5, 8, 15)) {
  grid <- make_quantile_grid("std", nu, 1, n = settings$MidpointQuantiles)
  for (j in seq_along(settings$TailLevels)) {
    q <- settings$TailLevels[j]
    x <- qt(1 - q, df = nu)
    scale <- sqrt((nu - 2) / nu)
    exact <- scale * ((nu + x^2) / (nu - 1)) * dt(x, df = nu) / q
    approximation <- grid$UpperES[j]
    student_es_audit[[length(student_es_audit) + 1L]] <-
      data.frame(
        Shape = nu,
        TailProbability = q,
        AnalyticalUpperES = exact,
        MidpointUpperES = approximation,
        AbsoluteError = abs(approximation - exact),
        RelativeError = abs(approximation - exact) / abs(exact)
      )
  }
}

student_es_audit <- combine_rows(student_es_audit)
stopifnot(all(is.finite(student_es_audit$RelativeError)))
write_table(student_es_audit, "45_AnalyticalStudentTExpectedShortfallSensitivity")
cat("\nNUMERICAL EXPECTED SHORTFALL SENSITIVITY\n")
print(student_es_audit, digits = 6, row.names = FALSE)


################################################################################
# 27. FIGURES
################################################################################

################################################################################
# 27.1 Figure Settings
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
# 27.2 Benchmark CRPS
################################################################################

p1 <- ggplot(
  primary_benchmark_evaluation,
  aes(x = reorder(Benchmark, CRPS), y = CRPS)
) +
  geom_col(fill = "#4477AA", width = 0.65) +
  coord_flip() +
  labs(x = NULL, y = "Mean CRPS (EUR/MWh)") +
  theme_thesis

save_figure(p1, "01_PrimaryDirectBenchmarkCRPS.png", 10, 6)

################################################################################
# 27.3 Fixed and Weekly Direct Forecasts
################################################################################

p2 <- ggplot(
  adaptive_comparison,
  aes(x = RMSE_Fixed, y = RMSE_Adaptive, color = Pair)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(alpha = 0.75, size = 2) +
  facet_wrap(~ Distribution) +
  coord_equal() +
  labs(x = "Fixed direct RMSE", y = "Adaptive direct RMSE", color = NULL) +
  theme_thesis

save_figure(p2, "02_FixedAdaptiveDirectRMSE.png", 12, 7)

################################################################################
# 27.4 Convergence Probability Calibration
################################################################################

p3 <- ggplot(
  reliability,
  aes(x = MeanPredictedProbability, y = EmpiricalZeroFrequency, size = Observations)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(color = "#4477AA", alpha = 0.8) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    x = "Predicted convergence probability",
    y = "Realized convergence frequency"
  ) +
  theme_thesis

save_figure(p3, "03_PriceConvergenceReliability.png", 9, 8)

################################################################################
# 27.5 Monthly Price Convergence
################################################################################

zero_by_month$MonthDate <- as.Date(paste0(zero_by_month$Month, "-01"))

p4 <- ggplot(zero_by_month, aes(x = MonthDate)) +
  geom_line(aes(y = RealizedZero, color = "Realized"), linewidth = 0.8) +
  geom_line(aes(y = Probability, color = "Logistic forecast"), linewidth = 0.8) +
  geom_line(
    aes(y = HistoricalProbability, color = "Historical benchmark"),
    linetype = "dashed"
  ) +
  facet_wrap(~ Pair, ncol = 2) +
  labs(x = NULL, y = "Price convergence probability", color = NULL) +
  theme_thesis

save_figure(p4, "04_MonthlyConvergenceForecasts.png", 13, 9)

################################################################################
# 27.6 Mixed and Historical CRPS
################################################################################

p5 <- ggplot(
  mixed_comparison,
  aes(x = CRPS_Historical, y = CRPS_Mixed, color = Pair)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(alpha = 0.75, size = 2) +
  coord_equal() +
  labs(x = "Historical empirical CRPS", y = "Mixed convergence CRPS", color = NULL) +
  theme_thesis

save_figure(p5, "05_MixedHistoricalCRPS.png", 10, 8)

################################################################################
# 27.7 Cumulative Benchmark Performance
################################################################################

p6 <- ggplot(
  daily_aggregate,
  aes(x = Date, y = CumulativeCRPSImprovement, color = Alternative)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  labs(
    x = NULL,
    y = "Cumulative CRPS improvement over direct BIC fixed",
    color = NULL
  ) +
  theme_thesis

save_figure(p6, "06_CumulativeDirectBenchmarkCRPS.png", 13, 7)

################################################################################
# 27.8 Direct Prediction Intervals
################################################################################

p7 <- ggplot(subset(primary_fixed, PH == 12L), aes(x = Date)) +
  geom_ribbon(aes(ymin = Q025, ymax = Q975), fill = "#4477AA", alpha = 0.20) +
  geom_line(aes(y = PredictiveMean), color = "#4477AA", linewidth = 0.5) +
  geom_line(aes(y = RealizedSpread), color = "grey30", linewidth = 0.35) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ Pair, scales = "free_y", ncol = 2) +
  labs(x = NULL, y = "Local minus German price (EUR/MWh)") +
  theme_thesis

save_figure(p7, "07_PrimaryDirectPredictiveIntervalsPH12.png", 13, 9)

################################################################################
# 27.9 Weekly Refit Success
################################################################################

p8 <- ggplot(
  refit_summary,
  aes(x = as.Date(Week), y = SuccessRate, color = Distribution, group = Distribution)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Weekly refit success rate", color = NULL) +
  theme_thesis + theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_figure(p8, "08_WeeklyDirectRefitSuccess.png", 11, 6)

################################################################################
# 27.10 Randomised PIT Histograms
################################################################################

p9 <- ggplot(
  subset(forecast_records, BacktestEligible),
  aes(x = RandomizedPIT, y = after_stat(density))
) +
  geom_histogram(bins = 20, boundary = 0, fill = "#4477AA", color = "white") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  facet_wrap(~ Strategy, ncol = 2) +
  labs(x = "Distributional PIT", y = "Density") +
  theme_thesis

save_figure(p9, "09_DirectDistributionalPITHistograms.png", 13, 9)


################################################################################
# 28. PREDICTIVE DISTRIBUTIONS FOR SUBSEQUENT SCRIPTS
################################################################################

################################################################################
# 28.1 Benchmark Records with PITs
################################################################################

# Refresh the benchmark records after adding the randomised PITs.
primary_fixed <- subset(forecast_records, PrimaryParametric)
primary_adaptive <- subset(forecast_records, PrimaryAdaptiveParametric)
historical_forecasts <- subset(forecast_records, Strategy == "HistoricalEmpirical")
mixed_forecasts <- subset(forecast_records, Strategy == "MixedConvergence")

primary_benchmarks <- rbind(
  transform(primary_fixed, Benchmark = "DirectBICFixed"),
  transform(primary_adaptive, Benchmark = "DirectBICAdaptive"),
  transform(historical_forecasts, Benchmark = "HistoricalEmpirical"),
  transform(mixed_forecasts, Benchmark = "MixedConvergence")
)

################################################################################
# 28.2 Distribution Parameters, Support Points and Weights
################################################################################

# Store the empirical support and convergence probabilities with the forecasts.
distribution_store <- list(
  Parametric = forecast_records[
    forecast_records$Type == "Parametric",
    c(
      "ForecastID",
      "PairID",
      "Date",
      "Distribution",
      "Scheme",
      "Week",
      "EstimationStart",
      "EstimationEnd",
      "EstimationObservations",
      "WeeklyRefitSuccessful",
      "AdaptiveFallback",
      "ParameterAgeDays",
      "PredictiveMean",
      "PredictiveSigma",
      "Shape",
      "Skew"
    ),
    drop = FALSE
  ],
  Empirical = empirical_distributions,
  ConvergenceProbabilities = zero_forecasts[
    c("PairID", "Date", "Probability", "HistoricalProbability")
  ],
  QuantileLevels = settings$QuantileLevels,
  TailLevels = settings$TailLevels,
  MidpointQuantiles = settings$MidpointQuantiles,
  SpreadDefinition = "LocalMinusGermany",
  UsesHistoricalEmpiricalSupport = TRUE,
  ConditionalConvergenceMassAtZero = TRUE
)

################################################################################
# 28.3 Forecast Counts and Exports
################################################################################

stopifnot(
  nrow(distribution_store$Parametric) == 148800L,
  length(distribution_store$Empirical) == 120L,
  nrow(distribution_store$ConvergenceProbabilities) == 37200L
)
write_table(primary_fixed, "46_PrimaryFixedDirectForecasts")
write_table(primary_adaptive, "47_PrimaryAdaptiveDirectForecasts")
write_table(primary_benchmarks, "48_AllPrimaryDirectBenchmarks")
write_table(forecast_records, "49_AllDirectSpreadForecasts")


################################################################################
# 29. FINAL SOURCE AND FORECAST CHECKS
################################################################################

cat("\n============================================================\n")
cat("FINAL DIRECT SPREAD FORECAST VALIDATION\n")
cat("============================================================\n")
source_hashes_after <- setNames(md5(source_paths), names(source_paths))

stopifnot(
  identical(source_hashes, source_hashes_after),
  nrow(forecast_grid) == 720L,
  nrow(forecast_results) == 720L,
  all(forecast_results$Valid),
  nrow(forecast_records) == 223200L,
  all(forecast_records$Valid),
  nrow(zero_forecasts) == 37200L,
  all(zero_forecasts$Valid),
  nrow(primary_fixed) == 37200L,
  nrow(primary_adaptive) == 37200L,
  nrow(historical_forecasts) == 37200L,
  nrow(mixed_forecasts) == 37200L,
  nrow(primary_benchmarks) == 148800L,
  all(direct_reconstruction$Valid),
  all(distribution_unit_audit$Valid),
  all(continuous_unit_audit$Valid),
  all(convergence_reconstruction$Valid),
  all(temporal_audit$Valid),
  all(reference_audit$Valid),
  all(january_audit$Valid),
  all(numerical_sensitivity$Valid),
  all(forecast_records$EstimationEnd < forecast_records$Date),
  all(forecast_records$StateInformationEnd == forecast_records$Date - 1L),
  sum(refit_audit$RefitAttempted) == scheduled_refits,
  all(forecast_records$CRPS >= 0),
  all(forecast_records$ZeroProbability >= 0 & forecast_records$ZeroProbability <= 1),
  identical(manifest_hash, md5(manifest_path))
)

candidate_checksums <- data.frame(
  ForecastID = forecast_grid$ForecastID,
  Checkpoint = unname(forecast_paths[forecast_grid$ForecastID]),
  MD5 = md5(forecast_paths[forecast_grid$ForecastID])
)
write_table(candidate_checksums, "50_DirectForecastCandidateChecksums")

announce("Final source and forecast validation: PASSED")


################################################################################
# 30. DIRECT SPREAD FORECASTING CHECKPOINT
################################################################################

################################################################################
# 30.1 Forecasts, Scores and Model Estimates
################################################################################

checkpoint <- list(
  ForecastGrid = forecast_grid,
  ForecastResults = forecast_results,
  Forecasts = forecast_records,
  PrimaryFixedForecasts = primary_fixed,
  PrimaryAdaptiveForecasts = primary_adaptive,
  HistoricalForecasts = historical_forecasts,
  MixedForecasts = mixed_forecasts,
  PrimaryBenchmarks = primary_benchmarks,
  OriginalBICSelection = bic_selection,
  ForecastInputs = forecast_inputs,
  EmpiricalDistributions = empirical_distributions,
  ConvergenceForecasts = zero_forecasts,
  DistributionStore = distribution_store,
  DistributionParameters = parameter_store,
  Coefficients = coefficient_records,
  WeeklySchedule = weekly_schedule,
  RollingWindowAudit = weekly_window_audit,
  RefitAudit = refit_audit,
  RefitAttempts = refit_attempts,
  RefitSummary = refit_summary,
  FailedRefits = failed_refits,
  ParameterStability = parameter_stability,
  ParameterStabilitySummary = parameter_stability_summary,
  SourceValidation = source_validation,
  ProvenanceValidation = provenance_validation,
  InputAudit = input_audit,
  OriginalFitAudit = original_fit_audit,
  DirectReconstruction = direct_reconstruction,
  ConvergenceReconstruction = convergence_reconstruction,
  DistributionUnitAudit = distribution_unit_audit,
  ContinuousUnitAudit = continuous_unit_audit,
  TemporalAudit = temporal_audit,
  ReferenceAudit = reference_audit,
  JanuaryDifferences = january_audit,
  OverallEvaluation = overall_evaluation,
  MarketEvaluation = market_evaluation,
  HourlyEvaluation = hourly_evaluation,
  PrimaryBenchmarkEvaluation = primary_benchmark_evaluation,
  AdaptiveComparison = adaptive_comparison,
  AdaptiveImprovementSummary = adaptive_improvement_summary,
  MixedComparison = mixed_comparison,
  MixedImprovementSummary = mixed_improvement_summary,
  ConvergenceEvaluationByPair = zero_by_pair,
  ConvergenceEvaluationByHour = zero_by_hour,
  ConvergenceEvaluationByMonth = zero_by_month,
  OverallConvergenceEvaluation = zero_overall,
  ConvergenceReliability = reliability,
  DailyComparison = daily_comparison,
  CumulativeComparison = daily_aggregate,
  PITRandomizers = pit_keys,
  PITDiagnostics = pit_diagnostics,
  PITDiagnosticSummary = pit_summary,
  TailEvaluation = tail_evaluation,
  TailSummary = tail_summary,
  NumericalSensitivity = numerical_sensitivity,
  AnalyticalStudentTESSensitivity = student_es_audit,
  CandidateChecksums = candidate_checksums,
  Settings = settings,
  SourceMD5 = source_hashes,
  DirectCheckpointMD5 = source_hashes[["Direct"]],
  ConvergenceCheckpointMD5 = source_hashes[["Convergence"]],
  MarginalForecastingCheckpointMD5 = source_hashes[["MarginalForecasting"]],
  DependenceForecastingCheckpointMD5 = source_hashes[["DependenceForecasting"]],
  ManifestMD5 = manifest_hash,
  ManifestPath = manifest_path,
  EstimationDates = estimation_dates,
  ForecastDates = forecast_dates,
  ReferenceZone = reference_zone,
  Zones = zones,
  ForecastingCompleted = TRUE,
  DirectSpreadForecastingCompleted = TRUE,
  FixedForecastingCompleted = TRUE,
  AdaptiveForecastingCompleted = TRUE,
  ConvergenceForecastingCompleted = TRUE,
  EmpiricalForecastingCompleted = TRUE,
  MixedForecastingCompleted = TRUE,
  NumericalValidationCompleted = TRUE,
  TemporalValidationCompleted = TRUE,
  DistributionInputsCompleted = TRUE,
  MidpointApproximationSensitivityCompleted = TRUE,
  OriginalModelSpecificationsRetained = TRUE,
  OriginalBICSelectionRetained = TRUE,
  ModelReselectionPerformed = FALSE,
  ConvergenceModelsReestimated = FALSE,
  EmpiricalSupportUpdated = FALSE,
  SourceCheckpointsChanged = FALSE,
  OutOfSampleUsed = TRUE
)

stopifnot(!file.exists(checkpoint_path), !file.exists(completion))
save_new(checkpoint, checkpoint_path)

################################################################################
# 30.2 Verification of the Saved Checkpoint
################################################################################

rm(checkpoint)
invisible(gc())
checkpoint_check <- readRDS(checkpoint_path)

stopifnot(
  isTRUE(checkpoint_check$DirectSpreadForecastingCompleted),
  isTRUE(checkpoint_check$NumericalValidationCompleted),
  isTRUE(checkpoint_check$TemporalValidationCompleted),
  isTRUE(checkpoint_check$DistributionInputsCompleted),
  nrow(checkpoint_check$Forecasts) == 223200L,
  nrow(checkpoint_check$PrimaryFixedForecasts) == 37200L,
  nrow(checkpoint_check$PrimaryAdaptiveForecasts) == 37200L,
  nrow(checkpoint_check$ConvergenceForecasts) == 37200L,
  nrow(checkpoint_check$ForecastResults) == 720L,
  identical(checkpoint_check$SourceMD5, source_hashes),
  dates_equal(checkpoint_check$ForecastDates, forecast_dates)
)

rm(checkpoint_check)
invisible(gc())
checkpoint_hash <- md5(checkpoint_path)


################################################################################
# 31. FORECAST SUMMARY
################################################################################

################################################################################
# 31.1 Summary Statistics
################################################################################

get_benchmark_metric <- function(benchmark, metric) {
  a <- primary_benchmark_evaluation[
    primary_benchmark_evaluation$Benchmark == benchmark, ,
    drop = FALSE
  ]
  stopifnot(nrow(a) == 1L)
  a[[metric]][1L]
}

runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

summary11 <- data.frame(
  Script = "11_DirectSpreadForecasting_Weekly365",
  Completed = TRUE,
  ForecastingRoutes = nrow(forecast_grid),
  ValidForecastingRoutes = sum(forecast_results$Valid),
  FixedParametricRoutes =
    sum(forecast_grid$Type == "Parametric" & forecast_grid$Scheme == "Fixed"),
  AdaptiveParametricRoutes = sum(forecast_grid$Scheme == "Adaptive"),
  HistoricalEmpiricalRoutes = sum(forecast_grid$Strategy == "HistoricalEmpirical"),
  MixedConvergenceRoutes = sum(forecast_grid$Strategy == "MixedConvergence"),
  RecoveredRoutes = sum(recovery_status),
  ForecastObservations = nrow(forecast_records),
  EligibleForecastObservations = sum(forecast_records$BacktestEligible),
  DSTAdjustedForecastObservations = sum(forecast_records$DSTAdjusted),
  PrimaryFixedForecastObservations = nrow(primary_fixed),
  PrimaryAdaptiveForecastObservations = nrow(primary_adaptive),
  ConvergenceForecastObservations = nrow(zero_forecasts),
  OriginalDirectModels = nrow(direct_reconstruction),
  OriginalDirectReconstructionFailures = sum(!direct_reconstruction$Valid),
  MaximumOriginalMeanError = max(direct_reconstruction$OriginalMeanError),
  MaximumOriginalSigmaError = max(direct_reconstruction$OriginalSigmaError),
  MaximumOriginalResidualError = max(direct_reconstruction$OriginalResidualError),
  WindowDays = settings$WindowDays,
  RefitDays = settings$RefitDays,
  WeeklyBlocks = n_blocks,
  OriginalFitFallbacks = weekly_window_audit$OriginalFitFallbacks,
  MaxParameterAgeDays = weekly_window_audit$MaximumAgeDays,
  ScheduledWeeklyRefits = sum(refit_audit$RefitAttempted),
  SuccessfulWeeklyRefits = sum(refit_audit$RefitSuccessful, na.rm = TRUE),
  FailedWeeklyRefits = nrow(failed_refits),
  FallbackForecastObservations = sum(forecast_records$AdaptiveFallback),
  TemporalValidationChecks = nrow(temporal_audit),
  TemporalValidationFailures = sum(!temporal_audit$Valid),
  MaximumMeanPrefixError = max(temporal_audit$MeanPrefixError),
  MaximumSigmaPrefixError = max(temporal_audit$SigmaPrefixError),
  MaximumTargetMeanError = max(temporal_audit$MeanPerturbationError),
  MaximumTargetSigmaError = max(temporal_audit$SigmaPerturbationError),
  IndependentReferenceChecks = sum(reference_audit$ReferenceValidated),
  MaximumReferenceMeanError = safe_max(reference_audit$ReferenceMeanError),
  MaximumReferenceSigmaError = safe_max(reference_audit$ReferenceSigmaError),
  MaximumJanuaryDifference = max(january_audit$MaximumDifference),
  DistributionValidationFailures = sum(!distribution_unit_audit$Valid) +
    sum(!continuous_unit_audit$Valid),
  MaximumConvergenceLikelihoodError = max(convergence_reconstruction$LikelihoodError),
  RealizedZeroFrequency = zero_overall$RealizedZeroFrequency,
  PredictedZeroFrequency = zero_overall$MeanPredictedProbability,
  HistoricalZeroFrequency = zero_overall$MeanHistoricalProbability,
  ConvergenceBrierImprovement = zero_overall$BrierImprovement,
  ConvergenceLogLossImprovement = zero_overall$LogLossImprovement,
  DirectBICFixedRMSE = get_benchmark_metric("DirectBICFixed", "RMSE"),
  DirectBICAdaptiveRMSE = get_benchmark_metric("DirectBICAdaptive", "RMSE"),
  HistoricalEmpiricalRMSE = get_benchmark_metric("HistoricalEmpirical", "RMSE"),
  MixedConvergenceRMSE = get_benchmark_metric("MixedConvergence", "RMSE"),
  DirectBICFixedCRPS = get_benchmark_metric("DirectBICFixed", "CRPS"),
  DirectBICAdaptiveCRPS = get_benchmark_metric("DirectBICAdaptive", "CRPS"),
  HistoricalEmpiricalCRPS = get_benchmark_metric("HistoricalEmpirical", "CRPS"),
  MixedConvergenceCRPS = get_benchmark_metric("MixedConvergence", "CRPS"),
  AdaptiveImprovedCRPSModels = sum(adaptive_comparison$CRPSImprovement > 1e-10),
  MixedImprovedCRPSModels = sum(mixed_comparison$CRPSImprovement > 1e-10),
  PITClips = sum(forecast_records$PITClipped),
  MaximumStandardizedCRPSGridDifference =
    max(numerical_sensitivity$MaximumStandardizedCRPSDifference),
  MaximumAnalyticalStudentTESRelativeError = max(student_es_audit$RelativeError),
  ConvergenceModelsReestimated = FALSE,
  EmpiricalSupportUpdated = FALSE,
  ModelReselectionPerformed = FALSE,
  SourceCheckpointsChanged = FALSE,
  OutOfSampleUsed = TRUE,
  RuntimeSeconds = runtime,
  CheckpointMD5 = checkpoint_hash
)

################################################################################
# 31.2 Completion Record
################################################################################

write_table(summary11, "51_FinalDirectSpreadForecastingSummary")
write.csv(summary11, completion, row.names = FALSE)
completion_check <- read.csv(completion)
stopifnot(
  isTRUE(completion_check$Completed),
  identical(as.character(completion_check$CheckpointMD5), md5(checkpoint_path))
)


################################################################################
# 32. PRINTED RESULTS
################################################################################

cat("\n============================================================\n")
cat("FINAL DIRECT SPREAD FORECASTING SUMMARY\n")
cat("============================================================\n\n")
cat("Forecasting routes:", summary11$ForecastingRoutes, "/ 720\n")
cat("Valid forecasting routes:", summary11$ValidForecastingRoutes, "/ 720\n")
cat("Forecast observations:", summary11$ForecastObservations, "/ 223200\n")
cat(
  "Convergence forecast observations:",
  summary11$ConvergenceForecastObservations,
  "/ 37200\n"
)
cat("Recovered candidate routes:", summary11$RecoveredRoutes, "\n")
cat("\nWEEKLY ADAPTIVE REFITTING\n")
cat("Scheduled weekly refits:", summary11$ScheduledWeeklyRefits, "/ 10800\n")
cat("Successful refits:", summary11$SuccessfulWeeklyRefits, "\n")
cat("Failed refits:", summary11$FailedWeeklyRefits, "\n")
cat("Fallback forecast observations:", summary11$FallbackForecastObservations, "\n")
print(refit_summary, digits = 6, row.names = FALSE)
cat("\nNUMERICAL AND TEMPORAL VALIDATION\n")
cat(
  "Original model reconstruction failures:",
  summary11$OriginalDirectReconstructionFailures,
  "\n"
)
cat("Maximum original mean error:", summary11$MaximumOriginalMeanError, "\n")
cat("Maximum original volatility error:", summary11$MaximumOriginalSigmaError, "\n")
cat("Temporal validation failures:", summary11$TemporalValidationFailures, "\n")
cat("Maximum target mean perturbation error:", summary11$MaximumTargetMeanError, "\n")
cat(
  "Maximum target volatility perturbation error:",
  summary11$MaximumTargetSigmaError,
  "\n"
)
cat("Maximum January difference:", summary11$MaximumJanuaryDifference, "\n")
cat("\nPRIMARY DIRECT SPREAD BENCHMARKS\n")
print(primary_benchmark_evaluation, digits = 6, row.names = FALSE)
cat("\nALL DIRECT FORECASTING STRATEGIES\n")
print(overall_evaluation, digits = 6, row.names = FALSE)
cat("\nADAPTIVE DIRECT FORECAST IMPROVEMENTS\n")
print(adaptive_improvement_summary, digits = 6, row.names = FALSE)
cat("\nMIXED DISTRIBUTION FORECAST IMPROVEMENTS\n")
print(mixed_improvement_summary, digits = 6, row.names = FALSE)
cat("\nPRICE CONVERGENCE FORECAST EVALUATION\n")
print(zero_overall, digits = 6, row.names = FALSE)
print(zero_by_pair, digits = 6, row.names = FALSE)
cat("\nDISTRIBUTIONAL PIT DIAGNOSTICS\n")
print(pit_summary, digits = 6, row.names = FALSE)
cat("\nTAIL-RISK FORECAST EVALUATION\n")
print(tail_summary, digits = 6, row.names = FALSE)
cat("\nEXPECTED SHORTFALL NUMERICAL SENSITIVITY\n")
print(student_es_audit, digits = 6, row.names = FALSE)
cat("\nFINAL VALIDATION\n")
cat("Source checkpoints unchanged: TRUE\n")
cat("Original direct model specifications retained: TRUE\n")
cat("Original BIC selections retained: TRUE\n")
cat("Convergence models re-estimated: FALSE\n")
cat("Historical empirical support updated: FALSE\n")
cat("Model reselection performed: FALSE\n")
cat("Direct spread forecasting completed: TRUE\n")
cat("Predictive distribution inputs completed: TRUE\n")
cat("\nRuntime seconds:", round(runtime, 2), "\n")
cat("Runtime minutes:", round(runtime / 60, 2), "\n")
cat("Runtime hours:", round(runtime / 3600, 2), "\n")
cat("\nFinal checkpoint:", checkpoint_path, "\n")
cat("Completion record:", completion, "\n")
cat("\n============================================================\n")
cat("COMPLETE FINAL SUMMARY\n")
cat("============================================================\n")
print(summary11, digits = 8, row.names = FALSE)
cat("\n============================================================\n")
cat(
  "\nScript 11 successfully completed.",
  "\nReview the direct spread forecasting results.",
  "\nProceed to Script 12: Predictive Simulation.",
  "\n"
)


################################################################################
# 33. REVIEW OF SAVED FORECASTS
################################################################################

# In a fresh session, run Section 1.1 and then this entire section.
# The console retains the original Script 11 report numbers.

################################################################################
# 33.1 Project Folders
################################################################################

local({
  project_dir <- getwd()
  results_dir <- file.path(
    project_dir,
    "04_Results",
    "11_DirectSpreadForecasting_Weekly365"
  )
  tables_dir <- file.path(results_dir, "Tables")
  checkpoint_dir <- file.path(
    project_dir,
    "06_Checkpoints",
    "11_DirectSpreadForecasting_Weekly365"
  )
  checkpoint_path <- file.path(
    checkpoint_dir,
    "DirectSpreadForecastingCheckpoint.rds"
  )
  completion_path <- file.path(
    project_dir,
    "07_Logs",
    "11_DirectSpreadForecasting_Weekly365_Completed.csv"
  )

################################################################################
# 33.2 Reading and Printing Saved Tables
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

  read_result <- function(filename) {
    path <- file.path(tables_dir, paste0(filename, ".csv"))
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

################################################################################
# 33.3 Completion Status
################################################################################

  print_section("SCRIPT 11 REVIEW START")

  print_section("11.3 COMPLETION STATUS")
  cat("Results directory exists:", dir.exists(results_dir), "\n")
  cat("Tables directory exists:", dir.exists(tables_dir), "\n")
  cat("Final checkpoint exists:", file.exists(checkpoint_path), "\n")
  cat("Completion record exists:", file.exists(completion_path), "\n")

  if (file.exists(checkpoint_path)) {
    cat(
      "Checkpoint size (MB):",
      round(file.info(checkpoint_path)$size / 1024^2, 2),
      "\n"
    )
    cat(
      "Checkpoint created or modified:",
      format(file.info(checkpoint_path)$mtime),
      "\n"
    )
  }

################################################################################
# 33.4 Forecast Summary
################################################################################

  print_section("11.4 COMPLETE COMPUTATIONAL SUMMARY")

  if (file.exists(completion_path)) {
    summary11 <- read.csv(
      completion_path,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    print(t(summary11), quote = FALSE)
    if ("RuntimeSeconds" %in% names(summary11)) {
      cat(
        "\nTotal runtime in minutes:",
        round(summary11$RuntimeSeconds / 60, 2),
        "\n"
      )
      cat("Total runtime in hours:", round(summary11$RuntimeSeconds / 3600, 2), "\n")
    }
  } else {
    cat("Script 11 completion record unavailable.\n")
    summary11 <- NULL
  }

################################################################################
# 33.5 Checkpoint Integrity
################################################################################

  print_section("11.5 CHECKPOINT INTEGRITY")

  if (
    file.exists(checkpoint_path) &&
    !is.null(summary11) &&
    "CheckpointMD5" %in% names(summary11)
  ) {
    actual_hash <- unname(tools::md5sum(checkpoint_path))
    expected_hash <- as.character(summary11$CheckpointMD5)
    cat("Recorded MD5:", expected_hash, "\n")
    cat("Actual MD5:", actual_hash, "\n")
    cat(
      "Checkpoint checksum validated:",
      identical(tolower(actual_hash), tolower(expected_hash)),
      "\n"
    )
  } else {
    cat("Checkpoint integrity cannot yet be verified.\n")
  }

################################################################################
# 33.6 Weekly Estimation Windows
################################################################################

  print_section("11.6 WEEKLY ROLLING-WINDOW VALIDATION")
  weekly_window <- read_result("21a_DirectWeeklyWindowAudit")
  print_result(weekly_window)

################################################################################
# 33.7 Refit Success and Fallbacks
################################################################################

  print_section("11.7 WEEKLY REFIT SUCCESS AND FALLBACKS")
  refits <- read_result("16_WeeklyDirectRefitAudit")

  if (!is.null(refits) && nrow(refits) > 0L) {
    cat("Total scheduled refits:", nrow(refits), "\n")
    cat("Successful refits:", sum(refits$RefitSuccessful, na.rm = TRUE), "\n")
    cat("Failed refits:", sum(refits$Fallback, na.rm = TRUE), "\n")
    cat(
      "Successful refits (%):",
      round(100 * mean(refits$RefitSuccessful, na.rm = TRUE), 4),
      "\n"
    )
    cat(
      "Fallback rate (%):",
      round(100 * mean(refits$Fallback, na.rm = TRUE), 4),
      "\n"
    )
    cat("\nREFIT SUCCESS BY INNOVATION DISTRIBUTION\n\n")
    print(with(refits, table(Distribution, RefitSuccessful, useNA = "ifany")))
    cat("\nREFIT SUCCESS BY MARKET PAIR\n\n")
    print(with(refits, table(Pair, RefitSuccessful, useNA = "ifany")))
    cat("\nREFIT SUCCESS BY MARKET AND DISTRIBUTION\n\n")
    refit_by_market <- aggregate(
      list(
        SuccessfulRefits = as.integer(refits$RefitSuccessful),
        FailedRefits = as.integer(refits$Fallback)
      ),
      by = list(Pair = refits$Pair, Distribution = refits$Distribution),
      FUN = sum
    )
    refit_by_market$SuccessRatePct <- round(
      100 *
        refit_by_market$SuccessfulRefits /
        (refit_by_market$SuccessfulRefits + refit_by_market$FailedRefits),
      4
    )
    print_result(refit_by_market)
    cat("\nOPTIMIZATION SOLVERS\n\n")
    print(with(refits, table(Distribution, Solver, useNA = "ifany")))
    failed_refits <- subset(refits, Fallback == TRUE)
    cat("\nFAILED REFITS\n\n")
    if (nrow(failed_refits) > 0L) {
      selected_columns <- intersect(
        c(
          "PairID",
          "Distribution",
          "Week",
          "ActualEstimationStart",
          "ActualEstimationEnd",
          "MaxParameterAgeDays",
          "OriginalFitFallback",
          "Solver"
        ),
        names(failed_refits)
      )
      print_result(failed_refits[selected_columns], maximum_rows = 40L)
      cat("\nNUMBER OF FALLBACKS BY MODEL\n\n")
      print(head(sort(table(failed_refits$ForecastID), decreasing = TRUE), 30L))
    } else {
      cat("All weekly refits were successful.\n")
    }
  }

################################################################################
# 33.8 Parameter Stability and Volatility Persistence
################################################################################

  print_section("11.8 PARAMETER STABILITY AND PERSISTENCE")

  if (!is.null(refits) && nrow(refits) > 0L) {
    successful <- subset(refits, RefitSuccessful == TRUE)
    if (nrow(successful) > 0L) {
      cat("GARCH PERSISTENCE\n\n")
      print(summary(successful$Persistence))
      cat(
        "\nPersistence above 0.99:",
        sum(successful$Persistence > 0.99, na.rm = TRUE),
        "\n"
      )
      cat(
        "Persistence above 0.999:",
        sum(successful$Persistence > 0.999, na.rm = TRUE),
        "\n"
      )
      cat(
        "Persistence at or above 1:",
        sum(successful$Persistence >= 1, na.rm = TRUE),
        "\n"
      )
      cat("\nDEGREES OF FREEDOM\n\n")
      print(summary(successful$Shape))
      cat(
        "\nDegrees of freedom below or equal to 4:",
        sum(successful$Shape <= 4, na.rm = TRUE),
        "\n"
      )
      cat(
        "Degrees of freedom below 2.2:",
        sum(successful$Shape < 2.2, na.rm = TRUE),
        "\n"
      )
      cat(
        "Degrees of freedom below or equal to 2:",
        sum(successful$Shape <= 2, na.rm = TRUE),
        "\n"
      )
      cat("\nPARAMETER STABILITY BY DISTRIBUTION\n\n")
      parameter_summary <- do.call(
        rbind,
        lapply(
          split(successful, successful$Distribution),
          function(x) {
            data.frame(
              Distribution = x$Distribution[1L],
              Observations = nrow(x),
              MeanPersistence = mean(x$Persistence),
              MedianPersistence = median(x$Persistence),
              MaximumPersistence = max(x$Persistence),
              PersistenceAbove099 = sum(x$Persistence > 0.99),
              MeanShape = mean(x$Shape),
              MedianShape = median(x$Shape),
              MinimumShape = min(x$Shape),
              ShapeBelowOrEqualFour = sum(x$Shape <= 4),
              ShapeBelow22 = sum(x$Shape < 2.2)
            )
          }
        )
      )
      print_result(parameter_summary)
    }
  }

################################################################################
# 33.9 Overall Forecast Accuracy
################################################################################

  print_section("11.9 OVERALL DIRECT SPREAD FORECAST PERFORMANCE")
  overall_evaluation <- read_result("30_OverallDirectForecastEvaluation")
  if (!is.null(overall_evaluation)) {
    overall_evaluation <- overall_evaluation[
      order(overall_evaluation$CRPS), ,
      drop = FALSE
    ]
  }
  print_result(overall_evaluation)

################################################################################
# 33.10 Forecast Accuracy by Market
################################################################################

  print_section("11.10 MARKET-SPECIFIC FORECAST PERFORMANCE")
  market_evaluation <- read_result("31_DirectForecastEvaluationByMarket")
  if (!is.null(market_evaluation)) {
    market_evaluation <- market_evaluation[
      order(market_evaluation$Pair, market_evaluation$CRPS), ,
      drop = FALSE
    ]
  }
  print_result(market_evaluation)

################################################################################
# 33.11 Primary BIC Benchmarks
################################################################################

  print_section("11.11 PRIMARY BIC BENCHMARK COMPARISON")
  primary_evaluation <- read_result("33_PrimaryDirectBenchmarkEvaluation")
  if (!is.null(primary_evaluation)) {
    primary_evaluation <- primary_evaluation[
      order(primary_evaluation$CRPS), ,
      drop = FALSE
    ]
  }
  print_result(primary_evaluation)

################################################################################
# 33.12 Fixed and Weekly Forecasts
################################################################################

  print_section("11.12 FIXED VERSUS WEEKLY ADAPTIVE IMPROVEMENTS")
  adaptive_summary <- read_result("35_DirectAdaptiveImprovementSummary")
  print_result(adaptive_summary)

################################################################################
# 33.13 Relative Gains for the BIC Benchmarks
################################################################################

  print_section("11.13 RELATIVE IMPROVEMENT IN PRIMARY BIC BENCHMARKS")

  if (!is.null(primary_evaluation)) {
    fixed <- subset(primary_evaluation, Benchmark == "DirectBICFixed")
    adaptive <- subset(primary_evaluation, Benchmark == "DirectBICAdaptive")
    if (nrow(fixed) == 1L && nrow(adaptive) == 1L) {
      metrics <- intersect(
        c("RMSE", "MAE", "MSE", "CRPS", "ZeroBrierScore"),
        names(primary_evaluation)
      )
      improvement <- do.call(
        rbind,
        lapply(
          metrics,
          function(metric) {
            fixed_value <- fixed[[metric]][1L]
            adaptive_value <- adaptive[[metric]][1L]
            data.frame(
              Metric = metric,
              Fixed = fixed_value,
              WeeklyAdaptive = adaptive_value,
              AbsoluteImprovement = fixed_value - adaptive_value,
              RelativeImprovementPct =
                if (is.finite(fixed_value) && abs(fixed_value) > 1e-12) {
                  100 * (fixed_value - adaptive_value) / fixed_value
                } else {
                  NA_real_
                }
            )
          }
        )
      )
      print_result(improvement)
      cat(
        "\nPositive values indicate an improvement",
        "from weekly adaptive estimation.\n"
      )
    }
  }

################################################################################
# 33.14 Weekly Forecast Gains by Market
################################################################################

  print_section("11.14 MARKET-SPECIFIC ADAPTIVE IMPROVEMENTS")
  adaptive_comparison <- read_result("34_DirectFixedAdaptiveComparison")

  if (!is.null(adaptive_comparison)) {
    market_improvements <- do.call(
      rbind,
      lapply(
        split(
          adaptive_comparison,
          interaction(
            adaptive_comparison$Pair,
            adaptive_comparison$Distribution,
            drop = TRUE
          )
        ),
        function(x) {
          data.frame(
            Pair = x$Pair[1L],
            Distribution = x$Distribution[1L],
            Models = nrow(x),
            ImprovedRMSE = sum(x$RMSEImprovement > 1e-10),
            ImprovedMAE = sum(x$MAEImprovement > 1e-10),
            ImprovedCRPS = sum(x$CRPSImprovement > 1e-10),
            MeanRMSEImprovement = mean(x$RMSEImprovement),
            MeanMAEImprovement = mean(x$MAEImprovement),
            MeanCRPSImprovement = mean(x$CRPSImprovement),
            MedianCRPSImprovement = median(x$CRPSImprovement)
          )
        }
      )
    )
    print_result(market_improvements)
    cat(
      "\nTotal models with improved CRPS:",
      sum(adaptive_comparison$CRPSImprovement > 1e-10),
      "/",
      nrow(adaptive_comparison),
      "\n"
    )
    cat(
      "Total models with improved RMSE:",
      sum(adaptive_comparison$RMSEImprovement > 1e-10),
      "/",
      nrow(adaptive_comparison),
      "\n"
    )
    cat(
      "Total models with improved MAE:",
      sum(adaptive_comparison$MAEImprovement > 1e-10),
      "/",
      nrow(adaptive_comparison),
      "\n"
    )
  }

################################################################################
# 33.15 PIT Diagnostics
################################################################################

  print_section("11.15 DIRECT SPREAD PIT DIAGNOSTICS")
  pit_summary <- read_result("41_DirectPITDiagnosticSummary")
  print_result(pit_summary)

################################################################################
# 33.16 Directional Tail Risk
################################################################################

  print_section("11.16 DIRECT SPREAD TAIL-RISK FORECAST PERFORMANCE")
  tail_summary <- read_result("43_DirectTailRiskForecastSummary")
  print_result(tail_summary)

################################################################################
# 33.17 Price Convergence
################################################################################

  print_section("11.17 PRICE CONVERGENCE FORECAST PERFORMANCE")
  convergence_overall <- read_result("28_OverallConvergenceForecastEvaluation")
  print_result(convergence_overall)
  convergence_market <- read_result("25_ConvergenceForecastEvaluationByPair")
  print_result(convergence_market)

################################################################################
# 33.18 Mixed and Historical Distributions
################################################################################

  print_section("11.18 MIXED VERSUS HISTORICAL EMPIRICAL DISTRIBUTIONS")
  mixed_summary <- read_result("37_MixedHistoricalImprovementSummary")
  print_result(mixed_summary)

################################################################################
# 33.19 Unresolved Forecasts
################################################################################

  print_section("11.19 UNRESOLVED FORECASTING FAILURES")
  failure_path <- file.path(tables_dir, "14_UnresolvedDirectForecasts.csv")

  if (file.exists(failure_path)) {
    failures <- read_result("14_UnresolvedDirectForecasts")
    print_result(failures, maximum_rows = 30L)
    cat("\nFailure records may originate from an earlier", "interrupted run.\n")
  } else {
    cat("No unresolved forecasting failure file found.\n")
  }

################################################################################
# 33.20 Saved Forecast Files
################################################################################

  print_section("11.20 COMPLETED CANDIDATE CHECKPOINTS")
  runs_directory <- file.path(checkpoint_dir, "ForecastingRuns")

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
        cat("Run:", basename(folder), "\n")
        cat("Saved candidate files:", length(candidate_files), "/ 720\n")
        if (length(candidate_files) > 0L) {
          cat(
            "Latest candidate modification:",
            format(max(file.info(candidate_files)$mtime)),
            "\n\n"
          )
        }
      }
    }
  }

################################################################################
# 33.21 Final Review Status
################################################################################

  print_section("11.21 FINAL REVIEW STATUS")

  if (!is.null(summary11) && nrow(summary11) == 1L && file.exists(checkpoint_path)) {
    cat("Forecasting completed:", summary11$Completed, "\n")
    cat("Valid forecasting routes:", summary11$ValidForecastingRoutes, "/ 720\n")
    cat("Total forecast observations:", summary11$ForecastObservations, "/ 223200\n")
    cat("Scheduled weekly refits:", summary11$ScheduledWeeklyRefits, "/ 10800\n")
    cat("Successful weekly refits:", summary11$SuccessfulWeeklyRefits, "\n")
    cat("Failed weekly refits:", summary11$FailedWeeklyRefits, "\n")
    cat("Temporal validation failures:", summary11$TemporalValidationFailures, "\n")
    cat(
      "Distribution validation failures:",
      summary11$DistributionValidationFailures,
      "\n"
    )
    cat("Source checkpoints changed:", summary11$SourceCheckpointsChanged, "\n")
  } else {
    cat("SCRIPT 11 COMPLETION HAS NOT BEEN CONFIRMED.\n")
  }

  print_section("SCRIPT 11 REVIEW END")
})
