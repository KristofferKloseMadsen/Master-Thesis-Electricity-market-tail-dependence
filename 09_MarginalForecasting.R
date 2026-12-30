################################################################################
# 09 MARGINAL FORECASTING
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Forecast the day-ahead price distribution for each bidding zone and
# delivery hour. Compare fixed coefficients with weekly rolling estimates
# and prepare the probability integral transforms (PITs) for Script 10.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Empirical resolution:
# DK1, DK2, DE, BE, NL and FR each have 24 hourly models. DE denotes
# the Germany-Luxembourg bidding zone. Each series has 731 estimation
# dates and 310 forecast dates.
#
# Model specification:
# Retain the ARMAX-GARCH orders, innovation distribution, regressors
# and original scaling selected under BIC and AIC. The fixed BIC
# forecasts provide the reference for the thesis.
#
# Forecasting schemes:
# Fixed keeps the coefficients estimated over 2024-2025. Adaptive refits
# the same specification every seven days on the preceding 365 days.
# The first window covers 2025. When a refit fails, the last admissible
# coefficients remain in use. Both schemes update the conditional mean
# and variance daily and forecast one day ahead.
#
# Evaluation:
# Keep daylight-saving adjustments in the daily series. Exclude the
# adjusted hours from the primary comparison of forecast accuracy.
#
# Reproducibility:
# Run the file in a fresh R session with rugarch, ggplot2 and xts
# installed. Use the same rugarch version as in Script 02. An interrupted
# run can reuse completed forecasts with a compatible manifest. To rebuild
# tables 30-49 and figures 07-12 from a completed run, use Sections 1.1
# and 23 only.
#
# Inputs:
# 02_ProcessedData/electricity_data.rds
# 02_ProcessedData/spreads_clean.rds
# Estimation and diagnostic checkpoints for Scripts 02-08 in 06_Checkpoints/
# Completion records for Scripts 02-08 in 07_Logs/
# Auction cutoff from 07_Logs/00_DataPrep_Completed.csv when available
#
# Outputs:
# 04_Results/09_MarginalForecasting_Weekly365/Tables/
# 04_Results/09_MarginalForecasting_Weekly365/Figures/
# 06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingManifest.rds
# 06_Checkpoints/09_MarginalForecasting_Weekly365/Candidates/
# 06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds
# 07_Logs/09_MarginalForecasting_Weekly365_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# Start in the project folder or use the path set by Script 00.
project_root <- normalizePath(
  Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd()),
  winslash = "/", mustWork = TRUE
)
setwd(project_root)

################################################################################
# 1.2 Protection of Completed Forecasts
################################################################################

# Stop if either the final checkpoint or the completion record exists.
if (
  file.exists(
    "06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds"
  ) ||
  file.exists("07_Logs/09_MarginalForecasting_Weekly365_Completed.csv")
) {
  stop(
    "Finalized Script 09 results already exist. ",
    "Existing results have been preserved."
  )
}

################################################################################
# 1.3 Packages and Random Seed
################################################################################

script_started <- Sys.time()
set.seed(2027, kind = "L'Ecuyer-CMRG")
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

required_packages <- c("rugarch", "ggplot2", "xts")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages)) {
  stop(
    paste("Install the following packages:", paste(missing_packages, collapse = ", "))
  )
}

stopifnot(
  all(vapply(required_packages, requireNamespace, logical(1), quietly = TRUE))
)

library(rugarch)
library(ggplot2)

################################################################################
# 1.4 Forecast Settings and Numerical Tolerances
################################################################################

# Keep the weekly version identifier and settings used by Script 10.
settings <- list(
  Version = "09_Weekly365_v1",
  Seed = 2027L,
  Workers = 4L,
  PITEpsilon = 1e-12,
  ForecastAbsoluteTolerance = 1e-5,
  ForecastRelativeTolerance = 1e-6,
  LikelihoodTolerance = 1e-5,
  SignificanceLevel = 0.05,
  RootTolerance = 1e-6,
  AllowAdaptiveFallback = TRUE,
  Scaling = "OriginalInSample",
  EstimationWindow = "Rolling",
  WindowDays = 365L,
  RefitDays = 7L,
  RefitFrequency = "Weekly",
  ForecastHorizon = 1L
)

################################################################################
# 1.5 Bidding Zones, Delivery Hours and Sample Periods
################################################################################

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
hours <- 1:24
frameworks <- c("BIC", "AIC")
schemes <- c("Fixed", "Adaptive")

estimation_dates <- seq.Date(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
forecast_dates <- seq.Date(as.Date("2026-01-01"), as.Date("2026-11-06"), by = "day")
all_dates <- c(estimation_dates, forecast_dates)
n_train <- length(estimation_dates)
n_test <- length(forecast_dates)

################################################################################
# 1.6 Weekly Forecast Blocks
################################################################################

# Count seven-day blocks from 1 January, including weeks that cross a
# month boundary. The last block covers 5 and 6 November.
block_id <- 1L + (seq_len(n_test) - 1L) %/% settings$RefitDays
week_starts <- forecast_dates[!duplicated(block_id)]
weekly_blocks <- split(n_train + seq_len(n_test), block_id)
names(weekly_blocks) <- as.character(week_starts)
n_blocks <- length(weekly_blocks)

stopifnot(
  n_train == 731L, n_test == 310L, n_blocks == 45L,
  n_train >= settings$WindowDays,
  length(all_dates) == 1041L, all(diff(as.integer(all_dates)) == 1L),
  all(lengths(weekly_blocks) <= settings$RefitDays),
  identical(unlist(weekly_blocks, use.names = FALSE), n_train + seq_len(n_test))
)

################################################################################
# 1.7 Project Folders
################################################################################

out <- "04_Results/09_MarginalForecasting_Weekly365"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")

cpdir <- "06_Checkpoints/09_MarginalForecasting_Weekly365"
cache_dir <- file.path(cpdir, "Candidates")
checkpoint_path <- file.path(cpdir, "MarginalForecastingCheckpoint.rds")
manifest_path <- file.path(cpdir, "MarginalForecastingManifest.rds")
completion <- "07_Logs/09_MarginalForecasting_Weekly365_Completed.csv"

for (d in c(out, tab, fig, cpdir, cache_dir, dirname(completion))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d))
}

cache_dir <- normalizePath(cache_dir, winslash = "/", mustWork = TRUE)

################################################################################
# 1.8 Tables and Checkpoints
################################################################################

md5 <- function(path) {
  stopifnot(all(file.exists(path)))
  result <- unname(tools::md5sum(path))
  stopifnot(!anyNA(result))
  result
}

write_table <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

combine_rows <- function(x) {
  x <- Filter(
    function(a) {
      !is.null(a) &&
        is.data.frame(a) &&
        nrow(a) > 0L
    },
    x
  )
  if (!length(x)) {
    return(data.frame())
  }
  result <- do.call(rbind, x)
  rownames(result) <- NULL
  result
}

read_safe <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

save_safe <- function(x, path) {
  tmp <- tempfile(tmpdir = dirname(path), fileext = ".tmp")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(x, tmp)
  invisible(readRDS(tmp))
  backup <- paste0(path, ".previous")
  if (file.exists(path)) {
    stopifnot(file.copy(path, backup, overwrite = TRUE))
    stopifnot(unlink(path) == 0L)
  }
  if (!file.rename(tmp, path)) {
    if (file.exists(backup)) {
      file.copy(backup, path, overwrite = TRUE)
    }
    stop("Could not publish checkpoint: ", path)
  }
  invisible(path)
}

################################################################################
# 1.9 Dates, PIT Bounds and Numerical Checks
################################################################################

validate_dates <- function(actual, expected) {
  actual <- as.Date(actual)
  expected <- as.Date(expected)
  length(actual) == length(expected) &&
    !anyNA(actual) &&
    !anyNA(expected) &&
    !anyDuplicated(actual) &&
    !is.unsorted(actual) &&
    all(actual == expected)
}

clip_pit <- function(x) {
  stopifnot(all(is.finite(x)))
  result <- x
  result[result < settings$PITEpsilon] <- settings$PITEpsilon
  result[result > 1 - settings$PITEpsilon] <- 1 - settings$PITEpsilon
  result
}

maximum_error <- function(x, y) {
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

forecast_equal <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (
    length(x) != length(y) ||
    !length(x) ||
    any(!is.finite(x)) ||
    any(!is.finite(y))
  ) {
    return(FALSE)
  }
  tolerance <-
    settings$ForecastAbsoluteTolerance +
    settings$ForecastRelativeTolerance * pmax(abs(x), abs(y))
  all(abs(x - y) <= tolerance)
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  max(x)
}

extract_fit <- function(x) {
  if (inherits(x, "uGARCHfit")) {
    return(x)
  }
  if (is.list(x)) {
    for (nm in c("Fit", "fit", "ModelFit")) {
      if (inherits(x[[nm]], "uGARCHfit")) {
        return(x[[nm]])
      }
    }
  }
  stop("Could not recover a valid uGARCHfit object.")
}

assert_forecast_equal <- function(x, y, label) {
  if (!forecast_equal(x, y)) {
    error <- tryCatch(maximum_error(x, y), error = function(e) NA_real_)
    stop(label, " failed. Maximum absolute discrepancy: ", format(error, digits = 12))
  }
  invisible(TRUE)
}


################################################################################
# 2. INPUT DATA AND CHECKPOINTS
################################################################################

################################################################################
# 2.1 Source Files and Completion Records
################################################################################

source_paths <- c(
  Data = "02_ProcessedData/electricity_data.rds",
  Spreads = "02_ProcessedData/spreads_clean.rds",
  MarginalEstimation =
    "06_Checkpoints/02_MarginalModels/Windows_2027_fixed_seed/MarginalEstimationCheckpoint.rds",
  MarginalDiagnostics =
    "06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds",
  Direct = "06_Checkpoints/04_DirectSpreadModels/DirectSpreadCheckpoint.rds",
  Static =
    "06_Checkpoints/05_StaticBivariateCopulas/StaticBivariateCopulaCheckpoint.rds",
  Dynamic =
    "06_Checkpoints/06_DynamicBivariateCopulas/DynamicBivariateCopulaCheckpoint.rds",
  Multivariate =
    "06_Checkpoints/07_StaticMultivariateCopulas/StaticMultivariateCopulaCheckpoint.rds",
  DependenceDiagnostics =
    "06_Checkpoints/08_DependenceDiagnostics/DependenceDiagnosticsCheckpoint.rds"
)

source_logs <- c(
  MarginalEstimation = "07_Logs/02_MarginalModels_Completed.csv",
  MarginalDiagnostics = "07_Logs/03_MarginalDiagnostics_Completed.csv",
  Direct = "07_Logs/04_DirectSpreadModels_Completed.csv",
  Static = "07_Logs/05_StaticBivariateCopulas_Completed.csv",
  Dynamic = "07_Logs/06_DynamicBivariateCopulas_Completed.csv",
  Multivariate = "07_Logs/07_StaticMultivariateCopulas_Completed.csv",
  DependenceDiagnostics = "07_Logs/08_DependenceDiagnostics_Completed.csv"
)

stopifnot(all(file.exists(source_paths)), all(file.exists(source_logs)))
source_hashes <- setNames(md5(source_paths), names(source_paths))

################################################################################
# 2.2 File Checksums
################################################################################

check_hash <- function(source, expected, origin) {
  expected <- trimws(as.character(expected))
  if (
    length(expected) != 1L || is.na(expected) ||
    !grepl("^[a-fA-F0-9]{32}$", expected)
  ) {
    stop("Invalid historical checksum for ", source, " from ", origin)
  }
  actual <- source_hashes[[source]]
  if (!identical(tolower(expected), tolower(actual))) {
    stop(
      "Historical checkpoint checksum mismatch.",
      "\nSource: ", source,
      "\nOrigin: ", origin,
      "\nRecorded: ", expected,
      "\nActual: ", actual
    )
  }
  data.frame(
    Source = source,
    Origin = origin,
    RecordedMD5 = expected,
    ActualMD5 = actual,
    Valid = TRUE
  )
}

log_audit <- list()
provenance <- list()

for (nm in names(source_logs)) {
  record <- read.csv(source_logs[[nm]], stringsAsFactors = FALSE)
  stopifnot(
    nrow(record) == 1L,
    "Completed" %in% names(record),
    isTRUE(record$Completed)
  )
  checksum_fields <- intersect(
    c("CheckpointMD5", "CheckpointHash", "FinalCheckpointMD5"),
    names(record)
  )

  # A missing log checksum requires a match in a later checkpoint.
  for (field in checksum_fields) {
    provenance[[length(provenance) + 1L]] <-
      check_hash(
        source = nm,
        expected = record[[field]],
        origin = paste("Completion log:", field)
      )
  }
  log_audit[[nm]] <- data.frame(
    Source = nm,
    Completed = TRUE,
    ChecksumAvailable = length(checksum_fields) > 0L,
    ChecksumValid = if (length(checksum_fields)) TRUE else NA,
    MD5 = source_hashes[[nm]]
  )
  cat(
    sprintf(
      "%s | Completed: TRUE | Log checksum: %s\n",
      nm,
      if (length(checksum_fields)) "PASSED" else "Not recorded"
    )
  )
}

################################################################################
# 2.3 Saved Estimates and Diagnostics
################################################################################

electricity_data <- readRDS(source_paths[["Data"]])
marginal_estimation <- readRDS(source_paths[["MarginalEstimation"]])
marginal_diagnostics <- readRDS(source_paths[["MarginalDiagnostics"]])
dependence_diagnostics <- readRDS(source_paths[["DependenceDiagnostics"]])

stopifnot(
  isTRUE(marginal_estimation$EstimationCompleted),
  isTRUE(marginal_diagnostics$PITDiagnosticsCompleted),
  isTRUE(dependence_diagnostics$DiagnosticsCompleted),
  isTRUE(dependence_diagnostics$NumericalValidationCompleted),
  identical(dependence_diagnostics$OutOfSampleUsed, FALSE),
  nrow(marginal_estimation$SelectedModels) == 144L,
  nrow(marginal_diagnostics$SelectedModels) == 144L,
  nrow(dependence_diagnostics$PrimaryFlags) == 144L
)
original_manifest <- marginal_estimation$EstimationManifest

################################################################################
# 2.4 Consistency across Scripts 02-08
################################################################################

# Compare the estimation checkpoint with the checksum saved in Script 03.
provenance[[length(provenance) + 1L]] <-
  check_hash(
    source = "MarginalEstimation",
    expected = marginal_diagnostics$SourceMD5,
    origin = "Script 03 source checkpoint"
  )

# The Script 08 checkpoint records which files were used in Scripts 03-07.
downstream_fields <- c(
  MarginalDiagnostics = "MarginalCheckpointMD5",
  Direct = "DirectCheckpointMD5",
  Static = "StaticCheckpointMD5",
  Dynamic = "DynamicCheckpointMD5",
  Multivariate = "MultivariateCheckpointMD5"
)
for (nm in names(downstream_fields)) {
  provenance[[length(provenance) + 1L]] <-
    check_hash(
      source = nm,
      expected = dependence_diagnostics[[downstream_fields[[nm]]]],
      origin = paste("Script 08:", downstream_fields[[nm]])
    )
}

################################################################################
# 2.5 Processed Data and Auction Deadline
################################################################################

input_hashes <- original_manifest$InputMD5
if (is.null(input_hashes)) {
  input_hashes <- marginal_estimation$InputMD5
}
stopifnot(
  length(input_hashes) == 2L,
  all(grepl(
    "^[a-fA-F0-9]{32}$",
    as.character(input_hashes)
  ))
)

for (nm in c("Data", "Spreads")) {
  index <- which(tolower(as.character(input_hashes)) == tolower(source_hashes[[nm]]))
  if (length(index) != 1L) {
    stop(
      "Processed data checksum could not be matched ",
      "to the original marginal estimation inputs: ",
      nm
    )
  }
  provenance[[length(provenance) + 1L]] <-
    check_hash(nm, input_hashes[index], "Original marginal estimation input checksum")
}

stopifnot(
  is.data.frame(electricity_data),
  nrow(electricity_data) == 24984L,
  all(
    c("Date", "PH", "AuctionDate", "DSTAdjusted", zones) %in% names(electricity_data)
  ),
  !anyDuplicated(electricity_data[c("Date", "PH")]),
  all(vapply(electricity_data[zones], function(x) all(is.finite(x)), logical(1)))
)

# Check the noon bidding deadline in the Script 00 log when available.
# The earlier cutoff for selecting forecast runs is applied in the archive.
data_completion_path <- "07_Logs/00_DataPrep_Completed.csv"
cutoff_verified_from_log <- FALSE
if (file.exists(data_completion_path)) {
  data_log <- read.csv(data_completion_path, stringsAsFactors = FALSE)
  if ("Completed" %in% names(data_log)) {
    stopifnot(all(data_log$Completed))
  }
  cutoff_fields <- intersect(
    c("ForecastCutoff", "AuctionCutoff", "AuctionCutoffTime"),
    names(data_log)
  )
  for (nm in cutoff_fields) {
    recorded <- trimws(as.character(data_log[[nm]]))
    recorded <- recorded[!is.na(recorded) & nzchar(recorded)]
    if (length(recorded)) {
      stopifnot(all(recorded %in% c("12:00", "12:00:00", "12", "12.0")))
      cutoff_verified_from_log <- TRUE
    }
  }
}

################################################################################
# 2.6 Source Validation Summary
################################################################################

source_validation <- combine_rows(log_audit)
provenance_validation <- combine_rows(provenance)
source_validation$IntegrityValidated <-
  source_validation$Source %in% provenance_validation$Source
source_validation$ValidationMethod <- vapply(
  source_validation$Source,
  function(nm) {
    a <- provenance_validation[provenance_validation$Source == nm, , drop = FALSE]
    paste(unique(a$Origin), collapse = " | ")
  },
  character(1)
)

stopifnot(
  all(source_validation$Completed),
  all(source_validation$IntegrityValidated),
  all(provenance_validation$Valid),
  all(names(source_paths) %in% provenance_validation$Source)
)

source_validation_summary <- data.frame(
  SourceFiles = length(source_paths),
  CompletedSourceScripts = nrow(source_validation),
  CompletionLogChecksumsAvailable = sum(source_validation$ChecksumAvailable),
  CompletionLogChecksumsMissing = sum(!source_validation$ChecksumAvailable),
  HistoricalChecksumComparisons = nrow(provenance_validation),
  HistoricalChecksumFailures = sum(!provenance_validation$Valid),
  AllSourceFilesHistoricallyValidated = TRUE,
  ProcessedDataStructureValid = TRUE,
  AuctionCutoffVerifiedFromLog = cutoff_verified_from_log,
  Valid = TRUE
)

write_table(source_validation, "01_SourceCheckpointValidation")
write_table(provenance_validation, "01_SupplementarySourceProvenanceValidation")
write_table(source_validation_summary, "01_SupplementarySourceValidationSummary")
print(source_validation_summary, row.names = FALSE)

if (!cutoff_verified_from_log) {
  cat(
    "\nAuction cutoff not independently recovered from log.",
    "\nOriginal Script 00 timing validation remains applicable.\n"
  )
}

rm(dependence_diagnostics)
invisible(gc())
cat("\nSource checkpoint validation: passed\n")


################################################################################
# 3. ORIGINAL ESTIMATION FUNCTIONS
################################################################################

################################################################################
# 3.1 Functions and Settings from Script 02
################################################################################

required_functions <- c(
  "construct_model_spec",
  "minimum_root_modulus",
  "validate_model_fit",
  "estimate_model"
)
stopifnot(
  all(required_functions %in% names(original_manifest$Functions)),
  is.list(original_manifest$Settings)
)

# Load the saved estimation functions in a separate environment so that
# the original fitting controls remain distinct from the forecast settings.
original_env <- list2env(original_manifest$Settings, parent = .GlobalEnv)
for (nm in required_functions) {
  fn <- eval(
    parse(text = paste(original_manifest$Functions[[nm]], collapse = "\n")),
    envir = original_env
  )
  stopifnot(is.function(fn))
  assign(nm, fn, envir = original_env)
}

################################################################################
# 3.2 Package Version
################################################################################

if (!is.null(original_manifest$RugarchVersion)) {
  stopifnot(
    identical(
      as.character(packageVersion("rugarch")),
      as.character(original_manifest$RugarchVersion)
    )
  )
}
cat("\nOriginal estimation functions recovered: passed\n")


################################################################################
# 4. MARGINAL FORECAST INPUTS
################################################################################

################################################################################
# 4.1 Prices, Regressors and Delivery Dates
################################################################################

standardized_series <- marginal_estimation$StandardizedSeries
series_ids <- original_manifest$SeriesIDs
if (is.null(series_ids)) {
  series_ids <- names(standardized_series)
}
stopifnot(
  length(series_ids) == 144L,
  !anyDuplicated(series_ids),
  setequal(names(standardized_series), series_ids)
)

electricity_data$Date <- as.Date(electricity_data$Date)
forecast_inputs <- setNames(vector("list", 144L), series_ids)
input_audit <- list()

# Check the training data against the estimation inputs and align both
# samples with the original prices, auction dates and daylight-saving flags.
for (id in series_ids) {
  a <- standardized_series[[id]]
  zone <- as.character(a$Zone)
  ph <- as.integer(a$PH)
  train <- a$InSample
  test <- a$OutOfSample
  stopifnot(
    zone %in% zones,
    ph %in% hours,
    validate_dates(train$Date, estimation_dates),
    validate_dates(test$Date, forecast_dates),
    all(is.finite(train$Price)),
    all(is.finite(test$Price))
  )
  original_train <- original_manifest$EstimationInputs[[id]]$InSample
  stopifnot(maximum_error(train$Price, original_train$Price) == 0)
  regressors <- unique(unlist(a$RegressorSets, use.names = FALSE))
  if (length(regressors)) {
    stopifnot(
      all(regressors %in% names(original_train)),
      maximum_error(
        as.matrix(train[regressors]),
        as.matrix(original_train[regressors])
      ) == 0
    )
  }
  observed <- electricity_data[electricity_data$PH == ph, , drop = FALSE]
  observed <- observed[match(all_dates, observed$Date), , drop = FALSE]
  stopifnot(
    validate_dates(observed$Date, all_dates),
    maximum_error(c(train$Price, test$Price), observed[[zone]]) <= 1e-10,
    !anyNA(observed$DSTAdjusted),
    all(as.Date(observed$AuctionDate) == all_dates - 1L)
  )
  combined <- rbind(train, test)
  combined$Date <- all_dates
  rownames(combined) <- NULL
  if (length(regressors)) {
    stopifnot(all(is.finite(as.matrix(combined[regressors]))))
  }
  forecast_inputs[[id]] <- list(
    Zone = zone,
    StartIndex = 1L,
    PH = ph,
    Data = combined,
    RegressorSets = a$RegressorSets,
    ValidRegressorSets = a$ValidRegressorSets,
    ScalingParameters = a$ScalingParameters,
    DSTAdjusted = as.logical(observed$DSTAdjusted),
    AuctionDate = as.Date(observed$AuctionDate)
  )
  input_audit[[id]] <- data.frame(
    SeriesID = id,
    Zone = zone,
    PH = ph,
    InSampleObservations = nrow(train),
    OutOfSampleObservations = nrow(test),
    PriceReconstructionError = maximum_error(combined$Price, observed[[zone]]),
    OriginalScalingRetained = TRUE,
    OOSDSTAdjustedSlots = sum(observed$DSTAdjusted[n_train + seq_len(n_test)]),
    Valid = TRUE
  )
}

input_audit <- combine_rows(input_audit)
stopifnot(
  nrow(input_audit) == 144L,
  all(input_audit$Valid),
  !anyDuplicated(input_audit[c("Zone", "PH")]),
  sum(input_audit$OutOfSampleObservations) == 44640L
)
write_table(input_audit, "02_MarginalForecastInputValidation")
cat("\nMarginal forecasting inputs validated: passed\n")

################################################################################
# 4.2 Selected BIC and AIC Models
################################################################################

bic_fit_store <- marginal_diagnostics$SelectedFits
aic_fit_store <- marginal_diagnostics$AICFits
stopifnot(
  all(series_ids %in% names(bic_fit_store)),
  all(series_ids %in% names(aic_fit_store))
)

original_fits <- list(
  BIC = setNames(
    lapply(series_ids, function(id) extract_fit(bic_fit_store[[id]])),
    series_ids
  ),
  AIC = setNames(
    lapply(series_ids, function(id) extract_fit(aic_fit_store[[id]])),
    series_ids
  )
)

original_pits <- list(
  BIC = marginal_diagnostics$CopulaInputs,
  AIC = marginal_diagnostics$AICCopulaInputs$Six
)
model_grid <- original_manifest$ModelGrid
bic_selection <- marginal_diagnostics$SelectedModels
aic_selection <- marginal_diagnostics$AICAudit

stopifnot(
  all(
    c("ModelID", "p", "q", "P", "Q", "Distribution", "Xset") %in% names(model_grid)
  ),
  all(c("SeriesID", "ModelID") %in% names(bic_selection)),
  "SeriesID" %in% names(aic_selection),
  !anyDuplicated(bic_selection$SeriesID),
  setequal(bic_selection$SeriesID, series_ids)
)

################################################################################
# 4.3 AIC Model Identifiers
################################################################################

# Use the identifier in the AIC audit or recover it from the stored fit.
get_aic_model_id <- function(id) {
  row <- aic_selection[aic_selection$SeriesID == id, , drop = FALSE]
  stopifnot(nrow(row) == 1L)
  if ("Available" %in% names(row)) {
    stopifnot(isTRUE(row$Available))
  }
  possible_fields <- intersect(
    c(
      "AICModelID",
      "AIC_ModelID",
      "SelectedAICModelID",
      "ModelID",
      "SelectedModelID"
    ),
    names(row)
  )
  values <- unique(as.character(unlist(row[possible_fields], use.names = FALSE)))
  values <- values[!is.na(values) & values %in% model_grid$ModelID]
  if (length(values) == 1L) {
    return(values)
  }
  obj <- aic_fit_store[[id]]
  if (is.list(obj)) {
    for (field in c("ModelID", "CandidateID")) {
      value <- obj[[field]]
      if (length(value) == 1L && !is.na(value) && value %in% model_grid$ModelID) {
        return(as.character(value))
      }
    }
  }
  stop(
    "Could not uniquely identify AIC candidate: ",
    id,
    "\nAvailable AIC audit columns: ",
    paste(names(aic_selection), collapse = ", ")
  )
}

################################################################################
# 4.4 Specification Checks
################################################################################

validate_original_candidate <- function(fit, candidate, input) {
  stopifnot(
    inherits(fit, "uGARCHfit"),
    as.character(candidate$Distribution) == fit@model$modeldesc$distribution,
    as.numeric(fit@fit$convergence) == 0,
    all(is.finite(coef(fit))),
    all(is.finite(as.numeric(sigma(fit)))),
    all(as.numeric(sigma(fit)) > 0),
    as.numeric(persistence(fit)) < 1
  )
  pars <- coef(fit)
  orders <- c(
    AR = sum(grepl("^ar[0-9]+$", names(pars))),
    MA = sum(grepl("^ma[0-9]+$", names(pars))),
    ARCH = sum(grepl("^alpha[0-9]+$", names(pars))),
    GARCH = sum(grepl("^beta[0-9]+$", names(pars)))
  )
  stopifnot(
    orders["AR"] == candidate$p,
    orders["MA"] == candidate$q,
    orders["ARCH"] == candidate$P,
    orders["GARCH"] == candidate$Q,
    sum(grepl("^mxreg[0-9]+$", names(pars))) ==
      length(input$RegressorSets[[as.character(candidate$Xset)]])
  )
  invisible(TRUE)
}

specifications <- list()
for (framework in frameworks) {
  for (id in series_ids) {
    model_id <- if (framework == "BIC") {
      as.character(bic_selection$ModelID[match(id, bic_selection$SeriesID)])
    } else {
      get_aic_model_id(id)
    }
    candidate <- model_grid[model_grid$ModelID == model_id, , drop = FALSE]
    stopifnot(nrow(candidate) == 1L)
    input <- forecast_inputs[[id]]
    fit <- original_fits[[framework]][[id]]
    xset <- as.character(candidate$Xset)
    stopifnot(
      xset %in% names(input$RegressorSets),
      isTRUE(input$ValidRegressorSets[[xset]])
    )
    validate_original_candidate(fit, candidate, input)
    specifications[[length(specifications) + 1L]] <-
      data.frame(
        Framework = framework,
        SeriesID = id,
        Zone = input$Zone,
        PH = input$PH,
        ModelID = model_id,
        p = candidate$p,
        q = candidate$q,
        P = candidate$P,
        Q = candidate$Q,
        Distribution = as.character(candidate$Distribution),
        Xset = xset,
        RegressorCount = length(input$RegressorSets[[xset]]),
        OriginalLogLikelihood = as.numeric(likelihood(fit)),
        OriginalPersistence = as.numeric(persistence(fit)),
        Valid = TRUE
      )
  }
}

specifications <- combine_rows(specifications)
stopifnot(
  nrow(specifications) == 288L,
  !anyDuplicated(specifications[c("Framework", "SeriesID")])
)
write_table(specifications, "03_RecoveredMarginalSpecifications")
cat("\nRecovered marginal specifications: 288 / 288\n")


################################################################################
# 5. FORECASTING GRID AND REFIT DATES
################################################################################

################################################################################
# 5.1 Fixed and Weekly Forecasts
################################################################################

# Apply both coefficient schedules to each of the 288 selected models.
forecast_grid <- combine_rows(
  lapply(
    schemes,
    function(scheme) {
      a <- specifications
      a$Scheme <- scheme
      a$ForecastID <- paste(a$Framework, a$SeriesID, scheme, sep = "_")
      a
    }
  )
)

################################################################################
# 5.2 Rolling Estimation Windows
################################################################################

# Each estimation window ends one day before the first delivery date
# in its forecast block. There are 288 x 45 scheduled refits.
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
scheduled_refits <- sum(forecast_grid$Scheme == "Adaptive") * n_blocks

stopifnot(
  nrow(forecast_grid) == 576L, !anyDuplicated(forecast_grid$ForecastID),
  scheduled_refits == 12960L,
  setequal(forecast_grid$Zone, zones), setequal(forecast_grid$PH, hours),
  all(table(forecast_grid$Zone, forecast_grid$PH,
            forecast_grid$Scheme, forecast_grid$Framework) == 1L),
  weekly_schedule$EstimationStart[1] == as.Date("2025-01-01"),
  all(diff(as.integer(weekly_schedule$EstimationStart)) == settings$RefitDays),
  all(weekly_schedule$EstimationEnd + 1L == weekly_schedule$ForecastStart),
  all(as.integer(weekly_schedule$ForecastEnd - weekly_schedule$ForecastStart) + 1L ==
        weekly_schedule$ForecastObservations),
  sum(weekly_schedule$ForecastObservations) == n_test
)

write_table(forecast_grid, "04_MarginalForecastingGrid")
write_table(weekly_schedule, "05_WeeklyEstimationSchedule")
print(weekly_schedule, row.names = FALSE)


################################################################################
# 6. MODEL SPECIFICATION
################################################################################

################################################################################
# 6.1 Regressors in Each Rolling Window
################################################################################

# A market indicator can be constant throughout a 365-day window. An
# intercept absorbs its effect. Check the original list again at each refit.
rolling_input <- function(input, candidate, end_index) {
  first <- end_index - settings$WindowDays + 1L
  stopifnot(first >= 1L, end_index < nrow(input$Data))
  xset <- as.character(candidate$Xset)
  vars <- input$RegressorSets[[xset]]
  history <- input$Data[first:end_index, vars, drop = FALSE]
  constant <- vapply(history, function(x) all(x == x[1L]), logical(1))
  keep <- vars[!constant]
  if (length(keep)) {
    design <- cbind(1, as.matrix(history[keep]))
    if (qr(design)$rank < ncol(design)) {
      stop("Non-constant regressors are collinear in window ending ",
           input$Data$Date[end_index], " for ", input$Zone, " PH", input$PH)
    }
  }
  input$StartIndex <- first
  input$RegressorSets[[xset]] <- keep
  input$OmittedConstants <- paste(vars[constant], collapse = ",")
  input
}

################################################################################
# 6.2 Starting Values for Weekly Estimation
################################################################################

# Match slopes by regressor name. When a regressor becomes constant,
# add its previous contribution to the intercept for the starting values.
warm_start <- function(previous_fit, previous_input, input, candidate) {
  p <- coef(previous_fit)
  xset <- as.character(candidate$Xset)
  old <- previous_input$RegressorSets[[xset]]
  new <- input$RegressorSets[[xset]]
  if (identical(old, new)) return(as.list(p))
  ind <- grep("^mxreg[0-9]+$", names(p))
  stopifnot(length(ind) == length(old))
  slopes <- setNames(p[ind], old)
  dropped <- setdiff(old, new)
  if (length(dropped)) {
    x <- unlist(
      input$Data[input$StartIndex, dropped, drop = FALSE],
      use.names = FALSE
    )
    p["mu"] <- unname(p["mu"]) + sum(x * slopes[dropped])
  }
  if (length(ind)) p <- p[-ind]
  if (length(new)) {
    b <- slopes[new]
    b[is.na(b)] <- 0
    p <- c(p, setNames(unname(b), paste0("mxreg", seq_along(new))))
  }
  as.list(p)
}

################################################################################
# 6.3 Estimation Data and Selected Regressors
################################################################################

make_series <- function(input, end_index) {
  stopifnot(end_index >= n_train, end_index <= nrow(input$Data))
  list(
    Zone = input$Zone,
    PH = input$PH,
    InSample = input$Data[seq.int(input$StartIndex, end_index), , drop = FALSE],
    RegressorSets = input$RegressorSets,
    ValidRegressorSets = input$ValidRegressorSets
  )
}

get_candidate <- function(row) {
  candidate <- model_grid[model_grid$ModelID == row$ModelID, , drop = FALSE]
  stopifnot(nrow(candidate) == 1L)
  candidate
}

get_regressors <- function(input, candidate, indices) {
  variables <- input$RegressorSets[[as.character(candidate$Xset)]]
  if (!length(variables)) {
    return(NULL)
  }
  X <- as.matrix(input$Data[indices, variables, drop = FALSE])
  storage.mode(X) <- "double"
  stopifnot(all(is.finite(X)))
  X
}

################################################################################
# 6.4 Fixed Coefficients for Filtering
################################################################################

make_fixed_spec <- function(input, candidate, parameters, end_index) {
  spec <- original_env$construct_model_spec(candidate, make_series(input, end_index))
  setfixed(spec) <- as.list(parameters)
  actual <- unlist(spec@model$fixed.pars)
  stopifnot(
    setequal(names(actual), names(parameters)),
    maximum_error(actual[names(parameters)], parameters) == 0
  )
  spec
}


################################################################################
# 7. INNOVATION DISTRIBUTIONS
################################################################################

################################################################################
# 7.1 Shape and Skewness Parameters
################################################################################

distribution_parameters <- function(fit, distribution) {
  parameters <- coef(fit)
  shape <- if (distribution %in% c("std", "sstd")) {
    unname(parameters["shape"])
  } else {
    NA_real_
  }
  skew <- if (distribution == "sstd") {
    unname(parameters["skew"])
  } else {
    1
  }
  stopifnot(
    distribution %in% c("norm", "std", "sstd"),
    is.finite(skew),
    skew > 0
  )
  if (distribution != "norm") {
    stopifnot(is.finite(shape), shape > 2)
  }
  list(Shape = shape, Skew = skew)
}

################################################################################
# 7.2 Distribution Functions, Densities and Quantiles
################################################################################

innovation_cdf <- function(z, distribution, shape, skew) {
  if (distribution == "norm") {
    return(pnorm(z))
  }
  rugarch::pdist(
    distribution = distribution,
    q = z,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = skew
  )
}

innovation_density <- function(z, distribution, shape, skew) {
  if (distribution == "norm") {
    return(dnorm(z))
  }
  rugarch::ddist(
    distribution = distribution,
    y = z,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = skew
  )
}

innovation_quantile <- function(p, distribution, shape, skew) {
  if (distribution == "norm") {
    return(qnorm(p))
  }
  rugarch::qdist(
    distribution = distribution,
    p = p,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = skew
  )
}

################################################################################
# 7.3 Probability Integral Transforms
################################################################################

# Save the raw PIT and a bounded value for use in inverse distributions.
calculate_pit <- function(z, distribution, parameters) {
  u <- innovation_cdf(z, distribution, parameters$Shape, parameters$Skew)
  stopifnot(all(is.finite(u)), all(u >= 0 & u <= 1))
  list(Raw = u, Bounded = clip_pit(u))
}

################################################################################
# 7.4 Numerical Checks
################################################################################

test_probabilities <- c(0.001, 0.01, 0.05, 0.10, 0.50, 0.90, 0.95, 0.99, 0.999)
distribution_tests <- data.frame(
  Distribution = c("norm", "std", "std", "sstd", "sstd"),
  Shape = c(NA, 3.5, 8, 5.5, 8),
  Skew = c(1, 1, 1, 0.75, 1.25)
)

distribution_audit <- combine_rows(
  lapply(
    seq_len(nrow(distribution_tests)),
    function(i) {
      a <- distribution_tests[i, ]
      quantiles <- innovation_quantile(
        test_probabilities,
        a$Distribution,
        a$Shape,
        a$Skew
      )
      recovered <- innovation_cdf(quantiles, a$Distribution, a$Shape, a$Skew)
      density <- innovation_density(quantiles, a$Distribution, a$Shape, a$Skew)
      error <- maximum_error(recovered, test_probabilities)
      data.frame(
        Distribution = a$Distribution,
        Shape = a$Shape,
        Skew = a$Skew,
        MaximumCDFError = error,
        Valid = error <= 1e-6 && all(is.finite(density) & density > 0) &&
          all(diff(quantiles) > 0)
      )
    }
  )
)

stopifnot(all(distribution_audit$Valid))
write_table(distribution_audit, "06_InnovationDistributionValidation")
print(distribution_audit, row.names = FALSE)
cat("\nInnovation distribution validation: passed\n")


################################################################################
# 8. DAILY UPDATES OF THE CONDITIONAL MEAN AND VARIANCE
################################################################################

################################################################################
# 8.1 Filtering with a Given Set of Coefficients
################################################################################

# Keep the fitted coefficients fixed within each block. Let observed
# prices update the conditional states for subsequent dates.
filter_fixed_model <- function(
    input,
    candidate,
    parameters,
    estimation_end_index,
    filter_end_index
) {
  stopifnot(estimation_end_index >= n_train, filter_end_index >= estimation_end_index)
  spec <- make_fixed_spec(input, candidate, parameters, filter_end_index)
  y <- input$Data$Price[seq.int(input$StartIndex, filter_end_index)]
  rec_init <- original_env$fit_control$rec.init
  if (is.null(rec_init)) {
    rec_init <- "all"
  }
  args <- list(
    spec = spec,
    data = y,
    rec.init = rec_init
  )

  # Initialise the recursion using only the observations used for estimation.
  if (filter_end_index > estimation_end_index) {
    args$n.old <- estimation_end_index - input$StartIndex + 1L
  }
  filtered <- do.call(rugarch::ugarchfilter, args)
  mu <- as.numeric(fitted(filtered))
  sig <- as.numeric(sigma(filtered))
  residual <- as.numeric(residuals(filtered, standardize = FALSE))
  stopifnot(
    length(mu) == length(y),
    length(sig) == length(y),
    length(residual) == length(y),
    all(is.finite(mu)),
    all(is.finite(sig) & sig > 0)
  )
  assert_forecast_equal(residual, y - mu, "Filtered residual reconstruction")

  # Pad the series so that each index still refers to the same delivery date.
  before <- rep(NA_real_, input$StartIndex - 1L)
  list(
    Mean = c(before, mu),
    Sigma = c(before, sig),
    Residual = c(before, residual)
  )
}

################################################################################
# 8.2 Reconstruction of the Original Fit and PITs
################################################################################

# Reproduce the 731 in-sample conditional means, volatilities, residuals
# and PITs before generating forecasts for 2026.
validate_original_fit <- function(input, candidate, fit, framework) {
  filtered <- filter_fixed_model(input, candidate, coef(fit), n_train, n_train)
  original_mu <- as.numeric(fitted(fit))
  original_sigma <- as.numeric(sigma(fit))
  original_residual <- as.numeric(residuals(fit, standardize = FALSE))
  assert_forecast_equal(
    filtered$Mean,
    original_mu,
    "Original conditional mean reconstruction"
  )
  assert_forecast_equal(
    filtered$Sigma,
    original_sigma,
    "Original conditional sigma reconstruction"
  )
  assert_forecast_equal(
    filtered$Residual,
    original_residual,
    "Original residual reconstruction"
  )
  distribution <- as.character(candidate$Distribution)
  dp <- distribution_parameters(fit, distribution)
  u <- calculate_pit(filtered$Residual / filtered$Sigma, distribution, dp)$Bounded
  U <- original_pits[[framework]][[sprintf("PH%02d", input$PH)]]
  stopifnot(validate_dates(rownames(U), estimation_dates))
  assert_forecast_equal(u, U[, input$Zone], "Original marginal PIT reconstruction")
  data.frame(
    OriginalMeanError = maximum_error(filtered$Mean, original_mu),
    OriginalSigmaError = maximum_error(filtered$Sigma, original_sigma),
    OriginalResidualError = maximum_error(filtered$Residual, original_residual),
    OriginalPITError = maximum_error(u, U[, input$Zone]),
    OriginalFitReconstructed = TRUE
  )
}

################################################################################
# 8.3 One-Day-Ahead Forecasts and Timing Checks
################################################################################

# The first, middle and last dates in each block provide checks on the
# information used to forecast the conditional mean and volatility.
forecast_block <- function(
    input,
    candidate,
    fit,
    estimation_end_index,
    target_indices
) {
  stopifnot(
    length(target_indices) > 0L,
    all(target_indices > estimation_end_index),
    all(diff(target_indices) == 1L)
  )
  pars <- coef(fit)
  block_end <- max(target_indices)
  historical_indices <- seq.int(input$StartIndex, estimation_end_index)
  stopifnot(length(historical_indices) == length(sigma(fit)))
  filtered <- filter_fixed_model(
    input,
    candidate,
    pars,
    estimation_end_index,
    block_end
  )

  # Appending the forecast block must leave the historical states unchanged.
  assert_forecast_equal(
    filtered$Mean[historical_indices],
    fitted(fit),
    "Extended filter historical mean"
  )
  assert_forecast_equal(
    filtered$Sigma[historical_indices],
    sigma(fit),
    "Extended filter historical sigma"
  )
  reference_mean_error <- NA_real_
  reference_sigma_error <- NA_real_
  reference_validated <- FALSE

  # Check the first forecast after estimation against ugarchforecast.
  if (min(target_indices) == estimation_end_index + 1L) {
    reference <- rugarch::ugarchforecast(
      fitORspec = fit,
      n.ahead = 1L,
      n.roll = 0L,
      external.forecasts = list(
        mregfor = get_regressors(input, candidate, min(target_indices)),
        vregfor = NULL
      )
    )
    reference_mu <- as.numeric(fitted(reference))[1L]
    reference_sigma <- as.numeric(sigma(reference))[1L]
    reference_mean_error <- abs(filtered$Mean[min(target_indices)] - reference_mu)
    reference_sigma_error <- abs(
      filtered$Sigma[min(target_indices)] - reference_sigma
    )
    assert_forecast_equal(
      filtered$Mean[min(target_indices)],
      reference_mu,
      "Independent one-step conditional mean"
    )
    assert_forecast_equal(
      filtered$Sigma[min(target_indices)],
      reference_sigma,
      "Independent one-step conditional sigma"
    )
    reference_validated <- TRUE
  }

  # At the start, middle and end of the block, check that the forecast
  # depends only on information available before the auction.
  check_indices <- unique(
    target_indices[c(1L, ceiling(length(target_indices) / 2), length(target_indices))]
  )
  temporal_audit <- combine_rows(
    lapply(
      check_indices,
      function(j) {
        prefix <- filter_fixed_model(input, candidate, pars, estimation_end_index, j)

        # Raise the realised price by 1,000 EUR/MWh. The forecast mean
        # and volatility should stay the same.
        altered <- input
        altered$Data$Price[j] <- altered$Data$Price[j] + 1000
        perturbed <- filter_fixed_model(
          altered,
          candidate,
          pars,
          estimation_end_index,
          j
        )

        assert_forecast_equal(
          prefix$Mean[j],
          filtered$Mean[j],
          paste("Temporal mean prefix", all_dates[j])
        )
        assert_forecast_equal(
          prefix$Sigma[j],
          filtered$Sigma[j],
          paste("Temporal sigma prefix", all_dates[j])
        )
        assert_forecast_equal(
          prefix$Mean[j],
          perturbed$Mean[j],
          paste("Target-price mean perturbation", all_dates[j])
        )
        assert_forecast_equal(
          prefix$Sigma[j],
          perturbed$Sigma[j],
          paste("Target-price sigma perturbation", all_dates[j])
        )
        data.frame(
          Date = all_dates[j],
          EstimationEnd = all_dates[estimation_end_index],
          MeanPrefixError = abs(prefix$Mean[j] - filtered$Mean[j]),
          SigmaPrefixError = abs(prefix$Sigma[j] - filtered$Sigma[j]),
          MeanTargetPerturbationError = abs(prefix$Mean[j] - perturbed$Mean[j]),
          SigmaTargetPerturbationError = abs(prefix$Sigma[j] - perturbed$Sigma[j]),
          Valid = TRUE
        )
      }
    )
  )
  stopifnot(all(temporal_audit$Valid))
  list(
    ConditionalMean = filtered$Mean[target_indices],
    ConditionalSigma = filtered$Sigma[target_indices],
    TemporalAudit = temporal_audit,
    ReferenceMeanError = reference_mean_error,
    ReferenceSigmaError = reference_sigma_error,
    ReferenceValidated = reference_validated
  )
}


################################################################################
# 9. WEEKLY RE-ESTIMATION
################################################################################

################################################################################
# 9.1 Admissibility of Refitted Models
################################################################################

validate_refitted_model <- function(fit, candidate, input, n) {
  if (!inherits(fit, "uGARCHfit")) {
    return(FALSE)
  }
  result <- tryCatch(
    original_env$validate_model_fit(fit, candidate, n),
    error = function(e) e
  )
  if (inherits(result, "error")) {
    return(FALSE)
  }
  if (is.logical(result) && !isTRUE(result)) {
    return(FALSE)
  }
  if (is.list(result)) {
    for (nm in c("Valid", "Admissible", "Success")) {
      if (!is.null(result[[nm]])) {
        if (!isTRUE(result[[nm]])) {
          return(FALSE)
        }
      }
    }
  }

  tryCatch({
    validate_original_candidate(fit, candidate, input)
    p <- coef(fit)
    sig <- as.numeric(sigma(fit))
    persistence_value <- as.numeric(persistence(fit))
    distribution <- as.character(candidate$Distribution)
    stopifnot(
      fit@fit$convergence == 0,
      length(sig) == n,
      all(is.finite(p)),
      all(is.finite(sig) & sig > 0),
      is.finite(as.numeric(likelihood(fit))),
      is.finite(persistence_value),
      persistence_value >= 0,
      persistence_value < 1
    )

    # Check the AR and MA roots separately.
    ar <- p[grepl("^ar[0-9]+$", names(p))]
    ma <- p[grepl("^ma[0-9]+$", names(p))]
    if (length(ar)) {
      roots <- polyroot(c(1, -unname(ar)))
      stopifnot(all(Mod(roots) > 1 + settings$RootTolerance))
    }
    if (length(ma)) {
      roots <- polyroot(c(1, unname(ma)))
      stopifnot(all(Mod(roots) > 1 + settings$RootTolerance))
    }

    # Require a positive variance intercept and non-negative GARCH coefficients.
    alpha <- p[grepl("^alpha[0-9]+$", names(p))]
    beta <- p[grepl("^beta[0-9]+$", names(p))]
    stopifnot(
      is.finite(p["omega"]),
      p["omega"] > 0,
      all(alpha >= 0),
      all(beta >= 0)
    )
    distribution_parameters(fit, distribution)
    TRUE
  }, error = function(e) FALSE)
}

################################################################################
# 9.2 Estimation Attempts and Fallbacks
################################################################################

# Try the original estimation procedure first. If it fails, run three
# solvers from the previous estimates and retain the admissible fit with
# the highest likelihood. If none qualifies, keep the previous fit.
refit_marginal <- function(
    row,
    input,
    candidate,
    end_index,
    previous_fit,
    previous_input,
    seed
) {
  set.seed(seed, kind = "L'Ecuyer-CMRG")
  series <- make_series(input, end_index)
  n_window <- nrow(series$InSample)
  stopifnot(
    n_window == settings$WindowDays,
    all(as.Date(series$InSample$Date) == all_dates[input$StartIndex:end_index])
  )

  warnings <- character(0)
  result <- tryCatch(
    withCallingHandlers(
      original_env$estimate_model(candidate, series),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )

  initial_fit <- NULL
  if (!inherits(result, "error")) {
    initial_fit <- tryCatch(extract_fit(result), error = function(e) NULL)
  }
  valid <- validate_refitted_model(initial_fit, candidate, input, n_window)

  # Keep the original validity check from Script 02.
  if (is.list(result) && !inherits(result, "error")) {
    if (!is.null(result$Valid)) {
      valid <- valid && isTRUE(result$Valid)
    }
  }

  attempts <- list()
  attempts[[1L]] <- data.frame(
    Method = "OriginalEstimationProcedure",
    Valid = valid,
    LogLikelihood = if (valid) {
      as.numeric(likelihood(initial_fit))
    } else {
      NA_real_
    },
    Status = if (inherits(result, "error")) {
      conditionMessage(result)
    } else if (valid) {
      "Success"
    } else {
      paste("Original estimation not admissible", result$Status, collapse = " | ")
    },
    Warnings = paste(
      c(
        warnings,
        if (is.list(result)) {
          as.character(result$Warnings)
        } else {
          NULL
        }
      ),
      collapse = " | "
    )
  )

  if (valid) {
    solver <- "OriginalEstimationProcedure"
    if (is.list(result) && length(result$Solver) == 1L) {
      solver <- as.character(result$Solver)
    }
    return(list(
      Fit = initial_fit,
      Success = TRUE,
      Solver = solver,
      Attempts = combine_rows(attempts)
    ))
  }

  # Retry the selected specification with the previous fit as a starting point.
  valid_fits <- list()
  likelihoods <- numeric(0)
  extra_solvers <- c("nlminb", "solnp", "hybrid")
  for (solver in extra_solvers) {
    warnings <- character(0)
    fit <- tryCatch(
      withCallingHandlers({
        spec <- original_env$construct_model_spec(candidate, series)
        setstart(spec) <- warm_start(previous_fit, previous_input, input, candidate)
        solver_control <- original_env$solver_control
        fit_control <- original_env$fit_control
        if (is.null(solver_control)) {
          solver_control <- list()
        }
        if (is.null(fit_control)) {
          fit_control <- list()
        }
        rugarch::ugarchfit(
          spec = spec,
          data = series$InSample$Price,
          solver = solver,
          out.sample = 0L,
          solver.control = solver_control,
          fit.control = fit_control
        )
      },
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) e
    )

    valid <- validate_refitted_model(fit, candidate, input, n_window)
    ll <- if (valid) {
      as.numeric(likelihood(fit))
    } else {
      NA_real_
    }
    attempts[[length(attempts) + 1L]] <- data.frame(
      Method = paste0("WarmStart_", solver),
      Valid = valid,
      LogLikelihood = ll,
      Status = if (valid) {
        "Success"
      } else if (inherits(fit, "error")) {
        conditionMessage(fit)
      } else {
        "Admissibility validation failed"
      },
      Warnings = paste(warnings, collapse = " | ")
    )
    if (valid) {
      valid_fits[[solver]] <- fit
      likelihoods[solver] <- ll
    }
  }
  if (length(likelihoods)) {
    selected_solver <- names(likelihoods)[which.max(likelihoods)]
    return(list(
      Fit = valid_fits[[selected_solver]],
      Success = TRUE,
      Solver = paste0("WarmStart_", selected_solver),
      Attempts = combine_rows(attempts)
    ))
  }
  if (!settings$AllowAdaptiveFallback) {
    stop(
      "All weekly refits failed for ",
      row$ForecastID,
      " at ",
      all_dates[end_index]
    )
  }
  list(
    Fit = previous_fit,
    Success = FALSE,
    Solver = "PreviousAdmissibleFit",
    Attempts = combine_rows(attempts)
  )
}


################################################################################
# 10. MARGINAL FORECAST RECORDS
################################################################################

################################################################################
# 10.1 Price Distributions and Realised Innovations
################################################################################

# Use the forecast mean and standard deviation to convert innovation
# quantiles to prices. The realised price determines the forecast error,
# PIT and log density once the auction has cleared.
make_forecast_records <- function(
    row,
    input,
    candidate,
    fit,
    block,
    target_indices,
    estimation_end_index,
    refit_success,
    fallback
) {
  distribution <- as.character(candidate$Distribution)
  dp <- distribution_parameters(fit, distribution)
  y <- input$Data$Price[target_indices]
  mu <- block$ConditionalMean
  sig <- block$ConditionalSigma
  innovation <- y - mu
  standardized_innovation <- innovation / sig
  u <- calculate_pit(standardized_innovation, distribution, dp)
  log_density <- if (distribution == "norm") {
    dnorm(standardized_innovation, log = TRUE) - log(sig)
  } else {
    density <- innovation_density(
      standardized_innovation,
      distribution,
      dp$Shape,
      dp$Skew
    )
    stopifnot(all(is.finite(density)), all(density > 0))
    log(density) - log(sig)
  }
  lower95 <- mu + sig * innovation_quantile(0.025, distribution, dp$Shape, dp$Skew)
  upper95 <- mu + sig * innovation_quantile(0.975, distribution, dp$Shape, dp$Skew)
  persistence_value <- as.numeric(persistence(fit))
  stopifnot(
    all(is.finite(mu)),
    all(is.finite(sig) & sig > 0),
    all(is.finite(sig^2)),
    all(is.finite(standardized_innovation)),
    all(is.finite(log_density)),
    all(is.finite(lower95)),
    all(is.finite(upper95)),
    all(lower95 < upper95),
    is.finite(persistence_value),
    persistence_value < 1,
    all(all_dates[estimation_end_index] < all_dates[target_indices]),
    all(input$AuctionDate[target_indices] == all_dates[target_indices] - 1L)
  )
  data.frame(
    ForecastID = row$ForecastID,
    Framework = row$Framework,
    Scheme = row$Scheme,
    SeriesID = row$SeriesID,
    ModelID = row$ModelID,
    Zone = row$Zone,
    PH = row$PH,
    Date = all_dates[target_indices],
    ForecastOrigin = input$AuctionDate[target_indices],
    ForecastMonth = format(all_dates[target_indices], "%Y-%m"),
    Week = as.character(week_starts[block_id[target_indices - n_train]]),
    EstimationStart = all_dates[input$StartIndex],
    EstimationEnd = all_dates[estimation_end_index],
    StateInformationEnd = all_dates[target_indices] - 1L,
    EstimationObservations = estimation_end_index - input$StartIndex + 1L,
    ParameterAgeDays = as.integer(
      all_dates[target_indices] - all_dates[estimation_end_index]
    ),
    p = candidate$p,
    q = candidate$q,
    P = candidate$P,
    Q = candidate$Q,
    Xset = as.character(candidate$Xset),
    Distribution = distribution,
    Shape = dp$Shape,
    Skew = dp$Skew,
    Persistence = persistence_value,
    RealizedPrice = y,
    ConditionalMean = mu,
    ConditionalSigma = sig,
    ConditionalVariance = sig^2,
    Innovation = innovation,
    StandardizedInnovation = standardized_innovation,
    PITRaw = u$Raw,
    PIT = u$Bounded,
    PITClipped = u$Raw != u$Bounded,
    LogDensity = log_density,
    Lower95 = lower95,
    Upper95 = upper95,
    DSTAdjusted = input$DSTAdjusted[target_indices],
    BacktestEligible = !input$DSTAdjusted[target_indices],
    WeeklyRefitSuccessful = refit_success,
    AdaptiveFallback = fallback,
    Valid = TRUE
  )
}


################################################################################
# 11. FORECASTS BY MARKET, HOUR AND MODEL
################################################################################

################################################################################
# 11.1 Fixed and Weekly Coefficient Updates
################################################################################

# Start with the 2024-2025 fit. A successful refit replaces the active
# coefficients and estimation dates. After an unsuccessful refit the filter
# still incorporates new prices through the day before delivery.
run_route <- function(row) {
  started <- Sys.time()
  id <- row$SeriesID
  input <- forecast_inputs[[id]]
  candidate <- get_candidate(row)
  original_fit <- original_fits[[row$Framework]][[id]]
  active_fit <- original_fit
  active_end <- n_train
  active_input <- input
  active_input$OmittedConstants <- ""

  reconstruction <- validate_original_fit(
    input,
    candidate,
    original_fit,
    row$Framework
  )

  blocks <- if (row$Scheme == "Fixed") {
    list(Fixed = n_train + seq_len(n_test))
  } else {
    weekly_blocks
  }
  forecasts <- list()
  coefficients <- list()
  temporal_audits <- list()
  weekly_audits <- list()
  attempt_audits <- list()
  weekly_parameters <- list()
  reference_mean_errors <- numeric(0)
  reference_sigma_errors <- numeric(0)
  reference_checks <- 0L

  for (m in seq_along(blocks)) {
    key <- names(blocks)[m]
    target_indices <- blocks[[m]]
    intended_end <- min(target_indices) - 1L
    attempted <- row$Scheme == "Adaptive"
    success <- NA
    fallback <- FALSE
    solver <- "OriginalFit"

    if (attempted) {
      seed <- settings$Seed +
        match(id, series_ids) * 100L +
        match(row$Framework, frameworks) * 100000L + m
      rolling <- rolling_input(input, candidate, intended_end)
      refit <- refit_marginal(
        row,
        rolling,
        candidate,
        intended_end,
        active_fit,
        active_input,
        seed
      )

      success <- isTRUE(refit$Success)
      fallback <- !success
      solver <- refit$Solver

      # A failed refit leaves the previous window and coefficients in place.
      if (success) {
        active_fit <- refit$Fit
        active_input <- rolling
        active_end <- intended_end
      }

      attempt_audits[[key]] <- cbind(
        ForecastID = row$ForecastID,
        Framework = row$Framework,
        SeriesID = id,
        Week = key,
        refit$Attempts
      )
    }

    stopifnot(active_end < min(target_indices), active_end <= intended_end)
    block <- forecast_block(
      active_input,
      candidate,
      active_fit,
      active_end,
      target_indices
    )
    records <- make_forecast_records(
      row,
      active_input,
      candidate,
      active_fit,
      block,
      target_indices,
      active_end,
      success,
      fallback
    )
    forecasts[[key]] <- records

    pars <- coef(active_fit)
    xset <- as.character(candidate$Xset)
    active_vars <- active_input$RegressorSets[[xset]]
    terms <- names(pars)
    reg_index <- grep("^mxreg[0-9]+$", terms)
    stopifnot(length(reg_index) == length(active_vars))
    terms[reg_index] <- active_vars
    parameter_key <- if (row$Scheme == "Fixed") {
      "Original"
    } else {
      key
    }
    weekly_parameters[[parameter_key]] <- pars
    coefficients[[key]] <- data.frame(
      ForecastID = row$ForecastID,
      Framework = row$Framework,
      Scheme = row$Scheme,
      SeriesID = id,
      EffectiveFrom = min(records$Date),
      EffectiveUntil = max(records$Date),
      EstimationStart = all_dates[active_input$StartIndex],
      EstimationEnd = all_dates[active_end],
      Parameter = names(pars),
      Term = terms,
      Estimate = as.numeric(pars)
    )

    temporal_audits[[key]] <- cbind(
      ForecastID = row$ForecastID,
      Framework = row$Framework,
      Scheme = row$Scheme,
      SeriesID = id,
      Week = key,
      block$TemporalAudit
    )
    if (row$Scheme == "Adaptive") {
      weekly_audits[[key]] <- data.frame(
        ForecastID = row$ForecastID,
        Framework = row$Framework,
        SeriesID = id,
        Zone = row$Zone,
        PH = row$PH,
        Week = key,
        ModelID = row$ModelID,
        RefitAttempted = attempted,
        RefitSuccessful = success,
        Fallback = fallback,
        Solver = solver,
        ForecastStart = min(records$Date),
        ForecastEnd = max(records$Date),
        IntendedEstimationStart = all_dates[rolling$StartIndex],
        ActualEstimationStart = all_dates[active_input$StartIndex],
        AttemptedOmittedConstants = rolling$OmittedConstants,
        ActiveOmittedConstants = active_input$OmittedConstants,
        ActiveRegressors = paste(active_vars, collapse = ","),
        OriginalFitFallback = fallback && active_input$StartIndex == 1L,
        MaxParameterAgeDays = max(records$ParameterAgeDays),
        IntendedEstimationEnd = all_dates[intended_end],
        ActualEstimationEnd = all_dates[active_end],
        EstimationObservations = active_end - active_input$StartIndex + 1L,
        ForecastObservations = nrow(records),
        LogLikelihood = as.numeric(likelihood(active_fit)),
        Persistence = records$Persistence[1L],
        Shape = records$Shape[1L],
        Skew = records$Skew[1L],
        ReferenceForecastValidated = block$ReferenceValidated,
        Valid = TRUE
      )
    }
    if (block$ReferenceValidated) {
      reference_checks <- reference_checks + 1L
      reference_mean_errors <- c(reference_mean_errors, block$ReferenceMeanError)
      reference_sigma_errors <- c(reference_sigma_errors, block$ReferenceSigmaError)
    }
  }
  records <- combine_rows(forecasts)
  temporal_audit <- combine_rows(temporal_audits)
  refit_audit <- combine_rows(weekly_audits)
  stopifnot(
    nrow(records) == n_test,
    validate_dates(records$Date, forecast_dates),
    all(records$Valid),
    all(temporal_audit$Valid)
  )
  if (row$Scheme == "Adaptive") {
    stopifnot(
      nrow(refit_audit) == n_blocks,
      all(refit_audit$RefitAttempted),
      all(refit_audit$ForecastStart == week_starts),
      all(refit_audit$ForecastObservations == lengths(weekly_blocks)),
      all(refit_audit$IntendedEstimationStart == week_starts - settings$WindowDays),
      all(refit_audit$IntendedEstimationEnd == week_starts - 1L)
    )
    last_end <- max(estimation_dates)
    last_start <- min(estimation_dates)
    for (j in seq_len(n_blocks)) {
      if (refit_audit$RefitSuccessful[j]) {
        last_end <- refit_audit$IntendedEstimationEnd[j]
        last_start <- refit_audit$IntendedEstimationStart[j]
      }
      stopifnot(refit_audit$ActualEstimationStart[j] == last_start,
                refit_audit$ActualEstimationEnd[j] == last_end)
    }
    stopifnot(
      all(records$EstimationEnd == refit_audit$ActualEstimationEnd[block_id]),
      all(records$EstimationStart == refit_audit$ActualEstimationStart[block_id]),
      all(records$AdaptiveFallback == refit_audit$Fallback[block_id])
    )
  }
  summary <- cbind(
    row,
    reconstruction,
    data.frame(
      Observations = nrow(records),
      EligibleObservations = sum(records$BacktestEligible),
      PITClips = sum(records$PITClipped),
      WeeklyRefits = sum(refit_audit$RefitAttempted),
      SuccessfulRefits = sum(refit_audit$RefitSuccessful, na.rm = TRUE),
      FailedRefits = sum(refit_audit$Fallback),
      FallbackObservations = sum(records$AdaptiveFallback),
      ReferenceForecastChecks = reference_checks,
      MaximumReferenceMeanError = safe_max(reference_mean_errors),
      MaximumReferenceSigmaError = safe_max(reference_sigma_errors),
      TemporalChecks = nrow(temporal_audit),
      RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
    )
  )
  summary$Valid <- TRUE
  list(
    Summary = summary,
    Forecasts = records,
    Coefficients = combine_rows(coefficients),
    TemporalAudit = temporal_audit,
    RefitAudit = if (nrow(refit_audit)) {
      refit_audit
    } else {
      NULL
    },
    RefitAttempts = if (length(attempt_audits)) {
      combine_rows(attempt_audits)
    } else {
      NULL
    },
    WeeklyParameters = weekly_parameters
  )
}


################################################################################
# 12. FORECAST CHECKPOINTS AND RECOVERY
################################################################################

################################################################################
# 12.1 Forecasting Manifest
################################################################################

# The manifest records the inputs, specifications, schedule, functions
# and package versions used to generate the forecasts.
forecast_function_names <- c(
  "validate_dates",
  "clip_pit",
  "maximum_error",
  "forecast_equal",
  "assert_forecast_equal",
  "safe_mean",
  "safe_max",
  "combine_rows",
  "save_safe",
  "read_safe",
  "extract_fit",
  "make_series",
  "rolling_input",
  "warm_start",
  "get_candidate",
  "get_regressors",
  "make_fixed_spec",
  "validate_original_candidate",
  "distribution_parameters",
  "innovation_cdf",
  "innovation_density",
  "innovation_quantile",
  "calculate_pit",
  "filter_fixed_model",
  "validate_original_fit",
  "forecast_block",
  "validate_refitted_model",
  "refit_marginal",
  "make_forecast_records",
  "run_route"
)
manifest <- list(
  SourceMD5 = source_hashes,
  Settings = settings,
  ForecastGrid = forecast_grid,
  WeeklySchedule = weekly_schedule,
  EstimationDates = estimation_dates,
  ForecastDates = forecast_dates,
  OriginalEstimationSettings = original_manifest$Settings,
  OriginalEstimationFunctions = original_manifest$Functions[required_functions],
  ForecastFunctions = setNames(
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
    function(p) as.character(packageVersion(p))
  )
)

################################################################################
# 12.2 Archiving Incompatible Forecasts
################################################################################

# Preserve the files from an incompatible unfinished run before restarting.
archive_incompatible_run <- function(reason) {
  stopifnot(!file.exists(checkpoint_path), !file.exists(completion))
  archive_root <- file.path(cpdir, "ArchivedForecastingRuns")
  dir.create(archive_root, recursive = TRUE, showWarnings = FALSE)
  archive_target <- tempfile(
    pattern = paste0("PreviousRun_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
    tmpdir = archive_root
  )
  dir.create(archive_target, recursive = TRUE)
  stopifnot(dir.exists(archive_target))
  existing_candidates <- list.files(
    cache_dir,
    all.files = TRUE,
    no.. = TRUE,
    full.names = TRUE
  )
  candidate_count <- length(list.files(cache_dir, pattern = "\\.rds$"))

  # Move the manifest and the individual forecasts together.
  old_objects <- c(cache_dir, manifest_path, paste0(manifest_path, ".previous"))
  old_objects <- old_objects[file.exists(old_objects)]
  destinations <- file.path(archive_target, basename(old_objects))
  moved <- logical(length(old_objects))
  for (i in seq_along(old_objects)) {
    moved[i] <- file.rename(old_objects[i], destinations[i])
    if (!moved[i]) {
      # Restore the files already moved if the archive is incomplete.
      completed_moves <- which(moved)
      if (length(completed_moves)) {
        for (j in rev(completed_moves)) {
          restored <- file.rename(destinations[j], old_objects[j])
          if (!restored) {
            warning("Restore failed. Preserved object remains at: ", destinations[j])
          }
        }
      }
      stop("Could not safely archive incompatible run: ", old_objects[i])
    }
  }

  # Start with an empty folder for the new forecast files.
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(
    dir.exists(cache_dir),
    length(list.files(cache_dir, all.files = TRUE, no.. = TRUE)) == 0L,
    !file.exists(manifest_path)
  )
  archival_record <- data.frame(
    ArchivedAt = as.character(Sys.time()),
    Reason = reason,
    ArchiveDirectory = archive_target,
    ArchivedCandidateCheckpoints = candidate_count,
    ArchivedCandidateFiles = length(existing_candidates),
    PreviousManifestArchived = file.exists(
      file.path(archive_target, basename(manifest_path))
    ),
    SourceCheckpointsModified = FALSE
  )
  write.csv(
    archival_record,
    file.path(archive_target, "ArchivalRecord.csv"),
    row.names = FALSE
  )
  cat("\n============================================================\n")
  cat("PREVIOUS FORECASTING RUN ARCHIVED\n")
  cat("============================================================\n")
  print(archival_record, row.names = FALSE)
  cat("\nArchived files remain available.\n")
  cat("Previous source checkpoints modified: FALSE\n")
  archival_record
}

################################################################################
# 12.3 Recovery of Interrupted Runs
################################################################################

archival_record <- data.frame(
  ArchivedAt = NA_character_,
  Reason = "No archival required",
  ArchiveDirectory = NA_character_,
  ArchivedCandidateCheckpoints = 0L,
  ArchivedCandidateFiles = 0L,
  PreviousManifestArchived = FALSE,
  SourceCheckpointsModified = FALSE
)
existing_candidates <- list.files(cache_dir, all.files = TRUE, no.. = TRUE)

if (file.exists(manifest_path)) {
  previous_manifest <- read_safe(manifest_path)
  if (identical(previous_manifest, manifest)) {
    cat("\nCompatible forecasting manifest recovered.\n")
    cat(
      "Existing candidate checkpoints:",
      length(list.files(cache_dir, pattern = "\\.rds$")),
      "\n"
    )
  } else {
    cat("\nIncompatible forecasting manifest detected.\n")
    if (is.list(previous_manifest)) {
      manifest_fields <- union(names(previous_manifest), names(manifest))
      changed_fields <- manifest_fields[
        !vapply(
          manifest_fields,
          function(nm) {
            identical(previous_manifest[[nm]], manifest[[nm]])
          },
          logical(1)
        )
      ]
      cat("\nChanged manifest components:\n")
      print(changed_fields)
    }
    archival_record <- archive_incompatible_run("Incompatible forecasting manifest")
    save_safe(manifest, manifest_path)
    cat("\nNew forecasting manifest created.\n")
  }
} else {
  if (length(existing_candidates)) {
    archival_record <- archive_incompatible_run(
      "Candidate files without a compatible manifest"
    )
  }
  save_safe(manifest, manifest_path)
  cat("\nNew forecasting manifest created.\n")
}

stopifnot(
  file.exists(manifest_path),
  identical(readRDS(manifest_path), manifest),
  dir.exists(cache_dir)
)
manifest_hash <- md5(manifest_path)
write_table(archival_record, "06_SupplementaryManifestRecoveryAudit")

cat("\nForecasting manifest MD5:", manifest_hash, "\n")
cat(
  "Compatible candidate checkpoints:",
  length(list.files(cache_dir, pattern = "\\.rds$")),
  "\n"
)
cat(
  "Previous incompatible run archived:",
  !is.na(archival_record$ArchiveDirectory),
  "\n"
)
cat("\nForecasting manifest validation: passed\n")

################################################################################
# 12.4 Individual Forecast Checkpoints
################################################################################

# Reuse a completed series only when the manifest and forecast ID match.
run_forecast_task <- function(row) {
  id <- row$ForecastID
  path <- file.path(cache_dir, paste0(id, ".rds"))
  signature <- list(Manifest = manifest_hash, ForecastID = id)
  tryCatch({
    previous <- read_safe(path)
    if (
      !is.null(previous) &&
      identical(previous$Signature, signature) &&
      isTRUE(previous$Result$Summary$Valid) &&
      nrow(previous$Result$Forecasts) == n_test &&
      validate_dates(previous$Result$Forecasts$Date, forecast_dates) &&
      all(previous$Result$Forecasts$Valid) &&
      all(previous$Result$TemporalAudit$Valid)
    ) {
      return(list(
        Success = TRUE,
        Result = previous$Result,
        Recovered = TRUE
      ))
    }
    result <- run_route(row)
    stopifnot(
      isTRUE(result$Summary$Valid),
      nrow(result$Forecasts) == n_test,
      all(result$Forecasts$Valid),
      all(result$TemporalAudit$Valid)
    )
    save_safe(list(Signature = signature, Result = result), path)
    list(
      Success = TRUE,
      Result = result,
      Recovered = FALSE
    )
  },
  error = function(e) {
    list(Success = FALSE, Error = conditionMessage(e))
  })
}


################################################################################
# 13. PARALLEL FORECASTING
################################################################################

################################################################################
# 13.1 Worker Setup and Forecast Batches
################################################################################

# Each worker processes a complete series so that weekly refits and
# fallbacks follow delivery dates in order.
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
  parallel::clusterSetRNGStream(cl, iseed = settings$Seed)
  objects <- unique(c(
    forecast_function_names,
    "run_forecast_task",
    "original_env",
    "original_pits",
    "settings",
    "zones",
    "hours",
    "frameworks",
    "schemes",
    "series_ids",
    "forecast_inputs",
    "original_fits",
    "model_grid",
    "all_dates",
    "forecast_dates",
    "estimation_dates",
    "week_starts", "block_id", "weekly_blocks", "n_blocks",
    "n_train",
    "n_test",
    "manifest_hash",
    "cache_dir"
  ))
  parallel::clusterExport(cl, varlist = objects, envir = .GlobalEnv)
  results <- setNames(vector("list", nrow(grid)), grid$ForecastID)
  recovered <- logical(nrow(grid))
  started <- Sys.time()
  batches <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid)) / workers))
  for (batch in batches) {
    rows <- lapply(batch, function(i) grid[i, , drop = FALSE])
    batch_results <- parallel::parLapplyLB(cl, rows, run_forecast_task)
    failures <- list()
    for (k in seq_along(batch)) {
      i <- batch[k]
      row <- rows[[k]]
      result <- batch_results[[k]]
      elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
      if (isTRUE(result$Success)) {
        results[[row$ForecastID]] <- result$Result
        recovered[i] <- result$Recovered
        sm <- result$Result$Summary
        cat(
          sprintf(
            paste0(
              "[%03d/%03d] %s | %s | ",
              "N=%d | Refits=%d/%d | ",
              "Fallbacks=%d | %s | %.2f min\n"
            ),
            i,
            nrow(grid),
            row$ForecastID,
            row$Distribution,
            sm$Observations,
            sm$SuccessfulRefits,
            sm$WeeklyRefits,
            sm$FailedRefits,
            if (result$Recovered) "Recovered" else "Completed",
            elapsed
          )
        )
      } else {
        failures[[length(failures) + 1L]] <- data.frame(
          ForecastID = row$ForecastID,
          Framework = row$Framework,
          Scheme = row$Scheme,
          SeriesID = row$SeriesID,
          Error = result$Error
        )
        cat(
          sprintf(
            "[%03d/%03d] FAILED: %s | %s\n",
            i,
            nrow(grid),
            row$ForecastID,
            result$Error
          )
        )
      }
      flush.console()
    }
    if (length(failures)) {
      write_table(combine_rows(failures), "Supplementary_UnresolvedForecastRoutes")
      stop(
        "Unresolved forecasting routes detected. ",
        "Completed candidate checkpoints preserved. ",
        "Inspect Supplementary_UnresolvedForecastRoutes.csv."
      )
    }
  }
  list(Results = results, Recovered = recovered)
}

################################################################################
# 13.2 Execution of the Forecast Grid
################################################################################

cat("\nForecasting routes: 576\n")
cat("Fixed forecasting routes: 288\n")
cat("Adaptive forecasting routes: 288\n")
cat("Scheduled weekly refits:", scheduled_refits, "\n")
cat("Parallel workers:", settings$Workers, "\n")

forecast_execution <- run_forecast_grid(forecast_grid)
forecast_fits <- forecast_execution$Results
recovery_status <- forecast_execution$Recovered


################################################################################
# 14. COMBINED FORECASTS AND ESTIMATION RECORDS
################################################################################

################################################################################
# 14.1 Forecasts, Coefficients and Timing Checks
################################################################################

collect_result <- function(field) {
  combine_rows(lapply(forecast_fits, function(x) x[[field]]))
}

forecast_results <- collect_result("Summary")
forecast_records <- collect_result("Forecasts")
coefficient_records <- collect_result("Coefficients")
temporal_audit <- collect_result("TemporalAudit")
refit_audit <- collect_result("RefitAudit")
refit_attempts <- collect_result("RefitAttempts")

weekly_parameters <- lapply(forecast_fits, function(x) x$WeeklyParameters)
forecast_results$RecoveredFromCheckpoint <- recovery_status

stopifnot(
  nrow(forecast_results) == 576L,
  all(forecast_results$Valid),
  nrow(forecast_records) == 178560L,
  all(forecast_records$Valid),
  nrow(refit_audit) == scheduled_refits,
  sum(refit_audit$RefitAttempted) == scheduled_refits,
  all(temporal_audit$Valid),
  !anyDuplicated(forecast_records[c("ForecastID", "Date")])
)

################################################################################
# 14.2 Forecast and Refit Tables
################################################################################

write_table(forecast_results, "07_MarginalForecastingResults")
write_table(temporal_audit, "08_TemporalInformationAudit")
write_table(refit_audit, "09_WeeklyRefitAudit")
write_table(refit_attempts, "10_WeeklyRefitAttempts")
write_table(coefficient_records, "11_ForecastingCoefficientPaths")
cat("\nComplete forecasting grid: passed\n")


################################################################################
# 15. FORECAST VALIDATION
################################################################################

################################################################################
# 15.1 Estimation Windows and Fallbacks
################################################################################

# For successful refits, compare the actual estimation dates with the
# planned 365-day window. For fallbacks, retain the previous fit dates.
adaptive_rows <- subset(forecast_records, Scheme == "Adaptive")
good_rows <- subset(adaptive_rows, !AdaptiveFallback)
fixed_rows <- subset(forecast_records, Scheme == "Fixed")
planned_start <- as.Date(good_rows$Week)

stopifnot(
  nrow(adaptive_rows) == 288L * n_test,
  all(fixed_rows$EstimationStart == min(estimation_dates)),
  all(fixed_rows$EstimationObservations == n_train),
  all(good_rows$EstimationStart == planned_start - settings$WindowDays),
  all(good_rows$EstimationEnd == planned_start - 1L),
  all(good_rows$EstimationObservations == settings$WindowDays),
  all(good_rows$ParameterAgeDays %in% seq_len(settings$RefitDays)),
  all(adaptive_rows$EstimationObservations ==
        as.integer(adaptive_rows$EstimationEnd - adaptive_rows$EstimationStart) + 1L),
  sum(adaptive_rows$AdaptiveFallback) ==
    sum(refit_audit$ForecastObservations[refit_audit$Fallback]),
  all(temporal_audit$Valid)
)

window_audit <- data.frame(
  WindowDays = settings$WindowDays,
  RefitDays = settings$RefitDays,
  Blocks = n_blocks,
  ScheduledRefits = scheduled_refits,
  Accepted = sum(refit_audit$RefitSuccessful),
  Retained = sum(refit_audit$Fallback),
  OriginalFitFallbacks = sum(refit_audit$OriginalFitFallback),
  AffectedForecasts = sum(adaptive_rows$AdaptiveFallback),
  MaxParameterAgeDays = max(adaptive_rows$ParameterAgeDays),
  Valid = TRUE
)

write_table(window_audit, "12_RollingWindowAudit")
print(window_audit, row.names = FALSE)

if (any(refit_audit$Fallback)) {
  warning("Retained earlier coefficients for ", sum(refit_audit$Fallback),
          " weekly blocks. Inspect 14_AdaptiveRefittingFallbacks.csv.")
}

rm(adaptive_rows, fixed_rows, good_rows, planned_start)

################################################################################
# 15.2 Information Available at the Forecast Origin
################################################################################

# The conditional state includes prices through the preceding day even
# when the most recent admissible coefficients are older.
stopifnot(
  all(forecast_records$EstimationEnd < forecast_records$Date),
  all(forecast_records$EstimationEnd <= forecast_records$ForecastOrigin),
  all(forecast_records$StateInformationEnd == forecast_records$Date - 1L),
  all(forecast_records$ForecastOrigin == forecast_records$Date - 1L),
  all(forecast_records$ConditionalSigma > 0),
  all(forecast_records$ConditionalVariance > 0),
  all(forecast_records$PIT > 0 & forecast_records$PIT < 1),
  all(is.finite(forecast_records$LogDensity)),
  all(
    subset(forecast_records, Scheme == "Fixed")$EstimationEnd == max(estimation_dates)
  ),
  !anyDuplicated(coefficient_records[c("ForecastID", "EffectiveFrom", "Parameter")])
)
cat("\nCoefficient information-set validation: passed\n")


################################################################################
# 16. WEEKLY REFIT DIAGNOSTICS
################################################################################

################################################################################
# 16.1 Successful Refits and Retained Estimates
################################################################################

attempted_refits <- subset(refit_audit, RefitAttempted)
failed_refits <- subset(attempted_refits, Fallback)
stopifnot(
  nrow(attempted_refits) == scheduled_refits,
  all(attempted_refits$RefitSuccessful == !attempted_refits$Fallback),
  sum(forecast_results$FailedRefits) == nrow(failed_refits)
)

refit_summary <- aggregate(
  list(
    SuccessCount = as.integer(attempted_refits$RefitSuccessful),
    FallbackCount = as.integer(attempted_refits$Fallback)
  ),
  by = attempted_refits[c("Framework", "Week")],
  FUN = sum
)
refit_summary$Attempted <- refit_summary$SuccessCount + refit_summary$FallbackCount
refit_summary$SuccessRate <- refit_summary$SuccessCount / refit_summary$Attempted

write_table(refit_summary, "13_WeeklyRefittingSummary")
write_table(failed_refits, "14_AdaptiveRefittingFallbacks")
cat("\nWeekly refits\n")
print(refit_summary, row.names = FALSE)

################################################################################
# 16.2 Volatility Persistence and Distributional Parameters
################################################################################

parameter_stability <- refit_audit
parameter_stability$HighPersistence <- parameter_stability$Persistence > 0.99
parameter_stability$VeryHighPersistence <- parameter_stability$Persistence > 0.999
parameter_stability$ShapeNearTwo <- !is.na(parameter_stability$Shape) &
  parameter_stability$Shape < 2.2

parameter_stability_summary <- aggregate(
  parameter_stability[c("HighPersistence", "VeryHighPersistence", "ShapeNearTwo")],
  by = parameter_stability[c("Framework", "Week")],
  FUN = sum
)
write_table(parameter_stability_summary, "15_AdaptiveParameterStability")


################################################################################
# 17. MARGINAL FORECAST ACCURACY
################################################################################

################################################################################
# 17.1 Price Forecast Errors and Distributional Scores
################################################################################

# Use the same unadjusted delivery hours for each model comparison.
eligible_forecasts <- subset(forecast_records, BacktestEligible)
eligible_forecasts$MAE <- abs(eligible_forecasts$Innovation)
eligible_forecasts$MSE <- eligible_forecasts$Innovation^2
eligible_forecasts$NegativeLogScore <- -eligible_forecasts$LogDensity
eligible_forecasts$QLIKE <- log(eligible_forecasts$ConditionalVariance) +
  eligible_forecasts$MSE / eligible_forecasts$ConditionalVariance

eligible_forecasts$LowerTail01 <- eligible_forecasts$PIT <= 0.01
eligible_forecasts$UpperTail01 <- eligible_forecasts$PIT > 0.99
eligible_forecasts$LowerTail05 <- eligible_forecasts$PIT <= 0.05
eligible_forecasts$UpperTail05 <- eligible_forecasts$PIT > 0.95

score_names <- c("MAE", "MSE", "NegativeLogScore", "QLIKE")
evaluation_metrics <- c(
  score_names,
  "PIT",
  "LowerTail01",
  "UpperTail01",
  "LowerTail05",
  "UpperTail05"
)

################################################################################
# 17.2 Overall, Market and Hourly Results
################################################################################

evaluate_groups <- function(groups) {
  result <- aggregate(
    eligible_forecasts[evaluation_metrics],
    by = eligible_forecasts[groups],
    FUN = mean
  )
  result$RMSE <- sqrt(result$MSE)
  result
}

forecast_evaluation <- evaluate_groups(c("Framework", "Scheme", "Zone"))
overall_evaluation <- evaluate_groups(c("Framework", "Scheme"))
hourly_evaluation <- evaluate_groups(c("Framework", "Scheme", "Zone", "PH"))
stopifnot(nrow(hourly_evaluation) == 576L)

write_table(forecast_evaluation, "16_MarginalForecastEvaluationByZone")
write_table(overall_evaluation, "17_OverallMarginalForecastEvaluation")
write_table(hourly_evaluation, "18_MarketHourMarginalEvaluation")

################################################################################
# 17.3 Paired Comparisons of Fixed and Weekly Forecasts
################################################################################

keys <- c("Framework", "Zone", "PH")
scores <- c(score_names, "RMSE")

adaptive_comparison <- merge(
  subset(hourly_evaluation, Scheme == "Fixed")[c(keys, scores)],
  subset(hourly_evaluation, Scheme == "Adaptive")[c(keys, scores)],
  by = keys,
  suffixes = c("_Fixed", "_Adaptive")
)
stopifnot(nrow(adaptive_comparison) == 288L)

# Subtract the weekly loss from the fixed loss. A positive value favours
# the weekly forecasts.
for (metric in scores) {
  adaptive_comparison[[paste0(metric, "Improvement")]] <-
    adaptive_comparison[[paste0(metric, "_Fixed")]] -
    adaptive_comparison[[paste0(metric, "_Adaptive")]]
}

adaptive_improvement_summary <- combine_rows(
  lapply(
    frameworks,
    function(framework) {
      a <- subset(adaptive_comparison, Framework == framework)
      metrics <- paste0(scores, "Improvement")
      data.frame(
        Framework = framework,
        Metric = metrics,
        MeanImprovement = vapply(a[metrics], mean, numeric(1)),
        MedianImprovement = vapply(a[metrics], median, numeric(1)),
        ImprovedModels = vapply(a[metrics], function(x) sum(x > 1e-10), integer(1)),
        DeterioratedModels = vapply(
          a[metrics],
          function(x) sum(x < -1e-10),
          integer(1)
        ),
        TiedModels = vapply(a[metrics], function(x) sum(abs(x) <= 1e-10), integer(1)),
        ComparedModels = nrow(a)
      )
    }
  )
)

write_table(adaptive_comparison, "19_FixedAdaptiveMarginalComparison")
write_table(adaptive_improvement_summary, "20_AdaptiveImprovementSummary")


################################################################################
# 18. OUT-OF-SAMPLE PIT DIAGNOSTICS
################################################################################

################################################################################
# 18.1 Uniformity and Serial Dependence
################################################################################

# The uniformity test and tail frequencies exclude adjusted hours. The
# seven-lag Ljung-Box tests on normal scores and their squares keep all
# 310 dates so each lag still represents one calendar day.
pit_diagnostics <- combine_rows(
  lapply(
    forecast_fits,
    function(result) {
      a <- result$Forecasts
      z <- qnorm(a$PIT)
      u <- a$PIT[a$BacktestEligible]
      ks <- suppressWarnings(ks.test(u, "punif", exact = FALSE))
      lb <- Box.test(z, lag = 7L, type = "Ljung-Box")
      squared_lb <- Box.test(z^2, lag = 7L, type = "Ljung-Box")
      data.frame(
        ForecastID = a$ForecastID[1L],
        Framework = a$Framework[1L],
        Scheme = a$Scheme[1L],
        SeriesID = a$SeriesID[1L],
        Zone = a$Zone[1L],
        PH = a$PH[1L],
        Observations = nrow(a),
        EligibleObservations = length(u),
        MeanPIT = mean(u),
        VariancePIT = var(u),
        MeanNormalScore = mean(z),
        VarianceNormalScore = var(z),
        KSPValue = ks$p.value,
        LB7PValue = lb$p.value,
        SquaredLB7PValue = squared_lb$p.value,
        LowerTail01 = mean(u <= 0.01),
        UpperTail01 = mean(u > 0.99),
        LowerTail05 = mean(u <= 0.05),
        UpperTail05 = mean(u > 0.95),
        PITClips = sum(a$PITClipped)
      )
    }
  )
)
stopifnot(nrow(pit_diagnostics) == 576L)

################################################################################
# 18.2 Multiple Testing and Rejection Counts
################################################################################

# Apply Holm separately for each test, selection criterion and schedule.
for (test in c("KS", "LB7", "SquaredLB7")) {
  p <- pit_diagnostics[[paste0(test, "PValue")]]
  stopifnot(all(is.finite(p)))
  adjusted <- ave(
    p,
    pit_diagnostics$Framework,
    pit_diagnostics$Scheme,
    FUN = function(x) {
      p.adjust(x, method = "holm")
    }
  )
  pit_diagnostics[[paste0(test, "RawReject")]] <- p < settings$SignificanceLevel
  pit_diagnostics[[paste0(test, "Holm")]] <- adjusted
  pit_diagnostics[[paste0(test, "Reject")]] <- adjusted < settings$SignificanceLevel
}

pit_summary <- aggregate(
  pit_diagnostics[
    c(
      "KSRawReject",
      "LB7RawReject",
      "SquaredLB7RawReject",
      "KSReject",
      "LB7Reject",
      "SquaredLB7Reject",
      "PITClips"
    )
  ],
  by = pit_diagnostics[c("Framework", "Scheme")],
  FUN = sum
)

write_table(pit_diagnostics, "21_OutOfSampleMarginalPITDiagnostics")
write_table(pit_summary, "22_OutOfSamplePITDiagnosticSummary")


################################################################################
# 19. INPUTS FOR DEPENDENCE FORECASTING
################################################################################

################################################################################
# 19.1 Six-Market and Bivariate PIT Matrices
################################################################################

# These PITs use the realised prices. Script 10 can update dependence
# with a given pair of PITs only after forecasting that date.
copula_inputs <- list()
copula_input_audit <- list()

for (framework in frameworks) {
  copula_inputs[[framework]] <- list()
  for (scheme in schemes) {
    six <- list()
    pair <- list()
    for (ph in hours) {
      U <- matrix(
        NA_real_,
        nrow = n_test,
        ncol = length(zones),
        dimnames = list(as.character(forecast_dates), zones)
      )
      for (zone in zones) {
        a <- forecast_records[
          forecast_records$Framework == framework &
            forecast_records$Scheme == scheme &
            forecast_records$Zone == zone & forecast_records$PH == ph, ,
          drop = FALSE
        ]
        a <- a[match(forecast_dates, a$Date), , drop = FALSE]
        stopifnot(
          nrow(a) == n_test,
          validate_dates(a$Date, forecast_dates),
          all(is.finite(a$PIT)),
          all(a$PIT > 0 & a$PIT < 1)
        )
        U[, zone] <- a$PIT
      }
      stopifnot(
        identical(dim(U), c(310L, 6L)),
        all(is.finite(U)),
        all(U > 0 & U < 1)
      )

      hour_id <- sprintf("PH%02d", ph)
      six[[hour_id]] <- U
      copula_input_audit[[length(copula_input_audit) + 1L]] <- data.frame(
        Framework = framework,
        Scheme = scheme,
        Dimension = 6L,
        InputID = hour_id,
        Observations = nrow(U),
        MinimumPIT = min(U),
        MaximumPIT = max(U),
        Valid = TRUE
      )

      # Keep the local PIT first and the German PIT second.
      for (zone in setdiff(zones, "DE")) {
        pair_id <- sprintf("%s_DE_PH%02d", zone, ph)
        V <- U[, c(zone, "DE"), drop = FALSE]
        stopifnot(
          identical(dim(V), c(310L, 2L)),
          identical(colnames(V), c(zone, "DE")),
          validate_dates(rownames(V), forecast_dates)
        )
        pair[[pair_id]] <- V
        copula_input_audit[[length(copula_input_audit) + 1L]] <- data.frame(
          Framework = framework,
          Scheme = scheme,
          Dimension = 2L,
          InputID = pair_id,
          Observations = nrow(V),
          MinimumPIT = min(V),
          MaximumPIT = max(V),
          Valid = TRUE
        )
      }
    }
    stopifnot(length(six) == 24L, length(pair) == 120L)
    copula_inputs[[framework]][[scheme]] <- list(Six = six, Pair = pair)
  }
}

copula_input_audit <- combine_rows(copula_input_audit)
stopifnot(nrow(copula_input_audit) == 576L, all(copula_input_audit$Valid))
write_table(copula_input_audit, "23_OutOfSampleCopulaInputValidation")
cat("\nOut-of-sample copula PIT inputs validated: passed\n")

################################################################################
# 19.2 Fixed BIC and Weekly Forecast Exports
################################################################################

primary_forecasts <- subset(forecast_records, Framework == "BIC" & Scheme == "Fixed")
primary_forecasts <- primary_forecasts[
  order(primary_forecasts$Date, primary_forecasts$PH, primary_forecasts$Zone), ,
  drop = FALSE
]
rownames(primary_forecasts) <- NULL

stopifnot(
  nrow(primary_forecasts) == 44640L,
  !anyDuplicated(primary_forecasts[c("Date", "PH", "Zone")])
)

write_table(primary_forecasts, "24_PrimaryMarginalForecasts")
write_table(forecast_records, "25_AllMarginalForecasts")

# Keep both selection criteria and all daylight-saving flags in the weekly file.
write_table(
  subset(forecast_records, Scheme == "Adaptive"),
  "25b_Weekly365MarginalForecasts"
)


################################################################################
# 20. PREDICTIVE DISTRIBUTIONS AND INTERVALS
################################################################################

################################################################################
# 20.1 Distribution Summaries
################################################################################

forecast_distribution_summary <- aggregate(
  forecast_records[
    c("ConditionalMean", "ConditionalSigma", "ConditionalVariance", "Persistence")
  ],
  by = forecast_records[c("Framework", "Scheme", "Zone")],
  FUN = mean
)
write_table(forecast_distribution_summary, "26_ForecastDistributionSummary")

################################################################################
# 20.2 Central 95% Prediction Intervals for Fixed BIC Models
################################################################################

primary_interval_data <- primary_forecasts
primary_interval_data$Covered95 <- with(
  primary_interval_data,
  RealizedPrice >= Lower95 & RealizedPrice <= Upper95
)
primary_interval_data$IntervalWidth <- with(primary_interval_data, Upper95 - Lower95)

eligible_intervals <- subset(primary_interval_data, BacktestEligible)
interval_summary <- aggregate(
  eligible_intervals[c("Covered95", "IntervalWidth")],
  by = eligible_intervals["Zone"],
  FUN = mean
)
write_table(interval_summary, "27_PrimaryPredictiveIntervalCoverage")


################################################################################
# 21. FIGURES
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
# 21.2 Daily Average Prices and Fixed BIC Forecasts
################################################################################

daily_primary <- aggregate(
  cbind(RealizedPrice, ConditionalMean) ~ Date + Zone,
  data = subset(primary_forecasts, BacktestEligible),
  FUN = mean
)

p1 <- ggplot(daily_primary, aes(x = Date)) +
  geom_line(aes(y = RealizedPrice, color = "Realized"), linewidth = 0.35) +
  geom_line(aes(y = ConditionalMean, color = "Forecast"), linewidth = 0.5) +
  facet_wrap(~ Zone, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c(Realized = "#999999", Forecast = "#4477AA")) +
  labs(x = NULL, y = "Average daily price (EUR/MWh)", color = NULL) +
  theme_thesis

save_figure(p1, "01_PrimaryMarginalMeanForecasts.png", 13, 9)

################################################################################
# 21.3 Conditional Volatility under Fixed and Weekly Estimation
################################################################################

# Average the conditional standard deviations over eligible hours in each zone.
# This quantity differs from the volatility of the daily average price.
daily_sigma <- aggregate(
  ConditionalSigma ~ Date + Zone + Framework + Scheme,
  data = eligible_forecasts,
  FUN = mean
)

p2 <- ggplot(
  subset(daily_sigma, Framework == "BIC"),
  aes(x = Date, y = ConditionalSigma, color = Scheme)
) +
  geom_line(linewidth = 0.4) +
  facet_wrap(~ Zone, scales = "free_y", ncol = 2) +
  labs(x = NULL, y = "Mean hourly conditional sigma", color = NULL) +
  theme_thesis

save_figure(p2, "02_FixedAdaptiveVolatilityForecasts.png", 13, 9)

################################################################################
# 21.4 Out-of-Sample PIT Histograms
################################################################################

p3 <- ggplot(
  subset(primary_forecasts, BacktestEligible),
  aes(x = PIT, y = after_stat(density))
) +
  geom_histogram(bins = 20, boundary = 0, fill = "#4477AA", color = "white") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  facet_wrap(~ Zone, ncol = 3) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Out-of-sample predictive PIT", y = "Density") +
  theme_thesis

save_figure(p3, "03_PrimaryOutOfSamplePITHistograms.png", 12, 7)

################################################################################
# 21.5 Fixed and Weekly RMSE
################################################################################

p4 <- ggplot(
  adaptive_comparison,
  aes(x = RMSE_Fixed, y = RMSE_Adaptive, color = Zone)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 2, alpha = 0.8) +
  facet_wrap(~ Framework) +
  coord_equal() +
  labs(x = "Fixed marginal RMSE", y = "Adaptive marginal RMSE", color = NULL) +
  theme_thesis

save_figure(p4, "04_FixedAdaptiveMarginalRMSE.png", 11, 6)

################################################################################
# 21.6 Weekly Volatility Persistence
################################################################################

p5 <- ggplot(
  subset(parameter_stability, Framework == "BIC"),
  aes(x = as.Date(Week), group = Week, y = Persistence)
) +
  geom_boxplot(fill = "#4477AA", alpha = 0.6, outlier.size = 0.7) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b") +
  facet_wrap(~ Zone, ncol = 2) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(x = NULL, y = "GARCH persistence") +
  theme_thesis + theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_figure(p5, "05_WeeklyMarginalPersistence.png", 13, 9)

################################################################################
# 21.7 Prediction Intervals for PH12
################################################################################

p6 <- ggplot(subset(primary_interval_data, PH == 12L), aes(x = Date)) +
  geom_ribbon(aes(ymin = Lower95, ymax = Upper95), fill = "#4477AA", alpha = 0.2) +
  geom_line(aes(y = ConditionalMean), color = "#4477AA", linewidth = 0.4) +
  geom_line(aes(y = RealizedPrice), color = "grey30", linewidth = 0.35) +
  facet_wrap(~ Zone, ncol = 2, scales = "free_y") +
  labs(x = NULL, y = "Electricity price (EUR/MWh)") +
  theme_thesis

save_figure(p6, "06_PrimaryPredictiveIntervalsPH12.png", 13, 9)


################################################################################
# 22. FINAL CHECKS AND SAVED FORECASTS
################################################################################

################################################################################
# 22.1 Source Files and Individual Forecast Checkpoints
################################################################################

source_hashes_after <- setNames(md5(source_paths), names(source_paths))
stopifnot(
  identical(source_hashes, source_hashes_after),
  nrow(forecast_results) == 576L,
  all(forecast_results$Valid),
  nrow(forecast_records) == 178560L,
  all(forecast_records$Valid),
  nrow(primary_forecasts) == 44640L,
  all(temporal_audit$Valid),
  all(distribution_audit$Valid),
  isTRUE(window_audit$Valid),
  all(copula_input_audit$Valid),
  all(forecast_records$ConditionalSigma > 0),
  all(forecast_records$ConditionalVariance > 0),
  all(forecast_records$PIT > 0 & forecast_records$PIT < 1),
  all(is.finite(forecast_records$LogDensity)),
  all(forecast_records$EstimationEnd < forecast_records$Date),
  sum(refit_audit$RefitAttempted) == scheduled_refits,
  sum(forecast_results$FailedRefits) == nrow(failed_refits),
  sum(refit_audit$RefitSuccessful, na.rm = TRUE) +
    nrow(failed_refits) == scheduled_refits
)

candidate_files <- file.path(cache_dir, paste0(forecast_grid$ForecastID, ".rds"))
stopifnot(all(file.exists(candidate_files)))
candidate_checksums <- data.frame(
  ForecastID = forecast_grid$ForecastID,
  Checkpoint = candidate_files,
  MD5 = md5(candidate_files)
)
write_table(candidate_checksums, "28_MarginalForecastCandidateChecksums")

################################################################################
# 22.2 Weekly Forecasting Checkpoint
################################################################################

# Keep the fixed and weekly forecasts, estimation dates and PIT matrices
# together. Script 10 reads the weekly settings and validates the schedule.
checkpoint <- list(
  ForecastGrid = forecast_grid,
  ForecastResults = forecast_results,
  Forecasts = forecast_records,
  PrimaryForecasts = primary_forecasts,
  PrimaryIntervals = primary_interval_data,
  ModelSpecifications = specifications,
  ForecastInputs = forecast_inputs,
  WeeklySchedule = weekly_schedule,
  Coefficients = coefficient_records,
  WeeklyParameters = weekly_parameters,
  RefitAudit = refit_audit,
  RefitAttempts = refit_attempts,
  RefitSummary = refit_summary,
  FailedRefits = failed_refits,
  ParameterStability = parameter_stability,
  ParameterStabilitySummary = parameter_stability_summary,
  TemporalAudit = temporal_audit,
  SourceValidation = source_validation,
  ProvenanceValidation = provenance_validation,
  SourceValidationSummary = source_validation_summary,
  InputAudit = input_audit,
  DistributionAudit = distribution_audit,
  ManifestRecoveryAudit = archival_record,
  RollingWindowAudit = window_audit,
  ForecastEvaluation = forecast_evaluation,
  OverallEvaluation = overall_evaluation,
  HourlyEvaluation = hourly_evaluation,
  AdaptiveComparison = adaptive_comparison,
  AdaptiveImprovementSummary = adaptive_improvement_summary,
  PITDiagnostics = pit_diagnostics,
  PITDiagnosticSummary = pit_summary,
  CopulaInputs = copula_inputs,
  CopulaInputAudit = copula_input_audit,
  PrimaryCopulaInputs = copula_inputs$BIC$Fixed,
  DistributionSummary = forecast_distribution_summary,
  IntervalCoverage = interval_summary,
  CandidateChecksums = candidate_checksums,
  Settings = settings,
  EstimationDates = estimation_dates,
  ForecastDates = forecast_dates,
  Zones = zones,
  Frameworks = frameworks,
  Schemes = schemes,
  SourceMD5 = source_hashes,
  MarginalEstimationCheckpointMD5 = source_hashes[["MarginalEstimation"]],
  MarginalDiagnosticsCheckpointMD5 = source_hashes[["MarginalDiagnostics"]],
  DependenceDiagnosticsCheckpointMD5 = source_hashes[["DependenceDiagnostics"]],
  ManifestMD5 = manifest_hash,
  AuctionCutoffVerifiedFromLog = cutoff_verified_from_log,
  OriginalModelSpecificationsRetained = TRUE,
  WindowConstantRegressorsLogged = TRUE,
  OriginalScalingRetained = TRUE,
  FixedForecastingCompleted = TRUE,
  AdaptiveForecastingCompleted = TRUE,
  ForecastingCompleted = TRUE,
  NumericalValidationCompleted = TRUE,
  TemporalAuditCompleted = TRUE,
  SourceCheckpointsChanged = FALSE,
  ModelsReselected = FALSE,
  OutOfSampleUsed = TRUE
)

stopifnot(!file.exists(checkpoint_path), !file.exists(completion))
save_safe(checkpoint, checkpoint_path)

checkpoint_check <- readRDS(checkpoint_path)
stopifnot(
  isTRUE(checkpoint_check$ForecastingCompleted),
  isTRUE(checkpoint_check$NumericalValidationCompleted),
  isTRUE(checkpoint_check$TemporalAuditCompleted),
  nrow(checkpoint_check$Forecasts) == 178560L,
  nrow(checkpoint_check$PrimaryForecasts) == 44640L,
  length(checkpoint_check$PrimaryCopulaInputs$Six) == 24L,
  length(checkpoint_check$PrimaryCopulaInputs$Pair) == 120L,
  validate_dates(checkpoint_check$ForecastDates, forecast_dates)
)
rm(checkpoint_check)
checkpoint_hash <- md5(checkpoint_path)

################################################################################
# 22.3 Completion Record
################################################################################

runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

summary09 <- data.frame(
  Script = "09_MarginalForecasting_Weekly365",
  Completed = TRUE,
  ForecastingRoutes = nrow(forecast_results),
  ValidForecastingRoutes = sum(forecast_results$Valid),
  FixedRoutes = sum(forecast_results$Scheme == "Fixed"),
  AdaptiveRoutes = sum(forecast_results$Scheme == "Adaptive"),
  RecoveredRoutes = sum(recovery_status),
  PreviousIncompatibleRunArchived = !is.na(archival_record$ArchiveDirectory),
  ArchivedCandidateCheckpoints = archival_record$ArchivedCandidateCheckpoints,
  ForecastObservations = nrow(forecast_records),
  PrimaryForecastObservations = nrow(primary_forecasts),
  EligibleForecastObservations = sum(forecast_records$BacktestEligible),
  PrimaryEligibleObservations = sum(primary_forecasts$BacktestEligible),
  DSTAdjustedForecastObservations = sum(forecast_records$DSTAdjusted),
  ScheduledWeeklyRefits = sum(refit_audit$RefitAttempted),
  SuccessfulWeeklyRefits = sum(refit_audit$RefitSuccessful, na.rm = TRUE),
  FailedWeeklyRefits = nrow(failed_refits),
  FallbackForecastObservations = sum(forecast_records$AdaptiveFallback),
  OriginalFitReconstructionFailures = sum(!forecast_results$OriginalFitReconstructed),
  MaximumOriginalMeanError = max(forecast_results$OriginalMeanError),
  MaximumOriginalSigmaError = max(forecast_results$OriginalSigmaError),
  MaximumOriginalPITError = max(forecast_results$OriginalPITError),
  ReferenceForecastChecks = sum(forecast_results$ReferenceForecastChecks),
  MaximumReferenceMeanError = safe_max(forecast_results$MaximumReferenceMeanError),
  MaximumReferenceSigmaError = safe_max(forecast_results$MaximumReferenceSigmaError),
  TemporalChecks = nrow(temporal_audit),
  TemporalValidationFailures = sum(!temporal_audit$Valid),
  MaximumMeanPrefixError = max(temporal_audit$MeanPrefixError),
  MaximumSigmaPrefixError = max(temporal_audit$SigmaPrefixError),
  MaximumTargetMeanPerturbationError =
    max(temporal_audit$MeanTargetPerturbationError),
  MaximumTargetSigmaPerturbationError =
    max(temporal_audit$SigmaTargetPerturbationError),
  DistributionValidationFailures = sum(!distribution_audit$Valid),
  PITClips = sum(forecast_records$PITClipped),
  PrimaryPITClips = sum(primary_forecasts$PITClipped),
  OutOfSampleCopulaMatrices = nrow(copula_input_audit),
  CopulaInputFailures = sum(!copula_input_audit$Valid),
  WindowDays = settings$WindowDays,
  RefitDays = settings$RefitDays,
  WeeklyBlocks = n_blocks,
  OriginalFitFallbacks = window_audit$OriginalFitFallbacks,
  MaxParameterAgeDays = window_audit$MaxParameterAgeDays,
  AuctionCutoffVerifiedFromLog = cutoff_verified_from_log,
  SourceCheckpointsChanged = FALSE,
  OriginalModelSpecificationsRetained = TRUE,
  WindowConstantRegressorsLogged = TRUE,
  OriginalScalingRetained = TRUE,
  ModelsReselected = FALSE,
  OutOfSampleUsed = TRUE,
  RuntimeSeconds = runtime,
  CheckpointMD5 = checkpoint_hash
)

write_table(summary09, "29_FinalMarginalForecastingSummary")
write.csv(summary09, completion, row.names = FALSE)

completion_check <- read.csv(completion)
stopifnot(
  isTRUE(completion_check$Completed),
  identical(as.character(completion_check$CheckpointMD5), md5(checkpoint_path))
)

################################################################################
# 22.4 Forecast Summary
################################################################################

cat("Forecasting routes:", summary09$ForecastingRoutes, "/ 576\n")
cat("Valid forecasting routes:", summary09$ValidForecastingRoutes, "/ 576\n")
cat("Fixed forecasting routes:", summary09$FixedRoutes, "\n")
cat("Adaptive forecasting routes:", summary09$AdaptiveRoutes, "\n")
cat("Recovered forecasting routes:", summary09$RecoveredRoutes, "\n")

cat("Total forecast observations:", summary09$ForecastObservations, "/ 178560\n")
cat(
  "Primary forecast observations:",
  summary09$PrimaryForecastObservations,
  "/ 44640\n"
)
cat("Primary eligible observations:", summary09$PrimaryEligibleObservations, "\n")
cat(
  "DST-adjusted forecast observations:",
  summary09$DSTAdjustedForecastObservations,
  "\n"
)

cat("\nWeekly refits\n")
cat(
  "Scheduled weekly refits:",
  summary09$ScheduledWeeklyRefits,
  "/", scheduled_refits, "\n"
)
cat("Successful weekly refits:", summary09$SuccessfulWeeklyRefits, "\n")
cat("Failed weekly refits:", summary09$FailedWeeklyRefits, "\n")
cat("Fallback forecast observations:", summary09$FallbackForecastObservations, "\n")

cat("\nNumerical and timing checks\n")
cat(
  "Original fit reconstruction failures:",
  summary09$OriginalFitReconstructionFailures,
  "\n"
)
cat("Maximum original mean error:", summary09$MaximumOriginalMeanError, "\n")
cat("Maximum original sigma error:", summary09$MaximumOriginalSigmaError, "\n")
cat("Maximum original PIT error:", summary09$MaximumOriginalPITError, "\n")
cat("Reference forecast checks:", summary09$ReferenceForecastChecks, "\n")

cat("Temporal information-set checks:", summary09$TemporalChecks, "\n")
cat("Temporal validation failures:", summary09$TemporalValidationFailures, "\n")

cat(
  "Distribution validation failures:",
  summary09$DistributionValidationFailures,
  "\n"
)
cat("Total out-of-sample PIT clips:", summary09$PITClips, "\n")
cat("Primary out-of-sample PIT clips:", summary09$PrimaryPITClips, "\n")
cat(
  "Out-of-sample copula input matrices:",
  summary09$OutOfSampleCopulaMatrices,
  "/ 576\n"
)
cat("Copula input failures:", summary09$CopulaInputFailures, "\n")

cat("\nWeekly refitting summary\n")
print(refit_summary, digits = 6, row.names = FALSE)

cat("\nMarginal forecast accuracy\n")
print(overall_evaluation, digits = 6, row.names = FALSE)

cat("\nChanges in forecast loss with weekly refits\n")
print(adaptive_improvement_summary, digits = 6, row.names = FALSE)

cat("\nOut-of-sample PIT diagnostics\n")
print(pit_summary, digits = 6, row.names = FALSE)

cat("\nFixed BIC interval coverage\n")
print(interval_summary, digits = 6, row.names = FALSE)

cat("\nRuntime seconds:", round(runtime, 2), "\n")

cat("\nResult directory:", out, "\n")
cat("Final checkpoint:", checkpoint_path, "\n")
cat("Completion record:", completion, "\n")

print(summary09, digits = 8, row.names = FALSE)


################################################################################
# 23. SUPPLEMENTARY RESULTS
################################################################################

################################################################################
# 23.1 Saved Forecasts and Completion Record
################################################################################

# For a separate review, run Section 1.1 first. This section reads the
# completed checkpoint and writes tables 30-49 and figures 07-12.
review_started <- Sys.time()
library(ggplot2)
tab <- "04_Results/09_MarginalForecasting_Weekly365/Tables"
fig <- "04_Results/09_MarginalForecasting_Weekly365/Figures"
checkpoint_path <- paste0(
  "06_Checkpoints/09_MarginalForecasting_Weekly365/",
  "MarginalForecastingCheckpoint.rds"
)
completion_path <- paste0(
  "07_Logs/",
  "09_MarginalForecasting_Weekly365_Completed.csv"
)

stopifnot(file.exists(checkpoint_path), file.exists(completion_path))
hash_before <- unname(tools::md5sum(checkpoint_path))
completed <- read.csv(completion_path)
stopifnot(
  isTRUE(completed$Completed),
  identical(as.character(completed$CheckpointMD5), hash_before)
)

review09 <- readRDS(checkpoint_path)
stopifnot(
  isTRUE(review09$ForecastingCompleted),
  isTRUE(review09$NumericalValidationCompleted),
  isTRUE(review09$TemporalAuditCompleted),
  nrow(review09$Forecasts) == 178560L,
  nrow(review09$ForecastResults) == 576L,
  all(review09$ForecastResults$Valid),
  nrow(review09$RefitAudit) == review09$RollingWindowAudit$ScheduledRefits
)

write_review <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

combine_review <- function(x) {
  x <- Filter(
    function(a) {
      !is.null(a) &&
        is.data.frame(a) &&
        nrow(a) > 0L
    },
    x
  )
  if (!length(x)) {
    return(data.frame())
  }
  result <- do.call(rbind, x)
  rownames(result) <- NULL
  result
}

################################################################################
# 23.2 Forecast Errors and Coverage Indicators
################################################################################

forecasts <- review09$Forecasts
refits <- review09$RefitAudit
attempts <- review09$RefitAttempts
failed <- subset(refits, RefitAttempted & Fallback)
eligible <- subset(forecasts, BacktestEligible)
stopifnot(
  nrow(eligible) == 178512L,
  nrow(failed) == review09$RollingWindowAudit$Retained,
  all(is.finite(eligible$Innovation))
)

eligible$Route <- paste(eligible$Framework, eligible$Scheme, sep = " ")
eligible$ForecastError <- eligible$RealizedPrice - eligible$ConditionalMean
eligible$AbsoluteError <- abs(eligible$ForecastError)
eligible$SquaredError <- eligible$ForecastError^2
eligible$NegativeLogScore <- -eligible$LogDensity
eligible$QLIKE <- log(eligible$ConditionalVariance) +
  eligible$SquaredError / eligible$ConditionalVariance

eligible$Covered95 <-
  eligible$RealizedPrice >= eligible$Lower95 &
  eligible$RealizedPrice <= eligible$Upper95
eligible$BelowInterval95 <- eligible$RealizedPrice < eligible$Lower95
eligible$AboveInterval95 <- eligible$RealizedPrice > eligible$Upper95
eligible$IntervalWidth <- eligible$Upper95 - eligible$Lower95

eligible$LowerTail05 <- eligible$PIT <= 0.05
eligible$UpperTail05 <- eligible$PIT > 0.95
eligible$LowerTail01 <- eligible$PIT <= 0.01
eligible$UpperTail01 <- eligible$PIT > 0.99
eligible$Observations <- 1L

################################################################################
# 23.3 Refit Failures by Market, Hour, Week and Model
################################################################################

attempted <- subset(refits, RefitAttempted)
attempted$Attempted <- 1L
attempted$Failed <- as.integer(attempted$Fallback)
attempted$Successful <- as.integer(attempted$RefitSuccessful)

failure_groups <- function(groups) {
  a <- aggregate(
    attempted[c("Attempted", "Successful", "Failed")],
    by = attempted[groups],
    FUN = sum
  )
  a$FailureRate <- a$Failed / a$Attempted
  a
}

failures_by_zone <- failure_groups(c("Framework", "Zone"))
failures_by_hour <- failure_groups(c("Framework", "PH"))
failures_by_week_zone <- failure_groups(c("Framework", "Week", "Zone"))
failures_by_model <- failure_groups(c("Framework", "SeriesID", "Zone", "PH"))

failures_by_model <- failures_by_model[
  order(failures_by_model$Failed, decreasing = TRUE),
]

write_review(failures_by_zone, "30_SupplementaryRefitFailuresByZone")
write_review(failures_by_hour, "31_SupplementaryRefitFailuresByHour")
write_review(failures_by_week_zone, "32_SupplementaryRefitFailuresByWeekZone")
write_review(failures_by_model, "33_SupplementaryRefitFailuresByModel")

cat("\nRefitting failures by market:\n")
print(failures_by_zone, digits = 5, row.names = FALSE)
cat("\nMost frequently unsuccessful market-hour models:\n")
print(head(failures_by_model, 20L), row.names = FALSE)

################################################################################
# 23.4 Solver Attempts and Failure Reasons
################################################################################

stopifnot(
  all(c("ForecastID", "Week", "Method", "Valid", "Status") %in% names(attempts))
)

failed_attempts <- subset(attempts, !Valid)
failed_attempts$Count <- rep.int(1L, nrow(failed_attempts))
failure_reasons <- if (nrow(failed_attempts)) {
  aggregate(Count ~ Framework + Method + Status, data = failed_attempts, FUN = sum)
} else {
  failed_attempts[c("Framework", "Method", "Status", "Count")]
}
failure_reasons <- failure_reasons[order(failure_reasons$Count, decreasing = TRUE), ]

write_review(failure_reasons, "34_SupplementaryOptimizationFailureReasons")
cat("\nMost common optimization failure reasons:\n")
print(head(failure_reasons, 20L), row.names = FALSE)

# One unsuccessful weekly refit can involve several solver attempts.
# A recorded status may cover more than one admissibility condition.
failed_period_attempts <- merge(
  failed[
    c(
      "ForecastID",
      "Week",
      "Zone",
      "PH",
      "ActualEstimationEnd",
      "IntendedEstimationEnd"
    )
  ],
  attempts,
  by = c("ForecastID", "Week"),
  all.x = TRUE
)
write_review(failed_period_attempts, "35_SupplementaryFailedPeriodAttempts")

################################################################################
# 23.5 Forecast Bias and Distributional Calibration
################################################################################

calibration_metrics <- c(
  "ForecastError",
  "AbsoluteError",
  "SquaredError",
  "StandardizedInnovation",
  "PIT",
  "Covered95",
  "BelowInterval95",
  "AboveInterval95",
  "IntervalWidth",
  "LowerTail05",
  "UpperTail05",
  "LowerTail01",
  "UpperTail01",
  "NegativeLogScore",
  "QLIKE",
  "AdaptiveFallback"
)

calibration_summary <- function(groups) {
  a <- aggregate(eligible[calibration_metrics], by = eligible[groups], FUN = mean)
  a$RMSE <- sqrt(a$SquaredError)
  names(a)[names(a) == "ForecastError"] <- "MeanForecastError"
  names(a)[names(a) == "AbsoluteError"] <- "MAE"
  names(a)[names(a) == "SquaredError"] <- "MSE"
  names(a)[names(a) == "StandardizedInnovation"] <- "MeanStandardizedInnovation"
  names(a)[names(a) == "PIT"] <- "MeanPIT"
  a
}

overall_calibration <- calibration_summary(c("Framework", "Scheme"))
market_calibration <- calibration_summary(c("Framework", "Scheme", "Zone"))
hour_calibration <- calibration_summary(c("Framework", "Scheme", "PH"))
market_hour_calibration <- calibration_summary(c("Framework", "Scheme", "Zone", "PH"))

# Calendar months group the forecast errors for reporting. Coefficient
# updates still follow the seven-day schedule.
monthly_calibration <- calibration_summary(c("Framework", "Scheme", "ForecastMonth"))
monthly_market_calibration <- calibration_summary(
  c("Framework", "Scheme", "ForecastMonth", "Zone")
)

write_review(overall_calibration, "36_SupplementaryOverallCalibration")
write_review(market_calibration, "37_SupplementaryMarketCalibration")
write_review(hour_calibration, "38_SupplementaryHourCalibration")
write_review(market_hour_calibration, "39_SupplementaryMarketHourCalibration")
write_review(monthly_calibration, "40_SupplementaryMonthlyCalibration")
write_review(monthly_market_calibration, "41_SupplementaryMonthlyMarketCalibration")

cat("\nOverall marginal forecast bias:\n")
print(
  overall_calibration[
    c(
      "Framework",
      "Scheme",
      "MeanForecastError",
      "MeanStandardizedInnovation",
      "MeanPIT",
      "RMSE",
      "Covered95"
    )
  ],
  digits = 6,
  row.names = FALSE
)

cat("\nMonthly marginal forecast bias:\n")
print(
  monthly_calibration[
    c(
      "Framework",
      "Scheme",
      "ForecastMonth",
      "MeanForecastError",
      "MeanPIT",
      "RMSE",
      "Covered95"
    )
  ],
  digits = 5,
  row.names = FALSE
)

################################################################################
# 23.6 Standardised Innovation Moments
################################################################################

# For a correctly specified margin the conditional mean is zero and the
# conditional variance is one. Extreme observations can dominate the
# sample variance of heavy-tailed innovations.
innovation_groups <- split(
  eligible,
  interaction(
    eligible$Framework,
    eligible$Scheme,
    eligible$Zone,
    eligible$PH,
    drop = TRUE
  )
)
innovation_moments <- combine_review(
  lapply(
    innovation_groups,
    function(a) {
      z <- a$StandardizedInnovation
      data.frame(
        Framework = a$Framework[1L],
        Scheme = a$Scheme[1L],
        Zone = a$Zone[1L],
        PH = a$PH[1L],
        Observations = length(z),
        Mean = mean(z),
        Variance = var(z),
        SecondMoment = mean(z^2),
        Median = median(z),
        Minimum = min(z),
        Maximum = max(z),
        Quantile01 = unname(quantile(z, 0.01)),
        Quantile05 = unname(quantile(z, 0.05)),
        Quantile95 = unname(quantile(z, 0.95)),
        Quantile99 = unname(quantile(z, 0.99))
      )
    }
  )
)

stopifnot(nrow(innovation_moments) == 576L)
innovation_moment_summary <- aggregate(
  innovation_moments[c("Mean", "Variance", "SecondMoment", "Median")],
  by = innovation_moments[c("Framework", "Scheme")],
  FUN = mean
)
write_review(innovation_moments, "42_SupplementaryInnovationMoments")
write_review(innovation_moment_summary, "43_SupplementaryInnovationMomentSummary")

cat("\nStandardized innovation moment summary:\n")
print(innovation_moment_summary, digits = 6, row.names = FALSE)

################################################################################
# 23.7 Paired Forecast Comparisons by Refit Status
################################################################################

# Compare fixed and weekly forecasts on the same market, hour and date.
# Refit failures can cluster in difficult periods, so these differences
# are descriptive.
comparison_fields <- c(
  "Framework",
  "SeriesID",
  "Zone",
  "PH",
  "Date",
  "ForecastMonth",
  "AbsoluteError",
  "SquaredError",
  "NegativeLogScore",
  "QLIKE",
  "Covered95",
  "AdaptiveFallback"
)
matched <- merge(
  subset(eligible, Scheme == "Fixed")[comparison_fields],
  subset(eligible, Scheme == "Adaptive")[comparison_fields],
  by = c("Framework", "SeriesID", "Zone", "PH", "Date", "ForecastMonth"),
  suffixes = c("_Fixed", "_Adaptive")
)
stopifnot(nrow(matched) == 89256L)

matched$MAEImprovement <- matched$AbsoluteError_Fixed - matched$AbsoluteError_Adaptive
matched$MSEImprovement <- matched$SquaredError_Fixed - matched$SquaredError_Adaptive
matched$LogScoreImprovement <-
  matched$NegativeLogScore_Fixed - matched$NegativeLogScore_Adaptive
matched$QLIKEImprovement <- matched$QLIKE_Fixed - matched$QLIKE_Adaptive
matched$CoverageImprovement <-
  as.integer(matched$Covered95_Adaptive) - as.integer(matched$Covered95_Fixed)

matched$RefitStatus <- ifelse(
  matched$AdaptiveFallback_Adaptive, "Fallback", "SuccessfulRefit"
)
improvement_fields <- c(
  "MAEImprovement",
  "MSEImprovement",
  "LogScoreImprovement",
  "QLIKEImprovement",
  "CoverageImprovement"
)

fallback_comparison <- aggregate(
  matched[improvement_fields],
  by = matched[c("Framework", "RefitStatus")],
  FUN = mean
)
fallback_counts <- aggregate(
  Date ~ Framework + RefitStatus,
  data = matched,
  FUN = length
)
names(fallback_counts)[3L] <- "Observations"
fallback_comparison <- merge(
  fallback_comparison,
  fallback_counts,
  by = c("Framework", "RefitStatus")
)

monthly_improvement <- aggregate(
  matched[improvement_fields],
  by = matched[c("Framework", "ForecastMonth")],
  FUN = mean
)

write_review(fallback_comparison, "44_SupplementaryPerformanceByRefitStatus")
write_review(monthly_improvement, "45_SupplementaryMonthlyAdaptiveImprovement")
cat("\nAdaptive improvement by weekly refit status:\n")
print(fallback_comparison, digits = 6, row.names = FALSE)

################################################################################
# 23.8 Clipped PITs and Extreme Price Innovations
################################################################################

clipped <- subset(forecasts, PITClipped)
stopifnot(nrow(clipped) == sum(review09$ForecastResults$PITClips))
clip_fields <- c(
  "ForecastID",
  "Framework",
  "Scheme",
  "Zone",
  "PH",
  "Date",
  "RealizedPrice",
  "ConditionalMean",
  "ConditionalSigma",
  "StandardizedInnovation",
  "Distribution",
  "Shape",
  "Skew",
  "PITRaw",
  "PIT",
  "LogDensity",
  "DSTAdjusted",
  "AdaptiveFallback"
)

cat("\nClipped out-of-sample PIT observations:\n")
print(clipped[clip_fields], digits = 12, row.names = FALSE)
write_review(clipped[clip_fields], "46_SupplementaryClippedPITObservations")

primary_extremes <- subset(eligible, Framework == "BIC" & Scheme == "Fixed")
primary_extremes <- primary_extremes[
  order(abs(primary_extremes$StandardizedInnovation), decreasing = TRUE),
]
write_review(
  head(primary_extremes[clip_fields], 50L),
  "47_SupplementaryLargestPrimaryInnovations"
)

################################################################################
# 23.9 Cumulative Changes in Forecast Loss
################################################################################

daily_improvement <- aggregate(
  matched[
    c("MAEImprovement", "MSEImprovement", "LogScoreImprovement", "QLIKEImprovement")
  ],
  by = matched[c("Framework", "Date")],
  FUN = sum
)
daily_improvement <- daily_improvement[
  order(daily_improvement$Framework, daily_improvement$Date),
]

daily_improvement$CumulativeSSEImprovement <- ave(
  daily_improvement$MSEImprovement,
  daily_improvement$Framework,
  FUN = cumsum
)
daily_improvement$CumulativeLogScoreImprovement <- ave(
  daily_improvement$LogScoreImprovement,
  daily_improvement$Framework,
  FUN = cumsum
)
write_review(daily_improvement, "48_SupplementaryCumulativeAdaptiveImprovement")

################################################################################
# 23.10 Supplementary Figure Settings
################################################################################

theme_review <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

save_review_plot <- function(p, nm, w = 12, h = 7) {
  ggsave(file.path(fig, nm), plot = p, width = w, height = h, dpi = 300)
}

################################################################################
# 23.11 Monthly Forecast Bias and PIT Calibration
################################################################################

monthly_calibration$MonthDate <- as.Date(
  paste0(monthly_calibration$ForecastMonth, "-01")
)
p7 <- ggplot(
  monthly_calibration,
  aes(x = MonthDate, y = MeanForecastError, color = Scheme)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point() +
  facet_wrap(~ Framework) +
  labs(x = NULL, y = "Mean realized minus forecast price (EUR/MWh)", color = NULL) +
  theme_review

save_review_plot(p7, "07_SupplementaryMonthlyForecastBias.png")

p8 <- ggplot(monthly_calibration, aes(x = MonthDate, y = MeanPIT, color = Scheme)) +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point() +
  facet_wrap(~ Framework) +
  labs(x = NULL, y = "Mean predictive PIT", color = NULL) +
  theme_review

save_review_plot(p8, "08_SupplementaryMonthlyPITCalibration.png")

################################################################################
# 23.12 Weekly Refit Failures and Mean PITs by Delivery Hour
################################################################################

p9 <- ggplot(
  failures_by_week_zone,
  aes(x = as.Date(Week), y = Zone, fill = FailureRate)
) +
  geom_tile(color = "white") +
  scale_x_date(date_breaks = "1 month", date_labels = "%b") +
  facet_wrap(~ Framework) +
  scale_fill_gradient(low = "white", high = "#AA3344", limits = c(0, 1)) +
  labs(x = NULL, y = NULL, fill = "Failure rate") +
  theme_review + theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_review_plot(p9, "09_SupplementaryRefitFailureHeatmap.png")

p10 <- ggplot(market_hour_calibration, aes(x = PH, y = Zone, fill = MeanPIT)) +
  geom_tile(color = "white") +
  facet_grid(Framework ~ Scheme) +
  scale_fill_gradient2(
    low = "#4477AA",
    mid = "white",
    high = "#AA3344",
    midpoint = 0.5,
    limits = c(0, 1)
  ) +
  scale_x_continuous(breaks = seq(1, 24, by = 3)) +
  labs(x = "Delivery hour", y = NULL, fill = "Mean PIT") +
  theme_review

save_review_plot(p10, "10_SupplementaryMarketHourPITHeatmap.png")

################################################################################
# 23.13 Interval Coverage and Cumulative Squared Error Differences
################################################################################

p11 <- ggplot(market_calibration, aes(x = Zone, y = Covered95, fill = Scheme)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 0.95, linetype = "dashed") +
  facet_wrap(~ Framework) +
  coord_cartesian(ylim = c(0.75, 1)) +
  labs(x = NULL, y = "Predictive interval coverage", fill = NULL) +
  theme_review

save_review_plot(p11, "11_SupplementaryPredictiveIntervalCoverage.png")

p12 <- ggplot(
  daily_improvement,
  aes(x = Date, y = CumulativeSSEImprovement, color = Framework)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  labs(x = NULL, y = "Cumulative SSE improvement", color = NULL) +
  theme_review

save_review_plot(p12, "12_SupplementaryCumulativeSSEImprovement.png")

################################################################################
# 23.14 Final Checks and Summary
################################################################################

hash_after <- unname(tools::md5sum(checkpoint_path))
stopifnot(
  identical(hash_before, hash_after),
  nrow(forecasts) == 178560L,
  nrow(eligible) == 178512L,
  nrow(failed) == review09$RollingWindowAudit$Retained,
  nrow(clipped) == sum(review09$ForecastResults$PITClips),
  nrow(overall_calibration) == 4L,
  nrow(market_calibration) == 24L,
  nrow(market_hour_calibration) == 576L,
  nrow(monthly_calibration) == 44L,
  all(
    abs(
      overall_calibration$Covered95 +
        overall_calibration$BelowInterval95 + overall_calibration$AboveInterval95 - 1
    ) < 1e-10
  )
)

get_metric <- function(framework, scheme, metric) {
  a <- overall_calibration[
    overall_calibration$Framework == framework & overall_calibration$Scheme == scheme, ,
    drop = FALSE
  ]
  stopifnot(nrow(a) == 1L)
  a[[metric]][1L]
}

supplementary_summary09 <- data.frame(
  ValidForecastingRoutes = nrow(review09$ForecastResults),
  TotalFailedRefits = nrow(failed),
  BICFailedRefits = sum(failed$Framework == "BIC"),
  AICFailedRefits = sum(failed$Framework == "AIC"),
  FailedRefitsStartingAugustNovember =
    sum(as.Date(failed$Week) >= as.Date("2026-08-01")),
  ModelsWithRepeatedFailures = sum(failures_by_model$Failed >= 2L),
  ModelsWithFiveOrMoreFailures = sum(failures_by_model$Failed >= 5L),
  BICFixedMeanForecastError = get_metric("BIC", "Fixed", "MeanForecastError"),
  BICAdaptiveMeanForecastError = get_metric("BIC", "Adaptive", "MeanForecastError"),
  AICFixedMeanForecastError = get_metric("AIC", "Fixed", "MeanForecastError"),
  AICAdaptiveMeanForecastError = get_metric("AIC", "Adaptive", "MeanForecastError"),
  BICFixedCoverage95 = get_metric("BIC", "Fixed", "Covered95"),
  BICAdaptiveCoverage95 = get_metric("BIC", "Adaptive", "Covered95"),
  AICFixedCoverage95 = get_metric("AIC", "Fixed", "Covered95"),
  AICAdaptiveCoverage95 = get_metric("AIC", "Adaptive", "Covered95"),
  BICFixedMeanStandardizedInnovation =
    get_metric("BIC", "Fixed", "MeanStandardizedInnovation"),
  BICAdaptiveMeanStandardizedInnovation =
    get_metric("BIC", "Adaptive", "MeanStandardizedInnovation"),
  AICFixedMeanStandardizedInnovation =
    get_metric("AIC", "Fixed", "MeanStandardizedInnovation"),
  AICAdaptiveMeanStandardizedInnovation =
    get_metric("AIC", "Adaptive", "MeanStandardizedInnovation"),
  ClippedPITs = nrow(clipped),
  MaximumAbsolutePrimaryInnovation =
    max(abs(primary_extremes$StandardizedInnovation)),
  AdditionalEstimations = 0L,
  ForecastingCheckpointChanged = FALSE,
  RuntimeSeconds = as.numeric(difftime(Sys.time(), review_started, units = "secs"))
)

write_review(supplementary_summary09, "49_SupplementaryMarginalForecastingSummary")

print(supplementary_summary09, digits = 6, row.names = FALSE)

cat("\nScript 09 complete. The weekly checkpoint is ready for Script 10.\n")
