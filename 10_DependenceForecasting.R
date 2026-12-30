################################################################################
# 10 DEPENDENCE FORECASTING
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Forecast dependence between day-ahead prices one day ahead. Compare
# independence, static copulas and score-driven bivariate copulas (GAS).
# Save the dependence parameters used in the price simulations in Script 12.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Empirical resolution:
# Pair DK1, DK2, BE, NL and FR with Germany-Luxembourg (DE) at each
# delivery hour. The five pairs and 24 hours give 120 spread series.
# The six-market models describe all six prices jointly at each hour.
#
# Marginal forecasts:
# Use the fixed and weekly forecasts from Script 09 under BIC and AIC.
# The weekly scheme refits the price models every seven days on a rolling
# window of 365 days. The reference uses fixed BIC margins and FinalBIC,
# which selects across static and GAS copulas for each pair and hour.
#
# Dependence forecasts:
# Keep the copula coefficients fixed. Start each GAS path at the state
# predicted for the first day of 2026. Use that day's parameter to score
# the realised price pair, then update the state with the two probability
# integral transforms (PITs). Carry the state across weekly refits.
# Keep adjusted daylight-saving hours in the filter and omit them from
# the primary evaluation.
#
# Numerical checks:
# Two Gaussian GAS paths in the thesis required a higher numerical limit.
# This decision followed inspection of the original failures. Section 4
# checks the recursion, the analytical score and agreement across limits.
# The filter leaves the state and score untruncated.
#
# Reproducibility:
# Run the file in a fresh R session from the project folder. Use the R and
# package versions recorded in the original manifest and a C++ compiler
# compatible with Rcpp. Packages include VineCopula, mvtnorm and ggplot2.
# The original Script 10 manifest supplies the forecasting functions, C++
# source and model selections. Scripts 00-09 alone do not create this file.
# The weekly run uses a separate directory and can resume saved forecasts.
#
# Inputs:
# Estimation and diagnostic checkpoints for Scripts 02-08 in 06_Checkpoints/
# 06_Checkpoints/09_MarginalForecasting_Weekly365/MarginalForecastingCheckpoint.rds
# 07_Logs/09_MarginalForecasting_Weekly365_Completed.csv
# 06_Checkpoints/10_DependenceForecasting/DependenceForecastingManifest.rds
#
# Outputs:
# 04_Results/10_DependenceForecasting_Weekly365/Tables/
# 04_Results/10_DependenceForecasting_Weekly365/Figures/
# 06_Checkpoints/10_DependenceForecasting_Weekly365/Candidates/
# 06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingManifest.rds
# 06_Checkpoints/10_DependenceForecasting_Weekly365/DependenceForecastingCheckpoint.rds
# 07_Logs/10_DependenceForecasting_Weekly365_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# Start in the project folder or use the path set by Script 00.
PROJECT_DIR <- Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd())

################################################################################
# 1.2 Forecast Settings and Random Seed
################################################################################

# Restore the working directory on exit, including when a check fails.
run_dependence_forecasting_weekly <- function(
  project_dir = PROJECT_DIR,
  preflight_only = FALSE
) {
  cat("\nSCRIPT 10 | WEEKLY365 | COLLECTION V4\n")
  script_started <- Sys.time()

  old_wd <- getwd()
  if (!dir.exists(project_dir)) {
    if (dir.exists(file.path(old_wd, "06_Checkpoints"))) {
      project_dir <- old_wd
    } else {
      stop("Set PROJECT_DIR to the existing thesis project directory.")
    }
  }

  setwd(project_dir)
  on.exit(setwd(old_wd), add = TRUE)

  driver_version <- "10_Weekly365_v2"
  set.seed(2027, kind = "L'Ecuyer-CMRG")
  Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

################################################################################
# 1.3 Output Folders and Checkpoint Paths
################################################################################

  out <- "04_Results/10_DependenceForecasting_Weekly365"
  tab <- file.path(out, "Tables")
  fig <- file.path(out, "Figures")

  cpdir <- "06_Checkpoints/10_DependenceForecasting_Weekly365"
  cache_dir <- file.path(cpdir, "Candidates")
  cpp_dir <- file.path(cpdir, "CompiledGAS")

  manifest_path <- file.path(cpdir, "DependenceForecastingManifest.rds")
  prefix_patch_path <- file.path(cpdir, "GASPrefixTerminalPatchManifest.rds")
  checkpoint_path <- file.path(cpdir, "DependenceForecastingCheckpoint.rds")
  completion <- "07_Logs/10_DependenceForecasting_Weekly365_Completed.csv"

  # The original manifest is an input. Save the weekly manifest separately.
  template_path <- paste0(
    "06_Checkpoints/10_DependenceForecasting/",
    "DependenceForecastingManifest.rds"
  )
  marginal_completion_path <- "07_Logs/09_MarginalForecasting_Weekly365_Completed.csv"

################################################################################
# 1.4 Required Inputs
################################################################################

  source_paths <- c(
    MarginalEstimation = paste0(
      "06_Checkpoints/02_MarginalModels/Windows_2027_fixed_seed/",
      "MarginalEstimationCheckpoint.rds"
    ),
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
      "06_Checkpoints/08_DependenceDiagnostics/DependenceDiagnosticsCheckpoint.rds",
    MarginalForecasting = paste0(
      "06_Checkpoints/09_MarginalForecasting_Weekly365/",
      "MarginalForecastingCheckpoint.rds"
    )
  )

  required_paths <- c(
    source_paths,
    TemplateManifest = template_path,
    WeeklyCompletion = marginal_completion_path
  )
  absent <- required_paths[!file.exists(required_paths)]

  if (length(absent)) {
    stop(
      "Missing required input(s):\n",
      paste(absent, collapse = "\n"),
      "\nKeep the previous Script 10 manifest: the supplied old script stores ",
      "its forecasting functions, C++ filter and selection map there."
    )
  }

################################################################################
# 1.5 Checksums, Summary Statistics and Numerical Comparisons
################################################################################

  md5 <- function(path) {
    stopifnot(all(file.exists(path)))
    ans <- unname(tools::md5sum(path))
    stopifnot(!anyNA(ans))
    ans
  }

  combine_rows <- function(x) {
    x <- Filter(function(a) is.data.frame(a) && nrow(a) > 0L, x)
    if (!length(x)) return(data.frame())
    ans <- do.call(rbind, x)
    rownames(ans) <- NULL
    ans
  }

  combine_typed <- function(x, prototype) {
    y <- combine_rows(x)
    if (!nrow(y)) prototype else y
  }

  safe_max <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) max(x) else NA_real_
  }

  safe_min <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) min(x) else NA_real_
  }

  safe_mean <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }

  maximum_error <- function(x, y) {
    stopifnot(
      length(x) == length(y),
      length(x) > 0L,
      all(is.finite(x)),
      all(is.finite(y))
    )
    max(abs(as.numeric(x) - as.numeric(y)))
  }

  assert_close <- function(x, y, label, atol = 1e-7, rtol = 1e-7) {
    if (length(x) != length(y) || !length(x) ||
      any(!is.finite(x)) ||
      any(!is.finite(y)) ||
      any(abs(x - y) > atol + rtol * pmax(abs(x), abs(y)))) {
      stop(label, ": numerical comparison failed.")
    }
    invisible(TRUE)
  }
  assert_equal <- assert_close

  validate_dates <- function(actual, expected) {
    actual <- as.Date(actual)
    expected <- as.Date(expected)
    length(actual) == length(expected) && !anyNA(actual) &&
      !anyDuplicated(actual) &&
      identical(actual, expected)
  }

################################################################################
# 1.6 Tables and Checkpoints
################################################################################

  write_table <- function(x, nm) {
    write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
  }

  save_new_rds <- function(x, path) {
    if (file.exists(path)) stop("Refusing to overwrite an existing file: ", path)
    tmp <- tempfile(pattern = ".pending-", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(x, tmp, version = 2L)
    invisible(readRDS(tmp))
    if (!file.rename(tmp, path)) stop("Could not finalize file: ", path)
    invisible(path)
  }

  save_new_csv <- function(x, path) {
    if (file.exists(path)) stop("Refusing to overwrite an existing file: ", path)
    tmp <- tempfile(pattern = ".pending-", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    write.csv(x, tmp, row.names = FALSE)
    if (!file.rename(tmp, path)) stop("Could not finalize CSV: ", path)
    invisible(path)
  }

  hash_object <- function(x) {
    tmp <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(x, tmp, version = 2L)
    md5(tmp)
  }


################################################################################
# 2. ORIGINAL FORECASTING MANIFEST
################################################################################

################################################################################
# 2.1 Model Definitions and Source Files
################################################################################

  source_hashes <- setNames(md5(source_paths), names(source_paths))
  template_hash <- md5(template_path)
  completion09_hash <- md5(marginal_completion_path)

  template_manifest <- readRDS(template_path)
  required_manifest_fields <- c(
    "SourceMD5",
    "Settings",
    "GASSettings",
    "GASSupport",
    "CPPSource",
    "RouteMap",
    "ModelGrid",
    "EstimationDates",
    "ForecastDates",
    "Zones",
    "Functions",
    "RVersion",
    "PackageVersions"
  )
  stopifnot(all(required_manifest_fields %in% names(template_manifest)))

################################################################################
# 2.2 Checkpoints from Scripts 02-08
################################################################################

  # Check the original estimates and diagnostics against the manifest.
  # The weekly marginal forecasts come from Script 09.
  frozen_sources <- setdiff(names(source_paths), "MarginalForecasting")
  stopifnot(all(frozen_sources %in% names(template_manifest$SourceMD5)))
  if (!identical(
      unname(source_hashes[frozen_sources]),
      unname(template_manifest$SourceMD5[frozen_sources])
    )) {
    stop(
      "The frozen source checkpoints differ from the original Script 10 ",
      "manifest. Resolve provenance before running dependence forecasts."
    )
  }
  source_validation <- data.frame(
    Source = names(source_paths),
    MD5 = unname(source_hashes),
    Completed = TRUE,
    IntegrityValidated = TRUE,
    ValidationMethod = c(
      rep("Frozen Script10 template provenance", length(frozen_sources)),
      "Weekly Script09 completion and checkpoint provenance"
    )
  )

################################################################################
# 2.3 Packages and Version Checks
################################################################################

  required_packages <- unique(
    c(
      "Rcpp",
      "VineCopula",
      "mvtnorm",
      "ggplot2",
      names(template_manifest$PackageVersions)
    )
  )
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop(
      "Install the required R packages before running: ",
      paste(missing_packages, collapse = ", ")
    )

  }
  library(Rcpp)
  library(VineCopula)
  library(mvtnorm)
  library(ggplot2)
  current_versions <- vapply(
    names(template_manifest$PackageVersions),
    function(p) as.character(packageVersion(p)),
    character(1)
  )
  if (!identical(
      unname(current_versions),
      unname(template_manifest$PackageVersions)
    ) ||
    !identical(R.version.string, template_manifest$RVersion)) {
    stop(
      "R or package versions differ from the preserved Script 10 engine. ",
      "Use the same R/package environment as the completed previous run."
    )
  }

################################################################################
# 2.4 Sample Dates, Models and Selection Rules
################################################################################

  settings <- template_manifest$Settings
  settings$Version <- driver_version
  settings$MarginalRefitFrequency <- "Weekly"
  settings$MarginalWindowDays <- 365L
  settings$MarginalRefitDays <- 7L
  settings$ForecastWorkers <- 1L

  gas_settings <- template_manifest$GASSettings
  gas_support <- template_manifest$GASSupport
  cpp_source <- template_manifest$CPPSource
  route_map <- template_manifest$RouteMap
  model_grid <- template_manifest$ModelGrid
  estimation_dates <- as.Date(template_manifest$EstimationDates)
  forecast_dates <- as.Date(template_manifest$ForecastDates)

  zones <- template_manifest$Zones
  reference_zone <- "DE"
  local_zones <- setdiff(zones, reference_zone)

  frameworks <- c("BIC", "AIC")
  schemes <- c("Fixed", "Adaptive")
  hours <- 1:24
  n_train <- length(estimation_dates)
  n_test <- length(forecast_dates)

  # The 4,800 selections use 2,880 forecasts. Each fitted model appears
  # once with fixed margins and once with weekly margins.
  original_grid <- model_grid[!duplicated(model_grid$ModelID), , drop = FALSE]
  original_state_limit <- as.numeric(gas_settings$StateLimit)
  stopifnot(
    n_train == 731L,
    n_test == 310L,
    nrow(route_map) == 4800L,
    nrow(model_grid) == 2880L,
    !anyDuplicated(route_map$RouteID),
    !anyDuplicated(model_grid$ForecastID),
    all(route_map$ForecastID %in% model_grid$ForecastID),
    sum(route_map$Primary) == 144L,
    setequal(zones, c("DK1", "DK2", "DE", "BE", "NL", "FR")),
    is.finite(original_state_limit),
    original_state_limit > 0
  )
  stopifnot(
    all(route_map$Framework[route_map$Primary] == "BIC"),
    all(route_map$Scheme[route_map$Primary] == "Fixed"),
    all(route_map$Route[route_map$Primary] == "FinalBIC")
  )

################################################################################
# 2.5 Forecasting Functions
################################################################################

  # Load the functions into a separate environment. They read this run's
  # marginal forecasts and PITs.
  core_env <- new.env(parent = environment())

  for (nm in names(template_manifest$Functions)) {
    fn <- eval(
      parse(text = paste(template_manifest$Functions[[nm]], collapse = "\n")),
      envir = core_env
    )
    if (!is.function(fn)) stop("Invalid engine function in template: ", nm)
    assign(nm, fn, envir = core_env)
  }

  required_functions <- c(
    "filter_gas",
    "gas_link",
    "run_gas_forecast",
    "validate_gas_temporal",
    "gas_excursion_summary",
    "bivariate_logdensity",
    "multivariate_logdensity",
    "finite_tail_probabilities",
    "get_model_inputs",
    "run_model",
    "assert_equal"
  )
  stopifnot(
    all(
      vapply(
        required_functions,
        exists,
        logical(1),
        envir = core_env,
        inherits = FALSE
      )
    )
  )

  original_filter_gas <- core_env$filter_gas

################################################################################
# 2.6 Completed Runs and Output Folders
################################################################################

  # If execution stopped between saving the checkpoint and writing the log,
  # verify the checkpoint before restoring the missing completion record.
  if (file.exists(checkpoint_path)) {
    old <- readRDS(checkpoint_path)
    stopifnot(
      isTRUE(old$DependenceForecastingCompleted),
      isTRUE(old$NumericalValidationCompleted),
      isTRUE(old$TemporalValidationCompleted),
      identical(old$DriverVersion, driver_version),
      identical(old$SourceMD5, source_hashes),
      identical(old$TemplateManifestMD5, template_hash),
      file.exists(manifest_path),
      identical(old$ManifestMD5, md5(manifest_path)),
      is.data.frame(old$CompletionSummary),
      nrow(old$CompletionSummary) == 1L
    )
    complete_record <- old$CompletionSummary
    if (!is.null(old$PrefixTerminalPatch) &&
      isTRUE(old$PrefixTerminalPatch$Applied)) {
      completed_patch <- old$PrefixTerminalPatch
      stopifnot(
        identical(completed_patch$ID, "10_Weekly365_GASPrefixTerminalPatch_v1"),
        identical(completed_patch$BaseManifestMD5, md5(manifest_path)),
        identical(completed_patch$ManifestPath, prefix_patch_path),
        file.exists(prefix_patch_path),
        identical(completed_patch$ManifestMD5, md5(prefix_patch_path))
      )
      saved_patch <- readRDS(prefix_patch_path)
      stopifnot(
        identical(saved_patch$PatchID, completed_patch$ID),
        identical(saved_patch$BaseManifestMD5, completed_patch$BaseManifestMD5)
      )

    }
    complete_record$CheckpointMD5 <- md5(checkpoint_path)
    if (file.exists(completion)) {
      existing_record <- read.csv(completion, stringsAsFactors = FALSE)
      stopifnot(
        nrow(existing_record) == 1L,
        isTRUE(existing_record$Completed),
        identical(
          as.character(existing_record$CheckpointMD5),
          complete_record$CheckpointMD5
        )
      )
    } else {
      save_new_csv(complete_record, completion)
      cat("\nRestored the completion record for the validated weekly checkpoint.\n")
    }
    cat("\nScript 10 Weekly365 is already complete and matches current sources.\n")
    return(invisible(complete_record))
  }

  if (file.exists(completion)) {
    stop(
      "A weekly completion log exists without its final checkpoint. ",
      "Restore the corresponding checkpoint before continuing."
    )
  }
  for (d in c(out, tab, fig, cpdir, cache_dir, cpp_dir, dirname(completion))) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    stopifnot(dir.exists(d))
  }


################################################################################
# 3. MARGINAL FORECASTS FROM SCRIPT 09
################################################################################

################################################################################
# 3.1 Checks on Dates, Fields and Numerical Values
################################################################################

  .wk_require <- function(ok, message) {
    if (!isTRUE(ok)) stop(message, call. = FALSE)
    invisible(TRUE)
  }

  .wk_fields <- function(x, fields, label) {
    missing <- setdiff(fields, names(x))
    .wk_require(
      !length(missing),
      paste0(label, " is missing fields: ", paste(missing, collapse = ", "))
    )
    invisible(TRUE)
  }

  .wk_dates <- function(x, label = "Dates") {
    value <- tryCatch(as.Date(x), error = function(e) NULL)
    .wk_require(
      !is.null(value) && length(value) == length(x) && !anyNA(value),
      paste0(label, " contains invalid dates.")
    )
    value
  }

  .wk_equal_dates <- function(x, expected, label) {
    actual <- .wk_dates(x, label)
    target <- .wk_dates(expected, "Expected dates")
    .wk_require(
      length(actual) == length(target) &&
      !anyDuplicated(actual) &&
      all(actual == target),
      paste0(label, " does not match the ordered forecast dates.")
    )
    invisible(TRUE)
  }

  .wk_true <- function(x) is.logical(x) && length(x) > 0L && !anyNA(x) && all(x)

  .wk_close <- function(x, y, label, atol = 1e-8, rtol = 1e-9) {
    x <- as.numeric(x)
    y <- as.numeric(y)
    .wk_require(
      length(x) == length(y) && length(x) > 0L && all(is.finite(x)) &&
      all(is.finite(y)),
      paste0(label, ": invalid numerical values or lengths.")
    )
    .wk_require(
      all(abs(x - y) <= atol + rtol * pmax(abs(x), abs(y))),
      paste0(
        label,
        ": maximum discrepancy ",
        format(max(abs(x - y)), digits = 12L),
        "."
      )
    )
    invisible(TRUE)
  }

  .wk_append <- function(frame, values, label) {
    for (nm in names(values)) {
      .wk_require(
        length(values[[nm]]) == nrow(frame),
        paste0(label, ": wrong length for ", nm, ".")
      )
      if (nm %in% names(frame)) {
        .wk_require(
          identical(as.character(frame[[nm]]), as.character(values[[nm]])),
          paste0(label, ": conflicting pre-existing ", nm, ".")
        )
      } else {
        frame[[nm]] <- values[[nm]]
      }
    }
    frame
  }

################################################################################
# 3.2 Weekly Estimation Schedule and Fallbacks
################################################################################

  validate_weekly_checkpoint <- function(
    cp09,
    completion09,
    source_hashes,
    expected_dates,
    zones
  ) {
    .wk_require(is.list(cp09), "Script 09 checkpoint must be a list.")
    .wk_fields(
      cp09,
      c(
        "Settings",
        "EstimationDates",
        "ForecastDates",
        "Zones",
        "Frameworks",
        "Schemes",
        "SourceMD5",
        "Forecasts",
        "ForecastResults",
        "WeeklySchedule",
        "RollingWindowAudit",
        "RefitAudit",
        "TemporalAudit",
        "DistributionAudit",
        "CopulaInputAudit",
        "CopulaInputs",
        "ForecastingCompleted",
        "FixedForecastingCompleted",
        "AdaptiveForecastingCompleted",
        "NumericalValidationCompleted",
        "TemporalAuditCompleted",
        "OriginalModelSpecificationsRetained",
        "OriginalScalingRetained",
        "ModelsReselected",
        "SourceCheckpointsChanged"
      ),
      "Weekly Script 09 checkpoint"
    )
    .wk_fields(
      cp09$Settings,
      c(
        "Version",
        "EstimationWindow",
        "WindowDays",
        "RefitDays",
        "RefitFrequency",
        "ForecastHorizon"
      ),
      "Script 09 settings"
    )

    # Script 09 supplies one-day-ahead forecasts under both schedules.
    s <- cp09$Settings
    .wk_require(
      identical(s$EstimationWindow, "Rolling") &&
      s$WindowDays == 365L &&
      s$RefitDays == 7L && identical(s$RefitFrequency, "Weekly") &&
      s$ForecastHorizon == 1L,
      "Script 09 input is not the weekly 365-day rolling specification."
    )
    .wk_require(
      all(
        vapply(
          cp09[
            c(
              "ForecastingCompleted",
              "FixedForecastingCompleted",
              "AdaptiveForecastingCompleted",
              "NumericalValidationCompleted",
              "TemporalAuditCompleted",
              "OriginalModelSpecificationsRetained",
              "OriginalScalingRetained"
            )
          ],
          isTRUE,
          logical(1)
        )
      ) &&
      identical(cp09$ModelsReselected, FALSE) &&
      identical(cp09$SourceCheckpointsChanged, FALSE),
      "Script 09 completion, specification or validation flags are invalid."
    )

    dates <- .wk_dates(expected_dates)
    training <- .wk_dates(cp09$EstimationDates)
    .wk_equal_dates(cp09$ForecastDates, dates, "Script 09 forecast dates")
    .wk_equal_dates(
      training,
      seq.Date(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day"),
      "Script 09 estimation dates"
    )
    .wk_require(
      length(dates) == 310L && dates[1L] == as.Date("2026-01-01") &&
      dates[length(dates)] == as.Date("2026-11-06") &&
      all(diff(as.integer(dates)) == 1L) &&
      identical(as.character(cp09$Zones), as.character(zones)) &&
      length(zones) == 6L && !anyDuplicated(zones) &&
      "DE" %in% zones && setequal(cp09$Frameworks, c("BIC", "AIC")) &&
      setequal(cp09$Schemes, c("Fixed", "Adaptive")),
      "Script 09 sample, market order or forecasting schemes are incompatible."
    )

    frozen_sources <- c(
      "MarginalEstimation",
      "MarginalDiagnostics",
      "Direct",
      "Static",
      "Dynamic",
      "Multivariate",
      "DependenceDiagnostics"
    )
    .wk_require(
      all(c(frozen_sources, "MarginalForecasting") %in% names(source_hashes)) &&
      all(frozen_sources %in% names(cp09$SourceMD5)),
      "Required source checksums are missing."
    )

    for (nm in frozen_sources) {
      a <- as.character(source_hashes[[nm]])
      b <- as.character(cp09$SourceMD5[[nm]])
      .wk_require(
        length(a) == 1L && length(b) == 1L && !is.na(a) && !is.na(b) &&
        grepl("^[a-fA-F0-9]{32}$", a) &&
        identical(tolower(a), tolower(b)),
        paste0("Weekly marginal checkpoint uses a different frozen source: ", nm, ".")
      )
    }
    .wk_require(
      is.data.frame(completion09) && nrow(completion09) == 1L,
      "Script 09 completion record must contain exactly one row."
    )
    .wk_fields(
      completion09,
      c(
        "Script",
        "Completed",
        "CheckpointMD5",
        "WindowDays",
        "RefitDays",
        "WeeklyBlocks",
        "ForecastingRoutes",
        "ValidForecastingRoutes",
        "ForecastObservations",
        "ScheduledWeeklyRefits",
        "SuccessfulWeeklyRefits",
        "FailedWeeklyRefits",
        "FallbackForecastObservations"
      ),
      "Script 09 completion record"
    )

    actual_hash <- as.character(source_hashes[["MarginalForecasting"]])
    .wk_require(
      isTRUE(completion09$Completed) &&
      identical(
        as.character(completion09$Script),
        "09_MarginalForecasting_Weekly365"
      ) &&
      length(actual_hash) == 1L && !is.na(actual_hash) &&
      grepl("^[a-fA-F0-9]{32}$", actual_hash) &&
      identical(
        tolower(as.character(completion09$CheckpointMD5)),
        tolower(actual_hash)
      ) &&
      completion09$WindowDays == 365L &&
      completion09$RefitDays == 7L && completion09$WeeklyBlocks == 45L,
      "Script 09 completion record does not authenticate the weekly checkpoint."
    )

    f <- cp09$Forecasts
    needed <- c(
      "ForecastID",
      "Framework",
      "Scheme",
      "SeriesID",
      "ModelID",
      "Zone",
      "PH",
      "Date",
      "ForecastOrigin",
      "Week",
      "EstimationStart",
      "EstimationEnd",
      "StateInformationEnd",
      "EstimationObservations",
      "ParameterAgeDays",
      "Distribution",
      "ConditionalMean",
      "ConditionalSigma",
      "PITRaw",
      "PIT",
      "PITClipped",
      "LogDensity",
      "DSTAdjusted",
      "BacktestEligible",
      "WeeklyRefitSuccessful",
      "AdaptiveFallback",
      "Valid"
    )
    .wk_require(is.data.frame(f), "Script 09 Forecasts must be a data frame.")
    .wk_fields(f, needed, "Script 09 Forecasts")
    for (nm in c(
        "Date",
        "ForecastOrigin",
        "EstimationStart",
        "EstimationEnd",
        "StateInformationEnd"
      )) f[[nm]] <- .wk_dates(f[[nm]], nm)

    # Count seven-day blocks from the first delivery date. The last block
    # contains two dates.
    block_id <- 1L + (seq_along(dates) - 1L) %/% 7L
    starts <- dates[!duplicated(block_id)]
    ends <- dates[!duplicated(block_id, fromLast = TRUE)]
    block_sizes <- as.integer(tabulate(block_id))
    weeks <- as.character(starts)
    expected_routes <- 2L * 2L * length(zones) * 24L
    expected_rows <- expected_routes * length(dates)

    key <- paste(f$Framework, f$Scheme, f$Zone, f$PH, f$Date, sep = "|")
    .wk_require(
      nrow(f) == expected_rows && !anyDuplicated(key) &&
      !anyNA(
        f[
          c(
            "ForecastID",
            "Framework",
            "Scheme",
            "SeriesID",
            "ModelID",
            "Zone",
            "PH",
            "Week"
          )
        ]
      ) &&
      all(f$Framework %in% c("BIC", "AIC")) &&
      all(f$Scheme %in% c("Fixed", "Adaptive")) &&
      all(f$Zone %in% zones) &&
      all(f$PH %in% 1:24) &&
      all(f$Date %in% dates) &&
      length(unique(f$ForecastID)) == expected_routes &&
      all(f$ForecastID == paste(f$Framework, f$SeriesID, f$Scheme, sep = "_")),
      "Weekly marginal forecast identities or coverage are incomplete."
    )
    .wk_require(
      .wk_true(f$Valid) &&
      all(is.finite(f$ConditionalMean)) &&
      all(is.finite(f$ConditionalSigma) & f$ConditionalSigma > 0) &&
      all(is.finite(f$LogDensity)) &&
      all(is.finite(f$PITRaw)) &&
      all(is.finite(f$PIT) & f$PIT > 0 & f$PIT < 1) &&
      is.logical(f$PITClipped) &&
      !anyNA(f$PITClipped) &&
      is.logical(f$DSTAdjusted) &&
      !anyNA(f$DSTAdjusted) &&
      is.logical(f$BacktestEligible) &&
      !anyNA(f$BacktestEligible) &&
      all(f$BacktestEligible == !f$DSTAdjusted) &&
      is.logical(f$AdaptiveFallback) &&
      !anyNA(f$AdaptiveFallback),
      "Weekly marginal forecast values, PITs or evaluation flags are invalid."
    )
    .wk_require(
      all(f$ForecastOrigin == f$Date - 1L) &&
      all(f$StateInformationEnd == f$Date - 1L) &&
      all(f$EstimationEnd < f$Date) &&
      all(f$EstimationStart <= f$EstimationEnd) &&
      all(f$ParameterAgeDays == as.integer(f$Date - f$EstimationEnd)) &&
      all(
        f$EstimationObservations == as.integer(f$EstimationEnd - f$EstimationStart) + 1L
      ) &&
      all(as.character(f$Week) == weeks[block_id[match(f$Date, dates)]]),
      "Weekly marginal coefficient or state information sets are invalid."
    )

    # Check the dates of the estimates actually used for each forecast.
    fixed <- f$Scheme == "Fixed"
    adaptive <- !fixed
    .wk_require(
      all(f$EstimationStart[fixed] == min(training)) &&
      all(f$EstimationEnd[fixed] == max(training)) &&
      all(f$EstimationObservations[fixed] == length(training)) &&
      all(is.na(f$WeeklyRefitSuccessful[fixed])) &&
      !any(f$AdaptiveFallback[fixed]) &&
      is.logical(f$WeeklyRefitSuccessful) &&
      !anyNA(f$WeeklyRefitSuccessful[adaptive]) &&
      all(f$AdaptiveFallback[adaptive] == !f$WeeklyRefitSuccessful[adaptive]),
      "Fixed or Adaptive marginal refit status is inconsistent."
    )

    good <- adaptive & !f$AdaptiveFallback
    .wk_require(
      all(f$EstimationStart[good] == .wk_dates(f$Week[good]) - 365L) &&
      all(f$EstimationEnd[good] == .wk_dates(f$Week[good]) - 1L) &&
      all(f$EstimationObservations[good] == 365L) &&
      all(f$ParameterAgeDays[good] %in% 1:7) &&
      all(f$EstimationObservations[adaptive] %in% c(365L, length(training))),
      "Successful weekly refits do not use the intended 365-day windows."
    )

    schedule <- cp09$WeeklySchedule
    .wk_fields(
      schedule,
      c(
        "Block",
        "Week",
        "ForecastStart",
        "ForecastEnd",
        "ForecastObservations",
        "EstimationStart",
        "EstimationEnd",
        "EstimationObservations"
      ),
      "Script 09 WeeklySchedule"
    )
    .wk_require(
      is.data.frame(schedule) && nrow(schedule) == length(starts) &&
      all(schedule$Block == seq_along(starts)) &&
      identical(as.character(schedule$Week), weeks) &&
      all(.wk_dates(schedule$ForecastStart) == starts) &&
      all(.wk_dates(schedule$ForecastEnd) == ends) &&
      all(schedule$ForecastObservations == block_sizes) &&
      all(.wk_dates(schedule$EstimationStart) == starts - 365L) &&
      all(.wk_dates(schedule$EstimationEnd) == starts - 1L) &&
      all(schedule$EstimationObservations == 365L),
      "Script 09 weekly schedule is inconsistent with its forecast dates."
    )

    r <- cp09$RefitAudit
    .wk_fields(
      r,
      c(
        "ForecastID",
        "Framework",
        "SeriesID",
        "ModelID",
        "Zone",
        "PH",
        "Week",
        "RefitAttempted",
        "RefitSuccessful",
        "Fallback",
        "ForecastStart",
        "ForecastEnd",
        "IntendedEstimationStart",
        "IntendedEstimationEnd",
        "ActualEstimationStart",
        "ActualEstimationEnd",
        "EstimationObservations",
        "ForecastObservations",
        "OriginalFitFallback",
        "MaxParameterAgeDays",
        "Valid"
      ),
      "Script 09 RefitAudit"
    )
    for (nm in c(
        "ForecastStart",
        "ForecastEnd",
        "IntendedEstimationStart",
        "IntendedEstimationEnd",
        "ActualEstimationStart",
        "ActualEstimationEnd"
      )) {
      r[[nm]] <- .wk_dates(r[[nm]], paste("RefitAudit", nm))
    }

    adaptive_ids <- unique(f$ForecastID[adaptive])
    refit_key <- paste(r$ForecastID, r$Week, sep = "|")
    refit_block <- match(as.character(r$Week), weeks)
    expected_refits <- length(adaptive_ids) * length(starts)
    .wk_require(
      is.data.frame(r) && nrow(r) == expected_refits && !anyDuplicated(refit_key) &&
      !anyNA(refit_block) &&
      all(r$ForecastID %in% adaptive_ids) &&
      .wk_true(r$Valid) &&
      .wk_true(r$RefitAttempted) &&
      is.logical(r$RefitSuccessful) &&
      !anyNA(r$RefitSuccessful) &&
      is.logical(r$Fallback) &&
      !anyNA(r$Fallback) &&
      all(r$Fallback == !r$RefitSuccessful) &&
      all(r$ForecastStart == starts[refit_block]) &&
      all(r$ForecastEnd == ends[refit_block]) &&
      all(r$ForecastObservations == block_sizes[refit_block]) &&
      all(r$IntendedEstimationStart == starts[refit_block] - 365L) &&
      all(r$IntendedEstimationEnd == starts[refit_block] - 1L) &&
      all(r$ActualEstimationEnd <= r$IntendedEstimationEnd) &&
      all(
        r$EstimationObservations ==
        as.integer(r$ActualEstimationEnd - r$ActualEstimationStart) + 1L
      ) &&
      all(
        r$MaxParameterAgeDays == as.integer(r$ForecastEnd - r$ActualEstimationEnd)
      ) &&
      all(
        r$OriginalFitFallback ==
        (r$Fallback & r$ActualEstimationStart == min(training))
      ),
      "Script 09 weekly refit audit is incomplete or inconsistent."
    )

    # After a failed refit the previous window remains in effect. The first
    # fallback can therefore use the original 731-day fit.
    for (id in adaptive_ids) {
      idx <- which(r$ForecastID == id)
      idx <- idx[order(refit_block[idx])]
      last_start <- min(training)
      last_end <- max(training)
      for (j in idx) {
        if (r$RefitSuccessful[j]) {
          last_start <- r$IntendedEstimationStart[j]
          last_end <- r$IntendedEstimationEnd[j]
        }
        .wk_require(
          r$ActualEstimationStart[j] == last_start &&
          r$ActualEstimationEnd[j] == last_end,
          paste0(
            "Fallback does not retain the last accepted fit for ",
            id,
            " at ",
            r$Week[j],
            "."
          )
        )
      }
    }

    af <- f[adaptive, , drop = FALSE]
    j <- match(paste(af$ForecastID, af$Week, sep = "|"), refit_key)
    .wk_require(
      !anyNA(j) &&
      all(tabulate(j, nbins = nrow(r)) == r$ForecastObservations),
      "Adaptive forecast rows do not join one-to-one to refit blocks."
    )
    for (nm in c("Framework", "SeriesID", "ModelID", "Zone", "PH")) {
      .wk_require(
        all(as.character(af[[nm]]) == as.character(r[[nm]][j])),
        paste0("Refit audit identity mismatch in ", nm, ".")
      )
    }
    .wk_require(
      all(af$EstimationStart == r$ActualEstimationStart[j]) &&
      all(af$EstimationEnd == r$ActualEstimationEnd[j]) &&
      all(af$WeeklyRefitSuccessful == r$RefitSuccessful[j]) &&
      all(af$AdaptiveFallback == r$Fallback[j]) &&
      all(af$EstimationObservations == r$EstimationObservations[j]),
      "Adaptive forecast coefficients/status differ from the weekly refit audit."
    )

    w <- cp09$RollingWindowAudit
    .wk_fields(
      w,
      c(
        "WindowDays",
        "RefitDays",
        "Blocks",
        "ScheduledRefits",
        "Accepted",
        "Retained",
        "OriginalFitFallbacks",
        "AffectedForecasts",
        "MaxParameterAgeDays",
        "Valid"
      ),
      "Script 09 RollingWindowAudit"
    )
    .wk_require(
      is.data.frame(w) && nrow(w) == 1L && isTRUE(w$Valid) &&
      w$WindowDays == 365L && w$RefitDays == 7L && w$Blocks == length(starts) &&
      w$ScheduledRefits == nrow(r) &&
      w$Accepted == sum(r$RefitSuccessful) &&
      w$Retained == sum(r$Fallback) &&
      w$OriginalFitFallbacks == sum(r$OriginalFitFallback) &&
      w$AffectedForecasts == sum(af$AdaptiveFallback) &&
      w$MaxParameterAgeDays == max(af$ParameterAgeDays),
      "Script 09 rolling summary does not match the underlying forecast/refit records."
    )
    .wk_require(
      completion09$ForecastingRoutes == expected_routes &&
      completion09$ValidForecastingRoutes == expected_routes &&
      completion09$ForecastObservations == nrow(f) &&
      completion09$ScheduledWeeklyRefits == nrow(r) &&
      completion09$SuccessfulWeeklyRefits == sum(r$RefitSuccessful) &&
      completion09$FailedWeeklyRefits == sum(r$Fallback) &&
      completion09$FallbackForecastObservations == sum(f$AdaptiveFallback),
      "Script 09 completion totals do not match its saved checkpoint."
    )
    for (nm in c(
        "ForecastResults",
        "TemporalAudit",
        "DistributionAudit",
        "CopulaInputAudit"
      )) {
      .wk_fields(cp09[[nm]], "Valid", paste("Script 09", nm))
      .wk_require(
        .wk_true(cp09[[nm]]$Valid),
        paste0("Script 09 ", nm, " has invalid rows.")
      )
    }
    .wk_fields(
      cp09$ForecastResults,
      c("ForecastID", "Observations"),
      "Script 09 ForecastResults"
    )
    .wk_require(
      nrow(cp09$ForecastResults) == expected_routes &&
      !anyDuplicated(cp09$ForecastResults$ForecastID) &&
      setequal(cp09$ForecastResults$ForecastID, unique(f$ForecastID)) &&
      all(cp09$ForecastResults$Observations == length(dates)) &&
      nrow(cp09$CopulaInputAudit) == 576L,
      "Script 09 route or PIT matrix audit dimensions are incomplete."
    )

    keep <- c(
      "ForecastID",
      "Framework",
      "Scheme",
      "SeriesID",
      "ModelID",
      "Zone",
      "PH",
      "Date",
      "ForecastOrigin",
      "Week",
      "EstimationStart",
      "EstimationEnd",
      "StateInformationEnd",
      "EstimationObservations",
      "ParameterAgeDays",
      "WeeklyRefitSuccessful",
      "AdaptiveFallback",
      "PITClipped",
      "DSTAdjusted",
      "BacktestEligible"
    )

    audit <- data.frame(
      Source = "09_MarginalForecasting_Weekly365",
      CheckpointMD5 = actual_hash,
      Version = as.character(s$Version),
      WindowDays = 365L,
      RefitDays = 7L,
      WeeklyBlocks = length(starts),
      ForecastingRoutes = expected_routes,
      ForecastObservations = nrow(f),
      ScheduledRefits = nrow(r),
      SuccessfulRefits = sum(r$RefitSuccessful),
      FailedRefits = sum(r$Fallback),
      FallbackForecastObservations = sum(f$AdaptiveFallback),
      OriginalFitFallbacks = sum(r$OriginalFitFallback),
      MaxParameterAgeDays = max(af$ParameterAgeDays),
      CompletionChecksumValidated = TRUE,
      FrozenSourcesValidated = TRUE,
      WeeklyScheduleValidated = TRUE,
      FallbackChronologyValidated = TRUE,
      Valid = TRUE,
      stringsAsFactors = FALSE
    )
    list(Audit = audit, Schedule = schedule, MarginalAudit = f[keep])
  }

################################################################################
# 3.3 Bivariate and Six-Market PIT Matrices
################################################################################

  make_weekly_input_store <- function(
    cp09,
    in_sample_pits,
    frameworks,
    schemes,
    hours,
    zones,
    estimation_dates,
    forecast_dates,
    reference_zone = "DE"
  ) {
    store <- list()
    audits <- list()
    f <- cp09$Forecasts
    f$Date <- .wk_dates(f$Date)
    .wk_require(reference_zone %in% zones, "Reference market is missing.")

    validate_matrix <- function(U, dates, markets, label) {
      .wk_require(
        is.matrix(U) && is.numeric(U) &&
        identical(dim(U), as.integer(c(length(dates), length(markets)))) &&
        identical(colnames(U), as.character(markets)) &&
        all(is.finite(U) & U > 0 & U < 1),
        paste0(label, ": invalid PIT dimensions, market order or values.")
      )
      .wk_equal_dates(rownames(U), dates, paste(label, "rownames"))
      invisible(TRUE)
    }

    add_audit <- function(framework, scheme, sample, id, U, comparison_error = 0) {
      data.frame(
        Framework = framework,
        Scheme = scheme,
        Sample = sample,
        Dimension = ncol(U),
        InputID = id,
        Observations = nrow(U),
        MinimumPIT = min(U),
        MaximumPIT = max(U),
        MaximumRecordDifference = comparison_error,
        Valid = TRUE,
        stringsAsFactors = FALSE
      )
    }

    # Match each PIT matrix to the hourly price forecasts in delivery order.
    for (framework in frameworks) {
      .wk_require(
        !is.null(in_sample_pits[[framework]]$Six) &&
        !is.null(in_sample_pits[[framework]]$Pair) &&
        !is.null(cp09$CopulaInputs[[framework]]),
        paste0("Missing PIT framework: ", framework, ".")
      )

      for (scheme in schemes) {
        inputs <- cp09$CopulaInputs[[framework]][[scheme]]
        .wk_require(
          is.list(inputs) && length(inputs$Six) == length(hours) &&
          length(inputs$Pair) == (length(zones) - 1L) * length(hours),
          paste0("Incomplete weekly PIT inputs: ", framework, "/", scheme, ".")
        )

        for (ph in hours) {
          h <- sprintf("PH%02d", ph)
          key <- paste(framework, scheme, h, sep = "_")
          U_train <- in_sample_pits[[framework]]$Six[[h]]
          U <- inputs$Six[[h]]
          validate_matrix(U_train, estimation_dates, zones, paste(key, "in sample"))
          validate_matrix(U, forecast_dates, zones, paste(key, "out of sample"))
          store[[key]] <- setNames(vector("list", length(zones)), zones)
          max_diff <- 0

          for (zone in zones) {
            a <- f[
              f$Framework == framework & f$Scheme == scheme &
              f$PH == ph & f$Zone == zone, ,
              drop = FALSE
            ]
            .wk_require(
              nrow(a) == length(forecast_dates) && !anyDuplicated(a$Date),
              paste0("Missing/duplicate marginal records: ", key, "/", zone, ".")
            )
            a <- a[match(forecast_dates, a$Date), , drop = FALSE]
            .wk_equal_dates(a$Date, forecast_dates, paste(key, zone))

            .wk_close(
              a$PIT,
              U[, zone],
              paste(key, zone, "PIT identity"),
              atol = 1e-12,
              rtol = 0
            )
            max_diff <- max(max_diff, max(abs(a$PIT - U[, zone])))
            store[[key]][[zone]] <- a
          }
          audits[[length(audits) + 1L]] <-
            add_audit(framework, scheme, "OutOfSample", h, U, max_diff)

          # Keep the local market in the first column and DE in the second.
          for (zone in setdiff(zones, reference_zone)) {
            id <- sprintf("%s_%s_PH%02d", zone, reference_zone, ph)
            markets <- c(zone, reference_zone)
            V <- inputs$Pair[[id]]

            V_train <- in_sample_pits[[framework]]$Pair[[id]]
            validate_matrix(V, forecast_dates, markets, paste(key, id))
            validate_matrix(V_train, estimation_dates, markets, paste(key, id, "in sample"))
            .wk_close(
              V,
              U[, markets, drop = FALSE],
              paste(key, id, "pair/six PIT identity"),
              atol = 1e-12,
              rtol = 0
            )
            .wk_close(
              V_train,
              U_train[, markets, drop = FALSE],
              paste(key, id, "in-sample pair/six PIT identity"),
              atol = 1e-12,
              rtol = 0
            )
            audits[[length(audits) + 1L]] <- add_audit(
              framework,
              scheme,
              "OutOfSample",
              id,
              V,
              max(abs(V - U[, markets, drop = FALSE]))
            )
          }
        }
      }
    }
    audit <- do.call(rbind, audits)
    rownames(audit) <- NULL
    .wk_require(
      length(store) == length(frameworks) * length(schemes) * length(hours) &&
      nrow(audit) == length(frameworks) * length(schemes) * length(hours) * length(zones),
      "Weekly marginal input-store construction is incomplete."
    )
    list(Store = store, PITAudit = audit)
  }

################################################################################
# 3.4 Estimation Dates and Refit Status for Each Forecast
################################################################################

  attach_weekly_provenance <- function(
    result,
    row,
    marginal_input_store,
    zones,
    forecast_dates
  ) {
    .wk_require(is.list(result), "Dependence forecast result must be a list.")
    .wk_fields(
      row,
      c("ForecastID", "Framework", "Scheme", "PH", "Dimension"),
      "Dependence model row"
    )
    .wk_require(
      nrow(row) == 1L && row$Dimension %in% c(2L, length(zones)),
      "Dependence model row has invalid dimension or row count."
    )
    key <- paste(row$Framework, row$Scheme, sprintf("PH%02d", row$PH), sep = "_")

    inputs <- marginal_input_store[[key]]
    .wk_require(
      is.list(inputs) && setequal(names(inputs), zones),
      paste0("Missing weekly marginal input store: ", key, ".")
    )
    .wk_fields(result, "Forecasts", "Dependence forecast result")
    core <- result$Forecasts
    .wk_require(
      is.data.frame(core) && nrow(core) == length(forecast_dates),
      "Dependence forecast result has incomplete dates."
    )
    .wk_fields(
      core,
      c("Date", "ForecastOrigin", "StateInformationEnd"),
      "Core dependence forecasts"
    )
    .wk_equal_dates(core$Date, forecast_dates, paste(row$ForecastID, "forecast dates"))
    if (row$Dimension == 2L) {
      .wk_fields(core, c("MarketA", "MarketB"), "Bivariate forecasts")
      .wk_require(
        length(unique(core$MarketA)) == 1L && length(unique(core$MarketB)) == 1L,
        "Bivariate forecast market identities change across dates."
      )
      core_markets <- c(as.character(core$MarketA[1L]), as.character(core$MarketB[1L]))
    } else {
      core_markets <- zones
    }
    .wk_require(
      all(core_markets %in% zones) && !anyDuplicated(core_markets),
      "Dependence forecast contains invalid market identities."
    )

    # Record which marginal estimates were available for each price pair
    # or six-market forecast.
    add_for_markets <- function(frame, markets, label, per_pair = FALSE) {
      .wk_fields(
        frame,
        c(
          "Date",
          "ForecastID",
          "CopulaLogDensity",
          "JointLogDensity",
          "BacktestEligible"
        ),
        label
      )
      d <- .wk_dates(frame$Date)
      .wk_require(
        all(d %in% forecast_dates) &&
        all(as.character(frame$ForecastID) == as.character(row$ForecastID)),
        paste0(label, ": forecast identity/timing differs from weekly input dates.")
      )

      for (nm in intersect(c("ForecastOrigin", "StateInformationEnd"), names(frame))) {
        .wk_require(
          all(.wk_dates(frame[[nm]]) == d - 1L),
          paste0(label, ": invalid ", nm, ".")
        )
      }
      records <- lapply(
        markets,
        function(z) {
          a <- inputs[[z]]
          j <- match(d, .wk_dates(a$Date))
          .wk_require(!anyNA(j), paste0(label, ": missing marginal dates for ", z, "."))
          a[j, , drop = FALSE]
        }
      )
      marginal_log <- Reduce(`+`, lapply(records, `[[`, "LogDensity"))
      .wk_close(
        frame$JointLogDensity,
        frame$CopulaLogDensity + marginal_log,
        paste(label, "joint density identity with weekly marginals")
      )
      if ("MarginalLogDensity" %in% names(frame)) {
        .wk_close(
          frame$MarginalLogDensity,
          marginal_log,
          paste(label, "marginal density identity")
        )
      }
      eligible <- Reduce(`&`, lapply(records, `[[`, "BacktestEligible"))
      .wk_require(
        is.logical(frame$BacktestEligible) && !anyNA(frame$BacktestEligible) &&
        all(frame$BacktestEligible == eligible),
        paste0(label, ": dependence eligibility differs from its marginal inputs.")
      )
      fallback_count <- Reduce(
        `+`,
        lapply(records, function(a) as.integer(a$AdaptiveFallback))
      )
      maximum_age <- Reduce(pmax, lapply(records, `[[`, "ParameterAgeDays"))
      refit_week <- as.character(records[[1L]]$Week)
      .wk_require(
        all(
          vapply(
            records,
            function(a)
            identical(as.character(a$Week), refit_week),
            logical(1)
          )
        ),
        paste0(label, ": marginal refit schedules disagree.")
      )

      values <- list(
        AnyMarginalFallback = fallback_count > 0L,
        MarginalFallbackCount = as.integer(fallback_count),
        MaximumMarginalParameterAgeDays = as.integer(maximum_age),
        MarginalRefitWeek = refit_week
      )
      if (per_pair) {
        a <- records[[1L]]
        b <- records[[2L]]
        values <- c(
          values,
          list(
            MarginalFallbackA = a$AdaptiveFallback,
            MarginalFallbackB = b$AdaptiveFallback,
            BothMarginalsFallback = a$AdaptiveFallback & b$AdaptiveFallback,
            MarginalParameterAgeDaysA = a$ParameterAgeDays,
            MarginalParameterAgeDaysB = b$ParameterAgeDays,
            MarginalEstimationStartA = a$EstimationStart,
            MarginalEstimationStartB = b$EstimationStart,
            MarginalEstimationEndA = a$EstimationEnd,
            MarginalEstimationEndB = b$EstimationEnd,
            MarginalWeeklyRefitSuccessfulA = a$WeeklyRefitSuccessful,
            MarginalWeeklyRefitSuccessfulB = b$WeeklyRefitSuccessful
          )
        )

        for (nm in intersect(c("PIT_A", "PIT_B"), names(frame))) {
          target <- if (nm == "PIT_A") a$PIT else b$PIT
          .wk_close(
            frame[[nm]],
            target,
            paste(label, nm, "weekly identity"),
            atol = 1e-12,
            rtol = 0
          )
        }
      }
      .wk_append(frame, values, label)
    }
    result$Forecasts <- add_for_markets(
      core,
      core_markets,
      paste(row$ForecastID, "core"),
      per_pair = row$Dimension == 2L
    )
    if (!is.null(result$PairForecasts) && nrow(result$PairForecasts) > 0L) {
      pairs <- result$PairForecasts
      .wk_fields(pairs, c("MarketA", "MarketB", "Date"), "Pair forecasts")
      .wk_require(
        all(pairs$MarketA %in% zones) && all(pairs$MarketB %in% zones) &&
        all(pairs$MarketA != pairs$MarketB),
        "Pair forecasts contain invalid markets."
      )
      pair_key <- paste(pairs$MarketA, pairs$MarketB, sep = "|")
      unique_pairs <- unique(pairs[c("MarketA", "MarketB")])
      unordered <- paste(
        pmin(as.character(unique_pairs$MarketA), as.character(unique_pairs$MarketB)),
        pmax(as.character(unique_pairs$MarketA), as.character(unique_pairs$MarketB)),
        sep = "|"
      )
      expected_count <- if (row$Dimension == 2L) 1L else choose(length(zones), 2L)
      .wk_require(
        nrow(unique_pairs) == expected_count && !anyDuplicated(unordered) &&
        nrow(pairs) == expected_count * length(forecast_dates),
        "Pair forecast coverage is incomplete or duplicates reverse market orientations."
      )

      parts <- list()
      for (p in unique(pair_key)) {
        idx <- which(pair_key == p)
        part <- pairs[idx, , drop = FALSE]
        .wk_equal_dates(part$Date, forecast_dates, paste(row$ForecastID, p, "pair dates"))
        markets <- c(as.character(part$MarketA[1L]), as.character(part$MarketB[1L]))
        if (row$Dimension == 2L) .wk_require(
          identical(markets, core_markets),
          "Bivariate core and pair records disagree on market orientation."
        )
        parts[[p]] <- add_for_markets(
          part,
          markets,
          paste(row$ForecastID, p),
          per_pair = TRUE
        )
        parts[[p]]$.WeeklyOriginalRow <- idx
      }
      joined <- do.call(rbind, parts)

      joined <- joined[order(joined$.WeeklyOriginalRow), , drop = FALSE]
      joined$.WeeklyOriginalRow <- NULL

      # Keep the original row order and integer row names.
      attr(joined, "row.names") <- attr(pairs, "row.names")
      result$PairForecasts <- joined
    }
    result
  }


################################################################################
# 4. GAS FILTER AND FORECAST VALIDATION
################################################################################

################################################################################
# 4.1 Records for Gaussian GAS Paths That Exceed the State Limit
################################################################################

  gas_recovery_empty_tables <- function() {
    list(
      Audit = data.frame(
        ForecastID = character(),
        ModelID = character(),
        Framework = character(),
        Scheme = character(),
        PairID = character(),
        PH = integer(),
        PrimarySelected = logical(),
        OriginalStateLimit = double(),
        SelectedStateLimit = double(),
        IndependentStateLimit = double(),
        OriginalFailureObservation = integer(),
        OriginalFailureReason = character(),
        FirstStateLimitExceedance = integer(),
        IndependentStateError = double(),
        IndependentParameterError = double(),
        IndependentDensityError = double(),
        IndependentScoreError = double(),
        IndependentNextStateError = double(),
        OriginalCoefficientsRetained = logical(),
        OriginalRecursionRetained = logical(),
        OriginalScoreRetained = logical(),
        ExPostNumericalExtension = logical(),
        MaximumParameterError = double(),
        MaximumRecursionError = double(),
        MaximumDensityError = double(),
        MaximumScoreError = double(),
        MaximumAbsoluteState = double(),
        MaximumAbsoluteScore = double(),
        MinimumCorrelation = double(),
        MaximumCorrelation = double(),
        OriginalLimitExceedances = integer(),
        NearBoundaryCorrelations = integer(),
        TerminalState = double(),
        Valid = logical(),
        stringsAsFactors = FALSE
      ),
      PrefixAudit = data.frame(
        ForecastID = character(),
        ValidOriginalPrefixObservations = integer(),
        PrefixAvailable = logical(),
        PrefixValidationMethod = character(),
        OriginalFailureObservation = integer(),
        FirstStateLimitExceedance = integer(),
        FirstExceedanceState = double(),
        MaximumPrefixStateError = double(),
        MaximumPrefixParameterError = double(),
        MaximumPrefixDensityError = double(),
        MaximumPrefixScoreError = double(),
        MaximumPrefixNextStateError = double(),
        InitialStateError = double(),
        InitialParameterError = double(),
        Valid = logical(),
        stringsAsFactors = FALSE
      ),
      Sensitivity = data.frame(
        ForecastID = character(),
        StateLimit = double(),
        Valid = logical(),
        FailureObservation = integer(),
        FailureReason = character(),
        MaximumAbsoluteState = double(),
        MaximumAbsoluteScore = double(),
        MinimumCorrelation = double(),
        MaximumCorrelation = double(),
        LogLikelihood = double(),
        stringsAsFactors = FALSE
      ),
      Paths = data.frame(
        ForecastID = character(),
        ModelID = character(),
        Framework = character(),
        Scheme = character(),
        PairID = character(),
        Observation = integer(),
        Date = as.Date(character()),
        PIT_A = double(),
        PIT_B = double(),
        State = double(),
        Correlation = double(),
        Score = double(),
        NextState = double(),
        LogDensity = double(),
        ExceedsOriginalLimit = logical(),
        NearCorrelationBoundary = logical(),
        stringsAsFactors = FALSE
      )
    )
  }

################################################################################
# 4.2 Numerical Tolerances
################################################################################

  gas_recovery_max_error <- function(x, y) {
    x <- as.numeric(x)
    y <- as.numeric(y)
    stopifnot(
      length(x) > 0L,
      length(x) == length(y),
      all(is.finite(x)),
      all(is.finite(y))
    )
    max(abs(x - y))
  }

  gas_recovery_tolerance <- function(name, default = 1e-7) {
    value <- recovery_settings[[name]]
    if (is.null(value)) value <- default
    stopifnot(length(value) == 1L, is.finite(value), value > 0)
    as.numeric(value)
  }

  gas_recovery_assert_equal <- function(x, y, label) {
    stopifnot(is.function(core_env$assert_equal))
    core_env$assert_equal(x, y, label)
    invisible(TRUE)
  }

################################################################################
# 4.3 GAS Filter with a Specified State Limit
################################################################################

  # Vary only the numerical limit used by the compiled filter.
  gas_recovery_filter_explicit <- function(U, model, initial_state, limit) {
    stopifnot(
      is.matrix(U),
      ncol(U) == 2L,
      nrow(U) > 0L,
      all(is.finite(U)),
      all(U > 0 & U < 1),
      length(initial_state) == 1L,
      is.finite(initial_state),
      length(limit) == 1L,
      is.finite(limit),
      limit >= original_state_limit,
      length(model$FamilyCode) == 1L,
      model$FamilyCode == 1L,
      is.function(core_env$gas_filter_cpp)
    )
    core_env$gas_filter_cpp(
      U = U,
      family = model$FamilyCode,
      mu = model$Mu,
      alpha = model$Alpha,
      beta = model$Beta,
      par2 = model$Par2,
      lower = model$Lower,
      upper = model$Upper,
      initial_state = initial_state,
      score_step = gas_settings$ScoreStep,
      state_limit = limit,
      return_path = TRUE
    )
  }

################################################################################
# 4.4 Analytical Gaussian Copula Score
################################################################################

  gas_recovery_gaussian_score <- function(U, state, upper) {
    # Differentiate the Gaussian log density with respect to the state,
    # using rho = upper * tanh(state).
    x <- qnorm(U[, 1L])
    y <- qnorm(U[, 2L])
    rho <- upper * tanh(state)
    denominator <- 1 - rho^2
    quadratic <- x^2 - 2 * rho * x * y + y^2
    score_rho <- rho / denominator + x * y / denominator -
      rho * quadratic / denominator^2
    score_state <- score_rho * upper * (1 - tanh(state)^2)
    stopifnot(all(is.finite(score_state)))
    as.numeric(score_state)
  }

################################################################################
# 4.5 Checks on the State, Score and Log Density
################################################################################

  gas_recovery_validate_path <- function(result, U, model, label) {
    n <- nrow(U)
    stopifnot(
      isTRUE(result$Valid),
      length(result$State) == n,
      length(result$Parameter) == n,
      length(result$Score) == n,
      length(result$LogDensity) == n,
      length(result$NextState) == 1L,
      all(is.finite(result$State)),
      all(is.finite(result$Parameter)),
      all(is.finite(result$Score)),
      all(is.finite(result$LogDensity)),
      is.finite(result$NextState),
      all(abs(result$Parameter) < 1),
      is.finite(model$Upper),
      model$Upper > 0,
      model$Upper < 1
    )
    expected_parameter <- model$Upper * tanh(result$State)
    expected_next <- model$Mu + model$Beta * (result$State - model$Mu) +
      model$Alpha * result$Score
    actual_next <- c(result$State[-1L], result$NextState)
    reference_density <- core_env$bivariate_logdensity(
      U,
      model$FamilyCode,
      result$Parameter,
      model$Par2
    )
    reference_score <- gas_recovery_gaussian_score(U, result$State, model$Upper)
    gas_recovery_assert_equal(
      result$State[1L],
      model$InitialState,
      paste(label, "initial predictive state")
    )
    gas_recovery_assert_equal(
      result$Parameter,
      expected_parameter,
      paste(label, "unchanged Gaussian parameter link")
    )
    gas_recovery_assert_equal(
      actual_next,
      expected_next,
      paste(label, "unchanged GAS recursion")
    )
    gas_recovery_assert_equal(
      result$LogDensity,
      reference_density,
      paste(label, "independent Gaussian density")
    )
    gas_recovery_assert_equal(
      result$Score,
      reference_score,
      paste(label, "analytical latent-state score")
    )
    data.frame(
      MaximumParameterError =
        gas_recovery_max_error(result$Parameter, expected_parameter),
      MaximumRecursionError = gas_recovery_max_error(actual_next, expected_next),
      MaximumDensityError =
        gas_recovery_max_error(result$LogDensity, reference_density),
      MaximumScoreError = gas_recovery_max_error(result$Score, reference_score),
      MaximumAbsoluteState = max(abs(c(result$State, result$NextState))),
      MaximumAbsoluteScore = max(abs(result$Score)),
      MinimumCorrelation = min(result$Parameter),
      MaximumCorrelation = max(result$Parameter),
      OriginalLimitExceedances =
        as.integer(sum(abs(result$State) > original_state_limit)),
      NearBoundaryCorrelations = as.integer(sum(abs(result$Parameter) > 0.99)),
      TerminalState = as.numeric(result$NextState),
      Valid = TRUE
    )
  }

################################################################################
# 4.6 Comparison of Gaussian GAS Paths across State Limits
################################################################################

  discover_gas_limit <- function(row, U, model) {
    stopifnot(
      is.data.frame(row),
      nrow(row) == 1L,
      row$Type == "GAS",
      all(
        c("ForecastID", "ModelID", "Framework", "Scheme", "PairID", "PH") %in% names(row)
      ),
      is.matrix(U),
      ncol(U) == 2L,
      nrow(U) == n_test,
      length(forecast_dates) == n_test,
      all(is.finite(U)),
      all(U > 0 & U < 1),
      length(model$InitialState) == 1L,
      is.finite(model$InitialState),
      is.function(core_env$filter_gas)
    )

    id <- as.character(row$ForecastID)
    empty <- gas_recovery_empty_tables()

    # Try the original filter first. Only a Gaussian state-limit failure
    # qualifies for a further check.
    original <- core_env$filter_gas(U, model, model$InitialState)
    if (isTRUE(original$Valid)) {
      return(c(list(Limit = as.numeric(original_state_limit)), empty))
    }
    reason <- paste(original$Reason, collapse = " ")
    if (model$FamilyCode != 1L ||
      !grepl("Invalid latent state", reason, ignore.case = TRUE)) {
      stop(
        "Unresolved GAS forecast ",
        id,
        ": ",
        reason,
        ". Numerical continuation is restricted to Gaussian latent-state-limit failures.",
        call. = FALSE
      )

    }
    failure_index <- as.integer(original$InvalidObservation)
    stopifnot(
      length(failure_index) == 1L,
      !is.na(failure_index),
      failure_index >= 1L,
      failure_index <= n_test + 1L
    )
    if (abs(model$InitialState) > original_state_limit) {
      stop(
        "Initial in-sample GAS state is outside its original accepted limit for ",
        id,
        "; this is not an out-of-sample continuation failure.",
        call. = FALSE
      )
    }

    diagnostic_limits <- c(100, 250, 500, 1000, 10000)

    # The choice of limit depends on the filter checks alone.
    if (!is.null(recovery_settings$DiagnosticStateLimits)) {
      stopifnot(
        identical(
          as.numeric(recovery_settings$DiagnosticStateLimits),
          as.numeric(diagnostic_limits)
        )
      )
    }

    permitted_limit <- if (is.null(recovery_settings$MaximumPermittedDiagnosticLimit)) {
      10000
    } else {
      as.numeric(recovery_settings$MaximumPermittedDiagnosticLimit)
    }
    stopifnot(
      length(permitted_limit) == 1L,
      is.finite(permitted_limit),
      permitted_limit >= original_state_limit
    )

    limits <- sort(
      unique(
        c(
          original_state_limit,
          diagnostic_limits[
            diagnostic_limits > original_state_limit &
            diagnostic_limits <= permitted_limit
          ]
        )
      )
    )
    filters <- setNames(vector("list", length(limits)), as.character(limits))
    sensitivity <- vector("list", length(limits))

    for (j in seq_along(limits)) {
      limit <- limits[j]
      candidate <- gas_recovery_filter_explicit(U, model, model$InitialState, limit)
      filters[[j]] <- candidate
      valid <- isTRUE(candidate$Valid)
      invalid_at <-
        if (valid) NA_integer_ else as.integer(candidate$InvalidObservation)
      if (length(invalid_at) != 1L) invalid_at <- NA_integer_
      sensitivity[[j]] <- data.frame(
        ForecastID = id,
        StateLimit = as.numeric(limit),
        Valid = valid,
        FailureObservation = invalid_at,
        FailureReason = if (valid) "" else paste(candidate$Reason, collapse = " "),
        MaximumAbsoluteState =
          if (valid) max(abs(c(candidate$State, candidate$NextState))) else NA_real_,
        MaximumAbsoluteScore = if (valid) max(abs(candidate$Score)) else NA_real_,
        MinimumCorrelation = if (valid) min(candidate$Parameter) else NA_real_,
        MaximumCorrelation = if (valid) max(candidate$Parameter) else NA_real_,
        LogLikelihood = if (valid) sum(candidate$LogDensity) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
    sensitivity <- do.call(rbind, sensitivity)

    original_cpp <- filters[[as.character(original_state_limit)]]
    stopifnot(
      !isTRUE(original_cpp$Valid),
      grepl(
        "Invalid latent state",
        paste(original_cpp$Reason, collapse = " "),
        ignore.case = TRUE
      ),
      identical(as.integer(original_cpp$InvalidObservation), failure_index)
    )
    successful <- sensitivity$StateLimit[sensitivity$Valid]
    if (length(successful) < 2L) {
      print(sensitivity, row.names = FALSE)
      stop(
        "No independently confirmed finite Gaussian GAS continuation for ",
        id,
        ". At least two successful rejection limits are required.",
        call. = FALSE
      )
    }

    # Use the first successful limit and check the full path at a second one.
    selected_limit <- successful[1L]
    independent_limit <- successful[2L]
    stopifnot(
      selected_limit > original_state_limit,
      independent_limit > selected_limit
    )

    recovered <- filters[[as.character(selected_limit)]]
    independent <- filters[[as.character(independent_limit)]]
    compared_fields <- c("State", "Parameter", "Score", "LogDensity", "NextState")
    independent_errors <- setNames(numeric(length(compared_fields)), compared_fields)

    for (field in compared_fields) {
      gas_recovery_assert_equal(
        recovered[[field]],
        independent[[field]],
        paste(id, "independent rejection-limit check", field)
      )
      independent_errors[[field]] <- gas_recovery_max_error(
        recovered[[field]], independent[[field]]
      )
    }
    stopifnot(
      max(independent_errors) <= gas_recovery_tolerance("IndependentLimitTolerance")
    )
    validation <- gas_recovery_validate_path(recovered, U, model, id)
    all_states <- c(recovered$State, recovered$NextState)
    exceeded <- which(abs(all_states) > original_state_limit)
    stopifnot(
      length(exceeded) > 0L,
      exceeded[1L] > 1L,
      max(abs(all_states)) < selected_limit
    )

    first_exceedance <- as.integer(exceeded[1L])

    # A run with m observations also checks state m + 1. If state k is the
    # first outside the limit, the last valid run uses k - 2 observations.
    # When k = 2, only the initial state precedes the failed update.
    prefix_n <- min(first_exceedance - 2L, n_test)
    prefix <- NULL
    while (prefix_n > 0L) {
      trial <- core_env$filter_gas(
        U[seq_len(prefix_n), , drop = FALSE],
        model,
        model$InitialState
      )
      if (isTRUE(trial$Valid)) {
        prefix <- trial
        break
      }
      if (!grepl(
          "Invalid latent state",
          paste(trial$Reason, collapse = " "),
          ignore.case = TRUE
        )) {
        stop(
          "Unexpected original-prefix failure for ",
          id,
          ": ",
          paste(trial$Reason, collapse = " "),
          call. = FALSE
        )
      }
      prefix_n <- prefix_n - 1L
    }
    prefix_available <- prefix_n > 0L
    prefix_errors <- setNames(rep(NA_real_, 5L), compared_fields)
    if (prefix_available) {
      for (field in setdiff(compared_fields, "NextState")) {
        gas_recovery_assert_equal(
          prefix[[field]],
          recovered[[field]][seq_len(prefix_n)],
          paste(id, "original accepted prefix", field)
        )
        prefix_errors[[field]] <- gas_recovery_max_error(
          prefix[[field]],
          recovered[[field]][seq_len(prefix_n)]
        )
      }
      gas_recovery_assert_equal(
        prefix$NextState,
        all_states[prefix_n + 1L],
        paste(id, "original prefix terminal update")
      )
      prefix_errors[["NextState"]] <- gas_recovery_max_error(
        prefix$NextState,
        all_states[prefix_n + 1L]
      )
      stopifnot(max(prefix_errors) <= gas_recovery_tolerance("PrefixTolerance"))
    } else {
      stopifnot(first_exceedance == 2L)
    }

    prefix_audit <- data.frame(
      ForecastID = id,
      ValidOriginalPrefixObservations = as.integer(prefix_n),
      PrefixAvailable = prefix_available,
      PrefixValidationMethod = if (prefix_available) {
        "Original accepted prefix including terminal update"
      } else {
        "No complete original prefix; initial state/link and analytical recursion validated"
      },
      OriginalFailureObservation = failure_index,
      FirstStateLimitExceedance = first_exceedance,
      FirstExceedanceState = as.numeric(all_states[first_exceedance]),
      MaximumPrefixStateError = prefix_errors[["State"]],
      MaximumPrefixParameterError = prefix_errors[["Parameter"]],
      MaximumPrefixDensityError = prefix_errors[["LogDensity"]],
      MaximumPrefixScoreError = prefix_errors[["Score"]],
      MaximumPrefixNextStateError = prefix_errors[["NextState"]],
      InitialStateError =
        gas_recovery_max_error(recovered$State[1L], model$InitialState),
      InitialParameterError = gas_recovery_max_error(
        recovered$Parameter[1L],
        model$Upper * tanh(model$InitialState)
      ),
      Valid = TRUE,
      stringsAsFactors = FALSE
    )
    audit <- cbind(
      data.frame(
        ForecastID = id,
        ModelID = as.character(row$ModelID),
        Framework = as.character(row$Framework),
        Scheme = as.character(row$Scheme),
        PairID = as.character(row$PairID),
        PH = as.integer(row$PH),
        PrimarySelected = isTRUE(row$PrimarySelected),
        OriginalStateLimit = as.numeric(original_state_limit),
        SelectedStateLimit = as.numeric(selected_limit),
        IndependentStateLimit = as.numeric(independent_limit),
        OriginalFailureObservation = failure_index,
        OriginalFailureReason = reason,
        FirstStateLimitExceedance = first_exceedance,
        IndependentStateError = independent_errors[["State"]],
        IndependentParameterError = independent_errors[["Parameter"]],
        IndependentDensityError = independent_errors[["LogDensity"]],
        IndependentScoreError = independent_errors[["Score"]],
        IndependentNextStateError = independent_errors[["NextState"]],
        OriginalCoefficientsRetained = TRUE,
        OriginalRecursionRetained = TRUE,
        OriginalScoreRetained = TRUE,
        ExPostNumericalExtension = TRUE,
        stringsAsFactors = FALSE
      ),
      validation
    )

    paths <- data.frame(
      ForecastID = id,
      ModelID = as.character(row$ModelID),
      Framework = as.character(row$Framework),
      Scheme = as.character(row$Scheme),
      PairID = as.character(row$PairID),
      Observation = seq_len(n_test),
      Date = as.Date(forecast_dates),
      PIT_A = as.numeric(U[, 1L]),
      PIT_B = as.numeric(U[, 2L]),
      State = as.numeric(recovered$State),
      Correlation = as.numeric(recovered$Parameter),
      Score = as.numeric(recovered$Score),
      NextState = as.numeric(c(recovered$State[-1L], recovered$NextState)),
      LogDensity = as.numeric(recovered$LogDensity),
      ExceedsOriginalLimit = abs(recovered$State) > original_state_limit,
      NearCorrelationBoundary = abs(recovered$Parameter) > 0.99,
      stringsAsFactors = FALSE
    )
    stopifnot(
      identical(names(audit), names(empty$Audit)),
      identical(names(prefix_audit), names(empty$PrefixAudit)),
      identical(names(sensitivity), names(empty$Sensitivity)),
      identical(names(paths), names(empty$Paths))
    )
    list(
      Limit = as.numeric(selected_limit),
      Audit = audit,
      PrefixAudit = prefix_audit,
      Sensitivity = sensitivity,
      Paths = paths
    )
  }

################################################################################
# 4.7 Forecasts with the Validated Limit
################################################################################

  run_with_gas_limit <- function(row, limit) {
    stopifnot(
      is.data.frame(row),
      nrow(row) == 1L,
      length(limit) == 1L,
      is.finite(limit),
      limit >= original_state_limit,
      is.function(core_env$run_model),
      is.function(core_env$filter_gas)
    )
    if (limit == original_state_limit) return(core_env$run_model(row))

    model <- original_models[[as.character(row$ModelID)]]
    stopifnot(row$Type == "GAS", !is.null(model), model$FamilyCode == 1L)
    previous_filter <- core_env$filter_gas
    on.exit(assign("filter_gas", previous_filter, envir = core_env), add = TRUE)
    chosen_limit <- as.numeric(limit)

    replacement <- function(U, model, initial_state) {
      gas_recovery_filter_explicit(U, model, initial_state, chosen_limit)
    }
    assign("filter_gas", replacement, envir = core_env)

    # Use the same model and timing checks with the new limit for this path.
    core_env$run_model(row)
  }

################################################################################
# 4.8 Timing of Fixed and Weekly Forecasts
################################################################################

  scheme_timing_audit <- function(
    model_grid,
    original_models,
    forecast_records,
    pair_forecasts,
    forecast_dates
  ) {
    tolerance <- 1e-7

    assert <- function(ok, message) {
      if (!isTRUE(ok)) stop("Scheme timing audit: ", message, call. = FALSE)
    }

    require_fields <- function(x, fields, label) {
      assert(is.data.frame(x), paste(label, "must be a data frame."))
      absent <- setdiff(fields, names(x))
      assert(!length(absent), paste(label, "missing", paste(absent, collapse = ", ")))
    }

    difference <- function(x, y, label) {
      x <- as.numeric(x)
      y <- as.numeric(y)
      assert(
        length(x) > 0L && length(x) == length(y),
        paste(label, "length mismatch.")
      )
      assert(
        all(is.finite(x)) && all(is.finite(y)),
        paste(label, "has nonfinite values.")
      )
      max(abs(x - y))
    }

    check_small <- function(x, label) {
      assert(length(x) == 1L && is.finite(x) && x <= tolerance, label)
    }

    valid_dates <- function(x) {
      x <- as.Date(x)
      length(x) == length(forecast_dates) && !anyNA(x) &&
        !anyDuplicated(x) &&
        identical(as.integer(x), as.integer(forecast_dates))
    }

    empty_audit <- data.frame(
      ModelID = character(),
      Framework = character(),
      Dimension = integer(),
      Type = character(),
      ComparedObservations = integer(),
      SameForecastDates = logical(),
      SameEligibility = logical(),
      StaticParameterError = numeric(),
      StaticSecondParameterError = numeric(),
      MultivariatePairCorrelationError = numeric(),
      InitialGASStateError = numeric(),
      InitialGASParameterDifference = numeric(),
      InitialParameterLinkChecked = logical(),
      InitialParameterLinkError = numeric(),
      InitialParameterLinkMethod = character(),
      CurrentPITRequiredForInitialState = logical(),
      Valid = logical(),
      stringsAsFactors = FALSE
    )

    empty_january <- data.frame(
      ModelID = character(),
      Framework = character(),
      Dimension = integer(),
      Type = character(),
      ComparedObservations = integer(),
      MaximumParameterDifference = numeric(),
      MaximumStateDifference = numeric(),
      MaximumCopulaLogDensityDifference = numeric(),
      MaximumJointLogDensityDifference = numeric(),
      MeanCopulaLogDensityDifferenceAdaptiveMinusFixed = numeric(),
      MeanJointLogDensityDifferenceAdaptiveMinusFixed = numeric(),
      EqualityRequired = logical(),
      Valid = logical(),
      stringsAsFactors = FALSE
    )
    require_fields(
      model_grid,
      c("ModelID", "ForecastID", "Framework", "Scheme", "Dimension", "Type"),
      "Model grid"
    )
    require_fields(
      forecast_records,
      c(
        "ForecastID",
        "Date",
        "BacktestEligible",
        "CopulaLogDensity",
        "JointLogDensity"
      ),
      "Forecast records"
    )

    forecast_dates <- as.Date(forecast_dates)
    assert(
      length(forecast_dates) > 0L && !anyNA(forecast_dates) &&
      !anyDuplicated(forecast_dates) &&
      !is.unsorted(forecast_dates),
      "Invalid target dates."
    )
    assert(
      !anyDuplicated(model_grid$ForecastID),
      "Duplicate ForecastID in model grid."
    )
    if (!nrow(model_grid)) return(
      list(Audit = empty_audit, JanuaryDifferences = empty_january)
    )

    forecast_index <- split(
      seq_len(nrow(forecast_records)),
      as.character(forecast_records$ForecastID)
    )
    pair_index <- if (is.data.frame(pair_forecasts) &&
      "ForecastID" %in% names(pair_forecasts)) {
      split(seq_len(nrow(pair_forecasts)), as.character(pair_forecasts$ForecastID))
    } else list()

    ids <- unique(as.character(model_grid$ModelID))
    audit_rows <- vector("list", length(ids))
    january_rows <- vector("list", length(ids))

    # Check the Gaussian link directly. For other families, use the stored
    # link only when its arguments can be identified.
    link_value <- function(model) {
      if (identical(as.integer(model$FamilyCode), 1L)) {
        upper <- as.numeric(model$Upper)
        assert(
          length(upper) == 1L && is.finite(upper) && upper > 0 && upper < 1,
          "Invalid Gaussian link bound."
        )
        return(
          list(
            value = upper * tanh(model$InitialState),
            method = "Gaussian analytic link"
          )
        )
      }

      engine <- get0(
        "core_env",
        envir = environment(scheme_timing_audit),
        inherits = TRUE
      )
      link_fn <- if (is.environment(engine)) {
        get0("gas_link", envir = engine, mode = "function", inherits = FALSE)
      } else NULL
      if (is.null(link_fn)) {
        link_fn <- get0(
          "gas_link",
          envir = parent.frame(2L),
          mode = "function",
          inherits = TRUE
        )
      }
      if (is.null(link_fn)) return(
        list(value = NULL, method = "Not available; full GAS audit required")
      )

      aliases <- list(
        f = model$InitialState,
        state = model$InitialState,
        x = model$InitialState,
        initial_state = model$InitialState,
        latent_state = model$InitialState,
        model = model,
        family = model$FamilyCode,
        family_code = model$FamilyCode,
        code = model$FamilyCode,
        lower = model$Lower,
        upper = model$Upper
      )

      formal_names <- names(formals(link_fn))
      unknown <- setdiff(formal_names, c(names(aliases), "..."))
      if (length(unknown)) {
        return(
          list(
            value = NULL,
            method = "Unmapped template link signature; full GAS audit required"
          )
        )
      }

      arguments <- aliases[intersect(formal_names, names(aliases))]
      value <- do.call(link_fn, arguments)
      assert(
        is.numeric(value) && length(value) == 1L && is.finite(value),
        "Template GAS link returned an invalid initial parameter."
      )
      list(value = as.numeric(value), method = "Inherited template gas_link")
    }

    for (i in seq_along(ids)) {
      id <- ids[i]
      grid <- model_grid[as.character(model_grid$ModelID) == id, , drop = FALSE]
      assert(
        nrow(grid) == 2L &&
        setequal(as.character(grid$Scheme), c("Fixed", "Adaptive")),
        paste(id, "must have exactly one Fixed and one Adaptive forecast.")
      )
      assert(
        length(unique(grid$Framework)) == 1L &&
        length(unique(grid$Dimension)) == 1L && length(unique(grid$Type)) == 1L,
        paste(id, "inconsistent scheme metadata.")
      )
      model <- original_models[[id]]
      assert(is.list(model), paste(id, "has no frozen original model."))

      get_scheme <- function(scheme) {
        key <- as.character(grid$ForecastID[as.character(grid$Scheme) == scheme])
        ix <- forecast_index[[key]]
        assert(
          length(ix) == length(forecast_dates),
          paste(key, "incomplete forecast records.")
        )
        result <- forecast_records[ix, , drop = FALSE]
        result <- result[order(as.Date(result$Date)), , drop = FALSE]
        assert(valid_dates(result$Date), paste(key, "date mismatch."))
        assert(
          is.logical(result$BacktestEligible) && !anyNA(result$BacktestEligible),
          paste(key, "invalid eligibility flags.")
        )
        result
      }

      # Both schedules start from the same fitted copula. The marginal PITs
      # can differ from the first day and affect the next GAS state.
      fixed <- get_scheme("Fixed")
      adaptive <- get_scheme("Adaptive")
      assert(
        identical(fixed$BacktestEligible, adaptive$BacktestEligible),
        paste(id, "Fixed and Adaptive eligibility differs.")
      )

      dimension <- as.integer(grid$Dimension[1L])
      type <- as.character(grid$Type[1L])
      static_error <- static_second_error <- mv_error <- state_error <-
        initial_par_difference <- initial_link_error <- NA_real_
      link_checked <- FALSE
      link_method <- "Not applicable"
      if (dimension == 2L) {
        require_fields(fixed, c("Par", "Par2"), paste(id, "Fixed parameters"))
        require_fields(adaptive, c("Par", "Par2"), paste(id, "Adaptive parameters"))
        assert(
          length(model$Par2) == 1L && is.finite(model$Par2),
          paste(id, "invalid frozen Par2.")
        )

        static_second_error <- max(
          difference(fixed$Par2, rep(model$Par2, nrow(fixed)), paste(id, "Fixed Par2")),
          difference(
            adaptive$Par2,
            rep(model$Par2, nrow(adaptive)),
            paste(id, "Adaptive Par2")
          )
        )
        check_small(static_second_error, paste(id, "second parameter changed."))
        if (type == "GAS") {
          require_fields(fixed, "State", paste(id, "Fixed GAS states"))
          require_fields(adaptive, "State", paste(id, "Adaptive GAS states"))
          assert(
            length(model$InitialState) == 1L && is.finite(model$InitialState),
            paste(id, "invalid frozen initial GAS state.")
          )

          state_error <- difference(
            c(fixed$State[1L], adaptive$State[1L]),
            rep(model$InitialState, 2L),
            paste(id, "first predictive GAS state")
          )
          initial_par_difference <- difference(
            fixed$Par[1L],
            adaptive$Par[1L],
            paste(id, "first predictive parameter")
          )
          check_small(
            state_error,
            paste(id, "first GAS state differs from frozen NextState.")
          )
          check_small(
            initial_par_difference,
            paste(id, "first GAS parameter differs between schemes.")
          )

          linked <- link_value(model)
          link_method <- linked$method
          if (!is.null(linked$value)) {
            link_checked <- TRUE
            initial_link_error <- difference(
              c(fixed$Par[1L], adaptive$Par[1L]),
              rep(linked$value, 2L),
              paste(id, "initial GAS link")
            )
            check_small(
              initial_link_error,
              paste(id, "first GAS parameter does not match the initial-state link.")
            )
          }
        } else {
          assert(type == "Static", paste(id, "unsupported bivariate model type."))
          assert(
            length(model$Par) == 1L && is.finite(model$Par),
            paste(id, "invalid frozen parameter.")
          )
          static_error <- max(
            difference(
              fixed$Par,
              rep(model$Par, nrow(fixed)),
              paste(id, "Fixed static parameter")
            ),
            difference(
              adaptive$Par,
              rep(model$Par, nrow(adaptive)),
              paste(id, "Adaptive static parameter")
            )
          )
          check_small(static_error, paste(id, "static parameter changed."))
        }
      } else {
        assert(
          dimension == 6L && type == "Multivariate",
          paste(id, "unsupported multivariate model.")
        )
        require_fields(
          pair_forecasts,
          c("ForecastID", "Date", "MarketA", "MarketB", "BacktestEligible"),
          "Pair forecast records"
        )

        correlation_field <- intersect(
          c("Par", "Correlation", "Rho"), names(pair_forecasts)
        )
        assert(
          length(correlation_field) > 0L,
          "Multivariate pair forecasts have no correlation field."
        )
        correlation_field <- correlation_field[1L]
        assert(
          is.matrix(model$R) && !is.null(rownames(model$R)) &&
          !is.null(colnames(model$R)),
          paste(id, "frozen correlation matrix requires market dimnames.")
        )

        get_pairs <- function(scheme) {
          key <- as.character(grid$ForecastID[as.character(grid$Scheme) == scheme])
          result <- pair_forecasts[pair_index[[key]], , drop = FALSE]
          assert(
            nrow(result) == choose(dimension, 2L) * length(forecast_dates),
            paste(id, scheme, "has incomplete pair records.")
          )
          result <- result[
            order(result$MarketA, result$MarketB, as.Date(result$Date)), ,
            drop = FALSE
          ]
          assert(
            !anyDuplicated(result[c("MarketA", "MarketB", "Date")]),
            paste(id, scheme, "has duplicate pair-date records.")
          )
          assert(
            is.logical(result$BacktestEligible) && !anyNA(result$BacktestEligible),
            paste(id, scheme, "has invalid pair eligibility.")
          )

          pair_dates <- split(
            as.Date(result$Date),
            interaction(result$MarketA, result$MarketB, drop = TRUE)
          )
          assert(
            length(pair_dates) == choose(dimension, 2L) &&
            all(vapply(pair_dates, valid_dates, logical(1))),
            paste(id, scheme, "has incomplete pair dates.")
          )
          result
        }

        fp <- get_pairs("Fixed")
        ap <- get_pairs("Adaptive")
        keys <- c("MarketA", "MarketB", "Date")
        for (key in keys) assert(
          identical(as.character(fp[[key]]), as.character(ap[[key]])),
          paste(id, "pair identifiers differ between schemes.")
        )
        assert(
          identical(fp$BacktestEligible, ap$BacktestEligible),
          paste(id, "pair eligibility differs.")
        )

        row_index <- match(as.character(fp$MarketA), rownames(model$R))
        column_index <- match(as.character(fp$MarketB), colnames(model$R))
        assert(
          !anyNA(row_index) && !anyNA(column_index),
          paste(id, "unknown pair market in frozen matrix.")
        )

        expected <- model$R[cbind(row_index, column_index)]
        mv_error <- max(
          difference(
            fp[[correlation_field]],
            expected,
            paste(id, "Fixed pair correlations")
          ),
          difference(
            ap[[correlation_field]],
            expected,
            paste(id, "Adaptive pair correlations")
          )
        )
        check_small(mv_error, paste(id, "multivariate pair correlations changed."))
      }
      audit_rows[[i]] <- data.frame(
        ModelID = id,
        Framework = as.character(grid$Framework[1L]),
        Dimension = dimension,
        Type = type,
        ComparedObservations = as.integer(nrow(fixed)),
        SameForecastDates = TRUE,
        SameEligibility = TRUE,
        StaticParameterError = static_error,
        StaticSecondParameterError = static_second_error,
        MultivariatePairCorrelationError = mv_error,
        InitialGASStateError = state_error,
        InitialGASParameterDifference = initial_par_difference,
        InitialParameterLinkChecked = link_checked,
        InitialParameterLinkError = initial_link_error,
        InitialParameterLinkMethod = link_method,
        CurrentPITRequiredForInitialState = FALSE,
        Valid = TRUE,
        stringsAsFactors = FALSE
      )

      # The first weekly fit uses 2025 alone. Fixed and weekly forecasts
      # can therefore differ in January.
      jan <- format(forecast_dates, "%Y-%m") == "2026-01"
      if (any(jan)) {
        f <- fixed[jan, , drop = FALSE]
        a <- adaptive[jan, , drop = FALSE]
        january_rows[[i]] <- data.frame(
          ModelID = id,
          Framework = as.character(grid$Framework[1L]),
          Dimension = dimension,
          Type = type,
          ComparedObservations = as.integer(sum(jan)),
          MaximumParameterDifference = if (dimension == 2L)
            difference(f$Par, a$Par, paste(id, "January parameters")) else NA_real_,
          MaximumStateDifference = if (type == "GAS")
            difference(f$State, a$State, paste(id, "January states")) else NA_real_,
          MaximumCopulaLogDensityDifference = difference(
            f$CopulaLogDensity,
            a$CopulaLogDensity,
            paste(id, "January copula density")
          ),
          MaximumJointLogDensityDifference = difference(
            f$JointLogDensity,
            a$JointLogDensity,
            paste(id, "January joint density")
          ),
          MeanCopulaLogDensityDifferenceAdaptiveMinusFixed =
            mean(a$CopulaLogDensity - f$CopulaLogDensity),
          MeanJointLogDensityDifferenceAdaptiveMinusFixed =
            mean(a$JointLogDensity - f$JointLogDensity),
          EqualityRequired = FALSE,
          Valid = TRUE,
          stringsAsFactors = FALSE
        )
      }
    }

    audit <- do.call(rbind, audit_rows)
    january_rows <- Filter(Negate(is.null), january_rows)
    january <-
      if (length(january_rows)) do.call(rbind, january_rows) else empty_january
    rownames(audit) <- rownames(january) <- NULL
    list(Audit = audit, JanuaryDifferences = january)
  }

################################################################################
# 4.9 Checks on Individual Forecasts
################################################################################

  validate_candidate_result <- function(result, row, manifest_hash, forecast_dates) {
    # The calling function checks the file signature before reusing a result.
    fail <- function(message) stop("Candidate validation: ", message, call. = FALSE)
    assert <- function(ok, message) if (!isTRUE(ok)) fail(message)

    required_fields <- function(x, fields, label) {
      assert(is.data.frame(x), paste(label, "is not a data frame."))
      absent <- setdiff(fields, names(x))
      assert(!length(absent), paste(label, "missing", paste(absent, collapse = ", ")))
    }

    exact_metadata <- function(x, fields, label) {
      required_fields(x, fields, label)
      for (field in fields) {
        expected <- as.character(row[[field]][1L])
        value <- as.character(x[[field]])
        assert(
          length(value) > 0L && !anyNA(value) && all(value == expected),
          paste(label, field, "does not match the model grid.")
        )
      }
    }

    valid_dates <- function(x) {
      x <- as.Date(x)
      length(x) == length(forecast_dates) && !anyNA(x) && !anyDuplicated(x) &&
        identical(as.integer(x), as.integer(forecast_dates))
    }
    assert(
      is.character(manifest_hash) && length(manifest_hash) == 1L &&
      !is.na(manifest_hash) &&
      grepl("^[a-fA-F0-9]{32}$", manifest_hash),
      "Invalid manifest hash."
    )
    required_fields(
      row,
      c("ForecastID", "ModelID", "Framework", "Scheme", "Type", "Dimension"),
      "Grid row"
    )
    assert(nrow(row) == 1L, "Expected one grid row.")

    forecast_dates <- as.Date(forecast_dates)
    assert(
      length(forecast_dates) > 0L && !anyNA(forecast_dates) &&
      !anyDuplicated(forecast_dates),
      "Invalid forecast dates."
    )
    assert(is.list(result), "Result is not a list.")
    assert(
      all(
        c(
          "Summary",
          "Forecasts",
          "PairForecasts",
          "NumericalAudit",
          "TemporalAudit"
        ) %in% names(result)
      ),
      "Missing candidate result components."
    )

    identity_fields <- c(
      "ForecastID",
      "ModelID",
      "Framework",
      "Scheme",
      "Type",
      "Dimension"
    )
    exact_metadata(result$Summary, identity_fields, "Summary")
    required_fields(result$Summary, "Valid", "Summary")
    assert(
      nrow(result$Summary) == 1L && isTRUE(result$Summary$Valid),
      "Summary is not a valid single row."
    )

    f <- result$Forecasts
    exact_metadata(f, identity_fields, "Forecasts")
    required_fields(
      f,
      c(
        "Date",
        "Valid",
        "CopulaLogDensity",
        "JointLogDensity",
        "BacktestEligible",
        "ForecastOrigin",
        "StateInformationEnd"
      ),
      "Forecasts"
    )
    assert(
      valid_dates(f$Date),
      "Forecast dates are missing, duplicated, reordered or incorrect."
    )
    assert(
      is.logical(f$Valid) && !anyNA(f$Valid) && all(f$Valid),
      "Invalid forecast flags."
    )
    assert(
      is.logical(f$BacktestEligible) && !anyNA(f$BacktestEligible),
      "Invalid forecast eligibility."
    )
    assert(
      all(is.finite(f$CopulaLogDensity)) &&
      all(is.finite(f$JointLogDensity)),
      "Nonfinite forecast log density."
    )
    assert(
      all(as.Date(f$ForecastOrigin) == forecast_dates - 1L) &&
      all(as.Date(f$StateInformationEnd) == forecast_dates - 1L),
      "Forecast timing differs from day t-1."
    )
    if ("MarginalLogDensity" %in% names(f)) {
      assert(
        all(is.finite(f$MarginalLogDensity)) &&
        max(abs(f$JointLogDensity - f$CopulaLogDensity - f$MarginalLogDensity)) <= 1e-7,
        "Joint density does not equal marginal plus copula log densities."
      )
    }
    if ("Observations" %in% names(result$Summary)) {
      assert(
        identical(
          as.integer(result$Summary$Observations),
          as.integer(length(forecast_dates))
        ),
        "Summary observation count differs from target dates."
      )
    }

    audit <- result$NumericalAudit
    required_fields(audit, c("ForecastID", "Valid"), "Numerical audit")
    exact_metadata(audit, "ForecastID", "Numerical audit")
    assert(
      nrow(audit) == 1L && isTRUE(audit$Valid),
      "Numerical audit is invalid or empty."
    )
    if (as.character(row$Type) == "GAS") {
      required_fields(f, c("State", "Par", "Par2"), "GAS forecast")
      assert(
        all(is.finite(f$State)) && all(is.finite(f$Par)) &&
        all(is.finite(f$Par2)),
        "GAS states or parameters are nonfinite."
      )

      temporal <- result$TemporalAudit
      required_fields(
        temporal,
        c(
          "ForecastID",
          "Valid",
          "StatePrefixError",
          "ParameterPrefixError",
          "StatePerturbationError",
          "ParameterPerturbationError"
        ),
        "GAS temporal audit"
      )
      exact_metadata(temporal, "ForecastID", "GAS temporal audit")
      assert(
        nrow(temporal) > 0L && is.logical(temporal$Valid) &&
        !anyNA(temporal$Valid) &&
        all(temporal$Valid),
        "GAS temporal audit is empty or invalid."
      )
      for (field in c(
          "StatePrefixError",
          "ParameterPrefixError",
          "StatePerturbationError",
          "ParameterPerturbationError"
        )) {
        errors <- temporal[[field]]
        assert(
          is.numeric(errors) && any(is.finite(errors)) &&
          !any(is.infinite(errors)) &&
          all(abs(errors[is.finite(errors)]) <= 1e-7),
          paste("GAS temporal check failed:", field)
        )
      }
    }

    p <- result$PairForecasts
    required_fields(
      p,
      c(
        "ForecastID",
        "Date",
        "MarketA",
        "MarketB",
        "CopulaLogDensity",
        "JointLogDensity",
        "BacktestEligible"
      ),
      "Pair forecasts"
    )
    exact_metadata(p, "ForecastID", "Pair forecasts")

    # A six-market forecast contains 15 distinct price pairs.
    pair_count <- if (as.integer(row$Dimension) == 2L) 1L else
      choose(as.integer(row$Dimension), 2L)
    assert(
      nrow(p) == pair_count * length(forecast_dates) &&
      !anyDuplicated(p[c("MarketA", "MarketB", "Date")]),
      "Pair forecast count or identifiers are invalid."
    )
    assert(
      all(is.finite(p$CopulaLogDensity)) &&
      all(is.finite(p$JointLogDensity)) &&
      is.logical(p$BacktestEligible) &&
      !anyNA(p$BacktestEligible),
      "Invalid pair density or eligibility."
    )

    dates_by_pair <- split(
      as.Date(p$Date), interaction(p$MarketA, p$MarketB, drop = TRUE)
    )
    assert(
      length(dates_by_pair) == pair_count &&
      all(vapply(dates_by_pair, valid_dates, logical(1))),
      "Pair forecast dates differ from target dates."
    )

    for (field in intersect(c("PIT_A", "PIT_B"), names(p))) {
      assert(
        all(is.finite(p[[field]])) && all(p[[field]] > 0 & p[[field]] < 1),
        paste("Invalid", field)
      )
    }
    invisible(TRUE)
  }


################################################################################
# 5. ESTIMATED COPULA MODELS
################################################################################

################################################################################
# 5.1 Estimates and Model Specifications
################################################################################

  marginal <- readRDS(source_paths[["MarginalDiagnostics"]])
  static <- readRDS(source_paths[["Static"]])
  dynamic <- readRDS(source_paths[["Dynamic"]])
  multivariate <- readRDS(source_paths[["Multivariate"]])
  marginal_forecast <- readRDS(source_paths[["MarginalForecasting"]])

  stopifnot(
    isTRUE(marginal$PITDiagnosticsCompleted),
    isTRUE(static$EstimationCompleted),
    isTRUE(dynamic$EstimationCompleted),
    isTRUE(multivariate$EstimationCompleted),
    isTRUE(marginal_forecast$ForecastingCompleted),
    isTRUE(marginal_forecast$NumericalValidationCompleted),
    isTRUE(marginal_forecast$TemporalAuditCompleted),
    nrow(marginal_forecast$Forecasts) == 178560L
  )

  two_parameter_families <- c(2L, 7L, 17L, 27L, 37L)

  get_support <- function(code) {
    a <- gas_support[gas_support$FamilyCode == code, , drop = FALSE]
    stopifnot(nrow(a) == 1L)
    a
  }

################################################################################
# 5.2 Static, GAS and Six-Market Parameters
################################################################################

  get_original_model <- function(row) {
    code <- as.integer(row$FamilyCode)
    id <- as.character(row$ModelID)
    if (row$Type == "Static") {
      a <- static$CandidateResults[
        static$CandidateResults$ModelID == id, ,
        drop = FALSE
      ]
      stopifnot(
        nrow(a) == 1L,
        isTRUE(a$Valid),
        a$FamilyCode == code,
        a$Framework == row$Framework,
        a$PairID == row$PairID
      )
      theta <- if (code == 0L) {
        0
      } else {
        as.numeric(a$Par)
      }
      eta <- if (code %in% two_parameter_families) {
        as.numeric(a$Par2)
      } else {
        0
      }
      stopifnot(is.finite(theta), is.finite(eta))
      return(
        list(
          ModelID = id,
          Type = "Static",
          FamilyCode = code,
          Par = theta,
          Par2 = eta,
          OriginalLogLik = as.numeric(a$LogLik)
        )
      )
    }
    if (row$Type == "GAS") {
      fit <- dynamic$DynamicFits[[id]]
      stopifnot(
        !is.null(fit),
        isTRUE(fit$Summary$Valid),
        isTRUE(fit$Filter$Valid),
        fit$Summary$FamilyCode == code,
        fit$Summary$Framework == row$Framework,
        fit$Summary$PairID == row$PairID
      )
      a <- fit$Summary
      support <- get_support(code)
      eta <- if (code %in% two_parameter_families) {
        as.numeric(a$Par2)
      } else {
        0
      }
      stopifnot(
        all(is.finite(c(a$Mu, a$Alpha, a$Beta, eta, fit$Filter$NextState))),
        a$Alpha >= 0,
        a$Beta >= 0,
        a$Beta < 1
      )
      return(
        list(
          ModelID = id,
          Type = "GAS",
          FamilyCode = code,
          Mu = as.numeric(a$Mu),
          Alpha = as.numeric(a$Alpha),
          Beta = as.numeric(a$Beta),
          Par2 = eta,
          Lower = as.numeric(support$NominalLower),
          Upper = as.numeric(support$NominalUpper),
          InitialState = as.numeric(fit$Filter$NextState),
          InSampleFilter = fit$Filter,
          OriginalLogLik = as.numeric(a$LogLik)
        )
      )
    }
    fit <- multivariate$MultivariateFits[[id]]
    stopifnot(
      !is.null(fit),
      isTRUE(fit$Summary$Valid),
      fit$Summary$FamilyCode == code,
      fit$Summary$Framework == row$Framework,
      fit$Summary$PH == row$PH
    )
    R <- as.matrix(fit$R)
    nu <- if (code == 2L) {
      as.numeric(fit$Nu)
    } else {
      NA_real_
    }
    stopifnot(
      identical(dim(R), c(6L, 6L)),
      all(is.finite(R)),
      maximum_error(R, t(R)) <= settings$MatrixTolerance,
      maximum_error(diag(R), rep(1, 6L)) <=
      settings$MatrixTolerance
    )
    if (!is.null(colnames(R))) {
      stopifnot(identical(colnames(R), zones))
    }
    if (!is.null(rownames(R))) {
      stopifnot(identical(rownames(R), zones))
    }
    dimnames(R) <- list(zones, zones)
    eig <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
    stopifnot(min(eig) > settings$MatrixTolerance)
    if (code == 0L) {
      stopifnot(maximum_error(R, diag(6)) <= settings$MatrixTolerance)
    }
    if (code == 2L) {
      stopifnot(is.finite(nu), nu > 2)
    }
    list(
      ModelID = id,
      Type = "Multivariate",
      FamilyCode = code,
      R = R,
      Nu = nu,
      OriginalLogLik = as.numeric(fit$Summary$LogLik),
      OriginalLogDensity = as.numeric(fit$LogDensity),
      MinimumEigenvalue = min(eig),
      ConditionNumber = max(eig) / min(eig)
    )
  }

################################################################################
# 5.3 Distinct Fitted Models
################################################################################

  # Retrieve each fit once, even when both marginal schedules use it.
  original_models <- setNames(
    vector("list", nrow(original_grid)),
    original_grid$ModelID
  )

  for (i in seq_len(nrow(original_grid))) {
    row <- original_grid[i, , drop = FALSE]
    original_models[[row$ModelID]] <- get_original_model(row)
  }
  stopifnot(length(original_models) == nrow(original_grid))
  cat("\nRecovered original copula models:", length(original_models), "\n")


################################################################################
# 6. MARGINAL INPUT CHECKS
################################################################################

################################################################################
# 6.1 Weekly Forecasts and Refit Records
################################################################################

  completion09 <- read.csv(marginal_completion_path, stringsAsFactors = FALSE)

  weekly_validation <- validate_weekly_checkpoint(
    marginal_forecast,
    completion09,
    source_hashes,
    forecast_dates,
    zones
  )

  weekly_schedule <- weekly_validation$Schedule
  marginal_forecast_audit <- weekly_validation$MarginalAudit
  marginal_weekly_audit <- weekly_validation$Audit
  marginal_refit_audit <- marginal_forecast$RefitAudit
  marginal_rolling_audit <- marginal_forecast$RollingWindowAudit
  marginal_settings <- marginal_forecast$Settings

################################################################################
# 6.2 In-Sample and Out-of-Sample PITs
################################################################################

  in_sample_pits <- list(
    BIC = list(Pair = marginal$BivariatePIT, Six = marginal$CopulaInputs),
    AIC = list(
      Pair = marginal$AICCopulaInputs$Pair,
      Six = marginal$AICCopulaInputs$Six
    )
  )
  out_sample_pits <- marginal_forecast$CopulaInputs
  marginal_records <- marginal_forecast$Forecasts

  input_bundle <- make_weekly_input_store(
    marginal_forecast,
    in_sample_pits,
    frameworks,
    schemes,
    hours,
    zones,
    estimation_dates,
    forecast_dates,
    reference_zone
  )
  marginal_input_store <- input_bundle$Store
  pit_audit <- input_bundle$PITAudit
  rm(input_bundle)

################################################################################
# 6.3 Source Files and Validation Tables
################################################################################

  provenance_validation <- rbind(
    data.frame(
      Source = frozen_sources,
      Origin = "Preserved Script10 template manifest",
      RecordedMD5 = unname(template_manifest$SourceMD5[frozen_sources]),
      ActualMD5 = unname(source_hashes[frozen_sources]),
      Valid = TRUE
    ),
    data.frame(
      Source = frozen_sources,
      Origin = "Weekly Script09 checkpoint",
      RecordedMD5 = unname(marginal_forecast$SourceMD5[frozen_sources]),
      ActualMD5 = unname(source_hashes[frozen_sources]),
      Valid = TRUE
    ),
    data.frame(
      Source = "MarginalForecasting",
      Origin = "Weekly Script09 completion",
      RecordedMD5 = as.character(completion09$CheckpointMD5),
      ActualMD5 = source_hashes[["MarginalForecasting"]],
      Valid = TRUE
    )
  )

  write_table(source_validation, "01_SourceCheckpointValidation")
  write_table(provenance_validation, "02_SourceProvenanceValidation")
  write_table(pit_audit, "03_PredictivePITInputValidation")
  write_table(marginal_weekly_audit, "59_WeeklyMarginalInputAudit")
  write_table(weekly_schedule, "60_WeeklyMarginalSchedule")
  write_table(marginal_forecast_audit, "61_MarginalForecastProvenance")

  cat("\nWeekly marginal provenance, refit schedule and PIT alignment: PASSED\n")

  rm(marginal, static, dynamic, multivariate, marginal_forecast, marginal_records)
  invisible(gc())


################################################################################
# 7. GAS FILTER AND NUMERICAL INTEGRATION
################################################################################

################################################################################
# 7.1 Compiled GAS Filter
################################################################################

  # Compile the filter stored with the original dependence models.
  Rcpp::sourceCpp(
    code = paste(cpp_source, collapse = "\n"),
    env = core_env,
    cacheDir = cpp_dir,
    rebuild = FALSE,
    showOutput = FALSE,
    verbose = FALSE
  )
  stopifnot(is.function(core_env$gas_filter_cpp))

################################################################################
# 7.2 Gauss-Legendre Nodes and Weights
################################################################################

  gauss_legendre <- function(n) {
    i <- seq_len(n - 1L)
    b <- i / sqrt(4 * i^2 - 1)
    J <- matrix(0, n, n)
    J[cbind(i, i + 1L)] <- b
    J[cbind(i + 1L, i)] <- b
    e <- eigen(J, symmetric = TRUE)
    o <- order(e$values)
    nodes <- (e$values[o] + 1) / 2
    weights <- e$vectors[1L, o]^2
    stopifnot(
      all(nodes > 0 & nodes < 1),
      all(weights > 0),
      abs(sum(weights) - 1) <= 1e-10
    )
    list(Nodes = nodes, Weights = weights)
  }

  # Compare two quadrature orders when checking the tail probabilities.
  quadrature <- gauss_legendre(settings$QuadratureNodes)
  quadrature_check <- gauss_legendre(settings$QuadratureCheckNodes)


################################################################################
# 8. DENSITY CHECKS AND IN-SAMPLE RECONSTRUCTION
################################################################################

################################################################################
# 8.1 Gaussian and Student-t Copula Log Densities
################################################################################

  reference_elliptical_logdensity <- function(U, family, R, nu = NA_real_) {
    stopifnot(is.matrix(U), all(is.finite(U)), all(U > 0 & U < 1))
    if (family == 0L) return(rep(0, nrow(U)))
    if (family == 1L) {
      Z <- matrix(qnorm(U), nrow = nrow(U), ncol = ncol(U))
      return(
        mvtnorm::dmvnorm(Z, sigma = R, log = TRUE) -
        rowSums(matrix(dnorm(Z, log = TRUE), nrow = nrow(U)))
      )
    }
    if (family == 2L) {
      stopifnot(is.finite(nu), nu > 2)
      Z <- matrix(qt(U, df = nu), nrow = nrow(U), ncol = ncol(U))
      return(
        mvtnorm::dmvt(Z, sigma = R, df = nu, log = TRUE) -
        rowSums(matrix(dt(Z, df = nu, log = TRUE), nrow = nrow(U)))
      )
    }
    stop("Unsupported multivariate copula family in frozen model: ", family)
  }

################################################################################
# 8.2 Reference Density Checks
################################################################################

  density_unit_audit <- combine_rows(
    lapply(
      c(0L, 1L, 2L),
      function(code) {
        U <- cbind(c(0.01, 0.17, 0.50, 0.83, 0.99), c(0.92, 0.25, 0.60, 0.10, 0.98))
        rho <- if (code == 0L) 0 else 0.45
        nu <- if (code == 2L) 7 else 0
        actual <- core_env$bivariate_logdensity(U, code, rho, nu)
        R <- matrix(c(1, rho, rho, 1), 2L, 2L)
        expected <- reference_elliptical_logdensity(U, code, R, nu)
        assert_close(actual, expected, paste("Bivariate density unit test", code))
        data.frame(
          FamilyCode = code,
          Check = "Independent elliptical/independence density",
          MaximumError = maximum_error(actual, expected),
          Valid = TRUE
        )
      }
    )
  )

  write_table(density_unit_audit, "06_DensityUnitValidation")

################################################################################
# 8.3 In-Sample Likelihoods and Initial GAS States
################################################################################

  reconstruction_list <- vector("list", nrow(original_grid))

  for (i in seq_len(nrow(original_grid))) {
    row <- original_grid[i, , drop = FALSE]
    model <- original_models[[row$ModelID]]
    U <- if (row$Dimension == 2L) {
      in_sample_pits[[row$Framework]]$Pair[[row$PairID]]
    } else {
      in_sample_pits[[row$Framework]]$Six[[sprintf("PH%02d", row$PH)]]
    }
    stopifnot(is.matrix(U), nrow(U) == n_train, ncol(U) == row$Dimension)
    state_error <- NA_real_
    next_error <- NA_real_
    if (row$Type == "GAS") {
      # The last in-sample update gives the state for 1 January 2026.
      saved <- model$InSampleFilter
      stopifnot(length(saved$State) == n_train, is.finite(saved$State[1L]))
      refiltered <- original_filter_gas(U, model, saved$State[1L])
      stopifnot(isTRUE(refiltered$Valid))
      for (field in c("State", "Parameter", "Score", "LogDensity", "NextState")) {
        assert_close(
          refiltered[[field]],
          saved[[field]],
          paste("Original GAS reconstruction", row$ModelID, field)
        )
      }
      log_density <- refiltered$LogDensity
      state_error <- maximum_error(refiltered$State, saved$State)
      next_error <- maximum_error(refiltered$NextState, model$InitialState)
    } else if (row$Dimension == 2L) {
      log_density <- core_env$bivariate_logdensity(
        U,
        model$FamilyCode,
        model$Par,
        model$Par2
      )
    } else {
      log_density <- reference_elliptical_logdensity(
        U,
        model$FamilyCode,
        model$R,
        model$Nu
      )
      assert_close(
        log_density,
        model$OriginalLogDensity,
        paste("Original multivariate densities", row$ModelID)
      )
    }
    assert_close(
      sum(log_density),
      model$OriginalLogLik,
      paste("Original copula likelihood", row$ModelID),
      atol = 1e-5,
      rtol = 1e-7
    )
    reconstruction_list[[i]] <- data.frame(
      ModelID = row$ModelID,
      Type = row$Type,
      Dimension = row$Dimension,
      LikelihoodError = abs(sum(log_density) - model$OriginalLogLik),
      MaximumStateError = state_error,
      TerminalStateError = next_error,
      Valid = TRUE
    )
  }

  reconstruction_audit <- combine_rows(reconstruction_list)
  rm(reconstruction_list)
  write_table(reconstruction_audit, "08_OriginalDependenceReconstruction")
  cat("\nFrozen copula likelihoods and GAS states reconstructed: PASSED\n")


################################################################################
# 9. WEEKLY FORECASTING MANIFEST
################################################################################

################################################################################
# 9.1 Compatibility with Earlier Checks on the Terminal State
################################################################################

  # An earlier checkpoint may use k - 1 in the check on the initial part
  # of the GAS path. Allow only the documented change to k - 2 and record
  # it separately so that the original files remain intact.
  resolve_weekly_manifest <- function(
      current_manifest,
      manifest_path,
      cache_dir,
      patch_path
  ) {
    patch_id <- "10_Weekly365_GASPrefixTerminalPatch_v1"
    helper_name <- "discover_gas_limit"
    current_statement <- "prefix_n <- min(first_exceedance - 2L, n_test)"
    legacy_statement <- "prefix_n <- min(first_exceedance - 1L, n_test)"

    fail <- function(message) {
      stop("Weekly manifest compatibility: ", message, call. = FALSE)
    }

    require_true <- function(condition, message) {
      if (!isTRUE(condition)) fail(message)
      invisible(TRUE)
    }
    require_true(
      is.list(current_manifest) &&
        is.list(current_manifest$WrapperFunctions) &&
        !anyDuplicated(names(current_manifest$WrapperFunctions)),
      "The current manifest must contain uniquely named wrapper definitions."
    )
    for (path in list(manifest_path, cache_dir, patch_path)) {
      require_true(
        is.character(path) && length(path) == 1L && !is.na(path) && nzchar(path),
        "A manifest, cache or patch path is invalid."
      )
    }
    require_true(
      !identical(manifest_path, patch_path),
      "The patch manifest requires a separate path from the base manifest."
    )

    current_helper <- current_manifest$WrapperFunctions[[helper_name]]
    require_true(
      is.character(current_helper) && length(current_helper) == 1L &&
        !is.na(current_helper),
      "The current discover_gas_limit definition is missing or malformed."
    )
    matches <- gregexpr(current_statement, current_helper, fixed = TRUE)[[1L]]
    require_true(
      sum(matches > 0L) == 1L,
      paste(
        "Expected exactly one occurrence of the known corrected prefix statement.",
        "No generic helper migration is permitted."
      )
    )

    no_patch <- function(base_hash) {
      list(
        ManifestMD5 = base_hash,
        Patch = list(
          Applied = FALSE,
          ID = NA_character_,
          ManifestPath = NA_character_,
          ManifestMD5 = NA_character_,
          BaseManifestMD5 = base_hash
        )
      )
    }
    if (!file.exists(manifest_path)) {
      require_true(
        !file.exists(patch_path),
        "A patch manifest exists without its original base manifest. Restore the base manifest."
      )
      existing_cache <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)
      require_true(
        !length(existing_cache),
        "Candidate files exist without their base manifest. Their provenance cannot be inferred."
      )
      save_new_rds(current_manifest, manifest_path)
      return(no_patch(md5(manifest_path)))
    }

    base_hash <- md5(manifest_path)
    previous_manifest <- readRDS(manifest_path)
    if (identical(previous_manifest, current_manifest)) {
      require_true(
        !file.exists(patch_path),
        paste(
          "A patch manifest is present although the base manifest already matches",
          "the current implementation. Refusing an orphaned or unrelated patch."
        )
      )
      require_true(
        identical(md5(manifest_path), base_hash),
        "The base manifest changed while it was being validated."
      )
      return(no_patch(base_hash))
    }
    require_true(
      identical(current_manifest$Version, "10_Weekly365_v2"),
      "This compatibility migration applies only to the known Weekly365 v2 implementation."
    )

    expected_legacy <- current_manifest
    expected_legacy$WrapperFunctions[[helper_name]] <- sub(
      current_statement,
      legacy_statement,
      current_helper,
      fixed = TRUE
    )
    require_true(
      identical(previous_manifest, expected_legacy),
      paste(
        "The existing manifest differs beyond the exact known original-prefix fix.",
        "Sources, settings, versions, other helpers and all other manifest fields",
        "must remain identical. Existing files have been preserved."
      )
    )
    patch_manifest <- list(
      PatchID = patch_id,
      BaseManifestMD5 = base_hash,
      CurrentManifest = current_manifest,
      CompatibilityMethod = paste(
        "Exact full-manifest equality after reverting the single",
        "discover_gas_limit prefix statement from first_exceedance - 2L",
        "to first_exceedance - 1L; no other differences accepted."
      )
    )
    if (file.exists(patch_path)) {
      patch_hash <- md5(patch_path)
      saved_patch <- readRDS(patch_path)
      require_true(
        identical(saved_patch, patch_manifest),
        "The existing patch manifest does not match the exact authorized compatibility migration."
      )
      require_true(
        identical(md5(patch_path), patch_hash),
        "The patch manifest changed while it was being validated."
      )
    } else {
      save_new_rds(patch_manifest, patch_path)
      patch_hash <- md5(patch_path)
    }
    require_true(
      identical(md5(manifest_path), base_hash),
      "The original base manifest changed during patch registration."
    )
    list(
      ManifestMD5 = base_hash,
      Patch = list(
        Applied = TRUE,
        ID = patch_id,
        ManifestPath = patch_path,
        ManifestMD5 = patch_hash,
        BaseManifestMD5 = base_hash
      )
    )
  }

################################################################################
# 9.2 Signatures for Saved Forecasts
################################################################################

  prefix_candidate_signature <- function(base_signature, patch_info) {
    require_true <- function(condition, message) {
      if (!isTRUE(condition)) {
        stop("Candidate patch signature: ", message, call. = FALSE)
      }
      invisible(TRUE)
    }

    scalar_text <- function(x) {
      is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    }

    valid_hash <- function(x) {
      scalar_text(x) && grepl("^[a-fA-F0-9]{32}$", x)
    }
    required_base <- c(
      "Manifest",
      "ForecastID",
      "MarginalForecastingMD5",
      "TemplateManifestMD5",
      "DriverVersion"
    )
    require_true(
      is.list(base_signature) &&
        identical(names(base_signature), required_base) &&
        all(vapply(base_signature, scalar_text, logical(1))) &&
        all(vapply(
          base_signature[c("Manifest", "MarginalForecastingMD5", "TemplateManifestMD5")],
          valid_hash,
          logical(1)
        )),
      "The original expected signature is malformed."
    )
    require_true(
      is.list(patch_info) &&
        all(c("Applied", "ID", "ManifestPath", "ManifestMD5", "BaseManifestMD5") %in%
          names(patch_info)) &&
        !anyDuplicated(names(patch_info)) &&
        is.logical(patch_info$Applied) &&
        length(patch_info$Applied) == 1L && !is.na(patch_info$Applied) &&
        identical(patch_info$BaseManifestMD5, base_signature$Manifest),
      "The patch information is malformed or belongs to a different base manifest."
    )
    if (!patch_info$Applied) {
      require_true(
        identical(patch_info$ID, NA_character_) &&
          identical(patch_info$ManifestPath, NA_character_) &&
          identical(patch_info$ManifestMD5, NA_character_),
        "An inactive patch contains unexpected patch identity fields."
      )
      return(base_signature)
    }
    require_true(
      identical(patch_info$ID, "10_Weekly365_GASPrefixTerminalPatch_v1") &&
        scalar_text(patch_info$ManifestPath) &&
        valid_hash(patch_info$ManifestMD5),
      "The active patch identity is invalid."
    )
    c(base_signature, list(PrefixTerminalPatchMD5 = patch_info$ManifestMD5))
  }

  candidate_signature_matches <- function(actual, base_signature, patch_info) {
    current_signature <- tryCatch(
      prefix_candidate_signature(base_signature, patch_info),
      error = function(e) NULL
    )
    if (is.null(current_signature)) return(FALSE)
    identical(actual, base_signature) ||
      (isTRUE(patch_info$Applied) && identical(actual, current_signature))
  }

################################################################################
# 9.3 Gaussian State Limits and GAS Continuity
################################################################################

  recovery_settings <- list(
    Version = "GaussianContinuation_Weekly365_v2",
    OriginalStateLimit = original_state_limit,
    DiagnosticStateLimits = c(100, 250, 500, 1000, 10000),
    MaximumPermittedDiagnosticLimit = 10000,
    PrefixTolerance = 1e-7,
    IndependentLimitTolerance = 1e-7,
    CoefficientsReestimated = FALSE,
    StateTruncation = FALSE,
    ScoreTruncation = FALSE,
    CopulaReplacement = FALSE,
    AllowedFamilyCode = 1L,
    PolicyInheritedFromPriorRun = TRUE,
    ExtensionChosenByFinitePathChecksOnly = TRUE
  )

  # Filter the full sequence in one pass to check continuity across refits.
  validate_gas_continuity <- function(result, row, limit) {
    if (row$Type != "GAS") return(invisible(TRUE))
    model <- original_models[[row$ModelID]]
    U <- out_sample_pits[[row$Framework]][[row$Scheme]]$Pair[[row$PairID]]
    reference <- if (limit > original_state_limit) {
      gas_recovery_filter_explicit(U, model, model$InitialState, limit)
    } else {
      original_filter_gas(U, model, model$InitialState)
    }
    stopifnot(isTRUE(reference$Valid))
    assert_close(
      result$Forecasts$State,
      reference$State,
      paste("Continuous GAS state across weekly boundaries", row$ForecastID)
    )
    assert_close(
      result$Forecasts$Par,
      reference$Parameter,
      paste("Pre-update GAS parameter path", row$ForecastID)
    )
    assert_close(
      result$Forecasts$CopulaLogDensity,
      reference$LogDensity,
      paste("GAS densities on weekly PITs", row$ForecastID)
    )
    if ("Score" %in% names(result$Forecasts)) {
      assert_close(
        result$Forecasts$Score,
        reference$Score,
        paste("Unchanged GAS scores", row$ForecastID)
      )
    }
    invisible(TRUE)
  }

################################################################################
# 9.4 Forecasting Functions and Weekly Settings
################################################################################

  helper_names <- c(
    "validate_weekly_checkpoint",
    "make_weekly_input_store",
    "attach_weekly_provenance",
    "scheme_timing_audit",
    "validate_candidate_result",
    "discover_gas_limit",
    "run_with_gas_limit",
    "gas_recovery_empty_tables",
    "gas_recovery_filter_explicit",
    "gas_recovery_validate_path",
    "reference_elliptical_logdensity",
    "validate_gas_continuity"
  )

  # Record the function definitions used to validate saved forecasts.
  helper_names <- unique(
    c(
      helper_names,
      ls(pattern = "^\\.wk_", all.names = TRUE),
      ls(pattern = "^gas_recovery_", all.names = TRUE)
    )
  )
  helper_definitions <- setNames(
    lapply(
      helper_names,
      function(nm) {
        paste(deparse(get(nm, mode = "function")), collapse = "\n")
      }
    ),
    helper_names
  )

  manifest <- list(
    Version = driver_version,
    SourceMD5 = source_hashes,
    TemplateManifestMD5 = template_hash,
    WeeklyCompletionMD5 = completion09_hash,
    Settings = settings,
    GASSettings = gas_settings,
    GASSupport = gas_support,
    CPPSource = cpp_source,
    RouteMap = route_map,
    ModelGrid = model_grid,
    EstimationDates = estimation_dates,
    ForecastDates = forecast_dates,
    Zones = zones,
    Functions = template_manifest$Functions,
    WrapperFunctions = helper_definitions,
    RecoverySettings = recovery_settings,
    WeeklySchedule = weekly_schedule,
    MarginalSettings = marginal_settings,
    MarginalCheckpointPath = source_paths[["MarginalForecasting"]],
    PrimarySpecification = c(Framework = "BIC", Scheme = "Fixed", Route = "FinalBIC"),
    RVersion = R.version.string,
    PackageVersions = current_versions
  )

  manifest_state <- resolve_weekly_manifest(
    manifest,
    manifest_path,
    cache_dir,
    prefix_patch_path
  )
  manifest_hash <- manifest_state$ManifestMD5
  prefix_terminal_patch <- manifest_state$Patch

  if (isTRUE(prefix_terminal_patch$Applied)) {
    cat(
      "\nValidated the prefix terminal-state fix against the existing manifest.",
      "\nExisting candidate checkpoints will be resumed and revalidated.\n"
    )
  }

  write_table(
    data.frame(
      PatchAppliedToExistingRun = prefix_terminal_patch$Applied,
      PatchID = prefix_terminal_patch$ID,
      BaseManifestMD5 = manifest_hash,
      PatchManifestMD5 = prefix_terminal_patch$ManifestMD5,
      OriginalManifestPreserved = TRUE,
      ExistingCandidateFilesRewritten = FALSE,
      stringsAsFactors = FALSE
    ),
    "66_PrefixTerminalResumeProvenance"
  )

################################################################################
# 9.5 Forecast Identifiers and Input Checks
################################################################################

  expected_signature <- function(id, include_prefix_patch = TRUE) {
    signature <- list(
      Manifest = manifest_hash,
      ForecastID = as.character(id),
      MarginalForecastingMD5 = source_hashes[["MarginalForecasting"]],
      TemplateManifestMD5 = template_hash,
      DriverVersion = driver_version
    )
    if (isTRUE(include_prefix_patch)) {
      signature <- prefix_candidate_signature(signature, prefix_terminal_patch)
    }
    signature
  }

  write_table(route_map, "04_DependenceForecastRouteMap")
  write_table(model_grid, "05_UniqueDependenceForecastGrid")
  cat(
    "\nWeekly manifest:",
    manifest_hash,
    "\nUnique forecasting models:",
    nrow(model_grid),
    "\nSelection routes:",
    nrow(route_map),
    "\nPrimary: BIC / Fixed / FinalBIC",
    "\nAdaptive: 365-day window, refitted every seven days.\n"
  )

  # The input checks write diagnostic tables and the manifest. Stop here
  # when no new out-of-sample forecasts are requested.
  if (isTRUE(preflight_only)) {
    cat("\nPreflight completed; no out-of-sample dependence candidates generated.\n")
    return(
      invisible(
        list(
          ManifestMD5 = manifest_hash,
          PITAudit = pit_audit,
          ReconstructionAudit = reconstruction_audit
        )
      )
    )
  }


################################################################################
# 10. DAILY DEPENDENCE FORECASTS
################################################################################

################################################################################
# 10.1 Existing Forecast Files
################################################################################

  candidate_paths <- setNames(
    file.path(cache_dir, paste0(model_grid$ForecastID, ".rds")),
    model_grid$ForecastID
  )

  existing_candidate_paths <- candidate_paths[file.exists(candidate_paths)]
  existing_candidate_hashes <- if (length(existing_candidate_paths)) {
    setNames(md5(existing_candidate_paths), names(existing_candidate_paths))
  } else {
    setNames(character(), character())
  }

  existing_ids <- character()
  candidate_failures <- list()
  empty_recovery <- gas_recovery_empty_tables()

################################################################################
# 10.2 Forecast Calculation and Recovery
################################################################################

  for (i in seq_len(nrow(model_grid))) {
    row <- model_grid[i, , drop = FALSE]
    id <- as.character(row$ForecastID)
    path <- candidate_paths[[id]]
    signature <- expected_signature(id)
    task_start <- Sys.time()
    candidate <- tryCatch(
      {
        if (file.exists(path)) {
          obj <- readRDS(path)
          if (!candidate_signature_matches(
              obj$Signature,
              expected_signature(id, include_prefix_patch = FALSE),
              prefix_terminal_patch
            )) {
            stop("Candidate signature is incompatible with the weekly run: ", id)
          }
          validate_candidate_result(obj$Result, row, manifest_hash, forecast_dates)
          obj$Result <- attach_weekly_provenance(
            obj$Result,
            row,
            marginal_input_store,
            zones,
            forecast_dates
          )
          if (!is.list(obj$Recovery) ||
            !all(
              c("Limit", "Audit", "PrefixAudit", "Sensitivity", "Paths") %in%
              names(obj$Recovery)
            )) stop("Missing continuation audit: ", id)
          validate_gas_continuity(obj$Result, row, obj$Recovery$Limit)
          existing_ids <- c(existing_ids, id)
          obj
        } else {
          # Give each forecast its own seed so an interrupted run can resume.
          set.seed(2027L + i, kind = "L'Ecuyer-CMRG")
          input <- core_env$get_model_inputs(row)
          expected_U <- if (row$Dimension == 2L) {
            out_sample_pits[[row$Framework]][[row$Scheme]]$Pair[[row$PairID]]
          } else {
            out_sample_pits[[row$Framework]][[row$Scheme]]$Six[[
              sprintf("PH%02d", row$PH)
            ]]
          }
          stopifnot(
            is.matrix(input$U),
            identical(dim(input$U), dim(expected_U))

          )
          assert_close(
            input$U,
            expected_U,
            paste("Engine uses weekly predictive PITs", id),
            atol = 1e-12,
            rtol = 0
          )
          recovery <- c(list(Limit = original_state_limit), empty_recovery)
          if (row$Type == "GAS") {
            recovery <- discover_gas_limit(
              row,
              input$U,
              original_models[[row$ModelID]]
            )

          }
          result <- if (row$Type == "GAS" && recovery$Limit > original_state_limit) {
            run_with_gas_limit(row, recovery$Limit)
          } else {
            core_env$run_model(row)
          }
          validate_candidate_result(result, row, manifest_hash, forecast_dates)
          result <- attach_weekly_provenance(
            result,
            row,
            marginal_input_store,
            zones,
            forecast_dates
          )
          validate_gas_continuity(result, row, recovery$Limit)
          if (nrow(recovery$Paths)) {
            assert_close(
              result$Forecasts$State,
              recovery$Paths$State,
              paste("Continued GAS path", id)
            )
            assert_close(
              result$Forecasts$Par,
              recovery$Paths$Correlation,
              paste("Continued GAS parameters", id)
            )
            assert_close(
              result$Forecasts$CopulaLogDensity,
              recovery$Paths$LogDensity,
              paste("Continued GAS density", id)
            )
          }

          obj <- list(Signature = signature, Result = result, Recovery = recovery)
          save_new_rds(obj, path)
          obj
        }
      },
      error = function(e) {
        candidate_failures[[id]] <<- data.frame(
          ForecastID = id,
          Framework = row$Framework,
          Scheme = row$Scheme,
          Type = row$Type,
          Error = conditionMessage(e),
          stringsAsFactors = FALSE
        )
        NULL
      }
    )
    if (is.null(candidate)) {
      cat(
        sprintf(
          "[%d/%d] FAILED %s: %s\n",
          i,
          nrow(model_grid),
          id,
          candidate_failures[[id]]$Error
        )
      )
      write_table(combine_rows(candidate_failures), "09_FailedForecastingCandidates")

      # Keep completed forecasts and stop at the first unresolved error.
      stop(
        "Script 10 stopped at ",
        id,
        ". Completed weekly candidates are saved. ",
        "Inspect 09_FailedForecastingCandidates.csv; rerun resumes them."
      )
    }

    cat(
      sprintf(
        "[%d/%d] %s | %s | continued=%s | %.2f sec\n",
        i,
        nrow(model_grid),
        id,
        if (id %in% existing_ids) "RESUMED" else "CALCULATED",
        nrow(candidate$Recovery$Audit) > 0L,
        as.numeric(difftime(Sys.time(), task_start, units = "secs"))
      )
    )
    flush.console()
    rm(candidate)
    if (i %% 50L == 0L) invisible(gc())
  }

################################################################################
# 10.3 Checksums of Previously Saved Forecasts
################################################################################

  stopifnot(
    identical(core_env$filter_gas, original_filter_gas),
    all(file.exists(candidate_paths))
  )

  resumed_candidate_integrity <- data.frame(
    ForecastID = names(existing_candidate_hashes),
    MD5Before = unname(existing_candidate_hashes),
    MD5After = if (length(existing_candidate_paths)) {
      md5(existing_candidate_paths)
    } else {
      character()
    },
    stringsAsFactors = FALSE
  )

  resumed_candidate_integrity$Unchanged <-
    resumed_candidate_integrity$MD5Before == resumed_candidate_integrity$MD5After
  stopifnot(all(resumed_candidate_integrity$Unchanged))
  write_table(resumed_candidate_integrity, "65_ResumedCandidateIntegrity")


################################################################################
# 11. COMBINED FORECASTS AND DIAGNOSTICS
################################################################################

################################################################################
# 11.1 Forecasts and Numerical Checks by Model
################################################################################

  collection_log <- file.path(tab, "67_CollectionLog.txt")
  cat("Script 10 | COLLECTION V4 | reading checkpoints\n", file = collection_log)
  cat("\n[10.11] Reading validated candidates. Log: ", collection_log, "\n")

  result_fields <- c(
    "Summary",
    "Forecasts",
    "PairForecasts",
    "TailSummary",
    "TemporalAudit",
    "ExcursionAudit",
    "NumericalAudit",
    "TailRecords"
  )

  collected <- setNames(lapply(result_fields, function(x) list()), result_fields)
  recovery_collected <- setNames(
    lapply(names(empty_recovery), function(x) list()),
    names(empty_recovery)
  )
  selected_limits <- numeric()
  target_ids <- character()

  for (i in seq_len(nrow(model_grid))) {
    row <- model_grid[i, , drop = FALSE]
    id <- as.character(row$ForecastID)
    obj <- readRDS(candidate_paths[[id]])
    stopifnot(
      candidate_signature_matches(
        obj$Signature,
        expected_signature(id, include_prefix_patch = FALSE),
        prefix_terminal_patch
      )
    )
    validate_candidate_result(obj$Result, row, manifest_hash, forecast_dates)
    for (field in setdiff(result_fields, "TailRecords")) {
      collected[[field]][[id]] <- obj$Result[[field]]
    }
    if (isTRUE(row$PrimarySelected)) {
      collected$TailRecords[[id]] <- obj$Result$TailRecords
    }
    if (nrow(obj$Recovery$Audit)) {
      target_ids <- c(target_ids, id)
      selected_limits[id] <- obj$Recovery$Limit
      for (field in names(empty_recovery)) {
        recovery_collected[[field]][[id]] <- obj$Recovery[[field]]
      }
    }
    if (i %% 500L == 0L || i == nrow(model_grid)) {
      cat("[10.11] Read", i, "of", nrow(model_grid), "checkpoints\n")
    }
    rm(obj)
  }

################################################################################
# 11.2 Common Columns for Bivariate and Six-Market Results
################################################################################

  # Match columns by name when combining results. The saved files retain
  # all fields specific to each model.
  bind_report_columns <- function(frames, field, required = character(),
                                  prototype = NULL, log_path = NULL) {
    log_step <- function(...) {
      line <- paste0("[10.11] ", field, " | ", paste0(..., collapse = ""))
      if (!is.null(log_path)) {
        cat(line, "\n")
        flush.console()
        cat(line, "\n", file = log_path, append = TRUE)
      }
    }
    log_step("START")
    tryCatch({
      invalid <- vapply(
        frames,
        function(x) !is.null(x) && !is.data.frame(x) && length(x) > 0L,
        logical(1)
      )
      if (any(invalid)) stop("Expected a data frame at input ", which(invalid)[1L])
      frames <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, frames)
      if (!length(frames)) {
        log_step("EMPTY")
        return(if (is.null(prototype)) data.frame() else prototype)
      }
      labels <- names(frames)
      if (is.null(labels)) labels <- as.character(seq_along(frames))
      frames <- unname(frames)
      sizes <- vapply(frames, nrow, integer(1))
      schemas <- lapply(frames, names)
      for (i in seq_along(frames)) {
        nms <- schemas[[i]]
        if (!length(nms) || anyNA(nms) || anyDuplicated(nms) || any(!nzchar(nms))) {
          stop("Invalid column names in ", labels[i])
        }
        missing <- setdiff(required, nms)
        if (length(missing)) {
          stop(labels[i], " missing required fields: ", paste(missing, collapse = ", "))
        }
      }
      columns <- unique(unlist(schemas, use.names = FALSE))
      if (!is.null(log_path)) {
        keys <- vapply(schemas, paste, character(1), collapse = "\034")
        for (i in which(!duplicated(keys))) {
          absent <- setdiff(columns, schemas[[i]])
          log_step(
            "example ", labels[i], " | tables=", sum(keys == keys[i]),
            " | columns=", length(schemas[[i]]),
            " | absent=", if (length(absent)) paste(absent, collapse = ", ") else "none"
          )
        }
      }
      merged <- setNames(vector("list", length(columns)), columns)
      for (nm in columns) {
        parts <- lapply(frames, function(x) x[[nm, exact = TRUE]])
        present <- !vapply(parts, is.null, logical(1))
        observed <- which(present)

        # Preserve date columns when another model has only missing values.
        blanks <- vapply(parts, function(x) is.logical(x) && all(is.na(x)), logical(1))
        concrete <- which(present & !blanks)
        ref <- parts[[if (length(concrete)) concrete[1L] else observed[1L]]]
        for (i in which(!present | blanks)) {
          parts[[i]] <- rep(ref[NA_integer_], sizes[i])
        }
        if (any(vapply(
          parts,
          function(x) !is.null(dim(x)) ||
            !is.atomic(x) || inherits(x, "Date") != inherits(ref, "Date"),
          logical(1)
        ))) {
          stop("Incompatible values in column ", nm)
        }
        value <- tryCatch(
          do.call(c, parts),
          error = function(e) stop("Column ", nm, ": ", conditionMessage(e))
        )
        if (length(value) != sum(sizes) ||
            (inherits(ref, "Date") && !inherits(value, "Date"))) {
          stop("Row count or date class changed for ", nm)
        }
        merged[[nm]] <- unname(value)
      }
      result <- structure(
        merged,
        class = "data.frame",
        row.names = .set_row_names(sum(sizes))
      )
      log_step("OK | rows=", nrow(result), " | columns=", ncol(result))
      result
    }, error = function(e) {
      log_step("FAILED | ", conditionMessage(e))
      stop("Table ", field, " failed: ", conditionMessage(e), call. = FALSE)
    })
  }

  collect_forecast_table <- function(frames, field, grid, log_path = NULL) {
    cat("[10.11] Checking", field, "\n")
    ids <- names(frames)
    index <- match(ids, as.character(grid$ForecastID))
    if (length(ids) != length(frames) || anyNA(index) ||
        anyDuplicated(ids) || length(ids) != nrow(grid)) {
      stop(field, " does not contain one table for every candidate.")
    }
    dimensions <- grid$Dimension[index]
    group <- paste(dimensions, grid$Type[index], sep = "/")
    common <- c(
      "ForecastID",
      "Date",
      "BacktestEligible",
      "CopulaLogDensity",
      "JointLogDensity",
      "AnyMarginalFallback",
      "MarginalFallbackCount",
      "MaximumMarginalParameterAgeDays",
      "MarginalRefitWeek"
    )
    pair_fields <- c(
      "MarketA", "MarketB",
      "MarginalFallbackA", "MarginalFallbackB", "BothMarginalsFallback",
      "MarginalParameterAgeDaysA", "MarginalParameterAgeDaysB",
      "MarginalEstimationStartA", "MarginalEstimationStartB",
      "MarginalEstimationEndA", "MarginalEstimationEndB",
      "MarginalWeeklyRefitSuccessfulA", "MarginalWeeklyRefitSuccessfulB"
    )
    schemas <- list()
    representatives <- integer()
    for (i in seq_along(frames)) {
      x <- frames[[i]]
      columns <- names(x)
      if (!is.data.frame(x) || !nrow(x) || anyDuplicated(columns) ||
          anyNA(columns) || any(!nzchar(columns))) {
        stop(field, " has an invalid table or column names for ", ids[i])
      }
      required <- if (field == "Summary") c("ForecastID", "Valid") else common
      if (field == "PairForecasts" || (field == "Forecasts" && dimensions[i] == 2L)) {
        required <- c(required, pair_fields)
      }
      missing <- setdiff(required, columns)
      if (length(missing)) {
        stop(field, " missing required fields for ", ids[i], ": ",
             paste(missing, collapse = ", "))
      }
      key <- group[i]
      if (is.null(schemas[[key]])) {
        schemas[[key]] <- columns
        representatives[key] <- i
      } else if (!setequal(columns, schemas[[key]])) {
        stop(
          field, " has inconsistent columns within ", key, " for ", ids[i],
          ". Missing: ", paste(setdiff(schemas[[key]], columns), collapse = ", "),
          ". Extra: ", paste(setdiff(columns, schemas[[key]]), collapse = ", ")
        )
      }
    }
    all_columns <- unique(unlist(schemas, use.names = FALSE))
    joined <- bind_report_columns(frames, field, log_path = log_path)
    stopifnot(
      nrow(joined) == sum(vapply(frames, nrow, integer(1))),
      setequal(names(joined), all_columns),
      identical(
        unname(as.character(joined$ForecastID)),
        unname(rep(ids, times = vapply(frames, nrow, integer(1))))
      )
    )
    joined
  }

################################################################################
# 11.3 Forecast Records and GAS Diagnostics
################################################################################

  forecast_results <- collect_forecast_table(
    collected$Summary, "Summary", model_grid, collection_log
  )
  collected$Summary <- NULL

  forecast_records <- collect_forecast_table(
    collected$Forecasts, "Forecasts", model_grid, collection_log
  )
  collected$Forecasts <- NULL

  pair_forecasts <- collect_forecast_table(
    collected$PairForecasts, "PairForecasts", model_grid, collection_log
  )
  collected$PairForecasts <- NULL

  tail_summary <- bind_report_columns(
    collected$TailSummary,
    "TailSummary",
    required = c(
      "ForecastID", "Threshold", "Tail", "Observations",
      "ObservedEvents", "ExpectedEvents", "MeanForecastProbability"
    ),
    log_path = collection_log
  )
  collected$TailSummary <- NULL

  temporal_audit <- bind_report_columns(
    collected$TemporalAudit,
    "TemporalAudit",
    required = c("ForecastID", "Valid"),
    log_path = collection_log
  )
  collected$TemporalAudit <- NULL

  gas_excursions <- bind_report_columns(
    collected$ExcursionAudit,
    "ExcursionAudit",
    required = c("ForecastID", "MaximumAbsoluteState"),
    log_path = collection_log
  )
  collected$ExcursionAudit <- NULL

  numerical_audit <- bind_report_columns(
    collected$NumericalAudit,
    "NumericalAudit",
    required = c("ForecastID", "Valid"),
    log_path = collection_log
  )
  collected$NumericalAudit <- NULL

  primary_tail_records <- bind_report_columns(
    collected$TailRecords,
    "TailRecords",
    required = c(),
    log_path = collection_log
  )
  collected$TailRecords <- NULL

  recovery_audit <- bind_report_columns(
    recovery_collected$Audit,
    "Recovery.Audit",
    required = names(empty_recovery$Audit),
    prototype = empty_recovery$Audit,
    log_path = collection_log
  )

  prefix_audit <- bind_report_columns(
    recovery_collected$PrefixAudit,
    "Recovery.PrefixAudit",
    required = names(empty_recovery$PrefixAudit),
    prototype = empty_recovery$PrefixAudit,
    log_path = collection_log
  )

  limit_sensitivity <- bind_report_columns(
    recovery_collected$Sensitivity,
    "Recovery.Sensitivity",
    required = names(empty_recovery$Sensitivity),
    prototype = empty_recovery$Sensitivity,
    log_path = collection_log
  )

  recovered_state_paths <- bind_report_columns(
    recovery_collected$Paths,
    "Recovery.Paths",
    required = names(empty_recovery$Paths),
    prototype = empty_recovery$Paths,
    log_path = collection_log
  )

  cat("\n[10.11] All candidate and recovery tables assembled.\n")

  # Use the same column names when combining comparison tables.
  combine_rows <- function(x) {
    bind_report_columns(x, "Comparison")
  }

  bind_comparison <- function(...) {
    bind_report_columns(list(...), "Sensitivity summary")
  }

  rm(collected, recovery_collected)
  invisible(gc())

################################################################################
# 11.4 Saved Files and Numerical Checks
################################################################################

  candidate_checksums <- data.frame(
    ForecastID = model_grid$ForecastID,
    Checkpoint = unname(candidate_paths[model_grid$ForecastID]),
    MD5 = md5(candidate_paths[model_grid$ForecastID]),
    NumericallyRecovered = model_grid$ForecastID %in% target_ids
  )

  write_table(candidate_checksums, "38_DependenceForecastCandidateChecksums")
  write_table(recovery_audit, "40_GaussianGASContinuationAudit")
  write_table(limit_sensitivity, "41_GASStateLimitSensitivity")
  write_table(prefix_audit, "42_OriginalGASPrefixValidation")
  write_table(recovered_state_paths, "43_ContinuedGaussianGASStatePaths")


################################################################################
# 12. JOINT TAIL PROBABILITIES
################################################################################

################################################################################
# 12.1 Probability Bounds
################################################################################

  # Check the Frechet bounds for each joint tail event.
  required_tail_fields <- c(
    "ForecastID",
    "Threshold",
    "Tail",
    "Observations",
    "ObservedEvents",
    "ExpectedEvents",
    "MeanForecastProbability"
  )
  stopifnot(
    all(required_tail_fields %in% names(tail_summary)),
    all(tail_summary$Tail %in% c("LL", "UU", "LU", "UL")),
    all(tail_summary$Threshold > 0 & tail_summary$Threshold < 0.5),
    all(tail_summary$Observations > 0),
    all(is.finite(tail_summary$MeanForecastProbability)),
    all(tail_summary$MeanForecastProbability >= -1e-10),
    all(tail_summary$MeanForecastProbability <= tail_summary$Threshold + 1e-8),
    all(tail_summary$ObservedEvents >= 0),
    all(tail_summary$ObservedEvents <= tail_summary$Observations)
  )

  assert_close(
    tail_summary$ExpectedEvents,
    tail_summary$MeanForecastProbability * tail_summary$Observations,
    "Expected tail-event counts"
  )

################################################################################
# 12.2 Independence Benchmark
################################################################################

  # Independent uniform PITs enter each corner with probability q squared.
  independence_ids <- model_grid$ForecastID[model_grid$FamilyCode == 0L]
  ind <- tail_summary$ForecastID %in% independence_ids
  stopifnot(any(ind))

  assert_close(
    tail_summary$MeanForecastProbability[ind],
    tail_summary$Threshold[ind]^2,
    "Independence corner probabilities",
    atol = 1e-8,
    rtol = 1e-7
  )

  tail_unit_audit <- data.frame(
    Check = c(
      "Finite corner probabilities and Frechet bounds",
      "Expected tail counts equal observations times mean probability",
      "Independence corner probabilities equal threshold squared"
    ),
    Records = c(nrow(tail_summary), nrow(tail_summary), sum(ind)),
    Valid = TRUE
  )
  write_table(tail_unit_audit, "07_TailProbabilityValidation")


################################################################################
# 13. GAUSSIAN GAS PATHS AND FORECAST COUNTS
################################################################################

################################################################################
# 13.1 Paths Using a Higher State Limit
################################################################################

  forecast_results$RecoveredFromCheckpoint <-
    forecast_results$ForecastID %in% existing_ids
  forecast_results$NumericallyRecovered <- forecast_results$ForecastID %in% target_ids
  numerical_audit$NumericallyRecovered <- numerical_audit$ForecastID %in% target_ids
  gas_excursions$NumericallyRecovered <- gas_excursions$ForecastID %in% target_ids
  gas_excursions$NumericalStateLimit <- original_state_limit

  index <- match(gas_excursions$ForecastID, names(selected_limits))
  affected <- !is.na(index)
  gas_excursions$NumericalStateLimit[affected] <-
    unname(selected_limits[index[affected]])
  gas_excursions$OriginalLimitExceeded <-
    gas_excursions$MaximumAbsoluteState > original_state_limit

################################################################################
# 13.2 Completeness of the Forecast Panel
################################################################################

  n_bivariate_unique <- sum(model_grid$Dimension == 2L)
  n_multivariate_unique <- sum(model_grid$Dimension == 6L)

  stopifnot(
    nrow(forecast_results) == nrow(model_grid),
    all(forecast_results$Valid),
    sum(forecast_results$NumericallyRecovered) == length(target_ids),
    nrow(forecast_records) == nrow(model_grid) * n_test,
    nrow(pair_forecasts) ==
    (n_bivariate_unique + 15L * n_multivariate_unique) * n_test,
    nrow(tail_summary) ==
    (
      n_bivariate_unique + 15L * n_multivariate_unique
    ) *
    length(settings$TailThresholds) * 4L,
    nrow(numerical_audit) == nrow(model_grid),
    all(numerical_audit$Valid),
    all(temporal_audit$Valid),
    !anyDuplicated(forecast_records[c("ForecastID", "Date")]),
    !anyDuplicated(pair_forecasts[c("ForecastID", "MarketA", "MarketB", "Date")])
  )

################################################################################
# 13.3 Forecast and Diagnostic Tables
################################################################################

  write_table(forecast_results, "11_UniqueDependenceForecastResults")
  write_table(numerical_audit, "12_OutOfSampleNumericalValidation")
  write_table(temporal_audit, "13_TemporalGASValidation")
  write_table(gas_excursions, "14_GASStateExcursionDiagnostics")
  write_table(tail_summary, "15_AllFiniteTailForecastSummaries")
  cat("\nComplete forecasting result collection: PASSED\n")


################################################################################
# 14. FORECASTS BY MODEL IDENTIFIER
################################################################################

################################################################################
# 14.1 Forecast, Pair and Tail Event Indices
################################################################################

  forecast_index <- split(
    seq_len(nrow(forecast_records)),
    forecast_records$ForecastID
  )
  pair_index <- split(seq_len(nrow(pair_forecasts)), pair_forecasts$ForecastID)
  tail_index <- split(seq_len(nrow(tail_summary)), tail_summary$ForecastID)

################################################################################
# 14.2 Retrieval by Forecast Identifier
################################################################################

  get_forecasts <- function(id) {
    index <- forecast_index[[id]]
    stopifnot(!is.null(index))
    a <- forecast_records[index, , drop = FALSE]
    a[order(a$Date), , drop = FALSE]
  }

  get_pair_forecasts <- function(id) {
    index <- pair_index[[id]]
    stopifnot(!is.null(index))
    pair_forecasts[index, , drop = FALSE]
  }

  get_tail_summary <- function(id) {
    index <- tail_index[[id]]
    stopifnot(!is.null(index))
    tail_summary[index, , drop = FALSE]
  }


################################################################################
# 15. TIMING OF FIXED AND WEEKLY FORECASTS
################################################################################

################################################################################
# 15.1 Parameter Checks and January Differences
################################################################################

  scheme_checks <- scheme_timing_audit(
    model_grid,
    original_models,
    forecast_records,
    pair_forecasts,
    forecast_dates
  )

  scheme_audit <- scheme_checks$Audit
  january_differences <- scheme_checks$JanuaryDifferences
  stopifnot(
    nrow(scheme_audit) == nrow(original_grid),
    all(scheme_audit$Valid),
    !any(january_differences$EqualityRequired)
  )

  write_table(scheme_audit, "16_MarginalSchemeTimingAudit")
  write_table(january_differences, "16_DescriptiveJanuaryDifferences")
  cat(
    "\nFixed/weekly marginal scheme timing: PASSED; January equality is not assumed.\n"
  )


################################################################################
# 16. DEPENDENCE MODEL SELECTION
################################################################################

################################################################################
# 16.1 Forecasts under Each Selection Rule
################################################################################

  # A single forecast can enter several comparisons. Match each selection
  # rule to its forecast by ID.
  summary_fields <- setdiff(names(forecast_results), names(route_map))

  route_results <- merge(
    route_map,
    forecast_results[c("ForecastID", summary_fields)],
    by = "ForecastID",
    all.x = TRUE,
    sort = FALSE
  )

  stopifnot(
    nrow(route_results) == 4800L,
    all(route_results$Valid),
    !anyDuplicated(route_results$RouteID),
    sum(route_results$Observations) == 1488000L
  )

################################################################################
# 16.2 Reference Forecasts with Fixed BIC Margins
################################################################################

  # The reference set contains 120 bivariate and 24 six-market forecasts
  # per date, all with fixed BIC margins.
  primary_results <- subset(route_results, Primary)
  primary_ids <- primary_results$ForecastID
  primary_forecasts <- forecast_records[
    forecast_records$ForecastID %in% primary_ids, ,
    drop = FALSE
  ]
  primary_pair_forecasts <- pair_forecasts[
    pair_forecasts$ForecastID %in% primary_ids, ,
    drop = FALSE
  ]
  primary_tail_summary <- tail_summary[
    tail_summary$ForecastID %in% primary_ids, ,
    drop = FALSE
  ]

  stopifnot(
    nrow(primary_results) == 144L,
    sum(primary_results$Dimension == 2L) == 120L,
    sum(primary_results$Dimension == 6L) == 24L,
    sum(primary_results$Type == "GAS") == 39L,
    sum(primary_results$NumericallyRecovered) == sum(primary_ids %in% target_ids),
    nrow(primary_forecasts) == 144L * n_test,
    nrow(primary_pair_forecasts) == (120L + 24L * 15L) * n_test,
    nrow(primary_tail_summary) ==
    (120L + 24L * 15L) * length(settings$TailThresholds) * 4L
  )

  write_table(route_results, "17_AllDependenceForecastRouteResults")
  write_table(primary_results, "18_PrimaryDependenceForecastResults")
  write_table(primary_tail_summary, "19_PrimaryFiniteTailForecastSummary")
  write_table(primary_forecasts, "20_PrimaryDependenceForecastPaths")


################################################################################
# 17. OUT-OF-SAMPLE DEPENDENCE SCORES
################################################################################

################################################################################
# 17.1 Scores by Model, Selection Rule and Marginal Schedule
################################################################################

  route_score_metrics <- c(
    "MeanNegativeCopulaLogScore",
    "MeanNegativeJointLogScore",
    "MeanTailMAE",
    "MeanTailBrier",
    "MeanTailLogLoss",
    "MeanTailBrierImprovement",
    "MeanTailLogLossImprovement",
    "MeanKendallTau",
    "MeanLambdaLL",
    "MeanLambdaUU",
    "MeanLambdaLU",
    "MeanLambdaUL"
  )

  route_summary <- aggregate(
    route_results[route_score_metrics],
    by = route_results[c("Framework", "Scheme", "Dimension", "Route")],
    FUN = mean
  )

  write_table(route_summary, "21_DependenceForecastRouteSummary")
  cat("\nPRIMARY DEPENDENCE FORECAST EVALUATION\n")
  print(
    subset(
      route_summary,
      Framework == "BIC" & Scheme == "Fixed" & Route == "FinalBIC"
    ),
    digits = 6,
    row.names = FALSE
  )


################################################################################
# 18. STATIC AND DYNAMIC BIVARIATE COPULAS
################################################################################

################################################################################
# 18.1 Joint BIC and Static BIC
################################################################################

  biv <- subset(route_results, Dimension == 2L)

  comparison_keys <- c("Framework", "Scheme", "PairID", "PH")
  comparison_metrics <- c(
    "MeanNegativeCopulaLogScore",
    "MeanNegativeJointLogScore",
    "MeanTailMAE",
    "MeanTailBrier",
    "MeanTailLogLoss"
  )
  comparison_fields <- c(
    "ModelID",
    "ForecastID",
    "Type",
    "Family",
    "NumericallyRecovered",
    comparison_metrics
  )

  static_dynamic_comparison <- merge(
    subset(biv, Route == "FinalBIC")[c(comparison_keys, comparison_fields)],
    subset(biv, Route == "StaticBIC")[c(comparison_keys, comparison_fields)],
    by = comparison_keys,
    suffixes = c("_Final", "_Static")
  )

  stopifnot(nrow(static_dynamic_comparison) == 480L)

  # A positive difference means that joint BIC has a lower loss.
  for (metric in comparison_metrics) {
    static_dynamic_comparison[[paste0(metric, "Improvement")]] <-
      static_dynamic_comparison[[paste0(metric, "_Static")]] -
      static_dynamic_comparison[[paste0(metric, "_Final")]]
  }

  same_model <- with(static_dynamic_comparison, ForecastID_Final == ForecastID_Static)

  for (metric in comparison_metrics) {
    stopifnot(
      all(
        abs(
          static_dynamic_comparison[[paste0(metric, "Improvement")]][same_model]
        ) <= 1e-12
      )
    )
  }

################################################################################
# 18.2 Pairs and Hours Where Joint BIC Selects GAS
################################################################################

  # Joint BIC selects GAS in 39 of the 120 pair and hour combinations.
  # The static BIC winner can belong to a different family.
  primary_gas_comparison <- subset(
    static_dynamic_comparison,
    Framework == "BIC" & Scheme == "Fixed" & Type_Final == "GAS"
  )
  stopifnot(nrow(primary_gas_comparison) == 39L)

  summarize_improvements <- function(a, metrics) {
    combine_rows(
      lapply(
        metrics,
        function(metric) {
          x <- a[[paste0(metric, "Improvement")]]
          data.frame(
            Metric = metric,
            ComparedModels = length(x),
            MeanImprovement = safe_mean(x),
            MedianImprovement = median(x),
            ImprovedModels = sum(x > 1e-10),
            DeterioratedModels = sum(x < -1e-10),
            TiedModels = sum(abs(x) <= 1e-10)
          )
        }
      )
    )
  }

  gas_improvement_summary <- summarize_improvements(
    primary_gas_comparison,
    comparison_metrics
  )

  write_table(static_dynamic_comparison, "22_StaticDynamicForecastComparison")
  write_table(primary_gas_comparison, "23_PrimaryGASForecastComparison")
  write_table(gas_improvement_summary, "24_PrimaryGASImprovementSummary")

  cat("\nPRIMARY GAS FORECAST IMPROVEMENTS\n")
  print(gas_improvement_summary, digits = 6, row.names = FALSE)

################################################################################
# 18.3 Sensitivity to the Gaussian State Limit
################################################################################

  # Repeat the comparison without the paths that required a higher limit.
  # The full sample remains the reference.
  gas_without_recovery <- subset(primary_gas_comparison, !NumericallyRecovered_Final)
  stopifnot(
    nrow(gas_without_recovery) ==
      sum(!primary_gas_comparison$NumericallyRecovered_Final)
  )

  gas_sensitivity_summary <- bind_comparison(
    cbind(Sample = "AllPrimaryGASModels", gas_improvement_summary),
    cbind(
      Sample = "ExcludingNumericallyRecoveredModels",
      summarize_improvements(gas_without_recovery, comparison_metrics)
    )
  )

  write_table(gas_sensitivity_summary, "44_PrimaryGASNumericalRecoverySensitivity")
  cat("\nGAS NUMERICAL RECOVERY SENSITIVITY\n")
  print(gas_sensitivity_summary, digits = 6, row.names = FALSE)


################################################################################
# 19. FIXED AND WEEKLY MARGINAL FORECASTS
################################################################################

################################################################################
# 19.1 Comparison within Each Dependence Model
################################################################################

  # Hold the copula model fixed and change the marginal estimates.
  # Compare the joint price densities when the margins differ.
  marginal_comparison <- merge(
    subset(
      forecast_results,
      Scheme == "Fixed"
    )[
      c(
        "ModelID",
        "Framework",
        "Dimension",
        "Type",
        "Family",
        "NumericallyRecovered",
        comparison_metrics
      )
    ],
    subset(
      forecast_results,
      Scheme == "Adaptive"
    )[
      c(
        "ModelID",
        "Framework",
        "Dimension",
        "Type",
        "Family",
        "NumericallyRecovered",
        comparison_metrics
      )
    ],
    by = c("ModelID", "Framework", "Dimension", "Type", "Family"),
    suffixes = c("_Fixed", "_Adaptive")
  )

  stopifnot(nrow(marginal_comparison) == nrow(original_grid))

  for (metric in comparison_metrics) {
    marginal_comparison[[paste0(metric, "Improvement")]] <-
      marginal_comparison[[paste0(metric, "_Fixed")]] -
      marginal_comparison[[paste0(metric, "_Adaptive")]]
  }

################################################################################
# 19.2 Average Changes in Forecast Loss
################################################################################

  adaptive_summary <- aggregate(
    marginal_comparison[paste0(comparison_metrics, "Improvement")],
    by = marginal_comparison[c("Framework", "Dimension", "Type")],
    FUN = mean
  )

  write_table(marginal_comparison, "25_FixedAdaptiveMarginalDependenceComparison")
  write_table(adaptive_summary, "26_AdaptiveMarginalDependenceSummary")
  cat("\nADAPTIVE MARGINAL DEPENDENCE IMPROVEMENTS\n")
  print(adaptive_summary, digits = 6, row.names = FALSE)


################################################################################
# 20. BIVARIATE AND SIX-MARKET COPULAS
################################################################################

################################################################################
# 20.1 Matching by Pair, Hour and Marginal Forecast
################################################################################

  mv_final_routes <- subset(route_results, Dimension == 6L & Route == "FinalBIC")
  biv_final_routes <- subset(route_results, Dimension == 2L & Route == "FinalBIC")

  stopifnot(nrow(mv_final_routes) == 96L, nrow(biv_final_routes) == 480L)

  matched_pair_comparisons <- list()
  matched_daily_comparisons <- list()

################################################################################
# 20.2 Scores for the Same Price Pair
################################################################################

  # Compare each bivariate copula with the corresponding two-market
  # margin of the six-market copula for the same date and hour.
  for (i in seq_len(nrow(biv_final_routes))) {
    row <- biv_final_routes[i, , drop = FALSE]
    mv_row <- mv_final_routes[
      mv_final_routes$Framework == row$Framework &
      mv_final_routes$Scheme == row$Scheme & mv_final_routes$PH == row$PH, ,
      drop = FALSE
    ]
    stopifnot(nrow(mv_row) == 1L)
    a <- get_pair_forecasts(row$ForecastID)
    stopifnot(nrow(a) == n_test)
    market_a <- a$MarketA[1L]
    market_b <- a$MarketB[1L]
    b <- get_pair_forecasts(mv_row$ForecastID)
    b <- b[b$MarketA == market_a & b$MarketB == market_b, , drop = FALSE]
    a <- a[order(a$Date), , drop = FALSE]
    b <- b[order(b$Date), , drop = FALSE]
    stopifnot(
      nrow(a) == n_test,
      nrow(b) == n_test,
      all(a$Date == b$Date),
      all(a$BacktestEligible == b$BacktestEligible),
      maximum_error(a$PIT_A, b$PIT_A) <= 1e-12,
      maximum_error(a$PIT_B, b$PIT_B) <= 1e-12,
      maximum_error(a$MarginalLogDensity, b$MarginalLogDensity) <= 1e-10
    )
    eligible <- a$BacktestEligible
    copula_improvement <- a$CopulaLogDensity - b$CopulaLogDensity
    joint_improvement <- a$JointLogDensity - b$JointLogDensity
    assert_equal(
      copula_improvement,
      joint_improvement,
      "Matched bilateral log-score difference"
    )
    at <- get_tail_summary(row$ForecastID)
    bt <- get_tail_summary(mv_row$ForecastID)
    bt <- bt[bt$MarketA == market_a & bt$MarketB == market_b, , drop = FALSE]
    mt <- merge(
      at,
      bt,
      by = c("MarketA", "MarketB", "Threshold", "Tail"),
      suffixes = c("_Bivariate", "_Multivariate")
    )
    stopifnot(
      nrow(mt) == length(settings$TailThresholds) * 4L,
      all(mt$ObservedEvents_Bivariate == mt$ObservedEvents_Multivariate),
      all(mt$Observations_Bivariate == mt$Observations_Multivariate)
    )
    mt <- mt[mt$Threshold %in% c(0.05, 0.10), , drop = FALSE]
    tail_mae_improvement <-
      mt$CalibrationAbsoluteError_Multivariate - mt$CalibrationAbsoluteError_Bivariate
    matched_pair_comparisons[[i]] <-
      data.frame(
      Framework = row$Framework,
      Scheme = row$Scheme,
      PairID = row$PairID,
      Pair = row$Pair,
      PH = row$PH,
      BivariateForecastID = row$ForecastID,
      MultivariateForecastID = mv_row$ForecastID,
      BivariateFamily = row$Family,
      BivariateType = row$Type,
      MultivariateFamily = mv_row$Family,
      NumericallyRecovered = row$NumericallyRecovered,
      Observations = sum(eligible),
      MeanCopulaLogDensity_Bivariate = mean(a$CopulaLogDensity[eligible]),
      MeanCopulaLogDensity_Multivariate = mean(b$CopulaLogDensity[eligible]),
      CopulaLogScoreImprovement = mean(copula_improvement[eligible]),
      JointLogScoreImprovement = mean(joint_improvement[eligible]),
      MeanTailMAEImprovement = mean(tail_mae_improvement),
      MeanTailBrierImprovement =
        mean(mt$BrierScore_Multivariate - mt$BrierScore_Bivariate),
      MeanTailLogLossImprovement =
        mean(mt$LogLoss_Multivariate - mt$LogLoss_Bivariate),
      SameTailMAEImprovement = mean(tail_mae_improvement[mt$Tail %in% c("LL", "UU")]),
      OppositeTailMAEImprovement =
        mean(tail_mae_improvement[mt$Tail %in% c("LU", "UL")])
    )
    matched_daily_comparisons[[i]] <-
      data.frame(
      Framework = row$Framework,
      Scheme = row$Scheme,
      PairID = row$PairID,
      PH = row$PH,
      Date = a$Date,
      CopulaLogScoreImprovement = copula_improvement,
      JointLogScoreImprovement = joint_improvement,
      BacktestEligible = eligible
    )
  }

################################################################################
# 20.3 Summary of Paired Comparisons
################################################################################

  bivariate_multivariate_comparison <- combine_rows(matched_pair_comparisons)
  bivariate_multivariate_daily <- combine_rows(matched_daily_comparisons)
  primary_bivariate_multivariate <- subset(
    bivariate_multivariate_comparison,
    Framework == "BIC" & Scheme == "Fixed"
  )

  stopifnot(
    nrow(bivariate_multivariate_comparison) == 480L,
    nrow(bivariate_multivariate_daily) == 480L * n_test,
    nrow(primary_bivariate_multivariate) == 120L
  )

  matched_metrics <- c(
    "CopulaLogScoreImprovement",
    "JointLogScoreImprovement",
    "MeanTailMAEImprovement",
    "MeanTailBrierImprovement",
    "MeanTailLogLossImprovement",
    "SameTailMAEImprovement",
    "OppositeTailMAEImprovement"
  )
  bivariate_multivariate_summary <- aggregate(
    bivariate_multivariate_comparison[matched_metrics],
    by = bivariate_multivariate_comparison[c("Framework", "Scheme")],
    FUN = mean
  )

  write_table(
    bivariate_multivariate_comparison,
    "27_BivariateMultivariateForecastComparison"
  )
  write_table(
    primary_bivariate_multivariate,
    "28_PrimaryBivariateMultivariateComparison"
  )
  write_table(
    bivariate_multivariate_summary,
    "29_BivariateMultivariateComparisonSummary"
  )

  cat("\nBIVARIATE VERSUS MULTIVARIATE FORECASTING\n")
  print(bivariate_multivariate_summary, digits = 6, row.names = FALSE)

################################################################################
# 20.4 Sensitivity to the Gaussian State Limit
################################################################################

  primary_without_recovery <- subset(
    primary_bivariate_multivariate,
    !NumericallyRecovered
  )
  stopifnot(
    nrow(primary_without_recovery) ==
      sum(!primary_bivariate_multivariate$NumericallyRecovered)
  )

  bivariate_recovery_sensitivity <- combine_rows(
    lapply(
      matched_metrics,
      function(metric) {
        data.frame(
          Metric = metric,
          AllModels = mean(primary_bivariate_multivariate[[metric]]),
          ExcludingRecoveredModels = safe_mean(primary_without_recovery[[metric]]),
          ImprovedAllModels = sum(primary_bivariate_multivariate[[metric]] > 1e-10),
          ImprovedRemainingModels = sum(primary_without_recovery[[metric]] > 1e-10)
        )
      }
    )
  )

  write_table(
    bivariate_recovery_sensitivity,
    "45_BivariateNumericalRecoverySensitivity"
  )


################################################################################
# 21. CALIBRATION OF JOINT TAIL EVENTS
################################################################################

################################################################################
# 21.1 Predicted and Observed Event Frequencies
################################################################################

  primary_tail_calibration <- aggregate(
    primary_tail_summary[c("Observations", "ObservedEvents", "ExpectedEvents")],
    by = primary_tail_summary[
      c("Dimension", "MarketA", "MarketB", "Threshold", "Tail")
    ],
    FUN = sum
  )

  primary_tail_calibration$EmpiricalProbability <-
    primary_tail_calibration$ObservedEvents / primary_tail_calibration$Observations
  primary_tail_calibration$MeanForecastProbability <-
    primary_tail_calibration$ExpectedEvents / primary_tail_calibration$Observations
  primary_tail_calibration$CalibrationBias <-
    primary_tail_calibration$MeanForecastProbability -
    primary_tail_calibration$EmpiricalProbability

  primary_tail_calibration$CalibrationAbsoluteError <-
    abs(primary_tail_calibration$CalibrationBias)
  primary_tail_calibration$ProbabilityRatioToIndependence <-
    primary_tail_calibration$MeanForecastProbability /
    primary_tail_calibration$Threshold^2

  write_table(primary_tail_calibration, "30_PrimaryTailCalibrationByMarketPair")

################################################################################
# 21.2 Infrequent Tail Events
################################################################################

  # LL and UU denote joint lows and joint highs. LU and UL combine
  # opposite tails.
  primary_tail_summary$TailGroup <- ifelse(
    primary_tail_summary$Tail %in% c("LL", "UU"),
    "SameTail",
    "OppositeTail"
  )

  sparse_tail_summary <- aggregate(
    primary_tail_summary[c("SparseObservedEvents", "SparseExpectedEvents")],
    by = primary_tail_summary[c("Dimension", "Threshold", "TailGroup")],
    FUN = sum
  )

  write_table(sparse_tail_summary, "31_SparseTailForecastDiagnostics")


################################################################################
# 22. OUT-OF-SAMPLE DEPENDENCE PATHS
################################################################################

################################################################################
# 22.1 Daily and Monthly Dependence
################################################################################

  primary_bivariate_paths <- subset(primary_forecasts, Dimension == 2L)
  primary_bivariate_paths$Month <- format(primary_bivariate_paths$Date, "%Y-%m")

  daily_dependence <- aggregate(
    primary_bivariate_paths[
      c("KendallTau", "LambdaLL", "LambdaUU", "LambdaLU", "LambdaUL")
    ],
    by = primary_bivariate_paths[c("Pair", "Date")],
    FUN = mean
  )

  monthly_dependence <- aggregate(
    primary_bivariate_paths[
      c("KendallTau", "LambdaLL", "LambdaUU", "LambdaLU", "LambdaUL")
    ],
    by = primary_bivariate_paths[c("Pair", "Month")],
    FUN = mean
  )

################################################################################
# 22.2 GAS States and Excursions
################################################################################

  primary_gas_paths <- subset(primary_bivariate_paths, Type == "GAS")
  primary_gas_excursions <- gas_excursions[
    gas_excursions$ForecastID %in% primary_gas_paths$ForecastID, ,
    drop = FALSE
  ]

  stopifnot(
    nrow(primary_bivariate_paths) == 120L * n_test,
    nrow(primary_gas_paths) == 39L * n_test,
    nrow(primary_gas_excursions) == 39L
  )

  write_table(daily_dependence, "32_PrimaryDailyDependence")
  write_table(monthly_dependence, "33_PrimaryMonthlyDependence")
  write_table(primary_gas_paths, "34_PrimaryGASForecastPaths")
  write_table(primary_gas_excursions, "35_PrimaryGASStateExcursions")


################################################################################
# 23. CUMULATIVE LOG SCORE DIFFERENCES
################################################################################

################################################################################
# 23.1 GAS and Static Copulas
################################################################################

  # With identical price margins, the copula log score difference equals
  # the joint log score difference. Positive values favour GAS.
  gas_daily <- list()

  for (i in seq_len(nrow(primary_gas_comparison))) {
    row <- primary_gas_comparison[i, , drop = FALSE]
    a <- get_forecasts(row$ForecastID_Final)
    b <- get_forecasts(row$ForecastID_Static)
    stopifnot(
      nrow(a) == n_test,
      nrow(b) == n_test,
      all(a$Date == b$Date),
      all(a$BacktestEligible == b$BacktestEligible)
    )
    gas_daily[[i]] <- data.frame(
      ForecastID = row$ForecastID_Final,
      NumericallyRecovered = row$NumericallyRecovered_Final,
      PairID = row$PairID,
      PH = row$PH,
      Date = a$Date,
      LogScoreImprovement = a$CopulaLogDensity - b$CopulaLogDensity,
      BacktestEligible = a$BacktestEligible
    )
  }

  gas_daily <- combine_rows(gas_daily)
  gas_cumulative <- aggregate(
    LogScoreImprovement ~ Date,
    data = subset(gas_daily, BacktestEligible),
    FUN = sum
  )

  gas_cumulative <- gas_cumulative[order(gas_cumulative$Date), , drop = FALSE]
  gas_cumulative$CumulativeImprovement <- cumsum(gas_cumulative$LogScoreImprovement)

################################################################################
# 23.2 Bivariate and Six-Market Copulas
################################################################################

  mv_cumulative <- aggregate(
    CopulaLogScoreImprovement ~ Date,
    data = subset(
      bivariate_multivariate_daily,
      Framework == "BIC" & Scheme == "Fixed" & BacktestEligible
    ),
    FUN = sum
  )

  mv_cumulative <- mv_cumulative[order(mv_cumulative$Date), , drop = FALSE]
  mv_cumulative$CumulativeImprovement <- cumsum(
    mv_cumulative$CopulaLogScoreImprovement
  )

  write_table(gas_cumulative, "36_CumulativePrimaryGASImprovement")
  write_table(mv_cumulative, "37_CumulativeBivariateMultivariateImprovement")


################################################################################
# 24. FIGURES
################################################################################

################################################################################
# 24.1 Figure Settings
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
# 24.2 Daily Kendall's Tau
################################################################################

  p1 <- ggplot(daily_dependence, aes(x = Date, y = KendallTau, color = Pair)) +
    geom_line(linewidth = 0.65) +
    labs(x = NULL, y = "Mean predictive Kendall's tau", color = NULL) +
    theme_thesis

  save_figure(p1, "01_PrimaryPredictiveKendallTau.png", 12, 7)

################################################################################
# 24.3 Lower- and Upper-Tail Dependence
################################################################################

  p2 <- ggplot(daily_dependence, aes(Date)) +
    geom_line(aes(y = LambdaLL, color = "Lower-tail dependence"), linewidth = 0.65) +
    geom_line(aes(y = LambdaUU, color = "Upper-tail dependence"), linewidth = 0.65) +
    facet_wrap(~ Pair, ncol = 2) +
    labs(x = NULL, y = "Mean predictive tail dependence", color = NULL) +
    theme_thesis

  save_figure(p2, "02_PrimaryPredictiveTailDependence.png", 13, 9)

################################################################################
# 24.4 GAS State Paths
################################################################################

  p3 <- ggplot(primary_gas_paths, aes(x = Date, y = State, group = ForecastID)) +
    geom_line(alpha = 0.55, linewidth = 0.4, color = "#4477AA") +
    facet_wrap(~ Pair, scales = "free_y", ncol = 2) +
    labs(x = NULL, y = "Predictive GAS state") +
    theme_thesis

  save_figure(p3, "03_PrimaryGASStatePaths.png", 13, 9)

################################################################################
# 24.5 Cumulative GAS Log Score Gains
################################################################################

  p4 <- ggplot(gas_cumulative, aes(x = Date, y = CumulativeImprovement)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_line(color = "#4477AA", linewidth = 0.8) +
    labs(x = NULL, y = "Cumulative copula log-score improvement") +
    theme_thesis

  save_figure(p4, "04_CumulativePrimaryGASImprovement.png", 12, 7)

################################################################################
# 24.6 Bivariate and Six-Market Scores
################################################################################

  p5 <- ggplot(
    primary_bivariate_multivariate,
    aes(
      x = MeanCopulaLogDensity_Multivariate,
      y = MeanCopulaLogDensity_Bivariate,
      color = Pair
    )
  ) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    geom_point(alpha = 0.8, size = 2) +
    coord_equal() +
    labs(
    x = "Multivariate implied bilateral log density",
    y = "Separately estimated bivariate log density",
    color = NULL
  ) +
    theme_thesis

  save_figure(p5, "05_BivariateMultivariatePredictiveScores.png", 10, 8)

################################################################################
# 24.7 Cumulative Bivariate Log Score Gains
################################################################################

  p6 <- ggplot(mv_cumulative, aes(x = Date, y = CumulativeImprovement)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_line(color = "#4477AA", linewidth = 0.8) +
    labs(x = NULL, y = "Cumulative bilateral log-score improvement") +
    theme_thesis

  save_figure(p6, "06_CumulativeBivariateMultivariateImprovement.png", 12, 7)

################################################################################
# 24.8 Joint Tail Event Calibration
################################################################################

  plot_tail <- subset(
    primary_tail_calibration,
    Dimension == 2L & Threshold %in% c(0.05, 0.10)
  )

  p7 <- ggplot(
    plot_tail,
    aes(
      x = EmpiricalProbability,
      y = MeanForecastProbability,
      color = MarketA,
      shape = factor(Threshold)
    )
  ) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    geom_point(size = 2.5, alpha = 0.8) +
    facet_wrap(~ Tail, scales = "free") +
    labs(
    x = "Realized joint-tail frequency",
    y = "Mean predicted joint-tail probability",
    color = "Local market",
    shape = "Threshold"
  ) +
    theme_thesis

  save_figure(p7, "07_PrimaryFiniteTailCalibration.png", 12, 8)

################################################################################
# 24.9 Joint Log Scores under Fixed and Weekly Estimation
################################################################################

  p8 <- ggplot(
    subset(marginal_comparison, Dimension == 2L),
    aes(
      x = MeanNegativeJointLogScore_Fixed,
      y = MeanNegativeJointLogScore_Adaptive,
      color = Type
    )
  ) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    geom_point(alpha = 0.55, size = 1.5) +
    facet_wrap(~ Framework) +
    coord_equal() +
    labs(
    x = "Fixed marginal joint negative log score",
    y = "Adaptive marginal joint negative log score",
    color = NULL
  ) +
    theme_thesis

  save_figure(p8, "08_FixedAdaptiveJointLogScores.png", 12, 7)

################################################################################
# 24.10 Gaussian GAS States under Wider Limits
################################################################################

  if (nrow(recovered_state_paths) > 0L) {
    p9 <- ggplot(recovered_state_paths, aes(x = Date, y = State)) +
      geom_hline(
      yintercept = c(-original_state_limit, original_state_limit),
      linetype = "dashed",
      color = "#AA3344"
    ) +
      geom_line(linewidth = 0.6, color = "#4477AA") +
      facet_wrap(~ ForecastID, ncol = 1, scales = "free_y") +
      labs(x = NULL, y = "Recovered latent GAS state") +
      theme_thesis
    save_figure(p9, "09_RecoveredGaussianGASStates.png", 13, 8)

################################################################################
# 24.11 Gaussian Correlations under Wider Limits
################################################################################

    p10 <- ggplot(recovered_state_paths, aes(x = Date, y = Correlation)) +
      geom_hline(
      yintercept = c(-0.99, 0.99),
      linetype = "dashed",
      color = "#AA3344"
    ) +
      geom_line(linewidth = 0.6, color = "#4477AA") +
      facet_wrap(~ ForecastID, ncol = 1) +
      coord_cartesian(ylim = c(-1, 1)) +
      labs(x = NULL, y = "Predictive Gaussian correlation") +
      theme_thesis
    save_figure(p10, "10_RecoveredGaussianGASCorrelations.png", 13, 8)
  }


################################################################################
# 25. INPUTS FOR PREDICTIVE SIMULATION
################################################################################

################################################################################
# 25.1 Bivariate Dependence Parameters by Delivery Date
################################################################################

  # Script 12 uses the parameter available before the delivery date's PITs
  # enter the score update. Save the full path and the evaluation flags.
  bivariate_parameter_store <- list()
  multivariate_parameter_store <- list()

  bivariate_grid <- subset(model_grid, Dimension == 2L)
  mv_grid <- subset(model_grid, Dimension == 6L)

  for (i in seq_len(nrow(bivariate_grid))) {
    row <- bivariate_grid[i, , drop = FALSE]
    a <- get_forecasts(row$ForecastID)
    stopifnot(nrow(a) == n_test, validate_dates(a$Date, forecast_dates))

    bivariate_parameter_store[[row$ForecastID]] <- list(
      ModelID = row$ModelID,
      Framework = row$Framework,
      Scheme = row$Scheme,
      PairID = row$PairID,
      PH = row$PH,
      Markets = c(a$MarketA[1L], a$MarketB[1L]),
      FamilyCode = row$FamilyCode,
      Family = row$Family,
      Type = row$Type,
      Dates = forecast_dates,
      Par = a$Par,
      Par2 = a$Par2,
      State = a$State,
      BacktestEligible = a$BacktestEligible,
      AnyMarginalFallback = a$AnyMarginalFallback,
      MarginalFallbackCount = a$MarginalFallbackCount,
      MaximumMarginalParameterAgeDays = a$MaximumMarginalParameterAgeDays,
      MarginalRefitWeek = a$MarginalRefitWeek,
      NumericallyRecovered = row$ForecastID %in% target_ids
    )
  }

################################################################################
# 25.2 Six-Market Correlations and Degrees of Freedom
################################################################################

  # The six-market correlation matrix and degrees of freedom remain fixed.
  for (i in seq_len(nrow(mv_grid))) {
    row <- mv_grid[i, , drop = FALSE]
    model <- original_models[[row$ModelID]]
    a <- get_forecasts(row$ForecastID)

    multivariate_parameter_store[[row$ForecastID]] <- list(
      ModelID = row$ModelID,
      Framework = row$Framework,
      Scheme = row$Scheme,
      PH = row$PH,
      Markets = zones,
      FamilyCode = row$FamilyCode,
      Family = row$Family,
      Dates = forecast_dates,
      R = model$R,
      Nu = model$Nu,
      BacktestEligible = a$BacktestEligible,
      AnyMarginalFallback = a$AnyMarginalFallback,
      MarginalFallbackCount = a$MarginalFallbackCount,
      MaximumMarginalParameterAgeDays = a$MaximumMarginalParameterAgeDays,
      MarginalRefitWeek = a$MarginalRefitWeek
    )
  }

################################################################################
# 25.3 Model Selection and Simulation Inputs for Script 12
################################################################################

  stopifnot(
    length(bivariate_parameter_store) == n_bivariate_unique,
    length(multivariate_parameter_store) == n_multivariate_unique
  )

  simulation_inputs <- list(
    RouteMap = route_map,
    Bivariate = bivariate_parameter_store,
    Multivariate = multivariate_parameter_store,
    PrimaryRouteIDs = route_map$RouteID[route_map$Primary],
    PrimaryForecastIDs = primary_ids,
    ForecastDates = forecast_dates,
    Zones = zones,
    ReferenceZone = reference_zone,
    MarginalForecastingCheckpointMD5 = source_hashes[["MarginalForecasting"]],
    MarginalForecastingCheckpointPath = source_paths[["MarginalForecasting"]],
    MarginalRefitFrequency = "Weekly",
    MarginalWindowDays = 365L,
    MarginalRefitDays = 7L,
    MarginalForecastAudit = marginal_forecast_audit,
    UsesPreUpdateCopulaParameters = TRUE,
    GASStatesResetAtWeeklyRefit = FALSE,
    NumericallyRecoveredForecastIDs = target_ids
  )

  cat("\nPredictive simulation inputs: PASSED\n")


################################################################################
# 26. INPUT AND OUTPUT CHECKS
################################################################################

################################################################################
# 26.1 Source Files and Saved Forecasts
################################################################################

  if (isTRUE(prefix_terminal_patch$Applied)) {
    stopifnot(
      identical(md5(prefix_patch_path), prefix_terminal_patch$ManifestMD5),
      identical(readRDS(prefix_patch_path)$CurrentManifest, manifest)
    )
  }

  stopifnot(
    identical(setNames(md5(source_paths), names(source_paths)), source_hashes),
    identical(md5(template_path), template_hash),
    identical(md5(marginal_completion_path), completion09_hash),
    identical(md5(manifest_path), manifest_hash),
    identical(md5(candidate_paths[model_grid$ForecastID]), candidate_checksums$MD5),
    identical(core_env$filter_gas, original_filter_gas),
    gas_settings$StateLimit == original_state_limit,
    nrow(route_results) == nrow(route_map),
    nrow(forecast_results) == nrow(model_grid),
    sum(route_results$Observations) == nrow(route_map) * n_test,
    all(route_results$Valid),
    all(forecast_results$Valid),
    all(reconstruction_audit$Valid),
    all(pit_audit$Valid),
    all(numerical_audit$Valid),
    all(temporal_audit$Valid),
    all(scheme_audit$Valid),
    all(recovery_audit$Valid),
    all(prefix_audit$Valid),
    all(resumed_candidate_integrity$Unchanged),
    identical(
      if (length(existing_candidate_paths))
        md5(existing_candidate_paths) else character(),
      unname(existing_candidate_hashes)
    ),
    all(density_unit_audit$Valid),
    all(tail_unit_audit$Valid),
    all(is.finite(forecast_records$CopulaLogDensity)),
    all(is.finite(forecast_records$JointLogDensity)),
    all(forecast_records$ForecastOrigin == forecast_records$Date - 1L),
    all(forecast_records$StateInformationEnd == forecast_records$Date - 1L)
  )

  integrity_audit <- data.frame(
    OriginalSourceCheckpoints = length(source_paths),
    OriginalSourceCheckpointsChanged = 0L,
    OldMonthlyCandidatesUsed = 0L,
    CurrentRunCandidateCheckpoints = length(candidate_paths),
    ResumedCurrentRunCandidates = length(existing_ids),
    NumericallyContinuedCandidates = length(target_ids),
    TemplateManifestChanged = FALSE,
    OriginalGASSettingsChanged = FALSE,
    ExistingCandidateFilesChanged = 0L,
    PrefixTerminalPatchApplied = isTRUE(prefix_terminal_patch$Applied),
    AdditionalParameterEstimations = 0L,
    Valid = TRUE
  )
  write_table(integrity_audit, "46_FinalWeeklyDependenceIntegrityAudit")

  archival_record <- data.frame(
    ArchivedAt = NA_character_,
    Reason = "Separate Weekly365 output namespace",
    ArchiveDirectory = NA_character_,
    ArchivedCandidateCheckpoints = 0L,
    SourceCheckpointsModified = FALSE
  )

################################################################################
# 26.2 Forecasts with Weekly Margins
################################################################################

  weekly_adaptive_results <- subset(
    route_results,
    Framework == "BIC" & Scheme == "Adaptive" & Route == "FinalBIC"
  )
  weekly_adaptive_ids <- unique(weekly_adaptive_results$ForecastID)
  weekly_adaptive_forecasts <- forecast_records[
    forecast_records$ForecastID %in% weekly_adaptive_ids, ,
    drop = FALSE
  ]

  write_table(weekly_adaptive_results, "62_BICWeeklyAdaptiveFinalBICResults")

################################################################################
# 26.3 Scores by Marginal Refit Status
################################################################################

  # Fallbacks can cluster in difficult periods. Treat differences in scores
  # between successful and failed refits as descriptive.
  fallback_score_summary <- aggregate(
    forecast_records[
      c("CopulaLogDensity", "JointLogDensity", "MaximumMarginalParameterAgeDays")
    ],
    by = forecast_records[
      c(
        "Framework",
        "Scheme",
        "Dimension",
        "Type",
        "AnyMarginalFallback",
        "BacktestEligible"
      )
    ],
    FUN = mean
  )

  write_table(fallback_score_summary, "63_DescriptiveScoresByMarginalFallback")

################################################################################
# 26.4 Interpretation of Forecast Comparisons
################################################################################

  # When the margins change, a given PIT threshold can correspond to a
  # different price.
  comparison_scope <- data.frame(
    Comparison = c(
      "Independence vs static vs GAS within a marginal scheme",
      "Fixed vs weekly Adaptive marginals",
      "Fallback vs successful-refit periods"
    ),
    Interpretation = c(
      "Dependence comparison: common margins, dates and evaluation eligibility.",
      paste(
        "Use joint price-space log scores for predictive comparison;",
        "copula-only scores and PIT-tail outcomes are descriptive."
      ),
      "Descriptive selected subsets; fallback events are not randomly assigned."
    ),
    stringsAsFactors = FALSE
  )

  write_table(comparison_scope, "64_ComparisonInterpretation")


################################################################################
# 27. DEPENDENCE FORECASTING CHECKPOINT
################################################################################

  checkpoint <- list(
    RouteMap = route_map,
    ModelGrid = model_grid,
    ForecastResults = forecast_results,
    RouteResults = route_results,
    Forecasts = forecast_records,
    PairForecasts = pair_forecasts,
    PrimaryResults = primary_results,
    PrimaryForecasts = primary_forecasts,
    PrimaryPairForecasts = primary_pair_forecasts,
    OriginalModels = original_models,
    SourceValidation = source_validation,
    ProvenanceValidation = provenance_validation,
    PITValidation = pit_audit,
    DensityUnitAudit = density_unit_audit,
    TailProbabilityUnitAudit = tail_unit_audit,
    ReconstructionAudit = reconstruction_audit,
    NumericalAudit = numerical_audit,
    TemporalAudit = temporal_audit,
    GASExcursions = gas_excursions,
    PrimaryGASExcursions = primary_gas_excursions,
    SchemeTimingAudit = scheme_audit,
    JanuaryDifferences = january_differences,
    TailSummary = tail_summary,
    PrimaryTailRecords = primary_tail_records,
    PrimaryTailSummary = primary_tail_summary,
    PrimaryTailCalibration = primary_tail_calibration,
    SparseTailSummary = sparse_tail_summary,
    RouteSummary = route_summary,
    StaticDynamicComparison = static_dynamic_comparison,
    PrimaryGASComparison = primary_gas_comparison,
    GASImprovementSummary = gas_improvement_summary,
    MarginalComparison = marginal_comparison,
    AdaptiveSummary = adaptive_summary,
    BivariateMultivariateComparison = bivariate_multivariate_comparison,
    BivariateMultivariateDaily = bivariate_multivariate_daily,
    PrimaryBivariateMultivariate = primary_bivariate_multivariate,
    BivariateMultivariateSummary = bivariate_multivariate_summary,
    DailyDependence = daily_dependence,
    MonthlyDependence = monthly_dependence,
    PrimaryGASPaths = primary_gas_paths,
    GASDailyComparison = gas_daily,
    GASCumulativeComparison = gas_cumulative,
    MultivariateCumulativeComparison = mv_cumulative,
    SimulationInputs = simulation_inputs,
    BivariateParameterStore = bivariate_parameter_store,
    MultivariateParameterStore = multivariate_parameter_store,
    CandidateChecksums = candidate_checksums,
    ResumedCandidateIntegrity = resumed_candidate_integrity,
    PrefixTerminalPatch = prefix_terminal_patch,
    ManifestRecoveryAudit = archival_record,
    NumericalRecoveryAudit = recovery_audit,
    NumericalLimitSensitivity = limit_sensitivity,
    OriginalPrefixValidation = prefix_audit,
    RecoveredStatePaths = recovered_state_paths,
    GASNumericalRecoverySensitivity = gas_sensitivity_summary,
    BivariateNumericalRecoverySensitivity = bivariate_recovery_sensitivity,
    RecoveryIntegrityAudit = integrity_audit,
    RecoverySettings = recovery_settings,
    RecoveredForecastIDs = target_ids,
    RecoveryStateLimits = selected_limits,
    TemplateManifestMD5 = template_hash,
    DriverVersion = driver_version,
    MarginalForecastingCheckpointPath = source_paths[["MarginalForecasting"]],
    MarginalSettings = marginal_settings,
    WeeklySchedule = weekly_schedule,
    MarginalForecastAudit = marginal_forecast_audit,
    MarginalWeeklyAudit = marginal_weekly_audit,
    MarginalRefitAudit = marginal_refit_audit,
    MarginalRollingWindowAudit = marginal_rolling_audit,
    WeeklyAdaptiveResults = weekly_adaptive_results,
    WeeklyAdaptiveForecasts = weekly_adaptive_forecasts,
    FallbackScoreSummary = fallback_score_summary,
    ComparisonScope = comparison_scope,
    Settings = settings,
    GASSettings = gas_settings,
    GASSupport = gas_support,
    CPPSource = cpp_source,
    EstimationDates = estimation_dates,
    ForecastDates = forecast_dates,
    Zones = zones,
    ReferenceZone = reference_zone,
    Frameworks = frameworks,
    Schemes = schemes,
    SourceMD5 = source_hashes,
    MarginalDiagnosticsCheckpointMD5 = source_hashes[["MarginalDiagnostics"]],
    StaticCheckpointMD5 = source_hashes[["Static"]],
    DynamicCheckpointMD5 = source_hashes[["Dynamic"]],
    MultivariateCheckpointMD5 = source_hashes[["Multivariate"]],
    DependenceDiagnosticsCheckpointMD5 = source_hashes[["DependenceDiagnostics"]],
    MarginalForecastingCheckpointMD5 = source_hashes[["MarginalForecasting"]],
    ManifestMD5 = manifest_hash,
    ForecastingCompleted = TRUE,
    DependenceForecastingCompleted = TRUE,
    NumericalValidationCompleted = TRUE,
    TemporalValidationCompleted = TRUE,
    SimulationInputsCompleted = TRUE,
    OriginalCopulaSpecificationsRetained = TRUE,
    OriginalCopulaCoefficientsRetained = TRUE,
    CopulaModelsReselected = FALSE,
    CopulaCoefficientsReestimated = FALSE,
    MarginalModelsReestimated = FALSE,
    MarginalPITsRecalibrated = FALSE,
    SourceCheckpointsChanged = FALSE,
    OriginalCandidateCheckpointsChanged = FALSE,
    OriginalManifestChanged = FALSE,
    NumericalStateLimitExtended = length(target_ids) > 0L,
    ExPostNumericalRecovery = length(target_ids) > 0L,
    AdditionalEstimations = 0L,
    OutOfSampleUsed = TRUE
  )


################################################################################
# 28. SUPPLEMENTARY RESULTS
################################################################################

################################################################################
# 28.1 Forecasts and Diagnostic Tables
################################################################################

  # Use the forecasts already in the checkpoint for the sensitivity checks.
  review_started <- Sys.time()
  review10 <- checkpoint
  stopifnot(
    isTRUE(review10$DependenceForecastingCompleted),
    nrow(review10$ForecastResults) == nrow(model_grid),
    nrow(review10$NumericalRecoveryAudit) == length(target_ids)
  )

  write_review <- function(x, nm) {
    write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
  }

  combine_review <- function(x) {
    bind_report_columns(x, "Supplementary review")
  }

  gas <- review10$PrimaryGASComparison
  biv <- review10$PrimaryBivariateMultivariate
  gas_daily <- review10$GASDailyComparison
  biv_daily <- subset(
    review10$BivariateMultivariateDaily,
    Framework == "BIC" & Scheme == "Fixed"
  )
  recovery <- review10$NumericalRecoveryAudit
  tails <- review10$PrimaryTailSummary
  marginal <- review10$MarginalComparison

  stopifnot(
    sum(gas$NumericallyRecovered_Final) == sum(gas$ForecastID_Final %in% target_ids),
    sum(biv$NumericallyRecovered) == sum(biv$BivariateForecastID %in% target_ids)
  )
  cat("\nFinalized Script 10 checkpoint validated.\n")

################################################################################
# 28.2 Distribution of GAS Forecast Gains
################################################################################

  gas_metrics <- c(
    "MeanNegativeCopulaLogScoreImprovement",
    "MeanNegativeJointLogScoreImprovement",
    "MeanTailMAEImprovement",
    "MeanTailBrierImprovement",
    "MeanTailLogLossImprovement"
  )

  describe_improvement <- function(data, metrics, label) {
    combine_review(
      lapply(
        metrics,
        function(metric) {
          x <- data[[metric]]
          stopifnot(length(x) == nrow(data), all(is.finite(x)))
          data.frame(
            Sample = label,
            Metric = metric,
            Models = length(x),
            Mean = safe_mean(x),
            Median = median(x),
            SD = sd(x),
            Minimum = safe_min(x),
            Quantile05 = if (length(x)) unname(quantile(x, 0.05)) else NA_real_,
            Quantile25 = if (length(x)) unname(quantile(x, 0.25)) else NA_real_,
            Quantile75 = if (length(x)) unname(quantile(x, 0.75)) else NA_real_,
            Quantile95 = if (length(x)) unname(quantile(x, 0.95)) else NA_real_,
            Maximum = safe_max(x),
            TrimmedMean10 = mean(x, trim = 0.10),
            Improved = sum(x > 1e-10),
            Deteriorated = sum(x < -1e-10),
            Tied = sum(abs(x) <= 1e-10)
          )
        }
      )
    )
  }

  gas_distribution <- bind_comparison(
    describe_improvement(gas, gas_metrics, "AllPrimaryGASModels"),
    describe_improvement(
      subset(gas, !NumericallyRecovered_Final),
      gas_metrics,
      "ExcludingNumericallyRecoveredModels"
    )
  )

  write_review(gas_distribution, "47_SupplementaryGASImprovementDistribution")
  cat("\n============================================================\n")
  cat("PRIMARY GAS IMPROVEMENT DISTRIBUTION\n")
  cat("============================================================\n")
  print(gas_distribution, digits = 7, row.names = FALSE)

################################################################################
# 28.3 Ranking by Mean Log Score Gain
################################################################################

  gas_rank <- gas[order(gas$MeanNegativeCopulaLogScoreImprovement), , drop = FALSE]
  gas_rank$RankWorstFirst <- seq_len(nrow(gas_rank))
  gas_rank$TotalContribution <- gas_rank$MeanNegativeCopulaLogScoreImprovement

  write_review(gas_rank, "48_SupplementaryGASModelRankings")

  cat("\nWORST TEN PRIMARY GAS MODELS\n")

  print(
    head(
      gas_rank[
        c(
          "PairID",
          "PH",
          "Family_Final",
          "Family_Static",
          "NumericallyRecovered_Final",
          "MeanNegativeCopulaLogScoreImprovement",
          "MeanTailBrierImprovement",
          "MeanTailLogLossImprovement"
        )
      ],
      10L
    ),
    digits = 7,
    row.names = FALSE
  )

  cat("\nNUMERICALLY RECOVERED PRIMARY MODEL\n")
  print(subset(gas_rank, NumericallyRecovered_Final), digits = 7, row.names = FALSE)

################################################################################
# 28.4 Excluding One Model at a Time
################################################################################

  # Omit each selected GAS model in turn to measure its influence.
  gas_leave_one_out <- combine_review(
    lapply(
      seq_len(nrow(gas)),
      function(i) {
        remaining <- gas[-i, , drop = FALSE]
        data.frame(
          ExcludedPairID = gas$PairID[i],
          ExcludedPH = gas$PH[i],
          NumericallyRecovered = gas$NumericallyRecovered_Final[i],
          ExcludedModelImprovement = gas$MeanNegativeCopulaLogScoreImprovement[i],
          AllModelMeanImprovement = mean(gas$MeanNegativeCopulaLogScoreImprovement),
          RemainingModelMeanImprovement =
            mean(remaining$MeanNegativeCopulaLogScoreImprovement),
          RemainingModelMedianImprovement =
            median(remaining$MeanNegativeCopulaLogScoreImprovement)
        )
      }
    )
  )

  gas_leave_one_out$ChangeInMean <-
    gas_leave_one_out$RemainingModelMeanImprovement -
    gas_leave_one_out$AllModelMeanImprovement
  gas_leave_one_out <- gas_leave_one_out[
    order(gas_leave_one_out$ChangeInMean, decreasing = TRUE), ,
    drop = FALSE
  ]

  write_review(gas_leave_one_out, "49_SupplementaryGASLeaveOneModelOut")

################################################################################
# 28.5 Concentration of Daily Log Score Losses
################################################################################

  gas_daily <- subset(gas_daily, BacktestEligible)
  gas_daily$NumericallyRecovered <- gas_daily$ForecastID %in% target_ids
  gas_daily$LossContribution <- pmax(-gas_daily$LogScoreImprovement, 0)
  gas_daily$GainContribution <- pmax(gas_daily$LogScoreImprovement, 0)

  gas_daily <- gas_daily[order(gas_daily$LogScoreImprovement), , drop = FALSE]

  total_losses <- sum(gas_daily$LossContribution)
  total_gains <- sum(gas_daily$GainContribution)

  loss_concentration <- combine_review(
    lapply(
      c(1L, 5L, 10L, 25L, 50L),
      function(k) {
        a <- head(gas_daily, k)
        data.frame(
          WorstObservations = k,
          TotalLossContribution = sum(a$LossContribution),
          ShareOfGrossLosses = if (total_losses > 0) {
            sum(a$LossContribution) / total_losses
          } else {
            NA_real_
          },
          RecoveredModelObservations = sum(a$NumericallyRecovered),
          TotalGrossLosses = total_losses,
          TotalGrossGains = total_gains
        )
      }
    )
  )

  write_review(head(gas_daily, 100L), "50_SupplementaryWorstDailyGASLogScores")
  write_review(loss_concentration, "51_SupplementaryGASLossConcentration")

  cat("\nWORST DAILY GAS FORECAST LOSSES\n")
  print(head(gas_daily, 15L), digits = 7, row.names = FALSE)
  cat("\nGAS LOSS CONCENTRATION\n")
  print(loss_concentration, digits = 7, row.names = FALSE)

################################################################################
# 28.6 Cumulative Gains with and without Continued GAS Paths
################################################################################

  aggregate_sensitivity <- function(a, label) {
    if (!nrow(a)) return(
      data.frame(
        Date = as.Date(character()),
        LogScoreImprovement = numeric(),
        Sample = character()
      )
    )
    result <- aggregate(LogScoreImprovement ~ Date, data = a, FUN = sum)
    result$Sample <- label
    result
  }

  all_daily <- aggregate_sensitivity(gas_daily, "All primary GAS models")
  reduced_daily <- aggregate_sensitivity(
    subset(gas_daily, !NumericallyRecovered),
    "Excluding continued models"
  )
  affected_daily <- aggregate_sensitivity(
    subset(gas_daily, NumericallyRecovered),
    "Continued models only"
  )

  cumulative_gas <- bind_comparison(all_daily, reduced_daily, affected_daily)
  cumulative_gas <- cumulative_gas[
    order(cumulative_gas$Sample, cumulative_gas$Date), ,
    drop = FALSE
  ]

  cumulative_gas$CumulativeImprovement <- ave(
    cumulative_gas$LogScoreImprovement,
    cumulative_gas$Sample,
    FUN = cumsum
  )

  write_review(cumulative_gas, "52_SupplementaryCumulativeGASSensitivity")

################################################################################
# 28.7 Bivariate Gains by Market Pair
################################################################################

  bivariate_metrics <- c(
    "CopulaLogScoreImprovement",
    "JointLogScoreImprovement",
    "MeanTailMAEImprovement",
    "MeanTailBrierImprovement",
    "MeanTailLogLossImprovement",
    "SameTailMAEImprovement",
    "OppositeTailMAEImprovement"
  )

  bivariate_distribution <- bind_comparison(
    describe_improvement(biv, bivariate_metrics, "AllBivariateModels"),
    describe_improvement(
      subset(biv, !NumericallyRecovered),
      bivariate_metrics,
      "ExcludingNumericallyRecoveredModels"
    )
  )

  write_review(
    bivariate_distribution,
    "53_SupplementaryBivariateImprovementDistribution"
  )

  bivariate_market_summary <- aggregate(
    biv[bivariate_metrics],
    by = biv["Pair"],
    FUN = mean
  )

  write_review(
    bivariate_market_summary,
    "54_SupplementaryBivariatePerformanceByMarket"
  )

  cat("\nBIVARIATE VERSUS MULTIVARIATE SENSITIVITY\n")
  print(bivariate_distribution, digits = 7, row.names = FALSE)
  cat("\nBIVARIATE PERFORMANCE BY MARKET PAIR\n")
  print(bivariate_market_summary, digits = 7, row.names = FALSE)

################################################################################
# 28.8 Same-Tail and Opposite-Tail Events
################################################################################

  tails$TailGroup <- ifelse(tails$Tail %in% c("LL", "UU"), "SameTail", "OppositeTail")

  tail_metrics <- c(
    "EmpiricalProbability",
    "MeanForecastProbability",
    "CalibrationBias",
    "CalibrationAbsoluteError",
    "BrierScore",
    "LogLoss",
    "BrierImprovement",
    "LogLossImprovement"
  )

  tail_groups <- aggregate(
    tails[tail_metrics],
    by = tails[c("Dimension", "Threshold", "TailGroup")],
    FUN = mean
  )

  tail_individual_groups <- aggregate(
    tails[tail_metrics],
    by = tails[c("Dimension", "Threshold", "Tail")],
    FUN = mean
  )

  write_review(tail_groups, "55_SupplementarySameOppositeTailPerformance")
  write_review(tail_individual_groups, "56_SupplementaryIndividualTailPerformance")

  cat("\nPRIMARY SAME-TAIL AND OPPOSITE-TAIL PERFORMANCE\n")
  print(tail_groups, digits = 7, row.names = FALSE)

################################################################################
# 28.9 Changes in Scores under Weekly Marginal Estimation
################################################################################

  # Count each fitted model once across selection rules.
  adaptive_metrics <- c(
    "MeanNegativeCopulaLogScoreImprovement",
    "MeanNegativeJointLogScoreImprovement",
    "MeanTailMAEImprovement",
    "MeanTailBrierImprovement",
    "MeanTailLogLossImprovement"
  )

  adaptive_groups <- split(
    marginal,
    interaction(marginal$Framework, marginal$Dimension, marginal$Type, drop = TRUE)
  )

  adaptive_distribution <- combine_review(
    lapply(
      adaptive_groups,
      function(a) {
        label <- paste(a$Framework[1L], a$Dimension[1L], a$Type[1L], sep = "_")
        describe_improvement(a, adaptive_metrics, label)
      }
    )
  )

  write_review(
    adaptive_distribution,
    "57_SupplementaryAdaptiveDependenceDistribution"
  )
  cat("\nADAPTIVE MARGINAL DEPENDENCE PERFORMANCE\n")
  print(
    adaptive_distribution[
      c("Sample", "Metric", "Models", "Mean", "Median", "Improved", "Deteriorated")
    ],
    digits = 7,
    row.names = FALSE
  )

################################################################################
# 28.10 Supplementary Figure Settings
################################################################################

  theme_review <- theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom")

  save_review_plot <- function(p, nm, width = 12, height = 7) {
    ggsave(file.path(fig, nm), plot = p, width = width, height = height, dpi = 300)
  }

################################################################################
# 28.11 Distribution of GAS Log Score Gains
################################################################################

  gas_rank$ModelLabel <- paste(gas_rank$PairID, gas_rank$Family_Final)
  gas_rank$ModelLabel <- factor(gas_rank$ModelLabel, levels = gas_rank$ModelLabel)

  p11 <- ggplot(
    gas_rank,
    aes(
      x = ModelLabel,
      y = MeanNegativeCopulaLogScoreImprovement,
      fill = NumericallyRecovered_Final
    )
  ) +
    geom_col() +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    scale_fill_manual(values = c("FALSE" = "#4477AA", "TRUE" = "#AA3344")) +
    labs(
    x = NULL,
    y = "Mean copula log-score improvement",
    fill = "Numerically recovered"
  ) +
    theme_review

  save_review_plot(p11, "11_SupplementaryGASModelImprovements.png", 12, 11)

################################################################################
# 28.12 Sensitivity of Cumulative GAS Performance
################################################################################

  p12 <- ggplot(
    cumulative_gas,
    aes(x = Date, y = CumulativeImprovement, color = Sample)
  ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_line(linewidth = 0.8) +
    labs(x = NULL, y = "Cumulative copula log-score improvement", color = NULL) +
    theme_review

  save_review_plot(p12, "12_SupplementaryCumulativeGASSensitivity.png")

################################################################################
# 28.13 Distribution of Bivariate Log Score Gains
################################################################################

  p13 <- ggplot(
    biv,
    aes(x = CopulaLogScoreImprovement, fill = NumericallyRecovered)
  ) +
    geom_histogram(bins = 35, color = "white") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    scale_fill_manual(values = c("FALSE" = "#4477AA", "TRUE" = "#AA3344")) +
    labs(
    x = "Bivariate copula log-score improvement",
    y = "Market-hour models",
    fill = "Numerically recovered"
  ) +
    theme_review

  save_review_plot(p13, "13_SupplementaryBivariateImprovementDistribution.png")

################################################################################
# 28.14 Checks on Supplementary Results
################################################################################

  gas_remaining <- subset(gas, !NumericallyRecovered_Final)
  gas_affected <- subset(gas, NumericallyRecovered_Final)
  biv_remaining <- subset(biv, !NumericallyRecovered)
  biv_affected <- subset(biv, NumericallyRecovered)

  stopifnot(
    nrow(gas_remaining) + nrow(gas_affected) == nrow(gas),
    nrow(biv_remaining) + nrow(biv_affected) == nrow(biv)
  )

  supplementary_summary10 <- data.frame(
    ValidForecastingModels = nrow(review10$ForecastResults),
    PrimaryGASModels = nrow(gas),
    GASMeanLogScoreImprovement = mean(gas$MeanNegativeCopulaLogScoreImprovement),
    GASMedianLogScoreImprovement = median(gas$MeanNegativeCopulaLogScoreImprovement),
    GASTrimmedMeanLogScoreImprovement =
      mean(gas$MeanNegativeCopulaLogScoreImprovement, trim = 0.10),
    GASMeanExcludingRecoveredModel =
      mean(gas_remaining$MeanNegativeCopulaLogScoreImprovement),
    GASMedianExcludingRecoveredModel =
      median(gas_remaining$MeanNegativeCopulaLogScoreImprovement),
    RecoveredGASModelImprovement =
      safe_mean(gas_affected$MeanNegativeCopulaLogScoreImprovement),
    GASImprovedModels = sum(gas$MeanNegativeCopulaLogScoreImprovement > 1e-10),
    GASImprovedModelsExcludingRecovery =
      sum(gas_remaining$MeanNegativeCopulaLogScoreImprovement > 1e-10),
    WorstDailyGASImprovement = min(gas_daily$LogScoreImprovement),
    WorstDailyGASPair = gas_daily$PairID[1L],
    WorstDailyGASDate = gas_daily$Date[1L],
    RecoveredModelShareOfGrossGASLosses = if (total_losses > 0) {
      sum(gas_daily$LossContribution[gas_daily$NumericallyRecovered]) / total_losses
    } else {
      NA_real_
    },
    WorstFiveObservationsShareOfLosses =
      loss_concentration$ShareOfGrossLosses[
      loss_concentration$WorstObservations == 5L
    ],
    BivariateMeanLogScoreImprovement = mean(biv$CopulaLogScoreImprovement),
    BivariateMedianLogScoreImprovement = median(biv$CopulaLogScoreImprovement),
    BivariateMeanExcludingRecoveredModel =
      mean(biv_remaining$CopulaLogScoreImprovement),
    RecoveredBivariateModelImprovement =
      safe_mean(biv_affected$CopulaLogScoreImprovement),
    BivariateSameTailMAEImprovement = mean(biv$SameTailMAEImprovement),
    BivariateOppositeTailMAEImprovement = mean(biv$OppositeTailMAEImprovement),
    MaximumAbsoluteRecoveredState = safe_max(recovery$MaximumAbsoluteState),
    RecoveryValidationFailures = sum(!recovery$Valid),
    AdditionalEstimations = 0L,
    DependenceCheckpointChanged = FALSE,
    RuntimeSeconds = as.numeric(difftime(Sys.time(), review_started, units = "secs"))
  )

  write_review(
    supplementary_summary10,
    "58_SupplementaryDependenceForecastingSummary"
  )

  cat("\n============================================================\n")
  cat("FINAL SUPPLEMENTARY DEPENDENCE FORECASTING SUMMARY\n")
  cat("============================================================\n")
  print(supplementary_summary10, digits = 8, row.names = FALSE)

  cat("\nAdditional parameter estimations: 0\n")
  cat("Additional predictive filtering: 0\n")
  cat("Supplementary review completed before final checkpoint publication.\n")
  cat("Supplementary dependence forecasting review: COMPLETED\n")
  cat("============================================================\n")

################################################################################
# 28.15 Supplementary Results in the Checkpoint
################################################################################

  checkpoint$SupplementarySummary <- supplementary_summary10
  checkpoint$SupplementaryGASDistribution <- gas_distribution
  checkpoint$SupplementaryGASLossConcentration <- loss_concentration
  checkpoint$SupplementaryGASLeaveOneOut <- gas_leave_one_out
  checkpoint$SupplementaryCumulativeGASSensitivity <- cumulative_gas
  checkpoint$SupplementaryAdaptiveDistribution <- adaptive_distribution


################################################################################
# 29. FORECAST SUMMARY
################################################################################

  get_gas_improvement <- function(metric, column) {
    a <- gas_improvement_summary[
      gas_improvement_summary$Metric == metric, ,
      drop = FALSE
    ]
    stopifnot(nrow(a) == 1L)
    a[[column]][1L]
  }

  runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

  summary10 <- data.frame(
    Script = "10_DependenceForecasting_Weekly365",
    Completed = TRUE,
    ForecastingRoutes = nrow(route_map),
    UniqueForecastingModels = nrow(model_grid),
    ValidForecastingModels = nrow(forecast_results),
    FailedForecastingModels = 0L,
    UniqueBivariateModels = n_bivariate_unique,
    UniqueMultivariateModels = n_multivariate_unique,
    UniqueStaticModels = sum(model_grid$Type == "Static"),
    UniqueGASModels = sum(model_grid$Type == "GAS"),
    RecoveredModels = length(existing_ids),
    NumericallyRecoveredModels = length(target_ids),
    PrimaryNumericallyRecoveredModels = sum(recovery_audit$PrimarySelected),
    ForecastRouteObservations = sum(route_results$Observations),
    UniqueForecastObservations = nrow(forecast_records),
    ExtractedPairForecastObservations = nrow(pair_forecasts),
    PrimaryBivariateModels = sum(primary_results$Dimension == 2L),
    PrimaryMultivariateModels = sum(primary_results$Dimension == 6L),
    PrimaryStaticModels = sum(primary_results$Type == "Static"),
    PrimaryGASModels = sum(primary_results$Type == "GAS"),
    OriginalModelReconstructions = nrow(reconstruction_audit),
    OriginalReconstructionFailures = sum(!reconstruction_audit$Valid),
    MaximumOriginalLikelihoodError = max(reconstruction_audit$LikelihoodError),
    MaximumOriginalGASStateError = safe_max(reconstruction_audit$MaximumStateError),
    MaximumInitialStateError = safe_max(numerical_audit$InitialStateError),
    MaximumParameterLinkError = safe_max(numerical_audit$MaximumLinkError),
    MaximumRecursionError = safe_max(numerical_audit$MaximumRecursionError),
    MaximumReferenceDensityError = safe_max(numerical_audit$MaximumDensityError),
    TemporalValidationChecks = nrow(temporal_audit),
    TemporalValidationFailures = sum(!temporal_audit$Valid),
    MaximumStatePrefixError = safe_max(temporal_audit$StatePrefixError),
    MaximumParameterPrefixError = safe_max(temporal_audit$ParameterPrefixError),
    MaximumTargetPITStateError = safe_max(temporal_audit$StatePerturbationError),
    MaximumTargetPITParameterError =
      safe_max(temporal_audit$ParameterPerturbationError),
    MaximumJanuaryCopulaLogDensityDifference =
      max(january_differences$MaximumCopulaLogDensityDifference),
    MaximumJanuaryJointLogDensityDifference =
      max(january_differences$MaximumJointLogDensityDifference),
    MinimumMultivariateEigenvalue = safe_min(numerical_audit$MinimumEigenvalue),
    MaximumMultivariateConditionNumber = safe_max(numerical_audit$ConditionNumber),
    AllGASSaturationObservations = sum(gas_excursions$SaturationCount),
    PrimaryGASSaturationObservations = sum(primary_gas_excursions$SaturationCount),
    MaximumAbsoluteGASState = safe_max(gas_excursions$MaximumAbsoluteState),
    MaximumAbsolutePrimaryGASState =
      safe_max(primary_gas_excursions$MaximumAbsoluteState),
    PrimaryGASStatesOutsideInSampleRange =
      sum(primary_gas_excursions$StatesOutsideInSampleRange),
    PrimaryGASParametersOutsideInSampleRange =
      sum(primary_gas_excursions$ParametersOutsideInSampleRange),
    OriginalStateLimit = original_state_limit,
    MaximumRecoveryStateLimit = safe_max(selected_limits),
    MaximumRecoveredAbsoluteState = safe_max(recovery_audit$MaximumAbsoluteState),
    RecoveredOriginalLimitExceedances = sum(recovery_audit$OriginalLimitExceedances),
    MaximumRecoveryScoreError = safe_max(recovery_audit$MaximumScoreError),
    MaximumRecoveryPrefixError = safe_max(prefix_audit$MaximumPrefixStateError),
    MaximumIndependentLimitStateError =
      safe_max(recovery_audit$IndependentStateError),
    RecoveryValidationFailures = sum(!recovery_audit$Valid),
    FiniteTailCalibrationRecords = nrow(tail_summary),
    PrimaryFiniteTailCalibrationRecords = nrow(primary_tail_summary),
    TailProbabilityValidationFailures = sum(!tail_unit_audit$Valid),
    PrimaryGASImprovedCopulaLogScore =
      get_gas_improvement("MeanNegativeCopulaLogScore", "ImprovedModels"),
    PrimaryGASMeanCopulaLogScoreImprovement =
      get_gas_improvement("MeanNegativeCopulaLogScore", "MeanImprovement"),
    PrimaryGASImprovedTailMAE = get_gas_improvement("MeanTailMAE", "ImprovedModels"),
    PrimaryGASImprovedTailBrier =
      get_gas_improvement("MeanTailBrier", "ImprovedModels"),
    PrimaryGASImprovedTailLogLoss =
      get_gas_improvement("MeanTailLogLoss", "ImprovedModels"),
    PrimaryBivariateImprovedLogScore =
      sum(primary_bivariate_multivariate$CopulaLogScoreImprovement > 1e-10),
    PrimaryBivariateMeanLogScoreImprovement =
      mean(primary_bivariate_multivariate$CopulaLogScoreImprovement),
    PrimaryBivariateImprovedTailMAE =
      sum(primary_bivariate_multivariate$MeanTailMAEImprovement > 1e-10),
    PrimaryBivariateImprovedTailBrier =
      sum(primary_bivariate_multivariate$MeanTailBrierImprovement > 1e-10),
    PrimaryBivariateImprovedTailLogLoss =
      sum(primary_bivariate_multivariate$MeanTailLogLossImprovement > 1e-10),
    AdditionalEstimations = 0L,
    CopulaCoefficientsReestimated = FALSE,
    MarginalPITsRecalibrated = FALSE,
    SourceCheckpointsChanged = FALSE,
    OriginalCandidateCheckpointsChanged = FALSE,
    OriginalManifestChanged = FALSE,
    ExPostNumericalRecovery = length(target_ids) > 0L,
    OutOfSampleUsed = TRUE,
    RuntimeSeconds = runtime,
    RuntimeScope = "FullDependenceForecastingFromWeeklyMarginals",
    CheckpointMD5 = NA_character_,
    MarginalWindowDays = 365L,
    MarginalRefitDays = 7L,
    MarginalWeeklyBlocks = nrow(weekly_schedule),
    OldMonthlyCandidatesUsed = 0L,
    SchemeTimingValidationFailures = sum(!scheme_audit$Valid),
    JanuaryEqualityRequired = FALSE,
    PrimaryMarginalScheme = "Fixed",
    AdaptiveMarginalScheme = "Weekly365",
    TemplateManifestMD5 = template_hash,
    MarginalForecastingCheckpointMD5 = source_hashes[["MarginalForecasting"]]
  )


################################################################################
# 30. FINAL CHECKPOINT AND COMPLETION RECORD
################################################################################

################################################################################
# 30.1 Source Checks and Saved Checkpoint
################################################################################

  if (isTRUE(prefix_terminal_patch$Applied)) {
    stopifnot(identical(md5(prefix_patch_path), prefix_terminal_patch$ManifestMD5))
  }

  # Write the final checksum to the completion record after saving the RDS.
  checkpoint$CompletionSummary <- summary10[
    setdiff(names(summary10), "CheckpointMD5")
  ]

  stopifnot(
    identical(setNames(md5(source_paths), names(source_paths)), source_hashes),
    identical(md5(template_path), template_hash),
    identical(md5(manifest_path), manifest_hash),
    !file.exists(checkpoint_path),
    !file.exists(completion)
  )

  save_new_rds(checkpoint, checkpoint_path)
  checkpoint_check <- readRDS(checkpoint_path)

  stopifnot(
    isTRUE(checkpoint_check$DependenceForecastingCompleted),
    isTRUE(checkpoint_check$NumericalValidationCompleted),
    isTRUE(checkpoint_check$TemporalValidationCompleted),
    isTRUE(checkpoint_check$SimulationInputsCompleted),
    identical(checkpoint_check$DriverVersion, driver_version),
    identical(checkpoint_check$ManifestMD5, manifest_hash),
    identical(checkpoint_check$TemplateManifestMD5, template_hash),
    identical(checkpoint_check$SourceMD5, source_hashes),
    identical(checkpoint_check$PrefixTerminalPatch, prefix_terminal_patch),
    all(checkpoint_check$ResumedCandidateIntegrity$Unchanged),
    nrow(checkpoint_check$RouteMap) == nrow(route_map),
    nrow(checkpoint_check$ForecastResults) == nrow(model_grid),
    nrow(checkpoint_check$NumericalRecoveryAudit) == length(target_ids),
    length(checkpoint_check$SimulationInputs$Bivariate) == n_bivariate_unique,
    length(checkpoint_check$SimulationInputs$Multivariate) == n_multivariate_unique,
    validate_dates(checkpoint_check$ForecastDates, forecast_dates)
  )

  rm(checkpoint_check)
  invisible(gc())

################################################################################
# 30.2 Completion Record
################################################################################

  summary10$CheckpointMD5 <- md5(checkpoint_path)
  write_table(summary10, "39_FinalDependenceForecastingSummary")
  save_new_csv(summary10, completion)

  completion_check <- read.csv(completion, stringsAsFactors = FALSE)
  stopifnot(
    isTRUE(completion_check$Completed),
    identical(as.character(completion_check$CheckpointMD5), md5(checkpoint_path))
  )

################################################################################
# 30.3 Printed Summary
################################################################################

  cat("\n============================================================\n")
  cat("FINAL WEEKLY-INPUT DEPENDENCE FORECASTING SUMMARY\n")
  cat("============================================================\n")
  print(summary10, digits = 8, row.names = FALSE)

  cat("\nPrimary GAS versus static comparisons:\n")
  print(gas_improvement_summary, digits = 6, row.names = FALSE)

  cat("\nFixed versus weekly Adaptive marginal/dependence comparisons:\n")
  print(adaptive_summary, digits = 6, row.names = FALSE)

  cat("\nNumerical continuation audit (zero rows is allowed):\n")
  print(recovery_audit, digits = 7, row.names = FALSE)

  cat(
    "\nFinal checkpoint:",
    checkpoint_path,
    "\nCompletion record:",
    completion,
    "\nSource checkpoints and previous monthly results unchanged.",
    "\nCopula coefficients re-estimated: FALSE",
    "\nGAS states reset at weekly refits: FALSE",
    "\nPrimary route remains BIC / Fixed / FinalBIC.",
    "\nWeekly Adaptive routes and simulation inputs are included.",
    "\nScript 10 Weekly365 successfully completed.\n"
  )

  invisible(summary10)
}


################################################################################
# 31. RUN DEPENDENCE FORECASTING
################################################################################

# To load the function without starting a run, set
# options(speciale.script10.define_only = TRUE) before sourcing this file.
# Then call run_dependence_forecasting_weekly(preflight_only = TRUE) to
# check the inputs and in-sample fit before generating the forecasts.
if (!isTRUE(getOption("speciale.script10.define_only", FALSE))) {
  run_dependence_forecasting_weekly()
}
