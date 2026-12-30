################################################################################
# 04 DIRECT SPREAD MODELS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Estimate direct benchmarks for the area-price spread forecasts from
# the copula models. Script 11 uses the fitted models and distributions
# to generate one-day-ahead spread forecasts.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026. All fits and diagnostics in this
# script use the estimation sample only.
#
# Empirical resolution:
# Five local bidding zones (DK1, DK2, NL, BE and FR) and 24 delivery hours.
# Each of the 120 spread series contains 731 daily observations.
#
# Spread definition:
# Local price minus the Germany-Luxembourg (DE) price in EUR/MWh.
#
# Benchmarks:
# Estimate an ARMAX(1,1)-GARCH(1,1) model for each series and retain
# both the standardised Student-t and skewed Student-t fits. Construct
# the historical spread distribution and a mixed distribution that
# combines a logit estimate of price convergence with non-zero spreads.
#
# Daylight saving time:
# Keep adjusted hours in the GARCH series and exclude them from the
# empirical distributions and the logit response sample.
#
# Reproducibility:
# Run from a fresh R session. Numerical solutions can vary by platform
# and solver version. Keep the original checkpoints for the thesis results.
#
# Inputs:
# 02_ProcessedData/electricity_data.rds and spreads_clean.rds
# MarginalEstimationCheckpoint.rds in the Script 02 checkpoint folder
# 06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds
# 07_Logs/03_MarginalDiagnostics_Completed.csv
#
# Outputs:
# 04_Results/04_DirectSpreadModels/Tables/
# 04_Results/04_DirectSpreadModels/Figures/
# 04_Results/04_DirectSpreadModels/SessionInfo.txt
# Fits, Refinement and NestedRefinement in the Script 04 checkpoint folder
# 06_Checkpoints/04_DirectSpreadModels/DirectSpreadCheckpoint.rds
# 06_Checkpoints/04_DirectSpreadModels/PriceConvergenceCheckpoint.rds
# 06_Checkpoints/04_DirectSpreadModels/MixedDistributionFunctions.rds
# 07_Logs/04_DirectSpreadModels_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory and Completed Runs
################################################################################

# Start in the project folder or use the path set by Script 00.
project_root <- normalizePath(
  Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd()),
  winslash = "/", mustWork = TRUE
)

# Check for a completed run before writing any files. Use a separate
# project copy for a full rebuild.
local({
  root <- project_root
  cp <- file.path(root, "06_Checkpoints/04_DirectSpreadModels",
                  "DirectSpreadCheckpoint.rds")
  log <- file.path(root, "07_Logs/04_DirectSpreadModels_Completed.csv")
  if (file.exists(log)) {
    marker <- read.csv(log, stringsAsFactors = FALSE)
    if (isTRUE(marker$Completed) && isTRUE(marker$FinalRefinementCompleted))
      stop("Script 04 is already finalized. Existing outputs have been preserved.")
  }
  if (file.exists(cp)) {
    saved <- readRDS(cp)
    if (isTRUE(saved$FinalRefinementCompleted))
      stop("Finalized Script 04 checkpoint exists. No outputs have been changed.")
  }
})

setwd(project_root)
started <- Sys.time()

################################################################################
# 1.2 Packages and Random Seed
################################################################################

library(rugarch)
library(ggplot2)

base_seed <- 2027L
set.seed(base_seed)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

################################################################################
# 1.3 Bidding Zones and Estimation Sample
################################################################################

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
reference_zone <- "DE"
direct_pairs <- c("DK1-DE", "DK2-DE", "NL-DE", "BE-DE", "FR-DE")
hours <- 1:24

dates <- seq(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
N <- length(dates)

################################################################################
# 1.4 Estimation and Diagnostic Settings
################################################################################

numerical_tolerance <- 1e-6
zero_tolerance <- 1e-8
distributions <- c("std", "sstd")
run_refinement <- TRUE
alpha_test <- 0.05

################################################################################
# 1.5 Project Folders
################################################################################

input_files <- c(
  "02_ProcessedData/electricity_data.rds",
  "02_ProcessedData/spreads_clean.rds"
)
marginal_checkpoint <- file.path(
  "06_Checkpoints",
  "03_MarginalDiagnostics",
  "MarginalDiagnosticsCheckpoint.rds"
)
marginal_completion <- file.path("07_Logs", "03_MarginalDiagnostics_Completed.csv")

out <- "04_Results/04_DirectSpreadModels"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")
cpdir <- "06_Checkpoints/04_DirectSpreadModels"
fit_dir <- file.path(cpdir, "Fits")
refinement_dir <- file.path(cpdir, "Refinement")
log_dir <- "07_Logs"
completion <- file.path(log_dir, "04_DirectSpreadModels_Completed.csv")

for (d in c(tab, fig, cpdir, fit_dir, refinement_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d), file.access(d, 2) == 0)
}

if (file.exists(completion)) {
  stopifnot(file.remove(completion))
}


################################################################################
# 2. PROJECT FILES AND DATA CHECKS
################################################################################

################################################################################
# 2.1 Tables and Figures
################################################################################

announce <- function(x) {
  cat("\n", x, "\n", sep = "")
  flush.console()
}

write_table <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

plot_save <- function(p, nm, w = 11, h = 7) {
  ggsave(file.path(fig, paste0(nm, ".png")), p, width = w, height = h, dpi = 180)
  ggsave(file.path(fig, paste0(nm, ".pdf")), p, width = w, height = h)
}

################################################################################
# 2.2 Checkpoint Files
################################################################################

# Keep the previous checkpoint until the replacement is in place.
atomic_save_rds <- function(object, path) {
  stopifnot(dir.exists(dirname(path)))
  tmp <- tempfile(pattern = "temporary_", tmpdir = dirname(path), fileext = ".rds")
  backup <- paste0(path, ".previous")
  on.exit(
    if (file.exists(tmp)) {
      unlink(tmp)
    },
    add = TRUE
  )
  saveRDS(object, tmp)
  if (file.exists(backup)) {
    if (!file.exists(path)) {
      stopifnot(file.rename(backup, path))
    } else {
      stopifnot(file.remove(backup))
    }
  }
  if (file.exists(path)) {
    stopifnot(file.rename(path, backup))
  }
  if (!file.rename(tmp, path)) {
    if (file.exists(backup)) {
      file.rename(backup, path)
    }
    stop(paste("Checkpoint replacement failed:", path))
  }
  if (file.exists(backup)) {
    unlink(backup)
  }
  invisible(path)
}

read_cached <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

################################################################################
# 2.3 Delivery Dates
################################################################################

validate_dates <- function(observed, expected, label) {
  observed <- unname(as.character(as.Date(observed)))
  expected <- unname(as.character(as.Date(expected)))
  if (
    length(observed) != length(expected) ||
    anyNA(observed) ||
    anyDuplicated(observed) > 0L ||
    !identical(observed, expected)
  ) {
    stop(paste("Chronological alignment failed for:", label))
  }
  invisible(TRUE)
}

################################################################################
# 2.4 Historical Expected Shortfall
################################################################################

# Weight the last observation by the fraction needed to complete the tail.
empirical_es <- function(x, probability) {
  stopifnot(
    length(x) > 0L,
    all(is.finite(x)),
    probability > 0,
    probability < 1
  )
  x <- sort(x, decreasing = TRUE)
  n <- length(x)
  tail_size <- n * probability
  k <- floor(tail_size)
  remainder <- tail_size - k
  total <- if (k > 0L) {
    sum(x[seq_len(k)])
  } else {
    0
  }
  if (remainder > 0) {
    total <- total + remainder * x[k + 1L]
  }
  total / tail_size
}

################################################################################
# 2.5 Input Checksums and Marginal Checkpoints
################################################################################

stopifnot(
  all(file.exists(input_files)),
  file.exists(marginal_checkpoint),
  file.exists(marginal_completion)
)
input_md5 <- unname(tools::md5sum(input_files))
marginal_md5 <- unname(tools::md5sum(marginal_checkpoint))

completion03 <- read.csv(marginal_completion)
stopifnot(
  nrow(completion03) == 1L,
  isTRUE(completion03$Completed),
  identical(as.character(completion03$CheckpointMD5), marginal_md5)
)

marginal_source <- readRDS(marginal_checkpoint)
stopifnot(
  isTRUE(marginal_source$EstimationCompleted),
  isTRUE(marginal_source$PITDiagnosticsCompleted),
  length(marginal_source$SelectedFits) == 144L,
  length(marginal_source$BivariatePIT) == 120L,
  length(marginal_source$CopulaInputs) == 24L
)

source02 <- file.path(
  "06_Checkpoints",
  "02_MarginalModels",
  "Windows_2027_fixed_seed",
  "MarginalEstimationCheckpoint.rds"
)
stopifnot(
  file.exists(source02),
  identical(unname(tools::md5sum(source02)), marginal_source$SourceMD5)
)
original_marginal <- readRDS(source02)
stopifnot(identical(original_marginal$InputMD5, input_md5))

rm(original_marginal, marginal_source)
invisible(gc())

################################################################################
# 2.6 Hourly Prices and Spreads
################################################################################

electricity_data <- readRDS(input_files[1])
spreads_clean <- readRDS(input_files[2])
electricity_data$Date <- as.Date(electricity_data$Date)
spreads_clean$Date <- as.Date(spreads_clean$Date)
electricity_data$PH <- as.integer(sub("^PH", "", as.character(electricity_data$PH)))
spreads_clean$PH <- as.integer(sub("^PH", "", as.character(spreads_clean$PH)))

required_price_columns <- c(
  "Date",
  "PH",
  zones,
  paste0(zones, "_RL"),
  "PostFlowBased",
  "Post15min"
)
required_spread_columns <- c(
  "Date",
  "PH",
  "Pair",
  "Spread",
  "SpreadRaw",
  "Converged",
  "DSTAdjusted",
  "BacktestEligible"
)
stopifnot(
  all(required_price_columns %in% names(electricity_data)),
  all(required_spread_columns %in% names(spreads_clean))
)

direct_prices <- subset(electricity_data, Date >= min(dates) & Date <= max(dates))
direct_spreads <- subset(
  spreads_clean,
  Date >= min(dates) &
    Date <= max(dates) &
    Pair %in% direct_pairs
)
rm(electricity_data, spreads_clean)

stopifnot(
  nrow(direct_prices) == N * 24L,
  nrow(direct_spreads) == N * 120L,
  !anyDuplicated(direct_prices[c("Date", "PH")]),
  !anyDuplicated(direct_spreads[c("Pair", "Date", "PH")]),
  setequal(direct_spreads$Pair, direct_pairs),
  setequal(direct_prices$PH, hours),
  max(direct_prices$Date) == as.Date("2025-12-31"),
  max(direct_spreads$Date) == as.Date("2025-12-31")
)

announce("Checked the input data.")
cat("Estimation dates:", N, "\n")
cat("Price grid observations:", nrow(direct_prices), "\n")
cat("Spread grid observations:", nrow(direct_spreads), "\n")


################################################################################
# 3. AREA-PRICE SPREADS AND HISTORICAL DISTRIBUTIONS
################################################################################

################################################################################
# 3.1 Prices, Spreads and Regressors by Delivery Hour
################################################################################

direct_inputs <- list()
input_audit <- list()

for (pair in direct_pairs) {
  for (h in hours) {
    local <- sub("-DE$", "", pair)
    id <- sprintf("%s_DE_PH%02d", local, h)

    d <- subset(direct_spreads, Pair == pair & PH == h)
    d <- d[order(d$Date), , drop = FALSE]
    e <- subset(direct_prices, PH == h)
    e <- e[match(d$Date, e$Date), , drop = FALSE]

    validate_dates(d$Date, dates, id)
    validate_dates(e$Date, dates, paste(id, "price data"))

    y_raw <- as.numeric(e[[local]] - e$DE)
    stopifnot(
      length(y_raw) == N,
      all(is.finite(y_raw)),
      all(is.finite(d$Spread)),
      all(is.finite(d$SpreadRaw)),
      !anyNA(d$DSTAdjusted),
      !anyNA(d$BacktestEligible),
      max(abs(y_raw - d$SpreadRaw)) <= zero_tolerance
    )

    # Use the zeros recorded by Script 00 after checking the raw spread.
    y <- as.numeric(d$Spread)
    stopifnot(
      max(abs(y - y_raw)) <= zero_tolerance,
      all((y == 0) == as.logical(d$Converged))
    )

    x <- data.frame(Day = as.integer(format(d$Date, "%u")))

    # Monday is the reference day.
    for (j in 2:7) {
      x[[paste0("DOW", j)]] <- as.integer(x$Day == j)
    }
    x$Day <- NULL

    x$AnnualSin <- sin(2 * pi * as.numeric(d$Date) / 365.25)
    x$AnnualCos <- cos(2 * pi * as.numeric(d$Date) / 365.25)
    x$PostFlowBased <- as.numeric(e$PostFlowBased)
    x$Post15min <- as.numeric(e$Post15min)

    # Convert the local minus DE residual load difference from MW to GW.
    x$RL_Diff <- (e[[paste0(local, "_RL")]] - e$DE_RL) / 1000
    X <- as.matrix(x)
    storage.mode(X) <- "double"
    stopifnot(
      nrow(X) == N,
      ncol(X) == 11L,
      all(is.finite(X)),
      qr(cbind(1, X), tol = numerical_tolerance)$rank == ncol(X) + 1L
    )

    # Keep the full daily series for GARCH and flag observed hours separately.
    eligible <- as.logical(d$BacktestEligible) & !as.logical(d$DSTAdjusted)

    direct_inputs[[id]] <- list(
      PairID = id,
      Pair = pair,
      Zone = local,
      ReferenceZone = reference_zone,
      PH = h,
      Date = d$Date,
      Spread = y,
      SpreadRaw = y_raw,
      X = X,
      Eligible = eligible,
      DSTAdjusted = as.logical(d$DSTAdjusted)
    )

    input_audit[[id]] <- data.frame(
      PairID = id,
      Pair = pair,
      PH = h,
      Observations = length(y),
      Eligible = sum(eligible),
      DSTAdjusted = sum(d$DSTAdjusted),
      ZeroSpreads = sum(y[eligible] == 0),
      Regressors = ncol(X),
      RegressorRank = qr(cbind(1, X), tol = numerical_tolerance)$rank
    )
  }
}

input_audit <- do.call(rbind, input_audit)
rownames(input_audit) <- NULL
stopifnot(
  length(direct_inputs) == 120L,
  nrow(input_audit) == 120L,
  all(input_audit$Observations == 731L),
  sum(input_audit$Observations) == 87720L,
  sum(input_audit$Eligible) == 87700L
)
write_table(input_audit, "01_InputAudit")
announce("Prepared 120 spread series.")

################################################################################
# 3.2 Historical Spread Distributions
################################################################################

# Give each eligible observation for a given pair and hour equal weight.
direct_empirical_distributions <- lapply(
  direct_inputs,
  function(d) {
    y <- d$Spread[d$Eligible]
    stopifnot(
      length(y) > 0L,
      all(is.finite(y)),
      any(y != 0)
    )
    list(
      All = sort(y),
      Nonzero = sort(y[y != 0]),
      ZeroFrequency = mean(y == 0),
      Observations = length(y),
      NonzeroObservations = sum(y != 0)
    )
  }
)

empirical_summary <- do.call(
  rbind,
  lapply(
    names(direct_inputs),
    function(id) {
      d <- direct_inputs[[id]]
      e <- direct_empirical_distributions[[id]]
      y <- e$All
      data.frame(
        PairID = id,
        Pair = d$Pair,
        PH = d$PH,
        N = length(y),
        Mean = mean(y),
        SD = sd(y),
        Minimum = min(y),
        Maximum = max(y),
        ZeroCount = sum(y == 0),
        ZeroFrequency = e$ZeroFrequency,
        PositiveCount = sum(y > 0),
        NegativeCount = sum(y < 0),
        Quantile01 = unname(quantile(y, 0.01, type = 1)),
        Quantile05 = unname(quantile(y, 0.05, type = 1)),
        Median = median(y),
        Quantile95 = unname(quantile(y, 0.95, type = 1)),
        Quantile99 = unname(quantile(y, 0.99, type = 1)),
        ES05 = empirical_es(y, 0.05),
        ES01 = empirical_es(y, 0.01)
      )
    }
  )
)
rownames(empirical_summary) <- NULL
write_table(empirical_summary, "02_HistoricalEmpiricalDistributions")
announce("Saved the historical spread summaries.")

################################################################################
# 3.3 Candidate Specifications
################################################################################

# Each of the 120 series enters the grid twice, once per distribution.
candidate_grid <- do.call(
  rbind,
  lapply(
    names(direct_inputs),
    function(id) {
      d <- direct_inputs[[id]]
      data.frame(
        PairID = id,
        Pair = d$Pair,
        PH = d$PH,
        Distribution = distributions,
        p = 1L,
        q = 1L,
        P = 1L,
        Q = 1L,
        stringsAsFactors = FALSE
      )
    }
  )
)
rownames(candidate_grid) <- NULL
candidate_grid$ModelID <- paste(
  candidate_grid$PairID,
  candidate_grid$Distribution,
  sep = "_"
)
stopifnot(
  nrow(candidate_grid) == 240L,
  !anyDuplicated(candidate_grid$ModelID),
  all(table(candidate_grid$PairID) == 2L)
)
write_table(candidate_grid, "03_DirectCandidateGrid")


################################################################################
# 4. DIRECT SPREAD ESTIMATION
################################################################################

################################################################################
# 4.1 Admissibility Conditions
################################################################################

validate_direct_fit <- function(fit, distribution, n) {
  bad <- function(reason) {
    list(
      Valid = FALSE,
      Reason = reason,
      LogLik = NA_real_,
      K = NA_integer_,
      AIC = NA_real_,
      BIC = NA_real_
    )
  }

  if (!inherits(fit, "uGARCHfit")) {
    return(bad("No fitted model"))
  }
  if (!isTRUE(fit@fit$convergence == 0L)) {
    return(bad(paste("Convergence code", fit@fit$convergence)))
  }

  cf <- coef(fit)
  ll <- as.numeric(likelihood(fit))
  sig <- as.numeric(sigma(fit))
  z <- as.numeric(residuals(fit, standardize = TRUE))
  mu <- as.numeric(fitted(fit))

  checks <- c(
    FiniteCoefficients = length(cf) > 0L && all(is.finite(cf)),
    FiniteLikelihood = length(ll) == 1L && is.finite(ll),
    ARStationarity = isTRUE(abs(cf["ar1"]) < 1 - numerical_tolerance),
    MAInvertibility = isTRUE(abs(cf["ma1"]) < 1 - numerical_tolerance),
    PositiveOmega = isTRUE(cf["omega"] > 0),
    NonnegativeARCH = isTRUE(cf["alpha1"] >= 0),
    NonnegativeGARCH = isTRUE(cf["beta1"] >= 0),
    GARCHStationarity = isTRUE(cf["alpha1"] + cf["beta1"] < 1 - numerical_tolerance),
    ValidShape = isTRUE(cf["shape"] > 2),
    ValidSkew = distribution == "std" || isTRUE(cf["skew"] > 0),
    ValidSigma = length(sig) == n && all(is.finite(sig) & sig > 0),
    ValidResiduals = length(z) == n && all(is.finite(z)),
    ValidMean = length(mu) == n && all(is.finite(mu))
  )

  if (!all(checks)) {
    return(bad(paste(names(checks)[!checks], collapse = "; ")))
  }

  k <- length(cf)
  list(
    Valid = TRUE,
    Reason = "Admissible",
    LogLik = ll,
    K = k,
    AIC = -2 * ll + 2 * k,
    BIC = -2 * ll + log(n) * k
  )
}

################################################################################
# 4.2 ARMAX(1,1)-GARCH(1,1) Estimation
################################################################################

attempt_direct_fit <- function(
  d,
  distribution,
  solver,
  start = list(),
  control = list(trace = 0),
  label = "Default",
  seed = base_seed
) {
  set.seed(seed)
  warnings <- character()
  error_message <- ""

  fit <- tryCatch(
    withCallingHandlers({
      spec <- ugarchspec(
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
          external.regressors = d$X
        ),
        distribution.model = distribution,
        start.pars = start
      )
      ugarchfit(
        spec = spec,
        data = d$Spread,
        out.sample = 0,
        solver = solver,
        solver.control = control,
        fit.control = list(
          stationarity = 1,
          scale = 0,
          rec.init = "all"
        )
      )
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      error_message <<- conditionMessage(e)
      NULL
    }
  )

  result <- tryCatch(
    validate_direct_fit(fit, distribution, length(d$Spread)),
    error = function(e) {
      list(
        Valid = FALSE,
        Reason = conditionMessage(e),
        LogLik = NA_real_,
        K = NA_integer_,
        AIC = NA_real_,
        BIC = NA_real_
      )
    }
  )

  if (nzchar(error_message)) {
    result$Reason <- error_message
  }

  result$Fit <- if (result$Valid) {
    fit
  } else {
    NULL
  }
  result$Solver <- solver
  result$Start <- label
  result$Warnings <- paste(unique(warnings), collapse = " | ")
  result
}

summarize_attempts <- function(attempts, key, stage) {
  do.call(
    rbind,
    lapply(
      seq_along(attempts),
      function(i) {
        r <- attempts[[i]]
        data.frame(
          ModelID = key,
          Stage = stage,
          Attempt = i,
          Solver = r$Solver,
          Start = r$Start,
          Valid = r$Valid,
          Reason = r$Reason,
          LogLik = r$LogLik,
          Warnings = r$Warnings,
          stringsAsFactors = FALSE
        )
      }
    )
  )
}

# Try the solvers in order and return the first admissible fit.
direct_fit_candidate <- function(d, distribution, seed) {
  attempts <- list()
  solvers <- c("nlminb", "solnp", "hybrid")
  for (j in seq_along(solvers)) {
    r <- attempt_direct_fit(
      d = d,
      distribution = distribution,
      solver = solvers[j],
      seed = seed + j
    )
    attempts[[j]] <- r
    if (isTRUE(r$Valid)) {
      return(list(Result = r, Attempts = attempts))
    }
  }
  list(Result = attempts[[length(attempts)]], Attempts = attempts)
}

################################################################################
# 4.3 Estimation Manifest
################################################################################

# Record the inputs, software versions and estimation functions for each run.
estimation_manifest <- list(
  InputMD5 = input_md5,
  MarginalMD5 = marginal_md5,
  Dates = as.character(dates),
  CandidateGrid = candidate_grid,
  BaseSeed = base_seed,
  Tolerance = numerical_tolerance,
  ZeroTolerance = zero_tolerance,
  RugarchVersion = as.character(packageVersion("rugarch")),
  RVersion = R.version.string,
  Recipe = lapply(
    list(
      validate_direct_fit,
      attempt_direct_fit,
      direct_fit_candidate,
      summarize_attempts
    ),
    function(f) {
      list(Formals = formals(f), Body = deparse(body(f)))
    }
  )
)

manifest_path <- file.path(cpdir, "DirectEstimationManifest.rds")
if (file.exists(manifest_path)) {
  stopifnot(identical(readRDS(manifest_path), estimation_manifest))
} else {
  # Cached fits require a matching estimation manifest.
  stopifnot(length(list.files(fit_dir, pattern = "\\.rds$")) == 0L)
  atomic_save_rds(estimation_manifest, manifest_path)
}

################################################################################
# 4.4 Estimation by Market Pair and Delivery Hour
################################################################################

direct_results <- setNames(
  vector("list", nrow(candidate_grid)),
  candidate_grid$ModelID
)
baseline_attempt_log <- list()
estimation_start <- Sys.time()

cat("Market pairs:", length(direct_pairs), "\n")
cat("Pair-hour series:", length(direct_inputs), "\n")
cat("Candidate specifications:", nrow(candidate_grid), "\n")
cat("Estimation observations per series:", N, "\n")

for (i in seq_len(nrow(candidate_grid))) {
  row <- candidate_grid[i, , drop = FALSE]
  key <- row$ModelID
  d <- direct_inputs[[row$PairID]]
  dist <- row$Distribution

  signature <- list(
    Input = d,
    Distribution = dist,
    Manifest = estimation_manifest,
    ModelID = key
  )
  path <- file.path(fit_dir, paste0(key, ".rds"))

  old <- read_cached(path)
  recovered <- FALSE
  if (
    !is.null(old) &&
    identical(old$Signature, signature) &&
    isTRUE(old$Result$Valid)
  ) {
    # Recheck the likelihood before reusing a saved fit.
    check <- validate_direct_fit(old$Result$Fit, dist, N)
    recovered <- isTRUE(check$Valid) &&
      isTRUE(abs(check$LogLik - old$Result$LogLik) < 1e-6)
  }
  if (recovered) {
    result <- old$Result
    attempts <- old$Attempts
  } else {
    a <- direct_fit_candidate(d = d, distribution = dist, seed = base_seed + 100L * i)
    result <- a$Result
    attempts <- a$Attempts
    atomic_save_rds(
      list(
        Signature = signature,
        Result = result,
        Attempts = attempts
      ),
      path
    )
  }

  direct_results[[key]] <- result
  baseline_attempt_log[[key]] <- summarize_attempts(attempts, key, "Baseline")

  elapsed <- as.numeric(difftime(Sys.time(), estimation_start, units = "secs"))
  remaining <- elapsed / i * (nrow(candidate_grid) - i)
  status <- if (recovered) {
    "Recovered"
  } else if (result$Valid) {
    "Admissible"
  } else {
    "Requires refinement"
  }

  cat(
    sprintf(
      "%d/%d | %s | %s | BIC: %s | Elapsed: %.1f min | ETA: %.1f min\n",
      i,
      nrow(candidate_grid),
      key,
      status,
      ifelse(is.finite(result$BIC), sprintf("%.3f", result$BIC), "NA"),
      elapsed / 60,
      remaining / 60
    )
  )
  flush.console()
}

baseline_attempt_log <- do.call(rbind, baseline_attempt_log)
write_table(baseline_attempt_log, "04_BaselineOptimizationAttempts")

original_valid <- vapply(
  direct_results,
  function(x) {
    isTRUE(x$Valid)
  },
  logical(1)
)
original_results <- direct_results
failed_rows <- which(!original_valid)

cat("Initial admissible models:", sum(original_valid), "/ 240\n")
cat("Models requiring refinement:", length(failed_rows), "\n")

################################################################################
# 4.5 Alternative Starting Values and Solvers
################################################################################

get_direct_start <- function(fit, distribution) {
  cf <- coef(fit)
  cf <- cf[is.finite(cf)]
  if (distribution == "std") {
    cf <- cf[names(cf) != "skew"]
  } else if (!"skew" %in% names(cf)) {
    cf <- c(cf, skew = 1)
  }
  as.list(cf)
}

refinement_attempt_log <- list()
if (run_refinement && length(failed_rows) > 0L) {
  for (j in seq_along(failed_rows)) {
    i <- failed_rows[j]
    row <- candidate_grid[i, , drop = FALSE]
    key <- row$ModelID
    id <- row$PairID
    dist <- row$Distribution
    d <- direct_inputs[[id]]

    starts <- list(Default = list())

    # Get starting values from the other fit for this pair and hour.
    alternative <- if (dist == "std") {
      "sstd"
    } else {
      "std"
    }
    sibling <- paste(id, alternative, sep = "_")
    if (
      sibling %in% names(original_results) &&
      isTRUE(original_results[[sibling]]$Valid)
    ) {
      starts$AlternativeDistribution <-
        get_direct_start(original_results[[sibling]]$Fit, dist)
    }

    # Use the nearest admissible hour for the same pair and distribution.
    neighbours <- which(
      original_valid &
        candidate_grid$Pair == row$Pair &
        candidate_grid$Distribution == dist
    )
    if (length(neighbours) > 0L) {
      nearest <- neighbours[which.min(abs(candidate_grid$PH[neighbours] - row$PH))]
      nearest_key <- candidate_grid$ModelID[nearest]
      starts$NeighbouringHour <-
        get_direct_start(original_results[[nearest_key]]$Fit, dist)
    }

    signature <- list(
      Input = d,
      Distribution = dist,
      Starts = starts,
      Manifest = estimation_manifest,
      RefinementVersion = 1L
    )
    path <- file.path(refinement_dir, paste0(key, ".rds"))
    cache <- read_cached(path)
    recovered <- FALSE

    if (
      !is.null(cache) &&
      identical(cache$Signature, signature) &&
      isTRUE(cache$Result$Valid)
    ) {
      check <- validate_direct_fit(cache$Result$Fit, dist, N)
      recovered <- isTRUE(check$Valid) &&
        isTRUE(abs(check$LogLik - cache$Result$LogLik) < 1e-6)
    }
    if (recovered) {
      result <- cache$Result
      attempts <- cache$Attempts
    } else {
      attempts <- list()
      attempt_number <- 0L

      for (label in names(starts)) {
        for (solver in c("nlminb", "solnp")) {
          attempt_number <- attempt_number + 1L
          control <- if (solver == "nlminb") {
            list(
              trace = 0,
              iter.max = 2000L,
              eval.max = 4000L
            )
          } else {
            list(trace = 0, outer.iter = 1000L)
          }
          attempts[[attempt_number]] <- attempt_direct_fit(
            d = d,
            distribution = dist,
            solver = solver,
            start = starts[[label]],
            control = control,
            label = label,
            seed = base_seed + 1000L * i + attempt_number
          )
        }
      }

      valid <- vapply(
        attempts,
        function(x) {
          isTRUE(x$Valid)
        },
        logical(1)
      )

      # Use random restarts only if the previous attempts failed.
      if (!any(valid)) {
        attempt_number <- attempt_number + 1L
        seed <- base_seed + 1000L * i + attempt_number
        attempts[[attempt_number]] <- attempt_direct_fit(
          d = d,
          distribution = dist,
          solver = "gosolnp",
          start = list(),
          control = list(
            trace = 0,
            n.restarts = 5L,
            n.sim = 500L,
            parallel = FALSE,
            rseed = seed
          ),
          label = "RandomRestarts",
          seed = seed
        )
      }

      valid <- which(
        vapply(
          attempts,
          function(x) {
            isTRUE(x$Valid)
          },
          logical(1)
        )
      )

      # Keep the highest admissible likelihood for this specification.
      if (length(valid) > 0L) {
        ll <- vapply(attempts[valid], function(x) x$LogLik, numeric(1))
        best <- valid[which.max(ll)]
        result <- attempts[[best]]
      } else {
        result <- attempts[[length(attempts)]]
      }

      atomic_save_rds(
        list(
          Signature = signature,
          Result = result,
          Attempts = attempts
        ),
        path
      )
    }

    direct_results[[key]] <- result
    refinement_attempt_log[[key]] <- summarize_attempts(attempts, key, "Refinement")

    cat(
      sprintf(
        "Refinement %d/%d | %s | Valid: %s | Solver: %s\n",
        j,
        length(failed_rows),
        key,
        result$Valid,
        result$Solver
      )
    )
    flush.console()
  }
}

refinement_attempt_log <- if (length(refinement_attempt_log) > 0L) {
  do.call(rbind, refinement_attempt_log)
} else {
  baseline_attempt_log[FALSE, , drop = FALSE]
}
write_table(refinement_attempt_log, "05_RefinementOptimizationAttempts")

################################################################################
# 4.6 Estimation Results and Unresolved Fits
################################################################################

direct_estimation <- do.call(
  rbind,
  lapply(
    seq_len(nrow(candidate_grid)),
    function(i) {
      row <- candidate_grid[i, , drop = FALSE]
      r <- direct_results[[row$ModelID]]
      data.frame(
        row,
        OriginalValid = original_valid[i],
        Valid = r$Valid,
        RecoveredByRefinement = !original_valid[i] && r$Valid,
        Solver = r$Solver,
        Start = r$Start,
        Reason = r$Reason,
        N = N,
        K = r$K,
        LogLik = r$LogLik,
        AIC = r$AIC,
        BIC = r$BIC,
        stringsAsFactors = FALSE
      )
    }
  )
)
rownames(direct_estimation) <- NULL
direct_fits <- lapply(direct_results, function(x) x$Fit)
write_table(direct_estimation, "06_DirectSpreadEstimation")

unresolved <- subset(direct_estimation, !Valid)
write_table(unresolved, "07_UnresolvedModels")

cat("Initial admissible models:", sum(original_valid), "\n")
cat("Recovered by refinement:", sum(direct_estimation$RecoveredByRefinement), "\n")
cat("Final admissible models:", sum(direct_estimation$Valid), "/ 240\n")
cat("Unresolved models:", nrow(unresolved), "\n")

if (nrow(unresolved) > 0L) {
  print(unresolved)
  stop(
    paste(
      "Some direct spread models remain inadmissible.",
      "Inspect 07_UnresolvedModels.csv.",
      "Completed checkpoints have been retained."
    )
  )
}

for (i in seq_len(nrow(direct_estimation))) {
  row <- direct_estimation[i, , drop = FALSE]
  f <- direct_fits[[row$ModelID]]
  v <- validate_direct_fit(f, row$Distribution, N)
  stopifnot(
    isTRUE(v$Valid),
    abs(v$LogLik - row$LogLik) < 1e-6,
    abs(v$AIC - row$AIC) < 1e-6,
    abs(v$BIC - row$BIC) < 1e-6
  )
}

announce("Checked all 240 direct model fits.")


################################################################################
# 5. MODEL DIAGNOSTICS AND LIKELIHOOD CHECKS
################################################################################

################################################################################
# 5.1 Distribution Choice, Fourth Moments and Residual Tests
################################################################################

# Use the same diagnostics before and after the nested likelihood check.
collect_direct_diagnostics <- function(
  direct_fits, direct_estimation, table_directory
) {
  dir.create(table_directory, recursive = TRUE, showWarnings = FALSE)
  write_table <- function(x, nm) {
    write.csv(x, file.path(table_directory, paste0(nm, ".csv")),
              row.names = FALSE)
  }

  # Report the AIC and BIC preferences and retain both fits.
  distribution_comparison <- do.call(
    rbind,
    lapply(
      names(direct_inputs),
      function(id) {
        d <- subset(direct_estimation, PairID == id)
        t <- d[d$Distribution == "std", , drop = FALSE]
        s <- d[d$Distribution == "sstd", , drop = FALSE]
        stopifnot(nrow(t) == 1L, nrow(s) == 1L)
        data.frame(
          PairID = id,
          Pair = t$Pair,
          PH = t$PH,
          StudentTLogLik = t$LogLik,
          SkewedTLogLik = s$LogLik,
          StudentTAIC = t$AIC,
          SkewedTAIC = s$AIC,
          StudentTBIC = t$BIC,
          SkewedTBIC = s$BIC,
          DeltaBIC_StudentMinusSkewed = t$BIC - s$BIC,
          BICPreferred = if (t$BIC <= s$BIC) {
            "std"
          } else {
            "sstd"
          },
          AICPreferred = if (t$AIC <= s$AIC) {
            "std"
          } else {
            "sstd"
          },
          BothRetained = TRUE
        )
      }
    )
  )
  write_table(distribution_comparison, "08_DistributionComparison")

  distribution_frequency <- as.data.frame(
    table(
      Pair = distribution_comparison$Pair,
      Distribution = distribution_comparison$BICPreferred
    )
  )
  write_table(distribution_frequency, "09_BICDistributionFrequency")

  direct_parameters <- do.call(
    rbind,
    lapply(
      names(direct_fits),
      function(key) {
        f <- direct_fits[[key]]
        cf <- coef(f)
        row <- candidate_grid[match(key, candidate_grid$ModelID), , drop = FALSE]
        robust <- f@fit$robust.matcoef
        se <- pv <- rep(NA_real_, length(cf))
        if (is.matrix(robust) && ncol(robust) >= 4L && !is.null(rownames(robust))) {
          j <- match(names(cf), rownames(robust))
          se <- robust[j, 2]
          pv <- robust[j, 4]
        }

        # Map the external regressors back to their column names.
        terms <- names(cf)
        index <- grepl("^mxreg[0-9]+$", terms)
        terms[index] <- colnames(direct_inputs[[row$PairID]]$X)[
          as.integer(sub("mxreg", "", terms[index]))
        ]
        data.frame(
          ModelID = key,
          PairID = row$PairID,
          Pair = row$Pair,
          PH = row$PH,
          Distribution = row$Distribution,
          Parameter = names(cf),
          Term = terms,
          Estimate = unname(cf),
          RobustSE = se,
          RobustP = pv
        )
      }
    )
  )
  write_table(direct_parameters, "10_DirectModelParameters")

  # Calculate the fourth moment of the standardised innovations.
  fourth_z <- function(distribution, shape, skew = 1) {
    if (shape <= 4) {
      return(Inf)
    }
    if (distribution == "std") {
      return(3 * (shape - 2) / (shape - 4))
    }
    k <- 1:4
    ab <- exp(
      k / 2 * log(shape - 2) +
        lgamma((k + 1) / 2) +
        lgamma((shape - k) / 2) - lgamma(shape / 2) - log(pi) / 2
    )
    r <- ab * (skew^(k + 1) + (-1)^k * skew^(-k - 1)) / (skew + 1 / skew)
    (r[4] - 4 * r[1] * r[3] + 6 * r[1]^2 * r[2] - 3 * r[1]^4) / (r[2] - r[1]^2)^2
  }

  # At unit skewness both Student-t specifications must agree.
  stopifnot(abs(fourth_z("std", 8) - fourth_z("sstd", 8, 1)) < 1e-10)

  # Check whether the GARCH process also has a finite fourth moment.
  direct_stability <- do.call(
    rbind,
    lapply(
      names(direct_fits),
      function(key) {
        f <- direct_fits[[key]]
        cf <- coef(f)
        row <- candidate_grid[match(key, candidate_grid$ModelID), , drop = FALSE]
        a <- unname(cf["alpha1"])
        b <- unname(cf["beta1"])
        w <- unname(cf["omega"])
        shape <- unname(cf["shape"])
        skew <- if (row$Distribution == "sstd") {
          unname(cf["skew"])
        } else {
          1
        }
        k <- fourth_z(row$Distribution, shape, skew)
        condition <- if (is.finite(k)) {
          a^2 * k + 2 * a * b + b^2
        } else {
          NA_real_
        }
        data.frame(
          ModelID = key,
          PairID = row$PairID,
          Pair = row$Pair,
          PH = row$PH,
          Distribution = row$Distribution,
          AR = unname(cf["ar1"]),
          MA = unname(cf["ma1"]),
          Omega = w,
          Alpha = a,
          Beta = b,
          Persistence = a + b,
          UnconditionalVariance = w / (1 - a - b),
          Shape = shape,
          Skew = skew,
          InnovationFourthMoment = k,
          FourthMomentCondition = condition,
          FiniteFourthMoment = is.finite(k) &&
            is.finite(condition) &&
            condition < 1,
          NearPersistenceBoundary = a + b > 0.99
        )
      }
    )
  )
  write_table(direct_stability, "11_DirectModelStability")

  extract_direct <- function(f, d, distribution, key) {
    cf <- coef(f)

    mu <- as.numeric(fitted(f))
    sig <- as.numeric(sigma(f))
    eps <- as.numeric(residuals(f))
    z <- as.numeric(residuals(f, standardize = TRUE))

    # Check the price spread residual and its standardisation.
    stopifnot(
      length(mu) == N,
      length(sig) == N,
      length(eps) == N,
      length(z) == N,
      all(is.finite(c(mu, sig, eps, z))),
      all(sig > 0),
      isTRUE(
        all.equal(d$Spread - mu, eps, tolerance = 1e-7, check.attributes = FALSE)
      ),
      isTRUE(all.equal(eps / sig, z, tolerance = 1e-7, check.attributes = FALSE))
    )

    args <- list(
      distribution = distribution,
      q = z,
      mu = 0,
      sigma = 1,
      shape = unname(cf["shape"])
    )
    if (distribution == "sstd") {
      args$skew <- unname(cf["skew"])
    }

    # Keep the raw PITs for the uniformity test.
    u <- do.call(rugarch::pdist, args)
    stopifnot(
      length(u) == N,
      all(is.finite(u)),
      all(u >= 0 & u <= 1)
    )

    data.frame(
      ModelID = key,
      PairID = d$PairID,
      Pair = d$Pair,
      PH = d$PH,
      Distribution = distribution,
      Date = d$Date,
      Spread = d$Spread,
      ConditionalMean = mu,
      ConditionalSD = sig,
      Residual = eps,
      StandardizedResidual = z,
      PITRaw = u,
      PIT = pmin(1 - 1e-12, pmax(1e-12, u)),
      Eligible = d$Eligible
    )
  }

  direct_residuals <- do.call(
    rbind,
    lapply(
      seq_len(nrow(candidate_grid)),
      function(i) {
        row <- candidate_grid[i, , drop = FALSE]
        extract_direct(
          f = direct_fits[[row$ModelID]],
          d = direct_inputs[[row$PairID]],
          distribution = row$Distribution,
          key = row$ModelID
        )
      }
    )
  )
  rownames(direct_residuals) <- NULL
  stopifnot(nrow(direct_residuals) == 240L * 731L)
  write_table(direct_residuals, "12_DirectResidualsAndPITs")

  lb <- function(x, lag, df = 0) {
    if (lag <= df || length(unique(x)) < 2L) {
      return(NA_real_)
    }
    suppressWarnings(Box.test(x, lag = lag, type = "Ljung-Box", fitdf = df)$p.value)
  }

  arch_lm <- function(z, lag) {
    a <- embed(z^2, lag + 1L)
    f <- lm(a[, 1] ~ a[, -1, drop = FALSE])
    pchisq(nrow(a) * summary(f)$r.squared, lag, lower.tail = FALSE)
  }

  # Interpret asymptotic tests cautiously when fourth moments are infinite.
  direct_diagnostics <- do.call(
    rbind,
    lapply(
      split(direct_residuals, direct_residuals$ModelID),
      function(d) {
        z <- d$StandardizedResidual
        u <- d$PIT
        g <- qnorm(u)
        do.call(
          rbind,
          lapply(
            c(7L, 14L, 21L),
            function(k) {
              data.frame(
                ModelID = d$ModelID[1],
                PairID = d$PairID[1],
                Pair = d$Pair[1],
                PH = d$PH[1],
                Distribution = d$Distribution[1],
                Lag = k,
                MeanLB = lb(z, k, 2L),
                SquaredLB = lb(z^2, k),
                RankAbsLB = lb(rank(abs(z)), k),
                ARCHLM = arch_lm(z, k),
                PITLB = lb(u, k),
                NormalPITLB = lb(g, k),
                NormalPITSquaredLB = lb(g^2, k),
                PITKS = suppressWarnings(
                  ks.test(d$PITRaw[d$Eligible], "punif", exact = FALSE)$p.value
                )
              )
            }
          )
        )
      }
    )
  )

  test_names <- c(
    "MeanLB",
    "SquaredLB",
    "RankAbsLB",
    "ARCHLM",
    "PITLB",
    "NormalPITLB",
    "NormalPITSquaredLB",
    "PITKS"
  )

  # Adjust each test separately by distribution and lag order.
  for (v in test_names) {
    direct_diagnostics[[paste0(v, "Holm")]] <- ave(
      direct_diagnostics[[v]],
      direct_diagnostics$Distribution,
      direct_diagnostics$Lag,
      FUN = function(x) {
        p.adjust(x, method = "holm")
      }
    )
  }
  write_table(direct_diagnostics, "13_DirectDiagnosticTests")

  # Use 14 lags for the main diagnostic summary.
  primary <- subset(direct_diagnostics, Lag == 14L)
  diagnostic_summary <- do.call(
    rbind,
    lapply(
      distributions,
      function(dist) {
        d <- subset(primary, Distribution == dist)
        do.call(
          rbind,
          lapply(
            test_names,
            function(v) {
              raw <- d[[v]]
              adjusted <- d[[paste0(v, "Holm")]]
              data.frame(
                Distribution = dist,
                Test = v,
                Available = sum(is.finite(raw)),
                RawRejections = sum(raw < alpha_test, na.rm = TRUE),
                HolmRejections = sum(adjusted < alpha_test, na.rm = TRUE),
                RawRejectionRate = mean(raw < alpha_test, na.rm = TRUE),
                HolmRejectionRate = mean(adjusted < alpha_test, na.rm = TRUE)
              )
            }
          )
        )
      }
    )
  )
  write_table(diagnostic_summary, "14_DirectDiagnosticSummary")
  announce("Direct spread residual diagnostics completed.")
  list(
    distribution_comparison = distribution_comparison,
    distribution_frequency = distribution_frequency,
    direct_parameters = direct_parameters,
    direct_stability = direct_stability,
    direct_residuals = direct_residuals,
    direct_diagnostics = direct_diagnostics,
    diagnostic_summary = diagnostic_summary,
    test_names = test_names
  )
}

################################################################################
# 5.2 Estimates Before the Nested Likelihood Check
################################################################################

nested_tolerance <- 1e-5
nested_dir <- file.path(cpdir, "NestedRefinement")
original_backup_dir <- file.path(nested_dir, "BeforeNestedRefinement")
original_tables <- file.path(original_backup_dir, "Tables")
dir.create(original_tables, recursive = TRUE, showWarnings = FALSE)

pre_diagnostics <- collect_direct_diagnostics(
  direct_fits, direct_estimation, original_tables
)
list2env(pre_diagnostics, envir = .GlobalEnv)

write.csv(
  direct_estimation,
  file.path(original_tables, "06_DirectSpreadEstimation.csv"),
  row.names = FALSE
)

direct_checkpoint_original <- list(
  Inputs = direct_inputs,
  Empirical = direct_empirical_distributions,
  Fits = direct_fits,
  Estimation = direct_estimation,
  CandidateGrid = candidate_grid,
  DistributionComparison = distribution_comparison,
  Parameters = direct_parameters,
  Stability = direct_stability,
  Diagnostics = direct_diagnostics,
  DiagnosticSummary = diagnostic_summary,
  Residuals = direct_residuals,
  BaselineAttempts = baseline_attempt_log,
  RefinementAttempts = refinement_attempt_log,
  Manifest = estimation_manifest,
  EstimationStart = min(dates),
  EstimationEnd = max(dates),
  ReferenceZone = reference_zone,
  InputMD5 = input_md5,
  BothDistributionsRetained = TRUE,
  EstimationCompleted = TRUE
)

original_snapshot_path <- file.path(original_backup_dir, "DirectSpreadCheckpoint.rds")
atomic_save_rds(direct_checkpoint_original, original_snapshot_path)
direct_md5_before_nested <- unname(tools::md5sum(original_snapshot_path))

################################################################################
# 5.3 Nested Likelihood and Parameter Boundaries
################################################################################

# The skewed Student-t contains the Student-t at unit skewness. The extra
# parameter makes -log(N) the lower bound for BIC(std) minus BIC(sstd).
nested_audit <- distribution_comparison
nested_audit$LogLikDifference <-
  nested_audit$SkewedTLogLik - nested_audit$StudentTLogLik
nested_audit$NestedLikelihoodViolation <-
  nested_audit$LogLikDifference < -nested_tolerance
nested_audit$MinimumTheoreticalDeltaBIC <- -log(N)
nested_audit$BICBoundViolation <-
  nested_audit$DeltaBIC_StudentMinusSkewed < -log(N) - 2 * nested_tolerance

nested_violations <- subset(
  nested_audit,
  NestedLikelihoodViolation | BICBoundViolation
)
nested_violations <- nested_violations[
  order(nested_violations$LogLikDifference), , drop = FALSE
]

write.csv(
  nested_audit,
  file.path(original_tables, "23_NestedLikelihoodAudit.csv"),
  row.names = FALSE
)
write.csv(
  nested_violations,
  file.path(original_tables, "24_NestedLikelihoodViolations.csv"),
  row.names = FALSE
)
print(nested_violations)

pre_boundary_models <- subset(
  direct_stability,
  Shape < 2.11 | Persistence > 0.999 | Skew < 0.05
)
write.csv(
  pre_boundary_models,
  file.path(original_tables, "25_ParameterBoundaryAudit.csv"),
  row.names = FALSE
)

baseline_runtime <- as.numeric(difftime(Sys.time(), started, units = "secs"))


################################################################################
# 6. NESTED LIKELIHOOD REFINEMENT
################################################################################

################################################################################
# 6.1 Series Requiring a Second Fit
################################################################################

nested_tolerance <- 1e-5
nested_dir <- file.path(cpdir, "NestedRefinement")
dir.create(nested_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(nested_dir))

direct_fits_before_nested <- direct_fits
direct_estimation_before_nested <- direct_estimation
nested_targets <- as.character(nested_violations$PairID)
stopifnot(
  !anyDuplicated(nested_targets),
  all(nested_targets %in% names(direct_inputs))
)

cat("Affected pair-hour series:", length(nested_targets), "\n")

################################################################################
# 6.2 Student-t Density and Likelihood at Unit Skewness
################################################################################

verify_nested_distribution <- function(shape) {
  stopifnot(is.finite(shape), shape > 2)

  z <- seq(-15, 15, length.out = 1001L)

  density_std <- rugarch::ddist(
    distribution = "std",
    y = z,
    mu = 0,
    sigma = 1,
    shape = shape
  )
  density_sstd <- rugarch::ddist(
    distribution = "sstd",
    y = z,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = 1
  )

  cdf_std <- rugarch::pdist(
    distribution = "std",
    q = z,
    mu = 0,
    sigma = 1,
    shape = shape
  )
  cdf_sstd <- rugarch::pdist(
    distribution = "sstd",
    q = z,
    mu = 0,
    sigma = 1,
    shape = shape,
    skew = 1
  )

  density_difference <- max(abs(density_std - density_sstd))
  cdf_difference <- max(abs(cdf_std - cdf_sstd))
  list(
    DensityDifference = density_difference,
    CDFDifference = cdf_difference,
    Valid = density_difference < 1e-8 && cdf_difference < 1e-8
  )
}

verify_nested_likelihood <- function(student_fit, d) {
  cf <- coef(student_fit)

  # Fix skewness at one and keep the Student-t coefficients.
  fixed_parameters <- as.list(cf)
  fixed_parameters$skew <- 1

  distribution_check <- verify_nested_distribution(shape = unname(cf["shape"]))
  spec <- ugarchspec(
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
      external.regressors = d$X
    ),
    distribution.model = "sstd",
    fixed.pars = fixed_parameters
  )

  filtered <- ugarchfilter(
    spec = spec,
    data = d$Spread,
    out.sample = 0,
    rec.init = "all"
  )

  ll_student <- as.numeric(likelihood(student_fit))
  ll_nested <- as.numeric(likelihood(filtered))
  difference <- ll_nested - ll_student

  list(
    StudentLogLik = ll_student,
    NestedLogLik = ll_nested,
    Difference = difference,
    DensityDifference = distribution_check$DensityDifference,
    CDFDifference = distribution_check$CDFDifference,
    Valid = distribution_check$Valid && is.finite(difference) &&
      abs(difference) <= nested_tolerance,
    StartingParameters = fixed_parameters
  )
}

################################################################################
# 6.3 Refitting the Skewed Student-t Model
################################################################################

refine_nested_model <- function(d, student_fit, original_skewed_fit, seed) {
  nested_check <- verify_nested_likelihood(student_fit = student_fit, d = d)

  if (!isTRUE(nested_check$Valid)) {
    stop(
      paste(
        "Nested parameterization validation failed for",
        d$PairID,
        "| likelihood difference:",
        nested_check$Difference
      )
    )
  }

  original_start <- as.list(coef(original_skewed_fit))

  # Include the symmetric fit and starting values on either side of one.
  starting_values <- list(
    StudentSymmetric = nested_check$StartingParameters,
    OriginalSkewed = original_start
  )
  starting_values$StudentSkew090 <- nested_check$StartingParameters
  starting_values$StudentSkew090$skew <- 0.90
  starting_values$StudentSkew110 <- nested_check$StartingParameters
  starting_values$StudentSkew110$skew <- 1.10

  solvers <- c("nlminb", "solnp", "hybrid")
  attempts <- list()
  attempt_number <- 0L

  # Keep the original admissible fit among the candidates.
  original_validation <- validate_direct_fit(
    original_skewed_fit,
    distribution = "sstd",
    n = length(d$Spread)
  )
  stopifnot(isTRUE(original_validation$Valid))
  original_validation$Fit <- original_skewed_fit
  original_validation$Solver <- "Original"
  original_validation$Start <- "Original"
  original_validation$Warnings <- ""
  attempts[[1L]] <- original_validation

  for (label in names(starting_values)) {
    for (solver in solvers) {
      attempt_number <- attempt_number + 1L
      control <- switch(
        solver,
        nlminb = list(
          trace = 0,
          iter.max = 3000L,
          eval.max = 6000L
        ),
        solnp = list(
          trace = 0,
          outer.iter = 1500L,
          tol = 1e-8
        ),
        hybrid = list(trace = 0)
      )

      result <- attempt_direct_fit(
        d = d,
        distribution = "sstd",
        solver = solver,
        start = starting_values[[label]],
        control = control,
        label = label,
        seed = seed + attempt_number
      )
      attempts[[length(attempts) + 1L]] <- result

      cat(
        sprintf(
          "%s | Attempt %d | %s | %s | Valid: %s | LL: %s\n",
          d$PairID,
          attempt_number,
          label,
          solver,
          result$Valid,
          ifelse(is.finite(result$LogLik), sprintf("%.6f", result$LogLik), "NA")
        )
      )
      flush.console()
    }
  }

  valid <- which(
    vapply(
      attempts,
      function(x) {
        isTRUE(x$Valid)
      },
      logical(1)
    )
  )
  stopifnot(length(valid) > 0L)
  likelihoods <- vapply(
    attempts[valid],
    function(x) {
      x$LogLik
    },
    numeric(1)
  )

  best_index <- valid[which.max(likelihoods)]
  best <- attempts[[best_index]]

  stopifnot(best$LogLik >= original_validation$LogLik - nested_tolerance)
  nested_satisfied <- best$LogLik >= nested_check$StudentLogLik - nested_tolerance

  list(
    Result = best,
    Attempts = attempts,
    NestedCheck = nested_check,
    NestedSatisfied = nested_satisfied,
    OriginalLogLik = original_validation$LogLik,
    RefinedLogLik = best$LogLik,
    Improvement = best$LogLik - original_validation$LogLik
  )
}

################################################################################
# 6.4 Refits by Market Pair and Delivery Hour
################################################################################

nested_refinement_results <- list()
nested_refinement_audit <- list()
nested_attempt_logs <- list()
nested_started <- Sys.time()

for (i in seq_along(nested_targets)) {
  id <- nested_targets[i]
  std_id <- paste0(id, "_std")
  sstd_id <- paste0(id, "_sstd")

  d <- direct_inputs[[id]]
  student_fit <- direct_fits_before_nested[[std_id]]
  original_skewed_fit <- direct_fits_before_nested[[sstd_id]]
  stopifnot(
    inherits(student_fit, "uGARCHfit"),
    inherits(original_skewed_fit, "uGARCHfit")
  )

  # Reuse a refit only when the data, estimates and optimisation settings agree.
  signature <- list(
    PairID = id,
    SourceInputMD5 = input_md5,
    StudentParameters = coef(student_fit),
    OriginalSkewedParameters = coef(original_skewed_fit),
    StudentLogLik = as.numeric(likelihood(student_fit)),
    OriginalSkewedLogLik = as.numeric(likelihood(original_skewed_fit)),
    Data = d,
    Tolerance = nested_tolerance,
    RugarchVersion = as.character(packageVersion("rugarch")),
    RVersion = R.version.string,
    Recipe = deparse(body(refine_nested_model))
  )

  nested_path <- file.path(nested_dir, paste0(id, ".rds"))
  cache <- read_cached(nested_path)
  recovered <- FALSE
  if (
    !is.null(cache) &&
    identical(cache$Signature, signature) &&
    isTRUE(cache$Refinement$NestedSatisfied)
  ) {
    check <- validate_direct_fit(
      cache$Refinement$Result$Fit,
      distribution = "sstd",
      n = N
    )
    recovered <- isTRUE(check$Valid) &&
      isTRUE(abs(check$LogLik - cache$Refinement$RefinedLogLik) < nested_tolerance) &&
      check$LogLik >= signature$StudentLogLik - nested_tolerance
  }

  if (recovered) {
    refinement <- cache$Refinement
    cat("\nRecovered nested refinement:", id, "\n")
  } else {
    cat("\n============================================================\n")
    cat(sprintf("Nested refinement %d/%d | %s\n", i, length(nested_targets), id))
    cat("============================================================\n")

    refinement <- refine_nested_model(
      d = d,
      student_fit = student_fit,
      original_skewed_fit = original_skewed_fit,
      seed = base_seed + 10000L + 100L * i
    )
    atomic_save_rds(list(Signature = signature, Refinement = refinement), nested_path)
  }

  nested_refinement_results[[id]] <- refinement
  nested_attempt_logs[[id]] <-
    summarize_attempts(refinement$Attempts, sstd_id, "NestedRefinement")

  nested_refinement_audit[[id]] <- data.frame(
    PairID = id,
    ModelID = sstd_id,
    StudentLogLik = refinement$NestedCheck$StudentLogLik,
    FixedSymmetricLogLik = refinement$NestedCheck$NestedLogLik,
    FixedSymmetricDifference = refinement$NestedCheck$Difference,
    OriginalSkewedLogLik = refinement$OriginalLogLik,
    RefinedSkewedLogLik = refinement$RefinedLogLik,
    LogLikImprovement = refinement$Improvement,
    RefinedNestedDifference =
      refinement$RefinedLogLik - refinement$NestedCheck$StudentLogLik,
    NestedSatisfied = refinement$NestedSatisfied,
    Solver = refinement$Result$Solver,
    StartingValues = refinement$Result$Start,
    Recovered = recovered
  )

  cat(
    sprintf(
      "\n%s | Original LL: %.6f | Refined LL: %.6f | Nested condition: %s\n",
      id,
      refinement$OriginalLogLik,
      refinement$RefinedLogLik,
      refinement$NestedSatisfied
    )
  )
  flush.console()
}

################################################################################
# 6.5 Optimisation Attempts and Unresolved Cases
################################################################################

nested_refinement_audit <- do.call(rbind, nested_refinement_audit)
if (is.null(nested_refinement_audit)) {
  nested_refinement_audit <- data.frame(
    PairID = character(), ModelID = character(), StudentLogLik = numeric(),
    FixedSymmetricLogLik = numeric(), FixedSymmetricDifference = numeric(),
    OriginalSkewedLogLik = numeric(), RefinedSkewedLogLik = numeric(),
    LogLikImprovement = numeric(), RefinedNestedDifference = numeric(),
    NestedSatisfied = logical(), Solver = character(), StartingValues = character(),
    Recovered = logical()
  )
}
rownames(nested_refinement_audit) <- NULL

nested_attempt_logs <- do.call(rbind, nested_attempt_logs)
if (is.null(nested_attempt_logs)) {
  nested_attempt_logs <- data.frame(
    ModelID = character(), Stage = character(),
    Attempt = integer(), Solver = character(), Start = character(), Valid = logical(),
    Reason = character(), LogLik = numeric(), Warnings = character()
  )
}
rownames(nested_attempt_logs) <- NULL

write_table(nested_refinement_audit, "26_NestedRefinementAudit")
write_table(nested_attempt_logs, "27_NestedOptimizationAttempts")
unresolved_nested <- subset(nested_refinement_audit, !NestedSatisfied)
write_table(unresolved_nested, "28_UnresolvedNestedViolations")

################################################################################
# 6.6 Proposed Changes to the Fitted Models
################################################################################

proposed_direct_fits <- direct_fits_before_nested
proposed_direct_estimation <- direct_estimation_before_nested

for (id in nested_targets) {
  refinement <- nested_refinement_results[[id]]
  key <- paste0(id, "_sstd")
  if (isTRUE(refinement$NestedSatisfied)) {
    proposed_direct_fits[[key]] <- refinement$Result$Fit
    j <- match(key, proposed_direct_estimation$ModelID)
    stopifnot(!is.na(j))
    proposed_direct_estimation$Solver[j] <- refinement$Result$Solver
    proposed_direct_estimation$Start[j] <- refinement$Result$Start
    proposed_direct_estimation$Reason[j] <- refinement$Result$Reason
    proposed_direct_estimation$LogLik[j] <- refinement$Result$LogLik
    proposed_direct_estimation$K[j] <- refinement$Result$K
    proposed_direct_estimation$AIC[j] <- refinement$Result$AIC
    proposed_direct_estimation$BIC[j] <- refinement$Result$BIC
  }
}

################################################################################
# 6.7 Checks Across All 120 Series
################################################################################

nested_final <- do.call(
  rbind,
  lapply(
    names(direct_inputs),
    function(id) {
      std_id <- paste0(id, "_std")
      sstd_id <- paste0(id, "_sstd")
      t <- proposed_direct_fits[[std_id]]
      s <- proposed_direct_fits[[sstd_id]]
      ll_t <- as.numeric(likelihood(t))
      ll_s <- as.numeric(likelihood(s))
      k_t <- length(coef(t))
      k_s <- length(coef(s))
      stopifnot(k_s == k_t + 1L)
      bic_t <- -2 * ll_t + k_t * log(N)
      bic_s <- -2 * ll_s + k_s * log(N)
      data.frame(
        PairID = id,
        StudentTLogLik = ll_t,
        SkewedTLogLik = ll_s,
        LogLikDifference = ll_s - ll_t,
        StudentTBIC = bic_t,
        SkewedTBIC = bic_s,
        DeltaBIC_StudentMinusSkewed = bic_t - bic_s,
        NestedSatisfied = ll_s >= ll_t - nested_tolerance,
        BICBoundSatisfied = bic_t - bic_s >= -log(N) - 2 * nested_tolerance,
        BICPreferred = if (bic_t <= bic_s) {
          "std"
        } else {
          "sstd"
        }
      )
    }
  )
)
write_table(nested_final, "29_FinalNestedLikelihoodAudit")
remaining_violations <- subset(nested_final, !NestedSatisfied | !BICBoundSatisfied)

stopifnot(
  length(proposed_direct_fits) == 240L,
  nrow(proposed_direct_estimation) == 240L,
  nrow(nested_final) == 120L,
  all(vapply(proposed_direct_fits, inherits, logical(1), "uGARCHfit"))
)

for (i in seq_len(nrow(proposed_direct_estimation))) {
  row <- proposed_direct_estimation[i, , drop = FALSE]
  f <- proposed_direct_fits[[row$ModelID]]
  v <- validate_direct_fit(f, row$Distribution, N)
  stopifnot(
    isTRUE(v$Valid),
    abs(v$LogLik - row$LogLik) < nested_tolerance,
    abs(v$BIC - row$BIC) < nested_tolerance,
    abs(v$AIC - row$AIC) < nested_tolerance
  )
}

################################################################################
# 6.8 Refinement Checkpoint and Summary
################################################################################

nested_checkpoint_path <- file.path(nested_dir, "NestedRefinementCheckpoint.rds")
atomic_save_rds(
  list(
    OriginalFits = direct_fits_before_nested,
    OriginalEstimation = direct_estimation_before_nested,
    ProposedFits = proposed_direct_fits,
    ProposedEstimation = proposed_direct_estimation,
    RefinementAudit = nested_refinement_audit,
    OptimizationAttempts = nested_attempt_logs,
    FinalNestedAudit = nested_final,
    RemainingViolations = remaining_violations,
    InputMD5 = input_md5,
    OriginalDirectCheckpointMD5 = unname(tools::md5sum(original_snapshot_path)),
    AllNestedRestrictionsSatisfied = nrow(remaining_violations) == 0L,
    FinalCheckpointUpdated = FALSE
  ),
  nested_checkpoint_path
)

nested_runtime <- as.numeric(difftime(Sys.time(), nested_started, units = "secs"))
nested_summary <- data.frame(
  OriginalViolations = length(nested_targets),
  ResolvedViolations = sum(nested_refinement_audit$NestedSatisfied),
  RemainingViolations = nrow(remaining_violations),
  TotalModels = length(proposed_direct_fits),
  StudentTPreferredBIC = sum(nested_final$BICPreferred == "std"),
  SkewedTPreferredBIC = sum(nested_final$BICPreferred == "sstd"),
  MinimumDeltaBIC = min(nested_final$DeltaBIC_StudentMinusSkewed),
  TheoreticalMinimumDeltaBIC = -log(N),
  OriginalCheckpointUpdated = FALSE,
  RuntimeSeconds = nested_runtime
)
write_table(nested_summary, "30_NestedRefinementSummary")


################################################################################
# 7. FINAL ESTIMATES AND DIAGNOSTICS
################################################################################

################################################################################
# 7.1 Updated Skewed Student-t Fits
################################################################################

# Verify that every fit outside the refinement set is unchanged.
stopifnot(nrow(remaining_violations) == 0L)
refined_model_ids <- as.character(
  nested_refinement_audit$ModelID[nested_refinement_audit$NestedSatisfied]
)
stopifnot(
  !anyDuplicated(refined_model_ids),
  all(grepl("_sstd$", refined_model_ids)),
  identical(names(proposed_direct_fits), names(direct_fits_before_nested))
)

unchanged_model_ids <- setdiff(names(proposed_direct_fits), refined_model_ids)
stopifnot(all(vapply(
  unchanged_model_ids,
  function(id) identical(direct_fits_before_nested[[id]], proposed_direct_fits[[id]]),
  logical(1)
)))

direct_fits <- proposed_direct_fits
direct_estimation <- proposed_direct_estimation
direct_estimation$NestedRefined <- direct_estimation$ModelID %in% refined_model_ids
direct_estimation$LogLikBeforeNested <- direct_estimation_before_nested$LogLik[
  match(direct_estimation$ModelID, direct_estimation_before_nested$ModelID)
]
direct_estimation$NestedLogLikImprovement <- direct_estimation$LogLik -
  direct_estimation$LogLikBeforeNested

for (id in refined_model_ids) {
  pair_id <- sub("_sstd$", "", id)
  direct_results[[id]] <- nested_refinement_results[[pair_id]]$Result
}

stopifnot(
  all(direct_estimation$Valid),
  all(direct_estimation$NestedLogLikImprovement >= -nested_tolerance),
  all(direct_estimation$NestedLogLikImprovement[!direct_estimation$NestedRefined] == 0)
)
write_table(direct_estimation, "06_DirectSpreadEstimation")

################################################################################
# 7.2 Diagnostics for the Final Fits
################################################################################

if (length(refined_model_ids)) {
  final_diagnostics <- collect_direct_diagnostics(direct_fits, direct_estimation, tab)
} else {
  final_diagnostics <- pre_diagnostics
  for (nm in list.files(
    original_tables,
    pattern = "^(08|09|10|11|12|13|14)_.*[.]csv$",
    full.names = TRUE
  )) {
    stopifnot(file.copy(nm, file.path(tab, basename(nm)), overwrite = TRUE))
  }
}
list2env(final_diagnostics, envir = .GlobalEnv)

################################################################################
# 7.3 Final Nested Likelihood Check
################################################################################

nested_audit_final <- distribution_comparison
nested_audit_final$LogLikDifference <-
  nested_audit_final$SkewedTLogLik - nested_audit_final$StudentTLogLik
nested_audit_final$NestedLikelihoodViolation <-
  nested_audit_final$LogLikDifference < -nested_tolerance
nested_audit_final$MinimumTheoreticalDeltaBIC <- -log(N)
nested_audit_final$BICBoundViolation <-
  nested_audit_final$DeltaBIC_StudentMinusSkewed < -log(N) - 2 * nested_tolerance

nested_violations_final <- subset(
  nested_audit_final,
  NestedLikelihoodViolation | BICBoundViolation
)
stopifnot(
  nrow(nested_audit_final) == 120L,
  nrow(nested_violations_final) == 0L,
  all(distribution_comparison$BothRetained),
  sum(
    distribution_comparison$BICPreferred == "std"
  ) == nested_summary$StudentTPreferredBIC,
  sum(
    distribution_comparison$BICPreferred == "sstd"
  ) == nested_summary$SkewedTPreferredBIC
)
write_table(nested_audit_final, "23_NestedLikelihoodAudit")
write_table(nested_violations_final, "24_NestedLikelihoodViolations")
announce("Checked the nested likelihoods for all 120 series.")

################################################################################
# 7.4 Parameter Boundaries and Fourth Moments
################################################################################

boundary_models_final <- subset(
  direct_stability,
  Shape < 2.11 | Persistence > 0.999 | Skew < 0.05
)
write_table(boundary_models_final, "25_ParameterBoundaryAudit")

boundary_summary_final <- data.frame(
  Models = nrow(direct_stability),
  MaximumPersistence = max(direct_stability$Persistence),
  PersistenceAbove099 = sum(direct_stability$Persistence > 0.99),
  PersistenceAbove0999 = sum(direct_stability$Persistence > 0.999),
  ShapeBelow22 = sum(direct_stability$Shape < 2.2),
  ShapeBelow211 = sum(direct_stability$Shape < 2.11),
  SkewBelow005 = sum(
    direct_stability$Distribution == "sstd" & direct_stability$Skew < 0.05
  ),
  InfiniteInnovationFourthMoment = sum(
    is.infinite(direct_stability$InnovationFourthMoment)
  ),
  FailedGARCHFourthMoment = sum(
    is.finite(direct_stability$InnovationFourthMoment) &
      !direct_stability$FiniteFourthMoment
  ),
  FiniteFourthMoment = sum(direct_stability$FiniteFourthMoment)
)

stopifnot(
  with(
    boundary_summary_final,
    InfiniteInnovationFourthMoment +
      FailedGARCHFourthMoment + FiniteFourthMoment == Models
  )
)
write_table(boundary_summary_final, "31_FinalParameterBoundarySummary")
announce("Saved the parameter boundary checks.")

################################################################################
# 7.5 Diagnostic Rejections Before and After Refinement
################################################################################

diagnostic_summary_before <- direct_checkpoint_original$DiagnosticSummary
diagnostic_summary_after <- diagnostic_summary
diagnostic_refinement_comparison <- merge(
  diagnostic_summary_before,
  diagnostic_summary_after,
  by = c("Distribution", "Test"),
  suffixes = c("Before", "After"),
  sort = FALSE
)

diagnostic_refinement_comparison$RawRejectionChange <-
  diagnostic_refinement_comparison$RawRejectionsAfter -
  diagnostic_refinement_comparison$RawRejectionsBefore
diagnostic_refinement_comparison$HolmRejectionChange <-
  diagnostic_refinement_comparison$HolmRejectionsAfter -
  diagnostic_refinement_comparison$HolmRejectionsBefore
stopifnot(
  nrow(diagnostic_refinement_comparison) == nrow(diagnostic_summary),
  all(
    diagnostic_refinement_comparison$RawRejectionChange[
      diagnostic_refinement_comparison$Distribution == "std"
    ] == 0
  ),
  all(
    diagnostic_refinement_comparison$HolmRejectionChange[
      diagnostic_refinement_comparison$Distribution == "std"
    ] == 0
  )
)

write_table(
  diagnostic_refinement_comparison,
  "32_NumericalRefinementDiagnosticComparison"
)
announce("Compared diagnostics before and after refinement.")


################################################################################
# 8. PRICE CONVERGENCE
################################################################################

################################################################################
# 8.1 Zero Spreads and Lagged Regressors
################################################################################

# Form the one-day lag before excluding adjusted hours from the response.
convergence_training <- do.call(
  rbind,
  lapply(
    direct_inputs,
    function(d) {
      lag_spread <- c(NA_real_, head(d$Spread, -1L))

      data.frame(
        PairID = d$PairID,
        Pair = d$Pair,
        PH = d$PH,
        Date = d$Date,
        Zero = as.integer(d$Spread == 0),
        LagZero = as.integer(lag_spread == 0),
        LagSpread = lag_spread / 100,
        LagAbsSpread = log1p(abs(lag_spread)),
        d$X,
        Eligible = d$Eligible,
        stringsAsFactors = FALSE
      )
    }
  )
)
rownames(convergence_training) <- NULL
stopifnot(
  nrow(convergence_training) == 87720L,
  !anyDuplicated(convergence_training[c("Pair", "PH", "Date")]),
  all(table(convergence_training$Pair, convergence_training$PH) == N)
)

# Drop the first day of each series and the adjusted delivery hours.
convergence_training <- subset(convergence_training, Eligible & !is.na(LagZero))
convergence_training$Hour <- factor(convergence_training$PH, levels = 1:24)
stopifnot(
  nrow(convergence_training) == 87580L,
  min(convergence_training$Date) == as.Date("2024-01-02"),
  max(convergence_training$Date) == as.Date("2025-12-31"),
  all(convergence_training$Zero %in% c(0L, 1L))
)

convergence_sample_summary <- do.call(
  rbind,
  lapply(
    direct_pairs,
    function(pair) {
      d <- subset(convergence_training, Pair == pair)
      data.frame(
        Pair = pair,
        Observations = nrow(d),
        ZeroEvents = sum(d$Zero),
        NonzeroEvents = sum(d$Zero == 0L),
        ZeroFrequency = mean(d$Zero)
      )
    }
  )
)
write_table(convergence_sample_summary, "15_ConvergenceSample")
announce("Prepared the convergence sample.")

################################################################################
# 8.2 Logit Models with Delivery-Hour Effects
################################################################################

# Pool the 24 hours within each pair and estimate a separate logit per pair.
convergence_formula <- Zero ~
  Hour + LagZero + LagSpread + LagAbsSpread + RL_Diff +
  DOW2 + DOW3 + DOW4 + DOW5 + DOW6 + DOW7 +
  AnnualSin + AnnualCos + PostFlowBased + Post15min

stopifnot(all(complete.cases(convergence_training[all.vars(convergence_formula)])))

convergence_fits <- list()
convergence_log <- list()
convergence_probabilities <- list()
convergence_coefficients <- list()
convergence_warnings <- list()

for (i in seq_along(direct_pairs)) {
  pair <- direct_pairs[i]
  d <- subset(convergence_training, Pair == pair)

  X <- model.matrix(convergence_formula, data = d)
  stopifnot(
    length(unique(d$Zero)) == 2L,
    nrow(X) == nrow(d),
    all(is.finite(X)),
    qr(X)$rank == ncol(X)
  )
  notes <- character()

  fit <- withCallingHandlers(
    glm(
      convergence_formula,
      data = d,
      family = binomial(link = "logit"),
      na.action = na.fail,
      control = glm.control(maxit = 100L)
    ),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  pr <- as.numeric(fitted(fit))
  stopifnot(
    isTRUE(fit$converged),
    !isTRUE(fit$boundary),
    all(is.finite(coef(fit))),
    length(pr) == nrow(d),
    all(is.finite(pr) & pr > 0 & pr < 1)
  )

  # Estimate the hourly benchmark on the same observations as the logit.
  empirical_pr <- ave(d$Zero, d$PH, FUN = mean)

  # Bound probabilities away from zero and one for the log scores.
  clip <- function(p) {
    pmin(1 - 1e-12, pmax(1e-12, p))
  }
  p1 <- clip(pr)
  p0 <- clip(empirical_pr)

  brier_logit <- mean((d$Zero - pr)^2)
  brier_empirical <- mean((d$Zero - empirical_pr)^2)
  logscore_logit <- -mean(d$Zero * log(p1) + (1 - d$Zero) * log1p(-p1))
  logscore_empirical <- -mean(d$Zero * log(p0) + (1 - d$Zero) * log1p(-p0))

  convergence_fits[[pair]] <- fit
  convergence_log[[pair]] <- data.frame(
    Pair = pair,
    Observations = nrow(d),
    ZeroEvents = sum(d$Zero),
    ObservedZeroFrequency = mean(d$Zero),
    MeanPredictedProbability = mean(pr),
    MinimumProbability = min(pr),
    MaximumProbability = max(pr),
    Parameters = length(coef(fit)),
    Converged = fit$converged,
    Boundary = fit$boundary,
    LogLik = as.numeric(logLik(fit)),
    AIC = AIC(fit),
    BIC = BIC(fit),
    LogisticBrier = brier_logit,
    EmpiricalBrier = brier_empirical,
    BrierImprovement = brier_empirical - brier_logit,
    LogisticLogScore = logscore_logit,
    EmpiricalLogScore = logscore_empirical,
    LogScoreImprovement = logscore_empirical - logscore_logit
  )

  convergence_probabilities[[pair]] <- data.frame(
    PairID = d$PairID,
    Pair = pair,
    PH = d$PH,
    Date = d$Date,
    ObservedZero = d$Zero,
    LogisticProbability = pr,
    EmpiricalProbability = empirical_pr
  )

  # The GLM standard errors ignore dependence across hours on a given date.
  b <- summary(fit)$coefficients
  convergence_coefficients[[pair]] <- data.frame(
    Pair = pair,
    Term = rownames(b),
    Estimate = b[, 1],
    ConventionalSE = b[, 2],
    ZStatistic = b[, 3],
    ConventionalP = b[, 4],
    OddsRatio = exp(b[, 1]),
    row.names = NULL
  )

  convergence_warnings[[pair]] <- data.frame(
    Pair = pair,
    Warnings = paste(unique(notes), collapse = " | ")
  )

  cat(
    sprintf(
      "Convergence model %d/%d | %s | N: %d | Brier: %.5f\n",
      i,
      length(direct_pairs),
      pair,
      nrow(d),
      brier_logit
    )
  )
  flush.console()
}

################################################################################
# 8.3 Coefficients and Fitted Probabilities
################################################################################

convergence_model_summary <- do.call(rbind, convergence_log)
convergence_fitted_probabilities <- do.call(rbind, convergence_probabilities)
convergence_parameter_summary <- do.call(rbind, convergence_coefficients)
convergence_warning_summary <- do.call(rbind, convergence_warnings)

write_table(convergence_model_summary, "16_ConvergenceModelSummary")
write_table(convergence_fitted_probabilities, "17_ConvergenceFittedProbabilities")
write_table(convergence_parameter_summary, "18_ConvergenceCoefficients")
write_table(convergence_warning_summary, "19_ConvergenceWarnings")

################################################################################
# 8.4 Calibration by Probability Interval
################################################################################

calibration <- do.call(
  rbind,
  lapply(
    split(convergence_fitted_probabilities, convergence_fitted_probabilities$Pair),
    function(d) {
      d$Bin <- cut(
        d$LogisticProbability,
        breaks = seq(0, 1, 0.1),
        include.lowest = TRUE
      )
      do.call(
        rbind,
        lapply(
          split(d, d$Bin, drop = TRUE),
          function(b) {
            data.frame(
              Pair = b$Pair[1],
              Bin = as.character(b$Bin[1]),
              N = nrow(b),
              MeanProbability = mean(b$LogisticProbability),
              ObservedFrequency = mean(b$ObservedZero)
            )
          }
        )
      )
    }
  )
)
write_table(calibration, "20_ConvergenceCalibration")

p <- ggplot(calibration, aes(x = MeanProbability, y = ObservedFrequency)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "grey50") +
  geom_point(aes(size = N), colour = "steelblue") +
  facet_wrap(~ Pair) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw() +
  labs(
    x = "Mean fitted convergence probability",
    y = "Observed convergence frequency",
    size = "Observations"
  )
plot_save(p, "01_ConvergenceCalibration")
announce("Saved the calibration results for price convergence.")


################################################################################
# 9. MIXED SPREAD DISTRIBUTIONS
################################################################################

################################################################################
# 9.1 Historical Non-Zero Spreads
################################################################################

nonzero_distributions <- lapply(direct_empirical_distributions, "[[", "Nonzero")
stopifnot(
  length(nonzero_distributions) == 120L,
  all(
    vapply(
      nonzero_distributions,
      function(x) {
        length(x) > 0L && all(is.finite(x) & x != 0)
      },
      logical(1)
    )
  )
)

################################################################################
# 9.2 Distribution Function and Probability Weights
################################################################################

# Split the remaining probability equally among non-zero observations.
mixed_cdf <- function(s, pi_zero, nonzero) {
  stopifnot(
    length(pi_zero) == 1L,
    is.finite(pi_zero),
    pi_zero >= 0,
    pi_zero <= 1,
    length(nonzero) > 0L,
    all(is.finite(nonzero)),
    all(nonzero != 0)
  )
  F_nonzero <- ecdf(nonzero)
  pi_zero * as.numeric(s >= 0) +
    (1 - pi_zero) * F_nonzero(s)
}

mixed_support <- function(pi_zero, nonzero) {
  stopifnot(
    length(pi_zero) == 1L,
    is.finite(pi_zero),
    pi_zero >= 0,
    pi_zero <= 1,
    length(nonzero) > 0L,
    all(is.finite(nonzero)),
    all(nonzero != 0)
  )

  # Combine the probability weights of repeated non-zero values.
  r <- rle(sort(nonzero))
  values <- c(r$values, 0)
  probabilities <- c((1 - pi_zero) * r$lengths / length(nonzero), pi_zero)
  o <- order(values)
  result <- data.frame(Value = values[o], Probability = probabilities[o])

  result <- subset(result, Probability > 0)
  rownames(result) <- NULL
  stopifnot(abs(sum(result$Probability) - 1) < 1e-10)
  result
}

################################################################################
# 9.3 Quantiles and Expected Shortfall
################################################################################

mixed_quantile <- function(probability, pi_zero, nonzero) {
  stopifnot(all(is.finite(probability)), all(probability >= 0 & probability <= 1))
  support <- mixed_support(pi_zero, nonzero)
  cumulative <- cumsum(support$Probability)

  # Set the final cumulative probability to exactly one.
  cumulative[length(cumulative)] <- 1
  vapply(
    probability,
    function(p) {
      j <- which(cumulative >= p)[1]
      support$Value[j]
    },
    numeric(1)
  )
}

mixed_es <- function(probability, pi_zero, nonzero) {
  stopifnot(
    length(probability) == 1L,
    probability > 0,
    probability < 1
  )
  support <- mixed_support(pi_zero, nonzero)

  support <- support[order(support$Value, decreasing = TRUE), , drop = FALSE]
  previous <- c(0, head(cumsum(support$Probability), -1L))

  # Take only the fraction of the boundary mass needed to fill the tail.
  weights <- pmin(support$Probability, pmax(0, probability - previous))

  stopifnot(abs(sum(weights) - probability) < 1e-10)
  sum(weights * support$Value) / probability
}

################################################################################
# 9.4 Checks at Zero and in the Tails
################################################################################

# Place 60% of the probability at zero and 20% each at -10 and 10.
test_nonzero <- c(-10, 10)
test_pi <- 0.60
stopifnot(
  isTRUE(
    all.equal(
      mixed_cdf(c(-20, -10, -1, 0, 1, 10, 20), test_pi, test_nonzero),
      c(0, 0.2, 0.2, 0.8, 0.8, 1, 1)
    )
  ),
  isTRUE(
    all.equal(
      mixed_quantile(c(0.10, 0.50, 0.90), test_pi, test_nonzero),
      c(-10, 0, 10)
    )
  ),
  isTRUE(all.equal(mixed_es(0.05, test_pi, test_nonzero), 10)),
  isTRUE(all.equal(mixed_es(0.40, test_pi, test_nonzero), 5))
)

stopifnot(
  mixed_quantile(0.95, 1, test_nonzero) == 0,
  mixed_es(0.05, 1, test_nonzero) == 0
)

for (id in names(direct_inputs)) {
  e <- direct_empirical_distributions[[id]]
  p <- e$ZeroFrequency
  q <- c(0.01, 0.05, 0.10)
  es_original <- vapply(
    q,
    function(a) {
      empirical_es(e$All, a)
    },
    numeric(1)
  )
  es_mixed <- vapply(
    q,
    function(a) {
      mixed_es(a, p, e$Nonzero)
    },
    numeric(1)
  )
  stopifnot(isTRUE(all.equal(es_original, es_mixed, tolerance = 1e-8)))
  support <- sort(unique(e$All))
  original_cdf <- ecdf(e$All)
  stopifnot(
    max(abs(original_cdf(support) - mixed_cdf(support, p, e$Nonzero))) < 1e-10
  )
}
announce("Checked the mixed spread distributions.")


################################################################################
# 10. FIGURES AND IN-SAMPLE COMPARISONS
################################################################################

################################################################################
# 10.1 Historical Price Convergence
################################################################################

p <- ggplot(empirical_summary, aes(PH, ZeroFrequency, colour = Pair)) +
  geom_line(linewidth = 0.7) +
  scale_x_continuous(breaks = seq(1, 24, by = 2)) +
  theme_bw() +
  labs(
    x = "Delivery hour",
    y = "Historical zero-spread probability",
    colour = "Market pair"
  )
plot_save(p, "02_HistoricalConvergenceByHour")

################################################################################
# 10.2 GARCH Persistence and Distribution Choice
################################################################################

p <- ggplot(direct_stability, aes(PH, Pair, fill = Persistence)) +
  geom_tile() +
  facet_wrap(~ Distribution) +
  scale_x_continuous(breaks = 1:24) +
  scale_fill_viridis_c(limits = c(0, 1)) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Persistence")
plot_save(p, "03_DirectGARCHPersistence")

p <- ggplot(
  distribution_comparison,
  aes(PH, Pair, fill = DeltaBIC_StudentMinusSkewed)
) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0) +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "BIC improvement\nfrom skewness")
plot_save(p, "04_DirectDistributionComparison")

################################################################################
# 10.3 Historical Spread Volatility
################################################################################

p <- ggplot(empirical_summary, aes(PH, SD, colour = Pair)) +
  geom_line(linewidth = 0.7) +
  scale_x_continuous(breaks = seq(1, 24, by = 2)) +
  theme_bw() +
  labs(
    x = "Delivery hour",
    y = "Spread standard deviation (EUR/MWh)",
    colour = "Market pair"
  )
plot_save(p, "05_HistoricalSpreadVolatility")
announce("Saved the direct spread figures.")

################################################################################
# 10.4 Fourth Moments, Persistence and Skewness
################################################################################

cat("\nFOURTH-MOMENT DECOMPOSITION\n")
cat(
  "Infinite innovation fourth moment:",
  sum(is.infinite(direct_stability$InnovationFourthMoment)),
  "/ 240\n"
)
cat(
  "Finite innovation fourth moment but failed GARCH condition:",
  sum(
    is.finite(direct_stability$InnovationFourthMoment) &
      !direct_stability$FiniteFourthMoment
  ),
  "/ 240\n"
)

cat("\nFOURTH MOMENTS BY DISTRIBUTION\n")
print(table(direct_stability$Distribution, direct_stability$FiniteFourthMoment))
cat("\nFOURTH MOMENTS BY MARKET PAIR\n")
print(table(direct_stability$Pair, direct_stability$FiniteFourthMoment))

cat("\nSTUDENT-T DEGREES OF FREEDOM\n")
print(tapply(direct_stability$Shape, direct_stability$Distribution, summary))
cat("\nGARCH PERSISTENCE\n")
print(tapply(direct_stability$Persistence, direct_stability$Distribution, summary))
cat("\nSKEWED STUDENT-T SKEWNESS\n")
print(summary(direct_stability$Skew[direct_stability$Distribution == "sstd"]))

cat("\nBIC IMPROVEMENT FROM SKEWNESS\n")
print(summary(distribution_comparison$DeltaBIC_StudentMinusSkewed))
cat(
  "Skewed Student-t improves BIC by more than 2:",
  sum(distribution_comparison$DeltaBIC_StudentMinusSkewed > 2),
  "/ 120\n"
)
cat(
  "Skewed Student-t improves BIC by more than 10:",
  sum(distribution_comparison$DeltaBIC_StudentMinusSkewed > 10),
  "/ 120\n"
)

################################################################################
# 10.5 Convergence Scores Relative to Hourly Frequencies
################################################################################

convergence_review <- convergence_model_summary
convergence_review$BrierReductionPct <-
  100 * (1 - convergence_review$LogisticBrier / convergence_review$EmpiricalBrier)
convergence_review$LogScoreReductionPct <-
  100 * (
    1 - convergence_review$LogisticLogScore / convergence_review$EmpiricalLogScore
  )

cat("\nCONVERGENCE MODEL SCORE IMPROVEMENTS\n")
print(convergence_review[c("Pair", "BrierReductionPct", "LogScoreReductionPct")])
write.csv(
  convergence_review,
  file.path(tab, "22_ConvergenceScoreReview.csv"),
  row.names = FALSE
)


################################################################################
# 11. FINAL VALIDATION AND CHECKPOINTS
################################################################################

################################################################################
# 11.1 Model Counts and Source Files
################################################################################

stopifnot(
  length(direct_inputs) == 120L,
  length(direct_empirical_distributions) == 120L,
  nrow(candidate_grid) == 240L,
  nrow(direct_estimation) == 240L,
  all(direct_estimation$Valid),
  length(direct_fits) == 240L,
  all(vapply(direct_fits, inherits, logical(1), "uGARCHfit")),
  !anyDuplicated(direct_estimation$ModelID),
  all(table(direct_estimation$PairID) == 2L),
  nrow(distribution_comparison) == 120L,
  all(distribution_comparison$BothRetained),
  nrow(direct_stability) == 240L,
  nrow(direct_residuals) == 175440L,
  nrow(direct_diagnostics) == 720L
)

stopifnot(
  sum(
    vapply(
      direct_empirical_distributions,
      function(x) {
        length(x$All)
      },
      integer(1)
    )
  ) == 87700L
)

stopifnot(
  length(convergence_fits) == 5L,
  nrow(convergence_model_summary) == 5L,
  all(convergence_model_summary$Converged),
  !any(convergence_model_summary$Boundary),
  nrow(convergence_training) == 87580L,
  sum(convergence_model_summary$Observations) == nrow(convergence_training),
  nrow(convergence_fitted_probabilities) == nrow(convergence_training),
  length(nonzero_distributions) == 120L
)

stopifnot(
  all(
    vapply(
      direct_inputs,
      function(d) {
        identical(as.character(d$Date), as.character(dates))
      },
      logical(1)
    )
  ),
  max(convergence_training$Date) <= as.Date("2025-12-31")
)

stopifnot(
  identical(unname(tools::md5sum(input_files)), input_md5),
  identical(unname(tools::md5sum(marginal_checkpoint)), marginal_md5)
)
announce("Checked the final results and input files.")

################################################################################
# 11.2 Direct Spread Models
################################################################################

direct_checkpoint <- list(
  Inputs = direct_inputs,
  Empirical = direct_empirical_distributions,
  Fits = direct_fits,
  Estimation = direct_estimation,
  CandidateGrid = candidate_grid,
  DistributionComparison = distribution_comparison,
  Parameters = direct_parameters,
  Stability = direct_stability,
  Diagnostics = direct_diagnostics,
  DiagnosticSummary = diagnostic_summary,
  Residuals = direct_residuals,
  BaselineAttempts = baseline_attempt_log,
  RefinementAttempts = refinement_attempt_log,
  Manifest = estimation_manifest,
  EstimationStart = min(dates),
  EstimationEnd = max(dates),
  ReferenceZone = reference_zone,
  InputMD5 = input_md5,
  BothDistributionsRetained = TRUE,
  EstimationCompleted = TRUE
)

direct_checkpoint$NestedRefinementAudit <- nested_refinement_audit
direct_checkpoint$NestedOptimizationAttempts <- nested_attempt_logs
direct_checkpoint$NestedLikelihoodAudit <- nested_audit_final
direct_checkpoint$NestedRefinedModelIDs <- refined_model_ids
direct_checkpoint$NestedLikelihoodValidated <- TRUE
direct_checkpoint$ParameterBoundarySummary <- boundary_summary_final
direct_checkpoint$DiagnosticRefinementComparison <- diagnostic_refinement_comparison
direct_checkpoint$OriginalCheckpointMD5 <- direct_md5_before_nested
direct_checkpoint$NestedRefinementCheckpointMD5 <-
  unname(tools::md5sum(nested_checkpoint_path))
direct_checkpoint$FinalRefinementCompleted <- TRUE

stopifnot(
  nrow(nested_violations_final) == 0L,
  identical(direct_checkpoint$Inputs, direct_checkpoint_original$Inputs),
  identical(direct_checkpoint$Empirical, direct_checkpoint_original$Empirical)
)
direct_checkpoint_path <- file.path(cpdir, "DirectSpreadCheckpoint.rds")
atomic_save_rds(direct_checkpoint, direct_checkpoint_path)

################################################################################
# 11.3 Price Convergence Models
################################################################################

convergence_checkpoint <- list(
  Fits = convergence_fits,
  Formula = convergence_formula,
  Summary = convergence_model_summary,
  Coefficients = convergence_parameter_summary,
  FittedProbabilities = convergence_fitted_probabilities,
  Calibration = calibration,
  NonzeroEmpiricalDistributions = nonzero_distributions,
  HistoricalEmpiricalDistributions = direct_empirical_distributions,
  EstimationStart = min(convergence_training$Date),
  EstimationEnd = max(convergence_training$Date),
  DirectCheckpointMD5 = unname(tools::md5sum(direct_checkpoint_path)),
  InputMD5 = input_md5,
  MixedDistribution = TRUE,
  EstimationCompleted = TRUE
)

convergence_checkpoint_path <- file.path(cpdir, "PriceConvergenceCheckpoint.rds")
atomic_save_rds(convergence_checkpoint, convergence_checkpoint_path)

################################################################################
# 11.4 Mixed Distribution Functions
################################################################################

mixed_functions_path <- file.path(cpdir, "MixedDistributionFunctions.rds")
atomic_save_rds(
  list(
    CDF = mixed_cdf,
    Support = mixed_support,
    Quantile = mixed_quantile,
    ExpectedShortfall = mixed_es,
    EmpiricalExpectedShortfall = empirical_es
  ),
  mixed_functions_path
)

################################################################################
# 11.5 Session Information and Saved Results
################################################################################

capture.output(sessionInfo(), file = file.path(out, "SessionInfo.txt"))

direct_final_check <- readRDS(direct_checkpoint_path)
convergence_final_check <- readRDS(convergence_checkpoint_path)
stopifnot(
  isTRUE(direct_final_check$FinalRefinementCompleted),
  isTRUE(direct_final_check$NestedLikelihoodValidated),
  identical(direct_final_check$Estimation, direct_estimation),
  identical(direct_final_check$DiagnosticSummary, diagnostic_summary),
  length(direct_final_check$Fits) == 240L,
  !any(direct_final_check$NestedLikelihoodAudit$NestedLikelihoodViolation),
  !any(direct_final_check$NestedLikelihoodAudit$BICBoundViolation),
  identical(convergence_final_check$DirectCheckpointMD5,
            unname(tools::md5sum(direct_checkpoint_path))),
  length(convergence_final_check$Fits) == 5L,
  isTRUE(convergence_final_check$EstimationCompleted),
  identical(unname(tools::md5sum(input_files)), input_md5),
  identical(unname(tools::md5sum(marginal_checkpoint)), marginal_md5)
)
announce("Checked the saved checkpoints.")

################################################################################
# 11.6 Completion Record
################################################################################

summary04 <- data.frame(
  Script = "04_DirectSpreadModels",
  Completed = TRUE,
  MarketPairs = length(direct_pairs),
  DeliveryHours = length(hours),
  PairHourSeries = length(direct_inputs),
  EstimationDays = N,
  CandidateModels = nrow(candidate_grid),
  InitialAdmissible = sum(original_valid),
  RefinedModels = sum(direct_estimation$RecoveredByRefinement),
  FinalAdmissible = sum(direct_estimation$Valid),
  UnresolvedModels = sum(!direct_estimation$Valid),
  StudentTModels = sum(direct_estimation$Distribution == "std"),
  SkewedTModels = sum(direct_estimation$Distribution == "sstd"),
  StudentTPreferredBIC = sum(distribution_comparison$BICPreferred == "std"),
  SkewedTPreferredBIC = sum(distribution_comparison$BICPreferred == "sstd"),
  HistoricalDistributions = length(direct_empirical_distributions),
  EligibleSpreadObservations = sum(input_audit$Eligible),
  FiniteFourthMoments = sum(direct_stability$FiniteFourthMoment),
  ConvergenceModels = length(convergence_fits),
  ConvergenceObservations = nrow(convergence_training),
  ObservedConvergenceEvents = sum(convergence_training$Zero),
  MixedDistributions = length(nonzero_distributions),
  OutOfSampleUsed = FALSE,
  MarginalCheckpointChanged = FALSE,
  RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
  DirectCheckpointMD5 = unname(tools::md5sum(direct_checkpoint_path)),
  ConvergenceCheckpointMD5 = unname(tools::md5sum(convergence_checkpoint_path)),
  MixedFunctionsMD5 = unname(tools::md5sum(mixed_functions_path))
)

summary04$OriginalNestedViolations <- length(nested_targets)
summary04$ResolvedNestedViolations <- sum(nested_refinement_audit$NestedSatisfied)
summary04$RemainingNestedViolations <- nrow(nested_violations_final)
summary04$NestedRefinedModels <- length(refined_model_ids)
summary04$MinimumDeltaBIC <- min(distribution_comparison$DeltaBIC_StudentMinusSkewed)
summary04$TheoreticalMinimumDeltaBIC <- -log(N)
summary04$InfiniteInnovationFourthMoments <-
  boundary_summary_final$InfiniteInnovationFourthMoment
summary04$FailedGARCHFourthMoment <- boundary_summary_final$FailedGARCHFourthMoment
summary04$PersistenceAbove099 <- boundary_summary_final$PersistenceAbove099
summary04$PersistenceAbove0999 <- boundary_summary_final$PersistenceAbove0999
summary04$MaximumPersistence <- boundary_summary_final$MaximumPersistence

summary04$OriginalRuntimeSeconds <- baseline_runtime
summary04$NestedRefinementRuntimeSeconds <- nested_summary$RuntimeSeconds
summary04$ReconstructionRuntimeSeconds <- max(
  0, summary04$RuntimeSeconds - baseline_runtime - nested_summary$RuntimeSeconds
)
summary04$NestedLikelihoodValidated <- TRUE
summary04$FinalRefinementCompleted <- TRUE

stopifnot(
  summary04$FinalAdmissible == 240L,
  summary04$UnresolvedModels == 0L,
  summary04$RemainingNestedViolations == 0L,
  summary04$StudentTPreferredBIC + summary04$SkewedTPreferredBIC == 120L
)
write_table(summary04, "21_FinalSummary")
write.csv(summary04, completion, row.names = FALSE)

################################################################################
# 11.7 Estimation Summary
################################################################################

print(table(distribution_comparison$Pair, distribution_comparison$BICPreferred))
print(diagnostic_summary)
print(diagnostic_refinement_comparison)
print(boundary_summary_final)
print(convergence_model_summary)
print(nested_summary)
print(summary04)

cat("\nFinal direct checkpoint:", direct_checkpoint_path, "\n")
cat("Final convergence checkpoint:", convergence_checkpoint_path, "\n")
cat("Pre-nesting snapshot:", original_snapshot_path, "\n")
cat("Completion record:", completion, "\n")
cat("\nScript 04 complete. Proceed to Script 05.\n")
