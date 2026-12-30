################################################################################
# 03 MARGINAL DIAGNOSTICS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Check the marginal price models selected in Script 02 for remaining
# serial dependence, volatility clustering and errors in the fitted tails.
# Construct probability integral transforms (PITs) for copula estimation.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026. All diagnostics and refits in this
# script use the estimation sample only.
#
# Empirical resolution:
# Six bidding zones (DK1, DK2, DE, BE, NL and FR) and 24 delivery hours.
# Each of the 144 hourly price series contains 731 daily observations.
#
# Model comparisons:
# The BIC selections from Script 02 remain fixed. We compare them with
# the AIC selections and test a seventh autoregressive lag for series
# whose absolute lag-7 residual correlation exceeds the screening limit.
#
# Reproducibility:
# Scripts 02 and 03 ran on Windows 11 with R 4.6.1, rugarch 1.5-6,
# Rsolnp 2.0.1 and ggplot2 4.0.3. Keep the full-precision inputs from
# Script 02. Script 05 checks all 144 AIC log likelihoods against the grid.
#
# Copula inputs:
# For each hour, pair each local zone with Germany-Luxembourg (DE) and
# combine the six zones in a separate matrix. Rows follow delivery dates.
#
# Inputs:
# MarginalEstimationCheckpoint.rds in the Script 02 checkpoint folder
# Model_Selection_Results.rds in the results folder recorded by Script 02
# 07_Logs/02_MarginalModels_Completed.csv
# 02_ProcessedData/electricity_data.rds and spreads_clean.rds (checksums)
#
# Outputs:
# 04_Results/03_MarginalDiagnostics/Tables/
# 04_Results/03_MarginalDiagnostics/Figures/
# 04_Results/03_MarginalDiagnostics/SessionInfo.txt
# 06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds
# 06_Checkpoints/03_MarginalDiagnostics/AIC/ and Weekly/
# 07_Logs/03_MarginalDiagnostics_Completed.csv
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

started <- Sys.time()

################################################################################
# 1.2 Packages and Sample
################################################################################

library(rugarch)
library(ggplot2)

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
hours <- 1:24
dates <- seq(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
ids <- as.vector(outer(zones, sprintf("PH%02d", hours), paste, sep = "_"))
N <- length(dates)

################################################################################
# 1.3 Diagnostic Settings
################################################################################

pit_eps <- 1e-12
alpha_test <- 0.05

run_aic <- TRUE
run_weekly <- TRUE

set.seed(2027)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

################################################################################
# 1.4 Project Folders
################################################################################

root <- paste0("06_Checkpoints/02_MarginalModels/", "Windows_2027_fixed_seed")
source_cp <- file.path(root, "MarginalEstimationCheckpoint.rds")
source_log <- "07_Logs/02_MarginalModels_Completed.csv"

out <- "04_Results/03_MarginalDiagnostics"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")
cpdir <- "06_Checkpoints/03_MarginalDiagnostics"

for (d in c(tab, fig, cpdir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d))
}

# Remove the previous completion record before starting a new run.
completion <- "07_Logs/03_MarginalDiagnostics_Completed.csv"
if (file.exists(completion)) {
  stopifnot(file.remove(completion))
}

################################################################################
# 1.5 Table and Figure Exports
################################################################################

write_table <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

plot_save <- function(p, nm, w = 11, h = 7) {
  ggsave(file.path(fig, paste0(nm, ".png")), p, width = w, height = h, dpi = 180)
  ggsave(file.path(fig, paste0(nm, ".pdf")), p, width = w, height = h)
}

announce <- function(x) {
  cat("\n", x, "\n", sep = "")
  flush.console()
}

################################################################################
# 1.6 Delivery Date Checks
################################################################################

# Compare calendar dates independently of their internal storage type.
validate_dates <- function(observed, expected, label) {
  observed <- as.Date(observed)
  expected <- as.Date(expected)

  if (length(observed) != length(expected)) {
    stop(paste("Incorrect number of dates for:", label))
  }
  if (anyNA(observed)) {
    stop(paste("Missing dates detected for:", label))
  }
  if (anyDuplicated(observed) > 0L) {
    stop(paste("Duplicate dates detected for:", label))
  }

  observed_character <- unname(as.character(observed))
  expected_character <- unname(as.character(expected))
  if (!identical(observed_character, expected_character)) {
    mismatch <- which(observed_character != expected_character)
    stop(
      paste0(
        "Chronological alignment failed for: ",
        label,
        ". First mismatch at observation ",
        mismatch[1],
        ". Observed: ",
        observed_character[mismatch[1]],
        ". Expected: ",
        expected_character[mismatch[1]]
      )
    )
  }
  invisible(TRUE)
}


################################################################################
# 2. MARGINAL MODEL INPUTS
################################################################################

################################################################################
# 2.1 Checkpoint from Script 02
################################################################################

stopifnot(file.exists(source_cp), file.exists(source_log))
hash <- unname(tools::md5sum(source_cp))
log02 <- read.csv(source_log)

stopifnot(
  nrow(log02) == 1L,
  isTRUE(log02$Completed),
  identical(as.character(log02$CheckpointMD5), hash)
)

cp <- readRDS(source_cp)
m <- cp$EstimationManifest
fits <- cp$SelectedFits
selected <- cp$SelectedModels
inputs <- m$EstimationInputs

input_files <- c(
  "02_ProcessedData/electricity_data.rds",
  "02_ProcessedData/spreads_clean.rds"
)

stopifnot(
  isTRUE(cp$EstimationCompleted),
  setequal(names(fits), ids),
  setequal(names(inputs), ids),
  nrow(selected) == 144L,
  !anyDuplicated(selected$SeriesID),
  setequal(selected$SeriesID, ids),
  nrow(m$ModelGrid) == 960L,
  all(vapply(fits, inherits, logical(1), "uGARCHfit")),
  identical(unname(tools::md5sum(input_files)), cp$InputMD5),
  identical(as.character(packageVersion("rugarch")), m$RugarchVersion)
)

################################################################################
# 2.2 Series Order and Delivery Dates
################################################################################

fits <- fits[ids]
selected <- selected[match(ids, selected$SeriesID), , drop = FALSE]
inputs <- inputs[ids]

for (id in ids) {
  observed_dates <- inputs[[id]]$InSample$Date
  observed_prices <- inputs[[id]]$InSample$Price
  validate_dates(observed = observed_dates, expected = dates, label = id)
  stopifnot(length(observed_prices) == N, all(is.finite(observed_prices)))
}

################################################################################
# 2.3 Estimation Functions and Settings
################################################################################

# Recover the settings and functions needed to refit individual AIC winners.
e <- new.env(parent = globalenv())
for (nm in names(m$Settings)) {
  assign(nm, m$Settings[[nm]], envir = e)
}

for (
  nm in c(
    "construct_model_spec",
    "minimum_root_modulus",
    "validate_model_fit",
    "estimate_model"
  )
) {
  assign(nm, eval(parse(text = m$Functions[[nm]]), envir = e), envir = e)
}

announce("Checked 144 price series with 731 dates each.")


################################################################################
# 3. MODEL SELECTION AND PARAMETERS
################################################################################

################################################################################
# 3.1 Selected Specifications by Bidding Zone
################################################################################

specs <- cp$ModelSpecifications
stopifnot(nrow(specs) == 144L, setequal(specs$SeriesID, ids))

write_table(selected, "01_SelectedModels")
write_table(specs, "02_ModelSpecifications")

for (v in c("MeanModel", "VarianceModel", "Distribution", "NRegressors")) {
  a <- as.data.frame(table(Zone = specs$Zone, Choice = specs[[v]]))
  write_table(a, paste0("03_Frequency_", v))
}

write_table(
  as.data.frame(table(Zone = selected$Zone, Xset = selected$Xset)),
  "04_RegressorSets"
)
write_table(cp$GridSearchSummary, "05_GridSearchAudit")

################################################################################
# 3.2 Grid Search and BIC Ranking
################################################################################

candidate_path <- file.path(cp$RunDirectory, "Model_Selection_Results.rds")
stopifnot(file.exists(candidate_path))
candidate_hash <- unname(tools::md5sum(candidate_path))
candidates <- readRDS(candidate_path)

stopifnot(
  nrow(candidates) == 138240L,
  !anyDuplicated(candidates[c("SeriesID", "ModelID")]),
  all(table(candidates$SeriesID) == 960L),
  all(candidates$ModelID %in% m$ModelGrid$ModelID)
)

# Reproduce the BIC ranking and the tie-breaking rule from Script 02.
for (id in ids) {
  b <- subset(candidates, SeriesID == id & Valid %in% TRUE & is.finite(BIC))
  b <- b[order(b$BIC, b$K, b$ModelID), , drop = FALSE]
  ss <- selected[match(id, ids), , drop = FALSE]
  stopifnot(
    nrow(b) > 0L,
    as.character(b$ModelID[1]) == as.character(ss$ModelID),
    abs(b$BIC[1] - ss$BIC) < 1e-6
  )
}

failures <- subset(candidates, !Valid %in% TRUE)
write_table(
  as.data.frame(table(Zone = failures$Zone, Status = failures$Status)),
  "05b_FailureReasons"
)

announce("All BIC selections match Script 02.")

################################################################################
# 3.3 Coefficients and Robust Standard Errors
################################################################################

parameters <- do.call(
  rbind,
  lapply(ids, function(id) {
    f <- fits[[id]]
    b <- coef(f)
    r <- f@fit$robust.matcoef
    se <- pv <- rep(NA_real_, length(b))

    # Match the robust standard errors to the coefficient names.
    if (is.matrix(r) && ncol(r) >= 4 && !is.null(rownames(r))) {
      j <- match(names(b), rownames(r))
      se <- r[j, 2]
      pv <- r[j, 4]
    }

    # Replace the mxreg labels with the names used in Script 02.
    terms <- names(b)
    x <- inputs[[id]]$RegressorSets[[as.character(selected$Xset[match(id, ids)])]]
    ix <- grepl("^mxreg[0-9]+$", terms)
    terms[ix] <- x[as.integer(sub("mxreg", "", terms[ix]))]
    data.frame(
      SeriesID = id,
      Parameter = names(b),
      Term = terms,
      Estimate = unname(b),
      RobustSE = se,
      RobustP = pv
    )
  })
)

write_table(parameters, "06_Parameters")


################################################################################
# 4. STABILITY AND FOURTH MOMENTS
################################################################################

################################################################################
# 4.1 Fourth Moment of Standardised Innovations
################################################################################

fourth_z <- function(distribution, shape, skew) {
  if (distribution == "norm") {
    return(3)
  }

  if (shape <= 4) {
    return(Inf)
  }

  if (distribution == "std") {
    return(3 * (shape - 2) / (shape - 4))
  }

  # Use the first four raw moments of the two-piece Student-t distribution.
  k <- 1:4
  ab <- exp(
    k / 2 * log(shape - 2) +
      lgamma((k + 1) / 2) + lgamma((shape - k) / 2) - lgamma(shape / 2) - log(pi) / 2
  )
  r <- ab * (skew^(k + 1) + (-1)^k * skew^(-k - 1)) / (skew + 1 / skew)
  (r[4] - 4 * r[1] * r[3] + 6 * r[1]^2 * r[2] - 3 * r[1]^4) / (r[2] - r[1]^2)^2
}

################################################################################
# 4.2 GARCH Fourth-Moment Condition
################################################################################

# A and B describe the recursion for lagged squared errors and variances.
fourth_radius <- function(a, b, k) {
  if (!is.finite(k)) {
    return(NA_real_)
  }
  p <- length(a)
  q <- length(b)
  A <- B <- matrix(0, p + q, p + q)
  B[1, ] <- A[p + 1, ] <- c(a, b)
  if (p > 1) {
    for (j in 2:p) {
      A[j, j - 1] <- 1
    }
  }
  if (q > 1) {
    for (j in 2:q) {
      A[p + j, p + j - 1] <- 1
    }
  }
  max(
    Mod(
      eigen(
        kronecker(A, A) + kronecker(A, B) + kronecker(B, A) + k * kronecker(B, B),
        only.values = TRUE
      )$values
    )
  )
}

# Check the symmetric Student-t and GARCH(1,1) special cases.
stopifnot(
  abs(fourth_z("sstd", 8, 1) - fourth_z("std", 8, 1)) < 1e-10,
  abs(fourth_radius(0.1, 0.8, 3) - (3 * 0.1^2 + 2 * 0.1 * 0.8 + 0.8^2)) < 1e-10
)

################################################################################
# 4.3 AR and MA Roots, Persistence and Moment Checks
################################################################################

# The root conditions apply to the ARMA errors after accounting for regressors.
stability <- do.call(
  rbind,
  lapply(ids, function(id) {
    f <- fits[[id]]
    s <- selected[match(id, ids), , drop = FALSE]
    b <- coef(f)

    # Check the AR and MA roots and reproduce the saved log likelihood.
    v <- e$validate_model_fit(f, s, N)
    stopifnot(abs(v$LogLikelihood - s$LogLikelihood) < 1e-6)

    a <- b[grepl("^alpha[0-9]+$", names(b))]
    g <- b[grepl("^beta[0-9]+$", names(b))]

    k <- fourth_z(as.character(s$Distribution), unname(b["shape"]), unname(b["skew"]))

    # A finite fourth moment also requires a spectral radius below one.
    r <- fourth_radius(a, g, k)
    data.frame(
      SeriesID = id,
      Zone = s$Zone,
      PH = s$PH,
      ARRoot = v$ARRoot,
      MARoot = v$MARoot,
      Persistence = v$Persistence,
      InnovationFourthMoment = k,
      FourthRadius = r,
      FiniteFourthMoment = is.finite(k) && is.finite(r) && r < 1,
      NearFourthBoundary = is.finite(r) && abs(r - 1) <= 1e-8,
      NearPersistenceBoundary = v$Persistence > 0.99
    )
  })
)

write_table(stability, "07_StabilityAndMoments")
announce("Saved persistence and fourth-moment checks.")


################################################################################
# 5. RESIDUALS AND PROBABILITY INTEGRAL TRANSFORMS
################################################################################

################################################################################
# 5.1 Conditional Means, Volatilities and PITs
################################################################################

# Apply the same transformation to the BIC and AIC fits.
extract <- function(f, id) {
  s <- inputs[[id]]
  y <- s$InSample$Price
  b <- coef(f)

  validate_dates(observed = s$InSample$Date, expected = dates, label = id)

  mu <- as.numeric(fitted(f))
  sig <- as.numeric(sigma(f))
  eps <- as.numeric(residuals(f))
  z <- as.numeric(residuals(f, standardize = TRUE))

  # Check both the price error and its standardisation against the fitted model.
  stopifnot(
    length(y) == N,
    length(z) == N,
    length(mu) == N,
    length(sig) == N,
    length(eps) == N,
    all(is.finite(c(mu, sig, eps, z))),
    all(sig > 0),
    isTRUE(all.equal(y - mu, eps, tolerance = 1e-7, check.attributes = FALSE)),
    isTRUE(all.equal(eps / sig, z, tolerance = 1e-7, check.attributes = FALSE))
  )

  d <- f@model$modeldesc$distribution
  args <- list(
    distribution = d,
    q = z,
    mu = 0,
    sigma = 1
  )
  if (d %in% c("std", "sstd")) {
    args$shape <- unname(b["shape"])
  }
  if (d == "sstd") {
    args$skew <- unname(b["skew"])
  }

  # Evaluate the fitted innovation CDF at each standardised residual.
  u <- do.call(rugarch::pdist, args)
  stopifnot(length(u) == N, all(is.finite(u)), all(u >= 0 & u <= 1))

  # Keep the raw probabilities for tail counts and clip the copula inputs.
  data.frame(
    SeriesID = id,
    Zone = s$Zone,
    PH = s$PH,
    Date = dates,
    Observation = seq_len(N),
    Price = y,
    ConditionalMean = mu,
    ConditionalSD = sig,
    Residual = eps,
    StandardizedResidual = z,
    Distribution = d,
    PITRaw = u,
    PIT = pmin(1 - pit_eps, pmax(pit_eps, u)),
    Clipped = u < pit_eps | u > 1 - pit_eps
  )
}

################################################################################
# 5.2 Residuals and PITs for the BIC Models
################################################################################

res <- lapply(
  ids,
  function(id) {
    extract(fits[[id]], id)
  }
)
names(res) <- ids

marginal_pit <- do.call(rbind, res)
rownames(marginal_pit) <- NULL
write_table(marginal_pit, "08_ResidualsAndPITs")

announce("Saved standardised residuals and PITs.")

################################################################################
# 5.3 Serial Dependence and ARCH Effects
################################################################################

# Adjust the Ljung-Box degrees of freedom for the fitted ARMA terms in the mean.
lb <- function(x, k, df = 0) {
  if (k <= df || length(unique(x)) < 2) {
    return(NA_real_)
  }
  suppressWarnings(Box.test(x, lag = k, type = "Ljung-Box", fitdf = df)$p.value)
}

arch_lm <- function(z, k) {
  a <- embed(z^2, k + 1)
  f <- lm(a[, 1] ~ a[, -1, drop = FALSE])
  pchisq(nrow(a) * summary(f)$r.squared, k, lower.tail = FALSE)
}

acf_at <- function(x, k) {
  as.numeric(acf(x, lag.max = k, plot = FALSE)$acf[k + 1])
}

################################################################################
# 5.4 PIT Uniformity and Serial Dependence
################################################################################

# The Berkowitz test compares an AR(1) fit with independent standard normal scores.
berkowitz <- function(g) {
  y <- g[-1]
  x <- g[-length(g)]
  f <- lm(y ~ x)
  v <- mean(residuals(f)^2)
  if (!is.finite(v) || v <= 0) {
    return(NA_real_)
  }
  lr <- max(
    0,
    2 * (sum(dnorm(y, fitted(f), sqrt(v), log = TRUE)) - sum(dnorm(y, log = TRUE)))
  )
  pchisq(lr, 3, lower.tail = FALSE)
}

# Use the raw PITs for the uniformity test and the clipped PITs for normal scores.
diagnose <- function(d, p, q) {
  z <- d$StandardizedResidual
  u <- d$PIT
  g <- qnorm(u)
  do.call(
    rbind,
    lapply(
      c(7L, 14L, 21L),
      function(k) {
        data.frame(
          SeriesID = d$SeriesID[1],
          Zone = d$Zone[1],
          PH = d$PH[1],
          Lag = k,
          MeanLB = lb(z, k, p + q),
          SquaredLB = lb(z^2, k),
          RankAbsLB = lb(rank(abs(z)), k),
          ARCHLM = arch_lm(z, k),
          PITLB = lb(u, k),
          NormalPITLB = lb(g, k),
          NormalPITSquaredLB = lb(g^2, k),
          PITKS = suppressWarnings(ks.test(d$PITRaw, "punif", exact = FALSE)$p.value),
          Berkowitz = berkowitz(g)
        )
      }
    )
  )
}

################################################################################
# 5.5 Test Results and Holm Adjustment
################################################################################

# The nominal p-values do not account for in-sample model selection.
diagnostics <- do.call(
  rbind,
  lapply(ids, function(id) {
    s <- selected[match(id, ids), , drop = FALSE]
    diagnose(res[[id]], s$p, s$q)
  })
)

test_names <- c(
  "MeanLB",
  "SquaredLB",
  "RankAbsLB",
  "ARCHLM",
  "PITLB",
  "NormalPITLB",
  "NormalPITSquaredLB",
  "PITKS",
  "Berkowitz"
)

# Adjust across the 144 series separately for each test and lag.
for (v in test_names) {
  diagnostics[[paste0(v, "Holm")]] <- ave(
    diagnostics[[v]],
    diagnostics$Lag,
    FUN = function(x) {
      p.adjust(x, method = "holm")
    }
  )
}
write_table(diagnostics, "09_DiagnosticTests")

# The main diagnostic table reports results at 14 daily lags.
primary <- subset(diagnostics, Lag == 14L)
rejections <- do.call(
  rbind,
  lapply(test_names, function(v) {
    raw <- primary[[v]]
    adjusted <- primary[[paste0(v, "Holm")]]
    data.frame(
      Test = v,
      Available = sum(is.finite(raw)),
      RawRejections = sum(raw < alpha_test, na.rm = TRUE),
      HolmRejections = sum(adjusted < alpha_test, na.rm = TRUE),
      RawRejectionRate = mean(raw < alpha_test, na.rm = TRUE),
      HolmRejectionRate = mean(adjusted < alpha_test, na.rm = TRUE)
    )
  })
)

write_table(rejections, "10_DiagnosticRejections")
announce("Diagnostic rejections at 14 lags")
print(rejections)

################################################################################
# 5.6 Weekly Residual Dependence
################################################################################

# Screen the mean at lag 7 using the absolute residual correlation.
# Section 8 refits both specifications for the flagged series.
weekly <- do.call(
  rbind,
  lapply(res, function(d) {
    do.call(
      rbind,
      lapply(1:14, function(k) {
        z <- d$StandardizedResidual
        r <- acf_at(z, k)
        a <- acf_at(rank(abs(z)), k)
        limit <- 1.96 / sqrt(N)
        data.frame(
          SeriesID = d$SeriesID[1],
          Zone = d$Zone[1],
          PH = d$PH[1],
          Lag = k,
          ResidualACF = r,
          AbsoluteResidualACF = acf_at(abs(z), k),
          RankAbsoluteResidualACF = a,
          ScreeningLimit = limit,
          MeanFlag = abs(r) > limit,
          VolatilityFlag = abs(a) > limit
        )
      })
    )
  })
)

write_table(weekly, "11_WeeklyResidualDiagnostics")
weekly7 <- subset(weekly, Lag == 7)

announce("Residual autocorrelation at lag 7")
cat("Flagged weekly mean dynamics:", sum(weekly7$MeanFlag), "/", length(ids), "\n")


################################################################################
# 6. TAIL CALIBRATION AND DIAGNOSTIC FIGURES
################################################################################

################################################################################
# 6.1 Lower and Upper Tail Counts
################################################################################

tails <- do.call(
  rbind,
  lapply(res, function(d) {
    do.call(
      rbind,
      lapply(
        c(0.01, 0.025, 0.05, 0.10),
        function(a) {
          data.frame(
            SeriesID = d$SeriesID[1],
            Zone = d$Zone[1],
            PH = d$PH[1],
            Probability = a,
            Expected = N * a,
            Lower = sum(d$PITRaw <= a),
            Upper = sum(d$PITRaw >= 1 - a)
          )
        }
      )
    )
  })
)

write_table(tails, "12_TailCalibration")

################################################################################
# 6.2 Coverage and Independence Tests
################################################################################

# A zero count contributes zero to the Bernoulli log likelihood.
bern_ll <- function(n0, n1, p) {
  (if (n0 > 0) { n0 * log1p(-p) } else { 0 }) +
    (if (n1 > 0) { n1 * log(p) } else { 0 })
}

tail_test <- function(hit, a) {
  prev <- head(hit, -1)
  cur <- tail(hit, -1)
  n00 <- sum(!prev & !cur)
  n01 <- sum(!prev & cur)
  n10 <- sum(prev & !cur)
  n11 <- sum(prev & cur)
  n <- length(cur)
  p <- mean(cur)

  # Use the same 730 transitions for the three likelihood ratio tests.
  uc <- max(
    0,
    2 * (bern_ll(n00 + n10, n01 + n11, p) - bern_ll(n00 + n10, n01 + n11, a))
  )
  ind <- cc <- NA_real_

  if (n00 + n01 > 0 && n10 + n11 > 0) {
    alt <- bern_ll(n00, n01, n01 / (n00 + n01)) + bern_ll(n10, n11, n11 / (n10 + n11))
    ind <- max(0, 2 * (alt - bern_ll(n00 + n10, n01 + n11, p)))
    cc <- uc + ind
  }

  # Flag small expected cell counts in the transition table.
  expected <- c(
    (n00 + n01) * (1 - p),
    (n00 + n01) * p,
    (n10 + n11) * (1 - p),
    (n10 + n11) * p
  )
  data.frame(
    N = n,
    Hits = sum(cur),
    N00 = n00,
    N01 = n01,
    N10 = n10,
    N11 = n11,
    Sparse = any(expected < 5),
    CoverageP = pchisq(uc, 1, lower.tail = FALSE),
    IndependenceP = pchisq(ind, 1, lower.tail = FALSE),
    ConditionalCoverageP = pchisq(cc, 2, lower.tail = FALSE)
  )
}

tail_tests <- do.call(
  rbind,
  lapply(res, function(d) {
    do.call(
      rbind,
      lapply(
        c(0.01, 0.025, 0.05, 0.10),
        function(a) {
          do.call(
            rbind,
            lapply(
              c("Lower", "Upper"),
              function(side) {
                hit <- if (side == "Lower") {
                  d$PITRaw <= a
                } else {
                  d$PITRaw >= 1 - a
                }
                cbind(
                  data.frame(
                    SeriesID = d$SeriesID[1],
                    Zone = d$Zone[1],
                    PH = d$PH[1],
                    Probability = a,
                    Tail = side
                  ),
                  tail_test(hit, a)
                )
              }
            )
          )
        }
      )
    )
  })
)

# Apply the Holm adjustment separately by test, probability and tail.
for (v in c("CoverageP", "IndependenceP", "ConditionalCoverageP")) {
  tail_tests[[paste0(v, "Holm")]] <- ave(
    tail_tests[[v]],
    tail_tests$Probability,
    tail_tests$Tail,
    FUN = function(x) {
      p.adjust(x, "holm")
    }
  )
}
write_table(tail_tests, "12b_TailDiagnosticTests")

################################################################################
# 6.3 PIT Summary by Bidding Zone and Hour
################################################################################

pitsummary <- do.call(
  rbind,
  lapply(res, function(d) {
    data.frame(
      SeriesID = d$SeriesID[1],
      Zone = d$Zone[1],
      PH = d$PH[1],
      Mean = mean(d$PIT),
      Variance = var(d$PIT),
      Clipped = sum(d$Clipped),
      Min = min(d$PITRaw),
      Max = max(d$PITRaw)
    )
  })
)

write_table(pitsummary, "13_PITSummary")

################################################################################
# 6.4 Hourly PIT Histograms and Normal Q-Q Plots
################################################################################

for (zone in zones) {
  d <- subset(marginal_pit, Zone == zone)

  # Under uniformity the expected count in each of the ten bins is N / 10.
  plot_save(
    ggplot(d, aes(PIT)) +
      geom_histogram(breaks = seq(0, 1, 0.1), color = "white") +
      geom_hline(yintercept = N / 10, linetype = 2) +
      facet_wrap(~ PH, ncol = 6) +
      theme_bw() +
      labs(title = paste(zone, "PIT histograms"), y = "Count"),
    paste0("PIT_", zone)
  )

  d$NormalPIT <- qnorm(d$PIT)

  plot_save(
    ggplot(d, aes(sample = NormalPIT)) +
      stat_qq(size = 0.35) +
      stat_qq_line() +
      facet_wrap(~ PH, ncol = 6) +
      theme_bw() +
      labs(title = paste(zone, "Normal-transformed PIT QQ plots")),
    paste0("QQ_", zone)
  )

  cat("Distributional figures completed:", zone, "\n")
  flush.console()
}

################################################################################
# 6.5 GARCH Persistence and Lag-7 Autocorrelation
################################################################################

plot_save(
  ggplot(stability, aes(PH, Zone, fill = Persistence)) +
    geom_tile() +
    scale_x_continuous(breaks = 1:24) +
    theme_bw(),
  "Persistence"
)

plot_save(
  ggplot(weekly7, aes(PH, Zone, fill = ResidualACF)) +
    geom_tile() +
    scale_fill_gradient2() +
    scale_x_continuous(breaks = 1:24) +
    theme_bw(),
  "Lag7ResidualACF"
)

announce("Saved the diagnostic figures.")


################################################################################
# 7. AIC SENSITIVITY ANALYSIS
################################################################################

################################################################################
# 7.1 AIC Fits by Bidding Zone and Hour
################################################################################

aic_fits <- setNames(vector("list", length(ids)), ids)
aic_audit <- NULL

################################################################################
# 7.2 AIC Selection, Refits and Likelihood Checks
################################################################################

# Use the candidate results from Script 02 to identify the AIC winner for each series.
if (run_aic) {
  announce("Checking AIC selections")

  aic_dir <- file.path(cpdir, "AIC")
  dir.create(aic_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(aic_dir))
  audit <- vector("list", length(ids))

  # Break AIC ties by parameter count and then by model identifier.
  for (i in seq_along(ids)) {
    id <- ids[i]
    b <- subset(candidates, SeriesID == id & Valid %in% TRUE & is.finite(AIC))
    b <- b[order(b$AIC, b$K, b$ModelID), , drop = FALSE]
    stopifnot(nrow(b) > 0)
    winner <- b[1, , drop = FALSE]
    same <- as.character(winner$ModelID) == as.character(selected$ModelID[i])

    path <- file.path(aic_dir, paste0(id, ".rds"))
    key <- list(
      SourceMD5 = hash,
      CandidateMD5 = candidate_hash,
      ModelID = as.character(winner$ModelID),
      R = R.version.string,
      Rugarch = m$RugarchVersion
    )

    # A common winner can use the original BIC fit.
    if (same) {
      fit <- fits[[id]]
      status <- "Reused BIC fit"
    } else {
      cached <- if (file.exists(path)) {
        tryCatch(
          readRDS(path),
          error = function(e) NULL
        )
      } else {
        NULL
      }
      if (
        !is.null(cached) &&
        identical(cached$Key, key) &&
        inherits(cached$Fit, "uGARCHfit")
      ) {
        fit <- cached$Fit
        status <- "Recovered AIC refit"
      } else {
        # Give each refit a seed tied to its position in the full list of series.
        set.seed(2027L + i, kind = "L'Ecuyer-CMRG")
        candidate <- m$ModelGrid[
          match(winner$ModelID, m$ModelGrid$ModelID), , drop = FALSE
        ]
        stopifnot(nrow(candidate) == 1L, !is.na(candidate$ModelID))
        r <- e$estimate_model(candidate, inputs[[id]])
        fit <- if (isTRUE(r$Valid)) {
          r$Fit
        } else {
          NULL
        }
        status <- if (is.null(fit)) {
          as.character(r$Status)
        } else {
          "Refitted AIC winner"
        }

        if (!is.null(fit)) {
          saveRDS(list(Key = key, Fit = fit), path)
        }
      }
    }

    # Keep the series name even when the refit failed.
    aic_fits[id] <- list(fit)
    ll <- if (is.null(fit)) {
      NA_real_
    } else {
      as.numeric(likelihood(fit))
    }

    # Compare the refit with the original likelihood before rounding.
    audit[[i]] <- data.frame(
      SeriesID = id,
      ModelID = winner$ModelID,
      SameAsBIC = same,
      Available = !is.null(fit),
      Status = status,
      OriginalLogLik = winner$LogLikelihood,
      RefitLogLik = ll,
      LogLikDifference = ll - winner$LogLikelihood,
      MatchesOriginalLikelihood =
        is.finite(ll) && abs(ll - winner$LogLikelihood) < 1e-5
    )

    cat(sprintf("AIC %d/%d | %s | %s\n", i, length(ids), id, status))
    flush.console()
  }

  aic_audit <- do.call(rbind, audit)
  write_table(aic_audit, "14_AICRefitAudit")
  announce("Saved the AIC refit comparison.")
}


################################################################################
# 8. WEEKLY RESIDUAL DEPENDENCE AND ROBUSTNESS
################################################################################

################################################################################
# 8.1 Root Checks and Numerical Tolerance
################################################################################

weekly_tol <- 1e-6

weekly_root <- function(x) {
  while (length(x) > 1L && tail(x, 1) == 0) {
    x <- head(x, -1)
  }
  if (length(x) == 1L) {
    return(Inf)
  }
  min(Mod(polyroot(x)))
}

################################################################################
# 8.2 Restricted and Extended Specifications
################################################################################

# Use the same seven AR lags in both specifications. Fix the lag-7
# coefficient at zero in the restricted model and estimate it in the extension.
weekly_fit_model <- function(y, X, s, initial, fixed, seed) {
  start <- as.list(initial[is.finite(initial)])
  start <- start[setdiff(names(start), names(fixed))]
  extra_free <- !("ar7" %in% names(fixed))
  if (extra_free && !"ar7" %in% names(start)) {
    start$ar7 <- 0
  }

  # Count the intercept, variance constant and all free coefficients.
  nx <- if (is.null(X)) {
    0L
  } else {
    ncol(X)
  }
  expected_k <- as.integer(s$p + s$q + s$P + s$Q + 2L + nx)
  expected_k <- expected_k +
    switch(as.character(s$Distribution), norm = 0L, std = 1L, sstd = 2L)
  expected_k <- expected_k + as.integer(extra_free)
  attempts <- list()
  best <- NULL

  # Try the solvers in order until one produces an admissible fit.
  for (solver in c("nlminb", "solnp", "hybrid")) {
    set.seed(seed + match(solver, c("nlminb", "solnp", "hybrid")))
    notes <- character()
    error <- ""

    fit <- tryCatch(
      withCallingHandlers({
        spec <- rugarch::ugarchspec(
          variance.model = list(
            model = "sGARCH",
            garchOrder = c(as.integer(s$P), as.integer(s$Q)),
            variance.targeting = FALSE
          ),
          mean.model = list(
            armaOrder = c(7L, as.integer(s$q)),
            include.mean = TRUE,
            arfima = FALSE,
            archm = FALSE,
            external.regressors = X
          ),
          distribution.model = as.character(s$Distribution),
          fixed.pars = fixed,
          start.pars = start
        )
        rugarch::ugarchfit(
          spec,
          data = y,
          solver = solver,
          solver.control = list(trace = 0),
          fit.control = list(
            stationarity = 1,
            fixed.se = 0,
            scale = 0,
            rec.init = "all"
          )
        )
      }, warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        error <<- conditionMessage(e)
        NULL
      }
    )

    # Check the fitted coefficients against the restrictions imposed above.
    reason <- tryCatch({
      stopifnot(!is.null(fit), inherits(fit, "uGARCHfit"), fit@fit$convergence == 0)
      cf <- coef(fit)
      stopifnot(
        all(is.finite(cf)),
        all(names(fixed) %in% names(cf)),
        all(cf[names(fixed)] == 0),
        length(setdiff(names(cf), names(fixed))) == expected_k
      )

      ar <- cf[paste0("ar", 1:7)]
      ma <- if (s$q > 0) {
        cf[paste0("ma", seq_len(s$q))]
      } else {
        numeric()
      }

      a <- cf[paste0("alpha", seq_len(s$P))]
      b <- cf[paste0("beta", seq_len(s$Q))]

      ll <- as.numeric(rugarch::likelihood(fit))
      z <- as.numeric(residuals(fit, standardize = TRUE))
      sig <- as.numeric(sigma(fit))

      stopifnot(
        all(is.finite(c(ar, ma, a, b))),
        weekly_root(c(1, -ar)) > 1 + weekly_tol,
        weekly_root(c(1, ma)) > 1 + weekly_tol,
        cf["omega"] > 0,
        all(a >= 0),
        all(b >= 0),
        sum(a, b) < 1 - weekly_tol,
        length(ll) == 1L,
        is.finite(ll),
        length(z) == length(y),
        all(is.finite(z)),
        sd(z) > 0,
        length(sig) == length(y),
        all(is.finite(sig) & sig > 0)
      )

      if (s$Distribution %in% c("std", "sstd")) {
        stopifnot(cf["shape"] > 2)
      }
      if (s$Distribution == "sstd") {
        stopifnot(cf["skew"] > 0)
      }
      "Admissible"
    }, error = function(e) {
      conditionMessage(e)
    })
    valid <- identical(reason, "Admissible")

    attempts[[solver]] <- data.frame(
      Solver = solver,
      Valid = valid,
      LogLik = if (valid) ll else NA_real_,
      Reason = reason,
      Warnings = paste(unique(notes), collapse = " | ")
    )

    # Retain the first admissible solution.
    if (valid) {
      best <- list(
        Fit = fit,
        Valid = TRUE,
        Solver = solver,
        LogLik = ll,
        K = expected_k,
        BIC = -2 * ll + expected_k * log(length(y)),
        AR7 = unname(cf["ar7"]),
        Persistence = sum(a, b),
        Lag7ACF = as.numeric(acf(z, lag.max = 7, plot = FALSE)$acf[8])
      )
      break
    }
  }

  if (is.null(best)) {
    best <- list(
      Fit = NULL,
      Valid = FALSE,
      Solver = NA_character_,
      LogLik = NA_real_,
      K = expected_k,
      BIC = NA_real_,
      AR7 = NA_real_,
      Persistence = NA_real_,
      Lag7ACF = NA_real_
    )
  }
  best$Attempts <- do.call(rbind, attempts)
  best
}

################################################################################
# 8.3 Matched Refits for Flagged Series
################################################################################

weekly_targets <- as.character(weekly7$SeriesID[weekly7$MeanFlag])
write_table(subset(weekly7, MeanFlag), "15_WeeklyRefitTargets")
weekly_results <- list()

if (run_weekly) {
  announce("Checking the seventh autoregressive lag")
  cat("Weekly estimation targets:", length(weekly_targets), "\n")

  weekly_dir <- file.path(cpdir, "Weekly")
  dir.create(weekly_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(weekly_dir))

  for (i in seq_along(weekly_targets)) {
    id <- weekly_targets[i]
    s <- selected[match(id, ids), , drop = FALSE]
    input <- inputs[[id]]

    # The restricted and extended models use the same dates.
    keep <- 8:N
    y <- input$InSample$Price[keep]

    validate_dates(
      observed = input$InSample$Date[keep],
      expected = dates[keep],
      label = paste(id, "weekly robustness")
    )

    regs <- input$RegressorSets[[as.character(s$Xset)]]
    X <- if (length(regs)) {
      as.matrix(input$InSample[keep, regs, drop = FALSE])
    } else {
      NULL
    }

    if (!is.null(X)) {
      storage.mode(X) <- "double"
      stopifnot(qr(cbind(1, X))$rank == ncol(X) + 1L)
    }

    # Fix all AR terms above the original order at zero in the restricted model.
    fixed <- as.list(setNames(rep(0, 7L - s$p), paste0("ar", seq.int(s$p + 1L, 7L))))

    # The cache key includes the function body and the estimation dates.
    path_w <- file.path(weekly_dir, paste0(id, ".rds"))
    key <- list(
      SourceMD5 = hash,
      ModelID = as.character(s$ModelID),
      Dates = dates[keep],
      R = R.version.string,
      Rugarch = m$RugarchVersion,
      Recipe = deparse(body(weekly_fit_model))
    )

    cache <- if (file.exists(path_w)) {
      tryCatch(
        readRDS(path_w),
        error = function(e) NULL
      )
    } else {
      NULL
    }
    if (
      !is.null(cache) &&
      identical(cache$Key, key) &&
      isTRUE(cache$Restricted$Valid) &&
      isTRUE(cache$Extended$Valid) &&
      cache$Extended$LogLik >= cache$Restricted$LogLik - 1e-5
    ) {
      r <- cache$Restricted
      a <- cache$Extended
    } else {
      r <- weekly_fit_model(y, X, s, coef(fits[[id]]), fixed, 2027L + 100L * i)

      # Start the extended fit from the restricted coefficients where available.
      start <- if (r$Valid) {
        coef(r$Fit)
      } else {
        coef(fits[[id]])
      }
      start["ar7"] <- 0

      a <- weekly_fit_model(
        y,
        X,
        s,
        start,
        fixed[names(fixed) != "ar7"],
        2037L + 100L * i
      )

      saveRDS(
        list(
          Key = key,
          Restricted = r,
          Extended = a
        ),
        path_w
      )
    }

    stopifnot(a$K == r$K + 1L)
    comparable <- r$Valid && a$Valid

    # Allow a small numerical tolerance in the nested likelihood comparison.
    nested <- comparable && a$LogLik >= r$LogLik - 1e-5

    weekly_results[[id]] <- data.frame(
      SeriesID = id,
      N = length(y),
      RestrictedValid = r$Valid,
      ExtendedValid = a$Valid,
      RestrictedBIC = r$BIC,
      ExtendedBIC = a$BIC,
      NestedLikelihoodCheck = nested,
      BICImprovement = if (nested) {
        r$BIC - a$BIC
      } else {
        NA_real_
      },
      AR7 = a$AR7,
      RestrictedACF7 = r$Lag7ACF,
      ExtendedACF7 = a$Lag7ACF
    )

    cat(
      sprintf(
        "Weekly lag %d/%d | %s | comparable: %s\n",
        i,
        length(weekly_targets),
        id,
        nested
      )
    )
    flush.console()
  }
}

################################################################################
# 8.4 Comparison of BIC and Residual Autocorrelation
################################################################################

weekly_comparison <- if (length(weekly_results)) {
  do.call(rbind, weekly_results)
} else {
  data.frame(SeriesID = character(), NestedLikelihoodCheck = logical())
}
write_table(weekly_comparison, "15b_WeeklyMatchedComparison")
announce("Saved the lag-7 comparisons.")

################################################################################
# 8.5 Fourth-Moment Checks for Script 17
################################################################################

# Record the affected series here. Script 17 estimates the restricted models.
fourth_moment_targets <- subset(stability, !FiniteFourthMoment)
write_table(fourth_moment_targets, "16_FourthMomentTargets")
cat(
  "\nModels requiring fourth-moment sensitivity assessment:",
  nrow(fourth_moment_targets),
  "\n"
)


################################################################################
# 9. COPULA INPUTS
################################################################################

################################################################################
# 9.1 Alignment by Delivery Date and Hour
################################################################################

# Build each pair from the same PIT columns used for the six-zone model.
make_inputs <- function(r, complete_only = FALSE) {
  six <- pair <- list()

  for (h in hours) {
    hid <- sprintf("PH%02d", h)
    sid <- paste(zones, hid, sep = "_")

    available <- vapply(
      sid,
      function(id) {
        !is.null(r[[id]])
      },
      logical(1)
    )
    if (!complete_only) {
      stopifnot(all(available))
    }

    mat <- matrix(
      NA_real_,
      N,
      length(zones),
      dimnames = list(as.character(dates), zones)
    )

    for (j in which(available)) {
      d <- r[[sid[j]]]
      validate_dates(observed = d$Date, expected = dates, label = sid[j])
      stopifnot(length(d$PIT) == N, all(is.finite(d$PIT)), all(d$PIT > 0 & d$PIT < 1))
      mat[, j] <- d$PIT
    }

    if (all(available)) {
      six[[hid]] <- mat
    }

    # Use local PITs in the first column and German PITs in the second.
    for (z in setdiff(zones, "DE")) {
      if (all(available[match(c(z, "DE"), zones)])) {
        pair[[paste(z, "DE", hid, sep = "_")]] <- mat[, c(z, "DE"), drop = FALSE]
      }
    }
  }

  list(Six = six, Pair = pair)
}

################################################################################
# 9.2 Bivariate PIT Matrices
################################################################################

base <- make_inputs(res)
stopifnot(
  length(base$Pair) == 120L,
  all(vapply(
    base$Pair,
    function(x) {
      identical(dim(x), c(731L, 2L)) &&
        all(is.finite(x)) &&
        all(x > 0 & x < 1) &&
        identical(rownames(x), as.character(dates))
    },
    logical(1)
  ))
)

announce("Checked 120 bivariate PIT matrices.")

################################################################################
# 9.3 Six-Zone PIT Matrices
################################################################################

stopifnot(
  length(base$Six) == 24L,
  all(vapply(
    base$Six,
    function(x) {
      identical(dim(x), c(731L, 6L)) &&
        all(is.finite(x)) &&
        all(x > 0 & x < 1) &&
        identical(colnames(x), zones) &&
        identical(rownames(x), as.character(dates))
    },
    logical(1)
  ))
)

# Check the order of the local and German columns in every pair.
for (h in hours) {
  hid <- sprintf("PH%02d", h)
  for (z in setdiff(zones, "DE")) {
    pair_id <- paste(z, "DE", hid, sep = "_")
    stopifnot(
      identical(base$Pair[[pair_id]], base$Six[[hid]][, c(z, "DE"), drop = FALSE])
    )
  }
}

announce("Checked 24 six-zone PIT matrices.")

################################################################################
# 9.4 PIT Matrices and Diagnostics for the AIC Models
################################################################################

aic_inputs <- NULL
aic_pit <- NULL
aic_diagnostics <- NULL

if (run_aic) {
  aic_res <- setNames(
    lapply(ids, function(id) {
      if (is.null(aic_fits[[id]])) {
        NULL
      } else {
        extract(aic_fits[[id]], id)
      }
    }),
    ids
  )

  # Include each AIC pair as soon as both of its margins are available.
  aic_inputs <- make_inputs(aic_res, complete_only = TRUE)

  aic_pit <- do.call(rbind, aic_res)
  if (!is.null(aic_pit)) {
    write_table(aic_pit, "17_AIC_PITs")
  }

  aic_diagnostics <- do.call(
    rbind,
    lapply(ids, function(id) {
      if (is.null(aic_res[[id]])) {
        return(NULL)
      }
      f <- aic_fits[[id]]
      nm <- names(coef(f))
      diagnose(
        aic_res[[id]],
        sum(grepl("^ar[0-9]+$", nm)),
        sum(grepl("^ma[0-9]+$", nm))
      )
    })
  )
  if (!is.null(aic_diagnostics)) {
    write_table(aic_diagnostics, "17b_AIC_DiagnosticTests")
  }
}


################################################################################
# 10. FINAL CHECKS AND RESULTS
################################################################################

################################################################################
# 10.1 PIT Observations and Input Checksums
################################################################################

stopifnot(
  nrow(marginal_pit) == 105264L,
  !anyDuplicated(marginal_pit[c("Date", "Zone", "PH")]),
  all(is.finite(marginal_pit$PIT)),
  all(marginal_pit$PIT > 0 & marginal_pit$PIT < 1),
  length(base$Pair) == 120L,
  length(base$Six) == 24L,
  identical(unname(tools::md5sum(source_cp)), hash),
  identical(unname(tools::md5sum(candidate_path)), candidate_hash),
  identical(unname(tools::md5sum(input_files)), cp$InputMD5)
)

################################################################################
# 10.2 Diagnostic Checkpoint
################################################################################

final <- list(
  SourceCheckpoint = source_cp,
  SourceMD5 = hash,
  SelectedModels = selected,
  SelectedFits = fits,
  EstimationManifest = m,
  StandardizedSeries = cp$StandardizedSeries,
  ModelSpecifications = specs,
  Parameters = parameters,
  Stability = stability,
  ResidualDiagnostics = diagnostics,
  WeeklyDiagnostics = weekly,
  WeeklyComparison = weekly_comparison,
  PITSummary = pitsummary,
  TailCalibration = tails,
  TailTests = tail_tests,
  MarginalPIT = marginal_pit,
  CopulaInputs = base$Six,
  BivariatePIT = base$Pair,
  AICFits = aic_fits,
  AICAudit = aic_audit,
  AICPIT = aic_pit,
  AICDiagnostics = aic_diagnostics,
  AICCopulaInputs = aic_inputs,
  PITEpsilon = pit_eps,
  Dates = dates,
  Zones = zones,
  EstimationCompleted = TRUE,
  PITDiagnosticsCompleted = TRUE,
  WeeklyRefitsAttempted = run_weekly,
  WeeklyRefitsCompleted =
    run_weekly &&
    nrow(weekly_comparison) == length(weekly_targets) &&
    all(weekly_comparison$NestedLikelihoodCheck),
  FourthMomentRefitsCompleted = FALSE
)

path <- file.path(cpdir, "MarginalDiagnosticsCheckpoint.rds")
tmp <- tempfile(tmpdir = cpdir, fileext = ".rds")
saveRDS(final, tmp)

# Keep the previous checkpoint until the replacement has been saved.
backup <- paste0(path, ".previous")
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
  stop("Checkpoint replacement failed")
}

if (file.exists(backup)) {
  unlink(backup)
}

################################################################################
# 10.3 Session Information and Completion Record
################################################################################

capture.output(sessionInfo(), file = file.path(out, "SessionInfo.txt"))

# The completion record covers the checkpoint. Section 10.5 also requires
# a full set of AIC fits for the comparison with BIC.
summary <- data.frame(
  Script = "03_MarginalDiagnostics",
  Completed = TRUE,
  Series = length(ids),
  PITObservations = nrow(marginal_pit),
  PairMatrices = length(base$Pair),
  SixMatrices = length(base$Six),
  Clipped = sum(marginal_pit$Clipped),
  Lag7MeanFlags = sum(weekly7$MeanFlag),
  WeeklyComparisons = nrow(weekly_comparison),
  WeeklyComparable = sum(weekly_comparison$NestedLikelihoodCheck),
  FiniteFourthMoments = sum(stability$FiniteFourthMoment),
  AICAvailable = if (run_aic) {
    sum(aic_audit$Available)
  } else {
    0L
  },
  AICSixMatrices = if (run_aic) {
    length(aic_inputs$Six)
  } else {
    0L
  },
  RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
  CheckpointMD5 = unname(tools::md5sum(path))
)

write.csv(summary, completion, row.names = FALSE)
write_table(summary, "18_FinalSummary")

print(summary)

cat("Output directory:", out, "\n")
cat("Final checkpoint:", path, "\n")

################################################################################
# 10.4 Lag-7 Refits and Fourth-Moment Results
################################################################################

cat("\nWEEKLY ROBUSTNESS RESULTS\n")
print(summary(weekly_comparison$BICImprovement))
cat(
  "Weekly models preferred by BIC:",
  sum(weekly_comparison$BICImprovement > 0, na.rm = TRUE),
  "/",
  nrow(weekly_comparison),
  "\n"
)
cat(
  "Weekly models improving BIC by more than 2:",
  sum(weekly_comparison$BICImprovement > 2, na.rm = TRUE),
  "\n"
)
cat(
  "Weekly models reducing absolute lag-7 ACF:",
  sum(
    abs(weekly_comparison$ExtendedACF7) < abs(weekly_comparison$RestrictedACF7),
    na.rm = TRUE
  ),
  "\n"
)

cat("\nFOURTH-MOMENT RESULTS\n")
cat(
  "Infinite innovation fourth moment:",
  sum(is.infinite(stability$InnovationFourthMoment)),
  "\n"
)
cat(
  "Finite innovation fourth moment but failed GARCH condition:",
  sum(is.finite(stability$InnovationFourthMoment) & !stability$FiniteFourthMoment),
  "\n"
)
cat("\nFourth-moment results by bidding zone:\n")
print(table(stability$Zone, stability$FiniteFourthMoment))

################################################################################
# 10.5 AIC Likelihoods and Diagnostic Rejections
################################################################################

cat("\nAIC REFIT VALIDATION\n")
print(summary(aic_audit$LogLikDifference))
cat(
  "AIC likelihoods reproduced within tolerance:",
  sum(aic_audit$MatchesOriginalLikelihood, na.rm = TRUE),
  "/",
  nrow(aic_audit),
  "\n"
)

cat("\nBIC VERSUS AIC DIAGNOSTICS\n")
bic_primary <- subset(diagnostics, Lag == 14L)
aic_primary <- subset(aic_diagnostics, Lag == 14L)

aic_primary <- aic_primary[match(bic_primary$SeriesID, aic_primary$SeriesID), ]
stopifnot(
  identical(as.character(bic_primary$SeriesID), as.character(aic_primary$SeriesID))
)

comparison <- do.call(
  rbind,
  lapply(test_names, function(v) {
    b <- bic_primary[[v]]
    a <- aic_primary[[v]]
    data.frame(
      Test = v,
      BICRaw = sum(b < 0.05, na.rm = TRUE),
      AICRaw = sum(a < 0.05, na.rm = TRUE),
      BICHolm = sum(p.adjust(b, "holm") < 0.05, na.rm = TRUE),
      AICHolm = sum(p.adjust(a, "holm") < 0.05, na.rm = TRUE)
    )
  })
)

print(comparison)
write.csv(
  comparison,
  file.path(tab, "19_BIC_AIC_DiagnosticComparison.csv"),
  row.names = FALSE
)
