################################################################################
# 05 STATIC BIVARIATE COPULAS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Estimate static copulas for pairs of day-ahead electricity prices
# using the probability integral transforms (PITs) from Script 03.
# Compare rank dependence, joint tail events and the fit of each family.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026. All estimates and diagnostics
# in this script use the estimation sample only.
#
# Empirical resolution:
# Pair DK1, DK2, BE, NL and FR with Germany-Luxembourg (DE) at each
# of the 24 delivery hours. Each of the 120 series contains 731 daily
# observations, with the local PIT first and the DE PIT second.
#
# Model selection:
# Evaluate 20 specifications per series under both BIC- and AIC-selected
# margins. The 4,800 candidates include 240 independence benchmarks.
# The main comparison uses BIC for both the margins and the copula.
#
# GAS benchmarks:
# For the ten specifications used in Script 06, check the static fits
# against the parameter bounds of the GAS model with a constant state.
# Retain the original estimates and the estimates under those bounds.
#
# Reproducibility:
# Use a fresh R session and a separate project copy for a rebuild.
# Rerunning this script writes a new checkpoint and completion record.
# Later scripts check these files against their saved checksums.
#
# Inputs:
# MarginalEstimationCheckpoint.rds at the path recorded by Script 03
# 06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds
# 06_Checkpoints/04_DirectSpreadModels/DirectSpreadCheckpoint.rds (checksum)
# 07_Logs/03_MarginalDiagnostics_Completed.csv
# 07_Logs/04_DirectSpreadModels_Completed.csv
#
# Outputs:
# 04_Results/05_StaticBivariateCopulas/Tables/
# 04_Results/05_StaticBivariateCopulas/Figures/
# 04_Results/05_StaticBivariateCopulas/SessionInfo.txt
# 06_Checkpoints/05_StaticBivariateCopulas/StaticEstimationManifest.rds
# 06_Checkpoints/05_StaticBivariateCopulas/Candidates/ and MatchedSupport/
# 06_Checkpoints/05_StaticBivariateCopulas/StaticBivariateCopulaCheckpoint.rds
# 07_Logs/05_StaticBivariateCopulas_Completed.csv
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
# 1.2 Packages and Random Seed
################################################################################

required_packages <- c("VineCopula", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    paste("Install the following packages:", paste(missing_packages, collapse = ", "))
  )
}

library(VineCopula)
library(ggplot2)

base_seed <- 2027L
set.seed(base_seed)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

################################################################################
# 1.3 Bidding Zones, Delivery Hours and Marginal Models
################################################################################

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
local_zones <- setdiff(zones, "DE")
reference_zone <- "DE"
hours <- 1:24

dates <- seq(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
N <- length(dates)

pair_ids <- as.vector(
  outer(paste0(local_zones, "_DE"), sprintf("PH%02d", hours), paste, sep = "_")
)
frameworks <- c("BIC", "AIC")

################################################################################
# 1.4 Parameter Bounds and Numerical Tolerances
################################################################################

settings <- list(
  MaxIterations = 300L,
  RefinementIterations = 1500L,
  RhoMax = 0.995,
  DFMin = 2.01,
  DFMax = 30,
  FrankMin = 0.01,
  FrankMax = 35,
  ClaytonMin = 0.001,
  ClaytonMax = 20,
  GumbelMin = 1.001,
  GumbelMax = 20,
  JoeMin = 1.001,
  JoeMax = 20,
  BB1ThetaMin = 0.001,
  BB1ThetaMax = 5,
  BB1DeltaMin = 1.001,
  BB1DeltaMax = 6,
  BoundaryTolerance = 1e-4,
  IndependenceTauTolerance = 0.005,
  LikelihoodTolerance = 1e-5,
  ObjectivePenalty = 1e12,
  PITClip = 1e-12,
  GASMuBounds = c(-20, 20),
  GASAlphaBounds = c(0, 2),
  GASBetaBounds = c(0, 0.995),
  GASStateLimit = 50
)

################################################################################
# 1.5 Joint Tail Events
################################################################################

# L and U refer to the lower and upper tails. The first letter refers
# to the local price and the second to the German price.
tail_thresholds <- c(0.01, 0.025, 0.05, 0.10)
primary_tail_threshold <- 0.05
tail_configurations <- c("LL", "UU", "LU", "UL")

################################################################################
# 1.6 Project Folders
################################################################################

marginal_checkpoint <- file.path(
  "06_Checkpoints",
  "03_MarginalDiagnostics",
  "MarginalDiagnosticsCheckpoint.rds"
)
marginal_completion <- file.path("07_Logs", "03_MarginalDiagnostics_Completed.csv")

direct_checkpoint <- file.path(
  "06_Checkpoints",
  "04_DirectSpreadModels",
  "DirectSpreadCheckpoint.rds"
)
direct_completion <- file.path("07_Logs", "04_DirectSpreadModels_Completed.csv")

out <- "04_Results/05_StaticBivariateCopulas"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")

cpdir <- "06_Checkpoints/05_StaticBivariateCopulas"
fit_dir <- file.path(cpdir, "Candidates")
matched_dir <- file.path(cpdir, "MatchedSupport")
completion <- file.path("07_Logs", "05_StaticBivariateCopulas_Completed.csv")

for (d in c(tab, fig, cpdir, fit_dir, matched_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d))
}


################################################################################
# 2. CHECKPOINTS AND MARGINAL INPUTS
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

plot_save <- function(p, nm, w = 12, h = 7) {
  ggsave(file.path(fig, paste0(nm, ".png")), p, width = w, height = h, dpi = 180)
  ggsave(file.path(fig, paste0(nm, ".pdf")), p, width = w, height = h)
}

################################################################################
# 2.2 Saving and Recovering Checkpoints
################################################################################

atomic_save_rds <- function(object, path) {
  stopifnot(dir.exists(dirname(path)))
  tmp <- tempfile(tmpdir = dirname(path), fileext = ".rds")
  backup <- paste0(path, ".previous")
  on.exit(
    if (file.exists(tmp)) {
      unlink(tmp)
    },
    add = TRUE
  )
  saveRDS(object, tmp)

  # Restore the backup if a previous write stopped before replacement.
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
    backup <- paste0(path, ".previous")
    if (file.exists(backup)) {
      stopifnot(file.rename(backup, path))
    } else {
      return(NULL)
    }
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

file_md5 <- function(path) {
  stopifnot(all(file.exists(path)))
  unname(tools::md5sum(path))
}

################################################################################
# 2.3 Completion Records for Scripts 03 and 04
################################################################################

stopifnot(
  file.exists(marginal_checkpoint),
  file.exists(marginal_completion),
  file.exists(direct_checkpoint),
  file.exists(direct_completion)
)

marginal_md5 <- file_md5(marginal_checkpoint)
direct_md5 <- file_md5(direct_checkpoint)
log03 <- read.csv(marginal_completion)
log04 <- read.csv(direct_completion)

stopifnot(
  nrow(log03) == 1L,
  isTRUE(log03$Completed),
  identical(as.character(log03$CheckpointMD5), marginal_md5)
)

# Check that Script 04 resolved all nested likelihood violations.
stopifnot(
  nrow(log04) == 1L,
  isTRUE(log04$Completed),
  isTRUE(log04$FinalRefinementCompleted),
  isTRUE(log04$NestedLikelihoodValidated),
  log04$RemainingNestedViolations == 0L,
  identical(as.character(log04$DirectCheckpointMD5), direct_md5)
)

################################################################################
# 2.4 Marginal Models and Probability Integral Transforms
################################################################################

marginal_source <- readRDS(marginal_checkpoint)
stopifnot(
  isTRUE(marginal_source$EstimationCompleted),
  isTRUE(marginal_source$PITDiagnosticsCompleted),
  length(marginal_source$SelectedFits) == 144L,
  length(marginal_source$BivariatePIT) == 120L,
  length(marginal_source$AICCopulaInputs$Pair) == 120L,
  length(marginal_source$CopulaInputs) == 24L,
  length(marginal_source$AICCopulaInputs$Six) == 24L,
  identical(as.character(marginal_source$Dates), as.character(dates))
)

# All AIC refits must reproduce the likelihoods from the Script 02 grid.
stopifnot(
  all(marginal_source$AICAudit$Available),
  all(marginal_source$AICAudit$MatchesOriginalLikelihood)
)

pit_inputs <- list(
  BIC = marginal_source$BivariatePIT,
  AIC = marginal_source$AICCopulaInputs$Pair
)

original_marginal_md5 <- marginal_source$SourceMD5
original_marginal_path <- marginal_source$SourceCheckpoint
stopifnot(identical(file_md5(original_marginal_path), original_marginal_md5))

rm(marginal_source)
invisible(gc())
announce("Checked the input checkpoints.")

################################################################################
# 2.5 Market Pairs and Delivery Dates
################################################################################

pair_information <- function(id) {
  parts <- strsplit(id, "_", fixed = TRUE)[[1]]
  stopifnot(length(parts) == 3L)
  data.frame(
    PairID = id,
    Zone = parts[1],
    ReferenceZone = parts[2],
    Pair = paste(parts[1], parts[2], sep = "-"),
    PH = as.integer(sub("PH", "", parts[3])),
    stringsAsFactors = FALSE
  )
}

pair_catalogue <- do.call(rbind, lapply(pair_ids, pair_information))
rownames(pair_catalogue) <- NULL

pit_audit <- list()
for (framework in frameworks) {
  stopifnot(setequal(names(pit_inputs[[framework]]), pair_ids))

  # Use the same order for the BIC and AIC inputs.
  pit_inputs[[framework]] <- pit_inputs[[framework]][pair_ids]

  for (id in pair_ids) {
    U <- pit_inputs[[framework]][[id]]
    info <- pair_information(id)
    stopifnot(
      is.matrix(U),
      identical(dim(U), c(731L, 2L)),
      identical(colnames(U), c(info$Zone, "DE")),
      identical(as.character(rownames(U)), as.character(dates)),
      all(is.finite(U)),
      all(U > 0 & U < 1)
    )
    pit_audit[[paste(framework, id)]] <- data.frame(
      Framework = framework,
      info,
      Observations = nrow(U),
      Dimensions = ncol(U),
      MinimumPIT = min(U),
      MaximumPIT = max(U),
      LocalMeanPIT = mean(U[, 1]),
      GermanMeanPIT = mean(U[, 2]),
      LocalVariancePIT = var(U[, 1]),
      GermanVariancePIT = var(U[, 2]),
      LocalUniquePIT = length(unique(U[, 1])),
      GermanUniquePIT = length(unique(U[, 2])),
      ChronologyValid = TRUE
    )
  }
}

pit_audit <- do.call(rbind, pit_audit)
rownames(pit_audit) <- NULL
stopifnot(
  nrow(pit_audit) == 240L,
  all(pit_audit$Observations == 731L),
  all(pit_audit$Dimensions == 2L),
  all(pit_audit$ChronologyValid)
)
write_table(pit_audit, "01_PITValidation")
announce("Checked 120 PIT matrices under each marginal selection criterion.")


################################################################################
# 3. EMPIRICAL DEPENDENCE
################################################################################

################################################################################
# 3.1 Joint Tail Frequencies
################################################################################

empirical_tail <- function(U, a) {
  c(
    LL = mean(U[, 1] <= a & U[, 2] <= a),
    UU = mean(U[, 1] >= 1 - a & U[, 2] >= 1 - a),
    LU = mean(U[, 1] <= a & U[, 2] >= 1 - a),
    UL = mean(U[, 1] >= 1 - a & U[, 2] <= a)
  )
}

################################################################################
# 3.2 Rank Correlations and Joint Tail Counts
################################################################################

empirical_dependence <- list()
empirical_tail_results <- list()

for (framework in frameworks) {
  for (id in pair_ids) {
    U <- pit_inputs[[framework]][[id]]
    info <- pair_information(id)
    key <- paste(framework, id, sep = "_")
    empirical_dependence[[key]] <- data.frame(
      Framework = framework,
      info,
      Observations = nrow(U),
      KendallTau = cor(U[, 1], U[, 2], method = "kendall"),
      SpearmanRho = cor(U[, 1], U[, 2], method = "spearman"),
      PITPearson = cor(U[, 1], U[, 2]),
      NormalScorePearson = cor(qnorm(U[, 1]), qnorm(U[, 2]))
    )

    # Under independence each joint event has probability a^2.
    empirical_tail_results[[key]] <- do.call(
      rbind,
      lapply(
        tail_thresholds,
        function(a) {
          p <- empirical_tail(U, a)
          data.frame(
            Framework = framework,
            info,
            Threshold = a,
            Tail = names(p),
            JointProbability = as.numeric(p),
            JointCount = round(nrow(U) * as.numeric(p)),
            IndependenceProbability = a^2,
            TailConcentration = as.numeric(p) / a,
            Observations = nrow(U)
          )
        }
      )
    )
  }
}

empirical_dependence <- do.call(rbind, empirical_dependence)
empirical_tail_results <- do.call(rbind, empirical_tail_results)
rownames(empirical_dependence) <- NULL
rownames(empirical_tail_results) <- NULL
stopifnot(
  nrow(empirical_dependence) == 240L,
  nrow(empirical_tail_results) == 240L * 4L * 4L
)

write_table(empirical_dependence, "02_EmpiricalDependence")
write_table(empirical_tail_results, "03_EmpiricalJointTailEvents")
announce("Saved empirical dependence and joint tail frequencies.")


################################################################################
# 4. STATIC COPULA SPECIFICATIONS
################################################################################

################################################################################
# 4.1 Copula Families and Rotations
################################################################################

# For Clayton, Gumbel, Joe and BB1, VineCopula adds 10 to the family code
# for a survival copula, 20 for a 90-degree rotation and 30 for 270 degrees.
# The core set excludes BB1 and its rotations.
copula_catalogue <- data.frame(
  FamilyCode = c(
    0L, 1L, 2L, 5L,
    3L, 13L, 23L, 33L,
    4L, 14L, 24L, 34L,
    6L, 16L, 26L, 36L,
    7L, 17L, 27L, 37L
  ),
  Family = c(
    "Independence",
    "Gaussian",
    "Student-t",
    "Frank",
    "Clayton",
    "Survival Clayton",
    "Clayton 90",
    "Clayton 270",
    "Gumbel",
    "Survival Gumbel",
    "Gumbel 90",
    "Gumbel 270",
    "Joe",
    "Survival Joe",
    "Joe 90",
    "Joe 270",
    "BB1",
    "Survival BB1",
    "BB1 90",
    "BB1 270"
  ),
  BaseFamily = c(
    "Independence",
    "Gaussian",
    "Student-t",
    "Frank",
    rep("Clayton", 4),
    rep("Gumbel", 4),
    rep("Joe", 4),
    rep("BB1", 4)
  ),
  Rotation = c(rep(0L, 4), rep(c(0L, 180L, 90L, 270L), 4)),
  K = c(0L, 1L, 2L, 1L, rep(1L, 12), rep(2L, 4)),
  CandidateGroup = c(rep("Core", 16), rep("Supplementary", 4)),
  stringsAsFactors = FALSE
)

# Script 06 uses Gaussian, Student-t and the original and survival
# versions of Clayton, Gumbel, Joe and BB1.
gas_family_codes <- c(1L, 2L, 3L, 13L, 4L, 14L, 6L, 16L, 7L, 17L)
copula_catalogue$GASEligible <- copula_catalogue$FamilyCode %in% gas_family_codes
stopifnot(
  nrow(copula_catalogue) == 20L,
  !anyDuplicated(copula_catalogue$FamilyCode),
  sum(copula_catalogue$CandidateGroup == "Core") == 16L,
  sum(copula_catalogue$CandidateGroup == "Supplementary") == 4L,
  sum(copula_catalogue$K == 0L) == 1L,
  sum(copula_catalogue$K == 1L) == 14L,
  sum(copula_catalogue$K == 2L) == 5L,
  sum(copula_catalogue$GASEligible) == 10L
)

################################################################################
# 4.2 Candidate Grid
################################################################################

candidate_grid <- do.call(
  rbind,
  lapply(
    frameworks,
    function(framework) {
      do.call(
        rbind,
        lapply(
          pair_ids,
          function(id) {
            data.frame(
              Framework = framework,
              pair_information(id),
              copula_catalogue,
              stringsAsFactors = FALSE
            )
          }
        )
      )
    }
  )
)
rownames(candidate_grid) <- NULL
candidate_grid$ModelID <- paste(
  candidate_grid$Framework,
  candidate_grid$PairID,
  paste0("F", sprintf("%02d", candidate_grid$FamilyCode)),
  sep = "_"
)

stopifnot(
  nrow(candidate_grid) == 4800L,
  !anyDuplicated(candidate_grid$ModelID),
  sum(candidate_grid$K == 0L) == 240L,
  sum(candidate_grid$K > 0L) == 4560L,
  all(table(candidate_grid$Framework, candidate_grid$PairID) == 20L)
)
write_table(copula_catalogue, "04_CopulaFamilyCatalogue")
write_table(candidate_grid, "05_StaticCandidateGrid")
announce("Prepared 4,800 static copula candidates.")

################################################################################
# 4.3 Parameter Bounds and Starting Values
################################################################################

# Use empirical Kendall's tau to initialise the elliptical copulas.
# Fit positive and negative Frank parameters on separate intervals.
parameter_specs <- function(base_family, empirical_tau) {
  rho <- sin(pi * empirical_tau / 2)
  rho <- max(-0.95, min(0.95, rho))
  specs <- switch(
    base_family,
    "Gaussian" = list(
      list(
        Lower = -settings$RhoMax,
        Upper = settings$RhoMax,
        Starts = matrix(c(rho, 0, 0.25, -0.25), ncol = 1L)
      )
    ),
    "Student-t" = list(
      list(
        Lower = c(-settings$RhoMax, settings$DFMin),
        Upper = c(settings$RhoMax, settings$DFMax),
        Starts = rbind(c(rho, 4), c(rho, 8), c(rho, 20), c(0, 6))
      )
    ),
    "Frank" = list(
      list(
        Lower = settings$FrankMin,
        Upper = settings$FrankMax,
        Starts = matrix(c(0.5, 3, 8), ncol = 1L)
      ),
      list(
        Lower = -settings$FrankMax,
        Upper = -settings$FrankMin,
        Starts = matrix(c(-0.5, -3, -8), ncol = 1L)
      )
    ),
    "Clayton" = list(
      list(
        Lower = settings$ClaytonMin,
        Upper = settings$ClaytonMax,
        Starts = matrix(c(0.05, 0.5, 1.5), ncol = 1L)
      )
    ),
    "Gumbel" = list(
      list(
        Lower = settings$GumbelMin,
        Upper = settings$GumbelMax,
        Starts = matrix(c(1.05, 1.5, 2.5), ncol = 1L)
      )
    ),
    "Joe" = list(
      list(
        Lower = settings$JoeMin,
        Upper = settings$JoeMax,
        Starts = matrix(c(1.05, 1.5, 2.5), ncol = 1L)
      )
    ),
    "BB1" = list(
      list(
        Lower = c(settings$BB1ThetaMin, settings$BB1DeltaMin),
        Upper = c(settings$BB1ThetaMax, settings$BB1DeltaMax),
        Starts = rbind(c(0.05, 1.05), c(0.25, 1.25), c(0.50, 1.50), c(1.00, 2.00))
      )
    )
  )
  if (is.null(specs)) {
    stop(paste("Unknown base family:", base_family))
  }
  specs
}

################################################################################
# 4.4 Parameter Signs for Rotated Copulas
################################################################################

# Optimise positive magnitudes for the rotated Archimedean copulas.
# VineCopula uses negative parameters for the 90- and 270-degree rotations.
convert_parameters <- function(parameters, family_code) {
  sign <- if (family_code %in% c(23L, 24L, 26L, 27L, 33L, 34L, 36L, 37L)) {
    -1
  } else {
    1
  }
  p <- parameters * sign
  list(
    Par = p[1],
    Par2 = if (length(p) == 2L) {
      p[2]
    } else {
      0
    }
  )
}

inverse_parameters <- function(par, par2, family_code, k) {
  if (k == 0L) {
    return(numeric())
  }
  p <- if (k == 1L) {
    par
  } else {
    c(par, par2)
  }
  if (family_code %in% c(23L, 24L, 26L, 27L, 33L, 34L, 36L, 37L)) {
    p <- -p
  }
  as.numeric(p)
}

################################################################################
# 4.5 Distance to the Parameter Bounds
################################################################################

# Measure distance relative to the width of each parameter interval.
boundary_flags <- function(p, lower, upper) {
  distance_lower <- (p - lower) / (upper - lower)
  distance_upper <- (upper - p) / (upper - lower)
  near_lower <- distance_lower <= settings$BoundaryTolerance
  near_upper <- distance_upper <= settings$BoundaryTolerance
  list(
    Boundary = any(near_lower | near_upper),
    LowerBoundary = any(near_lower),
    UpperBoundary = any(near_upper),
    FirstParameterBoundary = near_lower[1] | near_upper[1],
    SecondParameterBoundary = if (length(p) == 2L) {
      near_lower[2] | near_upper[2]
    } else {
      FALSE
    }
  )
}


################################################################################
# 5. COPULA LIKELIHOODS AND NUMERICAL CHECKS
################################################################################

################################################################################
# 5.1 Student-t Copula Density
################################################################################

# Subtract the two marginal log densities from the bivariate log density.
# The degrees of freedom can take non-integer values.
student_log_density <- function(U, rho, nu) {
  x <- qt(U[, 1], df = nu)
  y <- qt(U[, 2], df = nu)
  determinant <- 1 - rho^2
  quadratic <- (x^2 - 2 * rho * x * y + y^2) / determinant
  joint_log_density <- lgamma((nu + 2) / 2) - lgamma(nu / 2) -
    log(nu * pi) - 0.5 * log(determinant) -
    (nu + 2) / 2 * log1p(quadratic / nu)
  joint_log_density - dt(x, df = nu, log = TRUE) - dt(y, df = nu, log = TRUE)
}

################################################################################
# 5.2 Log Likelihood and Optimisation Objective
################################################################################

copula_log_density <- function(U, family_code, par, par2 = 0) {
  if (family_code == 0L) {
    return(rep(0, nrow(U)))
  }
  if (family_code == 2L) {
    return(student_log_density(U, rho = par, nu = par2))
  }
  density <- VineCopula::BiCopPDF(
    u1 = U[, 1],
    u2 = U[, 2],
    family = family_code,
    par = par,
    par2 = par2,
    check.pars = TRUE
  )
  if (length(density) != nrow(U) || any(!is.finite(density)) || any(density <= 0)) {
    return(rep(NA_real_, nrow(U)))
  }
  log(density)
}

static_loglik <- function(parameters, U, family_code) {
  if (family_code == 0L) {
    return(0)
  }
  converted <- convert_parameters(parameters, family_code)
  d <- tryCatch(
    suppressWarnings(
      copula_log_density(U, family_code, converted$Par, converted$Par2)
    ),
    error = function(e) {
      rep(NA_real_, nrow(U))
    }
  )
  if (length(d) != nrow(U) || any(!is.finite(d))) {
    return(-Inf)
  }
  sum(d)
}

static_objective <- function(parameters, U, family_code) {
  ll <- static_loglik(parameters, U, family_code)
  if (!is.finite(ll)) {
    return(settings$ObjectivePenalty)
  }
  -ll
}

################################################################################
# 5.3 Independence and the Gaussian Copula
################################################################################

# At zero correlation the Gaussian copula has a log density of zero.
test_U <- cbind(
  c(0.02, 0.15, 0.35, 0.65, 0.85, 0.98),
  c(0.04, 0.25, 0.70, 0.45, 0.80, 0.96)
)
stopifnot(static_loglik(numeric(), test_U, 0L) == 0)
stopifnot(abs(static_loglik(0, test_U, 1L)) < 1e-10)

################################################################################
# 5.4 Student-t Density and Rotation Checks
################################################################################

student_density_audit <- do.call(
  rbind,
  lapply(
    c(2.01, 4, 7.5, 15, 30),
    function(nu) {
      analytical <- student_log_density(test_U, rho = 0.6, nu = nu)
      package <- log(
        VineCopula::BiCopPDF(
          test_U[, 1],
          test_U[, 2],
          family = 2L,
          par = 0.6,
          par2 = nu
        )
      )
      data.frame(DF = nu, MaximumDifference = max(abs(analytical - package)))
    }
  )
)
write_table(student_density_audit, "06_StudentDensityValidation")
stopifnot(all(student_density_audit$MaximumDifference < 1e-7))

rotation_audit <- list()
for (base_code in c(3L, 4L, 6L, 7L)) {
  p <- switch(
    as.character(base_code),
    "3" = c(1.5),
    "4" = c(1.8),
    "6" = c(1.8),
    "7" = c(0.8, 1.5)
  )
  for (rotation in c(180L, 90L, 270L)) {
    family_code <- base_code +
      switch(as.character(rotation), "180" = 10L, "90" = 20L, "270" = 30L)
    U_transformed <- switch(
      as.character(rotation),
      "180" = 1 - test_U,
      "90" = cbind(1 - test_U[, 1], test_U[, 2]),
      "270" = cbind(test_U[, 1], 1 - test_U[, 2])
    )
    ll_rotated <- static_loglik(p, test_U, family_code)
    ll_base <- static_loglik(p, U_transformed, base_code)
    rotation_audit[[as.character(family_code)]] <- data.frame(
      FamilyCode = family_code,
      Rotation = rotation,
      RotatedLogLik = ll_rotated,
      TransformedLogLik = ll_base,
      Difference = ll_rotated - ll_base
    )
  }
}

rotation_audit <- do.call(rbind, rotation_audit)
write_table(rotation_audit, "07_RotationValidation")
stopifnot(all(abs(rotation_audit$Difference) < 1e-7))
announce("Checked the Student-t density and the copula rotations.")


################################################################################
# 6. MAXIMUM LIKELIHOOD ESTIMATION
################################################################################

################################################################################
# 6.1 Optimisation from a Single Starting Point
################################################################################

optimization_attempt <- function(start, lower, upper, U, family_code, method, maxit) {
  # Keep the initial vector within the parameter bounds.
  start <- pmax(lower, pmin(upper, as.numeric(start)))

  start_ll <- static_loglik(start, U, family_code)
  notes <- character()

  fit <- tryCatch(
    withCallingHandlers({
      if (method == "L-BFGS-B") {
        optim(
          par = start,
          fn = static_objective,
          U = U,
          family_code = family_code,
          method = "L-BFGS-B",
          lower = lower,
          upper = upper,
          control = list(
            maxit = maxit,
            factr = 1e6,
            pgtol = 1e-7
          )
        )
      } else if (method == "nlminb") {
        r <- nlminb(
          start = start,
          objective = static_objective,
          U = U,
          family_code = family_code,
          lower = lower,
          upper = upper,
          control = list(
            iter.max = maxit,
            eval.max = maxit * 4L,
            rel.tol = 1e-10
          )
        )
        list(
          par = r$par,
          value = r$objective,
          convergence = r$convergence,
          message = r$message
        )
      } else {
        stop("Unknown optimization method.")
      }
    },
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      notes <<- c(notes, conditionMessage(e))
      NULL
    }
  )

  if (is.null(fit)) {
    return(
      list(
        Parameters = start,
        Lower = lower,
        Upper = upper,
        Start = start,
        StartLogLik = start_ll,
        LogLik = -Inf,
        Convergence = 999L,
        Valid = FALSE,
        Method = method,
        Warnings = paste(unique(notes), collapse = " | ")
      )
    )
  }

  # Recompute the likelihood at the parameter values returned by the solver.
  ll <- static_loglik(fit$par, U, family_code)

  valid <- length(fit$par) == length(lower) &&
    all(is.finite(fit$par)) &&
    all(fit$par >= lower - 1e-10) &&
    all(fit$par <= upper + 1e-10) &&
    is.finite(ll) &&
    is.finite(fit$value) &&
    abs(ll + fit$value) < 1e-5 &&
    fit$convergence == 0L
  list(
    Parameters = as.numeric(fit$par),
    Lower = lower,
    Upper = upper,
    Start = start,
    StartLogLik = start_ll,
    LogLik = ll,
    Convergence = as.integer(fit$convergence),
    Valid = valid,
    Method = method,
    Warnings = paste(unique(notes), collapse = " | ")
  )
}

################################################################################
# 6.2 Best Admissible Fit and Implied Kendall's Tau
################################################################################

best_attempt <- function(attempts) {
  good <- which(
    vapply(
      attempts,
      function(x) {
        isTRUE(x$Valid)
      },
      logical(1)
    )
  )
  if (length(good) == 0L) {
    return(NULL)
  }
  ll <- vapply(
    attempts[good],
    function(x) {
      x$LogLik
    },
    numeric(1)
  )
  attempts[[good[which.max(ll)]]]
}

model_tau <- function(family_code, par, par2) {
  if (family_code == 0L) {
    return(0)
  }
  if (family_code %in% c(1L, 2L)) {
    return(2 / pi * asin(par))
  }
  as.numeric(
    VineCopula::BiCopPar2Tau(
      family = family_code,
      par = par,
      par2 = par2,
      check.pars = TRUE
    )
  )
}

################################################################################
# 6.3 Optimisation Records
################################################################################

attempt_table <- function(attempts, model_id, scope) {
  if (length(attempts) == 0L) {
    return(
      data.frame(
        ModelID = character(),
        Scope = character(),
        Attempt = integer(),
        Method = character(),
        Start = character(),
        StartLogLik = numeric(),
        Par = numeric(),
        Par2 = numeric(),
        LogLik = numeric(),
        Convergence = integer(),
        Valid = logical(),
        Warnings = character()
      )
    )
  }
  do.call(
    rbind,
    lapply(
      seq_along(attempts),
      function(i) {
        x <- attempts[[i]]
        data.frame(
          ModelID = model_id,
          Scope = scope,
          Attempt = i,
          Method = x$Method,
          Start = paste(signif(x$Start, 10), collapse = ";"),
          StartLogLik = x$StartLogLik,
          Par = x$Parameters[1],
          Par2 = if (length(x$Parameters) == 2L) {
            x$Parameters[2]
          } else {
            NA_real_
          },
          LogLik = x$LogLik,
          Convergence = x$Convergence,
          Valid = x$Valid,
          Warnings = x$Warnings,
          stringsAsFactors = FALSE
        )
      }
    )
  )
}

################################################################################
# 6.4 Multiple Starting Values and Numerical Refinement
################################################################################

# Run L-BFGS-B from each starting point. Compare converged fits with
# feasible likelihoods before deciding whether to refine the estimate.
estimate_static <- function(row, U, custom_specs = NULL, extra_start = NULL) {
  model_started <- Sys.time()
  family_code <- row$FamilyCode
  n <- nrow(U)
  k <- row$K
  tau_empirical <- cor(U[, 1], U[, 2], method = "kendall")

  # Independence has a unit density and no free parameters.
  if (family_code == 0L) {
    return(
      list(
        Fit = list(
          FamilyCode = 0L,
          Par = 0,
          Par2 = 0,
          LogLik = 0
        ),
        Summary = data.frame(
          row,
          Observations = n,
          Par = 0,
          Par2 = 0,
          LogLik = 0,
          AIC = 0,
          BIC = 0,
          EmpiricalTau = tau_empirical,
          EstimatedTau = 0,
          ParameterBoundary = FALSE,
          LowerBoundary = FALSE,
          UpperBoundary = FALSE,
          FirstParameterBoundary = FALSE,
          SecondParameterBoundary = FALSE,
          NearZeroTau = TRUE,
          NearIndependence = TRUE,
          Valid = TRUE,
          EligibleForSelection = TRUE,
          InteriorEligible = TRUE,
          Convergence = 0L,
          Attempts = 0L,
          SuccessfulAttempts = 0L,
          BestFeasibleLogLik = 0,
          FeasibleLikelihoodSatisfied = TRUE,
          Refined = FALSE,
          Status = "Independence",
          RuntimeSeconds = 0
        ),
        Attempts = list()
      )
    )
  }

  specs <- if (is.null(custom_specs)) {
    parameter_specs(row$BaseFamily, tau_empirical)
  } else {
    custom_specs
  }
  attempts <- list()
  feasible <- numeric()

  for (s in specs) {
    starts <- s$Starts

    # The comparison with GAS can supply an extra starting point.
    if (!is.null(extra_start)) {
      if (
        length(extra_start) == length(s$Lower) &&
        all(extra_start >= s$Lower) &&
        all(extra_start <= s$Upper)
      ) {
        starts <- rbind(starts, extra_start)
      }
    }
    starts <- unique(starts)

    for (j in seq_len(nrow(starts))) {
      a <- optimization_attempt(
        start = starts[j, ],
        lower = s$Lower,
        upper = s$Upper,
        U = U,
        family_code = family_code,
        method = "L-BFGS-B",
        maxit = settings$MaxIterations
      )
      attempts[[length(attempts) + 1L]] <- a
      feasible <- c(feasible, a$StartLogLik, a$LogLik)
    }

    # Check the likelihood at the endpoints or corners and at the midpoint.
    boundary_points <- if (length(s$Lower) == 1L) {
      matrix(c(s$Lower, s$Upper, (s$Lower + s$Upper) / 2), ncol = 1L)
    } else {
      rbind(
        c(s$Lower[1], s$Lower[2]),
        c(s$Lower[1], s$Upper[2]),
        c(s$Upper[1], s$Lower[2]),
        c(s$Upper[1], s$Upper[2]),
        (s$Lower + s$Upper) / 2
      )
    }
    for (j in seq_len(nrow(boundary_points))) {
      feasible <- c(feasible, static_loglik(boundary_points[j, ], U, family_code))
    }
  }

  best <- best_attempt(attempts)
  best_feasible <- max(feasible)
  refined <- FALSE

  # Refine failed fits and fits below the best feasible likelihood.
  need_refinement <- is.null(best) ||
    (!is.null(best) && best$LogLik < best_feasible - settings$LikelihoodTolerance)

  # Try nlminb for boundary estimates as well.
  if (!is.null(best)) {
    flags <- boundary_flags(best$Parameters, best$Lower, best$Upper)
    need_refinement <- need_refinement || flags$Boundary
  }

  if (need_refinement) {
    refined <- TRUE
    for (s in specs) {
      starts <- s$Starts

      if (!is.null(best)) {
        if (all(best$Parameters >= s$Lower) && all(best$Parameters <= s$Upper)) {
          starts <- rbind(starts, best$Parameters)
        }
      }

      # Add the endpoints or corners to the original starting values.
      if (length(s$Lower) == 1L) {
        starts <- rbind(starts, s$Lower, s$Upper, (s$Lower + s$Upper) / 2)
      } else {
        starts <- rbind(
          starts,
          c(s$Lower[1], s$Lower[2]),
          c(s$Lower[1], s$Upper[2]),
          c(s$Upper[1], s$Lower[2]),
          c(s$Upper[1], s$Upper[2]),
          (s$Lower + s$Upper) / 2
        )
      }

      # A previous attempt can supply a feasible start even if it failed to converge.
      for (a in attempts) {
        if (
          is.finite(a$LogLik) &&
          all(a$Parameters >= s$Lower) &&
          all(a$Parameters <= s$Upper)
        ) {
          starts <- rbind(starts, a$Parameters)
        }
      }
      starts <- unique(starts)
      for (j in seq_len(nrow(starts))) {
        a <- optimization_attempt(
          start = starts[j, ],
          lower = s$Lower,
          upper = s$Upper,
          U = U,
          family_code = family_code,
          method = "nlminb",
          maxit = settings$RefinementIterations
        )
        attempts[[length(attempts) + 1L]] <- a
        feasible <- c(feasible, a$StartLogLik, a$LogLik)
      }
    }
    best <- best_attempt(attempts)
    best_feasible <- max(feasible)
  }

  if (is.null(best)) {
    return(
      list(
        Fit = NULL,
        Summary = data.frame(
          row,
          Observations = n,
          Par = NA_real_,
          Par2 = NA_real_,
          LogLik = NA_real_,
          AIC = NA_real_,
          BIC = NA_real_,
          EmpiricalTau = tau_empirical,
          EstimatedTau = NA_real_,
          ParameterBoundary = NA,
          LowerBoundary = NA,
          UpperBoundary = NA,
          FirstParameterBoundary = NA,
          SecondParameterBoundary = NA,
          NearZeroTau = NA,
          NearIndependence = NA,
          Valid = FALSE,
          EligibleForSelection = FALSE,
          InteriorEligible = FALSE,
          Convergence = 999L,
          Attempts = length(attempts),
          SuccessfulAttempts = 0L,
          BestFeasibleLogLik = best_feasible,
          FeasibleLikelihoodSatisfied = FALSE,
          Refined = refined,
          Status = "No converged solution",
          RuntimeSeconds = as.numeric(
            difftime(Sys.time(), model_started, units = "secs")
          )
        ),
        Attempts = attempts
      )
    )
  }

  p <- convert_parameters(best$Parameters, family_code)

  ll <- static_loglik(best$Parameters, U, family_code)

  tau <- tryCatch(model_tau(family_code, p$Par, p$Par2), error = function(e) NA_real_)

  flags <- boundary_flags(best$Parameters, best$Lower, best$Upper)

  # At zero correlation the Student-t copula still shares a common scale.
  near_zero_tau <- is.finite(tau) &&
    abs(tau) < settings$IndependenceTauTolerance
  near_independence <- family_code != 2L && near_zero_tau

  feasible_satisfied <- ll >= best_feasible - settings$LikelihoodTolerance

  # The Gaussian likelihood at zero correlation equals the independence likelihood.
  gaussian_nesting_satisfied <-
    family_code != 1L || ll >= -settings$LikelihoodTolerance

  valid <- isTRUE(best$Valid) &&
    is.finite(ll) &&
    is.finite(tau) &&
    abs(tau) <= 1 + 1e-10 &&
    feasible_satisfied &&
    gaussian_nesting_satisfied

  eligible <- valid

  # The interior comparison keeps the independence benchmark. For fitted
  # copulas it excludes boundary estimates and cases flagged as near independence.
  interior_eligible <- valid && !flags$Boundary && !near_independence
  status <- if (!valid) {
    "Numerical review required"
  } else if (flags$Boundary) {
    "Converged at boundary"
  } else {
    "Converged"
  }

  list(
    Fit = list(
      FamilyCode = family_code,
      Par = p$Par,
      Par2 = p$Par2,
      OptimizationParameters = best$Parameters,
      Lower = best$Lower,
      Upper = best$Upper,
      LogLik = ll,
      EstimatedTau = tau
    ),
    Summary = data.frame(
      row,
      Observations = n,
      Par = p$Par,
      Par2 = p$Par2,
      LogLik = ll,
      AIC = -2 * ll + 2 * k,
      BIC = -2 * ll + log(n) * k,
      EmpiricalTau = tau_empirical,
      EstimatedTau = tau,
      ParameterBoundary = flags$Boundary,
      LowerBoundary = flags$LowerBoundary,
      UpperBoundary = flags$UpperBoundary,
      FirstParameterBoundary = flags$FirstParameterBoundary,
      SecondParameterBoundary = flags$SecondParameterBoundary,
      NearZeroTau = near_zero_tau,
      NearIndependence = near_independence,
      Valid = valid,
      EligibleForSelection = eligible,
      InteriorEligible = interior_eligible,
      Convergence = best$Convergence,
      Attempts = length(attempts),
      SuccessfulAttempts = sum(vapply(attempts, function(x) x$Valid, logical(1))),
      BestFeasibleLogLik = best_feasible,
      FeasibleLikelihoodSatisfied = feasible_satisfied,
      Refined = refined,
      Status = status,
      RuntimeSeconds = as.numeric(difftime(Sys.time(), model_started, units = "secs"))
    ),
    Attempts = attempts
  )
}

################################################################################
# 6.5 Estimation Manifest
################################################################################

# Saved candidates depend on the input files, grid, numerical settings,
# software versions and estimation functions recorded here.
manifest <- list(
  MarginalCheckpointMD5 = marginal_md5,
  DirectCheckpointMD5 = direct_md5,
  OriginalMarginalMD5 = original_marginal_md5,
  Dates = as.character(dates),
  CandidateGrid = candidate_grid,
  Settings = settings,
  BaseSeed = base_seed,
  VineCopulaVersion = as.character(packageVersion("VineCopula")),
  RVersion = R.version.string,
  Recipe = lapply(
    list(
      parameter_specs,
      convert_parameters,
      boundary_flags,
      student_log_density,
      copula_log_density,
      static_loglik,
      static_objective,
      optimization_attempt,
      best_attempt,
      model_tau,
      estimate_static
    ),
    function(f) {
      list(Formals = formals(f), Body = deparse(body(f)))
    }
  )
)

manifest_path <- file.path(cpdir, "StaticEstimationManifest.rds")
old_manifest <- read_cached(manifest_path)
if (!is.null(old_manifest)) {
  stopifnot(identical(old_manifest, manifest))
} else {
  stopifnot(
    length(list.files(fit_dir, pattern = "\\.rds$")) == 0L,
    length(list.files(matched_dir, pattern = "\\.rds$")) == 0L
  )
  atomic_save_rds(manifest, manifest_path)
}

# Remove the previous completion record only after checking the manifest.
if (file.exists(completion)) {
  stopifnot(file.remove(completion))
}
manifest_md5 <- file_md5(manifest_path)
announce("Checked the estimation manifest.")

################################################################################
# 6.6 Estimation by Market Pair and Delivery Hour
################################################################################

static_fits <- setNames(vector("list", nrow(candidate_grid)), candidate_grid$ModelID)
static_results_list <- list()
static_attempt_list <- list()
estimation_started <- Sys.time()

cat("Marginal frameworks: BIC and AIC\n")
cat("Pair-hour series per framework:", length(pair_ids), "\n")
cat("Observations per pair-hour:", N, "\n")
cat("Candidate families:", nrow(copula_catalogue), "\n")
cat("Total candidate evaluations:", nrow(candidate_grid), "\n")
cat("Parameterized estimations:", sum(candidate_grid$K > 0), "\n")
cat("Independence evaluations:", sum(candidate_grid$K == 0), "\n")

for (i in seq_len(nrow(candidate_grid))) {
  row <- candidate_grid[i, , drop = FALSE]
  key <- row$ModelID
  framework <- row$Framework
  U <- pit_inputs[[framework]][[row$PairID]]

  path <- file.path(fit_dir, paste0(key, ".rds"))
  signature <- list(
    ManifestMD5 = manifest_md5,
    ModelID = key,
    U = U
  )

  # Check the saved fit against the current PITs and recompute its likelihood.
  cache <- read_cached(path)
  recovered <- FALSE
  if (
    !is.null(cache) &&
    identical(cache$Signature, signature) &&
    isTRUE(cache$Result$Summary$Valid)
  ) {
    s <- cache$Result$Summary
    p <- inverse_parameters(s$Par, s$Par2, s$FamilyCode, s$K)
    ll <- static_loglik(p, U, s$FamilyCode)
    recovered <- is.finite(ll) &&
      abs(ll - s$LogLik) < settings$LikelihoodTolerance
  }
  if (recovered) {
    result <- cache$Result
  } else {
    result <- estimate_static(row = row, U = U)

    atomic_save_rds(list(Signature = signature, Result = result), path)
  }

  static_fits[key] <- list(result$Fit)
  static_results_list[[key]] <- result$Summary
  static_attempt_list[[key]] <- attempt_table(result$Attempts, key, "Nominal")

  s <- result$Summary
  elapsed <- as.numeric(difftime(Sys.time(), estimation_started, units = "secs"))
  status <- if (recovered) {
    "Recovered"
  } else {
    s$Status
  }
  cat(
    sprintf(
      "%d/%d | %s | %s | LL: %s | BIC: %s | Elapsed: %.1f min\n",
      i,
      nrow(candidate_grid),
      key,
      status,
      ifelse(is.finite(s$LogLik), sprintf("%.3f", s$LogLik), "NA"),
      ifelse(is.finite(s$BIC), sprintf("%.3f", s$BIC), "NA"),
      elapsed / 60
    )
  )
  flush.console()
}

################################################################################
# 6.7 Candidate Estimates and Optimisation Attempts
################################################################################

static_results <- do.call(rbind, static_results_list)
rownames(static_results) <- NULL
static_attempts <- do.call(rbind, static_attempt_list)
rownames(static_attempts) <- NULL

write_table(static_results, "08_StaticCandidateResults")
write_table(static_attempts, "09_StaticOptimizationAttempts")
unresolved_static <- subset(static_results, !Valid)
write_table(unresolved_static, "10_UnresolvedStaticCandidates")

estimation_summary <- do.call(
  rbind,
  lapply(
    frameworks,
    function(framework) {
      d <- subset(static_results, Framework == framework)
      data.frame(
        Framework = framework,
        Candidates = nrow(d),
        Valid = sum(d$Valid),
        Invalid = sum(!d$Valid),
        Eligible = sum(d$EligibleForSelection),
        InteriorEligible = sum(d$InteriorEligible),
        Refined = sum(d$Refined),
        Boundary = sum(d$ParameterBoundary %in% TRUE & d$Valid),
        OptimizationAttempts = sum(d$Attempts)
      )
    }
  )
)
write_table(estimation_summary, "11_StaticEstimationSummary")

print(estimation_summary)


################################################################################
# 7. NUMERICAL DIAGNOSTICS AND MODEL SELECTION
################################################################################

################################################################################
# 7.1 Reconstructed Likelihoods and Information Criteria
################################################################################

stopifnot(
  nrow(static_results) == 4800L,
  !anyDuplicated(static_results$ModelID),
  setequal(static_results$ModelID, candidate_grid$ModelID),
  all(static_results$Observations == 731L)
)
valid_rows <- which(static_results$Valid)

likelihood_audit <- do.call(
  rbind,
  lapply(
    valid_rows,
    function(i) {
      s <- static_results[i, , drop = FALSE]
      U <- pit_inputs[[s$Framework]][[s$PairID]]
      p <- inverse_parameters(s$Par, s$Par2, s$FamilyCode, s$K)
      ll <- static_loglik(p, U, s$FamilyCode)
      data.frame(
        ModelID = s$ModelID,
        ReconstructedLogLik = ll,
        StoredLogLik = s$LogLik,
        LogLikDifference = ll - s$LogLik,
        AICDifference = (-2 * ll + 2 * s$K) - s$AIC,
        BICDifference = (-2 * ll + log(nrow(U)) * s$K) - s$BIC,
        FeasibleLikelihoodSatisfied =
          ll >= s$BestFeasibleLogLik - settings$LikelihoodTolerance
      )
    }
  )
)

stopifnot(
  all(abs(likelihood_audit$LogLikDifference) < settings$LikelihoodTolerance),
  all(abs(likelihood_audit$AICDifference) < 2 * settings$LikelihoodTolerance),
  all(abs(likelihood_audit$BICDifference) < 2 * settings$LikelihoodTolerance),
  all(likelihood_audit$FeasibleLikelihoodSatisfied)
)
write_table(likelihood_audit, "12_StaticLikelihoodAudit")

################################################################################
# 7.2 Gaussian Independence, Boundary Estimates and Near-Independence
################################################################################

gaussian_audit <- subset(static_results, FamilyCode == 1L)
gaussian_audit$IndependenceNestedSatisfied <-
  gaussian_audit$Valid & gaussian_audit$LogLik >= -settings$LikelihoodTolerance
write_table(gaussian_audit, "13_GaussianIndependenceAudit")

boundary_cases <- subset(static_results, Valid & ParameterBoundary)
write_table(boundary_cases, "14_StaticBoundaryCases")
near_independence_cases <- subset(
  static_results,
  Valid & FamilyCode != 0L & NearIndependence
)
write_table(near_independence_cases, "15_StaticNearIndependenceCases")

family_estimation_summary <- do.call(
  rbind,
  lapply(
    split(
      static_results,
      list(static_results$Framework, static_results$FamilyCode),
      drop = TRUE
    ),
    function(d) {
      data.frame(
        Framework = d$Framework[1],
        FamilyCode = d$FamilyCode[1],
        Family = d$Family[1],
        Candidates = nrow(d),
        Valid = sum(d$Valid),
        Invalid = sum(!d$Valid),
        Boundary = sum(d$ParameterBoundary %in% TRUE & d$Valid),
        Refined = sum(d$Refined),
        NearIndependence = sum(d$NearIndependence %in% TRUE & d$Valid)
      )
    }
  )
)
write_table(family_estimation_summary, "16_FamilyEstimationSummary")

# Resolve failed candidates before comparing models on the full grid.
if (nrow(unresolved_static) > 0L) {
  print(unresolved_static[c("ModelID", "Status", "LogLik", "BestFeasibleLogLik")])
  stop(
    paste(
      "Unresolved static copula candidates:",
      nrow(unresolved_static),
      ". Inspect 10_UnresolvedStaticCandidates.csv.",
      "All individual checkpoints have been retained."
    )
  )
}
stopifnot(all(gaussian_audit$IndependenceNestedSatisfied))
announce("Checked candidate likelihoods and information criteria.")

################################################################################
# 7.3 Selection Criteria and Tie-Breaking
################################################################################

# The main selection includes admissible boundary estimates. Compare
# this with the interior fits and repeat the selection without BB1.
select_static_model <- function(d, criterion, universe, policy) {
  if (universe == "Core") {
    d <- subset(d, CandidateGroup == "Core")
  }

  d <- if (policy == "Interior") {
    subset(d, InteriorEligible)
  } else {
    subset(d, EligibleForSelection)
  }
  stopifnot(nrow(d) > 0L)

  # Break ties by the number of parameters and then by family code.
  d <- d[order(d[[criterion]], d$K, d$FamilyCode), , drop = FALSE]
  winner <- d[1L, , drop = FALSE]
  winner$Criterion <- criterion
  winner$Universe <- universe
  winner$SelectionPolicy <- policy
  winner$EligibleCandidates <- nrow(d)
  winner$CriterionGap <- if (nrow(d) > 1L) {
    d[[criterion]][2] - d[[criterion]][1]
  } else {
    NA_real_
  }

  # Express the winning weight relative to all eligible candidates.
  w <- exp(-0.5 * (d[[criterion]] - min(d[[criterion]])))
  winner$SelectionWeight <- w[1] / sum(w)
  winner
}

################################################################################
# 7.4 Selections by Marginal Model and Copula Criterion
################################################################################

selection_list <- list()
for (framework in frameworks) {
  for (id in pair_ids) {
    d <- static_results[
      static_results$Framework == framework & static_results$PairID == id, ,
      drop = FALSE
    ]
    for (criterion in c("BIC", "AIC")) {
      for (universe in c("Full", "Core")) {
        for (policy in c("FullSupport", "Interior")) {
          key <- paste(framework, id, criterion, universe, policy, sep = "_")
          selection_list[[key]] <- select_static_model(d, criterion, universe, policy)
        }
      }
    }
  }
}

static_selections <- do.call(rbind, selection_list)
rownames(static_selections) <- NULL
stopifnot(
  nrow(static_selections) == 240L * 2L * 2L * 2L,
  all(static_selections$Valid)
)

# Hold the copula criterion at BIC when comparing BIC and AIC margins.
selected_static_bic <- subset(
  static_selections,
  Framework == "BIC" &
    Criterion == "BIC" &
    Universe == "Full" &
    SelectionPolicy == "FullSupport"
)
selected_static_aic_marginals <- subset(
  static_selections,
  Framework == "AIC" &
    Criterion == "BIC" &
    Universe == "Full" &
    SelectionPolicy == "FullSupport"
)

selected_static_core <- subset(
  static_selections,
  Framework == "BIC" &
    Criterion == "BIC" &
    Universe == "Core" &
    SelectionPolicy == "FullSupport"
)
selected_static_interior <- subset(
  static_selections,
  Framework == "BIC" &
    Criterion == "BIC" &
    Universe == "Full" &
    SelectionPolicy == "Interior"
)
stopifnot(
  nrow(selected_static_bic) == 120L,
  nrow(selected_static_aic_marginals) == 120L,
  nrow(selected_static_core) == 120L,
  nrow(selected_static_interior) == 120L
)

write_table(static_selections, "17_AllStaticSelections")
write_table(selected_static_bic, "18_SelectedStaticBIC")
write_table(selected_static_aic_marginals, "19_SelectedStaticAICMarginals")
write_table(selected_static_core, "20_SelectedStaticCore")
write_table(selected_static_interior, "21_SelectedStaticInterior")

selection_frequency <- as.data.frame(
  table(
    Framework = static_selections$Framework,
    Criterion = static_selections$Criterion,
    Universe = static_selections$Universe,
    Policy = static_selections$SelectionPolicy,
    Family = static_selections$Family
  )
)
write_table(selection_frequency, "22_StaticSelectionFrequency")
announce("Saved the static copula selections.")


################################################################################
# 8. RANK AND TAIL DEPENDENCE
################################################################################

################################################################################
# 8.1 Empirical and Model-Implied Kendall's Tau
################################################################################

static_dependence <- static_results[,
  c(
    "Framework",
    "ModelID",
    "PairID",
    "Pair",
    "PH",
    "FamilyCode",
    "Family",
    "BaseFamily",
    "Rotation",
    "Par",
    "Par2",
    "EmpiricalTau",
    "EstimatedTau",
    "BIC",
    "AIC",
    "ParameterBoundary"
  )
]
static_dependence$TauDifference <-
  static_dependence$EstimatedTau - static_dependence$EmpiricalTau
static_dependence$AbsoluteTauDifference <- abs(static_dependence$TauDifference)
write_table(static_dependence, "23_ModelImpliedKendallTau")

selected_dependence <- static_dependence[
  match(selected_static_bic$ModelID, static_dependence$ModelID), ,
  drop = FALSE
]
write_table(selected_dependence, "24_SelectedKendallTau")

################################################################################
# 8.2 Asymptotic Tail Coefficients and Rotations
################################################################################

student_tail <- function(rho, nu) {
  2 * pt(-sqrt((nu + 1) * (1 - rho) / (1 + rho)), df = nu + 1)
}

# Permute the four coefficients in the order LL, UU, LU and UL.
rotate_tails <- function(values, rotation) {
  ix <- switch(
    as.character(rotation),
    "0" = c(1L, 2L, 3L, 4L),
    "180" = c(2L, 1L, 4L, 3L),
    "90" = c(4L, 3L, 2L, 1L),
    "270" = c(3L, 4L, 1L, 2L)
  )
  setNames(as.numeric(values[ix]), tail_configurations)
}

asymptotic_tail <- function(family_code, par, par2 = 0) {
  result <- setNames(rep(0, 4), tail_configurations)

  if (family_code %in% c(0L, 1L, 5L)) {
    return(result)
  }

  # Changing the sign of rho gives the opposite-tail coefficient.
  if (family_code == 2L) {
    same <- student_tail(par, par2)
    opposite <- student_tail(-par, par2)
    return(c(LL = same, UU = same, LU = opposite, UL = opposite))
  }

  base <- family_code %% 10L
  rotation <- switch(
    as.character(family_code %/% 10L),
    "0" = 0L,
    "1" = 180L,
    "2" = 90L,
    "3" = 270L
  )
  theta <- abs(par)
  delta <- abs(par2)

  if (base == 3L) {
    result["LL"] <- 2^(-1 / theta)
  }

  if (base %in% c(4L, 6L)) {
    result["UU"] <- 2 - 2^(1 / theta)
  }

  if (base == 7L) {
    result["LL"] <- 2^(-1 / (theta * delta))
    result["UU"] <- 2 - 2^(1 / delta)
  }
  rotate_tails(result, rotation)
}

################################################################################
# 8.3 Tail Coefficients for All Candidates and Selected Models
################################################################################

tail_matrix <- t(
  vapply(
    seq_len(nrow(static_results)),
    function(i) {
      s <- static_results[i, ]
      asymptotic_tail(s$FamilyCode, s$Par, s$Par2)
    },
    numeric(4)
  )
)
colnames(tail_matrix) <- c("LambdaLL", "LambdaUU", "LambdaLU", "LambdaUL")
static_tail_dependence <- cbind(static_dependence, as.data.frame(tail_matrix))
stopifnot(
  all(is.finite(tail_matrix)),
  all(tail_matrix >= 0),
  all(tail_matrix <= 1)
)

tail_package_audit <- do.call(
  rbind,
  lapply(
    seq_len(nrow(static_tail_dependence)),
    function(i) {
      s <- static_tail_dependence[i, ]
      package <- if (s$FamilyCode == 0L) {
        list(lower = 0, upper = 0)
      } else {
        VineCopula::BiCopPar2TailDep(
          family = s$FamilyCode,
          par = s$Par,
          par2 = s$Par2
        )
      }
      data.frame(
        ModelID = s$ModelID,
        LowerCalculated = s$LambdaLL,
        LowerPackage = package$lower,
        UpperCalculated = s$LambdaUU,
        UpperPackage = package$upper,
        LowerDifference = s$LambdaLL - package$lower,
        UpperDifference = s$LambdaUU - package$upper
      )
    }
  )
)
write_table(tail_package_audit, "25_TailCoefficientValidation")
stopifnot(
  all(abs(tail_package_audit$LowerDifference) < 1e-7),
  all(abs(tail_package_audit$UpperDifference) < 1e-7)
)

write_table(static_tail_dependence, "26_StaticAsymptoticTailDependence")
selected_static_tail <- static_tail_dependence[
  match(selected_static_bic$ModelID, static_tail_dependence$ModelID), ,
  drop = FALSE
]
write_table(selected_static_tail, "27_SelectedAsymptoticTailDependence")
announce("Checked the asymptotic tail coefficients.")

################################################################################
# 8.4 Joint Tail Probabilities at Finite Thresholds
################################################################################

# Integrate the conditional probability over the first marginal tail.
# This gives the joint probability for a Gaussian or Student-t copula.
elliptical_joint_tail <- function(a, rho, nu = NULL) {
  if (is.null(nu)) {
    q <- qnorm(a)
    result <- integrate(
      function(x) {
        dnorm(x) * pnorm((q - rho * x) / sqrt(1 - rho^2))
      },
      lower = -Inf,
      upper = q,
      subdivisions = 500L,
      rel.tol = 1e-9,
      abs.tol = 1e-12
    )$value
  } else {
    q <- qt(a, df = nu)
    result <- integrate(
      function(x) {
        conditional_scale <- sqrt((nu + x^2) * (1 - rho^2) / (nu + 1))
        dt(x, df = nu) * pt((q - rho * x) / conditional_scale, df = nu + 1)
      },
      lower = -Inf,
      upper = q,
      subdivisions = 500L,
      rel.tol = 1e-9,
      abs.tol = 1e-12
    )$value
  }
  result
}

model_joint_tail <- function(a, family_code, par, par2) {
  stopifnot(a > 0, a < 0.5)

  if (family_code == 0L) {
    return(setNames(rep(a^2, 4), tail_configurations))
  }

  if (family_code %in% c(1L, 2L)) {
    nu <- if (family_code == 2L) {
      par2
    } else {
      NULL
    }
    same <- elliptical_joint_tail(a, par, nu)
    opposite <- elliptical_joint_tail(a, -par, nu)
    result <- c(LL = same, UU = same, LU = opposite, UL = opposite)
  } else {
    # Evaluate the copula at the four corners defined by a and 1 - a.
    values <- VineCopula::BiCopCDF(
      u1 = c(a, 1 - a, a, 1 - a),
      u2 = c(a, 1 - a, 1 - a, a),
      family = family_code,
      par = par,
      par2 = par2
    )
    result <- c(
      LL = values[1],
      UU = 2 * a - 1 + values[2],
      LU = a - values[3],
      UL = a - values[4]
    )
  }

  stopifnot(
    all(is.finite(result)),
    all(result >= -1e-8),
    all(result <= a + 1e-8)
  )

  # Remove rounding error only after checking the probability bounds.
  result <- pmin(a, pmax(0, result))
  setNames(as.numeric(result), tail_configurations)
}

stopifnot(max(abs(model_joint_tail(0.05, 1L, 0, 0) - 0.05^2)) < 1e-9)

################################################################################
# 8.5 Observed and Fitted Joint Tail Probabilities
################################################################################

# Evaluate each selected model once, even if several rules select it.
selected_unique_ids <- unique(static_selections$ModelID)
finite_tail_models <- static_results[
  match(selected_unique_ids, static_results$ModelID), ,
  drop = FALSE
]
finite_tail_results <- list()

for (i in seq_len(nrow(finite_tail_models))) {
  s <- finite_tail_models[i, , drop = FALSE]
  U <- pit_inputs[[s$Framework]][[s$PairID]]
  finite_tail_results[[s$ModelID]] <- do.call(
    rbind,
    lapply(
      tail_thresholds,
      function(a) {
        p_model <- model_joint_tail(a, s$FamilyCode, s$Par, s$Par2)
        p_empirical <- empirical_tail(U, a)
        data.frame(
          Framework = s$Framework,
          ModelID = s$ModelID,
          PairID = s$PairID,
          Pair = s$Pair,
          PH = s$PH,
          FamilyCode = s$FamilyCode,
          Family = s$Family,
          Threshold = a,
          Tail = tail_configurations,
          ModelJointProbability = as.numeric(p_model),
          EmpiricalJointProbability = as.numeric(p_empirical),
          IndependenceProbability = a^2,
          ModelTailConcentration = as.numeric(p_model) / a,
          EmpiricalTailConcentration = as.numeric(p_empirical) / a,
          JointProbabilityDifference = as.numeric(p_model - p_empirical)
        )
      }
    )
  )
}

finite_tail_results <- do.call(rbind, finite_tail_results)
rownames(finite_tail_results) <- NULL
write_table(finite_tail_results, "28_FiniteThresholdTailDependence")

selected_finite_tails <- subset(
  finite_tail_results,
  ModelID %in% selected_static_bic$ModelID
)
stopifnot(nrow(selected_finite_tails) == 120L * 4L * 4L)
write_table(selected_finite_tails, "29_SelectedFiniteTailDependence")
announce("Saved the joint tail probabilities at all four thresholds.")


################################################################################
# 9. STATIC BENCHMARKS FOR GAS COPULAS
################################################################################

################################################################################
# 9.1 Parameter Bounds for a Constant GAS State
################################################################################

# With a zero score coefficient and an initial state equal to its mean,
# the GAS state remains constant. Transform the bounds on that mean to
# obtain the range of the first copula parameter.
gas_link <- function(f, family_code, lower, upper) {
  if (family_code %in% c(1L, 2L)) {
    return(upper * tanh(f))
  }
  lower + (upper - lower) * plogis(f)
}

matched_catalogue <- subset(copula_catalogue, GASEligible)
support_table <- do.call(
  rbind,
  lapply(
    seq_len(nrow(matched_catalogue)),
    function(i) {
      row <- matched_catalogue[i, ]
      s <- parameter_specs(row$BaseFamily, empirical_tau = 0.5)[[1]]
      data.frame(
        FamilyCode = row$FamilyCode,
        Family = row$Family,
        BaseFamily = row$BaseFamily,
        K = row$K,
        NominalLower = s$Lower[1],
        NominalUpper = s$Upper[1],
        ConstantGASLower = gas_link(
          settings$GASMuBounds[1],
          row$FamilyCode,
          s$Lower[1],
          s$Upper[1]
        ),
        ConstantGASUpper = gas_link(
          settings$GASMuBounds[2],
          row$FamilyCode,
          s$Lower[1],
          s$Upper[1]
        ),
        SecondParameterLower = if (row$K == 2L) {
          s$Lower[2]
        } else {
          NA_real_
        },
        SecondParameterUpper = if (row$K == 2L) {
          s$Upper[2]
        } else {
          NA_real_
        }
      )
    }
  )
)
write_table(support_table, "30_MatchedGASParameterSupports")

################################################################################
# 9.2 Candidates Shared with Script 06
################################################################################

# Ten eligible specifications per pair and hour give 2,400 comparisons
# across the two sets of marginal models.
matched_grid <- subset(candidate_grid, GASEligible)
stopifnot(nrow(matched_grid) == 2400L)
matched_fits <- list()
matched_results_list <- list()
matched_attempts_list <- list()

# Allow for rounding when checking the bounds.
support_tolerance <- 1e-12

################################################################################
# 9.3 Static Fits Within the GAS Parameter Bounds
################################################################################

for (i in seq_len(nrow(matched_grid))) {
  row <- matched_grid[i, , drop = FALSE]
  key <- row$ModelID
  U <- pit_inputs[[row$Framework]][[row$PairID]]
  original <- static_results[match(key, static_results$ModelID), , drop = FALSE]
  stopifnot(nrow(original) == 1L, original$Valid)

  specs <- parameter_specs(row$BaseFamily, original$EmpiricalTau)
  stopifnot(length(specs) == 1L)
  s <- specs[[1]]

  # Only the first parameter varies with the GAS state.
  s$Lower[1] <- gas_link(
    settings$GASMuBounds[1],
    row$FamilyCode,
    specs[[1]]$Lower[1],
    specs[[1]]$Upper[1]
  )
  s$Upper[1] <- gas_link(
    settings$GASMuBounds[2],
    row$FamilyCode,
    specs[[1]]$Lower[1],
    specs[[1]]$Upper[1]
  )

  original_parameters <- inverse_parameters(
    original$Par,
    original$Par2,
    row$FamilyCode,
    row$K
  )

  projected <- pmax(s$Lower, pmin(s$Upper, original_parameters))

  # Use the projected likelihood as a feasible lower bound for the refit.
  projected_ll <- static_loglik(projected, U, row$FamilyCode)

  feasible_original <- all(original_parameters >= s$Lower - support_tolerance) &&
    all(original_parameters <= s$Upper + support_tolerance)

  projection_difference <- max(abs(projected - original_parameters))

  path <- file.path(matched_dir, paste0(key, "_Matched.rds"))
  signature <- list(
    ManifestMD5 = manifest_md5,
    ModelID = key,
    OriginalParameters = original_parameters,
    OriginalLogLik = original$LogLik,
    Lower = s$Lower,
    Upper = s$Upper,
    U = U,
    MatchedRecipeVersion = 1L
  )

  # Reuse the static fit when projection leaves its parameters unchanged.
  if (feasible_original && projection_difference == 0) {
    matched <- original
    matched_fit <- static_fits[[key]]
    matched_fit$Lower <- s$Lower
    matched_fit$Upper <- s$Upper
    matched_attempts <- list()
    method <- "Nominal solution reused"
  } else {
    cache <- read_cached(path)
    recovered <- FALSE
    if (
      !is.null(cache) &&
      identical(cache$Signature, signature) &&
      isTRUE(cache$Result$Summary$Valid)
    ) {
      cached_summary <- cache$Result$Summary
      p <- inverse_parameters(
        cached_summary$Par,
        cached_summary$Par2,
        row$FamilyCode,
        row$K
      )
      ll <- static_loglik(p, U, row$FamilyCode)
      recovered <- all(p >= s$Lower) &&
        all(p <= s$Upper) &&
        is.finite(ll) &&
        abs(ll - cached_summary$LogLik) < settings$LikelihoodTolerance
    }
    if (recovered) {
      result <- cache$Result
      method <- "Matched checkpoint recovered"
    } else {
      # Refit within the GAS bounds using the projected estimate as an extra start.
      result <- estimate_static(
        row = row,
        U = U,
        custom_specs = list(s),
        extra_start = projected
      )
      atomic_save_rds(list(Signature = signature, Result = result), path)
      method <- "Matched support re-estimated"
    }
    matched <- result$Summary
    matched_fit <- result$Fit
    matched_attempts <- result$Attempts
  }

  if (isTRUE(matched$Valid)) {
    matched_parameters <- inverse_parameters(
      matched$Par,
      matched$Par2,
      row$FamilyCode,
      row$K
    )
    matched_ll <- static_loglik(matched_parameters, U, row$FamilyCode)

    flags <- boundary_flags(matched_parameters, s$Lower, s$Upper)
    matched$ParameterBoundary <- flags$Boundary
    matched$LowerBoundary <- flags$LowerBoundary
    matched$UpperBoundary <- flags$UpperBoundary
    matched$FirstParameterBoundary <- flags$FirstParameterBoundary
    matched$SecondParameterBoundary <- flags$SecondParameterBoundary
    matched$InteriorEligible <-
      matched$Valid && !flags$Boundary && !matched$NearIndependence

    support_valid <- all(matched_parameters >= s$Lower - support_tolerance) &&
      all(matched_parameters <= s$Upper + support_tolerance)
    projection_satisfied <- matched_ll >= projected_ll - settings$LikelihoodTolerance
    nominal_dominance_satisfied <-
      original$LogLik >= matched_ll - settings$LikelihoodTolerance
    likelihood_reproduced <-
      abs(matched_ll - matched$LogLik) < settings$LikelihoodTolerance

    # Invert the link to find the constant GAS state for the fitted parameter.
    if (row$FamilyCode %in% c(1L, 2L)) {
      ratio <- matched_parameters[1] / specs[[1]]$Upper[1]
      mu_raw <- atanh(max(-1, min(1, ratio)))
    } else {
      probability <- (
        matched_parameters[1] - specs[[1]]$Lower[1]
      ) / (specs[[1]]$Upper[1] - specs[[1]]$Lower[1])
      mu_raw <- qlogis(max(0, min(1, probability)))
    }

    mu_start <- max(settings$GASMuBounds[1], min(settings$GASMuBounds[2], mu_raw))

    # Check that the bounded state reproduces the matched likelihood.
    linked_parameter <- gas_link(
      mu_start,
      row$FamilyCode,
      specs[[1]]$Lower[1],
      specs[[1]]$Upper[1]
    )
    linked_parameters <- matched_parameters
    linked_parameters[1] <- linked_parameter
    linked_ll <- static_loglik(linked_parameters, U, row$FamilyCode)
    link_satisfied <- is.finite(linked_ll) &&
      abs(linked_ll - matched_ll) <= settings$LikelihoodTolerance
  } else {
    matched_ll <- NA_real_
    support_valid <- FALSE
    projection_satisfied <- FALSE
    nominal_dominance_satisfied <- FALSE
    likelihood_reproduced <- FALSE
    mu_raw <- NA_real_
    mu_start <- NA_real_
    linked_parameter <- NA_real_
    linked_ll <- NA_real_
    link_satisfied <- FALSE
  }

  matched$NominalLogLik <- original$LogLik
  matched$ProjectedNominalLogLik <- projected_ll
  matched$OriginalParametersFeasible <- feasible_original
  matched$ProjectionDifference <- projection_difference
  matched$MatchedLower <- s$Lower[1]
  matched$MatchedUpper <- s$Upper[1]
  matched$MatchedSecondLower <- if (row$K == 2L) {
    s$Lower[2]
  } else {
    NA_real_
  }
  matched$MatchedSecondUpper <- if (row$K == 2L) {
    s$Upper[2]
  } else {
    NA_real_
  }
  matched$SupportValid <- support_valid
  matched$ProjectionLikelihoodSatisfied <- projection_satisfied
  matched$NominalDominanceSatisfied <- nominal_dominance_satisfied
  matched$LikelihoodReproduced <- likelihood_reproduced
  matched$GASMuRaw <- mu_raw
  matched$GASMuStart <- mu_start
  matched$GASLinkedParameter <- linked_parameter
  matched$GASConstantLogLik <- linked_ll
  matched$GASLinkSatisfied <- link_satisfied
  matched$MatchedMethod <- method
  matched$MatchedValid <- isTRUE(matched$Valid) &&
    support_valid &&
    projection_satisfied &&
    nominal_dominance_satisfied &&
    likelihood_reproduced &&
    link_satisfied

  matched_results_list[[key]] <- matched
  matched_fits[key] <- list(matched_fit)
  matched_attempts_list[[key]] <- attempt_table(matched_attempts, key, "Matched")

  cat(
    sprintf(
      "Matched %d/%d | %s | %s | Valid: %s\n",
      i,
      nrow(matched_grid),
      key,
      method,
      matched$MatchedValid
    )
  )
  flush.console()
}

################################################################################
# 9.4 Likelihood and Parameter Checks
################################################################################

matched_results <- do.call(rbind, matched_results_list)
rownames(matched_results) <- NULL
matched_attempts <- do.call(rbind, matched_attempts_list)
write_table(matched_results, "31_MatchedStaticResults")
write_table(matched_attempts, "32_MatchedOptimizationAttempts")

matched_failures <- subset(matched_results, !MatchedValid)
write_table(matched_failures, "33_MatchedSupportFailures")

matched_summary <- do.call(
  rbind,
  lapply(
    frameworks,
    function(framework) {
      d <- subset(matched_results, Framework == framework)
      data.frame(
        Framework = framework,
        Candidates = nrow(d),
        Valid = sum(d$MatchedValid),
        Invalid = sum(!d$MatchedValid),
        NominalReused = sum(d$MatchedMethod == "Nominal solution reused"),
        ReestimatedOrRecovered = sum(d$MatchedMethod != "Nominal solution reused"),
        Projected = sum(d$ProjectionDifference > 0),
        NominalDominanceViolations = sum(!d$NominalDominanceSatisfied),
        GASLinkViolations = sum(!d$GASLinkSatisfied),
        MaximumAbsoluteLikelihoodDifference =
          max(abs(d$NominalLogLik - d$LogLik), na.rm = TRUE)
      )
    }
  )
)
write_table(matched_summary, "34_MatchedSupportSummary")
print(matched_summary)

if (nrow(matched_failures) > 0L) {
  print(
    matched_failures[
      c(
        "ModelID",
        "SupportValid",
        "ProjectionLikelihoodSatisfied",
        "NominalDominanceSatisfied",
        "LikelihoodReproduced",
        "GASLinkSatisfied"
      )
    ]
  )
  stop(
    paste(
      "Matched-support audit contains",
      nrow(matched_failures),
      "unresolved inconsistencies."
    )
  )
}
announce("Checked the static benchmarks for Script 06.")


################################################################################
# 10. SENSITIVITY TO MODEL SELECTION
################################################################################

################################################################################
# 10.1 Matching the Two Sets of Marginal Models
################################################################################

# Compare the same market pair and delivery hour under both sets of PITs.
# Use BIC to select the copula in both cases.
bic_selected <- selected_static_bic
aic_selected <- selected_static_aic_marginals
aic_selected <- aic_selected[
  match(bic_selected$PairID, aic_selected$PairID), ,
  drop = FALSE
]
stopifnot(
  identical(as.character(bic_selected$PairID), as.character(aic_selected$PairID))
)

bic_tail <- static_tail_dependence[
  match(bic_selected$ModelID, static_tail_dependence$ModelID), ,
  drop = FALSE
]
aic_tail <- static_tail_dependence[
  match(aic_selected$ModelID, static_tail_dependence$ModelID), ,
  drop = FALSE
]

################################################################################
# 10.2 Changes in Rank and Tail Dependence
################################################################################

marginal_sensitivity <- data.frame(
  PairID = bic_selected$PairID,
  Pair = bic_selected$Pair,
  PH = bic_selected$PH,
  BICMarginalFamily = bic_selected$Family,
  AICMarginalFamily = aic_selected$Family,
  SameFamily = bic_selected$FamilyCode == aic_selected$FamilyCode,
  SameBaseFamily = bic_selected$BaseFamily == aic_selected$BaseFamily,
  BICEmpiricalTau = bic_selected$EmpiricalTau,
  AICEmpiricalTau = aic_selected$EmpiricalTau,
  BICEstimatedTau = bic_selected$EstimatedTau,
  AICEstimatedTau = aic_selected$EstimatedTau,
  TauDifference = aic_selected$EstimatedTau - bic_selected$EstimatedTau,
  BICLambdaLL = bic_tail$LambdaLL,
  AICLambdaLL = aic_tail$LambdaLL,
  BICLambdaUU = bic_tail$LambdaUU,
  AICLambdaUU = aic_tail$LambdaUU,
  BICLambdaLU = bic_tail$LambdaLU,
  AICLambdaLU = aic_tail$LambdaLU,
  BICLambdaUL = bic_tail$LambdaUL,
  AICLambdaUL = aic_tail$LambdaUL
)
for (tail in tail_configurations) {
  marginal_sensitivity[[paste0("DeltaLambda", tail)]] <-
    marginal_sensitivity[[paste0("AICLambda", tail)]] -
    marginal_sensitivity[[paste0("BICLambda", tail)]]
}
write_table(marginal_sensitivity, "35_MarginalSpecificationSensitivity")

marginal_sensitivity_summary <- do.call(
  rbind,
  lapply(
    split(marginal_sensitivity, marginal_sensitivity$Pair),
    function(d) {
      data.frame(
        Pair = d$Pair[1],
        DeliveryHours = nrow(d),
        SameFamily = sum(d$SameFamily),
        SameBaseFamily = sum(d$SameBaseFamily),
        MeanAbsoluteTauDifference = mean(abs(d$TauDifference)),
        MeanAbsoluteLambdaLLDifference = mean(abs(d$DeltaLambdaLL)),
        MeanAbsoluteLambdaUUDifference = mean(abs(d$DeltaLambdaUU)),
        MeanAbsoluteLambdaLUDifference = mean(abs(d$DeltaLambdaLU)),
        MeanAbsoluteLambdaULDifference = mean(abs(d$DeltaLambdaUL))
      )
    }
  )
)
write_table(marginal_sensitivity_summary, "36_MarginalSensitivitySummary")

################################################################################
# 10.3 Restricting Selection to Interior Estimates
################################################################################

interior_comparison <- merge(
  selected_static_bic[,
    c("PairID", "FamilyCode", "Family", "BIC", "ParameterBoundary")
  ],
  selected_static_interior[, c("PairID", "FamilyCode", "Family", "BIC")],
  by = "PairID",
  suffixes = c("Full", "Interior")
)

interior_comparison$SameFamily <-
  interior_comparison$FamilyCodeFull == interior_comparison$FamilyCodeInterior
interior_comparison$BICCostOfInteriorRestriction <-
  interior_comparison$BICInterior - interior_comparison$BICFull
stopifnot(all(interior_comparison$BICCostOfInteriorRestriction >= -1e-8))
write_table(interior_comparison, "37_InteriorSelectionSensitivity")
announce("Compared marginal selection criteria and parameter restrictions.")


################################################################################
# 11. FIGURES
################################################################################

################################################################################
# 11.1 Empirical and Fitted Kendall's Tau
################################################################################

pair_levels <- paste(local_zones, "DE", sep = "-")
d <- subset(empirical_dependence, Framework == "BIC")
d$Pair <- factor(d$Pair, levels = pair_levels)

p <- ggplot(d, aes(PH, Pair, fill = KendallTau)) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0, limits = c(-1, 1)) +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Kendall's tau")
plot_save(p, "01_EmpiricalKendallTau")

p <- ggplot(selected_dependence, aes(PH, Pair, fill = EstimatedTau)) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0, limits = c(-1, 1)) +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Kendall's tau")
plot_save(p, "02_SelectedKendallTau")

################################################################################
# 11.2 Selected Families by Market Pair and Delivery Hour
################################################################################

p <- ggplot(selected_static_bic, aes(PH, Pair, fill = Family)) +
  geom_tile(colour = "white", linewidth = 0.15) +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Selected copula")
plot_save(p, "03_SelectedCopulaFamilies", w = 14, h = 7)

d <- as.data.frame(
  table(Pair = selected_static_bic$Pair, Family = selected_static_bic$Family)
)
p <- ggplot(d, aes(Pair, Freq, fill = Family)) +
  geom_col() +
  theme_bw() +
  labs(x = NULL, y = "Selected delivery hours", fill = "Copula family")
plot_save(p, "04_SelectedFamilyFrequency")

################################################################################
# 11.3 Tail Dependence and Asymmetry
################################################################################

tail_long <- do.call(
  rbind,
  lapply(
    tail_configurations,
    function(tail) {
      data.frame(
        PairID = selected_static_tail$PairID,
        Pair = selected_static_tail$Pair,
        PH = selected_static_tail$PH,
        Tail = tail,
        Lambda = selected_static_tail[[paste0("Lambda", tail)]]
      )
    }
  )
)
p <- ggplot(tail_long, aes(PH, Pair, fill = Lambda)) +
  geom_tile() +
  facet_wrap(~ Tail, ncol = 2) +
  scale_fill_viridis_c(limits = c(0, 1)) +
  scale_x_continuous(breaks = seq(1, 24, 2)) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Tail dependence")
plot_save(p, "05_AsymptoticTailDependence", w = 14, h = 9)

d <- selected_static_tail
d$TailAsymmetry <- d$LambdaUU - d$LambdaLL
p <- ggplot(d, aes(PH, Pair, fill = TailAsymmetry)) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0, limits = c(-1, 1)) +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Upper minus lower")
plot_save(p, "06_TailDependenceAsymmetry")

################################################################################
# 11.4 Calibration of Joint Tail Probabilities
################################################################################

d <- subset(selected_finite_tails, Threshold == primary_tail_threshold)
p <- ggplot(d, aes(EmpiricalJointProbability, ModelJointProbability, colour = Pair)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2) +
  geom_point(alpha = 0.7, size = 1.6) +
  facet_wrap(~ Tail, ncol = 2) +
  coord_equal(xlim = c(0, 0.05), ylim = c(0, 0.05)) +
  theme_bw() +
  labs(
    x = "Empirical joint tail probability",
    y = "Model-implied joint tail probability",
    colour = "Market pair"
  )
plot_save(p, "07_FiniteTailProbabilityCalibration", w = 12, h = 9)

################################################################################
# 11.5 Sensitivity to Marginal Model Selection
################################################################################

p <- ggplot(marginal_sensitivity, aes(PH, Pair, fill = TauDifference)) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0) +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "AIC minus BIC tau")
plot_save(p, "08_MarginalSensitivityKendallTau")

p <- ggplot(marginal_sensitivity, aes(PH, Pair, fill = DeltaLambdaUL)) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0) +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "AIC minus BIC UL")
plot_save(p, "09_MarginalSensitivityUpperOppositeTail")
announce("Saved the static copula figures.")


################################################################################
# 12. FINAL VALIDATION AND CHECKPOINT
################################################################################

################################################################################
# 12.1 Candidate Counts, Model Selections and Source Files
################################################################################

stopifnot(
  nrow(static_results) == 4800L,
  length(static_fits) == 4800L,
  all(static_results$Valid),
  all(static_results$EligibleForSelection),
  all(static_results$FeasibleLikelihoodSatisfied),
  nrow(unresolved_static) == 0L,
  nrow(static_selections) == 1920L,
  nrow(static_tail_dependence) == 4800L,
  nrow(selected_static_tail) == 120L,
  nrow(selected_finite_tails) == 1920L
)

stopifnot(
  all(table(static_results$Framework, static_results$PairID) == 20L),
  all(table(matched_results$Framework, matched_results$PairID) == 10L),
  nrow(matched_results) == 2400L,
  all(matched_results$MatchedValid),
  all(matched_results$GASLinkSatisfied),
  nrow(matched_failures) == 0L
)

stopifnot(
  nrow(selected_static_bic) == 120L,
  nrow(selected_static_aic_marginals) == 120L,
  nrow(selected_static_core) == 120L,
  nrow(selected_static_interior) == 120L,
  setequal(selected_static_bic$PairID, pair_ids),
  setequal(selected_static_aic_marginals$PairID, pair_ids)
)

stopifnot(
  identical(file_md5(marginal_checkpoint), marginal_md5),
  identical(file_md5(original_marginal_path), original_marginal_md5),
  identical(file_md5(direct_checkpoint), direct_md5)
)

################################################################################
# 12.2 Static Bivariate Copula Checkpoint
################################################################################

static_checkpoint <- list(
  CandidateCatalogue = copula_catalogue,
  CandidateGrid = candidate_grid,
  CandidateResults = static_results,
  StaticFits = static_fits,
  OptimizationAttempts = static_attempts,
  EmpiricalDependence = empirical_dependence,
  EmpiricalTailResults = empirical_tail_results,
  PITValidation = pit_audit,
  LikelihoodAudit = likelihood_audit,
  GaussianIndependenceAudit = gaussian_audit,
  EstimationSummary = estimation_summary,
  FamilyEstimationSummary = family_estimation_summary,
  AllSelections = static_selections,
  SelectedStaticBIC = selected_static_bic,
  SelectedStaticAICMarginals = selected_static_aic_marginals,
  SelectedStaticCore = selected_static_core,
  SelectedStaticInterior = selected_static_interior,
  Dependence = static_dependence,
  TailDependence = static_tail_dependence,
  FiniteTailResults = finite_tail_results,
  MatchedSupportTable = support_table,
  MatchedStaticResults = matched_results,
  MatchedStaticFits = matched_fits,
  MatchedSupportSummary = matched_summary,
  MatchedOptimizationAttempts = matched_attempts,
  MarginalSensitivity = marginal_sensitivity,
  MarginalSensitivitySummary = marginal_sensitivity_summary,
  InteriorSelectionSensitivity = interior_comparison,
  Settings = settings,
  GASFamilyCodes = gas_family_codes,
  Dates = dates,
  PairIDs = pair_ids,
  MarginalFrameworks = frameworks,
  MarginalCheckpoint = marginal_checkpoint,
  MarginalCheckpointMD5 = marginal_md5,
  DirectCheckpointMD5 = direct_md5,
  EstimationManifestMD5 = manifest_md5,
  EstimationCompleted = TRUE,
  MatchedSupportCompleted = TRUE,
  NumericalValidationCompleted = TRUE,
  OutOfSampleUsed = FALSE
)

static_checkpoint_path <- file.path(cpdir, "StaticBivariateCopulaCheckpoint.rds")
atomic_save_rds(static_checkpoint, static_checkpoint_path)
static_checkpoint_md5 <- file_md5(static_checkpoint_path)

final_check <- readRDS(static_checkpoint_path)
stopifnot(
  isTRUE(final_check$EstimationCompleted),
  isTRUE(final_check$MatchedSupportCompleted),
  isTRUE(final_check$NumericalValidationCompleted),
  nrow(final_check$CandidateResults) == 4800L,
  nrow(final_check$MatchedStaticResults) == 2400L,
  identical(final_check$MarginalCheckpointMD5, marginal_md5),
  identical(final_check$CandidateResults, static_results)
)
rm(final_check)
invisible(gc())

################################################################################
# 12.3 Estimation Summary and Completion Record
################################################################################

summary05 <- data.frame(
  Script = "05_StaticBivariateCopulas",
  Completed = TRUE,
  MarketPairs = length(local_zones),
  DeliveryHours = length(hours),
  PairHourSeries = length(pair_ids),
  MarginalFrameworks = length(frameworks),
  EstimationObservations = N,
  CandidateFamilies = nrow(copula_catalogue),
  TotalCandidates = nrow(static_results),
  IndependenceEvaluations = sum(static_results$FamilyCode == 0L),
  ParameterizedModels = sum(static_results$K > 0L),
  ValidCandidates = sum(static_results$Valid),
  InvalidCandidates = sum(!static_results$Valid),
  NumericallyRefined = sum(static_results$Refined),
  BoundaryCandidates = sum(static_results$ParameterBoundary),
  BICMarginalCandidates = sum(static_results$Framework == "BIC"),
  AICMarginalCandidates = sum(static_results$Framework == "AIC"),
  PrimaryStaticSelections = nrow(selected_static_bic),
  AICMarginalSelections = nrow(selected_static_aic_marginals),
  SelectedBoundaryModels = sum(selected_static_bic$ParameterBoundary),
  CoreSelections = nrow(selected_static_core),
  InteriorSelections = nrow(selected_static_interior),
  MatchedSupportModels = nrow(matched_results),
  ValidMatchedModels = sum(matched_results$MatchedValid),
  MatchedNominalReused = sum(
    matched_results$MatchedMethod == "Nominal solution reused"
  ),
  MatchedReestimatedOrRecovered = sum(
    matched_results$MatchedMethod !=
      "Nominal solution reused"
  ),
  SameFamilyBICAICMarginals = sum(marginal_sensitivity$SameFamily),
  SameBaseFamilyBICAICMarginals = sum(marginal_sensitivity$SameBaseFamily),
  SameFullInteriorFamily = sum(interior_comparison$SameFamily),
  MarginalCheckpointChanged = FALSE,
  DirectCheckpointChanged = FALSE,
  OutOfSampleUsed = FALSE,
  RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
  CheckpointMD5 = static_checkpoint_md5
)

write_table(summary05, "38_FinalSummary")
capture.output(sessionInfo(), file = file.path(out, "SessionInfo.txt"))
write.csv(summary05, completion, row.names = FALSE)

################################################################################
# 12.4 Selected Families and Dependence Measures
################################################################################

print(table(selected_static_bic$Pair, selected_static_bic$Family))
cat("\nOverall primary family selections:\n")
print(sort(table(selected_static_bic$Family), decreasing = TRUE))
cat("\nSelected model BIC gaps:\n")
print(summary(selected_static_bic$CriterionGap))

print(marginal_sensitivity_summary)

print(tapply(selected_static_bic$EstimatedTau, selected_static_bic$Pair, summary))

print(
  aggregate(
    cbind(LambdaLL, LambdaUU, LambdaLU, LambdaUL) ~ Pair,
    data = selected_static_tail,
    FUN = mean
  )
)

print(summary05)

cat("\nStatic candidate evaluations:", nrow(static_results), "/ 4800\n")
cat("Admissible static candidates:", sum(static_results$Valid), "/ 4800\n")
cat("Unresolved numerical candidates:", nrow(unresolved_static), "\n")
cat("Independence evaluations:", sum(static_results$FamilyCode == 0L), "\n")
cat("Parameterized candidate models:", sum(static_results$K > 0L), "\n")
cat("Primary BIC marginal selections:", nrow(selected_static_bic), "/ 120\n")
cat(
  "Alternative AIC marginal selections:",
  nrow(selected_static_aic_marginals),
  "/ 120\n"
)
cat(
  "Selected primary boundary models:",
  sum(selected_static_bic$ParameterBoundary),
  "\n"
)
cat(
  "Selected primary independence models:",
  sum(selected_static_bic$FamilyCode == 0L),
  "\n"
)

cat("Matched static-GAS support models:", nrow(matched_results), "/ 2400\n")
cat("Valid matched static-GAS models:", sum(matched_results$MatchedValid), "/ 2400\n")
cat(
  "Matching copula family under BIC and AIC marginals:",
  sum(marginal_sensitivity$SameFamily),
  "/ 120\n"
)
cat(
  "Matching base family under BIC and AIC marginals:",
  sum(marginal_sensitivity$SameBaseFamily),
  "/ 120\n"
)
cat(
  "Identical primary and interior family selections:",
  sum(interior_comparison$SameFamily),
  "/ 120\n"
)

cat("Runtime minutes:", round(summary05$RuntimeSeconds / 60, 2), "\n")
cat("\nResult directory:", out, "\n")
cat("Final checkpoint:", static_checkpoint_path, "\n")
cat("Completion record:", completion, "\n")


################################################################################
# 13. SUPPLEMENTARY RESULTS
################################################################################

################################################################################
# 13.1 BIC Gaps and Selection Weights
################################################################################

cat("\nCOPULA MODEL SELECTION UNCERTAINTY\n")
cat("BIC gaps below 2:", sum(selected_static_bic$CriterionGap < 2), "/ 120\n")
cat("BIC gaps below 6:", sum(selected_static_bic$CriterionGap < 6), "/ 120\n")
cat("BIC gaps above 10:", sum(selected_static_bic$CriterionGap > 10), "/ 120\n")
print(summary(selected_static_bic$SelectionWeight))

################################################################################
# 13.2 Boundary Estimates by Family
################################################################################

cat("\nBOUNDARY ESTIMATES BY FAMILY\n")
boundary_review <- aggregate(
  cbind(Candidates, Valid, Boundary, Refined) ~ Family,
  data = family_estimation_summary,
  FUN = sum
)
boundary_review$BoundaryRate <- boundary_review$Boundary / boundary_review$Candidates
boundary_review <- boundary_review[
  order(boundary_review$BoundaryRate, decreasing = TRUE),
]
print(boundary_review)

################################################################################
# 13.3 Selection with and Without BB1
################################################################################

cat("\nFULL VERSUS CORE COPULA UNIVERSE\n")
core_review <- merge(
  selected_static_bic[c("PairID", "Pair", "PH", "Family", "BIC")],
  selected_static_core[c("PairID", "Family", "BIC")],
  by = "PairID",
  suffixes = c("Full", "Core")
)
core_review$SameFamily <- core_review$FamilyFull == core_review$FamilyCore
core_review$BICCostOfExcludingBB1 <- core_review$BICCore - core_review$BICFull

cat("Identical family selections:", sum(core_review$SameFamily), "/ 120\n")
print(summary(core_review$BICCostOfExcludingBB1))
print(subset(core_review, !SameFamily))

################################################################################
# 13.4 Tail Asymmetry and Student-t Degrees of Freedom
################################################################################

cat("\nTAIL ASYMMETRY BY MARKET PAIR\n")
tail_review <- selected_static_tail
tail_review$Asymmetry <- tail_review$LambdaUU - tail_review$LambdaLL
print(tapply(tail_review$Asymmetry, tail_review$Pair, summary))

cat("\nTAIL DOMINANCE BY DELIVERY HOUR\n")
tail_review$DominantTail <- ifelse(
  abs(tail_review$Asymmetry) < 1e-8,
  "Symmetric",
  ifelse(tail_review$Asymmetry > 0, "Upper", "Lower")
)
print(table(tail_review$Pair, tail_review$DominantTail))

cat("\nSELECTED STUDENT-T COPULA DEGREES OF FREEDOM\n")
print(summary(selected_static_bic$Par2[selected_static_bic$FamilyCode == 2L]))

################################################################################
# 13.5 Joint Tail Probabilities and Calibration Errors
################################################################################

cat("\nFINITE-THRESHOLD TAIL PROBABILITIES\n")
finite_review <- aggregate(
  cbind(
    ModelJointProbability,
    EmpiricalJointProbability,
    IndependenceProbability
  ) ~ Pair + Threshold + Tail,
  data = selected_finite_tails,
  FUN = mean
)
finite_review$ProbabilityDifference <-
  finite_review$ModelJointProbability - finite_review$EmpiricalJointProbability
finite_review$ModelRelativeToIndependence <-
  finite_review$ModelJointProbability / finite_review$IndependenceProbability
print(subset(finite_review, Threshold == 0.05))

cat("\nFINITE-TAIL CALIBRATION ERRORS\n")
finite_errors <- selected_finite_tails
finite_errors$AbsoluteError <- abs(
  finite_errors$ModelJointProbability - finite_errors$EmpiricalJointProbability
)
finite_errors$SquaredError <- (
  finite_errors$ModelJointProbability - finite_errors$EmpiricalJointProbability
)^2
finite_error_summary <- aggregate(
  cbind(AbsoluteError, SquaredError) ~ Pair + Threshold + Tail,
  data = finite_errors,
  FUN = mean
)
finite_error_summary$RMSE <- sqrt(finite_error_summary$SquaredError)
print(subset(finite_error_summary, Threshold == 0.05))

################################################################################
# 13.6 Supplementary Tables
################################################################################

write_table(boundary_review, "39_BoundaryReview")
write_table(core_review, "40_CoreUniverseReview")
write_table(tail_review, "41_TailAsymmetryReview")
write_table(finite_review, "42_FiniteTailProbabilityReview")
write_table(finite_error_summary, "43_FiniteTailCalibrationReview")

cat("\nScript 05 complete. Proceed to Script 06.\n")
