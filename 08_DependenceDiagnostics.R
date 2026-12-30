################################################################################
# 08 DEPENDENCE DIAGNOSTICS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Check how well the fitted copulas describe dependence between
# day-ahead electricity prices. Compare the static and GAS bivariate
# copulas from Scripts 05 and 06 with the corresponding pairs from
# the six-market copulas in Script 07.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026. All diagnostics in this script
# use the estimation sample only.
#
# Empirical resolution:
# Each delivery hour has 731 daily observations for DK1, DK2, DE, BE,
# NL and FR. DE denotes the Germany-Luxembourg bidding zone. Each of
# the five local zones is paired with DE at all 24 delivery hours.
#
# Diagnostics:
# Apply the Rosenblatt transformation in forward and reverse order.
# Check uniformity, serial dependence and dependence across components.
# Compare observed and fitted joint tail frequencies at 1%, 5% and 10%.
#
# Interpretation:
# Estimation, selection and testing use the same observations. The
# p-values are nominal, including those adjusted for multiple testing.
# Diagnostic flags leave all fitted models and selections unchanged.
#
# Reproducibility:
# Start in the project folder in a fresh R session with VineCopula,
# mvtnorm, ggplot2 and energy installed. An interrupted run can reuse
# compatible results. To rebuild tables 42-56 from a completed run,
# use Sections 1.1 and 20 only.
#
# Inputs:
# 06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds
# 06_Checkpoints/04_DirectSpreadModels/DirectSpreadCheckpoint.rds
# 06_Checkpoints/05_StaticBivariateCopulas/StaticBivariateCopulaCheckpoint.rds
# 06_Checkpoints/06_DynamicBivariateCopulas/DynamicBivariateCopulaCheckpoint.rds
# 06_Checkpoints/07_StaticMultivariateCopulas/StaticMultivariateCopulaCheckpoint.rds
# Completion records for Scripts 03-07 in 07_Logs/
#
# Outputs:
# 04_Results/08_DependenceDiagnostics/Tables/
# 04_Results/08_DependenceDiagnostics/Figures/
# 06_Checkpoints/08_DependenceDiagnostics/DependenceDiagnosticsManifest.rds
# 06_Checkpoints/08_DependenceDiagnostics/Candidates/
# 06_Checkpoints/08_DependenceDiagnostics/DependenceDiagnosticsCheckpoint.rds
# 07_Logs/08_DependenceDiagnostics_Completed.csv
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
# 1.2 Protection of Completed Diagnostics
################################################################################

# Stop if either the final checkpoint or the completion record exists.
if (
  file.exists(
    "06_Checkpoints/08_DependenceDiagnostics/DependenceDiagnosticsCheckpoint.rds"
  ) ||
  file.exists("07_Logs/08_DependenceDiagnostics_Completed.csv")
) {
  stop(
    "A final Script 08 checkpoint or completion record already exists. ",
    "Existing results preserved."
  )
}

################################################################################
# 1.3 Packages and Random Seed
################################################################################

script_started <- Sys.time()
set.seed(2027)
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

required_packages <- c("VineCopula", "mvtnorm", "ggplot2", "energy")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    paste("Install the following packages:", paste(missing_packages, collapse = ", "))
  )
}

stopifnot(
  all(vapply(required_packages, requireNamespace, logical(1), quietly = TRUE))
)

library(ggplot2)

################################################################################
# 1.4 Diagnostic Settings and Numerical Tolerances
################################################################################

# Keep the version identifier used by the saved diagnostic manifest.
settings <- list(
  Version = "08_Revised_MatrixSafe",
  Seed = 2027L,
  Observations = 731L,
  PITEpsilon = 1e-12,
  ProbabilityTolerance = 1e-8,
  LikelihoodTolerance = 1e-5,
  MatrixTolerance = 1e-10,
  SignificanceLevel = 0.05,
  SerialLags = c(7L, 14L),
  CrossLags = c(1L, 7L),
  TailThresholds = c(0.01, 0.05, 0.10),
  EmpiricalCopulaGrid = seq(0.10, 0.90, by = 0.10),
  QuadratureNodes = 96L,
  QuadratureCheckNodes = 192L,
  QuadratureTolerance = 1e-6,
  MinimumVariance = 1e-12,
  DistanceCorrelation = TRUE
)

################################################################################
# 1.5 Bidding Zones, Delivery Hours and Estimation Sample
################################################################################

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
reference_zone <- "DE"
local_zones <- setdiff(zones, reference_zone)
frameworks <- c("BIC", "AIC")
hours <- 1:24

expected_dates <- seq.Date(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
stopifnot(length(expected_dates) == settings$Observations)

################################################################################
# 1.6 Project Folders
################################################################################

out <- "04_Results/08_DependenceDiagnostics"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")

cpdir <- "06_Checkpoints/08_DependenceDiagnostics"
cache_dir <- file.path(cpdir, "Candidates")
checkpoint_path <- file.path(cpdir, "DependenceDiagnosticsCheckpoint.rds")
manifest_path <- file.path(cpdir, "DependenceDiagnosticsManifest.rds")
completion <- "07_Logs/08_DependenceDiagnostics_Completed.csv"
archive_dir <- file.path(cpdir, "ArchivedDiagnosticRuns")

for (d in c(out, tab, fig, cpdir, cache_dir, archive_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d))
}

################################################################################
# 1.7 Tables and Checkpoints
################################################################################

md5 <- function(path) {
  stopifnot(all(file.exists(path)))
  unname(tools::md5sum(path))
}

write_table <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

combine_rows <- function(x) {
  x <- Filter(Negate(is.null), x)
  if (length(x) == 0L) {
    return(data.frame())
  }
  ans <- do.call(rbind, x)
  rownames(ans) <- NULL
  ans
}

save_safe <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  backup <- paste0(path, ".previous")
  saveRDS(x, tmp)
  invisible(readRDS(tmp))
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

read_safe <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

################################################################################
# 1.8 Dates, Probabilities and Copula Parameters
################################################################################

validate_dates <- function(actual, expected) {
  inherits(actual, "Date") &&
    inherits(expected, "Date") &&
    length(actual) == length(expected) &&
    !anyNA(actual) &&
    !anyNA(expected) &&
    !anyDuplicated(actual) &&
    !is.unsorted(actual) &&
    all(actual == expected)
}

validate_probability <- function(x) {
  length(x) > 0L && all(is.finite(x)) &&
    all(x >= -settings$ProbabilityTolerance) &&
    all(x <= 1 + settings$ProbabilityTolerance)
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  mean(x)
}

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  max(x)
}

repeat_parameter <- function(x, n) {
  if (length(x) == 1L) {
    return(rep(x, n))
  }
  stopifnot(length(x) == n)
  x
}

################################################################################
# 1.9 PIT Clipping and Normal Scores
################################################################################

# Keep probabilities away from zero and one before taking quantiles.
# Indexed replacement preserves the dimensions and names of PIT matrices.
clip_pit <- function(x) {
  stopifnot(is.numeric(x), all(is.finite(x)))
  result <- x
  result[result < settings$PITEpsilon] <- settings$PITEpsilon
  result[result > 1 - settings$PITEpsilon] <- 1 - settings$PITEpsilon
  stopifnot(identical(dim(result), dim(x)), identical(dimnames(result), dimnames(x)))
  result
}

normal_scores <- function(x) {
  y <- clip_pit(x)
  result <- y
  result[] <- qnorm(as.numeric(y))
  stopifnot(
    all(is.finite(result)),
    identical(dim(result), dim(x)),
    identical(dimnames(result), dimnames(x))
  )
  result
}

################################################################################
# 1.10 Matrix Checks
################################################################################

test_matrix <- matrix(
  c(0, 0.25, 0.75, 1),
  nrow = 2L,
  dimnames = list(c("Date1", "Date2"), c("DK1", "DE"))
)
test_clipped <- clip_pit(test_matrix)
test_normal <- normal_scores(test_matrix)

stopifnot(
  is.matrix(test_clipped),
  is.matrix(test_normal),
  identical(dim(test_clipped), dim(test_matrix)),
  identical(dim(test_normal), dim(test_matrix)),
  identical(dimnames(test_clipped), dimnames(test_matrix)),
  identical(dimnames(test_normal), dimnames(test_matrix)),
  all(test_clipped > 0),
  all(test_clipped < 1),
  all(is.finite(test_normal)),
  test_clipped[1L, 1L] == settings$PITEpsilon,
  test_clipped[2L, 2L] == 1 - settings$PITEpsilon
)

test_matrix6 <- matrix(
  seq(0, 1, length.out = 60L),
  ncol = 6L,
  dimnames = list(paste0("Date", 1:10), zones)
)
stopifnot(
  identical(dimnames(clip_pit(test_matrix6)), dimnames(test_matrix6)),
  identical(dimnames(normal_scores(test_matrix6)), dimnames(test_matrix6))
)

clipping_audit <- data.frame(
  Test = c(
    "Bivariate clipping dimensions",
    "Bivariate normal-score dimensions",
    "Multivariate clipping dimensions",
    "Multivariate normal-score dimensions"
  ),
  Valid = TRUE
)
write_table(clipping_audit, "00_MatrixPreservationValidation")
cat("\nMatrix-preserving PIT clipping: passed\n")


################################################################################
# 2. INPUT DATA AND CHECKPOINTS
################################################################################

################################################################################
# 2.1 Completion Records and File Checksums
################################################################################

source_paths <- c(
  Marginal = paste0(
    "06_Checkpoints/03_MarginalDiagnostics/",
    "MarginalDiagnosticsCheckpoint.rds"
  ),
  Direct = paste0(
    "06_Checkpoints/04_DirectSpreadModels/",
    "DirectSpreadCheckpoint.rds"
  ),
  Static = paste0(
    "06_Checkpoints/05_StaticBivariateCopulas/",
    "StaticBivariateCopulaCheckpoint.rds"
  ),
  Dynamic = paste0(
    "06_Checkpoints/06_DynamicBivariateCopulas/",
    "DynamicBivariateCopulaCheckpoint.rds"
  ),
  Multivariate = paste0(
    "06_Checkpoints/07_StaticMultivariateCopulas/",
    "StaticMultivariateCopulaCheckpoint.rds"
  )
)

source_logs <- c(
  Marginal = "07_Logs/03_MarginalDiagnostics_Completed.csv",
  Direct = "07_Logs/04_DirectSpreadModels_Completed.csv",
  Static = "07_Logs/05_StaticBivariateCopulas_Completed.csv",
  Dynamic = "07_Logs/06_DynamicBivariateCopulas_Completed.csv",
  Multivariate = "07_Logs/07_StaticMultivariateCopulas_Completed.csv"
)

stopifnot(all(file.exists(source_paths)), all(file.exists(source_logs)))
source_hashes <- setNames(md5(source_paths), names(source_paths))

source_validation <- list()
for (nm in names(source_paths)) {
  record <- read.csv(source_logs[[nm]])
  stopifnot(nrow(record) == 1L, isTRUE(record$Completed))
  checksum_available <- "CheckpointMD5" %in% names(record)
  checksum_valid <- if (checksum_available) {
    identical(as.character(record$CheckpointMD5), source_hashes[[nm]])
  } else {
    NA
  }
  if (checksum_available && !checksum_valid) {
    stop("Source checkpoint checksum mismatch: ", nm)
  }
  source_validation[[nm]] <- data.frame(
    Source = nm,
    Completed = TRUE,
    ChecksumAvailable = checksum_available,
    ChecksumValid = checksum_valid,
    MD5 = source_hashes[[nm]]
  )
}

source_validation <- combine_rows(source_validation)
print(source_validation, row.names = FALSE)
write_table(source_validation, "01_SourceCheckpointValidation")

################################################################################
# 2.2 Consistency across Scripts 03-07
################################################################################

# The Script 04 checksum links the checkpoints to the same run.
# Only the price PITs and fitted copulas enter the diagnostics.
marginal_checkpoint <- readRDS(source_paths[["Marginal"]])
static_checkpoint <- readRDS(source_paths[["Static"]])
dynamic_checkpoint <- readRDS(source_paths[["Dynamic"]])
multivariate_checkpoint <- readRDS(source_paths[["Multivariate"]])

stopifnot(
  isTRUE(marginal_checkpoint$PITDiagnosticsCompleted),
  isTRUE(static_checkpoint$EstimationCompleted),
  isTRUE(static_checkpoint$NumericalValidationCompleted),
  isTRUE(dynamic_checkpoint$EstimationCompleted),
  isTRUE(dynamic_checkpoint$NumericalValidationCompleted),
  isTRUE(multivariate_checkpoint$EstimationCompleted),
  isTRUE(multivariate_checkpoint$NumericalValidationCompleted),
  identical(static_checkpoint$OutOfSampleUsed, FALSE),
  identical(dynamic_checkpoint$OutOfSampleUsed, FALSE),
  identical(multivariate_checkpoint$OutOfSampleUsed, FALSE),
  nrow(static_checkpoint$CandidateResults) == 4800L,
  nrow(dynamic_checkpoint$DynamicResults) == 4800L,
  nrow(multivariate_checkpoint$CandidateResults) == 144L,
  all(static_checkpoint$CandidateResults$Valid),
  all(dynamic_checkpoint$DynamicResults$Valid),
  all(multivariate_checkpoint$CandidateResults$Valid)
)

stopifnot(
  identical(
    as.character(dynamic_checkpoint$StaticCheckpointMD5),
    source_hashes[["Static"]]
  ),
  identical(
    as.character(dynamic_checkpoint$MarginalCheckpointMD5),
    source_hashes[["Marginal"]]
  ),
  identical(
    as.character(dynamic_checkpoint$DirectCheckpointMD5),
    source_hashes[["Direct"]]
  ),
  identical(
    as.character(multivariate_checkpoint$DynamicCheckpointMD5),
    source_hashes[["Dynamic"]]
  ),
  identical(
    as.character(multivariate_checkpoint$StaticCheckpointMD5),
    source_hashes[["Static"]]
  ),
  identical(
    as.character(multivariate_checkpoint$MarginalCheckpointMD5),
    source_hashes[["Marginal"]]
  ),
  identical(
    as.character(multivariate_checkpoint$DirectCheckpointMD5),
    source_hashes[["Direct"]]
  )
)
cat("\nSource checkpoint validation: passed\n")


################################################################################
# 3. FITTED COPULAS AND MARGINAL DISTRIBUTIONS
################################################################################

################################################################################
# 3.1 Hourly PIT Matrices
################################################################################

# Use the original probability integral transforms (PITs) for each
# marginal selection criterion. Each row represents one delivery date.
bivariate_PIT <- list(
  BIC = marginal_checkpoint$BivariatePIT,
  AIC = marginal_checkpoint$AICCopulaInputs$Pair
)
multivariate_PIT <- list(
  BIC = marginal_checkpoint$CopulaInputs,
  AIC = marginal_checkpoint$AICCopulaInputs$Six
)

pair_ids <- as.vector(
  outer(
    local_zones,
    sprintf("PH%02d", hours),
    function(zone, ph) {
      paste(zone, "DE", ph, sep = "_")
    }
  )
)
stopifnot(length(pair_ids) == 120L)

pit_validation <- list()
counter <- 0L

for (framework in frameworks) {
  stopifnot(
    setequal(names(bivariate_PIT[[framework]]), pair_ids),
    setequal(names(multivariate_PIT[[framework]]), sprintf("PH%02d", hours))
  )

  for (ph in hours) {
    hour_id <- sprintf("PH%02d", ph)
    U <- as.matrix(multivariate_PIT[[framework]][[hour_id]])
    stopifnot(identical(dim(U), c(731L, 6L)), setequal(colnames(U), zones))
    U <- U[, zones, drop = FALSE]
    stopifnot(
      validate_dates(as.Date(rownames(U)), expected_dates),
      all(is.finite(U)),
      all(U > 0 & U < 1)
    )
    multivariate_PIT[[framework]][[hour_id]] <- U
    counter <- counter + 1L
    pit_validation[[counter]] <- data.frame(
      Framework = framework,
      Dimension = 6L,
      InputID = hour_id,
      Observations = nrow(U),
      FirstDate = min(expected_dates),
      LastDate = max(expected_dates),
      Valid = TRUE
    )

    # The local and DE columns must match the corresponding six-market PITs.
    for (zone in local_zones) {
      pair_id <- sprintf("%s_DE_PH%02d", zone, ph)
      V <- as.matrix(bivariate_PIT[[framework]][[pair_id]])
      stopifnot(
        identical(dim(V), c(731L, 2L)),
        setequal(colnames(V), c(zone, reference_zone))
      )
      V <- V[, c(zone, reference_zone), drop = FALSE]
      stopifnot(
        validate_dates(as.Date(rownames(V)), expected_dates),
        all(is.finite(V)),
        all(V > 0 & V < 1),
        max(abs(V - U[, c(zone, reference_zone), drop = FALSE])) <= 1e-12
      )
      bivariate_PIT[[framework]][[pair_id]] <- V
      counter <- counter + 1L
      pit_validation[[counter]] <- data.frame(
        Framework = framework,
        Dimension = 2L,
        InputID = pair_id,
        Observations = nrow(V),
        FirstDate = min(expected_dates),
        LastDate = max(expected_dates),
        Valid = TRUE
      )
    }
  }
}

pit_validation <- combine_rows(pit_validation)
stopifnot(nrow(pit_validation) == 288L, all(pit_validation$Valid))
write_table(pit_validation, "02_DiagnosticPITValidation")
cat("\nDiagnostic PIT validation: passed\n")

################################################################################
# 3.2 Model Selection Rules
################################################################################

bivariate_routes <- dynamic_checkpoint$AllSelections
multivariate_routes <- multivariate_checkpoint$AllSelections
primary_bivariate <- dynamic_checkpoint$PrimarySelections
primary_multivariate <- multivariate_checkpoint$PrimarySelections

stopifnot(
  nrow(bivariate_routes) == 2160L,
  nrow(multivariate_routes) == 240L,
  nrow(primary_bivariate) == 120L,
  nrow(primary_multivariate) == 24L
)

required_bivariate_fields <- c(
  "ModelID",
  "Framework",
  "PairID",
  "Pair",
  "PH",
  "Family",
  "FamilyCode",
  "Type",
  "Route"
)
required_multivariate_fields <- c(
  "ModelID",
  "Framework",
  "PH",
  "Family",
  "FamilyCode",
  "Route"
)

stopifnot(
  all(required_bivariate_fields %in% names(bivariate_routes)),
  all(required_multivariate_fields %in% names(multivariate_routes))
)

route_map_bivariate <- data.frame(
  ModelID = as.character(bivariate_routes$ModelID),
  Framework = as.character(bivariate_routes$Framework),
  Dimension = 2L,
  PairID = as.character(bivariate_routes$PairID),
  Pair = as.character(bivariate_routes$Pair),
  PH = bivariate_routes$PH,
  Family = as.character(bivariate_routes$Family),
  FamilyCode = bivariate_routes$FamilyCode,
  Type = as.character(bivariate_routes$Type),
  Route = as.character(bivariate_routes$Route)
)

route_map_multivariate <- data.frame(
  ModelID = as.character(multivariate_routes$ModelID),
  Framework = as.character(multivariate_routes$Framework),
  Dimension = 6L,
  PairID = NA_character_,
  Pair = "Six-market system",
  PH = multivariate_routes$PH,
  Family = as.character(multivariate_routes$Family),
  FamilyCode = multivariate_routes$FamilyCode,
  Type = "Multivariate",
  Route = as.character(multivariate_routes$Route)
)

route_map <- rbind(route_map_bivariate, route_map_multivariate)
stopifnot(nrow(route_map) == 2400L)

################################################################################
# 3.3 Unique Models
################################################################################

# Several selection rules can choose the same fit. Run the diagnostics
# once per model identifier and retain the mapping to each rule.
diagnostic_grid <- unique(route_map[setdiff(names(route_map), "Route")])
rownames(diagnostic_grid) <- NULL
diagnostic_grid$PrimarySelected <- diagnostic_grid$ModelID %in%
  c(primary_bivariate$ModelID, primary_multivariate$ModelID)

stopifnot(
  !anyDuplicated(diagnostic_grid$ModelID),
  sum(diagnostic_grid$PrimarySelected & diagnostic_grid$Dimension == 2L) == 120L,
  sum(diagnostic_grid$PrimarySelected & diagnostic_grid$Dimension == 6L) == 24L,
  all(diagnostic_grid$Type %in% c("Static", "GAS", "Multivariate"))
)

write_table(route_map, "03_DiagnosticRouteMap")
write_table(diagnostic_grid, "04_UniqueDiagnosticModelGrid")

cat("\nModel-route records:", nrow(route_map), "\n")
cat("Unique diagnostic models:", nrow(diagnostic_grid), "\n")
print(table(diagnostic_grid$Framework, diagnostic_grid$Type))

################################################################################
# 3.4 Copula Parameters and GAS Paths
################################################################################

# These family codes require a second copula parameter.
two_parameter_codes <- c(2L, 7L, 17L, 27L, 37L)

get_model <- function(row) {
  id <- row$ModelID
  n <- settings$Observations
  code <- row$FamilyCode

  # The six-market copula uses one correlation matrix per delivery hour.
  if (row$Dimension == 6L) {
    fit <- multivariate_checkpoint$MultivariateFits[[id]]
    stopifnot(
      !is.null(fit),
      isTRUE(fit$Summary$Valid),
      identical(as.character(fit$Summary$ModelID), as.character(id))
    )
    U <- multivariate_PIT[[row$Framework]][[sprintf("PH%02d", row$PH)]]
    R <- fit$R[zones, zones, drop = FALSE]
    stopifnot(
      all(is.finite(R)),
      max(abs(R - t(R))) <= settings$MatrixTolerance,
      max(abs(diag(R) - 1)) <= settings$MatrixTolerance,
      min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > 0
    )
    if (code == 2L) {
      stopifnot(
        length(fit$Nu) == 1L,
        is.finite(fit$Nu),
        fit$Nu > 2
      )
    }
    return(
      list(
        U = U,
        R = R,
        Nu = fit$Nu,
        Family = fit$Summary$Family,
        FamilyCode = code,
        Type = "Multivariate",
        StoredLogLik = fit$Summary$LogLik
      )
    )
  }

  # Static and GAS copulas use the same two marginal PIT series.
  U <- bivariate_PIT[[row$Framework]][[row$PairID]]

  if (row$Type == "Static") {
    candidates <- static_checkpoint$CandidateResults
    i <- match(id, candidates$ModelID)
    stopifnot(!is.na(i))
    a <- candidates[i, , drop = FALSE]
    stopifnot(isTRUE(a$Valid), a$FamilyCode == code)
    theta <- if (code == 0L) {
      rep(0, n)
    } else {
      rep(a$Par, n)
    }
    eta <- if (code %in% two_parameter_codes) {
      rep(a$Par2, n)
    } else {
      rep(0, n)
    }
    stopifnot(all(is.finite(theta)), all(is.finite(eta)))
    return(
      list(
        U = U,
        Theta = theta,
        Eta = eta,
        FamilyCode = code,
        Family = row$Family,
        Type = "Static",
        StoredLogLik = a$LogLik
      )
    )
  }

  if (row$Type == "GAS") {
    fit <- dynamic_checkpoint$DynamicFits[[id]]
    stopifnot(
      !is.null(fit),
      isTRUE(fit$Summary$Valid),
      fit$Summary$FamilyCode == code
    )

    # Use the dependence parameter before the update for this date.
    theta <- as.numeric(fit$Filter$Parameter)

    # Pass zero for the unused second parameter of a one-parameter family.
    eta <- if (code %in% two_parameter_codes) {
      rep(fit$Summary$Par2, n)
    } else {
      rep(0, n)
    }
    stopifnot(
      length(theta) == n,
      length(eta) == n,
      all(is.finite(theta)),
      all(is.finite(eta)),
      length(fit$Filter$State) == n,
      length(fit$Filter$LogDensity) == n,
      abs(sum(fit$Filter$LogDensity) - fit$Summary$LogLik) <=
        settings$LikelihoodTolerance
    )
    return(
      list(
        U = U,
        Theta = theta,
        Eta = eta,
        FamilyCode = code,
        Family = row$Family,
        Type = "GAS",
        StoredLogLik = fit$Summary$LogLik,
        StoredLogDensity = as.numeric(fit$Filter$LogDensity),
        State = as.numeric(fit$Filter$State)
      )
    )
  }
  stop("Unknown model type: ", row$Type)
}


################################################################################
# 4. BIVARIATE ROSENBLATT TRANSFORMATIONS
################################################################################

################################################################################
# 4.1 Parameter Restrictions
################################################################################

validate_bivariate_parameters <- function(code, theta, eta) {
  if (
    length(theta) == 0L || length(theta) != length(eta) ||
    any(!is.finite(theta)) ||
    any(!is.finite(eta))
  ) {
    return(FALSE)
  }
  if (code == 0L) {
    return(TRUE)
  }
  if (code == 1L) {
    return(all(abs(theta) < 1))
  }
  if (code == 2L) {
    return(all(abs(theta) < 1) && all(eta > 2))
  }
  if (code == 5L) {
    return(all(theta != 0))
  }
  if (code %in% c(3L, 13L)) {
    return(all(theta > 0))
  }
  if (code %in% c(23L, 33L)) {
    return(all(theta < 0))
  }
  if (code %in% c(4L, 14L, 6L, 16L)) {
    return(all(theta >= 1))
  }
  if (code %in% c(24L, 34L, 26L, 36L)) {
    return(all(theta <= -1))
  }
  if (code %in% c(7L, 17L)) {
    return(all(theta > 0) && all(eta >= 1))
  }
  if (code %in% c(27L, 37L)) {
    return(all(theta < 0) && all(eta <= -1))
  }
  FALSE
}

################################################################################
# 4.2 Gaussian and Student-t Conditional Distributions
################################################################################

gaussian_h <- function(conditioning, target, rho) {
  x <- qnorm(conditioning)
  y <- qnorm(target)
  pnorm((y - rho * x) / sqrt(1 - rho^2))
}

student_h <- function(conditioning, target, rho, nu) {
  x <- qt(conditioning, df = nu)
  y <- qt(target, df = nu)
  conditional_scale <- sqrt((nu + x^2) / (nu + 1) * (1 - rho^2))
  pt((y - rho * x) / conditional_scale, df = nu + 1)
}

################################################################################
# 4.3 Conditional Distribution by Family and Rotation
################################################################################

bivariate_h <- function(u, v, code, theta, eta, direction = 1L) {
  n <- length(u)
  stopifnot(
    length(v) == n,
    direction %in% c(1L, 2L),
    all(u > 0 & u < 1),
    all(v > 0 & v < 1)
  )
  theta <- repeat_parameter(theta, n)
  eta <- repeat_parameter(eta, n)
  if (!code %in% two_parameter_codes) {
    eta <- rep(0, n)
  }
  stopifnot(validate_bivariate_parameters(code, theta, eta))
  if (code == 0L) {
    return(if (direction == 1L) v else u)
  }
  if (code == 1L) {
    if (direction == 1L) {
      return(gaussian_h(u, v, theta))
    }
    return(gaussian_h(v, u, theta))
  }
  if (code == 2L) {
    if (direction == 1L) {
      return(student_h(u, v, theta, eta))
    }
    return(student_h(v, u, theta, eta))
  }

  # Use the h-function for the fitted Archimedean family and rotation.
  result <- if (direction == 1L) {
    VineCopula::BiCopHfunc1(
      u1 = u,
      u2 = v,
      family = code,
      par = theta,
      par2 = eta,
      check.pars = FALSE
    )
  } else {
    VineCopula::BiCopHfunc2(
      u1 = u,
      u2 = v,
      family = code,
      par = theta,
      par2 = eta,
      check.pars = FALSE
    )
  }
  stopifnot(length(result) == n, validate_probability(result))
  result
}

################################################################################
# 4.4 Forward and Reverse Orderings
################################################################################

# The first PIT stays unchanged. In the forward ordering the second
# component is the conditional CDF of the German PIT given the local PIT.
# The reverse ordering conditions on the German PIT.
rosenblatt_bivariate <- function(U, code, theta, eta) {
  stopifnot(is.matrix(U), ncol(U) == 2L)
  h_forward <- bivariate_h(U[, 1L], U[, 2L], code, theta, eta, direction = 1L)
  h_reverse <- bivariate_h(U[, 1L], U[, 2L], code, theta, eta, direction = 2L)
  V_forward <- cbind(U[, 1L], h_forward)
  V_reverse <- cbind(U[, 2L], h_reverse)
  dimnames(V_forward) <- dimnames(U)
  dimnames(V_reverse) <- list(rownames(U), rev(colnames(U)))
  stopifnot(
    identical(dim(V_forward), dim(U)),
    identical(dim(V_reverse), dim(U)),
    validate_probability(V_forward),
    validate_probability(V_reverse)
  )
  list(Forward = V_forward, Reverse = V_reverse)
}


################################################################################
# 5. MULTIVARIATE ROSENBLATT TRANSFORMATIONS
################################################################################

################################################################################
# 5.1 Sequential Conditional Distributions
################################################################################

# Condition each component on all preceding markets in the chosen order.
# For the Student-t copula the conditional scale also depends on the
# realised values of the preceding components.
rosenblatt_multivariate <- function(
    U,
    family,
    R,
    nu = NA_real_,
    ordering = seq_len(ncol(U))
) {
  d <- ncol(U)
  n <- nrow(U)
  stopifnot(
    is.matrix(U),
    setequal(ordering, seq_len(d)),
    !anyDuplicated(ordering)
  )
  U <- U[, ordering, drop = FALSE]
  R <- R[ordering, ordering, drop = FALSE]
  if (family == "Independence") {
    return(U)
  }

  # Keep the original row and column names when converting to quantiles.
  X <- U
  if (family == "Gaussian") {
    X[] <- qnorm(as.numeric(U))
  } else if (family == "StudentT") {
    stopifnot(is.finite(nu), nu > 2)
    X[] <- qt(as.numeric(U), df = nu)
  } else {
    stop("Unsupported multivariate copula family.")
  }
  V <- matrix(NA_real_, nrow = n, ncol = d, dimnames = dimnames(U))
  V[, 1L] <- U[, 1L]

  for (j in 2:d) {
    A <- seq_len(j - 1L)
    R_AA <- R[A, A, drop = FALSE]
    R_Aj <- R[A, j, drop = FALSE]
    b <- solve(R_AA, R_Aj)
    X_A <- X[, A, drop = FALSE]

    conditional_mean <- as.numeric(X_A %*% b)
    schur <- as.numeric(1 - crossprod(R_Aj, b))
    stopifnot(is.finite(schur), schur > 0)

    if (family == "Gaussian") {
      V[, j] <- pnorm((X[, j] - conditional_mean) / sqrt(schur))
    } else {
      solved <- solve(R_AA, t(X_A))
      mahalanobis <- rowSums(X_A * t(solved))
      conditional_scale <- sqrt((nu + mahalanobis) / (nu + length(A)) * schur)
      V[, j] <- pt(
        (X[, j] - conditional_mean) / conditional_scale,
        df = nu + length(A)
      )
    }
  }
  stopifnot(identical(dim(V), dim(U)), validate_probability(V))
  V
}

################################################################################
# 5.2 Forward and Reverse Market Orderings
################################################################################

multivariate_transformations <- function(model) {
  d <- ncol(model$U)
  list(
    Forward = rosenblatt_multivariate(
      model$U,
      model$Family,
      model$R,
      model$Nu,
      ordering = seq_len(d)
    ),
    Reverse = rosenblatt_multivariate(
      model$U,
      model$Family,
      model$R,
      model$Nu,
      ordering = rev(seq_len(d))
    )
  )
}

################################################################################
# 5.3 Checks for Independence and Elliptical Copulas
################################################################################

U_test <- cbind(
  c(0.01, 0.10, 0.30, 0.50, 0.70, 0.90, 0.99),
  c(0.90, 0.20, 0.70, 0.50, 0.10, 0.95, 0.05)
)
colnames(U_test) <- c("A", "B")
unit_audit <- list()
counter <- 0L

a <- rosenblatt_bivariate(U_test, code = 0L, theta = 0, eta = 0)
error <- max(abs(a$Forward - U_test))
counter <- counter + 1L
unit_audit[[counter]] <- data.frame(
  Test = "Bivariate independence",
  MaximumError = error,
  Valid = error <= 1e-12
)

for (rho in c(-0.7, 0, 0.4, 0.9)) {
  a <- rosenblatt_bivariate(U_test, code = 1L, theta = rho, eta = 0)
  b <- VineCopula::BiCopHfunc(U_test[, 1L], U_test[, 2L], family = 1L, par = rho)
  error <- max(abs(a$Forward[, 2L] - b$hfunc1), abs(a$Reverse[, 2L] - b$hfunc2))
  counter <- counter + 1L
  unit_audit[[counter]] <- data.frame(
    Test = paste0("Gaussian rho=", rho),
    MaximumError = error,
    Valid = error <= 1e-6
  )
}

for (rho in c(-0.5, 0, 0.6)) {
  for (nu in c(3, 5, 10)) {
    a <- rosenblatt_bivariate(U_test, code = 2L, theta = rho, eta = nu)
    b <- VineCopula::BiCopHfunc(
      U_test[, 1L],
      U_test[, 2L],
      family = 2L,
      par = rho,
      par2 = nu
    )
    error <- max(abs(a$Forward[, 2L] - b$hfunc1), abs(a$Reverse[, 2L] - b$hfunc2))
    counter <- counter + 1L
    unit_audit[[counter]] <- data.frame(
      Test = paste0("StudentT rho=", rho, " nu=", nu),
      MaximumError = error,
      Valid = error <= 1e-6
    )
  }
}

################################################################################
# 5.4 Checks for Archimedean Copulas and Rotations
################################################################################

# Compare the h-functions with numerical derivatives of the copula CDF
# at interior points.
archimedean_tests <- data.frame(
  Code = c(
    3L, 13L, 23L, 33L,
    4L, 14L, 24L, 34L,
    5L, 5L,
    6L, 16L, 26L, 36L,
    7L, 17L, 27L, 37L
  ),
  Theta = c(2, 2, -2, -2, 2, 2, -2, -2, 5, -5, 2, 2, -2, -2, 1.5, 1.5, -1.5, -1.5),
  Eta = c(rep(0, 14), 2, 2, -2, -2)
)
U_arch <- U_test[2:6, , drop = FALSE]
h_step <- 1e-5

for (i in seq_len(nrow(archimedean_tests))) {
  code <- archimedean_tests$Code[i]
  theta <- archimedean_tests$Theta[i]
  eta <- archimedean_tests$Eta[i]
  a <- rosenblatt_bivariate(U_arch, code, theta, eta)
  C_eval <- function(u, v) {
    VineCopula::BiCopCDF(
      u,
      v,
      family = code,
      par = theta,
      par2 = eta,
      check.pars = FALSE
    )
  }
  u <- U_arch[, 1L]
  v <- U_arch[, 2L]
  numerical_forward <- (C_eval(u + h_step, v) - C_eval(u - h_step, v)) / (2 * h_step)
  numerical_reverse <- (C_eval(u, v + h_step) - C_eval(u, v - h_step)) / (2 * h_step)
  error <- max(
    abs(a$Forward[, 2L] - numerical_forward),
    abs(a$Reverse[, 2L] - numerical_reverse)
  )
  counter <- counter + 1L
  unit_audit[[counter]] <- data.frame(
    Test = paste0("Archimedean derivative family=", code, " theta=", theta),
    MaximumError = error,
    Valid = is.finite(error) && error <= 1e-5
  )
}

################################################################################
# 5.5 Bivariate and Multivariate Consistency
################################################################################

# The multivariate formula should give the bivariate result in two dimensions.
for (family in c("Gaussian", "StudentT")) {
  rho <- 0.65
  nu <- if (family == "StudentT") {
    7.35
  } else {
    NA_real_
  }
  R <- matrix(c(1, rho, rho, 1), nrow = 2L)
  a <- rosenblatt_multivariate(U_test, family, R, nu)
  b <- rosenblatt_bivariate(
    U_test,
    code = if (family == "Gaussian") 1L else 2L,
    theta = rho,
    eta = if (family == "Gaussian") 0 else nu
  )
  error <- max(abs(a - b$Forward))
  counter <- counter + 1L
  unit_audit[[counter]] <- data.frame(
    Test = paste0("Multivariate reduction: ", family),
    MaximumError = error,
    Valid = error <= 1e-10
  )
}

# With an identity correlation matrix the Gaussian transform returns the PITs.
U_test6 <- cbind(U_test, U_test[nrow(U_test):1L, ], 1 - U_test)
colnames(U_test6) <- zones
V_test6 <- rosenblatt_multivariate(U_test6, "Gaussian", diag(6L))
error <- max(abs(V_test6 - U_test6))
counter <- counter + 1L
unit_audit[[counter]] <- data.frame(
  Test = "Six-dimensional Gaussian independence",
  MaximumError = error,
  Valid = error <= 1e-12
)

unit_audit <- combine_rows(unit_audit)
write_table(unit_audit, "05_RosenblattUnitValidation")
print(unit_audit, row.names = FALSE)
stopifnot(all(unit_audit$Valid))
cat("\nRosenblatt unit validation: passed\n")


################################################################################
# 6. DISTRIBUTIONAL DIAGNOSTICS
################################################################################

################################################################################
# 6.1 Kolmogorov-Smirnov Test
################################################################################

uniformity_ks <- function(v) {
  test <- suppressWarnings(ks.test(v, "punif", exact = FALSE))
  c(Statistic = unname(test$statistic), PValue = test$p.value)
}

################################################################################
# 6.2 Cramer-von Mises Statistic
################################################################################

# Report the discrepancy without assigning a p-value.
uniformity_cvm <- function(v) {
  n <- length(v)
  ordered <- sort(v)
  1 / (12 * n) +
    sum((ordered - (2 * seq_len(n) - 1) / (2 * n))^2)
}

################################################################################
# 6.3 Berkowitz Test
################################################################################

# Condition on the first observation. Compare independent standard normal
# scores with a Gaussian AR(1) with a free intercept, slope and variance.
berkowitz_test <- function(z) {
  n <- length(z)
  y <- z[2:n]
  x <- z[1:(n - 1L)]
  X <- cbind(1, x)
  fit <- lm.fit(X, y)
  residual <- fit$residuals
  variance <- mean(residual^2)
  if (fit$rank < 2L || !is.finite(variance) || variance <= settings$MinimumVariance) {
    return(
      c(
        Statistic = NA_real_,
        PValue = NA_real_,
        Intercept = NA_real_,
        AR1 = NA_real_,
        Variance = NA_real_
      )
    )
  }
  ll_unrestricted <- sum(dnorm(residual, mean = 0, sd = sqrt(variance), log = TRUE))
  ll_restricted <- sum(dnorm(y, mean = 0, sd = 1, log = TRUE))
  LR <- max(0, 2 * (ll_unrestricted - ll_restricted))
  c(
    Statistic = LR,
    PValue = pchisq(LR, df = 3, lower.tail = FALSE),
    Intercept = unname(fit$coefficients[1L]),
    AR1 = unname(fit$coefficients[2L]),
    Variance = variance
  )
}


################################################################################
# 7. SERIAL DEPENDENCE
################################################################################

################################################################################
# 7.1 Ljung-Box Test
################################################################################

ljung_box <- function(x, lag) {
  if (any(!is.finite(x)) || var(x) <= settings$MinimumVariance) {
    return(c(Statistic = NA_real_, PValue = NA_real_))
  }
  a <- Box.test(x, lag = lag, type = "Ljung-Box", fitdf = 0)
  c(Statistic = unname(a$statistic), PValue = a$p.value)
}

################################################################################
# 7.2 Diagnostics by Rosenblatt Component
################################################################################

# Check the normal scores and their squares at lags of 7 and 14 days.
# The first component measures the fit of its original margin.
component_diagnostics <- function(V, ordering) {
  stopifnot(is.matrix(V))
  results <- list()
  for (j in seq_len(ncol(V))) {
    raw <- V[, j]
    v <- clip_pit(raw)
    z <- normal_scores(raw)
    ks <- uniformity_ks(v)
    cvm <- uniformity_cvm(v)
    berkowitz <- berkowitz_test(z)
    lb7 <- ljung_box(z, 7L)
    lb14 <- ljung_box(z, 14L)
    sq7 <- ljung_box(z^2, 7L)
    sq14 <- ljung_box(z^2, 14L)
    stats <- c(
      KS = unname(ks["Statistic"]),
      CvM = cvm,
      Berkowitz = unname(berkowitz["Statistic"]),
      LB7 = unname(lb7["Statistic"]),
      LB14 = unname(lb14["Statistic"]),
      SquaredLB7 = unname(sq7["Statistic"]),
      SquaredLB14 = unname(sq14["Statistic"])
    )
    pvalues <- c(
      KS = unname(ks["PValue"]),
      CvM = NA_real_,
      Berkowitz = unname(berkowitz["PValue"]),
      LB7 = unname(lb7["PValue"]),
      LB14 = unname(lb14["PValue"]),
      SquaredLB7 = unname(sq7["PValue"]),
      SquaredLB14 = unname(sq14["PValue"])
    )
    results[[j]] <- data.frame(
      Ordering = ordering,
      Component = j,
      Market = colnames(V)[j],
      FirstComponent = j == 1L,
      Test = names(stats),
      Statistic = unname(stats),
      PValue = unname(pvalues),
      Observations = length(v),
      MeanPIT = mean(v),
      VariancePIT = var(v),
      MeanNormalScore = mean(z),
      VarianceNormalScore = var(z),
      LowerTailFrequency01 = mean(v <= 0.01),
      UpperTailFrequency01 = mean(v > 0.99),
      LowerTailFrequency05 = mean(v <= 0.05),
      UpperTailFrequency05 = mean(v > 0.95),
      BerkowitzAR1 = unname(berkowitz["AR1"]),
      ClippedObservations = sum(v != raw)
    )
  }
  combine_rows(results)
}


################################################################################
# 8. DEPENDENCE BETWEEN COMPONENTS
################################################################################

################################################################################
# 8.1 Correlation Tests
################################################################################

correlation_test <- function(x, y, method = "spearman") {
  if (
    any(!is.finite(x)) ||
    any(!is.finite(y)) ||
    var(x) <= settings$MinimumVariance || var(y) <= settings$MinimumVariance
  ) {
    return(c(Statistic = NA_real_, PValue = NA_real_))
  }
  a <- suppressWarnings(cor.test(x, y, method = method, exact = FALSE))
  c(Statistic = unname(a$estimate), PValue = a$p.value)
}

################################################################################
# 8.2 Contemporaneous Dependence
################################################################################

# Report distance correlation as a descriptive measure. Only the rank and
# Pearson correlations enter the rejection counts.
cross_section_diagnostics <- function(V, ordering) {
  stopifnot(is.matrix(V))
  original_dimensions <- dim(V)
  V <- clip_pit(V)
  Z <- normal_scores(V)

  stopifnot(
    is.matrix(V),
    is.matrix(Z),
    identical(dim(V), original_dimensions),
    identical(dim(Z), original_dimensions)
  )
  d <- ncol(V)
  index <- combn(seq_len(d), 2L)
  results <- list()

  for (j in seq_len(ncol(index))) {
    a <- index[1L, j]
    b <- index[2L, j]
    spearman <- correlation_test(V[, a], V[, b], method = "spearman")
    pearson <- correlation_test(Z[, a], Z[, b], method = "pearson")
    squared <- correlation_test(Z[, a]^2, Z[, b]^2, method = "pearson")
    dcor_value <- if (
      settings$DistanceCorrelation &&
      var(V[, a]) > settings$MinimumVariance && var(V[, b]) > settings$MinimumVariance
    ) {
      energy::dcor(V[, a], V[, b])
    } else {
      NA_real_
    }
    results[[j]] <- data.frame(
      Ordering = ordering,
      Component_A = a,
      Component_B = b,
      Market_A = colnames(V)[a],
      Market_B = colnames(V)[b],
      Test = c("Spearman", "NormalPearson", "SquaredPearson", "DistanceCorrelation"),
      Statistic = c(
        unname(spearman["Statistic"]),
        unname(pearson["Statistic"]),
        unname(squared["Statistic"]),
        dcor_value
      ),
      PValue = c(
        unname(spearman["PValue"]),
        unname(pearson["PValue"]),
        unname(squared["PValue"]),
        NA_real_
      ),
      Observations = nrow(V)
    )
  }
  combine_rows(results)
}

################################################################################
# 8.3 Cross-Lag Dependence
################################################################################

# Compare each normal score with the other scores one and seven days earlier.
cross_lag_diagnostics <- function(V, ordering) {
  stopifnot(is.matrix(V))
  Z <- normal_scores(V)
  stopifnot(is.matrix(Z), identical(dim(Z), dim(V)))
  n <- nrow(Z)
  d <- ncol(Z)
  results <- list()
  counter <- 0L

  for (lag in settings$CrossLags) {
    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        if (i == j) {
          next
        }
        a <- correlation_test(
          Z[(lag + 1L):n, i],
          Z[1:(n - lag), j],
          method = "pearson"
        )
        counter <- counter + 1L
        results[[counter]] <- data.frame(
          Ordering = ordering,
          CurrentMarket = colnames(V)[i],
          LaggedMarket = colnames(V)[j],
          CurrentComponent = i,
          LaggedComponent = j,
          Lag = lag,
          Test = paste0("CrossLag", lag),
          Statistic = unname(a["Statistic"]),
          PValue = unname(a["PValue"]),
          Observations = n - lag
        )
      }
    }
  }
  combine_rows(results)
}


################################################################################
# 9. EMPIRICAL COPULA DISCREPANCIES
################################################################################

################################################################################
# 9.1 Pairwise Independence
################################################################################

# Compare the joint empirical CDF with u * v and with the product of
# the two empirical marginal CDFs. The latter accounts for deviations
# from uniformity in each component.
empirical_independence_discrepancy <- function(V, ordering) {
  stopifnot(is.matrix(V))
  d <- ncol(V)
  grid <- expand.grid(
    u = settings$EmpiricalCopulaGrid,
    v = settings$EmpiricalCopulaGrid
  )
  index <- combn(seq_len(d), 2L)
  results <- list()

  for (j in seq_len(ncol(index))) {
    a <- index[1L, j]
    b <- index[2L, j]
    empirical_joint <- vapply(
      seq_len(nrow(grid)),
      function(k) {
        mean(V[, a] <= grid$u[k] & V[, b] <= grid$v[k])
      },
      numeric(1)
    )
    theoretical_joint <- grid$u * grid$v
    empirical_product <- vapply(
      seq_len(nrow(grid)),
      function(k) {
        mean(V[, a] <= grid$u[k]) * mean(V[, b] <= grid$v[k])
      },
      numeric(1)
    )
    error <- empirical_joint - theoretical_joint
    dependence_error <- empirical_joint - empirical_product
    results[[j]] <- data.frame(
      Ordering = ordering,
      Component_A = a,
      Component_B = b,
      Market_A = colnames(V)[a],
      Market_B = colnames(V)[b],
      GridPoints = nrow(grid),
      MeanAbsoluteError = mean(abs(error)),
      RootMeanSquaredError = sqrt(mean(error^2)),
      MaximumAbsoluteError = max(abs(error)),
      DependenceOnlyMAE = mean(abs(dependence_error)),
      DependenceOnlyRMSE = sqrt(mean(dependence_error^2)),
      DependenceOnlyMaximumError = max(abs(dependence_error))
    )
  }
  combine_rows(results)
}

################################################################################
# 9.2 Joint Calibration across All Components
################################################################################

# For d independent uniform variables the probability that all fall in
# the same tail of size q is q^d for each tail separately.
joint_uniform_discrepancy <- function(V, ordering) {
  stopifnot(is.matrix(V))
  d <- ncol(V)
  q <- seq(0.1, 0.9, by = 0.1)
  empirical_lower <- vapply(
    q,
    function(a) {
      mean(rowSums(V <= a) == d)
    },
    numeric(1)
  )
  empirical_upper <- vapply(
    q,
    function(a) {
      mean(rowSums(V > 1 - a) == d)
    },
    numeric(1)
  )
  data.frame(
    Ordering = ordering,
    Threshold = q,
    Dimension = d,
    EmpiricalLower = empirical_lower,
    EmpiricalUpper = empirical_upper,
    ExpectedProbability = q^d,
    LowerError = empirical_lower - q^d,
    UpperError = empirical_upper - q^d
  )
}


################################################################################
# 10. FINITE-THRESHOLD TAIL CALIBRATION
################################################################################

################################################################################
# 10.1 Gauss-Legendre Quadrature
################################################################################

gauss_legendre <- function(n) {
  i <- seq_len(n - 1L)
  b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, nrow = n, ncol = n)
  J[cbind(i, i + 1L)] <- b
  J[cbind(i + 1L, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  order_index <- order(e$values)
  list(Nodes = e$values[order_index], Weights = 2 * e$vectors[1L, order_index]^2)
}

quadrature <- gauss_legendre(settings$QuadratureNodes)
quadrature_check <- gauss_legendre(settings$QuadratureCheckNodes)
stopifnot(
  abs(sum(quadrature$Weights) - 2) <= 1e-12,
  abs(sum(quadrature_check$Weights) - 2) <= 1e-12
)

################################################################################
# 10.2 Joint Lower-Tail Probability for Elliptical Copulas
################################################################################

elliptical_joint_lower <- function(q, code, theta, eta, rule = quadrature) {
  n <- length(theta)
  eta <- repeat_parameter(eta, n)
  x <- (rule$Nodes + 1) / 2
  w <- rule$Weights / 2

  # The substitution u = q * x^2 places more nodes near zero.
  u <- q * x^2
  weights <- 2 * q * x * w
  m <- length(u)
  conditioning <- rep(u, times = n)
  target <- rep(q, n * m)
  rho <- rep(theta, each = m)
  df <- rep(eta, each = m)
  h <- if (code == 1L) {
    gaussian_h(conditioning, target, rho)
  } else {
    student_h(conditioning, target, rho, df)
  }
  H <- matrix(h, nrow = m, ncol = n)
  as.numeric(crossprod(weights, H))
}

################################################################################
# 10.3 Same-Tail and Opposite-Tail Probabilities
################################################################################

# LL and UU denote two low or two high PITs. LU and UL denote opposite
# tails. Under independence each joint event has probability q^2.
tail_probabilities <- function(q, code, theta, eta) {
  stopifnot(
    length(q) == 1L,
    is.finite(q),
    q > 0,
    q < 0.5
  )
  n <- length(theta)
  eta <- repeat_parameter(eta, n)
  if (!code %in% two_parameter_codes) {
    eta <- rep(0, n)
  }
  stopifnot(validate_bivariate_parameters(code, theta, eta))

  # Evaluate a constant parameter pair once and repeat the result across dates.
  constant <- all(theta == theta[1L]) &&
    all(eta == eta[1L])
  theta_eval <- if (constant) {
    theta[1L]
  } else {
    theta
  }
  eta_eval <- if (constant) {
    eta[1L]
  } else {
    eta
  }
  m <- length(theta_eval)
  quadrature_error <- 0
  integration_fallbacks <- 0L
  maximum_integration_error <- 0
  if (code == 0L) {
    P <- matrix(q^2, nrow = m, ncol = 4L)
  } else if (code %in% c(1L, 2L)) {
    same <- elliptical_joint_lower(q, code, theta_eval, eta_eval, quadrature)
    # Reflect one coordinate for the two opposite-tail events.
    opposite <- elliptical_joint_lower(q, code, -theta_eval, eta_eval, quadrature)
    same_check <- elliptical_joint_lower(
      q,
      code,
      theta_eval,
      eta_eval,
      quadrature_check
    )
    opposite_check <- elliptical_joint_lower(
      q,
      code,
      -theta_eval,
      eta_eval,
      quadrature_check
    )
    same_error <- abs(same - same_check)
    opposite_error <- abs(opposite - opposite_check)
    quadrature_error <- max(same_error, opposite_error)

    # Integrate again if the two quadrature rules differ by more than 1e-6.
    integrate_one <- function(rho, df) {
      f <- function(x) {
        if (code == 1L) {
          a <- qnorm(q)
          dnorm(x) * pnorm((a - rho * x) / sqrt(1 - rho^2))
        } else {
          a <- qt(q, df = df)
          dt(x, df = df) *
            pt((a - rho * x) / sqrt((df + x^2) / (df + 1) * (1 - rho^2)), df = df + 1)
        }
      }
      endpoint <- if (code == 1L) {
        qnorm(q)
      } else {
        qt(q, df = df)
      }
      result <- integrate(
        f,
        lower = -Inf,
        upper = endpoint,
        subdivisions = 1000L,
        rel.tol = 1e-9,
        abs.tol = 1e-12,
        stop.on.error = TRUE
      )
      stopifnot(
        is.finite(result$value),
        is.finite(result$abs.error),
        result$abs.error <= settings$QuadratureTolerance
      )
      c(Value = result$value, Error = result$abs.error)
    }
    same_flags <- which(same_error > settings$QuadratureTolerance)
    opposite_flags <- which(opposite_error > settings$QuadratureTolerance)
    for (j in same_flags) {
      a <- integrate_one(theta_eval[j], eta_eval[j])
      same_check[j] <- a["Value"]
      maximum_integration_error <- max(maximum_integration_error, a["Error"])
      integration_fallbacks <- integration_fallbacks + 1L
    }
    for (j in opposite_flags) {
      a <- integrate_one(-theta_eval[j], eta_eval[j])
      opposite_check[j] <- a["Value"]
      maximum_integration_error <- max(maximum_integration_error, a["Error"])
      integration_fallbacks <- integration_fallbacks + 1L
    }
    P <- cbind(same_check, same_check, opposite_check, opposite_check)
  } else {
    # The first letter refers to the first market in the pair.
    C_eval <- function(u, v) {
      VineCopula::BiCopCDF(
        u1 = rep(u, m),
        u2 = rep(v, m),
        family = code,
        par = theta_eval,
        par2 = eta_eval,
        check.pars = FALSE
      )
    }
    LL <- C_eval(q, q)
    UU <- 2 * q - 1 + C_eval(1 - q, 1 - q)
    LU <- q - C_eval(q, 1 - q)
    UL <- q - C_eval(1 - q, q)
    P <- cbind(LL, UU, LU, UL)
  }
  colnames(P) <- c("LL", "UU", "LU", "UL")
  stopifnot(
    is.matrix(P),
    nrow(P) == m,
    ncol(P) == 4L,
    all(is.finite(P)),
    all(P >= -settings$ProbabilityTolerance),
    all(P <= q + settings$ProbabilityTolerance)
  )

  # Remove rounding errors only after checking the probability bounds.
  P[P < 0] <- 0
  P[P > q] <- q
  if (constant) {
    P <- P[rep(1L, n), , drop = FALSE]
  }
  stopifnot(identical(dim(P), c(as.integer(n), 4L)))
  list(
    Probabilities = P,
    QuadratureDiscrepancy = quadrature_error,
    IntegrationFallbacks = integration_fallbacks,
    MaximumIntegrationError = maximum_integration_error
  )
}

################################################################################
# 10.4 Numerical Checks on Joint Probabilities
################################################################################

tail_unit_audit <- list()
counter <- 0L

for (q in settings$TailThresholds) {
  a <- tail_probabilities(q, code = 0L, theta = rep(0, 5L), eta = 0)
  b <- tail_probabilities(q, code = 1L, theta = rep(0, 5L), eta = 0)
  error <- max(abs(a$Probabilities - q^2), abs(b$Probabilities - q^2))
  counter <- counter + 1L
  tail_unit_audit[[counter]] <- data.frame(
    Test = "Gaussian independence",
    Threshold = q,
    MaximumError = error,
    Valid = error <= 1e-8
  )

  # Check the Gaussian probabilities against the reference integral.
  rho <- 0.65
  g <- tail_probabilities(q, code = 1L, theta = rho, eta = 0)
  reference_g <- integrate(
    function(x) {
      dnorm(x) * pnorm((qnorm(q) - rho * x) / sqrt(1 - rho^2))
    },
    lower = -Inf,
    upper = qnorm(q),
    rel.tol = 1e-10,
    abs.tol = 1e-12
  )$value
  error <- abs(g$Probabilities[1L, "LL"] - reference_g)
  counter <- counter + 1L
  tail_unit_audit[[counter]] <- data.frame(
    Test = "Gaussian joint tail reference",
    Threshold = q,
    MaximumError = error,
    Valid = error <= 1e-7
  )

  # Repeat the check for the Student-t copula.
  nu <- 7.35
  a_q <- qt(q, df = nu)
  t_fit <- tail_probabilities(q, code = 2L, theta = rho, eta = nu)
  reference_t <- integrate(
    function(x) {
      dt(x, df = nu) *
        pt((a_q - rho * x) / sqrt((nu + x^2) / (nu + 1) * (1 - rho^2)), df = nu + 1)
    },
    lower = -Inf,
    upper = a_q,
    rel.tol = 1e-10,
    abs.tol = 1e-12
  )$value
  error <- abs(t_fit$Probabilities[1L, "LL"] - reference_t)
  counter <- counter + 1L
  tail_unit_audit[[counter]] <- data.frame(
    Test = "StudentT joint tail reference",
    Threshold = q,
    MaximumError = error,
    Valid = error <= 1e-7
  )
}

tail_unit_audit <- combine_rows(tail_unit_audit)
write_table(tail_unit_audit, "06_TailProbabilityUnitValidation")
print(tail_unit_audit, row.names = FALSE)
stopifnot(all(tail_unit_audit$Valid))
cat("\nTail probability unit validation: passed\n")

################################################################################
# 10.5 Event Counts and Probability Scores by Pair
################################################################################

# Compare joint events in the original PITs with their fitted probabilities.
# Flag observed and expected counts below five separately.
tail_calibration_pair <- function(U, code, theta, eta) {
  stopifnot(is.matrix(U), ncol(U) == 2L)
  n <- nrow(U)
  u <- U[, 1L]
  v <- U[, 2L]
  theta <- repeat_parameter(theta, n)
  eta <- repeat_parameter(eta, n)
  results <- list()
  counter <- 0L

  for (q in settings$TailThresholds) {
    events <- cbind(
      LL = u <= q & v <= q,
      UU = u > 1 - q & v > 1 - q,
      LU = u <= q & v > 1 - q,
      UL = u > 1 - q & v <= q
    )
    fitted <- tail_probabilities(q, code, theta, eta)
    P <- fitted$Probabilities
    stopifnot(
      identical(dim(events), dim(P)),
      identical(colnames(events), colnames(P))
    )

    for (j in seq_len(4L)) {
      e <- as.numeric(events[, j])
      p <- P[, j]
      residual <- e - p

      # Only the log score needs probabilities strictly inside (0, 1).
      p_log <- clip_pit(p)
      log_loss <- -mean(e * log(p_log) + (1 - e) * log1p(-p_log))
      brier <- mean(residual^2)
      independence_brier <- mean((e - q^2)^2)

      variance_sum <- sum(p * (1 - p))
      standardized_error <- if (variance_sum > settings$MinimumVariance) {
        sum(residual) / sqrt(variance_sum)
      } else {
        NA_real_
      }

      counter <- counter + 1L
      results[[counter]] <- data.frame(
        Zone_A = colnames(U)[1L],
        Zone_B = colnames(U)[2L],
        Threshold = q,
        Tail = colnames(events)[j],
        Observations = n,
        ObservedEvents = sum(e),
        ExpectedEvents = sum(p),
        EmpiricalProbability = mean(e),
        ModelProbability = mean(p),
        ProbabilityError = mean(p) - mean(e),
        AbsoluteProbabilityError = abs(mean(p) - mean(e)),
        BrierScore = brier,
        IndependenceBrierScore = independence_brier,
        BrierImprovement = independence_brier - brier,
        LogLoss = log_loss,
        IndependenceProbability = q^2,
        ModelRelativeToIndependence = mean(p) / q^2,
        StandardizedCalibrationResidual = standardized_error,
        SparseExpectedEvents = sum(p) < 5,
        SparseObservedEvents = sum(e) < 5,
        ProbabilityClips = sum(p_log != p),
        QuadratureDiscrepancy = fitted$QuadratureDiscrepancy,
        IntegrationFallbacks = fitted$IntegrationFallbacks,
        MaximumIntegrationError = fitted$MaximumIntegrationError
      )
    }
  }
  combine_rows(results)
}

################################################################################
# 10.6 All 15 Pairs in the Six-Market Copula
################################################################################

tail_calibration_multivariate <- function(model) {
  index <- combn(seq_len(ncol(model$U)), 2L)
  results <- list()

  for (j in seq_len(ncol(index))) {
    i1 <- index[1L, j]
    i2 <- index[2L, j]

    # Put the local market first in every pair involving DE.
    if (colnames(model$U)[i1] == reference_zone) {
      tmp <- i1
      i1 <- i2
      i2 <- tmp
    }
    U_pair <- model$U[, c(i1, i2), drop = FALSE]
    rho <- model$R[i1, i2]
    eta <- if (model$FamilyCode == 2L) {
      model$Nu
    } else {
      0
    }
    results[[j]] <- tail_calibration_pair(U_pair, model$FamilyCode, rho, eta)
  }
  combine_rows(results)
}


################################################################################
# 11. MODEL DIAGNOSTICS
################################################################################

################################################################################
# 11.1 Model Identifiers
################################################################################

attach_metadata <- function(x, row) {
  if (nrow(x) == 0L) {
    return(x)
  }
  meta <- row[rep(1L, nrow(x)), , drop = FALSE]
  rownames(meta) <- NULL
  rownames(x) <- NULL

  # Keep one copy of any field shared by the results and the model identifiers.
  shared <- intersect(names(meta), names(x))
  for (nm in shared) {
    stopifnot(isTRUE(all.equal(meta[[nm]], x[[nm]], check.attributes = FALSE)))
  }
  x <- x[setdiff(names(x), shared)]
  cbind(meta, x)
}

################################################################################
# 11.2 Diagnostics for One Fitted Copula
################################################################################

diagnose_model <- function(row) {
  started <- Sys.time()
  stage <- "Recover fitted model"
  tryCatch({
    model <- get_model(row)
    U <- model$U
    stopifnot(
      is.matrix(U),
      nrow(U) == settings$Observations,
      ncol(U) == row$Dimension,
      validate_dates(as.Date(rownames(U)), expected_dates)
    )

    stage <- "Rosenblatt transformations"
    if (row$Dimension == 2L) {
      transformations <- rosenblatt_bivariate(
        U,
        model$FamilyCode,
        model$Theta,
        model$Eta
      )
    } else {
      transformations <- multivariate_transformations(model)
    }

    stage <- "Finite-threshold tail calibration"
    tails <- if (row$Dimension == 2L) {
      tail_calibration_pair(U, model$FamilyCode, model$Theta, model$Eta)
    } else {
      tail_calibration_multivariate(model)
    }

    component <- list()
    contemporaneous <- list()
    cross_lag <- list()
    empirical <- list()
    joint <- list()
    transformation_audit <- list()

    for (ordering in names(transformations)) {
      V <- transformations[[ordering]]
      stopifnot(
        is.matrix(V),
        identical(dim(V), dim(U)),
        validate_probability(V)
      )
      stage <- paste(ordering, "component diagnostics")
      component[[ordering]] <- component_diagnostics(V, ordering)
      stage <- paste(ordering, "contemporaneous diagnostics")
      contemporaneous[[ordering]] <- cross_section_diagnostics(V, ordering)
      stage <- paste(ordering, "cross-lag diagnostics")
      cross_lag[[ordering]] <- cross_lag_diagnostics(V, ordering)
      stage <- paste(ordering, "empirical copula discrepancy")
      empirical[[ordering]] <- empirical_independence_discrepancy(V, ordering)
      stage <- paste(ordering, "joint calibration discrepancy")
      joint[[ordering]] <- joint_uniform_discrepancy(V, ordering)

      transformation_audit[[ordering]] <- data.frame(
        Ordering = ordering,
        Observations = nrow(V),
        Dimension = ncol(V),
        Minimum = min(V),
        Maximum = max(V),
        BoundaryValues = sum(V <= 0 | V >= 1),
        ClippedValues = sum(clip_pit(V) != V),
        InvalidValues = sum(!is.finite(V)),
        MatrixPreserved = identical(dim(clip_pit(V)), dim(V)),
        Valid = TRUE
      )
    }

    stage <- "Combine individual diagnostic records"
    component <- combine_rows(component)
    contemporaneous <- combine_rows(contemporaneous)
    cross_lag <- combine_rows(cross_lag)
    empirical <- combine_rows(empirical)
    joint <- combine_rows(joint)
    transformation_audit <- combine_rows(transformation_audit)
    d <- ncol(U)
    stopifnot(
      nrow(component) == 2L * d * 7L,
      nrow(contemporaneous) == 2L * choose(d, 2L) * 4L,
      nrow(cross_lag) == 2L * length(settings$CrossLags) * d * (d - 1L),
      nrow(empirical) == 2L * choose(d, 2L),
      nrow(joint) == 18L,
      nrow(tails) == choose(d, 2L) * length(settings$TailThresholds) * 4L,
      all(transformation_audit$Valid),
      all(transformation_audit$MatrixPreserved)
    )

    sm <- cbind(
      row,
      data.frame(
        Observations = nrow(U),
        ComponentDiagnostics = nrow(component),
        ContemporaneousDiagnostics = nrow(contemporaneous),
        CrossLagDiagnostics = nrow(cross_lag),
        TailDiagnostics = nrow(tails),
        TransformationClips = sum(transformation_audit$ClippedValues),
        InvalidTransformationValues = sum(transformation_audit$InvalidValues),
        MaximumQuadratureDiscrepancy = max(tails$QuadratureDiscrepancy),
        MaximumIntegrationError = max(tails$MaximumIntegrationError),
        StoredLogLik = model$StoredLogLik,
        Valid = TRUE,
        RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
      )
    )

    list(
      Summary = sm,
      Transformations = transformations,
      TransformationAudit = attach_metadata(transformation_audit, row),
      ComponentDiagnostics = attach_metadata(component, row),
      ContemporaneousDiagnostics = attach_metadata(contemporaneous, row),
      CrossLagDiagnostics = attach_metadata(cross_lag, row),
      EmpiricalDiscrepancies = attach_metadata(empirical, row),
      JointDiscrepancies = attach_metadata(joint, row),
      TailCalibration = attach_metadata(tails, row)
    )
  },
  error = function(e) {
    failure <- data.frame(
      ModelID = row$ModelID,
      Framework = row$Framework,
      Dimension = row$Dimension,
      PH = row$PH,
      Family = row$Family,
      Type = row$Type,
      Stage = stage,
      Error = conditionMessage(e),
      Timestamp = as.character(Sys.time())
    )
    write_table(failure, "Supplementary_LastDiagnosticFailure")
    print(failure, row.names = FALSE)
    stop(
      "Diagnostic failure in ",
      row$ModelID,
      " at stage: ",
      stage,
      ". Original error: ",
      conditionMessage(e),
      call. = FALSE
    )
  })
}

################################################################################
# 11.3 Checks on Two- and Six-Dimensional Test Data
################################################################################

# Run the diagnostic functions on synthetic PIT matrices before processing
# the fitted models.
validate_diagnostic_pipeline <- function(d) {
  n <- 60L
  U <- matrix(
    ((seq_len(n * d) * 37) %% 997 + 0.5) / 998,
    nrow = n,
    ncol = d,
    dimnames = list(paste0("Test", seq_len(n)), paste0("Market", seq_len(d)))
  )

  # Include zero and one to check clipping at both boundaries.
  U[1L, 1L] <- 0
  U[n, d] <- 1
  a <- component_diagnostics(U, "Forward")
  b <- cross_section_diagnostics(U, "Forward")
  c_lag <- cross_lag_diagnostics(U, "Forward")
  e <- empirical_independence_discrepancy(U, "Forward")
  j <- joint_uniform_discrepancy(U, "Forward")
  stopifnot(
    nrow(a) == d * 7L,
    nrow(b) == choose(d, 2L) * 4L,
    nrow(c_lag) == length(settings$CrossLags) * d * (d - 1L),
    nrow(e) == choose(d, 2L),
    nrow(j) == 9L,
    identical(dim(clip_pit(U)), dim(U)),
    identical(dim(normal_scores(U)), dim(U))
  )
  data.frame(
    Dimension = d,
    ComponentRecords = nrow(a),
    ContemporaneousRecords = nrow(b),
    CrossLagRecords = nrow(c_lag),
    EmpiricalRecords = nrow(e),
    JointRecords = nrow(j),
    Valid = TRUE
  )
}

pipeline_audit <- combine_rows(lapply(c(2L, 6L), validate_diagnostic_pipeline))
write_table(pipeline_audit, "00_DiagnosticPipelineUnitValidation")
print(pipeline_audit, row.names = FALSE)
stopifnot(all(pipeline_audit$Valid))
cat("\nComplete diagnostic pipeline unit validation: passed\n")

################################################################################
# 11.4 Diagnostic Manifest and Recovery of Interrupted Runs
################################################################################

# The manifest records the inputs, settings, package versions and functions
# used to produce the individual diagnostic files.
manifest <- list(
  SourceMD5 = source_hashes,
  Settings = settings,
  DiagnosticGrid = diagnostic_grid,
  RouteMap = route_map,
  Dates = expected_dates,
  Zones = zones,
  TwoParameterCodes = two_parameter_codes,
  RVersion = R.version.string,
  PackageVersions = sapply(
    required_packages,
    function(x) {
      as.character(packageVersion(x))
    }
  ),
  Functions = lapply(
    list(
      validate_dates,
      clip_pit,
      normal_scores,
      validate_probability,
      repeat_parameter,
      safe_mean,
      get_model,
      validate_bivariate_parameters,
      gaussian_h,
      student_h,
      bivariate_h,
      rosenblatt_bivariate,
      rosenblatt_multivariate,
      multivariate_transformations,
      uniformity_ks,
      uniformity_cvm,
      berkowitz_test,
      ljung_box,
      component_diagnostics,
      correlation_test,
      cross_section_diagnostics,
      cross_lag_diagnostics,
      empirical_independence_discrepancy,
      joint_uniform_discrepancy,
      gauss_legendre,
      elliptical_joint_lower,
      tail_probabilities,
      tail_calibration_pair,
      tail_calibration_multivariate,
      attach_metadata,
      diagnose_model
    ),
    deparse
  )
)

# Archive incompatible results from an interrupted run before starting again.
archive_incompatible_run <- function() {
  stopifnot(!file.exists(checkpoint_path), !file.exists(completion))
  target <- file.path(
    archive_dir,
    paste0("PreviousRun_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  )
  if (dir.exists(target)) {
    target <- tempfile(pattern = "PreviousRun_", tmpdir = archive_dir)
  }
  dir.create(target, recursive = TRUE)
  stopifnot(dir.exists(target))
  old_manifest <- file.path(target, basename(manifest_path))
  old_candidates <- file.path(target, "Candidates")

  # Move the candidate files and their manifest together.
  if (dir.exists(cache_dir)) {
    stopifnot(file.rename(cache_dir, old_candidates))
  }

  if (file.exists(manifest_path)) {
    if (!file.rename(manifest_path, old_manifest)) {
      if (dir.exists(old_candidates)) {
        file.rename(old_candidates, cache_dir)
      }
      stop("Could not safely archive the previous manifest.")
    }
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(cache_dir))
  cat("\nPrevious incompatible diagnostic run archived at:\n", target, "\n")
  target
}

archived_run <- NA_character_
existing_candidates <- list.files(cache_dir, pattern = "\\.rds$")

if (file.exists(manifest_path)) {
  old_manifest <- read_safe(manifest_path)
  if (!identical(old_manifest, manifest)) {
    archived_run <- archive_incompatible_run()
    save_safe(manifest, manifest_path)
  } else {
    cat("\nCompatible diagnostic manifest recovered.\n")
  }
} else {
  if (length(existing_candidates) > 0L) {
    archived_run <- archive_incompatible_run()
  }
  save_safe(manifest, manifest_path)
}

manifest_hash <- md5(manifest_path)
cat("\nDiagnostic manifest MD5:", manifest_hash, "\n")

################################################################################
# 11.5 Individual Model Checkpoints
################################################################################

run_diagnostic <- function(row) {
  id <- row$ModelID
  path <- file.path(cache_dir, paste0(id, ".rds"))
  signature <- list(Manifest = manifest_hash, ModelID = id)
  old <- read_safe(path)
  if (!is.null(old)) {
    compatible <- identical(old$Signature, signature) &&
      isTRUE(old$Result$Summary$Valid)
    if (compatible) {
      transformations <- old$Result$Transformations
      path_valid <- all(
        vapply(
          transformations,
          function(V) {
            is.matrix(V) &&
              nrow(V) == settings$Observations &&
              ncol(V) == row$Dimension && validate_probability(V)
          },
          logical(1)
        )
      )
      if (identical(names(transformations), c("Forward", "Reverse")) && path_valid) {
        return(list(Result = old$Result, Recovered = TRUE))
      }
    }
  }
  result <- diagnose_model(row)
  save_safe(list(Signature = signature, Result = result), path)
  list(Result = result, Recovered = FALSE)
}

################################################################################
# 11.6 Diagnostics for All Unique Models
################################################################################

cat("Unique models:", nrow(diagnostic_grid), "\n")

diagnostic_started <- Sys.time()
diagnostic_fits <- setNames(
  vector("list", nrow(diagnostic_grid)),
  diagnostic_grid$ModelID
)
recovery_status <- logical(nrow(diagnostic_grid))

for (i in seq_len(nrow(diagnostic_grid))) {
  row <- diagnostic_grid[i, , drop = FALSE]
  result <- run_diagnostic(row)
  diagnostic_fits[[row$ModelID]] <- result$Result
  recovery_status[i] <- result$Recovered
  sm <- result$Result$Summary
  elapsed <- as.numeric(difftime(Sys.time(), diagnostic_started, units = "mins"))
  cat(
    sprintf(
      paste0("[%04d/%04d] %s | %s | %s | ", "Valid %s | %s | Elapsed %.2f min\n"),
      i,
      nrow(diagnostic_grid),
      row$ModelID,
      row$Type,
      row$Family,
      sm$Valid,
      if (result$Recovered) {
        "Recovered"
      } else {
        "Diagnosed"
      },
      elapsed
    )
  )
  flush.console()
  stopifnot(isTRUE(sm$Valid))
}

################################################################################
# 11.7 Combined Diagnostics and Rosenblatt Paths
################################################################################

collect_result <- function(field) {
  combine_rows(
    lapply(
      diagnostic_fits,
      function(x) {
        x[[field]]
      }
    )
  )
}

diagnostic_results <- collect_result("Summary")
diagnostic_results$RecoveredFromCheckpoint <- recovery_status

component_results <- collect_result("ComponentDiagnostics")
contemporaneous_results <- collect_result("ContemporaneousDiagnostics")
cross_lag_results <- collect_result("CrossLagDiagnostics")
empirical_results <- collect_result("EmpiricalDiscrepancies")
joint_results <- collect_result("JointDiscrepancies")
tail_results <- collect_result("TailCalibration")
transformation_audit <- collect_result("TransformationAudit")

rosenblatt_paths <- lapply(
  diagnostic_fits,
  function(x) {
    x$Transformations
  }
)

stopifnot(
  nrow(diagnostic_results) == nrow(diagnostic_grid),
  all(diagnostic_results$Valid),
  !anyDuplicated(diagnostic_results$ModelID),
  nrow(transformation_audit) == 2L * nrow(diagnostic_grid),
  all(transformation_audit$Valid),
  all(transformation_audit$MatrixPreserved),
  nrow(component_results) == sum(diagnostic_results$ComponentDiagnostics),
  nrow(contemporaneous_results) == sum(diagnostic_results$ContemporaneousDiagnostics),
  nrow(cross_lag_results) == sum(diagnostic_results$CrossLagDiagnostics),
  nrow(tail_results) == sum(diagnostic_results$TailDiagnostics)
)

write_table(diagnostic_results, "07_DiagnosticModelResults")
write_table(transformation_audit, "08_RosenblattTransformationAudit")
cat("\nComplete diagnostic grid: passed\n")


################################################################################
# 12. MULTIPLE TESTING
################################################################################

################################################################################
# 12.1 Holm Adjustment
################################################################################

# Apply Holm to the finite p-values in each group. Descriptive statistics
# without p-values stay outside the adjustment.
adjust_holm <- function(x, group_columns) {
  x$HolmPValue <- NA_real_
  valid <- is.finite(x$PValue)
  stopifnot(all(x$PValue[valid] >= 0 & x$PValue[valid] <= 1))
  if (any(valid)) {
    groups <- do.call(
      interaction,
      c(x[group_columns], list(drop = TRUE, lex.order = TRUE))
    )
    index <- split(which(valid), groups[valid])
    for (i in index) {
      x$HolmPValue[i] <- p.adjust(x$PValue[i], method = "holm")
    }
  }
  x$RawReject <- ifelse(
    is.finite(x$PValue),
    x$PValue < settings$SignificanceLevel,
    NA
  )
  x$HolmReject <- ifelse(
    is.finite(x$HolmPValue),
    x$HolmPValue < settings$SignificanceLevel,
    NA
  )
  x
}

################################################################################
# 12.2 All Unique Models
################################################################################

# Group by marginal criterion, dimension, ordering and test. For component
# tests, adjust the first PIT separately from the conditional PITs.
adjustment_groups <- c("Framework", "Dimension", "Ordering", "Test")
component_results <- adjust_holm(
  component_results,
  c(adjustment_groups, "FirstComponent")
)

contemporaneous_results <- adjust_holm(contemporaneous_results, adjustment_groups)
cross_lag_results <- adjust_holm(cross_lag_results, adjustment_groups)

################################################################################
# 12.3 Primary Selections
################################################################################

# Recalculate the adjustments for the primary models only. This changes
# the number of tests in each group.
primary_component <- adjust_holm(
  subset(component_results, PrimarySelected),
  c(adjustment_groups, "FirstComponent")
)
primary_contemporaneous <- adjust_holm(
  subset(contemporaneous_results, PrimarySelected),
  adjustment_groups
)
primary_cross_lag <- adjust_holm(
  subset(cross_lag_results, PrimarySelected),
  adjustment_groups
)

write_table(component_results, "09_AllComponentDiagnostics")
write_table(contemporaneous_results, "10_AllContemporaneousDiagnostics")
write_table(cross_lag_results, "11_AllCrossLagDiagnostics")

write_table(primary_component, "12_PrimaryComponentDiagnostics")
write_table(primary_contemporaneous, "13_PrimaryContemporaneousDiagnostics")
write_table(primary_cross_lag, "14_PrimaryCrossLagDiagnostics")

write_table(empirical_results, "15_EmpiricalCopulaDiscrepancies")
write_table(joint_results, "16_JointCalibrationDiscrepancies")
write_table(tail_results, "17_AllFiniteTailCalibration")

################################################################################
# 12.4 Rejection Counts by Test
################################################################################

rejection_summary <- function(x, group_columns) {
  groups <- do.call(
    interaction,
    c(x[group_columns], list(drop = TRUE, lex.order = TRUE))
  )
  indices <- split(seq_len(nrow(x)), groups)
  results <- lapply(
    indices,
    function(i) {
      a <- x[i, , drop = FALSE]
      tested <- sum(is.finite(a$PValue))
      raw <- sum(a$RawReject, na.rm = TRUE)
      holm <- sum(a$HolmReject, na.rm = TRUE)
      cbind(
        a[1L, group_columns, drop = FALSE],
        data.frame(
          Records = nrow(a),
          AvailablePValues = tested,
          UnavailablePValues = nrow(a) - tested,
          RawRejections = raw,
          HolmRejections = holm,
          RawRejectionShare = if (tested > 0L) raw / tested else NA_real_,
          HolmRejectionShare = if (tested > 0L) holm / tested else NA_real_
        )
      )
    }
  )
  combine_rows(results)
}

primary_component_summary <- rejection_summary(
  primary_component,
  c("Dimension", "Ordering", "FirstComponent", "Test")
)
primary_contemporaneous_summary <- rejection_summary(
  primary_contemporaneous,
  c("Dimension", "Ordering", "Test")
)
primary_cross_lag_summary <- rejection_summary(
  primary_cross_lag,
  c("Dimension", "Ordering", "Test")
)

write_table(primary_component_summary, "18_PrimaryComponentRejectionSummary")
write_table(
  primary_contemporaneous_summary,
  "19_PrimaryContemporaneousRejectionSummary"
)
write_table(primary_cross_lag_summary, "20_PrimaryCrossLagRejectionSummary")

cat("\nPrimary component diagnostics\n")
print(primary_component_summary, row.names = FALSE)
cat("\nPrimary contemporaneous diagnostics\n")
print(primary_contemporaneous_summary, row.names = FALSE)


################################################################################
# 13. MODEL-LEVEL SUMMARIES
################################################################################

################################################################################
# 13.1 Diagnostics by Model Identifier
################################################################################

component_by_model <- split(component_results, component_results$ModelID)
contemporaneous_by_model <- split(
  contemporaneous_results,
  contemporaneous_results$ModelID
)
cross_lag_by_model <- split(cross_lag_results, cross_lag_results$ModelID)
empirical_by_model <- split(empirical_results, empirical_results$ModelID)
tail_by_model <- split(tail_results, tail_results$ModelID)

extract_diagnostic_metrics <- function(a, b, e, t) {
  data.frame(
    MeanKSStatistic = safe_mean(a$Statistic[a$Test == "KS"]),
    MeanCvMStatistic = safe_mean(a$Statistic[a$Test == "CvM"]),
    MeanAbsoluteSpearman = safe_mean(abs(b$Statistic[b$Test == "Spearman"])),
    MeanDistanceCorrelation = safe_mean(b$Statistic[b$Test == "DistanceCorrelation"]),
    MeanEmpiricalCopulaRMSE = mean(e$RootMeanSquaredError),
    MeanDependenceOnlyRMSE = mean(e$DependenceOnlyRMSE),
    MeanTailMAE = mean(t$AbsoluteProbabilityError),
    MeanTailBrier = mean(t$BrierScore),
    MeanTailBrierImprovement = mean(t$BrierImprovement),
    MeanTailLogLoss = mean(t$LogLoss)
  )
}

# Use the forward ordering for the model summaries. Exclude the unchanged
# first component from the univariate counts. The main tail scores use
# the 5% and 10% thresholds.
model_summary <- list()
for (i in seq_len(nrow(diagnostic_grid))) {
  row <- diagnostic_grid[i, , drop = FALSE]
  id <- row$ModelID
  a <- subset(component_by_model[[id]], Ordering == "Forward" & !FirstComponent)
  b <- subset(contemporaneous_by_model[[id]], Ordering == "Forward")
  c_lag <- subset(cross_lag_by_model[[id]], Ordering == "Forward")
  e <- subset(empirical_by_model[[id]], Ordering == "Forward")
  t <- tail_by_model[[id]]
  t_main <- subset(t, Threshold %in% c(0.05, 0.10))
  metrics <- extract_diagnostic_metrics(a, b, e, t_main)
  flags <- data.frame(
    ConditionalKSRejectRaw = any(a$Test == "KS" & a$RawReject, na.rm = TRUE),
    ConditionalKSRejectHolm = any(a$Test == "KS" & a$HolmReject, na.rm = TRUE),
    ConditionalBerkowitzRejectHolm = any(
      a$Test == "Berkowitz" & a$HolmReject,
      na.rm = TRUE
    ),
    SerialRejectHolm = any(a$Test %in% c("LB7", "LB14") & a$HolmReject, na.rm = TRUE),
    SquaredSerialRejectHolm = any(
      a$Test %in% c("SquaredLB7", "SquaredLB14") &
        a$HolmReject,
      na.rm = TRUE
    ),
    ContemporaneousRejectHolm = any(b$HolmReject, na.rm = TRUE),
    CrossLagRejectHolm = any(c_lag$HolmReject, na.rm = TRUE),
    AvailableConditionalPValues = sum(is.finite(a$PValue)),
    AvailableContemporaneousPValues = sum(is.finite(b$PValue)),
    AvailableCrossLagPValues = sum(is.finite(c_lag$PValue)),
    SparseTailRecords = sum(t$SparseExpectedEvents | t$SparseObservedEvents)
  )
  model_summary[[i]] <- cbind(row, flags, metrics)
}

model_summary <- combine_rows(model_summary)
model_summary$AnyConditionalDiagnosticFlag <-
  model_summary$ConditionalKSRejectHolm |
  model_summary$ConditionalBerkowitzRejectHolm |
  model_summary$SerialRejectHolm |
  model_summary$SquaredSerialRejectHolm |
  model_summary$ContemporaneousRejectHolm |
  model_summary$CrossLagRejectHolm

write_table(model_summary, "21_ModelLevelDiagnosticSummary")

################################################################################
# 13.2 Diagnostics by Selection Rule
################################################################################

# Table 22 retains the Holm adjustments across all unique models. For the
# static copulas in Appendix F, use BIC margins and the StaticBIC route
# in two dimensions or the FinalBIC route in six dimensions.
model_metrics <- setdiff(names(model_summary), names(diagnostic_grid))
route_diagnostics <- merge(
  route_map,
  model_summary[c("ModelID", model_metrics)],
  by = "ModelID",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(nrow(route_diagnostics) == 2400L, !anyNA(route_diagnostics$MeanTailMAE))
write_table(route_diagnostics, "22_AllRouteDiagnosticSummaries")

primary_model_summary <- subset(model_summary, PrimarySelected)
stopifnot(nrow(primary_model_summary) == 144L)
write_table(primary_model_summary, "23_PrimaryModelDiagnosticSummary")

################################################################################
# 13.3 Diagnostic Flags for the Primary Models
################################################################################

# Tables 24 and 25 use the adjustments from Section 12.3. The primary
# bivariate selection permits both static and GAS copulas.
primary_flags <- list()
primary_ids <- primary_model_summary$ModelID
for (i in seq_along(primary_ids)) {
  id <- primary_ids[i]
  a <- subset(
    primary_component,
    ModelID == id & Ordering == "Forward" & !FirstComponent
  )
  b <- subset(primary_contemporaneous, ModelID == id & Ordering == "Forward")
  c_lag <- subset(primary_cross_lag, ModelID == id & Ordering == "Forward")
  primary_flags[[i]] <- data.frame(
    ModelID = id,
    UniformityFlag = any(a$Test == "KS" & a$HolmReject, na.rm = TRUE),
    BerkowitzFlag = any(a$Test == "Berkowitz" & a$HolmReject, na.rm = TRUE),
    SerialFlag = any(a$Test %in% c("LB7", "LB14") & a$HolmReject, na.rm = TRUE),
    SquaredSerialFlag = any(
      a$Test %in% c("SquaredLB7", "SquaredLB14") &
        a$HolmReject,
      na.rm = TRUE
    ),
    ContemporaneousFlag = any(b$HolmReject, na.rm = TRUE),
    CrossLagFlag = any(c_lag$HolmReject, na.rm = TRUE),
    MissingExpectedPValues = sum(!is.finite(a$PValue) & a$Test != "CvM") +
      sum(!is.finite(b$PValue) & b$Test != "DistanceCorrelation") +
      sum(!is.finite(c_lag$PValue))
  )
}

primary_flags <- combine_rows(primary_flags)
flag_columns <- c(
  "UniformityFlag",
  "BerkowitzFlag",
  "SerialFlag",
  "SquaredSerialFlag",
  "ContemporaneousFlag",
  "CrossLagFlag"
)
primary_flags$AnyFlag <- rowSums(primary_flags[flag_columns]) > 0

primary_flags <- merge(
  diagnostic_grid[diagnostic_grid$PrimarySelected, , drop = FALSE],
  primary_flags,
  by = "ModelID",
  all.x = TRUE,
  sort = FALSE
)
stopifnot(nrow(primary_flags) == 144L, !anyNA(primary_flags$AnyFlag))
write_table(primary_flags, "24_PrimaryDiagnosticFlags")

primary_flag_summary <- aggregate(
  primary_flags[c(flag_columns, "AnyFlag", "MissingExpectedPValues")],
  by = primary_flags[c("Dimension", "Type")],
  FUN = sum
)

primary_model_counts <- aggregate(
  ModelID ~ Dimension + Type,
  data = primary_flags,
  FUN = length
)
names(primary_model_counts)[3L] <- "Models"
primary_flag_summary <- merge(
  primary_flag_summary,
  primary_model_counts,
  by = c("Dimension", "Type")
)
write_table(primary_flag_summary, "25_PrimaryDiagnosticFlagSummary")

cat("\nPrimary diagnostic flags\n")
print(primary_flag_summary, row.names = FALSE)


################################################################################
# 14. STATIC AND DYNAMIC BIVARIATE COPULAS
################################################################################

################################################################################
# 14.1 Joint BIC and Static BIC
################################################################################

final_route <- subset(route_diagnostics, Dimension == 2L & Route == "FinalBIC")
static_route <- subset(route_diagnostics, Dimension == 2L & Route == "StaticBIC")

comparison_metrics <- c(
  "MeanKSStatistic",
  "MeanCvMStatistic",
  "MeanAbsoluteSpearman",
  "MeanDistanceCorrelation",
  "MeanEmpiricalCopulaRMSE",
  "MeanDependenceOnlyRMSE",
  "MeanTailMAE",
  "MeanTailBrier",
  "MeanTailLogLoss"
)

comparison_columns <- c(
  "Framework",
  "PairID",
  "Pair",
  "PH",
  "ModelID",
  "Family",
  "Type",
  comparison_metrics
)

static_dynamic_comparison <- merge(
  final_route[comparison_columns],
  static_route[comparison_columns],
  by = c("Framework", "PairID", "Pair", "PH"),
  suffixes = c("_Final", "_Static"),
  all = TRUE
)
stopifnot(
  nrow(static_dynamic_comparison) == 240L,
  !anyNA(static_dynamic_comparison$ModelID_Final),
  !anyNA(static_dynamic_comparison$ModelID_Static)
)

static_dynamic_comparison$DynamicSelected <-
  static_dynamic_comparison$Type_Final == "GAS"

# A positive difference means a smaller discrepancy under joint BIC.
for (metric in comparison_metrics) {
  static_dynamic_comparison[[paste0(metric, "Improvement")]] <-
    static_dynamic_comparison[[paste0(metric, "_Static")]] -
    static_dynamic_comparison[[paste0(metric, "_Final")]]
}
write_table(static_dynamic_comparison, "26_StaticDynamicDiagnosticComparison")

################################################################################
# 14.2 Series Where Joint BIC Selects GAS
################################################################################

# Compare GAS with the preferred static copula for the same pair and hour.
# The family or rotation can differ between the two selections.
primary_dynamic_comparison <- subset(
  static_dynamic_comparison,
  Framework == "BIC" & DynamicSelected
)
stopifnot(nrow(primary_dynamic_comparison) == sum(primary_bivariate$Type == "GAS"))

dynamic_improvement_columns <- grep(
  "Improvement$",
  names(primary_dynamic_comparison),
  value = TRUE
)
dynamic_improvement_summary <- data.frame(
  Metric = dynamic_improvement_columns,
  MeanImprovement = vapply(
    primary_dynamic_comparison[dynamic_improvement_columns],
    safe_mean,
    numeric(1)
  ),
  ImprovedModels = vapply(
    primary_dynamic_comparison[dynamic_improvement_columns],
    function(x) {
      sum(x > 0, na.rm = TRUE)
    },
    numeric(1)
  ),
  AvailableComparisons = vapply(
    primary_dynamic_comparison[dynamic_improvement_columns],
    function(x) {
      sum(is.finite(x))
    },
    numeric(1)
  ),
  ComparedModels = nrow(primary_dynamic_comparison)
)

write_table(primary_dynamic_comparison, "27_PrimaryGASDiagnosticComparison")
write_table(dynamic_improvement_summary, "28_PrimaryGASImprovementSummary")

cat("\nStatic and GAS diagnostics\n")
print(dynamic_improvement_summary, row.names = FALSE)


################################################################################
# 15. BIVARIATE AND SIX-MARKET COPULAS
################################################################################

################################################################################
# 15.1 Local-DE Pairs Implied by the Six-Market Copula
################################################################################

# Extract the five local-DE pairs from each six-market model. Use the
# forward ordering for both models so the German PIT is conditional
# on the local PIT in each comparison.
multivariate_grid <- subset(diagnostic_grid, Dimension == 6L)
extracted_diagnostics <- list()
counter <- 0L

for (i in seq_len(nrow(multivariate_grid))) {
  row <- multivariate_grid[i, , drop = FALSE]
  model <- get_model(row)
  for (zone in local_zones) {
    U_pair <- model$U[, c(zone, reference_zone), drop = FALSE]
    rho <- model$R[zone, reference_zone]
    eta <- if (model$FamilyCode == 2L) {
      model$Nu
    } else {
      0
    }
    V <- rosenblatt_bivariate(U_pair, model$FamilyCode, rho, eta)
    a <- subset(component_diagnostics(V$Forward, "Forward"), !FirstComponent)
    b <- cross_section_diagnostics(V$Forward, "Forward")
    e <- empirical_independence_discrepancy(V$Forward, "Forward")

    # Use the tail probabilities already calculated for this pair.
    t <- subset(
      tail_by_model[[row$ModelID]],
      Zone_A == zone & Zone_B == reference_zone & Threshold %in% c(0.05, 0.10)
    )
    stopifnot(nrow(t) == 8L)
    metrics <- extract_diagnostic_metrics(a, b, e, t)
    counter <- counter + 1L
    extracted_diagnostics[[counter]] <- cbind(
      data.frame(
        ModelID = row$ModelID,
        Framework = row$Framework,
        PairID = sprintf("%s_DE_PH%02d", zone, row$PH),
        PH = row$PH,
        Zone = zone,
        Family = row$Family
      ),
      metrics
    )
  }
  cat(
    sprintf("Extracted multivariate diagnostics: %d/%d\n", i, nrow(multivariate_grid))
  )
  flush.console()
}

extracted_diagnostics <- combine_rows(extracted_diagnostics)
stopifnot(nrow(extracted_diagnostics) == nrow(multivariate_grid) * 5L)
write_table(extracted_diagnostics, "29_ExtractedMultivariateMarginDiagnostics")

################################################################################
# 15.2 Comparison by Marginal Criterion, Market Pair and Hour
################################################################################

multivariate_final <- subset(route_map, Dimension == 6L & Route == "FinalBIC")
multivariate_final_extracted <- merge(
  multivariate_final[c("ModelID", "Framework", "PH")],
  extracted_diagnostics,
  by = c("ModelID", "Framework", "PH"),
  all.x = TRUE
)
stopifnot(nrow(multivariate_final_extracted) == 240L)

bivariate_final <- subset(route_diagnostics, Dimension == 2L & Route == "FinalBIC")
bivariate_metrics <- c(
  "Framework",
  "PairID",
  "PH",
  "ModelID",
  "Pair",
  "Type",
  "Family",
  comparison_metrics
)

bivariate_multivariate_comparison <- merge(
  bivariate_final[bivariate_metrics],
  multivariate_final_extracted,
  by = c("Framework", "PairID", "PH"),
  suffixes = c("_Bivariate", "_Multivariate"),
  all = TRUE
)
stopifnot(
  nrow(bivariate_multivariate_comparison) == 240L,
  !anyNA(bivariate_multivariate_comparison$ModelID_Bivariate),
  !anyNA(bivariate_multivariate_comparison$ModelID_Multivariate)
)


# Subtract the bivariate score so that a positive difference favours it.
for (metric in comparison_metrics) {
  bivariate_multivariate_comparison[[paste0(metric, "BivariateAdvantage")]] <-
    bivariate_multivariate_comparison[[paste0(metric, "_Multivariate")]] -
    bivariate_multivariate_comparison[[paste0(metric, "_Bivariate")]]
}
write_table(
  bivariate_multivariate_comparison,
  "30_BivariateMultivariateDiagnosticComparison"
)

################################################################################
# 15.3 Results for BIC Margins
################################################################################

primary_bivariate_multivariate <- subset(
  bivariate_multivariate_comparison,
  Framework == "BIC"
)
stopifnot(nrow(primary_bivariate_multivariate) == 120L)
advantage_columns <- grep(
  "BivariateAdvantage$",
  names(primary_bivariate_multivariate),
  value = TRUE
)

bivariate_multivariate_summary <- data.frame(
  Metric = advantage_columns,
  MeanBivariateAdvantage = vapply(
    primary_bivariate_multivariate[advantage_columns],
    safe_mean,
    numeric(1)
  ),
  BivariatePreferred = vapply(
    primary_bivariate_multivariate[advantage_columns],
    function(x) {
      sum(x > 0, na.rm = TRUE)
    },
    numeric(1)
  ),
  AvailableComparisons = vapply(
    primary_bivariate_multivariate[advantage_columns],
    function(x) {
      sum(is.finite(x))
    },
    numeric(1)
  ),
  ComparedPairHours = 120L
)
write_table(bivariate_multivariate_summary, "31_PrimaryBivariateMultivariateSummary")

cat("\nBivariate and six-market diagnostics\n")
print(bivariate_multivariate_summary, row.names = FALSE)


################################################################################
# 16. TAIL CALIBRATION BY MARKET AND THRESHOLD
################################################################################

################################################################################
# 16.1 Primary Tail Probabilities
################################################################################

primary_tail <- subset(tail_results, PrimarySelected)
primary_bivariate_tail <- subset(primary_tail, Dimension == 2L)
primary_multivariate_tail <- subset(primary_tail, Dimension == 6L)
stopifnot(
  nrow(primary_bivariate_tail) == 120L * 3L * 4L,
  nrow(primary_multivariate_tail) == 24L * 15L * 3L * 4L
)

primary_tail_summary <- aggregate(
  cbind(
    EmpiricalProbability,
    ModelProbability,
    ProbabilityError,
    AbsoluteProbabilityError,
    BrierScore,
    IndependenceBrierScore,
    BrierImprovement,
    ModelRelativeToIndependence
  ) ~ Dimension + Type + Threshold + Tail,
  data = primary_tail,
  FUN = mean
)

write_table(primary_tail, "32_PrimaryTailCalibration")
write_table(primary_tail_summary, "33_PrimaryTailCalibrationSummary")

################################################################################
# 16.2 Sparse Joint Events
################################################################################

sparse_tail_summary <- aggregate(
  cbind(
    SparseExpectedEvents,
    SparseObservedEvents
  ) ~ Dimension + Type + Threshold + Tail,
  data = primary_tail,
  FUN = sum
)
write_table(sparse_tail_summary, "34_SparseTailEventSummary")

cat("\nSPARSE JOINT TAIL EVENT DIAGNOSTICS\n")
print(sparse_tail_summary, row.names = FALSE)

################################################################################
# 16.3 Local-DE Tail Comparisons
################################################################################

# Match on market pair, delivery hour, threshold and tail direction.
mv_germany_tail <- subset(primary_multivariate_tail, Zone_B == reference_zone)
stopifnot(nrow(mv_germany_tail) == 120L * 3L * 4L)
tail_comparison_fields <- c(
  "Zone_A",
  "Zone_B",
  "PH",
  "Threshold",
  "Tail",
  "ObservedEvents",
  "ExpectedEvents",
  "EmpiricalProbability",
  "ModelProbability",
  "AbsoluteProbabilityError",
  "BrierScore",
  "LogLoss"
)

matched_tail_comparison <- merge(
  primary_bivariate_tail[tail_comparison_fields],
  mv_germany_tail[tail_comparison_fields],
  by = c("Zone_A", "Zone_B", "PH", "Threshold", "Tail"),
  suffixes = c("_Bivariate", "_Multivariate"),
  all = TRUE
)
stopifnot(
  nrow(matched_tail_comparison) == 1440L,
  !anyNA(matched_tail_comparison$ObservedEvents_Bivariate),
  !anyNA(matched_tail_comparison$ObservedEvents_Multivariate),
  all(
    matched_tail_comparison$ObservedEvents_Bivariate ==
      matched_tail_comparison$ObservedEvents_Multivariate
  )
)

matched_tail_comparison$BivariateMAEAdvantage <-
  matched_tail_comparison$AbsoluteProbabilityError_Multivariate -
  matched_tail_comparison$AbsoluteProbabilityError_Bivariate
matched_tail_comparison$BivariateBrierAdvantage <-
  matched_tail_comparison$BrierScore_Multivariate -
  matched_tail_comparison$BrierScore_Bivariate
matched_tail_comparison$BivariateLogLossAdvantage <-
  matched_tail_comparison$LogLoss_Multivariate -
  matched_tail_comparison$LogLoss_Bivariate

matched_tail_summary <- aggregate(
  cbind(
    EmpiricalProbability_Bivariate,
    ModelProbability_Bivariate,
    ModelProbability_Multivariate,
    AbsoluteProbabilityError_Bivariate,
    AbsoluteProbabilityError_Multivariate,
    BivariateMAEAdvantage,
    BivariateBrierAdvantage,
    BivariateLogLossAdvantage
  ) ~ Zone_A + Threshold + Tail,
  data = matched_tail_comparison,
  FUN = mean
)

write_table(matched_tail_comparison, "35_MatchedBivariateMultivariateTailCalibration")
write_table(matched_tail_summary, "36_MatchedTailCalibrationSummary")


################################################################################
# 17. SENSITIVITY ANALYSIS
################################################################################

################################################################################
# 17.1 Rosenblatt Ordering
################################################################################

ordering_summary <- aggregate(
  cbind(
    RootMeanSquaredError,
    DependenceOnlyRMSE,
    MaximumAbsoluteError
  ) ~ ModelID + Framework + Dimension +
    Type + PrimarySelected + Ordering,
  data = empirical_results,
  FUN = mean
)

forward <- subset(ordering_summary, Ordering == "Forward")
reverse <- subset(ordering_summary, Ordering == "Reverse")

ordering_comparison <- merge(
  forward,
  reverse,
  by = c("ModelID", "Framework", "Dimension", "Type", "PrimarySelected"),
  suffixes = c("_Forward", "_Reverse")
)
ordering_comparison$AbsoluteRMSEDifference <-
  abs(
    ordering_comparison$RootMeanSquaredError_Forward -
      ordering_comparison$RootMeanSquaredError_Reverse
  )

stopifnot(nrow(ordering_comparison) == nrow(diagnostic_grid))
write_table(ordering_comparison, "37_RosenblattOrderingSensitivity")

################################################################################
# 17.2 AIC and BIC Marginal Models
################################################################################

marginal_bic <- subset(route_diagnostics, Framework == "BIC" & Route == "FinalBIC")
marginal_aic <- subset(route_diagnostics, Framework == "AIC" & Route == "FinalBIC")

marginal_bic$ComparisonID <- ifelse(
  marginal_bic$Dimension == 2L,
  marginal_bic$PairID,
  sprintf("MV_PH%02d", marginal_bic$PH)
)
marginal_aic$ComparisonID <- ifelse(
  marginal_aic$Dimension == 2L,
  marginal_aic$PairID,
  sprintf("MV_PH%02d", marginal_aic$PH)
)

marginal_columns <- c(
  "Dimension",
  "ComparisonID",
  "Type",
  "Family",
  "MeanKSStatistic",
  "MeanCvMStatistic",
  "MeanEmpiricalCopulaRMSE",
  "MeanDependenceOnlyRMSE",
  "MeanTailMAE",
  "MeanTailBrier"
)

marginal_sensitivity <- merge(
  marginal_bic[marginal_columns],
  marginal_aic[marginal_columns],
  by = c("Dimension", "ComparisonID"),
  suffixes = c("_BIC", "_AIC"),
  all = TRUE
)
stopifnot(
  nrow(marginal_sensitivity) == 144L,
  !anyNA(marginal_sensitivity$Family_BIC),
  !anyNA(marginal_sensitivity$Family_AIC)
)

marginal_sensitivity$SameTypeAndFamily <-
  marginal_sensitivity$Type_BIC == marginal_sensitivity$Type_AIC &
  marginal_sensitivity$Family_BIC == marginal_sensitivity$Family_AIC
marginal_sensitivity$AICMarginalRMSEImprovement <-
  marginal_sensitivity$MeanEmpiricalCopulaRMSE_BIC -
  marginal_sensitivity$MeanEmpiricalCopulaRMSE_AIC
marginal_sensitivity$AICMarginalTailImprovement <-
  marginal_sensitivity$MeanTailMAE_BIC - marginal_sensitivity$MeanTailMAE_AIC
write_table(marginal_sensitivity, "38_DiagnosticMarginalSensitivity")

################################################################################
# 17.3 All Selection Rules
################################################################################

# Average each diagnostic separately so a missing value in one measure
# does not remove the other measures for that model.
route_summary <- aggregate(
  route_diagnostics[comparison_metrics],
  by = route_diagnostics[c("Framework", "Dimension", "Route")],
  FUN = safe_mean
)
write_table(route_summary, "39_DiagnosticRouteComparison")

cat("\nComparison by selection rule\n")
print(route_summary, row.names = FALSE)


################################################################################
# 18. FIGURES
################################################################################

################################################################################
# 18.1 Figure Settings
################################################################################

theme_thesis <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_blank(),
    legend.position = "bottom"
  )

save_figure <- function(plot, filename, width, height) {
  ggsave(
    filename = file.path(fig, filename),
    plot = plot,
    width = width,
    height = height,
    dpi = 300
  )
}

################################################################################
# 18.2 Bivariate Diagnostic Flags
################################################################################

primary_bivariate_flags <- subset(primary_flags, Dimension == 2L)
flag_plot_data <- combine_rows(
  lapply(
    flag_columns,
    function(nm) {
      data.frame(
        Pair = primary_bivariate_flags$Pair,
        PH = primary_bivariate_flags$PH,
        Diagnostic = nm,
        Flag = primary_bivariate_flags[[nm]]
      )
    }
  )
)
flag_plot_data$Flag <- factor(flag_plot_data$Flag, levels = c(FALSE, TRUE))

p1 <- ggplot(flag_plot_data, aes(x = PH, y = Pair, fill = Flag)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_wrap(~ Diagnostic, ncol = 2L) +
  scale_fill_manual(
    values = c("FALSE" = "#E8E8E8", "TRUE" = "#B2182B"),
    labels = c("Not flagged", "Nominal Holm rejection"),
    drop = FALSE
  ) +
  scale_x_continuous(breaks = seq(1, 24, by = 3)) +
  labs(x = "Delivery hour", y = NULL, fill = NULL) +
  theme_thesis

save_figure(p1, "01_PrimaryBivariateDiagnosticFlags.png", 13, 10)

################################################################################
# 18.3 Conditional PITs for the Bivariate Copulas
################################################################################

histogram_data <- list()
for (i in seq_len(nrow(primary_bivariate))) {
  row <- primary_bivariate[i, , drop = FALSE]
  V <- rosenblatt_paths[[row$ModelID]]$Forward
  histogram_data[[i]] <- data.frame(
    Pair = row$Pair,
    PH = row$PH,
    Type = row$Type,
    ConditionalPIT = V[, 2L]
  )
}
histogram_data <- combine_rows(histogram_data)

p2 <- ggplot(histogram_data, aes(x = ConditionalPIT, y = after_stat(density))) +
  geom_histogram(bins = 20, boundary = 0, fill = "#4477AA", color = "white") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  facet_wrap(~ Pair, ncol = 2L) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Conditional Rosenblatt PIT", y = "Density") +
  theme_thesis

save_figure(p2, "02_PrimaryConditionalPITHistograms.png", 11, 8)

################################################################################
# 18.4 Rosenblatt Components for the Six-Market Copulas
################################################################################

mv_histogram_data <- list()
counter <- 0L
for (id in primary_multivariate$ModelID) {
  V <- rosenblatt_paths[[id]]$Forward
  for (j in seq_len(ncol(V))) {
    counter <- counter + 1L
    mv_histogram_data[[counter]] <- data.frame(
      ModelID = id,
      Market = colnames(V)[j],
      Component = j,
      PIT = V[, j]
    )
  }
}

mv_histogram_data <- combine_rows(mv_histogram_data)
mv_histogram_data$Market <- factor(mv_histogram_data$Market, levels = zones)

p3 <- ggplot(mv_histogram_data, aes(x = PIT, y = after_stat(density))) +
  geom_histogram(bins = 20, boundary = 0, fill = "#4477AA", color = "white") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  facet_wrap(~ Market, ncol = 3L) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Rosenblatt PIT", y = "Density") +
  theme_thesis

save_figure(p3, "03_MultivariateRosenblattHistograms.png", 12, 7)

################################################################################
# 18.5 Static and GAS Copula Discrepancies
################################################################################

p4 <- ggplot(
  primary_dynamic_comparison,
  aes(
    x = MeanEmpiricalCopulaRMSE_Static,
    y = MeanEmpiricalCopulaRMSE_Final,
    color = Pair
  )
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 2.5, alpha = 0.85) +
  coord_equal() +
  labs(
    x = "Static copula discrepancy",
    y = "Selected GAS copula discrepancy",
    color = "Market pair"
  ) +
  theme_thesis

save_figure(p4, "04_StaticDynamicCopulaDiscrepancies.png", 8, 7)

################################################################################
# 18.6 Bivariate and Six-Market Copula Discrepancies
################################################################################

p5 <- ggplot(
  primary_bivariate_multivariate,
  aes(
    x = MeanEmpiricalCopulaRMSE_Multivariate,
    y = MeanEmpiricalCopulaRMSE_Bivariate,
    color = Pair
  )
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 2, alpha = 0.75) +
  coord_equal() +
  labs(
    x = "Extracted multivariate margin discrepancy",
    y = "Selected bivariate copula discrepancy",
    color = "Market pair"
  ) +
  theme_thesis

save_figure(p5, "05_BivariateMultivariateDiscrepancies.png", 9, 7)

################################################################################
# 18.7 Observed and Fitted Joint Tail Probabilities
################################################################################

tail_plot <- subset(matched_tail_summary, Threshold %in% c(0.05, 0.10))
tail_plot_long <- rbind(
  data.frame(
    Zone = tail_plot$Zone_A,
    Threshold = tail_plot$Threshold,
    Tail = tail_plot$Tail,
    Source = "Empirical",
    Probability = tail_plot$EmpiricalProbability_Bivariate
  ),
  data.frame(
    Zone = tail_plot$Zone_A,
    Threshold = tail_plot$Threshold,
    Tail = tail_plot$Tail,
    Source = "Bivariate",
    Probability = tail_plot$ModelProbability_Bivariate
  ),
  data.frame(
    Zone = tail_plot$Zone_A,
    Threshold = tail_plot$Threshold,
    Tail = tail_plot$Tail,
    Source = "Multivariate",
    Probability = tail_plot$ModelProbability_Multivariate
  )
)

p6 <- ggplot(tail_plot_long, aes(x = Tail, y = Probability, fill = Source)) +
  geom_col(position = position_dodge(), width = 0.8) +
  facet_grid(Threshold ~ Zone) +
  scale_fill_manual(
    values = c(Empirical = "#999999", Bivariate = "#4477AA", Multivariate = "#228833")
  ) +
  labs(x = "Joint tail event", y = "Average probability", fill = NULL) +
  theme_thesis

save_figure(p6, "06_MatchedFiniteTailCalibration.png", 14, 7)

################################################################################
# 18.8 Sensitivity to Marginal Selection
################################################################################

p7 <- ggplot(
  marginal_sensitivity,
  aes(
    x = MeanEmpiricalCopulaRMSE_BIC,
    y = MeanEmpiricalCopulaRMSE_AIC,
    color = factor(Dimension)
  )
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 2, alpha = 0.8) +
  coord_equal() +
  labs(
    x = "BIC marginal framework discrepancy",
    y = "AIC marginal framework discrepancy",
    color = "Dimension"
  ) +
  theme_thesis

save_figure(p7, "07_DiagnosticMarginalSensitivity.png", 8, 7)

################################################################################
# 18.9 Sensitivity to the Rosenblatt Ordering
################################################################################

ordering_plot <- subset(ordering_comparison, PrimarySelected)
p8 <- ggplot(
  ordering_plot,
  aes(
    x = RootMeanSquaredError_Forward,
    y = RootMeanSquaredError_Reverse,
    color = Type
  )
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 2, alpha = 0.8) +
  coord_equal() +
  labs(
    x = "Forward ordering discrepancy",
    y = "Reverse ordering discrepancy",
    color = "Model type"
  ) +
  theme_thesis

save_figure(p8, "08_RosenblattOrderingSensitivity.png", 8, 7)


################################################################################
# 19. FINAL CHECKS AND SAVED DIAGNOSTICS
################################################################################

################################################################################
# 19.1 Source Files and Individual Model Checkpoints
################################################################################

source_hashes_after <- setNames(md5(source_paths), names(source_paths))
stopifnot(
  identical(source_hashes, source_hashes_after),
  nrow(route_map) == 2400L,
  nrow(route_diagnostics) == 2400L,
  nrow(diagnostic_results) == nrow(diagnostic_grid),
  all(diagnostic_results$Valid),
  all(clipping_audit$Valid),
  all(pipeline_audit$Valid),
  all(unit_audit$Valid),
  all(tail_unit_audit$Valid),
  all(transformation_audit$Valid),
  all(transformation_audit$MatrixPreserved),
  nrow(primary_flags) == 144L,
  sum(primary_flags$Dimension == 2L) == 120L,
  sum(primary_flags$Dimension == 6L) == 24L,
  nrow(primary_bivariate_multivariate) == 120L,
  nrow(matched_tail_comparison) == 1440L,
  sum(diagnostic_results$InvalidTransformationValues) == 0L
)

candidate_files <- file.path(cache_dir, paste0(diagnostic_grid$ModelID, ".rds"))
stopifnot(all(file.exists(candidate_files)))
candidate_checksums <- data.frame(
  ModelID = diagnostic_grid$ModelID,
  Checkpoint = candidate_files,
  MD5 = md5(candidate_files)
)
write_table(candidate_checksums, "40_DiagnosticCandidateChecksums")

################################################################################
# 19.2 Dependence Diagnostics Checkpoint
################################################################################

# Keep the source checksums, selection rules, flags and diagnostic results
# together. Script 09 checks this file against the completion record.
checkpoint <- list(
  DiagnosticGrid = diagnostic_grid,
  RouteMap = route_map,
  DiagnosticResults = diagnostic_results,
  RosenblattPaths = rosenblatt_paths,
  SourceValidation = source_validation,
  PITValidation = pit_validation,
  ClippingAudit = clipping_audit,
  PipelineAudit = pipeline_audit,
  RosenblattUnitAudit = unit_audit,
  TailProbabilityUnitAudit = tail_unit_audit,
  TransformationAudit = transformation_audit,
  ComponentDiagnostics = component_results,
  ContemporaneousDiagnostics = contemporaneous_results,
  CrossLagDiagnostics = cross_lag_results,
  PrimaryComponentDiagnostics = primary_component,
  PrimaryContemporaneousDiagnostics = primary_contemporaneous,
  PrimaryCrossLagDiagnostics = primary_cross_lag,
  PrimaryComponentSummary = primary_component_summary,
  PrimaryContemporaneousSummary = primary_contemporaneous_summary,
  PrimaryCrossLagSummary = primary_cross_lag_summary,
  EmpiricalDiscrepancies = empirical_results,
  JointDiscrepancies = joint_results,
  TailCalibration = tail_results,
  ModelSummary = model_summary,
  RouteDiagnostics = route_diagnostics,
  PrimaryModelSummary = primary_model_summary,
  PrimaryFlags = primary_flags,
  PrimaryFlagSummary = primary_flag_summary,
  StaticDynamicComparison = static_dynamic_comparison,
  PrimaryGASComparison = primary_dynamic_comparison,
  PrimaryGASImprovementSummary = dynamic_improvement_summary,
  ExtractedMultivariateDiagnostics = extracted_diagnostics,
  BivariateMultivariateComparison = bivariate_multivariate_comparison,
  PrimaryBivariateMultivariateSummary = bivariate_multivariate_summary,
  PrimaryTailCalibration = primary_tail,
  PrimaryTailSummary = primary_tail_summary,
  SparseTailSummary = sparse_tail_summary,
  MatchedTailComparison = matched_tail_comparison,
  MatchedTailSummary = matched_tail_summary,
  OrderingSensitivity = ordering_comparison,
  MarginalSensitivity = marginal_sensitivity,
  RouteSummary = route_summary,
  CandidateChecksums = candidate_checksums,
  Settings = settings,
  Dates = expected_dates,
  Zones = zones,
  SourceMD5 = source_hashes,
  MarginalCheckpointMD5 = source_hashes[["Marginal"]],
  DirectCheckpointMD5 = source_hashes[["Direct"]],
  StaticCheckpointMD5 = source_hashes[["Static"]],
  DynamicCheckpointMD5 = source_hashes[["Dynamic"]],
  MultivariateCheckpointMD5 = source_hashes[["Multivariate"]],
  ManifestMD5 = manifest_hash,
  ArchivedPreviousDiagnosticRun = archived_run,
  DiagnosticsCompleted = TRUE,
  NumericalValidationCompleted = TRUE,
  MatrixPreservationValidated = TRUE,
  MultipleTestingAdjustmentCompleted = TRUE,
  NominalDiagnosticPValues = TRUE,
  PostEstimationBootstrapPerformed = FALSE,
  ModelsExcludedByDiagnostics = FALSE,
  AdditionalEstimations = 0L,
  OutOfSampleUsed = FALSE
)

save_safe(checkpoint, checkpoint_path)

checkpoint_check <- readRDS(checkpoint_path)
stopifnot(
  isTRUE(checkpoint_check$DiagnosticsCompleted),
  isTRUE(checkpoint_check$NumericalValidationCompleted),
  isTRUE(checkpoint_check$MatrixPreservationValidated),
  nrow(checkpoint_check$RouteDiagnostics) == 2400L,
  nrow(checkpoint_check$PrimaryFlags) == 144L,
  length(checkpoint_check$RosenblattPaths) == nrow(diagnostic_grid),
  validate_dates(checkpoint_check$Dates, expected_dates),
  identical(checkpoint_check$OutOfSampleUsed, FALSE)
)
checkpoint_hash <- md5(checkpoint_path)

################################################################################
# 19.3 Completion Record
################################################################################

primary_biv_flags <- subset(primary_flags, Dimension == 2L)
primary_mv_flags <- subset(primary_flags, Dimension == 6L)
primary_gas_flags <- subset(primary_flags, Dimension == 2L & Type == "GAS")
primary_static_flags <- subset(primary_flags, Dimension == 2L & Type == "Static")

runtime <- as.numeric(difftime(Sys.time(), script_started, units = "secs"))

summary08 <- data.frame(
  Script = "08_DependenceDiagnostics",
  Completed = TRUE,
  ModelRouteRecords = nrow(route_map),
  UniqueDiagnosticModels = nrow(diagnostic_grid),
  ValidDiagnosticModels = sum(diagnostic_results$Valid),
  UniqueStaticModels = sum(diagnostic_grid$Type == "Static"),
  UniqueGASModels = sum(diagnostic_grid$Type == "GAS"),
  UniqueMultivariateModels = sum(diagnostic_grid$Dimension == 6L),
  RecoveredModels = sum(recovery_status),
  PrimaryBivariateModels = nrow(primary_biv_flags),
  PrimaryStaticModels = nrow(primary_static_flags),
  PrimaryGASModels = nrow(primary_gas_flags),
  PrimaryMultivariateModels = nrow(primary_mv_flags),
  MatrixPreservationFailures = sum(!clipping_audit$Valid),
  PipelineUnitFailures = sum(!pipeline_audit$Valid),
  RosenblattUnitFailures = sum(!unit_audit$Valid),
  TailProbabilityUnitFailures = sum(!tail_unit_audit$Valid),
  TransformationFailures = sum(!transformation_audit$Valid),
  TotalTransformationClips = sum(transformation_audit$ClippedValues),
  ComponentDiagnosticRecords = nrow(component_results),
  ContemporaneousDiagnosticRecords = nrow(contemporaneous_results),
  CrossLagDiagnosticRecords = nrow(cross_lag_results),
  TailCalibrationRecords = nrow(tail_results),
  MaximumQuadratureDiscrepancy = max(diagnostic_results$MaximumQuadratureDiscrepancy),
  MaximumAdaptiveIntegrationError = max(diagnostic_results$MaximumIntegrationError),
  PrimaryBivariateUniformityFlags = sum(primary_biv_flags$UniformityFlag),
  PrimaryBivariateBerkowitzFlags = sum(primary_biv_flags$BerkowitzFlag),
  PrimaryBivariateSerialFlags = sum(primary_biv_flags$SerialFlag),
  PrimaryBivariateSquaredSerialFlags = sum(primary_biv_flags$SquaredSerialFlag),
  PrimaryBivariateContemporaneousFlags = sum(primary_biv_flags$ContemporaneousFlag),
  PrimaryBivariateCrossLagFlags = sum(primary_biv_flags$CrossLagFlag),
  PrimaryBivariateAnyFlags = sum(primary_biv_flags$AnyFlag),
  PrimaryStaticAnyFlags = sum(primary_static_flags$AnyFlag),
  PrimaryGASAnyFlags = sum(primary_gas_flags$AnyFlag),
  PrimaryMultivariateUniformityFlags = sum(primary_mv_flags$UniformityFlag),
  PrimaryMultivariateBerkowitzFlags = sum(primary_mv_flags$BerkowitzFlag),
  PrimaryMultivariateSerialFlags = sum(primary_mv_flags$SerialFlag),
  PrimaryMultivariateSquaredSerialFlags = sum(primary_mv_flags$SquaredSerialFlag),
  PrimaryMultivariateContemporaneousFlags = sum(primary_mv_flags$ContemporaneousFlag),
  PrimaryMultivariateCrossLagFlags = sum(primary_mv_flags$CrossLagFlag),
  PrimaryMultivariateAnyFlags = sum(primary_mv_flags$AnyFlag),
  PrimaryMissingExpectedPValues = sum(primary_flags$MissingExpectedPValues),
  MeanGASDiscrepancyImprovement =
    safe_mean(primary_dynamic_comparison$MeanEmpiricalCopulaRMSEImprovement),
  MeanGASTailMAEImprovement =
    safe_mean(primary_dynamic_comparison$MeanTailMAEImprovement),
  MeanBivariateDiscrepancyAdvantage =
    safe_mean(
      primary_bivariate_multivariate$MeanEmpiricalCopulaRMSEBivariateAdvantage
    ),
  MeanBivariateTailMAEAdvantage =
    safe_mean(primary_bivariate_multivariate$MeanTailMAEBivariateAdvantage),
  MatchedTailComparisonRows = nrow(matched_tail_comparison),
  SourceCheckpointsChanged = FALSE,
  AdditionalEstimations = 0L,
  ModelsExcluded = 0L,
  OutOfSampleUsed = FALSE,
  PreviousDiagnosticRunArchived = !is.na(archived_run),
  RuntimeSeconds = runtime,
  CheckpointMD5 = checkpoint_hash
)

write_table(summary08, "41_FinalDependenceDiagnosticSummary")
write.csv(summary08, completion, row.names = FALSE)

completion_check <- read.csv(completion)
stopifnot(
  isTRUE(completion_check$Completed),
  identical(as.character(completion_check$CheckpointMD5), md5(checkpoint_path))
)

################################################################################
# 19.4 Diagnostic Summary
################################################################################

cat("Model-route records:", summary08$ModelRouteRecords, "/ 2400\n")
cat("Unique diagnostic models:", summary08$UniqueDiagnosticModels, "\n")
cat("Valid diagnostic models:", summary08$ValidDiagnosticModels, "\n")
cat("Unique static models:", summary08$UniqueStaticModels, "\n")
cat("Unique GAS models:", summary08$UniqueGASModels, "\n")
cat("Unique multivariate models:", summary08$UniqueMultivariateModels, "\n")
cat("Recovered diagnostic checkpoints:", summary08$RecoveredModels, "\n")

cat("\nNumerical checks\n")
cat("Matrix preservation failures:", summary08$MatrixPreservationFailures, "\n")
cat("Pipeline unit failures:", summary08$PipelineUnitFailures, "\n")
cat("Rosenblatt unit failures:", summary08$RosenblattUnitFailures, "\n")
cat("Tail probability unit failures:", summary08$TailProbabilityUnitFailures, "\n")
cat("Transformation failures:", summary08$TransformationFailures, "\n")
cat("Total transformed PIT clips:", summary08$TotalTransformationClips, "\n")
cat(
  "Missing expected primary p-values:",
  summary08$PrimaryMissingExpectedPValues,
  "\n"
)
cat(
  "Maximum quadrature discrepancy before fallback:",
  summary08$MaximumQuadratureDiscrepancy,
  "\n"
)
cat(
  "Maximum adaptive integration error:",
  summary08$MaximumAdaptiveIntegrationError,
  "\n"
)

cat("\nPrimary bivariate diagnostics\n")
cat("Primary bivariate models:", summary08$PrimaryBivariateModels, "/ 120\n")
cat("Conditional uniformity flags:", summary08$PrimaryBivariateUniformityFlags, "\n")
cat("Berkowitz flags:", summary08$PrimaryBivariateBerkowitzFlags, "\n")
cat("Serial dependence flags:", summary08$PrimaryBivariateSerialFlags, "\n")
cat(
  "Squared serial dependence flags:",
  summary08$PrimaryBivariateSquaredSerialFlags,
  "\n"
)
cat(
  "Contemporaneous dependence flags:",
  summary08$PrimaryBivariateContemporaneousFlags,
  "\n"
)
cat("Cross-lag dependence flags:", summary08$PrimaryBivariateCrossLagFlags, "\n")
cat(
  "Primary bivariate models with any flag:",
  summary08$PrimaryBivariateAnyFlags,
  "/ 120\n"
)
cat(
  "Primary static models with any flag:",
  summary08$PrimaryStaticAnyFlags,
  "/",
  summary08$PrimaryStaticModels,
  "\n"
)
cat(
  "Primary GAS models with any flag:",
  summary08$PrimaryGASAnyFlags,
  "/",
  summary08$PrimaryGASModels,
  "\n"
)

cat("\nPrimary six-market diagnostics\n")
cat("Primary multivariate models:", summary08$PrimaryMultivariateModels, "/ 24\n")
cat(
  "Conditional uniformity flags:",
  summary08$PrimaryMultivariateUniformityFlags,
  "\n"
)
cat("Berkowitz flags:", summary08$PrimaryMultivariateBerkowitzFlags, "\n")
cat("Serial dependence flags:", summary08$PrimaryMultivariateSerialFlags, "\n")
cat(
  "Squared serial dependence flags:",
  summary08$PrimaryMultivariateSquaredSerialFlags,
  "\n"
)
cat(
  "Contemporaneous dependence flags:",
  summary08$PrimaryMultivariateContemporaneousFlags,
  "\n"
)
cat("Cross-lag dependence flags:", summary08$PrimaryMultivariateCrossLagFlags, "\n")
cat(
  "Primary multivariate models with any flag:",
  summary08$PrimaryMultivariateAnyFlags,
  "/ 24\n"
)

cat("\nComparisons for the same pairs and hours\n")
cat(
  "Mean GAS discrepancy improvement:",
  summary08$MeanGASDiscrepancyImprovement,
  "\n"
)
cat("Mean GAS tail MAE improvement:", summary08$MeanGASTailMAEImprovement, "\n")
cat(
  "Mean bivariate discrepancy advantage:",
  summary08$MeanBivariateDiscrepancyAdvantage,
  "\n"
)
cat(
  "Mean bivariate tail MAE advantage:",
  summary08$MeanBivariateTailMAEAdvantage,
  "\n"
)
cat(
  "Matched tail calibration records:",
  summary08$MatchedTailComparisonRows,
  "/ 1440\n"
)

cat(
  "Previous diagnostic run archived:",
  summary08$PreviousDiagnosticRunArchived,
  "\n"
)

cat("\nRuntime seconds:", round(runtime, 2), "\n")

cat("\nResult directory:", out, "\n")
cat("Final checkpoint:", checkpoint_path, "\n")
cat("Completion record:", completion, "\n")

print(summary08, digits = 6, row.names = FALSE)


################################################################################
# 20. SUPPLEMENTARY RESULTS
################################################################################

################################################################################
# 20.1 Saved Diagnostics and Completion Record
################################################################################

# For a separate review, run Section 1.1 first. This section reads the
# completed diagnostic checkpoint and writes tables 42-56.
review_started <- Sys.time()
tab <- "04_Results/08_DependenceDiagnostics/Tables"
checkpoint_path <- paste0(
  "06_Checkpoints/08_DependenceDiagnostics/",
  "DependenceDiagnosticsCheckpoint.rds"
)
completion_path <- paste0("07_Logs/", "08_DependenceDiagnostics_Completed.csv")

stopifnot(file.exists(checkpoint_path), file.exists(completion_path))
hash_before <- unname(tools::md5sum(checkpoint_path))
completion_record <- read.csv(completion_path)
stopifnot(
  isTRUE(completion_record$Completed),
  identical(as.character(completion_record$CheckpointMD5), hash_before)
)

review08 <- readRDS(checkpoint_path)
stopifnot(
  isTRUE(review08$DiagnosticsCompleted),
  isTRUE(review08$NumericalValidationCompleted),
  nrow(review08$DiagnosticGrid) == 1440L,
  all(review08$DiagnosticResults$Valid),
  nrow(review08$PrimaryFlags) == 144L,
  identical(review08$OutOfSampleUsed, FALSE)
)

write_review <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

################################################################################
# 20.2 Primary Models and Comparison Samples
################################################################################

flags <- review08$PrimaryFlags
component <- review08$PrimaryComponentDiagnostics
cross_section <- review08$PrimaryContemporaneousDiagnostics
cross_lag <- review08$PrimaryCrossLagDiagnostics
gas_comparison <- review08$PrimaryGASComparison

mv_comparison <- subset(review08$BivariateMultivariateComparison, Framework == "BIC")
matched_tail <- review08$MatchedTailComparison
marginal_sensitivity <- review08$MarginalSensitivity
ordering_sensitivity <- review08$OrderingSensitivity
transformation_audit <- review08$TransformationAudit

flag_columns <- c(
  "UniformityFlag",
  "BerkowitzFlag",
  "SerialFlag",
  "SquaredSerialFlag",
  "ContemporaneousFlag",
  "CrossLagFlag",
  "AnyFlag"
)

biv_flags <- subset(flags, Dimension == 2L)
mv_flags <- subset(flags, Dimension == 6L)
stopifnot(
  nrow(biv_flags) == 120L,
  nrow(mv_flags) == 24L,
  nrow(gas_comparison) == 39L,
  nrow(mv_comparison) == 120L,
  nrow(matched_tail) == 1440L
)

################################################################################
# 20.3 Diagnostic Flags by Market Pair
################################################################################

pair_flag_counts <- aggregate(
  biv_flags[flag_columns],
  by = list(Pair = biv_flags$Pair),
  FUN = sum
)

pair_counts <- aggregate(ModelID ~ Pair, data = biv_flags, FUN = length)
names(pair_counts)[2L] <- "Models"
pair_flag_counts <- merge(pair_flag_counts, pair_counts, by = "Pair")

pair_flag_counts$FlaggedShare <- pair_flag_counts$AnyFlag / pair_flag_counts$Models
pair_flag_counts <- pair_flag_counts[
  order(pair_flag_counts$FlaggedShare, decreasing = TRUE),
]

print(pair_flag_counts, digits = 5, row.names = FALSE)
write_review(pair_flag_counts, "42_SupplementaryFlagsByMarketPair")

################################################################################
# 20.4 Diagnostic Flags by Delivery Hour
################################################################################

hour_flag_counts <- aggregate(
  biv_flags[flag_columns],
  by = list(PH = biv_flags$PH),
  FUN = sum
)

hour_counts <- aggregate(ModelID ~ PH, data = biv_flags, FUN = length)
names(hour_counts)[2L] <- "Models"
hour_flag_counts <- merge(hour_flag_counts, hour_counts, by = "PH")
hour_flag_counts$FlaggedShare <- hour_flag_counts$AnyFlag / hour_flag_counts$Models

print(hour_flag_counts, row.names = FALSE)
cat("\nMost frequently flagged delivery hours:\n")
print(
  head(hour_flag_counts[order(hour_flag_counts$AnyFlag, decreasing = TRUE), ], 5L),
  row.names = FALSE
)
write_review(hour_flag_counts, "43_SupplementaryFlagsByHour")

################################################################################
# 20.5 Diagnostic Flags by Copula Family
################################################################################

# Read each flagged share alongside the number of models in its family.
family_flags <- aggregate(
  biv_flags[flag_columns],
  by = biv_flags[c("Family", "Type")],
  FUN = sum
)

family_counts <- aggregate(ModelID ~ Family + Type, data = biv_flags, FUN = length)
names(family_counts)[3L] <- "Models"
family_flags <- merge(family_flags, family_counts, by = c("Family", "Type"))
family_flags$FlaggedShare <- family_flags$AnyFlag / family_flags$Models

print(family_flags, digits = 5, row.names = FALSE)
write_review(family_flags, "44_SupplementaryFlagsByFamily")

################################################################################
# 20.6 GAS Comparisons by Metric and Market Pair
################################################################################

summarize_improvement <- function(x, tolerance = 1e-10) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(
      data.frame(
        Available = 0L,
        Mean = NA_real_,
        Median = NA_real_,
        Minimum = NA_real_,
        Maximum = NA_real_,
        Improved = NA_integer_,
        Deteriorated = NA_integer_,
        Tied = NA_integer_,
        ImprovedShare = NA_real_
      )
    )
  }
  data.frame(
    Available = length(x),
    Mean = mean(x),
    Median = median(x),
    Minimum = min(x),
    Maximum = max(x),
    Improved = sum(x > tolerance),
    Deteriorated = sum(x < -tolerance),
    Tied = sum(abs(x) <= tolerance),
    ImprovedShare = mean(x > tolerance)
  )
}

gas_metrics <- grep("Improvement$", names(gas_comparison), value = TRUE)
gas_review <- do.call(
  rbind,
  lapply(
    gas_metrics,
    function(nm) {
      cbind(Metric = nm, summarize_improvement(gas_comparison[[nm]]))
    }
  )
)
rownames(gas_review) <- NULL

print(gas_review, digits = 6, row.names = FALSE)
write_review(gas_review, "45_SupplementaryGASImprovementDistribution")

gas_pair_review <- aggregate(
  gas_comparison[
    c(
      "MeanEmpiricalCopulaRMSEImprovement",
      "MeanTailMAEImprovement",
      "MeanTailBrierImprovement",
      "MeanTailLogLossImprovement"
    )
  ],
  by = list(Pair = gas_comparison$Pair),
  FUN = mean
)

gas_pair_counts <- aggregate(
  ModelID_Final ~ Pair,
  data = gas_comparison,
  FUN = length
)
names(gas_pair_counts)[2L] <- "ComparedModels"
gas_pair_review <- merge(gas_pair_review, gas_pair_counts, by = "Pair")

cat("\nGAS improvements by market pair:\n")
print(gas_pair_review, digits = 6, row.names = FALSE)
write_review(gas_pair_review, "46_SupplementaryGASImprovementsByPair")

################################################################################
# 20.7 Bivariate Comparisons by Metric and Market Pair
################################################################################

mv_metrics <- grep("BivariateAdvantage$", names(mv_comparison), value = TRUE)
mv_review <- do.call(
  rbind,
  lapply(
    mv_metrics,
    function(nm) {
      cbind(Metric = nm, summarize_improvement(mv_comparison[[nm]]))
    }
  )
)
rownames(mv_review) <- NULL

print(mv_review, digits = 6, row.names = FALSE)
write_review(mv_review, "47_SupplementaryBivariateAdvantageDistribution")

mv_pair_review <- aggregate(
  mv_comparison[mv_metrics],
  by = list(Pair = mv_comparison$Pair),
  FUN = mean
)

cat("\nBivariate advantages by market pair:\n")
print(mv_pair_review, digits = 6, row.names = FALSE)
write_review(mv_pair_review, "48_SupplementaryBivariateAdvantageByPair")

################################################################################
# 20.8 Same-Tail and Opposite-Tail Events
################################################################################

matched_tail$TailGroup <- ifelse(
  matched_tail$Tail %in% c("LL", "UU"),
  "Same-tail",
  "Opposite-tail"
)
tail_group_review <- aggregate(
  cbind(
    EmpiricalProbability_Bivariate,
    ModelProbability_Bivariate,
    ModelProbability_Multivariate,
    AbsoluteProbabilityError_Bivariate,
    AbsoluteProbabilityError_Multivariate,
    BivariateMAEAdvantage,
    BivariateBrierAdvantage,
    BivariateLogLossAdvantage
  ) ~ Threshold + TailGroup,
  data = matched_tail,
  FUN = mean
)

print(tail_group_review, digits = 6, row.names = FALSE)
write_review(tail_group_review, "49_SupplementarySameOppositeTailCalibration")

tail_direction_review <- aggregate(
  cbind(
    EmpiricalProbability_Bivariate,
    ModelProbability_Bivariate,
    ModelProbability_Multivariate,
    BivariateMAEAdvantage,
    BivariateBrierAdvantage,
    BivariateLogLossAdvantage
  ) ~ Threshold + Tail,
  data = matched_tail,
  FUN = mean
)

cat("\nCalibration advantages by tail direction:\n")
print(tail_direction_review, digits = 6, row.names = FALSE)
write_review(tail_direction_review, "50_SupplementaryTailDirectionCalibration")

################################################################################
# 20.9 Conditional Components of the Six-Market Copulas
################################################################################

# The preceding markets in the chosen ordering determine the conditioning
# set for each component.
mv_component <- subset(
  component,
  Dimension == 6L & Ordering == "Forward" & !FirstComponent & is.finite(PValue)
)
mv_component$Tested <- 1L
mv_component$RawRejectCount <- as.integer(mv_component$RawReject)
mv_component$HolmRejectCount <- as.integer(mv_component$HolmReject)

mv_component_review <- aggregate(
  cbind(Tested, RawRejectCount, HolmRejectCount) ~ Market + Component + Test,
  data = mv_component,
  FUN = sum
)
mv_component_review$HolmRejectShare <-
  mv_component_review$HolmRejectCount / mv_component_review$Tested

print(mv_component_review, digits = 5, row.names = FALSE)
write_review(mv_component_review, "51_SupplementaryMultivariateComponents")

################################################################################
# 20.10 Bivariate Cross-Lag Rejections
################################################################################

# These correlations refer to transformed components. They do not identify
# causal effects between market prices.
biv_cross_lag <- subset(cross_lag, Dimension == 2L & Ordering == "Forward")
significant_cross_lag <- subset(biv_cross_lag, HolmReject %in% TRUE)
significant_cross_lag <- significant_cross_lag[
  order(abs(significant_cross_lag$Statistic), decreasing = TRUE),
]

cat("\nLargest flagged cross-lag relationships:\n")
print(
  head(
    significant_cross_lag[
      c(
        "Pair",
        "PH",
        "Family",
        "Type",
        "CurrentMarket",
        "LaggedMarket",
        "Lag",
        "Statistic",
        "HolmPValue"
      )
    ],
    20L
  ),
  digits = 6,
  row.names = FALSE
)
write_review(significant_cross_lag, "52_SupplementaryFlaggedCrossLagRelationships")

################################################################################
# 20.11 Sensitivity to Marginal Selection
################################################################################

marginal_review <- aggregate(
  cbind(
    SameTypeAndFamily,
    AICMarginalRMSEImprovement,
    AICMarginalTailImprovement
  ) ~ Dimension,
  data = marginal_sensitivity,
  FUN = mean
)
print(marginal_review, digits = 6, row.names = FALSE)
write_review(marginal_review, "53_SupplementaryMarginalSensitivity")

cat("\nBivariate AIC marginal improvements:\n")
print(
  summarize_improvement(
    subset(marginal_sensitivity, Dimension == 2L)$AICMarginalRMSEImprovement
  ),
  digits = 6,
  row.names = FALSE
)

################################################################################
# 20.12 Sensitivity to Market Ordering
################################################################################

primary_ordering <- subset(ordering_sensitivity, PrimarySelected)
ordering_review <- aggregate(
  cbind(
    RootMeanSquaredError_Forward,
    RootMeanSquaredError_Reverse,
    AbsoluteRMSEDifference
  ) ~ Dimension + Type,
  data = primary_ordering,
  FUN = mean
)

print(ordering_review, digits = 6, row.names = FALSE)
write_review(ordering_review, "54_SupplementaryOrderingSensitivity")

################################################################################
# 20.13 Clipped PIT Values
################################################################################

clipped_models <- subset(transformation_audit, ClippedValues > 0L)

print(
  clipped_models[
    c(
      "ModelID",
      "Framework",
      "Family",
      "Type",
      "Ordering",
      "Minimum",
      "Maximum",
      "ClippedValues",
      "PrimarySelected"
    )
  ],
  digits = 12,
  row.names = FALSE
)
write_review(clipped_models, "55_SupplementaryClippedTransformations")

################################################################################
# 20.14 Replication Checks and Summary
################################################################################

# The expected counts below refer to the original 2024-2025 results.
# The supplementary calculations must leave the checkpoint unchanged.
hash_after <- unname(tools::md5sum(checkpoint_path))
stopifnot(
  identical(hash_before, hash_after),
  sum(biv_flags$AnyFlag) == 38L,
  sum(mv_flags$AnyFlag) == 19L,
  sum(transformation_audit$ClippedValues) == 4L,
  nrow(gas_comparison) == 39L,
  nrow(mv_comparison) == 120L,
  all(review08$DiagnosticResults$Valid)
)

main_tail <- subset(matched_tail, Threshold %in% c(0.05, 0.10))
same_tail <- subset(main_tail, TailGroup == "Same-tail")
opposite_tail <- subset(main_tail, TailGroup == "Opposite-tail")

supplementary_summary08 <- data.frame(
  ValidDiagnosticModels = sum(review08$DiagnosticResults$Valid),
  PrimaryBivariateFlagged = sum(biv_flags$AnyFlag),
  PrimaryMultivariateFlagged = sum(mv_flags$AnyFlag),
  GASComparedModels = nrow(gas_comparison),
  GASImprovedRMSE = sum(gas_comparison$MeanEmpiricalCopulaRMSEImprovement > 1e-10),
  GASImprovedTailMAE = sum(gas_comparison$MeanTailMAEImprovement > 1e-10),
  GASImprovedTailBrier = sum(gas_comparison$MeanTailBrierImprovement > 1e-10),
  GASImprovedTailLogLoss = sum(gas_comparison$MeanTailLogLossImprovement > 1e-10),
  MedianGASRMSEImprovement =
    median(gas_comparison$MeanEmpiricalCopulaRMSEImprovement),
  MedianGASTailMAEImprovement = median(gas_comparison$MeanTailMAEImprovement),
  BivariateImprovedRMSE =
    sum(mv_comparison$MeanEmpiricalCopulaRMSEBivariateAdvantage > 1e-10),
  BivariateImprovedTailMAE =
    sum(mv_comparison$MeanTailMAEBivariateAdvantage > 1e-10),
  BivariateSameTailMAEAdvantage = mean(same_tail$BivariateMAEAdvantage),
  BivariateOppositeTailMAEAdvantage = mean(opposite_tail$BivariateMAEAdvantage),
  MeanBivariateOrderingDifference =
    mean(subset(primary_ordering, Dimension == 2L)$AbsoluteRMSEDifference),
  MeanMultivariateOrderingDifference =
    mean(subset(primary_ordering, Dimension == 6L)$AbsoluteRMSEDifference),
  ClippedTransformations = sum(transformation_audit$ClippedValues),
  PrimaryClippedTransformations =
    sum(transformation_audit$ClippedValues[transformation_audit$PrimarySelected]),
  AdditionalEstimations = 0L,
  DiagnosticCheckpointChanged = FALSE,
  RuntimeSeconds = as.numeric(difftime(Sys.time(), review_started, units = "secs"))
)

write_review(supplementary_summary08, "56_SupplementaryDependenceDiagnosticSummary")

print(supplementary_summary08, digits = 6, row.names = FALSE)

cat("\nScript 08 complete. The saved diagnostics are ready for Script 09.\n")
