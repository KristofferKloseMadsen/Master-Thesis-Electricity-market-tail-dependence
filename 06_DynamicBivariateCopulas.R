################################################################################
# 06 DYNAMIC BIVARIATE COPULAS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Estimate generalised autoregressive score (GAS) copulas and compare
# them with the static copulas from Script 05. Track daily changes in
# Kendall's tau and tail dependence for the selected GAS models.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026. Script 06 uses only the estimation
# sample. Script 10 starts forecasting from the saved one-step state.
#
# Empirical resolution:
# Pair DK1, DK2, BE, NL and FR with Germany-Luxembourg (DE) separately
# for each delivery hour. The 120 series each contain 731 daily pairs
# of probability integral transforms (PITs) from Script 03.
#
# Model specification:
# The first copula parameter varies with the state f. The Student-t
# degrees of freedom and the second BB1 parameter stay fixed over time.
# For each pair and hour, start at f[1] = mu and update after observing
# the two prices for delivery date t.
#
#   theta[t] = g(f[t])
#   s[t]     = d log c(u[t], v[t]; g(f[t]), par2) / d f[t]
#   f[t+1]   = mu + beta * (f[t] - mu) + alpha * s[t]
#
# Model selection:
# Fit ten GAS specifications under BIC- and AIC-selected margins.
# The baseline and wider bounds each give 2,400 fits. The primary BIC
# comparison uses the 20 static and ten baseline GAS specifications
# with BIC-selected margins for the same pair and hour.
#
# Reproducibility:
# Run in a fresh R session from the project root. Rcpp needs a C++
# compiler. The four workers each load a copy of the filter. The two
# recorded refits in Section 7 also require minqa.
# A completed run is protected. To review it in a fresh session, run
# Section 1.1 and then Section 13. This rewrites the review tables only.
#
# Inputs:
# 06_Checkpoints/03_MarginalDiagnostics/MarginalDiagnosticsCheckpoint.rds
# 06_Checkpoints/04_DirectSpreadModels/DirectSpreadCheckpoint.rds (checksum)
# 06_Checkpoints/05_StaticBivariateCopulas/StaticBivariateCopulaCheckpoint.rds
# 07_Logs/03_MarginalDiagnostics_Completed.csv
# 07_Logs/05_StaticBivariateCopulas_Completed.csv
#
# Outputs:
# 04_Results/06_DynamicBivariateCopulas/Tables/
# 04_Results/06_DynamicBivariateCopulas/Figures/
# 04_Results/06_DynamicBivariateCopulas/SessionInfo.txt
# 06_Checkpoints/06_DynamicBivariateCopulas/DynamicEstimationManifest.rds
# 06_Checkpoints/06_DynamicBivariateCopulas/Candidates/
# 06_Checkpoints/06_DynamicBivariateCopulas/NumericalRefinement/ (if needed)
# 06_Checkpoints/06_DynamicBivariateCopulas/DynamicBivariateCopulaCheckpoint.rds
# 07_Logs/06_DynamicBivariateCopulas_Completed.csv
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

################################################################################
# 1.2 Protection of Completed Estimates
################################################################################

# Stop if either record exists, even after an interrupted final write.
local({
  final_checkpoint <- file.path(
    project_root,
    "06_Checkpoints/06_DynamicBivariateCopulas/DynamicBivariateCopulaCheckpoint.rds"
  )
  final_record <- file.path(
    project_root, "07_Logs/06_DynamicBivariateCopulas_Completed.csv"
  )
  if (file.exists(final_checkpoint) || file.exists(final_record)) {
    stop("Script 06 already has a final checkpoint or completion record.")
  }
})

setwd(project_root)

started <- Sys.time()

################################################################################
# 1.3 Parallel Workers and Packages
################################################################################

workers <- 4L
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

for (p in c("Rcpp", "VineCopula", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Install package: ", p)
  }
}

################################################################################
# 1.4 Output Directories
################################################################################

out <- "04_Results/06_DynamicBivariateCopulas"
cpdir <- "06_Checkpoints/06_DynamicBivariateCopulas"
tab <- file.path(out, "Tables")
fig <- file.path(out, "Figures")
cache_dir <- file.path(cpdir, "Candidates")
completion <- "07_Logs/06_DynamicBivariateCopulas_Completed.csv"

for (d in c(tab, fig, cache_dir, dirname(completion))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(d))
}

################################################################################
# 1.5 Table and Checkpoint Functions
################################################################################

md5 <- function(p) {
  stopifnot(all(file.exists(p)))
  unname(tools::md5sum(p))
}

write_table <- function(x, n) {
  write.csv(x, file.path(tab, paste0(n, ".csv")), row.names = FALSE)
}

save_safe <- function(x, p) {
  tmp <- tempfile(tmpdir = dirname(p))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(x, tmp)
  bak <- paste0(p, ".previous")
  if (file.exists(bak)) {
    if (!file.exists(p)) {
      stopifnot(file.rename(bak, p))
    } else {
      unlink(bak)
    }
  }
  if (file.exists(p)) {
    stopifnot(file.rename(p, bak))
  }
  if (!file.rename(tmp, p)) {
    if (file.exists(bak)) {
      file.rename(bak, p)
    }
    stop("Cannot save ", p)
  }
  unlink(bak)
  invisible(p)
}

read_safe <- function(p) {
  if (!file.exists(p) && file.exists(paste0(p, ".previous"))) {
    file.rename(paste0(p, ".previous"), p)
  }
  if (!file.exists(p)) {
    return(NULL)
  }
  tryCatch(readRDS(p), error = function(e) NULL)
}


################################################################################
# 2. INPUT DATA AND PARAMETER BOUNDS
################################################################################

################################################################################
# 2.1 Checkpoints from Scripts 03 to 05
################################################################################

source05 <- paste0(
  "06_Checkpoints/05_StaticBivariateCopulas/",
  "StaticBivariateCopulaCheckpoint.rds"
)
source03 <- paste0(
  "06_Checkpoints/03_MarginalDiagnostics/",
  "MarginalDiagnosticsCheckpoint.rds"
)
source04 <- paste0(
  "06_Checkpoints/04_DirectSpreadModels/",
  "DirectSpreadCheckpoint.rds"
)

log05 <- read.csv("07_Logs/05_StaticBivariateCopulas_Completed.csv")
log03 <- read.csv("07_Logs/03_MarginalDiagnostics_Completed.csv")
source_hash <- md5(c(source03, source04, source05))

s <- readRDS(source05)
m <- readRDS(source03)

stopifnot(
  isTRUE(log05$Completed),
  isTRUE(log03$Completed),
  identical(as.character(log05$CheckpointMD5), source_hash[3]),
  identical(as.character(log03$CheckpointMD5), source_hash[1]),
  identical(s$MarginalCheckpointMD5, source_hash[1]),
  identical(s$DirectCheckpointMD5, source_hash[2]),
  isTRUE(s$EstimationCompleted),
  isTRUE(s$MatchedSupportCompleted),
  isTRUE(s$NumericalValidationCompleted),
  identical(s$OutOfSampleUsed, FALSE),
  isTRUE(m$PITDiagnosticsCompleted)
)

################################################################################
# 2.2 Daily PIT Pairs
################################################################################

# The first column is the local PIT and the second is the DE PIT.
# The marginal models stay fixed throughout the copula estimation.
Ulist <- list(BIC = m$BivariatePIT, AIC = m$AICCopulaInputs$Pair)

dates <- seq(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
N <- length(dates)
pair_ids <- s$PairIDs
stopifnot(
  N == 731L,
  length(pair_ids) == 120L,
  !anyDuplicated(pair_ids)
)

for (fw in names(Ulist)) {
  stopifnot(setequal(names(Ulist[[fw]]), pair_ids))
  for (id in pair_ids) {
    U <- Ulist[[fw]][[id]]
    stopifnot(
      is.matrix(U),
      identical(dim(U), c(731L, 2L)),
      identical(colnames(U), c(strsplit(id, "_", fixed = TRUE)[[1]][1], "DE")),
      identical(rownames(U), as.character(dates)),
      all(is.finite(U)),
      all(U > 0 & U < 1)
    )
  }
}

rm(m)
invisible(gc())

################################################################################
# 2.3 Static Fits on the GAS Parameter Bounds
################################################################################

# These 2,400 fits provide starting values and a likelihood benchmark.
# The joint selection in Section 9 uses the original static candidates.
matched <- s$MatchedStaticResults
stopifnot(
  nrow(matched) == 2400L,
  all(matched$MatchedValid),
  all(matched$GASLinkSatisfied),
  !anyDuplicated(matched$ModelID),
  all(matched$Observations == N),
  all(table(matched$Framework, matched$PairID) == 10L),
  setequal(matched$FamilyCode, c(1L, 2L, 3L, 13L, 4L, 14L, 6L, 16L, 7L, 17L))
)

################################################################################
# 2.4 Numerical Settings and Parameter Bounds
################################################################################

# A small central difference approximates the score on the state scale.
# Reject a path if the absolute state exceeds 50, including the final update.
settings <- list(
  ScoreStep = 5e-5,
  StateLimit = 50,
  MuBounds = c(-20, 20),
  BaseAlpha = 2,
  BaseBeta = 0.995,
  RelaxedAlpha = 4,
  RelaxedBeta = 0.999,
  LikTolerance = 1e-5,
  Penalty = 1e12,
  MaxIt = 300L,
  RefineIt = 1000L,
  DynamicStateTolerance = 1e-7,
  BoundaryTolerance = 1e-4
)

stopifnot(
  identical(s$Settings$GASMuBounds, settings$MuBounds),
  s$Settings$GASStateLimit == settings$StateLimit,
  s$Settings$GASAlphaBounds[2] == settings$BaseAlpha,
  s$Settings$GASBetaBounds[2] == settings$BaseBeta
)

support <- s$MatchedSupportTable
stopifnot(nrow(support) == 10L, !anyDuplicated(support$FamilyCode))
cat("\nSource checkpoints and 240 PIT matrices: PASSED\n")


################################################################################
# 3. SCORE-DRIVEN COPULA FILTER
################################################################################

################################################################################
# 3.1 Parameter Links, Log Densities and Daily Updates
################################################################################

# The C++ source is part of the saved estimation manifest.
# gas_link_cpp maps the state to a correlation or a family parameter.
# gas_filter_cpp calculates the log density and the score at today's
# state, stores the path if requested, then updates tomorrow's state.
#
# The Gaussian and Student-t scores use the chain rule. For the other
# families, a central difference in f already includes the link derivative.
# Identity scaling leaves this state score unchanged.

cpp_code <- '

#include <Rcpp.h>
#include <cmath>
#include <algorithm>

using namespace Rcpp;

// Stable numerical transformations

double gas_logadd(double a, double b) {

  double m = std::max(a, b);

  return m + std::log(
    std::exp(a - m) + std::exp(b - m)
  );

}

double gas_log1pexp(double x) {

  if (x > 0.0) {

    return x + std::log1p(std::exp(-x));

  }

  return std::log1p(std::exp(x));

}

double gas_logexpm1(double x) {

  if (x > 40.0) {

    return x + std::log1p(-std::exp(-x));

  }

  return std::log(std::expm1(x));

}

// Family-specific parameter links

double gas_link_cpp(
    double f,
    int family,
    double lower,
    double upper
) {

  if (family == 1 || family == 2) {

    return upper * std::tanh(f);

  }

  double p;

  if (f >= 0.0) {

    p = 1.0 / (1.0 + std::exp(-f));

  } else {

    double e = std::exp(f);

    p = e / (1.0 + e);

  }

  return lower + (upper - lower) * p;

}

// Parameter link derivatives

double gas_link_derivative_cpp(
    double f,
    int family,
    double lower,
    double upper
) {

  if (family == 1 || family == 2) {

    double t = std::tanh(f);

    return upper * (1.0 - t*t);

  }

  double e = std::exp(-std::abs(f));

  return (upper - lower) * e /
    ((1.0 + e) * (1.0 + e));

}

// Archimedean copula log-densities

double gas_archimedean_logdensity(
    double u,
    double v,
    int family,
    double theta,
    double delta
) {

  bool survival = (
    family == 13 ||
    family == 14 ||
    family == 16 ||
    family == 17
  );

  int base = survival ? family - 10 : family;

  double x = survival ?
    -std::log1p(-u) : -std::log(u);

  double y = survival ?
    -std::log1p(-v) : -std::log(v);

  // Clayton and survival Clayton

  if (base == 3) {

    double a = theta*x;

    double b = theta*y;

    double logS;

    if (std::max(a, b) < 40.0) {

      logS = std::log1p(
        std::expm1(a) + std::expm1(b)
      );

    } else {

      double m = std::max(a, b);

      logS = m + std::log(
        std::exp(a-m) +
        std::exp(b-m) -
        std::exp(-m)
      );

    }

    return std::log1p(theta) +
      (1.0 + theta)*(x+y) -
      (2.0 + 1.0/theta)*logS;

  }

  // Gumbel and survival Gumbel

  if (base == 4) {

    double logx = std::log(x);

    double logy = std::log(y);

    double logS = gas_logadd(
      theta*logx,
      theta*logy
    );

    double w = std::exp(logS/theta);

    return -w + x + y +
      (theta-1.0)*(logx+logy) +
      (2.0/theta-2.0)*logS +
      std::log1p((theta-1.0)/w);

  }

  // Joe and survival Joe

  if (base == 6) {

    double loga = survival ?
      std::log(u) : std::log1p(-u);

    double logb = survival ?
      std::log(v) : std::log1p(-v);

    double a = theta*loga;

    double b = theta*logb;

    double m = std::max(a, b);

    double logS = m + std::log(
      std::exp(a-m) +
      std::exp(b-m) -
      std::exp(a+b-m)
    );

    return (theta-1.0)*(loga+logb) +
      (1.0/theta-2.0)*logS +
      gas_logadd(
        std::log(theta-1.0),
        logS
      );

  }

  // BB1 and survival BB1

  if (base == 7) {

    double loga = gas_logexpm1(theta*x);

    double logb = gas_logexpm1(theta*y);

    double logS = gas_logadd(
      delta*loga,
      delta*logb
    );

    double r = 1.0/delta;

    double p = 1.0/theta;

    double logw = r*logS;

    double logBracket = gas_logadd(
      std::log1p(-r),
      std::log1p(p*r) + logw
    );

    double logPsiSecond =
      std::log(p) +
      std::log(r) +
      (r-2.0)*logS -
      (p+2.0)*gas_log1pexp(logw) +
      logBracket;

    double logPhiU =
      std::log(delta) +
      std::log(theta) +
      (theta+1.0)*x +
      (delta-1.0)*loga;

    double logPhiV =
      std::log(delta) +
      std::log(theta) +
      (theta+1.0)*y +
      (delta-1.0)*logb;

    return logPsiSecond + logPhiU + logPhiV;

  }

  return NA_REAL;

}

// Invalid filtering result

List gas_invalid_result(
    int observation,
    std::string reason
) {

  return List::create(

    _["Valid"] = false,

    _["LogLik"] = R_NegInf,

    _["InvalidObservation"] = observation,

    _["Reason"] = reason

  );

}

// Recursive GAS filter

// [[Rcpp::export]]
List gas_filter_cpp(
    NumericMatrix U,
    int family,
    double mu,
    double alpha,
    double beta,
    double par2,
    double lower,
    double upper,
    double initial_state,
    double score_step,
    double state_limit,
    bool return_path
) {

  int n = U.nrow();

  NumericVector state(return_path ? n : 0);

  NumericVector parameter(return_path ? n : 0);

  NumericVector score(return_path ? n : 0);

  NumericVector logdensity(return_path ? n : 0);

  double f = initial_state;

  double loglik = 0.0;

  double min_parameter = R_PosInf;

  double max_parameter = R_NegInf;

  double max_absolute_state = 0.0;

  int boundary_count = 0;

  double t_constant = 0.0;

  // Constant component of Student-t log-density

  if (family == 2) {

    t_constant =
      std::lgamma((par2+2.0)/2.0) +
      std::lgamma(par2/2.0) -
      2.0*std::lgamma((par2+1.0)/2.0);

  }

  // Recursive likelihood evaluation

  for (int t = 0; t < n; t++) {

    // Validate latent state

    if (
      !std::isfinite(f) ||
      std::abs(f) > state_limit
    ) {

      return gas_invalid_result(
        t+1,
        "Invalid latent state"
      );

    }

    double u = U(t, 0);

    double v = U(t, 1);

    double theta = gas_link_cpp(
      f, family, lower, upper
    );

    double ell;

    double s;

    // Gaussian copula

    if (family == 1) {

      double x = R::qnorm(
        u, 0.0, 1.0, 1, 0
      );

      double y = R::qnorm(
        v, 0.0, 1.0, 1, 0
      );

      double rho = theta;

      double D = 1.0-rho*rho;

      ell = -0.5*std::log(D) -
        0.5*(
          rho*rho*(x*x+y*y) -
          2.0*rho*x*y
        )/D;

      double rho_score = (
        rho*D +
        (1.0+rho*rho)*x*y -
        rho*(x*x+y*y)
      )/(D*D);

      s = rho_score*gas_link_derivative_cpp(
        f, family, lower, upper
      );

    // Student-t copula

    } else if (family == 2) {

      double nu = par2;

      double x = R::qt(u, nu, 1, 0);

      double y = R::qt(v, nu, 1, 0);

      double rho = theta;

      double D = 1.0-rho*rho;

      double numerator =
        x*x-2.0*rho*x*y+y*y;

      double Q = numerator/D;

      ell = t_constant -
        0.5*std::log(D) -
        ((nu+2.0)/2.0)*std::log1p(Q/nu) +
        ((nu+1.0)/2.0)*(
          std::log1p(x*x/nu) +
          std::log1p(y*y/nu)
        );

      double Q_derivative = (
        -2.0*x*y*D +
        2.0*rho*numerator
      )/(D*D);

      double rho_score =
        rho/D -
        ((nu+2.0)/2.0)*
        Q_derivative/(nu+Q);

      s = rho_score*gas_link_derivative_cpp(
        f, family, lower, upper
      );

    // Archimedean copulas

    } else {

      ell = gas_archimedean_logdensity(
        u, v, family, theta, par2
      );

      double theta_plus = gas_link_cpp(
        f+score_step,
        family,
        lower,
        upper
      );

      double theta_minus = gas_link_cpp(
        f-score_step,
        family,
        lower,
        upper
      );

      double ell_plus = gas_archimedean_logdensity(
        u, v, family, theta_plus, par2
      );

      double ell_minus = gas_archimedean_logdensity(
        u, v, family, theta_minus, par2
      );

      s = (ell_plus-ell_minus)/
        (2.0*score_step);

    }

    // Validate density and score

    if (
      !std::isfinite(ell) ||
      !std::isfinite(s)
    ) {

      return gas_invalid_result(
        t+1,
        "Nonfinite log density or score"
      );

    }

    // Accumulate log-likelihood

    loglik += ell;

    // Record parameter range

    min_parameter = std::min(
      min_parameter,
      theta
    );

    max_parameter = std::max(
      max_parameter,
      theta
    );

    max_absolute_state = std::max(
      max_absolute_state,
      std::abs(f)
    );

    // Parameter saturation diagnostic

    double relative_parameter =
      (theta-lower)/(upper-lower);

    if (
      relative_parameter <= 1e-8 ||
      relative_parameter >= 1.0-1e-8
    ) {

      boundary_count++;

    }

    // Retain full filtered paths when requested

    if (return_path) {

      state[t] = f;

      parameter[t] = theta;

      score[t] = s;

      logdensity[t] = ell;

    }

    // One-step-ahead state recursion

    f = mu+beta*(f-mu)+alpha*s;

  }

  // Validate terminal state and accumulated likelihood

  if (
    !std::isfinite(f) ||
    std::abs(f) > state_limit ||
    !std::isfinite(loglik)
  ) {

    return gas_invalid_result(
      n+1,
      "Invalid terminal state or likelihood"
    );

  }

  // Return filtering results

  return List::create(

    _["Valid"] = true,

    _["LogLik"] = loglik,

    _["State"] = state,

    _["Parameter"] = parameter,

    _["Score"] = score,

    _["LogDensity"] = logdensity,

    _["NextState"] = f,

    _["MinimumParameter"] = min_parameter,

    _["MaximumParameter"] = max_parameter,

    _["MaximumAbsoluteState"] = max_absolute_state,

    _["BoundaryCount"] = boundary_count,

    _["InvalidObservation"] = NA_INTEGER,

    _["Reason"] = ""

  );

}

'

################################################################################
# 3.2 Compilation and R Interface
################################################################################

cat("\nCompiling C++ GAS likelihood functions...\n")
Rcpp::sourceCpp(code = cpp_code, rebuild = FALSE, showOutput = FALSE)
cat("C++ GAS filter compiled successfully.\n")

get_support <- function(code) {
  z <- support[support$FamilyCode == code, , drop = FALSE]
  stopifnot(nrow(z) == 1L)
  z
}

# p contains mu, alpha, beta and, where needed, the fixed shape parameter.
# The default initial state is mu. NextState is the prediction for day N + 1.
filter_gas <- function(
    U,
    code,
    p,
    path = FALSE,
    initial = p[1],
    step = settings$ScoreStep
) {
  z <- get_support(code)
  gas_filter_cpp(
    U,
    as.integer(code),
    p[1],
    p[2],
    p[3],
    if (length(p) == 4L) p[4] else 0,
    z$NominalLower,
    z$NominalUpper,
    initial,
    step,
    settings$StateLimit,
    path
  )
}


################################################################################
# 4. FILTER VALIDATION
################################################################################

################################################################################
# 4.1 Reference Calculations in R
################################################################################

link_R <- function(f, z) {
  if (z$FamilyCode %in% c(1L, 2L)) {
    z$NominalUpper * tanh(f)
  } else {
    z$NominalLower + (z$NominalUpper - z$NominalLower) * plogis(f)
  }
}

reference_logdensity <- function(U, code, theta, eta) {
  if (code == 2L) {
    x <- qt(U[, 1], eta)
    y <- qt(U[, 2], eta)
    D <- 1 - theta^2
    Q <- (x * x - 2 * theta * x * y + y * y) / D
    return(
      lgamma((eta + 2) / 2) -
        lgamma(eta / 2) -
        log(eta * pi) -
        0.5 * log(D) -
        (eta + 2) / 2 * log1p(Q / eta) -
        dt(x, eta, log = TRUE) - dt(y, eta, log = TRUE)
    )
  }
  log(
    VineCopula::BiCopPDF(
      U[, 1],
      U[, 2],
      family = code,
      par = theta,
      par2 = eta,
      check.pars = FALSE
    )
  )
}

################################################################################
# 4.2 Density, Score and Recursion Checks
################################################################################

# Test each family at three initial states on the same six PIT pairs.
test_U <- cbind(
  c(0.02, 0.15, 0.35, 0.65, 0.85, 0.98),
  c(0.04, 0.25, 0.70, 0.45, 0.80, 0.96)
)

unit_audit <- do.call(
  rbind,
  lapply(
    support$FamilyCode,
    function(code) {
      z <- get_support(code)
      eta <- if (z$K == 2L) {
        mean(c(z$SecondParameterLower, z$SecondParameterUpper))
      } else {
        0
      }
      do.call(
        rbind,
        lapply(
          c(-2, 0, 2),
          function(f) {
            p <- c(f, 0.03, 0.7, if (z$K == 2L) eta)
            a <- filter_gas(test_U, code, p, TRUE)
            stopifnot(isTRUE(a$Valid))
            states <- scores <- ll <- numeric(nrow(test_U))
            state <- f
            for (i in seq_len(nrow(test_U))) {
              u <- test_U[i, , drop = FALSE]
              h <- settings$ScoreStep
              ld <- function(x) {
                reference_logdensity(u, code, link_R(x, z), eta)
              }
              states[i] <- state
              ll[i] <- ld(state)
              scores[i] <- (ld(state + h) - ld(state - h)) / (2 * h)
              state <- f + 0.7 * (state - f) +
                0.03 * scores[i]
            }
            data.frame(
              FamilyCode = code,
              Mu = f,
              LogDensityError = max(abs(ll - a$LogDensity)),
              ScoreError = max(abs(scores - a$Score)),
              StateError = max(abs(states - a$State)),
              NextStateError = abs(state - a$NextState)
            )
          }
        )
      )
    }
  )
)

write_table(unit_audit, "01_FilterUnitAudit")
stopifnot(
  all(unit_audit$LogDensityError < 1e-5),
  all(unit_audit$ScoreError < 1e-4),
  all(unit_audit$StateError < 1e-5),
  all(unit_audit$NextStateError < 1e-5)
)
cat("\nCompiled density and score validation: PASSED\n")

################################################################################
# 4.3 Reproduction of the Static Likelihood
################################################################################

# With alpha = 0 and f[1] = mu the state stays at mu for any beta.
# Setting beta = 0 gives one representation of this constant path.
static_start <- function(row) {
  c(Mu = row$GASMuStart, Alpha = 0, Beta = 0, if (row$K == 2L) c(Par2 = row$Par2))
}

static_audit <- do.call(
  rbind,
  lapply(
    seq_len(nrow(matched)),
    function(i) {
      r <- matched[i, ]
      U <- Ulist[[r$Framework]][[r$PairID]]
      a <- filter_gas(U, r$FamilyCode, static_start(r), TRUE)
      stopifnot(isTRUE(a$Valid))
      data.frame(
        ModelID = r$ModelID,
        StaticLL = r$GASConstantLogLik,
        CompiledLL = a$LogLik,
        Difference = a$LogLik - r$GASConstantLogLik,
        NominalMatchedDifference = a$LogLik - r$LogLik,
        StateVariation = diff(range(a$State))
      )
    }
  )
)

write_table(static_audit, "02_StaticNestingAudit")
stopifnot(
  all(abs(static_audit$Difference) <= settings$LikTolerance),
  all(abs(static_audit$NominalMatchedDifference) <= 2 * settings$LikTolerance),
  all(static_audit$StateVariation < 1e-12)
)
cat("\nCompiled density, score, recursion and", "all static nesting checks: PASSED\n")


################################################################################
# 5. MAXIMUM LIKELIHOOD ESTIMATION
################################################################################

################################################################################
# 5.1 Starting Values, Optimisation and Admissibility
################################################################################

# For each trial vector, filter all 731 dates in order. Keep the coefficients
# fixed while updating the state after each observation.
fit_one <- function(row, U, regime, baseline = NULL) {
  z <- get_support(row$FamilyCode)
  code <- row$FamilyCode
  lower <- c(-20, 0, 0, if (row$K == 2L) z$SecondParameterLower)
  upper <- c(
    20,
    if (regime == "Baseline") {
      settings$BaseAlpha
    } else {
      settings$RelaxedAlpha
    },
    if (regime == "Baseline") {
      settings$BaseBeta
    } else {
      settings$RelaxedBeta
    },
    if (row$K == 2L) z$SecondParameterUpper
  )

  p0 <- static_start(row)
  names(p0) <- NULL
  ref <- filter_gas(U, code, p0)
  stopifnot(isTRUE(ref$Valid))
  required <- ref$LogLik

  # Vary the score loading and persistence around the static starting point.
  starts <- rbind(
    p0,
    c(p0[1], 0.01, 0.50, p0[-(1:3)]),
    c(p0[1], 0.03, 0.90, p0[-(1:3)]),
    c(p0[1], 0.08, 0.97, p0[-(1:3)]),
    c(p0[1], 0.15, 0.75, p0[-(1:3)]),
    c(max(-5, min(5, p0[1])), 0.02, 0.95, p0[-(1:3)])
  )

  if (row$K == 2L) {
    q <- p0
    q[2:3] <- c(0.03, 0.85)
    q[4] <- mean(c(lower[4], upper[4]))
    starts <- rbind(starts, q)
  }

  # Start the relaxed fit at the baseline solution as well.
  if (!is.null(baseline)) {
    stopifnot(isTRUE(baseline$Summary$Valid))
    b <- filter_gas(U, code, baseline$Parameters)
    stopifnot(
      isTRUE(b$Valid),
      abs(b$LogLik - baseline$Summary$LogLik) < settings$LikTolerance
    )
    required <- max(required, b$LogLik)
    starts <- rbind(baseline$Parameters, starts)
  }

  # The solver minimises the negative sum of the daily copula log densities.
  objective <- function(p) {
    a <- filter_gas(U, code, p)
    if (isTRUE(a$Valid)) {
      -a$LogLik
    } else {
      settings$Penalty
    }
  }

  attempts <- list()
  best <- NULL
  best_feasible <- required

  attempt <- function(p, method, maxit) {
    p <- pmax(lower, pmin(upper, as.numeric(p)))

    startll <- -objective(p)
    if (startll > -settings$Penalty) {
      best_feasible <<- max(best_feasible, startll)
    }
    warnings <- character()

    r <- tryCatch(
      withCallingHandlers({
        if (method == "L-BFGS-B") {
          optim(
            p,
            objective,
            method = method,
            lower = lower,
            upper = upper,
            control = list(
              maxit = maxit,
              factr = 1e6,
              pgtol = 1e-6,
              ndeps = rep(1e-5, length(p))
            )
          )
        } else {
          a <- nlminb(
            p,
            objective,
            lower = lower,
            upper = upper,
            control = list(
              iter.max = maxit,
              eval.max = 4L * maxit,
              rel.tol = 1e-10
            )
          )
          list(
            par = a$par,
            value = a$objective,
            convergence = a$convergence,
            message = a$message
          )
        }
      },
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        warnings <<- c(warnings, conditionMessage(e))
        NULL
      }
    )

    ll <- -Inf
    valid <- FALSE
    conv <- 999L
    q <- p

    # Recalculate the likelihood at the returned coefficients.
    if (!is.null(r)) {
      q <- as.numeric(r$par)
      conv <- r$convergence
      a <- filter_gas(U, code, q)
      if (isTRUE(a$Valid)) {
        ll <- a$LogLik

        if (all(q >= lower - 1e-10 & q <= upper + 1e-10)) {
          best_feasible <<- max(best_feasible, ll)
        }

        valid <- conv == 0L && all(q >= lower - 1e-10 & q <= upper + 1e-10) &&
          is.finite(r$value) &&
          abs(ll + r$value) < settings$LikTolerance
      }
    }

    # Keep the best converged solution and record all other attempts.
    if (valid && (is.null(best) || ll > best$LL)) {
      best <<- list(
        P = q,
        LL = ll,
        Method = method
      )
    }

    attempts[[length(attempts) + 1L]] <<-
      list(
        Method = method,
        Start = p,
        StartLL = startll,
        Parameters = q,
        LogLik = ll,
        Convergence = conv,
        Valid = valid,
        Warnings = paste(unique(warnings), collapse = " | ")
      )
  }

  unique_starts <- unique(starts)
  for (j in seq_len(nrow(unique_starts))) {
    attempt(unique_starts[j, ], "L-BFGS-B", settings$MaxIt)
  }

  # Try nlminb if convergence failed, a feasible point scored better,
  # or the solution is close to a bound.
  need <- is.null(best) ||
    best$LL < best_feasible - settings$LikTolerance ||
    any(
      pmin(
        (best$P - lower) / (upper - lower),
        (upper - best$P) / (upper - lower)
      ) < settings$BoundaryTolerance
    )

  if (need) {
    more <- starts
    if (!is.null(best)) {
      more <- rbind(best$P, more)
    }

    for (a in attempts) {
      if (is.finite(a$LogLik)) {
        more <- rbind(more, a$Parameters)
      }
    }
    more <- unique(more)

    for (j in seq_len(nrow(more))) {
      attempt(more[j, ], "nlminb", settings$RefineIt)
    }
  }

  # Check against the best feasible value, including non-converged attempts.
  valid <- !is.null(best) &&
    best$LL >= best_feasible - settings$LikTolerance &&
    best$LL >= required - settings$LikTolerance

  p <- if (is.null(best)) {
    p0
  } else {
    best$P
  }

  a <- filter_gas(U, code, p, TRUE)

  valid <- valid && isTRUE(a$Valid)
  ll <- if (isTRUE(a$Valid)) {
    a$LogLik
  } else {
    NA_real_
  }

  # The dynamic model adds alpha and beta to the static parameter count.
  k <- row$K + 2L

  bound <- pmin(
    (p - lower) / (upper - lower),
    (upper - p) / (upper - lower)
  ) <= settings$BoundaryTolerance

  sm <- data.frame(
    Framework = row$Framework,
    PairID = row$PairID,
    Pair = row$Pair,
    PH = row$PH,
    FamilyCode = code,
    Family = row$Family,
    BaseFamily = row$BaseFamily,
    CandidateGroup = row$CandidateGroup,
    StaticModelID = row$ModelID,
    ModelID = paste(row$ModelID, regime, sep = "_"),
    Regime = regime,
    N = nrow(U),
    K = k,
    Mu = p[1],
    Alpha = p[2],
    Beta = p[3],
    Par2 = if (length(p) == 4L) {
      p[4]
    } else {
      0
    },
    LogLik = ll,
    AIC = -2 * ll + 2 * k,
    BIC = -2 * ll + log(nrow(U)) * k,
    MatchedStaticLL = row$LogLik,
    CompiledStaticLL = ref$LogLik,
    StaticGain = ll - row$LogLik,
    RequiredLL = required,
    BestFeasibleLL = best_feasible,
    BaselineLL = if (is.null(baseline)) {
      NA_real_
    } else {
      baseline$Summary$LogLik
    },
    Valid = valid,
    Refined = need,
    Attempts = length(attempts),
    SuccessfulAttempts = sum(vapply(attempts, function(x) x$Valid, logical(1))),
    Method = if (is.null(best)) {
      "None"
    } else {
      best$Method
    },
    MuBoundary = bound[1],
    AlphaBoundary = bound[2],
    BetaBoundary = bound[3],
    Par2Boundary = if (length(p) == 4L) {
      bound[4]
    } else {
      FALSE
    },
    AnyBoundary = any(bound),
    AlphaZero = p[2] <= 1e-8,
    EffectiveDynamics = isTRUE(a$Valid) &&
      diff(range(a$Parameter)) > settings$DynamicStateTolerance,
    MaxAbsState = if (isTRUE(a$Valid)) {
      a$MaximumAbsoluteState
    } else {
      NA_real_
    },
    SaturationCount = if (isTRUE(a$Valid)) {
      a$BoundaryCount
    } else {
      NA_integer_
    },
    NextState = if (isTRUE(a$Valid)) {
      a$NextState
    } else {
      NA_real_
    },
    StateSD = if (isTRUE(a$Valid)) {
      sd(a$State)
    } else {
      NA_real_
    },
    ParameterSD = if (isTRUE(a$Valid)) {
      sd(a$Parameter)
    } else {
      NA_real_
    }
  )

  list(
    Summary = sm,
    Parameters = p,
    Filter = a,
    Attempts = attempts,
    Lower = lower,
    Upper = upper
  )
}


################################################################################
# 6. PARALLEL ESTIMATION AND CHECKPOINTS
################################################################################

################################################################################
# 6.1 Estimation Manifest
################################################################################

# Reuse saved fits only when the inputs, settings, versions and estimator agree.
manifest <- list(
  SourceMD5 = source_hash,
  Settings = settings,
  Matched = matched,
  R = R.version.string,
  Rcpp = as.character(packageVersion("Rcpp")),
  VineCopula = as.character(packageVersion("VineCopula")),
  CPP = cpp_code,
  Functions = lapply(
    list(
      filter_gas,
      get_support,
      static_start,
      fit_one
    ),
    function(f) deparse(f)
  )
)

manifest_path <- file.path(cpdir, "DynamicEstimationManifest.rds")
old <- read_safe(manifest_path)

if (!is.null(old)) {
  stopifnot(identical(old, manifest))
} else {
  stopifnot(length(list.files(cache_dir, pattern = "\\.rds$")) == 0L)
  save_safe(manifest, manifest_path)
}

manifest_hash <- md5(manifest_path)
cache_dir <- normalizePath(cache_dir, winslash = "/", mustWork = TRUE)

################################################################################
# 6.2 Estimation or Recovery of One Candidate
################################################################################

run_task <- function(task) {
  row <- task$Row
  regime <- task$Regime
  U <- task$U
  baseline <- task$Baseline

  key <- paste(row$ModelID, regime, sep = "_")

  path <- file.path(cache_dir, paste0(key, ".rds"))

  sig <- list(
    Manifest = manifest_hash,
    ModelID = key,
    Baseline = if (is.null(baseline)) {
      NULL
    } else {
      baseline$Parameters
    }
  )

  old <- read_safe(path)

  # Check the stored signature and replay the filter before reusing a fit.
  if (
    !is.null(old) &&
    identical(old$Signature, sig) &&
    isTRUE(old$Result$Summary$Valid)
  ) {
    a <- filter_gas(U, row$FamilyCode, old$Result$Parameters)
    if (
      isTRUE(a$Valid) &&
      abs(a$LogLik - old$Result$Summary$LogLik) < settings$LikTolerance
    ) {
      return(list(Result = old$Result, Recovered = TRUE))
    }
  }

  result <- fit_one(row, U, regime, baseline)

  save_safe(list(Signature = sig, Result = result), path)
  list(Result = result, Recovered = FALSE)
}

################################################################################
# 6.3 Baseline and Relaxed Estimation Grids
################################################################################

run_grid <- function() {
  cl <- parallel::makePSOCKcluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  parallel::clusterExport(
    cl,
    c(
      "cpp_code",
      "support",
      "settings",
      "get_support",
      "filter_gas",
      "static_start",
      "fit_one",
      "read_safe",
      "save_safe",
      "cache_dir",
      "manifest_hash",
      "run_task"
    ),
    envir = .GlobalEnv
  )

  # Each worker needs its own compiled function.
  parallel::clusterEvalQ(
    cl,
    {
      Sys.setenv(
        OMP_NUM_THREADS = "1",
        OPENBLAS_NUM_THREADS = "1",
        MKL_NUM_THREADS = "1"
      )
      Rcpp::sourceCpp(code = cpp_code, rebuild = FALSE, showOutput = FALSE)
      NULL
    }
  )

  fits <- list()
  total <- 2L * nrow(matched)
  counter <- 0L

  # The relaxed fits use the baseline solutions as additional starting values.
  for (regime in c("Baseline", "Relaxed")) {
    cat("\n", regime, " estimation\n", sep = "")
    for (first in seq(1L, nrow(matched), by = workers)) {
      ids <- first:min(first + workers - 1L, nrow(matched))

      tasks <- lapply(
        ids,
        function(i) {
          r <- matched[i, ]
          b <- if (regime == "Relaxed") {
            fits[[paste(r$ModelID, "Baseline", sep = "_")]]
          } else {
            NULL
          }
          list(
            Row = r,
            U = Ulist[[r$Framework]][[r$PairID]],
            Regime = regime,
            Baseline = b
          )
        }
      )

      ans <- parallel::parLapplyLB(cl, tasks, run_task)

      for (j in seq_along(ans)) {
        a <- ans[[j]]
        sm <- a$Result$Summary
        counter <- counter + 1L
        fits[[sm$ModelID]] <- a$Result

        cat(
          sprintf(
            paste0(
              "%d/%d | %s | %s | ",
              "LL %.6f | gain %.6f | ",
              "alpha %.5f | beta %.5f | ",
              "%s | %.1f min\n"
            ),
            counter,
            total,
            sm$ModelID,
            if (a$Recovered) {
              "Recovered"
            } else if (sm$Valid) {
              "Valid"
            } else {
              "REVIEW"
            },
            sm$LogLik,
            sm$StaticGain,
            sm$Alpha,
            sm$Beta,
            sm$Method,
            as.numeric(difftime(Sys.time(), started, units = "mins"))
          )
        )
        flush.console()
      }
    }

    z <- do.call(rbind, lapply(fits, function(f) f$Summary))
    write_table(z, paste0("03_CandidatesThrough", regime))

    # A failed baseline fit cannot initialise the relaxed model.
    if (any(!z$Valid)) {
      write_table(z[!z$Valid, , drop = FALSE], "04_UnresolvedDynamicCandidates")
      if (regime == "Baseline") {
        stop(
          "Unresolved baseline candidates; inspect individual checkpoints before proceeding."
        )
      }
      cat(
        "\nRelaxed candidates require targeted review: ",
        sum(!z$Valid), "\n", sep = ""
      )
    }
  }
  fits
}

################################################################################
# 6.4 Estimation of the 4,800 Candidates
################################################################################

cat("Market pairs: 5\n")
cat("Delivery hours: 24\n")
cat("Marginal frameworks: BIC and AIC\n")
cat("Dynamic copula families: 10\n")
cat("Baseline candidates: 2400\n")
cat("Relaxed candidates: 2400\n")
cat("Total dynamic configurations: 4800\n")
cat("Parallel workers: ", workers, "\n", sep = "")

dynamic_fits <- run_grid()


################################################################################
# 7. NUMERICAL REVIEW AND TARGETED REFITS
################################################################################

################################################################################
# 7.1 Identification of Unresolved Fits
################################################################################

initial_results <- do.call(rbind, lapply(dynamic_fits, function(f) f$Summary))
stopifnot(nrow(initial_results) == 4800L, !anyDuplicated(initial_results$ModelID))
unresolved_ids <- as.character(initial_results$ModelID[!initial_results$Valid])

# The original run required further optimisation for two relaxed FR-DE fits.
# Stop if any other non-empty set of unresolved fits remains.
historical_refinement_ids <- c(
  "BIC_FR_DE_PH02_F13_Relaxed",
  "BIC_FR_DE_PH07_F06_Relaxed"
)

if (length(unresolved_ids) > 0L) {
  stopifnot(setequal(unresolved_ids, historical_refinement_ids))
  rm(initial_results)

  # Release the first grid before reading the revised fits from disk.
  rm(dynamic_fits)
  invisible(gc())

  ##############################################################################
  # 7.2 Likelihoods and Previous Optimisation Attempts
  ##############################################################################

  unresolved_path <- file.path(tab, "04_UnresolvedDynamicCandidates.csv")
  stopifnot(file.exists(unresolved_path))
  unresolved <- read.csv(unresolved_path)
  stopifnot(setequal(unresolved$ModelID, unresolved_ids))

  cat("\nUNRESOLVED GAS CANDIDATES\n")
  cat("Number of unresolved models:", nrow(unresolved), "\n")
  print(unresolved[c("ModelID", "Family", "Framework", "Regime", "Valid")])

  unresolved$StaticLikelihoodDifference <-
    unresolved$LogLik - unresolved$MatchedStaticLL
  unresolved$BaselineLikelihoodDifference <- unresolved$LogLik - unresolved$BaselineLL
  unresolved$RequiredLikelihoodDifference <- unresolved$LogLik - unresolved$RequiredLL
  unresolved$FeasibleLikelihoodDifference <-
    unresolved$LogLik - unresolved$BestFeasibleLL
  cat("\nLIKELIHOOD AUDIT\n")
  print(
    unresolved[
      c(
        "ModelID",
        "LogLik",
        "MatchedStaticLL",
        "BaselineLL",
        "RequiredLL",
        "BestFeasibleLL"
      )
    ],
    digits = 12,
    row.names = FALSE
  )
  cat("\nLIKELIHOOD DIFFERENCES\n")
  print(
    unresolved[
      c(
        "ModelID",
        "StaticLikelihoodDifference",
        "BaselineLikelihoodDifference",
        "RequiredLikelihoodDifference",
        "FeasibleLikelihoodDifference"
      )
    ],
    digits = 12,
    row.names = FALSE
  )

  cat("\nPARAMETER AUDIT\n")
  print(
    unresolved[
      c(
        "ModelID",
        "Mu",
        "Alpha",
        "Beta",
        "Par2",
        "MaxAbsState",
        "SaturationCount",
        "MuBoundary",
        "AlphaBoundary",
        "BetaBoundary",
        "Par2Boundary"
      )
    ],
    digits = 12,
    row.names = FALSE
  )

  unresolved_attempts <- vector("list", nrow(unresolved))
  names(unresolved_attempts) <- unresolved$ModelID
  for (i in seq_len(nrow(unresolved))) {
    id <- unresolved$ModelID[i]
    path <- file.path(cache_dir, paste0(id, ".rds"))
    if (!file.exists(path)) {
      stop("Missing candidate checkpoint: ", path)
    }
    candidate_checkpoint <- readRDS(path)
    fit <- candidate_checkpoint$Result
    stopifnot(length(fit$Attempts) > 0L)
    attempts <- do.call(
      rbind,
      lapply(
        seq_along(fit$Attempts),
        function(j) {
          a <- fit$Attempts[[j]]
          data.frame(
            ModelID = id,
            Attempt = j,
            Method = a$Method,
            StartLL = a$StartLL,
            LogLik = a$LogLik,
            Convergence = a$Convergence,
            Valid = a$Valid,
            Parameters = paste(signif(a$Parameters, 12), collapse = "; "),
            Warnings = paste(a$Warnings, collapse = " | ")
          )
        }
      )
    )
    attempts <- attempts[order(attempts$LogLik, decreasing = TRUE), , drop = FALSE]
    unresolved_attempts[[i]] <- attempts
    cat("\n============================================================\n")
    cat(id, "\n")
    cat("============================================================\n")
    print(attempts, digits = 12, row.names = FALSE)
  }

  unresolved_attempts <- do.call(rbind, unresolved_attempts)
  rownames(unresolved_attempts) <- NULL
  write.csv(
    unresolved,
    file.path(tab, "Supplementary_UnresolvedLikelihoodAudit.csv"),
    row.names = FALSE
  )
  write.csv(
    unresolved_attempts,
    file.path(tab, "Supplementary_UnresolvedOptimizationAttempts.csv"),
    row.names = FALSE
  )

  cat("\n============================================================\n")
  cat("                 FINAL NUMERICAL AUDIT\n")
  cat("============================================================\n")
  cat("Unresolved candidates:", nrow(unresolved), "\n")
  cat("Optimization attempts reviewed:", nrow(unresolved_attempts), "\n")
  cat("Additional model estimations: 0\n")
  cat("Existing candidate checkpoints unchanged.\n")
  cat("Supplementary numerical audit completed.\n")
  cat("============================================================\n")

  ##############################################################################
  # 7.3 Settings for the Two Relaxed Fits
  ##############################################################################

  refinement_started <- Sys.time()

  if (!requireNamespace("minqa", quietly = TRUE)) {
    stop("Install minqa using install.packages('minqa').")
  }

  required_objects <- c(
    "matched",
    "Ulist",
    "settings",
    "support",
    "filter_gas",
    "get_support",
    "static_start",
    "save_safe",
    "read_safe",
    "manifest_hash",
    "cache_dir",
    "cpdir",
    "tab",
    "md5"
  )
  missing_objects <- required_objects[
    !vapply(
      required_objects,
      exists,
      logical(1),
      envir = .GlobalEnv,
      inherits = FALSE
    )
  ]
  if (length(missing_objects) > 0L) {
    stop("Missing estimation objects: ", paste(missing_objects, collapse = ", "))
  }
  refinement_tolerance <- settings$LikTolerance

  unresolved <- read.csv(file.path(tab, "04_UnresolvedDynamicCandidates.csv"))

  refinement_targets <- as.character(unresolved$ModelID)
  stopifnot(
    length(refinement_targets) == 2L,
    setequal(refinement_targets, historical_refinement_ids),
    !anyDuplicated(refinement_targets),
    all(unresolved$Regime == "Relaxed")
  )

  refinement_dir <- file.path(cpdir, "NumericalRefinement")
  original_backup_dir <- file.path(refinement_dir, "OriginalUnresolvedCandidates")
  for (d in c(refinement_dir, original_backup_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    stopifnot(dir.exists(d))
  }

  refinement_settings <- list(
    MaxFunctionEvaluations = 20000L,
    TrustRegionStarts = c(0.0001, 0.001, 0.01),
    TrustRegionEnd = 1e-9,
    PolishingIterations = 3000L,
    MaximumStartingVectors = 20L,
    Seed = 2027L
  )
  set.seed(refinement_settings$Seed)
  cat("\n============================================================\n")
  cat("             TARGETED GAS NUMERICAL REFINEMENT\n")
  cat("============================================================\n")
  cat("Unresolved candidates:", length(refinement_targets), "\n")
  cat("Full-grid re-estimation: FALSE\n")
  cat("Original parameter restrictions retained: TRUE\n")
  cat("Original numerical tolerance retained: TRUE\n")
  cat("Derivative-free BOBYQA optimization: TRUE\n")
  print(refinement_targets)

  ##############################################################################
  # 7.4 Backup of the Original Candidates
  ##############################################################################

  all_candidate_files <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)
  stopifnot(length(all_candidate_files) == 4800L)

  target_paths <- file.path(cache_dir, paste0(refinement_targets, ".rds"))
  stopifnot(all(file.exists(target_paths)))

  unaffected_paths <- all_candidate_files[
    !basename(all_candidate_files) %in% basename(target_paths)
  ]
  stopifnot(length(unaffected_paths) == 4798L)

  unaffected_md5_before <- md5(unaffected_paths)

  for (path in target_paths) {
    destination <- file.path(original_backup_dir, basename(path))
    if (!file.exists(destination)) {
      stopifnot(file.copy(path, destination, overwrite = FALSE))
    }
    stopifnot(identical(md5(path), md5(destination)))
  }
  cat("\nOriginal unresolved checkpoints preserved.\n")
  cat("Unaffected candidate checkpoints: 4798\n")

  ##############################################################################
  # 7.5 Rescaled Optimisation and Likelihood Checks
  ##############################################################################

  refine_unresolved_gas <- function(row, U, original, baseline) {
    code <- row$FamilyCode

    lower <- as.numeric(original$Lower)
    upper <- as.numeric(original$Upper)
    dimension <- length(lower)
    stopifnot(
      length(upper) == dimension,
      all(upper > lower),
      dimension %in% c(3L, 4L),
      isTRUE(baseline$Summary$Valid)
    )

    stopifnot(
      identical(lower[1:3], c(-20, 0, 0)),
      identical(upper[1:3], c(20, settings$RelaxedAlpha, settings$RelaxedBeta))
    )

    within_bounds <- function(p) {
      length(p) == dimension && all(is.finite(p)) &&
        all(p >= lower - 1e-10) &&
        all(p <= upper + 1e-10)
    }
    evaluate <- function(p, path = FALSE) {
      if (!within_bounds(p)) {
        return(list(Valid = FALSE, LogLik = -Inf))
      }
      filter_gas(U, code, p, path)
    }

    static_parameters <- as.numeric(static_start(row))
    static_filter <- evaluate(static_parameters)
    stopifnot(isTRUE(static_filter$Valid))

    baseline_parameters <- as.numeric(baseline$Parameters)
    baseline_filter <- evaluate(baseline_parameters)
    stopifnot(
      isTRUE(baseline_filter$Valid),
      abs(baseline_filter$LogLik - baseline$Summary$LogLik) <= refinement_tolerance
    )

    required_ll <- max(static_filter$LogLik, baseline_filter$LogLik)

    # A non-converged attempt can still set a higher feasible likelihood.
    best_feasible_ll <- max(required_ll, original$Summary$BestFeasibleLL)
    attempts <- original$Attempts
    initial_attempt_count <- length(attempts)
    best <- NULL
    for (a in attempts) {
      if (isTRUE(a$Valid) && within_bounds(a$Parameters)) {
        z <- evaluate(a$Parameters)
        if (isTRUE(z$Valid) && abs(z$LogLik - a$LogLik) <= refinement_tolerance) {
          if (is.null(best) || z$LogLik > best$LogLik) {
            best <- list(
              Parameters = as.numeric(a$Parameters),
              LogLik = z$LogLik,
              Method = a$Method
            )
          }
        }
      }
    }
    starts <- rbind(
      baseline_parameters,
      as.numeric(original$Parameters),
      static_parameters
    )
    old_attempts <- attempts[
      vapply(
        attempts,
        function(a) {
          is.finite(a$LogLik) &&
            within_bounds(a$Parameters)
        },
        logical(1)
      )
    ]

    old_attempts <- old_attempts[
      order(vapply(old_attempts, function(a) a$LogLik, numeric(1)), decreasing = TRUE)
    ]

    for (a in head(old_attempts, 5L)) {
      starts <- rbind(starts, as.numeric(a$Parameters))
    }
    best_old_parameters <- if (length(old_attempts) > 0L) {
      as.numeric(old_attempts[[1L]]$Parameters)
    } else {
      baseline_parameters
    }

    # Perturb the baseline and the strongest previous solutions.
    for (center in list(baseline_parameters, best_old_parameters)) {
      for (j in seq_len(dimension)) {
        step <- if (j == 1L) {
          0.025
        } else if (j == 2L) {
          0.01
        } else if (j == 3L) {
          0.0005
        } else {
          0.025
        }
        for (direction in c(-1, 1)) {
          q <- center
          q[j] <- q[j] + direction * step
          q <- pmax(lower, pmin(upper, q))
          starts <- rbind(starts, q)
        }
      }
    }

    starts <- unique(starts)
    starting_ll <- apply(
      starts,
      1,
      function(p) {
        a <- evaluate(p)
        if (isTRUE(a$Valid)) {
          a$LogLik
        } else {
          -Inf
        }
      }
    )

    good <- is.finite(starting_ll)
    starts <- starts[good, , drop = FALSE]
    starting_ll <- starting_ll[good]
    stopifnot(nrow(starts) > 0L)

    ord <- order(starting_ll, decreasing = TRUE)
    starts <- starts[ord, , drop = FALSE]
    starting_ll <- starting_ll[ord]

    keep <- seq_len(min(nrow(starts), refinement_settings$MaximumStartingVectors))
    starts <- starts[keep, , drop = FALSE]

    starts <- unique(rbind(best_old_parameters, baseline_parameters, starts))
    cat("\nTargeted starting vectors:", nrow(starts), "\n")

    # Rescale to the unit interval for optimisation. Keep the original bounds.
    to_scaled <- function(p) {
      (p - lower) / (upper - lower)
    }
    from_scaled <- function(q) {
      lower + q * (upper - lower)
    }
    objective_scaled <- function(q) {
      if (any(!is.finite(q)) || any(q < 0) || any(q > 1)) {
        return(settings$Penalty)
      }
      p <- from_scaled(q)
      a <- evaluate(p)
      if (!isTRUE(a$Valid)) {
        return(settings$Penalty)
      }

      # Track the best feasible likelihood across all solver evaluations.
      best_feasible_ll <<- max(best_feasible_ll, a$LogLik)
      -a$LogLik
    }

    attempt <- function(p, method, trust_radius = 0.001) {
      p <- pmax(lower, pmin(upper, as.numeric(p)))

      q <- to_scaled(p)
      q <- pmax(0, pmin(1, q))
      start_ll <- -objective_scaled(q)
      notes <- character()

      result <- tryCatch(
        withCallingHandlers({
          if (method == "BOBYQA") {
            z <- minqa::bobyqa(
              par = q,
              fn = objective_scaled,
              lower = rep(0, dimension),
              upper = rep(1, dimension),
              control = list(
                npt = 2L * dimension + 1L,
                rhobeg = trust_radius,
                rhoend = refinement_settings$TrustRegionEnd,
                maxfun = refinement_settings$MaxFunctionEvaluations,
                iprint = 0L
              )
            )
            list(
              par = z$par,
              value = z$fval,
              convergence = z$ierr,
              message = z$msg
            )
          } else if (method == "L-BFGS-B") {
            optim(
              par = q,
              fn = objective_scaled,
              method = "L-BFGS-B",
              lower = rep(0, dimension),
              upper = rep(1, dimension),
              control = list(
                maxit = refinement_settings$PolishingIterations,
                factr = 1e5,
                pgtol = 1e-8,
                ndeps = rep(1e-7, dimension)
              )
            )
          } else if (method == "nlminb") {
            z <- nlminb(
              start = q,
              objective = objective_scaled,
              lower = rep(0, dimension),
              upper = rep(1, dimension),
              control = list(
                iter.max = refinement_settings$PolishingIterations,
                eval.max = refinement_settings$MaxFunctionEvaluations,
                rel.tol = 1e-11
              )
            )
            list(
              par = z$par,
              value = z$objective,
              convergence = z$convergence,
              message = z$message
            )
          } else {
            stop("Unknown numerical solver.")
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
      estimated_parameters <- p
      ll <- -Inf
      convergence <- 999L
      valid <- FALSE

      if (!is.null(result)) {
        estimated_parameters <- from_scaled(result$par)
        convergence <- as.integer(result$convergence)
        a <- evaluate(estimated_parameters)
        if (isTRUE(a$Valid)) {
          ll <- a$LogLik
          best_feasible_ll <<- max(best_feasible_ll, ll)
          valid <- convergence == 0L && within_bounds(estimated_parameters) &&
            is.finite(result$value) &&
            abs(ll + result$value) <= refinement_tolerance
        }
        notes <- c(notes, as.character(result$message))
      }
      record <- list(
        Method = method,
        Start = p,
        StartLL = start_ll,
        Parameters = estimated_parameters,
        LogLik = ll,
        Convergence = convergence,
        Valid = valid,
        Warnings = paste(unique(notes), collapse = " | "),
        TrustRadius = if (method == "BOBYQA") {
          trust_radius
        } else {
          NA_real_
        },
        RefinementStage = "Targeted"
      )
      attempts[[length(attempts) + 1L]] <<- record

      if (valid) {
        if (is.null(best) || ll > best$LogLik) {
          best <<- list(
            Parameters = estimated_parameters,
            LogLik = ll,
            Method = method
          )
        }
      }
      cat(
        sprintf(
          paste0(
            "Attempt %03d | %s | ",
            "LL %.10f | Convergence %d | ",
            "Valid %s | Best feasible %.10f\n"
          ),
          length(attempts),
          method,
          ll,
          convergence,
          valid,
          best_feasible_ll
        )
      )
      flush.console()
      invisible(record)
    }

    for (i in seq_len(nrow(starts))) {
      for (radius in refinement_settings$TrustRegionStarts) {
        attempt(p = starts[i, ], method = "BOBYQA", trust_radius = radius)
      }
    }

    # Polish the strongest solutions with the original solvers.
    feasible_attempts <- attempts[
      vapply(
        attempts,
        function(a) {
          is.finite(a$LogLik) &&
            within_bounds(a$Parameters)
        },
        logical(1)
      )
    ]
    feasible_attempts <- feasible_attempts[
      order(
        vapply(feasible_attempts, function(a) a$LogLik, numeric(1)),
        decreasing = TRUE
      )
    ]
    polish_starts <- unique(
      do.call(
        rbind,
        lapply(
          head(feasible_attempts, 5L),
          function(a) {
            a$Parameters
          }
        )
      )
    )
    if (!is.null(best)) {
      polish_starts <- unique(rbind(best$Parameters, polish_starts))
    }

    for (i in seq_len(nrow(polish_starts))) {
      for (method in c("L-BFGS-B", "nlminb")) {
        attempt(p = polish_starts[i, ], method = method)
      }
    }

    if (is.null(best)) {
      stop("No successfully converged refinement solution.")
    }
    p <- best$Parameters

    a <- evaluate(p, path = TRUE)
    stopifnot(isTRUE(a$Valid))
    ll <- a$LogLik

    baseline_satisfied <- ll >= baseline_filter$LogLik - refinement_tolerance

    static_satisfied <- ll >= static_filter$LogLik - refinement_tolerance

    feasible_satisfied <- ll >= best_feasible_ll - refinement_tolerance

    valid <- within_bounds(p) &&
      baseline_satisfied &&
      static_satisfied &&
      feasible_satisfied && abs(ll - best$LogLik) <= refinement_tolerance

    bound <- pmin(
      (p - lower) / (upper - lower),
      (upper - p) / (upper - lower)
    ) <= settings$BoundaryTolerance

    # Keep the field names and order used by fit_one().
    sm <- original$Summary
    sm$Mu <- p[1]
    sm$Alpha <- p[2]
    sm$Beta <- p[3]
    sm$Par2 <- if (length(p) == 4L) {
      p[4]
    } else {
      0
    }
    sm$LogLik <- ll
    sm$AIC <- -2 * ll + 2 * sm$K
    sm$BIC <- -2 * ll + log(nrow(U)) * sm$K
    sm$MatchedStaticLL <- row$LogLik
    sm$CompiledStaticLL <- static_filter$LogLik
    sm$StaticGain <- ll - row$LogLik
    sm$RequiredLL <- required_ll
    sm$BestFeasibleLL <- best_feasible_ll
    sm$BaselineLL <- baseline_filter$LogLik
    sm$Valid <- valid
    sm$Refined <- TRUE
    sm$Attempts <- length(attempts)
    sm$SuccessfulAttempts <- sum(
      vapply(
        attempts,
        function(x) {
          isTRUE(x$Valid)
        },
        logical(1)
      )
    )
    sm$Method <- best$Method
    sm$MuBoundary <- bound[1]
    sm$AlphaBoundary <- bound[2]
    sm$BetaBoundary <- bound[3]
    sm$Par2Boundary <- if (length(p) == 4L) {
      bound[4]
    } else {
      FALSE
    }
    sm$AnyBoundary <- any(bound)
    sm$AlphaZero <- p[2] <= 1e-8
    sm$EffectiveDynamics <- diff(range(a$Parameter)) > settings$DynamicStateTolerance
    sm$MaxAbsState <- a$MaximumAbsoluteState
    sm$SaturationCount <- a$BoundaryCount
    sm$NextState <- a$NextState
    sm$StateSD <- sd(a$State)
    sm$ParameterSD <- sd(a$Parameter)

    stopifnot(identical(names(sm), names(original$Summary)))
    audit <- data.frame(
      ModelID = sm$ModelID,
      Family = sm$Family,
      OriginalLogLik = original$Summary$LogLik,
      MatchedStaticLogLik = static_filter$LogLik,
      BaselineLogLik = baseline_filter$LogLik,
      PreviousBestFeasibleLogLik = original$Summary$BestFeasibleLL,
      RefinedLogLik = ll,
      FinalBestFeasibleLogLik = best_feasible_ll,
      ImprovementOverOriginal = ll - original$Summary$LogLik,
      ImprovementOverBaseline = ll - baseline_filter$LogLik,
      DifferenceFromBestFeasible = ll - best_feasible_ll,
      StaticSatisfied = static_satisfied,
      BaselineSatisfied = baseline_satisfied,
      FeasibleSatisfied = feasible_satisfied,
      Valid = valid,
      Method = best$Method,
      Mu = p[1],
      Alpha = p[2],
      Beta = p[3],
      MaxAbsState = a$MaximumAbsoluteState,
      SaturationCount = a$BoundaryCount,
      OriginalAttempts = initial_attempt_count,
      AdditionalAttempts = length(attempts) - initial_attempt_count
    )

    list(
      Result = list(
        Summary = sm,
        Parameters = p,
        Filter = a,
        Attempts = attempts,
        Lower = lower,
        Upper = upper
      ),
      Audit = audit
    )
  }

  ##############################################################################
  # 7.6 Targeted Refits
  ##############################################################################

  refinement_results <- list()
  refinement_audits <- list()

  for (i in seq_along(refinement_targets)) {
    id <- refinement_targets[i]
    original_path <- file.path(original_backup_dir, paste0(id, ".rds"))
    original_checkpoint <- readRDS(original_path)
    original <- original_checkpoint$Result
    static_id <- original$Summary$StaticModelID
    baseline_id <- paste0(static_id, "_Baseline")

    baseline_path <- file.path(cache_dir, paste0(baseline_id, ".rds"))
    stopifnot(file.exists(baseline_path))
    baseline_checkpoint <- readRDS(baseline_path)
    baseline <- baseline_checkpoint$Result

    stopifnot(
      identical(original_checkpoint$Signature$Manifest, manifest_hash),
      identical(baseline_checkpoint$Signature$Manifest, manifest_hash),
      identical(original_checkpoint$Signature$Baseline, baseline$Parameters),
      isTRUE(baseline$Summary$Valid)
    )

    row <- matched[match(static_id, matched$ModelID), , drop = FALSE]
    stopifnot(nrow(row) == 1L, !is.na(row$ModelID))
    U <- Ulist[[row$Framework]][[row$PairID]]
    stopifnot(
      identical(dim(U), c(731L, 2L)),
      all(is.finite(U)),
      all(U > 0 & U < 1)
    )

    cat("\n============================================================\n")
    cat(sprintf("REFINEMENT %d/%d | %s\n", i, length(refinement_targets), id))
    cat("============================================================\n")
    cat("Original relaxed likelihood:", original$Summary$LogLik, "\n")
    cat("Baseline likelihood:", baseline$Summary$LogLik, "\n")
    cat("Previous best feasible likelihood:", original$Summary$BestFeasibleLL, "\n")

    refined <- refine_unresolved_gas(
      row = row,
      U = U,
      original = original,
      baseline = baseline
    )

    refinement_results[[id]] <- list(
      Signature = original_checkpoint$Signature,
      Result = refined$Result
    )
    refinement_audits[[id]] <- refined$Audit

    # Save a separate copy until both refinements pass the checks.
    save_safe(
      list(
        Original = original_checkpoint,
        Refined = refinement_results[[id]],
        Audit = refined$Audit,
        Settings = refinement_settings,
        MinqaVersion = as.character(packageVersion("minqa")),
        RefinementRecipe = deparse(refine_unresolved_gas)
      ),
      file.path(refinement_dir, paste0(id, "_Refinement.rds"))
    )

    cat("\nTARGETED REFINEMENT RESULT\n")
    print(refined$Audit, digits = 12, row.names = FALSE)
    flush.console()
  }

  ##############################################################################
  # 7.7 Validation of Both Refits
  ##############################################################################

  refinement_audit <- do.call(rbind, refinement_audits)
  rownames(refinement_audit) <- NULL

  write.csv(
    refinement_audit,
    file.path(tab, "Supplementary_TargetedGASRefinement.csv"),
    row.names = FALSE
  )

  remaining_unresolved <- subset(refinement_audit, !Valid)

  stopifnot(identical(md5(unaffected_paths), unaffected_md5_before))

  # Both fits must pass before either checkpoint is replaced.
  if (nrow(remaining_unresolved) > 0L) {
    print(remaining_unresolved, digits = 12)
    stop(
      "Targeted refinement remains incomplete. ",
      "Original candidate checkpoints preserved."
    )
  }

  ##############################################################################
  # 7.8 Replacement of the Two Candidate Checkpoints
  ##############################################################################

  refinement_checkpoint_path <- file.path(
    refinement_dir,
    "TargetedGASRefinementCheckpoint.rds"
  )
  save_safe(
    list(
      Results = refinement_results,
      Audit = refinement_audit,
      OriginalManifestMD5 = manifest_hash,
      Settings = refinement_settings,
      AllRefinementsValid = TRUE
    ),
    refinement_checkpoint_path
  )

  for (id in refinement_targets) {
    path <- file.path(cache_dir, paste0(id, ".rds"))
    replacement <- refinement_results[[id]]
    stopifnot(isTRUE(replacement$Result$Summary$Valid))

    replacement$TargetedRefinement <- list(
      Completed = TRUE,
      Method = replacement$Result$Summary$Method,
      RefinementCheckpoint = refinement_checkpoint_path,
      RefinementCheckpointMD5 = md5(refinement_checkpoint_path),
      OriginalCheckpointMD5 = md5(file.path(original_backup_dir, basename(path)))
    )

    save_safe(replacement, path)

    check <- readRDS(path)
    stopifnot(
      isTRUE(check$Result$Summary$Valid),
      identical(check$Signature, replacement$Signature),
      identical(check$Result$Parameters, replacement$Result$Parameters)
    )
    cat("\nValidated candidate checkpoint replaced:", id, "\n")
  }

  ##############################################################################
  # 7.9 Reconstruction of the Full Grid
  ##############################################################################

  candidate_files_final <- list.files(
    cache_dir,
    pattern = "\\.rds$",
    full.names = TRUE
  )
  stopifnot(length(candidate_files_final) == 4800L)

  # Check that the other 4,798 candidate files are unchanged.
  stopifnot(identical(md5(unaffected_paths), unaffected_md5_before))

  dynamic_fits <- setNames(
    vector("list", length(candidate_files_final)),
    sub("\\.rds$", "", basename(candidate_files_final))
  )

  for (i in seq_along(candidate_files_final)) {
    candidate <- readRDS(candidate_files_final[i])
    fit <- candidate$Result
    stopifnot(
      isTRUE(fit$Summary$Valid),
      identical(candidate$Signature$Manifest, manifest_hash),
      identical(as.character(fit$Summary$ModelID), names(dynamic_fits)[i])
    )
    dynamic_fits[[i]] <- fit
    if (i %% 200L == 0L || i == length(candidate_files_final)) {
      cat(
        sprintf(
          "Recovered validated candidates: %d/%d\n",
          i,
          length(candidate_files_final)
        )
      )
      flush.console()
    }
  }

  # Restore the original ordering of the parallel grid.
  expected_ids <- c(
    paste0(matched$ModelID, "_Baseline"),
    paste0(matched$ModelID, "_Relaxed")
  )
  stopifnot(setequal(names(dynamic_fits), expected_ids))
  dynamic_fits <- dynamic_fits[expected_ids]

  dynamic_results <- do.call(
    rbind,
    lapply(
      dynamic_fits,
      function(f) {
        f$Summary
      }
    )
  )
  rownames(dynamic_results) <- NULL

  stopifnot(
    nrow(dynamic_results) == 4800L,
    length(dynamic_fits) == 4800L,
    !anyDuplicated(dynamic_results$ModelID),
    all(dynamic_results$Valid),
    sum(dynamic_results$Regime == "Baseline") == 2400L,
    sum(dynamic_results$Regime == "Relaxed") == 2400L
  )

  unresolved_final <- subset(dynamic_results, !Valid)

  write_table(dynamic_results, "05_DynamicCandidateResults")
  write_table(unresolved_final, "04_UnresolvedDynamicCandidates")
  write_table(
    subset(dynamic_results, Regime == "Baseline"),
    "03_CandidatesThroughBaseline"
  )
  write_table(dynamic_results, "03_CandidatesThroughRelaxed")

  ##############################################################################
  # 7.10 Summary of the Refits
  ##############################################################################

  refinement_runtime <- as.numeric(
    difftime(Sys.time(), refinement_started, units = "secs")
  )

  refinement_summary <- data.frame(
    OriginalUnresolvedCandidates = length(refinement_targets),
    ResolvedCandidates = sum(refinement_audit$Valid),
    RemainingUnresolvedCandidates = nrow(unresolved_final),
    TotalCandidates = nrow(dynamic_results),
    ValidCandidates = sum(dynamic_results$Valid),
    UnaffectedCandidates = length(unaffected_paths),
    AdditionalOptimizationAttempts = sum(refinement_audit$AdditionalAttempts),
    StaticNestingViolations = sum(!refinement_audit$StaticSatisfied),
    BaselineDominanceViolations = sum(!refinement_audit$BaselineSatisfied),
    FeasibleLikelihoodViolations = sum(!refinement_audit$FeasibleSatisfied),
    UnaffectedCheckpointsChanged = FALSE,
    RuntimeSeconds = refinement_runtime
  )

  write_table(refinement_summary, "Supplementary_GASRefinementSummary")
  cat("\n============================================================\n")
  cat("                FINAL REFINEMENT SUMMARY\n")
  cat("============================================================\n")
  print(refinement_summary, row.names = FALSE)
  cat("\nOriginal unresolved candidates:", length(refinement_targets), "\n")
  cat("Resolved candidates:", sum(refinement_audit$Valid), "\n")
  cat("Remaining unresolved candidates:", nrow(unresolved_final), "\n")
  cat("Valid dynamic candidate models:", sum(dynamic_results$Valid), "/ 4800\n")
  cat("Unaffected candidate checkpoints:", length(unaffected_paths), "\n")
  cat(
    "Additional optimization attempts:",
    refinement_summary$AdditionalOptimizationAttempts,
    "\n"
  )
  cat("Static nesting violations:", refinement_summary$StaticNestingViolations, "\n")
  cat(
    "Baseline dominance violations:",
    refinement_summary$BaselineDominanceViolations,
    "\n"
  )
  cat(
    "Feasible likelihood violations:",
    refinement_summary$FeasibleLikelihoodViolations,
    "\n"
  )
  cat("Original unaffected checkpoints changed: FALSE\n")
  cat("Complete dynamic model collection recovered: TRUE\n")
  cat("Full-grid re-estimation: FALSE\n")
  cat("Runtime seconds:", round(refinement_runtime, 2), "\n")
  cat("\nTargeted refinement checkpoint:", refinement_checkpoint_path, "\n")

  print(
    refinement_audit[
      c(
        "ModelID",
        "OriginalLogLik",
        "BaselineLogLik",
        "PreviousBestFeasibleLogLik",
        "RefinedLogLik",
        "FinalBestFeasibleLogLik",
        "ImprovementOverOriginal",
        "ImprovementOverBaseline",
        "Method",
        "Valid"
      )
    ],
    digits = 12,
    row.names = FALSE
  )
  print(
    refinement_audit[
      c("ModelID", "Mu", "Alpha", "Beta", "MaxAbsState", "SaturationCount")
    ],
    digits = 12,
    row.names = FALSE
  )
} else {
  cat("\nNo unresolved dynamic candidates: targeted refinement not required.\n")
  rm(initial_results)
}

################################################################################
# 7.11 Validation of All Candidate Results
################################################################################

dynamic_results <- do.call(rbind, lapply(dynamic_fits, function(f) f$Summary))
rownames(dynamic_results) <- NULL

stopifnot(
  nrow(dynamic_results) == 4800L,
  !anyDuplicated(dynamic_results$ModelID),
  all(dynamic_results$Valid)
)

write_table(dynamic_results, "05_DynamicCandidateResults")
write_table(subset(dynamic_results, !Valid), "04_UnresolvedDynamicCandidates")

################################################################################
# 7.12 Optimisation Attempts
################################################################################

optimization_log <- do.call(
  rbind,
  lapply(
    names(dynamic_fits),
    function(id) {
      a <- dynamic_fits[[id]]$Attempts
      do.call(
        rbind,
        lapply(
          seq_along(a),
          function(i) {
            x <- a[[i]]
            data.frame(
              ModelID = id,
              Attempt = i,
              Method = x$Method,
              Start = paste(x$Start, collapse = ";"),
              StartLL = x$StartLL,
              Parameters = paste(x$Parameters, collapse = ";"),
              LogLik = x$LogLik,
              Convergence = x$Convergence,
              Valid = x$Valid,
              Warnings = x$Warnings
            )
          }
        )
      )
    }
  )
)

write_table(optimization_log, "06_OptimizationAttempts")


################################################################################
# 8. LIKELIHOOD AND INFORMATION CRITERIA
################################################################################

################################################################################
# 8.1 Recalculation of the Fitted Likelihoods
################################################################################

likelihood_audit <- do.call(
  rbind,
  lapply(
    names(dynamic_fits),
    function(id) {
      f <- dynamic_fits[[id]]
      r <- f$Summary
      U <- Ulist[[r$Framework]][[r$PairID]]
      a <- filter_gas(U, r$FamilyCode, f$Parameters, TRUE)
      stopifnot(
        isTRUE(a$Valid),
        length(a$State) == N,
        length(a$Score) == N
      )
      data.frame(
        ModelID = id,
        LLDifference = a$LogLik - r$LogLik,
        DensitySumDifference = sum(a$LogDensity) - r$LogLik,
        AICDifference = -2 * a$LogLik + 2 * r$K - r$AIC,
        BICDifference = -2 * a$LogLik + log(N) * r$K - r$BIC,
        StaticGain = a$LogLik - r$MatchedStaticLL,
        RequiredGain = a$LogLik - r$RequiredLL,
        FeasibleGain = a$LogLik - r$BestFeasibleLL,
        RelaxedGain = if (r$Regime == "Relaxed") {
          a$LogLik - r$BaselineLL
        } else {
          NA_real_
        }
      )
    }
  )
)

write_table(likelihood_audit, "07_DynamicLikelihoodAudit")
tol <- settings$LikTolerance
stopifnot(
  all(abs(likelihood_audit$LLDifference) <= tol),
  all(abs(likelihood_audit$DensitySumDifference) <= tol),
  all(abs(likelihood_audit$AICDifference) <= 2 * tol),
  all(abs(likelihood_audit$BICDifference) <= 2 * tol),
  all(likelihood_audit$StaticGain >= -2 * tol),
  all(likelihood_audit$RequiredGain >= -tol),
  all(likelihood_audit$FeasibleGain >= -tol),
  all(likelihood_audit$RelaxedGain[!is.na(likelihood_audit$RelaxedGain)] >= -tol)
)

################################################################################
# 8.2 GAS and Static Fits of the Same Family and Rotation
################################################################################

# A positive difference in the information criterion favours GAS.
match_row <- matched[match(dynamic_results$StaticModelID, matched$ModelID), ]

dynamic_results$MatchedStaticBIC <- match_row$BIC
dynamic_results$MatchedStaticAIC <- match_row$AIC
dynamic_results$DeltaBIC_StaticMinusGAS <- match_row$BIC - dynamic_results$BIC
dynamic_results$DeltaAIC_StaticMinusGAS <- match_row$AIC - dynamic_results$AIC

stopifnot(
  all(
    abs(
      dynamic_results$DeltaBIC_StaticMinusGAS -
        (2 * dynamic_results$StaticGain - 2 * log(N))
    ) < 1e-7
  )
)

write_table(dynamic_results, "05_DynamicCandidateResults")

################################################################################
# 8.3 Results by Copula Family
################################################################################

family_summary <- do.call(
  rbind,
  lapply(
    split(
      dynamic_results,
      list(
        dynamic_results$Framework,
        dynamic_results$Regime,
        dynamic_results$Family
      ),
      drop = TRUE
    ),
    function(d) {
      data.frame(
        Framework = d$Framework[1],
        Regime = d$Regime[1],
        Family = d$Family[1],
        N = nrow(d),
        Valid = sum(d$Valid),
        Boundary = sum(d$AnyBoundary),
        AlphaZero = sum(d$AlphaZero),
        EffectiveDynamics = sum(d$EffectiveDynamics),
        PreferredToMatchedStaticBIC = sum(d$DeltaBIC_StaticMinusGAS > 0),
        MedianGain = median(d$StaticGain),
        MedianAlpha = median(d$Alpha),
        MedianBeta = median(d$Beta),
        Attempts = sum(d$Attempts)
      )
    }
  )
)

write_table(family_summary, "08_FamilySummary")
cat("\nIndependent likelihood and nesting validation: PASSED\n")


################################################################################
# 9. STATIC AND DYNAMIC MODEL SELECTION
################################################################################

################################################################################
# 9.1 Comparable Candidates
################################################################################

# Use the static estimates from Script 05 on their original parameter bounds.
st <- s$CandidateResults

static_pool <- data.frame(
  Framework = st$Framework,
  PairID = st$PairID,
  Pair = st$Pair,
  PH = st$PH,
  FamilyCode = st$FamilyCode,
  Family = st$Family,
  BaseFamily = st$BaseFamily,
  CandidateGroup = st$CandidateGroup,
  ModelID = st$ModelID,
  Type = "Static",
  Regime = "Static",
  K = st$K,
  LogLik = st$LogLik,
  AIC = st$AIC,
  BIC = st$BIC,
  Valid = st$Valid,
  EffectiveDynamics = FALSE,
  Boundary = st$ParameterBoundary
)

gas_pool <- data.frame(
  dynamic_results[,
    c(
      "Framework",
      "PairID",
      "Pair",
      "PH",
      "FamilyCode",
      "Family",
      "BaseFamily",
      "CandidateGroup",
      "ModelID"
    )
  ],
  Type = "GAS",
  dynamic_results[,
    c("Regime", "K", "LogLik", "AIC", "BIC", "Valid", "EffectiveDynamics")
  ],
  Boundary = dynamic_results$AnyBoundary
)

selection_pool <- rbind(static_pool, gas_pool)

################################################################################
# 9.2 Ranking by Information Criterion
################################################################################

choose_model <- function(d, criterion, route) {
  stopifnot(nrow(d) > 0L, all(d$Valid))

  # Break ties by parameter count, family code and model identifier.
  d <- d[order(d[[criterion]], d$K, d$FamilyCode, d$ModelID), , drop = FALSE]

  z <- d[1, , drop = FALSE]
  z$Route <- route
  z$Criterion <- criterion
  z$Candidates <- nrow(d)

  # The gap compares the best and second-best scores within this pool.
  z$CriterionGap <- if (nrow(d) > 1L) {
    d[[criterion]][2] - d[[criterion]][1]
  } else {
    NA_real_
  }
  z
}

################################################################################
# 9.3 Selection Rules and Primary BIC Results
################################################################################

selections <- list()
for (fw in c("BIC", "AIC")) {
  for (id in pair_ids) {
    d <- subset(selection_pool, Framework == fw & PairID == id)

    base <- subset(d, Regime %in% c("Static", "Baseline"))

    relaxed <- subset(d, Regime %in% c("Static", "Relaxed"))

    # Only FinalAIC ranks copulas by AIC. The choice of margins is separate.
    routes <- list(
      FinalBIC = base,
      StaticBIC = subset(base, Type == "Static"),
      FinalAIC = base,
      CoreBIC = subset(base, CandidateGroup == "Core"),
      RelaxedBIC = relaxed,
      Gaussian = subset(base, Type == "Static" & FamilyCode == 1L),
      StudentT = subset(base, Type == "Static" & FamilyCode == 2L),
      Independence = subset(base, Type == "Static" & FamilyCode == 0L),
      GASOnlyBIC = subset(base, Type == "GAS")
    )

    for (route in names(routes)) {
      selections[[paste(fw, id, route)]] <- choose_model(
        routes[[route]],
        if (route == "FinalAIC") {
          "AIC"
        } else {
          "BIC"
        },
        route
      )
    }
  }
}

selections <- do.call(rbind, selections)
rownames(selections) <- NULL
stopifnot(
  nrow(selections) == 2160L,
  all(table(selections$Framework, selections$Route) == 120L)
)

# FinalBIC lets static and baseline GAS candidates compete on the same PITs.
primary <- subset(selections, Framework == "BIC" & Route == "FinalBIC")
stopifnot(nrow(primary) == 120L)

write_table(selections, "09_AllModelSelections")
write_table(primary, "10_PrimarySelections")

################################################################################
# 9.4 Selection Frequencies
################################################################################

selection_frequency <- as.data.frame(
  table(selections$Framework, selections$Route, selections$Type, selections$Family)
)
names(selection_frequency) <- c("Framework", "Route", "Type", "Family", "Count")
write_table(selection_frequency, "11_SelectionFrequency")

################################################################################
# 9.5 Sensitivity to Wider Bounds
################################################################################

base <- subset(dynamic_results, Regime == "Baseline")
rel <- subset(dynamic_results, Regime == "Relaxed")
rel <- rel[match(base$StaticModelID, rel$StaticModelID), ]

relaxed_comparison <- data.frame(
  Framework = base$Framework,
  PairID = base$PairID,
  Family = base$Family,
  StaticModelID = base$StaticModelID,
  BaselineLL = base$LogLik,
  RelaxedLL = rel$LogLik,
  Gain = rel$LogLik - base$LogLik,
  BaselineAlpha = base$Alpha,
  RelaxedAlpha = rel$Alpha,
  BaselineBeta = base$Beta,
  RelaxedBeta = rel$Beta,
  BaselineBoundary = base$AnyBoundary,
  RelaxedBoundary = rel$AnyBoundary
)

write_table(relaxed_comparison, "12_RelaxedSupportComparison")
cat("\nStatic and dynamic copula selection completed.\n")


################################################################################
# 10. DAILY DEPENDENCE AND FILTER STABILITY
################################################################################

################################################################################
# 10.1 Limiting Tail Dependence
################################################################################

# LL and UU denote common extremes. LU and UL denote opposite extremes.
# A Gaussian copula has four zero limits even when its correlation changes.
tail_coefficients <- function(code, p, eta) {
  n <- length(p)
  ll <- uu <- lu <- ul <- numeric(n)

  # The Student-t copula has equal upper and lower limits.
  if (code == 2L) {
    ll <- uu <- 2 * pt(-sqrt((eta + 1) * (1 - p) / (1 + p)), df = eta + 1)
    lu <- ul <- 2 * pt(-sqrt((eta + 1) * (1 + p) / (1 - p)), df = eta + 1)
  } else if (code %in% c(3L, 13L)) {
    ll <- 2^(-1 / p)
  } else if (code %in% c(4L, 14L, 6L, 16L)) {
    uu <- 2 - 2^(1 / p)
  } else if (code %in% c(7L, 17L)) {
    ll <- 2^(-1 / (p * eta))
    uu <- rep(2 - 2^(1 / eta), n)
  }

  # The survival rotation swaps the two same-tail coefficients.
  if (code %in% c(13L, 14L, 16L, 17L)) {
    tmp <- ll
    ll <- uu
    uu <- tmp
  }

  cbind(LambdaLL = ll, LambdaUU = uu, LambdaLU = lu, LambdaUL = ul)
}

################################################################################
# 10.2 Kendall's Tau and Tail Coefficients
################################################################################

make_path <- function(id) {
  f <- dynamic_fits[[id]]
  r <- f$Summary
  a <- f$Filter
  p <- a$Parameter
  code <- r$FamilyCode
  eta <- r$Par2

  tau <- if (code %in% c(1L, 2L)) {
    2 / pi * asin(p)
  } else {
    VineCopula::BiCopPar2Tau(
      family = rep(code, length(p)),
      par = p,
      par2 = rep(eta, length(p)),
      check.pars = FALSE
    )
  }

  t <- tail_coefficients(code, p, eta)

  stopifnot(
    length(tau) == N,
    all(is.finite(tau)),
    all(abs(tau) <= 1 + 1e-8),
    all(is.finite(t)),
    all(t >= 0 & t <= 1)
  )

  data.frame(
    Framework = r$Framework,
    PairID = r$PairID,
    Pair = r$Pair,
    PH = r$PH,
    Family = r$Family,
    ModelID = id,
    Regime = r$Regime,
    Date = dates,
    State = a$State,
    Parameter = p,
    Score = a$Score,
    LogDensity = a$LogDensity,
    KendallTau = tau,
    t
  )
}

selected_gas_ids <- unique(selections$ModelID[selections$Type == "GAS"])
selected_paths <- setNames(lapply(selected_gas_ids, make_path), selected_gas_ids)

primary_gas_ids <- primary$ModelID[primary$Type == "GAS"]
primary_paths <- if (length(primary_gas_ids)) {
  do.call(rbind, selected_paths[primary_gas_ids])
} else {
  data.frame()
}
write_table(primary_paths, "13_PrimaryGASPaths")

################################################################################
# 10.3 Sensitivity to the Initial State
################################################################################

# The local slope is beta + alpha * d(score)/df at the fitted state.
# This sample diagnostic cannot establish global stability.
stability_one <- function(id) {
  f <- dynamic_fits[[id]]
  r <- f$Summary
  a <- f$Filter
  z <- get_support(r$FamilyCode)
  U <- Ulist[[r$Framework]][[r$PairID]]

  h <- 1e-3

  ld <- function(state) {
    theta <- link_R(state, z)
    if (r$FamilyCode == 2L) {
      nu <- r$Par2
      x <- qt(U[, 1], nu)
      y <- qt(U[, 2], nu)
      D <- 1 - theta^2
      Q <- (x * x - 2 * theta * x * y + y * y) / D
      lgamma((nu + 2) / 2) -
        lgamma(nu / 2) -
        log(nu * pi) -
        0.5 * log(D) -
        (nu + 2) / 2 * log1p(Q / nu) - dt(x, nu, log = TRUE) - dt(y, nu, log = TRUE)
    } else {
      log(
        VineCopula::BiCopPDF(
          U[, 1],
          U[, 2],
          family = rep(r$FamilyCode, N),
          par = theta,
          par2 = rep(r$Par2, N),
          check.pars = FALSE
        )
      )
    }
  }

  # The derivative of the state score is the curvature of the log density.
  curv <- tryCatch(
    (ld(a$State + h) - 2 * ld(a$State) + ld(a$State - h)) / h^2,
    error = function(e) {
      rep(NA_real_, N)
    }
  )

  # Local slope of the update at the fitted state, holding both PITs fixed.
  deriv <- r$Beta + r$Alpha * curv

  # Change only the initial state, keeping the coefficients and PITs fixed.
  alt <- lapply(
    c(-1, 1),
    function(shift) {
      filter_gas(U, r$FamilyCode, f$Parameters, TRUE, initial = r$Mu + shift)
    }
  )

  valid_alt <- vapply(
    alt,
    function(x) {
      isTRUE(x$Valid)
    },
    logical(1)
  )

  terminal_diff <- if (all(valid_alt)) {
    max(
      vapply(
        alt,
        function(x) {
          abs(x$NextState - a$NextState)
        },
        numeric(1)
      )
    )
  } else {
    NA_real_
  }

  data.frame(
    ModelID = id,
    Framework = r$Framework,
    PairID = r$PairID,
    Family = r$Family,
    Regime = r$Regime,
    LocalDerivativeAvailable = all(is.finite(deriv)),
    MeanLogAbsDerivative = if (all(is.finite(deriv))) {
      mean(log(pmax(abs(deriv), 1e-12)))
    } else {
      NA_real_
    },
    FractionAbsDerivativeAboveOne = if (all(is.finite(deriv))) {
      mean(abs(deriv) > 1)
    } else {
      NA_real_
    },
    BothAlternativeInitializationsValid = all(valid_alt),
    TerminalStateDifference = terminal_diff,
    MaxAbsState = r$MaxAbsState,
    SaturationCount = r$SaturationCount,
    ParameterSD = r$ParameterSD
  )
}

stability <- do.call(rbind, lapply(selected_gas_ids, stability_one))
write_table(stability, "14_SelectedGASFilterStability")

################################################################################
# 10.4 Summary of Selected Paths
################################################################################

path_summary <- do.call(
  rbind,
  lapply(
    selected_paths,
    function(d) {
      data.frame(
        ModelID = d$ModelID[1],
        Framework = d$Framework[1],
        PairID = d$PairID[1],
        Family = d$Family[1],
        Regime = d$Regime[1],
        MeanTau = mean(d$KendallTau),
        SDTau = sd(d$KendallTau),
        MinTau = min(d$KendallTau),
        MaxTau = max(d$KendallTau),
        MeanLambdaLL = mean(d$LambdaLL),
        MeanLambdaUU = mean(d$LambdaUU),
        MeanLambdaLU = mean(d$LambdaLU),
        MeanLambdaUL = mean(d$LambdaUL)
      )
    }
  )
)

write_table(path_summary, "15_SelectedGASPathSummary")
cat("\nConditional dependence paths and filter diagnostics completed.\n")


################################################################################
# 11. FIGURES AND PRIMARY RESULTS
################################################################################

################################################################################
# 11.1 Figure Export
################################################################################

library(ggplot2)

plot_save <- function(p, n, w = 12, h = 7) {
  ggplot2::ggsave(
    file.path(fig, paste0(n, ".png")),
    p,
    width = w,
    height = h,
    dpi = 180
  )
  ggplot2::ggsave(file.path(fig, paste0(n, ".pdf")), p, width = w, height = h)
}

################################################################################
# 11.2 Static and GAS Selections by Market and Hour
################################################################################

p <- ggplot(primary, aes(PH, Pair, fill = Type)) +
  geom_tile() +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Dependence model")
plot_save(p, "01_StaticVersusGAS")

p <- ggplot(primary, aes(PH, Pair, fill = Family)) +
  geom_tile() +
  scale_x_continuous(breaks = 1:24) +
  theme_bw() +
  labs(x = "Delivery hour", y = NULL, fill = "Selected family")
plot_save(p, "02_SelectedFamilies", w = 14, h = 7)

################################################################################
# 11.3 Score Loadings and Persistence
################################################################################

p <- ggplot(subset(base, Framework == "BIC"), aes(Alpha, Beta, colour = Family)) +
  geom_point(alpha = 0.45) +
  theme_bw() +
  labs(
    x = "Score loading",
    y = "Latent autoregressive coefficient",
    colour = "Copula family"
  )
plot_save(p, "03_GASParameters")

################################################################################
# 11.4 Daily Dependence for the Selected GAS Models
################################################################################

if (nrow(primary_paths) > 0L) {
  p <- aggregate(
    cbind(KendallTau, LambdaLL, LambdaUU) ~ Pair + Date,
    primary_paths,
    mean
  )
  p_tau <- ggplot(p, aes(Date, KendallTau, colour = Pair)) +
    geom_line() +
    theme_bw() +
    labs(x = NULL, y = "Mean tau, GAS-selected hours", colour = "Market pair")
  plot_save(p_tau, "04_PrimaryGASTau")
  p_tail <- ggplot(p, aes(Date)) +
    geom_line(aes(y = LambdaLL, colour = "Lower")) +
    geom_line(aes(y = LambdaUU, colour = "Upper")) +
    facet_wrap(~ Pair) +
    theme_bw() +
    labs(x = NULL, y = "Mean tail dependence, GAS-selected hours", colour = "Tail")
  plot_save(p_tail, "05_PrimaryGASTails")
}

################################################################################
# 11.5 Primary Selections by Market Pair
################################################################################

primary_summary <- as.data.frame(table(primary$Pair, primary$Type))
names(primary_summary) <- c("Pair", "Type", "Count")
write_table(primary_summary, "16_PrimaryModelSummary")


################################################################################
# 12. FINAL CHECKPOINT AND COMPLETION RECORD
################################################################################

################################################################################
# 12.1 Input Integrity and Model Counts
################################################################################

stopifnot(identical(md5(c(source03, source04, source05)), source_hash))

stopifnot(
  nrow(dynamic_results) == 4800L,
  all(dynamic_results$Valid),
  length(dynamic_fits) == 4800L,
  all(
    table(
      dynamic_results$Framework,
      dynamic_results$Regime,
      dynamic_results$PairID
    ) == 10L
  ),
  nrow(primary) == 120L,
  nrow(selections) == 2160L
)

################################################################################
# 12.2 Save and Verify the Estimation Checkpoint
################################################################################

# Script 10 uses the NextState in each fitted filter for the first forecast.
checkpoint <- list(
  DynamicResults = dynamic_results,
  DynamicFits = dynamic_fits,
  AllSelections = selections,
  PrimarySelections = primary,
  SelectionPool = selection_pool,
  SelectedPaths = selected_paths,
  SelectedPathSummary = path_summary,
  FilterStability = stability,
  StaticNestingAudit = static_audit,
  UnitAudit = unit_audit,
  LikelihoodAudit = likelihood_audit,
  RelaxedComparison = relaxed_comparison,
  FamilySummary = family_summary,
  Support = support,
  Settings = settings,
  CPPSource = cpp_code,
  Dates = dates,
  PairIDs = pair_ids,
  StaticCheckpointMD5 = source_hash[3],
  MarginalCheckpointMD5 = source_hash[1],
  DirectCheckpointMD5 = source_hash[2],
  ManifestMD5 = manifest_hash,
  EstimationCompleted = TRUE,
  NumericalValidationCompleted = TRUE,
  OutOfSampleUsed = FALSE
)

checkpoint_path <- file.path(cpdir, "DynamicBivariateCopulaCheckpoint.rds")
save_safe(checkpoint, checkpoint_path)

check <- readRDS(checkpoint_path)
stopifnot(
  isTRUE(check$EstimationCompleted),
  identical(check$DynamicResults, dynamic_results),
  identical(check$PrimarySelections, primary),
  length(check$DynamicFits) == 4800L,
  identical(check$StaticCheckpointMD5, source_hash[3])
)

rm(check)
invisible(gc())

################################################################################
# 12.3 Completion Record and Session Information
################################################################################

summary06 <- data.frame(
  Script = "06_DynamicBivariateCopulas",
  Completed = TRUE,
  Candidates = nrow(dynamic_results),
  Valid = sum(dynamic_results$Valid),
  Invalid = sum(!dynamic_results$Valid),
  Baseline = sum(dynamic_results$Regime == "Baseline"),
  Relaxed = sum(dynamic_results$Regime == "Relaxed"),
  StaticNestingViolations = sum(likelihood_audit$StaticGain < -2 * tol),
  RelaxedDominanceViolations = sum(likelihood_audit$RelaxedGain < -tol, na.rm = TRUE),
  AlphaZero = sum(dynamic_results$AlphaZero),
  EffectiveDynamics = sum(dynamic_results$EffectiveDynamics),
  Boundary = sum(dynamic_results$AnyBoundary),
  PrimaryStatic = sum(primary$Type == "Static"),
  PrimaryGAS = sum(primary$Type == "GAS"),
  SelectedGASPaths = length(selected_paths),
  OptimizationAttempts = sum(dynamic_results$Attempts),
  SourceCheckpointsChanged = FALSE,
  OutOfSampleUsed = FALSE,
  RuntimeSeconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
  CheckpointMD5 = md5(checkpoint_path)
)

write_table(summary06, "17_FinalSummary")
capture.output(sessionInfo(), file = file.path(out, "SessionInfo.txt"))
write.csv(summary06, completion, row.names = FALSE)

################################################################################
# 12.4 Estimation Summary
################################################################################

print(summary06)

print(primary_summary)

print(table(primary$Family, primary$Type))

print(family_summary)

cat("Dynamic candidate models:", nrow(dynamic_results), "/ 4800\n")
cat("Admissible dynamic models:", sum(dynamic_results$Valid), "/ 4800\n")
cat("Unresolved dynamic candidates:", sum(!dynamic_results$Valid), "\n")
cat("Baseline dynamic candidates:", summary06$Baseline, "\n")
cat("Relaxed dynamic candidates:", summary06$Relaxed, "\n")
cat("Static nesting violations:", summary06$StaticNestingViolations, "\n")
cat(
  "Relaxed likelihood dominance violations:",
  summary06$RelaxedDominanceViolations,
  "\n"
)
cat("Candidates with approximately zero score loading:", summary06$AlphaZero, "\n")
cat(
  "Candidates with effective parameter dynamics:",
  summary06$EffectiveDynamics,
  "\n"
)
cat("Candidates with parameter boundary flags:", summary06$Boundary, "\n")
cat("Primary static models:", summary06$PrimaryStatic, "/ 120\n")
cat("Primary GAS models:", summary06$PrimaryGAS, "/ 120\n")
cat("Total model selection routes:", nrow(selections), "/ 2160\n")
cat("Unique selected GAS paths:", summary06$SelectedGASPaths, "\n")
cat("Total numerical optimization attempts:", summary06$OptimizationAttempts, "\n")

cat("\nResult directory:", out, "\n")
cat("Final checkpoint:", checkpoint_path, "\n")
cat("Completion record:", completion, "\n")


################################################################################
# 13. SUPPLEMENTARY RESULTS
################################################################################

################################################################################
# 13.1 Validation of the Saved Estimates
################################################################################

# To run this review separately, start a fresh session and run Section 1.1 first.
setwd(project_root)
review_started <- Sys.time()

tab <- paste0("04_Results/06_DynamicBivariateCopulas/", "Tables")
review_checkpoint_path <- paste0(
  "06_Checkpoints/06_DynamicBivariateCopulas/",
  "DynamicBivariateCopulaCheckpoint.rds"
)
review_completion_path <- paste0(
  "07_Logs/",
  "06_DynamicBivariateCopulas_Completed.csv"
)

stopifnot(file.exists(review_checkpoint_path), file.exists(review_completion_path))

review_md5_before <- unname(tools::md5sum(review_checkpoint_path))
review_completion <- read.csv(review_completion_path)
stopifnot(
  isTRUE(review_completion$Completed),
  identical(as.character(review_completion$CheckpointMD5), review_md5_before)
)

if (!exists("checkpoint")) {
  checkpoint <- readRDS(review_checkpoint_path)
}
stopifnot(
  isTRUE(checkpoint$EstimationCompleted),
  isTRUE(checkpoint$NumericalValidationCompleted),
  nrow(checkpoint$DynamicResults) == 4800L,
  all(checkpoint$DynamicResults$Valid),
  nrow(checkpoint$PrimarySelections) == 120L,
  nrow(checkpoint$AllSelections) == 2160L
)

dynamic_results <- checkpoint$DynamicResults
selections <- checkpoint$AllSelections
primary <- checkpoint$PrimarySelections
path_summary <- checkpoint$SelectedPathSummary
stability <- checkpoint$FilterStability
relaxed_comparison <- checkpoint$RelaxedComparison
selected_paths <- checkpoint$SelectedPaths

write_review <- function(x, nm) {
  write.csv(x, file.path(tab, paste0(nm, ".csv")), row.names = FALSE)
}

################################################################################
# 13.2 Selections by Market Pair and Delivery Hour
################################################################################

primary_type_review <- as.data.frame(table(Pair = primary$Pair, Type = primary$Type))
names(primary_type_review)[3] <- "Count"
primary_type_review$Share <- primary_type_review$Count / 24
print(primary_type_review, row.names = FALSE)

hour_type_review <- as.data.frame(table(PH = primary$PH, Type = primary$Type))
names(hour_type_review)[3] <- "Count"
hour_type_review$Share <- hour_type_review$Count / 5
print(table(primary$PH, primary$Type))

write_review(primary_type_review, "18_PrimaryTypeByMarketPair")
write_review(hour_type_review, "19_PrimaryTypeByDeliveryHour")

################################################################################
# 13.3 Selected Copula Families
################################################################################

cat("\nSelected GAS copulas by market pair:\n")
primary_gas <- subset(primary, Type == "GAS")
print(table(primary_gas$Pair, primary_gas$Family))

primary_family_review <- as.data.frame(
  table(Family = primary$Family, Type = primary$Type)
)
names(primary_family_review)[3] <- "Count"
write_review(primary_family_review, "20_PrimaryFamilyReview")

################################################################################
# 13.4 BIC Gains over Static Copulas
################################################################################

static_review <- subset(selections, Framework == "BIC" & Route == "StaticBIC")
static_review <- static_review[
  match(primary$PairID, static_review$PairID), ,
  drop = FALSE
]
stopifnot(identical(as.character(primary$PairID), as.character(static_review$PairID)))

bic_improvement <- data.frame(
  PairID = primary$PairID,
  Pair = primary$Pair,
  PH = primary$PH,
  FinalType = primary$Type,
  FinalFamily = primary$Family,
  StaticFamily = static_review$Family,
  FinalBIC = primary$BIC,
  StaticBIC = static_review$BIC,
  BICImprovement = static_review$BIC - primary$BIC
)
stopifnot(all(bic_improvement$BICImprovement >= -1e-8))

cat("\nBIC improvement across all pair-hours:\n")
print(summary(bic_improvement$BICImprovement))
cat("\nBIC improvement among GAS-selected pair-hours:\n")
print(summary(bic_improvement$BICImprovement[bic_improvement$FinalType == "GAS"]))

cat("\nGAS selections with BIC improvement below 2:\n")
print(sum(bic_improvement$FinalType == "GAS" & bic_improvement$BICImprovement < 2))
cat("\nGAS selections with BIC improvement above 10:\n")
print(sum(bic_improvement$FinalType == "GAS" & bic_improvement$BICImprovement > 10))

cat("\nLargest BIC improvements:\n")
print(
  head(
    bic_improvement[order(bic_improvement$BICImprovement, decreasing = TRUE), ],
    10
  ),
  row.names = FALSE
)

write_review(bic_improvement, "21_PrimaryBICImprovement")

################################################################################
# 13.5 GAS Coefficients and Persistence
################################################################################

primary_gas_results <- dynamic_results[
  match(primary_gas$ModelID, dynamic_results$ModelID), ,
  drop = FALSE
]
stopifnot(
  nrow(primary_gas_results) == nrow(primary_gas),
  !anyNA(primary_gas_results$ModelID),
  all(primary_gas_results$Valid)
)

cat("\nMu estimates:\n")
print(summary(primary_gas_results$Mu))
cat("\nAlpha estimates:\n")
print(summary(primary_gas_results$Alpha))
cat("\nBeta estimates:\n")
print(summary(primary_gas_results$Beta))
cat("\nStudent-t copula degrees of freedom:\n")
print(summary(primary_gas_results$Par2[primary_gas_results$FamilyCode == 2L]))

# Holding subsequent scores fixed, beta^k is the fraction of a state
# deviation remaining after k days. This describes the AR term only.
primary_gas_results$ARHalfLife <- ifelse(
  primary_gas_results$Beta > 0 & primary_gas_results$Beta < 1,
  log(0.5) / log(primary_gas_results$Beta),
  NA_real_
)

cat("\nLatent autoregressive half-life in days:\n")
print(summary(primary_gas_results$ARHalfLife))
write_review(primary_gas_results, "22_SelectedGASParameters")

################################################################################
# 13.6 Parameter Estimates near a Bound
################################################################################

boundary_review <- data.frame(
  Models = nrow(primary_gas_results),
  MuBoundary = sum(primary_gas_results$MuBoundary),
  AlphaBoundary = sum(primary_gas_results$AlphaBoundary),
  BetaBoundary = sum(primary_gas_results$BetaBoundary),
  Par2Boundary = sum(primary_gas_results$Par2Boundary),
  AnyBoundary = sum(primary_gas_results$AnyBoundary),
  AlphaZero = sum(primary_gas_results$AlphaZero),
  EffectiveDynamics = sum(primary_gas_results$EffectiveDynamics),
  AnySaturation = sum(primary_gas_results$SaturationCount > 0),
  MaximumAbsoluteState = max(primary_gas_results$MaxAbsState)
)
print(boundary_review, row.names = FALSE)

selected_boundary_models <- subset(primary_gas_results, AnyBoundary)
cat("\nSelected GAS boundary models:\n")
print(
  selected_boundary_models[
    c(
      "ModelID",
      "Mu",
      "Alpha",
      "Beta",
      "Par2",
      "MuBoundary",
      "AlphaBoundary",
      "BetaBoundary",
      "Par2Boundary",
      "SaturationCount"
    )
  ],
  row.names = FALSE
)

all_boundary_review <- aggregate(
  cbind(
    MuBoundary,
    AlphaBoundary,
    BetaBoundary,
    Par2Boundary,
    AnyBoundary,
    AlphaZero,
    EffectiveDynamics
  ) ~ Framework + Regime + Family,
  data = dynamic_results,
  FUN = sum
)

write_review(boundary_review, "23_SelectedGASBoundarySummary")
write_review(selected_boundary_models, "24_SelectedGASBoundaryModels")
write_review(all_boundary_review, "25_AllGASBoundaryReview")

################################################################################
# 13.7 Variation in Rank and Tail Dependence
################################################################################

primary_path_review <- path_summary[
  match(primary_gas$ModelID, path_summary$ModelID), ,
  drop = FALSE
]
stopifnot(!anyNA(primary_path_review$ModelID))

primary_path_review$Pair <- primary_gas$Pair
primary_path_review$PH <- primary_gas$PH
primary_path_review$TauRange <-
  primary_path_review$MaxTau - primary_path_review$MinTau
primary_path_review$MeanTailAsymmetry <-
  primary_path_review$MeanLambdaUU - primary_path_review$MeanLambdaLL

cat("\nStandard deviation of conditional Kendall's tau:\n")
print(summary(primary_path_review$SDTau))
cat("\nRange of conditional Kendall's tau:\n")
print(summary(primary_path_review$TauRange))

cat("\nDynamic dependence by market pair:\n")
dynamic_dependence_review <- aggregate(
  cbind(
    MeanTau,
    SDTau,
    TauRange,
    MeanLambdaLL,
    MeanLambdaUU,
    MeanLambdaLU,
    MeanLambdaUL,
    MeanTailAsymmetry
  ) ~ Pair,
  data = primary_path_review,
  FUN = mean
)
print(dynamic_dependence_review, row.names = FALSE)

cat("\nLargest variations in conditional Kendall's tau:\n")
print(
  head(
    primary_path_review[
      order(primary_path_review$SDTau, decreasing = TRUE),
      c("ModelID", "Family", "MeanTau", "SDTau", "MinTau", "MaxTau", "TauRange")
    ],
    10
  ),
  row.names = FALSE
)

write_review(primary_path_review, "26_PrimaryDynamicDependenceReview")
write_review(dynamic_dependence_review, "27_DynamicDependenceByMarketPair")

################################################################################
# 13.8 Local Contraction and Initial State Sensitivity
################################################################################

primary_stability <- stability[
  match(primary_gas$ModelID, stability$ModelID), ,
  drop = FALSE
]
stopifnot(
  nrow(primary_stability) == nrow(primary_gas),
  !anyNA(primary_stability$ModelID)
)

primary_stability$LocalContraction <-
  primary_stability$LocalDerivativeAvailable &
  primary_stability$MeanLogAbsDerivative < 0
primary_stability$TerminalSensitivity <-
  primary_stability$TerminalStateDifference > 0.01

stability_review <- data.frame(
  Models = nrow(primary_stability),
  DerivativeAvailable = sum(primary_stability$LocalDerivativeAvailable),
  LocalContraction = sum(primary_stability$LocalContraction, na.rm = TRUE),
  NonnegativeLocalContractionMeasure = sum(
    primary_stability$MeanLogAbsDerivative >= 0,
    na.rm = TRUE
  ),
  BothAlternativeInitializationsValid = sum(
    primary_stability$BothAlternativeInitializationsValid
  ),
  TerminalSensitivityAbove001 = sum(
    primary_stability$TerminalSensitivity,
    na.rm = TRUE
  ),
  TerminalSensitivityUnavailable = sum(
    is.na(primary_stability$TerminalStateDifference)
  ),
  SaturatedModels = sum(primary_stability$SaturationCount > 0)
)
print(stability_review, row.names = FALSE)

cat("\nEmpirical mean log absolute derivative:\n")
print(summary(primary_stability$MeanLogAbsDerivative))
cat("\nTerminal state initialization sensitivity:\n")
print(summary(primary_stability$TerminalStateDifference))

stability_flags <- subset(
  primary_stability,
  !LocalDerivativeAvailable |
    !BothAlternativeInitializationsValid |
    (!is.na(MeanLogAbsDerivative) & MeanLogAbsDerivative >= 0) |
    (!is.na(TerminalStateDifference) & TerminalStateDifference > 0.01) |
    SaturationCount > 0
)
cat("\nPrimary GAS models requiring stability review:\n")
print(stability_flags, row.names = FALSE)

write_review(primary_stability, "28_PrimaryGASStabilityReview")
write_review(stability_review, "29_PrimaryGASStabilitySummary")
write_review(stability_flags, "30_PrimaryGASStabilityFlags")

################################################################################
# 13.9 Wider GAS Parameter Bounds
################################################################################

cat("\nRelaxed likelihood improvement:\n")
print(summary(relaxed_comparison$Gain))
cat("\nLikelihood improvement above 0.01:\n")
print(sum(relaxed_comparison$Gain > 0.01))
cat("\nLikelihood improvement above 1:\n")
print(sum(relaxed_comparison$Gain > 1))
cat("\nLikelihood improvement above 5:\n")
print(sum(relaxed_comparison$Gain > 5))

relaxed_selected <- subset(selections, Framework == "BIC" & Route == "RelaxedBIC")
relaxed_selected <- relaxed_selected[
  match(primary$PairID, relaxed_selected$PairID), ,
  drop = FALSE
]
stopifnot(
  identical(as.character(primary$PairID), as.character(relaxed_selected$PairID))
)

relaxed_selection_review <- data.frame(
  PairID = primary$PairID,
  Pair = primary$Pair,
  PH = primary$PH,
  BaselineType = primary$Type,
  RelaxedType = relaxed_selected$Type,
  BaselineFamily = primary$Family,
  RelaxedFamily = relaxed_selected$Family,
  SameType = primary$Type == relaxed_selected$Type,
  SameFamily = primary$FamilyCode == relaxed_selected$FamilyCode,
  BaselineBIC = primary$BIC,
  RelaxedBIC = relaxed_selected$BIC,
  BICImprovement = primary$BIC - relaxed_selected$BIC
)

cat("\nBaseline versus relaxed model selection:\n")
print(
  table(relaxed_selection_review$BaselineType, relaxed_selection_review$RelaxedType)
)
cat("\nIdentical copula family selections:\n")
print(sum(relaxed_selection_review$SameFamily))
cat("\nBIC improvement from relaxed restrictions:\n")
print(summary(relaxed_selection_review$BICImprovement))

write_review(relaxed_selection_review, "31_RelaxedSelectionReview")

################################################################################
# 13.10 BIC- and AIC-Selected Margins
################################################################################

aic_marginal_selected <- subset(selections, Framework == "AIC" & Route == "FinalBIC")
aic_marginal_selected <- aic_marginal_selected[
  match(primary$PairID, aic_marginal_selected$PairID), ,
  drop = FALSE
]
stopifnot(
  identical(as.character(primary$PairID), as.character(aic_marginal_selected$PairID))
)

marginal_review <- data.frame(
  PairID = primary$PairID,
  Pair = primary$Pair,
  PH = primary$PH,
  BICMarginalType = primary$Type,
  AICMarginalType = aic_marginal_selected$Type,
  BICMarginalFamily = primary$Family,
  AICMarginalFamily = aic_marginal_selected$Family,
  SameType = primary$Type == aic_marginal_selected$Type,
  SameFamily = primary$FamilyCode == aic_marginal_selected$FamilyCode
)
marginal_review$SameTypeAndFamily <-
  marginal_review$SameType & marginal_review$SameFamily

cat("\nStatic and GAS selection across marginal frameworks:\n")
print(table(marginal_review$BICMarginalType, marginal_review$AICMarginalType))
cat("\nIdentical dependence model types:\n")
print(sum(marginal_review$SameType))
cat("\nIdentical copula families:\n")
print(sum(marginal_review$SameFamily))
cat("\nIdentical dependence types and families:\n")
print(sum(marginal_review$SameTypeAndFamily))

write_review(marginal_review, "32_DynamicMarginalSensitivity")

################################################################################
# 13.11 Excluding BB1 and Its Rotations from Both Model Classes
################################################################################

core_selected <- subset(selections, Framework == "BIC" & Route == "CoreBIC")
core_selected <- core_selected[
  match(primary$PairID, core_selected$PairID), ,
  drop = FALSE
]
stopifnot(identical(as.character(primary$PairID), as.character(core_selected$PairID)))

core_review <- data.frame(
  PairID = primary$PairID,
  Pair = primary$Pair,
  PH = primary$PH,
  FullType = primary$Type,
  CoreType = core_selected$Type,
  FullFamily = primary$Family,
  CoreFamily = core_selected$Family,
  SameType = primary$Type == core_selected$Type,
  SameFamily = primary$FamilyCode == core_selected$FamilyCode,
  BICCostOfExcludingBB1 = core_selected$BIC - primary$BIC
)
stopifnot(all(core_review$BICCostOfExcludingBB1 >= -1e-8))

cat("\nFull versus core static and dynamic selections:\n")
print(table(core_review$FullType, core_review$CoreType))
cat("\nIdentical family selections:\n")
print(sum(core_review$SameFamily))
cat("\nBIC cost of excluding BB1:\n")
print(summary(core_review$BICCostOfExcludingBB1))

write_review(core_review, "33_CoreDynamicUniverseReview")

################################################################################
# 13.12 BIC and AIC Selection with Common Margins
################################################################################

aic_dependence <- subset(selections, Framework == "BIC" & Route == "FinalAIC")
aic_dependence <- aic_dependence[
  match(primary$PairID, aic_dependence$PairID), ,
  drop = FALSE
]
stopifnot(
  identical(as.character(primary$PairID), as.character(aic_dependence$PairID))
)

criterion_review <- data.frame(
  PairID = primary$PairID,
  Pair = primary$Pair,
  PH = primary$PH,
  BICType = primary$Type,
  AICType = aic_dependence$Type,
  BICFamily = primary$Family,
  AICFamily = aic_dependence$Family,
  SameType = primary$Type == aic_dependence$Type,
  SameFamily = primary$FamilyCode == aic_dependence$FamilyCode
)

cat("\nDependence selection under BIC and AIC:\n")
print(table(criterion_review$BICType, criterion_review$AICType))
cat("\nNumber of GAS selections under AIC:\n")
print(sum(aic_dependence$Type == "GAS"))

write_review(criterion_review, "34_DependenceCriterionSensitivity")

################################################################################
# 13.13 Difference between the Two Best BIC Values
################################################################################

cat("\nPrimary BIC selection gaps:\n")
print(summary(primary$CriterionGap))
cat("\nPrimary BIC gaps below 2:\n")
print(sum(primary$CriterionGap < 2))
cat("\nPrimary BIC gaps below 6:\n")
print(sum(primary$CriterionGap < 6))
cat("\nPrimary BIC gaps above 10:\n")
print(sum(primary$CriterionGap > 10))

cat("\nBIC selection gaps by dependence model type:\n")
print(tapply(primary$CriterionGap, primary$Type, summary))

selection_uncertainty <- primary[
  c("PairID", "Pair", "PH", "Type", "Family", "BIC", "CriterionGap")
]
write_review(selection_uncertainty, "35_DynamicSelectionUncertainty")

################################################################################
# 13.14 Review Summary and Checkpoint Integrity
################################################################################

review_md5_after <- unname(tools::md5sum(review_checkpoint_path))
stopifnot(
  identical(review_md5_before, review_md5_after),
  nrow(dynamic_results) == 4800L,
  all(dynamic_results$Valid),
  nrow(primary) == 120L,
  nrow(primary_gas) == sum(primary$Type == "GAS")
)

supplementary_summary <- data.frame(
  ValidCandidates = sum(dynamic_results$Valid),
  PrimaryStatic = sum(primary$Type == "Static"),
  PrimaryGAS = sum(primary$Type == "GAS"),
  SelectedGASBoundary = sum(primary_gas_results$AnyBoundary),
  SelectedGASSaturation = sum(primary_gas_results$SaturationCount > 0),
  SelectedGASLocalContraction = sum(primary_stability$LocalContraction, na.rm = TRUE),
  SelectedGASDerivativeAvailable = sum(primary_stability$LocalDerivativeAvailable),
  SelectedGASStabilityFlags = nrow(stability_flags),
  RelaxedGASSelections = sum(relaxed_selected$Type == "GAS"),
  AICMarginalGASSelections = sum(aic_marginal_selected$Type == "GAS"),
  AICDependenceGASSelections = sum(aic_dependence$Type == "GAS"),
  CoreGASSelections = sum(core_selected$Type == "GAS"),
  SameMarginalTypeAndFamily = sum(marginal_review$SameTypeAndFamily),
  PrimaryBICGapBelow2 = sum(primary$CriterionGap < 2),
  AdditionalEstimations = 0L,
  EstimationCheckpointChanged = FALSE,
  RuntimeSeconds = as.numeric(difftime(Sys.time(), review_started, units = "secs"))
)
write_review(supplementary_summary, "36_SupplementaryDynamicSummary")

print(supplementary_summary, row.names = FALSE)

cat("\nScript 06 complete. Proceed to Script 07.\n")
