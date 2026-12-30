################################################################################
# 02 MARGINAL MODELS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Estimate the conditional distribution of day-ahead prices for each
# bidding zone and delivery hour. Select the admissible ARMAX-GARCH
# specification with the lowest BIC and record the AIC for comparison.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026. We apply the estimation sample
# scaling to these observations and keep them for later forecasts.
#
# Empirical resolution:
# Six bidding zones (DK1, DK2, DE, BE, NL and FR) and 24 delivery hours
# give 144 daily price series. Each series has 731 estimation dates.
#
# Model selection:
# The grid combines 16 ARMA orders, four symmetric GARCH orders, three
# innovation distributions and five regressor sets. This gives up to
# 960 specifications per series. Script 03 checks the selected fits
# and constructs the probability integral transforms.
#
# Inputs:
# 02_ProcessedData/electricity_data.rds
# 02_ProcessedData/spreads_clean.rds (checksum only)
# 07_Logs/00_DataPrep_Completed.csv
#
# Outputs:
# 04_Results/02_MarginalModels/Windows_2027_fixed_seed/
# 06_Checkpoints/02_MarginalModels/Windows_2027_fixed_seed/
# 07_Logs/02_MarginalWorkers.txt
# 07_Logs/02_MarginalModels_Completed.csv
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
# 1.2 Packages
################################################################################

library(tidyverse)
library(rugarch)
library(urca)

################################################################################
# 1.3 Project Folders
################################################################################

path_processed <- "02_ProcessedData"
path_results <- file.path("04_Results", "02_MarginalModels")
path_tables <- file.path(path_results, "Tables")
path_figures <- file.path(path_results, "Figures")

dir.create(path_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(path_figures, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(file.path(path_processed, "electricity_data.rds")))

################################################################################
# 1.4 Bidding Zones and Delivery Dates
################################################################################

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
hours <- 1:24
n_models <- length(zones) * length(hours)

is_start <- as.Date("2024-01-01")
is_end <- as.Date("2025-12-31")
oos_start <- as.Date("2026-01-01")

# The candidate orders are specified separately in Section 2.
max_lag <- 7L
pit_eps <- 1e-8
set.seed(123)
start_time <- Sys.time()


################################################################################
# 2. CANDIDATE MODELS
################################################################################

################################################################################
# 2.1 Conditional Mean
################################################################################

max_p <- 3
max_q <- 3

mean_candidates <- expand.grid(p = 0:max_p, q = 0:max_q, KEEP.OUT.ATTRS = FALSE)

mean_candidates <- mean_candidates[
  order(mean_candidates$p + mean_candidates$q, mean_candidates$p, mean_candidates$q),
]
rownames(mean_candidates) <- NULL

mean_candidates$Model <- paste0(
  "ARMAX(", mean_candidates$p, ",", mean_candidates$q, ")"
)
mean_candidates$DynamicParameters <- mean_candidates$p + mean_candidates$q

################################################################################
# 2.2 Conditional Variance
################################################################################

# P counts ARCH terms and Q counts lagged conditional variances in rugarch.
max_P <- 2
max_Q <- 2

variance_candidates <- expand.grid(P = 1:max_P, Q = 1:max_Q, KEEP.OUT.ATTRS = FALSE)

variance_candidates <- variance_candidates[
  order(
    variance_candidates$P + variance_candidates$Q,
    variance_candidates$P,
    variance_candidates$Q
  ),
]
rownames(variance_candidates) <- NULL

variance_candidates$Model <- paste0(
  "GARCH(",
  variance_candidates$P,
  ",",
  variance_candidates$Q,
  ")"
)
variance_candidates$VarianceParameters <-
  1 + variance_candidates$P + variance_candidates$Q

################################################################################
# 2.3 Innovation Distributions
################################################################################

distribution_candidates <- data.frame(
  Distribution = c("norm", "std", "sstd"),
  Description = c(
    "Gaussian",
    "Standardized Student-t",
    "Standardized Skewed Student-t"
  ),
  ShapeParameters = c(0L, 1L, 2L),
  stringsAsFactors = FALSE
)

################################################################################
# 2.4 Estimation and Admissibility
################################################################################

selection_criterion <- "BIC"
estimation_method <- "ML"

estimation_solver <- "hybrid"
fallback_solver   <- "nlminb"
solver_control <- list(trace = 0)

fit_control <- list(
  stationarity = 1,
  fixed.se     = 0,
  scale        = 0,
  rec.init     = "all"
)

require_convergence    <- TRUE
require_stationarity   <- TRUE
require_invertibility  <- TRUE
require_common_sample  <- TRUE
numerical_tolerance <- 1e-6

set.seed(2027)

################################################################################
# 2.5 ARMAX-GARCH Specifications
################################################################################

model_grid <- expand.grid(
  p = sort(unique(mean_candidates$p)),
  q = sort(unique(mean_candidates$q)),
  P = sort(unique(variance_candidates$P)),
  Q = sort(unique(variance_candidates$Q)),
  Distribution = distribution_candidates$Distribution,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

model_grid$MeanModel <- paste0("ARMAX(", model_grid$p, ",", model_grid$q, ")")
model_grid$VarianceModel <- paste0("GARCH(", model_grid$P, ",", model_grid$Q, ")")
model_grid$ModelID <- paste0(
  model_grid$MeanModel, "-",
  model_grid$VarianceModel, "-",
  model_grid$Distribution
)

model_grid <- model_grid[
  order(
    model_grid$p + model_grid$q,
    model_grid$P + model_grid$Q,
    model_grid$p,
    model_grid$q,
    model_grid$P,
    model_grid$Q,
    match(model_grid$Distribution, distribution_candidates$Distribution)
  ),
]
rownames(model_grid) <- NULL

expected_models <- nrow(mean_candidates) *
  nrow(variance_candidates) * nrow(distribution_candidates)
stopifnot(nrow(model_grid) == expected_models, !anyDuplicated(model_grid$ModelID))

################################################################################
# 2.6 Calendar Controls and Fundamental Forecasts
################################################################################

calendar_terms <- c(
  paste0("DOW", 2:7),
  "AnnualSin",
  "AnnualCos",
  "PostFlowBased",
  "Post15min"
)

# NoX includes an intercept. The other sets include calendar and market controls.
mean_regressor_sets <- list(
  NoX = character(0),
  Calendar = calendar_terms,
  Calendar_RL = c(calendar_terms, "RL"),
  Calendar_Fundamentals = c(calendar_terms, "Load", "Wind", "Solar"),
  Calendar_RL2 = c(calendar_terms, "RL", "RL2")
)

regressor_summary <- data.frame(
  Xset = names(mean_regressor_sets),
  NumberOfRegressors = lengths(mean_regressor_sets),
  Regressors = vapply(
    mean_regressor_sets,
    function(x) paste(x, collapse = ", "),
    character(1)
  )
)
rownames(regressor_summary) <- NULL

model_grid_full <- do.call(
  rbind,
  lapply(names(mean_regressor_sets), function(xset) {
    grid <- model_grid
    grid$Xset <- xset
    grid$NumberOfRegressors <- length(mean_regressor_sets[[xset]])
    grid$ModelID <- paste0(grid$ModelID, "-", xset)
    return(grid)
  })
)
rownames(model_grid_full) <- NULL

stopifnot(
  nrow(model_grid_full) ==
    nrow(model_grid) * length(mean_regressor_sets),
  !anyDuplicated(model_grid_full$ModelID)
)

cat("\nNumber of regressor specifications:", length(mean_regressor_sets), "\n")
cat(
  "Total candidate models per market and delivery hour:",
  nrow(model_grid_full),
  "\n"
)


################################################################################
# 3. DATA AND SAMPLE CHECKS
################################################################################

################################################################################
# 3.1 Inputs from Script 00
################################################################################

data_file <- file.path(path_processed, "electricity_data.rds")
if (!file.exists(data_file)) {
  stop("Processed data file not found. Run 00_DataPreparation.R first.")
}

completion_path <- file.path("07_Logs", "02_MarginalModels_Completed.csv")
if (file.exists(completion_path)) unlink(completion_path)

# Check that both processed files come from the same run of Script 00.
input_files <- file.path(path_processed, c("electricity_data.rds", "spreads_clean.rds"))
input_record <- read.csv(
  file.path("07_Logs", "00_DataPrep_Completed.csv"),
  stringsAsFactors = FALSE
)

# The recorded bidding deadline is noon in Copenhagen on the day before delivery.
stopifnot(
  all(file.exists(input_files)),
  nrow(input_record) == 2L,
  setequal(input_record$File, basename(input_files)),
  all(input_record$Completed),
  all(input_record$ForecastCutoff == "12:00:00"),
  identical(
    unname(tools::md5sum(input_files)),
    input_record$MD5[match(basename(input_files), input_record$File)]
  )
)
input_md5 <- unname(tools::md5sum(input_files))

electricity_data <- readRDS(data_file)
if (!is.data.frame(electricity_data)) {
  stop("The processed dataset must be a data frame.")
}

################################################################################
# 3.2 Prices, Forecasts and Delivery Hours
################################################################################

required_zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
fundamental_columns <- unlist(
  lapply(required_zones, function(zone) {
    paste0(zone, c("_Load", "_Wind", "_Solar", "_RL"))
  }),
  use.names = FALSE
)

required_columns <- c(
  "Date",
  "PH",
  "DSTAdjusted",
  "Sample",
  "PostFlowBased",
  "Post15min",
  required_zones,
  fundamental_columns
)
missing_columns <- setdiff(required_columns, names(electricity_data))

if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}
if (!inherits(electricity_data$Date, "Date")) {
  stop("Date must have class Date. Check 00_DataPreparation.R.")
}

# Allow delivery hours recorded as 1 to 24 or PH01 to PH24.
ph <- trimws(as.character(electricity_data$PH))
ph <- sub("^PH", "", ph, ignore.case = TRUE)
if (anyNA(ph) || any(!grepl("^[0-9]+$", ph))) {
  stop("Invalid power hour format.")
}
electricity_data$PH <- as.integer(ph)

if (anyNA(electricity_data$Date)) {
  stop("Missing delivery dates detected.")
}
if (anyNA(electricity_data$PH) || !all(electricity_data$PH %in% 1:24)) {
  stop("Power hours must be between 1 and 24.")
}

electricity_data <- electricity_data[
  order(electricity_data$Date, electricity_data$PH),
]
rownames(electricity_data) <- NULL
if (anyDuplicated(electricity_data[c("Date", "PH")]) > 0) {
  stop("Duplicate delivery date-hour observations detected.")
}

numeric_columns <- c(required_zones, fundamental_columns)
non_numeric_columns <- numeric_columns[
  !vapply(electricity_data[numeric_columns], is.numeric, logical(1))
]
if (length(non_numeric_columns) > 0) {
  stop("Non-numeric input variables: ", paste(non_numeric_columns, collapse = ", "))
}

################################################################################
# 3.3 Estimation and Evaluation Samples
################################################################################

# Only the 2024 and 2025 observations enter the likelihood.
data_is <- subset(
  electricity_data,
  Date >= as.Date("2024-01-01") & Date <= as.Date("2025-12-31")
)
data_oos <- subset(
  electricity_data,
  Date >= as.Date("2026-01-01") & Date < as.Date("2027-01-01")
)

if (nrow(data_is) == 0L) {
  stop("No in-sample observations available.")
}
expected_dates <- seq(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")
expected_is_rows <- length(expected_dates) * 24L

if (nrow(data_is) != expected_is_rows) {
  stop(
    "Incomplete in-sample date-hour grid. Expected ",
    expected_is_rows,
    " rows but found ",
    nrow(data_is),
    ". Check 00_DataPreparation.R."
  )
}

missing_values <- data.frame(
  Variable = numeric_columns,
  Missing = vapply(
    data_is[numeric_columns],
    function(x) sum(!is.finite(x)),
    integer(1)
  )
)
missing_values <- missing_values[missing_values$Missing > 0, ]

if (nrow(missing_values) > 0) {
  print(missing_values)
  warning("Missing or non-finite in-sample observations detected.")
} else {
  cat("\nNo missing in-sample price or fundamental values.\n")
}

cat("\nIn-sample observations:", nrow(data_is), "\n")
cat("In-sample delivery days:", length(unique(data_is$Date)), "\n")
cat("In-sample start:", as.character(min(data_is$Date)), "\n")
cat("In-sample end:", as.character(max(data_is$Date)), "\n")
cat("\nOut-of-sample observations:", nrow(data_oos), "\n")
cat("Out-of-sample delivery days:", length(unique(data_oos$Date)), "\n")
if (nrow(data_oos) > 0L) {
  cat("OOS start:", as.character(min(data_oos$Date)), "\n")
  cat("OOS end:", as.character(max(data_oos$Date)), "\n")
}


################################################################################
# 4. HOURLY PRICE SERIES
################################################################################

################################################################################
# 4.1 Calendar Variables
################################################################################

prepare_calendar_variables <- function(data) {
  # Monday is the reference day for the six weekday indicators.
  data$DayOfWeek <- as.integer(format(data$Date, "%u"))
  for (d in 2:7) {
    data[[paste0("DOW", d)]] <- as.integer(data$DayOfWeek == d)
  }

  data$AnnualSin <- sin(2 * pi * as.numeric(data$Date) / 365.25)
  data$AnnualCos <- cos(2 * pi * as.numeric(data$Date) / 365.25)

  structural_variables <- c("PostFlowBased", "Post15min")
  for (variable in structural_variables) {
    if (anyNA(data[[variable]]) || !all(data[[variable]] %in% c(0, 1))) {
      stop("Invalid structural dummy variable: ", variable)
    }
    data[[variable]] <- as.integer(
      as.character(
        if (is.logical(data[[variable]])) {
          as.integer(data[[variable]])
        } else {
          data[[variable]]
        }
      )
    )
  }
  return(data)
}

data_is <- prepare_calendar_variables(data_is)
data_oos <- prepare_calendar_variables(data_oos)

################################################################################
# 4.2 Prices and Forecasts by Bidding Zone
################################################################################

prepare_market_data <- function(data, zone) {
  if (!zone %in% required_zones) {
    stop("Unknown electricity market: ", zone)
  }

  market_data <- data.frame(
    Date        = data$Date,
    PH          = data$PH,
    Zone        = rep(zone, nrow(data)),
    Price       = data[[zone]],
    Load        = data[[paste0(zone, "_Load")]],
    Wind        = data[[paste0(zone, "_Wind")]],
    Solar       = data[[paste0(zone, "_Solar")]],
    RL          = data[[paste0(zone, "_RL")]],
    DSTAdjusted = data$DSTAdjusted
  )

  # The scaling step below recomputes this term after standardising RL.
  market_data$RL2 <- market_data$RL^2

  market_data <- cbind(market_data, as.data.frame(data[calendar_terms]))

  market_data <- market_data[order(market_data$Date, market_data$PH), ]
  rownames(market_data) <- NULL
  return(market_data)
}

# Check variable construction on the first bidding zone.
example_market_data <- prepare_market_data(data = data_is, zone = "DK1")

rm(example_market_data)

################################################################################
# 4.3 Separate Series for Each Delivery Hour
################################################################################

series_grid <- expand.grid(
  Zone = zones,
  PH = hours,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
series_grid$SeriesID <- sprintf("%s_PH%02d", series_grid$Zone, series_grid$PH)

stopifnot(
  all(series_grid$Zone %in% required_zones),
  all(series_grid$PH %in% 1:24),
  !anyDuplicated(series_grid$SeriesID)
)

market_data_is <- setNames(
  lapply(zones, function(zone) {
    prepare_market_data(data_is, zone)
  }),
  zones
)
market_data_oos <- setNames(
  lapply(zones, function(zone) {
    prepare_market_data(data_oos, zone)
  }),
  zones
)

market_hour_data <- setNames(vector("list", nrow(series_grid)), series_grid$SeriesID)

# A lag of one day always refers to the same delivery hour.
for (i in seq_len(nrow(series_grid))) {
  zone <- series_grid$Zone[i]
  ph <- series_grid$PH[i]
  series_id <- series_grid$SeriesID[i]

  series_is <- market_data_is[[zone]][market_data_is[[zone]]$PH == ph, ]
  series_oos <- market_data_oos[[zone]][market_data_oos[[zone]]$PH == ph, ]

  series_is <- series_is[order(series_is$Date), ]
  series_oos <- series_oos[order(series_oos$Date), ]
  rownames(series_is) <- NULL
  rownames(series_oos) <- NULL

  if (
    nrow(series_is) != length(expected_dates) ||
    !isTRUE(all(series_is$Date == expected_dates))
  ) {
    stop("Incomplete in-sample delivery dates for ", series_id)
  }

  market_hour_data[[series_id]] <- list(
    Zone = zone,
    PH = ph,
    InSample = series_is,
    OutOfSample = series_oos
  )
}

series_summary <- data.frame(
  SeriesID = series_grid$SeriesID,
  Zone = series_grid$Zone,
  PH = series_grid$PH,
  N_IS = vapply(market_hour_data, function(x) nrow(x$InSample), integer(1)),
  N_OOS = vapply(market_hour_data, function(x) nrow(x$OutOfSample), integer(1)),
  Missing_IS_Prices = vapply(
    market_hour_data,
    function(x) sum(!is.finite(x$InSample$Price)),
    integer(1)
  )
)
rownames(series_summary) <- NULL

cat("\nNumber of individual market-hour time series:", length(market_hour_data), "\n")
cat("Total in-sample price observations:", sum(series_summary$N_IS), "\n")
cat("Total out-of-sample price observations:", sum(series_summary$N_OOS), "\n")

################################################################################
# 4.4 Scaling and Regressor Checks
################################################################################

continuous_regressors <- c("Load", "Wind", "Solar", "RL", "RL2")
all_regressors <- unique(unlist(mean_regressor_sets, use.names = FALSE))

standardize_series <- function(series, series_id) {
  train <- series$InSample
  test <- series$OutOfSample
  required_variables <- c("Price", setdiff(all_regressors, "RL2"))

  # All candidates for a given hour use the same estimation dates.
  missing_counts <- vapply(
    train[required_variables],
    function(x) sum(!is.finite(x)),
    integer(1)
  )
  if (any(missing_counts > 0)) {
    print(missing_counts[missing_counts > 0])
    stop("Missing in-sample observations detected for ", series_id)
  }

  scaling_parameters <- data.frame(
    Variable = continuous_regressors,
    Mean = NA_real_,
    SD = NA_real_,
    Constant = FALSE
  )
  constant_regressors <- character(0)

  for (j in seq_along(continuous_regressors)) {
    variable <- continuous_regressors[j]

    # Square standardised residual load, then standardise the square.
    if (variable == "RL2") {
      train$RL2 <- train$RL^2
      test$RL2 <- test$RL^2
    }

    # Use the same in-sample mean and standard deviation in both periods.
    x_mean <- mean(train[[variable]])
    x_sd <- sd(train[[variable]])
    scaling_parameters$Mean[j] <- x_mean
    scaling_parameters$SD[j] <- x_sd

    if (!is.finite(x_sd) || x_sd <= numerical_tolerance) {
      scaling_parameters$Constant[j] <- TRUE
      constant_regressors <- c(constant_regressors, variable)
      train[[variable]] <- rep(0, nrow(train))
      test[[variable]] <- rep(0, nrow(test))
    } else {
      train[[variable]] <- (train[[variable]] - x_mean) / x_sd
      test[[variable]] <- (test[[variable]] - x_mean) / x_sd
    }
  }

  for (variable in setdiff(all_regressors, continuous_regressors)) {
    if (length(unique(train[[variable]])) <= 1L) {
      constant_regressors <- c(constant_regressors, variable)
    }
  }
  constant_regressors <- unique(constant_regressors)

  admissible_regressor_sets <- lapply(
    mean_regressor_sets,
    function(x) setdiff(x, constant_regressors)
  )

  # Check the rank of the design matrix including the intercept.
  valid_regressor_sets <- vapply(
    admissible_regressor_sets,
    function(variables) {
      if (length(variables) == 0L) {
        return(TRUE)
      }
      X <- as.matrix(train[variables])
      X <- cbind(Intercept = 1, X)
      qr(X, tol = numerical_tolerance)$rank == ncol(X)
    },
    logical(1)
  )

  return(list(
    Zone = series$Zone,
    PH = series$PH,
    InSample = train,
    OutOfSample = test,
    ScalingParameters = scaling_parameters,
    ConstantRegressors = constant_regressors,
    RegressorSets = admissible_regressor_sets,
    ValidRegressorSets = valid_regressor_sets
  ))
}

standardized_market_hour_data <- setNames(
  lapply(names(market_hour_data), function(series_id) {
    standardize_series(series = market_hour_data[[series_id]], series_id = series_id)
  }),
  names(market_hour_data)
)

standardization_summary <- data.frame(
  SeriesID = names(standardized_market_hour_data),
  N_IS = vapply(
    standardized_market_hour_data,
    function(x) nrow(x$InSample),
    integer(1)
  ),
  N_OOS = vapply(
    standardized_market_hour_data,
    function(x) nrow(x$OutOfSample),
    integer(1)
  ),
  ConstantRegressors = vapply(
    standardized_market_hour_data,
    function(x) paste(x$ConstantRegressors, collapse = ", "),
    character(1)
  ),
  ValidRegressorSets = vapply(
    standardized_market_hour_data,
    function(x) sum(x$ValidRegressorSets),
    integer(1)
  )
)
rownames(standardization_summary) <- NULL

cat(
  "In-sample observations per series:",
  paste(unique(standardization_summary$N_IS), collapse = ", "),
  "\n"
)


################################################################################
# 5. CONDITIONAL MAXIMUM LIKELIHOOD
################################################################################

################################################################################
# 5.1 ARMAX-GARCH Specification
################################################################################

construct_model_spec <- function(candidate, series) {
  p <- as.integer(candidate$p)
  q <- as.integer(candidate$q)
  P <- as.integer(candidate$P)
  Q <- as.integer(candidate$Q)
  distribution <- as.character(candidate$Distribution)
  xset <- as.character(candidate$Xset)

  if (!xset %in% names(series$RegressorSets)) {
    stop("Unknown exogenous regressor specification: ", xset)
  }
  if (!isTRUE(series$ValidRegressorSets[[xset]])) {
    stop("Rank-deficient regressor specification: ", xset)
  }

  regressors <- series$RegressorSets[[xset]]
  if (length(regressors) == 0L) {
    X <- NULL
  } else {
    X <- as.matrix(series$InSample[regressors])
    storage.mode(X) <- "double"
  }

  spec <- rugarch::ugarchspec(
    variance.model = list(
      model = "sGARCH",
      garchOrder = c(P, Q),
      variance.targeting = FALSE
    ),
    mean.model = list(
      armaOrder = c(p, q),
      include.mean = TRUE,
      arfima = FALSE,
      archm = FALSE,
      external.regressors = X
    ),
    distribution.model = distribution
  )

  return(spec)
}

# Check the specification for one Student-t model without external regressors.
example_series_id <- names(standardized_market_hour_data)[1]
example_series <- standardized_market_hour_data[[example_series_id]]

example_candidate <- subset(
  model_grid_full,
  p == 1 & q == 1 & P == 1 & Q == 1 & Distribution == "std" & Xset == "NoX"
)
stopifnot(nrow(example_candidate) == 1L)

example_spec <- construct_model_spec(
  candidate = example_candidate,
  series = example_series
)

rm(example_series_id, example_series, example_candidate, example_spec)

################################################################################
# 5.2 Admissibility of Fitted Models
################################################################################

minimum_root_modulus <- function(polynomial) {
  roots <- polyroot(polynomial)
  return(min(c(Inf, Mod(roots))))
}

validate_model_fit <- function(fit, candidate, n) {
  if (!inherits(fit, "uGARCHfit")) {
    stop("Invalid fitted model object.")
  }

  convergence_code <- rugarch::convergence(fit)
  if (require_convergence && !isTRUE(convergence_code == 0L)) {
    stop("Optimization did not converge.")
  }

  parameters <- rugarch::coef(fit)
  loglik <- as.numeric(rugarch::likelihood(fit))
  if (length(parameters) == 0L || any(!is.finite(parameters))) {
    stop("Non-finite parameter estimates.")
  }
  if (length(loglik) != 1L || !is.finite(loglik)) {
    stop("Invalid log-likelihood.")
  }

  conditional_sigma <- as.numeric(rugarch::sigma(fit))
  if (any(!is.finite(conditional_sigma)) || any(conditional_sigma <= 0)) {
    stop("Invalid conditional standard deviations.")
  }

  # Reject a fit that drops observations from the common sample.
  if (require_common_sample && length(conditional_sigma) != n) {
    stop("Estimation sample size differs across candidates.")
  }

  standardized_residuals <- as.numeric(rugarch::residuals(fit, standardize = TRUE))
  if (length(standardized_residuals) != n ||
      any(!is.finite(standardized_residuals))) {
    stop("Invalid standardized residuals.")
  }

  # The AR and MA polynomials use opposite sign conventions.
  ar_parameters <- if (candidate$p > 0) {
    parameters[paste0("ar", seq_len(candidate$p))]
  } else {
    numeric(0)
  }
  ma_parameters <- if (candidate$q > 0) {
    parameters[paste0("ma", seq_len(candidate$q))]
  } else {
    numeric(0)
  }

  ar_root <- minimum_root_modulus(c(1, -ar_parameters))
  ma_root <- minimum_root_modulus(c(1, ma_parameters))
  if (require_stationarity && !isTRUE(ar_root > 1 + numerical_tolerance)) {
    stop("Autoregressive stationarity condition violated.")
  }
  if (require_invertibility && !isTRUE(ma_root > 1 + numerical_tolerance)) {
    stop("Moving-average invertibility condition violated.")
  }

  omega <- parameters["omega"]
  alpha <- parameters[paste0("alpha", seq_len(candidate$P))]
  beta <- parameters[paste0("beta", seq_len(candidate$Q))]
  if (!isTRUE(omega > 0) || !isTRUE(all(alpha >= 0)) || !isTRUE(all(beta >= 0))) {
    stop("GARCH positivity restrictions violated.")
  }

  # For symmetric GARCH, persistence is the sum of the ARCH and GARCH terms.
  persistence <- sum(alpha) + sum(beta)
  if (require_stationarity && !isTRUE(persistence < 1 - numerical_tolerance)) {
    stop("GARCH covariance stationarity condition violated.")
  }

  # The standardised Student distributions require a finite variance.
  if (candidate$Distribution %in% c("std", "sstd")) {
    if (!isTRUE(parameters["shape"] > 2)) {
      stop("Student-t degrees of freedom must exceed two.")
    }
  }
  if (candidate$Distribution == "sstd") {
    if (!isTRUE(parameters["skew"] > 0)) {
      stop("Invalid skewness parameter.")
    }
  }

  return(list(
    Parameters = parameters,
    LogLikelihood = loglik,
    K = length(parameters),
    N = n,
    Persistence = persistence,
    ARRoot = ar_root,
    MARoot = ma_root,
    Convergence = convergence_code
  ))
}

################################################################################
# 5.3 Estimation of a Single Candidate
################################################################################

estimate_model <- function(candidate, series) {
  start_time <- Sys.time()
  y <- series$InSample$Price

  result <- list(
    ModelID = as.character(candidate$ModelID),
    Valid = FALSE,
    Status = "Not estimated",
    Solver = NA_character_,
    Fit = NULL,
    Parameters = NULL,
    LogLikelihood = NA_real_,
    K = NA_integer_,
    N = length(y),
    Persistence = NA_real_,
    ARRoot = NA_real_,
    MARoot = NA_real_,
    Convergence = NA_integer_,
    Warnings = character(0),
    Elapsed = NA_real_
  )

  spec <- tryCatch(
    construct_model_spec(candidate = candidate, series = series),
    error = function(e) e
  )

  if (inherits(spec, "error")) {
    result$Status <- conditionMessage(spec)
    result$Elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    return(result)
  }

  solvers <- unique(c(estimation_solver, fallback_solver))
  failed_attempts <- character(0)

  # Try the fallback solver if the first fit fails any admissibility check.
  for (solver in solvers) {
    fit <- tryCatch(
      withCallingHandlers(
        rugarch::ugarchfit(
          spec = spec,
          data = y,
          out.sample = 0,
          solver = solver,
          solver.control = solver_control,
          fit.control = fit_control
        ),
        warning = function(w) {
          result$Warnings <<- c(
            result$Warnings,
            paste(solver, conditionMessage(w), sep = ": ")
          )
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )

    if (inherits(fit, "error")) {
      failed_attempts <- c(
        failed_attempts,
        paste(solver, conditionMessage(fit), sep = ": ")
      )
      next
    }

    validation <- tryCatch(
      validate_model_fit(fit = fit, candidate = candidate, n = length(y)),
      error = function(e) e
    )

    if (inherits(validation, "error")) {
      failed_attempts <- c(
        failed_attempts,
        paste(solver, conditionMessage(validation), sep = ": ")
      )
      next
    }

    result$Valid <- TRUE
    result$Status <- "Success"
    result$Solver <- solver
    result$Fit <- fit
    result$Parameters <- validation$Parameters
    result$LogLikelihood <- validation$LogLikelihood
    result$K <- validation$K
    result$N <- validation$N
    result$Persistence <- validation$Persistence
    result$ARRoot <- validation$ARRoot
    result$MARoot <- validation$MARoot
    result$Convergence <- validation$Convergence
    break
  }

  if (!result$Valid) {
    result$Status <- paste(failed_attempts, collapse = " | ")
  }

  result$Elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  return(result)
}


################################################################################
# 6. MODEL SELECTION
################################################################################

################################################################################
# 6.1 AIC and BIC
################################################################################

calculate_information_criteria <- function(estimation) {
  if (!isTRUE(estimation$Valid)) {
    return(c(AIC = Inf, BIC = Inf))
  }

  loglik <- estimation$LogLikelihood
  k <- estimation$K
  n <- estimation$N
  if (!is.finite(loglik) || !is.finite(k) || !is.finite(n) || k <= 0 || n <= k) {
    return(c(AIC = Inf, BIC = Inf))
  }

  aic <- -2 * loglik + 2 * k
  bic <- -2 * loglik + log(n) * k

  return(c(AIC = aic, BIC = bic))
}

summarize_estimation <- function(estimation, candidate) {
  ic <- calculate_information_criteria(estimation)

  result <- cbind(
    candidate,
    data.frame(
      Valid = estimation$Valid,
      Status = estimation$Status,
      Solver = estimation$Solver,
      N = estimation$N,
      K = estimation$K,
      LogLikelihood = estimation$LogLikelihood,
      AIC = unname(ic["AIC"]),
      BIC = unname(ic["BIC"]),
      Persistence = estimation$Persistence,
      ARRoot = estimation$ARRoot,
      MARoot = estimation$MARoot,
      Convergence = estimation$Convergence,
      Elapsed = estimation$Elapsed,
      Warnings = paste(estimation$Warnings, collapse = " | "),
      stringsAsFactors = FALSE
    )
  )
  rownames(result) <- NULL
  return(result)
}

################################################################################
# 6.2 Ranking Admissible Candidates
################################################################################

rank_model_results <- function(results) {
  valid_results <- results[results$Valid %in% TRUE & is.finite(results$BIC), ]

  if (nrow(valid_results) == 0L) {
    valid_results$Rank <- integer(0)
    valid_results$DeltaBIC <- numeric(0)
    return(valid_results)
  }

  if (length(unique(valid_results$N)) != 1L) {
    stop("Candidate models have different estimation sample sizes.")
  }

  if ("SeriesID" %in% names(valid_results) &&
      length(unique(valid_results$SeriesID)) != 1L) {
    stop("Model selection must be performed separately by market-hour.")
  }

  # Break BIC ties by parameter count and then by model identifier.
  valid_results <- valid_results[
    order(valid_results$BIC, valid_results$K, valid_results$ModelID),
  ]

  valid_results$Rank <- seq_len(nrow(valid_results))
  valid_results$DeltaBIC <- (valid_results$BIC - min(valid_results$BIC))
  rownames(valid_results) <- NULL
  return(valid_results)
}

select_best_model <- function(results) {
  ranked_results <- rank_model_results(results)

  if (nrow(ranked_results) == 0L) {
    return(NULL)
  }

  best_model <- ranked_results[1, , drop = FALSE]
  return(best_model)
}

################################################################################
# 6.3 Grid Search for One Price Series
################################################################################

run_grid_search <- function(
    series_id,
    series,
    grid = model_grid_full,
    progress_every = 25L,
    show_progress = TRUE
) {
  start_time <- Sys.time()
  grid$EffectiveRegressors <- vapply(
    grid$Xset,
    function(xset) {
      paste(sort(series$RegressorSets[[xset]]), collapse = ",")
    },
    character(1)
  )

  grid$EffectiveNRegressors <- vapply(
    grid$Xset,
    function(xset) {
      length(series$RegressorSets[[xset]])
    },
    integer(1)
  )

  valid_xsets <- vapply(
    grid$Xset,
    function(xset) {
      isTRUE(series$ValidRegressorSets[[xset]])
    },
    logical(1)
  )

  # Dropping a constant regressor can make two candidates identical.
  model_keys <- paste(
    grid$p,
    grid$q,
    grid$P,
    grid$Q,
    grid$Distribution,
    grid$EffectiveRegressors,
    sep = "|"
  )

  eligible_indices <- which(valid_xsets)
  estimation_indices <- eligible_indices[!duplicated(model_keys[eligible_indices])]

  skipped_indices <- setdiff(seq_len(nrow(grid)), estimation_indices)
  skipped_models <- grid[skipped_indices, , drop = FALSE]
  skipped_models$SeriesID <- rep(series_id, nrow(skipped_models))
  skipped_models$Reason <- vapply(
    skipped_indices,
    function(i) {
      if (!valid_xsets[i]) {
        return("Rank-deficient regressors")
      }
      equivalent_index <- estimation_indices[
        match(model_keys[i], model_keys[estimation_indices])
      ]
      return(paste("Equivalent to", grid$ModelID[equivalent_index]))
    },
    character(1)
  )

  estimation_grid <- grid[estimation_indices, , drop = FALSE]
  n_candidates <- nrow(estimation_grid)
  if (n_candidates == 0L) {
    stop("No admissible candidate specifications for ", series_id)
  }

  estimation_results <- vector("list", n_candidates)
  best_fit <- NULL
  best_bic <- Inf
  best_k <- Inf
  best_model_id <- NA_character_
  n_successful <- 0L

  if (show_progress) {
    cat("\nStarting grid search:", series_id, "\n")
    cat("Candidate specifications:", nrow(grid), "\n")
    cat("Excluded specifications:", nrow(skipped_models), "\n")
    cat("Models to estimate:", n_candidates, "\n\n")
  }

  for (j in seq_len(n_candidates)) {
    candidate <- estimation_grid[j, , drop = FALSE]
    estimation <- estimate_model(candidate = candidate, series = series)
    result <- summarize_estimation(estimation = estimation, candidate = candidate)
    result$SeriesID <- series_id
    result$Zone <- series$Zone
    result$PH <- series$PH
    estimation_results[[j]] <- result

    if (isTRUE(result$Valid) && is.finite(result$BIC)) {
      n_successful <- n_successful + 1L

      # Use the same tie-breaking rule as rank_model_results().
      better_model <- is.null(best_fit) ||
        order(
          c(best_bic, result$BIC),
          c(best_k, result$K),
          c(best_model_id, result$ModelID)
        )[1] == 2L
      if (better_model) {
        best_bic <- result$BIC
        best_k <- result$K
        best_model_id <- result$ModelID
        best_fit <- estimation$Fit
      }
    }

    if (show_progress && (j %% progress_every == 0L || j == n_candidates)) {
      elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
      cat(
        sprintf(
          "[%s] %d/%d models | Valid: %d | Best BIC: %.2f | Time: %.1f sec\n",
          series_id,
          j,
          n_candidates,
          n_successful,
          best_bic,
          elapsed
        )
      )
    }

    rm(estimation)
  }

  estimation_results <- do.call(rbind, estimation_results)
  rownames(estimation_results) <- NULL

  ranked_results <- rank_model_results(estimation_results)
  selected_model <- select_best_model(estimation_results)

  # The fit retained during estimation must match the final ranking.
  if (!is.null(selected_model)) {
    stopifnot(selected_model$ModelID == best_model_id)
  }

  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  if (show_progress) {
    cat("\nGrid search completed:", series_id, "\n")
    cat("Successful models:", n_successful, "\n")
    cat("Unsuccessful models:", n_candidates - n_successful, "\n")
    cat("Total runtime:", round(elapsed / 60, 2), "minutes\n")
    if (!is.null(selected_model)) {
      cat("Selected model:", selected_model$ModelID, "\n")
      cat("Minimum BIC:", selected_model$BIC, "\n")
    } else {
      cat("No valid candidate model found.\n")
    }
  }

  return(list(
    SeriesID = series_id,
    Zone = series$Zone,
    PH = series$PH,
    Results = estimation_results,
    SkippedModels = skipped_models,
    RankedResults = ranked_results,
    BestModel = selected_model,
    BestFit = best_fit,
    NCandidates = nrow(grid),
    NEstimated = n_candidates,
    NSuccessful = n_successful,
    NFailed = n_candidates - n_successful,
    NSkipped = nrow(skipped_models),
    Elapsed = elapsed
  ))
}


################################################################################
# 7. ESTIMATION SETTINGS AND CHECKPOINTS
################################################################################

################################################################################
# 7.1 Workers and Output Folders
################################################################################

n_workers <- 4L
stopifnot(n_workers >= 1L)
base_seed <- 2027L

# Later scripts read these folders under their original names.
run_dir <- file.path(path_results, "Windows_2027_fixed_seed")
checkpoint_dir <- file.path(
  "06_Checkpoints", "02_MarginalModels", "Windows_2027_fixed_seed", "Series"
)

ensure_output_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = TRUE)
  }
  if (!dir.exists(path)) {
    stop("Cannot create output directory: ", path)
  }
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)

  probe <- tempfile(pattern = "write_test_", tmpdir = path)
  on.exit(unlink(probe), add = TRUE)
  if (!isTRUE(file.create(probe))) {
    stop("Output directory is not writable: ", path)
  }
  path
}

run_dir <- ensure_output_dir(run_dir)
checkpoint_dir <- ensure_output_dir(checkpoint_dir)
log_dir <- ensure_output_dir("07_Logs")

cat("\nResults directory: ", run_dir, "\n", sep = "")
cat("Checkpoint directory: ", checkpoint_dir, "\n", sep = "")
cat("Log directory: ", log_dir, "\n", sep = "")

worker_log <- file.path(log_dir, "02_MarginalWorkers.txt")
worker_output <- worker_log

################################################################################
# 7.2 Estimation Inputs
################################################################################

full_series_grid <- expand.grid(
  Zone = required_zones,
  PH = 1:24,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
full_series_grid$SeriesID <- sprintf(
  "%s_PH%02d",
  full_series_grid$Zone,
  full_series_grid$PH
)
series_ids <- full_series_grid$SeriesID
total_candidates <- length(series_ids) * nrow(model_grid_full)

if (!all(series_ids %in% names(standardized_market_hour_data))) {
  stop(
    "Not all 144 market-hour series are available. ",
    "Check the zones and hours settings."
  )
}

# Workers receive the estimation sample and the admissible regressor sets.
estimation_inputs <- setNames(
  lapply(series_ids, function(id) {
    standardized_market_hour_data[[id]][
      c("Zone", "PH", "InSample", "RegressorSets", "ValidRegressorSets")
    ]
  }),
  series_ids
)

worker_functions <- c(
  "construct_model_spec",
  "minimum_root_modulus",
  "validate_model_fit",
  "estimate_model",
  "calculate_information_criteria",
  "summarize_estimation",
  "rank_model_results",
  "select_best_model",
  "run_grid_search"
)

worker_settings <- c(
  "estimation_solver",
  "fallback_solver",
  "solver_control",
  "fit_control",
  "require_convergence",
  "require_stationarity",
  "require_invertibility",
  "require_common_sample",
  "numerical_tolerance"
)

################################################################################
# 7.3 Saving and Checking the Estimation Configuration
################################################################################

atomic_save_rds <- function(object, path) {
  destination <- dirname(path)
  if (!dir.exists(destination)) {
    dir.create(destination, recursive = TRUE, showWarnings = TRUE)
  }
  if (!dir.exists(destination)) {
    stop("Cannot create RDS destination directory: ", destination)
  }
  destination <- normalizePath(destination, winslash = "/", mustWork = TRUE)
  path <- file.path(destination, basename(path))

  temporary_file <- tempfile(
    pattern = "temporary_",
    tmpdir = dirname(path),
    fileext = ".rds"
  )
  on.exit(unlink(temporary_file), add = TRUE)
  saveRDS(object, temporary_file)

  # Keep a backup until the new file is in place.
  backup <- paste0(path, ".previous")
  if (file.exists(backup)) {
    if (!file.exists(path)) {
      if (!file.rename(backup, path)) stop("Cannot recover: ", path)
    } else if (!file.remove(backup)) stop("Cannot remove backup: ", backup)
  }
  had_previous <- file.exists(path)
  if (had_previous && !file.rename(path, backup)) stop("Cannot back up: ", path)
  if (!file.rename(temporary_file, path)) {
    if (had_previous) file.rename(backup, path)
    stop("Unable to save output: ", path)
  }
  if (had_previous && file.exists(backup)) unlink(backup)
  invisible(path)
}

# Scripts 03 and 09 reuse the functions stored in this manifest.
estimation_manifest <- list(
  InputMD5 = input_md5,
  Seed = base_seed,
  SeedMode = "Fixed",
  RNGKind = "L'Ecuyer-CMRG",
  SeriesIDs = series_ids,
  EstimationInputs = estimation_inputs,
  ModelGrid = model_grid_full,
  Settings = mget(worker_settings, envir = .GlobalEnv),
  Functions = setNames(
    lapply(worker_functions, function(name) {
      paste(deparse(get(name, envir = .GlobalEnv)), collapse = "\n")
    }),
    worker_functions
  ),
  RVersion = R.version.string,
  RugarchVersion = as.character(packageVersion("rugarch"))
)

manifest_file <- file.path(run_dir, "Estimation_Manifest.rds")

# Resume a run only when the inputs, settings and functions match.
if (file.exists(manifest_file)) {
  previous_manifest <- readRDS(manifest_file)
  if (!identical(previous_manifest, estimation_manifest)) {
    stop(
      "Existing checkpoints were generated using a different ",
      "estimation configuration. Use a new run directory."
    )
  }
  rm(previous_manifest)
} else {
  if (length(list.files(checkpoint_dir, pattern = "\\.rds$")) > 0L) {
    stop("Unverified checkpoint files detected.")
  }
  atomic_save_rds(estimation_manifest, manifest_file)
}

################################################################################
# 7.4 Completed and Pending Series
################################################################################

estimation_tasks <- lapply(
  seq_along(series_ids),
  function(i) {
    id <- series_ids[i]
    list(
      SeriesID = id,
      Series = estimation_inputs[[id]],
      Seed = base_seed,
      CheckpointFile = file.path(checkpoint_dir, paste0(id, ".rds"))
    )
  }
)

completed <- vapply(
  estimation_tasks,
  function(task) {
    file.exists(task$CheckpointFile)
  },
  logical(1)
)
pending_tasks <- estimation_tasks[!completed]

progress_counts <- c(
  Estimated = 0,
  Successful = 0,
  Failed = 0,
  Skipped = 0,
  Completed = 0
)

if (any(completed)) {
  for (task in estimation_tasks[completed]) {
    previous_result <- readRDS(task$CheckpointFile)
    if (!identical(previous_result$SeriesID, task$SeriesID)) {
      stop("Checkpoint identifier mismatch.")
    }
    progress_counts <- progress_counts + c(
      Estimated = previous_result$NEstimated,
      Successful = previous_result$NSuccessful,
      Failed = previous_result$NFailed,
      Skipped = previous_result$NSkipped,
      Completed = 1
    )
    rm(previous_result)
  }
}

cat("Total market-hour series:", length(series_ids), "\n")
cat("Maximum candidate models:", total_candidates, "\n")
cat("Completed series:", sum(completed), "\n")
cat("Remaining series:", length(pending_tasks), "\n")
cat("Previously estimated models:", progress_counts["Estimated"], "\n")
cat("Parallel workers:", n_workers, "\n")
cat("Random seed:", base_seed, "\n")


################################################################################
# 8. PARALLEL ESTIMATION
################################################################################

################################################################################
# 8.1 Estimation and Checkpoint for Each Series
################################################################################

estimate_series_task <- function(task) {
  # Each series starts from the same seed regardless of worker assignment.
  set.seed(task$Seed, kind = "L'Ecuyer-CMRG")
  tryCatch({
    result <- run_grid_search(
      series_id = task$SeriesID,
      series = task$Series,
      grid = model_grid_full,
      progress_every = 1L,
      show_progress = TRUE
    )

    atomic_save_rds(result, task$CheckpointFile)

    list(
      SeriesID = task$SeriesID,
      Completed = TRUE,
      NEstimated = result$NEstimated,
      NSuccessful = result$NSuccessful,
      NFailed = result$NFailed,
      NSkipped = result$NSkipped,
      Elapsed = result$Elapsed,
      Error = NA_character_
    )
  }, error = function(e) {
    list(
      SeriesID = task$SeriesID,
      Completed = FALSE,
      NEstimated = NA_integer_,
      NSuccessful = NA_integer_,
      NFailed = NA_integer_,
      NSkipped = NA_integer_,
      Elapsed = NA_real_,
      Error = conditionMessage(e)
    )
  })
}

################################################################################
# 8.2 Worker Allocation and Progress
################################################################################

run_parallel_estimation <- function(tasks, workers) {
  if (length(tasks) == 0L) {
    cat("All market-hour estimations already completed.\n")
    return(progress_counts)
  }

  # Use one numerical library thread per worker.
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1"
  )

  # Resume at the end of the log so earlier runs are not printed again.
  log_position <- if (file.exists(worker_output)) {
    as.numeric(file.info(worker_output)$size)
  } else 0
  log_pending <- raw(0)
  relay_worker_log <- function(final = FALSE) {
    if (!file.exists(worker_output)) return(invisible(NULL))
    size <- as.numeric(file.info(worker_output)$size)
    if (is.na(size)) return(invisible(NULL))
    if (size < log_position) {
      log_position <<- 0
      log_pending <<- raw(0)
    }
    if (size > log_position) {
      con <- file(worker_output, open = "rb")
      on.exit(close(con), add = TRUE)
      seek(con, where = log_position, origin = "start")
      bytes <- readBin(con, what = "raw", n = min(size - log_position, 1048576))
      log_position <<- log_position + length(bytes)
      log_pending <<- c(log_pending, bytes)
    }
    ends <- which(log_pending == as.raw(10L))
    if (length(ends)) {
      last <- tail(ends, 1L)
      cat(rawToChar(log_pending[seq_len(last)]))
      log_pending <<- if (last < length(log_pending)) {
        log_pending[seq.int(last + 1L, length(log_pending))]
      } else raw(0)
      flush.console()
    }
    if (final && length(log_pending)) {
      cat(rawToChar(log_pending), "\n", sep = "")
      log_pending <<- raw(0)
      flush.console()
    }
    invisible(NULL)
  }

  cat("Starting parallel workers...\n")
  flush.console()

  cl <- parallel::makeCluster(
    min(workers, length(tasks)),
    type = "PSOCK",
    outfile = worker_output
  )

  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)

  parallel::clusterEvalQ(cl, {
    library(rugarch)

    # Flush progress immediately so it appears in the RStudio console.
    assign("cat", function(...) {
      base::cat(...)
      flush(stdout())
    }, envir = .GlobalEnv)
    NULL
  })

  parallel::clusterExport(
    cl,
    varlist = c(
      worker_functions,
      worker_settings,
      "model_grid_full",
      "atomic_save_rds",
      "estimate_series_task"
    ),
    envir = .GlobalEnv
  )

  # Read completed tasks while the other workers continue estimating.
  send_call <- getFromNamespace("sendCall", "parallel")
  receive_one <- getFromNamespace("recvOneResult", "parallel")
  run_batch_live <- function(batch) {
    n <- length(batch)
    results <- vector("list", n)
    active <- rep(FALSE, length(cl))
    next_task <- 1L
    finished <- 0L

    dispatch <- function(node, index) {
      send_call(cl[[node]], estimate_series_task,
                list(batch[[index]]), tag = index)
    }
    for (node in seq_len(min(n, length(cl)))) {
      dispatch(node, next_task)

      active[node] <- TRUE
      next_task <- next_task + 1L
    }
    while (finished < n) {
      relay_worker_log()

      nodes <- which(active)
      ready <- socketSelect(lapply(cl[nodes], function(x) x$con),
                            timeout = 0.25)
      if (!any(ready)) next
      reply <- receive_one(cl)
      node <- reply$node
      index <- reply$tag
      stopifnot(length(node) == 1L, node %in% nodes,
                length(index) == 1L, index %in% seq_len(n))
      if (inherits(reply$value, "try-error")) {
        stop("Parallel worker error: ", as.character(reply$value))
      }
      results[index] <- list(reply$value)
      finished <- finished + 1L
      active[node] <- FALSE
      relay_worker_log()
      if (next_task <= n) {
        dispatch(node, next_task)
        active[node] <- TRUE
        next_task <- next_task + 1L
      }
    }

    relay_worker_log()
    results
  }

  relay_worker_log()
  cat("Workers initialized. Live candidate progress follows.\n")
  flush.console()

  start_time <- Sys.time()
  counts <- progress_counts
  initial_completed <- counts["Completed"]

  batch_size <- workers * 2L
  batches <- split(tasks, ceiling(seq_along(tasks) / batch_size))

  for (batch in batches) {
    batch_results <- run_batch_live(batch)

    failed_tasks <- Filter(function(x) !x$Completed, batch_results)
    if (length(failed_tasks) > 0L) {
      print(failed_tasks)
      stop("An estimation task failed. Completed checkpoints retained.")
    }

    counts["Estimated"] <- counts["Estimated"] +
      sum(vapply(batch_results, function(x) x$NEstimated, numeric(1)))
    counts["Successful"] <- counts["Successful"] +
      sum(vapply(batch_results, function(x) x$NSuccessful, numeric(1)))
    counts["Failed"] <- counts["Failed"] +
      sum(vapply(batch_results, function(x) x$NFailed, numeric(1)))
    counts["Skipped"] <- counts["Skipped"] +
      sum(vapply(batch_results, function(x) x$NSkipped, numeric(1)))
    counts["Completed"] <- counts["Completed"] + length(batch_results)

    processed_candidates <- counts["Estimated"] + counts["Skipped"]
    progress_percentage <- (processed_candidates / total_candidates) * 100
    success_rate <- (counts["Successful"] / counts["Estimated"]) * 100

    elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "hours"))

    completed_this_session <- counts["Completed"] - initial_completed
    remaining_series <- length(series_ids) - counts["Completed"]

    # Estimate time remaining from series completed in this session.
    remaining_hours <- if (completed_this_session > 0L) {
      elapsed / completed_this_session * remaining_series
    } else {
      NA_real_
    }

    cat("\n============================================================\n")
    cat("                   ESTIMATION PROGRESS\n")
    cat("============================================================\n")
    cat(
      "Completed market-hour series:",
      counts["Completed"], "/", length(series_ids), "\n"
    )
    cat(
      "Estimated models:",
      format(counts["Estimated"], big.mark = ","),
      "/",
      format(total_candidates, big.mark = ","),
      "(maximum)\n"
    )
    cat("Successful models:", format(counts["Successful"], big.mark = ","), "\n")
    cat("Failed models:", format(counts["Failed"], big.mark = ","), "\n")
    cat("Skipped models:", format(counts["Skipped"], big.mark = ","), "\n")
    cat("Success rate:", round(success_rate, 2), "%\n")
    cat("Overall progress:", round(progress_percentage, 2), "%\n")
    cat("Elapsed session time:", round(elapsed, 2), "hours\n")
    cat("Estimated remaining time:", round(remaining_hours, 2), "hours\n")
    cat("============================================================\n")

    flush.console()
  }
  return(counts)
}

################################################################################
# 8.3 Estimation of Pending Series
################################################################################

full_estimation_start <- Sys.time()
final_progress <- run_parallel_estimation(tasks = pending_tasks, workers = n_workers)

full_estimation_runtime <- as.numeric(
  difftime(Sys.time(), full_estimation_start, units = "hours")
)


################################################################################
# 9. ESTIMATION RESULTS
################################################################################

################################################################################
# 9.1 Combining the Series Checkpoints
################################################################################

full_estimation_results <- setNames(
  lapply(series_ids, function(id) {
    checkpoint_file <- file.path(checkpoint_dir, paste0(id, ".rds"))
    result <- readRDS(checkpoint_file)
    if (!identical(result$SeriesID, id)) {
      stop("Checkpoint identifier mismatch: ", id)
    }
    result
  }),
  series_ids
)

model_selection_results <- do.call(
  rbind,
  lapply(full_estimation_results, function(x) x$Results)
)
rownames(model_selection_results) <- NULL

selected_models <- do.call(
  rbind,
  lapply(full_estimation_results, function(x) x$BestModel)
)
selected_fits <- lapply(full_estimation_results, function(x) x$BestFit)
skipped_models <- do.call(
  rbind,
  lapply(full_estimation_results, function(x) x$SkippedModels)
)

grid_search_summary <- do.call(
  rbind,
  lapply(full_estimation_results, function(x) {
    data.frame(
      SeriesID = x$SeriesID,
      Zone = x$Zone,
      PH = x$PH,
      Candidates = x$NCandidates,
      Estimated = x$NEstimated,
      Successful = x$NSuccessful,
      Failed = x$NFailed,
      Skipped = x$NSkipped,
      SuccessRate = round(100 * x$NSuccessful / x$NEstimated, 2),
      RuntimeMinutes = x$Elapsed / 60
    )
  })
)
rownames(grid_search_summary) <- NULL

################################################################################
# 9.2 Candidate Results and Selected Fits
################################################################################

atomic_save_rds(
  model_selection_results,
  file.path(run_dir, "Model_Selection_Results.rds")
)
atomic_save_rds(selected_models, file.path(run_dir, "Selected_Models.rds"))
atomic_save_rds(selected_fits, file.path(run_dir, "Selected_Fits.rds"))

write.csv(
  model_selection_results,
  file.path(run_dir, "Model_Selection_Results.csv"),
  row.names = FALSE
)
write.csv(
  selected_models,
  file.path(run_dir, "Selected_Models.csv"),
  row.names = FALSE
)
write.csv(
  grid_search_summary,
  file.path(run_dir, "Grid_Search_Summary.csv"),
  row.names = FALSE
)
write.csv(skipped_models, file.path(run_dir, "Skipped_Models.csv"), row.names = FALSE)

failed_series <- names(selected_fits)[vapply(selected_fits, is.null, logical(1))]

cat("Market-hour series:", length(series_ids), "\n")
cat("Selected models:", sum(!vapply(selected_fits, is.null, logical(1))), "\n")
cat("Candidate specifications:",
    sum(grid_search_summary$Candidates), "\n")
cat("Estimated models:",
    sum(grid_search_summary$Estimated), "\n")
cat("Successful models:",
    sum(grid_search_summary$Successful), "\n")
cat("Failed models:",
    sum(grid_search_summary$Failed), "\n")
cat("Skipped models:",
    sum(grid_search_summary$Skipped), "\n")
cat(
  "Overall success rate:",
  round(
    100 * sum(grid_search_summary$Successful) / sum(grid_search_summary$Estimated), 2
  ),
  "%\n"
)
cat("Current session runtime:", round(full_estimation_runtime, 2), "hours\n")
cat("Random seed:", base_seed, "\n")
cat("Parallel workers:", n_workers, "\n")

if (length(failed_series) > 0L) {
  print(failed_series)
  stop(
    "Some market-hour series have no admissible models. ",
    "These must be investigated before proceeding."
  )
}

################################################################################
# 9.3 Selected Marginal Specifications
################################################################################

library(rugarch)
stopifnot(
  length(selected_fits) == 144,
  all(vapply(selected_fits, function(x) inherits(x, "uGARCHfit"), logical(1)))
)

# Count fitted regressors after removing constant variables.
marginal_model_summary <- do.call(
  rbind,
  lapply(names(selected_fits), function(id) {
    fit <- selected_fits[[id]]
    parameters <- coef(fit)
    parameter_names <- names(parameters)
    AR <- sum(grepl("^ar[0-9]+$", parameter_names))
    MA <- sum(grepl("^ma[0-9]+$", parameter_names))
    ARCH <- sum(grepl("^alpha[0-9]+$", parameter_names))
    GARCH <- sum(grepl("^beta[0-9]+$", parameter_names))
    data.frame(
      SeriesID = id,
      Zone = sub("_PH.*", "", id),
      PH = as.integer(sub(".*_PH", "", id)),
      AR = AR,
      MA = MA,
      ARCH = ARCH,
      GARCH = GARCH,
      MeanModel = paste0("ARMA(", AR, ",", MA, ")"),
      VarianceModel = paste0("GARCH(", ARCH, ",", GARCH, ")"),
      VarianceFamily = fit@model$modeldesc$vmodel,
      Distribution = fit@model$modeldesc$distribution,
      NRegressors = sum(grepl("^mxreg[0-9]+$", parameter_names)),
      Persistence = as.numeric(persistence(fit)),
      Convergence = fit@fit$convergence,
      stringsAsFactors = FALSE
    )
  })
)
rownames(marginal_model_summary) <- NULL


################################################################################
# 10. SELECTION DIAGNOSTICS AND FINAL CHECKPOINT
################################################################################

################################################################################
# 10.1 Validation of the Saved Results
################################################################################

supplementary_run_dir <- run_dir
supplementary_files <- c(
  "Estimation_Manifest.rds",
  "Model_Selection_Results.rds",
  "Selected_Models.rds"
)

stopifnot(all(file.exists(file.path(supplementary_run_dir, supplementary_files))))

supplementary_dir <- file.path(supplementary_run_dir, "SupplementaryDiagnostics")
supplementary_dir <- ensure_output_dir(supplementary_dir)

supplementary_manifest <- readRDS(
  file.path(supplementary_run_dir, supplementary_files[1])
)
supplementary_candidates <- readRDS(
  file.path(supplementary_run_dir, supplementary_files[2])
)
supplementary_selected <- readRDS(
  file.path(supplementary_run_dir, supplementary_files[3])
)

supplementary_dates <- seq(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")

stopifnot(
  nrow(supplementary_selected) == 144L,
  !anyDuplicated(supplementary_selected$SeriesID),
  nrow(supplementary_manifest$ModelGrid) == 960L,
  !anyDuplicated(supplementary_candidates[c("SeriesID", "ModelID")]),
  setequal(supplementary_candidates$SeriesID, supplementary_selected$SeriesID),
  setequal(
    names(supplementary_manifest$EstimationInputs),
    supplementary_selected$SeriesID
  ),
  all(supplementary_candidates$ModelID %in% supplementary_manifest$ModelGrid$ModelID)
)

################################################################################
# 10.2 BIC Differences and Agreement with AIC
################################################################################

supplementary_selection <- lapply(
  supplementary_selected$SeriesID,
  function(id) {
    train <- supplementary_manifest$EstimationInputs[[id]]$InSample
    stopifnot(
      identical(as.character(train$Date), as.character(supplementary_dates)),
      all(is.finite(train$Price))
    )
    a <- subset(supplementary_candidates, SeriesID == id)
    b <- subset(a, Valid %in% TRUE & is.finite(BIC))
    stopifnot(
      nrow(b) > 0L,
      all(b$N == 731L),
      all(is.finite(b$LogLikelihood)),
      all(is.finite(b$AIC)),
      all(b$K > 0),
      nrow(a) <= 960L
    )

    # Recalculate both criteria from the stored log likelihood and parameter count.
    stopifnot(
      max(
        abs(b$BIC + 2 * b$LogLikelihood - log(b$N) * b$K)
      ) < 1e-6,
      max(abs(b$AIC + 2 * b$LogLikelihood - 2 * b$K)) < 1e-6
    )

    # Check the stored selection against the BIC ranking.
    b <- b[order(b$BIC, b$K, b$ModelID), , drop = FALSE]
    s <- subset(supplementary_selected, SeriesID == id)
    stopifnot(
      as.character(b$ModelID[1]) ==
        as.character(s$ModelID),
      abs(b$BIC[1] - s$BIC) < 1e-6
    )

    # Normalise the weights over admissible candidates for this series.
    b$DeltaBIC <- b$BIC - b$BIC[1]
    w <- exp(-b$DeltaBIC / 2)
    b$RelativeBICWeight <- w / sum(w)
    list(
      Summary = data.frame(
        SeriesID = id,
        Zone = s$Zone,
        PH = s$PH,
        CandidateGrid = 960L,
        Attempted = nrow(a),
        Eligible = nrow(b),
        FailedOrInadmissible = nrow(a) - nrow(b),
        NotAttempted = 960L - nrow(a),
        BestModel = b$ModelID[1],
        SecondBestModel = if (nrow(b) > 1L) {
          b$ModelID[2]
        } else {
          NA_character_
        },
        BICGap = if (nrow(b) > 1L) {
          b$DeltaBIC[2]
        } else {
          NA_real_
        },
        ModelsWithin2BIC = sum(b$DeltaBIC <= 2),
        ModelsWithin6BIC = sum(b$DeltaBIC <= 6),
        BestRelativeBICWeight = b$RelativeBICWeight[1],
        BICAICAgreement = b$ModelID[1] == b$ModelID[order(b$AIC, b$K, b$ModelID)[1]]
      ),
      Top5 = head(b, 5)
    )
  }
)

marginal_selection_uncertainty <- do.call(
  rbind,
  lapply(supplementary_selection, "[[", "Summary")
)
marginal_top5_candidates <- do.call(
  rbind,
  lapply(supplementary_selection, "[[", "Top5")
)
marginal_ambiguous_selections <- subset(marginal_selection_uncertainty, BICGap <= 2)

marginal_selection_audit_summary <- with(
  marginal_selection_uncertainty,
  data.frame(
    Series = length(SeriesID),
    CandidateGrid = sum(CandidateGrid),
    Attempted = sum(Attempted),
    Eligible = sum(Eligible),
    FailedOrInadmissible = sum(FailedOrInadmissible),
    NotAttempted = sum(NotAttempted),
    LimitedBICEvidence = sum(BICGap <= 2, na.rm = TRUE),
    BICAICAgreement = sum(BICAICAgreement),
    AdditionalEstimation = FALSE
  )
)

marginal_selection_market_summary <- aggregate(
  cbind(
    Attempted,
    Eligible,
    FailedOrInadmissible,
    NotAttempted,
    BICAICAgreement
  ) ~ Zone,
  marginal_selection_uncertainty,
  sum
)

################################################################################
# 10.3 Selection Tables
################################################################################

write.csv(
  marginal_selection_uncertainty,
  file.path(supplementary_dir, "SelectionUncertainty.csv"),
  row.names = FALSE
)
write.csv(
  marginal_top5_candidates,
  file.path(supplementary_dir, "SelectionTop5.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    Summary = marginal_selection_audit_summary,
    Uncertainty = marginal_selection_uncertainty,
    Top5 = marginal_top5_candidates
  ),
  file.path(supplementary_dir, "SelectionAudit.rds")
)

print(marginal_selection_audit_summary)
print(marginal_selection_market_summary)

################################################################################
# 10.4 Checkpoint for Script 03
################################################################################

stopifnot(
  length(series_ids) == 144L,
  nrow(model_grid_full) == 960L,
  nrow(selected_models) == 144L,
  !anyDuplicated(selected_models$SeriesID),
  setequal(selected_models$SeriesID, series_ids),
  all(grid_search_summary$Candidates == 960L),
  all(grid_search_summary$Estimated + grid_search_summary$Skipped == 960L),
  all(grid_search_summary$Successful + grid_search_summary$Failed ==
        grid_search_summary$Estimated),
  all(grid_search_summary$Successful > 0L),
  identical(unname(tools::md5sum(input_files)), input_md5)
)

checkpoint_path <- file.path(dirname(checkpoint_dir), "MarginalEstimationCheckpoint.rds")

# Script 03 adds residual diagnostics and probability integral transforms.
atomic_save_rds(list(
  SelectedModels = selected_models,
  SelectedFits = selected_fits,
  ModelSpecifications = marginal_model_summary,
  GridSearchSummary = grid_search_summary,
  SelectionAudit = marginal_selection_audit_summary,
  EstimationManifest = estimation_manifest,
  StandardizedSeries = standardized_market_hour_data,
  InputMD5 = input_md5,
  RunDirectory = run_dir,
  EstimationCompleted = TRUE,
  PITDiagnosticsCompleted = FALSE
), checkpoint_path)

capture.output(sessionInfo(), file = file.path(run_dir, "SessionInfo.txt"))

# Record completion after the checkpoint has been saved.
write.csv(
  data.frame(
    Script = "02_MarginalModels",
    Completed = TRUE,
    Series = length(series_ids),
    Candidates = sum(grid_search_summary$Candidates),
    CheckpointMD5 = unname(tools::md5sum(checkpoint_path))
  ),
  completion_path,
  row.names = FALSE
)

cat(sprintf("\nSaved %d marginal models.\n", nrow(selected_models)))
cat("Checkpoint:", checkpoint_path, "\n")
