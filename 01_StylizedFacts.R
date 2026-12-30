################################################################################
# 01 STYLISED FACTS
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Summarise hourly day-ahead prices and area-price spreads for Chapter 3.
# Examine price convergence, serial dependence, residual load and tail risk.
# Reproduce Figure 3.5 for the five spreads relative to Germany-Luxembourg.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026. Script 18 reports both samples.
# This script uses the estimation sample only.
#
# Empirical resolution:
# Hourly throughout the sample. Tables 3.3 and 3.4 exclude hours adjusted
# for daylight saving time. Figure 3.5 and the lag correlations use the
# full 24-hour grid so each delivery hour has 731 consecutive dates.
#
# Spread definition:
# Local day-ahead price minus the Germany-Luxembourg price (EUR/MWh).
#
# Inputs:
# 02_ProcessedData/electricity_data.rds
# 02_ProcessedData/spreads_clean.rds
# 07_Logs/00_DataPrep_Completed.csv
#
# Outputs:
# 04_Results/01_StylisedFacts_Final/Tables/
# 04_Results/01_StylisedFacts_Final/Figures/C3_figure_5.jpeg
# 06_Checkpoints/StylisedFactsCheckpoint.rds
# 07_Logs/01_StylizedFacts_Completed.csv
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

stylised_facts_start <- Sys.time()
stylised_facts_completed <- FALSE

project_root <- normalizePath(
  Sys.getenv("THESIS_PROJECT_ROOT", unset = getwd()),
  winslash = "/", mustWork = TRUE
)
setwd(project_root)

################################################################################
# 1.2 Project Folders
################################################################################

path_processed   <- "02_ProcessedData"
path_results     <- file.path("04_Results", "01_StylisedFacts_Final")
path_tables      <- file.path(path_results, "Tables")
path_figures     <- file.path(path_results, "Figures")
path_checkpoints <- "06_Checkpoints"
path_logs        <- "07_Logs"

for (folder in c(path_tables, path_figures, path_checkpoints, path_logs)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}

completion_00 <- file.path(path_logs, "00_DataPrep_Completed.csv")
# Script 18 expects a single completion record for Script 01.
completion_01 <- file.path(path_logs, "01_StylizedFacts_Completed.csv")
if (file.exists(completion_01) && !file.remove(completion_01)) {
  stop("Could not clear the previous Script 01 completion record.")
}

################################################################################
# 1.3 Packages and Sample Definition
################################################################################

library(dplyr)
library(tidyr)
library(readr)

zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
pairs <- c("DK1-DE", "DK2-DE", "NL-DE", "BE-DE", "FR-DE")
dates <- seq(as.Date("2024-01-01"), as.Date("2025-12-31"), by = "day")


################################################################################
# 2. DATA AND SAMPLE CHECKS
################################################################################

################################################################################
# 2.1 Processed Data from Script 00
################################################################################

required_rds <- file.path(
  path_processed, c("electricity_data.rds", "spreads_clean.rds")
)
if (!all(file.exists(c(completion_00, required_rds)))) {
  stop("Run Script 00 before calculating the descriptive statistics.")
}

# Match each file to the checksum recorded when Script 00 finished.
manifest_00 <- read_csv(
  completion_00,
  col_types = cols(.default = col_character(), Completed = col_logical())
)

input_manifest <- data.frame(
  File = basename(required_rds),
  MD5 = unname(tools::md5sum(required_rds)),
  SizeBytes = file.size(required_rds)
)

stopifnot(
  nrow(manifest_00) == 2L,
  all(c("File", "MD5", "Completed", "ForecastCutoff") %in% names(manifest_00)),
  setequal(manifest_00$File, input_manifest$File),
  all(manifest_00$Completed),
  all(manifest_00$ForecastCutoff == "12:00:00"),
  !anyNA(input_manifest$MD5),
  identical(
    input_manifest$MD5,
    manifest_00$MD5[match(input_manifest$File, manifest_00$File)]
  )
)

prices_is <- readRDS(required_rds[1]) %>%
  filter(Sample == "In-sample") %>%
  select(Date, PH, DSTAdjusted, all_of(zones)) %>%
  arrange(Date, PH)

spreads_is <- readRDS(required_rds[2]) %>%
  filter(Sample == "In-sample") %>%
  select(Date, PH, Pair, Price_A, Price_B, Spread, Loss, RL_A, RL_B, RL_Diff,
         DSTAdjusted, BacktestEligible) %>%
  mutate(Pair = factor(Pair, levels = pairs)) %>%
  arrange(Pair, PH, Date)

################################################################################
# 2.2 Calendar, Prices and Spread Definition
################################################################################

# Each price series has one observation per date and delivery hour.
# Sorting by pair, hour and date also fixes the order for the lag calculations.
stopifnot(
  nrow(prices_is) == length(dates) * 24L,
  all(prices_is$Date == rep(dates, each = 24L)),
  all(prices_is$PH == rep(1:24, times = length(dates))),
  all(is.finite(as.matrix(prices_is[zones]))),
  is.logical(prices_is$DSTAdjusted),
  sum(prices_is$DSTAdjusted) == 4L,
  nrow(spreads_is) == nrow(prices_is) * length(pairs),
  all(table(spreads_is$Pair, spreads_is$PH) == length(dates)),
  setequal(spreads_is$PH, 1:24),
  all(spreads_is$Date == rep(dates, times = 24L * length(pairs))),
  all(is.finite(spreads_is$Spread)),
  all(spreads_is$Loss == spreads_is$Spread),
  is.logical(spreads_is$BacktestEligible),
  all(spreads_is$BacktestEligible == !spreads_is$DSTAdjusted)
)

# Check the local and reference prices against the six-zone price panel.
price_index <- (match(spreads_is$Date, dates) - 1L) * 24L + spreads_is$PH
local_index <- match(sub("-DE$", "", spreads_is$Pair), zones)
local_price <- as.matrix(prices_is[zones])[cbind(price_index, local_index)]
de_price <- prices_is$DE[price_index]
spread_error <- abs(spreads_is$Spread - (local_price - de_price))

stopifnot(
  all(spreads_is$DSTAdjusted == prices_is$DSTAdjusted[price_index]),
  all(spreads_is$Price_A == local_price),
  all(spreads_is$Price_B == de_price),
  max(spread_error) <= 1e-8
)

################################################################################
# 2.3 Estimation Sample
################################################################################

prices_long <- prices_is %>%
  pivot_longer(all_of(zones), names_to = "Zone", values_to = "Price") %>%
  mutate(Zone = factor(Zone, levels = zones))

eligible_spreads <- spreads_is %>% filter(BacktestEligible)

input_validation <- data.frame(
  EstimationStart = min(dates),
  EstimationEnd = max(dates),
  EstimationDays = length(dates),
  PriceGridRows = nrow(prices_is),
  SpreadGridRows = nrow(spreads_is),
  PairHourSeries = length(pairs) * 24L,
  DSTAdjustedSpreadSlots = sum(spreads_is$DSTAdjusted),
  BacktestEligibleSpreadSlots = nrow(eligible_spreads),
  MaximumSpreadReconstructionError = max(spread_error)
)


################################################################################
# 3. DESCRIPTIVE STATISTICS
################################################################################

################################################################################
# 3.1 Hourly Day-Ahead Prices (Table 3.3)
################################################################################

price_stats <- prices_long %>%
  filter(!DSTAdjusted) %>%
  group_by(Zone) %>%
  summarise(
    N = n(),
    Mean = mean(Price),
    SD = sd(Price),
    Min = min(Price),
    Max = max(Price),
    NegativePrices = sum(Price < 0),
    ZeroPrices = sum(Price == 0),
    .groups = "drop"
  )

################################################################################
# 3.2 Area-Price Spreads (Table 3.4)
################################################################################

# Script 18 uses interpolated sample quantiles for the descriptive tables.
spread_stats <- eligible_spreads %>%
  group_by(Pair) %>%
  summarise(
    N = n(),
    Mean = mean(Spread),
    SD = sd(Spread),
    Q01 = quantile(Spread, 0.01, type = 7, names = FALSE),
    Q99 = quantile(Spread, 0.99, type = 7, names = FALSE),
    ZeroSpreads = sum(Spread == 0),
    ZeroPct = 100 * ZeroSpreads / N,
    .groups = "drop"
  )

################################################################################
# 3.3 Spread Dispersion by Delivery Hour
################################################################################

# Keep the regularised grid and the original column names for the figure scripts.
spread_ph <- spreads_is %>%
  group_by(Pair, PH) %>%
  summarise(
    Mean = mean(Spread),
    SD = sd(Spread),
    Q05 = quantile(Spread, 0.05, type = 1, names = FALSE),
    Q95 = quantile(Spread, 0.95, type = 1, names = FALSE),
    .groups = "drop"
  )


################################################################################
# 4. DIAGNOSTICS
################################################################################

################################################################################
# 4.1 Sample Coverage and Price Convergence
################################################################################

# Count hours of price equality and divergence for the mixed spread benchmark.
model_counts <- spreads_is %>%
  group_by(Pair, PH) %>%
  summarise(
    N = n(),
    DSTAdjustedSlots = sum(DSTAdjusted),
    EligibleSpreads = sum(BacktestEligible),
    EligibleZero = sum(BacktestEligible & Spread == 0),
    EligibleNonzero = EligibleSpreads - EligibleZero,
    ConvergencePct = 100 * EligibleZero / EligibleSpreads,
    CompleteSpreadRL = sum(BacktestEligible & is.finite(RL_A) & is.finite(RL_B)),
    .groups = "drop"
  )

stopifnot(
  all(price_stats$N == 17540L),
  all(spread_stats$N == 17540L),
  nrow(spread_ph) == 120L,
  all(is.finite(spread_ph$SD)),
  nrow(model_counts) == 120L,
  sum(model_counts$EligibleSpreads) == 87700L,
  sum(model_counts$EligibleZero) == sum(spread_stats$ZeroSpreads)
)

################################################################################
# 4.2 Daily Lag Correlations
################################################################################

# At a fixed delivery hour, lags 1 and 7 refer to yesterday and last week.
safe_cor <- function(x, y, method = "pearson") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok], method = method)
}

lag_stats <- function(x) {
  lag_cor <- function(y) {
    vapply(1:14, function(k) safe_cor(y, dplyr::lag(y, k)), numeric(1))
  }
  tibble(
    Lag = 1:14,
    Correlation = lag_cor(x),
    AbsoluteCorrelation = lag_cor(abs(x))
  )
}

price_lags <- prices_long %>%
  group_by(Zone, PH) %>%
  reframe(lag_stats(Price))

spread_lags <- spreads_is %>%
  group_by(Pair, PH) %>%
  reframe(lag_stats(Spread))

################################################################################
# 4.3 Prices and Forecast Residual Load
################################################################################

dependence <- eligible_spreads %>%
  group_by(Pair) %>%
  summarise(
    PricePearson = safe_cor(Price_A, Price_B),
    PriceSpearman = safe_cor(Price_A, Price_B, "spearman"),
    SpreadRLPearson = safe_cor(Spread, RL_Diff),
    SpreadRLSpearman = safe_cor(Spread, RL_Diff, "spearman"),
    LocalPriceRL = safe_cor(Price_A, RL_A),
    DEPriceRL = safe_cor(Price_B, RL_B),
    .groups = "drop"
  )

################################################################################
# 4.4 Empirical Tail Risk by Delivery Hour
################################################################################

# A positive loss is a local premium. Negating the spread reverses the exposure.
# Empirical ES includes only the fraction of ties at VaR needed to fill the tail.
emp_var <- function(x, level) {
  quantile(x, level, type = 1, names = FALSE)
}

emp_es <- function(x, level) {
  v <- emp_var(x, level)
  v + mean(pmax(x - v, 0)) / (1 - level)
}

tail_stats_by_ph <- eligible_spreads %>%
  group_by(Pair, PH) %>%
  summarise(
    N = n(),
    LocalCostVaR95 = emp_var(Loss, 0.95),
    LocalCostES95 = emp_es(Loss, 0.95),
    ReverseCostVaR95 = emp_var(-Loss, 0.95),
    ReverseCostES95 = emp_es(-Loss, 0.95),
    LocalCostVaR99 = emp_var(Loss, 0.99),
    LocalCostES99 = emp_es(Loss, 0.99),
    ReverseCostVaR99 = emp_var(-Loss, 0.99),
    ReverseCostES99 = emp_es(-Loss, 0.99),
    .groups = "drop"
  )


################################################################################
# 5. FIGURE 3.5
################################################################################

################################################################################
# 5.1 Spread Standard Deviations by Delivery Hour
################################################################################

draw_spread_sd <- function(data) {
  old <- par(no.readonly = TRUE)
  on.exit(par(old))

  labels <- c("DK1-DE", "DK2-DE", "BE-DE", "NL-DE", "FR-DE")
  hourly <- data %>%
    select(PH, Pair, SD) %>%
    pivot_wider(names_from = Pair, values_from = SD) %>%
    arrange(PH)

  series <- as.matrix(hourly[labels])
  cols <- c("black", "#0000CD", "#CD0000", "#006400", "#6A3D9A")
  marks <- c(1, 2, 0, 16, 5)
  types <- 1:5
  ticks <- pretty(range(series), n = 5)

  par(
    mfrow = c(1, 1), mar = c(3.8, 4.15, 2.4, 0.75), oma = rep(0, 4),
    family = "sans", bty = "o", las = 1, mgp = c(2.38, 0.62, 0),
    tcl = -0.3, xaxs = "i", yaxs = "i"
  )
  plot(
    1:24, series[, 1], type = "n", axes = FALSE,
    xlim = c(0.45, 24.55), ylim = range(ticks),
    xlab = "Delivery hour", ylab = "Spread standard deviation (EUR/MWh)"
  )
  axis(1, at = 1:24, cex.axis = 0.9)
  axis(2, at = ticks, cex.axis = 0.9)
  box()
  matlines(1:24, series, col = cols, lty = types, lwd = 1.35)
  matpoints(1:24, series, col = cols, pch = marks, cex = 0.77)
  legend(
    "top", inset = c(0, -0.135), xpd = NA, bty = "n", horiz = TRUE,
    legend = paste0(labels, "   "), col = cols, pch = marks,
    lwd = 1.35, lty = types, seg.len = 2.1, cex = 0.92
  )
}

################################################################################
# 5.2 Export for Overleaf
################################################################################

figure_file <- file.path(path_figures, "C3_figure_5.jpeg")

jpeg(figure_file, width = 8, height = 4.5, units = "in", res = 440,
     pointsize = 11, quality = 98, bg = "white")
tryCatch(draw_spread_sd(spread_ph), finally = dev.off())


################################################################################
# 6. OUTPUTS
################################################################################

################################################################################
# 6.1 Tables and Run Summary
################################################################################

# Keep the original table numbers so the paths agree with the archived run.
tables <- list(
  "00_InputManifest" = input_manifest,
  "00_InputValidation" = input_validation,
  "01_PriceDescriptiveStatistics" = price_stats,
  "02_SpreadDescriptiveStatistics" = spread_stats,
  "07_SpreadIntradaySeasonality" = spread_ph,
  "10_PriceDailyLagCorrelations" = price_lags,
  "11_SpreadDailyLagCorrelations" = spread_lags,
  "12_ModelObservationsByPowerHour" = model_counts,
  "14_ResidualLoadAndPriceDependence" = dependence,
  "18_TwoSidedTailRiskByPowerHour" = tail_stats_by_ph
)

stylised_facts_summary <- data.frame(
  EstimationDays = length(dates),
  MarketZones = length(zones),
  MarketPairs = length(pairs),
  PairHourSeries = nrow(spread_ph),
  ModellingGridPriceRows = nrow(prices_is),
  ModellingGridSpreadRows = nrow(spreads_is),
  EligibleSpreadRows = nrow(eligible_spreads),
  TablesExported = length(tables) + 1L,
  FiguresExported = 1L,
  EmpiricalResolution = "Hourly",
  EvaluationSampleUsed = FALSE,
  AdditionalModelEstimation = FALSE
)

tables[["30_StylisedFactsSummary"]] <- stylised_facts_summary
table_files <- file.path(path_tables, paste0(names(tables), ".csv"))
for (i in seq_along(tables)) {
  write_csv(tables[[i]], table_files[i])
}

################################################################################
# 6.2 Checkpoint and Completion Record
################################################################################

checkpoint_file <- file.path(path_checkpoints, "StylisedFactsCheckpoint.rds")
saveRDS(
  list(
    Summary = stylised_facts_summary,
    InputManifest = input_manifest,
    InputValidation = input_validation,
    PriceStatistics = price_stats,
    SpreadStatistics = spread_stats,
    SpreadIntradaySeasonality = spread_ph,
    PriceDailyLagCorrelations = price_lags,
    SpreadDailyLagCorrelations = spread_lags,
    ModelCounts = model_counts,
    PriceAndResidualLoadDependence = dependence,
    TwoSidedTailRiskByHour = tail_stats_by_ph
  ),
  checkpoint_file
)

session_file <- file.path(path_results, "SessionInfo.txt")
capture.output(sessionInfo(), file = session_file)

outputs <- c(table_files, figure_file, checkpoint_file, session_file)
stopifnot(
  all(file.exists(outputs)),
  all(file.size(outputs) > 0),
  identical(unname(tools::md5sum(required_rds)), input_manifest$MD5)
)

write_csv(
  tibble(
    Script = "01_StylizedFacts",
    Completed = TRUE,
    ForecastCutoff = "12:00:00",
    InputElectricityMD5 = input_manifest$MD5[1],
    InputSpreadsMD5 = input_manifest$MD5[2],
    Finished = format(Sys.time(), tz = "UTC", usetz = TRUE)
  ),
  completion_01
)

stylised_facts_completed <- TRUE

################################################################################
# 6.3 Console Output
################################################################################

# Round only the console display. The CSV files retain full precision.
cat("\nTable 3.3 | In-sample prices (EUR/MWh)\n")
print(as.data.frame(price_stats %>% mutate(across(Mean:Max, ~ round(.x, 2)))),
      row.names = FALSE)

cat("\nTable 3.4 | In-sample spreads (EUR/MWh) and zero spreads (%)\n")
print(as.data.frame(spread_stats %>% mutate(across(where(is.double), ~ round(.x, 2)))),
      row.names = FALSE)
cat(sprintf(
  "\n%d estimation dates, %d spread series and %s eligible observations.\n",
  length(dates), nrow(spread_ph), format(nrow(eligible_spreads), big.mark = ",")
))
cat("Figure 3.5 saved to", figure_file, "\n")
cat(sprintf(
  "Runtime: %.2f seconds.\n",
  as.numeric(difftime(Sys.time(), stylised_facts_start, units = "secs"))
))

if (interactive()) {
  tryCatch(draw_spread_sd(spread_ph), error = function(e) {
    message("Figure saved. RStudio preview unavailable. ", conditionMessage(e))
  })
}
