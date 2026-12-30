################################################################################
# 00 DATA PREPARATION
################################################################################

# Thesis:
# Dynamic Tail Dependence and Hedging of Electricity Area-Price
# Risk in European Day-Ahead Markets.
#
# Purpose:
# Match day-ahead prices with forecasts of load, wind and solar generation.
# Calculate residual load for each of the six bidding zones and construct
# five hourly area-price spreads.
#
# Estimation sample:
# 01 January 2024 - 31 December 2025.
#
# Evaluation sample:
# 01 January 2026 - 06 November 2026.
#
# Empirical resolution:
# The price series are hourly throughout the sample. The export contains
# no individual quarter-hourly prices after the introduction of 15-minute
# market time units on 01 October 2025.
#
# Delivery times:
# We use 24 hourly observations per day in Copenhagen time. We interpolate
# the missing hour in spring and average the repeated hour in autumn.
# Both adjusted hours are excluded from the main forecast evaluation.
#
# Spread definition:
# Local day-ahead price minus the price in the Germany-Luxembourg
# bidding zone (EUR/MWh).
#
# Inputs:
# 01_RawData/actuals.csv
# 01_RawData/forecasts.csv
# 01_RawData/metadata.csv
#
# Outputs:
# 02_ProcessedData/electricity_data.rds
# 02_ProcessedData/spreads_clean.rds
################################################################################


################################################################################
# 1. SETUP
################################################################################

################################################################################
# 1.1 Working Directory
################################################################################

# Run from the project folder containing 01_RawData/.
run_started <- Sys.time()
project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
Sys.setenv(THESIS_PROJECT_ROOT = project_root)

################################################################################
# 1.2 Packages
################################################################################

required_packages <- c("tidyverse", "lubridate")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop("Install missing packages: ", paste(missing_packages, collapse = ", "))
}

library(tidyverse)
library(lubridate)

################################################################################
# 1.3 Project Folders
################################################################################

path_raw         <- "01_RawData"
path_processed   <- "02_ProcessedData"
path_scripts     <- "03_Scripts"
path_results     <- "04_Results"
path_literature  <- "05_Literature"
path_checkpoints <- "06_Checkpoints"
path_logs        <- "07_Logs"

# Later scripts read the reports and logs under the name 00_DataPrep.
path_dataprep <- file.path(path_results, "00_DataPrep")

output_directories <- c(
  path_processed,
  path_dataprep,
  path_checkpoints,
  path_logs
)

for (directory in output_directories) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

stopifnot(dir.exists(path_raw))

################################################################################
# 1.4 Completion Record
################################################################################

# A failed run must not leave the previous run marked as complete.
completion_file <- file.path(path_logs, "00_DataPrep_Completed.csv")

if (file.exists(completion_file)) {
  unlink(completion_file)
}

################################################################################
# 1.5 Bidding Zones and Delivery Hours
################################################################################

# DE denotes the Germany-Luxembourg bidding zone.
zones <- c("DK1", "DK2", "DE", "BE", "NL", "FR")
reference_zone <- "DE"
comparison_zones <- c("DK1", "DK2", "NL", "BE", "FR")
market_pairs <- paste(comparison_zones, reference_zone, sep = "-")

delivery_hours <- 1:24
fundamentals <- c("Load", "Wind", "Solar")

n_zones <- length(zones)
n_pairs <- length(comparison_zones)
stopifnot(n_zones == 6L, n_pairs == 5L)

################################################################################
# 1.6 Sample Periods
################################################################################

sample_start <- as.Date("2024-01-01")
sample_end   <- as.Date("2026-11-06")

is_start <- as.Date("2024-01-01")
is_end   <- as.Date("2025-12-31")

oos_start <- as.Date("2026-01-01")
oos_end   <- as.Date("2026-11-06")

is_dates <- seq.Date(is_start, is_end, by = "day")
oos_dates <- seq.Date(oos_start, oos_end, by = "day")

stopifnot(
  length(is_dates) == 731L,
  length(oos_dates) == 310L,
  is_end + 1 == oos_start
)

################################################################################
# 1.7 Delivery Times and Market Changes
################################################################################

tz_raw <- "UTC"
tz_local <- "Europe/Copenhagen"

# First delivery dates under Nordic flow-based coupling and 15-minute clearing.
flow_based_start <- as.Date("2024-10-30")
mtu15_start <- as.Date("2025-10-01")

# The bidding deadline is noon in Copenhagen on the day before delivery.
cutoff_time <- "12:00:00"

# Spreads within this tolerance count as zero (EUR/MWh).
spread_tol <- 1e-8

################################################################################
# 1.8 Timestamp Columns and Source Frequency
################################################################################

# Set the column names here if the files contain several candidate timestamps.
actuals_time_col   <- NULL
forecasts_time_col <- NULL

# Offsets are in minutes. Zero means the timestamp marks the interval start.
actuals_offset   <- 0
forecasts_offset <- 0

# The frequency can be set to 'hourly' or 'quarter' for each file.
price_resolution    <- "auto"
forecast_resolution <- "auto"

################################################################################
# 1.9 Settings Log
################################################################################

settings <- tibble(
  Setting = c(
    "SampleStart", "SampleEnd",
    "EstimationStart", "EstimationEnd",
    "EvaluationStart", "EvaluationEnd",
    "ForecastCutoff", "LocalTimeZone",
    "FlowBasedStart", "QuarterHourlyStart",
    "SpreadTolerance", "PriceResolution", "ForecastResolution"
  ),
  Value = as.character(c(
    as.character(sample_start), as.character(sample_end),
    as.character(is_start), as.character(is_end),
    as.character(oos_start), as.character(oos_end),
    cutoff_time, tz_local,
    as.character(flow_based_start), as.character(mtu15_start),
    spread_tol, price_resolution, forecast_resolution
  ))
)

write_csv(settings, file.path(path_dataprep, "00_Settings.csv"))


################################################################################
# 2. INPUT FILES AND SERIES SELECTION
################################################################################

################################################################################
# 2.1 Input Files and Checksums
################################################################################

raw_files <- file.path(
  path_raw,
  c("actuals.csv", "forecasts.csv", "metadata.csv")
)

if (!all(file.exists(raw_files))) {
  stop(
    "Missing raw data files: ",
    paste(raw_files[!file.exists(raw_files)], collapse = ", ")
  )
}

raw_input_manifest <- tibble(
  File = basename(raw_files),
  MD5 = unname(tools::md5sum(raw_files)),
  SizeBytes = file.info(raw_files)$size
)

write_csv(
  raw_input_manifest,
  file.path(path_dataprep, "00_RawInputManifest.csv")
)

################################################################################
# 2.2 CSV Import
################################################################################

read_raw <- function(filename) {
  input_file <- file.path(path_raw, filename)
  if (!file.exists(input_file)) {
    stop("Missing input file: ", input_file)
  }

  out <- read_delim(
    input_file,
    delim = NULL,
    col_types = cols(.default = col_character()),
    na = c("", "NA", "NaN", "NULL"),
    show_col_types = FALSE,
    trim_ws = TRUE,
    name_repair = "check_unique"
  )

  if (nrow(problems(out)) > 0L) {
    stop("CSV parsing problems: ", filename)
  }

  return(out)
}

actuals_raw   <- read_raw("actuals.csv")
forecasts_raw <- read_raw("forecasts.csv")
metadata_raw  <- read_raw("metadata.csv")

################################################################################
# 2.3 Source Columns
################################################################################

inventory <- bind_rows(
  tibble(File = "actuals.csv", Column = names(actuals_raw)),
  tibble(File = "forecasts.csv", Column = names(forecasts_raw)),
  tibble(File = "metadata.csv", Column = names(metadata_raw))
)

write_csv(inventory, file.path(path_dataprep, "01_RawColumns.csv"))

################################################################################
# 2.4 Deterministic ECMWF Forecasts
################################################################################

# EQ_ec identifies the deterministic ECMWF forecasts in the Montel export.
forecast_map <- c(
  DK1_Load  = "DK1__load__EQ_ec__MW",
  DK1_Wind  = "DK1__wind_generation__EQ_ec__MW",
  DK1_Solar = "DK1__solar_generation__EQ_ec__MW",
  DK2_Load  = "DK2__load__EQ_ec__MW",
  DK2_Wind  = "DK2__wind_generation__EQ_ec__MW",
  DK2_Solar = "DK2__solar_generation__EQ_ec__MW",
  DE_Load   = "DE__load__EQ_ec__MW",
  DE_Wind   = "DE__wind_generation__EQ_ec__MW",
  DE_Solar  = "DE__solar_generation__EQ_ec__MW",
  BE_Load   = "BE__load__EQ_ec__MW",
  BE_Wind   = "BE__wind_generation__EQ_ec__MW",
  BE_Solar  = "BE__solar_generation__EQ_ec__MW",
  NL_Load   = "NL__load__EQ_ec__MW",
  NL_Wind   = "NL__wind_generation__EQ_ec__MW",
  NL_Solar  = "NL__solar_generation__EQ_ec__MW",
  FR_Load   = "FR__load__EQ_ec__MW",
  FR_Wind   = "FR__wind_generation__EQ_ec__MW",
  FR_Solar  = "FR__solar_generation__EQ_ec__MW"
)

forecast_columns <- names(forecast_map)
missing_forecast_columns <- setdiff(unname(forecast_map), names(forecasts_raw))

if (length(missing_forecast_columns) > 0L) {
  stop(
    "Missing fundamental forecast columns: ",
    paste(missing_forecast_columns, collapse = ", ")
  )
}

stopifnot(length(forecast_map) == 18L)

################################################################################
# 2.5 Day-Ahead Prices
################################################################################

# Reuse the saved price mapping when it exists. Otherwise match the CSV headers.
old_map <- file.path(path_dataprep, "price_Mapping.csv")

if (file.exists(old_map)) {
  m <- read_csv(old_map, show_col_types = FALSE)
  price_map <- setNames(m$Source, m$Target)
} else {
  norm <- tolower(gsub("[^a-zA-Z0-9]+", "_", names(actuals_raw)))

  price_map <- setNames(rep(NA_character_, length(zones)), zones)

  token <- function(p) {
    grepl(paste0("(^|_)(", p, ")(_|$)"), norm)
  }

  for (z in zones) {
    zpat <- if (z == "DE") {
      "de|delu|germany"
    } else {
      tolower(z)
    }

    hit <- norm == tolower(z) | (
      token(zpat) &
        token("day_ahead|dayahead|da|spot|elspot") &
        token("price|prices|spot|elspot") &
        !token(paste(setdiff(tolower(zones), tolower(z)), collapse = "|"))
    )

    if (sum(hit) == 1L) {
      price_map[z] <- names(actuals_raw)[hit]
    }
  }
}

if (
  !setequal(names(price_map), zones) ||
  anyNA(price_map) ||
  anyDuplicated(names(price_map)) ||
  anyDuplicated(unname(price_map)) ||
  any(!unname(price_map) %in% names(actuals_raw))
) {
  print(price_map)
  stop("Price mapping invalid. ", "Inspect actuals.csv and price_Mapping.csv.")
}

write_csv(
  tibble(Target = names(price_map), Source = unname(price_map)),
  old_map
)

write_csv(
  tibble(Target = names(forecast_map), Source = unname(forecast_map)),
  file.path(path_dataprep, "forecast_Mapping.csv")
)


################################################################################
# 3. DELIVERY TIMES AND PRICES
################################################################################

################################################################################
# 3.1 Delivery Timestamp Columns
################################################################################

find_time <- function(data, explicit) {
  if (!is.null(explicit)) {
    stopifnot(explicit %in% names(data))
    return(explicit)
  }

  norm <- gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(names(data))))
  candidates <- c(
    "utc", "hourutc", "hour_utc", "timestamp_utc", "datetime_utc",
    "delivery_utc", "delivery_start_utc", "delivery_start", "delivery_time",
    "delivery_timestamp", "valid_time", "validtime", "value_date", "valuedate",
    "timestamp", "datetime", "date_time", "time"
  )

  hits <- names(data)[norm %in% candidates]
  if (length(hits) != 1L) {
    stop(
      "Specify exact delivery timestamp column in Section 1.8: ",
      paste(hits, collapse = ", ")
    )
  }
  return(hits)
}

################################################################################
# 3.2 UTC Conversion
################################################################################

parse_time <- function(x) {
  suppressWarnings(ymd_hms(x, tz = "UTC", quiet = TRUE, truncated = 1))
}

################################################################################
# 3.3 Numeric Values
################################################################################

parse_value <- function(x) {
  y <- suppressWarnings(parse_double(x))
  if (any(!is.na(x) & (is.na(y) | !is.finite(y)))) {
    stop("Invalid numeric source values.")
  }
  return(y)
}

################################################################################
# 3.4 Delivery Periods
################################################################################

delivery_time <- function(data, col, offset) {
  x <- parse_time(data[[find_time(data, col)]]) + minutes(offset)
  if (anyNA(x)) {
    stop("Missing or invalid delivery timestamp.")
  }
  return(x)
}

actuals_utc <- delivery_time(actuals_raw, actuals_time_col, actuals_offset)
forecasts_utc <- delivery_time(
  forecasts_raw,
  forecasts_time_col,
  forecasts_offset
)

in_sample_range <- function(x) {
  between(as.Date(x, tz = tz_local), sample_start, sample_end)
}

################################################################################
# 3.5 Prices at the Source Frequency
################################################################################

prices_native <- tibble(UTC = actuals_utc) %>%
  bind_cols(
    as_tibble(
      setNames(
        lapply(
          unname(price_map),
          function(nm) {
            parse_value(actuals_raw[[nm]])
          }
        ),
        names(price_map)
      )
    )
  ) %>%
  filter(in_sample_range(UTC)) %>%
  pivot_longer(-UTC, names_to = "Series", values_to = "Value")


################################################################################
# 4. FORECAST ELIGIBILITY
################################################################################

################################################################################
# 4.1 Day-Ahead Bidding Deadline
################################################################################

# The archive applies the 10:00 cutoff on the day before delivery.
# Here we check that issue time <= availability time < noon on that day.
forecast_cutoff <- with_tz(
  as.POSIXct(
    paste(as.Date(forecasts_utc, tz = tz_local) - 1, cutoff_time),
    tz = tz_local
  ),
  "UTC"
)

################################################################################
# 4.2 Issue and Availability Times
################################################################################

audit_forecast <- function(target) {
  source <- unname(forecast_map[target])
  issue_col <- paste0(source, "__issued_at_utc")
  avail_col <- paste0(source, "__available_at_utc")

  if (!all(c(issue_col, avail_col) %in% names(forecasts_raw))) {
    stop("Missing forecast timing columns for ", source)
  }

  value <- parse_value(forecasts_raw[[source]])
  issued <- parse_time(forecasts_raw[[issue_col]])
  available <- parse_time(forecasts_raw[[avail_col]])

  tibble(
    UTC = forecasts_utc,
    Series = target,
    Value = value,
    Issued = issued,
    Available = available,
    Cutoff = forecast_cutoff
  ) %>%
    filter(in_sample_range(UTC)) %>%
    mutate(
      Status = case_when(
        is.na(Value) ~ "Missing forecast",
        is.na(Issued) | is.na(Available) ~ "Unverified timestamp",
        Issued >= Cutoff | Available >= Cutoff ~ "At or after cutoff",
        Available < Issued ~ "Inconsistent timestamps",
        TRUE ~ "Eligible"
      ),
      Value = if_else(Status == "Eligible", Value, NA_real_)
    )
}

################################################################################
# 4.3 Eligibility Reports
################################################################################

forecast_audit <- bind_rows(lapply(forecast_columns, audit_forecast))

audit_summary <- forecast_audit %>%
  count(Series, Status)

write_csv(
  audit_summary,
  file.path(path_dataprep, "02_ForecastAuditSummary.csv")
)

write_csv(
  forecast_audit %>%
    filter(Status != "Eligible") %>%
    select(-Value),
  file.path(path_dataprep, "03_ForecastAuditExceptions.csv")
)

if (!any(forecast_audit$Status == "Eligible")) {
  stop(
    "No eligible forecast vintages found. ",
    "Review the forecast availability reports."
  )
}

forecasts_native <- forecast_audit %>%
  select(UTC, Series, Value)

################################################################################
# 4.4 Duplicate Observations
################################################################################

check_duplicates <- function(x, label) {
  dup <- x %>%
    count(UTC, Series) %>%
    filter(n > 1L)

  write_csv(dup, file.path(path_dataprep, paste0(label, "_Duplicates.csv")))

  if (nrow(dup) > 0L) {
    stop("Duplicate delivery/series keys: ", label)
  }
}

check_duplicates(prices_native, "price")
check_duplicates(forecasts_native, "forecast")


################################################################################
# 5. HOURLY AGGREGATION
################################################################################

################################################################################
# 5.1 Hourly Means
################################################################################

# If a source provides quarter-hourly values, all four must be present.
# We retain negative prices, zeros and spikes.
hourly_aggregate <- function(x, resolution, label) {
  stopifnot(resolution %in% c("auto", "hourly", "quarter"))

  if (any(second(x$UTC) != 0 | !minute(x$UTC) %in% c(0, 15, 30, 45))) {
    stop("Unexpected source resolution: ", label)
  }

  # Infer the frequency separately for each series before and after the reform.
  out <- x %>%
    mutate(
      HourUTC = floor_date(UTC, "hour"),
      Minute = minute(UTC),
      Period = as.integer(as.Date(UTC, tz = tz_local) >= mtu15_start)
    ) %>%
    group_by(Series, Period) %>%
    mutate(
      ExpectedN = case_when(
        resolution == "hourly" ~ 1L,
        resolution == "quarter" ~ 4L,
        any(Minute != 0) ~ 4L,
        TRUE ~ 1L
      )
    ) %>%
    ungroup() %>%
    group_by(Series, UTC = HourUTC) %>%
    summarise(
      ExpectedN = first(ExpectedN),
      N = n(),
      Complete = all(!is.na(Value)) && (
        if (ExpectedN == 4L) {
          setequal(Minute, c(0, 15, 30, 45))
        } else {
          n() == 1L && all(Minute == 0)
        }
      ),
      Value = if (Complete) {
        mean(Value)
      } else {
        NA_real_
      },
      .groups = "drop"
    )

  write_csv(
    out %>%
      count(Series, ExpectedN, N, Complete),
    file.path(path_dataprep, paste0(label, "_Frequency.csv"))
  )

  write_csv(
    out %>%
      filter(!Complete),
    file.path(path_dataprep, paste0(label, "_IncompleteHours.csv"))
  )

  if (
    label == "price" &&
    any(out$ExpectedN == 1L & as.Date(out$UTC, tz = tz_local) >= mtu15_start)
  ) {
    warning("Verify the provider's post-reform hourly price aggregation.")
  }

  return(out)
}

################################################################################
# 5.2 Hourly Prices and Forecasts
################################################################################

price_hourly <- hourly_aggregate(prices_native, price_resolution, "price")
forecast_hourly <- hourly_aggregate(
  forecasts_native,
  forecast_resolution,
  "forecast"
)


################################################################################
# 6. DELIVERY CALENDAR AND DAYLIGHT SAVING TIME
################################################################################

################################################################################
# 6.1 Physical Delivery Hours
################################################################################

# Build the calendar in UTC so the two autumn hours remain distinct.
start_utc <- as.POSIXct(paste(sample_start, "00:00:00"), tz = tz_local)

end_utc <- as.POSIXct(paste(sample_end + 1, "00:00:00"), tz = tz_local)

calendar_utc <- tibble(
  UTC = seq(
    with_tz(start_utc, "UTC"),
    with_tz(end_utc, "UTC") - hours(1),
    by = "hour"
  )
) %>%
  mutate(
    Date = as.Date(UTC, tz = tz_local),
    PH = hour(with_tz(UTC, tz_local)) + 1L
  )

################################################################################
# 6.2 Alignment of Prices and Forecasts
################################################################################

to_wide <- function(x) {
  x %>%
    select(UTC, Series, Value) %>%
    pivot_wider(names_from = Series, values_from = Value)
}

delivery_data <- calendar_utc %>%
  left_join(to_wide(price_hourly), by = "UTC") %>%
  left_join(to_wide(forecast_hourly), by = "UTC")

vars <- c(zones, forecast_columns)

stopifnot(all(vars %in% names(delivery_data)))

################################################################################
# 6.3 Repeated Hour in Autumn
################################################################################

# UTC1 and UTC2 retain the original delivery times for the repeated hour.
daily_slots <- delivery_data %>%
  group_by(Date, PH) %>%
  summarise(
    NPhysicalHours = n(),
    UTC1 = first(UTC),
    UTC2 = UTC[2],
    across(all_of(vars), ~ mean(.x)),
    .groups = "drop"
  )

################################################################################
# 6.4 Missing Hour in Spring
################################################################################

# Interpolate only the missing clock hour. Gaps in the source data stay missing.
electricity_data <- expand_grid(
  Date = seq(sample_start, sample_end, by = "day"),
  PH = 1:24
) %>%
  left_join(daily_slots, by = c("Date", "PH")) %>%
  mutate(NPhysicalHours = replace_na(NPhysicalHours, 0L)) %>%
  arrange(Date, PH) %>%
  group_by(Date) %>%
  mutate(
    DSTAdjusted = NPhysicalHours != 1L,
    DSTAction = case_when(
      NPhysicalHours == 0L ~ "Spring interpolation",
      NPhysicalHours == 2L ~ "Autumn average",
      TRUE ~ "Observed"
    ),
    across(
      all_of(vars),
      ~ if_else(NPhysicalHours == 0L, (lag(.x) + lead(.x)) / 2, .x)
    )
  ) %>%
  ungroup()

################################################################################
# 6.5 Calendar and Market Indicators
################################################################################

# PH01 starts at midnight. Weekdays run from Monday (1) to Sunday (7).
electricity_data <- electricity_data %>%
  mutate(
    Hour = PH - 1L,
    Year = year(Date),
    Month = month(Date),
    DayOfWeek = wday(Date, week_start = 1),
    Weekend = as.integer(DayOfWeek >= 6),
    AuctionDate = Date - 1,
    Sample = if_else(Date < oos_start, "In-sample", "Out-of-sample"),
    PostFlowBased = as.integer(Date >= flow_based_start),
    Post15min = as.integer(Date >= mtu15_start),
    MarketRegime = case_when(
      Date < flow_based_start ~ "Pre-flow-based",
      Date < mtu15_start ~ "Flow-based / hourly",
      TRUE ~ "Flow-based / 15-minute"
    )
  )

################################################################################
# 6.6 Calendar Checks
################################################################################

stopifnot(
  all(electricity_data$NPhysicalHours %in% 0:2),
  all(electricity_data$PH[electricity_data$DSTAdjusted] == 3L),
  all(table(electricity_data$Date) == 24L),
  !anyDuplicated(electricity_data[c("Date", "PH")])
)

dst_adjustments <- electricity_data %>%
  filter(DSTAdjusted) %>%
  select(Date, PH, DSTAction, NPhysicalHours, UTC1, UTC2)

write_csv(dst_adjustments, file.path(path_dataprep, "04_DSTAdjustments.csv"))


################################################################################
# 7. RESIDUAL LOAD AND AREA-PRICE SPREADS
################################################################################

################################################################################
# 7.1 Residual Load
################################################################################

# Residual load (MW) = forecast load - forecast wind - forecast solar.
for (z in zones) {
  electricity_data[[paste0(z, "_RL")]] <-
    electricity_data[[paste0(z, "_Load")]] -
    electricity_data[[paste0(z, "_Wind")]] -
    electricity_data[[paste0(z, "_Solar")]]
}

################################################################################
# 7.2 Prices at the Source Frequency
################################################################################

native_wide <- prices_native %>%
  pivot_wider(names_from = Series, values_from = Value) %>%
  mutate(HourUTC = floor_date(UTC, "hour"))

################################################################################
# 7.3 Spreads and Price Convergence
################################################################################

# A positive spread means that the local price exceeds the reference price.
make_pair <- function(a) {
  b <- reference_zone

  # Count equal hourly prices before adjusting for daylight saving time.
  observed <- delivery_data %>%
    group_by(Date, PH) %>%
    summarise(
      ObservedValidHours = sum(!is.na(.data[[a]]) & !is.na(.data[[b]])),
      ObservedZeroHours = sum(
        abs(.data[[a]] - .data[[b]]) <= spread_tol,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  qa <- price_hourly %>%
    filter(Series == a) %>%
    transmute(UTC, ResA = ExpectedN, ValidA = Complete)

  qb <- price_hourly %>%
    filter(Series == b) %>%
    transmute(UTC, ResB = ExpectedN, ValidB = Complete)

  # Hourly averages can coincide even when quarter-hourly prices differ.
  # From October 2025, the native counts require four prices per zone and hour.
  native_counts <- native_wide %>%
    group_by(UTC = HourUTC) %>%
    summarise(
      N = sum(!is.na(.data[[a]]) & !is.na(.data[[b]])),
      Equal = sum(abs(.data[[a]] - .data[[b]]) <= spread_tol, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(qa, by = "UTC") %>%
    left_join(qb, by = "UTC") %>%
    filter(
      ValidA & ValidB & ResA == ResB & N == ResA,
      (ResA == 4L & as.Date(UTC, tz = tz_local) >= mtu15_start) |
        (ResA == 1L & as.Date(UTC, tz = tz_local) < mtu15_start)
    ) %>%
    inner_join(calendar_utc, by = "UTC") %>%
    group_by(Date, PH) %>%
    summarise(
      NativeValidMTUs = sum(N),
      NativeZeroMTUs = sum(Equal),
      .groups = "drop"
    )

  electricity_data %>%
    transmute(
      Date, PH, Hour, Year, Month, DayOfWeek, Weekend, AuctionDate,
      Sample, PostFlowBased, Post15min, MarketRegime,
      DSTAdjusted, DSTAction, NPhysicalHours, UTC1, UTC2,

      Pair = paste(a, b, sep = "-"),
      Zone_A = a,
      Zone_B = b,

      Price_A = .data[[a]],
      Price_B = .data[[b]],

      Load_A = .data[[paste0(a, "_Load")]],
      Load_B = .data[[paste0(b, "_Load")]],

      Wind_A = .data[[paste0(a, "_Wind")]],
      Wind_B = .data[[paste0(b, "_Wind")]],

      Solar_A = .data[[paste0(a, "_Solar")]],
      Solar_B = .data[[paste0(b, "_Solar")]],

      RL_A = .data[[paste0(a, "_RL")]],
      RL_B = .data[[paste0(b, "_RL")]],
      RL_Diff = RL_A - RL_B,

      SpreadRaw = Price_A - Price_B,
      Converged = as.integer(abs(SpreadRaw) <= spread_tol),
      Spread = if_else(Converged == 1L, 0, SpreadRaw),

      # The loss on a unit exposure to a local premium equals the spread.
      Loss = Spread,

      ObservedConverged = if_else(!DSTAdjusted, Converged, NA_integer_),

      # Keep adjusted hours in the time series, but exclude them from backtests.
      BacktestEligible = !DSTAdjusted & !is.na(Loss)
    ) %>%
    left_join(observed, by = c("Date", "PH")) %>%
    left_join(native_counts, by = c("Date", "PH")) %>%
    mutate(
      across(
        c(
          ObservedValidHours, ObservedZeroHours,
          NativeValidMTUs, NativeZeroMTUs
        ),
        ~ replace_na(.x, 0L)
      )
    )
}

################################################################################
# 7.4 Five Spreads Relative to Germany-Luxembourg
################################################################################

spreads_clean <- bind_rows(lapply(comparison_zones, make_pair)) %>%
  arrange(Pair, PH, Date)


################################################################################
# 8. SAMPLE COVERAGE AND VALIDATION
################################################################################

################################################################################
# 8.1 Expected Sample Sizes
################################################################################

expected_days <- as.integer(sample_end - sample_start + 1)
expected_hours <- 24L * expected_days
expected_spreads <- expected_hours * length(comparison_zones)

expected_is_hours <- length(is_dates) * 24L
expected_oos_hours <- length(oos_dates) * 24L
expected_is_spreads <- expected_is_hours * length(comparison_zones)
expected_oos_spreads <- expected_oos_hours * length(comparison_zones)

stopifnot(
  nrow(electricity_data) == expected_hours,
  nrow(spreads_clean) == expected_spreads,
  !anyDuplicated(electricity_data[c("Date", "PH")]),
  !anyDuplicated(spreads_clean[c("Pair", "Date", "PH")]),
  sum(electricity_data$Sample == "In-sample") == expected_is_hours,
  sum(electricity_data$Sample == "Out-of-sample") == expected_oos_hours,
  sum(spreads_clean$Sample == "In-sample") == expected_is_spreads,
  sum(spreads_clean$Sample == "Out-of-sample") == expected_oos_spreads
)

################################################################################
# 8.2 Missing Values and Estimation Coverage
################################################################################

missing_values <- electricity_data %>%
  group_by(Sample) %>%
  summarise(across(all_of(vars), ~ sum(is.na(.x))), .groups = "drop") %>%
  pivot_longer(-Sample, names_to = "Series", values_to = "Missing")

training_coverage <- electricity_data %>%
  filter(Sample == "In-sample") %>%
  summarise(across(all_of(vars), ~ sum(is.finite(.x)))) %>%
  pivot_longer(everything(), names_to = "Series", values_to = "Usable")

write_csv(
  training_coverage,
  file.path(path_dataprep, "08_TrainingCoverage.csv")
)

################################################################################
# 8.3 Coverage by Sample and Market Pair
################################################################################

sample_coverage <- electricity_data %>%
  group_by(Sample) %>%
  summarise(
    FirstDate = min(Date),
    LastDate = max(Date),
    Days = n_distinct(Date),
    Slots = n(),
    DSTAdjustedSlots = sum(DSTAdjusted),
    .groups = "drop"
  )

pair_coverage <- spreads_clean %>%
  group_by(Pair, Sample) %>%
  summarise(
    Slots = n(),
    ValidSpreads = sum(!is.na(Spread)),
    MissingSpreads = sum(is.na(Spread)),
    ObservedValidHours = sum(ObservedValidHours),
    ObservedZeroHours = sum(ObservedZeroHours),
    NativeValidMTUs = sum(NativeValidMTUs),
    NativeZeroMTUs = sum(NativeZeroMTUs),
    DSTAdjustedSlots = sum(DSTAdjusted),
    BacktestEligible = sum(BacktestEligible),
    .groups = "drop"
  )

################################################################################
# 8.4 Coverage of the 144 Hourly Price Series
################################################################################

market_hour_coverage <- electricity_data %>%
  select(Date, PH, Sample, all_of(zones)) %>%
  pivot_longer(all_of(zones), names_to = "Zone", values_to = "Price") %>%
  group_by(Zone, PH, Sample) %>%
  summarise(
    N = n(),
    Valid = sum(is.finite(Price)),
    Missing = sum(!is.finite(Price)),
    FirstDate = min(Date),
    LastDate = max(Date),
    .groups = "drop"
  )

stopifnot(
  nrow(market_hour_coverage) == length(zones) * 24L * 2L,
  all(
    market_hour_coverage$N[market_hour_coverage$Sample == "In-sample"] == 731L
  ),
  all(
    market_hour_coverage$N[
      market_hour_coverage$Sample == "Out-of-sample"
    ] == 310L
  )
)

write_csv(
  market_hour_coverage,
  file.path(path_dataprep, "09_MarketHourCoverage.csv")
)

################################################################################
# 8.5 Coverage of the 120 Hourly Spread Series
################################################################################

pair_hour_coverage <- spreads_clean %>%
  group_by(Pair, PH, Sample) %>%
  summarise(
    N = n(),
    Valid = sum(is.finite(Spread)),
    Missing = sum(!is.finite(Spread)),
    FirstDate = min(Date),
    LastDate = max(Date),
    .groups = "drop"
  )

stopifnot(
  nrow(pair_hour_coverage) == length(comparison_zones) * 24L * 2L,
  all(pair_hour_coverage$N[pair_hour_coverage$Sample == "In-sample"] == 731L),
  all(
    pair_hour_coverage$N[pair_hour_coverage$Sample == "Out-of-sample"] == 310L
  )
)

write_csv(
  pair_hour_coverage,
  file.path(path_dataprep, "10_PairHourCoverage.csv")
)

################################################################################
# 8.6 Spread Reconstruction
################################################################################

spread_reconstructed <- spreads_clean$Price_A - spreads_clean$Price_B
spread_error <- abs(spreads_clean$Spread - spread_reconstructed)
valid_spread_rows <- is.finite(spread_reconstructed) &
  is.finite(spreads_clean$Spread)

stopifnot(any(valid_spread_rows))

maximum_spread_error <- max(spread_error[valid_spread_rows])

# Allow for rounding when very small spreads are set to zero.
stopifnot(maximum_spread_error <= spread_tol + 1e-12)

################################################################################
# 8.7 Alignment across the Six Bidding Zones
################################################################################

multivariate_input_validation <- electricity_data %>%
  group_by(PH, Sample) %>%
  summarise(
    Observations = n(),
    Markets = length(zones),
    CompleteMarketRows = sum(complete.cases(pick(all_of(zones)))),
    MissingMarketValues = sum(is.na(as.matrix(pick(all_of(zones))))),
    FirstDate = min(Date),
    LastDate = max(Date),
    .groups = "drop"
  )

stopifnot(
  nrow(multivariate_input_validation) == 48L,
  all(multivariate_input_validation$Markets == 6L),
  all(
    multivariate_input_validation$Observations[
      multivariate_input_validation$Sample == "In-sample"
    ] == 731L
  ),
  all(
    multivariate_input_validation$Observations[
      multivariate_input_validation$Sample == "Out-of-sample"
    ] == 310L
  )
)

write_csv(
  multivariate_input_validation,
  file.path(path_dataprep, "11_MultivariateInputValidation.csv")
)

################################################################################
# 8.8 Validation Reports
################################################################################

write_csv(missing_values, file.path(path_dataprep, "05_MissingValues.csv"))

write_csv(sample_coverage, file.path(path_dataprep, "06_SampleCoverage.csv"))

write_csv(pair_coverage, file.path(path_dataprep, "07_PairCoverage.csv"))

capture.output(
  sessionInfo(),
  file = file.path(path_dataprep, "SessionInfo.txt")
)

################################################################################
# 8.9 Data Completeness
################################################################################

# All marginal specifications use the same estimation dates.
if (any(missing_values$Missing > 0L)) {
  stop(
    paste0(
      "Missing price or fundamental observations remain. ",
      "Review 05_MissingValues.csv, ",
      "02_ForecastAuditSummary.csv and ",
      "03_ForecastAuditExceptions.csv. ",
      "No new modelling datasets have been saved. ",
      "Do not use older processed RDS files."
    )
  )
}

stopifnot(
  all(is.finite(as.matrix(electricity_data[, vars]))),
  all(is.finite(spreads_clean$Spread))
)


################################################################################
# 9. PROCESSED DATA AND RUN LOGS
################################################################################

################################################################################
# 9.1 Hourly Data and Spreads
################################################################################

saveRDS(electricity_data, file.path(path_processed, "electricity_data.rds"))

saveRDS(spreads_clean, file.path(path_processed, "spreads_clean.rds"))

################################################################################
# 9.2 Output Checksums
################################################################################

output_files <- file.path(
  path_processed,
  c("electricity_data.rds", "spreads_clean.rds")
)

stopifnot(all(file.exists(output_files)))

output_checksums <- unname(tools::md5sum(output_files))

stopifnot(!anyNA(output_checksums))

################################################################################
# 9.3 Completion Record
################################################################################

completion_record <- tibble(
  File = basename(output_files),
  MD5 = output_checksums,
  ForecastCutoff = cutoff_time,
  Completed = TRUE,
  Started = format(run_started, tz = "UTC", usetz = TRUE),
  Finished = format(Sys.time(), tz = "UTC", usetz = TRUE)
)

write_csv(completion_record, completion_file)

################################################################################
# 9.4 Runtime
################################################################################

run_finished <- Sys.time()
runtime_seconds <- as.numeric(
  difftime(run_finished, run_started, units = "secs")
)

runtime_summary <- tibble(
  Script = "00_DataPrep",
  RuntimeSeconds = runtime_seconds,
  RuntimeMinutes = runtime_seconds / 60,
  Completed = TRUE
)

write_csv(runtime_summary, file.path(path_logs, "00_DataPrep_Runtime.csv"))


################################################################################
# 10. SAMPLE SUMMARY
################################################################################

print(sample_coverage)

cat(sprintf(
  "\nSaved %d hourly rows and %d spread observations in %s.\n",
  nrow(electricity_data), nrow(spreads_clean), path_processed
))
cat(sprintf(
  "Eligible out-of-sample spreads: %d\n",
  sum(spreads_clean$Sample == "Out-of-sample" & spreads_clean$BacktestEligible)
))
