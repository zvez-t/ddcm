# data-raw/hmda-refi.R
#
# Download and prepare HMDA 2020 rate/term refinance application data.
#
# Source:  CFPB / FFIEC Home Mortgage Disclosure Act, public domain
# URL:     https://ffiec.cfpb.gov/data-browser/data/2020/nationwide/
#
# We download refinance applications (action_taken = 1 = origination) for
# the Chicago-Naperville-Elgin, IL-IN-WI MSA (CBSA code 16980), keeping
# a 2,000-row random sample to limit package size.
#
# Output: `hmda_refi_raw`  (~2,000 rows × 7 cols)
#   loan_amount               – loan amount ($thousands)
#   rate_spread               – rate spread above APOR (tenths of a percent, NA if <= 1.5pp)
#   income                    – applicant income ($thousands)
#   loan_to_value_ratio       – combined LTV (integer, NA if not reported)
#   property_value            – property value ($thousands)
#   tract_minority_population_percent – tract-level minority share (0-100)
#   loan_term                 – loan term in months
#
# Usage: source("data-raw/hmda-refi.R")

library(data.table)

# HMDA Data Browser API (2020, Illinois, rate/term refi = loan_purpose 32)
# Filter to originations (action_taken=1) in R after download
url <- paste0(
  "https://ffiec.cfpb.gov/v2/data-browser-api/view/csv?",
  "years=2020&",
  "states=IL&",
  "loan_purposes=32"
)

message("Downloading HMDA 2020 Illinois refinance data...")
tmp <- tempfile(fileext = ".csv")
resp <- httr::GET(url, httr::write_disk(tmp, overwrite = TRUE))
httr::stop_for_status(resp)
dt  <- fread(tmp, select = c(
  "action_taken",
  "loan_amount",
  "rate_spread",
  "income",
  "loan_to_value_ratio",
  "property_value",
  "tract_minority_population_percent",
  "loan_term"
), na.strings = c("NA", "Exempt", ""))

# Keep only originations
dt <- dt[action_taken == 1L]
dt[, action_taken := NULL]

# Basic cleaning
dt <- dt[!is.na(loan_amount) & loan_amount > 0L]
dt <- dt[!is.na(income) & income > 0L]

# Downsample
set.seed(0L)
if (nrow(dt) > 2000L) dt <- dt[sample(.N, 2000L)]

hmda_refi_raw <- dt
message("Rows: ", nrow(hmda_refi_raw))

usethis::use_data(hmda_refi_raw, overwrite = TRUE)
