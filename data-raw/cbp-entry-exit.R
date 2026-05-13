# data-raw/cbp-entry-exit.R
#
# Download and prepare County Business Patterns entry/exit panel.
#
# Source:  US Census Bureau, County Business Patterns (CBP), public domain
# URL:     https://api.census.gov/data/{year}/cbp
#
# We pull food-service (NAICS 722) annual establishment counts for all
# Midwestern counties (states 17, 18, 26, 27, 39, 55) for 2015–2021.
# Net entry is approximated as ΔESTAB per county-year.
#
# Output: `cbp_entry_exit_raw`  (county × year panel, ~1,200 rows × 6 cols)
#   fips      – 5-digit county FIPS code
#   year      – calendar year (2015..2021)
#   estab     – total food-service establishments (NAICS 722)
#   emp       – employment
#   state     – state FIPS (2-digit)
#   county    – county FIPS (3-digit, within state)
#
# Usage: source("data-raw/cbp-entry-exit.R")

library(data.table)

states_fips <- c("17", "18", "26", "27", "39", "55")  # IL, IN, MI, MN, OH, WI
years       <- 2015:2021
naics       <- "722"   # Food services

fetch_cbp_year <- function(year, state_fips) {
  base <- sprintf(
    "https://api.census.gov/data/%d/cbp?get=NAICS2017,ESTAB,EMP&for=county:*&in=state:%s&NAICS2017=%s",
    year, state_fips, naics
  )
  message("Fetching CBP year=", year, " state=", state_fips)
  resp <- tryCatch(
    jsonlite::fromJSON(base),
    error = function(e) { warning("Failed: ", e$message); NULL }
  )
  if (is.null(resp)) return(NULL)
  df <- as.data.table(resp[-1, , drop = FALSE])
  setnames(df, as.character(resp[1, ]))
  df[, year  := year]
  df[, ESTAB := as.integer(ESTAB)]
  df[, EMP   := as.integer(EMP)]
  df[, fips  := paste0(state, county)]
  df[, .(fips, year, estab = ESTAB, emp = EMP, state, county)]
}

rows <- list()
for (yr in years) {
  for (st in states_fips) {
    r <- fetch_cbp_year(yr, st)
    if (!is.null(r)) rows <- c(rows, list(r))
    Sys.sleep(0.3)  # be polite to the Census API
  }
}

cbp_entry_exit_raw <- rbindlist(rows)
setorder(cbp_entry_exit_raw, fips, year)

message("Rows: ", nrow(cbp_entry_exit_raw),
        "  Counties: ", length(unique(cbp_entry_exit_raw$fips)))

usethis::use_data(cbp_entry_exit_raw, overwrite = TRUE)
