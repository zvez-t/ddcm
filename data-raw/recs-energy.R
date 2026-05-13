# data-raw/recs-energy.R
#
# Download and prepare EIA RECS 2020 household energy adoption microdata.
#
# Source:  US Energy Information Administration, Residential Energy Consumption
#          Survey 2020, public domain (US government data)
# URL:     https://www.eia.gov/consumption/residential/data/2020/csv/recs2020_public_v7.csv
#
# We keep residential heating/cooling equipment variables suitable for a DDC
# adoption model:  households choose whether to upgrade their space-heating
# equipment, facing a sunk cost and future energy savings.
#
# Output: `recs_energy_raw`  (~3,000 household rows × 8 cols)
#   hh_id        – household identifier (row index 1..N after subset)
#   yearmade_bin – home vintage bin (1=pre-1950 .. 9=2010+)
#   heating_fuel – main space-heating fuel (1=nat gas, 2=oil, 3=elec, 4=other)
#   equip_age    – approximate heating equipment age bin (1=new .. 4=old)
#   urban        – 1 if urban, 0 if rural
#   sqft_bin     – floor area bin (1=small .. 5=large)
#   has_ac       – 1 if any air conditioning
#   totsqft_en   – conditioned square footage (continuous, for context)
#
# Usage: source("data-raw/recs-energy.R")

library(data.table)

url <- "https://www.eia.gov/consumption/residential/data/2020/csv/recs2020_public_v7.csv"
message("Downloading RECS 2020 microdata (may take a moment)...")
tmp <- tempfile(fileext = ".csv")
download.file(url, tmp, mode = "wb", quiet = FALSE)

# Read only the columns we need (RECS 2020 has ~700 variables)
needed <- c(
  "DOEID",          # household ID
  "YEARMADERANGE",  # home vintage (1-9)
  "FUELHEAT",       # main heating fuel
  "EQUIPAGE",       # heating equipment age (1=< 2 yrs, .. 5=20+ yrs)
  "UATYP10",        # urban/rural (U=urban, R=rural, C=urban cluster)
  "TOTSQFT_EN",     # conditioned sq ft
  "AIRCOND"         # any AC (1=yes, 0=no)
)

dt <- fread(tmp, select = needed, na.strings = c("-2", "-9", "NA", ""))

setnames(dt, c("DOEID", "YEARMADERANGE", "FUELHEAT", "EQUIPAGE",
               "UATYP10", "TOTSQFT_EN", "AIRCOND"),
             c("hh_id", "yearmade_bin", "heating_fuel", "equip_age_raw",
               "urban_str",    "totsqft_en",   "has_ac"))

# Clean and discretise
dt <- dt[!is.na(yearmade_bin) & !is.na(heating_fuel)]

# Pool fuel categories
dt[, heating_fuel := fcase(
  heating_fuel == 1L,  1L,   # natural gas
  heating_fuel == 5L,  2L,   # fuel oil
  heating_fuel == 3L,  3L,   # electricity
  default           =  4L    # wood / other
)]

# Equipment age bins (1=0-4 yrs, 2=5-9, 3=10-19, 4=20+)
dt[, equip_age := fcase(
  equip_age_raw %in% 1:2, 1L,
  equip_age_raw == 3L,    2L,
  equip_age_raw == 4L,    3L,
  default              =  4L
)]

dt[, urban := as.integer(urban_str == "U")]

dt[, sqft_bin := fcase(
  totsqft_en < 800L,  1L,
  totsqft_en < 1400L, 2L,
  totsqft_en < 2000L, 3L,
  totsqft_en < 3000L, 4L,
  default           = 5L
)]

dt <- dt[!is.na(equip_age) & !is.na(urban)]
dt[, hh_id        := seq_len(.N)]
dt[, equip_age_raw := NULL]
dt[, urban_str    := NULL]

# Downsample to 3,000 households
set.seed(0L)
if (nrow(dt) > 3000L) dt <- dt[sample(.N, 3000L)]
setorder(dt, hh_id)

recs_energy_raw <- dt[, .(hh_id, yearmade_bin, heating_fuel,
                           equip_age, urban, sqft_bin, has_ac, totsqft_en)]

message("Rows: ", nrow(recs_energy_raw))
usethis::use_data(recs_energy_raw, overwrite = TRUE)
