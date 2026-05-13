# data-raw/cps-transitions.R
#
# Download and prepare CPS Basic Monthly 2022 rotation-group panel.
#
# Source:  US Census Bureau, Basic Monthly CPS, public domain (17 U.S.C. § 105)
# URL:     https://www2.census.gov/programs-surveys/cps/datasets/2022/basic/
#
# Process: Extract rotation groups 1-4 (HRMIS 1-4) from January–April 2022.
#          These households are in their first four months of the survey, so
#          we can link them across consecutive months via HRHHID + PULINENO.
#
# Output: `cps_transitions_raw`  (~1,500 worker-months × 7 columns)
#   id          – constructed household×person identifier
#   month       – survey month (1 = Jan 2022, 4 = Apr 2022)
#   employed    – 1 if employed (PEMLR 1-2), 0 otherwise
#   wage_bin    – discretised usual weekly earnings (1-8, NA if not employed)
#   age_bin     – age group (1=16-24, 2=25-34, 3=35-44, 4=45-54, 5=55-64)
#   education   – 0=<HS, 1=HS, 2=some college, 3=BA+
#   rotation    – rotation group (1-4), equals month for balanced panel
#
# Usage: source("data-raw/cps-transitions.R")

library(data.table)

months_labels <- c("jan", "feb", "mar", "apr")
months_nums   <- 1:4
year          <- "2022"

# Column positions from the official 2022 Basic CPS Public Use Record Layout
# (2022_Basic_CPS_Public_Use_Record_Layout_plus_IO_Code_list.txt)
# https://www2.census.gov/programs-surveys/cps/datasets/2022/basic/
#
# HRHHID   1-15   Household identifier part 1 (alphanumeric)
# HRMONTH  16-17  Reference month
# HRMIS    63-64  Month in sample (1-8)   ← NOT 67-68
# HRHHID2  71-75  Household identifier part 2
# PULINENO 147-148 Person line number       ← NOT 76-77
# PRTAGE   122-123 Age (public-use, top-coded)
# PEEDUCA  137-138 Educational attainment
# PEMLR    180-181 Monthly labour force recode (1=employed at work, 2=employed absent)
# PRHRUSL  399-400 Usual weekly hours recode (1-8; universe: PEMLR=1-2)
#            1=0-20h  2=21-34h  3=35-39h  4=40h  5=41-49h  6=50+h  7=variesFT  8=variesPT
#   PRHRUSL is used as the wage-state proxy because weekly-earnings (PTERNWA 527-534)
#   is only collected in outgoing rotations (HRMIS=4 or 8), whereas PRHRUSL is
#   available for all employed persons in all rotation groups.

chr_cols <- c("HRHHID", "HRHHID2")
col_positions <- list(
  HRHHID   = c(1,   15),
  HRMONTH  = c(16,  17),
  HRMIS    = c(63,  64),   # corrected from 67-68
  HRHHID2  = c(71,  75),
  PRTAGE   = c(122, 123),  # corrected from 122-124 (124 is top-code flag)
  PEEDUCA  = c(137, 138),
  PEMLR    = c(180, 181),
  PRHRUSL  = c(399, 400),  # replaces PRERNWA; available for all employed in all rotations
  PULINENO = c(147, 148)   # corrected from 76-77
)

read_cps_month <- function(month_label, month_num) {
  url <- sprintf(
    "https://www2.census.gov/programs-surveys/cps/datasets/%s/basic/%s%spub.dat.gz",
    year, month_label, substr(year, 3, 4)
  )
  tmp <- tempfile(fileext = ".dat.gz")
  message("Downloading ", url)
  download.file(url, tmp, mode = "wb", quiet = TRUE)

  # Read fixed-width file — open connection once
  con   <- gzcon(file(tmp, "rb"))
  lines <- readLines(con)
  close(con)

  dt <- data.table(raw_line = lines)
  for (nm in names(col_positions)) {
    s    <- col_positions[[nm]][1]
    e    <- col_positions[[nm]][2]
    vals <- trimws(substr(dt$raw_line, s, e))
    dt[[nm]] <- if (nm %in% chr_cols) vals else suppressWarnings(as.integer(vals))
  }
  dt[, raw_line := NULL]
  dt[, month := month_num]
  dt
}

months_data <- mapply(read_cps_month,
                      months_labels, months_nums,
                      SIMPLIFY = FALSE)
full_dt <- rbindlist(months_data)

# Keep only rotation groups 1-4 (first 4 months of the 4-8-4 design)
full_dt <- full_dt[HRMIS %in% 1:4]

# Construct person identifier: HRHHID + HRHHID2 + PULINENO
# ID = household ID (already character) + person line number
full_dt[, id := paste0(trimws(HRHHID), "_",
                       trimws(HRHHID2), "_",
                       sprintf("%02d", PULINENO))]

# Age filter: 16-64 (prime working age)
full_dt <- full_dt[PRTAGE >= 16L & PRTAGE <= 64L]

# Derive variables
full_dt[, employed := as.integer(PEMLR %in% 1:2)]

# wage_bin: use PRHRUSL (usual hours recode, 1-8) as the wage-state proxy.
# PRHRUSL is available for all employed persons in all rotation groups.
# Values: 1=0-20h, 2=21-34h, 3=35-39h, 4=40h, 5=41-49h, 6=50+h, 7=varies-FT, 8=varies-PT
# Recode 7 (varies-FT) → 5 and 8 (varies-PT) → 2 to keep a clean 1-6 ordinal scale,
# then stretch to 1-8 by splitting the two largest hour-bins (4=40h → keep; 5=41+h stays).
# Simpler: map directly 1-6 → bins 1-6, 7 → bin 5, 8 → bin 2.
full_dt[, wage_bin := fcase(
  employed == 0L | is.na(PRHRUSL) | PRHRUSL < 1L, NA_integer_,
  PRHRUSL == 1L, 1L,   # 0-20 h
  PRHRUSL == 8L, 2L,   # varies-PT  ≈ part-time
  PRHRUSL == 2L, 3L,   # 21-34 h
  PRHRUSL == 3L, 4L,   # 35-39 h
  PRHRUSL == 4L, 5L,   # 40 h (modal full-time)
  PRHRUSL == 7L, 6L,   # varies-FT  ≈ full-time variable
  PRHRUSL == 5L, 7L,   # 41-49 h
  default =      8L    # 50+ h (PRHRUSL == 6)
)]

full_dt[, age_bin := fcase(
  PRTAGE <= 24L, 1L,
  PRTAGE <= 34L, 2L,
  PRTAGE <= 44L, 3L,
  PRTAGE <= 54L, 4L,
  default =      5L
)]

full_dt[, education := fcase(
  PEEDUCA < 39L, 0L,   # < high school
  PEEDUCA < 43L, 1L,   # high school diploma
  PEEDUCA < 46L, 2L,   # some college / associate
  default =      3L    # BA or above
)]

full_dt[, rotation := HRMIS]

# Keep balanced panel: persons observed in all 4 months (same rotation group)
person_counts <- full_dt[, .N, by = id]
balanced_ids  <- person_counts[N == 4L, id]
panel <- full_dt[id %in% balanced_ids,
                 .(id, month, employed, wage_bin, age_bin, education, rotation)]
setorder(panel, id, month)

# Downsample to ~2000 person-months (500 persons × 4 months) for package size
set.seed(0L)
sample_ids <- sample(unique(panel$id), min(500L, length(unique(panel$id))))
cps_transitions_raw <- panel[id %in% sample_ids]
cps_transitions_raw[, id := as.integer(factor(id))]  # re-encode to integers

message("Rows: ", nrow(cps_transitions_raw),
        "  Persons: ", length(unique(cps_transitions_raw$id)))

usethis::use_data(cps_transitions_raw, overwrite = TRUE)
