# data-raw/fdic-banks.R
#
# Download and prepare FDIC Call Report liquidity panel.
#
# Source:  FDIC BankFind Suite API, public domain (US government data)
# URL:     https://api.fdic.gov/banks/financials
#
# We pull quarterly financials for community banks with
# $100M–$500M in total assets, 2016 Q1 – 2022 Q4.
# These are small enough to face meaningful liquidity management decisions.
#
# Output: `fdic_banks_raw`  (bank × quarter panel, ~3,000 rows × 6 cols)
#   cert        – FDIC certificate number (bank identifier)
#   quarter     – YYYYMM end-of-quarter date
#   asset       – total assets ($thousands)
#   securities  – investment securities ($thousands, proxy for liquid assets)
#   net_loans   – net loans and leases ($thousands)
#   eqtot       – total equity capital ($thousands)
#
# Usage: source("data-raw/fdic-banks.R")

library(data.table)
library(jsonlite)

quarters <- c(
  "20160331", "20160630", "20160930", "20161231",
  "20170331", "20170630", "20170930", "20171231",
  "20180331", "20180630", "20180930", "20181231",
  "20190331", "20190630", "20190930", "20191231",
  "20200331", "20200630", "20200930", "20201231",
  "20210331", "20210630", "20210930", "20211231",
  "20220331", "20220630", "20220930", "20221231"
)

fetch_fdic_quarter <- function(repdte) {
  base_url <- paste0(
    "https://api.fdic.gov/banks/financials?",
    "filters=REPDTE:", repdte, "%20AND%20ASSET:[100000%20TO%20500000]",
    "&fields=REPDTE,CERT,ASSET,SC,LNLSNET,EQTOT",
    "&limit=10000&offset=0"
  )
  message("FDIC quarter: ", repdte)
  resp <- tryCatch(fromJSON(base_url), error = function(e) NULL)
  if (is.null(resp) || is.null(resp$data)) return(NULL)
  as.data.table(resp$data$data)
}

rows <- lapply(quarters, fetch_fdic_quarter)
rows <- Filter(Negate(is.null), rows)
dt   <- rbindlist(rows, fill = TRUE)

# Coerce numeric
for (col in c("ASSET", "SC", "LNLSNET", "EQTOT")) {
  dt[[col]] <- as.numeric(dt[[col]])
}
dt[, CERT    := as.integer(CERT)]
dt[, quarter := as.integer(REPDTE)]
dt[, REPDTE  := NULL]
setnames(dt, c("CERT", "ASSET", "SC",       "LNLSNET",  "EQTOT"),
             c("cert", "asset",  "securities", "net_loans", "eqtot"))

# Keep only banks that appear in all 28 quarters
cert_counts <- dt[, .N, by = cert]
balanced    <- cert_counts[N == 28L, cert]
set.seed(0L)
sample_certs <- sample(balanced, min(120L, length(balanced)))
fdic_banks_raw <- dt[cert %in% sample_certs]

message("Rows: ", nrow(fdic_banks_raw),
        "  Banks: ", length(unique(fdic_banks_raw$cert)))

usethis::use_data(fdic_banks_raw, overwrite = TRUE)
