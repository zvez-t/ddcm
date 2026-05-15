# FDIC Call Reports Community Bank Liquidity Panel (2016 Q1–2022 Q4)

Quarterly balance-sheet data for US community banks with assets between
\\100 million and \\500 million, sourced from the FDIC BankFind Suite
API. Covers 28 quarters from 2016Q1 to 2022Q4. Used to calibrate bank
liquidity management models.

## Usage

``` r
fdic_banks_raw
```

## Format

\## \`fdic_banks_raw\` A data table and data frame with 3,360 rows and 6
columns:

- repdte:

  Report date (YYYYMMDD integer)

- cert:

  FDIC certificate number (bank identifier)

- asset:

  Total assets in \$1,000s

- sc:

  Total securities in \$1,000s

- lnlsnet:

  Net loans and leases in \$1,000s

- eqtot:

  Total equity capital in \$1,000s

## Source

FDIC BankFind Suite API, public domain (17 U.S.C. § 105).
\<https://banks.data.fdic.gov/api/\>
