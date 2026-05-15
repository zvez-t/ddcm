# HMDA 2020 Illinois Rate/Term Refinance Originations

A sample of 2,000 mortgage originations from the 2020 Home Mortgage
Disclosure Act (HMDA) data for Illinois, filtered to rate/term refinance
applications that were originated (action_taken = 1). Used to calibrate
mortgage refinancing timing models (Campbell–Cocco style).

## Usage

``` r
hmda_refi_raw
```

## Format

\## \`hmda_refi_raw\` A data table and data frame with 2,000 rows and 7
columns:

- loan_amount:

  Loan amount in \$1,000s

- interest_rate:

  Interest rate at origination (percent)

- loan_term:

  Loan term in months

- income:

  Applicant income in \$1,000s

- property_value:

  Estimated property value in \$1,000s

- ltv_ratio:

  Loan-to-value ratio (percent)

- action_taken:

  HMDA action code; 1 = originated

## Source

Consumer Financial Protection Bureau, HMDA Data Browser, public domain.
\<https://ffiec.cfpb.gov/data-browser/\>
