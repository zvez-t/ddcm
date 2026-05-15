# County Business Patterns Entry/Exit Panel (NAICS 722, Midwest 2015–2021)

Establishment counts and payroll for NAICS 722 (Food Services and
Drinking Places) in six Midwestern states (IL, IN, MI, MN, OH, WI) from
the US Census Bureau County Business Patterns, 2015–2021. Used to
calibrate dynamic entry/exit models (Bresnahan–Reiss style).

## Usage

``` r
cbp_entry_exit_raw
```

## Format

\## \`cbp_entry_exit_raw\` A data table and data frame with 2,618 rows
and 6 columns:

- fipscounty:

  Five-digit FIPS county code

- year:

  Survey year (2015–2021)

- estab:

  Number of establishments

- emp:

  Mid-March employment (may be suppressed; NA when missing)

- payann:

  Annual payroll in \$1,000s (may be suppressed; NA when missing)

- state:

  Two-letter state abbreviation

## Source

US Census Bureau, County Business Patterns, public domain (17 U.S.C. §
105). \<https://api.census.gov/data/timeseries/cbp\>
