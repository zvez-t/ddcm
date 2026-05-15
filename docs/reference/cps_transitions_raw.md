# CPS Basic Monthly 2022 Employment Transition Panel

Rotation-group panel constructed from the US Census Bureau Current
Population Survey (CPS) Basic Monthly files, January–April 2022.
Households in rotation groups 1–4 (their first four survey months) are
linked across months via household and person identifiers, providing
consecutive employment-state observations per worker.

## Usage

``` r
cps_transitions_raw
```

## Format

\## \`cps_transitions_raw\` A data table and data frame with up to 2,000
rows and 7 columns:

- id:

  Integer person identifier (re-encoded from HRHHID × PULINENO)

- month:

  Survey month (1 = January 2022, …, 4 = April 2022)

- employed:

  1 if employed (PEMLR 1–2), 0 otherwise

- wage_bin:

  Discretised usual weekly earnings, bins 1–8 (NA if not employed)

- age_bin:

  Age group: 1 = 16–24, 2 = 25–34, 3 = 35–44, 4 = 45–54, 5 = 55–64

- education:

  Education: 0 = \<HS, 1 = HS diploma, 2 = some college, 3 = BA+

- rotation:

  Rotation group (1–4), equals month offset within first wave

## Source

US Census Bureau, CPS Basic Monthly, public domain (17 U.S.C. § 105).
\<https://www2.census.gov/programs-surveys/cps/datasets/2022/basic/\>
