# EIA RECS 2020 Residential Heating Equipment Microdata

A sample of 3,000 households from the US Energy Information
Administration Residential Energy Consumption Survey (RECS) 2020
public-use microdata. Contains information on heating equipment type,
fuel, age, and household characteristics. Used to calibrate dynamic
appliance-upgrade models.

## Usage

``` r
recs_energy_raw
```

## Format

\## \`recs_energy_raw\` A data table and data frame with 3,000 rows and
8 columns:

- DOEID:

  Unique household identifier

- REGIONC:

  Census region (1 = Northeast, 2 = Midwest, 3 = South, 4 = West)

- TYPEHUQ:

  Housing unit type (1 = mobile home … 5 = apartment)

- EQUIPM:

  Main space heating equipment type (code)

- FUELHEAT:

  Main heating fuel (code)

- EQUIPAGE:

  Age of main heating equipment (code)

- TOTCSQFT:

  Total conditioned floor space (sq ft)

- NWEIGHT:

  Final sample weight

## Source

US Energy Information Administration, RECS 2020, public domain (17
U.S.C. § 105).
\<https://www.eia.gov/consumption/residential/data/2020/\>
