# Impute missing time periods in an unbalanced panel

Detects gaps in the integer time sequence within each panel unit,
inserts the missing rows, and linearly interpolates all numeric columns
across the gaps using \[stats::approx()\] with \`rule = 2\` (constant
extrapolation beyond the observed time range of each unit).

Non-numeric columns receive \`NA\` for imputed rows and are not
interpolated.

## Usage

``` r
impute_panel(dt, id_var, time_var, method = "linear")
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\`.

- id_var:

  Character scalar: column name identifying panel units.

- time_var:

  Character scalar: column name of the integer time index.

- method:

  Interpolation method passed to \[stats::approx()\]. Currently only
  \`"linear"\` is supported.

## Value

A balanced \`data.table\` with all (id, time) combinations present.
Newly inserted rows have \`NA\` for non-numeric columns and interpolated
values for numeric columns.

## Limitations

Only integer-valued, unit-step (\`step = 1\`) time sequences are
supported. Rescale other time variables to integers before calling this
function.

## Examples

``` r
if (FALSE) { # \dontrun{
library(data.table)
dt <- data.table(id = c(1, 1, 1), t = c(1L, 3L, 5L), x = c(10, 30, 50))
impute_panel(dt, id_var = "id", time_var = "t")
# t = 2 and t = 4 are inserted with x = 20 and x = 40
} # }
```
