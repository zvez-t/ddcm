# Bin continuous state variables onto a finite grid

Adds an integer column \`{col}\_bin\` to \`dt\` for each element of
\`cols\`. Breakpoints may be specified as an explicit cut-vector
\*\*or\*\* as a single positive integer requesting that many
equal-frequency (quantile) bins.

## Usage

``` r
discretize(dt, cols, breaks, include_lowest = TRUE, right = TRUE)
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\`.

- cols:

  Character vector of column names to discretise.

- breaks:

  Named list. Each element must match a name in \`cols\` and be one of:

  integer \`\>= 2\`

  :   Number of quantile-based bins. Breakpoints are computed via
      \[stats::quantile()\] on the non-missing values.

  numeric vector of length \`\>= 2\`

  :   Explicit boundary cutpoints passed directly to \[base::cut()\].

- include_lowest:

  Logical. Passed to \[base::cut()\]. Defaults to \`TRUE\`.

- right:

  Logical. Passed to \[base::cut()\]. Defaults to \`TRUE\`.

## Value

A copy of \`dt\` (as a \`data.table\`) with additional \`{col}\_bin\`
integer columns. Bin codes are 1-indexed; \`NA\` indicates a value that
falls outside the supplied breakpoints.

## Examples

``` r
if (FALSE) { # \dontrun{
library(data.table)
dt <- data.table(mileage = c(0, 50, 100, 150, 200))
discretize(dt, cols = "mileage", breaks = list(mileage = 5L))
} # }
```
