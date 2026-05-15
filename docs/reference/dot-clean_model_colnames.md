# Clean model-matrix column names

Renames \`(Intercept)\` → \`intercept\` so users can refer to the
constant term via a simple unquoted name in \`theta_init\`.

## Usage

``` r
.clean_model_colnames(X)
```

## Arguments

- X:

  A numeric matrix (output of \[stats::model.matrix()\]).

## Value

\`X\` with possibly renamed columns.
