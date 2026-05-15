# Verify that all model-matrix columns are present in theta

Verify that all model-matrix columns are present in theta

## Usage

``` r
.check_util_colnames(col_names, theta_names, spec_type)
```

## Arguments

- col_names:

  Character vector of model-matrix column names.

- theta_names:

  Character vector of names from \`theta_init\`.

- spec_type:

  Character scalar for the error message context.

## Value

Invisibly \`TRUE\`.
