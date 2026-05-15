# Parse and validate a DDC formula against the data

Extends \[check_formula()\] by also verifying that every variable named
in the formula is present in \`data\`.

## Usage

``` r
parse_ddcm_formula(formula, data, require_time = FALSE)
```

## Arguments

- formula:

  A formula of the form \`choice ~ sv1 + sv2 \| time_var\`.

- data:

  A data.table (already coerced by \[check_data()\]).

- require_time:

  Logical. If \`TRUE\`, error when the formula omits \`\| time_var\`.
  Default \`FALSE\`.

## Value

The same named list returned by \[check_formula()\]: \`list(choice,
state_vars, time_var)\`.
