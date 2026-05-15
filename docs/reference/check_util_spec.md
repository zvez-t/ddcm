# Validate a utility specification

Checks whether \`util_spec\` is one of the three recognised utility
specification styles and returns a character label. Throws a
\`"ddcm_error"\` for anything else.

## Usage

``` r
check_util_spec(util_spec)
```

## Arguments

- util_spec:

  Object to classify. Must be one of:

  Function

  :   \`function(theta, S, K)\` returning an S × K matrix.

  Formula

  :   A single \`formula\` object whose RHS describes a linear utility
      in terms of state features and action indicators.

  Named list

  :   A named list of formulas, one per action, applied to the
      state-feature table only.

## Value

Character scalar: \`"function"\`, \`"formula"\`, or \`"list"\`.
