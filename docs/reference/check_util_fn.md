# Validate a utility function or specification

Thin wrapper around \[check_util_spec()\] that accepts all three utility
specification styles — function, formula, or named list of formulas —
and throws a descriptive \`"ddcm_error"\` for anything else. The actual
conversion to a standard function is deferred to \[make_util_fn()\],
which requires the state space and action levels that are not yet
available at early validation time.

## Usage

``` r
check_util_fn(util_fn)
```

## Arguments

- util_fn:

  Object to validate. Passed unchanged to \[check_util_spec()\].

## Value

Invisibly returns the spec type string (\`"function"\`, \`"formula"\`,
or \`"list"\`).
