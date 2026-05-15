# Extract the value function from a fitted DDC model

Returns the ex-ante value function \\V(s)\\ or the choice-specific
(conditional) value functions \\V_k(s)\\ stored in or derived from the
fitted model.

## Usage

``` r
value_function(object, ...)

# S3 method for class 'ddcm'
value_function(object, which = c("ex_ante", "conditional"), ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- ...:

  Additional arguments passed to methods.

- which:

  Character. \`"ex_ante"\` (default) returns the ex-ante value function
  \\V(s) = E\_\varepsilon\[\max_a v_a(s) + \varepsilon_a\]\\, which is
  the value stored directly in \`object\$V\`. \`"conditional"\` returns
  the choice-specific value functions \\V_k(s) = u_k(s) + \beta
  \sum\_{s'} P_k(s,s')\\V(s')\\.

## Value

See \[value_function.ddcm()\].

\* \`which = "ex_ante"\` — numeric vector of length S (infinite horizon)
or S \\\times\\ T matrix (finite horizon). \* \`which = "conditional"\`
— S \\\times\\ K matrix with action labels as column names (infinite
horizon) or a list of T such matrices (finite horizon).
