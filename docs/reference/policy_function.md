# Extract the policy function from a fitted DDC model

Returns either the full stochastic policy (conditional choice
probabilities) or the deterministic argmax policy for all states.

## Usage

``` r
policy_function(object, ...)

# S3 method for class 'ddcm'
policy_function(object, type = c("stochastic", "deterministic"), ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- ...:

  Additional arguments passed to methods.

- type:

  Character. \* \`"stochastic"\` (default) — returns the S \\\times\\ K
  CCP matrix (or a list of T matrices for finite horizon). \*
  \`"deterministic"\` — returns a named character vector of length S
  giving the highest-probability action label for each state (or a list
  of T such vectors for finite horizon).

## Value

See \[policy_function.ddcm()\].

\* \`type = "stochastic"\`: S \\\times\\ K matrix or list of T matrices.
\* \`type = "deterministic"\`: Named character vector or list of T
vectors.
