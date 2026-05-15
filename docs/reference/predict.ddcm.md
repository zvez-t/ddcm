# Predict choice probabilities or state values from a fitted DDC model

Returns either the conditional choice probabilities (CCPs) or the value
function V(s) for a set of observations.

## Usage

``` r
# S3 method for class 'ddcm'
predict(object, newdata = NULL, type = c("prob", "value"), ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- newdata:

  Optional \`data.frame\` or \`data.table\` with the same state
  variables as the training data. If \`NULL\` (default), in-sample
  predictions based on \`object\$state_ids\` are returned.

- type:

  Character. \`"prob"\` (default) returns an \\n \times K\\ matrix of
  predicted choice probabilities. \`"value"\` returns a length-n vector
  of state values V(s).

- ...:

  Ignored.

## Value

\* \`type = "prob"\`: numeric matrix, rows = observations, columns =
actions. Column names are set to the original action levels. \* \`type =
"value"\`: numeric vector of length n.

## Details

For \*\*finite-horizon\*\* models, \`newdata\` must contain the time
variable specified in the formula so that the correct period-t CCP or
value can be extracted. If no time variable is found, period 1 is used
with a warning.

If \`newdata\` contains observations whose state variable values do not
appear in the training state space, the corresponding rows contain
\`NA\` and a warning is issued.
