# Approximate Bellman iteration using a function approximator

Implements the fitted-value-function iteration loop:

1.  Sample M ≤ S grid points from the state space.

2.  Evaluate the exact Bellman operator at those M points.

3.  Fit the approximator \\\hat{V}\_\phi\\ to the M (state, value)
    pairs.

4.  Use \\\hat{V}\_\phi\\ to approximate \\E\[V(s') \| s, a\]\\ at
    \*\*all\*\* S states for the next iteration.

5.  Repeat until \\\\\hat{V}^{(n+1)} - \hat{V}^{(n)}\\\_\infty \<
    \varepsilon\\.

## Usage

``` r
approx_bellman_iterate(
  util,
  P,
  beta,
  approx_vf,
  state_features,
  V_init = NULL,
  error_dist = "ev1",
  seed = 42L
)
```

## Arguments

- util:

  Numeric matrix S × K. Per-period utility.

- P:

  A \`ddcm_transitions\` object.

- beta:

  Discount factor.

- approx_vf:

  Validated \[check_approx_vf()\] specification list.

- state_features:

  Data frame with S rows giving the state features used as predictors
  for the approximator.

- V_init:

  Optional starting value vector of length S.

- error_dist:

  Error distribution spec (passed to \[emax_fn()\]).

- seed:

  Integer random seed for sample-point selection.

## Value

A list with elements:

- \`V\`:

  Numeric vector of length S — the approximate value function at all
  states.

- \`EV\`:

  S × K matrix of expected continuation values.

- \`ccp\`:

  S × K matrix of conditional choice probabilities.

- \`approximator\`:

  The fitted \`"ddcm_vf_approx"\` object.

- \`iter\`:

  Number of iterations.

- \`tol_achieved\`:

  Final sup-norm.

- \`converged\`:

  Logical.
