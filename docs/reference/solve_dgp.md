# Solve the Bellman equation for a structural DGP

Runs the Bellman contraction to convergence, storing the value function,
the conditional choice probabilities (CCPs / policy), and the ergodic
stationary distribution of the CCP-induced Markov chain in the returned
DGP object.

## Usage

``` r
solve_dgp(
  dgp,
  tol = 1e-10,
  max_iter = 10000L,
  inner_algo = "auto",
  engine = "auto",
  opts = NULL,
  ...
)
```

## Arguments

- dgp:

  A \`"ddcm_dgp"\` object created by \[new_dgp()\].

- tol:

  Numeric. Bellman convergence tolerance. Default \`1e-10\`.

- max_iter:

  Integer. Maximum Bellman iterations. Default \`10000L\`.

- inner_algo:

  Character. Inner-loop algorithm for \`bellman_operator()\`. Default
  \`"auto"\`.

- engine:

  Character. Compute engine: \`"auto"\`, \`"cpp"\`, or \`"r"\`. Default
  \`"auto"\`.

- opts:

  Optional \[bellman_opts()\] object. When supplied, provides defaults
  for \`tol\`, \`max_iter\`, \`inner_algo\`, and \`engine\`; any
  explicitly named argument still takes precedence.

- ...:

  Additional arguments passed to \[bellman_operator()\].

## Value

The \`"ddcm_dgp"\` object with \`\$V\`, \`\$ccp\`,
\`\$stationary_dist\`, \`\$iter\`, \`\$converged\`, and \`\$solved =
TRUE\` populated.

## See also

\[new_dgp()\], \[simulate_dgp()\]
