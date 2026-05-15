# Finite-horizon DDC solver via backward induction

Solves the T-period problem by iterating the Bellman equation backward
from a terminal value function: \$\$V_t(s) =
\text{emax}\_a\\\bigl\[u_t(s,a) + \beta\\E\[V\_{t+1}(s') \mid
s,a\]\bigr\], \quad t = T, T-1, \ldots, 1.\$\$

## Usage

``` r
bellman_finite(
  util,
  P,
  beta,
  T,
  V_terminal = NULL,
  engine = c("auto", "cpp", "r"),
  error_dist = "ev1"
)
```

## Arguments

- util:

  Either: \* A single numeric matrix (S × K) if utilities are
  time-stationary. \* A length-T list of S × K matrices for time-varying
  utilities \`util\[\[t\]\]\`.

- P:

  A \`ddcm_transitions\` object (or a length-T list of them for
  time-varying transitions).

- beta:

  Numeric scalar in \[0, 1). Discount factor.

- T:

  Positive integer. Number of periods.

- V_terminal:

  Numeric vector of length S giving the terminal period value
  \\V\_{T+1}(s)\\. Defaults to zero (the most common assumption).

- engine:

  Character. One of \`"auto"\` (default), \`"cpp"\`, or \`"r"\`. When
  \`"cpp"\` (or \`"auto"\` with Rcpp compiled in), each
  backward-induction step is executed by the Rcpp/Armadillo kernel for a
  speed gain proportional to T. See \[bellman_operator()\] for full
  details.

- error_dist:

  Character scalar or object from \[make_error_dist()\]. Controls the
  private-information shock distribution used in the period-by- period
  Emax and CCP calculations. Supported values are \`"ev1"\` (default),
  \`"normal"\`, \`"gev"\`, and \`"custom"\`. Non-EV1 distributions
  automatically use the pure-R backward-induction path.

## Value

A named list:

- \`V\`:

  S × T numeric matrix. Column t is \\V_t(s)\\.

- \`ccp\`:

  Length-T list of S × K CCP matrices, one per period.

- \`EV\`:

  Length-T list of S × K EV matrices, one per period.

## See also

\[bellman_operator()\], \[nfxp_solve()\]
