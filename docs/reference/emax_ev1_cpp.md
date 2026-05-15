# Emax under Type I extreme-value (logit) errors — C++/Armadillo

Computes the integrated expected maximum utility (social surplus
function) for each state row: \$\$\text{Emax}(s) = \log \sum\_{a=1}^{K}
\exp v(s, a) + \gamma\$\$ where \\\gamma \approx 0.5772\\ is the
Euler–Mascheroni constant. Uses the log-sum-exp trick for numerical
stability.

## Usage

``` r
emax_ev1_cpp(v)
```

## Arguments

- v:

  Numeric matrix, S rows × K columns. Choice-specific values \\v(s, a) =
  u(s, a) + \beta\\E\[V(s') \mid s, a\]\\.

## Value

Numeric vector of length S.

## Details

This is the C++ counterpart to \[emax_logsum()\]. It is called by
\[bellman_operator()\] when \`engine = "cpp"\` and is exposed as a
standalone function for Extension 4 (generalised error distributions).
