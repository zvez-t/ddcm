# Log-sum-exp across actions (the Emax / social surplus function)

For Type I extreme-value (logit) errors the expected maximum utility
over actions, integrating out the private information shock, equals:
\$\$\text{emax}(s) = \log \sum\_{a=1}^{K} \exp\\\bigl(v(s,a)\bigr) +
\gamma\$\$ where \\\gamma \approx 0.5772\\ is the Euler–Mascheroni
constant and \\v(s,a) = u(s,a) + \beta \\ E\[V(s') \mid s, a\]\\ is the
choice-specific value function.

## Usage

``` r
emax_logsum(v)
```

## Arguments

- v:

  Numeric matrix, S rows × K columns. Choice-specific value functions
  \\v(s,a)\\.

## Value

Numeric vector of length S.

## Details

Numerical overflow is avoided by subtracting the row-wise maximum before
exponentiating (the log-sum-exp trick).
