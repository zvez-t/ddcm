# Emax (social surplus) — dispatches on error distribution

Computes the expected maximum utility \\E\max_a \[v(s,a) +
\varepsilon_a\]\\ for each state row of \`v\`, using the specified error
distribution.

## Usage

``` r
emax_fn(v, error_dist = "ev1", ...)
```

## Arguments

- v:

  Numeric matrix, S rows × K columns. Choice-specific values \\v(s,a) =
  u(s,a) + \beta E\[V(s') \mid s,a\]\\.

- error_dist:

  Character scalar or list from \[make_error_dist()\]. Default
  \`"ev1"\`.

- ...:

  Additional arguments forwarded to the active back-end.

## Value

Numeric vector of length S.

## Details

\| \`error_dist\` \| Formula \| \|—\|—\| \| \`"ev1"\` \| \\\log \sum_a
\exp v_a + \gamma\\ (analytic) \| \| \`"normal"\` \| \\(1/R) \sum_r
\max_a (v_a + \varepsilon_a^{(r)})\\ (MC) \| \| \`"gev"\` \| \\\lambda
\log \sum_a \exp(v_a/\lambda) + \gamma\\ (analytic) \| \| \`"custom"\`
\| User-supplied function in \`error_dist\$emax_fn\` \|

## See also

\[ccp_fn()\], \[make_error_dist()\], \[emax_logsum()\]
