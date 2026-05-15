# Compute the Emax from a CCP matrix under logit errors

Given a matrix of conditional choice probabilities P(a\|s), the
integrated expected maximum utility (Emax) is: \$\$W(s) = \sum_a
P(a\|s)\\\[v(s,a) - \log P(a\|s)\]\$\$ where v(s,a) = u(s,a) + beta \*
EV(s,a). This uses Hotz-Miller's inversion: log P(a\|s) - log P(a_0\|s)
= v(s,a) - v(s,a_0), so with action a_0 = 1 as the normalisation:
\$\$v(s,a) - v(s,1) = \log P(a\|s) - \log P(a_0\|s)\$\$ Combined with
the logit Emax formula, the full expression simplifies to: \$\$W(s) =
v(s,1) - \log P(1\|s) + \gamma\$\$ which only requires the normalised
value of the reference action.

## Usage

``` r
ccp_emax_hm(v_ref, p_ref)
```

## Arguments

- v_ref:

  Numeric vector of length S. Choice-specific value of the reference
  action (a = 1).

- p_ref:

  Numeric vector of length S. CCP of the reference action.

## Value

Numeric vector of length S. The Emax W(s).
