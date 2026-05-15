# Analytical gradient of the log-likelihood with respect to V (MPEC)

Computes \$\$\frac{\partial \ell}{\partial V(s')} = \beta \sum_a
P_a(\cdot, s')^\top \cdot \text{score}(\cdot, a)\$\$ where
\$\$\text{score}(s, a) = C(s, a) - N(s)\\\hat P(a \mid s)\$\$ and
\\C(s,a)\\ is the count of observations with state \\s\\ and action
\\a\\, \\N(s)\\ is the total count in state \\s\\, and \\\hat P(a \mid
s)\\ is the logit CCP implied by the current choice-specific value
matrix `v`.

## Usage

``` r
mpec_loglik_grad_V_cpp(v_r, P_list, obs_state, obs_action, beta)
```

## Arguments

- v_r:

  Numeric matrix, S × K. Choice-specific values \\v(s, a) = u(s, a) +
  \beta E\[V(s') \mid s, a\]\\.

- P_list:

  R \`list\` of K dense numeric matrices (S × S each).

- obs_state:

  Integer vector (1-based), length N. Observed state indices.

- obs_action:

  Integer vector (1-based), length N. Observed action indices.

- beta:

  Numeric scalar. Discount factor.

## Value

Numeric vector of length S — the analytical gradient \\\partial \ell /
\partial V\\.

## Details

This analytical gradient is used in the MPEC objective (as the
V-component of the gradient of \\-\ell\\) to avoid one extra round of
finite-difference evaluations for the V block.
