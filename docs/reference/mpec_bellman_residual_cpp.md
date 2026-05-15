# Bellman residual for MPEC (C++/Armadillo, dense transitions)

Computes the Bellman operator residual \\r(V,\theta) = V -
\mathcal{T}(V;\theta)\\, where \$\$\mathcal{T}(V;\theta)(s) = \log
\sum_a \exp\\\bigl\[u_a(s;\theta) + \beta \sum\_{s'}
P_a(s,s')\\V(s')\bigr\] + \gamma\$\$

## Usage

``` r
mpec_bellman_residual_cpp(V_r, util_r, P_list, beta)
```

## Arguments

- V_r:

  Numeric vector of length S. Current value function.

- util_r:

  Numeric matrix, S × K. Per-period utilities at the current parameter
  vector.

- P_list:

  R \`list\` of K dense numeric matrices, each S × S. Transition
  probability matrices (pre-converted from `dgCMatrix`).

- beta:

  Numeric scalar. Discount factor in \\\[0, 1)\\.

## Value

Numeric vector of length S — the Bellman residual \\V -
\mathcal{T}(V;\theta)\\.

## Details

The function accepts \*\*dense\*\* transition matrices (as an R \`list\`
of \`matrix\` objects) because the MPEC solver pre-converts the sparse
\`dgCMatrix\` objects once before the optimisation loop.
