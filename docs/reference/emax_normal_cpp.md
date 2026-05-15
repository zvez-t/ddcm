# Emax under normal errors — Monte Carlo simulation

Estimates the integrated expected maximum utility for iid Normal(0,
sigma^2) private information shocks via crude Monte Carlo:
\$\$\text{Emax}(s) \approx \frac{1}{R} \sum\_{r=1}^{R}
\max\_{a=1}^{K}\\\bigl\[v(s,a) + \varepsilon_a^{(r)}\bigr\]\$\$ where
\\\varepsilon^{(r)} \sim \mathcal{N}(0, \sigma^2 I_K)\\.

## Usage

``` r
emax_normal_cpp(v, R = 500L, sigma = 1, seed = 42L)
```

## Arguments

- v:

  Numeric matrix, S × K. Choice-specific values.

- R:

  Number of Monte Carlo draws. Default \`500\`.

- sigma:

  Standard deviation of the normal shock. Default \`1.0\`.

- seed:

  Integer random seed (set via R's \`set.seed()\` before the call). The
  value is forwarded to \`set.seed()\` internally when non-negative;
  pass \`seed = -1L\` to leave R's current RNG state untouched.

## Value

Numeric vector of length S.

## Details

The draw matrix (R × K) is generated once with a fixed Armadillo seed so
repeated calls at the same \`seed\` return identical results. Antithetic
variates (first R/2 rows plus their negatives) halve the MC variance.
