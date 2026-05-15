# Verify best-response conditions at an estimated MPE

For each agent, computes the maximum deviation from the best-response
CCP implied by the estimated payoff parameters and the estimated CCPs of
all other agents. An estimated equilibrium should have \`max_dev \<
tol\`.

## Usage

``` r
check_equilibrium(result, tol = 1e-04)
```

## Arguments

- result:

  A \`ddcm_game\` object from \[ddcm_game()\], or any named list with
  elements \`theta\`, \`ccps\`, \`game\`, \`agent_state_spaces\`,
  \`agent_transitions\`.

- tol:

  Numeric scalar. Tolerance for the max-deviation check. Default
  \`1e-4\`.

## Value

A named list:

- \`max_dev\`:

  Named numeric vector — per-agent maximum CCP deviation.

- \`is_equilibrium\`:

  Logical — all deviations are below \`tol\`.

- \`tol\`:

  The tolerance used.
