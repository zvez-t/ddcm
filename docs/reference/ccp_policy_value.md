# Forward iteration of the Bellman equation given a fixed CCP matrix

Evaluates the value function under the \*policy\* implied by \`ccp\`
using the identity (Aguirregabiria & Mira 2002, eq. 8):
\$\$V(s;\\\tilde{P}) = \sum_a \tilde{P}(a\|s)\\\bigl\[u(s,a) -
\log\tilde{P}(a\|s)\bigr\] + \gamma + \beta \sum_a
\tilde{P}(a\|s)\\\sum\_{s'} P(s'\|s,a)\\V(s';\\\tilde{P})\$\$

## Usage

``` r
ccp_policy_value(
  util,
  P,
  ccp,
  beta,
  iterative = NULL,
  tol = 1e-10,
  max_iter = 5000L
)
```

## Arguments

- util:

  S × K numeric matrix.

- P:

  ddcm_transitions object.

- ccp:

  S × K CCP matrix (row-stochastic).

- beta:

  Discount factor.

- iterative:

  Logical. When TRUE (default for S \> 500), use VFI instead of a direct
  linear solve.

- tol:

  Tolerance for the iterative solver. Default \`1e-10\`.

- max_iter:

  Max iterations for the iterative solver.

## Value

Numeric vector of length S — the value function under policy \`ccp\`.

## Details

Solving for V gives a linear system V = c + beta \* A A\[s,s'\] = sum_a
ccp\[s,a\] \* P(a)\[s,s'\]. Solved directly via solve() for small S,
iteratively otherwise.
