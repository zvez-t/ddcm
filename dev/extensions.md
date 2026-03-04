# Extension Roadmap

This document specifies the files, tests, vignette sections, and mathematical
foundations needed to extend `ddcm` across ten major directions.  Extensions
are presented in the order they should be implemented so that each one stands
on the shoulders of the previous ones.

---

## Recommended Implementation Order

```
1. Rcpp acceleration            ← foundational speed layer
2. Custom utility specification ← cleaner interface before everything else
3. MPEC solver                  ← third solver alongside NFXP / CCP
4. Generalised error distribution ← unlocks 5, 8, 9
5. Non-separable / correlated errors ← builds on 4
6. Jointly estimated transition parameters ← builds on 1, 2, 4
7. Approximate value function (GAM / NN) ← builds on 1, 6; unlocks 10
8. Full Bayesian estimation     ← builds on 4, 6
9. Approximate Bayesian (SBI / neural) ← builds on 7 (torch), 8
10. Multi-agent / dynamic games  ← builds on 1, 6, 7
```

The key structural dependency chain is:

```
Rcpp → (everything is faster)
Custom utility → (cleaner interface for joint estimation, Bayes, multi-agent)
Error dist → Non-sep → Bayesian → Approx Bayesian
Joint transitions → Approx VF → Multi-agent
```

---

## Extension 1 — Rcpp Acceleration

### Motivation

The inner Bellman contraction loop and the CCP log-likelihood are both
$O(S^2 K)$ per iteration and pure-R scalar loops.  Moving them to C++ with
`Rcpp` and `RcppArmadillo` yields a 20–100× speed-up on realistic grids and
is a prerequisite for approximate value functions, Bayesian MCMC, and games.

### Mathematics

Bellman contraction (infinite horizon):

$$V^{(n+1)}(s) = \log \sum_a \exp\!\bigl[u_a(s;\theta) + \beta \sum_{s'} P_a(s,s')\,V^{(n)}(s')\bigr]$$

This is an $S$-vector update that requires one dense matrix–vector product
$P_a V$ per action per iteration.  `RcppArmadillo` sparse mat–vec
(`sp_mat * vec`) is ideal.

The log-likelihood contribution of observation $(i,t)$ is:

$$\ell_{it}(\theta) = v_{a_{it}}(s_{it};\theta) - \log \sum_a \exp[v_a(s_{it};\theta)]$$

Both the update and the loglik reduction are embarrassingly vectorisable.

### New files

```
src/
├── bellman.cpp       # bellman_iterate(): sparse P_a %*% V + util, logsumexp
├── loglik.cpp        # ddcm_loglik_cpp(): vectorised CCP log-likelihood
├── emax.cpp          # emax_ev1_cpp(), emax_normal_cpp() — supports Extension 4
└── RcppExports.cpp   # auto-generated
```

### Modified files

| File | Change |
|---|---|
| `R/solver_bellman.R` | Replace pure-R loop with `.Call("bellman_iterate_cpp", ...)` |
| `R/solver_nfxp.R` | Replace inner log-likelihood with `ddcm_loglik_cpp()` |
| `R/solver_ccp.R` | Replace NPL likelihood with C++ version |
| `DESCRIPTION` | Add `LinkingTo: Rcpp, RcppArmadillo`; `Imports: Rcpp` |
| `src/Makevars` | `-O3 -march=native` flags for Armadillo |

### Unit tests — `tests/testthat/test-rcpp.R`

```r
# numerical equivalence: R vs C++ for same inputs
test_that("C++ Bellman matches R reference", { ... })
test_that("C++ loglik matches R reference", { ... })
test_that("C++ handles single-state edge case", { ... })
# performance regression: C++ must be > 5x faster than R on 500-state grid
test_that("C++ Bellman is materially faster than R", { ... })
```

### Vignette addition

New section in `bus-replacement.Rmd`: *"Computational notes"* — benchmark
table showing R vs C++ run times for 10 / 100 / 1,000 state grids.

### Dependencies

None — this is the foundation.

---

## Extension 2 — Custom Utility Specification

### Motivation

Currently `util_fn` is an opaque `function(theta, S, K)` returning an $S
\times K$ matrix.  This works but forces the user to handle state-space
indexing manually.  A formula-based or model-matrix approach makes utility
specification safer, enables automatic gradient computation, and provides a
consistent interface for Bayesian priors (Extension 8) and multi-agent setups
(Extension 10).

### Design

Three specification styles, selected via a new `util_spec` argument:

1. **Function** (existing) — `util_fn = function(theta, S, K) { ... }`.
2. **Linear formula** — `util_fn = ~ cost * miles + RC * replace` where
   variables are columns of the state-space table.  `make_util_fn()` expands
   this to a model matrix and wraps it into the standard function signature.
3. **Named list of per-action formulas** —
   `util_fn = list(keep = ~ cost * miles, replace = ~ cost + RC)`.

### New files

```
R/utility.R          # make_util_fn(), expand_util_formula(), check_util_spec()
```

### Modified files

| File | Change |
|---|---|
| `R/ddcm.R` | `parse_ddcm_formula()` calls `make_util_fn()` when `util_fn` is a formula |
| `R/utils.R` | `check_util_fn()` extended to validate all three spec types |
| `man/` | New `make_util_fn.Rd` |

### Unit tests — `tests/testthat/test-utility.R`

```r
test_that("formula spec produces same output as equivalent function spec", { ... })
test_that("per-action list spec handles different regressors per action", { ... })
test_that("make_util_fn() errors on unknown column names", { ... })
test_that("gradient of make_util_fn() w.r.t. theta is correct (numDeriv)", { ... })
```

### Vignette addition

New section: *"Specifying utility with a formula"* — side-by-side comparison
of function and formula specs for the bus example.

### Dependencies

Extension 1 (Rcpp) — so the expanded model matrix can be passed to C++ efficiently.

---

## Extension 3 — MPEC Solver

### Motivation

NFXP solves the Bellman equation to convergence *inside* every likelihood
call, making the MLE expensive.  Mathematical Programming with Equilibrium
Constraints (Su & Judd, 2012) treats the value function $V$ as a free
variable alongside $\theta$ and enforces the Bellman equation as an equality
constraint.  This moves convergence responsibility to the outer solver and
allows use of interior-point methods that do not require the inner loop.

### Mathematics

$$\max_{\theta,\, V} \; \sum_{i,t} \ell_{it}(\theta, V)$$

$$\text{s.t.} \quad V(s) = \log \sum_a \exp\!\bigl[u_a(s;\theta) + \beta \sum_{s'} P_a(s,s')\,V(s')\bigr] \quad \forall s$$

The constraint vector is the zero residual of the Bellman operator, length
$S$.  The joint variable is $(\theta^\top, V^\top)^\top$ of length $p + S$.

The sparse Jacobian of the constraint can be computed analytically (or via
`numDeriv`) and passed to the solver.

### New files

```
R/solver_mpec.R       # mpec_solve(): builds constraint functions, calls nloptr
```

### Modified files

| File | Change |
|---|---|
| `R/dispatch.R` | `ddcm_dispatch()` recognises `algorithm = "mpec"` |
| `R/ddcm.R` | `check_algorithm()` allows `"mpec"` |
| `DESCRIPTION` | Add `Suggests: nloptr` |
| `man/ddcm_dispatch.Rd` | Document new algorithm option |

### Unit tests — `tests/testthat/test-mpec.R`

```r
test_that("MPEC recovers same theta as NFXP on bus data (tol 1e-4)", { ... })
test_that("Bellman constraint is satisfied at MPEC solution (norm < 1e-6)", { ... })
test_that("MPEC loglik >= NFXP loglik (MPEC is unconstrained in V)", { ... })
test_that("MPEC dispatched via algorithm = 'mpec'", { ... })
```

### Vignette addition

New section in `bus-replacement.Rmd`: *"MPEC vs NFXP"* — parameter estimates,
log-likelihoods, and wall-clock times for both algorithms on the bus example.

### Dependencies

Extension 1 (Rcpp) for fast Bellman residual evaluation inside `nloptr` callback.

---

## Extension 4 — Generalised Error Distribution

### Motivation

The package currently assumes Type I Extreme Value (Gumbel) errors, yielding
logit CCPs and the analytic log-sum-exp emax.  Probit (normal) errors are
econometrically preferable when error variance has a natural scale
interpretation; GEV / nested logit captures correlation across action
alternatives; other parametric families allow robustness checks.

### Mathematics

The key quantity to generalise is the *expected maximum utility* (Emax):

| Distribution | Emax formula |
|---|---|
| Type I EV (current) | $\log \sum_a \exp(v_a)$ |
| Normal (probit) | $\int \max_a(v_a + \varepsilon_a)\,d\Phi(\varepsilon)$ — via GHK |
| GEV (nested logit) | Closed form via GEV generating function |
| General parametric | Monte Carlo: $\frac{1}{R}\sum_r \max_a(v_a + \varepsilon_a^{(r)})$ |

CCPs correspondingly become:

$$P(a \mid s;\theta) = \Pr[\varepsilon_{a'} - \varepsilon_a < v_a(s) - v_{a'}(s) \; \forall a' \neq a]$$

### New files

```
R/errors.R           # emax_fn(), ccp_fn(), make_error_dist()
                     # Dispatches on error_dist = "ev1" | "normal" | "gev" | "custom"
src/emax.cpp         # emax_normal_cpp(): GHK simulator for probit Emax
                     # emax_mc_cpp(): general Monte Carlo Emax
```

### Modified files

| File | Change |
|---|---|
| `R/ddcm.R` | New argument `error_dist = "ev1"`; passed through to solvers |
| `R/solver_nfxp.R` | Replace hard-coded `emax_logsum()` with `emax_fn(error_dist)` |
| `R/solver_ccp.R` | Replace logit CCPs with `ccp_fn(error_dist)` |
| `R/solver_bellman.R` | Bellman update uses `emax_fn()` |
| `R/methods.R` | `print.ddcm` and `summary.ddcm` show error distribution |
| `DESCRIPTION` | No new hard dependencies; probit path uses `stats::pnorm` |

### Unit tests — `tests/testthat/test-errors.R`

```r
test_that("ev1 emax matches closed-form log-sum-exp", { ... })
test_that("normal emax converges to MC truth (large R)", { ... })
test_that("normal CCPs sum to 1", { ... })
test_that("probit model recovers known DGP parameters", { ... })
test_that("unknown error_dist throws informative error", { ... })
```

### Vignette addition

New vignette `vignettes/error-distributions.Rmd`: *"Beyond logit: probit and GEV errors"*
— side-by-side comparison of EV1, probit, and nested logit on a simulated
three-action model.

### Dependencies

Extension 1 (Rcpp) for Monte Carlo / GHK simulators; Extension 2 (utility
interface) to keep the interface consistent.

---

## Extension 5 — Non-Separable / Correlated Errors

### Motivation

The additive separability $u(s, a) + \varepsilon_a$ rules out situations where
the shock enters the utility non-linearly (e.g. multiplicative shocks, latent
type heterogeneity) or where $\varepsilon$ is serially correlated across
periods (persistent unobserved heterogeneity).

### Mathematical setup

**Non-separable utility:** $u(s, a, \varepsilon; \theta)$ — the shock is an
argument to the utility function.  Identification requires simulation:

$$E\max(s; \theta) \approx \frac{1}{R} \sum_{r=1}^R \max_a\, u(s, a, \varepsilon^{(r)};\theta)$$

**Serially correlated shocks (AR(1)):** $\varepsilon_t = \rho \varepsilon_{t-1} + \eta_t$,
$\eta_t \sim F$.  The state must be augmented to $(s_t, \varepsilon_t)$, or
integrated out via particle filtering / importance sampling.

**Finite mixture / latent types:** $\varepsilon \sim \sum_k \pi_k F_k$ —
the EM algorithm iterates between type-assignment posteriors and MLE.

### New files

```
R/simulator.R        # draw_shocks(), simulate_path_nonsep()
                     # GHK sampler, antithetic variates, quasi-MC
R/em_types.R         # em_iterate() for finite mixture of latent types
src/ghk.cpp          # GHK importance sampling for non-separable Emax
```

### Modified files

| File | Change |
|---|---|
| `R/errors.R` | Extended `emax_fn()` dispatches to `emax_mc_cpp()` for non-sep |
| `R/ddcm.R` | New arguments: `error_sep = TRUE`, `n_sim_draws = 500L` |
| `R/solver_nfxp.R` | Non-sep path: MC Emax instead of analytic |
| `R/domain.R` | `simulate.ddcm()` draws shocks from the specified error process |

### Unit tests — `tests/testthat/test-nonsep.R`

```r
test_that("non-sep model reduces to separable when shock enters additively", { ... })
test_that("MC Emax variance decreases as n_sim_draws increases", { ... })
test_that("AR(1) model recovers rho from simulated DGP", { ... })
test_that("latent-type EM converges to correct mixing weights (2-type DGP)", { ... })
```

### Dependencies

Extension 4 (error distribution) provides the shock-drawing infrastructure;
Extension 1 (Rcpp) for the GHK sampler.

---

## Extension 6 — Jointly Estimated Transition Parameters

### Motivation

The current two-step approach estimates $P(s' \mid s, a)$ non-parametrically
in a first stage, then treats these estimates as fixed during utility
estimation.  This is consistent but inefficient and ignores sampling
uncertainty in the transition matrix.  Parametric transitions (e.g., a logit
model for the next-state distribution) can be estimated jointly with utility
parameters in a single likelihood, recovering the efficiency of full MLE.

### Mathematics

Let the transition satisfy a parametric model $P(s' \mid s, a; \gamma)$
(e.g., ordered logit, multinomial logit).  The joint log-likelihood is:

$$L(\theta, \gamma) = \sum_{i,t} \bigl[\underbrace{\log P(a_{it} \mid s_{it}; \theta, \gamma)}_{\text{choice}} + \underbrace{\log P(s_{i,t+1} \mid s_{it}, a_{it}; \gamma)}_{\text{transition}}\bigr]$$

The Bellman equation inside the solver now takes $P(\cdot; \gamma)$ rather
than a fixed matrix, so the inner loop reconstructs $P$ at every $(\theta,
\gamma)$ evaluation.

### New files

```
R/transition_model.R # make_transition_model(): logit / ordered-logit / custom
                     # transition_loglik(): log P(s' | s, a; gamma)
                     # build_P_from_gamma(): constructs sparse dgCMatrix at (s, gamma)
```

### Modified files

| File | Change |
|---|---|
| `R/ddcm.R` | New argument `transition_fn`; if provided, `gamma_init` also required |
| `R/dispatch.R` | Joint solver path: augmented parameter vector `c(theta, gamma)` |
| `R/solver_nfxp.R` | Inner loop rebuilds `P` via `build_P_from_gamma()` at each eval |
| `R/methods.R` | `coef.ddcm()` returns named vector with both `theta` and `gamma` parts |
| `R/domain.R` | `update.ddcm()` supports re-estimating `gamma_init` |

### Unit tests — `tests/testthat/test-joint.R`

```r
test_that("joint MLE recovers theta and gamma from logit DGP", { ... })
test_that("joint loglik >= two-step loglik (efficiency gain)", { ... })
test_that("joint and two-step give similar point estimates (consistency check)", { ... })
test_that("coef() returns correctly named theta + gamma components", { ... })
test_that("vcov() spans both utility and transition parameters", { ... })
```

### Vignette addition

New vignette `vignettes/joint-estimation.Rmd`: *"Jointly estimating utility
and transition parameters"* — illustrates a logit mileage-accumulation model
estimated jointly with replacement cost.

### Dependencies

Extension 1 (Rcpp) for fast $P$ reconstruction; Extension 2 (utility
interface) ensures consistent parameter naming for the joint vector.

---

## Extension 7 — Approximate Value Function Methods

### Motivation

For state spaces with $|S| \gg 10{,}000$ (continuous-state or multi-dimensional
problems), exact Bellman iteration is infeasible.  Approximate dynamic
programming (ADP) replaces $V(s)$ with a flexible function approximator
$\hat{V}(s; \phi)$ fitted at a set of grid or sample points, then iterated.

### Approaches

| Method | R package | When to use |
|---|---|---|
| Multilinear interpolation | `base` | Low-dimension continuous grids |
| Generalized additive model | `mgcv` | Smooth, moderate-dimension |
| Gaussian process / kriging | `DiceKriging` | Small samples, uncertainty quantification |
| Neural network | `torch` | High-dimension, complex value surfaces |

### Architecture

All approaches share a common interface via a new `approx_vf` argument:

```r
ddcm(..., approx_vf = list(
  method   = "gam",          # "linear" | "gam" | "gp" | "nn"
  n_grid   = 1000L,          # number of sample points for fitting
  formula  = ~ s(miles),     # passed to mgcv::gam() when method = "gam"
  n_epochs = 200L            # for method = "nn"
))
```

The fitted approximator is used inside the Bellman iteration:

$$V^{(n+1)}(s) \leftarrow \hat{\mathcal{F}}_\phi\!\bigl[\{(s_j,\, \mathcal{T}(V^{(n)})(s_j))\}_{j=1}^M\bigr]$$

where $\mathcal{T}$ is the Bellman operator evaluated at $M$ sample points.

### New files

```
R/approx_vf.R        # make_vf_approximator(): dispatches on method
                     # fit_vf_gam(), fit_vf_gp(), fit_vf_nn()
                     # predict_vf(): evaluates fitted approximator at new s
inst/torch/          # torch nn_module definition for NN value function
```

### Modified files

| File | Change |
|---|---|
| `R/solver_bellman.R` | New `approx_bellman_iterate()` function using `predict_vf()` |
| `R/dispatch.R` | `ddcm_solve_infinite()` routes to approx path when `approx_vf` non-null |
| `R/ddcm.R` | `approx_vf` argument added; `check_approx_vf()` validator |
| `DESCRIPTION` | `Suggests: mgcv, torch, DiceKriging` |

### Unit tests — `tests/testthat/test-approx-vf.R`

```r
test_that("GAM approximation converges to exact V on small grid (tol 1e-3)", { ... })
test_that("NN approximation V is monotone in mileage for bus example", { ... })
test_that("approximate method recovers theta within 5% of exact NFXP", { ... })
test_that("GAM approx is faster than exact for |S| = 5000", { ... })
```

### Vignette addition

New vignette `vignettes/approx-vf.Rmd`: *"Approximate dynamic programming for
large state spaces"* — GAM and NN approximations on a 3-dimensional state
problem where exact solution is infeasible.

### Dependencies

Extension 1 (Rcpp) for fast Bellman operator evaluation at grid points;
Extension 6 (joint transitions) so the parametric $P$ can be evaluated
anywhere in state space (not just observed states).

---

## Extension 8 — Full Bayesian Estimation

### Motivation

Frequentist MLE delivers point estimates and asymptotic standard errors.
Bayesian estimation provides full posterior distributions over $(\theta,
\gamma)$, naturally propagates parameter uncertainty into value function and
policy predictions, and handles small-sample problems without relying on
asymptotic approximations.

### Approach: Stan via `cmdstanr`

Stan is the natural choice: it supports automatic differentiation (NUTS
sampler), has R support via `cmdstanr`, and can express the DDC likelihood
directly.  `INLA` is an alternative only if a suitable latent Gaussian
structure can be imposed; for general DDC models Stan is more flexible.

### Mathematics

$$p(\theta \mid \text{data}) \propto p(\text{data} \mid \theta)\, p(\theta)$$

$$p(\text{data} \mid \theta) = \prod_{i,t} P(a_{it} \mid s_{it};\theta) \cdot P(s_{i,t+1} \mid s_{it}, a_{it};\gamma)$$

The CCPs $P(a \mid s; \theta)$ depend on $\theta$ through the Bellman
solution.  The Stan model calls a custom C++ function (exposed via
`expose_stan_functions`) that solves the Bellman equation at each HMC leapfrog
step.

### New files

```
inst/stan/
├── ddcm_infinite.stan   # Stan model: infinite-horizon, EV1 errors
├── ddcm_finite.stan     # Stan model: finite-horizon
└── functions/
    └── bellman.stan     # Stan functions block: Bellman iteration in Stan math

R/bayes.R               # ddcm_bayes(): wraps cmdstanr, returns "ddcm_bayes" object
                        # as.ddcm.ddcm_bayes(): converts posterior mean to "ddcm" for
                        #   downstream methods
R/methods_bayes.R       # print/summary/plot for "ddcm_bayes":
                        #   posterior credible intervals, trace plots, R-hat diagnostics
```

### Modified files

| File | Change |
|---|---|
| `R/ddcm.R` | Document that `ddcm_bayes()` is the Bayesian counterpart |
| `DESCRIPTION` | `Suggests: cmdstanr, posterior` |
| `NAMESPACE` | Export `ddcm_bayes`, `as.ddcm.ddcm_bayes` |

### Unit tests — `tests/testthat/test-bayes.R`

```r
test_that("posterior mean recovers MLE theta (large sample, flat prior)", { ... })
test_that("credible interval covers true theta in simulated DGP", { ... })
test_that("R-hat < 1.01 for bus example with 4 chains", { ... })
test_that("as.ddcm.ddcm_bayes() returns valid ddcm object", { ... })
test_that("informative prior shrinks estimates towards prior mean", { ... })
```

### Vignette addition

New vignette `vignettes/bayesian.Rmd`: *"Bayesian DDC estimation with Stan"* —
prior specification, convergence diagnostics, posterior predictive checks,
comparison with NFXP point estimates.

### Dependencies

Extension 4 (error distribution) provides the CCPs used in the likelihood;
Extension 6 (joint transitions) so $\gamma$ can also be given priors;
Extension 1 (Rcpp) so Bellman can be called inside HMC leapfrog steps.

---

## Extension 9 — Approximate Bayesian Inference via Neural Networks

### Motivation

MCMC (Extension 8) requires solving the Bellman equation at every HMC
leapfrog step, making each chain expensive.  Simulation-Based Inference (SBI)
/ Neural Posterior Estimation (NPE) trains a neural network
$q_\phi(\theta \mid \mathbf{x})$ to approximate the posterior off-line using
simulated data, then evaluates it instantly at the observed summary statistics.
This is particularly valuable when the likelihood is intractable (non-separable
errors, high-dimensional state) or when repeated inference for many datasets
is needed.

### Approach: Sequential Neural Posterior Estimation (SNPE) with `torch`

1. **Simulate** $(\theta^{(r)}, \mathbf{x}^{(r)})$ pairs from the prior and
   the model's forward simulator.
2. **Compute summary statistics** $T(\mathbf{x}^{(r)})$ (e.g., CCPs, mean
   state transitions, log-likelihood at pilot estimates).
3. **Train a normalizing flow** $q_\phi(\theta \mid T(\mathbf{x}))$ to
   approximate the posterior.
4. **At inference time**, evaluate $q_\phi(\theta \mid T(\mathbf{x}_\text{obs}))$
   in microseconds.

### New files

```
R/sbi.R              # ddcm_sbi(): prior specification, simulation loop,
                     #   summary statistic extraction, torch training
                     # sbi_simulate(): parallelised forward simulation
                     # sbi_predict(): posterior samples from trained flow

R/summary_stats.R    # compute_summary_stats(): action frequencies, state
                     #   occupation, transition moments — feature vector for NN

inst/torch/
├── normalizing_flow.R  # Masked Autoregressive Flow (MAF) via torch::nn_module
└── embedding_net.R     # Optional permutation-invariant summary network
```

### Modified files

| File | Change |
|---|---|
| `R/methods.R` | `simulate.ddcm()` refactored to expose a clean forward-simulation API |
| `DESCRIPTION` | `Suggests: torch` (already added in Extension 7) |
| `NAMESPACE` | Export `ddcm_sbi` |

### Unit tests — `tests/testthat/test-sbi.R`

```r
test_that("sbi_simulate() produces correct state-action distributions", { ... })
test_that("trained flow posterior mean is within 10% of MLE (bus DGP)", { ... })
test_that("posterior coverage (90% CI) achieves nominal rate on 100 DGPs", { ... })
test_that("inference time < 0.1s after training", { ... })
```

### Vignette addition

New vignette `vignettes/sbi.Rmd`: *"Likelihood-free Bayesian DDC with neural
posterior estimation"* — prior specification, simulation budget analysis,
posterior vs MCMC comparison, amortised inference across multiple datasets.

### Dependencies

Extension 7 (torch infrastructure and approximate VF, which introduced the
`torch` dependency and the forward simulator); Extension 8 (Bayesian
formulation clarifies what posterior we are approximating); Extension 5
(non-separable errors, where this approach is most valuable because the
likelihood is intractable).

---

## Extension 10 — Multi-Agent Framework / Dynamic Games

### Motivation

Single-agent DDC assumes actions do not affect the payoff-relevant state for
others.  Many economic environments (oligopoly, platform competition, labour
markets) require a game-theoretic solution concept: **Markov Perfect
Equilibrium** (MPE), where each agent's policy is a best response to the
equilibrium policies of all other agents.

### Solution concepts and estimation algorithms

| Concept | Estimator | Reference |
|---|---|---|
| MPE (two-player) | NPL for games (2-step PML) | Aguirregabiria & Mira (2007) |
| MPE (general) | BBL (simulate, then linear regression) | Bajari, Benkard & Levin (2007) |
| Correlated equilibrium | Extension of CCP approach | Pakes et al. (2007) |

### Architecture

The state space is augmented with the *joint* state $(s^1_t, s^2_t, \ldots,
s^N_t)$, which grows exponentially in the number of agents.  Two strategies
address this:

- **Heterogeneous state assumption**: each agent only observes its own state
  and the aggregate state — keeps the dimensionality tractable.
- **Approximate VF** (Extension 7): GAM / NN approximation of the joint
  value function avoids enumerating the full joint state space.

### New files

```
R/game.R             # new_game(): specifies N agents, action sets, payoff structure
                     # check_game(): validates game object
                     # ddcm_game(): top-level estimator for dynamic games

R/equilibrium.R      # npl_game(): NPL iterations for dynamic games
                     # bbl_estimate(): BBL linear regression estimator
                     # compute_mpe(): fixed-point iteration for MPE CCPs
                     # check_equilibrium(): verify best-response conditions at solution

R/methods_game.R     # print/summary/plot for "ddcm_game" objects
                     # equilibrium_ccps(): extract per-agent CCP matrices
```

### Modified files

| File | Change |
|---|---|
| `R/state_space.R` | `build_joint_state_space()`: Cartesian product of per-agent spaces |
| `R/transitions.R` | Joint transition estimation across agent states |
| `R/dispatch.R` | Recognises game objects and routes to `ddcm_game()` |
| `DESCRIPTION` | No new hard dependencies; `parallel` and `future` for BBL simulation |

### Unit tests — `tests/testthat/test-game.R`

```r
test_that("single-agent game reduces to standard ddcm()", { ... })
test_that("NPL game converges to MPE on 2-player binary-action DGP", { ... })
test_that("BBL recovers known payoff parameters under MPE DGP", { ... })
test_that("equilibrium_ccps() satisfy best-response condition (max dev < 1e-4)", { ... })
test_that("joint state space has correct dimensions for N agents", { ... })
test_that("game with approximate VF (Extension 7) gives similar MPE to exact", { ... })
```

### Vignette addition

New vignette `vignettes/dynamic-game.Rmd`: *"Dynamic duopoly: estimating
Markov Perfect Equilibrium"* — two-firm capacity investment game estimated
with NPL-game and BBL, equilibrium CCP comparison, counterfactual policy
analysis.

### Dependencies

Extension 1 (Rcpp) — joint state spaces are large and inner loops must be fast;
Extension 6 (joint transitions) — player-specific transition parameters may
need joint estimation;
Extension 7 (approximate VF) — essential for any game with more than two
agents or high-dimensional per-agent states.

---

## Cross-Cutting Concerns

### Testing strategy across extensions

Each extension adds its own `test-<name>.R` file.  Additionally:

- **Integration tests** in `test-ddc.R` are extended after each extension to
  confirm that the `ddcm()` dispatch correctly routes to the new solver.
- **Regression tests**: for each new algorithm, a small fixed-seed DGP is
  simulated and estimates are compared to stored reference values
  (`tests/fixtures/`), so any numerical regression is immediately caught.
- **Snapshot tests** (`testthat::expect_snapshot()`): `summary()` and
  `print()` outputs for each new class are snapshot-tested to detect
  unintended formatting changes.

### NAMESPACE and documentation conventions

- Every new solver returns a class `"ddcm_<algorithm>"` (e.g.
  `"ddcm_mpec"`, `"ddcm_bayes"`, `"ddcm_game"`) and implements at minimum
  `print`, `coef`, and `logLik` methods.
- The `"ddcm"` top-level object always stores the best available point
  estimate so that all existing S3 methods continue to work unchanged.
- New S3 methods are registered via `@export` and roxygen; `NAMESPACE` is
  always regenerated with `devtools::document()`.

### Dependency policy

| Extension | Hard dependency | Soft (`Suggests`) |
|---|---|---|
| 1 — Rcpp | `Rcpp`, `RcppArmadillo` | — |
| 3 — MPEC | — | `nloptr` |
| 4 — Error dist | — | — |
| 7 — Approx VF | — | `mgcv`, `torch`, `DiceKriging` |
| 8 — Bayesian | — | `cmdstanr`, `posterior` |
| 9 — SBI | — | `torch` (already suggested) |
| 10 — Games | — | `future`, `future.apply` |

Hard dependencies go in `Imports:` in `DESCRIPTION`; soft dependencies go in
`Suggests:` with `requireNamespace()` guards in the R code and a clear error
message directing the user to install the optional package.
