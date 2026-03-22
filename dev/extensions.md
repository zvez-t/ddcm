# Extension Roadmap

This document specifies the files, tests, vignette sections, and mathematical
foundations needed to extend `ddcm`.  Extensions are presented in the order
they should be implemented so that each one stands on the shoulders of the
previous ones.

As of `ddcm` 0.10.0, the first nine roadmap items are already implemented when
Extensions `3b`, `4`, `4b`, `5b`, and `6` are counted explicitly:

- **Extension 1** — Rcpp acceleration, pure-R fallback, and the full 12-method
  Bellman inner-loop registry are shipped.
- **Extension 2** — flexible utility specification via function closures,
  single formulas, and named per-action formula lists is shipped.
- **Extension 3** — the MPEC estimator (`algorithm = "mpec"` / `mpec_solve()`) is shipped.
- **Extension 3b** — SMM/GMM likelihood-free estimation (`algorithm = "smm"` /
  `"gmm"`, `smm_solve()`, `gmm_solve()`, and weight-matrix helpers) is shipped.
- **Extension 4** — generalised error distributions (`error_dist`,
  `make_error_dist()`, `emax_fn()`, `ccp_fn()`) are shipped.
- **Extension 4b** — the Structural Synthetic-Data Laboratory (`new_dgp()`,
  `solve_dgp()`, `simulate_dgp()`, `perturb_dgp()`, `monte_carlo_study()`,
  `as_dgp()`) is shipped.
- **Extension 5** — non-separable / correlated errors and MSL
  (`algorithm = "msl"`, `error_sep = FALSE`, `draw_shocks()`,
  `simulate_path_nonsep()`, `em_iterate()`) are shipped.
- **Extension 5b** — latent-state HMM filtering
  (`ddcm_hmm()`, `new_hmm_obs()`, `hmm_filter()`, `hmm_smoother()`,
  `hmm_viterbi()`) is shipped.
- **Extension 6** — jointly estimated transition parameters
  (`new_transition_model()`, `build_P_from_gamma()`, `gamma_dim()`,
  `gamma_names_default()`, `precompute_mnl_features()`,
  `ddcm(..., transition_model = ..., gamma_init = ...)`) is shipped.

The roadmap below is therefore best read in two parts:

- **Extensions 1–6** are retained as historical design notes documenting the
  implementation intent and dependencies of features that now exist.
- **Extension 7 onward** is the active forward-looking roadmap.

The reference file `ddc_estimators_reference.txt` provides an exhaustive
taxonomy of inner-loop and outer-loop methods in the DDC literature.  The
extensions in the **core roadmap** below are selected because each one
materially expands the methodological frontier of the package and is a
prerequisite for at least one other extension.  Methods that are interesting
but narrower in scope, or that follow naturally from the core extensions
without requiring separate architectural work, are catalogued in the
**Contributor Exercise List** at the end of this document.

---

## How the Reference List Changes the Plan

### Inner-loop changes

The original plan already covered VFI (Bellman iteration, Extension 1),
Hotz-Miller CCP inversion (existing CCP solver), and MPEC (Extension 3).
The reference list adds several inner-loop ideas worth reconsidering:

**Howard / Policy function iteration** is a drop-in numerical accelerator for
the existing Bellman loop — switching between policy evaluation and policy
improvement converges in far fewer iterations than plain VFI on problems with
well-behaved value functions.  This is worth adding inside Extension 1 (Rcpp)
as an optional `inner_algo = "vfi" | "howard"` switch rather than a
separate extension, since it does not change the estimator at all.

**Linear-system policy evaluation** (Su & Judd, 2012) — once a policy is
fixed, continuation values satisfy $(I - \beta P_a)V = u_a$, a sparse linear
system solvable with `Matrix::solve()`.  This is relevant in both MPEC
(Extension 3) and Bayesian estimation (Extension 8) and should be folded into
those extensions rather than treated separately.

**Finite-dependence** (Arcidiacono & Miller, 2011) is a structural simplification
that reduces the continuation value integral to a finite sum over a short
horizon.  It requires specific exclusion restrictions in the utility function
and is best implemented as an option within the CCP solver (`finite_dep = TRUE`).
This belongs in the contributor list — it is valuable but niche.

**Latent-state filtering / HMM** is a distinct inner-loop tool for models
where the econometrician does not observe the full state.  This is a
significant architectural addition that sits between Extensions 5 (correlated
errors / latent types) and 10 (multi-agent) and deserves its own future
extension slot.  It is **elevated from the contributor list to a named
extension (Extension 5b)** and placed after the correlated-errors extension.

**Forward simulation for continuation values** (Hotz, Miller, Sanders &
Smith) belongs inside the CCP family already in the package.  It is an
alternative to the exact Hotz-Miller matrix inversion when transitions are
complex, and should be an option in the CCP solver rather than a separate
extension.

### Outer-loop changes

**Maximum Simulated Likelihood (MSL)** — not in the original plan.  Once
Extensions 4 (error distributions) and 5 (non-separable errors) introduce
simulation draws, wrapping these into a proper MSL estimator is a small step.
MSL is elevated into the core roadmap as a sub-component of Extension 5,
not a separate extension, because it shares all infrastructure.

**GMM / SMM / Indirect Inference** — these are important for robustness to
distributional assumptions and for cases where the likelihood is intractable.
SMM is the most practical for this package because `simulate.ddcm()` already
provides the forward simulator.  **GMM / SMM is added as Extension 3b**,
placed between MPEC and the error-distribution extension.  It is a natural
outer-loop complement to the inner-loop solvers.

**K-stage NPL and CCP pseudo-likelihood** — the existing CCP solver already
implements NPL iteration.  K-stage stopping (running only K < convergence
updates) is a minor option (`npl_iter = K`) already partially supported.
No new extension needed; document the existing argument better.

**EM and Monte Carlo EM** — already planned inside Extension 5 (latent types)
as `em_iterate()`.  No change needed.

**Semiparametric and nonparametric estimators**, **set estimators** — these
are theoretically important but require substantial identification theory work
beyond the scope of a solver-focused package.  They belong in the contributor
list.

**Efficient Method of Moments (EMM)** and **Indirect Inference** — both
require an auxiliary model and score-based matching.  Interesting but niche;
contributor list.

### Summary of plan changes

| Change | Decision |
|---|---|
| Howard / policy iteration | Add as `inner_algo` option inside Extension 1 ✅ DONE |
| Linear-system policy eval | Fold into Extensions 3 and 8 |
| Finite dependence | Contributor list |
| Latent-state HMM filtering | **Extension 5b** ✅ DONE (v0.10.0) |
| Forward simulation for CCPs | Option inside existing CCP solver |
| Maximum Simulated Likelihood | Sub-component of Extension 5 |
| GMM / SMM | **Extension 3b** ✅ DONE (v0.7.0) |
| Structural synthetic-data lab | **Extension 4b** ✅ DONE (v0.9.0) |
| Non-separable / correlated errors + MSL | **Extension 5** ✅ DONE (v0.9.0) |
| Jointly estimated transition parameters | **Extension 6** ✅ DONE (v0.10.0) |
| Cross-domain economics / finance showcase | **New Extension 11** |
| K-stage NPL | Already supported via `npl_iter`; document only |
| Semiparametric / nonparametric | Contributor list |
| Set estimators | Contributor list |
| EMM / Indirect Inference | Contributor list |
| All other inner-loop accelerators (Aitken, Steffensen, SQUAREM, Anderson, ε, Newton-MPI, SOR, randomised, multigrid, concave-monotone) | ✅ DONE (v0.4.0) |
| Finite-mixture estimation (MLE + EM) | **Extension 6b** (elevated from contributor list) |

The roadmap now comprises **nine shipped extensions** (`1`, `2`, `3`, `3b`,
`4`, `4b`, `5`, `5b`, `6`) and **six forward-looking extensions** (`6b`,
`7`–`11`).

---

## Recommended Implementation Order

```
1.  Rcpp acceleration               ← foundational speed layer  ✅ DONE
    └── Inner-loop accelerators     ← Aitken/Steff/SQUAREM/Anderson/ε/
                                       Newton-MPI/SOR/randomised/multigrid/
                                       concave-monotone  ✅ DONE (v0.4.0)
2.  Custom utility specification    ← cleaner interface before everything else  ✅ DONE
3.  MPEC solver                     ← exact inner-loop alternative to NFXP  ✅ DONE
3b. GMM / SMM outer-loop estimator  ← simulation-based, no inner-loop required ✅ DONE
4.  Generalised error distribution  ← unlocks 5, 5b, 8, 9  ✅  DONE
4b. Structural synthetic-data lab   ← DGP tooling for estimator benchmarking,  ✅ DONE
                                       power studies, and assumption stress tests (v0.9.0)
5.  Non-separable / correlated errors + MSL ← builds on 4 ✅ DONE (v0.9.0)
5b. Latent-state HMM filtering      ← builds on 4, 5  ✅ DONE (v0.10.0)
6.  Jointly estimated transition parameters ← builds on 1, 2, 4  ✅ DONE (v0.10.0)
6b. Finite-mixture estimation (MLE + EM)  ← builds on 4b, 5, 6; unlocks 11
7.  Approximate value function (GAM / NN) ← builds on 1, 6; unlocks 10
8.  Full Bayesian estimation (Stan) ← builds on 4, 6
9.  Approximate Bayesian / SBI      ← builds on 7, 8
10. Multi-agent / dynamic games     ← builds on 1, 6, 7
11. Cross-domain economics / finance showcase ← builds on 4b, 6b, and the core estimators
```

The key structural dependency chain is:

```
Rcpp → (everything is faster)
Custom utility → (consistent interface for joint estimation, Bayes, multi-agent)
Error dist → Non-sep + MSL → HMM → Bayesian → Approx Bayesian
Utility + Bellman + policy + error_dist → Synthetic DGP lab → Monte Carlo estimator studies
Joint transitions → Approx VF → Multi-agent
DGP lab + Non-sep/EM + Joint transitions → Finite-mixture estimation
Core estimators + DGP lab + Mixture + examples → Cross-domain economics / finance showcase
GMM/SMM → (independent of inner-loop; can run in parallel with Extensions 3–6)
```

---

## Extension 1 — Rcpp Acceleration ✅ DONE

> Historical design note: the package now ships a broader implementation than
> originally proposed here, including a pure-R fallback build and the full
> 12-method Bellman inner-loop registry documented in `NEWS.md` and
> `dev/arcitecture.md`.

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

### Additional inner-loop accelerator: Howard's policy iteration

As part of this extension, add an optional `inner_algo = "vfi" | "howard"`
switch to `ddcm_solve_infinite()`.  Howard improvement alternates between
policy evaluation (solving the linear system $(I - \beta P_{\pi})V = u_\pi$)
and a single greedy policy update.  It converges in far fewer iterations than
plain VFI and costs only one sparse linear solve per Howard sweep.  This is a
numerical accelerator — the estimator and likelihood are unchanged — so it
requires no new tests beyond numerical equivalence and a timing benchmark.  The
linear-system solver (`Matrix::solve()` on a sparse $(I - \beta P_\pi)$) is
also the building block for the MPEC formulation in Extension 3.

### Dependencies

None — this is the foundation.

---

## Extension 2 — Custom Utility Specification ✅ DONE

> Historical design note: the implemented API keeps `util_fn` as the user-facing
> argument and extends it to accept function, formula, and named-list specs via
> `make_util_fn()`, rather than introducing a separate `util_spec` argument.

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

## Extension 3 — MPEC Solver  ✅ DONE

> Historical design note: the shipped MPEC implementation includes an exported
> `mpec_solve()` entry point, engine selection (`"auto"`, `"cpp"`, `"r"`),
> analytical gradients with respect to `V`, and C++ hot paths for the Bellman
> residual and `∂ℓ/∂V`.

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

### Linear-system policy evaluation inside MPEC

The Bellman equality constraint $V = \mathcal{T}(V;\theta)$ can be reformulated
as $(I - \beta P_\pi(\theta))V = u_\pi(\theta)$ once a policy $\pi$ is fixed.
This sparse linear system should be used inside `mpec_solve()` to evaluate the
constraint Jacobian analytically rather than numerically: $\partial V / \partial
\theta = (I - \beta P_\pi)^{-1} \partial u_\pi / \partial \theta$.  Passing the
analytic Jacobian to `nloptr` significantly improves convergence speed and is
the approach used in Su & Judd (2012).

### Dependencies

Extension 1 (Rcpp) for fast Bellman residual evaluation inside `nloptr` callback.

---

## Extension 3b — GMM / Simulated Method of Moments ✅ DONE (v0.7.0)

> Historical design note: the shipped implementation consolidates the moment
> helpers and both estimators in `R/solver_smm.R`; there is no separate
> `R/weight_matrix.R`.  The user-facing API is `algorithm = "smm"` / `"gmm"`
> in `ddcm()`, plus exported helpers `compute_moments()`, `hac_weight()`, and
> `optimal_weight()`.

### Motivation

NFXP, CCP, and MPEC all require a parametric likelihood.  A moments-based outer
loop is valuable when: (i) the researcher wants robustness to the distributional
assumption on $\varepsilon$; (ii) the model has measurement error or partial
observability; or (iii) a quick, low-assumption benchmark is needed before
committing to full MLE.  Because `simulate.ddcm()` already provides a forward
simulator, SMM costs very little additional infrastructure.

### Mathematics

Choose $\theta$ to minimise the weighted distance between simulated and empirical
moments:

$$\hat\theta_\text{SMM} = \arg\min_\theta \bigl[m(\theta) - \hat m\bigr]^\top W \bigl[m(\theta) - \hat m\bigr]$$

where $m(\theta) = \frac{1}{R}\sum_r g(\text{simulated path}^{(r)}(\theta))$ and
$\hat m = g(\text{data})$ for a vector of moment functions $g$ (e.g. action
frequencies by state, mean sojourn times, auto-covariances of choices).

The optimal weight matrix $W = \Omega^{-1}$ is the inverse of the long-run
variance of $\hat m$, estimated by a HAC estimator.

For GMM (no simulation), the moments are analytic functions of the model's CCPs
and transitions, e.g. Euler-type optimality conditions or CCP-implied moment
restrictions.

### New files

```
R/solver_smm.R       # smm_solve(): simulation loop, moment matching, L-BFGS-B outer loop
                     # gmm_solve(): analytic ergodic-moment version
                     # compute_moments(), hac_weight(), optimal_weight()
```

### Modified files

| File | Change |
|---|---|
| `R/dispatch.R` | `ddcm_dispatch()` recognises `algorithm = "smm"` and `"gmm"` |
| `R/ddcm.R` | New arguments: `moments_fn`, `n_sim_smm`, `weight_matrix`, `smm_seed` |
| `R/methods.R` | `vcov.ddcm()` for SMM/GMM uses an internal delta-method sandwich variance |

### Unit tests — `tests/testthat/test-smm.R`

```r
test_that("SMM recovers theta from bus DGP with default moments (tol 5%)", { ... })
test_that("GMM moment conditions are exactly zero at true theta (simulated DGP)", { ... })
test_that("two-step efficient SMM reduces variance vs identity W", { ... })
test_that("SMM dispatched via algorithm = 'smm'", { ... })
```

### Vignette addition

New section in `bus-replacement.Rmd`: *"SMM: a likelihood-free estimator"* —
moment selection, weight matrix, and comparison of SMM vs NFXP estimates.

### Dependencies

Extension 2 (custom utility) for consistent moment parameterisation; Extension 1
(Rcpp) for the fast forward simulator called inside the SMM loop.  Notably,
Extension 3b does **not** depend on MPEC and can be implemented in parallel with
or even before it.

## Extension 4 — Generalised Error Distribution ✅ DONE (v0.8.0)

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

## Extension 4b — Structural Synthetic-Data Laboratory ✅ DONE (v0.9.0)

### Motivation

Researchers need more than a forward simulator that starts from an already
estimated model object.  They often want to **declare a structural DGP** — a
utility function, transition law, error distribution, discount factor, and
sampling design — and then generate synthetic panel data that obey the Bellman
equation and the implied optimal or stochastic policy function.  This is useful
for:

- **Monte Carlo estimator comparisons** — NFXP vs CCP vs MPEC vs SMM/GMM on a
  known ground truth.
- **Power and small-sample studies** — varying number of agents, time periods,
  state-space size, and replacement rarity.
- **Assumption stress tests** — deliberately generating data under one DGP and
  estimating under another to see how inference degrades.
- **Pedagogy and diagnostics** — showing how utility primitives map into
  policies, state occupancy, and observed action frequencies.

The current `simulate.ddcm()` method is a good post-estimation tool, but this
extension would add a first-class **DGP-construction layer** designed for
pre-estimation experimentation and reproducible benchmarking.

### Core idea

Expose a structured DGP specification that can be solved once, then sampled
many times:

```r
dgp <- new_dgp(
  util_fn      = util_bus,
  theta        = c(cost = -0.08, RC = -9.0),
  transitions  = P,
  beta         = 0.9,
  error_dist   = make_error_dist("ev1"),
  initial_dist = "ergodic"
)

syn <- simulate_dgp(
  dgp,
  n_agents   = 500L,
  n_periods  = 120L,
  burn_in    = 50L,
  obs_design = list(measurement_error = NULL, missing_rate = 0)
)
```

The DGP object stores the solved Bellman object, policy function, stationary
distribution (when applicable), and the metadata needed to regenerate the same
synthetic dataset under a fixed seed.

### Mathematics

For a structural specification $(u, P, \beta, F_\varepsilon)$, solve the Bellman
equation to obtain the value function $V$ and induced policy $\pi(a \mid s)$:

$$V(s) = \mathbb{E}_{\varepsilon}\Bigl[\max_a \bigl\{u(s,a;\theta) + \varepsilon_a + \beta \sum_{s'} P(s' \mid s,a)V(s')\bigr\}\Bigr]$$

$$\pi(a \mid s) = P(a \mid s; V, \theta, F_\varepsilon)$$

Then generate latent trajectories recursively:

$$a_t \sim \pi(\cdot \mid s_t), \qquad s_{t+1} \sim P(\cdot \mid s_t, a_t)$$

Optionally map latent states and actions into observed data through an
observation layer $g(\cdot)$ that can inject violations of maintained
assumptions:

$$y_t = g(s_t, a_t, \eta_t)$$

Examples of $g(\cdot)$ include measurement error in states, action misclassification,
time aggregation, missing periods, unmodelled heterogeneity, or transition
contamination.  This makes the synthetic-data lab useful both for **well-specified**
Monte Carlo work and for **misspecification experiments**.

### New files

```
R/dgp.R              # new_dgp(): validates a structural DGP specification
                     # solve_dgp(): Bellman solve + policy + stationary dist
                     # simulate_dgp(): draws latent and observed panel paths
                     # perturb_dgp(): helper to inject assumption violations
                     # monte_carlo_study(): repeated-generate-and-estimate loop
```

### Modified files

| File | Change |
|---|---|
| `R/domain.R` | Add DGP-oriented generics or bridge methods so fitted `ddcm` objects can seed `new_dgp()` |
| `R/methods.R` | Extend `simulate.ddcm()` or add print/summary methods for DGP objects and Monte Carlo study results |
| `R/ddcm.R` | Ensure the top-level fit stores enough metadata to round-trip into a DGP spec cleanly |
| `dev/benchmark.R` | Add a Monte Carlo section comparing estimator recovery under well-specified and misspecified DGPs |

### Unit tests — `tests/testthat/test-dgp.R`

```r
test_that("simulate_dgp reproduces target policy frequencies under EV1", { ... })
test_that("ergodic initial distribution matches long-run simulated occupancy", { ... })
test_that("monte_carlo_study recovers theta on average under the correctly specified estimator", { ... })
test_that("state measurement error perturbs recovery in the expected direction", { ... })
test_that("action misclassification and transition contamination are reproducible under fixed seeds", { ... })
```

### Vignette addition

New vignette `vignettes/synthetic-data-lab.Rmd`: *"Generating structural DGPs
for Monte Carlo evaluation"* — demonstrates how to:

1. declare a utility and transition DGP,
2. solve the Bellman equation and inspect the implied policy,
3. generate realistic synthetic panels,
4. estimate multiple solver variants on the generated data, and
5. repeat the exercise under controlled assumption violations.

### Dependencies

Extension 2 (custom utility) to let users declare structural primitives
flexibly; Extension 4 (error distributions) so synthetic data can be generated
under logit, probit, GEV, or custom shocks; Extension 1 (Rcpp) for fast
repeated simulation in Monte Carlo studies.  This extension complements — and
would likely share internals with — `simulate.ddcm()`, but expands it into a
full research DGP toolkit.

---

## Extension 5 — Non-Separable / Correlated Errors ✅ DONE (v0.9.0)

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

### Maximum Simulated Likelihood as a sub-component

Once simulation draws exist, wrapping them into a proper MSL estimator is
straightforward.  The MSL log-likelihood contribution is:

$$\ell^\text{MSL}_{it}(\theta) = \log \frac{1}{R} \sum_{r=1}^R P(a_{it} \mid s_{it}, \varepsilon^{(r)};\theta)$$

The shipped implementation routes `algorithm = "msl"` through the non-separable
NFXP-style path when `error_sep = FALSE`.  Users supply the latent shock law via
`shock_process` or `error_dist = make_error_dist("nonsep", ...)`, and the same
infrastructure is reused by `simulate.ddcm()`, `new_dgp()`, `solve_dgp()`, and
`simulate_dgp()`.  Standard errors use the outer product of gradients sandwich
formula, consistent under MSL.

### New files

```
R/simulator.R        # draw_shocks(), simulate_path_nonsep()
                     # iid / correlated / AR(1) / latent-type draws;
                     # antithetic variates, quasi-MC, non-separable panel simulation
R/em_types.R         # em_iterate() for finite mixture of latent types
```

### Modified files

| File | Change |
|---|---|
| `R/errors.R` | Extended `emax_fn()` / `ccp_fn()` dispatch to the non-separable path; `make_error_dist("nonsep", ...)` shipped |
| `R/ddcm.R` | New arguments `error_sep`, `n_sim_draws`, `shock_process`; `algorithm = "msl"` shipped |
| `R/dispatch.R` | `ddcm_dispatch()` recognises and routes `algorithm = "msl"` |
| `R/solver_nfxp.R` | Non-separable Bellman + simulated-likelihood path shipped |
| `R/dgp.R` | `new_dgp()`, `solve_dgp()`, and `simulate_dgp()` support `error_sep = FALSE` and non-separable shocks |
| `R/methods.R` | `simulate.ddcm()` can return draw-level shock columns for non-separable fits |

### Unit tests — `tests/testthat/test-nonsep.R`

```r
test_that("non-sep model reduces to separable when shock enters additively", { ... })
test_that("MC Emax variance decreases as n_sim_draws increases", { ... })
test_that("AR(1) model recovers rho from simulated DGP", { ... })
test_that("latent-type EM converges to correct mixing weights (2-type DGP)", { ... })
test_that("ddcm() runs algorithm = 'msl' and simulate.ddcm() returns shock columns", { ... })
test_that("non-separable DGP solve/simulate pipeline works", { ... })
```

### Dependencies

Extension 4 (error distribution) provides the shock-drawing infrastructure;
Extension 1 (Rcpp) for the GHK sampler.

---

## Extension 5b — Latent-State HMM Filtering ✅ DONE (v0.10.0)

> Historical design note: the shipped implementation covers the full spec and
> adds several extras.  `new_hmm_obs()` accepts `"identity"`, `"matrix"`, and
> `"custom"` emission types; `nfxp_solve_hmm()` is the HMM-likelihood
> outer-loop solver called by `ddcm()` when `obs_model` is non-null;
> `hmm_filter()`, `hmm_smoother()`, and `hmm_viterbi()` provide post-estimation
> belief recovery; and `ddcm_hmm()` is a convenience wrapper.  The C++ module
> `src/hmm_filter.cpp` (five exported Armadillo functions:
> `hmm_panel_loglik_cpp`, `hmm_forward_cpp`, `hmm_backward_cpp`,
> `hmm_smooth_cpp`, `hmm_viterbi_cpp`) provides fast scaled forward-backward
> and Viterbi inference.  `predict.ddcm()` returns belief-weighted CCPs when
> `obs_model` is non-null, and `print` / `summary` S3 methods are provided for
> `ddcm_hmm_obs`, `ddcm_hmm_filter`, and `ddcm_hmm_smoother` objects.  All
> functions are documented, tested (`tests/testthat/test-hmm.R`, 51 tests), and
> illustrated in `vignettes/hidden-state.Rmd`,
> `vignettes/bus-replacement.Rmd`, and `vignettes/synthetic-data-lab.Rmd`.

### Motivation

Extensions 1–5 all assume the econometrician observes the payoff-relevant state
$s_t$ perfectly.  Many empirical applications violate this: a firm's productivity
is latent, a consumer's preference type is unobserved, or the state is measured
with error.  When the state is partially observed, the Bellman equation must be
solved in the *belief* space, and the likelihood requires integrating out the
unobserved state via a filter.

The canonical approach treats the observed state as an emission from a Hidden
Markov Model (HMM):

$$s_t^\text{obs} \mid s_t \sim F_\text{obs}(\cdot \mid s_t)$$
$$s_{t+1} \mid s_t, a_t \sim P(\cdot \mid s_t, a_t;\gamma)$$

The agent's belief $b_t = P(s_t \mid \text{history})$ becomes the relevant state
variable, and the inner loop must propagate beliefs forward alongside the Bellman
recursion.

### Mathematics

**Belief update (Bayes filter):**

$$b_{t+1}(s') = \frac{F_\text{obs}(s_{t+1}^\text{obs} \mid s')\sum_s P(s' \mid s, a_t) b_t(s)}{\sum_{s''} F_\text{obs}(s_{t+1}^\text{obs} \mid s'')\sum_s P(s'' \mid s, a_t) b_t(s)}$$

**Likelihood (forward algorithm):**

$$p(\{a_t, s_t^\text{obs}\} \mid \theta) = \prod_t \sum_s b_t(s)\, P(a_t \mid s;\theta)$$

For tractable discrete state spaces this is exact; for large spaces a particle
filter replaces the exact sum.

### New files

```
R/hmm.R              # new_hmm_obs(): specifies emission distribution
                     # hmm_filter(): exact forward algorithm on discrete grid
                     # hmm_smoother(): backward pass for posterior state sequence
                     # ddcm_hmm(): top-level wrapper that augments ddcm() with
                     #   HMM filtering

src/hmm_filter.cpp   # fast C++ forward-backward for discrete HMM
```

### Modified files

| File | Change |
|---|---|
| `R/dispatch.R` | Routes to `hmm_filter()` when `obs_model` argument non-null |
| `R/ddcm.R` | New argument `obs_model`; belief state stored in fitted object |
| `R/methods.R` | `predict.ddcm()` returns belief-weighted CCPs when HMM active |

### Unit tests — `tests/testthat/test-hmm.R`

```r
test_that("exact filter with identity emission recovers standard ddcm result", { ... })
test_that("forward algorithm log-likelihood matches brute-force sum", { ... })
test_that("filter recovers true latent state sequence in simulated HMM DGP", { ... })
test_that("structural parameters recovered from HMM DGP (tol 5%)", { ... })
```

### Vignette addition

New vignette `vignettes/hidden-state.Rmd`: *"DDC with latent states: HMM
filtering"* — simulated example where mileage accumulation is partially
observed, showing filter output, smoothed state probabilities, and structural
estimates.

### Dependencies

Extension 5 (correlated errors) for the simulation infrastructure; Extension 1
(Rcpp) for the fast forward-backward C++ implementation; Extension 6 (joint
transitions) if the emission parameters $F_\text{obs}$ are also estimated jointly.

## Extension 6 — Jointly Estimated Transition Parameters ✅ DONE (v0.10.0)

> **Implemented in v0.10.0.** Three transition model types (`"ordered_logit"`,
> `"mnl"`, `"custom"`), joint NFXP solver over $(\\theta,\\gamma)$, full
> coef/vcov/print/summary support, 80 new tests, and a vignette.
> No C++ code was added (not needed: the Bellman inner loop is unchanged;
> only the outer likelihood gains a transition component).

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
R/transition_model.R     # new_transition_model(), check_transition_model(),
                         # build_P_from_gamma(), gamma_dim(), gamma_names_default(),
                         # precompute_mnl_features(), .extract_trans_pairs(),
                         # .trans_loglik_vec(), print.ddcm_transition_model()
tests/testthat/test-joint.R # Extension 6 joint-transition tests
vignettes/joint-estimation.Rmd # End-to-end joint NFXP vignette
```

### Modified files

| File | Change |
|---|---|
| `R/ddcm.R` | New arguments `transition_model`, `gamma_init`, `lower_gamma`, `upper_gamma` |
| `R/dispatch.R` | Routes joint-transition fits to `nfxp_solve_joint()` |
| `R/solver_nfxp.R` | Implements the joint NFXP objective over `(theta, gamma)` |
| `R/methods.R` | `coef()`, `logLik()`, `vcov()`, `print()`, and `summary()` all account for `gamma` |
| `NAMESPACE` / `man/*.Rd` | Export surface and documentation for the new transition-model APIs |

### Unit tests — `tests/testthat/test-joint.R`

```r
test_that("joint MLE recovers theta and gamma from logit DGP", { ... })
test_that("joint loglik >= two-step loglik (efficiency gain)", { ... })
test_that("joint and two-step give similar point estimates (consistency check)", { ... })
test_that("coef() returns correctly named theta + gamma components", { ... })
test_that("vcov() spans both utility and transition parameters", { ... })
```

### Vignette addition

New vignette `vignettes/joint-estimation.Rmd`: *"Extension 6: Jointly
Estimated Transition Parameters"* — illustrates two-step vs joint NFXP,
built-in and custom transition models, coefficient extraction, and joint
standard errors.

### Dependencies

Extension 2 (utility interface) ensures consistent parameter naming for the
joint vector; Extension 1 remains useful for Bellman-loop speed, but no new
C++ code was required for Extension 6 itself.

---

## Extension 6b — Finite-Mixture Estimation

> Elevated from the Contributor Exercise List.  The existing `em_iterate()`
> (Extension 5) provides the E-step building block, and Extension 6 (joint
> transitions) allows type-specific transition parameters.  This extension
> wraps them into a complete, user-facing finite-mixture estimator with both
> MLE-NFXP and EM-NFXP outer loops, per-individual log-likelihood
> infrastructure, mixture DGP simulation, and full S3 method support.

### Motivation

Unobserved heterogeneity is pervasive in applied DDC work: workers differ in
preferences for leisure, firms differ in maintenance costs, households differ
in discount factors.  A finite mixture of $K$ discrete types is the standard
tractable formulation (Arcidiacono & Miller, 2011; Kasahara & Shimotsu, 2009).

The package already provides the ingredients — `bellman_operator()` solves the
Bellman equation for each type, `em_iterate()` updates posterior type weights,
and `new_transition_model()` parameterises type-specific transitions — but the
user must currently glue them together manually:

1. Write a custom mixture log-likelihood function that solves $K$ Bellman
   problems and log-sum-exp-mixes per-individual contributions.
2. Build per-individual log-likelihood vectors by hand (vectorised `ccp[cbind()]`
   + `rowsum()` over agent IDs, plus transition contributions).
3. Wrap `em_iterate()` in a hand-written EM loop with a custom M-step `optim()`
   call.
4. Compute standard errors with `stats::optimHess()` manually.
5. Simulate mixed-type panels by looping over individual DGPs.

This extension consolidates all five tasks into a single `ddcm_mixture()` entry
point with proper S3 methods, eliminating approximately 150 lines of
application-specific boilerplate (as measured in the `dev/econ768_solution.R`
reference script).

### Mathematics

Let there be $K$ unobserved types with mixing probabilities
$\boldsymbol{\pi} = (\pi_1, \ldots, \pi_K)$, $\sum_k \pi_k = 1$.
Type $k$ has utility parameters $\theta_k$ and (optionally) transition
parameters $\gamma_k$.  Some components may be shared across types.

**Per-individual log-likelihood under type $k$:**

$$\ell_{ik}(\theta_k, \gamma_k) = \underbrace{\sum_t \log P(a_{it} \mid s_{it};\, \theta_k, \gamma_k)}_{\text{choice}} + \underbrace{\sum_t \log P(s_{i,t+1} \mid s_{it}, a_{it};\, \gamma_k)}_{\text{transition}}$$

**Observed-data log-likelihood (mixture):**

$$\ell(\boldsymbol{\theta}, \boldsymbol{\gamma}, \boldsymbol{\pi}) = \sum_i \log \sum_{k=1}^K \pi_k \exp\bigl[\ell_{ik}(\theta_k, \gamma_k)\bigr]$$

This is evaluated via the log-sum-exp trick for numerical stability.

**MLE-NFXP** maximises $\ell$ directly over
$(\boldsymbol{\theta}, \boldsymbol{\gamma}, \boldsymbol{\pi})$ using
`optim()` (Nelder-Mead + BFGS refinement), with $K$ inner Bellman solves
per function evaluation.

**EM-NFXP** alternates:

- **E-step:** Compute posterior type probabilities
  $\tau_{ik} = \pi_k \exp(\ell_{ik}) / \sum_{k'} \pi_{k'} \exp(\ell_{ik'})$
  via `em_iterate(loglik_mat, ...)`.

- **M-step:** Maximise the expected complete-data log-likelihood
  $Q = \sum_i \sum_k \tau_{ik}[\log \pi_k + \ell_{ik}]$ over
  $(\boldsymbol{\theta}, \boldsymbol{\gamma})$, and update
  $\pi_k = \bar\tau_{\cdot k}$.

**Type-count selection** via BIC:
$\text{BIC}_K = -2\ell^* + p_K \log N$ where $p_K$ is the total number of
free parameters under $K$ types.

### Design — User-facing API

```r
# ── Mixture DGP simulation ──────────────────────────────────────────────
mix_dgp <- new_mixture_dgp(
  dgp_list    = list(dgp_t1, dgp_t2),
  weights     = c(0.73, 0.27)        # mixing probabilities
)
sim <- simulate_dgp(mix_dgp, n_agents = 300, n_periods = 5, seed = 42)

# ── MLE-NFXP for the mixture ───────────────────────────────────────────
fit_mle <- ddcm_mixture(
  data             = sim,
  n_types          = 2L,
  util_fn          = util_fn,
  theta_init       = list(type1 = th1, type2 = th2),  # or single vector with shared/free map
  beta             = 0.95,
  id_var           = "agent_id",
  transition_model = tm_custom,
  gamma_init       = list(type1 = g1, type2 = g2),
  shared           = list(theta = c("a2", "a3", "a4"), gamma = c("g2")),
  method           = "mle",           # "mle" (full NFXP) or "em" (EM-NFXP)
  weight_param     = "logit",         # parameterisation of pi ("logit" or "raw")
  control          = list(maxit = 25000)
)

summary(fit_mle)   # SEs via vcov.ddcm_mixture (optimHess)
coef(fit_mle)      # full parameter vector with type labels
predict(fit_mle)   # posterior type probabilities per individual

# ── EM-NFXP for the mixture ────────────────────────────────────────────
fit_em <- ddcm_mixture(
  data = sim, n_types = 2L, util_fn = util_fn,
  theta_init = list(type1 = th1, type2 = th2),
  beta = 0.95, id_var = "agent_id",
  transition_model = tm_custom,
  gamma_init = list(type1 = g1, type2 = g2),
  shared = list(theta = c("a2", "a3", "a4"), gamma = c("g2")),
  method = "em",
  em_control = list(max_iter = 40, tol = 1e-5)
)

# ── BIC-based type selection ───────────────────────────────────────────
select_n_types(data = sim, util_fn = util_fn, ..., max_types = 4L)
```

### Key internal components

**`indiv_loglik()`** — Vectorised per-individual log-likelihood computation.
Given a CCP matrix and a set of (optionally dense) transition matrices, plus
pre-extracted observation and transition-triple vectors, returns a numeric
vector of length $N_{\text{ind}}$.  Uses `ccp[cbind(obs_s, obs_a)]` for the
choice component and the `.trans_loglik_vec()` pattern for the transition
component, aggregated per individual via `rowsum()`.  This mirrors the
scalar-total computation inside `nfxp_solve_joint()` / `vcov.ddcm()` but
returns the per-individual breakdown needed by the E-step.

**`mixture_loglik()`** — Wraps $K$ calls to `bellman_operator()` +
`indiv_loglik()`, applies the log-sum-exp mixture, and returns the scalar
observed-data log-likelihood.  Handles the shared/free parameter mapping so
that a single flat optimisation vector unpacks correctly into $K$ type-specific
$(\theta_k, \gamma_k)$ pairs.

**`em_mixture_loop()`** — Implements the full EM-NFXP iteration:
1. Solve $K$ Bellman problems at current parameters.
2. Build `loglik_mat` ($N_{\text{ind}} \times K$) via `indiv_loglik()`.
3. Call `em_iterate(loglik_mat, ...)` for the E-step.
4. Optimise $Q(\boldsymbol{\theta}, \boldsymbol{\gamma} \mid \boldsymbol{\tau})$ for the M-step.
5. Check convergence; repeat.

### New files

```
R/mixture.R              # ddcm_mixture(): top-level entry point
                         # new_mixture_dgp(): declares a mixture DGP
                         # mixture_loglik(): observed-data mixture LL
                         # em_mixture_loop(): full EM-NFXP iteration
                         # indiv_loglik(): vectorised per-individual LL
                         # select_n_types(): BIC-based type-count selection
                         # .unpack_mixture_par(): shared/free parameter bookkeeping
                         # .extract_obs_indices(): pre-extract obs_s, obs_a, trans triples

R/methods_mixture.R      # print.ddcm_mixture, summary.ddcm_mixture,
                         # coef.ddcm_mixture, vcov.ddcm_mixture,
                         # logLik.ddcm_mixture, predict.ddcm_mixture
                         # (predict returns posterior type assignment)

tests/testthat/test-mixture.R
vignettes/finite-mixture.Rmd
```

### Modified files

| File | Change |
|---|---|
| `R/dgp.R` | `new_dgp()` and `simulate_dgp()` gain a mixture dispatch: when the DGP is class `"ddcm_mixture_dgp"`, each agent is drawn from a type-specific DGP according to the mixing probabilities |
| `R/em_types.R` | Minor: `em_iterate()` gains an option to return the observed-data log-likelihood path across outer EM iterations (currently returns only the final value) |
| `R/methods.R` | `as_dgp.ddcm_mixture()` converts a fitted mixture object back to a mixture DGP for re-simulation |
| `NAMESPACE` | Export `ddcm_mixture`, `new_mixture_dgp`, `select_n_types`, `indiv_loglik`, and S3 methods |
| `man/` | New `.Rd` files for all exported functions |

### Unit tests — `tests/testthat/test-mixture.R`

```r
# ── DGP and simulation ──────────────────────────────────────────────────
test_that("new_mixture_dgp() validates weights sum to 1", { ... })
test_that("simulate_dgp(mixture_dgp) produces correct type proportions", { ... })
test_that("simulated type assignment is reproducible under fixed seed", { ... })

# ── Per-individual log-likelihood ───────────────────────────────────────
test_that("indiv_loglik() sums to total LL from ddcm_loglik_cpp", { ... })
test_that("indiv_loglik() includes transition component when P given", { ... })
test_that("indiv_loglik() handles single-period panels (no transitions)", { ... })

# ── MLE-NFXP mixture ───────────────────────────────────────────────────
test_that("mixture MLE recovers theta, gamma, pi from 2-type DGP (tol 10%)", { ... })
test_that("mixture MLE with shared parameters enforces equality", { ... })
test_that("vcov.ddcm_mixture spans all free parameters", { ... })
test_that("summary.ddcm_mixture prints SEs and type weights", { ... })

# ── EM-NFXP mixture ────────────────────────────────────────────────────
test_that("EM-NFXP converges to same estimates as MLE-NFXP (tol 5%)", { ... })
test_that("EM-NFXP observed-data LL is monotonically non-decreasing", { ... })
test_that("predict(fit_em) returns posterior type probabilities that sum to 1", { ... })
test_that("EM posterior correctly assigns agents to generating type (>80%)", { ... })

# ── Type selection ─────────────────────────────────────────────────────
test_that("select_n_types picks K=2 when DGP has 2 types", { ... })
test_that("select_n_types picks K=1 when DGP is homogeneous", { ... })
test_that("BIC is correctly computed from loglik and parameter count", { ... })

# ── Edge cases ─────────────────────────────────────────────────────────
test_that("ddcm_mixture with n_types = 1 reduces to ddcm()", { ... })
test_that("mixture with only theta-specific params (shared gamma) works", { ... })
test_that("mixture with only gamma-specific params (shared theta) works", { ... })
```

### Vignette addition

New vignette `vignettes/finite-mixture.Rmd`: *"Unobserved heterogeneity:
finite-mixture estimation with `ddcm`"* — end-to-end example using a
two-type labor-supply model:

1. Declare two-type DGP via `new_mixture_dgp()` and simulate a mixed panel.
2. Estimate the mixture via MLE-NFXP (`method = "mle"`) — show `summary()`,
   `coef()`, `vcov()`, and comparison to true parameters.
3. Estimate via EM-NFXP (`method = "em"`) — show the EM convergence path,
   posterior type assignment, and comparison to MLE.
4. Type-count selection via `select_n_types()` with BIC table.
5. Counterfactual: simulate policy under a type-weighted average DGP vs
   type-specific DGPs.

### Impact on `dev/econ768_solution.R`

With this extension, Problem 3 of the reference solution collapses from
~170 lines of custom code to:

```r
# 3(a) MLE-NFXP mixture
fit_mix <- ddcm_mixture(
  data = dt_mix, n_types = 2L, util_fn = util_fn,
  theta_init = list(type1 = theta1, type2 = theta2),
  beta = 0.95, id_var = "agent_id",
  transition_model = tm_labor,
  gamma_init = list(type1 = gamma1, type2 = gamma2),
  shared = list(theta = c("a2", "a3", "a4"), gamma = c("g2")),
  method = "mle")
summary(fit_mix)

# 3(b) EM-NFXP mixture
fit_em <- update(fit_mix, method = "em",
                 em_control = list(max_iter = 30, tol = 1e-5))
summary(fit_em)
predict(fit_em)  # posterior type probabilities
```

### Dependencies

Extension 4b (DGP lab) provides `new_dgp()` / `simulate_dgp()` to dispatch
mixture DGP simulation; Extension 5 provides `em_iterate()` for the E-step;
Extension 6 (joint transitions) allows type-specific $\gamma_k$ to be
estimated within each Bellman solve.  Extension 1 (Rcpp) ensures the $K$
Bellman inner loops remain fast.  No new C++ code is needed — the existing
`bellman_operator()`, `ddcm_loglik_cpp()`, and `.trans_loglik_vec()` are
reused internally.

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

## Extension 11 — Cross-Domain Economics / Finance Showcase

### Motivation

Once the core econometric machinery is in place, the next adoption constraint
is not computation but **translation across applications**.  Researchers in
labor, IO, household finance, banking, corporate finance, asset pricing, and
public economics need to see how the same structural toolkit maps into their
own decision problems, data layouts, and counterfactual questions.

This extension creates a final outward-facing layer for `ddcm`: a curated
showcase of how the package's methodology applies across a **wide array of
domains in economics and finance**.

### Core idea

For each domain, provide a compact, reproducible end-to-end example that:

1. states the economic problem in domain language,
2. maps that problem into `ddcm()` primitives,
3. estimates at least one structural model,
4. compares at least two methodological routes where useful, and
5. demonstrates a counterfactual, diagnostic, or synthetic-data exercise.

The purpose is twofold:

- **methodology showcase** — prove the package is general-purpose rather than
  tied to a single canonical bus-replacement example;
- **on-ramp for new users** — help applied researchers recognise their own
  problem class quickly and copy an appropriate template.

### Candidate showcase domains

- **Labor economics** — job search, retirement timing, schooling choice,
  occupational switching, migration.
- **Industrial organisation** — entry/exit, replacement, inventory, capacity
  choice, durable-goods adoption.
- **Household finance** — refinancing, mortgage default, insurance contract
  choice, portfolio rebalancing.
- **Banking and corporate finance** — lending, liquidity management, capital
  adjustment, investment timing.
- **Asset pricing / trading** — dynamic participation, rebalancing bands,
  transaction-cost timing, market-making inventory control.
- **Public / environmental economics** — programme take-up, compliance,
  energy-efficiency adoption, abatement technology switching.

### New files

```
vignettes/domain-labor.Rmd       # Job search / retirement / schooling example
vignettes/domain-io.Rmd          # Entry-exit / maintenance / adoption example
vignettes/domain-finance.Rmd     # Refinancing / default / portfolio timing example
vignettes/domain-banking.Rmd     # Lending / liquidity / capital management example
dev/domain-showcase-plan.md      # Roadmap for sectors, datasets, and curation
inst/examples/                   # Reusable scripts and toy-data prep by domain
```

### Modified files

| File | Change |
|---|---|
| `README.md` | Add a domain gallery linking users to economics and finance showcases |
| `pkgdown` articles index | Group vignettes by application domain as well as by method |
| `vignettes/synthetic-data-lab.Rmd` | Point readers from methodology examples to domain-specific Monte Carlo exercises |
| `dev/cicd-and-release.md` | Add launch / dissemination notes for domain-facing examples and articles |

### Unit tests

This extension is documentation-heavy rather than solver-heavy, so the main
test burden is reproducibility:

```r
test_that("domain showcase datasets build reproducibly", { ... })
test_that("domain vignette helper scripts run end-to-end", { ... })
test_that("all domain examples dispatch to documented estimators", { ... })
```

### Vignette / article additions

Possible showcase titles:

- *"Dynamic discrete choice in labor economics with `ddcm`"*
- *"Entry, exit, and replacement models in industrial organisation"*
- *"Household finance timing models with structural DDC"*
- *"Liquidity, lending, and dynamic control in banking applications"*

These materials should emphasise **problem translation** and **method choice**,
not only package syntax.

### Dependencies

This extension depends most strongly on Extension 4b (synthetic-data lab) and
the shipped estimator stack, because strong domain showcases should combine
real-data estimation, synthetic validation, and counterfactual analysis.  It
also benefits from Extension 5 (MSL) for heterogeneity-heavy finance problems
and from Extension 10 for market-structure applications that evolve naturally
into dynamic games.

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

---

## Contributor Exercise List

The methods below are well-defined, have clear positions in the literature, and
would add genuine value to the package, but they are narrower in scope, more
niche in applied use, or follow so directly from the core extensions that they
do not require separate architectural planning.  They are listed here as
starting points for new contributors or future implementation sprints.

Each item references the extension(s) it builds on and the primary literature
reference.

### Inner-loop numerical methods

- **Finite-horizon backward recursion with terminal scrap value** — extend
  `ddcm_solve_finite()` to accept an arbitrary terminal value function $V_T(s)$
  rather than assuming $V_T = 0$.  Straightforward given the existing backward
  induction loop.  Ref: Arcidiacono & Miller (2011).

- **Finite dependence reduction** — when the utility function satisfies the
  finite-dependence condition (two action sequences that lead to the same state
  distribution after $D$ periods), the continuation value collapses to a finite
  sum.  Implement as `finite_dep = TRUE` inside the CCP solver.  Requires a
  check that the user's utility satisfies the condition.  Ref: Arcidiacono &
  Miller (2011).

- **K-stage NPL stopping** — the existing `npl_iter` argument already
  implements this partially.  Document the asymptotic properties for finite K
  and add a test confirming that K=1 matches the plain Hotz-Miller estimator.
  Ref: Aguirregabiria & Mira (2002).

- **Multigrid / hierarchical Bellman** — solve on a coarse grid first, use the
  coarse solution to warm-start a finer grid.  Useful for continuous-state
  approximations in Extension 7.  No new file needed; add as an option in
  `approx_bellman_iterate()`.

- **Forward simulation for CCP continuation values** (Hotz, Miller, Sanders &
  Smith) — instead of inverting the Hotz-Miller mapping algebraically, estimate
  continuation values by simulating forward paths from the first-stage CCPs.
  Implement as `inner_ccp = "inversion" | "simulation"` option in
  `solver_ccp.R`.  Ref: discussed in Aguirregabiria & Mira (2010) survey.

- **Spectral / Chebyshev collocation for the Bellman equation** — represent $V$
  as a Chebyshev polynomial and solve the Bellman operator as a collocation
  problem.  More accurate than linear interpolation for smooth value functions.
  Implement as `method = "chebychev"` inside Extension 7's `approx_vf`.  No new
  extension needed.  Ref: Aguirregabiria & Mira (2010) survey.

### Outer-loop estimators

- **CCP pseudo-likelihood with generated regressors bias correction** — the
  two-step CCP estimator has finite-sample bias because the first-stage CCPs
  are estimated.  Several analytic and bootstrap corrections exist.  Implement
  as `bias_correct = TRUE` option in `solver_ccp.R`.  Ref: CCP pseudo-likelihood
  literature.

- **Efficient Method of Moments (EMM)** — use the score of an auxiliary
  model as moment conditions and minimise their distance from zero under the
  structural model.  Requires Extension 3b (SMM infrastructure) and an
  auxiliary model class.  Ref: general structural econometrics literature.

- **Indirect Inference** — simulate data at candidate $\theta$, estimate an
  auxiliary model on both real and simulated data, and match the auxiliary
  estimates.  Requires Extension 3b (SMM / simulation infrastructure).  Ref:
  general structural econometrics literature.

- **Minimum distance on CCP differences** — estimate $\theta$ by minimising
  the weighted distance between model-implied CCPs $P(a \mid s;\theta)$ and
  first-stage empirical CCPs $\hat P(a \mid s)$.  A computationally cheap
  alternative to pseudo-likelihood that does not require the inner Bellman solve.
  Implement as `algorithm = "md_ccp"` in `dispatch.R`.  Ref: Hotz & Miller (1993).

- **Semiparametric DDC** — relax the distributional assumption on $\varepsilon$
  to only require mean independence.  Identification follows from Magnac &
  Thesmar (2002).  This requires substantial econometric scaffolding (discrete
  instruments, normalisation) and is better suited to a companion package.
  Ref: Magnac & Thesmar (2002).

- **Nonparametric first-stage CCPs with regularisation** — replace the
  empirical frequency CCP estimator with a regularised version (kernel, LASSO
  logit, or random forest).  Implement as `ccp_method = "empirical" | "kernel"
  | "lasso"` argument to `estimate_transitions()` / `solver_ccp.R`.

- **Set estimators for partially identified models** — when multiple equilibria
  exist (dynamic games) or exclusion restrictions are weak, point identification
  fails.  Computing identified sets requires linear programming; implement via
  `lpSolve` or `Rglpk`.  Ref: Magnac & Thesmar (2002) and dynamic games
  literature.

### Heterogeneity and unobservables

- **Observed individual fixed effects** — allow $u(s, a, x_i;\theta)$ where
  $x_i$ is a time-invariant individual characteristic.  Straightforward given
  Extension 2 (custom utility): add $x_i$ columns to the state space table.

- **Random effects / random coefficients** — $\theta \sim F(\mu, \Sigma)$
  across individuals.  Integrate out $\theta$ via MSL (Extension 5) or
  Gaussian quadrature.  Implement as `random_effects = list(theta = ...)` in
  `ddcm()`.  Ref: MSL literature.

- **Finite mixture of types with EM** — **elevated to Extension 6b**.  See
  the full specification above for the complete design including
  `ddcm_mixture()`, `new_mixture_dgp()`, `indiv_loglik()`,
  `select_n_types()`, and S3 methods.  Ref: Arcidiacono & Miller (2011);
  Kasahara & Shimotsu (2009).

- **Duration / renewal models** — DDC models where the state includes time
  since last action.  Implement as a special state-space construction helper
  `build_duration_space()` that augments the user's state table with a duration
  counter.  No solver changes needed.

### Dynamic games (extensions to Extension 10)

- **Correlated equilibrium estimation** — extend Extension 10 beyond MPE to
  allow for correlated equilibria, which require only one round of CCP
  estimation rather than a fixed-point iteration.  Ref: Pakes et al. (2007).

- **Entry / exit games** — dynamic oligopoly with free entry and exit.  The
  state includes the number of active competitors; payoffs depend on the
  industry structure.  Standard BBL approach applies after Extension 10.
  Ref: Bajari, Benkard & Levin (2007).

- **Asymmetric information games** — agents observe private signals; the
  equilibrium concept is Bayesian MPE.  Requires augmenting the belief state
  and is closely related to Extension 5b (HMM filtering).  For a future
  contributor after Extensions 5b and 10 are complete.

- **Mean-field / large-N approximation** — when N is large, the cross-sectional
  distribution of states becomes a sufficient statistic for aggregate behaviour.
  The Bellman equation is solved in the mean-field limit, avoiding the
  exponential state-space blowup.  Particularly useful combined with Extension 7
  (approximate VF).  Ref: mean-field game literature.

### Bayesian extensions (after Extensions 8–9)

- **Hierarchical Bayes** — multi-level prior $\theta_i \sim N(\mu, \Sigma)$
  with hyperpriors on $(\mu, \Sigma)$.  Natural extension of Extension 8 using
  Stan's hierarchical modelling.  Enables partial pooling across agents or
  markets.

- **Posterior predictive policy analysis** — use posterior draws from
  Extension 8 to propagate parameter uncertainty into counterfactual policy
  simulations, reporting credible intervals on welfare measures rather than
  point estimates.

- **Variational Bayes** — mean-field variational approximation to the posterior
  as a faster alternative to MCMC.  Implement via `torch` (autograd for the
  ELBO) as an option within Extension 9's SBI infrastructure.

- **MCMC with particle Marginal MH (PMMH)** — for HMM models (Extension 5b),
  the exact likelihood is expensive.  PMMH uses a particle filter inside
  Metropolis-Hastings, giving exact-in-expectation inference.  Builds on
  Extensions 5b and 8.  Ref: Andrieu, Doucet & Holenstein (2010).
