---
title: "ddcm Extension Roadmap"
---

# Extension Roadmap

This document specifies the files, tests, vignette sections, and mathematical
foundations needed to extend `ddcm`.  Extensions are presented in the order
they should be implemented so that each one stands on the shoulders of the
previous ones.

As of `ddcm` 0.19.0, the first fifteen roadmap items and all ten refactoring
phases (R0a–R0j) are complete.  Extensions `3b`, `4`, `4b`, `5b`, `6`, and
`6b` are counted explicitly:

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
- **Extension 6b** — finite-mixture estimation
  (`ddcm_mixture()`, `new_mixture_dgp()`, `select_n_types()`,
  `indiv_loglik()`, `em_mixture_loop()`, `as_dgp.ddcm_mixture()`) is shipped.
- **Extension 7** — approximate value-function methods
  (`approx_bellman_iterate()`, linear/GAM/GP/NN approximators, and active-state,
  random-state, on-policy, and prioritized-replay sampling strategies) is
  shipped.
- **Extension 8** — full Bayesian estimation
  (`ddcm_bayes()`, `make_prior()`, `prior_density()`, Stan-backed MCMC, and
  posterior summaries/prediction helpers) is shipped.
- **Extension 9** — simulation-based inference / neural posterior estimation
  (`compute_summary_stats()`, `sbi_simulate()`, `ddcm_sbi()`, `sbi_predict()`,
  and `ddcm_sbi` S3 methods) is shipped.
- **Extension 10** — multi-agent / dynamic games
  (`new_game()`, `ddcm_game()`, `compute_mpe()`, `npl_game()`,
  `bbl_estimate()`, `check_equilibrium()`, `equilibrium_ccps()`, and
  `build_joint_state_space()`) is shipped.

The roadmap below is therefore best read in two parts:

- **Extensions 1–10** are retained as historical design notes documenting the
  implementation intent and dependencies of features that now exist.
- **Extension 11** — parallelism layer (OpenMP + future.apply) is shipped (v0.18.0).
- **Extension 12** — cross-domain economics / finance showcase is shipped (v0.19.0).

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
| Jointly estimated transition parameters | **Extension 6** ✅ DONE (v0.11.0) |
| Parallelism layer (OpenMP + plain R via future.apply) | **Extension 11** ✅ DONE (v0.18.0) |
| Cross-domain economics / finance showcase | **Extension 12** ✅ DONE (v0.19.0) |
| K-stage NPL | Already supported via `npl_iter`; document only |
| Semiparametric / nonparametric | Contributor list |
| Set estimators | Contributor list |
| EMM / Indirect Inference | Contributor list |
| All other inner-loop accelerators (Aitken, Steffensen, SQUAREM, Anderson, ε, Newton-MPI, SOR, randomised, multigrid, concave-monotone) | ✅ DONE (v0.4.0) |
| Finite-mixture estimation (MLE + EM) | **Extension 6b** ✅ DONE (v0.12.0) |
| Approximate VF (linear/GAM/GP/NN) + four sampling strategies + SMM/GMM support | **Extension 7** ✅ DONE (v0.14.0) |
| Multi-agent / dynamic games (`new_game()`, `ddcm_game()`, `compute_mpe()`, `npl_game()`, `bbl_estimate()`) | **Extension 10** ✅ DONE (v0.16.3) |
| Config-object refactor (`bellman_opts`) | **Refactoring R0a** ✅ DONE (v0.13.0) |
| Shared model-likelihood core (`model_loglik`) | **Refactoring R0b** ✅ DONE (v0.13.0) |
| File decomposition (split giant files) | **Refactoring R0c** ✅ DONE (v0.13.0) |
| EM convergence hardening & diagnostics | **Refactoring R0d** ✅ DONE (v0.13.0) |
| Shared test fixtures (`helper-fixtures.R`) | **Refactoring R0e** ✅ DONE (v0.13.0) |
| C++ shared header & file split | **Refactoring R0f** ✅ DONE (v0.13.0) |
| S3 method consistency & vcov dedup | **Refactoring R0g** ✅ DONE (v0.13.0) |
| Dense-P / softmax / nlminb-scale dedup | **Refactoring R0h** ✅ DONE (v0.13.0) |
| Performance inconsistency fixes | **Refactoring R0i** ✅ DONE (v0.13.0) |
| Project polish & CRAN readiness | **Refactoring R0j** ✅ DONE (v0.13.0) |

The roadmap now comprises **fifteen shipped extensions** (`1`, `2`, `3`, `3b`,
`4`, `4b`, `5`, `5b`, `6`, `6b`, `7`, `8`, `9`, `10`, `11`), **ten completed refactoring phases**
(`R0a`–`R0j`, all done in v0.13.0), and **one forward-looking extension**
(`12`).  All refactoring prerequisites for future extensions are complete.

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
6.  Jointly estimated transition parameters ← builds on 1, 2, 4  ✅ DONE (v0.11.0)
6b. Finite-mixture estimation (MLE + EM)  ← builds on 4b, 5, 6; unlocks 11  ✅ DONE (v0.12.0)

--- REFACTORING PHASES — ALL COMPLETE ✅ (v0.13.0) ---
R0a. bellman_opts config object     ✅ DONE — eliminated parameter-threading explosion
R0b. Shared model_loglik core       ✅ DONE — eliminated 6 copy-pasted NLL closures
R0c. File decomposition              ✅ DONE — split 1800-line files into focused modules
R0d. EM convergence hardening        ✅ DONE — robust convergence + iteration diagnostics
R0e. Shared test fixtures            ✅ DONE — eliminated ~400 lines of duplicated test setup
R0f. C++ shared header & file split  ✅ DONE — deduplicated C++ primitives, split bellman.cpp
R0g. vcov deduplication              ✅ DONE — unified 4 copy-pasted vcov implementations
R0h. Dense-P / softmax / scale dedup ✅ DONE — extracted ~15 micro-patterns into shared helpers
R0i. Performance inconsistency fixes ✅ DONE — prebuilt cache for joint, warm-start for HMM
R0j. Project polish & CRAN readiness ✅ DONE — vignette consistency, DESCRIPTION, CI, S3 docs
--- END REFACTORING PHASES ---

7.  Approximate value function (GAM / NN) ← builds on 1, 6, R0a; unlocks 10  ✅ DONE (v0.14.0)
8.  Full Bayesian estimation (Stan) ← builds on 4, 6, R0b  ✅ DONE (v0.14.2)
9.  Approximate Bayesian / SBI      ← builds on 7, 8  ✅ DONE (v0.16.0)
10. Multi-agent / dynamic games     ← builds on 1, 6, 7, R0a  ✅ DONE (v0.16.3)
11. Parallelism layer               ← builds on 1, 5b, 6b; transparent speedup across all paths  ✅ DONE (v0.18.0)
12. Cross-domain economics / finance showcase ← builds on 4b, 6b, R0c, and the core estimators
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
GMM/SMM → (independent of inner-loop; can run in parallel with Extensions 3–6b)

REFACTORING (inserted after 6b, before 7):
R0a (bellman_opts) → R0b (model_loglik) → R0c (file splits) → R0d (EM hardening)
R0e (test fixtures)     — independent, can run in parallel with R0a
R0f (C++ header split)  — independent, can run in parallel with R0a-R0d
R0g (vcov dedup)        — depends on R0b (shared helpers live there)
R0h (dense-P/softmax)   — depends on R0b (helpers may co-locate)
R0i (perf fixes)        — depends on R0a (uses bellman_opts)
R0j (CRAN polish)       — independent, can run in parallel with everything
  R0a → every future extension that touches Bellman (7, 8, 10)
  R0b → every future extension that evaluates likelihoods (8, 9)
  R0c → maintainability gate for all future work
  R0d → prerequisite for robust mixture / HMM / Bayesian workflows
  R0e → test maintainability gate
  R0f → C++ maintainability gate
  R0g → consistency gate for all solver classes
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

## Extension 6 — Jointly Estimated Transition Parameters ✅ DONE (v0.11.0)

> **Implemented in v0.11.0.** Three transition model types (`"ordered_logit"`,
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

## Extension 6b — Finite-Mixture Estimation ✅ DONE (v0.12.0)

> **Implemented in v0.12.0.** Elevated from the Contributor Exercise List.  The existing `em_iterate()`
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

### Dependencies

Extension 4b (DGP lab) provides `new_dgp()` / `simulate_dgp()` to dispatch
mixture DGP simulation; Extension 5 provides `em_iterate()` for the E-step;
Extension 6 (joint transitions) allows type-specific $\gamma_k$ to be
estimated within each Bellman solve.  Extension 1 (Rcpp) ensures the $K$
Bellman inner loops remain fast.  No new C++ code is needed — the existing
`bellman_operator()`, `ddcm_loglik_cpp()`, and `.trans_loglik_vec()` are
reused internally.

---

## Refactoring R0a — Config-Object Refactor (`bellman_opts`) ✅ DONE (v0.13.0)

### Motivation

As of v0.12.0, twelve Bellman-related tuning parameters (`bellman_tol`,
`bellman_iter`, `inner_algo`, `engine`, `m`, `k_eval`, `omega`, `frac`,
`seed`, `n_coarse`, `coarse_tol`, `error_dist`) are manually threaded through
**4–5 call layers**: `ddcm()` → `ddcm_solve_infinite()` → `nfxp_solve()` →
`bellman_operator()`, and in the mixture path an additional two layers via
`em_mixture_loop()` → `.compute_loglik_mat()` → `.build_type_bellman()`.
A grep count across the four heaviest files shows **~249 references** to these
parameters.  This makes every function signature bloated (up to 45 parameters
for `ddcm()`), every new Bellman option a multi-file edit, and the code
difficult to read or extend.

### Design

Introduce a lightweight S3 constructor `bellman_opts()` that bundles all
Bellman tuning into a single validated list:

```r
#' @export
bellman_opts <- function(tol        = 1e-10,
                         max_iter   = 10000L,
                         inner_algo = "auto",
                         engine     = "auto",
                         error_dist = "ev1",
                         m          = 5L,
                         k_eval     = 20L,
                         omega      = 1.5,
                         frac       = 0.3,
                         seed       = 42L,
                         n_coarse   = NULL,
                         coarse_tol = NULL) {
  # validate, return structure(..., class = "bellman_opts")
}
```

Every function that currently accepts the 12 individual Bellman parameters
gains a single `opts = bellman_opts()` argument instead.  The old individual
arguments are retained in `ddcm()` and `ddcm_mixture()` **only** for
backward compatibility, coalesced into an `opts` object at the top of those
functions.  All internal functions (`ddcm_solve_infinite()`, `nfxp_solve()`,
`ccp_solve()`, `em_mixture_loop()`, `.compute_loglik_mat()`,
`.build_type_bellman()`, etc.) accept only `opts`.

### Scope of changes

| File | Change |
|---|---|
| `R/bellman_opts.R` (NEW) | Constructor, validator, print method |
| `R/solver_bellman.R` | `bellman_operator()` accepts `opts`; internal dispatch unpacks from it |
| `R/solver_nfxp.R` | `nfxp_solve()`, `nfxp_solve_joint()` accept `opts` |
| `R/solver_ccp.R` | `ccp_solve()` accepts `opts` |
| `R/solver_mpec.R` | `mpec_solve()` accepts `opts` |
| `R/solver_smm.R` | `smm_solve()`, `gmm_solve()` accept `opts` |
| `R/dispatch.R` | `ddcm_solve_infinite()`, `ddcm_solve_finite()` accept `opts` |
| `R/ddcm.R` | `ddcm()` coalesces individual args → `opts`; passes `opts` downstream |
| `R/mixture.R` | `ddcm_mixture()` coalesces → `opts`; `em_mixture_loop()`, `.compute_loglik_mat()`, `.build_type_bellman()`, `.make_mle_nll()` all accept `opts` |
| `R/hmm.R` | `nfxp_solve_hmm()`, `ddcm_hmm()` accept `opts` |
| `R/methods.R` | `vcov.ddcm()`, `predict.ddcm()` unpack `opts` from fitted object |
| `R/methods_mixture.R` | `vcov.ddcm_mixture()` unpacks `opts` |
| `R/dgp.R` | `solve_dgp()`, `monte_carlo_study()` accept `opts` |
| `NAMESPACE` | Export `bellman_opts` |
| `man/bellman_opts.Rd` | New man page |

### Estimated impact

- Removes **~180 lines** of parameter forwarding across the package.
- Reduces `ddcm()` from 45 → ~33 formal arguments.
- Reduces `ddcm_mixture()` from 31 → ~20 formal arguments.
- Makes adding a new Bellman option (e.g. a damping parameter) a **1-file**
  change instead of ~6 files.

### Unit tests — `tests/testthat/test-bellman-opts.R` (NEW)

```r
test_that("bellman_opts() creates valid defaults", { ... })
test_that("bellman_opts() validates inputs", { ... })
test_that("bellman_opts round-trips through ddcm()", {
  # Fit with individual args, fit with opts, compare results
})
test_that("backward-compat: individual args in ddcm() still work", { ... })
test_that("opts stored on fitted object for vcov/predict reuse", { ... })
```

### Migration strategy

1. Add `bellman_opts.R` with constructor + validator.
2. Add `opts` argument to `bellman_operator()` alongside existing args;
   if `opts` is non-NULL, it overrides individual args.  Existing tests
   pass unchanged.
3. Convert internal callers one file at a time (dispatch → nfxp → ccp →
   mixture → hmm → dgp), running `R CMD check` after each.
4. Deprecate individual Bellman args in `ddcm()` and `ddcm_mixture()` docs
   with a note pointing to `bellman_opts()`.

### Dependencies

None — this is a pure refactoring with no functional change.

---

## Refactoring R0b — Shared Model-Likelihood Core ✅ DONE (v0.13.0)

### Motivation

The same negative-log-likelihood pattern is independently implemented in **6
places** across the codebase:

1. `nfxp_solve()` — inner `nll()` closure
2. `nfxp_solve_joint()` — inner `nll_joint()` closure
3. `ddcm_solve_finite()` — inner `nll()` closure
4. `ccp_solve()` — inner `pnll()` closure
5. `vcov.ddcm()` — rebuilds the NLL for Hessian computation
6. `vcov.ddcm_ccp()` — rebuilds the NLL for Hessian computation

Each independently: calls `util_fn(theta, S, K)`, runs `bellman_operator()`
or computes CCP from continuation values, indexes
`ccp[cbind(obs_state, obs_action)]`, takes `log(pmax(..., eps))`, and sums.
Additionally, `lapply(P, as.matrix)` for dense P conversion appears in 5+
places.

This copy-paste means every bug fix or performance improvement must be
replicated in 6 places, and new estimators must re-derive the same boilerplate.

### Design

Introduce two internal workhorse functions:

```r
# Given parameters, solve and return CCP + optionally transition matrices
.solve_model(theta, util_fn, P, beta, S, K, opts,
             gamma = NULL, transition_model = NULL, action_levels = NULL)
# → list(ccp, V, EV, P_dense)

# Given a solved model, compute per-observation log-likelihood
.obs_loglik(ccp, obs_s, obs_a, P_dense = NULL,
            trans_from = NULL, trans_act = NULL, trans_to = NULL)
# → numeric vector (one entry per observation or per individual)
```

The NLL closures in every solver then reduce to:

```r
nll <- function(theta) {
  sol <- .solve_model(theta, util_fn, P, beta, S, K, opts)
  if (is.null(sol)) return(1e15)
  -sum(.obs_loglik(sol$ccp, obs_s, obs_a))
}
```

Also extract a helper `.as_dense_P(P)` to replace the repeated
`lapply(P, as.matrix)` + zero-row-fix pattern.

### Scope of changes

| File | Change |
|---|---|
| `R/model_loglik.R` (NEW) | `.solve_model()`, `.obs_loglik()`, `.as_dense_P()` |
| `R/solver_nfxp.R` | `nfxp_solve()` and `nfxp_solve_joint()` NLL closures simplified |
| `R/solver_ccp.R` | `ccp_solve()` `pnll()` closure simplified |
| `R/dispatch.R` | `ddcm_solve_finite()` NLL closure simplified |
| `R/methods.R` | `vcov.ddcm()`, `vcov.ddcm_ccp()` reuse `.solve_model()` |
| `R/methods_mixture.R` | `vcov.ddcm_mixture()` reuses `.solve_model()` |
| `R/mixture.R` | `.compute_loglik_mat()` and per-type M-step NLL use shared core |
| `R/dgp.R` | `simulate_dgp()` dense-P conversion uses `.as_dense_P()` |
| `R/simulator.R` | Dense-P conversion uses `.as_dense_P()` |

### Estimated impact

- Eliminates **~6 independent NLL implementations** (roughly 300 lines of
  duplicated logic).
- Eliminates **~5 copies** of the dense-P conversion pattern.
- Future estimators (Bayesian, approximate) get the NLL for free.
- Bug fixes to likelihood computation propagate automatically to all solvers.

### Unit tests — `tests/testthat/test-model-loglik.R` (NEW)

```r
test_that(".solve_model returns correct CCP for known DGP", { ... })
test_that(".obs_loglik matches manual computation", { ... })
test_that(".as_dense_P preserves row-stochastic property", { ... })
test_that("nfxp_solve with shared core matches previous results", {
  # Regression: re-run existing test-solvers.R fixture, compare
})
test_that("vcov.ddcm with shared core matches previous results", { ... })
```

### Migration strategy

1. Create `R/model_loglik.R` with the three helpers.
2. Write `test-model-loglik.R` to validate them against known DGPs.
3. Refactor one solver at a time (nfxp → ccp → dispatch → mixture),
   verifying numerical equivalence after each via existing tests.
4. Refactor `vcov.*()` methods last (they are called less frequently).

### Dependencies

**R0a** (`bellman_opts`) — `.solve_model()` accepts an `opts` object rather
than 12 individual Bellman parameters.

---

## Refactoring R0c — File Decomposition ✅ DONE (v0.13.0)

### Motivation

Three files have grown beyond maintainable size:

| File | Lines | Concerns |
|---|---|---|
| `R/mixture.R` | 1,817 | Parameter packing/unpacking, observation-index extraction, per-type Bellman dispatch, MLE objective, EM-NFXP loop, mixture DGP construction, mixture DGP simulation, type-count BIC selection |
| `R/methods.R` | 1,264 | S3 methods for `ddcm`, `ddcm_sim`, `ddcm_dgp`, `ddcm_dgp_sim`, `ddcm_mc_study` — five unrelated S3 classes in one file |
| `R/dgp.R` | 1,003 | DGP construction, solving, simulation, perturbation, Monte Carlo study — five distinct workflows |

Navigating, reviewing, and merging changes in files this large is error-prone.
Git diffs become unreadable, IDE outline panels are crowded, and unrelated
changes create merge conflicts.

### Design

Split each file along its natural concern boundaries.  No code changes —
pure file reorganisation.  Every function stays identical; only the file it
lives in changes.

#### `R/mixture.R` (1,817 lines) → 5 files

| New file | Contents | Approx lines |
|---|---|---|
| `R/mixture.R` | `ddcm_mixture()` top-level entry point, MLE dispatch, input validation | ~350 |
| `R/mixture_em.R` | `em_mixture_loop()`, `.compute_loglik_mat()`, `.make_mle_nll()` | ~400 |
| `R/mixture_helpers.R` | `.unpack_mixture_par()`, `.pack_mixture_par()`, `.pi_from_logit()`, `.mixture_spec_dims()`, `.extract_obs_indices()`, `.build_type_bellman()`, `.mixture_free_params()`, `indiv_loglik()` | ~400 |
| `R/mixture_dgp.R` | `new_mixture_dgp()`, `.simulate_mixture_dgp()` | ~200 |
| `R/mixture_select.R` | `select_n_types()`, `print.ddcm_type_selection` | ~250 |

#### `R/methods.R` (1,264 lines) → 3 files

| New file | Contents | Approx lines |
|---|---|---|
| `R/methods.R` | S3 methods for `ddcm` class: `print`, `summary`, `coef`, `logLik`, `vcov`, `predict`, `simulate`, `residuals`, `nobs`, `plot`, `update` | ~700 |
| `R/methods_dgp.R` | S3 methods for `ddcm_dgp`, `ddcm_dgp_sim`, `ddcm_sim`: `print`, `summary`, `plot` | ~350 |
| `R/methods_mc.R` | S3 methods for `ddcm_mc_study`: `print`, `summary`, `plot` | ~200 |

#### `R/dgp.R` (1,003 lines) → 3 files

| New file | Contents | Approx lines |
|---|---|---|
| `R/dgp.R` | `new_dgp()`, `solve_dgp()`, `.coerce_transitions()`, `.check_initial_dist()`, internal DGP helpers | ~350 |
| `R/dgp_simulate.R` | `simulate_dgp()`, `.apply_obs_design()`, `.compute_stationary()` | ~350 |
| `R/dgp_tools.R` | `perturb_dgp()`, `monte_carlo_study()`, `as_dgp()`, `as_dgp.ddcm()` | ~300 |

### Scope of changes

| Action | Count |
|---|---|
| New files created (by splitting) | 8 |
| Files removed (replaced by splits) | 0 (originals become smaller) |
| Functions moved | ~60 |
| Functions modified | 0 |
| Lines of code changed | 0 (pure move) |
| `NAMESPACE` changes | 0 (roxygen regenerates from `@export` tags) |
| `Collate:` in DESCRIPTION | Add explicit collation order if needed |

### Unit tests

No new tests needed — all existing tests must pass unchanged.  The CI gate
is `R CMD check --as-cran` with zero errors, warnings, or notes.

### Migration strategy

1. Create each new file by cutting the relevant functions from the old file
   and pasting into the new one.  Keep roxygen `@keywords internal` and
   `@export` tags intact.
2. Run `devtools::document()` to regenerate `NAMESPACE` and man pages.
3. Run `R CMD check` after each file split to catch any issues immediately.
4. If `R CMD check` warns about collation order, add a `Collate:` field to
   `DESCRIPTION`.

### Dependencies

None — this is a pure reorganisation.  Can be done before, after, or in
parallel with R0a and R0b.  However, doing R0c **after** R0a and R0b means
the files being split are already smaller (the parameter-threading and
NLL-duplication code will have been removed), resulting in cleaner splits.

---

## Refactoring R0d — EM Convergence Hardening & Diagnostics ✅ DONE (v0.13.0)

### Motivation

The current `em_mixture_loop()` checks convergence solely on the change in
observed-data log-likelihood:

```r
if (iter > 1L && abs(ll_path[iter] - ll_path[iter - 1L]) < tol) {
  converged <- TRUE
  ...
}
```

This has several weaknesses:

1. **Premature convergence on a flat likelihood surface.**  The LL may plateau
   while structural parameters $\theta_k$ and mixing weights $\pi_k$ are
   still moving.  This is especially common with weakly identified types.

2. **No parameter-change monitoring.**  Users cannot tell whether convergence
   was driven by actual parameter stability or by a flat objective.

3. **No iteration-level diagnostics.**  When the EM fails to converge, the
   user has no visibility into what went wrong — only a `converged = FALSE`
   flag.

4. **No Aitken acceleration diagnostic.**  The Aitken acceleration estimate
   of the asymptotic log-likelihood is a standard EM convergence diagnostic
   (Böhning et al., 1994) that provides a much sharper stopping criterion
   than raw LL change.

5. **Silent weight collapse.**  If a type's mixing weight drops to
   `min_weight` (effectively zero), the EM continues wasting compute on a
   degenerate component.  There is no warning or early stopping.

### Design

#### A. Multi-criterion convergence

Replace the single LL-change check with a joint criterion:

```r
ll_converged    <- abs(ll_path[iter] - ll_path[iter - 1L]) < tol_ll
param_converged <- max(abs(theta_new - theta_old)) < tol_param
weight_converged <- max(abs(weights_new - weights_old)) < tol_weight
converged <- ll_converged && (param_converged || weight_converged)
```

New `em_control` elements:

- `tol_ll` (default `1e-5`, current behaviour)
- `tol_param` (default `1e-4`)
- `tol_weight` (default `1e-4`)

The old `tol` name maps to `tol_ll` for backward compatibility.

#### B. Aitken acceleration diagnostic

Compute the Aitken estimate $\ell_\infty^{(t)}$ after iteration $t \geq 3$:

$$a^{(t)} = \frac{\ell^{(t)} - \ell^{(t-1)}}{\ell^{(t-1)} - \ell^{(t-2)}}$$
$$\ell_\infty^{(t)} = \ell^{(t-1)} + \frac{\ell^{(t)} - \ell^{(t-1)}}{1 - a^{(t)}}$$

Store in the returned object as `aitken_path`.  Optionally use
$|\ell_\infty^{(t)} - \ell^{(t)}| < \text{tol\_aitken}$ as an additional
stopping criterion (default `NULL` = disabled).

#### C. Verbose iteration logging

When `verbose = TRUE` (new `em_control` element, default `FALSE`):

```
[EM iter  1] LL = -12345.67  ΔLL = NA        Δθ = NA      Δπ = NA      weights = (0.50, 0.50)
[EM iter  2] LL = -12300.12  ΔLL = 45.55     Δθ = 0.324   Δπ = 0.031   weights = (0.53, 0.47)
[EM iter  3] LL = -12298.01  ΔLL = 2.11      Δθ = 0.018   Δπ = 0.005   weights = (0.54, 0.46)
...
[EM iter 12] LL = -12297.88  ΔLL = 0.00001   Δθ = 0.00002 Δπ = 0.00001 weights = (0.55, 0.45)  ✓ converged
```

#### D. Weight-collapse detection

After each E-step, check whether any type's weight has fallen below a
threshold (default `min_weight_warn = 0.01`).  If so:

- Issue `warning("Type k has near-zero weight (pi_k = ...). Consider reducing n_types.")`
- Optionally drop the degenerate type and continue with $K-1$ types
  (`drop_empty_types = FALSE` by default).

#### E. Richer return object

Add to the `em_mixture_loop()` return value:

| Field | Description |
|---|---|
| `theta_path` | List of $K$ matrices, each `n_iter × p_theta`, tracking parameter evolution |
| `weight_path` | `n_iter × K` matrix of mixing weights across iterations |
| `aitken_path` | Numeric vector of Aitken $\ell_\infty$ estimates |
| `convergence_criteria` | Named list recording which criteria triggered convergence |

These are also stored on the `ddcm_mixture` fitted object and available
via a new `em_diagnostics()` accessor.

### Scope of changes

| File | Change |
|---|---|
| `R/mixture_em.R` (after R0c split) | `em_mixture_loop()` gains multi-criterion convergence, Aitken diagnostic, verbose logging, weight-collapse detection, richer return |
| `R/mixture.R` | `ddcm_mixture()` passes new `em_control` elements; stores diagnostics on fitted object |
| `R/em_types.R` | `em_iterate()` optionally returns Aitken estimate |
| `R/methods_mixture.R` | New `em_diagnostics.ddcm_mixture()` accessor; `summary.ddcm_mixture()` prints convergence detail |
| `man/em_diagnostics.Rd` (NEW) | Man page for the accessor |

### Unit tests — `tests/testthat/test-em-convergence.R` (NEW)

```r
test_that("EM converges on well-separated two-type DGP", { ... })
test_that("EM detects weight collapse and warns", { ... })
test_that("Aitken diagnostic is monotone after burn-in", { ... })
test_that("verbose = TRUE produces expected message pattern", {
  expect_message(ddcm_mixture(..., em_control = list(verbose = TRUE)),
                 "\\[EM iter")
})
test_that("tol_param prevents premature convergence on flat LL", { ... })
test_that("theta_path and weight_path have correct dimensions", { ... })
```

### Dependencies

**R0a** (`bellman_opts`) — `em_mixture_loop()` uses the `opts` object.
**R0c** (file decomposition) — the edits target `mixture_em.R` (the split-out
EM file), but the refactoring can also be applied to the monolithic
`mixture.R` if R0c is deferred.

---

## Refactoring R0e — Shared Test Fixtures ✅ DONE (v0.13.0)

### Problem

The same Rust-model test fixture is independently copy-pasted across **7+
test files**.  The canonical patterns are:

| Fixture pattern | Duplicated in |
|---|---|
| `make_P2()` / `make_util2()` (2-state, 2-action) | `test-bellman.R`, `test-bellman-accel.R`, `test-rcpp.R`, `test-rcpp-accel.R` |
| `make_P20()` / `make_util20()` (20-state Rust) | `test-bellman-accel.R`, `test-rcpp-accel.R` |
| `rust_model` / `smm_fixture` (S=10, simulate panel) | `test-solvers.R`, `test-mpec.R`, `test-smm.R` |
| `make_bus_fixture()` / `util_fn_bus()` (S=8 bus) | `test-ddc.R` |
| Error-dist fixtures (`make_P2_ed()` etc.) | `test-error-dist.R` |

This accounts for **~400+ duplicated lines** of setup code and makes test
maintenance fragile — any change to the canonical model (e.g., adding a new
field to `ddcm_transitions`) must be applied in 7+ places.

### Solution

Create `tests/testthat/helper-fixtures.R` (automatically sourced by testthat
before all test files) containing:

```r
# Canonical 2-state fixture (used by bellman and rcpp tests)
make_P2 <- function() { ... }
make_util2 <- function() { ... }

# 20-state Rust-style fixture (used by accel and rcpp-accel tests)
make_P20 <- function() { ... }
make_util20 <- function() { ... }

# Parameterised Rust model fixture factory
make_rust_fixture <- function(S = 10L, n_bus = 200L, beta = 0.9,
                               n_periods = 100L, seed = 42L) { ... }

# Standard util_fn_bus for integration tests
util_fn_bus <- function(theta, S, K) { ... }
```

### Scope

- New file: `tests/testthat/helper-fixtures.R` (~120 lines)
- Modify: 7 test files to remove inline fixture definitions and call shared
  helpers instead
- Net lines removed: ~400
- No production code changes

### Validation

All existing tests must pass unchanged with `devtools::test()`.

---

## Refactoring R0f — C++ Shared Header & File Split ✅ DONE (v0.13.0)

### Problem

The C++ layer has five `.cpp` files with significant code duplication:

1. **Euler-Mascheroni constant `0.5772156649015329`** — hard-coded in 6+
   places across `bellman.cpp`, `emax.cpp`, and `loglik.cpp`.
2. **`emax_ev1_cpp()` is duplicated as inline `logsumexp_row()`** — identical
   row-wise log-sum-exp logic exists in both `emax.cpp` (standalone) and
   `bellman.cpp` (inlined in every accelerator).
3. **`dgCMatrix_to_sp_mat()` S4 slot parsing** — duplicated between
   `bellman.cpp` (sparse) and `mpec.cpp` (dense).  The dense path also
   parses S4 slots redundantly.
4. **Identical prologue/epilogue in all 10 accelerator functions** — each of
   the 10 acceleration methods in `bellman.cpp` copies the same ~15-line
   setup (parse `P_list`, convert to `sp_mat`, extract dimensions) and the
   same ~10-line finalise (convergence warning, `make_bellman_result()`).
5. **`#pragma GCC optimize` / `#pragma GCC target`** — copied at the top of
   all 5 `.cpp` files instead of being set in `Makevars`.
6. **`bellman.cpp` is 1,363 lines** — the 10 acceleration methods should be
   in a separate file for navigability.

### Solution

1. Create `src/ddcm_internal.h` shared header:
   ```cpp
   #pragma once
   #include <RcppArmadillo.h>
   constexpr double EULER_MASCHERONI = 0.5772156649015329;

   // Shared conversions
   arma::sp_mat dgCMatrix_to_sp_mat(SEXP x);
   arma::mat    dgCMatrix_to_dense(SEXP x);

   // Shared Bellman primitives
   arma::vec emax_ev1(const arma::mat& v);  // row-wise LSE + γ
   Rcpp::List make_bellman_result(
     const std::vector<arma::sp_mat>& P,
     const arma::mat& U, double beta,
     const arma::vec& V, int iter, double delta, bool converged
   );

   // Prologue: parse P_list → vector<sp_mat>, extract S, K
   struct BellmanSetup {
     int S, K;
     std::vector<arma::sp_mat> P;
     arma::mat U;
     arma::vec V;
   };
   BellmanSetup parse_bellman_args(Rcpp::List P_list,
                                    Rcpp::NumericMatrix util,
                                    Rcpp::NumericVector V_init);
   ```

2. Split `bellman.cpp` into:
   - `src/bellman_core.cpp` (~200 lines): VFI, Howard, prebuilt-cache,
     `pack_transitions_cpp()`, `make_bellman_result()`
   - `src/bellman_accel.cpp` (~800 lines): 10 accelerator methods
   - `src/ddcm_internal.cpp` (~150 lines): shared helper implementations

3. Move compiler pragmas to `Makevars`:
   ```makefile
   PKG_CXXFLAGS = -O3 -funroll-loops
   ```

### Scope

- New: `src/ddcm_internal.h`, `src/ddcm_internal.cpp`, `src/bellman_accel.cpp`
- Modify: `bellman.cpp` (split), `loglik.cpp`, `emax.cpp`, `mpec.cpp`,
  `hmm_filter.cpp` (all include shared header, remove duplicates)
- Modify: `src/Makevars` (add `PKG_CXXFLAGS`)
- No R-level API changes

### Validation

`R CMD check` must pass; C++/R numerical parity tests in `test-rcpp.R` and
`test-rcpp-accel.R` confirm no regressions.

---

## Refactoring R0g — S3 Method Consistency & vcov Deduplication ✅ DONE (v0.13.0)

### Problem

1. **vcov() is independently implemented 4 times** with near-identical logic:
   - `vcov.ddcm()` in `methods.R` (~90 lines)
   - `vcov.ddcm_ccp()` in `solver_ccp.R` (~80 lines, slow path recomputes)
   - `vcov.ddcm_mixture()` in `methods_mixture.R` (~60 lines)
   - Post-fit Hessian computation inlined in `ccp_solve()` (~30 lines)

   All four follow the pattern: build NLL closure → `optimHess()` →
   `solve()` with singular fallback → dimension-name the result.

2. **`.invert_hessian_robust()`** is called by `ccp_solve()` but defined
   elsewhere and could serve all four vcov implementations.

3. **print/summary/coef patterns across 6 solver classes** (`ddcm_nfxp`,
   `ddcm_ccp`, `ddcm_mpec`, `ddcm_smm`, `ddcm_gmm`, `ddcm_mixture`) each
   have independent `print.*()` and `summary.*()` methods with similar
   structure but inconsistent formatting (some use `sprintf`, some `cat`,
   some include AIC/BIC, some don't).

4. **Dual class name on transitions**: `ddcm_transitions` and
   `ddcm_transition` are both assigned, with `print.ddcm_transition` being a
   "legacy alias" for `print.ddcm_transitions`.  This should be consolidated.

### Solution

1. Extract `compute_vcov(theta, nll_fn, par_names)` — a single shared helper:
   ```r
   .compute_vcov <- function(theta, nll_fn, par_names = NULL) {
     H <- tryCatch(stats::optimHess(theta, nll_fn), error = function(e) NULL)
     if (is.null(H)) return(.na_vcov(length(theta), par_names))
     .invert_hessian_robust(H, par_names = par_names)
   }
   ```
   Place in `R/model_loglik.R` (R0b) or a new `R/vcov_helpers.R`.

2. Standardise print/summary formatting across solver classes with shared
   helper `.format_coef_table()` and `.format_model_header()`.

3. Remove `ddcm_transition` class (keep only `ddcm_transitions`) and the
   `print.ddcm_transition` legacy alias.

### Scope

- Modify: `methods.R`, `solver_ccp.R`, `methods_mixture.R`, `transitions.R`
- New helper: ~40 lines in `R/model_loglik.R` or `R/vcov_helpers.R`
- Net lines removed: ~150

---

## Refactoring R0h — Dense-P Conversion & Softmax Deduplication ✅ DONE (v0.13.0)

### Problem

Several small utility patterns are copy-pasted throughout the codebase:

1. **`lapply(P, as.matrix)` dense-P conversion** — appears in 5+ places:
   `solver_nfxp.R` (`nfxp_solve_joint()`), `solver_mpec.R`, `solver_smm.R`
   (`.smm_forward_moments()`), `solver_bellman.R` (`bellman_sor_r()`,
   `bellman_randomized_r()`, `bellman_multigrid_r()`), and `hmm.R`.
   Each callsite independently normalises rows (some add `/ rowSums(m)`,
   some don't).

2. **Row-wise softmax** — the pattern
   `rm <- apply(v, 1L, max); ev <- exp(v - rm); ccp <- ev / rowSums(ev)`
   is repeated in 8+ places: `ccp_solve()` (×2), `nfxp_solve()`,
   `.bellman_howard_r()`, `solver_mpec.R` (`.mpec_softmax()`), `errors.R`
   (`.ccp_gev()`), `mixture.R`, and `methods.R`.  Only `solver_mpec.R`
   extracts it as a named helper.

3. **nlminb scale extraction** — the pattern
   `nlminb_scale <- if (!is.null(user_scale)) user_scale else pmax(abs(theta_cur), 1e-4)`
   followed by `control$scale <- NULL` is duplicated in `nfxp_solve()`,
   `nfxp_solve_joint()`, `nfxp_solve_hmm()`, and `ccp_solve()`.

4. **`pmax(ccp, .Machine$double.eps)` safe-log guard** — appears in 10+
   places with slight variations (`pmax(p_ref, .Machine$double.eps)` vs
   `pmax(ccp[cbind(...)], .Machine$double.eps)`).

### Solution

Add to `R/utils.R` (or the new `R/model_loglik.R`):

```r
# Dense-P with row-normalisation
.as_dense_P <- function(P) {
  lapply(P, function(m) {
    d <- as.matrix(m)
    rs <- rowSums(d)
    d[rs == 0, ] <- 1.0 / ncol(d)
    d / rowSums(d)
  })
}

# Numerically stable row-wise softmax
.softmax_rows <- function(v) {
  rm <- apply(v, 1L, max)
  ev <- exp(v - rm)
  ev / rowSums(ev)
}

# Safe log (floor at machine epsilon)
.safe_log <- function(x) log(pmax(x, .Machine$double.eps))

# nlminb scale extraction
.extract_nlminb_scale <- function(theta, control) {
  scale <- control$scale
  control$scale <- NULL
  if (is.null(scale)) scale <- pmax(abs(theta), 1e-4)
  list(scale = scale, control = control)
}
```

### Scope

- New helpers: ~30 lines in `R/utils.R`
- Modify: ~15 callsites across 8 files
- Net lines removed: ~60
- No API changes

---

## Refactoring R0i — Performance Inconsistency Fixes ✅ DONE (v0.13.0)

### Problem

1. **`nfxp_solve_joint()` does not use the prebuilt transition cache** —
   `nfxp_solve()` calls `.ddcm_prebuilt_transitions(P)` once and then uses
   `.bellman_operator_prebuilt()` in the NLL closure, avoiding repeated S4
   slot parsing.  But `nfxp_solve_joint()` calls `bellman_operator()`
   directly, paying the S4 conversion cost on every likelihood evaluation.
   For a 200-state model with 500 optimizer iterations, this wastes ~100k
   S4 slot parses.

2. **`nfxp_solve_hmm()` creates `rep(0.0, S)` V_init on every NLL call** —
   the Bellman should be warm-started from the previous iterate's V, not
   cold-started from zero.

3. **`bellman_sor_r()` and `bellman_randomized_r()` call
   `lapply(P, as.matrix)` once** — this is correct for those methods, but
   inconsistent with the rest of the accelerator methods which use sparse
   matrices throughout.  The dense conversion is unavoidable for the per-state
   inner loop, but it should be documented.

### Solution

1. Add `.ddcm_prebuilt_transitions()` + `.bellman_operator_prebuilt()` to
   `nfxp_solve_joint()`, mirroring the pattern in `nfxp_solve()`.
2. In `nfxp_solve_hmm()`, warm-start V from the previous Bellman solution
   by capturing `V_prev` in the NLL closure.
3. Add a comment in `bellman_sor_r()` and `bellman_randomized_r()` explaining
   the dense conversion is intentional for per-state update performance.

### Scope

- Modify: `solver_nfxp.R` (~20 lines changed in `nfxp_solve_joint()`),
  `hmm.R` (~10 lines changed in `nfxp_solve_hmm()`)
- Performance impact: measurable speedup for joint estimation on S > 50

---

## Refactoring R0j — Project Polish & CRAN Readiness ✅ DONE (v0.13.0)

### Problem

A sweep of infrastructure, documentation, and vignettes found the following
issues that collectively make the package harder to maintain and are
blockers for a clean `R CMD check --as-cran` pass:

1. **30 S3 methods registered in NAMESPACE but lacking `@param`/`@return`
   roxygen** — the per-solver `print.ddcm_nfxp`, `print.ddcm_ccp`,
   `print.ddcm_mpec`, `print.ddcm_smm`, `print.ddcm_gmm`,
   `coef.ddcm_nfxp`, `coef.ddcm_ccp`, etc. have `#' @export` but no full
   roxygen block.  `R CMD check --as-cran` will flag them as
   "undocumented S3 methods".  Full list: `as_dgp.ddcm`, `coef.ddcm_ccp`,
   `coef.ddcm_gmm`, `coef.ddcm_mpec`, `coef.ddcm_nfxp`, `coef.ddcm_smm`,
   `logLik.ddcm_ccp`, `logLik.ddcm_gmm`, `logLik.ddcm_mpec`,
   `logLik.ddcm_nfxp`, `logLik.ddcm_smm`, `policy_function.ddcm`,
   `print.ddcm_ccp`, `print.ddcm_em_types`, `print.ddcm_error_dist`,
   `print.ddcm_gmm`, `print.ddcm_hmm_filter`, `print.ddcm_hmm_obs`,
   `print.ddcm_hmm_smoother`, `print.ddcm_mpec`, `print.ddcm_nfxp`,
   `print.ddcm_smm`, `print.ddcm_transitions`, `print.ddcm_type_selection`,
   `print.summary.ddcm`, `print.summary.ddcm_ccp`,
   `print.summary.ddcm_mixture`, `summary.ddcm_hmm_filter`,
   `summary.ddcm_hmm_smoother`, `value_function.ddcm`.

2. **Vignette YAML inconsistency** — 3 of 8 vignettes (`finite-mixture`,
   `joint-estimation`, `synthetic-data-lab`) lack `toc: true`,
   `number_sections: true`, `author:`, and `date:` fields that the other 5
   all include.

3. **Internal extension numbers leaked into vignette titles** —
   `finite-mixture.Rmd` title is *"Extension 6b: Finite-Mixture Estimation"*
   and `joint-estimation.Rmd` is *"Extension 6: Jointly Estimated Transition
   Parameters"*.  These internal designations should not appear in
   user-facing titles.

4. **DESCRIPTION missing metadata** — `URL:` and `BugReports:` fields are
   absent (recommended by the CRAN checklist in `dev/cicd-and-release.md`).
   The `Description:` paragraph does not mention finite-mixture estimation
   (the flagship v0.12.0 feature).

5. **`doc/finite-mixture.html`** — a stale pre-built vignette sits in `doc/`
   but is excluded from git tracking and the build.  Only 1 of 8 vignettes
   is pre-compiled there, creating confusion about whether the project uses
   `doc/` for caching.

6. **`figure/` directory missing** — `README.md` references
   `<img src="figure/logo.png" .../>` but no `figure/` directory exists,
   resulting in a broken logo on GitHub.

7. **`dev/cicd-and-release.md` stale test count** — the competitor-feature
   table says "326 tests" when the actual count is **474 test blocks /
   1,052 expectations**.

8. **No CI/CD pipeline** — no `.github/workflows/` directory exists.  The
   `cicd-and-release.md` playbook documents the desired R-CMD-check +
   codecov workflow but it has never been scaffolded.

### Solution

1. **Add `@rdname` or `@inheritParams` roxygen to all 30 methods** — group
   trivial per-solver methods under the generic's Rd page (e.g.
   `coef.ddcm_nfxp` → `@rdname coef.ddcm`).  For print methods that live
   in solver files, add minimal `@param x ... @return Invisibly returns x.`
   blocks so `devtools::document()` generates proper Rd stubs.

2. **Standardise vignette YAML** — add `toc: true`, `toc_depth: 3`,
   `number_sections: true`, `author: "ddcm package"`,
   `date: "\`r Sys.Date()\`"` to the 3 vignettes that lack them.

3. **Remove "Extension N:" prefixes** from user-facing vignette titles and
   `VignetteIndexEntry`.

4. **Add to DESCRIPTION:**
   ```
   URL: https://github.com/zvez-t/ddcm
   BugReports: https://github.com/zvez-t/ddcm/issues
   ```
   Update `Description:` to mention finite-mixture estimation.

5. **Delete `doc/finite-mixture.html`** or pre-build all 8 vignettes
   consistently (recommend deletion since `doc/` is already in
   `.Rbuildignore` and `.gitignore`).

6. **Create `figure/logo.png`** or remove the `<img>` tag from README.

7. **Update the test count** in `dev/cicd-and-release.md`.

8. **Scaffold `.github/workflows/R-CMD-check.yaml`** from
   `r-lib/actions/examples`.

### Scope

- Modify: 6+ R source files (roxygen blocks only), 3 vignettes (YAML only),
  DESCRIPTION, README.md, `dev/cicd-and-release.md`
- Create: `.github/workflows/R-CMD-check.yaml` (~30 lines)
- Delete: `doc/finite-mixture.html`
- Zero logic changes — purely documentation, metadata, and CI scaffolding

### Validation

- `devtools::document()` regenerates all man pages with no warnings
- `R CMD check --as-cran` passes with 0 NOTEs about undocumented methods
- All 8 vignettes render with consistent TOC, numbering, and metadata
- GitHub renders README logo correctly
- CI badge turns green

---

## Refactoring Dependency Order — ALL PHASES COMPLETE ✅ (v0.13.0)

```
R0a ✅ (bellman_opts) → R0b ✅ (model_loglik) → R0c ✅ (file splits) → R0d ✅ (EM hardening)
R0e ✅ (test fixtures)     — ran in parallel with R0a
R0f ✅ (C++ header split)  — ran in parallel with R0a-R0d
R0g ✅ (vcov dedup)        — depended on R0b
R0h ✅ (dense-P/softmax)   — depended on R0b
R0i ✅ (perf fixes)        — depended on R0a
R0j ✅ (CRAN polish)       — ran in parallel with everything

All phases complete. PASS 1316 | 0 errors | 0 warnings | 0 notes.
```

---

## Extension 7 — Approximate Value Function Methods ✅ DONE (v0.14.0)

> Historical design note: the shipped implementation diverges from this spec
> in several ways and also adds features not originally planned.
>
> **Divergences from spec:**
> - `approx_bellman_iterate()` and all helpers live in a standalone
>   `R/approx_vf.R` (not in `R/solver_bellman.R` as originally proposed).
> - Fitting helpers are internal (`\.fit_vf_gam()`, `\.fit_vf_gp()`,
>   `\.fit_vf_nn()`) rather than the exported `fit_vf_gam()` / `fit_vf_gp()`
>   proposed here.
> - No `inst/torch/` directory was created; the `torch` `nn_module` is defined
>   inline in `R/approx_vf.R` under a `requireNamespace("torch", ...)` guard.
>
> **Additions not in this spec:**
> - **Four sampling strategies** — `sampling = "uniform"` (default; random
>   uniform draw), `"stratified"` (equal-width bins, one draw per bin),
>   `"lhs"` (Latin Hypercube; one draw per slice with jitter), and
>   `"adaptive"` (residual-weighted; concentrates points where
>   `|V_new - V_old|` is largest from the previous iteration) — all validated
>   in `check_approx_vf()` and dispatched in `.sample_grid_points()`.
> - **SMM and GMM support** — `approx_vf` works with `algorithm = "smm"` and
>   `"gmm"` (and `"msl"`) in addition to `"nfxp"` and `"ccp"`.  Only MPEC
>   is explicitly blocked (Bellman is a hard constraint, incompatible with
>   approximate VF).
>
> All functions are documented, the test file `tests/testthat/test-approx-vf.R`
> exercises all four backends and all four sampling strategies, and
> `vignettes/approx-vf.Rmd` provides a full walkthrough with a large-S
> (S = 3 000) timing comparison against exact VFI.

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

### Optional dependencies

`mgcv`, `torch`, and `DiceKriging` are listed under `Suggests:` in
`DESCRIPTION`.  The base package installs and runs without them.  Every
entry-point in `R/approx_vf.R` must open with a `requireNamespace()` guard:

```r
if (!requireNamespace("mgcv", quietly = TRUE))
  stop_ddcm('Package "mgcv" is required for GAM approximation. ',
            'Install it with: install.packages("mgcv")')
```

Tests for these paths must use `skip_if_not_installed("mgcv")` (or `"torch"` /
`"DiceKriging"` as appropriate) so they are skipped on machines without the
optional package.

### Dependencies

Extension 1 (Rcpp) for fast Bellman operator evaluation at grid points;
Extension 6 (joint transitions) so the parametric $P$ can be evaluated
anywhere in state space (not just observed states).

---

## Extension 8 — Full Bayesian Estimation ✅ DONE (v0.14.2)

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
| `R/bayes.R` | `as.ddcm.ddcm_bayes()` should call `.solve_model()` (from `R/model_loglik.R`, R0b) to recover `V` and `ccp` at the posterior-mean `theta` rather than re-implementing the Bellman call |
| `DESCRIPTION` | `Suggests: cmdstanr, posterior` |
| `NAMESPACE` | Export `ddcm_bayes`, `as.ddcm.ddcm_bayes` |

> **Note (R0a):** The `bellman.stan` functions block replicates Bellman iteration in Stan math for HMC leapfrog steps.  On the R side, `as.ddcm.ddcm_bayes()` recovers the final solution via `bellman_operator(..., opts = bellman_opts())` — not flat `tol`/`max_iter` params.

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

### Optional dependencies

`cmdstanr` and `posterior` are listed under `Suggests:` in `DESCRIPTION`.
The base package installs and runs without them.  `R/bayes.R` must guard both
at the top of `ddcm_bayes()`:

```r
if (!requireNamespace("cmdstanr", quietly = TRUE))
  stop_ddcm('Package "cmdstanr" is required for Bayesian estimation. ',
            'Install it with: install.packages("cmdstanr")')
if (!requireNamespace("posterior", quietly = TRUE))
  stop_ddcm('Package "posterior" is required for Bayesian estimation. ',
            'Install it with: install.packages("posterior")')
```

Tests must use `skip_if_not_installed("cmdstanr")` and
`skip_if_not_installed("posterior")`.

### Dependencies

Extension 4 (error distribution) provides the CCPs used in the likelihood;
Extension 6 (joint transitions) so $\gamma$ can also be given priors;
Extension 1 (Rcpp) so Bellman can be called inside HMC leapfrog steps.

---

## Extension 9 — Approximate Bayesian Inference via Neural Networks ✅ COMPLETE (v0.16.0)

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
| `R/methods.R` | `simulate.ddcm()` already provides a clean forward-simulation API (unchanged by R0c split); `sbi_simulate()` should call it rather than re-implementing panel simulation |
| `R/dgp_simulate.R` | `simulate_dgp()` (R0c) is the canonical forward simulator — `sbi_simulate()` should wrap this directly for DGP-based simulation budgets |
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

### Optional dependencies

`torch` is listed under `Suggests:` in `DESCRIPTION` (first introduced in
Extension 7; no duplicate entry needed).  Every entry-point in `R/sbi.R` must
guard it:

```r
if (!requireNamespace("torch", quietly = TRUE))
  stop_ddcm('Package "torch" is required for neural posterior estimation. ',
            'Install it with: install.packages("torch")')
```

Tests must use `skip_if_not_installed("torch")`.

### Dependencies

Extension 7 (torch infrastructure and approximate VF, which introduced the
`torch` dependency and the forward simulator); Extension 8 (Bayesian
formulation clarifies what posterior we are approximating); Extension 5
(non-separable errors, where this approach is most valuable because the
likelihood is intractable).

---

## Extension 10 — Multi-Agent Framework / Dynamic Games ✅ DONE (v0.16.3)

> Historical design note: the original plan below assumed deeper integration
> with `ddcm()` dispatch, approximate-VF-backed joint-state approximations,
> and joint transition estimation.  The shipped implementation on `main`
> delivers the core dynamic-game API as a separate entry point centered on
> `new_game()`, `ddcm_game()`, `compute_mpe()`, `npl_game()`,
> `bbl_estimate()`, and `build_joint_state_space()`.  High-dimensional
> approximate-VF support for games remains a natural follow-on extension.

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

### Shipped file changes

| File | Change |
|---|---|
| `R/state_space.R` | `build_joint_state_space()`: Cartesian product of per-agent spaces |
| `R/utils.R` | Add `"npl_game"` and `"bbl"` to `check_algorithm()` |
| `R/dispatch.R` | Add `ddcm_dispatch_game()` helper for game-specific algorithm validation |
| `DESCRIPTION` | Add `future` and `future.apply` to `Suggests:` |

### Optional dependencies

`future` and `future.apply` are listed under `Suggests:` in `DESCRIPTION`.
Parallel game solving is opt-in; the sequential fallback must always work
without them.  Guard parallel paths in `R/game.R`:

```r
if (parallel) {
  if (!requireNamespace("future", quietly = TRUE))
    stop_ddcm('Package "future" is required for parallel game solving. ',
              'Install it with: install.packages("future")')
  if (!requireNamespace("future.apply", quietly = TRUE))
    stop_ddcm('Package "future.apply" is required for parallel game solving. ',
              'Install it with: install.packages("future.apply")')
}
```

Tests that use `parallel = TRUE` must use `skip_if_not_installed("future")`.

### Tests

```r
test_that("joint state space has correct dimensions for N agents", { ... })
test_that("new_game() validates action sets and payoff closures", { ... })
test_that("NPL game converges on a 2-player binary-action DGP", { ... })
test_that("BBL game estimator runs and returns CCPs", { ... })
test_that("equilibrium_ccps() returns per-agent CCP matrices", { ... })
test_that("check_equilibrium() reports max best-response deviation", { ... })
test_that("print / summary / coef / logLik / plot methods work", { ... })
```

### Vignette addition

New vignette `vignettes/dynamic-game.Rmd`: *"Dynamic duopoly: estimating
Markov Perfect Equilibrium"* — two-firm capacity investment game estimated
with NPL-game and BBL, equilibrium CCP comparison, counterfactual policy
analysis.

### Dependencies

Extension 1 (Rcpp) materially helps because even low-dimensional joint-state
problems can grow quickly.  The currently shipped Extension 10 implementation
does **not** yet depend on approximate-VF integration or joint transition-model
estimation, though both remain natural follow-ons for larger games.

---

## Extension 11 — Parallelism Layer (OpenMP + Plain R) ✅ DONE (v0.18.0)

### Motivation

The package offloads all inner-loop algebra to single-threaded C++/Armadillo
(Extension 1) and already uses the prebuilt transition cache and warm-start
heuristics (R0i) to avoid redundant work.  The remaining bottlenecks are
**embarrassingly parallel**: independent Bellman solves across mixture types,
independent agent sequences in the HMM panel log-likelihood, independent
simulation replications in DGP studies and SBI, and independent row/column
operations inside the core Bellman inner loop.  This extension adds optional
multi-core execution at two levels — plain R via `future.apply` and C++ via
OpenMP `#pragma omp` directives — with no change to any numerical algorithm
or public API.

**Implementation note (from codebase scan):** `src/Makevars` already emits
`$(SHLIB_OPENMP_CXXFLAGS)` in both `PKG_CXXFLAGS` and `PKG_LIBS`, so the
OpenMP compiler/linker flags are already present at build time.  No existing
`.cpp` file uses any `#pragma omp` directive — the infrastructure is wired up
but unused, meaning C++ parallelism requires only pragma annotations and no
build-system changes.  `RcppParallel` is therefore **not** a required
dependency; `#pragma omp parallel for` / `reduction` over arma-owned or
read-only R-managed data is sufficient for all planned C++ sites.

### Opportunity inventory

#### Plain R — `future.apply::future_lapply`

| Priority | Site | File | Loop structure | Notes | Expected gain |
|---|---|---|---|---|---|
| 🔴 High | `.compute_loglik_mat()` | `R/mixture_em.R` | `for (k in seq_len(n_types))` — K independent Bellman solves per EM iteration | Dominant cost per EM pass; columns of `loglik_mat` are disjoint writes | ≤ K× per EM iter |
| 🔴 High | `monte_carlo_study()` | `R/dgp_tools.R` | `for (rep in seq_len(n_reps))` — independent generate-and-estimate cycles | Uses `seed + rep` per rep, fully independent | ≤ `n_workers`× |
| 🟡 Medium | `select_n_types()` | `R/mixture_select.R` | `for (k in seq_len(max_types))` — independent `ddcm_mixture()` fits | `set.seed(seed)` called on main thread before loop; each worker must use `set.seed(seed + k)` inside body | ≤ `max_types`× |
| 🟡 Medium | `em_mixture_loop()` per-type M-step | `R/mixture_em.R` | `for (k in seq_len(n_types))` — per-type `nlminb` when `share_params = FALSE` | Reads `tau`, `obs_info` as read-only; writes to disjoint `theta_list[[k]]` / `gamma_list[[k]]` | ≤ K× per M-step |
| 🟡 Medium | `sbi_simulate()` | `R/sbi.R` | `for (r in seq_len(n_simulations))` — independent forward-simulation calls | All RNG via R functions; workers must each set their own seed | ≤ `n_workers`× |
| 🟡 Medium | `bbl_estimate()` agent loop | `R/equilibrium.R` | `for (nm in agent_names)` — independent BBL moment build per agent | Contains `sample.int()` / `set.seed()` inside; requires per-worker PRNG strategy before parallelising | ≤ N agents× |
| 🟢 Low | `npl_game()` | `R/equilibrium.R` | `lapply(agent_names, update_agent)` — per-agent `nlminb` given fixed opponents' CCPs | **Already has `if (isTRUE(parallel)) future.apply::future_lapply(...)` at line 339 — infrastructure complete, just disabled by default** | ≤ N agents× |

`compute_mpe()` uses a Gauss-Seidel agent sweep (each agent reads the updated CCPs of the preceding agent in the same pass) and is **not** parallelisable in its current form without switching to a Jacobi variant.

#### C++ — `#pragma omp parallel for` / `reduction`

OpenMP is already compiled in via `$(SHLIB_OPENMP_CXXFLAGS)` in `src/Makevars`; no new build infrastructure is needed.

| Priority | Site | File | Parallelism structure | Notes | Expected gain (8 cores) |
|---|---|---|---|---|---|
| 🔴 High | `hmm_panel_loglik_cpp()` — agent loop | `src/hmm_filter.cpp` | `#pragma omp parallel for reduction(+:total_ll)` over N independent `forward_single()` calls | `mat alpha_dummy` currently declared **outside** the loop and passed by reference — must be moved **inside** the loop body (thread-local allocation) | **4–8×** per call |
| 🔴 High | `emax_ev1_inplace()` — row loop | `src/ddcm_internal.cpp` | `#pragma omp parallel for` over S independent row log-sum-exp computations | Purely arma-owned memory; inner `k` loop stays serial per thread | 3–5× per VFI step |
| 🔴 High | `softmax_rows_inplace()` — row loop | `src/ddcm_internal.cpp` | `#pragma omp parallel for` over S independent row softmax computations | Same pattern as above | 3–5× per VFI step |
| 🟡 Medium | `emax_mc_cpp()` — state loop | `src/emax.cpp` | `#pragma omp parallel for reduction(+:...)`  over S independent MC rows | Draw matrix pre-supplied by caller — no RNG inside loop; **best OMP candidate in emax.cpp** | 4–7× |
| 🟡 Medium | `emax_normal_cpp()` — state loop | `src/emax.cpp` | `#pragma omp parallel for` over S rows after main-thread RNG call | `Rcpp::rnorm()` called once on main thread before the loop; seed set via `Rcpp::Function("set.seed")` callback — must stay on main thread | 4–7× |
| 🟡 Medium | `ccp_normal_cpp()` — state loop | `src/emax.cpp` | `#pragma omp parallel for` over S rows after main-thread RNG call | Same RNG-pre-generation pattern as `emax_normal_cpp` | 4–6× |
| 🟡 Medium | `policy_utility()` — row loop | `src/ddcm_internal.cpp` | `#pragma omp parallel for` over S independent rows | Writes to private row of arma matrix | 2–4× |
| 🟡 Medium | `policy_eval_step()` — row loop | `src/ddcm_internal.cpp` | `#pragma omp parallel for` over S independent rows | Delegates to `compute_ev_cols` then independent per-s accumulation | 2–4× |
| 🟢 Low | `compute_ev_cols()` — action loop | `src/ddcm_internal.cpp` | `#pragma omp parallel for` over K independent sparse mv-products | K is typically 2–5; overhead may exceed gain for small K | ≤ K× (K ≥ 4) |

### Thread-safety requirements

Several patterns in the current code are not thread-safe and must be
addressed before activating parallel execution:

1. **R's global RNG in C++** — `Rcpp::rnorm()`, `Rcpp::runif()`, and
   `Rcpp::Function("set.seed")` must not be called from worker threads.
   Fix: generate all random draws on the main thread before entering the
   parallel region and pass a read-only pointer into workers.
   `emax_mc_cpp()` already does this correctly (draws supplied by caller);
   `emax_normal_cpp()` and `ccp_normal_cpp()` already pre-generate `eps`
   on the main thread before the state loop — the state loop itself is
   already safe to parallelize.

2. **`Rcpp::warning()` in convergence guards** — appears in
   `src/bellman.cpp` (4 call sites) and `src/bellman_accel.cpp` (6 call
   sites); not in `hmm_filter.cpp`, `ddcm_internal.cpp`, or `emax.cpp`.
   If any future work parallelises loops in `bellman.cpp` /
   `bellman_accel.cpp`, replace `Rcpp::warning()` with
   `std::atomic<bool> warn_flag`; emit on main thread after the parallel
   region.  The current Extension 11 parallel targets (`hmm_filter.cpp`,
   `ddcm_internal.cpp`, `emax.cpp`) have no `Rcpp::warning()` calls and are
   not affected.

   **→ Not a blocker for Extension 11.**

3. **Armadillo reference counting** — arma objects use lazy copy-on-write
   semantics that are not safe across threads if assignments occur inside
   workers.  Inside `#pragma omp parallel for` bodies, do not assign arma
   objects that alias shared storage; use local arma temporaries or raw
   `double*` pointer arithmetic for intermediate per-thread storage.
   **Concrete fix required:** in `hmm_panel_loglik_cpp()`, `mat alpha_dummy`
   is declared outside the agent loop and passed by reference into
   `forward_single()` — this is an arma alias shared across all threads.
   Move the declaration inside the loop body so each OMP thread gets its
   own local `alpha_dummy`.

4. **Shared read-only arma objects** — `const arma::mat&` and
   `const arma::sp_mat&` arguments are read-only and safe to share across
   threads without copies as long as no arma assignment or iterator
   invalidation occurs inside workers.  `hmm_filter.cpp` accesses
   `P_dense`, `Emit`, `Ccp`, `Init` (all const-ref) inside the agent loop —
   safe to share.

5. **R-level RNG in parallel R workers** — `set.seed(seed)` called once
   on the main thread before loops in `select_n_types()` and
   `bbl_estimate()` means sequential draws. When forking to parallel
   workers, each worker must set its own seed inside the body
   (e.g. `set.seed(seed + k)`) to maintain reproducibility and avoid
   contention on R's RNG state.

### Mathematics

No algorithmic change.  The Bellman contraction fixed-point,
HMM forward algorithm, MC Emax integrals, and EM type posteriors
are all mathematically unchanged.  Parallelism is purely an execution
strategy: the same floating-point operations are performed; only the
scheduling and summing-reduction order may differ (associativity of
floating-point addition means results may differ in the last one or two
ULPs from the serial path, which is acceptable).

### New files

```
R/parallel_opts.R           # ddcm_parallel_plan(workers = N): sets both
                            #   RcppParallel::setThreadOptions(numThreads = N) [optional]
                            #   or omp_set_num_threads(N) via a minimal .Call wrapper
                            #   and options("ddcm.workers" = N)
                            # Exported helper for users who want a single call
                            # to configure both levels.
tests/testthat/test-parallel-rcpp.R
tests/testthat/test-parallel-r.R
```

No new `.cpp` files are required.  All C++ parallel paths are added inline
via `#pragma omp` annotations to existing files (`src/hmm_filter.cpp`,
`src/ddcm_internal.cpp`, `src/emax.cpp`).  A compile-time guard
`#ifdef _OPENMP` wraps each parallel region so the package builds cleanly
on platforms where OpenMP is absent (CRAN macOS builders).

### Modified files

| File | Change |
|---|---|
| `src/hmm_filter.cpp` | Agent loop in `hmm_panel_loglik_cpp()`: (1) move `mat alpha_dummy;` declaration **inside** the loop body; (2) add `#pragma omp parallel for reduction(+:total_ll)` wrapped in `#ifdef _OPENMP` |
| `src/ddcm_internal.cpp` | Add `#pragma omp parallel for` (under `#ifdef _OPENMP`) to `emax_ev1_inplace()`, `softmax_rows_inplace()`, `policy_utility()`, and `policy_eval_step()` row loops; optionally `compute_ev_cols()` action loop (guard with `K >= 4` check) |
| `src/emax.cpp` | Add `#pragma omp parallel for` (under `#ifdef _OPENMP`) to the state loops in `emax_mc_cpp()`, `emax_normal_cpp()`, and `ccp_normal_cpp()`; RNG pre-generation already on main thread in all three cases |
| `src/Makevars` | **No change required** — `$(SHLIB_OPENMP_CXXFLAGS)` is already present in both `PKG_CXXFLAGS` and `PKG_LIBS` |
| `R/mixture_em.R` | `.compute_loglik_mat()`: replace `for (k in seq_len(n_types))` with `future.apply::future_lapply` when `getOption("ddcm.workers", 1L) > 1L`; collect columns via `do.call(cbind, result_list)`. Also parallelise per-type M-step loop in `em_mixture_loop()` (no-shared-params branch) |
| `R/mixture_select.R` | `select_n_types()`: replace outer `for (k in seq_len(max_types))` with `future_lapply`; add `set.seed(seed + k)` inside each worker body |
| `R/dgp_tools.R` | `monte_carlo_study()`: replace `for (rep in seq_len(n_reps))` with `future_lapply`; each worker uses `seed + rep` (already in loop body) |
| `R/sbi.R` | `sbi_simulate()`: replace simulation budget loop with `future_lapply`; add per-worker seed |
| `R/equilibrium.R` | `npl_game()` already has `future_lapply` behind `parallel = FALSE`; expose this via `getOption("ddcm.workers")` instead of a separate argument. `bbl_estimate()` agent loop: replace with `future_lapply`; replace `sample.int()` calls with a per-worker `set.seed(seed + worker_id)` strategy |
| `DESCRIPTION` | Add `future.apply` to `Imports` (currently in `Suggests`); no new `LinkingTo` entries needed |
| `NAMESPACE` | Export `ddcm_parallel_plan` |
| `man/ddcm_parallel_plan.Rd` | New man page for the parallel-plan helper |

### User-facing API

No new arguments in `ddcm()`, `ddcm_mixture()`, or any solver.  Users
configure parallelism in one of two ways:

**C++-level** (controls OpenMP thread count for `emax_ev1`, `softmax_rows`,
`policy_utility`, `policy_eval_step`, `compute_ev_cols`, HMM panel loglik,
`emax_mc_cpp`, `emax_normal_cpp`, `ccp_normal_cpp`):
```r
openmp_set_threads(8L)   # thin .Call wrapper around omp_set_num_threads
# or equivalently via the convenience helper:
ddcm_parallel_plan(workers = 8L)
```

**R-level** (controls mixture EM type loop, MC study, SBI simulation,
transition-type loop in games):
```r
options("ddcm.workers" = 8L)
```

**Both at once** (convenience helper):
```r
ddcm_parallel_plan(workers = 8L)   # sets both
ddcm_parallel_plan(workers = 1L)   # restore single-threaded (CRAN-safe default)
```

The default everywhere is single-threaded (`workers = 1L`), preserving full
CRAN compatibility and reproducibility on machines without TBB.

### Expected speedups (reference: 8-core machine)

| Workload | Path | Expected wall-clock factor |
|---|---|---|
| HMM NFXP, N = 500 agents, 1 000 opt iters | `hmm_panel_loglik_cpp` OMP reduction | **4–8×** across the full optimisation |
| Bellman VFI, S = 5 000, per step | `emax_ev1` + `softmax_rows` OMP parallel for | **3–5×** per iteration |
| Finite-mixture EM, K = 3 types | `.compute_loglik_mat()` future_lapply | **≤ 3×** per EM iteration |
| Finite-mixture EM, K = 3, M-step (no shared params) | `em_mixture_loop()` per-type nlminb future_lapply | **≤ 3×** per M-step |
| MC study, n\_reps = 200 | `monte_carlo_study()` future_lapply | **≤ 8×** (core-bound) |
| MC Normal Emax, S = 2 000, R = 500 | `emax_mc_cpp` OMP parallel for | **4–7×** |
| Normal Emax / CCP, S = 2 000 | `emax_normal_cpp` / `ccp_normal_cpp` OMP parallel for | **4–7×** |
| `select_n_types()`, max\_types = 5 | per-K `ddcm_mixture()` future_lapply | **≤ 5×** |
| BBL agent estimation | `bbl_estimate()` agent-loop future_lapply | ≤ N agents× |

### Unit tests

#### `tests/testthat/test-parallel-rcpp.R`

```r
test_that("parallel hmm_panel_loglik matches serial result (tol 1e-8)", { ... })
# ↑ also verifies alpha_dummy is no longer shared (races would produce NaN/Inf)
test_that("parallel emax_ev1_inplace matches serial result (tol 1e-12)", { ... })
test_that("parallel softmax_rows_inplace matches serial result (tol 1e-12)", { ... })
test_that("parallel policy_utility matches serial result (tol 1e-12)", { ... })
test_that("parallel emax_mc_cpp matches serial result (same draws, tol 1e-10)", { ... })
test_that("parallel emax_normal_cpp matches serial result (tol 1e-8)", { ... })
test_that("parallel ccp_normal_cpp matches serial result (tol 1e-8)", { ... })
```

#### `tests/testthat/test-parallel-r.R`

```r
test_that("parallel .compute_loglik_mat matches serial (K = 2, tol 1e-10)", { ... })
test_that("parallel em_mixture_loop M-step matches serial (K = 2, tol 1e-10)", { ... })
test_that("parallel select_n_types picks same K as serial (same seed)", { ... })
test_that("parallel monte_carlo_study mean theta matches serial (tol 5%)", { ... })
test_that("parallel sbi_simulate matches serial moment vector (same seed)", { ... })
test_that("parallel bbl_estimate agent loglik matches serial (tol 1e-8)", { ... })
test_that("ddcm_parallel_plan restores single-thread default cleanly", { ... })
test_that("npl_game parallel = TRUE matches sequential result", { ... })
# ↑ npl_game already has the infrastructure; test should verify the
#   getOption("ddcm.workers") path triggers future_lapply
```

All tests that exercise multi-threaded paths use
`skip_on_cran()` and verify that the single-threaded path (default) still
passes on every platform without any parallel infrastructure.

### Vignette addition

New section in `vignettes/bellman-solvers.Rmd`: *"Multi-core execution"* —
benchmark table showing wall-clock times for VFI (S = 1 000 / 5 000 / 20 000)
and HMM panel loglik (N = 100 / 500 / 2 000) across 1, 2, 4, and 8 threads;
instructions for `ddcm_parallel_plan()`; CRAN reproducibility note.

### Dependency policy update

| Addition | Type | Reason |
|---|---|---|
| `future.apply` | `Imports` (promote from `Suggests`) | R-level parallel paths use `future_lapply` directly; guarding with `requireNamespace` is no longer appropriate once it is a first-class feature |
| `RcppParallel` | Not required | OpenMP already compiled in via `$(SHLIB_OPENMP_CXXFLAGS)` in `src/Makevars`; `#pragma omp` annotations suffice for all planned C++ sites |

OpenMP availability is auto-detected by the toolchain; when absent (some
macOS CRAN builders) the `#ifdef _OPENMP` guards ensure the package builds
as single-threaded without any code change or user intervention.

### Dependencies

Extension 1 (Rcpp/Armadillo infrastructure — all C++ parallel workers
build on top of the existing shared-header primitives); Extension 5b (the
HMM panel log-likelihood is the single highest-ROI OpenMP target and its
architecture is defined there); Extension 6b (the finite-mixture EM type
loop is the highest-ROI R-level target).

---

## Extension 12 — Cross-Domain Economics / Finance Showcase ✅ DONE (v0.19.0)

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

**Extensions 7–10 are entirely `Suggests`-only.**  A user who never calls
`approx_vf`, `ddcm_bayes()`, `ddcm_sbi()`, or `ddcm_game()` will never need
`mgcv`, `torch`, `DiceKriging`, `cmdstanr`, `posterior`, `future`, or
`future.apply` installed.  The base package must remain installable on any
CRAN-compliant system without any of these packages present.

#### Required guard pattern

Every entry-point function that touches an optional dependency **must** open
with a `requireNamespace()` check using `stop_ddcm()`:

```r
# Example: Extension 7 GAM approximation
approx_vf_gam <- function(...) {
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop_ddcm(
      'Package "mgcv" is required for GAM value-function approximation. ',
      'Install it with: install.packages("mgcv")'
    )
  # ... rest of function
}

# Example: Extension 8 Bayesian
ddcm_bayes <- function(...) {
  if (!requireNamespace("cmdstanr", quietly = TRUE))
    stop_ddcm(
      'Package "cmdstanr" is required for Bayesian estimation. ',
      'Install it with: install.packages("cmdstanr")'
    )
  if (!requireNamespace("posterior", quietly = TRUE))
    stop_ddcr(
      'Package "posterior" is required for Bayesian estimation. ',
      'Install it with: install.packages("posterior")'
    )
  # ... rest of function
}

# Example: Extension 10 parallel games
ddcm_game <- function(..., parallel = FALSE) {
  if (parallel && !requireNamespace("future", quietly = TRUE))
    stop_ddcm(
      'Package "future" is required for parallel game solving. ',
      'Install it with: install.packages("future")'
    )
  # ... rest of function
}
```

The guard must be at the **top of the function body**, before any other work,
so the error fires immediately with a clear install instruction.  Tests for
optional-dependency paths must be wrapped in `testthat::skip_if_not_installed()`:

```r
test_that("GAM approx VF runs", {
  skip_if_not_installed("mgcv")
  # ... test body
})
```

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

- **K-stage / iterated estimators for dynamic games** — expose finite-step
  policy-iteration estimators for games, not just full fixed-point NPL/PML.
  Useful for trading off speed and statistical efficiency, and for unifying
  pseudo-likelihood and minimum-distance style updates under one interface.
  Ref: Aguirregabiria & Mira (2002); Bugni & Bunting (2021).

- **Multiple-equilibria handling** — provide tooling for equilibrium
  enumeration, equilibrium-selection rules, and likelihoods that integrate over
  candidate equilibria when selection is unobserved.  Important for empirical
  IO applications where MPE is not unique.

- **MPEC / constrained optimization estimation** — estimate dynamic games by
  treating equilibrium conditions as constraints in a single nonlinear program
  rather than relying exclusively on nested fixed-point or NPL routines.
  Valuable when fixed-point updates are unstable or slow.  Ref: Su & Judd
  (2012).

- **Homotopy / continuation equilibrium solvers** — add a continuation-based
  backend for tracing equilibria as parameters change.  Particularly useful for
  finding multiple equilibria and for robust initialization of game estimators.

- **Oblivious equilibrium** — for many-player industry dynamics, let each firm
  condition on its own state and long-run aggregate state rather than the full
  vector of competitors' states.  More structured than generic mean-field and a
  natural fit for large IO games.  Ref: Weintraub, Benkard & Van Roy (2008).

- **Nonstationary oblivious equilibrium / aggregate shocks** — extend oblivious
  equilibrium to transitional dynamics and common aggregate shocks so that the
  approximation remains useful outside stationary environments.

- **Persistent unobservables in dynamic games** — allow serially correlated
  payoff shocks, latent market states, or persistent common shocks in
  multi-agent models.  Important for realistic counterfactuals in pricing,
  regulation, and investment games.

- **Private learning / latent-state games** — agents learn over time about
  hidden common states, rival quality, or demand conditions.  Closely linked to
  Extension 5b and hidden-state filtering, but in a strategic rather than
  single-agent setting.

- **Continuous-time / asynchronous-move games** — support games where agents
  move at staggered times or via hazard processes rather than in synchronous
  discrete periods.  Relevant for entry, exit, investment, and timing games.

- **Innovation / learning-by-doing games** — dynamic oligopoly where states
  evolve through R&D, experience accumulation, and organizational forgetting.
  Useful for industry-dynamics applications beyond plain capacity or participation
  states.

- **Experience-based / bounded-rationality equilibrium** — allow agents to act
  using adaptive or misspecified beliefs instead of exact MPE beliefs.  This is
  a useful bridge between structural dynamic games and learning-based behaviour.

- **Set identification / partial identification in games** — when equilibrium
  selection or information structure is weakly specified, return identified sets
  or bounds instead of forcing point identification.  Natural extension of the
  package's broader interest in robust structural inference.

- **Game-specific counterfactual modules** — build helper workflows for common
  multi-agent counterfactuals such as merger simulation, entry regulation,
  innovation subsidies, and platform policy.  This makes Extension 10 more
  useful for applied empirical IO work.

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
---

## CRAN Release Preparation

Before submitting `ddcm` to CRAN, the following housekeeping tasks must be
completed:

- **Prune the repository** — remove stale dev scripts, unused data artefacts,
  and any files that are not part of the installed package (e.g. large CSVs in
  `dev/`, scratch benchmarks, and superseded design notes).  Ensure `.Rbuildignore`
  excludes everything that should not be bundled in the tarball.

- **Clean up and optimise vignettes** — audit all vignettes for correctness,
  remove redundant or overlapping examples, reduce long-running code chunks by
  caching (`cache = TRUE`) or replacing with pre-computed results, and ensure
  every vignette knits cleanly from a cold start.  Add a concise "Getting
  Started" vignette if one is not already present.

- **Remove unnecessary algorithms** — audit the Bellman inner-loop registry
  and any outer-loop estimators that exist only as proof-of-concept stubs or
  are dominated by other methods in both speed and accuracy.  Unexported
  helpers for removed algorithms should be deleted; exported functions that are
  retired should go through a one-cycle deprecation first.

- **Re-enable the pkgdown workflow** (`.github/workflows/pkgdown.yaml`).  It
  was disabled because the `approx-vf` vignette requires `torch`/Lantern, which
  is not available on standard CI runners.  Resolve by one of:
  (a) setting up a self-hosted runner or a CI cache that installs Lantern;
  (b) pre-rendering the vignette and committing the output so pkgdown does not
  need to execute it; or (c) keeping it as a local-only article built via
  `pkgdown::build_article("approx-vf")` and deployed with a manual
  `gh-pages` push.  Also verify `_pkgdown.yml` `articles:` section — it
  currently omits `approx-vf`; decide whether to add it back once rendering
  is resolved.

- **Submit to CRAN** — run `R CMD check --as-cran` with zero ERRORs, WARNINGs,
  and ideally zero NOTEs; update `DESCRIPTION` (version bump, `Date`, author
  list, and `URL`/`BugReports` fields); prepare a `cran-comments.md` file
  documenting the check environment and any remaining NOTEs; submit via
  `devtools::submit_cran()` or the CRAN web-form.