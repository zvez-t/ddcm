# ddcm 0.21.0

### Consistency audit: exports, correctness fixes, and documentation parity

Minor release closing gaps between documentation, examples, and implementation
after a full-package audit.  Adds several previously internal entry points to
the public API, hardens numerical edge cases, and refreshes all vignettes and
help pages.

#### New exports

- **`make_vf_approximator()`** — build an unfitted value-function approximator
  (was internal; now documented and exported).
- **`npl_game()`** — standalone nested pseudo-likelihood estimator for dynamic
  games (previously `@noRd`).
- **`omp_set_threads()`** / **`omp_get_threads()`** — low-level OpenMP thread
  control for advanced users (wrappers around the compiled helpers).

#### Bug fixes and numerical hardening

- **`plot.ddcm_game()`** — corrected CCP heatmap orientation for `image()` when
  the number of states differs from the number of actions.
- **`indiv_loglik()`** — fixed per-individual log-likelihood when panel `group`
  IDs contain gaps (`rowsum()` compression no longer mis-aligns choice and
  transition components).
- **`predict.ddcm_mixture(..., type = "prob")`** — uses each individual's first
  observed state from `obs_info_cache` (with an explicit fallback warning when
  the cache is missing); respects `object$opts` in the Bellman inner loop.
- **`logLik.ddcm()`** — raises an informative error for SMM/GMM fits (no
  likelihood objective).
- **`bbl_estimate()`** — deviation payoffs now one-period deviate-then-follow-
  equilibrium paths (best over actions); scalar-$\theta$ fallback when the
  homogeneous regression is degenerate.
- **C++** — added `check_v_init_length()` and `check_obs_indices()` guards;
  `#include "ddcm_internal.h"` in `loglik.cpp`; `policy_weighted_transition()`
  helper for read-only cached transitions; broader interrupt checks in
  simulation-heavy paths.

#### Behaviour and API clarifications

- **`approx_vf`** on `ddcm()` now documents support for `"nfxp"`, `"ccp"`,
  `"smm"`, `"gmm"`, and `"msl"`; explicitly rejected for `"mpec"`.
- **`new_game(obs = "hetero")`** emits a one-time warning — partial
  observability is reserved but not yet implemented in equilibrium solvers.
- **`ddcm_bayes()`** documentation: `theta_init` is required; clarified that
  posterior uncertainty comes from **`vcov.ddcm_bayes()`**, not `vcov()` on an
  `as.ddcm()` conversion.
- **`em_diagnostics.ddcm_mixture()`** now returns its result invisibly (standard
  S3 accessor pattern).

#### Plotting

- New internal theme module **`R/plot_theme.R`** (palette mirrored in
  `inst/vignettes/_plot_theme.R`) with shared colours, margins, heatmap
  palettes, and panel grids.
- Updated **`plot.ddcm()`**, **`plot.ddcm_bayes()`**, **`plot.ddcm_sbi()`**,
  **`plot.ddcm_game()`**, **`plot.ddcm_mc_study()`**, and **`plot.ddcm_sim()`**
  to use the unified theme.

#### Documentation, vignettes, and packaging

- Enabled **`Roxygen: list(markdown = TRUE)`**; regenerated all help pages with
  resolved cross-links (internal helpers use backtick formatting).
- Full audit of **all 17 vignettes**: corrected `summary()$coef_tbl`,
  `em_control$max_iter`, `smm_solve()`/`gmm_solve()` `opts = bellman_opts()`,
  `ddcm()` `bellman_iter`, data-definition prose, and overstated validation
  claims; aligned README runnable examples (`util_bus`, HMM filter API,
  `select_n_types()`, `make_vf_approximator()` signature).
- **`DESCRIPTION`** long-form text now mentions optional **`rstan`** HMC
  posterior sampling alongside existing SBI / torch support.
- Rebuilt **pkgdown** article HTML and figures under `docs/`.

#### Tests

- New regression tests for **`plot.ddcm_game()`** with $S \neq K$ and
  **`indiv_loglik()`** with gapped group IDs.
- HMC integration test utility formula corrected (`~ 0 + state_id`).

---

# ddcm 0.20.0

### API Modularisation, Control Objects, and Runtime Improvements

This release reorganises the high-level API and internal solver stack,
adds composable control constructors, speeds up repeated Bellman/HMM work
with cached transition representations, and tightens docs/tests around
Bayesian, HMM, SMM, and joint-transition workflows.

#### New user-facing controls

- **`ddcm_control()`**, **`mpec_control()`**, **`smm_control()`**,
  **`hmm_control()`**, and **`approx_vf_control()`** add composable control
  objects for the top-level estimator.
- **`with_ddcm_parallel_plan()`** is now exported so worker/OpenMP settings
  can be scoped and restored more easily in user code and tests.

#### Performance and runtime improvements

- Bellman C++ accelerators now accept prebuilt transition caches, avoiding
  repeated sparse-matrix conversion in hot loops.
- HMM likelihood/filter/smoother code can reuse cached dense and log-dense
  transition matrices and now checks for user interrupts during longer runs.
- Added a compiled SMM forward-moment path and broader interrupt handling in
  simulation-heavy code.

#### Bayesian, transition, and weighting updates

- **`make_prior()`** now supports **`dist = "flat"`**, and the HMC path now
  accepts **`stan_control$bellman_iter`** to tune Stan-side Bellman
  iterations.
- **`new_transition_model(type = "mnl")`** gains optional
  **`candidate_fn`** support for sparse candidate-set transitions.
- **`hac_weight()`** and **`optimal_weight()`** now accept **`id_var`** so
  HAC lag pairs are formed within panel units.

#### Internal API, documentation, and testing

- Split large monolithic files such as **`ddcm()`**, methods, HMM, Bellman,
  Bayesian, SMM, and SBI code into smaller focused modules and shared result
  constructors.
- Converted many internal helpers to **`@noRd`**, reducing exposed internal
  man pages while keeping public documentation intact.
- Refreshed runnable examples, added shared plot/slow-test helpers, and
  expanded regression coverage for priors, cached transitions, panel
  weighting, parallel-plan restoration, and control constructors.

---

# ddcm 0.19.0

### Cross-Domain Economics Showcase (Extension 12)

Adds real-data application examples spanning five applied economics domains,
permeating the existing codebase with domain-specific tests, fixture factories,
vignette sections, and five new standalone vignettes.

#### New datasets (all US federal government public domain, 17 U.S.C. § 105)

- **`cps_transitions_raw`** — CPS Basic Monthly 2022 rotation-group panel
  (employment transitions, Jan–Apr 2022).  Source: US Census Bureau.
- **`cbp_entry_exit_raw`** — County Business Patterns, NAICS 722 food-service
  establishments, six Midwest states, 2015–2021.  Source: US Census Bureau.
- **`hmda_refi_raw`** — HMDA 2020 Illinois rate/term refinance originations.
  Source: CFPB.
- **`fdic_banks_raw`** — FDIC Call Report quarterly panel, community banks
  \$100M–\$500M assets, 2016 Q1–2022 Q4.  Source: FDIC BankFind Suite API.
- **`recs_energy_raw`** — EIA RECS 2020 residential heating equipment microdata
  (3,000 households).  Source: US Energy Information Administration.

#### New vignettes

- **`domain-labor`** — McCall job search, NFXP + CCP + HMM extension,
  calibrated to `cps_transitions_raw`.
- **`domain-io`** — Dynamic entry/exit (Bresnahan–Reiss style), two-type
  mixture EM + SBI mention, calibrated to `cbp_entry_exit_raw`.
- **`domain-finance`** — Mortgage refinancing (Campbell–Cocco style), joint
  transition estimation, calibrated to `hmda_refi_raw`.
- **`domain-banking`** — Bank liquidity management (3-action model), two-type
  EM, calibrated to `fdic_banks_raw`.
- **`domain-energy`** — Heating equipment upgrade, 36-state approximate
  Bellman, two-type EM, calibrated to `recs_energy_raw`.

#### Additions to existing vignettes

- `synthetic-data-lab` — §7 "Cross-Domain DGP Gallery" (labor, IO, energy).
- `finite-mixture` — §4 IO entry/exit application (two-type EM).
- `hidden-state` — §5 Labor latent productivity HMM.
- `joint-estimation` — §5 Labor wage AR(1) joint transition example.

#### New test fixtures (`tests/testthat/helper-fixtures.R`)

`make_job_search_fixture()`, `make_entry_exit_fixture()`,
`make_refi_fixture()`, `make_bank_liquidity_fixture()`,
`make_energy_fixture()`.

#### Domain tests added to existing test files

Domain-labelled tests (`[Labor]`, `[IO]`, `[Finance/Energy]`) appended to
`test-mixture.R`, `test-hmm.R`, `test-sbi.R`, `test-em-convergence.R`,
`test-joint.R`, and `test-approx-vf.R`.

---

# ddcm 0.18.0

### Multi-core Parallelism Layer (Extension 11)

Adds native multi-core support at both the C++ (OpenMP) and R
(`future.apply`) levels.  The API is a single function,
`ddcm_parallel_plan(workers)`, that configures both layers simultaneously.
On CRAN builds and platforms without OpenMP everything falls back
transparently to single-threaded execution.

#### New functions
- **`ddcm_parallel_plan(workers, r_plan)`** — configure C++ OpenMP threads
  and R `future_lapply` workers in one call.  `workers = 1L` (default)
  restores single-threaded, CRAN-compatible execution.
- **`omp_set_threads(n)`** / **`omp_get_threads()`** — low-level OpenMP
  thread control for advanced users (exposed via `Rcpp`).

#### C++ parallel regions (OpenMP)
The following inner loops are now parallelised with
`#pragma omp parallel for schedule(static)` guarded by `#ifdef _OPENMP`:

- `emax_ev1_inplace()`, `softmax_rows_inplace()`, `policy_utility()`,
  `policy_eval_step()` in `ddcm_internal.cpp` (state-row loops).
- `emax_normal_cpp()`, `emax_mc_cpp()`, `ccp_normal_cpp()` in `emax.cpp`
  (state loops; random draws are pre-generated on the main thread to
  ensure thread safety).
- `hmm_panel_loglik_cpp()` in `hmm_filter.cpp` (agent loop with
  `reduction(+:total_ll)`; `alpha_dummy` moved inside loop for thread
  safety).

#### R parallel regions (`future.apply`)
The following R loops dispatch to `future_lapply()` when
`getOption("ddcm.workers") > 1`:

- **`ddcm_mixture()`** — per-type log-likelihood columns
  (`.compute_loglik_mat()`) and per-type M-step (no shared-params branch).
- **`select_n_types()`** — per-candidate-type fitting; perturbation noise
  pre-generated on the main thread for reproducibility.
- **`monte_carlo_study()`** — Monte Carlo replications.
- **`sbi_simulate()`** — simulation budget.
- **`npl_game()`** — concurrent agent best-response evaluation.

#### Reproducibility
- `future.seed = TRUE` passed to every `future_lapply()` call.
- All C++ random draws consumed inside OMP regions are pre-generated on the
  calling thread before the parallel section.

#### Dependencies
- `future` and `future.apply` moved from `Suggests` to `Imports`.

---

# ddcm 0.17.0

### Multi-Agent / Dynamic Games (Extension 10)

Introduces a multi-agent framework for finite-action dynamic games with
Markov Perfect Equilibrium estimation.  The new game workflow lives alongside
the single-agent `ddcm()` interface and is centered on a separate top-level
entry point, `ddcm_game()`.

#### New functions
- **`new_game()`** — construct a validated dynamic-game specification with
  agent names, action sets, payoff closures, discount factor, and
  observability mode.
- **`check_game()`** — validate a `"ddcm_game_spec"` object before fitting.
- **`ddcm_game()`** — top-level estimator for dynamic games.
- **`compute_mpe()`** — fixed-point iteration for equilibrium CCPs under a
  given parameter vector.
- **`npl_game()`** — Aguirregabiria–Mira style nested pseudo-likelihood
  estimator for dynamic games.
- **`bbl_estimate()`** — Bajari–Benkard–Levin forward-simulation estimator.
- **`check_equilibrium()`** — verify best-response conditions at a fitted
  solution.
- **`equilibrium_ccps()`** — extract per-agent CCP matrices from a fitted
  `"ddcm_game"` object.
- **`build_joint_state_space()`** — construct the Cartesian-product state
  space for multi-agent problems.

#### New classes and S3 methods
- **`"ddcm_game_spec"`** — game-specification object returned by `new_game()`.
- **`"ddcm_game"`** — fitted dynamic-game object returned by `ddcm_game()`.
- New S3 methods for `"ddcm_game"`: `print`, `summary`, `coef`, `logLik`,
  and `plot`.

#### Algorithms
- **`algorithm = "npl_game"`** — two-step nested pseudo-likelihood for
  dynamic games.
- **`algorithm = "bbl"`** — BBL linear-regression / forward-simulation
  estimator.

#### Optional dependencies
- Added `future` and `future.apply` to `Suggests:` for optional parallel
  agent updates in `ddcm_game(..., parallel = TRUE)`.

#### Documentation
- New vignette: `vignette("dynamic-game")` — dynamic duopoly example using
  `new_game()`, `ddcm_game()`, `equilibrium_ccps()`, `check_equilibrium()`,
  and `compute_mpe()`.
- README, architecture notes, extension roadmap, and pkgdown article index
  updated to reflect Extension 10 as shipped.

#### Testing
- Added `tests/testthat/test-game.R` covering game specification,
  joint-state-space construction, NPL-game, BBL, equilibrium checks,
  S3 methods, and optional parallel guards.

# ddcm 0.16.0

### Simulation-Based Inference (Extension 9)

Introduces amortised neural posterior estimation for DDC models via
Simulation-Based Inference (SBI / SNPE).  The network is trained offline on
synthetic (θ, T(x)) pairs from the prior and the structural forward model;
near-instant posterior draws for any observed dataset are available at
inference time.

#### New functions
- **`sbi_simulate()`** — draw (θ, summary-statistic) training pairs from
  the prior and the DDC forward model.
- **`ddcm_sbi()`** — full train pipeline (simulate → standardise → train
  neural flow → return `"ddcm_sbi"` object).  Requires `torch` (`Suggests`).
- **`sbi_predict()`** — draw posterior samples from a trained `"ddcm_sbi"`
  object in O(milliseconds).
- **`compute_summary_stats()`** — default summary-statistics extractor
  (action frequencies, state occupancies, action-given-state means/variances,
  aggregate state mean/variance).

#### Neural architectures (controlled via `flow_spec`)
- `type = "gaussian"` (default) — amortised diagonal-Gaussian MLP encoder.
- `type = "coupling"` — RealNVP-style affine coupling flow; more expressive
  for multimodal or skewed posteriors.

#### S3 methods for `"ddcm_sbi"` objects
`print`, `summary`, `coef` (posterior mean), `vcov` (posterior
covariance), `plot` (density / pair-plot of draws).

#### Documentation
- New vignette: `vignette("sbi")` — walks through the full SBI workflow on
  the Rust bus-replacement example.

#### Notes
- `torch` is required for all SBI functions and is listed under `Suggests`.
  Pure-R helpers (`compute_summary_stats`, `sbi_simulate`) only trigger the
  torch requirement inside `ddcm_sbi()` and `sbi_predict()`.
- All tests are guarded with `skip_if_not_installed("torch")`.

# ddcm 0.15.5

### HMC Bayesian Estimation via rstan

Re-adds Hamiltonian Monte Carlo support to `ddcm_bayes()` using `rstan`
(available on CRAN — no external CmdStan installation required):

- **HMC sampler** (`method = "hmc"`) — Stan-based NUTS sampler. The Bellman
  fixed point is embedded inside each leapfrog step via 500 Bellman iterations
  in Stan's `transformed parameters` block, guaranteeing convergence for any
  $\beta < 1$. Requires a formula or list-of-formulas `util_fn` and `rstan`.
- **`stan_control`** argument — named list forwarded to `rstan::sampling()`
  (e.g. `list(adapt_delta = 0.9, max_treedepth = 12)`).
- **`fit_stan`** field — raw `rstan` `stanfit` object returned in the
  `"ddcm_bayes"` result when `method = "hmc"`.
- Added `rstan` to `Suggests:` in `DESCRIPTION`.
- Added `inst/stan/ddcm_infinite.stan` — Stan model for infinite-horizon DDC.

# ddcm 0.15.0

### Full Bayesian Estimation

Implements full posterior inference over structural parameters via the IJC sampler:

- **IJC sampler** (`method = "ijc"`) — Imai–Jain–Ching (2009) Metropolis-within-Gibbs
  chain that interleaves Bellman solves with parameter draws.  Works with any
  callable `util_fn`.

#### New functions

- **`ddcm_bayes()`** — main entry point.  Returns a `"ddcm_bayes"` object
  containing posterior draws, MLE warm-start reference, and chain diagnostics.
- **`make_prior()`** — constructs a `"ddcm_prior"` hyperparameter spec
  (Normal, Student-t, Cauchy, or Uniform).
- **`as.ddcm.ddcm_bayes()`** — converts posterior-mean `theta` to a standard
  `"ddcm"` object for downstream methods (`coef`, `vcov`, `predict`, etc.).
- **`print.ddcm_bayes()`**, **`summary.ddcm_bayes()`**, **`plot.ddcm_bayes()`** —
  S3 methods; `plot()` produces trace + density panels via `bayesplot` when
  available, falling back to base graphics.

#### New files

- `vignettes/bayesian.Rmd` — *"Bayesian DDC Estimation"* vignette.

#### Optional dependencies

`bayesplot` is listed under `Suggests:`.  The base package installs and runs
without it; enhanced trace/density plots require `bayesplot`.

### Build fixes

- `data.table` 1.18.x breaking change: `by = c(NULL_var)` now errors; fixed in
  `estimate_transitions()` by pre-evaluating the grouping variable.

# ddcm 0.14.2

### CI / build fixes

- `_pkgdown.yml` introduced with an explicit `articles:` section that omits
  `approx-vf`.  pkgdown only builds articles listed there, so the vignette is
  not rendered on CI.  Render locally with `pkgdown::build_article("approx-vf")`.

# ddcm 0.14.1

### CI / build fixes

- `vignettes/approx-vf.Rmd` is excluded from the package build tarball via
  `.Rbuildignore`, so R CMD CHECK never attempts to render it.
- `tests/testthat/test-approx-vf.R` gains a top-level `skip_on_ci()` so the
  approximate VF test suite is skipped on CI runners that lack optional
  dependencies (`torch`, `DiceKriging`).

# ddcm 0.14.0

### Approximate Value Function Methods

Implements approximate dynamic programming for state spaces where exact Bellman
iteration is infeasible ($|S| \gg 10{,}000$).  Instead of iterating over all
states, the Bellman operator is evaluated at $M$ sample points and a function
approximator is fitted to those $(s_j, \mathcal{T}(V)(s_j))$ pairs.

#### New functions

- **`approx_bellman_iterate()`** — core approximate VFI loop.  Accepts `util`,
  `P`, `beta`, an `approx_vf` spec list, and a `state_features` data frame; 
  returns `V`, `EV`, `ccp`, and the fitted `approximator` object.
- **`make_vf_approximator()`** — builds an unfitted `"ddcm_vf_approx"` container
  for a given method and state-feature table.
- **`predict_vf()`** — evaluates a fitted approximator at all states.
- **`check_approx_vf()`** — validates and fills defaults for the `approx_vf` list.

#### New `approx_vf` argument in `ddcm()`

Pass `approx_vf = list(method = ..., n_grid = ..., tol = ...)` to any `ddcm()`
call using `algorithm = "nfxp"` or `"ccp"` to activate approximate VFI.

Supported methods:

| Method | Package | Description |
|--------|---------|-------------|
| `"linear"` | `base` | Multilinear interpolation (1-D) / nearest-neighbour; always available |
| `"gam"` | `mgcv` | Generalised additive model with automatic smooth terms |
| `"gp"` | `DiceKriging` | Gaussian process / kriging |
| `"nn"` | `torch` | Feedforward neural network (Adam, configurable hidden layers) |

`mgcv`, `DiceKriging`, and `torch` are listed under `Suggests:` and each path
is guarded with `requireNamespace()` so the base package installs without them.

#### New vignette

`vignettes/approx-vf.Rmd` — *"Approximate Dynamic Programming for Large State
Spaces"* — demonstrates linear, GAM, and neural-network approximations on a
500-state synthetic model, with timing comparisons against exact VFI and a
value-function accuracy plot.

Test suite: PASS 1370 | 0 errors | 0 warnings | 0 notes.

---

# ddcm 0.13.0

### Internal refactoring — R0a through R0j (all phases complete)

This is a pure **housekeeping and hardening** release with no user-facing API
changes.  All ten planned refactoring phases are now complete.
Test suite: PASS 1316 | 0 errors | 0 warnings | 0 notes.

#### R0a — `bellman_opts()` config object
Introduced `bellman_opts()`, a validated S3 config object that bundles all
12 Bellman tuning parameters.  Eliminates ~249 parameter-threading references
across `ddcm.R`, `dispatch.R`, `solver_nfxp.R`, and mixture solvers.

#### R0b — Shared model-likelihood core (`R/model_loglik.R`)
Extracted `.solve_model()` and `.obs_loglik()` shared helpers used by all six
NLL closure sites, replacing six independent "util → Bellman → CCP → log-lik"
copy-paste chains.

#### R0c — File decomposition
Split three giant files into 11 focused modules (≤ 400 lines each):
`mixture.R` (1,817 lines) → `mixture.R`, `mixture_em.R`, `mixture_helpers.R`,
`mixture_dgp.R`, `mixture_select.R`; `methods.R` (1,264 lines) → `methods.R`,
`methods_dgp.R`, `methods_mc.R`; `dgp.R` (1,003 lines) → `dgp.R`,
`dgp_simulate.R`, `dgp_tools.R`.

#### R0d — EM convergence hardening
`em_mixture_loop()` now uses multi-criterion convergence (LL change +
parameter-change Aitken diagnostic), emits weight-collapse warnings, and
supports verbose iteration logging via `verbose =`.

#### R0e — Shared test fixtures (`tests/testthat/helper-fixtures.R`)
Consolidated 400+ lines of copy-pasted fixture code (`make_P2()`,
`make_util2()`, `make_P20()`, `rust_model`, `make_disc()`, etc.) from 7+
test files into a single shared helper.

#### R0f — C++ shared header and file split
Created `src/ddcm_internal.h` (shared `EULER_MASCHERONI`, `logsumexp_row()`,
`dgCMatrix_to_sp_mat()`, compiler pragmas) and split `bellman.cpp` into
`bellman_core.cpp` + `bellman_accel.cpp`, eliminating all six hard-coded
constant duplications and 25-line prologue/epilogue copy-pastes.

#### R0g — vcov dedup and ddcm_transition cleanup
Extracted `.compute_vcov()`, `.na_vcov()`, and `.format_coef_table()` shared
helpers, replacing four independent Hessian → inverse → dimension-name
implementations.  Retired the stale `ddcm_transition` dual class name.

#### R0h — Micro-pattern deduplication
Added `.as_dense_P()`, `.softmax_rows()`, `.safe_log()`, and
`.extract_nlminb_scale()` to `R/utils.R`, replacing 10+ scattered one-liners
across 15 source files.

#### R0i — Performance inconsistency fixes
`nfxp_solve_joint()` now uses `.bellman_operator_prebuilt()` with a per-call
prebuilt transition cache (previously unoptimised vs `nfxp_solve()`).
`nfxp_solve_hmm()` and `nfxp_solve_joint()` warm-start `V` from the previous
NLL iteration instead of cold-starting from zero every call.

#### R0j — CRAN polish
Added `URL:` and `BugReports:` to `DESCRIPTION`; standardised vignette YAML
frontmatter across three articles; scaffolded `.github/workflows/` CI
(5-platform R-CMD-check + every-push test run); removed stale
`doc/finite-mixture.html` pre-built artifact; removed broken logo tag from
`README.md`.

---

# ddcm 0.12.0

### New feature -- Finite-Mixture Estimation (Extension 6b)

Introduces `ddcm_mixture()`, a full-information estimator for DDC models with
**K unobserved agent types**.  Each type has its own utility parameters
$\theta_k$ and a mixing weight $\pi_k$, estimated jointly over a panel of
individual histories.  Two optimisation strategies are supported:

* **MLE-NFXP** (`method = "mle"`) -- flat parameter vector optimised with
  `nlminb`; numerically equivalent to NFXP on the observed-data mixture LL.
* **EM-NFXP** (`method = "em"`) -- alternates a closed-form E-step (posterior
  type weights) with per-type NFXP M-steps; guarantees a non-decreasing
  log-likelihood path.

#### New exported functions

* `ddcm_mixture()` -- estimate a K-type finite-mixture DDC model.
* `new_mixture_dgp()` -- declare a mixture of K solved DGPs for simulation.
* `select_n_types()` -- BIC-based grid search over $K = 1, \ldots, K_{max}$.
* `indiv_loglik()` -- vectorised per-individual log-likelihood given CCPs.
* `em_mixture_loop()` -- low-level EM-NFXP loop for advanced use.

#### New S3 methods

* `print.ddcm_mixture()`, `summary.ddcm_mixture()`,
  `print.summary.ddcm_mixture()`
* `coef.ddcm_mixture()` -- with `which` and `type` arguments.
* `logLik.ddcm_mixture()`, `nobs.ddcm_mixture()`, `vcov.ddcm_mixture()`
* `predict.ddcm_mixture()` -- posterior responsibilities or
  probability-weighted CCPs.
* `as_dgp.ddcm_mixture()` -- convert a fitted mixture back to a
  `"ddcm_mixture_dgp"` for simulation.
* `print.ddcm_type_selection()`

#### Updated functions

* `simulate_dgp()` -- dispatches to `.simulate_mixture_dgp()` when the DGP
  inherits from `"ddcm_mixture_dgp"`.  A `type` column is added to the output
  recording each agent's latent type.
* `solve_dgp()` -- solves each component DGP in a mixture.

---

# ddcm 0.11.0

### New feature -- Jointly Estimated Transition Parameters (Extension 6)

The transition matrix $P(s'\mid s,a)$ can now be **parameterised** and
**estimated jointly** with the utility parameters inside a single NFXP
log-likelihood that combines both the choice component and a transition
log-likelihood component:
$$L(\theta,\gamma) = \sum_{i,t}[\log P(a_{it}|s_{it};\theta,\gamma) + \log P(s_{i,t+1}|s_{it},a_{it};\gamma)]$$

#### New exported functions

* `new_transition_model()` — creates a `"ddcm_transition_model"` specification.
  Three supported types: `"ordered_logit"` (log-spaced cutpoints per action,
  optional per-action state-index slope), `"mnl"` (multinomial logit per
  (from-state, action) with user-supplied feature function), and `"custom"`
  (user function `function(gamma, S, K) -> ddcm_transitions`).
* `check_transition_model()` — validates a `"ddcm_transition_model"` object.
* `build_P_from_gamma()` — evaluates $P(s'\mid s,a;\gamma)$ and returns a
  `ddcm_transitions` object compatible with the existing Bellman operator.
* `gamma_dim()` — returns the expected number of $\gamma$ parameters.
* `gamma_names_default()` — auto-generates parameter names for `gamma`.
* `precompute_mnl_features()` — materialises the MNL feature tensor once
  before optimisation to avoid repeated `features_fn()` calls.
* `nfxp_solve_joint()` — internal NFXP solver over the joint parameter vector
  $(\theta, \gamma)$; called by `ddcm_solve_infinite()` when `transition_model`
  is non-null.

#### Updated functions

* `ddcm()` — four new arguments: `transition_model`, `gamma_init`,
  `lower_gamma`, `upper_gamma`.
* `coef.ddcm()` — new `which` argument: `"all"` (default, returns
  $c(\theta, \gamma)$), `"theta"`, or `"gamma"`.
* `logLik.ddcm()` — `df` attribute now counts both $\theta$ and $\gamma$
  parameters for joint fits.
* `vcov.ddcm()` — for joint models the Hessian spans the full $(p+q)\times(p+q)$
  parameter space and the NLL includes both the choice and transition components.
* `print.ddcm()` — shows a `"Transition parameters:"` block when $\gamma$
  is present.
* `summary.ddcm()` — coefficient table includes $\gamma$ rows; transition
  model type is displayed in the header.

#### New vignette

* `vignette("joint-estimation")` — end-to-end bus-replacement example:
  DGP simulation, two-step vs. joint NFXP comparison, SE efficiency gains,
  and `coef()`/`vcov()` display for joint fits.


# ddcm 0.10.0

### New feature — Latent-State HMM Filtering (Extension 5b)

When the structural state $s_t$ is only partially observed, the likelihood can
now be computed via the exact HMM forward algorithm rather than the standard
CCP log-likelihood.

#### New exported functions

* `new_hmm_obs()` — specifies an observation (emission) model.  Three types:
  `"identity"` (exact observation), `"matrix"` (user-supplied $S \times S_\text{obs}$
  row-stochastic emission matrix), and `"custom"` (user function
  `emission_fn(s, y)`).
* `ddcm_hmm()` — convenience wrapper around `ddcm()` that forces
  `algorithm = "nfxp"` and wires the observation model through the estimation
  pipeline.
* `hmm_filter()` — runs the scaled forward algorithm for a single agent
  sequence and returns filtered beliefs $b_t(s)$ and sequence log-likelihood.
* `hmm_smoother()` — runs the forward-backward smoother and returns smoothed
  posterior state probabilities $\gamma_t(s) = P(s_t \mid \text{all data})$.
* `hmm_viterbi()` — finds the MAP latent state sequence via the Viterbi
  algorithm.
* `hmm_loglik()` — total panel log-likelihood via the forward algorithm;
  dispatches to C++ or pure-R depending on engine.
* `nfxp_solve_hmm()` — internal NFXP solver that uses the HMM likelihood as
  the outer objective; called by `ddcm_solve_infinite()` when `obs_model` is
  non-null.
* `check_hmm_obs()` — validates `"ddcm_hmm_obs"` objects.

#### New C++ exports (src/hmm_filter.cpp)

* `hmm_panel_loglik_cpp()` — fast panel log-likelihood for the NFXP inner loop;
  processes all agents in one call using scaled forward variables.
* `hmm_forward_cpp()` — forward algorithm for one sequence; returns normalised
  $S \times T$ alpha matrix and log-likelihood.
* `hmm_backward_cpp()` — backward algorithm for one sequence.
* `hmm_smooth_cpp()` — combined forward-backward smoother.
* `hmm_viterbi_cpp()` — Viterbi MAP decoder in log-space.

#### `ddcm()` / solver changes

* New arguments `obs_model` and `hmm_init_dist` wired through
  `ddcm()` → `ddcm_solve_infinite()` → `nfxp_solve_hmm()`.
* When `obs_model` is non-null, `predict.ddcm()` returns
  **belief-weighted CCPs**: $\hat{P}(a \mid \text{history}_t) =
  \sum_s b_t(s)\,\text{CCP}(a \mid s; \hat\theta)$.
* `print.ddcm()` and `summary.ddcm()` display the emission type when an
  observation model is stored.
* Fitted `"ddcm"` objects gain three new fields: `obs_model`, `hmm_init_dist`,
  and `belief_states` (list of $S \times T_i$ filtered belief matrices, one
  per agent).

#### New vignette

`vignettes/hidden-state.Rmd` — *"DDC with latent states: HMM filtering"* —
a simulated bus-replacement example with noisy mileage observations, showing
filter output, smoothed state probabilities, Viterbi MAP path, and structural
parameter recovery.

# ddcm 0.9.0

### New feature — Non-separable / correlated errors + MSL (Extension 5)

`ddcm()` now supports non-separable utilities $u(s, a, \varepsilon; \theta)$,
correlated and serially dependent shock processes, finite-mixture latent
types, and Maximum Simulated Likelihood (`algorithm = "msl"`).

#### New exported functions

* `draw_shocks()` — generates iid, correlated, AR(1), and latent-type shock
  draws for non-separable estimation and simulation.
* `simulate_path_nonsep()` — forward-simulates panels under draw-specific
  utilities, with optional shock columns in the returned simulated data.
* `em_iterate()` — fits latent-type mixture weights by EM from a matrix of
  type-specific log-likelihood contributions.

#### `ddcm()` / solver changes

* New arguments `error_sep`, `n_sim_draws`, and `shock_process` are wired
  through the infinite-horizon estimation and simulation stack.
* New `error_dist = "nonsep"` path supports correlated and latent-type shock
  specifications through the common error-distribution interface.
* New `algorithm = "msl"` routes non-separable models through the NFXP-style
  Bellman loop with simulated likelihood evaluation.
* `simulate.ddcm()`, `new_dgp()`, `solve_dgp()`, and `simulate_dgp()` now
  support non-separable / correlated shock specifications.

### New feature — Structural Synthetic-Data Laboratory (Extension 4b)

A first-class DGP (Data-Generating Process) layer for Monte Carlo estimator
comparisons, power studies, and assumption stress-tests.

#### New exported functions

* `new_dgp()` — declares a structural DGP from utility function, transition
  matrices, true parameters, discount factor, and error distribution.
  Supports all three `util_fn` specification styles accepted by `ddcm()`.
* `solve_dgp()` — runs the Bellman contraction and computes the optimal
  policy (CCPs) and the ergodic stationary distribution of the CCP-induced
  Markov chain.
* `simulate_dgp()` — forward-simulates `n_agents` × `n_periods` agent paths.
  Returns a `"ddcm_dgp_sim"` `data.table` directly readable by `ddcm()`.
  Supports a burn-in period and an `obs_design` observation layer.
* `perturb_dgp()` — creates a new DGP with controlled assumption violations
  baked into `obs_design`: state measurement error, action misclassification,
  missing-at-random dropout, and unmodelled agent heterogeneity.
* `monte_carlo_study()` — repeated generate-and-estimate loop.  Accepts a
  named `estimators` list of `ddcm()` argument overrides (one per estimator),
  runs every estimator on each replication's synthetic dataset, and returns a
  `"ddcm_mc_study"` object with bias / RMSE / MAD summary tables.
* `as_dgp()` — generic with `as_dgp.ddcm()` that converts a fitted `ddcm`
  model into a solved `"ddcm_dgp"` object, seeding Monte Carlo studies from
  empirically estimated parameters.

#### New S3 methods

* `print.ddcm_dgp()`, `summary.ddcm_dgp()`
* `print.ddcm_dgp_sim()`
* `print.ddcm_mc_study()`, `summary.ddcm_mc_study()`, `plot.ddcm_mc_study()`

#### New vignette

`vignettes/synthetic-data-lab.Rmd` — *"Generating structural DGPs for Monte
Carlo evaluation"* — demonstrates declaring a bus-replacement DGP, solving it,
generating synthetic panels, estimating NFXP and CCP, and running assumption
stress-tests comparing clean vs. state-measurement-error data.

---

# ddcm 0.8.0

### New feature — Generalised error distributions (`error_dist`)

`ddcm()` now accepts an `error_dist` argument that controls the assumed
distribution of private-information shocks ε throughout the entire estimation
pipeline — Bellman iterations, Emax computation, and the likelihood.

| `error_dist` | Distribution | Emax |
|---|---|---|
| `"ev1"` (default) | Type I Extreme Value (logit) | Analytic log-sum-exp — fully backward-compatible |
| `"normal"` | i.i.d. Normal (probit DDC) | Monte Carlo with antithetic variates |
| `"gev"` | Generalised Extreme Value / single-nest nested logit | Analytic: `λ log Σ exp(v/λ) + γ` |
| `"custom"` | User-supplied | User-supplied `emax_fn` and `ccp_fn` closures |

#### New exported functions

* `make_error_dist()` — constructs a `"ddcm_error_dist"` object with type
  and parameters (`sigma`, `R`, `seed` for normal; `lambda` for GEV).
* `emax_fn()` — dispatches Emax computation on `error_dist`.
* `ccp_fn()` — dispatches CCP computation on `error_dist`.

#### New C++ functions (in `src/emax.cpp`)

* `emax_normal_cpp()` — Monte Carlo Emax for Normal errors with antithetic
  variates and R-level reproducible seeding.
* `emax_mc_cpp()` — general Monte Carlo Emax from user-supplied draw matrix.
* `ccp_normal_cpp()` — Monte Carlo CCPs for Normal errors.

#### `ddcm()` changes

* New formal argument `error_dist = "ev1"` — fully backward-compatible.
* `error_dist` stored in the fitted object; displayed by `print()` and `summary()`.
* Non-EV1 paths force `engine = "r"` in Bellman iterations (C++ encodes EV1 only).
* CCP estimator (`algorithm = "ccp"`) raises an informative error for non-EV1
  distributions (Hotz-Miller inversion is EV1-specific).

#### Tests

* 62 new `testthat` tests in `test-error-dist.R`; total suite: **901 PASS, 0 FAIL**.

#### Vignette

* New vignette `error-distributions` — "Beyond Logit: Probit and GEV Error
  Distributions".

---

# ddcm 0.7.0

### New feature — SMM (Simulated Method of Moments) estimator

`ddcm()` now accepts `algorithm = "smm"` for a **likelihood-free** estimator
based on the Simulated Method of Moments (McFadden 1989, Pakes & Pollard 1989).

At each candidate `θ`, the Bellman equation is solved and `n_sim_smm` agent
paths are forward-simulated to compute model moments `m(θ)` (joint state-action
frequencies). The objective is the weighted quadratic distance
`[m(θ) - m̂]' W [m(θ) - m̂]`, minimised by L-BFGS-B.

#### New exported functions

* `smm_solve()` — standalone SMM estimator; returns a `"ddcm_smm"` object.
* `gmm_solve()` — standalone GMM estimator using analytic ergodic-distribution
  moments (no simulation); returns a `"ddcm_gmm"` object.
* `compute_moments()` — compute the empirical joint (state, action) frequency
  vector `m̂` from a data.table and a transitions object.
* `hac_weight()` — Newey-West HAC weight matrix `W = Ω⁻¹` for efficient SMM/GMM.
* `optimal_weight()` — convenience alias for `hac_weight()`.

#### `ddcm()` changes

* New formal arguments: `moments_fn`, `n_sim_smm`, `weight_matrix`, `smm_seed`.
* New `algorithm` values: `"smm"`, `"gmm"` (never auto-selected; infinite-horizon only).
* `@param algorithm` documentation updated accordingly.

#### `vcov.ddcm()` extension

* For SMM/GMM fits, `vcov()` now returns the **delta-method sandwich variance**
  `V = (1/n)(J'WJ)⁻¹ J'WΩW J(J'WJ)⁻¹` where `J` is the numerical Jacobian of
  the model moments and `Ω = diag(m̂) - m̂m̂'`.

#### S3 methods

* `print.ddcm_smm`, `coef.ddcm_smm`, `logLik.ddcm_smm` (informative error).
* `print.ddcm_gmm`, `coef.ddcm_gmm`, `logLik.ddcm_gmm` (informative error).

#### Tests

* `tests/testthat/test-smm.R` — 93 new tests covering:
  `compute_moments()`, `hac_weight()`, `.smm_forward_moments()`,
  `.gmm_ergodic_moments()`, `smm_solve()` API + S3 methods,
  `gmm_solve()` API + S3 methods, `ddcm()` integration, `vcov()` delta method,
  `optimal_weight()`, and input-validation error paths.

#### Documentation

* `vignettes/bus-replacement.Rmd` — new *"SMM and GMM: likelihood-free
  estimators"* section with `compute_moments()`, one-step SMM, two-step
  efficient SMM, GMM, `ddcm()` integration, and `vcov()` usage examples.
* `README.md` — new `### SMM` and `### GMM` sections; updated features table.
* `DESCRIPTION` and CI / roadmap notes refreshed to reflect the shipped
  `0.7.0` package surface and current repository layout.

---

# ddcm 0.6.0

### New feature — MPEC estimator

`ddcm()` now accepts `algorithm = "mpec"` to estimate the model using the
Mathematical Programming with Equilibrium Constraints (MPEC) formulation of
Su & Judd (2012).  MPEC treats the Bellman fixed-point condition as an
explicit equality constraint and solves the constrained MLE jointly over
parameters `θ` and the value function `V` using SLSQP (via **nloptr**).

* **New exported solver** — `mpec_solve()` handles the full optimisation:
  analytical gradient of the log-likelihood w.r.t. `V`; finite-difference
  gradient w.r.t. `θ`; analytical constraint Jacobian `∂c/∂V = I − β A_π`;
  finite-difference Jacobian `∂c/∂θ`.
* **C++ acceleration** — the Bellman residual and the V-gradient are computed
  by `mpec_bellman_residual_cpp()` and `mpec_loglik_grad_V_cpp()` when the
  package is compiled with Rcpp; falls back to pure R transparently.
* **`engine` argument** — `mpec_solve()` and `ddcm(..., algorithm = "mpec")`
  both accept `engine = c("auto", "cpp", "r")`.
* **Warm start** — an optional `V_init` argument seeds the SLSQP solver;
  when `NULL` a Bellman fixed-point at `theta_init` is used.
* MPEC is restricted to infinite-horizon models; a clear error is raised for
  finite-horizon calls.

### New feature — developer vignette

New vignette `vignette("adding-a-solver", package = "ddcm")` walks through all
seven files that must be touched to integrate a new solver (pure R and C++ via
Rcpp), using a concrete `lbfgs_solve()` worked example.

### New exports

* `mpec_solve(dt, P, util_fn, theta_init, beta, ...)` — standalone MPEC
  estimator, callable independently of `ddcm()`.

### Tests and documentation

* 41 new tests in `test-mpec.R` covering smoke, required slots, constraint
  satisfaction, S3 methods, `ddcm()` routing, error handling, and C++ vs R
  numerical equivalence.
* MPEC section added to the bus-replacement vignette with side-by-side
  comparison of NFXP, CCP, and MPEC estimates and constraint-norm diagnostics.
* Benchmark section 9 updated: `MPEC-R` and `MPEC-C++` added to `ALL_ALGOS`;
  Bellman-inner-loop sections now use `bellman_algos` partition; MPEC timing
  rows show R vs C++ engine side-by-side.

### Dependencies

* **nloptr** (≥ 2.0) added to `Suggests`; guarded with
  `requireNamespace("nloptr", quietly = TRUE)` inside `mpec_solve()`.

---

# ddcm 0.5.0

### New feature — flexible utility specification

`ddcm()` now accepts three interchangeable forms for the `util_fn` argument,
all normalised internally by the new `make_util_fn()` function.

* **Function closure** (existing style) — `function(theta, S, K)` returning an
  `S × K` matrix; passed through unchanged.
* **Per-action formula list** — `list(keep = ~ mileage_bin, replace = ~ 1)`;
  each formula is evaluated on the state-feature table for the corresponding
  action column.
* **Single design-matrix formula** — `~ mileage_bin + replace`; applied to the
  full `S × K` expanded state-action table with binary action-indicator columns
  appended automatically.

All three styles produce numerically identical log-likelihoods and CCPs at
their respective optima (different parameterisations of the same structural
model).

### New exports

* `make_util_fn(spec, ss, theta_names, action_levels)` — converts any
  supported utility specification into a standard `function(theta, S, K)`
  closure; the returned function carries a `"util_spec_type"` attribute.

### Tests and documentation

* 43 new tests in `test-utility.R` covering classification, numerical
  equivalence across all three styles, error cases, gradient correctness, and
  end-to-end `ddcm()` integration.
* New section *Utility Specification Styles* added to the bus-replacement
  vignette, showing all three styles and verifying they produce the same
  estimates.

---

# ddcm 0.4.1

### Bug fixes

* Fixed finite-horizon `predict.ddcm()` so `newdata` is mapped to Bellman
  periods using the training time origin rather than the minimum time in the
  prediction frame. Predictions are now invariant to subsetting later periods
  out of `newdata`.
* Rejected unsupported `algorithm = "mpec"` during validation instead of
  accepting it first and failing later in the dispatch layer.

### Tests and documentation

* Added a regression test covering finite-horizon prediction on subsetted
  `newdata`.
* Fixed user-facing examples and documentation references around `bus_raw`,
  `predict.ddcm()`, and `new_ddcm()`.

---

# ddcm 0.4.0

### Ten new Bellman inner-loop solvers

The `inner_algo` argument now accepts 12 values (up from two).  Every
algorithm is available with both `engine = "cpp"` and `engine = "r"`;
C++ paths use Armadillo sparse mat-vec throughout.

| `inner_algo` | Method | Reference |
|---|---|---|
| `"aitken"` | Aitken Δ² component-wise extrapolation | Aitken (1926) |
| `"steffensen"` | Steffensen residual extrapolation | Steffensen (1933) |
| `"squarem"` | Squared-iterative scheme | Varadhan & Roland (2008) |
| `"anderson"` | Anderson mixing / quasi-Newton window | Anderson (1965) |
| `"epsilon"` | Wynn epsilon / Shanks transformation | Wynn (1956) |
| `"newton_mpi"` | Modified Policy Iteration | Puterman & Shin (1978) |
| `"sor"` | Successive over-relaxation Gauss-Seidel | Young (1954) |
| `"randomized"` | Randomised asynchronous partial sweeps | Bertsekas & Tsitsiklis (1989) |
| `"multigrid"` | Two-level coarse-to-fine warm start | Brandt (1977) |
| `"concave_monotone"` | Monotone argmax bounding | Santos (1991) |

* `inner_algo = "auto"` (new default) selects by state-space size:
  $S \le 50$ → `"howard"`, $50 < S \le 500$ → `"squarem"`,
  $S > 500$ → `"anderson"`.
* Algorithm-specific parameters are threaded through all solver entry
  points: `m` (Anderson window size), `k_eval` (newton_mpi / howard
  evaluation steps), `omega` (SOR relaxation), `frac` + `seed`
  (randomized), `n_coarse` + `coarse_tol` (multigrid).

### Robustness fixes

* **Monotone test-step safeguard** added to the Aitken and Steffensen
  algorithms (both R and C++).  After forming the extrapolated iterate
  $\hat{V}$, a test Bellman step is computed; $\hat{V}$ is accepted only
  when $\|T\hat{V} - \hat{V}\| \le \|V^2 - V^1\|$, otherwise the plain
  second iterate is used.  Prevents divergence during NFXP outer-loop
  calls at off-optimum parameters where the Aitken denominator is
  near zero.
* **`do.call()` dispatch** in `bellman_operator()` uses explicit formals
  for all seven algo-specific parameters to prevent R partial-argument
  matching from silently routing `m` to `max_iter`.

### New tests

* `tests/testthat/test-bellman-accel.R` — pure-R convergence tests for
  all 10 new algorithms (2-state and 20-state problems, `V_init`
  agnosticism, `max_iter` warning).
* `tests/testthat/test-rcpp-accel.R` — C++ equivalence tests: each new
  algorithm in `engine = "cpp"` must match `engine = "r"` to
  sup-norm `< 1e-8`.
* `tests/testthat/test-speed-bench.R` — speed regression guard.
* Total: **660 tests** (up from 361), `FAIL 0 | WARN 0 | SKIP 0`.

### New vignette

* `vignettes/bellman-solvers.Rmd` — standalone mathematical reference:
  Bellman fixed-point theory, per-algorithm derivations with convergence
  proofs, original paper citations, a decision tree for algorithm
  selection, and a full parameter reference table.

### Documentation

* `bellman_operator()`, `nfxp_solve()`, `ddcm_solve_infinite()`, and
  `ddcm()` Rd pages updated with all 12 `inner_algo` values and the
  seven new algo-specific `@param` entries.
* `README.md` — expanded *Computation Engine* section with full
  `inner_algo` table, algo-specific parameter examples, and pointer to
  the new vignette.
* Internal architecture notes updated with the complete C++ export list, R
  function registry, new test files, layer diagram, algorithm registry
  table, and four key design invariants.

---

# ddcm 0.3.1

### Improved solver transparency

* `summary.ddcm()` and `print.ddcm()` now display solver parameters regardless
  of whether their values match the defaults:
  - **Engine** — the resolved backend actually used (`"cpp"` or `"r"`) alongside
    the user-specified value (e.g. `"auto"`).
  - **Inner algo** — the Bellman iteration strategy (`"vfi"` or `"howard"`).
  - **Bellman settings** — convergence tolerance (`bellman_tol`) and maximum
    iteration count (`bellman_iter`).
* `engine`, `engine_used`, `inner_algo`, `bellman_tol`, and `bellman_iter` are
  now stored as named fields on the `ddcm` object so they can be inspected
  programmatically (e.g. `m$engine_used`).
* Old serialised `ddcm` objects (pre-0.3.1) are handled gracefully: `summary()`
  falls back to safe defaults when the new fields are absent.

### Performance

* Sparse transition matrix (`SpMatCache`) is now cached via an Rcpp `XPtr` and
  reused across all NFXP likelihood evaluations — eliminating repeated S4
  re-parsing on every call to `bellman_prebuilt_cpp()` /
  `howard_prebuilt_cpp()`.
* Howard's policy iteration exact-solve threshold lowered from `S ≤ 128` to
  `S ≤ 50`; `policy_eval_steps` fixed at 20 for larger state spaces. Both
  changes prevent LAPACK overhead from erasing the Howard speedup at moderate
  state-space sizes.
* Bus-replacement benchmark: C++/Howard is **~61×** faster than pure-R/VFI.

# ddcm 0.3.0

### C++/Rcpp acceleration layer (Extension 1)

* Added compiled C++ inner-loop via `Rcpp` and `RcppArmadillo`.  The Bellman
  VFI iteration (`src/bellman.cpp`), the CCP log-likelihood
  (`src/loglik.cpp`), and the standalone Emax functions (`src/emax.cpp`) are
  now implemented in C++ with sparse Armadillo mat–vec operations.
* All solver entry points — `bellman_operator()`, `bellman_finite()`,
  `nfxp_solve()`, `ccp_solve()`, and the top-level `ddcm()` — accept two new
  arguments:
  - `engine = "auto" | "cpp" | "r"` — selects the compute backend.  `"auto"`
    (default) uses C++ when the package was compiled with Rcpp and silently
    falls back to pure R otherwise.
  - `inner_algo = "vfi" | "howard"` — selects the Bellman iteration strategy.
    `"howard"` runs Howard's policy-function iteration, which converges in
    substantially fewer outer iterations than plain VFI by alternating between
    a greedy policy-improvement step and an exact sparse linear-system solve
    $(I - \beta P_{\pi})V = u_{\pi}$.
* `.ddcm_rcpp_loaded()` — internal helper that probes for the native symbol
  at runtime so the engine check works correctly in all load contexts
  (installed package, `pkgload::load_all()`, vignette builds).
* `.resolve_engine()` — internal helper that converts `"auto"` to a concrete
  `"cpp"` or `"r"` decision and emits a message when the C++ engine is
  requested but unavailable.
* `.onAttach()` in `zzz.R` prints a one-line startup message reporting
  whether the C++ engine is active (interactive sessions only).

### Pure-R build opt-out (`configure` script)

* Added a `configure` shell script.  Pass
  `--configure-args="--without-rcpp"` to build a pure-R version with no C++
  compilation requirement.  All solvers automatically route to the pure-R
  fallback; the user-facing API is identical in both build modes.
* `src/Makevars` updated: removed non-portable `-O3` and `-march=native`
  flags to comply with CRAN policy.  Armadillo BLAS/LAPACK defines
  (`-DARMA_USE_LAPACK -DARMA_USE_BLAS`) are retained.

### New tests

* Added `tests/testthat/test-rcpp.R` with 35 tests covering engine detection
  helpers, numerical equivalence between C++ and pure-R paths (sup-norm <
  1e-8), API parity, graceful fallback on pure-R builds, Howard's PI
  correctness, and NFXP/CCP integration with the `engine` argument.
* Total test count: **361** (up from 326).

### Documentation and vignette

* `man/bellman_operator.Rd`, `man/bellman_finite.Rd`, `man/nfxp_solve.Rd`,
  `man/ccp_solve.Rd`, `man/ddcm.Rd` — updated `\usage{}` and `\arguments{}`
  with the new `engine` and `inner_algo` parameters.
* `vignettes/bus-replacement.Rmd` — new *"Computation Engine"* section
  documenting `engine` and `inner_algo`, including a runtime detection chunk
  and `eval=FALSE` examples comparing C++ vs pure-R estimates.
* `README.md` — expanded *Installation* section with standard, pure-R
  opt-out, and local source install instructions.  New *Computation Engine*
  section with reference table for `engine` and `inner_algo`.  Updated
  package structure to include `src/`.

### Infrastructure

* `DESCRIPTION`: added `Rcpp (>= 1.0.0)` to `Imports:` and
  `LinkingTo: Rcpp, RcppArmadillo`.
* `NAMESPACE`: added `useDynLib(ddcm, .registration = TRUE)` and
  `importFrom(Rcpp, evalCpp)` via `@useDynLib` / `@importFrom` roxygen tags
  in `R/zzz.R` so the directives survive `devtools::document()` regeneration.

---

# ddcm 0.2.0

### Package renamed: `ddc` → `ddcm`

* Package, main function, and all classes have been uniformly renamed from
  `ddc` to `ddcm` throughout the codebase. The main entry point is now
  `ddcm()` and all S3 classes are `"ddcm"`, `"ddcm_space"`,
  `"ddcm_transition"`, and `"ddcm_sim"`.

### New S3 methods for `"ddcm"` objects

* `vcov.ddcm()` — computes the variance-covariance matrix by numerically
  inverting the observed information matrix (Hessian of the negative
  log-likelihood at the MLE). The exact log-likelihood is used for all
  algorithms, including models originally estimated with `"ccp"`, so standard
  errors are consistent and comparable with NFXP.
* `nobs.ddcm()` — returns the number of agent-period observations used in
  estimation.
* `residuals.ddcm()` — returns generalised residuals: the difference between
  observed choice indicators and predicted CCPs. Supports `type = "response"`
  (raw) and `type = "pearson"` (standardised).
* `plot.ddcm()` — diagnostic plots for fitted models. `type = "value"` draws
  the ex-ante value function across states, `type = "policy"` draws a heatmap
  of CCPs, and `type = "transitions"` visualises the transition matrix for a
  chosen action.
* `summary.ddcm()` now computes and prints standard errors, z-statistics, and
  p-values via `vcov.ddcm()`. Set `vcov. = FALSE` for a fast coefficient-only
  summary. Returns a `"summary.ddcm"` object with fields `$coef_tbl`,
  `$loglik`, `$aic`, `$bic`, `$vcov`, `$n_obs`, `$n_states`, `$n_actions`,
  and `$converged`.

### New methods for simulation output (`"ddcm_sim"`)

* `print.ddcm_sim()` — compact display of the simulation result with agent
  and period counts.
* `summary.ddcm_sim()` — tabular summary of simulated choice frequencies and
  mean state variable values by period.
* `plot.ddcm_sim()` — line plots of choice-share and mean state trajectories
  over simulated periods.

### New domain generics

* `value_function()` — extracts the value function from a fitted `"ddcm"`
  object. `which = "ex_ante"` (default) returns the stored ex-ante value
  function `V(s)`; `which = "conditional"` returns the choice-specific value
  functions `V_k(s) = u_k(s) + β Σ P_k(s,s') V(s')`.
* `policy_function()` — extracts the policy rule. `type = "stochastic"`
  (default) returns the full CCP matrix; `type = "deterministic"` returns the
  argmax action label for each state.
* `update.ddcm()` — re-estimates the model with modified arguments (e.g.
  different `beta`, `algorithm`, or `horizon`), warm-starting from the
  current parameter vector.

### New classes and print methods

* `"ddcm_space"` class returned by `build_state_space()`, with a concise
  `print.ddcm_space()` method.
* `"ddcm_transition"` class added alongside `"ddcm_transitions"` on objects
  returned by `estimate_transitions()`, with a `print.ddcm_transition()`
  method.

### Bug fixes and solver improvements

* Fixed false-convergence in `nlminb` for models where utility parameters and
  replacement costs differ by orders of magnitude. The optimiser now uses
  `scale = pmax(abs(theta_init), 1e-4)` in all three call sites
  (`ddcm_solve_infinite()`, `ddcm_solve_finite()`, and `nfxp_solve()`).

### Documentation and infrastructure

* All roxygen man pages regenerated under the `ddcm` namespace.
* Added vignette *"Bus Engine Replacement: A Worked Example"* demonstrating
  the full workflow from raw panel data to post-estimation analysis.
* `globalVariables()` extended with `"period"`, `"prop"`, and `"mean_state"`
  to silence R CMD CHECK `no visible binding` notes from `data.table` NSE in
  simulation and summary methods.
* `importFrom` declarations added for `stats::nobs`, `stats::optimHess`,
  `stats::pnorm`, `stats::predict`, `stats::printCoefmat`, `stats::residuals`,
  `stats::simulate`, `stats::update`, `stats::vcov`, `grDevices::colorRampPalette`,
  `graphics::abline`, `graphics::image`, `graphics::legend`, `graphics::matplot`,
  `graphics::plot`, and `utils::head`.

---

# ddcm 0.1.0 (development)

* Initial package skeleton.
* Added input validation helpers: `stop_ddcm()`, `check_formula()`,
  `check_data()`, `check_discount()`, `check_horizon()`,
  `check_positive_integer()`, and `check_algorithm()`.
* Declared `utils::globalVariables()` for all `data.table` column names used
  across state-space, transition, and solver modules.
* Added `discretize()`: bins continuous state variables onto a finite grid
  using quantile-based or explicit cutpoints.
* Added `build_state_space()`: enumerates unique state combinations and
  assigns stable 1-indexed `state_id` keys; supports sparse-state filtering
  via `min_obs`.
* Added `impute_panel()`: fills integer-time gaps in unbalanced panels by
  linear interpolation of numeric columns.
* Added `estimate_transitions()`: estimates empirical `P(s' | s, a)` from
  panel data and returns a named list of sparse `dgCMatrix` objects (one per
  action level), with a `print.ddcm_transitions` S3 method.
* Added `ddc()`: high-level entry point with formula interface
  (`choice ~ sv1 + sv2 | time`).  Orchestrates discretisation, state-space
  construction, transition estimation, algorithm dispatch, and solving.
  Returns a unified `"ddc"` S3 object.
* Added `ddc_dispatch()`: auto-selects NFXP (small state spaces) or CCP
  (large state spaces) based on a configurable `ccp_threshold`.
* Added `ddc_solve_finite()`: finite-horizon DDC via backward induction +
  MLE outer loop using `nlminb`.
* Added S3 methods for `"ddc"` objects: `print`, `summary`, `coef`,
  `logLik`, `predict`, and `simulate`.
  - `predict.ddc()` returns per-observation choice probabilities or value
    functions; supports out-of-sample `newdata`.
  - `simulate.ddc()` forward-simulates agent trajectories under the
    estimated policy and returns a `data.table`.
