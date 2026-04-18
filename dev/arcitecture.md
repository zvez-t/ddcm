# `ddcm` architecture map

Developer-facing repository layout, updated for `ddcm` `0.13.0`.

---

## Refactoring Phases R0a–R0j — **ALL RESOLVED ✅ (v0.13.0)**

All ten structural issues accumulated during Extensions 1–6b have been
addressed in the v0.13.0 housekeeping release.  The refactoring phases
R0a–R0j are **complete**; Extension 7 development may now begin.

### Problem 1 — Parameter-threading explosion  **RESOLVED ✅ (R0a, v0.13.0)**

Twelve Bellman tuning parameters (`bellman_tol`, `bellman_iter`, `inner_algo`,
`engine`, `m`, `k_eval`, `omega`, `frac`, `seed`, `n_coarse`, `coarse_tol`,
`error_dist`) are threaded through 4–5 call layers, resulting in **~249
references** across `ddcm.R`, `dispatch.R`, `solver_nfxp.R`, and `mixture.R`.
Function signatures reach 45 formals (`ddcm()`).

**Fix (R0a):** Introduce `bellman_opts()` — a validated S3 config object that
bundles all 12 parameters.  Internal functions accept a single `opts` argument.
See `dev/extensions.md § Refactoring R0a`.

### Problem 2 — Copy-pasted NLL closures  **RESOLVED ✅ (R0b, v0.13.0)**

The pattern "util → Bellman → CCP → log-lik" is independently implemented in
6 places: `nfxp_solve()`, `nfxp_solve_joint()`, `ddcm_solve_finite()`,
`ccp_solve()`, `vcov.ddcm()`, `vcov.ddcm_ccp()`.  The dense-P conversion
`lapply(P, as.matrix)` appears in 5+ places.

**Fix (R0b):** Extract `.solve_model()`, `.obs_loglik()`, and `.as_dense_P()`
into `R/model_loglik.R`.  Every solver and vcov method calls these shared
helpers.  See `dev/extensions.md § Refactoring R0b`.

### Problem 3 — Giant files  **RESOLVED ✅ (R0c, v0.13.0)**

| File | Lines | Concern count |
|---|---:|---:|
| `R/mixture.R` | 1,817 | 8 distinct concerns |
| `R/methods.R` | 1,264 | 5 unrelated S3 classes |
| `R/dgp.R`     | 1,003 | 5 distinct workflows |

**Fix (R0c):** Split into ~11 focused files (≤400 lines each), no code
changes.  See `dev/extensions.md § Refactoring R0c`.

### Problem 4 — Fragile EM convergence  **RESOLVED ✅ (R0d, v0.13.0)**

`em_mixture_loop()` checks only LL change for convergence.  No parameter-
change monitoring, no Aitken diagnostic, no weight-collapse warning, no
verbose iteration logging.

**Fix (R0d):** Multi-criterion convergence, Aitken acceleration diagnostic,
verbose logging, weight-collapse detection, richer return object.
See `dev/extensions.md § Refactoring R0d`.

### Refactoring dependency order

```
R0a ✅ (bellman_opts) → R0b ✅ (model_loglik) → R0c ✅ (file splits) → R0d ✅ (EM hardening)
R0e ✅ (test fixtures)     — independent, ran in parallel with R0a
R0f ✅ (C++ header split)  — independent, ran in parallel with R0a-R0d
R0g ✅ (vcov dedup)        — depended on R0b (shared helpers live there)
R0h ✅ (dense-P/softmax)   — depended on R0b (helpers may co-locate)
R0i ✅ (perf fixes)        — depended on R0a (uses bellman_opts)
R0j ✅ (CRAN polish)       — independent, ran in parallel with everything

All phases complete as of v0.13.0.  PASS 1316 | 0 errors | 0 warnings | 0 notes.
```

R0a has no dependencies.  R0b depends on R0a (`.solve_model()` accepts `opts`).
R0c is a pure reorganisation (can parallel R0a/R0b but cleaner after them).
R0d depends on R0a and benefits from R0c.
R0e, R0f, R0j are fully independent (test-only, C++-only, docs-only respectively).
R0g, R0h depend on R0b for helper co-location.
R0i depends on R0a for the `bellman_opts` object in joint/HMM solvers.

### Problem 5 — Duplicated test fixtures (400+ lines)  **RESOLVED ✅ (R0e, v0.13.0)**

The same Rust-model test fixture (`make_P2()`, `make_util2()`, `make_P20()`,
`rust_model` `local({...})` blocks) is copy-pasted across **7+ test files**.
Any change to the canonical model must be applied in all locations.

**Fix (R0e):** Create `tests/testthat/helper-fixtures.R` with shared
parameterised fixture factories.  See `dev/extensions.md § Refactoring R0e`.

### Problem 6 — C++ code duplication & monolithic bellman.cpp  **RESOLVED ✅ (R0f, v0.13.0)**

`src/bellman.cpp` is **1,363 lines** containing 15 exported functions.  The
Euler-Mascheroni constant is hard-coded in 6+ places.  `emax_ev1_cpp()` logic
is duplicated as inline `logsumexp_row()`.  `dgCMatrix_to_sp_mat()` S4 parsing
is duplicated.  All 10 accelerators share identical ~25-line prologues and
epilogues.  Compiler pragmas are copy-pasted at the top of all 5 `.cpp` files.

**Fix (R0f):** Create `src/ddcm_internal.h` shared header; split `bellman.cpp`
into `bellman_core.cpp` + `bellman_accel.cpp`; move pragmas to `Makevars`.
See `dev/extensions.md § Refactoring R0f`.

### Problem 7 — vcov() implemented 4 times  **RESOLVED ✅ (R0g, v0.13.0)**

The Hessian → inverse → dimension-name pattern is independently coded in
`vcov.ddcm()`, `vcov.ddcm_ccp()`, `vcov.ddcm_mixture()`, and inlined in
`ccp_solve()`.  Print/summary formatting is inconsistent across 6 solver
classes.  `ddcm_transition` / `ddcm_transitions` dual class name persists.

**Fix (R0g):** Extract `.compute_vcov()` shared helper; standardise print
formatting; consolidate to single class name.
See `dev/extensions.md § Refactoring R0g`.

### Problem 8 — Micro-pattern duplication (softmax, dense-P, nlminb scale)  **RESOLVED ✅ (R0h, v0.13.0)**

`lapply(P, as.matrix)` appears 5+ times, row-wise softmax appears 8+ times,
`nlminb_scale` extraction appears 4 times, safe-log guard appears 10+ times.

**Fix (R0h):** Extract `.as_dense_P()`, `.softmax_rows()`, `.safe_log()`,
`.extract_nlminb_scale()` into `R/utils.R`.
See `dev/extensions.md § Refactoring R0h`.

### Problem 9 — Performance inconsistencies  **RESOLVED ✅ (R0i, v0.13.0)**

`nfxp_solve_joint()` does not use the prebuilt transition cache (unlike
`nfxp_solve()`).  `nfxp_solve_hmm()` cold-starts V from zero on every NLL
call instead of warm-starting from the previous solution.

**Fix (R0i):** Add prebuilt cache to `nfxp_solve_joint()`; warm-start V in
`nfxp_solve_hmm()`.  See `dev/extensions.md § Refactoring R0i`.

### Problem 10 — Project polish & CRAN-readiness gaps  **RESOLVED ✅ (R0j, v0.13.0)**

30 S3 methods are registered in NAMESPACE but lack full roxygen
documentation (they only have `#' @export`).  `R CMD check --as-cran` will
flag every one.  Three of eight vignettes use inconsistent YAML frontmatter
(missing `toc`, `author`, `date`).  Two vignette titles expose internal
extension numbering ("Extension 6/6b").  DESCRIPTION lacks `URL:` /
`BugReports:` and does not mention finite-mixture estimation (v0.12.0's
flagship).  `README.md` references a non-existent `figure/logo.png`.  No
`.github/workflows/` directory exists for CI.  `doc/finite-mixture.html` is
a stale pre-built vignette for only 1 of 8 articles.

**Fix (R0j):** Add `@rdname` / `@inheritParams` roxygen to all 30 methods;
standardise vignette YAML; update DESCRIPTION metadata; scaffold CI; clean
up dead files.  See `dev/extensions.md § Refactoring R0j`.

---

```text
ddcm/
├── DESCRIPTION               # Package metadata and dependencies.
├── NAMESPACE                 # Exports, S3 registrations, useDynLib, importFrom(Rcpp).
├── NEWS.md                   # Version history and changelog.
├── configure                 # Build-time opt-out: --configure-args="--without-rcpp"
│                             #   writes a no-source Makevars for pure-R installs.
├── src/
│   ├── Makevars              # Compiler flags: -DARMA_USE_LAPACK/BLAS.
│   │                         #   Overwritten by configure at install time.
│   ├── bellman.cpp           # All 12 C++ inner-loop Bellman solvers:
│   │                         #   vfi_iterate_cpp()              — standard contraction
│   │                         #   howard_iterate_cpp()           — policy iteration
│   │                         #   aitken_iterate_cpp()           — Aitken Δ² extrapolation
│   │                         #   steffensen_iterate_cpp()       — Steffensen residual extrap.
│   │                         #   squarem_iterate_cpp()          — SQUAREM (Varadhan & Roland 2008)
│   │                         #   anderson_iterate_cpp()         — Anderson mixing (m-step window)
│   │                         #   epsilon_iterate_cpp()          — Wynn ε / Shanks transform
│   │                         #   newton_mpi_iterate_cpp()       — Modified Policy Iteration
│   │                         #   sor_iterate_cpp()              — Successive over-relaxation
│   │                         #   randomized_iterate_cpp()       — Randomised async partial sweeps
│   │                         #   multigrid_iterate_cpp()        — Two-level coarse-to-fine
│   │                         #   concave_monotone_iterate_cpp() — Monotone-policy argmax bounding
│   │                         #   bellman_prebuilt_cpp()         — prebuilt SpMat cache VFI
│   │                         #   howard_prebuilt_cpp()          — prebuilt SpMat cache Howard PI
│   │                         #   pack_transitions_cpp()         — XPtr cache builder
│   ├── loglik.cpp            # C++ vectorised log-likelihood: row-wise LSE normaliser,
│   │                         #   sums v(s,a) - LSE[s] across observations.
│   │                         #   Exports: ddcm_loglik_cpp().
│   ├── emax.cpp              # Standalone Emax functions for generalised error distributions.
│   │                         #   Exports: emax_ev1_cpp()      — analytic log-sum-exp (EV1).
│   │                         #            emax_normal_cpp()   — MC with antithetic variates.
│   │                         #            emax_mc_cpp()        — general MC from draw matrix.
│   │                         #            ccp_normal_cpp()    — MC CCPs for Normal errors.
│   ├── mpec.cpp              # MPEC C++ hot-path:
│   │                         #   mpec_bellman_residual_cpp() — V - T(V;θ) residual (dense mats).
│   │                         #   mpec_loglik_grad_V_cpp()    — analytical ∂ℓ/∂V.
│   │                         #   Both accept pre-converted dense matrices (List<arma::mat>)
│   │                         #   to avoid repeated S4 slot parsing inside the nloptr loop.
│   ├── hmm_filter.cpp        # Extension 5b — HMM forward-backward and Viterbi (v0.10.0):
│   │                         #   hmm_panel_loglik_cpp() — total panel log-lik for NFXP inner loop.
│   │                         #   hmm_forward_cpp()      — forward algorithm, alpha + log-likelihood.
│   │                         #   hmm_backward_cpp()     — backward algorithm, beta recursion.
│   │                         #   hmm_smooth_cpp()       — forward-backward smoother.
│   │                         #   hmm_viterbi_cpp()      — MAP state-path decoder.
│   └── RcppExports.cpp       # Auto-generated Rcpp symbol registration — do not edit.
├── R/
│   ├── ddcm.R                # Main entry point: ddcm(), new_ddcm(), parse_ddcm_formula().
│   │                         #   Exposes engine = "auto"|"cpp"|"r",
│   │                         #   inner_algo = "auto"|"vfi"|"howard"|... (12 values),
│   │                         #   and algorithm = "nfxp"|"ccp"|"mpec"|"smm"|"gmm"|"msl".
│   ├── dispatch.R            # Algorithm selection: ddcm_dispatch(), ddcm_solve_infinite(),
│   │                         #   ddcm_solve_finite() — threads engine and inner_algo through;
│   │                         #   routes "msl" through the non-separable NFXP-style path;
│   │                         #   all 12 inner_algo values validated here.
│   ├── solver_nfxp.R         # Nested Fixed Point: nlminb outer loop; uses bellman_operator()
│   │                         #   and ddcm_loglik_cpp() / pure-R loglik depending on engine.
│   │                         #   Also houses the non-separable / MSL likelihood path.
│   ├── solver_ccp.R          # Conditional Choice Probabilities / NPL: Hotz-Miller inversion,
│   │                         #   pseudo-likelihood; C++ loglik on cpp path.
│   ├── solver_mpec.R         # MPEC (Su & Judd 2012): joint optimisation over (θ,V) via
│   │                         #   nloptr SLSQP; Bellman equation imposed as equality constraint.
│   │                         #   Analytical V gradient (∂ℓ/∂V = βΣ_a P_aᵀ·score(:,a));
│   │                         #   Jacobian of constraint = I - β A_π (analytical S×S);
│   │                         #   FD theta gradients (reuses EV, p calls per step);
│   │                         #   warm-start V from Bellman at θ_init; C++/R engine switch.
│   │                         #   S3 class "ddcm_mpec" with print/coef/logLik methods.
│   │                         #   Requires nloptr (Suggests); checked at runtime.
│   ├── solver_smm.R          # SMM (McFadden 1989) and GMM estimators:
│   │                         #
│   │                         #   .smm_draw_from_rows()        — vectorised inverse-CDF sampler.
│   │                         #   .smm_forward_moments()       — ergodic forward simulation;
│   │                         #                                  n_agents × n_periods draws;
│   │                         #                                  burn-in; fixed seed.
│   │                         #   .gmm_ergodic_moments()       — analytic stationary distribution
│   │                         #                                  via linear solve (I-Q')π=0;
│   │                         #                                  deterministic, no simulation.
│   │                         #   .smm_objective()             — weighted quadratic distance.
│   │                         #   compute_moments()            — empirical S×K joint frequencies.
│   │                         #   hac_weight()                 — Newey-West HAC pseudoinverse W.
│   │                         #   optimal_weight()             — alias for hac_weight().
│   │                         #   smm_solve()                  — SMM outer optimiser (L-BFGS-B);
│   │                         #                                  auto-scales n_sim to ≥200
│   │                         #                                  draws/cell; sets ndeps=0.01
│   │                         #                                  to cross simulation step-function
│   │                         #                                  discontinuities.
│   │                         #   gmm_solve()                  — GMM outer optimiser (L-BFGS-B);
│   │                         #                                  support-restricted default W
│   │                         #                                  (zero weight for unvisited cells).
│   │                         #   S3 classes "ddcm_smm" and "ddcm_gmm" with
│   │                         #   print/coef/logLik (informative error) methods.
│   │                         #   vcov() via delta-method sandwich in methods.R.
│   ├── solver_bellman.R      # Core Bellman utilities:
│   │                         #
│   │                         #   .ddcm_rcpp_loaded()           — probes native symbol at runtime.
│   │                         #   .resolve_engine()             — maps "auto"/"cpp"/"r" → concrete.
│   │                         #
│   │                         #   bellman_operator()            — dispatcher: selects one of the
│   │                         #                                   12 inner-loop algorithms; handles
│   │                         #                                   "auto" heuristic (S≤50→howard,
│   │                         #                                   S≤500→squarem, S>500→anderson);
│   │                         #                                   passes algo-specific params via
│   │                         #                                   explicit formals + do.call().
│   │                         #
│   │                         #   Pure-R implementations (12 functions):
│   │                         #     bellman_iterate_r_ref()     — reference VFI (testing only)
│   │                         #     .bellman_howard_r()         — Howard PI (greedy CCP + solve)
│   │                         #     bellman_aitken_r()          — Aitken Δ² w/ test-step guard
│   │                         #     bellman_steffensen_r()      — Steffensen w/ test-step guard
│   │                         #     bellman_squarem_r()         — SQUAREM w/ monotone safeguard
│   │                         #     bellman_anderson_r()        — Anderson mixing (m-window QP)
│   │                         #     bellman_epsilon_r()         — Wynn epsilon
│   │                         #     bellman_newton_mpi_r()      — Modified Policy Iteration
│   │                         #     bellman_sor_r()             — SOR Gauss-Seidel
│   │                         #     bellman_randomized_r()      — Randomised async sweeps
│   │                         #     bellman_multigrid_r()       — Two-level multigrid warm start
│   │                         #     bellman_concave_monotone_r()— Monotone argmax bounding
│   │                         #
│   │                         #   bellman_finite()              — finite-horizon backward induction.
│   │                         #   emax_logsum()                 — pure-R log-sum-exp + Euler const.
│   │                         #   compute_ev()                  — S×K expected continuation values.
│   │                         #   Non-separable Bellman path supports error_sep = FALSE,
│   │                         #   n_sim_draws, shock_process, util_fn(theta, S, K, shocks).
│   ├── simulator.R           # Extension 5 — non-separable shock-process helpers (v0.9.0):
│   │                         #   draw_shocks()         — iid, correlated, AR(1), latent-type draws.
│   │                         #   simulate_path_nonsep()— panel simulation under draw-specific utilities.
│   ├── hmm.R                 # Extension 5b — Latent-State HMM Filtering (v0.10.0):
│   │                         #   new_hmm_obs()        — emission-model constructor.
│   │                         #   check_hmm_obs()      — validates HMM observation models.
│   │                         #   hmm_filter()         — user-facing forward filter.
│   │                         #   hmm_smoother()       — forward-backward smoother.
│   │                         #   hmm_viterbi()        — Viterbi MAP decoder.
│   │                         #   hmm_loglik()         — panel log-likelihood helper.
│   │                         #   nfxp_solve_hmm()     — HMM-likelihood NFXP outer loop.
│   │                         #   ddcm_hmm()           — convenience wrapper around ddcm().
│   ├── transition_model.R    # Extension 6 — Jointly Estimated Transition Parameters (v0.11.0):
│   │                         #   new_transition_model()    — spec constructor ("ordered_logit",
│   │                         #                               "mnl", "custom").
│   │                         #   check_transition_model()  — validation.
│   │                         #   build_P_from_gamma()      — evaluates P(s'|s,a;gamma) → ddcm_transitions.
│   │                         #   gamma_dim()               — expected parameter count.
│   │                         #   gamma_names_default()     — auto-generate gamma names.
│   │                         #   precompute_mnl_features() — materialize MNL feature tensor.
│   │                         #   .extract_trans_pairs()    — consecutive (s,a,s') from panel.
│   │                         #   .trans_loglik_vec()       — fast transition log-likelihood.
│   │                         #   print.ddcm_transition_model() — S3 print.
│   ├── mixture.R             # Extension 6b — Finite-Mixture Estimation (v0.12.0):
│   │                         #   ddcm_mixture()       — MLE-NFXP and EM-NFXP estimator for
│   │                         #                          K heterogeneous agent types.
│   │                         #   new_mixture_dgp()    — declare a mixture DGP over K component
│   │                         #                          DGPs with mixing weights.
│   │                         #   indiv_loglik()       — per-individual log-likelihood vector.
│   │                         #   em_mixture_loop()    — low-level EM-NFXP outer loop.
│   │                         #   select_n_types()     — BIC-based type-count selection;
│   │                         #                          returns "ddcm_type_selection" object.
│   │                         #   print.ddcm_type_selection() — S3 print for selection result.
│   │                         #   .simulate_mixture_dgp()     — internal simulation dispatch.
│   │                         #
│   │                         #   ⚠  TECH DEBT (v0.12.0): 1,817 lines spanning 8 concerns.
│   │                         #   Planned R0c split → mixture.R, mixture_em.R,
│   │                         #   mixture_helpers.R, mixture_dgp.R, mixture_select.R.
│   │                         #   See dev/extensions.md § Refactoring R0c.
│   ├── methods_mixture.R     # Extension 6b — S3 methods for "ddcm_mixture" (v0.12.0):
│   │                         #   print.ddcm_mixture()   — concise console overview.
│   │                         #   summary.ddcm_mixture() — mixing weights + per-type coef tables
│   │                         #                            with SEs, AIC/BIC.
│   │                         #   coef.ddcm_mixture()    — extract params; which= "all",
│   │                         #                            "theta", "weights", "gamma";
│   │                         #                            type= index or name.
│   │                         #   logLik.ddcm_mixture()  — log-likelihood with df = n_par.
│   │                         #   vcov.ddcm_mixture()    — Hessian-based covariance matrix.
│   │                         #   predict.ddcm_mixture() — type= "posterior" (responsibilities)
│   │                         #                            or "prob" (weighted CCPs).
│   │                         #   nobs.ddcm_mixture()    — total observation count.
│   │                         #   as_dgp.ddcm_mixture()  — convert fitted mixture to a solved
│   │                         #                            "ddcm_mixture_dgp" for simulation.
│   ├── state_space.R         # build_state_space() → "ddcm_space"; discretize(); impute_panel().
│   ├── transitions.R         # estimate_transitions() → sparse dgCMatrix list ("ddcm_transitions").
│   ├── methods.R             # S3 methods for "ddcm": print, summary (with SEs/AIC/BIC), coef,
│   │                         #   logLik, predict, simulate, vcov, nobs, residuals, plot, update.
│   │                         # S3 methods for "ddcm_sim": print, summary, plot.
│   │                         # Also includes ddcm_em_types, ddcm_dgp, ddcm_dgp_sim,
│   │                         # and ddcm_mc_study print/summary/plot methods.
│   │                         #
│   │                         #   ⚠  TECH DEBT (v0.12.0): 1,264 lines mixing 5 S3 classes.
│   │                         #   Planned R0c split → methods.R, methods_dgp.R, methods_mc.R.
│   │                         #   See dev/extensions.md § Refactoring R0c.
│   ├── domain.R              # Domain generics: value_function(), policy_function(), update().
│   ├── em_types.R            # Extension 5 — latent-type EM helper (v0.9.0):
│   │                         #   em_iterate() — EM for finite-mixture type weights.
│   ├── utils.R               # Input validation: stop_ddcm(), check_formula(), check_data(),
│   │                         #   check_discount(), check_horizon(), check_positive_integer(),
│   │                         #   check_algorithm() — valid set: "auto","nfxp","ccp","mpec",
│   │                         #     "smm","gmm","msl"; check_util_fn().
│   │                         #
│   │                         # ── PLANNED NEW FILES (v0.13.0 refactoring) ──────────────────
│   │                         #
│   │                         # R/bellman_opts.R     (R0a) — bellman_opts() constructor,
│   │                         #                             validator, print method.
│   │                         # R/model_loglik.R     (R0b) — .solve_model(), .obs_loglik(),
│   │                         #                             .as_dense_P() shared helpers.
│   │                         # R/mixture_em.R       (R0c) — em_mixture_loop(),
│   │                         #                             .compute_loglik_mat(), .make_mle_nll().
│   │                         # R/mixture_helpers.R   (R0c) — packing/unpacking, obs indices,
│   │                         #                             per-type Bellman, indiv_loglik().
│   │                         # R/mixture_dgp.R      (R0c) — new_mixture_dgp(),
│   │                         #                             .simulate_mixture_dgp().
│   │                         # R/mixture_select.R   (R0c) — select_n_types().
│   │                         # R/methods_dgp.R      (R0c) — DGP/sim print/summary/plot.
│   │                         # R/methods_mc.R       (R0c) — mc_study print/summary/plot.
│   │                         # R/dgp_simulate.R     (R0c) — simulate_dgp(), obs design.
│   │                         # R/dgp_tools.R        (R0c) — perturb/monte_carlo/as_dgp.
│   │                         #
│   │                         # ── PLANNED NEW FILES (R0e-R0i) ──────────────────────────────
│   │                         #
│   │                         # tests/testthat/helper-fixtures.R  (R0e) — shared test fixtures:
│   │                         #     make_P2(), make_util2(), make_P20(), rust_model(),
│   │                         #     make_disc(), make_sim_model(), etc.
│   │                         # src/ddcm_internal.h   (R0f) — C++ shared header:
│   │                         #     EULER_MASCHERONI, logsumexp_row(), dgCMatrix_to_sp_mat(),
│   │                         #     compiler pragmas (moved from per-file copy-paste).
│   │                         # src/bellman_core.cpp  (R0f) — bellman_operator + howard PI.
│   │                         # src/bellman_accel.cpp (R0f) — 10 acceleration methods.
│   │                         #
│   ├── utility.R             # Utility specification module:
│   │                         #   check_util_spec()       — classifies spec as "function",
│   │                         #                             "formula", or "list".
│   │                         #   make_util_fn()          — converts any spec to a standard
│   │                         #                             function(theta, S, K) → S×K matrix.
│   │                         #   .make_state_action_df() — S×K expanded state-action table.
│   │                         #   .clean_model_colnames() — renames (Intercept) → intercept.
│   │                         #   .check_util_colnames()  — validates theta names against
│   │                         #                             design-matrix columns.
│   ├── errors.R              # Extension 4 / 5 — error-distribution layer:
│   │                         #   check_error_dist()  — validates error_dist arg (string/list).
│   │                         #   make_error_dist()   — constructs "ddcm_error_dist" object.
│   │                         #   emax_fn()           — Emax dispatcher (ev1/normal/gev/custom/nonsep).
│   │                         #   ccp_fn()            — CCP dispatcher (ev1/normal/gev/custom/nonsep).
│   │                         #   .emax_normal()      — MC Emax via emax_normal_cpp() or R.
│   │                         #   .ccp_normal()       — MC CCPs via ccp_normal_cpp() or R.
│   │                         #   .emax_gev()         — analytic GEV Emax (single nest).
│   │                         #   .ccp_gev()          — analytic GEV CCPs.
│   │                         #   .emax_nonsep()      — MC Emax for draw-specific utilities.
│   │                         #   .ccp_nonsep()       — MC CCPs for draw-specific utilities.
│   │                         #   .error_dist_type()  — extract type string from arg.
│   │                         #   print.ddcm_error_dist().
│   ├── dgp.R                 # Extension 4b — Structural synthetic-data laboratory (v0.9.0):
│   │                         #   new_dgp()           — declare structural DGP primitives.
│   │                         #   solve_dgp()         — Bellman solve + policy + stationary dist.
│   │                         #   simulate_dgp()      — generate synthetic agent-period panels.
│   │                         #   perturb_dgp()       — inject observation-layer violations.
│   │                         #   monte_carlo_study() — repeated generate-and-estimate loop.
│   │                         #   as_dgp()            — convert fitted ddcm objects to DGPs.
│   ├── globals.R             # utils::globalVariables() to silence data.table CMD check warnings.
│   ├── RcppExports.R         # Auto-generated R wrappers for all C++ functions — do not edit.
│   └── zzz.R                 # @useDynLib / @importFrom Rcpp tags (survive devtools::document()).
│                             # .onAttach(): prints engine-status message (interactive only).
├── tests/
│   ├── testthat.R            # Test suite initialisation.
│   └── testthat/
│       ├── test-ddc.R          # Integration tests for ddcm() — NFXP, CCP, finite/infinite
│       │                       #   horizon, all S3 and domain methods.
│       ├── test-bellman.R      # Unit tests for Bellman operator and VFI convergence.
│       ├── test-bellman-accel.R# Unit tests for all 10 acceleration algorithms in pure-R:
│       │                       #   convergence to the VFI fixed point (2-state and 20-state),
│       │                       #   V_init agnosticism, max_iter warnings, engine=cpp parity.
│       ├── test-rcpp.R         # C++ acceleration tests: engine detection, numerical equivalence
│       │                       #   (C++ vs pure-R, sup-norm < 1e-8), API parity, graceful
│       │                       #   fallback, Howard PI correctness, NFXP/CCP engine integration.
│       ├── test-rcpp-accel.R   # C++ equivalence for all 10 acceleration solvers:
│       │                       #   each algo in engine="cpp" matches engine="r" (sup-norm < 1e-8).
│       ├── test-speed-bench.R  # Speed-regression guard: C++ must be faster than pure-R on a
│       │                       #   100-state grid for the reference VFI path.
│       ├── test-state-space.R  # Unit tests for build_state_space(), discretize(), impute_panel().
│       ├── test-transitions.R  # Unit tests for estimate_transitions() and sparse matrix output.
│       ├── test-solvers.R      # Accuracy tests validating NFXP/CCP against known benchmarks.
│       ├── test-mpec.R         # MPEC solver tests: theta recovery vs NFXP, Bellman constraint
│       │                       #   norm < 1e-4, CCP row-stochasticity, C++/R engine equivalence,
│       │                       #   S3 methods, ddcm() dispatch, finite-horizon guard, V_init.
│       ├── test-smm.R          # SMM/GMM tests (93 tests):
│       │                       #   compute_moments(), hac_weight(), .smm_forward_moments(),
│       │                       #   .gmm_ergodic_moments(), smm_solve() API + S3 methods,
│       │                       #   gmm_solve() API + S3 methods, ddcm() integration,
│       │                       #   vcov() delta-method, optimal_weight(), input-validation
│       │                       #   error paths, check_algorithm() acceptance.
│       ├── test-utils.R        # Unit tests for all input validation helpers.
│       ├── test-error-dist.R   # Extension 4 tests (62 tests):
│       │                       #   check_error_dist() valid/invalid inputs, make_error_dist()
│       │                       #   constructor, emax_fn/ccp_fn per-distribution, bellman_operator
│       │                       #   non-EV1, nfxp_solve probit smoke test, ccp_solve EV1 guard,
│       │                       #   ddcm() error_dist stored + print/summary display.
│       ├── test-dgp.R          # Extension 4b tests:
│       │                       #   new_dgp()/solve_dgp()/simulate_dgp() workflow,
│       │                       #   perturb_dgp() observation-layer effects,
│       │                       #   monte_carlo_study() summaries/plots,
│       │                       #   as_dgp() conversion from fitted objects.
│       ├── test-nonsep.R       # Extension 5 tests:
│       │                       #   draw_shocks() for correlated / AR(1) / latent types,
│       │                       #   em_iterate(), non-separable bellman_operator(),
│       │                       #   ddcm(..., algorithm = "msl"), and non-separable DGP flow.
│       ├── test-hmm.R          # Extension 5b tests (v0.10.0): likelihood, filtering,
│       │                       #   smoothing, Viterbi, and structural recovery checks.
│       ├── test-joint.R        # Extension 6 tests (v0.11.0): 80 tests covering
│       │                       #   new_transition_model/check/gamma_dim/names,
│       │                       #   build_P_from_gamma (ordered_logit/mnl/custom),
│       │                       #   precompute_mnl_features, .extract_trans_pairs,
│       │                       #   .trans_loglik_vec, end-to-end ddcm() with transition_model,
│       │                       #   coef/logLik/vcov/print/summary for joint fits, and
│       │                       #   all validation error paths.
│       ├── test-mixture.R      # Extension 6b tests (v0.12.0): 64 tests covering
│       │                       #   new_mixture_dgp() validation and normalisation,
│       │                       #   simulate_dgp() / solve_dgp() dispatch,
│       │                       #   indiv_loglik() consistency and validation,
│       │                       #   K=1 limit, MLE-NFXP and EM-NFXP fitting,
│       │                       #   predict() posteriors, coef/logLik/nobs/print/summary,
│       │                       #   select_n_types() BIC selection, as_dgp() conversion,
│       │                       #   and all validation error paths.
│       └── test-utility.R      # Unit tests for all three utility specification styles:
│                               #   check_util_spec() classification, make_util_fn()
│                               #   numerical equivalence across all three styles,
│                               #   error cases, gradient correctness, end-to-end ddcm().
│                               # Test suite spans 18 testthat files across all layers.
├── vignettes/
│   ├── bus-replacement.Rmd   # Full Rust (1987) replication: data prep, utility specification
│   │                         #   (all three styles: function, formula list, single formula),
│   │                         #   NFXP, CCP, finite-horizon, computation engine section,
│   │                         #   post-estimation analysis, and SMM/GMM likelihood-free
│   │                         #   estimators (compute_moments, one-step SMM, two-step
│   │                         #   efficient SMM, GMM, ddcm() integration, vcov()).
│   ├── joint-estimation.Rmd  # Extension 6 vignette — jointly estimated
│   │                         #   transition parameters: parametric P(s'|s,a;gamma),
│   │                         #   two-step vs joint NFXP, built-in ordered-logit / MNL,
│   │                         #   custom transition models, and joint vcov()/coef().
│   ├── error-distributions.Rmd # Extension 4 vignette — Beyond Logit:
│   │                           #   EV1, Normal (probit), GEV (nested logit), and custom
│   │                           #   error distributions; make_error_dist(); comparison table;
│   │                           #   CCP-estimator EV1-only guard demonstration.
│   ├── synthetic-data-lab.Rmd  # Extension 4b/5 vignette — structural DGP declaration,
│   │                           #   Bellman solution, synthetic panel generation,
│   │                           #   perturbation design, Monte Carlo studies,
│   │                           #   and non-separable-error / MSL misspecification demos.
│   ├── hidden-state.Rmd        # Extension 5b vignette — DDC with latent states:
│   │                           #   HMM filtering with noisy mileage observations;
│   │                           #   new_hmm_obs() emission specification;
│   │                           #   ddcm_hmm() structural estimation;
│   │                           #   hmm_filter() / hmm_smoother() / hmm_viterbi();
│   │                           #   belief-weighted predict(); identity-emission equivalence.
│   ├── finite-mixture.Rmd      # Extension 6b vignette — Finite-Mixture Estimation:
│   │                           #   declaring a mixture DGP with new_mixture_dgp();
│   │                           #   simulating heterogeneous populations;
│   │                           #   MLE-NFXP and EM-NFXP estimation via ddcm_mixture();
│   │                           #   posterior type probabilities via predict();
│   │                           #   summary / coef / logLik / vcov methods;
│   │                           #   K=1 degenerate-mixture limit;
│   │                           #   BIC type-count selection with select_n_types();
│   │                           #   converting a fitted mixture back to a DGP with as_dgp().
│   ├── bellman-solvers.Rmd   # Mathematical reference for all 12 inner-loop solvers:
│   │                         #   Bellman fixed-point theory, per-algorithm derivations,
│   │                         #   convergence proofs, paper citations, selection guide
│   │                         #   (decision tree + summary table), and parameter reference.
│   └── adding-a-solver.Rmd   # Developer vignette showing every integration point needed
│                             #   to add a new solver, including dispatch, tests, docs,
│                             #   and optional Rcpp hooks.
├── dev/
│   ├── arcitecture.md          # This file — package layout and layer descriptions.
│   ├── extensions.md           # Extension roadmap
│   ├── benchmark.R             # Comprehensive benchmark: 24 Bellman configurations
│   │                           #   (12 inner_algo × 2 engines) plus 2 MPEC engine runs
│   │                           #   and 2 SMM/GMM runs;
│   │                           #   10 sections: equivalence guard, inner-loop timing,
│   │                           #   NFXP MLE, CCP, finite-horizon, scaling, convergence
│   │                           #   quality, leaderboard, C++ speedup matrix, MPEC vs NFXP,
│   │                           #   and SMM/GMM theta recovery across S=10/50/100/200.
│   ├── check_algos.R           # Lightweight equivalence-only check: tests 10 specific
│   │                           #   configs against VFI-R reference (69 lines).
│   ├── ddc_domains_datasets.csv# Reference dataset index.
│   ├── ddc_estimators_reference.txt # Exhaustive taxonomy of DDC inner/outer-loop methods.
│   ├── cicd-and-release.md     # CI/CD and release process documentation.
│   └── cicd-and-release.html   # Rendered version of the above.
├── man/                        # Auto-generated Rd reference pages for exported functions.
└── data/
    └── bus_raw.rda           # Harold Zurcher bus engine replacement dataset (Rust, 1987).
