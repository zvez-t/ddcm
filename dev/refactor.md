
Developer-facing repository layout, updated for `ddcm` `0.19.0`.

---

## Current refactor recommendations

This pass reviewed `R/`, `src/`, `tests/testthat/`, package metadata, build
scripts, and GitHub workflows.  The R0 items below remain useful history, but
new extensions have created another set of architecture pressure points.

### 2026-05-14 implementation status

The first implementation pass addressed the concrete correctness, performance,
and hygiene work that could be changed safely with regression coverage:

- Completed: `stop_ddcm()` message semantics, transition conversion
  consolidation, Bellman accelerator transition caches, additive control
  constructors, scoped RNG guards, HMM dense/log-dense transition cache, SMM
  cached cumulative transitions and panel-aware HAC lags, approximate-VF
  scaling/interpolation cleanup, C++ Bellman scaffold deduplication, result
  validators, CI/generated-artifact hygiene, `configure`/`cleanup` makefile
  handling, C++ formatting checks, architecture-path compatibility, exported
  data-table copy boundaries, Bayesian `flat`/bounded-uniform priors, Bellman
  and HMM interrupt checks, sparse-transition-model allocation diagnostics,
  scoped parallel plans, plot-test artifact cleanup, generated-doc policy
  notes, and canonical native-backend probing.
- Partial first passes: solver-object constructors are currently validators
  plus the top-level `new_ddcm()` path; SMM/GMM caching remains in R rather
  than a native simulator; parametric transition builders warn before dense
  tensor materialisation but do not yet expose a sparse triplet builder; native
  interrupt checks now cover Bellman/HMM paths but not every MPEC/Monte Carlo
  loop.
- Completed follow-up branches: large behavior-preserving file splits for the
  Bellman, HMM, SMM, Bayes, SBI, methods, and top-level `ddcm()` surfaces,
  plus a broad public/internal roxygen cleanup (`@noRd`, generated-man
  trimming, and removal of the earlier `dot-*` / `*_cpp` help clutter).
- Deferred follow-up branches: executable-example expansion and release
  metadata migration to `Authors@R` with a real maintainer address.  These are
  intentionally broader documentation/organization tasks and should be landed
  separately from the correctness/performance patch set.

### Outstanding action list

Verified against the current tree, the remaining open work is:

1. **Keep the split modules from regrowing** (former item 4, now mostly
   complete).

  The structural split pass is now in place: Bellman, HMM, SMM, Bayes, SBI,
  and S3 methods have companion internal/method files, and the top-level
  estimator is separated into `R/ddcm_api.R` and `R/ddcm_internal.R`.
  Remaining work here is maintenance rather than a new large-file campaign:
  keep new helper-heavy logic out of the public entrypoint files and extract
  again when a module starts mixing unrelated concerns.

2. **Finish solver-result constructors/validators across all fit classes**
  (item 11, partial).

  `.validate_solver_result()` / `.validate_ddcm_fit()` exist and
  `new_ddcm()` now uses them, but `nfxp_solve()`, `ccp_solve()`,
  `mpec_solve()`, `smm_solve()`, `gmm_solve()`, `ddcm_mixture()`, and
  `ddcm_game()` still assemble their result lists inline.

3. **Keep the public/internal documentation boundary tidy** (item 19,
   substantially completed).

  `@noRd` is now in use across the internal helper surface, and the generated
  help tree no longer exposes the earlier `man/dot-*.Rd` / `man/*_cpp.Rd`
  clutter.  The remaining work is incremental: ensure newly added helpers stay
  internal unless they are intentionally part of the supported API.

4. **Convert lightweight `\\dontrun{}` examples into executable ones**
  (item 23).

  The source and generated docs still contain many `\\dontrun{}` / `\\donttest{}`
  blocks.  The best next targets are constructors, validators, state-space
  helpers, transition helpers, `discretize()`, and `impute_panel()`.

5. **Migrate release metadata to `Authors@R` and a real maintainer address**
  (item 24).

  `DESCRIPTION` still uses legacy `Author` / `Maintainer` fields and still
  carries the placeholder maintainer email.

6. **Finish sparse/structure-aware parametric transition builders**
  (item 20, partial).

  `precompute_mnl_features()` now warns before dense tensor allocation, but
  the package still lacks a sparse triplet/local-support builder or a rowwise
  candidate-set API for large state spaces.

7. **Extend native interrupt checks beyond Bellman and HMM paths**
  (item 18, partial).

  `Rcpp::checkUserInterrupt()` is present in `src/bellman.cpp`,
  `src/bellman_accel.cpp`, and `src/hmm_filter.cpp`, but not in `src/mpec.cpp`
  or the Monte Carlo kernels in `src/emax.cpp`.

8. **Decide whether to move SMM/GMM forward simulation into C++**
  (item 8, partial).

  `P_cum` caching is now prepared once, but `.smm_forward_moments()` remains
  an R simulator and is still the next performance bottleneck for large
  `n_agents * n_periods` runs.

9. **Expose or parameterize the Stan Bellman iteration budget**
  (item 17, partial).

  Prior semantics were fixed, but `inst/stan/ddcm_infinite.stan` still
  hard-codes `for (iter in 1:500)` with no user control or high-`beta`
  diagnostic path.

10. **Complete slow-test tiering beyond benchmarks** (item 22, partial).

   Benchmarks are now gated behind `DDCM_RUN_BENCHMARKS`, but the broader
   split for slower recovery/integration tests is still not in place.

### Highest-impact fixes

1. **Fix the `stop_ddcm()` message API.**

   `R/utils.R` defines `stop_ddcm(msg, call = sys.call(-1L), ...)`, while many
   callers pass messages as multiple positional pieces, for example
  `stop_ddcm("A time variable ... ", "Specify it via ...")` in `R/ddcm_api.R` and
   similar calls throughout `R/`.  In base R that second string binds to
   `call`, not to `...`, so the displayed message can lose detail and the
   condition can carry a non-call `call` field.

   Recommended redesign: make `stop_ddcm()` paste message parts through `...`
   and require any call override to be named, for example
   `stop_ddcm <- function(..., call = sys.call(-1L), class = NULL)`.  Add tests
   for multi-part messages, call preservation, and custom condition fields.
   This is both a correctness fix and a best-practice improvement for package
   conditions.

2. **Consolidate transition-matrix conversion into one internal API.**

   There are currently two `.as_dense_P()` definitions with different
   semantics: `R/model_loglik.R` simply uses `lapply(unclass(P), as.matrix)`,
   while `R/utils.R` normalises rows and replaces zero rows with a uniform
   distribution.  Additional ad hoc dense conversions appear in
   `R/solver_smm.R`, `R/hmm.R`, `R/simulator.R`, `R/dgp_simulate.R`, and C++.

   Recommended redesign: replace the duplicates with a single transition
   conversion module, for example `.as_dense_P(P, normalize = TRUE,
   zero = c("uniform", "error", "keep"))`, plus helpers for sparse, dense,
   log-dense, cumulative, and stationary-policy forms.  Cache any derived
   forms on a small internal transition-cache object instead of rebuilding
   them inside objective functions.

3. **Extend the C++ prebuilt transition cache to every Bellman accelerator.**

   `R/solver_bellman.R` prebuilds an external pointer cache for the C++ VFI and
   Howard kernels, but the accelerated C++ paths in `src/bellman_accel.cpp`
   still rebuild `std::vector<sp_mat>` from the R `dgCMatrix` list at the top
   of each exported function.  Since `inner_algo = "auto"` routes medium and
   large problems to accelerators such as SQUAREM and Anderson, the default
   NFXP likelihood path can repeatedly pay sparse conversion cost.

   Recommended redesign: add cached/XPtr variants for the accelerator kernels
   or refactor them around an internal function that accepts
   `const std::vector<arma::sp_mat>&`.  The R dispatch layer should build the
   cache once per fixed transition object and reuse it across likelihood,
   Hessian, vcov, mixture, and Bayesian re-evaluations.

4. **Treat the large-module split pass as maintenance, not a fresh project.**

   The earlier regrown modules have now been split into smaller companions:
   `solver_bellman_*`, `hmm_*`, `solver_smm_*`, `bayes_*`, `sbi_*`,
   `methods_ddcm_*`, and `ddcm_api.R` / `ddcm_internal.R`.  The remaining risk
   is regression-by-regrowth rather than one more giant refactor.

   Recommended discipline:
   - keep one public entrypoint or S3 family per file;
   - land helper-heavy additions in companion `*_internal.R` or family-specific
     files;
   - when a public file starts mixing validation, dispatch, and object
     assembly again, extract locally with focused regression tests.

5. **Move the top-level `ddcm()` argument surface toward control objects.**

   `ddcm()` now exposes a very long signature covering optimisation,
   Bellman options, MPEC, SMM/GMM, MSL, HMM, joint transition models, and
   approximate value functions.  Internally, Bellman arguments are already
   coalesced into `bellman_opts()`, which is the right direction, but the
   public API still has to carry every option individually.

   Recommended redesign: introduce additive control constructors such as
   `ddcm_control()`, `mpec_control()`, `smm_control()`, `hmm_control()`, and
   `approx_vf_control()`, while keeping existing arguments as backward-
   compatible overrides for at least one release cycle.  This would reduce
   signature churn, centralise validation, and make new algorithms less likely
   to bloat the main entry point.

6. **Scope package RNG usage instead of mutating global state.**

   Many package functions call `set.seed()` directly (`R/solver_smm.R`,
   `R/simulator.R`, `R/dgp_simulate.R`, `R/sbi.R`, `R/bayes.R`,
   `R/approx_vf.R`, `R/equilibrium.R`, `R/errors.R`, and others), and C++
   code calls R's `set.seed()` from exported routines.  This makes exported
   functions reproducible, but it also mutates the user's global RNG stream.

   Recommended redesign: add one internal seeding helper that preserves and
   restores `.Random.seed`, or import/use `withr::with_seed()` consistently.
   Prefer `seed = NULL` as the "do not touch RNG" default for new APIs, and
   document a single parallel RNG policy (`future.seed = TRUE` or precomputed
   stream seeds).  In C++, avoid calling base `set.seed()` inside hot paths;
   seed from R before entering C++ and use `Rcpp::RNGScope` for draws.

### Performance-oriented refactors

7. **Add a prebuilt transition path for HMM likelihoods.**

   `hmm_loglik()` calls `hmm_panel_loglik_cpp()`, whose C++ implementation
   repeatedly converts every `dgCMatrix` transition to dense matrices inside
   `src/hmm_filter.cpp`.  During `nfxp_solve_hmm()` this happens inside the
   outer likelihood objective even though `P` is fixed for standard HMM NFXP.

   Recommended redesign: add an HMM transition cache with dense/log-dense
   representations and pass an external pointer or a small prepared object to
   the C++ forward, backward, Viterbi, and panel likelihood kernels.  This
   should be paired with the `R/hmm.R` split so the R and C++ APIs stay small.

8. **Refactor SMM/GMM simulation around cached cumulative transitions.**

   `.smm_forward_moments()` in `R/solver_smm.R` converts `P` to dense
   cumulative rows on every objective call and resets the RNG each time.  For
   SMM, the transition object is usually fixed over the optimisation problem,
   so this conversion belongs outside the objective closure.

   Recommended redesign: prepare `ccp_cum` and `P_cum` once where possible,
   pass prepared objects into the simulation loop, and consider moving the
   state/action forward simulation to C++ for large `n_agents * n_periods`.
   Also revisit `hac_weight()`: its current `match(t_vec - l, t_vec)` lag
   matching is not grouped by agent id, so panel datasets with repeated time
   values can accidentally form cross-unit lag pairs.  Add an `id_var` option
   or explicitly restrict HAC weighting to a single time series.

9. **Make approximate value-function interpolation explicit and scalable.**

   In `R/approx_vf.R`, the 1-D `"linear"` path uses `stats::approx()`, but the
   multi-dimensional fallback is nearest-neighbour search implemented with
   per-row `apply()` and repeated dense distance matrices.  That is both slower
   than necessary and semantically surprising for a method named `"linear"`.

   Recommended redesign: rename/document the multi-D fallback as nearest
   neighbour, add an optional faster neighbour backend or block-vectorised
   distance computation, and keep interpolation semantics explicit.  In the
   neural-network trainer, compute `scale(features)` once and store the center
   and scale from that object instead of recalculating it multiple times.

10. **Deduplicate C++ Bellman accelerator scaffolding.**

    `src/bellman_accel.cpp` repeats the same exported-function prologue in
    every accelerator: unpack dimensions, convert transitions, view utility,
    initialise `V`, allocate `EV`, loop, warn, and return.  This repetition
    makes it easy for kernels to drift in convergence reporting and cache use.

    Recommended redesign: introduce shared C++ preparation/finalisation
    helpers or lightweight kernel wrappers so each accelerator only supplies
    its iteration rule.  This will make the transition-cache work above much
    easier and reduce bugs in future algorithms.

### Maintainability and package-hygiene refactors

11. **Introduce constructors/validators for solver result objects.**

    Many solvers return hand-built S3 lists with overlapping fields (`theta`,
    `ccp`, `V`, `logLik`, `converged`, `optim`, `P`, `opts`, etc.).  As the
    result classes multiply (`ddcm`, `ddcm_mixture`, `ddcm_bayes`,
    `ddcm_sbi`, `ddcm_game`), small field-name or class-order drift becomes
    hard to catch.

    Recommended redesign: add internal constructors such as `.new_ddcm_fit()`,
    `.new_solver_result()`, and `.validate_ddcm_fit()`.  Keep them dependency-
    free, but make them responsible for class order, required fields, and
    common metadata.  Use them in tests to check stable object shape.

12. **Tighten CI triggers and generated-artifact hygiene.**

    `R-CMD-check.yaml` and `test-coverage.yaml` currently trigger on
    `DESCRIPTION` changes only, while most package risk lives in `R/`, `src/`,
    `tests/`, `configure`, and vignettes.  The worktree also contains generated
    coverage artifacts such as `src/*.gcda` and `src/*.gcno`, but `.gitignore`
    only ignores `src/*.o` and `src/*.so`.

    Recommended redesign: run at least a lightweight test/check job on changes
    to `R/**`, `src/**`, `tests/**`, `DESCRIPTION`, `NAMESPACE`, `configure`,
    and workflow files; keep the full OS matrix for scheduled, release, or
    dependency-change runs if runtime is a concern.  Add ignores/cleanup for
    `src/*.gcda`, `src/*.gcno`, `*.gcov`, `*.profraw`, and `*.profdata`.

13. **Avoid source-tree mutation from `configure`.**

    `configure` rewrites tracked `src/Makevars` depending on
    `--without-rcpp`, and there is no `cleanup` script.  That can leave a
    developer checkout dirty after local installs and makes pure-R builds look
    like source edits.

    Recommended redesign: move generated makefile content behind
    `src/Makevars.in`/`configure` plus `cleanup`, or otherwise ensure local
    install modes do not permanently rewrite tracked files.  Add a small check
    in developer docs for restoring build artifacts.

14. **Add C++ formatting/linting coverage.**

    `.lintr` excludes `src/`, so R linting never sees the C++ code and there is
    no replacement formatter/checker.  As C++ grows into the core performance
    layer, style drift will make the kernels harder to review.

    Recommended redesign: add a minimal `.clang-format` or documented C++
    style, then run `clang-format --dry-run` or an equivalent check in CI for
    `src/**`.  Keep generated `RcppExports.*` exempt from manual style review.

15. **Normalize the architecture-document path.**

    The current file is named `dev/arcitecture.md`.  Keep it for compatibility
    with existing references, but add either a correctly spelled
    `dev/architecture.md` redirect note or rename it with a follow-up link from
    older docs.  This is low impact, but it reduces future discovery friction.

### Second-pass additions

16. **Make exported data-table boundaries copy-safe.**

    `check_data()` returns `data.table::as.data.table(data)` without copying.
    For `data.table` inputs, downstream by-reference operations can mutate the
    caller's object.  Examples include `discretize()` adding `*_bin` columns,
    `impute_panel()` coercing and keying the time column, `predict.ddcm()`
    re-discretising `newdata`, and `ddcm_game()` adding per-agent state-id
    columns.

    Recommended redesign: distinguish validation from coercion.  Add an
    internal `.as_dt_copy()` for exported user-data entry points, use
    `data.table::copy()` before any `:=`, `set*()`, or keyed join side effect,
    and document any intentionally in-place helper explicitly.  Add regression
    tests that a caller's input `data.table` is unchanged after `ddcm()`,
    `predict()`, `discretize()`, `impute_panel()`, and game estimation.

17. **Harden Bayesian prior semantics and Stan Bellman control.**

    `make_prior("x", "uniform")` defaults to `lower = -Inf, upper = Inf`.
    In the IJC sampler, that yields `-log(Inf) = -Inf`, so the prior is
    impossible everywhere.  In the Stan model, `prior_lower` and `prior_upper`
    are passed but marked unused, and `prior_type == 4` contributes no target
    term, so bounded uniform priors are ignored.  The Stan model also hard-codes
    500 Bellman iterations and comments that this guarantees machine precision
    for all `beta < 1`, which is not true for high discount factors.

    Recommended redesign: require finite bounds for `"uniform"` priors or add a
    distinct `"flat"` prior for improper use.  Enforce bounded uniforms in both
    samplers, either with Stan parameter constraints or explicit
    `target += uniform_lpdf(...)` / rejection logic.  Expose or document the
    Stan Bellman iteration count, add a high-`beta` diagnostic, and test that
    IJC and HMC interpret the same prior specification identically.

18. **Add interrupt checks to long-running native loops.**

    The C++ Bellman, HMM, MPEC, and Monte Carlo kernels contain potentially
    long loops over states, iterations, agents, and simulation draws, but there
    are no `Rcpp::checkUserInterrupt()` calls.  For large state spaces or
    non-convergent settings, users may have to wait for a full native call to
    return before an interrupt is honoured.

    Recommended redesign: add periodic interrupt checks outside OpenMP regions,
    for example once every few Bellman iterations or between panel-agent
    batches.  Keep checks out of tight inner loops and guarded away from worker
    threads.  Add one smoke test around an interruptible long-running path if
    feasible, or at least a native-code review checklist item.

19. **Audit the exported and documented API surface.**

    `NAMESPACE` exports a broad set of modelling, solver, diagnostic, and
    constructor functions, while many unexported helpers and C++ wrappers still
    generate `man/*.Rd` pages because they use `@keywords internal` rather than
    `@noRd`.  The result is a larger public-looking surface than the package
    likely intends, including `man/dot-*.Rd` and many `*_cpp.Rd` pages.

    Recommended redesign: classify functions as stable public API,
    experimental API, or internal implementation.  Use `@noRd` for internals,
    group pkgdown reference topics deliberately, and add lifecycle notes for
    lower-level solver entry points that are exported for advanced users.  If
    any exports are accidental, deprecate rather than abruptly removing them.

20. **Make parametric transition builders sparse- and structure-aware.**

    `precompute_mnl_features()` materialises a dense
    `K x S x S x p` tensor, and `.mnl_build_P()` builds dense `S x S` matrices
    before converting them to sparse matrices on every gamma evaluation.  This
    is manageable for toy state spaces but scales quadratically in `S` even
    when the true transition support is local or sparse.

    Recommended redesign: support sparse/local transition feature providers,
    row-wise candidate sets, or a C++ softmax builder that works directly on
    compact triplet data.  Cache action-state feature blocks only when their
    memory footprint is below a threshold, and expose diagnostics that warn
    when a joint transition model will allocate `O(K * S^2 * p)` memory.

21. **Provide scoped parallelism helpers for global execution state.**

    `ddcm_parallel_plan()` intentionally mutates process-wide state:
    `options("ddcm.workers" = workers)`, OpenMP thread counts, and
    `future::plan()`.  That is useful interactively, but packages and scripts
    benefit from a scoped form that restores the previous plan and options.

    Recommended redesign: keep `ddcm_parallel_plan()` for interactive use, but
    add `with_ddcm_parallel_plan(workers, expr, r_plan = TRUE)` or an internal
    save/restore helper.  Use the scoped helper in tests and examples so future
    plans, OpenMP settings, and `ddcm.workers` do not leak between test files.

22. **Clean up plot-test artifacts and slow-test tiers.**

    The worktree contains `tests/testthat/Rplots.pdf`, and one visible source
    is a plot test that calls `plot(fit, type = "trace")` without first opening
    a temporary or null graphics device.  The test suite also mixes unit tests,
    optional-runtime tests, speed benchmarks, and slower estimator recovery
    checks in the same `tests/testthat` tree.

    Recommended redesign: centralise plot tests behind a helper that always
    opens `pdf(tempfile())` or `pdf(NULL)` / `nullfile()` and closes it with
    `on.exit()`.  Add `Rplots.pdf` to ignores as a backstop.  Split benchmark
    and estimator-recovery checks behind environment variables such as
    `DDCM_RUN_SLOW_TESTS` or `DDCM_RUN_BENCHMARKS`, while keeping narrow unit
    coverage always on.

23. **Use executable examples where possible.**

    Many exported functions have examples wrapped in `\dontrun{}`.  That keeps
    checks fast, but it also means a large part of the documented user surface
    is not exercised by `R CMD check`.  Some examples are necessarily expensive,
    yet constructors, validators, and tiny solver examples can usually run in
    milliseconds.

    Recommended redesign: keep heavyweight estimation examples in vignettes,
    but give exported constructors and helpers at least one tiny executable
    example.  Prefer `\donttest{}` only when runtime is the concern, and use
    small in-memory examples for `check_*`, `new_*`, `make_*`, and summary-stat
    functions.  This improves documentation confidence without bloating CI.

24. **Clarify release metadata and generated-document policy.**

    `DESCRIPTION` uses legacy `Author`/`Maintainer` fields and a placeholder
    maintainer email.  The repository also has generated `doc/` and `docs/`
    trees present, while `.gitignore` and `.Rbuildignore` treat generated docs
    differently, and the pkgdown workflow is manually disabled.

    Recommended redesign: move to `Authors@R` with a real maintainer address
    before any CRAN-like release, decide whether generated pkgdown output lives
    in the source branch or only in `gh-pages`, and document that policy in
    `dev/cicd-and-release.md`.  Align `.gitignore`, `.Rbuildignore`, and
    pkgdown workflow triggers with that decision.

25. **Tighten compiled-backend availability checks.**

    `.ddcm_rcpp_loaded()` first probes `bellman_iterate_cpp`, even though the
    registered native symbol is `_ddcm_bellman_iterate_cpp`; the fallback works
    in the current local install, but the canonical check should use the
    registered C symbol directly.  Pure-R builds, installed builds, and
    `pkgload::load_all()` each exercise a slightly different loading path.

    Recommended redesign: probe `_ddcm_bellman_iterate_cpp` with
    `PACKAGE = "ddcm"` first, then use a clearly named fallback for `load_all()`.
    Add tests for `.resolve_engine("auto")` and `.resolve_engine("cpp")` under
    compiled, pure-R, and simulated-missing-native-symbol conditions.

### Suggested sequencing

1. Fix `stop_ddcm()` and add tests.  This is the highest confidence
   correctness issue.
2. Fix Bayesian prior semantics, especially uniform priors across IJC and HMC.
3. Make exported data boundaries copy-safe so user-owned `data.table`s are not
   mutated accidentally.
4. Consolidate transition conversion and cache APIs, then extend C++/HMM/SMM
   call sites to use them.
5. Split the large files along the new cache/control boundaries.
6. Introduce public control objects with backwards-compatible argument mapping.
7. Tighten RNG, CI, generated artifacts, interruptibility, documentation
   surface, and C++ formatting as package-hygiene work that can proceed in
   parallel with the larger redesigns.

---

## Runtime architecture map: classes, methods, dispatch, and engines

This package is mostly an S3-list architecture.  There are no formal S4/R6
model classes in the modelling layer; reuse happens through composition,
shared helper closures, and a few S3 class vectors.  The most important design
choice is that `ddcm()` creates a top-level `"ddcm"` object that copies common
fields out of an inner solver result rather than inheriting from that solver
class.

### Class hierarchy and reuse

```
ddcm()
  -> new_ddcm() class "ddcm"
      contains $inner:
        "ddcm_nfxp" from nfxp_solve(), nfxp_solve_joint(), nfxp_solve_hmm()
        "ddcm_ccp"  from ccp_solve()
        "ddcm_mpec" from mpec_solve()
        "ddcm_smm"  from smm_solve()
        "ddcm_gmm"  from gmm_solve()
      also duplicates key inner fields at the top level:
        theta, loglik, converged, V, ccp, gamma, belief_states, P

ddcm_mixture()
  -> class "ddcm_mixture"
      standalone mixture fit, not a subclass of "ddcm"
      reuses .solve_model() and indiv_loglik() per latent type

ddcm_bayes()
  -> class "ddcm_bayes"
      posterior object
      as.ddcm.ddcm_bayes() -> class c("ddcm_nfxp", "ddcm")

ddcm_sbi()
  -> class "ddcm_sbi"
      amortised posterior object
      sbi_predict() -> class c("ddcm_sbi_samples", "matrix")

ddcm_game()
  -> class "ddcm_game"
      contains a "ddcm_game_spec", per-agent "ddcm_space" objects,
      per-agent "ddcm_transitions", theta lists, and CCP lists

new_dgp()
  -> class "ddcm_dgp"
      solve_dgp() mutates-by-return with V, ccp, stationary_dist, solved = TRUE
      simulate_dgp() -> class c("ddcm_dgp_sim", "data.table", "data.frame")

new_mixture_dgp()
  -> class c("ddcm_mixture_dgp", "ddcm_dgp")
      true S3 inheritance: solve_dgp() and simulate_dgp() first check the
      mixture class, then fall back to the regular "ddcm_dgp" path
```

Support classes are small typed containers:

| Class | Constructor / producer | Role |
|---|---|---|
| `"bellman_opts"` | `bellman_opts()` | Single object for Bellman tolerance, engine, algorithm, and tuning parameters. |
| `"ddcm_space"` | `build_state_space()`, `build_joint_state_space()` | Maps data rows or joint game states to integer state ids. |
| `"ddcm_transitions"` | `estimate_transitions()`, `.coerce_transitions()` | Named list of sparse action-specific transition matrices plus `n_states`, `n_actions`, `action_levels`. |
| `"ddcm_transition_model"` | `new_transition_model()` | Parametric transition spec for joint utility/transition estimation. |
| `"ddcm_error_dist"` | `make_error_dist()` | Error-distribution dispatch spec consumed by `emax_fn()` and `ccp_fn()`. |
| `"ddcm_hmm_obs"` | `new_hmm_obs()` | HMM emission model spec. |
| `"ddcm_hmm_filter"` / `"ddcm_hmm_smoother"` | `hmm_filter()`, `hmm_smoother()` | HMM posterior belief outputs. |
| `"ddcm_vf_approx"` | `make_vf_approximator()` | Approximate value-function backend state. |
| `"ddcm_game_spec"` | `new_game()` | Dynamic-game structural primitives. |
| `"ddcm_prior"` | `make_prior()` | Bayesian prior spec. |
| `"ddcm_em_types"` | EM type helper constructors | Finite-mixture type metadata. |
| `"ddcm_type_selection"` | `select_n_types()` | Mixture model-selection output. |
| `"ddcm_mc_study"` | `monte_carlo_study()` | Repeated DGP simulation/estimation output. |
| `"ddcm_sim"` | `simulate.ddcm()` | Simulation from fitted `ddcm` object, also a `data.table`. |
| `"ddcm_error"` | `stop_ddcm()` | Package condition class, also `error` and `condition`. |

### S3 method surface

The main `"ddcm"` wrapper owns the broad user-facing method surface:
`print()`, `summary()`, `coef()`, `logLik()`, `predict()`, `simulate()`,
`vcov()`, `nobs()`, `residuals()`, `plot()`, `value_function()`,
`policy_function()`, `update()`, and `as_dgp()`.

Raw solver objects have thinner method sets:

| Class | Methods |
|---|---|
| `"ddcm_nfxp"` | `print`, `coef`, `logLik` |
| `"ddcm_ccp"` | `print`, `coef`, `logLik`, `vcov`, `summary` |
| `"ddcm_mpec"` | `print`, `coef`, `logLik` |
| `"ddcm_smm"` | `print`, `coef`, `logLik` errors intentionally because SMM has no likelihood |
| `"ddcm_gmm"` | `print`, `coef`, `logLik` errors intentionally because GMM has no likelihood |
| `"ddcm_mixture"` | `print`, `summary`, `coef`, `logLik`, `vcov`, `predict`, `nobs`, `em_diagnostics`, `as_dgp` |
| `"ddcm_bayes"` | `print`, `summary`, `coef`, `vcov`, `plot`, `as.ddcm` |
| `"ddcm_sbi"` | `print`, `summary`, `coef`, `vcov`, `plot`; samples have `print.ddcm_sbi_samples` |
| `"ddcm_game"` | `print`, `summary`, `coef`, `logLik`, `plot` |
| `"ddcm_dgp"` | `print`, `summary`; `solve_dgp()`, `simulate_dgp()`, and `perturb_dgp()` use explicit `inherits()` checks rather than S3 generics |
| `"ddcm_dgp_sim"` / `"ddcm_sim"` | `print`, `summary`, `plot` for DGP sims; fitted-model sims print as data tables |
| HMM classes | `print` for obs/filter/smoother, `summary` for filter/smoother |
| Config/support classes | mostly `print` only |

The method split is mostly coherent: user-facing fits go through `"ddcm"`;
advanced solver outputs remain usable but are not full modelling objects.
The one surprising case is `as.ddcm.ddcm_bayes()`, which returns
`c("ddcm_nfxp", "ddcm")`; because `"ddcm_nfxp"` comes first, base generics
such as `print()` and `logLik()` will prefer the raw NFXP methods unless the
caller explicitly reorders class or dispatches to `"ddcm"`.

### Main estimator dispatch

The top-level single-agent path is:

```
ddcm()
  -> check_data(), parse_ddcm_formula(), check_discount(), check_algorithm()
  -> bellman_opts()
  -> optional discretize()
  -> build_state_space()
  -> estimate_transitions()
  -> make_util_fn()
  -> ddcm_dispatch()
      algorithm = "auto":
        n_states <= ccp_threshold -> "nfxp"
        n_states >  ccp_threshold -> "ccp"
      explicit algorithm:
        "nfxp", "ccp", "mpec", "smm", "gmm", "msl" are passed through
  -> horizon switch:
      infinite -> ddcm_solve_infinite()
      finite   -> ddcm_solve_finite()
  -> new_ddcm()
```

`ddcm_solve_infinite()` performs the second dispatch:

```
algorithm in c("nfxp", "msl")
  if transition_model is present and algorithm == "nfxp":
    nfxp_solve_joint()
  else if obs_model is present and algorithm == "nfxp":
    nfxp_solve_hmm()
  else:
    nfxp_solve(error_sep = FALSE when algorithm == "msl")

algorithm == "ccp"
  ccp_solve()

algorithm == "mpec"
  mpec_solve()

algorithm == "smm"
  smm_solve()

algorithm == "gmm"
  gmm_solve()
```

Finite horizon does not use the infinite-horizon solver classes.  It calls
`ddcm_solve_finite()`, which minimises an NLL with `nlminb()` and calls
`bellman_finite()` inside the objective.  `ddcm()` then stores
`algorithm = "nfxp_finite"` on the outer `"ddcm"` object.

Additional top-level entry points are wrappers rather than subclasses:

| Entry point | Dispatch model |
|---|---|
| `ddcm_hmm()` | Validates `ddcm_hmm_obs`, then calls `ddcm(..., algorithm = "nfxp", obs_model = ...)`. |
| `ddcm_mixture()` | Builds its own state/transition objects, then dispatches between MLE and EM; both reuse `.solve_model()` per type. |
| `ddcm_bayes()` | Warm-starts with NFXP, then runs IJC or HMC; `as.ddcm()` converts posterior mean back to a `ddcm`-like fit. |
| `ddcm_sbi()` | Simulate/train/predict workflow independent of `ddcm()` fit objects. |
| `ddcm_game()` | Builds per-agent spaces/transitions, then dispatches to `npl_game()` or `bbl_estimate()`. |
| `solve_dgp()` / `simulate_dgp()` | Explicit `inherits()` dispatch for `"ddcm_mixture_dgp"` before regular `"ddcm_dgp"`. |

### Bellman, error, and likelihood abstractions

The Bellman layer is the central abstraction:

```
bellman_operator(util, P, beta, opts / individual args)
  -> unpack opts
  -> .resolve_engine(engine)
  -> check error_dist and error_sep
  -> non-separable path:
       .bellman_nonsep_r()
  -> non-EV1 separable path:
       force engine = "r"; EV1-only algorithms fall back to VFI
  -> inner_algo = "auto":
       EV1:    S <= 50 -> howard, S <= 500 -> squarem, else anderson
       nonEV1: S <= 500 -> squarem, else anderson
  -> route inner_algo:
       howard -> howard_iterate_cpp() or .bellman_howard_r()
       accelerators -> *_iterate_cpp() or bellman_*_r()
       vfi -> bellman_iterate_cpp() or pure-R loop
```

`nfxp_solve()`, `nfxp_solve_joint()`, `nfxp_solve_hmm()`, mixture likelihoods,
and `vcov.ddcm()` use `.solve_model()` or `.bellman_operator_prebuilt()` to
express the common `theta -> util -> Bellman -> CCP -> loglik` pipeline.
The prebuilt C++ transition cache currently accelerates only VFI and Howard:
`pack_transitions_cpp()` builds an external pointer, then
`bellman_prebuilt_cpp()` or `howard_prebuilt_cpp()` consume it.  Accelerator
kernels still receive `P_list` and parse transitions internally.

The error-distribution abstraction is:

```
emax_fn(v, error_dist)
  ev1    -> emax_logsum()
  normal -> .emax_normal() -> emax_normal_cpp() if available, else R
  gev    -> .emax_gev()
  nonsep -> .emax_nonsep() -> emax_mc_cpp() when applicable, else R
  custom -> error_dist$emax_fn()

ccp_fn(v, error_dist)
  ev1    -> .ccp_ev1()
  normal -> .ccp_normal() -> ccp_normal_cpp() if available, else R
  gev    -> .ccp_gev()
  nonsep -> .ccp_nonsep()
  custom -> error_dist$ccp_fn()
```

Likelihood extraction is shared in `.obs_loglik()` for R and in
`ddcm_loglik_cpp()` for C++.  Higher-level likelihoods still own their own
objective closures because they differ in what is held fixed: NFXP solves
Bellman every call, CCP fixes an empirical/iterated policy, MPEC treats `V` as
a decision variable, HMM runs a forward algorithm, and mixtures aggregate
individual likelihoods across latent types.

### When C++ vs R is called

`engine` is resolved once per call boundary by `.resolve_engine()`:
`"auto"` uses C++ when `.ddcm_rcpp_loaded()` is true, `"r"` forces R, and
`"cpp"` falls back to R with a message when native symbols are unavailable.

| Component | C++ path | R path / forced fallback |
|---|---|---|
| Infinite Bellman VFI | `bellman_iterate_cpp()` or cached `bellman_prebuilt_cpp()` | Pure loop in `bellman_operator()` |
| Howard PI | `howard_iterate_cpp()` or cached `howard_prebuilt_cpp()` | `.bellman_howard_r()` |
| Bellman accelerators | `aitken_iterate_cpp()`, `steffensen_iterate_cpp()`, `squarem_iterate_cpp()`, `anderson_iterate_cpp()`, `epsilon_iterate_cpp()`, `newton_mpi_iterate_cpp()`, `sor_iterate_cpp()`, `randomized_iterate_cpp()`, `multigrid_iterate_cpp()`, `concave_monotone_iterate_cpp()` | Matching `bellman_*_r()` functions |
| Non-EV1 Bellman | No C++ Bellman support; C++ kernels encode EV1 log-sum | R via `emax_fn()` / `ccp_fn()`; EV1-only algorithms may downgrade to VFI |
| Non-separable Bellman | No C++ fixed-point wrapper | `.bellman_nonsep_r()`; `emax_mc_cpp()` may accelerate the row-wise MC Emax |
| Finite horizon | `bellman_finite()` calls one-step `bellman_iterate_cpp()` per period for EV1 | R backward induction for non-EV1 or `engine = "r"` |
| NFXP likelihood | `ddcm_loglik_cpp()` for EV1/separable choice likelihood; C++ Bellman if selected | `.obs_loglik()` and R Bellman |
| CCP/NPL likelihood | `ddcm_loglik_cpp()` for pseudo-likelihood extraction only | Policy value and CCP updates are R (`ccp_policy_value()`, `Matrix::solve()`) |
| MPEC | `mpec_bellman_residual_cpp()`, `mpec_loglik_grad_V_cpp()`, `ddcm_loglik_cpp()` | Dense/R residual, softmax, and gradient loops |
| HMM filtering | `hmm_forward_cpp()`, `hmm_backward_cpp()`, `hmm_smooth_cpp()`, `hmm_viterbi_cpp()`, `hmm_panel_loglik_cpp()` when emission is not custom | `.hmm_*_r()` for pure-R builds or custom emissions |
| Emax / CCP for normal errors | `emax_normal_cpp()`, `ccp_normal_cpp()` | Monte Carlo R loops |
| DGP simulation, SMM/GMM moments, games | Mostly R | They may call Bellman, which can itself use C++ |
| OpenMP controls | `omp_set_threads()`, `omp_get_threads()` | No R equivalent beyond options/future plans |

### Overlap and improvement opportunities

1. **Fit-object construction is repeated and implicit.**  The inner solvers
   return hand-built lists with overlapping fields (`theta`, `loglik`, `V`,
   `ccp`, `converged`, `optimizer`, `bellman`, caches), and `new_ddcm()` then
   copies a subset upward.  Add small constructors/validators for solver
   outputs and for the top-level `"ddcm"` object so class order, required
   fields, and optional extension fields are checked in one place.

2. **Class reuse is mostly composition, but one class vector is surprising.**
   `ddcm_mixture_dgp` cleanly inherits from `ddcm_dgp`.  By contrast,
   `as.ddcm.ddcm_bayes()` returns `c("ddcm_nfxp", "ddcm")`, so raw NFXP
   methods can mask richer `ddcm` methods.  Prefer either `"ddcm"` first or a
   dedicated `"ddcm_from_bayes"` wrapper with documented method behaviour.

3. **Transition conversion has duplicated definitions and semantics.**
   `.as_dense_P()` is defined in both `R/model_loglik.R` and `R/utils.R`; one
   simply coerces to matrices, the other row-normalises and fills zero rows.
   Many other call sites repeat dense/cumulative/log conversion locally.
   Consolidate this behind one transition-preparation module with explicit
   policies for normalisation and zero rows.

4. **Bellman acceleration has parallel R and C++ scaffolding.**  Every
   accelerator repeats setup, iteration counters, convergence warnings, final
   EV/CCP packaging, and algorithm-specific extras in both languages.  A
   shared R dispatch table plus C++ preparation/finalisation wrappers would
   reduce drift and make it easier to extend cached-transition support beyond
   VFI/Howard.

5. **The C++ transition cache is only partially used.**  NFXP and HMM can pay
   repeated sparse parsing costs in accelerator and HMM kernels.  Generalise
   the cache API so all Bellman C++ kernels and HMM forward/backward kernels
   can consume prepared sparse or dense transition bundles.

6. **Likelihood objective closures still overlap.**  `.solve_model()` and
   `.obs_loglik()` removed a lot of duplication, but NFXP, joint NFXP, HMM,
   mixture MLE/EM, finite horizon, CCP, MPEC, and vcov still each assemble
   slightly different NLL closures.  Introduce a small immutable
   `model_context`/`likelihood_context` object containing `S`, `K`, observed
   indices, transition pairs, `P`, `opts`, `util_fn`, and backend caches, then
   build objective functions from composable pieces.

7. **Logit math is implemented in several local dialects.**  `.softmax_rows()`,
   `.mpec_softmax()`, `.logit_ccp()`, `emax_logsum()`, MPEC residual logic,
   game best responses, and several inline row-max/row-sum blocks duplicate
   EV1 Emax and softmax calculations.  Keep one R helper family and one C++
   helper family as the only implementations, then route all callers through
   them.

8. **Simulation logic is repeated.**  `simulate.ddcm()`, `simulate_dgp()`,
   `.simulate_mixture_dgp()`, and `.smm_forward_moments()` all prepare dense
   transition rows and draw actions/states with similar inverse-CDF logic.
   A shared simulation backend could centralise RNG policy, transition
   preparation, and zero-row handling, with optional C++ acceleration for SMM.

9. **Dispatch is distributed across several layers.**  `ddcm_dispatch()`,
   `ddcm_solve_infinite()`, `bellman_operator()`, `emax_fn()`, `ccp_fn()`,
   HMM engine checks, and game dispatch are all individually clear, but the
   total path is hard to inspect.  A small developer-facing dispatch registry
   or set of tables would make new algorithms less likely to miss method,
   engine, documentation, and test hooks.

10. **Compiled-backend checks are central but fragile.**  Most C++ decisions
    depend on `.resolve_engine()` and `.ddcm_rcpp_loaded()`.  Tightening the
    native symbol probe, then testing installed, pure-R, and `load_all()` modes
    would protect every backend choice at once.

The practical refactor target is not to make everything inherit from
`"ddcm"`.  The cleaner direction is to keep the S3-list style but make object
construction, transition preparation, likelihood contexts, and backend routing
explicit modules with small, validated interfaces.

---

## Refactoring Phases R0a–R0j — **ALL RESOLVED ✅ (v0.13.0)**

All ten structural issues accumulated during Extensions 1–6b have been
addressed in the v0.13.0 housekeeping release.  The refactoring phases
R0a–R0j are **complete**.  Extensions 7–10 (approximate VF, Bayes, SBI,
and dynamic games) are now shipped on `main`.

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

**Fix (R0f):** Created `src/ddcm_internal.h` shared header and
`src/ddcm_internal.cpp`; split `bellman.cpp` into core + `bellman_accel.cpp`;
moved pragmas to `Makevars`.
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
