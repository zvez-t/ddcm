# ddcm <img src="figure/logo.png" align="right" height="139" alt="" />

> Solvers for Dynamic Discrete Choice Models in R

<!-- badges: start -->
[![R-CMD-check](https://github.com/zvez-t/ddcm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zvez-t/ddcm/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
<!-- badges: end -->

`ddcm` is an R package that provides a unified, formula-driven interface for
estimating **single-agent dynamic discrete choice (DDC)** models. It covers
the full estimation pipeline — state-space construction, empirical transition
estimation, Bellman-equation solution, and maximum-likelihood parameter
recovery — with smart algorithm dispatch and built-in post-estimation methods.

---

## Features

| Feature | Details |
|---|---|
| **Formula interface** | `choice ~ sv1 + sv2 \| time_var` — familiar R syntax |
| **Automatic algorithm selection** | Switches between NFXP and CCP based on state-space cardinality |
| **NFXP** | Rust (1987) Nested Fixed Point — exact solution, best for small/medium state spaces |
| **CCP / NPL** | Hotz & Miller (1993) / Aguirregabiria & Mira (2002) — avoids inner loop, scales to large state spaces |
| **Finite horizon** | Backward induction over a user-specified number of periods |
| **Infinite horizon** | Contraction-mapping value function iteration |
| **On-the-fly discretisation** | Continuous state variables binned via quantile or explicit cutpoints |
| **Sparse transitions** | `dgCMatrix` transition matrices via `Matrix` — memory-efficient for large grids |
| **S3 methods** | `print`, `summary`, `coef`, `logLik`, `predict`, `simulate`, `vcov`, `nobs`, `residuals`, `plot`, `update` |
| **Domain methods** | `value_function()`, `policy_function()` for extracting model objects |
| **C++/Rcpp engine** | Bellman VFI and log-likelihood in C++ (Rcpp + RcppArmadillo) with automatic pure-R fallback |
| **Computation engine control** | `engine = "auto"/"cpp"/"r"` and `inner_algo = "vfi"/"howard"` on every solver |
| **High-performance internals** | `data.table` throughout; sparse transitions via `Matrix`; BLAS/LAPACK linear algebra |
| **361 unit tests** | Full `testthat` suite covering all layers, including C++ equivalence and Howard's PI tests |

---

## Installation

### Standard (recommended)

Requires a C++ compiler — g++/clang++ on Linux/macOS, or
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows. The
build compiles the Rcpp/RcppArmadillo engine automatically.

```r
# install.packages("remotes")
remotes::install_github("zvez-t/ddcm")
```

### Pure-R build (no compiler required)

If you do not have a C++ compiler, or simply want to skip native compilation,
pass `--without-rcpp` via `configure.args`. All functionality is identical;
computations fall back to pure-R implementations automatically.

```r
remotes::install_github("zvez-t/ddcm", configure.args = "--without-rcpp")
```

### Local source install

```r
# Standard
R CMD INSTALL /path/to/ddcm

# Pure-R opt-out
R CMD INSTALL --configure-args="--without-rcpp" /path/to/ddcm
```

---

## Quick start

The example below replicates Rust's (1987) bus engine replacement problem using
the `bus_raw` dataset bundled with the package.

```r
library(ddcm)
library(data.table)

data(bus_raw)
dt <- as.data.table(bus_raw)

# ── 1. Define the flow utility ─────────────────────────────────────────────
# theta[1] = per-unit mileage cost (< 0)
# theta[2] = one-time engine replacement cost (< 0)
util_bus <- function(theta, S, K) {
  miles <- S[, miles_bin]
  matrix(
    c(theta[1] * miles,            # action 0: keep operating
      theta[1] * 1 + theta[2]),    # action 1: replace (odometer resets)
    nrow = length(miles), ncol = K
  )
}

# ── 2. Fit with NFXP ───────────────────────────────────────────────────────
fit <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = 10L),   # discretise mileage into 10 quantile bins
  lower      = c(-Inf, -Inf),
  upper      = c(0, 0)
)

summary(fit)
#> Dynamic Discrete Choice Model
#> Algorithm : NFXP  |  Horizon: infinite  |  Beta: 0.9000
#> States: 10  |  N obs: 8169  |  Converged: TRUE
#>
#>        Estimate Std. Error z value Pr(>|z|)
#> cost  -0.07896    0.00821  -9.617   <2e-16 ***
#> RC    -9.21053    0.41302 -22.300   <2e-16 ***
```

---

## Algorithms

### NFXP — Nested Fixed Point

Solves the Bellman equation to convergence *inside* each likelihood evaluation.
Exact but computationally expensive for large state spaces.

$$V(x) = \log \sum_{a} \exp\!\bigl[u(x, a;\,\theta) + \beta \sum_{x'} P(x'|x,a)\,V(x')\bigr]$$

### CCP / NPL — Conditional Choice Probabilities

Substitutes empirically-estimated choice probabilities into a linear system to
recover the value function without solving the Bellman equation. The Nested
Pseudo-Likelihood (NPL) iteration refines the CCP estimates:

$$\tilde{V}(x; \hat{P}) = \bigl(I - \beta \hat{P}_0\bigr)^{-1}\bigl[u_0 + \beta \hat{P}_0 e_{\max}(\hat{P})\bigr]$$

Use `algorithm = "ccp"` with `npl_iter` to control the number of refinement
passes.

### Automatic dispatch

The default `algorithm = "auto"` compares the number of states against
`ccp_threshold` (default 500) and selects the faster method automatically.

---

## Computation Engine

All solvers expose two additional arguments that control the underlying
computation:

| Argument | Values | Default | Effect |
|---|---|---|---|
| `engine` | `"auto"` / `"cpp"` / `"r"` | `"auto"` | Select C++ or pure-R backend |
| `inner_algo` | `"vfi"` / `"howard"` | `"vfi"` | Bellman iteration vs. Howard's policy iteration |

### `engine`

- **`"auto"`** — uses C++ when the package was compiled with Rcpp; silently
  falls back to pure R otherwise. *(Recommended default.)*
- **`"cpp"`** — requires C++ engine; prints a message and falls back to R if
  unavailable.
- **`"r"`** — always uses the pure-R implementation, regardless of whether C++
  is compiled.

```r
# Explicit engine selection
fit_cpp <- ddcm(..., engine = "cpp")   # C++ VFI + C++ log-likelihood
fit_r   <- ddcm(..., engine = "r")     # pure-R throughout
fit_auto <- ddcm(..., engine = "auto") # default — C++ if available
```

### `inner_algo`

- **`"vfi"`** — standard contraction-mapping value function iteration
  (default; compatible with `engine = "cpp"`).
- **`"howard"`** — Howard's policy iteration: a greedy policy improvement step
  followed by an exact linear-system solve. Converges in far fewer outer
  iterations than VFI for smooth utility functions; always runs in pure R.

```r
fit_howard <- ddcm(..., inner_algo = "howard")
```

Check at runtime whether the C++ engine is active:

```r
ddcm:::.ddcm_rcpp_loaded()  # TRUE if compiled with Rcpp
```

---

## Post-estimation

```r
# Coefficient vector
coef(fit)

# Log-likelihood
logLik(fit)

# Variance-covariance matrix and standard errors
vcov(fit)

# Number of observations
nobs(fit)

# Generalised residuals (response or pearson)
residuals(fit, type = "pearson")

# Choice probabilities on training data
head(predict(fit))

# Out-of-sample prediction on new data
predict(fit, newdata = dt_new)

# Forward-simulate 50 agents for 120 periods
sim <- simulate(fit, nsim = 50, n_periods = 120)
plot(sim)

# Extract value and policy functions
value_function(fit)                          # ex-ante V(s)
value_function(fit, which = "conditional")   # V_k(s) matrix
policy_function(fit)                         # CCP matrix
policy_function(fit, type = "deterministic") # argmax action per state

# Diagnostic plots
plot(fit, type = "value")       # ex-ante value function across states
plot(fit, type = "policy")      # CCP heatmap
plot(fit, type = "transitions") # transition matrix for action 1

# Re-estimate with modified settings (warm-started)
fit2 <- update(fit, beta = 0.95, algorithm = "ccp")
```

---

## Formula syntax

```
choice ~ sv1 + sv2 | time_var
  │        │           └─ optional: panel time index for transition estimation
  │        └─ state variables (continuous or pre-discretised)
  └─ discrete choice column (0 / 1 / ... / K-1)
```

Continuous state variables are discretised on-the-fly via `breaks`:

```r
breaks = list(
  miles = 10L,                        # 10 quantile bins
  income = c(0, 20e3, 50e3, Inf)      # explicit cutpoints
)
```

---

## Package structure

```
src/
├── bellman.cpp     # C++ Bellman VFI (sparse mat-vec, emax, softmax)
├── loglik.cpp      # C++ vectorised log-likelihood
├── emax.cpp        # Standalone Emax functions (EV1 and normal errors)
└── RcppExports.cpp # Auto-generated Rcpp registration (do not edit)
R/
├── ddcm.R          # Main entry point — ddcm() and formula parser
├── dispatch.R      # Algorithm selection and finite/infinite-horizon solvers
├── solver_nfxp.R   # NFXP: contraction mapping + MLE
├── solver_ccp.R    # CCP/NPL: Hotz-Miller + pseudo-likelihood
├── solver_bellman.R# Bellman iteration; engine dispatch (.resolve_engine())
├── state_space.R   # build_state_space(), discretize(), impute_panel()
├── transitions.R   # estimate_transitions() → sparse dgCMatrix list
├── methods.R       # S3: print, summary, coef, logLik, predict, simulate,
│                   #     vcov, nobs, residuals, plot, and ddcm_sim methods
├── domain.R        # value_function(), policy_function(), update()
├── utils.R         # Input validation helpers
├── globals.R       # utils::globalVariables() for data.table CMD check
├── RcppExports.R   # Auto-generated R wrappers for C++ functions (do not edit)
└── zzz.R           # Engine detection (.ddcm_rcpp_loaded()) and .onAttach()
```

---

## Vignette

A full worked example replicating Rust (1987) — including data preparation,
utility specification, NFXP, CCP, finite-horizon estimation, and
post-estimation comparisons — is available in:

```r
vignette("bus-replacement", package = "ddcm")
```

---

## References

- Rust, J. (1987). Optimal replacement of GMC bus engines: An empirical model of Harold Zurcher. *Econometrica*, 55(5), 999–1033.
- Hotz, V. J., & Miller, R. A. (1993). Conditional choice probabilities and the estimation of dynamic models. *Review of Economic Studies*, 60(3), 497–529.
- Aguirregabiria, V., & Mira, P. (2002). Swapping the nested fixed point algorithm: A class of estimators for discrete Markov decision models. *Econometrica*, 70(4), 1519–1543.

---

## License

MIT © Zvezdomir Todorov. See [LICENSE](LICENSE) for details.
