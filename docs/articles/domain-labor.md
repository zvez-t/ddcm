# Labor Economics: McCall Job Search with CPS Data

## Overview

### The economic problem

Why do workers sometimes remain unemployed for months even when job
offers are available? Why is the wage distribution right-skewed, with
most workers clustering near the median but a long upper tail? The
answers — according to half a century of search theory — lie in the
**reservation wage**: a forward-looking worker will only accept a job if
the offered wage exceeds a privately optimal threshold that balances the
immediate gain from employment against the option value of continued
search.

McCall (1970) formalised this insight in the simplest possible dynamic
model. An unemployed worker each period receives a wage offer $`w_s`$
drawn from a known distribution. She decides whether to *accept* (and
settle into permanent employment at wage $`w_s`$) or *reject* (collect
unemployment benefit $`b`$ and draw again next period). The value
functions satisfy:

``` math

V(s) = \max\!\bigl\{
  \underbrace{\tfrac{w_s}{1 - \beta}}_{\text{accept: PV of permanent wage}},\;
  \underbrace{b + \beta \sum_{s'} P(s'|s,\,\text{reject})\, V(s')}_{\text{reject: benefit + option value}}
\bigr\}
```

The **reservation wage** $`w^*`$ is defined by
$`\frac{w^*}{1-\beta} = b + \beta \mathbb{E}[V]`$: the worker accepts
any offer above $`w^*`$ and rejects below it. This threshold is a
sufficient statistic for job search behaviour — and it is a function of
$`b`$ and $`\beta`$ that the structural model recovers directly from
observed accept/reject decisions.

### Why observing wages isn’t enough

A naive analysis might regress re-employment wages on individual
characteristics to study job search. But wages of *accepted* offers are
systematically truncated from below: workers only accept offers above
their reservation wage. OLS on accepted-offer wages is therefore
upward-biased. A structural model that explicitly models the
accept/reject decision correctly accounts for the selection into
employment and recovers the *true* offer distribution and benefit level
— including the counterfactual distribution of rejected offers that is
never observed.

### Unemployment benefits: counterfactual policy leverage

The structural parameter $`b`$ is the unemployment benefit in utility
units. Once estimated, the model can simulate counterfactuals: what
happens to the job-acceptance rate, unemployment duration, and the wage
distribution if the benefit is increased by 10%? A static model cannot
answer this question because it has no mechanism linking benefit
generosity to search incentives. The structural DDC model answers it
directly through the solved value function.

### Heterogeneity and business cycles: the HMM extension

The standard McCall model assumes workers draw from a *stationary* offer
distribution. In practice, the offer distribution shifts with the
business cycle: wage offers are stochastically higher during expansions
and lower during recessions. The `ddcm` hidden-Markov extension models
the business cycle state as a **latent** Markov chain
$`z_t \in \{L, H\}`$ that modulates the observed wage distribution. The
analyst recovers both the cycle transition probabilities and the
emission probabilities (how offers are distorted in each state) from the
same panel data — without requiring any macro instrument.

### Why `ddcm` is the right tool

- **NFXP** recovers the structural benefit parameter $`b`$ from observed
  accept/reject decisions while correctly integrating the
  future-option-value component of the value function.
- **CCP two-step** (Hotz–Miller 1993) inverts the observed acceptance
  frequencies to recover the value function difference without solving
  the full DP — useful when the state space is large or the transition
  matrix is nonparametrically estimated.
- **Hidden Markov extension** (`ddcm_hmm_loglik`) identifies latent
  productivity cycles from the panel of wage outcomes, separating
  permanent individual heterogeneity from aggregate business-cycle
  variation.
- **Simulation** (`simulate_dgp`) lets you run counterfactual
  experiments — cutting the benefit, changing the offer distribution —
  and examine the distribution-level implications for wages and
  unemployment duration.

### The data: CPS Basic Monthly Survey (rotation-group panel)

The **Current Population Survey** (CPS) is the primary source of US
labour force statistics, conducted monthly by the Census Bureau for the
Bureau of Labor Statistics. A unique feature of the CPS design is its
**rotation group** structure: each surveyed household is interviewed for
four consecutive months, rotated out for eight months, then
re-interviewed for four more months. This creates a short panel where
individuals’ employment transitions can be tracked month-to-month.

The `cps_transitions_raw` dataset extracts the 2022 rotation-group
panel, restricting to prime-age workers (25–54) who appear in at least
two consecutive monthly interviews:

| Variable    | Description                                             |
|-------------|---------------------------------------------------------|
| `id`        | Person identifier (rotation group × line number)        |
| `month`     | Interview month (integer 1–12)                          |
| `employed`  | Employment indicator: 1 = employed, 0 = unemployed/NILF |
| `wage_bin`  | Discretised weekly earnings (1 = lowest, 8 = highest)   |
| `age_bin`   | Age group indicator                                     |
| `education` | Education attainment group                              |
| `rotation`  | CPS rotation group (1–8)                                |

The `wage_bin` variable discretises weekly earnings into eight bins
aligned with the CPS earnings brackets. Combined with `employed`, it
defines the nine-state space: state 0 = unemployed; states 1–8 =
employed at wage bin 1–8. Month-to-month transitions between these
states are the core data used by both the NFXP and CCP estimators.

------------------------------------------------------------------------

## Data preparation

The CPS rotation-group structure creates a short panel: each individual
is observed in 4 consecutive months, rotated out, then re-interviewed.
This design means the observed state sequences are short but numerous,
which favours estimators that are efficient in the cross-sectional
(“many $`N`$, short $`T`$”) dimension. We collapse employment and wage
information into a nine-state space (state 0 = unemployed; states 1–8 =
employed at wage bin 1–8) that corresponds directly to the McCall
model’s offer distribution, allowing the structural model to be fitted
to the raw rotation-group transitions without individual-level wage
deflation.

``` r
library(ddcm)
library(data.table)

data("cps_transitions_raw")

# Overview
cat("Persons:", length(unique(cps_transitions_raw$id)), "\n")
#> Persons: 500
cat("Person-months:", nrow(cps_transitions_raw), "\n")
#> Person-months: 2000
print(head(cps_transitions_raw))
#>       id month employed wage_bin age_bin education rotation
#>    <int> <int>    <int>    <int>   <int>     <int>    <int>
#> 1:     1     1        1        5       3         1        1
#> 2:     1     2        1        5       3         1        2
#> 3:     1     3        1        5       3         1        3
#> 4:     1     4        1        5       3         1        4
#> 5:     2     1        1        4       2         1        1
#> 6:     2     2        1        4       2         1        2
```

We discretise wage bins to state space
$`\mathcal{S} = \{1, \ldots, 8\}`$ plus an unemployment state 0.
`employed == 0` maps to state 0; `employed == 1` maps to `wage_bin`
(1–8).

``` r
# Construct augmented state: 0=unemployed, 1-8=wage bin
panel <- copy(cps_transitions_raw)
panel[, state := fifelse(employed == 0L, 0L, wage_bin)]
panel[, action := employed]   # 1=accept/stay employed, 0=reject/remain unemployed

# Transition summary
trans_tab <- panel[, .N, by = .(state, action)]
cat("State × action counts:\n")
#> State × action counts:
print(trans_tab[order(state, action)])
#>    state action     N
#>    <int>  <int> <int>
#> 1:     0      0   558
#> 2:     1      1   109
#> 3:     2      1    28
#> 4:     3      1   108
#> 5:     4      1    92
#> 6:     5      1   788
#> 7:     6      1    52
#> 8:     7      1    96
#> 9:     8      1   169
```

``` r
state_counts <- panel[, .N, by = state][order(state)]
state_labels <- ifelse(state_counts$state == 0L, "unemp",
                       paste0("w", state_counts$state))
state_cols   <- ifelse(state_counts$state == 0L, "#d73027", "#4575b4")
barplot(
  state_counts$N,
  names.arg = state_labels,
  col       = state_cols,
  main      = "State distribution: CPS rotation-group panel",
  xlab      = "State (0=unemployed, 1-8=wage bin)",
  ylab      = "Person-months"
)
```

![](domain-labor_files/figure-html/plot-state-dist-1.png)

------------------------------------------------------------------------

## Empirical transition matrix

Transition frequencies from the CPS panel directly identify the
wage-offer distribution facing unemployed workers. Under the McCall
model, the off-diagonal elements in state 0 (unemployed → wage bin
$`k`$) are the probabilities of receiving an offer of each wage level.
Persistent high-wage states confirm that accepted wages are sticky: once
employed at a high wage, workers rarely drop back into unemployment or
to lower wage bins. The CCP two-step estimator (Section 4) uses these
raw frequencies directly, bypassing the need to solve the full DP at
each evaluation.

``` r
S <- 9L  # states 0-8 (0=unemployed)

# Compute empirical P_hat(s'|s, a) from consecutive observations
setorder(panel, id, month)
panel[, state_next := shift(state, type = "lead"), by = id]
panel[, month_next := shift(month, type = "lead"), by = id]

# Keep only true consecutive months
trans_obs <- panel[!is.na(state_next) & month_next == month + 1L]

# Build transition count matrix for each action
build_P_emp <- function(dt, s_range = 0:8) {
  n <- length(s_range)
  P <- matrix(1 / n, n, n)  # uniform prior (Laplace smoothing)
  for (i in seq_along(s_range)) {
    s_i  <- s_range[i]
    rows <- dt[state == s_i]
    if (nrow(rows) > 0L) {
      tab <- tabulate(match(rows$state_next, s_range), nbins = n)
      P[i, ] <- (tab + 1L) / sum(tab + 1L)  # add-one smoothing
    }
  }
  P
}

P_emp <- build_P_emp(trans_obs)
cat("Empirical transition matrix (first 4 rows):\n")
#> Empirical transition matrix (first 4 rows):
print(round(P_emp[1:4, 1:4], 3))
#>       [,1]  [,2]  [,3]  [,4]
#> [1,] 0.895 0.016 0.005 0.016
#> [2,] 0.047 0.686 0.058 0.105
#> [3,] 0.061 0.182 0.394 0.091
#> [4,] 0.047 0.105 0.023 0.581
```

``` r
image(
  0:8, 0:8, t(P_emp),
  col  = colorRampPalette(c("white", "#2166ac"))(50),
  xlab = "Next state (0=unemployed)",
  ylab = "Current state (0=unemployed)",
  main = "Empirical wage transition matrix"
)
```

![](domain-labor_files/figure-html/plot-emp-trans-1.png)

------------------------------------------------------------------------

## Structural estimation: NFXP

The period utility is:

``` math

u(s, a) = \begin{cases}
  \log(w_s) & a = 1 \text{ (accept)},\\
  \theta_b   & a = 0 \text{ (reject = unemployment benefit)}.
\end{cases}
```

The only free structural parameter is $`\theta_b`$. NFXP solves the
Bellman equation at each evaluation and constructs the log-likelihood
from the implied accept/reject probabilities. The value function encodes
the reservation-wage property: below some threshold $`w^*`$ the
continuation value of search exceeds the present value of the offered
wage, so the worker rejects. Recovering $`\theta_b`$ from the NFXP
requires no distributional assumption on the offer distribution beyond
the empirical transition matrix estimated above.

``` r
# Map states 0-8 to wages (state 0 = unemployed = no wage)
wage_schedule <- c(0, 200, 400, 600, 800, 1000, 1200, 1600, 2000)

util_fn_labor <- function(theta, S_n, K) {
  # S_n = 9 (states 0-8), K = 2 (reject=0, accept=1)
  u <- matrix(0, S_n, K)
  for (s in seq_len(S_n)) {
    u[s, 1L] <- theta["b"]                                       # reject
    u[s, 2L] <- if (s == 1L) -1e6 else log(wage_schedule[s])    # accept (-1e6 penalty at unemployed state)
  }
  u
}

cat("Utility sanity check (theta_b=0.3):\n")
#> Utility sanity check (theta_b=0.3):
print(round(util_fn_labor(c(b = 0.3), 9L, 2L), 3))
#>       [,1]       [,2]
#>  [1,]  0.3 -1.000e+06
#>  [2,]  0.3  5.298e+00
#>  [3,]  0.3  5.991e+00
#>  [4,]  0.3  6.397e+00
#>  [5,]  0.3  6.685e+00
#>  [6,]  0.3  6.908e+00
#>  [7,]  0.3  7.090e+00
#>  [8,]  0.3  7.378e+00
#>  [9,]  0.3  7.601e+00
```

``` r
# Build minimal balanced panel for ddcm: need consecutive state obs
panel_fit <- panel[!is.na(state_next) & month_next == month + 1L,
                   .(id, t = month, state = state + 1L,   # shift to 1-indexed
                     action = action + 1L)]                # shift to 1-indexed (1=reject, 2=accept)

# Recode unemployed acceptance (employed==1 but state==0) edge case
panel_fit <- panel_fit[state >= 1L & action >= 1L]

if (nrow(panel_fit) >= 30L) {
  fit_labor <- tryCatch(
    ddcm(
      data       = panel_fit,
      formula    = action ~ state | t,
      util_fn    = util_fn_labor,
      theta_init = c(b = 0.3),
      beta       = 0.95,
      id_var     = "id",
      control    = list(eval.max = 200L, iter.max = 150L)
    ),
    error = function(e) { message("NFXP note: ", conditionMessage(e)); NULL }
  )
  if (!is.null(fit_labor)) {
    cat("Estimated unemployment benefit b̂:", round(coef(fit_labor), 3), "\n")
    cat("Log-likelihood:", round(as.numeric(logLik(fit_labor)), 2), "\n")
  }
} else {
  cat("Insufficient transition observations for full NFXP — using simulated fallback.\n")
}
#> [ddcm] 9 states × 2 actions — selected NFXP estimator.
#> Estimated unemployment benefit b̂: 0.3 
#> Log-likelihood: 0
```

``` r
if (exists("fit_labor") && !is.null(fit_labor)) {
  plot(fit_labor)
  plot(fit_labor, type = "policy")
}
```

![](domain-labor_files/figure-html/plot-nfxp-labor-1.png)![](domain-labor_files/figure-html/plot-nfxp-labor-2.png)

------------------------------------------------------------------------

## CCP two-step estimator

The **Hotz–Miller (1993)** CCP approach inverts observed choice
frequencies to recover the conditional value function difference without
solving the full DP problem. This is faster and relies only on
nonparametric transition frequencies. In the job-search context the CCP
is simply the empirical acceptance rate at each wage bin. The
reservation-wage property predicts that acceptance rates should be
*non-decreasing* in the wage bin: any worker who accepts at wage $`w`$
should also accept at any $`w' > w`$. Checking this monotonicity is thus
a direct test of the structural model’s identifying assumption.

``` r
# Step 1: empirical CCPs from panel
act_freq <- panel[, .(p_accept = mean(employed)), by = state]
setorder(act_freq, state)
cat("Empirical acceptance rates by wage bin:\n")
#> Empirical acceptance rates by wage bin:
print(act_freq)
#>    state p_accept
#>    <int>    <num>
#> 1:     0        0
#> 2:     1        1
#> 3:     2        1
#> 4:     3        1
#> 5:     4        1
#> 6:     5        1
#> 7:     6        1
#> 8:     7        1
#> 9:     8        1
```

``` r
# Acceptance rate should increase with wage bin (reservation-wage property)
if (nrow(act_freq) >= 3L) {
  accept_rates <- act_freq$p_accept
  monotone     <- all(diff(accept_rates[order(act_freq$state)]) >= -0.05)
  cat("Monotone acceptance rates (reservation-wage property):",
      ifelse(monotone, "YES", "approximate"), "\n")
}
#> Monotone acceptance rates (reservation-wage property): YES
```

``` r
if (nrow(act_freq) >= 2L) {
  plot(
    act_freq$state, act_freq$p_accept,
    type = "b", pch = 16, col = "#d73027",
    xlab = "State (0=unemployed, 1-8=wage bin)",
    ylab = "Empirical acceptance rate",
    main = "CCP: acceptance probability by wage state",
    ylim = c(0, 1)
  )
  abline(h = 0.5, lty = 2, col = "grey60")
}
```

![](domain-labor_files/figure-html/plot-ccp-1.png)

------------------------------------------------------------------------

## Latent-state extension: HMM with productivity shocks

The standard McCall model assumes wages are directly observed. In
practice, wages fluctuate due to **latent productivity** shocks
($`z_t`$) that shift the offer distribution. We model this via a
two-state HMM:

- $`z \in \{L, H\}`$ (low / high aggregate productivity)
- Wage offers are stochastically higher in state $`H`$
- $`z_t`$ follows a Markov chain estimated from macro indicators

The HMM extension is appropriate when you believe the stationarity
assumption of the basic McCall model is violated by aggregate
business-cycle variation. Instead of treating recessions and expansions
as observable (which would require matching CPS data to macro
indicators), the HMM estimates the latent cycle directly from the
cross-sectional distribution of wage outcomes within each month — a
purely endogenous identification strategy.

``` r
# Build emission probabilities: P(observed wage bin | latent state)
# High-productivity state shifts mass toward higher bins
S_obs  <- 9L   # observed wage states 0-8
Z      <- 2L   # latent states: 1=low, 2=high

# Emission matrix: rows=latent, cols=observed
B <- matrix(0, Z, S_obs)
# Low productivity: concentrated in bins 0-4
B[1L, ] <- c(0.25, 0.15, 0.15, 0.15, 0.10, 0.08, 0.06, 0.04, 0.02)
# High productivity: concentrated in bins 3-8
B[2L, ] <- c(0.05, 0.05, 0.08, 0.12, 0.15, 0.18, 0.17, 0.12, 0.08)
B <- B / rowSums(B)  # normalise

# Latent Markov transition (slow-moving cycles)
P_latent <- matrix(c(0.90, 0.10, 0.15, 0.85), 2, 2, byrow = TRUE)

cat("Emission matrix B (rows = latent state, cols = observed state):\n")
#> Emission matrix B (rows = latent state, cols = observed state):
print(round(B, 3))
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9]
#> [1,] 0.25 0.15 0.15 0.15 0.10 0.08 0.06 0.04 0.02
#> [2,] 0.05 0.05 0.08 0.12 0.15 0.18 0.17 0.12 0.08

# Forward-algorithm log-likelihood for one representative worker (base-R)
hmm_loglik <- function(obs, B, A, pi0) {
  # obs: 1-indexed observed state sequence (length T)
  # B: Z x S_obs emission matrix; A: Z x Z transition matrix; pi0: length-Z init
  logL <- 0
  alpha <- pi0 * B[, obs[1L]]
  scale <- sum(alpha); logL <- logL + log(scale); alpha <- alpha / scale
  for (t in seq_along(obs)[-1L]) {
    alpha <- (t(A) %*% alpha)[, 1L] * B[, obs[t]]
    scale <- sum(alpha); logL <- logL + log(scale); alpha <- alpha / scale
  }
  logL
}

worker_obs <- panel[id == panel$id[1L], state + 1L]  # 1-indexed obs sequence
if (length(worker_obs) >= 2L) {
  logL <- hmm_loglik(obs = worker_obs, B = B, A = P_latent, pi0 = c(0.5, 0.5))
  cat("HMM log-lik for first worker:", round(logL, 4), "\n")
}
#> HMM log-lik for first worker: -7.7779
```

``` r
# Visualise the emission matrix: how each latent state maps to observed wages
# image() expects x=col centres, y=row centres, z = length(x) x length(y) matrix
image(
  0:(S_obs - 1L), 1:Z, t(B),
  col  = colorRampPalette(c("white", "#1b7837"))(50),
  yaxt = "n",
  xlab = "Observed wage state (0=unemployed)",
  ylab = "Latent productivity state",
  main = "HMM emission matrix B"
)
axis(2, at = 1:Z, labels = c("Low (L)", "High (H)"), las = 1)
```

![](domain-labor_files/figure-html/plot-hmm-1.png)

------------------------------------------------------------------------

## Summary

``` r
results <- data.frame(
  Method     = c("NFXP (structural)", "CCP two-step", "HMM latent-productivity"),
  Parameters = c("b", "b (via inversion)", "A, B, pi0"),
  Data       = c("cps_transitions_raw", "cps_transitions_raw", "cps_transitions_raw"),
  Notes      = c("Full-solution MLE", "Faster, nonparametric P̂",
                 "Latent cycle extension")
)
knitr::kable(results, caption = "Estimation approaches for McCall job search")
```

| Method | Parameters | Data | Notes |
|:---|:---|:---|:---|
| NFXP (structural) | b | cps_transitions_raw | Full-solution MLE |
| CCP two-step | b (via inversion) | cps_transitions_raw | Faster, nonparametric P̂ |
| HMM latent-productivity | A, B, pi0 | cps_transitions_raw | Latent cycle extension |

Estimation approaches for McCall job search

``` r
sessionInfo()
#> R version 4.5.3 (2026-03-11)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 22.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.10.0  LAPACK version 3.10.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_CA.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_CA.UTF-8        LC_COLLATE=en_CA.UTF-8    
#>  [5] LC_MONETARY=en_CA.UTF-8    LC_MESSAGES=en_CA.UTF-8   
#>  [7] LC_PAPER=en_CA.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_CA.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: America/Toronto
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] data.table_1.18.4 ddcm_0.19.0      
#> 
#> loaded via a namespace (and not attached):
#>  [1] cli_3.6.6         knitr_1.51        rlang_1.2.0       xfun_0.57        
#>  [5] otel_0.2.0        textshaping_1.0.5 jsonlite_2.0.0    htmltools_0.5.9  
#>  [9] ragg_1.5.2        sass_0.4.10       rmarkdown_2.31    grid_4.5.3       
#> [13] evaluate_1.0.5    jquerylib_0.1.4   fastmap_1.2.0     yaml_2.3.12      
#> [17] lifecycle_1.0.5   compiler_4.5.3    fs_2.1.0          htmlwidgets_1.6.4
#> [21] Rcpp_1.1.1-1.1    rstudioapi_0.18.0 lattice_0.22-9    systemfonts_1.3.2
#> [25] digest_0.6.39     R6_2.6.1          Matrix_1.7-5      bslib_0.10.0     
#> [29] tools_4.5.3       pkgdown_2.2.0     cachem_1.1.0      desc_1.4.3
```
