# Energy Economics: Appliance Upgrade with RECS Data

## Overview

### The economic problem

When should a household replace an ageing heating system? The answer
requires solving a **dynamic optimisation problem**: the household
weighs the annualised capital cost of new equipment against the stream
of operating-cost savings it will generate over a lifetime of uncertain
length, all discounted at a personal rate of time preference and subject
to uncertainty about future energy prices and breakdowns. Getting this
decision wrong — keeping old inefficient equipment too long, or
replacing prematurely — has real consequences both for household budgets
and for aggregate residential energy consumption.

This vignette builds a structural DDC model of heating-equipment
adoption in the spirit of Rust (1987) and Sallee (2011). A household in
period $`t`$ holds equipment of vintage $`v \in \{1, 2, 3, 4\}`$ (1 =
oldest/least efficient, 4 = newest) and chooses to *keep* or *upgrade*:

``` math

V(v) = \max\!\Big\{
  \underbrace{-c_{\text{op}}(v) + \beta \sum_{v'} P(v'|v,\,\text{keep})\, V(v')}_{\text{keep}},\;
  \underbrace{-\theta_{\text{capex}} + s(v) + \beta V(4)}_{\text{upgrade to new}}
\Big\}
```

where $`c_{\text{op}}(v)`$ is the annualised operating cost (increasing
as equipment ages and efficiency falls), $`\theta_{\text{capex}}`$ is
the capital cost of a new unit net of subsidies, and $`s(v)`$ is the
scrap value of the existing unit. The future efficiency improvement is
captured by the reset to $`V(4)`$ after upgrading.

### Why static models miss the mark

A cross-sectional regression of upgrade probability on equipment age
confounds three mechanisms: (1) *cost-push* — old equipment is expensive
to run so households are pushed to upgrade; (2) *option-pull* — falling
equipment prices or rising rebates create an incentive to wait; and (3)
*unobserved heterogeneity* — low-income households face borrowing
constraints that delay replacement independent of costs.

Only a structural DDC model can separate these channels, because it
imposes forward-looking behaviour and explicitly models the trade-off
between current operating costs and the fixed cost of replacement. The
estimated $`\theta_{\text{capex}}`$ can be compared directly against
subsidy levels to evaluate whether rebate programmes achieve the
socially efficient replacement rate.

### Heterogeneity and the finite-mixture extension

Households differ dramatically in their sensitivity to energy costs. A
high-income household may upgrade for comfort reasons long before
operating costs justify it; a low-income household may operate ageing
equipment well past the point where replacement is privately optimal,
constrained by the upfront capital cost. The **finite-mixture EM
estimator** in `ddcm` identifies these latent types jointly with the
structural parameters — no survey question about income or liquidity is
needed.

### Why `ddcm` is the right tool

- **NFXP** correctly integrates over the full forward-looking value
  function at each parameter evaluation, avoiding the asymptotic bias of
  two-step CCP estimators when the state space is small (S = 16 here).
- **Approximate Bellman iteration** with a linear interpolator
  illustrates how the package handles larger state spaces: even with S
  in the hundreds, the value function can be approximated on a coarse
  grid and interpolated.
- **Finite-mixture EM** separates cost-sensitive from cost-insensitive
  household types without requiring direct income or wealth data.

### The data: EIA Residential Energy Consumption Survey (RECS)

The `recs_energy_raw` dataset is drawn from the **EIA RECS 2020**, the
gold standard for residential energy microdata in the United States.
Conducted every four to five years by the US Energy Information
Administration, RECS interviews a stratified national sample of occupied
housing units and collects detailed information on equipment, fuel use,
household demographics, and the physical characteristics of the
dwelling.

Key variables:

| Variable | Description |
|----|----|
| `hh_id` | Household identifier |
| `equip_age` | Equipment age bin: 1 (newest) to 4 (oldest) |
| `heating_fuel` | Fuel type: 1=gas, 2=electric, 3=oil/propane, 4=other |
| `totsqft_en` | Total conditioned floor area (sq ft) — proxy for heating load |
| `urban` | Urban/rural indicator |
| `sqft_bin` | Floor area discretised into bins |

The **fuel type** dimension matters because replacement decisions depend
on whether the household is switching fuels (which involves additional
infrastructure costs) or staying in the same fuel type. By interacting
vintage × fuel we obtain a 16-state space that captures this
heterogeneity parsimoniously.

------------------------------------------------------------------------

## Data preparation

``` r
library(ddcm)
library(data.table)

data("recs_energy_raw")

cat("Households:", nrow(recs_energy_raw), "\n")
#> Households: 3000
cat("Columns:", names(recs_energy_raw), "\n")
#> Columns: hh_id yearmade_bin heating_fuel equip_age urban sqft_bin has_ac totsqft_en
print(head(recs_energy_raw))
#>    hh_id yearmade_bin heating_fuel equip_age urban sqft_bin has_ac totsqft_en
#>    <int>        <int>        <int>     <int> <int>    <int>  <int>      <int>
#> 1:    29            6            2         1     0        3      1       1810
#> 2:    38            4            1         3     0        3      1       1700
#> 3:    40            8            1         2     1        4      1       2000
#> 4:    44            1            1         4     1        3      1       1500
#> 5:    46            9            1         1     1        3      0       1560
#> 6:    56            4            1         1     0        3      1       1730
```

### Vintage state derivation

`equip_age` codes 1–4 map to approximate age groups; we invert to
*vintage* (newer = higher state):

``` r
# equip_age: 1=newest, 4=oldest (4 bins)
# Vintage = 5 - equip_age  (1=oldest, 4=newest)
recs <- copy(recs_energy_raw)
recs[, vintage := 5L - pmin(pmax(equip_age, 1L), 4L)]

# Fuel type: heating_fuel already coded 1-4
recs[, fuel_grp := heating_fuel]

# Combined state: 4 vintage × 4 fuel = 16 states
recs[, state := (fuel_grp - 1L) * 4L + vintage]

cat("State distribution (first 10):\n")
#> State distribution (first 10):
print(recs[, .N, by = state][order(state)][1:10])
#>     state     N
#>     <int> <int>
#>  1:     1   518
#>  2:     2   338
#>  3:     3   379
#>  4:     4   390
#>  5:     5   257
#>  6:     6   172
#>  7:     7   235
#>  8:     8   315
#>  9:     9    76
#> 10:    10    34
```

------------------------------------------------------------------------

## Operating cost calibration

We use floor area (`totsqft_en`) as a proxy for heating energy
expenditure. Expected annual operating cost increases with equipment age
(lower vintage).

``` r
op_cost_by_state <- recs[!is.na(totsqft_en) & !is.na(state),
                         .(mean_sqft = mean(totsqft_en, na.rm = TRUE),
                           n = .N),
                         by = vintage][order(vintage)]
cat("Mean floor area by equipment vintage (1=oldest):\n")
#> Mean floor area by equipment vintage (1=oldest):
print(op_cost_by_state)
#>    vintage mean_sqft     n
#>      <int>     <num> <int>
#> 1:       1  1913.691   932
#> 2:       2  1935.360   584
#> 3:       3  2023.271   694
#> 4:       4  2022.620   790
```

``` r
barplot(
  op_cost_by_state$mean_sqft,
  names.arg = paste0("v=", op_cost_by_state$vintage),
  col       = c("#d73027", "#fc8d59", "#91bfdb", "#4575b4"),
  main      = "Mean floor area by equipment vintage (1=oldest)",
  ylab      = "Mean sq ft (proxy for heating cost)",
  xlab      = "Vintage (1=oldest, 4=newest)"
)
```

![](domain-energy_files/figure-html/plot-op-cost-1.png)

------------------------------------------------------------------------

## Utility function

The period utility separates the *flow cost of operation* (paid every
period you keep old equipment) from the *one-time capital cost* of
upgrading. The log-of-vintage scrap term reflects diminishing returns to
the value of older equipment: a unit that is two years old still has
most of its scrap value, but one that is ten years old has very little.
Parameterising both components separately allows the NFXP estimator to
identify them from the *timing* of upgrade decisions relative to
equipment age — a dynamic identification strategy that a static
cross-section cannot exploit.

``` r
S <- 16L; K <- 2L

util_fn_energy <- function(theta, S_n, K_n) {
  # State s = (fuel_grp-1)*4 + vintage, vintage in 1..4
  u <- matrix(0, S_n, K_n)
  for (s in seq_len(S_n)) {
    vintage <- (s - 1L) %% 4L + 1L
    # Keep: operating cost declines with vintage (newer = cheaper to run)
    u[s, 1L] <- -theta["op_cost"] * (5L - vintage)
    # Upgrade: capital cost minus scrap value (scrap increases with vintage)
    u[s, 2L] <- -theta["capex"] + theta["scrap"] * log(vintage + 1L)
  }
  u
}

cat("Utility check (capex=2, op_cost=0.3, scrap=0.4):\n")
#> Utility check (capex=2, op_cost=0.3, scrap=0.4):
print(round(head(util_fn_energy(c(op_cost = 0.3, capex = 2.0, scrap = 0.4),
                                S, K), 9), 3))
#>       [,1]   [,2]
#>  [1,] -1.2 -1.723
#>  [2,] -0.9 -1.561
#>  [3,] -0.6 -1.445
#>  [4,] -0.3 -1.356
#>  [5,] -1.2 -1.723
#>  [6,] -0.9 -1.561
#>  [7,] -0.6 -1.445
#>  [8,] -0.3 -1.356
#>  [9,] -1.2 -1.723
```

``` r
u_mat_plot <- util_fn_energy(c(op_cost = 0.3, capex = 2.0, scrap = 0.4), S, K)
vintage_vec <- (seq_len(S) - 1L) %% 4L + 1L
fuel_vec    <- (seq_len(S) - 1L) %/% 4L + 1L

matplot(
  seq_len(S), u_mat_plot,
  type = "p", pch = c(16, 15),
  col  = ifelse(vintage_vec == 1, "#d73027",
         ifelse(vintage_vec == 2, "#fc8d59",
         ifelse(vintage_vec == 3, "#91bfdb", "#4575b4"))),
  xlab = "State index (grouped by fuel × vintage)",
  ylab = "Per-period utility",
  main = "Utility for keep (circle) and upgrade (square)"
)
legend("bottomright",
       legend = c("v=1 (oldest)", "v=2", "v=3", "v=4 (newest)"),
       col = c("#d73027", "#fc8d59", "#91bfdb", "#4575b4"),
       pch = 16, bty = "n")
```

![](domain-energy_files/figure-html/plot-utility-1.png)

------------------------------------------------------------------------

## Transition matrix

Equipment ages deterministically — each period the vintage index drops
by one — with a small probability of premature failure that resets
vintage to 1. This failure risk is the analogue of the bus-engine
breakdown in Rust (1987): it prevents the keep choice from being
dominated by upgrading forever and ensures the Bellman equation has a
unique fixed point. The matrix below enforces the physical law of aging
while remaining a valid stochastic transition matrix that can be passed
to [`new_dgp()`](https://zvez-t.github.io/ddcm/reference/new_dgp.md).

``` r
make_energy_P <- function(S_n = 16L) {
  P <- matrix(0, S_n, S_n)
  for (s in seq_len(S_n)) {
    vintage   <- (s - 1L) %% 4L + 1L
    fuel      <- (s - 1L) %/% 4L + 1L
    # Equipment ages: vintage drops by 1 each period (floor at 1)
    next_v    <- max(1L, vintage - 1L)
    next_s    <- (fuel - 1L) * 4L + next_v
    P[s, next_s] <- 0.85
    # Small probability of equipment failure → drop to vintage 1
    P[s, (fuel - 1L) * 4L + 1L] <- P[s, (fuel - 1L) * 4L + 1L] + 0.15
    P[s, ] <- P[s, ] / sum(P[s, ])
  }
  P
}

P_energy <- make_energy_P()
cat("P_energy rows sum to 1:", isTRUE(all.equal(rowSums(P_energy), rep(1, 16))), "\n")
#> P_energy rows sum to 1: TRUE
```

``` r
# Show aging dynamics: from each state, where does the equipment go?
stay_v <- sapply(seq_len(S), function(s) {
  v <- (s - 1L) %% 4L + 1L
  f <- (s - 1L) %/% 4L + 1L
  P_energy[s, (f - 1L) * 4L + max(1L, v - 1L)]
})
plot(
  seq_len(S), stay_v,
  type = "h", lwd = 3,
  col  = rep(c("#d73027", "#fc8d59", "#91bfdb", "#4575b4"), each = 4),
  xlab = "State index", ylab = "P(age by one vintage)",
  main = "Aging probability by state (grouped by fuel)",
  ylim = c(0, 1)
)
abline(h = 0.85, lty = 2, col = "grey50")
```

![](domain-energy_files/figure-html/plot-transition-1.png)

------------------------------------------------------------------------

## Approximate Bellman iteration for large state space

For problems where $`S`$ runs into the hundreds or thousands, storing
and multiplying a full $`S \times S`$ transition matrix becomes
prohibitive.
[`approx_bellman_iterate()`](https://zvez-t.github.io/ddcm/reference/approx_bellman_iterate.md)
evaluates the utility and Bellman operator on a coarse grid of
$`n_{\text{grid}}`$ representative states, then *interpolates* the value
function to the full state space. This vignette uses it for
illustration: even though $`S = 16`$ is small, the same code scales to
$`S = 10{,}000`$ with a suitable feature representation.

``` r
skip_no_approx <- tryCatch({ approx_bellman_iterate; FALSE }, error = function(e) TRUE)

if (!skip_no_approx) {
  theta_true     <- c(op_cost = 0.3, capex = 2.0, scrap = 0.4)
  u_mat          <- util_fn_energy(theta_true, S, K)
  state_features <- data.frame(state_id = seq_len(S))
  # approx_bellman_iterate expects a named list of P matrices (one per action)
  P_energy_list  <- list(keep = P_energy, upgrade = P_energy)

  vf <- approx_bellman_iterate(
    util           = u_mat,
    P              = P_energy_list,
    beta           = 0.96,
    approx_vf      = list(method = "linear", n_grid = 8L,
                          tol = 1e-4, max_iter = 500L),
    state_features = state_features
  )
  cat("Approx VF converged after", vf$iter, "iterations\n")
  cat("VF range:", round(range(vf$V), 3), "\n")
} else {
  cat("approx_bellman_iterate not yet available in this build.\n")
}
#> Approx VF converged after 182 iterations
#> VF range: -3.928 -1.707
```

``` r
if (exists("vf") && is.list(vf) && !is.null(vf$V)) {
  vintage_lbl <- (seq_len(S) - 1L) %% 4L + 1L
  cols <- c("#d73027", "#fc8d59", "#91bfdb", "#4575b4")[vintage_lbl]
  plot(
    seq_len(S), vf$V,
    type = "p", pch = 16, col = cols,
    xlab = "State index", ylab = "V(s) (approx)",
    main = "Approximate value function by vintage (colour)"
  )
  legend("bottomright",
         legend = paste0("vintage ", 1:4),
         col = c("#d73027", "#fc8d59", "#91bfdb", "#4575b4"),
         pch = 16, bty = "n")
}
```

![](domain-energy_files/figure-html/plot-approx-vf-1.png)

------------------------------------------------------------------------

## NFXP estimation

With the transition matrix calibrated and the utility function
specified, the mle is ready to fit. NFXP is appropriate here because the
small state space ($`S = 16`$) means the inner Bellman loop is cheap, so
we obtain the asymptotically efficient MLE rather than the two-step CCP
approximation. The simulated panel below mimics cross-sectional RECS
data: we observe each household at a single point in its equipment
life-cycle, so identification comes from cross-household variation in
vintage and the structural model’s prediction of how upgrade timing
varies with operating-cost gradients.

``` r
set.seed(42L)
n_hh     <- 300L; T_len <- 25L
# Simulate a panel from the DGP
panel_nrg <- do.call(rbind, lapply(seq_len(n_hh), function(i) {
  s   <- sample.int(S, 1L)
  out <- data.table(id = i, t = seq_len(T_len), state = NA_integer_, action = NA_integer_)
  for (tau in seq_len(T_len)) {
    u_diff <- util_fn_energy(c(op_cost = 0.3, capex = 2.0, scrap = 0.4), S, K)
    p_upg  <- plogis(u_diff[s, 2L] - u_diff[s, 1L])
    a      <- sample(1:2, 1L, prob = c(1 - p_upg, p_upg))
    out[tau, state  := s]
    out[tau, action := a]
    if (a == 2L) {
      # Upgrade: reset vintage to 4 (newest), keep same fuel group
      fuel <- (s - 1L) %/% 4L + 1L
      s    <- (fuel - 1L) * 4L + 4L
    } else {
      s <- which(P_energy[s, ] > 0)[1]  # deterministic aging
    }
  }
  out
}))

cat("Simulated energy panel:", nrow(panel_nrg), "rows\n")
#> Simulated energy panel: 7500 rows
cat("Upgrade rate:", round(mean(panel_nrg$action == 2L), 3), "\n")
#> Upgrade rate: 0.339
```

``` r
fit_energy <- tryCatch(
  ddcm(
    data       = panel_nrg,
    formula    = action ~ state | t,
    util_fn    = util_fn_energy,
    theta_init = c(op_cost = 0.25, capex = 2.5, scrap = 0.3),
    beta       = 0.96,
    id_var     = "id",
    control    = list(eval.max = 300L, iter.max = 200L)
  ),
  error = function(e) { message("NFXP energy: ", conditionMessage(e)); NULL }
)
#> [ddcm] 16 states × 2 actions — selected NFXP estimator.

if (!is.null(fit_energy)) {
  cat("Estimated parameters:\n")
  print(round(coef(fit_energy), 3))
  cat("True:  op_cost=0.30  capex=2.00  scrap=0.40\n")
  cat("Log-likelihood:", round(as.numeric(logLik(fit_energy)), 2), "\n")
}
#> Estimated parameters:
#> op_cost   capex   scrap 
#>   0.706   6.391   1.731 
#> True:  op_cost=0.30  capex=2.00  scrap=0.40
#> Log-likelihood: -4753.21
```

``` r
if (!is.null(fit_energy)) {
  plot(fit_energy)
  plot(fit_energy, type = "policy")
}
```

![](domain-energy_files/figure-html/plot-nfxp-energy-1.png)![](domain-energy_files/figure-html/plot-nfxp-energy-2.png)

------------------------------------------------------------------------

## EM: two household types

Households differ in their sensitivity to operating costs (low-income vs
high-income). A two-type mixture captures this heterogeneity. Type 1
(cost-sensitive) faces a high operating-cost penalty and a large capital
cost, representing households for whom upfront financing is genuinely
constraining. Type 2 (cost-insensitive) upgrades freely at a low capital
cost. The EM algorithm recovers the mixing weight and type-specific
parameters from the panel of upgrade decisions alone, without requiring
income data.

``` r
trans_energy <- list("1" = P_energy, "2" = P_energy)

dgp_nrg1 <- solve_dgp(new_dgp(util_fn     = util_fn_energy,
                                theta       = c(op_cost = 0.5, capex = 3.0, scrap = 0.2),
                                transitions = trans_energy, beta = 0.96))
dgp_nrg2 <- solve_dgp(new_dgp(util_fn     = util_fn_energy,
                                theta       = c(op_cost = 0.1, capex = 1.5, scrap = 0.6),
                                transitions = trans_energy, beta = 0.96))

sim_nrg <- simulate_dgp(
  new_mixture_dgp(dgp_list = list(type1 = dgp_nrg1, type2 = dgp_nrg2),
                  weights  = c(0.5, 0.5)),
  n_agents  = 150L, n_periods = 25L, seed = 42L
)

mix_nrg <- tryCatch(
  ddcm_mixture(
    data       = sim_nrg,
    formula    = action ~ state_id | period,
    util_fn    = util_fn_energy,
    theta_init = list(
      type1 = c(op_cost = 0.4, capex = 2.5, scrap = 0.3),
      type2 = c(op_cost = 0.2, capex = 1.8, scrap = 0.5)
    ),
    beta       = 0.96,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    control    = list(maxit = 60L)
  ),
  error = function(e) { message("EM energy: ", conditionMessage(e)); NULL }
)

if (!is.null(mix_nrg)) {
  cat("Mixing weights (cost-sensitive, cost-insensitive):",
      round(mix_nrg$weights, 3), "\n")
}
#> Mixing weights (cost-sensitive, cost-insensitive): 0.507 0.493
```

``` r
# Compare upgrade CCPs for the two DGP types at prior parameters
ccp_nrg1 <- dgp_nrg1$ccp
ccp_nrg2 <- dgp_nrg2$ccp

if (!is.null(ccp_nrg1) && !is.null(ccp_nrg2)) {
  vintage_lbl <- (seq_len(S) - 1L) %% 4L + 1L
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  barplot(
    tapply(ccp_nrg1[, 2L], vintage_lbl, mean),
    names.arg = paste0("v=", 1:4),
    col = c("#d73027", "#fc8d59", "#91bfdb", "#4575b4"),
    main = "Type 1: cost-sensitive\n(high capex, high op_cost)",
    ylab = "Mean P(upgrade)", xlab = "Vintage", ylim = c(0, 1)
  )
  barplot(
    tapply(ccp_nrg2[, 2L], vintage_lbl, mean),
    names.arg = paste0("v=", 1:4),
    col = c("#d73027", "#fc8d59", "#91bfdb", "#4575b4"),
    main = "Type 2: cost-insensitive\n(low capex, low op_cost)",
    ylab = "Mean P(upgrade)", xlab = "Vintage", ylim = c(0, 1)
  )
  par(op)
}
```

![](domain-energy_files/figure-html/plot-em-energy-1.png)

------------------------------------------------------------------------

## RECS data summary

``` r
fuel_labels <- c("Natural gas", "Electricity", "Oil/other", "Other/missing")
recs_tab <- recs[!is.na(vintage) & !is.na(fuel_grp),
                 .(n = .N,
                   mean_vintage = round(mean(vintage), 2),
                   pct_upgrade  = round(mean(vintage <= 2) * 100, 1)),
                 by = fuel_grp][order(fuel_grp)]
recs_tab[, fuel := fuel_labels[fuel_grp]]
knitr::kable(recs_tab[, .(fuel, n, mean_vintage, pct_upgrade)],
             caption = "RECS 2020 heating equipment by fuel type (pct_upgrade = % oldest vintage)")
```

| fuel          |    n | mean_vintage | pct_upgrade |
|:--------------|-----:|-------------:|------------:|
| Natural gas   | 1625 |         2.39 |        52.7 |
| Electricity   |  979 |         2.62 |        43.8 |
| Oil/other     |  171 |         2.10 |        64.3 |
| Other/missing |  225 |         2.34 |        53.8 |

RECS 2020 heating equipment by fuel type (pct_upgrade = % oldest
vintage)

------------------------------------------------------------------------

## Session info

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
