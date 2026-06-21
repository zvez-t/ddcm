# Industrial Organisation: Entry/Exit with CBP Data

## Overview

### The economic problem

Why do some local markets sustain many competing firms while
structurally similar markets support only one or two? Entry and exit in
geographically defined markets is a central question in empirical
industrial organisation, pioneered by Bresnahan and Reiss (1991) and
formalised in the dynamic framework of Ericson and Pakes (1995).

The key analytical challenge is **sunk costs**. Opening a restaurant
requires signing a lease, hiring staff, and investing in kitchen
equipment. None of these costs are fully recoverable upon exit. Because
of this irreversibility, **forward-looking** firms consider not just
today’s profit but the entire future stream of profits — discounted and
probability-weighted over all possible market evolutions — before
deciding to enter or exit. A firm may rationally *stay* even when
current-period profits are negative, if it expects conditions to
improve, or may *continue staying out* even when entry looks marginally
profitable today, to avoid the sunk cost if conditions deteriorate.

This is precisely a **dynamic discrete choice** problem. A firm in
market $`m`$ at time $`t`$ occupies state $`s`$ (market size, proxied by
the establishment count) and chooses to *operate* ($`a = 2`$) or *stay
out / exit* ($`a = 1`$):

``` math

\pi(s, a;\, \theta) = \begin{cases}
  \theta_\delta \cdot s               & a = 1 \text{ (outside option scales with market size)},\\
  \theta_\pi \cdot \log(s) - \theta_F & a = 2 \text{ (operate: log-market profit minus fixed cost)}.
\end{cases}
```

The fixed cost $`\theta_F`$ absorbs both entry costs (for entrants) and
operating overhead (for incumbents). Separately identifying $`\theta_F`$
from $`\theta_\pi`$ requires observing the same markets over time — a
panel — and exploiting the variation in entry and exit rates across
market sizes.

### Why static models fail

A static probit of the entry/exit indicator on current-period
profitability is doubly mis-specified: it ignores the option value of
*waiting* (which makes entry look less attractive than it is) and the
option value of *staying* in a loss-making period (which makes exit look
rarer than it is). Both biases compress the estimated fixed cost toward
zero.

More fundamentally, the static probit cannot identify the fixed cost at
all without data on the specific size of the one-time outlay — data that
are rarely available. The structural DDC model identifies $`\theta_F`$
from *the dynamics*: firms with higher $`\theta_F`$ are more reluctant
to exit after bad shocks and more reluctant to enter after good shocks,
creating identifiable hysteresis in the panel that the dynamic model
exploits.

### Unobserved heterogeneity and the finite mixture

Markets are not homogeneous. A dense urban county with high pedestrian
traffic has a structural competitive advantage over a rural county of
the same population. This unobserved heterogeneity — if ignored —
inflates the estimated fixed cost because the analyst attributes the
rarity of entry to high costs when it reflects low latent profitability.

`ddcm`’s **finite-mixture EM** estimator identifies two latent market
types from the data alone:

- **Type 1 (thin markets):** high fixed costs, low contestability; few
  competitors are viable at any market size.
- **Type 2 (dense markets):** low entry barriers, high contestability;
  competition disciplines incumbent pricing close to marginal cost.

Recovering these types is essential for policy analysis: a subsidy to
small- business entry is efficient in type-2 markets but wasteful in
type-1 markets.

### Why `ddcm` is the right tool

- **NFXP** solves the dynamic programme at every likelihood evaluation,
  so the estimated $`\theta_F`$ is consistent without a two-step bias
  correction.
- **Finite-mixture EM** recovers latent market types jointly with the
  structural parameters — no auxiliary regression or sample-split is
  needed.
- **SBI/[`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md)**
  provides an alternative likelihood-free path when the model is
  extended to strategic interactions (multiple simultaneous entrants)
  where the likelihood becomes intractable.

### The data: County Business Patterns (CBP)

The US Census Bureau’s **County Business Patterns** programme publishes
annual establishment and employment counts at the county × industry
level, derived from the Business Register (the Census frame of all US
employer establishments). CBP data are available back to the 1960s and
are the backbone of most empirical US local-market IO studies.

The `cbp_entry_exit_raw` dataset covers food-service establishments
(NAICS 722: Restaurants and Drinking Places) in six contiguous Midwest
states (Illinois, Indiana, Iowa, Michigan, Ohio, Wisconsin) from 2015 to
2021. Food services are appealing for entry/exit analysis because:

1.  Entry costs are moderate and relatively homogeneous across counties.
2.  Demand is local and well-proxied by population, so market definition
    is unambiguous.
3.  The sector is large enough that suppression under Census
    confidentiality rules is rare.

| Variable | Description                                |
|----------|--------------------------------------------|
| `fips`   | 5-digit county FIPS code                   |
| `year`   | Reference year                             |
| `estab`  | Number of operating establishments         |
| `emp`    | Total employment (top-coded in some cells) |
| `state`  | 2-digit state FIPS                         |
| `county` | 3-digit county FIPS within state           |

The establishment count `estab` is our proxy for market size.
Year-over-year changes in `estab` identify entry and exit flows at the
county level.

------------------------------------------------------------------------

## Data preparation

The CBP reports county-level business statistics for all US counties
annually. We use the establishment count `estab` as a market-size proxy:
larger counts indicate more active, competitive markets. Year-over-year
changes in `estab` serve as the action proxy — growth episodes are coded
as “active / growing” and contraction episodes as “contracting /
exiting”. Discretising `estab` into 10 bins via within-sample quantile
breaks ensures the state space is sufficiently coarse for NFXP while
still capturing the full range of market structures from thin rural
counties to dense metro cores.

``` r
library(ddcm)
library(data.table)

data("cbp_entry_exit_raw")

cat("Counties:", length(unique(cbp_entry_exit_raw$fips)), "\n")
#> Counties: 524
cat("County-years:", nrow(cbp_entry_exit_raw), "\n")
#> County-years: 2618
print(head(cbp_entry_exit_raw))
#>      fips  year estab   emp  state county
#>    <char> <int> <int> <int> <char> <char>
#> 1:  17001  2017   134  2418     17    001
#> 2:  17001  2018   134  2563     17    001
#> 3:  17001  2019   134  2451     17    001
#> 4:  17001  2020   135  2557     17    001
#> 5:  17001  2021   139  2413     17    001
#> 6:  17003  2017    10    73     17    003
```

We bin establishment counts into $`S = 10`$ ordered states representing
market size, calibrated at the 10th–90th percentile range.

``` r
# Remove suppressed counties (estab = 0 or NA)
panel <- cbp_entry_exit_raw[!is.na(estab) & estab > 0L]

# Discretise establishment count into 10 bins
breaks <- quantile(panel$estab, probs = seq(0, 1, length.out = 11), type = 7)
breaks[1] <- 0; breaks[11] <- Inf
panel[, state := as.integer(cut(estab, breaks = breaks, labels = FALSE,
                                include.lowest = TRUE))]

# Action: relative change — enter-like (estab grew) or exit-like (shrank)
setorder(panel, fips, year)
panel[, estab_lag := shift(estab, 1L), by = fips]
panel[, action := fcase(
  is.na(estab_lag),   NA_integer_,
  estab >= estab_lag, 2L,   # "active / growing"
  default =           1L    # "contracting / exiting"
)]

cat("Action distribution:\n")
#> Action distribution:
print(panel[!is.na(action), .N, by = action])
#>    action     N
#>     <int> <int>
#> 1:      2  1213
#> 2:      1   881
```

``` r
state_dist <- panel[!is.na(state), .N, by = state][order(state)]
barplot(
  state_dist$N,
  names.arg = paste0("s=", state_dist$state),
  col       = colorRampPalette(c("#4575b4", "#d73027"))(10),
  main      = "Market-size distribution (establishment count bins)",
  xlab      = "State (1=smallest, 10=largest markets)",
  ylab      = "County-years"
)
```

![](domain-io_files/figure-html/plot-state-dist-1.png)

------------------------------------------------------------------------

## Empirical transition matrix

The transition matrix $`P(s'|s)`$ captures how market size evolves from
year to year. In competitive markets, establishment counts tend to be
persistent with gradual mean-reversion: a county that experiences a boom
typically stays large, but some reversion occurs as competition
intensifies. The Laplace-smoothed estimates avoid zero-probability cells
that would create numerical problems in the NFXP inner loop, while
remaining close to the raw empirical frequencies for states with
abundant observations.

``` r
S <- 10L
panel[, state_next := shift(state, type = "lead"), by = fips]
panel[, year_next  := shift(year,  type = "lead"), by = fips]
trans_obs <- panel[!is.na(state_next) & year_next == year + 1L & !is.na(action)]

build_P_smooth <- function(dt, s_col = "state", sn_col = "state_next",
                           S_n = 10L, alpha = 0.5) {
  P <- matrix(0, S_n, S_n)
  for (s_i in seq_len(S_n)) {
    rows  <- dt[get(s_col) == s_i]
    counts <- tabulate(rows[[sn_col]], nbins = S_n)
    P[s_i, ] <- (counts + alpha) / sum(counts + alpha)
  }
  P
}

P_emp <- build_P_smooth(trans_obs)
cat("Empirical transition matrix (first 4 states):\n")
#> Empirical transition matrix (first 4 states):
print(round(P_emp[1:4, 1:4], 3))
#>       [,1]  [,2]  [,3]  [,4]
#> [1,] 0.890 0.088 0.003 0.003
#> [2,] 0.095 0.761 0.121 0.003
#> [3,] 0.003 0.065 0.873 0.040
#> [4,] 0.003 0.003 0.057 0.829
```

``` r
image(
  1:10, 1:10, t(P_emp),
  col  = colorRampPalette(c("white", "#2166ac"))(50),
  xlab = "Next state s'", ylab = "Current state s",
  main = "Empirical market-size transition matrix"
)
```

![](domain-io_files/figure-html/plot-emp-trans-1.png)

------------------------------------------------------------------------

## Structural estimation: NFXP

The NFXP estimator recovers the three structural parameters
$`(\theta_\delta,
\theta_\pi, \theta_F)`$ from the panel of entry and exit decisions.
Fixed cost $`\theta_F`$ is identified by the *asymmetry* between entry
and exit rates: if firms are more reluctant to exit than to enter,
$`\theta_F`$ must be large enough to justify staying in loss-making
states. NFXP is appropriate here because $`S = 10`$ makes the inner
Bellman loop inexpensive per likelihood call, and the correct
integration over the full value function is important for obtaining
consistent estimates of $`\theta_F`$.

``` r
util_fn_io <- function(theta, S_n, K) {
  u <- matrix(0, S_n, K)
  for (s in seq_len(S_n)) {
    u[s, 1L] <- theta["delta"] * s                            # outside option
    u[s, 2L] <- theta["pi"] * log(s + 1) - theta["FC"]       # operate
  }
  u
}

cat("Utility sanity check:\n")
#> Utility sanity check:
print(round(util_fn_io(c(delta = 0.1, pi = 1.0, FC = 0.5), 10L, 2L), 3))
#>       [,1]  [,2]
#>  [1,]  0.1 0.193
#>  [2,]  0.2 0.599
#>  [3,]  0.3 0.886
#>  [4,]  0.4 1.109
#>  [5,]  0.5 1.292
#>  [6,]  0.6 1.446
#>  [7,]  0.7 1.579
#>  [8,]  0.8 1.697
#>  [9,]  0.9 1.803
#> [10,]  1.0 1.898
```

``` r
panel_fit <- trans_obs[!is.na(action), .(id     = as.integer(factor(fips)),
                                         t      = year,
                                         state  = state,
                                         action = action)]

fit_io <- tryCatch(
  ddcm(
    data       = panel_fit,
    formula    = action ~ state | t,
    util_fn    = util_fn_io,
    theta_init = c(delta = 0.1, pi = 1.0, FC = 0.5),
    beta       = 0.90,
    id_var     = "id",
    control    = list(eval.max = 300L, iter.max = 200L)
  ),
  error = function(e) { message("NFXP: ", conditionMessage(e)); NULL }
)
#> [ddcm] 10 states × 2 actions — selected NFXP estimator.

if (!is.null(fit_io)) {
  cat("Estimated parameters:\n")
  print(round(coef(fit_io), 3))
  cat("Log-likelihood:", round(as.numeric(logLik(fit_io)), 2), "\n")
}
#> Estimated parameters:
#>  delta     pi     FC 
#> -0.045 -0.360 -0.456 
#> Log-likelihood: -1084.39
```

``` r
if (!is.null(fit_io)) {
  plot(fit_io)
  plot(fit_io, type = "policy")
}
```

![](domain-io_files/figure-html/plot-io-policy-1.png)![](domain-io_files/figure-html/plot-io-policy-2.png)

------------------------------------------------------------------------

## Finite-mixture: heterogeneous firm costs

Markets differ in unobserved fixed costs. We estimate a **two-type
mixture** where type 1 has high fixed costs (incumbents in thin markets)
and type 2 has low fixed costs (entrants in dense markets). The EM
algorithm exploits the panel structure: firms assigned high posterior
probability of being type 1 will show more hysteresis (reluctant to exit
even when small), while type-2 firms will exit readily and re-enter
after good shocks. These distinctive patterns in the sequences of
actions identify the types even without direct data on market density or
fixed costs.

``` r
# Use util_fn_io (with theta["FC"]) for both types
P_io <- build_P_smooth(trans_obs)

trans_io <- list("1" = P_io, "2" = P_io)

dgp_io1 <- solve_dgp(new_dgp(util_fn     = util_fn_io,
                               theta       = c(delta = 0.1, pi = 1.0, FC = 2.0),
                               transitions = trans_io, beta = 0.9))
dgp_io2 <- solve_dgp(new_dgp(util_fn     = util_fn_io,
                               theta       = c(delta = 0.1, pi = 1.0, FC = 0.5),
                               transitions = trans_io, beta = 0.9))

sim_io <- simulate_dgp(
  new_mixture_dgp(dgp_list = list(type1 = dgp_io1, type2 = dgp_io2),
                  weights  = c(0.5, 0.5)),
  n_agents  = 80L, n_periods = 7L, seed = 42L
)

mix <- tryCatch(
  ddcm_mixture(
    data       = sim_io,
    formula    = action ~ state_id | period,
    util_fn    = util_fn_io,
    theta_init = list(
      type1 = c(delta = 0.1, pi = 1.0, FC = 2.0),
      type2 = c(delta = 0.1, pi = 1.0, FC = 0.5)
    ),
    beta       = 0.90,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    control    = list(maxit = 50L)
  ),
  error = function(e) { message("Mixture: ", conditionMessage(e)); NULL }
)

if (!is.null(mix)) {
  cat("Estimated mixing weights:", round(mix$weights, 3), "\n")
}
#> Estimated mixing weights: 0.45 0.55
```

``` r
# Plot P(operate) by state for the two DGP types
ccp_io1 <- dgp_io1$ccp
ccp_io2 <- dgp_io2$ccp

if (!is.null(ccp_io1) && !is.null(ccp_io2)) {
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  plot(seq_len(10), ccp_io1[, 2L], type = "b", pch = 16, col = "#762a83",
       ylim = c(0, 1), xlab = "Market state", ylab = "P(operate)",
       main = "Type 1: high fixed cost")
  abline(h = 0.5, lty = 2, col = "grey60")
  plot(seq_len(10), ccp_io2[, 2L], type = "b", pch = 16, col = "#1b7837",
       ylim = c(0, 1), xlab = "Market state", ylab = "P(operate)",
       main = "Type 2: low fixed cost")
  abline(h = 0.5, lty = 2, col = "grey60")
  par(op)
}
```

![](domain-io_files/figure-html/plot-io-mixture-1.png)

------------------------------------------------------------------------

## SBI (simulation-based inference)

When the likelihood is intractable (e.g., with unobserved heterogeneity
and strategic interactions), simulation-based inference is an
alternative. The
[`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md)
function fits a neural posterior estimator; it requires the optional
`torch` package.

``` r
# Requires ddcm with SBI support (torch)
library(torch)
dgp_io <- solve_dgp(new_dgp(util_fn     = util_fn_io,
                              theta       = c(delta = 0.1, pi = 1.0, FC = 0.5),
                              transitions = list("1" = P_emp, "2" = P_emp),
                              beta        = 0.9))
prior_io <- list(
  make_prior("delta", "normal", mean = 0, sd = 1),
  make_prior("FC",    "normal", mean = 0, sd = 1)
)
fit_sbi <- ddcm_sbi(
  dgp             = dgp_io,
  prior           = prior_io,
  n_simulations   = 1000L,
  n_agents        = 100L,
  n_periods       = 40L,
  flow_spec       = list(n_epochs = 50L)
)
```

See the `sbi` vignette for a full walkthrough.

------------------------------------------------------------------------

## Summary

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
