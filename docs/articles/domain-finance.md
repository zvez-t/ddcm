# Finance: Mortgage Refinancing with HMDA Data

## Overview

### The economic problem

Residential mortgage refinancing is one of the most consequential
financial decisions households make. When market interest rates fall,
homeowners holding fixed-rate mortgages have an incentive to refinance:
by paying a one-time closing cost $`\kappa`$ they lock in a lower rate
and reduce their monthly payment for the remaining life of the loan. But
the decision is not as simple as “refinance whenever rates drop below
your current rate.” A rational, forward-looking borrower recognises that
rates may fall *further*, in which case the optimal strategy is to
*wait* and take advantage of a larger rate reduction. Equally, rates may
*rise*, making the current window the best available opportunity.

This is the classic **option-theoretic** mortgage problem of Campbell
and Cocco (2003) cast as a dynamic discrete choice model. The state
$`s`$ is the spread between the prevailing market rate and the
borrower’s existing mortgage rate. Each period the household chooses:

``` math

V(s) = \max\!\Big\{
  \underbrace{-\kappa + \beta V(0)}_{\text{refinance: pay cost, reset spread to 0}},\;
  \underbrace{-c(s) + \beta \sum_{s'} P(s' | s)\, V(s')}_{\text{wait: pay carrying cost, spread evolves}}
\Big\}
```

where $`c(s)`$ is the period cost of carrying the above-market rate (the
stream of excess interest payments) and $`V(0)`$ is the continuation
value after refinancing resets the spread to zero.

### Why the “refinancing puzzle” requires a dynamic model

The empirical literature on mortgage refinancing documents substantial
*under-refinancing*: many households fail to refinance even when the net
present value of doing so appears strongly positive. Explanations
include inattention, transaction costs, and borrowing constraints. But a
large share of apparent under-refinancing simply reflects **rational
option exercise**: the household is waiting for a larger spread
reduction before paying the fixed cost.

A static model that compares current spread to a fixed threshold cannot
recover the structural cost $`\kappa`$ because it ignores option value.
The NFXP estimator in `ddcm` correctly integrates the full value
function so $`\kappa`$ is identified from the *joint* distribution of
refinancing timing and the interest-rate path — not just from the static
cross-section of who refinanced this quarter.

### Jointly estimating preferences and the rate process

The interest rate spread follows a persistent mean-reverting process. A
common mistake is to treat this process as known (e.g. calibrated from a
time-series model) and then estimate preferences in a second step. This
two-step approach is inconsistent when the rate process is misspecified
— and it usually is. `ddcm`’s **joint transition estimation** extension
estimates structurally the preference parameter $`\kappa`$*and* the
spread-persistence parameter $`\rho`$ simultaneously, so the confidence
intervals for $`\kappa`$ correctly reflect uncertainty about the
interest-rate process.

### Why `ddcm` is the right tool

- **NFXP** embeds the Bellman solution inside the likelihood, ensuring
  that estimated CCPs are internally consistent with the forward-looking
  value function and that $`\kappa`$ is identified from the option-value
  component.
- **Joint transition estimation**
  (`new_transition_model("ordered_logit")`) simultaneously recovers
  preference parameters and an ordered-logit model of spread
  transitions, removing the need to pre-estimate or calibrate the rate
  process separately.
- The `formula`-based utility interface allows interest-rate features
  (spread bin, seasonal indicators) to enter the utility directly
  without writing custom matrix code.

### The data: HMDA 2020 Illinois

The **Home Mortgage Disclosure Act** (HMDA) requires virtually all US
mortgage lenders — banks, credit unions, and non-bank originators — to
report every loan application and origination to the Consumer Financial
Protection Bureau. The resulting public dataset is the most
comprehensive record of US mortgage market activity available.

The `hmda_refi_raw` dataset contains rate/term refinance originations
from the 2020 HMDA Illinois filing, filtered to owner-occupied
conventional loans:

| Variable | Description |
|----|----|
| `rate_spread` | Spread above the Average Prime Offer Rate (APOR), a risk-adjusted benchmark rate published weekly by the CFPB |
| `loan_amount` | Original loan amount (\$000s) |
| `income` | Applicant income (\$000s) |
| `loan_to_value_ratio` | LTV at origination |
| `property_value` | Estimated property value (\$000s) |
| `loan_term` | Loan term in months (typically 360 = 30-year) |
| `tract_minority_population_percent` | Census-tract minority share — a fair-lending control |

The `rate_spread` variable — the APOR spread — is particularly valuable
because it is a *risk-adjusted* measure of how much a borrower pays
above the market rate for a comparable prime loan. It directly maps to
the spread state $`s`$ in the structural model.

------------------------------------------------------------------------

## Data preparation

The raw HMDA dataset records loan-level origination details. The key
engineering step is constructing the *interest-rate spread state* that
drives the household’s refinancing decision. We use HMDA’s `rate_spread`
variable directly: it measures how much each borrower pays above the
APOR benchmark (a risk-adjusted prime rate), so a high value means the
household would benefit substantially from refinancing. The 12 quantile
bins preserve the full within-distribution variation while keeping the
state space manageable for NFXP.

``` r
library(ddcm)
library(data.table)

data("hmda_refi_raw")

cat("Originations:", nrow(hmda_refi_raw), "\n")
#> Originations: 2000
print(head(hmda_refi_raw))
#>    loan_amount rate_spread income loan_to_value_ratio property_value
#>          <num>       <num>  <int>               <num>          <int>
#> 1:      175000       0.709    114              79.070         215000
#> 2:      295000       0.757    100              69.412         425000
#> 3:      155000      -0.027     87              38.462         395000
#> 4:      345000       0.051    163              80.000         435000
#> 5:      155000      -0.102     79              30.000         505000
#> 6:      415000       0.225    138              95.000         435000
#>    tract_minority_population_percent loan_term
#>                                <num>     <int>
#> 1:                             49.96       360
#> 2:                             45.52       240
#> 3:                             14.86       360
#> 4:                              6.36       360
#> 5:                             19.87       360
#> 6:                             45.73       360
```

We construct the interest-rate spread (current rate minus a benchmark)
and discretise it into 12 bins, plus 3 seasonal indicators = 36 combined
states.

``` r
# Use rate_spread directly as the spread variable
hmda_refi_raw[, spread := rate_spread]

# Discretise spread: 12 bins
spread_breaks <- quantile(hmda_refi_raw$spread,
                          probs = seq(0, 1, length.out = 13), na.rm = TRUE)
spread_breaks[1]  <- -Inf; spread_breaks[13] <- Inf
hmda_refi_raw[, spread_bin := as.integer(cut(spread, breaks = spread_breaks,
                                              labels = FALSE, include.lowest = TRUE))]

# Seasonal bins from loan term (proxy for origination cohort)
hmda_refi_raw[, season := ((loan_term %% 12L) %/% 4L) + 1L]
hmda_refi_raw[, season := pmin(season, 3L)]

# Combined state: season × spread_bin
hmda_refi_raw[, state := (season - 1L) * 12L + spread_bin]

cat("Spread bins:", range(hmda_refi_raw$spread_bin, na.rm = TRUE), "\n")
#> Spread bins: 1 12
cat("State range:", range(hmda_refi_raw$state, na.rm = TRUE), "\n")
#> State range: 1 22
cat("Missing states:", sum(is.na(hmda_refi_raw$state)), "\n")
#> Missing states: 287
```

``` r
# Visualise the spread distribution across bins
if (requireNamespace("data.table", quietly = TRUE)) {
  spread_counts <- hmda_refi_raw[!is.na(spread_bin), .N, by = spread_bin][order(spread_bin)]
  barplot(
    spread_counts$N,
    names.arg = spread_counts$spread_bin,
    col  = colorRampPalette(c("#4575b4", "#d73027"))(12),
    main = "Distribution of borrowers across spread bins",
    xlab = "Spread bin (1=lowest spread, 12=highest)",
    ylab = "Number of originations"
  )
}
```

![](domain-finance_files/figure-html/plot-spread-dist-1.png)

------------------------------------------------------------------------

## Utility specification

The utility function embeds the core trade-off of the refinancing
decision: a borrower in a high-spread state pays a large monthly excess
interest cost but also holds a more valuable refinancing option (since
the locked-in rate was set when spreads were high). By parameterising
the waiting cost as proportional to the spread bin, the model can
identify the structural cost parameter `kappa` from which borrowers
refinance and which continue to wait — the revealed-preference logic
that the static NPV comparison misses.

``` r
S_refi  <- 36L   # 12 spread bins × 3 seasons
beta_fn <- 0.997  # monthly discount
kappa   <- 1.2    # fixed refinancing cost (months of payment)

util_fn_refi <- function(theta, S_n, K) {
  u <- matrix(0, S_n, K)
  for (s in seq_len(S_n)) {
    spread_idx <- (s - 1L) %% 12L + 1L
    # Higher spread => higher benefit of waiting (or bigger incentive to refi)
    u[s, 1L] <- -theta["cost_wait"] * spread_idx   # cost of waiting in high-spread state
    u[s, 2L] <- -theta["kappa"]                    # refi cost (independent of state)
  }
  u
}

cat("Utility check (cost_wait=0.05, kappa=1.2), last 4 states:\n")
#> Utility check (cost_wait=0.05, kappa=1.2), last 4 states:
u_check <- util_fn_refi(c(cost_wait = 0.05, kappa = 1.2), S_refi, 2L)
print(round(tail(u_check, 4), 3))
#>        [,1] [,2]
#> [33,] -0.45 -1.2
#> [34,] -0.50 -1.2
#> [35,] -0.55 -1.2
#> [36,] -0.60 -1.2
```

``` r
u_check_full <- util_fn_refi(c(cost_wait = 0.05, kappa = 1.2), S_refi, 2L)
spread_bins  <- (seq_len(S_refi) - 1L) %% 12L + 1L
matplot(
  spread_bins, u_check_full,
  type = "p", pch = c(16, 17),
  col  = c("#4575b4", "#d73027"),
  xlab = "Spread bin",
  ylab = "Per-period utility",
  main = "Utility: wait (blue) vs refinance (red) by spread bin"
)
legend("bottomleft", legend = c("Wait", "Refinance"),
       col = c("#4575b4", "#d73027"), pch = c(16, 17), bty = "n")
```

![](domain-finance_files/figure-html/plot-utility-1.png)

------------------------------------------------------------------------

## Transition matrix calibration

The spread transition matrix encodes the mean-reverting dynamics of
interest rates. When current spreads are high (the borrower is paying
well above market), the process mean-reverts toward the median: spreads
tend to normalise. This mean-reversion structure means there is option
value in waiting when spreads are already close to zero — the rate might
drift back up, eliminating the refinancing incentive. Estimating this
process jointly with preferences (in the next section) avoids the
two-step bias that arises when the rate process is calibrated separately
and then taken as given.

``` r
# Mean-reverting transition for spread states (1-12) × season
make_refi_P <- function(S_n = 36L, rho = 0.7) {
  P <- matrix(0, S_n, S_n)
  for (s in seq_len(S_n)) {
    spread_s   <- (s - 1L) %% 12L + 1L
    season_s   <- (s - 1L) %/% 12L + 1L
    # Mean-reverts toward spread bin 6 (median); season increments by 1
    next_spread <- max(1L, min(12L, round(rho * spread_s + (1 - rho) * 6)))
    next_season <- (season_s %% 3L) + 1L
    next_s      <- (next_season - 1L) * 12L + next_spread
    P[s, next_s] <- 0.7
    # Spread diffusion: some probability of moving ±1 bin
    if (next_spread > 1L)  P[s, (next_season - 1L) * 12L + next_spread - 1L] <- 0.15
    if (next_spread < 12L) P[s, (next_season - 1L) * 12L + next_spread + 1L] <- 0.15
    P[s, ] <- P[s, ] / sum(P[s, ])  # normalise
  }
  P
}

P_refi <- make_refi_P()
cat("P_refi rows sum to 1:", isTRUE(all.equal(rowSums(P_refi), rep(1, 36))), "\n")
#> P_refi rows sum to 1: TRUE
```

``` r
# Show mean-reversion: for each spread bin, where does it go?
spread_P <- matrix(0, 12, 12)
for (sb in 1:12) {
  # Average across seasons
  row_weights <- numeric(12)
  for (seas in 1:3) {
    s_from <- (seas - 1L) * 12L + sb
    for (sb2 in 1:12)
      for (seas2 in 1:3)
        row_weights[sb2] <- row_weights[sb2] + P_refi[s_from, (seas2-1)*12+sb2]
  }
  spread_P[sb, ] <- row_weights / sum(row_weights)
}
image(
  1:12, 1:12, t(spread_P),
  col  = colorRampPalette(c("white", "#2166ac"))(50),
  xlab = "Next spread bin", ylab = "Current spread bin",
  main = "Spread state transition (marginalised over season)"
)
```

![](domain-finance_files/figure-html/plot-transition-1.png)

------------------------------------------------------------------------

## Structural estimation with joint transition

Joint estimation of preferences and the transition model is the cleanest
identification strategy when the interest-rate process may be
misspecified. The ordered-logit transition model parameterises how
spreads evolve as a function of the current state, with the logit
parameters $`\gamma`$ estimated together with the refinancing utility
parameters. The `ddcm` framework handles this through the
[`new_transition_model()`](https://zvez-t.github.io/ddcm/reference/new_transition_model.md)
interface, which augments the likelihood with the transition
log-likelihood and profiles over $`\gamma`$ at each outer-loop
evaluation.

``` r
tm_refi  <- new_transition_model("ordered_logit")
n_gamma  <- gamma_dim(tm_refi, S = S_refi, K = 2L)
cat("Ordered-logit gamma dimension for S=36, K=2:", n_gamma, "\n")
#> Ordered-logit gamma dimension for S=36, K=2: 72
```

``` r
set.seed(2024L)
# Simulate refinancing decisions from calibrated DGP
n_agents <- 200L; T_len <- 12L
state_sim  <- sample.int(S_refi, n_agents, replace = TRUE)
decisions  <- replicate(T_len, {
  d <- rbinom(n_agents, 1L,
              prob = plogis(0.8 - 0.05 * ((state_sim - 1L) %% 12L + 1L)))
  state_sim <<- pmin(S_refi, pmax(1L, state_sim + sample(c(-1L, 0L, 1L),
                                                          n_agents, replace = TRUE,
                                                          prob = c(0.15, 0.70, 0.15))))
  d
})
panel_refi <- data.table(
  id     = rep(seq_len(n_agents), T_len),
  t      = rep(seq_len(T_len), each = n_agents),
  state  = c(t(replicate(T_len, sample.int(S_refi, n_agents, replace = TRUE)))),
  action = c(decisions) + 1L
)

cat("Simulated panel: ", nrow(panel_refi), "rows\n")
#> Simulated panel:  2400 rows
cat("Refi rate:", round(mean(panel_refi$action == 2L), 3), "\n")
#> Refi rate: 0.618
```

``` r
fit_refi <- tryCatch(
  ddcm(
    data             = panel_refi,
    formula          = action ~ state | t,
    util_fn          = util_fn_refi,
    theta_init       = c(cost_wait = 0.05, kappa = 1.2),
    beta             = beta_fn,
    id_var           = "id",
    transition_model = tm_refi,
    gamma_init       = rep(0, n_gamma),
    control          = list(eval.max = 100L, iter.max = 80L)
  ),
  error = function(e) { message("Joint refi: ", conditionMessage(e)); NULL }
)
#> [ddcm] 36 states × 2 actions — selected NFXP estimator.

if (!is.null(fit_refi)) {
  cat("theta:", round(coef(fit_refi, which = "theta"), 3), "\n")
  cat("Log-likelihood:", round(as.numeric(logLik(fit_refi)), 2), "\n")
} else {
  cat("Joint estimation returned NULL — try with larger panel or fewer states.\n")
}
#> theta: 0.05 1.2 
#> Log-likelihood: -31880.79
```

``` r
if (!is.null(fit_refi)) {
  plot(fit_refi)
  plot(fit_refi, type = "policy")
}
```

![](domain-finance_files/figure-html/plot-refi-policy-1.png)![](domain-finance_files/figure-html/plot-refi-policy-2.png)

------------------------------------------------------------------------

## HMDA data calibration summary

``` r
# Summarise HMDA spread distribution calibrating the structural model
stats_tab <- hmda_refi_raw[!is.na(spread_bin), .(
  n        = .N,
  mean_rate = round(mean(rate_spread, na.rm = TRUE), 2),
  p25_rate  = round(quantile(rate_spread, 0.25, na.rm = TRUE), 2),
  p75_rate  = round(quantile(rate_spread, 0.75, na.rm = TRUE), 2)
), by = spread_bin][order(spread_bin)]
knitr::kable(head(stats_tab, 6), caption = "HMDA rate distribution by spread bin")
```

| spread_bin |   n | mean_rate | p25_rate | p75_rate |
|-----------:|----:|----------:|---------:|---------:|
|          1 | 143 |     -0.55 |    -0.60 |    -0.34 |
|          2 | 143 |     -0.14 |    -0.17 |    -0.10 |
|          3 | 143 |     -0.01 |    -0.04 |     0.01 |
|          4 | 142 |      0.09 |     0.06 |     0.12 |
|          5 | 143 |      0.18 |     0.16 |     0.20 |
|          6 | 143 |      0.26 |     0.23 |     0.28 |

HMDA rate distribution by spread bin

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
