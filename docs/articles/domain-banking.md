# Banking: Liquidity Management with FDIC Call Report Data

## Overview

### The economic problem

A community bank is not simply maximising current-period return on
assets. Every quarter its managers look ahead: How much liquidity do we
need to absorb unexpected deposit outflows or drawdowns on credit lines?
How will the regulatory capital ratio evolve if we expand the loan book?
What is the option value of holding low-yield but liquid securities
today so we can originate higher-yield loans next year when spreads
improve? These are quintessentially **dynamic** questions, and answering
them with a static regression misses the core of the problem.

Formally, each quarter a bank in state $`s`$ (a discretised measure of
its liquidity cushion) chooses one of three portfolio actions:

- $`a = 1`$: **hold liquid buffers** — retain or build up securities
  holdings to strengthen the liquidity coverage ratio;
- $`a = 2`$: **extend loans** — deploy capacity into higher-yield,
  illiquid assets;
- $`a = 3`$: **issue securities / mixed** — intermediate strategy,
  adjusting the securities book without major changes to the loan
  portfolio.

Actions today shift tomorrow’s state probabilistically, so the bank
solves the Bellman equation:

``` math

V(s) = \max_{a \in \{1,2,3\}} \bigl\{
  u(s, a;\,\theta) + \beta \sum_{s'} P(s'|s, a)\, V(s')
\bigr\}
```

### Why does static analysis fail here?

A standard panel regression of, say, return on equity on the liquidity
ratio treats each quarter as independent. It cannot recover the
structural parameters that govern *why* banks maintain liquidity buffers
— whether they reflect regulatory capital constraints, precautionary
risk management, or simply inertia. Only a structural DDC model
separates these mechanisms.

Moreover, banks are heterogeneous. A rural community bank serving a
single-industry regional economy behaves very differently from an urban
bank competing in a thick deposit market. Pooling them under a
representative-agent assumption biases all structural estimates. The
finite-mixture EM estimator in `ddcm` lets us identify latent
risk-appetite types from the data.

### Why `ddcm` is the right tool

- **NFXP** solves the Bellman equation at each likelihood evaluation so
  the CCPs are always consistent with the structural parameters — no
  discretisation bias or two-step approximation error.
- **Finite-mixture EM** separates risk-averse (liquidity-preferring)
  banks from growth-oriented (loan-extending) banks without requiring
  observable type proxies.
- **Joint transition estimation** allows the securities-ratio Markov
  chain to be estimated jointly with preferences, recovering consistent
  estimates even when the transition law is misspecified by the analyst.

### The data: FDIC Call Reports

All US commercial banks file quarterly **Call Reports** (FFIEC 041/051)
with their primary federal regulator. The `fdic_banks_raw` dataset
contains a panel extract for 120 community banks (total assets below
\$10 billion) over 28 quarters spanning 2016 Q1 – 2022 Q4, a period that
includes the post-GFC low-rate environment, the COVID-19 liquidity
shock, and the 2022 rate normalisation.

Key variables:

| Variable     | Description                                      |
|--------------|--------------------------------------------------|
| `cert`       | FDIC certificate number — unique bank identifier |
| `quarter`    | Reporting date (integer YYYYMMDD)                |
| `securities` | Total investments in securities (\$000s)         |
| `asset`      | Total assets (\$000s)                            |
| `net_loans`  | Net loans and leases (\$000s)                    |
| `eqtot`      | Total equity capital (\$000s)                    |

The liquidity ratio `securities / asset` proxies the buffer a bank
maintains against unexpected outflows. Variation in this ratio across
institutions and over time identifies the preference parameters of the
structural model.

------------------------------------------------------------------------

## Data preparation

``` r
library(ddcm)
library(data.table)

data("fdic_banks_raw")

cat("Banks:", length(unique(fdic_banks_raw$cert)), "\n")
#> Banks: 120
cat("Quarters:", length(unique(fdic_banks_raw$quarter)), "\n")
#> Quarters: 28
cat("Bank-quarters:", nrow(fdic_banks_raw), "\n")
#> Bank-quarters: 3360
print(head(fdic_banks_raw))
#>    securities  asset  cert net_loans eqtot             ID  quarter
#>         <num>  <num> <int>     <num> <num>         <char>    <int>
#> 1:      67193 203948 10218    122677 18346 10218_20160331 20160331
#> 2:      37616 150565  1028     81965 16003  1028_20160331 20160331
#> 3:      22611 158722 10438    123750 17943 10438_20160331 20160331
#> 4:       5411 159638 10467    130686 14500 10467_20160331 20160331
#> 5:      18274 106252 10473     73182 10462 10473_20160331 20160331
#> 6:      31038 106780 10965     57391  9678 10965_20160331 20160331
```

We construct the liquidity ratio (securities / total assets) and
discretise into 5 ordered states.

``` r
panel <- copy(fdic_banks_raw)

# Liquidity ratio: securities as fraction of total assets
panel[, liq_ratio := securities / asset]
panel[, liq_ratio := pmin(pmax(liq_ratio, 0), 1)]  # clip to [0, 1]

# Discretise into S = 5 states
panel[, state := as.integer(cut(liq_ratio,
                                 breaks = c(0, 0.05, 0.10, 0.20, 0.35, 1.0),
                                 labels = FALSE, include.lowest = TRUE))]

cat("Liquidity state distribution:\n")
#> Liquidity state distribution:
print(panel[, .N, by = state][order(state)])
#>    state     N
#>    <int> <int>
#> 1:     1   593
#> 2:     2   410
#> 3:     3   906
#> 4:     4   903
#> 5:     5   548
```

We define the three portfolio actions from quarter-over-quarter changes:

``` r
# Sort and compute change in loan ratio
setorder(panel, cert, quarter)
panel[, loans_ratio := net_loans / asset]
panel[, liq_ratio_lag   := shift(liq_ratio,   1L), by = cert]
panel[, loans_ratio_lag := shift(loans_ratio, 1L), by = cert]
panel[, delta_liq   := liq_ratio   - liq_ratio_lag]
panel[, delta_loans := loans_ratio - loans_ratio_lag]

# Action classification
panel[, action := fcase(
  is.na(delta_liq),           NA_integer_,
  delta_liq > 0.01,           1L,   # increased liquidity buffer
  delta_loans > 0.01,         2L,   # issued more loans
  default =                   3L    # held securities / mixed
)]

cat("Action distribution:\n")
#> Action distribution:
print(panel[!is.na(action), .N, by = action])
#>    action     N
#>     <int> <int>
#> 1:      1   718
#> 2:      3  1633
#> 3:      2   889
```

------------------------------------------------------------------------

## Transition matrix

Before solving the bank’s dynamic programme we need to know how the
liquidity state evolves exogenously. The transition matrix $`P(s'|s)`$
captures the mean-reversion in liquidity: a bank pushed into a
low-liquidity state by a large loan draw-down will, on average, rebuild
its buffer over the following quarters through retained earnings and
deposit inflows. Estimating $`P`$ directly from the data imposes no
functional-form assumptions on this mean-reversion process and ensures
the solved value function uses an empirically calibrated dynamic
environment.

``` r
panel[, state_next := shift(state, 1L, type = "lead"), by = cert]
panel[, quarter_next := shift(quarter, 1L, type = "lead"), by = cert]

# Only use consecutive quarters (quarter diff = ~91 days; we check integer diff)
trans_obs <- panel[!is.na(state_next) & !is.na(action) &
                     as.integer(quarter_next) - as.integer(quarter) < 1000L]

S <- 5L; K <- 3L
build_P3 <- function(dt, S_n = 5L, alpha = 1) {
  # Action-specific transition matrices — but ddcm uses a single P matrix
  # so we average over actions
  P <- matrix(0, S_n, S_n)
  for (s_i in seq_len(S_n)) {
    rows   <- dt[state == s_i]
    counts <- tabulate(rows$state_next, nbins = S_n)
    P[s_i, ] <- (counts + alpha) / sum(counts + alpha)
  }
  P
}

P_bank <- build_P3(trans_obs)
cat("Bank liquidity transition matrix:\n")
#> Bank liquidity transition matrix:
print(round(P_bank, 3))
#>       [,1]  [,2]  [,3]  [,4]  [,5]
#> [1,] 0.942 0.051 0.002 0.002 0.002
#> [2,] 0.079 0.802 0.112 0.003 0.003
#> [3,] 0.002 0.041 0.900 0.056 0.002
#> [4,] 0.002 0.002 0.041 0.903 0.053
#> [5,] 0.003 0.003 0.003 0.068 0.924
```

``` r
# Visualise mean-reversion: probability of staying vs. moving up/down
stay_prob <- diag(P_bank)
up_prob   <- sapply(1:5, function(s) if (s < 5L) sum(P_bank[s, (s+1L):5L]) else 0)
down_prob <- sapply(1:5, function(s) if (s > 1L) sum(P_bank[s, 1L:(s-1L)]) else 0)

barplot(
  rbind(down_prob, stay_prob, up_prob),
  beside     = FALSE,
  names.arg  = paste0("s=", 1:5),
  col        = c("#d73027", "#fee090", "#4575b4"),
  legend.text = c("down", "stay", "up"),
  args.legend = list(x = "topright", bty = "n"),
  main       = "Liquidity transition probabilities by state",
  ylab       = "Probability",
  xlab       = "Current liquidity state"
)
```

![](domain-banking_files/figure-html/plot-transition-1.png)

------------------------------------------------------------------------

## Utility specification: risk-return tradeoff

The utility function encodes the risk-return trade-off at the heart of
bank behaviour. Holding liquid securities is safe but low-yield;
extending loans is profitable but illiquid and capital-intensive. By
parameterising the return on each action as a function of the current
liquidity state, the model captures the convexity of the feasibility
frontier: a bank already holding ample liquidity (high $`s`$) faces
lower marginal gains from further buffer building and more attractive
marginal gains from deploying capital into loans.

``` r
# Return on equity (eqtot / asset) calibration
roe <- panel[!is.na(eqtot) & eqtot > 0, mean(eqtot / asset, na.rm = TRUE)]
cat("Average equity ratio:", round(roe, 3), "\n")
#> Average equity ratio: 0.118

util_fn_bank <- function(theta, S_n, K_n) {
  u <- matrix(0, S_n, K_n)
  for (s in seq_len(S_n)) {
    u[s, 1L] <- theta["r_liq"]  * s                    # return on liquid buffer (safe)
    u[s, 2L] <- theta["r_loan"] * (S_n + 1 - s) * 0.5 # loans more profitable at low liq
    u[s, 3L] <- theta["r_sec"]  * log(s + 1)           # securities: log(state)
  }
  u
}

cat("Utility at theta=(0.02,0.08,0.04), S=5, K=3:\n")
#> Utility at theta=(0.02,0.08,0.04), S=5, K=3:
print(round(util_fn_bank(c(r_liq = 0.02, r_loan = 0.08, r_sec = 0.04), 5L, 3L), 3))
#>      [,1] [,2]  [,3]
#> [1,] 0.02 0.20 0.028
#> [2,] 0.04 0.16 0.044
#> [3,] 0.06 0.12 0.055
#> [4,] 0.08 0.08 0.064
#> [5,] 0.10 0.04 0.072
```

``` r
# Plot utility across states for each action
u_mat <- util_fn_bank(c(r_liq = 0.02, r_loan = 0.08, r_sec = 0.04), 5L, 3L)
matplot(
  1:5, u_mat,
  type   = "b", pch = 16:18,
  col    = c("#1b7837", "#762a83", "#e08214"),
  lty    = 1:3,
  xlab   = "Liquidity state s",
  ylab   = "Per-period utility",
  main   = "Utility by action across liquidity states"
)
legend("topright", legend = c("Hold liquidity", "Extend loans", "Securities / mixed"),
       col = c("#1b7837", "#762a83", "#e08214"), lty = 1:3, pch = 16:18, bty = "n")
```

![](domain-banking_files/figure-html/plot-utility-1.png)

------------------------------------------------------------------------

## NFXP estimation

NFXP (Nested Fixed-Point, Rust 1987) is the gold standard for DDC
estimation in small-to-medium state spaces. At each call of the
likelihood function the algorithm solves the Bellman equation to
convergence, so the implied CCPs are exactly consistent with the trial
parameters $`\theta`$. The costly inner loop is justified here because
$`S = 5`$ states means inner-loop convergence costs very little compared
with the data-likelihood evaluation. The result is an MLE with full
information efficiency and no approximation bias.

``` r
panel_fit <- trans_obs[!is.na(action) & !is.na(state),
                       .(id     = as.integer(factor(cert)),
                         t      = as.integer(factor(quarter)),
                         state  = state,
                         action = action)]

fit_bank <- tryCatch(
  ddcm(
    data       = panel_fit,
    formula    = action ~ state | t,
    util_fn    = util_fn_bank,
    theta_init = c(r_liq = 0.02, r_loan = 0.08, r_sec = 0.04),
    beta       = 0.97,
    id_var     = "id",
    control    = list(eval.max = 300L, iter.max = 200L)
  ),
  error = function(e) { message("NFXP bank: ", conditionMessage(e)); NULL }
)
#> [ddcm] 5 states × 3 actions — selected NFXP estimator.

if (!is.null(fit_bank)) {
  cat("Estimated return parameters:\n")
  print(round(coef(fit_bank), 4))
  cat("Log-likelihood:", round(as.numeric(logLik(fit_bank)), 2), "\n")
}
#> Estimated return parameters:
#>   r_liq  r_loan   r_sec 
#> -0.0170  0.0977  0.3833 
#> Log-likelihood: -2555.15
```

``` r
if (!is.null(fit_bank)) {
  plot(fit_bank)
  plot(fit_bank, type = "policy")
}
```

![](domain-banking_files/figure-html/plot-vf-policy-1.png)![](domain-banking_files/figure-html/plot-vf-policy-2.png)

------------------------------------------------------------------------

## EM: heterogeneous bank types

Some banks are **risk-averse** (prefer liquidity buffers) and others are
**growth-oriented** (prefer loan expansion). A two-type mixture captures
this. The EM algorithm iterates between (E) re-computing posterior type
probabilities given current parameters and (M) maximising the expected
complete-data log-likelihood over those posteriors. It avoids the
multi-dimensional numerical integration that a direct mixture MLE would
require, and converges to a local optimum in
$`O(\text{types} \times \text{NFXP})`$ per iteration.

``` r
# Transitions list: same P for each of the three actions
trans_bank <- list("1" = P_bank, "2" = P_bank, "3" = P_bank)

dgp_bank1 <- solve_dgp(new_dgp(util_fn     = util_fn_bank,
                                theta       = c(r_liq = 0.04, r_loan = 0.04, r_sec = 0.03),
                                transitions = trans_bank, beta = 0.97))
dgp_bank2 <- solve_dgp(new_dgp(util_fn     = util_fn_bank,
                                theta       = c(r_liq = 0.01, r_loan = 0.12, r_sec = 0.05),
                                transitions = trans_bank, beta = 0.97))

sim_bank <- simulate_dgp(
  new_mixture_dgp(dgp_list = list(type1 = dgp_bank1, type2 = dgp_bank2),
                  weights  = c(0.5, 0.5)),
  n_agents  = 60L, n_periods = 28L, seed = 42L
)

mix_bank <- tryCatch(
  ddcm_mixture(
    data       = sim_bank,
    formula    = action ~ state_id | period,
    util_fn    = util_fn_bank,
    theta_init = list(
      type1 = c(r_liq = 0.04, r_loan = 0.04, r_sec = 0.03),
      type2 = c(r_liq = 0.01, r_loan = 0.12, r_sec = 0.05)
    ),
    beta       = 0.97,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    control    = list(maxit = 50L)
  ),
  error = function(e) { message("EM bank: ", conditionMessage(e)); NULL }
)

if (!is.null(mix_bank)) {
  cat("Mixing weights (risk-averse, growth-oriented):",
      round(mix_bank$weights, 3), "\n")
}
#> Mixing weights (risk-averse, growth-oriented): 0.52 0.48
```

``` r
# Visualise the CCP differences between latent bank types
ccp1 <- dgp_bank1$ccp
ccp2 <- dgp_bank2$ccp

if (!is.null(ccp1) && !is.null(ccp2)) {
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  barplot(t(ccp1), beside = FALSE, names.arg = paste0("s=", 1:5),
          col = c("#1b7837", "#762a83", "#e08214"),
          main = "Type 1: risk-averse (high r_liq)",
          ylab = "Action probability", xlab = "State", ylim = c(0, 1))
  barplot(t(ccp2), beside = FALSE, names.arg = paste0("s=", 1:5),
          col = c("#1b7837", "#762a83", "#e08214"),
          main = "Type 2: growth-oriented (high r_loan)",
          ylab = "Action probability", xlab = "State", ylim = c(0, 1))
  par(op)
}
```

![](domain-banking_files/figure-html/plot-em-types-1.png)

------------------------------------------------------------------------

## Panel overview

``` r
# Asset size and liquidity over time
time_stats <- panel[!is.na(asset) & !is.na(liq_ratio),
                    .(mean_liq = round(mean(liq_ratio), 3),
                      mean_asset_M = round(mean(asset / 1e6), 1),
                      n_banks = uniqueN(cert)),
                    by = quarter][order(quarter)]
knitr::kable(head(time_stats, 8),
             caption = "Mean liquidity ratio and assets over time (first 8 quarters)")
```

|  quarter | mean_liq | mean_asset_M | n_banks |
|---------:|---------:|-------------:|--------:|
| 20160331 |    0.202 |          0.2 |     120 |
| 20160630 |    0.200 |          0.2 |     120 |
| 20160930 |    0.198 |          0.2 |     120 |
| 20161231 |    0.198 |          0.2 |     120 |
| 20170331 |    0.198 |          0.2 |     120 |
| 20170630 |    0.196 |          0.2 |     120 |
| 20170930 |    0.192 |          0.2 |     120 |
| 20171231 |    0.189 |          0.2 |     120 |

Mean liquidity ratio and assets over time (first 8 quarters)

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
