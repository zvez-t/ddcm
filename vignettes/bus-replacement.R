## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse  = TRUE,
  comment   = "#>",
  fig.width = 7,
  fig.height = 4.5,
  out.width = "100%"
)

## ----load---------------------------------------------------------------------
library(ddcm)
library(data.table)

data(bus_raw)
dt <- copy(bus_raw)
setorder(dt, id, year, month)

## ----glimpse------------------------------------------------------------------
head(dt)

## ----summary-stats------------------------------------------------------------
# Basic summary
cat("Buses        :", length(unique(dt$id)), "\n")
cat("Years        :", paste(range(dt$year), collapse = " – "), "\n")
cat("Miles range  :", paste(round(range(dt$miles) / 1e3, 1), collapse = " – "), "k\n")
cat("Replace rate :", round(mean(dt$replace) * 100, 2), "%\n")

## ----time-index---------------------------------------------------------------
dt[, t := (year - min(year)) * 12L + as.integer(month)]
# Verify every bus has consecutive monthly observations
dt[, t_diff := shift(t, type = "lead") - t, by = id]
stopifnot(all(dt$t_diff == 1L, na.rm = TRUE))
dt[, t_diff := NULL]

## ----discretise---------------------------------------------------------------
n_bins <- 10L

# Inspect the quantile break-points
qs <- quantile(dt$miles, probs = seq(0, 1, by = 1 / n_bins))
cat("Mileage quantile cut-points (thousands of miles):\n")
print(round(qs / 1e3, 1))

## ----recode-choice------------------------------------------------------------
dt[, choice := factor(replace, levels = c(0L, 1L),
                       labels = c("maintain", "replace"))]
cat("Action distribution:\n")
print(table(dt$choice))

## ----util-fn------------------------------------------------------------------
#   theta[1] = mileage cost coefficient  (expected negative)
#   theta[2] = replacement cost          (expected negative)
util_bus <- function(theta, S, K) {
  states <- seq_len(S)      # 1 … S (bin indices, 1 = lowest mileage)
  cbind(
    maintain = theta[1] * states,              # linear mileage disutility
    replace  = rep(theta[1] + theta[2], S)     # reset cost (bin resets to 1)
  )
}

# Sanity check at a plausible parameter value
util_bus(c(cost = -0.5, RC = -5), S = 10L, K = 2L)

## ----start-vals---------------------------------------------------------------
theta_start <- c(cost = -0.5, RC = -5.0)
lower_bounds <- c(-Inf, -Inf)
upper_bounds <- c(0,    0)    # both costs must be non-positive

## ----nfxp-fit, message=TRUE---------------------------------------------------
fit_nfxp <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = n_bins),   # discretise on the fly
  lower      = lower_bounds,
  upper      = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)

## ----nfxp-summary-------------------------------------------------------------
summary(fit_nfxp)

## ----nfxp-coef----------------------------------------------------------------
coef(fit_nfxp)
logLik(fit_nfxp)

## ----ccp-fit, message=TRUE----------------------------------------------------
fit_ccp <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "ccp",
  npl_iter   = 3L,
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)

## ----ccp-summary--------------------------------------------------------------
summary(fit_ccp)

## ----compare-inf, echo=FALSE--------------------------------------------------
tbl <- rbind(
  NFXP = coef(fit_nfxp),
  CCP  = coef(fit_ccp)
)
tbl <- cbind(tbl, logLik = c(as.numeric(logLik(fit_nfxp)),
                              as.numeric(logLik(fit_ccp))))
print(round(tbl, 4))

## ----auto-fit, message=TRUE---------------------------------------------------
fit_auto <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)

cat("Algorithm selected:", fit_auto$algorithm, "\n")
cat("State space size  :", fit_auto$state_space$n_states, "\n")

## ----finite-fit---------------------------------------------------------------
fit_fin <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  horizon    = 50L,
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)
summary(fit_fin)

## ----predict-insample---------------------------------------------------------
p_hat <- predict(fit_nfxp)              # in-sample
cat("Dimensions     :", nrow(p_hat), "x", ncol(p_hat), "\n")
cat("Row-sum check  :", all(abs(rowSums(p_hat) - 1) < 1e-10), "\n")
cat("P(replace) range:", round(range(p_hat[, "replace"]), 4), "\n")

