pkgname <- "ddc"
source(file.path(R.home("share"), "R", "examples-header.R"))
options(warn = 1)
library('ddc')

base::assign(".oldSearch", base::search(), pos = 'CheckExEnv')
base::assign(".old_wd", base::getwd(), pos = 'CheckExEnv')
cleanEx()
nameEx("build_state_space")
### * build_state_space

flush(stderr()); flush(stdout())

### Name: build_state_space
### Title: Build a discrete state space index
### Aliases: build_state_space

### ** Examples

## Not run: 
##D library(data.table)
##D dt <- data.table(
##D   x_bin = c(1L, 1L, 2L, 2L, 3L),
##D   y_bin = c(1L, 2L, 1L, 2L, 1L)
##D )
##D ss <- build_state_space(dt, state_vars = c("x_bin", "y_bin"))
##D ss$states
##D ss$n_states
## End(Not run)




cleanEx()
nameEx("ddc")
### * ddc

flush(stderr()); flush(stdout())

### Name: ddc
### Title: Estimate a dynamic discrete choice model
### Aliases: ddc

### ** Examples

## Not run: 
##D # Rust (1987) bus-engine replacement — 10 mileage states, 2 actions
##D util_fn <- function(theta, S, K) {
##D   states <- seq_len(S)
##D   cbind(
##D     theta[1] * states,          # maintain: linear mileage cost
##D     theta[1] * 1 + theta[2]     # replace: reset + replacement cost
##D   )
##D }
##D fit <- ddc(
##D   formula    = choice ~ mileage_bin | t,
##D   data       = bus_data,
##D   util_fn    = util_fn,
##D   theta_init = c(cost = -0.05, RC = -1.0),
##D   beta       = 0.9,
##D   id_var     = "bus_id"
##D )
##D summary(fit)
##D predict(fit)[1:5, ]
## End(Not run)




cleanEx()
nameEx("discretize")
### * discretize

flush(stderr()); flush(stdout())

### Name: discretize
### Title: Bin continuous state variables onto a finite grid
### Aliases: discretize

### ** Examples

## Not run: 
##D library(data.table)
##D dt <- data.table(mileage = c(0, 50, 100, 150, 200))
##D discretize(dt, cols = "mileage", breaks = list(mileage = 5L))
## End(Not run)




cleanEx()
nameEx("estimate_transitions")
### * estimate_transitions

flush(stderr()); flush(stdout())

### Name: estimate_transitions
### Title: Estimate empirical transition matrices from panel data
### Aliases: estimate_transitions

### ** Examples

## Not run: 
##D library(data.table)
##D set.seed(1L)
##D dt <- data.table(
##D   id       = rep(1:20, each = 10),
##D   t        = rep(1:10, times = 20),
##D   state_id = sample(1:5, 200, replace = TRUE),
##D   action   = sample(0:1, 200, replace = TRUE)
##D )
##D P <- estimate_transitions(dt, action_var = "action",
##D                            id_var = "id", time_var = "t")
##D P[["0"]]   # 5x5 sparse transition matrix for action = 0
##D rowSums(P[["1"]])  # each observed row sums to 1
## End(Not run)




cleanEx()
nameEx("impute_panel")
### * impute_panel

flush(stderr()); flush(stdout())

### Name: impute_panel
### Title: Impute missing time periods in an unbalanced panel
### Aliases: impute_panel

### ** Examples

## Not run: 
##D library(data.table)
##D dt <- data.table(id = c(1, 1, 1), t = c(1L, 3L, 5L), x = c(10, 30, 50))
##D impute_panel(dt, id_var = "id", time_var = "t")
##D # t = 2 and t = 4 are inserted with x = 20 and x = 40
## End(Not run)




### * <FOOTER>
###
cleanEx()
options(digits = 7L)
base::cat("Time elapsed: ", proc.time() - base::get("ptime", pos = 'CheckExEnv'),"\n")
grDevices::dev.off()
###
### Local variables: ***
### mode: outline-minor ***
### outline-regexp: "\\(> \\)?### [*]+" ***
### End: ***
quit('no')
