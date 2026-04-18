suppressWarnings(suppressPackageStartupMessages({
  library(ddcm); library(Matrix); library(data.table)
}))
make_bus <- function(S, p_inc = 0.6) {
  r <- c(); co <- c(); v <- c()
  for (s in seq_len(S)) {
    sn <- min(s + 1L, S)
    if (sn == s) { r <- c(r,s); co <- c(co,s); v <- c(v,1.0)
    } else { r <- c(r,s,s); co <- c(co,s,sn); v <- c(v,1-p_inc,p_inc) }
  }
  P0 <- sparseMatrix(i=r, j=co, x=v, dims=c(S,S))
  P1 <- sparseMatrix(i=seq_len(S), j=rep(1L,S), x=rep(1.0,S), dims=c(S,S))
  structure(list("0"=P0,"1"=P1), class=c("ddcm_transitions","list"),
            n_states=S, n_actions=2L, action_levels=c(0L,1L))
}
util_fn <- function(theta, S, K=2L) {
  u <- matrix(0.0,S,K); u[,1L] <- -theta[1L]*seq_len(S); u[,2L] <- -theta[2L]; u
}
sim_bus <- function(P, theta, beta, na, np, seed=1L) {
  set.seed(seed); S <- attr(P,"n_states")
  bel <- bellman_operator(util_fn(theta,S), P, beta=beta, engine="r")
  ccp <- bel$ccp; p <- P[["0"]][1L, 2L]
  rbindlist(lapply(seq_len(na), function(i) {
    sc <- sample(seq_len(S), 1L); st <- integer(np); ac <- integer(np)
    for (t in seq_len(np)) {
      st[t] <- sc; a <- if (runif(1) < ccp[sc,2L]) 1L else 0L; ac[t] <- a
      sc <- if (a==1L) 1L else if (runif(1)<p) min(sc+1L,S) else sc
    }
    data.table(id=i, t=seq_len(np), state_id=st, action=ac)
  }))
}

S <- 50L; P <- make_bus(S); dt <- sim_bus(P, c(0.05,1.0), 0.9, 80L, 40L)
args <- list(dt=dt, P=P, util_fn=util_fn, theta_init=c(0.10,0.50),
             beta=0.9, action_var="action", lower=c(1e-4,1e-4))
ref <- suppressWarnings(do.call(nfxp_solve, c(args,
       list(opts=bellman_opts(engine="r", inner_algo="vfi")))))

# Each config: list(tag, inner_algo, engine, extra opts args as named list)
configs <- list(
  list("Aitken-R",      "aitken",          "r",   list()),
  list("Steffensen-R",  "steffensen",      "r",   list()),
  list("NewtonMPI-R",   "newton_mpi",      "r",   list(k_eval=20L)),
  list("Random-R",      "randomized",      "r",   list(frac=0.5, seed=42L)),
  list("ConcMono-R",    "concave_monotone","r",   list()),
  list("Aitken-C++",    "aitken",          "cpp", list()),
  list("Steffensen-C++","steffensen",      "cpp", list()),
  list("NewtonMPI-C++", "newton_mpi",      "cpp", list(k_eval=20L)),
  list("Random-C++",    "randomized",      "cpp", list(frac=0.5, seed=42L)),
  list("ConcMono-C++",  "concave_monotone","cpp", list())
)
cat(sprintf("  %-16s  %-8s  %-8s  %-10s  %-10s  %s\n",
            "tag","th1","RC","|Dth1|","|DRC|","ok?"))
cat(strrep("-",72),"\n")
for (cfg in configs) {
  tag  <- cfg[[1]]; algo <- cfg[[2]]; eng <- cfg[[3]]; ex <- cfg[[4]]
  opts <- do.call(bellman_opts, c(list(engine=eng, inner_algo=algo), ex))
  f <- suppressWarnings(tryCatch(
    do.call(nfxp_solve, c(args, list(opts=opts))),
    error = function(e) NULL
  ))
  if (is.null(f)) {
    cat(sprintf("  %-16s  ERROR\n", tag))
  } else {
    d1 <- abs(f$theta[1] - ref$theta[1])
    d2 <- abs(f$theta[2] - ref$theta[2])
    ok <- d1 < 0.05 && d2 < 0.05
    cat(sprintf("  %-16s  %-8.4f  %-8.4f  %-10.5f  %-10.5f  %s\n",
                tag, f$theta[1], f$theta[2], d1, d2,
                if (ok) "OK" else "FAIL"))
  }
}

