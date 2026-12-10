# 23_flow_np.R
# Streamflow droughts under the nonparametric (empirical rank-Markov) event law.
# Per gauge and period: exact event statistics of the empirical augmented rank chain (20 rank
# classes x 8 classes of a slow memory variable, smoothing a = 0.1; see np_chain) and
# a parametric-bootstrap adequacy check (500 series of the observed length simulated from the
# fitted chain); per gauge: two-factor Shapley attribution of the change WY1982-1997 ->
# WY1998-2013 to the marginal distribution and to the rank dynamics, with moving-block
# bootstrap standard errors (B = 500, one-year blocks).
# Usage: Rscript R/23_flow_np.R [ncores] [gauge index expression]
# Output: output/flow/np_cache/gauge_####.rds
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("R/functions_runs.R"); source("R/functions_np.R")
x <- readRDS("data/flow_z.rds")
per <- list(P1 = x$date <= as.Date("1997-09-30"), P2 = x$date > as.Date("1997-09-30"))
q <- qnorm(0.8); d <- 5; g <- 5; K <- 20; Km <- 8; a <- 0.1; B <- 500; NSIM <- 500
cache <- "output/flow/np_cache"; dir.create(cache, showWarnings = FALSE, recursive = TRUE)
args <- commandArgs(TRUE); ncore <- if (length(args) >= 1) as.integer(args[1]) else 3
idx <- if (length(args) >= 2) eval(parse(text = args[2])) else seq_len(ncol(x$Z))

stats_ind <- function(e) {                       # event statistics of a 0/1 exceedance series
  ev <- detect_events(e, 0.5, d, g); L <- ev$end - ev$start + 1
  c(events_per_year = nrow(ev) / (length(e) / 365.25), mean_duration = if (nrow(ev)) mean(L) else NA,
    event_day_fraction = sum(L) / length(e))
}

sim_chain <- function(ch, n, nsim) {             # nsim independent stationary paths, n days each
  cum <- t(apply(ch$P, 1, cumsum)); cum[, ncol(cum)] <- 1
  pi0 <- stationary(ch$P); K <- length(pi0)
  s <- sample.int(K, nsim, replace = TRUE, prob = pi0)
  E <- matrix(0L, n, nsim); E[1, ] <- ch$e[s]
  for (t in 2:n) { s <- 1L + rowSums(runif(nsim) > cum[s, , drop = FALSE]); E[t, ] <- ch$e[s] }
  t(apply(E, 2, stats_ind))
}

one_gauge <- function(j) {
  f <- file.path(cache, sprintf("gauge_%04d.rds", j)); if (file.exists(f)) return(invisible(NULL))
  set.seed(j)
  out <- list(gauge = j)
  for (p in names(per)) {
    z <- x$Z[per[[p]], j]; ustar <- mean(z <= q)
    emp <- stats_ind(as.integer(z > q))
    if (ustar >= 1) { out[[p]] <- list(emp = emp, np = c(0, NA, 0), adequacy = NULL); next }
    ch <- np_chain(np_ranks(z), ustar, K, Km, a)
    np <- event_stats(ch, d, g)[1:3]; np[1] <- np[1] * 365.25 / 365
    S <- sim_chain(ch, length(z), NSIM)
    adq <- rbind(sim_mean = colMeans(S, na.rm = TRUE), sim_sd = apply(S, 2, sd, na.rm = TRUE),
                 z = (emp - colMeans(S, na.rm = TRUE)) / apply(S, 2, sd, na.rm = TRUE),
                 pit = sapply(1:3, function(k) mean(S[, k] < emp[k], na.rm = TRUE) + 0.5 * mean(S[, k] == emp[k], na.rm = TRUE)))
    out[[p]] <- list(emp = emp, np = np, adequacy = adq)
  }
  out$attr <- np_attrib(x$Z[per$P1, j], x$Z[per$P2, j], q, d, g, K = K, Km = Km, a = a, B = B, seed = j)
  saveRDS(out, f); invisible(NULL)
}

t0 <- Sys.time()
invisible(mclapply(idx, function(j) tryCatch(one_gauge(j), error = function(e) message("gauge ", j, ": ", conditionMessage(e))),
                   mc.cores = ncore, mc.preschedule = FALSE))
cat("done", length(idx), "gauges in", format(Sys.time() - t0), "; cached:", length(list.files(cache)), "\n")
