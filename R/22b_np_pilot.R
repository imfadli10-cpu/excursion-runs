# 22b_np_pilot.R
# Pilot for the rank-Markov chain configuration: 150 random gauge-periods; in-sample error,
# adequacy (200 simulations) and out-of-sample error (fit on first half, evaluate on second half)
# for five candidate configurations. Pre-specified rule: smallest out-of-sample duration error
# among configurations with at most 5% adequacy rejections for mean duration.
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
source("R/functions_runs.R"); source("R/functions_np.R"); library(parallel)
x <- readRDS("data/flow_z.rds"); cut <- as.Date("1997-09-30"); q <- qnorm(0.8); d <- 5; g <- 5
res0 <- readRDS("output/flow/pilot_rows.rds"); set.seed(11); rows <- res0[sample(nrow(res0), 150), c("j", "P")]
stats_ind <- function(e) { ev <- detect_events(e, 0.5, d, g); L <- ev$end - ev$start + 1
  c(epy = nrow(ev) / (length(e) / 365.25), dur = if (nrow(ev)) mean(L) else NA, frac = sum(L) / length(e)) }
aug_chain <- function(z, us, Kz, Km, a, burn = 200) {
  n <- length(z); u <- np_ranks(z); w <- qnorm((rank(z) - 0.5) / n)
  nlo <- min(Kz - 1, max(1, round(Kz * us)))
  br <- c(seq(0, us, length.out = nlo + 1), seq(us, 1, length.out = Kz - nlo + 1)[-1])
  bz <- findInterval(u, br, left.open = TRUE, rightmost.closed = TRUE); bz[bz < 1] <- 1L
  m <- as.numeric(stats::filter(a * w, 1 - a, method = "recursive", init = 0))
  bm <- findInterval(m, quantile(m[-(1:burn)], seq(0, 1, length.out = Km + 1)[-c(1, Km + 1)])) + 1L
  s <- ((bm - 1L) * Kz + bz)[-(1:burn)]; S <- Kz * Km; ns <- length(s)
  C <- matrix(tabulate(s[-ns] + S * (s[-1] - 1L), S * S), S, S)
  keep <- which(rowSums(C) > 0 & colSums(C) > 0)
  repeat { C2 <- C[keep, keep]; k2 <- keep[rowSums(C2) > 0 & colSums(C2) > 0]; if (length(k2) == length(keep)) break; keep <- k2 }
  C <- C[keep, keep]; list(P = C / rowSums(C), pi = rep(1 / length(keep), length(keep)), e = as.integer(((keep - 1) %% Kz + 1) > nlo)) }
sim_chain <- function(ch, n, nsim) { cum <- t(apply(ch$P, 1, cumsum)); cum[, ncol(cum)] <- 1
  pi0 <- stationary(ch$P); s <- sample.int(length(pi0), nsim, replace = TRUE, prob = pi0)
  E <- matrix(0L, n, nsim); E[1, ] <- ch$e[s]
  for (t in 2:n) { s <- 1L + rowSums(runif(nsim) > cum[s, , drop = FALSE]); E[t, ] <- ch$e[s] }
  t(apply(E, 2, stats_ind)) }
cfg <- list(c(40,1,1), c(20,6,0.1), c(20,8,0.05), c(20,8,0.1), c(30,8,0.05))
es <- function(ch) tryCatch(event_stats(ch, d, g)[1:3] * c(365.25/365, 1, 1), error = function(e) rep(NA, 3))
run <- function(i) { set.seed(i); j <- rows$j[i]; P <- rows$P[i]; z <- x$Z[if (P == 1) x$date <= cut else x$date > cut, j]
  h <- floor(length(z) / 2); za <- z[1:h]; zb <- z[(h + 1):length(z)]
  emp <- stats_ind(as.integer(z > q)); eA <- stats_ind(as.integer(za > q)); eB <- stats_ind(as.integer(zb > q))
  r <- lapply(cfg, function(cf) { ch <- aug_chain(z, mean(z <= q), cf[1], cf[2], cf[3]); ins <- es(ch)
    Sm <- sim_chain(ch, length(z), 200); zz <- (emp - colMeans(Sm, na.rm = TRUE)) / apply(Sm, 2, sd, na.rm = TRUE)
    oos <- es(aug_chain(za, mean(za <= q), cf[1], cf[2], cf[3])); c(ins, zz, oos) })
  c(emp, eA, eB, unlist(r)) }
out <- do.call(rbind, mclapply(1:150, run, mc.cores = 3))
saveRDS(out, "output/flow/np_pilot.rds")
for (k in 1:3) { cat(c("epy","dur","frac")[k], "\n")
  cat(sprintf("  empA->B: med %.3f mad %.3f\n", median((out[, 3+k]-out[, 6+k])/out[, 6+k], na.rm=T), median(abs(out[, 3+k]-out[, 6+k])/out[, 6+k], na.rm=T)))
  for (m in seq_along(cfg)) { b <- 9 + 9 * (m - 1); ins <- (out[, b+k]-out[, k])/out[, k]; zz <- out[, b+3+k]; oo <- (out[, b+6+k]-out[, 6+k])/out[, 6+k]
    cat(sprintf("  %-10s in med %6.3f mad %.3f | adeq meanz %5.2f |z|>1.96 %.3f | oos med %6.3f mad %.3f\n", paste(cfg[[m]], collapse="/"),
      median(ins, na.rm=T), median(abs(ins), na.rm=T), mean(zz[is.finite(zz)]), mean(abs(zz[is.finite(zz)]) > 1.96), median(oo, na.rm=T), median(abs(oo), na.rm=T))) } }
