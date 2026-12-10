# 25_surrogates.R
# Gaussian surrogate test. For each series (marine heatwave box or streamflow gauge, each
# period), the normal scores of the ranks are phase-randomised (Fourier surrogates: same
# periodogram, hence same sample autocovariance, Gaussian by construction) and the event
# statistics of 100 surrogates are compared with those of the observed series, with the
# threshold at the observed exceedance probability. A systematic difference shows that no
# stationary Gaussian process with the observed autocorrelation reproduces the events, i.e.
# that the dependence of the series is not Gaussian.
# Output: output/surrogates/surrogate_results.rds and surrogate_summary.csv
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("R/functions_runs.R")
NS <- 100; dir.create("output/surrogates", showWarnings = FALSE)
args <- commandArgs(TRUE); ncore <- if (length(args) >= 1) as.integer(args[1]) else 4

stats_z <- function(z, u, d, g) { ev <- detect_events(z, u, d, g); L <- ev$end - ev$start + 1
  c(events_per_year = nrow(ev) / (length(z) / 365.25), mean_duration = if (nrow(ev)) mean(L) else NA, event_day_fraction = sum(L) / length(z)) }
surrogate <- function(w) { n <- length(w); F <- fft(w - mean(w)); k <- 2:ceiling(n / 2); ph <- runif(length(k)) * 2 * pi
  F2 <- F; F2[k] <- Mod(F[k]) * exp(1i * ph); F2[n + 2 - k] <- Conj(F2[k])
  v <- Re(fft(F2, inverse = TRUE)) / n; (v - mean(v)) / sd(v) }
one <- function(z, q, d, g, seed) {
  set.seed(seed); n <- length(z); w <- qnorm((rank(z, ties.method = "first") - 0.5) / n)
  pexc <- mean(z > q); uq <- qnorm(1 - pexc)
  obs <- stats_z(z, q, d, g)
  S <- t(replicate(NS, stats_z(surrogate(w), uq, d, g)))
  c(obs, sur = colMeans(S, na.rm = TRUE), sur_sd = apply(S, 2, sd, na.rm = TRUE))
}
run_set <- function(name, x, per, q, d, g, seed0) {
  jobs <- expand.grid(j = seq_len(ncol(x$Z)), p = names(per))
  RNGkind("Mersenne-Twister")
  r <- mclapply(seq_len(nrow(jobs)), function(i) { z <- x$Z[per[[jobs$p[i]]], jobs$j[i]]
    if (!any(z > q)) return(rep(NA, 9)); one(z, q, d, g, seed0 + i) }, mc.cores = ncore, mc.preschedule = TRUE)
  data.frame(set = name, j = jobs$j, period = jobs$p, do.call(rbind, r))
}
mz <- readRDS("data/mhw_z.rds"); yr <- as.numeric(format(mz$date, "%Y"))
res_m <- run_set("Marine heatwaves", mz, list(P1 = yr <= 2003, P2 = yr >= 2004), qnorm(0.9), 5, 2, 100000)
fz <- readRDS("data/flow_z.rds")
res_f <- run_set("Streamflow droughts", fz, list(P1 = fz$date <= as.Date("1997-09-30"), P2 = fz$date > as.Date("1997-09-30")), qnorm(0.8), 5, 5, 200000)
res <- rbind(res_m, res_f); saveRDS(res, "output/surrogates/surrogate_results.rds")
st <- c("events_per_year", "mean_duration", "event_day_fraction")
summ <- do.call(rbind, lapply(split(res, res$set), function(D) do.call(rbind, lapply(st, function(s) {
  re <- (D[[paste0("sur.", s)]] - D[[s]]) / D[[s]]; re <- re[is.finite(re)]
  zz <- (D[[s]] - D[[paste0("sur.", s)]]) / D[[paste0("sur_sd.", s)]]; zz <- zz[is.finite(zz)]
  data.frame(set = D$set[1], stat = s, n = length(re), median_rel_err = median(re), median_abs_rel_err = median(abs(re)),
             frac_obs_above_sur = mean(zz > 0), frac_abs_z_gt_1.96 = mean(abs(zz) > 1.96)) }))))
write.csv(summ, "output/surrogates/surrogate_summary.csv", row.names = FALSE); print(summ, digits = 3)
