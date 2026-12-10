# 14_mhw_adequacy.R
# Are the differences between the exact laws and the empirical event statistics within the
# sampling variability of a 22-year record?  For each box and period, the fitted two-timescale
# model and the fitted (lag-1 matched) AR(1) model are simulated over the same number of days
# (nsim replicates, stationary start) and the empirical statistic is located in the simulated
# distribution: z = (observed - simulated mean) / simulated sd, and PIT = P(sim <= observed).
# If a model is adequate, z is approximately standard normal and PIT uniform across boxes.
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
source("R/functions_runs.R")
x <- readRDS("data/mhw_z.rds"); yr <- as.numeric(format(x$date, "%Y"))
per <- list(P1 = yr >= 1982 & yr <= 2003, P2 = yr >= 2004 & yr <= 2025)
q <- qnorm(0.9); d <- 5; g <- 2; nsim <- 500
cache <- "output/mhw/adequacy"; dir.create(cache, showWarnings = FALSE, recursive = TRUE)
st <- c("events_per_year", "mean_duration", "event_day_fraction")
emp_stats <- function(z) {
  ev <- detect_events(z, q, d, g); L <- ev$end - ev$start + 1; ny <- length(z) / 365.25
  c(nrow(ev) / ny, if (nrow(ev)) mean(L) else NA, sum(L) / length(z))
}
ar1_sim <- function(n, phi) as.numeric(stats::filter(rnorm(n, sd = sqrt(1 - phi^2)), phi, "recursive", init = rnorm(1)))
locate <- function(obs, sims) { mu <- colMeans(sims, na.rm = TRUE); sdv <- apply(sims, 2, sd, na.rm = TRUE)
  c(setNames((obs - mu) / sdv, paste0("z_", st)), setNames(colMeans(sweep(sims, 2, obs, "<="), na.rm = TRUE), paste0("pit_", st)),
    setNames(mu, paste0("simmean_", st))) }
one_box <- function(j) {
  f <- file.path(cache, sprintf("box_%04d.rds", j)); if (file.exists(f)) return(readRDS(f))
  o <- readRDS(sprintf("output/mhw/cache/box_%04d.rds", j)); set.seed(20261205 + j); out <- NULL
  for (p in names(per)) {
    n <- sum(per[[p]]); pr <- o[[p]]$par; obs <- o[[p]]$emp
    a <- sqrt(1 - pr[["b2"]]); b <- sqrt(pr[["b2"]])
    two <- t(replicate(nsim, emp_stats(pr[["m"]] + pr[["s"]] * (a * ar1_sim(n, pr[["phi1"]]) + b * ar1_sim(n, pr[["phi2"]])))))
    z <- x$Z[per[[p]], j]; mu <- mean(z); s <- sd(z)
    ar <- t(replicate(nsim, emp_stats(mu + s * ar1_sim(n, o[[p]]$phi_ar1))))
    out <- rbind(out, data.frame(box = j, period = p, model = c("two", "ar1"), rbind(locate(obs, two), locate(obs, ar))))
  }
  saveRDS(out, f); out
}
res <- do.call(rbind, lapply(seq_len(ncol(x$Z)), one_box))
saveRDS(res, "output/mhw/adequacy_results.rds")
summ <- do.call(rbind, lapply(c("two", "ar1"), function(m) { r <- res[res$model == m, ]
  do.call(rbind, lapply(st, function(s) { zz <- r[[paste0("z_", s)]]; pit <- r[[paste0("pit_", s)]]
    data.frame(model = m, stat = s, mean_z = mean(zz, na.rm = TRUE), sd_z = sd(zz, na.rm = TRUE),
               frac_abs_z_gt_1.96 = mean(abs(zz) > 1.96, na.rm = TRUE),
               ks_pit_p = suppressWarnings(ks.test(pit, "punif")$p.value),
               simmean_vs_exact_med_rel = NA) })) }))
two_exact <- do.call(rbind, lapply(seq_len(ncol(x$Z)), function(j) { o <- readRDS(sprintf("output/mhw/cache/box_%04d.rds", j))
  rbind(o$P1$two, o$P2$two) }))
r2 <- res[res$model == "two", ]
summ$simmean_vs_exact_med_rel[summ$model == "two"] <- sapply(seq_along(st), function(k) median((r2[[paste0("simmean_", st[k])]] - two_exact[, k]) / two_exact[, k]))
write.csv(summ, "output/mhw/adequacy_summary.csv", row.names = FALSE); print(summ, digits = 3)
