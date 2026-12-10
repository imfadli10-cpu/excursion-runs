# 01c_validate_window.R
# Monte Carlo check of the finite-memory evaluator for strongly persistent two-timescale
# processes typical of daily SST anomalies (d = 5, g = 2, threshold = 90th percentile).
# Output: output/validation/window_mc.csv
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("R/functions_runs.R"); source("R/functions_attrib.R")
pars <- list(c(0.95, 0.997, 0.6), c(0.936, 0.993, 0.39), c(0.9, 0.995, 0.5))
q <- qnorm(0.9); N <- 5e6; B <- 80
RNGkind("L'Ecuyer-CMRG"); set.seed(20261204)
out <- do.call(rbind, lapply(pars, function(p) {
  th <- event_stats_window(twoscale_grid_window(p[1], p[2], p[3], q, r = 0.6), 5, 2)
  sims <- simplify2array(mclapply(1:B, function(b) {
    y <- sim_twoscale(N, p[1], p[2], p[3]); ev <- detect_events(y, q, 5, 2); L <- ev$end - ev$start + 1
    c(365 * nrow(ev) / N, sum(L) / nrow(ev), sum(L) / N) }, mc.cores = 4))
  mc <- rowMeans(sims); se <- apply(sims, 1, sd) / sqrt(B)
  data.frame(phi1 = p[1], phi2 = p[2], b2 = p[3], stat = names(th), theory = th, mc = mc, se = se, z = (mc - th) / se)
}))
write.csv(out, "output/validation/window_mc.csv", row.names = FALSE); print(out, digits = 5)
