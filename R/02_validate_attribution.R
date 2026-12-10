# 02_validate_attribution.R
# Monte Carlo check of the attribution procedure: bias of the Shapley values and coverage of
# their 95% delta-method intervals, for two 22-year periods of daily data.
# Output: output/validation/attribution_coverage.csv
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("R/functions_runs.R"); source("R/functions_attrib.R")
q <- qnorm(0.9); n <- 22 * 365; d <- 5; g <- 2; R <- as.integer(commandArgs(TRUE)[1]); if (is.na(R)) R <- 200
t1 <- c(m = 0, s = 1, phi1 = 0.7, phi2 = 0.98, b2 = 0.4); t2 <- c(m = 0.4, s = 1.1, phi1 = 0.7, phi2 = 0.985, b2 = 0.45)
truth <- attribute(list(par = t1, V = diag(0, 5)), list(par = t2, V = diag(0, 5)), q, d, g)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261201)
one <- function(r) {
  y1 <- t1[["m"]] + t1[["s"]] * sim_twoscale(n, t1[["phi1"]], t1[["phi2"]], t1[["b2"]])
  y2 <- t2[["m"]] + t2[["s"]] * sim_twoscale(n, t2[["phi1"]], t2[["phi2"]], t2[["b2"]])
  a <- attribute(fit_period(y1), fit_period(y2), q, d, g)
  data.frame(rep = r, component = rep(c(rownames(a$shapley), "total"), 3),
             stat = rep(colnames(a$shapley), each = 4),
             est = c(rbind(a$shapley, a$total)), se = c(rbind(a$se, a$se_total)))
}
# each replicate is cached so the study can be resumed after an interruption
cache <- "output/validation/cache"; dir.create(cache, showWarnings = FALSE, recursive = TRUE)
one_cached <- function(r) { f <- file.path(cache, sprintf("rep_%04d.rds", r))
  if (file.exists(f)) return(readRDS(f))
  set.seed(20261201 + r); out <- one(r); saveRDS(out, f); out }
res <- do.call(rbind, mclapply(seq_len(R), one_cached, mc.cores = 4, mc.preschedule = FALSE))
tr <- data.frame(component = rep(c(rownames(truth$shapley), "total"), 3), stat = rep(colnames(truth$shapley), each = 4),
                 truth = c(rbind(truth$shapley, truth$total)))
res <- merge(res, tr)
res$covered <- abs(res$est - res$truth) <= 1.96 * res$se
summ <- aggregate(cbind(est, se, covered) ~ component + stat + truth, res, mean)
summ$sd_est <- aggregate(est ~ component + stat, res, sd)$est[match(paste(summ$component, summ$stat), paste(aggregate(est ~ component + stat, res, sd)$component, aggregate(est ~ component + stat, res, sd)$stat))]
write.csv(res, "output/validation/attribution_replicates.csv", row.names = FALSE)
write.csv(summ, "output/validation/attribution_coverage.csv", row.names = FALSE)
print(summ, digits = 3)
