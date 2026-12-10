# 03b_definition_map_mc.R
# Monte Carlo check of output/validation/definition_map.csv: 40 blocks of 2e6 days per period.
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("R/functions_runs.R"); source("R/functions_attrib.R")
th <- read.csv("output/validation/definition_map.csv")
t1 <- c(m = 0, s = 1, phi1 = 0.7, phi2 = 0.98, b2 = 0.4); t2 <- c(m = 0.4, s = 1.1, phi1 = 0.7, phi2 = 0.985, b2 = 0.45)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261202)
N <- 2e6; B <- 40
blk <- function(b) {
  out <- NULL
  for (k in 1:2) { tt <- if (k == 1) t1 else t2
    y <- tt[["m"]] + tt[["s"]] * sim_twoscale(N, tt[["phi1"]], tt[["phi2"]], tt[["b2"]])
    v <- t(sapply(seq_len(nrow(th)), function(i) { ev <- detect_events(y, qnorm(th$p[i]), th$d[i], th$g[i])
      L <- ev$end - ev$start + 1; c(365 * nrow(ev) / N, mean(L)) }))
    out <- cbind(out, v) }
  out }
res <- mclapply(1:B, blk, mc.cores = 4)
A <- simplify2array(res)                                   # 60 x 4 x B
mc <- apply(A, c(1, 2), mean); se <- apply(A, c(1, 2), sd) / sqrt(B)
z <- (mc - as.matrix(th[, c("epy_1", "dur_1", "epy_2", "dur_2")])) / se
out <- cbind(th[, 1:3], th[, c("epy_1", "dur_1", "epy_2", "dur_2")], mc = round(mc, 4), z = round(z, 2))
write.csv(out, "output/validation/definition_map_mc.csv", row.names = FALSE)
cat("z summary: mean", round(mean(z), 3), " sd", round(sd(c(z)), 3), " max|z|", round(max(abs(z)), 2), " n", length(z), "\n")
cat("max relative error (%):", round(100 * max(abs(mc / as.matrix(th[, c("epy_1", "dur_1", "epy_2", "dur_2")]) - 1)), 2), "\n")
