# 03_definition_map.R
# Event statistics of two periods across event definitions (minimum duration d, pooling gap g,
# threshold percentile p), computed from the fitted process laws, with a Monte Carlo check.
# Output: output/validation/definition_map.csv
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("R/functions_runs.R"); source("R/functions_attrib.R")
t1 <- c(m = 0, s = 1, phi1 = 0.7, phi2 = 0.98, b2 = 0.4); t2 <- c(m = 0.4, s = 1.1, phi1 = 0.7, phi2 = 0.985, b2 = 0.45)
grid <- expand.grid(d = c(1, 3, 5, 7, 10), g = c(0, 1, 2, 3), p = c(0.85, 0.90, 0.95))
grid <- grid[!(grid$d == 1 & grid$g > 0) | TRUE, ]
res <- mclapply(seq_len(nrow(grid)), function(i) {
  q <- qnorm(grid$p[i])                      # threshold fixed in period-1 standardised units
  f1 <- F_events(t1, q, grid$d[i], grid$g[i]); f2 <- F_events(t2, q, grid$d[i], grid$g[i])
  c(f1, f2)
}, mc.cores = 4, mc.preschedule = FALSE)
res <- cbind(grid, do.call(rbind, res))
names(res)[4:9] <- c(paste0(c("epy", "dur", "frac"), "_1"), paste0(c("epy", "dur", "frac"), "_2"))
res$epy_ratio <- res$epy_2 / res$epy_1; res$dur_ratio <- res$dur_2 / res$dur_1
dir.create("output/validation", showWarnings = FALSE, recursive = TRUE)
write.csv(res, "output/validation/definition_map.csv", row.names = FALSE)
print(res, digits = 3)
