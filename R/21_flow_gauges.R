# 21_flow_gauges.R
# Streamflow droughts (flow below the 20th percentile, minimum duration d = 5, pooling g = 5;
# inter-event-time pooling as in Fleig et al. 2006), WY1982-1997 vs WY1998-2013 (16 years each).
# Per gauge and period: empirical event statistics; predictions of the exact two-timescale law,
# of the exact AR(1) law (lag-1 matched) and of the binary Markov chain approximation
# (transition probabilities estimated from the exceedance indicator); attribution of the
# change to mean, variance and persistence with delta-method standard errors.
# Output: output/flow (one file per gauge), cached per gauge in output/flow/cache
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(parallel))
source("R/functions_runs.R"); source("R/functions_attrib.R")
x <- readRDS("data/flow_z.rds"); yr <- as.numeric(format(x$date, "%Y"))
per <- list(P1 = x$date <= as.Date("1997-09-30"), P2 = x$date > as.Date("1997-09-30"))
q <- qnorm(0.8); d <- 5; g <- 5
cache <- "output/flow/cache"; dir.create(cache, showWarnings = FALSE, recursive = TRUE)
args <- commandArgs(TRUE); ncore <- if (length(args) >= 1) as.integer(args[1]) else 3
idx <- if (length(args) >= 2) eval(parse(text = args[2])) else seq_len(ncol(x$Z))
# attribution (with standard errors) for a stratified random sample of up to 100 gauges per
# country group; model checks for all gauges
grp <- ifelse(x$gauges$country %in% c("England", "Scotland", "Wales", "Great Britain"), "GB",
       ifelse(x$gauges$country %in% c("Austria", "Germany", "Switzerland", "Lichtenstein"), "CE", x$gauges$country))
set.seed(20261204); attr_set <- unlist(lapply(split(seq_along(grp), grp), function(i) if (length(i) <= 100) i else sample(i, 100)))

emp_stats <- function(z) {
  ev <- detect_events(z, q, d, g); L <- ev$end - ev$start + 1; ny <- length(z) / 365.25
  c(events_per_year = nrow(ev) / ny, mean_duration = if (nrow(ev)) mean(L) else NA, event_day_fraction = sum(L) / length(z))
}
binary_emp <- function(z) {
  e <- as.integer(z > q); a <- e[-length(e)]; b <- e[-1]
  if (sum(a == 1) == 0) return(c(events_per_year = 0, mean_duration = NA, event_day_fraction = 0))   # no exceedance
  p01 <- sum(a == 0 & b == 1) / sum(a == 0); p11 <- sum(a == 1 & b == 1) / sum(a == 1)
  P <- matrix(c(1 - p01, p01, 1 - p11, p11), 2, byrow = TRUE)
  ch <- list(P = P, pi = stationary(P), e = c(0L, 1L))
  event_stats(ch, d, g)[1:3]
}
one_box <- function(j) {
  f <- file.path(cache, sprintf("gauge_%04d.rds", j)); if (file.exists(f)) return(readRDS(f))
  out <- list(box = j)
  fits <- list()
  for (p in names(per)) {
    z <- x$Z[per[[p]], j]
    fits[[p]] <- fit_period(z)
    phi_a <- acf(z, lag.max = 1, plot = FALSE)$acf[2]; mu <- mean(z); s <- sd(z)
    out[[p]] <- list(par = fits[[p]]$par, V = fits[[p]]$V, emp = emp_stats(z),
                     two = F_events(fits[[p]]$par, q, d, g),
                     ar1 = event_stats(ar1_grid(phi_a, (q - mu) / s), d, g)[1:3],
                     bin = binary_emp(z), phi_ar1 = phi_a)
  }
  if (j %in% attr_set) out$attr <- attribute(fits$P1, fits$P2, q, d, g)
  saveRDS(out, f); out
}
t0 <- Sys.time()
res <- mclapply(idx, one_box, mc.cores = ncore, mc.preschedule = FALSE)
cat("done", length(res), "boxes in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
