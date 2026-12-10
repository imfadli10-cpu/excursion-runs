# 20_flow_prepare.R
# Streamflow drought data from Caravan v1.6 (Kratzert et al. 2023; Zenodo record 15530022).
# Gauges with >= 95% daily records in each of WY1982-1997 and WY1998-2013 and < 1% zero flow.
# Transformation: log flow; day-of-year mean and sd from three-harmonic regressions over the
# whole window; normal scores from the empirical distribution with linear tails; the sign is
# reversed so that droughts are exceedances of a high threshold. Gaps <= 30 days are filled by
# linear interpolation; gauges with longer gaps are dropped.
# Output: data/flow_z.rds (date, gauges, Z = days x gauges)
suppressPackageStartupMessages({library(data.table); library(parallel)})

cov <- fread("data_raw/caravan/coverage_wy1982_2013.csv")
ids <- cov[pmin(compP1, compP2) >= 0.95 & zero < 0.01, id]
date <- seq(as.IDate("1981-10-01"), as.IDate("2013-09-30"), by = 1)
doy <- as.numeric(format(date, "%j")); yr <- as.numeric(format(date, "%Y"))
tt <- 2 * pi * (doy - 0.5) / ifelse(yr %% 4 == 0, 366, 365)
H <- cbind(1, sin(tt), cos(tt), sin(2 * tt), cos(2 * tt), sin(3 * tt), cos(3 * tt))
one <- function(id) {
  d <- fread(file.path("data_raw/caravan/streamflow", paste0(id, ".csv")), showProgress = FALSE)
  q <- d$streamflow[match(date, as.IDate(d$date))]
  r <- rle(is.na(q)); if (any(r$values & r$lengths > 30)) return(NULL)
  y <- log(pmax(q, 0) + 0.01 * mean(q[q > 0], na.rm = TRUE))         # small offset for near-zero flows
  y <- approx(seq_along(y), y, seq_along(y), rule = 2)$y
  bm <- qr.solve(H, y); res <- y - drop(H %*% bm)
  bs <- qr.solve(H, log(res^2 + 1e-8)); u <- res / exp(drop(H %*% bs) / 2); u <- u / sd(u)
  pr <- seq(0.005, 0.995, by = 0.005); qu <- quantile(u, pr, names = FALSE); qz <- qnorm(pr); k <- length(pr)
  if (any(diff(qu) <= 0)) qu <- qu + seq_along(qu) * 1e-9
  sl <- (qz[k] - qz[k - 10]) / (qu[k] - qu[k - 10]); sr <- (qz[11] - qz[1]) / (qu[11] - qu[1])
  z <- approx(qu, qz, u, ties = mean)$y; hi <- u > qu[k]; lo <- u < qu[1]
  z[hi] <- qz[k] + sl * (u[hi] - qu[k]); z[lo] <- qz[1] + sr * (u[lo] - qu[1])
  -z                                                               # drought = high values
}
Z <- mclapply(ids, one, mc.cores = 2); keep <- !sapply(Z, is.null)
attr_files <- list.files("data_raw/caravan/attributes", pattern = "attributes_other", full.names = TRUE)
att <- rbindlist(lapply(attr_files, fread), fill = TRUE)
g <- att[match(ids[keep], gauge_id), .(gauge_id, gauge_lat, gauge_lon, area, country)]
saveRDS(list(date = date, gauges = g, Z = do.call(cbind, Z[keep])), "data/flow_z.rds")
cat("gauges kept:", sum(keep), "\n")
