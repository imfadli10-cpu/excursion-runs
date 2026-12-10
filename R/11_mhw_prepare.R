# 11_mhw_prepare.R
# Standardised SST anomalies for each 5-degree ocean box.
# Climatology (baseline 1982-2011): day-of-year mean and sd from three-harmonic regressions;
# marginal Gaussianisation by the baseline quantiles of the standardised anomaly (linear tails).
# Output: data/mhw_z.rds (date, boxes, Z = days x boxes normal scores)

x <- readRDS("data/oisst_box5_daily.rds")
date <- x$date; doy <- as.numeric(format(date, "%j")); yr <- as.numeric(format(date, "%Y"))
tt <- 2 * pi * (doy - 0.5) / ifelse(yr %% 4 == 0, 366, 365)
H <- cbind(1, sin(tt), cos(tt), sin(2 * tt), cos(2 * tt), sin(3 * tt), cos(3 * tt))
base <- yr <= 2011
keep <- which(x$boxes$ocean_frac >= 0.5 & abs(x$boxes$lat) <= 60 & apply(x$X, 2, min) > -1.2)
Z <- sapply(keep, function(j) {
  y <- x$X[, j]
  bm <- qr.solve(H[base, ], y[base]); r <- y - drop(H %*% bm)
  bs <- qr.solve(H[base, ], log(r[base]^2 + 1e-8))                     # log-variance harmonics
  sd0 <- exp(drop(H %*% bs) / 2); u <- r / sd0
  u <- u / sd(u[base])
  # normal-score map from baseline quantiles, extended linearly beyond the outer 0.5% tails
  pr <- seq(0.005, 0.995, by = 0.005); qu <- quantile(u[base], pr, names = FALSE); qz <- qnorm(pr)
  k <- length(pr); sl <- (qz[k] - qz[k - 10]) / (qu[k] - qu[k - 10]); sr <- (qz[11] - qz[1]) / (qu[11] - qu[1])
  z <- approx(qu, qz, u, ties = mean)$y
  hi <- u > qu[k]; lo <- u < qu[1]
  z[hi] <- qz[k] + sl * (u[hi] - qu[k]); z[lo] <- qz[1] + sr * (u[lo] - qu[1])
  z
})
boxes <- x$boxes[keep, ]
saveRDS(list(date = date, boxes = boxes, Z = Z), "data/mhw_z.rds")
cat("boxes kept:", length(keep), "\n")
