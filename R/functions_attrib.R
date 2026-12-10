# functions_attrib.R
# Attribution of a change in event statistics between two periods to changes in the mean,
# the standard deviation and the persistence of a two-timescale Gaussian process, using
# Shapley values over the three factors, with delta-method standard errors.
#
# Period model: y_t = m + s * Z_t, Z a unit-variance two-timescale process (phi1, phi2, b2).
# Events: exceedances of a fixed threshold q, minimum duration d, pooling gap g.


# Fit one period and return estimates and the covariance matrix of (m, s, phi1, phi2, b2)
# from the observed information of the full Gaussian likelihood, computed in the unconstrained
# parametrisation (m, log s, logit phi1, logit of the phi2 increment, logit b2) and mapped back
# by the delta method. The joint matrix keeps the strong correlation between s and b2.
# Exact Gaussian AR(1) maximum likelihood for (m, s, phi), with the covariance matrix from the
# observed information in (m, log s, atanh phi) mapped back by the delta method.
fit_ar1_ml <- function(y) {
  y <- as.numeric(y); n <- length(y)
  nll <- function(x) { m <- x[1]; s2 <- exp(2 * x[2]); ph <- tanh(x[3]); e <- y - m
    0.5 * n * log(2 * pi * s2) + 0.5 * (n - 1) * log(1 - ph^2) +
      (e[1]^2 + sum((e[-1] - ph * e[-n])^2) / (1 - ph^2)) / (2 * s2) }
  e <- y - mean(y); x0 <- c(mean(y), log(sd(y)), atanh(min(0.999, sum(e[-1] * e[-n]) / sum(e^2))))
  op <- optim(x0, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14))
  x <- op$par; Vx <- solve(optimHess(x, nll))
  J <- diag(c(1, exp(x[2]), 1 - tanh(x[3])^2)); V <- J %*% Vx %*% t(J)
  list(par = c(m = x[1], s = exp(x[2]), phi = tanh(x[3])), V = V)
}

# A fit on the single-timescale boundary (b2 > B2MAX or b2 < 1 - B2MAX, or phi2 - phi1 < 1e-3),
# or one at which the observed information of the two-timescale likelihood is not positive
# definite, is not identified as a two-timescale process: the likelihood is flat in the
# directions that separate the two components. Such a period is represented by its exact AR(1) maximum
# likelihood fit, written as (m, s, phi1 = phi2 = phi, b2 = 1); the covariance of (m, s, phi2) is
# the AR(1) one and the unidentified phi1 and b2 carry no variance (the law does not depend on them).
is_single_scale <- function(f) f[["b2"]] > B2MAX || f[["b2"]] < 1 - B2MAX || f[["phi2"]] - f[["phi1"]] < 1e-3
fit_period <- function(y) {
  y <- as.numeric(y); n <- length(y); f <- fit_twoscale(y)
  nm <- c("m", "s", "phi1", "phi2", "b2")
  nll <- function(x) {
    p1 <- plogis(x[3]); p2 <- p1 + (1 - p1) * plogis(x[4]); w <- plogis(x[5]); v <- c(1 - w, w)
    mod <- list(T = diag(c(p1, p2)), Z = c(1, 1), h = 0, V = diag(v * (1 - c(p1, p2)^2)),
                a = c(0, 0), P = diag(v), Pn = diag(v))
    kl <- stats::KalmanLike(y - x[1], mod, nit = 0L)
    s2h <- kl$s2; sumlog <- n * (2 * kl$Lik - log(s2h))
    0.5 * sumlog + 0.5 * n * s2h / exp(2 * x[2]) + n * x[2]
  }
  e2 <- (f[["phi2"]] - f[["phi1"]]) / (1 - f[["phi1"]])
  x <- c(f[["m"]], log(f[["s"]]), qlogis(f[["phi1"]]), qlogis(e2), qlogis(f[["b2"]]))
  H <- if (is_single_scale(f)) NULL else optimHess(x, nll)
  if (is.null(H) || min(eigen(H, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    a <- fit_ar1_ml(y); V <- matrix(0, 5, 5, dimnames = list(nm, nm)); k <- c(1, 2, 4)
    V[k, k] <- a$V
    return(list(par = c(m = a$par[["m"]], s = a$par[["s"]], phi1 = a$par[["phi"]], phi2 = a$par[["phi"]], b2 = 1),
                V = V, n = n, single = TRUE))
  }
  Vx <- tryCatch(solve(H), error = function(e) MASS::ginv(H))
  p1 <- f[["phi1"]]; dp1 <- p1 * (1 - p1); de2 <- e2 * (1 - e2)
  J <- diag(0, 5); J[1, 1] <- 1; J[2, 2] <- f[["s"]]
  J[3:5, 3:5] <- rbind(c(dp1, 0, 0), c(dp1 * (1 - e2), (1 - p1) * de2, 0), c(0, 0, f[["b2"]] * (1 - f[["b2"]])))
  V <- J %*% Vx %*% t(J); dimnames(V) <- list(nm, nm)
  list(par = f[nm], V = V, n = n, single = FALSE)
}

# Shapley decomposition of F(par2) - F(par1) over the factors mean (m), sd (s) and
# persistence (phi1, phi2, b2). stat selects the event statistic (1 = events per year,
# 2 = mean duration, 3 = fraction of event days).
factor_of <- c(m = 1, s = 2, phi1 = 3, phi2 = 3, b2 = 3)
combine <- function(p1, p2, S) { p <- p1; take <- factor_of %in% S; p[take] <- p2[take]; p }
corners <- function() { S <- list(); for (k in 0:7) S[[k + 1]] <- which(bitwAnd(k, c(1, 2, 4)) > 0); S }

shapley_from_values <- function(v) {                 # v: 8 x nstat matrix of F at the corners
  S <- corners(); key <- sapply(S, function(s) paste(sort(s), collapse = ""))
  val <- function(s) v[match(paste(sort(s), collapse = ""), key), ]
  out <- matrix(0, 3, ncol(v), dimnames = list(c("mean", "sd", "persistence"), colnames(v)))
  for (i in 1:3) for (s in S) if (!(i %in% s)) {
    w <- factorial(length(s)) * factorial(3 - length(s) - 1) / factorial(3)
    out[i, ] <- out[i, ] + w * (val(c(s, i)) - val(s))
  }
  out
}

# Delta-method standard errors for the Shapley values and for the total change. Each corner
# value depends on its parameter vector only through c = (q - m)/s, phi1, phi2 and b2, so
# gradients are taken with respect to these four quantities by central differences.
attribute <- function(fit1, fit2, q, d, g, h = c(c = 0.01, phi1 = 0.002, phi2 = 0.0005, b2 = 0.005)) {
  S <- corners(); p1 <- fit1$par; p2 <- fit2$par
  vals <- matrix(NA, 8, 3, dimnames = list(NULL, c("events_per_year", "mean_duration", "event_day_fraction")))
  grads <- vector("list", 8)
  for (k in 1:8) {
    pk <- combine(p1, p2, S[[k]])
    base <- F_events(pk, q, d, g); vals[k, ] <- base
    gr <- matrix(0, 4, 3, dimnames = list(names(h), colnames(vals)))
    hk <- h; hk[["phi2"]] <- min(h[["phi2"]], (1 - pk[["phi2"]]) / 4)        # stay inside phi1 < phi2 < 1
    hk[["phi1"]] <- min(h[["phi1"]], (pk[["phi2"]] - pk[["phi1"]]) / 4)
    hk[["b2"]] <- min(h[["b2"]], pk[["b2"]] / 4, (1 - pk[["b2"]]) / 4)       # stay inside 0 < b2 < 1
    if (pk[["b2"]] <= B2MAX) hk[["b2"]] <- min(hk[["b2"]], (B2MAX - pk[["b2"]]) / 2)
    # at the single-timescale boundary the law does not depend on phi1 or b2 (gradient zero)
    if (pk[["b2"]] > B2MAX) hk[c("phi1", "b2")] <- 0
    for (j in names(h)) {
      if (hk[[j]] < 1e-7) next
      up <- dn <- pk
      if (j == "c") { up[["m"]] <- pk[["m"]] - hk[[j]] * pk[["s"]]; dn[["m"]] <- pk[["m"]] + hk[[j]] * pk[["s"]] }
      else { up[[j]] <- pk[[j]] + hk[[j]]; dn[[j]] <- pk[[j]] - hk[[j]] }
      gr[j, ] <- (F_events(up, q, d, g) - F_events(dn, q, d, g)) / (2 * hk[[j]])
    }
    grads[[k]] <- list(par = pk, gr = gr)
  }
  sh <- shapley_from_values(vals)
  # gradient of every Shapley value with respect to the 10 parameters (period 1, period 2)
  pn <- c("m", "s", "phi1", "phi2", "b2")
  Jfull <- array(0, c(3, 3, 10), dimnames = list(rownames(sh), colnames(sh), c(paste0(pn, "_1"), paste0(pn, "_2"))))
  Jtot <- matrix(0, 3, 10)
  key <- sapply(S, function(s) paste(sort(s), collapse = ""))
  for (k in 1:8) {
    pk <- grads[[k]]$par; gr <- grads[[k]]$gr
    cval <- (q - pk[["m"]]) / pk[["s"]]
    dpar <- rbind(m = -gr["c", ] / pk[["s"]], s = -gr["c", ] * cval / pk[["s"]],
                  phi1 = gr["phi1", ], phi2 = gr["phi2", ], b2 = gr["b2", ])
    from2 <- factor_of %in% S[[k]]
    cols <- ifelse(from2, 5, 0) + 1:5
    # weight of corner k in each Shapley value
    for (i in 1:3) {
      wk <- 0
      for (s in S) if (!(i %in% s)) {
        w <- factorial(length(s)) * factorial(2 - length(s)) / 6
        if (paste(sort(c(s, i)), collapse = "") == key[k]) wk <- wk + w
        if (paste(sort(s), collapse = "") == key[k]) wk <- wk - w
      }
      for (st in 1:3) Jfull[i, st, cols] <- Jfull[i, st, cols] + wk * dpar[, st]
    }
    if (k == 8) Jtot[, 6:10] <- t(dpar)
    if (k == 1) Jtot[, 1:5] <- -t(dpar)
  }
  V <- matrix(0, 10, 10); V[1:5, 1:5] <- fit1$V; V[6:10, 6:10] <- fit2$V
  se <- apply(Jfull, c(1, 2), function(j) sqrt(drop(t(j) %*% V %*% j)))
  se_tot <- sqrt(rowSums((Jtot %*% V) * Jtot))
  list(values = vals, shapley = sh, se = se, total = vals[8, ] - vals[1, ], se_total = se_tot)
}

# Simulate a unit-variance two-timescale process of length n
sim_twoscale <- function(n, phi1, phi2, b2) {
  z1 <- stats::filter(rnorm(n) * sqrt(1 - phi1^2), phi1, method = "recursive", init = rnorm(1))
  z2 <- stats::filter(rnorm(n) * sqrt(1 - phi2^2), phi2, method = "recursive", init = rnorm(1))
  sqrt(1 - b2) * as.numeric(z1) + sqrt(b2) * as.numeric(z2)
}
