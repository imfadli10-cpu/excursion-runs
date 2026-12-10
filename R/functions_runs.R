`%||%` <- function(a, b) if (is.null(a)) b else a
# functions_runs.R
# Event statistics for threshold-defined extremes with a minimum-duration rule and a
# pooling (gap-merging) rule, for a stationary Gaussian AR(1) process, computed with
# a Markov embedding of the event-detection automaton on a Nystrom discretisation of
# the continuous state space.
#
# Event definition (as in Hobday et al. 2016 for marine heatwaves):
#   1. exceedance runs: maximal runs of consecutive days with X_t > u;
#   2. qualifying runs: exceedance runs of length >= d;
#   3. two qualifying runs whose gap (days between the end of the first and the start
#      of the second) is <= g are merged into one event; the event lasts from the start
#      of its first qualifying run to the end of its last.
#
# Detection automaton (state at the end of day t):
#   O(s)     day t is not an exceedance; s = days since the last qualifying run ended,
#            capped at G = g + 1 (G also stands for "no qualifying run yet")
#   R(r, s0) day t is the r-th day (r < d) of an exceedance run; s0 = gap between the
#            last qualifying run and the start of this run, capped at G
#   Q        day t belongs to a qualifying run (run length >= d)
# A new event starts when R(d-1, s0) moves to Q with s0 = G (gap > g); with s0 <= g the
# run is merged and its gap days are added to the event duration.

automaton <- function(d, g) {
  G <- g + 1
  O <- paste0("O", 1:G)
  R <- if (d > 1) as.vector(outer(1:(d - 1), 1:G, function(r, s) paste0("R", r, "_", s))) else character(0)
  st <- c(O, R, "Q")
  K <- length(st); idx <- setNames(seq_len(K), st)
  nxt <- matrix(NA_integer_, K, 2)          # next state for e = 0 (col 1) and e = 1 (col 2)
  ev <- matrix(0, K, 2); dur <- matrix(0, K, 2)
  to_run <- function(s0) {                  # start of an exceedance run after gap s0
    if (d == 1) list(state = "Q", ev = as.numeric(s0 == G), dur = 1 + if (s0 < G) s0 else 0)
    else list(state = paste0("R1_", s0), ev = 0, dur = 0)
  }
  for (s in 1:G) {
    i <- idx[paste0("O", s)]
    nxt[i, 1] <- idx[paste0("O", min(s + 1, G))]
    tr <- to_run(s); nxt[i, 2] <- idx[tr$state]; ev[i, 2] <- tr$ev; dur[i, 2] <- tr$dur
  }
  if (d > 1) for (r in 1:(d - 1)) for (s in 1:G) {
    i <- idx[paste0("R", r, "_", s)]
    nxt[i, 1] <- idx[paste0("O", min(s + r + 1, G))]          # failed run: its days become gap days
    if (r + 1 < d) nxt[i, 2] <- idx[paste0("R", r + 1, "_", s)]
    else {
      nxt[i, 2] <- idx["Q"]
      ev[i, 2] <- as.numeric(s == G)
      dur[i, 2] <- d + if (s < G) s else 0                     # qualifying run, plus merged gap
    }
  }
  i <- idx["Q"]; nxt[i, 1] <- idx["O1"]; nxt[i, 2] <- idx["Q"]; dur[i, 2] <- 1
  list(states = st, nxt = nxt, ev = ev, dur = dur, far = idx[paste0("O", G)])
}

# Nystrom discretisation of the AR(1) transition kernel on [-L, L], split at u so that
# the exceedance indicator is exact on the nodes.
ar1_grid <- function(phi, u, n = 120, L = 8) {
  gl <- statmod::gauss.quad(n, "legendre")
  half <- function(a, b) list(x = (b - a) / 2 * gl$nodes + (a + b) / 2, w = (b - a) / 2 * gl$weights)
  lo <- half(-L, u); hi <- half(u, L)
  x <- c(lo$x, hi$x); w <- c(lo$w, hi$w)
  s <- sqrt(1 - phi^2)
  P <- outer(x, x, function(a, b) dnorm(b, phi * a, s)) * rep(w, each = length(x))
  P <- P / rowSums(P)
  pi_x <- dnorm(x) * w; pi_x <- pi_x / sum(pi_x)
  list(x = x, P = P, pi = pi_x, e = as.integer(x > u))
}

# Exact stationary vector of a discretised transition matrix (the quadrature weights give it
# only approximately, which slows convergence for highly persistent chains).
stationary <- function(P) {
  n <- nrow(P); A <- t(P) - diag(n); A[n, ] <- 1
  v <- solve(A, c(rep(0, n - 1), 1)); v[v < 0] <- 0; v / sum(v)
}

# Long-run event statistics for a Markov state chain (P, pi, e) and the automaton.
# Returns events per 365 days, mean event duration (days) and fraction of event days.
event_stats <- function(chain, d, g, tol = 1e-13, maxit = 2e5) {
  A <- automaton(d, g)
  n <- length(chain$pi); K <- length(A$states)
  if (!isTRUE(chain$sparse)) chain$pi <- stationary(chain$P)
  cp <- function(M) as.matrix(Matrix::crossprod(chain$P, M))
  # joint stationary distribution by power iteration (x-marginal starts at stationarity;
  # the automaton has finite memory, so the iteration ends after a few steps)
  M <- matrix(0, n, K); M[, A$far] <- chain$pi
  e1 <- chain$e == 1
  for (it in seq_len(maxit)) {
    Y <- cp(M)                       # n x K: mass at next x, by previous automaton state
    Mn <- matrix(0, n, K)
    for (k in seq_len(K)) {
      Mn[!e1, A$nxt[k, 1]] <- Mn[!e1, A$nxt[k, 1]] + Y[!e1, k]
      Mn[e1, A$nxt[k, 2]] <- Mn[e1, A$nxt[k, 2]] + Y[e1, k]
    }
    if (max(abs(Mn - M)) < tol) { M <- Mn; break }
    M <- Mn
  }
  Y <- cp(M)
  p1 <- colSums(Y[e1, , drop = FALSE]); p0 <- colSums(Y[!e1, , drop = FALSE])
  ev_rate <- sum(p1 * A$ev[, 2] + p0 * A$ev[, 1])
  dur_rate <- sum(p1 * A$dur[, 2] + p0 * A$dur[, 1])
  c(events_per_year = 365 * ev_rate, mean_duration = dur_rate / ev_rate,
    event_day_fraction = dur_rate, iterations = it)
}

# Two-state Markov chain fitted to the exceedance indicator of the AR(1) process
# (the approximation used by Cancelliere & Salas 2004 and Power & Gillett 2025).
binary_chain <- function(phi, u) {
  p <- 1 - pnorm(u)
  p11 <- mvtnorm::pmvnorm(lower = c(u, u), upper = c(Inf, Inf),
                          corr = matrix(c(1, phi, phi, 1), 2))[1] / p
  p01 <- (p - p * p11) / (1 - p)
  list(P = matrix(c(1 - p01, p01, 1 - p11, p11), 2, byrow = TRUE), pi = c(1 - p, p), e = c(0L, 1L))
}

# Reference implementation of the event definition on a simulated series (used only for
# verification; written independently of the automaton).
detect_events <- function(xs, u, d, g) {
  r <- rle(xs > u)
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  q <- r$values & r$lengths >= d
  s <- starts[q]; e <- ends[q]
  if (!length(s)) return(data.frame(start = integer(0), end = integer(0)))
  cid <- cumsum(c(TRUE, s[-1] - e[-length(e)] - 1 > g))     # new event when the gap exceeds g
  data.frame(start = s[!duplicated(cid)], end = e[!duplicated(cid, fromLast = TRUE)])
}

# Probability mass function of event duration (days), by propagating the joint law of
# (state, automaton, committed duration) from the start of an event until the event can
# no longer be extended (gap > g, automaton state O(G)).
duration_pmf <- function(chain, d, g, Dmax = 400, tol = 1e-12, maxit = 1e5) {
  A <- automaton(d, g); K <- length(A$states); n <- length(chain$pi)
  e1 <- chain$e == 1
  chain$pi <- stationary(chain$P)
  # stationary joint law, then the law of x on days at which a new event starts
  M <- matrix(0, n, K); M[, A$far] <- chain$pi
  for (it in 1:1000) {
    Y <- crossprod(chain$P, M); Mn <- matrix(0, n, K)
    for (k in 1:K) {
      Mn[!e1, A$nxt[k, 1]] <- Mn[!e1, A$nxt[k, 1]] + Y[!e1, k]
      Mn[e1, A$nxt[k, 2]] <- Mn[e1, A$nxt[k, 2]] + Y[e1, k]
    }
    if (max(abs(Mn - M)) < 1e-14) { M <- Mn; break }
    M <- Mn
  }
  Y <- crossprod(chain$P, M)
  start <- rep(0, n)
  for (k in which(A$ev[, 2] == 1)) start[e1] <- start[e1] + Y[e1, k]
  start <- start / sum(start)
  q <- which(A$states == "Q"); far <- A$far
  # mass array: x (n) by automaton state (K) by committed duration (0..Dmax)
  Ms <- array(0, c(n, K, Dmax + 1)); Ms[, q, d + 1] <- start
  pmf <- numeric(Dmax + 1); overflow <- 0
  for (it in seq_len(maxit)) {
    Y <- crossprod(chain$P, matrix(Ms, n))                 # n x (K * (Dmax + 1))
    dim(Y) <- c(n, K, Dmax + 1)
    Mn <- array(0, c(n, K, Dmax + 1))
    for (k in 1:K) for (e in 1:2) {
      rows <- if (e == 2) e1 else !e1
      if (!any(rows)) next
      k2 <- A$nxt[k, e]; add <- A$dur[k, e]
      blk <- matrix(Y[rows, k, ], nrow = sum(rows))            # rows x durations
      if (add > 0) {
        overflow <- overflow + sum(blk[, (Dmax + 2 - add):(Dmax + 1)])
        Mn[rows, k2, (1 + add):(Dmax + 1)] <- Mn[rows, k2, (1 + add):(Dmax + 1)] + blk[, 1:(Dmax + 1 - add)]
      } else Mn[rows, k2, ] <- Mn[rows, k2, ] + blk
    }
    pmf <- pmf + colSums(Mn[, far, ])                      # absorbed: event finished
    Mn[, far, ] <- 0
    Ms <- Mn
    if (sum(Ms) < tol) break
  }
  list(duration = 0:Dmax, pmf = pmf, unresolved = sum(Ms), overflow = overflow, iterations = it)
}

# Non-stationary case: X_t = mu_t + sigma_t * Z_t with Z a stationary Gaussian AR(1) and a
# fixed (e.g. climatological-percentile) threshold u_t, so that exceedance means
# Z_t > c_t = (u_t - mu_t) / sigma_t. The joint law of (Z_t, automaton state) is propagated
# forward in time on daily Gauss-Legendre grids split at c_t. Returns the expected number of
# event starts and of event days (as committed by the automaton) on each day.
event_path <- function(phi, c_t, d, g, n = 80, L = 8) {
  A <- automaton(d, g); K <- length(A$states)
  gl <- statmod::gauss.quad(n, "legendre")
  grid <- function(cc) {
    cc <- min(max(cc, -L + 0.5), L - 0.5)
    lo <- list(x = (cc + L) / 2 * gl$nodes + (cc - L) / 2, w = (cc + L) / 2 * gl$weights)
    hi <- list(x = (L - cc) / 2 * gl$nodes + (L + cc) / 2, w = (L - cc) / 2 * gl$weights)
    list(x = c(lo$x, hi$x), w = c(lo$w, hi$w), e1 = rep(c(FALSE, TRUE), each = n))
  }
  s <- sqrt(1 - phi^2)
  g0 <- grid(c_t[1])
  M <- matrix(0, 2 * n, K)
  p0 <- dnorm(g0$x) * g0$w; M[, A$far] <- p0 / sum(p0)
  # day 1 automaton update
  M1 <- matrix(0, 2 * n, K); M1[!g0$e1, A$nxt[A$far, 1]] <- M[!g0$e1, A$far]; M1[g0$e1, A$nxt[A$far, 2]] <- M[g0$e1, A$far]
  M <- M1; prev <- g0
  Tn <- length(c_t); starts <- numeric(Tn); days <- numeric(Tn)
  for (t in 2:Tn) {
    gt <- grid(c_t[t])
    P <- outer(prev$x, gt$x, function(a, b) dnorm(b, phi * a, s)) * rep(gt$w, each = 2 * n)
    P <- P / rowSums(P)
    Y <- crossprod(P, M)
    Mn <- matrix(0, 2 * n, K)
    for (k in 1:K) {
      Mn[!gt$e1, A$nxt[k, 1]] <- Mn[!gt$e1, A$nxt[k, 1]] + Y[!gt$e1, k]
      Mn[gt$e1, A$nxt[k, 2]] <- Mn[gt$e1, A$nxt[k, 2]] + Y[gt$e1, k]
    }
    p1 <- colSums(Y[gt$e1, , drop = FALSE]); p0 <- colSums(Y[!gt$e1, , drop = FALSE])
    starts[t] <- sum(p1 * A$ev[, 2] + p0 * A$ev[, 1])
    days[t] <- sum(p1 * A$dur[, 2] + p0 * A$dur[, 1])
    M <- Mn; prev <- gt
  }
  data.frame(t = seq_len(Tn), starts = starts, days = days)
}

# Two-timescale persistence: Z_t = a Z1_t + b Z2_t, with independent unit-variance AR(1)
# components Z1 (fast, phi1) and Z2 (slow, phi2), a^2 + b^2 = 1 (b^2 = share of variance in
# the slow component). The chain is built on (Z, Z2) so that the exceedance Z > u is exact
# on the grid.
twoscale_grid <- function(phi1, phi2, b2, u, nz = 40, nw = 40, L = 8, Lw = 6) {
  a <- sqrt(1 - b2); b <- sqrt(b2)
  gl_z <- statmod::gauss.quad(nz, "legendre"); gl_w <- statmod::gauss.quad(nw, "legendre")
  zl <- (u + L) / 2 * gl_z$nodes + (u - L) / 2; wzl <- (u + L) / 2 * gl_z$weights
  zh <- (L - u) / 2 * gl_z$nodes + (L + u) / 2; wzh <- (L - u) / 2 * gl_z$weights
  zs <- c(zl, zh); wz <- c(wzl, wzh)
  ws <- Lw * gl_w$nodes; ww <- Lw * gl_w$weights
  S <- expand.grid(z = zs, w = ws); W <- as.vector(outer(wz, ww))
  z1 <- (S$z - b * S$w) / a
  mz <- a * phi1 * z1 + b * phi2 * S$w; mw <- phi2 * S$w
  vz <- a^2 * (1 - phi1^2) + b^2 * (1 - phi2^2); vw <- 1 - phi2^2; cv <- b * (1 - phi2^2)
  rho <- cv / sqrt(vz * vw)
  dz <- outer(mz, S$z, function(m, x) (x - m) / sqrt(vz))
  dw <- outer(mw, S$w, function(m, x) (x - m) / sqrt(vw))
  P <- exp(-(dz^2 - 2 * rho * dz * dw + dw^2) / (2 * (1 - rho^2))) * rep(W, each = nrow(S))
  P <- P / rowSums(P)
  pi0 <- exp(-(S$z^2 - 2 * b * S$z * S$w + S$w^2) / (2 * (1 - b^2))) * W   # stationary (Z, Z2), corr b
  list(P = P, pi = pi0 / sum(pi0), e = as.integer(S$z > u),
       acf = function(k) (1 - b2) * phi1^k + b2 * phi2^k)
}

# Faster two-timescale chain: composite Gauss-Legendre nodes (panels of width h, k nodes
# each) for the slow component, giving a near-uniform node spacing that resolves its narrow
# transition kernel, and vectorised kernel evaluation.
composite_gl <- function(a, b, h, k) {
  g <- statmod::gauss.quad(k, "legendre"); m <- ceiling((b - a) / h); edges <- seq(a, b, length.out = m + 1)
  hh <- diff(edges)[1]
  list(x = as.vector(outer(hh / 2 * g$nodes, (edges[-1] + edges[-(m + 1)]) / 2, "+")),
       w = rep(hh / 2 * g$weights, m))
}
twoscale_grid_fast <- function(phi1, phi2, b2, u, nz = 20, hw = 0.5, kw = 3, L = 8, Lw = 5.5) {
  a <- sqrt(1 - b2); b <- sqrt(b2)
  gz <- statmod::gauss.quad(nz, "legendre")
  zs <- c((u + L) / 2 * gz$nodes + (u - L) / 2, (L - u) / 2 * gz$nodes + (L + u) / 2)
  wz <- c((u + L) / 2 * gz$weights, (L - u) / 2 * gz$weights)
  gw <- composite_gl(-Lw, Lw, hw, kw); ws <- gw$x; ww <- gw$w; nw <- length(ws)
  Sz <- rep(zs, times = nw); Sw <- rep(ws, each = 2 * nz); W <- rep(wz, times = nw) * rep(ww, each = 2 * nz)
  vz <- a^2 * (1 - phi1^2) + b^2 * (1 - phi2^2); vw <- 1 - phi2^2; rho <- b * (1 - phi2^2) / sqrt(vz * vw)
  mz <- phi1 * (Sz - b * Sw) + b * phi2 * Sw; mw <- phi2 * Sw
  DZ <- outer(-mz, Sz, "+") / sqrt(vz); DW <- outer(-mw, Sw, "+") / sqrt(vw)
  P <- exp(-(DZ * DZ - 2 * rho * DZ * DW + DW * DW) / (2 * (1 - rho^2)))
  P <- sweep(P, 2, W, "*"); P <- P / rowSums(P)
  list(P = P, pi = rep(1 / length(Sz), length(Sz)), e = as.integer(Sz > u))
}

# Maximum-likelihood fit of the two-timescale model y_t = m + U1_t + U2_t with independent
# stationary AR(1) components (phi1 < phi2), using the Kalman filter likelihood with the
# overall scale concentrated out (stats::KalmanLike). Returns m, s (sd), phi1, phi2, b2
# (variance share of the slow component), the negative log-likelihood, and the AR(1) fit.
fit_twoscale <- function(y) {
  y <- as.numeric(y); m0 <- mean(y); yc <- y - m0; n <- length(yc)
  nll <- function(th) {
    p1 <- plogis(th[1]); p2 <- p1 + (1 - p1) * plogis(th[2]); w <- plogis(th[3])
    v <- c(1 - w, w)
    mod <- list(T = diag(c(p1, p2)), Z = c(1, 1), h = 0, V = diag(v * (1 - c(p1, p2)^2)),
                a = c(0, 0), P = diag(v), Pn = diag(v))
    r <- stats::KalmanLike(yc, mod, nit = 0L, update = TRUE)
    val <- n * r$Lik
    attr(val, "s2") <- attr(r, "mod")$s2 %||% NA
    val
  }
  obj <- function(th) { v <- nll(th); if (!is.finite(v)) 1e12 else as.numeric(v) }
  starts <- list(c(qlogis(0.6), qlogis(0.9), qlogis(0.5)), c(qlogis(0.8), qlogis(0.8), qlogis(0.3)),
                 c(qlogis(0.4), qlogis(0.95), qlogis(0.6)), c(qlogis(0.85), qlogis(0.9), qlogis(0.2)))
  best <- NULL
  for (s0 in starts) {
    o <- optim(s0, obj, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12))
    if (is.null(best) || o$value < best$value) best <- o
  }
  th <- best$par; p1 <- plogis(th[1]); p2 <- p1 + (1 - p1) * plogis(th[2]); w <- plogis(th[3])
  v <- c(1 - w, w)
  mod <- list(T = diag(c(p1, p2)), Z = c(1, 1), h = 0, V = diag(v * (1 - c(p1, p2)^2)), a = c(0, 0), P = diag(v), Pn = diag(v))
  r <- stats::KalmanRun(yc, mod, nit = 0L)
  s2 <- r$values[2]                                  # concentrated scale estimate
  ar1 <- sum(yc[-1] * yc[-n]) / sum(yc^2)
  s2 <- unname(s2)
  c(m = m0, s = sqrt(s2), phi1 = p1, phi2 = p2, b2 = w, nll = best$value + 0.5 * n * (log(2 * pi * s2) + 1) - n * 0.5 * log(s2),
    phi_ar1 = ar1)
}

# Event statistics for a fitted two-timescale model (par: m, s, phi1, phi2, b2) and a
# threshold q on the same scale (finite-memory evaluator on the adaptive sparse grid).
# When the fast component carries less than 0.5% of the variance (b2 > B2MAX) the fitted model is
# at the single-timescale boundary; the law is then evaluated for its limit, the AR(1) with phi2.
B2MAX <- 0.995
F_events <- function(par, q, d, g, r = 0.8) {
  if (par[["b2"]] > B2MAX) return(event_stats(ar1_grid(par[["phi2"]], (q - par[["m"]]) / par[["s"]]), d, g)[1:3])
  ch <- twoscale_grid_window(par[["phi1"]], par[["phi2"]], par[["b2"]], (q - par[["m"]]) / par[["s"]], r = r)
  event_stats_window(ch, d, g)
}

# Sparse two-timescale chain. The slow-component kernel has standard deviation
# sqrt(1 - phi2^2), so for phi2 close to one each row of P has non-negligible mass only on a
# narrow band of slow-component nodes. Entries with |standardised slow increment| > 7 (weight
# below exp(-24)) are dropped, P is stored as a sparse matrix ordered slow-node-major, and the
# stationary vector is obtained by a sparse LU solve. This permits fine slow-component grids.
twoscale_grid_sparse <- function(phi1, phi2, b2, u, nz = 16, hw = 0.15, kw = 3, L = 8, Lw = 5.5, cut = 7) {
  a <- sqrt(1 - b2); b <- sqrt(b2)
  gz <- statmod::gauss.quad(nz, "legendre")
  zs <- c((u + L) / 2 * gz$nodes + (u - L) / 2, (L - u) / 2 * gz$nodes + (L + u) / 2)
  wz <- c((u + L) / 2 * gz$weights, (L - u) / 2 * gz$weights)
  gw <- composite_gl(-Lw, Lw, hw, kw); ws <- gw$x; ww <- gw$w; nw <- length(ws); m <- 2 * nz
  vz <- a^2 * (1 - phi1^2) + b^2 * (1 - phi2^2); vw <- 1 - phi2^2; rho <- b * (1 - phi2^2) / sqrt(vz * vw)
  ii <- jj <- xx <- vector("list", nw)
  for (i in seq_len(nw)) {                              # source slow node i, all fast nodes
    dw <- (ws - phi2 * ws[i]) / sqrt(vw); J <- which(abs(dw) <= cut)
    mz <- phi1 * (zs - b * ws[i]) + b * phi2 * ws[i]    # mean of Z' for each source fast node
    DZ <- outer(-mz, rep(zs, times = length(J)), "+") / sqrt(vz)
    DW <- matrix(rep(dw[J], each = m), m, m * length(J), byrow = TRUE)
    K <- exp(-(DZ * DZ - 2 * rho * DZ * DW + DW * DW) / (2 * (1 - rho^2)))
    K <- sweep(K, 2, rep(wz, times = length(J)) * rep(ww[J], each = m), "*"); K <- K / rowSums(K)
    cols <- as.vector(outer(seq_len(m), (J - 1) * m, "+"))
    ii[[i]] <- rep((i - 1) * m + seq_len(m), times = length(cols)); jj[[i]] <- rep(cols, each = m); xx[[i]] <- as.vector(K)
  }
  P <- Matrix::sparseMatrix(i = unlist(ii), j = unlist(jj), x = unlist(xx), dims = c(m * nw, m * nw))
  list(P = P, pi = stationary_sparse(P), e = as.integer(rep(zs, times = nw) > u), sparse = TRUE)
}
stationary_sparse <- function(P) {
  # pi (I - P) = 0 with pi_n = 1: drop the last equation and unknown (keeps A sparse)
  n <- nrow(P); A <- Matrix::Diagonal(n) - P
  B <- Matrix::t(A[-n, -n]); rhs <- -as.vector(A[n, -n])
  v <- c(as.vector(Matrix::solve(B, rhs)), 1); v[v < 0] <- 0; v / sum(v)
}

# Memory of the detection automaton: the automaton state at time t is a function of the last
# memory_length(d, g) exceedance indicators only (d if g = 0, 2d + g - 1 otherwise; verified
# by exhaustive enumeration in R/01b_automaton_memory.R). Event statistics are therefore
# functionals of finite-dimensional marginals of the process.
memory_length <- function(d, g) if (g == 0) d else 2 * d + g - 1

# Event statistics from the finite-memory representation: start from the exact stationary
# law of the process on the grid (quadrature weights times the stationary density), with the
# automaton in its far state, propagate memory_length(d, g) steps and read off the rates of
# event starts and event days on the next transition. No stationary solve is needed.
event_stats_window <- function(chain, d, g) {
  A <- automaton(d, g); K <- length(A$states); n <- length(chain$pi0)
  M <- matrix(0, n, K); M[, A$far] <- chain$pi0; e1 <- chain$e == 1
  step <- function(M) {
    Y <- as.matrix(Matrix::crossprod(chain$P, M)); Mn <- matrix(0, n, K)
    for (k in seq_len(K)) {
      Mn[!e1, A$nxt[k, 1]] <- Mn[!e1, A$nxt[k, 1]] + Y[!e1, k]
      Mn[e1, A$nxt[k, 2]] <- Mn[e1, A$nxt[k, 2]] + Y[e1, k]
    }
    list(M = Mn, Y = Y)
  }
  for (it in seq_len(memory_length(d, g))) M <- step(M)$M
  Y <- step(M)$Y
  p1 <- colSums(Y[e1, , drop = FALSE]); p0 <- colSums(Y[!e1, , drop = FALSE])
  ev_rate <- sum(p1 * A$ev[, 2] + p0 * A$ev[, 1]); dur_rate <- sum(p1 * A$dur[, 2] + p0 * A$dur[, 1])
  c(events_per_year = 365 * ev_rate, mean_duration = dur_rate / ev_rate, event_day_fraction = dur_rate)
}

# Two-timescale chain on (Z, Z2) with composite Gauss-Legendre grids in both coordinates
# (Z split at the threshold u). Node spacing is r times the conditional standard deviation of
# the corresponding one-step kernel, so the grid adapts to the persistence of both
# components; kernel entries beyond `cut` conditional standard deviations are dropped and P
# is sparse. pi0 is the exact stationary density of (Z, Z2) times the quadrature weights.
panel_gl <- function(a, b, h, k = 3) {
  g <- statmod::gauss.quad(k, "legendre"); m <- max(1, ceiling((b - a) / h)); e <- seq(a, b, length.out = m + 1); hh <- (b - a) / m
  list(x = as.vector(outer(hh / 2 * g$nodes, (e[-1] + e[-(m + 1)]) / 2, "+")), w = rep(hh / 2 * g$weights, m))
}
twoscale_grid_window <- function(phi1, phi2, b2, u, r = 0.5, Lz = 5.5, Lw = 5.5, cut = 6, hmax = 0.6) {
  a <- sqrt(1 - b2); b <- sqrt(b2)
  vw <- 1 - phi2^2; vz <- a^2 * (1 - phi1^2) + b^2 * vw; rho <- b * vw / sqrt(vz * vw)
  sz <- sqrt(vz * (1 - rho^2)); sw <- sqrt(vw)                  # conditional sd of Z' | Z2', sd of Z2'
  gl <- panel_gl(-Lz, u, min(hmax, 3 * r * sz)); gh <- panel_gl(u, Lz, min(hmax, 3 * r * sz))
  zs <- c(gl$x, gh$x); wz <- c(gl$w, gh$w); m <- length(zs)
  gw <- panel_gl(-Lw, Lw, min(hmax, 3 * r * sw)); ws <- gw$x; ww <- gw$w; nw <- length(ws)
  ii <- jj <- xx <- vector("list", nw)
  for (k in seq_len(nw)) {                                       # sources with slow node k
    J <- which(abs(ws - phi2 * ws[k]) <= cut * sw)
    mzs <- phi1 * (zs - b * ws[k]) + b * phi2 * ws[k]             # E[Z' | z, w_k]
    # conditional on Z2' = w_l: Z' ~ N(mz + rho*sqrt(vz)*(w_l - phi2 w_k)/sw, sz^2)
    cm <- outer(mzs, rho * sqrt(vz) * (ws[J] - phi2 * ws[k]) / sw, "+")   # m x |J|
    tri <- lapply(seq_along(J), function(l) {
      lo <- findInterval(cm[, l] - cut * sz, zs) + 1; hi <- findInterval(cm[, l] + cut * sz, zs)
      cnt <- pmax(hi - lo + 1, 0); src <- rep(seq_len(m), cnt)
      tz <- unlist(mapply(function(a1, b1) if (b1 >= a1) a1:b1 else integer(0), lo, hi, SIMPLIFY = FALSE))
      dz <- (zs[tz] - cm[src, l]) / sz; dw <- (ws[J[l]] - phi2 * ws[k]) / sw
      cbind(src, tz + (J[l] - 1) * m, exp(-dz^2 / 2 - dw^2 / 2) * wz[tz] * ww[J[l]])
    })
    T3 <- do.call(rbind, tri)
    ii[[k]] <- (k - 1) * m + T3[, 1]; jj[[k]] <- T3[, 2]; xx[[k]] <- T3[, 3]
  }
  P <- Matrix::sparseMatrix(i = unlist(ii), j = unlist(jj), x = unlist(xx), dims = c(m * nw, m * nw))
  P <- Matrix::Diagonal(x = 1 / Matrix::rowSums(P)) %*% P
  Sz <- rep(zs, times = nw); Sw <- rep(ws, each = m)
  pi0 <- exp(-(Sz^2 - 2 * b * Sz * Sw + Sw^2) / (2 * (1 - b2))) * rep(wz, times = nw) * rep(ww, each = m)
  list(P = P, pi0 = pi0 / sum(pi0), e = as.integer(Sz > u), nz = m, nw = nw)
}
