# functions_np.R
# Nonparametric (empirical Markov) version of the exact event law and of the attribution.
# The process is described by its marginal distribution F and by its dependence, the Markov
# transition law of the ranks U_t = F(Z_t) (a copula chain). The rank dynamics are represented by an empirical
# Markov chain on an augmented rank state (np_chain), with a class boundary at the threshold
# rank u* = F(q), so that the exceedance indicator is a function of the state. The exact event law then follows from the
# detection automaton (event_stats). Combining the marginal of one period with the rank dynamics
# of the other gives the counterfactual laws used in a two-factor Shapley attribution.
# Requires functions_runs.R.

# rank values in (0, 1]; ties share the largest rank, so that u > F_n(q) <=> z > q
np_ranks <- function(z) rank(z, ties.method = "max") / length(z)

# Communicating class of a count matrix C that carries the most observed transitions; restricting
# the empirical chain to it gives an irreducible chain (rare states visited only at the start or
# reached only once are dropped).
main_class <- function(C) {
  S <- nrow(C); A <- (C > 0) | diag(S) > 0
  R <- A; repeat { R2 <- (R %*% R) > 0; if (all(R2 == R)) break; R <- R2 }
  comm <- R & t(R); cls <- apply(comm, 1, function(r) paste(which(r), collapse = ","))
  w <- tapply(rowSums(C), cls, sum); best <- names(w)[which.max(w)]
  which(cls == best)
}

# Empirical Markov chain on an augmented rank state. The state is (class of the current rank,
# class of a slow memory variable). Ranks are cut into Kz equal-probability classes with a
# boundary at the threshold rank ustar. The memory variable is the exponentially weighted
# average m_t = (1 - a) m_{t-1} + a w_t of the normal scores w_t of the ranks, cut into Km
# equal-probability classes. Both coordinates are functions of the ranks only, so the chain
# describes the dependence (copula) of the series and not its marginal distribution.
# Km = 1 gives the first-order rank chain. Transition probabilities are empirical frequencies;
# the chain is restricted to its main communicating class (main_class), so it is irreducible.
np_chain <- function(u, ustar, K = 20, Km = 8, a = 0.1, burn = 200) {
  n <- length(u); nlo <- min(K - 1, max(1, round(K * ustar)))
  br <- c(seq(0, ustar, length.out = nlo + 1), seq(ustar, 1, length.out = K - nlo + 1)[-1])
  bz <- findInterval(u, br, left.open = TRUE, rightmost.closed = TRUE); bz[bz < 1] <- 1L
  if (Km > 1) {
    w <- qnorm((rank(u) - 0.5) / n)
    m <- as.numeric(stats::filter(a * w, 1 - a, method = "recursive", init = 0))
    bm <- findInterval(m, quantile(m[-(1:burn)], seq(0, 1, length.out = Km + 1)[-c(1, Km + 1)])) + 1L
    s <- ((bm - 1L) * K + bz)[-(1:burn)]
  } else s <- bz
  S <- K * Km; ns <- length(s)
  C <- matrix(tabulate(s[-ns] + S * (s[-1] - 1L), S * S), S, S)
  keep <- main_class(C)
  C <- C[keep, keep, drop = FALSE]
  list(P = C / rowSums(C), pi = rep(1 / length(keep), length(keep)), e = as.integer(((keep - 1L) %% K + 1L) > nlo))
}

# exact event statistics for marginal taken from zF and rank dynamics taken from zC
np_value <- function(zF, zC, q, d, g, K = 20, Km = 8, a = 0.1) {
  ustar <- mean(zF <= q)
  if (ustar >= 1) return(c(events_per_year = 0, mean_duration = NA, event_day_fraction = 0))
  s <- event_stats(np_chain(np_ranks(zC), ustar, K, Km, a), d, g)[1:3]
  s[1] <- s[1] * 365.25 / 365                                       # events per calendar year
  s
}

# two-factor Shapley attribution of the change between periods (z1 -> z2) to the marginal
# distribution and to the rank dynamics (dependence)
np_attrib_point <- function(z1, z2, q, d, g, ...) {
  v11 <- np_value(z1, z1, q, d, g, ...); v22 <- np_value(z2, z2, q, d, g, ...)
  v21 <- np_value(z2, z1, q, d, g, ...); v12 <- np_value(z1, z2, q, d, g, ...)
  rbind(P1 = v11, P2 = v22, change = v22 - v11,
        marginal = 0.5 * ((v21 - v11) + (v22 - v12)),
        dependence = 0.5 * ((v12 - v11) + (v22 - v21)))
}

# moving-block bootstrap (blocks of blen days, each period resampled independently)
mbb <- function(z, blen = 365) {
  n <- length(z); nb <- ceiling(n / blen)
  st <- sample.int(n - blen + 1, nb, replace = TRUE)
  z[as.vector(outer(0:(blen - 1), st, "+"))][seq_len(n)]
}

np_attrib <- function(z1, z2, q, d, g, ..., B = 200, blen = 365, seed = 1) {
  est <- np_attrib_point(z1, z2, q, d, g, ...)
  set.seed(seed)
  one <- function(b) np_attrib_point(mbb(z1, blen), mbb(z2, blen), q, d, g, ...)
  bs <- simplify2array(lapply(seq_len(B), one))           # (not replicate: it would capture ...)
  se <- apply(bs, 1:2, sd, na.rm = TRUE)
  list(est = est, se = se, B = B)
}
