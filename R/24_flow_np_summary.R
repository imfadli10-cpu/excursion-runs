# 24_flow_np_summary.R
# Collects the nonparametric (augmented rank-Markov) streamflow drought results (23_flow_np.R)
# and summarises
# (i)   the skill of the exact nonparametric law against the empirical event statistics, next to
#       the Gaussian two-timescale law, the AR(1) law and the binary chain (22_flow_summary.R);
# (ii)  the parametric-bootstrap adequacy check (z-scores and PIT values of the observed
#       statistics under the fitted chain);
# (iii) the two-factor attribution of the WY1982-1997 -> WY1998-2013 change to the marginal
#       distribution and to the rank dynamics (dependence), with block-bootstrap standard errors.
# Output: output/flow/np_results.rds, np_skill_summary.csv, np_adequacy_summary.csv,
#         np_attribution_summary.csv

x <- readRDS("data/flow_z.rds"); ng <- ncol(x$Z)
f <- sprintf("output/flow/np_cache/gauge_%04d.rds", seq_len(ng)); stopifnot(all(file.exists(f)))
st <- c("events_per_year", "mean_duration", "event_day_fraction")
R <- lapply(f, readRDS)

# (i) per gauge-period table, merged with the Gaussian/binary results
tab_np <- do.call(rbind, lapply(R, function(o) do.call(rbind, lapply(c("P1", "P2"), function(p) {
  r <- o[[p]]; a <- r$adequacy; if (is.null(a)) a <- matrix(NA, 4, 3, dimnames = list(c("sim_mean", "sim_sd", "z", "pit"), st))
  data.frame(box = o$gauge, period = p, t(setNames(r$emp, paste0("empnp_", st))), t(setNames(r$np, paste0("np_", st))),
             t(setNames(a["z", ], paste0("z_", st))), t(setNames(a["pit", ], paste0("pit_", st))),
             t(setNames(a["sim_mean", ], paste0("sim_", st)))) }))))
gs <- readRDS("output/flow/box_results.rds")
tab <- merge(gs$tab, tab_np, by = c("box", "period"))
stopifnot(nrow(tab) == 2 * ng)
for (s in st) stopifnot(isTRUE(all.equal(tab[[paste0("emp_", s)]], tab[[paste0("empnp_", s)]])))   # same empirical statistics
sk <- do.call(rbind, lapply(c("two", "ar1", "bin", "np"), function(m) do.call(rbind, lapply(st, function(s) {
  re <- (tab[[paste0(m, "_", s)]] - tab[[paste0("emp_", s)]]) / tab[[paste0("emp_", s)]]; re[!is.finite(re)] <- NA
  data.frame(model = m, stat = s, median_rel_err = median(re, na.rm = TRUE), median_abs_rel_err = median(abs(re), na.rm = TRUE),
             p90_abs_rel_err = quantile(abs(re), 0.9, na.rm = TRUE), cor = cor(tab[[paste0(m, "_", s)]], tab[[paste0("emp_", s)]], use = "complete")) }))))
rownames(sk) <- NULL; write.csv(sk, "output/flow/np_skill_summary.csv", row.names = FALSE); print(sk, digits = 3)

# (ii) adequacy (finite z only: a statistic with zero simulated spread has no z-score)
ad <- do.call(rbind, lapply(st, function(s) { z <- tab[[paste0("z_", s)]]; z <- z[is.finite(z)]; p <- tab[[paste0("pit_", s)]]
  sm <- (tab[[paste0("sim_", s)]] - tab[[paste0("np_", s)]]) / tab[[paste0("np_", s)]]
  data.frame(stat = s, n = length(z), mean_z = mean(z), sd_z = sd(z), frac_abs_z_gt_1.96 = mean(abs(z) > 1.96),
             pit_frac_below_0.025 = mean(p < 0.025, na.rm = TRUE), pit_frac_above_0.975 = mean(p > 0.975, na.rm = TRUE),
             median_sim_vs_exact = median(sm[is.finite(sm)])) }))
write.csv(ad, "output/flow/np_adequacy_summary.csv", row.names = FALSE); print(ad, digits = 3)

# (iii) attribution
attr_np <- do.call(rbind, lapply(R, function(o) { a <- o$attr
  data.frame(box = o$gauge, t(setNames(as.vector(t(a$est[c("change", "marginal", "dependence"), ])), paste0(rep(c("tot_", "sh_marginal_", "sh_dependence_"), each = 3), st))),
             t(setNames(as.vector(t(a$se[c("change", "marginal", "dependence"), ])), paste0(rep(c("setot_", "se_marginal_", "se_dependence_"), each = 3), st)))) }))
info <- as.data.frame(x$gauges); names(info)[names(info) == "gauge_lat"] <- "lat"; names(info)[names(info) == "gauge_lon"] <- "lon"
attr_np <- cbind(info[attr_np$box, c("gauge_id", "lat", "lon", "country")], attr_np)
attr_np$attr_set <- attr_np$box %in% gs$attr$box
as_ <- do.call(rbind, lapply(c(FALSE, TRUE), function(sub) { A <- if (sub) attr_np[attr_np$attr_set, ] else attr_np
  do.call(rbind, lapply(st, function(s) { tot <- A[[paste0("tot_", s)]]
    ok <- is.finite(tot) & abs(tot) > 0 & is.finite(A[[paste0("sh_marginal_", s)]]) & is.finite(A[[paste0("sh_dependence_", s)]])
    zt <- function(k) A[[paste0("sh_", k, "_", s)]] / A[[paste0("se_", k, "_", s)]]
    data.frame(sample = if (sub) "attribution sample" else "all gauges", stat = s, n = sum(ok),
               median_share_marginal = median(A[[paste0("sh_marginal_", s)]][ok] / tot[ok]),
               median_share_dependence = median(A[[paste0("sh_dependence_", s)]][ok] / tot[ok]),
               frac_sig_total = mean(abs(tot / A[[paste0("setot_", s)]]) > 1.96, na.rm = TRUE),
               frac_sig_marginal = mean(abs(zt("marginal")) > 1.96, na.rm = TRUE),
               frac_sig_dependence = mean(abs(zt("dependence")) > 1.96, na.rm = TRUE),
               frac_dependence_larger = mean(abs(A[[paste0("sh_dependence_", s)]][ok]) > abs(A[[paste0("sh_marginal_", s)]][ok]))) })) }))
write.csv(as_, "output/flow/np_attribution_summary.csv", row.names = FALSE); print(as_, digits = 3)
saveRDS(list(tab = tab, attr = attr_np), "output/flow/np_results.rds")
