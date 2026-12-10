# 22_flow_summary.R
# Collects the per-gauge streamflow drought results into one table and summarises
# (i) the skill of the exact two-timescale law, the exact AR(1) law and the binary chain
#     against the empirical event statistics, and
# (ii) the attribution of the WY1982-1997 -> WY1998-2013 change to mean, variance and persistence.

x <- readRDS("data/flow_z.rds")
f <- sprintf("output/flow/cache/gauge_%04d.rds", seq_len(ncol(x$Z))); stopifnot(all(file.exists(f)))
st <- c("events_per_year", "mean_duration", "event_day_fraction")
rows <- lapply(f, function(fi) { o <- readRDS(fi)
  do.call(rbind, lapply(c("P1", "P2"), function(p) { r <- o[[p]]
    data.frame(box = o$box, period = p, t(r$par), phi_ar1 = r$phi_ar1,
               t(setNames(r$emp, paste0("emp_", st))), t(setNames(r$two, paste0("two_", st))),
               t(setNames(r$ar1, paste0("ar1_", st))), t(setNames(r$bin, paste0("bin_", st)))) })) })
tab <- do.call(rbind, rows)
attr_tab <- do.call(rbind, lapply(f, function(fi) { o <- readRDS(fi); a <- o$attr; if (is.null(a)) return(NULL)
  data.frame(box = o$box, t(setNames(as.vector(a$shapley), paste0("sh_", rep(rownames(a$shapley), 3), "_", rep(st, each = 3)))),
             t(setNames(as.vector(a$se), paste0("se_", rep(rownames(a$se), 3), "_", rep(st, each = 3)))),
             t(setNames(a$total, paste0("tot_", st))), t(setNames(a$se_total, paste0("setot_", st)))) }))
info <- as.data.frame(x$gauges); names(info)[names(info) == "gauge_lat"] <- "lat"; names(info)[names(info) == "gauge_lon"] <- "lon"; tab <- cbind(info[tab$box, c("gauge_id", "lat", "lon", "country")], tab); attr_tab <- cbind(info[attr_tab$box, c("gauge_id", "lat", "lon", "country")], attr_tab)
saveRDS(list(tab = tab, attr = attr_tab), "output/flow/box_results.rds")
# skill: median absolute relative error and median signed relative error, by period
sk <- do.call(rbind, lapply(c("two", "ar1", "bin"), function(m) do.call(rbind, lapply(st, function(s) {
  re <- (tab[[paste0(m, "_", s)]] - tab[[paste0("emp_", s)]]) / tab[[paste0("emp_", s)]]
  re[!is.finite(re)] <- NA                                     # periods without any event
  data.frame(model = m, stat = s, median_rel_err = median(re, na.rm = TRUE), median_abs_rel_err = median(abs(re), na.rm = TRUE),
             p90_abs_rel_err = quantile(abs(re), 0.9, na.rm = TRUE), cor = cor(tab[[paste0(m, "_", s)]], tab[[paste0("emp_", s)]], use = "complete")) }))))
rownames(sk) <- NULL; write.csv(sk, "output/flow/skill_summary.csv", row.names = FALSE); print(sk, digits = 3)
cat("periods without events:", sum(tab$emp_events_per_year == 0), "\n")
cat("boundary fits (b2 > 0.995):", mean(tab$b2 > 0.995), "\n")
for (s in st) { sh <- attr_tab[, paste0("sh_", c("mean", "sd", "persistence"), "_", s)]
  cat(s, ": median share of total (mean/sd/persistence) =", round(apply(sh / attr_tab[[paste0("tot_", s)]], 2, median), 3),
      " | frac significant persistence (|z|>1.96) =", round(mean(abs(sh[, 3] / attr_tab[[paste0("se_persistence_", s)]]) > 1.96, na.rm = TRUE), 3), " NA:", sum(is.na(attr_tab[[paste0("se_persistence_", s)]])), "\n") }
