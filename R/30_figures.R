# 30_figures.R
# Figures of the manuscript (300 dpi PNG and vector PDF) in figures/.
#   Fig 1  event definition: example series with the detection rules; definition dependence
#          of the change in event statistics under the exact law
#   Fig 2  marine heatwaves: exact-law predictions against empirical event statistics
#   Fig 3  streamflow droughts: exact-law predictions against empirical event statistics
#   Fig 4  adequacy: z-scores of the observed statistics under the fitted process laws
#   Fig 5  maps of the persistence (dependence) contribution to the change in mean duration
#   Fig 6  attribution shares
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("R/functions_runs.R")
dir.create("figures", showWarnings = FALSE)

# ---- style --------------------------------------------------------------------------------
ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"
col_mean <- "#257de0"; col_sd <- "#f47230"; col_pers <- "#00b894"           # components
seq_low <- "#dbe9f9"; seq_high <- "#0b3d7a"                                  # sequential (blue)
div_lo <- "#257de0"; div_mid <- "#ececec"; div_hi <- "#ec4647"               # diverging
theme_paper <- function(base = 8) theme_minimal(base_size = base) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2, size = base - 1),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid_col, linewidth = 0.25),
        strip.text = element_text(face = "bold", hjust = 0, size = base), plot.tag = element_text(face = "bold", size = base + 1),
        legend.title = element_text(size = base - 0.5), legend.text = element_text(size = base - 1),
        plot.title = element_text(size = base, face = "bold"), panel.spacing = unit(3, "mm"))
save_fig <- function(p, name, w, h) {                     # w, h in mm
  ggsave(file.path("figures", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
  ggsave(file.path("figures", paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "white")
}
st <- c("events_per_year", "mean_duration", "event_day_fraction")
st_lab <- c(events_per_year = "Events per year", mean_duration = "Mean duration (days)", event_day_fraction = "Fraction of event days")
lonw <- function(v) ifelse(v > 180, v - 360, v)
pct <- function(v) sprintf("%+.1f%%", 100 * v)

mhw <- readRDS("output/mhw/box_results.rds"); flow <- readRDS("output/flow/box_results.rds"); np <- readRDS("output/flow/np_results.rds")
adq <- readRDS("output/mhw/adequacy_results.rds")

# ---- Fig 1 --------------------------------------------------------------------------------
x <- readRDS("data/mhw_z.rds"); q <- qnorm(0.9); d <- 5; g <- 2
j <- which.max(mhw$tab$emp_events_per_year * (mhw$tab$period == "P2")); j <- mhw$tab$box[j]
yr <- as.numeric(format(x$date, "%Y")); sel <- which(yr == 2016)
z <- x$Z[sel, j]; ev <- detect_events(z, q, d, g)
df <- data.frame(date = x$date[sel], z = z, exc = z > q)
runs <- rle(df$exc); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
ex <- data.frame(s = df$date[starts], e = df$date[ends], ok = runs$values)[runs$values, ]
evd <- data.frame(s = df$date[ev$start], e = df$date[ev$end])
ytop <- max(z) + 0.6
p1a <- ggplot(df, aes(date, z)) +
  geom_rect(data = ex, aes(xmin = s - 0.5, xmax = e + 0.5, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#f6d8c6") +
  geom_segment(data = evd, aes(x = s - 0.5, xend = e + 0.5, y = ytop, yend = ytop), inherit.aes = FALSE, colour = div_hi, linewidth = 1.6, lineend = "butt") +
  geom_hline(yintercept = q, linetype = "22", colour = ink2, linewidth = 0.35) +
  geom_line(colour = ink, linewidth = 0.35) +
  annotate("text", x = as.Date("2016-08-25"), y = q - 0.12, label = "threshold u (90th percentile)", hjust = 0, vjust = 1, size = 2.4, colour = ink2) +
  annotate("text", x = min(df$date) + 3, y = ytop + 0.25, label = sprintf("events after the minimum-duration (d = %d) and pooling (g = %d) rules", d, g), hjust = 0, vjust = 0, size = 2.4, colour = div_hi) +
  scale_x_date(date_labels = "%b", date_breaks = "1 month", expand = c(0.005, 0)) +
  labs(x = NULL, y = "Standardised SST anomaly", tag = "a",
       title = sprintf("Marine heatwaves at %.1f°%s, %.1f°%s, 2016 (shading: days above u)",
                       abs(x$boxes$lat[j]), ifelse(x$boxes$lat[j] < 0, "S", "N"), abs(lonw(x$boxes$lon[j])), ifelse(lonw(x$boxes$lon[j]) < 0, "W", "E"))) +
  coord_cartesian(ylim = c(min(z), ytop + 0.7)) + theme_paper()
dm <- read.csv("output/validation/definition_map.csv"); dm <- dm[dm$p == 0.90, ]
dml <- rbind(data.frame(d = dm$d, g = dm$g, v = dm$epy_ratio, w = "Change ratio of events per year"),
             data.frame(d = dm$d, g = dm$g, v = dm$dur_ratio, w = "Change ratio of mean duration"))
p1b <- ggplot(dml, aes(factor(d), factor(g), fill = v)) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", v), colour = v > median(v) + 0.5 * diff(range(v)) / 2), size = 2.3, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = "white")) +
  facet_wrap(~w, scales = "free") + scale_fill_gradient(low = seq_low, high = seq_high, name = "Period 2 /\nperiod 1") +
  labs(x = "Minimum duration d (days)", y = "Pooling gap g (days)", tag = "b") + theme_paper() + theme(panel.grid = element_blank())
save_fig(p1a / p1b + plot_layout(heights = c(1, 1.15)), "fig1_definition", 174, 125)

# ---- Fig 2 and Fig 3: skill ---------------------------------------------------------------
skill_fig <- function(tab, models, mlab) {
  rows <- lapply(seq_along(st[1:2]), function(i) { s <- st[i]
    L <- do.call(rbind, lapply(models, function(m) {
      e <- tab[[paste0("emp_", s)]]; p <- tab[[paste0(m, "_", s)]]; ok <- is.finite(e) & is.finite(p) & e > 0
      data.frame(model = mlab[m], emp = e[ok], pred = p[ok]) }))
    L$model <- factor(L$model, levels = mlab[models])
    ann <- do.call(rbind, lapply(split(L, L$model), function(D) { re <- (D$pred - D$emp) / D$emp
      data.frame(model = D$model[1], lab = sprintf("bias %s\n|error| %.0f%%\nr = %.2f", pct(median(re)), 100 * median(abs(re)), cor(D$pred, D$emp))) }))
    r <- quantile(c(L$emp, L$pred), c(0.002, 0.998)); L <- L[L$emp >= r[1] & L$emp <= r[2] & L$pred >= r[1] & L$pred <= r[2], ]
    ggplot(L, aes(emp, pred)) + geom_hex(bins = 40, colour = NA) +
      geom_abline(slope = 1, intercept = 0, colour = div_hi, linewidth = 0.35) +
      geom_text(data = ann, aes(x = -Inf, y = Inf, label = lab), hjust = -0.08, vjust = 1.15, size = 2.2, colour = ink, lineheight = 0.95) +
      facet_wrap(~model, nrow = 1) + coord_equal(xlim = r, ylim = r) +
      scale_fill_gradient(low = seq_low, high = seq_high, trans = "log10", name = "Count", limits = c(1, 1000), oob = scales::squish) +
      labs(x = if (i == 2) "Empirical (observed events)" else NULL, y = paste0(st_lab[s], "\nexact law"), tag = letters[i]) +
      theme_paper() + if (i == 2) theme(strip.text = element_blank()) else theme()
  })
  rows[[1]] / rows[[2]] + plot_layout(guides = "collect")
}
p2 <- skill_fig(mhw$tab, c("two", "ar1", "bin"), c(two = "Two-timescale Gaussian", ar1 = "AR(1)", bin = "Binary Markov chain"))
save_fig(p2, "fig2_mhw_skill", 174, 118)
ft <- np$tab
p3 <- skill_fig(ft, c("two", "bin", "np"), c(two = "Two-timescale Gaussian", bin = "Binary Markov chain", np = "Rank chain with slow memory"))
save_fig(p3, "fig3_flow_skill", 174, 118)

# ---- Fig 4: adequacy ----------------------------------------------------------------------
A <- rbind(
  do.call(rbind, lapply(c("two", "ar1"), function(m) do.call(rbind, lapply(st[1:2], function(s) {
    zz <- adq[adq$model == m, paste0("z_", s)]; data.frame(panel = c(two = "Marine heatwaves:\ntwo-timescale Gaussian", ar1 = "Marine heatwaves:\nAR(1)")[m], stat = st_lab[s], z = zz) })))),
  do.call(rbind, lapply(st[1:2], function(s) data.frame(panel = "Streamflow droughts:\nrank chain with slow memory", stat = st_lab[s], z = ft[[paste0("z_", s)]]))))
A <- A[is.finite(A$z), ]
A$panel <- factor(A$panel, levels = unique(A$panel)); A$stat <- factor(A$stat, levels = st_lab[st[1:2]])
A$zc <- pmin(pmax(A$z, -5.95), 5.95)
annA <- do.call(rbind, lapply(split(A, list(A$panel, A$stat)), function(D)
  data.frame(panel = D$panel[1], stat = D$stat[1], lab = sprintf("|z| > 1.96: %.1f%%\nmean %.2f, sd %.2f", 100 * mean(abs(D$z) > 1.96), mean(D$z), sd(D$z)))))
nc <- data.frame(z = seq(-6, 6, by = 0.05)); nc$dens <- dnorm(nc$z)
p4 <- ggplot(A, aes(zc)) + geom_histogram(aes(y = after_stat(density)), binwidth = 0.25, boundary = 0, fill = col_mean, colour = "white", linewidth = 0.15) +
  geom_line(data = nc, aes(z, dens), colour = ink, linewidth = 0.4) +
  geom_vline(xintercept = c(-1.96, 1.96), linetype = "22", colour = ink2, linewidth = 0.3) +
  geom_label(data = annA, aes(x = Inf, y = Inf, label = lab), hjust = 1.02, vjust = 1.1, size = 2.2, colour = ink, lineheight = 0.95, fill = "white", label.size = 0, label.padding = unit(0.6, "mm")) +
  facet_grid(stat ~ panel, switch = "y") + scale_x_continuous(limits = c(-6, 6), breaks = seq(-6, 6, 2)) +
  labs(x = "z-score of the observed statistic under the fitted law (curve: standard normal; |z| > 6 shown at \u00b16)", y = "Density") +
  theme_paper() + theme(strip.placement = "outside")
save_fig(p4, "fig4_adequacy", 174, 105)

# ---- Fig 5: maps --------------------------------------------------------------------------
world <- map_data("world")
base_map <- function() list(geom_polygon(data = world, aes(long, lat, group = group), fill = "#d9d9d9", colour = NA, inherit.aes = FALSE),
  coord_quickmap(xlim = c(-180, 180), ylim = c(-62, 75), expand = FALSE),
  scale_x_continuous(breaks = seq(-120, 120, 60), labels = function(v) paste0(abs(v), "°", ifelse(v < 0, "W", ifelse(v > 0, "E", "")))),
  scale_y_continuous(breaks = seq(-60, 60, 30), labels = function(v) paste0(abs(v), "°", ifelse(v < 0, "S", ifelse(v > 0, "N", "")))),
  labs(x = NULL, y = NULL))
M <- mhw$attr; M$lon <- lonw(M$lon); M$v <- M$sh_persistence_mean_duration; M$sig <- abs(M$v / M$se_persistence_mean_duration) > 1.96
lm_ <- quantile(abs(M$v), 0.98, na.rm = TRUE)
p5a <- ggplot(M, aes(lon, lat)) + geom_tile(aes(fill = pmax(pmin(v, lm_), -lm_)), width = 5, height = 5) + base_map() +
  geom_point(data = M[M$sig %in% TRUE, ], size = 0.15, colour = ink) +
  scale_fill_gradient2(low = div_lo, mid = div_mid, high = div_hi, midpoint = 0, limits = c(-lm_, lm_), name = "Days") +
  labs(tag = "a", title = "Marine heatwaves, 1982-2003 to 2004-2025: persistence contribution (dots: |z| > 1.96)") + theme_paper()
Fl <- np$attr; Fl$v <- Fl$sh_dependence_mean_duration; Fl$sig <- abs(Fl$v / Fl$se_dependence_mean_duration) > 1.96
lf <- quantile(abs(Fl$v), 0.98, na.rm = TRUE); Fl <- Fl[is.finite(Fl$v), ]; Fl <- Fl[order(Fl$sig, abs(Fl$v)), ]
p5b <- ggplot(Fl, aes(lon, lat)) + base_map() +
  geom_point(aes(fill = pmax(pmin(v, lf), -lf), size = sig), shape = 21, colour = "white", stroke = 0.1) +
  scale_size_manual(values = c(`FALSE` = 0.9, `TRUE` = 1.7), labels = c("not significant", "|z| > 1.96"), name = NULL) +
  guides(size = guide_legend(override.aes = list(fill = "#8c8c8c"), order = 2), fill = guide_colourbar(order = 1)) +
  scale_fill_gradient2(low = div_lo, mid = div_mid, high = div_hi, midpoint = 0, limits = c(-lf, lf), name = "Days") +
  labs(tag = "b", title = "Streamflow droughts, WY1982-1997 to WY1998-2013: dependence contribution") + theme_paper()
p5 <- p5a / p5b
save_fig(p5, "fig5_maps", 174, 150)

# ---- Fig 6: attribution shares ------------------------------------------------------------
shares <- function(A, comps, clab, sname, setot = TRUE) do.call(rbind, lapply(st, function(s) {
  tot <- A[[paste0("tot_", s)]]; ok <- (is.finite(tot) & abs(tot / A[[paste0("setot_", s)]]) > 1.96) %in% TRUE
  do.call(rbind, lapply(comps, function(k) data.frame(sample = sname, stat = st_lab[s], comp = clab[k],
    share = A[[paste0("sh_", k, "_", s)]][ok] / tot[ok], n = sum(ok)))) }))
S <- rbind(shares(mhw$attr, c("mean", "sd", "persistence"), c(mean = "Mean", sd = "Standard deviation", persistence = "Persistence"), "Marine\nheatwaves"),
           shares(np$attr, c("marginal", "dependence"), c(marginal = "Marginal distribution", dependence = "Dependence (persistence)"), "Streamflow\ndroughts"))
S <- S[is.finite(S$share), ]
S$comp <- factor(S$comp, levels = c("Mean", "Standard deviation", "Persistence", "Marginal distribution", "Dependence (persistence)"))
S$stat <- factor(S$stat, levels = st_lab[st])
cols <- c(Mean = col_mean, `Standard deviation` = col_sd, Persistence = col_pers, `Marginal distribution` = col_mean, `Dependence (persistence)` = col_pers)
nn <- unique(S[, c("sample", "stat", "n")])
p6 <- ggplot(S, aes(x = pmax(pmin(share, 2), -1), y = comp, fill = comp)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.25) + geom_vline(xintercept = 1, colour = ink2, linewidth = 0.25, linetype = "22") +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, colour = ink, coef = 1.5) +
  geom_text(data = nn, aes(x = 2, y = Inf, label = paste0("n = ", n)), inherit.aes = FALSE, hjust = 1, vjust = 1.3, size = 2.2, colour = ink2) +
  facet_grid(sample ~ stat, scales = "free_y", space = "free_y") + scale_fill_manual(values = cols, guide = "none") +
  scale_x_continuous(limits = c(-1, 2), breaks = c(-1, 0, 0.5, 1, 1.5, 2)) +
  labs(x = "Shapley share of the total change (locations with a significant change; truncated to [-1, 2])", y = NULL) + theme_paper()
save_fig(p6, "fig6_shares", 174, 85)
cat("figures written:", length(list.files("figures")), "\n")
