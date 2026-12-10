# 19_flow_coverage.R
# Completeness and zero-flow share of every Caravan gauge in water years 1982-2013 and in each half.
# Input: data_raw/caravan/streamflow/<gauge_id>.csv written by py/caravan_stream.py
# Output: data_raw/caravan/coverage_wy1982_2013.csv
suppressPackageStartupMessages(library(data.table)); library(parallel)
f <- list.files("data_raw/caravan/streamflow", full.names = TRUE)
a <- as.IDate("1981-10-01"); b <- as.IDate("2013-09-30"); nd <- as.numeric(b - a) + 1
res <- rbindlist(mclapply(f, function(x) { d <- fread(x, showProgress = FALSE); d[, date := as.IDate(date)]
  w <- d[date >= a & date <= b & !is.na(streamflow)]
  data.table(id = sub(".csv", "", basename(x)), comp = nrow(w) / nd, zero = if (nrow(w)) mean(w$streamflow <= 0) else NA,
             compP1 = sum(w$date <= as.IDate("1997-09-30")) / (nd / 2), compP2 = sum(w$date > as.IDate("1997-09-30")) / (nd / 2)) }, mc.cores = 2))
res[, reg := sub("_.*", "", id)]
fwrite(res, "data_raw/caravan/coverage_wy1982_2013.csv")
