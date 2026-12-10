# 10_oisst_boxes.R
# Download NOAA OISST v2.1 daily SST (0.25 deg, 1982-2025), reduce each year to area-weighted
# means over 5 x 5 degree ocean boxes, and delete the raw yearly file.
# Source: https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/
# Output: data/oisst_box5_daily.rds (list: date, boxes, X = days x boxes matrix, ocean fraction)
suppressPackageStartupMessages({library(ncdf4); library(parallel)})

raw <- "data_raw/oisst"; dir.create(raw, showWarnings = FALSE, recursive = TRUE)
years <- 1982:2025; B <- 5
url <- "https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/sst.day.mean.%d.nc"
lon <- seq(0.125, 359.875, 0.25); lat <- seq(-89.875, 89.875, 0.25)
bx <- floor(lon / B); by <- floor((lat + 90) / B)
wlat <- cos(lat * pi / 180)
nbx <- 360 / B; nby <- 180 / B
box_id <- outer(bx, by, function(i, j) j * nbx + i + 1)          # 1440 x 720
W <- matrix(wlat, 1440, 720, byrow = TRUE)
part <- mclapply(years, function(y) {
  f <- file.path(raw, sprintf("sst.day.mean.%d.nc", y))
  cache <- sprintf("data/oisst_box5_%d.rds", y)
  if (file.exists(cache)) return(readRDS(cache))
  for (k in 1:4) { if (file.exists(f)) break                  # download to .part, rename when complete
    if (system2("curl", c("-sf", "-o", paste0(f, ".part"), sprintf(url, y))) == 0) file.rename(paste0(f, ".part"), f) else Sys.sleep(5 * k) }
  nc <- nc_open(f); nt <- nc$dim$time$len
  date <- as.Date(ncvar_get(nc, "time"), origin = "1800-01-01")
  X <- matrix(NA_real_, nt, nbx * nby); nobs <- matrix(0, nt, nbx * nby)
  for (t in seq_len(nt)) {
    s <- ncvar_get(nc, "sst", start = c(1, 1, t), count = c(1440, 720, 1))
    ok <- !is.na(s)
    num <- tapply((s * W)[ok], box_id[ok], sum); den <- tapply(W[ok], box_id[ok], sum)
    id <- as.integer(names(num)); X[t, id] <- num / den
    nobs[t, id] <- tapply(rep(1, sum(ok)), box_id[ok], sum)
  }
  nc_close(nc)
  out <- list(date = date, X = X, ncell = apply(nobs, 2, min), minsst = apply(X, 2, min))
  saveRDS(out, cache); unlink(f); out
}, mc.cores = 3, mc.preschedule = FALSE)
date <- do.call(c, lapply(part, `[[`, "date"))
X <- do.call(rbind, lapply(part, `[[`, "X"))
ncell <- do.call(pmin, lapply(part, `[[`, "ncell"))
ci <- ((seq_len(nbx * nby) - 1) %% nbx) * B + B / 2; cj <- ((seq_len(nbx * nby) - 1) %/% nbx) * B - 90 + B / 2
boxes <- data.frame(id = seq_len(nbx * nby), lon = ci, lat = cj, ocean_frac = ncell / (B / 0.25)^2)
saveRDS(list(date = date, boxes = boxes, X = X), "data/oisst_box5_daily.rds")
cat("days", length(date), "boxes with >=50% ocean:", sum(boxes$ocean_frac >= 0.5), "\n")
