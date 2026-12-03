# =============================================================================
# Script  : 01_fsle_fields.R
# Section : 11_fsle_exploration (exploratory; not part of the manuscript
#           pipeline)
# Purpose : Exploratory assessment of the gridded AVISO+ backward-in-time FSLE
#           and FSLV orientation fields around each HARP site:
#             (1) FSLE in the +/- 20 km model box and the +/- 40 km box
#                 (largest window on disk) by site, month, season and year;
#             (2) frequency of strong-FSLE cells (fsle_max <= regional 10th
#                 percentile, i.e. |FSLE| >= regional 90th percentile) and
#                 per-cell frequency maps (deployment vs reference period);
#             (3) persistence of strong-FSLE features (episode durations,
#                 decorrelation time of the box mean);
#             (4) representativeness of two illustrative snapshots
#                 (February 2015 monthly mean; 1 July 2016 daily);
#             (5) empirical check of the theta_max angular convention: theta
#                 compared with the local ridge direction of the fsle_max
#                 field (structure tensor);
#             (6) FSLV orientation distributions (axial statistics).
# Inputs  : final_scripts_odontocetes/config.R
#           DOWNLOAD_DIR/aviso_fsle/{site}_fsle_{YYYY}.nc (box-cropped +/- 40
#             km NetCDFs from 05_environmental_data/02_download_aviso_fsle.R)
#           outputs/05_environmental_data/fsle_daily.csv, fsle_daily_box40.csv
# Outputs : outputs/11_fsle_exploration/
#             fsle_box_daily_metrics.csv   daily box metrics (both boxes)
#             fsle_threshold.csv           regional strong-FSLE threshold
#             fsle_summary_site_period.csv deployment vs reference summary
#             fsle_summary_month.csv       monthly climatology + 2014-2016
#             fsle_persistence.csv         episode/decorrelation metrics
#             fsle_snapshot_check.csv      intern-snapshot representativeness
#             theta_convention_check.csv   theta vs ridge direction
#             orient_axial_stats.csv       axial statistics by site/period/
#                                          season/year
#             fig_fsle_strong_frequency_maps.png
#             fig_fsle_monthly_sites.png
#             fig_fsle_orientation_rose.png
# Author  : Natalie Posdaljian (exploration drafted with Claude Code)
# Date    : 2026-12-03
# Project : Odontocete acoustic occurrence and habitat associations at three
#           HARP sites in the South Shetland Islands (EI, KGI, CI)
# Notes   : - Run from the repository root.
#           - Only box-cropped +/- 40 km fields are on disk, so the "broad"
#             window is the +/- 40 km box (the existing comparison box,
#             config BOX_HALF_KM_COMPARISON); a +/- 50 km or regional map
#             would need a new download.
#           - Reference period = 2011-2019, the years available at all three
#             sites (EI 2009-2019, KGI 2010-2021, CI 2011-2021).
#           - fsle_max zeros (threshold not reached) are valid values and are
#             included in means, as in the models; orientation uses only
#             cells with fsle_max < 0, as in 03_extract_aviso_fsle.R.
#           - Angles: theta_max as stored (assumed degrees anticlockwise from
#             East, checked empirically in section 6). Axial statistics use
#             doubled angles.
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(ncdf4)
  library(patchwork)
})

OUT <- file.path(OUT_DIR, "11_fsle_exploration")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
FSLE_DIR <- file.path(DOWNLOAD_DIR, "aviso_fsle")
REF_YEARS <- 2011:2019
STRONG_Q  <- 0.90          # strong = |FSLE| >= regional 90th percentile
season_of <- function(m) factor(c("DJF", "DJF", "MAM", "MAM", "MAM", "JJA", "JJA", "JJA",
                                  "SON", "SON", "SON", "DJF")[m],
                                levels = c("DJF", "MAM", "JJA", "SON"))

# -----------------------------------------------------------------------------
# 1. Read the gridded fields (site x year files, lon x lat x time)
# -----------------------------------------------------------------------------
read_site <- function(s) {
  files <- sort(list.files(FSLE_DIR, pattern = paste0("^", s, "_fsle_\\d{4}\\.nc$"),
                           full.names = TRUE))
  parts <- map(files, function(f) {
    nc <- nc_open(f); on.exit(nc_close(nc))
    lon <- as.vector(ncvar_get(nc, "lon")); lat <- as.vector(ncvar_get(nc, "lat"))
    tu <- ncatt_get(nc, "time", "units")$value
    dates <- as.Date(as.vector(ncvar_get(nc, "time")), origin = as.Date(str_extract(tu, "\\d{4}-\\d{2}-\\d{2}")))
    yr <- as.integer(str_extract(basename(f), "\\d{4}"))
    keep <- which(as.integer(format(dates, "%Y")) == yr)
    list(lon = ifelse(lon > 180, lon - 360, lon), lat = lat, dates = dates[keep],
         fsle = ncvar_get(nc, "fsle_max", collapse_degen = FALSE)[, , keep, drop = FALSE],
         theta = ncvar_get(nc, "theta_max", collapse_degen = FALSE)[, , keep, drop = FALSE])
  })
  list(site = s, lon = parts[[1]]$lon, lat = parts[[1]]$lat,
       dates = do.call(c, map(parts, "dates")),
       fsle = abind_t(map(parts, "fsle")), theta = abind_t(map(parts, "theta")))
}
abind_t <- function(lst) {
  d <- dim(lst[[1]]); nt <- sum(map_int(lst, ~ dim(.x)[3]))
  out <- array(NA_real_, c(d[1], d[2], nt)); k <- 0
  for (a in lst) { n <- dim(a)[3]; out[, , k + seq_len(n)] <- a; k <- k + n }
  out
}
fields <- set_names(map(SITE_ORDER, read_site), SITE_ORDER)
walk(fields, ~ message(sprintf("%s: %d x %d cells, %d days (%s .. %s), NA cells %.2f%%",
                               .x$site, length(.x$lon), length(.x$lat), length(.x$dates),
                               min(.x$dates), max(.x$dates), 100 * mean(is.na(.x$fsle)))))

# Box masks (lon x lat) for the main +/- 20 km box and the +/- 40 km box.
box_mask <- function(fl, which_box) {
  b <- SITES[SITES$site == fl$site, ]
  if (which_box == "box20") {
    lo <- c(b$box_lon_min, b$box_lon_max); la <- c(b$box_lat_min, b$box_lat_max)
  } else {
    lo <- c(b$box40_lon_min, b$box40_lon_max); la <- c(b$box40_lat_min, b$box40_lat_max)
  }
  outer(fl$lon >= lo[1] & fl$lon <= lo[2], fl$lat >= la[1] & fl$lat <= la[2], "&")
}

# -----------------------------------------------------------------------------
# 2. Regional strong-FSLE threshold (pooled +/- 40 km cells, 2011-2019)
# -----------------------------------------------------------------------------
ref_vals <- unlist(map(fields, function(fl) {
  it <- which(as.integer(format(fl$dates, "%Y")) %in% REF_YEARS)
  m <- box_mask(fl, "box40")
  v <- fl$fsle[, , it]; v[rep(!m, length(it))] <- NA
  v[!is.na(v)]
}))
thr <- unname(quantile(ref_vals, 1 - STRONG_Q))   # FSLE is negative: 10th pct
thr_tbl <- tibble(quantity = c("strong_threshold_fsle", "q50", "q25", "frac_zero"),
                  value = c(thr, quantile(ref_vals, 0.5), quantile(ref_vals, 0.25),
                            mean(ref_vals == 0)),
                  note = c("fsle_max <= value is 'strong' (|FSLE| >= pooled 90th pct; 3 sites, +/-40 km, 2011-2019)",
                           "pooled median", "pooled 25th pct", "fraction of cell-days with fsle_max == 0"))
write_csv(thr_tbl, file.path(OUT, "fsle_threshold.csv"))
message(sprintf("Strong-FSLE threshold: %.3f day^-1", thr))
rm(ref_vals)

# -----------------------------------------------------------------------------
# 3. Daily box metrics (both boxes)
# -----------------------------------------------------------------------------
axial_vec <- function(th) {  # mean resultant of doubled angles
  r <- 2 * th * pi / 180
  c(C = mean(cos(r)), S = mean(sin(r)))
}
box_daily <- map_dfr(fields, function(fl) {
  map_dfr(c("box20", "box40"), function(bx) {
    m <- box_mask(fl, bx)
    map_dfr(seq_along(fl$dates), function(k) {
      f <- fl$fsle[, , k][m]; th <- fl$theta[, , k][m]
      ok <- !is.na(f); neg <- ok & f < 0
      v <- if (any(neg)) axial_vec(th[neg]) else c(C = NA, S = NA)
      tibble(fsle_mean = mean(f[ok]), frac_nonzero = mean(neg[ok]),
             frac_strong = mean(f[ok] <= thr),
             orient_C = v[["C"]], orient_S = v[["S"]])
    }) %>% mutate(site = fl$site, box = bx, date = fl$dates, .before = 1)
  })
}) %>%
  mutate(orient_mean = atan2(orient_S, orient_C) * 90 / pi,
         orient_R = sqrt(orient_C^2 + orient_S^2))   # within-box axial R
write_csv(box_daily, file.path(OUT, "fsle_box_daily_metrics.csv"))

# Consistency check with the model input (main box): should match closely.
chk <- read_csv(F_FSLE_DAILY, show_col_types = FALSE) %>%
  inner_join(filter(box_daily, box == "box20"), by = c("site", "date"))
message(sprintf("Check vs fsle_daily.csv: max |dFSLE| = %.2e; median axial |d orient| = %.2e deg",
                max(abs(chk$FSLE - chk$fsle_mean)),
                median(abs(((chk$fsle_orient - chk$orient_mean) + 90) %% 180 - 90), na.rm = TRUE)))

dep <- SITES %>% transmute(site, rec_start = as.Date(rec_start), rec_end = as.Date(rec_end))
box_daily <- box_daily %>%
  left_join(dep, by = "site") %>%
  mutate(year = as.integer(format(date, "%Y")), month = as.integer(format(date, "%m")),
         season = season_of(month),
         deployment = date >= rec_start & date <= rec_end)

# -----------------------------------------------------------------------------
# 4. Summaries: deployment vs reference; monthly
# -----------------------------------------------------------------------------
# Reference restricted to the same calendar months as each deployment.
dep_months <- box_daily %>% filter(deployment) %>% distinct(site, month)
summ <- bind_rows(
  box_daily %>% filter(deployment) %>% mutate(period = "deployment"),
  box_daily %>% filter(year %in% REF_YEARS) %>% semi_join(dep_months, by = c("site", "month")) %>%
    mutate(period = "reference_same_months_2011_2019"),
  box_daily %>% filter(year %in% REF_YEARS) %>% mutate(period = "reference_all_months_2011_2019")
) %>%
  group_by(site, box, period) %>%
  summarise(n_days = n(), fsle_sd_daily = sd(fsle_mean), fsle_mean = mean(fsle_mean),
            frac_strong_mean = mean(frac_strong),
            days_any_strong = mean(frac_strong > 0),
            days_strong_ge25pct = mean(frac_strong >= 0.25),
            frac_nonzero = mean(frac_nonzero),
            within_box_orient_R_median = median(orient_R, na.rm = TRUE), .groups = "drop") %>%
  mutate(site = factor(site, SITE_ORDER)) %>% arrange(box, site, period)
# Percentile of the deployment-period mean FSLE among the same-month means of
# each reference year (is the deployment year typical?).
yr_rank <- box_daily %>% semi_join(dep_months, by = c("site", "month")) %>%
  mutate(dep_year = deployment) %>%
  group_by(site, box, year) %>%
  summarise(fsle = mean(fsle_mean), frac_strong = mean(frac_strong), .groups = "drop")
write_csv(summ, file.path(OUT, "fsle_summary_site_period.csv"))
write_csv(yr_rank, file.path(OUT, "fsle_same_months_by_year.csv"))

monthly <- box_daily %>%
  group_by(site, box, year, month) %>%
  summarise(fsle = mean(fsle_mean), frac_strong = mean(frac_strong), .groups = "drop")
month_clim <- monthly %>% filter(year %in% REF_YEARS) %>%
  group_by(site, box, month) %>%
  summarise(fsle_clim = mean(fsle), fsle_q10 = quantile(fsle, 0.1), fsle_q90 = quantile(fsle, 0.9),
            strong_clim = mean(frac_strong), .groups = "drop")
write_csv(left_join(monthly, month_clim, by = c("site", "box", "month")),
          file.path(OUT, "fsle_summary_month.csv"))

# Variance partition of daily box-mean FSLE (main box, reference years):
# seasonal (calendar-month) vs interannual (year) vs residual.
varpart <- box_daily %>% filter(box == "box20", year %in% REF_YEARS) %>%
  group_by(site) %>%
  group_modify(~ {
    tot <- var(.x$fsle_mean)
    a <- anova(lm(fsle_mean ~ factor(month) + factor(year), data = .x))
    tibble(pct_month = 100 * a["factor(month)", "Sum Sq"] / sum(a$`Sum Sq`),
           pct_year = 100 * a["factor(year)", "Sum Sq"] / sum(a$`Sum Sq`))
  }) %>% ungroup()
write_csv(varpart, file.path(OUT, "fsle_variance_month_year.csv"))

# -----------------------------------------------------------------------------
# 5. Persistence and per-cell frequency maps
# -----------------------------------------------------------------------------
run_lengths <- function(x) { r <- rle(x); r$lengths[r$values] }
persist <- map_dfr(fields, function(fl) {
  m40 <- box_mask(fl, "box40")
  it_ref <- which(as.integer(format(fl$dates, "%Y")) %in% REF_YEARS)
  idx <- which(m40, arr.ind = TRUE)
  runs <- unlist(map(seq_len(nrow(idx)), function(i) {
    x <- fl$fsle[idx[i, 1], idx[i, 2], it_ref]
    run_lengths(!is.na(x) & x <= thr)
  }))
  bd <- box_daily %>% filter(site == fl$site, box == "box20", year %in% REF_YEARS) %>% arrange(date)
  ac <- acf(bd$fsle_mean, lag.max = 60, plot = FALSE)$acf[-1]
  bd40 <- box_daily %>% filter(site == fl$site, box == "box40", year %in% REF_YEARS) %>% arrange(date)
  ac40 <- acf(bd40$fsle_mean, lag.max = 60, plot = FALSE)$acf[-1]
  # Lag-1 autocorrelation of the doubled-angle components of box orientation.
  acC <- acf(bd$orient_C, lag.max = 1, plot = FALSE, na.action = na.pass)$acf[2]
  tibble(site = fl$site,
         strong_episode_median_days = median(runs), strong_episode_mean_days = mean(runs),
         strong_episode_p90_days = unname(quantile(runs, 0.9)),
         box20_fsle_acf_lag1 = ac[1], box20_fsle_efold_days = which(ac < exp(-1))[1],
         box40_fsle_efold_days = which(ac40 < exp(-1))[1],
         box20_orientC_acf_lag1 = acC)
})
write_csv(persist, file.path(OUT, "fsle_persistence.csv"))

freq_maps <- map_dfr(fields, function(fl) {
  d <- dep %>% filter(site == fl$site)
  mm <- as.integer(format(fl$dates, "%m")); yy <- as.integer(format(fl$dates, "%Y"))
  dmon <- unique(as.integer(format(seq(d$rec_start, d$rec_end, by = "day"), "%m")))
  sets <- list(deployment = which(fl$dates >= d$rec_start & fl$dates <= d$rec_end),
               reference = which(yy %in% REF_YEARS & mm %in% dmon))
  imap_dfr(sets, function(it, nm) {
    fr <- apply(fl$fsle[, , it, drop = FALSE] <= thr, c(1, 2), mean, na.rm = TRUE)
    mn <- apply(fl$fsle[, , it, drop = FALSE], c(1, 2), mean, na.rm = TRUE)
    expand_grid(lat_i = seq_along(fl$lat), lon_i = seq_along(fl$lon)) %>%
      mutate(lon = fl$lon[lon_i], lat = fl$lat[lat_i],
             freq_strong = fr[cbind(lon_i, lat_i)], fsle_mean = mn[cbind(lon_i, lat_i)],
             period = nm, site = fl$site)
  })
})
write_csv(freq_maps, file.path(OUT, "fsle_strong_frequency_maps.csv"))
map_stats <- freq_maps %>% group_by(site, period) %>%
  summarise(freq_min = min(freq_strong, na.rm = TRUE), freq_median = median(freq_strong, na.rm = TRUE),
            freq_max = max(freq_strong, na.rm = TRUE), .groups = "drop") %>%
  left_join(freq_maps %>% select(site, period, lon, lat, freq_strong) %>%
              pivot_wider(names_from = period, values_from = freq_strong) %>%
              group_by(site) %>%
              summarise(spatial_r_dep_vs_ref = cor(deployment, reference, use = "complete.obs")),
            by = "site")
write_csv(map_stats, file.path(OUT, "fsle_strong_frequency_map_stats.csv"))

# -----------------------------------------------------------------------------
# 6. Intern snapshots: February 2015 monthly mean and 1 July 2016 daily
# -----------------------------------------------------------------------------
snap <- map_dfr(fields, function(fl) {
  m40 <- box_mask(fl, "box40")
  yy <- as.integer(format(fl$dates, "%Y")); mm <- as.integer(format(fl$dates, "%m"))
  # (a) monthly-mean field for every Feb in the record; strong fraction of
  #     the MONTHLY-MEAN field and box mean.
  feb <- map_dfr(sort(unique(yy[mm == 2])), function(y) {
    it <- which(yy == y & mm == 2)
    mf <- apply(fl$fsle[, , it, drop = FALSE], c(1, 2), mean, na.rm = TRUE)[m40]
    tibble(year = y, mean = mean(mf, na.rm = TRUE), strong_of_monthly_mean = mean(mf <= thr, na.rm = TRUE),
           daily_strong_frac = mean(fl$fsle[, , it][rep(m40, length(it))] <= thr, na.rm = TRUE))
  })
  f15 <- filter(feb, year == 2015)
  # (b) 1 July 2016 daily field vs all days in the record and all Julys.
  k <- which(fl$dates == as.Date("2016-07-01"))
  bd <- box_daily %>% filter(site == fl$site, box == "box40")
  jul <- bd %>% filter(month == 7)
  tibble(site = fl$site,
         feb2015_box40_mean = f15$mean,
         feb2015_rank_among_febs = sprintf("%d of %d (1 = strongest)", rank(feb$mean)[feb$year == 2015], nrow(feb)),
         feb2015_strong_frac_of_monthly_mean = f15$strong_of_monthly_mean,
         feb2015_daily_strong_frac = f15$daily_strong_frac,
         febs_daily_strong_frac_range = sprintf("%.3f-%.3f", min(feb$daily_strong_frac), max(feb$daily_strong_frac)),
         jul1_2016_box40_mean = bd$fsle_mean[bd$date == as.Date("2016-07-01")],
         jul1_2016_strong_frac = bd$frac_strong[bd$date == as.Date("2016-07-01")],
         jul1_2016_pctile_all_days = 100 * mean(bd$fsle_mean <= bd$fsle_mean[bd$date == as.Date("2016-07-01")]),
         jul1_2016_strong_pctile_julys = 100 * mean(jul$frac_strong <= bd$frac_strong[bd$date == as.Date("2016-07-01")]))
})
write_csv(snap, file.path(OUT, "fsle_snapshot_check.csv"))

# -----------------------------------------------------------------------------
# 7. Empirical check of the theta_max convention
# -----------------------------------------------------------------------------
# Structure tensor of the fsle_max field (gradients smoothed over 3 x 3
# cells) gives the dominant gradient orientation phi_g; the ridge (filament)
# tangent is phi_g + 90. Compared with theta at strong, coherent cells.
# Done in metric space (x scaled by cos(lat)) and in degree space, and for
# theta read as (a) anticlockwise from East and (b) clockwise from North.
smooth3 <- function(a) {
  n1 <- nrow(a); n2 <- ncol(a); out <- a
  for (i in 2:(n1 - 1)) for (j in 2:(n2 - 1)) out[i, j] <- mean(a[(i - 1):(i + 1), (j - 1):(j + 1)])
  out[c(1, n1), ] <- NA; out[, c(1, n2)] <- NA; out
}
conv <- map_dfr(fields, function(fl) {
  set.seed(1)
  ks <- sample(which(as.integer(format(fl$dates, "%Y")) %in% REF_YEARS), 300)
  ks_null <- sample(which(as.integer(format(fl$dates, "%Y")) %in% REF_YEARS), 300)
  dlat <- mean(diff(fl$lat)); dlon <- mean(diff(fl$lon))
  coslat <- cos(mean(fl$lat) * pi / 180)
  map_dfr(c(metric = coslat, degree = 1), function(xs) {
    map2_dfr(ks, ks_null, function(k, k0) {
      f <- fl$fsle[, , k]; th <- fl$theta[, , k]; th0 <- fl$theta[, , k0]
      n1 <- nrow(f); n2 <- ncol(f)
      gx <- gy <- matrix(NA, n1, n2)
      gx[2:(n1 - 1), ] <- (f[3:n1, ] - f[1:(n1 - 2), ]) / (2 * dlon * xs)
      gy[, 2:(n2 - 1)] <- (f[, 3:n2] - f[, 1:(n2 - 2)]) / (2 * dlat)
      J11 <- smooth3(gx^2); J22 <- smooth3(gy^2); J12 <- smooth3(gx * gy)
      phi_g <- 0.5 * atan2(2 * J12, J11 - J22) * 180 / pi
      coh <- sqrt((J11 - J22)^2 + 4 * J12^2) / (J11 + J22)
      sel <- !is.na(coh) & coh > 0.6 & f <= thr
      tibble(theta = th[sel], theta_null = th0[sel], tangent = phi_g[sel] + 90, coh = coh[sel])
    })
  }, .id = "space") %>% mutate(site = fl$site)
})
axd <- function(a, b) { d <- (a - b) %% 180; ifelse(d > 90, d - 180, d) }  # axial diff
# Null: theta of the same cell on a random other day (keeps the site's
# dominant orientation but breaks the day-specific correspondence).
conv_tbl <- conv %>%
  mutate(d_ccwE = axd(theta, tangent), d_cwN = axd(90 - theta, tangent),
         d_null_ccwE = axd(theta_null, tangent)) %>%
  pivot_longer(c(d_ccwE, d_cwN, d_null_ccwE), names_to = "convention", values_to = "d") %>%
  group_by(site, space, convention) %>%
  summarise(n_cells = n(),
            R_doubled = sqrt(mean(cos(2 * d * pi / 180))^2 + mean(sin(2 * d * pi / 180))^2),
            mean_offset_deg = atan2(mean(sin(2 * d * pi / 180)), mean(cos(2 * d * pi / 180))) * 90 / pi,
            frac_within_20deg_of_parallel = mean(abs(d) <= 20),
            frac_within_20deg_of_perpendicular = mean(abs(d) >= 70),
            R_doubled_coh_gt_0.85 = {i <- coh > 0.85; sqrt(mean(cos(2 * d[i] * pi / 180))^2 + mean(sin(2 * d[i] * pi / 180))^2)},
            .groups = "drop") %>%
  mutate(convention = recode(convention, d_ccwE = "theta anticlockwise from East",
                             d_cwN = "theta clockwise from North",
                             d_null_ccwE = "NULL: same cell, random other day (anticlockwise from East)"))
write_csv(conv_tbl, file.path(OUT, "theta_convention_check.csv"))

# -----------------------------------------------------------------------------
# 8. Orientation distributions (axial statistics)
# -----------------------------------------------------------------------------
# Rayleigh test on doubled angles (Zar 2010 approximation); n_eff from the
# lag-1 autocorrelation of the doubled-angle components (rho):
# n_eff = n (1 - rho) / (1 + rho).
rayleigh_p <- function(R, n) {
  Rn <- R * n
  pmin(1, exp(sqrt(1 + 4 * n + 4 * (n^2 - Rn^2)) - (1 + 2 * n)))
}
axial_summary <- function(th, ord = seq_along(th)) {
  th <- th[!is.na(th)]
  n <- length(th); if (n < 5) return(tibble(n = n))
  r <- 2 * th * pi / 180; C <- mean(cos(r)); S <- mean(sin(r)); R <- sqrt(C^2 + S^2)
  rho <- mean(c(acf(cos(r), 1, plot = FALSE)$acf[2], acf(sin(r), 1, plot = FALSE)$acf[2]))
  neff <- max(2, n * (1 - rho) / (1 + rho))
  tibble(n = n, mean_dir_deg = atan2(S, C) * 90 / pi, R = R,
         axial_sd_deg = sqrt(-2 * log(R)) / 2 * 180 / pi,
         rho_lag1 = rho, n_eff = neff,
         rayleigh_p_naive = rayleigh_p(R, n), rayleigh_p_neff = rayleigh_p(R, neff))
}
od <- box_daily %>% filter(!is.na(orient_mean)) %>% arrange(site, box, date)
orient_stats <- bind_rows(
  od %>% filter(deployment) %>% group_by(site, box) %>%
    group_modify(~ axial_summary(.x$orient_mean)) %>% mutate(group = "deployment", level = "all"),
  od %>% filter(year %in% REF_YEARS) %>% group_by(site, box) %>%
    group_modify(~ axial_summary(.x$orient_mean)) %>% mutate(group = "reference_2011_2019", level = "all"),
  od %>% filter(year %in% REF_YEARS) %>% group_by(site, box, level = as.character(season)) %>%
    group_modify(~ axial_summary(.x$orient_mean)) %>% mutate(group = "reference_season"),
  od %>% group_by(site, box, level = as.character(year)) %>%
    group_modify(~ axial_summary(.x$orient_mean)) %>% mutate(group = "year"),
  od %>% filter(deployment) %>% group_by(site, box, level = as.character(season)) %>%
    group_modify(~ axial_summary(.x$orient_mean)) %>% mutate(group = "deployment_season")
) %>% ungroup() %>% relocate(site, box, group, level)
# Within-box coherence of the daily mean orientation.
coh_tbl <- od %>% group_by(site, box) %>%
  summarise(within_box_R_median = median(orient_R), within_box_R_q25 = quantile(orient_R, 0.25),
            within_box_R_q75 = quantile(orient_R, 0.75), .groups = "drop")
write_csv(orient_stats, file.path(OUT, "orient_axial_stats.csv"))
write_csv(coh_tbl, file.path(OUT, "orient_within_box_coherence.csv"))

# Cell-level orientation distribution at strong cells (all cells, not box
# means) for the rose plot comparison.
cell_orient <- map_dfr(fields, function(fl) {
  m20 <- box_mask(fl, "box20")
  d <- dep %>% filter(site == fl$site)
  yy <- as.integer(format(fl$dates, "%Y"))
  sets <- list(deployment = which(fl$dates >= d$rec_start & fl$dates <= d$rec_end),
               reference_2011_2019 = which(yy %in% REF_YEARS))
  imap_dfr(sets, function(it, nm) {
    f <- fl$fsle[, , it]; th <- fl$theta[, , it]
    sel <- rep(m20, length(it)) & !is.na(f) & f <= thr
    tibble(site = fl$site, period = nm, theta = th[sel])
  })
})
cell_stats <- cell_orient %>% group_by(site, period) %>%
  summarise(n_cell_days = n(),
            mean_dir_deg = atan2(mean(sin(2 * theta * pi / 180)), mean(cos(2 * theta * pi / 180))) * 90 / pi,
            R = sqrt(mean(sin(2 * theta * pi / 180))^2 + mean(cos(2 * theta * pi / 180))^2),
            .groups = "drop")
write_csv(cell_stats, file.path(OUT, "orient_cell_level_strong_stats.csv"))

# -----------------------------------------------------------------------------
# 9. Figures
# -----------------------------------------------------------------------------
site_lab <- c(EI = "EI (2014)", KGI = "KGI (2015-16)", CI = "CI (2016)")
# 9a. Per-cell frequency of strong FSLE: deployment vs reference (same months)
boxes20 <- SITES %>% transmute(site, xmin = box_lon_min, xmax = box_lon_max,
                               ymin = box_lat_min, ymax = box_lat_max)
fm <- freq_maps %>% mutate(site = factor(site, SITE_ORDER),
                           period = recode(period, deployment = "Deployment period",
                                           reference = "Same months, 2011-2019"))
p_maps <- ggplot(fm, aes(lon, lat, fill = 100 * freq_strong)) +
  geom_tile(width = 0.04, height = 0.04) +
  geom_rect(data = mutate(boxes20, site = factor(site, SITE_ORDER)),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
            fill = NA, colour = "white", linewidth = 0.5) +
  geom_point(data = mutate(SITES, site = factor(site, SITE_ORDER)), aes(lon, lat),
             inherit.aes = FALSE, shape = 4, colour = "white") +
  scale_fill_viridis_c("% of days\nstrong FSLE", option = "magma", limits = c(0, NA)) +
  facet_grid(period ~ site, scales = "free", labeller = labeller(site = site_lab)) +
  coord_cartesian(expand = FALSE) +
  labs(x = "Longitude", y = "Latitude",
       title = "Frequency of strong FSLE (|FSLE| >= regional 90th percentile)",
       subtitle = sprintf("Threshold %.2f day^-1; white box = +/-20 km model box; panel = +/-40 km box", thr)) +
  theme_bw(base_size = 9)
ggsave(file.path(OUT, "fig_fsle_strong_frequency_maps.png"), p_maps, width = 9, height = 5, dpi = 200)

# 9b. Monthly FSLE (main box) - reference climatology band vs 2014-2016
mc <- left_join(monthly, month_clim, by = c("site", "box", "month")) %>%
  filter(box == "box20") %>% mutate(site = factor(site, SITE_ORDER))
dep_mon <- monthly %>% filter(box == "box20") %>%
  inner_join(dep, by = "site") %>%
  filter(as.Date(sprintf("%d-%02d-15", year, month)) >= rec_start - 14,
         as.Date(sprintf("%d-%02d-15", year, month)) <= rec_end + 14) %>%
  mutate(site = factor(site, SITE_ORDER))
clim_band <- mc %>% distinct(site, month, fsle_clim, fsle_q10, fsle_q90)
p_mon_a <- ggplot(clim_band, aes(month)) +
  geom_ribbon(aes(ymin = fsle_q10, ymax = fsle_q90), fill = "grey85") +
  geom_line(aes(y = fsle_clim), colour = "grey40") +
  geom_line(data = dep_mon, aes(y = fsle, colour = site), linewidth = 0.8) +
  geom_point(data = dep_mon, aes(y = fsle, colour = site), size = 1.2) +
  scale_colour_manual(values = SITE_COLORS, guide = "none") +
  scale_x_continuous(breaks = 1:12, labels = month.abb) +
  facet_wrap(~ site, labeller = labeller(site = site_lab)) +
  labs(x = NULL, y = "Box-mean FSLE (day^-1)",
       title = "Monthly FSLE, +/-20 km box: 2011-2019 mean and 10-90% range (grey) vs recording months") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
p_mon_b <- ggplot(clim_band %>% left_join(mc %>% distinct(site, month, strong_clim), by = c("site", "month")),
                  aes(month, 100 * strong_clim)) +
  geom_line(colour = "grey40") +
  geom_line(data = dep_mon, aes(y = 100 * frac_strong, colour = site), linewidth = 0.8) +
  geom_point(data = dep_mon, aes(y = 100 * frac_strong, colour = site), size = 1.2) +
  scale_colour_manual(values = SITE_COLORS, guide = "none") +
  scale_x_continuous(breaks = 1:12, labels = month.abb) +
  facet_wrap(~ site, labeller = labeller(site = site_lab)) +
  labs(x = NULL, y = "% of box cells strong") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
ggsave(file.path(OUT, "fig_fsle_monthly_sites.png"), p_mon_a / p_mon_b, width = 9, height = 6, dpi = 200)

# 9c. Axial rose: daily box-mean orientation (main box), deployment vs
# reference. Each axial angle is drawn at theta and theta + 180 (compass
# bearing = 90 - theta, so North is up and East is right).
rose_dat <- bind_rows(
  od %>% filter(box == "box20", deployment) %>% transmute(site, period = "Deployment", theta = orient_mean),
  od %>% filter(box == "box20", year %in% REF_YEARS) %>% transmute(site, period = "2011-2019", theta = orient_mean)
) %>%
  mutate(bearing = (90 - theta) %% 180) %>%
  { bind_rows(., mutate(., bearing = bearing + 180)) } %>%
  mutate(site = factor(site, SITE_ORDER), bin = cut(bearing, seq(0, 360, 15), include.lowest = TRUE)) %>%
  count(site, period, bin) %>%
  group_by(site, period) %>% mutate(pct = 100 * n / sum(n) * 2) %>% ungroup() %>%
  mutate(mid = seq(7.5, 352.5, 15)[as.integer(bin)])
p_rose <- ggplot(rose_dat, aes(mid, pct, fill = site)) +
  geom_col(width = 15, colour = "white", linewidth = 0.2) +
  coord_polar(start = 0) +
  scale_x_continuous(limits = c(0, 360), breaks = c(0, 90, 180, 270), labels = c("N", "E", "S", "W")) +
  scale_fill_manual(values = SITE_COLORS, guide = "none") +
  facet_grid(period ~ site, labeller = labeller(site = site_lab)) +
  labs(x = NULL, y = "% of days",
       title = "Daily box-mean FSLV orientation (+/-20 km; axial, drawn both ways)",
       subtitle = "theta_max read as anticlockwise from East (checked against FSLE ridge direction)") +
  theme_bw(base_size = 9)
ggsave(file.path(OUT, "fig_fsle_orientation_rose.png"), p_rose, width = 8, height = 5.5, dpi = 200)

message("Done.")
