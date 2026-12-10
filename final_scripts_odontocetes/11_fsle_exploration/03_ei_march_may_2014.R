# =============================================================================
# Script  : 03_ei_march_may_2014.R
# Section : 11_fsle_exploration (exploratory; draft supplementary figure)
# Purpose : FSLE around Elephant Island (EI) in March and May 2014, the two
#           months that drive the sperm whale and BW37 FSLE associations at EI
#           (strongest FSLE with no sperm whale detections in March; weakest
#           FSLE with near-daily detections in May). Draft figure:
#             a-b  monthly mean FSLE, +/- 40 km window, March and May 2014,
#                  with the +/- 20 km model box outlined;
#             c-d  share of days with strong FSLE per cell in those months;
#             e    daily box-mean FSLE (+/- 20 km) over the EI recording
#                  period against the 2011-2019 10th-90th percentile for the
#                  same calendar day, with days with sperm whale and BW37
#                  detections marked.
# Inputs  : final_scripts_odontocetes/config.R
#           DOWNLOAD_DIR/aviso_fsle/EI_fsle_YYYY.nc (+/- 40 km box crops)
#           outputs/11_fsle_exploration/fsle_box_daily_metrics.csv,
#             fsle_threshold.csv (01_fsle_fields.R)
#           outputs/04_acoustic_detection/presence_daily.csv
# Outputs : outputs/11_fsle_exploration/fig_ei_march_may_2014.png
# Author  : Natalie Posdaljian (drafted with Claude Code)
# Date    : 2026-12-03
# Project : Odontocete acoustic occurrence and habitat associations at three
#           HARP sites in the South Shetland Islands (EI, KGI, CI)
# Notes   : Run after 01_fsle_fields.R. FSLE is backward-in-time (negative;
#           more negative = stronger stirring). Strong = at or below the
#           regional threshold in fsle_threshold.csv (|FSLE| >= 90th
#           percentile, 2011-2019). Land / missing cells are grey.
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))
suppressPackageStartupMessages({
  library(tidyverse)
  library(ncdf4)
  library(patchwork)
})

OUT <- file.path(OUT_DIR, "11_fsle_exploration")
FSLE_DIR <- file.path(DOWNLOAD_DIR, "aviso_fsle")
ei_site <- SITES[SITES$site == "EI", ]
thr <- read_csv(file.path(OUT, "fsle_threshold.csv"), show_col_types = FALSE)
strong_thr <- as.numeric(thr[1, sapply(thr, is.numeric)][1])
message("Strong-FSLE threshold: ", signif(strong_thr, 3), " day^-1")

# --- Gridded fields, 2014 -----------------------------------------------------
nc <- nc_open(file.path(FSLE_DIR, "EI_fsle_2014.nc"))
lon <- as.vector(ncvar_get(nc, "lon")); lon <- ifelse(lon > 180, lon - 360, lon)
lat <- as.vector(ncvar_get(nc, "lat"))
tu <- ncatt_get(nc, "time", "units")$value
dates <- as.Date(as.vector(ncvar_get(nc, "time")),
                 origin = as.Date(str_extract(tu, "\\d{4}-\\d{2}-\\d{2}")))
fsle <- ncvar_get(nc, "fsle_max", collapse_degen = FALSE)
nc_close(nc)

month_maps <- map_dfr(c(March = 3, May = 5), function(m) {
  k <- which(format(dates, "%Y") == "2014" & as.integer(format(dates, "%m")) == m)
  sub <- fsle[, , k, drop = FALSE]
  expand_grid(i = seq_along(lon), j = seq_along(lat)) |>
    mutate(lon = lon[i], lat = lat[j],
           mean_fsle = map2_dbl(i, j, \(a, b) mean(sub[a, b, ], na.rm = TRUE)),
           frac_strong = map2_dbl(i, j, \(a, b) mean(sub[a, b, ] <= strong_thr, na.rm = TRUE)),
           n_days = length(k))
}, .id = "month") |>
  mutate(month = factor(paste(month, "2014"), c("March 2014", "May 2014")),
         across(c(mean_fsle, frac_strong), \(x) ifelse(is.nan(x), NA, x)))

box20 <- tibble(xmin = ei_site$box_lon_min, xmax = ei_site$box_lon_max,
                ymin = ei_site$box_lat_min, ymax = ei_site$box_lat_max)
map_theme <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.title = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold"))
deg_lon <- function(x) paste0(abs(x), "°W")
deg_lat <- function(x) paste0(formatC(abs(x), format = "f", digits = 1), "°S")
map_layers <- list(
  geom_rect(data = box20, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = NA, colour = "black", linewidth = 0.4,
            linetype = "dashed"),
  annotate("point", x = ei_site$lon, y = ei_site$lat, shape = 21, fill = "white",
           colour = SITE_COLORS[["EI"]], size = 2.2, stroke = 1.1),
  facet_wrap(~month, nrow = 1),
  scale_x_continuous(labels = deg_lon, breaks = seq(-56.5, -55, 0.5), expand = c(0, 0)),
  scale_y_continuous(labels = deg_lat, expand = c(0, 0)),
  coord_quickmap(), map_theme)

p_mean <- ggplot(month_maps, aes(lon, lat, fill = pmax(mean_fsle, -0.4))) +
  geom_raster() +
  scale_fill_viridis_c(option = "inferno", limits = c(-0.4, 0), na.value = "grey60",
                       name = expression("Mean FSLE (day"^-1*")")) +
  map_layers
p_freq <- ggplot(month_maps, aes(lon, lat, fill = frac_strong)) +
  geom_raster() +
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, NA),
                       na.value = "grey60", labels = scales::percent,
                       name = "Days with\nstrong FSLE") +
  map_layers

# --- Daily box mean vs climatology, with detections ---------------------------
box <- read_csv(file.path(OUT, "fsle_box_daily_metrics.csv"), show_col_types = FALSE) |>
  filter(site == "EI", box == "box20")
clim <- box |>
  filter(between(as.integer(format(date, "%Y")), 2011, 2019)) |>
  mutate(doy = as.integer(format(date, "%j"))) |>
  group_by(doy) |>
  summarise(lo = quantile(fsle_mean, 0.1, na.rm = TRUE),
            hi = quantile(fsle_mean, 0.9, na.rm = TRUE), .groups = "drop")
rec <- box |>
  filter(date >= as.Date(ei_site$rec_start), date <= as.Date(ei_site$rec_end)) |>
  mutate(doy = as.integer(format(date, "%j"))) |>
  left_join(clim, by = "doy")
pres <- read_csv(F_PRESENCE_DAILY, show_col_types = FALSE) |>
  filter(site == "EI") |>
  select(date, Pm, BW37) |>
  pivot_longer(c(Pm, BW37), names_to = "signal", values_to = "minutes") |>
  filter(minutes > 0) |>
  mutate(signal = factor(recode(signal, Pm = "Sperm whale", BW37 = "BW37"),
                         c("Sperm whale", "BW37")))
y_top <- 0.02
p_ts <- ggplot(rec, aes(date)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") +
  geom_line(aes(y = fsle_mean), colour = "black", linewidth = 0.5) +
  annotate("rect", xmin = as.Date(c("2014-03-01", "2014-05-01")),
           xmax = as.Date(c("2014-03-31", "2014-05-31")), ymin = -Inf, ymax = Inf,
           fill = "#E69F00", alpha = 0.12) +
  geom_point(data = pres, aes(x = date, y = y_top + 0.012 * as.integer(signal),
                              colour = signal), shape = 15, size = 1.2) +
  scale_colour_manual(values = c("Sperm whale" = "#0072B2", BW37 = "#009E73"),
                      name = "Detection days") +
  scale_x_date(date_breaks = "1 month", date_labels = "%b %Y", expand = c(0.01, 0)) +
  labs(x = NULL, y = expression("Box-mean FSLE (day"^-1*")")) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        legend.key.size = unit(0.3, "cm"))

fig <- (p_mean / p_freq / p_ts) +
  plot_layout(heights = c(1, 1, 0.8)) +
  plot_annotation(tag_levels = "a")
ggsave(file.path(OUT, "fig_ei_march_may_2014.png"), fig, width = 6.5, height = 8.5,
       dpi = 300, device = ragg::agg_png, bg = "white")

month_maps |>
  group_by(month) |>
  summarise(n_days = first(n_days), mean_fsle = mean(mean_fsle, na.rm = TRUE),
            frac_strong = mean(frac_strong, na.rm = TRUE)) |>
  print()
