# =============================================================================
# Script  : bremen_02_compare_maps.R
# Section : Supplement - sea-ice maps around the sites (AMSR2 + MODIS)
# Purpose : Map AMSR2 ASI sea-ice concentration (University of Bremen,
#           6.25 km) around a site on selected detection days, next to the
#           MODIS true-colour image of the same day, with the +/-20 km box,
#           the recorder and the 15% ice edge, to show where the ice was
#           relative to the site (e.g., open water inside the box on days of
#           high box-mean concentration).
# Inputs  : DOWNLOAD_DIR/bremen_asi/asi_s6250_<year>_region.tif
#           DOWNLOAD_DIR/modis_truecolor/<site>_<date>_<sat>.jpg (modis_01_fetch.R)
#           outputs/03_sea_ice/amsr2_daily_site.csv (amsr2_site_series.R)
#           F_PRESENCE_DAILY
# Outputs : outputs/03_sea_ice/ice_maps_modis.png/.pdf (2 x 2 grid of
#           AMSR2/MODIS pairs, 7.1 in wide: place at full text width)
# Author  : Natalie Posdaljian
# Date    : 2026-11-20
# Project : Odontocete acoustic occurrence and habitat associations at three
#           HARP sites in the South Shetland Islands (EI, KGI, CI)
# Notes   : Dates were chosen from the MODIS contact sheets (cloud-free over
#           the box). KGI 2015-10-05 (killer whale under heavy ice) was fully
#           clouded in both MODIS images and is not mapped. The comparison
#           with the Copernicus reanalysis ice was removed (decision
#           N. Posdaljian 2026-11-20: Copernicus ice is not used).
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))
suppressPackageStartupMessages({ library(tidyverse); library(terra); library(patchwork) })

SECTION <- "03_sea_ice"
EDGE_PCT <- 15
MAP_HALF_M <- 60000
MAP_DATES <- tribble(~site, ~date, ~sat,
                     "CI", "2016-05-11", "Terra",
                     "CI", "2016-08-17", "Terra",
                     "CI", "2016-08-21", "Aqua",
                     "CI", "2016-09-02", "Terra")

asi <- rast(sort(list.files(file.path(DOWNLOAD_DIR, "bremen_asi"), pattern = "_region[.]tif$",
                            full.names = TRUE)))
asi[asi > 100] <- NA
site_series <- read_csv(out_path(SECTION, "amsr2_daily_site.csv"), show_col_types = FALSE) |>
  mutate(date = as.Date(date))
presence <- read_csv(F_PRESENCE_DAILY, show_col_types = FALSE) |> mutate(date = as.Date(date))
boxes <- site_boxes(BOX_HALF_KM)

centre <- function(st) {
  s <- SITES[SITES$site == st, ]
  crds(project(vect(data.frame(x = s$lon, y = s$lat), geom = c("x", "y"), crs = "EPSG:4326"),
               "EPSG:3031"))
}
box_3031 <- function(st) {   # box outline, densified so its edges follow the projection
  b <- boxes[boxes$site == st, ]
  lon <- seq(b$lon_min, b$lon_max, length.out = 20); lat <- seq(b$lat_min, b$lat_max, length.out = 20)
  ring <- data.frame(x = c(lon, rep(b$lon_max, 20), rev(lon), rep(b$lon_min, 20)),
                     y = c(rep(b$lat_min, 20), lat, rep(b$lat_max, 20), rev(lat)))
  as.data.frame(crds(project(vect(ring, geom = c("x", "y"), crs = "EPSG:4326"), "EPSG:3031")))
}

# Orientation key (first pair only; all panels share the same projection and
# window): north arrow (in EPSG:3031 true north at a point (x, y) points away
# from the South Pole at the origin, i.e. along (x, y)) and a 20 km scale bar.
orient_layers <- function(xy, win) {
  ang <- atan2(xy[2], xy[1]); len <- 9000
  cx <- win$xmax - 13500; cy <- win$ymax - 13500           # centre of the arrow key
  bx0 <- win$xmax - 25000; by0 <- win$ymin + 6000         # scale bar (20 km)
  list(annotate("rect", xmin = cx - 11000, xmax = cx + 11000, ymin = cy - 11000, ymax = cy + 11000,
                fill = "white", alpha = 0.85, colour = NA),
       annotate("segment", x = cx - 0.6 * len * cos(ang), y = cy - 0.6 * len * sin(ang),
                xend = cx + 0.4 * len * cos(ang), yend = cy + 0.4 * len * sin(ang),
                linewidth = 0.5, arrow = arrow(length = unit(0.12, "cm"), type = "closed")),
       annotate("text", x = cx + 0.85 * len * cos(ang), y = cy + 0.85 * len * sin(ang),
                label = "N", size = 7 / .pt, fontface = "bold"),
       annotate("rect", xmin = bx0 - 2000, xmax = bx0 + 22000, ymin = by0 - 4000, ymax = by0 + 9000,
                fill = "white", alpha = 0.85, colour = NA),
       annotate("segment", x = bx0, xend = bx0 + 20000, y = by0, yend = by0, linewidth = 0.8),
       annotate("text", x = bx0 + 10000, y = by0 + 1500, label = "20 km", vjust = 0,
                size = 6.5 / .pt))
}

panel_pair <- function(site, date, sat, orient = FALSE) {
  st <- site; d <- as.Date(date); xy <- centre(st)
  win <- ext(xy[1] - MAP_HALF_M, xy[1] + MAP_HALF_M, xy[2] - MAP_HALF_M, xy[2] + MAP_HALF_M)
  r <- crop(project(asi[[format(d, "%Y%m%d")]], "EPSG:3031", method = "near"), win)
  df <- as.data.frame(r, xy = TRUE, na.rm = FALSE) |> setNames(c("x", "y", "pct"))
  bx <- box_3031(st)
  day <- site_series[site_series$site == st & site_series$date == d, ]
  sp <- presence |> filter(site == st, date == d) |>
    pivot_longer(any_of(c(MODELED_SPECIES, "BW58"))) |> filter(value > 0) |> pull(name)
  edge_txt <- if (is.na(day$dist_ice_edge_km)) "" else if (day$dist_ice_edge_km >= 0)
    sprintf("recorder %.0f km outside the ice edge", day$dist_ice_edge_km) else
    sprintf("recorder %.0f km inside the ice edge", -day$dist_ice_edge_km)
  common <- list(geom_path(data = bx, aes(x, y), inherit.aes = FALSE, colour = "red", linewidth = 0.5),
                 annotate("point", x = xy[1], y = xy[2], shape = 21, fill = "yellow", size = 1.6),
                 coord_equal(xlim = c(win$xmin, win$xmax), ylim = c(win$ymin, win$ymax), expand = FALSE),
                 theme_void(base_size = 8),
                 theme(plot.title = element_text(size = 7, hjust = 0.5,
                                                 margin = margin(t = 3, b = 2))))
  p_asi <- ggplot(df, aes(x, y, fill = pct)) + geom_raster() +
    geom_contour(aes(z = pct), breaks = EDGE_PCT, colour = "white", linewidth = 0.4, na.rm = TRUE) +
    scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 100),
                         na.value = "grey60", name = "AMSR2 sea-ice concentration (%)") +
    labs(title = "AMSR2 ASI") + common
  img <- jpeg::readJPEG(file.path(DOWNLOAD_DIR, "modis_truecolor",
                                  sprintf("%s_%s_%s.jpg", st, d, sat)))
  p_mod <- ggplot() +
    annotation_raster(img, win$xmin, win$xmax, win$ymin, win$ymax) +
    labs(title = sprintf("MODIS %s true colour", sat)) + common +
    (if (orient) orient_layers(xy, win))
  # Pair title (date, species, box summary) spans both maps
  head <- ggplot() + theme_void() +
    labs(title = sprintf("%s, %s (%s detected)", st, format(d, "%d %b %Y"), paste(sp, collapse = ", ")),
         subtitle = sprintf("Box mean %.0f%%; open water %.0f%% of box;\n%s",
                            100 * day$ice_conc, 100 * day$open_water_frac, edge_txt)) +
    theme(plot.title = element_text(size = 8, face = "bold"),
          plot.subtitle = element_text(size = 7, margin = margin(t = 1, b = 0)))
  head / (p_asi | p_mod) + plot_layout(heights = unit(c(0, 1), c("cm", "null")))
}
maps <- pmap(mutate(MAP_DATES, orient = row_number() == 1), panel_pair)
fig <- wrap_plots(maps, ncol = 2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = 8, vjust = 0.8),
        legend.text = element_text(size = 7), legend.key.height = unit(0.3, "cm"),
        legend.key.width = unit(1.2, "cm"))
# Laid out for full text width (7.1 in): fonts print at their nominal size.
for (ext in c("png", "pdf")) ggsave(out_path(SECTION, paste0("ice_maps_modis.", ext)), fig,
                                    width = 7.1, height = 4.9, dpi = 300)
