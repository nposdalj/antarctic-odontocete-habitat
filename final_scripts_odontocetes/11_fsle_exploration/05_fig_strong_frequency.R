# =============================================================================
# Script  : 05_fig_strong_frequency.R
# Section : 11_fsle_exploration (supplementary figure)
# Purpose : Manuscript version of the strong-FSLE frequency maps: per-cell
#           percentage of days with strong FSLE in the +/- 40 km window
#           around each recorder, during the recording period (top) and in
#           the same calendar months of 2011-2019 (bottom), with the
#           +/- 20 km model box outlined.
# Inputs  : final_scripts_odontocetes/config.R
#           outputs/11_fsle_exploration/fsle_strong_frequency_maps.csv
#             (01_fsle_fields.R)
# Outputs : outputs/11_fsle_exploration/fig_fsle_strong_frequency_ms.png
# Author  : Natalie Posdaljian (drafted with Claude Code)
# Date    : 2026-12-03
# Notes   : Strong = FSLE at or below the pooled 90th percentile of |FSLE|
#           (fsle_threshold.csv). Same colour scale in all panels.
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

OUT <- file.path(OUT_DIR, "11_fsle_exploration")
fm <- read_csv(file.path(OUT, "fsle_strong_frequency_maps.csv"), show_col_types = FALSE) |>
  mutate(period = factor(recode(period, deployment = "Recording period",
                                reference = "Same months, 2011–2019"),
                         c("Recording period", "Same months, 2011–2019")))
fmax <- max(fm$freq_strong, na.rm = TRUE)
site_title <- c(EI = "EI (2014)", KGI = "KGI (2015–16)", CI = "CI (2016)")
deg_lon <- function(x) paste0(abs(x), "°W")
deg_lat <- function(x) paste0(formatC(abs(x), format = "f", digits = 1), "°S")

site_plot <- function(s) {
  st <- SITES[SITES$site == s, ]
  d <- filter(fm, site == s)
  ggplot(d, aes(lon, lat, fill = 100 * freq_strong)) +
    geom_raster() +
    annotate("rect", xmin = st$box_lon_min, xmax = st$box_lon_max,
             ymin = st$box_lat_min, ymax = st$box_lat_max,
             fill = NA, colour = "white", linewidth = 0.5, linetype = "dashed") +
    annotate("point", x = st$lon, y = st$lat, shape = 21, fill = "white",
             colour = SITE_COLORS[[s]], size = 2, stroke = 1) +
    facet_wrap(~period, ncol = 1) +
    scale_fill_viridis_c(option = "magma", limits = c(0, 100 * fmax), na.value = "grey60",
                         name = "Days with\nstrong FSLE (%)") +
    scale_x_continuous(labels = deg_lon, breaks = scales::breaks_pretty(3), expand = c(0, 0)) +
    scale_y_continuous(labels = deg_lat, breaks = scales::breaks_pretty(3), expand = c(0, 0)) +
    coord_quickmap() +
    labs(title = site_title[[s]], x = NULL, y = NULL) +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", hjust = 0.5),
          strip.background = element_rect(fill = "grey92"))
}

fig <- wrap_plots(map(SITE_ORDER, site_plot), nrow = 1) +
  plot_layout(guides = "collect")
ggsave(file.path(OUT, "fig_fsle_strong_frequency_ms.png"), fig, width = 7.5, height = 4.2,
       dpi = 300, device = ragg::agg_png, bg = "white")
