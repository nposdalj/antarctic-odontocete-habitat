# =============================================================================
# Script  : 04_all_combos_contrast.R
# Section : 11_fsle_exploration (exploratory)
# Purpose : Detection vs non-detection contrasts of daily box-mean FSLE and
#           FSLV orientation (+/- 20 km) for every modeled species x site,
#           not only the models that retained FSLE/orientation. Statistics:
#             shift  : FSLE mean difference (det - non-det), standardised
#             extreme: difference in mean |FSLE - site median| (det - non-det),
#                      > 0 = detections on more extreme days (strong OR weak),
#                      i.e. the U-shape seen for BW37 at EI
#             orient : doubled-angle mean-vector distance (0-2)
#           p-values from a circular time-shift null (detection series shifted
#           against the environment by >= 20 days), which keeps the
#           autocorrelation of both series.
# Inputs  : outputs/11_fsle_exploration/fsle_box_daily_metrics.csv
#           outputs/04_acoustic_detection/presence_daily.csv
#           outputs/06_statistical_analyses/stage1/binned_data/<sp>_binned.csv
#           outputs/06_statistical_analyses/stage3/tables/final_model_terms.csv
# Outputs : outputs/11_fsle_exploration/all_combos_det_vs_nondet.csv
#           outputs/11_fsle_exploration/fig_all_combos_fsle_density.png
# Author  : Natalie Posdaljian (drafted with Claude Code)
# Date    : 2026-12-03
# Notes   : Days are those in the final-model bins (ice-excluded bins
#           dropped), as in 02_fsle_occurrence.R. Combinations with fewer than
#           5 detection or 5 non-detection days are skipped. Exploratory: no
#           correction for multiple testing.
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))
suppressPackageStartupMessages(library(tidyverse))

OUT <- file.path(OUT_DIR, "11_fsle_exploration")
BIN_DAYS <- 4; MIN_SHIFT <- 20; MIN_DAYS <- 5

box <- read_csv(file.path(OUT, "fsle_box_daily_metrics.csv"), show_col_types = FALSE) |>
  filter(box == "box20") |>
  select(site, date, FSLE = fsle_mean, orient = orient_mean)
pres <- read_csv(F_PRESENCE_DAILY, show_col_types = FALSE)
terms <- read_csv(file.path(OUT_DIR, "06_statistical_analyses", "stage3", "tables",
                            "final_model_terms.csv"), show_col_types = FALSE)

stats <- function(det, f, o) {
  med <- median(f)
  r <- 2 * o * pi / 180
  v1 <- c(mean(cos(r[det])), mean(sin(r[det]))); v0 <- c(mean(cos(r[!det])), mean(sin(r[!det])))
  c(shift = (mean(f[det]) - mean(f[!det])) / sd(f),
    extreme = (mean(abs(f[det] - med)) - mean(abs(f[!det] - med))) / sd(f),
    orient = sqrt(sum((v1 - v0)^2)))
}

combos <- expand_grid(species = MODELED_SPECIES, site = SITE_ORDER)
daily_all <- list()
res <- pmap_dfr(combos, function(species, site) {
  f <- file.path(OUT_DIR, "06_statistical_analyses", "stage1", "binned_data",
                 paste0(species, "_binned.csv"))
  b <- read_csv(f, show_col_types = FALSE) |> filter(site == !!site, !ice_excluded)
  if (nrow(b) == 0) return(NULL)
  days <- tibble(date = as.Date(unlist(map(b$bin_start, \(s) s + 0:(BIN_DAYS - 1)))))
  d <- pres |> filter(site == !!site) |> select(date, y = all_of(species)) |>
    inner_join(days, by = "date") |> inner_join(filter(box, site == !!site), by = "date") |>
    filter(!is.na(FSLE), !is.na(orient)) |> mutate(det = y > 0) |> arrange(date)
  if (sum(d$det) < MIN_DAYS || sum(!d$det) < MIN_DAYS) return(NULL)
  daily_all[[paste(species, site)]] <<- d |> mutate(species = species, site = site)
  n <- nrow(d)
  obs <- stats(d$det, d$FSLE, d$orient)
  null <- t(sapply(MIN_SHIFT:(n - MIN_SHIFT), \(s)
    stats(d$det[((seq_len(n) - 1 + s) %% n) + 1], d$FSLE, d$orient)))
  retained <- terms |> filter(species == !!species, site == !!site) |> pull(term)
  tibble(species, site, n_days = n, n_det = sum(d$det), n_nondet = sum(!d$det),
         fsle_in_model = any(grepl("FSLE", retained)),
         orient_in_model = any(grepl("fsle_orient", retained)),
         fsle_det = mean(d$FSLE[d$det]), fsle_nondet = mean(d$FSLE[!d$det]),
         shift_std = obs["shift"], p_shift = mean(abs(null[, "shift"]) >= abs(obs["shift"])),
         extreme_std = obs["extreme"], p_extreme = mean(null[, "extreme"] >= obs["extreme"]),
         orient_dist = obs["orient"], p_orient = mean(null[, "orient"] >= obs["orient"]),
         n_shifts = nrow(null))
})
write_csv(res, file.path(OUT, "all_combos_det_vs_nondet.csv"))
print(res |> mutate(across(where(is.double), \(x) round(x, 3))), width = 200, n = 50)

dd <- bind_rows(daily_all) |>
  mutate(combo = factor(paste(species, site),
                        paste(rep(MODELED_SPECIES, each = 3), SITE_ORDER)),
         Detection = if_else(det, "Detection days", "Non-detection days"))
p <- ggplot(dd, aes(FSLE, fill = Detection, colour = Detection)) +
  geom_density(alpha = 0.3) +
  facet_wrap(~combo, scales = "free_y", ncol = 3, drop = TRUE) +
  scale_fill_manual(values = c("#D81B60", "grey50")) +
  scale_colour_manual(values = c("#D81B60", "grey40")) +
  labs(x = expression("Daily box-mean FSLE (day"^-1*"; more negative = stronger)"),
       y = "Density", fill = NULL, colour = NULL) +
  theme_bw(base_size = 9) + theme(legend.position = "top")
ggsave(file.path(OUT, "fig_all_combos_fsle_density.png"), p, width = 7, height = 9,
       dpi = 200, device = ragg::agg_png, bg = "white")
