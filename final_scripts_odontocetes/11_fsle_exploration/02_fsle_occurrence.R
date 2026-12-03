# =============================================================================
# Script  : 02_fsle_occurrence.R
# Section : 11_fsle_exploration (exploratory; not part of the manuscript
#           pipeline)
# Purpose : For the four species x site combinations whose final habitat
#           models retained FSLE and/or FSLV orientation (Pm-EI, BW37-EI,
#           Pm-CI, Gm-CI):
#             (1) summarise the fitted FSLE / orientation smooths (shape,
#                 edf, p, AR(1) robustness) from the saved model tables and
#                 response-curve data;
#             (2) association of FSLE and orientation with each other and
#                 with the other retained predictors (4-day model bins);
#             (3) descriptive comparison of FSLE and orientation on detection
#                 vs non-detection days (daily) and bins (4-day), for the
#                 +/- 20 km and +/- 40 km boxes, with uncertainty from a
#                 moving-block bootstrap and a time-shift (circular shift)
#                 null that respects autocorrelation.
#           No new habitat models are fitted.
# Inputs  : final_scripts_odontocetes/config.R
#           outputs/04_acoustic_detection/presence_daily.csv
#           outputs/06_statistical_analyses/stage1/binned_data/<sp>_binned.csv
#           outputs/06_statistical_analyses/stage3/tables/{final_model_terms,
#             final_model_summary, ar1_sensitivity_terms,
#             final_model_concurvity}.csv
#           outputs/08_results_gams/main_stage3_habitat_response_curves_data.csv
#           outputs/11_fsle_exploration/fsle_box_daily_metrics.csv
#             (01_fsle_fields.R)
# Outputs : outputs/11_fsle_exploration/
#             focal_model_terms.csv        smooth summaries + robustness
#             focal_curve_shapes.csv       where each FSLE/orientation smooth
#                                          is above/below zero (CI)
#             focal_predictor_assoc.csv    FSLE/orientation vs other terms
#             focal_det_vs_nondet.csv      detection vs non-detection contrasts
#             fig_focal_det_vs_nondet.png
# Author  : Natalie Posdaljian (exploration drafted with Claude Code)
# Date    : 2026-12-03
# Project : Odontocete acoustic occurrence and habitat associations at three
#           HARP sites in the South Shetland Islands (EI, KGI, CI)
# Notes   : - Run from the repository root after 01_fsle_fields.R.
#           - Days are restricted to the model bins kept after the sea-ice
#             filter (ice_excluded == FALSE), so daily and 4-day contrasts use
#             the same recording days as the final models.
#           - Orientation contrasts use axial (doubled-angle) means.
#           - Block bootstrap: circular moving blocks of BLOCK_DAYS days
#             (daily) or BLOCK_BINS bins (4-day), close to the e-folding time
#             of box-mean FSLE (9-12 days; fsle_persistence.csv).
#           - Time-shift null: the detection series is circularly shifted
#             against the environmental series by every offset of at least
#             MIN_SHIFT_DAYS; p = share of shifts with |statistic| >= observed.
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })

OUT <- file.path(OUT_DIR, "11_fsle_exploration")
S3  <- file.path(OUT_DIR, "06_statistical_analyses", "stage3", "tables")
FOCAL <- tribble(~species, ~site, ~terms,
                 "Pm",   "EI", "FSLE+orient",
                 "BW37", "EI", "FSLE+orient",
                 "Pm",   "CI", "FSLE",
                 "Gm",   "CI", "orient")
BIN_DAYS <- 4; BLOCK_DAYS <- 10; BLOCK_BINS <- 3; MIN_SHIFT_DAYS <- 20; N_BOOT <- 2000
set.seed(20261203)

# -----------------------------------------------------------------------------
# 1. Model term summaries
# -----------------------------------------------------------------------------
terms <- read_csv(file.path(S3, "final_model_terms.csv"), show_col_types = FALSE)
ar1   <- read_csv(file.path(S3, "ar1_sensitivity_terms.csv"), show_col_types = FALSE)
summ  <- read_csv(file.path(S3, "final_model_summary.csv"), show_col_types = FALSE)
conc  <- read_csv(file.path(S3, "final_model_concurvity.csv"), show_col_types = FALSE)
focal_terms <- terms %>% semi_join(FOCAL, by = c("species", "site")) %>%
  left_join(select(ar1, species, site, term, p_tmb, p_ar1, ar1_supported, p_reference, holds),
            by = c("species", "site", "term")) %>%
  left_join(select(conc, species, site, term, concurvity_worst = worst, concurvity_observed = observed),
            by = c("species", "site", "term")) %>%
  left_join(select(summ, species, site, n_bins, n_detection_bins, low_sample, dev_expl,
                   resid_acf_ok, formula), by = c("species", "site")) %>%
  select(species, site, term, edf, p_value, dev_expl_term, shape, direction, p_tmb, p_ar1,
         ar1_supported, p_reference, robust = holds, concurvity_worst, concurvity_observed,
         n_bins, n_detection_bins, low_sample, dev_expl, resid_acf_ok, formula)
write_csv(focal_terms, file.path(OUT, "focal_model_terms.csv"))

curves <- read_csv(file.path(OUT_DIR, "08_results_gams", "main_stage3_habitat_response_curves_data.csv"),
                   show_col_types = FALSE) %>%
  semi_join(FOCAL, by = c("species", "site")) %>%
  filter(variable %in% c("FSLE", "fsle_orient"))
curve_shapes <- curves %>% group_by(species, site, variable) %>% arrange(x, .by_group = TRUE) %>%
  summarise(x_min = min(x), x_max = max(x),
            x_at_max = x[which.max(.estimate)], x_at_min = x[which.min(.estimate)],
            est_range = max(.estimate) - min(.estimate),
            x_ci_above0 = paste(sprintf("%.3g", range(x[.lower_ci > 0])), collapse = " to "),
            x_ci_below0 = paste(sprintf("%.3g", range(x[.upper_ci < 0])), collapse = " to "),
            .groups = "drop")
write_csv(curve_shapes, file.path(OUT, "focal_curve_shapes.csv"))

# -----------------------------------------------------------------------------
# 2. Daily and binned data for the focal combinations
# -----------------------------------------------------------------------------
pres <- read_csv(file.path(OUT_DIR, "04_acoustic_detection", "presence_daily.csv"), show_col_types = FALSE)
box  <- read_csv(file.path(OUT, "fsle_box_daily_metrics.csv"), show_col_types = FALSE) %>%
  select(site, box, date, FSLE = fsle_mean, orient = orient_mean, frac_strong) %>%
  pivot_wider(names_from = box, values_from = c(FSLE, orient, frac_strong))

axial_mean <- function(th) { r <- 2 * th * pi / 180; atan2(mean(sin(r)), mean(cos(r))) * 90 / pi }
axial_R    <- function(th) { r <- 2 * th * pi / 180; sqrt(mean(sin(r))^2 + mean(cos(r))^2) }
axd <- function(a, b) { d <- (a - b) %% 180; ifelse(d > 90, d - 180, d) }

combo_data <- pmap(FOCAL, function(species, site, terms) {
  b <- read_csv(file.path(OUT_DIR, "06_statistical_analyses", "stage1", "binned_data",
                          paste0(species, "_binned.csv")), show_col_types = FALSE) %>%
    filter(site == !!site, !ice_excluded)
  days <- b %>% transmute(bin_start, date = map(bin_start, ~ .x + 0:(BIN_DAYS - 1))) %>% unnest(date)
  daily <- pres %>% filter(site == !!site) %>% select(date, rec_minutes, y = all_of(species)) %>%
    inner_join(days, by = "date") %>% left_join(filter(box, site == !!site), by = "date") %>%
    mutate(det = y > 0) %>% arrange(date)
  binned <- daily %>% group_by(bin_start) %>%
    summarise(det = any(det), y = mean(y),
              across(starts_with("FSLE_"), mean), across(starts_with("frac_strong_"), mean),
              across(starts_with("orient_"), axial_mean), .groups = "drop") %>% arrange(bin_start)
  list(species = species, site = site, daily = daily, binned = binned, model_bins = b)
})
names(combo_data) <- paste(FOCAL$species, FOCAL$site, sep = "-")

# Check: re-binned main-box values reproduce the model inputs.
walk(combo_data, function(cd) {
  j <- inner_join(cd$binned, cd$model_bins, by = "bin_start")
  message(sprintf("%s-%s: %d model bins, %d rebinned; max |dFSLE| %.1e; max axial |d orient| %.1e",
                  cd$species, cd$site, nrow(cd$model_bins), nrow(cd$binned),
                  max(abs(j$FSLE_box20 - j$FSLE)), max(abs(axd(j$orient_box20, j$fsle_orient)))))
})

# -----------------------------------------------------------------------------
# 3. Association of FSLE / orientation with the other retained predictors
# -----------------------------------------------------------------------------
# Linear-linear: Spearman rho. Orientation (axial) vs linear x: circular-
# linear correlation = sqrt(R^2) of lm(x ~ sin 2theta + cos 2theta).
circ_lin <- function(th, x) {
  ok <- !is.na(th) & !is.na(x)
  sqrt(summary(lm(x[ok] ~ sin(2 * th[ok] * pi / 180) + cos(2 * th[ok] * pi / 180)))$r.squared)
}
assoc <- map_dfr(combo_data, function(cd) {
  b <- cd$model_bins
  preds <- focal_terms %>% filter(species == cd$species, site == cd$site) %>%
    pull(term) %>% str_remove_all("^s\\(|\\)$")
  others <- unique(c(setdiff(preds, c("FSLE", "fsle_orient")), "FSLE", "EKE_mid", "mixed_layer_anom",
                     "temperature_deep_anom", "temperature_surface_anom"))
  others <- intersect(others, names(b))
  bind_rows(
    map_dfr(setdiff(others, "FSLE"), ~ tibble(var1 = "FSLE", var2 = .x,
                                              stat = "spearman_rho", value = cor(b$FSLE, b[[.x]], method = "spearman",
                                                                                 use = "complete.obs"))),
    map_dfr(others, ~ tibble(var1 = "fsle_orient", var2 = .x, stat = "circular_linear_r",
                             value = circ_lin(b$fsle_orient, b[[.x]])))
  ) %>% mutate(species = cd$species, site = cd$site, in_model = var2 %in% preds, .before = 1)
})
write_csv(assoc, file.path(OUT, "focal_predictor_assoc.csv"))

# -----------------------------------------------------------------------------
# 4. Detection vs non-detection contrasts
# -----------------------------------------------------------------------------
# Statistics on a (det, x) series:
#   linear x : difference in means (det - non-det) and the standardised
#              difference (/ pooled SD);
#   axial x  : axial difference in mean direction (det - non-det) and the
#              distance between the doubled-angle mean vectors (0-2).
stat_fun <- function(det, x, axial) {
  ok <- !is.na(x); det <- det[ok]; x <- x[ok]
  if (sum(det) < 2 || sum(!det) < 2) return(c(a = NA, b = NA))
  if (!axial) {
    d <- mean(x[det]) - mean(x[!det])
    c(a = d, b = d / sqrt((var(x[det]) + var(x[!det])) / 2))
  } else {
    r <- 2 * x * pi / 180
    v1 <- c(mean(cos(r[det])), mean(sin(r[det]))); v0 <- c(mean(cos(r[!det])), mean(sin(r[!det])))
    c(a = axd(atan2(v1[2], v1[1]) * 90 / pi, atan2(v0[2], v0[1]) * 90 / pi),
      b = sqrt(sum((v1 - v0)^2)))
  }
}
block_boot <- function(det, x, axial, L) {
  n <- length(x); nb <- ceiling(n / L)
  t(replicate(N_BOOT, {
    st <- sample.int(n, nb, replace = TRUE)
    idx <- as.vector(sapply(st, function(s) ((s - 1 + 0:(L - 1)) %% n) + 1))[1:n]
    stat_fun(det[idx], x[idx], axial)
  }))
}
shift_null <- function(det, x, axial, min_shift) {
  n <- length(x); sh <- min_shift:(n - min_shift)
  if (length(sh) < 1) return(matrix(NA, 0, 2))
  t(sapply(sh, function(s) stat_fun(det[((seq_len(n) - 1 + s) %% n) + 1], x, axial)))
}
contrast <- function(det, x, axial, L, min_shift) {
  obs <- stat_fun(det, x, axial)
  bt <- block_boot(det, x, axial, L)
  nl <- shift_null(det, x, axial, min_shift)
  ci_a <- if (axial) {   # axial CI of the direction difference, centred on obs
    quantile(axd(bt[, 1], obs[1]), c(0.025, 0.975), na.rm = TRUE) + obs[1]
  } else quantile(bt[, 1], c(0.025, 0.975), na.rm = TRUE)
  tibble(stat_a = obs[1], ci_a_lo = ci_a[1], ci_a_hi = ci_a[2],
         stat_b = obs[2], ci_b_lo = quantile(bt[, 2], 0.025, na.rm = TRUE),
         ci_b_hi = quantile(bt[, 2], 0.975, na.rm = TRUE),
         p_shift = if (nrow(nl) > 0) mean(nl[, 2] >= obs[2] - 1e-12, na.rm = TRUE) else NA,
         n_shifts = nrow(nl))
}
# For the linear statistic the shift p-value uses |standardised difference|.
contrast_lin <- function(det, x, L, min_shift) {
  obs <- stat_fun(det, x, FALSE); bt <- block_boot(det, x, FALSE, L)
  nl <- shift_null(det, x, FALSE, min_shift)
  tibble(stat_a = obs[1], ci_a_lo = quantile(bt[, 1], 0.025, na.rm = TRUE),
         ci_a_hi = quantile(bt[, 1], 0.975, na.rm = TRUE), stat_b = obs[2],
         ci_b_lo = quantile(bt[, 2], 0.025, na.rm = TRUE), ci_b_hi = quantile(bt[, 2], 0.975, na.rm = TRUE),
         p_shift = mean(abs(nl[, 2]) >= abs(obs[2]) - 1e-12, na.rm = TRUE), n_shifts = nrow(nl))
}

res <- map_dfr(combo_data, function(cd) {
  map_dfr(c("daily", "binned"), function(scale) {
    d <- cd[[scale]]
    L <- if (scale == "daily") BLOCK_DAYS else BLOCK_BINS
    ms <- if (scale == "daily") MIN_SHIFT_DAYS else ceiling(MIN_SHIFT_DAYS / BIN_DAYS)
    map_dfr(c("box20", "box40"), function(bx) {
      xF <- d[[paste0("FSLE_", bx)]]; xS <- d[[paste0("frac_strong_", bx)]]; xO <- d[[paste0("orient_", bx)]]
      bind_rows(
        contrast_lin(d$det, xF, L, ms) %>% mutate(variable = "FSLE"),
        contrast_lin(d$det, xS, L, ms) %>% mutate(variable = "frac_strong"),
        contrast(d$det, xO, TRUE, L, ms) %>% mutate(variable = "fsle_orient")
      ) %>% mutate(
        box = bx, scale = scale, n = sum(!is.na(xF)), n_det = sum(d$det), n_nondet = sum(!d$det),
        det_mean = c(mean(xF[d$det]), mean(xS[d$det]), axial_mean(na.omit(xO[d$det]))),
        nondet_mean = c(mean(xF[!d$det]), mean(xS[!d$det]), axial_mean(na.omit(xO[!d$det]))),
        det_R = c(NA, NA, axial_R(na.omit(xO[d$det]))),
        nondet_R = c(NA, NA, axial_R(na.omit(xO[!d$det]))))
    })
  }) %>% mutate(species = cd$species, site = cd$site, .before = 1)
}) %>%
  relocate(species, site, variable, scale, box, n, n_det, n_nondet, det_mean, nondet_mean, det_R, nondet_R)
# stat_a: linear = mean difference (det - non); axial = direction difference (deg)
# stat_b: linear = standardised difference; axial = doubled-angle vector distance
write_csv(res, file.path(OUT, "focal_det_vs_nondet.csv"))

# -----------------------------------------------------------------------------
# 5. Figure: daily FSLE and orientation on detection vs non-detection days
# -----------------------------------------------------------------------------
lab <- function(cd) sprintf("%s %s", cd$species, cd$site)
dd <- map_dfr(combo_data, ~ .x$daily %>% transmute(combo = lab(.x), det, FSLE_box20, orient_box20)) %>%
  mutate(combo = factor(combo, c("Pm EI", "BW37 EI", "Pm CI", "Gm CI")),
         Detection = if_else(det, "Detection days", "Non-detection days"))
pA <- ggplot(dd, aes(FSLE_box20, fill = Detection, colour = Detection)) +
  geom_density(alpha = 0.3, adjust = 1) +
  facet_wrap(~ combo, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c("#D81B60", "grey50")) + scale_colour_manual(values = c("#D81B60", "grey40")) +
  labs(x = "Daily box-mean FSLE, +/-20 km (day^-1; more negative = stronger)", y = "Density", fill = NULL, colour = NULL,
       title = "FSLE and FSLV orientation on detection vs non-detection days (days in final-model bins)") +
  theme_bw(base_size = 9) + theme(legend.position = "top")
pB <- ggplot(dd, aes(orient_box20, fill = Detection)) +
  geom_histogram(aes(y = after_stat(density)), breaks = seq(-90, 90, 15), position = "identity",
                 alpha = 0.45, colour = "white") +
  facet_wrap(~ combo, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c("#D81B60", "grey50"), guide = "none") +
  scale_x_continuous(breaks = c(-90, -45, 0, 45, 90)) +
  labs(x = "Daily box-mean FSLV orientation (deg anticlockwise from East; -90 = 90)", y = "Density") +
  theme_bw(base_size = 9)
ggsave(file.path(OUT, "fig_focal_det_vs_nondet.png"), pA / pB, width = 10, height = 5.5, dpi = 200)
message("Done.")
