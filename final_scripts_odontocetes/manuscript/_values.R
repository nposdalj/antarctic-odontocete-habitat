# =============================================================================
# Script  : _values.R
# Purpose : Read the analysis outputs and define every value, phrase and table
#           that manuscript.qmd prints, so the manuscript updates itself when
#           the analysis scripts are re-run.
# Inputs  : CSVs in final_scripts_odontocetes/outputs/ (paths relative to
#           manuscript/, where Quarto runs this file)
# Outputs : objects used inline in manuscript.qmd (`r ...`) and table functions
# Author  : Natalie Posdaljian
# Date    : 2026-11-19
# =============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(knitr); library(kableExtra)
})

OUT <- "../outputs"
rd <- function(...) read_csv(file.path(OUT, ...), show_col_types = FALSE)

SPECIES <- c("Pm", "Gm", "Oo", "BW29", "BW37")
SITES <- c("EI", "KGI", "CI")
SP_TEXT <- c(Pm = "sperm whales", Gm = "long-finned pilot whales", Oo = "killer whales",
             BW29 = "southern bottlenose whales", BW37 = "BW37")
SP_TABLE <- c(Pm = "Sperm whale", Gm = "Long-finned pilot whale", Oo = "Killer whale",
              BW29 = "Southern bottlenose whale", BW37 = "BW37 beaked whale")
TERM_LABEL <- c(FSLE = "FSLE", fsle_orient = "FSLV orientation",
                EKE_mid = "EKE, mid-water layer", EKE_deep = "EKE, deep layer",
                mixed_layer_anom = "Mixed layer depth anomaly",
                temperature_surface_anom = "Temperature anomaly, surface layer",
                temperature_mid_anom = "Temperature anomaly, mid-water layer",
                temperature_deep_anom = "Temperature anomaly, deep layer",
                chla_lag3_anom = "Chl-a standardized anomaly, 3-month lag")

# ---- Formatting helpers ------------------------------------------------------
f1 <- function(x) formatC(x, format = "f", digits = 1)
f2 <- function(x) formatC(x, format = "f", digits = 2)
fp <- function(p) ifelse(is.na(p), "--", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
and_list <- function(x) {
  if (length(x) <= 1) return(paste(x))
  if (length(x) == 2) return(paste(x, collapse = " and "))
  paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
}
order_rows <- function(d) {
  if (!"site" %in% names(d)) return(d[order(match(d$species, SPECIES)), ])
  d[order(match(d$species, SPECIES), match(d$site, SITES)), ]
}
# "sperm whales at KGI, killer whales at EI and KGI, and BW37 at CI"
combo_phrase <- function(d) {
  d <- order_rows(d)
  parts <- vapply(unique(d$species), function(s)
    paste(SP_TEXT[[s]], "at", and_list(d$site[d$species == s])), "")
  and_list(parts)
}

# ---- Sea-ice cutoffs and bins removed -----------------------------------------
ice <- rd("06_statistical_analyses", "stage1", "tables", "ice_cutoffs.csv")
cutoff <- with(distinct(ice, species, ice_cutoff), setNames(100 * ice_cutoff, species))
removed <- function(sp, st) with(filter(ice, species == sp, site == st),
                                 paste(n_bins_removed, "of", n_bins_before))

# ---- Bin lengths -------------------------------------------------------------
bins <- rd("06_statistical_analyses", "stage1", "tables", "bin_lengths.csv") |> order_rows()
capped <- filter(bins, capped)
capped_phrase <- and_list(SP_TEXT[capped$species])
capped_lags <- and_list(capped$max_site_lag)

# ---- Model inclusion -----------------------------------------------------------
hab_models <- rd("08_results_gams", "main_stage3_habitat_gam_table.csv")
not_modeled <- filter(hab_models, status == "descriptive only")
low_sample <- filter(hab_models, low_sample)
n_models <- sum(startsWith(hab_models$status, "modeled"))

# Seasonal share of EKE, FSLE and FSLV orientation (<= 8%) is not in the
# outputs (exploratory check, 2026-11-19); it is typed in manuscript.qmd.

# ---- Habitat model terms and diagnostics -------------------------------------
hab_terms <- rd("08_results_gams", "main_stage3_habitat_gam_table_terms.csv")
edf_median <- f1(median(hab_terms$edf)); edf_min <- f1(min(hab_terms$edf)); edf_max <- f1(max(hab_terms$edf))
# Highest VIF among the final habitat models (VIF check on the final model)
vif_final_max <- rd("06_statistical_analyses/stage3/tables", "vif_checks_final_models.csv") |>
  pull(max_vif) |> max(na.rm = TRUE) |> f2()
hab_diag <- rd("08_results_gams", "supplementary_stage3_habitat_gam_diagnostics.csv") |> order_rows()
n_lb_fail <- sum(hab_diag$ljung_box_p <= 0.05)
lb_fail_phrase <- combo_phrase(filter(hab_diag, ljung_box_p <= 0.05))

ar1_models <- rd("06_statistical_analyses", "stage3", "tables", "ar1_sensitivity_models.csv")
ar1_terms <- rd("06_statistical_analyses", "stage3", "tables", "ar1_sensitivity_terms.csv")
n_ar1_supported <- sum(ar1_models$ar1_supported, na.rm = TRUE)
# Models where AR(1) did not lower AIC by > 2 (terms tested without AR(1)) but
# the AR(1) refit converged: how many of their terms stay significant when
# AR(1) is included anyway (Supplementary Note 6).
forced <- ar1_terms |>
  filter(!ar1_supported, !is.na(p_ar1))
forced_models <- distinct(forced, species, site)
n_forced_terms <- nrow(forced)
n_forced_sig <- sum(forced$p_ar1 <= 0.05)
forced_phrase <- forced_models |>
  mutate(sp = factor(species, names(SP_TEXT)), site = factor(site, c("EI", "KGI", "CI"))) |>
  arrange(sp, site) |>
  group_by(sp) |>
  summarise(txt = paste(SP_TEXT[as.character(first(sp))], "at", and_list(as.character(site))),
            .groups = "drop") |>
  pull(txt) |>
  and_list()
ar1_supported_phrase <- combo_phrase(filter(ar1_models, ar1_supported))
n_terms_testable <- sum(!is.na(ar1_terms$holds))
n_terms_hold <- sum(ar1_terms$holds, na.rm = TRUE)
n_terms_untestable <- sum(is.na(ar1_terms$holds))

# ---- Model validation ----------------------------------------------------------
lay <- rd("05b_hycom_comparison", "insitu_metrics_by_layer.csv")
lv <- function(m, v, l, col) lay[[col]][lay$model == m & lay$variable == v & lay$layer == l]
r_T <- sapply(c("surface", "mid", "deep"), function(l) lv("Copernicus", "temperature", l, "r"))
r_T_range <- paste0(f2(min(r_T)), "--", f2(max(r_T)))
r_S_mid_cop <- f2(lv("Copernicus", "salinity", "mid", "r"))
r_S_mid_hyc <- f2(lv("HYCOM", "salinity", "mid", "r"))
r_O2_max <- f2(max(lay$r[lay$variable == "oxygen"]))
bias_T <- function(m, l) f2(lv(m, "temperature", l, "bias"))

cmp <- rd("05b_hycom_comparison", "comparison_metrics.csv") |> filter(values == "raw")
modis_bias <- function(prefix) {
  b <- cmp$bias[startsWith(cmp$comparison, prefix) & grepl("MODIS", cmp$comparison)]
  paste0(f2(min(b)), " to ", f2(max(b)))
}

# ---- Occurrence across sea-ice classes -----------------------------------------
ice_occ <- rd("08_results_gams", "main_sea_ice_occurrence_table.csv")
heavy_ice_species <- ice_occ |> filter(ice_class == ">50", n_detection_bins > 0) |>
  distinct(species) |> pull(species)

# ---- Tables ------------------------------------------------------------------
# `hlines`: rows after which a horizontal rule is drawn (e.g. between species).
# "%" in captions is escaped (in LaTeX it starts a comment and cuts the caption).
latex_table <- function(d, caption, widths = NULL, size = 8, long = FALSE, align = NULL,
                        hlines = NULL, escape = TRUE) {
  # escape = FALSE when cells contain LaTeX (e.g. \autocite); escape them by hand
  k <- kbl(d, format = "latex", booktabs = TRUE, longtable = long,
           caption = gsub("%", "\\%", caption, fixed = TRUE),
           align = align, linesep = "", escape = escape)
  k <- kable_styling(k, font_size = size,
                     latex_options = c(if (long) "repeat_header" else "hold_position"))
  if (!is.null(widths)) for (i in seq_along(widths)) if (!is.na(widths[i]))
    k <- column_spec(k, i, width = widths[i])
  if (length(hlines) > 0) k <- row_spec(k, hlines, hline_after = TRUE)
  k
}
# Species shown once per species; site and model columns once per model.
# The rows ending each species are kept as attribute "species_end".
blank_repeats <- function(d) {
  species_end <- which(d$Species != dplyr::lead(d$Species))
  first_model <- !duplicated(paste(d$Species, d$Site))
  first_species <- !duplicated(d$Species)
  d$Species[!first_species] <- ""
  for (col in intersect(c("Site", "Bins (det.)", "Dev. (%)"), names(d))) d[[col]][!first_model] <- ""
  attr(d, "species_end") <- species_end
  d
}

habitat_table <- function() {
  modeled <- hab_terms |>
    mutate(Term = paste0(TERM_LABEL[variable], ifelse(robust_ar1 %in% FALSE, "†", "")))
  rows <- bind_rows(
    modeled |> transmute(species, site, n_bins, n_detection_bins, low_sample,
                         dev = f1(dev_expl_model_pct), Term, edf = f2(edf),
                         p = p_value, tdev = f1(dev_expl_term_pct), Shape = shape),
    not_modeled |> transmute(species, site, n_bins, n_detection_bins, low_sample = FALSE,
                             dev = "--", Term = "not modeled (<10 bins with detections)",
                             edf = "", p = "", tdev = "", Shape = "")
  )
  rows |>
    mutate(ord = row_number()) |>
    order_rows() |>
    transmute(Species = SP_TABLE[species], Site = site,
              `Bins (det.)` = paste0(n_bins, " (", n_detection_bins, ")", ifelse(low_sample, "‡", "")),
              `Dev. (%)` = dev, Term, edf, p, `Term dev. (%)` = tdev, Shape) |>
    blank_repeats()
}

sea_ice_table <- function() {
  rd("08_results_gams", "main_sea_ice_gam_table.csv") |> order_rows() |>
    transmute(Species = SP_TABLE[species], Site = site,
              `Bins (det.)` = paste0(n_bins, " (", n_detection_bins, ")", ifelse(low_sample, "‡", "")),
              edf = ifelse(is.na(edf), "--", f2(edf)), p = fp(p_value),
              `Dev. (%)` = ifelse(is.na(dev_expl_pct), "--", f1(dev_expl_pct)),
              Shape = case_when(status == "descriptive only" ~ "not modeled",
                                is.na(shape) ~ "not fitted",
                                shape == "not significant" ~ paste(fitted_shape, "(n.s.)"),
                                TRUE ~ shape),
              `AR(1)-stable` = ifelse(is.na(robust_ar1), "", ifelse(robust_ar1, "yes", "no")))
}

diagnostics_table <- function() {
  hab_diag |>
    transmute(Species = SP_TABLE[species], Site = site, `Bin (d)` = bin_days,
              `Tweedie p` = f2(tweedie_p), `Min k-index p` = formatC(k_pvalue_min, format = "f", digits = 3),
              `Max concurvity` = f2(concurvity_max), `Lag-1 ACF` = f2(resid_acf_lag1),
              `Ljung–Box p` = fp(ljung_box_p),
              `ΔAIC with AR(1)` = ifelse(is.na(delta_aic_ar1), "--", f1(delta_aic_ar1)))
}

ice_cutoff_table <- function() {
  ice |>
    mutate(cell = ifelse(species == "Pm" & site == "KGI", "-- (not detected)",
                         paste0(n_bins_removed, "/", n_bins_before))) |>
    select(species, site, cell) |>
    tidyr::pivot_wider(names_from = site, values_from = cell) |>
    order_rows() |>
    transmute(Species = SP_TABLE[species], `Cutoff (% ice)` = f1(cutoff[species]),
              `EI removed/total` = EI, `KGI removed/total` = KGI, `CI removed/total` = CI)
}

duty_table <- function() {
  simplify <- function(x) sub("^100\\.0 \\(100\\.0–100\\.0\\)$", "100.0", x)
  read_csv(file.path(OUT, "04_acoustic_detection", "duty_cycle_simulation_table.csv"),
           show_col_types = FALSE) |>
    transmute(Species, `Duty cycle`,
              Events = simplify(`% events retained`),
              `5-min bins` = simplify(`% 5-min bins retained`),
              `Presence days` = simplify(`% presence days retained`))
}

cap_first <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))

# ---- AR(1) check: terms that did not hold ------------------------------------
strip_s <- function(x) gsub("^s[(]|[)]$", "", x)   # "s(FSLE)" -> "FSLE"
term_text <- function(v) {   # lower-case the first word unless it is an acronym
  x <- sub("Chl-a", "chlorophyll-a", TERM_LABEL[v])
  unname(sub("^([A-Z])([a-z])", "\\L\\1\\2", x, perl = TRUE))
}

# ---- Cross-site patterns in the final habitat models ---------------------------
TEMP_VARS <- c("temperature_surface_anom", "temperature_mid_anom", "temperature_deep_anom")
n_mod_with <- function(vars) hab_terms |> filter(variable %in% vars) |> distinct(species, site) |> nrow()
n_site_models <- function(st) hab_terms |> filter(site == st) |> distinct(species) |> nrow()
n_site_models_with <- function(st, vars) hab_terms |> filter(site == st, variable %in% vars) |>
  distinct(species) |> nrow()
site_robust <- function(st) with(filter(hab_terms, site == st),
                                 paste(sum(robust_ar1 %in% TRUE), "of", length(robust_ar1)))

# ---- Observations per term vs the 10 (and 5-9) per term guidelines -------------
# No term cap (removed 2026-11-30). Observations = all bins, or bins with
# detections in low-sample models.
per_term <- hab_terms |>
  group_by(species, site) |>
  summarise(n_terms = n(), obs = ifelse(first(low_sample), first(n_detection_bins), first(n_bins)),
            low_sample = first(low_sample), .groups = "drop") |>
  mutate(per_term = obs / n_terms) |> order_rows()
over10 <- filter(per_term, per_term < 10)
under5 <- filter(per_term, per_term < 5)
n_over10 <- nrow(over10)
per_term_txt <- function(d) and_list(paste0(SP_TEXT[d$species], " at ", d$site, " (",
                                            d$n_terms, " terms, ", f1(d$per_term), " ",
                                            ifelse(d$low_sample, "bins with detections", "bins"),
                                            " per term)"))
over10_phrase <- if (n_over10 == 0) "none" else per_term_txt(over10)
under5_names <- and_list(paste(SP_TEXT[under5$species], "at", under5$site))
under5_phrase <- if (nrow(under5) == 0) {
  "all of these met the relaxed guideline of 5--9 observations per term"
} else if (nrow(under5) == n_over10) {
  "none of these met even the relaxed guideline of 5--9 observations per term"
} else {
  paste0("all except ", under5_names, " met the relaxed guideline of 5--9 observations per term")
}

# ---- Site/year comparison (05_environmental_data/07_site_year_comparison.R) ----
site_year <- rd("05_environmental_data", "site_year_variance.csv")
site_year_pct <- function(v, col) f1(site_year[[col]][site_year$variable == v])
site_year_table <- function() {
  labels <- c(ice_conc = "Sea-ice concentration", temperature_surface = "Temperature, surface layer",
              temperature_mid = "Temperature, mid-water layer", temperature_deep = "Temperature, deep layer",
              mixed_layer = "Mixed layer depth", FSLE = "FSLE", EKE_mid = "EKE, mid-water layer",
              EKE_deep = "EKE, deep layer", chla_lag3 = "log10 chlorophyll-a, 3-month lag",
              fsle_orient_cos = "FSLV orientation (cos 2θ)", fsle_orient_sin = "FSLV orientation (sin 2θ)")
  site_year |>
    transmute(Variable = labels[variable], `Site (%)` = f1(pct_site), `Year (%)` = f1(pct_year),
              `Site × year (%)` = f1(pct_site_x_year), `Residual (%)` = f1(pct_residual),
              `Seasonal share of total (%)` = f1(pct_total_seasonal))
}
# ---- Time-shift permutation test (07_permutation_hypotheses.R C) -------------
perm <- rd("06_statistical_analyses/permutation", "C_hypothesis_set_summary.csv")
perm_n <- perm$n_null[1]
perm_p_range <- paste0(f2(min(perm$p_perm)), "--", f2(max(perm$p_perm)))
perm_pbh_min <- f2(min(perm$p_bh))
permutation_table <- function() {
  perm |>
    mutate(species = factor(species, c("Pm", "Gm", "Oo", "BW29", "BW37")),
           site = factor(site, c("EI", "KGI", "CI"))) |>
    arrange(species, site) |>
    transmute(Species = as.character(species), Site = as.character(site),
              `Selected terms` = vapply(strsplit(observed_terms, " [+] "),
                                        \(v) paste(TERM_LABEL[v], collapse = " + "), ""),
              `Dev. (%)` = f1(observed_dev_expl), `Null median (%)` = f1(null_median_dev_expl),
              `Null 95th (%)` = f1(null_95th_dev_expl), p = f2(p_perm), `p (BH)` = f2(p_bh))
}

# ---- Detections relative to the ice edge (08_results_gams/ice_edge_detections.R)
ice_edge <- rd("08_results_gams", "ice_edge_detections_table.csv")
ie <- function(sp, s, col) ice_edge[[col]][ice_edge$species == sp & ice_edge$site == s]
ie_date <- function(sp, s) {
  d <- as.Date(ie(sp, s, "date_max_inside"))
  paste(as.integer(format(d, "%d")), format(d, "%B %Y"))
}

# ---- Site/year tests (05_environmental_data/08_site_year_tests.R) -------------
sy_sites <- rd("05_environmental_data", "site_year_tests_sites.csv")
sy_pairs <- rd("05_environmental_data", "site_year_tests_pairs.csv")
sy_rank  <- rd("05_environmental_data", "site_year_tests_recording_rank.csv")
sy_split <- rd("05_environmental_data", "site_year_tests_recording_split.csv")
SY_LABELS <- c(ice_conc = "Sea-ice concentration (%)", temperature_surface = "Temperature, surface (°C)",
               temperature_mid = "Temperature, mid-water (°C)", temperature_deep = "Temperature, deep (°C)",
               mixed_layer = "Mixed layer depth (m)", FSLE = "FSLE (per day)",
               EKE_mid = "EKE, mid-water (cm²/s²)", EKE_deep = "EKE, deep (cm²/s²)")
sy_years <- sy_sites |> filter(window == "annual", variable == "temperature_mid") |> pull(years)
sy_n_years <- sy_sites |> filter(window == "annual", variable == "temperature_mid") |> pull(n_years)
sy_p_site <- function(v, w = "annual") fp(sy_sites$p_site[sy_sites$window == w & sy_sites$variable == v])
sy_pct <- function(v, col, w = "annual") f1(sy_sites[[col]][sy_sites$window == w & sy_sites$variable == v])
sy_pair_p <- function(v, pr, w = "annual") fp(sy_pairs$p_holm[sy_pairs$window == w & sy_pairs$variable == v & sy_pairs$pair == pr])
sy_rec <- function(s, v, col) sy_rank[[col]][sy_rank$site == s & sy_rank$variable == v]
sy_split_val <- function(v, pr, col) sy_split[[col]][sy_split$variable == v & sy_split$pair == pr]
site_year_test_table <- function() {
  diff_txt <- function(d) {
    star <- ifelse(d$p_holm <= 0.05, "*", "")
    dig <- ifelse(abs(d$mean_diff) < 0.1, 3, ifelse(abs(d$mean_diff) < 10, 2, 0))
    paste0(formatC(d$mean_diff, format = "f", digits = dig), star, " (", d$n_same_sign, "/", d$n_years, ")")
  }
  pw <- sy_pairs |> filter(window == "annual") |>
    group_by(variable, pair) |> group_modify(\(d, k) tibble(txt = diff_txt(d))) |> ungroup() |>
    tidyr::pivot_wider(names_from = pair, values_from = txt)
  sy_sites |> filter(window == "annual") |>
    left_join(pw, by = "variable") |>
    mutate(variable = factor(variable, names(SY_LABELS))) |> arrange(variable) |>
    transmute(Variable = SY_LABELS[as.character(variable)], Years = years,
              `F (site)` = f1(F_site), p = fp(p_site),
              `Site (%)` = f1(pct_var_site), `Year (%)` = f1(pct_var_year),
              `EI - KGI`, `EI - CI`, `KGI - CI`)
}
site_year_rank_table <- function() {
  sy_rank |>
    mutate(variable = factor(variable, names(SY_LABELS)),
           txt = paste0(rank_low_to_high, "/", n_years, " (", formatC(z, format = "f", digits = 1), ")")) |>
    select(variable, site, txt) |>
    tidyr::pivot_wider(names_from = site, values_from = txt) |>
    arrange(variable) |>
    transmute(Variable = SY_LABELS[as.character(variable)],
              `EI 2014` = EI, `KGI 2015–16` = KGI, `CI 2016` = CI)
}

not_holding <- ar1_terms |>
  filter(holds %in% FALSE) |>
  mutate(variable = strip_s(term),
         reason = ifelse(!is.na(p_tmb) & p_tmb > 0.05, "ml", "ar1")) |>
  order_rows()
holding_phrase <- function(why) {
  d <- filter(not_holding, reason == why)
  if (nrow(d) == 0) return("none")
  and_list(paste0(term_text(d$variable), " (", SP_TEXT[d$species], " at ", d$site, ")"))
}

# ---- Pairwise concurvity of the final habitat models (worst case) -------------
CONCURVITY_FLAG <- 0.5
concurvity_pairs <- local({
  files <- list.files(file.path(OUT, "06_statistical_analyses", "stage3", "models"),
                      pattern = "[.]rds$", full.names = TRUE)
  purrr::map_dfr(files, function(f) {
    obj <- readRDS(f)
    m <- obj$model
    if (length(m$smooth) < 2) return(NULL)
    w <- mgcv::concurvity(m, full = FALSE)$worst
    w <- w[rownames(w) != "para", colnames(w) != "para", drop = FALSE]
    idx <- which(upper.tri(w) & w > CONCURVITY_FLAG, arr.ind = TRUE)
    if (nrow(idx) == 0) return(NULL)
    tibble(species = obj$species, site = obj$site,
           term1 = strip_s(rownames(w)[idx[, 1]]),
           term2 = strip_s(colnames(w)[idx[, 2]]),
           worst = round(w[idx], 2))
  })
})
concurvity_phrase <- if (nrow(concurvity_pairs) == 0) "none" else
  with(order_rows(concurvity_pairs),
       and_list(paste0(term_text(term1), " and ", term_text(term2), " (",
                       SP_TEXT[species], " at ", site, "; ", f2(worst), ")")))

# ---- Acoustic occurrence (07_results_occurrence/occurrence_summary.R) ----------
occ <- rd("07_results_occurrence", "occurrence_by_site.csv")
occ_row <- function(sp, st) occ[occ$species == sp & occ$site == st, ]
occ_days <- function(sp, st) occ_row(sp, st)$detection_days
occ_pct <- function(sp, st) round(occ_row(sp, st)$pct_days_with_detections)
rec_days <- function(st) occ$recording_days[occ$site == st][1]
occ_txt <- function(sp, st) paste0(occ_days(sp, st), " days (", occ_pct(sp, st), "%)")
SP_OCC <- c(SP_TABLE, BW58 = "BW58 beaked whale")
occurrence_table <- function() {
  occ |>
    mutate(cell = ifelse(detection_days == 0, "0",
                         paste0(detection_days, " (", round(pct_days_with_detections), "%); ",
                                f1(presence_hours), " h"))) |>
    select(species, site, cell) |>
    tidyr::pivot_wider(names_from = site, values_from = cell) |>
    mutate(species = factor(species, names(SP_OCC))) |> arrange(species) |>
    transmute(Species = SP_OCC[as.character(species)],
              `EI (2014)` = EI, `KGI (2015–16)` = KGI, `CI (2016)` = CI)
}
# Sea-ice classes: bins with detections / bins in the class
ice_occ_txt <- function(sp, st, cls) with(ice_occ[ice_occ$species == sp & ice_occ$site == st &
                                                   ice_occ$ice_class == cls, ],
                                          paste0(n_detection_bins, " of ", n_bins))
ice_bins_class <- function(st, cls) ice_occ$n_bins[ice_occ$species == "Gm" & ice_occ$site == st &
                                                     ice_occ$ice_class == cls]

# ---- Sea-ice exploration (03_sea_ice/sea_ice_exploration.R; 15% threshold) ----
ice_ph <- rd("03_sea_ice", "ice_phenology_by_year.csv") |> filter(threshold_pct == 15)
ice_rank <- rd("03_sea_ice", "ice_recording_year_rank.csv") |> filter(threshold_pct == 15)
ice_anova <- rd("03_sea_ice", "ice_site_year_anova.csv")
ice_sync <- rd("03_sea_ice", "ice_site_synchrony.csv")
ice_phase <- rd("03_sea_ice", "ice_phase_occurrence.csv")
rec_ph <- function(st, col) ice_ph[[col]][ice_ph$site == st & ice_ph$recording]
ice_pctl <- function(st, m) ice_rank$percentile[ice_rank$site == st & ice_rank$metric == m]
ice_med <- function(st, m) ice_rank$median_other[ice_rank$site == st & ice_rank$metric == m]
ice_n_years <- function(st) ice_rank$n_years[ice_rank$site == st & ice_rank$metric == "ice_days"]
ice_anova_pct <- function(m, col) f1(ice_anova[[col]][ice_anova$metric == m])
ice_sync_r <- function(pair) f2(ice_sync$spearman_r[ice_sync$metric == "cumulative_ice_days" &
                                                      ice_sync$pair == pair])
phase_pct <- function(st, sp, ph) ice_phase$pct_days_detected[ice_phase$site == st &
                                                                ice_phase$species == sp &
                                                                ice_phase$phase == ph]

# ---- Visual and opportunistic records (09_visual_sightings; context only) ----
vis <- rd("09_visual_sightings", "records_clean.csv") |>
  mutate(nearest_km = pmin(dist_EI_km, dist_KGI_km, dist_CI_km))
vis_q <- rd("09_visual_sightings", "query_info.csv")
long_date <- function(d) paste(as.integer(format(d, "%d")), format(d, "%B %Y"))
vis_access <- long_date(as.Date(vis_q$accessed))
vis_region <- sprintf("%g--%g°S, %g--%g°W", abs(vis_q$lat_max), abs(vis_q$lat_min),
                      abs(vis_q$lon_max), abs(vis_q$lon_min))
vis_n_total <- nrow(vis)
vis_n <- function(g) sum(vis$group == g)
vis_near <- function(g, s, km = 100) sum(vis$group == g & vis[[paste0("dist_", s, "_km")]] <= km)
vis_min_km <- function(g) round(min(vis$nearest_km[vis$group == g]))
vis_years <- range(vis$year, na.rm = TRUE)
vis_dated <- filter(vis, !is.na(month))
vis_pct_summer <- round(100 * mean(vis_dated$month %in% c(11, 12, 1:4)))
vis_n_winter <- sum(vis_dated$month %in% 5:10)
vis_n_eco <- sum(!is.na(vis$ecotype))
eco_n <- function(e) sum(vis$ecotype == e, na.rm = TRUE)
eco_min_km <- function(e) round(min(vis$nearest_km[vis$ecotype %in% e]))
# nearest record of an ecotype: distance (km), site, and date
eco_nearest <- function(e, rank = 1) {
  d <- vis |> filter(ecotype == e) |> arrange(nearest_km) |> slice(rank)
  site <- c("EI", "KGI", "CI")[which.min(c(d$dist_EI_km, d$dist_KGI_km, d$dist_CI_km))]
  list(km = round(d$nearest_km), site = site, date = long_date(as.Date(d$date)))
}
vis_pct_hw_inat <- round(100 * mean(grepl("Happywhale|iNaturalist", coalesce(vis$dataset, ""))))

vis_group_text <- c("Sperm whale" = "Sperm whales", "Long-finned pilot whale" = "Long-finned pilot whales",
                    "Killer whale" = "Killer whales", "Southern bottlenose whale" = "Southern bottlenose whales",
                    "Other / unidentified beaked whales" = "Other or unidentified beaked whales")
visual_table <- function() {
  vis |>
    mutate(Group = factor(vis_group_text[group], vis_group_text)) |>
    group_by(Group) |>
    summarise(Region = n(),
              EI = sum(dist_EI_km <= 100), KGI = sum(dist_KGI_km <= 100), CI = sum(dist_CI_km <= 100),
              `Nearest (km)` = as.character(round(min(nearest_km))),
              Years = paste(min(year, na.rm = TRUE), max(year, na.rm = TRUE), sep = "--"),
              .groups = "drop") |>
    mutate(Group = as.character(Group))
}
gbif_dl <- rd("09_visual_sightings", "gbif_download_info.csv")
gbif_doi_url <- paste0("https://doi.org/", gbif_dl$doi)

# --- Surface fronts around the recorders (11_fsle_exploration) ----------------
fs_thr <- rd("11_fsle_exploration", "fsle_threshold.csv")
fs_thr <- fs_thr$value[fs_thr$quantity == "strong_threshold_fsle"]
fs_sum <- rd("11_fsle_exploration", "fsle_summary_site_period.csv") |> filter(box == "box20")
# Mean % of box cells with strong FSLE per day; period "deployment" or
# "reference_same_months_2011_2019".
fs_pct_strong <- function(s, p = "reference_same_months_2011_2019")
  round(100 * fs_sum$frac_strong_mean[fs_sum$site == s & fs_sum$period == p])
fs_map_r <- rd("11_fsle_exploration", "fsle_strong_frequency_map_stats.csv") |>
  distinct(site, spatial_r_dep_vs_ref)
fs_r <- function(s) f2(fs_map_r$spatial_r_dep_vs_ref[fs_map_r$site == s])
fs_pers <- rd("11_fsle_exploration", "fsle_persistence.csv")
fs_episode <- range(fs_pers$strong_episode_median_days)
fs_episode_p90 <- range(fs_pers$strong_episode_p90_days)
fs_efold <- range(fs_pers$box20_fsle_efold_days)
fs_orient <- rd("11_fsle_exploration", "orient_axial_stats.csv") |>
  filter(box == "box20", group == "deployment")
fs_orient_mean <- function(s) round(fs_orient$mean_dir_deg[fs_orient$site == s])
fs_orient_sd <- round(range(fs_orient$axial_sd_deg))
# EI 2014: monthly box-mean FSLE and share of days with sperm whale detections.
fs_ei_daily <- rd("11_fsle_exploration", "fsle_box_daily_metrics.csv") |>
  filter(site == "EI", box == "box20", format(date, "%Y") == "2014") |>
  inner_join(rd("04_acoustic_detection", "presence_daily.csv") |> filter(site == "EI") |>
               select(date, Pm, BW37), by = "date") |>
  mutate(month = as.integer(format(date, "%m")))
fs_ei_month <- function(m) {
  d <- filter(fs_ei_daily, month == m)
  list(fsle = sprintf("%.3f", mean(d$fsle_mean)), pm_pct = round(100 * mean(d$Pm > 0)),
       n_days = nrow(d))
}
fs_ei_months_rec <- fs_ei_daily |> group_by(month) |> summarise(f = mean(fsle_mean))
fs_march_strongest <- fs_ei_months_rec$month[which.min(fs_ei_months_rec$f)] == 3
fs_may_weakest <- fs_ei_months_rec$month[which.max(fs_ei_months_rec$f)] == 5
# Detection vs non-detection days, all modeled species x site (04_all_combos_contrast.R).
fs_cmb <- rd("11_fsle_exploration", "all_combos_det_vs_nondet.csv")
fs_cmb_p <- function(sp, s, col) {
  p <- fs_cmb[[col]][fs_cmb$species == sp & fs_cmb$site == s]
  if (p < 0.01) "< 0.01" else paste("=", f2(p))
}
fs_cmb_other <- fs_cmb |> filter(!(paste(species, site) %in% c("Pm EI", "BW37 EI")))
fs_n_cmb <- nrow(fs_cmb)
fs_other_min_p <- f2(min(fs_cmb_other$p_shift))
fs_ei_pm_diff <- sprintf("%.3f", with(fs_cmb[fs_cmb$species == "Pm" & fs_cmb$site == "EI", ],
                                      fsle_det - fsle_nondet))

# --- Discussion helpers --------------------------------------------------------
sy_d <- function(v, pr) sy_pairs$mean_diff[sy_pairs$window == "annual" & sy_pairs$variable == v &
                                             sy_pairs$pair == pr]
ci_colder <- f1(range(c(sy_d("temperature_mid", "EI - CI"), sy_d("temperature_mid", "KGI - CI"),
                        sy_d("temperature_deep", "EI - CI"), sy_d("temperature_deep", "KGI - CI"))))
ci_more_ice <- round(range(-c(sy_d("ice_conc", "EI - CI"), sy_d("ice_conc", "KGI - CI"))))
ci_mld_shallower <- round(range(c(sy_d("mixed_layer", "EI - CI"), sy_d("mixed_layer", "KGI - CI"))))
dryad_sites <- rd("10_dryad", "sites.csv")
site_km <- function(a, b) {
  p <- pi / 180; A <- dryad_sites[dryad_sites$site == a, ]; B <- dryad_sites[dryad_sites$site == b, ]
  h <- sin((B$latitude - A$latitude) * p / 2)^2 +
    cos(A$latitude * p) * cos(B$latitude * p) * sin((B$longitude - A$longitude) * p / 2)^2
  round(2 * 6371 * asin(sqrt(h)))
}
dev_range <- range(hab_models$dev_expl_model_pct, na.rm = TRUE)

# ---- Added 2026-12-10: reviewer-response values -------------------------------
# Site ANOVA (annual means): F and residual df for the text
sy_F <- function(v) { x <- sy_sites$F_site[sy_sites$window == "annual" & sy_sites$variable == v]
  ifelse(x >= 100, formatC(x, format = "f", digits = 0), f1(x)) }
sy_not_surf <- sy_sites |> filter(window == "annual", variable != "temperature_surface")
sy_F_rng <- c(sy_F(sy_not_surf$variable[which.min(sy_not_surf$F_site)]),
              sy_F(sy_not_surf$variable[which.max(sy_not_surf$F_site)]))
sy_df_rng <- range(sy_not_surf$df_resid)
sy_df_surf <- sy_sites$df_resid[sy_sites$window == "annual" & sy_sites$variable == "temperature_surface"]
# Permutation null: median deviance explained and models below the null median
perm_null_rng <- f1(range(perm$null_median_dev_expl))
perm_below <- perm |> filter(observed_dev_expl < null_median_dev_expl)
perm_below_phrase <- and_list(paste(perm_below$species, "at", perm_below$site))
# Deep-temperature anomaly range of the CI habitat-model bins
ci_deep_rng <- {
  d <- read.csv(file.path(OUT, "06_statistical_analyses",
                          "stage1", "binned_data", "Pm_binned.csv"))
  f2(range(d$temperature_deep_anom[d$site == "CI"], na.rm = TRUE))
}
