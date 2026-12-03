# =============================================================================
# Script  : 01_dryad_package.R
# Section : Data availability (Dryad deposit)
# Purpose : Assemble the data files deposited on Dryad from the analysis
#           outputs: odontocete acoustic presence (5-min bins and daily),
#           daily environmental predictors per site over each site's
#           reference period, the binned data used in the habitat GAMs, and
#           site/deployment metadata. Only variables used in the manuscript
#           are included (chlorophyll-a, productivity, oxygen, SSH and the
#           per-level variables are dropped).
# Inputs  : config.R (SITES, out_path, F_PRESENCE_5MIN, F_PRESENCE_DAILY)
#           outputs/05_environmental_data/env_daily_wide.csv
#           outputs/06_statistical_analyses/stage1/binned_data/<sp>_binned.csv
# Outputs : outputs/10_dryad/
#             sites.csv, presence_5min.csv, presence_daily.csv,
#             environment_daily.csv, model_bins_<species>.csv
#           (README.md for the deposit is written by hand in
#            10_data_publication/README_dryad.md)
# Author  : Natalie Posdaljian
# Date    : 2026-12-03
# Project : Odontocete acoustic occurrence and habitat associations at three
#           HARP sites in the South Shetland Islands (EI, KGI, CI)
# Notes   : Times are UTC. Numeric values are rounded to sensible precision
#           (environment 4 significant digits) to keep the files small.
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))
suppressPackageStartupMessages(library(tidyverse))

SECTION <- "10_dryad"
SPECIES <- c("Pm", "Gm", "Oo", "BW29", "BW37")   # modeled (BW58 not modeled)

# Sites and deployments
SITES |>
  transmute(site, site_name, latitude = lat, longitude = lon,
            seafloor_depth_m = depth_m,
            recording_start_utc = format(rec_start, "%Y-%m-%d %H:%M:%S"),
            recording_end_utc = format(rec_end, "%Y-%m-%d %H:%M:%S"),
            duty_cycle = ifelse(is.na(duty_on_min), "continuous",
                                sprintf("%g min recorded every %.2f min",
                                        duty_on_min, duty_cycle_min))) |>
  write_csv(out_path(SECTION, "sites.csv"))

# Acoustic presence
read_csv(F_PRESENCE_5MIN, show_col_types = FALSE) |>
  mutate(bin_start_utc = format(bin_start, "%Y-%m-%d %H:%M:%S"),
         across(c(recorded, Pm:BW58), as.integer)) |>
  select(bin_start_utc, site, recorded, Pm:BW58) |>
  write_csv(out_path(SECTION, "presence_5min.csv"))
read_csv(F_PRESENCE_DAILY, show_col_types = FALSE) |>
  write_csv(out_path(SECTION, "presence_daily.csv"))

# Daily environment over each site's reference period
read_csv(out_path("05_environmental_data", "env_daily_wide.csv"), show_col_types = FALSE,
         col_select = c(date, site, ice_conc, open_water_frac, dist_ice_edge_km,
                        mixed_layer, FSLE, fsle_orient,
                        temperature_surface, temperature_mid, temperature_deep,
                        salinity_surface, salinity_mid, salinity_deep,
                        EKE_surface, EKE_mid, EKE_deep)) |>
  rename(mixed_layer_depth_m = mixed_layer, fslv_orientation_deg = fsle_orient,
         fsle_per_day = FSLE) |>
  mutate(across(where(is.numeric), \(x) signif(x, 4))) |>
  arrange(site, date) |>
  write_csv(out_path(SECTION, "environment_daily.csv"), na = "")

# Binned model data (as fitted; chlorophyll-a columns removed)
for (sp in SPECIES) {
  read_csv(out_path("06_statistical_analyses", file.path("stage1", "binned_data",
                                                         paste0(sp, "_binned.csv"))),
           show_col_types = FALSE) |>
    select(-starts_with("chla")) |>
    mutate(across(where(\(x) is.double(x) && !inherits(x, "Date")), \(x) signif(x, 5))) |>
    write_csv(out_path(SECTION, sprintf("model_bins_%s.csv", sp)), na = "")
}

walk(list.files(file.path(OUT_DIR, SECTION), full.names = TRUE), \(f)
  message(sprintf("%-28s %8.1f kB", basename(f), file.size(f) / 1024)))
