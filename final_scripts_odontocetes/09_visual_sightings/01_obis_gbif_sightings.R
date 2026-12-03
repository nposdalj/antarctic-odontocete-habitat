# =============================================================================
# Script  : 01_obis_gbif_sightings.R
# Section : Preliminary / supporting context (not used in any model)
# Purpose : Compile publicly available occurrence records (visual sightings,
#           strandings, specimens) of the study species around the South
#           Shetland Islands from OBIS (incl. OBIS-SEAMAP datasets) and GBIF,
#           and summarize them by species, distance to each HARP site, month,
#           year and source dataset. Used only as qualitative context, e.g.,
#           whether sperm whales are normally recorded near King George Island,
#           which killer whale / beaked whale species are recorded locally,
#           and how strongly the records are biased toward summer.
# Inputs  : config.R (SITES, SITE_ORDER, SITE_COLORS, out_path)
#           01_study_area/map_helpers.R (GMRT bathymetry and map frame)
#           OBIS API (robis), GBIF API (rgbif); no login needed
# Outputs : outputs/09_visual_sightings/
#             records_raw_<source>.csv   cached API results (delete to refresh)
#             records_clean.csv          combined, de-duplicated records
#             summary_site_distance.csv  records / days / years within 50 and
#                                        100 km of each site, by species
#             summary_month.csv          records by species and month (region)
#             summary_datasets.csv       records by species and source dataset
#             summary_ecotypes.csv       killer whale records by ecotype
#                                        (provider label or observer remark)
#             query_info.csv             API access date and query region
#             sightings_map.png/.pdf     map of records by species group
#             sightings_month.png        records by month and species group
# Author  : Natalie Posdaljian
# Date    : 2026-12-03
# Project : Odontocete acoustic occurrence and habitat associations at three
#           HARP sites in the South Shetland Islands (EI, KGI, CI)
# Notes   : - Records are presence-only with unknown effort, so absence of
#             records is not evidence of absence, and counts reflect where and
#             when people looked (mostly ships in summer) as much as where
#             animals were.
#           - GBIF re-publishes many OBIS datasets. Records are de-duplicated
#             on species, date and position rounded to 0.1 degrees, keeping
#             the OBIS copy.
#           - Fossil specimens are dropped. Records without a date are kept
#             for the map and the distance summary but not for month/year.
# =============================================================================

BASE_DIR <- "."
source(file.path(BASE_DIR, "final_scripts_odontocetes", "config.R"))
source(file.path(FINAL_DIR, "01_study_area", "map_helpers.R"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(robis)
  library(rgbif)
})

SECTION <- "09_visual_sightings"

# -----------------------------------------------------------------------------
# 1. Settings
# -----------------------------------------------------------------------------
# Query region: the study-area map extent plus a margin
Q_LON <- c(-62, -50)
Q_LAT <- c(-64, -59.5)
Q_WKT <- sprintf("POLYGON((%1$s %3$s, %2$s %3$s, %2$s %4$s, %1$s %4$s, %1$s %3$s))",
                 Q_LON[1], Q_LON[2], Q_LAT[1], Q_LAT[2])

# Higher taxa queried; all descendants are returned and grouped below
TAXA <- c("Physeter macrocephalus", "Globicephala", "Orcinus orca", "Ziphiidae")

RADII_KM <- c(50, 100)

# Species groups used in the summaries and figures
group_of <- function(sp) case_when(
  sp == "Physeter macrocephalus"            ~ "Sperm whale",
  str_detect(sp, "^Globicephala")           ~ "Long-finned pilot whale",
  sp == "Orcinus orca"                      ~ "Killer whale",
  sp == "Hyperoodon planifrons"             ~ "Southern bottlenose whale",
  TRUE                                      ~ "Other / unidentified beaked whales"
)
GROUP_ORDER <- c("Sperm whale", "Long-finned pilot whale", "Killer whale",
                 "Southern bottlenose whale", "Other / unidentified beaked whales")

# -----------------------------------------------------------------------------
# 2. Download (cached)
# -----------------------------------------------------------------------------
cached <- function(file, fetch) {
  f <- out_path(SECTION, file)
  if (file.exists(f)) return(read_csv(f, show_col_types = FALSE,
                                      col_types = cols(.default = col_character())))
  d <- fetch() |> mutate(across(everything(), as.character))
  write_csv(d, f)
  d
}

# Text fields that can carry a killer whale ecotype: names/labels given by the
# data provider, and free-text remarks written by the observer.
LABEL_FIELDS  <- c("originalScientificName", "vernacularName")
REMARK_FIELDS <- c("occurrenceRemarks", "organismRemarks", "identificationRemarks",
                   "organismID", "organismName")

obis_raw <- cached("records_raw_obis.csv", function() {
  # Access date of the API queries (cited in the Methods)
  write_csv(tibble(accessed = Sys.Date(), lon_min = Q_LON[1], lon_max = Q_LON[2],
                   lat_min = Q_LAT[1], lat_max = Q_LAT[2]),
            out_path(SECTION, "query_info.csv"))
  map(TAXA, function(tx) {
    message("OBIS: ", tx)
    occurrence(scientificname = tx, geometry = Q_WKT)
  }) |>
    list_rbind() |>
    select(any_of(c("id", "scientificName", "species", "decimalLongitude",
                    "decimalLatitude", "eventDate", "date_year", "month",
                    "basisOfRecord", "individualCount", "dataset_id",
                    "datasetName", "institutionCode", "occurrenceID",
                    LABEL_FIELDS, REMARK_FIELDS)))
})

gbif_raw <- cached("records_raw_gbif.csv", function() {
  map(TAXA, function(tx) {
    message("GBIF: ", tx)
    # scientificName is matched to the GBIF backbone server side (includes
    # descendants of higher taxa); name_backbone() now returns keys from a
    # different checklist that occ_data() does not accept as taxonKey.
    occ_data(scientificName = tx, hasCoordinate = TRUE,
             decimalLongitude = paste(Q_LON, collapse = ","),
             decimalLatitude  = paste(Q_LAT, collapse = ","),
             limit = 20000)$data
  }) |>
    list_rbind() |>
    select(any_of(c("key", "scientificName", "species", "decimalLongitude",
                    "decimalLatitude", "eventDate", "year", "month",
                    "basisOfRecord", "individualCount", "datasetKey",
                    "datasetName", "institutionCode", "occurrenceID",
                    LABEL_FIELDS, REMARK_FIELDS)))
})

# GBIF citation download. GBIF asks that data be cited by the DOI of a formal
# download; the search API used above (occ_data) does not create one. The same
# query (taxa, region, coordinates present) is therefore also requested as a
# download, once, and its DOI and record count are saved. Needs a free GBIF
# account: GBIF_USER, GBIF_PWD and GBIF_EMAIL in .Renviron (never in code).
# The analysis keeps using the API records, which include the remark fields
# used for killer whale ecotypes (the SIMPLE_CSV download format omits them);
# the record counts are compared below.
GBIF_DOWNLOAD_INFO <- out_path(SECTION, "gbif_download_info.csv")
has_gbif_login <- all(nzchar(Sys.getenv(c("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL"))))
if (!file.exists(GBIF_DOWNLOAD_INFO) && has_gbif_login) {
  # Backbone keys of the queried taxa, read from GBIF occurrence records
  taxon_keys <- map_dbl(TAXA, function(tx) {
    d <- occ_data(scientificName = tx, limit = 1)$data
    rank_col <- c(Ziphiidae = "familyKey", Globicephala = "genusKey")[tx]
    as.numeric(d[[if (is.na(rank_col)) "speciesKey" else rank_col]][1])
  })
  dl <- occ_download(
    pred_in("taxonKey", taxon_keys),
    pred("hasCoordinate", TRUE),
    pred_within(Q_WKT),
    format = "SIMPLE_CSV")
  meta <- occ_download_wait(dl, status_ping = 30, quiet = TRUE)
  write_csv(tibble(download_key = as.character(dl),
                   doi = meta$doi,
                   records = meta$totalRecords,
                   created = as.Date(meta$created),
                   taxon_keys = paste(taxon_keys, collapse = ";"),
                   citation = sprintf("GBIF.org (%s) GBIF Occurrence Download https://doi.org/%s",
                                      format(as.Date(meta$created), "%d %B %Y"), meta$doi)),
            GBIF_DOWNLOAD_INFO)
}
if (file.exists(GBIF_DOWNLOAD_INFO)) {
  gbif_dl <- read_csv(GBIF_DOWNLOAD_INFO, show_col_types = FALSE)
  message(sprintf("GBIF download %s: %d records (API query: %d)",
                  gbif_dl$doi, gbif_dl$records, nrow(gbif_raw)))
} else if (!has_gbif_login) {
  message("GBIF citation download skipped: GBIF_USER/GBIF_PWD/GBIF_EMAIL not set")
}

# -----------------------------------------------------------------------------
# 3. Combine and clean
# -----------------------------------------------------------------------------
# Species name: the accepted species where given, otherwise the reported name
# reduced to genus/family (unidentified records).
tidy_records <- function(d, source) {
  d |>
    transmute(
      source,
      species = coalesce(na_if(species, ""),
                         word(scientificName, 1, 2) |> str_remove(" NA$")),
      lon = as.numeric(decimalLongitude), lat = as.numeric(decimalLatitude),
      date = as.Date(str_sub(eventDate, 1, 10)),
      year = as.integer(coalesce(.data[[if (source == "OBIS") "date_year" else "year"]],
                                 as.character(lubridate::year(date)))),
      month = as.integer(coalesce(month, as.character(lubridate::month(date)))),
      basis = basisOfRecord, count = as.numeric(individualCount),
      dataset = coalesce(datasetName, institutionCode,
                         .data[[if (source == "OBIS") "dataset_id" else "datasetKey"]]),
      occurrence_id = occurrenceID,
      label_text  = paste_fields(d, LABEL_FIELDS),
      remark_text = paste_fields(d, REMARK_FIELDS)
    )
}

# Non-missing values of the given columns of d, pasted per row
paste_fields <- function(d, fields) {
  cols <- d[intersect(fields, names(d))]
  if (ncol(cols) == 0) return(rep(NA_character_, nrow(d)))
  out <- apply(cols, 1, \(x) paste(na.omit(x[x != ""]), collapse = " | "))
  na_if(out, "")
}

# Killer whale ecotype from a text field (NA if none is named). Ecotype names
# follow Pitman & Ensor (2003), Pitman et al. (2011) and Durban et al. (2017):
# A; B1 = large type B ("pack ice"); B2 = small type B ("Gerlache"); C; D.
# Labels such as "Orcinus orca ecotype-B-large" come from the Happywhale
# ecotype datasets; Happywhale individual IDs "HW-OO13B2-..." denote B2.
ecotype_of <- function(s) case_when(
  is.na(s) ~ NA_character_,
  str_detect(s, regex("B-?large|\\bB1\\b|type B ?1\\b|large type B|pack[- ]ice (type|ecotype|killer|orca)", TRUE)) ~ "B1",
  str_detect(s, regex("B-?small|\\bB2\\b|type B ?2\\b|\\b2B\\b|OO13B2|small type B|type B[- ]?smalls?\\b|Gerlache\"? (type|ecotype|orca|killer)", TRUE)) ~ "B2",
  str_detect(s, regex("(ecotype|type)[- ]?\"?A\\b", TRUE)) ~ "A",
  str_detect(s, regex("(ecotype|type)[- ]?\"?C\\b", TRUE)) ~ "C",
  str_detect(s, regex("(ecotype|type)[- ]?\"?D\\b", TRUE)) ~ "D",
  str_detect(s, regex("(ecotype|type)[- ]?\"?B\\b", TRUE)) ~ "B (unspecified)",
  TRUE ~ NA_character_
)

records <- bind_rows(tidy_records(obis_raw, "OBIS"), tidy_records(gbif_raw, "GBIF")) |>
  filter(!is.na(lon), !is.na(lat),
         between(lon, Q_LON[1], Q_LON[2]), between(lat, Q_LAT[1], Q_LAT[2]),
         is.na(basis) | !str_detect(toupper(basis), "FOSSIL")) |>
  mutate(group = factor(group_of(species), GROUP_ORDER),
         dup_key = paste(species, date, round(lon, 1), round(lat, 1))) |>
  # Killer whale ecotype: a provider label takes precedence over an observer
  # remark (remarks are often tentative, e.g., "presumably ecotype B2")
  mutate(eco_label  = ecotype_of(label_text),
         eco_remark = ecotype_of(remark_text),
         ecotype = if_else(group == "Killer whale", coalesce(eco_label, eco_remark),
                           NA_character_),
         ecotype_source = case_when(is.na(ecotype) ~ NA_character_,
                                    !is.na(eco_label) ~ "provider label",
                                    TRUE ~ "observer remark")) |>
  select(-eco_label, -eco_remark) |>
  # keep the OBIS copy, and among copies the one with an ecotype
  arrange(desc(source == "OBIS"), is.na(ecotype)) |>
  group_by(dup_key) |>
  mutate(ecotype = first(na.omit(ecotype)) %||% NA_character_,
         ecotype_source = first(na.omit(ecotype_source)) %||% NA_character_) |>
  slice(1) |>
  ungroup() |>
  select(-dup_key)

# Distance (km) to each site
rec_sf  <- st_as_sf(records, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
site_sf <- st_as_sf(SITES[, c("site", "lon", "lat")], coords = c("lon", "lat"), crs = 4326)
dist_km <- units::drop_units(st_distance(rec_sf, site_sf)) / 1000
colnames(dist_km) <- paste0("dist_", SITES$site, "_km")
records <- bind_cols(records, as_tibble(round(dist_km, 1)))

write_csv(records, out_path(SECTION, "records_clean.csv"))

# -----------------------------------------------------------------------------
# 4. Summaries
# -----------------------------------------------------------------------------
site_dist <- records |>
  pivot_longer(starts_with("dist_"), names_to = "site", values_to = "km",
               names_pattern = "dist_(.*)_km") |>
  crossing(radius_km = RADII_KM) |>
  filter(km <= radius_km) |>
  group_by(group, site = factor(site, SITE_ORDER), radius_km) |>
  summarise(records = n(), dates = n_distinct(date, na.rm = TRUE),
            years = n_distinct(year, na.rm = TRUE),
            first_year = suppressWarnings(min(year, na.rm = TRUE)),
            last_year  = suppressWarnings(max(year, na.rm = TRUE)),
            months = paste(sort(unique(na.omit(month))), collapse = ","),
            .groups = "drop") |>
  complete(group, site, radius_km, fill = list(records = 0L, dates = 0L, years = 0L)) |>
  arrange(radius_km, group, site)
write_csv(site_dist, out_path(SECTION, "summary_site_distance.csv"))

month_tab <- records |>
  filter(!is.na(month)) |>
  count(group, month) |>
  complete(group, month = 1:12, fill = list(n = 0L))
write_csv(month_tab, out_path(SECTION, "summary_month.csv"))

dataset_tab <- records |>
  count(group, species, source, dataset, basis, name = "records") |>
  arrange(group, desc(records))
write_csv(dataset_tab, out_path(SECTION, "summary_datasets.csv"))

# Killer whale ecotypes: records, nearest site distance, months and source
ecotype_tab <- records |>
  filter(group == "Killer whale") |>
  mutate(ecotype = coalesce(ecotype, "not given"),
         nearest_km = pmin(dist_EI_km, dist_KGI_km, dist_CI_km)) |>
  group_by(ecotype) |>
  summarise(records = n(),
            from_label = sum(ecotype_source == "provider label", na.rm = TRUE),
            from_remark = sum(ecotype_source == "observer remark", na.rm = TRUE),
            within_100km = sum(nearest_km <= 100),
            min_km = min(nearest_km),
            nearest_site = c("EI", "KGI", "CI")[which.min(c(min(dist_EI_km), min(dist_KGI_km), min(dist_CI_km)))],
            months = paste(sort(unique(na.omit(month))), collapse = ","),
            first_year = suppressWarnings(min(year, na.rm = TRUE)),
            last_year = suppressWarnings(max(year, na.rm = TRUE)),
            .groups = "drop")
write_csv(ecotype_tab, out_path(SECTION, "summary_ecotypes.csv"))

# -----------------------------------------------------------------------------
# 5. Figures
# -----------------------------------------------------------------------------
bathy <- load_bathymetry()
circles <- site_sf |>
  st_transform("+proj=laea +lat_0=-61 +lon_0=-56 +units=m") |>
  st_buffer(100e3) |>
  st_transform(4326)

pts <- records |>
  filter(between(lon, MAP_XLIM[1], MAP_XLIM[2]), between(lat, MAP_YLIM[1], MAP_YLIM[2])) |>
  add_count(group, name = "n_group") |>
  mutate(panel = factor(sprintf("%s (n = %d)", group, n_group)),
         panel = fct_reorder(panel, as.integer(group)),
         # point class: killer whale ecotype where named, otherwise "Record"
         cls = case_when(group != "Killer whale" ~ "Record",
                         is.na(ecotype) ~ "Killer whale, ecotype not given",
                         TRUE ~ paste("Killer whale, type", ecotype)))

# Okabe-Ito colours for ecotypes; plain records white
CLS_FILL <- c("Record" = "white",
              "Killer whale, ecotype not given" = "grey70",
              "Killer whale, type A" = "#D55E00",
              "Killer whale, type B1" = "#0072B2",
              "Killer whale, type B2" = "#009E73",
              "Killer whale, type B (unspecified)" = "#56B4E9",
              "Killer whale, type C" = "#E69F00",
              "Killer whale, type D" = "#CC79A7")
CLS_FILL <- CLS_FILL[names(CLS_FILL) %in% unique(pts$cls)]
pts <- pts |> mutate(cls = factor(cls, names(CLS_FILL))) |>
  arrange(cls == "Killer whale, ecotype not given")      # ecotype points on top
pts <- bind_rows(filter(pts, cls %in% c("Record", "Killer whale, ecotype not given")),
                 filter(pts, !cls %in% c("Record", "Killer whale, ecotype not given")))

p_map <- ggplot() +
  bathymetry_layers(bathy, ocean_alpha = 0.45) +
  geom_sf(data = circles, fill = NA, color = INK_COLOR, linewidth = 0.3,
          linetype = "dashed") +
  ggnewscale::new_scale_fill() +
  geom_point(data = filter(pts, cls %in% c("Record", "Killer whale, ecotype not given")),
             aes(lon, lat, fill = cls), shape = 21, size = 1.4, stroke = 0.3,
             color = "black") +
  site_layers() +
  # ecotype records drawn above the site markers (one Type D record is ~3 km
  # from EI) and slightly larger
  geom_point(data = filter(pts, !cls %in% c("Record", "Killer whale, ecotype not given")),
             aes(lon, lat, fill = cls), shape = 21, size = 2, stroke = 0.35,
             color = "black") +
  scale_fill_manual(values = CLS_FILL, breaks = setdiff(names(CLS_FILL), "Record"),
                    name = NULL) +
  facet_wrap(~panel, ncol = 2) +
  map_frame() +
  guides(fill = guide_legend(override.aes = list(size = 3), ncol = 1)) +
  theme(legend.position = c(0.75, 0.12), legend.key.height = unit(0.45, "cm"),
        legend.background = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 9),
        axis.text = element_text(size = 7))
ggsave(out_path(SECTION, "sightings_map.png"), p_map, width = 8, height = 9.5,
       dpi = 300, device = ragg::agg_png, bg = "white")

p_month <- ggplot(month_tab, aes(factor(month, labels = month.abb), n)) +
  geom_col(fill = "grey40", width = 0.75) +
  facet_wrap(~group, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = "Records (study region)") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"))
ggsave(out_path(SECTION, "sightings_month.png"), p_month, width = 5, height = 7,
       dpi = 300, device = ragg::agg_png, bg = "white")

# -----------------------------------------------------------------------------
# 6. Console summary
# -----------------------------------------------------------------------------
message("\nRecords by group and source:")
print(count(records, group, source) |> pivot_wider(names_from = source, values_from = n, values_fill = 0))
message("\nWithin 100 km of each site (records / distinct dates / years):")
print(site_dist |> filter(radius_km == 100) |>
        mutate(txt = sprintf("%d / %d / %d", records, dates, years)) |>
        select(group, site, txt) |> pivot_wider(names_from = site, values_from = txt))
