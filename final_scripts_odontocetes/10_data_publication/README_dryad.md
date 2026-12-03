# Data from: Species-specific habitat associations of Antarctic odontocetes in the South Shetland Islands

https://doi.org/10.5061/dryad.r7sqv9sw3

## Description

These files contain the odontocete acoustic presence data and the environmental data used in the associated article [citation and DOI when published]. Passive acoustic recordings were made with High-frequency Acoustic Recording Packages (HARPs) at three sites on the northern shelf slope of the South Shetland Islands, Antarctica: Elephant Island (EI, March–July 2014), King George Island (KGI, February 2015–January 2016) and Clarence Island (CI, February–December 2016). Echolocation signals of sperm whales (*Physeter macrocephalus*), long-finned pilot whales (*Globicephala melas*), killer whales (*Orcinus orca*) and three beaked whale signal types (BW29, BW37, BW58) were detected and summarized as presence in 5-min bins and as daily presence minutes. Daily environmental predictors (sea-ice concentration and distance to the ice edge, mixed-layer depth, finite-size Lyapunov exponents and vector orientation, and layer-mean temperature, salinity and eddy kinetic energy) were computed over a ±20 km box around each recorder for each site's reference period. The binned data used to fit the habitat models are also provided.

BW29 is attributed to southern bottlenose whales (*Hyperoodon planifrons*). BW37 and BW58 are beaked whale echolocation signal types whose species are not confirmed; they are signal categories, not species.

## Files and variables

All times are UTC. Missing values are empty cells. Site codes: EI, Elephant Island; KGI, King George Island; CI, Clarence Island. Species codes: Pm, sperm whale; Gm, long-finned pilot whale; Oo, killer whale; BW29, BW37, BW58, beaked whale signal types.

### sites.csv
Recorder positions and deployments.

| Column | Description |
|---|---|
| site, site_name | Site code and name |
| latitude, longitude | Recorder position (decimal degrees; south and west negative) |
| seafloor_depth_m | Seafloor depth at the recorder (m) |
| recording_start_utc, recording_end_utc | First and last recorded sample |
| duty_cycle | Recording schedule |

### presence_5min.csv
Acoustic presence in 5-min bins aligned to the UTC clock.

| Column | Description |
|---|---|
| bin_start_utc | Start of the 5-min bin |
| site | Site code |
| recorded | 1 if the recorder was recording during the bin, 0 otherwise (duty-cycle off periods) |
| Pm, Gm, Oo, BW29, BW37, BW58 | 1 if any detection of that species or signal type overlapped the bin, 0 otherwise |

### presence_daily.csv
Daily presence.

| Column | Description |
|---|---|
| date | Date (UTC) |
| site | Site code |
| rec_minutes | Minutes recorded that day |
| Pm, Gm, Oo, BW29, BW37, BW58 | Presence minutes that day (number of 5-min bins with presence × 5) |

### environment_daily.csv
Daily environmental variables averaged over the ±20 km box around each recorder, for each site's reference period (EI 2009–2019, KGI 2010–2021, CI 2011–2021). Sea-ice variables start in 2013 (AMSR2 record used). Layers: surface 0–100 m, mid-water 100–500 m, deep 500–1000 m (thickness-weighted means over model levels).

| Column | Units | Description |
|---|---|---|
| date, site | | Date (UTC) and site code |
| ice_conc | fraction 0–1 | Box-mean sea-ice concentration (AMSR2 ASI, University of Bremen; open water counted as 0) |
| open_water_frac | fraction 0–1 | Fraction of the box with less than 15% ice |
| dist_ice_edge_km | km | Signed distance from the recorder to the nearest 15% ice edge; positive when the recorder is in open water, negative when inside the ice edge |
| mixed_layer_depth_m | m | Mixed-layer depth (Copernicus GLOBAL_MULTIYEAR_PHY_001_030) |
| fsle_per_day | day⁻¹ | Backward-in-time finite-size Lyapunov exponent (AVISO+); negative, more negative = stronger stirring |
| fslv_orientation_deg | degrees, (−90, 90] | Orientation of the finite-size Lyapunov vector (axial: −90 and 90 are the same direction) |
| temperature_surface, _mid, _deep | °C | Layer-mean potential temperature (Copernicus reanalysis) |
| salinity_surface, _mid, _deep | PSU | Layer-mean practical salinity (Copernicus reanalysis) |
| EKE_surface, EKE_mid, EKE_deep | cm² s⁻² | Layer-mean eddy kinetic energy: at each grid cell and level, 0.5(u′² + v′²) with u′, v′ the deviations from that cell's mean velocity over the reference period, averaged over the box and then over the layer |

### model_bins_Pm.csv, model_bins_Gm.csv, model_bins_Oo.csv, model_bins_BW29.csv, model_bins_BW37.csv
Data used to fit the habitat models, one file per species or signal type (BW58 was not modeled). Consecutive 4-day bins from the first recording day at each site (2-day bins for killer whales); bins with fewer than the minimum number of days are excluded. Predictor columns differ among files because temperature and EKE were included only for the depth layers each species uses.

| Column | Units | Description |
|---|---|---|
| site | | Site code |
| bin_index | | Bin number from the first recording day (0 = first bin) |
| bin_start | | First day of the bin |
| n_days | | Days in the bin |
| detection_days | | Days in the bin with presence |
| rec_minutes | min day⁻¹ | Mean minutes recorded per day |
| Pm / Gm / Oo / BW29 / BW37 | min day⁻¹ | Response: mean daily presence minutes in the bin |
| mixed_layer, FSLE, fsle_orient, temperature_*, EKE_*, ice_conc, dist_ice_edge_km | as above | Bin means of the daily variables (fsle_orient: axial circular mean) |
| *_anom | as above | Anomaly: bin mean minus the seasonal climatology for that date (monthly means over the site's reference period, smoothed with a periodic spline) |
| ice_excluded | TRUE/FALSE | TRUE if the bin's ice concentration exceeded the species' cutoff (the highest ice concentration at which it was detected at any site); these bins were excluded from the habitat models |

## Code/software

The R code that produced these files and all analyses is at https://github.com/nposdalj/south-shetland-odontocete-habitat, archived at [Zenodo DOI]. Files were written with R 4.5.1; any software that reads CSV can open them.

## Access information

Raw acoustic recordings are available from the corresponding author on reasonable request.

The environmental variables were derived from these publicly available sources:
- Copernicus Marine Service, Global Ocean Physics Reanalysis GLOBAL_MULTIYEAR_PHY_001_030 (https://doi.org/10.48670/moi-00021)
- AVISO+ FSLE: Finite-Size Lyapunov Exponents and orientations of the associated eigenvectors, version DT2024, produced by LOCEAN/CLS/CTOH and distributed by AVISO+ with support from CNES (https://doi.org/10.24400/527896/a01-2022.002). The columns fsle_per_day and fslv_orientation_deg are a derivative work of this product: daily means over the ±20 km box around each recorder (orientation as an axial circular mean). They are shared under the AVISO License Agreement (https://www.aviso.altimetry.fr/fileadmin/documents/data/License_Aviso.pdf), which permits sharing derived products with attribution.
- AMSR2 ASI sea-ice concentration, University of Bremen (https://seaice.uni-bremen.de; Spreen et al. 2008)
