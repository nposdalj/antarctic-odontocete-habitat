# Figure and caption audit (2026-12-01)

This audit covers all 23 figures in `manuscript.qmd`. For each one, the rendered PNG was opened and checked against its caption, the script that generates it and its output CSVs. Nothing in the figures, scripts or captions has been changed yet.

Priority: **E** = essential (factual error or unreadable), **R** = recommended, **O** = optional.

## A. Audit table

| Figure | File | Main issues | Caption | Visual | Priority |
|---|---|---|---|---|---|
| fig-map (Fig. 1) | 01_study_area/study_area_currents_map_schematic.png | Accurate. Currents cover 2009–2021 (union of the reference periods). The "100 km" label overlaps the scale bar. | – | Nudge the scale-bar label | O |
| fig-sections (Fig. 2) | 02_deep_oceanography/ts_sections.png | Caption mentions grey "no model water" areas that don't exist (every box has water to 1000 m); the only grey area is KGI oxygen below 773 m. Only one site-change line is visible (EI→KGI); KGI→CI falls between the outlines. Layer labels use hyphens. | Fix | En dashes in the labels | **E** (caption) |
| fig-weekly (Fig. 3) | 07_results_occurrence/fig_weekly_presence.png | **The "grey ticks at zero" are never drawn** (zero-length `geom_segment`), so weeks recorded without detections look like empty space. Unit wording "minutes per recorded day with detections" is ambiguous; the code computes minutes with detections per recorded day. Strip labels are redundant ("BW37 beaked whale (BW37)"). | Fix | Draw the zero ticks; relabel strips | **E** |
| fig-iceedge (Fig. 4) | 08_results_gams/ice_edge_detections.png | Accurate. The caption doesn't say rows are species and columns are sites. Row labels lack codes. Saved at 300 dpi (the others are 600). Heavy overplotting near 0 km at KGI. | Add layout | Labels with codes; 600 dpi | R |
| fig-curves (Fig. 5) | 08_results_gams/main_stage3_habitat_response_curves_grid.png (72%) | **Robust vs not robust not shown** (11 of 26 terms are not robust; the Results rely on this; fig-icecurves already uses solid/dashed). **Text prints at about 2.5–3.5 pt** at 72% width (npj minimum about 5–6 pt). No y-axis title. Confidence bands are clipped but the caption doesn't say so. "Always lies within the grey area" isn't guaranteed by the code. | Fix | Linetype by robustness; larger text or 100% width; y title | **E** |
| fig-duty (S1) | 04_acoustic_detection/duty_cycle_simulation.png | Accurate. Facet label "5-min presence bins" vs text "positive 5-min bins". y-axis starts at 60 with nothing below 75. | – | Optional facet label, y from 70 | O |
| fig-hycom (S2) | 05b_hycom_comparison/FigS3_hycom_copernicus.png | Depth axis is square-root but not stated. Matched days not given. Copernicus blue (#0072B2) is close to CI blue. **Results text**: "approximately constant offset at depth" holds only below about 300 m (at EI, about −0.7 °C near 90 m, then +0.95–0.99 °C at 380–640 m); the Results also cite panel (a) for MODIS bias values the panel doesn't show. | Fix | Optional: Copernicus line black/grey | **E** (Results text) |
| fig-insitu (S3) | 05b_hycom_comparison/FigS4_insitu_validation.png | **Text prints at about 4–5 pt** (saved at 14 × 8 in, base_size 10). North arrow sits on seal-tag points. Bottle casts almost invisible. Square-root depth not stated. The 915 profiles (778 seal, 73 Argo, 32 CTD, 23 bottle, 9 XBT) and the ≥10-profile threshold are correct. | Fix | Regenerate at print size | **E** (visual) |
| fig-layers (S4) | 02_deep_oceanography/layer_boundaries.png | **Tick labels collide** between profile facets. Species-depth ticks have no key, and the 1665 m tick leaves a blank band past 1000 m. Adopted layers not drawn. Text about 4–5 pt. At EI/KGI three markers overlap (68–78 m). The figure shows 3-group CONISS breaks; the Methods' CI "52 m" is from the 4-group solution, which isn't shown. | Fix | Spacing, axis range, optional layer lines | **E** (overlap) |
| fig-ts (S5) | 02_deep_oceanography/ts_diagram.png | Accurate. The lightest depth colours (0–30 m) are nearly white. The KGI "26.8" contour label is overprinted. | – | Darker palette end; move labels | O |
| fig-icemaps (S6) | 03_sea_ice/ice_maps_modis.png | **Text prints at about 4 pt** at 52% width. Polar stereographic projection (north not up), with no scale or orientation. Satellite per date (Terra/Aqua) not given, although the script comment says it should be. "Cloud-free" is contradicted by visible cloud on 17 Aug and 2 Sep. Box-mean 81% on 21 Aug is correct. | Fix | Larger text/width; north arrow or scale; satellite in titles | **E** |
| fig-iceocc (S7) | 08_results_gams/main_sea_ice_occurrence.png | Accurate, and all Results numbers match. BW58 omitted without saying so. KGI sperm whales show n labels but no bars, unexplained. | Fix | – | R |
| fig-iceheat (S8) | 03_sea_ice/ice_year_doy_heatmap.png | Years are correct (EI 2013–2018; KGI, CI 2013–2020). The outline marks the ice year containing most of the recording (KGI and CI start in Feb, i.e. the previous ice year). "Mar"/"Apr" ticks overlap. | Optional clarification | Drop the Apr break | O/R |
| fig-icetimeline (S9) | 03_sea_ice/ice_climatology_detections.png | **Caption wrong twice**: (1) "2013–2021": the code uses complete ice years only (EI 2013–2018; KGI, CI 2013–2020), never 2021, and includes the recording year; (2) "range": the code shows the 10th–90th percentiles. Dashed lines mean two things (median and retreat). Crowded month ticks. EI handled correctly. | Fix | Median line style; legend | **E** |
| fig-icecurves (S10) | 08_results_gams/supplementary_sea_ice_response_curves.png | Curves correct (Pm dashed/not robust, Oo solid/robust, Gm omitted, p = 0.21). The caption's list of combinations without curves is incomplete and repeats the Methods. Legend has a redundant "site / CI" key and a broken dash glyph. | Fix | Drop the site legend | **E** (caption) |
| fig-permutation (S11) | 06_statistical_analyses/permutation/permutation_null.png | Values match (200 runs; p in each panel). The p shown is unadjusted (not stated). The "bars at 0%" are the 0–5% bin. ±60-day offset not mentioned. Labels overlap bars in 4 panels. Text about 5–6 pt. | Fix | Move labels; larger text | R |
| fig-envEI/KGI/CI (S12–S14) | 07_results_occurrence/figS_env_presence_*.png | "Calendar year(s) containing the recording period" is **wrong for KGI** (the plot runs Jan 2015 to 31 Jan 2016). Reference periods not given. FSLE negative with no explanation. Sea ice shown as a fraction here but % elsewhere. Panel order, colours and zero lines are consistent across the three. | Fix | Optional: % ice, month labels | **E** (caption) |
| fig-siteyeartest (S15) | 05_environmental_data/site_year_tests.png | Caption doesn't say the values are raw (not anomalies) or calendar-year means. Recording-year circles sit at un-jittered x, offset from their points. Units "cm2 s-2"/"per day" vs "cm² s⁻²"/"day⁻¹" elsewhere. | Fix | Jitter fix; units | R |
| fig-siteyear (S16) | 05_environmental_data/site_year_comparison.png | Caption says "the environmental predictors", but FSLV orientation isn't plotted. Values are raw. The KGI Jan 2016 recording point sits on the 2016 line. Same unit-format issue. | Fix | Optional units/shape | R |
| fig-ei2014 (S17) | 05_environmental_data/ei2014_temperature.png | **"All other years (2009–2021)" is wrong per site** (EI 2009–2019, KGI 2010–2021, CI 2011–2021). Values are raw. Strip labels use hyphens. | Fix | Minor | **E** (caption) |
| fig-curvesall (S18) | 08_results_gams/supplementary_stage3_habitat_response_curves_single_term.png (35%) | Caption doesn't name the model (BW29 EI, deep EKE) or say the term is not robust. Legible at 35%. | Fix | Same linetype rule as fig-curves | R |

Checks that passed:
- Site colours are correct in every figure.
- Species order and labels are consistent.
- Every p-value in fig-curves and fig-curvesall matches the term table (26 terms).
- Every shape and direction stated in the Results matches the curves.
- No figure image says "10-year". The phrase survives only in code comments: `layer_boundaries.R` l.9, 12; `deep_oceanography.R` l.51; `07_site_year_comparison.R`; `occurrence_figures.R` l.~59, ~297.
- Anomaly zero lines appear only on anomaly panels.

## B. Revised captions (paste-ready; only figures needing a change)

**fig-sections**
> **Water-column conditions at the recording sites, 2014--2016.** Daily conditions in the upper 1000 m from January 2014 to December 2016, assembled from the ±20 km box around EI (2014), KGI (January 2015 -- January 2016), and CI (February -- December 2016). The thin vertical black line marks the change of source site from EI to KGI; the change from KGI to CI falls between the two recording outlines. Colored outlines mark each site's recording period. Top: sea-ice concentration (%; AMSR2, box mean). Lower panels: potential temperature (°C), salinity, and dissolved oxygen (mmol m$^{-3}$) from the Copernicus Marine Service global physics reanalysis (temperature, salinity; 1/12°) and biogeochemistry hindcast (oxygen; 1/4°), plotted on a square-root depth axis with white contours (0.5 °C, 0.1, and 20 mmol m$^{-3}$, respectively). Dashed lines mark the boundaries of the surface (0--100 m), mid-water (100--500 m) and deep (500--1000 m) layers; right-hand labels give the species whose foraging depths fall in each layer (Pm, sperm whale; Gm, long-finned pilot whale; Oo, killer whale; BW29, southern bottlenose whale; BW37, an unidentified beaked whale echolocation signal type, possibly produced by Gray's beaked whale). The grey area marks depths at KGI with no model oxygen (below 773 m), so the deep-layer oxygen mean there covers 500--773 m.

**fig-weekly** (if the zero ticks are not fixed, delete the "Grey ticks" sentence)
> **Weekly acoustic presence of odontocetes.** Presence at Elephant Island (EI; 2014), King George Island (KGI; 2015--2016) and Clarence Island (CI; 2016), in the units of the habitat-model response: minutes with detections (positive 5-min bins) per recorded day, averaged over the recorded days of each week. Each panel has its own y-axis scale. Grey ticks at zero mark weeks that were recorded without detections, and grey shading marks periods without recording. Panels show sperm whales (Pm), long-finned pilot whales (Gm), killer whales (Oo), southern bottlenose whales (BW29) and the BW37 and BW58 beaked whale signal types. BW58 was detected on only three days and was not modeled.

**fig-iceedge**
> **Acoustic detections relative to the sea-ice edge.** Each point is one recording day, placed at the signed distance from the recorder to the nearest 15% AMSR2 ice edge (negative, blue shading: recorder inside the ice edge). Columns are sites (EI, KGI, CI) and rows are species (Pm, Gm, Oo, BW29 and the BW37 and BW58 signal types); colored points are days with detections of that species and grey points days without. Points are jittered vertically.

**fig-curves** (assumes the linetype edit in C; otherwise replace the Solid/dashed sentence with "Terms that were not robust in the AR(1) sensitivity analysis are marked † in Table \ref{tab:habitat}.")
> **Habitat model partial effects.** Partial effects (log scale, centered) of the predictors retained in the final habitat GAMs with two or more terms. Rows are species--site models (Pm, sperm whale; Gm, long-finned pilot whale; Oo, killer whale; BW29, southern bottlenose whale; BW37, unidentified beaked whale signal type), colored by site (EI, pink; KGI, purple; CI, blue); columns are predictors, with a common x axis within each column. Lines show the fitted smooth over the range of values observed at that site, and shading its 95% confidence band, clipped at the panel limits. Solid lines: terms that were robust in the AR(1) sensitivity analysis; dashed lines: terms that were not. The $p$-value in each panel is from the final model. The shaded areas along the bottom of each panel show the distribution of predictor values: grey, all time bins in the model; site color, bins with detections (scaled by the proportion of bins with detections). Each row has its own y axis. Empty cells mark predictors not retained in that model. The model with a single term is shown in @fig-curvesall, and all terms are listed in Table \ref{tab:habitat}.

**fig-hycom**
> **Copernicus reanalysis compared with HYCOM and MODIS.** Comparison over each site's recording period (±20 km box; 135, 354 and 304 matched days at EI, KGI and CI). (a) Daily surface temperature from Copernicus (blue), HYCOM (orange) and Aqua MODIS (points; days with ≥ 20% valid pixels). (b) Bias (HYCOM − Copernicus) and root-mean-square error of daily temperature and salinity at each Copernicus model level to 1000 m, by site. Depth is on a square-root scale; dashed lines mark the layer boundaries (100 and 500 m).

**fig-insitu**
> **Validation of the ocean models against in-situ profiles.** Copernicus and HYCOM compared with profiles from the World Ocean Database, 2014--2016. (a) Locations of the 915 profiles by instrument type (XBTs measure temperature only), with the ±20 km boxes around the recording sites; bathymetry from GMRT. (b) Bias (model − observed, top) and root-mean-square error (bottom) of temperature, salinity and dissolved oxygen (Copernicus only) at each model level with ≥ 10 matched profiles, computed on the same profiles and levels for both models. Depth is on a square-root scale; dashed lines mark the layer boundaries (100 and 500 m).

**fig-layers**
> **Evidence for the depth-layer boundaries.** Left: mean profiles over each site's reference period of potential temperature, salinity, potential density anomaly ($\sigma_\theta$) and dissolved oxygen at EI, KGI and CI, with water-mass markers (dashed): deepest winter mixed layer (90th percentile of daily mixed layer depth), Winter Water temperature minimum (December--March mean profile), main pycnocline (maximum density gradient below the winter mixed layer), and the warm-water temperature maximum; at EI and KGI the first three lie within 68--78 m and overlap. Solid lines: boundaries of the three-group depth-constrained clustering (CONISS). Right: correlation between depths of daily temperature--salinity anomalies (seasonal cycle removed) over each site's reference period, with the three-group boundaries; ticks on the x axis mark the depths at which water-column predictors were extracted for the modeled species. The adopted layers are 0--100, 100--500 and 500--1000 m.

**fig-icemaps**
> **AMSR2 sea-ice concentration and MODIS imagery at Clarence Island.** AMSR2 sea-ice concentration (left) and MODIS true-colour images (right; Terra on 11 May, 17 August and 2 September, Aqua on 21 August) of a 120 × 120 km area around Clarence Island (CI) on four days with detections in 2016 and partly cloud-free imagery. Maps are in Antarctic polar stereographic projection, so north is not up. Red outline: ±20 km box; yellow point: recorder; white lines: 15% ice edge; grey cells: land. Panel titles give the species detected, the AMSR2 box-mean concentration, the fraction of the box with open water (< 15% ice) and the recorder's distance to the ice edge. On 21 August, AMSR2 shows near-continuous ice over the box, whereas MODIS shows large floes separated by leads.

**fig-iceocc**
> **Acoustic occurrence across sea-ice conditions.** Percentage of time bins with detections in each sea-ice concentration class (AMSR2, mean over the ±20 km box) at Elephant Island (EI), King George Island (KGI) and Clarence Island (CI). Labels give the number of bins per class; "no bins" indicates that the class did not occur during recording, and labels without bars indicate no detections (sperm whales were not detected at KGI). Bins were 4 days long (killer whales, 2 days). BW58 is not shown.

**fig-icetimeline**
> **Sea-ice climatology and acoustic detections in each recording year.** Top: daily sea-ice concentration (AMSR2, ±20 km box) in the recording year (solid coloured line) compared with all complete ice years (2013--2018 at EI, 2013--2020 at KGI and CI; dashed coloured line, median; shading, 10th--90th percentiles), on an axis starting 1 February. Grey shading marks periods without recording. Black vertical lines mark that year's ice advance (solid) and retreat (dashed), the start and end of runs of at least 5 days with at least 15% ice; EI had no such run in 2014 and so has no advance or retreat line. Bottom: days with detections of each species (Pm, sperm whale; Gm, long-finned pilot whale; Oo, killer whale; BW29, southern bottlenose whale; BW37 and BW58, unidentified beaked whale signal types).

**fig-icecurves**
> **Sea-ice model partial effects.** Centered partial effects of sea-ice concentration (log-link scale) from the sea-ice GAMs at Clarence Island (CI) for sperm whales (top) and killer whales (bottom), the two models in which the effect was significant ($p$ ≤ 0.05). Shading: 95% confidence band (clipped at the panel limits); rug: sea-ice concentration of each bin. Solid line: effect that remained significant when residual autocorrelation was modeled with an AR(1) process; dashed line: effect that did not. The pilot whale effect at CI was not significant and is not shown; no other species or site was modeled (Table \ref{tab:seaice}).

**fig-permutation**
> **Time-shift permutation test.** Histograms show the deviance explained by the model selected in each of `r perm_n` runs per model, in which the predictors were replaced by the same site's predictors from another year (1--10 years earlier or later, at the same time of year ±60 days); model selection was repeated in each run. Runs in which no term was significant (0% deviance explained) fall in the first bar. Black vertical line: observed model. Each panel gives the observed deviance explained and the unadjusted permutation $p$-value (Benjamini--Hochberg-adjusted values in Table \ref{tab:permutation}). Colours mark the site (EI pink, KGI purple, CI blue).

**fig-envEI** (KGI and CI keep "As Figure \ref{fig-envEI}, for …")
> **Presence and habitat predictors at Elephant Island (EI).** Top panels: daily sea-ice concentration (AMSR2, box mean) and each candidate predictor from 1 January of the recording year to 31 December, or to the end of the last recording month if the recording continued into the next year; the recording period is shaded. Predictors are shown as used in the models: temperature and mixed layer depth as anomalies from each site's climatology (EI 2009--2019, KGI 2010--2021, CI 2011--2021), and FSLE, FSLV orientation and EKE as raw values; horizontal grey lines mark zero for anomalies. Backward FSLE is negative; more negative values indicate stronger stirring. Y-axis ranges differ between sites. Bottom panel: days with detections of each species (Pm, sperm whale; Gm, long-finned pilot whale; Oo, killer whale; BW29, southern bottlenose whale; BW37 and BW58, unidentified beaked whale signal types).

**fig-siteyeartest**
> **Annual means of the environmental predictors and sea ice at each site.** Points are calendar-year means of raw values (not anomalies) for years with at least 90% daily coverage at all three sites (`r sy_years`; sea ice 2013--2019). Circles mark the year in which each recording started (EI 2014, KGI 2015, CI 2016). Boxes show the median and interquartile range across years. EKE is the per-cell definition used in the models.

**fig-siteyear**
> **Monthly environmental conditions at the three sites, 2014--2016.** Monthly means of raw values (not anomalies) of the environmental predictors (except FSLV orientation) and sea ice at EI (pink), KGI (purple) and CI (blue) in 2014 (solid), 2015 (dashed) and 2016 (dotted), from the ±20 km box around each site. Points mark the months of each site's recording period (KGI, February 2015 -- January 2016). EKE is the per-cell definition used in the models.

**fig-ei2014**
> **Mid-water and deep temperature at each site by day of year.** Daily mid-water (100--500 m) and deep (500--1000 m) temperature (raw values) from the Copernicus reanalysis. Black: 2014; grey: each other year of the site's reference period (EI 2009--2019, KGI 2010--2021, CI 2011--2021). Shading: EI recording period (5 March -- 17 July 2014).

**fig-curvesall**
> **Habitat model with a single retained term.** Partial effect of deep-layer EKE in the southern bottlenose whale (BW29) model at Elephant Island (EI), the only habitat GAM with a single retained term; the term was not robust in the AR(1) sensitivity analysis. Layout and symbols as in @fig-curves.

## C. Figure edits (all need the script rerun, then a re-render)

| Figure | Script | Change | Why | Priority |
|---|---|---|---|---|
| fig-curves, fig-curvesall | 08_results_gams/response_curves.R | Linetype by `robust_ar1` (solid / "22"); base_size 7 → about 11, axis text 5.5 → about 9, p-label 1.9 → about 3 (or place at 100% width); y title "Partial effect (log scale)" | Robustness distinction central to Results; text currently about 3 pt | E |
| fig-weekly | 07_results_occurrence/occurrence_figures.R l.~194 | Replace the zero-length segment with a visible mark for recorded weeks with 0; strip labels "BW37 signal type" | Caption describes ticks that don't exist | E |
| fig-insitu | 05b_hycom_comparison/06_compare_models_insitu.R l.262, 275–277 | Save at about 180 × 100 mm with base_size 8; move north arrow; space the scale-bar label; bring bottle/CTD symbols to the front | Text about 4–5 pt | E |
| fig-icemaps | 03_sea_ice/bremen_02_compare_maps.R l.78–99 | Larger titles (about 11/10 pt) or 2 × 2 layout at 100%; north arrow/scale; satellite in each MODIS title | Text about 4 pt; projection unclear | E/R |
| fig-layers | 02_deep_oceanography/layer_boundaries.R | `panel.spacing.x` or fewer breaks; rug filter `depth_m <= MAX_DEPTH_M`; optional 100/500 m lines; larger text | Overlapping tick labels; blank band | E (overlap) |
| fig-icetimeline | 03_sea_ice/sea_ice_exploration.R l.259–284 | Median as dotted/thin line; key for recording year / median / 10–90%; fewer month breaks | Dashed means two things | R |
| fig-iceheat | same, l.82–83, 201 | Drop Apr break | Tick overlap | R |
| fig-icecurves | 08_results_gams/response_curves.R l.~223–227 | Remove colour/fill legend; fix dash key | Redundant, broken key | R |
| fig-permutation | 06_statistical_analyses/11_permutation_figure.R | More headroom or move labels; base_size 9, label size about 2.8; optional BH p | Labels overlap bars; small text | R |
| fig-siteyeartest | 05_environmental_data/08_site_year_tests.R | Shared jitter for points and circles; Unicode units | Circles offset from points | R |
| fig-iceedge | 08_results_gams/ice_edge_detections.R | Row labels with codes; dpi 600 | Consistency | R |
| fig-hycom, fig-duty, fig-ts, fig-map, fig-sections, fig-ei2014, fig-siteyear, env figs | various | Colour of Copernicus line; facet wording/y range; palette; scale-bar label; en dashes; units; % ice; month labels | Polish | O |

## D. Factual issues beyond captions (Methods/Results text)

1. **Choice of ocean model (Results):**
   - "At depth, the two models differed by an approximately constant offset" holds only below about 300 m. Suggested: "below about 300 m, the two models differed mainly by a near-constant offset, with HYCOM up to approximately 1 °C warmer than Copernicus at EI".
   - The MODIS bias values are cited to Figure S2a, but the panel shows time series, not biases. Cite them as values, without "Figure \ref{fig-hycom}a", or describe (a) as the time series.
2. **Water-column structure (Methods):** "At CI, the nearest coherence breaks were at 52 and 222 m". 52 m is from the four-group solution, which isn't shown in Fig. S4. Suggested: "At CI, the three-group clustering placed its upper break at 222 m (52 m in the four-group solution)".
3. **Results Acoustic occurrence** cites @fig-siteyeartest beside the recording-window ranks (Table S7). The figure shows calendar-year means (n = 7–9), the ranks use recording windows (n = 7–12). Consistent in direction, but cite the ranks to Table \ref{tab:recrank} and @fig-ei2014 only.
4. **FSLE sign:** backward FSLE is negative and "weaker/stronger FSLE" in the Results relies on that convention. Neither the Methods nor the captions explain it (one Methods clause would fix this).
5. **Ice-edge contour vs reported distance (fig-icemaps):** the drawn 15% contour uses raw AMSR2. The reported distance excludes cells within 12.5 km of land and isolated cells, so near land the two may differ slightly. Not fully verified.
6. Code comments still say "10-year" in layer_boundaries.R, deep_oceanography.R, 07_site_year_comparison.R and occurrence_figures.R (comments only).
7. Fixed already: a missing space in the Methods ("water-mass evidence.The"), corrected 2026-12-01.

## E. Implementation plan

1. **Caption-only changes**, quick, no regeneration:
   - Apply the captions in section B for fig-sections, fig-iceedge, fig-hycom, fig-insitu, fig-layers, fig-icemaps, fig-iceocc, fig-icetimeline, fig-icecurves, fig-permutation, fig-envEI, fig-siteyeartest, fig-siteyear, fig-ei2014 and fig-curvesall.
   - fig-weekly and fig-curves take the conditional versions, depending on step 2.
   - Apply the text fixes in section D, items 1–4.
2. **Plot-code changes** (essential): fig-curves/fig-curvesall (robust linetype and legibility), fig-weekly (zero ticks), fig-insitu (size), fig-icemaps (size, satellite, orientation), fig-layers (tick overlap). Then rerun those scripts and re-render.
3. **Optional polish:** fig-icetimeline legend, fig-iceheat ticks, fig-icecurves legend, fig-permutation labels, fig-siteyeartest jitter, fig-iceedge labels, units and en dashes, the remaining items in section C, and the "10-year" code comments.
