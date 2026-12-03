# FSLE and FSLV orientation: is more analysis warranted?

Exploratory assessment, 2026-12-03. Code: `11_fsle_exploration/01_fsle_fields.R` and `02_fsle_occurrence.R`, run from the repo root in that order. Outputs: `outputs/11_fsle_exploration/`. No manuscript files, existing scripts or existing outputs were changed.

Labels used below:
- **[S]**: statistically supported result. Either it comes from the existing final models and AR(1) tables, or it is an exploratory test that accounts for autocorrelation (block bootstrap or time-shift null).
- **[E]**: exploratory or descriptive observation.
- **[I]**: oceanographic interpretation, not tested.

---

## 1. Assessment in brief

**Recommendation: supplementary visualization (one figure), plus 2–3 sentences of expanded discussion. Do not add a targeted quantitative analysis.** Section 5 has the details.

Why:

1. **Few independent events drive the FSLE associations.** [E]
   - Box-mean FSLE is very persistent. Its lag-1 autocorrelation is 0.96, and it decorrelates (e-folding) in 9–12 days for the ±20 km box and 14–20 days for the ±40 km box (`fsle_persistence.csv`).
   - The 135-day EI record therefore holds only about 5–8 independent FSLE "states".
   - Pm-EI:
     - March 2014 had the strongest monthly FSLE in the EI record (−0.150 day⁻¹) and no sperm whale detections.
     - May 2014 had the weakest FSLE (−0.088) and detections on 97% of days.
     - Over the deployment, FSLE and Pm detection both trend with time (Spearman ρ with day = 0.46 and 0.43).
   - BW37-EI: the U-shape comes from high presence in early March (strong FSLE) and in mid-May (weak FSLE), with low presence in April and June.
   - The existing time-shift permutation (BH-adjusted p ≥ 0.51) reached the same conclusion at the model level. [S]
2. **Box-mean FSLV orientation is almost constant.** [E]
   - At every site, in every season and year, the daily ±20 km box-mean orientation lies near 5–13° anticlockwise from East (ENE–WSW). Its axial R is 0.75–0.91 and its axial SD is 13–22° (`orient_axial_stats.csv`).
   - The model therefore uses small departures from one dominant orientation, about −14° to +44° at EI and −22° to +69° at CI.
   - Within a box on a given day, orientation is poorly organised: the median within-box axial R is 0.26 at EI, 0.26 at CI and 0.47 at KGI. The daily box mean averages filaments that point in many directions.
3. **The "Shape" entries for orientation in the habitat table are partly outside the data.** [S]
   - Source: `main_stage3_habitat_gam_table_terms.csv`, rendered through `_values.R::habitat_table()`. The peak and trough are taken over the full −90…90° circle.
   - Observed bin ranges: EI −14 to 44°; CI −22 to 69°.
   - BW37-EI: "peak −66°" is outside the EI data. Within the data the curve is highest at −14° (the lower edge) and lowest at 26°.
   - Pm-EI: "trough −59°" is outside the data. Within the data the curve is lowest at −14° and highest at 29°.
   - Gm-CI: "trough 70°" sits at the edge of the data (one bin at 69°).
   - The response-curve figures are already limited to the observed range. Only the table text is affected. **This is the one concrete manuscript fix that comes out of this assessment.**
4. **The AVISO documentation does not define the orientation convention.** [E]
   - An empirical check supports "anticlockwise from East, parallel to FSLE ridges" clearly at KGI only (section 3).
   - This adds uncertainty to any physical reading of orientation as "front alignment".

**Combinations ranked by promise.** All are hypotheses, not findings.

| Rank | Combination | Term | Robust to AR(1) | Detection bins / bins | Detection vs non-detection contrast |
|---|---|---|---|---|---|
| 1 | Pm-EI | FSLE | yes | 23/34 | Largest and most consistent. Robust under AR(1) [S]. Daily FSLE on detection days was weaker by 0.032 day⁻¹ (block-bootstrap 95% CI 0.015–0.049; time-shift p < 0.01, 96 shifts) [S, univariate]. Same direction at ±40 km and at 4-day bins (p = 0.04–0.08). Likely tied to one seasonal episode (point 1). |
| 2 | BW37-EI | FSLE and orientation | yes (both) | 17/34 | No univariate difference in FSLE (time-shift p 0.08–0.25) or orientation (p 0.08–0.77). A U-shape cannot show up as a difference in means, but the U itself rests on two short episodes. |
| 3 | Gm-CI | orientation | yes | 11/62 (low sample) | Direction difference of −11° (CI −28 to +1) at 4-day bins (time-shift p 0.06). Essentially nil at ±40 km (p 0.36–0.49). Driven by three high-presence bins in late June and July 2016. |
| 4 | Pm-CI | FSLE | no (p_AR1 = 0.285) | 65/76 | Daily difference −0.007 day⁻¹ (CI −0.015 to 0.000; time-shift p 0.25 at ±20 km, 0.08 at ±40 km). At 4-day bins there are only 11 non-detection bins. Not worth pursuing. |

Pm-EI orientation is not robust (p_AR1 = 0.062) and its univariate contrasts are weak at ±20 km (p 0.17–0.36). At ±40 km the daily contrast reached p < 0.01, but only about 9° separates the two groups.

---

## 2. FSLE: spatial and temporal summary

**Data and scale**
- Gridded AVISO DT2024 FSLE is on disk only as box-cropped NetCDFs. Each covers about ±40 km around one site (38–39 × 19 cells at 0.04°) over the climatology window: EI 2009–2019, KGI 2010–2021, CI 2011–2021 (`outputs/downloads/aviso_fsle/`).
- The broader window is therefore **±40 km**, which is also the existing box-size comparison box. A ±50 km or regional (59–52°W) analysis would need a new download.
- The reference period is **2011–2019**, the years common to all three sites.
- Recomputed box means match `fsle_daily.csv` exactly (max difference 3e−17).

**Strong-FSLE threshold** [E]
- Pooled 90th percentile of |FSLE| over all ±40 km cells at the three sites, 2011–2019: **FSLE ≤ −0.211 day⁻¹**.
- For comparison, the pooled median is −0.079 day⁻¹, and 9% of cell-days are exactly 0.

**By site** [E] (±20 km box; `fsle_summary_site_period.csv`)

| Site | Mean FSLE, deployment | Mean FSLE, reference | Mean % of cells strong, deployment | Mean % of cells strong, reference | % of days with ≥25% of cells strong, deployment | % of days with ≥25% of cells strong, reference |
|---|---|---|---|---|---|---|
| EI | −0.122 | −0.114 | 14.6 | 11.9 | 6.7 | 5.4 |
| KGI | −0.097 | −0.099 | 10.6 | 9.9 | 0.8 | 2.7 |
| CI | −0.087 | −0.083 | 5.5 | 5.4 | 0 | 0.2 |

- Reference values use the same calendar months as each deployment.
- The site ordering EI > KGI > CI is consistent with the manuscript's site/year tests.
- Each deployment's mean is typical of its site. Among the 11–12 years of same-month means, EI 2014 ranks 3rd strongest, KGI 2015 7th and CI 2016 3rd (`fsle_same_months_by_year.csv`).

**Season and year** [E]
- Calendar month explains 4–8% of daily box-mean variance and year explains 5–8% (`fsle_variance_month_year.csv`). This agrees with the manuscript's "≤ 8%" statement.
- Most variance is in the daily-to-weekly to month-scale weather of the flow.
- Individual deployment months leave the 2011–2019 10–90% band:
  - EI March 2014 is strong.
  - EI May 2014 and KGI July–October 2015 are weak.
  - CI April 2016 is strong (`fig_fsle_monthly_sites.png`).

**Persistence: features are transient, but some places recur** [E]
- At the cell level, strong episodes are short: median 1–2 days, 90th percentile 4–7 days (`fsle_persistence.csv`).
- Per-cell frequency maps (`fig_fsle_strong_frequency_maps.png`) show recurring locations rather than fixed ridges:
  - Most cells are strong on 5–15% of days. The maximum is 23–35% of days during deployments and 17–24% in the reference period.
  - The deployment-period map and the same-month reference map correlate spatially: r = 0.73 at EI, 0.78 at CI, 0.38 at KGI (`fsle_strong_frequency_map_stats.csv`).
  - Strong FSLE recurs:
    - along the northern edge of the EI and CI windows (about 60.6–60.8°S at EI; about 60.95°S at CI);
    - in the north-eastern part of the EI window;
    - in zonal bands at KGI (about 61.1°S and 61.35°S).
  - The CI ±20 km box itself is weak: it is about 5% strong, half the rate at EI.
  - In 2014, a SW–NE band of high frequency crossed the western part of the EI window. It is weaker in the reference period.
- [I] The northern bands are consistent with frontal jets along the slope north of the islands (ACC/SACCF side). The zonal striping matches the near-zonal box-mean orientation. Neither is tested here.

**Representativeness of the intern snapshots** [E] (`fsle_snapshot_check.csv`; only the ±40 km windows can be evaluated)

*February 2015 monthly mean*
- The ±40 km mean ranked 2nd strongest of 11 Februaries at EI, 3rd of 12 at KGI and 6th of 11 at CI. Its daily strong fraction lies within the range of other Februaries.
- So it is a somewhat strong but plausible February.
- Monthly means blur transient filaments: under 6% of cells in the monthly-mean field pass the daily threshold, against 8–12% of cells on individual days. Ridges visible in a monthly mean therefore mark recurring locations, not single fronts.
- Only KGI was recording in February 2015, from 10 February.

*1 July 2016 daily map*
- This was an unusually strong day near EI and KGI. The ±40 km box mean was at the 7th percentile of all days at EI and the 3rd at KGI (lower = stronger).
- It was weak near CI (99th percentile; 3rd percentile of July strong fractions).
- Only CI was recording on that date, and its box was in a weak state.
- **Neither snapshot represents the FSLE conditions the models used.** Treat them as illustrations of filament geometry only.

---

## 3. FSLV orientation: definition and distributions

### Definition (evidence)

**NetCDF attributes**, read from `EI_fsle_2014.nc` with ncdf4:
- `theta_max`: long_name *"Orientation of the eigenvector associated to the maximum eigenvalue of the Cauchy-Green strain tensor"*, units *"degrees"*.
- `fsle_max`: long_name *"FSLEs based on the maximum eigenvalue of the Cauchy-Green strain tensor"*, units *"days-1"*.
- Global attributes: title *"Backward-in-time, finite-size Lyapunov exponents (FSLEs)"*; separation *"Initial separation in degrees: 0.02; Maximal separation (expansion) in degrees: 0.6"*; product_version DUACS_DT2024_baseline; DOI 10.24400/527896/a01-2022.002.
- Stored values span −180 to 180.

**AVISO handbook** (SALP-MU-P-EA-22447-CLS, issue 2.0, March 2025; `hdbk_FSLE.pdf` from aviso.altimetry.fr):
- *"backward-in-time Finite Size Lyapunov Exponents computed as detailed in d'Ovidio et al., 2004 with the implementation from py-eddy-tracker library"*
- *"Ridges of FSLEs map approximate the so-called Lagrangian Coherent structures"*
- *"At the end of the advection time, if the required separation distance is not reached, no FSLE can be computed, then it is filled with a zero value"*
- On storage: *"theta_max has known limits (0 to 360°)"*, with scale_factor 0.00549 and add_offset −180. This is inconsistent with the −180…180 values actually stored.

**AVISO description page:**
- *"it is known that the orientation of eigenvectors are also in good agreement with the geophysical tracer gradient orientation"*
- Integration window up to 200 days, backward advection.

**What the documentation does not say:** the reference direction, the rotation sense, or whether the vector is evaluated at the seed (present) position. The "anticlockwise from East" convention in `03_extract_aviso_fsle.R` and `00_gam_parameters.R` is not documented by AVISO.

### Empirical check of the convention [E] (`theta_convention_check.csv`)

**Method**
- At strong, coherent cells, compare `theta_max` with the local FSLE ridge direction. The ridge direction is the tangent from the 3×3 structure tensor of `fsle_max`.
- Use 300 random reference days per site.
- As a null, use `theta` of the same cell on a random other day. This keeps each site's dominant orientation but breaks the day-specific match.

**Results**
- **KGI:** strong support for "anticlockwise from East, parallel to the ridge".
  - Axial R of the angle difference is 0.76, with a mean offset of 3.5°; 73% of cells lie within 20° of parallel.
  - The null gives R = 0.38.
  - The match is better with gradients in degree space than in metric space (0.76 vs 0.63). This suggests the angle may be defined in lon/lat-degree space, which is consistent with separations given in degrees. In that case, true geographic angles would be about 2× steeper in tangent at 61°S (for example, 10° stored ≈ 20° true). **Unverified.**
- **EI and CI:** weak correspondence. R is 0.17 against null values of 0.10–0.12, and the offsets are −3° (CI) and 29° (EI).
  - The "clockwise from North" alternative scores no better once its inflation by the shared dominant direction is accounted for. No null was computed for it.
  - Likely causes: curved, short filaments and a noisy theta in weak-FSLE regions.

### Statistical treatment in the pipeline (code)
- **Axial**, θ ≡ θ ± 180°.
- **Daily box mean** (`03_extract_aviso_fsle.R::axial_stats`): double the angles, average the unit vectors, halve the result. Only cells with `fsle_max < 0` are used, because theta is noise where FSLE = 0. The result lies in (−90, 90]. The SD is sqrt(−2 ln R₂)/2.
- **4-day bins** (`00_gam_functions.R::axial_mean_deg`): axial mean of the daily means. Each day has equal weight regardless of its within-box coherence.
- **Model term:** cyclic cubic spline with knots at ±90° (`CYCLIC_VARS`). In the AR(1) check, the term is entered as sin 2θ and cos 2θ.

### Physical meaning [I]
- At KGI, orientation follows the local alignment of FSLE ridges, which are attracting Lagrangian structures in backward time. On that evidence it describes the **axis of filament or front alignment**, consistent with tracer-gradient alignment.
- It is **not** a current or propagation direction, and it carries no sense of direction (it is axial).
- A box mean of about 10° says only that filaments are, on average, near-zonal. It says nothing about flow direction. Do not infer currents from orientation.

### Distributions [S for the concentration test; E otherwise] (`orient_axial_stats.csv`, `fig_fsle_orientation_rose.png`)

| Site | Period | Axial mean | R | Axial SD | n (n_eff) | Rayleigh p on doubled angles, using n_eff |
|---|---|---|---|---|---|---|
| EI | deployment | 8.3° | 0.83 | 18° | 135 (20) | 5e−8 |
| EI | 2011–2019 | 6.0° | 0.85 | 16° | 3287 (569) | ≪ 0.001 |
| KGI | deployment | 11.8° | 0.91 | 13° | 354 (45) | 8e−23 |
| KGI | 2011–2019 | 5.3° | 0.91 | 13° | 3287 (334) | ≪ 0.001 |
| CI | deployment | 12.5° | 0.79 | 20° | 304 (55) | 2e−18 |
| CI | 2011–2019 | 12.7° | 0.75 | 22° | 3287 (369) | ≪ 0.001 |

- n_eff comes from the lag-1 autocorrelation of the doubled-angle components (ρ ≈ 0.70–0.82). The tests are very strongly significant even with n_eff, so the conclusion does not depend on the autocorrelation correction.
- Seasonal axial means are 4–16°, and every year from 2009 to 2021 falls between −1° and 15°. The pattern is consistent across seasons and years.
- At the cell level, strong cells inside the ±20 km box are much less concentrated at EI and CI (R = 0.11–0.20) than at KGI (R = 0.64) (`orient_cell_level_strong_stats.csv`).
- The concentrated box-mean distribution partly reflects averaging. It does not mean every filament is zonal.

---

## 4. Proposed analysis plan (only if the authors want to go further)

**Not recommended for the main analysis.** If pursued, keep it confirmatory and supplementary.

**Variables**
- Box-mean FSLE, as now.
- Fraction of strong cells (FSLE ≤ −0.211), a feature-based alternative already computed in `fsle_box_daily_metrics.csv`.
- Distance from the site to the nearest strong ridge. Not computed; it needs ridge extraction.
- For orientation: sin 2θ and cos 2θ of the box mean, weighted by within-box R, or orientation only on days with within-box R > 0.4.

**Scales**
- Spatial: ±20 km (model) and ±40 km (on disk). ±60–80 km would need a new NCSS download around the three sites.
- Temporal: daily, 4-day and 8–12-day blocks (matching FSLE decorrelation).

**Methods**
- Descriptive detection vs non-detection contrasts with block bootstrap and time-shift nulls, as in `02_fsle_occurrence.R`.
- Add a de-trended version: remove a smooth of day-of-deployment from both series before contrasting. This tests whether Pm-EI and BW37-EI survive the seasonal-episode confound.
- No new habitat GAMs. A GAM with an added time smooth would duplicate the AR(1) and permutation checks already in the paper.

**Limitations**
- Only about 5–15 independent FSLE states per deployment.
- Site and year are confounded.
- Altimetry-derived FSLE is unreliable close to islands and under sea ice: the AVISO handbook notes that a velocity component is set to 0 over land. The EI and CI boxes are open-water slope boxes, but sea ice in winter affects altimetry.
- The orientation convention is only partly verified.
- The response is acoustic occurrence, not habitat use.

---

## 5. Recommendation

**Supplementary visualization, with a short expanded discussion.**

**Where:** one new Supplementary Figure, cited from the Methods (FSLE/FSLV paragraph) and from the Discussion where surface-front associations are mentioned. No Supplementary Methods are needed: the target journal does not allow them, and the figure legend can carry the definitions.

**What the figure would show** (built from the existing panels in `outputs/11_fsle_exploration/`):
- **Panel a:** per-cell percentage of days with strong FSLE (≤ −0.21 day⁻¹, the regional 90th percentile of |FSLE|) in the ±40 km window around EI, KGI and CI.
  - Top row: recording period. Bottom row: the same calendar months in 2011–2019.
  - The ±20 km model box is outlined.
  - Message: strong-FSLE features recur in the same areas (r = 0.73 at EI, 0.78 at CI, 0.38 at KGI), but each lasts only 1–2 days at a given cell, and the CI box is consistently weak.
- **Panel b:** axial rose diagrams of the daily ±20 km box-mean FSLV orientation (drawn both ways, North up) for each site, recording period vs 2011–2019.
  - Message: box-mean orientation is concentrated near ENE–WSW at all sites and years, so the models use small departures from a near-zonal mean.
- Optional third row: monthly box-mean FSLE against the 2011–2019 10–90% band (`fig_fsle_monthly_sites.png`, top). This shows that EI March and May 2014, the months behind the EI FSLE associations, were extreme for their calendar month.

The intern snapshots should not be used as the figure. They fall outside the recording periods, or capture an unusual day, and they would suggest stable ridges.

**Discussion text (2–3 sentences, no new analysis):**
- FSLE associations at EI rest on a few multi-week episodes (strong FSLE in March, weak in May 2014), given FSLE decorrelation times of about 10 days.
- FSLV orientation varied little around a near-zonal mean, and within-box orientation was weakly organised. Orientation associations therefore describe small shifts in mean filament alignment, not distinct front configurations, and say nothing about current direction.

**Fixes to consider** (not made here):
1. Habitat-table "Shape" for orientation: report the peak and trough within the observed range (BW37-EI: highest near −14°, lowest near 26°; Pm-EI: highest near 29°, lowest near −14°; Gm-CI: highest near −14°, lowest near 68°). Alternatively, restrict `classify_smooth_shape` to the observed range for cyclic terms.
2. Methods: state the angle convention ("anticlockwise from East") and that the AVISO documentation does not define it.

---

## 6. Open questions and dependencies

**Open questions**
1. Is `theta_max` defined in degree (lon/lat) space or metric space? Is it evaluated at the present (seed) position? The KGI check suggests degree space; confirm with AVISO (aviso@altimetry.fr) or the py-eddy-tracker FSLE code. The answer changes the geographic angle by up to about 2× in tangent.
2. Why does the theta–ridge match hold at KGI but stay weak at EI and CI? Possible causes: filament curvature, weaker ridges, or theta noise. A finer test (5×5 structure tensor, crest-only cells) could settle it.
3. Pm-EI and BW37-EI: do the FSLE associations survive de-trending by day of deployment (section 4)? Expectation: probably not, given the time-shift results.
4. Should the intern maps be regenerated from the same DT2024 product over 59–52°W, 60–62°S for internal use? That needs a regional download; the box files have gaps between sites.

**Dependencies**
- `outputs/downloads/aviso_fsle/*.nc`: box-cropped DT2024 files from `05_environmental_data/02_download_aviso_fsle.R`. They are not regional fields.
- `outputs/05_environmental_data/fsle_daily.csv` and `fsle_daily_box40.csv`: reproduced exactly.
- `outputs/04_acoustic_detection/presence_daily.csv`.
- `outputs/06_statistical_analyses/stage1/binned_data/*.csv`, for bins and the `ice_excluded` flag.
- `outputs/06_statistical_analyses/stage3/tables/*`.
- `outputs/08_results_gams/main_stage3_habitat_response_curves_data.csv` and `main_stage3_habitat_gam_table_terms.csv`.
- R packages: tidyverse, ncdf4, patchwork.

### Output files (`outputs/11_fsle_exploration/`)

**Figures**
- `fig_fsle_strong_frequency_maps.png`
- `fig_fsle_orientation_rose.png`
- `fig_fsle_monthly_sites.png`
- `fig_focal_det_vs_nondet.png`

**Tables**
- `fsle_threshold.csv`
- `fsle_box_daily_metrics.csv`
- `fsle_summary_site_period.csv`
- `fsle_same_months_by_year.csv`
- `fsle_summary_month.csv`
- `fsle_variance_month_year.csv`
- `fsle_persistence.csv`
- `fsle_strong_frequency_maps.csv`
- `fsle_strong_frequency_map_stats.csv`
- `fsle_snapshot_check.csv`
- `theta_convention_check.csv`
- `orient_axial_stats.csv`
- `orient_within_box_coherence.csv`
- `orient_cell_level_strong_stats.csv`
- `focal_model_terms.csv`
- `focal_curve_shapes.csv`
- `focal_predictor_assoc.csv`
- `focal_det_vs_nondet.csv`

**Model context** [S] (`focal_model_terms.csv`, `focal_predictor_assoc.csv`)

| Model | Term | edf | p | Share of model deviance | p_AR1 / reference p | Robust | Concurvity (worst) |
|---|---|---|---|---|---|---|---|
| Pm-EI | FSLE | 1.94 | <0.001 | 54% | 0.004 | yes | 0.36 |
| Pm-EI | orientation | 1.24 | 0.014 | 5% | 0.062 | no | 0.38 |
| BW37-EI | FSLE | 1.84 | <0.001 | 35% | 0.002 (no AR(1)) | yes | 0.26 |
| BW37-EI | orientation | 1.35 | 0.029 | 11% | 0.020 | yes | 0.26 |
| Pm-CI | FSLE | 0.94 | <0.001 | 13% | 0.285 | no | 0.46 |
| Gm-CI | orientation | 1.35 | 0.027 | 11% | 0.021 | yes | 0.31 |

- Fitted shapes:
  - Pm-EI FSLE: CI above zero between −0.122 and −0.070, below zero for FSLE < −0.131.
  - BW37-EI FSLE: U-shaped, lowest near −0.123.
  - Pm-CI FSLE: decreasing.
- Pm-EI and BW37-EI share the same bins, so their predictor associations are identical:
  - FSLE vs orientation: circular-linear r = 0.45.
  - FSLE vs MLD anomaly: ρ = 0.38.
  - FSLE vs deep temperature anomaly: ρ = −0.23.
  - FSLE vs surface temperature anomaly (not in the model): ρ = 0.61.
  - Orientation vs MLD anomaly: r = 0.39.
- CI: FSLE is nearly independent of the other terms (|ρ| ≤ 0.18). Orientation vs EKE_mid r = 0.34 and vs FSLE r = 0.32–0.34.
- Worst-case concurvity is ≤ 0.46 in all focal models.
