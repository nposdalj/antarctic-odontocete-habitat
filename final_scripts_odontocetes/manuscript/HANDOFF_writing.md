# Handoff: odontocete habitat manuscript (writing phase)

*Prepared 1 December 2026 for an AI chat assistant (Claude, ChatGPT or similar). The analysis is finished; what remains is writing.*

## 1. What this project is

The paper describes the acoustic occurrence and habitat of toothed whales (odontocetes) in the South Shetland Islands, Antarctica. It is being submitted to an **npj Acoustics** collection.

It uses year-round passive acoustic recordings (HARP recorders) at three sites:

| Site | Location | Recording period |
|---|---|---|
| EI | Elephant Island | 2014 (ended 17 July 2014) |
| KGI | King George Island | 2015–2016 |
| CI | Clarence Island | 2016 |

The species and signal types are:
- sperm whale (Pm)
- long-finned pilot whale (Gm)
- killer whale (Oo)
- southern bottlenose whale (BW29)
- BW37, a beaked whale signal type
- BW58, a beaked whale signal type (3 days only, not modeled)

A companion paper on baleen whales at the same sites is being written by Nicole Schriber. Cite it as **Schriber et al. (in prep.)**. Its methods are being aligned with this paper.

## 2. Files Natalie should give you

- **`manuscript.pdf`**: the rendered draft, with every number, table and figure filled in. Read it first; it is the current paper.
- **`manuscript.qmd`** (optional): the Quarto source. Many numbers in it are inline R code (for example `` `r occ_txt("Pm", "EI")` ``). The PDF shows their values.
- **`references_pending.md`**: references that have been checked, with DOIs.
- This handoff.

## 3. How to work on the text

**The source of truth.** The canonical manuscript is `manuscript.qmd` in the GitHub repo. Edits made in chat are copied back into it later and then re-rendered.
- Return edits as complete replacement paragraphs, each labelled with its section heading. Do not return a whole new document.

**Numbers.**
- Do not change any result number. Take numbers from the PDF.
- When new prose needs a number, use the value from the PDF and mark it **[from PDF]**. It will be wired to the R outputs when the text goes back into the qmd.
- If a number you need is not in the PDF, write **[NEED: …]**. Do not estimate it.

**Placeholders.**
- `\ins{…}` (red in the PDF) marks text still to add.
- `\conf{…}` marks something to verify.
- Keep this convention for anything you can't fill.

**References.**
- Use plain text (Author year) for now. Conversion to Nature numbered style comes at the end.
- Only cite papers you are confident exist. Mark anything uncertain **[REF to verify]**. Natalie checks every new reference.

## 4. Writing and style rules Natalie has set

**Wording**
- Write **"site/year differences"**, with the slash, whenever comparing sites. Each site was recorded in a different year, so site and year are confounded. Never attribute a difference between sites to site alone.
  - The environmental tests show that CI differs from EI and KGI in almost every variable, so CI differences are likely site.
  - EI and KGI are similar, so differences between them may include a year effect.
  - EI 2014 had an unusually cold deep layer.
- Habitat associations are exploratory, **hypotheses for multi-year studies**. No model beat the time-shift permutation null.
- Use "robust" or "not robust" for terms that stayed or did not stay significant under an AR(1) residual model. This is defined in the Results.
- Do not mention chlorophyll-a. It was removed from the analysis.

**Format**
- Text is ragged right with no hyphenation; this is handled in the template.
- Every figure legend starts with a bold short title.
- Point to specific supplementary items ("Figure S7", "Table S3", "Supplementary Note 4"). Never write vague "see Supplement".
  - Supplementary figures and tables are numbered in the order they are first cited.
  - A new citation that changes that order must be flagged.
- Panel references take the form "Figure S5a".

**npj Acoustics rules**
- **No Supplementary Methods.** All methods must be in the main Methods. The supplement contains only results, figures and tables (Supplementary Notes 1–9).
- Methods must include:
  - a Statistics and reproducibility section (already present)
  - a statement on the use of large language models (already present)
  - Code availability
- Use "significant" only together with a P value.
- Required end sections:
  - Data availability, placed after Methods
  - Author contributions, by initials
  - Competing interests
  - Acknowledgements with a funding statement
- References use Nature numbered style. With more than 5 authors, write the first author et al.
- Figure legends: a title plus a body of at most 350 words.

## 5. Current state of the manuscript

| Section | State |
|---|---|
| Title | "Species-specific habitat associations of Antarctic odontocetes in the South Shetland Islands" (set 1 Dec) |
| Authors | Placeholder |
| Abstract | Rewritten by Natalie 1 Dec (about 313 words). npj Acoustics shows no clear abstract limit, so it is kept at this length for now. |
| **Introduction** | **Not written.** Contains one draft paragraph on the oceanographic setting, moved there from Study area, to adapt. |
| Methods | Complete; Study area and Acoustic detection rewritten by Natalie 1 Dec (sperm whale threshold 125 dB pp confirmed, killer whale method added, BW29 attributed to southern bottlenose whales). Order: study area, acoustic detection, environmental data (with ocean-model comparison), water-column layers, sea ice, statistical analyses. A few placeholders (see §7). |
| Results | Complete: occurrence, sea ice, rare combinations, choice of ocean model, habitat associations, patterns across sites (3.6). |
| **Discussion** | **Not written.** Contains draft notes on concurvity, site/year, sea ice and detections inside the ice edge, plus a list of further points. |
| Data availability, Acknowledgements, Author contributions | Partly filled; placeholders remain. |
| Supplement | Complete. Supplementary Notes 1–9, Figures S1–S18, Tables S1–S8. |

## 6. Main results, for orientation (the PDF has the exact values)

**Occurrence**
- Sperm whales were the most frequently detected species at EI and CI, and were never detected at KGI.
- Pilot whale detections increased through autumn into early winter at EI and KGI, and were sparse at CI.
- BW29 was detected at all sites; BW37 was detected mostly in late summer and autumn.
- Killer whales and BW58 were rare.

**Sea ice**
- Sperm whales and killer whales were the only species detected under more than 50% ice, at CI.
- Sperm whales were detected up to tens of km inside the 15% ice edge. This is most likely through leads that the 6.25 km AMSR2 product cannot resolve; a MODIS image shows leads on a heavy-ice detection day.
- Pilot whales were never detected above the 15–50% ice class. BW29 and BW37 were detected only below 5% ice.
- EI had no ice season in 2014.
- Ice years: KGI had its longest ice season on record, and CI 2016 had early, intermittent ice.

**Habitat models**
- 11 Tweedie GAMs with 26 terms, of which 15 are robust under AR(1).
- Deviance explained is high, but no model beat the permutation null (BH-adjusted p ≥ 0.51).
- Across sites:
  - Foraging-layer temperature anomaly and mixed layer depth anomaly recurred most often.
  - Fronts (FSLE or FSLV orientation) were retained at EI and CI but never at KGI.
  - Temperature responses often reversed direction between sites. For example, pilot whales responded positively to surface temperature at EI and KGI and negatively at CI.
- Six models have fewer than 10 observations per term. All except pilot whales at CI (3.7) meet the 5–9 guideline of Vittinghoff & McCulloch (2007). The term cap was deliberately removed, because the aim is to describe associations, not to predict.

**Environment**
- The Copernicus reanalysis was chosen over HYCOM after validation against MODIS and 915 in-situ profiles.
- Sea ice comes from AMSR2 (Bremen ASI, 6.25 km), not from the reanalysis, because the reanalysis overestimated ice near the ice edge.

## 7. Open items

**Writing (main work)**
1. Introduction.
2. Discussion. Build it from the draft notes. The "Further points" list includes:
   - residual autocorrelation and AR(1)
   - ambient noise from ice and wind affecting detection
   - validation used raw values, while the models use anomalies
   - the permutation result

**Needs Natalie or co-authors, not the assistant**
- Author list and affiliations, contributions, funding and grant numbers.
- Data DOIs and the repository.
- Detection ranges.

**Decisions pending**
- Should main-text Figure 4 (detections vs. distance to the ice edge) be swapped with, or joined by, the ice-class occurrence figure (S7)? The recommendation so far is to swap them.
- Discussion framing questions:
  - Is "hypotheses for multi-year studies" the right framing, given that no model beat the null?
  - Should BW58 be described qualitatively only?
  - How much weight should the ice-edge and leads result get?

**At the end**
- Convert references to Nature numbered style.

## 8. Abbreviations used in the paper

| Abbreviation | Meaning |
|---|---|
| FSLE | Finite-size Lyapunov exponent: fronts and surface stirring (AVISO+) |
| FSLV orientation | Orientation of the finite-size Lyapunov vector |
| EKE | Eddy kinetic energy |
| MLD | Mixed layer depth |
| ACC | Antarctic Circumpolar Current |
| mCDW | Modified Circumpolar Deep Water |
| TBW / TWW | Transitional Zonal Water with Bellingshausen / Weddell Sea influence |
| Depth layers | Surface 0–100 m, mid-water 100–500 m, deep 500–1000 m (thickness-weighted means) |
| Environmental box | ±20 km around each recorder (40 × 40 km) |
