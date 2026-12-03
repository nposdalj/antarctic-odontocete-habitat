# Dryad submission: metadata to enter in the form

Draft 2026-12-03. Fields follow the Dryad submission form. Items in [brackets] need input.

## Title
Data from: Species-specific habitat associations of Antarctic odontocetes in the South Shetland Islands

## Authors (in manuscript order; add ORCIDs; affiliations as ROR entries)
1. Natalie Posdaljian: Scripps Institution of Oceanography, UC San Diego (corresponding) [ORCID]
2. Trisha Sharan: Scripps Institution of Oceanography, UC San Diego [ORCID]
3. Sofia Spaggarino: Scripps Institution of Oceanography, UC San Diego [ORCID]
4. Jennifer S. Trickey: Scripps Institution of Oceanography, UC San Diego [ORCID]
5. Alba Solsona-Berga: Scripps Institution of Oceanography, UC San Diego [ORCID]
6. M. Vanesa Reyes Reyes: Fundación Cethus; Whale and Dolphin Conservation [ORCID]
7. Mariana L. Melcón: Fundación Cethus [ORCID]
8. Miguel A. Iñíguez: Fundación Cethus; Whale and Dolphin Conservation [ORCID]
9. John A. Hildebrand: Scripps Institution of Oceanography, UC San Diego [ORCID]
10. Simone Baumann-Pickering: Scripps Institution of Oceanography, UC San Diego [ORCID]

## Abstract (dataset)
Odontocete acoustic presence and environmental data from three passive acoustic recording sites on the northern shelf slope of the South Shetland Islands, Antarctica: Elephant Island (March–July 2014), King George Island (February 2015–January 2016) and Clarence Island (February–December 2016). Echolocation signals of sperm whales, long-finned pilot whales, killer whales and three beaked whale signal types (BW29, attributed to southern bottlenose whales; BW37 and BW58, unidentified) are given as presence in 5-min bins and as daily presence minutes, with recording effort. Daily environmental variables averaged over a ±20 km box around each recorder cover each site's multi-year reference period (2009–2021): sea-ice concentration and signed distance to the 15% ice edge (AMSR2), mixed-layer depth and layer-mean temperature, salinity and eddy kinetic energy for 0–100, 100–500 and 500–1000 m (Copernicus global ocean physics reanalysis), and finite-size Lyapunov exponents and vector orientation (AVISO+). The binned data used to fit the habitat models (generalized additive models) in the associated article are included.

## Keywords
passive acoustic monitoring; odontocetes; sperm whale; killer whale; long-finned pilot whale; beaked whales; Southern Ocean; South Shetland Islands; Antarctic Peninsula; sea ice; habitat models; eddy kinetic energy; finite-size Lyapunov exponents

## Methods (for the form)
Recordings were made with High-frequency Acoustic Recording Packages (HARPs). EI and KGI were duty-cycled (5 of every 6 min; 10 of every 13.33 min) and CI recorded continuously. Sperm whale, pilot whale, beaked whale and killer whale signals were detected and verified by analysts as described in the article [cite]. Detections were converted to presence in 5-min bins aligned to the UTC clock (a bin is present if any detection overlaps it) and to daily presence minutes. Environmental variables were extracted from the Copernicus GLOBAL_MULTIYEAR_PHY_001_030 reanalysis (daily, 1/12°), AVISO+ FSLE (daily), and AMSR2 ASI sea-ice concentration (University of Bremen, 6.25 km), and averaged over all ocean grid cells within ±20 km of each recorder. Temperature, salinity and EKE were averaged over three depth layers with thickness weights. EKE was computed per grid cell from velocity deviations from that cell's reference-period mean and then averaged. Model bins are consecutive 4-day bins (2-day for killer whales); anomalies are deviations from a smoothed monthly climatology over each site's reference period. Full details are in the article.

## Usage notes
CSV files, readable with any spreadsheet or statistics software. Presence is acoustic presence (vocal activity within detection range), not abundance. Sites were recorded in different years, so site and year effects are confounded. BW37 and BW58 are signal types, not species. See README.md for column definitions and units.

## Funding
- U.S. National Science Foundation: award 2427458
- International Whaling Commission; IWC Southern Ocean Research Partnership (Project SR6712)
- University of California San Diego Academic Senate
- Consejo Nacional de Investigaciones Científicas y Técnicas (CONICET)
- Whale and Dolphin Conservation

## Related works
- Primary article: [npj Acoustics DOI when available]
- Software: GitHub https://github.com/nposdalj/south-shetland-odontocete-habitat; [Zenodo DOI]

## Licence
Dryad publishes all data under CC0 1.0. See the AVISO+ note in the checklist below.

## Checklist before submitting
- [ ] Add ORCIDs for all authors (Dryad asks for them, and the corresponding author must log in with ORCID).
- [x] AVISO+ licence checked 2026-12-03 (AVISO License Agreement, Issue 20). Box-averaged daily FSLE and orientation are a "Derivative Work" (Section 1d). Section 2.1 permits sharing Adapted Material for any purpose. Section 3.1 requires attribution (product, producer, DOI, link to the licence, note of modification), which README.md now includes. Section 3.2 restricts only mass redistribution of the original unmodified files and explicitly does not restrict derived products or supplementary data accompanying a publication. The FSLE columns can stay. Copernicus Marine and Bremen AMSR2 also allow sharing derived products with attribution.
- [ ] Choose "private for peer review" so reviewers get a link before publication, then link the article DOI after acceptance.
- [ ] Check whether the UC Dryad membership covers the data publication charge (UC campuses are institutional members as far as I know).
- [ ] Upload: README.md (from README_dryad.md), sites.csv, presence_5min.csv, presence_daily.csv, environment_daily.csv, model_bins_*.csv (all in final_scripts_odontocetes/outputs/10_dryad/).
- [x] Dryad DOI reserved 2026-12-03: 10.5061/dryad.r7sqv9sw3 (private for peer review); added to the manuscript Data availability and README. Upload the updated README.md (now with the DOI) to Dryad. Release for curation when the article is accepted.
