# SeastarNebula Data Notes

Last updated: 2026-12-30.

These notes summarize the canonical data files used by the SeastarNebula analysis code and document data-contract decisions, spatial inputs, and known caveats for reproducible reruns.

## Canonical tracked files

- `data/PycnoCountCLean_12_31_2025.csv` — survey habitat-depth bin counts, survey duration, habitat, depth bin, basin, date, and site identifiers.
- `data/PycnoLengthCLean_12_31_2025.csv` — individual ray-to-ray diameter records (cm).
- `data/Site_LatLong.csv` — canonical site coordinate table used for maps and spatial joins.
- `data/basemaps/` — clipped public-domain (CC0) Natural Earth 1:10m GeoPackages (`ne_10m_land_westcoast.gpkg`, `ne_10m_admin0_borders_westcoast.gpkg`, `ne_10m_admin1_lines_westcoast.gpkg`) used for offline rendering of Figs 1, S4, and S5.
- `data/paua_shapefiles_for_region_boundaries/` — Salish Sea sub-basin boundary linework used in S5 Fig.
- `data/settlement_experiments/` — experimental design metadata (`experimental_details.csv`), summary tables (`summary_inputs/`), exported R data frames (`rdata_exports/`), and Figure 5 microscopy/settlement photographs (`images/`).
- `data/state_DNR_ShoreZone/` — Washington State DNR ShoreZone source metadata (`dnr_shorezone_metadata.html`, `dnr_shorezone_metadata.xml`; the raw FileGDB payload is not tracked).

## Count-data summary

Raw table (`data/PycnoCountCLean_12_31_2025.csv`):

- Rows: 3,998; unique surveyed sites: 139; basins: 10; habitat types: 6; total *Pycnopodia* counted: 2,654; total survey effort: 51,060 minutes (851.0 hours).
- Parsed date range after fixing the known `/0204` -> `/2024` typo: 2020-07-04 to 2026-08-06 (1 remaining blank/unparseable date; temporal sensitivity models restrict to 2022–2025 valid dates).

Analyzed Salish Sea scope (excluding Queen Charlotte Strait and requiring non-missing site, basin, habitat, and positive survey duration; audited in `outputs/publication_figures/stats/diver_stats_input_audit.csv` and `diver_survey_duration_audit.csv`):

- Survey habitat-depth bins (rows): **3,978**
- Unique surveyed sites: **133** (34 with eelgrass recorded in ≥ 1 bin; 99 without)
- Unique site-date dive clusters (`DiveID`): **777** (median 4, max 24 bins/dive)
- Basins: **9** (`Admiralty Inlet`, `Central`, `Hood Canal`, `Howe Sound`, `San Juan`, `South`, `Strait of Georgia`, `Strait of Juan de Fuca`, `Whidbey`)
- Survey-level habitat categories: **6** (`Artificial Reef`, `Eelgrass`, `Kelp Forest`, `Natural Reef`, `Soft Bottom`, `Sponge Garden`). `Sponge Garden` had 0 *P. helianthoides* across 15 bins and is excluded from the primary NB2 count GLMM (**3,963** bins, 133 sites, 777 dives) to prevent complete separation; pooled-habitat sensitivity checks are included in `code/field_glmm_analysis.R` (`glmm_extended_sensitivity_suite.csv`).
- Total survey effort: **848.0 hours** (bin duration median 10 min; 5th–90th percentile 3–26 min; range 1–118 min).
- Total *P. helianthoides* counted: **2,651** (zero-count bins: **85.3%**; site-level total-effort encounter rate range: **0.00–34.23** individuals hr⁻¹).
- Geographic concentration: Whidbey Basin eelgrass-recorded sites (6 sites) accounted for 1,940 of 2,651 observed stars (**73.2%**); the top 1, 3, 4, and 6 sites accounted for 31.7%, 66.1%, 72.8%, and 78.6%, respectively (`diver_site_concentration_summary.csv`).
- Low-effort basin caveat: `Strait of Georgia` had 1.0 total survey hour across 2 sites (8 bins, 3 stars); sensitivity models excluding Strait of Georgia are reported in S Table 2 and S6 Fig.
- Short-duration and duplicate-row sensitivity: sensitivity models in `code/field_glmm_analysis.R` verify stability after excluding surveys < 5 min and after excluding exact duplicate raw rows (`glmm_extended_sensitivity_suite.csv`).

## Length-data summary

Raw table (`data/PycnoLengthCLean_12_31_2025.csv`):

- Rows: 5,511; positive-length individuals: 1,957 (1 remaining non-numeric entry; zero-length rows represent no-observation records, not zero-sized animals).

Analyzed Salish Sea scope (excluding Queen Charlotte Strait):

- Positive individual ray-to-ray diameter measurements: **1,954** (73.7% of 2,651 counted stars; habitat measurement rates audited in `diver_missing_length_audit.csv`) across **48** sites (1,698 individuals across 17 sites with eelgrass recorded; 256 across 31 sites without eelgrass; 142 directly within eelgrass transects across 6 sites).
- Overall size range: 1 to 85 cm; 81.0% (1,583/1,954) were ≤ 25 cm (approximate diameter at reproductive maturity). Within eelgrass transects, median diameter was 10.0 cm (IQR 7.0–15.8 cm; 54.2% ≤ 10 cm; 74.6% ≤ 15 cm; 97.9% in the Shallow depth bin).

## Site coordinates and privacy handling

From `data/Site_LatLong.csv`:

- Rows: 240 unique coordinate entries (includes unsurveyed candidate sites alongside surveyed sites).
- One longitude is positive in the source table; mapping scripts automatically flip positive longitudes negative.
- Exact joins between count-table site names and `Site_LatLong.csv` do not cover every surveyed site. Any supplemental coordinate-review tables or per-site QC tables live exclusively under the `.gitignore`-excluded `outputs/publication_figures/qc/` tree (and `outputs/publication_figures/stats/diver_fig1_site_summary.csv` is likewise excluded from version control) so unvetted or sensitive intermediate coordinate files are not exposed on GitHub.
- Because *Pycnopodia helianthoides* is listed as threatened under the U.S. Endangered Species Act, downstream users should respect provider data-sharing terms before redistributing site-level coordinates.

## Basemap and ShoreZone spatial data

- **Offline CC0 basemaps (`data/basemaps/`):** Natural Earth 1:10m land polygons, international borders, and state/province lines clipped to the Northeast Pacific (`lon -136 to -112, lat 29 to 58`). Public Domain (CC0), requiring no external tile downloads during rendering.
- **ShoreZone (`data/state_DNR_ShoreZone/` and `outputs/15_shorezone_site_analysis/`, `outputs/16_shorezone_recovery_analysis/`):** Washington State DNR ShoreZone biotic layers reflect 1994–2000 ground conditions (published 2001). The upstream script `code/15_shorezone_site_analysis.py` assigns each site the nearest ShoreZone segment within `MAX_DISTANCE_M = 3000` m (nearest-segment attributes rather than 250 m buffer summaries). Because the raw FileGDB is not tracked, publication scripts read the three tracked derived CSVs (`site_shorezone_pycno_summary.csv`, `shorezone_ZOS_UNIT_proportions.csv`, and `feature_importance_permutation.csv`).
