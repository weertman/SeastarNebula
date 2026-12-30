# SeastarNebula

Analysis code and curated inputs for a study of sunflower sea star
(*Pycnopodia helianthoides*) survey encounters, body-size distributions,
eelgrass-associated habitat patterns, larval settlement experiments, and
historical ShoreZone habitat context in the Salish Sea.

![Sunflower sea star in eelgrass habitat](docs/assets/pycnopodia_eelgrass_adam_obaza.jpg)

Photo: Adam Obaza.

The repository holds the reproducible Python and R analysis scripts, curated
input tables, offline public-domain basemaps, figures, captions, statistical
summaries, supplemental tables, and environment specification behind the revised
manuscript. It is not an archive of exploratory work or private review drafts.

## Scope

Three lines of evidence:

1. **Field surveys.** Where sunflower sea stars were encountered across the
   Salish Sea, how encounter counts varied with site-level eelgrass presence,
   basin, transect habitat, and depth bin after accounting for site and dive
   nesting, and how body-size distributions differed among habitats and within
   sites.
2. **Exploratory historical habitat context.** How site-level encounter patterns
   relate to Washington State DNR ShoreZone shoreline attributes (1994–2000
   ground-condition mapping, published 2001), including mapped *Zostera* classes
   and shoreline exposure, and how ShoreZone eelgrass classes agree with
   survey-recorded eelgrass.
3. **Laboratory larval settlement experiments.** How *P. helianthoides* larvae
   responded to coralline algae, living adult eelgrass tissues, decomposing
   (brown/necrotic) eelgrass leaves, simulated wrack, eelgrass seedlings, and
   filtered-seawater controls across four experiments (including a 24 h / 72 h
   choice assay).

Field survey results describe observational associations rather than causal
effects of eelgrass on abundance. ShoreZone biotic layers are non-contemporaneous
historical habitat context that overlap the same Whidbey Basin hotspot sites and
are therefore non-independent exploratory context.

## Key results

- **Survey dataset:** Across the analyzed Salish Sea scope (excluding Queen
  Charlotte Strait), **3,978** survey habitat-depth bins (**848.0** survey
  hours) spanned **133** sites, **9** basins, **6** habitat types, and **777**
  unique site-date dive clusters, yielding **2,651** observed *P. helianthoides*
  (85.3% zero-count bins; site-level total-effort encounter rates
  **0.00–34.23** individuals hr⁻¹).
- **Primary unified count GLMM (`code/field_glmm_analysis.R`):** In the primary
  effort-offset negative-binomial (`nbinom2`) GLMM with nested
  `(1 | SiteName) + (1 | DiveID)` random intercepts, maximum-likelihood
  dispersion (θ = 1.13), and fixed effects for `SiteHasEelgrass`, `Basin`,
  `HabitatType`, and `DepthBin` (3,963 bins after excluding 15 zero-count
  `Sponge Garden` bins), surveys at sites with recorded eelgrass had an
  incidence-rate ratio of **IRR = 2.91** (95% CI **1.33–6.38**, **p = 0.008**;
  `DHARMa` dispersion *p* = 0.672, zero-inflation *p* = 0.496).
- **Geographic concentration and sensitivity:** Observed counts were heavily
  concentrated in Whidbey Basin eelgrass-recorded sites (6 sites accounted for
  1,940/2,651 stars = 73.2%; top 4 Whidbey sites = 72.8%). A formal
  `Whidbey × SiteHasEelgrass` likelihood-ratio test was strongly significant
  (χ² = 19.26, df = 1, *p* < 0.001): within Whidbey Basin, NB2 **IRR = 34.02**
  (95% CI 3.98–290.51, *p* = 0.001), whereas outside Whidbey Basin the
  site-level association was weak and imprecise (NB2 **IRR = 1.26**, 95% CI
  0.69–2.30, *p* = 0.444). Estimates were robust to temporal/effort covariates
  and NB1 family specifications (NB1 + `DepthBin` IRR = 2.99; compact NB1
  IRR = 2.66; post-hoc Whidbey-specific variance/dispersion IRR = 1.41,
  *p* = 0.169; legacy fixed-α NB GLM bridge IRR = 4.28). Transect-level
  `Eelgrass` habitat itself did not exceed `Natural Reef` after controlling for
  site status (IRR = 0.75, *p* = 0.327).
- **Body-size patterns:** Across **1,954** positive ray-to-ray diameter
  measurements from **48** sites (73.7% of counted stars; 81.0% ≤ 25 cm),
  mixed-effects `log(Length)` GLMMs (`(1 | SiteName)`, basin-adjusted) showed
  that individuals observed inside eelgrass transects (*n* = 142 across 6 sites,
  median **10.0 cm**) were significantly smaller than those on Natural Reef
  (length ratio **2.07**, *p* < 0.001), Artificial Reef (**1.86**, *p* < 0.001),
  and Soft Bottom (**1.70**, *p* < 0.001). Within-site paired measurements at
  Beverly Beach confirmed smaller sizes in eelgrass (median 9.0 cm, *n* = 75)
  than in adjacent habitats (18.0 cm, *n* = 402; Mann-Whitney *p* < 0.001),
  whereas Soft Bottom size did not differ by site-level eelgrass status (length
  ratio 0.82, *p* = 0.503).
- **Exploratory ShoreZone context:** Across 104 complete-case sites (77
  one-hot features), the exploratory random-forest model had modest predictive
  accuracy (5-fold CV *R*² = **0.104 ± 0.263**, Pearson *r* = 0.291,
  *p* = 0.003), with continuous mapped eelgrass as the top permutation-loss
  feature (0.292 ± 0.065). Binary agreement between ShoreZone mapped *Zostera*
  and survey-recorded eelgrass across 104 matched sites was **67.3%**
  (sensitivity 59.4%, specificity 70.8%, **Cohen's κ = 0.282**, *p* = 0.005).
- **Larval settlement experiments:** Living adult eelgrass leaves induced high
  larval attachment (68.9%) but minimal settlement (4.4%, vs 70.5% on coralline
  algae and 0.0% in MFSW control; exact Fisher Holm *p* < 0.001 for coralline vs
  green leaves/MFSW). In contrast, decomposing (necrotic/brown) eelgrass leaves,
  simulated wrack, and eelgrass seedlings triggered substantial settlement, and
  in the Experiment 4 choice assay at 72 h, **79.3%** (23/29) of leaf settlers
  chose brown over green eelgrass (exact binomial *p* = 0.002; 3-substrate
  multinomial *p* < 0.001; jar-RE GLMM *p* = 0.043).

Full model tables, diagnostics, and summaries are tracked in:

- [Survey & GLMM statistics report](outputs/publication_figures/stats/diver_stats_report.md)
- [Length distribution-shape report](outputs/publication_figures/stats/diver_length_distribution_shape_report.md)
- [Settlement statistics recreation summary](outputs/publication_figures/stats/settlement_stats_recreation.md)
- [Supplemental statistical tables (Markdown)](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables.md)
- [Supplemental statistical tables (compiled PDF)](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables_doc_friendly.pdf)

## Manuscript status

The revised manuscript is under review at *PLOS ONE*. Manuscript prose,
correspondence, and journal submission packages are maintained outside this
public repository; only the reproducible code, curated inputs, figures,
captions, statistical outputs, and supplemental tables are tracked here.

## Figures and tables

Submission-ready 300 DPI LZW RGB TIFFs are in
[`outputs/publication_figures/submission/`](outputs/publication_figures/submission/),
PNG/PDF source exports in
[`outputs/publication_figures/sources/`](outputs/publication_figures/sources/),
and publication captions in
[`outputs/publication_figures/captions.md`](outputs/publication_figures/captions.md).

### Main figures

| Figure | Source | Submission | Build script |
|---|---|---|---|
| Fig 1. Survey sites and encounter rates | [PNG](outputs/publication_figures/sources/Fig1_site_map.png) / [PDF](outputs/publication_figures/sources/Fig1_site_map.pdf) | [TIFF](outputs/publication_figures/submission/Fig1.tif) | [`figure_1_site_map.py`](code/figure_1_site_map.py) |
| Fig 2. Encounter rates by habitat and body-size distributions | [PNG](outputs/publication_figures/sources/Fig2_habitat_eelgrass_size.png) / [PDF](outputs/publication_figures/sources/Fig2_habitat_eelgrass_size.pdf) | [TIFF](outputs/publication_figures/submission/Fig2.tif) | [`figure_2_habitat_eelgrass_size.py`](code/figure_2_habitat_eelgrass_size.py) |
| Fig 3. Encounter rates by Salish Sea basin and eelgrass status | [PNG](outputs/publication_figures/sources/Fig3_basin_eelgrass_encounter_rate.png) / [PDF](outputs/publication_figures/sources/Fig3_basin_eelgrass_encounter_rate.pdf) | [TIFF](outputs/publication_figures/submission/Fig3.tif) | [`figure_3_basin_eelgrass_encounter_rate.py`](code/figure_3_basin_eelgrass_encounter_rate.py) |
| Fig 4. ShoreZone predictors and site encounter rates | [PNG](outputs/publication_figures/sources/Fig4_shorezone.png) / [PDF](outputs/publication_figures/sources/Fig4_shorezone.pdf) | [TIFF](outputs/publication_figures/submission/Fig4.tif) | [`figure_4_shorezone.py`](code/figure_4_shorezone.py) |
| Fig 5. Larval settlement experiments and imagery | [PNG](outputs/publication_figures/sources/Fig5_settlement_experiments.png) / [PDF](outputs/publication_figures/sources/Fig5_settlement_experiments.pdf) | [TIFF](outputs/publication_figures/submission/Fig5.tif) | [`figure_5_settlement_experiments.py`](code/figure_5_settlement_experiments.py) |

### Supporting figures

| Figure | Source | Submission | Build script |
|---|---|---|---|
| S1 Fig. Unified NB2 GLMM sensitivity, basin rates, and KS CIs | [PNG](outputs/publication_figures/sources/S1_survey_statistical_summary.png) / [PDF](outputs/publication_figures/sources/S1_survey_statistical_summary.pdf) | [TIFF](outputs/publication_figures/submission/S1_Fig.tif) | [`supplemental_figure_1_survey_statistical_summary.py`](code/supplemental_figure_1_survey_statistical_summary.py) |
| S2 Fig. Individual size ECDFs by habitat and site eelgrass status | [PNG](outputs/publication_figures/sources/S2_length_distribution_by_habitat_eelgrass_status.png) / [PDF](outputs/publication_figures/sources/S2_length_distribution_by_habitat_eelgrass_status.pdf) | [TIFF](outputs/publication_figures/submission/S2_Fig.tif) | [`supplemental_figure_2_length_by_habitat_eelgrass_status.py`](code/supplemental_figure_2_length_by_habitat_eelgrass_status.py) |
| S3 Fig. ShoreZone vs survey-recorded eelgrass agreement | [PNG](outputs/publication_figures/sources/S3_shorezone_vs_diver_eelgrass.png) / [PDF](outputs/publication_figures/sources/S3_shorezone_vs_diver_eelgrass.pdf) | [TIFF](outputs/publication_figures/submission/S3_Fig.tif) | [`supplemental_figure_3_shorezone_vs_diver_eelgrass.py`](code/supplemental_figure_3_shorezone_vs_diver_eelgrass.py) |
| S4 Fig. ShoreZone mapped *Zostera* categories and encounter rates | [PNG](outputs/publication_figures/sources/S4_Fig_continuous_eelgrass_encounter_map.png) / [PDF](outputs/publication_figures/sources/S4_Fig_continuous_eelgrass_encounter_map.pdf) | [TIFF](outputs/publication_figures/submission/S4_Fig.tif) | [`supplemental_figure_4_continuous_eelgrass_map.py`](code/supplemental_figure_4_continuous_eelgrass_map.py) |
| S5 Fig. Survey effort and Salish Sea sub-basin map | [PNG](outputs/publication_figures/sources/S5_Fig_effort_basin_map.png) / [PDF](outputs/publication_figures/sources/S5_Fig_effort_basin_map.pdf) | [TIFF](outputs/publication_figures/submission/S5_Fig.tif) | [`supplemental_figure_5_effort_basin_map.py`](code/supplemental_figure_5_effort_basin_map.py) |
| S6 Fig. Extended NB1 GLMM, variance-structure, and Whidbey diagnostics | [PNG](outputs/publication_figures/sources/S6_Fig_glmm_sensitivity_whidbey_suite.png) | [TIFF](outputs/publication_figures/submission/S6_Fig.tif) | Pre-rendered; stats in [`field_glmm_analysis.R`](code/field_glmm_analysis.R) |

### Tables

- **Main-text Table 1 (Settlement experimental details):** [`table_settlement_experimental_details.csv`](outputs/publication_figures/supplemental_tables/table_settlement_experimental_details.csv) / [Markdown](outputs/publication_figures/supplemental_tables/table_settlement_experimental_details.md)
- **Supporting Information Tables `S Table 1`–`S Table 9B` (plus machine-readable settlement audit tables `table_s10a` / `table_s10b`):**
  - Compiled [Markdown](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables.md) and multi-page [PDF](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables_doc_friendly.pdf)
  - Individual CSVs in [`outputs/publication_figures/supplemental_tables/`](outputs/publication_figures/supplemental_tables/):
    - `S Table 1`: [`table_s1_survey_analysis_input_summary.csv`](outputs/publication_figures/supplemental_tables/table_s1_survey_analysis_input_summary.csv)
    - `S Table 2`: [`table_s2_count_model_eelgrass_association.csv`](outputs/publication_figures/supplemental_tables/table_s2_count_model_eelgrass_association.csv)
    - `S Table 3`: [`table_s3_primary_count_model_terms.csv`](outputs/publication_figures/supplemental_tables/table_s3_primary_count_model_terms.csv)
    - `S Table 4`: [`table_s4_descriptive_cells_and_sparse_flags.csv`](outputs/publication_figures/supplemental_tables/table_s4_descriptive_cells_and_sparse_flags.csv)
    - `S Table 5`: [`table_s5_length_distribution_shape_tests.csv`](outputs/publication_figures/supplemental_tables/table_s5_length_distribution_shape_tests.csv)
    - `S Table 6A–6B`: [`table_s6a_shorezone_model_summary.csv`](outputs/publication_figures/supplemental_tables/table_s6a_shorezone_model_summary.csv), [`table_s6b_shorezone_top_prediction_loss_features.csv`](outputs/publication_figures/supplemental_tables/table_s6b_shorezone_top_prediction_loss_features.csv)
    - `S Table 7A–7C`: [`table_s7a_shorezone_fig4b_group_summary.csv`](outputs/publication_figures/supplemental_tables/table_s7a_shorezone_fig4b_group_summary.csv), [`table_s7b_shorezone_fig4b_tests.csv`](outputs/publication_figures/supplemental_tables/table_s7b_shorezone_fig4b_tests.csv), [`table_s7c_shorezone_eelgrass_agreement_tests.csv`](outputs/publication_figures/supplemental_tables/table_s7c_shorezone_eelgrass_agreement_tests.csv)
    - `S Table 8A–8C`: [`table_s8a_glmm_family_dharma_diagnostics.csv`](outputs/publication_figures/supplemental_tables/table_s8a_glmm_family_dharma_diagnostics.csv), [`table_s8b_basin_eelgrass_interaction_lrt.csv`](outputs/publication_figures/supplemental_tables/table_s8b_basin_eelgrass_interaction_lrt.csv), [`table_s8c_site_concentration_summary.csv`](outputs/publication_figures/supplemental_tables/table_s8c_site_concentration_summary.csv)
    - `S Table 9A–9B`: [`table_s9a_length_glmm_models.csv`](outputs/publication_figures/supplemental_tables/table_s9a_length_glmm_models.csv), [`table_s9b_within_site_paired_lengths.csv`](outputs/publication_figures/supplemental_tables/table_s9b_within_site_paired_lengths.csv)
    - Settlement exact/multinomial audit CSVs: [`table_s10a_settlement_exp1_exact_tests.csv`](outputs/publication_figures/supplemental_tables/table_s10a_settlement_exp1_exact_tests.csv), [`table_s10b_settlement_exp4_choice_multinomial.csv`](outputs/publication_figures/supplemental_tables/table_s10b_settlement_exp4_choice_multinomial.csv)
  - Static PNG/PDF/TIFF renderings in [`outputs/publication_figures/supplemental_tables/table_figures/`](outputs/publication_figures/supplemental_tables/table_figures/)

## Quick start

Python 3.11 and R 4.5+ (`glmmTMB`, `DHARMa`, `geopandas`) in a Conda
environment. From the repository root:

```bash
conda env create -f code/environment.yml
./scripts/build_publication_outputs
```

The build script resolves `conda` from `CONDA_BIN` or `PATH` and defaults to the
`seastar_nebula` environment. Override either:

```bash
CONDA_BIN=/path/to/conda ENV_NAME=my_environment ./scripts/build_publication_outputs
```

[`scripts/run_pipeline`](scripts/run_pipeline) is a compatibility wrapper for the
same build. See [`ENVIRONMENT.md`](ENVIRONMENT.md) for package verification and
individual component commands.

All map figures (`Fig 1`, `S4 Fig`, `S5 Fig`) render **offline** using the
bundled Public Domain (CC0) Natural Earth 1:10m GeoPackages in
[`data/basemaps/`](data/basemaps/) — no network access or external tile servers
are required. Because `code/environment.yml` uses version lower bounds rather
than a lockfile, newly solved environments may differ slightly in package
patch versions.

## Data and conventions

### Survey inputs

- [`data/PycnoCountCLean_12_31_2025.csv`](data/PycnoCountCLean_12_31_2025.csv):
  survey habitat-depth bin counts, effort, habitat, depth bin, basin, date, and
  site identifiers.
- [`data/PycnoLengthCLean_12_31_2025.csv`](data/PycnoLengthCLean_12_31_2025.csv):
  individual ray-to-ray diameter records (cm).
- [`data/Site_LatLong.csv`](data/Site_LatLong.csv): canonical coordinate table
  used for maps and spatial joins.
- [`data/basemaps/`](data/basemaps/): Public Domain (CC0) Natural Earth 1:10m
  vector basemaps (land, borders, state/province lines) clipped to the Northeast
  Pacific (`README.md` inside directory documents provenance and license).

The raw count table contains 3,998 rows across 139 sites and 10 basins. Excluding
Queen Charlotte Strait and requiring complete site, basin, habitat, and positive
survey effort yields **3,978** bins across **133** sites, **9** basins, and
**777** unique site-date dive clusters (audited in
[`diver_stats_input_audit.csv`](outputs/publication_figures/stats/diver_stats_input_audit.csv)
and [`diver_survey_duration_audit.csv`](outputs/publication_figures/stats/diver_survey_duration_audit.csv)).
See [`docs/DATA_NOTES.md`](docs/DATA_NOTES.md) for the data contract and caveats.

**Coordinate handling and privacy:** `data/Site_LatLong.csv` is the canonical
coordinate table tracked for mapping reproducibility. Because *P. helianthoides*
is listed as threatened under the U.S. Endangered Species Act, confirm
data-provider sharing terms before republishing exact locations. All internal
coordinate-review tables and per-site QC exports live under the ignored
`outputs/publication_figures/qc/` tree (and `diver_fig1_site_summary.csv` is
likewise ignored) so unvetted or sensitive coordinate products are never
committed to GitHub.

### Definitions and statistical inference

- **Eelgrass at site (`SiteHasEelgrass`)** means at least one survey bin at that
  site had `HabitatType == "Eelgrass"`. It is a site-level indicator and does
  not imply every transect at the site was inside an eelgrass meadow.
- **Encounter rate** for descriptive figures is total *P. helianthoides* counted
  divided by total survey effort in hours (`total_pycno / total_hours`).
- **Count models** model raw transect counts with `offset(log(SurveyHours))`
  rather than modeling ratios. Primary inference uses `glmmTMB` NB2 GLMMs with
  `(1 | SiteName) + (1 | DiveID)` random intercepts and MLE dispersion
  (`code/field_glmm_analysis.R`), verified with `DHARMa` residual dispersion and
  zero-inflation tests and complemented by NB1, heterogeneous-variance,
  leave-one-site-out, top-site exclusion, and Whidbey-interaction diagnostics.
- **Body-size models** use mixed-effects `log(Length)` GLMMs with
  `(1 | SiteName)` random intercepts, within-site paired habitat comparisons,
  and site-cluster bootstrap/permutation distribution-shape tests because
  measured individuals are clustered within sites.
- Legacy script/file names may contain `diver`; manuscript-facing prose uses
  `survey`.

### ShoreZone inputs

The Washington State DNR ShoreZone FileGDB is not tracked. The repository tracks
source metadata in [`data/state_DNR_ShoreZone/`](data/state_DNR_ShoreZone/) plus
the three minimal derived inputs read by the publication scripts:

- [`site_shorezone_pycno_summary.csv`](outputs/15_shorezone_site_analysis/site_shorezone_pycno_summary.csv)
- [`shorezone_ZOS_UNIT_proportions.csv`](outputs/15_shorezone_site_analysis/shorezone_ZOS_UNIT_proportions.csv)
- [`feature_importance_permutation.csv`](outputs/16_shorezone_recovery_analysis/feature_importance_permutation.csv)

The upstream script [`code/15_shorezone_site_analysis.py`](code/15_shorezone_site_analysis.py)
assigns each survey site the nearest ShoreZone segment within 3 km
(nearest-segment attributes rather than 250 m buffer summaries).

### Settlement experiment inputs

[`data/settlement_experiments/`](data/settlement_experiments/) holds the tracked
data for the four larval settlement experiments:

- `experimental_details.csv`: design parameters (main-text Table 1).
- `summary_inputs/`: normalized treatment means and standard errors.
- `rdata_exports/`: CSV exports of the replicate-level source R data frames.
- `images/`: Figure 5E settlement photographs.

[`code/settlement_experiments.py`](code/settlement_experiments.py) reads these
tracked CSV exports, fits binomial GLMs and trimmed-team Tukey contrasts, runs
Experiment 1 exact Fisher/Holm and profile LRT tests (resolving complete
separation in the all-zero MFSW control), and evaluates Experiment 4 mutually
exclusive choice fates via exact binomial and 3-substrate Monte Carlo
multinomial tests. Jar-random-effect binomial GLMM audits are additionally
computed in [`code/field_glmm_analysis.R`](code/field_glmm_analysis.R). The raw
binary RData workspace is not tracked; the CSV exports in `rdata_exports/` are
the public reproducibility boundary.

## Layout

```text
SeastarNebula/
├── code/
│   ├── field_glmm_analysis.R             # unified glmmTMB + DHARMa count & length GLMMs
│   ├── diver_only_stats_for_report.py    # survey audits, GLM bridge, R GLMM driver
│   ├── length_distribution_shape_stats_for_report.py
│   ├── settlement_experiments.py         # settlement GLMs, exact Fisher/LRT & multinomial tests
│   ├── figure_*.py                       # main figure builders (Fig 1–Fig 5)
│   ├── supplemental_figure_*.py          # supporting figure builders (S1–S5 Fig)
│   ├── 15_shorezone_site_analysis.py     # upstream ShoreZone spatial join (requires FileGDB)
│   ├── 16_shorezone_recovery_analysis.py # upstream ShoreZone RF model
│   ├── environment.yml                   # Conda Python 3.11 + R 4.5+ specification
│   ├── utils.py
│   └── shorezone_utils.py
├── data/
│   ├── basemaps/                         # Public Domain (CC0) Natural Earth 1:10m GeoPackages
│   ├── paua_shapefiles_for_region_boundaries/
│   ├── settlement_experiments/
│   ├── state_DNR_ShoreZone/              # metadata only; FileGDB not tracked
│   └── PycnoCountCLean_12_31_2025.csv, PycnoLengthCLean_12_31_2025.csv, Site_LatLong.csv
├── docs/
│   ├── DATA_NOTES.md
│   └── assets/pycnopodia_eelgrass_adam_obaza.jpg
├── scripts/
│   ├── build_publication_outputs
│   ├── run_pipeline
│   ├── analysis/
│   └── tables/
├── tests/
│   └── test_settlement_experiments.py
└── outputs/
    ├── 15_shorezone_site_analysis/
    ├── 16_shorezone_recovery_analysis/
    └── publication_figures/
        ├── captions.md
        ├── sources/                      # PNG & PDF figure exports (Fig 1–5, S1–S6 Fig)
        ├── submission/                   # 300 DPI LZW RGB TIFFs (Fig 1–5, S1–S6 Fig)
        ├── stats/                        # GLMM, survey, length, & settlement CSV/MD/JSON outputs
        └── supplemental_tables/          # S Tables CSVs, Markdown, PDF, & table_figures/
```

The publication build runs survey audits and unified `glmmTMB` models, length
distribution-shape analyses, main and supporting figures, settlement analyses,
ShoreZone summaries, and supplemental-table builders. The numbered upstream
ShoreZone scripts (`15_*`, `16_*`) require the untracked ShoreZone FileGDB and
are not run by `./scripts/build_publication_outputs`.

## Rebuilding individual components

```bash
conda run -n seastar_nebula Rscript code/field_glmm_analysis.R .
conda run -n seastar_nebula python code/diver_only_stats_for_report.py
conda run -n seastar_nebula python code/figure_1_site_map.py
conda run -n seastar_nebula python code/figure_5_settlement_experiments.py
conda run -n seastar_nebula python scripts/tables/build_supplemental_statistical_tables.py
conda run -n seastar_nebula python scripts/tables/build_supplemental_table_figures.py
conda run -n seastar_nebula python scripts/tables/build_doc_friendly_supplemental_tables.py
```

Statistical outputs are written to
[`outputs/publication_figures/stats/`](outputs/publication_figures/stats/).
Intermediate QC tables and internal ShoreZone checks are written under the
ignored `outputs/publication_figures/qc/` tree.

## Tests

```bash
conda run -n seastar_nebula python -m unittest discover -s tests -v
```

The test suite verifies the tracked settlement CSV export inventory, recreated
binomial GLMs and Tukey contrasts, Figure 5 data integrity and photo assets,
and Figure 5 rendering. The raw-RData export test automatically skips when the
excluded source workspace is absent, so `unittest` passes cleanly (exit code
`0`) on a fresh public clone.

## Reproducibility

The repository rebuilds the unified GLMMs, survey/length/settlement statistics,
main figures (`Fig 1`–`Fig 5`), supporting figures (`S1 Fig`–`S5 Fig`), and
supplemental tables offline from tracked inputs. Known boundaries:

1. **ShoreZone FileGDB:** The third-party Washington State DNR ShoreZone
   FileGDB is not redistributed here; regenerating the three tracked ShoreZone
   derived CSVs requires obtaining that geodatabase from WA DNR.
2. **Settlement raw RData workspace:** Regenerating the CSVs in
   `data/settlement_experiments/rdata_exports/` requires the excluded binary R
   workspace; all downstream settlement analyses and Figure 5 run directly from
   the tracked CSV exports.
3. **S6 Fig:** The four-panel extended NB1 sensitivity diagnostic figure
   (`S6_Fig.tif` / `S6_Fig_glmm_sensitivity_whidbey_suite.png`) is tracked as a
   pre-rendered figure asset; its underlying extended NB1, heterogeneous-variance,
   and relabeling statistics are refreshed reproducibly by
   [`code/field_glmm_analysis.R`](code/field_glmm_analysis.R) into
   [`glmm_extended_sensitivity_suite.csv`](outputs/publication_figures/stats/glmm_extended_sensitivity_suite.csv).
4. **Environment pinning:** `code/environment.yml` specifies minimum package
   versions rather than a platform-specific lockfile.

Generated figures, captions, statistical tables, and supplemental tables are
tracked; internal QC outputs, exploratory scripts/outputs, the ShoreZone
FileGDB, raw camera archives, caches, logs, co-author review briefs, and
manuscript working trees are excluded via `.gitignore`.

## Citation and license

No open-source license is currently applied, so default copyright applies until
publication terms, third-party data terms, and final citation metadata are
finalized. Natural Earth basemap vectors in `data/basemaps/` are Public Domain
(CC0).
