# SeastarNebula

Analysis code and curated inputs for a study of sunflower sea star
(*Pycnopodia helianthoides*) survey encounters, body-size distributions,
eelgrass-associated habitat patterns, larval settlement experiments, and
historical ShoreZone habitat context in the Salish Sea.

![Sunflower sea star in eelgrass habitat](docs/assets/pycnopodia_eelgrass_adam_obaza.jpg)

Photo: Adam Obaza.

The repository holds the code, curated input tables, figures, captions,
statistical summaries, and environment specification behind the manuscript. It
is not an archive of exploratory work.

## Scope

Three lines of evidence:

1. **Surveys.** Where sunflower sea stars were encountered, how encounter rates
   varied among basins and habitats, and how body-size distributions differed
   among survey settings.
2. **Historical habitat context.** Whether site-level encounter patterns align
   with Washington State ShoreZone attributes, including mapped eelgrass and
   shoreline exposure.
3. **Larval settlement experiments.** How larvae responded to coralline algae,
   eelgrass tissues, eelgrass-associated material, and controls.

Survey results describe associations, not experimental evidence that eelgrass
caused higher field abundance. ShoreZone biotic layers are not contemporaneous
observations: reported ground-condition dates are 1994–2000, and the inventory
was published in 2001.

## Results

- Encounters were unevenly distributed among surveyed sites, basins, and
  habitats.
- In the primary effort-offset negative-binomial model, surveys at sites where
  eelgrass was recorded had a higher expected encounter rate after adjustment
  for basin and survey-level habitat (IRR 4.28, 95% CI 1.49–12.27).
- A small group of protected or very protected Whidbey Basin sites with
  continuously mapped ShoreZone eelgrass had high encounter rates. This
  historical habitat analysis is exploratory, and the ShoreZone model had modest
  cross-validated performance.
- Settlement experiments found treatment-specific responses to
  eelgrass-associated cues and substrates.

Estimates and uncertainty are reported in the
[survey statistics](outputs/publication_figures/stats/diver_stats_report.md),
[length-distribution report](outputs/publication_figures/stats/diver_length_distribution_shape_report.md),
[settlement statistics](outputs/publication_figures/stats/settlement_stats_recreation.md),
and [supplemental statistical tables](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables.md).

## Manuscript status

A manuscript drawing on these analyses is in preparation. The manuscript text
and submission package are maintained outside this repository; only the figures,
statistics, and tables they cite are tracked here.

## Figures and tables

Submission TIFFs are in
[`outputs/publication_figures/submission/`](outputs/publication_figures/submission/),
PNG and PDF exports in
[`outputs/publication_figures/sources/`](outputs/publication_figures/sources/),
and captions in
[`outputs/publication_figures/captions.md`](outputs/publication_figures/captions.md).

| Figure | Source | Submission | Build script |
|---|---|---|---|
| Fig 1. Map of survey sites and encounter rates | [PNG](outputs/publication_figures/sources/Fig1_site_map.png) / [PDF](outputs/publication_figures/sources/Fig1_site_map.pdf) | [TIFF](outputs/publication_figures/submission/Fig1.tif) | [`figure_1_site_map.py`](code/figure_1_site_map.py) |
| Fig 2. Encounter rates and size distributions | [PNG](outputs/publication_figures/sources/Fig2_habitat_eelgrass_size.png) / [PDF](outputs/publication_figures/sources/Fig2_habitat_eelgrass_size.pdf) | [TIFF](outputs/publication_figures/submission/Fig2.tif) | [`figure_2_habitat_eelgrass_size.py`](code/figure_2_habitat_eelgrass_size.py) |
| Fig 3. Encounter rates by basin and eelgrass status | [PNG](outputs/publication_figures/sources/Fig3_basin_eelgrass_encounter_rate.png) / [PDF](outputs/publication_figures/sources/Fig3_basin_eelgrass_encounter_rate.pdf) | [TIFF](outputs/publication_figures/submission/Fig3.tif) | [`figure_3_basin_eelgrass_encounter_rate.py`](code/figure_3_basin_eelgrass_encounter_rate.py) |
| Fig 4. ShoreZone predictors and protected-exposure encounter rates | [PNG](outputs/publication_figures/sources/Fig4_shorezone.png) / [PDF](outputs/publication_figures/sources/Fig4_shorezone.pdf) | [TIFF](outputs/publication_figures/submission/Fig4.tif) | [`figure_4_shorezone.py`](code/figure_4_shorezone.py) |
| Fig 5. Settlement experiments testing larval responses | [PNG](outputs/publication_figures/sources/Fig5_settlement_experiments.png) / [PDF](outputs/publication_figures/sources/Fig5_settlement_experiments.pdf) | [TIFF](outputs/publication_figures/submission/Fig5.tif) | [`figure_5_settlement_experiments.py`](code/figure_5_settlement_experiments.py) |

Supporting material:

- [S1 Fig: survey statistical summary](outputs/publication_figures/sources/S1_survey_statistical_summary.png)
- [S2 Fig: size distributions by habitat and site eelgrass status](outputs/publication_figures/sources/S2_length_distribution_by_habitat_eelgrass_status.png)
- [S3 Fig: ShoreZone and survey-recorded eelgrass classifications](outputs/publication_figures/sources/S3_shorezone_vs_diver_eelgrass.png)
- [S4 Fig: ShoreZone eelgrass categories and encounter rates](outputs/publication_figures/sources/S4_Fig_continuous_eelgrass_encounter_map.png)
- [S5 Fig: survey effort and basin map](outputs/publication_figures/sources/S5_Fig_effort_basin_map.png)
- [Supporting Tables S1–S10](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables.md)
- [Machine-readable and rendered supplemental tables](outputs/publication_figures/supplemental_tables/)

## Quick start

Python 3.11 in a Conda environment. From the repository root:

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
same build. See [`ENVIRONMENT.md`](ENVIRONMENT.md) for details.

Map figures download CARTO raster tiles during rendering, so rebuilding them
requires network access. `environment.yml` uses version lower bounds rather than
a lockfile, so a newly solved environment is not guaranteed to reproduce outputs
byte for byte.

## Data and conventions

### Survey inputs

- [`data/PycnoCountCLean_12_31_2025.csv`](data/PycnoCountCLean_12_31_2025.csv):
  survey-row counts, effort, habitat, basin, and site identifiers.
- [`data/PycnoLengthCLean_12_31_2025.csv`](data/PycnoLengthCLean_12_31_2025.csv):
  individual length records used for distribution-shape analyses.
- [`data/Site_LatLong.csv`](data/Site_LatLong.csv): coordinates used for maps and
  spatial joins.

The count table contains 3,998 rows, 139 sites, and 10 basins. The manuscript
analysis excludes Queen Charlotte Strait and requires the fields used by the
models, yielding 3,978 rows, 133 sites, and 9 basins. The inclusion audit is in
[`diver_stats_input_audit.csv`](outputs/publication_figures/stats/diver_stats_input_audit.csv).

Dates parse from 2020-07-04 through 2026-08-06 after handling a known typo. The
2026 records and the date/file-name mismatch are open curation questions; do not
infer a narrower survey period from the input filename. See
[`docs/DATA_NOTES.md`](docs/DATA_NOTES.md) for the data contract and known issues.

`Site_LatLong.csv` contains exact site coordinates for a species listed as
threatened under the U.S. Endangered Species Act. Confirm with data providers
that publishing coordinates at this precision is acceptable, or substitute
rounded or generalized locations.

### Definitions and inference

- **Eelgrass at site** means at least one survey row for that site has
  `HabitatType == "Eelgrass"`. It does not mean every transect at the site was
  eelgrass habitat.
- **Encounter rate** is the descriptive number of individuals per survey hour.
  Count models use raw counts with `log(Survey.Time / 60)` as an effort offset
  rather than modeling calculated rates as the response.
- Count-model standard errors are clustered by site. Length analyses use
  site-aware permutation or bootstrap procedures because measurements are
  clustered within sites.
- Legacy filenames may contain `diver`; manuscript-facing language uses `survey`.

### ShoreZone inputs

The Washington State DNR ShoreZone FileGDB is not tracked. The repository keeps
source metadata plus the derived inputs used by the manuscript:

- [`site_shorezone_pycno_summary.csv`](outputs/15_shorezone_site_analysis/site_shorezone_pycno_summary.csv)
- [`shorezone_ZOS_UNIT_proportions.csv`](outputs/15_shorezone_site_analysis/shorezone_ZOS_UNIT_proportions.csv)
- [`feature_importance_permutation.csv`](outputs/16_shorezone_recovery_analysis/feature_importance_permutation.csv)

The preprocessing script assigns each survey site the nearest ShoreZone segment
within 3 km. These products are nearest-segment attributes, not the 250 m buffer
summaries described in older project documentation.

### Settlement experiment inputs

[`data/settlement_experiments/`](data/settlement_experiments/) holds the tracked
data for the settlement analyses:

- `experimental_details.csv`: the four manuscript experiments.
- `summary_inputs/`: normalized mean and standard-error tables used for panel
  reconstruction.
- `rdata_exports/`: CSV exports of the source R objects.
- Figure 5 image assets.

[`code/settlement_experiments.py`](code/settlement_experiments.py) loads these
exports, recreates binomial GLMs and selected contrasts, and writes manuscript
statistics. The original RData workspace is not tracked; the CSV exports are the
public reproducibility boundary.

## Layout

```text
SeastarNebula/
├── code/
│   ├── figure_*.py                       # main figure builders
│   ├── supplemental_figure_*.py          # supporting figure builders
│   ├── diver_only_stats_for_report.py    # effort-offset count models
│   ├── length_distribution_shape_stats_for_report.py
│   ├── settlement_experiments.py         # settlement data and GLMs
│   ├── 15_shorezone_site_analysis.py     # ShoreZone preprocessing
│   ├── 16_shorezone_recovery_analysis.py # ShoreZone modeling
│   ├── utils.py
│   └── shorezone_utils.py
├── data/
│   ├── settlement_experiments/
│   ├── state_DNR_ShoreZone/              # metadata; FileGDB not tracked
│   └── canonical survey CSVs
├── docs/
│   └── DATA_NOTES.md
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
```

The publication build runs survey and length statistics, ShoreZone summaries,
main and supporting figures, settlement analyses, and supplemental-table
builders. The numbered ShoreZone scripts are upstream workflows and are not
executed by the publication build.

## Rebuilding individual components

```bash
conda run -n seastar_nebula python code/diver_only_stats_for_report.py
conda run -n seastar_nebula python code/figure_1_site_map.py
conda run -n seastar_nebula python code/figure_5_settlement_experiments.py
conda run -n seastar_nebula python scripts/tables/build_supplemental_statistical_tables.py
```

Statistics are written to
[`outputs/publication_figures/stats/`](outputs/publication_figures/stats/).
Figure data checks and ShoreZone report summaries are written under the ignored
`outputs/publication_figures/qc/` tree.

## Tests

```bash
conda run -n seastar_nebula python -m unittest discover -s tests -v
```

The suite covers the settlement RData export, recreated GLMs and contrasts,
Figure 5 inputs, and publication outputs. It is not read-only: it regenerates
settlement exports, statistics, and Figure 5 outputs. The RData export test
requires the untracked source workspace and cannot pass from a clean public
clone.

## Reproducibility

The repository rebuilds most publication products from curated inputs, but it is
not a clean-room raw-data reproduction package. Known gaps:

1. The third-party ShoreZone geodatabase is absent. Regenerating the retained
   ShoreZone derivations requires restoring that source; its acquisition URL,
   access terms, and regeneration procedure are not yet recorded.
2. Regenerating the settlement CSV exports requires the untracked R workspace.
   Downstream settlement analyses use the tracked exports.
3. Map rendering fetches external CARTO tiles, and the environment is not locked
   to exact package builds.

Generated figures, captions, statistical reports, and supplemental tables are
tracked. QC products, exploratory history, the ShoreZone FileGDB, caches, logs,
and manuscript working files are excluded.

## Citation and license

No license is currently applied, so default copyright applies and reuse is not
permitted. Citation metadata and a license will be added once the manuscript
target, third-party data terms, and sharing permissions are settled.
