# SeastarNebula

Reproducible publication materials for analyses of sunflower sea star
(*Pycnopodia helianthoides*) survey encounters, body-size distributions,
eelgrass-associated habitat patterns, larval settlement experiments, and
historical ShoreZone habitat context in the Salish Sea.

![Sunflower sea star in eelgrass habitat. Photo: Adam Obaza](docs/assets/pycnopodia_eelgrass_adam_obaza.jpg)

Photo: Adam Obaza.

This repository is the publication-facing analysis surface for the project. It
contains the code, curated input tables, figures, captions, statistical
summaries, and environment specification that support the manuscript; it is not
a complete archive of exploratory work.

## Research scope

The project combines three related lines of evidence:

1. **Surveys:** where sunflower sea stars were encountered, how encounter rates
   varied among basins and habitats, and how body-size distributions differed
   among survey settings.
2. **Historical habitat context:** whether site-level encounter patterns align
   with older Washington State ShoreZone attributes, including mapped eelgrass
   and shoreline exposure.
3. **Larval settlement experiments:** how larvae responded to coralline algae,
   eelgrass tissues, eelgrass-associated material, and controls.

The survey results describe associations, not experimental evidence that
eelgrass caused higher field abundance. ShoreZone biotic layers are also not
contemporaneous field observations: their reported ground-condition dates are
1994–2000, and the inventory was published in 2001.

## Manuscript status

The current manuscript is titled **“Seastar Nebula: Endangered sunflower stars
in the Salish Sea are preferentially associated with eelgrass”** and is being
prepared for submission to **PLOS Biology**.

The manuscript package has been translated from the authoritative DOCX into the
official PLOS LaTeX structure and verified against both the DOCX and source PDF.
It currently includes:

- 151 numbered references in PLOS Vancouver style;
- continuous, left-side line numbering;
- one main table and ten supporting tables;
- five main figures in the order shown below;
- five supporting figures in the order shown below; and
- supporting-figure captions and supporting tables after the references.

All ten figures have PDF and PNG review sources plus flattened RGB,
LZW-compressed 300-dpi TIFF submission files. Five author-supplied metadata
items remain to be completed: corresponding-author designation, author
contributions, funding, competing interests, and data availability.

## Key manuscript results

- Sunflower sea star encounters were unevenly distributed among surveyed sites,
  basins, and habitats.
- In the primary effort-offset negative-binomial model, surveys at sites where
  eelgrass was recorded had a higher expected encounter rate after adjustment
  for basin and survey-level habitat (IRR 4.28, 95% CI 1.49–12.27).
- A small group of protected or very protected Whidbey Basin sites with
  continuously mapped ShoreZone eelgrass had high encounter rates. This
  historical habitat analysis is exploratory; the ShoreZone model had modest
  cross-validated performance.
- Settlement experiments found treatment-specific responses to
  eelgrass-associated cues and substrates.

Detailed estimates and uncertainty are reported in the
[survey statistics](outputs/publication_figures/stats/diver_stats_report.md),
[length-distribution report](outputs/publication_figures/stats/diver_length_distribution_shape_report.md),
[settlement statistics](outputs/publication_figures/stats/settlement_stats_recreation.md),
and [supplemental statistical tables](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables.md).

## Publication outputs

Submission-ready TIFF files are in
[`outputs/publication_figures/submission/`](outputs/publication_figures/submission/).
PNG and PDF source exports are in
[`outputs/publication_figures/sources/`](outputs/publication_figures/sources/),
and manuscript captions are maintained separately in
[`outputs/publication_figures/captions.md`](outputs/publication_figures/captions.md).

### Main figures

| Figure | Source | Submission | Build script |
|---|---|---|---|
| Fig 1. Map of survey sites and encounter rates | [PNG](outputs/publication_figures/sources/Fig1_site_map.png) / [PDF](outputs/publication_figures/sources/Fig1_site_map.pdf) | [TIFF](outputs/publication_figures/submission/Fig1.tif) | [`figure_1_site_map.py`](code/figure_1_site_map.py) |
| Fig 2. Encounter rates and size distributions | [PNG](outputs/publication_figures/sources/Fig2_habitat_eelgrass_size.png) / [PDF](outputs/publication_figures/sources/Fig2_habitat_eelgrass_size.pdf) | [TIFF](outputs/publication_figures/submission/Fig2.tif) | [`figure_2_habitat_eelgrass_size.py`](code/figure_2_habitat_eelgrass_size.py) |
| Fig 3. Encounter rates by basin and eelgrass status | [PNG](outputs/publication_figures/sources/Fig3_basin_eelgrass_encounter_rate.png) / [PDF](outputs/publication_figures/sources/Fig3_basin_eelgrass_encounter_rate.pdf) | [TIFF](outputs/publication_figures/submission/Fig3.tif) | [`figure_3_basin_eelgrass_encounter_rate.py`](code/figure_3_basin_eelgrass_encounter_rate.py) |
| Fig 4. ShoreZone predictors and protected-exposure encounter rates | [PNG](outputs/publication_figures/sources/Fig4_shorezone.png) / [PDF](outputs/publication_figures/sources/Fig4_shorezone.pdf) | [TIFF](outputs/publication_figures/submission/Fig4.tif) | [`figure_4_shorezone.py`](code/figure_4_shorezone.py) |
| Fig 5. Settlement experiments testing larval responses | [PNG](outputs/publication_figures/sources/Fig5_settlement_experiments.png) / [PDF](outputs/publication_figures/sources/Fig5_settlement_experiments.pdf) | [TIFF](outputs/publication_figures/submission/Fig5.tif) | [`figure_5_settlement_experiments.py`](code/figure_5_settlement_experiments.py) |

### Supporting figures and tables

- [S1 Fig: survey statistical summary](outputs/publication_figures/sources/S1_survey_statistical_summary.png)
- [S2 Fig: size distributions by habitat and site eelgrass status](outputs/publication_figures/sources/S2_length_distribution_by_habitat_eelgrass_status.png)
- [S3 Fig: ShoreZone and survey-recorded eelgrass classifications](outputs/publication_figures/sources/S3_shorezone_vs_diver_eelgrass.png)
- [S4 Fig: ShoreZone eelgrass categories and encounter rates](outputs/publication_figures/sources/S4_Fig_continuous_eelgrass_encounter_map.png)
- [S5 Fig: survey effort and basin map](outputs/publication_figures/sources/S5_Fig_effort_basin_map.png)
- [Supporting Tables S1–S10](outputs/publication_figures/supplemental_tables/supplemental_statistical_tables.md)
- [Machine-readable and rendered supplemental tables](outputs/publication_figures/supplemental_tables/)

## Quick start

The project uses Python 3.11 in a Conda environment. From the repository root,
set `CONDA_BIN` to your Conda or Miniforge executable:

```bash
export CONDA_BIN=/path/to/conda
"$CONDA_BIN" env create -f code/environment.yml
CONDA_BIN="$CONDA_BIN" ./scripts/build_publication_outputs
```

To update an existing environment:

```bash
export CONDA_BIN=/path/to/conda
"$CONDA_BIN" env update -n seastar_nebula -f code/environment.yml --prune
CONDA_BIN="$CONDA_BIN" ./scripts/build_publication_outputs
```

The build script defaults to the `seastar_nebula` environment. Override the
environment name when needed:

```bash
CONDA_BIN=/path/to/conda ENV_NAME=my_environment ./scripts/build_publication_outputs
```

[`scripts/run_pipeline`](scripts/run_pipeline) is a compatibility wrapper for
the same publication build. See [`ENVIRONMENT.md`](ENVIRONMENT.md) for the
workstation-specific environment record.

Map figures download CARTO raster tiles during rendering, so rebuilding them
requires network access. The environment specification uses version lower
bounds rather than a lockfile; a newly solved environment is therefore not
guaranteed to reproduce files bit for bit.

## Data and analysis conventions

### Survey inputs

- [`data/PycnoCountCLean_12_31_2025.csv`](data/PycnoCountCLean_12_31_2025.csv):
  survey-row counts, effort, habitat, basin, and site identifiers.
- [`data/PycnoLengthCLean_12_31_2025.csv`](data/PycnoLengthCLean_12_31_2025.csv):
  individual length records used for distribution-shape analyses.
- [`data/Site_LatLong.csv`](data/Site_LatLong.csv): coordinates used for maps
  and spatial joins.

The canonical count table contains 3,998 rows, 139 sites, and 10 basins. The
active manuscript analysis excludes Queen Charlotte Strait and requires the
fields used by the models, yielding 3,978 rows, 133 sites, and 9 basins. The
exact inclusion audit is in
[`diver_stats_input_audit.csv`](outputs/publication_figures/stats/diver_stats_input_audit.csv).

The source table currently parses from 2020-07-04 through 2026-08-06 after
handling a known date typo. The 2026 records and date/file-name mismatch remain
curation questions; do not infer a narrower survey period from the input
filename. See [`docs/DATA_NOTES.md`](docs/DATA_NOTES.md) for the current data
contract and known issues.

`Site_LatLong.csv` contains exact site locations. Confirm data-sharing
permissions before public release if any coordinates are sensitive.

### Definitions and inference

- **Eelgrass at site** means that at least one survey row for that site has
  `HabitatType == "Eelgrass"`; it does not mean that every transect at the site
  was eelgrass habitat.
- **Encounter rate** is the descriptive number of individuals per survey hour.
  Formal count models use raw counts with `log(Survey.Time / 60)` as an effort
  offset rather than treating calculated rates as the response.
- Count-model standard errors are clustered by site. Length analyses use
  site-aware permutation or bootstrap procedures because measurements are
  clustered within sites.
- Legacy filenames may contain `diver`; manuscript-facing language uses
  `survey`.

### ShoreZone inputs

The full Washington State DNR ShoreZone FileGDB is not tracked. The repository
keeps source metadata plus the minimal derived inputs used by the manuscript:

- [`site_shorezone_pycno_summary.csv`](outputs/15_shorezone_site_analysis/site_shorezone_pycno_summary.csv)
- [`shorezone_ZOS_UNIT_proportions.csv`](outputs/15_shorezone_site_analysis/shorezone_ZOS_UNIT_proportions.csv)
- [`feature_importance_permutation.csv`](outputs/16_shorezone_recovery_analysis/feature_importance_permutation.csv)

The active preprocessing script assigns each survey site the nearest ShoreZone
segment within 3 km. These products are nearest-segment attributes, not the
250 m buffer summaries described in older project documentation.

### Settlement experiment inputs

[`data/settlement_experiments/`](data/settlement_experiments/) contains the
public, project-owned data surface for the settlement analyses:

- `experimental_details.csv` records the four manuscript experiments.
- `summary_inputs/` contains normalized mean and standard-error tables used for
  panel reconstruction.
- `rdata_exports/` contains tracked CSV exports of collaborator R objects.
- Figure 5 image assets are retained with the experiment data.

[`code/settlement_experiments.py`](code/settlement_experiments.py) loads these
exports, recreates binomial GLMs and selected contrasts, and writes manuscript
statistics. The original collaborator RData workspace is private and ignored;
the tracked CSV exports are the public reproducibility boundary.

## How the repository is organized

```text
SeastarNebula/
├── code/
│   ├── figure_*.py                       # main figure builders
│   ├── supplemental_figure_*.py          # supporting figure builders
│   ├── diver_only_stats_for_report.py    # effort-offset count models
│   ├── length_distribution_shape_stats_for_report.py
│   ├── settlement_experiments.py         # settlement data and GLMs
│   ├── 15_shorezone_site_analysis.py     # retained ShoreZone preprocessing
│   ├── 16_shorezone_recovery_analysis.py # retained ShoreZone modeling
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
    ├── 15_shorezone_site_analysis/       # retained derived inputs
    ├── 16_shorezone_recovery_analysis/   # retained derived inputs
    └── publication_figures/              # manuscript deliverables
```

The publication build runs survey and length statistics, ShoreZone summaries,
main and supporting figures, settlement analyses, and supplemental-table
builders. The numbered ShoreZone scripts are retained upstream workflows and
are not executed by the publication build.

## Rebuilding individual components

Use the selected Conda environment to run a component directly:

```bash
/path/to/conda run -n seastar_nebula python code/diver_only_stats_for_report.py
/path/to/conda run -n seastar_nebula python code/figure_1_site_map.py
/path/to/conda run -n seastar_nebula python code/figure_5_settlement_experiments.py
/path/to/conda run -n seastar_nebula python scripts/tables/build_supplemental_statistical_tables.py
```

Primary statistics are written to
[`outputs/publication_figures/stats/`](outputs/publication_figures/stats/).
Figure data checks and ShoreZone report summaries are written under the ignored
`outputs/publication_figures/qc/` tree.

## Tests

The current test suite covers settlement RData export, recreated GLMs and
contrasts, Figure 5 inputs, and publication outputs:

```bash
/path/to/conda run -n seastar_nebula python -m unittest discover -s tests -v
```

The suite is not read-only: it regenerates settlement exports, statistics, and
Figure 5 outputs. Its RData export test also requires the ignored collaborator
workspace, so that test cannot pass from a clean public clone using only the
tracked CSV exports.

## Reproducibility status

The tracked repository can inspect and rebuild many publication products from
curated inputs, but it is not yet a clean-room raw-data reproduction package.
Known limitations are:

1. The full third-party ShoreZone geodatabase is absent. Regenerating all
   retained ShoreZone derivations requires restoring and documenting that
   source; its acquisition URL, access terms, and derived-data regeneration
   procedure still need to be recorded before public release.
2. Regenerating settlement CSV exports requires the private collaborator RData
   workspace. Downstream settlement analyses use the tracked exports.
3. Map rendering fetches external CARTO tiles, and the dependency environment
   is not locked to exact package builds.

Generated publication figures, captions, statistical reports, and supplemental
tables are tracked. Local QC products, exploratory history, private collaborator
materials, the ShoreZone FileGDB, caches, logs, and manuscript-working files are
intentionally excluded.

## Citation and license

This repository is pre-release. Add citation metadata and a license only after
the manuscript target, repository visibility, third-party data terms, and
sharing permissions are finalized.
