# Analysis Environment

The analysis and figure-generation pipeline targets **Python 3.11** and **R 4.5+** (verified with Python 3.11.14 and R 4.5.2) in a single Conda environment named `seastar_nebula`, specified by [`code/environment.yml`](code/environment.yml).

## Create or update the environment

```bash
conda env create -f code/environment.yml
conda env update -n seastar_nebula -f code/environment.yml --prune
```

Key dependencies installed by `code/environment.yml`:

- **Python scientific stack:** `pandas`, `numpy`, `scipy`, `statsmodels`, `scikit-learn`, `matplotlib`, `seaborn`, `pillow`, `pypdf`
- **Python geospatial stack:** `geopandas`, `fiona`, `pyproj`, `shapely`, `folium` (used with the bundled CC0 Natural Earth 1:10m basemaps in [`data/basemaps/`](data/basemaps/) for fully offline map rendering)
- **R statistical stack:** `r-base` (4.3+, tested on 4.5.2), `r-glmmtmb` (`glmmTMB` 1.1+), and `r-dharma` (`DHARMa` 0.4+) for the unified mixed-effects count and body-size models in [`code/field_glmm_analysis.R`](code/field_glmm_analysis.R)

If `conda` is not on `PATH`, set `CONDA_BIN` to the executable when running the build script.

## Verify installation

```bash
conda run -n seastar_nebula python --version
conda run -n seastar_nebula python -c "import pandas, numpy, matplotlib, seaborn, scipy, sklearn, geopandas, fiona, pyproj, shapely, folium, joblib, statsmodels, pypdf, PIL"
conda run -n seastar_nebula Rscript --version
conda run -n seastar_nebula Rscript -e "library(glmmTMB); library(DHARMa); cat('glmmTMB', as.character(packageVersion('glmmTMB')), 'DHARMa', as.character(packageVersion('DHARMa')), '\n')"
```

## Rebuild all publication outputs

```bash
./scripts/build_publication_outputs
```

[`scripts/run_pipeline`](scripts/run_pipeline) is a compatibility wrapper for the same build. Both resolve `conda` from `CONDA_BIN` or `PATH`, default to `ENV_NAME=seastar_nebula`, and write outputs under `outputs/publication_figures/`.

The build executes, in order:

1. Survey count audits, legacy GLM bridge, and unified `glmmTMB` / `DHARMa` R models (`code/diver_only_stats_for_report.py`, which automatically invokes `code/field_glmm_analysis.R`)
2. Length distribution-shape permutation, bootstrap, and within-site paired analyses (`code/length_distribution_shape_stats_for_report.py`)
3. Main manuscript figures (`Fig 1`–`Fig 4`, settlement table & revised exact/multinomial statistics, and `Fig 5`)
4. Supporting figures (`S1 Fig`–`S5 Fig`, plus verification of the pre-rendered `S6 Fig` extended NB1 sensitivity figure)
5. Exploratory ShoreZone statistical summaries and Cohen's κ agreement tests (`scripts/analysis/shorezone_stats_for_report.py`)
6. Supplemental statistical tables (`S Table 1`–`S Table 10B` CSVs, Markdown compilation, static PNG/PDF/TIFF table figures, and multi-page vector PDF)

## Run individual components

```bash
conda run -n seastar_nebula Rscript code/field_glmm_analysis.R .
conda run -n seastar_nebula python code/diver_only_stats_for_report.py
conda run -n seastar_nebula python code/figure_1_site_map.py
conda run -n seastar_nebula python code/figure_5_settlement_experiments.py
conda run -n seastar_nebula python scripts/tables/build_supplemental_statistical_tables.py
conda run -n seastar_nebula python scripts/tables/build_supplemental_table_figures.py
conda run -n seastar_nebula python scripts/tables/build_doc_friendly_supplemental_tables.py
```

## Run tests

```bash
conda run -n seastar_nebula python -m unittest discover -s tests -v
```

The test suite verifies the tracked settlement CSV exports, recreated binomial GLMs and contrasts, Figure 5 inputs, and publication outputs. The raw-RData re-export test skips cleanly when the excluded source workspace is absent, so `unittest` exits `0` on clean public clones.

## Notes

- System Python/R installations are generally insufficient; run via the `seastar_nebula` Conda environment.
- `Rscript` is resolved automatically from `RSCRIPT_BIN`, `PATH`, or `CONDA_PREFIX/bin/Rscript`.
- Map figures (`Fig 1`, `S4 Fig`, `S5 Fig`) render **offline** from the bundled Public Domain (CC0) Natural Earth 1:10m GeoPackages in `data/basemaps/`; no external tile server or network access is required.
- `code/environment.yml` specifies minimum version bounds rather than a platform lockfile, so newly solved environments may differ in minor package versions.
- Some script and intermediate filenames retain historical `diver` terminology; manuscript-facing language uses `survey`.
