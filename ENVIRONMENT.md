# Python environment

The analysis code targets Python 3.11 in a Conda environment named
`seastar_nebula`, specified by `code/environment.yml`.

## Create or update the environment

```bash
conda env create -f code/environment.yml
conda env update -n seastar_nebula -f code/environment.yml --prune
```

If `conda` is not on `PATH`, set `CONDA_BIN` to the executable and pass it to
the build script.

## Verify

```bash
conda run -n seastar_nebula python --version
conda run -n seastar_nebula python -c "import pandas, numpy, matplotlib, seaborn, scipy, sklearn, geopandas, fiona, pyproj, shapely, folium, joblib, statsmodels"
```

## Rebuild publication outputs

```bash
./scripts/build_publication_outputs
```

`scripts/run_pipeline` is a compatibility wrapper for the same build. Both
resolve `conda` from `CONDA_BIN` or `PATH`, use `ENV_NAME` (default
`seastar_nebula`), and write to `outputs/publication_figures/`.

The build runs, in order:

1. survey count-model analysis
2. length distribution-shape analysis
3. main manuscript figures
4. supplemental figures
5. ShoreZone statistical summaries
6. supplemental statistical tables

## Run a single component

```bash
conda run -n seastar_nebula python code/figure_1_site_map.py
conda run -n seastar_nebula python code/diver_only_stats_for_report.py
conda run -n seastar_nebula python scripts/tables/build_supplemental_statistical_tables.py
```

## Notes

- The system Python is not sufficient; several required packages are only in
  the Conda environment.
- Regenerating the settlement CSV exports requires `Rscript`. It is resolved
  from `RSCRIPT_BIN`, `PATH`, or the active Conda prefix.
- `environment.yml` uses version lower bounds rather than pinned builds, so a
  newly solved environment is not guaranteed to reproduce outputs byte for byte.
- Some script names retain historical `diver` terminology; manuscript-facing
  language uses `survey`.
