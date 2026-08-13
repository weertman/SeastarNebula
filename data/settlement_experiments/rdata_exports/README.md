# RData exports

CSV exports of the data frames in the source R workspace. These are the public
reproducibility boundary for the settlement analyses: the workspace itself is not
tracked, but every downstream analysis reads only these CSVs.

Export is implemented in `code/settlement_experiments.py`. It shells out to
`Rscript` because the Python readers `rdata` (1.0.0) and `pyreadr` (0.5.6) do not
support the R 4.6 / RDX3 workspace format. `Rscript` is resolved from
`RSCRIPT_BIN`, `PATH`, or the active Conda prefix.

Contents:

- `inventory.csv` — exported object names, classes, dimensions, columns, and
  repository-relative CSV paths.
- one CSV per exported R data frame.
- `export_rdata_frames.R` — the generated bridge script used by the exporter.

Tables used by the manuscript analyses:

| File | Contents |
|---|---|
| `exp1_sett.csv` | Experiment 1 attachment and settlement counts |
| `exp2_sett.csv` | Experiment 2 treatment counts |
| `exp3_sett.csv` | Experiment 3 cue counts |
| `exp4_sett.csv` | Experiment 4 choice counts at 24 hr |
| `exp4_sett_72hr.csv` | Experiment 4 choice counts at 72 hr |
| `exp5_sett.csv` | Experiment 5 settlement counts, all teams |
| `exp5_sett_nokgb.csv` | Experiment 5 settlement counts, KGB team excluded |

Do not add the binary RData workspace to this directory.
