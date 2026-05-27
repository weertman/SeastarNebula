# RData exports

Python-friendly CSV exports from Jason's local `tmp_from_jason/RData` workspace.

Extraction is implemented in `code/settlement_experiments.py` with `Rscript`, because Python readers (`rdata` 1.0.0 and `pyreadr` 0.5.6) rejected this R 4.6/RDX3 workspace during setup.

Generated products:

- `inventory.csv` — exported R data-frame names, classes, dimensions, columns, and CSV paths.
- one CSV per exported R data frame.
- `export_rdata_frames.R` — small generated bridge script used by the Python exporter.

Current important tables include:

- `exp1_sett.csv`
- `exp2_sett.csv`
- `exp3_sett.csv`
- `exp4_sett.csv`
- `exp4_sett_72hr.csv`
- `exp5_sett.csv`
- `exp5_sett_nokgb.csv`

Do not place the opaque original RData file here unless the team explicitly decides it is suitable for the public repository.
