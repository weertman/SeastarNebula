# Settlement experiment data contract

This directory is the project-owned, GitHub-facing data surface for Jason Hodin's sunflower-star larval settlement experiments.

The original collaborator handoff lives locally in `tmp_from_jason/` and should be treated as provenance/scratch, not as the final public data surface. That folder includes private correspondence, R workspace artifacts, rough plots, and uncurated/raw-ish files.

Expected tracked contents:

- `experimental_details.csv` — cleaned version of Jason's Table X experimental details.
- `summary_inputs/` — normalized copies of the summary mean/SE tables used to faithfully reproduce Jason's rough panels while raw extraction is in progress.
- `rdata_exports/` — CSV exports from Jason's RData workspace. Python readers (`rdata`, `pyreadr`) rejected the current R 4.6/RDX3 workspace during setup, so extraction uses R itself via `Rscript` from the `seastar_nebula` Conda environment.

Rules:

1. Keep source/provenance notes explicit enough to trace each table back to Jason's handoff.
2. Do not commit private conversation transcripts or opaque R workspace files here.
3. Preserve both unfiltered and filtered/no-KGB forms when raw data are available.
4. Figure 5 should read from this directory and/or from `outputs/publication_figures/stats/`, not directly from rough PNG plots.
