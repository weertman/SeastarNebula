# Settlement experiment data

Tracked data for the larval settlement analyses. Everything downstream of this
directory reads from these files, not from the original source workspace.

Contents:

- `experimental_details.csv` — design parameters for each experiment: cross,
  rearing temperature, exposure age, treatments, replicates, larvae per
  replicate, and exposure volume.
- `summary_inputs/` — treatment-level means and standard errors used for panel
  reconstruction.
- `rdata_exports/` — CSV exports of the source R data frames, one file per data
  frame, plus `inventory.csv`.
- `images/` — photographs used in Figure 5.

Conventions:

1. Record enough provenance to trace each table to its source object.
2. Do not commit correspondence or binary R workspace files here.
3. Keep both unfiltered and filtered (no-KGB) forms where the raw data support
   them.
4. Figures read from this directory or from `outputs/publication_figures/stats/`,
   never from draft plot images.
