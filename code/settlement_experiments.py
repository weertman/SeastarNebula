"""Settlement-experiment data and statistics helpers for SeastarNebula Figure 5.

Layers are kept separate:

1. untracked source workspace in ``tmp_from_jason/``;
2. tracked analysis-ready tables in ``data/settlement_experiments/``;
3. publication outputs in ``outputs/publication_figures/``.

Only layers 2 and 3 are part of the public repository. Layer 1 is required to
regenerate the CSV exports but not to run any downstream analysis.
"""
from __future__ import annotations

from dataclasses import dataclass
import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Iterable

import pandas as pd
import patsy
from scipy.stats import binomtest, chi2, fisher_exact, norm, studentized_range
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SOURCE_HANDOFF_DIR = PROJECT_ROOT / "tmp_from_jason"
SETTLEMENT_DATA_DIR = PROJECT_ROOT / "data" / "settlement_experiments"
SUMMARY_INPUT_DIR = SETTLEMENT_DATA_DIR / "summary_inputs"
RDATA_EXPORT_DIR = SETTLEMENT_DATA_DIR / "rdata_exports"
PUBLICATION_DIR = PROJECT_ROOT / "outputs" / "publication_figures"
STATS_DIR = PUBLICATION_DIR / "stats"
QC_DIR = PUBLICATION_DIR / "qc"

TABLE_X_SOURCE = SOURCE_HANDOFF_DIR / "Table X Experimental details.txt"
EXPERIMENTAL_DETAILS_CSV = SETTLEMENT_DATA_DIR / "experimental_details.csv"
RDATA_SOURCE = SOURCE_HANDOFF_DIR / "RData"

SUMMARY_SOURCE_FILES = {
    "exp1_attachment_settlement": SOURCE_HANDOFF_DIR / "Exp1.csv",
    "exp3_five_treatment_settlement": SOURCE_HANDOFF_DIR / "Exp3.csv",
    "exp4_choice_timecourse": SOURCE_HANDOFF_DIR / "Exp4.csv",
}

TREATMENT_LABELS = {
    "MFSW": "MFSW control",
    "Cntrl": "MFSW control",
    "Healthy eelgrass leaves": "Healthy eelgrass leaves",
    "aZos": "Healthy eelgrass leaves",
    "Necrotic eelgrass leaves": "Necrotic eelgrass leaves",
    "Simulated wrack": "Simulated wrack",
    "Seedlings": "Eelgrass seedlings",
    "Coralline algae": "Coralline algae",
    "Calli": "Coralline algae",
    "agreen": "Healthy eelgrass leaves",
    "brown": "Necrotic eelgrass leaves",
    "calli": "Coralline algae",
    "seedling": "Eelgrass seedlings",
    "wrack": "Simulated wrack",
}


@dataclass(frozen=True)
class SettlementSource:
    """A named settlement source table and its local provenance path."""

    name: str
    path: Path
    description: str


SUMMARY_SOURCES: tuple[SettlementSource, ...] = (
    SettlementSource(
        "exp1_attachment_settlement",
        SUMMARY_SOURCE_FILES["exp1_attachment_settlement"],
        "Source summary means/SEs for settlement and attachment in experiment 1.",
    ),
    SettlementSource(
        "exp3_five_treatment_settlement",
        SUMMARY_SOURCE_FILES["exp3_five_treatment_settlement"],
        "Source summary means/SEs for the five-treatment settlement panel.",
    ),
    SettlementSource(
        "exp4_choice_timecourse",
        SUMMARY_SOURCE_FILES["exp4_choice_timecourse"],
        "Source summary means/SEs for the healthy-vs-necrotic choice experiment.",
    ),
)


def ensure_settlement_dirs() -> None:
    """Create project-owned settlement data/output directories."""
    for path in (SETTLEMENT_DATA_DIR, SUMMARY_INPUT_DIR, RDATA_EXPORT_DIR, STATS_DIR, QC_DIR):
        path.mkdir(parents=True, exist_ok=True)


def require_file(path: Path) -> Path:
    """Return ``path`` or raise a clear error if it is missing."""
    if not path.exists():
        raise FileNotFoundError(f"Required settlement source file not found: {path}")
    return path


def load_summary_inputs() -> dict[str, pd.DataFrame]:
    """Load the source summary CSVs from the local handoff folder.

    These tables contain means and standard errors only. They are useful for
    plot scaffolding, but not sufficient for final reproducible statistics.
    """
    tables: dict[str, pd.DataFrame] = {}
    for source in SUMMARY_SOURCES:
        tables[source.name] = pd.read_csv(require_file(source.path))
    return tables


def load_experimental_details(path: Path = EXPERIMENTAL_DETAILS_CSV) -> pd.DataFrame:
    """Load the cleaned Table X experimental details table."""
    return pd.read_csv(require_file(path))


def normalize_treatment_label(value: object) -> str:
    """Map source R treatment labels to publication-facing labels."""
    text = "" if pd.isna(value) else str(value).replace("\n", " ").strip()
    text = " ".join(text.split())
    return TREATMENT_LABELS.get(text, text)


def export_summary_inputs() -> list[Path]:
    """Write normalized copies of the source summary CSVs to the data contract dir."""
    ensure_settlement_dirs()
    written: list[Path] = []
    for name, df in load_summary_inputs().items():
        out = SUMMARY_INPUT_DIR / f"{name}.csv"
        df = df.copy()
        for col in df.columns:
            if col.lower() in {"treat", "treatment", "cue"}:
                df[f"{col}_label"] = df[col].map(normalize_treatment_label)
        df.to_csv(out, index=False)
        written.append(out)
    return written


def _safe_export_name(name: str) -> str:
    """Return a conservative CSV stem for an R object name."""
    safe = "".join(ch.lower() if ch.isalnum() else "_" for ch in str(name).strip())
    return "_".join(part for part in safe.split("_") if part) or "unnamed"


def _rscript_binary() -> str | None:
    """Find Rscript on PATH, in ``RSCRIPT_BIN``, or in the active Conda prefix."""
    conda_prefix = os.environ.get("CONDA_PREFIX")
    candidates = [
        os.environ.get("RSCRIPT_BIN"),
        shutil.which("Rscript"),
        f"{conda_prefix}/bin/Rscript" if conda_prefix else None,
    ]
    for candidate in candidates:
        if candidate and Path(candidate).exists():
            return candidate
    return None


def _export_rdata_tables_with_rscript() -> list[Path]:
    """Use R itself to export data frames from the source workspace.

    Python readers currently reject this R 4.6/RDX3 workspace, so the most faithful
    bridge is to let R load the workspace and write plain CSVs.
    """
    rscript = _rscript_binary()
    if rscript is None:
        raise RuntimeError(
            "Rscript is required to export the source RData workspace; install r-base "
            "in the seastar_nebula environment or provide Rscript on PATH."
        )

    ensure_settlement_dirs()
    script_path = RDATA_EXPORT_DIR / "export_rdata_frames.R"
    script_path.write_text(
        r'''
args <- commandArgs(trailingOnly = TRUE)
rdata_path <- args[[1]]
out_dir <- args[[2]]
load(rdata_path)
objects <- ls()
rows <- list()
idx <- 1
safe_name <- function(x) {
  y <- tolower(gsub("[^A-Za-z0-9]+", "_", x))
  y <- gsub("^_+|_+$", "", y)
  if (nchar(y) == 0) y <- "unnamed"
  y
}
for (nm in objects) {
  obj <- get(nm)
  attrs <- attributes(obj)
  classes <- attrs$class
  class_text <- if (is.null(classes)) typeof(obj) else paste(classes, collapse = ";")
  if (!is.null(classes) && "data.frame" %in% classes) {
    out_name <- paste0(safe_name(nm), ".csv")
    out_path <- file.path(out_dir, out_name)
    write.csv(obj, out_path, row.names = FALSE, na = "")
    rows[[idx]] <- data.frame(
      object_name = nm,
      class = class_text,
      n_rows = nrow(obj),
      n_columns = ncol(obj),
      columns = paste(names(obj), collapse = ";"),
      export_path = out_name,
      stringsAsFactors = FALSE
    )
    idx <- idx + 1
  }
}
inventory <- if (length(rows)) do.call(rbind, rows) else data.frame(
  object_name=character(), class=character(), n_rows=integer(),
  n_columns=integer(), columns=character(), export_path=character()
)
write.csv(inventory, file.path(out_dir, "inventory.csv"), row.names = FALSE, na = "")
'''.lstrip(),
        encoding="utf-8",
    )
    subprocess.run(
        [rscript, str(script_path), str(require_file(RDATA_SOURCE)), str(RDATA_EXPORT_DIR)],
        check=True,
        cwd=PROJECT_ROOT,
    )
    inventory_path = RDATA_EXPORT_DIR / "inventory.csv"
    inventory = pd.read_csv(inventory_path)
    # R only knows the absolute output directory; rewrite to repository-relative
    # paths so the tracked inventory does not record a local filesystem layout.
    relative_dir = RDATA_EXPORT_DIR.relative_to(PROJECT_ROOT).as_posix()
    inventory["export_path"] = [
        f"{relative_dir}/{Path(name).name}" for name in inventory.get("export_path", [])
    ]
    inventory.to_csv(inventory_path, index=False)

    written = [inventory_path, script_path]
    written.extend(PROJECT_ROOT / path for path in inventory["export_path"])
    return written


def export_rdata_tables() -> list[Path]:
    """Export all data frames from the source RData workspace to CSV.

    Writes one CSV per R data frame plus ``inventory.csv`` under
    ``data/settlement_experiments/rdata_exports``.
    """
    return _export_rdata_tables_with_rscript()


def load_rdata_export(name: str) -> pd.DataFrame:
    """Load a named exported R data frame, exporting the workspace if needed."""
    path = RDATA_EXPORT_DIR / f"{_safe_export_name(name)}.csv"
    if not path.exists():
        export_rdata_tables()
    return pd.read_csv(require_file(path))


def fit_binomial_glm(
    df: pd.DataFrame,
    *,
    successes: str,
    failures: str,
    formula_terms: str = "1",
):
    """Fit a binomial GLM comparable to R ``glm(cbind(success, fail) ~ ...)``.

    Statsmodels accepts the same two-column success/failure representation that
    R uses for ``cbind(success, fail)``. Building the design matrix explicitly
    keeps residual df/deviance/AIC aligned with R's row-level binomial GLM.
    """
    model_df = df.copy()
    endog = model_df[[successes, failures]].apply(pd.to_numeric).to_numpy()
    design = patsy.dmatrix(formula_terms, model_df, return_type="dataframe")
    return sm.GLM(endog, design, family=sm.families.Binomial()).fit()


def _factor_levels(df: pd.DataFrame, factor: str) -> list[object]:
    """Return R-like factor levels: categorical order when present, otherwise sorted unique values."""
    series = df[factor]
    if hasattr(series.dtype, "categories"):
        return list(series.dtype.categories)
    return sorted(series.dropna().unique().tolist(), key=lambda value: str(value))


def _emm_design_row(
    df: pd.DataFrame,
    *,
    factor: str,
    level: object,
    formula_terms: str,
    average_over: list[str],
    design_info,
) -> pd.Series:
    """Build one link-scale EMM design row, averaging nuisance factors equally."""
    grid_rows: list[dict[str, object]] = []
    if average_over:
        grids = [(_factor_levels(df, name), name) for name in average_over]
        rows = [{}]
        for values, name in grids:
            rows = [{**row, name: value} for row in rows for value in values]
    else:
        rows = [{}]
    for row in rows:
        base = {}
        for column in df.columns:
            if column in row:
                continue
            non_missing = df[column].dropna()
            base[column] = non_missing.iloc[0] if len(non_missing) else None
        base.update(row)
        base[factor] = level
        grid_rows.append(base)
    grid = pd.DataFrame(grid_rows)
    design = patsy.build_design_matrices([design_info], grid)[0]
    return pd.Series(design.mean(axis=0), index=design_info.column_names)


def pairwise_link_contrasts(
    result,
    df: pd.DataFrame,
    *,
    factor: str,
    formula_terms: str,
    average_over: list[str] | None = None,
    model_name: str = "",
) -> pd.DataFrame:
    """Recreate emmeans-style pairwise contrasts on the GLM link scale.

    P-values use the same asymptotic Tukey studentized-range adjustment that R
    reports for `emmeans(...); pairs(..., adjust = "tukey")` with infinite df.
    """
    average_over = average_over or []
    levels = _factor_levels(df, factor)
    original_design = patsy.dmatrix(formula_terms, df, return_type="dataframe")
    design_info = original_design.design_info
    rows: list[dict[str, object]] = []
    cov = result.cov_params()
    design_rows = {
        level: _emm_design_row(
            df,
            factor=factor,
            level=level,
            formula_terms=formula_terms,
            average_over=average_over,
            design_info=design_info,
        )
        for level in levels
    }
    for i, left in enumerate(levels):
        for right in levels[i + 1 :]:
            contrast = design_rows[left] - design_rows[right]
            estimate = float(contrast @ result.params)
            variance = float(contrast @ cov @ contrast)
            std_error = variance ** 0.5
            z_value = estimate / std_error
            p_unadjusted = float(2 * norm.sf(abs(z_value)))
            p_tukey = float(studentized_range.sf(abs(z_value) * (2 ** 0.5), len(levels), float("inf")))
            rows.append(
                {
                    "model": model_name,
                    "factor": factor,
                    "contrast": f"{left} - {right}",
                    "level_left": left,
                    "level_right": right,
                    "estimate": estimate,
                    "std_error": std_error,
                    "z_value": z_value,
                    "p_unadjusted": p_unadjusted,
                    "p_tukey": p_tukey,
                    "n_levels": len(levels),
                    "averaged_over": ";".join(average_over),
                }
            )
    return pd.DataFrame(rows)


def _model_rows(model_name: str, result, *, source_table: str, response: str) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for term in result.params.index:
        rows.append(
            {
                "model": model_name,
                "source_table": source_table,
                "response": response,
                "term": term,
                "estimate": float(result.params[term]),
                "std_error": float(result.bse[term]),
                "z_value": float(result.tvalues[term]),
                "p_value": float(result.pvalues[term]),
            }
        )
    return rows


def _write_revision_settlement_outputs() -> list[Path]:
    """Generate exact, multinomial, and trimmed-team settlement statistics and larval audit."""
    import numpy as np

    written: list[Path] = []

    # 1. Exp 1 exact Fisher + profile-LRT tests (fixes all-zero MFSW Wald separation)
    e1 = load_rdata_export("Exp1_sett")
    e1_rows = []
    for outcome, s_col, f_col in [
        ("Settlement", "success_settle", "fail_settle"),
        ("Attachment", "success_attach", "fail_attach"),
        ("Attached + Settled", "success_att_sett", "fail_att_sett"),
    ]:
        agg = e1.groupby("treat", as_index=False)[[s_col, f_col]].sum()
        treats = list(agg["treat"])
        sub_rows = []
        for i in range(len(treats)):
            for j in range(i + 1, len(treats)):
                t1, t2 = treats[i], treats[j]
                r1 = agg[agg["treat"] == t1].iloc[0]
                r2 = agg[agg["treat"] == t2].iloc[0]
                a, b = int(r1[s_col]), int(r1[f_col])
                c, d = int(r2[s_col]), int(r2[f_col])
                _, fp = fisher_exact([[a, b], [c, d]])
                haldane_or = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
                pair_df = e1[e1["treat"].isin([t1, t2])].copy()
                m1 = fit_binomial_glm(pair_df, successes=s_col, failures=f_col, formula_terms="C(treat)")
                m0 = fit_binomial_glm(pair_df, successes=s_col, failures=f_col, formula_terms="1")
                lrt_stat = max(0.0, float(m0.deviance - m1.deviance))
                lrt_p = float(chi2.sf(lrt_stat, df=1))
                sub_rows.append({
                    "outcome": outcome,
                    "group_1": normalize_treatment_label(t1),
                    "group_2": normalize_treatment_label(t2),
                    "rate_1": f"{a}/{a+b} ({100*a/(a+b):.1f}%)",
                    "rate_2": f"{c}/{c+d} ({100*c/(c+d):.1f}%)",
                    "fisher_p": float(fp),
                    "lrt_chisq": lrt_stat,
                    "lrt_p": lrt_p,
                    "haldane_or": float(haldane_or),
                })
        p_holm = multipletests([r["fisher_p"] for r in sub_rows], method="holm")[1]
        for r, ph in zip(sub_rows, p_holm):
            r["fisher_p_holm"] = float(ph)
        e1_rows.extend(sub_rows)
    p_e1 = STATS_DIR / "settlement_exp1_exact_tests.csv"
    pd.DataFrame(e1_rows).to_csv(p_e1, index=False)
    written.append(p_e1)

    # 2. Exp 3 (= Exp5_sett_noKGB & Exp5_sett) trimmed-team clean binomial GLM + exact ratios
    e3_rows = []
    for label, table_name in [("exp3_noKGB_trimmed_team", "Exp5_sett_noKGB"), ("exp3_all_teams_trimmed_team", "Exp5_sett")]:
        df5 = load_rdata_export(table_name).copy()
        df5["team"] = df5["team"].astype(str).str.strip()
        df5["treat"] = df5["treat"].astype(str).str.strip()
        res = fit_binomial_glm(df5, successes="success", failures="fail", formula_terms="C(treat) + C(team)")
        pairs = pairwise_link_contrasts(res, df5, factor="treat", formula_terms="C(treat) + C(team)", average_over=["team"], model_name=label)
        pairs["level_left_label"] = pairs["level_left"].map(normalize_treatment_label)
        pairs["level_right_label"] = pairs["level_right"].map(normalize_treatment_label)
        e3_rows.append(pairs)
    p_e3 = STATS_DIR / "settlement_exp3_trimmed_team_contrasts.csv"
    pd.concat(e3_rows, ignore_index=True).to_csv(p_e3, index=False)
    written.append(p_e3)

    # 3. Exp 4 Choice Assay: exact binomial (brown vs green among leaf settlers) & 3-substrate multinomial test
    e4_rows = []
    rng = np.random.default_rng(42)
    for timepoint, table_name in [("24 hr", "Exp4_sett"), ("72 hr", "Exp4_sett_72hr")]:
        df4 = load_rdata_export(table_name)
        br = int(df4["sett_brown"].sum())
        gr = int(df4["sett_green"].sum())
        ne = int(df4["set_neither"].sum())
        ns = int(df4["not_sett"].sum())
        tot = br + gr + ne + ns
        bt = binomtest(br, br + gr, p=0.5, alternative="two-sided")
        ci = bt.proportion_ci(confidence_level=0.95)
        # Monte Carlo multinomial goodness-of-fit across 3 settlement substrates (brown, green, neither)
        obs3 = np.array([br, gr, ne], dtype=float)
        n3 = int(obs3.sum())
        exp3 = np.full(3, n3 / 3.0)
        chi_obs = float(np.sum((obs3 - exp3) ** 2 / exp3))
        sims = rng.multinomial(n3, [1 / 3, 1 / 3, 1 / 3], size=10000)
        chi_sim = np.sum((sims - exp3) ** 2 / exp3, axis=1)
        p_mult = float((1 + np.sum(chi_sim >= chi_obs - 1e-12)) / (len(chi_sim) + 1))
        e4_rows.append({
            "timepoint": timepoint,
            "n_jars": len(df4),
            "total_larvae_accounted": tot,
            "sett_brown": br,
            "sett_green": gr,
            "set_neither": ne,
            "not_sett": ns,
            "pct_brown_of_total": 100.0 * br / tot,
            "pct_green_of_total": 100.0 * gr / tot,
            "pct_neither_of_total": 100.0 * ne / tot,
            "pct_not_sett_of_total": 100.0 * ns / tot,
            "leaf_settlers_prop_brown": float(bt.statistic),
            "leaf_settlers_ci_low": float(ci.low),
            "leaf_settlers_ci_high": float(ci.high),
            "leaf_settlers_exact_binom_p": float(bt.pvalue),
            "three_substrate_chisq": chi_obs,
            "three_substrate_multinomial_mc_p": p_mult,
        })
    p_e4 = STATS_DIR / "settlement_exp4_choice_multinomial.csv"
    pd.DataFrame(e4_rows).to_csv(p_e4, index=False)
    written.append(p_e4)

    # 4. Jar-level larval accounting audit across all 4 manuscript experiments (Minor M&R #18)
    audit_rows = []
    for _, r in e1.iterrows():
        tot = int(r["success_settle"] + r["fail_settle"])
        audit_rows.append({"experiment": "Exp 1", "replicate": r["rep"], "treatment": normalize_treatment_label(r["treat"]), "nominal_larvae": 15, "accounted_larvae": tot, "diff_from_nominal": tot - 15})
    e2 = load_rdata_export("Exp2_sett")
    for _, r in e2.iterrows():
        tot = int(r["success"] + r["fail"])
        audit_rows.append({"experiment": "Exp 2", "replicate": r["rep"], "treatment": normalize_treatment_label(r["treat"]), "nominal_larvae": 15, "accounted_larvae": tot, "diff_from_nominal": tot - 15})
    e5_all = load_rdata_export("Exp5_sett")
    for _, r in e5_all.iterrows():
        tot = int(r["success"] + r["fail"])
        audit_rows.append({"experiment": "Exp 3 (all teams)", "replicate": str(r["team"]).strip(), "treatment": normalize_treatment_label(r["treat"]), "nominal_larvae": 15, "accounted_larvae": tot, "diff_from_nominal": tot - 15})
    for tp, tn in [("Exp 4 (24 hr)", "Exp4_sett"), ("Exp 4 (72 hr)", "Exp4_sett_72hr")]:
        df4 = load_rdata_export(tn)
        for _, r in df4.iterrows():
            tot = int(r["sett_green"] + r["sett_brown"] + r["set_neither"] + r["not_sett"])
            audit_rows.append({"experiment": tp, "replicate": r["rep"], "treatment": "Choice (50% healthy / 50% necrotic)", "nominal_larvae": 9, "accounted_larvae": tot, "diff_from_nominal": tot - 9})
    p_aud = STATS_DIR / "settlement_larvae_accounting_audit.csv"
    pd.DataFrame(audit_rows).to_csv(p_aud, index=False)
    written.append(p_aud)

    return written


def write_settlement_stats_outputs() -> list[Path]:
    """Write recreated and revised settlement-model outputs for Figure 5 annotations."""
    ensure_settlement_dirs()
    if RDATA_SOURCE.exists():
        written = export_rdata_tables()
    else:
        written = [RDATA_EXPORT_DIR / "inventory.csv"]

    inventory_path = RDATA_EXPORT_DIR / "inventory.csv"
    stats_inventory_path = STATS_DIR / "settlement_rdata_inventory.csv"
    inventory = pd.read_csv(inventory_path)
    inventory.to_csv(stats_inventory_path, index=False)

    coefficient_rows: list[dict[str, object]] = []
    contrast_tables: list[pd.DataFrame] = []
    fit_rows: list[dict[str, object]] = []

    model_specs = [
        {
            "model": "exp4_72hr_brown_vs_green_intercept",
            "table": "Exp4_sett_72hr",
            "successes": "sett_brown",
            "failures": "sett_green",
            "terms": "1",
            "response": "sett_brown vs sett_green",
            "reference": "source R transcript p = 0.00338",
        },
        {
            "model": "exp5_all_treat_plus_team",
            "table": "Exp5_sett",
            "successes": "success",
            "failures": "fail",
            "terms": "C(treat) + C(team)",
            "response": "success vs fail",
            "reference": "source R transcript teamKGB p = 0.00114",
        },
        {
            "model": "exp5_no_kgb_treat_plus_team",
            "table": "Exp5_sett_noKGB",
            "successes": "success",
            "failures": "fail",
            "terms": "C(treat) + C(team)",
            "response": "success vs fail",
            "reference": "source R transcript no-KGB treatment model",
            "pairwise_factor": "treat",
            "pairwise_average_over": ["team"],
        },
        {
            "model": "exp1_settlement_by_treat",
            "table": "Exp1_sett",
            "successes": "success_settle",
            "failures": "fail_settle",
            "terms": "C(treat)",
            "response": "settled vs not settled",
            "reference": "source R transcript Exp1 settlement model",
        },
        {
            "model": "exp1_attachment_by_treat",
            "table": "Exp1_sett",
            "successes": "success_attach",
            "failures": "fail_attach",
            "terms": "C(treat)",
            "response": "attached vs not attached",
            "reference": "source R transcript Exp1 attachment model",
        },
        {
            "model": "exp1_attached_settled_by_treat",
            "table": "Exp1_sett",
            "successes": "success_att_sett",
            "failures": "fail_att_sett",
            "terms": "C(treat)",
            "response": "attached+settled vs other",
            "reference": "source R transcript Exp1 attached+settled model",
        },
        {
            "model": "exp2_settlement_by_treat",
            "table": "Exp2_sett",
            "successes": "success",
            "failures": "fail",
            "terms": "C(treat)",
            "response": "success vs fail",
            "reference": "source R transcript Exp2 treatment model",
            "pairwise_factor": "treat",
        },
        {
            "model": "exp3_settlement_by_cue",
            "table": "Exp3_sett",
            "successes": "success",
            "failures": "fail",
            "terms": "C(cue)",
            "response": "success vs fail",
            "reference": "source R transcript Exp3 cue model",
            "pairwise_factor": "cue",
        },
    ]

    for spec in model_specs:
        table_name = str(spec["table"])
        try:
            df = load_rdata_export(table_name)
            result = fit_binomial_glm(
                df,
                successes=str(spec["successes"]),
                failures=str(spec["failures"]),
                formula_terms=str(spec["terms"]),
            )
        except Exception as exc:  # record missing/incompatible tables without hiding them
            fit_rows.append(
                {
                    "model": spec["model"],
                    "source_table": table_name,
                    "status": "failed",
                    "error": str(exc),
                    "reference": spec["reference"],
                }
            )
            continue
        coefficient_rows.extend(
            _model_rows(
                str(spec["model"]),
                result,
                source_table=table_name,
                response=str(spec["response"]),
            )
        )
        if "pairwise_factor" in spec:
            contrast_tables.append(
                pairwise_link_contrasts(
                    result,
                    df,
                    factor=str(spec["pairwise_factor"]),
                    formula_terms=str(spec["terms"]),
                    average_over=list(spec.get("pairwise_average_over", [])),
                    model_name=str(spec["model"]),
                )
            )
        fit_rows.append(
            {
                "model": spec["model"],
                "source_table": table_name,
                "status": "fit",
                "n_obs": int(result.nobs),
                "df_model": float(result.df_model),
                "df_resid": float(result.df_resid),
                "deviance": float(result.deviance),
                "null_deviance": float(result.null_deviance),
                "aic": float(result.aic),
                "reference": spec["reference"],
            }
        )

    coefficients_path = STATS_DIR / "settlement_recreated_model_coefficients.csv"
    contrasts_path = STATS_DIR / "settlement_recreated_pairwise_contrasts.csv"
    fits_path = STATS_DIR / "settlement_recreated_model_fit.json"
    report_path = STATS_DIR / "settlement_stats_recreation.md"

    pd.DataFrame(coefficient_rows).to_csv(coefficients_path, index=False)
    contrasts = pd.concat(contrast_tables, ignore_index=True) if contrast_tables else pd.DataFrame()
    contrasts.to_csv(contrasts_path, index=False)
    fits_path.write_text(json.dumps(fit_rows, indent=2), encoding="utf-8")

    fitted = sum(1 for row in fit_rows if row.get("status") == "fit")
    failed = [row for row in fit_rows if row.get("status") != "fit"]
    report_lines = [
        "# Settlement experiment statistics recreation",
        "",
        f"RData inventory rows: {len(inventory)} data-frame exports.",
        f"GLM recreation status: {fitted} fit, {len(failed)} failed.",
        "",
        "This pass recreates binomial GLM coefficient tables and selected link-scale Tukey pairwise contrasts from exported RData data frames.",
        "The contrast output is suitable for Figure 5 annotations where model/factor rows match source R transcript references.",
        "",
        "## Fitted models",
    ]
    for row in fit_rows:
        status = row.get("status")
        line = f"- {row['model']} ({row['source_table']}): {status}"
        if status == "failed":
            line += f" — {row.get('error')}"
        report_lines.append(line)
    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    written.extend([stats_inventory_path, coefficients_path, contrasts_path, fits_path, report_path])
    written.extend(_write_revision_settlement_outputs())
    return written


def expected_source_files() -> Iterable[Path]:
    """Return local provenance files expected in the source handoff folder."""
    yield TABLE_X_SOURCE
    yield RDATA_SOURCE
    yield from SUMMARY_SOURCE_FILES.values()
