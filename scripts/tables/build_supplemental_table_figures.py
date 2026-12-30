#!/usr/bin/env python3
"""Render SeastarNebula supplemental statistical tables as static figure images.

These image-based table figures are intended for manuscript/doc insertion when
editable DOCX/Google Docs tables produce awkward column spacing.
"""
from __future__ import annotations

from pathlib import Path
import math
import re
import textwrap

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
SUPP = ROOT / "outputs" / "publication_figures" / "supplemental_tables"
OUT = SUPP / "table_figures"
OUT.mkdir(parents=True, exist_ok=True)

TABLES = [
    (
        "S Table 1. Survey analysis input summary",
        "table_s1_survey_analysis_input_summary.csv",
        "Summary of survey rows, sites, effort, observations, and length measurements used in the statistical analyses.",
    ),
    (
        "S Table 2. Site-level eelgrass association across count models",
        "table_s2_count_model_eelgrass_association.csv",
        "Unified glmmTMB NB2 GLMM sensitivity suite (Site + Dive random intercepts, MLE dispersion, survey-effort offset) evaluating depth, temporal, effort, site-leverage, Whidbey-exclusion, binary-detection, survey-level habitat, and ShoreZone specifications.",
    ),
    (
        "S Table 3. Primary adjusted count-model terms",
        "table_s3_primary_count_model_terms.csv",
        "Primary glmmTMB NB2 GLMM with Site + Dive random intercepts, MLE dispersion, effort offset, and fixed effects for SiteHasEelgrass, basin, transect habitat, and depth bin (excluding 15 zero-count Sponge Garden bins; reference categories: Central basin, Natural Reef habitat, Shallow depth bin).",
    ),
    (
        "S Table 4. Descriptive habitat-by-eelgrass and basin-by-eelgrass cells",
        "table_s4_descriptive_cells_and_sparse_flags.csv",
        "Sparse descriptive cells had fewer than 3 sites, fewer than 20 survey rows, or zero total P. helianthoides. Sparse flags are descriptive subgroup cautions, not exclusions from the count models.",
    ),
    (
        "S Table 5. Length distribution-shape analyses",
        "table_s5_length_distribution_shape_tests.csv",
        "KS D is the two-sample Kolmogorov-Smirnov distance. Energy distance is a complementary distribution-shape statistic. Overall and habitat-specific site-eelgrass tests use site-label permutation p-values; S2 within-panel habitat-pair rows show site-cluster bootstrap intervals and individual-level KS q-values only as sensitivity values.",
    ),
    (
        "S Table 6A. ShoreZone model performance",
        "table_s6a_shorezone_model_summary.csv",
        "Performance summary for the exploratory ShoreZone random-forest model.",
    ),
    (
        "S Table 6B. Top ShoreZone prediction-loss features",
        "table_s6b_shorezone_top_prediction_loss_features.csv",
        "Features with the largest mean prediction loss when permuted.",
    ),
    (
        "S Table 7A. Protected-exposure by continuous-eelgrass group summaries",
        "table_s7a_shorezone_fig4b_group_summary.csv",
        "Site-level encounter-rate summaries by ShoreZone exposure group and continuous mapped eelgrass status.",
    ),
    (
        "S Table 7B. Protected-exposure and continuous-eelgrass group tests",
        "table_s7b_shorezone_fig4b_tests.csv",
        "Non-parametric tests comparing ShoreZone exposure and continuous eelgrass groups.",
    ),
    (
        "S Table 7C. ShoreZone eelgrass versus survey-recorded eelgrass agreement tests",
        "table_s7c_shorezone_eelgrass_agreement_tests.csv",
        "Agreement tests comparing ShoreZone eelgrass classes with survey-recorded site-level eelgrass status (including Cohen's kappa).",
    ),
    (
        "S Table 8A. GLMM family and DHARMa zero-inflation diagnostics",
        "table_s8a_glmm_family_dharma_diagnostics.csv",
        "Candidate count GLMM families with Site and Dive random intercepts, MLE dispersion, predicted zero fraction, and DHARMa dispersion/zero-inflation tests.",
    ),
    (
        "S Table 8B. Formal Basin x SiteHasEelgrass interaction LRTs",
        "table_s8b_basin_eelgrass_interaction_lrt.csv",
        "Likelihood-ratio tests evaluating heterogeneity of the site-level eelgrass association across basins.",
    ),
    (
        "S Table 8C. Individual site concentration of observed P. helianthoides",
        "table_s8c_site_concentration_summary.csv",
        "Share of total counted P. helianthoides contributed by the top 1, 3, 4, and 6 sites and the 6 Whidbey eelgrass-recorded sites.",
    ),
    (
        "S Table 9A. Mixed-effects body-size GLMMs",
        "table_s9a_length_glmm_models.csv",
        "Log-length GLMMs with Site random intercept comparing Eelgrass transects against other habitats (adjusted for basin) and Soft Bottom lengths by site eelgrass status.",
    ),
    (
        "S Table 9B. Within-site paired body-size comparisons",
        "table_s9b_within_site_paired_lengths.csv",
        "Within-site comparisons of individual body size in Eelgrass transects versus adjacent habitats at the four sites with paired length measurements.",
    ),
    (
        "S Table 10A. Experiment 1 exact pairwise settlement tests",
        "table_s10a_settlement_exp1_exact_tests.csv",
        "Exact Fisher pairwise tests (Holm-adjusted) and profile likelihood-ratio tests resolving complete separation in the all-zero MFSW negative control.",
    ),
    (
        "S Table 10B. Experiment 4 mutually exclusive choice assay",
        "table_s10b_settlement_exp4_choice_multinomial.csv",
        "Exact binomial (necrotic vs healthy among leaf settlers) and 3-substrate Monte Carlo multinomial tests across mutually exclusive larval fates at 24 and 72 h.",
    ),
    (
        "S Table 11. Settlement experiment details",
        "table_settlement_experimental_details.csv",
        "Experimental details for the four reported larval settlement experiments.",
    ),
]

# Column width weights. Wide text-heavy tables get deliberately unequal widths
# so headers wrap naturally instead of producing strange DOCX-style spacing.
WIDTH_WEIGHTS: dict[str, dict[str, float]] = {
    "table_s1_survey_analysis_input_summary.csv": {"Quantity": 2.2, "Value": 0.9},
    "table_s2_count_model_eelgrass_association.csv": {
        "Model / Sensitivity Analysis": 2.35,
        "Focal term": 1.65,
        "IRR / OR": 0.65,
        "95% CI": 1.05,
        "p": 0.55,
        "Bins": 0.60,
        "Sites": 0.55,
        "AIC": 0.65,
        "Note": 1.85,
    },
    "table_s3_primary_count_model_terms.csv": {
        "Primary NB2 GLMM term": 2.5,
        "Term group": 1.5,
        "IRR": 0.6,
        "95% CI": 1.05,
        "p": 0.55,
    },
    "table_s4_descriptive_cells_and_sparse_flags.csv": {
        "Grouping": 1.35,
        "Group": 1.45,
        "Eelgrass status": 1.35,
        "Bins": 0.55,
        "Sites": 0.55,
        "Survey hours": 0.8,
        "P. helianthoides": 0.85,
        "Total rate hr^-1": 0.9,
        "Mean bin rate hr^-1": 0.95,
        "Sparse cell": 0.7,
    },
    "table_s5_length_distribution_shape_tests.csv": {
        "Panel/contrast": 2.05,
        "Comparison": 1.85,
        "N individuals": 0.9,
        "N sites": 0.7,
        "KS D": 0.55,
        "KS 95% CI": 0.85,
        "KS p/q": 1.25,
        "Energy distance": 0.75,
        "Energy p/q or CI": 1.35,
        "Sparse": 0.55,
    },
    "table_s8a_glmm_family_dharma_diagnostics.csv": {
        "Candidate Model": 2.25,
        "SiteHasEelgrass IRR": 0.95,
        "95% CI": 1.0,
        "p": 0.55,
        "AIC": 0.7,
        "Est. θ": 0.6,
        "Pred zero %": 0.75,
        "DHARMa disp p": 0.8,
        "DHARMa ZI p": 0.8,
    },
    "table_s9a_length_glmm_models.csv": {
        "Length GLMM": 2.45,
        "Term": 1.95,
        "Length ratio": 0.8,
        "95% CI": 0.95,
        "p": 0.55,
        "Individuals": 0.75,
        "Sites": 0.55,
    },
    "table_s10a_settlement_exp1_exact_tests.csv": {
        "Outcome": 1.15,
        "Contrast": 2.15,
        "Rates": 1.95,
        "Fisher p (Holm)": 0.85,
        "Profile LRT p": 0.8,
        "Haldane OR": 0.8,
    },
    "table_s10b_settlement_exp4_choice_multinomial.csv": {
        "Timepoint": 0.7,
        "Accounted larvae": 0.85,
        "Necrotic / Healthy / Jar / Not settled": 2.65,
        "Necrotic share of leaf settlers (95% CI)": 1.75,
        "Exact binom p": 0.8,
        "3-substrate multinomial p": 1.0,
    },
    "table_s7a_shorezone_fig4b_group_summary.csv": {
        "Exposure group": 1.5,
        "ShoreZone eelgrass group": 1.55,
        "Sites": 0.55,
        "Mean encounter rate hr^-1": 1.0,
        "SE": 0.55,
        "Median encounter rate hr^-1": 1.0,
        "P. helianthoides": 0.75,
        "Survey hours": 0.75,
    },
    "table_settlement_experimental_details.csv": {
        "Exp.": 0.34,
        "Fertilization date": 0.86,
        "Cross": 1.18,
        "Rearing temp (°C)": 0.43,
        "Exposure age (dpf)": 0.46,
        "Treatments / exposures": 1.59,
        "Reps per treatment": 0.50,
        "Larvae per rep": 0.46,
        "Exposure volume (mL)": 0.52,
    },
}

HEADER_LABELS: dict[str, dict[str, str]] = {
    "table_settlement_experimental_details.csv": {
        "Fertilization date": "Fertilization\ndate",
        "Rearing temp (°C)": "Temp\n(°C)",
        "Exposure age (dpf)": "Age\n(dpf)",
        "Treatments / exposures": "Treatments/\nexposures",
        "Reps per treatment": "Reps/\ntreatment",
        "Larvae per rep": "Larvae/\nrep",
        "Exposure volume (mL)": "Volume\n(mL)",
    },
}

CENTER_COLUMNS: dict[str, set[str]] = {
    "table_settlement_experimental_details.csv": {
        "Exp.",
        "Rearing temp (°C)",
        "Exposure age (dpf)",
        "Reps per treatment",
        "Larvae per rep",
        "Exposure volume (mL)",
    },
}

FONT_FAMILY = "Liberation Sans"
TITLE_SIZE = 10.5
NOTE_SIZE = 7.6
CELL_SIZE = 6.8
HEADER_SIZE = 7.0
HEADER_SIZES = {
    "table_settlement_experimental_details.csv": 6.2,
}
DPI = 300


def safe_stem(title: str) -> str:
    first = title.split(".", 1)[0].replace(" ", "_")
    suffix = re.sub(r"[^A-Za-z0-9]+", "_", title.split(".", 1)[1]).strip("_").lower()
    return f"{first}_{suffix}"


def wrap_text(value: object, width: int) -> str:
    text = "" if pd.isna(value) else str(value)
    width = max(4, width)
    parts = []
    for paragraph in text.split("\n"):
        parts.extend(textwrap.wrap(paragraph, width=width, break_long_words=False, break_on_hyphens=False) or [""])
    return "\n".join(parts)


def figure_width_for(df: pd.DataFrame) -> float:
    # Keep the static table figures deliberately tight. These are inserted as
    # table images, not read as full-page spreadsheets, so excess lateral space
    # makes the output harder to place in manuscript drafts.
    if df.shape[1] >= 9:
        return 9.6
    if df.shape[1] >= 7:
        return 8.8
    if df.shape[1] >= 5:
        return 7.5
    if df.shape[1] >= 3:
        return 6.4
    return 5.2


def render_table(title: str, filename: str, note: str) -> list[Path]:
    df = pd.read_csv(SUPP / filename, dtype=str).fillna("")
    weights = WIDTH_WEIGHTS.get(filename, {})
    cols = list(df.columns)
    col_weights = [weights.get(c, max(0.7, min(2.2, max(len(c), *(len(str(v)) for v in df[c])) / 16))) for c in cols]
    total_weight = sum(col_weights)
    col_fracs = [w / total_weight for w in col_weights]

    fig_w = 7.7 if filename == "table_settlement_experimental_details.csv" else figure_width_for(df)
    left_margin = 0.16
    right_margin = 0.16
    table_w = fig_w - left_margin - right_margin
    col_widths = [table_w * f for f in col_fracs]
    wrap_chars_per_inch = 16.5 if filename == "table_settlement_experimental_details.csv" else 9.6
    wrap_widths = [max(5, int(w * wrap_chars_per_inch)) for w in col_widths]

    header_labels = HEADER_LABELS.get(filename, {})
    wrapped_header = [wrap_text(header_labels.get(c, c), wrap_widths[i]) for i, c in enumerate(cols)]
    wrapped_rows = [[wrap_text(row[c], wrap_widths[i]) for i, c in enumerate(cols)] for _, row in df.iterrows()]

    line_h = CELL_SIZE / 72 * 1.2
    header_size = HEADER_SIZES.get(filename, HEADER_SIZE)
    header_line_h = header_size / 72 * 1.15
    header_h = max(h.count("\n") + 1 for h in wrapped_header) * header_line_h + 0.07
    row_heights = [max(cell.count("\n") + 1 for cell in row) * line_h + 0.07 for row in wrapped_rows]
    title_h = 0.30
    note_lines = textwrap.wrap(note, width=max(78, int(fig_w * 13.5)), break_long_words=False)
    note_h = max(0.22, len(note_lines) * NOTE_SIZE / 72 * 1.12 + 0.05)
    fig_h = title_h + note_h + header_h + sum(row_heights) + 0.30

    mpl.rcParams.update({"font.family": FONT_FAMILY, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), constrained_layout=False)
    ax.set_axis_off()
    ax.set_xlim(0, fig_w)
    ax.set_ylim(0, fig_h)

    y = fig_h - 0.12
    ax.text(left_margin, y, title, ha="left", va="top", fontsize=TITLE_SIZE, fontweight="bold")
    y -= title_h
    ax.text(left_margin, y, "\n".join(note_lines), ha="left", va="top", fontsize=NOTE_SIZE, style="italic", color="#333333")
    y -= note_h

    x_positions = [left_margin]
    for w in col_widths[:-1]:
        x_positions.append(x_positions[-1] + w)

    def is_numeric_col(col: str) -> bool:
        values = [str(v).replace(',', '').replace('–', '-').strip() for v in df[col].head(20)]
        numeric_like = 0
        for v in values:
            if not v:
                continue
            if re.fullmatch(r"[<>]?[0-9.%-]+(?:\s*vs\s*[0-9.%-]+)?", v):
                numeric_like += 1
        return numeric_like >= max(2, len([v for v in values if v]) // 2)

    numeric_cols = {c for c in cols if is_numeric_col(c)}
    center_cols = CENTER_COLUMNS.get(filename, set())

    def draw_row(cells: list[str], height: float, *, header: bool = False, shade: str | None = None):
        nonlocal y
        y0 = y - height
        face = shade if shade else ("#EAEAEA" if header else "white")
        for col, x, w, txt in zip(cols, x_positions, col_widths, cells):
            ax.add_patch(Rectangle((x, y0), w, height, facecolor=face, edgecolor="#666666", linewidth=0.38))
            ha = "left"
            text_x = x + 0.025
            if col in center_cols:
                ha = "center"
                text_x = x + w / 2
            elif not header and col in numeric_cols:
                ha = "right"
                text_x = x + w - 0.025
            ax.text(
                text_x,
                y0 + height - 0.04,
                txt,
                ha=ha,
                va="top",
                fontsize=header_size if header else CELL_SIZE,
                fontweight="bold" if header else "normal",
                color="#111111",
                linespacing=1.05,
            )
        y = y0

    draw_row(wrapped_header, header_h, header=True)
    for i, row in enumerate(wrapped_rows):
        draw_row(row, row_heights[i], shade="#F7F7F7" if i % 2 else "white")

    stem = safe_stem(title)
    png = OUT / f"{stem}.png"
    pdf = OUT / f"{stem}.pdf"
    tif = OUT / f"{stem}.tif"
    fig.savefig(png, dpi=DPI, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    with Image.open(png) as im:
        im.convert("RGB").save(tif, format="TIFF", compression="tiff_lzw", dpi=(DPI, DPI))
    return [png, pdf, tif]


def main() -> None:
    rendered: list[Path] = []
    for title, filename, note in TABLES:
        rendered.extend(render_table(title, filename, note))
    index = OUT / "README.md"
    lines = [
        "# Supplemental table figures",
        "",
        "Static image/PDF/TIFF renderings of the supplemental statistical tables.",
        "These are intended for manuscript/doc insertion when editable tables create awkward spacing.",
        "",
    ]
    for p in sorted(rendered):
        lines.append(f"- `{p.name}`")
    index.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Rendered {len(TABLES)} supplemental table figures to {OUT}")


if __name__ == "__main__":
    main()
