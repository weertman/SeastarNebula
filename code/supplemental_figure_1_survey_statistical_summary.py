#!/usr/bin/env python3
"""Supplemental Figure 1: Unified GLMM sensitivity, basin predicted rates, and length KS CIs."""
from pathlib import Path
import numpy as np
import pandas as pd
import io
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "publication_figures"
STATS = OUT / "stats"
FIGDIR = OUT / "sources"
SUBDIR = OUT / "submission"
QCDIR = OUT / "qc"
for d in (FIGDIR, SUBDIR, QCDIR):
    d.mkdir(parents=True, exist_ok=True)

SENS_MODELS = STATS / "glmm_sensitivity_models.csv"
BASIN_PREDS = STATS / "glmm_marginal_predictions_basin.csv"
LENGTH_TESTS = STATS / "diver_length_site_eelgrass_distribution_shape_tests.csv"

BLUE = "#2f6fbb"
GREEN = "#2a9d55"
ORANGE = "#c76f2a"
PURPLE = "#8e44ad"
GRAY = "#777777"
LIGHT_GRAY = "#d6d6d6"


def p_label(p):
    if pd.isna(p):
        return ""
    if p < 0.001:
        return "p<0.001"
    return f"p={p:.3f}"


def main():
    mpl.rcParams.update({"font.family": "Liberation Sans", "pdf.fonttype": 42, "ps.fonttype": 42})
    sens = pd.read_csv(SENS_MODELS)
    keep_ids = [
        "S02_primary_depth",
        "S01_base_no_depth",
        "S03_depth_year_season",
        "S04_effort_controlled",
        "S05_excl_sog",
        "S08_excl_top1",
        "S09_excl_top3",
        "S10_excl_top4",
        "S12_excl_whidbey",
        "S13_whidbey_only",
        "S14_survey_eelgrass_only",
        "S16_binary_all",
        "S17_binary_excl_whidbey",
    ]
    sub_a = sens[sens["model_id"].isin(keep_ids)].copy()
    sub_a["ord"] = sub_a["model_id"].map({m: i for i, m in enumerate(keep_ids)})
    sub_a = sub_a.sort_values("ord")
    short_labels = {
        "S02_primary_depth": "Primary NB2 GLMM (+ DepthBin)",
        "S01_base_no_depth": "NB2 GLMM (no DepthBin)",
        "S03_depth_year_season": "+ DepthBin + Year + Season",
        "S04_effort_controlled": "+ DepthBin + log(Site effort)",
        "S05_excl_sog": "Excl. Strait of Georgia",
        "S08_excl_top1": "Excl. Top 1 site (31.7%)",
        "S09_excl_top3": "Excl. Top 3 sites (66.1%)",
        "S10_excl_top4": "Excl. Top 4 sites (72.8%)",
        "S12_excl_whidbey": "Excl. Whidbey Basin",
        "S13_whidbey_only": "Whidbey Basin only",
        "S14_survey_eelgrass_only": "Survey Eelgrass vs Nat. Reef",
        "S16_binary_all": "Binary detection OR (All)",
        "S17_binary_excl_whidbey": "Binary detection OR (Excl. Whidbey)",
    }
    sub_a["label"] = sub_a["model_id"].map(short_labels)
    sub_a["color"] = np.where(
        sub_a["model_id"] == "S02_primary_depth", GREEN,
        np.where(sub_a["model_id"].isin(["S12_excl_whidbey", "S13_whidbey_only", "S10_excl_top4", "S17_binary_excl_whidbey"]), ORANGE,
                 np.where(sub_a["model_id"] == "S14_survey_eelgrass_only", PURPLE, BLUE))
    )

    basin = pd.read_csv(BASIN_PREDS).sort_values("predicted_rate_hr", ascending=False).copy()
    basin["label"] = np.where(
        basin["low_effort_flag"],
        basin["Basin"] + "* (1.0 hr)",
        basin["Basin"] + " (" + basin["n_sites"].astype(int).astype(str) + " sites)",
    )
    basin["color"] = np.where(basin["low_effort_flag"], ORANGE, BLUE)

    length = pd.read_csv(LENGTH_TESTS).copy()
    length["label"] = length["comparison"].replace({
        "Soft Bottom only": "Soft Bottom: eelgrass vs no eelgrass*",
        "Natural Reef only": "Natural Reef: eelgrass vs no eelgrass",
        "Overall positive length distribution": "Overall: eelgrass vs no eelgrass",
        "Artificial Reef only": "Artificial Reef: eelgrass vs no eelgrass",
        "Kelp Forest only": "Kelp Forest: eelgrass vs no eelgrass",
    })
    length["is_withdrawn_sb"] = length["comparison"] == "Soft Bottom only"
    length["support"] = np.where(
        length["sparse_flag"], "Sparse/descriptive",
        np.where(length["is_withdrawn_sb"], "Withdrawn (imbalanced)", "Not significant")
    )
    length["color"] = length["support"].map({
        "Withdrawn (imbalanced)": ORANGE,
        "Not significant": BLUE,
        "Sparse/descriptive": GRAY,
    })
    length = length.sort_values(["sparse_flag", "ks_d"], ascending=[True, False])

    fig = plt.figure(figsize=(10.4, 11.8), constrained_layout=False)
    gs = fig.add_gridspec(3, 1, height_ratios=[1.55, 1.15, 0.85], hspace=0.45)

    # Panel A: Unified GLMM sensitivity forest plot
    ax1 = fig.add_subplot(gs[0, 0])
    y1 = np.arange(len(sub_a))[::-1]
    for yi, (_, row) in zip(y1, sub_a.iterrows()):
        is_p = row["model_id"] == "S02_primary_depth"
        ci_hi_clip = min(float(row["ci_high"]), 320.0)
        ax1.plot([float(row["ci_low"]), ci_hi_clip], [yi, yi], color=row["color"], lw=2.6 if is_p else 1.8, solid_capstyle="round")
        ax1.scatter(float(row["irr"]), yi, color=row["color"], s=(6.5 if is_p else 5.2) ** 2, zorder=3, edgecolor="white", linewidth=0.7)
        txt = f"{row['irr']:.2f} ({row['ci_low']:.2f}–{row['ci_high']:.2f}); {p_label(row['p_value'])}"
        ax1.text(360, yi, txt, va="center", ha="left", fontsize=7.5, clip_on=False)
    ax1.axvline(1.0, color="#444444", lw=1, ls="--", zorder=0)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(sub_a["label"].tolist(), fontsize=8.3)
    ax1.set_xscale("log")
    ax1.set_xlim(0.25, 340)
    ax1.grid(axis="x", color=LIGHT_GRAY, lw=0.6, alpha=0.8)
    ax1.spines[["top", "right"]].set_visible(False)
    ax1.set_title("A. Unified NB2 GLMM sensitivity (Site + Dive RE)", loc="left", fontsize=11.0, fontweight="bold", pad=12)
    ax1.set_xlabel("Incidence-rate ratio or odds ratio (log scale; dashed line = 1.0)", fontsize=9.2)
    ax1.text(360, len(sub_a) - 0.15, "IRR/OR (95% CI); p", ha="left", va="bottom", fontsize=8, fontweight="bold", clip_on=False)
    ax1.legend(
        handles=[
            Line2D([0], [0], marker="o", color="none", markerfacecolor=GREEN, markeredgecolor="white", markersize=7, label="Primary GLMM"),
            Line2D([0], [0], marker="o", color="none", markerfacecolor=BLUE, markeredgecolor="white", markersize=7, label="Covariate / site-leverage sensitivity"),
            Line2D([0], [0], marker="o", color="none", markerfacecolor=ORANGE, markeredgecolor="white", markersize=7, label="Whidbey / top-4 hotspot sensitivity"),
            Line2D([0], [0], marker="o", color="none", markerfacecolor=PURPLE, markeredgecolor="white", markersize=7, label="Survey-level habitat only"),
        ],
        loc="lower right", frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=7.6,
    )

    # Panel B: Natural-scale GLMM-predicted encounter rates per basin
    ax2 = fig.add_subplot(gs[1, 0])
    y2 = np.arange(len(basin))[::-1]
    for yi, (_, row) in zip(y2, basin.iterrows()):
        ax2.plot([float(row["ci_low"]), float(row["ci_high"])], [yi, yi], color=row["color"], lw=2.0, solid_capstyle="round")
        ax2.scatter(float(row["predicted_rate_hr"]), yi, color=row["color"], s=32, zorder=3, edgecolor="white", linewidth=0.7)
        txt = f"{row['predicted_rate_hr']:.2f} ({row['ci_low']:.2f}–{row['ci_high']:.2f}) | obs {row['observed_total_rate_hr']:.2f}"
        ax2.text(24, yi, txt, va="center", ha="left", fontsize=7.4, clip_on=False)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(basin["label"].tolist(), fontsize=8.3)
    ax2.set_xscale("log")
    ax2.set_xlim(0.0006, 22)
    ax2.grid(axis="x", color=LIGHT_GRAY, lw=0.6, alpha=0.8)
    ax2.spines[["top", "right"]].set_visible(False)
    ax2.set_title("B. Predicted basin encounter rates", loc="left", fontsize=11.0, fontweight="bold", pad=12)
    ax2.set_xlabel("Predicted encounter rate (individuals hr$^{-1}$; log scale; *low effort < 5 hr)", fontsize=9.2)
    ax2.text(24, len(basin) - 0.15, "Pred (95% CI) | Obs total/hr", ha="left", va="bottom", fontsize=7.8, fontweight="bold", clip_on=False)

    # Panel C: KS D with site-cluster bootstrap 95% CIs (imbalanced Soft Bottom perm. withdrawn)
    ax3 = fig.add_subplot(gs[2, 0])
    y3 = np.arange(len(length))[::-1]
    has_ci = {"ks_cluster_bootstrap_ci_low", "ks_cluster_bootstrap_ci_high"}.issubset(length.columns)
    for yi, (_, row) in zip(y3, length.iterrows()):
        d_val = float(row["ks_d"])
        if has_ci and pd.notna(row["ks_cluster_bootstrap_ci_low"]):
            lo, hi = float(row["ks_cluster_bootstrap_ci_low"]), float(row["ks_cluster_bootstrap_ci_high"])
            ax3.plot([lo, hi], [yi, yi], color=row["color"], lw=2.2, solid_capstyle="round")
            ci_txt = f" ({lo:.2f}–{hi:.2f})"
        else:
            ci_txt = ""
        ax3.scatter(d_val, yi, color=row["color"], s=42, zorder=3, edgecolor="white", linewidth=0.7)
        if bool(row["is_withdrawn_sb"]):
            lbl = f"{d_val:.3f}{ci_txt}; cal. p=0.376*"
        elif bool(row["sparse_flag"]):
            lbl = f"{d_val:.3f}{ci_txt}; p={row['ks_site_permutation_p']:.3f} [sparse]"
        else:
            lbl = f"{d_val:.3f}{ci_txt}; p={row['ks_site_permutation_p']:.3f}"
        ax3.text(1.06, yi, lbl, va="center", ha="left", fontsize=7.4, clip_on=False)
    ax3.set_yticks(y3)
    ax3.set_yticklabels(length["label"].tolist(), fontsize=8.3)
    ax3.set_xlim(0.0, 1.03)
    ax3.grid(axis="x", color=LIGHT_GRAY, lw=0.6, alpha=0.8)
    ax3.spines[["top", "right"]].set_visible(False)
    ax3.set_title("C. Length shape contrasts (bootstrap 95% CI)", loc="left", fontsize=11.0, fontweight="bold", pad=12)
    ax3.set_xlabel("Two-sample Kolmogorov–Smirnov distance (KS D) with site-cluster bootstrap 95% CI", fontsize=9.2)
    ax3.text(1.06, len(length) - 0.15, "KS D (95% CI); p", ha="left", va="bottom", fontsize=7.8, fontweight="bold", clip_on=False)
    ax3.legend(
        handles=[
            Line2D([0], [0], marker="o", color="none", markerfacecolor=ORANGE, markeredgecolor="white", markersize=7, label="*Imbalanced (uncal. perm. withdrawn; site-median p=0.671)"),
            Line2D([0], [0], marker="o", color="none", markerfacecolor=BLUE, markeredgecolor="white", markersize=7, label="Not significant"),
            Line2D([0], [0], marker="o", color="none", markerfacecolor=GRAY, markeredgecolor="white", markersize=7, label="Sparse subgroup"),
        ],
        loc="upper center", bbox_to_anchor=(0.50, -0.35), ncol=2, frameon=False, fontsize=7.6,
    )

    fig.subplots_adjust(left=0.31, right=0.74, top=0.95, bottom=0.05)

    png = FIGDIR / "S1_survey_statistical_summary.png"
    pdf = FIGDIR / "S1_survey_statistical_summary.pdf"
    tif = SUBDIR / "S1_Fig.tif"
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.10)

    # Render at 600 DPI and aspect-preserving Lanczos-fit inside PLOS ONE max 7.50 x 8.75 in (2250 x 2625 px at 300 DPI).
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=600, facecolor="white", bbox_inches="tight", pad_inches=0.10)
    buf.seek(0)
    with Image.open(buf) as raw_im:
        im = raw_im.convert("RGB")
        max_w, max_h = 2250, 2625
        scale = min(max_w / im.width, max_h / im.height)
        new_size = (int(round(im.width * scale)), int(round(im.height * scale)))
        fitted = im.resize(new_size, Image.Resampling.LANCZOS)
        fitted.save(png, format="PNG", dpi=(300, 300))
        fitted.save(tif, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    plt.close(fig)
    print(f"Wrote {png}, {pdf}, {tif} ({new_size[0]}x{new_size[1]} px @ 300 DPI)")


if __name__ == "__main__":
    main()
