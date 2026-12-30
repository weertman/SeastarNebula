"""
Figure 2 draft: encounter rates and size distributions by habitat/eelgrass status.

Panel A: survey-transect encounter rate by substrate grouping, dodged by whether
         the site had eelgrass recorded.
Panel B: individual Pycnopodia length density by whether the site had eelgrass
         recorded, with the distribution for individuals observed on eelgrass
         transects overlaid.
"""

from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from PIL import Image

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

import figure_1_site_map as fig1  # noqa: E402

DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "publication_figures"
SOURCE_DIR = OUTPUT_DIR / "sources"
SUBMISSION_DIR = OUTPUT_DIR / "submission"
QC_DIR = OUTPUT_DIR / "qc"

COUNT_FILE = DATA_DIR / "PycnoCountCLean_12_31_2025.csv"
LENGTH_FILE = DATA_DIR / "PycnoLengthCLean_12_31_2025.csv"
PANEL_A_INSET_IMAGE = PROJECT_ROOT / "docs" / "assets" / "pycnopodia_eelgrass_adam_obaza.jpg"

EELGRASS_COLORS = {
    "Eelgrass at site": "#28C340",
    "No eelgrass at site": "#A12CB3",
}
# Ordered left-to-right by primary NB2 GLMM Eelgrass-at-site marginal predicted rate
SUBSTRATE_ORDER = ["Natural Reef", "Soft Bottom", "Kelp Forest", "Eelgrass", "Artificial Reef"]
SUBSTRATE_LABELS = ["Natural Reef", "Soft Bottom", "Kelp Forest", "Eelgrass", "Artificial Reef"]
EELGRASS_ORDER = ["Eelgrass at site", "No eelgrass at site"]
EELGRASS_TRANSECT_LABEL = "Eelgrass transect"
EELGRASS_TRANSECT_COLOR = "#607A2C"
PANEL_A_HABITATS = set(SUBSTRATE_ORDER)
STATS_DIR = OUTPUT_DIR / "stats"
GLMM_HAB_PRED_FILE = STATS_DIR / "glmm_marginal_predictions_habitat_eelgrass.csv"


def setup_style():
    mpl.rcParams.update({
        "font.family": "Liberation Sans",
        "font.size": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    sns.set_theme(style="white", rc={
        "font.family": "Liberation Sans",
        "axes.edgecolor": "#666666",
        "axes.linewidth": 0.8,
    })


def site_has_eelgrass(df: pd.DataFrame) -> pd.Series:
    return df.groupby("SiteName")["HabitatType"].transform(lambda x: (x == "Eelgrass").any())


def load_panel_a_data() -> pd.DataFrame:
    df = pd.read_csv(COUNT_FILE)
    df = df[df["Basin"] != "Queen Charlotte Strait"].copy()
    df["Survey.Time"] = pd.to_numeric(df["Survey.Time"], errors="coerce")
    df["Pycnopodia_count"] = pd.to_numeric(df["Pycnopodia_count"], errors="coerce").fillna(0)
    df["EncounterRateHr"] = np.where(
        df["Survey.Time"] > 0,
        df["Pycnopodia_count"] / df["Survey.Time"] * 60,
        np.nan,
    )
    df["SiteHasEelgrass"] = site_has_eelgrass(df)
    df["EelgrassStatus"] = np.where(df["SiteHasEelgrass"], "Eelgrass at site", "No eelgrass at site")

    panel = df[df["HabitatType"].isin(PANEL_A_HABITATS)].copy()
    panel["SubstrateGroup"] = panel["HabitatType"]
    panel = panel.dropna(subset=["EncounterRateHr", "SubstrateGroup", "EelgrassStatus"])
    return panel


def load_panel_b_data() -> pd.DataFrame:
    df = pd.read_csv(LENGTH_FILE)
    df = df[df["Basin"] != "Queen Charlotte Strait"].copy()
    df["Length_cm"] = pd.to_numeric(df["Length(cm)"].astype(str).str.strip(), errors="coerce")
    df["SiteHasEelgrass"] = site_has_eelgrass(df)
    df["EelgrassStatus"] = np.where(df["SiteHasEelgrass"], "Eelgrass at site", "No eelgrass at site")
    individuals = df[df["Length_cm"] > 0].copy()
    individuals = individuals.dropna(subset=["Length_cm", "EelgrassStatus"])
    return individuals


def write_qc(panel_a: pd.DataFrame, panel_b: pd.DataFrame):
    QC_DIR.mkdir(parents=True, exist_ok=True)
    panel_a_summary = panel_a.groupby(["SubstrateGroup", "EelgrassStatus"], observed=False).agg(
        rows=("EncounterRateHr", "count"),
        sites=("SiteName", "nunique"),
        median_encounter_rate=("EncounterRateHr", "median"),
        mean_encounter_rate=("EncounterRateHr", "mean"),
        sd_encounter_rate=("EncounterRateHr", "std"),
        se_encounter_rate=("EncounterRateHr", lambda x: x.std(ddof=1) / np.sqrt(x.count())),
        max_encounter_rate=("EncounterRateHr", "max"),
    ).reset_index()
    panel_a_summary["SubstrateGroup"] = pd.Categorical(panel_a_summary["SubstrateGroup"], SUBSTRATE_ORDER, ordered=True)
    panel_a_summary["EelgrassStatus"] = pd.Categorical(panel_a_summary["EelgrassStatus"], EELGRASS_ORDER, ordered=True)
    panel_a_summary = panel_a_summary.sort_values(["SubstrateGroup", "EelgrassStatus"])
    panel_a_summary = panel_a_summary[panel_a_summary["rows"] > 0]
    panel_b_summary = panel_b.groupby("EelgrassStatus", observed=False).agg(
        individuals=("Length_cm", "count"),
        sites=("SiteName", "nunique"),
        mean_length_cm=("Length_cm", "mean"),
        median_length_cm=("Length_cm", "median"),
        min_length_cm=("Length_cm", "min"),
        max_length_cm=("Length_cm", "max"),
    ).reset_index()
    eelgrass_transect = panel_b.loc[panel_b["HabitatType"] == "Eelgrass"]
    eelgrass_transect_summary = pd.DataFrame([{
        "EelgrassStatus": EELGRASS_TRANSECT_LABEL,
        "individuals": eelgrass_transect["Length_cm"].count(),
        "sites": eelgrass_transect["SiteName"].nunique(),
        "mean_length_cm": eelgrass_transect["Length_cm"].mean(),
        "median_length_cm": eelgrass_transect["Length_cm"].median(),
        "min_length_cm": eelgrass_transect["Length_cm"].min(),
        "max_length_cm": eelgrass_transect["Length_cm"].max(),
    }])
    panel_b_summary = pd.concat([panel_b_summary, eelgrass_transect_summary], ignore_index=True)
    panel_a_summary.to_csv(QC_DIR / "Fig2_panel_A_encounter_rate_bar_summary.csv", index=False)
    panel_b_summary.to_csv(QC_DIR / "Fig2_panel_B_size_distribution_summary.csv", index=False)
    panel_a.to_csv(QC_DIR / "Fig2_panel_A_plot_data.csv", index=False)
    panel_b.to_csv(QC_DIR / "Fig2_panel_B_plot_data.csv", index=False)


def add_photo_inset(ax) -> None:
    """Add Adam Obaza's eelgrass/*Pycnopodia* photograph in the open upper-right of Panel B."""
    if not PANEL_A_INSET_IMAGE.exists():
        raise FileNotFoundError(f"Inset image not found: {PANEL_A_INSET_IMAGE}")

    with Image.open(PANEL_A_INSET_IMAGE) as image:
        inset_image = np.asarray(image.convert("RGB"))

    inset = inset_axes(
        ax,
        width="64%",
        height="52%",
        loc="upper right",
        bbox_to_anchor=(0.0, -0.14, 1.0, 1.0),
        bbox_transform=ax.transAxes,
        borderpad=0.35,
    )
    inset.imshow(inset_image)
    inset.text(
        0.97,
        0.05,
        "Adam Obaza",
        transform=inset.transAxes,
        ha="right",
        va="bottom",
        color="white",
        alpha=0.72,
        fontsize=6.8,
        fontstyle="italic",
    )
    inset.set_xticks([])
    inset.set_yticks([])
    inset.set_zorder(10)
    for spine in inset.spines.values():
        spine.set_visible(True)
        spine.set_color("white")
        spine.set_linewidth(1.1)


def make_figure(panel_a: pd.DataFrame, panel_b: pd.DataFrame) -> plt.Figure:
    setup_style()
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(7.5, 4.05),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.22, 1.15]},
    )
    ax_a, ax_b = axes

    # Site-level total-effort encounter rates within each transect habitat x site eelgrass group
    site_hab = panel_a.groupby(["SubstrateGroup", "EelgrassStatus", "SiteName"], observed=False).agg(
        total_pycno=("Pycnopodia_count", "sum"),
        total_hours=("Survey.Time", lambda x: x.sum() / 60.0),
        n_surveys=("Pycnopodia_count", "size"),
    ).reset_index()
    site_hab = site_hab[site_hab["total_hours"] > 0].copy()
    site_hab["SiteRateHr"] = site_hab["total_pycno"] / site_hab["total_hours"]

    glmm_pred = pd.read_csv(GLMM_HAB_PRED_FILE) if GLMM_HAB_PRED_FILE.exists() else pd.DataFrame()
    rng = np.random.default_rng(42)

    x_centers = np.arange(len(SUBSTRATE_ORDER)) * 1.42
    dodge = {EELGRASS_ORDER[0]: -0.26, EELGRASS_ORDER[1]: 0.26}

    for status in EELGRASS_ORDER:
        color = EELGRASS_COLORS[status]
        for idx, hab in enumerate(SUBSTRATE_ORDER):
            sub_sites = site_hab[(site_hab["SubstrateGroup"] == hab) & (site_hab["EelgrassStatus"] == status)]
            if sub_sites.empty:
                continue
            xc = x_centers[idx] + dodge[status]
            jitter = rng.uniform(-0.12, 0.12, size=len(sub_sites))
            ax_a.scatter(
                xc + jitter,
                sub_sites["SiteRateHr"],
                s=18,
                color=color,
                alpha=0.45,
                edgecolor="#333333",
                linewidth=0.35,
                zorder=3,
            )
            # Overlay GLMM marginal prediction + 95% CI
            if not glmm_pred.empty:
                prow = glmm_pred[(glmm_pred["HabitatType"] == hab) & (glmm_pred["EelgrassStatus"] == status)]
                if not prow.empty:
                    r = prow.iloc[0]
                    ax_a.errorbar(
                        xc,
                        r["predicted_rate_hr"],
                        yerr=[[max(0.0, r["predicted_rate_hr"] - r["ci_low"])], [max(0.0, r["ci_high"] - r["predicted_rate_hr"])]],
                        fmt="D",
                        markersize=5.2,
                        color=color,
                        markeredgecolor="black",
                        markeredgewidth=0.9,
                        ecolor="black",
                        elinewidth=1.2,
                        capsize=3,
                        zorder=6,
                    )
            # Annotate n sites along top
            y_top = max(float(sub_sites["SiteRateHr"].max()), 1.0)
            ax_a.annotate(
                f"n={len(sub_sites)}",
                xy=(xc, y_top),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=6.1,
                color="#333333",
                zorder=7,
            )

    ax_a.set_yscale("symlog", linthresh=1.0)
    ax_a.set_ylim(-0.08, 125)
    ax_a.set_yticks([0, 0.5, 1, 2, 5, 10, 20, 50, 100])
    ax_a.set_yticklabels(["0", "0.5", "1", "2", "5", "10", "20", "50", "100"])
    ax_a.set_xticks(x_centers)
    ax_a.set_xticklabels(SUBSTRATE_LABELS, rotation=28, ha="right", rotation_mode="anchor")
    ax_a.set_xlabel("Transect habitat type")
    ax_a.set_ylabel("Encounter rate ($\\it{Pycnopodia}$ hr$^{-1}$, symlog)")
    ax_a.grid(axis="y", color="#E4E4E4", linewidth=0.5, zorder=0)
    ax_a.tick_params(axis="x", bottom=True, length=3.5, width=0.8, color="#333333")
    ax_a.tick_params(axis="y", left=True, length=3.5, width=0.8, color="#333333")
    ax_a.text(-0.10, 1.02, "A", transform=ax_a.transAxes, fontsize=11, fontweight="bold", va="bottom")
    ax_a.spines[["top", "right"]].set_visible(False)

    # Panel B: Boundary-clipped KDE (>= 0 cm); photo inset in open upper-right; shared bottom legend
    x_max = float(np.ceil(panel_b["Length_cm"].max() / 10.0) * 10.0)
    eg_site = panel_b[panel_b["EelgrassStatus"] == "Eelgrass at site"]
    noeg_site = panel_b[panel_b["EelgrassStatus"] == "No eelgrass at site"]
    eg_tran = panel_b[panel_b["HabitatType"] == "Eelgrass"]

    for sub, col, ls in [
        (eg_site, EELGRASS_COLORS["Eelgrass at site"], "-"),
        (noeg_site, EELGRASS_COLORS["No eelgrass at site"], "-"),
        (eg_tran, EELGRASS_TRANSECT_COLOR, "--"),
    ]:
        sns.kdeplot(
            data=sub,
            x="Length_cm",
            color=col,
            fill=False,
            linewidth=2.0,
            linestyle=ls,
            bw_adjust=0.6,
            clip=(0.0, x_max),
            ax=ax_b,
        )

    # Minimal short maturity marker at the bottom of Panel B (~25 cm) without crossing the curves
    ax_b.plot([25.0, 25.0], [0.0, 0.0092], color="#333333", linewidth=1.3, linestyle="-", zorder=6)
    ax_b.text(
        23.5,
        0.0012,
        "~25 cm\nmaturity",
        ha="right",
        va="bottom",
        fontsize=6.8,
        color="#333333",
        linespacing=1.05,
        zorder=7,
    )

    ax_b.set_xlabel("Ray-to-ray diameter (cm)")
    ax_b.set_ylabel("Density")
    ax_b.set_xlim(0.0, x_max)
    ax_b.set_ylim(0.0, 0.082)
    ax_b.tick_params(axis="both", which="major", bottom=True, left=True, length=3.5, width=0.8, color="#333333")
    ax_b.text(-0.10, 1.02, "B", transform=ax_b.transAxes, fontsize=11, fontweight="bold", va="bottom")
    ax_b.spines[["top", "right"]].set_visible(False)
    if ax_b.get_legend() is not None:
        ax_b.get_legend().remove()
    add_photo_inset(ax_b)

    # Shared whole-figure bottom legend (matching original Fig 2 placement & style)
    handles = [
        plt.Line2D(
            [0], [0],
            color=EELGRASS_COLORS[label],
            linewidth=2.3,
            marker="D",
            markeredgecolor="black",
            markeredgewidth=0.7,
            markersize=5.2,
            label=label,
        )
        for label in EELGRASS_ORDER
    ]
    handles.append(
        plt.Line2D(
            [0], [0],
            color=EELGRASS_TRANSECT_COLOR,
            linewidth=2.3,
            linestyle="--",
            label=EELGRASS_TRANSECT_LABEL,
        )
    )
    handles.append(
        plt.Line2D(
            [0], [0],
            color="#777777",
            linewidth=0,
            marker="o",
            alpha=0.55,
            markeredgecolor="#333333",
            markersize=4.5,
            label="Site rate (n = sites)",
        )
    )
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.52, -0.07),
        ncol=4,
        frameon=False,
        fontsize=8.0,
        columnspacing=1.2,
        handletextpad=0.5,
    )
    return fig


def main():
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    SUBMISSION_DIR.mkdir(parents=True, exist_ok=True)

    panel_a = load_panel_a_data()
    panel_b = load_panel_b_data()
    write_qc(panel_a, panel_b)

    fig = make_figure(panel_a, panel_b)
    png = SOURCE_DIR / "Fig2_habitat_eelgrass_size.png"
    pdf = SOURCE_DIR / "Fig2_habitat_eelgrass_size.pdf"
    tif = SUBMISSION_DIR / "Fig2.tif"
    fig.savefig(png, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig1.save_plos_tiff(fig, tif, dpi=300)
    plt.close(fig)

    print(f"Saved draft PNG: {png}")
    print(f"Saved editable PDF: {pdf}")
    print(f"Saved PLOS-style TIFF: {tif}")
    print(f"Panel A rows: {len(panel_a)}")
    print(f"Panel A sites: {panel_a['SiteName'].nunique()}")
    print(f"Panel B individual lengths: {len(panel_b)}")
    print(f"Panel B sites: {panel_b['SiteName'].nunique()}")


if __name__ == "__main__":
    main()
