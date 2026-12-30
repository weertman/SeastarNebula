"""
Figure 3 draft: encounter rates by basin and site-level eelgrass status.

Single-panel grouped bar plot. Bar heights are mean row-level Pycnopodia
encounter rates, whiskers are standard errors, and colors indicate whether a
site had eelgrass recorded during surveys.
"""

from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

import figure_1_site_map as fig1  # noqa: E402

DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "publication_figures"
SOURCE_DIR = OUTPUT_DIR / "sources"
SUBMISSION_DIR = OUTPUT_DIR / "submission"
QC_DIR = OUTPUT_DIR / "qc"

COUNT_FILE = DATA_DIR / "PycnoCountCLean_12_31_2025.csv"

EELGRASS_COLORS = {
    "Eelgrass at site": "#28C340",
    "No eelgrass at site": "#A12CB3",
}
EELGRASS_ORDER = ["Eelgrass at site", "No eelgrass at site"]

ALL_BASINS = [
    "Howe Sound",
    "Strait of Georgia",
    "San Juan",
    "Strait of Juan de Fuca",
    "Admiralty Inlet",
    "Whidbey",
    "Central",
    "South",
    "Hood Canal",
]
BASIN_LABEL_MAP = {
    "Howe Sound": "Howe\nSound",
    "Strait of Georgia": "Strait of\nGeorgia",
    "San Juan": "San\nJuan",
    "Strait of Juan de Fuca": "Strait of\nJuan de Fuca",
    "Admiralty Inlet": "Admiralty\nInlet",
    "Whidbey": "Whidbey",
    "Central": "Central",
    "South": "South",
    "Hood Canal": "Hood\nCanal",
}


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


def load_plot_data() -> pd.DataFrame:
    df = pd.read_csv(COUNT_FILE)
    df = df[df["Basin"] != "Queen Charlotte Strait"].copy()
    df["Survey.Time"] = pd.to_numeric(df["Survey.Time"], errors="coerce")
    df["Pycnopodia_count"] = pd.to_numeric(df["Pycnopodia_count"], errors="coerce").fillna(0)
    df["EncounterRateHr"] = np.where(
        df["Survey.Time"] > 0,
        df["Pycnopodia_count"] / df["Survey.Time"] * 60,
        np.nan,
    )
    df["SiteHasEelgrass"] = df.groupby("SiteName")["HabitatType"].transform(lambda x: (x == "Eelgrass").any())
    df["EelgrassStatus"] = np.where(df["SiteHasEelgrass"], "Eelgrass at site", "No eelgrass at site")
    df = df.dropna(subset=["Basin", "EncounterRateHr", "EelgrassStatus"])
    df = df[df["Basin"].isin(ALL_BASINS)].copy()
    return df


def summarize(plot_data: pd.DataFrame) -> pd.DataFrame:
    summary = plot_data.groupby(["Basin", "EelgrassStatus"], observed=False).agg(
        rows=("EncounterRateHr", "count"),
        sites=("SiteName", "nunique"),
        mean_encounter_rate=("EncounterRateHr", "mean"),
        sd_encounter_rate=("EncounterRateHr", "std"),
        se_encounter_rate=("EncounterRateHr", lambda x: x.std(ddof=1) / np.sqrt(x.count())),
        max_encounter_rate=("EncounterRateHr", "max"),
    ).reset_index()
    summary["Basin"] = pd.Categorical(summary["Basin"], ALL_BASINS, ordered=True)
    summary["EelgrassStatus"] = pd.Categorical(summary["EelgrassStatus"], EELGRASS_ORDER, ordered=True)
    summary = summary.sort_values(["Basin", "EelgrassStatus"])
    summary = summary[summary["rows"] > 0].copy()
    return summary


def basin_order_by_eelgrass_rate(summary: pd.DataFrame) -> list[str]:
    """Rank basins by the eelgrass-at-site mean encounter rate, descending."""
    eelgrass_means = (
        summary[summary["EelgrassStatus"] == "Eelgrass at site"]
        .set_index("Basin")["mean_encounter_rate"]
        .astype(float)
        .to_dict()
    )
    return sorted(
        ALL_BASINS,
        key=lambda basin: (eelgrass_means.get(basin, -np.inf), -ALL_BASINS.index(basin)),
        reverse=True,
    )


def write_qc(plot_data: pd.DataFrame, summary: pd.DataFrame):
    QC_DIR.mkdir(parents=True, exist_ok=True)
    plot_data.to_csv(QC_DIR / "Fig3_basin_eelgrass_encounter_rate_plot_data.csv", index=False)
    summary.to_csv(QC_DIR / "Fig3_basin_eelgrass_encounter_rate_summary.csv", index=False)
    pd.DataFrame({"rank_order": range(1, len(basin_order_by_eelgrass_rate(summary)) + 1), "Basin": basin_order_by_eelgrass_rate(summary)}).to_csv(
        QC_DIR / "Fig3_basin_rank_order_by_eelgrass_encounter_rate.csv",
        index=False,
    )


def make_figure(summary: pd.DataFrame, plot_data: pd.DataFrame) -> plt.Figure:
    setup_style()
    fig, ax = plt.subplots(figsize=(7.5, 4.9), constrained_layout=True)

    glmm_file = OUTPUT_DIR / "stats" / "glmm_marginal_predictions_basin_eelgrass.csv"
    glmm_pred = pd.read_csv(glmm_file) if glmm_file.exists() else pd.DataFrame()

    # Site-level total-effort rates
    site_df = plot_data.groupby(["Basin", "EelgrassStatus", "SiteName"], as_index=False).agg(
        total_pycno=("Pycnopodia_count", "sum"),
        total_hours=("Survey.Time", lambda x: x.sum() / 60.0),
    )
    site_df = site_df[site_df["total_hours"] > 0].copy()
    site_df["SiteRateHr"] = site_df["total_pycno"] / site_df["total_hours"]

    # Rank basins left-to-right by GLMM Eelgrass-at-site marginal predicted rate (matching Fig 2A)
    if not glmm_pred.empty:
        eg_pred = glmm_pred[glmm_pred["EelgrassStatus"] == "Eelgrass at site"]
        rate_map = dict(zip(eg_pred["Basin"], eg_pred["predicted_rate_hr"]))
    else:
        basin_tot_eg = (
            site_df[site_df["EelgrassStatus"] == "Eelgrass at site"]
            .groupby("Basin", as_index=False)
            .agg(c=("total_pycno", "sum"), h=("total_hours", "sum"))
        )
        basin_tot_eg["rate"] = basin_tot_eg["c"] / basin_tot_eg["h"]
        rate_map = dict(zip(basin_tot_eg["Basin"], basin_tot_eg["rate"]))
    basin_order = sorted(ALL_BASINS, key=lambda b: (rate_map.get(b, -1.0), -ALL_BASINS.index(b)), reverse=True)

    basin_labels = [
        (BASIN_LABEL_MAP[b] + "*") if b == "Strait of Georgia" else BASIN_LABEL_MAP[b]
        for b in basin_order
    ]
    x_centers = np.arange(len(basin_order)) * 1.45
    dodge = {EELGRASS_ORDER[0]: -0.26, EELGRASS_ORDER[1]: 0.26}
    rng = np.random.default_rng(42)

    for status in EELGRASS_ORDER:
        color = EELGRASS_COLORS[status]
        for idx, basin in enumerate(basin_order):
            sub_sites = site_df[(site_df["Basin"] == basin) & (site_df["EelgrassStatus"] == status)]
            if sub_sites.empty:
                continue
            xc = x_centers[idx] + dodge[status]
            jitter = rng.uniform(-0.12, 0.12, size=len(sub_sites))
            ax.scatter(
                xc + jitter,
                sub_sites["SiteRateHr"],
                s=22,
                color=color,
                alpha=0.50,
                edgecolor="#333333",
                linewidth=0.4,
                zorder=3,
            )
            max_y = float(sub_sites["SiteRateHr"].max())
            if not glmm_pred.empty:
                prow = glmm_pred[(glmm_pred["Basin"] == basin) & (glmm_pred["EelgrassStatus"] == status)]
                if not prow.empty and pd.notna(prow.iloc[0]["predicted_rate_hr"]):
                    r = prow.iloc[0]
                    ci_hi_plot = min(float(r["ci_high"]), 100.0)
                    ax.errorbar(
                        xc,
                        float(r["predicted_rate_hr"]),
                        yerr=[[max(0.0, float(r["predicted_rate_hr"]) - float(r["ci_low"]))],
                              [max(0.0, ci_hi_plot - float(r["predicted_rate_hr"]))]],
                        fmt="D",
                        markersize=5.4,
                        color=color,
                        markeredgecolor="black",
                        markeredgewidth=0.9,
                        ecolor="black",
                        elinewidth=1.1,
                        capsize=2.8,
                        zorder=6,
                    )
                    max_y = max(max_y, ci_hi_plot)
            n_sites = len(sub_sites)
            n_rows = int(summary[(summary["Basin"] == basin) & (summary["EelgrassStatus"] == status)]["rows"].iloc[0])
            ax.annotate(
                f"n={n_sites}\n({n_rows})",
                xy=(xc, max_y),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=5.6,
                color="#333333",
                linespacing=0.95,
                zorder=7,
            )

    ax.set_yscale("symlog", linthresh=0.5)
    ax.set_ylim(-0.06, 150)
    ax.set_yticks([0, 0.25, 0.5, 1, 2, 5, 10, 20, 50, 100])
    ax.set_yticklabels(["0", "0.25", "0.5", "1", "2", "5", "10", "20", "50", "100"])
    ax.set_xticks(x_centers, labels=basin_labels)
    ax.set_xlabel("Basin (*low effort: 1.0 hr total across 2 sites)", labelpad=6)
    ax.set_ylabel("Encounter rate ($\\it{Pycnopodia}$ hr$^{-1}$, symlog)")
    ax.grid(axis="y", color="#E4E4E4", linewidth=0.5, zorder=0)
    ax.tick_params(axis="x", rotation=32, bottom=True, length=3.5, width=0.8, color="#333333", labelsize=8.5)
    for label in ax.get_xticklabels():
        label.set_ha("right")
        label.set_rotation_mode("anchor")
    ax.tick_params(axis="y", left=True, length=3.5, width=0.8, color="#333333")
    ax.spines[["top", "right"]].set_visible(False)

    handles = [
        plt.Line2D([0], [0], color=EELGRASS_COLORS[s], lw=0, marker="D", markeredgecolor="black", markersize=5.5, label=f"{s} (GLMM ± 95% CI)")
        for s in EELGRASS_ORDER
    ] + [
        plt.Line2D([0], [0], color="#666666", lw=0, marker="o", alpha=0.55, markeredgecolor="#333333", markersize=4.5, label="Site rate; n = sites, (surveys)")
    ]
    ax.legend(handles=handles, loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.5)
    return fig


def main():
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    SUBMISSION_DIR.mkdir(parents=True, exist_ok=True)

    plot_data = load_plot_data()
    summary = summarize(plot_data)
    write_qc(plot_data, summary)

    fig = make_figure(summary, plot_data)
    png = SOURCE_DIR / "Fig3_basin_eelgrass_encounter_rate.png"
    pdf = SOURCE_DIR / "Fig3_basin_eelgrass_encounter_rate.pdf"
    tif = SUBMISSION_DIR / "Fig3.tif"
    fig.savefig(png, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig1.save_plos_tiff(fig, tif, dpi=300)
    plt.close(fig)

    print(f"Saved draft PNG: {png}")
    print(f"Saved editable PDF: {pdf}")
    print(f"Saved PLOS-style TIFF: {tif}")
    print(f"Rows plotted: {len(plot_data)}")
    print(f"Sites plotted: {plot_data['SiteName'].nunique()}")
    print(f"Basins plotted: {summary['Basin'].nunique()}")


if __name__ == "__main__":
    main()
