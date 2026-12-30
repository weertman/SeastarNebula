"""
Figure 4 draft: ShoreZone feature prediction loss and refugia/eelgrass encounter rates.

Panel A: random-forest permutation prediction loss by dropped ShoreZone feature.
Panel B: mean site-level Pycnopodia encounter rate by ShoreZone protected-exposure
         status, dodged by continuous ShoreZone eelgrass status.
"""

from pathlib import Path
import re
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

import figure_1_site_map as fig1  # noqa: E402

OUTPUT_DIR = PROJECT_ROOT / "outputs" / "publication_figures"
SOURCE_DIR = OUTPUT_DIR / "sources"
SUBMISSION_DIR = OUTPUT_DIR / "submission"
QC_DIR = OUTPUT_DIR / "qc"

SHOREZONE_DIR = PROJECT_ROOT / "outputs" / "15_shorezone_site_analysis"
RECOVERY_DIR = PROJECT_ROOT / "outputs" / "16_shorezone_recovery_analysis"

FEATURE_IMPORTANCE_FILE = RECOVERY_DIR / "feature_importance_permutation.csv"
SITE_SUMMARY_FILE = SHOREZONE_DIR / "site_shorezone_pycno_summary.csv"
ZOS_PROPORTIONS_FILE = SHOREZONE_DIR / "shorezone_ZOS_UNIT_proportions.csv"
EXP_PROPORTIONS_FILE = SHOREZONE_DIR / "shorezone_EXP_CLASS_proportions.csv"

STATUS_COLORS = {
    "Eelgrass: continuous": "#28C340",
    "Other": "#A12CB3",
}
EELGRASS_ORDER = ["Eelgrass: continuous", "Other"]
REFUGIA_ORDER = ["Protected / very protected", "Other exposure"]


def setup_style():
    sns.set_theme(style="white", rc={
        "font.family": "Liberation Sans",
        "axes.edgecolor": "#666666",
        "axes.linewidth": 0.8,
    })
    mpl.rcParams.update({
        "font.family": "Liberation Sans",
        "font.size": 8.5,
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


BC_CLASS_LABELS = {
    "30": "Sand beach",
}

HAB_CALC_LABELS = {
    # Washington ShoreZone Data Dictionary, Appendix A, Habitat and Bio-Exposure
    # Classification: codes 6-10 are mobile/partially mobile substrates.
    "7": "Low-exposure sand/gravel habitat",
    "8": "Estuarine sand/mud habitat",
}

UNIT_FIELD_LABELS = {
    "ZOS_UNIT": "Eelgrass",
    "OYS_UNIT": "Oyster beds",
    "FUC_UNIT": "Fucus band",
    "ULV_UNIT": "Ulva green algae",
    "MUS_UNIT": "Mussel-barnacle band",
    "NER_UNIT": "Bull kelp",
}

ABUNDANCE_LABELS = {
    "C": "continuous",
    "P": "patchy",
    "": "absent",
}

EXP_CLASS_LABELS = {
    "E": "exposed",
    "P": "protected",
    "SE": "semi-exposed",
    "SP": "semi-protected",
    "VE": "very exposed",
    "VP": "very protected",
    "X": "undetermined exposure",
}

SED_SOURCE_LABELS = {
    "A": "alongshore sediment source",
    "B": "backshore sediment source",
    "F": "fluvial sediment source",
    "O": "offshore sediment source",
}

SED_ABUND_LABELS = {
    "A": "abundant sediment",
    "M": "moderate sediment",
    "S": "scarce sediment",
}

ZONECOMP_LABELS = {
    "A1 B1 B2 C1": "Supratidal + two intertidal + subtidal components",
}


def _clean_code(value: str) -> str:
    value = str(value).strip()
    value = re.sub(r"\.0\b", "", value)
    return value


def sentence_case_label(label: str) -> str:
    """Capitalize the first character of a publication-facing axis label."""
    return label[:1].upper() + label[1:] if label else label


def pretty_feature_name(feature: str) -> str:
    """Convert compact ShoreZone feature codes to data-dictionary labels."""
    text = _clean_code(feature)
    if "_" not in text:
        return sentence_case_label(text)

    label = None
    for field in sorted(UNIT_FIELD_LABELS, key=len, reverse=True):
        prefix = f"{field}_"
        if text.startswith(prefix):
            code = text[len(prefix):].strip()
            status = ABUNDANCE_LABELS.get(code, code.lower())
            label = f"{UNIT_FIELD_LABELS[field]}: {status}"
            break

    if label is None and text.startswith("BC_CLASS_"):
        code = _clean_code(text.removeprefix("BC_CLASS_"))
        label = f"BC shoreline type: {BC_CLASS_LABELS.get(code, code)}"

    if label is None and text.startswith("HAB_CALC_"):
        code = _clean_code(text.removeprefix("HAB_CALC_"))
        label = HAB_CALC_LABELS.get(code, f"Habitat/bio-exposure class {code}")

    if label is None and text.startswith("EXP_CLASS_"):
        code = text.removeprefix("EXP_CLASS_").strip()
        label = f"Wave exposure: {EXP_CLASS_LABELS.get(code, code)}"

    if label is None and text.startswith("SED_SOURCE_"):
        code = text.removeprefix("SED_SOURCE_").strip()
        label = SED_SOURCE_LABELS.get(code, f"sediment source {code}")

    if label is None and text.startswith("SED_ABUND_"):
        code = text.removeprefix("SED_ABUND_").strip()
        label = SED_ABUND_LABELS.get(code, f"sediment abundance {code}")

    if label is None and text.startswith("ZONECOMP_"):
        code = text.removeprefix("ZONECOMP_").strip()
        label = ZONECOMP_LABELS.get(code, f"Across-shore components: {code}")

    if label is None:
        label = text.replace("_", " ").strip()
    return sentence_case_label(label)


def load_panel_a(top_n: int = 15) -> pd.DataFrame:
    df = pd.read_csv(FEATURE_IMPORTANCE_FILE)
    df = df.rename(columns={"Importance_Mean": "PredictionLoss", "Importance_Std": "PredictionLossSE"})
    df = df.sort_values("PredictionLoss", ascending=False).head(top_n).copy()
    df["FeatureLabel"] = df["Feature"].map(pretty_feature_name)
    df.to_csv(QC_DIR / "Fig4_panel_A_prediction_loss_features.csv", index=False)
    return df


def load_panel_b() -> tuple[pd.DataFrame, pd.DataFrame, bool]:
    site = pd.read_csv(SITE_SUMMARY_FILE)
    zos = pd.read_csv(ZOS_PROPORTIONS_FILE)
    zos_abs = next(c for c in zos.columns if c.startswith("ZOS_UNIT_") and c.strip() == "ZOS_UNIT_")
    df = site.merge(zos[["SiteName", "ZOS_UNIT_C", "ZOS_UNIT_P", zos_abs]], on="SiteName", how="left")
    df = df.dropna(subset=["MeanEncounterRate"]).copy()
    # Compute total-effort rate if TotalPycnoCount & TotalSurveyTime exist
    if {"TotalPycnoCount", "TotalSurveyTime"}.issubset(df.columns):
        df["TotalRateHr"] = np.where(df["TotalSurveyTime"] > 0, df["TotalPycnoCount"] / (df["TotalSurveyTime"] / 60.0), df["MeanEncounterRate"])
    else:
        df["TotalRateHr"] = df["MeanEncounterRate"]

    has_exp = EXP_PROPORTIONS_FILE.exists()
    if has_exp:
        exp = pd.read_csv(EXP_PROPORTIONS_FILE)
        df = df.merge(exp[["SiteName", "EXP_CLASS_P", "EXP_CLASS_VP"]], on="SiteName", how="left")
        df["ProtectedShoreZone"] = df[["EXP_CLASS_P", "EXP_CLASS_VP"]].fillna(False).any(axis=1)
        df["RefugiaStatus"] = np.where(df["ProtectedShoreZone"], "Protected / very protected", "Other exposure")
        df["ContinuousEelgrass"] = df["ZOS_UNIT_C"].fillna(False).astype(bool)
        df["ContinuousEelgrassStatus"] = np.where(df["ContinuousEelgrass"], "Eelgrass: continuous", "Other")
        df["RefugiaStatus"] = pd.Categorical(df["RefugiaStatus"], REFUGIA_ORDER, ordered=True)
        df["ContinuousEelgrassStatus"] = pd.Categorical(df["ContinuousEelgrassStatus"], EELGRASS_ORDER, ordered=True)
        summary = df.groupby(["RefugiaStatus", "ContinuousEelgrassStatus"], observed=False).agg(
            sites=("SiteName", "nunique"),
            mean_encounter_rate=("TotalRateHr", "mean"),
            median_encounter_rate=("TotalRateHr", "median"),
            sd_encounter_rate=("TotalRateHr", "std"),
            se_encounter_rate=("TotalRateHr", lambda x: x.std(ddof=1) / np.sqrt(x.count())),
        ).reset_index()
        summary = summary[summary["sites"] > 0].sort_values(["RefugiaStatus", "ContinuousEelgrassStatus"])
        df.to_csv(QC_DIR / "Fig4_panel_B_refugia_continuous_eelgrass_plot_data.csv", index=False)
        summary.to_csv(QC_DIR / "Fig4_panel_B_refugia_continuous_eelgrass_summary.csv", index=False)
    else:
        # Clean fallback when untracked shorezone_EXP_CLASS_proportions.csv is absent:
        # plot individual site rates across the 3 tracked ShoreZone ZOS_UNIT eelgrass classes.
        df["ShoreZoneEelgrass"] = np.where(
            df["ZOS_UNIT_C"].fillna(False).astype(bool), "Continuous",
            np.where(df["ZOS_UNIT_P"].fillna(False).astype(bool), "Patchy", "Absent"),
        )
        df["ShoreZoneEelgrass"] = pd.Categorical(df["ShoreZoneEelgrass"], ["Continuous", "Patchy", "Absent"], ordered=True)
        summary = df.groupby("ShoreZoneEelgrass", observed=False).agg(
            sites=("SiteName", "nunique"),
            mean_encounter_rate=("TotalRateHr", "mean"),
            median_encounter_rate=("TotalRateHr", "median"),
            sd_encounter_rate=("TotalRateHr", "std"),
            se_encounter_rate=("TotalRateHr", lambda x: x.std(ddof=1) / np.sqrt(x.count())),
        ).reset_index()
        df.to_csv(QC_DIR / "Fig4_panel_B_zos_site_rates.csv", index=False)
        summary.to_csv(QC_DIR / "Fig4_panel_B_zos_summary.csv", index=False)
    return df, summary, has_exp


def make_figure(panel_a: pd.DataFrame, panel_b_df: pd.DataFrame, panel_b_summary: pd.DataFrame, has_exp: bool) -> plt.Figure:
    setup_style()
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(7.42, 4.30), constrained_layout=True, gridspec_kw={"width_ratios": [1.0, 1.32]}
    )
    fig.get_layout_engine().set(w_pad=0.14, wspace=0.08)

    # Panel A: permutation importance (R^2 loss)
    plot_a = panel_a.sort_values("PredictionLoss", ascending=True)
    ax_a.barh(
        plot_a["FeatureLabel"],
        plot_a["PredictionLoss"],
        xerr=plot_a["PredictionLossSE"],
        color="#5B8DB8",
        edgecolor="black",
        linewidth=0.7,
        capsize=2.5,
        zorder=3,
    )
    ax_a.axvline(0, color="#666666", linewidth=0.8, zorder=2)
    ax_a.set_xlabel("Permutation importance ($R^2$ loss)", fontsize=8.5)
    ax_a.set_ylabel("Permuted ShoreZone feature", fontsize=8.5)
    ax_a.tick_params(axis="both", which="major", bottom=True, left=True, length=3.5, width=0.8, color="#333333")
    ax_a.spines[["top", "right"]].set_visible(False)
    ax_a.text(-0.10, 1.02, "A", transform=ax_a.transAxes, fontsize=11, fontweight="bold", va="bottom")

    # Panel B: individual site values + median/IQR
    rng = np.random.default_rng(42)
    if has_exp:
        x_centers = np.arange(len(REFUGIA_ORDER)) * 1.25
        offsets = {EELGRASS_ORDER[0]: -0.24, EELGRASS_ORDER[1]: 0.24}
        for status in EELGRASS_ORDER:
            for r_idx, ref in enumerate(REFUGIA_ORDER):
                sub = panel_b_df[(panel_b_df["RefugiaStatus"] == ref) & (panel_b_df["ContinuousEelgrassStatus"] == status)]
                if sub.empty:
                    continue
                xc = x_centers[r_idx] + offsets[status]
                jit = rng.uniform(-0.11, 0.11, size=len(sub))
                ax_b.scatter(xc + jit, sub["TotalRateHr"], s=24, color=STATUS_COLORS[status], alpha=0.65, edgecolor="black", linewidth=0.45,
                             label=("Other ShoreZone" if status == "Other" else status) if r_idx == 0 else None, zorder=4)
                med = float(sub["TotalRateHr"].median())
                q25, q75 = np.quantile(sub["TotalRateHr"], [0.25, 0.75])
                ax_b.errorbar(xc, med, yerr=[[med - q25], [q75 - med]], fmt="D", markersize=5.2, color=STATUS_COLORS[status],
                              markeredgecolor="black", ecolor="black", elinewidth=1.2, capsize=3, zorder=6)
                ax_b.annotate(f"n={len(sub)}", xy=(xc, float(sub["TotalRateHr"].max())), xytext=(0, 4),
                              textcoords="offset points", ha="center", va="bottom", fontsize=7, color="#333333")
        ax_b.set_xticks(x_centers, labels=["Protected /\nvery protected", "Other\nexposure"])
        ax_b.legend(loc="upper right", frameon=False, fontsize=7.5)
    else:
        cats = ["Continuous", "Patchy", "Absent"]
        cat_colors = {"Continuous": "#28C340", "Patchy": "#F2A900", "Absent": "#A12CB3"}
        xs = np.arange(len(cats))
        for i, cat in enumerate(cats):
            sub = panel_b_df[panel_b_df["ShoreZoneEelgrass"] == cat]
            jit = rng.uniform(-0.16, 0.16, size=len(sub))
            ax_b.scatter(i + jit, sub["TotalRateHr"], s=24, color=cat_colors[cat], alpha=0.62, edgecolor="black", linewidth=0.45, zorder=4)
            med = float(sub["TotalRateHr"].median())
            q25, q75 = np.quantile(sub["TotalRateHr"], [0.25, 0.75])
            ax_b.errorbar(i, med, yerr=[[med - q25], [q75 - med]], fmt="D", markersize=5.5, color=cat_colors[cat],
                          markeredgecolor="black", ecolor="black", elinewidth=1.2, capsize=3, zorder=6)
            ax_b.annotate(f"n={len(sub)}", xy=(i, float(sub["TotalRateHr"].max())), xytext=(0, 4),
                          textcoords="offset points", ha="center", va="bottom", fontsize=7.2, color="#333333")
        ax_b.set_xticks(xs, labels=["Continuous", "Patchy", "Absent"])
        ax_b.set_xlim(-0.48, 2.48)
        ax_b.set_xlabel("ShoreZone $\\it{Zostera}$ class", fontsize=8.8, labelpad=5)

    ax_b.set_yscale("symlog", linthresh=1.0)
    ax_b.set_ylim(-0.08, 60)
    ax_b.set_yticks([0, 0.5, 1, 2, 5, 10, 20, 40])
    ax_b.set_yticklabels(["0", "0.5", "1", "2", "5", "10", "20", "40"])
    ax_b.set_ylabel("Site encounter rate ($\\it{Pycnopodia}$ hr$^{-1}$, symlog)")
    ax_b.grid(axis="y", color="#E5E5E5", linewidth=0.5, zorder=0)
    ax_b.tick_params(axis="both", which="major", bottom=True, left=True, length=3.5, width=0.8, color="#333333")
    ax_b.spines[["top", "right"]].set_visible(False)
    ax_b.text(-0.10, 1.02, "B", transform=ax_b.transAxes, fontsize=11, fontweight="bold", va="bottom")

    return fig


def main():
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    SUBMISSION_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    panel_a = load_panel_a(top_n=15)
    panel_b_df, panel_b_summary, has_exp = load_panel_b()
    fig = make_figure(panel_a, panel_b_df, panel_b_summary, has_exp)

    png = SOURCE_DIR / "Fig4_shorezone.png"
    pdf = SOURCE_DIR / "Fig4_shorezone.pdf"
    tif = SUBMISSION_DIR / "Fig4.tif"
    fig.savefig(png, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig1.save_plos_tiff(fig, tif, dpi=300)
    plt.close(fig)

    print(f"Saved draft PNG: {png}")
    print(f"Saved editable PDF: {pdf}")
    print(f"Saved PLOS-style TIFF: {tif}")
    print(f"Panel A features: {len(panel_a)}")
    print(f"Panel B groups: {len(panel_b_summary)}")


if __name__ == "__main__":
    main()
