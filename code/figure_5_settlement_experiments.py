"""Figure 5: settlement experiments with eelgrass-associated cues."""
from __future__ import annotations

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

import settlement_experiments as settle  # noqa: E402

OUTPUT_DIR = PROJECT_ROOT / "outputs" / "publication_figures"
SOURCE_DIR = OUTPUT_DIR / "sources"
SUBMISSION_DIR = OUTPUT_DIR / "submission"
QC_DIR = OUTPUT_DIR / "qc"
NECROTIC_INSET_IMAGE = PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "necrotic_sett.jpg"
EELGRASS_SEEDLING_INSET_IMAGE = PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "settlement_on_eelgrass_seedling.png"
PHOTO_STRIP_IMAGES = [
    PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "settlestars_on_necroticbits_on_healthy_eelgrass.jpg",
    PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "necrotic_sett.jpg",
    PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "settled_stars_on_nectrotic_eelgrass.jpeg",
    PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "settlement_on_eelgrass_seedling.png",
    PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "settled_stars_on_seedling_stem.jpeg",
    PROJECT_ROOT / "data" / "settlement_experiments" / "images" / "settled_stars_on_seedling_rhizome.jpeg",
]

SETTLEMENT_COLORS = {
    "Healthy eelgrass leaves": "#28C340",
    "Necrotic eelgrass leaves": "#8B5A2B",
    "Simulated wrack": "#8B5A2B",
    "Eelgrass seedlings": "#28C340",
    "Coralline algae": "#C44E52",
    "MFSW control": "#777777",
    "Jar (neither)": "#999999",
    "Not settled": "#D9D9D9",
    "Leaves": "#28C340",
    "Meristem": "#28C340",
    "Rhizome": "#28C340",
    "Eelgrass seedlings": "#28C340",
    "leaves": "#28C340",
    "meristem": "#28C340",
    "rhizome": "#28C340",
}

TREATMENT_ORDER = [
    "MFSW control",
    "Healthy eelgrass leaves",
    "Necrotic eelgrass leaves",
    "Simulated wrack",
    "Eelgrass seedlings",
    "Coralline algae",
]

SHORT_LABELS = {
    "MFSW control": "MFSW\ncontrol",
    "Healthy eelgrass leaves": "Green\nleaves",
    "Necrotic eelgrass leaves": "Brown\nleaves",
    "Simulated wrack": "Simulated\nwrack",
    "Eelgrass seedlings": "Eelgrass\nseedlings",
    "Coralline algae": "Coralline\nalgae",
    "Jar (neither)": "Jar\n(neither)",
    "Not settled": "Not\nsettled",
    "leaves": "Green\nleaves",
    "meristem": "Living\nmeristem",
    "rhizome": "Living\nrhizome",
    "Eelgrass seedlings": "Eelgrass\nseedlings",
    "Calli": "Coralline\nalgae",
}

EXP4_CATEGORY_COLUMNS = {
    "Healthy eelgrass leaves": "sett_green",
    "Necrotic eelgrass leaves": "sett_brown",
    "Jar (neither)": "set_neither",
    "Not settled": "not_sett",
}

EXP4_TIME_COLORS = {
    "24 hrs": "#E69F00",
    "72 hrs": "#0072B2",
}


def setup_style() -> None:
    """Apply the current SeastarNebula publication figure style."""
    mpl.rcParams.update({
        "font.family": "Liberation Sans",
        "font.size": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 7.5,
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


def _se(series: pd.Series) -> float:
    values = pd.to_numeric(series, errors="coerce").dropna()
    if len(values) <= 1:
        return 0.0
    return float(values.std(ddof=1) / np.sqrt(len(values)))


def _summary_from_counts(df: pd.DataFrame, group_col: str, success_col: str, fail_col: str) -> pd.DataFrame:
    rows = []
    for group, sub in df.groupby(group_col, sort=False):
        trials = sub[success_col] + sub[fail_col]
        prop = sub[success_col] / trials
        rows.append({
            "treatment": settle.normalize_treatment_label(group),
            "mean": float(prop.mean()),
            "se": _se(prop),
            "n": int(len(prop)),
        })
    return pd.DataFrame(rows)


def _exp4_timecourse_summary() -> pd.DataFrame:
    """Summarize Exp4 settlement-location proportions at 24 h and 72 h."""
    rows = []
    for timepoint, table_name in [("24 hrs", "Exp4_sett"), ("72 hrs", "Exp4_sett_72hr")]:
        df = settle.load_rdata_export(table_name)
        totals = df[list(EXP4_CATEGORY_COLUMNS.values())].sum(axis=1)
        for category, column in EXP4_CATEGORY_COLUMNS.items():
            prop = df[column] / totals
            rows.append({
                "treatment": category,
                "timepoint": timepoint,
                "mean": float(prop.mean()),
                "se": _se(prop),
                "n": int(len(prop)),
            })
    return pd.DataFrame(rows)


def build_plot_data() -> dict[str, pd.DataFrame]:
    """Build the tidy plotting tables for Figure 5 from exported RData tables."""
    settle.write_settlement_stats_outputs()

    exp1 = settle.load_rdata_export("Exp1_sett")
    exp1_rows = []
    for metric, success_col, fail_col in [
        ("Attached", "success_attach", "fail_attach"),
        ("Settled", "success_settle", "fail_settle"),
    ]:
        tmp = _summary_from_counts(exp1, "treat", success_col, fail_col)
        tmp["metric"] = metric
        exp1_rows.append(tmp)
    exp1_plot = pd.concat(exp1_rows, ignore_index=True)

    exp2 = _summary_from_counts(settle.load_rdata_export("Exp2_sett"), "treat", "success", "fail")
    exp2["treatment"] = exp2["treatment"].replace({"Calli": "Coralline algae"})

    exp5 = _summary_from_counts(settle.load_rdata_export("Exp5_sett_noKGB"), "treat", "success", "fail")

    exp4_plot = _exp4_timecourse_summary()

    contrasts = pd.read_csv(settle.STATS_DIR / "settlement_recreated_pairwise_contrasts.csv")
    return {
        "exp1": exp1_plot,
        "exp2": exp2,
        "exp5": exp5,
        "exp4": exp4_plot,
        "contrasts": contrasts,
    }


def _set_fraction_axis(ax) -> None:
    ax.set_ylim(0, 1.0)
    ax.set_yticks(np.linspace(0, 1.0, 6))
    ax.tick_params(axis="both", which="major", bottom=True, left=True, length=3, width=0.8, color="#333333")


def _annotate_n(ax, x: float, mean: float, se: float, n: int) -> None:
    """Intentionally omit per-bar sample-size text in Figure 5."""
    return None


def _bar(ax, df: pd.DataFrame, *, y_label: str, color_by_treatment: bool = True, raw_points: dict[str, list[float]] | None = None) -> None:
    df = df.copy()
    x = np.arange(len(df))
    colors = [SETTLEMENT_COLORS.get(t, "#999999") for t in df["treatment"]] if color_by_treatment else "#777777"
    ax.bar(x, df["mean"], yerr=df["se"], color=colors, edgecolor="#333333", linewidth=0.6, capsize=3, alpha=0.82, zorder=2)
    if raw_points:
        rng = np.random.default_rng(42)
        for xpos, row in zip(x, df.itertuples(index=False)):
            pts = raw_points.get(row.treatment, [])
            if pts:
                jit = rng.uniform(-0.14, 0.14, size=len(pts))
                ax.scatter(xpos + jit, pts, s=22, color="white", edgecolor="#111111", linewidth=0.9, zorder=5)
    for xpos, row in zip(x, df.itertuples(index=False)):
        _annotate_n(ax, xpos, row.mean, row.se, row.n)
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT_LABELS.get(t, t) for t in df["treatment"]], rotation=0, ha="center", fontsize=7.5)
    _set_fraction_axis(ax)
    ax.set_ylabel(y_label)
    ax.spines[["top", "right"]].set_visible(False)


def _beeswarm_offsets(values: np.ndarray, *, max_offset: float = 0.052, y_tol: float = 0.045) -> np.ndarray:
    """Compute symmetric horizontal offsets so tied/close replicate points do not overlap."""
    n = len(values)
    offsets = np.zeros(n, dtype=float)
    order = np.argsort(values)
    i = 0
    while i < n:
        j = i + 1
        while j < n and abs(values[order[j]] - values[order[i]]) <= y_tol:
            j += 1
        cluster = order[i:j]
        k = len(cluster)
        if k == 1:
            offsets[cluster[0]] = 0.0
        elif k == 2:
            offsets[cluster] = np.array([-0.55 * max_offset, 0.55 * max_offset])
        else:
            offsets[cluster] = np.linspace(-max_offset, max_offset, k)
        i = j
    return offsets


def _exp4_timecourse_bar(ax, df: pd.DataFrame) -> None:
    """Grouped bar chart of Exp 4 choice outcomes at 24 hr and 72 hr with SE bars and replicate dots."""
    order = ["Necrotic eelgrass leaves", "Healthy eelgrass leaves", "Jar (neither)", "Not settled"]
    bar_colors = {
        "Necrotic eelgrass leaves": "#8B5A2B",
        "Healthy eelgrass leaves": "#28C340",
        "Jar (neither)": "#999999",
        "Not settled": "#E0E0E0",
    }
    legend_labels = {
        "Necrotic eelgrass leaves": "Brown leaves",
        "Healthy eelgrass leaves": "Green leaves",
        "Jar (neither)": "Jar (neither)",
        "Not settled": "Not settled",
    }
    timepoints = [("24 hrs", "Exp4_sett"), ("72 hrs", "Exp4_sett_72hr")]
    x = np.arange(len(timepoints), dtype=float)
    width = 0.175
    offsets = (np.arange(len(order)) - (len(order) - 1) / 2.0) * width

    raw_tables = {}
    for tp, table_name in timepoints:
        raw4 = settle.load_rdata_export(table_name)
        tots = raw4[list(EXP4_CATEGORY_COLUMNS.values())].sum(axis=1)
        raw_tables[tp] = {cat: (raw4[col] / tots).to_numpy(float) for cat, col in EXP4_CATEGORY_COLUMNS.items()}

    for cat, offset in zip(order, offsets):
        means = []
        ses = []
        for tp, _ in timepoints:
            sub = df[(df["timepoint"] == tp) & (df["treatment"] == cat)]
            means.append(float(sub["mean"].iloc[0]) if not sub.empty else 0.0)
            ses.append(float(sub["se"].iloc[0]) if not sub.empty else 0.0)
        ax.bar(
            x + offset,
            means,
            width,
            yerr=ses,
            label=legend_labels[cat],
            color=bar_colors[cat],
            edgecolor="#333333",
            linewidth=0.6,
            capsize=2.4,
            error_kw={"elinewidth": 1.0, "capthick": 0.9},
            alpha=0.82,
            zorder=2,
        )
        for xi, (tp, _) in enumerate(timepoints):
            pts = raw_tables[tp][cat]
            dx = _beeswarm_offsets(pts, max_offset=0.060, y_tol=0.045)
            ax.scatter(
                xi + offset + dx,
                pts,
                s=16,
                color="white",
                edgecolor="#111111",
                linewidth=0.85,
                zorder=5,
            )

    ax.set_xticks(x)
    ax.set_xticklabels(["24 hr", "72 hr"], fontsize=7.8)
    ax.set_xlim(-0.48, 1.58)
    _set_fraction_axis(ax)
    ax.set_ylabel("Proportion of larvae")
    ax.set_xlabel("Choice assay timepoint")
    ax.legend(frameon=False, loc="upper right", fontsize=7.2, handlelength=1.4, labelspacing=0.35)
    ax.spines[["top", "right"]].set_visible(False)


def _panel_label(ax, label: str, experiment: str | None = None) -> None:
    ax.text(0.0, 1.06, label, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="left", clip_on=False)
    if experiment is not None:
        ax.text(
            0.055,
            1.035,
            experiment,
            transform=ax.transAxes,
            fontsize=9.5,
            va="bottom",
            ha="left",
            color="#333333",
            clip_on=False,
        )


def _add_photo_inset(ax, image_path: Path, *, width: str = "34%", height: str = "30%", borderpad: float = 0.35) -> None:
    """Add a small photo inset in the upper-right corner of an axis."""
    if not image_path.exists():
        raise FileNotFoundError(f"Missing inset image: {image_path}")
    with Image.open(image_path) as image:
        inset_image = np.asarray(image.convert("RGB"))
    inset = inset_axes(ax, width=width, height=height, loc="upper right", borderpad=borderpad)
    inset.imshow(inset_image)
    inset.set_xticks([])
    inset.set_yticks([])
    for spine in inset.spines.values():
        spine.set_visible(True)
        spine.set_color("#333333")
        spine.set_linewidth(0.7)


def _add_eelgrass_seedling_inset(ax) -> None:
    """Add the eelgrass-seedling settlement photo as a small inset in panel B."""
    _add_photo_inset(ax, EELGRASS_SEEDLING_INSET_IMAGE, width="45%", height="45%")


def _add_necrotic_inset(ax) -> None:
    """Add the necrotic-settlement photo as a small inset in panel C."""
    _add_photo_inset(ax, NECROTIC_INSET_IMAGE)


def _center_crop_to_aspect(image: Image.Image, aspect: float) -> Image.Image:
    """Return an RGB center crop matching ``aspect`` width / height."""
    image = image.convert("RGB")
    width, height = image.size
    current = width / height
    if current > aspect:
        new_width = int(height * aspect)
        left = (width - new_width) // 2
        return image.crop((left, 0, left + new_width, height))
    new_height = int(width / aspect)
    top = (height - new_height) // 2
    return image.crop((0, top, width, top + new_height))


def _zoomed_out_crop(
    image: Image.Image,
    *,
    aspect: float,
    scale: float,
    upward_shift: float,
) -> Image.Image:
    """Return a subtly zoomed-out, upward-shifted crop at the target aspect."""
    image = image.convert("RGB")
    target_width = image.width
    target_height = int(round(target_width / aspect))
    scaled = image.resize(
        (int(round(image.width * scale)), int(round(image.height * scale))),
        Image.Resampling.LANCZOS,
    )

    crop_top = max(
        0,
        (scaled.height - target_height) // 2
        + int(round(target_height * upward_shift)),
    )
    crop_top = min(crop_top, max(0, scaled.height - target_height))
    cropped = np.asarray(scaled.crop((0, crop_top, scaled.width, crop_top + target_height)))

    horizontal_padding = target_width - scaled.width
    left_padding = horizontal_padding // 2
    right_padding = horizontal_padding - left_padding
    padded = np.pad(
        cropped,
        ((0, 0), (left_padding, right_padding), (0, 0)),
        mode="edge",
    )
    return Image.fromarray(padded)


def _add_photo_strip(ax, image_paths: list[Path]) -> None:
    """Add a full-width strip of settlement photos as panel E."""
    ax.set_axis_off()
    labels = ["i", "ii", "iii", "iv", "v", "vi"]
    xlabels = [
        "Green leaf\nbrown patches",
        "Brown\neelgrass",
        "Simulated\nwrack",
        "Seedling",
        "Seedling\nstem",
        "Seedling\nrhizome",
    ]
    gap = 0.006
    n_images = len(image_paths)
    thumb_width = (1.0 - gap * (n_images - 1)) / n_images
    for i, image_path in enumerate(image_paths):
        if not image_path.exists():
            raise FileNotFoundError(f"Missing strip image: {image_path}")
        x0 = i * (thumb_width + gap)
        thumb_ax = ax.inset_axes([x0, 0.17, thumb_width, 0.82])
        with Image.open(image_path) as image:
            if i == 3:
                thumbnail = np.asarray(
                    _zoomed_out_crop(
                        image,
                        aspect=1.18,
                        scale=0.96,
                        upward_shift=0.05,
                    )
                )
            else:
                thumbnail = np.asarray(_center_crop_to_aspect(image, aspect=1.18))
        thumb_ax.imshow(thumbnail)
        thumb_ax.text(
            0.04,
            0.94,
            labels[i],
            transform=thumb_ax.transAxes,
            ha="left",
            va="top",
            fontsize=9,
            fontstyle="italic",
            color="white",
        )
        ax.text(
            x0 + thumb_width / 2,
            0.03,
            xlabels[i],
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=6.7,
            color="#111111",
            linespacing=1.0,
        )
        thumb_ax.set_xticks([])
        thumb_ax.set_yticks([])
        for spine in thumb_ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#333333")
            spine.set_linewidth(0.7)


def make_figure() -> tuple[plt.Figure, dict[str, pd.DataFrame]]:
    """Create Figure 5 from recreated settlement data and statistics."""
    setup_style()
    data = build_plot_data()
    fig = plt.figure(figsize=(7.5, 7.4), constrained_layout=True)
    axes = fig.subplot_mosaic(
        [["A", "B"], ["C", "D"], ["E", "E"]],
        height_ratios=[0.68, 0.68, 0.50],
    )

    # A: Exp1 attachment vs settlement with individual jar replicate points.
    exp1 = data["exp1"].copy()
    exp1_raw = settle.load_rdata_export("Exp1_sett")
    exp1_raw["treatment"] = exp1_raw["treat"].map(settle.normalize_treatment_label)
    order = ["Coralline algae", "Healthy eelgrass leaves", "MFSW control"]
    x = np.arange(len(order))
    width = 0.35
    rng = np.random.default_rng(42)
    for offset, metric, color, s_col, f_col in [
        (-width / 2, "Attached", "#E69F00", "success_attach", "fail_attach"),
        (width / 2, "Settled", "#0072B2", "success_settle", "fail_settle"),
    ]:
        sub = exp1[exp1["metric"] == metric].set_index("treatment").reindex(order).reset_index()
        axes["A"].bar(x + offset, sub["mean"], width, yerr=sub["se"], label=metric, color=color,
                      edgecolor="#333333", linewidth=0.6, capsize=3, alpha=0.82, zorder=2)
        for xpos, row in zip(x + offset, sub.itertuples(index=False)):
            jar_sub = exp1_raw[exp1_raw["treatment"] == row.treatment]
            pts = (jar_sub[s_col] / (jar_sub[s_col] + jar_sub[f_col])).to_numpy(float)
            jit = rng.uniform(-0.08, 0.08, size=len(pts))
            axes["A"].scatter(xpos + jit, pts, s=20, color="white", edgecolor="#111111", linewidth=0.9, zorder=5)
            _annotate_n(axes["A"], xpos, row.mean, row.se, row.n)
    axes["A"].set_xticks(x)
    axes["A"].set_xticklabels([SHORT_LABELS.get(t, t) for t in order], rotation=0, ha="center", fontsize=7.5)
    axes["A"].set_ylabel("Proportion attached or settled")
    _set_fraction_axis(axes["A"])
    axes["A"].legend(frameon=False, loc="upper right")
    axes["A"].spines[["top", "right"]].set_visible(False)
    _panel_label(axes["A"], "A", "Experiment 1")

    # B: Exp2 eelgrass part vs coralline settlement with individual jar points.
    exp2_order = ["Coralline algae", "leaves", "meristem", "rhizome"]
    exp2 = data["exp2"].set_index("treatment").reindex(exp2_order).reset_index()
    exp2_raw = settle.load_rdata_export("Exp2_sett")
    exp2_raw["treatment"] = exp2_raw["treat"].map(settle.normalize_treatment_label).replace({"Calli": "Coralline algae"})
    exp2_pts = {t: (g["success"] / (g["success"] + g["fail"])).tolist() for t, g in exp2_raw.groupby("treatment")}
    _bar(axes["B"], exp2, y_label="Proportion settled", raw_points=exp2_pts)
    _panel_label(axes["B"], "B", "Experiment 2")

    # C: Exp5 no-KGB treatment comparison with individual jar points.
    exp5_order = ["Coralline algae", "Eelgrass seedlings", "Simulated wrack", "Necrotic eelgrass leaves", "Healthy eelgrass leaves"]
    exp5 = data["exp5"].set_index("treatment").reindex(exp5_order).reset_index()
    exp5_raw = settle.load_rdata_export("Exp5_sett_noKGB")
    exp5_raw["treatment"] = exp5_raw["treat"].map(settle.normalize_treatment_label)
    exp5_pts = {t: (g["success"] / (g["success"] + g["fail"])).tolist() for t, g in exp5_raw.groupby("treatment")}
    _bar(axes["C"], exp5, y_label="Proportion settled", raw_points=exp5_pts)
    _panel_label(axes["C"], "C", "Experiment 3")

    # D: Exp4 settlement location at 24 h and 72 h.
    _exp4_timecourse_bar(axes["D"], data["exp4"])
    _panel_label(axes["D"], "D", "Experiment 4")

    # E: settlement photo strip.
    _add_photo_strip(axes["E"], PHOTO_STRIP_IMAGES)
    _panel_label(axes["E"], "E")

    return fig, data


def _write_plot_data(data: dict[str, pd.DataFrame]) -> Path:
    rows = []
    for panel, df in data.items():
        if panel == "contrasts":
            continue
        tmp = df.copy()
        tmp.insert(0, "panel", panel)
        rows.append(tmp)
    out = QC_DIR / "Fig5_settlement_plot_data.csv"
    QC_DIR.mkdir(parents=True, exist_ok=True)
    pd.concat(rows, ignore_index=True, sort=False).to_csv(out, index=False)
    return out


def _save_plos_tiff(fig: plt.Figure, out_path: Path, *, dpi: int = 300) -> None:
    tmp = out_path.with_suffix(".tmp.png")
    fig.savefig(tmp, dpi=dpi, facecolor="white", edgecolor="white", bbox_inches="tight", pad_inches=0.03)
    with Image.open(tmp) as image:
        image.convert("RGB").save(out_path, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
    tmp.unlink()


def render_figure() -> list[Path]:
    """Render Figure 5 source and submission files."""
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    SUBMISSION_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)
    fig, data = make_figure()
    png_path = SOURCE_DIR / "Fig5_settlement_experiments.png"
    pdf_path = SOURCE_DIR / "Fig5_settlement_experiments.pdf"
    tif_path = SUBMISSION_DIR / "Fig5.tif"
    fig.savefig(png_path, dpi=300, facecolor="white", edgecolor="white", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(pdf_path, facecolor="white", edgecolor="white", bbox_inches="tight", pad_inches=0.03)
    _save_plos_tiff(fig, tif_path)
    plt.close(fig)
    plot_data_path = _write_plot_data(data)
    return [png_path, pdf_path, tif_path, plot_data_path]


def main() -> None:
    for path in render_figure():
        print(path)


if __name__ == "__main__":
    main()
