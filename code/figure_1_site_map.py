"""
Figure 1 draft: survey site map for SeastarNebula PLOS ONE manuscript.

Circle size encodes site-level encounter rate per survey hour:
    total Pycnopodia count / total survey time minutes * 60

Circle color encodes whether eelgrass was recorded at that site in the survey data.
"""

from pathlib import Path
import math

import geopandas as gpd
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from PIL import Image, ImageDraw

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "publication_figures"
SOURCE_DIR = OUTPUT_DIR / "sources"
SUBMISSION_DIR = OUTPUT_DIR / "submission"
QC_DIR = OUTPUT_DIR / "qc"

COUNT_FILE = DATA_DIR / "PycnoCountCLean_12_31_2025.csv"
COORD_FILE = DATA_DIR / "Site_LatLong.csv"
ACCEPTED_MISSING_COORD_FILE = (
    OUTPUT_DIR
    / "qc"
    / "missing_coordinate_candidates"
    / "Fig1_missing_coordinate_candidates_for_review.csv"
)
# Public-domain Natural Earth 1:10m vectors (CC0 / Public Domain, PLOS CC BY 4.0 compliant).
BASEMAP_DIR = DATA_DIR / "basemaps"
NE_LAND_FILE = BASEMAP_DIR / "ne_10m_land_westcoast.gpkg"
NE_ADMIN0_FILE = BASEMAP_DIR / "ne_10m_admin0_borders_westcoast.gpkg"
NE_ADMIN1_FILE = BASEMAP_DIR / "ne_10m_admin1_lines_westcoast.gpkg"
BASEMAP_ATTRIBUTION = "Basemap: Natural Earth 1:10m (Public Domain)"
WATER_RGB = (212, 218, 220)
LAND_RGB = (245, 245, 243)
COASTLINE_RGB = (168, 176, 180)
BORDER_RGB = (150, 155, 160)
ADMIN1_RGB = (196, 199, 202)
WEB_MERCATOR_LIMIT = 20037508.342789244
MAP_MAX_LAT = 50.0  # Exclude north Vancouver Island / Queen Charlotte Strait sites from Fig 1 extent.

SEASTAR_NEBULA_COLORS = {
    "eelgrass": "#28C340",
    "no eelgrass": "#A12CB3",
    "soft bottom": "#B78273",
    "kelp or reef etc": "#0B5246",
}


def normalize_site_name(value: object) -> str:
    """Conservative normalization for joining exact site names with whitespace cleanup."""
    return " ".join(str(value).strip().replace("’", "'").split()).lower()


def load_coordinates() -> pd.DataFrame:
    """Load canonical coordinates plus reviewed Fig 1 supplemental candidates."""
    coords = pd.read_csv(COORD_FILE).rename(columns={"Site": "SiteName"})
    coords["CoordinateSource"] = "Site_LatLong.csv"
    coords["CoordinateConfidence"] = "canonical"
    coords["CoordinateNote"] = "Existing coordinate table"

    if ACCEPTED_MISSING_COORD_FILE.exists():
        accepted = pd.read_csv(ACCEPTED_MISSING_COORD_FILE)
        accepted = accepted[accepted["candidate_status"] == "candidate"].copy()
        accepted["Lat"] = pd.to_numeric(accepted["lat"], errors="coerce")
        accepted["Long"] = pd.to_numeric(accepted["lon"], errors="coerce")
        accepted["SiteName"] = accepted["SiteName"].astype(str).str.strip()
        accepted["CoordinateSource"] = "accepted Fig1 candidate"
        accepted["CoordinateConfidence"] = accepted["confidence"]
        accepted["CoordinateNote"] = accepted["note"]
        accepted = accepted[["SiteName", "Lat", "Long", "CoordinateSource", "CoordinateConfidence", "CoordinateNote"]]
        coords = pd.concat([coords, accepted], ignore_index=True)

    coords.loc[coords["Long"] > 0, "Long"] = -coords.loc[coords["Long"] > 0, "Long"]
    # Keep the last duplicate key so accepted supplemental candidates can fill
    # sites absent from the canonical coordinate table without changing it.
    coords["site_key"] = coords["SiteName"].map(normalize_site_name)
    coords = coords.drop_duplicates("site_key", keep="last")
    return coords


def load_site_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Aggregate survey rows to site-level rates and join coordinates."""
    counts = pd.read_csv(COUNT_FILE)
    coords = load_coordinates()

    counts["Survey.Time"] = pd.to_numeric(counts["Survey.Time"], errors="coerce")
    counts["Pycnopodia_count"] = pd.to_numeric(counts["Pycnopodia_count"], errors="coerce").fillna(0)
    counts["TransectEncounterRateHr"] = np.where(
        counts["Survey.Time"] > 0,
        counts["Pycnopodia_count"] / counts["Survey.Time"] * 60,
        np.nan,
    )

    site = counts.groupby("SiteName", dropna=False).agg(
        TotalPycno=("Pycnopodia_count", "sum"),
        TotalSurveyMinutes=("Survey.Time", "sum"),
        MeanEncounterRateHr=("TransectEncounterRateHr", "mean"),
        NTransects=("SiteName", "size"),
        Basin=("Basin", "first"),
        HasEelgrass=("HabitatType", lambda x: (x == "Eelgrass").any()),
    ).reset_index()
    site["TotalEncounterRateHr"] = np.where(
        site["TotalSurveyMinutes"] > 0,
        site["TotalPycno"] / site["TotalSurveyMinutes"] * 60,
        np.nan,
    )
    # Circle size uses site-level total encounter rate (total count / total effort hours),
    # matching the ShoreZone and GLMM analyses without inflating short surveys.
    site["EncounterRateHr"] = site["TotalEncounterRateHr"]

    site["site_key"] = site["SiteName"].map(normalize_site_name)
    coords = coords[[
        "site_key",
        "SiteName",
        "Lat",
        "Long",
        "CoordinateSource",
        "CoordinateConfidence",
        "CoordinateNote",
    ]].rename(columns={"SiteName": "CoordSiteName"})

    merged = site.merge(coords, on="site_key", how="left")
    missing = merged[merged[["Lat", "Long"]].isna().any(axis=1)].copy()
    plot_df = merged.dropna(subset=["Lat", "Long", "EncounterRateHr"]).copy()
    return plot_df, missing


def lonlat_to_mercator(lon, lat):
    """Convert lon/lat degrees to Web Mercator meters for raster tile plotting."""
    lon = np.asarray(lon, dtype=float)
    lat = np.asarray(lat, dtype=float)
    lat = np.clip(lat, -85.05112878, 85.05112878)
    x = lon * WEB_MERCATOR_LIMIT / 180.0
    y = np.log(np.tan((90.0 + lat) * np.pi / 360.0)) * WEB_MERCATOR_LIMIT / np.pi
    return x, y


def mercator_to_lonlat(x, y):
    """Convert Web Mercator meters to lon/lat degrees."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    lon = x / WEB_MERCATOR_LIMIT * 180.0
    lat = (2.0 * np.arctan(np.exp(y / WEB_MERCATOR_LIMIT * np.pi)) - np.pi / 2.0) * 180.0 / np.pi
    return lon, lat


def lonlat_to_tile(lon: float, lat: float, zoom: int) -> tuple[int, int]:
    """Return XYZ tile index for lon/lat at a Web Mercator zoom level."""
    lat_rad = math.radians(float(np.clip(lat, -85.05112878, 85.05112878)))
    n = 2 ** zoom
    xtile = int((lon + 180.0) / 360.0 * n)
    ytile = int((1.0 - math.asinh(math.tan(lat_rad)) / math.pi) / 2.0 * n)
    return xtile, ytile


def tile_bounds_mercator(x: int, y: int, zoom: int) -> tuple[float, float, float, float]:
    """Return minx, maxx, miny, maxy Web Mercator bounds for an XYZ tile."""
    n = 2 ** zoom
    tile_size = 2 * WEB_MERCATOR_LIMIT / n
    minx = -WEB_MERCATOR_LIMIT + x * tile_size
    maxx = -WEB_MERCATOR_LIMIT + (x + 1) * tile_size
    maxy = WEB_MERCATOR_LIMIT - y * tile_size
    miny = WEB_MERCATOR_LIMIT - (y + 1) * tile_size
    return minx, maxx, miny, maxy


def _mercator_coords_to_pixels(coords, extent: tuple[float, float, float, float], width: int, height: int):
    minx, maxx, miny, maxy = extent
    xs = (coords[:, 0] - minx) / (maxx - minx) * (width - 1)
    ys = (maxy - coords[:, 1]) / (maxy - miny) * (height - 1)
    return [(float(px), float(py)) for px, py in zip(xs, ys)]


def _draw_polygon_geom(draw: ImageDraw.ImageDraw, geom, extent, width: int, height: int) -> None:
    if geom is None or geom.is_empty:
        return
    if geom.geom_type == "MultiPolygon":
        for poly in geom.geoms:
            _draw_polygon_geom(draw, poly, extent, width, height)
        return
    if geom.geom_type != "Polygon":
        return
    ext = np.asarray(geom.exterior.coords, dtype=float)
    if len(ext) >= 3:
        pts = _mercator_coords_to_pixels(ext, extent, width, height)
        draw.polygon(pts, fill=LAND_RGB, outline=COASTLINE_RGB)
    for interior in geom.interiors:
        hole = np.asarray(interior.coords, dtype=float)
        if len(hole) >= 3:
            pts = _mercator_coords_to_pixels(hole, extent, width, height)
            draw.polygon(pts, fill=WATER_RGB, outline=COASTLINE_RGB)


def _draw_line_geom(draw: ImageDraw.ImageDraw, geom, extent, width: int, height: int, color, line_width: int = 1) -> None:
    if geom is None or geom.is_empty:
        return
    if geom.geom_type == "MultiLineString":
        for line in geom.geoms:
            _draw_line_geom(draw, line, extent, width, height, color, line_width=line_width)
        return
    if geom.geom_type != "LineString":
        return
    arr = np.asarray(geom.coords, dtype=float)
    if len(arr) >= 2:
        pts = _mercator_coords_to_pixels(arr, extent, width, height)
        draw.line(pts, fill=color, width=line_width)


def load_public_domain_basemap(
    bounds_lonlat: tuple[float, float, float, float],
    zoom: int = 8,
    *,
    width_px: int | None = None,
    include_admin1: bool = False,
):
    """Render an offline public-domain Natural Earth 1:10m basemap in Web Mercator.

    Ocean water is filled with RGB (212, 218, 220) to match S5 basin flood-fill
    semantics, and land polygons are filled with light warm gray.
    """
    min_lon, max_lon, min_lat, max_lat = bounds_lonlat
    minx, miny = lonlat_to_mercator(min_lon, min_lat)
    maxx, maxy = lonlat_to_mercator(max_lon, max_lat)
    minx, maxx, miny, maxy = float(minx), float(maxx), float(miny), float(maxy)
    extent = (minx, maxx, miny, maxy)

    if width_px is None:
        width_px = 1400 if zoom >= 7 else 600
    aspect = (maxy - miny) / max(maxx - minx, 1.0)
    height_px = max(200, int(round(width_px * aspect)))

    img = Image.new("RGB", (width_px, height_px), WATER_RGB)
    draw = ImageDraw.Draw(img)

    land = gpd.read_file(NE_LAND_FILE, bbox=(min_lon - 0.5, min_lat - 0.5, max_lon + 0.5, max_lat + 0.5)).to_crs("EPSG:3857")
    for geom in land.geometry:
        _draw_polygon_geom(draw, geom, extent, width_px, height_px)

    if include_admin1 and NE_ADMIN1_FILE.exists():
        admin1 = gpd.read_file(NE_ADMIN1_FILE, bbox=(min_lon - 0.5, min_lat - 0.5, max_lon + 0.5, max_lat + 0.5)).to_crs("EPSG:3857")
        for geom in admin1.geometry:
            _draw_line_geom(draw, geom, extent, width_px, height_px, ADMIN1_RGB, line_width=1)

    if NE_ADMIN0_FILE.exists():
        admin0 = gpd.read_file(NE_ADMIN0_FILE, bbox=(min_lon - 0.5, min_lat - 0.5, max_lon + 0.5, max_lat + 0.5)).to_crs("EPSG:3857")
        for geom in admin0.geometry:
            _draw_line_geom(draw, geom, extent, width_px, height_px, BORDER_RGB, line_width=2 if zoom >= 7 else 1)

    return img, extent


def load_carto_basemap(bounds_lonlat: tuple[float, float, float, float], zoom: int = 8):
    """Compatibility alias returning the public-domain Natural Earth basemap."""
    return load_public_domain_basemap(bounds_lonlat, zoom=zoom, include_admin1=(zoom < 7))


MIN_MARKER_AREA = 22.0
MAX_MARKER_AREA = 360.0


def size_from_rate(rate: float, max_rate: float | None = None) -> float:
    """Marker area in points^2, square-scaled to emphasize high mean rates."""
    rate = max(float(rate), 0.0)
    if max_rate is None or max_rate <= 0:
        max_rate = 40.0
    scaled = min(rate / max_rate, 1.0) ** 2
    return MIN_MARKER_AREA + scaled * (MAX_MARKER_AREA - MIN_MARKER_AREA)


def save_plos_tiff(fig, out_path: Path, *, dpi: int = 300):
    """Save flattened RGB LZW-compressed TIFF."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(".tmp.png")
    fig.savefig(tmp, dpi=dpi, facecolor="white", edgecolor="white", bbox_inches="tight", pad_inches=0.02)
    with Image.open(tmp) as im:
        rgb = im.convert("RGB")
        rgb.save(out_path, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
    tmp.unlink()


def add_scale_bar(ax, *, length_km: float = 50.0, mean_lat: float):
    """Add an approximate Web Mercator scale bar corrected at the map's mean latitude."""
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    width = x1 - x0
    height = y1 - y0
    # Shift slightly west so the right-hand label has clean breathing room.
    west_shift_m = 15_000.0 / np.cos(np.deg2rad(mean_lat))
    south_shift_m = 5_000.0 / np.cos(np.deg2rad(mean_lat))
    bar_x = x0 + width * 0.68 - west_shift_m
    bar_y = y0 + height * 0.035 - south_shift_m
    bar_height = height * 0.007
    bar_width = length_km * 1000.0 / np.cos(np.deg2rad(mean_lat))
    half_width = bar_width / 2.0

    ax.add_patch(Rectangle((bar_x, bar_y), half_width, bar_height, facecolor="black", edgecolor="black", zorder=9))
    ax.add_patch(Rectangle((bar_x + half_width, bar_y), half_width, bar_height, facecolor="white", edgecolor="black", zorder=9))
    ax.plot([bar_x, bar_x], [bar_y, bar_y + bar_height * 1.8], color="black", linewidth=0.7, zorder=10)
    ax.plot([bar_x + bar_width, bar_x + bar_width], [bar_y, bar_y + bar_height * 1.8], color="black", linewidth=0.7, zorder=10)
    ax.text(
        bar_x + bar_width + width * 0.012,
        bar_y + bar_height / 2.0,
        f"{length_km:g} km",
        ha="left",
        va="center",
        fontsize=8,
        color="black",
        zorder=10,
    )


def add_north_arrow(ax):
    """Add a simple north arrow in the upper-left map corner."""
    x = 0.075
    ax.annotate(
        "",
        xy=(x, 0.955),
        xytext=(x, 0.875),
        xycoords="axes fraction",
        arrowprops={"facecolor": "black", "edgecolor": "black", "width": 2.0, "headwidth": 9.0, "headlength": 10.0},
        zorder=10,
    )
    ax.text(
        x,
        0.965,
        "N",
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=10,
        fontweight="bold",
        color="black",
        zorder=10,
    )


def add_context_inset(ax, main_bounds_lonlat: tuple[float, float, float, float]):
    """Add a small West Coast context map with the main map extent outlined."""
    inset = ax.inset_axes([0.710, 0.740, 0.285, 0.255], zorder=11)
    inset.set_facecolor("white")

    # Broad west-coast context from California to British Columbia. CARTO tiles keep
    # the inset visually consistent with the main map without adding labels.
    context_bounds = (-132.0, -116.0, 32.0, 55.0)
    basemap, basemap_extent = load_carto_basemap(context_bounds, zoom=4)
    inset.imshow(basemap, extent=basemap_extent, origin="upper", zorder=1)

    min_lon, max_lon, min_lat, max_lat = main_bounds_lonlat
    rect_minx, rect_miny = lonlat_to_mercator(min_lon, min_lat)
    rect_maxx, rect_maxy = lonlat_to_mercator(max_lon, max_lat)
    inset.add_patch(Rectangle(
        (float(rect_minx), float(rect_miny)),
        float(rect_maxx - rect_minx),
        float(rect_maxy - rect_miny),
        facecolor="none",
        edgecolor="#666666",
        linewidth=0.8,
        alpha=0.65,
        zorder=4,
    ))

    inset_minx, inset_miny = lonlat_to_mercator(context_bounds[0], context_bounds[2])
    inset_maxx, inset_maxy = lonlat_to_mercator(context_bounds[1], context_bounds[3])
    inset.set_xlim(float(inset_minx), float(inset_maxx))
    inset.set_ylim(float(inset_miny), float(inset_maxy))
    inset.set_xticks([])
    inset.set_yticks([])
    for spine in inset.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.5)
        spine.set_edgecolor("#999999")
    return inset


def make_figure(plot_df: pd.DataFrame) -> plt.Figure:
    """Render Figure 1 draft."""
    mpl.rcParams.update({
        # Arial is PLOS-accepted, but this workstation currently aliases it outside matplotlib.
        # Use Liberation Sans for draft rendering; switch to true Arial or Times for final submission if needed.
        "font.family": "Liberation Sans",
        "font.size": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig, ax = plt.subplots(figsize=(7.5, 8.0), constrained_layout=True)
    ax.set_facecolor("#F7FBFF")

    min_lon, max_lon = plot_df["Long"].min(), plot_df["Long"].max()
    min_lat, max_lat = plot_df["Lat"].min(), plot_df["Lat"].max()
    lon_pad = max((max_lon - min_lon) * 0.08, 0.08)
    lat_pad = max((max_lat - min_lat) * 0.08, 0.08)
    bounds_lonlat = (min_lon - lon_pad, max_lon + lon_pad, min_lat - lat_pad, max_lat + lat_pad)
    minx, miny = lonlat_to_mercator(bounds_lonlat[0], bounds_lonlat[2])
    maxx, maxy = lonlat_to_mercator(bounds_lonlat[1], bounds_lonlat[3])

    basemap, basemap_extent = load_carto_basemap(bounds_lonlat, zoom=8)
    ax.imshow(basemap, extent=basemap_extent, origin="upper", zorder=1)
    max_mean_rate = float(plot_df["EncounterRateHr"].max())

    # Plot no-eelgrass first, then eelgrass on top for visibility.
    for has_eelgrass, label, color, zorder in [
        (False, "No eelgrass recorded", SEASTAR_NEBULA_COLORS["no eelgrass"], 3),
        (True, "Eelgrass recorded", SEASTAR_NEBULA_COLORS["eelgrass"], 4),
    ]:
        subset = plot_df[plot_df["HasEelgrass"] == has_eelgrass]
        x, y = lonlat_to_mercator(subset["Long"], subset["Lat"])
        ax.scatter(
            x,
            y,
            s=subset["EncounterRateHr"].map(lambda rate: size_from_rate(rate, max_mean_rate)),
            c=color,
            edgecolor="black",
            linewidth=0.35,
            alpha=0.82,
            label=f"{label} (n={len(subset)})",
            zorder=zorder,
        )

    ax.set_aspect("equal")
    ax.set_xlim(float(minx), float(maxx))
    ax.set_ylim(float(miny), float(maxy))

    lon_ticks = np.arange(np.ceil(bounds_lonlat[0] * 2) / 2, bounds_lonlat[1], 0.5)
    lat_ticks = np.arange(np.ceil(bounds_lonlat[2] * 2) / 2, bounds_lonlat[3], 0.5)
    x_ticks, _ = lonlat_to_mercator(lon_ticks, np.full_like(lon_ticks, plot_df["Lat"].mean()))
    _, y_ticks = lonlat_to_mercator(np.full_like(lat_ticks, plot_df["Long"].mean()), lat_ticks)
    ax.set_xticks(x_ticks)
    ax.set_xticklabels([f"{tick:.1f}°" for tick in lon_ticks])
    ax.set_yticks(y_ticks)
    ax.set_yticklabels([f"{tick:.1f}°" for tick in lat_ticks])

    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.grid(False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#6B6B6B")

    add_scale_bar(ax, length_km=50, mean_lat=float(plot_df["Lat"].mean()))
    add_north_arrow(ax)
    add_context_inset(ax, bounds_lonlat)

    rate_values = [0, 1, 5, 15, 30, max_mean_rate]
    rate_values = sorted(set(round(rate, 1) for rate in rate_values if rate <= max_mean_rate or np.isclose(rate, max_mean_rate)))
    size_handles = [
        Line2D(
            [0], [0], marker="o", linestyle="", color="black",
            markerfacecolor="white", markeredgecolor="black",
            markersize=np.sqrt(size_from_rate(rate, max_mean_rate)),
            label=f"{rate:g}",
        )
        for rate in rate_values
    ]
    legend_handles = [
        Patch(facecolor=SEASTAR_NEBULA_COLORS["eelgrass"], edgecolor="black", label="Eelgrass recorded"),
        Patch(facecolor=SEASTAR_NEBULA_COLORS["no eelgrass"], edgecolor="black", label="No eelgrass recorded"),
        Line2D([], [], linestyle="", label=""),
        Line2D([], [], linestyle="", label="Total encounter rate\n($\\it{Pycnopodia}$ hr$^{-1}$)"),
        *size_handles,
    ]
    legend = ax.legend(
        handles=legend_handles,
        title="Site status and encounter rate",
        loc="lower left",
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#555555",
        labelspacing=1.0,
        borderpad=0.8,
    )
    legend.get_frame().set_linewidth(0.7)

    return fig


def main():
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    SUBMISSION_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    plot_df, missing = load_site_data()
    excluded = plot_df[plot_df["Lat"] >= MAP_MAX_LAT].copy()
    plot_df = plot_df[plot_df["Lat"] < MAP_MAX_LAT].copy()
    plot_df.to_csv(QC_DIR / "Fig1_site_map_plotted_sites.csv", index=False)
    excluded.to_csv(QC_DIR / "Fig1_site_map_excluded_north_vancouver_island_sites.csv", index=False)
    missing.to_csv(QC_DIR / "Fig1_site_map_survey_sites_missing_coordinates.csv", index=False)

    fig = make_figure(plot_df)
    png = SOURCE_DIR / "Fig1_site_map.png"
    pdf = SOURCE_DIR / "Fig1_site_map.pdf"
    tif = SUBMISSION_DIR / "Fig1.tif"
    fig.savefig(png, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    save_plos_tiff(fig, tif, dpi=300)
    plt.close(fig)

    print(f"Saved draft PNG: {png}")
    print(f"Saved editable PDF: {pdf}")
    print(f"Saved PLOS-style TIFF: {tif}")
    print(f"Plotted sites: {len(plot_df)}")
    print(f"Excluded north Vancouver Island sites: {len(excluded)}")
    if len(excluded):
        print(f"Excluded-site report: {QC_DIR / 'Fig1_site_map_excluded_north_vancouver_island_sites.csv'}")
    print(f"Survey sites missing coordinates: {len(missing)}")
    if len(missing):
        print(f"Missing-coordinate report: {QC_DIR / 'Fig1_site_map_survey_sites_missing_coordinates.csv'}")


if __name__ == "__main__":
    main()
