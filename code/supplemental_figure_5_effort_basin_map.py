"""
Supplemental Figure 5 draft: survey effort and basin map for SeastarNebula.

Uses the same map extent and CARTO Positron no-label basemap as finalized Figure 1.
Circle size encodes site-level total survey effort in hours.
Circle color and transparent ocean shading encode basin. The shading is seeded
from the site basin assignments and constrained by the Paua basin boundaries.
"""

from collections import deque
import json
from pathlib import Path
import sys

import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
from scipy.ndimage import distance_transform_edt
from shapely.affinity import translate
from shapely.geometry import LineString

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

import figure_1_site_map as fig1  # noqa: E402

SOURCE_DIR = fig1.SOURCE_DIR
SUBMISSION_DIR = fig1.SUBMISSION_DIR
QC_DIR = fig1.QC_DIR

BASIN_BOUNDARY_FILE = (
    PROJECT_ROOT
    / "data"
    / "paua_shapefiles_for_region_boundaries"
    / "BasinDelineations.shp"
)
BOUNDARY_OVERRIDES_FILE = PROJECT_ROOT / "code" / "s5_basin_boundary_overrides.json"
BASIN_COLORS = {
    "Admiralty Inlet": "#0072B2",
    "Central": "#E69F00",
    "Hood Canal": "#009E73",
    "Howe Sound": "#D55E00",
    "San Juan": "#CC79A7",
    "South": "#56B4E9",
    "Strait of Georgia": "#999999",
    "Strait of Juan de Fuca": "#F0E442",
    "Whidbey": "#332288",
}
MIN_MARKER_AREA = 24.0
MAX_MARKER_AREA = 380.0
REGION_ALPHA = 0.22
WATER_RGB = np.array([212, 218, 220], dtype=np.int16)
WATER_COLOR_TOLERANCE = 18.0
BOUNDARY_WIDTH_PX = 5
DISPLAY_BOUNDARY_WIDTH_PX = 2
DISPLAY_BOUNDARY_COLOR = "#4A4A4A"
DISPLAY_BOUNDARY_ALPHA = 0.8
SAN_JUAN_SOUTH_BOUNDARY_SHIFT_DEGREES = -0.09
SAN_JUAN_NORTH_EXTENSION_DEGREES = 0.75
DECEPTION_PASS_BOUNDARY = LineString([
    (-122.6510, 48.4140),
    (-122.6380, 48.3970),
])


def size_from_effort(hours: float, max_hours: float | None = None) -> float:
    """Marker area in points^2, proportional to total survey effort in hours."""
    hours = max(float(hours), 0.0)
    if max_hours is None or max_hours <= 0:
        max_hours = 1.0
    scaled = min(hours / max_hours, 1.0)
    return MIN_MARKER_AREA + scaled * (MAX_MARKER_AREA - MIN_MARKER_AREA)


def _geometry_pixel_paths(geometry, image_extent, image_size):
    """Convert LineString or MultiLineString coordinates to image pixels."""
    minx, maxx, miny, maxy = image_extent
    width, height = image_size
    geometries = geometry.geoms if geometry.geom_type == "MultiLineString" else [geometry]
    for line in geometries:
        lon = np.array([coord[0] for coord in line.coords])
        lat = np.array([coord[1] for coord in line.coords])
        x, y = fig1.lonlat_to_mercator(lon, lat)
        col = (x - minx) / (maxx - minx) * (width - 1)
        row = (maxy - y) / (maxy - miny) * (height - 1)
        yield [(int(round(px)), int(round(py))) for px, py in zip(col, row)]


def _extend_linestring_endpoints(line: LineString, distance: float) -> LineString:
    """Extend both endpoints along their local line directions."""
    coordinates = np.asarray(line.coords, dtype=float).copy()
    start_direction = coordinates[0, :2] - coordinates[1, :2]
    end_direction = coordinates[-1, :2] - coordinates[-2, :2]
    start_direction /= np.linalg.norm(start_direction)
    end_direction /= np.linalg.norm(end_direction)
    coordinates[0, :2] += start_direction * distance
    coordinates[-1, :2] += end_direction * distance
    return LineString(coordinates)


def _connect_eastern_endpoint(line: LineString, target) -> LineString:
    """Pivot a two-point line so its eastern endpoint meets the target."""
    coordinates = np.asarray(line.coords, dtype=float).copy()
    eastern_endpoint = 0 if coordinates[0, 0] > coordinates[-1, 0] else -1
    coordinates[eastern_endpoint, :2] = np.asarray(target, dtype=float)[:2]
    return LineString(coordinates)


def build_default_boundaries() -> gpd.GeoDataFrame:
    """Load Paua lines and apply the current manuscript-specific defaults."""
    if not BASIN_BOUNDARY_FILE.exists():
        raise FileNotFoundError(f"Missing Paua basin boundary shapefile: {BASIN_BOUNDARY_FILE}")

    boundaries = gpd.read_file(BASIN_BOUNDARY_FILE)
    if boundaries.crs is None:
        raise ValueError(f"Basin boundary shapefile has no CRS: {BASIN_BOUNDARY_FILE}")
    boundaries = boundaries.to_crs("EPSG:4326")
    san_juan_south = boundaries["Name"] == "SanJuan/StraitofJDF"
    boundaries.loc[san_juan_south, "geometry"] = boundaries.loc[
        san_juan_south,
        "geometry",
    ].map(lambda geometry: translate(
        geometry,
        yoff=SAN_JUAN_SOUTH_BOUNDARY_SHIFT_DEGREES,
    ))
    admiralty_boundary = boundaries.loc[
        boundaries["Name"] == "StraitofJDF/AdmiraltyInlet",
        "geometry",
    ]
    if len(admiralty_boundary) != 1:
        raise ValueError("Expected one StraitofJDF/AdmiraltyInlet boundary")
    admiralty_coordinates = list(admiralty_boundary.iloc[0].coords)
    admiralty_north_endpoint = max(admiralty_coordinates, key=lambda coord: coord[1])
    boundaries.loc[san_juan_south, "geometry"] = boundaries.loc[
        san_juan_south,
        "geometry",
    ].map(lambda geometry: _connect_eastern_endpoint(
        geometry,
        admiralty_north_endpoint,
    ))
    san_juan_north = boundaries["Name"] == "StraitofGeorgia/SanJuan"
    boundaries.loc[san_juan_north, "geometry"] = boundaries.loc[
        san_juan_north,
        "geometry",
    ].map(lambda geometry: _extend_linestring_endpoints(
        geometry,
        SAN_JUAN_NORTH_EXTENSION_DEGREES,
    ))
    deception_pass = gpd.GeoDataFrame(
        {
            "Name": ["SanJuan/DeceptionPass"],
            "geometry": [DECEPTION_PASS_BOUNDARY],
        },
        crs="EPSG:4326",
    )
    boundaries = gpd.GeoDataFrame(
        pd.concat([boundaries, deception_pass], ignore_index=True),
        geometry="geometry",
        crs="EPSG:4326",
    )
    boundaries["BoundaryID"] = [
        f"boundary-{index + 1:02d}"
        for index in range(len(boundaries))
    ]
    return boundaries


def load_basin_boundaries() -> gpd.GeoDataFrame:
    """Load editor-saved boundaries, falling back to manuscript defaults."""
    if not BOUNDARY_OVERRIDES_FILE.exists():
        return build_default_boundaries()
    payload = json.loads(BOUNDARY_OVERRIDES_FILE.read_text())
    boundary_ids = [
        item.get("id", f"boundary-{index + 1:02d}")
        for index, item in enumerate(payload["lines"])
    ]
    return gpd.GeoDataFrame(
        {
            "BoundaryID": boundary_ids,
            "Name": [item["name"] for item in payload["lines"]],
            "geometry": [
                LineString(item["coordinates"])
                for item in payload["lines"]
            ],
        },
        geometry="geometry",
        crs=payload.get("crs", "EPSG:4326"),
    ).to_crs("EPSG:4326")


def save_basin_boundaries(boundaries: gpd.GeoDataFrame) -> None:
    """Persist editor-adjusted two-endpoint boundaries as JSON."""
    lines = []
    for row in boundaries.to_crs("EPSG:4326").itertuples():
        lines.append({
            "id": row.BoundaryID,
            "name": row.Name,
            "coordinates": [
                [float(coordinate[0]), float(coordinate[1])]
                for coordinate in row.geometry.coords
            ],
        })
    payload = {"crs": "EPSG:4326", "lines": lines}
    BOUNDARY_OVERRIDES_FILE.write_text(json.dumps(payload, indent=2) + "\n")


def make_basin_region_overlay(
    basemap: Image.Image,
    basemap_extent: tuple[float, float, float, float],
    map_extent: tuple[float, float, float, float],
    plot_df: pd.DataFrame,
):
    """Create an ocean-only basin overlay constrained by the Paua boundaries."""
    boundaries = load_basin_boundaries()

    rgb = np.asarray(basemap.convert("RGB"), dtype=np.int16)
    height, width, _ = rgb.shape
    water = np.linalg.norm(rgb - WATER_RGB, axis=2) <= WATER_COLOR_TOLERANCE

    # Limit propagation to the visible map so labels cannot route around a
    # boundary through the unused margins of the fetched tile mosaic.
    image_minx, image_maxx, image_miny, image_maxy = basemap_extent
    map_minx, map_maxx, map_miny, map_maxy = map_extent
    pixel_x = np.linspace(image_minx, image_maxx, width)
    pixel_y = np.linspace(image_maxy, image_miny, height)
    in_map = (
        (pixel_y[:, None] >= map_miny)
        & (pixel_y[:, None] <= map_maxy)
        & (pixel_x[None, :] >= map_minx)
        & (pixel_x[None, :] <= map_maxx)
    )

    barrier_image = Image.new("1", (width, height), 0)
    barrier_draw = ImageDraw.Draw(barrier_image)
    display_boundary_image = Image.new("1", (width, height), 0)
    display_boundary_draw = ImageDraw.Draw(display_boundary_image)
    for geometry in boundaries.geometry.dropna():
        for path in _geometry_pixel_paths(geometry, basemap_extent, (width, height)):
            if len(path) >= 2:
                barrier_draw.line(path, fill=1, width=BOUNDARY_WIDTH_PX)
                display_boundary_draw.line(
                    path,
                    fill=1,
                    width=DISPLAY_BOUNDARY_WIDTH_PX,
                )
    barrier = np.asarray(barrier_image, dtype=bool)
    display_boundary = np.asarray(display_boundary_image, dtype=bool)
    navigable = water & in_map & ~barrier

    basin_names = sorted(plot_df["Basin"].dropna().unique())
    basin_ids = {basin: index + 1 for index, basin in enumerate(basin_names)}
    labels = np.zeros((height, width), dtype=np.int16)
    queue = deque()

    # Survey coordinates can fall on an antialiased shoreline pixel. Snap each
    # seed to the nearest navigable water pixel before growing the regions.
    _, nearest_water = distance_transform_edt(~navigable, return_indices=True)
    site_x, site_y = fig1.lonlat_to_mercator(plot_df["Long"], plot_df["Lat"])
    site_cols = np.rint((site_x - image_minx) / (image_maxx - image_minx) * (width - 1)).astype(int)
    site_rows = np.rint((image_maxy - site_y) / (image_maxy - image_miny) * (height - 1)).astype(int)
    for row, col, basin in zip(site_rows, site_cols, plot_df["Basin"]):
        if basin not in basin_ids or not (0 <= row < height and 0 <= col < width):
            continue
        water_row = int(nearest_water[0, row, col])
        water_col = int(nearest_water[1, row, col])
        if not in_map[water_row, water_col]:
            continue
        basin_id = basin_ids[basin]
        if labels[water_row, water_col] in (0, basin_id):
            labels[water_row, water_col] = basin_id
            queue.append((water_row, water_col))

    # Multi-source flood fill gives every connected ocean pixel the basin of
    # its nearest survey seed while treating the Paua lines as hard barriers.
    while queue:
        row, col = queue.popleft()
        basin_id = labels[row, col]
        for next_row, next_col in (
            (row - 1, col),
            (row + 1, col),
            (row, col - 1),
            (row, col + 1),
        ):
            if (
                0 <= next_row < height
                and 0 <= next_col < width
                and navigable[next_row, next_col]
                and labels[next_row, next_col] == 0
            ):
                labels[next_row, next_col] = basin_id
                queue.append((next_row, next_col))

    # The boundary lines are barriers during region growth, but should not
    # remain as transparent seams in the finished polygons. Assign each
    # ocean-side barrier pixel the color of its nearest labeled region.
    seam_pixels = water & in_map & barrier & (labels == 0)
    if seam_pixels.any():
        _, nearest_label = distance_transform_edt(labels == 0, return_indices=True)
        labels[seam_pixels] = labels[
            nearest_label[0, seam_pixels],
            nearest_label[1, seam_pixels],
        ]

    overlay = np.zeros((height, width, 4), dtype=float)
    for basin, basin_id in basin_ids.items():
        overlay[labels == basin_id, :3] = mpl.colors.to_rgb(BASIN_COLORS.get(basin, "#666666"))
        overlay[labels == basin_id, 3] = REGION_ALPHA
    visible_boundary = display_boundary & water & in_map
    overlay[visible_boundary, :3] = mpl.colors.to_rgb(DISPLAY_BOUNDARY_COLOR)
    overlay[visible_boundary, 3] = DISPLAY_BOUNDARY_ALPHA
    return overlay, boundaries


def make_figure(plot_df: pd.DataFrame) -> plt.Figure:
    mpl.rcParams.update({
        "font.family": "Liberation Sans",
        "font.size": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 7.2,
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
    minx, miny = fig1.lonlat_to_mercator(bounds_lonlat[0], bounds_lonlat[2])
    maxx, maxy = fig1.lonlat_to_mercator(bounds_lonlat[1], bounds_lonlat[3])

    basemap, basemap_extent = fig1.load_carto_basemap(bounds_lonlat, zoom=8)
    ax.imshow(basemap, extent=basemap_extent, origin="upper", zorder=1)
    map_extent = (float(minx), float(maxx), float(miny), float(maxy))
    region_overlay, _ = make_basin_region_overlay(
        basemap,
        basemap_extent,
        map_extent,
        plot_df,
    )
    ax.imshow(region_overlay, extent=basemap_extent, origin="upper", zorder=2)

    max_hours = float(plot_df["TotalSurveyHours"].max())
    for basin in sorted(plot_df["Basin"].dropna().unique()):
        subset = plot_df[plot_df["Basin"] == basin]
        x, y = fig1.lonlat_to_mercator(subset["Long"], subset["Lat"])
        ax.scatter(
            x,
            y,
            s=subset["TotalSurveyHours"].map(lambda h: size_from_effort(h, max_hours)),
            c=BASIN_COLORS.get(basin, "#666666"),
            edgecolor="black",
            linewidth=0.35,
            alpha=0.82,
            zorder=4,
        )

    ax.set_aspect("equal")
    ax.set_xlim(float(minx), float(maxx))
    ax.set_ylim(float(miny), float(maxy))

    lon_ticks = np.arange(np.ceil(bounds_lonlat[0] * 2) / 2, bounds_lonlat[1], 0.5)
    lat_ticks = np.arange(np.ceil(bounds_lonlat[2] * 2) / 2, bounds_lonlat[3], 0.5)
    x_ticks, _ = fig1.lonlat_to_mercator(lon_ticks, np.full_like(lon_ticks, plot_df["Lat"].mean()))
    _, y_ticks = fig1.lonlat_to_mercator(np.full_like(lat_ticks, plot_df["Long"].mean()), lat_ticks)
    ax.set_xticks(x_ticks)
    ax.set_xticklabels([f"{tick:.1f}°" for tick in lon_ticks])
    ax.set_yticks(y_ticks)
    ax.set_yticklabels([f"{tick:.1f}°" for tick in lat_ticks])
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.grid(False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#6B6B6B")

    fig1.add_scale_bar(ax, length_km=50, mean_lat=float(plot_df["Lat"].mean()))
    fig1.add_north_arrow(ax)

    effort_values = [1, 5, 15, 30, max_hours]
    effort_values = sorted(set(round(v, 1) for v in effort_values if v <= max_hours or np.isclose(v, max_hours)))
    basin_handles = [
        Line2D(
            [0], [0], marker="o", linestyle="", color="black",
            markerfacecolor=BASIN_COLORS.get(basin, "#666666"), markeredgecolor="black",
            markersize=6,
            label=basin,
        )
        for basin in sorted(plot_df["Basin"].dropna().unique())
    ]
    effort_handles = [
        Line2D(
            [0], [0], marker="o", linestyle="", color="black",
            markerfacecolor="white", markeredgecolor="black",
            markersize=np.sqrt(size_from_effort(hours, max_hours)),
            label=f"{hours:g}" + (" max" if np.isclose(hours, round(max_hours, 1)) else ""),
        )
        for hours in effort_values
    ]
    legend_handles = [
        *basin_handles,
        Line2D([], [], linestyle="", label=""),
        Line2D([], [], linestyle="", label="Survey effort (hr)"),
        *effort_handles,
    ]
    legend = ax.legend(
        handles=legend_handles,
        title="Basin and survey effort",
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0.0,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#555555",
        labelspacing=0.9,
        borderpad=0.9,
        handleheight=1.8,
    )
    legend.get_frame().set_linewidth(0.7)
    return fig


def main():
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    SUBMISSION_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    plot_df, missing = fig1.load_site_data()
    excluded = plot_df[plot_df["Lat"] >= fig1.MAP_MAX_LAT].copy()
    plot_df = plot_df[plot_df["Lat"] < fig1.MAP_MAX_LAT].copy()
    plot_df["TotalSurveyHours"] = plot_df["TotalSurveyMinutes"] / 60.0
    excluded["TotalSurveyHours"] = excluded["TotalSurveyMinutes"] / 60.0

    plot_df.to_csv(QC_DIR / "S5_Fig_effort_basin_plotted_sites.csv", index=False)
    excluded.to_csv(QC_DIR / "S5_Fig_effort_basin_excluded_north_vancouver_island_sites.csv", index=False)
    missing.to_csv(QC_DIR / "S5_Fig_effort_basin_missing_coordinates.csv", index=False)

    fig = make_figure(plot_df)
    png = SOURCE_DIR / "S5_Fig_effort_basin_map.png"
    pdf = SOURCE_DIR / "S5_Fig_effort_basin_map.pdf"
    tif = SUBMISSION_DIR / "S5_Fig.tif"
    fig.savefig(png, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(pdf, facecolor="white", bbox_inches="tight", pad_inches=0.02)
    fig1.save_plos_tiff(fig, tif, dpi=300)
    plt.close(fig)

    print(f"Saved draft PNG: {png}")
    print(f"Saved editable PDF: {pdf}")
    print(f"Saved PLOS-style TIFF: {tif}")
    print(f"Plotted sites: {len(plot_df)}")
    print(f"Excluded north Vancouver Island sites: {len(excluded)}")
    print(f"Survey sites missing coordinates: {len(missing)}")
    print(f"Max survey effort hours: {plot_df['TotalSurveyHours'].max():.2f}")
    print(f"Basins plotted: {', '.join(sorted(plot_df['Basin'].dropna().unique()))}")


if __name__ == "__main__":
    main()
