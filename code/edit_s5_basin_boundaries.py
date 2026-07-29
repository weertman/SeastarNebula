"""Interactive polyline editor for the S5 basin boundaries.

Run with:
    conda run -n seastar_nebula python code/edit_s5_basin_boundaries.py

Controls:
    - Scroll over the map to zoom.
    - Select a boundary and drag any white vertex.
    - Add/delete vertices to make polylines.
    - Add multiple line segments under the same boundary group.
    - Save + rebuild to regenerate S5 from the edited geometry.
"""

from __future__ import annotations

from pathlib import Path
import sys

import geopandas as gpd
import matplotlib.pyplot as plt
from matplotlib.widgets import Button, RadioButtons, TextBox
import numpy as np
import pandas as pd
from shapely.geometry import LineString

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

import figure_1_site_map as fig1  # noqa: E402
import supplemental_figure_5_effort_basin_map as s5  # noqa: E402


class BoundaryEditor:
    """GUI for editing any number of grouped boundary polylines."""

    def __init__(self):
        plot_df, _ = fig1.load_site_data()
        self.plot_df = plot_df[plot_df["Lat"] < fig1.MAP_MAX_LAT].copy()
        self.boundaries = s5.load_basin_boundaries().copy()
        self.defaults = s5.build_default_boundaries().copy()
        self.selected_id = str(self.boundaries.iloc[0]["BoundaryID"])
        self.active_vertex: int | None = None
        self.mode = "drag"
        self.pending_start: tuple[float, float] | None = None
        self.next_custom_number = 1

        min_lon, max_lon = self.plot_df["Long"].min(), self.plot_df["Long"].max()
        min_lat, max_lat = self.plot_df["Lat"].min(), self.plot_df["Lat"].max()
        lon_pad = max((max_lon - min_lon) * 0.08, 0.08)
        lat_pad = max((max_lat - min_lat) * 0.08, 0.08)
        self.bounds_lonlat = (
            min_lon - lon_pad,
            max_lon + lon_pad,
            min_lat - lat_pad,
            max_lat + lat_pad,
        )
        minx, miny = fig1.lonlat_to_mercator(
            self.bounds_lonlat[0],
            self.bounds_lonlat[2],
        )
        maxx, maxy = fig1.lonlat_to_mercator(
            self.bounds_lonlat[1],
            self.bounds_lonlat[3],
        )

        self.figure, self.ax = plt.subplots(figsize=(13, 8))
        self.figure.subplots_adjust(left=0.06, right=0.70, bottom=0.11, top=0.93)
        basemap, basemap_extent = fig1.load_carto_basemap(self.bounds_lonlat, zoom=8)
        self.ax.imshow(basemap, extent=basemap_extent, origin="upper", zorder=1)
        for basin in sorted(self.plot_df["Basin"].dropna().unique()):
            subset = self.plot_df[self.plot_df["Basin"] == basin]
            x, y = fig1.lonlat_to_mercator(subset["Long"], subset["Lat"])
            self.ax.scatter(
                x,
                y,
                s=24,
                c=s5.BASIN_COLORS.get(basin, "#666666"),
                edgecolor="black",
                linewidth=0.35,
                alpha=0.85,
                zorder=3,
            )

        self.line_artists = {}
        self.endpoint_artist = self.ax.scatter(
            [],
            [],
            s=64,
            facecolor="white",
            edgecolor="#D55E00",
            linewidth=1.8,
            zorder=7,
        )
        self.pending_artist, = self.ax.plot(
            [],
            [],
            marker="o",
            color="#D55E00",
            markersize=6,
            linestyle="--",
            zorder=7,
        )
        self.ax.set_xlim(float(minx), float(maxx))
        self.ax.set_ylim(float(miny), float(maxy))
        self.ax.set_aspect("equal")
        self.ax.set_xlabel("Longitude")
        self.ax.set_ylabel("Latitude")
        self.ax.set_title("S5 basin polyline editor")

        self.radio_ax = self.figure.add_axes([0.73, 0.48, 0.25, 0.43])
        self.radio = None

        group_ax = self.figure.add_axes([0.73, 0.405, 0.25, 0.052])
        self.group_box = TextBox(group_ax, "New line group  ", initial="Custom boundary")

        add_line_ax = self.figure.add_axes([0.73, 0.325, 0.115, 0.052])
        add_vertex_ax = self.figure.add_axes([0.865, 0.325, 0.115, 0.052])
        delete_vertex_ax = self.figure.add_axes([0.73, 0.255, 0.115, 0.052])
        delete_line_ax = self.figure.add_axes([0.865, 0.255, 0.115, 0.052])
        reset_ax = self.figure.add_axes([0.73, 0.185, 0.25, 0.052])
        save_ax = self.figure.add_axes([0.73, 0.115, 0.115, 0.052])
        rebuild_ax = self.figure.add_axes([0.865, 0.115, 0.115, 0.052])

        self.add_line_button = Button(add_line_ax, "Add line")
        self.add_vertex_button = Button(add_vertex_ax, "Add vertex")
        self.delete_vertex_button = Button(delete_vertex_ax, "Delete vertex")
        self.delete_line_button = Button(delete_line_ax, "Delete line")
        self.reset_button = Button(reset_ax, "Reset selected")
        self.save_button = Button(save_ax, "Save")
        self.rebuild_button = Button(rebuild_ax, "Save + rebuild")
        self.add_line_button.on_clicked(self.begin_add_line)
        self.add_vertex_button.on_clicked(self.begin_add_vertex)
        self.delete_vertex_button.on_clicked(self.begin_delete_vertex)
        self.delete_line_button.on_clicked(self.delete_selected_line)
        self.reset_button.on_clicked(self.reset_selected)
        self.save_button.on_clicked(self.save)
        self.rebuild_button.on_clicked(self.save_and_rebuild)

        self.status = self.figure.text(
            0.73,
            0.075,
            "",
            fontsize=8.5,
            va="top",
            wrap=True,
        )
        self.figure.text(
            0.73,
            0.025,
            "Scroll: zoom · toolbar: pan · Esc: cancel mode\n"
            "Final output clips lines over land.",
            fontsize=8,
            color="#555555",
            va="top",
        )

        self.figure.canvas.mpl_connect("button_press_event", self.on_press)
        self.figure.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.figure.canvas.mpl_connect("button_release_event", self.on_release)
        self.figure.canvas.mpl_connect("scroll_event", self.on_scroll)
        self.figure.canvas.mpl_connect("key_press_event", self.on_key)
        self._rebuild_line_artists()
        self._rebuild_radio()
        self.select_boundary(self.selected_id)

    @staticmethod
    def _geometry_xy(geometry):
        lon = np.array([coordinate[0] for coordinate in geometry.coords])
        lat = np.array([coordinate[1] for coordinate in geometry.coords])
        return fig1.lonlat_to_mercator(lon, lat)

    def _row_index(self, boundary_id: str | None = None) -> int:
        boundary_id = boundary_id or self.selected_id
        matches = self.boundaries.index[
            self.boundaries["BoundaryID"] == boundary_id
        ]
        if len(matches) != 1:
            raise ValueError(f"Expected one line with ID {boundary_id}")
        return int(matches[0])

    def _selected_geometry(self):
        return self.boundaries.loc[self._row_index(), "geometry"]

    def _display_label(self, row) -> str:
        same_group = self.boundaries["Name"].eq(row.Name)
        group_number = list(self.boundaries.loc[same_group, "BoundaryID"]).index(
            row.BoundaryID
        ) + 1
        suffix = f" [{group_number}]" if same_group.sum() > 1 else ""
        return f"{row.Name}{suffix}"

    def _radio_entries(self):
        return [
            (self._display_label(row), row.BoundaryID)
            for row in self.boundaries.itertuples()
        ]

    def _rebuild_radio(self):
        self.radio_ax.clear()
        entries = self._radio_entries()
        labels = [label for label, _boundary_id in entries]
        active = next(
            (
                index
                for index, (_label, boundary_id) in enumerate(entries)
                if boundary_id == self.selected_id
            ),
            0,
        )
        self.radio = RadioButtons(self.radio_ax, labels, active=active)
        self.radio_ax.set_title("Boundary lines", loc="left", fontsize=10)
        label_to_id = {
            label: boundary_id
            for label, boundary_id in entries
        }
        self.radio.on_clicked(lambda label: self.select_boundary(label_to_id[label]))

    def _rebuild_line_artists(self):
        for artist in self.line_artists.values():
            artist.remove()
        self.line_artists = {}
        for row in self.boundaries.itertuples():
            x, y = self._geometry_xy(row.geometry)
            artist, = self.ax.plot(
                x,
                y,
                color="#4A4A4A",
                linewidth=1.3,
                alpha=0.85,
                zorder=4,
            )
            self.line_artists[row.BoundaryID] = artist

    def _update_selected_artists(self):
        geometry = self._selected_geometry()
        x, y = self._geometry_xy(geometry)
        self.line_artists[self.selected_id].set_data(x, y)
        self.endpoint_artist.set_offsets(np.column_stack([x, y]))
        self.figure.canvas.draw_idle()

    def select_boundary(self, boundary_id):
        self.selected_id = str(boundary_id)
        for line_id, artist in self.line_artists.items():
            selected = line_id == self.selected_id
            artist.set_color("#D55E00" if selected else "#4A4A4A")
            artist.set_linewidth(2.4 if selected else 1.3)
            artist.set_zorder(6 if selected else 4)
        self.mode = "drag"
        self.pending_start = None
        self.pending_artist.set_data([], [])
        self._update_selected_artists()
        row = self.boundaries.loc[self._row_index()]
        self.status.set_text(
            f"Selected: {row['Name']} · {len(row.geometry.coords)} vertices"
        )

    def _event_lonlat(self, event):
        lon, lat = fig1.mercator_to_lonlat(event.xdata, event.ydata)
        return float(lon), float(lat)

    def _nearest_vertex(self, event, threshold=16):
        x, y = self._geometry_xy(self._selected_geometry())
        display = self.ax.transData.transform(np.column_stack([x, y]))
        distances = np.hypot(display[:, 0] - event.x, display[:, 1] - event.y)
        nearest = int(np.argmin(distances))
        return nearest if distances[nearest] <= threshold else None

    def _nearest_segment_insert_index(self, event):
        x, y = self._geometry_xy(self._selected_geometry())
        point = np.array([event.x, event.y], dtype=float)
        display = self.ax.transData.transform(np.column_stack([x, y]))
        distances = []
        for start, end in zip(display[:-1], display[1:]):
            vector = end - start
            denominator = float(np.dot(vector, vector))
            fraction = 0.0 if denominator == 0 else np.clip(
                np.dot(point - start, vector) / denominator,
                0.0,
                1.0,
            )
            projection = start + fraction * vector
            distances.append(float(np.linalg.norm(point - projection)))
        return int(np.argmin(distances)) + 1

    def on_press(self, event):
        if (
            event.inaxes is not self.ax
            or event.xdata is None
            or event.ydata is None
        ):
            return
        if self.mode == "add_line":
            self._handle_add_line_click(event)
            return
        if self.mode == "add_vertex":
            coordinates = [
                [float(value[0]), float(value[1])]
                for value in self._selected_geometry().coords
            ]
            coordinates.insert(
                self._nearest_segment_insert_index(event),
                list(self._event_lonlat(event)),
            )
            self.boundaries.loc[self._row_index(), "geometry"] = LineString(coordinates)
            self.mode = "drag"
            self._update_selected_artists()
            self.status.set_text("Vertex added. Drag it to refine its position.")
            return
        if self.mode == "delete_vertex":
            vertex = self._nearest_vertex(event, threshold=24)
            coordinates = [
                [float(value[0]), float(value[1])]
                for value in self._selected_geometry().coords
            ]
            if vertex is None:
                self.status.set_text("Click closer to the vertex to delete.")
            elif len(coordinates) <= 2:
                self.status.set_text("A line must retain at least two vertices.")
            else:
                coordinates.pop(vertex)
                self.boundaries.loc[self._row_index(), "geometry"] = LineString(coordinates)
                self.mode = "drag"
                self._update_selected_artists()
                self.status.set_text("Vertex deleted.")
            return
        self.active_vertex = self._nearest_vertex(event)

    def on_motion(self, event):
        if (
            self.active_vertex is None
            or event.inaxes is not self.ax
            or event.xdata is None
            or event.ydata is None
        ):
            return
        lon, lat = self._event_lonlat(event)
        coordinates = [
            [float(value[0]), float(value[1])]
            for value in self._selected_geometry().coords
        ]
        coordinates[self.active_vertex] = [lon, lat]
        self.boundaries.loc[self._row_index(), "geometry"] = LineString(coordinates)
        self._update_selected_artists()
        self.status.set_text(
            f"Vertex {self.active_vertex + 1}: {lon:.5f}, {lat:.5f}"
        )

    def on_release(self, _event):
        self.active_vertex = None

    def on_scroll(self, event):
        if (
            event.inaxes is not self.ax
            or event.xdata is None
            or event.ydata is None
        ):
            return
        scale = 0.75 if event.button == "up" else 1.0 / 0.75
        x0, x1 = self.ax.get_xlim()
        y0, y1 = self.ax.get_ylim()
        self.ax.set_xlim(
            event.xdata - (event.xdata - x0) * scale,
            event.xdata + (x1 - event.xdata) * scale,
        )
        self.ax.set_ylim(
            event.ydata - (event.ydata - y0) * scale,
            event.ydata + (y1 - event.ydata) * scale,
        )
        self.figure.canvas.draw_idle()

    def on_key(self, event):
        if event.key == "escape":
            self.mode = "drag"
            self.pending_start = None
            self.pending_artist.set_data([], [])
            self.status.set_text("Cancelled. Drag mode restored.")
            self.figure.canvas.draw_idle()

    def begin_add_line(self, _event=None):
        self.mode = "add_line"
        self.pending_start = None
        self.status.set_text("Click the first endpoint, then the second endpoint.")

    def _handle_add_line_click(self, event):
        lon, lat = self._event_lonlat(event)
        if self.pending_start is None:
            self.pending_start = (lon, lat)
            self.pending_artist.set_data([event.xdata], [event.ydata])
            self.status.set_text("First endpoint set. Click the second endpoint.")
            self.figure.canvas.draw_idle()
            return
        group = self.group_box.text.strip() or "Custom boundary"
        new_id = f"custom-{self.next_custom_number:03d}"
        while new_id in set(self.boundaries["BoundaryID"]):
            self.next_custom_number += 1
            new_id = f"custom-{self.next_custom_number:03d}"
        self.next_custom_number += 1
        new_row = gpd.GeoDataFrame(
            {
                "BoundaryID": [new_id],
                "Name": [group],
                "geometry": [LineString([self.pending_start, (lon, lat)])],
            },
            crs="EPSG:4326",
        )
        self.boundaries = gpd.GeoDataFrame(
            pd.concat([self.boundaries, new_row], ignore_index=True),
            geometry="geometry",
            crs="EPSG:4326",
        )
        self.selected_id = new_id
        self.mode = "drag"
        self.pending_start = None
        self.pending_artist.set_data([], [])
        self._rebuild_line_artists()
        self._rebuild_radio()
        self.select_boundary(new_id)
        self.status.set_text(f"Added another line to group: {group}")

    def begin_add_vertex(self, _event=None):
        self.mode = "add_vertex"
        self.status.set_text("Click the selected polyline where a vertex should be added.")

    def begin_delete_vertex(self, _event=None):
        self.mode = "delete_vertex"
        self.status.set_text("Click the vertex to delete.")

    def delete_selected_line(self, _event=None):
        if len(self.boundaries) <= 1:
            self.status.set_text("At least one boundary line must remain.")
            return
        deleted_name = self.boundaries.loc[self._row_index(), "Name"]
        self.boundaries = self.boundaries[
            self.boundaries["BoundaryID"] != self.selected_id
        ].reset_index(drop=True)
        self.selected_id = str(self.boundaries.iloc[0]["BoundaryID"])
        self._rebuild_line_artists()
        self._rebuild_radio()
        self.select_boundary(self.selected_id)
        self.status.set_text(f"Deleted line: {deleted_name}")

    def reset_selected(self, _event=None):
        matches = self.defaults[self.defaults["BoundaryID"] == self.selected_id]
        if len(matches) != 1:
            self.status.set_text("This custom line has no default geometry.")
            return
        self.boundaries.loc[self._row_index(), "geometry"] = matches.iloc[0].geometry
        self._update_selected_artists()
        self.status.set_text("Selected line reset; save when ready.")

    def save(self, _event=None):
        s5.save_basin_boundaries(self.boundaries)
        self.status.set_text(f"Saved: {s5.BOUNDARY_OVERRIDES_FILE.name}")
        self.figure.canvas.draw_idle()

    def save_and_rebuild(self, _event=None):
        self.save()
        self.status.set_text("Saved. Rebuilding S5 figure…")
        self.figure.canvas.draw_idle()
        self.figure.canvas.flush_events()
        s5.main()
        self.status.set_text("Saved and rebuilt PNG, PDF, and TIFF.")
        self.figure.canvas.draw_idle()


def main():
    BoundaryEditor()
    plt.show()


if __name__ == "__main__":
    main()
