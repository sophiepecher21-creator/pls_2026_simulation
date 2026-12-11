#!/usr/bin/env python3
"""
Spatial transcriptomics grid viewer (PySide6 + Matplotlib).

Views
-----
Measured counts
    One square per grid position, coloured by total measured counts. Hovering a
    square shows its non-zero gene counts (highest first), or "no mRNA readout".

Ground truth
    Squares are coloured by their dominant cell type (composition.csv). Cell
    circles are drawn on top and coloured by cell type. Dark lines mark borders
    between domains (domains.csv). Hovering a square shows ground-truth and
    measured transcript totals, transcripts per cell type, and a per-gene list:
    measured | expected | profile share. Estimates use the true expression
    programs from params.json, scaled by the number of ground-truth transcripts.

Interaction
-----------
    * Hover over a square to show its abbreviated details as a tooltip and its
      complete details in the panel on the right.
    * Click a square to pin its details in the panel. Click it again to release.
    * Switch between views using the buttons above the plot. Switching views
      releases any pinned square.
    * The Matplotlib navigation toolbar supports pan, zoom, and figure export.

Usage
-----
    # Load a complete simulation run using its standard results/ folder structure
    python spatial_viewer_qt.py --run_009

    # Equivalent explicit form
    python spatial_viewer_qt.py --run run_009

    # Alternatively, pass individual files manually
    python spatial_viewer_qt.py --coords coords.csv --counts counts.csv \
        --cells cells.csv --composition composition.csv \
        --domains domains.csv --params params.json

    # Measured counts view only (ground-truth files are optional)
    python spatial_viewer_qt.py --coords coords.csv --counts counts.csv

Dependencies: PySide6, matplotlib, pandas, numpy.
No Plotly, browser, or additional third-party packages are used.
"""
from __future__ import annotations

import argparse
import html
import json
import sys
from collections import OrderedDict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd

from matplotlib import colors as mpl_colors
from matplotlib import colormaps
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Patch, Rectangle
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize

from PySide6.QtCore import Qt
from PySide6.QtGui import QCursor, QFont
from PySide6.QtWidgets import (
    QApplication,
    QButtonGroup,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QSplitter,
    QTextBrowser,
    QTextEdit,
    QToolTip,
    QVBoxLayout,
    QWidget,
    QPushButton,
)


ID_COL = "square_id"
COORD_COLS = ["array_row", "array_col", "x_um", "y_um"]
NO_READOUT_TEXT = "no mRNA readout"
MIN_ESTIMATE_SHOWN = 0.05
EMPTY_COLOUR = "#f2f2f2"
TYPE_PALETTE = [
    "#1f77b4",
    "#e8590c",
    "#2ca02c",
    "#9467bd",
    "#d62728",
    "#8c564b",
    "#17becf",
    "#bcbd22",
]
DOMAIN_LINE_COLOUR = "#111111"
DEFAULT_HOVER_GENES = 15
PANEL_HINT = (
    "<p><i>Hover over a square to see its complete details here.<br>"
    "Click a square to pin its details; click it again to release.</i></p>"
)


# --------------------------------------------------------------------------- #
# Data model
# --------------------------------------------------------------------------- #
@dataclass
class GroundTruth:
    """All data used by the ground-truth view."""

    cells: pd.DataFrame  # index cell_id; center_x_um, center_y_um, radius_um, domain, cell_type
    composition: pd.DataFrame  # long format: square_id, cell_type, n_transcripts
    domains: pd.Series  # index square_id -> domain
    programs: pd.DataFrame  # cell_type x gene: expression probabilities from params.json

    @property
    def cell_types(self) -> list[str]:
        return sorted(set(self.cells["cell_type"]) | set(self.composition["cell_type"]))

    @property
    def type_colours(self) -> dict[str, str]:
        return {
            cell_type: TYPE_PALETTE[i % len(TYPE_PALETTE)]
            for i, cell_type in enumerate(self.cell_types)
        }

    def type_profiles(self) -> pd.DataFrame:
        """Return cell_type x gene expression probabilities."""
        return self.programs


@dataclass
class Dataset:
    """Square geometry, measured counts, and optional ground truth."""

    name: str
    coords: pd.DataFrame  # index square_id; array_row, array_col, x_um, y_um
    counts: pd.DataFrame  # index square_id; columns are gene names
    truth: GroundTruth | None = None
    hover_genes: int = DEFAULT_HOVER_GENES
    extras: dict = field(default_factory=dict)

    @property
    def genes(self) -> list[str]:
        return list(self.counts.columns)


def load_dataset(
    coords_path: str | Path,
    counts_path: str | Path,
    name: str = "measured",
) -> Dataset:
    coords = pd.read_csv(coords_path).set_index(ID_COL)
    missing_coord_columns = [column for column in COORD_COLS if column not in coords.columns]
    if missing_coord_columns:
        raise ValueError(
            "Coordinates file is missing required columns: "
            + ", ".join(missing_coord_columns)
        )
    if coords.empty:
        raise ValueError("The coordinates file contains no squares.")

    counts = pd.read_csv(counts_path).set_index(ID_COL)
    # The counts file may repeat array_row / array_col / x_um / y_um: keep genes only.
    counts = counts.drop(columns=[column for column in COORD_COLS if column in counts.columns])
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0)

    missing = coords.index.difference(counts.index)
    if len(missing):
        print(
            f"[warn] {len(missing)} squares have no row in the counts file "
            f"-> shown as '{NO_READOUT_TEXT}'"
        )
    extra = counts.index.difference(coords.index)
    if len(extra):
        print(f"[warn] {len(extra)} counts rows have no coordinates -> ignored")

    counts = counts.reindex(coords.index).fillna(0)
    return Dataset(name=name, coords=coords, counts=counts)


def load_ground_truth(
    cells_path: str | Path,
    composition_path: str | Path,
    domains_path: str | Path,
    params_path: str | Path,
) -> GroundTruth:
    cells = pd.read_csv(cells_path).set_index("cell_id")
    composition = pd.read_csv(composition_path)
    domains = pd.read_csv(domains_path).set_index(ID_COL)["domain"]
    params = json.loads(Path(params_path).read_text(encoding="utf-8"))
    genes = [f"GENE_{i + 1:04d}" for i in range(params["n_genes"])]
    # expression_programs is ordered in the same way as cell_types.
    programs = pd.DataFrame(
        params["expression_programs"],
        index=params["cell_types"],
        columns=genes,
    )
    return GroundTruth(cells, composition, domains, programs)


# --------------------------------------------------------------------------- #
# General helpers
# --------------------------------------------------------------------------- #
def infer_pitch(values: pd.Series) -> float:
    """Infer spacing between neighbouring square centres along one axis."""
    unique_values = np.sort(values.unique())
    if len(unique_values) < 2:
        return 1.0
    differences = np.diff(unique_values)
    positive_differences = differences[differences > 0]
    return float(np.min(positive_differences)) if len(positive_differences) else 1.0


def _fmt(value) -> str:
    """Format numeric values compactly while tolerating non-numeric labels."""
    try:
        return f"{float(value):g}"
    except (TypeError, ValueError):
        return str(value)


def square_header(square_id, row) -> str:
    sid = html.escape(str(square_id))
    return (
        f"<b>{sid}</b><br>row {_fmt(row.array_row)}, col {_fmt(row.array_col)}"
        f"<br>x = {_fmt(row.x_um)} µm, y = {_fmt(row.y_um)} µm"
    )


def cap_gene_lines(gene_lines: list[str], max_genes: int) -> list[str]:
    """Limit tooltip gene rows; the side panel always receives the full list."""
    if len(gene_lines) <= max_genes:
        return gene_lines
    more = len(gene_lines) - max_genes
    return gene_lines[:max_genes] + [
        f"<i>... +{more} more genes (full list: side panel)</i>"
    ]


def lighten(hex_colour: str, amount: float) -> str:
    """Mix a colour with white (amount 0 = original, amount 1 = white)."""
    rgb = mpl_colors.to_rgb(hex_colour)
    light = tuple(channel + (1.0 - channel) * amount for channel in rgb)
    return mpl_colors.to_hex(light)


def make_square_patches(ds: Dataset) -> list[Rectangle]:
    pitch_x = infer_pitch(ds.coords["x_um"])
    pitch_y = infer_pitch(ds.coords["y_um"])
    return [
        Rectangle(
            (float(row.x_um) - pitch_x / 2, float(row.y_um) - pitch_y / 2),
            pitch_x,
            pitch_y,
        )
        for row in ds.coords.itertuples()
    ]


# --------------------------------------------------------------------------- #
# Hover text generation
# --------------------------------------------------------------------------- #
def measured_hover(ds: Dataset) -> tuple[pd.Series, pd.Series]:
    """Return abbreviated tooltip HTML and complete side-panel HTML per square."""
    values_array = ds.counts.to_numpy()
    genes = np.asarray(ds.counts.columns)
    short_text: list[str] = []
    full_text: list[str] = []

    for square_id, row, values in zip(ds.coords.index, ds.coords.itertuples(), values_array):
        header = square_header(square_id, row)
        nonzero = np.flatnonzero(values)
        if len(nonzero) == 0:
            text = header + f"<br><br><i>{NO_READOUT_TEXT}</i>"
            short_text.append(text)
            full_text.append(text)
            continue

        nonzero = nonzero[np.argsort(-values[nonzero], kind="stable")]
        gene_lines = [
            f"{html.escape(str(genes[i]))}: {_fmt(values[i])}" for i in nonzero
        ]
        total_line = f"<br><br>total counts: {_fmt(values.sum())}<br>"
        short_text.append(
            header + total_line + "<br>".join(cap_gene_lines(gene_lines, ds.hover_genes))
        )
        full_text.append(header + total_line + "<br>".join(gene_lines))

    return (
        pd.Series(short_text, index=ds.coords.index),
        pd.Series(full_text, index=ds.coords.index),
    )


def truth_hover(ds: Dataset) -> tuple[pd.Series, pd.Series]:
    """Return abbreviated and complete ground-truth details for every square."""
    if ds.truth is None:
        raise ValueError("Ground-truth hover details requested without ground-truth data.")

    truth = ds.truth
    profiles = truth.type_profiles().reindex(columns=ds.counts.columns).fillna(0.0)
    genes = np.asarray(ds.counts.columns)
    measured = ds.counts.to_numpy()
    composition_by_square = {
        square_id: group for square_id, group in truth.composition.groupby(ID_COL)
    }
    domains = truth.domains.reindex(ds.coords.index)

    short_text: list[str] = []
    full_text: list[str] = []

    for index, (square_id, row) in enumerate(zip(ds.coords.index, ds.coords.itertuples())):
        domain = domains.loc[square_id]
        domain_label = "n/a" if pd.isna(domain) else _fmt(domain)
        header = square_header(square_id, row) + f"<br>domain: {html.escape(domain_label)}"

        values = measured[index]
        measured_total = values.sum()
        composition = composition_by_square.get(square_id)
        truth_total = 0 if composition is None else composition["n_transcripts"].sum()

        if truth_total <= 0 and measured_total <= 0:
            text = header + f"<br><br><i>{NO_READOUT_TEXT}</i>"
            short_text.append(text)
            full_text.append(text)
            continue

        estimated = np.zeros(len(genes), dtype=float)
        present_types: list[str] = []
        lines = [header, "", f"<b>transcripts (ground truth): {_fmt(truth_total)}</b>"]

        if composition is not None:
            composition = composition.sort_values("n_transcripts", ascending=False)
            for item in composition.itertuples():
                cell_type = str(item.cell_type)
                fraction = (item.n_transcripts / truth_total) if truth_total > 0 else 0.0
                lines.append(
                    f"&nbsp;&nbsp;{html.escape(cell_type)}: {_fmt(item.n_transcripts)} "
                    f"({fraction:.0%})"
                )
                if cell_type in profiles.index:
                    estimated += float(item.n_transcripts) * profiles.loc[cell_type].to_numpy(dtype=float)
                    present_types.append(cell_type)

        lines.append(f"<b>transcripts (measured): {_fmt(measured_total)}</b>")
        if present_types:
            type_label = ", ".join(html.escape(cell_type) for cell_type in present_types)
            lines += [
                "",
                "profile used: true expression program of "
                f"{type_label} (params.json)",
            ]
        lines += ["", "<i>gene: measured | expected | profile share</i>"]

        keep = np.flatnonzero((values > 0) | (estimated >= MIN_ESTIMATE_SHOWN))
        if len(keep):
            keep = keep[np.lexsort((-estimated[keep], -values[keep]))]

        gene_lines: list[str] = []
        for gene_index in keep:
            profile_shares = ", ".join(
                f"{html.escape(cell_type)} {profiles.loc[cell_type].iloc[gene_index]:.1%}"
                for cell_type in present_types
            )
            gene_lines.append(
                f"{html.escape(str(genes[gene_index]))}: {_fmt(values[gene_index])} | "
                f"{estimated[gene_index]:.1f} | {profile_shares or '-'}"
            )

        all_lines = lines + gene_lines
        short_lines = lines + cap_gene_lines(gene_lines, ds.hover_genes)
        short_text.append("<br>".join(short_lines))
        full_text.append("<br>".join(all_lines))

    return (
        pd.Series(short_text, index=ds.coords.index),
        pd.Series(full_text, index=ds.coords.index),
    )


class HoverDetailsCache:
    """Build square details on demand and retain them for subsequent hovers.

    The source tables and numeric arrays are prepared once. Generating HTML for
    every square up front can consume far more memory than the source CSVs, so
    only squares the user actually inspects are formatted and cached.
    """

    def __init__(self, ds: Dataset):
        self.ds = ds
        self.square_ids = list(ds.coords.index)
        self.position = {square_id: i for i, square_id in enumerate(self.square_ids)}
        self.rows = {
            square_id: row
            for square_id, row in zip(self.square_ids, ds.coords.itertuples())
        }
        self.genes = np.asarray(ds.counts.columns, dtype=object)
        self.measured = ds.counts.to_numpy(copy=False)
        self.measured_totals = self.measured.sum(axis=1)
        # Full HTML for every square can be much larger than the original CSVs.
        # Keep a small per-view LRU cache while retaining all numeric source data.
        self._max_cached_squares = 256
        self._cache: dict[str, OrderedDict] = {
            "Measured counts": OrderedDict(),
            "Ground truth": OrderedDict(),
        }

        self.profile_arrays: dict[str, np.ndarray] = {}
        self.composition_by_square: dict[object, list[tuple[str, float]]] = {}
        self.domain_by_square: dict[object, object] = {}
        if ds.truth is not None:
            profiles = (
                ds.truth.type_profiles()
                .reindex(columns=ds.counts.columns)
                .fillna(0.0)
            )
            self.profile_arrays = {
                str(cell_type): profiles.loc[cell_type].to_numpy(dtype=float, copy=True)
                for cell_type in profiles.index
            }

            composition = ds.truth.composition
            if not composition.empty:
                composition = composition.loc[
                    composition[ID_COL].isin(ds.coords.index),
                    [ID_COL, "cell_type", "n_transcripts"],
                ].sort_values(
                    [ID_COL, "n_transcripts"],
                    ascending=[True, False],
                    kind="stable",
                )
                for square_id, group in composition.groupby(ID_COL, sort=False):
                    self.composition_by_square[square_id] = [
                        (str(item.cell_type), float(item.n_transcripts))
                        for item in group.itertuples(index=False)
                    ]
            self.domain_by_square = ds.truth.domains.to_dict()

    def get(self, view_name: str, square_id) -> tuple[str, str]:
        """Return (tooltip HTML, complete panel HTML), computing it only once."""
        cache = self._cache.setdefault(view_name, OrderedDict())
        if square_id in cache:
            cache.move_to_end(square_id)
            return cache[square_id]

        position = self.position[square_id]
        if view_name == "Ground truth" and self.ds.truth is not None:
            details = self._build_truth(position, square_id)
        else:
            details = self._build_measured(position, square_id)
        cache[square_id] = details
        if len(cache) > self._max_cached_squares:
            cache.popitem(last=False)
        return details

    def _build_measured(self, position: int, square_id) -> tuple[str, str]:
        values = self.measured[position]
        header = square_header(square_id, self.rows[square_id])
        nonzero = np.flatnonzero(values)
        if nonzero.size == 0:
            text = header + f"<br><br><i>{NO_READOUT_TEXT}</i>"
            return text, text

        nonzero = nonzero[np.argsort(-values[nonzero], kind="stable")]
        gene_lines = [
            f"{html.escape(str(self.genes[i]))}: {_fmt(values[i])}" for i in nonzero
        ]
        total_line = f"<br><br>total counts: {_fmt(self.measured_totals[position])}<br>"
        full = header + total_line + "<br>".join(gene_lines)
        short = header + total_line + "<br>".join(
            cap_gene_lines(gene_lines, self.ds.hover_genes)
        )
        return short, full

    def _build_truth(self, position: int, square_id) -> tuple[str, str]:
        values = self.measured[position]
        measured_total = self.measured_totals[position]
        domain = self.domain_by_square.get(square_id, np.nan)
        domain_label = "n/a" if pd.isna(domain) else _fmt(domain)
        header = square_header(self.ds.coords.index[position], self.rows[square_id])
        header += f"<br>domain: {html.escape(domain_label)}"

        composition = self.composition_by_square.get(square_id, [])
        truth_total = sum(count for _, count in composition)
        if truth_total <= 0 and measured_total <= 0:
            text = header + f"<br><br><i>{NO_READOUT_TEXT}</i>"
            return text, text

        present_types: list[str] = []
        estimated = np.zeros(len(self.genes), dtype=float)
        lines = [
            header,
            "",
            f"<b>transcripts (ground truth): {_fmt(truth_total)}</b>",
        ]
        for cell_type, count in composition:
            fraction = count / truth_total if truth_total > 0 else 0.0
            lines.append(
                f"&nbsp;&nbsp;{html.escape(cell_type)}: {_fmt(count)} ({fraction:.0%})"
            )
            profile = self.profile_arrays.get(cell_type)
            if profile is not None:
                estimated += count * profile
                present_types.append(cell_type)

        lines.append(f"<b>transcripts (measured): {_fmt(measured_total)}</b>")
        if present_types:
            type_label = ", ".join(html.escape(cell_type) for cell_type in present_types)
            lines += [
                "",
                "profile used: true expression program of "
                f"{type_label} (params.json)",
            ]
        lines += ["", "<i>gene: measured | expected | profile share</i>"]

        keep = np.flatnonzero((values > 0) | (estimated >= MIN_ESTIMATE_SHOWN))
        if keep.size:
            keep = keep[np.lexsort((-estimated[keep], -values[keep]))]

        gene_lines: list[str] = []
        profiles = self.profile_arrays
        for gene_index in keep:
            profile_shares = ", ".join(
                f"{html.escape(cell_type)} {profiles[cell_type][gene_index]:.1%}"
                for cell_type in present_types
            )
            gene_lines.append(
                f"{html.escape(str(self.genes[gene_index]))}: {_fmt(values[gene_index])} | "
                f"{estimated[gene_index]:.1f} | {profile_shares or '-'}"
            )

        full = "<br>".join(lines + gene_lines)
        short = "<br>".join(
            lines + cap_gene_lines(gene_lines, self.ds.hover_genes)
        )
        return short, full


# --------------------------------------------------------------------------- #
# Matplotlib view builders
# --------------------------------------------------------------------------- #
def grid_matrix(ds: Dataset, values) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Place per-square values into a dense y-by-x grid for one QuadMesh.

    A single QuadMesh is substantially lighter than creating one Rectangle
    patch per square. Missing coordinates remain masked rather than being
    mistaken for measured zeroes.
    """
    x_centres = np.sort(ds.coords["x_um"].astype(float).unique())
    y_centres = np.sort(ds.coords["y_um"].astype(float).unique())
    matrix = np.full((len(y_centres), len(x_centres)), np.nan, dtype=float)
    values_array = np.asarray(values, dtype=float)
    x_values = ds.coords["x_um"].to_numpy(dtype=float)
    y_values = ds.coords["y_um"].to_numpy(dtype=float)
    x_indices = np.searchsorted(x_centres, x_values)
    y_indices = np.searchsorted(y_centres, y_values)
    matrix[y_indices, x_indices] = values_array
    return x_centres, y_centres, matrix


def grid_edges(centres: np.ndarray, fallback_pitch: float) -> np.ndarray:
    """Infer mesh edges from centre positions, including single-row/column grids."""
    if len(centres) == 1:
        return np.array([centres[0] - fallback_pitch / 2, centres[0] + fallback_pitch / 2])
    edges = np.empty(len(centres) + 1, dtype=float)
    edges[1:-1] = (centres[:-1] + centres[1:]) / 2
    edges[0] = centres[0] - (centres[1] - centres[0]) / 2
    edges[-1] = centres[-1] + (centres[-1] - centres[-2]) / 2
    return edges


def is_regular_grid(ds: Dataset) -> bool:
    """Check whether a QuadMesh preserves the fixed-size square geometry."""
    for column in ("x_um", "y_um"):
        centres = np.sort(ds.coords[column].astype(float).unique())
        if len(centres) > 2:
            differences = np.diff(centres)
            if not np.allclose(differences, differences.min(), rtol=1e-6, atol=1e-9):
                return False
    return True


def draw_counts_view(ax, ds: Dataset) -> ScalarMappable:
    """Draw measured counts as one efficient QuadMesh."""
    totals = ds.counts.sum(axis=1).reindex(ds.coords.index).fillna(0).to_numpy()
    maximum = max(float(np.max(totals)) if totals.size else 0.0, 1.0)
    norm = Normalize(vmin=0, vmax=maximum)
    cmap = LinearSegmentedColormap.from_list(
        "measured_counts",
        [(0.0, EMPTY_COLOUR), (0.0001, "#fff5eb"), (1.0, "#7f2704")],
    )

    if is_regular_grid(ds):
        x_centres, y_centres, matrix = grid_matrix(ds, totals)
        x_edges = grid_edges(x_centres, infer_pitch(ds.coords["x_um"]))
        y_edges = grid_edges(y_centres, infer_pitch(ds.coords["y_um"]))
        return ax.pcolormesh(
            x_edges,
            y_edges,
            np.ma.masked_invalid(matrix),
            cmap=cmap,
            norm=norm,
            shading="flat",
            edgecolors="white",
            linewidth=0.65,
            antialiased=True,
            zorder=1,
        )

    # Preserve fixed-size square geometry for irregularly spaced coordinates.
    face_colours = [
        EMPTY_COLOUR if value <= 0 else cmap(norm(float(value)))
        for value in totals
    ]
    collection = PatchCollection(
        make_square_patches(ds),
        facecolors=face_colours,
        edgecolors="white",
        linewidths=0.65,
        zorder=1,
    )
    ax.add_collection(collection)
    mappable = ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array(totals)
    return mappable


def _domain_border_segments(ds: Dataset) -> list[list[tuple[float, float]]]:
    """Find square edges separating neighbouring squares with different domains."""
    if ds.truth is None:
        return []

    pitch_x = infer_pitch(ds.coords["x_um"])
    pitch_y = infer_pitch(ds.coords["y_um"])
    domains = ds.truth.domains.reindex(ds.coords.index)
    data = ds.coords.assign(domain=domains)
    lookup = {
        (row.array_row, row.array_col): row.domain
        for row in data.itertuples()
        if pd.notna(row.domain)
    }
    xy_lookup = {
        (row.array_row, row.array_col): (float(row.x_um), float(row.y_um))
        for row in data.itertuples()
    }

    segments: list[list[tuple[float, float]]] = []
    for row in data.itertuples():
        domain = lookup.get((row.array_row, row.array_col))
        if domain is None:
            continue
        x, y = float(row.x_um), float(row.y_um)

        right_key = (row.array_row, row.array_col + 1)
        right_domain = lookup.get(right_key)
        if right_domain is not None and right_domain != domain:
            edge_x = x + pitch_x / 2
            segments.append([(edge_x, y - pitch_y / 2), (edge_x, y + pitch_y / 2)])

        below_key = (row.array_row + 1, row.array_col)
        below_domain = lookup.get(below_key)
        if below_domain is not None and below_domain != domain:
            edge_y = y + pitch_y / 2
            segments.append([(x - pitch_x / 2, edge_y), (x + pitch_x / 2, edge_y)])

    return segments


def draw_truth_view(ax, ds: Dataset) -> None:
    """Draw dominant-type squares, cell circles, and domain borders."""
    if ds.truth is None:
        raise ValueError("Ground-truth view requested without ground-truth data.")

    truth = ds.truth
    colours = truth.type_colours
    composition = truth.composition[
        truth.composition[ID_COL].isin(ds.coords.index)
    ].copy()
    composition = composition[composition["n_transcripts"] > 0]

    dominant_by_square: dict[object, str] = {}
    if not composition.empty:
        dominant = composition.loc[
            composition.groupby(ID_COL)["n_transcripts"].idxmax()
        ]
        dominant_by_square = {
            row[ID_COL]: str(row["cell_type"])
            for _, row in dominant.iterrows()
        }

    type_codes = {cell_type: index + 1 for index, cell_type in enumerate(truth.cell_types)}
    square_codes = np.array(
        [type_codes.get(dominant_by_square.get(square_id), 0) for square_id in ds.coords.index],
        dtype=float,
    )
    palette = [EMPTY_COLOUR] + [lighten(colours[cell_type], 0.55) for cell_type in truth.cell_types]
    if is_regular_grid(ds):
        x_centres, y_centres, matrix = grid_matrix(ds, square_codes)
        x_edges = grid_edges(x_centres, infer_pitch(ds.coords["x_um"]))
        y_edges = grid_edges(y_centres, infer_pitch(ds.coords["y_um"]))
        cmap = mpl_colors.ListedColormap(palette, name="ground_truth")
        norm = mpl_colors.BoundaryNorm(np.arange(-0.5, len(palette) + 0.5, 1), cmap.N)
        ax.pcolormesh(
            x_edges,
            y_edges,
            np.ma.masked_invalid(matrix),
            cmap=cmap,
            norm=norm,
            shading="flat",
            edgecolors="white",
            linewidth=0.65,
            antialiased=True,
            zorder=1,
        )
    else:
        face_colours = [palette[int(code)] for code in square_codes]
        square_collection = PatchCollection(
            make_square_patches(ds),
            facecolors=face_colours,
            edgecolors="white",
            linewidths=0.65,
            zorder=1,
        )
        ax.add_collection(square_collection)

    legend_handles: list[Patch] = []
    for cell_type, colour in colours.items():
        subset = truth.cells[truth.cells["cell_type"] == cell_type]
        circles = [
            Circle(
                (float(cell.center_x_um), float(cell.center_y_um)),
                float(cell.radius_um),
            )
            for cell in subset.itertuples()
        ]
        if circles:
            cell_collection = PatchCollection(
                circles,
                facecolors=[mpl_colors.to_rgba(colour, 0.25)],
                edgecolors=[colour],
                linewidths=1.2,
                zorder=2,
            )
            ax.add_collection(cell_collection)
        legend_handles.append(
            Patch(
                facecolor=mpl_colors.to_rgba(colour, 0.25),
                edgecolor=colour,
                linewidth=1.2,
                label=f"{cell_type} (cells)",
            )
        )

    border_segments = _domain_border_segments(ds)
    if border_segments:
        ax.add_collection(
            LineCollection(
                border_segments,
                colors=DOMAIN_LINE_COLOUR,
                linewidths=2.2,
                zorder=3,
            )
        )

    if legend_handles:
        ax.legend(
            handles=legend_handles,
            title="Ground truth",
            loc="upper right",
            fontsize=8,
            title_fontsize=9,
            framealpha=0.9,
        )


@dataclass
class View:
    name: str
    builder: Callable
    available: Callable[[Dataset], bool] = lambda ds: True


VIEWS: list[View] = [
    View("Measured counts", draw_counts_view),
    View("Ground truth", draw_truth_view, available=lambda ds: ds.truth is not None),
]


# --------------------------------------------------------------------------- #
# Matplotlib canvas and Qt application
# --------------------------------------------------------------------------- #
class SpatialCanvas(FigureCanvasQTAgg):
    """Matplotlib canvas that creates each view once and toggles artist visibility."""

    def __init__(self, parent: QWidget | None = None):
        self.figure = Figure(figsize=(8, 7), dpi=100, facecolor="white")
        super().__init__(self.figure)
        self.setParent(parent)
        self.axes = self.figure.add_subplot(111)
        self._artists_by_view: dict[str, list] = {}
        self._colorbar_axes = None
        self._prepared = False

    def prepare_views(self, ds: Dataset, views: list[View]) -> None:
        """Render all available views once; later switches only toggle visibility."""
        if self._prepared:
            return

        ax = self.axes
        ax.set_facecolor("white")
        for view in views:
            before = {id(artist) for artist in ax.get_children()}
            mappable = view.builder(ax, ds)
            added_artists = [
                artist for artist in ax.get_children() if id(artist) not in before
            ]
            self._artists_by_view[view.name] = added_artists

            if mappable is not None:
                colorbar = self.figure.colorbar(
                    mappable,
                    ax=ax,
                    fraction=0.046,
                    pad=0.04,
                    label="total counts",
                )
                self._colorbar_axes = colorbar.ax

        pitch_x = infer_pitch(ds.coords["x_um"])
        pitch_y = infer_pitch(ds.coords["y_um"])
        x_values = ds.coords["x_um"].astype(float)
        y_values = ds.coords["y_um"].astype(float)

        ax.set_xlim(
            float(x_values.min()) - pitch_x / 2,
            float(x_values.max()) + pitch_x / 2,
        )
        # Match the original viewer: increasing array rows / y are displayed downward.
        ax.set_ylim(
            float(y_values.max()) + pitch_y / 2,
            float(y_values.min()) - pitch_y / 2,
        )
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("x (µm)")
        ax.set_ylabel("y (µm)")
        ax.tick_params(direction="out", colors="#333333")
        for spine in ax.spines.values():
            spine.set_color("#aaaaaa")

        self.figure.subplots_adjust(
            left=0.10,
            right=0.88 if self._colorbar_axes is not None else 0.96,
            bottom=0.11,
            top=0.91,
        )
        self._prepared = True

    def set_active_view(self, view: View, square_count: int) -> None:
        """Show a previously-created view without rebuilding its Matplotlib artists."""
        if not self._prepared:
            raise RuntimeError("prepare_views() must be called before set_active_view().")

        for view_name, artists in self._artists_by_view.items():
            visible = view_name == view.name
            for artist in artists:
                artist.set_visible(visible)

        show_colorbar = view.name == "Measured counts"
        if self._colorbar_axes is not None:
            self._colorbar_axes.set_visible(show_colorbar)

        self.axes.set_title(f"{view.name} ({square_count} squares)", loc="left", pad=12)
        self.draw_idle()


class SpatialViewerWindow(QMainWindow):
    def __init__(self, dataset: Dataset, window_title: str = "Spatial transcriptomics viewer"):
        super().__init__()
        self.dataset = dataset
        self.views = [view for view in VIEWS if view.available(dataset)]
        if not self.views:
            raise ValueError("No available views for this dataset.")

        self.current_view = self.views[0]
        self.pinned_square_id = None
        self.last_hovered_square_id = None
        self.detail_cache = HoverDetailsCache(dataset)
        self._x_centres = np.sort(dataset.coords["x_um"].astype(float).unique())
        self._y_centres = np.sort(dataset.coords["y_um"].astype(float).unique())
        self._pitch_x = infer_pitch(dataset.coords["x_um"])
        self._pitch_y = infer_pitch(dataset.coords["y_um"])
        self._coordinate_to_square = {
            (float(row.x_um), float(row.y_um)): square_id
            for square_id, row in zip(dataset.coords.index, dataset.coords.itertuples())
        }

        self.setWindowTitle(window_title)
        self.resize(1450, 900)
        self._build_ui()
        self._connect_canvas_events()
        self.canvas.prepare_views(self.dataset, self.views)
        self.set_view(self.current_view)

    def _build_ui(self) -> None:
        splitter = QSplitter(Qt.Orientation.Horizontal)
        splitter.setChildrenCollapsible(False)

        plot_widget = QWidget()
        plot_layout = QVBoxLayout(plot_widget)
        plot_layout.setContentsMargins(8, 8, 8, 8)
        plot_layout.setSpacing(6)

        view_row = QHBoxLayout()
        view_row.addWidget(QLabel("View:"))
        self.view_button_group = QButtonGroup(self)
        self.view_button_group.setExclusive(True)
        self.view_buttons: dict[str, QPushButton] = {}

        for view in self.views:
            button = QPushButton(view.name)
            button.setCheckable(True)
            button.clicked.connect(lambda checked=False, selected=view: self.set_view(selected))
            self.view_button_group.addButton(button)
            self.view_buttons[view.name] = button
            view_row.addWidget(button)
        view_row.addStretch(1)
        plot_layout.addLayout(view_row)

        self.canvas = SpatialCanvas(plot_widget)
        self.canvas.setMouseTracking(True)
        self.canvas.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.navigation_toolbar = NavigationToolbar2QT(self.canvas, plot_widget)
        plot_layout.addWidget(self.navigation_toolbar)
        plot_layout.addWidget(self.canvas, stretch=1)
        splitter.addWidget(plot_widget)

        details_widget = QWidget()
        details_widget.setMinimumWidth(340)
        details_widget.setMaximumWidth(560)
        details_layout = QVBoxLayout(details_widget)
        details_layout.setContentsMargins(12, 12, 12, 12)
        details_layout.setSpacing(6)

        panel_title = QLabel("Square details")
        panel_title.setStyleSheet("font-weight: bold; font-size: 14px;")
        self.panel_tag = QLabel("")
        self.panel_tag.setStyleSheet("color: #b45309; font-size: 11px;")
        self.panel_tag.setWordWrap(True)

        self.details_browser = QTextBrowser()
        self.details_browser.setOpenExternalLinks(False)
        self.details_browser.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self.details_browser.setFont(QFont("Consolas", 9))
        self.details_browser.setStyleSheet(
            "QTextBrowser { color: #202124; background-color: #fafafa; "
            "border: 1px solid #dddddd; padding: 5px; }"
        )
        self.details_browser.document().setDefaultStyleSheet(
            "body { color: #202124; background-color: #fafafa; } "
            "b, i, p, span { color: #202124; }"
        )
        self.details_browser.setHtml(PANEL_HINT)

        details_layout.addWidget(panel_title)
        details_layout.addWidget(self.panel_tag)
        details_layout.addWidget(self.details_browser, stretch=1)
        splitter.addWidget(details_widget)
        splitter.setStretchFactor(0, 1)
        splitter.setStretchFactor(1, 0)
        splitter.setSizes([1050, 400])

        central = QWidget()
        central_layout = QHBoxLayout(central)
        central_layout.setContentsMargins(0, 0, 0, 0)
        central_layout.addWidget(splitter)
        self.setCentralWidget(central)

    def _connect_canvas_events(self) -> None:
        self.canvas.mpl_connect("motion_notify_event", self._on_mouse_move)
        self.canvas.mpl_connect("button_press_event", self._on_mouse_click)

    def _nearest_centre(self, sorted_centres: np.ndarray, coordinate: float) -> float | None:
        if len(sorted_centres) == 0:
            return None
        position = int(np.searchsorted(sorted_centres, coordinate))
        candidates = []
        if position < len(sorted_centres):
            candidates.append(float(sorted_centres[position]))
        if position > 0:
            candidates.append(float(sorted_centres[position - 1]))
        nearest = min(candidates, key=lambda value: abs(value - coordinate))
        return nearest

    def _square_at(self, x: float | None, y: float | None):
        if x is None or y is None or not np.isfinite(x) or not np.isfinite(y):
            return None

        x_centre = self._nearest_centre(self._x_centres, float(x))
        y_centre = self._nearest_centre(self._y_centres, float(y))
        if x_centre is None or y_centre is None:
            return None
        if abs(float(x) - x_centre) > self._pitch_x / 2 + 1e-9:
            return None
        if abs(float(y) - y_centre) > self._pitch_y / 2 + 1e-9:
            return None
        return self._coordinate_to_square.get((x_centre, y_centre))

    def _on_mouse_move(self, event) -> None:
        if event.inaxes is not self.canvas.axes:
            if self.last_hovered_square_id is not None:
                self.last_hovered_square_id = None
                QToolTip.hideText()
                if self.pinned_square_id is None:
                    self.details_browser.setHtml(PANEL_HINT)
            return

        square_id = self._square_at(event.xdata, event.ydata)
        if square_id is None:
            if self.last_hovered_square_id is not None:
                self.last_hovered_square_id = None
                QToolTip.hideText()
                if self.pinned_square_id is None:
                    self.details_browser.setHtml(PANEL_HINT)
            return

        if square_id == self.last_hovered_square_id:
            return
        self.last_hovered_square_id = square_id

        short_html, full_html = self.detail_cache.get(self.current_view.name, square_id)
        if short_html:
            QToolTip.showText(QCursor.pos(), short_html, self.canvas)
        if self.pinned_square_id is None:
            self._show_square_details(square_id, full_html)

    def _on_mouse_click(self, event) -> None:
        if event.button != 1 or event.inaxes is not self.canvas.axes:
            return
        # Do not pin squares while the Matplotlib pan/zoom tool is active.
        if getattr(self.navigation_toolbar, "mode", ""):
            return

        square_id = self._square_at(event.xdata, event.ydata)
        if square_id is None:
            return

        if self.pinned_square_id == square_id:
            self.pinned_square_id = None
            self.panel_tag.setText("")
            _, details = self.detail_cache.get(self.current_view.name, square_id)
            self._show_square_details(square_id, details)
        else:
            self.pinned_square_id = square_id
            _, details = self.detail_cache.get(self.current_view.name, square_id)
            self._show_square_details(square_id, details)
            self.panel_tag.setText("pinned — click the same square again to release")

    def _show_square_details(self, square_id, details: str | None = None) -> None:
        if details is None:
            _, details = self.detail_cache.get(self.current_view.name, square_id)
        if details:
            self.details_browser.setHtml(details)

    def set_view(self, view: View) -> None:
        self.current_view = view
        self.pinned_square_id = None
        self.last_hovered_square_id = None
        QToolTip.hideText()
        self.panel_tag.setText("")
        self.details_browser.setHtml(PANEL_HINT)

        button = self.view_buttons.get(view.name)
        if button is not None:
            button.setChecked(True)

        # Hover details are generated on first inspection and cached per square.
        # The plot itself is already built; switching modes only changes visibility.
        self.canvas.set_active_view(view, len(self.dataset.coords))


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--run",
        help=(
            "load a simulation run from results/RUN_ID; for example, --run run_009. "
            "The shorthand --run_009 is also accepted."
        ),
    )
    parser.add_argument(
        "--coords",
        help="CSV: square_id, array_row, array_col, x_um, y_um",
    )
    parser.add_argument("--counts", help="CSV: square_id, GENE_0001, ...")
    parser.add_argument("--cells", help="ground truth: cells.csv")
    parser.add_argument("--composition", help="ground truth: composition.csv")
    parser.add_argument("--domains", help="ground truth: domains.csv")
    parser.add_argument("--params", help="ground truth: params.json (true expression programs)")
    parser.add_argument(
        "--hover-genes",
        type=int,
        default=DEFAULT_HOVER_GENES,
        help="maximum gene rows in the tooltip (the side panel always shows the full list)",
    )
    parser.add_argument(
        "--window-title",
        default="Spatial transcriptomics viewer",
        help="title of the desktop application window",
    )
    return parser


def _normalize_run_shorthand(argv: list[str]) -> list[str]:
    """Convert a one-token --run_009 argument into argparse's --run run_009 form."""
    normalized: list[str] = []
    found_run_shorthand = False
    for argument in argv:
        if argument.startswith("--run_") and len(argument) > len("--run_"):
            if found_run_shorthand:
                raise ValueError("Specify only one --run_XXX argument.")
            run_id = argument[2:]
            normalized.extend(["--run", run_id])
            found_run_shorthand = True
        else:
            normalized.append(argument)
    return normalized


def _paths_for_run(run_id: str) -> dict[str, Path]:
    """Return the standard input paths for results/run_XXX."""
    run_folder = run_id if run_id.startswith("run_") else f"run_{run_id}"
    run_dir = Path("results") / run_folder
    truth_dir = run_dir / "ground_truth"
    return {
        "coords": run_dir / "coordinates.csv",
        "counts": run_dir / "counts.csv",
        "cells": run_dir / "diagnostics" / "cells.csv",
        "composition": truth_dir / "composition.csv",
        "domains": truth_dir / "domains.csv",
        "params": truth_dir / "params.json",
    }


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    try:
        normalized_argv = _normalize_run_shorthand(raw_argv)
    except ValueError as exc:
        parser.error(str(exc))
    args = parser.parse_args(normalized_argv)
    if args.hover_genes < 0:
        parser.error("--hover-genes must be zero or a positive integer")

    explicit_paths = [args.coords, args.counts, args.cells, args.composition, args.domains, args.params]
    if args.run:
        if any(explicit_paths):
            parser.error("use either --run_XXX / --run RUN_ID or explicit file paths, not both")
        paths = _paths_for_run(args.run)
        missing_paths = [path for path in paths.values() if not path.is_file()]
        if missing_paths:
            missing_text = "\n".join(f"  - {path}" for path in missing_paths)
            parser.error(
                f"the run '{args.run}' is missing expected file(s):\n{missing_text}"
            )
        coords_path = paths["coords"]
        counts_path = paths["counts"]
        truth_paths = [paths["cells"], paths["composition"], paths["domains"], paths["params"]]
        print(f"[info] loading simulation run from {Path('results') / (args.run if args.run.startswith('run_') else f'run_{args.run}')}")
    else:
        if not args.coords or not args.counts:
            parser.error("provide --run_XXX (e.g. --run_009) or both --coords and --counts")
        coords_path = args.coords
        counts_path = args.counts
        truth_paths = [args.cells, args.composition, args.domains, args.params]
        if any(truth_paths) and not all(truth_paths):
            parser.error(
                "ground truth requires all of --cells, --composition, --domains and --params"
            )

    dataset = load_dataset(coords_path, counts_path)
    dataset.hover_genes = args.hover_genes

    if all(truth_paths):
        dataset.truth = load_ground_truth(*truth_paths)
    else:
        print("[info] no ground-truth files given -> measured-counts view only")

    # Pass only the executable name to Qt so argparse options are not interpreted by Qt.
    app = QApplication([sys.argv[0]])
    app.setApplicationName("Spatial transcriptomics viewer")
    window = SpatialViewerWindow(dataset, window_title=args.window_title)
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
