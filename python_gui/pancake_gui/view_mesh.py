"""Mesh view: the unwrapped film (angle on the selected zero x z/L) in true
proportions, with the cell boundaries, the feed and the bearing ends
(port of src/gui/view_mesh.cpp)."""

from __future__ import annotations

import math

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui
from .angle_reference import angle_axis_label, angle_axis_start, angle_zero_position, display_angle
from .case_model import AnalysisType, FeedType, MeshLevel, ShaftPosition, mesh_level_cells, mesh_level_name
from .view_geometry import color, draw_text, wrap_lines

MESH_TOOLTIP = ("Film unwrapped around the bearing: angle along x (zero from the Angle zero choice, growing in "
                "the direction of rotation), axial position z/L along y. Bottom edge z = 0 and top edge z = L are "
                "the bearing ends.")


def ordinal(k: int) -> str:
    """"2nd", "3rd", "4th", ... for the thinning note."""
    tens = k % 100
    suffix = "th"
    if tens < 11 or tens > 13:
        suffix = {1: "st", 2: "nd", 3: "rd"}.get(k % 10, "th")
    return str(k) + suffix


def format_cell(metres: float) -> str:
    """Length in um below 1 mm, else in mm."""
    return "%.0f um" % (metres * 1e6) if metres < 1e-3 else "%.2f mm" % (metres * 1e3)


def draw_clipped_circle(dl, centre, r: float, x0: float, x1: float, fill, outline, thickness: float) -> None:
    """Filled, outlined circle clipped to x0 <= x <= x1 (the feed hole where it wraps
    across the ends of the unwrapped film; ImDrawList::PushClipRect in C++)."""
    points = [(centre[0] + r * math.cos(2.0 * math.pi * i / 32), centre[1] + r * math.sin(2.0 * math.pi * i / 32))
              for i in range(33)]
    clamped = [(min(max(x, x0), x1), y) for x, y in points]
    dpg.draw_polygon(clamped, color=fill, fill=fill, thickness=0, parent=dl)
    run: list[tuple[float, float]] = []
    for x, y in points:
        if x0 <= x <= x1:
            run.append((x, y))
            continue
        if len(run) > 1:
            dpg.draw_polyline(run, color=outline, thickness=thickness, parent=dl)
        run = []
    if len(run) > 1:
        dpg.draw_polyline(run, color=outline, thickness=thickness, parent=dl)


def draw_mesh_view(app, dl, size: tuple[int, int]) -> None:
    """Unwrapped film with cells, feed, bearing ends, the h_max / h_min / feed marks and the axes."""
    case = app.case
    width, height = float(max(size[0], 160)), float(max(size[1], 120))
    dpg.draw_rectangle((0, 0), (width, height), color=[252, 252, 253, 255], fill=[252, 252, 253, 255], parent=dl)

    font = ui.font_size()
    ink = color(theme.TEXT)
    muted = color(theme.MUTED)
    accent = color(theme.ACCENT)
    highlight = color(theme.HIGHLIGHT)
    film_fill = [250, 240, 212, 255]
    feed_fill = [236, 196, 110, 255]

    n_theta, n_z = case.n_theta, case.n_z
    if case.mesh_level != MeshLevel.Custom:
        n_theta, n_z = mesh_level_cells(case.mesh_level)
    n_theta = max(n_theta, 1)
    n_z = max(n_z, 1)
    diameter = max(case.bearing_diameter, 1e-6)
    length = max(case.bearing_length, 1e-6)
    circumference = math.pi * diameter

    # Moving zeros: the shown result, else the estimate of the geometry view.
    feed_deg = case.feed.angle_deg
    hmin_deg = case.load_direction_deg
    if case.analysis == AnalysisType.Transient and case.load_table.file:
        known, direction = app.mean_load_direction()
        if known:
            hmin_deg = direction
    if case.analysis == AnalysisType.Steady and case.position == ShaftPosition.Fixed:
        hmin_deg = case.fixed_attitude_deg
    hmax_deg = hmin_deg + 180.0
    estimated = True
    if 0 <= app.shown_record < len(app.records):
        record = app.records[app.shown_record]
        if record.results_ready and math.isfinite(record.results.h_min_theta_deg):
            hmin_deg = record.results.h_min_theta_deg
            hmax_deg = (record.results.h_max_theta_deg if math.isfinite(record.results.h_max_theta_deg)
                        else hmin_deg + 180.0)
            estimated = False
    zero_deg = angle_zero_position(app.angle_zero, feed_deg, hmax_deg, hmin_deg)
    start = angle_axis_start(app.angle_zero)
    rotation = 1.0 if case.speed >= 0.0 else -1.0

    # Cell sizes and the thinning are known before the layout; the info lines go on top.
    cell_theta = circumference / n_theta
    cell_z = length / n_z
    first = "%d x %d cells (%s), cell %s around x %s along" % (n_theta, n_z, mesh_level_name(case.mesh_level),
                                                                format_cell(cell_theta), format_cell(cell_z))
    if case.feed.type == FeedType.Hole:
        first += "; hole spans %.0f cells" % max(1.0, round(case.feed.hole_diameter / cell_theta))
    second = "Unwrapped film, true proportions (pi D : L)."
    if estimated:
        second += " h_max, h_min: estimated, no result yet."
    info = [(first, ink), (second, muted)]
    if app.highlighted_zone == 0:
        info[1] = ("Bearing ends: the top and bottom edges (z = L, z = 0), highlighted.", highlight)
    # Info lines wrap to the canvas width; room is kept for the grid note (known after the layout).
    info_width = max(width - font, 40.0)
    info_line_count = len(wrap_lines("Grid: every 10th line around, every 10th line along shown.", info_width))
    info_line_count += sum(len(wrap_lines(text, info_width)) for text, _ in info)

    # Plot rectangle with true proportions (pi D : L).
    line = 1.25 * font
    info_h = info_line_count * line + 0.4 * font
    top = info_h
    left = 2.6 * font + ui.text_width("0.75")  # z/L title and ticks
    right = width - 1.0 * font
    bottom = height - 2.4 * line               # angle ticks and title
    marker_row = 0.5 * font + 3.0 * font       # h_max / h_min / feed, up to 3 rows
    avail_w = max(right - left, 40.0)
    avail_h = max(bottom - top - marker_row, 20.0)
    aspect = circumference / length
    w, h = avail_w, avail_w / aspect
    if h > avail_h:
        h = avail_h
        w = h * aspect
    x0 = left + 0.5 * (avail_w - w)
    y0 = top + marker_row + 0.5 * (avail_h - h)
    x1, y1 = x0 + w, y0 + h
    px_per_m = w / circumference

    def x_of(fixed_deg: float) -> float:
        shown = display_angle(fixed_deg, zero_deg, start, rotation)
        return x0 + (shown - start) / 360.0 * w

    def y_of(z_over_l: float) -> float:
        return y1 - z_over_l * h

    dpg.draw_rectangle((x0, y0), (x1, y1), color=film_fill, fill=film_fill, parent=dl)

    # Cell boundaries, thinned to keep lines at least ~4 px apart.
    k_theta = max(1, int(math.ceil(4.0 * n_theta / w)))
    k_z = max(1, int(math.ceil(4.0 * n_z / h)))
    grid = color(theme.MUTED, 0.35)
    for i in range(0, n_theta, k_theta):
        x = x_of(360.0 * i / n_theta)
        dpg.draw_line((x, y0), (x, y1), color=grid, thickness=1.0, parent=dl)
    for j in range(0, n_z + 1, k_z):
        y = y_of(j / n_z)
        dpg.draw_line((x0, y), (x1, y), color=grid, thickness=1.0, parent=dl)

    # Oil feed to scale (wraps across the axis ends; clipped to the film rectangle).
    feed_x = x_of(feed_deg)
    feed_lit = app.highlighted_zone == 1
    outline = highlight if feed_lit else ink
    outline_w = 3.0 if feed_lit else 1.2
    for shift in (-w, 0.0, w):
        if case.feed.type == FeedType.Hole:
            z_c = case.feed.hole_axial_position if case.feed.hole_axial_position >= 0.0 else 0.5 * length
            r = max(0.5 * case.feed.hole_diameter * px_per_m, 2.5)
            c = (feed_x + shift, y_of(z_c / length))
            if c[0] + r < x0 or c[0] - r > x1:
                continue
            draw_clipped_circle(dl, c, r, x0, x1, feed_fill, outline, outline_w)
        else:
            half = max(case.feed.groove_width_deg / 360.0 * w, 1.5) * 0.5
            a = (max(feed_x + shift - half, x0), y0)
            b = (min(feed_x + shift + half, x1), y1)
            if b[0] <= a[0]:
                continue
            dpg.draw_rectangle(a, b, color=feed_fill, fill=feed_fill, parent=dl)
            dpg.draw_rectangle(a, b, color=outline, thickness=outline_w, parent=dl)

    # Outline; the bearing ends are the bottom (z = 0) and top (z = L) edges.
    dpg.draw_rectangle((x0, y0), (x1, y1), color=ink, thickness=1.2, parent=dl)
    if app.highlighted_zone == 0:
        dpg.draw_line((x0, y0), (x1, y0), color=highlight, thickness=4.0, parent=dl)
        dpg.draw_line((x0, y1), (x1, y1), color=highlight, thickness=4.0, parent=dl)
    if app.highlighted_zone in (2, 3):
        dpg.draw_rectangle((x0, y0), (x1, y1), color=color(theme.HIGHLIGHT, 0.6), thickness=3.0, parent=dl)

    # h_max (theta = 0), h_min and the feed above the plot.
    marks = [(hmax_deg, accent, "h_max"), (hmin_deg, ink, "h_min"), (feed_deg, ink, "feed")]
    taken: list[list[tuple[float, float]]] = [[], [], []]  # label x ranges per row
    for deg, col, text in marks:
        x = x_of(deg)
        dpg.draw_line((x, y0 - 0.25 * font), (x, y1), color=color(theme.ACCENT, 0.35), thickness=1.0, parent=dl)
        dpg.draw_triangle((x - 4.0, y0 - 0.35 * font), (x + 4.0, y0 - 0.35 * font), (x, y0 - 0.05 * font),
                          color=col, fill=col, thickness=0, parent=dl)
        text_w = ui.text_width(text)
        tx = min(max(x - 0.5 * text_w, x0 - 0.5 * text_w), x1 - 0.5 * text_w)
        row = 0
        while row < 2:
            if all(not (tx < r[1] + 4.0 and tx + text_w > r[0] - 4.0) for r in taken[row]):
                break
            row += 1
        taken[row].append((tx, tx + text_w))
        draw_text(dl, (tx, y0 - 0.4 * font - font * (1.0 + row)), text, col)

    # Angle ticks every 60 deg, z/L ticks every 0.25.
    for t in range(7):
        x = x0 + w * t / 6.0
        dpg.draw_line((x, y1), (x, y1 + 4.0), color=ink, thickness=1.0, parent=dl)
        text = "%.0f" % (start + 60.0 * t)
        draw_text(dl, (x - 0.5 * ui.text_width(text), y1 + 5.0), text, ink)
    title = angle_axis_label(app.angle_zero)
    draw_text(dl, (0.5 * (x0 + x1) - 0.5 * ui.text_width(title), y1 + 5.0 + line), title, ink)
    for t in range(5):
        y = y_of(0.25 * t)
        dpg.draw_line((x0 - 4.0, y), (x0, y), color=ink, thickness=1.0, parent=dl)
        text = "%.2g" % (0.25 * t)
        draw_text(dl, (x0 - 6.0 - ui.text_width(text), y - 0.5 * font), text, ink)
    draw_text(dl, (0.2 * font, 0.5 * (y0 + y1) - 0.5 * font), "z/L", ink)

    # Info lines.
    if k_theta > 1 or k_z > 1:
        grid_note = ("Grid: every " + (ordinal(k_theta) + " line" if k_theta > 1 else "line") + " around, every " +
                     (ordinal(k_z) + " line" if k_z > 1 else "line") + " along shown.")
        info.append((grid_note, muted))
    y = 0.3 * font
    for text, col in info:
        for wrapped in wrap_lines(text, info_width):
            draw_text(dl, (0.5 * font, y), wrapped, col)
            y += line
