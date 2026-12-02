"""Live view window (tabs Geometry | Mesh) and the bearing section drawing
(port of src/gui/view_geometry.cpp).

Fixed frame: x to the right, y up; angles from +x counterclockwise, which is
the direction of rotation for positive speed. h = c + b_x cos(theta) +
b_y sin(theta) with b the bearing displacement, so the journal approaches the
bore at h_min. Everything is to scale apart from the clearance.

The drawings go on a Dear PyGui drawlist that is redrawn when the case, the
window size or a highlight changes.
"""

from __future__ import annotations

import math

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui
from .angle_reference import AngleZero, angle_zero_name
from .case_model import AnalysisType, FeedType, ShaftPosition
from .units import UnitFamily

DEG = math.pi / 180.0


# ---------------------------------------------------------------------------
# Drawing helpers shared with view_mesh.py
# ---------------------------------------------------------------------------

def color(c: theme.Color, alpha: float = 1.0) -> list[int]:
    """Theme colour with extra alpha, as a Dear PyGui colour."""
    return theme.rgba255(c, alpha)


def polar(centre: tuple[float, float], r: float, deg: float) -> tuple[float, float]:
    """Point at fixed-frame angle `deg` and radius `r` [px] around `centre` (y up)."""
    return centre[0] + r * math.cos(deg * DEG), centre[1] - r * math.sin(deg * DEG)


def draw_arrow(dl, start, end, col, thickness: float, head: float) -> None:
    """Straight arrow with a filled head at `end`."""
    dx, dy = end[0] - start[0], end[1] - start[1]
    length = math.hypot(dx, dy)
    if length < 1.0:
        return
    ux, uy = dx / length, dy / length
    base = (end[0] - ux * head, end[1] - uy * head)
    dpg.draw_line(start, base, color=col, thickness=thickness, parent=dl)
    dpg.draw_triangle(end, (base[0] - uy * head * 0.5, base[1] + ux * head * 0.5),
                      (base[0] + uy * head * 0.5, base[1] - ux * head * 0.5), color=col, fill=col, thickness=0,
                      parent=dl)


def draw_arc(dl, centre, r: float, a_min: float, a_max: float, col, thickness: float, segments: int = 32) -> None:
    """Arc in screen angles (radians, y down) like ImDrawList::PathArcTo + PathStroke."""
    points = [(centre[0] + r * math.cos(a_min + (a_max - a_min) * i / segments),
               centre[1] + r * math.sin(a_min + (a_max - a_min) * i / segments)) for i in range(segments + 1)]
    dpg.draw_polyline(points, color=col, thickness=thickness, parent=dl)


def draw_text(dl, pos, text: str, col) -> None:
    """Text in the body font at `pos` (top-left)."""
    dpg.draw_text(pos, text, color=col, size=ui.font_size(), parent=dl)


def label_corner(anchor, deg: float, text: str) -> tuple[float, float]:
    """Top-left corner of a label placed outside the ring at `anchor`."""
    w, h = ui.text_width(text), ui.font_size()
    c, s = math.cos(deg * DEG), math.sin(deg * DEG)
    return anchor[0] + (c - 1.0) * 0.5 * w, anchor[1] - (s + 1.0) * 0.5 * h


def nice_factor(value: float) -> float:
    """Largest of 1, 2, 5 x 10^k not above `value` (at least 1)."""
    if not value > 1.0:
        return 1.0
    decade = 10.0 ** math.floor(math.log10(value))
    mantissa = value / decade
    step = 5.0 if mantissa >= 5.0 else 2.0 if mantissa >= 2.0 else 1.0
    return step * decade


def wrap_lines(text: str, width: float) -> list[str]:
    """Splits `text` into lines no wider than `width` [px] (breaks at spaces)."""
    lines: list[str] = []
    line = ""
    for word in text.split(" "):
        candidate = word if not line else line + " " + word
        if line and ui.text_width(candidate) > width:
            lines.append(line)
            line = word
        else:
            line = candidate
    if line:
        lines.append(line)
    return lines


def wrap_deg(deg: float) -> float:
    """Angle in [0, 360)."""
    value = math.fmod(deg, 360.0)
    return value + 360.0 if value < 0.0 else value


def rects_overlap(a, b) -> bool:
    """ImRect::Overlaps of (x0, y0, x1, y1) rectangles."""
    return b[1] < a[3] and b[3] > a[1] and b[0] < a[2] and b[2] > a[0]


# ---------------------------------------------------------------------------
# Live view window
# ---------------------------------------------------------------------------

class LiveViewWindow:
    """Window "Live view": tabs Geometry | Mesh, the angle-zero choice and the drawing."""

    TAB_TIPS = ("Bearing section to scale, clearance exaggerated: feed, load, rotation, shaft position and the "
                "angle zeros.",
                "Unwrapped film (angle x z/L, true proportions) with the cells, the feed and the bearing ends.")

    def __init__(self, app, parent):
        self.app = app
        self.window = parent
        font = ui.font_size()
        combo_width = font * 13.0
        label_width = ui.text_width("Angle zero") + 8.0 * theme.dpi_scale()
        header = dpg.add_table(parent=parent, header_row=False, policy=dpg.mvTable_SizingStretchProp)
        dpg.add_table_column(parent=header, width_stretch=True)
        dpg.add_table_column(parent=header, width_fixed=True, init_width_or_weight=combo_width + label_width)
        with dpg.table_row(parent=header):
            self.tab_bar = dpg.add_tab_bar(callback=self._tab_chosen)
            self.tabs = []
            for index, name in enumerate(("Geometry", "Mesh")):
                tab = dpg.add_tab(label=name, parent=self.tab_bar, user_data=index)
                ui.item_tooltip(tab, self.TAB_TIPS[index])
                self.tabs.append(tab)
            with dpg.group(horizontal=True):
                _, label = ui.aligned_text(dpg.last_container(), "Angle zero", wrap=False)
                ui.item_tooltip(label, "Where angle 0 lies on every angle axis. Angles grow in the direction of "
                                       "rotation. theta = 0 at the maximum film, theta_in = 0 at the feed.")
                self.zero_combo = dpg.add_combo([angle_zero_name(z) for z in AngleZero], width=-1,
                                                default_value=angle_zero_name(app.angle_zero),
                                                callback=self._zero_chosen)
        canvas = dpg.add_group(parent=parent)  # tooltips attach to the group, not the drawlist
        self.drawlist = dpg.add_drawlist(120, 120, parent=canvas)
        self.tooltip = ui.item_tooltip(canvas, "")
        self.drawn_key = None
        self.dirty = True

    def _tab_chosen(self, sender, tab, user_data=None) -> None:
        self.app.live_view_tab = dpg.get_item_user_data(tab)
        self.dirty = True

    def _zero_chosen(self, sender, label, user_data=None) -> None:
        for zero in AngleZero:
            if angle_zero_name(zero) == label:
                self.app.set_angle_zero(zero)

    def refresh(self) -> None:
        """Tab and angle zero from the app; the drawing is redrawn in the next frame."""
        app = self.app
        tab = self.tabs[1 if app.live_view_tab == 1 else 0]
        if dpg.get_value(self.tab_bar) != tab:
            dpg.set_value(self.tab_bar, tab)
        ui.set_value_quiet(self.zero_combo, angle_zero_name(app.angle_zero))
        self.dirty = True

    def frame(self) -> None:
        """Sizes the drawlist to the space left in the window and redraws it when needed."""
        window_w, window_h = dpg.get_item_rect_size(self.window)
        if window_w <= 0:
            return
        pad = 10.0 * theme.dpi_scale()
        width = max(window_w - 2 * pad, 120.0)
        height = max(ui.height_to_bottom(self.drawlist), 120.0)
        size = (int(width), int(height))
        if size != (dpg.get_item_width(self.drawlist), dpg.get_item_height(self.drawlist)):
            dpg.configure_item(self.drawlist, width=size[0], height=size[1])
            self.dirty = True
        if not self.dirty:
            return
        self.dirty = False
        dpg.delete_item(self.drawlist, children_only=True)
        if self.app.live_view_tab == 1:
            from .view_mesh import draw_mesh_view, MESH_TOOLTIP
            draw_mesh_view(self.app, self.drawlist, size)
            self.tooltip.set(MESH_TOOLTIP)
        else:
            draw_geometry_view(self.app, self.drawlist, size)
            self.tooltip.set(GEOMETRY_TOOLTIP)


GEOMETRY_TOOLTIP = ("Bearing section seen along the shaft axis. Angles are measured from +x counterclockwise; "
                    "positive speed turns counterclockwise. The clearance is exaggerated so the film and the "
                    "shaft offset are visible.")


def draw_geometry_view(app, dl, size: tuple[int, int]) -> None:
    """Bearing section: housing, film, shaft at its position, feed, load and rotation
    arrows, angle zeros and h_min, captions."""
    case = app.case
    units = app.units()
    width, height = float(max(size[0], 120)), float(max(size[1], 120))
    dpg.draw_rectangle((0, 0), (width, height), color=[252, 252, 253, 255], fill=[252, 252, 253, 255], parent=dl)

    font = ui.font_size()
    ink = color(theme.TEXT)
    muted = color(theme.MUTED)
    accent = color(theme.ACCENT)
    highlight = color(theme.HIGHLIGHT)
    housing_fill = [214, 218, 225, 255]
    film_fill = [250, 234, 190, 255]
    shaft_fill = [160, 167, 178, 255]

    # Geometry in metres.
    radius = 0.5 * max(case.bearing_diameter, 1e-6)
    clearance = max(case.radial_clearance, 1e-9)
    if case.thermal:
        outer_radius = 0.5 * case.housing.outer_diameter if case.housing.outer_diameter > 0.0 else 1.1 * radius
    else:
        outer_radius = 1.12 * radius
    factor = nice_factor(0.15 * radius / clearance)
    clearance_shown = min(clearance * factor, 0.3 * radius)

    # Shaft position: last result, the fixed position, or a nominal estimate.
    eps = 0.6
    hmin_deg = case.load_direction_deg
    hmax_deg = hmin_deg + 180.0
    position_note = "Shaft position: estimate (0.6 c toward the load), no result yet"
    load_deg = case.load_direction_deg
    transient = case.analysis == AnalysisType.Transient
    fixed = case.analysis == AnalysisType.Steady and case.position == ShaftPosition.Fixed
    load_known = case.position == ShaftPosition.LoadBalance or transient
    load_from_table = False
    if transient and case.load_table.file:
        load_known, direction = app.mean_load_direction()
        if load_known:
            load_deg = wrap_deg(direction)
        load_from_table = True
        hmin_deg = load_deg
        hmax_deg = load_deg + 180.0
    if fixed:
        eps = min(max(case.fixed_eccentricity_ratio, 0.0), 0.99)
        hmin_deg = case.fixed_attitude_deg
        hmax_deg = hmin_deg + 180.0
        position_note = "Shaft position: fixed by the input"
    if 0 <= app.shown_record < len(app.records):
        record = app.records[app.shown_record]
        r = record.results
        if record.results_ready and math.isfinite(r.eccentricity_ratio) and math.isfinite(r.h_min_theta_deg):
            eps = min(max(r.eccentricity_ratio, 0.0), 0.999)
            hmin_deg = r.h_min_theta_deg
            hmax_deg = r.h_max_theta_deg if math.isfinite(r.h_max_theta_deg) else hmin_deg + 180.0
            position_note = 'Shaft position: from run "%s", eccentricity ratio %.3f' % (record.job.label,
                                                                                        r.eccentricity_ratio)
    feed_deg = case.feed.angle_deg

    # Captions (top left), wrapped to the canvas width; the arrows are named here so
    # that no text is drawn on the shaft.
    captions = [
        ("D = " + ui.format_value(case.bearing_diameter, UnitFamily.Length, units, "geom.diameter") + ", c = " +
         ui.format_value(case.radial_clearance, UnitFamily.SmallLength, units, "geom.clearance") +
         "; clearance x %.0f (exaggerated), the rest to scale" % factor, ink),
        (position_note, muted),
    ]
    two_pi = 2.0 * math.pi
    arrows = "Arrows: blue = rotation %.0f rpm (%.4g Hz)" % (abs(case.speed) * 60.0 / two_pi, abs(case.speed) / two_pi)
    if load_known and not fixed:
        arrows += (", black = load on the shaft (mean of the load table)" if load_from_table
                   else ", black = load on the shaft, W = " + ui.format_value(case.load, UnitFamily.Force, units,
                                                                              "op.load", "%.0f"))
    captions.append((arrows, muted))
    if app.highlighted_zone == 0:
        captions.append(("Bearing ends: see Mesh view", highlight))

    def wrap_captions(wrap_width):
        return [(line, col) for text, col in captions for line in wrap_lines(text, max(wrap_width, 40.0))]

    def block_height(lines):
        return len(lines) * 1.2 * font + 0.4 * font

    # Layout: captions above the drawing, or in a left column when that leaves a
    # larger drawing (wide, short canvas). The ring keeps room for its angle labels.
    label_w = ui.text_width("theta_in = 0 (feed)") + 0.5 * font
    top_lines = wrap_captions(width - font)
    top_h = block_height(top_lines)
    r_top = min(0.5 * width - label_w, 0.5 * (height - top_h) - 2.6 * font)
    column_w = 0.4 * width
    side_lines = wrap_captions(column_w - font)
    side_h = block_height(side_lines)
    region_w = width - column_w
    r_side = min(0.5 * region_w - label_w, 0.5 * height - 2.6 * font)
    side = r_side > r_top and side_h < height - 3.5 * font
    caption_lines = side_lines if side else top_lines
    centre = ((column_w + 0.5 * region_w, 0.5 * height) if side
              else (0.5 * width, top_h + 0.5 * (height - top_h)))
    avail_r = r_side if side else r_top
    scale = max(avail_r, 20.0) / outer_radius  # px per m
    r_bore = radius * scale
    r_outer = outer_radius * scale
    c_px = clearance_shown * scale
    r_shaft = r_bore - c_px
    shaft_centre = polar(centre, eps * c_px, hmin_deg)
    segments = 128

    # Bearing (or housing) ring, film and shaft.
    dpg.draw_circle(centre, r_outer, color=housing_fill, fill=housing_fill, segments=segments, parent=dl)
    if case.thermal:
        dpg.draw_circle(centre, r_outer, color=ink, thickness=1.2, segments=segments, parent=dl)
    dpg.draw_circle(centre, r_bore, color=film_fill, fill=film_fill, segments=segments, parent=dl)

    # Oil feed (cut into the bore).
    band = max(0.04 * r_bore, 4.0)
    hole_r = max(0.5 * case.feed.hole_diameter * scale, 3.0)
    half = 0.5 * max(case.feed.groove_width_deg, 0.5)
    if case.feed.type == FeedType.Hole:
        inner = polar(centre, r_bore - 1.0, feed_deg)
        outer = polar(centre, r_outer + 1.0, feed_deg)
        dpg.draw_line(inner, outer, color=film_fill, thickness=2.0 * hole_r, parent=dl)
        dpg.draw_circle(inner, hole_r, color=film_fill, fill=film_fill, segments=24, parent=dl)
    else:
        draw_arc(dl, centre, r_bore + 0.5 * band - 0.5, -(feed_deg + half) * DEG, -(feed_deg - half) * DEG,
                 film_fill, band + 1.0)
    dpg.draw_circle(centre, r_bore, color=ink, thickness=1.2, segments=segments, parent=dl)

    dpg.draw_circle(shaft_centre, r_shaft, color=shaft_fill, fill=shaft_fill, segments=segments, parent=dl)
    dpg.draw_circle(shaft_centre, r_shaft, color=ink, thickness=1.2, segments=segments, parent=dl)

    # Zone highlights.
    thick = max(3.0, 0.15 * font)
    zone = app.highlighted_zone
    if zone == 0:
        dpg.draw_circle(centre, r_bore, color=color(theme.HIGHLIGHT, 0.45), thickness=thick, segments=segments,
                        parent=dl)
    elif zone == 1:
        if case.feed.type == FeedType.Hole:
            dpg.draw_circle(polar(centre, r_bore, feed_deg), hole_r + 3.0, color=highlight, thickness=thick,
                            segments=24, parent=dl)
        else:
            draw_arc(dl, centre, r_bore + 0.5 * band, -(feed_deg + half) * DEG, -(feed_deg - half) * DEG,
                     color(theme.HIGHLIGHT, 0.8), band + 4.0)
    elif zone == 2:
        dpg.draw_circle(shaft_centre, r_shaft, color=highlight, thickness=thick, segments=segments, parent=dl)
    elif zone == 3:
        dpg.draw_circle(centre, r_bore, color=highlight, thickness=thick, segments=segments, parent=dl)
    elif zone == 4:
        dpg.draw_circle(centre, r_outer, color=highlight, thickness=thick, segments=segments, parent=dl)

    # Centres and line of centres (towards h_min).
    dpg.draw_line(centre, polar(centre, r_bore, hmin_deg), color=color(theme.MUTED, 0.6), thickness=1.0, parent=dl)
    dpg.draw_line((centre[0] - 4, centre[1]), (centre[0] + 4, centre[1]), color=ink, thickness=1.0, parent=dl)
    dpg.draw_line((centre[0], centre[1] - 4), (centre[0], centre[1] + 4), color=ink, thickness=1.0, parent=dl)
    dpg.draw_circle(shaft_centre, 2.5, color=ink, fill=ink, segments=12, parent=dl)

    # Rotation arrow inside the shaft, opposite the load, pointing in the direction of rotation.
    rotation = 1.0 if case.speed >= 0.0 else -1.0
    r_arc = 0.72 * r_shaft
    mid = load_deg + 180.0
    from_deg, to_deg = mid - rotation * 45.0, mid + rotation * 45.0
    draw_arc(dl, shaft_centre, r_arc, -from_deg * DEG, -(to_deg - rotation * 6.0) * DEG, accent, 2.0)
    draw_arrow(dl, polar(shaft_centre, r_arc, to_deg - rotation * 10.0), polar(shaft_centre, r_arc, to_deg),
               accent, 2.0, 0.6 * font)

    # Load arrow from the shaft centre.
    if load_known:
        draw_arrow(dl, shaft_centre, polar(shaft_centre, 0.62 * r_shaft, load_deg), ink, 2.2, 0.75 * font)

    # Angle zeros and h_min, labelled outside the ring; each label moves outwards
    # until its rectangle overlaps no label placed before.
    marks = [(hmax_deg, accent, "theta = 0 (h_max)"),
             (feed_deg, highlight if zone == 1 else ink, "theta_in = 0 (feed)"),
             (hmin_deg, ink, "h_min")]
    placed = []
    for deg, col, text in marks:
        w, h = ui.text_width(text), font
        corner = (0.0, 0.0)
        for stack in range(8):
            anchor = polar(centre, r_outer + 8.0 + stack * 1.15 * font, deg)
            corner = label_corner(anchor, deg, text)
            box = (corner[0] - 2.0, corner[1] - 1.0, corner[0] + w + 2.0, corner[1] + h + 1.0)
            if not any(rects_overlap(box, other) for other in placed):
                break
        placed.append((corner[0] - 2.0, corner[1] - 1.0, corner[0] + w + 2.0, corner[1] + h + 1.0))
        # The mark stops at the ring so it never runs through a stacked label.
        dpg.draw_line(polar(centre, r_bore - 0.5 * c_px, deg), polar(centre, r_outer + 6.0, deg), color=col,
                      thickness=1.5, parent=dl)
        draw_text(dl, corner, text, col)
    if zone == 4 and not case.thermal:
        text = "housing: thermal analysis off"
        draw_text(dl, label_corner(polar(centre, r_outer + 8.0, 45.0), 45.0, text), text, highlight)

    # Fixed-frame axes, bottom left.
    arm = 1.8 * font
    origin = (0.8 * font, height - 0.8 * font)
    draw_arrow(dl, origin, (origin[0] + arm, origin[1]), muted, 1.2, 0.45 * font)
    draw_arrow(dl, origin, (origin[0], origin[1] - arm), muted, 1.2, 0.45 * font)
    draw_text(dl, (origin[0] + arm + 2.0, origin[1] - 0.55 * font), "x", muted)
    draw_text(dl, (origin[0] - 0.3 * font, origin[1] - arm - 1.1 * font), "y", muted)

    # Captions, top left.
    y = 0.3 * font
    for line, col in caption_lines:
        draw_text(dl, (0.5 * font, y), line, col)
        y += 1.2 * font
