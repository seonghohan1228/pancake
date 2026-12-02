"""Tabs of the Results window: Field maps | Polar | Profiles | Transient | Comparison
(port of src/gui/results_tabs.cpp).

The window around them (run picker, key-results card, export, step selector)
is results_window.py. Field maps follow the run's model (plan 0.5): FBNS shows
the void fraction 1 - theta and never a gas field.

Dear PyGui is retained mode, so each tab is a class that builds its widgets
once inside a parent container and has ``update(...)`` to push the result
shown into them. ``update`` is cheap when nothing changed (it compares a key
of its inputs), so the Results window calls it every frame.

The first section holds small plot helpers (colours, series themes, empty-plot
text, pixel geometry of a plot) that the run monitor, batch window and onset
chart use too.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets
from .angle_reference import display_angle
from .case_model import FeedType
from .key_results import KeyResults, ResultForm, percent_difference, result_fields, result_form
from .result_data import (AngleOrder, ComparisonSide, FieldMapUi, PlotCapture, TabContext, TransientUi,
                          angle_order, build_map, ensure_compare, ensure_motion, kUnitFilm, kUnitPower,
                          kUnitPressure, kUnitTemperature, kUnitTorque, make_profile, row_values, scaled,
                          unit_of, zero_position)
from .units import UnitFamily, to_display, unit_options

NAN = math.nan
kGasOnLabel = "gas on (GC+VC)"
kGasOffLabel = "gas off (VC only)"

# ImGui style colours of the light theme used by the custom drawings
# (ImGuiCol_Text, ImGuiCol_Border, ImGuiCol_FrameBg).
_TEXT_COLOUR = theme.rgba255(theme.TEXT)
_BORDER_COLOUR = theme.rgba255(theme.BORDER)
_FRAME_BG_COLOUR = theme.rgba255(theme.FIELD)


# ===========================================================================
# Plot helpers shared by the results-side windows
# ===========================================================================

def rgba(color, alpha: float | None = None) -> list[int]:
    """A theme colour as Dear PyGui RGBA 0-255.

    Accepts ImVec4-style floats in 0..1 or ints in 0..255; `alpha` (0..1)
    replaces the alpha channel.
    """
    values = list(color)
    if all(isinstance(v, float) for v in values) and max(values) <= 1.0:
        values = [int(round(v * 255.0)) for v in values]
    values = [int(v) for v in values]
    if len(values) == 3:
        values.append(255)
    if alpha is not None:
        values[3] = int(round(alpha * 255.0))
    return values


font_size = ui_widgets.font_size    # ImGui::GetFontSize
text_width = ui_widgets.text_width  # ImGui::CalcTextSize().x
has_points = ui_widgets.has_points  # at least one finite (x, y) pair


_THEMES: dict[tuple, int | str] = {}


def series_theme(kind: int, color=None, weight: float | None = None, marker: int | None = None,
                 marker_size: float | None = None, marker_fill=None, marker_weight: float | None = None,
                 fill=None, fill_alpha: float | None = None) -> int | str:
    """Cached plot-series theme (ImPlot::SetNextLineStyle / SetNextMarkerStyle / SetNextFillStyle).

    `kind` is the series type, e.g. ``dpg.mvLineSeries``. Colours are theme colours.
    """
    key = (kind, tuple(rgba(color)) if color is not None else None, weight, marker, marker_size,
           tuple(rgba(marker_fill)) if marker_fill is not None else None, marker_weight,
           tuple(rgba(fill)) if fill is not None else None, fill_alpha)
    if key in _THEMES:
        return _THEMES[key]
    plots = dpg.mvThemeCat_Plots
    with dpg.theme() as item:
        with dpg.theme_component(kind):
            if color is not None:
                dpg.add_theme_color(dpg.mvPlotCol_Line, rgba(color), category=plots)
                dpg.add_theme_color(dpg.mvPlotCol_MarkerOutline, rgba(color), category=plots)
                dpg.add_theme_color(dpg.mvPlotCol_InlayText, rgba(color), category=plots)
            if marker_fill is not None:
                dpg.add_theme_color(dpg.mvPlotCol_MarkerFill, rgba(marker_fill), category=plots)
            elif color is not None:
                dpg.add_theme_color(dpg.mvPlotCol_MarkerFill, rgba(color), category=plots)
            if fill is not None:
                dpg.add_theme_color(dpg.mvPlotCol_Fill, rgba(fill), category=plots)
            if weight is not None:
                dpg.add_theme_style(dpg.mvPlotStyleVar_LineWeight, weight, category=plots)
            if marker is not None:
                dpg.add_theme_style(dpg.mvPlotStyleVar_Marker, marker, category=plots)
            if marker_size is not None:
                dpg.add_theme_style(dpg.mvPlotStyleVar_MarkerSize, marker_size, category=plots)
            if marker_weight is not None:
                dpg.add_theme_style(dpg.mvPlotStyleVar_MarkerWeight, marker_weight, category=plots)
            if fill_alpha is not None:
                dpg.add_theme_style(dpg.mvPlotStyleVar_FillAlpha, fill_alpha, category=plots)
    _THEMES[key] = item
    return item


def add_disabled_text(text: str = "", **kwargs) -> int | str:
    """ImGui::TextDisabled: text in the muted colour."""
    return dpg.add_text(text, color=theme.rgba255(theme.MUTED), **kwargs)


def add_coloured_text(text: str, color, **kwargs) -> int | str:
    """ImGui::TextColored with a theme colour."""
    return dpg.add_text(text, color=theme.rgba255(color), **kwargs)


def add_note(text: str = "", **kwargs) -> int | str:
    """Wrapped disabled text (`note` in results_tabs.cpp)."""
    return add_disabled_text(text, wrap=0, **kwargs)


def finite_or_nan(values) -> list[float]:
    """Plain float list (Dear PyGui wants lists); None becomes NaN."""
    return [float(v) if v is not None else NAN for v in values]


class PlotAxes:
    """One ImPlot plot with an x and a y axis, plus the "No data yet" text of an
    empty plot (ui::fit_if / ui::empty_plot).

    With data the axes auto-fit; without data the limits are fixed to 0..1, the
    tick labels are hidden and a centred text says why the plot is empty.
    """

    def __init__(self, parent, x_label: str = "", y_label: str = "", height: int = -1, width: int = -1,
                 x_ticks: bool = True, log_y: bool = False, empty_text: str = "No data yet", **plot_kwargs):
        self.empty_text = empty_text
        self.x_ticks = x_ticks
        self.log_y = log_y  # an empty plot stays linear (its 0..1 frame has no log)
        self.plot = dpg.add_plot(parent=parent, height=height, width=width, **plot_kwargs)
        self.x_axis = dpg.add_plot_axis(dpg.mvXAxis, label=x_label, parent=self.plot,
                                        no_tick_labels=not x_ticks)
        self.y_axis = dpg.add_plot_axis(dpg.mvYAxis, label=y_label, parent=self.plot,
                                        scale=dpg.mvPlotScale_Log10 if log_y else dpg.mvPlotScale_Linear)
        self.empty_item = dpg.add_text_point(0.5, 0.5, label=empty_text, parent=self.y_axis, show=False)
        self.has_data: bool | None = None

    def set_has_data(self, data: bool) -> None:
        """Switches between auto-fit (data) and the fixed empty frame (no data)."""
        if data == self.has_data:
            return
        self.has_data = data
        if data:
            dpg.configure_item(self.empty_item, show=False)
            dpg.set_axis_limits_auto(self.x_axis)
            dpg.set_axis_limits_auto(self.y_axis)
            dpg.configure_item(self.x_axis, auto_fit=True, no_tick_labels=not self.x_ticks)
            dpg.configure_item(self.y_axis, auto_fit=True, no_tick_labels=False,
                               scale=dpg.mvPlotScale_Log10 if self.log_y else dpg.mvPlotScale_Linear)
        else:
            dpg.configure_item(self.x_axis, auto_fit=False, no_tick_labels=True)
            dpg.configure_item(self.y_axis, auto_fit=False, no_tick_labels=True, scale=dpg.mvPlotScale_Linear)
            dpg.set_axis_limits(self.x_axis, 0.0, 1.0)
            dpg.set_axis_limits(self.y_axis, 0.0, 1.0)
            dpg.configure_item(self.empty_item, show=True, label=self.empty_text)


@dataclass
class PlotArea:
    """Approximate pixel rectangle of a plot's data area, from its frame size.

    ImPlot does not report the data area to Dear PyGui; this mirrors ImPlot's
    layout (PlotPadding 10, LabelPadding 5, tick labels and axis titles) so
    annotations placed in pixels land where the C++ GUI puts them.
    """

    left: float
    top: float
    right: float
    bottom: float

    @staticmethod
    def of(frame_w: float, frame_h: float, y_tick_text: str = "0.5", x_label: bool = True,
           y_label: bool = True, title: bool = False) -> "PlotArea":
        font = font_size()
        pad = 10.0
        label_pad = 5.0
        left = pad + (font + label_pad if y_label else 0.0) + text_width(y_tick_text) + label_pad
        bottom = pad + font + label_pad + (font + label_pad if x_label else 0.0)
        top = pad + (font + label_pad if title else 0.0)
        return PlotArea(left, top, max(frame_w - pad, left + 1.0), max(frame_h - bottom, top + 1.0))

    @property
    def width(self) -> float:
        return self.right - self.left

    @property
    def height(self) -> float:
        return self.bottom - self.top


def free_region(item) -> tuple[float, float]:
    """Width and height from `item`'s top-left corner to the bottom-right of its
    window's content region [px] (ImGui::GetContentRegionAvail at the item).

    Uses last frame's layout; the first frame gets a rough guess.
    """
    window = item
    while window and dpg.get_item_info(window)["type"] != "mvAppItemType::mvWindowAppItem":
        window = dpg.get_item_parent(window)
    if not window:
        return 600.0, 400.0
    try:
        wx, wy = dpg.get_item_pos(window)
        ww, wh = dpg.get_item_rect_size(window)
        ix, iy = dpg.get_item_state(item).get("rect_min") or (wx, wy)
    except Exception:
        return 600.0, 400.0
    padding = 10.0 * theme.dpi_scale()     # WindowPadding
    scrollbar = 14.0 * theme.dpi_scale()   # room for the vertical scrollbar
    return max(wx + ww - ix - padding - scrollbar, 100.0), max(wy + wh - iy - padding, 100.0)


class RadioChoices:
    """Radio buttons over (value, label, tooltip) options that wrap to the next line
    instead of running off the window (ImGui::RadioButton in a SameLine loop).

    Each option is its own one-item Dear PyGui radio button, so each keeps its
    tooltip. Such a button always draws its dot; the buttons not chosen get a
    theme with a transparent check mark, which draws them as unselected.
    """

    def __init__(self, parent, options: list[tuple], get, set):
        self.options = options  # (value, label, tooltip or None)
        self.get, self.set = get, set
        self.group = dpg.add_group(parent=parent)
        self.width_key: int | None = None
        self.buttons: list[int | str] = []
        self.shown: object = object()

    def _build(self, width: float) -> None:
        dpg.delete_item(self.group, children_only=True)
        self.buttons = []
        self.shown = object()
        spacing = 8.0 * theme.dpi_scale()
        row = dpg.add_group(horizontal=True, parent=self.group)
        used = 0.0
        for value, label, tooltip in self.options:
            item_w = ui_widgets.frame_height() + 6.0 * theme.dpi_scale() + text_width(label)
            if used > 0.0 and used + spacing + item_w > width:
                row = dpg.add_group(horizontal=True, parent=self.group)
                used = 0.0
            used += (spacing if used > 0.0 else 0.0) + item_w
            button = dpg.add_radio_button([label], default_value=label, parent=row, user_data=value,
                                          callback=lambda sender, app_data, user_data: self.set(user_data))
            if tooltip:
                ui_widgets.item_tooltip(button, tooltip)
            self.buttons.append(button)

    def update(self, width: float) -> None:
        """Lays the buttons out for `width` pixels and marks the chosen one."""
        key = int(width) // 8
        if key != self.width_key:
            self.width_key = key
            self._build(width)
        current = self.get()
        if current == self.shown:
            return
        self.shown = current
        for button, (value, _, _) in zip(self.buttons, self.options):
            dpg.bind_item_theme(button, 0 if value == current else _unselected_radio_theme())


def _unselected_radio_theme() -> int | str:
    """Theme drawing a one-item radio button as not selected (no check mark)."""
    key = ("radio", "unselected")
    if key not in _THEMES:
        with dpg.theme() as item:
            for enabled in (True, False):
                with dpg.theme_component(dpg.mvRadioButton, enabled_state=enabled):
                    dpg.add_theme_color(dpg.mvThemeCol_CheckMark, (0, 0, 0, 0))
        _THEMES[key] = item
    return _THEMES[key]


def remember_plot(capture: PlotCapture, item, name: str) -> None:
    """Remembers `item` (the plot shown) as the plot the PNG export saves."""
    try:
        state = dpg.get_item_state(item)
    except Exception:
        return
    rect_min, rect_max = state.get("rect_min"), state.get("rect_max")
    if not rect_min or not rect_max:
        return
    capture.min_x, capture.min_y = float(rect_min[0]), float(rect_min[1])
    capture.max_x, capture.max_y = float(rect_max[0]), float(rect_max[1])
    capture.name = name


def value_text(si: float, family: UnitFamily, units: dict, unit_id: str, fmt: str = "%.4g") -> str:
    """Value in the chosen display unit with its label, "-" when not finite (ui::format_value)."""
    if not math.isfinite(si):
        return "-"
    unit = unit_of(units, unit_id, family)
    text = fmt % to_display(unit, si)
    return f"{text} {unit.label}" if unit.label else text


def plain_text(value: float, fmt: str) -> str:
    """printf-style number, "-" when not finite."""
    if not math.isfinite(value):
        return "-"
    return fmt % value


def view_unit(view, units: dict):
    """Display unit of a view: the Results unit choice for p, h and T; None (as stored) otherwise."""
    if view.id == "p":
        return unit_of(units, kUnitPressure, UnitFamily.Pressure)
    if view.id == "h":
        return unit_of(units, kUnitFilm, UnitFamily.SmallLength)
    if view.id == "T":
        return unit_of(units, kUnitTemperature, UnitFamily.Temperature)
    return None


def _set_text(item, text: str) -> None:
    """set_value only when the text changed (keeps the frame cheap)."""
    if dpg.get_value(item) != text:
        dpg.set_value(item, text)


# ===========================================================================
# Field maps
# ===========================================================================

@dataclass
class FeedMark:
    """Feed drawn on a field map: hole (ellipse in degrees x z/L) or groove (band
    over the whole length). Coordinates are display angle [deg] and z / L."""

    groove: bool = False
    x: float = 0.0
    y: float = 0.5
    half_width_deg: float = 0.0  # hole radius or half groove width, along the film
    half_height: float = 0.0     # hole radius per bearing length


class FieldMapsTab:
    """Field-map tab: views of key_results.result_fields for the run's model, the
    heatmap to scale (pi D : L), the cavitated-region outline, the feed, the
    minimum-film line and the model note."""

    def __init__(self, parent, state: FieldMapUi, capture: PlotCapture):
        self.state = state
        self.capture = capture
        self.root = dpg.add_group(parent=parent)
        self.message = add_disabled_text("", parent=self.root, show=False)
        self.selector = dpg.add_group(parent=self.root)
        self.radios: RadioChoices | None = None
        self.selector_key: tuple | None = None

        self.body = dpg.add_group(parent=self.root, show=False)
        row = dpg.add_group(horizontal=True, parent=self.body)
        left = dpg.add_group(parent=row)
        self.strip = dpg.add_drawlist(width=100, height=26, parent=left)
        self.plot = dpg.add_plot(parent=left, width=400, height=200, no_menus=True, no_box_select=True)
        self.x_axis = dpg.add_plot_axis(dpg.mvXAxis, label="", no_gridlines=True, parent=self.plot)
        self.y_axis = dpg.add_plot_axis(dpg.mvYAxis, label="z / L", no_gridlines=True, parent=self.plot)
        dpg.bind_colormap(self.plot, dpg.mvPlotColormap_Viridis)
        self.heat = dpg.add_heat_series([0.0], 1, 1, parent=self.y_axis, format="",
                                        scale_min=0.0, scale_max=1.0)
        self.outline = dpg.add_line_series([], [], parent=self.y_axis)
        dpg.bind_item_theme(self.outline, series_theme(dpg.mvLineSeries, theme.HIGHLIGHT, 2.0))
        self.feed_line = dpg.add_line_series([], [], parent=self.y_axis)
        dpg.bind_item_theme(self.feed_line, series_theme(dpg.mvLineSeries, (255, 255, 255, 150), 1.2))
        self.hmin_line = dpg.add_line_series([], [], parent=self.y_axis)
        dpg.bind_item_theme(self.hmin_line, series_theme(dpg.mvLineSeries, (255, 255, 255, 220), 1.5))
        right = dpg.add_group(parent=row)
        self.bar_spacer = dpg.add_spacer(height=20, parent=right)
        self.bar = dpg.add_colormap_scale(parent=right, colormap=dpg.mvPlotColormap_Viridis, format="%.3g",
                                          width=100, height=200, min_scale=0.0, max_scale=1.0)
        self.note_outline = add_note("", parent=self.root)
        self.note_fbns = add_note("Pressure-plateau model: in the cavity only the liquid (fraction theta) "
                                  "carries shear; the bubble carries none and gas is not tracked.",
                                  parent=self.root, show=False)
        self.draw_key: tuple | None = None

    # -- view selector --------------------------------------------------------

    def _build_selector(self, views) -> None:
        """Radio buttons that wrap to the next line instead of running off the window."""
        dpg.delete_item(self.selector, children_only=True)
        self.radios = RadioChoices(self.selector, [(v.id, v.label, v.tooltip) for v in views],
                                   lambda: self.state.view_id, lambda value: setattr(self.state, "view_id", value))

    # -- update ---------------------------------------------------------------

    def update(self, tab: TabContext) -> None:
        """Pushes the shown grid into the map."""
        if tab.grid is None:
            self._show_message("Reading the results..." if tab.loading else "No result step loaded.")
            return
        cfg, model = tab.config, tab.model
        views = result_fields(cfg, tab.grid)
        if not views:
            self._show_message("This output has no field the maps can show.")
            return
        if not any(v.id == self.state.view_id for v in views):
            self.state.view_id = views[0].id
        selector_key = tuple(v.id for v in views)
        if selector_key != self.selector_key:
            self.selector_key = selector_key
            self._build_selector(views)
        self.radios.update(free_region(self.selector)[0])
        dpg.configure_item(self.selector, show=True)
        view = next(v for v in views if v.id == self.state.view_id)

        unit = view_unit(view, tab.units)
        bar_label = f"{view.label} [{unit.label if unit else view.unit}]"
        m = self.state.map
        if (m.grid is not tab.grid or m.view_id != view.id or m.form != result_form(cfg) or m.zero != tab.zero
                or m.start != tab.start or m.scale != (unit.scale if unit else 1.0)
                or m.offset != (unit.offset if unit else 0.0)):
            build_map(m, tab.grid, view, cfg, tab.zero, tab.start, unit)
            self.draw_key = None
        if not m.available:
            self._show_message("This field is not in the output.")
            dpg.configure_item(self.selector, show=True)
            return
        dpg.configure_item(self.message, show=False)
        dpg.configure_item(self.body, show=True)
        avail_w, avail_h = free_region(self.body)

        length = model.bearing_length if model.bearing_length > 0.0 else 1.0
        aspect = length / (math.pi * model.bearing_diameter) if model.bearing_diameter > 0.0 else 0.3
        feed = FeedMark()
        feed.groove = model.feed.type == FeedType.Groove
        feed.x = display_angle(model.feed.angle_deg, tab.zero, tab.start)
        if feed.groove:
            feed.half_width_deg = 0.5 * model.feed.groove_width_deg
        else:
            radius = 0.5 * model.feed.hole_diameter
            bearing_radius = 0.5 * model.bearing_diameter if model.bearing_diameter > 0.0 else 1.0
            feed.y = (min(max(model.feed.hole_axial_position / length, 0.0), 1.0)
                      if model.feed.hole_axial_position >= 0.0 else 0.5)
            feed.half_width_deg = radius / bearing_radius * 180.0 / math.pi
            feed.half_height = radius / length
        hmin_x = (display_angle(tab.grid_results.h_min_theta_deg, tab.zero, tab.start)
                  if math.isfinite(tab.grid_results.h_min_theta_deg) else NAN)

        key = (id(m), m.view_id, m.zero, m.start, m.scale, m.offset, id(m.grid), bar_label, tab.x_label,
               int(avail_w), int(avail_h), aspect, feed, hmin_x)
        if key != self.draw_key:
            self.draw_key = key
            self._draw(m, bar_label, tab.x_label, tab.start, min(max(aspect, 0.05), 2.0), feed, hmin_x,
                       avail_w, avail_h)

        form = result_form(cfg)
        _set_text(self.note_outline,
                  "Purple outline: cavitated region (free-gas volume fraction 0.5). Light outline: feed. "
                  "Dashed line: minimum film. Width and height to scale (pi D : L)."
                  if form == ResultForm.Coupled else
                  "Purple outline: cavitated region (void fraction 0.5). Light outline: feed. "
                  "Dashed line: minimum film. Width and height to scale (pi D : L).")
        dpg.configure_item(self.note_outline, show=True)
        dpg.configure_item(self.note_fbns, show=form == ResultForm.Fbns)
        remember_plot(self.capture, self.plot, "field_map")

    def _show_message(self, text: str) -> None:
        _set_text(self.message, text)
        dpg.configure_item(self.message, show=True)
        dpg.configure_item(self.selector, show=False)
        dpg.configure_item(self.body, show=False)
        dpg.configure_item(self.note_outline, show=False)
        dpg.configure_item(self.note_fbns, show=False)

    def _draw(self, m, bar_label: str, x_label: str, start: float, aspect: float, feed: FeedMark,
              hmin_x: float, avail_w: float, avail_h: float) -> None:
        font = font_size()
        bar_w = font * 6.5
        strip_h = font * 1.6  # "feed" / "h_min" labels above the plot
        pad_x, pad_y = font * 4.0, font * 3.6
        spacing = 8.0
        inner_w = max(avail_w - bar_w - spacing - pad_x, 120.0)
        inner_h = inner_w * aspect
        line_h = font + 6.0
        max_h = max(avail_h - line_h * 4.0 - pad_y - strip_h, 80.0)
        if inner_h > max_h:
            inner_h = max_h
            inner_w = inner_h / aspect
        size_x, size_y = inner_w + pad_x, inner_h + pad_y

        dpg.configure_item(self.plot, width=int(size_x), height=int(size_y))
        dpg.configure_item(self.x_axis, label=x_label)
        dpg.set_axis_limits(self.x_axis, start, start + 360.0)
        dpg.set_axis_limits(self.y_axis, 0.0, 1.0)
        # A flat map (pi D >> L) leaves little height: fewer z/L ticks so they never collide.
        if inner_h < 3.0 * font:
            dpg.set_axis_ticks(self.y_axis, (("0", 0.0), ("1", 1.0)))
        elif inner_h < 7.0 * font:
            dpg.set_axis_ticks(self.y_axis, (("0", 0.0), ("0.5", 0.5), ("1", 1.0)))
        else:
            dpg.reset_axis_ticks(self.y_axis)
        dpg.configure_item(self.heat, x=m.values, rows=m.rows, cols=m.cols, scale_min=m.vmin, scale_max=m.vmax,
                           bounds_min=(m.x_left, 0.0), bounds_max=(m.x_left + 360.0, 1.0))

        # Cavitated-region outline: one line series, NaN between the cell edges.
        xs, ys = [], []
        for i in range(0, len(m.outline) - 3, 4):
            xs.extend((m.outline[i], m.outline[i + 2], NAN))
            ys.extend((m.outline[i + 1], m.outline[i + 3], NAN))
        dpg.set_value(self.outline, [xs, ys])

        # Feed: light outline of the hole or the groove, repeated one period
        # either side so a feed at the seam shows on both edges.
        xs, ys = [], []
        for shift in (-360.0, 0.0, 360.0):
            cx = feed.x + shift
            if feed.groove:
                for edge in (cx - feed.half_width_deg, cx + feed.half_width_deg):
                    xs.extend((edge, edge, NAN))
                    ys.extend((0.0, 1.0, NAN))
            else:
                for k in range(49):
                    a = 2.0 * math.pi * k / 48.0
                    xs.append(cx + feed.half_width_deg * math.cos(a))
                    ys.append(feed.y + feed.half_height * math.sin(a))
                xs.append(NAN)
                ys.append(NAN)
        dpg.set_value(self.feed_line, [xs, ys])

        # Minimum film: dashed vertical line (dash 0.5 font, gap 0.35 font, in pixels).
        area = PlotArea.of(size_x, size_y, "0.5")
        xs, ys = [], []
        if math.isfinite(hmin_x):
            per_px = 1.0 / max(area.height, 1.0)
            dash, gap = 0.5 * font * per_px, 0.35 * font * per_px
            s = 0.0
            while s < 1.0:
                e = min(s + dash, 1.0)
                xs.extend((hmin_x, hmin_x, NAN))
                ys.extend((1.0 - s, 1.0 - e, NAN))
                s += dash + gap
        dpg.set_value(self.hmin_line, [xs, ys])

        # Labels in a strip above the plot, each centred on its x pixel with a
        # short tick down to the plot edge; an overlapping label moves sideways.
        dpg.configure_item(self.strip, width=int(size_x), height=int(strip_h))
        dpg.delete_item(self.strip, children_only=True)

        def pixel_x(x: float) -> float:
            return area.left + (x - start) / 360.0 * area.width

        labels = [(pixel_x(feed.x), "feed")]
        if math.isfinite(hmin_x):
            labels.append((pixel_x(hmin_x), "h_min"))
        labels.sort()
        last_right = -1.0e9
        for x, text in labels:
            w = text_width(text)
            x0 = min(max(x - 0.5 * w, area.left), max(area.left, area.right - w))
            x0 = max(x0, last_right + 0.5 * font)
            last_right = x0 + w
            dpg.draw_text((x0, 0.0), text, size=font, color=_TEXT_COLOUR, parent=self.strip)
            anchor = min(max(x, x0), x0 + w)
            dpg.draw_line((anchor, font), (x, strip_h), color=rgba(theme.MUTED), thickness=1.0,
                          parent=self.strip)

        # Colour bar: its title runs along the bar; drop the quantity when it does not fit.
        bar_h = max(size_y, 9.0 * font)
        label = bar_label
        bracket = label.find(" [")
        if text_width(label) > bar_h - font and bracket >= 0:
            label = label[bracket + 1:]
        dpg.configure_item(self.bar_spacer, height=int(strip_h - 6.0))
        dpg.configure_item(self.bar, label=label, min_scale=m.vmin, max_scale=m.vmax, width=int(bar_w),
                           height=int(bar_h))


# ===========================================================================
# Polar plot
# ===========================================================================

class PolarTab:
    """Mid-plane pressure around the bearing with the ambient and saturation circles."""

    def __init__(self, parent, capture: PlotCapture):
        self.capture = capture
        self.root = dpg.add_group(parent=parent)
        self.message = add_disabled_text("", parent=self.root, show=False)
        self.body = dpg.add_group(parent=self.root, show=False)
        # A drawlist takes no tooltip; the group around it does.
        self.canvas_group = dpg.add_group(parent=self.body)
        self.canvas = dpg.add_drawlist(width=300, height=300, parent=self.canvas_group)
        self.tooltip = dpg.add_tooltip(self.canvas_group)
        self.tooltip_text = dpg.add_text("", parent=self.tooltip)
        self.legend = dpg.add_text("", wrap=0, parent=self.body)
        add_note("Angles grow counter-clockwise, in the direction of rotation.", parent=self.body)
        self.draw_key: tuple | None = None
        self.hover_data: tuple | None = None  # (centre, start, angles, values, units)

    def update(self, tab: TabContext) -> None:
        """Redraws the polar plot when the result, zero, units or size changed."""
        if tab.grid is None:
            self._show_message("No result step loaded.")
            return
        grid = tab.grid
        p = grid.field("p")
        if p is None:
            self._show_message("This output has no pressure field.")
            return
        dpg.configure_item(self.message, show=False)
        dpg.configure_item(self.body, show=True)
        avail_w, avail_h = free_region(self.canvas_group)
        pu = unit_of(tab.units, kUnitPressure, UnitFamily.Pressure)
        key = (id(grid), tab.zero, tab.start, tab.p_sat, tab.model.ambient_pressure, tab.model.feed.angle_deg,
               tab.grid_results.h_min_theta_deg, pu.label, int(avail_w), int(avail_h))
        if key != self.draw_key:
            self.draw_key = key
            self._draw(tab, p, avail_w, avail_h)
        self._update_hover(tab)
        remember_plot(self.capture, self.canvas, "polar_pressure")

    def _show_message(self, text: str) -> None:
        _set_text(self.message, text)
        dpg.configure_item(self.message, show=True)
        dpg.configure_item(self.body, show=False)

    def _draw(self, tab: TabContext, p, avail_w: float, avail_h: float) -> None:
        grid, model, units = tab.grid, tab.model, tab.units
        zero, start, p_sat = tab.zero, tab.start, tab.p_sat
        order = angle_order(grid, zero, start)
        values = row_values(grid, p, grid.ny // 2, order)
        p_amb = model.ambient_pressure
        hi = lo = 0.0
        for v in values:
            if math.isfinite(v):
                hi, lo = max(hi, v - p_amb), min(lo, v - p_amb)
        if p_sat > 0.0:
            hi, lo = max(hi, p_sat - p_amb), min(lo, p_sat - p_amb)

        font = font_size()
        line_h = font + 6.0
        # Room beside the circle so marker labels at 0 and 180 deg never sit on the angle labels.
        margin = text_width("h_min 180")
        side = max(220.0, min(avail_w - 2.0 * margin, avail_h - line_h * 4.5))
        canvas = self.canvas
        dpg.configure_item(canvas, width=int(side + 2.0 * margin), height=int(side))
        dpg.delete_item(canvas, children_only=True)
        cx, cy = margin + side * 0.5, side * 0.5
        r_max = side * 0.40
        r_0, r_min = r_max * 0.5, r_max * 0.08
        gain = (r_max - r_0) / hi if hi > 0.0 else 0.0
        if lo < 0.0:
            inward = (r_0 - r_min) / -lo
            gain = min(gain, inward) if gain > 0.0 else inward

        def at(display_deg: float, radius: float) -> tuple[float, float]:
            a = math.radians(display_deg)
            return cx + radius * math.cos(a), cy - radius * math.sin(a)

        text_colour = _TEXT_COLOUR
        taken: list[tuple[float, float, float, float]] = []  # angle and marker labels
        dpg.draw_circle((cx, cy), r_max * 1.05, color=_FRAME_BG_COLOUR, fill=_FRAME_BG_COLOUR, segments=128,
                        parent=canvas)

        # Fill between the ambient circle and the curve: over-pressure and
        # under-pressure in two colours. A segment that crosses ambient is split
        # at the crossing so each piece is convex. Dear PyGui cannot switch off
        # the anti-aliased fill that ImGui leaves as seams between translucent
        # pieces, so the fill colours are pre-blended onto the white disc and
        # each piece overlaps its neighbour a little; the spokes go on top.
        def opaque(color) -> list[int]:
            r, g, b, a = color
            return theme.rgba255((r * a + (1.0 - a), g * a + (1.0 - a), b * a + (1.0 - a), 1.0))

        over, under = opaque(theme.OVER_PRESSURE), opaque(theme.UNDER_PRESSURE)
        overlap = 0.25  # deg
        n = len(values)
        for k in range(n):
            l = (k + 1) % n
            if not (math.isfinite(values[k]) and math.isfinite(values[l])):
                continue
            a0 = order.angles[k]
            a1 = order.angles[l] + (360.0 if l == 0 else 0.0)
            if a1 - a0 > 30.0:
                continue  # a gap in the data, not a segment
            d0, d1 = values[k] - p_amb, values[l] - p_amb

            def piece(b0: float, e0: float, b1: float, e1: float) -> None:
                colour = over if (e0 + e1) >= 0.0 else under
                b1 += overlap
                dpg.draw_quad(at(b0, r_0), at(b0, r_0 + gain * e0), at(b1, r_0 + gain * e1), at(b1, r_0),
                              color=colour, fill=colour, thickness=0.0, parent=canvas)

            if (d0 >= 0.0) == (d1 >= 0.0):
                piece(a0, d0, a1, d1)
            else:
                t = d0 / (d0 - d1)
                ac = a0 + t * (a1 - a0)
                piece(a0, d0, ac, 0.0)
                piece(ac, 0.0, a1, d1)

        for q in range(12):
            angle = start + 30.0 * q
            dpg.draw_line((cx, cy), at(angle, r_max * 1.05), color=_BORDER_COLOUR, thickness=1.0, parent=canvas)
            if q % 3 != 0:
                continue
            label = "%.0f" % angle
            w, h = text_width(label), font
            px, py = at(angle, r_max * 1.16)
            corner = (px - w * 0.5, py - h * 0.5)
            taken.append((corner[0], corner[1], corner[0] + w, corner[1] + h))
            dpg.draw_text(corner, label, size=font, color=text_colour, parent=canvas)
        dpg.draw_circle((cx, cy), r_0, color=rgba(theme.MUTED), thickness=1.5, segments=128, parent=canvas)
        if p_sat > 0.0:
            dpg.draw_circle((cx, cy), r_0 + gain * (p_sat - p_amb), color=rgba(theme.HIGHLIGHT), thickness=1.5,
                            segments=128, parent=canvas)
        points = [at(order.angles[k], r_0 + gain * (v - p_amb)) for k, v in enumerate(values) if math.isfinite(v)]
        if len(points) > 2:
            dpg.draw_polyline(points, closed=True, color=rgba(theme.ACCENT), thickness=2.0, parent=canvas)

        area = (0.0, 0.0, side + 2.0 * margin, side)

        def overlaps(a, b) -> bool:
            return a[0] < b[2] and a[2] > b[0] and a[1] < b[3] and a[3] > b[1]

        def marker(fixed_deg: float, label: str) -> None:
            display = display_angle(fixed_deg, zero, start)
            pos = at(display, r_max * 1.05)
            dpg.draw_circle(pos, 4.5, color=text_colour, fill=text_colour, parent=canvas)
            # Outside the ring, on the side of the marker; stacked outwards if taken.
            w, h = text_width(label), font
            c, s = math.cos(math.radians(display)), math.sin(math.radians(display))
            gap = font * 0.4
            fallback = None
            for k in range(3):
                for side_shift in (0.0, 1.0, -1.0):
                    ax, ay = at(display, r_max * 1.12 + k * h)
                    x0 = ax + (c - 1.0) * 0.5 * w + side_shift * (w + gap)
                    y0 = ay - (s + 1.0) * 0.5 * h
                    x0 = min(max(x0, area[0]), area[2] - w)
                    y0 = min(max(y0, area[1]), area[3] - h)
                    if k == 0 and side_shift == 0.0:
                        fallback = (x0, y0)
                    rect = (x0, y0, x0 + w, y0 + h)
                    if any(overlaps(rect, other) for other in taken):
                        continue
                    taken.append(rect)
                    dpg.draw_text((x0, y0), label, size=font, color=text_colour, parent=canvas)
                    return
            dpg.draw_text(fallback, label, size=font, color=text_colour, parent=canvas)

        marker(model.feed.angle_deg, "feed")
        if math.isfinite(tab.grid_results.h_min_theta_deg):
            marker(tab.grid_results.h_min_theta_deg, "h_min")
        # Direction of rotation: short arc with an arrow head (angles grow counter-clockwise).
        arc = [at(start + 30.0 + 2.5 * i, r_max * 0.3) for i in range(17)]
        muted = rgba(theme.MUTED)
        dpg.draw_polyline(arc, color=muted, thickness=2.0, parent=canvas)
        tip, back = arc[-1], at(start + 60.0, r_max * 0.3)
        length = max(math.hypot(tip[0] - back[0], tip[1] - back[1]), 1.0)
        head = font * 0.45
        dx, dy = (tip[0] - back[0]) / length * head, (tip[1] - back[1]) / length * head
        dpg.draw_triangle((tip[0] + dx, tip[1] + dy), (tip[0] - dy, tip[1] + dx), (tip[0] + dy, tip[1] - dx),
                          color=muted, fill=muted, parent=canvas)

        self.hover_data = ((cx, cy), start, order.angles, values)
        p_sat_text = value_text(p_sat, UnitFamily.Pressure, units, kUnitPressure) if p_sat > 0.0 else "unknown"
        _set_text(self.legend,
                  "Mid-plane pressure (blue line): radius grows with the pressure above ambient. Blue fill: above "
                  "ambient; orange fill: below ambient. Grey circle: ambient pressure "
                  + value_text(p_amb, UnitFamily.Pressure, units, kUnitPressure)
                  + ". Purple circle: saturation pressure " + p_sat_text + ".")

    def _update_hover(self, tab: TabContext) -> None:
        """Tooltip with the angle and pressure under the mouse."""
        if self.hover_data is None or not dpg.is_item_hovered(self.canvas_group):
            return
        (cx, cy), start, angles, values = self.hover_data
        if not values:
            return
        rect_min = dpg.get_item_state(self.canvas).get("rect_min") or (0, 0)
        mouse = dpg.get_mouse_pos(local=False)
        mx, my = mouse[0] - rect_min[0], mouse[1] - rect_min[1]
        a = math.degrees(math.atan2(-(my - cy), mx - cx))
        a = display_angle(a, 0.0, start)
        best = min(range(len(angles)), key=lambda k: abs(angles[k] - a))
        _set_text(self.tooltip_text, "%.1f deg: %s" % (
            angles[best], value_text(values[best], UnitFamily.Pressure, tab.units, kUnitPressure)))


# ===========================================================================
# Profiles
# ===========================================================================

class ProfilesTab:
    """Pressure and film thickness along the angle at an axial position."""

    def __init__(self, parent, capture: PlotCapture, profile_z: float = 0.5):
        self.capture = capture
        self.profile_z = profile_z
        self.root = dpg.add_group(parent=parent)
        self.slider = dpg.add_slider_float(label="Axial position z / L", default_value=profile_z, min_value=0.0,
                                           max_value=1.0, format="%.2f", width=int(font_size() * 12.0),
                                           parent=self.root, callback=self._on_slider)
        ui_widgets.item_tooltip(self.slider, "Where along the bearing length the profiles are taken (0.5 = mid-plane).")
        self.message = add_disabled_text("No result step loaded.", parent=self.root, show=False)
        self.plot = dpg.add_plot(parent=self.root, width=-1, height=260, show=False)
        dpg.add_plot_legend(parent=self.plot, location=dpg.mvPlot_Location_NorthEast)
        self.x_axis = dpg.add_plot_axis(dpg.mvXAxis, label="", parent=self.plot)
        self.y_axis = dpg.add_plot_axis(dpg.mvYAxis, label="", parent=self.plot)
        self.y2_axis = dpg.add_plot_axis(dpg.mvYAxis2, label="", parent=self.plot, opposite=True,
                                         no_gridlines=True)
        self.pressure = dpg.add_line_series([], [], label="Pressure", parent=self.y_axis)
        dpg.bind_item_theme(self.pressure, series_theme(dpg.mvLineSeries, theme.ACCENT, 2.0))
        self.ambient = dpg.add_inf_line_series([0.0], label="Ambient pressure", horizontal=True, parent=self.y_axis)
        dpg.bind_item_theme(self.ambient, series_theme(dpg.mvInfLineSeries, theme.MUTED, 1.0))
        self.saturation = dpg.add_inf_line_series([0.0], label="Saturation pressure", horizontal=True,
                                                  parent=self.y_axis)
        dpg.bind_item_theme(self.saturation, series_theme(dpg.mvInfLineSeries, theme.HIGHLIGHT, 1.0))
        self.film = dpg.add_line_series([], [], label="Film thickness", parent=self.y2_axis)
        dpg.bind_item_theme(self.film, series_theme(dpg.mvLineSeries, theme.WARN, 2.0))
        self.key: tuple | None = None
        self.has_data: bool | None = None

    def _on_slider(self, sender=None, value=None, user_data=None) -> None:
        self.profile_z = float(value)

    def update(self, tab: TabContext) -> None:
        """Pushes the profile at the slider position into the plot."""
        if tab.grid is None:
            dpg.configure_item(self.message, show=True)
            dpg.configure_item(self.plot, show=False)
            return
        dpg.configure_item(self.message, show=False)
        dpg.configure_item(self.plot, show=True, height=int(max(260.0, free_region(self.plot)[1])))
        units = tab.units
        pu = unit_of(units, kUnitPressure, UnitFamily.Pressure)
        hu = unit_of(units, kUnitFilm, UnitFamily.SmallLength)
        key = (id(tab.grid), tab.zero, tab.start, self.profile_z, pu.label, hu.label, tab.p_sat,
               tab.model.ambient_pressure, tab.x_label)
        if key == self.key:
            remember_plot(self.capture, self.plot, "profiles")
            return
        self.key = key
        profile = make_profile(tab.grid, tab.config, tab.zero, tab.start, self.profile_z)
        p, h = scaled(profile.p, pu), scaled(profile.h, hu)
        dpg.configure_item(self.x_axis, label=tab.x_label)
        dpg.configure_item(self.y_axis, label=f"Pressure [{pu.label}]")
        dpg.configure_item(self.y2_axis, label=f"Film thickness [{hu.label}]")
        dpg.set_axis_limits(self.x_axis, tab.start, tab.start + 360.0)
        data = has_points(profile.angle, p)
        if data != self.has_data:
            self.has_data = data
            for axis in (self.y_axis, self.y2_axis):
                if data:
                    dpg.set_axis_limits_auto(axis)
                    dpg.configure_item(axis, auto_fit=True, no_tick_labels=False)
                else:
                    dpg.configure_item(axis, auto_fit=False, no_tick_labels=True)
                    dpg.set_axis_limits(axis, 0.0, 1.0)
        dpg.set_value(self.pressure, [finite_or_nan(profile.angle[:len(p)]), finite_or_nan(p)])
        dpg.set_value(self.ambient, [[to_display(pu, tab.model.ambient_pressure)]])
        dpg.configure_item(self.saturation, show=tab.p_sat > 0.0)
        if tab.p_sat > 0.0:
            dpg.set_value(self.saturation, [[to_display(pu, tab.p_sat)]])
        dpg.set_value(self.film, [finite_or_nan(profile.angle[:len(h)]), finite_or_nan(h)])
        remember_plot(self.capture, self.plot, "profiles")


# ===========================================================================
# Transient time history
# ===========================================================================

class TransientTab:
    """Time history of motion.csv with a cursor on the step shown, and a player
    that steps the field maps through the saved outputs."""

    _ROWS = 5

    def __init__(self, parent, state: TransientUi, capture: PlotCapture):
        self.state = state
        self.capture = capture
        self.root = dpg.add_group(parent=parent)
        bar = dpg.add_group(horizontal=True, parent=self.root)
        dpg.add_button(label="Reload", small=True, parent=bar, callback=self._on_reload)
        self.x_combo = dpg.add_combo(["Time", "Crank angle"], label="x axis", default_value="Time",
                                     width=int(font_size() * 9.0), parent=bar, callback=self._on_x_axis)
        ui_widgets.item_tooltip(self.x_combo, "Plot against time or against the shaft angle turned since the start.")
        self.play = dpg.add_button(label="Play", small=True, parent=bar, callback=self._on_play)
        ui_widgets.item_tooltip(self.play, "Step the field maps through the saved outputs (about 5 per second).")
        self.message = add_note("", parent=self.root, show=False)
        self.subplots = dpg.add_subplots(self._ROWS, 1, parent=self.root, width=-1, height=400, link_all_x=True,
                                         no_title=True, show=False)
        self.axes: list[PlotAxes] = []
        self.lines: list[int | str] = []
        self.drag_lines: list[int | str] = []
        for k in range(self._ROWS):
            axes = PlotAxes(self.subplots, x_ticks=k == self._ROWS - 1, no_title=True)
            line = dpg.add_line_series([], [], parent=axes.y_axis)
            dpg.bind_item_theme(line, series_theme(dpg.mvLineSeries, theme.ACCENT, 1.5))
            drag = dpg.add_drag_line(parent=axes.plot, default_value=0.0, color=rgba(theme.HIGHLIGHT),
                                     thickness=1.5, no_fit=True, vertical=True, callback=self._on_drag)
            self.axes.append(axes)
            self.lines.append(line)
            self.drag_lines.append(drag)
        self.dragged = False
        self.data_key: tuple | None = None

    def _on_reload(self, sender=None, app_data=None, user_data=None) -> None:
        self.state.motion.path = None

    def _on_x_axis(self, sender=None, value=None, user_data=None) -> None:
        self.state.x_axis = 1 if value == "Crank angle" else 0
        self.data_key = None

    def _on_play(self, sender=None, app_data=None, user_data=None) -> None:
        self.state.playing = not self.state.playing
        self.state.last_tick = time.monotonic()

    def _on_drag(self, sender=None, app_data=None, user_data=None) -> None:
        self.state.cursor = float(dpg.get_value(sender))
        self.dragged = True

    def update(self, tab: TabContext, motion_csv, steps: list, shown_step: int, loader_busy: bool) -> int:
        """Returns the step to show (index into `steps`, -1 = latest) when the cursor
        was dragged or the player advanced; -2 when nothing changed."""
        state = self.state
        result = -2
        last_step = len(steps) - 1
        ensure_motion(state.motion, motion_csv)
        dpg.configure_item(self.play, label="Pause" if state.playing else "Play")
        if state.playing and len(steps) > 1 and not loader_busy and time.monotonic() - state.last_tick >= 0.2:
            state.last_tick = time.monotonic()
            result = (shown_step + 1) % len(steps)
            if result == last_step:
                result = -1
        table = state.motion.table
        t = table.column("time_s")
        if state.motion.loading:
            self._message("Reading motion.csv...")
            return result
        if not t:
            self._message("No time history: " + (state.motion.error or "motion.csv is empty"))
            return result
        dpg.configure_item(self.message, show=False)
        font = font_size()
        dpg.configure_item(self.subplots, show=True, height=int(max(font * 30.0, free_region(self.subplots)[1])))

        factor = abs(tab.model.speed) * 180.0 / math.pi if state.x_axis == 1 else 1.0
        units = tab.units
        hu = unit_of(units, kUnitFilm, UnitFamily.SmallLength)
        tu = unit_of(units, kUnitTorque, UnitFamily.Torque)
        key = (id(table), table.rows(), state.x_axis, factor, hu.label, tu.label)
        if key != self.data_key:
            self.data_key = key
            x = [v * factor for v in t]
            column = table.column
            h = scaled(column("h_min_m"), hu) if column("h_min_m") else []
            torque = scaled(column("friction_torque_Nm"), tu) if column("friction_torque_Nm") else []
            cavitated = [v * 100.0 for v in column("cavitated_fraction")] if column("cavitated_fraction") else []
            lx, ly = column("load_x_N"), column("load_y_N")
            load = [math.hypot(a, b) for a, b in zip(lx, ly)] if lx and ly else []
            ecc = list(column("eccentricity_ratio") or [])
            series = [(f"h_min [{hu.label}]", h), ("Ecc. ratio", ecc), (f"Torque [{tu.label}]", torque),
                      ("Cav. area [%]", cavitated), ("Load [N]", load)]
            for k, (label, y) in enumerate(series):
                axes = self.axes[k]
                dpg.configure_item(axes.y_axis, label=label)
                if k == self._ROWS - 1:
                    dpg.configure_item(axes.x_axis, label="Crank angle [deg]" if state.x_axis == 1 else "Time [s]")
                data = has_points(x, y)
                axes.set_has_data(data)
                n = min(len(x), len(y))
                dpg.set_value(self.lines[k], [finite_or_nan(x[:n]), finite_or_nan(y[:n])] if data else [[], []])
                dpg.configure_item(self.drag_lines[k], show=data)

        if steps and not self.dragged:
            state.cursor = steps[max(shown_step, 0)].time * factor
        for drag in self.drag_lines:
            if dpg.get_value(drag) != state.cursor:
                dpg.set_value(drag, state.cursor)
        remember_plot(self.capture, self.subplots, "time_history")
        if self.dragged and steps:
            self.dragged = False
            t_cursor = state.cursor / factor if factor else state.cursor
            best = min(range(len(steps)), key=lambda i: abs(steps[i].time - t_cursor))
            result = -1 if best == last_step else best
            state.playing = False
        self.dragged = False
        return result

    def _message(self, text: str) -> None:
        _set_text(self.message, text)
        dpg.configure_item(self.message, show=True)
        dpg.configure_item(self.subplots, show=False)


# ===========================================================================
# Gas on / gas off comparison
# ===========================================================================

_COMPARISON_ROWS = (
    # name, KeyResults field, family, unit id (None: plain number x factor), factor, format
    ("Minimum film thickness", "h_min", UnitFamily.SmallLength, kUnitFilm, 1.0, None),
    ("Eccentricity ratio", "eccentricity_ratio", UnitFamily.Fixed, None, 1.0, "%.3f"),
    ("Attitude angle [deg]", "attitude_deg", UnitFamily.Fixed, None, 1.0, "%.1f"),
    ("Friction torque", "friction_torque", UnitFamily.Torque, kUnitTorque, 1.0, None),
    ("Friction power loss", "friction_power", UnitFamily.Power, kUnitPower, 1.0, None),
    ("Peak pressure", "p_max", UnitFamily.Pressure, kUnitPressure, 1.0, None),
    ("Lowest film pressure", "p_min", UnitFamily.Pressure, kUnitPressure, 1.0, None),
    ("Cavitated area (void fraction > 0) [%]", "cavitated_fraction", UnitFamily.Fixed, None, 100.0, "%.1f"),
    ("Shear share of film force [%]", "shear_share", UnitFamily.Fixed, None, 100.0, "%.1f"),
)


class ComparisonTab:
    """Gas on vs gas off: key-result table and the mid-plane pressure of both runs."""

    def __init__(self, parent, capture: PlotCapture):
        self.capture = capture
        self.root = dpg.add_group(parent=parent)
        self.table = dpg.add_table(parent=self.root, header_row=True, row_background=True, borders_innerH=True,
                                   borders_outerH=True, borders_innerV=True, borders_outerV=True,
                                   policy=dpg.mvTable_SizingStretchProp)
        for label, weight in (("Quantity", 0.4), ("Gas on (GC+VC)", 0.22), ("Gas off (VC only)", 0.22),
                              ("Difference [%]", 0.16)):
            dpg.add_table_column(label=label, width_stretch=True, init_width_or_weight=weight, parent=self.table)
        self.cells: list[list[int | str]] = []
        for row in _COMPARISON_ROWS:
            with dpg.table_row(parent=self.table):
                dpg.add_text(row[0], wrap=0)
                self.cells.append([dpg.add_text("-"), dpg.add_text("-"), dpg.add_text("-")])
        add_note("Difference: (gas on - gas off) / gas off.", parent=self.root)
        self.fbns_note = add_note(
            "Pressure-plateau model: in the cavity only the liquid (fraction theta) carries shear; the bubble "
            "carries none and gas is not tracked. Gas on and gas off differ only in the cavity pressure (p_sat "
            "or the oil vapour pressure).", parent=self.root, show=False)
        self.plot = dpg.add_plot(parent=self.root, width=-1, height=240)
        dpg.add_plot_legend(parent=self.plot, location=dpg.mvPlot_Location_NorthWest)
        self.x_axis = dpg.add_plot_axis(dpg.mvXAxis, label="", parent=self.plot)
        self.y_axis = dpg.add_plot_axis(dpg.mvYAxis, label="", parent=self.plot)
        self.lines = []
        for k, (label, colour) in enumerate(((kGasOnLabel, theme.MODEL_GC_VC), (kGasOffLabel, theme.MODEL_VC))):
            line = dpg.add_line_series([], [], label=label, parent=self.y_axis, show=False)
            dpg.bind_item_theme(line, series_theme(dpg.mvLineSeries, colour, 2.0))
            self.lines.append(line)
        self.saturation = dpg.add_inf_line_series([0.0], label="Saturation pressure", horizontal=True,
                                                  parent=self.y_axis, show=False)
        dpg.bind_item_theme(self.saturation, series_theme(dpg.mvInfLineSeries, theme.HIGHLIGHT, 1.0))
        self.errors = add_note("", parent=self.root, show=False)
        self.key: tuple | None = None

    def update(self, on: ComparisonSide, off: ComparisonSide, tab: TabContext, angle_zero) -> None:
        """Collects the two runs (read off the UI thread) and fills the table and the plot."""
        units = tab.units
        sides = (on, off)
        for side in sides:
            if side.record is not None and side.run is not None:
                ensure_compare(side.run, side.record.job.output_dir, side.record.job.config)

        def result_of(side: ComparisonSide) -> KeyResults | None:
            if side.record is None or side.run is None:
                return None
            if side.record.results_ready:
                return side.record.results
            return side.run.result.results if side.run.result.grid is not None else None

        a, b = result_of(on), result_of(off)
        for cells, (name, attribute, family, unit_id, factor, fmt) in zip(self.cells, _COMPARISON_ROWS):
            va = getattr(a, attribute) if a else NAN
            vb = getattr(b, attribute) if b else NAN
            for item, v in zip(cells[:2], (va, vb)):
                _set_text(item, value_text(v, family, units, unit_id) if unit_id else plain_text(v * factor, fmt))
            _set_text(cells[2], plain_text(percent_difference(vb, va), "%+.1f"))
        fbns_on = on.record is not None and result_form(on.record.job.config) == ResultForm.Fbns
        dpg.configure_item(self.fbns_note, show=fbns_on)

        pu = unit_of(units, kUnitPressure, UnitFamily.Pressure)
        dpg.configure_item(self.plot, height=int(max(240.0, free_region(self.plot)[1] - font_size() - 6.0)))
        grids = tuple(id(s.run.result.grid) if s.run is not None and s.run.result.grid is not None else None
                      for s in sides)
        sat = on.record.job.saturation_pressure if on.record is not None else tab.p_sat
        key = (grids, angle_zero, tab.start, pu.label, sat, tab.x_label)
        if key != self.key:
            self.key = key
            any_run = any(g is not None for g in grids)
            dpg.configure_item(self.x_axis, label=tab.x_label)
            dpg.configure_item(self.y_axis, label=f"Mid-plane pressure [{pu.label}]")
            dpg.set_axis_limits(self.x_axis, tab.start, tab.start + 360.0)
            if any_run:
                dpg.set_axis_limits_auto(self.y_axis)
                dpg.configure_item(self.y_axis, auto_fit=True, no_tick_labels=False)
            else:
                dpg.configure_item(self.y_axis, auto_fit=False, no_tick_labels=True)
                dpg.set_axis_limits(self.y_axis, 0.0, 1.0)
            for k, side in enumerate(sides):
                if side.record is None or side.run is None or side.run.result.grid is None:
                    dpg.configure_item(self.lines[k], show=False)
                    continue
                c = side.run.result
                run_zero = zero_position(angle_zero, side.record.job.model.feed.angle_deg, c.results)
                profile = make_profile(c.grid, side.record.job.config, run_zero, tab.start, 0.5)
                p = scaled(profile.p, pu)
                dpg.set_value(self.lines[k], [finite_or_nan(profile.angle[:len(p)]), finite_or_nan(p)])
                dpg.configure_item(self.lines[k], show=bool(p))
            dpg.configure_item(self.saturation, show=sat > 0.0)
            if sat > 0.0:
                dpg.set_value(self.saturation, [[to_display(pu, sat)]])
        remember_plot(self.capture, self.plot, "comparison_profiles")

        errors = []
        for label, side in ((kGasOnLabel, on), (kGasOffLabel, off)):
            if side.record is not None and side.run is not None and not side.run.loading and side.run.result.error:
                errors.append(f"{label}: {side.run.result.error}")
        _set_text(self.errors, "\n".join(errors))
        dpg.configure_item(self.errors, show=bool(errors))
