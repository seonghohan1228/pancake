"""Gaseous-cavitation onset chart (deck p43) as an ImPlot widget
(port of src/gui/onset_plot.hpp/.cpp).

The pressure drop ratio Phi(S) of the gas-free runs on log axes, the
gas-release region below the curve shaded in the high-risk colour, and case
points coloured by their verdict (red = gas release expected, yellow =
borderline, green = not expected). Used by the estimates box, the batch window
and the report.

Retained mode: `OnsetChart(parent, ...)` builds the plot once; `update(markers)`
redraws the case points and labels when they change. `onset_chart(...)` keeps
the C++ call shape for callers that create the chart in the current container.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import dearpygui.dearpygui as dpg

from . import theme
from .estimates import OnsetVerdict, onset_verdict_text, tester_onset_curve
from .results_tabs import PlotArea, font_size, rgba, series_theme, text_width


@dataclass
class OnsetMarker:
    """One case point on the chart."""

    label: str = ""
    sommerfeld: float = 0.0
    margin_ratio: float = 0.0  # (p_amb - p_sat) / P
    verdict: OnsetVerdict = OnsetVerdict.Unknown


def verdict_color(verdict: OnsetVerdict):
    """Design-risk colour of a verdict (theme colour, 0..1)."""
    if verdict == OnsetVerdict.Expected:
        return theme.RISK_HIGH
    if verdict == OnsetVerdict.Borderline:
        return theme.RISK_MEDIUM
    if verdict == OnsetVerdict.NotExpected:
        return theme.RISK_LOW
    return theme.MUTED


def _free_rect(rect, taken) -> bool:
    """True when `rect` (x0, y0, x1, y1) overlaps none of `taken`."""
    for other in taken:
        if rect[0] < other[2] and rect[2] > other[0] and rect[1] < other[3] and rect[3] > other[1]:
            return False
    return True


_VERDICTS = (OnsetVerdict.Expected, OnsetVerdict.Borderline, OnsetVerdict.NotExpected, OnsetVerdict.Unknown)


class OnsetChart:
    """The onset chart in a region of `width` x `height` pixels (-1 = available width).

    `compact` hides the legend and shortens the y-axis title (mini chart in the
    estimates box). Call `update(markers)` whenever the case points may have
    changed; it does nothing when they did not.
    """

    def __init__(self, parent, width: int = -1, height: int = 300, compact: bool = False):
        self.compact = compact
        self.curve = tester_onset_curve()
        # A plot takes no tooltip; the group around it does (ImPlot::IsPlotHovered).
        self.group = dpg.add_group(parent=parent)
        self.plot = dpg.add_plot(parent=self.group, width=width, height=height, no_box_select=True, no_menus=True,
                                 no_title=compact)
        if not compact:
            dpg.add_plot_legend(parent=self.plot, location=dpg.mvPlot_Location_NorthEast)
        # The compact chart keeps short axis titles so it still reads on its own.
        self.x_axis = dpg.add_plot_axis(dpg.mvXAxis, label="Sommerfeld number S", parent=self.plot,
                                        scale=dpg.mvPlotScale_Log10)
        self.y_axis = dpg.add_plot_axis(
            dpg.mvYAxis, parent=self.plot, scale=dpg.mvPlotScale_Log10,
            label="Margin / P" if compact else "Pressure margin / specific load, (p_amb - p_sat) / P")

        xs = [p.sommerfeld for p in self.curve.points]
        ys = [p.pressure_drop_ratio for p in self.curve.points]
        self.has_curve = len(xs) >= 2
        if self.has_curve:
            # Below the curve the margin is smaller than the film pressure drop: gas release.
            shade = dpg.add_shade_series(xs, ys, y2=[1e-30] * len(xs), label="Gas release region",
                                         parent=self.y_axis)
            dpg.bind_item_theme(shade, series_theme(dpg.mvShadeSeries, fill=theme.RISK_HIGH, fill_alpha=0.12))
            line = dpg.add_line_series(xs, ys, label="Onset curve Phi(S)", parent=self.y_axis)
            dpg.bind_item_theme(line, series_theme(dpg.mvLineSeries, theme.MUTED, 2.0, marker=dpg.mvPlotMarker_Square,
                                                   marker_size=3.5, marker_weight=1.0))

        # Case points: one scatter per verdict so the legend names the categories;
        # margin <= 0 is drawn as a down triangle at the bottom edge.
        marker_size = 4.5 if compact else 6.0
        self.marker_size = marker_size
        self.scatters: dict[OnsetVerdict, tuple[int | str, int | str]] = {}
        for verdict in _VERDICTS:
            colour = verdict_color(verdict)
            name = onset_verdict_text(verdict)
            above = dpg.add_scatter_series([], [], label=name, parent=self.y_axis, show=False)
            dpg.bind_item_theme(above, series_theme(dpg.mvScatterSeries, colour, marker=dpg.mvPlotMarker_Circle,
                                                    marker_size=marker_size, marker_weight=1.5))
            below = dpg.add_scatter_series([], [], label=name, parent=self.y_axis, show=False)
            dpg.bind_item_theme(below, series_theme(dpg.mvScatterSeries, colour, marker=dpg.mvPlotMarker_Down,
                                                    marker_size=marker_size + 1.0, marker_weight=1.5))
            self.scatters[verdict] = (above, below)
        self.labels: list[int | str] = []  # text points (case labels, region names, caption)

        with dpg.tooltip(self.group):
            wrap = int(font_size() * 28.0)
            dpg.add_text("Gaseous-cavitation onset chart", wrap=wrap)
            source = dpg.add_text(self.curve.source, wrap=wrap)
            dpg.bind_item_theme(source, theme.text_color_theme(theme.MUTED))
            dpg.add_text("Gas release is expected when the case point lies below the curve: the pressure margin is "
                         "smaller than the film pressure drop of a gas-free run. The curve is approximate for other "
                         "bearings; the run gives the direct check (film p_min vs p_sat).", wrap=wrap)
        self.key: tuple | None = None

    def update(self, markers: list[OnsetMarker]) -> None:
        """Places the case points and the text annotations (cheap when nothing changed)."""
        try:
            size = dpg.get_item_rect_size(self.plot)
        except Exception:
            size = None
        frame_w, frame_h = (size[0], size[1]) if size and size[0] > 0 else (300.0, 300.0)
        key = (tuple((m.label, m.sommerfeld, m.margin_ratio, m.verdict) for m in markers), int(frame_w),
               int(frame_h))
        if key == self.key:
            return
        self.key = key

        # Axis window: the chart range, extended to keep every case point visible.
        x_min, x_max, y_min, y_max = 0.01, 10.0, 0.05, 20.0
        for m in markers:
            if math.isfinite(m.sommerfeld) and m.sommerfeld > 0.0:
                x_min, x_max = min(x_min, 0.5 * m.sommerfeld), max(x_max, 2.0 * m.sommerfeld)
            if math.isfinite(m.margin_ratio) and m.margin_ratio > 0.0:
                y_min, y_max = min(y_min, 0.5 * m.margin_ratio), max(y_max, 2.0 * m.margin_ratio)
        dpg.set_axis_limits(self.x_axis, x_min, x_max)
        dpg.set_axis_limits(self.y_axis, y_min, y_max)

        def plottable(m: OnsetMarker) -> bool:
            return math.isfinite(m.sommerfeld) and m.sommerfeld > 0.0 and math.isfinite(m.margin_ratio)

        for verdict, (above, below) in self.scatters.items():
            mx, my, bx, by = [], [], [], []
            for m in markers:
                if m.verdict != verdict or not plottable(m):
                    continue
                if m.margin_ratio > 0.0:
                    mx.append(m.sommerfeld)
                    my.append(m.margin_ratio)
                else:
                    bx.append(m.sommerfeld)
                    by.append(y_min * 1.15)
            dpg.set_value(above, [mx, my])
            dpg.set_value(below, [bx, by])
            dpg.configure_item(above, show=bool(mx))
            dpg.configure_item(below, show=bool(bx))

        # Text annotations in pixel space, placed so that none overlaps another or
        # leaves the plot area: case labels first (they matter most), then the
        # region names, then the caption; a text that finds no free place is left out.
        for item in self.labels:
            dpg.delete_item(item)
        self.labels.clear()
        plot_area = PlotArea.of(frame_w, frame_h, "0.1", x_label=True, y_label=True, title=False)
        lx0, lx1 = math.log10(x_min), math.log10(x_max)
        ly0, ly1 = math.log10(y_min), math.log10(y_max)

        def to_pixels(x: float, y: float) -> tuple[float, float]:
            px = plot_area.left + (math.log10(x) - lx0) / (lx1 - lx0) * plot_area.width
            py = plot_area.bottom - (math.log10(y) - ly0) / (ly1 - ly0) * plot_area.height
            return px, py

        area = (plot_area.left + 2.0, plot_area.top + 2.0, plot_area.right - 2.0, plot_area.bottom - 2.0)
        font = font_size()
        size = self.marker_size
        taken = []
        for m in markers:
            # Markers occupy their own small square so labels do not cover them.
            if not plottable(m):
                continue
            cx, cy = to_pixels(m.sommerfeld, m.margin_ratio if m.margin_ratio > 0.0 else y_min * 1.15)
            taken.append((cx - size, cy - size, cx + size, cy + size))

        def add_label(anchor_x: float, anchor_y: float, top_left: tuple[float, float], text: str, colour) -> None:
            """Text whose top-left corner sits at `top_left` [px], attached to a plot point."""
            ax, ay = to_pixels(anchor_x, anchor_y)
            w = text_width(text)
            offset = (top_left[0] + 0.5 * w - ax, top_left[1] + 0.5 * font - ay)
            item = dpg.add_text_point(anchor_x, anchor_y, label=text, offset=offset, parent=self.y_axis)
            dpg.bind_item_theme(item, _inlay_theme(colour))
            self.labels.append(item)

        if not self.compact or len(markers) <= 3:
            for m in markers:
                if not m.label or not plottable(m):
                    continue
                below = m.margin_ratio <= 0.0
                y = y_min * 1.15 if below else m.margin_ratio
                cx, cy = to_pixels(m.sommerfeld, y)
                text = m.label + (" (margin <= 0)" if below else "")
                if text_width(text) > (area[2] - area[0]) - 4.0:
                    text = m.label
                w, h = text_width(text), font
                # Above-right, above-left, then further up (stacked), right and left.
                gap = size + 2.0
                candidates = []
                for level in range(4):
                    top = cy - gap - h - level * h
                    candidates.append((cx + gap, top))
                    candidates.append((cx - gap - w, top))
                for px, py in candidates:
                    px = min(max(px, area[0]), max(area[0], area[2] - w))
                    py = min(max(py, area[1]), max(area[1], area[3] - h))
                    rect = (px, py, px + w, py + h)
                    if not _free_rect(rect, taken):
                        continue
                    taken.append(rect)
                    add_label(m.sommerfeld, y, (px, py), text, verdict_color(m.verdict))
                    break
        if self.has_curve:
            for text, s, factor in (("gas release", 0.1, 0.3), ("no gas release", 1.0, 4.0)):
                phi = self.curve.phi(s)
                if not math.isfinite(phi):
                    continue
                w, h = text_width(text), font
                cx, cy = to_pixels(s, phi * factor)
                px = min(max(cx - 0.5 * w, area[0]), max(area[0], area[2] - w))
                py = min(max(cy - 0.5 * h, area[1]), max(area[1], area[3] - h))
                rect = (px, py, px + w, py + h)
                if not _free_rect(rect, taken):
                    continue
                taken.append(rect)
                add_label(s, phi * factor, (px, py), text, theme.MUTED)
        if not self.compact:
            caption = "approximate for other bearings"
            w, h = text_width(caption), font
            px, py = area[2] - w - 4.0, area[3] - h - 2.0
            rect = (px, py, px + w, py + h)
            if px > area[0] and _free_rect(rect, taken):
                # Anchor at the bottom-right corner of the axis window.
                add_label(x_max, y_min, (px, py), caption, theme.MUTED)


_INLAY_THEMES: dict[tuple, int | str] = {}


def _inlay_theme(colour) -> int | str:
    """Theme colouring a text point (ImPlot inlay text)."""
    key = tuple(rgba(colour))
    if key not in _INLAY_THEMES:
        with dpg.theme() as item:
            with dpg.theme_component(dpg.mvAll):
                dpg.add_theme_color(dpg.mvPlotCol_InlayText, rgba(colour), category=dpg.mvThemeCat_Plots)
        _INLAY_THEMES[key] = item
    return _INLAY_THEMES[key]


def onset_chart(id: str, size: tuple[int, int], markers: list[OnsetMarker], compact: bool = False,
                parent=None) -> OnsetChart:
    """Creates the chart (C++ ui::onset_chart) in `parent` or the current container and
    draws `markers`. `size` is (width, height) in pixels, -1 for the available width.
    `id` is kept for the C++ call shape; Dear PyGui items need no id."""
    if parent is None:
        parent = dpg.top_container_stack()
    chart = OnsetChart(parent, width=int(size[0]), height=int(size[1]), compact=compact)
    chart.update(markers)
    return chart
