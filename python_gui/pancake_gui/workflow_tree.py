"""Workflow window and the "Case setup" window (port of src/gui/workflow_tree.cpp).

Workflow: run bar, the seven workflow nodes with their status lights, and the
instant estimates (with the gas-release onset chart). Case setup: heading,
Advanced toggle, the node's reasons, then the panel of the selected node.
"""

from __future__ import annotations

import math

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui
from .case_model import AnalysisType
from .case_status import Light, Node, node_name
from .estimates import OnsetVerdict, format_run_time, machine_logical_cores, machine_physical_cores, onset_verdict_text
from .units import UnitFamily

NODES = list(Node)


def shown(value: float) -> bool:
    """True when the value can be shown (finite)."""
    return value is not None and math.isfinite(value)


def number_text(value: float, fmt: str = "%.3g") -> str:
    """Number or "-" when not finite."""
    return ui.cformat(fmt, value) if shown(value) else "-"


def verdict_color(verdict: OnsetVerdict) -> theme.Color:
    """Colour of the onset verdict (design risk: gas release expected is red)."""
    return {OnsetVerdict.Expected: theme.RISK_HIGH, OnsetVerdict.Borderline: theme.RISK_MEDIUM,
            OnsetVerdict.NotExpected: theme.RISK_LOW}.get(verdict, theme.MUTED)


def duration_text(seconds: float) -> str:
    """"40 s", "25 min" or "3.1 h"."""
    if seconds < 90.0:
        return "%.0f s" % seconds
    if seconds < 5400.0:
        return "%.0f min" % (seconds / 60.0)
    return "%.1f h" % (seconds / 3600.0)


def joined_reasons(status) -> str:
    """All reasons of a node, one per line, for the tree tooltip."""
    return "\n".join(status.reasons)


def first_problem(app) -> str:
    """"Node: reason" of the first yellow or red setup node, or ""."""
    for node in NODES[:Node.Results.value]:
        status = app.status[node.value]
        if status.light in (Light.Red, Light.Yellow):
            return node_name(node) + ": " + (status.reasons[0] if status.reasons else "needs attention.")
    return ""


# ===========================================================================
# Workflow window
# ===========================================================================

class EstimateRow:
    """One row of the estimates table: label (with tooltip) | value; both wrap in their column."""

    def __init__(self, table, label: str, help_text: str):
        with dpg.table_row(parent=table):
            self.label = ui.text(dpg.last_container(), label, wrap=True)
            self.value = ui.text(dpg.last_container(), "-", wrap=True)
        ui.item_tooltip(self.label, help_text)
        ui.item_tooltip(self.value, help_text)

    def set(self, value: str) -> None:
        """New value text."""
        ui.set_text(self.value, value)


class WorkflowWindow:
    """Window "Workflow": run bar, the workflow nodes with their lights, estimates."""

    def __init__(self, app, parent):
        self.app = app
        self.window = parent
        font = ui.font_size()
        scale = theme.dpi_scale()

        # Run bar
        self.run_bar = dpg.add_group(parent=parent, horizontal=True)
        self.run_button = dpg.add_button(label="Run (F5)", parent=self.run_bar, callback=lambda: app.start_run())
        dpg.bind_item_theme(self.run_button, theme.run_button_theme())
        self.run_tooltip = ui.item_tooltip(self.run_button, "")
        self.cancel_button = dpg.add_button(label="Cancel", parent=self.run_bar, callback=lambda: app.cancel_all())
        ui.item_tooltip(self.cancel_button, "Stop the running case and drop any queued runs.")

        # CPU cores: on the same line when label and input fit, else on the next line.
        frame_h = ui.frame_height()
        self.cores_input_w = ui.text_width("000") + 16.0 * scale + 2.0 * (frame_h + 6.0 * scale)
        self.cores_line = dpg.add_group(parent=parent, horizontal=True)
        self.cores_group = dpg.add_group(parent=self.cores_line, horizontal=True)
        _, self.cores_label = ui.aligned_text(self.cores_group, "CPU cores", wrap=False)
        self.cores_input = dpg.add_input_int(parent=self.cores_group, width=int(self.cores_input_w), step=1,
                                             step_fast=4, default_value=max(1, app.case.cores),
                                             callback=self._cores_edited)
        help_text = ("Number of processes the solver runs on. More cores = faster; above 1 the solver "
                     "needs Microsoft MPI (mpiexec) installed.")
        if machine_physical_cores() > 0:
            help_text += (" This computer has %d physical cores (%d threads); processes beyond the physical "
                          "cores add little speed." % (machine_physical_cores(), machine_logical_cores()))
        ui.item_tooltip(self.cores_label, help_text)
        ui.item_tooltip(self.cores_input, help_text)
        self.cores_inline = None

        # Workflow tree
        ui.section(parent, "Workflow")
        self.dots: dict[Node, ui.StatusDot] = {}
        self.selectables: dict[Node, int] = {}
        self.tips: dict[Node, ui.Tooltip] = {}
        # A selectable next to a drawlist adds 3 px to the line: tighter spacing keeps the C++ pitch.
        row_theme = theme.style_theme("tree_row", [(dpg.mvStyleVar_ItemSpacing, (8.0 * scale, 4.0 * scale))])
        for node in NODES:
            with dpg.group(parent=parent, horizontal=True, horizontal_spacing=int(8 * scale)) as row:
                dpg.bind_item_theme(row, row_theme)
                self.dots[node] = ui.status_dot(dpg.last_container(), app.status[node.value].light)
                self.selectables[node] = dpg.add_selectable(label=node_name(node), user_data=node,
                                                            callback=self._node_clicked)
                self.tips[node] = ui.item_tooltip(self.selectables[node], "")

        # Estimates box
        ui.section(parent, "Estimates (before the run)")
        table = dpg.add_table(parent=parent, header_row=False, policy=dpg.mvTable_SizingStretchProp)
        dpg.add_table_column(parent=table, init_width_or_weight=0.56, width_stretch=True)
        dpg.add_table_column(parent=table, init_width_or_weight=0.44, width_stretch=True)
        self.rows = {
            "specific_load": EstimateRow(table, "Specific load P", "Load per projected area, P = W / (L D)."),
            "sommerfeld": EstimateRow(table, "Sommerfeld number S",
                                      "Bearing duty parameter S = mu N L D (R/c)^2 / W, N in rev/s, mu at ambient "
                                      "temperature and the content used."),
            "content": EstimateRow(table, "Refrigerant content",
                                   "Refrigerant content used by the case (saturated or given)."),
            "p_sat": EstimateRow(table, "Saturation pressure p_sat",
                                 "Pressure below which dissolved refrigerant comes out of solution, at the "
                                 "content used and the ambient temperature."),
            "margin": EstimateRow(table, "Pressure margin", "Ambient minus saturation pressure, p_amb - p_sat."),
            "margin_ratio": EstimateRow(table, "Margin / P",
                                        "Pressure margin per specific load, (p_amb - p_sat) / P."),
            "phi": EstimateRow(table, "Onset curve Phi(S)",
                               "Pressure drop ratio Phi = (p_amb - p_min) / P of gas-free runs at this S. "
                               "Gas release starts when margin / P falls below Phi(S)."),
        }
        self.verdict = ui.text(parent, "")
        ui.item_tooltip(self.verdict,
                        "From the onset chart of the tester bearing (L/D = 0.93, axial groove). For other "
                        "bearings it is an estimate; the run gives the direct check (film p_min vs p_sat). "
                        "Gas release is a design risk.")
        self.note = ui.text(parent, "", color=theme.MUTED, wrap=True)
        self.range_note = ui.text(parent, "The ambient state is outside the fluid table; values are clamped.",
                                  color=theme.RISK_MEDIUM, wrap=True)
        self.run_time = ui.text(parent, "", color=theme.MUTED, wrap=True)
        self.run_time_tip = ui.item_tooltip(self.run_time, "")

        # Tall enough for both axes and their titles; grows into free space below.
        dpg.add_spacer(parent=parent, height=int(4 * scale))
        chart_label = ui.text(parent, "Gas-release onset chart")
        ui.item_tooltip(chart_label, "Pressure margin per specific load against the Sommerfeld number. Below the "
                                     "curve the tester bearing released gas.")
        self.chart = None
        self.chart_height = int(15.0 * font)
        try:
            from .onset_plot import OnsetChart  # run/results port
            self.chart = OnsetChart(parent, width=-1, height=self.chart_height, compact=True)
        except Exception as error:  # noqa: BLE001 - the window works without the chart
            ui.text(parent, "Onset chart not available (%s)." % error, color=theme.MUTED, wrap=True)

    # Callbacks -------------------------------------------------------------

    def _cores_edited(self, sender, value, user_data=None) -> None:
        cores = max(1, min(64, int(value)))
        if cores != dpg.get_value(sender):
            dpg.set_value(sender, cores)
        if cores != self.app.case.cores:
            self.app.case.cores = cores
            self.app.mark_changed()

    def _node_clicked(self, sender, value, node: Node) -> None:
        self.app.selected_node = node
        if node == Node.Results:
            from .gui_app import RESULTS_WINDOW
            self.app.focus_window(RESULTS_WINDOW)
        self.app.request_refresh()

    # Refresh -----------------------------------------------------------------

    def refresh(self) -> None:
        """Lights, run bar state and estimates from the app state."""
        app = self.app
        running = app.solver_running()
        can_run = app.ready_to_run() and not running
        run_reason = first_problem(app)
        if running:
            run_reason = "A run is in progress."
        if not run_reason:
            run_reason = "Run the case (F5). The case is saved first."
        ui.enable(self.run_button, can_run)
        self.run_tooltip.set(run_reason)
        ui.enable(self.cancel_button, running)
        ui.set_value_quiet(self.cores_input, max(1, app.case.cores))

        for node in NODES:
            status = app.status[node.value]
            self.dots[node].set(status.light)
            ui.set_value_quiet(self.selectables[node], app.selected_node == node)
            tip = joined_reasons(status)
            self.tips[node].set(tip if tip else ("Complete." if status.light == Light.Green else ""))
        self.refresh_estimates()

    def refresh_estimates(self) -> None:
        """Instant estimates before the run: load, Sommerfeld, saturation, margin, onset verdict."""
        app = self.app
        e = app.estimates
        units = app.units()
        have_load = e.specific_load > 0.0 and shown(e.specific_load)
        have_fluid = app.pair() is not None
        self.rows["specific_load"].set(
            ui.format_value(e.specific_load, UnitFamily.Pressure, units, "est.specific_load") if have_load else "-")
        self.rows["sommerfeld"].set(number_text(e.sommerfeld) if have_load and e.sommerfeld > 0.0 else "-")
        self.rows["content"].set(
            ui.format_value(e.content, UnitFamily.Content, units, "fluid.content") if have_fluid else "-")
        self.rows["p_sat"].set(
            ui.format_value(e.saturation_pressure, UnitFamily.Pressure, units, "est.p_sat") if have_fluid else "-")
        self.rows["margin"].set(
            ui.format_value(e.pressure_margin, UnitFamily.Pressure, units, "est.margin") if have_fluid else "-")
        self.rows["margin_ratio"].set(number_text(e.margin_ratio) if have_fluid and have_load else "-")
        self.rows["phi"].set(number_text(e.onset_phi) if e.onset_phi > 0.0 else "-")

        ui.set_text(self.verdict, onset_verdict_text(e.verdict), verdict_color(e.verdict))
        ui.set_text(self.note, e.note)
        ui.show(self.note, bool(e.note))
        ui.show(self.range_note, not e.fluid_in_range)
        run_time = e.run_time
        if run_time.typical_s > 0.0 and shown(run_time.typical_s):
            text = "Run time: " + format_run_time(run_time)
            if app.case.analysis == AnalysisType.Transient and run_time.per_revolution_s > 0.0:
                text += "; " + duration_text(run_time.per_revolution_s) + " per revolution"
            ui.set_text(self.run_time, text)
            self.run_time_tip.set("Scaled from measured runs (%s) by the cell count and the cores. Typical "
                                  "core-time %.2g core-h (wall time x cores)." % (run_time.basis,
                                                                                 run_time.core_hours))
            ui.show(self.run_time, True)
        else:
            ui.show(self.run_time, False)

        if self.chart is not None:
            from .onset_plot import OnsetMarker
            markers = []
            if have_load and have_fluid and e.sommerfeld > 0.0 and shown(e.margin_ratio):
                markers.append(OnsetMarker(label="this case", sommerfeld=e.sommerfeld, margin_ratio=e.margin_ratio,
                                           verdict=e.verdict))
            self.chart.update(markers)

    # Per-frame layout --------------------------------------------------------

    def frame(self) -> None:
        """Places the cores input next to the run buttons when it fits, and sizes the chart."""
        width = dpg.get_item_rect_size(self.window)[0]
        if width <= 0:
            return
        scale = theme.dpi_scale()
        bar_w = dpg.get_item_rect_size(self.run_button)[0] + dpg.get_item_rect_size(self.cancel_button)[0] \
            + 8.0 * scale
        cores_w = ui.text_width("CPU cores") + 8.0 * scale + self.cores_input_w
        inline = 20.0 * scale + bar_w + 8.0 * scale + cores_w <= width - 14.0 * scale
        if inline != self.cores_inline:
            self.cores_inline = inline
            dpg.move_item(self.cores_group, parent=self.run_bar if inline else self.cores_line)
            ui.show(self.cores_line, not inline)
        if self.chart is not None:
            font = ui.font_size()
            avail = ui.height_to_bottom(self.chart.plot)
            height = int(max(15.0 * font, min(24.0 * font, avail)))
            if height != self.chart_height and avail > 0:
                self.chart_height = height
                dpg.configure_item(self.chart.plot, height=height)


# ===========================================================================
# Case setup window
# ===========================================================================

class ResultsSummaryPanel:
    """Case setup panel of the Results node: where the results are, and the key values."""

    def __init__(self, app, parent):
        self.app = app
        self.group = dpg.add_group(parent=parent)
        ui.text(self.group, "Results are shown in the Results window: key results, field maps, polar plot, "
                            "profiles and export.", wrap=True)

        def open_results():
            from .gui_app import RESULTS_WINDOW
            app.focus_window(RESULTS_WINDOW)
        dpg.add_button(label="Open the Results window", parent=self.group, callback=lambda: open_results())
        self.no_run = ui.text(self.group, "No run yet in this session.", color=theme.MUTED)
        self.run_line = ui.text(self.group, "", color=theme.MUTED)
        self.reading = ui.text(self.group, "", color=theme.MUTED)
        self.form_group = dpg.add_group(parent=self.group)
        form = ui.Form(self.form_group)
        self.values = {
            "h_min": form.value("Minimum film thickness h_min", "Smallest gap.", lambda: ""),
            "eps": form.value("Eccentricity ratio", "Shaft centre offset per clearance, e / c.", lambda: ""),
            "torque": form.value("Friction torque", "Viscous torque on the shaft.", lambda: ""),
            "power": form.value("Friction power loss", "Torque times angular speed.", lambda: ""),
            "p_max": form.value("Peak pressure", "Highest film pressure.", lambda: ""),
            "cavitated": form.value("Cavitated area (void fraction > 0)",
                                    "Share of the film area where the gap is not filled by liquid.", lambda: ""),
            "lambda": form.value("Film thickness ratio Lambda", "h_min / combined roughness.", lambda: ""),
        }
        self.converged = ui.text(self.form_group, "")

    def refresh(self) -> None:
        """Key results of the run shown in Results."""
        app = self.app
        index = app.shown_record
        has_record = 0 <= index < len(app.records)
        ui.show(self.no_run, not has_record)
        ui.show(self.run_line, has_record)
        if not has_record:
            ui.show(self.reading, False)
            ui.show(self.form_group, False)
            return
        record = app.records[index]
        ui.set_text(self.run_line, 'Run "%s" started %s, %.0f s' % (record.job.label, record.started_at,
                                                                    record.duration_s))
        ui.show(self.reading, not record.results_ready)
        ui.show(self.form_group, record.results_ready)
        if not record.results_ready:
            ui.set_text(self.reading, record.results_error or "Reading results...")
            return
        r = record.results
        units = app.units()

        def value(si, family, field_id):
            return ui.format_value(si, family, units, field_id) if shown(si) else "-"
        texts = {
            "h_min": value(r.h_min, UnitFamily.SmallLength, "res.h_min"),
            "eps": number_text(r.eccentricity_ratio, "%.3f"),
            "torque": value(r.friction_torque, UnitFamily.Torque, "res.torque"),
            "power": value(r.friction_power, UnitFamily.Power, "res.power"),
            "p_max": value(r.p_max, UnitFamily.Pressure, "res.p_max"),
            "cavitated": number_text(100.0 * r.cavitated_fraction, "%.1f %%") if shown(r.cavitated_fraction) else "-",
            "lambda": number_text(r.lambda_, "%.2f"),
        }
        for key, row in self.values.items():
            ui.set_text(row.value_item, texts[key])
        ui.set_text(self.converged, "Converged." if record.converged else "Not converged: results are not reliable.",
                    theme.RISK_LOW if record.converged else theme.RISK_HIGH)


class CaseSetupWindow:
    """Window "Case setup": heading, Advanced toggle, node reasons, then the node's panel."""

    def __init__(self, app, parent):
        from .panel_boundaries import BoundariesPanel
        from .panel_fluid import FluidPanel
        from .panel_geometry import GeometryPanel
        from .panel_mesh import MeshPanel
        from .panel_operating import OperatingPanel
        from .panel_solution import SolutionPanel

        self.app = app
        self.window = parent
        scale = theme.dpi_scale()
        advanced_w = ui.frame_height() + 6.0 * scale + ui.text_width("Advanced")
        header = dpg.add_table(parent=parent, header_row=False, policy=dpg.mvTable_SizingStretchProp)
        dpg.add_table_column(parent=header, width_stretch=True)
        dpg.add_table_column(parent=header, width_fixed=True, init_width_or_weight=advanced_w)
        dpg.bind_item_theme(header, theme.style_theme("header_table",
                                                      [(dpg.mvStyleVar_CellPadding, (6.0 * scale, 0.0))]))
        with dpg.table_row(parent=header):
            _, self.heading = ui.aligned_text(dpg.last_container(), "", wrap=False)
            if theme.heading_font() is not None:
                dpg.bind_item_font(self.heading, theme.heading_font())
            self.advanced = dpg.add_checkbox(label="Advanced", callback=self._advanced_toggled)
        ui.item_tooltip(self.advanced,
                        "Show tolerances, exact mesh sizes, tilt and the settings chosen automatically.")
        self.reasons = ui.text(parent, "", wrap=True)
        dpg.add_separator(parent=parent)

        self.panel_groups: dict[Node, int] = {}
        self.panels = {}
        classes = {Node.Geometry: GeometryPanel, Node.Fluid: FluidPanel, Node.Operating: OperatingPanel,
                   Node.Boundaries: BoundariesPanel, Node.Mesh: MeshPanel, Node.Solution: SolutionPanel,
                   Node.Results: ResultsSummaryPanel}
        for node, panel_class in classes.items():
            group = dpg.add_group(parent=parent, show=False)
            self.panel_groups[node] = group
            self.panels[node] = panel_class(app, group)
        self.shown_node = None

    def _advanced_toggled(self, sender, value, user_data=None) -> None:
        self.app.advanced[self.app.selected_node.value] = bool(value)
        self.app.request_refresh()

    def refresh(self) -> None:
        """Heading, reasons and the selected node's panel."""
        app = self.app
        node = app.selected_node
        ui.set_text(self.heading, node_name(node))
        ui.show(self.advanced, node != Node.Results)
        ui.set_value_quiet(self.advanced, app.advanced[node.value])
        status = app.status[node.value]
        if status.light not in (Light.Green, Light.Idle) and status.reasons:
            ui.set_text(self.reasons, "\n".join(status.reasons), ui.light_color(status.light))
            ui.show(self.reasons, True)
        else:
            ui.show(self.reasons, False)
        if self.shown_node != node:
            for other, group in self.panel_groups.items():
                ui.show(group, other == node)
            self.shown_node = node
        self.panels[node].refresh()

    def frame(self) -> None:
        """Per-frame layout of the shown panel (radio rows that wrap, pop-ups)."""
        panel = self.panels.get(self.app.selected_node)
        frame = getattr(panel, "frame", None)
        if frame:
            frame()

    def value_column_width(self) -> float:
        """Width of a form's value column (55 % of the window content), for wrapping radio rows."""
        width = dpg.get_item_rect_size(self.window)[0]
        scale = theme.dpi_scale()
        content = width - 2 * 10.0 * scale - 14.0 * scale  # padding and the scrollbar
        return max(0.0, content * 0.55 - 6.0 * scale)
