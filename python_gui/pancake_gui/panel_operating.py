"""Operating conditions panel (port of src/gui/panel_operating.cpp).

Analysis type, speed, ambient state, load (steady value or transient load
table with its plot) and the shaft position mode.
"""

from __future__ import annotations

import math
from pathlib import Path

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui, win_util
from .case_model import AnalysisType, LoadAbscissa, LoadFormat, LoadTableBody, ShaftPosition
from .case_status import Node
from .ui_widgets import CaseField, Option
from .units import UnitFamily


class PlainNumber(ui.FormRow):
    """Form row with a plain double and a fixed unit text (no unit selector)."""

    def __init__(self, form: ui.Form, label: str, help_text: str, get, set, unit: str, on_change,
                 fmt: str = "%.6g", accept=None):
        super().__init__(form, label, help_text)
        self.get, self.set, self.on_change, self.accept = get, set, on_change, accept
        group = dpg.add_group(parent=self.cell, horizontal=True, horizontal_spacing=int(8 * theme.dpi_scale()))
        width = -int(ui.text_width(unit) + 8.0) if unit else -1
        self.input = dpg.add_input_double(parent=group, width=width, format=fmt, step=0, step_fast=0,
                                          default_value=float(get()), callback=self._edited)
        if unit:
            ui.text(group, unit, color=theme.MUTED)

    def _edited(self, sender, value, user_data=None) -> None:
        if self.accept is not None and not self.accept(value):
            return
        self.set(float(value))
        self.on_change()

    def refresh(self) -> None:
        ui.set_value_quiet(self.input, float(self.get()))

    def enable(self, enabled: bool) -> None:
        """Enables or disables the input (BeginDisabled)."""
        ui.enable(self.input, enabled)


class OperatingPanel:
    """Analysis type, speed, ambient state, load; transient load table and plot."""

    def __init__(self, app, parent):
        self.app = app
        units = app.units()
        changed = app.mark_changed
        refresh = app.request_refresh
        form = self.form = ui.Form(parent)

        def number(label, help_text, field_id, path, family, fmt="%.6g"):
            f = CaseField(app, path)
            return form.number(label, help_text, field_id, f.get, f.set, family, units, changed, fmt, refresh)

        analysis = CaseField(app, "analysis")
        self.analysis = form.radio(
            "Analysis type", "Steady: fixed operating point. Transient: load varying in time.",
            [Option(AnalysisType.Steady, "Steady", "Fixed operating point; the shaft finds its load balance."),
             Option(AnalysisType.Transient, "Transient",
                    "Load from a table over the cycle; the shaft moves with the film force.")],
            analysis.get, self._set_analysis, changed)
        self.analysis.radio.wrap = True
        self.analysis.radio.change_only = True
        number("Speed", "Shaft rotational speed. Typical compressor: 3000 to 9000 rpm (50 to 150 Hz). The unit "
                        "selector offers rpm, Hz and rad/s.", "op.speed", "speed", UnitFamily.Speed)
        form.value("", "The same speed in every unit.", lambda: ui.speed_all_units(app.case.speed))
        number("Ambient pressure", "Pressure around the bearing (chamber or shell), absolute. Typical: 5 to 30 bar.",
               "op.ambient_pressure", "ambient_pressure", UnitFamily.Pressure)
        number("Ambient temperature", "Temperature of the surroundings and of the supplied oil. Typical: 40 to 90 "
                                      "degC.", "op.ambient_temperature", "ambient_temperature", UnitFamily.Temperature)

        # Steady
        self.load = number("Load", "Force on the bearing, magnitude W.", "op.load", "load", UnitFamily.Force)
        self.load_direction = number("Load direction",
                                     "Direction of the load acting on the shaft, fixed frame, in the direction "
                                     "of rotation from the x axis; 270 deg = downward.",
                                     "op.load_direction", "load_direction_deg", UnitFamily.Angle)
        position = CaseField(app, "position")
        self.position = form.radio(
            "Shaft position", "How the shaft position is found.",
            [Option(ShaftPosition.LoadBalance, "From load balance",
                    "The shaft moves until the film force carries the load."),
             Option(ShaftPosition.Fixed, "Fixed (no load balance)",
                    "The shaft stays at the given eccentricity and attitude; the film force is a result.")],
            position.get, position.set, changed)
        self.position.radio.wrap = True
        self.position.radio.change_only = True
        self.fixed_eps = number("Eccentricity ratio", "Shaft centre offset per clearance, e / c (0 to 1).",
                                "op.fixed_eps", "fixed_eccentricity_ratio", UnitFamily.Fixed, "%.4g")
        self.fixed_attitude = number("Attitude angle", "Angle from the load direction to the line of centres (h_min).",
                                     "op.fixed_attitude", "fixed_attitude_deg", UnitFamily.Angle)
        self.steady_rows = [self.load, self.load_direction]
        self.fixed_rows = [self.fixed_eps, self.fixed_attitude]

        # Transient: load table
        self.file_row = form.label("Load table file",
                                   "CSV with abscissa (crank angle or time) and the load (magnitude and direction, or "
                                   "x and y components) per row.")
        scale = theme.dpi_scale()
        browse_w = ui.text_width("Browse...") + 16.0 * scale + 8.0 * scale
        with dpg.group(parent=self.file_row.cell, horizontal=True, horizontal_spacing=int(8 * scale)):
            self.file_input = dpg.add_input_text(width=-int(browse_w))
            dpg.add_button(label="Browse...", callback=lambda: self._browse())
        with dpg.item_handler_registry() as handlers:
            dpg.add_item_deactivated_after_edit_handler(callback=lambda: self._file_typed())
        dpg.bind_item_handler_registry(self.file_input, handlers)
        abscissa = CaseField(app, "load_table.abscissa")
        fmt = CaseField(app, "load_table.format")
        self.abscissa = form.combo("Abscissa", "What the first column of the table is.",
                                   [Option(LoadAbscissa.CrankAngle, "Crank angle", "First column in degrees of crank angle."),
                                    Option(LoadAbscissa.Time, "Time", "First column in seconds.")],
                                   abscissa.get, abscissa.set, changed)
        self.load_format = form.combo(
            "Load format", "How the load columns are given.",
            [Option(LoadFormat.MagnitudeDirection, "Magnitude and direction",
                    "Columns: magnitude [N] and direction [deg] of the load, fixed frame."),
             Option(LoadFormat.Components, "x and y components", "Columns: Fx and Fy [N], fixed frame.")],
            fmt.get, fmt.set, changed)
        applies_to = CaseField(app, "load_table.applies_to")
        self.applies_to = form.combo(
            "Table gives the load on",
            "Which body the table's load acts on. The other body carries the opposite load.",
            [Option(LoadTableBody.Bearing, "Bearing",
                    "The rows are the load on the bearing (e.g. the orbiting-scroll bearing load). The shaft "
                    "carries the opposite load. Tables written for pancake before December 2026 are of this kind."),
             Option(LoadTableBody.Shaft, "Shaft", "The rows are the load on the shaft (journal).")],
            applies_to.get, applies_to.set, changed)
        frequency = CaseField(app, "load_table.frequency_hz")
        self.frequency = PlainNumber(form, "Cycle frequency",
                                     "Load cycles per second for a crank-angle table (usually the shaft speed in Hz).",
                                     frequency.get, frequency.set, "Hz", changed)
        self.phase = number("Phase offset", "Shift of the table abscissa (crank angle at the run start).",
                            "op.load_phase", "load_table.phase_offset_deg", UnitFamily.Angle)
        table_scale = CaseField(app, "load_table.scale")
        self.scale = PlainNumber(form, "Scale", "Factor applied to every load value of the table. 1 = as given.",
                                 table_scale.get, table_scale.set, "", changed)

        self.plot_row = form.label("Load over the cycle")
        self.plot = dpg.add_plot(parent=self.plot_row.cell, width=-1, height=int(ui.font_size() * 11.0),
                                 no_title=True)
        dpg.add_plot_legend(parent=self.plot)
        self.plot_x = dpg.add_plot_axis(dpg.mvXAxis, label="Crank angle [deg]", parent=self.plot, auto_fit=True)
        self.plot_y = dpg.add_plot_axis(dpg.mvYAxis, label="Load [N]", parent=self.plot, auto_fit=True)
        self.plot_series = dpg.add_line_series([], [], label="load magnitude", parent=self.plot_y)
        self.choose_text = ui.text(self.plot_row.cell, "Choose a load table file.", color=theme.RISK_MEDIUM)
        self.table_error = ui.text(self.plot_row.cell, "", color=theme.RISK_HIGH, wrap=True)

        self.moving_mass = number("Moving mass", "Mass of the part that moves with the bearing film.",
                                  "op.moving_mass", "moving_mass", UnitFamily.Mass)
        revolutions = CaseField(app, "revolutions")
        self.revolutions = PlainNumber(form, "Revolutions",
                                       "Shaft revolutions to simulate. Typical: 3 (the last one is periodic).",
                                       revolutions.get, revolutions.set, "rev", changed, "%.4g")
        self.transient_rows = [self.file_row, self.abscissa, self.load_format, self.applies_to, self.frequency, self.phase, self.scale,
                               self.plot_row, self.moving_mass, self.revolutions]

    # Callbacks -------------------------------------------------------------------

    def _set_analysis(self, value) -> None:
        self.app.case.analysis = value
        self.app.reload_load_table()

    def _file_typed(self) -> None:
        text = dpg.get_value(self.file_input).strip()
        self.app.case.load_table.file = Path(text) if text else None
        self.app.reload_load_table()
        self.app.mark_changed()

    def _browse(self) -> None:
        file = win_util.open_file_dialog("CSV files (*.csv)\0*.csv\0All files\0*.*\0")
        if file:
            self.app.case.load_table.file = file
            self.app.reload_load_table()
            self.app.mark_changed()

    # Refresh -----------------------------------------------------------------------

    def refresh(self) -> None:
        """Values and the rows of the analysis type, shaft position and Advanced toggle."""
        app = self.app
        case = app.case
        advanced = app.advanced[Node.Operating.value]
        steady = case.analysis == AnalysisType.Steady
        for row in self.steady_rows:
            row.show(steady)
        self.position.show(steady and advanced)
        for row in self.fixed_rows:
            row.show(steady and advanced and case.position == ShaftPosition.Fixed)
        for row in self.transient_rows:
            row.show(not steady)
        self.frequency.enable(case.load_table.abscissa == LoadAbscissa.CrankAngle)
        file = case.load_table.file
        ui.set_value_quiet(self.file_input, win_util.path_to_utf8(file) if file else "")
        if not steady:
            self._refresh_plot()
        self.form.refresh()

    def _refresh_plot(self) -> None:
        app = self.app
        case = app.case
        have = app.load_table_ok and bool(app.load_rows)
        ui.show(self.plot, have)
        no_file = not case.load_table.file or str(case.load_table.file) == ""
        ui.show(self.choose_text, not have and no_file)
        ui.show(self.table_error, not have and not no_file)
        if not have:
            ui.set_text(self.table_error, "Load table: " + app.load_table_error)
            return
        x = [row.abscissa for row in app.load_rows]
        y = [(row.a if case.load_table.format == LoadFormat.MagnitudeDirection else math.hypot(row.a, row.b))
             * case.load_table.scale for row in app.load_rows]
        dpg.configure_item(self.plot_x, label="Crank angle [deg]" if case.load_table.abscissa ==
                           LoadAbscissa.CrankAngle else "Time [s]")
        ui.fit_if(self.plot_x, ui.has_points(x, y))
        ui.fit_if(self.plot_y, ui.has_points(x, y))
        dpg.set_value(self.plot_series, [x, y])

    def frame(self) -> None:
        """Wraps radio buttons that do not fit the value column."""
        width = self.app.windows["case_setup"].value_column_width()
        self.analysis.radio.update_layout(width)
        self.position.radio.update_layout(width)
