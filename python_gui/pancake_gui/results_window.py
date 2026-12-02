"""Results window (port of src/gui/results_window.cpp).

Run picker, key-results card with the design checks, PNG, CSV and case-report
export, the step selector and the tab bar. The tabs (Field maps | Polar |
Profiles | Transient | Comparison) are results_tabs.py. Grids are parsed off
the UI thread (ResultsLoader, and worker threads for motion.csv and the two
comparison runs).

`ResultsWindow(app, parent)` builds the widgets once inside `parent` (the
"Results" window GuiApp docks); GuiApp calls `frame()` every frame.
"""

from __future__ import annotations

import math
from pathlib import Path

import dearpygui.dearpygui as dpg

from . import exports, run_control, theme, ui_widgets
from .angle_reference import AngleZero, angle_axis_label, angle_axis_start, angle_zero_name
from .case_model import AnalysisType
from .case_status import Light
from .estimates import compute_estimates
from .key_results import KeyResults, Risk, compute_key_results, design_checks
from .result_data import (CompareRun, ComparisonSide, FieldMapUi, PlotCapture, ReloadGuard, TabContext, TransientUi,
                          cavity_column, kUnitFilm, kUnitPower, kUnitPressure, kUnitTemperature, kUnitTorque,
                          make_profile, unit_of, zero_position)
from .results_tabs import (ComparisonTab, FieldMapsTab, PolarTab, ProfilesTab, TransientTab, add_disabled_text,
                           font_size, free_region, plain_text, text_width, value_text)
from .solver_runner import SolverState, to_string
from .units import UnitFamily, unit_options

kGasOnLabel = "gas on (GC+VC)"
kGasOffLabel = "gas off (VC only)"


def record_label(r, index: int) -> str:
    """Run picker entry: "#N  label  [group]  HH:MM:SS  outcome"."""
    return "#%d  %s  [%s]  %s  %s" % (index + 1, r.job.label, r.job.group, r.started_at, to_string(r.outcome))


def risk_light(risk: Risk) -> Light:
    """Status light of a design-risk level (green / yellow / red)."""
    if risk == Risk.Low:
        return Light.Green
    if risk == Risk.Medium:
        return Light.Yellow
    if risk == Risk.High:
        return Light.Red
    return Light.Idle


def button_width(label: str) -> float:
    """Width of a button with this label."""
    return text_width(label) + 2.0 * 8.0


class _Marks:
    """Coloured status marks with one sentence each (`mark` in results_window.cpp)."""

    def __init__(self, parent):
        self.group = dpg.add_group(parent=parent)
        self.key: tuple | None = None

    def set(self, marks: list[tuple[Light | None, str]]) -> None:
        """`marks`: (light, text); light None = a plain disabled line."""
        key = tuple((getattr(light, "name", None), text) for light, text in marks)
        if key == self.key:
            return
        self.key = key
        dpg.delete_item(self.group, children_only=True)
        ui_widgets.show(self.group, bool(marks))  # an empty group still takes a line of spacing
        for light, text in marks:
            if light is None:
                add_disabled_text(text, wrap=0, parent=self.group)
                continue
            row = dpg.add_group(horizontal=True, parent=self.group)
            ui_widgets.status_dot(row, light)
            ui_widgets.text(row, text, color=ui_widgets.light_color(light), wrap=True)


# Key-results card: (name, tooltip) per cell; the value comes from `_card_values`.
_CARD_CELLS = (
    ("Minimum film thickness h_min", "Smallest gap in the film."),
    ("Eccentricity ratio", "Shaft centre offset per radial clearance, e / c."),
    ("Attitude angle", "Angle from the load direction to the line of centres."),
    ("Friction torque", "Viscous torque on the shaft."),
    ("Friction power loss", "Friction torque times angular speed."),
    ("Peak pressure", "Highest film pressure (absolute)."),
    ("Cavitated area (void fraction > 0)",
     "Share of the film area where the gap is not completely filled by liquid (film content below 1)."),
    ("Film thickness ratio Lambda", "Minimum film per combined surface roughness."),
)


class ResultsWindow:
    """Contents of the "Results" window."""

    def __init__(self, app, parent):
        self.app = app
        self.parent = parent
        # ResultsUi of results_window.cpp
        self.capture = PlotCapture()
        self.pending_scan: Path | None = None
        self.reload = ReloadGuard()
        self.results_grid = None
        self.results_record = -2
        self.grid_results = KeyResults()
        self.estimate_record = -2
        self.estimate_in_range = True
        self.field_map = FieldMapUi()
        self.transient = TransientUi()
        self.compare = [CompareRun(), CompareRun()]
        self.shown_key = KeyResults()
        self.have_results = False
        self.run_combo_items: list[str] = []
        font = font_size()

        self.root = dpg.add_group(parent=parent)
        # --- Run picker, angle zero, units ---------------------------------------
        self.row1 = dpg.add_group(horizontal=True, parent=self.root)
        self.row2 = dpg.add_group(horizontal=True, parent=self.root)
        self.run_part = dpg.add_group(horizontal=True, parent=self.row1)
        ui_widgets.aligned_text(self.run_part, "Run", wrap=False)
        self.run_combo = dpg.add_combo([], parent=self.run_part, width=int(font * 30.0), default_value="Choose a run",
                                       callback=self._on_run)
        ui_widgets.item_tooltip(self.run_combo,
                                "Runs of this session, newest first: label, group, start time and outcome.")
        self.open_button = dpg.add_button(label="Open results folder...", parent=self.row1,
                                          callback=self._on_open_folder)
        ui_widgets.item_tooltip(self.open_button,
                                "Show the results of an earlier run: pick the results.pvd file in its results folder.")
        self.angle_part = dpg.add_group(horizontal=True, parent=self.row1)
        ui_widgets.aligned_text(self.angle_part, "Angle zero", wrap=False)
        self.angle_combo = dpg.add_combo([angle_zero_name(z) for z in AngleZero], parent=self.angle_part,
                                         width=int(font * 12.0), default_value=angle_zero_name(app.angle_zero),
                                         callback=self._on_angle_zero)
        ui_widgets.item_tooltip(self.angle_combo, "Zero of every angle axis and of the polar plot. The maximum and "
                                                  "minimum film zeros follow the field shown.")
        self.units_button = dpg.add_button(label="Units", parent=self.angle_part)
        ui_widgets.item_tooltip(self.units_button, "Display units of the results.")
        self.units_popup = self._build_units_popup()
        self.layout_single_row: bool | None = None

        self.empty_text = add_disabled_text("", parent=self.root, show=False)

        # --- Key-results card -------------------------------------------------------
        self.body = dpg.add_group(parent=self.root, show=False)
        ui_widgets.section(self.body, "Key results")
        self.marks = _Marks(self.body)
        self.not_loaded = add_disabled_text("", parent=self.body, show=False)
        self.card = dpg.add_group(parent=self.body)
        self.output_text = add_disabled_text("", parent=self.card)
        self.table = dpg.add_table(parent=self.card, header_row=False, row_background=True, borders_innerH=True,
                                   policy=dpg.mvTable_SizingStretchProp)
        for _ in range(4):
            dpg.add_table_column(parent=self.table, width_stretch=True)
        self.cell_names: list[int | str] = []
        self.cell_tooltips: list[ui_widgets.Tooltip] = []
        self.cell_values: list[int | str] = []
        for i in range(0, len(_CARD_CELLS), 2):
            with dpg.table_row(parent=self.table) as row:
                for name, help_text in _CARD_CELLS[i:i + 2]:
                    item = dpg.add_text(name, wrap=0, parent=row)
                    self.cell_names.append(item)
                    self.cell_tooltips.append(ui_widgets.item_tooltip(item, help_text))
                    value = ui_widgets.strong_text(row, "-", wrap=True)
                    self.cell_values.append(value)
        self.shear_text = dpg.add_text("", wrap=0, parent=self.card)
        ui_widgets.item_tooltip(self.shear_text, "Viscous (shear) part of the total film force; the rest is pressure.")
        self.checks = _Marks(self.card)

        self.command_row = dpg.add_group(horizontal=True, parent=self.body)
        ui_widgets.aligned_text(self.command_row, "Command", color=theme.MUTED, wrap=False)
        self.command_text = dpg.add_text("", wrap=0, parent=self.command_row)
        if theme.fonts().mono is not None:
            dpg.bind_item_font(self.command_text, theme.fonts().mono)

        # --- Export ----------------------------------------------------------------
        buttons = dpg.add_group(horizontal=True, parent=self.body)
        self.copy_button = dpg.add_button(label="Copy command", small=True, parent=buttons, callback=self._on_copy)
        ui_widgets.item_tooltip(self.copy_button, "Runs the same case from a terminal.")
        png = dpg.add_button(label="PNG", small=True, parent=buttons, callback=self._on_png)
        ui_widgets.item_tooltip(png, "Save the plot shown in the tab below as a PNG image.")
        csv_key = dpg.add_button(label="CSV: key results", small=True, parent=buttons, callback=self._on_csv_key)
        ui_widgets.item_tooltip(csv_key, "Key results of the step shown, in SI units.")
        csv_profiles = dpg.add_button(label="CSV: profiles", small=True, parent=buttons, callback=self._on_csv_profiles)
        ui_widgets.item_tooltip(csv_profiles,
                                "Pressure, film thickness, void fraction (free-gas fraction for gas transport) and "
                                "temperature along the angle at the axial position of the Profiles tab, in SI units.")
        report = dpg.add_button(label="Case report...", small=True, parent=buttons, callback=self._on_report)
        ui_widgets.item_tooltip(report, "One printable page: inputs, estimates, key results, checks and figures.")

        # --- Step selector -------------------------------------------------------------
        self.step_row = dpg.add_group(horizontal=True, parent=self.body, show=False)
        self.step_slider = dpg.add_slider_int(label="Output step", parent=self.step_row, width=int(font * 16.0),
                                              min_value=0, max_value=1, format="%d", callback=self._on_step)
        ui_widgets.item_tooltip(self.step_slider, "Saved output shown in the field maps, polar plot and profiles.")
        self.step_time = add_disabled_text("", parent=self.step_row)

        # --- Tabs ------------------------------------------------------------------------
        # Clear break between the summary above and the detailed views below.
        dpg.add_spacer(height=int(font * 0.6), parent=self.body)
        dpg.add_separator(parent=self.body)
        dpg.add_spacer(height=int(font * 0.4), parent=self.body)
        self.tab_bar = dpg.add_tab_bar(parent=self.body)
        self.tab_field = dpg.add_tab(label="Field maps", parent=self.tab_bar)
        self.tab_polar = dpg.add_tab(label="Polar", parent=self.tab_bar)
        self.tab_profiles = dpg.add_tab(label="Profiles", parent=self.tab_bar)
        self.tab_transient = dpg.add_tab(label="Transient", parent=self.tab_bar, show=False)
        self.tab_comparison = dpg.add_tab(label="Comparison", parent=self.tab_bar, show=False)
        self.field_tab = FieldMapsTab(self.tab_field, self.field_map, self.capture)
        self.polar_tab = PolarTab(self.tab_polar, self.capture)
        self.profiles_tab = ProfilesTab(self.tab_profiles, self.capture)
        self.transient_tab = TransientTab(self.tab_transient, self.transient, self.capture)
        self.comparison_tab = ComparisonTab(self.tab_comparison, self.capture)

        # Context of the last refresh (used by the export callbacks).
        self.cfg = None
        self.model = None
        self.zero = 0.0
        self.start = 0.0
        self.x_label = ""
        self.shown = KeyResults()

    # -- units popup --------------------------------------------------------------

    def _build_units_popup(self):
        """One "label  [unit v]" row per result quantity."""
        units = self.app.settings.unit_choices
        popup = dpg.add_window(popup=True, show=False, autosize=True, no_title_bar=True)
        dpg.configure_item(self.units_button, callback=lambda: self._open_units_popup())
        self.unit_combos = []
        self.unit_spacers = []  # (spacer, label): label column padding, sized when the popup opens
        for label, unit_id, family in (("Pressure", kUnitPressure, UnitFamily.Pressure),
                                       ("Film thickness", kUnitFilm, UnitFamily.SmallLength),
                                       ("Friction torque", kUnitTorque, UnitFamily.Torque),
                                       ("Friction power loss", kUnitPower, UnitFamily.Power),
                                       ("Temperature", kUnitTemperature, UnitFamily.Temperature)):
            row = dpg.add_group(horizontal=True, parent=popup)
            dpg.add_text(label, parent=row)
            self.unit_spacers.append((dpg.add_spacer(width=8, parent=row), label))
            options = unit_options(family)
            combo = dpg.add_combo([o.label for o in options], parent=row, width=100,
                                  default_value=unit_of(units, unit_id, family).label, user_data=(unit_id, family),
                                  callback=self._on_unit)
            self.unit_combos.append(combo)
        return popup

    def _open_units_popup(self, sender=None, app_data=None, user_data=None) -> None:
        # Fixed widths: a label column as wide as the longest label, combos wide enough for "kgf/cm2".
        label_width = text_width("Friction power loss")
        for spacer, label in self.unit_spacers:
            dpg.configure_item(spacer, width=int(label_width - text_width(label) + 8.0))
        combo_width = int(text_width("kgf/cm2 ") + ui_widgets.frame_height() + 16.0)
        for combo in self.unit_combos:
            dpg.configure_item(combo, width=combo_width)
        state = dpg.get_item_state(self.units_button)
        x, y = state.get("rect_min") or dpg.get_mouse_pos(local=False)
        height = dpg.get_item_rect_size(self.units_button)[1]
        dpg.configure_item(self.units_popup, show=True, pos=(int(x), int(y + height + 2)))
        dpg.focus_item(self.units_popup)

    def _on_unit(self, sender=None, value=None, user_data=None) -> None:
        unit_id, family = user_data
        labels = [o.label for o in unit_options(family)]
        if value in labels:
            self.app.settings.unit_choices[unit_id] = labels.index(value)

    # -- callbacks ----------------------------------------------------------------

    def _on_run(self, sender=None, value=None, user_data=None) -> None:
        app = self.app
        if value not in self.run_combo_items:
            return
        i = len(app.records) - 1 - self.run_combo_items.index(value)
        if i == app.shown_record:
            return
        app.shown_record = i
        app.selected_step = -1
        self.transient.playing = False
        self.pending_scan = Path(app.records[i].job.output_dir)
        app.refresh_derived()

    def _on_open_folder(self, sender=None, app_data=None, user_data=None) -> None:
        pvd = exports.open_file_dialog("Result collection (results.pvd)\0*.pvd\0All files\0*.*\0")
        if pvd:
            self.app.shown_record = -1
            self.app.selected_step = -1
            self.pending_scan = Path(pvd).parent

    def _on_angle_zero(self, sender=None, value=None, user_data=None) -> None:
        for zero in AngleZero:
            if angle_zero_name(zero) == value:
                self.app.angle_zero = zero
                self.app.settings.angle_zero = zero.value

    def _on_copy(self, sender=None, app_data=None, user_data=None) -> None:
        record = self._record()
        if record is not None:
            dpg.set_clipboard_text(record.command)
            self.app.set_status("Command copied.")

    def _on_png(self, sender=None, app_data=None, user_data=None) -> None:
        c = self.capture
        if c.max_x > c.min_x:
            file = exports.save_file_dialog("PNG image (*.png)\0*.png\0", "png", c.name + ".png")
            if file:
                from .gui_app import CaptureRequest
                self.app.pending_capture = CaptureRequest(c.min_x, c.min_y, c.max_x, c.max_y, Path(file))
        else:
            self.app.set_status("Show a plot first.")

    def _on_csv_key(self, sender=None, app_data=None, user_data=None) -> None:
        if not self.have_results:
            return
        file = exports.save_file_dialog("CSV file (*.csv)\0*.csv\0", "csv", "key_results.csv")
        if not file:
            return
        shown = self.shown

        def row(name: str, value: float, unit: str) -> list[str]:
            return [name, plain_text(value, "%.8g"), unit]

        rows = [row("minimum film thickness", shown.h_min, "m"),
                row("eccentricity ratio", shown.eccentricity_ratio, "-"),
                row("attitude angle", shown.attitude_deg, "deg"),
                row("friction torque", shown.friction_torque, "N m"),
                row("friction power loss", shown.friction_power, "W"),
                row("peak pressure", shown.p_max, "Pa"),
                row("lowest film pressure", shown.p_min, "Pa"),
                row("cavitated area", shown.cavitated_fraction, "-"),
                row("shear share of film force", shown.shear_share, "-"),
                row("film thickness ratio", shown.lambda_, "-"),
                row("maximum temperature", shown.t_max, "K"),
                row("time", shown.time, "s")]
        ok, error = exports.write_csv_rows(file, ["quantity", "value", "unit"], rows)
        self.app.set_status("Saved " + str(file) if ok else "CSV export failed: " + error)

    def _on_csv_profiles(self, sender=None, app_data=None, user_data=None) -> None:
        app = self.app
        if app.grid is None:
            return
        file = exports.save_file_dialog("CSV file (*.csv)\0*.csv\0", "csv", "profiles.csv")
        if not file:
            return
        profile = make_profile(app.grid, self.cfg, self.zero, self.start, self.profiles_tab.profile_z)
        ok, error = exports.write_csv_columns(
            file, ["angle_deg (" + self.x_label + ")", "p_Pa", "h_m", cavity_column(self.cfg), "T_K"],
            [profile.angle, profile.p, profile.h, profile.cavity, profile.t])
        app.set_status("Saved " + str(file) if ok else "CSV export failed: " + error)

    def _on_report(self, sender=None, app_data=None, user_data=None) -> None:
        app = self.app
        case_path = app.case_path
        stem = Path(case_path).stem if case_path and str(case_path) not in ("", ".") else "case"
        file = exports.save_file_dialog("HTML page (*.html)\0*.html\0", "html", stem + "_report.html")
        if file:
            app.export_case_report(Path(file))

    def _on_step(self, sender=None, index=None, user_data=None) -> None:
        last_step = len(self.app.steps) - 1
        self.app.selected_step = -1 if index == last_step else int(index)
        self.transient.playing = False

    def _record(self):
        app = self.app
        return app.records[app.shown_record] if 0 <= app.shown_record < len(app.records) else None

    # -- per-frame update -----------------------------------------------------------

    def refresh(self) -> None:
        """Nothing to do: `frame()` pulls the state every frame."""

    def frame(self) -> None:
        """Pushes the shown run and step into the widgets (every frame)."""
        app = self.app
        loader = app.loader
        self.reload.poll(loader.busy(), loader.revision(), app.steps, app.selected_step, app.grid, loader.load_step)
        if self.pending_scan is not None and not loader.busy():
            self.reload.arm(loader.revision(), app.grid)
            run_control.of(app).request_scan(self.pending_scan)
            self.pending_scan = None
        units = app.settings.unit_choices
        record_count = len(app.records)
        if app.shown_record >= record_count:
            app.shown_record = -1

        self._update_top_rows(record_count)
        if app.grid is None and not app.steps and record_count == 0:
            ui_widgets.set_text(self.empty_text, app.results_error
                                or "No results yet. Run the case (F5) or open a results folder.")
            ui_widgets.show(self.empty_text, True)
            ui_widgets.show(self.body, False)
            return
        ui_widgets.show(self.empty_text, False)
        ui_widgets.show(self.body, True)

        # --- Context of the shown run ---------------------------------------------
        record = self._record()
        cfg = record.job.config if record is not None else app.config
        model = record.job.model if record is not None else app.case
        if app.grid is not None and (self.results_grid is not app.grid or self.results_record != app.shown_record):
            self.results_grid = app.grid
            self.results_record = app.shown_record
            self.grid_results = compute_key_results(app.grid, cfg)
        if self.estimate_record != app.shown_record:
            self.estimate_record = app.shown_record
            self.estimate_in_range = compute_estimates(model, app.pair()).fluid_in_range
        last_step = len(app.steps) - 1
        shown_step = last_step if app.selected_step < 0 else min(app.selected_step, last_step)
        latest = shown_step == last_step
        shown, have_results = KeyResults(), False
        if record is not None and record.results_ready and latest:
            shown, have_results = record.results, True
        elif app.grid is not None:
            shown, have_results = self.grid_results, True
        self.shown, self.have_results = shown, have_results
        grid_r = self.grid_results if app.grid is not None else shown
        zero = zero_position(app.angle_zero, model.feed.angle_deg, grid_r)
        start = angle_axis_start(app.angle_zero)
        x_label = angle_axis_label(app.angle_zero)
        p_sat = record.job.saturation_pressure if record is not None else app.estimates.saturation_pressure
        self.cfg, self.model, self.zero, self.start, self.x_label = cfg, model, zero, start, x_label

        self._update_card(record, model, shown, have_results, shown_step, last_step, p_sat, units)
        self._update_step_selector(shown_step, last_step)

        # --- Tabs ------------------------------------------------------------------------
        transient = model.analysis == AnalysisType.Transient or cfg.get("solution_mode") == "TRANSIENT"
        on = off = -1
        for i in range(record_count - 1, -1, -1):
            r = app.records[i]
            if r.job.group != "comparison":
                continue
            if on < 0 and r.job.label == kGasOnLabel:
                on = i
            if off < 0 and r.job.label == kGasOffLabel:
                off = i
        ui_widgets.show(self.tab_transient, transient)
        ui_widgets.show(self.tab_comparison, on >= 0 or off >= 0)
        # A screenshot step may pick the tab; otherwise the user's choice stays.
        pick = getattr(app, "screenshot_results_tab", -1)
        if pick in (0, 1):
            target = self.tab_field if pick == 0 else self.tab_polar
            if dpg.get_value(self.tab_bar) != target:
                dpg.set_value(self.tab_bar, target)
        tab = TabContext(grid=app.grid, config=cfg, model=model, grid_results=grid_r, zero=zero, start=start,
                         x_label=x_label, p_sat=p_sat, units=units, loading=loader.busy())
        active = dpg.get_value(self.tab_bar)
        if active == self.tab_field:
            self.field_tab.update(tab)
        elif active == self.tab_polar:
            self.polar_tab.update(tab)
        elif active == self.tab_profiles:
            self.profiles_tab.update(tab)
        elif active == self.tab_transient and transient:
            base = (Path(record.job.output_dir) if record is not None else
                    (app.results_dir.parent if Path(app.results_dir).name == "flat" else Path(app.results_dir)))
            step = self.transient_tab.update(tab, base / "motion.csv", app.steps, shown_step, loader.busy())
            if step != -2:
                app.selected_step = step
        elif active == self.tab_comparison:
            side_on = ComparisonSide(app.records[on], self.compare[0]) if on >= 0 else ComparisonSide()
            side_off = ComparisonSide(app.records[off], self.compare[1]) if off >= 0 else ComparisonSide()
            self.comparison_tab.update(side_on, side_off, tab, app.angle_zero)

    def _update_top_rows(self, record_count: int) -> None:
        app = self.app
        ui_widgets.show(self.run_part, record_count > 0)
        if record_count > 0:
            items = [record_label(app.records[i], i) for i in range(record_count - 1, -1, -1)]
            if items != self.run_combo_items:
                self.run_combo_items = items
                dpg.configure_item(self.run_combo, items=items)
            preview = (record_label(app.records[app.shown_record], app.shown_record) if app.shown_record >= 0
                       else "Choose a run")
            ui_widgets.set_value_quiet(self.run_combo, preview)
            avail = free_region(self.root)[0]
            dpg.configure_item(self.run_combo, width=int(min(avail * 0.5, font_size() * 30.0)))
        ui_widgets.set_value_quiet(self.angle_combo, angle_zero_name(app.angle_zero))
        # Angle zero and Units follow on the first line when they fit (same_line_if_fits).
        font = font_size()
        needed = (button_width("Open results folder...") + text_width("Angle zero") + font * 12.0
                  + button_width("Units") + 5 * 8.0)
        if record_count > 0:
            needed += text_width("Run") + dpg.get_item_configuration(self.run_combo)["width"] + 2 * 8.0
        single = needed <= free_region(self.root)[0]
        if single != self.layout_single_row:
            self.layout_single_row = single
            dpg.move_item(self.angle_part, parent=self.row1 if single else self.row2)
            ui_widgets.show(self.row2, not single)
        if getattr(app, "screenshot_units_popup", False) and not dpg.is_item_shown(self.units_popup):
            self._open_units_popup()
        units = app.settings.unit_choices
        for combo in self.unit_combos:
            unit_id, family = dpg.get_item_user_data(combo)
            ui_widgets.set_value_quiet(combo, unit_of(units, unit_id, family).label)

    def _update_card(self, record, model, shown: KeyResults, have_results: bool, shown_step: int, last_step: int,
                     p_sat: float, units: dict) -> None:
        app = self.app
        marks: list[tuple[Light | None, str]] = []
        if record is not None and record.outcome == SolverState.Failed:
            marks.append((Light.Red, "The run failed (exit %d): the solver log names the cause." % record.exit_code))
        elif record is not None and record.outcome == SolverState.Cancelled:
            marks.append((Light.Yellow, "The run was cancelled: the last saved step is shown."))
        elif record is not None and not record.converged:
            marks.append((Light.Red, "The run did not converge: the results are not reliable."))
        if not self.estimate_in_range:
            marks.append((Light.Yellow,
                          "The case state is outside the fluid table: properties were taken at the table edge."))
        if record is not None and not record.results_ready and record.results_error:
            marks.append((None, "Key results not read: " + record.results_error))
        self.marks.set(marks)

        if not have_results:
            ui_widgets.set_text(self.not_loaded, "Reading the results..." if app.loader.busy()
                                else "No result step loaded.")
            ui_widgets.show(self.not_loaded, True)
            ui_widgets.show(self.card, False)
        else:
            ui_widgets.show(self.not_loaded, False)
            ui_widgets.show(self.card, True)
            ui_widgets.show(self.output_text, bool(app.steps))
            if app.steps:
                suffix = (", converged" if record.converged else ", not converged") if record is not None else ""
                ui_widgets.set_text(self.output_text, "Output %d of %d, t = %.6g s%s" % (
                    shown_step + 1, last_step + 1, shown.time, suffix))
            values = [
                value_text(shown.h_min, UnitFamily.SmallLength, units, kUnitFilm, "%.3g"),
                plain_text(shown.eccentricity_ratio, "%.3f"),
                plain_text(shown.attitude_deg, "%.1f deg"),
                value_text(shown.friction_torque, UnitFamily.Torque, units, kUnitTorque),
                value_text(shown.friction_power, UnitFamily.Power, units, kUnitPower),
                value_text(shown.p_max, UnitFamily.Pressure, units, kUnitPressure),
                plain_text(shown.cavitated_fraction * 100.0, "%.1f %%"),
            ]
            if math.isfinite(shown.lambda_):
                last = ("Film thickness ratio Lambda", "Minimum film per combined surface roughness.",
                        plain_text(shown.lambda_, "%.2f"))
            else:
                last = ("Lowest film pressure", "Lowest film pressure (absolute).",
                        value_text(shown.p_min, UnitFamily.Pressure, units, kUnitPressure))
            ui_widgets.set_text(self.cell_names[7], last[0])
            self.cell_tooltips[7].set(last[1])
            values.append(last[2])
            for item, value in zip(self.cell_values, values):
                ui_widgets.set_text(item, value)
            ui_widgets.set_text(self.shear_text, "Shear share of the film force: %s"
                                % plain_text(shown.shear_share * 100.0, "%.1f %%"))
            checks = design_checks(shown, p_sat, model.dissolved_gas)
            check_marks: list[tuple[Light | None, str]] = []
            if checks.gas_release_text:
                check_marks.append((risk_light(checks.gas_release_risk), checks.gas_release_text))
            else:
                check_marks.append((None, "Gas release check: the saturation pressure is unknown (choose a fluid "
                                          "pair)."))
            if checks.lambda_text:
                check_marks.append((risk_light(checks.lambda_risk), checks.lambda_text))
            else:
                check_marks.append((None, "Film thickness ratio: enter the surface roughness to check it."))
            self.checks.set(check_marks)
        ui_widgets.show(self.command_row, record is not None)
        ui_widgets.show(self.copy_button, record is not None)
        if record is not None:
            ui_widgets.set_text(self.command_text, record.command)

    def _update_step_selector(self, shown_step: int, last_step: int) -> None:
        steps = self.app.steps
        ui_widgets.show(self.step_row, len(steps) > 1)
        if len(steps) > 1:
            dpg.configure_item(self.step_slider, max_value=last_step)
            ui_widgets.set_value_quiet(self.step_slider, shown_step)
            ui_widgets.set_text(self.step_time, "t = %.6g s" % steps[max(shown_step, 0)].time)
