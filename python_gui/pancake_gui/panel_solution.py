"""Solution panel (port of src/gui/panel_solution.cpp).

The three model choices (dissolved-gas release, thermal, comparison mode) and
the run-time estimate; Advanced: gas model, cavity shear (read-only),
convergence, time stepping, solver form, hidden settings and the exact
command line.
"""

from __future__ import annotations

import math

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui, win_util
from .case_model import AnalysisType, ConvergenceInput, GasModel, ShaftPosition, uses_coupled
from .case_status import Node, solver_form_text
from .estimates import format_run_time
from .key_results import ResultForm, result_form
from .ui_widgets import CaseField
from .workflow_tree import duration_text

GAS_OFF_REASON = "Used only with dissolved-gas release on."


def cavity_shear_text(model: str) -> str:
    """Which part of the cavitated film shears, for the cavitated_film_model config value."""
    return ("No shear from the bubble; only the liquid shears" if model == "STRIATED"
            else "Whole gap shears (FULL_FILM)")


class CheckboxRow(ui.FormRow):
    """Form row: wrapped label + checkbox + a wrapped note on the same line."""

    def __init__(self, form: ui.Form, label: str, help_text: str, get, set, on_change, note=None):
        super().__init__(form, label, help_text)
        self.get, self.set, self.on_change, self.note_of = get, set, on_change, note
        group = dpg.add_group(parent=self.cell, horizontal=True)
        self.checkbox = dpg.add_checkbox(parent=group, default_value=bool(get()), callback=self._edited)
        ui.item_tooltip(self.checkbox, help_text)
        self.note = ui.aligned_text(group, "", color=theme.MUTED)[1] if note else None

    def _edited(self, sender, value, user_data=None) -> None:
        self.set(bool(value))
        self.on_change()

    def refresh(self) -> None:
        ui.set_value_quiet(self.checkbox, bool(self.get()))
        if self.note is not None:
            ui.set_text(self.note, self.note_of())


class GasModelRadio:
    """One radio button on its own line with a wrapped, clickable label; a reason disables
    it and becomes the tooltip."""

    def __init__(self, parent, label: str, help_text: str, on_click):
        self.help_text = help_text
        self.button = ui.RadioButton(parent, label, on_click, help_text, wrap=True)

    def set(self, active: bool, disabled_reason: str) -> None:
        """Selection and disabled state."""
        self.button.set(active, not disabled_reason)
        self.button.tooltip.set(disabled_reason or self.help_text)


class TableRow:
    """Convergence table row: label | input | meaning (default value)."""

    def __init__(self, table, label: str, meaning: str, get, set, default, on_change, integer: bool):
        self.get, self.set, self.on_change, self.integer = get, set, on_change, integer
        self.row = dpg.add_table_row(parent=table)
        _, label_item = ui.aligned_text(self.row, label)
        ui.item_tooltip(label_item, meaning)
        if integer:
            self.input = dpg.add_input_int(parent=self.row, width=-1, step=0, step_fast=0, default_value=int(get()),
                                           callback=self._edited)
            note = "%s (default %d)" % (meaning, default)
        else:
            self.input = dpg.add_input_double(parent=self.row, width=-1, step=0, step_fast=0, format="%.3g",
                                              default_value=float(get()), callback=self._edited)
            note = "%s (default %.0e)" % (meaning, default)
        ui.aligned_text(self.row, note, color=theme.MUTED)

    def _edited(self, sender, value, user_data=None) -> None:
        if (self.integer and value >= 1) or (not self.integer and value > 0.0):
            self.set(int(value) if self.integer else float(value))
            self.on_change()

    def refresh(self) -> None:
        ui.set_value_quiet(self.input, int(self.get()) if self.integer else float(self.get()))

    def show(self, visible: bool) -> None:
        """Shows or hides the row."""
        ui.show(self.row, visible)


class SolutionPanel:
    """Model choices and run time; Advanced: gas model, cavity shear, convergence, time stepping, solver form."""

    def __init__(self, app, parent):
        self.app = app
        changed = app.mark_changed
        form = self.form = ui.Form(parent)
        gas = CaseField(app, "dissolved_gas")
        thermal = CaseField(app, "thermal")
        self.gas = CheckboxRow(
            form, "Dissolved-gas release (gaseous cavitation)",
            "On (GC+VC): refrigerant comes out of solution, so the film cannot fall below the saturation "
            "pressure. Off (VC only): the refrigerant stays dissolved and the film cavitates only at the oil "
            "vapour pressure.", gas.get, gas.set, changed,
            note=lambda: ("on (GC+VC): film held at p_sat or above" if app.case.dissolved_gas
                          else "off (VC only): refrigerant stays dissolved"))
        self.thermal = CheckboxRow(
            form, "Thermal analysis (film, housing and shaft)",
            "Solve the film, housing and shaft temperatures instead of a uniform ambient temperature. Steady cases "
            "use the full thermal model, transient cases a simplified one.", thermal.get, thermal.set, changed,
            note=lambda: "on" if app.case.thermal else "off (isothermal at ambient)")
        self.transient_thermal = form.label("")
        ui.aligned_text(self.transient_thermal.cell,
                        "Simplified thermal model for transient cases: polynomial film profile, 2-D housing. The "
                        "finite-volume film and 3-D housing run in steady cases only.", color=theme.MUTED)
        self.comparison = CheckboxRow(
            form, "Comparison mode: run with and without gas release",
            "Run launches two copies of the case, gas release on and off, and shows the differences in %.",
            lambda: app.comparison_mode, lambda value: setattr(app, "comparison_mode", value),
            app.request_refresh)
        self.run_time_row = form.label("Estimated run time", "")
        _, self.run_time = ui.aligned_text(self.run_time_row.cell, "", color=theme.MUTED)
        self.run_time_tip = ui.item_tooltip(self.run_time, "")

        # Advanced: gas model and cavity shear
        self.gas_model_row = form.label("Gas model", "How the released refrigerant is modelled.")
        self.plateau = GasModelRadio(
            self.gas_model_row.cell, "Pressure plateau (tracks the cavitated region)",
            "FBNS: finds where the film cavitates. The cavitated film is held at the local saturation pressure; "
            "the bubble carries no shear, only the liquid (fraction theta) does.",
            lambda: self._set_gas_model(GasModel.Plateau))
        self.transport = GasModelRadio(
            self.gas_model_row.cell, "Gas transport (tracks the released gas)",
            "COUPLED: also tracks how much refrigerant is released. The free gas is carried with the film and "
            "redissolves. A different question from the plateau (how much gas, not only where), so it takes "
            "longer. Steady only.", lambda: self._set_gas_model(GasModel.Transport))
        self.transport_note = ui.aligned_text(self.gas_model_row.cell, "", color=theme.MUTED)[1]
        self.shear_row = form.label("Cavity shear",
                                    "Which part of the cavitated film carries the viscous shear. Fixed by the model: "
                                    "no shear from the bubble for the pressure plateau, the whole gap for gas "
                                    "transport.")
        _, self.shear = ui.aligned_text(self.shear_row.cell, "", color=theme.MUTED)

        # Advanced: convergence, time stepping, solver form
        self.advanced_group = dpg.add_group(parent=parent)
        ui.section(self.advanced_group, "Convergence")
        table = dpg.add_table(parent=self.advanced_group, header_row=False, policy=dpg.mvTable_SizingStretchProp,
                              row_background=True)
        for weight in (0.34, 0.18, 0.48):
            dpg.add_table_column(parent=table, init_width_or_weight=weight, width_stretch=True)
        defaults = ConvergenceInput()

        def conv(name):
            return CaseField(app, "convergence." + name)

        def tolerance(label, meaning, name):
            f = conv(name)
            return TableRow(table, label, meaning, f.get, f.set, getattr(defaults, name), changed, False)

        def iterations(label, meaning, name):
            f = conv(name)
            return TableRow(table, label, meaning, f.get, f.set, getattr(defaults, name), changed, True)

        self.conv_rows = {
            "force": tolerance("Load balance tolerance", "|F + W| / |W|", "force_tolerance"),
            "outer": tolerance("Outer tolerance", "pressure / temperature change per iteration", "outer_tolerance"),
            "outer_max": iterations("Max outer iterations", "load balance / coupling iterations",
                                    "outer_max_iterations"),
            "field_view": iterations("Field view refresh", "outer iterations between live field maps (each map is a "
                                                           "full snapshot on disk)", "field_view_interval"),
            "inner": tolerance("Inner tolerance", "FBNS film equations residual", "inner_tolerance"),
            "inner_max": iterations("Max inner iterations", "FBNS Newton iterations", "inner_max_iterations"),
            "transport": tolerance("Gas transport tolerance", "COUPLED nonlinear residual", "transport_tolerance"),
            "motion": tolerance("Motion tolerance", "shaft position change per step", "motion_tolerance"),
            "motion_max": iterations("Max motion iterations", "film force / motion per step", "motion_max_iterations"),
        }

        self.time_group = dpg.add_group(parent=self.advanced_group)
        ui.section(self.time_group, "Time stepping")
        time_form = self.time_form = ui.Form(self.time_group)
        steps = CaseField(app, "steps_per_revolution")
        time_form.integer("Steps per revolution", "Time steps per shaft revolution. Typical: 720 to 1440.",
                          steps.get, steps.set, 36, 1000000, changed)
        from .panel_operating import PlainNumber
        revolutions = CaseField(app, "revolutions")
        PlainNumber(time_form, "Revolutions", "Shaft revolutions to simulate. Typical: 3.", revolutions.get,
                    revolutions.set, "", changed, "%.4g", accept=lambda value: value > 0.0)
        outputs = CaseField(app, "outputs_per_revolution")
        time_form.integer("Field outputs per revolution",
                          "Field snapshots written per revolution (views and export). Typical: 36.",
                          outputs.get, outputs.set, 1, 100000, changed)

        ui.section(self.advanced_group, "Solver")
        self.solver_form = ui.text(self.advanced_group, "", color=theme.MUTED, wrap=True)

        # Hidden settings and command line (always shown)
        self.hidden_header = dpg.add_collapsing_header(label="Settings in this file that the GUI does not show "
                                                             "(kept on save): 0", parent=parent)
        self.hidden_list = dpg.add_group(parent=self.hidden_header)
        self.hidden_shown: list[str] | None = None
        ui.section(parent, "Command line")
        self.command_none = ui.text(parent, "Save the case first to get the command line.", color=theme.MUTED,
                                    wrap=True)
        self.command_text = ui.text(parent, "", wrap=True, font=theme.fonts().mono)
        self.copy_button = dpg.add_button(label="Copy command", parent=parent,
                                          callback=lambda: win_util.set_clipboard_text(dpg.get_value(self.command_text)))
        ui.item_tooltip(self.copy_button, "Runs the same case from a terminal.")

    def _set_gas_model(self, model: GasModel) -> None:
        self.app.case.gas_model = model
        self.app.mark_changed()

    def refresh(self) -> None:
        """Values, notes, the Advanced part and the command line."""
        app = self.app
        case = app.case
        pair = app.pair()
        advanced = app.advanced[Node.Solution.value]
        transient = case.analysis == AnalysisType.Transient
        self.transient_thermal.show(case.thermal and transient)

        run_time = app.estimates.run_time
        has_run_time = run_time.typical_s > 0.0 and math.isfinite(run_time.typical_s)
        self.run_time_row.show(has_run_time)
        if has_run_time:
            text = format_run_time(run_time)
            if transient and run_time.per_revolution_s > 0.0:
                text += "; " + duration_text(run_time.per_revolution_s) + " per revolution"
            tip = ("Scaled from measured runs (%s). Typical core-time %.2g core-h (wall time x cores)."
                   % (run_time.basis, run_time.core_hours))
            ui.set_text(self.run_time, text)
            self.run_time_tip.set(tip)
            if self.run_time_row.label_tooltip is None:
                self.run_time_row.label_tooltip = ui.item_tooltip(self.run_time_row.label_item, tip)
            self.run_time_row.label_tooltip.set(tip)

        # Gas model
        self.gas_model_row.show(advanced)
        self.shear_row.show(advanced)
        if advanced:
            no_gas_data = pair is not None and not pair.has_gas_phase
            forced = uses_coupled(case, pair) and case.gas_model == GasModel.Plateau
            transport_shown = case.gas_model == GasModel.Transport or forced
            transport_reason = ""
            if no_gas_data:
                transport_reason = "This pair has no gas-phase data; gas transport is not available."
            elif forced:
                transport_reason = ("A steady thermal case with refrigerant in the oil always uses gas transport "
                                    "(the plateau model's film energy needs pure oil).")
            elif not case.dissolved_gas:
                transport_reason = GAS_OFF_REASON
            elif transient and case.gas_model != GasModel.Transport:
                transport_reason = "Gas transport runs in steady cases only; transient cases use the pressure plateau."
            plateau_reason = transport_reason if forced else (GAS_OFF_REASON if not case.dissolved_gas else "")
            self.plateau.set(not transport_shown, plateau_reason)
            self.transport.set(transport_shown, transport_reason)
            ui.set_text(self.transport_note, transport_reason)
            ui.show(self.transport_note, bool(transport_reason))

            fbns = result_form(app.config) == ResultForm.Fbns
            film_model = app.config.get("cavitated_film_model")
            shear = cavity_shear_text(film_model)
            if fbns and film_model == "FULL_FILM" and app.loaded_case is not None:
                shear += " (kept from the file; new cases give the bubble no shear)"
            ui.set_text(self.shear, shear)

        ui.show(self.advanced_group, advanced)
        if advanced:
            coupled = uses_coupled(case, pair)
            rows = self.conv_rows
            rows["force"].show(not transient and case.position == ShaftPosition.LoadBalance)
            rows["field_view"].show(not transient)
            rows["transport"].show(coupled)
            rows["motion"].show(transient)
            rows["motion_max"].show(transient)
            for row in rows.values():
                row.refresh()
            ui.show(self.time_group, transient)
            if transient:
                self.time_form.refresh()
            ui.set_text(self.solver_form, "Solver form: " + solver_form_text(case, pair))

        if self.hidden_shown != app.hidden_keys:
            self.hidden_shown = list(app.hidden_keys)
            dpg.configure_item(self.hidden_header, label="Settings in this file that the GUI does not show (kept on "
                                                         "save): %d" % len(app.hidden_keys))
            dpg.delete_item(self.hidden_list, children_only=True)
            if not app.hidden_keys:
                ui.text(self.hidden_list, "None.", color=theme.MUTED)
            for key in app.hidden_keys:
                dpg.add_text(key, bullet=True, parent=self.hidden_list)

        has_path = app.case_path is not None
        ui.show(self.command_none, not has_path)
        ui.show(self.command_text, has_path)
        ui.show(self.copy_button, has_path)
        if has_path:
            ui.set_text(self.command_text, app.command_line_for(app.case_path, case.cores))
        self.form.refresh()
