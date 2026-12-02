"""Fluid panel: oil-refrigerant pair, refrigerant content, surface roughness (port of src/gui/panel_fluid.cpp)."""

from __future__ import annotations

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui
from .case_status import Node
from .ui_widgets import CaseField, Option
from .units import UnitFamily

ROUGHNESS_HELP = ("RMS surface roughness Rq. Used only for the film thickness ratio Lambda = h_min / sigma, "
                  "sigma = sqrt(Rq_shaft^2 + Rq_bush^2); there is no contact model. Typical: 0.1 to 0.4 um.")


def is_example_only(pair) -> bool:
    """True when the pair header says it is example data only."""
    note = (pair.note + " " + pair.source).lower()
    return "synthetic" in note or "not for design" in note


def gas_phase_text(pair) -> str:
    """Read-only description of the pair's gas-phase block."""
    if not pair.has_gas_phase:
        return "none: pressure plateau only (no gas transport)"
    return {"R410A": "R410A real-fluid model", "PROPANE": "Propane, ideal gas",
            "AIR": "Air, ideal gas"}.get(pair.solver_species, "-")


class FluidPanel:
    """Pair choice, refrigerant content, roughness; Advanced: fluid properties at ambient."""

    def __init__(self, app, parent):
        self.app = app
        units = app.units()
        changed = app.mark_changed
        refresh = app.request_refresh
        form = self.form = ui.Form(parent)

        # Pair
        row = form.label("Oil-refrigerant pair",
                         "Oil and dissolved refrigerant with their property tables (fluid directory).")
        self.pair_combo = dpg.add_combo([], parent=row.cell, width=-1, callback=self._pair_chosen)
        self.pair_labels: dict[str, str] = {}   # combo label -> pair id
        row = form.label("")
        button = dpg.add_button(label="Open fluid library...", parent=row.cell,
                                callback=lambda: app._set_flag("show_fluid_library", True))
        ui.item_tooltip(button, "View, edit, copy or add oil-refrigerant pairs and their tables.")

        self.error_row = form.label("")
        self.error_text = ui.text(self.error_row.cell, "", color=theme.RISK_HIGH, wrap=True)
        self.note_row = form.label("Note")
        _, self.note_text = ui.aligned_text(self.note_row.cell, "")
        self.source_row = form.label("Source", "Where the property data come from.")
        _, self.source_text = ui.aligned_text(self.source_row.cell, "", color=theme.MUTED)
        self.gas_row = form.label("Gas phase", "Data of the released refrigerant gas, needed for gas transport. "
                                               "Edit it in the fluid library.")
        _, self.gas_text = ui.aligned_text(self.gas_row.cell, "", color=theme.MUTED)

        # Refrigerant content: radio buttons that wrap in a narrow panel instead of running past its edge.
        row = form.label("Refrigerant content", "Mass fraction of refrigerant dissolved in the oil.")
        self.saturated = ui.RadioRow(
            row.cell,
            [Option(True, "Saturated at ambient pressure",
                    "Content at which the oil is in equilibrium with the refrigerant at the ambient pressure "
                    "and temperature."),
             Option(False, "Given", "Enter the content directly.")],
            lambda: app.case.saturated, self._set_saturated, changed, wrap=True, change_only=True)
        content = CaseField(app, "content")
        self.given_content = form.number("Given content", "Refrigerant mass fraction in the oil. Typical: 5 to 30 wt%.",
                                         "fluid.content", content.get, content.set, UnitFamily.Content, units,
                                         changed, on_unit_change=refresh)
        self.content_used = form.value("Content used", "Content the run uses, at the ambient pressure and temperature.",
                                       self._content_used)

        # Roughness
        rq_shaft = CaseField(app, "roughness_shaft")
        rq_bush = CaseField(app, "roughness_bush")
        form.number("Surface roughness Rq, shaft", ROUGHNESS_HELP, "fluid.rq_shaft", rq_shaft.get, rq_shaft.set,
                    UnitFamily.SmallLength, units, changed, on_unit_change=refresh)
        form.number("Surface roughness Rq, bush", ROUGHNESS_HELP, "fluid.rq_bush", rq_bush.get, rq_bush.set,
                    UnitFamily.SmallLength, units, changed, on_unit_change=refresh)

        # Range
        self.out_of_range_row = form.label("Table range")
        _, self.out_of_range_text = ui.aligned_text(
            self.out_of_range_row.cell, "The ambient state is outside the fluid table; properties are clamped to "
                                        "the table ends.", color=theme.RISK_MEDIUM)
        self.allow_row = form.label("")
        self.allow_checkbox = dpg.add_checkbox(label="Run outside the table range (results marked)",
                                               parent=self.allow_row.cell, callback=self._allow_toggled)
        ui.item_tooltip(self.allow_checkbox,
                        "Accept the clamped properties. The results are marked as outside the table range.")
        self.in_range_row = form.label("Table range")
        _, self.in_range_text = ui.aligned_text(self.in_range_row.cell, "Within the table range.",
                                                color=theme.RISK_LOW)

        # Advanced: properties at ambient
        self.viscosity = form.value("Viscosity at ambient",
                                    "Dynamic viscosity at the ambient temperature and the content used.",
                                    lambda: ui.format_value(app.estimates.viscosity, UnitFamily.Viscosity,
                                                            app.units(), "fluid.viscosity"))
        self.density = form.value("Density at ambient", "Liquid density, linear law of the pair.",
                                  lambda: "%.1f kg/m3" % app.current_pair.density(app.case.ambient_temperature))
        self.p_sat = form.value("Saturation pressure",
                                "Pressure below which dissolved refrigerant comes out of solution, at the content "
                                "used and the ambient temperature.",
                                lambda: ui.format_value(app.estimates.saturation_pressure, UnitFamily.Pressure,
                                                        app.units(), "est.p_sat"))
        self.p_vap = form.value("Oil vapour pressure", "Pressure at which the oil itself boils (vapour cavitation, VC).",
                                lambda: ui.format_value(app.current_pair.oil_vapour_pressure, UnitFamily.Pressure,
                                                        app.units(), "fluid.p_vap"))
        self.advanced_rows = [self.viscosity, self.density, self.p_sat, self.p_vap]

    # Callbacks -----------------------------------------------------------------

    def _pair_chosen(self, sender, label, user_data=None) -> None:
        pair_id = self.pair_labels.get(label, label)
        if pair_id == self.app.case.fluid_pair:
            return
        self.app.select_pair(pair_id)
        self.app.case.fluid_pair = pair_id
        self.app.mark_changed()

    def _set_saturated(self, saturated: bool) -> None:
        case = self.app.case
        case.saturated = saturated
        if not saturated and case.content <= 0.0:
            case.content = self.app.estimates.content

    def _allow_toggled(self, sender, value, user_data=None) -> None:
        self.app.allow_out_of_range = bool(value)
        self.app.refresh_derived()

    def _content_used(self) -> str:
        app = self.app
        units = app.units()
        return (ui.format_value(app.estimates.content, UnitFamily.Content, units, "fluid.content") + " at " +
                ui.format_value(app.case.ambient_pressure, UnitFamily.Pressure, units, "op.ambient_pressure") +
                ", " + ui.format_value(app.case.ambient_temperature, UnitFamily.Temperature, units,
                                       "op.ambient_temperature"))

    # Refresh ---------------------------------------------------------------------

    def refresh(self) -> None:
        """Pair list and texts, the rows shown for the pair state and the Advanced toggle."""
        app = self.app
        pair = app.current_pair
        pair_ok = app.pair_ok
        case = app.case

        # Pair combo: the loaded pair shows its display name.
        labels = []
        self.pair_labels = {}
        for pair_id in app.pair_ids:
            label = pair.name if (pair_id == case.fluid_pair and pair_ok and pair.name) else pair_id
            labels.append(label)
            self.pair_labels[label] = pair_id
        if not labels:
            labels = ["No pairs in the fluid directory."]
        preview = case.fluid_pair or "(choose a pair)"
        if pair_ok and pair.name:
            preview = pair.name
        dpg.configure_item(self.pair_combo, items=labels)
        ui.set_value_quiet(self.pair_combo, preview)

        self.error_row.show(bool(app.pair_error))
        ui.set_text(self.error_text, "Cannot load the pair: " + app.pair_error)
        has_note = not app.pair_error and pair_ok and bool(pair.note)
        self.note_row.show(has_note)
        if has_note:
            ui.set_text(self.note_text, pair.note, theme.RISK_MEDIUM if is_example_only(pair) else theme.TEXT)
        has_source = not app.pair_error and pair_ok and bool(pair.source)
        self.source_row.show(has_source)
        ui.set_text(self.source_text, pair.source)
        self.gas_row.show(pair_ok)
        if pair_ok:
            ui.set_text(self.gas_text, gas_phase_text(pair))

        self.saturated.refresh()
        self.given_content.show(not case.saturated)
        self.content_used.show(pair_ok)

        in_range = app.estimates.fluid_in_range
        self.out_of_range_row.show(pair_ok and not in_range)
        self.allow_row.show(pair_ok and not in_range)
        ui.set_value_quiet(self.allow_checkbox, app.allow_out_of_range)
        self.in_range_row.show(pair_ok and in_range)

        advanced = app.advanced[Node.Fluid.value]
        for row in self.advanced_rows:
            row.show(advanced and pair_ok)
        if pair_ok:
            self.form.refresh()
        else:
            for row in self.form.rows:
                if row not in self.advanced_rows and row is not self.content_used:
                    row.refresh()

    def frame(self) -> None:
        """Wraps "Given" to the next line when the value column is too narrow."""
        width = self.app.windows["case_setup"].value_column_width()
        self.saturated.update_layout(width)
