"""Boundary conditions panel: five named zones (port of src/gui/panel_boundaries.cpp).

A click lights the zone in the live views (`app.highlighted_zone`); a
double-click opens the zone's values in a pop-up.
"""

from __future__ import annotations

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui
from .case_model import AnalysisType
from .ui_widgets import CaseField
from .units import UnitFamily

ZONE_COUNT = 5
ZONE_NAMES = ("Bearing ends", "Oil feed", "Shaft surface", "Bearing surface", "Housing outer surface")
ZONE_HELP = (
    "Both axial ends of the film: open to the ambient pressure.",
    "Feed hole or groove: oil supplied above the ambient pressure.",
    "Shaft surface in the film: heat flows into the shaft and from it to the ambient (thermal analysis).",
    "Bore surface in the film: heat conducts into the housing (thermal analysis).",
    "Outside of the housing: heat transfer to the ambient (thermal analysis).",
)


def is_thermal_zone(zone: int) -> bool:
    """Zones 2..4 matter only with thermal analysis."""
    return zone >= 2


class BoundariesPanel:
    """Zone list with one-line summaries; double-click opens a pop-up with the zone's values."""

    def __init__(self, app, parent):
        self.app = app
        self.parent = parent
        ui.text(parent, "Click a zone to light it in the live view; double-click to edit its values.",
                color=theme.MUTED, wrap=True)
        self.table_group = dpg.add_group(parent=parent)  # tables report no rectangle; the group does
        self.table = dpg.add_table(parent=self.table_group, header_row=False, policy=dpg.mvTable_SizingStretchProp,
                                   row_background=True)
        dpg.add_table_column(parent=self.table, init_width_or_weight=0.32, width_stretch=True)
        dpg.add_table_column(parent=self.table, init_width_or_weight=0.68, width_stretch=True)
        self.selectables = []
        self.summaries = []
        for zone in range(ZONE_COUNT):
            with dpg.table_row(parent=self.table):
                selectable = dpg.add_selectable(label=ZONE_NAMES[zone], span_columns=True, user_data=zone,
                                                callback=self._zone_clicked)
                summary = ui.text(dpg.last_container(), "", wrap=True)
            ui.item_tooltip(selectable, ZONE_HELP[zone])
            with dpg.item_handler_registry() as handlers:
                dpg.add_item_double_clicked_handler(callback=lambda s, a, u: self.open_zone(u), user_data=zone)
            dpg.bind_item_handler_registry(selectable, handlers)
            self.selectables.append(selectable)
            self.summaries.append(summary)
        self.build_popup()
        self.popup_zone = -1

    # Pop-up -------------------------------------------------------------------

    def build_popup(self) -> None:
        """Pop-up "Zone values" with one form per zone (only the open zone's form is shown)."""
        app = self.app
        units = app.units()
        changed = app.mark_changed
        refresh = app.request_refresh
        font = ui.font_size()
        self.popup = dpg.add_window(label="Zone values", popup=True, show=False, no_title_bar=True,
                                    width=int(font * 30.0), height=10, no_resize=True, no_move=True,
                                    no_saved_settings=True, no_open_over_existing_popup=False)
        self.popup_content = dpg.add_group(parent=self.popup)
        content = self.popup_content
        self.popup_title = ui.text(content, "")
        dpg.add_separator(parent=content)
        self.popup_warning = ui.text(content, "Thermal analysis is off; these values are not used.",
                                     color=theme.RISK_MEDIUM)
        self.zone_forms: list[ui.Form] = []

        def number(form, label, help_text, field_id, path, family, fmt="%.6g"):
            f = CaseField(app, path)
            return form.number(label, help_text, field_id, f.get, f.set, family, units, changed, fmt, refresh)

        # 0: bearing ends (read-only, follow the operating conditions)
        form = ui.Form(content)
        form.value("Pressure", "Ambient pressure (Operating conditions).",
                   lambda: self._pressure(app.case.ambient_pressure))
        form.value("Inflow temperature", "Ambient temperature (Operating conditions).",
                   lambda: self._temperature(app.case.ambient_temperature))
        self.zone_forms.append(form)
        # 1: oil feed
        form = ui.Form(content)
        number(form, "Supply overpressure", "Feed pressure above ambient. Typical: 0 to 1 bar.",
               "bc.supply_overpressure", "feed.supply_overpressure", UnitFamily.Pressure)
        form.checkbox("Supply temperature same as ambient", "Oil is supplied at the ambient temperature.",
                      lambda: app.case.feed.supply_temperature < 0.0, self._set_supply_ambient, changed)
        self.supply_temperature = number(form, "Supply temperature", "Temperature of the supplied oil.",
                                         "bc.supply_temperature", "feed.supply_temperature", UnitFamily.Temperature)
        turns = CaseField(app, "feed.turns_with_shaft")
        self.feed_turns = form.checkbox("Feed hole turns with the shaft",
                                        "The feed is in the shaft and rotates with it (transient only).",
                                        turns.get, turns.set, changed)
        self.zone_forms.append(form)
        # 2: shaft surface
        form = ui.Form(content)
        number(form, "Heat transfer coefficient to ambient",
               "From the exposed shaft to the ambient. Typical: 200 to 1000 W/(m2 K).", "bc.htc",
               "housing.shaft_heat_transfer", UnitFamily.HeatTransfer)
        number(form, "Exposed area ratio", "Exposed shaft area per film area. 1 = equal areas.",
               "bc.shaft_area_ratio", "housing.shaft_area_ratio", UnitFamily.Fixed, "%.4g")
        self.zone_forms.append(form)
        # 3: bearing surface
        form = ui.Form(content)
        number(form, "Housing conductivity", "Thermal conductivity of the bearing housing. Steel: 15 to 50.",
               "bc.conductivity", "housing.conductivity", UnitFamily.Conductivity)
        self.zone_forms.append(form)
        # 4: housing outer surface
        form = ui.Form(content)
        form.checkbox("Default outer diameter", "Housing outer diameter = 1.1 x D.",
                      lambda: app.case.housing.outer_diameter <= 0.0, self._set_default_diameter, changed)
        self.housing_diameter = number(form, "Housing outer diameter", "Outer diameter of the housing.",
                                       "bc.housing_diameter", "housing.outer_diameter", UnitFamily.Length)
        number(form, "Heat transfer coefficient", "From the housing outside to the ambient. Typical: 20 to 100.",
               "bc.htc", "housing.outer_heat_transfer", UnitFamily.HeatTransfer)
        self.zone_forms.append(form)
        self.popup_note = ui.text(content, "These follow the operating conditions; change them there.",
                                  color=theme.MUTED, wrap=True)

    def _set_supply_ambient(self, same_as_ambient: bool) -> None:
        case = self.app.case
        case.feed.supply_temperature = -1.0 if same_as_ambient else case.ambient_temperature

    def _set_default_diameter(self, use_default: bool) -> None:
        case = self.app.case
        case.housing.outer_diameter = 0.0 if use_default else 1.1 * case.bearing_diameter

    def open_zone(self, zone: int, at=None) -> None:
        """Opens the zone's values: at the mouse, or at `at` (screen position)."""
        self.app.highlighted_zone = zone
        self.popup_zone = zone
        self.app.request_refresh()
        pos = at if at is not None else dpg.get_mouse_pos(local=False)
        dpg.configure_item(self.popup, pos=(int(pos[0]), int(pos[1])), show=True)
        self.refresh_popup()

    # Formatting ---------------------------------------------------------------

    def _pressure(self, si: float) -> str:
        return ui.format_value(si, UnitFamily.Pressure, self.app.units(), "op.ambient_pressure")

    def _temperature(self, si: float) -> str:
        return ui.format_value(si, UnitFamily.Temperature, self.app.units(), "op.ambient_temperature")

    def _heat_transfer(self, si: float) -> str:
        return ui.format_value(si, UnitFamily.HeatTransfer, self.app.units(), "bc.htc")

    def summaries_text(self) -> list[str]:
        """One-line summary per zone."""
        case = self.app.case
        units = self.app.units()
        supply_temperature = ("ambient (" + self._temperature(case.ambient_temperature) + ")"
                              if case.feed.supply_temperature < 0.0 else self._temperature(case.feed.supply_temperature))
        return [
            "pressure = ambient (" + self._pressure(case.ambient_pressure) + "); oil entering at ambient temperature",
            "supply pressure = ambient + " + ui.format_value(case.feed.supply_overpressure, UnitFamily.Pressure, units,
                                                              "bc.supply_overpressure") +
            "; supply temperature " + supply_temperature,
            "heat transfer to ambient, " + self._heat_transfer(case.housing.shaft_heat_transfer),
            "housing conduction, k = " + ui.format_value(case.housing.conductivity, UnitFamily.Conductivity, units,
                                                         "bc.conductivity"),
            "heat transfer to ambient, " + self._heat_transfer(case.housing.outer_heat_transfer) + "; outer diameter " +
            (ui.format_value(case.housing.outer_diameter, UnitFamily.Length, units, "bc.housing_diameter")
             if case.housing.outer_diameter > 0.0 else "default"),
        ]

    # Callbacks and refresh ----------------------------------------------------------

    def _zone_clicked(self, sender, value, zone: int) -> None:
        self.app.highlighted_zone = zone
        self.app.request_refresh()

    def refresh(self) -> None:
        """Zone summaries, highlight and the open pop-up's values."""
        case = self.app.case
        summaries = self.summaries_text()
        for zone in range(ZONE_COUNT):
            muted = is_thermal_zone(zone) and not case.thermal
            dpg.bind_item_theme(self.selectables[zone], theme.text_color_theme(theme.MUTED) if muted else 0)
            ui.set_value_quiet(self.selectables[zone], self.app.highlighted_zone == zone)
            if muted:
                ui.set_text(self.summaries[zone], "thermal analysis off", theme.MUTED)
            else:
                ui.set_text(self.summaries[zone], summaries[zone], theme.TEXT)
        if dpg.is_item_shown(self.popup):
            self.refresh_popup()

    def refresh_popup(self) -> None:
        """Shows the open zone's form."""
        zone = self.popup_zone
        if not 0 <= zone < ZONE_COUNT:
            return
        case = self.app.case
        ui.set_text(self.popup_title, ZONE_NAMES[zone])
        ui.show(self.popup_warning, is_thermal_zone(zone) and not case.thermal)
        for index, form in enumerate(self.zone_forms):
            ui.show(form.table, index == zone)
        self.supply_temperature.show(case.feed.supply_temperature >= 0.0)
        self.feed_turns.show(case.analysis == AnalysisType.Transient)
        self.housing_diameter.show(case.housing.outer_diameter > 0.0)
        self.zone_forms[zone].refresh()
        ui.show(self.popup_note, zone == 0)

    def frame(self) -> None:
        """Screenshot step with a zone open; the pop-up height follows its content."""
        app = self.app
        if app.screenshot_zone_popup >= 0 and not dpg.is_item_shown(self.popup):
            x, y = dpg.get_item_rect_min(self.table_group)
            h = dpg.get_item_rect_size(self.table_group)[1]
            if h > 0:
                self.open_zone(app.screenshot_zone_popup, at=(x, y + h + 6.0 * theme.dpi_scale()))
        if dpg.is_item_shown(self.popup):
            height = dpg.get_item_rect_size(self.popup_content)[1]
            if height > 0:
                wanted = int(height + 2 * 10.0 * theme.dpi_scale())
                if dpg.get_item_height(self.popup) != wanted:
                    dpg.configure_item(self.popup, height=wanted)
        elif app.screenshot_step < 0 and self.popup_zone >= 0 and app.screenshot_zone_popup < 0:
            self.popup_zone = -1
