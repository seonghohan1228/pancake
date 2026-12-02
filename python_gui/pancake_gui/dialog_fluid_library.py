"""Fluid library dialog (port of src/gui/dialog_fluid_library.cpp).

Lists the oil-refrigerant pairs of the fluid directory, edits a pair's header
and its table (in the file units of solution.csv), saves it through the
solver's loader, and plots what the solver will read.
"""

from __future__ import annotations

import copy
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui, win_util
from .fluid_library import FluidPair, SolutionRow, parse_pasted_rows, read_solution_rows
from .ui_widgets import Option
from .units import UnitFamily

try:
    from .results_tabs import series_theme  # shared plot-series themes of the results port
except ImportError:  # pragma: no cover
    series_theme = None


def is_synthetic_note(note: str) -> bool:
    """True when a pair note marks synthetic example data."""
    lower = note.lower()
    return "synthetic" in lower or "not for design" in lower


def pair_is_synthetic(root: Path, pair_id: str) -> bool:
    """Reads only the note line of <root>/<id>/pair.txt (cheap, no table parse)."""
    try:
        lines = (Path(root) / pair_id / "pair.txt").read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return False
    return any(line.lstrip(" \t").startswith("note") and is_synthetic_note(line) for line in lines)


def valid_id(pair_id: str) -> bool:
    """A pair id is a folder name: letters, digits, '_', '-', '.'."""
    if not pair_id or pair_id in (".", ".."):
        return False
    return re.fullmatch(r"[A-Za-z0-9_.\-]+", pair_id) is not None


@dataclass
class LibraryEditor:
    """Editor state of the dialog (purely visual; the case only sees saved pairs)."""

    editing_id: str = ""                  # pair shown on the right; empty = none
    is_new: bool = False                  # not yet written to the fluid directory
    modified: bool = False
    pair: FluidPair = field(default_factory=FluidPair)          # header being edited
    rows: list[SolutionRow] = field(default_factory=list)       # table being edited (file units)
    plotted: FluidPair = field(default_factory=FluidPair)       # last version accepted by the solver's loader
    plotted_ok: bool = False
    message: str = ""
    message_error: bool = False
    listed: list[str] | None = None       # pair ids the synthetic flags were read for
    synthetic: dict[str, bool] = field(default_factory=dict)
    # Cached saturation curve of `plotted` at the case ambient temperature.
    curve_key: str = ""
    curve_content: list[float] = field(default_factory=list)
    curve_pressure: list[float] = field(default_factory=list)


class TextRow(ui.FormRow):
    """Form row: label + text input bound to an attribute of the edited pair."""

    def __init__(self, form: ui.Form, label: str, help_text: str, owner, name: str, on_change):
        super().__init__(form, label, help_text)
        self.owner, self.name, self.on_change = owner, name, on_change
        self.input = dpg.add_input_text(parent=self.cell, width=-1, callback=self._edited)

    def _edited(self, sender, value, user_data=None) -> None:
        setattr(self.owner(), self.name, value)
        self.on_change()

    def refresh(self) -> None:
        ui.set_value_quiet(self.input, getattr(self.owner(), self.name))


class FluidLibraryDialog:
    """Floating window "Fluid library": pair list on the left, the edited pair on the right."""

    def __init__(self, app, window):
        self.app = app
        self.window = window
        self.state = LibraryEditor()
        font = ui.font_size()
        scale = theme.dpi_scale()
        with dpg.group(parent=window, horizontal=True):
            _, self.root_text = ui.aligned_text(dpg.last_container(), "", wrap=False)
            button = dpg.add_button(label="Open folder", callback=lambda: self._open_folder())
        ui.item_tooltip(button, "Each pair is a folder with pair.txt (header) and solution.csv (table). The folder "
                                "can be changed in Settings.")
        self.message = ui.text(window, "", wrap=True)
        dpg.add_separator(parent=window)

        with dpg.group(parent=window, horizontal=True):
            self.left = dpg.add_child_window(width=int(16.0 * font), border=True)
            self.right = dpg.add_child_window(border=False)

        # ---- Left: pairs -------------------------------------------------------
        left = self.left
        dpg.add_text("Oil-refrigerant pairs", parent=left)
        button = dpg.add_button(label="Refresh", parent=left, callback=lambda: self._refresh_list())
        ui.item_tooltip(button, "Read the fluid directory again.")
        dpg.add_separator(parent=left)
        self.pair_list = dpg.add_group(parent=left)
        self.pair_list_key = None
        dpg.add_separator(parent=left)
        dpg.add_text("New pair", parent=left)
        self.new_name = dpg.add_input_text(parent=left, width=-1, default_value="my_pair")
        ui.item_tooltip(self.new_name, "Folder name of the new pair (letters, digits, _ - .).")
        with dpg.group(parent=left, horizontal=True):
            new_button = dpg.add_button(label="New", callback=lambda: self._new_pair())
            import_button = dpg.add_button(label="Import CSV...", callback=lambda: self._import_csv())
        ui.item_tooltip(new_button, "Start an empty pair; nothing is written until Save.")
        ui.item_tooltip(import_button, "Start a new pair from a CSV in solution.csv format: content [kg/kg], "
                                       "temperature [degC], saturation pressure [MPa abs], viscosity [mm2/s].")
        dpg.add_spacer(parent=left, height=int(4 * scale))
        dpg.add_text("Copy selected as", parent=left)
        self.copy_name = dpg.add_input_text(parent=left, width=-1)
        self.copy_button = dpg.add_button(label="Copy", parent=left, callback=lambda: self._copy_pair())
        ui.item_tooltip(self.copy_button, "Copy the selected pair folder under a new name, e.g. to edit a variant.")

        # ---- Right: the pair being edited --------------------------------------
        right = self.right
        self.none_text = ui.text(right, "No pair selected. Create one with New or Import CSV.", color=theme.MUTED)
        self.editor = dpg.add_group(parent=right)
        editor = self.editor
        with dpg.group(parent=editor, horizontal=True):
            self.heading = ui.strong_text(dpg.last_container(), "")
            self.synthetic_text = ui.text(dpg.last_container(), "Synthetic example data, not for design.",
                                          color=theme.RISK_MEDIUM)
        self.build_header(editor)
        self.build_table(editor)
        self.build_plots(editor)

    # =========================================================================
    # Builders
    # =========================================================================

    def build_header(self, parent) -> None:
        """Collapsing header "Header": names, density law, vapour pressure, heat data, gas phase."""
        units = self.app.units()
        header = dpg.add_collapsing_header(label="Header", parent=parent, default_open=True)

        def pair():
            return self.state.pair

        modified = self._modified
        form = self.header_form = ui.Form(header)
        TextRow(form, "Name", "Name shown in the case pair list.", pair, "name", modified)
        TextRow(form, "Oil", "Oil, e.g. grade and base stock.", pair, "oil", modified)
        TextRow(form, "Refrigerant", "Refrigerant dissolved in the oil.", pair, "refrigerant", modified)
        TextRow(form, "Source", "Where the data come from (measurement, paper, supplier sheet).", pair, "source",
                modified)
        TextRow(form, "Note", "Any limitation, e.g. 'example only, not for design'.", pair, "note", modified)

        def number(label, help_text, field_id, name, family):
            return form.number(label, help_text, field_id, lambda: getattr(pair(), name),
                               lambda value: setattr(pair(), name, value), family, units, modified,
                               on_unit_change=self.app.request_refresh)
        number("Density at 0 degC [kg/m3]", "Liquid density at 0 degC; the density is linear in temperature. "
                                            "Typical oil: 850 to 1000 kg/m3.", "fluid_lib.rho0", "density_intercept",
               UnitFamily.Fixed)
        number("Density slope [kg/(m3 K)]", "Change of density per kelvin, negative. Typical: -0.6 to -0.75.",
               "fluid_lib.rho_slope", "density_slope", UnitFamily.Fixed)
        number("Oil vapour pressure", "Pressure at which the oil itself boils (vaporous cavitation). Typical: a few "
                                      "hundred Pa.", "fluid_lib.p_vap", "oil_vapour_pressure", UnitFamily.Pressure)
        number("Specific heat [J/(kg K)]", "Liquid specific heat. Typical oil: about 2000.", "fluid_lib.cp",
               "specific_heat", UnitFamily.Fixed)
        number("Thermal conductivity", "Liquid thermal conductivity. Typical oil: 0.13.", "fluid_lib.k",
               "thermal_conductivity", UnitFamily.Conductivity)

        self.gas_checkbox = dpg.add_checkbox(label="Gas-phase data (needed for gas transport)", parent=header,
                                             callback=self._gas_toggled)
        ui.item_tooltip(self.gas_checkbox, "Data of the released refrigerant gas. Without it the pair runs the "
                                           "pressure plateau only, which needs just the saturation pressure from "
                                           "the table.")
        self.gas_group = dpg.add_group(parent=header)
        gas = self.gas_form = ui.Form(self.gas_group)
        gas.combo("Gas model", "Which of the solver's gas models describes the released refrigerant.",
                  [Option("R410A", "R410A", "R410A: real-fluid equation of state."),
                   Option("PROPANE", "PROPANE", "Propane: ideal gas with the solver's built-in molar mass."),
                   Option("AIR", "AIR", "Air: ideal gas with the solver's built-in molar mass.")],
                  lambda: pair().solver_species, lambda value: setattr(pair(), "solver_species", value), modified)

        def gas_number(label, help_text, field_id, get, set, family):
            return gas.number(label, help_text, field_id, get, set, family, units, modified,
                              on_unit_change=self.app.request_refresh)
        gas_number("Free-gas viscosity", "Dynamic viscosity of the released gas, used with gas transport. 0 = not "
                                         "given. Typical: 1e-5 Pa s.", "fluid_lib.mu_gas",
                   lambda: pair().gas_viscosity, lambda v: setattr(pair(), "gas_viscosity", v), UnitFamily.Viscosity)
        self.cv_row = gas_number(
            "Gas heat capacity c_v [J/(kg K)] (optional)",
            "Constant-volume heat capacity of the ideal gas; overrides the solver's default. 0 = solver default.",
            "fluid_lib.cv_gas", lambda: max(pair().gas_heat_capacity_cv, 0.0),
            lambda v: setattr(pair(), "gas_heat_capacity_cv", v if v > 0.0 else -1.0), UnitFamily.Fixed)
        gas_number("Free-gas thermal conductivity", "Thermal conductivity of the released gas, for thermal gas "
                                                    "release.", "fluid_lib.k_gas",
                   lambda: pair().gas_thermal_conductivity, lambda v: setattr(pair(), "gas_thermal_conductivity", v),
                   UnitFamily.Conductivity)
        gas_number("Dissolved heat capacity [J/(kg K)]", "Heat capacity of the dissolved refrigerant, for thermal gas "
                                                         "release. 0 = not given.", "fluid_lib.cp_dissolved",
                   lambda: max(pair().dissolved_heat_capacity, 0.0),
                   lambda v: setattr(pair(), "dissolved_heat_capacity", v if v > 0.0 else -1.0), UnitFamily.Fixed)
        gas_number("Desorption energy [J/kg]", "Energy taken up when dissolved refrigerant comes out of solution "
                                               "(u_gas - u_dissolved), for thermal gas release. 0 = not given.",
                   "fluid_lib.desorption",
                   lambda: pair().desorption_energy if math.isfinite(pair().desorption_energy) else 0.0,
                   lambda v: setattr(pair(), "desorption_energy", v if v != 0.0 else math.nan), UnitFamily.Fixed)
        self.caloric_note = ui.text(self.gas_group, "Thermal gas release needs the dissolved heat capacity and the "
                                                    "desorption energy; the gas conductivity and c_v are saved with "
                                                    "them.", color=theme.MUTED, wrap=True)

    def build_table(self, parent) -> None:
        """Collapsing header "Table (solution.csv)": row editor, Save and Revert."""
        font = ui.font_size()
        header = dpg.add_collapsing_header(label="Table (solution.csv)", parent=parent, default_open=True)
        ui.text(header, "Each content curve lists the temperature at which that content is saturated at the given "
                        "pressure p_sat, with the viscosity there. Pure-oil rows (content 0) leave p_sat blank.",
                color=theme.MUTED, wrap=True)
        with dpg.group(parent=header, horizontal=True):
            dpg.add_button(label="Add row", callback=lambda: self._add_row())
            sort = dpg.add_button(label="Sort", callback=lambda: self._sort_rows())
            paste = dpg.add_button(label="Paste from Excel", callback=lambda: self._paste_rows())
            _, self.row_count = ui.aligned_text(dpg.last_container(), "", color=theme.MUTED, wrap=False)
        ui.item_tooltip(sort, "Sort by content, then temperature.")
        ui.item_tooltip(paste, "Replace the rows with four columns copied from a spreadsheet, in the units of the "
                               "column titles. A header line is allowed.")
        self.table = dpg.add_table(parent=header, header_row=True, row_background=True, borders_innerH=True,
                                   borders_outerH=True, borders_innerV=True, borders_outerV=True, scrollY=True,
                                   freeze_rows=1, policy=dpg.mvTable_SizingStretchProp, height=int(14.0 * font),
                                   clipper=True)
        for label in ("Content [kg/kg]", "Temperature [degC]", "p_sat [MPa abs]", "Viscosity [mm2/s]"):
            dpg.add_table_column(label=label, parent=self.table, width_stretch=True)
        dpg.add_table_column(label="", parent=self.table, width_fixed=True, init_width_or_weight=1.6 * font)
        self.rows_shown_key = None
        with dpg.group(parent=header, horizontal=True):
            save = ui.primary_button(dpg.last_container(), "Save", self._save, width=int(7.0 * font))
            revert = dpg.add_button(label="Revert", width=int(7.0 * font), callback=lambda: self._revert())
        ui.item_tooltip(save, "Write pair.txt and solution.csv, then read them back with the solver's loader.")
        ui.item_tooltip(revert, "Discard the edits and read the saved files again.")

    def build_plots(self, parent) -> None:
        """Collapsing header "Plots": viscosity vs temperature and saturation pressure vs content."""
        font = ui.font_size()
        header = dpg.add_collapsing_header(label="Plots", parent=parent, default_open=True)
        self.case_range_text = ui.text(header, "The case state (ambient temperature, content) lies outside this "
                                               "table; properties are taken at the table edge.",
                                       color=theme.RISK_MEDIUM)
        self.no_plot_text = ui.text(header, "Plots appear after the pair loads or saves without errors.",
                                    color=theme.MUTED)
        self.plots = dpg.add_group(parent=header, horizontal=True)
        height = int(18.0 * font)
        self.viscosity_plot = dpg.add_plot(label="Viscosity vs temperature", parent=self.plots, width=300,
                                           height=height, no_box_select=True)
        dpg.add_plot_legend(parent=self.viscosity_plot, location=dpg.mvPlot_Location_NorthEast)
        self.viscosity_x = dpg.add_plot_axis(dpg.mvXAxis, label="Temperature [degC]", parent=self.viscosity_plot,
                                             auto_fit=True)
        self.viscosity_y = dpg.add_plot_axis(dpg.mvYAxis, label="Kinematic viscosity [mm2/s]",
                                             parent=self.viscosity_plot, auto_fit=True, scale=dpg.mvPlotScale_Log10)
        self.p_sat_plot = dpg.add_plot(label="Saturation pressure", parent=self.plots, width=300, height=height,
                                       no_box_select=True)
        dpg.add_plot_legend(parent=self.p_sat_plot, location=dpg.mvPlot_Location_NorthWest)
        self.p_sat_x = dpg.add_plot_axis(dpg.mvXAxis, label="Refrigerant content [wt%]", parent=self.p_sat_plot)
        self.p_sat_y = dpg.add_plot_axis(dpg.mvYAxis, label="Saturation pressure [bar, abs]", parent=self.p_sat_plot)
        self.plot_note = ui.text(header, "", color=theme.MUTED)
        self.plot_key = None

    # =========================================================================
    # Pair loading
    # =========================================================================

    def root(self) -> Path:
        """Fluid directory shown and edited."""
        return self.app.fluid_root()

    def _set_message(self, text: str, error: bool) -> None:
        self.state.message = text
        self.state.message_error = error
        self.app.request_refresh()

    def _modified(self) -> None:
        self.state.modified = True
        self.app.request_refresh()

    def open_pair(self, pair_id: str) -> None:
        """Loads a pair into the editor; a table the solver rejects still opens for repair."""
        s = self.state
        s.editing_id = pair_id
        s.is_new = False
        s.modified = False
        s.plotted_ok = False
        s.curve_key = ""
        loaded, error = self.app.library.load(pair_id)
        if loaded is not None and not error:
            loaded.id = pair_id
            s.pair = loaded
            s.plotted = copy.deepcopy(loaded)
            s.plotted_ok = True
            rows, row_error = read_solution_rows(loaded.table_file or (self.root() / pair_id / "solution.csv"))
            s.rows = rows
            if row_error:
                self._set_message("Table: " + row_error, True)
            else:
                s.message = ""
        else:
            s.pair = loaded if loaded is not None else FluidPair()
            s.pair.id = pair_id
            s.rows, _ = read_solution_rows(self.root() / pair_id / "solution.csv")
            self._set_message("The solver's loader rejected this pair: " + error, True)
        dpg.set_value(self.copy_name, pair_id + "_copy")
        self.rows_shown_key = None
        self.app.request_refresh()

    def start_new(self, pair_id: str, rows: list[SolutionRow]) -> None:
        """Starts an unsaved pair in the editor."""
        s = self.state
        s.editing_id = pair_id
        s.is_new = True
        s.modified = True
        s.pair = FluidPair()
        s.pair.id = pair_id
        s.pair.name = pair_id
        s.rows = rows
        s.plotted_ok = False
        s.curve_key = ""
        self.rows_shown_key = None
        self.app.request_refresh()

    def _exists(self, pair_id: str) -> bool:
        return pair_id in self.app.pair_ids

    # =========================================================================
    # Callbacks
    # =========================================================================

    def _open_folder(self) -> None:
        root = self.root()
        try:
            root.mkdir(parents=True, exist_ok=True)
        except OSError:
            pass
        win_util.open_in_shell(root)

    def _refresh_list(self) -> None:
        self.app.refresh_pairs()
        self.state.listed = None

    def _new_pair(self) -> None:
        pair_id = dpg.get_value(self.new_name)
        if not valid_id(pair_id):
            self._set_message("Use letters, digits, _ - . for the pair name.", True)
        elif self._exists(pair_id):
            self._set_message("A pair named '" + pair_id + "' already exists.", True)
        else:
            self.start_new(pair_id, [])
            self._set_message("New pair: fill in the header, paste the table, then Save.", False)

    def _import_csv(self) -> None:
        file = win_util.open_file_dialog("Solution tables (*.csv)\0*.csv\0All files\0*.*\0")
        if not file:
            return
        rows, error = read_solution_rows(file)
        if error:
            self._set_message("Import failed: " + error, True)
            return
        pair_id = Path(file).stem
        if not valid_id(pair_id) or self._exists(pair_id):
            pair_id = dpg.get_value(self.new_name)
        self.start_new(pair_id, rows)
        self._set_message("Imported %d rows into a new pair; fill in the header and Save." % len(rows), False)

    def _copy_pair(self) -> None:
        pair_id = dpg.get_value(self.copy_name)
        if not valid_id(pair_id):
            self._set_message("Use letters, digits, _ - . for the pair name.", True)
            return
        error = self.app.library.copy(self.state.editing_id, pair_id)
        if error:
            self._set_message("Copy failed: " + error, True)
            return
        self.app.refresh_pairs()
        self.open_pair(pair_id)
        self._set_message("Copied to '" + pair_id + "'.", False)

    def _gas_toggled(self, sender, value, user_data=None) -> None:
        self.state.pair.has_gas_phase = bool(value)
        self._modified()

    def _add_row(self) -> None:
        rows = self.state.rows
        rows.append(copy.copy(rows[-1]) if rows else SolutionRow())
        self.rows_shown_key = None
        self._modified()

    def _sort_rows(self) -> None:
        self.state.rows.sort(key=lambda row: (row.content, row.temperature_c))
        self.rows_shown_key = None
        self._modified()

    def _paste_rows(self) -> None:
        clipboard = win_util.get_clipboard_text()
        if not clipboard:
            self._set_message("The clipboard is empty.", True)
            return
        rows, error = parse_pasted_rows(clipboard)
        if error:
            self._set_message("Paste failed: " + error, True)
            return
        self.state.rows = rows
        self.rows_shown_key = None
        self.state.modified = True
        self._set_message("Pasted %d rows." % len(rows), False)

    def _delete_row(self, index: int) -> None:
        if 0 <= index < len(self.state.rows):
            del self.state.rows[index]
            self.rows_shown_key = None
            self._modified()

    def _cell_edited(self, sender, text: str, user_data) -> None:
        index, name, blank_is_nan = user_data
        if not 0 <= index < len(self.state.rows):
            return
        text = text.strip()
        if not text:
            if not blank_is_nan:
                return
            value = math.nan
        else:
            try:
                value = float(text)
            except ValueError:
                return
        setattr(self.state.rows[index], name, value)
        self.state.modified = True

    def _save(self) -> None:
        s = self.state
        s.pair.id = s.editing_id
        error = self.app.library.save(s.pair, s.rows)
        if error:
            self._set_message("Save failed or the solver's loader rejected the table: " + error, True)
            s.plotted_ok = False
        else:
            s.is_new = False
            s.modified = False
            s.curve_key = ""
            loaded, load_error = self.app.library.load(s.editing_id)
            s.plotted_ok = loaded is not None and not load_error
            if s.plotted_ok:
                s.plotted = loaded
            self._set_message("Saved '" + s.editing_id + "'; the solver's loader accepted the table.", False)
        self.app.refresh_pairs()
        if s.editing_id == self.app.case.fluid_pair:
            self.app.select_pair(s.editing_id)
            self.app.refresh_derived()

    def _revert(self) -> None:
        s = self.state
        if s.is_new:
            self.start_new(s.editing_id, [])
            self._set_message("Cleared the new pair.", False)
        else:
            self.open_pair(s.editing_id)
            self._set_message("Reverted to the saved files.", False)

    def _pair_clicked(self, sender, value, pair_id: str) -> None:
        self.open_pair(pair_id)

    # =========================================================================
    # Refresh
    # =========================================================================

    def refresh(self) -> None:
        """Pair list, editor and plots from the editor state (only while the dialog is open)."""
        app = self.app
        if not app.show_fluid_library:
            return
        s = self.state
        root = self.root()
        if s.listed != app.pair_ids:
            s.listed = list(app.pair_ids)
            s.synthetic = {pair_id: pair_is_synthetic(root, pair_id) for pair_id in app.pair_ids}
            self.pair_list_key = None
        if not s.editing_id and app.pair_ids:
            self.open_pair(app.case.fluid_pair if app.case.fluid_pair in app.pair_ids else app.pair_ids[0])

        ui.set_text(self.root_text, "Fluid directory: " + win_util.path_to_utf8(root))
        ui.set_text(self.message, s.message, theme.ERROR if s.message_error else theme.TEXT)
        ui.show(self.message, bool(s.message))
        self.refresh_pair_list()
        ui.enable(self.copy_button, not (s.is_new or not s.editing_id))

        has_pair = bool(s.editing_id)
        ui.show(self.none_text, not has_pair)
        ui.show(self.editor, has_pair)
        if not has_pair:
            return
        ui.set_text(self.heading, s.editing_id + (" *" if s.modified else ""))
        ui.show(self.synthetic_text, is_synthetic_note(s.pair.note))
        self.header_form.refresh()
        ui.set_value_quiet(self.gas_checkbox, s.pair.has_gas_phase)
        ui.show(self.gas_group, s.pair.has_gas_phase)
        if s.pair.has_gas_phase:
            self.cv_row.show(s.pair.solver_species != "R410A")
            self.gas_form.refresh()
            ui.show(self.caloric_note, not s.pair.has_caloric_data())
        ui.set_text(self.row_count, "%d rows" % len(s.rows))
        self.refresh_rows()
        self.refresh_plots()

    def refresh_pair_list(self) -> None:
        """Selectable list of pairs ((synthetic) in yellow, [case] marks the case's pair)."""
        app = self.app
        s = self.state
        key = (tuple(app.pair_ids), app.case.fluid_pair, s.editing_id, s.is_new,
               tuple(sorted(s.synthetic.items())))
        if key == self.pair_list_key:
            return
        self.pair_list_key = key
        dpg.delete_item(self.pair_list, children_only=True)
        for pair_id in app.pair_ids:
            synthetic = s.synthetic.get(pair_id, False)
            label = pair_id + ("  (synthetic)" if synthetic else "") + ("  [case]" if pair_id == app.case.fluid_pair
                                                                         else "")
            item = dpg.add_selectable(label=label, parent=self.pair_list, user_data=pair_id,
                                      default_value=pair_id == s.editing_id and not s.is_new,
                                      callback=self._pair_clicked)
            if synthetic:
                dpg.bind_item_theme(item, theme.text_color_theme(theme.RISK_MEDIUM))
                ui.item_tooltip(item, "Synthetic example data, not for design.")
        if s.is_new:
            item = dpg.add_selectable(label=s.editing_id + "  (new, not saved)", parent=self.pair_list,
                                      default_value=True)
            dpg.bind_item_theme(item, theme.text_color_theme(theme.MUTED))

    def refresh_rows(self) -> None:
        """Rebuilds the table rows when the row list changed."""
        s = self.state
        key = (id(s.rows), len(s.rows), s.editing_id)
        if key == self.rows_shown_key:
            return
        self.rows_shown_key = key
        for child in dpg.get_item_children(self.table, 1) or []:
            dpg.delete_item(child)
        for index, row in enumerate(s.rows):
            with dpg.table_row(parent=self.table):
                for name, blank_is_nan in (("content", False), ("temperature_c", False), ("pressure_mpa", True),
                                           ("viscosity_mm2s", False)):
                    value = getattr(row, name)
                    text = "" if (blank_is_nan and not math.isfinite(value)) else "%.6g" % value
                    dpg.add_input_text(default_value=text, width=-1, scientific=True,
                                       user_data=(index, name, blank_is_nan), callback=self._cell_edited)
                button = dpg.add_button(label="x", small=True, user_data=index,
                                        callback=lambda s_, a, u: self._delete_row(u))
                ui.item_tooltip(button, "Delete this row.")

    def refresh_plots(self) -> None:
        """Plots of the last version the solver's loader accepted."""
        app = self.app
        s = self.state
        case_pair = s.editing_id == app.case.fluid_pair
        ui.show(self.case_range_text, case_pair and not app.estimates.fluid_in_range)
        ui.show(self.no_plot_text, not s.plotted_ok)
        ui.show(self.plots, s.plotted_ok)
        ui.show(self.plot_note, s.plotted_ok and not case_pair)
        if not s.plotted_ok:
            return
        ui.set_text(self.plot_note, "Ambient lines and the case marker appear for the pair the case uses (%s)."
                    % (app.case.fluid_pair or "none"))
        shown = s.plotted
        t_amb = app.case.ambient_temperature
        key = (id(shown), shown.id, t_amb, case_pair, app.case.ambient_pressure, app.estimates.content,
               app.estimates.saturation_pressure)
        if key == self.plot_key:
            return
        self.plot_key = key

        # Viscosity vs temperature, one curve per content.
        dpg.delete_item(self.viscosity_y, children_only=True)
        table = shown.viscosity
        for content, curve in zip(table.axis, table.curves):
            xs = [point.x - 273.15 for point in curve]
            ys = [point.value * 1e6 for point in curve]
            series = dpg.add_line_series(xs, ys, label="%.3g wt%%" % (content * 100.0), parent=self.viscosity_y)
            if series_theme:
                dpg.bind_item_theme(series, series_theme(dpg.mvLineSeries, marker=dpg.mvPlotMarker_Circle,
                                                         marker_size=2.5))
        if case_pair:
            line = dpg.add_inf_line_series([t_amb - 273.15], label="Ambient temperature", parent=self.viscosity_y)
            if series_theme:
                dpg.bind_item_theme(line, series_theme(dpg.mvInfLineSeries, theme.MUTED, 1.0))

        # Saturation pressure vs content at the case ambient temperature (cached).
        curve_key = "%s|%.6g" % (shown.id, t_amb)
        if s.curve_key != curve_key:
            s.curve_key = curve_key
            s.curve_content, s.curve_pressure = [], []
            c_lo, c_hi = shown.content_min(), shown.content_max()
            samples = 60
            if c_hi > c_lo:
                for i in range(samples + 1):
                    c = c_lo + (c_hi - c_lo) * i / samples
                    try:
                        p = shown.saturation_pressure(c, t_amb)
                    except Exception:  # noqa: BLE001 - a point outside the table is skipped
                        continue
                    if math.isfinite(p.value):
                        s.curve_content.append(c * 100.0)
                        s.curve_pressure.append(p.value * 1e-5)
        dpg.configure_item(self.p_sat_plot, label="Saturation pressure at %.1f degC" % (t_amb - 273.15))
        dpg.delete_item(self.p_sat_y, children_only=True)
        data = ui.has_points(s.curve_content, s.curve_pressure)
        ui.fit_if(self.p_sat_x, data)
        ui.fit_if(self.p_sat_y, data)
        if not data:
            ui.empty_plot(self.p_sat_x, self.p_sat_y, "No saturation curve at this temperature")
        else:
            dpg.set_axis_limits_auto(self.p_sat_x)
            dpg.set_axis_limits_auto(self.p_sat_y)
        series = dpg.add_line_series(s.curve_content, s.curve_pressure, label="p_sat (case ambient temperature)",
                                     parent=self.p_sat_y)
        if series_theme:
            dpg.bind_item_theme(series, series_theme(dpg.mvLineSeries, theme.ACCENT, 2.0))
        if case_pair:
            line = dpg.add_inf_line_series([app.case.ambient_pressure * 1e-5], horizontal=True,
                                           label="Ambient pressure", parent=self.p_sat_y)
            if series_theme:
                dpg.bind_item_theme(line, series_theme(dpg.mvInfLineSeries, theme.MUTED, 1.5))
            e = app.estimates
            if math.isfinite(e.content) and math.isfinite(e.saturation_pressure):
                dark = (0.10, 0.11, 0.13, 1.0)
                point = dpg.add_scatter_series([e.content * 100.0], [e.saturation_pressure * 1e-5],
                                               label="Case content", parent=self.p_sat_y)
                if series_theme:
                    dpg.bind_item_theme(point, series_theme(dpg.mvScatterSeries, dark,
                                                            marker=dpg.mvPlotMarker_Diamond, marker_size=7.0,
                                                            marker_weight=1.5))

    def frame(self) -> None:
        """Splits the plot row in two equal plots."""
        if not self.app.show_fluid_library or not dpg.is_item_shown(self.window):
            return
        width = dpg.get_item_rect_size(self.right)[0]
        if width <= 0:
            return
        plot_w = int(max(0.5 * (width - 8.0 * theme.dpi_scale() - 14.0 * theme.dpi_scale()), 150.0))
        if dpg.get_item_width(self.viscosity_plot) != plot_w:
            dpg.configure_item(self.viscosity_plot, width=plot_w)
            dpg.configure_item(self.p_sat_plot, width=plot_w)
