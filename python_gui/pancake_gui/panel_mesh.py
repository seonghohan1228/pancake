"""Mesh panel: mesh level with cell counts, resulting cell sizes, and (Advanced)
custom cell counts and cross-film layers (port of src/gui/panel_mesh.cpp)."""

from __future__ import annotations

import math

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui
from .case_model import FeedType, MeshLevel, mesh_level_cells
from .case_status import Node
from .ui_widgets import CaseField, Option
from .units import UnitFamily

LEVEL_TOOLTIPS = {MeshLevel.Coarse: "Quick check of a trend.", MeshLevel.Medium: "Design runs.",
                  MeshLevel.Fine: "Check that the result no longer changes with the mesh."}


def level_label(level: MeshLevel) -> str:
    """Radio label, e.g. "Medium  360 x 96" (name padded to 7 characters as in C++ %-7s)."""
    n_theta, n_z = mesh_level_cells(level)
    return "%-7s %d x %d" % (level.name, n_theta, n_z)


class MeshPanel:
    """Mesh level, cell sizes around and along the film; Advanced: custom counts, cross-film layers."""

    def __init__(self, app, parent):
        self.app = app
        changed = app.mark_changed
        form = self.form = ui.Form(parent)

        row = form.label("Mesh level", "Number of cells around x along the film. Finer meshes are more accurate "
                                       "and slower; Medium is the usual choice.")
        self.levels = dpg.add_group(parent=row.cell)
        self.level_buttons = {}
        for level in (MeshLevel.Coarse, MeshLevel.Medium, MeshLevel.Fine):
            self.level_buttons[level] = ui.RadioButton(self.levels, level_label(level),
                                                       lambda l=level: self._level_clicked(l), LEVEL_TOOLTIPS[level])
        self.custom_text = ui.text(self.levels, "", color=theme.RISK_MEDIUM)

        self.cell_around = form.value("Cell size around", "Arc length per cell around the film (angle and length).",
                                      self._cell_around)
        self.cell_along = form.value("Cell size along", "Bearing length per cell, L / n_z.", self._cell_along)
        self.hole_cells = form.value("Cells across the feed hole",
                                     "How many cells the feed hole spans. At least 4 resolves the hole.",
                                     self._hole_cells)
        self.groove_cells = form.value("Cells across the groove", "How many cells the feed groove spans.",
                                       self._groove_cells)

        # Advanced
        self.custom = form.checkbox("Custom cell counts", "Enter the cell counts directly.",
                                    lambda: app.case.mesh_level == MeshLevel.Custom, self._set_custom, changed)
        n_theta = CaseField(app, "n_theta")
        n_z = CaseField(app, "n_z")
        self.n_theta = form.integer("Cells around n_theta", "Cells around the circumference. Typical: 180 to 1440.",
                                    n_theta.get, self._custom_setter(n_theta), 8, 100000, changed)
        self.n_z = form.integer("Cells along n_z", "Cells along the bearing length. Typical: 48 to 384.",
                                n_z.get, self._custom_setter(n_z), 4, 100000, changed)
        layers = CaseField(app, "cross_film_layers")
        self.cross_film = form.integer("Cross-film layers", "Layers across the film thickness for the temperature "
                                                            "(thermal analysis only). Typical: 16.",
                                       layers.get, layers.set, 2, 256, changed)
        self.thermal_note_row = form.label("")
        ui.aligned_text(self.thermal_note_row.cell, "Used only with thermal analysis.", color=theme.MUTED)
        self.advanced_rows = [self.custom, self.n_theta, self.n_z, self.cross_film]

    # Values ---------------------------------------------------------------------

    def cells(self) -> tuple[int, int]:
        """Cell counts of the case (the level's, or the custom ones)."""
        case = self.app.case
        if case.mesh_level != MeshLevel.Custom:
            return mesh_level_cells(case.mesh_level)
        return case.n_theta, case.n_z

    def _cell_around(self) -> str:
        n_theta, _ = self.cells()
        if n_theta <= 0:
            return ""
        arc = math.pi * self.app.case.bearing_diameter / n_theta
        return "%.3g deg, " % (360.0 / n_theta) + ui.format_value(arc, UnitFamily.SmallLength, self.app.units(),
                                                                  "mesh.cell_size")

    def _cell_along(self) -> str:
        _, n_z = self.cells()
        if n_z <= 0:
            return ""
        return ui.format_value(self.app.case.bearing_length / n_z, UnitFamily.SmallLength, self.app.units(),
                               "mesh.cell_size")

    def _hole_cells(self) -> str:
        n_theta, n_z = self.cells()
        case = self.app.case
        if n_theta <= 0 or n_z <= 0:
            return ""
        arc = math.pi * case.bearing_diameter / n_theta
        along = case.bearing_length / n_z
        if arc <= 0 or along <= 0:
            return ""
        return "about %.0f around, %.0f along" % (case.feed.hole_diameter / arc, case.feed.hole_diameter / along)

    def _groove_cells(self) -> str:
        n_theta, _ = self.cells()
        if n_theta <= 0:
            return ""
        return "about %.0f around" % (self.app.case.feed.groove_width_deg / (360.0 / n_theta))

    # Callbacks --------------------------------------------------------------------

    def _level_clicked(self, level: MeshLevel) -> None:
        self.app.case.mesh_level = level
        self.app.mark_changed()

    def _set_custom(self, custom: bool) -> None:
        case = self.app.case
        if custom:
            n_theta, n_z = self.cells()
            case.n_theta, case.n_z = n_theta, n_z
            case.mesh_level = MeshLevel.Custom
        else:
            case.mesh_level = MeshLevel.Medium

    def _custom_setter(self, field: CaseField):
        def set_value(value: int) -> None:
            field.set(value)
            self.app.case.mesh_level = MeshLevel.Custom
        return set_value

    # Refresh ------------------------------------------------------------------------

    def refresh(self) -> None:
        """Level buttons, cell sizes and the Advanced rows."""
        app = self.app
        case = app.case
        for level, button in self.level_buttons.items():
            button.set(case.mesh_level == level)
        custom = case.mesh_level == MeshLevel.Custom
        ui.show(self.custom_text, custom)
        ui.set_text(self.custom_text, "Custom %d x %d (see Advanced)" % (case.n_theta, case.n_z))
        n_theta, n_z = self.cells()
        has_cells = n_theta > 0 and n_z > 0
        self.cell_around.show(has_cells)
        self.cell_along.show(has_cells)
        arc = math.pi * case.bearing_diameter / n_theta if n_theta > 0 else 0.0
        along = case.bearing_length / n_z if n_z > 0 else 0.0
        self.hole_cells.show(has_cells and case.feed.type == FeedType.Hole and arc > 0.0 and along > 0.0)
        self.groove_cells.show(has_cells and case.feed.type == FeedType.Groove)

        advanced = app.advanced[Node.Mesh.value]
        for row in self.advanced_rows:
            row.show(advanced)
        self.n_theta.enable(custom)
        self.n_z.enable(custom)
        self.cross_film.enable(case.thermal)
        self.thermal_note_row.show(advanced and not case.thermal)
        self.form.refresh()
