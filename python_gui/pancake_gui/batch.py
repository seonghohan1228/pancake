"""Sweep / batch window (port of src/gui/batch.cpp).

A sweep of one input around the current case (or a list of existing case
files), case files and run scripts written to disk, the batch run through the
GUI queue, a live table, result curves that grow as cases finish, and the
onset chart with every case point.

`BatchWindow(app, parent)` builds the widgets once inside `parent` (the
"Sweep / batch" window GuiApp shows from Run > Sweep / batch); GuiApp calls
`frame()` every frame; it returns at once while the window is closed.
"""

from __future__ import annotations

import copy
import enum
import math
import time
from dataclasses import dataclass, field
from pathlib import Path

import dearpygui.dearpygui as dpg

from . import exports, theme, ui_widgets
from .case_model import CaseModel, effective_content, from_config, read_gui_meta, to_config
from .estimates import Estimates, compute_estimates, onset_verdict_text
from .key_results import KeyResults
from .onset_plot import OnsetChart, OnsetMarker, verdict_color
from .result_data import kUnitFilm, kUnitPower, kUnitPressure, kUnitTorque, unit_of
from .results_tabs import PlotAxes, RadioChoices, add_disabled_text, free_region, finite_or_nan, font_size, has_points, series_theme, text_width
from . import run_control
from .gui_app import RunJob
from .solver_config import SimulationConfig
from .solver_runner import SolverState
from .units import UnitFamily, to_display, to_si


class SweepInput(enum.Enum):
    """Operating condition varied from case to case."""

    Speed = 0
    Load = 1
    Content = 2
    AmbientPressure = 3
    AmbientTemperature = 4


@dataclass(frozen=True)
class InputInfo:
    """Name, file-name slug, unit family, unit id and help of a sweep input."""

    name: str
    slug: str
    family: UnitFamily
    unit_id: str
    help: str


_INPUTS = {
    SweepInput.Speed: InputInfo("Speed", "speed", UnitFamily.Speed, "batch.speed", "Shaft rotational speed."),
    SweepInput.Load: InputInfo("Load", "load", UnitFamily.Force, "batch.load",
                               "Load magnitude; the direction stays as in the case."),
    SweepInput.Content: InputInfo("Refrigerant content", "content", UnitFamily.Content, "batch.content",
                                  "Mass fraction of refrigerant dissolved in the oil (the case is no longer "
                                  "'saturated')."),
    SweepInput.AmbientPressure: InputInfo("Ambient pressure", "ambient_pressure", UnitFamily.Pressure,
                                          "batch.ambient_pressure", "Pressure around the bearing."),
    SweepInput.AmbientTemperature: InputInfo("Ambient temperature", "ambient_temperature", UnitFamily.Temperature,
                                             "batch.ambient_temperature",
                                             "Temperature of the surroundings and the supplied oil."),
}


def info(sweep_input: SweepInput) -> InputInfo:
    """Description of a sweep input."""
    return _INPUTS[sweep_input]


def input_value(m: CaseModel, sweep_input: SweepInput, pair) -> float:
    """Current value of the swept input in the case [SI]."""
    if sweep_input == SweepInput.Speed:
        return m.speed
    if sweep_input == SweepInput.Load:
        return m.load
    if sweep_input == SweepInput.Content:
        return effective_content(m, pair)
    if sweep_input == SweepInput.AmbientPressure:
        return m.ambient_pressure
    return m.ambient_temperature


def set_input(m: CaseModel, sweep_input: SweepInput, value: float) -> None:
    """Sets the swept input of a case copy [SI]."""
    if sweep_input == SweepInput.Speed:
        m.speed = value
    elif sweep_input == SweepInput.Load:
        m.load = value
    elif sweep_input == SweepInput.Content:
        m.saturated = False
        m.content = value
    elif sweep_input == SweepInput.AmbientPressure:
        m.ambient_pressure = value
    else:
        m.ambient_temperature = value


@dataclass
class BatchCase:
    """One case of the batch: the model, its config file and its pre-run estimates."""

    model: CaseModel = field(default_factory=CaseModel)
    config: SimulationConfig = field(default_factory=SimulationConfig)
    value: float = 0.0            # SI (file cases: index)
    label: str = ""               # value with unit, or the file name
    config_file: Path = field(default_factory=Path)
    output_dir: Path = field(default_factory=Path)
    estimates: Estimates = field(default_factory=Estimates)


def local_time() -> str:
    """Local time as HH:MM:SS."""
    return time.strftime("%H:%M:%S")


def text_or_dash(value: float, fmt: str) -> str:
    """printf-style number, "-" when not finite."""
    return fmt % value if math.isfinite(value) else "-"


def write_scripts(folder: Path, commands: list[str]) -> tuple[bool, str]:
    """run_all.bat and run_all.ps1 that run the cases one after another."""
    bat = ["@echo off", "rem Batch written by the pancake GUI: the cases run one after another.", 'cd /d "%~dp0"']
    ps1 = ["# Batch written by the pancake GUI: the cases run one after another.",
           "Set-Location -Path $PSScriptRoot"]
    n = len(commands)
    for i, command in enumerate(commands, start=1):
        bat += [f"echo Case {i} of {n}", command, f"if errorlevel 1 echo Case {i} failed."]
        ps1 += [f"Write-Host 'Case {i} of {n}'", ("& " if command.startswith('"') else "") + command,
                f"if ($LASTEXITCODE -ne 0) {{ Write-Host 'Case {i} failed.' }}"]
    try:
        with open(folder / "run_all.bat", "w", encoding="utf-8", newline="") as file:
            file.write("\r\n".join(bat) + "\r\n")
        with open(folder / "run_all.ps1", "w", encoding="utf-8", newline="") as file:
            file.write("\r\n".join(ps1) + "\r\n")
    except OSError:
        return False, "cannot write the run scripts in " + str(folder)
    return True, ""


@dataclass(frozen=True)
class Quantity:
    """A key result the curve can plot against the swept input."""

    name: str
    field: str                # KeyResults attribute
    family: UnitFamily
    unit_id: str | None       # None: plain number times factor
    factor: float


QUANTITIES = (
    Quantity("Minimum film thickness", "h_min", UnitFamily.SmallLength, kUnitFilm, 1.0),
    Quantity("Eccentricity ratio", "eccentricity_ratio", UnitFamily.Fixed, None, 1.0),
    Quantity("Attitude angle [deg]", "attitude_deg", UnitFamily.Fixed, None, 1.0),
    Quantity("Friction torque", "friction_torque", UnitFamily.Torque, kUnitTorque, 1.0),
    Quantity("Friction power loss", "friction_power", UnitFamily.Power, kUnitPower, 1.0),
    Quantity("Cavitated area [%]", "cavitated_fraction", UnitFamily.Fixed, None, 100.0),
    Quantity("Peak pressure", "p_max", UnitFamily.Pressure, kUnitPressure, 1.0),
)

HEADERS = ("#", "Value", "Status", "h_min", "Eccentricity", "Torque", "Power", "Cavitated %", "p_max",
           "Onset (estimate)", "Converged")


class BatchWindow:
    """Contents of the "Sweep / batch" window."""

    def __init__(self, app, parent):
        self.app = app
        self.parent = parent
        # BatchUi of batch.cpp
        self.input = SweepInput.Load
        self.seeded_input: SweepInput | None = None
        self.use_list = False
        self.files_mode = False
        self.sweep_from = 0.0
        self.sweep_to = 0.0
        self.steps = 5
        self.list_text = ""
        self.cores = 1
        self.files: list[Path] = []
        self.batch_id = ""                 # group of the jobs of the last "Run batch"
        self.cases: list[BatchCase] = []   # of the last written or run batch
        self.y_quantity = 0

        self.root = dpg.add_group(parent=parent)
        # --- Definition ---------------------------------------------------------------
        ui_widgets.section(self.root, "Sweep definition")
        self.mode = RadioChoices(
            self.root,
            [(False, "Sweep one input of the current case", "Copies of the current case that differ in one input."),
             (True, "Run existing case files", "Run config files as they are, one after another.")],
            lambda: self.files_mode, lambda value: setattr(self, "files_mode", value))
        self.form_parent = dpg.add_group(parent=self.root)
        self.form_key: tuple | None = None
        self.form: ui_widgets.Form | None = None

        self.files_group = dpg.add_group(parent=self.root, show=False)
        row = dpg.add_group(horizontal=True, parent=self.files_group)
        add_files = dpg.add_button(label="Add case files...", parent=row, callback=self._on_add_file)
        ui_widgets.item_tooltip(add_files, "Add one config file to the batch; it runs exactly as written.")
        dpg.add_button(label="Clear list", parent=row, callback=lambda: self.files.clear())
        self.files_cores = dpg.add_input_int(label="Cores per case", parent=row, width=int(font_size() * 6.0),
                                             default_value=1, callback=self._on_files_cores)
        self.files_list = dpg.add_group(parent=self.files_group)
        self.files_key: tuple | None = None

        self.preview = add_disabled_text("", parent=self.root)
        row = dpg.add_group(horizontal=True, parent=self.root)
        self.write_button = dpg.add_button(label="Write cases and scripts", parent=row,
                                           callback=lambda: self.write_all(True))
        ui_widgets.item_tooltip(self.write_button,
                                "Write one config file per case and run_all.ps1 / run_all.bat that run them with the "
                                "exact solver command, so the batch can also run from a terminal.")
        self.run_button = ui_widgets.primary_button(row, "Run batch", self.run_batch)
        ui_widgets.item_tooltip(self.run_button, "Write the cases and run them one after another in this window's "
                                                 "queue.")
        self.setup_warning = ui_widgets.text(row, "Complete the case setup first (every workflow light green).",
                                             color=theme.RISK_MEDIUM)

        # --- Live table ----------------------------------------------------------------
        ui_widgets.section(self.root, "Cases")
        self.no_batch = add_disabled_text("No batch yet.", parent=self.root)
        self.cases_group = dpg.add_group(parent=self.root, show=False)
        self.table_parent = dpg.add_group(parent=self.cases_group)
        self.table = None
        self.table_cells: list[list[int | str]] = []
        self.table_key: tuple | None = None
        self.csv_rows: list[list[str]] = []
        export = dpg.add_button(label="Export table (CSV)", small=True, parent=self.cases_group,
                                callback=self._on_export)
        ui_widgets.item_tooltip(export, "The table as shown, in the display units.")

        # --- Result curve and onset chart -------------------------------------------------
        plots = dpg.add_table(parent=self.cases_group, header_row=False, policy=dpg.mvTable_SizingStretchSame)
        dpg.add_table_column(parent=plots, width_stretch=True)
        dpg.add_table_column(parent=plots, width_stretch=True)
        with dpg.table_row(parent=plots):
            left = dpg.add_group()
            right = dpg.add_group()
        self.quantity_combo = dpg.add_combo([q.name for q in QUANTITIES], label="Result", parent=left,
                                            default_value=QUANTITIES[0].name, width=int(font_size() * 14.0),
                                            callback=self._on_quantity)
        ui_widgets.item_tooltip(self.quantity_combo,
                                "Result plotted against the swept input; points appear as cases finish.")
        self.curve_axes = PlotAxes(left, height=220, empty_text="Results appear as cases finish")
        self.curve = dpg.add_line_series([], [], parent=self.curve_axes.y_axis)
        dpg.bind_item_theme(self.curve, series_theme(dpg.mvLineSeries, theme.ACCENT, 2.0,
                                                     marker=dpg.mvPlotMarker_Circle, marker_size=4.0))
        add_disabled_text("Onset chart (estimate before the run)", parent=right)
        self.onset = OnsetChart(right, width=-1, height=220)
        self.plot_key: tuple | None = None

    # -- callbacks ---------------------------------------------------------------------

    def _on_add_file(self, sender=None, app_data=None, user_data=None) -> None:
        file = exports.open_file_dialog("Case files (*.txt)\0*.txt\0All files\0*.*\0")
        if file and Path(file) not in self.files:
            self.files.append(Path(file))

    def _on_files_cores(self, sender=None, value=None, user_data=None) -> None:
        self.cores = min(max(int(value), 1), 64)
        dpg.set_value(sender, self.cores)

    def _on_quantity(self, sender=None, value=None, user_data=None) -> None:
        for i, quantity in enumerate(QUANTITIES):
            if quantity.name == value:
                self.y_quantity = i

    def _on_export(self, sender=None, app_data=None, user_data=None) -> None:
        file = exports.save_file_dialog("CSV file (*.csv)\0*.csv\0", "csv", "batch.csv")
        if file:
            ok, error = exports.write_csv_rows(file, list(HEADERS), self.csv_rows)
            self.app.set_status("Saved " + str(file) if ok else "CSV export failed: " + error)

    # -- sweep definition ---------------------------------------------------------------

    def _build_form(self) -> None:
        """Sweep form for the current input and value mode (rebuilt when they change)."""
        dpg.delete_item(self.form_parent, children_only=True)
        units = self.app.settings.unit_choices
        info_in = info(self.input)
        form = ui_widgets.begin_form(self.form_parent)

        def choose_input(value: SweepInput) -> None:
            self.input = value

        form.combo("Input", "Operating condition varied from case to case; everything else stays as in the "
                   "current case.",
                   [ui_widgets.Option(v, info(v).name, info(v).help) for v in SweepInput],
                   lambda: self.input, choose_input, lambda: None)
        values = form.label("Values", "A linear range, or a list of values in the unit shown.")
        box = dpg.add_checkbox(label="List", parent=values.cell, default_value=self.use_list,
                               callback=lambda s, v: setattr(self, "use_list", bool(v)))
        ui_widgets.item_tooltip(box, "Enter the values as a comma-separated list instead of a range.")
        if not self.use_list:
            form.number("From", "First value of the range.", info_in.unit_id, lambda: self.sweep_from,
                        lambda v: setattr(self, "sweep_from", v), info_in.family, units, lambda: None)
            form.number("To", "Last value of the range.", info_in.unit_id, lambda: self.sweep_to,
                        lambda v: setattr(self, "sweep_to", v), info_in.family, units, lambda: None)
            form.integer("Number of cases", "Cases spread evenly from the first to the last value (typical 5).",
                         lambda: self.steps, lambda v: setattr(self, "steps", v), 1, 200, lambda: None)
        else:
            row = form.label("List", "Comma-separated values, e.g. 2000, 2500, 3000.")
            line = dpg.add_group(horizontal=True, parent=row.cell)
            unit = unit_of(units, info_in.unit_id, info_in.family)
            dpg.add_input_text(parent=line, default_value=self.list_text,
                               width=-int(text_width(unit.label) + font_size()),
                               callback=lambda s, v: setattr(self, "list_text", v))
            self.list_unit = add_disabled_text(unit.label, parent=line)
        form.integer("Cores per case", "CPU cores used by each solver run (cases run one after another).",
                     lambda: self.cores, lambda v: setattr(self, "cores", v), 1, 64, lambda: None)
        self.form = form

    def sweep_values(self) -> list[float]:
        """Swept values in SI from the range or the list (list entries in the display unit)."""
        info_in = info(self.input)
        unit = unit_of(self.app.settings.unit_choices, info_in.unit_id, info_in.family)
        if self.use_list:
            values = []
            for cell in self.list_text.replace(";", ",").replace("\t", ",").split(","):
                try:
                    v = float(cell.strip().split()[0]) if cell.strip() else math.nan
                except ValueError:
                    continue
                if math.isfinite(v):
                    values.append(to_si(unit, v))
            return values
        n = min(max(self.steps, 1), 200)
        return [self.sweep_from if n == 1 else self.sweep_from + (self.sweep_to - self.sweep_from) * i / (n - 1)
                for i in range(n)]

    def build_cases(self) -> tuple[bool, list[BatchCase], Path | None, str]:
        """Builds the case list: sweep variants written to disk, or the given files.
        Returns ``(ok, cases, folder, error)``."""
        app = self.app
        out: list[BatchCase] = []
        pair = app.pair()
        solver, _ = app.discover_solver()
        if self.files_mode:
            if not self.files:
                return False, out, None, "add case files first"
            folder = self.files[0].parent
            for i, file in enumerate(self.files):
                c = BatchCase()
                try:
                    text = file.read_text(encoding="utf-8", errors="replace")
                    c.config = SimulationConfig.load(file, solver)
                except (OSError, ValueError) as exc:
                    return False, out, folder, f"{file.name}: {exc}"
                c.model = from_config(c.config, read_gui_meta(text), pair, solver).model
                c.config_file = file
                output = Path(c.config.get("output_dir") or "results")
                c.output_dir = output if output.is_absolute() else file.parent / output
                c.value = float(i + 1)
                c.label = file.name
                c.estimates = compute_estimates(c.model, pair)
                out.append(c)
            return True, out, folder, ""
        case_path = app.case_path
        if not case_path or str(case_path) in ("", "."):
            return False, out, None, "save the case first (File > Save)"
        values = self.sweep_values()
        if not values:
            return False, out, None, "enter at least one value"
        info_in = info(self.input)
        case_path = Path(case_path)
        folder = case_path.parent / f"{case_path.stem}_sweep_{info_in.slug}"
        try:
            folder.mkdir(parents=True, exist_ok=True)
        except OSError:
            return False, out, folder, "cannot create " + str(folder)
        for i, value in enumerate(values):
            c = BatchCase()
            c.model = copy.deepcopy(app.case)
            set_input(c.model, self.input, value)
            c.model.cores = self.cores
            c.config_file = folder / ("case_%03d.txt" % (i + 1))
            c.output_dir = Path(app.output_dir_for(c.config_file))
            error = app.write_case_file(c.model, c.config_file, c.output_dir)
            if error:
                return False, out, folder, error
            c.config = to_config(c.model, pair, app.base_config, app.loaded_case)
            c.value = value
            c.label = ui_widgets.format_value(value, info_in.family, app.settings.unit_choices, info_in.unit_id,
                                              "%.4g")
            c.estimates = compute_estimates(c.model, pair)
            out.append(c)
        return True, out, folder, ""

    def write_all(self, announce: bool) -> bool:
        """Writes the cases and run_all.ps1 / run_all.bat."""
        ok, built, folder, error = self.build_cases()
        if not ok:
            self.app.set_status("Batch not written: " + error)
            return False
        commands = [self.app.command_line_for(c.config_file, self.cores) for c in built]
        ok, error = write_scripts(folder, commands)
        if not ok:
            self.app.set_status("Batch scripts not written: " + error)
            return False
        self.cases = built
        self.batch_id = ""
        if announce:
            self.app.set_status("Wrote %d cases and run_all.ps1 / run_all.bat in %s" % (len(self.cases), folder))
        return True

    def run_batch(self) -> None:
        """Writes the cases and queues them in the GUI's run queue."""
        app = self.app
        if not self.write_all(False):
            return
        self.batch_id = "batch " + local_time()
        pair = app.pair()
        for c in self.cases:
            job = RunJob(label=c.label, group=self.batch_id, config_file=c.config_file, output_dir=c.output_dir,
                         cores=self.cores, model=c.model, config=c.config, sweep_value=c.value)
            if pair is not None:
                job.saturation_pressure = pair.saturation_pressure(effective_content(c.model, pair),
                                                                   c.model.ambient_temperature).value
            run_control.of(app).enqueue(job)
        app.set_status("Queued %d cases (%s)." % (len(self.cases), self.batch_id))

    # -- live table -------------------------------------------------------------------------

    def find_record(self, c: BatchCase):
        """Latest run record of a case of this batch, or None."""
        if not self.batch_id:
            return None
        for record in reversed(self.app.records):
            if record.job.group == self.batch_id and Path(record.job.config_file) == Path(c.config_file):
                return record
        return None

    def status_of(self, c: BatchCase, record) -> str:
        """Plain status of a case in the queue."""
        app = self.app
        if not self.batch_id:
            return "not started"
        job = app.active_job
        if job is not None and job.group == self.batch_id and Path(job.config_file) == Path(c.config_file):
            return "running"
        for queued in app.queue:
            if queued.group == self.batch_id and Path(queued.config_file) == Path(c.config_file):
                return "queued"
        if record is None:
            return "not queued"
        if record.outcome == SolverState.Finished:
            return "done"
        if record.outcome == SolverState.Failed:
            return "failed"
        return "cancelled"

    # -- per-frame update -------------------------------------------------------------------

    def refresh(self) -> None:
        """Nothing to do: `frame()` pulls the state every frame."""

    def frame(self) -> None:
        """Pushes the sweep and the batch progress into the widgets (every frame while shown)."""
        if not dpg.is_item_shown(self.parent):
            return
        app = self.app
        units = app.settings.unit_choices
        info_in = info(self.input)
        unit = unit_of(units, info_in.unit_id, info_in.family)
        if self.seeded_input != self.input:
            self.seeded_input = self.input
            base = input_value(app.case, self.input, app.pair())
            temperature = info_in.family == UnitFamily.Temperature
            self.sweep_from = base - 10.0 if temperature else base * 0.8
            self.sweep_to = base + 10.0 if temperature else base * 1.2
            self.form_key = None

        self.mode.update(free_region(self.mode.group)[0])
        form_key = (self.files_mode, self.input, self.use_list, unit.label)
        if form_key != self.form_key:
            self.form_key = form_key
            dpg.delete_item(self.form_parent, children_only=True)
            self.form = None
            if not self.files_mode:
                self._build_form()
        if self.form is not None:
            self.form.refresh()
        ui_widgets.show(self.files_group, self.files_mode)
        if self.files_mode:
            ui_widgets.set_value_quiet(self.files_cores, self.cores)
            files_key = tuple(self.files)
            if files_key != self.files_key:
                self.files_key = files_key
                dpg.delete_item(self.files_list, children_only=True)
                for file in self.files:
                    dpg.add_text(str(file), bullet=True, parent=self.files_list)
                if not self.files:
                    add_disabled_text("No case files added.", parent=self.files_list)

        values = self.sweep_values()
        ui_widgets.show(self.preview, not self.files_mode)
        if not self.files_mode:
            preview = ", ".join(text_or_dash(to_display(unit, v), "%.4g") for v in values[:12])
            if len(values) > 12:
                preview += ", ..."
            ui_widgets.set_text(self.preview, "%d case(s): %s %s" % (len(values), preview, unit.label))

        can_sweep = self.files_mode or app.ready_to_run()
        ui_widgets.enable(self.write_button, can_sweep)
        ui_widgets.enable(self.run_button, can_sweep)
        ui_widgets.show(self.setup_warning, not can_sweep)

        ui_widgets.show(self.no_batch, not self.cases)
        ui_widgets.show(self.cases_group, bool(self.cases))
        if self.cases:
            self._update_table(units)
            self._update_plots(units, unit, info_in)

    def _update_table(self, units: dict) -> None:
        rows: list[list[str]] = []
        colours: list[list] = []
        for i, c in enumerate(self.cases):
            record = self.find_record(c)
            k: KeyResults | None = record.results if record is not None and record.results_ready else None

            def q(attribute: str, family: UnitFamily, unit_id: str | None, factor: float, fmt: str | None) -> str:
                value = getattr(k, attribute) if k is not None else math.nan
                if not math.isfinite(value):
                    return "-"
                return (ui_widgets.format_value(value, family, units, unit_id, "%.4g") if unit_id
                        else text_or_dash(value * factor, fmt))

            status = self.status_of(c, record)
            row = [str(i + 1), c.label, status,
                   q("h_min", UnitFamily.SmallLength, kUnitFilm, 1.0, None),
                   q("eccentricity_ratio", UnitFamily.Fixed, None, 1.0, "%.3f"),
                   q("friction_torque", UnitFamily.Torque, kUnitTorque, 1.0, None),
                   q("friction_power", UnitFamily.Power, kUnitPower, 1.0, None),
                   q("cavitated_fraction", UnitFamily.Fixed, None, 100.0, "%.1f"),
                   q("p_max", UnitFamily.Pressure, kUnitPressure, 1.0, None),
                   onset_verdict_text(c.estimates.verdict),
                   ("yes" if record.converged else "no")
                   if record is not None and record.outcome != SolverState.Running else "-"]
            rows.append(row)
            colour = [None] * len(HEADERS)
            if status == "failed":
                colour[2] = theme.RISK_HIGH
            elif status == "running":
                colour[2] = theme.ACCENT
            colour[9] = verdict_color(c.estimates.verdict)
            if row[10] == "no":
                colour[10] = theme.RISK_HIGH
            colours.append(colour)
        self.csv_rows = rows

        line_h = font_size() + 6.0
        try:
            avail = dpg.get_item_rect_size(self.parent)[1]
        except Exception:
            avail = 600.0
        table_h = max(min(line_h * (len(self.cases) + 1.5), avail * 0.45), 80.0)
        if self.table is None or len(self.table_cells) != len(rows):
            dpg.delete_item(self.table_parent, children_only=True)
            self.table = dpg.add_table(parent=self.table_parent, header_row=True, row_background=True,
                                       borders_innerH=True, borders_outerH=True, borders_innerV=True,
                                       borders_outerV=True, scrollY=True, scrollX=True, freeze_rows=1,
                                       policy=dpg.mvTable_SizingFixedFit, height=int(table_h))
            for header in HEADERS:
                dpg.add_table_column(label=header, parent=self.table)
            self.table_cells = []
            for _ in rows:
                with dpg.table_row(parent=self.table):
                    cells = [dpg.add_text("") for _ in HEADERS]
                ui_widgets.item_tooltip(cells[9], "Gaseous-cavitation onset from the onset chart (before the run).")
                self.table_cells.append(cells)
        dpg.configure_item(self.table, height=int(table_h))
        for cells, row, colour in zip(self.table_cells, rows, colours):
            for item, text, c in zip(cells, row, colour):
                ui_widgets.set_text(item, text)
                rgba = theme.rgba255(c) if c is not None else theme.rgba255(theme.TEXT)
                if dpg.get_item_configuration(item).get("color") != rgba:
                    dpg.configure_item(item, color=rgba)

    def _update_plots(self, units: dict, unit, info_in: InputInfo) -> None:
        quantity = QUANTITIES[self.y_quantity]
        xs, ys = [], []
        for c in self.cases:
            record = self.find_record(c)
            if record is None or not record.results_ready:
                continue
            v = getattr(record.results, quantity.field)
            if not math.isfinite(v):
                continue
            xs.append(c.value if self.files_mode else to_display(unit, c.value))
            ys.append(to_display(unit_of(units, quantity.unit_id, quantity.family), v) if quantity.unit_id
                      else v * quantity.factor)
        y_label = quantity.name
        if quantity.unit_id:
            y_label += " [%s]" % unit_of(units, quantity.unit_id, quantity.family).label
        x_label = "Case #" if self.files_mode else "%s [%s]" % (info_in.name, unit.label)
        try:
            avail = dpg.get_item_rect_size(self.parent)[1]
            top = dpg.get_item_state(self.curve_axes.plot).get("rect_min") or (0, 0)
            window_top = dpg.get_item_pos(self.parent)[1]
            free = window_top + avail - top[1] - 12.0
        except Exception:
            free = 220.0
        plot_h = int(max(220.0, free))
        key = (tuple(xs), tuple(ys), y_label, x_label, plot_h)
        if key != self.plot_key:
            self.plot_key = key
            dpg.configure_item(self.curve_axes.x_axis, label=x_label)
            dpg.configure_item(self.curve_axes.y_axis, label=y_label)
            self.curve_axes.set_has_data(has_points(xs, ys))
            dpg.set_value(self.curve, [finite_or_nan(xs), finite_or_nan(ys)])
            dpg.configure_item(self.curve_axes.plot, height=plot_h)
            dpg.configure_item(self.onset.plot, height=plot_h)
        self.onset.update([OnsetMarker(c.label, c.estimates.sommerfeld, c.estimates.margin_ratio, c.estimates.verdict)
                           for c in self.cases])
