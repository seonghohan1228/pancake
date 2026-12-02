"""Data helpers shared by the results window, run monitor, batch window and
case report (port of src/gui/result_data.hpp).

Numeric CSV tables (motion.csv, equilibrium_history.csv), the column order of
a result grid by display angle, mid-plane profiles, the cavity fraction (void
fraction 1 - theta for FBNS, free-gas fraction for COUPLED;
docs/GUI_LGE_PLAN.md 0.5), display units of result quantities, field-map and
profile extraction, async readers for motion.csv and comparison runs, and a
reload guard for the results loader. No solver calls, no toolkit calls.

The Results tabs declared at the end of the C++ header (draw_field_maps_tab,
draw_polar_tab, ...) live in results_tabs.py; their state structs are here.
"""

from __future__ import annotations

import math
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

import numpy as np

from .angle_reference import AngleZero, angle_zero_position, display_angle
from .key_results import (FieldView, KeyResults, ResultForm, compute_key_results,
                          field_view_values, result_form)
from .results import ResultGrid, StepInfo, parse_pvd, parse_step_grid
from .solver_config import SimulationConfig
from .units import UnitFamily, UnitOption, to_display, unit_options

# Display-unit ids of result quantities (the Results "Units" pop-up edits them).
kUnitPressure = "result.pressure"
kUnitFilm = "result.film"
kUnitTorque = "result.torque"
kUnitPower = "result.power"
kUnitTemperature = "result.temperature"

_executor = ThreadPoolExecutor(max_workers=2, thread_name_prefix="result_data")


def unit_of(choices: dict[str, int], id: str, family: UnitFamily) -> UnitOption:
    """The display unit chosen for `id` (first option when unset); fixes a bad choice in `choices`."""
    options = unit_options(family)
    choice = choices.get(id, 0)
    if choice < 0 or choice >= len(options):
        choice = 0
    choices[id] = choice
    return options[choice]


# ---------------------------------------------------------------------------
# CSV tables
# ---------------------------------------------------------------------------

def _strtod_prefix(text: str) -> tuple[float, int] | None:
    """Longest numeric prefix of `text` like C strtod: (value, characters used), None when no number."""
    stripped = text.lstrip(" \t")
    lead = len(text) - len(stripped)
    for end in range(len(stripped), 0, -1):
        candidate = stripped[:end]
        if candidate[-1] in " \t":
            continue
        try:
            return float(candidate), lead + end
        except ValueError:
            continue
    return None


@dataclass
class CsvTable:
    """Numeric CSV table stored by column; the first line names the columns."""

    headers: list[str] = field(default_factory=list)
    columns: list[list[float]] = field(default_factory=list)

    def rows(self) -> int:
        """Number of data rows."""
        return len(self.columns[0]) if self.columns else 0

    def column(self, name: str) -> list[float] | None:
        """Values of column `name`, or None when the table has no such column."""
        for i, header in enumerate(self.headers):
            if header == name:
                return self.columns[i]
        return None

    def set_header(self, line: str) -> None:
        """Reads the column names from the header line and clears the data."""
        line = line.rstrip("\r")
        self.headers = [cell.strip(" \t") for cell in line.split(",")]
        self.columns = [[] for _ in self.headers]

    def add_row(self, line: str) -> bool:
        """Appends one data line; False (and nothing added) when it has too few cells.

        Non-numeric cells (e.g. "true") read as NaN; extra cells are ignored.
        """
        if not self.headers:
            return False
        values: list[float] = []
        for cell in line.split(","):
            if len(values) == len(self.headers):
                break
            parsed = _strtod_prefix(cell)
            if parsed is None:
                values.append(math.nan)
                continue
            value, used = parsed
            values.append(value)
            if cell[used:].strip(" \t"):
                break  # junk after the number ends the row, as in the C++ reader
        if len(values) < len(self.headers):
            return False
        for column, value in zip(self.columns, values):
            column.append(value)
        return True


def read_csv(path: str | Path) -> tuple[bool, CsvTable, str]:
    """Reads a whole CSV file (header + numeric rows). Returns ``(ok, table, error)``.

    Call off the UI thread for large files.
    """
    path = Path(path)
    table = CsvTable()
    try:
        with open(path, "r", encoding="utf-8", errors="replace", newline="") as file:
            header = file.readline()
            if not header:
                return False, table, f"{path.name} is empty"
            table.set_header(header.rstrip("\n"))
            for line in file:
                line = line.rstrip("\n").rstrip("\r")
                if line:
                    table.add_row(line)
    except OSError:
        return False, table, f"cannot open {path.name}"
    return True, table, ""


# ---------------------------------------------------------------------------
# Cavity fraction
# ---------------------------------------------------------------------------

def cavity_view(cfg: SimulationConfig) -> FieldView:
    """The field whose 0.5 contour outlines the cavitated region.

    Chosen by the run's model and never guessed from the data: the free-gas
    volume fraction alpha_gas for COUPLED, the void fraction 1 - theta
    otherwise (FBNS tracks no gas).
    """
    if result_form(cfg) == ResultForm.Coupled:
        return FieldView("alpha_gas", "Free-gas volume fraction", "-", "")
    return FieldView("void", "Void fraction 1 - theta", "-", "")


def cavity_fraction(grid: ResultGrid, cfg: SimulationConfig) -> np.ndarray:
    """Values of cavity_view(cfg), row-major like the grid fields; empty when not written."""
    return field_view_values(cavity_view(cfg), grid, cfg)


def cavity_column(cfg: SimulationConfig) -> str:
    """CSV column name of cavity_view(cfg)."""
    return "free_gas_volume_fraction" if result_form(cfg) == ResultForm.Coupled else "void_fraction"


# ---------------------------------------------------------------------------
# Angle order, rows and profiles
# ---------------------------------------------------------------------------

@dataclass
class AngleOrder:
    """Columns of a grid ordered by display angle (ascending)."""

    columns: list[int] = field(default_factory=list)   # grid column index per display position
    angles: list[float] = field(default_factory=list)  # display angle per position [deg]
    cell_deg: float = 1.0                              # angular cell size


def angle_order(grid: ResultGrid, zero_deg: float, start_deg: float) -> AngleOrder:
    """Grid columns sorted by their display angle for the given zero and axis start."""
    nx = max(grid.nx, 0)
    display = [display_angle(float(grid.theta_deg[i]), zero_deg, start_deg) for i in range(nx)]
    columns = sorted(range(nx), key=lambda i: display[i])
    return AngleOrder(columns=columns, angles=[display[i] for i in columns],
                      cell_deg=360.0 / nx if nx > 0 else 1.0)


def row_at(grid: ResultGrid, z_fraction: float) -> int:
    """Grid row nearest to an axial fraction z / L in [0, 1]."""
    if grid.ny <= 0:
        return 0
    return min(max(int(math.floor(z_fraction * grid.ny)), 0), grid.ny - 1)


def row_values(grid: ResultGrid, values: np.ndarray, j: int, order: AngleOrder) -> list[float]:
    """Values of a field along grid row j in display order (NaN past the end of the field)."""
    base = j * grid.nx
    out = []
    for column in order.columns:
        index = base + column
        out.append(float(values[index]) if index < len(values) else math.nan)
    return out


def zero_position(zero: AngleZero, feed_deg: float, results: KeyResults) -> float:
    """Fixed-frame angle of the chosen zero; moving zeros come from the results of the grid shown."""
    h_max = results.h_max_theta_deg if math.isfinite(results.h_max_theta_deg) else 0.0
    h_min = results.h_min_theta_deg if math.isfinite(results.h_min_theta_deg) else 0.0
    return angle_zero_position(zero, feed_deg, h_max, h_min)


@dataclass
class ReloadGuard:
    """Reloads the shown step after a scan.

    The results loader skips a reload when the new step has the same step
    number as the grid shown (steady snapshots are all step 0). After a scan
    this guard loads the step itself.
    """

    active: bool = False
    revision: int = 0
    grid: ResultGrid | None = None

    def arm(self, loader_revision: int, shown: ResultGrid | None) -> None:
        """Call right after starting a scan."""
        self.active = True
        self.revision = loader_revision
        self.grid = shown

    def poll(self, busy: bool, loader_revision: int, steps: list[StepInfo], selected_step: int,
             shown: ResultGrid | None, load: Callable[[StepInfo], Any]) -> None:
        """Call every frame; `load` is called with the step to show once the scan is done."""
        if not self.active or busy or loader_revision == self.revision:
            return
        self.active = False
        if shown is not self.grid or not steps:
            return  # the loader already brought a new grid
        last = len(steps) - 1
        index = last if selected_step < 0 else min(selected_step, last)
        load(steps[index])


@dataclass
class MapCache:
    """A field view in display order, ready for a heatmap, with the cavitated-region outline."""

    grid: ResultGrid | None = None
    view_id: str = ""
    form: ResultForm = ResultForm.Other
    zero: float = math.nan
    start: float = math.nan
    scale: float = 1.0
    offset: float = 0.0
    available: bool = False
    values: list[float] = field(default_factory=list)  # display order, first row at z = L (heatmap top)
    rows: int = 0
    cols: int = 0
    vmin: float = 0.0
    vmax: float = 1.0
    x_left: float = 0.0
    outline: list[float] = field(default_factory=list)  # x0, y0, x1, y1 per cell edge (plot coordinates)


@dataclass
class Profile:
    """Values along the angle (display order) at one axial position [SI].

    `cavity` is cavity_fraction (void fraction or free-gas fraction, by model).
    """

    angle: list[float] = field(default_factory=list)
    p: list[float] = field(default_factory=list)
    h: list[float] = field(default_factory=list)
    cavity: list[float] = field(default_factory=list)
    t: list[float] = field(default_factory=list)


def build_map(m: MapCache, grid: ResultGrid, view: FieldView, cfg: SimulationConfig,
              zero: float, start: float, unit: UnitOption | None) -> None:
    """Fills `m` for one grid, view, angle zero and display unit (None unit = as stored)."""
    m.grid = grid
    m.view_id = view.id
    m.form = result_form(cfg)
    m.zero = zero
    m.start = start
    m.scale = unit.scale if unit else 1.0
    m.offset = unit.offset if unit else 0.0
    m.available = False
    m.values = []
    m.outline = []
    values = field_view_values(view, grid, cfg)
    nx, ny = grid.nx, grid.ny
    cells = nx * ny
    if nx <= 0 or ny <= 0 or len(values) < cells:
        return
    order = angle_order(grid, zero, start)
    columns = np.asarray(order.columns, dtype=np.intp)
    m.rows = ny
    m.cols = nx
    # Rows from z = L down to z = 0 (heatmap top first), columns in display order.
    table = np.asarray(values[:cells], dtype=np.float64).reshape(ny, nx)[::-1, columns]
    if unit:
        table = table * unit.scale + unit.offset
    m.values = table.ravel().tolist()
    finite = table[np.isfinite(table)]
    lo, hi = (float(finite.min()), float(finite.max())) if finite.size else (0.0, 1.0)
    if hi <= lo:
        hi = lo + max(abs(lo) * 1e-6, 1e-12)
    m.vmin = lo
    m.vmax = hi
    m.x_left = order.angles[0] - 0.5 * order.cell_deg

    # Cavitated-region outline: cell edges where the cavity fraction crosses 0.5.
    gas = values if view.id == cavity_view(cfg).id else cavity_fraction(grid, cfg)
    if len(gas) >= cells:
        cavitated = np.asarray(gas[:cells]).reshape(ny, nx)[:, columns] >= 0.5  # row j = z index
        dx, dy = order.cell_deg, 1.0 / ny
        for j in range(ny):
            for k in range(nx):
                here = cavitated[j, k]
                if k + 1 < nx and here != cavitated[j, k + 1]:
                    x = m.x_left + (k + 1) * dx
                    m.outline.extend((x, j * dy, x, (j + 1) * dy))
                if j + 1 < ny and here != cavitated[j + 1, k]:
                    y = (j + 1) * dy
                    m.outline.extend((m.x_left + k * dx, y, m.x_left + (k + 1) * dx, y))
    m.available = True


def make_profile(grid: ResultGrid, cfg: SimulationConfig, zero: float, start: float,
                 z_fraction: float) -> Profile:
    """Profiles at axial fraction z / L, in display-angle order."""
    out = Profile()
    order = angle_order(grid, zero, start)
    j = row_at(grid, z_fraction)
    out.angle = list(order.angles)
    for name, attribute in (("p", "p"), ("h", "h"), ("T", "t")):
        values = grid.field(name)
        if values is not None:
            setattr(out, attribute, row_values(grid, values, j, order))
    cavity = cavity_fraction(grid, cfg)
    if len(cavity):
        out.cavity = row_values(grid, cavity, j, order)
    return out


def scaled(values, unit: UnitOption) -> list[float]:
    """Values converted to a display unit."""
    return [to_display(unit, v) for v in values]


# ---------------------------------------------------------------------------
# Async readers
# ---------------------------------------------------------------------------

@dataclass
class MotionCache:
    """motion.csv of one run, read off the UI thread."""

    path: Path | None = None
    task: Future | None = None
    loading: bool = False
    table: CsvTable = field(default_factory=CsvTable)
    error: str = ""


@dataclass
class CompareResult:
    """Last step of a run and its key results."""

    grid: ResultGrid | None = None
    results: KeyResults = field(default_factory=KeyResults)
    error: str = ""


@dataclass
class CompareRun:
    """Async read of a run for the comparison view."""

    dir: Path | None = None
    task: Future | None = None
    loading: bool = False
    result: CompareResult = field(default_factory=CompareResult)


def ensure_motion(m: MotionCache, path: str | Path) -> None:
    """Starts (or collects) the async read of a motion.csv; re-reads when `path` changes."""
    path = Path(path)
    if m.loading and m.task is not None and m.task.done():
        _, m.table, m.error = m.task.result()
        m.loading = False
    if m.path == path or m.loading:
        return
    m.path = path
    m.table = CsvTable()
    m.error = ""
    m.loading = True
    m.task = _executor.submit(read_csv, path)


def _read_last_step(output_dir: Path, prefix: str, cfg: SimulationConfig) -> CompareResult:
    out = CompareResult()
    folder = output_dir / "flat"
    if not (folder / "results.pvd").exists():
        folder = output_dir
    steps, out.error = parse_pvd(folder, prefix)
    if not steps:
        if not out.error:
            out.error = "no result steps found"
        return out
    grid, out.error = parse_step_grid(steps[-1])
    if grid is None:
        return out
    out.results = compute_key_results(grid, cfg)
    out.grid = grid
    return out


def ensure_compare(run: CompareRun, output_dir: str | Path, config: SimulationConfig) -> None:
    """Starts (or collects) the async read of the last step of a run folder and its key results."""
    output_dir = Path(output_dir)
    if run.loading and run.task is not None and run.task.done():
        run.result = run.task.result()
        run.loading = False
    if run.dir == output_dir or run.loading:
        return
    run.dir = output_dir
    run.result = CompareResult()
    run.loading = True
    prefix = config.get("filename_prefix") or "solution"
    run.task = _executor.submit(_read_last_step, output_dir, prefix, config.copy())


# ---------------------------------------------------------------------------
# State of the Results window tabs (the tabs themselves are results_tabs.py)
# ---------------------------------------------------------------------------

@dataclass
class PlotCapture:
    """Screen rectangle of the last plot drawn, saved by the PNG export."""

    min_x: float = 0.0
    min_y: float = 0.0
    max_x: float = 0.0
    max_y: float = 0.0
    name: str = "plot"


@dataclass
class TabContext:
    """What the tabs need about the result shown."""

    grid: ResultGrid | None = None             # None: no step loaded
    config: SimulationConfig | None = None     # config of the shown run (never None in use)
    model: Any = None                          # CaseModel of the shown run (never None in use)
    grid_results: KeyResults = field(default_factory=KeyResults)  # key results of `grid`
    zero: float = 0.0                          # fixed-frame angle of the chosen zero [deg]
    start: float = 0.0                         # first angle of the axes [deg]
    x_label: str = ""
    p_sat: float = 0.0                         # Pa; 0 = unknown
    units: dict[str, int] | None = None
    loading: bool = False                      # the loader is reading a step


@dataclass
class FieldMapUi:
    """Field-map tab state: the view shown and its cached heatmap."""

    view_id: str = "p"
    map: MapCache = field(default_factory=MapCache)


@dataclass
class TransientUi:
    """Transient tab state."""

    x_axis: int = 0  # 0 time, 1 crank angle
    cursor: float = 0.0
    playing: bool = False
    last_tick: float = 0.0
    motion: MotionCache = field(default_factory=MotionCache)


@dataclass
class ComparisonSide:
    """One side of the gas on / gas off comparison."""

    record: Any = None             # RunRecord (gui_app.py)
    run: CompareRun | None = None
