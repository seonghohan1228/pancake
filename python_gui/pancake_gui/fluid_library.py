"""Oil-refrigerant pairs stored as plain files in the fluid directory
(port of src/gui/fluid_library.hpp/.cpp).

    <fluids>/<pair>/pair.txt      key = value header (names, source, density law, ...)
    <fluids>/<pair>/solution.csv  c_mass_fraction,T_C,P_MPa,viscosity_mm2s

solution.csv is the solver's own `solution_table_file` format: each content
curve lists the temperature at which that content is saturated at P_MPa, with
the kinematic viscosity there. Pure-oil rows (content 0) leave P_MPa blank. One
table therefore gives both views the GUI shows: viscosity vs temperature per
content, and saturation pressure vs content.

The C++ GUI reads the table with the solver's loader and inverts the
saturation pressure with the solver's SimulationConfig::saturation_pressure.
Python cannot link the solver, so this module carries line-for-line ports of
the pieces it needs (private helpers below):

- `PropertyCurveTable` (src/config.hpp) with its interpolation,
- `_invert_csat` (src/config.hpp invert_csat),
- `_load_solution_table_csv` (src/property_table_io.cpp load_solution_table_csv),
- `_saturation_pressure` (the CURVE_TABLE branch of
  SimulationConfig::saturation_pressure, clamped as solution_table_clamp = true).

Keep them in step with the solver source. tests/test_case_model.py checks them
against the deck values that the solver gives.
"""

from __future__ import annotations

import bisect
import math
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path

GAS_SPECIES = ("PROPANE", "AIR", "R410A")  # DissolvedGasSpecies config values

_PROPERTY_REFERENCE_TEMPERATURE = 300.0  # K, SimulationConfig default


# --- number parsing with C semantics ---------------------------------------

_NUMBER_PREFIX = re.compile(
    r"[ \t\n\r\f\v]*[+-]?(?:(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|inf(?:inity)?|nan)",
    re.IGNORECASE)


def _number_prefix(text: str) -> tuple[float, int] | None:
    """(value, characters used) of the leading number in `text` (as strtod), or None."""
    match = _NUMBER_PREFIX.match(text)
    if not match:
        return None
    return float(match.group(0)), match.end()


def _stod(text: str) -> float:
    """std::stod: the leading number; ValueError when there is none."""
    parsed = _number_prefix(text)
    if parsed is None:
        raise ValueError("stod")
    return parsed[0]


def _is_number(text: str) -> bool:
    """True when strtod consumes the whole (non-empty) text."""
    parsed = _number_prefix(text)
    return bool(text) and parsed is not None and parsed[1] == len(text)


def _trim(text: str) -> str:
    return text.strip(" \t\r\n")


def _lerp(a: float, b: float, t: float) -> float:
    """std::lerp as in libstdc++ (exact at t = 1, monotonic)."""
    if (a <= 0 and b >= 0) or (a >= 0 and b <= 0):
        return t * b + (1 - t) * a
    if t == 1:
        return b
    x = a + t * (b - a)
    if (t > 1) == (b > a):
        return x if b < x else b
    return x if b > x else b


# --- solver table types (ported from src/config.hpp) ------------------------

class TableDomainError(ValueError):
    """A table query outside the digitized range (C++ std::domain_error)."""


@dataclass
class PropertyTablePoint:
    """One point of a property curve: x is the temperature [K]."""

    x: float = 0.0
    value: float = 0.0


def _bracket(axis: list[float], q: float) -> tuple[int, int, float]:
    """PropertyTable2D::bracket: (lo, hi, fraction); clamps to the end nodes."""
    if q <= axis[0]:
        return 0, 0, 0.0
    if q >= axis[-1]:
        last = len(axis) - 1
        return last, last, 0.0
    hi = bisect.bisect_right(axis, q)
    lo = hi - 1
    span = axis[hi] - axis[lo]
    return lo, hi, (q - axis[lo]) / span if span > 0.0 else 0.0


@dataclass
class PropertyCurveTable:
    """Property curves with a separate temperature grid at each pressure or mass fraction.

    Values and coordinates are SI. Interpolate in T, then the outer axis;
    optionally interpolate log(value). `clamp` holds endpoints, otherwise
    out-of-range queries raise TableDomainError.
    """

    axis: list[float] = field(default_factory=list)
    curves: list[list[PropertyTablePoint]] = field(default_factory=list)

    def empty(self) -> bool:
        """True when the table holds no curve."""
        return not self.axis or not self.curves

    def isotherm_at(self, index: int, temperature: float, clamp: bool,
                    logarithmic: bool = False) -> float:
        """Value of curve `index` at `temperature` (log value when `logarithmic`)."""
        curve = self.curves[index]
        if (not curve or not math.isfinite(temperature) or temperature <= 0
                or (not clamp and (temperature < curve[0].x or temperature > curve[-1].x))):
            raise TableDomainError("Solution curve table: temperature outside digitized range")

        def value(v: float) -> float:
            return math.log(v) if logarithmic else v

        right = bisect.bisect_left([p.x for p in curve], temperature)
        if right == len(curve):
            return value(curve[-1].value)
        if right == 0 or curve[right].x == temperature:
            return value(curve[right].value)
        left = curve[right - 1]
        weight = (temperature - left.x) / (curve[right].x - left.x)
        return _lerp(value(left.value), value(curve[right].value), weight)

    def interpolate(self, x: float, temperature: float, clamp: bool,
                    logarithmic: bool = False) -> float:
        """Value at outer-axis coordinate x and temperature."""
        if (self.empty() or not math.isfinite(x)
                or (not clamp and (x < self.axis[0] or x > self.axis[-1]))):
            raise TableDomainError(
                "Solution curve table: pressure/concentration outside digitized range")
        left, right, weight = _bracket(self.axis, x)
        # An exact node must not query an unused neighbouring temperature curve.
        if weight == 0.0:
            right = left
        if weight == 1.0:
            left = right
        a = self.isotherm_at(left, temperature, clamp, logarithmic)
        result = a if left == right else _lerp(
            a, self.isotherm_at(right, temperature, clamp, logarithmic), weight)
        return math.exp(result) if logarithmic else result


def _invert_csat(p: list[float], c: list[float], c_d: float) -> float:
    """Smallest p at which the rising-then-flat c_sat(p) reaches c_d (the bubble point)."""
    if len(p) < 2 or len(p) != len(c):
        return 0.0
    if c_d <= c[0]:
        return p[0]
    if c_d > c[-1]:
        return p[-1]  # strictly above range; '==' falls to the scan
    for idx in range(1, len(p)):
        if c[idx] < c_d:
            continue
        span = c[idx] - c[idx - 1]
        if span <= 0.0:
            return p[idx]
        frac = (c_d - c[idx - 1]) / span
        return p[idx - 1] + frac * (p[idx] - p[idx - 1])
    return p[-1]


def _saturation_pressure(solubility: PropertyCurveTable, c_d: float, temperature: float) -> float:
    """SimulationConfig::saturation_pressure for CURVE_TABLE with clamping on."""
    if c_d <= 0.0:
        return 0.0
    t = temperature if temperature > 0.0 else _PROPERTY_REFERENCE_TEMPERATURE
    if solubility.empty():
        raise TableDomainError("Missing solution curve table")
    concentrations = [solubility.isotherm_at(i, t, True) for i in range(len(solubility.axis))]
    return _invert_csat(solubility.axis, concentrations, c_d)


def _split_csv(line: str) -> list[str]:
    """Comma split as std::getline(ss, cell, ','): a trailing empty cell is dropped."""
    cells = [_trim(cell) for cell in line.split(",")]
    if cells and line.endswith(","):
        cells.pop()
    return cells if line else []


def _strip_bom_and_cr(line: str) -> str:
    if line.startswith("﻿"):
        line = line[1:]
    if line.endswith("\r"):
        line = line[:-1]
    return line


def _load_solution_table_csv(path: Path) -> tuple[PropertyCurveTable, PropertyCurveTable, str]:
    """Port of FluidProperties::load_solution_table_csv.

    Returns (solubility c_sat(p, T), viscosity nu(c, T), error). P_MPa is
    absolute; c is refrigerant mass / solution mass. Pure-oil rows have blank
    P_MPa. On failure both tables are empty and error names the file and line.
    """
    pressure_curves: dict[float, list[PropertyTablePoint]] = {}
    concentration_curves: dict[float, list[PropertyTablePoint]] = {}
    solubility, viscosity = PropertyCurveTable(), PropertyCurveTable()
    line_number = 1
    try:
        try:
            lines = Path(path).read_bytes().decode("utf-8", errors="replace").split("\n")
        except OSError:
            raise RuntimeError("cannot read table")
        if lines and lines[-1] == "":
            lines.pop()
        if not lines:
            raise RuntimeError("cannot read table")
        header = _split_csv(_strip_bom_and_cr(lines[0]))

        def column(name: str) -> int:
            for i, cell in enumerate(header):
                if cell.lower() == name.lower():
                    return i
            raise RuntimeError(f"missing column {name}")

        c_column, t_column = column("c_mass_fraction"), column("T_C")
        p_column, nu_column = column("P_MPa"), column("viscosity_mm2s")
        needed = max(c_column, t_column, p_column, nu_column) + 1
        for raw in lines[1:]:
            line_number += 1
            line = _trim(_strip_bom_and_cr(raw))
            if not line or line[0] == "#":
                continue
            cells = _split_csv(line)
            # A reordered blank oil-pressure column may be the last cell.
            if line.endswith(","):
                cells.append("")
            if len(cells) < needed:
                raise RuntimeError("too few columns")

            def number(index: int) -> float:
                parsed = _number_prefix(cells[index])
                if parsed is None:
                    raise RuntimeError("stod")
                value, used = parsed
                if used != len(cells[index]) or not math.isfinite(value):
                    raise RuntimeError("invalid numeric value")
                return value

            c = number(c_column)
            t = number(t_column) + 273.15
            nu = number(nu_column) * 1e-6
            if c < 0 or c > 1 or t <= 0 or nu <= 0 or not math.isfinite(t) or not math.isfinite(nu):
                raise RuntimeError("require 0 <= c <= 1, T > 0 K, nu > 0")
            concentration_curves.setdefault(c, []).append(PropertyTablePoint(t, nu))
            if c == 0:
                if cells[p_column]:
                    raise RuntimeError("pure-oil rows need blank pressure")
            else:
                pressure = number(p_column) * 1e6
                if pressure <= 0 or not math.isfinite(pressure):
                    raise RuntimeError("require positive absolute pressure")
                pressure_curves.setdefault(pressure, []).append(PropertyTablePoint(t, c))
        # c = 0 can also carry a fixed-property surrogate with no tracked dissolved species.
        viscosity_only = (not pressure_curves and len(concentration_curves) == 1
                          and next(iter(concentration_curves)) == 0)

        def finish(groups: dict[float, list[PropertyTablePoint]], table: PropertyCurveTable,
                   saturation: bool) -> None:
            if len(groups) < 2 and not (viscosity_only and not saturation):
                raise RuntimeError("need at least two pressure/concentration curves")
            for axis in sorted(groups):
                points = sorted(groups[axis], key=lambda point: point.x)
                if len(points) < 2:
                    raise RuntimeError("each curve needs at least two temperatures")
                for i in range(1, len(points)):
                    if points[i].x <= points[i - 1].x:
                        raise RuntimeError("duplicate temperature in curve")
                    if saturation and points[i].value >= points[i - 1].value:
                        raise RuntimeError("solubility must decrease with T along each isobar")
                table.axis.append(axis)
                table.curves.append(points)

        if not viscosity_only:
            finish(pressure_curves, solubility, True)
        finish(concentration_curves, viscosity, False)
    except RuntimeError as error:
        return PropertyCurveTable(), PropertyCurveTable(), f"{path} line {line_number}: {error}"
    return solubility, viscosity, ""


# --- GUI fluid pair --------------------------------------------------------

@dataclass
class PropertyValue:
    """Range check result of one property query.

    `in_range` is False when the query left the digitized table; the value is
    then the clamped end value.
    """

    value: float = 0.0
    in_range: bool = True


@dataclass
class FluidPair:
    """One oil-refrigerant pair (header + loaded tables)."""

    # Header (pair.txt)
    id: str = ""            # folder name
    name: str = ""          # display name
    oil: str = ""
    refrigerant: str = ""
    source: str = ""        # citation or "synthetic"
    note: str = ""          # e.g. "example only, not for design"
    # Optional gas-phase block: the solver's gas data for released refrigerant
    # (R410A real-fluid EOS; PROPANE, AIR ideal gas). Without it the pair runs
    # FBNS only (the pressure plateau needs only the saturation pressure).
    has_gas_phase: bool = False
    solver_species: str = "PROPANE"     # dissolved_gas_species value; valid if has_gas_phase
    density_intercept: float = 954.9    # kg/m^3 at 0 degC
    density_slope: float = -0.7284      # kg/(m^3 K)
    oil_vapour_pressure: float = 500.0  # Pa (vaporous cavitation pressure)
    specific_heat: float = 2010.0       # J/(kg K)
    thermal_conductivity: float = 0.13  # W/(m K)
    table_file: Path | None = None      # absolute path of solution.csv
    # Caloric data for thermal gas release (COUPLED); optional.
    dissolved_heat_capacity: float = -1.0       # J/(kg K) of dissolved refrigerant; <= 0 unknown
    desorption_energy: float = math.nan         # J/kg, u_gas - u_dissolved
    gas_heat_capacity_cv: float = -1.0          # J/(kg K) free gas; <= 0 from the species model
    gas_thermal_conductivity: float = 0.0       # W/(m K) free gas
    gas_viscosity: float = 0.0                  # Pa s free gas (gas release with transport)

    # Loaded tables (SI: c in kg/kg, T in K, p in Pa, nu in m^2/s)
    solubility: PropertyCurveTable = field(default_factory=PropertyCurveTable)  # c_sat(p, T)
    viscosity: PropertyCurveTable = field(default_factory=PropertyCurveTable)   # nu(c, T)

    def has_caloric_data(self) -> bool:
        """True when the dissolved heat capacity and desorption energy are given."""
        return self.dissolved_heat_capacity > 0.0 and math.isfinite(self.desorption_energy)

    def loaded(self) -> bool:
        """True when both tables are loaded."""
        return not self.solubility.empty() and not self.viscosity.empty()

    def density(self, temperature_k: float) -> float:
        """Liquid density, linear in temperature [kg/m^3]."""
        return self.density_intercept + self.density_slope * (temperature_k - 273.15)

    def kinematic_viscosity(self, content: float, temperature_k: float) -> PropertyValue:
        """Kinematic viscosity [m^2/s] at content c [kg/kg] and T [K], log(nu) interpolation."""
        if self.viscosity.empty():
            return PropertyValue(math.nan, False)
        in_range = self.viscosity.axis[0] <= content <= self.viscosity.axis[-1]
        t_min, t_max = self.temperature_range(content)
        in_range = in_range and t_min <= temperature_k <= t_max
        return PropertyValue(self.viscosity.interpolate(content, temperature_k, True, True), in_range)

    def dynamic_viscosity(self, content: float, temperature_k: float) -> PropertyValue:
        """Dynamic viscosity [Pa s] = density x kinematic viscosity."""
        out = self.kinematic_viscosity(content, temperature_k)
        out.value *= self.density(temperature_k)
        return out

    def saturation_pressure(self, content: float, temperature_k: float) -> PropertyValue:
        """Saturation (bubble-point) pressure [Pa] of content c at T."""
        if self.solubility.empty() or content <= 0.0:
            return PropertyValue(0.0, not self.solubility.empty())
        value = _saturation_pressure(self.solubility, content, temperature_k)
        # In range when the content is reached on the isotherm, i.e. the inverted
        # pressure lies strictly inside the table pressure axis or hits a node.
        c_iso = [self.solubility.isotherm_at(i, temperature_k, True)
                 for i in range(len(self.solubility.axis))]
        t_lo = min(curve[0].x for curve in self.solubility.curves)
        t_hi = max(curve[-1].x for curve in self.solubility.curves)
        in_range = min(c_iso) <= content <= max(c_iso) and t_lo <= temperature_k <= t_hi
        return PropertyValue(value, in_range)

    def saturated_content(self, pressure_pa: float, temperature_k: float) -> PropertyValue:
        """Content [kg/kg] in equilibrium with refrigerant at pressure p and T."""
        if self.solubility.empty():
            return PropertyValue(math.nan, False)
        value = self.solubility.interpolate(pressure_pa, temperature_k, True)
        in_range = self.solubility.axis[0] <= pressure_pa <= self.solubility.axis[-1]
        if in_range:
            try:
                self.solubility.interpolate(pressure_pa, temperature_k, False)
            except TableDomainError:
                in_range = False
        return PropertyValue(value, in_range)

    def content_min(self) -> float:
        """Lowest content of the table [kg/kg]."""
        return 0.0 if self.viscosity.empty() else self.viscosity.axis[0]

    def content_max(self) -> float:
        """Highest content of the table [kg/kg]."""
        return 0.0 if self.viscosity.empty() else self.viscosity.axis[-1]

    def temperature_range(self, content: float) -> tuple[float, float]:
        """(t_min, t_max) [K] covered by both curves bracketing `content`; NaN when empty."""
        if self.viscosity.empty():
            return math.nan, math.nan
        axis = self.viscosity.axis
        lo = 0
        for i, value in enumerate(axis):
            if value <= content:
                lo = i
        hi = min(lo + (1 if axis[lo] < content else 0), len(axis) - 1)
        curves = self.viscosity.curves
        t_min = max(curves[lo][0].x, curves[hi][0].x)
        t_max = min(curves[lo][-1].x, curves[hi][-1].x)
        return t_min, t_max


@dataclass
class SolutionRow:
    """One row of solution.csv in display units, for the table editor."""

    content: float = 0.0         # kg/kg
    temperature_c: float = 0.0   # degC
    pressure_mpa: float = 0.0    # MPa abs; NaN for pure oil
    viscosity_mm2s: float = 0.0  # mm^2/s


def species_name(species: str) -> str:
    """Config name of a gas species ("PROPANE" for anything unknown)."""
    return species if species in GAS_SPECIES else "PROPANE"


def _read_key_values(path: Path) -> tuple[dict[str, str], str]:
    """`key = value` lines of pair.txt; (values, error)."""
    try:
        text = Path(path).read_bytes().decode("utf-8", errors="replace")
    except OSError:
        return {}, f"cannot read {path}"
    values: dict[str, str] = {}
    for raw in text.split("\n"):
        line = _trim(raw)
        if line.startswith("﻿"):
            line = line[1:]
        if not line or line[0] == "#":
            continue
        key, eq, value = line.partition("=")
        if eq:
            values[_trim(key)] = _trim(value)
    return values, ""


def load_fluid_pair(folder: str | Path) -> tuple[FluidPair | None, str]:
    """Loads a pair header (pair.txt) and its table.

    Returns (pair, "") on success and (None, error) on failure.
    """
    folder = Path(folder)
    pair = FluidPair(id=folder.name)
    values, error = _read_key_values(folder / "pair.txt")
    if error:
        return None, error

    def text(key: str, fallback: str = "") -> str:
        return values.get(key, fallback)

    number_error = ""

    def number(key: str, fallback: float) -> float:
        nonlocal number_error
        if key not in values:
            return fallback
        try:
            return _stod(values[key])
        except ValueError:
            number_error = f"pair.txt: {key} is not a number"
            return fallback

    pair.name = text("name", pair.id)
    pair.oil = text("oil")
    pair.refrigerant = text("refrigerant")
    pair.source = text("source")
    pair.note = text("note")
    # gas_model (rev. 3); solver_species is the earlier name of the same key.
    gas_model = text("gas_model") or text("solver_species")
    pair.has_gas_phase = bool(gas_model)
    if pair.has_gas_phase:
        if gas_model not in GAS_SPECIES:
            return None, "pair.txt: gas_model must be R410A, PROPANE or AIR"
        pair.solver_species = gas_model
    pair.density_intercept = number("density_intercept_kg_m3", pair.density_intercept)
    pair.density_slope = number("density_slope_kg_m3_K", pair.density_slope)
    pair.oil_vapour_pressure = number("oil_vapour_pressure_Pa", pair.oil_vapour_pressure)
    pair.specific_heat = number("specific_heat_J_kgK", pair.specific_heat)
    pair.thermal_conductivity = number("thermal_conductivity_W_mK", pair.thermal_conductivity)
    pair.dissolved_heat_capacity = number("dissolved_heat_capacity_J_kgK", pair.dissolved_heat_capacity)
    pair.desorption_energy = number("desorption_energy_J_kg", pair.desorption_energy)
    pair.gas_heat_capacity_cv = number("gas_heat_capacity_cv_J_kgK", pair.gas_heat_capacity_cv)
    pair.gas_thermal_conductivity = number("gas_thermal_conductivity_W_mK", pair.gas_thermal_conductivity)
    pair.gas_viscosity = number("gas_viscosity_Pa_s", pair.gas_viscosity)
    if number_error:
        return None, number_error
    pair.table_file = (folder / text("table", "solution.csv")).absolute()
    pair.solubility, pair.viscosity, error = _load_solution_table_csv(pair.table_file)
    if error:
        return None, error
    if pair.solubility.empty():
        return None, "solution table has no saturation curves (content > 0 rows)"
    return pair, ""


def read_solution_rows(csv: str | Path) -> tuple[list[SolutionRow], str]:
    """Reads solution.csv rows for the table editor; (rows, error), error "" on success."""
    try:
        text = Path(csv).read_bytes().decode("utf-8", errors="replace")
    except OSError:
        return [], f"cannot read {csv}"
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    rows: list[SolutionRow] = []
    # The first line is the header (column order fixed by write_solution_rows).
    for number, raw in enumerate(lines[1:], start=2):
        line = _trim(raw)
        if not line or line[0] == "#":
            continue
        cells = _split_csv(line)
        if line.endswith(","):
            cells.append("")
        if len(cells) < 4:
            return [], f"line {number}: expected 4 columns"
        try:
            rows.append(SolutionRow(
                content=_stod(cells[0]),
                temperature_c=_stod(cells[1]),
                pressure_mpa=math.nan if not cells[2] else _stod(cells[2]),
                viscosity_mm2s=_stod(cells[3])))
        except ValueError:
            return [], f"line {number}: not a number"
    return rows, ""


def _format_10g(value: float) -> str:
    """A double as std::ostream with setprecision(10) writes it."""
    if math.isnan(value):
        return "nan"
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return "%.10g" % value


def write_solution_rows(csv: str | Path, rows: list[SolutionRow]) -> str:
    """Writes solution.csv rows (header included); returns an error or ""."""
    lines = ["c_mass_fraction,T_C,P_MPa,viscosity_mm2s"]
    for row in rows:
        pressure = (_format_10g(row.pressure_mpa)
                    if math.isfinite(row.pressure_mpa) and row.content > 0.0 else "")
        lines.append(f"{_format_10g(row.content)},{_format_10g(row.temperature_c)},"
                     f"{pressure},{_format_10g(row.viscosity_mm2s)}")
    try:
        Path(csv).write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    except OSError:
        return f"cannot write {csv}"
    return ""


def parse_pasted_rows(text: str) -> tuple[list[SolutionRow], str]:
    """Parses tab-, comma- or semicolon-separated text pasted from a spreadsheet.

    Accepts an optional header line. Returns (rows, error); error is "" on success.
    """
    rows: list[SolutionRow] = []
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    for number, raw in enumerate(lines, start=1):
        line = _trim(raw)
        if not line:
            continue
        cells = [_trim(cell) for cell in re.split(r"[\t,;]", line)]
        if len(cells) < 4 or not _is_number(cells[0]):
            if number == 1:
                continue  # header line
            return [], (f"row {number}: expected content, temperature, saturation pressure, "
                        "viscosity")
        if not _is_number(cells[3]):
            return [], f"row {number}: viscosity is not a number"
        try:
            temperature = _stod(cells[1])
        except ValueError:
            # The C++ GUI throws here (uncaught std::stod); report it as a bad row.
            return [], (f"row {number}: expected content, temperature, saturation pressure, "
                        "viscosity")
        rows.append(SolutionRow(
            content=_stod(cells[0]),
            temperature_c=temperature,
            pressure_mpa=_stod(cells[2]) if _is_number(cells[2]) else math.nan,
            viscosity_mm2s=_stod(cells[3])))
    if not rows:
        return rows, "no data rows found"
    return rows, ""


class FluidLibrary:
    """Fluid directory: list, load, save, copy pairs."""

    def __init__(self, root: str | Path | None = None):
        self.root = Path(root) if root else None

    def set_root(self, root: str | Path | None) -> None:
        """Changes the fluid directory."""
        self.root = Path(root) if root else None

    def list(self) -> list[str]:
        """Pair folder names (those containing pair.txt), sorted."""
        if self.root is None or not self.root.is_dir():
            return []
        try:
            return sorted(entry.name for entry in self.root.iterdir()
                          if entry.is_dir() and (entry / "pair.txt").exists())
        except OSError:
            return []

    def load(self, id: str) -> tuple[FluidPair | None, str]:
        """Loads one pair; (pair, "") or (None, error)."""
        if self.root is None:
            return None, f"cannot read {Path(id) / 'pair.txt'}"
        return load_fluid_pair(self.root / id)

    def find_by_table(self, table: str | Path | None) -> str:
        """Id of the pair whose solution.csv is the file `table`; "" if none."""
        if not table or self.root is None:
            return ""
        for id in self.list():
            try:
                if (self.root / id / "solution.csv").samefile(table):
                    return id
            except OSError:
                continue
        return ""

    def save(self, pair: FluidPair, rows: list[SolutionRow]) -> str:
        """Writes pair.txt and solution.csv into <root>/<pair.id>/ and loads them back.

        Returns an error message, or "" on success.
        """
        folder = Path(self.root or ".") / pair.id
        try:
            folder.mkdir(parents=True, exist_ok=True)
        except OSError:
            return f"cannot create {folder}"
        g = _format_10g
        lines = [
            "# Oil-refrigerant pair for the pancake GUI. Format: fluids/README.md",
            f"name = {pair.name}",
            f"oil = {pair.oil}",
            f"refrigerant = {pair.refrigerant}",
            f"source = {pair.source}",
            f"note = {pair.note}",
            (f"gas_model = {species_name(pair.solver_species)}" if pair.has_gas_phase
             else "# no gas_model: FBNS only (no gas transport)"),
            f"density_intercept_kg_m3 = {g(pair.density_intercept)}",
            f"density_slope_kg_m3_K = {g(pair.density_slope)}",
            f"oil_vapour_pressure_Pa = {g(pair.oil_vapour_pressure)}",
            f"specific_heat_J_kgK = {g(pair.specific_heat)}",
            f"thermal_conductivity_W_mK = {g(pair.thermal_conductivity)}",
            "table = solution.csv",
        ]
        if pair.gas_viscosity > 0.0:
            lines.append(f"gas_viscosity_Pa_s = {g(pair.gas_viscosity)}")
        if pair.has_gas_phase:
            if pair.gas_heat_capacity_cv > 0.0:
                lines.append(f"gas_heat_capacity_cv_J_kgK = {g(pair.gas_heat_capacity_cv)}")
            if pair.gas_thermal_conductivity > 0.0:
                lines.append(f"gas_thermal_conductivity_W_mK = {g(pair.gas_thermal_conductivity)}")
        if pair.has_caloric_data():
            lines.append(f"dissolved_heat_capacity_J_kgK = {g(pair.dissolved_heat_capacity)}")
            lines.append(f"desorption_energy_J_kg = {g(pair.desorption_energy)}")
        try:
            (folder / "pair.txt").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
        except OSError:
            return "cannot write pair.txt"
        error = write_solution_rows(folder / "solution.csv", rows)
        if error:
            return error
        # Load back with the solver's loader: a table it rejects is reported now.
        _, error = load_fluid_pair(folder)
        return error

    def copy(self, from_id: str, to_id: str) -> str:
        """Copies a pair folder under a new id; returns an error or ""."""
        root = Path(self.root or ".")
        target = root / to_id
        if target.exists():
            return f"a pair named '{to_id}' already exists"
        try:
            shutil.copytree(root / from_id, target)
        except OSError as error:
            return f"copy failed: {error}"
        return ""
