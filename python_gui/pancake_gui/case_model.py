"""Engineer-level case model and its two mappings to the solver config
(port of src/gui/case_model.hpp/.cpp).

Panels edit a `CaseModel` only. `to_config` writes the solver keys derived from
the case onto a base config; `from_config` reads a case back from any config.
A loaded config keeps every value the GUI does not show: `to_config` rewrites
only the key groups whose case inputs changed relative to the case that was
read from the file (`original`). For a new case (no original) every group is
written. Model choices follow docs/GUI_LGE_PLAN.md section 4 and the deck runs
(FBNS plateau for dissolved gas, COUPLED for gas transport).

GUI-only settings (pair id, angle zero, mesh level label, cores, ...) live in
`#@gui key = value` comment lines; the solver ignores comments, so the config
file remains the only case format.

The config is `solver_config.SimulationConfig` (the solver's own text); keys
and enum values are the solver's config names (src/config.hpp to_config_text).
The inlet lines (`inlet_circular`, `inlet_groove`, `inlet_species`) are read
into `InletConfig` objects and written back exactly as the solver's writer
does, so a config that did not change keeps its exact text.
"""

from __future__ import annotations

import copy
import enum
import math
from dataclasses import dataclass, field
from pathlib import Path

from .fluid_library import FluidPair
from .solver_config import SimulationConfig, format_double

_PI = 3.14159265358979323846
_STEADY_PSEUDO_STEP = 2e-5  # s, as in the deck steady runs


class AnalysisType(enum.Enum):
    """Steady or transient analysis."""
    Steady = enum.auto()
    Transient = enum.auto()


class ShaftPosition(enum.Enum):
    """Steady shaft position: found by load balance, or fixed by the user."""
    LoadBalance = enum.auto()
    Fixed = enum.auto()


class GasModel(enum.Enum):
    """Gas model with dissolved gas on: FBNS + LOCAL_PSAT (Plateau) or COUPLED (Transport)."""
    Plateau = enum.auto()
    Transport = enum.auto()


class FeedType(enum.Enum):
    """Oil feed: circular hole or axial groove."""
    Hole = enum.auto()
    Groove = enum.auto()


class MeshLevel(enum.Enum):
    """Named mesh resolutions (Custom = the user's cell counts)."""
    Coarse = enum.auto()
    Medium = enum.auto()
    Fine = enum.auto()
    Custom = enum.auto()


class LoadAbscissa(enum.Enum):
    """First column of a load table."""
    CrankAngle = enum.auto()
    Time = enum.auto()


class LoadFormat(enum.Enum):
    """Load columns of a load table."""
    MagnitudeDirection = enum.auto()
    Components = enum.auto()


class LoadTableBody(enum.Enum):
    """Body a load table describes (load_table_applies_to). The solver moves the
    bearing: Bearing rows are applied as written, Shaft rows reversed."""
    Bearing = enum.auto()
    Shaft = enum.auto()


def mesh_level_cells(level: MeshLevel) -> tuple[int, int]:
    """(n_theta, n_z) cells of a mesh level; Custom returns (0, 0)."""
    return {
        MeshLevel.Coarse: (180, 48),
        MeshLevel.Medium: (360, 96),
        MeshLevel.Fine: (720, 192),
    }.get(level, (0, 0))


def mesh_level_name(level: MeshLevel) -> str:
    """Name stored in the `#@gui mesh_level` line."""
    return {
        MeshLevel.Coarse: "coarse",
        MeshLevel.Medium: "medium",
        MeshLevel.Fine: "fine",
    }.get(level, "custom")


@dataclass
class FeedInput:
    """Oil feed (hole or groove)."""

    type: FeedType = FeedType.Hole
    angle_deg: float = 90.0                # centre, fixed frame, direction of rotation
    hole_diameter: float = 2.0e-3          # m
    hole_axial_position: float = -1.0      # m from z = 0; < 0 means mid-length
    groove_width_deg: float = 10.0
    supply_overpressure: float = 0.3e5     # Pa above ambient
    supply_temperature: float = -1.0       # K; < 0 means ambient
    turns_with_shaft: bool = False         # transient FBNS only


@dataclass
class LoadTableInput:
    """Transient load table. `file` is None when no table is chosen (constant load)."""

    file: Path | None = None
    abscissa: LoadAbscissa = LoadAbscissa.CrankAngle
    format: LoadFormat = LoadFormat.MagnitudeDirection
    applies_to: LoadTableBody = LoadTableBody.Bearing
    frequency_hz: float = 0.0     # crank-angle tables: cycles per second
    phase_offset_deg: float = 0.0
    scale: float = 1.0


@dataclass
class HousingInput:
    """Housing (bush) and shaft heat transfer for thermal cases."""

    outer_diameter: float = 0.0          # m; <= 0 means 2.2 R (solver default 1.1 R)
    conductivity: float = 15.0           # W/(m K)
    outer_heat_transfer: float = 40.0    # W/(m^2 K)
    shaft_heat_transfer: float = 500.0   # W/(m^2 K)
    shaft_area_ratio: float = 1.0


@dataclass
class ConvergenceInput:
    """Tolerances and iteration limits."""

    force_tolerance: float = 1e-3      # load balance |F + W| / |W|
    outer_tolerance: float = 1e-6      # pressure / temperature change per outer iteration
    outer_max_iterations: int = 200
    inner_tolerance: float = 1e-10     # film equations (FBNS residual)
    inner_max_iterations: int = 200
    transport_tolerance: float = 1e-10  # COUPLED nonlinear tolerance
    motion_tolerance: float = 1e-6      # transient load-position coupling
    motion_max_iterations: int = 30
    field_view_interval: int = 2        # steady: field snapshot every N outer iterations (live view)


@dataclass
class CaseModel:
    """Engineer-level inputs (SI units)."""

    # Geometry
    bearing_diameter: float = 0.040    # D = 2R [m] (generic new-case values, not LGE data)
    bearing_length: float = 0.020      # L [m]
    radial_clearance: float = 20e-6    # c [m]
    feed: FeedInput = field(default_factory=FeedInput)
    tilt_angle: float = 0.0            # gamma [rad] (slope dh/dz)
    tilt_direction_deg: float = 0.0

    # Operating conditions
    analysis: AnalysisType = AnalysisType.Steady
    position: ShaftPosition = ShaftPosition.LoadBalance
    speed: float = 314.1592653589793   # rad/s (3000 rpm)
    load: float = 0.0                  # N (steady)
    load_direction_deg: float = 270.0  # direction of the load ON THE SHAFT, fixed frame (deck p18: -Y)
    load_table: LoadTableInput = field(default_factory=LoadTableInput)  # transient
    moving_mass: float = 1.0           # kg (transient)
    fixed_eccentricity_ratio: float = 0.5  # fixed shaft position mode
    fixed_attitude_deg: float = 0.0
    ambient_pressure: float = 101325.0     # Pa abs
    ambient_temperature: float = 333.15    # K
    film_temperature: float = -1.0         # K, isothermal film; <= 0 means ambient
                                           # (set by the two-step thermal route)

    # Fluid
    fluid_pair: str = ""               # id in the fluid directory
    saturated: bool = True             # content = saturated at ambient p, T
    content: float = 0.0               # kg/kg when not saturated
    roughness_shaft: float = 0.0       # RMS [m]
    roughness_bush: float = 0.0

    # Model
    dissolved_gas: bool = True
    gas_model: GasModel = GasModel.Plateau
    thermal: bool = False
    housing: HousingInput = field(default_factory=HousingInput)

    # Mesh and time
    mesh_level: MeshLevel = MeshLevel.Medium
    n_theta: int = 360
    n_z: int = 96
    cross_film_layers: int = 16
    steps_per_revolution: int = 1440
    revolutions: float = 3.0
    outputs_per_revolution: int = 36

    convergence: ConvergenceInput = field(default_factory=ConvergenceInput)
    cores: int = 1


@dataclass
class CaseRead:
    """Result of reading a config into a case."""

    model: CaseModel = field(default_factory=CaseModel)
    # Config keys whose value differs from what the GUI would write for this case
    # on a new file: settings the GUI does not show. They are kept on save.
    hidden_keys: list[str] = field(default_factory=list)
    # One-sentence notes about what could not be represented (shown in the log).
    notes: list[str] = field(default_factory=list)


# GUI metadata stored in `#@gui key = value` comment lines.
GuiMeta = dict[str, str]


# --- small helpers ---------------------------------------------------------

def _wrap_degrees(deg: float) -> float:
    out = math.fmod(deg, 360.0)
    if out < 0.0:
        out += 360.0
    return out


def _near(a: float, b: float, rel: float = 1e-9) -> bool:
    return abs(a - b) <= rel * max(1.0, abs(a), abs(b))


def _lround(x: float) -> int:
    """std::lround: halves away from zero."""
    return int(math.copysign(math.floor(abs(x) + 0.5), x))


def _atoi(text: str) -> int:
    text = text.lstrip()
    sign, digits = 1, ""
    if text[:1] in ("+", "-"):
        sign, text = (-1 if text[0] == "-" else 1), text[1:]
    for ch in text:
        if not ("0" <= ch <= "9"):
            break
        digits += ch
    return sign * int(digits) if digits else 0


# --- inlets: the solver's InletConfig and its text form ----------------------

_INLET_KEYS = ("inlet_circular", "inlet_groove")
_INLET_PLACEHOLDER = "# inlet_groove = 90.0 10.0 2e5"  # the writer's line when there is no inlet


@dataclass
class InletConfig:
    """Port of the solver's InletConfig (one inlet_circular / inlet_groove line)."""

    type: str = "CIRCULAR"        # "CIRCULAR" or "GROOVE"
    theta: float = 0.0            # centre angular position [deg]
    z: float = 0.0                # centre axial position [m] (CIRCULAR)
    size: float = 0.0             # radius [m] for CIRCULAR, angular width [deg] for GROOVE
    p_supply: float = 0.0         # supply pressure [Pa]
    feeds_fresh_oil: bool = False  # True when the line gives t_supply
    t_supply: float = 0.0         # fresh-oil supply temperature [K]
    mixing_lambda: float = 1.0
    supply_flow_rate: float = 0.0
    dissolved_gas: float = -1.0   # incoming liquid composition; -1 inherits the initial charge
    free_gas_mass_fraction: float = 0.0


def _leading_numbers(value: str) -> list[float]:
    """Whitespace-separated numbers up to the first token that is not one (as `ss >> x`)."""
    numbers = []
    for token in value.split():
        try:
            numbers.append(float(token))
        except ValueError:
            break
    return numbers


def read_inlets(cfg: SimulationConfig) -> list[InletConfig]:
    """Inlets of a config in file order, as the solver's parser reads them."""
    inlets: list[InletConfig] = []
    for entry in cfg.entries:
        if entry.key in _INLET_KEYS:
            numbers = _leading_numbers(entry.value)
            inlet = InletConfig(type="CIRCULAR" if entry.key == "inlet_circular" else "GROOVE")
            if inlet.type == "CIRCULAR":
                required = ["theta", "z", "size", "p_supply"]
            else:
                required = ["theta", "size", "p_supply"]
            for name, number in zip(required, numbers):
                setattr(inlet, name, number)
            optional = numbers[len(required):]
            if len(optional) >= 1:
                inlet.t_supply = optional[0]
                inlet.feeds_fresh_oil = True
            if len(optional) >= 2:
                inlet.mixing_lambda = optional[1]
            if len(optional) >= 3:
                inlet.supply_flow_rate = optional[2]
            inlets.append(inlet)
        elif entry.key == "inlet_species":
            numbers = _leading_numbers(entry.value)
            if len(numbers) >= 3 and 0 <= int(numbers[0]) < len(inlets):
                inlets[int(numbers[0])].dissolved_gas = numbers[1]
                inlets[int(numbers[0])].free_gas_mass_fraction = numbers[2]
    return inlets


def write_inlets(cfg: SimulationConfig, inlets: list[InletConfig]) -> None:
    """Replaces the inlet lines of `cfg` with `inlets`, written as the solver's writer does.

    The lambda / flow-rate tokens depend on `groove_mixing_model`, so call this
    after that key is final.
    """
    from .solver_config import Entry  # local: Entry is an implementation detail of the config

    d = format_double
    pinned = cfg.get("groove_mixing_model", "PINNED") == "PINNED"
    lines = []
    for inlet in inlets:
        if inlet.type == "CIRCULAR":
            key, values = "inlet_circular", [inlet.theta, inlet.z, inlet.size, inlet.p_supply]
        else:
            key, values = "inlet_groove", [inlet.theta, inlet.size, inlet.p_supply]
        if inlet.feeds_fresh_oil:
            values.append(inlet.t_supply)
            if not pinned:
                values += [inlet.mixing_lambda, inlet.supply_flow_rate]
        lines.append(Entry(key, " ".join(d(v) for v in values)))
    if not lines:
        lines.append(Entry("", text=_INLET_PLACEHOLDER))
    species = [Entry("inlet_species", f"{index} {d(inlet.dissolved_gas)} {d(inlet.free_gas_mass_fraction)}")
               for index, inlet in enumerate(inlets)
               if inlet.dissolved_gas != -1 or inlet.free_gas_mass_fraction != 0]

    kept: list = []
    inlet_at = species_at = None
    for entry in cfg.entries:
        if entry.key in _INLET_KEYS or (not entry.key and entry.text.strip() == _INLET_PLACEHOLDER):
            if inlet_at is None:
                inlet_at = len(kept)
            continue
        if entry.key == "inlet_species":
            if species_at is None:
                species_at = len(kept)
            continue
        kept.append(entry)
    if inlet_at is None:
        inlet_at = len(kept)
    kept[inlet_at:inlet_at] = lines
    if species_at is None:
        # The writer puts inlet_species after the blank line that ends the inlet block.
        species_at = inlet_at + len(lines)
        if species_at < len(kept) and not kept[species_at].key and not kept[species_at].text.strip():
            species_at += 1
    elif species_at >= inlet_at:
        species_at += len(lines)
    kept[species_at:species_at] = species
    cfg.entries = kept


# --- model rules -------------------------------------------------------------

def effective_content(model: CaseModel, pair: FluidPair | None) -> float:
    """Content actually used by the case [kg/kg] (saturated or given)."""
    if not model.saturated or pair is None or not pair.loaded():
        return model.content
    return pair.saturated_content(model.ambient_pressure, model.ambient_temperature).value


def uses_coupled(model: CaseModel, pair: FluidPair | None) -> bool:
    """True when the case runs the COUPLED solver.

    Gas transport chosen, or a thermal case with refrigerant in the oil (FBNS
    film energy needs pure oil).
    """
    m = model
    if m.dissolved_gas and m.gas_model == GasModel.Transport:
        return True
    # Steady FBNS film energy (finite-volume form) needs a gas-free film (pure
    # oil); with refrigerant in the oil a steady thermal case runs COUPLED.
    # Transient thermal uses the simplified FBNS form.
    return m.thermal and m.analysis == AnalysisType.Steady and effective_content(m, pair) > 0.0


def unsupported_reason(model: CaseModel, pair: FluidPair | None) -> str:
    """One sentence when the model choices form a combination the solver does not
    support (the Solution node turns red); "" when supported."""
    m = model
    coupled = uses_coupled(m, pair)
    pair_loaded = pair is not None and pair.loaded()
    if coupled and pair_loaded and not pair.has_gas_phase:
        if not (m.dissolved_gas and m.gas_model == GasModel.Transport):
            return ("A steady thermal case with refrigerant in the oil uses gas transport, which "
                    "needs gas-phase data; this pair has none.")
        return "This pair has no gas-phase data; gas transport is not available."
    if m.analysis == AnalysisType.Transient and coupled:
        return ("Gas transport is available for steady cases only; transient cases use the "
                "pressure-plateau gas model.")
    if m.feed.turns_with_shaft and (coupled or m.analysis != AnalysisType.Transient):
        return "A feed that turns with the shaft is available only in transient plateau cases."
    if coupled and m.dissolved_gas and pair_loaded and not (pair.gas_viscosity > 0.0):
        return "Gas transport needs the free-gas viscosity of the refrigerant in the fluid pair."
    if coupled and m.thermal and m.dissolved_gas and pair_loaded and not pair.has_caloric_data():
        return ("Thermal analysis with gas release needs caloric data in the fluid pair "
                "(dissolved heat capacity, desorption energy).")
    return ""


def _revolution_period(m: CaseModel) -> float:
    return 2.0 * _PI / abs(m.speed) if m.speed != 0.0 else 0.0


# --- key groups: each lists the case inputs it depends on --------------------

def _geometry_inputs(m: CaseModel):
    return (m.bearing_diameter, m.bearing_length, m.radial_clearance)


def _tilt_inputs(m: CaseModel):
    return (m.tilt_angle, m.tilt_direction_deg)


def _speed_inputs(m: CaseModel):
    return (m.speed,)


def _fluid_inputs(m: CaseModel):
    return (m.fluid_pair, m.saturated, m.content, m.ambient_pressure, m.ambient_temperature,
            m.film_temperature, m.dissolved_gas, m.gas_model, m.thermal, m.analysis)


def _feed_inputs(m: CaseModel):
    return (m.feed, m.bearing_length, m.speed) + _fluid_inputs(m)


def _motion_inputs(m: CaseModel):
    return (m.analysis, m.position, m.load, m.load_direction_deg, m.load_table, m.moving_mass,
            m.fixed_eccentricity_ratio, m.fixed_attitude_deg, m.radial_clearance)


def _roughness_inputs(m: CaseModel):
    return (m.roughness_shaft, m.roughness_bush)


def _thermal_inputs(m: CaseModel):
    return (m.housing, m.cross_film_layers, m.n_z, m.bearing_diameter) + _fluid_inputs(m)


def _mesh_inputs(m: CaseModel):
    return (m.mesh_level, m.n_theta, m.n_z)


def _time_inputs(m: CaseModel):
    return (m.analysis, m.speed, m.steps_per_revolution, m.revolutions, m.outputs_per_revolution)


def _convergence_inputs(m: CaseModel):
    return (m.convergence,)


# --- group writers -----------------------------------------------------------

def _write_geometry(m: CaseModel, cfg: SimulationConfig) -> None:
    cfg.set_float("R", 0.5 * m.bearing_diameter)
    cfg.set_float("L", m.bearing_length)
    cfg.set_float("c", m.radial_clearance)


def _write_tilt(m: CaseModel, cfg: SimulationConfig) -> None:
    direction = m.tilt_direction_deg * _PI / 180.0
    cfg.set_float("tilt_slope_x", m.tilt_angle * math.cos(direction))
    cfg.set_float("tilt_slope_y", m.tilt_angle * math.sin(direction))


def _write_fluid_state(m: CaseModel, pair: FluidPair | None, cfg: SimulationConfig) -> None:
    # Isothermal film temperature: ambient, unless set (two-step thermal route).
    temperature = (m.film_temperature if (not m.thermal and m.film_temperature > 0.0)
                   else m.ambient_temperature)
    for end in ("south", "north"):
        cfg.set(f"bc_z_{end}_type", "DIRICHLET")
        cfg.set_float(f"bc_z_{end}_val", m.ambient_pressure)
        cfg.set(f"bc_z_{end}_thermal", "CONSTANT")
        cfg.set_float(f"bc_z_{end}_temperature", temperature)
    cfg.set_float("temperature_initial", temperature)
    cfg.set_float("temperature_reference", temperature)

    transport = uses_coupled(m, pair)
    if transport:
        # Gas transport (gas on: equilibrium release) or refrigerant-oil film
        # energy without release (gas off), as in the thermal runs with refrigerant.
        cfg.set("cavitation_model", "COUPLED")
        cfg.set("fluid_property_model", "TWO_PHASE" if m.dissolved_gas else "SINGLE_PHASE")
        cfg.set_bool("coupled_phase_equilibrium", m.dissolved_gas)
        # FBNS starting guess for the steady COUPLED solve; the solver accepts it
        # only with the finite-volume film energy (see _coupled_fbns_seed_allowed).
        cfg.set_bool("coupled_fbns_initialization", m.analysis == AnalysisType.Steady and m.thermal)
        cfg.set("cavitation_threshold", "SCALAR_PCAV")
        cfg.set("mixture_viscosity_model", "DUKLER")
        cfg.set("cavitated_film_model", "FULL_FILM")  # STRIATED is JFO/FBNS only
    else:
        # FBNS: dissolved gas holds the cavitated film at the saturation pressure
        # (LOCAL_PSAT plateau); without it the film cavitates at the oil vapour
        # pressure. The dissolved content stays set either way, as in the deck runs.
        cfg.set("cavitation_model", "FBNS")
        cfg.set("fluid_property_model", "SINGLE_PHASE")
        cfg.set("cavitation_threshold", "LOCAL_PSAT" if m.dissolved_gas else "SCALAR_PCAV")
        cfg.set("steady_gas_model", "FROZEN")
        # Fixed for every FBNS case (plan R3): no shear from the bubble; only
        # the liquid at fraction theta shears (solver key STRIATED).
        cfg.set("cavitated_film_model", "STRIATED")
    cfg.set("gas_pressure_coupling", "NONE")
    if pair is None or not pair.loaded():
        return

    # FBNS does not use the gas species; R410A is allowed only with COUPLED, so
    # FBNS keeps the propane label of the deck runs.
    cfg.set("dissolved_gas_species",
            "PROPANE" if (not transport and (not pair.has_gas_phase or pair.solver_species == "R410A"))
            else pair.solver_species)
    content = effective_content(m, pair)
    cfg.set_path("solution_table_file", pair.table_file)
    cfg.set("solubility_model", "CURVE_TABLE")
    cfg.set_bool("solution_table_clamp", True)
    cfg.set_bool("kinematic_viscosity_log_interpolation", True)
    cfg.set_float("dissolved_gas_initial", content)
    cfg.set_float("dissolved_gas_max", 1.0)
    cfg.set_float("dissolved_gas_henry_coeff", 0.0)
    cfg.set_float("bc_z_south_dissolved_gas", content)
    cfg.set_float("bc_z_north_dissolved_gas", content)
    cfg.set_float("p_cav", pair.oil_vapour_pressure)

    rho = pair.density(temperature)
    cfg.set_float("rho", rho)
    cfg.set_float("mu", pair.dynamic_viscosity(content, temperature).value)
    cfg.set_float("rho_cp", rho * pair.specific_heat)
    cfg.set_float("thermal_conductivity", pair.thermal_conductivity)
    if transport and pair.gas_viscosity > 0.0:
        cfg.set_float("mu_gas", pair.gas_viscosity)
    if transport and pair.has_caloric_data():
        cfg.set_float("dissolved_heat_capacity", pair.dissolved_heat_capacity)
        cfg.set_float("desorption_internal_energy", pair.desorption_energy)
        cfg.set_float("gas_thermal_conductivity", pair.gas_thermal_conductivity)
        if pair.gas_heat_capacity_cv > 0.0:
            cfg.set_float("gas_heat_capacity_cv", pair.gas_heat_capacity_cv)
    if m.thermal or transport:
        cfg.set("density_model", "LINEAR_TEMPERATURE")
        cfg.set_float("density_temperature_intercept", pair.density_intercept)
        cfg.set_float("density_temperature_slope", pair.density_slope)
        cfg.set("liquid_viscosity_model", "KINEMATIC_TABLE")
        cfg.set_float("liquid_specific_heat", pair.specific_heat)
    else:
        # Isothermal FBNS: properties fixed at the ambient state (deck convention).
        cfg.set("density_model", "CONSTANT")
        cfg.set("liquid_viscosity_model", "CONSTANT")


def _write_feed(m: CaseModel, pair: FluidPair | None, cfg: SimulationConfig,
                inlets: list[InletConfig]) -> None:
    inlet = copy.copy(inlets[0]) if inlets else InletConfig()
    feed = m.feed
    inlet.theta = _wrap_degrees(feed.angle_deg)
    if feed.type == FeedType.Hole:
        inlet.type = "CIRCULAR"
        inlet.size = 0.5 * feed.hole_diameter
        inlet.z = feed.hole_axial_position if feed.hole_axial_position >= 0.0 else 0.5 * m.bearing_length
    else:
        inlet.type = "GROOVE"
        inlet.size = feed.groove_width_deg
        inlet.z = 0.0
    inlet.p_supply = m.ambient_pressure + feed.supply_overpressure
    inlet.feeds_fresh_oil = True
    inlet.t_supply = feed.supply_temperature if feed.supply_temperature > 0.0 else m.ambient_temperature
    if pair is not None and pair.loaded():
        inlet.dissolved_gas = effective_content(m, pair)
    if inlets:
        inlets[0] = inlet
    else:
        inlets.append(inlet)
    cfg.set_float("inlet_rotation_speed", m.speed if feed.turns_with_shaft else 0.0)


def _write_motion(m: CaseModel, base: SimulationConfig, new_case: bool, cfg: SimulationConfig) -> None:
    # The solver applies the external load to the moving bearing; a load W on
    # the shaft is the same as -W on the bearing.
    direction = (m.load_direction_deg + 180.0) * _PI / 180.0
    for axis in ("x", "y", "z"):
        cfg.set_float(f"bearing_stiffness_{axis}", 0.0)
        cfg.set_float(f"bearing_damping_{axis}", 0.0)
    cfg.set_float("external_load_z", 0.0)
    cfg.set_bool("bearing_initial_from_attitude", True)
    # Initial position: keep a valid one from the file (it is usually close),
    # else start at 0.8 c roughly opposite the load, as a Newton seed.
    base_e = base.get_float("e")
    keep_position = not new_case and base_e > 0.0 and base_e < 0.95 * m.radial_clearance
    if not keep_position:
        # Seed: journal displaced towards the shaft load, ~20 deg ahead.
        cfg.set_float("e", 0.8 * m.radial_clearance)
        cfg.set_float("attitude_angle_deg", _wrap_degrees(m.load_direction_deg + 20.0))
    if m.analysis == AnalysisType.Steady:
        cfg.set("solution_mode", "STEADY_STATE")
        cfg.set("load_model", "CONSTANT")
        if m.position == ShaftPosition.Fixed:
            cfg.set("motion_model", "STATIC")
            cfg.set_float("e", m.fixed_eccentricity_ratio * m.radial_clearance)
            cfg.set_float("attitude_angle_deg", m.fixed_attitude_deg)
            cfg.set_float("external_load_x", 0.0)
            cfg.set_float("external_load_y", 0.0)
        else:
            cfg.set("motion_model", "STEADY_EQUILIBRIUM")
            cfg.set_float("external_load_x", m.load * math.cos(direction))
            cfg.set_float("external_load_y", m.load * math.sin(direction))
        return
    cfg.set("solution_mode", "TRANSIENT")
    cfg.set("motion_model", "MOVING_BEARING")
    cfg.set("motion_coupling", "IMPLICIT")
    cfg.set("motion_time_method", "EULER_IMPLICIT")
    cfg.set_float("bearing_mass", m.moving_mass)
    table = m.load_table
    if table.file is None or str(table.file) == "":
        cfg.set("load_model", "CONSTANT")
        cfg.set_float("external_load_x", m.load * math.cos(direction))
        cfg.set_float("external_load_y", m.load * math.sin(direction))
        return
    cfg.set("load_model", "TABLE")
    # Keep the file's own spelling of the same path (Path() would normalise it).
    current = cfg.get("load_table_file")
    if not current or Path(current) != Path(table.file):
        cfg.set_path("load_table_file", table.file)
    cfg.set("load_table_abscissa", "PHASE_DEG" if table.abscissa == LoadAbscissa.CrankAngle else "TIME_S")
    cfg.set("load_table_format", "POLAR" if table.format == LoadFormat.MagnitudeDirection else "CARTESIAN")
    cfg.set("load_table_applies_to", "SHAFT" if table.applies_to == LoadTableBody.Shaft else "BEARING")
    cfg.set_float("load_frequency", table.frequency_hz)
    cfg.set_float("load_phase_offset_deg", table.phase_offset_deg)
    cfg.set_float("load_table_scale", table.scale)
    cfg.set_float("external_load_x", 0.0)
    cfg.set_float("external_load_y", 0.0)


def _housing_axial_cells(n_z: int) -> int:
    for cells in (16, 12, 8, 6, 4, 3, 2, 1):
        if n_z % cells == 0:
            return cells
    return 1


def _write_thermal(m: CaseModel, pair: FluidPair | None, cfg: SimulationConfig) -> None:
    temperature = m.ambient_temperature
    cfg.set_float("thermal_ambient_temperature", temperature)
    cfg.set_float("shaft_ambient_temperature", temperature)
    cfg.set_float("bush_outer_temperature", temperature)
    if not m.thermal:
        cfg.set("temperature_model", "ISOTHERMAL")
        cfg.set("cross_film_thermal_model", "NONE")
        cfg.set("bush_thermal_model", "LOCAL")
        return
    outer_radius = 0.5 * m.housing.outer_diameter if m.housing.outer_diameter > 0.0 else 0.0
    if m.analysis == AnalysisType.Transient:
        # Simplified thermal model for transient cases (plan R2): the solver runs
        # the finite-volume film and 3-D housing in steady cases only.
        cfg.set("temperature_model", "ENERGY_EQUATION")
        cfg.set("cross_film_thermal_model", "POLYNOMIAL")
        cfg.set_int("cross_film_profile_order", 4)
        cfg.set_int("cross_film_quadrature_points", 6)
        cfg.set("bush_thermal_model", "CONDUCTION_2D")
        cfg.set_float("bush_outer_radius", outer_radius)
        cfg.set_float("bush_thermal_conductivity", m.housing.conductivity)
        cfg.set("bush_outer_boundary", "CONVECTION")
        cfg.set_float("bush_outer_heat_transfer", m.housing.outer_heat_transfer)
        cfg.set_float("shaft_ambient_heat_transfer", m.housing.shaft_heat_transfer)
        cfg.set_float("shaft_ambient_area_ratio", m.housing.shaft_area_ratio)
        cfg.set("groove_mixing_model", "PINNED")
        return
    # Film + housing + shaft, as in the thermal runs.
    cfg.set("temperature_model", "ENERGY_EQUATION")
    cfg.set("cross_film_thermal_model", "FINITE_VOLUME")
    cfg.set_int("cross_film_layers", m.cross_film_layers)
    cfg.set_int("cross_film_profile_order", 4)
    cfg.set_int("cross_film_quadrature_points", 6)
    cfg.set_float("cross_film_relaxation", 0.3)
    cfg.set("bush_thermal_model", "CONDUCTION_3D")
    cfg.set_float("bush_outer_radius", outer_radius)
    cfg.set_float("bush_thermal_conductivity", m.housing.conductivity)
    cfg.set("bush_outer_boundary", "CONVECTION")
    cfg.set_float("bush_outer_heat_transfer", m.housing.outer_heat_transfer)
    cfg.set_int("bush_radial_cells", 16)
    cfg.set_int("bush_axial_cells", _housing_axial_cells(m.n_z))
    cfg.set_bool("bush_end_natural_convection", True)
    cfg.set_float("shaft_ambient_heat_transfer", m.housing.shaft_heat_transfer)
    cfg.set_float("shaft_ambient_area_ratio", m.housing.shaft_area_ratio)
    # COUPLED film energy with refrigerant: pinned feed temperature. Gas-free FBNS
    # film energy of pure oil: flux-balanced feed.
    cfg.set("groove_mixing_model", "PINNED" if uses_coupled(m, pair) else "FLUX_BALANCED")


def _write_mesh(m: CaseModel, cfg: SimulationConfig) -> None:
    n_theta, n_z = m.n_theta, m.n_z
    if m.mesh_level != MeshLevel.Custom:
        n_theta, n_z = mesh_level_cells(m.mesh_level)
    cfg.set_int("n_theta_global", n_theta)
    cfg.set_int("n_z_global", n_z)


def _write_time(m: CaseModel, base: SimulationConfig, new_case: bool, cfg: SimulationConfig) -> None:
    period = _revolution_period(m)
    if m.analysis == AnalysisType.Transient and period > 0.0:
        cfg.set_float("dt", period / max(1, m.steps_per_revolution))
        cfg.set_float("end_t", m.revolutions * period)
        cfg.set_float("write_interval", period / max(1, m.outputs_per_revolution))
        return
    # Steady: dt is only the COUPLED pseudo-step; keep a valid one from the file.
    base_dt = base.get_float("dt")
    keep = not new_case and base.get("solution_mode") == "STEADY_STATE" and base_dt > 0.0
    dt = base_dt if keep else _STEADY_PSEUDO_STEP
    cfg.set_float("dt", dt)
    cfg.set_float("end_t", dt)
    cfg.set_float("write_interval", dt)


def _write_convergence(m: CaseModel, cfg: SimulationConfig) -> None:
    c = m.convergence
    cfg.set_float("steady_force_tolerance", c.force_tolerance)
    cfg.set_float("coupling_tolerance", c.outer_tolerance)
    cfg.set_int("coupling_max_iters", c.outer_max_iterations)
    cfg.set_int("steady_output_interval", max(1, c.field_view_interval))
    cfg.set_float("fbns_tol", c.inner_tolerance)
    cfg.set_int("fbns_max_iters", c.inner_max_iterations)
    cfg.set_float("coupled_nonlinear_tolerance", c.transport_tolerance)
    cfg.set_float("motion_coupling_tolerance", c.motion_tolerance)
    cfg.set_float("motion_coupling_position_tolerance", c.motion_tolerance)
    cfg.set_int("motion_coupling_max_iters", c.motion_max_iterations)


# --- public mappings -----------------------------------------------------------

_DEFAULTS: dict[str, SimulationConfig] = {}


def new_case_template(solver: Path) -> SimulationConfig:
    """Template config for a new GUI case.

    Deck-run conventions: DETAILED log, diagnostics every step, flat VTK,
    default output fields. The solver's defaults are read once per solver.
    """
    key = str(Path(solver).resolve())
    if key not in _DEFAULTS:
        _DEFAULTS[key] = SimulationConfig.defaults(Path(solver))
    cfg = _DEFAULTS[key].copy()
    cfg.set("output_verbosity", "DETAILED")
    cfg.set_int("diagnostics_interval", 1)
    cfg.set_bool("output_write_flat", True)
    cfg.set_bool("output_write_3d", False)
    cfg.set_bool("log_outer_iters", False)
    cfg.set_int("steady_output_interval", 2)
    cfg.set("output_dir", "results")
    cfg.set("filename_prefix", "solution")
    cfg.set_float("omega_ramp_time", 0.0)
    return cfg


def _coupled_fbns_seed_allowed(cfg: SimulationConfig, inlets: list[InletConfig]) -> bool:
    """The solver's rule for coupled_fbns_initialization (SimulationConfig::validate):
    steady COUPLED, finite-volume film energy, constant oil vapour pressure and no
    prescribed free gas at the ends or feeds."""
    if (cfg.get("solution_mode") != "STEADY_STATE" or cfg.get("cavitation_model") != "COUPLED"
            or cfg.get("cross_film_thermal_model") != "FINITE_VOLUME"
            or cfg.get_float("oil_vapor_temperature_coeff") != 0):
        return False
    if (cfg.get_float("bc_z_south_free_gas_mass_fraction") != 0
            or cfg.get_float("bc_z_north_free_gas_mass_fraction") != 0):
        return False
    return all(inlet.free_gas_mass_fraction == 0 for inlet in inlets)


def to_config(model: CaseModel, pair: FluidPair | None, base: SimulationConfig,
              original: CaseModel | None = None) -> SimulationConfig:
    """Writes the solver keys of `model` onto a copy of `base`.

    Only groups that differ from `original` are written; with no original, all
    groups are written. `pair` must be loaded when the fluid state is written
    (else the keys stay as in base).
    """
    m = model
    cfg = base.copy()
    new_case = original is None
    inlets = read_inlets(base)

    def changed(inputs) -> bool:
        return new_case or inputs(original) != inputs(m)

    if changed(_geometry_inputs):
        _write_geometry(m, cfg)
    if changed(_tilt_inputs):
        _write_tilt(m, cfg)
    if changed(_speed_inputs):
        cfg.set_float("omega", m.speed)
    if changed(_fluid_inputs):
        _write_fluid_state(m, pair, cfg)
    if changed(_feed_inputs):
        _write_feed(m, pair, cfg, inlets)
    if changed(_motion_inputs):
        _write_motion(m, base, new_case, cfg)
    if changed(_roughness_inputs):
        cfg.set_float("roughness_rq_shaft", m.roughness_shaft)
        cfg.set_float("roughness_rq_bush", m.roughness_bush)
    if changed(_thermal_inputs):
        _write_thermal(m, pair, cfg)
    if changed(_mesh_inputs):
        _write_mesh(m, cfg)
    if changed(_time_inputs):
        _write_time(m, base, new_case, cfg)
    if changed(_convergence_inputs):
        _write_convergence(m, cfg)
    # The seed is only a starting guess: drop it wherever the solver would reject
    # it (e.g. gas transport with thermal off), rather than failing the run.
    if cfg.get_bool("coupled_fbns_initialization") and not _coupled_fbns_seed_allowed(cfg, inlets):
        cfg.set_bool("coupled_fbns_initialization", False)
    # The writer renders inlets from their values and groove_mixing_model.
    write_inlets(cfg, inlets)
    return cfg


def read_gui_meta(config_text: str) -> GuiMeta:
    """GUI metadata from the `#@gui key = value` comment lines of a config text."""
    meta: GuiMeta = {}
    for line in config_text.split("\n"):
        body = line.lstrip(" \t")
        if not body.startswith("#@gui"):
            continue
        key, eq, value = body[5:].partition("=")
        if not eq:
            continue
        meta[key.strip(" \t\r")] = value.strip(" \t\r")
    return meta


def case_meta(model: CaseModel) -> GuiMeta:
    """Metadata lines for a case (pair id, saturated flag, mesh level, cores)."""
    return {
        "cores": str(max(1, model.cores)),
        "fluid_pair": model.fluid_pair,
        "mesh_level": mesh_level_name(model.mesh_level),
        "saturated": "true" if model.saturated else "false",
    }


# Paths are GUI inputs (fluid pair, load table) that a saved case stores
# relative to itself, so their text differs from a fresh case without meaning.
_HIDDEN_KEYS_IGNORED = ("output_dir", "filename_prefix", "e", "attitude_angle_deg",
                        "solution_table_file", "load_table_file")


def from_config(cfg: SimulationConfig, meta: GuiMeta, pair: FluidPair | None,
                solver: Path) -> CaseRead:
    """Reads a case from a config.

    `pair` (optional) resolves "saturated" when no metadata says so. Fills
    hidden_keys by comparing with a fresh GUI case (which needs the solver's
    defaults, hence `solver`).
    """
    out = CaseRead()
    m = out.model
    f = cfg.get_float

    m.bearing_diameter = 2.0 * f("R")
    m.bearing_length = f("L")
    m.radial_clearance = f("c")
    m.tilt_angle = math.hypot(f("tilt_slope_x"), f("tilt_slope_y"))
    m.tilt_direction_deg = (_wrap_degrees(math.atan2(f("tilt_slope_y"), f("tilt_slope_x")) * 180.0 / _PI)
                            if m.tilt_angle > 0.0 else 0.0)
    m.speed = f("omega")
    m.ambient_pressure = f("bc_z_south_val")
    if not _near(f("bc_z_south_val"), f("bc_z_north_val")):
        out.notes.append("The two bearing ends have different pressures; the GUI shows the z = 0 end.")

    m.thermal = cfg.get("temperature_model") == "ENERGY_EQUATION"
    m.ambient_temperature = f("thermal_ambient_temperature") if m.thermal else f("temperature_initial")
    m.cross_film_layers = cfg.get_int("cross_film_layers")
    m.housing.outer_diameter = 2.0 * f("bush_outer_radius") if f("bush_outer_radius") > 0.0 else 0.0
    m.housing.conductivity = f("bush_thermal_conductivity")
    m.housing.outer_heat_transfer = f("bush_outer_heat_transfer")
    m.housing.shaft_heat_transfer = f("shaft_ambient_heat_transfer")
    m.housing.shaft_area_ratio = f("shaft_ambient_area_ratio")

    # Feed: the first inlet; further inlets stay in the file untouched.
    inlets = read_inlets(cfg)
    if inlets:
        inlet = inlets[0]
        m.feed.angle_deg = inlet.theta
        if inlet.type == "CIRCULAR":
            m.feed.type = FeedType.Hole
            m.feed.hole_diameter = 2.0 * inlet.size
            m.feed.hole_axial_position = -1.0 if _near(inlet.z, 0.5 * f("L")) else inlet.z
        else:
            m.feed.type = FeedType.Groove
            m.feed.groove_width_deg = inlet.size
        m.feed.supply_overpressure = inlet.p_supply - m.ambient_pressure
        m.feed.supply_temperature = (inlet.t_supply if inlet.feeds_fresh_oil
                                     and not _near(inlet.t_supply, m.ambient_temperature) else -1.0)
        if len(inlets) > 1:
            out.notes.append(f"{len(inlets) - 1} further feed(s) in this file are kept but not shown.")
    m.feed.turns_with_shaft = f("inlet_rotation_speed") != 0.0

    m.analysis = AnalysisType.Transient if cfg.get("solution_mode") == "TRANSIENT" else AnalysisType.Steady
    m.position = ShaftPosition.Fixed if cfg.get("motion_model") == "STATIC" else ShaftPosition.LoadBalance
    m.load = math.hypot(f("external_load_x"), f("external_load_y"))
    m.load_direction_deg = (_wrap_degrees(math.atan2(-f("external_load_y"), -f("external_load_x")) * 180.0 / _PI)
                            if m.load > 0.0 else 270.0)
    m.fixed_eccentricity_ratio = f("e") / f("c") if f("c") > 0.0 else 0.0
    m.fixed_attitude_deg = f("attitude_angle_deg")
    m.moving_mass = f("bearing_mass")
    load_model = cfg.get("load_model")
    if load_model == "TABLE":
        m.load_table.file = cfg.get_path("load_table_file")
        m.load_table.abscissa = (LoadAbscissa.CrankAngle if cfg.get("load_table_abscissa") == "PHASE_DEG"
                                 else LoadAbscissa.Time)
        m.load_table.format = (LoadFormat.MagnitudeDirection if cfg.get("load_table_format") == "POLAR"
                               else LoadFormat.Components)
        m.load_table.applies_to = (LoadTableBody.Shaft if cfg.get("load_table_applies_to") == "SHAFT"
                                   else LoadTableBody.Bearing)
        m.load_table.frequency_hz = f("load_frequency")
        m.load_table.phase_offset_deg = f("load_phase_offset_deg")
        m.load_table.scale = f("load_table_scale")
    if load_model == "ROTATING":
        out.notes.append("This file uses a rotating load; the GUI keeps it but cannot edit it.")

    cavitation = cfg.get("cavitation_model")
    m.dissolved_gas = (cfg.get("fluid_property_model") == "TWO_PHASE" if cavitation == "COUPLED"
                       else cfg.get("cavitation_threshold") == "LOCAL_PSAT")
    m.gas_model = GasModel.Transport if cavitation == "COUPLED" else GasModel.Plateau
    if cavitation not in ("FBNS", "COUPLED"):
        out.notes.append("This file uses a cavitation model the GUI does not offer; it is kept.")

    m.content = f("dissolved_gas_initial")
    m.fluid_pair = meta.get("fluid_pair", "")
    if not m.fluid_pair and pair is not None:
        m.fluid_pair = pair.id
    saturated = meta.get("saturated", "")
    if saturated:
        m.saturated = saturated == "true"
    elif pair is not None and pair.loaded():
        c_sat = pair.saturated_content(m.ambient_pressure, m.ambient_temperature).value
        m.saturated = _near(c_sat, m.content, 1e-6)
    else:
        m.saturated = False
    m.roughness_shaft = f("roughness_rq_shaft")
    m.roughness_bush = f("roughness_rq_bush")

    m.n_theta = cfg.get_int("n_theta_global")
    m.n_z = cfg.get_int("n_z_global")
    m.mesh_level = MeshLevel.Custom
    for level in (MeshLevel.Coarse, MeshLevel.Medium, MeshLevel.Fine):
        if mesh_level_cells(level) == (m.n_theta, m.n_z):
            m.mesh_level = level

    period = _revolution_period(m)
    dt = f("dt")
    if m.analysis == AnalysisType.Transient and period > 0.0 and dt > 0.0:
        m.steps_per_revolution = _lround(period / dt)
        m.revolutions = f("end_t") / period
        write_interval = f("write_interval")
        m.outputs_per_revolution = max(1, _lround(period / write_interval)) if write_interval > 0.0 else 1

    c = m.convergence
    c.force_tolerance = f("steady_force_tolerance")
    c.outer_tolerance = f("coupling_tolerance")
    c.outer_max_iterations = cfg.get_int("coupling_max_iters")
    if cfg.get_int("steady_output_interval") > 0:
        c.field_view_interval = cfg.get_int("steady_output_interval")
    c.inner_tolerance = f("fbns_tol")
    c.inner_max_iterations = cfg.get_int("fbns_max_iters")
    c.transport_tolerance = f("coupled_nonlinear_tolerance")
    c.motion_tolerance = f("motion_coupling_tolerance")
    c.motion_max_iterations = cfg.get_int("motion_coupling_max_iters")

    cores = meta.get("cores", "")
    m.cores = 1 if not cores else max(1, _atoi(cores))
    if meta.get("mesh_level", "") == "custom":
        m.mesh_level = MeshLevel.Custom

    # Settings the GUI does not show: compare with what a fresh GUI case would write.
    fresh = to_config(m, pair, new_case_template(solver))
    mine = config_key_values(cfg.to_config_text())
    theirs = config_key_values(fresh.to_config_text())
    for key, value in mine.items():
        if key in _HIDDEN_KEYS_IGNORED:
            continue
        if theirs.get(key) != value and not _same_load_component(key, value, theirs.get(key), m.load):
            out.hidden_keys.append(key)
    return out


def _same_load_component(key: str, a: str, b: str | None, load: float) -> bool:
    """Load components that differ only by cos/sin rounding (e.g. 6.1e-13 N for a
    zero component: the C++ runtime and Python round cos(90 deg) differently)."""
    if b is None or key not in ("external_load_x", "external_load_y", "external_load_z"):
        return False
    try:
        return abs(float(a) - float(b)) <= 1e-9 * max(1.0, abs(load))
    except ValueError:
        return False


def config_key_values(text: str) -> dict[str, str]:
    """Splits config text into key -> value, sorted by key (as std::map).

    Repeated inlet lines are joined by "\\n"; comments and blank lines are skipped.
    """
    values: dict[str, str] = {}
    for line in text.split("\n"):
        if line.endswith("\r"):
            line = line[:-1]
        stripped = line.lstrip(" \t")
        if not stripped or stripped[0] == "#":
            continue
        eq = line.find("=")
        if eq < 0:
            continue
        start = len(line) - len(stripped)
        key = line[start:eq].rstrip(" \t")
        value = line[eq + 1:].strip(" \t")
        slot = values.get(key, "")
        values[key] = value if not slot else slot + "\n" + value
    return dict(sorted(values.items()))
