"""Workflow-node status lights and their one-sentence reasons
(port of src/gui/case_status.hpp/.cpp).

    Green  - complete, no issue
    Yellow - input needed (or an acknowledged range issue)
    Red    - conflict or unsupported combination; the case will not run

Run is enabled only when every setup node is green. Red reasons include the
solver's own validation messages (``pancake --check``), mapped to the node that
owns the offending key.
"""

from __future__ import annotations

import enum
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from .case_model import (AnalysisType, CaseModel, FeedType, LoadAbscissa, MeshLevel,
                         ShaftPosition, mesh_level_cells, unsupported_reason, uses_coupled)
from .estimates import Estimates
from .fluid_library import FluidPair
from .solver_config import CheckResult, SimulationConfig


class Node(enum.Enum):
    """Workflow nodes; the value is the index into a StatusArray."""

    Geometry = 0
    Fluid = 1
    Operating = 2
    Boundaries = 3
    Mesh = 4
    Solution = 5
    Results = 6


NODE_COUNT = 7


def node_name(node: Node) -> str:
    """Name of a node in the workflow tree."""
    return {
        Node.Geometry: "Geometry",
        Node.Fluid: "Fluid",
        Node.Operating: "Operating conditions",
        Node.Boundaries: "Boundary conditions",
        Node.Mesh: "Mesh",
        Node.Solution: "Solution",
        Node.Results: "Results",
    }.get(node, "")


class Light(enum.Enum):
    """Status light; a higher value is more severe."""

    Idle = 0
    Green = 1
    Yellow = 2
    Red = 3


@dataclass
class NodeStatus:
    """Light of one node and its reasons (the first one is shown in the tree tooltip)."""

    light: Light = Light.Green
    reasons: list[str] = field(default_factory=list)


StatusArray = list[NodeStatus]  # NODE_COUNT entries, indexed by Node.value


@dataclass
class StatusInputs:
    """Everything compute_status looks at.

    `config` is the mapped config. Its solver check runs only when a pair is
    loaded: pass the result in `check` when it is already known (it costs a
    solver call), else set `solver` and compute_status runs `config.check(solver)`.
    """

    model: CaseModel | None = None
    pair: FluidPair | None = None           # None when no pair is loaded
    pair_error: str = ""                    # load failure of the chosen pair
    estimates: Estimates | None = None
    config: SimulationConfig | None = None  # mapped config
    solver: Path | None = None              # pancake executable for config.check
    check: CheckResult | None = None        # result of config.check(solver), if known
    allow_out_of_range: bool = False        # user accepted a state outside the fluid table
    load_table_found: bool = True           # transient: table file exists and parses
    load_table_error: str = ""
    results_light: Light = Light.Idle       # set by the run outcome
    results_reason: str = ""


def _raise(status: NodeStatus, light: Light, reason: str) -> None:
    if light.value > status.light.value:
        status.light = light
        status.reasons.insert(0, reason)
    else:
        status.reasons.append(reason)


def _mm(metres: float) -> str:
    return "%.3g mm" % (metres * 1e3)


def node_for_message(message: str) -> Node:
    """Node that owns a solver validation message (by the config key it names)."""
    m = message
    if m.startswith(("R ", "c ", "L ", "e ", "tilt", "inlet", "attitude")):
        return Node.Geometry
    if m.startswith(("solution_table", "dissolved", "mu ", "mu_gas", "rho", "density",
                     "viscosity", "solubility", "p_cav", "Bubble", "Solution curve",
                     "kinematic", "liquid_viscosity", "liquid_specific", "desorption",
                     "gas_heat", "gas_thermal", "property", "The selected mixture")):
        return Node.Fluid
    if m.startswith(("omega", "external_load", "load_", "bearing_mass", "STEADY_EQUILIBRIUM",
                     "motion_model", "bearing_initial")):
        return Node.Operating
    if m.startswith(("bc_z", "bush_", "shaft_", "thermal_ambient", "Housing")):
        return Node.Boundaries
    if m.startswith(("n_theta", "n_z", "cross_film_layers", "bush_axial")):
        return Node.Mesh
    return Node.Solution


def compute_status(inputs: StatusInputs) -> StatusArray:
    """Computes every node's light. Setup nodes only; Results is copied from inputs."""
    s: StatusArray = [NodeStatus(Light.Green) for _ in range(NODE_COUNT)]
    m = inputs.model
    geometry = s[Node.Geometry.value]
    fluid = s[Node.Fluid.value]
    operating = s[Node.Operating.value]
    boundaries = s[Node.Boundaries.value]
    mesh = s[Node.Mesh.value]
    solution = s[Node.Solution.value]

    # Geometry
    if not (m.bearing_diameter > 0.0):
        _raise(geometry, Light.Yellow, "Enter the bearing diameter.")
    if not (m.bearing_length > 0.0):
        _raise(geometry, Light.Yellow, "Enter the bearing length.")
    if not (m.radial_clearance > 0.0):
        _raise(geometry, Light.Yellow, "Enter the radial clearance.")
    if (m.radial_clearance > 0.0 and m.bearing_diameter > 0.0
            and m.radial_clearance > 0.05 * m.bearing_diameter):
        _raise(geometry, Light.Red, "The clearance is more than 5 % of the diameter; check the units.")
    if m.feed.type == FeedType.Hole and m.feed.hole_diameter >= m.bearing_length:
        _raise(geometry, Light.Red, "The feed hole is wider than the bearing length.")

    # Fluid
    if not m.fluid_pair:
        _raise(fluid, Light.Yellow, "Choose an oil-refrigerant pair.")
    elif inputs.pair is None:
        _raise(fluid, Light.Red, "The fluid pair could not be loaded: "
               + (inputs.pair_error or "not found"))
    elif inputs.estimates is not None and not inputs.estimates.fluid_in_range:
        _raise(fluid, Light.Green if inputs.allow_out_of_range else Light.Yellow,
               "The ambient state (content, temperature) is outside the fluid table; the solver "
               "would hold the table end values.")
    if not m.saturated and (m.content < 0.0 or m.content >= 1.0):
        _raise(fluid, Light.Red, "The refrigerant content must be between 0 and 100 wt%.")

    # Operating conditions
    if not (abs(m.speed) > 0.0):
        _raise(operating, Light.Yellow, "Enter the speed.")
    if not (m.ambient_pressure > 0.0):
        _raise(operating, Light.Yellow, "Enter the ambient pressure.")
    if not (m.ambient_temperature > 0.0):
        _raise(operating, Light.Yellow, "Enter the ambient temperature.")
    if (m.analysis == AnalysisType.Steady and m.position == ShaftPosition.LoadBalance
            and not (m.load > 0.0)):
        _raise(operating, Light.Yellow, "Enter the load.")
    if (m.analysis == AnalysisType.Steady and m.position == ShaftPosition.Fixed
            and not (0.0 <= m.fixed_eccentricity_ratio < 1.0)):
        _raise(operating, Light.Red, "The eccentricity ratio must be between 0 and 1.")
    if m.analysis == AnalysisType.Transient:
        has_table = m.load_table.file is not None and str(m.load_table.file) != ""
        if not has_table and not (m.load > 0.0):
            _raise(operating, Light.Yellow, "Import a load table or enter a constant load.")
        if has_table and not inputs.load_table_found:
            _raise(operating, Light.Red, "The load table cannot be read: " + inputs.load_table_error)
        if (has_table and m.load_table.abscissa == LoadAbscissa.CrankAngle
                and not (m.load_table.frequency_hz > 0.0)):
            _raise(operating, Light.Yellow, "Enter the load cycle frequency.")
        if not (m.moving_mass > 0.0):
            _raise(operating, Light.Yellow, "Enter the moving mass.")
        if not (m.revolutions > 0.0):
            _raise(operating, Light.Yellow, "Enter the number of revolutions.")

    # Boundary conditions
    if m.thermal and 0.0 < m.housing.outer_diameter <= m.bearing_diameter:
        _raise(boundaries, Light.Red, "The housing outer diameter must exceed the bearing diameter ("
               + _mm(m.bearing_diameter) + ").")
    if m.feed.supply_overpressure < 0.0:
        _raise(boundaries, Light.Yellow, "The feed pressure is below ambient; check the feed zone.")

    # Mesh
    n_theta, n_z = m.n_theta, m.n_z
    if m.mesh_level != MeshLevel.Custom:
        n_theta, n_z = mesh_level_cells(m.mesh_level)
    if n_theta < 24 or n_z < 4:
        _raise(mesh, Light.Red, "Use at least 24 x 4 cells.")
    if m.feed.type == FeedType.Hole and m.bearing_diameter > 0.0 and m.bearing_length > 0.0:
        cell_arc = 3.14159265358979323846 * m.bearing_diameter / max(1, n_theta)
        cell_axial = m.bearing_length / max(1, n_z)
        cells_across = m.feed.hole_diameter / max(cell_arc, cell_axial)
        if cells_across < 4.0:
            _raise(mesh, Light.Yellow, "The feed hole spans fewer than 4 cells; choose a finer mesh.")

    # Solution: unsupported combinations, then the solver's own validation.
    unsupported = unsupported_reason(m, inputs.pair)
    if unsupported:
        _raise(solution, Light.Red, unsupported)
    if inputs.config is not None and inputs.pair is not None:
        errors: list[str] = []
        if inputs.check is not None:
            errors = list(inputs.check.errors)
        elif inputs.solver is not None:
            try:
                errors = inputs.config.check(inputs.solver).errors
            except (OSError, subprocess.SubprocessError) as error:
                errors = [f"The solver check could not run: {error}"]
        if not unsupported:
            for error in errors:
                _raise(s[node_for_message(error).value], Light.Red, error)

    results = s[Node.Results.value]
    results.light = inputs.results_light
    if inputs.results_reason:
        results.reasons = [inputs.results_reason]
    return s


def ready_to_run(status: StatusArray) -> bool:
    """True when all setup nodes (Geometry .. Solution) are green."""
    return all(status[i].light == Light.Green for i in range(Node.Results.value))


def solver_form_text(model: CaseModel, pair: FluidPair | None) -> str:
    """Plain description of the solver form for the read-only Expanded line.

    E.g. "FBNS (complementarity), cavitated film held at the saturation pressure
    (gas release plateau); steady load balance (Newton on the shaft position);
    isothermal".
    """
    m = model
    if uses_coupled(m, pair):
        text = ("COUPLED gas transport (oil, dissolved and free refrigerant), equilibrium release"
                if m.dissolved_gas else "COUPLED film solver without gas release")
    else:
        text = ("FBNS (complementarity), cavitated film held at the saturation pressure "
                "(gas release plateau)" if m.dissolved_gas
                else "FBNS (complementarity), vapour cavitation at the oil vapour pressure")
    if m.analysis == AnalysisType.Transient:
        text += "; transient, implicit load-position coupling (Newton)"
    elif m.position == ShaftPosition.LoadBalance:
        text += "; steady load balance (Newton on the shaft position)"
    else:
        text += "; steady, fixed shaft position"
    text += ("; film, housing and shaft temperatures (finite-volume film energy)" if m.thermal
             else "; isothermal")
    return text
