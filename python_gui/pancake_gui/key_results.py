"""Key results of one solved step, computed from the solver's VTK fields, plus
the design checks shown with them (port of src/gui/key_results.hpp/.cpp).
No toolkit dependency: unit-tested.

Definitions (docs/GUI_GLOSSARY.md):

- cavitated area: fraction of film cells with film content below 1 (the deck
  metric; 57.09 % for the compressor example);
- eccentricity ratio: |bearing displacement| / c;
- attitude angle phi: angle from the load line to the line of centres
  (journal displacement relative to the bearing), deck p18;
- friction power: |friction torque x angular speed|;
- shear share: |viscous film force| / |total film force|;
- Lambda: h_min / sqrt(Rq_shaft^2 + Rq_bush^2).
"""

from __future__ import annotations

import enum
import math
from dataclasses import dataclass

import numpy as np

from .results import ResultGrid
from .solver_config import SimulationConfig

NAN = math.nan


class Risk(enum.Enum):
    """Design-risk level: None (not assessed), Low green, Medium yellow, High red."""

    None_ = 0  # C++ Risk::None ("None" is a Python keyword)
    Low = 1
    Medium = 2
    High = 3


@dataclass
class KeyResults:
    """Key results of one step. NaN = not available in the output."""

    h_min: float = NAN               # m
    h_min_theta_deg: float = NAN     # fixed frame, where h is smallest (mid-plane)
    h_max_theta_deg: float = NAN     # fixed frame, where h is largest (mid-plane)
    eccentricity_ratio: float = NAN
    attitude_deg: float = NAN        # deck definition, see module docstring
    friction_torque: float = NAN     # N m
    friction_power: float = NAN      # W
    p_max: float = NAN               # Pa
    p_min: float = NAN               # Pa
    cavitated_fraction: float = NAN  # 0..1
    film_force: float = NAN          # N
    shear_share: float = NAN         # 0..1
    lambda_: float = NAN             # film thickness ratio (C++ `lambda`)
    t_max: float = NAN               # K (thermal runs)
    t_mean: float = NAN              # K, mean film temperature (thermal runs)
    time: float = 0.0
    step: int = 0


def _wrap180(deg: float) -> float:
    out = math.fmod(deg + 180.0, 360.0)
    if out < 0.0:
        out += 360.0
    return out - 180.0


def _first_cell(grid: ResultGrid, name: str) -> float:
    values = grid.field(name)
    return float(values[0]) if values is not None and values.size else NAN


def compute_key_results(grid: ResultGrid, cfg: SimulationConfig) -> KeyResults:
    """Computes the key results of one grid.

    `cfg` gives c, omega, the load direction (when the step has no Fext field)
    and the roughness.
    """
    r = KeyResults(time=grid.time, step=grid.step)

    h = grid.field("h")
    if h is not None:
        finite = h[np.isfinite(h)]
        if finite.size:
            r.h_min = float(finite.min())
        # Angular positions of the thinnest and thickest film along the mid-plane.
        j = grid.ny // 2
        row = h[j * grid.nx:(j + 1) * grid.nx]
        if row.size == grid.nx and np.isfinite(row).any():
            masked = np.where(np.isfinite(row), row, np.nan)
            # nanargmin/nanargmax return the first extreme, as the C++ strict comparison.
            r.h_min_theta_deg = float(grid.theta_deg[int(np.nanargmin(masked))])
            r.h_max_theta_deg = float(grid.theta_deg[int(np.nanargmax(masked))])

    p = grid.field("p")
    if p is not None:
        finite = p[np.isfinite(p)]
        if finite.size:
            r.p_min = float(finite.min())
            r.p_max = float(finite.max())

    film = grid.field("film_content")
    if film is not None:
        finite = film[np.isfinite(film)]
        if finite.size:
            r.cavitated_fraction = int(np.count_nonzero(finite < 1.0 - 1e-8)) / finite.size

    t = grid.field("T")
    if t is not None:
        finite = t[np.isfinite(t)]
        if finite.size:
            r.t_max = float(finite.max())
            r.t_mean = float(finite.sum() / finite.size)

    omega = cfg.get_float("omega")
    r.friction_torque = _first_cell(grid, "friction_torque")
    if math.isfinite(r.friction_torque):
        r.friction_power = abs(r.friction_torque * omega)

    fx, fy = _first_cell(grid, "F.x"), _first_cell(grid, "F.y")
    if math.isfinite(fx) and math.isfinite(fy):
        r.film_force = math.hypot(fx, fy)
        vx, vy = _first_cell(grid, "Fv.x"), _first_cell(grid, "Fv.y")
        if math.isfinite(vx) and math.isfinite(vy) and r.film_force > 0.0:
            r.shear_share = math.hypot(vx, vy) / r.film_force

    c = cfg.get_float("c")
    bx, by = _first_cell(grid, "xB.x"), _first_cell(grid, "xB.y")
    if math.isfinite(bx) and math.isfinite(by) and c > 0.0:
        r.eccentricity_ratio = math.hypot(bx, by) / c
        # Journal displacement relative to the bearing is -b; the load on the
        # bearing (+W) acts on the journal as -W.
        load_x = _first_cell(grid, "Fext.x")
        if not math.isfinite(load_x):
            load_x = cfg.get_float("external_load_x")
        load_y = _first_cell(grid, "Fext.y")
        if not math.isfinite(load_y):
            load_y = cfg.get_float("external_load_y")
        if math.hypot(load_x, load_y) > 0.0 and r.eccentricity_ratio > 0.0:
            journal_dir = math.degrees(math.atan2(-by, -bx))
            load_on_journal = math.degrees(math.atan2(-load_y, -load_x))
            r.attitude_deg = abs(_wrap180(journal_dir - load_on_journal))

    sigma = math.hypot(cfg.get_float("roughness_rq_shaft"), cfg.get_float("roughness_rq_bush"))
    if sigma > 0.0 and math.isfinite(r.h_min):
        r.lambda_ = r.h_min / sigma
    return r


@dataclass
class DesignChecks:
    """Design checks on a result: film thickness ratio and gas release."""

    lambda_risk: Risk = Risk.None_        # Lambda < 3 red, < 5 yellow
    gas_release_risk: Risk = Risk.None_   # p_min below p_sat (gas-off run) or cavitated at p_sat
    lambda_text: str = ""
    gas_release_text: str = ""


def design_checks(r: KeyResults, p_sat: float, gas_model_on: bool) -> DesignChecks:
    """Film thickness and gas release checks of a result.

    `p_sat` [Pa] is the saturation pressure of the case (0 if unknown);
    `gas_model_on` says whether the run itself modelled gas release.
    """
    d = DesignChecks()
    if math.isfinite(r.lambda_):
        d.lambda_risk = Risk.High if r.lambda_ < 3.0 else (Risk.Medium if r.lambda_ < 5.0 else Risk.Low)
        verdict = ("Mixed lubrication likely" if r.lambda_ < 3.0
                   else ("Thin film" if r.lambda_ < 5.0 else "Full film"))
        d.lambda_text = "%s (Lambda = %.1f). Contact is not modelled." % (verdict, r.lambda_)
    if p_sat > 0.0 and math.isfinite(r.p_min):
        # Gas-off run: the film falls below p_sat -> gas would be released.
        # Gas-on run: the cavitated film sits at p_sat; any cavitated area means release.
        if gas_model_on:
            release = (math.isfinite(r.cavitated_fraction) and r.cavitated_fraction > 0.0
                       and r.p_min <= p_sat * 1.0001)
        else:
            release = r.p_min < p_sat
        d.gas_release_risk = Risk.High if release else Risk.Low
        d.gas_release_text = "%s: film p_min %.2f bar, p_sat %.2f bar." % (
            "Gas release in the film" if release else "No gas release", r.p_min * 1e-5, p_sat * 1e-5)
    return d


def percent_difference(a: float, b: float) -> float:
    """Percent difference (b - a) / |a| x 100; NaN when a is 0 or either is NaN."""
    if not math.isfinite(a) or not math.isfinite(b) or a == 0.0:
        return NAN
    return (b - a) / abs(a) * 100.0


# ---------------------------------------------------------------------------
# Field maps offered for a result, by solver form (plan 0.5)
# ---------------------------------------------------------------------------

@dataclass
class FieldView:
    """One field map offered for a result.

    FBNS: the cavity is liquid at fraction theta plus a massless bubble (no
    shear) at the cavity pressure. No gas mass is tracked, so FBNS offers
    pressure, film thickness, void fraction 1 - theta, effective density
    theta x rho_liquid and temperature; never alpha_gas, dissolved_gas, rho or
    gas_mass_transfer. COUPLED: pressure, film thickness, free-gas volume
    fraction, dissolved content, gas mass transfer, mixture density and
    viscosity, temperature.
    """

    id: str = ""       # "p", "h", "void", "effective_density", or a grid field name
    label: str = ""    # UI label
    unit: str = ""     # SI unit of the values
    tooltip: str = ""  # one line; model caveats


class ResultForm(enum.Enum):
    """Solver form of a result: FBNS pressure plateau, COUPLED gas transport, or other."""

    Fbns = 0
    Coupled = 1
    Other = 2


def result_form(cfg: SimulationConfig) -> ResultForm:
    """Solver form of the run from its cavitation model."""
    model = cfg.get("cavitation_model")
    if model == "FBNS":
        return ResultForm.Fbns
    if model == "COUPLED":
        return ResultForm.Coupled
    return ResultForm.Other


def result_fields(cfg: SimulationConfig, grid: ResultGrid) -> list[FieldView]:
    """Views available for `grid` under the run's model (fields missing from the grid are left out)."""
    views: list[FieldView] = []

    def add_if(field_name: str, view: FieldView) -> None:
        if grid.field(field_name) is not None:
            views.append(view)

    add_if("p", FieldView("p", "Pressure", "Pa", "Film pressure, absolute."))
    add_if("h", FieldView("h", "Film thickness", "m", "Gap between shaft and bore."))
    if result_form(cfg) == ResultForm.Coupled:
        add_if("alpha_gas", FieldView("alpha_gas", "Free-gas volume fraction", "-",
                                      "Volume fraction of released refrigerant gas and oil vapour."))
        add_if("dissolved_gas", FieldView("dissolved_gas", "Dissolved refrigerant content", "kg/kg",
                                          "Refrigerant still dissolved in the oil."))
        add_if("gas_mass_transfer", FieldView("gas_mass_transfer", "Gas mass transfer", "kg/(m2 s)",
                                              "Release from the oil (positive) or absorption (negative)."))
        add_if("rho", FieldView("rho", "Mixture density", "kg/m3",
                                "Density of oil, dissolved and free refrigerant."))
        add_if("mu", FieldView("mu", "Mixture viscosity", "Pa s",
                               "Void-weighted (Dukler) mixture viscosity; not validated for "
                               "oil-refrigerant mixtures."))
    else:
        # FBNS (and older models): the void is massless; only theta is computed.
        add_if("film_content", FieldView("void", "Void fraction 1 - theta", "-",
                                         "Part of the gap not filled by liquid. In this model the void is "
                                         "massless; gas and vapour are not distinguished."))
        add_if("film_content", FieldView("effective_density", "Effective density theta x rho_liquid", "kg/m3",
                                         "Liquid at fraction theta; the bubble carries no mass and no shear."))
    add_if("T", FieldView("T", "Temperature", "K", "Film temperature."))
    return views


_GAS_VIEW_IDS = ("alpha_gas", "dissolved_gas", "gas_mass_transfer", "rho", "mu")


def field_view_values(view: FieldView, grid: ResultGrid, cfg: SimulationConfig) -> np.ndarray:
    """Values of a view, row-major like the grid fields (derived views computed).

    Empty array when the view is not available.
    """
    empty = np.zeros(0)
    film = grid.field("film_content")
    if view.id == "void":
        return empty if film is None else 1.0 - film
    if view.id == "effective_density":
        if film is None:
            return empty
        rho_liquid = grid.field("rho_liquid_solution")
        if rho_liquid is not None and rho_liquid.size >= film.size:
            return film * rho_liquid[:film.size]
        rho = np.full(film.size, cfg.get_float("rho"))
        if rho_liquid is not None:
            rho[:rho_liquid.size] = rho_liquid
        return film * rho
    # Gas fields exist only in COUPLED results; FBNS never shows them.
    if result_form(cfg) != ResultForm.Coupled and view.id in _GAS_VIEW_IDS:
        return empty
    values = grid.field(view.id)
    return empty if values is None else values.copy()
