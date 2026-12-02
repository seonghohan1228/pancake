"""Instant engineering estimates shown before a run, no solver call
(port of src/gui/estimates.hpp/.cpp).

Sommerfeld number, saturation pressure, pressure margin, the gaseous-cavitation
onset verdict from the onset chart, and a rough run time.

Onset chart (deck p43): pressure drop ratio Phi(S) = (p_amb - p_min) / P with
specific load P = W / (L D), from gas-free solutions. Gas release starts when
the pressure margin (p_amb - p_sat) / P falls below Phi(S). The curve comes
from the tester bearing (L/D = 0.93, axial groove); for other bearings it is an
estimate, and the run itself gives the direct check (film p_min vs p_sat).
"""

from __future__ import annotations

import bisect
import enum
import math
from dataclasses import dataclass, field

from .case_model import AnalysisType, CaseModel, MeshLevel, mesh_level_cells, uses_coupled
from .fluid_library import FluidPair, PropertyValue, _lerp

_PI = 3.14159265358979323846

# Borderline band around the onset curve: |margin/P - Phi| <= band * Phi.
ONSET_BORDERLINE_BAND = 0.2

_physical_cores = 0
_logical_cores = 0


class OnsetVerdict(enum.Enum):
    """Design-risk verdict. Colours follow the risk: Expected = red,
    Borderline = yellow, NotExpected = green (docs/GUI_LGE_PLAN.md section 6)."""

    Unknown = enum.auto()
    NotExpected = enum.auto()
    Borderline = enum.auto()
    Expected = enum.auto()


def onset_verdict_text(verdict: OnsetVerdict) -> str:
    """Headline text of a verdict."""
    return {
        OnsetVerdict.Expected: "Gas release expected",
        OnsetVerdict.Borderline: "Gas release borderline",
        OnsetVerdict.NotExpected: "Gas release not expected",
    }.get(verdict, "Gas release: no estimate")


@dataclass
class OnsetPoint:
    """One point of the onset curve."""

    sommerfeld: float = 0.0
    pressure_drop_ratio: float = 0.0  # Phi


@dataclass
class OnsetCurve:
    """The onset curve (Phi vs S), sorted by S, plus where it came from."""

    points: list[OnsetPoint] = field(default_factory=list)
    source: str = ""

    def phi(self, sommerfeld: float) -> float:
        """Phi at S, log-log interpolation; NaN outside the curve's S range."""
        if not self.covers(sommerfeld):
            return math.nan
        upper = bisect.bisect_right([p.sommerfeld for p in self.points], sommerfeld)
        if upper == len(self.points):
            return self.points[-1].pressure_drop_ratio
        if upper == 0:
            return self.points[0].pressure_drop_ratio
        a, b = self.points[upper - 1], self.points[upper]
        w = ((math.log(sommerfeld) - math.log(a.sommerfeld))
             / (math.log(b.sommerfeld) - math.log(a.sommerfeld)))
        return math.exp(_lerp(math.log(a.pressure_drop_ratio), math.log(b.pressure_drop_ratio), w))

    def covers(self, sommerfeld: float) -> bool:
        """True when S lies inside the curve's S range."""
        return (bool(self.points) and math.isfinite(sommerfeld)
                and self.points[0].sommerfeld <= sommerfeld <= self.points[-1].sommerfeld)


# Phi = (p_amb - p_min) / P of the converged gas-free COUPLED runs G1-G8,
# lge-onset-chart-20261116/gas_off/G*/accepted.json (isothermal 24.4 degC,
# c = 0.274, chamber 200 bar, tester R = 21.5 mm, L = 40 mm, groove feed).
# G4, G5 and G9 (S = 0.2 at two loads and at 16.6 bar) give the same Phi, so
# the curve is dimensionless for this bearing.
_TESTER_CURVE = OnsetCurve(
    [OnsetPoint(0.02, 5.7280), OnsetPoint(0.05, 2.7481), OnsetPoint(0.1, 1.7644),
     OnsetPoint(0.2, 1.2137), OnsetPoint(0.5, 0.8171), OnsetPoint(1.0, 0.6746),
     OnsetPoint(3.0, 0.5822)],
    "Tester bearing (L/D = 0.93, axial groove), gas-free runs, lge-onset-chart-20261116")


def tester_onset_curve() -> OnsetCurve:
    """The curve shipped with the GUI (tester bearing, gas-free runs G1-G8)."""
    return _TESTER_CURVE


@dataclass
class RunTime:
    """Wall-time estimate for the chosen core count (docs/GUI_LGE_PLAN.md 0.2)."""

    typical_s: float = 0.0        # headline value
    low_s: float = 0.0
    high_s: float = 0.0
    core_hours: float = 0.0       # typical core-time (wall x processes)
    per_revolution_s: float = 0.0  # transient: typical wall time of one revolution
    cores: int = 1
    effective_cores: float = 1.0  # processes counted as physical cores
    basis: str = ""               # which measured form the estimate scales


@dataclass
class Estimates:
    """Pre-run estimates of a case."""

    viscosity: float = 0.0            # Pa s at ambient T and content
    specific_load: float = 0.0        # P = W / (L D) [Pa]
    sommerfeld: float = 0.0           # S = mu N L D (R/c)^2 / W, N in rev/s
    content: float = 0.0              # kg/kg
    saturation_pressure: float = 0.0  # Pa
    pressure_margin: float = 0.0      # p_amb - p_sat [Pa]
    margin_ratio: float = 0.0         # (p_amb - p_sat) / P
    onset_phi: float = 0.0            # Phi(S) from the chart
    verdict: OnsetVerdict = OnsetVerdict.Unknown
    fluid_in_range: bool = True       # ambient state inside the fluid table
    run_time: RunTime = field(default_factory=RunTime)  # wall-time estimate at the case's core count
    note: str = ""                    # why something is unknown


def set_machine_cores(physical: int, logical: int) -> None:
    """Physical cores and hardware threads of this computer (0 = unknown).

    Set once by the GUI; processes beyond the physical cores count as 0.25 of a
    core each (hyperthreads), beyond the threads as nothing.
    """
    global _physical_cores, _logical_cores
    _physical_cores = max(0, physical)
    _logical_cores = max(_physical_cores, logical)


def machine_physical_cores() -> int:
    """Physical cores set by set_machine_cores (0 = unknown)."""
    return _physical_cores


def machine_logical_cores() -> int:
    """Hardware threads set by set_machine_cores (0 = unknown)."""
    return _logical_cores


def sommerfeld_number(viscosity: float, speed_rad_s: float, length: float, diameter: float,
                      radial_clearance: float, load: float) -> float:
    """Sommerfeld number S = mu N L D (R/c)^2 / W with N in rev/s; NaN without load or clearance."""
    if load <= 0.0 or radial_clearance <= 0.0:
        return math.nan
    revolutions_per_s = abs(speed_rad_s) / (2.0 * _PI)
    ratio = 0.5 * diameter / radial_clearance
    return viscosity * revolutions_per_s * length * diameter * ratio * ratio / load


def onset_verdict(margin_ratio: float, phi: float) -> OnsetVerdict:
    """Verdict from the margin ratio and Phi(S)."""
    if not math.isfinite(margin_ratio) or not math.isfinite(phi) or phi <= 0.0:
        return OnsetVerdict.Unknown
    if abs(margin_ratio - phi) <= ONSET_BORDERLINE_BAND * phi:
        return OnsetVerdict.Borderline
    return OnsetVerdict.Expected if margin_ratio < phi else OnsetVerdict.NotExpected


def estimate_run_time(model: CaseModel, pair: FluidPair | None) -> RunTime:
    """Run-time estimate from the measured core-times at 720 x 192 (plan 0.2).

    Scaled linearly with the cell count, by steps per revolution (transient)
    and by the core count with parallel efficiency 1 / (1 + 0.02 (p - 1)).
    """
    m = model
    # Measured core-times at 720 x 192 on afml-r6 (rev. 3; core-time = wall x
    # processes): (low, typical, high) in core-hours.
    coupled = uses_coupled(m, pair)
    r = RunTime(cores=max(1, m.cores))
    if m.analysis == AnalysisType.Steady:
        if not m.thermal and not coupled:
            core_h = (5.0 / 60.0, 10.0 / 60.0, 15.0 / 60.0)
            r.basis = "isothermal steady FBNS: 5-15 core-min"
        elif not m.thermal:
            core_h = (0.8, 9.6, 29.6)  # 2-74 min wall, median 24 min, on 24 processes
            r.basis = "isothermal steady COUPLED: 2-74 min on 24 processes"
        elif not coupled:
            core_h = (0.8, 2.5, 8.0)
            r.basis = "thermal steady FBNS: 0.8-8 core-h"
        else:
            core_h = (10.0, 22.0, 50.0)
            r.basis = "thermal steady COUPLED: 10-50 core-h"
    else:
        # FBNS transient per revolution: 0.5 core-h at 360 steps, 3.7 core-h at
        # 1440 steps -> C(n) = 0.5 (n / 360)^1.44.
        steps = float(max(1, m.steps_per_revolution))
        per_rev = 0.5 * math.pow(steps / 360.0, 1.44)
        factor = (0.7, 1.0, 1.4)
        r.basis = "isothermal transient FBNS: 0.5 core-h/rev at 1 deg, 3.7 at 0.25 deg"
        if m.thermal:
            # Simplified thermal transient, measured 1.0-1.5 x isothermal per step.
            factor = (1.0, 1.5, 2.0)
            r.basis += "; thermal x1.0-2.0 (measured per step)"
        revolutions = max(0.0, m.revolutions)
        core_h = tuple(per_rev * f * revolutions for f in factor)
        r.per_revolution_s = per_rev * factor[1] * 3600.0
    n_theta, n_z = m.n_theta, m.n_z
    if m.mesh_level != MeshLevel.Custom:
        n_theta, n_z = mesh_level_cells(m.mesh_level)
    cell_ratio = float(n_theta) * n_z / (720.0 * 192.0)
    # Processes on physical cores count fully; on hyperthreads 0.25 each;
    # beyond the hardware threads they only share time.
    p = float(r.cores)
    if _physical_cores > 0:
        physical = float(min(r.cores, _physical_cores))
        threads = float(min(r.cores, _logical_cores)) - physical
        p = physical + 0.25 * max(0.0, threads)
    r.effective_cores = p
    processes = p / (1.0 + 0.02 * (p - 1.0))  # p x efficiency

    def wall(core_hours: float) -> float:
        return core_hours * cell_ratio * 3600.0 / processes

    r.low_s, r.typical_s, r.high_s = wall(core_h[0]), wall(core_h[1]), wall(core_h[2])
    r.core_hours = core_h[1] * cell_ratio
    r.per_revolution_s *= cell_ratio / processes
    return r


def format_run_time(run_time: RunTime) -> str:
    """Run time as text, e.g. "about 25 min (12 min to 40 min) on 4 cores"."""
    def text(seconds: float) -> str:
        if seconds < 90.0:
            return "%.0f s" % seconds
        if seconds < 5400.0:
            return "%.0f min" % (seconds / 60.0)
        return "%.1f h" % (seconds / 3600.0)

    r = run_time
    return (f"about {text(r.typical_s)} ({text(r.low_s)} to {text(r.high_s)}) on "
            f"{r.cores}{' core' if r.cores == 1 else ' cores'}")


def compute_estimates(model: CaseModel, pair: FluidPair | None) -> Estimates:
    """All pre-run estimates of a case; `note` says why something is unknown."""
    m = model
    e = Estimates()
    e.run_time = estimate_run_time(m, pair)
    e.specific_load = (m.load / (m.bearing_length * m.bearing_diameter)
                       if m.bearing_length > 0.0 and m.bearing_diameter > 0.0 else 0.0)
    if pair is None or not pair.loaded():
        e.note = "Choose a fluid pair for the estimates."
        return e
    if m.saturated:
        content = pair.saturated_content(m.ambient_pressure, m.ambient_temperature)
    else:
        content = PropertyValue(m.content, pair.content_min() <= m.content <= pair.content_max())
    e.content = content.value
    mu = pair.dynamic_viscosity(e.content, m.ambient_temperature)
    p_sat = pair.saturation_pressure(e.content, m.ambient_temperature)
    e.viscosity = mu.value
    e.saturation_pressure = p_sat.value
    e.fluid_in_range = content.in_range and mu.in_range and p_sat.in_range
    e.pressure_margin = m.ambient_pressure - e.saturation_pressure
    if m.load <= 0.0:
        e.note = "Enter the load for S and the onset check."
        return e
    e.sommerfeld = sommerfeld_number(e.viscosity, m.speed, m.bearing_length, m.bearing_diameter,
                                     m.radial_clearance, m.load)
    e.margin_ratio = e.pressure_margin / e.specific_load
    curve = tester_onset_curve()
    if not curve.covers(e.sommerfeld):
        e.note = "S is outside the onset chart (0.02 to 3); run the case for the direct check."
        e.onset_phi = math.nan
        # Below the chart's lowest S the film pressure drop only grows, so a
        # margin below the last Phi still means gas release.
        if (e.sommerfeld < curve.points[0].sommerfeld
                and e.margin_ratio < curve.points[0].pressure_drop_ratio):
            e.verdict = OnsetVerdict.Expected
        return e
    e.onset_phi = curve.phi(e.sommerfeld)
    e.verdict = onset_verdict(e.margin_ratio, e.onset_phi)
    return e
