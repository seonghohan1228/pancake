"""Display units per field (port of src/gui/units.hpp/.cpp).

The case model and config stay SI; each unit-aware widget converts for display
only (affine: display = si * scale + offset). The first option of each family
is the engineering default shown to a new user.
"""

from __future__ import annotations

import enum
import math
from dataclasses import dataclass


class UnitFamily(enum.Enum):
    """Kind of quantity a widget shows; selects the list of display units."""

    Fixed = enum.auto()         # dimensionless or single unit
    Pressure = enum.auto()      # bar, MPa, kPa, Pa
    Length = enum.auto()        # mm, m
    SmallLength = enum.auto()   # um, mm, m (clearance, film thickness, roughness)
    Angle = enum.auto()         # deg, rad
    TiltAngle = enum.auto()     # mrad, deg (stored: rad = small-angle slope)
    Speed = enum.auto()         # rpm, Hz, rad/s (stored: rad/s)
    Temperature = enum.auto()   # degC, K
    Content = enum.auto()       # wt%, kg/kg
    Force = enum.auto()         # N, kN
    Mass = enum.auto()          # kg, g
    Time = enum.auto()          # s, ms
    Viscosity = enum.auto()     # mPa s, Pa s
    HeatTransfer = enum.auto()  # W/(m^2 K)
    Conductivity = enum.auto()  # W/(m K)
    Torque = enum.auto()        # N m, N mm
    Power = enum.auto()         # W, kW


@dataclass(frozen=True)
class UnitOption:
    """One display unit: display = si * scale + offset."""

    label: str
    scale: float
    offset: float = 0.0


_PI = math.pi

_OPTIONS: dict[UnitFamily, list[UnitOption]] = {
    UnitFamily.Fixed: [UnitOption("", 1.0)],
    UnitFamily.Pressure: [UnitOption("bar", 1e-5), UnitOption("MPa", 1e-6),
                          UnitOption("kPa", 1e-3), UnitOption("Pa", 1.0)],
    UnitFamily.Length: [UnitOption("mm", 1e3), UnitOption("m", 1.0)],
    UnitFamily.SmallLength: [UnitOption("um", 1e6), UnitOption("mm", 1e3), UnitOption("m", 1.0)],
    UnitFamily.Angle: [UnitOption("deg", 1.0), UnitOption("rad", _PI / 180.0)],
    UnitFamily.TiltAngle: [UnitOption("mrad", 1e3), UnitOption("deg", 180.0 / _PI)],
    UnitFamily.Speed: [UnitOption("rpm", 60.0 / (2.0 * _PI)), UnitOption("Hz", 1.0 / (2.0 * _PI)),
                       UnitOption("rad/s", 1.0)],
    UnitFamily.Temperature: [UnitOption("degC", 1.0, -273.15), UnitOption("K", 1.0)],
    UnitFamily.Content: [UnitOption("wt%", 100.0), UnitOption("kg/kg", 1.0)],
    UnitFamily.Force: [UnitOption("N", 1.0), UnitOption("kN", 1e-3)],
    UnitFamily.Mass: [UnitOption("kg", 1.0), UnitOption("g", 1e3)],
    UnitFamily.Time: [UnitOption("s", 1.0), UnitOption("ms", 1e3)],
    UnitFamily.Viscosity: [UnitOption("mPa s", 1e3), UnitOption("Pa s", 1.0)],
    UnitFamily.HeatTransfer: [UnitOption("W/(m2 K)", 1.0)],
    UnitFamily.Conductivity: [UnitOption("W/(m K)", 1.0)],
    UnitFamily.Torque: [UnitOption("N m", 1.0), UnitOption("N mm", 1e3)],
    UnitFamily.Power: [UnitOption("W", 1.0), UnitOption("kW", 1e-3)],
}


def unit_options(family: UnitFamily) -> list[UnitOption]:
    """Display units of a family; the first one is the default."""
    return _OPTIONS.get(family, _OPTIONS[UnitFamily.Fixed])


def to_display(unit: UnitOption, si: float) -> float:
    """SI value -> display value."""
    return si * unit.scale + unit.offset


def to_si(unit: UnitOption, display: float) -> float:
    """Display value -> SI value."""
    return (display - unit.offset) / unit.scale
