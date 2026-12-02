"""Selectable zero of every angle axis and polar plot (port of src/gui/angle_reference.hpp).

Deck p18: fixed frame, maximum film thickness (theta), minimum film thickness,
feed (theta_in), opposite the feed. Angles grow in the direction of rotation.
Moving zeros (h_max, h_min) are taken from the field shown, so a transient view
follows the instant.
"""

from __future__ import annotations

import enum
import math


class AngleZero(enum.Enum):
    """Zero of the displayed angle (settings store it as its int value)."""

    Fixed = 0
    MaxFilm = 1
    MinFilm = 2
    Feed = 3
    OppositeFeed = 4


def angle_zero_name(zero: AngleZero) -> str:
    """Name shown in the angle-zero selector."""
    return {
        AngleZero.Fixed: "Fixed frame",
        AngleZero.MaxFilm: "Maximum film (theta)",
        AngleZero.MinFilm: "Minimum film",
        AngleZero.Feed: "Feed (theta_in)",
        AngleZero.OppositeFeed: "Opposite the feed",
    }.get(zero, "Fixed frame")


def angle_axis_label(zero: AngleZero) -> str:
    """Axis label naming the zero, e.g. "Angle from feed, theta_in [deg]"."""
    return {
        AngleZero.Fixed: "Angle, fixed frame [deg]",
        AngleZero.MaxFilm: "Angle from max. film, theta [deg]",
        AngleZero.MinFilm: "Angle from min. film [deg]",
        AngleZero.Feed: "Angle from feed, theta_in [deg]",
        AngleZero.OppositeFeed: "Angle from opposite the feed [deg]",
    }.get(zero, "Angle [deg]")


def angle_axis_start(zero: AngleZero) -> float:
    """Default first value of the axis window (deck p47 shows theta_in from -240)."""
    if zero == AngleZero.Feed:
        return -240.0
    if zero in (AngleZero.MinFilm, AngleZero.OppositeFeed):
        return -180.0
    return 0.0


def angle_zero_position(zero: AngleZero, feed_deg: float, theta_hmax_deg: float,
                        theta_hmin_deg: float) -> float:
    """Fixed-frame angle [deg] of the chosen zero."""
    if zero == AngleZero.MaxFilm:
        return theta_hmax_deg
    if zero == AngleZero.MinFilm:
        return theta_hmin_deg
    if zero == AngleZero.Feed:
        return feed_deg
    if zero == AngleZero.OppositeFeed:
        return feed_deg + 180.0
    return 0.0


def display_angle(fixed_deg: float, zero_deg: float, start_deg: float,
                  rotation_sign: float = 1.0) -> float:
    """Maps a fixed-frame angle to the displayed angle in [start, start + 360).

    `rotation_sign` is +1 when the shaft turns toward increasing fixed-frame angle.
    """
    value = (1.0 if rotation_sign >= 0.0 else -1.0) * (fixed_deg - zero_deg)
    value = math.fmod(value - start_deg, 360.0)
    if value < 0.0:
        value += 360.0
    return value + start_deg
