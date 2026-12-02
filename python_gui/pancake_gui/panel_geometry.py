"""Geometry panel: bearing size, clearance, oil feed and (Advanced) tilt (port of src/gui/panel_geometry.cpp)."""

from __future__ import annotations

from . import ui_widgets as ui
from .case_model import FeedType
from .case_status import Node
from .ui_widgets import CaseField, Option
from .units import UnitFamily


class GeometryPanel:
    """Bearing diameter, length, radial clearance, oil feed; Advanced: hole position, tilt."""

    def __init__(self, app, parent):
        self.app = app
        units = app.units()
        changed = app.mark_changed
        refresh = app.request_refresh

        def field(path):
            return CaseField(app, path)

        def number(label, help_text, field_id, path, family, fmt="%.6g"):
            f = field(path)
            return form.number(label, help_text, field_id, f.get, f.set, family, units, changed, fmt, refresh)

        form = self.form = ui.Form(parent)
        number("Bearing diameter D", "Nominal bore (shaft) diameter, D = 2R. Typical: 15 to 40 mm.",
               "geom.diameter", "bearing_diameter", UnitFamily.Length)
        number("Bearing length L", "Axial length of the film. Typical L/D: 0.5 to 1.2.",
               "geom.length", "bearing_length", UnitFamily.Length)
        number("Radial clearance c", "Bore radius minus shaft radius. Typical c/R: 0.001 to 0.002 (10 to 40 um).",
               "geom.clearance", "radial_clearance", UnitFamily.SmallLength)
        feed_type = field("feed.type")
        form.radio("Oil feed", "Where oil enters the film.",
                   [Option(FeedType.Hole, "Hole", "Circular feed hole in the bearing."),
                    Option(FeedType.Groove, "Groove", "Axial feed groove across the bearing length.")],
                   feed_type.get, feed_type.set, changed)
        number("Feed angle", "Centre of the feed, measured from the fixed-frame x axis in the direction "
                             "of rotation (theta_in = 0 at the feed).",
               "geom.feed_angle", "feed.angle_deg", UnitFamily.Angle)
        self.hole_diameter = number("Hole diameter", "Diameter of the feed hole. Typical: 1 to 4 mm.",
                                    "geom.hole_diameter", "feed.hole_diameter", UnitFamily.Length)
        self.groove_width = number("Groove width", "Angular width of the axial feed groove. Typical: 10 to 30 deg.",
                                   "geom.groove_width", "feed.groove_width_deg", UnitFamily.Angle)

        # Advanced
        self.hole_mid = form.checkbox("Hole at mid-length", "Feed hole centred along the bearing length.",
                                      lambda: app.case.feed.hole_axial_position < 0.0, self._set_mid_length, changed)
        self.hole_axial = number("Hole axial position", "Distance of the hole centre from the bearing end at z = 0.",
                                 "geom.hole_axial", "feed.hole_axial_position", UnitFamily.Length)
        self.tilt = number("Tilt angle gamma", "Shaft axis relative to the bearing axis (slope of the film along the "
                                               "length). 0 = aligned. Typical: below 1 mrad.",
                           "geom.tilt", "tilt_angle", UnitFamily.TiltAngle)
        self.tilt_direction = number("Tilt direction", "Fixed-frame angle toward which the shaft axis tilts, in the "
                                                       "direction of rotation.",
                                     "geom.tilt_direction", "tilt_direction_deg", UnitFamily.Angle)

        self.l_over_d = form.value("L/D", "Length-to-diameter ratio.", self._l_over_d)
        self.c_over_r = form.value("c/R", "Relative clearance: radial clearance per radius.", self._c_over_r)

    def _set_mid_length(self, mid_length: bool) -> None:
        self.app.case.feed.hole_axial_position = -1.0 if mid_length else 0.5 * self.app.case.bearing_length

    def _l_over_d(self) -> str:
        c = self.app.case
        return "%.3g" % (c.bearing_length / c.bearing_diameter) if c.bearing_diameter > 0.0 else ""

    def _c_over_r(self) -> str:
        c = self.app.case
        return "%.3g" % (c.radial_clearance / (0.5 * c.bearing_diameter)) if c.bearing_diameter > 0.0 else ""

    def refresh(self) -> None:
        """Values and the rows shown for the feed type and the Advanced toggle."""
        case = self.app.case
        advanced = self.app.advanced[Node.Geometry.value]
        hole = case.feed.type == FeedType.Hole
        self.hole_diameter.show(hole)
        self.groove_width.show(not hole)
        self.hole_mid.show(advanced and hole)
        self.hole_axial.show(advanced and hole and case.feed.hole_axial_position >= 0.0)
        self.tilt.show(advanced)
        self.tilt_direction.show(advanced)
        self.l_over_d.show(case.bearing_diameter > 0.0)
        self.c_over_r.show(case.bearing_diameter > 0.0)
        self.form.refresh()
