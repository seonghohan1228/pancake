"""Case report: one self-contained, printable HTML page (port of src/gui/case_report.cpp).

Inline CSS and SVG, no external files. The page holds the inputs, solver
form, estimates, key results, design checks and figures drawn from the data
of the run shown in Results.

In C++ this is the member ``GuiApp::export_case_report``; here it is the
function `export_case_report(app, html)`, which reads the same GuiApp state
(``app.records``, ``app.shown_record``, ``app.case``, ``app.config``,
``app.grid``, ``app.steps``, ``app.selected_step``, ``app.angle_zero``,
``app.hidden_keys``, ``app.case_path``) and calls ``app.pair()``,
``app.units()``, ``app.command_line_for()`` and ``app.set_status()``.
"""

from __future__ import annotations

import datetime
import math
from dataclasses import dataclass
from pathlib import Path

from . import result_data
from . import theme
from .angle_reference import angle_axis_label, angle_axis_start
from .case_model import AnalysisType, FeedType, GasModel, ShaftPosition, mesh_level_name
from .case_status import solver_form_text
from .estimates import OnsetVerdict, compute_estimates, onset_verdict_text
from .key_results import ResultForm, Risk, compute_key_results, design_checks, result_form
from .solver_runner import SolverState, to_string
from .ui_widgets import format_value, risk_color
from .units import UnitFamily, UnitOption, to_display, unit_options


def esc(text: str) -> str:
    """HTML-escapes &, <, > and double quotes."""
    return (text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def num(value: float, format: str = "%.4g") -> str:
    """printf-formatted number; "-" when not finite."""
    if value is None or not math.isfinite(value):
        return "-"
    return format % value


def _g(value: float) -> str:
    """A double as std::ostream writes it by default (6 significant digits)."""
    return "%g" % value


def eng(si: float, family: UnitFamily, format: str = "%.4g") -> str:
    """Value in the engineering default unit of its family (first option), e.g. "20 mm"."""
    unit = unit_options(family)[0]
    text = num(to_display(unit, si), format)
    if math.isfinite(si) and unit.label:
        text += " " + unit.label
    return text


def hex_colour(colour) -> str:
    """"#rrggbb" of a theme colour (RGBA floats 0..1 like ImVec4, or ints 0..255)."""
    rgb = list(colour)[:3]
    if all(isinstance(c, float) for c in rgb) and all(0.0 <= c <= 1.0 for c in rgb):
        rgb = [int(c * 255.0 + 0.5) for c in rgb]
    return "#%02x%02x%02x" % tuple(int(c) for c in rgb)


def risk_hex(risk: Risk) -> str:
    """Hex colour of a design risk (red / yellow / green)."""
    return hex_colour(risk_color(risk))


def verdict_hex(verdict: OnsetVerdict) -> str:
    """Hex colour of a gaseous-cavitation onset verdict."""
    if verdict == OnsetVerdict.Expected:
        return hex_colour(theme.RISK_HIGH)
    if verdict == OnsetVerdict.Borderline:
        return hex_colour(theme.RISK_MEDIUM)
    if verdict == OnsetVerdict.NotExpected:
        return hex_colour(theme.RISK_LOW)
    return hex_colour(theme.MUTED)


_VIRIDIS = ((68, 1, 84), (72, 40, 120), (62, 73, 137), (49, 104, 142), (38, 130, 142),
            (31, 158, 137), (53, 183, 121), (110, 206, 88), (253, 231, 37))


def viridis(t: float) -> str:
    """Viridis-like palette, t in [0, 1]."""
    t = min(max(t if math.isfinite(t) else 0.0, 0.0), 1.0) * 8.0
    i = min(int(t), 7)
    f = t - i
    a, b = _VIRIDIS[i], _VIRIDIS[i + 1]
    return "#%02x%02x%02x" % tuple(int(a[k] + f * (b[k] - a[k])) for k in range(3))


def nice_step(value_range: float) -> float:
    """Tick step of 1, 2 or 5 x 10^n giving about five ticks over `value_range`."""
    if not value_range > 0.0:
        return 1.0
    raw = value_range / 5.0
    base = 10.0 ** math.floor(math.log10(raw))
    ratio = raw / base
    return base * (1.0 if ratio < 1.5 else 2.0 if ratio < 3.5 else 5.0 if ratio < 7.5 else 10.0)


@dataclass
class Series:
    """One curve of a profile plot."""

    y: list[float]
    colour: str
    label: str


def svg_profile(x: list[float], series: list[Series], x0: float, x_label: str, y_label: str) -> str:
    """Line plot with axes and ticks as inline SVG; x over [x0, x0 + 360]."""
    width, height, left, right, top, bottom = 700.0, 230.0, 64.0, 16.0, 14.0, 42.0
    finite = [v for s in series for v in s.y if math.isfinite(v)]
    if not finite:
        return '<p class="muted">No data.</p>'
    lo, hi = min(finite), max(finite)
    if hi <= lo:
        hi = lo + max(abs(lo) * 0.1, 1e-9)
    step = nice_step(hi - lo)
    lo = math.floor(lo / step) * step
    hi = math.ceil(hi / step) * step

    def px(v: float) -> float:
        return left + (v - x0) / 360.0 * (width - left - right)

    def py(v: float) -> float:
        return top + (hi - v) / (hi - lo) * (height - top - bottom)

    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {_g(width)} {_g(height)}" class="fig">'
           f'<rect x="{_g(left)}" y="{_g(top)}" width="{_g(width - left - right)}" '
           f'height="{_g(height - top - bottom)}" fill="none" stroke="#444"/>']
    v = lo
    while v <= hi + step * 0.01:
        svg.append(f'<line x1="{_g(left - 4)}" x2="{_g(left)}" y1="{_g(py(v))}" y2="{_g(py(v))}" '
                   f'stroke="#444"/><text x="{_g(left - 6)}" y="{_g(py(v) + 4)}" '
                   f'text-anchor="end">{num(v, "%.4g")}</text>')
        v += step
    v = x0
    while v <= x0 + 360.0 + 0.01:
        svg.append(f'<line x1="{_g(px(v))}" x2="{_g(px(v))}" y1="{_g(height - bottom)}" '
                   f'y2="{_g(height - bottom + 4)}" stroke="#444"/><text x="{_g(px(v))}" '
                   f'y="{_g(height - bottom + 16)}" text-anchor="middle">{num(v, "%.0f")}</text>')
        v += 60.0
    svg.append(f'<text x="{_g((left + width - right) / 2)}" y="{_g(height - 6)}" text-anchor="middle">'
               f'{esc(x_label)}</text><text transform="translate(14,{_g((top + height - bottom) / 2)}) '
               f'rotate(-90)" text-anchor="middle">{esc(y_label)}</text>')
    legend_x = left + 8
    for s in series:
        points = "".join(f"{_g(px(x[i]))},{_g(py(s.y[i]))} "
                         for i in range(min(len(x), len(s.y))) if math.isfinite(s.y[i]))
        svg.append(f'<polyline fill="none" stroke="{s.colour}" stroke-width="1.8" points="{points}"/>')
        if len(series) > 1:
            svg.append(f'<line x1="{_g(legend_x)}" x2="{_g(legend_x + 18)}" y1="{_g(top + 12)}" '
                       f'y2="{_g(top + 12)}" stroke="{s.colour}" stroke-width="2"/><text '
                       f'x="{_g(legend_x + 22)}" y="{_g(top + 16)}">{esc(s.label)}</text>')
            legend_x += 30 + 7.0 * len(s.label)
    svg.append("</svg>")
    return "".join(svg)


def svg_map(grid, values, zero: float, start: float, aspect: float, unit: UnitOption, x_label: str) -> str:
    """Unwrapped field map (block-averaged to at most 180 x 48 cells) as inline SVG.

    `values` is row-major like the grid fields, in SI; `unit` converts it for display.
    """
    if grid.nx <= 0 or grid.ny <= 0 or len(values) < grid.nx * grid.ny:
        return '<p class="muted">Field not in the output.</p>'
    order = result_data.angle_order(grid, zero, start)
    cols, rows = min(grid.nx, 180), min(grid.ny, 48)
    cells = [0.0] * (cols * rows)
    lo, hi = math.inf, -math.inf
    for r in range(rows):
        j0 = r * grid.ny // rows
        j1 = max(j0 + 1, (r + 1) * grid.ny // rows)
        for b in range(cols):
            k0 = b * grid.nx // cols
            k1 = max(k0 + 1, (b + 1) * grid.nx // cols)
            total, count = 0.0, 0
            for j in range(j0, j1):
                base = j * grid.nx
                for k in range(k0, k1):
                    v = float(values[base + order.columns[k]])
                    if math.isfinite(v):
                        total += v
                        count += 1
            v = to_display(unit, total / count) if count else math.nan
            cells[r * cols + b] = v
            if math.isfinite(v):
                lo, hi = min(lo, v), max(hi, v)
    if not math.isfinite(lo):
        return '<p class="muted">No values.</p>'
    if hi <= lo:
        hi = lo + 1e-12
    map_w, map_h = 600.0, min(max(600.0 * aspect, 50.0), 360.0)
    left, top = 52.0, 10.0
    bar_x = left + map_w + 18
    width, height = bar_x + 80, top + map_h + 44
    cw, ch = map_w / cols, map_h / rows
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {_g(width)} {_g(height)}" '
           f'class="fig" shape-rendering="crispEdges">']
    for r in range(rows):
        for b in range(cols):
            v = cells[r * cols + b]
            # Row r = 0 is z = 0 (bottom of the map).
            svg.append(f'<rect x="{num(left + b * cw, "%.2f")}" y="{num(top + map_h - (r + 1) * ch, "%.2f")}" '
                       f'width="{num(cw + 0.05, "%.2f")}" height="{num(ch + 0.05, "%.2f")}" '
                       f'fill="{viridis((v - lo) / (hi - lo))}"/>')
    svg.append(f'<g shape-rendering="auto"><rect x="{_g(left)}" y="{_g(top)}" width="{_g(map_w)}" '
               f'height="{_g(map_h)}" fill="none" stroke="#444"/>')
    v = start
    while v <= start + 360.0 + 0.01:
        x = left + (v - start) / 360.0 * map_w
        svg.append(f'<text x="{_g(x)}" y="{_g(top + map_h + 15)}" text-anchor="middle">{num(v, "%.0f")}</text>')
        v += 60.0
    for v in (0.0, 0.5, 1.0):
        svg.append(f'<text x="{_g(left - 6)}" y="{_g(top + map_h * (1.0 - v) + 4)}" text-anchor="end">'
                   f'{num(v, "%.1f")}</text>')
    svg.append(f'<text x="{_g(left + map_w / 2)}" y="{_g(height - 6)}" text-anchor="middle">{esc(x_label)}'
               f'</text><text transform="translate(12,{_g(top + map_h / 2)}) rotate(-90)" '
               f'text-anchor="middle">z / L</text>')
    for i in range(32):
        svg.append(f'<rect x="{_g(bar_x)}" y="{num(top + map_h * (31 - i) / 32.0, "%.2f")}" width="14" '
                   f'height="{num(map_h / 32.0 + 0.1, "%.2f")}" fill="{viridis(i / 31.0)}"/>')
    svg.append(f'<text x="{_g(bar_x + 18)}" y="{_g(top + 10)}">{num(hi)}</text><text x="{_g(bar_x + 18)}" '
               f'y="{_g(top + map_h)}">{num(lo)}</text><text x="{_g(bar_x + 18)}" '
               f'y="{_g(top + map_h / 2 + 4)}">{esc(unit.label)}</text></g></svg>')
    return "".join(svg)


class Table:
    """Two-column HTML table under an h2 title."""

    def __init__(self, title: str):
        self.html = [f"<h2>{title}</h2><table>"]

    def row(self, name: str, value: str, colour: str = "") -> None:
        """Adds one row; `colour` (hex) tints the value."""
        style = f' style="color:{colour}"' if colour else ""
        self.html.append(f"<tr><th>{esc(name)}</th><td{style}>{esc(value)}</td></tr>")

    def str(self) -> str:
        """The table as HTML."""
        return "".join(self.html) + "</table>"


def contains_word(text: str, word: str) -> bool:
    """Case-insensitive substring test."""
    return word in text.lower()


_STYLE = (
    "body{font-family:Segoe UI,Arial,sans-serif;font-size:10.5pt;color:#222;max-width:820px;margin:18px auto;padding:0 14px}"
    "h1{font-size:16pt;margin:0 0 2px}h2{font-size:11.5pt;margin:14px 0 4px;border-bottom:1px solid #bbb}"
    ".meta{color:#555;margin:0}.mono{font-family:Consolas,monospace;font-size:9pt;word-break:break-all}"
    ".cols{display:flex;gap:18px;flex-wrap:wrap}.cols>div{flex:1 1 380px}"
    "table{border-collapse:collapse;width:100%}th,td{text-align:left;padding:2px 6px;border-bottom:1px solid #e3e3e3;"
    "vertical-align:top}th{font-weight:normal;color:#444;width:52%}td{font-weight:600}"
    ".muted{color:#777}.fig{width:100%;height:auto;font-size:10px;font-family:Segoe UI,Arial,sans-serif}"
    ".note{font-size:9pt;color:#555;margin-top:14px;border-top:1px solid #bbb;padding-top:6px}"
    "@media print{body{margin:0;max-width:none}h2{break-after:avoid}.fig{break-inside:avoid}}"
)


def export_case_report(app, html: str | Path) -> bool:
    """Writes the case report of the run shown in Results (or the current case) to `html`.

    Sets the status line and returns False when the file cannot be written.
    """
    html = Path(html)
    records = app.records
    record = records[app.shown_record] if 0 <= app.shown_record < len(records) else None
    m = record.job.model if record else app.case
    cfg = record.job.config if record else app.config
    case_file = Path(record.job.config_file) if record else (Path(app.case_path) if app.case_path else None)
    command = record.command if record else app.command_line_for(app.case_path, max(1, app.case.cores))
    loaded_pair = app.pair()
    fluid = loaded_pair if loaded_pair is not None and loaded_pair.id == m.fluid_pair else None
    est = compute_estimates(m, fluid)
    steps = app.steps
    latest = app.selected_step < 0 or app.selected_step >= len(steps) - 1
    grid = app.grid
    have_results = False
    results = None
    if record and record.results_ready and latest:
        results, have_results = record.results, True
    elif grid is not None:
        results, have_results = compute_key_results(grid, cfg), True
    p_sat = record.job.saturation_pressure if record else est.saturation_pressure
    transient = m.analysis == AnalysisType.Transient

    date = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    title = case_file.stem if case_file else "Unsaved case"

    out = [f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>{esc(title)}'
           f" - bearing case report</title><style>{_STYLE}</style></head><body>"]
    out.append(f'<h1>{esc(title)}</h1><p class="meta">Journal bearing case report, {date}</p>')
    out.append(f'<p class="meta">Case file: {esc(str(case_file) if case_file else "(not saved)")}'
               f'</p><p class="meta">Command: <span class="mono">{esc(command)}</span></p>')

    # Inputs
    geometry = Table("Geometry")
    geometry.row("Bearing diameter D", eng(m.bearing_diameter, UnitFamily.Length))
    geometry.row("Bearing length L", eng(m.bearing_length, UnitFamily.Length))
    geometry.row("Radial clearance c", eng(m.radial_clearance, UnitFamily.SmallLength))
    geometry.row("Oil feed", ("hole" if m.feed.type == FeedType.Hole else "groove") + " at "
                 + num(m.feed.angle_deg, "%.1f") + " deg (fixed frame)")
    if m.feed.type == FeedType.Hole:
        geometry.row("Hole diameter", eng(m.feed.hole_diameter, UnitFamily.Length))
    else:
        geometry.row("Groove width", num(m.feed.groove_width_deg, "%.1f") + " deg")
    geometry.row("Supply pressure above ambient", eng(m.feed.supply_overpressure, UnitFamily.Pressure))
    if m.tilt_angle != 0.0:
        geometry.row("Tilt angle, direction", eng(m.tilt_angle, UnitFamily.TiltAngle) + ", "
                     + num(m.tilt_direction_deg, "%.1f") + " deg")

    fluid_table = Table("Fluid")
    if fluid:
        fluid_table.row("Oil-refrigerant pair", fluid.name or fluid.id)
        fluid_table.row("Oil / refrigerant", fluid.oil + " / " + fluid.refrigerant)
        fluid_table.row("Source", fluid.source or "-")
        if fluid.note:
            fluid_table.row("Note", fluid.note)
    else:
        fluid_table.row("Oil-refrigerant pair", m.fluid_pair + " (not loaded)" if m.fluid_pair else "(none)")
    fluid_table.row("Refrigerant content",
                    "saturated at ambient pressure (" + eng(est.content, UnitFamily.Content, "%.3g") + ")"
                    if m.saturated else eng(m.content, UnitFamily.Content, "%.3g"))
    if m.roughness_shaft > 0.0 or m.roughness_bush > 0.0:
        fluid_table.row("Surface roughness Rq shaft / bush", eng(m.roughness_shaft, UnitFamily.SmallLength)
                        + " / " + eng(m.roughness_bush, UnitFamily.SmallLength))

    operating = Table("Operating conditions")
    operating.row("Analysis", "transient" if transient else "steady")
    operating.row("Speed", eng(m.speed, UnitFamily.Speed))
    if transient:
        operating.row("Load table", Path(m.load_table.file).name if m.load_table.file else "")
        operating.row("Moving mass", eng(m.moving_mass, UnitFamily.Mass))
        operating.row("Revolutions", num(m.revolutions, "%.3g"))
    elif m.position == ShaftPosition.LoadBalance:
        operating.row("Load", eng(m.load, UnitFamily.Force) + " toward " + num(m.load_direction_deg, "%.0f") + " deg")
        operating.row("Specific load P = W/(LD)", eng(est.specific_load, UnitFamily.Pressure))
    else:
        operating.row("Fixed shaft position", "eccentricity ratio " + num(m.fixed_eccentricity_ratio, "%.3f")
                      + ", attitude " + num(m.fixed_attitude_deg, "%.1f") + " deg")
    operating.row("Ambient pressure", eng(m.ambient_pressure, UnitFamily.Pressure))
    operating.row("Ambient temperature", eng(m.ambient_temperature, UnitFamily.Temperature, "%.1f"))

    model_table = Table("Model and mesh")
    model_table.row("Dissolved-gas release", "on (GC+VC)" if m.dissolved_gas else "off (VC only)")
    if m.dissolved_gas:
        model_table.row("Gas model", "pressure plateau at p_sat" if m.gas_model == GasModel.Plateau
                        else "gas transport")
    model_table.row("Thermal analysis", "on" if m.thermal else "off (isothermal)")
    model_table.row("Solver form", solver_form_text(m, fluid))
    model_table.row("Mesh", f"{mesh_level_name(m.mesh_level)}, {m.n_theta} x {m.n_z} cells")
    if transient:
        model_table.row("Time steps per revolution", str(m.steps_per_revolution))

    estimates = Table("Estimates (before the run)")
    estimates.row("Viscosity at ambient state", eng(est.viscosity, UnitFamily.Viscosity))
    estimates.row("Sommerfeld number S", num(est.sommerfeld, "%.4g"))
    estimates.row("Saturation pressure p_sat", eng(est.saturation_pressure, UnitFamily.Pressure))
    estimates.row("Pressure margin p_amb - p_sat", eng(est.pressure_margin, UnitFamily.Pressure))
    estimates.row("Margin / specific load", num(est.margin_ratio, "%.3g"))
    estimates.row("Onset chart Phi(S)", num(est.onset_phi, "%.3g"))
    estimates.row("Gaseous cavitation", onset_verdict_text(est.verdict), verdict_hex(est.verdict))
    if not est.fluid_in_range:
        estimates.row("Fluid table", "case state outside the table (clamped)", hex_colour(theme.RISK_MEDIUM))

    out.append(f'<div class="cols"><div>{geometry.str()}{fluid_table.str()}</div><div>{operating.str()}'
               f'{model_table.str()}{estimates.str()}</div></div>')

    # Results
    unit_map = app.units()

    def rv(si: float, family: UnitFamily, id: str) -> str:
        return format_value(si, family, unit_map, id) if math.isfinite(si) else "-"

    key = Table("Key results")
    if record:
        failed = record.outcome == SolverState.Failed
        key.row("Run", to_string(record.outcome) + (", converged" if record.converged else ", not converged"),
                hex_colour(theme.RISK_HIGH) if failed or not record.converged else "")
    if have_results:
        key.row("Minimum film thickness h_min", rv(results.h_min, UnitFamily.SmallLength, result_data.kUnitFilm))
        key.row("Eccentricity ratio", num(results.eccentricity_ratio, "%.3f"))
        key.row("Attitude angle", num(results.attitude_deg, "%.1f") + " deg")
        key.row("Friction torque", rv(results.friction_torque, UnitFamily.Torque, result_data.kUnitTorque))
        key.row("Friction power loss", rv(results.friction_power, UnitFamily.Power, result_data.kUnitPower))
        key.row("Peak pressure", rv(results.p_max, UnitFamily.Pressure, result_data.kUnitPressure))
        key.row("Cavitated area (void fraction > 0)", num(results.cavitated_fraction * 100.0, "%.1f") + " %")
        key.row("Shear share of film force", num(results.shear_share * 100.0, "%.1f") + " %")
        if math.isfinite(results.lambda_):
            key.row("Film thickness ratio Lambda", num(results.lambda_, "%.2f"))
        if transient:
            key.row("Time of the step shown", num(results.time, "%.6g") + " s")
        checks = design_checks(results, p_sat, m.dissolved_gas)
        if checks.gas_release_text:
            key.row("Gas release check", checks.gas_release_text, risk_hex(checks.gas_release_risk))
        if checks.lambda_text:
            key.row("Film thickness check", checks.lambda_text, risk_hex(checks.lambda_risk))
    else:
        key.row("Results", "no run results available")
    out.append(key.str())

    if grid is not None:
        grid_results = compute_key_results(grid, cfg)
        zero = result_data.zero_position(app.angle_zero, m.feed.angle_deg, grid_results)
        start = angle_axis_start(app.angle_zero)
        x_label = angle_axis_label(app.angle_zero)
        pu = result_data.unit_of(unit_map, result_data.kUnitPressure, UnitFamily.Pressure)
        hu = result_data.unit_of(unit_map, result_data.kUnitFilm, UnitFamily.SmallLength)
        aspect = m.bearing_length / (math.pi * m.bearing_diameter) if m.bearing_diameter > 0.0 else 0.3
        p = grid.field("p")
        if p is not None:
            out.append("<h2>Film pressure, unwrapped (to scale, pi D : L)</h2>"
                       + svg_map(grid, p, zero, start, aspect, pu, x_label))
        # Cavitated region by model (plan 0.5): void fraction 1 - theta for the pressure
        # plateau, free-gas volume fraction for gas transport; never a gas field for FBNS.
        cavity = result_data.cavity_view(cfg)
        cavity_values = result_data.cavity_fraction(grid, cfg)
        if len(cavity_values):
            fraction = UnitOption("-", 1.0)
            out.append(f"<h2>{esc(cavity.label)}, unwrapped</h2>"
                       + svg_map(grid, cavity_values, zero, start, aspect, fraction, x_label))
            if result_form(cfg) == ResultForm.Fbns:
                out.append('<p class="muted">Pressure-plateau model: in the cavity only the liquid (fraction theta) '
                           "carries shear; the bubble carries none and gas is not tracked.</p>")
        profile = result_data.make_profile(grid, cfg, zero, start, 0.5)
        accent = hex_colour(theme.ACCENT)
        out.append("<h2>Mid-plane pressure</h2>"
                   + svg_profile(profile.angle, [Series(result_data.scaled(profile.p, pu), accent, "pressure")],
                                 start, x_label, f"Pressure [{pu.label}]"))
        out.append("<h2>Mid-plane film thickness</h2>"
                   + svg_profile(profile.angle, [Series(result_data.scaled(profile.h, hu), accent, "film")],
                                 start, x_label, f"Film thickness [{hu.label}]"))

    # Notes
    out.append('<div class="note">')
    if fluid and (contains_word(fluid.source, "synthetic") or contains_word(fluid.note, "example")
                  or contains_word(fluid.note, "not for design")):
        out.append(f'<p style="color:{hex_colour(theme.RISK_HIGH)}"><b>Synthetic fluid data:</b> the pair '
                   f"{esc(fluid.name or fluid.id)}"
                   " is an example, not measured data. Do not use these results for design.</p>")
    current_case = bool(app.case_path) and case_file is not None and case_file == Path(app.case_path)
    if current_case and app.hidden_keys:
        out.append(f"<p>The case file sets {len(app.hidden_keys)}"
                   " settings that the GUI does not show; they were used as written in the file.</p>")
    out.append("<p>Estimates come from the onset chart of a tester bearing and are indicative; the run gives the "
               "direct check (film p_min against p_sat). Contact and wear are not modelled.</p></div></body></html>")

    try:
        html.write_bytes("".join(out).encode("utf-8"))
    except OSError:
        app.set_status(f"Report not written: cannot write {html}")
        return False
    app.set_status(f"Saved case report {html}")
    return True
