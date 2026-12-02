"""Tests of results.py, key_results.py, result_data.py and exports.py.

Small synthetic VTK files cover the reader and its error messages. The last
test runs the C++ GUI (`pancake_gui.exe --open <case> --run`) on
examples/example_steady.txt and checks that the Python reader gives the same
key results as its gui_key_results.json; it skips when the C++ GUI or the
solver is missing.
"""

from __future__ import annotations

import json
import math
import shutil
import struct
import subprocess
import sys
import zlib
from pathlib import Path

import numpy as np
import pytest

from pancake_gui.exports import write_csv_columns, write_csv_rows, write_png_rgba
from pancake_gui.key_results import (KeyResults, ResultForm, Risk, compute_key_results, design_checks,
                                     field_view_values, percent_difference, result_fields, result_form)
from pancake_gui.results import ResultGrid, ResultsLoader, StepInfo, parse_pvd, parse_step_grid
from pancake_gui.solver_config import SimulationConfig, SolverNotFound, find_solver

REPO = Path(__file__).resolve().parents[2]


# ---------------------------------------------------------------------------
# Synthetic VTK output in the solver's layout
# ---------------------------------------------------------------------------

def write_vts(path: Path, i0: int, i1: int, ny: int, arrays: dict[str, np.ndarray]) -> None:
    """One serial piece; `arrays` hold cell values (n_cells, or n_cells x 3 for vectors)."""
    lines = ['<?xml version="1.0"?>',
             '<VTKFile type="StructuredGrid" version="0.1" byte_order="LittleEndian">',
             f'  <StructuredGrid WholeExtent="{i0} {i1} 0 {ny} 0 0">',
             f'    <Piece Extent="{i0} {i1} 0 {ny} 0 0">',
             '      <Points>',
             '        <DataArray type="Float32" Name="Points" NumberOfComponents="3" format="ascii">',
             " ".join("0" for _ in range((i1 - i0 + 1) * (ny + 1) * 3)),
             '        </DataArray>', '      </Points>', '      <CellData>']
    for name, values in arrays.items():
        components = ' NumberOfComponents="3"' if values.ndim == 2 else ""
        lines.append(f'        <DataArray type="Float64" Name="{name}"{components} format="ascii">')
        lines.append(" ".join(repr(float(v)) for v in values.ravel()))
        lines.append("        </DataArray>")
    lines += ['      </CellData>', '    </Piece>', '  </StructuredGrid>', '</VTKFile>']
    path.write_text("\n".join(lines), encoding="utf-8")


def make_case(folder: Path, nx: int = 8, ny: int = 4, pieces: int = 2, prefix: str = "solution",
              steps: tuple[int, ...] = (0, 5), write_pvd: bool = True) -> dict[str, np.ndarray]:
    """Writes a multi-piece result; returns the global fields (row-major j * nx + i) of the last step."""
    folder.mkdir(parents=True, exist_ok=True)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny))  # shape (ny, nx)
    theta = (i + 0.5) * 2 * math.pi / nx
    fields = {
        "theta_rad": theta.ravel(),
        "z_m": ((j + 0.5) * 0.02 / ny).ravel(),
        "h": (2e-5 * (1 + 0.6 * np.cos(theta))).ravel(),
        "p": (1e5 + 1e6 * np.sin(theta) * (j + 1)).ravel(),
        "film_content": np.where(np.sin(theta) < 0, 0.5, 1.0).ravel(),
        "friction_torque": np.full(nx * ny, 0.25),
        "F": np.tile([3.0, 4.0, 0.0], (nx * ny, 1)),
        "Fv": np.tile([0.03, 0.04, 0.0], (nx * ny, 1)),
        "xB": np.tile([0.0, -1e-5, 0.0], (nx * ny, 1)),
        "Fext": np.tile([0.0, 2000.0, 0.0], (nx * ny, 1)),
    }
    bounds = np.linspace(0, nx, pieces + 1).astype(int)
    datasets = []
    for step in steps:
        piece_tags = []
        for rank in range(pieces):
            i0, i1 = bounds[rank], bounds[rank + 1]
            local = {k: (v.reshape(ny, nx, -1)[:, i0:i1].reshape((i1 - i0) * ny, -1).squeeze(-1)
                         if v.ndim == 1 else v.reshape(ny, nx, 3)[:, i0:i1].reshape(-1, 3))
                     for k, v in fields.items()}
            source = f"processor{rank}/{prefix}_{step}_{rank}.vts"
            (folder / f"processor{rank}").mkdir(exist_ok=True)
            write_vts(folder / source, i0, i1, ny, local)
            piece_tags.append(f'    <Piece Extent="{i0} {i1} 0 {ny} 0 0" Source="{source}"/>')
        (folder / f"{prefix}_{step}.pvts").write_text(
            '<?xml version="1.0"?>\n<VTKFile type="PStructuredGrid" version="0.1">\n'
            f'  <PStructuredGrid WholeExtent="0 {nx} 0 {ny} 0 0" GhostLevel="0">\n'
            + "\n".join(piece_tags) + "\n  </PStructuredGrid>\n</VTKFile>\n", encoding="utf-8")
        datasets.append(f'    <DataSet timestep="{step * 0.1}" group="" part="0" file="{prefix}_{step}.pvts"/>')
    if write_pvd:
        (folder / "results.pvd").write_text(
            '<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n  <Collection>\n'
            + "\n".join(datasets) + "\n  </Collection>\n</VTKFile>\n", encoding="utf-8")
    return fields


def config(text: str = "") -> SimulationConfig:
    base = "c = 2e-05\nomega = 314.15926535897933\nrho = 850\nexternal_load_x = 0\nexternal_load_y = 2000\n" \
           "roughness_rq_shaft = 0\nroughness_rq_bush = 0\ncavitation_model = FBNS\nfilename_prefix = solution\n"
    cfg = SimulationConfig(base)
    for key, value in SimulationConfig(text).key_values().items():
        cfg.set(key, value)
    return cfg


# ---------------------------------------------------------------------------
# results.py
# ---------------------------------------------------------------------------

def test_parse_pvd_and_multi_piece_grid(tmp_path):
    fields = make_case(tmp_path)
    steps, error = parse_pvd(tmp_path, "solution")
    assert error == ""
    assert [(s.step, s.time) for s in steps] == [(0, 0.0), (5, 0.5)]
    grid, error = parse_step_grid(steps[-1])
    assert error == "" and grid is not None
    assert (grid.nx, grid.ny, grid.step, grid.time) == (8, 4, 5, 0.5)
    np.testing.assert_array_equal(grid.field("p"), fields["p"])
    np.testing.assert_array_equal(grid.field("F.y"), fields["F"][:, 1])
    np.testing.assert_allclose(grid.theta_deg, (np.arange(8) + 0.5) * 45.0)
    np.testing.assert_allclose(grid.z_m, (np.arange(4) + 0.5) * 0.005)
    assert grid.field("missing") is None


def test_parse_pvd_falls_back_to_pvts_files(tmp_path):
    make_case(tmp_path, steps=(10, 2), write_pvd=False)
    steps, error = parse_pvd(tmp_path, "solution")
    assert error == ""
    assert [(s.step, s.time) for s in steps] == [(2, 2.0), (10, 10.0)]
    steps, error = parse_pvd(tmp_path / "nothing", "solution")
    assert steps == [] and error.startswith("Cannot list")


def test_reader_errors_are_messages(tmp_path):
    make_case(tmp_path, steps=(0,))
    info = StepInfo(step=0, pvts=tmp_path / "solution_0.pvts")
    piece = tmp_path / "processor1" / "solution_0_1.vts"
    good = piece.read_text()

    piece.write_text(good.replace("0.25", "abc", 1))
    assert parse_step_grid(info) == (None, "solution_0_1.vts: non-numeric data in 'friction_torque'")
    piece.write_text(good.replace('Name="h" format="ascii">\n', 'Name="h" format="ascii">\n1 2 '))
    grid, error = parse_step_grid(info)
    assert grid is None and error == "solution_0_1.vts: 'h' has 18 values, expected 16"
    piece.write_text(good.replace('<Piece Extent="4 8', '<Piece Extent="6 10'))
    assert parse_step_grid(info)[1] == "solution_0_1.vts: piece extent outside whole extent"
    piece.write_text(good[: len(good) // 2])
    assert "malformed XML" in parse_step_grid(info)[1]
    piece.unlink()
    assert parse_step_grid(info)[1].startswith("Cannot open")
    assert parse_step_grid(StepInfo(pvts=tmp_path / "none.pvts"))[1].startswith("Cannot open")


def test_results_loader(tmp_path):
    make_case(tmp_path)
    loader = ResultsLoader()
    loader.scan(tmp_path, "solution")
    loader.join()
    assert not loader.busy() and loader.revision() == 1 and len(loader.steps()) == 2
    loader.load_step(loader.steps()[0])
    loader.join()
    assert loader.grid().step == 0 and loader.error() == "" and loader.revision() == 2


# ---------------------------------------------------------------------------
# key_results.py
# ---------------------------------------------------------------------------

def test_key_results_of_synthetic_grid(tmp_path):
    fields = make_case(tmp_path)
    grid, _ = parse_step_grid(parse_pvd(tmp_path, "solution")[0][-1])
    r = compute_key_results(grid, config("roughness_rq_shaft = 3e-7\nroughness_rq_bush = 4e-7\n"))
    assert r.h_min == pytest.approx(fields["h"].min())
    assert r.p_max == fields["p"].max() and r.p_min == fields["p"].min()
    assert r.cavitated_fraction == 0.5
    assert r.friction_torque == 0.25 and r.friction_power == pytest.approx(0.25 * 314.15926535897933)
    assert r.film_force == 5.0 and r.shear_share == pytest.approx(0.01)
    assert r.eccentricity_ratio == pytest.approx(0.5)
    # Journal displaced +y (bearing -y), load on the journal -y: 180 deg apart.
    assert r.attitude_deg == pytest.approx(180.0)
    assert r.lambda_ == pytest.approx(r.h_min / 5e-7)
    assert r.h_max_theta_deg == 22.5 and r.h_min_theta_deg == 157.5
    assert math.isnan(r.t_max) and r.step == 5


def test_design_checks_and_percent_difference():
    checks = design_checks(KeyResults(lambda_=2.0, p_min=0.5e5, cavitated_fraction=0.3), 1.0e5, False)
    assert checks.lambda_risk == Risk.High
    assert checks.lambda_text == "Mixed lubrication likely (Lambda = 2.0). Contact is not modelled."
    assert checks.gas_release_risk == Risk.High
    assert checks.gas_release_text == "Gas release in the film: film p_min 0.50 bar, p_sat 1.00 bar."
    on = design_checks(KeyResults(lambda_=6.0, p_min=1.0e5, cavitated_fraction=0.0), 1.0e5, True)
    assert on.lambda_risk == Risk.Low and on.gas_release_risk == Risk.Low
    assert design_checks(KeyResults(), 0.0, True).gas_release_risk == Risk.None_
    assert percent_difference(2.0, 3.0) == 50.0
    assert math.isnan(percent_difference(0.0, 1.0))


def test_field_views_by_model(tmp_path):
    make_case(tmp_path)
    grid, _ = parse_step_grid(parse_pvd(tmp_path, "solution")[0][-1])
    grid.fields["alpha_gas"] = np.zeros(grid.nx * grid.ny)
    fbns = config()
    assert result_form(fbns) == ResultForm.Fbns
    assert [v.id for v in result_fields(fbns, grid)] == ["p", "h", "void", "effective_density"]
    void = next(v for v in result_fields(fbns, grid) if v.id == "void")
    np.testing.assert_array_equal(field_view_values(void, grid, fbns), 1.0 - grid.field("film_content"))
    density = next(v for v in result_fields(fbns, grid) if v.id == "effective_density")
    np.testing.assert_array_equal(field_view_values(density, grid, fbns), grid.field("film_content") * 850.0)
    alpha = result_fields(config("cavitation_model = COUPLED\n"), grid)[2]
    assert alpha.id == "alpha_gas"
    assert field_view_values(alpha, grid, fbns).size == 0  # FBNS never shows gas fields


# ---------------------------------------------------------------------------
# result_data.py (needs units.py and angle_reference.py from the other ports)
# ---------------------------------------------------------------------------

def test_result_data_helpers(tmp_path):
    result_data = pytest.importorskip("pancake_gui.result_data")
    make_case(tmp_path)
    grid, _ = parse_step_grid(parse_pvd(tmp_path, "solution")[0][-1])
    cfg = config()
    order = result_data.angle_order(grid, 90.0, 0.0)
    assert order.angles == sorted(order.angles) and order.columns[0] == 2 and order.cell_deg == 45.0
    profile = result_data.make_profile(grid, cfg, 0.0, 0.0, 0.5)
    assert len(profile.p) == 8 and profile.p[0] == grid.field("p")[2 * 8]
    assert profile.cavity[-1] == 0.5 and profile.t == []
    assert result_data.cavity_column(cfg) == "void_fraction"

    csv = tmp_path / "motion.csv"
    csv.write_text("time, x ,flag\r\n0,1,true\r\n0.1,2,3\r\n0.2\r\n", encoding="utf-8")
    ok, table, error = result_data.read_csv(csv)
    assert ok and error == "" and table.headers == ["time", "x", "flag"] and table.rows() == 2
    assert table.column("x") == [1.0, 2.0] and math.isnan(table.column("flag")[0])


# ---------------------------------------------------------------------------
# exports.py
# ---------------------------------------------------------------------------

def test_csv_exports(tmp_path):
    ok, error = write_csv_columns(tmp_path / "a.csv", ["x", "y"], [[1.0, 2.0, 1.0 / 3.0], [5.0]])
    assert ok and error == ""
    assert (tmp_path / "a.csv").read_text() == "x,y\n1,5\n2,\n0.333333333333,\n"
    ok, _ = write_csv_rows(tmp_path / "b.csv", ["name", "value"], [["a,b", 'say "hi"'], ["c", "1"]])
    assert ok and (tmp_path / "b.csv").read_text() == 'name,value\n"a,b","say ""hi"""\nc,1\n'
    ok, error = write_csv_rows(tmp_path / "missing" / "c.csv", ["x"], [])
    assert not ok and error.startswith("Cannot write")


def test_png_export_round_trip(tmp_path):
    pixels = np.arange(3 * 2 * 4, dtype=np.uint8).reshape(2, 3, 4)
    ok, error = write_png_rgba(tmp_path / "p.png", 3, 2, pixels)
    assert ok, error
    data = (tmp_path / "p.png").read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    width, height, depth, colour = struct.unpack(">IIBB", data[16:26])
    assert (width, height, depth, colour) == (3, 2, 8, 6)
    idat_length = struct.unpack(">I", data[33:37])[0]
    raw = zlib.decompress(data[41:41 + idat_length])
    rows = [raw[r * 13 + 1:(r + 1) * 13] for r in range(2)]
    assert b"".join(rows) == pixels.tobytes()
    assert not write_png_rgba(tmp_path / "q.png", 4, 2, pixels)[0]


# ---------------------------------------------------------------------------
# Same key results as the C++ GUI on a real run
# ---------------------------------------------------------------------------

def test_key_results_match_cpp_gui(tmp_path):
    try:
        solver = find_solver()
    except SolverNotFound:
        pytest.skip("pancake solver not found")
    cpp_gui = solver.parent / "pancake_gui.exe"
    if sys.platform != "win32" or not cpp_gui.is_file():
        pytest.skip("C++ GUI (pancake_gui.exe) not found next to the solver")
    (tmp_path / "cases").mkdir()
    shutil.copytree(REPO / "fluids" / "example_vg68_rx", tmp_path / "fluids" / "example_vg68_rx")
    case = tmp_path / "cases" / "example_steady.txt"
    shutil.copy(REPO / "examples" / "example_steady.txt", case)

    subprocess.run([str(cpp_gui), "--open", str(case), "--run"], cwd=cpp_gui.parent, timeout=900, check=True)
    output_dir = case.parent / "example_steady_results"
    reference = json.loads((output_dir / "gui_key_results.json").read_text())
    assert reference["results_ready"]

    cfg = SimulationConfig.load(case, solver)  # the case as the C++ GUI wrote and ran it
    folder = output_dir / "flat"
    steps, error = parse_pvd(folder, cfg.get("filename_prefix") or "solution")
    grid, error = parse_step_grid(steps[-1])
    assert grid is not None, error
    r = compute_key_results(grid, cfg)
    for key, value in [("h_min_m", r.h_min), ("eccentricity_ratio", r.eccentricity_ratio),
                       ("attitude_deg", r.attitude_deg), ("friction_torque_Nm", r.friction_torque),
                       ("friction_power_W", r.friction_power), ("p_max_Pa", r.p_max), ("p_min_Pa", r.p_min),
                       ("cavitated_fraction", r.cavitated_fraction), ("shear_share", r.shear_share),
                       ("lambda", r.lambda_)]:
        expected = reference[key]
        if expected is None:
            assert math.isnan(value), key
        else:
            assert value == pytest.approx(expected, rel=1e-9), key  # JSON keeps 10 digits


# ---------------------------------------------------------------------------
# case_report.py
# ---------------------------------------------------------------------------

def test_case_report_html(tmp_path):
    case_report = pytest.importorskip("pancake_gui.case_report")
    from types import SimpleNamespace

    from pancake_gui.angle_reference import AngleZero
    from pancake_gui.case_model import CaseModel

    make_case(tmp_path / "out")
    steps, _ = parse_pvd(tmp_path / "out", "solution")
    grid, _ = parse_step_grid(steps[-1])
    status = []
    app = SimpleNamespace(
        records=[], shown_record=-1, case=CaseModel(), config=config(), case_path=tmp_path / "case.txt",
        command_line_for=lambda path, cores: f'"pancake.exe" -c "{path}"', pair=lambda: None,
        steps=steps, selected_step=-1, grid=grid, angle_zero=AngleZero.MaxFilm, hidden_keys=["x"],
        units=lambda: {}, set_status=status.append)
    html = tmp_path / "report.html"
    assert case_report.export_case_report(app, html)
    text = html.read_text(encoding="utf-8")
    assert text.startswith("<!DOCTYPE html>") and text.endswith("</body></html>")
    for heading in ("Geometry", "Fluid", "Operating conditions", "Model and mesh", "Estimates (before the run)",
                    "Key results", "Film pressure, unwrapped (to scale, pi D : L)", "Void fraction 1 - theta, unwrapped",
                    "Mid-plane pressure", "Mid-plane film thickness"):
        assert f"<h2>{heading}</h2>" in text, heading
    assert "<th>Cavitated area (void fraction &gt; 0)</th><td>50.0 %</td>" in text
    assert "The case file sets 1 settings that the GUI does not show" in text
    assert status == [f"Saved case report {html}"]
    assert not case_report.export_case_report(app, tmp_path / "missing" / "r.html")
