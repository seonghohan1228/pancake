"""GUI case model: fluid tables, config mappings, text-preserving save,
estimates and angle references (port of tests/test_gui_case_model.cpp).

Test 1 - Fluid pair: the FW68D table gives the deck-run state (compressor:
  saturated content and viscosity at 24.5 bar, 70 degC; tester: p_sat at 27.4 %).
Test 2 - A new compressor case maps to the deck B0 config's physics keys.
Test 3 - Round trip (acceptance test 1): every deck config opens and saves
  back equal in every solver key, with untouched lines byte-identical.
Test 4 - An edit changes only the keys it owns.
Test 5 - Estimates: Sommerfeld number and saturation pressure of the deck.
Test 6 - Angle references.
Test 7 - New case defaults (1 core) and the case -> config -> case mapping.

Tests that need pancake(.exe) skip when find_solver() fails. Extra Python-only
checks: the shipped examples/*.txt save back byte-identical, and the inlet
lines written by the GUI equal the solver's own writer.
"""

from __future__ import annotations

import copy
from pathlib import Path

import pytest

from pancake_gui import estimates as estimates_module
from pancake_gui.angle_reference import AngleZero, angle_axis_start, angle_zero_position, display_angle
from pancake_gui.case_model import (AnalysisType, CaseModel, FeedType, GasModel, LoadTableBody, MeshLevel,
                                    case_meta, config_key_values, from_config, new_case_template,
                                    read_gui_meta, to_config, unsupported_reason, uses_coupled)
from pancake_gui.case_status import Light, Node, StatusInputs, compute_status
from pancake_gui.config_text_patch import new_config_text, patch_config_text
from pancake_gui.estimates import (OnsetVerdict, compute_estimates, estimate_run_time, onset_verdict,
                                   set_machine_cores)
from pancake_gui.fluid_library import FluidLibrary, FluidPair, load_fluid_pair, read_solution_rows
from pancake_gui.solver_config import SimulationConfig, SolverNotFound, find_solver

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "tests" / "data" / "lge"
EXAMPLE_PAIR = REPO / "fluids" / "example_vg68_rx"

# Deck compressor B0 mean state (parameters.json of the campaign).
SHELL_PRESSURE = 2451662.5
SHELL_TEMPERATURE = 343.15
DECK_CONTENT = 0.22535420248737287
DECK_VISCOSITY = 0.0050849678203342035


def close(a: float, b: float, rel: float) -> bool:
    return abs(a - b) <= rel * max(abs(a), abs(b))


def read_text(path: Path) -> str:
    """File text with its line endings unchanged."""
    with open(path, encoding="utf-8", newline="") as file:
        return file.read()


def lines_of(text: str) -> list[str]:
    """Lines as std::getline gives them (a '\\r' before '\\n' stays)."""
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


@pytest.fixture(scope="module")
def solver() -> Path:
    try:
        return find_solver()
    except SolverNotFound:
        pytest.skip("pancake executable not found")


@pytest.fixture(scope="module")
def fw68d() -> FluidPair:
    pair, error = load_fluid_pair(DATA / "fw68d_pair")
    assert pair is not None, "FW68D test pair loads: " + error
    return pair


@pytest.fixture(scope="module")
def example_pair() -> FluidPair:
    pair, error = load_fluid_pair(EXAMPLE_PAIR)
    assert pair is not None, "shipped example pair loads: " + error
    return pair


def load_text(text: str, solver: Path, folder: Path, name: str = "case.txt") -> SimulationConfig:
    """SimulationConfig of a config text (as C++ load_from_text), via a file in `folder`."""
    path = folder / name
    with open(path, "w", encoding="utf-8", newline="") as file:
        file.write(text)
    return SimulationConfig.load(path, solver)


def compressor_case() -> CaseModel:
    m = CaseModel()
    m.bearing_diameter = 0.021
    m.bearing_length = 0.020
    m.radial_clearance = 30e-6
    m.feed.type = FeedType.Hole
    m.feed.angle_deg = 90.0
    m.feed.hole_diameter = 2.7e-3
    m.feed.supply_overpressure = 0.3e5
    m.speed = 2.0 * 3.14159265358979323846 * 130.0
    m.load = 3450.192492003545
    m.load_direction_deg = 270.0  # on the shaft, downward (bearing load +y in the solver)
    m.ambient_pressure = SHELL_PRESSURE
    m.ambient_temperature = SHELL_TEMPERATURE
    m.fluid_pair = "fw68d_pair"
    m.saturated = True
    m.dissolved_gas = True
    m.mesh_level = MeshLevel.Fine
    return m


def first_inlet(cfg: SimulationConfig) -> list[str]:
    for entry in cfg.entries:
        if entry.key in ("inlet_circular", "inlet_groove"):
            return [entry.key] + entry.value.split()
    return []


# Test 1 -----------------------------------------------------------------------

def test_fluid_pair(fw68d, example_pair):
    pair = fw68d
    c = pair.saturated_content(SHELL_PRESSURE, SHELL_TEMPERATURE)
    assert close(c.value, DECK_CONTENT, 1e-9) and c.in_range, \
        "saturated content at 24.5 bar, 70 degC equals the deck value 0.225354"
    mu = pair.dynamic_viscosity(DECK_CONTENT, SHELL_TEMPERATURE)
    assert close(mu.value, DECK_VISCOSITY, 1e-9) and mu.in_range, \
        "viscosity at the deck state equals the driver value 5.085 mPa s"
    p_sat = pair.saturation_pressure(DECK_CONTENT, SHELL_TEMPERATURE)
    assert close(p_sat.value, SHELL_PRESSURE, 1e-6), "p_sat inverts c_sat at the deck state"
    out = pair.saturated_content(4.5e6, SHELL_TEMPERATURE)
    assert not out.in_range, "a pressure above the table is flagged out of range"
    # The shipped synthetic example loads with the solver's loader and is usable
    # at a compressor-like state (20 bar, 70 degC).
    example_c = example_pair.saturated_content(20e5, 343.15)
    assert example_c.in_range and 0.05 < example_c.value < 0.5, \
        "example pair: saturated content at 20 bar, 70 degC is inside the table"
    assert "NOT FOR DESIGN" in example_pair.note, "example pair is labelled"

    hot = pair.saturation_pressure(0.3, 473.15)
    assert not hot.in_range, "200 degC is above the table and flagged out of range"
    rich = pair.saturation_pressure(0.95, 293.15)
    assert rich.in_range, "95 wt % at 20 degC lies inside the FW68D table"


# Test 2 -----------------------------------------------------------------------

def test_new_compressor_case_matches_deck(solver, fw68d, tmp_path):
    pair = fw68d
    m = compressor_case()
    cfg = to_config(m, pair, new_case_template(solver))
    deck = SimulationConfig.load(DATA / "configs" / "compressor_gcvc_steady.txt", solver)
    f, d = cfg.get_float, deck.get_float
    assert f("R") == d("R") and f("L") == d("L") and f("c") == d("c"), "geometry keys"
    assert close(f("omega"), d("omega"), 1e-12), "speed"
    assert close(f("mu"), d("mu"), 1e-9) and close(f("rho"), d("rho"), 1e-12), "mu and rho"
    assert f("p_cav") == d("p_cav"), "oil vapour pressure"
    assert close(f("dissolved_gas_initial"), d("dissolved_gas_initial"), 1e-9), "content"
    assert f("bc_z_south_val") == d("bc_z_south_val") and f("bc_z_north_val") == d("bc_z_north_val"), \
        "end pressures"
    assert (cfg.get("cavitation_model") == "FBNS" and cfg.get("cavitation_threshold") == "LOCAL_PSAT"
            and cfg.get("fluid_property_model") == "SINGLE_PHASE"), "GC+VC plateau model form"
    assert cfg.get("dissolved_gas_species") == "PROPANE", "FBNS keeps the propane label of the deck runs"
    assert cfg.get("liquid_viscosity_model") == "CONSTANT" and cfg.get("density_model") == "CONSTANT", \
        "isothermal properties fixed at the ambient state"
    inlets = cfg.get_all("inlet_circular") + cfg.get_all("inlet_groove")
    inlet = first_inlet(cfg)
    assert (len(inlets) == 1 and inlet[0] == "inlet_circular" and float(inlet[1]) == 90.0
            and close(float(inlet[3]), 1.35e-3, 1e-12) and close(float(inlet[2]), 0.01, 1e-12)
            and float(inlet[4]) == 2481662.5 and float(inlet[5]) == SHELL_TEMPERATURE), \
        "feed hole matches the deck inlet line"
    assert cfg.get_int("n_theta_global") == 720 and cfg.get_int("n_z_global") == 192, \
        "fine mesh is the deck grid"
    assert (cfg.get("motion_model") == "STEADY_EQUILIBRIUM"
            and close(f("external_load_y"), 3450.192492003545, 1e-12)
            and abs(f("external_load_x")) < 1e-9), "steady load balance with the load along +y"
    errors = cfg.check(solver, tmp_path).errors
    assert not errors, "the new compressor case validates: " + (errors[0] if errors else "")


# Test 3 -----------------------------------------------------------------------

@pytest.mark.parametrize("config", sorted((DATA / "configs").glob("*.txt")), ids=lambda p: p.name)
def test_round_trip_of_deck_configs(solver, fw68d, tmp_path, config):
    name = config.name
    text = read_text(config)
    cfg = SimulationConfig.load(config, solver)  # raises with the parse error if it does not parse
    meta = read_gui_meta(text)
    read = from_config(cfg, meta, fw68d, solver)
    updated = to_config(read.model, fw68d, cfg, read.model)
    saved = patch_config_text(text, cfg, updated, case_meta(read.model))
    reloaded = load_text(saved, solver, tmp_path, name)
    before = config_key_values(cfg.to_config_text())
    after = config_key_values(reloaded.to_config_text())
    differing = [key for key, value in before.items() if after.get(key) != value]
    assert not differing, f"{name}: every solver key equal after open and save; changed: {differing}"
    # Untouched lines stay byte-identical (CRLF and afml-r6 paths included).
    original_lines = lines_of(text)
    saved_lines = lines_of(saved)
    assert (len(saved_lines) >= len(original_lines)
            and saved_lines[:len(original_lines)] == original_lines), \
        f"{name}: original lines kept byte-identical, GUI lines appended"


# Test 4 -----------------------------------------------------------------------

def test_edit_changes_only_its_keys(solver, fw68d):
    pair = fw68d
    path = DATA / "configs" / "compressor_gcvc_steady.txt"
    text = read_text(path)
    cfg = SimulationConfig.load(path, solver)
    read = from_config(cfg, read_gui_meta(text), pair, solver)
    edited = copy.deepcopy(read.model)
    edited.speed *= 0.5
    updated = to_config(edited, pair, cfg, read.model)
    before = config_key_values(cfg.to_config_text())
    after = config_key_values(updated.to_config_text())
    changed = [key for key, value in after.items() if before[key] != value]
    assert changed == ["omega"], "changing the speed of a steady case rewrites only omega"

    gas_off = copy.deepcopy(read.model)
    gas_off.dissolved_gas = False
    vc = to_config(gas_off, pair, cfg, read.model)
    deck_vc = SimulationConfig.load(DATA / "configs" / "compressor_vc_steady.txt", solver)
    assert (vc.get("cavitation_threshold") == "SCALAR_PCAV"
            and vc.get_float("p_cav") == deck_vc.get_float("p_cav")
            and vc.get_float("dissolved_gas_initial") == deck_vc.get_float("dissolved_gas_initial")), \
        "dissolved gas off gives the deck VC-only form (SCALAR_PCAV, content kept)"


# Test 5 -----------------------------------------------------------------------

def test_estimates(fw68d):
    pair = fw68d
    # Tester, 500 rpm, 2,610 N, c = 0.274 at the P5g film temperature.
    tester = CaseModel()
    tester.bearing_diameter = 0.043
    tester.bearing_length = 0.040
    tester.radial_clearance = 42.5e-6
    tester.speed = 52.35987755982988
    tester.load = 2610.276612252356
    tester.ambient_pressure = 1657756.124499086
    tester.ambient_temperature = 297.5390033315531
    tester.saturated = False
    tester.content = 0.274
    e = compute_estimates(tester, pair)
    assert 0.0150 < e.sommerfeld < 0.0165, "tester S rounds to the deck's 0.016"
    assert close(e.saturation_pressure, 9.653e5, 2e-3), "tester p_sat ~ 9.65 bar at 27.4 wt %"
    assert e.verdict == OnsetVerdict.Expected, "tester 2,610 N: gas release expected (deck p43)"

    compressor = compute_estimates(compressor_case(), pair)
    assert abs(compressor.pressure_margin) < 1.0, "saturated feed has zero pressure margin"
    assert compressor.verdict == OnsetVerdict.Expected, \
        "compressor example (zero margin, S below the chart): gas release expected"

    assert onset_verdict(2.0, 1.0) == OnsetVerdict.NotExpected, "margin above curve: not expected"
    assert onset_verdict(1.1, 1.0) == OnsetVerdict.Borderline, "within 20 %: borderline"
    assert close(estimates_module.tester_onset_curve().phi(0.2), 1.2137, 1e-9), "curve node value"


# Test 6 -----------------------------------------------------------------------

def test_angle_references():
    # Compressor-like view: feed at 90 deg, h_min at 109.6 + 180 deg.
    feed, hmax, hmin = 90.0, 109.6, 289.6
    zero_feed = angle_zero_position(AngleZero.Feed, feed, hmax, hmin)
    assert display_angle(feed, zero_feed, angle_axis_start(AngleZero.Feed)) == 0.0, \
        "feed reference puts the feed at 0"
    assert close(display_angle(hmin, zero_feed, -240.0), -160.4, 1e-9), \
        "h_min line at theta_in = -160.4 deg in the deck window [-240, 120)"
    zero_hmax = angle_zero_position(AngleZero.MaxFilm, feed, hmax, hmin)
    assert close(display_angle(hmin, zero_hmax, 0.0), 180.0, 1e-9), \
        "h_min is at theta = 180 from the maximum film"
    assert close(display_angle(10.0, 0.0, 0.0, -1.0), 350.0, 1e-9), \
        "reverse rotation flips the positive direction"


# Test 7 -----------------------------------------------------------------------

def test_new_case_defaults_and_mapping(solver, fw68d, example_pair, tmp_path):
    defaults = CaseModel()
    assert defaults.cores == 1, "a new case uses 1 core"
    pair = fw68d
    m = compressor_case()
    m.thermal = True
    m.tilt_angle = 1e-4
    m.tilt_direction_deg = 30.0
    m.analysis = AnalysisType.Transient
    m.load_table.file = DATA / "os_load_130hz.csv"
    m.load_table.frequency_hz = 130.0
    m.load_table.applies_to = LoadTableBody.Shaft
    m.moving_mass = 0.686
    m.revolutions = 2.0
    m.steps_per_revolution = 1440
    cfg = to_config(m, pair, new_case_template(solver))
    back = from_config(cfg, case_meta(m), pair, solver)
    r = back.model
    assert close(r.bearing_diameter, m.bearing_diameter, 1e-12) and r.feed == m.feed, \
        "geometry and feed read back"
    assert close(r.tilt_angle, m.tilt_angle, 1e-9) and close(r.tilt_direction_deg, 30.0, 1e-9), \
        "tilt reads back"
    assert (r.analysis == AnalysisType.Transient and r.load_table == m.load_table
            and r.moving_mass == 0.686 and close(r.revolutions, 2.0, 1e-9)
            and r.steps_per_revolution == 1440), "transient inputs read back"
    assert r.thermal and r.saturated and r.dissolved_gas and r.mesh_level == MeshLevel.Fine, \
        "model choices read back"
    assert close(cfg.get_float("dt"), 1.0 / 130.0 / 1440.0, 1e-12), "1440 steps per revolution at 130 Hz"
    assert cfg.get("load_table_applies_to") == "SHAFT", "the load-table body is written to the case"
    # Thermal transient (rev. 3): simplified thermal model, FBNS, validates.
    assert unsupported_reason(m, pair) == "", "thermal transient is supported"
    assert (cfg.get("cross_film_thermal_model") == "POLYNOMIAL"
            and cfg.get("bush_thermal_model") == "CONDUCTION_2D"
            and cfg.get("cavitation_model") == "FBNS"), \
        "thermal transient uses the simplified thermal model with FBNS"
    errors = cfg.check(solver, tmp_path).errors
    assert not errors, "thermal transient validates: " + (errors[0] if errors else "")
    assert cfg.get("cavitated_film_model") == "STRIATED", \
        "every FBNS case uses the STRIATED cavity shear (plan R3)"

    # Supported thermal forms validate: gas-free FBNS (O-runs) and COUPLED (X-runs).
    for gas in (False, True):
        steady = compressor_case()
        steady.thermal = True
        steady.dissolved_gas = gas
        assert uses_coupled(steady, pair), "thermal with refrigerant in the oil runs COUPLED"
        thermal_cfg = to_config(steady, pair, new_case_template(solver))
        e2 = thermal_cfg.check(solver, tmp_path).errors
        assert not e2, f"steady thermal case validates (gas {'on' if gas else 'off'}): " + \
            (e2[0] if e2 else "")
    # Gas transport, steady, isothermal and thermal: both validate. The FBNS
    # starting guess (coupled_fbns_initialization) is accepted by the solver
    # only with the finite-volume film energy, so it is on for thermal only.
    for thermal in (False, True):
        steady = compressor_case()
        steady.gas_model = GasModel.Transport
        steady.thermal = thermal
        coupled_cfg = to_config(steady, pair, new_case_template(solver))
        e4 = coupled_cfg.check(solver, tmp_path).errors
        assert (coupled_cfg.get("cavitation_model") == "COUPLED"
                and coupled_cfg.get_bool("coupled_fbns_initialization") == thermal), \
            f"gas transport sets the FBNS seed only with film energy (thermal {'on' if thermal else 'off'})"
        assert not e4, f"steady gas-transport case validates (thermal {'on' if thermal else 'off'}): " + \
            (e4[0] if e4 else "")
        # Switching thermal off on a loaded thermal case drops the seed too.
        if thermal:
            off = copy.deepcopy(steady)
            off.thermal = False
            edited = to_config(off, pair, coupled_cfg, steady)
            e5 = edited.check(solver, tmp_path).errors
            assert not edited.get_bool("coupled_fbns_initialization") and not e5, \
                "thermal switched off on a gas-transport case validates: " + (e5[0] if e5 else "")
    # Transient isothermal plateau case (compressor rev03 form) validates.
    transient = compressor_case()
    transient.analysis = AnalysisType.Transient
    transient.load_table.file = DATA / "os_load_130hz.csv"
    transient.load_table.frequency_hz = 130.0
    transient.moving_mass = 0.686
    transient_cfg = to_config(transient, pair, new_case_template(solver))
    e3 = transient_cfg.check(solver, tmp_path).errors
    assert not e3, "transient plateau case validates: " + (e3[0] if e3 else "")

    # A pair without a gas block runs FBNS only: gas transport is red with the reason.
    example = example_pair
    assert not example.has_gas_phase, "the shipped example pair has no gas block (plan R5)"
    transport = compressor_case()
    transport.fluid_pair = example.id
    transport.gas_model = GasModel.Transport
    assert "no gas-phase data" in unsupported_reason(transport, example), \
        "gas transport with a pair without gas data is red"
    thermal_example = copy.deepcopy(transport)
    thermal_example.gas_model = GasModel.Plateau
    thermal_example.thermal = True
    assert "gas-phase data" in unsupported_reason(thermal_example, example), \
        "steady thermal with refrigerant needs gas data: red for the example pair"
    assert pair.has_gas_phase and pair.solver_species == "R410A", \
        "the FW68D test pair names the R410A gas model"


# Test 4 (C++ numbering): a pair created from a CSV (the dialog's Import CSV +
# Save path) loads with the solver's loader and gives a case that validates.

def test_pair_from_csv(solver, tmp_path):
    root = tmp_path / "pancake_gui_test_fluids"
    library = FluidLibrary(root)
    rows, error = read_solution_rows(EXAMPLE_PAIR / "solution.csv")
    assert not error, "CSV rows read: " + error
    created = FluidPair(id="imported_pair", name="Imported pair", source="test")
    error = library.save(created, rows)
    assert not error, "new pair saved and reloaded: " + error
    loaded, error = library.load("imported_pair")
    assert loaded is not None and loaded.loaded(), "new pair loads: " + error
    m = CaseModel()
    m.fluid_pair = loaded.id
    m.load = 2000.0
    m.ambient_pressure = 15e5
    cfg = to_config(m, loaded, new_case_template(solver))
    errors = cfg.check(solver, tmp_path).errors
    assert not errors, "case with the new pair validates: " + (errors[0] if errors else "")
    # Out-of-range content gives the warning (yellow), not a silent result.
    m.saturated = False
    m.content = 0.9
    e = compute_estimates(m, loaded)
    assert not e.fluid_in_range, "content above the table is flagged out of range"
    status = compute_status(StatusInputs(model=m, pair=loaded, estimates=e))
    assert status[Node.Fluid.value].light == Light.Yellow, "out-of-range turns Fluid yellow"


# Test 11: an FBNS result never shows a nonzero gas field (key_results and
# results are ported separately; the test skips until they exist).

def test_fbns_result_fields():
    key_results = pytest.importorskip("pancake_gui.key_results")
    results = pytest.importorskip("pancake_gui.results")
    np = pytest.importorskip("numpy")
    grid = results.ResultGrid()
    grid.nx = 4
    grid.ny = 1
    grid.theta_deg = np.array([45.0, 135.0, 225.0, 315.0])
    grid.z_m = np.array([0.01])
    grid.fields["p"] = np.array([2e6, 3e6, 2.4e6, 2.4e6])
    grid.fields["h"] = np.array([3e-5, 2e-5, 1e-5, 2e-5])
    grid.fields["film_content"] = np.array([1.0, 1.0, 0.4, 0.7])
    grid.fields["alpha_gas"] = np.zeros(4)                # as written by FBNS
    grid.fields["dissolved_gas"] = np.full(4, 0.2)        # constant in FBNS
    grid.fields["rho"] = np.full(4, 900.0)
    fbns = SimulationConfig("cavitation_model = FBNS\nrho = 900\n")
    void_found = False
    for view in key_results.result_fields(fbns, grid):
        assert view.id not in ("alpha_gas", "dissolved_gas", "rho", "gas_mass_transfer"), \
            f"FBNS result offers no gas field ({view.id})"
        if view.id == "void":
            void_found = True
            values = key_results.field_view_values(view, grid, fbns)
            assert len(values) == 4 and close(values[2], 0.6, 1e-12), "void fraction is 1 - theta"
    assert void_found, "FBNS result offers the void fraction"
    alpha_gas = key_results.FieldView("alpha_gas", "", "", "")
    assert len(key_results.field_view_values(alpha_gas, grid, fbns)) == 0, \
        "asking an FBNS result for alpha_gas returns nothing"
    coupled = SimulationConfig("cavitation_model = COUPLED\n")
    assert any(view.id == "alpha_gas" for view in key_results.result_fields(coupled, grid)), \
        "COUPLED result offers the free-gas fraction"


# Run-time model (plan 0.2): scaling with cells, cores and steps per revolution.

def test_run_time_model(fw68d):
    pair = fw68d
    m = compressor_case()
    m.cores = 1
    one = estimate_run_time(m, pair)
    assert close(one.typical_s, 600.0, 1e-9), "isothermal FBNS steady at 720 x 192, 1 core: 10 min"
    m.cores = 8
    eight = estimate_run_time(m, pair)
    assert close(eight.typical_s, 600.0 * 1.14 / 8.0, 1e-9), "8 cores with 2 % efficiency loss each"
    m.mesh_level = MeshLevel.Medium
    assert close(estimate_run_time(m, pair).typical_s, eight.typical_s / 4.0, 1e-9), \
        "a quarter of the cells, a quarter of the time"
    t = compressor_case()
    t.analysis = AnalysisType.Transient
    t.revolutions = 1.0
    t.cores = 1
    t.steps_per_revolution = 1440
    assert close(estimate_run_time(t, pair).typical_s / 3600.0, 3.7, 0.01), \
        "transient at 0.25 deg: 3.7 core-h per revolution"
    t.steps_per_revolution = 360
    assert close(estimate_run_time(t, pair).typical_s / 3600.0, 0.5, 1e-9), \
        "transient at 1 deg: 0.5 core-h per revolution"

    # Acceptance test 10 on the development machine (4 cores, 8 threads),
    # 8 processes, measured by terminal on 2026-11-26:
    #   compressor GC+VC, fine mesh, isothermal steady FBNS: 147 s
    set_machine_cores(4, 8)
    try:
        iso = compressor_case()
        iso.cores = 8
        iso_estimate = estimate_run_time(iso, pair).typical_s
        assert 147.0 / iso_estimate < 2.0 and iso_estimate / 147.0 < 2.0, \
            "isothermal steady estimate within a factor of 2 (test 10)"
    finally:
        set_machine_cores(0, 0)
    assert estimates_module.machine_physical_cores() == 0


# Python-only checks ---------------------------------------------------------------

@pytest.mark.parametrize("example", sorted((REPO / "examples").glob("*.txt")), ids=lambda p: p.name)
def test_examples_save_back_byte_identical(solver, example):
    """Open and save without an edit: the text is unchanged (the C++ GUI's guarantee)."""
    text = read_text(example)
    cfg = SimulationConfig.load(example, solver)
    meta = read_gui_meta(text)
    library = FluidLibrary(REPO / "fluids")
    pair = None
    if meta.get("fluid_pair"):
        pair, _ = library.load(meta["fluid_pair"])
    read = from_config(cfg, meta, pair, solver)
    updated = to_config(read.model, pair, cfg, read.model)
    assert patch_config_text(text, cfg, updated, case_meta(read.model)) == text


def test_inlet_lines_match_the_solver_writer(solver, fw68d, tmp_path):
    """Inlet lines and all other text written by to_config equal the solver's own writer."""
    for thermal in (False, True):
        m = compressor_case()
        m.thermal = thermal
        m.dissolved_gas = False
        m.saturated = False
        m.content = 0.0
        m.feed.type = FeedType.Groove
        cfg = to_config(m, fw68d, new_case_template(solver))
        text = new_config_text(cfg, case_meta(m))
        reprinted = load_text(text, solver, tmp_path)
        assert cfg.to_config_text() == reprinted.to_config_text()


def test_hidden_keys_of_a_new_case_are_empty(solver, fw68d):
    m = compressor_case()
    cfg = to_config(m, fw68d, new_case_template(solver))
    read = from_config(cfg, case_meta(m), fw68d, solver)
    assert read.hidden_keys == []
    assert not read.notes
