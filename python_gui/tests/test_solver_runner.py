"""Tests of solver_runner.py.

The parsing tests launch a small Python script in place of the solver (the
runner only needs a program that takes ``-c <file>``). The last tests run the
real solver on examples/example_steady.txt and skip when it is missing.
"""

from __future__ import annotations

import math
import shutil
import sys
import textwrap
import time
from pathlib import Path

import pytest

from pancake_gui.solver_config import SolverNotFound, find_solver
from pancake_gui.solver_runner import (LaunchSpec, SolverRunner, SolverState, build_command,
                                       quote_path, to_string)

REPO = Path(__file__).resolve().parents[2]


def run_to_end(runner: SolverRunner, timeout: float = 600.0):
    """Polls like the UI until the run ends; returns (states seen, log, diagnostics, monitors)."""
    states, log, diag, monitors = [], [], [], []
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        progress = runner.snapshot()
        if not states or states[-1] != progress.state:
            states.append(progress.state)
        runner.drain_log(log)
        runner.drain_diagnostics(diag)
        runner.drain_monitors(monitors)
        if progress.state != SolverState.Running:
            break
        time.sleep(0.05)
    assert runner.wait(30)
    runner.drain_log(log)
    runner.drain_diagnostics(diag)
    runner.drain_monitors(monitors)
    return states, log, diag, monitors


def fake_solver(tmp_path: Path, body: str, diagnostics: Path | None = None) -> LaunchSpec:
    """A LaunchSpec that runs `body` with Python as the 'solver' (python -c <script file>... via exec)."""
    script = tmp_path / "fake_solver.py"
    script.write_text(textwrap.dedent(body), encoding="utf-8")
    # "python -c <config>" runs the config text as code: pass a one-liner that executes the script.
    code = f"exec(open(r'{script}', encoding='utf-8').read())"
    return LaunchSpec(solver_exe=Path(sys.executable), config_file=Path(code), working_dir=tmp_path,
                      diagnostics_csv=diagnostics)


def test_state_names():
    assert [to_string(s) for s in SolverState] == ["idle", "running", "finished", "failed", "cancelled"]


def test_command_line_matches_cpp():
    spec = LaunchSpec(solver_exe=Path("C:/a b/pancake.exe"), config_file=Path("C:/c/case.txt"))
    command, argv = build_command(spec)
    assert command == f'{quote_path(spec.solver_exe)} -c {quote_path(spec.config_file)}'
    assert argv[1:] == ["-c", str(spec.config_file)]
    spec.mpiexec = Path("C:/MPI/mpiexec.exe")
    spec.ranks = 4
    command, argv = build_command(spec)
    assert command.startswith(quote_path(spec.mpiexec) + " -n 4 " + quote_path(spec.solver_exe) + " -c ")
    assert argv[:3] == [str(spec.mpiexec), "-n", "4"]
    spec.ranks = 1  # one rank never goes through mpiexec
    assert build_command(spec)[0].startswith(quote_path(spec.solver_exe))
    assert quote_path('a"b') == '"a\\"b"'


def test_step_outer_and_ansi_parsing(tmp_path):
    spec = fake_solver(tmp_path, r'''
        import sys
        w = sys.stdout.write
        w("\x1b[36mLoaded configuration\x1b[0m\r\n")
        w("Outer iter=3 | h_min=5.3e-06 | M=0.275 Nm | cav=0.674\n")
        w("  Step 12 t=0.0025 | h_min=7.1e-06 | T=[333.1, 340.5] K | F=(-0.01, -2000.3, 0) N | M=0.2414 Nm\n")
        w("\x1b[32mSimulation finished successfully.\x1b[0m\n")
        w("no newline at the end")
        sys.stdout.flush()
    ''')
    spec.end_t = 0.01
    runner = SolverRunner()
    ok, error = runner.start(spec)
    assert ok, error
    states, log, _, monitors = run_to_end(runner)
    progress = runner.snapshot()

    assert states[-1] == SolverState.Finished and progress.exit_code == 0
    assert progress.step == 12
    assert progress.sim_t == 0.01  # finished transient run reports end_t
    texts = [line.text for line in log]
    assert texts[0].startswith("> ")
    assert texts[1] == "Loaded configuration" and log[1].color == (10, 125, 145, 255)
    assert "no newline at the end" in texts
    assert texts[-1].startswith("-- solver exited with code 0 after")
    assert log[-1].color == (22, 125, 55, 255)

    outer, step = monitors
    assert outer.outer and outer.step == 3
    assert outer.h_min == 5.3e-06 and outer.torque == 0.275 and outer.cavitated == 0.674
    assert not step.outer and step.step == 12 and step.t == 0.0025
    assert (step.h_min, step.t_min, step.t_max) == (7.1e-06, 333.1, 340.5)
    assert (step.force_x, step.force_y, step.torque) == (-0.01, -2000.3, 0.2414)
    assert math.isnan(step.cavitated)


def test_failed_run_and_diagnostics_tail(tmp_path):
    csv = tmp_path / "diagnostics.csv"
    spec = fake_solver(tmp_path, f'''
        import sys, time
        header = "step,time,outer_iters,flag_flips,max_theta_change,converged,liquid_mass,liquid_boundary_flux,inlet_mass_source,clamp_mass_liquid,liquid_residual,gas_mass,gas_boundary_flux,clamp_mass_gas,gas_residual,cavitated_fraction\\n"
        with open(r"{csv}", "w") as f:
            f.write(header)
            f.write("1,0.5,3,2,1e-3,1,2.1e-5,-2e-4,2e-4,0,1e-12,0,0,0,4e-13,0.68\\n")
            f.flush()
            time.sleep(0.8)
            f.write("2,1.0,4,0,1e-4,0,2.1e-5,-2e-4,2e-4,0,2e-12,0,0,0,5e-13,0.69\\n")
            f.flush()
            time.sleep(0.8)
        sys.exit(3)
    ''', diagnostics=csv)
    runner = SolverRunner()
    assert runner.start(spec)[0]
    states, log, diag, _ = run_to_end(runner)
    progress = runner.snapshot()
    assert states[-1] == SolverState.Failed and progress.exit_code == 3
    assert log[-1].text.startswith("-- solver exited with code 3 after")
    assert [row.step for row in diag] == [1, 2]
    assert diag[0].outer_iters == 3 and diag[0].converged and diag[0].cavitated_fraction == 0.68
    assert not diag[1].converged and diag[1].liquid_residual == 2e-12 and diag[1].gas_residual == 5e-13
    assert progress.last_residual == 2e-12


def test_cancel_terminates_tree(tmp_path):
    spec = fake_solver(tmp_path, r'''
        import subprocess, sys, time
        child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
        print("child", child.pid, flush=True)
        time.sleep(60)
    ''')
    runner = SolverRunner()
    assert runner.start(spec)[0]
    log = []
    deadline = time.monotonic() + 20
    while not any(line.text.startswith("child") for line in log) and time.monotonic() < deadline:
        runner.drain_log(log)
        time.sleep(0.05)
    child_pid = int(next(line.text for line in log if line.text.startswith("child")).split()[1])
    runner.cancel()
    states, more_log, _, _ = run_to_end(runner, timeout=30)
    assert runner.snapshot().state == SolverState.Cancelled
    assert more_log[-1].text.startswith("-- cancelled by user after")
    assert not _pid_alive(child_pid)


def _pid_alive(pid: int) -> bool:
    if sys.platform == "win32":
        import subprocess
        done = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True)
        return str(pid) in done.stdout
    import os
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    return True


def test_launch_failure_reports_error(tmp_path):
    runner = SolverRunner()
    ok, error = runner.start(LaunchSpec(solver_exe=tmp_path / "missing.exe", config_file=tmp_path / "c.txt"))
    assert not ok and error.startswith("CreateProcess failed")
    assert not runner.running()


# ---------------------------------------------------------------------------
# Real solver
# ---------------------------------------------------------------------------

def solver_or_skip() -> Path:
    try:
        return find_solver()
    except SolverNotFound:
        pytest.skip("pancake solver not found")


def copy_example(tmp_path: Path) -> Path:
    """examples/example_steady.txt with its fluid folder, laid out as in the repository."""
    (tmp_path / "cases").mkdir()
    shutil.copytree(REPO / "fluids" / "example_vg68_rx", tmp_path / "fluids" / "example_vg68_rx")
    case = tmp_path / "cases" / "example_steady.txt"
    shutil.copy(REPO / "examples" / "example_steady.txt", case)
    return case


def test_real_steady_run(tmp_path):
    solver = solver_or_skip()
    case = copy_example(tmp_path)
    output_dir = case.parent / "example_steady_results"
    runner = SolverRunner()
    ok, error = runner.start(LaunchSpec(solver_exe=solver, config_file=case, working_dir=case.parent,
                                        diagnostics_csv=output_dir / "diagnostics.csv", steady_state=True))
    assert ok, error
    states, log, diag, monitors = run_to_end(runner)
    progress = runner.snapshot()
    assert states == [SolverState.Running, SolverState.Finished], [line.text for line in log[-20:]]
    assert progress.exit_code == 0 and progress.end_t == 0.0 and progress.step == 0
    assert any("finished successfully" in line.text for line in log)

    outer = [m for m in monitors if m.outer]
    steps = [m for m in monitors if not m.outer]
    assert len(outer) >= 2 and [m.step for m in outer] == list(range(1, len(outer) + 1))
    assert all(math.isfinite(m.h_min) and math.isfinite(m.torque) and 0.0 < m.cavitated < 1.0 for m in outer)
    assert len(steps) == 1 and steps[0].h_min > 0.0 and math.isfinite(steps[0].force_y)
    # The last outer iteration is the converged state the DETAILED step line reports.
    assert outer[-1].torque == pytest.approx(steps[0].torque, rel=1e-5)
    assert diag and diag[-1].converged
    assert (output_dir / "flat" / "results.pvd").is_file()
