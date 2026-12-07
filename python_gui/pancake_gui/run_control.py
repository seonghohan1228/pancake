"""Run control (port of src/gui/run_control.cpp and the run structs of gui_app.hpp).

The run queue (single, comparison, batch, two-step thermal), solver launch and
progress, key results parsed off the UI thread, results loading, and the
scripted ``--run`` mode.

`RunControl(app, parent)` holds the GuiApp methods that run_control.cpp
defines, under their C++ names. GuiApp creates it once (its run_control hook,
``app.hooks["run_control"]``) and forwards start_run, cancel_all,
command_line_for, discover_solver, process_runner_events, poll_loader,
poll_result_tasks and advance_scripted_run to it. RunControl owns no state of
its own: every member it touches is declared by GuiApp (``app.queue``,
``app.runner``, ``app.records``, ...), as in gui_app.hpp. The other windows
reach the remaining methods (enqueue, request_scan, ...) through `of(app)`.

`RunJob` and `RunRecord` (gui_app.hpp) are defined in gui_app.py.
"""

from __future__ import annotations

import copy
import math
import os
import re
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import dearpygui.dearpygui as dpg

from . import __version__, theme
from .case_model import (AnalysisType, CaseModel, LoadFormat, LoadTableBody, ShaftPosition, effective_content,
                         to_config, unsupported_reason)
from .estimates import estimate_run_time, format_run_time
from .gui_app import RunJob, RunRecord
from .key_results import KeyResults, compute_key_results
from .results import parse_pvd, parse_step_grid
from .solver_config import SimulationConfig, SolverNotFound, find_solver
from .solver_runner import LaunchSpec, LogLine, SolverState, to_string

# Log colours of run_control.cpp (IM_COL32).
_LOG_ERROR = (185, 35, 35, 255)
_LOG_COMMAND = (40, 90, 170, 255)

_result_executor = ThreadPoolExecutor(max_workers=2, thread_name_prefix="key_results")


@dataclass
class ParsedResult:
    """Key results parsed off the UI thread after a run."""

    ok: bool = False
    results: KeyResults = field(default_factory=KeyResults)
    error: str = ""


# ===========================================================================
# Helpers
# ===========================================================================

def find_mpiexec() -> Path | None:
    """mpiexec of Microsoft MPI (or of the MPI on PATH); None when not installed."""
    bin_dir = os.environ.get("MSMPI_BIN")
    if bin_dir and (Path(bin_dir) / "mpiexec.exe").exists():
        return Path(bin_dir) / "mpiexec.exe"
    if sys.platform == "win32":
        for candidate in ("C:/Program Files/Microsoft MPI/Bin/mpiexec.exe",
                          "C:/Program Files (x86)/Microsoft SDKs/MPI/Bin/mpiexec.exe"):
            if Path(candidate).exists():
                return Path(candidate)
    found = shutil.which("mpiexec")
    return Path(found) if found else None


def local_time_string() -> str:
    """Local time as HH:MM:SS."""
    return time.strftime("%H:%M:%S")


def quoted(path) -> str:
    """Path in double quotes, as in the command lines shown to the user."""
    return '"' + os.fspath(path) + '"'


def is_empty_path(path) -> bool:
    """True for an unset path (C++ path::empty)."""
    return path is None or os.fspath(path) in ("", ".")


def _atof(text: str) -> float:
    """C atof: the leading number of `text`, 0 when there is none."""
    match = re.match(r"\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[+-]?(?:nan|inf(?:inity)?))", text,
                     re.IGNORECASE)
    return float(match.group(1)) if match else 0.0


def _format_number(value: float) -> str:
    """Number as std::ostream with precision(10) writes it (%.10g)."""
    return "%.10g" % value


def _parse_last_step(output_dir: Path, prefix: str, cfg: SimulationConfig) -> ParsedResult:
    """Key results of the last saved step of a run folder (worker thread)."""
    parsed = ParsedResult()
    folder = output_dir / "flat"
    if not (folder / "results.pvd").exists():
        folder = output_dir
    steps, error = parse_pvd(folder, prefix)
    if not steps:
        parsed.error = error or "no result steps found"
        return parsed
    grid, error = parse_step_grid(steps[-1])
    if grid is None:
        parsed.error = error
        return parsed
    parsed.results = compute_key_results(grid, cfg)
    parsed.ok = True
    return parsed


# ===========================================================================
# GuiApp methods of run_control.cpp
# ===========================================================================

def of(app) -> "RunControl":
    """The RunControl object of a GuiApp."""
    return app.hooks["run_control"]


class RunControl:
    """Run queue, solver launch, result parsing and the scripted --run mode.

    Members of `app` used (declared by GuiApp, as in gui_app.hpp): case, case_path, loaded_case, base_config, config, settings,
    estimates, load_rows, load_table_ok, comparison_mode, runner, progress, log,
    diagnostics, monitors, queue, active_job, active_started_at, records,
    result_tasks, stage_text, show_thermal_transient_dialog,
    thermal_transient_confirmed, loader, loader_revision_seen, steps, grid,
    results_error, results_dir, selected_step, loaded_step_file, shown_record,
    scripted_run_state, startup_screenshots, screenshot_dir,
    exit_after_screenshots, wants_exit. Methods used: pair(), save_case(),
    write_case_file(), output_dir_for(), refresh_derived(), ready_to_run(),
    set_status(), start_screenshot_series().
    """

    def __init__(self, app, parent=None):
        self.app = app

    def frame(self) -> None:
        """Per-frame work GuiApp does not forward: the thermal transient modal."""
        self.draw_thermal_transient_dialog()

    # -- scripted --run ---------------------------------------------------------

    def advance_scripted_run(self) -> None:
        """--run: start the opened case, wait for it, write gui_key_results.json, then
        take the screenshots (if asked) or quit."""
        if self.app.scripted_run_state == 1:
            if not self.app.ready_to_run():
                self.app.log.append(LogLine("--run: the case is not ready to run.", _LOG_ERROR))
                self.app.scripted_exit_code = 1
                self.app.scripted_message = ("--run: the case is not ready to run "
                                             "(a red Workflow step; open it in the GUI).")
                self.app.scripted_run_state = 3
                self.app.wants_exit = is_empty_path(self.app.startup_screenshots)
                return
            self.start_run()
            self.app.scripted_run_state = 2
            return
        if self.app.runner.running() or self.app.queue or self.app.active_job is not None or self.app.result_tasks:
            return
        if not self.app.records:
            self.app.scripted_exit_code = 1
            self.app.scripted_message = "--run: no run was started."
        for record in self.app.records:
            # A failed run may stop before it creates its folder; the JSON still records why.
            Path(record.job.output_dir).mkdir(parents=True, exist_ok=True)
            json_file = Path(record.job.output_dir) / "gui_key_results.json"
            written = self.write_key_results_json(record, json_file)
            code, why = 0, ""
            if record.outcome != SolverState.Finished:
                code = record.exit_code if record.exit_code != 0 else 1
                why = f"the solver stopped (exit {record.exit_code}); see the solver log"
            elif not record.converged:
                code, why = 4, "the run did not converge"
            elif not record.results_ready:
                code, why = 1, "no results could be read: " + record.results_error
            elif not written:
                code, why = 1, f"cannot write {json_file}"
            if code != 0 and self.app.scripted_exit_code == 0:
                self.app.scripted_exit_code = code
                self.app.scripted_message = f"--run: {why}."
        self.app.scripted_run_state = 3
        if not is_empty_path(self.app.startup_screenshots):
            self.app.screenshot_dir = Path(self.app.startup_screenshots)
            self.app.exit_after_screenshots = True
            self.app.start_screenshot_series()
        else:
            self.app.wants_exit = True

    def write_key_results_json(self, record: RunRecord, file: Path) -> bool:
        """Key results of one run as JSON (the --run output read by scripts)."""
        r = record.results

        def number(key: str, value: float, last: bool = False) -> str:
            text = _format_number(value) if math.isfinite(value) else "null"
            return f'  "{key}": {text}{"" if last else ","}\n'

        text = ("{\n"
                f'  "label": "{record.job.label}",\n'
                f'  "outcome": "{to_string(record.outcome)}",\n'
                f'  "converged": {"true" if record.converged else "false"},\n'
                f'  "results_ready": {"true" if record.results_ready else "false"},\n'
                f'  "duration_s": {_format_number(record.duration_s)},\n'
                f'  "solver_exit_code": {record.exit_code},\n'
                f'  "solver_version": "{record.solver_version}",\n'
                f'  "gui_version": "pancake Python GUI {__version__}",\n'
                f'  "fluid_in_table_range": {"true" if self.app.estimates.fluid_in_range else "false"},\n'
                + number("h_min_m", r.h_min)
                + number("eccentricity_ratio", r.eccentricity_ratio)
                + number("attitude_deg", r.attitude_deg)
                + number("friction_torque_Nm", r.friction_torque)
                + number("friction_power_W", r.friction_power)
                + number("p_max_Pa", r.p_max)
                + number("p_min_Pa", r.p_min)
                + number("cavitated_fraction", r.cavitated_fraction)
                + number("shear_share", r.shear_share)
                + number("lambda", r.lambda_, True)
                + "}\n")
        try:
            with open(file, "w", encoding="utf-8", newline="\n") as out:
                out.write(text)
        except OSError:
            return False
        return True

    # -- commands and solver ------------------------------------------------------

    def command_line_for(self, config, cores: int) -> str:
        """Exact command line for a config and core count (Copy command)."""
        solver, _ = self.discover_solver()
        exe = quoted(solver) if solver is not None else ("pancake.exe" if sys.platform == "win32" else "pancake")
        if cores > 1:
            return f"mpiexec -n {cores} {exe} -c {quoted(config)}"
        return f"{exe} -c {quoted(config)}"

    def discover_solver(self) -> tuple[Path | None, str]:
        """The solver to run and where it was found: ``(path, source)``.

        Order: --solver, Tools > Settings (relative paths resolve against
        python_gui/), then solver_config.find_solver (next to the GUI,
        $PANCAKE_EXE, build folders, PATH). ``(None, "not found")`` when there
        is none.
        """
        package_root = Path(__file__).resolve().parent.parent
        startup_solver = getattr(self.app, "startup_solver", None)
        if startup_solver and Path(startup_solver).exists():
            return Path(startup_solver), "command line"
        solver_path = self.app.settings.solver_path
        if solver_path:
            override = Path(solver_path)
            if not override.is_absolute():
                override = package_root / override
            if override.exists():
                return override, "settings"
        try:
            found = find_solver()
        except SolverNotFound:
            return None, "not found"
        next_to_gui = found.parent in (package_root, package_root.parent)
        return found, "next to the GUI" if next_to_gui else "found automatically"

    # -- jobs ---------------------------------------------------------------------

    def make_job(self, model: CaseModel, label: str, file, group: str) -> RunJob:
        """A queue entry for `model` written to `file`."""
        job = RunJob()
        job.label = label
        job.group = group
        job.config_file = Path(file)
        job.output_dir = Path(self.app.output_dir_for(Path(file)))
        job.cores = max(1, model.cores)
        job.model = _copy_case(model)  # the case as run, never the live one
        job.config = to_config(model, self.app.pair(), self.app.base_config, self.app.loaded_case)
        pair = self.app.pair()
        if pair is not None:
            job.saturation_pressure = pair.saturation_pressure(effective_content(model, pair),
                                                               model.ambient_temperature).value
        return job

    def start_run(self) -> None:
        """Run the current case (or the gas on / gas off pair in comparison mode).
        A thermal transient case asks for confirmation first."""
        if self.app.runner.running() or not self.app.ready_to_run():
            return
        # A thermal transient runs for hours; ask first (plan 0.3).
        if (self.app.case.thermal and self.app.case.analysis == AnalysisType.Transient
                and not self.app.thermal_transient_confirmed):
            self.app.show_thermal_transient_dialog = True
            return
        self.app.thermal_transient_confirmed = False
        # The solver runs the file on disk: save first so the file equals the GUI
        # state and writes its results where the GUI reads them (<case>_results).
        if not self.app.save_case(is_empty_path(self.app.case_path)):
            return
        case_path = Path(self.app.case_path)
        if not self.app.comparison_mode:
            self.enqueue(self.make_job(self.app.case, "case", case_path, "single"))
            return
        # Comparison: two copies of the case, gas on and gas off, run one after another.
        for gas in (True, False):
            model = _copy_case(self.app.case)
            model.dissolved_gas = gas
            file = case_path.parent / (case_path.stem + ("_gas_on.txt" if gas else "_gas_off.txt"))
            error = self.app.write_case_file(model, file, self.app.output_dir_for(file))
            if error:
                self.app.set_status("Cannot write the comparison case: " + error)
                return
            self.enqueue(self.make_job(model, "gas on (GC+VC)" if gas else "gas off (VC only)", file,
                                       "comparison"))

    def two_step_cases(self) -> tuple[bool, CaseModel | None, CaseModel | None, str]:
        """Step 1 thermal steady at the mean load, step 2 isothermal transient at the
        mean film temperature of step 1: ``(possible, step1, step2, reason)``."""
        case = self.app.case
        step1 = _copy_case(case)
        step1.analysis = AnalysisType.Steady
        step1.position = ShaftPosition.LoadBalance
        if not is_empty_path(case.load_table.file):
            if not self.app.load_table_ok or not self.app.load_rows:
                return False, None, None, "the load table cannot be read"
            # Mean load vector of the table. A table of bearing loads (as the solver
            # reads it) puts the opposite load on the shaft.
            sx = sy = 0.0
            for row in self.app.load_rows:
                if case.load_table.format == LoadFormat.MagnitudeDirection:
                    sx += row.a * math.cos(math.radians(row.b))
                    sy += row.a * math.sin(math.radians(row.b))
                else:
                    sx += row.a
                    sy += row.b
            sx *= case.load_table.scale / len(self.app.load_rows)
            sy *= case.load_table.scale / len(self.app.load_rows)
            step1.load = math.hypot(sx, sy)
            to_shaft = 1.0 if case.load_table.applies_to == LoadTableBody.Shaft else -1.0
            step1.load_direction_deg = math.fmod(
                math.degrees(math.atan2(to_shaft * sy, to_shaft * sx)) + 360.0, 360.0)
        if not step1.load > 0.0:
            return False, None, None, "the mean load is zero"
        unsupported = unsupported_reason(step1, self.app.pair())
        if unsupported:
            return False, None, None, "step 1: " + unsupported
        step2 = _copy_case(case)
        step2.thermal = False  # isothermal transient; film temperature set after step 1
        return True, step1, step2, ""

    def start_two_step_route(self) -> None:
        """Queues step 1 of the two-step thermal route; step 2 follows from its result."""
        ok, step1, step2, reason = self.two_step_cases()
        if not ok:
            self.app.set_status("Two-step route not possible: " + reason)
            return
        if not self.app.save_case(is_empty_path(self.app.case_path)):
            return
        case_path = Path(self.app.case_path)
        file = case_path.parent / (case_path.stem + "_step1_thermal_steady.txt")
        error = self.app.write_case_file(step1, file, self.app.output_dir_for(file))
        if error:
            self.app.set_status("Cannot write step 1: " + error)
            return
        job = self.make_job(step1, "step 1: thermal steady at the mean load", file, "two-step")
        job.followup = step2
        self.enqueue(job)

    def draw_thermal_transient_dialog(self) -> None:
        """Opens the "Thermal transient" confirmation when start_run asked for it.

        Called every frame from GuiApp's modal pass (C++ draw_modals); builds the
        modal window only when it opens.
        """
        if not self.app.show_thermal_transient_dialog:
            return
        self.app.show_thermal_transient_dialog = False
        if dpg.does_item_exist("thermal_transient_dialog"):
            dpg.delete_item("thermal_transient_dialog")
        font = theme.font_size()
        wrap = int(font * 33.0)
        direct = self.app.estimates.run_time

        def duration(seconds: float) -> str:
            return "%.0f min" % (seconds / 60.0) if seconds < 5400.0 else "%.1f h" % (seconds / 3600.0)

        def close(*_) -> None:
            dpg.delete_item("thermal_transient_dialog")

        def run_thermal(*_) -> None:
            self.app.thermal_transient_confirmed = True
            close()
            self.start_run()

        def run_two_step(*_) -> None:
            close()
            self.start_two_step_route()

        muted = theme.text_color_theme(theme.MUTED)
        with dpg.window(label="Thermal transient", tag="thermal_transient_dialog", modal=True, autosize=True,
                        width=int(font * 34.0), no_collapse=True, no_saved_settings=True,
                        on_close=lambda: dpg.delete_item("thermal_transient_dialog")):
            dpg.add_text("This case solves the film, housing and shaft temperatures in time.", wrap=wrap)
            dpg.add_spacer(height=4)
            dpg.add_text("Per revolution: about %s on %d %s." % (duration(direct.per_revolution_s), direct.cores,
                                                                 "core" if direct.cores == 1 else "cores"), wrap=wrap)
            dpg.add_text("Total for %.0f revolutions: %s." % (self.app.case.revolutions, format_run_time(direct)),
                         wrap=wrap)
            dpg.add_spacer(height=4)
            warning = dpg.add_text("The housing warms over seconds to minutes; a few revolutions (milliseconds "
                                   "each) do not reach the thermal periodic state.", wrap=wrap)
            dpg.bind_item_theme(warning, theme.text_color_theme(theme.RISK_MEDIUM))
            note = dpg.add_text("Simplified thermal model: polynomial film profile, 2-D housing.", wrap=wrap)
            dpg.bind_item_theme(note, muted)
            dpg.add_spacer(height=4)
            dpg.add_separator(label="Faster route when the thermal state matters")
            route, step1, step2, reason = self.two_step_cases()
            if route:
                t1 = estimate_run_time(step1, self.app.pair())
                t2 = estimate_run_time(step2, self.app.pair())
                dpg.add_text("1. Thermal steady case at the mean load (finite-volume film, 3-D housing).", wrap=wrap)
                dpg.bind_item_theme(dpg.add_text("   " + format_run_time(t1), wrap=wrap), muted)
                dpg.add_text("2. Isothermal transient at the mean film temperature of step 1.", wrap=wrap)
                dpg.bind_item_theme(dpg.add_text("   " + format_run_time(t2), wrap=wrap), muted)
            else:
                text = dpg.add_text("Not available: %s." % reason, wrap=wrap)
                dpg.bind_item_theme(text, theme.text_color_theme(theme.RISK_HIGH))
            dpg.add_separator()
            with dpg.group(horizontal=True):
                primary = dpg.add_button(label="Run thermal transient", callback=run_thermal)
                dpg.bind_item_theme(primary, theme.primary_button_theme())
                dpg.add_button(label="Run the two-step route", callback=run_two_step, enabled=route)
                dpg.add_button(label="Cancel", callback=close)

    # -- queue ----------------------------------------------------------------------

    def enqueue(self, job: RunJob) -> None:
        """Adds a job; starts it when nothing runs."""
        self.app.queue.append(job)
        if not self.app.runner.running() and self.app.active_job is None:
            self.launch_next()

    def cancel_all(self) -> None:
        """Stops the running solver and clears the queue."""
        self.app.queue.clear()
        self.app.runner.cancel()

    def launch_next(self) -> None:
        """Starts the first queued job."""
        if not self.app.queue or self.app.runner.running():
            return
        job = self.app.queue.popleft()

        spec = LaunchSpec()
        solver, _ = self.discover_solver()
        if solver is None:
            self.app.set_status("pancake.exe not found. Place it next to this program or set it in Tools > Settings.")
            self.app.log.append(LogLine("Run aborted: pancake.exe not found.", _LOG_ERROR))
            self.app.queue.clear()
            return
        spec.solver_exe = solver
        if job.cores > 1:
            spec.mpiexec = find_mpiexec()
            if spec.mpiexec is None:
                self.app.set_status("mpiexec.exe not found. Install Microsoft MPI or use 1 core.")
                self.app.log.append(LogLine("Run aborted: mpiexec.exe not found (needed for more than 1 core).",
                                        _LOG_ERROR))
                self.app.queue.clear()
                return
            spec.ranks = job.cores
        # Absolute: the solver starts in the case folder, so a relative path
        # would no longer point at the case.
        spec.config_file = Path(job.config_file).absolute()
        spec.working_dir = spec.config_file.parent
        spec.diagnostics_csv = Path(job.output_dir) / "diagnostics.csv"
        transient = job.config.get("solution_mode") == "TRANSIENT"
        spec.end_t = job.config.get_float("end_t") if transient else 0.0
        spec.steady_state = job.config.get("solution_mode") == "STEADY_STATE"
        try:
            spec.diagnostics_csv.unlink()
        except OSError:
            pass

        self.app.diagnostics.clear()
        self.app.monitors.clear()
        self.app.stage_text = "Starting"
        self.app.log.append(LogLine("> " + self.command_line_for(job.config_file, job.cores), _LOG_COMMAND))
        ok, error = self.app.runner.start(spec)
        if not ok:
            self.app.set_status("Launch failed: " + error)
            self.app.log.append(LogLine("Launch failed: " + error, _LOG_ERROR))
            return
        self.app.active_started_at = local_time_string()
        self.app.active_job = job
        self.app.results_dir = Path(job.output_dir)
        self.app.refresh_derived()

    def process_runner_events(self) -> None:
        """Drains the runner (log, diagnostics, monitor rows), derives the stage in
        plain words and finishes the job when the solver exits. Call every frame."""
        before = len(self.app.log)
        self.app.runner.drain_log(self.app.log)
        self.app.runner.drain_diagnostics(self.app.diagnostics)
        self.app.runner.drain_monitors(self.app.monitors)
        self.app.progress = self.app.runner.snapshot()

        # Plain-words stage from the solver log.
        for line_item in self.app.log[before:]:
            line = line_item.text
            pos = line.find("Equilibrium iter=")
            if pos >= 0:
                iteration = int(_atof(line[pos + 17:]))
                rf = line.find("R_F=")
                residual = _atof(line[rf + 4:]) if rf >= 0 else math.nan
                self.app.stage_text = "Load balance: iteration %d, force residual %.1e" % (iteration, residual)
            elif "Coupled FBNS initialization" in line:
                self.app.stage_text = "Initial solution (gas-free start)"
            elif ("Step " in line and self.app.active_job is not None
                  and self.app.active_job.config.get("solution_mode") == "TRANSIENT"):
                step = line.find("Step ")
                tpos = line.find("t=", step)
                if tpos >= 0 and self.app.active_job.model.speed != 0.0:
                    t = _atof(line[tpos + 2:])
                    period = 2.0 * math.pi / abs(self.app.active_job.model.speed)
                    turns = t / period
                    self.app.stage_text = "Revolution %d of %.0f, angle %.0f deg" % (
                        int(turns) + 1, self.app.active_job.model.revolutions, math.fmod(turns, 1.0) * 360.0)
            elif "finished successfully" in line:
                self.app.stage_text = "Finished"
        if len(self.app.log) > 60000:
            del self.app.log[:len(self.app.log) - 50000]

        # The job ends when the runner stops. Asking the runner (rather than
        # waiting for a Running -> other change of the snapshot) also ends a
        # solver that exits before the first poll, e.g. on a config error.
        if self.app.active_job is not None and not self.app.runner.running():
            self.app.progress = self.app.runner.snapshot()
            self.on_job_finished(self.app.progress.state)

    def on_job_finished(self, outcome: SolverState) -> None:
        """Records the finished job, starts parsing its key results, launches the next job."""
        if self.app.active_job is None:
            return
        record = RunRecord()
        record.job = self.app.active_job
        self.app.active_job = None
        record.outcome = outcome
        record.exit_code = self.app.progress.exit_code
        record.duration_s = self.app.progress.elapsed_s
        record.started_at = self.app.active_started_at
        record.command = self.command_line_for(record.job.config_file, record.job.cores)
        for line in reversed(self.app.log):
            if line.text.startswith("pancake ") and "(source " in line.text:
                record.solver_version = line.text
                break
        record.converged = outcome == SolverState.Finished and (not self.app.diagnostics
                                                                or self.app.diagnostics[-1].converged)
        self.app.records.append(record)
        index = len(self.app.records) - 1
        self.app.shown_record = index

        if outcome in (SolverState.Finished, SolverState.Cancelled):
            # Key results of the last step, parsed off the UI thread.
            prefix = record.job.config.get("filename_prefix") or "solution"
            task = _result_executor.submit(_parse_last_step, Path(record.job.output_dir), prefix,
                                           record.job.config.copy())
            self.app.result_tasks.append((index, task))
            self.app.selected_step = -1
            self.request_scan(record.job.output_dir)
        if outcome == SolverState.Failed:
            self.app.set_status("The run failed (exit %d); the solver log names the cause." % self.app.progress.exit_code)
        elif outcome == SolverState.Finished:
            self.app.set_status("Run finished in %d s." % int(self.app.progress.elapsed_s))
        self.app.refresh_derived()
        if outcome != SolverState.Cancelled:
            self.launch_next()
        else:
            self.app.queue.clear()

    def poll_result_tasks(self) -> None:
        """Collects key results parsed off the UI thread; queues step 2 of the
        two-step route when step 1 converged. Call every frame."""
        remaining = []
        for index, task in self.app.result_tasks:
            if not task.done():
                remaining.append((index, task))
                continue
            try:
                parsed: ParsedResult = task.result()
            except Exception as exc:  # a bad file never stops the GUI
                parsed = ParsedResult(error=str(exc))
            record = self.app.records[index]
            record.results_ready = parsed.ok
            record.results = parsed.results
            record.results_error = parsed.error
            if record.job.followup is not None:
                # Two-step route: step 2 at the mean film temperature of step 1.
                step2 = _copy_case(record.job.followup)
                if parsed.ok and math.isfinite(parsed.results.t_mean) and record.converged:
                    step2.film_temperature = parsed.results.t_mean
                    config_file = Path(record.job.config_file)
                    file = config_file.parent / (config_file.stem + "_step2_isothermal_transient.txt")
                    error = self.app.write_case_file(step2, file, self.app.output_dir_for(file))
                    if not error:
                        label = "step 2: isothermal transient at %.1f degC" % (parsed.results.t_mean - 273.15)
                        self.enqueue(self.make_job(step2, label, file, "two-step"))
                    else:
                        self.app.set_status("Cannot write step 2: " + error)
                else:
                    self.app.log.append(LogLine("Two-step route stopped: step 1 gave no converged mean film temperature.",
                                            _LOG_ERROR))
        self.app.result_tasks[:] = remaining

    def latest_record(self, group: str) -> int:
        """Index of the latest record of a group, or -1."""
        for i in range(len(self.app.records) - 1, -1, -1):
            if self.app.records[i].job.group == group:
                return i
        return -1

    # -- results loading ---------------------------------------------------------------

    def request_scan(self, output_dir) -> None:
        """Scans a run folder for saved steps; the GUI reads the unwrapped (flat) output when present."""
        output_dir = Path(output_dir)
        flat = output_dir / "flat"
        self.app.results_dir = flat if (flat / "results.pvd").exists() else output_dir
        self.app.loader.scan(self.app.results_dir, self.app.config.get("filename_prefix") or "solution")

    def poll_loader(self) -> None:
        """Takes the loader's new steps / grid, and loads the step to show. Call every frame."""
        revision = self.app.loader.revision()
        if revision == self.app.loader_revision_seen:
            if not self.app.loader.busy() and self.app.steps:
                index = len(self.app.steps) - 1 if self.app.selected_step < 0 else self.app.selected_step
                desired = self.app.steps[min(index, len(self.app.steps) - 1)]
                # Compare the step file, not the number: steady snapshots are all step 0.
                if self.app.loaded_step_file != desired.pvts:
                    self.app.loaded_step_file = desired.pvts
                    self.app.loader.load_step(desired)
            return
        self.app.loader_revision_seen = revision
        self.app.steps = self.app.loader.steps()
        self.app.grid = self.app.loader.grid()
        self.app.results_error = self.app.loader.error()
        if self.app.selected_step >= len(self.app.steps):
            self.app.selected_step = -1


def _copy_case(model: CaseModel) -> CaseModel:
    """Independent copy of a case (C++ copies the struct by value)."""
    return copy.deepcopy(model)
