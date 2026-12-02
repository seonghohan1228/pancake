"""Launches the solver as a subprocess and follows its output (port of
src/gui/solver_runner.hpp/.cpp).

stdout and stderr are read on a worker thread and split into log lines; the
solver's ANSI colours become line colours, and the "Step N ..." and
"Outer iter=K ..." lines feed the progress snapshot and the live monitor.
A second worker tails diagnostics.csv. The UI thread only takes cheap,
lock-protected snapshots (`snapshot`, `drain_log`, `drain_diagnostics`,
`drain_monitors`).

Colours are RGBA tuples of 0-255 ints, as Dear PyGui takes them; ``None``
means the default text colour (C++: 0).
"""

from __future__ import annotations

import enum
import math
import os
import re
import signal
import subprocess
import sys
import threading
import time
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path

Color = tuple[int, int, int, int]

_LOG_LIMIT = 50000
_DIAG_LIMIT = 100000
_MONITOR_LIMIT = 200000

COLOR_COMMAND: Color = (105, 112, 125, 255)
COLOR_FINISHED: Color = (22, 125, 55, 255)
COLOR_NOT_FINISHED: Color = (190, 105, 30, 255)


class SolverState(enum.Enum):
    """State of one solver run."""

    Idle = 0
    Running = 1
    Finished = 2
    Failed = 3
    Cancelled = 4


_STATE_NAMES = {
    SolverState.Idle: "idle",
    SolverState.Running: "running",
    SolverState.Finished: "finished",
    SolverState.Failed: "failed",
    SolverState.Cancelled: "cancelled",
}


def to_string(state: SolverState) -> str:
    """Lower-case name of a state, as written in logs and gui_key_results.json."""
    return _STATE_NAMES.get(state, "?")


@dataclass
class LogLine:
    """One log line with an optional ANSI-derived colour (None = default)."""

    text: str = ""
    color: Color | None = None


NAN = math.nan


@dataclass
class MonitorRow:
    """Physical per-step quantities parsed from the solver's stdout.

    DETAILED step lines: "Step N t=.. | h_min=.. | T=[a, b] K | F=(x, y, z) N | M=.. Nm"
    (only emitted when output_verbosity = DETAILED). Steady runs also print
    "Outer iter=K | h_min=.. | M=.. Nm | cav=.." after every outer iteration.
    """

    step: int = 0
    t: float = 0.0
    h_min: float = NAN      # m
    t_min: float = NAN      # K
    t_max: float = NAN      # K
    force_x: float = NAN    # N
    force_y: float = NAN    # N
    torque: float = NAN     # N.m
    cavitated: float = NAN  # area fraction, 0..1
    outer: bool = False     # steady outer iteration (step = iteration number), not a time step


@dataclass
class DiagRow:
    """One row of the solver's diagnostics.csv."""

    step: int = 0
    time: float = 0.0
    outer_iters: int = 0
    flag_flips: int = 0
    max_theta_change: float = 0.0
    converged: bool = True
    liquid_mass: float = 0.0
    liquid_boundary_flux: float = 0.0
    inlet_mass_source: float = 0.0
    liquid_residual: float = 0.0
    gas_residual: float = 0.0
    cavitated_fraction: float = 0.0


@dataclass
class SolverProgress:
    """UI-facing snapshot of the run state. Copied under the lock once per frame."""

    state: SolverState = SolverState.Idle
    sim_t: float = 0.0        # latest "t=" parsed from stdout
    end_t: float = 0.0        # from config at launch; 0 for steady state
    step: int = -1            # latest "Step N" parsed
    elapsed_s: float = 0.0
    last_residual: float = NAN
    exit_code: int = 0
    command_line: str = ""    # what was launched (for the log/report)


@dataclass
class LaunchSpec:
    """What to launch: the solver, optionally under mpiexec, on one config file."""

    solver_exe: Path = field(default_factory=Path)
    mpiexec: Path | None = None        # None => direct launch
    ranks: int = 1
    config_file: Path = field(default_factory=Path)
    working_dir: Path | None = None
    diagnostics_csv: Path | None = None  # tailed while running; may not exist
    end_t: float = 0.0
    steady_state: bool = False


# ---------------------------------------------------------------------------
# Text helpers (C atoi / atof / strtod semantics)
# ---------------------------------------------------------------------------

_FLOAT_PREFIX = re.compile(
    r"[ \t\n\r\f\v]*([+-]?(?:(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|inf(?:inity)?|nan))", re.IGNORECASE)
_INT_PREFIX = re.compile(r"[ \t\n\r\f\v]*([+-]?\d+)")


def _strtod(text: str, pos: int = 0) -> tuple[float, int]:
    """Number at text[pos:] like C strtod: (value, end index); end == pos when there is none."""
    match = _FLOAT_PREFIX.match(text, pos)
    if not match:
        return 0.0, pos
    return float(match.group(1)), match.end()


def _atof(text: str, pos: int = 0) -> float:
    return _strtod(text, pos)[0]


def _atoi(text: str, pos: int = 0) -> int:
    match = _INT_PREFIX.match(text, pos)
    return int(match.group(1)) if match else 0


def _value_after(text: str, token: str) -> float:
    """Number following `token` in `text`; NaN when the token is absent."""
    pos = text.find(token)
    return NAN if pos < 0 else _atof(text, pos + len(token))


# Tones picked for readability on the light theme background.
def ansi_code_to_color(code: int) -> Color | None:
    """Line colour of an ANSI SGR colour code (None = default)."""
    if code in (31, 91):
        return (185, 35, 35, 255)    # red
    if code in (32, 92):
        return (22, 125, 55, 255)    # green
    if code in (33, 93):
        return (160, 110, 10, 255)   # yellow -> amber
    if code in (34, 94):
        return (35, 90, 200, 255)    # blue
    if code in (35, 95):
        return (150, 45, 165, 255)   # magenta
    if code in (36, 96):
        return (10, 125, 145, 255)   # cyan
    return None


def quote_path(path: str | os.PathLike) -> str:
    """Path in double quotes, embedded quotes escaped with a backslash (as the C++ launcher)."""
    text = os.fspath(path)
    return '"' + text.replace('"', '\\"') + '"'


def build_command(spec: LaunchSpec) -> tuple[str, list[str]]:
    """(command line text, argv) of a launch.

    ``mpiexec -n N solver -c config`` when `spec.mpiexec` is set and more
    than one rank is asked for, else ``solver -c config``.
    """
    if spec.mpiexec and spec.ranks > 1:
        command = (quote_path(spec.mpiexec) + " -n " + str(spec.ranks) + " "
                   + quote_path(spec.solver_exe) + " -c " + quote_path(spec.config_file))
        argv = [os.fspath(spec.mpiexec), "-n", str(spec.ranks), os.fspath(spec.solver_exe),
                "-c", os.fspath(spec.config_file)]
    else:
        command = quote_path(spec.solver_exe) + " -c " + quote_path(spec.config_file)
        argv = [os.fspath(spec.solver_exe), "-c", os.fspath(spec.config_file)]
    return command, argv


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

class SolverRunner:
    """Runs one solver process at a time; the UI polls it every frame."""

    LaunchSpec = LaunchSpec

    def __init__(self) -> None:
        self._spec = LaunchSpec()
        self._process: subprocess.Popen | None = None
        self._reader_thread: threading.Thread | None = None
        self._diag_thread: threading.Thread | None = None
        self._state = SolverState.Idle
        self._stop_requested = False
        self._start_time = 0.0

        self._lock = threading.Lock()
        self._pending_log: deque[LogLine] = deque(maxlen=_LOG_LIMIT)
        self._pending_diag: deque[DiagRow] = deque(maxlen=_DIAG_LIMIT)
        self._pending_monitors: deque[MonitorRow] = deque(maxlen=_MONITOR_LIMIT)
        self._partial_line = bytearray()
        self._current_color: Color | None = None  # sticky ANSI colour across chunks
        self._progress = SolverProgress()

    # Public API -------------------------------------------------------------

    def start(self, spec: LaunchSpec) -> tuple[bool, str]:
        """Starts the subprocess and worker threads. Returns ``(ok, error)``.

        Must not be called while `running()`.
        """
        if self.running():
            return False, "A solve is already running."
        self._join_threads()

        self._spec = spec
        self._stop_requested = False
        command, argv = build_command(spec)

        kwargs: dict = {}
        if sys.platform == "win32":
            kwargs["creationflags"] = subprocess.CREATE_NO_WINDOW
            launch = command  # CreateProcess takes the command line as written
        else:
            kwargs["start_new_session"] = True  # own process group, so cancel stops mpiexec's ranks too
            launch = argv
        try:
            process = subprocess.Popen(
                launch, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                cwd=os.fspath(spec.working_dir) if spec.working_dir else None, bufsize=0, **kwargs)
        except OSError as exc:
            code = getattr(exc, "winerror", None) or exc.errno or 0
            return False, f"CreateProcess failed (error {code})."
        self._process = process
        self._start_time = time.monotonic()

        with self._lock:
            self._progress = SolverProgress(state=SolverState.Running,
                                            end_t=0.0 if spec.steady_state else spec.end_t,
                                            command_line=command)
            self._partial_line = bytearray()
            self._current_color = None
            self._pending_log.append(LogLine("> " + command, COLOR_COMMAND))
            self._state = SolverState.Running

        self._reader_thread = threading.Thread(target=self._reader_thread_main, name="SolverReader", daemon=True)
        self._diag_thread = threading.Thread(target=self._diagnostics_thread_main, name="SolverDiagnostics",
                                             daemon=True)
        self._reader_thread.start()
        self._diag_thread.start()
        return True, ""

    def cancel(self) -> None:
        """Terminates the solver and every process it started (mpiexec ranks included).

        The solver has no cooperative shutdown channel. Safe to call when not running.
        """
        if not self.running():
            return
        self._stop_requested = True
        process = self._process
        if process is None or process.poll() is not None:
            return
        try:
            if sys.platform == "win32":
                subprocess.run(["taskkill", "/F", "/T", "/PID", str(process.pid)],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                               creationflags=subprocess.CREATE_NO_WINDOW, timeout=15)
            else:
                os.killpg(process.pid, signal.SIGTERM)
        except (OSError, subprocess.SubprocessError):
            pass
        if process.poll() is None:
            try:
                process.kill()
            except OSError:
                pass

    def running(self) -> bool:
        """True while the solver process runs."""
        return self._state == SolverState.Running

    def snapshot(self) -> SolverProgress:
        """Copy of the progress; `elapsed_s` is live while running."""
        with self._lock:
            copy = SolverProgress(**vars(self._progress))
        if copy.state == SolverState.Running:
            copy.elapsed_s = time.monotonic() - self._start_time
        return copy

    def drain_log(self, out: list | None = None) -> list[LogLine]:
        """Moves new log lines into `out` (if given) and returns them."""
        return self._drain(self._pending_log, out)

    def drain_diagnostics(self, out: list | None = None) -> list[DiagRow]:
        """Moves new diagnostics.csv rows into `out` (if given) and returns them."""
        return self._drain(self._pending_diag, out)

    def drain_monitors(self, out: list | None = None) -> list[MonitorRow]:
        """Moves new monitor rows into `out` (if given) and returns them."""
        return self._drain(self._pending_monitors, out)

    def wait(self, timeout: float | None = None) -> bool:
        """Waits for the run and its reader to finish (for scripts and tests). False on timeout."""
        thread = self._reader_thread
        if thread is not None:
            thread.join(timeout)
            if thread.is_alive():
                return False
        self._join_threads()
        return True

    # Workers ----------------------------------------------------------------

    def _drain(self, queue: deque, out: list | None) -> list:
        with self._lock:
            items = list(queue)
            queue.clear()
        if out is not None:
            out.extend(items)
        return items

    def _reader_thread_main(self) -> None:
        process = self._process
        assert process is not None and process.stdout is not None
        handle = process.stdout
        while True:
            try:
                data = handle.read(4096)
            except (OSError, ValueError):
                break
            if not data:
                break
            self._append_output(data)
        exit_code = process.wait()
        elapsed = time.monotonic() - self._start_time

        if self._stop_requested:
            final_state = SolverState.Cancelled
        elif exit_code == 0:
            final_state = SolverState.Finished
        else:
            final_state = SolverState.Failed

        with self._lock:
            if self._partial_line:
                self._finish_line(bytes(self._partial_line))
                self._partial_line = bytearray()
            self._progress.state = final_state
            # Windows exit codes are unsigned (C++ prints them with %lu).
            self._progress.exit_code = exit_code
            self._progress.elapsed_s = elapsed
            if final_state == SolverState.Finished and self._progress.end_t > 0.0:
                self._progress.sim_t = self._progress.end_t
            if final_state == SolverState.Cancelled:
                summary = ("-- cancelled by user after %.1f s (solver terminated; the last "
                           "output file may be incomplete)" % elapsed)
            else:
                shown_code = exit_code & 0xFFFFFFFF if sys.platform == "win32" else exit_code
                summary = "-- solver exited with code %d after %.1f s" % (shown_code, elapsed)
            self._pending_log.append(LogLine(
                summary, COLOR_FINISHED if final_state == SolverState.Finished else COLOR_NOT_FINISHED))
            self._state = final_state
        try:
            handle.close()
        except OSError:
            pass

    def _append_output(self, data: bytes) -> None:
        with self._lock:
            for byte in data:
                if byte == 0x0D:  # '\r'
                    continue
                if byte == 0x0A:  # '\n'
                    self._finish_line(bytes(self._partial_line))
                    self._partial_line = bytearray()
                else:
                    self._partial_line.append(byte)

    def _finish_line(self, raw: bytes) -> None:
        """Strips ANSI escapes (keeping the colour), updates progress, queues the line.

        Caller holds the lock.
        """
        line = raw.decode("utf-8", errors="replace")
        clean_parts: list[str] = []
        color = self._current_color
        i = 0
        n = len(line)
        while i < n:
            if line[i] == "\x1b" and i + 1 < n and line[i + 1] == "[":
                j = i + 2
                code = 0
                while j < n and line[j].isdigit():
                    code = code * 10 + int(line[j])
                    j += 1
                if j < n and line[j] == "m":
                    self._current_color = ansi_code_to_color(code)
                    if not clean_parts:
                        color = self._current_color
                    i = j + 1
                    continue
            clean_parts.append(line[i])
            i += 1
        clean = "".join(clean_parts)
        progress = self._progress

        # Progress: "Step <n> t=<t>" lines (indented by the solver logger), plus
        # the final success marker.
        stripped = clean.lstrip(" ")
        first_char = len(clean) - len(stripped) if stripped else -1
        if first_char >= 0 and clean.startswith("Step ", first_char):
            progress.step = _atoi(clean, first_char + 5)
            t_pos = clean.find("t=", first_char)
            if t_pos >= 0:
                progress.sim_t = _atof(clean, t_pos + 2)

            # DETAILED verbosity adds physical quantities to the step line; feed
            # them to the live monitors.
            h_min = _value_after(clean, "h_min=")
            if math.isfinite(h_min):
                row = MonitorRow(step=progress.step, t=progress.sim_t, h_min=h_min,
                                 torque=_value_after(clean, "| M="))
                temperature_pos = clean.find("T=[")
                if temperature_pos >= 0:
                    value, end = _strtod(clean, temperature_pos + 3)
                    row.t_min = value
                    if end < len(clean) and clean[end] == ",":
                        row.t_max = _atof(clean, end + 1)
                force_pos = clean.find("F=(")
                if force_pos >= 0:
                    value, end = _strtod(clean, force_pos + 3)
                    row.force_x = value
                    if end < len(clean) and clean[end] == ",":
                        row.force_y = _atof(clean, end + 1)
                self._pending_monitors.append(row)
        # Steady runs: "Outer iter=K | h_min=.. | M=.. Nm | cav=.." after every outer
        # iteration, so the monitor moves while the load balance converges.
        if first_char >= 0 and clean.startswith("Outer iter=", first_char):
            self._pending_monitors.append(MonitorRow(
                outer=True, step=_atoi(clean, first_char + 11), h_min=_value_after(clean, "h_min="),
                torque=_value_after(clean, "| M="), cavitated=_value_after(clean, "cav=")))
        if "finished successfully" in clean and progress.end_t > 0.0:
            progress.sim_t = progress.end_t

        self._pending_log.append(LogLine(clean, color))

    def _diagnostics_thread_main(self) -> None:
        """Tails diagnostics.csv while the solver runs: new bytes every 300 ms, complete rows only."""
        csv_path = self._spec.diagnostics_csv
        if not csv_path:
            return
        offset = 0
        carry = b""
        header_skipped = False

        def parse_pending(chunk: bytes) -> None:
            nonlocal carry, header_skipped
            carry += chunk
            *rows, carry = carry.split(b"\n")
            for raw in rows:
                row = raw.decode("utf-8", errors="replace").rstrip("\r")
                if not row:
                    continue
                if not header_skipped:
                    header_skipped = True
                    if row.startswith("step,"):
                        continue
                # Columns: step,time,outer_iters,flag_flips,max_theta_change,converged,
                # liquid_mass,liquid_boundary_flux,inlet_mass_source,clamp_mass_liquid,
                # liquid_residual,gas_mass,gas_boundary_flux,clamp_mass_gas,gas_residual,
                # cavitated_fraction
                cells = row.split(",")
                if cells and cells[-1] == "":
                    cells.pop()  # std::getline drops one trailing empty cell
                values = [_atof(cell) if cell else 0.0 for cell in cells]
                if len(values) < 16:
                    continue
                diag = DiagRow(step=int(values[0]), time=values[1], outer_iters=int(values[2]),
                               flag_flips=int(values[3]), max_theta_change=values[4],
                               converged=values[5] != 0.0, liquid_mass=values[6],
                               liquid_boundary_flux=values[7], inlet_mass_source=values[8],
                               liquid_residual=values[10], gas_residual=values[14],
                               cavitated_fraction=values[15])
                with self._lock:
                    self._progress.last_residual = diag.liquid_residual
                    self._pending_diag.append(diag)

        while self._state == SolverState.Running:
            try:
                with open(csv_path, "rb") as file:
                    file.seek(0, os.SEEK_END)
                    size = file.tell()
                    if size < offset:  # truncated: a fresh run reuses the file
                        offset = 0
                        carry = b""
                        header_skipped = False
                    if size > offset:
                        file.seek(offset)
                        chunk = file.read(size - offset)
                        offset += len(chunk)
                        parse_pending(chunk)
            except OSError:
                pass
            for _ in range(6):
                if self._state != SolverState.Running:
                    break
                time.sleep(0.05)

    def _join_threads(self) -> None:
        for thread in (self._reader_thread, self._diag_thread):
            if thread is not None and thread.is_alive() and thread is not threading.current_thread():
                thread.join()

    def __del__(self) -> None:
        try:
            self.cancel()
        except Exception:
            pass
