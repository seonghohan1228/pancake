"""Run monitor window (port of src/gui/run_monitor.cpp).

The stage in plain words, progress, elapsed time, queue, the exact command,
live plots (minimum film, force residual, friction torque, cavitated area;
motion.csv for transient runs) and the live refresh of the Results field views
from the solver's snapshots. motion.csv is tailed on a worker thread; the UI
thread only drains parsed lines.

`RunMonitorWindow(app, parent)` builds the widgets once inside `parent` (the
"Run monitor" window GuiApp docks); GuiApp calls `frame()` every frame.
"""

from __future__ import annotations

import math
import os
import threading
import time
from pathlib import Path

import dearpygui.dearpygui as dpg

from . import run_control, theme, ui_widgets
from .case_model import ShaftPosition
from .result_data import CsvTable, ReloadGuard, kUnitFilm, kUnitTorque, scaled, unit_of
from .results_tabs import PlotAxes, add_disabled_text, finite_or_nan, font_size, has_points, series_theme
from .run_control import _atof
from .solver_runner import to_string
from .units import UnitFamily, to_display


class CsvTailer:
    """Follows a growing CSV file: polls every 0.5 s and hands over complete new lines.

    A file whose modification time equals `stale_time` (left by an earlier run) is ignored.
    """

    def __init__(self) -> None:
        self._thread: threading.Thread | None = None
        self._stop = threading.Event()
        self._lock = threading.Lock()
        self._header = ""
        self._lines: list[str] = []
        self._reset = False

    def start(self, path: Path, stale_time: float | None) -> None:
        """Starts tailing `path` (stops a previous tail)."""
        self.stop()
        with self._lock:
            self._header = ""
            self._lines = []
            self._reset = True
        self._stop.clear()
        self._thread = threading.Thread(target=self._run, args=(Path(path), stale_time), daemon=True,
                                        name="motion_csv_tail")
        self._thread.start()

    def stop(self) -> None:
        """Stops the worker thread."""
        self._stop.set()
        if self._thread is not None:
            self._thread.join()
            self._thread = None

    def drain(self, table: CsvTable) -> CsvTable:
        """Moves the lines read so far into `table`; returns a new table when the file started over."""
        with self._lock:
            if self._reset:
                table = CsvTable()
                self._reset = False
            if not table.headers and self._header:
                table.set_header(self._header)
            if not table.headers:
                return table
            for line in self._lines:
                table.add_row(line)
            self._lines = []
        return table

    def _run(self, path: Path, stale_time: float | None) -> None:
        offset = 0
        partial = ""
        have_header = fresh = False
        while not self._stop.is_set():
            try:
                if not fresh and path.exists():
                    fresh = os.path.getmtime(path) != stale_time
                if fresh:
                    with open(path, "rb") as file:
                        file.seek(0, os.SEEK_END)
                        size = file.tell()
                        if size < offset:  # rewritten from the start
                            offset = 0
                            partial = ""
                            have_header = False
                            with self._lock:
                                self._header = ""
                                self._lines = []
                                self._reset = True
                        if size > offset:
                            file.seek(offset)
                            chunk = file.read(size - offset)
                            offset += len(chunk)
                            partial += chunk.decode("utf-8", errors="replace")
                            complete, header = [], ""
                            while "\n" in partial:
                                line, partial = partial.split("\n", 1)
                                line = line.rstrip("\r")
                                if not line:
                                    continue
                                if not have_header:
                                    header = line
                                    have_header = True
                                else:
                                    complete.append(line)
                            with self._lock:
                                if header:
                                    self._header = header
                                self._lines.extend(complete)
            except OSError:
                pass
            self._stop.wait(0.5)


def duration_text(seconds: float) -> str:
    """Elapsed time as "M min SS s" or "H h MM min"."""
    total = int(max(seconds, 0.0))
    if total >= 3600:
        return "%d h %02d min" % (total // 3600, (total // 60) % 60)
    return "%d min %02d s" % (total // 60, total % 60)


class _Row:
    """One subplot row: a line (NaN points skipped by ImPlot) with markers so the
    first iterations (one or two points) are visible too."""

    def __init__(self, parent, y_label: str, x_label: str | None, log_y: bool):
        self.axes = PlotAxes(parent, x_label=x_label or "", y_label=y_label, x_ticks=x_label is not None,
                             log_y=log_y, empty_text="Waiting for data", no_title=True)
        self.line = dpg.add_line_series([], [], parent=self.axes.y_axis)
        self.count = -1
        self.last: tuple[float, float] | None = None
        self.y_label = y_label

    def set(self, x: list[float], y: list[float], y_label: str) -> None:
        """New data (skipped when the length and label did not change)."""
        n = min(len(x), len(y))
        if n == self.count and y_label == self.y_label and n > 0 and self.last == (x[n - 1], y[n - 1]):
            return
        self.count = n
        self.last = (x[n - 1], y[n - 1]) if n else None
        if y_label != self.y_label:
            self.y_label = y_label
            dpg.configure_item(self.axes.y_axis, label=y_label)
        data = has_points(x, y)
        self.axes.set_has_data(data)
        dpg.bind_item_theme(self.line, series_theme(dpg.mvLineSeries, theme.ACCENT, 1.5,
                                                    marker=dpg.mvPlotMarker_Circle,
                                                    marker_size=0.0 if n > 60 else 2.5, marker_weight=0.0))
        dpg.set_value(self.line, [finite_or_nan(x[:n]), finite_or_nan(y[:n])] if data else [[], []])


class RunMonitorWindow:
    """Contents of the "Run monitor" window."""

    def __init__(self, app, parent):
        self.app = app
        self.parent = parent
        # MonitorUi of run_monitor.cpp
        self.job_key = ""
        self.transient = False
        self.log_cursor = 0
        self.eq_iteration: list[float] = []
        self.eq_residual: list[float] = []
        self.motion_tailer = CsvTailer()
        self.motion = CsvTable()
        self.follow_live = True
        self.last_live_check = -10.0
        self.last_snapshot: Path | None = None
        self.last_pvd_time: float | None = None
        self.reload = ReloadGuard()

        muted = theme.text_color_theme(theme.MUTED)
        self.root = dpg.add_group(parent=parent)
        # Idle: no run active.
        self.idle = dpg.add_group(parent=self.root)
        add_disabled_text("No run active.", parent=self.idle)
        self.last_run = add_disabled_text("", parent=self.idle, show=False)
        self.queued = add_disabled_text("", parent=self.idle, show=False)
        # Active run.
        self.active = dpg.add_group(parent=self.root, show=False)
        row = dpg.add_group(horizontal=True, parent=self.active)
        self.stage = dpg.add_text("", parent=row)
        self.job_label = add_disabled_text("", parent=row)
        self.progress = dpg.add_progress_bar(default_value=0.0, width=-1, parent=self.active)
        self.progress_help = ui_widgets.item_tooltip(self.progress, "")
        row = dpg.add_group(horizontal=True, parent=self.active)
        self.elapsed = dpg.add_text("", parent=row)
        self.queue_text = add_disabled_text("", parent=row)
        cancel = dpg.add_button(label="Cancel", small=True, parent=row, callback=lambda: self.app.cancel_all())
        ui_widgets.item_tooltip(cancel, "Stop the running solver and clear the queue.")
        row = dpg.add_group(horizontal=True, parent=self.active)
        add_disabled_text("Command", parent=row)
        self.command = dpg.add_text("", wrap=0, parent=row)
        mono = theme.fonts().mono
        if mono is not None:
            dpg.bind_item_font(self.command, mono)
        row = dpg.add_group(horizontal=True, parent=self.active)
        copy = dpg.add_button(label="Copy command", small=True, parent=row, callback=self._copy_command)
        ui_widgets.item_tooltip(copy, "Runs the same case from a terminal.")
        live = dpg.add_checkbox(label="Show live fields in Results", default_value=True, parent=row,
                                callback=lambda s, v: setattr(self, "follow_live", bool(v)))
        ui_widgets.item_tooltip(live, "Load the newest field output into the Results window while the run goes on.")
        self.refresh_note = dpg.add_text("", parent=self.active)
        dpg.bind_item_theme(self.refresh_note, muted)

        # Live plots (the last run stays visible after it ends).
        self.plots_parent = dpg.add_group(parent=self.root)
        self.subplots = None
        self.rows: list[_Row] = []
        self.layout_key: tuple | None = None

    def _copy_command(self, sender=None, app_data=None, user_data=None) -> None:
        job = self.app.active_job
        if job is None:
            return
        dpg.set_clipboard_text(self.app.command_line_for(job.config_file, job.cores))
        self.app.set_status("Command copied.")

    # -- per-frame update ------------------------------------------------------------

    def refresh(self) -> None:
        """Nothing to do: `frame()` pulls the state every frame."""

    def frame(self) -> None:
        """Follows the active job: parsed series, live field views, the widgets and plots."""
        app = self.app
        self.reload.poll(app.loader.busy(), app.loader.revision(), app.steps, app.selected_step, app.grid,
                         app.loader.load_step)
        job = app.active_job

        # New job: reset the parsed series and start tailing its motion.csv.
        key = f"{job.config_file}|{app.active_started_at}" if job is not None else ""
        if key != self.job_key:
            self.job_key = key
            if job is not None:
                self.eq_iteration = []
                self.eq_residual = []
                self.log_cursor = 0
                for i in range(len(app.log) - 1, -1, -1):
                    if app.log[i].text.startswith("> "):
                        self.log_cursor = i
                        break
                self.last_snapshot = None
                self.last_pvd_time = None
                self.transient = job.config.get("solution_mode") == "TRANSIENT"
                if self.transient:
                    motion = Path(job.output_dir) / "motion.csv"
                    stale = os.path.getmtime(motion) if motion.exists() else None
                    self.motion = CsvTable()
                    self.motion_tailer.start(motion, stale)
                else:
                    self.motion_tailer.stop()
                    self.motion = CsvTable()
            else:
                self.motion = self.motion_tailer.drain(self.motion)
                self.motion_tailer.stop()
        if job is not None and self.transient:
            self.motion = self.motion_tailer.drain(self.motion)

        # Force residual of the load balance from "Equilibrium iter=K R_F=..." lines.
        self.log_cursor = min(self.log_cursor, len(app.log))
        if job is not None:
            while self.log_cursor < len(app.log):
                line = app.log[self.log_cursor].text
                self.log_cursor += 1
                pos = line.find("Equilibrium iter=")
                if pos < 0:
                    continue
                rf = line.find("R_F=", pos)
                if rf < 0:
                    continue
                self.eq_iteration.append(_atof(line[pos + 17:]))
                self.eq_residual.append(abs(_atof(line[rf + 4:])))

        self._follow_live_fields(job)
        self._update_header(job)
        self._update_plots()

    def _follow_live_fields(self, job) -> None:
        """Live field views: newest steady snapshot, or the growing transient output."""
        app = self.app
        now = time.monotonic()
        if job is None or not self.follow_live or now - self.last_live_check < 1.0 or app.loader.busy():
            return
        self.last_live_check = now
        output_dir = Path(job.output_dir)
        if not self.transient:
            newest = None
            try:
                for entry in os.scandir(output_dir / "iterations"):
                    if entry.is_dir() and (newest is None or entry.name > newest.name):
                        newest = Path(entry.path)
            except OSError:
                newest = None
            if (newest is not None and newest != self.last_snapshot
                    and ((newest / "results.pvd").exists() or (newest / "flat" / "results.pvd").exists())):
                self.last_snapshot = newest
                app.shown_record = -1
                app.selected_step = -1
                self.reload.arm(app.loader.revision(), app.grid)
                run_control.of(app).request_scan(newest)
        else:
            pvd = output_dir / "flat" / "results.pvd"
            if not pvd.exists():
                pvd = output_dir / "results.pvd"
            try:
                mtime = os.path.getmtime(pvd)
            except OSError:
                return
            if mtime != self.last_pvd_time:
                self.last_pvd_time = mtime
                app.shown_record = -1
                app.selected_step = -1
                run_control.of(app).request_scan(output_dir)

    def _update_header(self, job) -> None:
        app = self.app
        if job is None:
            dpg.configure_item(self.active, show=False)
            dpg.configure_item(self.idle, show=True)
            if app.records:
                last = app.records[-1]
                self._set(self.last_run, "Last run: %s, %s after %s." % (
                    last.job.label, to_string(last.outcome), duration_text(last.duration_s)))
            dpg.configure_item(self.last_run, show=bool(app.records))
            self._set(self.queued, "Queued: %d" % len(app.queue))
            dpg.configure_item(self.queued, show=bool(app.queue))
            return
        dpg.configure_item(self.idle, show=False)
        dpg.configure_item(self.active, show=True)
        progress = app.progress
        load_balance = not self.transient and job.model.position == ShaftPosition.LoadBalance
        self._set(self.stage, "Stage: %s" % (app.stage_text or "Starting"))
        self._set(self.job_label, "(%s)" % job.label)
        if self.transient and progress.end_t > 0.0:
            fraction = min(max(progress.sim_t / progress.end_t, 0.0), 1.0)
            overlay = "t = %.4g of %.4g s (%.0f %%)" % (progress.sim_t, progress.end_t, fraction * 100.0)
            help_text = "Simulated time of the transient run."
        elif load_balance:
            max_iterations = max(1, job.model.convergence.outer_max_iterations)
            iteration = int(self.eq_iteration[-1]) if self.eq_iteration else 0
            fraction = min(max(iteration / max_iterations, 0.0), 1.0)
            overlay = "Load balance iteration %d of at most %d" % (iteration, max_iterations)
            help_text = ("The bar counts against the maximum number of iterations, an upper bound: a run usually "
                         "converges well before it.")
        else:
            fraction = 0.0
            overlay = "Iterating until the residuals fall below the tolerances"
            help_text = "Fixed shaft position: no fixed number of iterations is known in advance."
        dpg.set_value(self.progress, fraction)
        dpg.configure_item(self.progress, overlay=overlay)
        self.progress_help.set(help_text)
        self._set(self.elapsed, "Elapsed %s" % duration_text(progress.elapsed_s))
        self._set(self.queue_text, "|  %d job(s) queued" % len(app.queue))
        self._set(self.command, app.command_line_for(job.config_file, job.cores))
        interval = job.config.get_int("steady_output_interval")
        if self.transient:
            note = "Field views refresh at every field output."
        elif interval > 0:
            note = "Field views refresh every %d outer iterations." % interval
        else:
            note = "Field views appear when the run ends."
        self._set(self.refresh_note, note)

    @staticmethod
    def _set(item, text: str) -> None:
        if dpg.get_value(item) != text:
            dpg.set_value(item, text)

    def _build_plots(self, layout: tuple, height: int) -> None:
        """(Re)creates the subplot rows for a layout: ("transient",) or ("steady", transient_x)."""
        dpg.delete_item(self.plots_parent, children_only=True)
        self.rows = []
        if layout[0] == "motion":
            specs = [("h_min", None, False), ("Ecc. ratio", None, False), ("Torque", None, False),
                     ("Cav. area [%]", "Time [s]", False)]
        else:
            transient = layout[1]
            x_label = "Time [s]" if transient else "Outer iteration"
            specs = [("h_min", None, False)]
            if not transient:
                specs.append(("Force resid.", None, True))
            specs += [("Torque", None, False), ("Cav. area [%]", x_label, False)]
        self.subplots = dpg.add_subplots(len(specs), 1, parent=self.plots_parent, width=-1, height=height,
                                         link_all_x=True, no_title=True)
        for y_label, x_label, log_y in specs:
            self.rows.append(_Row(self.subplots, y_label, x_label, log_y))

    def _update_plots(self) -> None:
        app = self.app
        units = app.settings.unit_choices  # GuiApp::units()
        hu = unit_of(units, kUnitFilm, UnitFamily.SmallLength)
        tu = unit_of(units, kUnitTorque, UnitFamily.Torque)
        h_label = f"h_min [{hu.label}]"
        t_label = f"Torque [{tu.label}]"
        try:
            window_h = dpg.get_item_rect_size(self.parent)[1]
            top = dpg.get_item_state(self.plots_parent).get("pos") or (0, 0)
            free = window_h - top[1] - 12.0
        except Exception:
            free = 0.0
        height = int(max(320.0, free))

        motion_time = self.motion.column("time_s")
        if self.transient and motion_time:
            layout = ("motion",)
        else:
            layout = ("live", self.transient)
        if layout != self.layout_key or (self.subplots is not None
                                         and abs(dpg.get_item_configuration(self.subplots)["height"] - height) > 2):
            if layout != self.layout_key:
                self.layout_key = layout
                self._build_plots(layout, height)
            else:
                dpg.configure_item(self.subplots, height=height)

        if layout[0] == "motion":
            column = self.motion.column
            h = scaled(column("h_min_m"), hu) if column("h_min_m") else []
            torque = scaled(column("friction_torque_Nm"), tu) if column("friction_torque_Nm") else []
            cavitated = [v * 100.0 for v in column("cavitated_fraction")] if column("cavitated_fraction") else []
            ecc = list(column("eccentricity_ratio") or [])
            for row, y, label in zip(self.rows, (h, ecc, torque, cavitated),
                                     (h_label, "Ecc. ratio", t_label, "Cav. area [%]")):
                row.set(list(motion_time), y, label)
            return

        # Steady: one point per outer iteration ("Outer iter" lines). The end-of-run
        # step line (step 0) would sit apart from them on the shared x axis, so it is
        # left out when outer rows exist; older solvers fall back to step lines.
        outer_rows = not self.transient and any(r.outer for r in app.monitors)
        mx, mh, mt, dx, dc = [], [], [], [], []
        for r in app.monitors:
            if outer_rows != r.outer:
                continue
            mx.append(r.t if self.transient else float(r.step))
            mh.append(to_display(hu, r.h_min))
            mt.append(to_display(tu, r.torque))
            if outer_rows:
                dx.append(float(r.step))
                dc.append(r.cavitated * 100.0)
        if not outer_rows:
            for r in app.diagnostics:
                dx.append(r.time if self.transient else float(r.step))
                dc.append(r.cavitated_fraction * 100.0)
        rows = iter(self.rows)
        next(rows).set(mx, mh, h_label)
        if not self.transient:
            next(rows).set(self.eq_iteration, self.eq_residual, "Force resid.")
        next(rows).set(mx, mt, t_label)
        next(rows).set(dx, dc, "Cav. area [%]")

    def shutdown(self) -> None:
        """Stops the motion.csv tail (call when the GUI closes)."""
        self.motion_tailer.stop()
