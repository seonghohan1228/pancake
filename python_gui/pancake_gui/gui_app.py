"""Application shell (port of src/gui/gui_app.hpp/.cpp).

GuiApp owns all application state (no globals) and builds every window. The
platform part (viewport, DPI, frame loop, PNG capture) lives in __main__.py.

Data flow: panels edit `case` (engineer inputs) and call `mark_changed()`.
`refresh_derived()` then maps the case to `config` (case_model.to_config, onto
the loaded file's config so values the GUI does not show are kept), validates
it with the solver (`pancake --check`, via case_status.compute_status) and
recomputes the estimates and the workflow status lights. Run is enabled only
when every setup node is green. The config file is the only case format:
saving a loaded case patches its text (config_text_patch.patch_config_text).

Retained mode: windows are built once in `build_ui()`. Any state change calls
`request_refresh()`; the next `frame()` pushes the state into every window
(`refresh()` of each window object). `frame()` runs once per rendered frame
for the work ImGui does every frame in C++ (polling the solver, layout that
depends on window sizes, the screenshot series).

Hook points for the run / results windows (run_control.py, run_monitor.py,
results_window.py, batch.py) are marked "HOOK" below. Each is created as
``X(app, parent)`` and may define ``refresh()`` (called after state changes)
and ``frame()`` (called every frame). When a module is missing, a placeholder
text is shown instead so the app still starts.
"""

from __future__ import annotations

import ctypes
import functools
import importlib
import math
import os
import sys
import time
import traceback
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import dearpygui.dearpygui as dpg

from . import theme, ui_widgets as ui, win_util
from .angle_reference import AngleZero, angle_zero_name
from .case_model import (AnalysisType, CaseModel, LoadFormat, LoadTableBody, case_meta, from_config,
                         new_case_template, read_gui_meta, to_config)
from .case_status import Light, Node, NodeStatus, StatusInputs, compute_status, node_name
from .case_status import ready_to_run as status_ready_to_run
from .config_text_patch import new_config_text, patch_config_text
from .estimates import Estimates, compute_estimates, set_machine_cores
from .fluid_library import FluidLibrary, FluidPair
from .key_results import KeyResults
from .settings import AppPaths, UserSettings
from .solver_config import SimulationConfig, SolverNotFound, find_solver

try:  # owned by the run/results port
    from .solver_runner import LogLine, SolverProgress, SolverRunner, SolverState
except ImportError:  # pragma: no cover - lands in parallel
    @dataclass
    class LogLine:  # type: ignore[no-redef]
        """One log line with an optional colour (0..255 RGBA)."""
        text: str = ""
        color: tuple | None = None
    SolverProgress = SolverRunner = SolverState = None  # type: ignore[assignment]
try:
    from .results import ResultsLoader
except ImportError:  # pragma: no cover
    ResultsLoader = None  # type: ignore[assignment]

CONFIG_FILTER = "Case files (*.txt)\0*.txt\0All files\0*.*\0"

# Fixed ids of the window contents (the `parent` each window object builds into).
# The C++ window names map to these: focus one with `app.focus_window(tag)`.
WORKFLOW_WINDOW = 1_000_001
CASE_SETUP_WINDOW = 1_000_002
LIVE_VIEW_WINDOW = 1_000_003
RESULTS_WINDOW = 1_000_004
RUN_MONITOR_WINDOW = 1_000_005
BATCH_WINDOW = 1_000_006
SOLVER_LOG_WINDOW = 1_000_007
STATUS_BAR_WINDOW = 1_000_008
FLUID_LIBRARY_WINDOW = 1_000_009
# Fixed ids of the docked host windows: Dear PyGui names a window "###<id>" in the
# layout file, so fixed ids keep a saved layout valid across versions.
WORKFLOW_DOCK = 1_000_011
CASE_SETUP_DOCK = 1_000_012
LIVE_VIEW_DOCK = 1_000_013
RESULTS_DOCK = 1_000_014   # Results | Run monitor | Sweep / batch
SOLVER_LOG_DOCK = 1_000_015

# Dock space of Dear PyGui's main-viewport dock (DockSpaceOverViewport) and its host window.
_DOCKSPACE_ID = 0x08BD597D
_DOCKSPACE_WINDOW_ID = 0x1BBC0F80

LOG_COLOR_ERROR = (200, 60, 60, 255)
LOG_COLOR_NOTE = (160, 110, 10, 255)
LOG_COLOR_INFO = (110, 116, 128, 255)


# ===========================================================================
# Run bookkeeping (gui_app.hpp)
# ===========================================================================

@dataclass
class RunJob:
    """One solver launch: a config file on disk plus what the GUI needs to label it."""

    label: str = ""                       # e.g. "gas on", "load 2500 N"
    group: str = ""                       # "single", "comparison", or a batch id
    config_file: Path = field(default_factory=Path)
    output_dir: Path = field(default_factory=Path)  # absolute
    cores: int = 1
    model: CaseModel = field(default_factory=CaseModel)   # case as run
    config: SimulationConfig = field(default_factory=SimulationConfig)  # config as run
    saturation_pressure: float = 0.0      # Pa, for the gas-release check
    sweep_value: float = 0.0              # batch: the swept input (SI)
    # Two-step thermal route: the isothermal transient queued when this thermal
    # steady job finishes, at its mean film temperature.
    followup: CaseModel | None = None


@dataclass
class RunRecord:
    """A finished (or failed) run and its key results."""

    job: RunJob = field(default_factory=RunJob)
    outcome: Any = None                   # solver_runner.SolverState
    exit_code: int = 0
    duration_s: float = 0.0
    started_at: str = ""                  # HH:MM:SS
    command: str = ""                     # exact command line
    converged: bool = False               # solver reported convergence
    results_ready: bool = False           # key results parsed from the last step
    results_error: str = ""
    results: KeyResults = field(default_factory=KeyResults)
    solver_version: str = ""              # first log line of the run ("pancake 1.0.0 (...)")


@dataclass
class CaptureRequest:
    """Screen-region PNG capture handshake with the frame loop (max_x <= 0: whole window)."""

    min_x: float = 0.0
    min_y: float = 0.0
    max_x: float = 0.0
    max_y: float = 0.0
    path: Path = field(default_factory=Path)


@dataclass
class LoadRow:
    """One parsed row of the transient load table."""

    abscissa: float
    a: float
    b: float


# ===========================================================================
# Docked windows with their own tab strip
# ===========================================================================

@dataclass
class Page:
    """One tab of a DockWindow: the label and the id of its content (a child window)."""

    label: str
    tag: int
    scrollbar: bool = True
    show_flag: str | None = None   # GuiApp flag that shows the tab (closable, e.g. "show_batch")


class DockWindow:
    """A window of the dock layout whose tab strip is drawn by the GUI.

    Dear PyGui draws ImGui's dock-node title bars before it applies the theme,
    so they would come out dark in the light theme. The layout file therefore
    hides ImGui's tab bar (NoTabBar) and this class draws the same strip
    (window-menu glyph, tabs, selected-tab overline) in theme colours. Several
    C++ windows sharing one dock node (Results | Run monitor | Sweep / batch)
    become pages of one DockWindow; a click on a tab shows its page.
    """

    def __init__(self, app, tag: int, pages: list[Page]):
        self.app = app
        self.tag = tag
        self.pages = pages
        self.selected = 0
        self.key = None
        self.hits: list[tuple[float, float, int, bool]] = []  # (x0, x1, page index, is close button)
        self.was_visible = {page.tag: self._page_visible(page) for page in pages}
        scale = theme.dpi_scale()
        self.height = int(round(ui.font_size() + 8.0 * scale))
        dpg.add_window(label=pages[0].label, tag=tag, no_close=True, no_collapse=True, no_scrollbar=True,
                       no_scroll_with_mouse=True)
        dpg.bind_item_theme(tag, theme.style_theme("dock_host", [(dpg.mvStyleVar_WindowPadding, (0.0, 0.0)),
                                                                 (dpg.mvStyleVar_ItemSpacing, (0.0, 0.0))]))
        self.strip = dpg.add_drawlist(100, self.height, parent=tag)
        with dpg.item_handler_registry() as handlers:
            dpg.add_item_clicked_handler(callback=lambda: self._clicked())
        dpg.bind_item_handler_registry(self.strip, handlers)
        page_theme = theme.style_theme("dock_page", [(dpg.mvStyleVar_WindowPadding, (10.0 * scale, 10.0 * scale)),
                                                     (dpg.mvStyleVar_ItemSpacing, (8.0 * scale, 6.0 * scale))])
        for index, page in enumerate(pages):
            dpg.add_child_window(tag=page.tag, parent=tag, border=False, always_use_window_padding=True,
                                 no_scrollbar=not page.scrollbar, show=index == 0)
            dpg.bind_item_theme(page.tag, page_theme)

    def _page_visible(self, page: Page) -> bool:
        return page.show_flag is None or bool(getattr(self.app, page.show_flag))

    def select(self, tag) -> bool:
        """Shows the page `tag` and focuses the window; False when the page is not here."""
        for index, page in enumerate(self.pages):
            if page.tag == tag:
                if page.show_flag and not getattr(self.app, page.show_flag):
                    setattr(self.app, page.show_flag, True)
                    self.was_visible[page.tag] = True
                self.selected = index
                self._show_selected()
                dpg.focus_item(self.tag)
                return True
        return False

    def _show_selected(self) -> None:
        for index, page in enumerate(self.pages):
            ui.show(page.tag, index == self.selected)

    def _clicked(self) -> None:
        mouse_x = dpg.get_mouse_pos(local=False)[0] - dpg.get_item_rect_min(self.strip)[0]
        for x0, x1, index, close in self.hits:
            if x0 <= mouse_x < x1:
                page = self.pages[index]
                if close and page.show_flag:
                    setattr(self.app, page.show_flag, False)
                    self.app.request_refresh()
                else:
                    self.selected = index
                    self._show_selected()
                self.key = None
                return

    def frame(self) -> None:
        """Follows closable pages and redraws the strip when its look changes."""
        for index, page in enumerate(self.pages):
            visible = self._page_visible(page)
            if visible and not self.was_visible[page.tag]:
                self.selected = index          # a window that appears comes to the front
                dpg.focus_item(self.tag)
            self.was_visible[page.tag] = visible
        if not self._page_visible(self.pages[self.selected]):
            self.selected = 0
        self._show_selected()

        width = int(dpg.get_item_rect_size(self.tag)[0])
        if width <= 0:
            return
        focused = dpg.get_item_state(self.tag).get("focused", False) or \
            dpg.get_item_state(self.pages[self.selected].tag).get("focused", False)
        visible = tuple(index for index, page in enumerate(self.pages) if self._page_visible(page))
        key = (width, focused, visible, self.selected)
        if key == self.key:
            return
        self.key = key
        self._draw(width, focused, visible)

    def _draw(self, width: int, focused: bool, visible: tuple[int, ...]) -> None:
        """Strip background, window-menu glyph and tabs (ImGui's docked tab bar)."""
        dl = self.strip
        scale = theme.dpi_scale()
        font = ui.font_size()
        h = self.height
        dpg.configure_item(dl, width=width, height=h)
        dpg.delete_item(dl, children_only=True)
        background = theme.rgba255(theme.BG2 if focused else theme.BG1)
        dpg.draw_rectangle((0, 0), (width, h), color=background, fill=background, parent=dl)
        ink = theme.rgba255(theme.TEXT)
        # Window-menu button: a bar over a down triangle.
        cx, cy = 8.0 * scale + 0.5 * font, 0.5 * h
        half = 0.28 * font
        dpg.draw_rectangle((cx - half, cy - 0.36 * font), (cx + half, cy - 0.26 * font), color=ink, fill=ink,
                           parent=dl)
        dpg.draw_triangle((cx - half, cy - 0.12 * font), (cx + half, cy - 0.12 * font), (cx, cy + 0.28 * font),
                          color=ink, fill=ink, parent=dl)
        self.hits = []
        x = 8.0 * scale + font + 7.0 * scale
        padding = 8.0 * scale
        overline = 3.0 * scale
        rounding = 3.0 * scale
        for index in visible:
            page = self.pages[index]
            selected = index == self.selected
            closable = page.show_flag is not None
            text_w = ui.text_width(page.label)
            w = text_w + 2 * padding + ((padding + 6.0 * scale + font) if closable else 0.0)
            if selected:
                fill = theme.FIELD if focused else theme.BG0
            else:
                fill = theme.BG2 if focused else theme.BG2
            fill255 = theme.rgba255(fill)
            dpg.draw_rectangle((x, 1.0), (x + w, h + rounding + 1.0), color=fill255, fill=fill255, rounding=rounding,
                               parent=dl)
            if selected:
                line = theme.rgba255(theme.ACCENT if focused else theme.ACCENT_DIM)
                dpg.draw_rectangle((x + 1.0, 1.0), (x + w - 1.0, 1.0 + overline), color=line, fill=line, parent=dl)
            dpg.draw_text((x + padding, 0.5 * (h - font) + 1.0), page.label, color=ink, size=font, parent=dl)
            if closable and selected:
                bx = x + w - padding - 0.5 * font
                by = 0.5 * h + 1.0
                r = 0.22 * font
                dpg.draw_line((bx - r, by - r), (bx + r, by + r), color=ink, thickness=1.0, parent=dl)
                dpg.draw_line((bx - r, by + r), (bx + r, by - r), color=ink, thickness=1.0, parent=dl)
                self.hits.append((bx - 0.5 * font, bx + 0.5 * font, index, True))
            self.hits.append((x, x + w, index, False))
            x += w + 6.0 * scale


# ===========================================================================
# Screenshot series (user guide figures)
# ===========================================================================
#
# Steps: each setup node, then the fluid library, the batch window and the
# results. Each step selects a screen, waits a few frames for layout, then
# captures the whole window into <dir>/NN_<name>.png.

@dataclass(frozen=True)
class ScreenStep:
    """One screen of the screenshot series."""

    name: str
    node: int            # Node value to select
    live_tab: int        # live view tab
    fluid_library: bool
    batch: bool
    advanced: bool = False  # panel with its Advanced settings open


SCREENS = (
    ScreenStep("geometry", 0, 0, False, False), ScreenStep("fluid", 1, 0, False, False),
    ScreenStep("operating", 2, 0, False, False), ScreenStep("boundaries", 3, 0, False, False),
    ScreenStep("mesh", 4, 1, False, False), ScreenStep("solution", 5, 0, False, False),
    ScreenStep("results", 6, 0, False, False), ScreenStep("fluid_library", 1, 0, True, False),
    ScreenStep("batch", 0, 0, False, True), ScreenStep("run_monitor", 5, 0, False, False),
    ScreenStep("results_polar", 6, 0, False, False), ScreenStep("results_units", 6, 0, False, False),
    ScreenStep("geometry_advanced", 0, 0, False, False, True),
    ScreenStep("fluid_advanced", 1, 0, False, False, True),
    ScreenStep("operating_advanced", 2, 0, False, False, True),
    ScreenStep("boundaries_advanced", 3, 0, False, False, True),
    ScreenStep("mesh_advanced", 4, 1, False, False, True),
    ScreenStep("solution_advanced", 5, 0, False, False, True),
    ScreenStep("boundaries_feed", 3, 0, False, False, False),
)
FRAMES_PER_SCREEN = 12


# ===========================================================================
# Helpers
# ===========================================================================

def read_text(path: Path) -> str:
    """File text as read (line endings kept)."""
    with open(path, "rb") as file:
        return file.read().decode("utf-8", errors="replace")


def write_text(path: Path, text: str) -> str:
    """Writes `text` byte-exact (no newline translation); returns an error or ""."""
    try:
        with open(path, "wb") as file:
            file.write(text.encode("utf-8"))
    except OSError:
        return "cannot write " + str(path)
    return ""


def portable_path(path: Path | None, base_dir: Path | None, case_dir: Path) -> Path | None:
    """A file path as a case at `case_dir` should store it: relative to the case when
    on the same drive, so a copied or moved case folder keeps working. `base_dir` is
    the folder a relative `path` was relative to until now."""
    if path is None or str(path) == "":
        return path
    absolute = Path(path)
    if not absolute.is_absolute():
        if base_dir is None:
            return path
        absolute = base_dir / path
    # Only paths of this machine (with a drive) are rebased; others are kept as text.
    if not absolute.drive or absolute.drive.lower() != case_dir.drive.lower():
        return path
    try:
        return Path(os.path.relpath(os.path.normpath(absolute), os.path.normpath(case_dir)))
    except ValueError:
        return path


def machine_cores() -> tuple[int, int]:
    """(physical cores, hardware threads) of this computer; (0, n) when unknown."""
    logical = os.cpu_count() or 0
    if sys.platform != "win32":
        return 0, logical
    try:
        kernel32 = ctypes.windll.kernel32
        length = ctypes.c_uint32(0)
        relation_processor_core = 0
        kernel32.GetLogicalProcessorInformationEx(relation_processor_core, None, ctypes.byref(length))
        buffer = ctypes.create_string_buffer(length.value)
        if not length.value or not kernel32.GetLogicalProcessorInformationEx(
                relation_processor_core, buffer, ctypes.byref(length)):
            return 0, logical
        data = buffer.raw
        physical = threads = 0
        offset = 0
        while offset < length.value:
            size = int.from_bytes(data[offset + 4:offset + 8], "little")
            group_count = int.from_bytes(data[offset + 30:offset + 32], "little")
            physical += 1
            for g in range(group_count):
                start = offset + 32 + 16 * g   # GROUP_AFFINITY array, 16 bytes each
                threads += bin(int.from_bytes(data[start:start + 8], "little")).count("1")
            offset += size if size > 0 else length.value
        return physical, threads or logical
    except (AttributeError, OSError):
        return 0, logical


# ===========================================================================
# GuiApp
# ===========================================================================

class GuiApp:
    """All application state and the main windows of the pancake GUI.

    Members keep the C++ names without the trailing underscore (`case_` is
    `case`). Exceptions, because Python has one namespace per object: the
    loaded fluid pair (`pair_` in C++) is `current_pair`, since `pair()` is the
    method returning it when loaded.
    """

    def __init__(self):
        # Wired by __main__.py before init().
        self.paths = AppPaths()
        self.settings = UserSettings()
        self.fonts = theme.Fonts()
        self.wants_exit = False
        # Command line: case to open at start, and the screenshot-series folder.
        self.startup_case: Path | None = None
        self.startup_screenshots: Path | None = None
        self.startup_run = False              # --run: run the opened case, write key results
        # --run result for the process exit code: 0 finished and converged, 1 failed or not
        # runnable, 4 not converged (as pancake.exe); the message names the cause.
        self.scripted_exit_code = 0
        self.scripted_message = ""
        self.startup_fluids: Path | None = None  # --fluids: fluid directory for this session only
        self.startup_solver: Path | None = None  # --solver: pancake executable for this session
        self.pending_capture: CaptureRequest | None = None

        # Case
        self.case = CaseModel()                      # engineer inputs (edited by panels)
        self.loaded_case: CaseModel | None = None    # as read from the file; None = new case
        self.base_config = SimulationConfig()        # config read from the file, or the template
        self.base_text = ""                          # file text as read; empty = new case
        self.case_path: Path | None = None           # None = unsaved
        self.dirty = False
        self.hidden_keys: list[str] = []             # settings in the file the GUI does not show
        self.load_notes: list[str] = []              # what could not be represented

        # Derived state, refreshed by refresh_derived().
        self.config = SimulationConfig()             # to_config(case)
        self.estimates = Estimates()
        self.status: list[NodeStatus] = [NodeStatus() for _ in Node]
        self.allow_out_of_range = False              # user accepted an out-of-table state

        # Fluid library
        self.library = FluidLibrary()
        self.pair_ids: list[str] = []
        self.current_pair = FluidPair()              # C++ pair_
        self.pair_ok = False
        self.pair_error = ""

        # Transient load table: parsed rows for the plot and checks.
        self.load_rows: list[LoadRow] = []
        self.load_table_ok = True
        self.load_table_error = ""

        # UI state shared between windows
        self.selected_node = Node.Geometry
        self.advanced = [False] * len(Node)          # per-panel Advanced toggle
        self.angle_zero = AngleZero.MaxFilm
        self.live_view_tab = 0                       # 0 geometry, 1 mesh
        self.highlighted_zone = -1                   # boundary zone lit in the live views
        self.comparison_mode = False                 # Run launches gas on + gas off
        self.show_fluid_library = False
        self.show_batch = False
        self.show_settings = False
        self.show_about = False
        self.reset_layout = False
        self.status_message = ""
        self.status_message_until = 0.0

        # Run control (state used by run_control.py / run_monitor.py)
        self.runner = SolverRunner() if SolverRunner else None
        self.progress = SolverProgress() if SolverProgress else None
        self.log: list[LogLine] = []
        self.diagnostics: list = []
        self.monitors: list = []
        self.queue: deque[RunJob] = deque()
        self.active_job: RunJob | None = None
        self.active_started_at = ""
        self.records: list[RunRecord] = []           # every finished run this session
        self.result_tasks: list = []                 # (record index, future) of key-result parsing
        self.stage_text = ""                         # plain-words stage of the active run
        self.show_thermal_transient_dialog = False
        self.thermal_transient_confirmed = False

        # Screenshots of every screen for the user guide.
        self.screenshot_step = -1
        self.screenshot_frame = 0
        self.screenshot_results_tab = -1     # results tab a screenshot step selects (-1: leave)
        self.screenshot_units_popup = False  # screenshot step with the Units popup open
        self.screenshot_zone_popup = -1      # screenshot step with this boundary zone's values open
        self.screenshot_dir: Path | None = None
        self.exit_after_screenshots = False  # --screenshots: quit when done
        # --run: 0 idle, 1 waiting to start, 2 running, 3 done.
        self.scripted_run_state = 0

        # Results browsing state (results_window.py)
        self.loader = ResultsLoader() if ResultsLoader else None
        self.loader_revision_seen = 0
        self.steps: list = []
        self.grid = None
        self.results_error = ""
        self.results_dir: Path | None = None
        self.selected_step = -1                      # -1 = latest
        self.loaded_step_file: Path | None = None    # step file last requested from the loader
        self.shown_record = -1                       # index into records shown in Results

        # Windows (built in build_ui)
        self.views_stale = True
        self.solver_cache: tuple[Path | None, str] | None = None
        self.windows: dict[str, Any] = {}            # window objects with refresh()/frame()
        self.hooks: dict[str, Any] = {}              # run/results window objects (HOOK)
        self.shadows: ui.WindowShadows | None = None
        self.menu: dict[str, Any] = {}
        self._modals_to_center: list[tuple[Any, int]] = []
        self._log_shown = 0
        self._log_scroll_pending = 0
        self._status_key: tuple | None = None

    # =======================================================================
    # Small accessors (inline in gui_app.hpp)
    # =======================================================================

    def scripted(self) -> bool:
        """Scripted session (--run or --screenshots): reads the user's settings and layout
        but never writes them, so a test run leaves the user's GUI as it was."""
        return self.startup_run or self.startup_screenshots is not None

    def solver_running(self) -> bool:
        """True while a solver process runs."""
        return bool(self.runner and self.runner.running())

    def ready_to_run(self) -> bool:
        """True when every setup node is green."""
        return status_ready_to_run(self.status)

    def pair(self) -> FluidPair | None:
        """The case's fluid pair when it loaded, else None."""
        return self.current_pair if self.pair_ok else None

    def units(self) -> dict[str, int]:
        """Display-unit choices (persisted)."""
        return self.settings.unit_choices

    def request_refresh(self) -> None:
        """Marks every window for a refresh in the next frame (any state change)."""
        self.views_stale = True

    def focus_window(self, tag) -> None:
        """Brings a docked window (RESULTS_WINDOW, RUN_MONITOR_WINDOW, ...) to the front
        (ImGui::SetWindowFocus("Results") in C++)."""
        for dock in getattr(self, "docks", []):
            if dock.select(tag):
                return
        if dpg.does_item_exist(tag):
            dpg.focus_item(tag)

    # =======================================================================
    # Lifecycle
    # =======================================================================

    def init(self) -> None:
        """Loads settings-dependent state, the fluid library and the start case."""
        physical, logical = machine_cores()
        set_machine_cores(physical, logical)
        self.angle_zero = AngleZero(max(0, min(4, self.settings.angle_zero)))
        self.refresh_pairs()

        start = self.startup_case
        if start is None and self.settings.last_config:
            start = win_util.utf8_to_path(self.settings.last_config)
        if start is not None and Path(start).exists():
            self.load_case(Path(start))
        else:
            self.new_case()
        if self.startup_run:
            self.scripted_run_state = 1  # screenshots, if requested, follow the run
        elif self.startup_screenshots is not None:
            self.screenshot_dir = self.startup_screenshots
            self.exit_after_screenshots = True
            self.start_screenshot_series()

    def shutdown(self) -> None:
        """Persists settings (interactive sessions only) and stops the solver."""
        if self.runner:
            self.runner.cancel()
        self.settings.angle_zero = self.angle_zero.value
        if not self.scripted():
            self.settings.save(self.paths.settings_file)

    def capture_finished(self, ok: bool, message: str) -> None:
        """Called by the frame loop after a PNG capture."""
        self.set_status(("Saved " + message) if ok else ("PNG export failed: " + message))

    def frame(self) -> None:
        """Per-frame work (GuiApp::draw in C++ minus what retained widgets do by themselves)."""
        self.process_runner_events()
        self.poll_loader()
        self.poll_result_tasks()

        if self.views_stale:
            self.views_stale = False
            self.refresh_views()
        for window in list(self.windows.values()) + list(self.hooks.values()):
            frame = getattr(window, "frame", None)
            if frame:
                self._guarded(frame)
        for dock in getattr(self, "docks", []):
            dock.frame()
        self.update_menus()
        self.update_status_bar()
        self.update_log_window()
        self.update_modals()
        if self.shadows:
            self.shadows.update()

        if 0 < self.scripted_run_state < 3:
            self.advance_scripted_run()
        if self.screenshot_step >= 0:
            self.advance_screenshot_series()

    def refresh_views(self) -> None:
        """Pushes the current state into every window."""
        for window in list(self.windows.values()) + list(self.hooks.values()):
            refresh = getattr(window, "refresh", None)
            if refresh:
                self._guarded(refresh)
        if dpg.does_item_exist(FLUID_LIBRARY_WINDOW):
            ui.show(FLUID_LIBRARY_WINDOW, self.show_fluid_library)

    def _guarded(self, function) -> None:
        """Runs a window callback; an exception goes to the solver log instead of ending the app."""
        try:
            function()
        except Exception as error:  # noqa: BLE001 - a broken window must not stop the GUI
            message = "GUI error in %s: %s" % (getattr(function, "__qualname__", "?"), error)
            if not self.log or self.log[-1].text != message:
                self.log.append(LogLine(message, LOG_COLOR_ERROR))
                traceback.print_exc()

    # =======================================================================
    # Solver discovery
    # =======================================================================

    def solver_path(self) -> Path | None:
        """The pancake executable the GUI uses (None when not found)."""
        return self.discover_solver()[0]

    def discover_solver(self) -> tuple[Path | None, str]:
        """(solver path, where it was found). HOOK: run_control may provide it."""
        hook = getattr(self.hooks.get("run_control"), "discover_solver", None)
        if hook:
            result = hook()
            if isinstance(result, tuple):
                return result
            return (Path(result) if result else None), ""
        override = self.startup_solver or (self.settings.solver_path or None)
        key = str(override)
        if self.solver_cache is None or self.solver_cache[1] != key:
            try:
                path = find_solver(override)
            except SolverNotFound:
                path = None
            self.solver_cache = (path, key)
        path = self.solver_cache[0]
        if path is None:
            return None, ""
        source = "command line" if self.startup_solver else ("settings" if self.settings.solver_path
                                                               else "found automatically")
        return path, source

    # =======================================================================
    # Case files
    # =======================================================================

    def mark_changed(self) -> None:
        """Call after every edit of `case`: marks dirty and refreshes derived state."""
        self.dirty = True
        self.refresh_derived()

    def refresh_derived(self) -> None:
        """Maps the case to the config, recomputes estimates and status lights."""
        if self.case.fluid_pair != self.current_pair.id or (not self.pair_ok and not self.pair_error):
            self.select_pair(self.case.fluid_pair)
        self.config = to_config(self.case, self.pair(), self.base_config, self.loaded_case)
        if self.case_path is not None:
            self.config.source = self.case_path
        self.estimates = compute_estimates(self.case, self.pair())

        inputs = StatusInputs(model=self.case, pair=self.pair(), pair_error=self.pair_error,
                              estimates=self.estimates, config=self.config, solver=self.solver_path(),
                              allow_out_of_range=self.allow_out_of_range,
                              load_table_found=self.load_table_ok, load_table_error=self.load_table_error)
        record = self.shown_record
        if self.solver_running():
            inputs.results_light = Light.Idle
            inputs.results_reason = "Running."
        elif 0 <= record < len(self.records):
            r = self.records[record]
            if SolverState is not None and r.outcome == SolverState.Failed:
                inputs.results_light = Light.Red
                inputs.results_reason = "The last run failed; see the solver log."
            elif not r.converged:
                inputs.results_light = Light.Yellow
                inputs.results_reason = "The last run did not converge; results are not reliable."
            else:
                inputs.results_light = Light.Green
                inputs.results_reason = "Results of the last run."
        self.status = compute_status(inputs)
        self.request_refresh()

    def new_case(self) -> None:
        """Starts a new, unsaved case from the template."""
        self.case = CaseModel()
        if self.pair_ids:
            self.case.fluid_pair = self.pair_ids[0]
        self.loaded_case = None
        solver = self.solver_path()
        self.base_config = new_case_template(solver) if solver else SimulationConfig()
        self.base_text = ""
        self.case_path = None
        self.hidden_keys = []
        self.load_notes = []
        self.allow_out_of_range = False
        self.reload_load_table()
        self.refresh_derived()
        self.dirty = False
        self.set_status("New case." if solver else "New case. The solver was not found; set it in Settings.")

    def open_case_dialog(self) -> None:
        """Asks for a case file and opens it."""
        picked = win_util.open_file_dialog(CONFIG_FILTER)
        if picked:
            self.load_case(picked)

    def load_case(self, path: Path) -> None:
        """Opens a case file: parses it with the solver and reads the case back."""
        path = Path(path)
        solver = self.solver_path()
        try:
            text = read_text(path)
        except OSError as error:
            self.log.append(LogLine("Case file: cannot read %s (%s)" % (path, error), LOG_COLOR_ERROR))
            self.set_status("Cannot open " + str(path))
            return
        if solver is None:
            self.log.append(LogLine("Case file: the solver (pancake.exe) was not found; set it in Settings.",
                                    LOG_COLOR_ERROR))
            self.set_status("Cannot open " + str(path))
            return
        try:
            cfg = SimulationConfig.load(path, solver)
        except ValueError as error:
            self.log.append(LogLine("Case file: " + str(error), LOG_COLOR_ERROR))
            self.set_status("Cannot open " + str(path))
            return

        meta = read_gui_meta(text)
        # Pair: from the GUI metadata, else the library folder whose table this config uses.
        pair_id = meta.get("fluid_pair", "")
        table = cfg.get_path("solution_table_file")
        if not pair_id and table is not None:
            if not table.is_absolute():
                table = path.parent / table
            pair_id = self.library.find_by_table(table)
        self.select_pair(pair_id)

        read = from_config(cfg, meta, self.pair(), solver)
        self.case = read.model
        if not self.case.fluid_pair:
            self.case.fluid_pair = pair_id
        self.loaded_case = _copy_case(self.case)
        self.base_config = cfg
        self.base_text = text
        same_case = self.case_path is not None and Path(path) == self.case_path
        self.case_path = path
        self.hidden_keys = list(read.hidden_keys)
        self.load_notes = list(read.notes)
        if not same_case:
            self.allow_out_of_range = False  # keep it across a re-save
            # Notes once per opened case, not again on every save (a save reloads the file).
            for note in self.load_notes:
                self.log.append(LogLine("Case note: " + note, LOG_COLOR_NOTE))
            if self.hidden_keys:
                keys = ", ".join(self.hidden_keys[:4])
                if len(self.hidden_keys) > 4:
                    keys += ", ..."
                # Information, not a problem: the file is saved and run as written.
                self.log.append(LogLine("Kept as written in the file (no GUI control): " + keys +
                                        ". Saving keeps " + ("it." if len(self.hidden_keys) == 1 else "them."),
                                        LOG_COLOR_INFO))
        if not pair_id and cfg.get("solution_table_file"):
            self.log.append(LogLine("The fluid table of this case (" + cfg.get("solution_table_file") +
                                    ") is not in the fluid directory. Choose a pair to run it here.",
                                    LOG_COLOR_NOTE))
        self.settings.last_config = win_util.path_to_utf8(path)
        self.reload_load_table()
        self.refresh_derived()
        self.dirty = False
        self.set_status("Opened " + win_util.path_to_utf8(path))

    def write_case_file(self, model: CaseModel, path: Path, output_dir: Path) -> str:
        """Writes `model` as a config file (new text, or patched when it is the loaded
        case). Used by Run, comparison and batch. Returns an error message or ""."""
        path = Path(path)
        cfg = to_config(model, self.pair(), self.base_config, self.loaded_case)
        # File paths relative to the case file, rebased from the loaded case's folder.
        # Absolute folders: a relative path only rebases correctly between two absolute folders.
        from_dir = Path(self.case_path).resolve().parent if self.case_path else None
        to_dir = path.resolve().parent
        for key in ("solution_table_file", "load_table_file", "viscosity_table_file", "solubility_table_file",
                    "density_table_file", "viscosity_composition_file"):
            value = cfg.get_path(key)
            if value is not None:
                rebased = portable_path(value, from_dir, to_dir)
                cfg.set_path(key, rebased)
        try:
            relative = os.path.relpath(Path(output_dir).resolve(), to_dir)
            cfg.set("output_dir", Path(relative).as_posix())
        except ValueError:
            cfg.set("output_dir", win_util.path_to_utf8(output_dir))
        meta = case_meta(model)
        text = (new_config_text(cfg, meta) if not self.base_text
                else patch_config_text(self.base_text, self.base_config, cfg, meta))
        return write_text(path, text)

    def save_case(self, save_as: bool) -> bool:
        """Saves the case (asks for a file when unsaved or Save as)."""
        target = self.case_path
        if save_as or target is None:
            target = win_util.save_file_dialog(CONFIG_FILTER, "txt", "case.txt")
            if not target:
                return False
        error = self.write_case_file(self.case, target, self.output_dir_for(target))
        if error:
            self.set_status("Save failed: " + error)
            return False
        # The saved file becomes the base: later saves patch it.
        self.load_case(target)
        self.set_status("Saved " + win_util.path_to_utf8(target))
        return True

    def duplicate_case(self) -> None:
        """Saves a copy of the case under a new name and opens the copy."""
        suggestion = "case_copy.txt" if self.case_path is None else self.case_path.stem + "_copy.txt"
        target = win_util.save_file_dialog(CONFIG_FILTER, "txt", suggestion,
                                           initial_dir=self.case_path.parent if self.case_path else None)
        if not target:
            return
        error = self.write_case_file(self.case, target, self.output_dir_for(target))
        if error:
            self.set_status("Duplicate failed: " + error)
            return
        self.load_case(target)
        self.set_status("Duplicated as " + win_util.path_to_utf8(target))

    def output_dir_for(self, config_file: Path) -> Path:
        """Results folder of a case file: <folder>/<stem>_results."""
        config_file = Path(config_file)
        return config_file.parent / (config_file.stem + "_results")

    # =======================================================================
    # Fluid library
    # =======================================================================

    def fluid_root(self) -> Path:
        """Fluid directory: --fluids, the setting, fluids/ next to the program, else
        fluids/ next to the solver or in the repository."""
        if self.startup_fluids:
            return Path(self.startup_fluids)
        if self.settings.fluid_dir:
            return win_util.utf8_to_path(self.settings.fluid_dir)
        default = win_util.executable_dir() / "fluids"
        if default.is_dir():
            return default
        solver = self.solver_path()
        candidates = []
        if solver is not None:
            candidates.append(solver.parent / "fluids")
        candidates.append(Path(__file__).resolve().parent.parent.parent / "fluids")
        for candidate in candidates:
            if candidate.is_dir():
                return candidate
        return default

    def refresh_pairs(self) -> None:
        """Re-reads the list of pairs in the fluid directory."""
        self.library.set_root(self.fluid_root())
        self.pair_ids = self.library.list()
        self.request_refresh()

    def select_pair(self, pair_id: str) -> None:
        """Loads a pair into `current_pair` (pair_ok / pair_error tell the outcome)."""
        self.pair_ok = False
        self.pair_error = ""
        self.current_pair = FluidPair()
        self.current_pair.id = pair_id
        if not pair_id:
            return
        loaded, error = self.library.load(pair_id)
        if loaded is not None and not error:
            self.current_pair = loaded
            self.current_pair.id = pair_id
            self.pair_ok = True
        else:
            self.pair_error = error or "cannot load the pair"

    def reload_load_table(self) -> None:
        """Parses the transient load table (abscissa, a, b per row) for the plot and checks."""
        self.load_rows = []
        self.load_table_ok = True
        self.load_table_error = ""
        file = self.case.load_table.file
        if self.case.analysis != AnalysisType.Transient or not file or str(file) == "":
            return
        file = Path(file)
        if not file.is_absolute() and self.case_path is not None:
            file = self.case_path.parent / file
        try:
            lines = file.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            self.load_table_ok = False
            self.load_table_error = "file not found (" + win_util.path_to_utf8(file) + ")"
            return
        for line in lines:
            if not line or line[0] == "#":
                continue
            for separator in ",;\t":
                line = line.replace(separator, " ")
            cells = line.split()
            try:
                row = LoadRow(float(cells[0]), float(cells[1]), float(cells[2]))
            except (IndexError, ValueError):
                continue  # header or text line
            self.load_rows.append(row)
        if len(self.load_rows) < 2:
            self.load_table_ok = False
            self.load_table_error = "fewer than two numeric rows"

    def mean_load_direction(self) -> tuple[bool, float]:
        """(known, direction in deg) of the mean load on the shaft from the load table.

        A table of bearing loads (as the solver reads it) puts the opposite load on the shaft.
        Used by the live views for the shaft position estimate.
        """
        sum_x = sum_y = 0.0
        for row in self.load_rows:
            if self.case.load_table.format == LoadFormat.MagnitudeDirection:
                sum_x += row.a * math.cos(math.radians(row.b))
                sum_y += row.a * math.sin(math.radians(row.b))
            else:
                sum_x += row.a
                sum_y += row.b
        sum_x *= self.case.load_table.scale
        sum_y *= self.case.load_table.scale
        if math.hypot(sum_x, sum_y) <= 0.0:
            return False, self.case.load_direction_deg
        to_shaft = 0.0 if self.case.load_table.applies_to == LoadTableBody.Shaft else 180.0
        return True, math.degrees(math.atan2(sum_y, sum_x)) + to_shaft

    # =======================================================================
    # Run control: HOOK into run_control.py (GuiApp members of run_control.cpp)
    # =======================================================================

    def _run_hook(self, name: str, *args, default=None):
        """Calls `name` on the run_control object when it provides it."""
        function = getattr(self.hooks.get("run_control"), name, None)
        if function is None:
            return default
        return function(*args)

    def start_run(self) -> None:
        """Runs the current case (or the gas on / gas off pair in comparison mode)."""
        if self._run_hook("start_run", default=False) is False and "run_control" not in self.hooks:
            self.set_status("Running is not available yet (run_control.py missing).")

    def cancel_all(self) -> None:
        """Stops the running case and drops any queued runs."""
        self._run_hook("cancel_all")

    def command_line_for(self, config: Path | None, cores: int) -> str:
        """Exact command line for a config and core count (Copy command)."""
        result = self._run_hook("command_line_for", config, cores)
        if result is not None:
            return result
        solver = self.solver_path()
        command = '"%s" -c "%s"' % (solver or "pancake.exe", config)
        return ('mpiexec -n %d ' % cores + command) if cores > 1 else command

    def process_runner_events(self) -> None:
        """Drains solver output and advances the run queue."""
        self._run_hook("process_runner_events")

    def poll_loader(self) -> None:
        """Takes finished result scans / grids from the loader."""
        self._run_hook("poll_loader")

    def poll_result_tasks(self) -> None:
        """Takes key results parsed off the UI thread."""
        self._run_hook("poll_result_tasks")

    def advance_scripted_run(self) -> None:
        """--run: starts the case, waits for it, writes gui_key_results.json."""
        if "run_control" not in self.hooks:
            self.scripted_run_state = 3
            self.wants_exit = self.startup_screenshots is None
            return
        self._run_hook("advance_scripted_run")

    def latest_record(self, group: str) -> int:
        """Index of the latest record of a group, or -1."""
        for index in range(len(self.records) - 1, -1, -1):
            if self.records[index].job.group == group:
                return index
        return -1

    def export_case_report(self, html: Path) -> bool:
        """HTML case report of the run shown in Results (case_report.py)."""
        from .case_report import export_case_report
        return export_case_report(self, html)

    # =======================================================================
    # Shell: windows, menus, layout, status bar, log, modals
    # =======================================================================

    def build_ui(self) -> None:
        """Creates every window once (C++ draw order) and the menu bar."""
        from .dialog_fluid_library import FluidLibraryDialog
        from .view_geometry import LiveViewWindow
        from .workflow_tree import CaseSetupWindow, WorkflowWindow

        self.build_menu_bar()
        # Docked windows in the C++ default layout (see DockWindow for why the tab strip is drawn here).
        self.docks = [
            DockWindow(self, WORKFLOW_DOCK, [Page("Workflow", WORKFLOW_WINDOW)]),
            DockWindow(self, CASE_SETUP_DOCK, [Page("Case setup", CASE_SETUP_WINDOW)]),
            DockWindow(self, LIVE_VIEW_DOCK, [Page("Live view", LIVE_VIEW_WINDOW, scrollbar=False)]),
            DockWindow(self, RESULTS_DOCK, [Page("Results", RESULTS_WINDOW), Page("Run monitor", RUN_MONITOR_WINDOW),
                                            Page("Sweep / batch", BATCH_WINDOW, show_flag="show_batch")]),
            DockWindow(self, SOLVER_LOG_DOCK, [Page("Solver log", SOLVER_LOG_WINDOW, scrollbar=False)]),
        ]
        with dpg.window(label="##statusbar", tag=STATUS_BAR_WINDOW, no_title_bar=True, no_close=True,
                        no_scrollbar=True, no_collapse=True, no_move=True, no_saved_settings=False):
            pass
        dpg.bind_item_theme(STATUS_BAR_WINDOW, theme.style_theme(
            "status_bar", [(dpg.mvStyleVar_WindowRounding, (0.0,)),
                           (dpg.mvStyleVar_WindowPadding, (10.0 * theme.dpi_scale(), 3.0 * theme.dpi_scale()))]))
        with dpg.window(label="Fluid library", tag=FLUID_LIBRARY_WINDOW, show=False, width=1000, height=650,
                        pos=(60, 60), no_docking=False, on_close=lambda: self._closed("show_fluid_library")):
            pass

        self.windows["workflow"] = WorkflowWindow(self, WORKFLOW_WINDOW)
        self.windows["case_setup"] = CaseSetupWindow(self, CASE_SETUP_WINDOW)
        self.windows["live_view"] = LiveViewWindow(self, LIVE_VIEW_WINDOW)
        # HOOK: run / results windows of the run-results port, in C++ draw() order.
        self.hooks["results_window"] = self._create_hook("results_window", RESULTS_WINDOW,
                                                         ("ResultsWindow",))
        self.hooks["run_monitor"] = self._create_hook("run_monitor", RUN_MONITOR_WINDOW,
                                                      ("RunMonitor", "RunMonitorWindow", "MonitorWindow"))
        self.build_log_window()
        self.hooks["batch"] = self._create_hook("batch", BATCH_WINDOW, ("BatchWindow", "Batch"))
        self.windows["fluid_library"] = FluidLibraryDialog(self, FLUID_LIBRARY_WINDOW)
        self.build_status_bar()
        self.build_modals()
        # HOOK: run control (run queue, thermal transient dialog); it builds its own modal windows.
        run_control = self._create_hook("run_control", None, ("RunControl",), placeholder=False)
        if run_control is not None:
            self.hooks["run_control"] = run_control
        else:
            self.hooks.pop("run_control", None)
        self.hooks = {key: value for key, value in self.hooks.items() if value is not None}

        self.shadows = ui.WindowShadows()
        for window in (FLUID_LIBRARY_WINDOW, self.settings_modal, self.about_modal):
            self.shadows.add(window)
        if "case_setup" in self.windows:
            self.shadows.add(self.windows["case_setup"].panels[Node.Boundaries].popup)

        with dpg.handler_registry():
            dpg.add_key_press_handler(dpg.mvKey_F5, callback=lambda: self._shortcut("run"))
            dpg.add_key_press_handler(dpg.mvKey_S, callback=lambda: self._shortcut("save"))
            dpg.add_key_press_handler(dpg.mvKey_O, callback=lambda: self._shortcut("open"))
        self.request_refresh()

    def _create_hook(self, module_name: str, parent, class_names: tuple[str, ...], placeholder: bool = True):
        """HOOK: creates ``module.<Class>(app, parent)`` of the run/results port.

        The first name of `class_names` that the module defines is used. When the
        module or class is missing (not ported yet) or fails, a placeholder text
        is shown in `parent` and None is returned.
        """
        problem = ""
        try:
            module = importlib.import_module("." + module_name, __package__)
            for name in class_names:
                factory = getattr(module, name, None)
                if factory is not None:
                    return factory(self, parent)
            problem = "%s.py has none of %s" % (module_name, ", ".join(class_names))
        except Exception as error:  # noqa: BLE001 - the app must start without these windows
            problem = "%s.py: %s" % (module_name, error)
            traceback.print_exc()
        if placeholder and parent is not None:
            ui.text(parent, "Not available yet (" + problem + ").", color=theme.MUTED, wrap=True)
        return None

    def _closed(self, flag: str) -> None:
        """A floating window was closed with its X: clear its show flag."""
        setattr(self, flag, False)
        self.request_refresh()

    def _shortcut(self, which: str) -> None:
        """F5 runs, Ctrl+S saves, Ctrl+O opens."""
        ctrl = dpg.is_key_down(dpg.mvKey_LControl) or dpg.is_key_down(dpg.mvKey_RControl)
        if which == "run":
            if self.ready_to_run() and not self.solver_running():
                self.start_run()
        elif which == "save" and ctrl:
            self.save_case(False)
        elif which == "open" and ctrl:
            self.open_case_dialog()

    # Menu bar ----------------------------------------------------------------

    def build_menu_bar(self) -> None:
        """File, Run, Results, View, Tools, Help."""
        m = self.menu
        with dpg.viewport_menu_bar():
            with dpg.menu(label="File"):
                dpg.add_menu_item(label="New case", callback=lambda: self.new_case())
                dpg.add_menu_item(label="Open case...", shortcut="Ctrl+O", callback=lambda: self.open_case_dialog())
                dpg.add_menu_item(label="Save", shortcut="Ctrl+S", callback=lambda: self.save_case(False))
                dpg.add_menu_item(label="Save as...", callback=lambda: self.save_case(True))
                dpg.add_menu_item(label="Duplicate case...", callback=lambda: self.duplicate_case())
                m["reload"] = dpg.add_menu_item(label="Reload from disk",
                                                callback=lambda: self.case_path and self.load_case(self.case_path))
                dpg.add_separator()
                dpg.add_menu_item(label="Exit", callback=lambda: setattr(self, "wants_exit", True))
            with dpg.menu(label="Run"):
                m["run"] = dpg.add_menu_item(label="Run", shortcut="F5", callback=lambda: self.start_run())
                m["cancel"] = dpg.add_menu_item(label="Cancel", callback=lambda: self.cancel_all())
                dpg.add_separator()
                dpg.add_menu_item(label="Sweep / batch...", callback=lambda: self._set_flag("show_batch", True))
                m["copy_command"] = dpg.add_menu_item(label="Copy command line", callback=self._copy_command)
            with dpg.menu(label="Results"):
                m["open_results"] = dpg.add_menu_item(
                    label="Open results folder", callback=lambda: self.results_dir and win_util.open_in_shell(
                        self.results_dir))
                m["paraview"] = dpg.add_menu_item(
                    label="Open in ParaView", callback=lambda: self.results_dir and win_util.open_in_shell(
                        self.results_dir / "results.pvd"))
            with dpg.menu(label="View"):
                m["fluid_library"] = dpg.add_menu_item(
                    label="Fluid library", check=True,
                    callback=lambda s, a: self._set_flag("show_fluid_library", bool(a)))
                m["batch"] = dpg.add_menu_item(label="Sweep / batch", check=True,
                                               callback=lambda s, a: self._set_flag("show_batch", bool(a)))
                with dpg.menu(label="Angle zero"):
                    m["angle_zero"] = {}
                    for zero in AngleZero:
                        m["angle_zero"][zero] = dpg.add_menu_item(
                            label=angle_zero_name(zero), check=True, user_data=zero,
                            callback=lambda s, a, u: self.set_angle_zero(u))
                dpg.add_separator()
                dpg.add_menu_item(label="Reset window layout", callback=lambda: self._reset_layout())
            with dpg.menu(label="Tools"):
                dpg.add_menu_item(label="Settings...", callback=lambda: self._set_flag("show_settings", True))
                dpg.add_menu_item(label="Save screenshots of every screen...", callback=self._screenshots_menu)
            with dpg.menu(label="Help"):
                dpg.add_menu_item(label="About", callback=lambda: self._set_flag("show_about", True))

    def _set_flag(self, flag: str, value: bool) -> None:
        setattr(self, flag, value)
        self.request_refresh()

    def set_angle_zero(self, zero: AngleZero) -> None:
        """Zero of every angle axis (View > Angle zero and the live view selector)."""
        self.angle_zero = zero
        self.settings.angle_zero = zero.value
        self.request_refresh()

    def _copy_command(self) -> None:
        if self.case_path is not None:
            win_util.set_clipboard_text(self.command_line_for(self.case_path, self.case.cores))

    def _screenshots_menu(self) -> None:
        target = win_util.save_file_dialog("PNG images (*.png)\0*.png\0", "png", "screens.png")
        if target:
            self.screenshot_dir = Path(target).parent
            self.start_screenshot_series()

    def _reset_layout(self) -> None:
        """Dear PyGui cannot rebuild the dock layout while running: the default
        layout is written when the GUI closes and used from the next start."""
        self.reset_layout = True
        self.set_status("The default window layout is used from the next start.")

    def update_menus(self) -> None:
        """Enabled and checked states of the menu items (every frame, as ImGui does)."""
        m = self.menu
        if not m:
            return
        ui.enable(m["reload"], self.case_path is not None)
        ui.enable(m["run"], self.ready_to_run() and not self.solver_running())
        ui.enable(m["cancel"], self.solver_running())
        ui.enable(m["copy_command"], self.case_path is not None)
        have = self.results_dir is not None and Path(self.results_dir).exists()
        ui.enable(m["open_results"], have)
        ui.enable(m["paraview"], have and (Path(self.results_dir) / "results.pvd").exists())
        ui.set_value_quiet(m["fluid_library"], self.show_fluid_library)
        ui.set_value_quiet(m["batch"], self.show_batch)
        for zero, item in m["angle_zero"].items():
            ui.set_value_quiet(item, zero == self.angle_zero)

    # Dock layout ---------------------------------------------------------------

    @staticmethod
    def default_layout_ini(width: float, height: float, menu_height: float, status_height: float) -> str:
        """imgui.ini text of the default dock layout (GuiApp::build_default_layout).

        Workflow left (19 %), Case setup over Live view in the middle (42 % of the
        rest, 56 % / 44 %), Results / Run monitor / Sweep over Solver log on the
        right (74 % / 26 %), and a thin node at the bottom for the status bar.
        Every node hides ImGui's own tab bar (NoTabBar): DockWindow draws it.
        """
        separator = 2.0
        dock_h = height - menu_height
        top_h = dock_h - status_height - separator
        left_w = round(0.19 * width)
        rest_w = width - left_w - separator
        middle_w = round(0.42 * rest_w)
        right_w = rest_w - middle_w - separator
        middle_top_h = round(0.56 * top_h)
        middle_bottom_h = top_h - middle_top_h - separator
        right_top_h = round(0.74 * top_h)
        right_bottom_h = top_h - right_top_h - separator

        def window(tag: int, dock: int, order: int) -> str:
            return "[Window][###%d]\nPos=0,0\nSize=100,100\nCollapsed=0\nDockId=0x%08X,%d\n\n" % (tag, dock, order)

        text = ""
        text += window(WORKFLOW_DOCK, 0x01, 0)
        text += window(CASE_SETUP_DOCK, 0x05, 0)
        text += window(LIVE_VIEW_DOCK, 0x06, 0)
        text += window(RESULTS_DOCK, 0x07, 0)
        text += window(SOLVER_LOG_DOCK, 0x08, 0)
        text += window(STATUS_BAR_WINDOW, 0x09, 0)
        w, h = int(width), int(dock_h)
        text += "[Docking][Data]\n"
        text += "DockSpace       ID=0x%08X Window=0x%08X Pos=0,%d Size=%d,%d Split=Y\n" % (
            _DOCKSPACE_ID, _DOCKSPACE_WINDOW_ID, int(menu_height), w, h)
        text += "  DockNode      ID=0x0000000A Parent=0x%08X SizeRef=%d,%d Split=X\n" % (_DOCKSPACE_ID, w, top_h)
        text += "    DockNode    ID=0x00000001 Parent=0x0000000A SizeRef=%d,%d NoTabBar=1\n" % (left_w, top_h)
        text += "    DockNode    ID=0x00000002 Parent=0x0000000A SizeRef=%d,%d Split=X\n" % (rest_w, top_h)
        text += "      DockNode  ID=0x00000003 Parent=0x00000002 SizeRef=%d,%d Split=Y\n" % (middle_w, top_h)
        text += "        DockNode ID=0x00000005 Parent=0x00000003 SizeRef=%d,%d NoTabBar=1\n" % (middle_w, middle_top_h)
        text += "        DockNode ID=0x00000006 Parent=0x00000003 SizeRef=%d,%d NoTabBar=1\n" % (middle_w, middle_bottom_h)
        text += "      DockNode  ID=0x00000004 Parent=0x00000002 SizeRef=%d,%d Split=Y\n" % (right_w, top_h)
        text += "        DockNode ID=0x00000007 Parent=0x00000004 SizeRef=%d,%d NoTabBar=1\n" % (right_w, right_top_h)
        text += ("        DockNode ID=0x00000008 Parent=0x00000004 SizeRef=%d,%d CentralNode=1 NoTabBar=1\n"
                 % (right_w, right_bottom_h))
        text += ("  DockNode      ID=0x00000009 Parent=0x%08X SizeRef=%d,%d NoTabBar=1 NoResize=1\n"
                 % (_DOCKSPACE_ID, w, int(status_height)))
        return text

    # Status bar --------------------------------------------------------------

    def build_status_bar(self) -> None:
        """Bottom line: first yellow/red reason of the setup or the run state; case path at the right."""
        parent = STATUS_BAR_WINDOW
        self.status_left = dpg.add_group(parent=parent, horizontal=True)
        self.status_dot = ui.status_dot(self.status_left, Light.Green)
        self.status_text = ui.text(self.status_left, "")
        self.status_tip = ui.item_tooltip(self.status_text, "")
        self.status_elapsed = ui.text(self.status_left, "", color=theme.MUTED, show=False)
        self.status_queued = ui.text(self.status_left, "", color=theme.MUTED, show=False)
        self.status_right = ui.text(parent, "", color=theme.MUTED, pos=(0, 0))
        self.status_right_tip = ui.item_tooltip(self.status_right, "")

    def update_status_bar(self) -> None:
        """Status bar text for this frame (message cut with "..." to fit, full text in a tooltip)."""
        if not dpg.does_item_exist(STATUS_BAR_WINDOW):
            return
        # First yellow/red reason of the setup, or the run state.
        message = ""
        light = Light.Green
        for node in list(Node)[:Node.Results.value]:
            status = self.status[node.value]
            if status.light == Light.Red or (status.light == Light.Yellow and light != Light.Red):
                if status.light == Light.Red or not message:
                    light = status.light
                    message = node_name(node) + ": " + (status.reasons[0] if status.reasons else "")
                if status.light == Light.Red:
                    break
        window_w = dpg.get_item_rect_size(STATUS_BAR_WINDOW)[0] or dpg.get_viewport_client_width()
        pad = 10.0 * theme.dpi_scale()
        running = self.solver_running()
        if running:
            ui.show(self.status_dot.drawlist, False)
            ui.set_text(self.status_text, "Running: " + self.stage_text, theme.ACCENT)
            elapsed = self.progress.elapsed_s if self.progress else 0.0
            ui.set_text(self.status_elapsed, "%.0f s" % elapsed)
            ui.show(self.status_elapsed, True)
            ui.set_text(self.status_queued, "(%d queued)" % len(self.queue))
            ui.show(self.status_queued, bool(self.queue))
            self.status_tip.set("")
        else:
            ui.show(self.status_dot.drawlist, True)
            ui.show(self.status_elapsed, False)
            ui.show(self.status_queued, False)
            if message:
                self.status_dot.set(light)
                # Leave room for the right-aligned text; cut the message with "...".
                room = (window_w - 2 * pad - ui.font_size() - 8.0) * 0.62
                shown = _cut_right(message, float(int(room)))
                ui.set_text(self.status_text, shown, ui.light_color(light))
                self.status_tip.set(message if shown != message else "")
            else:
                self.status_dot.set(Light.Green)
                ui.set_text(self.status_text, "Ready to run.", theme.OK)
                self.status_tip.set("")

        if self.status_message and time.monotonic() < self.status_message_until:
            right = self.status_message
        else:
            right = (win_util.path_to_utf8(self.case_path) if self.case_path else "unsaved case") + \
                (" *" if self.dirty else "")
        left_w = dpg.get_item_rect_size(self.status_left)[0]
        available = window_w - pad - left_w - 8.0 - 12.0
        right_shown = _cut_left(right, float(int(available)))
        ui.set_text(self.status_right, right_shown)
        self.status_right_tip.set(right if right_shown != right else "")
        width = ui.text_width(right_shown)
        x = max(pad + left_w + 8.0, window_w - width - 12.0)
        y = 3.0 * theme.dpi_scale()
        if tuple(dpg.get_item_pos(self.status_right)) != (int(x), int(y)):
            dpg.set_item_pos(self.status_right, (int(x), int(y)))

    def set_status(self, message: str) -> None:
        """Shows a message at the right of the status bar for 6 s."""
        self.status_message = message
        self.status_message_until = time.monotonic() + 6.0

    # Solver log ----------------------------------------------------------------

    def build_log_window(self) -> None:
        """Window "Solver log": Clear, Copy all and the log lines in the mono font."""
        parent = SOLVER_LOG_WINDOW
        with dpg.group(parent=parent, horizontal=True):
            dpg.add_button(label="Clear", small=True, callback=lambda: self.clear_log())
            dpg.add_button(label="Copy all", small=True, callback=lambda: win_util.set_clipboard_text(
                "".join(line.text + "\n" for line in self.log)))
        self.log_child = dpg.add_child_window(parent=parent, border=False, horizontal_scrollbar=True)
        if theme.fonts().mono is not None:
            dpg.bind_item_font(self.log_child, theme.fonts().mono)

    def clear_log(self) -> None:
        """Empties the solver log."""
        self.log.clear()

    def update_log_window(self) -> None:
        """Adds new log lines; keeps the view at the bottom while it was there."""
        if not hasattr(self, "log_child"):
            return
        # Dear PyGui updates the scroll range one frame after lines are added, so
        # keep pinning to the bottom for a few frames while following the log.
        if self._log_scroll_pending:
            self._log_scroll_pending -= 1
            dpg.set_y_scroll(self.log_child, dpg.get_y_scroll_max(self.log_child))
        if len(self.log) < self._log_shown:
            dpg.delete_item(self.log_child, children_only=True)
            self._log_shown = 0
        if len(self.log) == self._log_shown:
            return
        if self._log_scroll_pending:
            at_bottom = True  # still settling at the bottom; the user did not scroll
        else:
            at_bottom = dpg.get_y_scroll(self.log_child) >= dpg.get_y_scroll_max(self.log_child) - 20.0
        for line in self.log[self._log_shown:]:
            item = dpg.add_text(line.text, parent=self.log_child)
            color = _log_color(line.color)
            if color is not None:
                dpg.configure_item(item, color=color)
        self._log_shown = len(self.log)
        self._log_scroll_pending = 3 if at_bottom else 0

    # Modals --------------------------------------------------------------------

    def build_modals(self) -> None:
        """Settings and About dialogs."""
        font = ui.font_size()
        with dpg.window(label="Settings", modal=True, show=False, autosize=True, no_resize=True,
                        no_collapse=True, no_close=True, no_move=False) as self.settings_modal:
            dpg.add_text("Solver program (pancake.exe)")
            with dpg.group(horizontal=True):
                self.solver_input = dpg.add_input_text(hint="pancake.exe next to this program", width=int(font * 30))
                dpg.add_button(label="Browse...", callback=self._browse_solver)
            self.solver_found = ui.text(self.settings_modal, "")
            dpg.add_spacer(height=int(4 * theme.dpi_scale()))
            dpg.add_text("Fluid directory")
            self.fluid_dir_input = dpg.add_input_text(hint="fluids next to this program", width=int(font * 30))
            self.fluid_dir_now = ui.text(self.settings_modal, "", color=theme.MUTED)
            dpg.add_separator()
            with dpg.group(horizontal=True):
                ui.primary_button(dpg.last_container(), "OK", self._settings_ok, width=120)
                dpg.add_button(label="Cancel", width=120,
                               callback=lambda: dpg.configure_item(self.settings_modal, show=False))
        with dpg.window(label="About pancake", modal=True, show=False, autosize=True, no_resize=True,
                        no_collapse=True, no_close=True) as self.about_modal:
            dpg.add_text("pancake GUI 3.0 - journal bearings with refrigerant-oil mixtures")
            ui.text(self.about_modal, "Every case is a config file: pancake.exe -c <case.txt> reproduces it.",
                    color=theme.MUTED)
            ui.text(self.about_modal, "Dear PyGui + ImPlot, Python. Fonts: Roboto, JetBrains Mono.",
                    color=theme.MUTED)
            self.about_settings = ui.text(self.about_modal, "", color=theme.MUTED)
            dpg.add_button(label="Close", width=120, callback=lambda: dpg.configure_item(self.about_modal, show=False))

    def _browse_solver(self) -> None:
        picked = win_util.open_file_dialog("Programs (*.exe)\0*.exe\0" if sys.platform == "win32" else None)
        if picked:
            dpg.set_value(self.solver_input, win_util.path_to_utf8(picked))

    def _settings_ok(self) -> None:
        self.settings.solver_path = dpg.get_value(self.solver_input)
        self.settings.fluid_dir = dpg.get_value(self.fluid_dir_input)
        self.solver_cache = None
        if not self.scripted():
            self.settings.save(self.paths.settings_file)
        self.refresh_pairs()
        self.select_pair(self.case.fluid_pair)
        self.refresh_derived()
        dpg.configure_item(self.settings_modal, show=False)

    def update_modals(self) -> None:
        """Opens requested dialogs (centred on the viewport) and keeps their texts current."""
        if self.show_settings:
            self.show_settings = False
            dpg.set_value(self.solver_input, self.settings.solver_path)
            dpg.set_value(self.fluid_dir_input, self.settings.fluid_dir)
            self._open_modal(self.settings_modal)
        if self.show_about:
            self.show_about = False
            ui.set_text(self.about_settings, "Settings: " + win_util.path_to_utf8(self.paths.data_dir))
            self._open_modal(self.about_modal)
        if dpg.is_item_shown(self.settings_modal):
            override = dpg.get_value(self.solver_input).strip()
            try:
                solver = find_solver(override or None)
                source = "settings" if override else "found automatically"
                ui.set_text(self.solver_found, "Using %s (%s)" % (win_util.path_to_utf8(solver), source), theme.OK)
            except SolverNotFound:
                ui.set_text(self.solver_found, "Solver not found.", theme.ERROR)
            ui.set_text(self.fluid_dir_now, "Now: " + win_util.path_to_utf8(self.fluid_root()))
        # Centre a dialog once its size is known (one frame after it opened).
        # An auto-sized window knows its size after a frame or two: centre it for a few frames.
        still = []
        for window, frames in self._modals_to_center:
            w, h = dpg.get_item_rect_size(window)
            if w > 0:
                vw, vh = dpg.get_viewport_client_width(), dpg.get_viewport_client_height()
                dpg.set_item_pos(window, (int((vw - w) / 2), int((vh - h) / 2)))
            if frames > 0:
                still.append((window, frames - 1))
        self._modals_to_center = still

    def _open_modal(self, window) -> None:
        dpg.configure_item(window, show=True)
        self._modals_to_center.append((window, 4))

    # =======================================================================
    # Screenshot series
    # =======================================================================

    def start_screenshot_series(self) -> None:
        """Starts capturing every screen into `screenshot_dir`."""
        if self.screenshot_dir is not None:
            Path(self.screenshot_dir).mkdir(parents=True, exist_ok=True)
        self.screenshot_step = 0
        self.screenshot_frame = 0

    def advance_screenshot_series(self) -> None:
        """Per frame: selects the step's screen, waits, requests the capture, moves on."""
        if self.screenshot_step >= len(SCREENS):
            self.screenshot_step = -1
            self.screenshot_results_tab = -1
            self.screenshot_units_popup = False
            self.screenshot_zone_popup = -1
            self.show_fluid_library = False
            self.show_batch = False
            self.request_refresh()
            self.set_status("Screenshots saved to " + win_util.path_to_utf8(self.screenshot_dir or ""))
            if self.exit_after_screenshots:
                self.wants_exit = True
            return
        screen = SCREENS[self.screenshot_step]
        if self.screenshot_frame == 0:
            self.selected_node = Node(screen.node)
            self.advanced = [False] * len(Node)
            if screen.advanced:
                self.advanced[screen.node] = True
            self.live_view_tab = screen.live_tab
            self.show_fluid_library = screen.fluid_library
            self.show_batch = screen.batch
            self.screenshot_results_tab = (1 if screen.name == "results_polar"
                                           else 0 if screen.name == "results" else -1)
            self.screenshot_units_popup = screen.name == "results_units"
            self.screenshot_zone_popup = 1 if screen.name == "boundaries_feed" else -1
            self.request_refresh()
            self.refresh_views()
            if screen.node == Node.Results.value:
                self.focus_window(RESULTS_WINDOW)
            if screen.batch:
                self.focus_window(BATCH_WINDOW)
            if screen.name == "run_monitor":
                self.focus_window(RUN_MONITOR_WINDOW)
        self.screenshot_frame += 1
        if self.screenshot_frame == FRAMES_PER_SCREEN:
            name = "%02d_%s.png" % (self.screenshot_step + 1, screen.name)
            self.pending_capture = CaptureRequest(path=Path(self.screenshot_dir or ".") / name)  # whole window
        elif self.screenshot_frame > FRAMES_PER_SCREEN + 1:
            self.screenshot_frame = 0
            self.screenshot_step += 1


# ===========================================================================
# Module helpers
# ===========================================================================

def _copy_case(model: CaseModel) -> CaseModel:
    """Deep copy of a case (the loaded case must not change with the edited one)."""
    import copy
    return copy.deepcopy(model)


def _log_color(color) -> list[int] | None:
    """LogLine colour (0..255 tuple, ImGui u32 or None) as a Dear PyGui colour."""
    if color is None:
        return None
    if isinstance(color, int):  # IM_COL32 packs ABGR
        return [color & 0xFF, (color >> 8) & 0xFF, (color >> 16) & 0xFF, (color >> 24) & 0xFF]
    values = list(color)
    if all(isinstance(v, float) and v <= 1.0 for v in values):
        return theme.rgba255(tuple(values))  # type: ignore[arg-type]
    return [int(v) for v in values]


@functools.lru_cache(maxsize=256)
def _cut_right(text: str, room: float) -> str:
    """Text cut at the end with "..." to fit `room` pixels."""
    if ui.text_width(text) <= room:
        return text
    shown = text
    while len(shown) > 4 and ui.text_width(shown + "...") > room:
        shown = shown[:-1]
    return shown + "..."


@functools.lru_cache(maxsize=256)
def _cut_left(text: str, room: float) -> str:
    """Text cut at the start with "..." to fit `room` pixels (paths keep their file name)."""
    if ui.text_width(text) <= room:
        return text
    shown = text
    while len(shown) > 4 and ui.text_width("..." + shown) > room:
        shown = shown[1:]
    return "..." + shown
