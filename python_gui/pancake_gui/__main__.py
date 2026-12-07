"""Platform layer and entry point (port of src/gui/main_gui.cpp).

Viewport, DPI scale, Dear PyGui (docking) lifecycle, frame loop and the
frame-buffer-to-PNG capture. Application logic lives in GuiApp.

Command line (same as pancake_gui.exe, plus --solver):

    python -m pancake_gui [--open case.txt] [--run] [--fluids dir]
                          [--screenshots dir] [--size WxH] [--solver path]

--run runs the opened case through the GUI and writes gui_key_results.json
into its results folder (then exits unless screenshots follow).
--screenshots renders every screen of the given case into <dir> as PNG
(user-guide figures) at a fixed 1600 x 1000 window (or --size) and exits.
"""

from __future__ import annotations

import ctypes
import shutil
import sys
import tempfile
from pathlib import Path

import dearpygui.dearpygui as dpg
import numpy as np

from . import theme
from .exports import write_png_rgba
from .gui_app import CaptureRequest, GuiApp
from .settings import AppPaths

# Client-area loss of a decorated Windows window (frame and title bar), used to
# size the default dock layout before the window exists.
_FRAME_W = 16
_FRAME_H = 39


def parse_arguments(app: GuiApp, argv: list[str]) -> tuple[int, int]:
    """Fills the app's startup fields; returns the screenshot window size."""
    width, height = 1600, 1000
    i = 0
    while i < len(argv):
        flag = argv[i]
        if flag == "--run":
            app.startup_run = True
        elif i + 1 >= len(argv):
            break
        elif flag == "--open":
            i += 1
            app.startup_case = Path(argv[i]).absolute()
        elif flag == "--screenshots":
            i += 1
            app.startup_screenshots = Path(argv[i])
        elif flag == "--fluids":
            i += 1
            app.startup_fluids = Path(argv[i])
        elif flag == "--solver":
            i += 1
            app.startup_solver = Path(argv[i])
        elif flag == "--size":
            i += 1
            try:
                w, h = (int(part) for part in argv[i].lower().split("x"))
                if w >= 640 and h >= 480:
                    width, height = w, h
            except ValueError:
                pass
        i += 1
    return width, height


def enable_dpi_awareness() -> float:
    """Per-monitor DPI awareness on Windows; returns the scale (1.0 = 96 dpi)."""
    if sys.platform != "win32":
        return 1.0
    try:
        ctypes.windll.shcore.SetProcessDpiAwareness(2)  # per-monitor
    except (AttributeError, OSError):
        try:
            ctypes.windll.user32.SetProcessDPIAware()
        except (AttributeError, OSError):
            return 1.0
    try:
        return ctypes.windll.user32.GetDpiForSystem() / 96.0
    except (AttributeError, OSError):
        return 1.0


def ask_stop_running_solver() -> bool:
    """Asks whether to stop a running solve and exit (Windows message box)."""
    if sys.platform != "win32":
        return True
    MB_YESNO, MB_ICONWARNING, IDYES = 0x04, 0x30, 6
    answer = ctypes.windll.user32.MessageBoxW(None, "A solve is still running. Stop it and exit?", "Pancake GUI",
                                              MB_YESNO | MB_ICONWARNING)
    return answer == IDYES


def layout_file(app: GuiApp, client_w: int, client_h: int, scale: float) -> tuple[Path, Path | None]:
    """Dock layout file to load: the user's, else a new default one.

    Scripted sessions use the user's layout but never write it back, so they load
    a temporary copy. Returns (file to load, temporary folder to delete or None).
    """
    menu_h = theme.FONT_SIZE_SANS * scale + 8.0 * scale
    status_h = theme.FONT_SIZE_SANS * scale + 8.0 * scale + 10.0 * scale
    default = GuiApp.default_layout_ini(client_w, client_h, menu_h, status_h)
    user = app.paths.imgui_ini
    if not app.scripted():
        if not user.exists():
            try:
                user.write_text(default, encoding="utf-8")
            except OSError:
                pass
        return user, None
    temp_dir = Path(tempfile.mkdtemp(prefix="pancake_gui_"))
    target = temp_dir / "imgui.ini"
    if user.exists():
        shutil.copyfile(user, target)
    else:
        target.write_text(default, encoding="utf-8")
    return target, temp_dir


def capture(app: GuiApp, request: CaptureRequest) -> None:
    """Copies the frame buffer (or a region of it) to a PNG file."""

    def done(sender, buffer, user_data=None):
        try:
            width, height = buffer.get_width(), buffer.get_height()
            pixels = np.frombuffer(buffer, dtype=np.float32).reshape(height, width, 4)
            whole = request.max_x <= 0.0
            x0 = 0 if whole else int(np.clip(request.min_x - 4, 0, width))
            y0 = 0 if whole else int(np.clip(request.min_y - 4, 0, height))
            x1 = width if whole else int(np.clip(request.max_x + 4, 0, width))
            y1 = height if whole else int(np.clip(request.max_y + 4, 0, height))
            if x1 <= x0 or y1 <= y0:
                app.capture_finished(False, "empty capture region")
                return
            region = (np.clip(pixels[y0:y1, x0:x1], 0.0, 1.0) * 255.0 + 0.5).astype(np.uint8)
            region[..., 3] = 255  # exported image is opaque
            ok, error = write_png_rgba(request.path, x1 - x0, y1 - y0, region)
            app.capture_finished(ok, str(request.path) if ok else error)
        except Exception as error:  # noqa: BLE001 - report, never crash the frame loop
            app.capture_finished(False, str(error))

    dpg.output_frame_buffer(callback=done)


def main(argv: list[str] | None = None) -> int:
    """Runs the GUI; returns the process exit code."""
    argv = sys.argv[1:] if argv is None else argv
    scale = enable_dpi_awareness()

    app = GuiApp()
    app.paths = AppPaths.resolve()
    app.settings.load(app.paths.settings_file)
    screenshot_w, screenshot_h = parse_arguments(app, argv)
    if app.startup_screenshots is not None:
        app.settings.window_width = screenshot_w
        app.settings.window_height = screenshot_h
        app.settings.window_maximized = False

    dpg.create_context()
    window_w, window_h = app.settings.window_width, app.settings.window_height
    ini, temp_dir = layout_file(app, window_w - _FRAME_W, window_h - _FRAME_H, scale)
    # Interactive sessions save the dock layout on exit; scripted ones load a temporary copy.
    dpg.configure_app(docking=True, docking_space=True, init_file=str(ini), load_init_file=True,
                      auto_save_init_file=not app.scripted(), manual_callback_management=True)

    theme.apply_style(scale)
    app.fonts = theme.build_fonts(scale)
    app.build_ui()
    app.init()

    # Release folder: python_gui\pancake.ico; source tree: src/pancake.ico.
    package = Path(__file__).resolve().parent
    icon = next((p for p in (package.parent / "pancake.ico", package.parent.parent / "src" / "pancake.ico")
                 if p.exists()), package.parent / "pancake.ico")
    dpg.create_viewport(title="Pancake - journal bearing solver", width=window_w, height=window_h,
                        min_width=int(880 * scale), min_height=int(560 * scale), disable_close=True,
                        clear_color=theme.rgba255(theme.CLEAR),
                        small_icon=str(icon) if icon.exists() else "", large_icon=str(icon) if icon.exists() else "")

    def on_close():
        if not app.solver_running() or ask_stop_running_solver():
            app.wants_exit = True
    dpg.set_exit_callback(on_close)
    dpg.setup_dearpygui()
    dpg.show_viewport()
    if app.settings.window_maximized:
        dpg.maximize_viewport()

    while dpg.is_dearpygui_running() and not app.wants_exit:
        app.frame()
        if app.pending_capture is not None:
            request, app.pending_capture = app.pending_capture, None
            capture(app, request)
        dpg.render_dearpygui_frame()
        dpg.run_callbacks(dpg.get_callback_queue())

    # Persist the window size for the next session.
    if dpg.get_viewport_width() >= 640 and dpg.get_viewport_height() >= 480:
        app.settings.window_width = dpg.get_viewport_width()
        app.settings.window_height = dpg.get_viewport_height()
    app.shutdown()
    for hook in app.hooks.values():
        shutdown = getattr(hook, "shutdown", None)
        if shutdown:
            shutdown()
    dpg.destroy_context()
    if app.reset_layout and not app.scripted():
        # Written after Dear PyGui saved its own layout: the default is used from the next start.
        try:
            app.paths.imgui_ini.unlink()
        except OSError:
            pass
    if temp_dir is not None:
        shutil.rmtree(temp_dir, ignore_errors=True)
    if app.scripted_message:
        print("pancake_gui " + app.scripted_message, file=sys.stderr)
    return app.scripted_exit_code if app.startup_run else 0


if __name__ == "__main__":
    sys.exit(main())
