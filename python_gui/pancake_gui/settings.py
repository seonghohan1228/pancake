"""User settings and runtime file locations (port of src/gui/settings.hpp/.cpp).

Everything lives under %LOCALAPPDATA%\\PancakeGui (Windows) or
~/.config/pancake_gui (Linux), the C++ GUI's folder, but in files of its own
(settings_python.txt, imgui_python.ini) so the two GUIs never overwrite each
other. Scripted sessions (--run, --screenshots) never call `save`.
"""

from __future__ import annotations

import os
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path


def _atoi(text: str) -> int:
    """C atoi: leading whitespace, optional sign, digits; 0 when there are none."""
    text = text.lstrip(" \t\n\r\f\v")
    sign = 1
    if text[:1] in ("+", "-"):
        sign = -1 if text[0] == "-" else 1
        text = text[1:]
    digits = ""
    for ch in text:
        if not ch.isdigit() or not ch.isascii():
            break
        digits += ch
    return sign * int(digits) if digits else 0


@dataclass
class AppPaths:
    """Locations for all runtime writes, so the GUI can run from a read-only folder."""

    data_dir: Path = Path()        # %LOCALAPPDATA%\PancakeGui or ~/.config/pancake_gui
    imgui_ini: Path = Path()       # data_dir/imgui_python.ini (dock layout)
    settings_file: Path = Path()   # data_dir/settings_python.txt

    @staticmethod
    def resolve() -> "AppPaths":
        """Resolves the data directory and creates it if missing."""
        if sys.platform == "win32":
            local_app_data = os.environ.get("LOCALAPPDATA")
            if local_app_data:
                data_dir = Path(local_app_data) / "PancakeGui"
            else:
                # Extremely unlikely; fall back to the user temp dir rather than
                # the program folder, which may be read-only.
                data_dir = Path(tempfile.gettempdir()) / "PancakeGui"
        else:
            config_home = os.environ.get("XDG_CONFIG_HOME") or str(Path.home() / ".config")
            data_dir = Path(config_home) / "pancake_gui"
        try:
            data_dir.mkdir(parents=True, exist_ok=True)
        except OSError:
            pass
        return AppPaths(data_dir=data_dir,
                        imgui_ini=data_dir / "imgui_python.ini",
                        settings_file=data_dir / "settings_python.txt")


@dataclass
class UserSettings:
    """User settings persisted across sessions (not the simulation config)."""

    solver_path: str = ""   # optional override; empty = auto-discover
    last_config: str = ""   # last opened/saved config file
    mpi_ranks: int = 1
    fluid_dir: str = ""     # fluid directory override; empty = fluids/ next to the program
    angle_zero: int = 1     # angle_reference.AngleZero value of every angle axis (1 = maximum film)
    window_width: int = 1480
    window_height: int = 900
    window_maximized: bool = False
    # Per-field display-unit choice (index into unit_options), keyed by the
    # config key. Values are display-only; the config file stays SI.
    unit_choices: dict[str, int] = field(default_factory=dict)

    def load(self, file: Path) -> None:
        """Reads `key=value` lines; a missing file leaves the defaults."""
        try:
            text = Path(file).read_text(encoding="utf-8", errors="replace")
        except OSError:
            return
        for line in text.splitlines():
            key, eq, value = line.partition("=")
            if not eq:
                continue
            if key == "solver_path":
                self.solver_path = value
            elif key == "last_config":
                self.last_config = value
            elif key == "fluid_dir":
                self.fluid_dir = value
            elif key == "angle_zero":
                self.angle_zero = _atoi(value)
            elif key.startswith("unit."):
                self.unit_choices[key[5:]] = _atoi(value)
            elif key == "mpi_ranks":
                self.mpi_ranks = max(1, _atoi(value))
            elif key == "window_width":
                self.window_width = max(640, _atoi(value))
            elif key == "window_height":
                self.window_height = max(480, _atoi(value))
            elif key == "window_maximized":
                self.window_maximized = value == "1"

    def save(self, file: Path) -> None:
        """Writes every setting; failures are ignored (settings are a convenience)."""
        lines = [
            f"solver_path={self.solver_path}",
            f"last_config={self.last_config}",
            f"fluid_dir={self.fluid_dir}",
            f"angle_zero={self.angle_zero}",
            f"mpi_ranks={self.mpi_ranks}",
            f"window_width={self.window_width}",
            f"window_height={self.window_height}",
            f"window_maximized={1 if self.window_maximized else 0}",
        ]
        lines += [f"unit.{key}={index}" for key, index in sorted(self.unit_choices.items())]
        try:
            with open(file, "w", encoding="utf-8") as output:
                output.write("\n".join(lines) + "\n")
        except OSError:
            pass
