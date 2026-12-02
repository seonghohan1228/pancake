"""Solver configuration as the solver itself reads and writes it.

The C++ GUI links the solver's `SimulationConfig` (src/config.hpp). The Python
GUI does not re-implement that parser or its validation. It asks the solver:

- ``pancake --print-config [-c file]`` prints the full config, every key with
  its value after parsing (defaults filled in), in the solver's own writer
  format (``SimulationConfig::to_config_text``).
- ``pancake --check -c file`` loads the config and its tables, validates it,
  and prints ``warning: ...`` / ``error: ...`` lines.

`SimulationConfig` here holds that printed text as ordered ``key = value``
entries. Read values with the typed getters, change them with the typed
setters, and get the canonical text back with `to_config_text`. Numbers are
written like the C++ writer (``%.17g``), so a value that did not change keeps
its exact text.

Repeated keys (``inlet_circular``, ``inlet_groove``, ``inlet_species``) keep
every entry; use `get_all` / `set_all` for them.
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

REPEATED_KEYS = ("inlet_circular", "inlet_groove", "inlet_species")


class SolverNotFound(RuntimeError):
    """Raised when no pancake executable can be found."""


def format_double(value: float) -> str:
    """Formats a double like the C++ writer (std::setprecision(17), default floatfield)."""
    if math.isnan(value):
        return "nan"
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return "%.17g" % value


def format_bool(value: bool) -> str:
    return "true" if value else "false"


def find_solver(override: str | os.PathLike | None = None) -> Path:
    """Locates pancake(.exe).

    Order: explicit override, $PANCAKE_EXE, next to this package's parent
    folder (release layout), the repository build folders, then PATH.
    """
    exe = "pancake.exe" if sys.platform == "win32" else "pancake"
    candidates: list[Path] = []
    if override:
        candidates.append(Path(override))
    if os.environ.get("PANCAKE_EXE"):
        candidates.append(Path(os.environ["PANCAKE_EXE"]))
    package_root = Path(__file__).resolve().parent.parent  # python_gui/
    candidates.append(package_root / exe)
    candidates.append(package_root.parent / exe)
    for build in ("build-static", "build-windows-mingw", "build-linux", "build"):
        candidates.append(package_root.parent / build / exe)
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    found = shutil.which(exe)
    if found:
        return Path(found)
    raise SolverNotFound(f"{exe} not found. Set the solver path in Settings or $PANCAKE_EXE.")


@dataclass
class Entry:
    key: str        # "" for comment and blank lines
    value: str = ""
    text: str = ""  # whole line for comments / blanks
    # Line as parsed, for a key line; written back verbatim while `value` is
    # unchanged, so the solver's own spacing survives (it writes some empty
    # values as "key =" and others as "key = ").
    raw: str = ""


@dataclass
class CheckResult:
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.errors


def _run_solver(solver: Path, args: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    return subprocess.run([str(solver), *args], cwd=cwd, capture_output=True, text=True,
                          encoding="utf-8", errors="replace", creationflags=flags, timeout=60)


class SimulationConfig:
    """Ordered ``key = value`` view of the solver's config writer output."""

    def __init__(self, text: str = "", source: Path | None = None):
        self.entries: list[Entry] = []
        self.source = source  # file the config was read from (relative paths resolve against its folder)
        for line in text.splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith("#") or "=" not in stripped:
                self.entries.append(Entry("", text=line))
                continue
            key, _, value = stripped.partition("=")
            self.entries.append(Entry(key.strip(), value.strip(), raw=line))

    # Construction ---------------------------------------------------------

    @classmethod
    def defaults(cls, solver: Path) -> "SimulationConfig":
        """The solver's default config (no file)."""
        done = _run_solver(solver, ["--print-config"])
        return cls(done.stdout)

    @classmethod
    def load(cls, path: str | os.PathLike, solver: Path) -> "SimulationConfig":
        """Parses `path` with the solver; raises ValueError with the solver's message on failure."""
        path = Path(path).resolve()
        done = _run_solver(solver, ["--print-config", "-c", str(path)], cwd=path.parent)
        if done.returncode != 0:
            message = done.stdout.strip().removeprefix("error: ") or done.stderr.strip()
            raise ValueError(message or f"Cannot read {path}")
        return cls(done.stdout, source=path)

    def copy(self) -> "SimulationConfig":
        other = SimulationConfig()
        other.entries = [Entry(e.key, e.value, e.text, e.raw) for e in self.entries]
        other.source = self.source
        return other

    # Access ---------------------------------------------------------------

    def has(self, key: str) -> bool:
        return any(e.key == key for e in self.entries)

    def get(self, key: str, default: str = "") -> str:
        for entry in self.entries:
            if entry.key == key:
                return entry.value
        return default

    def get_all(self, key: str) -> list[str]:
        return [e.value for e in self.entries if e.key == key]

    def get_float(self, key: str, default: float = 0.0) -> float:
        value = self.get(key)
        try:
            return float(value) if value else default
        except ValueError:
            return default

    def get_int(self, key: str, default: int = 0) -> int:
        value = self.get(key)
        try:
            return int(float(value)) if value else default
        except ValueError:
            return default

    def get_bool(self, key: str, default: bool = False) -> bool:
        value = self.get(key).lower()
        if value in ("true", "1", "yes", "on"):
            return True
        if value in ("false", "0", "no", "off"):
            return False
        return default

    def get_path(self, key: str) -> Path | None:
        """Path value as written (relative paths stay relative); None when empty."""
        value = self.get(key)
        return Path(value) if value else None

    def set(self, key: str, value: str) -> None:
        """Sets the first entry of `key`, appending the key when absent."""
        for entry in self.entries:
            if entry.key == key:
                if entry.value != value:
                    entry.value = value
                    entry.raw = ""
                return
        self.entries.append(Entry(key, value))

    def set_float(self, key: str, value: float) -> None:
        self.set(key, format_double(float(value)))

    def set_int(self, key: str, value: int) -> None:
        self.set(key, str(int(value)))

    def set_bool(self, key: str, value: bool) -> None:
        self.set(key, format_bool(bool(value)))

    def set_path(self, key: str, value: str | os.PathLike | None) -> None:
        self.set(key, "" if value is None else Path(value).as_posix() if str(value) else "")

    def set_all(self, key: str, values: list[str]) -> None:
        """Replaces every entry of a repeated key, keeping the position of the first one."""
        index = next((i for i, e in enumerate(self.entries) if e.key == key), None)
        self.entries = [e for e in self.entries if e.key != key]
        new = [Entry(key, v) for v in values]
        if index is None:
            # Keep inlet groups together, after any existing inlet key.
            index = max((i + 1 for i, e in enumerate(self.entries) if e.key in REPEATED_KEYS),
                        default=len(self.entries))
        self.entries[index:index] = new

    def key_values(self) -> dict[str, str]:
        """First value of every key (as config_key_values in the C++ GUI)."""
        values: dict[str, str] = {}
        for entry in self.entries:
            if entry.key and entry.key not in values:
                values[entry.key] = entry.value
        return values

    # Text and solver checks ----------------------------------------------

    def to_config_text(self) -> str:
        lines = []
        for entry in self.entries:
            if not entry.key:
                lines.append(entry.text)
            else:
                lines.append(entry.raw or f"{entry.key} = {entry.value}")
        return "\n".join(lines) + "\n"

    def check(self, solver: Path, folder: Path | None = None) -> CheckResult:
        """Validates with ``pancake --check``.

        The text is written to a temporary file in `folder` (default: the
        source file's folder) so relative table paths resolve as in a run.
        """
        folder = Path(folder or (self.source.parent if self.source else Path.cwd()))
        folder.mkdir(parents=True, exist_ok=True)
        handle, name = tempfile.mkstemp(prefix=".pancake_check_", suffix=".txt", dir=folder)
        try:
            with os.fdopen(handle, "w", encoding="utf-8", newline="\n") as f:
                f.write(self.to_config_text())
            done = _run_solver(solver, ["--check", "-c", name], cwd=folder)
        finally:
            try:
                os.remove(name)
            except OSError:
                pass
        result = CheckResult()
        for line in done.stdout.splitlines():
            if line.startswith("error: "):
                result.errors.append(line[7:])
            elif line.startswith("warning: "):
                result.warnings.append(line[9:])
        if done.returncode != 0 and not result.errors:
            result.errors.append(done.stderr.strip() or "The solver rejected this config.")
        return result
