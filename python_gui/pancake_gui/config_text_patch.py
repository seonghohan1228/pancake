"""Text-preserving save of a loaded config (port of src/gui/config_text_patch.hpp/.cpp).

A config written by hand or by a case driver carries comments, blank lines,
CRLF line endings and paths (e.g. afml-r6 paths with Korean folder names) that
a full rewrite would lose or re-encode. The GUI therefore saves a loaded file
by patching its text: lines of keys whose value did not change stay
byte-identical, changed keys are rewritten in place, keys that were absent are
appended under one GUI comment, and `#@gui` metadata lines are updated.

Read and write config files with `newline=""` (and UTF-8) so CRLF endings
reach these functions unchanged.
"""

from __future__ import annotations

from dataclasses import dataclass

from .case_model import GuiMeta, config_key_values
from .solver_config import SimulationConfig

_INLET_KEYS = ("inlet_circular", "inlet_groove", "inlet_species")


@dataclass
class _Line:
    text: str    # without the line ending
    ending: str  # "\n", "\r\n" or "" (last line without ending)


def _split_lines(text: str) -> list[_Line]:
    lines: list[_Line] = []
    start = 0
    while start < len(text):
        newline = text.find("\n", start)
        if newline < 0:
            lines.append(_Line(text[start:], ""))
            break
        end, ending = newline, "\n"
        if end > start and text[end - 1] == "\r":
            end, ending = end - 1, "\r\n"
        lines.append(_Line(text[start:end], ending))
        start = newline + 1
    return lines


def _line_key(line: str) -> str:
    """Key of a `key = value` line, or "" for comments and blank lines."""
    stripped = line.lstrip(" \t")
    if not stripped or stripped[0] == "#":
        return ""
    eq = line.find("=")
    if eq < 0:
        return ""
    return line[len(line) - len(stripped):eq].rstrip(" \t")


def _is_meta_line(line: str) -> bool:
    return line.lstrip(" \t").startswith("#@gui")


def _meta_key(line: str) -> str:
    start = line.find("#@gui") + 5
    eq = line.find("=", start)
    key = line[start:] if eq < 0 else line[start:eq]
    return key.strip(" \t")


def _inlet_lines(cfg: SimulationConfig) -> list[str]:
    """Inlet lines in writer order (repeated keys), from the config's text."""
    lines = []
    for line in cfg.to_config_text().split("\n"):
        if line.endswith("\r"):
            line = line[:-1]
        if _line_key(line) in _INLET_KEYS:
            lines.append(line)
    return lines


def patch_config_text(original_text: str, original: SimulationConfig,
                      updated: SimulationConfig, meta: GuiMeta) -> str:
    """Returns `original_text` changed so that it parses to `updated`.

    `original` is the config parsed from `original_text`.
    """
    old_values = config_key_values(original.to_config_text())
    new_values = config_key_values(updated.to_config_text())
    changed: set[str] = set()
    inlets_changed = False
    for key, value in new_values.items():
        if key in old_values and old_values[key] == value:
            continue
        if key in _INLET_KEYS:
            inlets_changed = True
        else:
            changed.add(key)
    for key in old_values:
        if key in _INLET_KEYS and key not in new_values:
            inlets_changed = True

    lines = _split_lines(original_text)
    # Majority line ending, used for every new line.
    crlf = sum(1 for line in lines if line.ending == "\r\n")
    eol = "\r\n" if crlf * 2 > len(lines) else "\n"
    if lines and not lines[-1].ending:
        lines[-1].ending = eol

    out: list[_Line] = []
    written: set[str] = set()
    meta_written: set[str] = set()
    inlets_placed = False
    for line in lines:
        if _is_meta_line(line.text):
            key = _meta_key(line.text)
            if key not in meta or key in meta_written:
                continue  # drop stale metadata
            out.append(_Line(f"#@gui {key} = {meta[key]}", line.ending))
            meta_written.add(key)
            continue
        key = _line_key(line.text)
        if key in _INLET_KEYS and inlets_changed:
            if not inlets_placed:
                out += [_Line(inlet, eol) for inlet in _inlet_lines(updated)]
                inlets_placed = True
            continue
        if key and key in changed and key not in written:
            out.append(_Line(f"{key} = {new_values[key]}", line.ending))
            written.add(key)
            continue
        out.append(line)

    appended: list[_Line] = []
    for key in sorted(changed):
        if key not in written:
            appended.append(_Line(f"{key} = {new_values[key]}", eol))
    if inlets_changed and not inlets_placed:
        appended += [_Line(inlet, eol) for inlet in _inlet_lines(updated)]
    for key, value in sorted(meta.items()):
        if key not in meta_written:
            appended.append(_Line(f"#@gui {key} = {value}", eol))
    if appended:
        out.append(_Line("", eol))
        out.append(_Line("# Set by the pancake GUI", eol))
        out += appended

    return "".join(line.text + line.ending for line in out)


def new_config_text(cfg: SimulationConfig, meta: GuiMeta) -> str:
    """Full text for a new case: the solver's writer plus the `#@gui` lines."""
    text = "# pancake case written by the pancake GUI. Run: pancake -c <this file>\n"
    for key, value in sorted(meta.items()):
        text += f"#@gui {key} = {value}\n"
    return text + "\n" + cfg.to_config_text()
