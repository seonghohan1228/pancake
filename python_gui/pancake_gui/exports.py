"""CSV/PNG export helpers and file dialogs (port of src/gui/exports.hpp/.cpp).

The PNG writer uses only zlib and struct from the standard library (the C++
GUI uses stb_image_write). The dialogs keep the C++ signatures without the
window handle and call the tkinter dialogs in win_util.
"""

from __future__ import annotations

import struct
import zlib
from pathlib import Path

import numpy as np

from . import win_util


def _format_double(value: float) -> str:
    """A double as std::ostream with precision(12) writes it (``%.12g``)."""
    return "%.12g" % value


def write_csv_columns(path: str | Path, headers: list[str], columns: list[list[float]]) -> tuple[bool, str]:
    """Numeric column-oriented CSV (curves, fields). Returns ``(ok, error)``.

    Columns may differ in length; short columns leave trailing cells empty.
    """
    path = Path(path)
    try:
        with open(path, "w", encoding="utf-8", newline="") as file:
            file.write(",".join(headers) + "\n")
            row_count = max((len(column) for column in columns), default=0)
            for row in range(row_count):
                cells = [_format_double(float(column[row])) if row < len(column) else ""
                         for column in columns]
                file.write(",".join(cells) + "\n")
    except OSError:
        return False, f"Cannot write {path}"
    return True, ""


def _csv_cell(cell: str) -> str:
    if not any(ch in cell for ch in ',"\n'):
        return cell
    return '"' + cell.replace('"', '""') + '"'


def write_csv_rows(path: str | Path, headers: list[str], rows: list[list[str]]) -> tuple[bool, str]:
    """Row-oriented CSV of preformatted cells (tables). Returns ``(ok, error)``."""
    path = Path(path)
    try:
        with open(path, "w", encoding="utf-8", newline="") as file:
            file.write(",".join(_csv_cell(h) for h in headers) + "\n")
            for row in rows:
                file.write(",".join(_csv_cell(c) for c in row) + "\n")
    except OSError:
        return False, f"Cannot write {path}"
    return True, ""


def encode_png_rgba(width: int, height: int, pixels) -> bytes:
    """RGBA8 pixels (bytes of width x height x 4, top row first) as PNG file bytes."""
    data = np.frombuffer(bytes(pixels), dtype=np.uint8) if not isinstance(pixels, np.ndarray) \
        else np.ascontiguousarray(pixels, dtype=np.uint8).ravel()
    stride = width * 4
    if data.size != stride * height:
        raise ValueError(f"expected {stride * height} bytes, got {data.size}")
    # Filter type 0 (None) on every scanline.
    raw = np.hstack([np.zeros((height, 1), dtype=np.uint8), data.reshape(height, stride)]).tobytes()

    def chunk(kind: bytes, payload: bytes) -> bytes:
        return (struct.pack(">I", len(payload)) + kind + payload
                + struct.pack(">I", zlib.crc32(kind + payload) & 0xFFFFFFFF))

    header = struct.pack(">IIBBBBB", width, height, 8, 6, 0, 0, 0)  # 8-bit RGBA
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", header)
            + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))


def write_png_rgba(path: str | Path, width: int, height: int, pixels) -> tuple[bool, str]:
    """RGBA8 image to PNG. Returns ``(ok, error)``.

    `pixels`: bytes-like or a uint8 array of width x height x 4, top row first
    (e.g. a Dear PyGui frame buffer converted to uint8).
    """
    path = Path(path)
    try:
        encoded = encode_png_rgba(width, height, pixels)
    except (ValueError, zlib.error):
        return False, f"PNG encode failed for {path}"
    try:
        path.write_bytes(encoded)
    except OSError:
        return False, f"Cannot write {path}"
    return True, ""


def save_file_dialog(filter: str | win_util.FileTypes | None, default_ext: str = "",
                     suggested_name: str = "") -> Path | None:
    """Asks for a file to write. Returns None if the user cancels (C++: an empty path).

    `filter` takes the C++ form, e.g. ``"CSV file (*.csv)\\0*.csv\\0"``.
    """
    return win_util.save_file_dialog(filter, default_ext, suggested_name)


def open_file_dialog(filter: str | win_util.FileTypes | None) -> Path | None:
    """Asks for an existing file. Returns None if the user cancels (C++: an empty path)."""
    return win_util.open_file_dialog(filter)
