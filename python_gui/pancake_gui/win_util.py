"""Small platform helpers shared by the GUI (port of src/gui/win_util.hpp).

The C++ header converts between UTF-8 and UTF-16 for Win32 calls; Python
strings and pathlib already do that, so `path_to_utf8` / `utf8_to_path` are
trivial. The rest replaces the Win32 calls the C++ GUI makes elsewhere, so
every panel uses one cross-platform implementation:

- file open / save / folder dialogs (GetOpenFileNameW / GetSaveFileNameW in
  C++) via tkinter.filedialog;
- opening a folder or file with its default program (ShellExecuteW "open");
- the clipboard (ImGui::SetClipboardText / GetClipboardText).
"""

from __future__ import annotations

import ctypes
import os
import shutil
import subprocess
import sys
from pathlib import Path

FileTypes = list[tuple[str, str]]


def path_to_utf8(path: str | os.PathLike) -> str:
    """Path as text (UTF-8 in C++; a Python str here)."""
    return os.fspath(path)


def utf8_to_path(text: str) -> Path:
    """Text to a path."""
    return Path(text)


def executable_dir() -> Path:
    """Directory of the running program.

    A frozen build (PyInstaller) uses the folder of the executable; a source
    checkout uses the python_gui folder (the parent of this package), where
    the release layout puts pancake.exe and fluids/.
    """
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parent.parent


# ---------------------------------------------------------------------------
# File dialogs
# ---------------------------------------------------------------------------

def parse_filter(filter: str | FileTypes | None) -> FileTypes:
    """File types for tkinter from a Win32 filter string or a list of (label, pattern).

    The C++ GUI passes filters as ``"CSV files (*.csv)\\0*.csv\\0All files\\0*.*\\0"``;
    the same string works here. Several patterns ``"*.txt;*.cfg"`` become
    ``"*.txt *.cfg"``.
    """
    if not filter:
        return [("All files", "*")]
    if isinstance(filter, str):
        parts = [p for p in filter.split("\0") if p]
        pairs = list(zip(parts[0::2], parts[1::2]))
    else:
        pairs = list(filter)
    out: FileTypes = []
    for label, pattern in pairs:
        pattern = " ".join(p.strip() for p in pattern.split(";") if p.strip())
        out.append((label, "*" if pattern == "*.*" else pattern))
    return out


def _tk_root():
    """A hidden, topmost Tk root for one dialog (created and destroyed per call)."""
    import tkinter

    root = tkinter.Tk()
    root.withdraw()
    try:
        root.attributes("-topmost", True)
    except tkinter.TclError:
        pass
    return root


def open_file_dialog(filter: str | FileTypes | None = None, initial_dir: str | os.PathLike | None = None) -> Path | None:
    """Asks for an existing file. Returns None when the user cancels."""
    from tkinter import filedialog

    root = _tk_root()
    try:
        name = filedialog.askopenfilename(parent=root, filetypes=parse_filter(filter),
                                          initialdir=os.fspath(initial_dir) if initial_dir else None)
    finally:
        root.destroy()
    return Path(name) if name else None


def save_file_dialog(filter: str | FileTypes | None = None, default_ext: str = "",
                     suggested_name: str = "", initial_dir: str | os.PathLike | None = None) -> Path | None:
    """Asks for a file to write (confirms overwrite). Returns None when the user cancels.

    `default_ext` is added when the user types a name without extension
    (``"csv"`` or ``".csv"``).
    """
    from tkinter import filedialog

    extension = ("." + default_ext.lstrip(".")) if default_ext else ""
    root = _tk_root()
    try:
        name = filedialog.asksaveasfilename(parent=root, filetypes=parse_filter(filter),
                                            defaultextension=extension, initialfile=suggested_name,
                                            initialdir=os.fspath(initial_dir) if initial_dir else None,
                                            confirmoverwrite=True)
    finally:
        root.destroy()
    return Path(name) if name else None


def folder_dialog(title: str = "Choose a folder", initial_dir: str | os.PathLike | None = None) -> Path | None:
    """Asks for a folder. Returns None when the user cancels."""
    from tkinter import filedialog

    root = _tk_root()
    try:
        name = filedialog.askdirectory(parent=root, title=title, mustexist=False,
                                       initialdir=os.fspath(initial_dir) if initial_dir else None)
    finally:
        root.destroy()
    return Path(name) if name else None


# ---------------------------------------------------------------------------
# Shell
# ---------------------------------------------------------------------------

def open_in_shell(path: str | os.PathLike) -> bool:
    """Opens a folder in Explorer (Finder, the Linux file manager) or a file with its default program.

    The C++ GUI calls ShellExecuteW(hwnd, "open", path). Returns False when
    nothing could be launched.
    """
    target = os.fspath(path)
    try:
        if sys.platform == "win32":
            os.startfile(target)  # noqa: S606 - the user asked to open this path
        elif sys.platform == "darwin":
            subprocess.Popen(["open", target])
        else:
            subprocess.Popen(["xdg-open", target], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except OSError:
        return False
    return True


# ---------------------------------------------------------------------------
# Clipboard
# ---------------------------------------------------------------------------

def _win32_set_clipboard(text: str) -> bool:
    from ctypes import wintypes

    user32 = ctypes.WinDLL("user32", use_last_error=True)
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    user32.OpenClipboard.argtypes = [wintypes.HWND]
    user32.SetClipboardData.argtypes = [wintypes.UINT, wintypes.HANDLE]
    user32.SetClipboardData.restype = wintypes.HANDLE
    kernel32.GlobalAlloc.argtypes = [wintypes.UINT, ctypes.c_size_t]
    kernel32.GlobalAlloc.restype = wintypes.HGLOBAL
    kernel32.GlobalLock.argtypes = [wintypes.HGLOBAL]
    kernel32.GlobalLock.restype = ctypes.c_void_p
    kernel32.GlobalUnlock.argtypes = [wintypes.HGLOBAL]
    kernel32.GlobalFree.argtypes = [wintypes.HGLOBAL]
    CF_UNICODETEXT, GMEM_MOVEABLE = 13, 0x0002

    data = text.encode("utf-16-le") + b"\0\0"
    if not user32.OpenClipboard(None):
        return False
    try:
        user32.EmptyClipboard()
        handle = kernel32.GlobalAlloc(GMEM_MOVEABLE, len(data))
        if not handle:
            return False
        pointer = kernel32.GlobalLock(handle)
        if not pointer:
            kernel32.GlobalFree(handle)
            return False
        ctypes.memmove(pointer, data, len(data))
        kernel32.GlobalUnlock(handle)
        if not user32.SetClipboardData(CF_UNICODETEXT, handle):
            kernel32.GlobalFree(handle)
            return False
        return True  # the clipboard owns the memory now
    finally:
        user32.CloseClipboard()


def _win32_get_clipboard() -> str:
    from ctypes import wintypes

    user32 = ctypes.WinDLL("user32", use_last_error=True)
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    user32.OpenClipboard.argtypes = [wintypes.HWND]
    user32.GetClipboardData.argtypes = [wintypes.UINT]
    user32.GetClipboardData.restype = wintypes.HANDLE
    kernel32.GlobalLock.argtypes = [wintypes.HGLOBAL]
    kernel32.GlobalLock.restype = ctypes.c_void_p
    kernel32.GlobalUnlock.argtypes = [wintypes.HGLOBAL]
    CF_UNICODETEXT = 13

    if not user32.OpenClipboard(None):
        return ""
    try:
        handle = user32.GetClipboardData(CF_UNICODETEXT)
        if not handle:
            return ""
        pointer = kernel32.GlobalLock(handle)
        if not pointer:
            return ""
        try:
            return ctypes.wstring_at(pointer)
        finally:
            kernel32.GlobalUnlock(handle)
    finally:
        user32.CloseClipboard()


def set_clipboard_text(text: str) -> bool:
    """Copies `text` to the system clipboard. Returns False when no clipboard is available."""
    if sys.platform == "win32":
        return _win32_set_clipboard(text)
    for command in (["pbcopy"], ["wl-copy"], ["xclip", "-selection", "clipboard"],
                    ["xsel", "--clipboard", "--input"]):
        if shutil.which(command[0]):
            try:
                subprocess.run(command, input=text.encode("utf-8"), check=True, timeout=5)
                return True
            except (OSError, subprocess.SubprocessError):
                continue
    return False


def get_clipboard_text() -> str:
    """Text on the system clipboard ("" when empty or unavailable)."""
    if sys.platform == "win32":
        return _win32_get_clipboard()
    for command in (["pbpaste"], ["wl-paste", "--no-newline"], ["xclip", "-selection", "clipboard", "-o"],
                    ["xsel", "--clipboard", "--output"]):
        if shutil.which(command[0]):
            try:
                done = subprocess.run(command, capture_output=True, check=True, timeout=5)
                return done.stdout.decode("utf-8", errors="replace")
            except (OSError, subprocess.SubprocessError):
                continue
    return ""
