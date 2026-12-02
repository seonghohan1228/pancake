"""Reader for the solver's VTK XML output (port of src/gui/results.hpp/.cpp).

Result files are treated as untrusted input: any malformed content becomes a
readable error string, never an exception in the UI. `ResultsLoader` does all
parsing on a worker thread; the UI takes snapshots.

The solver writes ASCII VTK XML: ``results.pvd`` lists the steps, each step
is a ``<prefix>_<step>.pvts`` that names one serial ``.vts`` piece per MPI
rank. Pieces split the theta direction; every piece has the full z extent.
Binary or appended data is not read (the C++ GUI does not read it either);
such a file gives a "non-numeric data" error.
"""

from __future__ import annotations

import math
import re
import threading
import xml.etree.ElementTree as ElementTree
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

_MAX_PIECE_CELLS = 50_000_000
_MAX_GRID_EXTENT = 100_000


@dataclass
class StepInfo:
    """One saved timestep discovered from results.pvd / *.pvts files."""

    step: int = 0
    time: float = 0.0
    pvts: Path = field(default_factory=Path)  # parallel collection file for this step


@dataclass
class ResultGrid:
    """Assembled global cell-centred grid for one timestep.

    Fields are 1-D numpy arrays, row-major over cells: ``value[j * nx + i]``,
    i in theta, j in z. Vector fields are split into ``name.x``, ``name.y``,
    ``name.z``.
    """

    nx: int = 0  # theta cells
    ny: int = 0  # z cells
    step: int = 0
    time: float = 0.0
    theta_deg: np.ndarray = field(default_factory=lambda: np.zeros(0))  # cell-centre angle, size nx
    z_m: np.ndarray = field(default_factory=lambda: np.zeros(0))        # cell-centre axial position, size ny
    fields: dict[str, np.ndarray] = field(default_factory=dict)

    def field(self, name: str) -> np.ndarray | None:
        """The field called `name`, or None when the step does not have it."""
        return self.fields.get(name)


# ---------------------------------------------------------------------------
# File helpers
# ---------------------------------------------------------------------------

def _read_file(path: Path) -> tuple[bytes, str]:
    """(content, error); error is "Cannot open <path>" when the file cannot be read."""
    try:
        return Path(path).read_bytes(), ""
    except OSError:
        return b"", f"Cannot open {path}"


def _parse_xml(data: bytes, name: str) -> tuple[ElementTree.Element | None, str]:
    try:
        return ElementTree.fromstring(data), ""
    except ElementTree.ParseError as exc:
        return None, f"{name}: malformed XML ({exc})"


def _parse_extent(text: str | None) -> list[int] | None:
    """Six integers "x0 x1 y0 y1 z0 z1", or None when malformed."""
    if not text:
        return None
    parts = text.split()
    if len(parts) < 6:
        return None
    try:
        return [int(p) for p in parts[:6]]
    except ValueError:
        return None


_NAN_PAYLOAD = re.compile(r"(?i)^([+-]?nan)\(.*\)$")


def _parse_numbers(text: str) -> np.ndarray | None:
    """Whitespace-separated doubles; None when a token is not a number.

    Accepts what C strtod accepts in practice, including ``nan``, ``inf`` and
    the ``-nan(ind)`` spelling of some C runtimes.
    """
    tokens = text.split()
    try:
        return np.array(tokens, dtype=np.float64)
    except ValueError:
        pass
    values = np.empty(len(tokens))
    for k, token in enumerate(tokens):
        match = _NAN_PAYLOAD.match(token)
        try:
            values[k] = math.nan if match else float(token)
        except ValueError:
            return None
    return values


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _find(element: ElementTree.Element, name: str) -> ElementTree.Element | None:
    """First descendant (or self) whose tag is `name`."""
    for item in element.iter():
        if _local_name(item.tag) == name:
            return item
    return None


@dataclass
class _PieceData:
    extent: list[int]                 # point extents: theta lo/hi, z lo/hi, 0 0
    arrays: dict[str, np.ndarray]     # scalars + vector components


def _parse_vts_piece(path: Path) -> tuple[_PieceData | None, str]:
    """Parses the CellData arrays of one serial .vts piece."""
    name = path.name
    data, error = _read_file(path)
    if error:
        return None, error
    root, error = _parse_xml(data, name)
    if root is None:
        return None, error

    piece_tag = _find(root, "Piece")
    if piece_tag is None:
        return None, f"{name}: no <Piece> element"
    extent = _parse_extent(piece_tag.get("Extent"))
    if extent is None:
        return None, f"{name}: bad Piece Extent"

    cell_data = _find(piece_tag, "CellData")
    if cell_data is None:
        return None, f"{name}: no <CellData> section"

    cells = (extent[1] - extent[0]) * (extent[3] - extent[2])
    if cells <= 0 or cells > _MAX_PIECE_CELLS:
        return None, f"{name}: implausible cell count"

    piece = _PieceData(extent=extent, arrays={})
    for array in cell_data:
        if _local_name(array.tag) != "DataArray":
            continue
        array_name = array.get("Name", "")
        if not array_name:
            continue
        components_text = array.get("NumberOfComponents", "")
        try:
            n_components = int(components_text) if components_text else 1
        except ValueError:
            n_components = 0
        values = _parse_numbers(array.text or "")
        if values is None:
            return None, f"{name}: non-numeric data in '{array_name}'"
        if n_components == 1:
            if values.size != cells:
                return None, (f"{name}: '{array_name}' has {values.size} values, "
                              f"expected {cells}")
            piece.arrays[array_name] = values
        elif n_components == 3:
            if values.size != cells * 3:
                return None, f"{name}: vector '{array_name}' has wrong size"
            xyz = values.reshape(cells, 3)
            piece.arrays[array_name + ".x"] = xyz[:, 0].copy()
            piece.arrays[array_name + ".y"] = xyz[:, 1].copy()
            piece.arrays[array_name + ".z"] = xyz[:, 2].copy()
        # Other component counts are skipped, as in the C++ reader.
    return piece, ""


# ---------------------------------------------------------------------------
# Public parsing functions
# ---------------------------------------------------------------------------

def parse_pvd(output_dir: str | Path, prefix: str) -> tuple[list[StepInfo], str]:
    """Parses a results.pvd collection into step infos (sorted by step).

    Returns ``(steps, error)``. Without a readable pvd (for example a run
    cancelled before the collection was written) the ``<prefix>_<step>.pvts``
    files of the folder are listed instead, with time = step number.
    """
    output_dir = Path(output_dir)
    steps: list[StepInfo] = []
    error = ""
    data, _ = _read_file(output_dir / "results.pvd")
    if data:
        root, _ = _parse_xml(data, "results.pvd")
        datasets = [] if root is None else [e for e in root.iter() if _local_name(e.tag) == "DataSet"]
        for dataset in datasets:
            file = dataset.get("file", "")
            if not file:
                continue
            try:
                time = float(dataset.get("timestep", "0") or 0.0)
            except ValueError:
                time = 0.0
            # file name is "<prefix>_<step>.pvts"
            underscore = file.rfind("_")
            dot = file.rfind(".pvts")
            if underscore < 0 or dot < 0:
                continue
            steps.append(StepInfo(step=_atoi(file[underscore + 1:dot]), time=time,
                                  pvts=output_dir / file))

    if not steps:
        try:
            entries = list(output_dir.iterdir())
        except OSError:
            entries = []
            error = f"Cannot list {output_dir}"
        for entry in entries:
            name = entry.name
            if len(name) < len(prefix) + 6:
                continue
            if not name.startswith(prefix + "_") or entry.suffix != ".pvts":
                continue
            step = _atoi(name[len(prefix) + 1:])
            steps.append(StepInfo(step=step, time=float(step), pvts=entry))

    steps.sort(key=lambda s: s.step)
    if not steps and not error:
        error = f"No results found in {output_dir}"
    return steps, error


def _atoi(text: str) -> int:
    """Leading integer of `text` like C atoi (0 when there is none)."""
    match = re.match(r"\s*([+-]?\d+)", text)
    return int(match.group(1)) if match else 0


def parse_step_grid(info: StepInfo) -> tuple[ResultGrid | None, str]:
    """Parses one .pvts and its piece .vts files into a grid.

    Returns ``(grid, "")``, or ``(None, error)`` on malformed input.
    Synchronous; used by `ResultsLoader` and by run-completion summaries.
    """
    pvts = Path(info.pvts)
    data, error = _read_file(pvts)
    if not data:
        return None, error or f"{pvts} is empty"
    root, error = _parse_xml(data, pvts.name)
    if root is None:
        return None, error

    grid_tag = _find(root, "PStructuredGrid")
    whole = _parse_extent(grid_tag.get("WholeExtent")) if grid_tag is not None else None
    if whole is None:
        return None, f"{pvts.name}: missing/invalid WholeExtent"

    grid = ResultGrid(nx=whole[1] - whole[0], ny=whole[3] - whole[2], step=info.step, time=info.time)
    if grid.nx <= 0 or grid.ny <= 0 or grid.nx > _MAX_GRID_EXTENT or grid.ny > _MAX_GRID_EXTENT:
        return None, f"{pvts.name}: implausible grid extent"

    sources = [pvts.parent / p.get("Source") for p in root.iter()
               if _local_name(p.tag) == "Piece" and p.get("Source")]
    if not sources:
        return None, f"{pvts.name}: no piece sources"

    total_cells = grid.nx * grid.ny
    for source in sources:
        piece, error = _parse_vts_piece(source)
        if piece is None:
            return None, error
        i0 = piece.extent[0]
        local_nx = piece.extent[1] - piece.extent[0]
        local_ny = piece.extent[3] - piece.extent[2]
        if i0 < 0 or i0 + local_nx > grid.nx or local_ny != grid.ny:
            return None, f"{source.name}: piece extent outside whole extent"
        for name, values in piece.arrays.items():
            target = grid.fields.get(name)
            if target is None:
                target = np.full(total_cells, np.nan)
                grid.fields[name] = target
            target.reshape(grid.ny, grid.nx)[:, i0:i0 + local_nx] = values.reshape(local_ny, local_nx)

    # Cell-centre coordinates come from the always-written helper fields.
    theta_rad = grid.field("theta_rad")
    z_m = grid.field("z_m")
    if theta_rad is not None:
        grid.theta_deg = theta_rad[:grid.nx] * 180.0 / math.pi
    else:
        grid.theta_deg = (np.arange(grid.nx) + 0.5) * 360.0 / grid.nx
    if z_m is not None:
        grid.z_m = z_m[::grid.nx][:grid.ny].copy()
    else:
        grid.z_m = np.arange(grid.ny) + 0.5
    return grid, ""


# ---------------------------------------------------------------------------
# Background loader
# ---------------------------------------------------------------------------

class ResultsLoader:
    """Discovers steps and loads grids on a worker thread.

    The UI calls `scan` / `load_step`, then polls `busy`, `revision`, and the
    snapshot accessors every frame.
    """

    def __init__(self) -> None:
        self._worker: threading.Thread | None = None
        self._busy = False
        self._revision = 0
        self._lock = threading.Lock()
        self._steps: list[StepInfo] = []
        self._grid: ResultGrid | None = None
        self._error = ""

    def scan(self, output_dir: str | Path, prefix: str) -> None:
        """Discover available steps under `output_dir` (worker thread). No-op while busy."""
        if not self._claim():
            return

        def work() -> None:
            steps, error = parse_pvd(output_dir, prefix)
            with self._lock:
                self._steps = steps
                self._error = error
                self._revision += 1
                self._busy = False

        self._start(work)

    def load_step(self, info: StepInfo) -> None:
        """Parse one step's grid (worker thread). No-op if already loading."""
        if not self._claim():
            return

        def work() -> None:
            try:
                grid, error = parse_step_grid(info)
            except Exception as exc:  # never let a bad file kill the loader
                grid, error = None, f"{Path(info.pvts).name}: {exc}"
            with self._lock:
                if grid is not None:
                    self._grid = grid
                self._error = error
                self._revision += 1
                self._busy = False

        self._start(work)

    def busy(self) -> bool:
        """True while a scan or load is running."""
        with self._lock:
            return self._busy

    def steps(self) -> list[StepInfo]:
        """Steps found by the last scan."""
        with self._lock:
            return list(self._steps)

    def grid(self) -> ResultGrid | None:
        """Last grid loaded (shared; treat as read-only)."""
        with self._lock:
            return self._grid

    def error(self) -> str:
        """Error of the last scan or load ("" when it succeeded)."""
        with self._lock:
            return self._error

    def revision(self) -> int:
        """Increments whenever steps/grid/error change, so the UI can react."""
        with self._lock:
            return self._revision

    def join(self) -> None:
        """Waits for the worker thread (used on shutdown and in tests)."""
        if self._worker is not None:
            self._worker.join()

    def _claim(self) -> bool:
        with self._lock:
            if self._busy:
                return False
            self._busy = True
        self.join()
        return True

    def _start(self, work) -> None:
        self._worker = threading.Thread(target=work, name="ResultsLoader", daemon=True)
        self._worker.start()
