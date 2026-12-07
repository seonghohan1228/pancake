# pancake GUI (Python)

A Python version of the pancake GUI. Windows, panels, labels, results and the
run workflow are the same as in `pancake_gui.exe` (the C++ GUI in `src/gui`).
It writes a case file (`config.txt` format) and runs the terminal solver
`pancake.exe` on it, so every run can also be repeated by hand with
`pancake.exe -c <case.txt>`.

Use it when you want to read or change the GUI itself: it is plain Python, one
module per screen or concept, with the same names as the C++ code.

## Install and start

Needs Python 3.10 or newer, the solver `pancake.exe`, and Microsoft MPI (the
same runtime the solver needs).

```powershell
python -m pip install -r python_gui/requirements.txt
python python_gui/run_gui.py
```

Options (the same as `pancake_gui.exe`, plus `--solver`):

```text
python python_gui/run_gui.py [--open case.txt] [--run] [--fluids dir]
                             [--screenshots dir] [--size WxH] [--solver path]
```

- `--open` opens a case; `--run` runs it and writes `gui_key_results.json`
  into its results folder; `--screenshots` saves every screen as PNG and exits.
- The solver is found in this order: `--solver` or the path set in Settings,
  `$PANCAKE_EXE`, next to `python_gui/` or one folder up, the repository build
  folders (`build-static`, `build-windows-mingw`, `build-linux`, `build`), then
  `PATH`.
- Fluid pairs are read from `fluids/` (or `--fluids`), as in the C++ GUI.

Settings are stored next to the C++ GUI's settings but in their own files
(`%LOCALAPPDATA%\PancakeGui\settings_python.txt` and `imgui_python.ini`;
`~/.config/pancake_gui/` on Linux), so the two GUIs do not overwrite each other.

## How it works

The C++ GUI links the solver's config code. The Python GUI asks the solver
instead, so both use the same parser and the same validation rules:

- `pancake.exe -c case.txt --print-config` returns every key with its value
  (defaults filled in). `pancake_gui/solver_config.py` wraps this as
  `SimulationConfig` with typed getters and setters.
- `pancake.exe -c case.txt --check` validates a case and prints `warning:` /
  `error:` lines. The GUI calls it when the case changes (about 50 ms).

Saving a case that was opened from a file keeps its text: unchanged lines stay
byte-identical, changed keys are rewritten in place, new keys are appended
(`config_text_patch.py`).

## Where things are

| Module | What it does |
|---|---|
| `gui_app.py` | Main window, menus, docking layout, case open/save, frame loop |
| `case_model.py` | Engineer inputs (`CaseModel`) and their mapping to and from solver keys |
| `config_text_patch.py` | Text-preserving save |
| `case_status.py`, `estimates.py` | Ready/blocked status, pre-run estimates (load, Sommerfeld number, onset chart) |
| `fluid_library.py`, `dialog_fluid_library.py` | Oil-refrigerant pairs in `fluids/` |
| `panel_*.py`, `workflow_tree.py`, `view_*.py` | Case setup panels, the workflow list, live geometry and mesh views |
| `run_control.py`, `solver_runner.py` | Run queue, comparison and batch runs, solver process and log parsing |
| `run_monitor.py`, `results_window.py`, `results_tabs.py` | Live monitor, key results, field maps, polar plot, profiles |
| `results.py`, `result_data.py`, `key_results.py` | Reading the solver's VTK/PVD output and computing key results |
| `exports.py`, `case_report.py` | CSV/PNG export and the HTML case report |
| `batch.py`, `onset_plot.py` | Parameter sweeps and the gas-release onset chart |
| `theme.py`, `ui_widgets.py`, `units.py`, `angle_reference.py`, `settings.py` | Look, shared widgets, display units, angle zero, user settings |

`PORTING.md` lists the rules the port follows (names, units, how C++ maps to
Python), which also apply when you change the code.

## Tests

```powershell
python -m pip install pytest
cd python_gui
python -m pytest tests -q   # tests/ is in the source package, not the release folder
```

The tests cover the case model (the C++ `test_gui_case_model` cases, plus a
byte-identical open/save round trip of every shipped example), result reading
and the solver runner. Tests that need the solver are skipped when it is not
found. A full run takes about 1.5 minutes.

## Differences from the C++ GUI

- Docked windows cannot be dragged to a new place; "Reset window layout"
  applies on the next start.
- Combo boxes have no tooltip per option.
- The polar plot fill is opaque (the grid draws on top of it).
- Annotation labels on plots can sit a few pixels from their C++ position.
- Load components that are zero by symmetry (for example `external_load_x` for
  a vertical load) can differ in the last digits (1e-13 N) from a file the
  C++ GUI wrote, because the two runtimes round `cos(90 deg)` differently.
