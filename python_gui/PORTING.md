# Porting contract: C++ GUI (src/gui) to the Python GUI (python_gui/pancake_gui)

The Python GUI must look and behave like the C++ GUI on `main` (src/gui, 12.4k
lines). The audience is LGE engineers and their coding agents, who will read
and change this code. Plain, readable Python beats clever Python.

## Toolkit and dependencies

- Python 3.10+, Dear PyGui 2.3.1 (`import dearpygui.dearpygui as dpg`; its
  plots are ImPlot, the same library the C++ GUI uses), numpy. Nothing else
  outside the standard library. `python_gui/requirements.txt` pins them.
- Fonts: `third_party/fonts/` (Roboto-Regular for body, Roboto-Medium for
  headings, JetBrainsMono-Regular for logs), sizes as in `src/gui/theme.cpp`.

## One Python module per C++ file pair

`src/gui/foo.hpp` + `foo.cpp` become `python_gui/pancake_gui/foo.py`. Keep:

- Function, class, struct, enum and member names (C++ is already snake_case;
  drop the trailing `_` of private members: `case_` becomes `case`).
- `namespace gui` / `ui` / `theme` do not become modules; the file is the module.
- Structs become `@dataclass` with the same fields, the same defaults and the
  same units (SI everywhere, as in C++). `operator==` comes from dataclass `eq`.
- `enum class` becomes `enum.Enum` with the same member names.
- `std::filesystem::path` becomes `pathlib.Path`; `std::optional<T>` becomes
  `T | None`; out-parameters (`int& n_theta`) become return values (tuples).
- Header doc comments become docstrings. Keep the explanatory comments of the
  .cpp where they explain physics or a non-obvious rule; drop C++-only noise.
- Every user-visible string (labels, tooltips, notes, errors, units) is copied
  exactly. Same order of widgets, same sections, same defaults.

## The solver config: `solver_config.SimulationConfig` (already written)

The C++ GUI links the solver's `SimulationConfig`. Python does not port
`src/config.hpp`. Use `pancake_gui/solver_config.py`:

- `SimulationConfig.defaults(solver)` = C++ `SimulationConfig{}`;
  `SimulationConfig.load(path, solver)` = `load_from_file`.
- `cfg.get_float("R")`, `get_int`, `get_bool`, `get("cavitation_model")` (enum
  values are the config strings, e.g. `"FBNS"`), `get_path`, `get_all` for
  repeated keys (`inlet_circular`, `inlet_groove`, `inlet_species`).
- Setters: `set_float`, `set_int`, `set_bool`, `set`, `set_path`, `set_all`.
  C++ `cfg.R = x` becomes `cfg.set_float("R", x)`. The config key is the C++
  member name in almost all cases; when unsure, read `to_config_text()` in
  src/config.hpp, which lists every key and how its value is written.
- `cfg.to_config_text()` = C++ `to_config_text()`.
- `cfg.check(solver)` = C++ `validate()` plus table loading, done by the
  solver (`pancake --check`). Returns `.errors`, `.warnings`. It costs ~50 ms;
  call it where C++ calls `validate`, not every frame.
- Derived quantities the C++ GUI takes from `SimulationConfig` methods (for
  example `saturation_pressure()`, table interpolation) must be ported as plain
  functions in the Python module that needs them, from the C++ source.
- `solver_config.find_solver(override)` locates pancake(.exe).

## UI structure (Dear PyGui is retained mode; ImGui is immediate mode)

- `gui_app.GuiApp` owns the state (the C++ members, same names without `_`)
  and the main window, menu bar, docking layout and frame loop.
- Each panel module (`panel_geometry.py`, ...) exposes a class, e.g.
  `GeometryPanel(app, parent)`, that builds its widgets once inside `parent`
  and has `refresh()` to push `app.case` into the widgets (after load, undo,
  or a change made elsewhere). Widget callbacks write into `app.case` and call
  `app.mark_changed()`, exactly where the C++ code sets `changed = true`.
- Where the C++ layout changes with state (Advanced toggle, feed type,
  analysis type), show/hide items with `dpg.configure_item(tag, show=...)`,
  or rebuild only that group. Never rebuild a widget the user is typing in.
- Shared widgets (`ui_widgets.py`: section, primary_button, unit-aware value
  rows, wrapped notes, tooltips) and colours/fonts (`theme.py`) are used by
  every panel; do not re-create them locally.
- The status colours mean design risk: red = gas release (GC) expected or an
  error, yellow = borderline, green = safe (same as the C++ GUI).
- Long work (solver runs, result parsing) runs in threads or subprocesses; the
  UI thread only polls (as `SolverRunner` / `std::future` in C++).

## Command line (same as `pancake_gui.exe`)

`python -m pancake_gui [--open case.txt] [--run] [--fluids dir] [--screenshots dir] [--size WxH] [--solver path]`

Settings live in the same place as the C++ GUI's but in their own file
(`%LOCALAPPDATA%\PancakeGui\settings_python.txt`, `~/.config/pancake_gui/` on
Linux) so the two GUIs never overwrite each other. Scripted sessions (`--run`,
`--screenshots`) never write settings.

## Tests

`python_gui/tests/` (pytest). Port `tests/test_gui_case_model.cpp` to
`tests/test_case_model.py`. Tests that need the solver skip when
`find_solver()` fails.
