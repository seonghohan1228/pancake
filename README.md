# pancake

The current LGE mixture comparison uses the ten operating windows selected on
19 October, P01--P10, with matched gas-off/on conditions. The three newly selected
200, 500 and 1100 rpm measurements require their own runs. The user-selected
inner pressure/species criterion is `coupled_nonlinear_tolerance = 1e-8`;
outer thermal, load, property-domain and conservation checks remain separate.
Earlier 17-case results and unsuccessful attempts are retained. See
`cases/02f_lge_mixture_gas/README.md` for the conditional physical model.

`pancake` is a 2D finite-volume solver for compressible thin-film lubrication
in a journal bearing. It solves the Reynolds equation on a cylindrical
`(theta, z)` mesh with MPI parallelism and writes VTK/PVD results for ParaView.
The solver supports static eccentricity and an optional moving outer-bearing
model where the shaft remains fixed while pressure and viscous film forces move
the bearing housing. It also includes an optional first-pass film-averaged
energy equation for lubricant temperature and viscous heat generation.

The [model-selection guide](docs/MODEL_SELECTION.md) explains every main
physics choice, the differences between the two thermal formulations, physical
versus numerical unsteadiness, and the limits of comparisons with Ferron.
It distinguishes the coupled main source from the separate Ferron branch.

The [September 15 solver audit](docs/SOLVER_AUDIT_2026_09_15.md) records the
current performance repairs, inlet and energy corrections, workstation
measurements, and model choices still needing discussion. All model selectors
are retained. PETSc stopping options now take precedence over per-solve defaults;
the coupled accepted-state residual and physical-domain checks remain mandatory.

Simulation campaigns follow the user's local-to-remote workflow: edit, compile
and run short checks locally; synchronize source and inputs to an isolated
remote directory; compile and run there; bring results and provenance back
locally. See [AGENTS.md](AGENTS.md#simulation-campaigns).

The [six-case FW68D campaign](cases/02d_fw68d_steady_six/README.md) now uses
pressure-derived groove mass/enthalpy exchange, constant mass-specific heat,
and full-profile temperature and conservation checks. The bearing position
is solved by force balance. Saved steady fields accelerate later trials;
they do not replace any convergence checks. See the September 28 repair
section in [PHYSICS.md](PHYSICS.md) for equations and model limits.

For a feature-level record of substantive project contributions, see
`docs/PROJECT_CONTRIBUTIONS.md`.

## Coupled cavitation and heating (2026-09-07)

`cavitation_model = COUPLED` solves pressure, oil mass, dissolved and free
species mass, and optionally film temperature together. It supports ideal
air and a native fixed-blend R410A Helmholtz EOS. Gas compressibility, release,
absorption, viscous heating, compression work and phase-transfer energy use
the same conserved state and face fluxes. Both pressure ends allow reverse
flow; a groove, circular hole or no internal inlet is supported.

Read [the conservation model](docs/COUPLED_CAVITATION.md),
[the energy equation](docs/COUPLED_ENERGY.md) and
[R410A thermodynamics](docs/R410A_EOS.md) before preparing a mixture run.
Use `temperature_model = ENERGY_EQUATION` to predict heating. Mixture
caloric properties must be supplied explicitly; example campaign constants
are synthetic and must not be treated as an FW68D calibration.

The [detailed implementation review](docs/COUPLED_IMPLEMENTATION_REVIEW.md)
explains the defects and their consequences. The
[workstation comparison report](cases/90_diagnostics/coupled_validation/SUMMARY.md)
contains before/after curves, thermal results and the failed gas-cavity
experimental comparison.

The current implementation passes all 65 CTest checks on native Windows
and the remote Linux workstation, including MPI checks. These establish conservation,
analytic limits and thermodynamic implementation. They do not establish
experimental accuracy for FW68D. Oil vapor uses the negligible-mass JFO
limit; separate condensed refrigerant and blend fractionation are not
resolved. The steady finite-volume thermal path resolves film layers and
conjugate solids; the transient thermal Newton state retains one mean
temperature per film cell.

`COMPOSITION_TABLE` viscosity uses actual dissolved mass fraction and
temperature, with strict table bounds. A traceable
[FVC68B–R410A table](cases/ref_data/fvc68b_r410a_1999_viscosity.md) tests this
path; **FVC68B is not FW68D**, and its 23–65°C data do not cover 20–80°C.
No CoolProp runtime dependency is added to the C++ solver. Python validation
scripts use NumPy and Matplotlib and record the run machine and MPI count.

The 2026-10-19 conditional LGE follow-on in
[02f_lge_mixture_gas](cases/02f_lge_mixture_gas/README.md) compares matched
steady COUPLED runs with refrigerant release disabled/enabled, using the full
`nu(c,T)` chart, strict bubble-pressure support, and resolved cross-film/solid
thermal conduction. Its 30 mass% and absolute-chart-basis interpretation,
pure-oil density law and R410A caloric analogue are conditional assumptions;
all 34 configurations passed input checks. Matched 48×16 relaxation-0.3 pilots
passed strict raw-field acceptance. The isolated remote build passed 65 tests
and the full campaign is running; campaign-level gas effects remain pending.

## Earlier audit and repaired segregated model

The dated paragraphs below record the state before COUPLED was implemented.
Their statements that R410A is unavailable and that pressure/volume coupling
is unresolved describe that earlier implementation.

**2026-09-07 update:** the target fluid is FW68D with air or R410A, at 20–80 °C,
with reservoirs up to 20 bar absolute and R410A charging near 10 bar. See the
[detailed physics and boundary review](docs/FW68D_CAVITATION_REVIEW.md) for
mechanisms, literature comparisons, remaining model gaps and additional plots.
Axial reverse-flow reservoirs now have independent temperature, dissolved
concentration and entrained-gas inputs. Absorption can have a separate rate
through `gas_absorption_rate`. Conflicting pressure reservoirs below the
`LOCAL_PSAT` effective floor are rejected rather than silently raised.

The new [material/kinetic diagnostics](cases/90_diagnostics/cavitation_requirements/README.md)
use task-local CoolProp 7.2.0, NumPy and Matplotlib. CoolProp supplies independent
pure-R410A property checks only; no R410A EOS backend or FW68D dataset has been
added to the bearing solver. All 40 regression tests execute successfully on
both Windows and Linux, including the new boundary and kinetic assertions.

Use **FBNS** as the equilibrium, mass-conserving Reynolds baseline. It is
numerically verified against the exact 1-D free-boundary problem. The oil-air
gas model is experimental; **R410A is not implemented** and is now rejected
instead of silently selecting propane. There is no separately transported
vapor phase or latent-heat closure.

The [physics audit](docs/PHYSICS_AUDIT_2026-09.md) reviews branches, history and
validation evidence, and records conservation/property repairs. Both native
Windows and Linux pass 40 regression tests. This is numerical verification,
not validation of either proposed experimental fluid system.

[Previous-versus-repaired plots](cases/90_diagnostics/physics_comparison/SUMMARY.md)
show unchanged steady Ferron/optical pressure and temperature fields, but a
closed release test loses 11.55% of its gas in the old solver. The repair
conserves that inventory. A longer oil-air run exposes alternating pressure
and load that do not disappear when the timestep is halved twice. Do not use
those gas-coupled load histories as experimental predictions. The comparison
scripts use NumPy/Matplotlib, installed in a task-local directory for this run.

Two-phase runs should enable `diagnostics_interval = 1` and inspect
`gas_volume_excess` and `gas_eos_defect` alongside mass residuals: a converged
pressure solve can still leave inconsistent gas volume after the split update.
Steady diagnostics now include `coupling_R_g`. Failed nonlinear solves or a
minimum-film stop return exit code **4**; case scripts must honor it. Transient
exchange no longer uses `void_coupling_relaxation`.

Transient VTK output now starts with the unadvanced initial state at `t = 0`.
The driver advances geometry and fields to each reported time and shortens the
last interval to end exactly at `end_t`; `end_t = 0` writes the initial state
only. The old driver took an extra step. Rerun transient comparisons affected
by that convention. Geometry still uses the previous step's fluid force.

Reproduction scripts and synthetic inputs are in
[the audit verification case](cases/90_diagnostics/physics_audit/README.md).
Reruns preserve unrelated files in `output_dir` and replace only files
matching the solver's output naming conventions, and only in the solver's own
layout (top level, `processorN/`, `flat/`, `flat/processorN/`). Other
subfolders are never entered. A directory holding `.pancake_archive_root` is
refused as `output_dir`; the default is `results/_default_run`.

The current Windows development workflow uses **MSYS2 MINGW64**. Visual Studio
is not required to build or run the native solver or GUI in the current code.

## Current Windows Workflow

This workflow builds:

```text
C:\Dev\pancake\build-windows-mingw\pancake.exe
C:\Dev\pancake\build-windows-mingw\pancake_gui.exe
```

`pancake_gui.exe` is a single self-contained executable: the C/C++ runtime is
statically linked and it depends only on Windows system DLLs, so it runs
standalone. `pancake.exe` (the solver) still needs Microsoft MPI plus its
PETSc/MinGW runtime DLLs, which the build copies beside it so File Explorer
launches work after Microsoft MPI is installed. Both executables embed the
shared logo from `src/pancake.ico`.

### 1. Install Prerequisites

Install Microsoft MPI Runtime and SDK:

- Download: <https://www.microsoft.com/en-us/download/details.aspx?id=105289>
- Install both `msmpisetup.exe` and `msmpisdk.msi`.

Install MSYS2:

- Download: <https://www.msys2.org/>
- Open **MSYS2 MINGW64** from the Start menu.

Update MSYS2:

```bash
pacman -Syu
```

If MSYS2 asks you to close the terminal, close it, reopen **MSYS2 MINGW64**,
then run:

```bash
pacman -Syu
```

Install the build packages:

```bash
pacman -S --needed git base-devel mingw-w64-x86_64-toolchain \
  mingw-w64-x86_64-cmake mingw-w64-x86_64-ninja \
  mingw-w64-x86_64-pkgconf mingw-w64-x86_64-msmpi \
  mingw-w64-x86_64-petsc
```

### 2. Clone

From **MSYS2 MINGW64**:

```bash
mkdir -p /c/Dev
cd /c/Dev
git clone https://github.com/seonghohan1228/pancake.git
cd /c/Dev/pancake
```

If the repository already exists:

```bash
cd /c/Dev/pancake
```

### 3. Configure And Build

From **MSYS2 MINGW64**:

```bash
cd /c/Dev/pancake
cmake --fresh --preset windows-native-mingw
cmake --build --preset windows-native-mingw-release
```

From PowerShell, use the same preset from `C:\Dev\pancake`:

```powershell
cmake --fresh --preset windows-native-mingw
cmake --build --preset windows-native-mingw-release
```

The preset prepends `C:\msys64\mingw64\bin` to `PATH`, which prevents the
silent `cc1plus.exe` missing-DLL failure that can happen in a plain PowerShell
session.

Expected configure output includes:

```text
PETSc pkg-config module: petsc-dmo
```

If it mentions `petsc-sso`, CMake found the serial PETSc package. Re-run the
fresh configure command above from **MSYS2 MINGW64**.

### 4. Run

Single process:

```bash
cd /c/Dev/pancake/build-windows-mingw
./pancake.exe -c config.txt
```

MPI run:

```bash
cd /c/Dev/pancake/build-windows-mingw
mpiexec -n 2 ./pancake.exe -c config.txt
```

Check or expand a config without running (no MPI, no output folder):

```bash
./pancake.exe -c config.txt --check         # prints "warning: ..." / "error: ..."; exit 1 on errors
./pancake.exe -c config.txt --print-config  # every key with its value, defaults filled in
./pancake.exe --print-config                # the default config
./pancake.exe --version                     # pancake 1.0.0 (source <hash>, git <commit>, built <date>)
./pancake.exe --help                        # usage and exit codes
```

Case values are checked strictly: an option key with an unknown value
(`motion_model = STEADY_EQUILIBRUM`) or a number with trailing text (`R = 20mm`)
is an error naming the key. Values are SI without units. Exit codes: 0 finished,
1 invalid case, 3 results folder cannot be created, 4 stopped unconverged. Case
paths may hold any character (arguments are read as UTF-8 on Windows).

The Python GUI (`python_gui/`) uses these two flags instead of its own config
parser, so both GUIs validate a case with the solver's own rules.

GUI:

```bash
cd /c/Dev/pancake/build-windows-mingw
./pancake_gui.exe
```

You can also double-click `pancake_gui.exe` or `pancake.exe` in File Explorer
from `C:\Dev\pancake\build-windows-mingw`.

### 5. Test

```bash
cd /c/Dev/pancake
ctest --test-dir build-windows-mingw --output-on-failure
```

Current known status: the native build succeeds, the solver and GUI link, and
all checked-in tests pass.

## GUI Workflow

`pancake_gui.exe` is a design tool for compressor-bearing engineers (Dear ImGui
+ ImPlot on Win32 + Direct3D 11; sources in `src/gui/`, see `BUILD.md`,
`docs/GUI_ARCHITECTURE.md`, plan `docs/GUI_LGE_PLAN.md`, terms
`docs/GUI_GLOSSARY.md`). It drives `pancake.exe` as a subprocess. A Python
version with the same screens lives in `python_gui/` (see `python_gui/README.md`).

**Workflow.** A tree on the left (Geometry, Fluid, Operating conditions,
Boundary conditions, Mesh, Solution, Results) with a status light per step:
green complete, yellow input needed, red conflict (the case will not run, with
the reason in one sentence). Run is enabled only when every step is green; the
red reasons include the solver's own `SimulationConfig::validate()`. Each panel
has an Advanced toggle for tolerances, exact mesh sizes, tilt, and the settings
chosen automatically (shown read-only).

**Model choices.** Dissolved-gas release on or off (GC+VC or VC only), thermal
analysis on or off, steady or transient. Dissolved gas on runs FBNS with the
cavity held at the saturation pressure by default; "Gas transport (detailed,
slower)" switches to COUPLED. Every FBNS case uses the STRIATED cavity shear.
Thermal transient cases use a simplified thermal model and ask for confirmation
(with the time per revolution and the two-step route).

**Before Run.** Live geometry and mesh views; Sommerfeld number, saturation
pressure, pressure margin, the onset-chart verdict (gas release expected /
borderline / not expected, coloured as a design risk) and a run-time estimate
for the chosen core count.

**Results.** Key results (minimum film thickness, eccentricity, attitude angle,
friction torque and power loss, peak pressure, cavitated area, Lambda) with
design checks, field maps on the unwrapped film with a selectable angle zero,
polar pressure plot, profiles, transient histories with a cursor, gas on/off
comparison, sweeps with a live table and the onset chart, PNG/CSV export and a
one-page HTML report. FBNS results show the void fraction 1 - theta; gas fields
appear only for COUPLED results.

**Fluids.** Oil-refrigerant pairs live in `fluids/` next to the exe (format:
`fluids/README.md`) and are edited in the fluid library dialog. The shipped
`example_vg68_rx` pair is synthetic, example only, not for design.

**Terminal.** Every case is a config file: `pancake.exe -c <case.txt>`
reproduces it (`mpiexec -n N` for N cores); the results window shows and copies
the exact command, and sweeps write `run_all.ps1` / `run_all.bat`. Configs from
earlier campaigns open in the GUI; settings it does not show are kept on save
(the file is patched, not rewritten).

**Standalone binary.** The GUI is a single statically linked exe (embedded
fonts, Windows DLLs only) that writes only under `%LOCALAPPDATA%\PancakeGui\`.
`tools/make_release.ps1` builds the release folder.

The Windows application logo is embedded from `src/pancake.ico` in both
`pancake.exe` and `pancake_gui.exe`. The editable source-style logo is
`src/pancake_logo.svg`.

For `JFO`, axial `DIRICHLET` and `INLET_OUTLET` inflow boundaries are
configured by pressure. The solver derives the boundary film content internally
from `bc_z_*_val`, `p_cav`, and `bulk_modulus`:
`theta = exp((max(p_bc, p_cav) - p_cav) / bulk_modulus)`. Legacy
`bc_z_*_theta` keys are still parsed for old files but are ignored by the solve
and are no longer emitted by the GUI. Pressure supply inlets use the same EOS
conversion, so realistic bulk modulus values are important for sane
film-content magnitudes. The solver initializes the pressure field uniformly
from the first non-Neumann outlet pressure, not from supply-groove pressure.
Supply inlets are still imposed during the solve.

`cavitation_model = FBNS` solves the same JFO conditions as a complementarity
problem instead of through the Elrod-Adams bulk-modulus formulation. It imposes
`p - p_cav >= 0`, `theta_full - theta >= 0` and
`(p - p_cav)(theta_full - theta) = 0` directly via
the Fischer-Burmeister function and a Newton iteration with a Schur reduction
(Woloszynski, Podsiadlo & Stachowiak, Tribol. Lett. 58:18, 2015). There is no
artificial bulk modulus and no switch function, so `bulk_modulus` is unused on
this path. On the exact 1D benchmark of `cases/00c_jfo_verification` it places
the rupture front within one cell at every resolution from 120 to 960
circumferential cells, where `JFO` is 7-13 cells off, and it converges in four
Newton iterations independent of grid size. Scope: `temperature_model`
`ISOTHERMAL` or `ENERGY_EQUATION`, `fluid_property_model` `CONSTANT`,
`SINGLE_PHASE` (so THD runs with temperature- and pressure-dependent oil
properties are supported) or `TWO_PHASE`, `cavitated_film_model` `FULL_FILM` or
`STRIATED`, `DIRICHLET`/`NEUMANN` axial boundaries, `cross_film_thermal_model`
`POLYNOMIAL`; steady or transient, static or moving bearing, MPI-parallel.
Temperature reaches the solver through its per-cell Poiseuille mobility, which is
frozen inside each Newton solve and refreshed by the outer Picard loop, exactly
as on the Elrod path.

With `cross_film_thermal_model = POLYNOMIAL` that mobility is the generalized
(Dowson) one, `rho_l F2`, and the Couette flux is carried by `2 F1/F0` instead of
`h` — so `mu(T(y))` acts inside the film integrals rather than through a
depth-averaged viscosity. `CrossFilm::update` rebuilds the integrals once per
outer iteration, before the Newton solve, so they are frozen coefficients like
`mu` and both Jacobian blocks, the linearity of the mass balance and the
quadratic Newton rate are unchanged. See PHYSICS.md sections 7.3.9 and 13.1.3.

Under `TWO_PHASE` the full-film ceiling `theta_full` drops from 1 to
`1 - alpha_gas`, because the released gas occupies part of the gap and the liquid
can only fill what is left. `alpha_gas` is lagged (the gas path runs after the
flow solve), so it is a coefficient of the Newton solve rather than an unknown and
both Jacobian blocks keep their gas-free forms. The ceiling has one definition,
`FullFilm::bound` in `src/full_film.hpp`, which every full-film test in the solver
reads; it returns exactly 1 for every model other than FBNS + `TWO_PHASE`, so the
Elrod and Gumbel paths are unchanged bit for bit. The `alpha_gas <-> theta`
feedback this opens takes the same under-relaxation lever the Elrod void-coupled
path uses, `void_coupling_relaxation` (default 0.3); on a strongly supersaturated
feed it is worth lowering. See `docs/FBNS_GAS_COUPLING.md` for the limits.

Still rejected at config validation rather than silently ignored:
`gas_pressure_coupling = VOID_COUPLED` (it makes the cavitation plateau a per-cell
field that only the Elrod outer loop advances), the cross-film thermal model, and
`INLET_OUTLET` axial boundaries - use `cavitation_model = JFO` for
those. Tuning keys: `fbns_max_iters`,
`fbns_tol`, `fbns_relaxation`, and `fbns_pressure_scale` (0 = derived from the
operating point; it conditions the Fischer-Burmeister function and rarely needs
setting). See PHYSICS.md §7.3.

The inlet editor switches between `GROOVE` and `CIRCULAR`. Saving writes the
selected inlet as the active config line and keeps the unused inlet form as a
comment for quick switching later.

The `film_content` output is the Elrod/JFO universal variable used by the
solver. Cavitated cells are below `1`, and compressed full-film cells can be
above `1`; the GUI and VTK output do not clamp those values.
In MPI runs, the Elrod active-set loop synchronizes solved `theta` ghost cells
between outer iterations so rank boundaries use current cavitation flags, not
stale timestep data.

`motion_model = MOVING_BEARING` enables outer-bearing motion with the shaft
fixed in space. The initial moving-bearing position can be derived from
`e`/`attitude_angle_deg`, so the moving model starts from the same film
thickness as the static case. The hydrodynamic result used for motion is written
as `fluid_force_x`, `fluid_force_y`, and `fluid_force_z`. This is the total
fluid force applied to the moving bearing surface. Its components are
`pressure_force_x/y/z` for the pressure-only bearing-surface force and
`viscous_force_x/y/z` for the shear-only bearing-surface force. Legacy
`load_x/load_y/load_z` output requests are mapped to `pressure_force_x/y/z`
for older configs, but the solver no longer allocates duplicate `load_*`
fields. The independent applied load is written separately as `external_load_x`,
`external_load_y`, and `external_load_z`.
In the GUI, the applied load is entered as an in-plane magnitude/direction plus
an independent z component; saving converts those controls to
`external_load_x/y/z`.

Field solves (pressure/theta, temperature, gas transport) are backward-Euler
in time; only the bearing equation of motion has a selectable integrator
(`motion_time_method`: `EULER_EXPLICIT`, `EULER_IMPLICIT`, `CRANK_NICOLSON`,
`RK2`, `RK4`). The old `pressure_time_method` / `temperature_time_method` keys
never changed the field solves and have been removed; old configs still parse
with a one-line "ignored" warning.

Time-dependent load (2026-11-19, PHYSICS.md 12.1): `load_model = CONSTANT`
(default, `external_load_x|y|z`), `ROTATING` (`load_magnitude`,
`load_rotation_start_deg`, `load_rotation_speed` in rad/s) or `TABLE`
(`load_table_file` with rows `abscissa, a, b`; `load_table_abscissa = PHASE_DEG`
is periodic with `load_frequency` [Hz] and `load_phase_offset_deg`, `TIME_S` is
not; `load_table_format = POLAR` (magnitude N, direction deg) or `CARTESIAN`;
`load_table_scale`, `load_table_angle_offset_deg`). Rows are interpolated
linearly in their x and y parts; jumps between rows are kept.

`motion_coupling = IMPLICIT` (PHYSICS.md 12.2) solves the bearing motion by
backward Euler with the film force at the end of the step, iterating position
and film solve within the step. It removes the explicit stability limit
dt < 2 m / C_squeeze. Requires `motion_time_method = EULER_IMPLICIT`; controls
`motion_coupling_tolerance`, `motion_coupling_position_tolerance`,
`motion_coupling_max_iters`, `motion_coupling_fd_step`,
`motion_coupling_step_limit`. Every MOVING_BEARING transient writes
`results/motion.csv` (one row per step), and single-phase FBNS transients write
`results/final_state.dat`, which `steady_initial_state_file` reads back to
restart (PHYSICS.md 12.3).

`inlet_rotation_speed` [rad/s] turns every inlet about the axis in a TRANSIENT
run (default 0: fixed in the mesh frame; PHYSICS.md 12.4). Inlet cells stay
pressure reservoirs, so cells entering or leaving an inlet keep the liquid
balance closed.

Convection face interpolation is selectable per transported variable with
`theta_convection_scheme`, `thermal_convection_scheme`, and
`gas_convection_scheme` (`UPWIND` default; `LINEAR` — 2nd-order central, unbounded;
`VANLEER` — 2nd-order TVD, bounded; theta additionally accepts `TYPE_DIFFERENCING`
— central across full-film faces, upwind in cavitation, per Vijayaraghavan & Keith 1989). The Gumbel wedge term
uses the same scheme, so the two Reynolds paths discretize like-for-like.
`linear_rtol` controls the inner Krylov tolerance. `linear_ksp_type` (`BCGS`
default, plus `BCGSL`, `GMRES`, `FGMRES`), `linear_pc_type` (`ASM` default, plus
`BJACOBI`, `JACOBI`, `NONE`) and `linear_pc_overlap` (default 1) select the
Krylov method and preconditioner for every inner solve. The defaults are chosen
for rank-independence, not for the lowest cost per solve: the mesh is decomposed
in theta only, so every rank boundary cuts the flow direction of the
convection-dominated operators, and block Jacobi — which discards the coupling
across exactly those cuts — gets weaker as the rank count rises. Before
2026-08-05 that made a steady THD or Elrod solve diverge at one rank count while
the identical configuration converged at another. Additive Schwarz with one cell
of overlap keeps that coupling; on the Ferron THD force-balance iterate the total
Krylov iteration count is now flat in rank count (3723/3755/3761/3735 at 1/2/4/6
ranks, against 3723/4010/diverged/3961 before). `linear_solver_fallbacks`
(default 2, 0 disables) is the number of escalation rungs a failed solve is
retried on — a different Krylov path, not merely a tighter one — before the run
aborts; retries cost nothing on a solve that converges and each one that fires is
logged. `diagnostics_interval` sets
the cadence of the per-step global mass-balance / convergence CSV written to
`<output_dir>/diagnostics.csv` (masses, boundary fluxes, inlet sources,
clamp-mass accounting, normalized residuals, Elrod outer iterations and flag
flips; see PHYSICS.md §15). Startup validation also reports laminar-regime
(Taylor number) and gas-saturation (`p_sat`) context warnings. A
grid-convergence study harness lives in `validation/grid_convergence/`.

Adding `mass_residual` to `output_fields` writes the per-cell liquid-continuity
residual of the converged mass-conserving state in `kg/s` (cell-integrated), which localizes
in 2D what the global balance can only report as one number: a defect in the
boundary or groove flux handling shows up as a hot cell, while the global
residual stays at solver tolerance because neighbouring errors cancel. Away from
groove cells, clamped cells and the rupture front the field must sit at round-off
of the barotropic conductance. The field is registered only when selected, so
runs that omit it are bit-identical. It is defined for `cavitation_model = JFO`
and `FBNS` (each mirroring its own solver's face fluxes); validation warns and
writes zeros otherwise. Both the solvers and this diagnostic assemble their
coefficients from one header, `src/reynolds_coefficients.hpp`, so the residual
reported is the residual of the operator actually assembled — including under the
cross-film model and `gas_pressure_coupling = VOID_COUPLED`, where local copies
had previously drifted. See PHYSICS.md §15.1.

`solution_mode = STEADY_STATE` runs one pressure/thermal solve at `t=0` and
skips bearing-motion advancement. This is intended for fast operating-point
checks. `TRANSIENT` now starts from the initialized outlet-pressure fields and
uses transient terms from the first solve. Set `omega_ramp_time > 0` to ramp
rotation linearly from zero to the configured `omega` over that physical time;
`omega_ramp_time = 0` applies full speed immediately.
For every transient `JFO` run — fixed or moving bearing — the
`rho*h*dtheta/dt` film-content capacity term is assembled in the theta solve;
the lagged `theta*dh_dt` squeeze source is added when geometry moves. Dropping
the capacity term is non-conservative, makes fixed-bearing transients
quasi-steady in `theta`, and can create artificial cavitation after startup.

`temperature_model = ENERGY_EQUATION` solves the film-averaged thermal balance
after the Reynolds solve and force post-processing. The solver writes
`temperature` and `heat_generation` when those fields are enabled in
`output_fields`. `heat_generation` is viscous dissipation per bearing surface
area in `W/m^2`. In `JFO`, the pressure-flow part of this heat source is
computed only from active full-film faces; cavitated cells and inactive
cavitation-front faces do not add Poiseuille heat. Large values at the
full-film side of a cavitation boundary are pressure-gradient dissipation, not
gas phase-change heat unless the opt-in gas model and mass-transfer rate are
enabled. Supply inlets fix pressure; under Elrod-Adams that pressure is
converted to film content internally. They do not impose temperature. Axial pressure-boundary inflow uses
`temperature_reference` as the external reservoir temperature, while axial
outflow uses an upwind zero-gradient temperature treatment. The wall
heat-transfer coefficients close the steady thermal balance. `ISOTHERMAL`
leaves the temperature field fixed but still refreshes `heat_generation` for
inspection.

`cross_film_thermal_model = POLYNOMIAL` (default `NONE`) replaces the
uniform-across-the-gap assumption of the energy equation with a reconstructed
`T(y)` profile. It is a single switch for three coupled things: the cross-film
profile, a conjugate wall model (circumferentially isothermal shaft whose
temperature is solved from the global film-to-shaft heat balance, plus 1-D radial
conduction through the bush to an outer convection boundary), and a generalized
Reynolds equation using Dowson's `F0/F1/F2` viscosity integrals in place of
`h^3/(12 mu)` (under both `cavitation_model = JFO` and `FBNS`). When it is active, `journal_heat_transfer`,
`bearing_heat_transfer`, `journal_wall_temperature` and
`bearing_wall_temperature` are ignored — the conjugate model replaces them, and
the config validator warns rather than letting them look effective. Its own keys
are `cross_film_profile_order` (2 or 4), `cross_film_quadrature_points`,
`cross_film_relaxation`, `shaft_ambient_heat_transfer`,
`shaft_ambient_area_ratio`, `thermal_ambient_temperature`,
`shaft_ambient_temperature`, `bush_thermal_conductivity`, `bush_outer_radius`,
`bush_outer_heat_transfer` and `bush_outer_temperature`. The two optional
surface temperatures use `thermal_ambient_temperature` when set to `0` or a
negative value. With `NONE` nothing in the module runs and results
are bit-identical to the model-free solver. The equations as implemented, and
the two stated approximations inside the order-4 collocation, are in PHYSICS.md
sections 13.1.2 and 13.1.3.

`bush_thermal_model` selects how the bush closes that flux, and is read only when
the cross-film model is active:

| value | bush model |
| --- | --- |
| `LOCAL` (default) | per-cell 1-D radial conduction in series with the outer surface. Every watt entering the bore leaves through the wall underneath it, so the bush surface can only peak where the film is hottest. |
| `CONDUCTION_2D` | reduced steady 2-D `(r, theta)` conduction in the bush annulus `[R, bush_outer_radius]`. Heat picked up in the loaded arc can leave at a different angular position. |

`CONDUCTION_2D` adds `bush_radial_cells` (default 16). Both models share
`bush_outer_boundary`, which is `CONVECTION` (Robin with
`bush_outer_heat_transfer` to `bush_outer_temperature`, falling back to
`thermal_ambient_temperature`; `0` is an adiabatic outer surface) or
`FIXED_TEMPERATURE` (that surface held at the same selected temperature — the
large-HTC limit, expressed exactly). The 2-D bush is z-collapsed: it consumes the
z-averaged film flux and returns one bore temperature per theta. Ferron's solid
model retains the axial term and applies \(h_b\) on the axial faces; those faces
are absent here. The scalar shaft closure likewise is not Ferron's r-z shaft
conduction model with 43 C axial-end temperatures. Its linear system is solved
directly once per outer iteration and costs about 10^7 flops at 720 x 16. `LOCAL`
with `CONVECTION` is bit-identical to
the solver before the option existed. See PHYSICS.md §13.1.2.1.

While the model is active, four optional output fields expose the film surfaces
the depth-averaged `temperature` cannot show. Select them in `output_fields`:

| field | meaning | unit |
| --- | --- | --- |
| `temperature_journal` | `T(eta=0)`, shaft-side film surface temperature | K |
| `temperature_bearing` | `T(eta=1)`, bush-side film surface temperature | K |
| `heat_flux_journal` | wall heat flux at the shaft-side surface | W/m^2 |
| `heat_flux_bearing` | wall heat flux at the bush-side surface | W/m^2 |

Both fluxes are **positive into the fluid**, the opposite sign to the internal
`q_shaft`/`q_bush` of PHYSICS.md §13.1.2, which are positive for heat leaving the
film: a cooled bush therefore gives a negative `heat_flux_bearing`, and an
adiabatic wall gives an identically zero field. `temperature` is unchanged by
this — it stays the depth-averaged `T_bar`, in absolute kelvin like every
temperature in the solver. The fields are evaluations of the same profile the
`F`-integrals integrate, are allocated only when selected (so an unselected run
is byte-identical), and selecting one with `cross_film_thermal_model = NONE` is a
config error rather than a field of zeros. VTK writes them as `T_journal`,
`T_bearing`, `q_journal`, `q_bearing`.

`groove_mixing_model` (default `PINNED`) controls hot-oil carry-over at fed
inlets. `PINNED` holds groove cells at `t_supply`, the historical behaviour.
`FIXED_LAMBDA` and `FLOW_WEIGHTED` instead impose
`lambda*t_supply + (1-lambda)*T_upstream`, taking `lambda` either from the
inlet's own token or from its supply flow rate against the solved upstream
Couette carry-over. Both read two optional trailing tokens on the inlet line:
`inlet_groove = theta width p_supply t_supply [lambda] [q_supply]`.

`fluid_property_model = CONSTANT` keeps the previous pure-oil behavior. The
new opt-in `SINGLE_PHASE` (oil + dissolved gas, single-phase) and `TWO_PHASE`
(adds a free-gas phase) modes add a liquid oil plus dissolved gas property layer
before the JFO cavitation solve. For propane/R290, the configurable
`solubility_model`, `density_model`, and `liquid_viscosity_model` keys use a
Henry's-law correlation or measured tables. All pressure inputs are absolute Pa; use `p_cav = 1e5` for an
atmospheric cavitation plateau, not `0` gauge. `config_r290_pz68.txt` is the
calibrated PZ68/R290 starting case for 40 C and 10 bar, and
`config_r290_pz68_quick.txt` is the same physics on a small smoke-test mesh.
Both use 10 bar supply/reference saturation with a 1 bar absolute sump/outlet
so the quick case actually releases gas in cavitated cells. They set Henry
solubility, dissolved-propane liquid-density mixing,
Andrade/Barus viscosity coefficients, finite-rate gas transfer, and
diffusivity explicitly. The solver validates required gas constants before a
run and rejects under-specified custom gas models.
For a THD run on a single-grade oil, `liquid_viscosity_model = POLYNOMIAL`
selects the Ferron, Frene & Boncompain (1983) quadratic
`mu(T) = mu * (k0 - k1*Tbar + k2*Tbar^2)` with coefficients `viscosity_poly_k0`,
`viscosity_poly_k1`, `viscosity_poly_k2` (defaults `1, 0, 0`, the identity).
**`Tbar` is the ratio of temperatures in degrees CELSIUS,
`T[C] / property_reference_temperature[C]`, not Kelvin** — that is the paper's
own convention and the only reading under which its coefficients reproduce the
oil. The config key itself stays in Kelvin like every other temperature; the
conversion happens inside the viscosity law. Ferron's ISO VG32 set is
`viscosity_poly_k0 = 3.287`, `viscosity_poly_k1 = 3.064`,
`viscosity_poly_k2 = 0.777` with `mu = 0.0277` and
`property_reference_temperature = 313.15`, which gives exactly `mu` at 40 C and
`0.0074 Pa.s` at 80 C. The law carries no pressure or dissolved-gas term (use
`EMPIRICAL` for those); `mu` is floored at `1e-3 * mu` with one warning per run
if the polynomial is extrapolated far enough to go negative. See PHYSICS.md
§13.2.1.

The effective film viscosity with free gas present is selected by
`mixture_viscosity_model`: **`MCADAMS`** (default; homogeneous reciprocal blend by
mass quality, correct asymptotes), `LINEAR` (mass-quality linear blend, Grando
2006, refrigerant-oil validated), or `DUKLER` (legacy void-weighted linear blend,
kept for comparison). All thin toward the configured `mu_gas`. The Henry tangent and `exp(a_c c_d)` viscosity correction
are calibrated at (10 bar, 40 C) only. For the full operating map, measured PTSV
data loads from a runtime-editable CSV via `solubility_table_file` /
`viscosity_table_file` (a `P_MPa,T_C,solubility_pct,viscosity_mm2s` grid;
`data/R290_PZ68S/r290_pz68s.csv` ships one) with `solubility_model = TABLE`
and `liquid_viscosity_model = TABLE`. The grid resolution is whatever the file holds (no
recompile); the kinematic table viscosity is converted to dynamic per cell with
the solution density, and the saturation surface is inverted to the local
bubble point. The solver writes
`rho_liquid_solution`, `mu_liquid_solution`, `mu`, `dissolved_gas`,
`free_gas_mass`, `alpha_gas`, and `gas_mass_transfer` diagnostics when
requested. Released free gas is transported as `free_gas_mass` with the
film-averaged velocity and resorbs only through the finite-rate transfer law;
it is no longer deleted just because a pressure inlet locally restores
full-film JFO `theta`. `theta` remains the liquid-content variable used by
Elrod-Adams. Pressure supply/inlet cells impose the configured incoming mixture
composition (`dissolved_gas_initial`, zero `free_gas_mass`, zero `alpha_gas`,
and zero local `gas_mass_transfer`). Axial pressure-boundary inflow uses the
same incoming mixture, while axial outflow convects dissolved gas and released
free gas out of the domain. The GUI exposes these selections and gas-property
constants in the Fluid Properties section with the Advanced toggle.

Several gated cavitation extensions complete the oil-refrigerant model (each
defaults to the prior behaviour; see PHYSICS.md §16 and PLAN.md Phase E).
`cavitation_threshold = LOCAL_PSAT` sets the onset to the local bubble point
`max(p_cav, p_sat(c_d,T))`, so the higher-release-pressure species (propane)
governs rupture rather than the oil `p_cav`. `gas_pressure_coupling =
VOID_COUPLED` lets released gas open void and relieve pressure (a void ceiling,
local plateau, and mixture compressibility) instead of being volumetrically
inert. `cavitated_film_model = STRIATED` weights Couette shear and heat
generation by the liquid fraction in cavitated cells. `consistent_boundary_flux`
re-floods cavitated axial-boundary cells at the physical Poiseuille rate. In
STEADY_STATE the coupled sweep iterates to a residual (`coupling_max_iters`,
`coupling_tolerance`) and `steady_gas_model` selects the steady gas treatment.
`config_r290_pz68_table.txt` exercises the table + LOCAL_PSAT + VOID_COUPLED +
STRIATED stack end-to-end.

Fast gaseous-cavitation smoke run:

```powershell
cd C:\Dev\pancake\build-windows-mingw
.\pancake.exe -c config_r290_pz68_quick.txt
```

When `velocity` is enabled in `output_fields`, VTK output writes `U` as the
active 3-component cell vector so ParaView reads it directly. Curved output
stores Cartesian `(U_X, U_Y, U_Z)` on the cylinder; flat output stores
`(u_theta, u_z, 0)` on the unwrapped plane. Resultant force/load/bearing
component fields are grouped into `Fp`, `Fv`, `F`, `Fext`, and `xB` vector
arrays rather than duplicate scalar component arrays.

`load_angle_deg` is a visualization reference angle measured from the positive
y axis. The solver still stores cylindrical `theta` from the positive x axis;
the GUI preview rotates the displayed circumferential coordinate so the load
reference is easier to inspect. Positive `load_angle_deg` follows increasing
solver `theta`, so the preview's zero column corresponds to
`theta = 90 deg + load_angle_deg`.

## Mixed lubrication (optional)

Rough-surface effects are off by default. Enable asperity contact and/or average
flow factors in the config:

```text
asperity_contact_model = GREENWOOD_TRIPP   # NONE | GREENWOOD_TRIPP
flow_factor_model = PATIR_CHENG            # NONE | PATIR_CHENG (JFO or FBNS only)
roughness_rq_shaft = 0.4e-6                # m, RMS
roughness_rq_bush = 0.8e-6                 # m, RMS
asperity_eta_beta_sigma = 0.04             # typical 0.03-0.05
asperity_sigma_over_beta = 1e-3            # typical 1e-4 to 1e-2
asperity_gt_k = 0                          # > 0: give K directly (overrides the two above)
contact_modulus = 107e9                    # Pa, 1/E' = sum (1-nu^2)/E
boundary_friction_coefficient = 0.1
```

Contact load is part of `fluid_force_*` (balanced against the load) and contact
friction is part of `friction_torque`; the separate `contact_force_*`,
`contact_friction_torque` and `contact_pressure` outputs show the contact share.
See PHYSICS.md, "Mixed lubrication". The sourced LGE parameter set is
`cases/contact_parameters_sourced_20261022.json`. The old `codex/gt-contact`
keys (`contact_model`, `contact_gt_k`, `contact_roughness_sigma`,
`contact_boundary_friction`) still parse with a deprecation warning.

## Output

Results are written under the configured `output_dir`. The default is
`results/_default_run`; from the repo root `results/` is a junction to the run
archive `D:\Seongho\Sim\pancake`, so a default run lands in
`D:\Seongho\Sim\pancake\_default_run`. Campaigns write to
`results/<campaign>/`. The archive root itself is refused as `output_dir`
(marker file `.pancake_archive_root`). Code stays in `C:\Dev\pancake`; remote
runs on afml-r6 are retrieved to the archive with
`python cases/retrieve_from_r6.py <remote_dir> <campaign> --remove` and are not
kept on the remote. See `AGENTS.md` (Where code and runs live).

Open `results.pvd` in ParaView for full visualization.
If a run exits with `Output directory setup failed` on Windows, close ParaView
or any preview using that result folder, or change `output_dir` for the next
run. The solver clears the selected output directory before writing new VTK/PVD
files so stale timesteps cannot be mixed into a new case.

## Project Layout

```text
src/
  config.hpp            SimulationConfig and text config parsing
  mesh.hpp/cpp          Structured cylindrical grid, MPI decomposition
  field.hpp/cpp         Scalar fields with ghost layers
  communicator.hpp/cpp  MPI ghost-cell exchange
  fluid_properties.hpp/cpp
                         Oil/dissolved-gas properties and free-gas source terms
  fvm.hpp/cpp           FVM operators
  energy.hpp/cpp        Film-averaged energy equation and heat generation
  journal_motion.hpp/cpp Moving-bearing state and time integration
  linear_system.hpp/cpp PETSc sparse system wrapper
  io.hpp/cpp            VTK/PVD writers
  reynolds.hpp/cpp      Reynolds equation assembly and post-processing
  reynolds_coefficients.hpp
                         Single definition of the assembled operator coefficients
                         (Poiseuille/Dowson mobility, Couette thickness and face
                         flux, void/EOS parameters), shared by reynolds.cpp,
                         fbns.cpp and diagnostics.cpp
  fbns.hpp/cpp          FBNS complementarity cavitation solver (cavitation_model = FBNS)
  gui/                  ImGui + ImPlot desktop GUI around pancake.exe
                        (see docs/GUI_ARCHITECTURE.md; built per BUILD.md)

third_party/
  fonts/, stb/          Assets embedded into pancake_gui.exe at build time

cmake/
  deploy_mingw_runtime.cmake  Copies required MinGW/PETSc DLLs beside pancake.exe
                              (the GUI is statically linked and needs none)
  embed_binary.cmake          Converts vendored fonts into C array headers

tests/
  test_*.cpp            Solver and physics regression tests

cases/
  VALIDATION_PLAN.md    Registered validation ladder and its acceptance gates
  00*/                  Discretization and JFO verification cases
  01*/                  Ferron THD reproduction and boundary-condition ladder
  02_optical_rig_sweep/ Optical-rig cavitation operating-window sweep
                        (pinned-eccentricity FBNS matrix over eccentricity,
                        speed and cavitation threshold; see its README for the
                        angle convention and the geometry it is frozen against)
```

## Linux

Linux remains supported from the same CMake source tree. Use `BUILDING.md` for
Linux and portability notes; use this README as the current Windows quickstart.

## Oil load and speed screening

[Case 02c](cases/02c_oil_corrected_geometry/README.md) provides a reproducible remote
steady-state scan for the optical rig at 0.210 Pa s and 937 kg/m3. It balances
1--5 kN at 250--2000 rpm with 1 bar absolute end and groove pressure, saves
pressure and filling-fraction contours, and checks selected points on a finer
grid. The user-confirmed geometry is 43 mm journal diameter, 40 mm length and
42.5 micrometre radial clearance. The groove geometry and prescribed 500 Pa
cavity floor remain assumptions. Case 02b used superseded geometry;
the results rank rigid, isothermal model conditions rather than validate oil
vaporization or certify experimental operating limits.


## FW68D / R410A digitized properties (2026-09-15)

[config_r410a_fw68d.txt](config_r410a_fw68d.txt) selects the new
[125-point property table](data/R410A_FW68D/README.md). Solubility uses absolute
pressure and temperature; kinematic viscosity uses actual refrigerant mass fraction
and temperature, including the pure-oil and pure-liquid-refrigerant endpoints.
Choose linear or logarithmic viscosity interpolation and endpoint clamping or range
rejection in the config or GUI.

Density is selectable as `CONSTANT` with `rho = 940`, or `LINEAR_TEMPERATURE` with
`density_temperature_intercept = 954.9` and `density_temperature_slope = -0.7284`.
The latter evaluates temperature in Celsius; solver temperatures remain Kelvin.
The property layer converts kinematic to dynamic viscosity using the selected density.
This adds no runtime dependencies. See the data README for calibration, ranges,
assumptions and the Python standard-library regeneration command.

## Optional experimental bubble solver

`PANCAKE_BUILD_BUBBLE=ON` additionally builds `pancake_bubble`. It preserves the
unfinished `feature/bubble` work separately from the journal-bearing solver and
is OFF by default. See [experimental/bubble/README.md](experimental/bubble/README.md)
for supported physics, limitations and build/test commands.

## FW68D comparison and MPI timing

The [FW68D campaign plan and short workstation benchmark](cases/90_diagnostics/fw68d_mpi_benchmark/README.md)
cover the requested 200/1500 rpm cavitation comparison, temperature-dependent
pure-oil viscosity, moving-bearing flow and reduced CHT. The timing fixture is
synthetic; the physical campaign still needs the experimental load and thermal
inputs. The driver records provenance and verifies convergence and final fields.
The [measured results](cases/90_diagnostics/fw68d_mpi_benchmark/RESULTS.md)
archive the coarse-grid scaling test and the G6 startup failure.
The plan uses the prior 720-by-192 mesh and 20-us timestep; the synthetic G6
startup hit the minimum-film guard, so its multicore choice remains unresolved.

## Six steady FW68D cases

The [A–F steady campaign](cases/02d_fw68d_steady_six/README.md) supersedes the
24-point transient plan. It preserves the supplied experimental inputs, uses
TC0 as inlet/ambient reference, and adjusts the bearing position within the steady pressure/cavitation/energy
iteration to balance the applied load. The specified 5 mm groove is opposite
the load; the 85 mm OD stainless housing uses estimated natural convection
to still oil at TC0. The runnable driver uses atmospheric groove/end reservoirs,
zero absolute cavity pressure, analogous PVE/stainless thermal properties, and
convective cooling from both shaft ends. Validation and accepted equilibrium
results are recorded with the campaign; failed trials are retained.


### FW68D load orientation correction (2026-09-28)

For `cases/02d_fw68d_steady_six`, the confirmed rig pushes the bearing upward
from below, while the groove remains at the top. Applied force is (0,+W) and
the required fluid-on-bearing force is (0,-W). The old downward-load campaign,
including its converged E result, was invalidated for experimental comparison.
Historical outputs are preserved; follow the case EXECUTION.md for corrected
validation and reruns.


Steady FBNS now computes at least one Newton correction before testing its
residual exit, so warm starts cannot falsely report zero outer pressure change.
The FW68D corrected campaign uses an upward applied bearing load, a fixed top
groove and force balance within the steady CFD iteration; earlier downward-load outputs are
invalid for this experiment. See the case EXECUTION.md for validation records.

Energy solves use temperature rise relative to the reference temperature to
avoid an absolute-Kelvin linear accuracy floor; physical temperatures and
acceptance tolerances are unchanged.


### Steady bearing-position equilibrium

Select `solution_mode = STEADY_STATE` and
`motion_model = STEADY_EQUILIBRIUM` to solve bearing position together with
steady pressure, cavitation and energy. Input eccentricity and attitude are
initial guesses. Each CFD coupling iteration can correct position using the
integrated fluid-force imbalance; no physical timestep or bearing inertia
controls this correction. The final force and thermal convergence checks must
all pass at the same position. `STATIC` remains a prescribed-position solve;
`MOVING_BEARING` retains its physical transient motion model.

FBNS accepts this mode with dissolved gas when the steady loop is defined:
SINGLE_PHASE (for example `cavitation_threshold = LOCAL_PSAT`) or TWO_PHASE
with `steady_gas_model = EQUILIBRIUM`. It reproduces the driver-side Newton
load balances of the LGE compressor and tester cases within 0.02 %.

The FW68D case driver retains the external natural-convection coefficient
iteration, but no longer fully converges a separate thermal CFD problem for
each force-Jacobian probe. See [PHYSICS.md](PHYSICS.md) for the equations and
the case execution record for validation status.

The repaired FW68D campaign uses finite-volume energy across the oil film
and three-dimensional conduction in the stainless housing. Both annular ends
and the cylindrical exterior lose heat to still oil at TC0. The 720 x 192
fluid mesh is retained, with 16 film layers and 16 radial/16 axial housing
cells. The native steady solve adjusts bearing position for force balance.
The requested inner pressure tolerance is 1e-6; force, temperature, mass and
energy checks remain independent. See [PHYSICS.md](PHYSICS.md) for equations,
natural-convection assumptions and sensor extraction. Intermediate fields
are exported every 50 iterations; a file named STOP in the output directory
requests a recoverable nonconverged stop after the current iteration.

### LGE thermal-expansion campaign (2026-10-17)

The A-F homogeneous free-expansion campaign, isolated remote workflow and numerical-resolution checks are documented in [THERMAL_EXPANSION.md](cases/02d_fw68d_steady_six/THERMAL_EXPANSION.md). It preserves the original thermal boundaries and corrected experimental torque.

All six cases completed with tighter matched nominal/expanded checks. Expansion
raises torque by 0.047-0.272% and slightly worsens all TC1-3 errors. It removes
less than 1% of the original torque discrepancy in the cases that improve.
The comparison, dimensions, residuals, iteration histories and raw evidence are
retained under `results/lge_thermal_expansion_20261017` in the parent checkout.

### LGE undersaturated mixture comparison (2026-10-18)

The [17-case mixture campaign](cases/02e_lge_mixture/README.md) preserves the
existing pure-oil coordinates and runs a conditional fixed-chart-30% viscosity
scenario at nominal geometry. Chamber pressure supplies the groove and both
ends; TC0 is the feed/liquid-bath proxy. Density and thermal analogues are
explicit, and refrigerant release is omitted. The viscosity-only table loader
accepts a single no-tracked-species curve without inventing solubility data.
The established driver accepts separate experiment/table paths, constant
density, an exterior buoyancy coefficient and a focused 16/32-layer check.
The initial M02 pilot failed the unchanged mass-balance criterion. All prior
attempts remain preserved. The corrected snapshot runs in the separate
`lge-mixture-20261018-corrected` remote directory with FBNS tolerances of 1e-10
normally and 1e-12 for refinement checks. Final verification uses the recorded
seed of the last cooling call. All 17 normal cases pass independent verification.
Bearing torque errors are -86.31% to -46.68%; TC1-3 errors are -0.134 to
+0.705 K, with a mean absolute error of 0.359 K. Tighter tolerances change
M02/M16 torque by only +0.03329%/+0.00970%. At tight tolerances, doubling M02's
film layers changes torque by 0.0000031% and probes by at most 0.000012 K.
These focused checks do not establish full mesh independence. All raw evidence,
including failed/interrupted attempts, has been retrieved and hash-verified in
`results/lge_mixture_20261018` in the parent checkout. The results CSV, inspected
overlay and methods are in its `analysis` directory; retained research records
are updated. Physical inputs and acceptance criteria are unchanged.
See the campaign methods for validity limits, remote execution and acceptance.

The [matched thermal gas comparison](cases/02f_lge_mixture_gas/README.md)
uses an optional `coupled_fbns_initialization` to obtain a cavitating starting
pressure/film-content field for the COUPLED solve. It preserves the imposed
load, geometry, composition, temperature and final convergence requirements.
The preliminary FBNS field is never accepted as the coupled result.
The resolved steady path damps the complete layer viscosity profile to settle
fill/viscosity feedback, then checks it against the unrelaxed constitutive law.
Saved inverse-viscosity layers support an independent campaign acceptance check.
The load search rejects unresolved trial positions directly so it can try a
smaller move; the main pressure state retains conservative pseudo-time recovery.
The 02f gas worker has no wall-clock deadline by default; `--timeout SECONDS`
opts into a bounded native solve. The former inherited two-hour limit stopped
progressing full-grid pilots. Their evidence is retained, and the retry keeps
all iteration, load, physical and conservation acceptance gates unchanged.

## LGE thermal sensitivity preparation

The [prepared campaign](cases/02d_fw68d_steady_six/SENSITIVITY_CAMPAIGN.md) separates incoming oil, groove supply and housing/shaft bath temperatures. Eight optional production equilibria have full-precision input differences and workstation commands. Baseline defaults and existing results are preserved.
