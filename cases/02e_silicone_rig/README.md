# Case 02e: silicone-oil optical rig, vaporous vs gaseous cavitation (2026-10-30)

Rev B optical rig (case 02 geometry) filled with 100 cSt silicone oil (PDMS),
eccentricity fixed by the riser. Steady pinned-eccentricity solves: load W and
friction torque are outputs.

## Inputs (user sign-off 2026-10-30)

| Item | Value | Source |
|---|---|---|
| Bore / journal | 50.000 / 49.300 mm (h5) | drawing |
| R, c, L | 24.65 mm, 350 um, 50 mm | drawing, case 02 |
| e, eps | 210 um, 0.60 | riser |
| Ends | 101325 Pa abs both ends, no groove | case 02 convention (see note) |
| Oil, 20 degC | mu = 0.105 Pa s, rho = 970 kg/m3 | estimate: 100 cSt at 25 degC, VTC 0.60, expansion 9.6e-4 1/K |
| Temperature | isothermal 20 degC | user |
| Grid | G6, 720 x 192 | frozen campaign grid |
| Vaporous | FBNS, SCALAR_PCAV, p_cav = 500 Pa | floor as case 02/02c |
| Gaseous | FBNS, TWO_PHASE AIR, LOCAL_PSAT, EQUILIBRIUM, alpha_max 0.9, mu_gas 1.8e-5 | case 05 template |

### Air solubility in 100 cSt PDMS at 1 bar, 20 degC

Ostwald coefficient L = 0.16-0.19 vol/vol (Gelest DMS-T21 data sheet, 25 degC;
US 4,640,792 gives 15.4 vol% for 20 cSt). With L = 0.175, taken
temperature-independent between 20 and 25 degC:

    rho_air = p / (R_air T) = 1e5 / (287.05 * 293.15) = 1.188 kg/m3
    c_sat   = L rho_air / rho_oil = 0.175 * 1.188 / 970 = 2.144e-4  (range 1.96e-4 to 2.33e-4)
    H       = c_sat / p = 2.144e-9 1/Pa

The gaseous runs start air-saturated at 1 bar (`dissolved_gas_initial = c_sat`),
so p_sat = 1e5 Pa.

**End-pressure note.** With ends exactly at p_sat = 1e5 Pa, the FBNS Schur
complement solve broke down near convergence (|G| = 3.5e-7, KSP DIVERGED_ITS on
all fallbacks), on both the Oct 11 Windows binary and acc20fd. Ends at 101325 Pa
(1.3 % above p_sat) converge. Applied to both modes so they share boundaries.

## Results

| rpm | mode | W [N] | force angle [deg] | torque [N m] | cavitated area | p_min [Pa] | p_max [Pa] |
|---:|---|---:|---:|---:|---:|---:|---:|
| 500 | vaporous | 133.4 | -90.0 | 0.1063 | 0.000 | 21549 | 181101 |
| 1000 | vaporous | 258.0 | -83.1 | 0.2114 | 0.051 | 500 | 264896 |
| 1500 | vaporous | 368.0 | -75.4 | 0.3142 | 0.099 | 500 | 351571 |
| 2000 | vaporous | 472.5 | -70.2 | 0.4158 | 0.135 | 500 | 438561 |
| 500 | gaseous | 64.0 | -34.8 | 0.0962 | 0.545 | 100000 | 173133 |
| 1000 | gaseous | 92.6 | -29.0 | 0.1895 | 0.625 | 100000 | 219263 |
| 1500 | gaseous | 110.3 | -26.0 | 0.2822 | 0.666 | 100000 | 252496 |
| 2000 | gaseous | 122.7 | -24.0 | 0.3747 | 0.693 | 100000 | 278418 |

### eps = 0.50 (e = 175 um), same inputs, run 2026-10-30

| rpm | mode | W [N] | force angle [deg] | torque [N m] | cavitated area | p_min [Pa] | p_max [Pa] |
|---:|---|---:|---:|---:|---:|---:|---:|
| 500 | vaporous | 98.3 | -90.0 | 0.0939 | 0.000 | 50761 | 151889 |
| 1000 | vaporous | 196.5 | -90.0 | 0.1877 | 0.0004 | 500 | 202455 |
| 1500 | vaporous | 284.9 | -84.4 | 0.2806 | 0.051 | 500 | 255688 |
| 2000 | vaporous | 363.6 | -79.2 | 0.3723 | 0.089 | 500 | 309564 |
| 500 | gaseous | 39.2 | -37.3 | 0.0874 | 0.528 | 100000 | 142685 |
| 1000 | gaseous | 53.0 | -30.6 | 0.1730 | 0.612 | 100000 | 165614 |
| 1500 | gaseous | 60.8 | -27.3 | 0.2584 | 0.656 | 100000 | 181092 |
| 2000 | gaseous | 66.1 | -25.1 | 0.3438 | 0.683 | 100000 | 192784 |

Vaporous 1000 rpm sits at cavitation onset (a few cells at p_cav). Run keys carry
an `e050_` prefix; the eps = 0.60 keys have none. Local archive
`silicone-rig-20261030-acc20fd_e050.tar.gz` (sha256 `60d3e963...2c40`, matched both sides).
Figures: `midplane_pressure_e050.png`, `cavity_maps_e050.png`.

Force angle is in the solver frame (line of centres at 0 deg, see case 02 README).
h_min = 140 um in every run.

- Vaporous 500 rpm stays full film (p_min = 21.5 kPa > p_cav).
- Gaseous rupture at p_sat = 1 bar cavitates 55-69 % of the film and cuts W
  by 52-74 %. Torque drops only 9-10 %: the Couette shear dominates.
- Check (vaporous 500 rpm, full film): Petroff 2 pi mu omega R^3 L / c = 0.0739 N m,
  times 1/sqrt(1 - eps^2) = 0.0924, plus e W / 2 = 0.0140, gives 0.106 N m
  against 0.1063 from the solver.

### Shaft deflection included, 2000 rpm (2026-11-02)

The riser offsets the shaft supports by 210 um toward theta = 0. The 30 mm steel
bar (E = 200 GPa, simply supported over 230 mm, point load at mid-span,
k = 48EI/L^3 = 3.137e7 N/m) bends under the film force, so the journal centre is
r = 210 um (1, 0) - Fp / k, where Fp is the solver's fluid force on the bearing.
`run_deflected.py` iterates pinned pancake solves with attitude_angle_deg = psi
until r changes by less than 0.05 um. pancake's own spring model
(`MOVING_BEARING`) advances only in TRANSIENT, and `STEADY_EQUILIBRIUM` accepts
no springs or dissolved gas, so the coupling is done outside the solver.

| mode | iterations | eps | psi [deg] | deflection [um] | W [N] | torque [N m] | cavitated area | peak p (mid-span) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| vaporous | 4 | 0.5857 | 3.75 | 14.47 | 453.9 | 0.4084 | 0.129 | 4.15 bar at 329 deg |
| gaseous | 3 | 0.5904 | 0.41 | 3.67 | 115.2 | 0.3711 | 0.693 | 2.67 bar at 338 deg |

Iteration 0 (eps = 0.6, psi = 0) reproduces the afml-r6 results exactly (472.5 N /
0.4158 N m and 122.7 N / 0.3747 N m). Run locally because afml-r6 was unreachable:
acc20fd built in this worktree with the windows-native-mingw preset, exe sha256
`42e8a276d71a58a926274d54b58ca0c7e7a688ce33b24593d0f46a9b986b94e0`, 8 ranks.
Archive `D:/Seongho/Sim/pancake/silicone-rig-deflected-20261102-acc20fd-local.tar.gz`
(sha256 `8ad4ca45...bdca`). Figure: `midplane_taps_deflected_n2000.png`.

Against the mid-span taps of run 20261102_140915 (0 deg at the top, positive with
rotation): the gaseous plateau (1.00 bar) matches the measured 0.96-0.98 bar and
the gaseous value at 0 deg (1.80 bar) matches 1.86 bar. The measured peak sits about
30 deg later than either model: 1.22 bar at -30 deg against 2.52 bar (gaseous), and
1.47 bar at +30 deg against 1.00 bar. Steel shaft bending rotates the film by only
0.4 deg (gaseous), so it does not explain the shift. The vaporous profile does not
match the taps.

**Riser eps_0 = 0.51 (178.5 um), user request 2026-11-02.** Same model, run
`python cases/02e_silicone_rig/run_deflected.py 2000 0.51`. A first eps_0 = 0.50
attempt was stopped before its first solve finished (folder `runs/e050_defl_vaporous_n2000_it0`,
incomplete).

| mode | iterations | eps | psi [deg] | deflection [um] | W [N] | torque [N m] | cavitated area | peak p (mid-span) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| vaporous | 4 | 0.5026 | 3.68 | 11.66 | 365.9 | 0.3732 | 0.091 | 3.12 bar at 323 deg |
| gaseous | 3 | 0.5044 | 0.29 | 2.16 | 67.8 | 0.3449 | 0.684 | 1.95 bar at 337 deg |

The gaseous peak (1.95 bar) now matches the measured 1.86 bar at 0 deg in magnitude,
but it still sits about 30 deg before the measured peak: at -30 deg the model gives
1.90 bar against 1.22 bar measured, and at +30 deg 1.00 bar against 1.47 bar.
Archive `D:/Seongho/Sim/pancake/silicone-rig-deflected-20261102-acc20fd-local_e051.tar.gz`
(sha256 `38e8e306...cb84`). Figure: `midplane_taps_deflected_n2000_e051.png`.

### 500 rpm against the reverse-rotation taps (2026-11-08)

Tap run 20261106_151659 turned the shaft backwards (telemetry: -500 rpm,
motor_direction -1; the 2000 rpm run was +1). The taps are mirrored,
theta = -tap angle, so theta again increases with rotation
(`plot_fields.py taps <csv> 500 0.51 reverse`). Riser eps_0 = 0.51, steel bar,
`run_deflected.py 500 0.51`.

| mode | eps | psi [deg] | W [N] | torque [N m] | cavitated area | mid-span p range |
|---|---:|---:|---:|---:|---:|---|
| vaporous | 0.5099 | 1.04 | 101.3 | 0.0949 | 0.000 | 0.49 to 1.54 bar (no rupture) |
| gaseous | 0.5070 | 0.25 | 40.5 | 0.0879 | 0.529 | 1.00 to 1.44 bar |

Measured: 1.27 bar at 0 deg, 1.17 at -30 deg, 1.06 at +30 deg, 0.98 elsewhere.
The vaporous film never ruptures and dips to 0.49 bar, against no reading below
0.976 bar. The gaseous profile fits once rotated in the rotation direction:

| speed | gaseous attitude (film force to line of centres) | best-fit rotation | RMS as run | RMS rotated |
|---|---:|---:|---:|---:|
| 2000 rpm forward | 25 deg | 31 deg | 0.31 bar | 0.08 bar |
| 500 rpm reverse | 37 deg | 41 deg | 0.17 bar | 0.08 bar |

The fitted rotation follows the model attitude angle and changes with speed. A
fixed tap-zero error would give a constant shift that changes sign when the
rotation reverses. This supports a journal that settles with its film force along
the riser direction (load-controlled), with 4-6 deg left over. Rotated, the
gaseous peak at 500 rpm is 1.43 bar against 1.27 measured (gauge 0.43 against
0.29 bar). Archive `..._e051_n0500.tar.gz`. Figure: `midplane_taps_deflected_n0500_e051.png`.

**Correction (2026-11-08, user).** The high-pressure side is -30 deg in both runs.
The tap mapping above (2000 rpm unmirrored, 500 rpm mirrored) is replaced by
theta = -tap angle at 2000 rpm and theta = tap angle at -500 rpm
(`plot_fields.py taps <csv> 2000 0.51 mirror`; `... 500 0.51`). Refit of the
rotation in the rotation direction under this mapping:

| speed | gaseous attitude | best-fit rotation | RMS as run | RMS rotated | vaporous best RMS |
|---|---:|---:|---:|---:|---:|
| 2000 rpm forward | 25 deg | +15 deg | 0.21 bar | 0.07 bar | 0.89 bar |
| 500 rpm reverse | 37 deg | +25 deg | 0.14 bar | 0.08 bar | 0.27 bar |

The gaseous profile still needs a forward rotation, now about 10-12 deg less than
its attitude angle, and it still changes with speed. The vaporous model fits at no rotation.
Figures `midplane_taps_deflected_n2000_e051.png` and `..._n0500_e051.png` were redrawn.

### Load capacity from the mid-span taps (2026-11-08)

The taps give p(theta) at z/L = 0 only, every 30 deg. Method (`plot_fields.py load <tap dir>`):

1. p_ref = mean of the near-1-bar taps (all but the load zone). A uniform ring pressure
   carries no net force, so only p - p_ref counts.
2. Trapezoid integral of (p - p_ref) e_r over the load zone and its two bracketing taps
   (-60 to +60 deg), times R L.
3. Axial factor kappa = mean over z of p - p_ref divided by its mid-span value: 2/3 for a
   parabola, or the gaseous model's own value W_2D / (R L |integral (p_mid - p_cav) e_r dtheta|).

| speed | experiment, kappa 2/3 to model | vaporous + gaseous (2-D) | same, through the 5 taps | vaporous only (2-D) | same, through the 5 taps |
|---|---|---:|---:|---:|---:|
| 2000 rpm | 66 to 82 N (kappa 0.82) | 70 N | 71 N | 373 N | 137 N |
| 500 rpm | 23 to 25 N (kappa 0.75) | 41 N | 29 N | 101 N | 40 N |

Rigid aligned shaft, riser eps_0 = 0.51, tap mapping as corrected above. At 2000 rpm the
gaseous model is inside the experimental range. At 500 rpm the five-tap procedure itself
loses about 30 % of the gaseous model's load (41 to 29 N): 30 deg spacing misses
part of the peak. On the same five taps the model gives 29 N against 23-25 N measured. The
vaporous model's sub-ambient film breaks step 1, so its five-tap value is not meaningful.
Figure: `load_capacity_taps.png`.

## Execution and evidence

- Host afml-r6, run folder `/media/user/새 볼륨1/pancake-runs/silicone-rig-20261030-acc20fd`.
- Source main `acc20fdbdf153ae67b61f383f1c17af41965a55b` (bundle sha256 008a452d...a0d1, HEAD verified).
- Executable sha256 `fd841b121a6e7db184801d4380f6aa2126a91a4ff8ebe71403ff2e4ca695ce92`.
- 12 ranks per run. All 8 runs report CONVERGED, liquid residual < 1e-18.
- Local copy: `D:/Seongho/Sim/pancake/silicone-rig-20261030-acc20fd/` (archive sha256
  `eb814c5c...61e8`, matched both sides). Local recompute of gaseous 2000 rpm metrics matches.

```sh
PANCAKE_EXE=$PWD/build-linux/pancake PANCAKE_NPROC=12 PANCAKE_MPI=mpirun \
  python3 cases/02e_silicone_rig/run_silicone.py
```

## Limits

- Oil properties at 20 degC are estimated from the 25 degC grade, not measured.
- Isothermal. At 2000 rpm the film dissipates about 87 W (torque x omega).
- No G6 grid study for this geometry. The G6 selection comes from the Ferron case.
- Gaseous model assumes instantaneous equilibrium release, which is an upper
  bound on the cavity. Real release lags, so the cavity would be smaller.

## COUPLED method comparison (2026-11-14, `codex/cc-silicone-coupled`)

Question: does the COUPLED method with local phase equilibrium, used for the
LGE tester predictions, reproduce the measured plateau pressure, tap profile
and bubble region of this rig? Source: 57b0b32, the same COUPLED source as the
accepted LGE mixture runs (lge-thermal-v2-20261029 hashes: source f0af672a,
executable cda350b6 on afml-r6). The FBNS results above used acc20fd, an
ancestor of 57b0b32.

`run_coupled.py` pins the journal at the converged FBNS position of each
eps0 = 0.51 point (A-V, B-V gas off; A-G, B-G gas on) and changes only the
settings the method needs (`METHOD_CHANGES`, also written to
`method_changes.json` in each output root):

| Setting | FBNS | COUPLED | Reason |
|---|---|---|---|
| cavitation_model | FBNS | COUPLED | method under test |
| cavitation_threshold (gas on) | LOCAL_PSAT | SCALAR_PCAV | required by COUPLED; release follows equilibrium and the gas EOS |
| mixture_viscosity_model | MCADAMS | DUKLER | required by COUPLED |
| fluid_property_model (gas off) | CONSTANT | SINGLE_PHASE | gas-off branch of the LGE runs; no dissolved air |
| coupled_phase_equilibrium (gas on) | - | true | gas-on branch of the LGE runs |
| coupled_nonlinear_tolerance | - | 1e-8 | LGE native tolerance |
| bc_z_*_dissolved_gas | - | initial c (0 or 2.143971e-4) | end composition = initial |
| bc_z_*_free_gas_mass_fraction | - | 0 | no free gas at the ends |

Unchanged: geometry, grid, mu, rho, p_cav = 500 Pa, ends 101325 Pa, Henry
inputs (gas_mass_transfer_rate = 1e4 stays but is not used in equilibrium
mode). `coupled_fbns_initialization` is not available: it needs the
FINITE_VOLUME thermal model and this case is isothermal. With Henry
solubility COUPLED evaluates c_eq = H (p - p_cav), so the bubble pressure of
the saturated charge is 1e5 + 500 Pa, not exactly 1e5 Pa as in FBNS.

`--deflect` iterates the shaft deflection with the bar stiffness and
tolerance of `run_deflected.py`.
