"""Silicone-oil optical rig: vaporous vs gaseous cavitation at eps = 0.6 (case 02e).

Pinned-eccentricity steady solves on the Rev B rig geometry: eps is prescribed,
so the film load W and the friction torque are outputs of a single solve.
Resumable: completed points are keyed in runs.json and never re-run.

Usage (from repo root):
    python3 cases/02e_silicone_rig/run_silicone.py          # eps = 0.60
    python3 cases/02e_silicone_rig/run_silicone.py 0.50     # other eps
"""

import json
import math
import sys
import time
from pathlib import Path

CASE_DIR = Path(__file__).resolve().parent
RUN_ROOT = CASE_DIR / "runs"
TEMPLATE = (CASE_DIR / "config_template.txt").read_text(encoding="utf-8")
LEDGER = CASE_DIR / "runs.json"
sys.path.insert(0, str(CASE_DIR.parent / "01_ferron_wallbc_fields"))
import solver_io as S

# Rev B geometry: D = 49.3 mm journal (h5) in a 50.0 mm bore, ends-fed, no groove.
R_JOURNAL = 0.02465
C_RADIAL = 350.0e-6
L_BEARING = 0.050
ECCENTRICITY_RATIO = 0.60     # e = 210 um, set by the riser; CLI argument overrides
# Both ends at 1 atm abs. Ends exactly at p_sat (1 bar) make the FBNS Schur
# solve break down near convergence; 1 atm keeps a 1.3 % margin (user, 2026-10-30).
P_END = 101325.0
GRID = (720, 192)             # G6, frozen campaign resolution
RPMS = (500, 1000, 1500, 2000)

# 100 cSt PDMS at 20 degC (estimates, user-approved 2026-10-30). The 100 cSt
# grade is rated at 25 degC; VTC = 0.60 gives d(ln nu)/dT = -0.015 1/K, so
# nu(20) = 108 cSt, and rho(20) = 965 (1 + 9.6e-4 * 5) = 970 kg/m3.
T_OIL = 293.15
RHO_OIL = 970.0
MU_OIL = 0.105

# Vaporous floor: PDMS vapour pressure is far below this; 500 Pa matches cases 02/02c.
P_VAPOUR = 500.0

# Air solubility at 1 bar, 20 degC. Ostwald L = 0.16-0.19 for 100 cSt PDMS at
# 25 degC (Gelest DMS-T21 data sheet); mid value 0.175, taken T-independent.
# c_sat = L rho_air / rho_oil with rho_air = p / (R_air T).
OSTWALD_AIR = 0.175
P_SATURATION = 1.0e5
RHO_AIR = P_SATURATION / (287.05 * T_OIL)
C_SAT = OSTWALD_AIR * RHO_AIR / RHO_OIL
HENRY = C_SAT / P_SATURATION

ISOTHERMAL = f"""temperature_model = ISOTHERMAL
liquid_viscosity_model = CONSTANT
viscosity_temperature_coeff = 0
cross_film_thermal_model = NONE
journal_wall_temperature = {T_OIL}
bearing_wall_temperature = {T_OIL}
journal_heat_transfer = 0
bearing_heat_transfer = 0
"""

# No dissolved gas: rupture at the vapour floor only.
VAPOROUS_GAS = """fluid_property_model = CONSTANT
dissolved_gas_species = AIR
solubility_model = HENRY
density_model = CONSTANT
dissolved_gas_initial = 0
dissolved_gas_max = 1
dissolved_gas_henry_coeff = 0
dissolved_gas_henry_temp_coeff = 0
dissolved_gas_liquid_density = 0
gas_mass_transfer_rate = 0
dissolved_gas_diffusivity = 0
solution_density_gas_coeff = 0
solution_viscosity_gas_coeff = 0
viscosity_pressure_coeff = 0
gas_alpha_max = 1
gas_pressure_floor = 1.0
mixture_viscosity_model = MCADAMS
mu_gas = 0
"""

# Air-saturated at 1 bar; equilibrium flash, threshold max(p_cav, p_sat), as case 05.
GASEOUS_GAS = f"""fluid_property_model = TWO_PHASE
dissolved_gas_species = AIR
solubility_model = HENRY
density_model = CONSTANT
dissolved_gas_initial = {C_SAT:.6e}
dissolved_gas_max = 1e-2
dissolved_gas_henry_coeff = {HENRY:.6e}
dissolved_gas_henry_temp_coeff = 0
dissolved_gas_liquid_density = 0
gas_mass_transfer_rate = 1e4
dissolved_gas_diffusivity = 0
solution_density_gas_coeff = 0
solution_viscosity_gas_coeff = 0
viscosity_pressure_coeff = 0
gas_alpha_max = 0.9
gas_pressure_floor = 1.0e3
mixture_viscosity_model = MCADAMS
mu_gas = 1.8e-5
steady_gas_model = EQUILIBRIUM
gas_pressure_coupling = NONE
"""

MODES = {
    "vaporous": dict(gas_block=VAPOROUS_GAS, threshold="SCALAR_PCAV"),
    "gaseous": dict(gas_block=GASEOUS_GAS, threshold="LOCAL_PSAT"),
}


def progress(message):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {message}"
    with (CASE_DIR / "progress.log").open("a", encoding="utf-8") as handle:
        handle.write(line + "\n")
    print(line, flush=True)


def load_ledger():
    return json.loads(LEDGER.read_text()) if LEDGER.exists() else {}


def save_ledger(ledger):
    LEDGER.write_text(json.dumps(ledger, indent=2))


def run_name(mode, rpm, eps):
    """Run key; the original eps = 0.60 runs carry no eps prefix."""
    prefix = "" if abs(eps - 0.60) < 1e-12 else f"e{round(eps * 100):03d}_"
    return f"{prefix}{mode}_n{rpm:04d}"


def evaluate(mode, rpm, eps, ledger):
    name = run_name(mode, rpm, eps)
    if name in ledger and ledger[name].get("rc") == 0:
        return ledger[name]
    run_dir = RUN_ROOT / name
    run_dir.mkdir(parents=True, exist_ok=True)
    omega = 2.0 * math.pi * rpm / 60.0
    (run_dir / "config.txt").write_text(TEMPLATE.format(
        c=C_RADIAL, e=eps * C_RADIAL, L=L_BEARING, attitude=0.0,
        n_theta=GRID[0], n_z=GRID[1], omega=omega, mu=MU_OIL, rho=RHO_OIL,
        p_cav=P_VAPOUR, p_end=P_END, thermal_block=ISOTHERMAL, **MODES[mode]))
    rc, wall = S.run_case(run_dir)
    metrics = S.frame_metrics(run_dir) if rc == 0 else None
    row = dict(mode=mode, rpm=rpm, eps=eps, omega=omega, dir=run_dir.relative_to(CASE_DIR).as_posix(),
               rc=rc, wall_s=round(wall, 1), metrics=metrics)
    ledger[name] = row
    save_ledger(ledger)
    m = metrics or {}
    progress(f"{name}: rc={rc} wall={row['wall_s']}s W={m.get('W', float('nan')):.1f} N "
             f"torque={m.get('friction_torque', float('nan')):.4f} N m cav={m.get('cav_frac', float('nan')):.3f}")
    return row


def main():
    eps = float(sys.argv[1]) if len(sys.argv) > 1 else ECCENTRICITY_RATIO
    progress(f"start: eps={eps}, grid {GRID}, mu={MU_OIL}, rho={RHO_OIL}, c_sat={C_SAT:.4e}, H={HENRY:.4e} 1/Pa")
    ledger = load_ledger()
    for mode in MODES:
        for rpm in RPMS:
            evaluate(mode, rpm, eps, ledger)
    failed = [k for k, v in ledger.items() if v.get("rc") != 0]
    progress(f"done: {len(ledger)} points, {len(failed)} failed {failed}")


if __name__ == "__main__":
    main()
