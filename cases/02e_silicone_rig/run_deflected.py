"""Case 02e with shaft deflection: journal position from riser offset plus bar bending.

The riser offsets the shaft supports by E0 toward theta = 0 (image top). The film
force bends the 30 mm steel bar (simply supported, 230 mm span, point load at
mid-span), so the journal centre is

    r = E0 (1, 0) + F_journal / k,   k = 48 E I / L^3,   F_journal = -Fp,

where Fp is the solver's fluid force on the bearing (fixed frame). The pair
(eps, psi) = (|r| / c, atan2(r_y, r_x)) is iterated with attitude_angle_deg = psi
until the position changes by less than TOL. Rotation direction is +theta.
User sign-off 2026-11-02: steel bar, 2000 rpm, vaporous and gaseous.

Usage (from repo root):
    python cases/02e_silicone_rig/run_deflected.py [rpm] [riser_eps]   # PANCAKE_EXE / PANCAKE_NPROC as solver_io

riser_eps sets the support offset as a fraction of c (default 0.60, i.e. 210 um).
"""

import json
import math
import sys
from pathlib import Path

CASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(CASE_DIR))
import run_silicone as R
from run_silicone import S

LEDGER = CASE_DIR / "runs_deflected.json"
RISER_EPS = 0.60
E_STEEL = 200.0e9
BAR_DIAMETER = 0.030
BAR_SPAN = 0.230
BAR_STIFFNESS = 48.0 * E_STEEL * (math.pi * BAR_DIAMETER ** 4 / 64.0) / BAR_SPAN ** 3
TOL = 0.05e-6
MAX_ITERATIONS = 8


def solve_point(mode, rpm, eps, psi_deg, name):
    """One pinned solve at (eps, psi); returns (rc, metrics)."""
    run_dir = R.RUN_ROOT / name
    run_dir.mkdir(parents=True, exist_ok=True)
    omega = 2.0 * math.pi * rpm / 60.0
    (run_dir / "config.txt").write_text(R.TEMPLATE.format(
        c=R.C_RADIAL, e=eps * R.C_RADIAL, L=R.L_BEARING, attitude=psi_deg,
        n_theta=R.GRID[0], n_z=R.GRID[1], omega=omega, mu=R.MU_OIL, rho=R.RHO_OIL,
        p_cav=R.P_VAPOUR, p_end=R.P_END, thermal_block=R.ISOTHERMAL, **R.MODES[mode]))
    rc, wall = S.run_case(run_dir)
    return rc, wall, (S.frame_metrics(run_dir) if rc == 0 else None)


def journal_position(metrics, riser_offset):
    """Journal centre [m] from riser offset plus bar deflection under the film force."""
    return (riser_offset - metrics["Fx"] / BAR_STIFFNESS, -metrics["Fy"] / BAR_STIFFNESS)


def iterate(mode, rpm, riser_eps, ledger):
    riser_offset = riser_eps * R.C_RADIAL
    x, y = riser_offset, 0.0
    for it in range(MAX_ITERATIONS):
        eps, psi = math.hypot(x, y) / R.C_RADIAL, math.degrees(math.atan2(y, x))
        name = R.run_name(f"defl_{mode}", rpm, riser_eps) + f"_it{it}"
        rc, wall, m = solve_point(mode, rpm, eps, psi, name)
        row = dict(mode=mode, rpm=rpm, riser_eps=riser_eps, iteration=it, eps=eps, psi_deg=psi, rc=rc, wall_s=round(wall, 1),
                   dir=(R.RUN_ROOT / name).relative_to(CASE_DIR).as_posix(), metrics=m)
        if rc != 0:
            ledger[name] = row
            LEDGER.write_text(json.dumps(ledger, indent=2))
            R.progress(f"{name}: FAILED rc={rc}")
            return None
        x_new, y_new = journal_position(m, riser_offset)
        shift = math.hypot(x_new - x, y_new - y)
        row.update(next_eps=math.hypot(x_new, y_new) / R.C_RADIAL,
                   next_psi_deg=math.degrees(math.atan2(y_new, x_new)), shift_um=shift * 1e6,
                   deflection_um=math.hypot(m["Fx"], m["Fy"]) / BAR_STIFFNESS * 1e6)
        ledger[name] = row
        LEDGER.write_text(json.dumps(ledger, indent=2))
        R.progress(f"{name}: eps={eps:.5f} psi={psi:.3f} W={m['W']:.1f} N torque={m['friction_torque']:.4f} "
                   f"cav={m['cav_frac']:.3f} deflection={row['deflection_um']:.2f} um shift={shift * 1e6:.3f} um")
        if shift < TOL:
            return name
        x, y = x_new, y_new
    R.progress(f"{mode} n{rpm}: not converged after {MAX_ITERATIONS} iterations")
    return None


def main():
    rpm = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    riser_eps = float(sys.argv[2]) if len(sys.argv) > 2 else RISER_EPS
    R.progress(f"deflected start: rpm={rpm}, k={BAR_STIFFNESS:.4e} N/m, riser {riser_eps * R.C_RADIAL * 1e6:.0f} um, tol {TOL * 1e6} um")
    ledger = json.loads(LEDGER.read_text()) if LEDGER.exists() else {}
    for mode in R.MODES:
        final = iterate(mode, rpm, riser_eps, ledger)
        R.progress(f"{mode} n{rpm}: converged run {final}")


if __name__ == "__main__":
    main()
