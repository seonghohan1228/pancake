"""Case 02e figures: mid-span pressure and cavitated-region maps.

Usage (from repo root):
    python cases/02e_silicone_rig/plot_fields.py [runs_dir] [eps]
    python cases/02e_silicone_rig/plot_fields.py runs_dir gas 0.5   # gaseous, void >= 0.5
    python cases/02e_silicone_rig/plot_fields.py runs_dir side 2000 [eps]   # void fraction, both modes
    python cases/02e_silicone_rig/plot_fields.py runs_dir midplane 2000 [eps]   # mid-span p, both modes

runs_dir defaults to cases/02e_silicone_rig/runs; pass the local copy of the
workstation run folder otherwise. Angles are the solver frame: theta = 0 is the
minimum film (h = c - e cos theta), increasing in the direction of rotation.
"""

import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

CASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(CASE_DIR.parent / "01_ferron_wallbc_fields"))
sys.path.insert(0, str(CASE_DIR.parent / "02_optical_rig_sweep"))
sys.path.insert(0, str(CASE_DIR))
import solver_io as S
from plot_style import apply_style, save_figure
from run_silicone import run_name

RPMS = (500, 1000, 1500, 2000)
MODES = ("vaporous", "gaseous")
P_END = 101325.0
R_VAPOUR_PA = 500.0
CAVITY_LEVEL = 0.999


def suffix(eps):
    return "" if abs(eps - 0.60) < 1e-12 else f"_e{round(eps * 100):03d}"


def field_grid(run_dir, name):
    """Final-frame cell field on a (theta, z) grid: theta_deg, z_mm, values[n_z, n_theta]."""
    a = S._read_pvts(S.final_pvts(run_dir))
    theta = np.degrees(np.asarray(a["theta_rad"][0])) % 360.0
    z = np.asarray(a["z_m"][0]) * 1e3
    v = np.asarray(a[name][0])
    theta_u, i_t = np.unique(np.round(theta, 9), return_inverse=True)
    z_u, i_z = np.unique(np.round(z, 9), return_inverse=True)
    grid = np.full((z_u.size, theta_u.size), np.nan)
    grid[i_z, i_t] = v
    return theta_u, z_u, grid


def plot_midplane(runs_dir, eps):
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(RPMS)))
    for ax, mode in zip(axes, MODES):
        for color, rpm in zip(colors, RPMS):
            theta, p = S.midplane_profile(runs_dir / run_name(mode, rpm, eps), "p")
            ax.plot(theta, np.asarray(p) / 1e5, color=color, lw=1.8, label=f"{rpm} rpm")
        ax.axhline(P_END / 1e5, color="0.5", lw=0.8, ls="--")
        ax.set_title(rf"{mode}, $\varepsilon$ = {eps:.2f}")
        ax.set_xlim(0, 360)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel(r"$\theta$ [deg]")
    axes[0].set_ylabel(r"$p$ (mid-span) [bar abs]")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    save_figure(fig, str(CASE_DIR / f"midplane_pressure{suffix(eps)}"))


def plot_cavity_maps(runs_dir, eps):
    fig, axes = plt.subplots(len(MODES), len(RPMS), figsize=(16, 6.4), sharex=True, sharey=True)
    for row, mode in enumerate(MODES):
        for col, rpm in enumerate(RPMS):
            ax = axes[row, col]
            run_dir = runs_dir / run_name(mode, rpm, eps)
            theta, z, fc = field_grid(run_dir, "film_content")
            image = ax.pcolormesh(theta, z, 1.0 - fc, cmap="Blues", vmin=0.0, vmax=0.75, shading="nearest")
            if np.any(fc < CAVITY_LEVEL):
                ax.contour(theta, z, fc, levels=[CAVITY_LEVEL], colors="#D55E00", linewidths=1.2)
            area = np.mean(fc < CAVITY_LEVEL)
            ax.set_title(rf"{mode}, {rpm} rpm, $\varepsilon$ = {eps:.2f}" + f"\ncavity {100 * area:.1f} %", fontsize=13)
            ax.set_xticks(range(0, 361, 90))
            if row == len(MODES) - 1:
                ax.set_xlabel(r"$\theta$ [deg]")
            if col == 0:
                ax.set_ylabel(r"$z$ [mm]")
    fig.tight_layout(rect=(0, 0, 0.92, 1))
    cax = fig.add_axes((0.935, 0.15, 0.012, 0.7))
    fig.colorbar(image, cax=cax, label=r"$1-\vartheta$ (void fraction)")
    save_figure(fig, str(CASE_DIR / f"cavity_maps{suffix(eps)}"))


def midspan_range(theta, z, mask):
    """First and last theta [deg] of the masked region on the mid-span row, or None."""
    row = mask[z.size // 2]
    if not row.any():
        return None
    return theta[row].min(), theta[row].max()


def plot_gas_regions(runs_dir, void_level, eps_values=(0.60, 0.50)):
    """Gaseous runs only: region with void fraction 1 - vartheta >= void_level."""
    fig, axes = plt.subplots(len(eps_values), len(RPMS), figsize=(16, 6.4), sharex=True, sharey=True)
    for row, eps in enumerate(eps_values):
        for col, rpm in enumerate(RPMS):
            ax = axes[row, col]
            theta, z, fc = field_grid(runs_dir / run_name("gaseous", rpm, eps), "film_content")
            void = 1.0 - fc
            mask = void >= void_level
            image = ax.pcolormesh(theta, z, void, cmap="Blues", vmin=0.0, vmax=0.75, shading="nearest")
            if mask.any():
                ax.contour(theta, z, void, levels=[void_level], colors="#D55E00", linewidths=1.4)
            span = midspan_range(theta, z, mask)
            span_text = "none" if span is None else f"{span[0]:.0f}-{span[1]:.0f} deg"
            print(f"eps {eps:.2f} {rpm} rpm: area {100 * mask.mean():.1f} %, mid-span {span_text}")
            ax.set_title(rf"gaseous, {rpm} rpm, $\varepsilon$ = {eps:.2f}" +
                         f"\narea {100 * mask.mean():.1f} %, mid-span {span_text}", fontsize=13)
            ax.set_xticks(range(0, 361, 90))
            if row == len(eps_values) - 1:
                ax.set_xlabel(r"$\theta$ [deg]")
            if col == 0:
                ax.set_ylabel(r"$z$ [mm]")
    fig.tight_layout(rect=(0, 0, 0.92, 1))
    cax = fig.add_axes((0.935, 0.15, 0.012, 0.7))
    fig.colorbar(image, cax=cax, label=rf"$1-\vartheta$ (contour at {void_level:g})")
    save_figure(fig, str(CASE_DIR / f"gas_regions_void{round(void_level * 100):03d}"))


def plot_true_aspect(runs_dir, eps, void_level=0.5):
    """Unwrapped film at 1:1 scale (arc length R theta vs z), cavity edge and void contour."""
    radius_mm = 24.65
    fig, axes = plt.subplots(len(RPMS), len(MODES), figsize=(16, 9.5), sharex=True, sharey=True)
    for row, rpm in enumerate(RPMS):
        for col, mode in enumerate(MODES):
            ax = axes[row, col]
            theta, z, fc = field_grid(runs_dir / run_name(mode, rpm, eps), "film_content")
            arc = np.radians(theta) * radius_mm
            void = 1.0 - fc
            image = ax.pcolormesh(arc, z, void, cmap="Blues", vmin=0.0, vmax=0.75, shading="nearest")
            if np.any(fc < CAVITY_LEVEL):
                ax.contour(arc, z, fc, levels=[CAVITY_LEVEL], colors="#D55E00", linewidths=1.2)
            if np.any(void >= void_level):
                ax.contour(arc, z, void, levels=[void_level], colors="k", linewidths=1.0, linestyles="--")
            ax.set_aspect("equal")
            ax.set_title(rf"{mode}, {rpm} rpm, $\varepsilon$ = {eps:.2f}", fontsize=13)
            ax.set_xticks(np.radians(np.arange(0, 361, 45)) * radius_mm)
            ax.set_xticklabels([f"{d}" for d in range(0, 361, 45)])
            if row == len(RPMS) - 1:
                ax.set_xlabel(r"$\theta$ [deg] (axis drawn as arc length $R\theta$)")
            if col == 0:
                ax.set_ylabel(r"$z$ [mm]")
    fig.tight_layout(rect=(0, 0, 0.92, 1))
    cax = fig.add_axes((0.935, 0.15, 0.012, 0.7))
    fig.colorbar(image, cax=cax, label=rf"$1-\vartheta$; orange: cavity edge, dashed: {void_level:g}")
    save_figure(fig, str(CASE_DIR / f"cavity_true_aspect{suffix(eps)}"))


def plot_side_by_side(runs_dir, rpm, eps, void_level=0.5, radius_mm=24.65, length_mm=50.0):
    """Vaporous and gaseous void fraction 1 - vartheta at one speed, theta [deg] vs z/L at true film aspect."""
    fig, axes = plt.subplots(1, len(MODES), figsize=(16, 3.6), sharey=True)
    aspect = length_mm / (np.radians(1.0) * radius_mm)
    for ax, mode in zip(axes, MODES):
        theta, z, fc = field_grid(runs_dir / run_name(mode, rpm, eps), "film_content")
        z_over_l = z / length_mm - 0.5
        image = ax.pcolormesh(theta, z_over_l, 1.0 - fc, cmap="Greys", vmin=0.0, vmax=1.0, shading="nearest")
        if np.any(1.0 - fc >= void_level):
            ax.contour(theta, z_over_l, 1.0 - fc, levels=[void_level], colors="#0072B2", linewidths=1.6)
        ax.set_aspect(aspect)
        ax.set_xlim(0, 360)
        ax.set_ylim(-0.5, 0.5)
        ax.set_xticks(range(0, 361, 90))
        ax.set_yticks([-0.5, 0.0, 0.5])
        ax.set_xlabel(r"$\theta$ ($^\circ$)")
        ax.set_title(rf"{mode.capitalize()}, {rpm} rpm, $\varepsilon$ = {eps:.2f}", fontsize=16)
    axes[0].set_ylabel(r"$z/L$")
    colorbar = fig.colorbar(image, ax=axes, shrink=0.8, pad=0.02, label=r"Void fraction $\alpha$")
    colorbar.ax.axhline(void_level, color="#0072B2", lw=1.6)
    save_figure(fig, str(CASE_DIR / f"void_side_by_side_n{rpm:04d}{suffix(eps)}"))


def plot_midplane_compare(runs_dir, rpm, eps):
    """Mid-span pressure of the vaporous and gaseous runs at one speed on one axis."""
    styles = {"vaporous": dict(color="#0072B2", ls="-"), "gaseous": dict(color="#D55E00", ls="--")}
    fig, ax = plt.subplots(figsize=(13, 4.8))
    for mode, style in styles.items():
        theta, p = S.midplane_profile(runs_dir / run_name(mode, rpm, eps), "p")
        ax.plot(theta, np.asarray(p) / 1e5, lw=2.0, label=mode.capitalize(), **style)
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_ylim(bottom=0)
    ax.set_xlabel(r"$\theta$ ($^\circ$)")
    ax.set_ylabel(r"$p$ at $z/L = 0$ (bar abs)")
    ax.set_title(rf"{rpm} rpm, $\varepsilon$ = {eps:.2f}", fontsize=16)
    ax.legend(loc="upper left", bbox_to_anchor=(0.04, 0.95))
    save_figure(fig, str(CASE_DIR / f"midplane_compare_n{rpm:04d}{suffix(eps)}"))


def converged_deflected(ledger_path, rpm, riser_eps=0.60, aligned=False):
    """Run row per mode from runs_deflected.json: the converged iteration (shift below 0.05 um),
    or with aligned=True iteration 0, i.e. the rigid, perfectly aligned journal at the riser offset."""
    import json
    rows = json.loads(Path(ledger_path).read_text())
    best = {}
    for row in rows.values():
        if row["rpm"] != rpm or abs(row.get("riser_eps", 0.60) - riser_eps) > 1e-9 or row.get("rc") != 0:
            continue
        if (aligned and row["iteration"] == 0) or (not aligned and row.get("shift_um", 1e9) < 0.05):
            best[row["mode"]] = row
    return best


def plot_tap_compare(tap_csv, rpm=2000, riser_eps=0.60, mirror=False, aligned=False,
                     ledger_path=CASE_DIR / "runs_deflected.json"):
    """Mid-span pressure of the vaporous and gaseous runs against the measured tap pressures.

    Taps are given with 0 deg at the top. mirror=True maps them as theta = -tap angle,
    for a tap angle that is positive against the direction of rotation; the solver
    theta increases with rotation. User, 2026-11-08: the high-pressure side is -30 deg
    in both runs, so the 2000 rpm (forward) taps are mirrored and the -500 rpm taps are not.
    aligned=True plots the rigid shaft without deflection or tilt (eps = riser_eps, psi = 0).
    """
    taps = np.genfromtxt(tap_csv, delimiter=",", names=True)
    styles = {"vaporous": dict(color=PITWALL["red"], ls="-"), "gaseous": dict(color=PITWALL["green"], ls="-")}
    fig, ax = plt.subplots(figsize=(13, 4.8))
    for mode, row in converged_deflected(ledger_path, rpm, riser_eps, aligned).items():
        theta, p = S.midplane_profile(CASE_DIR / row["dir"], "p")
        label = {"vaporous": "Vaporous only", "gaseous": "Vaporous + gaseous"}[mode]
        ax.plot(theta, np.asarray(p) / 1e5, lw=2.0, label=label, **styles[mode])
    tap_theta = (-taps["angle_deg"] if mirror else taps["angle_deg"]) % 360.0
    ax.plot(tap_theta, taps["pressure_bar_abs_mean"], "s", color="k", ms=8, ls="none",
            label="Experiment")
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))
    ax.set_ylim(0, 3.5)
    ax.set_xlabel(r"$\theta$ ($^\circ$)")
    ax.set_ylabel(r"$p$ at $z/L = 0$ (bar abs)")
    ax.set_title(f"{rpm} rpm", fontsize=16)
    ax.legend(loc="best")
    stem = "midplane_taps_aligned" if aligned else "midplane_taps_deflected"
    save_figure(fig, str(CASE_DIR / f"{stem}_n{rpm:04d}{suffix(riser_eps)}"))


TAP_RUNS = (  # (rpm, tap csv name, mirror) per the user's mapping of 2026-11-08
    (2000, "tap_pressure_vs_angle_20261102_140915_2000rpm.csv", True),
    (500, "tap_pressure_vs_angle_20261106_151659_500rpm.csv", False),
)
LOAD_ZONE_BAR = 1.05


def tap_errors(tap_dir, rpm, csv_name, mirror, riser_eps=0.51, ledger_path=CASE_DIR / "runs_deflected.json"):
    """Tap angles, measured p [bar abs] and model - measured [bar] per mode for the aligned runs."""
    taps = np.genfromtxt(Path(tap_dir) / csv_name, delimiter=",", names=True)
    theta = ((-taps["angle_deg"] if mirror else taps["angle_deg"]) % 360.0)
    errors = {}
    for mode, row in converged_deflected(ledger_path, rpm, riser_eps, aligned=True).items():
        model_theta, p = S.midplane_profile(CASE_DIR / row["dir"], "p")
        model = np.interp(theta, np.asarray(model_theta), np.asarray(p) / 1e5, period=360.0)
        errors[mode] = model - taps["pressure_bar_abs_mean"]
    return taps["angle_deg"], taps["pressure_bar_abs_mean"], errors


def plot_tap_errors(tap_dir):
    """Absolute tap error of both models, split into near-1-bar taps and load-zone taps.

    Load-zone taps read above LOAD_ZONE_BAR. On the near-1-bar taps the gaseous model
    sits on its rupture threshold p_sat = 1 bar, so its agreement there follows from the
    threshold choice; the load-zone taps test the predicted pressure build-up.
    """
    styles = {"vaporous": dict(color=PITWALL["red"], label="Vaporous only"),
              "gaseous": dict(color=PITWALL["green"], hatch="///", edgecolor="white", label="Vaporous + gaseous")}
    fig, axes = plt.subplots(len(TAP_RUNS), 2, figsize=(15, 8.6), gridspec_kw=dict(width_ratios=[2.2, 1]))
    width = 0.38
    for row_axes, (rpm, csv_name, mirror) in zip(axes, TAP_RUNS):
        angles, measured, errors = tap_errors(tap_dir, rpm, csv_name, mirror)
        load = measured > LOAD_ZONE_BAR
        ax, bx = row_axes
        x = np.arange(angles.size)
        for k in np.flatnonzero(load):
            ax.axvspan(k - 0.5, k + 0.5, color="0.92", lw=0, zorder=0)
        for offset, (mode, style) in zip((-width / 2, width / 2), styles.items()):
            ax.bar(x + offset, np.abs(errors[mode]), width, zorder=2, **style)
        ax.set_xticks(x, [f"{a:.0f}" for a in angles])
        ax.set_xlim(-0.5, angles.size - 0.5)
        ax.set_ylim(0, 2.1)
        ax.set_ylabel(r"$|p_\mathrm{model} - p_\mathrm{exp}|$ (bar)")
        ax.set_title(f"{rpm} rpm, error at each tap", fontsize=16)
        ax.text(np.flatnonzero(load).mean(), 2.0, "Load zone", ha="center", va="top", fontsize=13, color="0.3")
        groups = (("Near 1 bar\n" + f"({(~load).sum()} taps)", ~load), ("Load zone\n" + f"({load.sum()} taps)", load))
        xg = np.arange(len(groups))
        for offset, (mode, style) in zip((-width / 2, width / 2), styles.items()):
            means = [np.mean(np.abs(errors[mode][mask])) for _, mask in groups]
            bars = bx.bar(xg + offset, means, width, zorder=2, **{k: v for k, v in style.items() if k != "label"})
            for bar, value in zip(bars, means):
                bx.text(bar.get_x() + bar.get_width() / 2, value + 0.03, f"{value:.2f}", ha="center", fontsize=12)
        bx.set_xticks(xg, [name for name, _ in groups])
        bx.set_xlim(-0.6, len(groups) - 0.4)
        bx.set_ylim(0, 2.1)
        bx.set_ylabel("Mean error (bar)")
        bx.set_title("Mean by zone", fontsize=16)
    axes[-1][0].set_xlabel(r"Tap angle ($^\circ$)")
    axes[0][0].legend(loc="upper left")
    fig.text(0.01, 0.005, "Near 1 bar the gaseous model is held at its rupture threshold "
             r"$p_\mathrm{sat}$ = 1 bar, so agreement there follows from that setting. "
             "The load-zone taps test the predicted pressure build-up. Rigid aligned shaft, riser "
             r"$\varepsilon_0$ = 0.51.", fontsize=12, color="0.3")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save_figure(fig, str(CASE_DIR / "tap_error_by_zone"))


R_JOURNAL_M, L_BEARING_M = 0.02465, 0.050


def ring_load(theta_deg, gauge_pa, kappa):
    """|W| [N] and direction [deg] of kappa L R * integral of gauge e_r dtheta (trapezoid, given points)."""
    th = np.radians(theta_deg)
    fx = np.trapezoid(gauge_pa * np.cos(th), th) * R_JOURNAL_M * L_BEARING_M * kappa
    fy = np.trapezoid(gauge_pa * np.sin(th), th) * R_JOURNAL_M * L_BEARING_M * kappa
    return float(np.hypot(fx, fy)), float(np.degrees(np.arctan2(fy, fx)))


def tap_load(theta_deg, p_bar, load):
    """Load-zone integration of tap pressures.

    p_ref = mean of the near-1-bar taps; a uniform ring pressure carries no net force,
    so only the excess p - p_ref over the load zone and its two bracketing taps counts.
    Returns (theta of the integration points, gauge [Pa], p_ref [bar]).
    """
    order = np.argsort(theta_deg)
    theta_deg, p_bar, load = theta_deg[order], p_bar[order], load[order]
    k = np.flatnonzero(load)
    window = np.arange(k.min() - 1, k.max() + 2)
    p_ref = p_bar[~load].mean()
    return theta_deg[window], (p_bar[window] - p_ref) * 1e5, p_ref


def plot_load_capacity(tap_dir, riser_eps=0.51):
    """How the experimental load is obtained from the mid-span taps, and how it compares with the models.

    Experiment: W = kappa L R |integral (p - p_ref) e_r dtheta| over the load zone, with the
    axial factor kappa = mean(p) / p(z/L = 0) taken between a parabola (2/3) and the gaseous
    model's own value (W_2D / (L R |integral (p_mid - p_cav) e_r dtheta|)). Model bars are the
    full 2-D film force; diamonds apply the experiment's five-tap procedure to the model mid-span.
    """
    colors = {"vaporous": dict(color=PITWALL["red"]), "gaseous": dict(color=PITWALL["green"], hatch="///", edgecolor="white")}
    fig, axes = plt.subplots(len(TAP_RUNS), 3, figsize=(17, 9.4), gridspec_kw=dict(width_ratios=[1.35, 0.8, 1.05]))
    summary = {}
    for row_axes, (rpm, csv_name, mirror) in zip(axes, TAP_RUNS):
        ax, zx, bx = row_axes
        taps = np.genfromtxt(Path(tap_dir) / csv_name, delimiter=",", names=True)
        theta = ((-taps["angle_deg"] if mirror else taps["angle_deg"]) + 180.0) % 360.0 - 180.0
        p = taps["pressure_bar_abs_mean"]
        load = p > LOAD_ZONE_BAR
        th_w, gauge, p_ref = tap_load(theta, p, load)
        runs = converged_deflected(CASE_DIR / "runs_deflected.json", rpm, riser_eps, aligned=True)
        models = {}
        for mode, row in runs.items():
            mt, mp = S.midplane_profile(CASE_DIR / row["dir"], "p")
            mt, mp = np.asarray(mt), np.asarray(mp)
            p_cav = 1.0e5 if mode == "gaseous" else R_VAPOUR_PA
            w_mid, _ = ring_load(np.append(mt, mt[0] + 360.0), np.append(mp, mp[0]) - p_cav, 1.0)
            sampled = np.interp(theta % 360.0, mt, mp / 1e5, period=360.0)
            th_m, gauge_m, _ = tap_load(theta, sampled, load)
            kappa_model = row["metrics"]["W"] / w_mid
            models[mode] = dict(W=row["metrics"]["W"], kappa=kappa_model, row=row,
                                taps=ring_load(th_m, gauge_m, kappa_model)[0])
        kappas = (2.0 / 3.0, models["gaseous"]["kappa"])
        w_exp = [ring_load(th_w, gauge, k)[0] for k in kappas]

        ax.axhline(0.0, color="0.5", lw=0.8)
        ax.fill_between(th_w, 0.0, gauge / 1e5, color="0.85", lw=0, zorder=0)
        ax.plot(th_w, gauge / 1e5, color="0.4", lw=1.0, zorder=1)
        others = np.setdiff1d(np.arange(theta.size), np.flatnonzero(np.isin(theta, th_w)))
        ax.plot(theta, p - p_ref, "s", color="k", ms=8, ls="none", zorder=3, label="Experiment")
        ax.plot(theta[others], p[others] - p_ref, "s", color="0.6", ms=8, ls="none", zorder=4)
        ax.set_xlim(-135, 135)
        ax.set_xticks(range(-120, 121, 30))
        ax.set_ylim(-0.1, 1.0)
        ax.set_xlabel(r"$\theta$ ($^\circ$), 0 = top")
        ax.set_ylabel(r"$p - p_\mathrm{ref}$ (bar)")
        ax.set_title(f"{rpm} rpm, circumferential integral", fontsize=15)
        ax.text(-130, 0.93, rf"$p_\mathrm{{ref}}$ = {p_ref:.3f} bar (mean of grey taps)", fontsize=12, va="top")
        ax.text(-130, 0.83, r"$W = \kappa\,L R\,\left|\int (p - p_\mathrm{ref})\,\mathbf{e}_r\,d\theta\right|$",
                fontsize=13, va="top")
        ax.text(-130, 0.71, "shaded: trapezoid over the load zone", fontsize=12, va="top", color="0.35")

        row = models["gaseous"]["row"]
        th_g, z_mm, grid = field_grid(CASE_DIR / row["dir"], "p")
        mid = grid[z_mm.size // 2]
        j = int(np.argmax(mid))
        profile = (grid[:, j] - 1.0e5) / (mid[j] - 1.0e5)
        zeta = z_mm / (L_BEARING_M * 1e3) - 0.5
        zx.plot(1.0 - 4.0 * zeta ** 2, zeta, color="0.4", lw=1.6, ls="--", label=r"Parabola, $\kappa$ = 0.67")
        zx.plot(profile, zeta, color=PITWALL["green"], lw=2.0,
                label=rf"Gaseous model, $\kappa$ = {models['gaseous']['kappa']:.2f}")
        zx.set_xlim(0, 1.05)
        zx.set_ylim(-0.5, 0.5)
        zx.set_xlabel(r"$(p - p_\mathrm{ref}) / (p - p_\mathrm{ref})_{z/L=0}$")
        zx.set_ylabel(r"$z/L$")
        zx.set_title("Axial profile (taps at $z/L$ = 0 only)", fontsize=15)
        zx.legend(loc="center left", fontsize=11)

        labels = ["Experiment", "Vaporous\n+ gaseous", "Vaporous\nonly"]
        values = [w_exp[1], models["gaseous"]["W"], models["vaporous"]["W"]]
        bars = bx.bar(0, values[0], 0.6, color="0.25")
        bx.vlines(0, w_exp[0], w_exp[1], color="k", lw=2.5)
        bx.plot(0, w_exp[0], "_", color="k", ms=18, mew=2.5)
        bx.bar(1, values[1], 0.6, **colors["gaseous"])
        bx.bar(2, values[2], 0.6, **colors["vaporous"])
        bx.plot([1, 2], [models["gaseous"]["taps"], models["vaporous"]["taps"]], "D", color="k", mfc="white",
                ms=9, ls="none", label="Model through the same 5 taps")
        top = max(values) * 1.18
        label_heights = [values[0], max(values[1], models["gaseous"]["taps"]), max(values[2], models["vaporous"]["taps"])]
        for xi, (value, height) in enumerate(zip(values, label_heights)):
            bx.text(xi, height + 0.04 * top, f"{value:.0f} N", ha="center", fontsize=12)
        bx.text(0, 0.5 * w_exp[0], r"$\kappa$ = 2/3:" + "\n" + f"{w_exp[0]:.0f} N", fontsize=11, ha="center", va="center", color="white")
        bx.set_xticks(range(3), labels)
        bx.set_ylim(0, top)
        bx.set_ylabel(r"Load capacity $W$ (N)")
        bx.set_title("Load capacity", fontsize=15)
        bx.legend(loc="upper left", fontsize=11)
        summary[rpm] = dict(p_ref=p_ref, W_exp=w_exp, **{m: dict(W=v["W"], kappa=v["kappa"], taps=v["taps"])
                                                         for m, v in models.items()})
    fig.text(0.01, 0.005, "Experiment bar: axial factor from the gaseous model; whisker down to a parabolic "
             r"profile. Model bars: full 2-D film force. Rigid aligned shaft, riser $\varepsilon_0$ = "
             f"{riser_eps:.2f}.", fontsize=12, color="0.3")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save_figure(fig, str(CASE_DIR / "load_capacity_taps"))
    return summary


# Pit Wall design system, dark theme (claude.ai artifact "Pit Wall", tokens.json, 2026-11-01).
PITWALL = dict(surface_000="#0a0b10", surface_100="#14161e", surface_200="#1e212c", rule="#2b2f3c",
               ink="#f3f4f7", ink_muted="#a2a8b8", red="#ff3b4e", green="#26e07a",
               body="Bahnschrift", mono="Consolas")


def plot_tap_errors_pitwall(tap_dir):
    """plot_tap_errors in the Pit Wall dark theme: red = vaporous only, green = vaporous + gaseous."""
    t = PITWALL
    rc = {"font.family": t["body"], "text.color": t["ink"], "axes.labelcolor": t["ink_muted"],
          "xtick.color": t["ink_muted"], "ytick.color": t["ink_muted"], "axes.edgecolor": t["rule"],
          "figure.facecolor": t["surface_000"], "axes.facecolor": t["surface_100"],
          "xtick.minor.visible": False, "ytick.minor.visible": False, "xtick.direction": "out",
          "ytick.direction": "out", "mathtext.fontset": "custom", "mathtext.rm": t["body"],
          "mathtext.it": t["body"] + ":italic"}
    modes = {"vaporous": (t["red"], "Vaporous only"), "gaseous": (t["green"], "Vaporous + gaseous")}
    width = 0.38
    with plt.rc_context(rc):
        fig, axes = plt.subplots(len(TAP_RUNS), 2, figsize=(16, 9), gridspec_kw=dict(width_ratios=[2.2, 1]))
        for row_axes, (rpm, csv_name, mirror) in zip(axes, TAP_RUNS):
            angles, measured, errors = tap_errors(tap_dir, rpm, csv_name, mirror)
            load = measured > LOAD_ZONE_BAR
            ax, bx = row_axes
            x = np.arange(angles.size)
            for k in np.flatnonzero(load):
                ax.axvspan(k - 0.5, k + 0.5, color=t["surface_200"], lw=0, zorder=0)
            for offset, (mode, (color, label)) in zip((-width / 2, width / 2), modes.items()):
                ax.bar(x + offset, np.abs(errors[mode]), width, color=color, label=label, zorder=2)
            ax.set_xticks(x, [f"{a:.0f}" for a in angles], fontfamily=t["mono"])
            ax.set_xlim(-0.5, angles.size - 0.5)
            ax.text(np.flatnonzero(load).mean(), 2.0, "LOAD ZONE", ha="center", va="top", fontsize=12,
                    color=t["ink_muted"])
            ax.text(-0.45, 2.0, f"{rpm} RPM", va="top", fontsize=16, fontweight="bold", color=t["ink"])
            ax.set_ylabel("|model - experiment| (bar)")
            groups = ((f"NEAR 1 BAR\n{(~load).sum()} taps", ~load), (f"LOAD ZONE\n{load.sum()} taps", load))
            xg = np.arange(len(groups))
            for offset, (mode, (color, _)) in zip((-width / 2, width / 2), modes.items()):
                means = [np.mean(np.abs(errors[mode][mask])) for _, mask in groups]
                for xi, value in zip(xg + offset, means):
                    bx.bar(xi, value, width, color=color, zorder=2)
                    bx.text(xi, value + 0.04, f"{value:.2f}", ha="center", fontsize=13,
                            fontfamily=t["mono"], color=color)
            bx.set_xticks(xg, [name for name, _ in groups])
            bx.set_xlim(-0.6, len(groups) - 0.4)
            bx.set_ylabel("Mean error (bar)")
            for a in (ax, bx):
                a.set_ylim(0, 2.1)
                a.yaxis.grid(True, color=t["rule"], lw=1)
                a.set_axisbelow(True)
                for side in ("top", "right", "left"):
                    a.spines[side].set_visible(False)
                a.spines["bottom"].set_color(t["ink_muted"])
                a.tick_params(axis="y", length=0)
                for label in a.get_yticklabels():
                    label.set_fontfamily(t["mono"])
        axes[-1][0].set_xlabel("Tap angle (°)")
        handles, labels = axes[0][0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(0.99, 0.965), ncol=2, frameon=False,
                   labelcolor=t["ink"], fontsize=14)
        fig.text(0.01, 0.975, "MID-SPAN TAP ERROR · 100 cSt SILICONE · RIGID ALIGNED SHAFT, RISER ε = 0.51",
                 fontsize=13, color=t["ink_muted"], va="top")
        fig.text(0.01, 0.945, "Gaseous cavitation cuts the load-zone error about 3×", fontsize=22,
                 fontweight="bold", color=t["ink"], va="top")
        fig.text(0.01, 0.012, "Near 1 bar the gaseous model is held at its rupture threshold p_sat = 1 bar, "
                 "so agreement there follows from that setting. The load-zone taps (above 1.05 bar) test the "
                 "predicted pressure build-up.", fontsize=11, color=t["ink_muted"])
        fig.tight_layout(rect=(0, 0.035, 1, 0.9))
        fig.savefig(CASE_DIR / "tap_error_by_zone_pitwall.png", dpi=200, facecolor=t["surface_000"])
        plt.close(fig)


def main():
    apply_style()
    if len(sys.argv) > 2 and sys.argv[1] == "load":
        for rpm, values in plot_load_capacity(sys.argv[2]).items():
            print(rpm, values)
        return
    if len(sys.argv) > 2 and sys.argv[1] == "taperror":
        plot_tap_errors_pitwall(sys.argv[2]) if "pitwall" in sys.argv[3:] else plot_tap_errors(sys.argv[2])
        return
    if len(sys.argv) > 2 and sys.argv[1] == "taps":
        plot_tap_compare(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 2000,
                         float(sys.argv[4]) if len(sys.argv) > 4 else 0.60,
                         mirror="mirror" in sys.argv[5:], aligned="aligned" in sys.argv[5:])
        return
    runs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else CASE_DIR / "runs"
    if len(sys.argv) > 3 and sys.argv[2] == "midplane":
        plot_midplane_compare(runs_dir, int(sys.argv[3]), float(sys.argv[4]) if len(sys.argv) > 4 else 0.60)
        return
    if len(sys.argv) > 3 and sys.argv[2] == "side":
        plot_side_by_side(runs_dir, int(sys.argv[3]), float(sys.argv[4]) if len(sys.argv) > 4 else 0.60)
        return
    if len(sys.argv) > 3 and sys.argv[2] == "true":
        plot_true_aspect(runs_dir, float(sys.argv[3]))
        return
    if len(sys.argv) > 3 and sys.argv[2] == "gas":
        plot_gas_regions(runs_dir, float(sys.argv[3]))
        return
    eps = float(sys.argv[2]) if len(sys.argv) > 2 else 0.60
    plot_midplane(runs_dir, eps)
    plot_cavity_maps(runs_dir, eps)


if __name__ == "__main__":
    main()
