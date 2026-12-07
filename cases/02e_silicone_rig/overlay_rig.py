"""Project case 02e cavity contours onto the optical-rig camera frames.

Usage (from repo root):
    python cases/02e_silicone_rig/overlay_rig.py runs_dir front.bmp rear.bmp out_dir [--rpm 2000] [--eps 0.6]
        [--od-rows 0 1000] [--land 190 842] [--reverse] [--run-format "e051_defl_{mode}_n{rpm:04d}_it0"]

Camera frame conventions (user, 2026-10-31): the image rows given by --od-rows span the
sleeve OD; the top is the thinnest film (theta = 0). For forward rotation the front
view shows theta 0 -> 180 deg top to bottom and the rear view 360 -> 180 deg.
--reverse (shaft run backwards, theta still increasing with rotation) swaps them:
front 360 -> 180, rear 0 -> 180. The 2026-11-06 -500 rpm frames confirm this: the rear
view shows the cavity starting just below the top.
Projection: an orthographic camera views the journal through the PMMA sleeve
(n = 1.49) and the silicone oil (n = 1.403). Rays are traced through both
concentric interfaces onto the journal (centred; e = 0.21 mm is ignored) to map
theta to an image row. With refraction=False the plain projection
y = Y_CENTRE - BORE_RADIUS_PX cos(theta) is used instead. Scale: sleeve OD 80 mm over 1000 px
(user, 2026-10-31), so 12.5 px/mm and the bore spans rows 187.5-812.5. The
bearing land measured in the front frame (x = 190 to 842 px) is 52 mm at that
scale, so the 50 mm film is centred on the measured land instead of its edges.
2026-11-06 frames (1024 px): OD over rows 20-988 (user), land x = 233-869 px.
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects
from matplotlib.lines import Line2D
from PIL import Image

CASE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(CASE_DIR.parent / "02_optical_rig_sweep"))
sys.path.insert(0, str(CASE_DIR))
from plot_style import apply_style
from plot_fields import CAVITY_LEVEL, field_grid
from run_silicone import run_name

SLEEVE_OD_MM, BORE_MM, L_MM = 80.0, 50.0, 50.0
VOID_LEVEL = 0.5
JOURNAL_MM = 49.3
N_PMMA, N_OIL = 1.49, 1.403


def _hit(point, direction, radius):
    """Near-side intersection of a ray with a centred circle, or None."""
    b = point @ direction
    disc = b * b - (point @ point - radius * radius)
    return None if disc < 0 else point + (-b - np.sqrt(disc)) * direction


def _refract(direction, normal, n1, n2):
    normal = normal / np.linalg.norm(normal)
    if direction @ normal > 0:
        normal = -normal
    cos_i = -direction @ normal
    ratio = n1 / n2
    k = 1.0 - ratio * ratio * (1.0 - cos_i * cos_i)
    return None if k < 0 else ratio * direction + (ratio * cos_i - np.sqrt(k)) * normal


def traced_theta(y_mm):
    """Journal angle from the top [deg] seen at image height y_mm, or None; negative = past the top onto the far side."""
    radius_outer, radius_bore, radius_journal = 0.5 * SLEEVE_OD_MM, 0.5 * BORE_MM, 0.5 * JOURNAL_MM
    point, direction = np.array([2.0 * radius_outer, y_mm]), np.array([-1.0, 0.0])
    point = _hit(point, direction, radius_outer)
    direction = _refract(direction, point, 1.0, N_PMMA)
    point = _hit(point, direction, radius_bore)
    if point is None:
        return None
    direction = _refract(direction, point, N_PMMA, N_OIL)
    point = None if direction is None else _hit(point, direction, radius_journal)
    if point is None:
        return None
    return np.degrees(np.arctan2(point[0], point[1]))


def _row_table():
    """Theta [deg] vs image height [mm], monotonic; grazing-ray noise is clipped and the lower half mirrored."""
    heights = np.linspace(0.5 * SLEEVE_OD_MM - 1e-6, 0.0, 4001)
    pairs = [(traced_theta(y), y) for y in heights]
    theta, height = map(np.array, zip(*[(t, y) for t, y in pairs if t is not None]))
    theta = np.minimum.accumulate(theta[::-1])[::-1]
    keep = np.concatenate(([True], np.diff(theta) > 1e-9))
    theta, height = theta[keep], height[keep]
    return np.concatenate((theta, 180.0 - theta[::-1][1:])), np.concatenate((height, -height[::-1][1:]))


THETA_TABLE, HEIGHT_TABLE = _row_table()


class Frame:
    """Image scale: OD top/bottom rows [px] and the measured bearing-land edges [px]."""

    def __init__(self, od_rows=(0.0, 1000.0), land_cols=(190.0, 842.0)):
        self.px_per_mm = (od_rows[1] - od_rows[0]) / SLEEVE_OD_MM
        self.y_centre = 0.5 * (od_rows[0] + od_rows[1])
        self.land_centre = 0.5 * (land_cols[0] + land_cols[1])


def project(theta_deg, z_mm, frame, refraction=True):
    """Image (x, y) [px] of journal angle theta [deg] and axial position z [mm]."""
    x = frame.land_centre + (z_mm - 0.5 * L_MM) * frame.px_per_mm
    folded = np.where(theta_deg > 180.0, 360.0 - theta_deg, theta_deg)
    if refraction:
        height = np.interp(folded, THETA_TABLE, HEIGHT_TABLE)
    else:
        height = 0.5 * BORE_MM * np.cos(np.radians(folded))
    return x, frame.y_centre - height * frame.px_per_mm


# Simulation contours: colour plus line style per mode (vault plot rules); Pit Wall red/green (user, 2026-11-08).
MODE_STYLES = {"vaporous": dict(color="#ff3b4e", ls="-."), "gaseous": dict(color="#26e07a", ls="--")}
MODE_LABELS = {"vaporous": "Vaporous only", "gaseous": "Vaporous + gaseous"}


def draw_view(ax, image_path, run_dirs, frame, theta_range, title):
    ax.imshow(np.asarray(Image.open(image_path).convert("RGB")))
    marks = np.arange(theta_range[0], theta_range[1] + 1.0, 45.0)
    for theta_mark in marks:
        _, y = project(np.array(theta_mark), np.array(0.0), frame)
        ax.axhline(y, color="white", lw=0.7, alpha=0.8)
        ax.text(8, y - 8, rf"${theta_mark:.0f}^\circ$", color="white", fontsize=13,
                path_effects=[patheffects.withStroke(linewidth=2.5, foreground="black")])
    for mode, style in MODE_STYLES.items():
        theta, z, fc = field_grid(run_dirs[mode], "film_content")
        keep = (theta >= theta_range[0]) & (theta <= theta_range[1])
        th, zz = np.meshgrid(theta[keep], z)
        x, y = project(th, zz, frame)
        void = 1.0 - fc[:, keep]
        if np.any(void >= VOID_LEVEL):
            ax.contour(x, y, void, levels=[VOID_LEVEL], colors=style["color"], linestyles=style["ls"], linewidths=2.2)
    ax.set_title(title, fontsize=16)
    ax.set_axis_off()


def main():
    parser = argparse.ArgumentParser(description="Overlay void-fraction contours on the rig frames.")
    parser.add_argument("runs_dir", type=Path)
    parser.add_argument("front", type=Path)
    parser.add_argument("rear", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--rpm", type=int, default=2000)
    parser.add_argument("--eps", type=float, default=0.60)
    parser.add_argument("--od-rows", type=float, nargs=2, default=(0.0, 1000.0))
    parser.add_argument("--land", type=float, nargs=2, default=(190.0, 842.0))
    parser.add_argument("--reverse", action="store_true", help="shaft turned backwards")
    parser.add_argument("--run-format", default=None, help="run folder name, e.g. e051_defl_{mode}_n{rpm:04d}_it0")
    args = parser.parse_args()
    frame = Frame(args.od_rows, args.land)
    run_dirs = {mode: args.runs_dir / (args.run_format.format(mode=mode, rpm=args.rpm) if args.run_format
                                       else run_name(mode, args.rpm, args.eps)) for mode in MODE_STYLES}
    front_range, rear_range = ((180.0, 360.0), (0.0, 180.0)) if args.reverse else ((0.0, 180.0), (180.0, 360.0))
    apply_style()
    fig, axes = plt.subplots(1, 2, figsize=(14, 7.8))
    speed = f"{-args.rpm if args.reverse else args.rpm} rpm"
    for ax, image, theta_range, view in ((axes[0], args.front, front_range, "Front"),
                                         (axes[1], args.rear, rear_range, "Rear")):
        top, bottom = (theta_range[1], theta_range[0]) if theta_range[0] >= 180.0 else theta_range
        draw_view(ax, image, run_dirs, frame, theta_range,
                  rf"{view}, $\theta$ = ${top:.0f}$ to ${bottom:.0f}^\circ$, {speed}")
    handles = [Line2D([], [], lw=2.2, **MODE_STYLES[m], label=f"{MODE_LABELS[m]}, void fraction {VOID_LEVEL:g}")
               for m in MODE_STYLES]
    handles.append(Line2D([], [], color="0.5", lw=0.9, label=r"$\theta$ every $45^\circ$ (ray-traced through sleeve and oil)"))
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=13, handlelength=2.4)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    out = args.out_dir / f"rig_overlay_n{args.rpm:04d}_e{round(args.eps * 100):03d}.png"
    fig.savefig(out, dpi=200)
    print(out, f"px/mm={frame.px_per_mm:.3f} centre row {frame.y_centre:.1f} land centre {frame.land_centre:.1f}")
    for mode, run_dir in run_dirs.items():
        print(mode, run_dir.name)


if __name__ == "__main__":
    main()
