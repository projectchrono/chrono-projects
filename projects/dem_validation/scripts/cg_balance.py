# =============================================================================
# PROJECT CHRONO - http://projectchrono.org
#
# Copyright (c) 2026 projectchrono.org
# All rights reserved.
#
# Use of this source code is governed by a BSD-style license that can be found
# in the LICENSE file at the top level of the distribution and at
# http://projectchrono.org/license-chrono.txt.
#
# =============================================================================
# Author: Radu Serban
# =============================================================================
#
# Forces carried across horizontal planes by the coarse-grained stress, against
# the forces measured on the walls (the balance of momentum in a run).
#
# Annular shear cell (test_VDEM_annularShear, fields from cg_annular.py): the side
# walls are frictionless and gravity is off during the shear, so in steady flow
# every horizontal plane between the glued layers of the plates carries the same
# torque and the same axial force, those exerted on the material by each plate:
#   T(y) = 2 pi int r^2 (s_phiy + rho V_y V_phi) dr,
#   F(y) = 2 pi int r (s_yy + rho V_y^2) dr,
# with s the coarse-grained stress (compression positive, contact plus kinetic)
# and rho V V the momentum flux of the mean motion. The figure shows T(y) and F(y)
# divided by the torque and the normal force measured on the top plate, averaged
# over the strains of the snapshots that were coarse-grained (timeseries.csv).
#
# Square-box direct shear (test_VDEM_directShear_squareBox, --direct): the shear
# force (along the motion of the lower box) and the normal force carried across
# each horizontal plane of the box, the box area times the plane average of the
# coarse-grained stress (cg_fields.py), at several kernel widths, against the
# forces on the floor, on the lower box (floor and walls) and on the lid at the
# time of the snapshot. The walls between two planes carry the difference.
#
# DEM results in orange (a ramp for several runs or widths), measured references
# in gray.
#
# Usage:
#   python cg_balance.py --out <file prefix> [--width w1d] <run dir> [<run dir> ...]
#   python cg_balance.py --out <file prefix> --direct <run dir> --snap <name> [--widths 0.25,0.5,1,2]
#   widths in mean particle diameters.
#
# =============================================================================

import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cg  # noqa: E402
import dsplot  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

trapezoid = getattr(np, "trapezoid", None) or np.trapz  # trapz before NumPy 2.0


def read_rows(run):
    with open(os.path.join(run, "timeseries.csv")) as f:
        return [r for r in csv.DictReader(line for line in f if not line.startswith("#"))]


def plate_values(run, g0, g1):
    """Torque and normal force of the top and bottom plates, averaged over the time-series rows of the shear with
    nominal strain in [g0, g1]."""
    sel = [r for r in read_rows(run) if r["phase"] == "2" and g0 - 1e-9 <= float(r["strain"]) <= g1 + 1e-9]
    mean = lambda k: float(np.mean([float(r[k]) for r in sel]))
    return {k: mean(k) for k in ("torque_top", "torque_bottom", "p_top", "p_bottom", "p_target", "I_nom")}, len(sel)


def annular_balance(run, width):
    """T(y), F(y) from the coarse-grained fields of an annular run, and the plate values over the same strains."""
    meta = cg.read_meta(run)
    z = np.load(os.path.join(run, "cg", width + "_fields.npz"))
    r, y = z["grid_r"], z["grid_y"]
    rho = meta["density"] * z["nu"]
    Vr, Vp, Vy = z["V"]
    R = r[:, None]
    T = 2 * np.pi * trapezoid(R**2 * (z["s_phiy"] + rho * Vy * Vp), r, axis=0)
    F = 2 * np.pi * trapezoid(R * (z["s_yy"] + rho * Vy**2), r, axis=0)
    strains = [float(s[6:]) for s in z["snapshots"]]
    plate, n = plate_values(run, min(strains), max(strains))
    return {"meta": meta, "y": y, "T": T, "F": F, "plate": plate, "rows": n, "strains": (min(strains), max(strains)),
            "y_lo": float(z["y_lo"]), "y_hi": float(z["y_hi"]), "faces": z["faces"], "d": float(z["d"]),
            "r_g": meta["glued_radius"]}


def annular(args):
    fig, axes = plt.subplots(1, 2, figsize=tuple(args.size), sharey=True)
    colors = dsplot.DEM_RAMP[1:] if len(args.runs) <= 3 else dsplot.DEM_RAMP
    print("run, strains, rows | T/T_top in the bulk (mean, min, max) | F/F_top in the bulk (mean, min, max) | T_bottom/T_top, p_top/p_target")
    first = None
    for k, run in enumerate(args.runs):
        b = annular_balance(run, args.width)
        first = first or b
        pl, meta = b["plate"], b["meta"]
        # T(y) is the torque that the material below the plane exerts on the material above it, which in steady flow
        # equals the torque of the material on the top plate (torque_top in the time series, about +y)
        T_top = pl["torque_top"]
        F_top = pl["p_top"] * meta["area"]
        d, y0 = b["d"], b["r_g"]  # y0: center of the bottom glued layer
        yy = (b["y"] - y0) / d
        tn, fn = b["T"] / T_top, b["F"] / F_top
        bulk = (b["y"] >= b["y_lo"]) & (b["y"] <= b["y_hi"])
        label = "$I_{\\mathrm{nom}}$ = %g" % meta["I_nominal"]
        c = colors[k % len(colors)]
        axes[0].plot(tn, yy, color=c, lw=1.4, label=label)
        axes[1].plot(fn, yy, color=c, lw=1.4, label=label)
        print("%s, %.2f-%.2f, %d | %.4f %.4f %.4f | %.4f %.4f %.4f | %.4f, %.4f" % (os.path.basename(os.path.normpath(run)), b["strains"][0], b["strains"][1], b["rows"],
                                                                         tn[bulk].mean(), tn[bulk].min(), tn[bulk].max(), fn[bulk].mean(), fn[bulk].min(),
                                                                         fn[bulk].max(), pl["torque_bottom"] / pl["torque_top"], pl["p_top"] / pl["p_target"]))
    d, y0 = first["d"], first["r_g"]
    top = (float(np.min(first["faces"])) - first["r_g"] - y0) / d  # center of the top glued layer, from the bottom one
    for ax in axes:
        ax.axhspan((first["y_lo"] - y0) / d, (first["y_hi"] - y0) / d, color=dsplot.LIGHT_GRAY, alpha=0.35, lw=0)
        ax.axhline(0, color=dsplot.EXP_GRAY, lw=0.8, ls="--")
        ax.axhline(top, color=dsplot.EXP_GRAY, lw=0.8, ls="--")
        ax.axvline(1, color=dsplot.EXP_GRAY, lw=0.8)
        ax.set_xlim(0, 1.3)
    axes[0].set_ylabel("height / $d$")
    axes[0].set_xlabel("torque across the plane / plate torque")
    axes[1].set_xlabel("axial force across the plane / plate force")
    axes[1].legend(loc="center left", frameon=False)
    return fig


def direct(args):
    import cg_fields  # the square-box domain and plane profiles

    run = args.direct
    meta = cg.read_meta(run)
    d = 2 * meta["radius"]
    Lx, Lz, gap = meta["box_length"], meta["box_width"], meta["gap_between_boxes"]

    class Opts:
        pass

    opts = Opts()
    opts.run, opts.states, opts.state_offset = run, "", 0.04
    snap = cg_fields.load_snapshot(opts, args.snap, meta["density"], meta["first_particle_index"])
    y_floor = snap.x[:, 1].min() - snap.r.max()
    y_lid = (snap.x[:, 1] + snap.r).max()
    box = cg_fields.Box(Lx, Lz, y_floor, y_lid, snap.disp, gap / 2)
    yp = np.arange(y_floor, y_lid, 0.25e-3)
    area = Lx * Lz
    row = min(read_rows(run), key=lambda r: abs(float(r["shear_disp"]) - snap.disp))
    f = {k: (float(row[k + "_fz"]), float(row[k + "_fy"])) for k in ("floor", "binwalls", "bin", "boxwalls", "lid")}
    print("%s, %s (t = %s s, shear displacement %.2f mm)" % (run, args.snap, row["time"], 1e3 * snap.disp))
    print("forces of the beads on the walls (N), shear (z) and normal (y):")
    for k, (fz, fy) in f.items():
        print("  %-8s %8.3f %8.3f" % (k, fz, fy))

    widths = [float(s) for s in args.widths.split(",")]
    fig, axes = plt.subplots(1, 2, figsize=tuple(args.size), sharey=True)
    colors = dsplot.DEM_RAMP if len(widths) > 3 else dsplot.DEM_RAMP[1:]
    for k, wd in enumerate(widths):
        F = cg_fields.compute_profile(snap, meta["density"], wd * d, yp, box)
        s = F["sc"] + F["sk"]
        shear = area * 0.5 * (s[1, 2] + s[2, 1])  # the force of the material above the plane on the material below, along -z
        normal = area * s[1, 1]
        c = colors[k % len(colors)]
        label = {0.25: "w = d/4", 0.5: "w = d/2", 1.0: "w = d"}.get(wd, "w = %gd" % wd)
        axes[0].plot(shear, 1e3 * yp, color=c, lw=1.4, label=label)
        axes[1].plot(normal, 1e3 * yp, color=c, lw=1.4, label=label)
        k0 = int(np.argmax(np.abs(shear)))
        print("  width %s: largest shear force across a plane %.3f N at y = %.2f mm; normal force %.2f N near the floor, %.2f N near the lid" % (
            label, shear[k0], 1e3 * yp[k0], normal[np.argmin(abs(yp - (y_floor + 2 * d)))], normal[np.argmin(abs(yp - (y_lid - 2 * d)))]))
    # Measured: the floor at the bottom, the lower box (floor and walls) at the gap, the lid at the top
    gy = 1e3 * gap / 2
    ref = dict(color=dsplot.EXP_BLACK, ms=6, ls="none", zorder=5)
    axes[0].plot([-f["floor"][0]], [1e3 * y_floor], marker="v", label="floor", **ref)
    axes[0].plot([-f["bin"][0]], [gy], marker="o", mfc="white", label="lower box (floor and walls)", **ref)
    axes[0].plot([f["lid"][0]], [1e3 * y_lid], marker="^", label="lid", **ref)
    axes[1].plot([-f["floor"][1]], [1e3 * y_floor], marker="v", **ref)
    axes[1].plot([f["lid"][1]], [1e3 * y_lid], marker="^", **ref)
    for ax in axes:
        for yl in (y_floor, y_lid):
            ax.axhline(1e3 * yl, color=dsplot.EXP_GRAY, lw=0.8)
        ax.axhspan(-gy, gy, color=dsplot.LIGHT_GRAY, alpha=0.35, lw=0)
    axes[0].set_xlim(left=0)
    axes[0].set_ylabel("height (mm)")
    axes[0].set_xlabel("shear force across the plane (N)")
    axes[1].set_xlabel("normal force across the plane (N)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.14, 1, 1))
    fig.laid_out = True
    return fig


def main():
    ap = argparse.ArgumentParser(description="Forces across horizontal planes, from the coarse-grained stress")
    ap.add_argument("--out", required=True)
    ap.add_argument("--width", default="w1d", help="annular: the fields file of cg_annular.py")
    ap.add_argument("--direct", default="", help="direct shear: the run directory")
    ap.add_argument("--snap", default="", help="direct shear: the snapshot")
    ap.add_argument("--widths", default="0.25,0.5,1,2", help="direct shear: kernel widths, in diameters")
    ap.add_argument("--size", type=float, nargs=2, default=[6.5, 2.6])
    ap.add_argument("runs", nargs="*")
    args = ap.parse_args()

    dsplot.set_style()
    fig = direct(args) if args.direct else annular(args)
    if not getattr(fig, "laid_out", False):
        fig.tight_layout()
    dsplot.save(fig, args.out)
    print("wrote", args.out + ".png/.svg")


if __name__ == "__main__":
    main()
