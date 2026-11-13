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
# Figures and tables of a campaign of annular shear runs (test_VDEM_annularShear,
# coarse-grained by cg_annular.py), one subcommand each:
#   cells           maps of the solid fraction and of I / I_nominal in the (r, y)
#                   plane, with the bulk cells outlined
#   profiles        profiles across the gap at mid radius: azimuthal velocity
#                   over the plate speed, I / I_nominal, mu = tau/p, solid fraction
#   width           bulk mu and N1/p against the kernel width, with the stress
#                   ratio at the center of a direct-shear band (cg_fields.py table)
#   muI             mu(I) and the solid fraction for groups of runs, with the Jop
#                   law (or its linear limit) fitted to the runs not excluded
#   confidence      rms residual of the Jop fit against a fixed I_0 (mu_s and
#                   mu_2 refitted at each I_0), for several sets of runs
#   stratification  ratio of the bulk pressure at the outer and inner radius
#                   against the bulk inertial number
#   tensor          normal-stress differences N1/p and N2/p, and the angle between
#                   the principal axes of stress and strain rate, against I
#   softness        bulk solid fraction and mu against (p/E)^(2/3), for groups of
#                   runs at the same nominal I
#   transient       approach to steady shear: bulk mu and solid fraction in the
#                   strain windows of cg_annular.py --strain_max, the stress
#                   ratio on the top plate, and the dilatancy tan(psi) against the
#                   distance from the steady solid fraction of a reference run
# Each writes a figure (PNG at 300 dpi and SVG) and a Markdown table.
#
# Runs are folders relative to the working directory. Groups of runs:
#   --group LABEL RUN[,RUN...]    (repeatable; one marker per group)
# The coarse-graining files are cg/<tag>_cells.csv and cg/<tag>_fields.npz of
# each run (--tag, default w1d_kp: width d, kinetic stress about the mean
# velocity at each particle). Points: the bulk cells averaged over the height in
# each radial bin (as in mu_of_I.py). Bulk values: the stress and strain-rate
# tensors averaged over all bulk cells. Compression positive; r is the vorticity
# direction, phi the flow direction, y the gradient direction.
#
# Usage (in the folder that holds the run folders), for example:
#   python annular_campaign.py muI --out muI --group "3.1 kPa" p3100_I0.01,p3100_I0.1 --nofit p3100_I1
#   python annular_campaign.py softness --out softness --group "I = 0.01" p500_I0.01,p3100_I0.01
#   python annular_campaign.py width --out width --qs_table cg_fields_table.md --group "I = 0.01" p3100_I0.01
#
# =============================================================================

import argparse
import glob
import math
import os
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cg  # noqa: E402
import dsplot  # noqa: E402
import mu_of_I  # noqa: E402

FIT_PURPLE = mu_of_I.FIT_PURPLE
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
COLORS = [dsplot.DEM_ORANGE, dsplot.DEM_RAMP[3], dsplot.DEM_RAMP[1], dsplot.DEM_RAMP[0]]
LINE_COLORS = [dsplot.DEM_RAMP[1], dsplot.DEM_ORANGE, dsplot.DEM_RAMP[3], "#3F1D05"]
EXCLUDED = dsplot.LIGHT_GRAY


def split_list(text):
    return [s for s in (text or "").split(",") if s]


def style(k):
    """Marker, color and face color of group k: shapes first, then colors, filled and open in turn."""
    return MARKERS[k % len(MARKERS)], COLORS[(k // len(MARKERS)) % len(COLORS)], k % 2 == 0


def run_name(run):
    return os.path.normpath(run).replace(os.sep, "/")


def load_fields(run, tag):
    return np.load(os.path.join(run, "cg", tag + "_fields.npz"))


def bulk(run, tag):
    """Bulk values of a run: tensors averaged over the bulk cells, and the radial pressure ratio of its points."""
    z = load_fields(run, tag)
    meta = cg.read_meta(run)
    gr, gy = z["grid_r"], z["grid_y"]
    ir = (gr >= float(z["r_lo"])) & (gr <= float(z["r_hi"]))
    jy = (gy >= float(z["y_lo"])) & (gy <= float(z["y_hi"]))
    cells = np.ix_(ir, jy)
    s = (z["sc"] + z["sk"])[:, :, ir][:, :, :, jy].reshape(3, 3, -1).mean(axis=2)
    D = z["D"][:, :, ir][:, :, :, jy].reshape(3, 3, -1).mean(axis=2)
    p = np.trace(s) / 3
    sd = s - p * np.eye(3)
    Dd = D - np.trace(D) / 3 * np.eye(3)
    rate = math.sqrt(2 * np.sum(Dd * Dd))
    th_s = 0.5 * math.degrees(math.atan2(2 * s[1, 2], s[1, 1] - s[2, 2]))
    th_d = 0.5 * math.degrees(math.atan2(-2 * D[1, 2], -(D[1, 1] - D[2, 2])))
    _, pts = mu_of_I.run_points(run, tag)
    pr = [pt["p"] for pt in sorted(pts, key=lambda q: q["r"])]
    return {
        "run": run_name(run),
        "meta": meta,
        "I": rate * float(z["d"]) / math.sqrt(p / meta["density"]),
        "p": p,
        "mu": math.sqrt(0.5 * np.sum(sd * sd)) / p,
        "nu": float(z["nu"][cells].mean()),
        "N1": (s[1, 1] - s[2, 2]) / p,
        "N2": (s[2, 2] - s[0, 0]) / p,
        "delta": (th_s - th_d + 90) % 180 - 90,
        "cos_a": -np.sum(sd * Dd) / (np.linalg.norm(sd) * np.linalg.norm(Dd)),
        "p_ratio": np.mean(pr[-2:]) / np.mean(pr[:2]),
        "softness": (p / meta["E"]) ** (2.0 / 3.0),
    }


def finish(fig, out, lines, layout=True):
    if layout:
        fig.tight_layout()
    dsplot.save(fig, out)
    plt.close(fig)
    with open(out + "_table.md", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def line_fit(x, y):
    """Least-squares line y = a + b x: (a, b, rms)."""
    A = np.vstack([np.ones_like(x), x]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c[0], c[1], math.sqrt(np.mean((A @ c - y) ** 2))


# ----------------------------------------------------------------------------------------------------------------------


def cmd_cells(a):
    """One row per quantity (solid fraction, I / I_nominal), one column per run, a color bar per row."""
    runs = [r for _, rr in a.group for r in split_list(rr)]
    labels = [lab for lab, rr in a.group for _ in split_list(rr)]
    n = len(runs)
    fig, axes = plt.subplots(2, n, figsize=tuple(a.size), squeeze=False, layout="constrained")
    lines = ["# Bulk cells of the runs", "", "| run | r range of the bulk (m) | y range of the bulk (m) | gap (m) |", "|---|---|---|---|"]
    quantities = (("nu", "Oranges", matplotlib.colors.Normalize(0.40, 0.62), "solid fraction"),
                  ("I", "Purples", matplotlib.colors.Normalize(0.0, 1.5), r"$I / I_{\mathrm{nominal}}$"))
    for q, (key, cmap, norm, clabel) in enumerate(quantities):
        for k, (run, label) in enumerate(zip(runs, labels)):
            z = load_fields(run, a.tag)
            meta = cg.read_meta(run)
            gr, gy = z["grid_r"], z["grid_y"]
            gap = float(np.mean(z["faces"]))
            nu = z["nu"].T
            field = nu if key == "nu" else z["I"].T / meta["I_nominal"]
            field = np.ma.masked_where(nu < 0.05, field)
            box = (float(z["r_lo"]), float(z["y_lo"]), float(z["r_hi"]) - float(z["r_lo"]), float(z["y_hi"]) - float(z["y_lo"]))
            ax = axes[q, k]
            m = ax.pcolormesh(gr, gy, field, cmap=cmap, norm=norm, shading="nearest", rasterized=True)
            ax.add_patch(Rectangle(box[:2], box[2], box[3], fill=False, ec="black", lw=1.0, ls="--"))
            ax.axhline(gap, color="black", lw=0.6)
            ax.set_aspect("equal")
            ax.set_xlim(gr[0], gr[-1])
            ax.set_ylim(0, gap + 0.004)
            if q == 0:
                ax.set_title(label, fontsize=9)
            else:
                ax.set_xlabel("r (m)")
            if k == 0:
                ax.set_ylabel("y (m)")
            if q == 0:
                lines.append("| %s | %.4f to %.4f | %.4f to %.4f | %.4f |" % (run_name(run), box[0], box[0] + box[2], box[1], box[1] + box[3], gap))
        fig.colorbar(m, ax=list(axes[q, :]), label=clabel, shrink=0.9)
    finish(fig, a.out, lines, layout=False)


def cmd_profiles(a):
    names = ("V", "I", "mu", "nu")
    fig, axes = plt.subplots(1, 4, figsize=tuple(a.size), sharey=True)
    lines = ["# Profiles across the gap at mid radius (bulk radial range)", "", "| run | I nominal | y/H | V_phi/(Omega r/2) | I/I_nominal | mu | solid fraction |",
             "|---|---|---|---|---|---|---|"]
    k = 0
    for label, rr in a.group:
        for run in split_list(rr):
            z = load_fields(run, a.tag)
            meta = cg.read_meta(run)
            gr, gy = z["grid_r"], z["grid_y"]
            ir = (gr >= float(z["r_lo"])) & (gr <= float(z["r_hi"]))
            gap = float(np.mean(z["faces"]))
            jy = (gy > 0.5 * float(z["d"])) & (gy < gap - 0.5 * float(z["d"]))
            r = gr[ir][:, None]
            prof = {
                "V": (z["V"][1][ir] / (0.5 * meta["omega"] * r)).mean(axis=0),
                "I": z["I"][ir].mean(axis=0) / meta["I_nominal"],
                "mu": z["mu"][ir].mean(axis=0),
                "nu": z["nu"][ir].mean(axis=0),
            }
            yh = gy / gap
            color = LINE_COLORS[k % len(LINE_COLORS)]
            for ax, n in zip(axes, names):
                ax.plot(prof[n][jy], yh[jy], color=color, lw=1.2, ls=["-", "--", "-.", ":"][k % 4], label=label)
            for j in np.flatnonzero(jy)[::4]:
                lines.append("| %s | %g | %.3f | %.3f | %.3f | %.3f | %.3f |" % (run_name(run), meta["I_nominal"], yh[j], prof["V"][j], prof["I"][j], prof["mu"][j], prof["nu"][j]))
            k += 1
    for ax, xl in zip(axes, (r"$V_\theta / (\Omega r / 2)$", r"$I / I_{\mathrm{nominal}}$", r"$\mu = \tau / p$", "solid fraction")):
        ax.set_xlabel(xl)
    axes[1].set_xlim(left=0)
    axes[0].set_ylabel("y / H")
    axes[0].set_ylim(0, 1)
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    finish(fig, a.out, lines)


def read_band_table(path):
    """Rows of the cg_fields.py table: (snapshot, width in diameters, I, tau/p)."""
    widths = {"w = d/4": 0.25, "w = d/2": 0.5, "w = d": 1.0, "w = 2d": 2.0, "w = 4d": 4.0}
    rows = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            c = [s.strip() for s in line.strip().strip("|").split("|")]
            if len(c) == 13 and c[0].startswith("snap_") and c[2] in widths:
                rows.append((c[0], widths[c[2]], float(c[11]), float(c[9])))
    return rows


def cmd_width(a):
    wtags = [("w0p5d", 0.5), ("w1d", 1.0), ("w2d", 2.0)]
    xpos = {0.5: 0, 1.0: 1, 2.0: 2}  # the widths double: equal spacing
    fig, axes = plt.subplots(1, 2, figsize=tuple(a.size))
    lines = ["# Measured stress ratio and N1/p against the kernel width", "",
             "| source | width/d | I | mu | N1/p (kinetic stress about the particle mean) | N1/p (about the field mean) |", "|---|---|---|---|---|---|"]
    handles, names_ = [], []
    if a.qs_table:
        rows = read_band_table(a.qs_table)
        for k, snap in enumerate(sorted({r[0] for r in rows})):
            sel = sorted((r for r in rows if r[0] == snap and r[1] in xpos), key=lambda r: r[1])
            h, = axes[0].plot([xpos[r[1]] for r in sel], [r[3] for r in sel], "-", marker=MARKERS[k], color=dsplot.EXP_GRAY, mfc="white", ms=4, lw=1.0)
            handles.append(h)
            names_.append("direct-shear band, %g mm" % float(snap.replace("snap_d", "").replace("mm", "")))
            lines += ["| direct-shear band, %s | %g | %.2g | %.3f | | |" % (snap, r[1], r[2], r[3]) for r in sel]
    k = 0
    for label, rr in a.group:
        for run in split_list(rr):
            marker, color, filled = style(k)
            vals = []
            for t, w in wtags:
                b = bulk(run, t + "_kp")
                bf = bulk(run, t)
                vals.append((xpos[w], b["I"], b["mu"], b["N1"], bf["N1"]))
                lines.append("| %s | %g | %.3g | %.3f | %.3f | %.3f |" % (run_name(run), w, b["I"], b["mu"], b["N1"], bf["N1"]))
            x = [v[0] for v in vals]
            h, = axes[0].plot(x, [v[2] for v in vals], "-", marker=marker, color=color, mfc=color if filled else "white", ms=4, lw=1.0)
            axes[1].plot(x, [v[3] for v in vals], "-", marker=marker, color=color, mfc=color if filled else "white", ms=4, lw=1.0)
            axes[1].plot(x, [v[4] for v in vals], "--", marker=marker, color=color, mfc="white", ms=4, lw=0.8, alpha=0.6)
            handles.append(h)
            names_.append("annular bulk, %s" % label)
            k += 1
    handles += [matplotlib.lines.Line2D([], [], color="black", lw=1.0), matplotlib.lines.Line2D([], [], color="black", lw=0.8, ls="--", alpha=0.6)]
    names_ += ["kinetic stress about the mean velocity at each particle", "kinetic stress about the mean velocity at the field point"]
    for ax, yl in zip(axes, (r"$\mu = \tau / p$", r"$N_1 / p$")):
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(["d/2", "d", "2d"])
        ax.set_xlim(-0.2, 2.2)
        ax.set_xlabel("kernel width $w$")
        ax.set_ylabel(yl)
    axes[1].axhline(0, color="black", lw=0.5)
    fig.legend(handles, names_, loc="upper center", ncol=3, frameon=False, fontsize=7)
    fig.tight_layout(rect=(0, 0, 1, 1 - a.legend_space))
    finish(fig, a.out, lines, layout=False)


def group_points(a):
    """Points of every group: list of (label, run, meta, points)."""
    out = []
    for label, rr in a.group:
        for run in split_list(rr):
            meta, pts = mu_of_I.run_points(run, a.tag)
            out.append((label, run_name(run), meta, pts))
    return out


def cmd_muI(a):
    data = group_points(a)
    nofit = {run_name(r) for r in split_list(a.nofit)}
    fit_pts = [pt for _, run, _, pts in data if run not in nofit for pt in pts]
    I = np.array([pt["I"] for pt in fit_pts])
    mu = np.array([pt["mu"] for pt in fit_pts])
    nu = np.array([pt["nu"] for pt in fit_pts])
    law = mu_of_I.LAWS[a.law][0]
    popt, perr, rms = mu_of_I.fit(a.law, I, mu)
    sel = I < a.linear_max
    lin, lin_err, lin_rms = mu_of_I.fit("linear", I[sel], mu[sel])
    phi0, phi1, phi_rms = line_fit(I, nu)

    dsplot.set_style()
    fig, axes = plt.subplots(1, 2, figsize=tuple(a.size))
    labels = list(dict.fromkeys(label for label, _, _, _ in data))
    handles, names_ = [], []
    h_out = None
    for k, label in enumerate(labels):
        marker, color, filled = style(k)
        for which, ax in (("mu", axes[0]), ("nu", axes[1])):
            pin = [pt for lab, run, _, pts in data if lab == label and run not in nofit for pt in pts]
            pout = [pt for lab, run, _, pts in data if lab == label and run in nofit for pt in pts]
            if pin:
                h, = ax.plot([pt["I"] for pt in pin], [pt[which] for pt in pin], marker, color=color, mfc=color if filled else "white", ms=4, mew=1.0, lw=0)
                if which == "mu":
                    handles.append(h)
                    names_.append(label)
            if pout:
                h, = ax.plot([pt["I"] for pt in pout], [pt[which] for pt in pout], marker, color=EXCLUDED, mfc="white", ms=4, mew=1.0, lw=0)
                h_out = h_out or h
    I_all = np.array([pt["I"] for _, _, _, pts in data for pt in pts])
    I_line = np.logspace(math.log10(I_all.min() / 1.5), math.log10(I_all.max() * 1.5), 200)
    I_fit = I_line if a.law == "jop" else I_line[I_line <= I.max()]
    fit_label = {"jop": r"fit: $\mu_s$ = %.3f, $\mu_2$ = %.2f, $I_0$ = %.2f", "linear": r"fit: $\mu$ = %.3f + %.3f $I$"}[a.law] % tuple(popt)
    h, = axes[0].plot(I_fit, law(I_fit, *popt), color=FIT_PURPLE, lw=1.5)
    handles.append(h)
    names_.append(fit_label)
    I_phi = I_line[(I_line >= I.min() / 1.5) & (I_line <= I.max())]
    axes[1].plot(I_phi, phi0 + phi1 * I_phi, color=FIT_PURPLE, lw=1.5)
    axes[1].text(0.04, 0.06, r"fit: $\phi$ = %.3f $-$ %.3f $I$" % (phi0, -phi1), transform=axes[1].transAxes, fontsize=8, color=FIT_PURPLE)
    if h_out is not None:
        handles.append(h_out)
        names_.append(a.nofit_label)
    if a.qs_table:
        rows = read_band_table(a.qs_table)
        Iq = [r[2] for r in rows]
        mq = [r[3] for r in rows]
        mid = [r for r in rows if r[1] == 1.0] or rows
        Im, mum = np.mean([r[2] for r in mid]), np.mean([r[3] for r in mid])
        h = axes[0].errorbar([Im], [mum], xerr=[[Im - min(Iq)], [max(Iq) - Im]], yerr=[[mum - min(mq)], [max(mq) - mum]], fmt="D", color=dsplot.EXP_GRAY, mfc="white",
                             ms=5, mew=1.0, elinewidth=0.8, capsize=2)
        handles.append(h)
        names_.append("direct-shear band, 3.1 kPa")
    for (label, value), ax in [(h, axes[0]) for h in a.hline] + [(h, axes[1]) for h in a.hline_phi]:
        ax.axhline(float(value), color=dsplot.EXP_GRAY, lw=1.0, ls="--")
        ax.annotate(label, (I_line[0], float(value)), xytext=(2, 2), textcoords="offset points", fontsize=7, color=dsplot.EXP_GRAY)
    for ax, yl in zip(axes, (r"$\mu = \tau / p$", "solid fraction")):
        ax.set_xscale("log")
        ax.set_xlabel("inertial number $I$")
        ax.set_ylabel(yl)
    fig.legend(handles, names_, loc="upper center", ncol=3, frameon=False, fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 1 - a.legend_space))

    names = mu_of_I.LAWS[a.law][3]
    lines = [
        "# mu(I) and the solid fraction of the annular runs",
        "",
        "Points: bulk cells averaged over the height in each radial bin (cg %s). Fits over %d points of %d runs (left out: %s); "
        "± one standard error." % (a.tag, len(I), len({run for _, run, _, _ in data} - nofit), ", ".join(sorted(nofit)) or "none"),
        "",
        "| law | " + " | ".join(names) + " | rms |",
        "|---|" + "---|" * len(names) + "---|",
        "| %s | " % a.law + " | ".join("%.4f ± %.4f" % (v, e) for v, e in zip(popt, perr)) + " | %.4f |" % rms,
        "| linear, I < %g (%d points) | mu_s %.4f ± %.4f | b %.4f ± %.4f | | %.4f |" % (a.linear_max, sel.sum(), lin[0], lin_err[0], lin[1], lin_err[1], lin_rms),
        "| solid fraction, linear | phi_0 %.4f | slope %.4f | | %.4f |" % (phi0, phi1, phi_rms),
        "",
        "| group | run | I nominal | pressure (Pa) | points | I | mu | solid fraction |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for label, run, meta, pts in data:
        Ir = [pt["I"] for pt in pts]
        mr = [pt["mu"] for pt in pts]
        nr = [pt["nu"] for pt in pts]
        lines.append("| %s | %s%s | %g | %g | %d | %.3g to %.3g | %.3f to %.3f | %.3f to %.3f |" % (
            label, run, " (not fitted)" if run in nofit else "", meta["I_nominal"], meta["pressure"], len(pts), min(Ir), max(Ir), min(mr), max(mr), min(nr), max(nr)))
    finish(fig, a.out, lines, layout=False)


def cmd_confidence(a):
    I0_grid = np.logspace(math.log10(a.i0_range[0]), math.log10(a.i0_range[1]), 80)
    fig, axes = plt.subplots(1, 2, figsize=tuple(a.size))
    lines = ["# Jop fit with a fixed I_0", "", "| set | points | best I_0 | mu_s | mu_2 | rms | I_0 where the rms is 10 % above its minimum |", "|---|---|---|---|---|---|---|"]
    for k, (label, rr) in enumerate(a.group):
        pts = [pt for run in split_list(rr) for pt in mu_of_I.run_points(run, a.tag)[1]]
        I = np.array([pt["I"] for pt in pts])
        mu = np.array([pt["mu"] for pt in pts])
        res = []
        for I0 in I0_grid:
            f = I / (I + I0)
            A = np.vstack([1 - f, f]).T
            c, *_ = np.linalg.lstsq(A, mu, rcond=None)
            res.append((I0, c[0], c[1], math.sqrt(np.mean((A @ c - mu) ** 2))))
        res = np.array(res)
        kb = int(np.argmin(res[:, 3]))
        ok = res[res[:, 3] <= 1.1 * res[kb, 3]]
        _, color, _ = style(k)
        ls = ["-", "--", "-.", ":"][k % 4]
        axes[0].plot(res[:, 0], res[:, 3], ls, color=color, lw=1.3, label="%s (%d points)" % (label, len(I)))
        axes[0].plot(res[kb, 0], res[kb, 3], "o", color=color, ms=4)
        axes[1].plot(res[:, 0], res[:, 2], ls, color=color, lw=1.3, label=label)
        axes[1].plot(ok[:, 0], ok[:, 2], ls, color=color, lw=3.0, alpha=0.4)
        lines.append("| %s | %d | %.3f | %.4f | %.3f | %.4f | %.2f to %.2f |" % (label, len(I), res[kb, 0], res[kb, 1], res[kb, 2], res[kb, 3], ok[0, 0], ok[-1, 0]))
    for ax, yl in zip(axes, ("rms residual of $\\mu$", r"fitted $\mu_2$")):
        ax.set_xscale("log")
        ax.set_xlabel("fixed $I_0$")
        ax.set_ylabel(yl)
    axes[1].set_ylim(0.4, 1.6)
    axes[0].legend(frameon=False, fontsize=7)
    finish(fig, a.out, lines)


def group_bulk(a):
    return [(label, bulk(run, a.tag)) for label, rr in a.group for run in split_list(rr)]


def cmd_stratification(a):
    data = group_bulk(a)
    fig, ax = plt.subplots(figsize=tuple(a.size))
    lines = ["# Radial pressure ratio across the bulk", "", "| group | run | I | p outer / p inner |", "|---|---|---|---|"]
    for k, label in enumerate(dict.fromkeys(lab for lab, _ in data)):
        marker, color, filled = style(k)
        bs = sorted((b for lab, b in data if lab == label), key=lambda b: b["I"])
        ax.plot([b["I"] for b in bs], [b["p_ratio"] for b in bs], "-", marker=marker, color=color, mfc=color if filled else "white", ms=4, lw=1.0, label=label)
        lines += ["| %s | %s | %.3g | %.3f |" % (label, b["run"], b["I"], b["p_ratio"]) for b in bs]
    ax.axhline(1, color="black", lw=0.5)
    ax.set_xscale("log")
    ax.set_xlabel("bulk inertial number $I$")
    ax.set_ylabel(r"$p_{\mathrm{outer}} / p_{\mathrm{inner}}$")
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    finish(fig, a.out, lines)


def cmd_tensor(a):
    data = group_bulk(a)
    gray = {run_name(r) for r in split_list(a.nofit)}
    fig, axes = plt.subplots(1, 3, figsize=tuple(a.size))
    lines = ["# Stress tensor in the bulk (N1 = s_phiphi - s_yy, N2 = s_yy - s_rr; angle from the principal axes of the strain rate to those of the stress "
             "in the (phi, y) plane; cos_a = -s':D' / (|s'| |D'|))", "",
             "| group | run | I | mu | N1/p | N2/p | angle (deg) | cos_a |", "|---|---|---|---|---|---|---|---|"]
    handles, names_ = [], []
    h_gray = None
    for k, label in enumerate(dict.fromkeys(lab for lab, _ in data)):
        marker, color, filled = style(k)
        bs = sorted((b for lab, b in data if lab == label), key=lambda b: b["I"])
        for ax, key in zip(axes, ("N1", "N2", "delta")):
            b_in = [b for b in bs if b["run"] not in gray]
            b_out = [b for b in bs if b["run"] in gray]
            h, = ax.plot([b["I"] for b in b_in], [b[key] for b in b_in], marker, color=color, mfc=color if filled else "white", ms=4, mew=1.0, lw=0)
            if b_out:
                hg, = ax.plot([b["I"] for b in b_out], [b[key] for b in b_out], marker, color=EXCLUDED, mfc="white", ms=4, mew=1.0, lw=0)
                h_gray = h_gray or hg
        handles.append(h)
        names_.append(label)
        lines += ["| %s | %s%s | %.3g | %.3f | %.3f | %.3f | %.2f | %.4f |" % (label, b["run"], " (gray)" if b["run"] in gray else "", b["I"], b["mu"], b["N1"], b["N2"],
                                                                         b["delta"], b["cos_a"]) for b in bs]
    if h_gray is not None:
        handles.append(h_gray)
        names_.append(a.nofit_label)
    for ax, yl in zip(axes, (r"$N_1 / p$", r"$N_2 / p$", "axis angle (deg)")):
        ax.axhline(0, color="black", lw=0.5)
        ax.set_xscale("log")
        ax.set_xlabel("bulk inertial number $I$")
        ax.set_ylabel(yl)
    axes[2].set_ylim(-5, 5)
    fig.legend(handles, names_, loc="upper center", ncol=3, frameon=False, fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 1 - a.legend_space))
    finish(fig, a.out, lines, layout=False)


def cmd_softness(a):
    data = group_bulk(a)
    fig, axes = plt.subplots(1, 2, figsize=tuple(a.size))
    corr = "; values corrected to the group's mean bulk I with dphi/dI = %g and the slope of the Jop law (%s)" % (a.phi_slope, ", ".join("%g" % v for v in a.jop)) if a.jop else ""
    lines = ["# Bulk solid fraction and mu against (p/E)^(2/3)%s" % corr, "",
             "| group | run | E (Pa) | p (Pa) | (p/E)^(2/3) | I | solid fraction | mu | N1/p | N2/p |", "|---|---|---|---|---|---|---|---|---|---|"]
    fits = []
    for k, label in enumerate(dict.fromkeys(lab for lab, _ in data)):
        marker, color, filled = style(k)
        bs = sorted((b for lab, b in data if lab == label), key=lambda b: b["softness"])
        x = np.array([b["softness"] for b in bs])
        xl = np.linspace(0, 1.1 * x.max(), 50)
        Im = np.mean([b["I"] for b in bs])
        if a.jop:
            mu_s, mu_2, I0 = a.jop
            for b in bs:
                b["nu"] += a.phi_slope * (Im - b["I"])
                b["mu"] += (mu_2 - mu_s) * I0 / (b["I"] + I0) ** 2 * (Im - b["I"])
        for ax, key in zip(axes, ("nu", "mu")):
            y = np.array([b[key] for b in bs])
            ax.plot(x, y, marker, color=color, mfc=color if filled else "white", ms=4, mew=1.0, lw=0, label="%s (bulk $I$ %.2g)" % (label, Im))
            if len(bs) > 1:
                c0, c1, r = line_fit(x, y)
                ax.plot(xl, c0 + c1 * xl, "-", color=FIT_PURPLE, lw=1.0)
                fits.append((label, key, len(bs), c0, c1, r))
        lines += ["| %s | %s | %.3g | %.0f | %.4g | %.3g | %.4f | %.3f | %.3f | %.3f |" % (label, b["run"], b["meta"]["E"], b["p"], b["softness"], b["I"], b["nu"], b["mu"], b["N1"], b["N2"])
                  for b in bs]
    lines += ["", "| group | quantity | runs | value at (p/E)^(2/3) = 0 | slope | rms |", "|---|---|---|---|---|---|"]
    lines += ["| %s | %s | %d | %.4f | %.2f | %.4f |" % f for f in fits]
    for ax, yl in zip(axes, ("bulk solid fraction", r"bulk $\mu = \tau / p$")):
        ax.set_xlabel(r"$(p / E)^{2/3}$")
        ax.set_ylabel(yl)
        ax.set_xlim(left=0)
    axes[0].legend(frameon=False, fontsize=7)
    finish(fig, a.out, lines)


def window_tags(run, tag):
    """The strain-window outputs of cg_annular.py for one run: sorted list of (strain_min, strain_max, tag)."""
    out = []
    for path in glob.glob(os.path.join(run, "cg", tag + "_g*_fields.npz")):
        m = re.search(r"_g([0-9.e+-]+)-([0-9.e+-]+)_fields\.npz$", os.path.basename(path))
        if m:
            out.append((float(m.group(1)), float(m.group(2)), os.path.basename(path)[:-len("_fields.npz")]))
    return sorted(out)


def cmd_transient(a):
    """Approach to steady shear: bulk mu and solid fraction in strain windows, the plate stress ratio, and the
    dilatancy tan(psi) = -(1/phi) dphi/dgamma against phi - phi_steady."""
    refs = {float(i): bulk(r, a.tag) for i, r in a.ref}
    fig, axes = plt.subplots(1, 3, figsize=tuple(a.size))
    lines = ["# Approach to steady shear (bulk values in strain windows; steady references: %s)" % ", ".join(
        "I_nom %g: %s (mu %.3f, phi %.4f)" % (i, b["run"], b["mu"], b["nu"]) for i, b in sorted(refs.items())), "",
        "| group | run | phi at the first window | peak mu, plate (strain) | peak mu, bulk (strain) | mu, phi over the last 1 of strain |",
        "|---|---|---|---|---|---|"]
    dil = []
    rows = []
    for k, (label, rr) in enumerate(a.group):
        run = split_list(rr)[0]
        meta = cg.read_meta(run)
        ref = refs.get(meta["I_nominal"])
        wins = window_tags(run, a.tag)
        bs = [(0.5 * (g0 + g1), bulk(run, t)) for g0, g1, t in wins]
        g = np.array([x for x, _ in bs])
        mu = np.array([b["mu"] for _, b in bs])
        nu = np.array([b["nu"] for _, b in bs])
        ts = dsplot.read_timeseries(run)
        sel = [j for j, ph in enumerate(ts["phase"]) if ph == max(ts["phase"])]
        gt = np.array([ts["strain"][j] for j in sel])
        mt = np.array([ts["mu_top"][j] for j in sel])
        marker, color, filled = style(k)
        color = LINE_COLORS[k % len(LINE_COLORS)]
        ls = ["-", "--", "-.", ":"][k % 4]
        axes[0].plot(gt, mt, ls, color=color, lw=0.7, alpha=0.6)
        axes[0].plot(g, mu, marker, color=color, mfc=color if filled else "white", ms=3.5, mew=0.9, lw=0, label=label)
        axes[1].plot(g, nu, ls, marker=marker, color=color, mfc=color if filled else "white", ms=3.5, mew=0.9, lw=0.9, label=label)
        if ref is not None:
            for ax, key in ((axes[0], "mu"), (axes[1], "nu")):
                ax.axhline(ref[key], color=color, lw=0.6, ls=":")
            # tan(psi) from centered differences of the windows, away from the start-up ramp
            for j in range(1, len(g) - 1):
                if g[j] >= a.skip:
                    tanpsi = -(nu[j + 1] - nu[j - 1]) / (g[j + 1] - g[j - 1]) / nu[j]
                    dil.append((k, nu[j] - ref["nu"], tanpsi))
                    axes[2].plot(nu[j] - ref["nu"], tanpsi, marker, color=color, mfc=color if filled else "white", ms=3.5, mew=0.9, lw=0)
        jp = int(np.argmax(mt))
        jb = int(np.argmax(mu))
        late = g >= g.max() - 1.0
        lines.append("| %s | %s | %.4f | %.3f (%.2f) | %.3f (%.2f) | %.3f, %.4f |" % (
            label, run_name(run), nu[0], mt[jp], gt[jp], mu[jb], g[jb], mu[late].mean(), nu[late].mean()))
        rows += ["| %s | %.3f | %.3g | %.3f | %.4f | %.0f |" % (label, x, b["I"], b["mu"], b["nu"], b["p"]) for x, b in bs]
    if dil:
        d = np.array(dil)
        K = float(np.sum(d[:, 1] * d[:, 2]) / np.sum(d[:, 1] ** 2))
        r = float(np.sqrt(np.mean((d[:, 2] - K * d[:, 1]) ** 2)))
        x = np.linspace(d[:, 1].min(), d[:, 1].max(), 20)
        axes[2].plot(x, K * x, color=FIT_PURPLE, lw=1.3)
        axes[2].text(0.04, 0.9, r"fit: $\tan\psi$ = %.1f $(\phi - \phi_{ss})$" % K, transform=axes[2].transAxes, fontsize=8, color=FIT_PURPLE)
        lines += ["", "Dilatancy tan(psi) = K (phi - phi_ss) through the origin, windows from a strain of %g: K = %.2f, rms %.4f, %d points." % (
            a.skip, K, r, len(d))]
    axes[2].axhline(0, color="black", lw=0.5)
    axes[2].axvline(0, color="black", lw=0.5)
    for ax, (xl, yl) in zip(axes, (("nominal strain", r"$\mu = \tau / p$"), ("nominal strain", "bulk solid fraction"),
                                   (r"$\phi - \phi_{ss}$", r"$\tan\psi = -\dot\phi / (\phi\,\dot\gamma)$"))):
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
    axes[0].set_ylim(bottom=0.2)
    axes[0].legend(frameon=False, fontsize=7)
    lines += ["", "| group | strain (window center) | I | mu | solid fraction | p (Pa) |", "|---|---|---|---|---|---|"] + rows
    finish(fig, a.out, lines)


def main():
    ap = argparse.ArgumentParser(description="Figures and tables of a campaign of annular shear runs")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sizes = {"cells": (6.5, 4.2), "profiles": (6.5, 2.6), "width": (6.5, 2.6), "muI": (6.5, 2.8), "confidence": (6.5, 2.5),
             "stratification": (3.2, 2.5), "tensor": (6.5, 2.4), "softness": (6.5, 2.6), "transient": (6.5, 2.5)}
    for name, func in (("cells", cmd_cells), ("profiles", cmd_profiles), ("width", cmd_width), ("muI", cmd_muI), ("confidence", cmd_confidence),
                       ("stratification", cmd_stratification), ("tensor", cmd_tensor), ("softness", cmd_softness), ("transient", cmd_transient)):
        p = sub.add_parser(name)
        p.set_defaults(func=func)
        p.add_argument("--out", required=True)
        p.add_argument("--group", nargs=2, action="append", required=True, metavar=("LABEL", "RUNS"))
        p.add_argument("--tag", default="w1d_kp")
        p.add_argument("--size", nargs=2, type=float, default=list(sizes[name]))
        if name in ("width", "muI"):
            p.add_argument("--qs_table", default="", help="cg_fields.py table of the direct-shear band")
        if name in ("muI", "tensor"):
            p.add_argument("--nofit", default="", help="runs drawn in gray (and left out of the fits)")
            p.add_argument("--nofit_label", default="not fitted", help="legend label of the runs drawn in gray")
        if name in ("muI", "tensor", "width"):
            p.add_argument("--legend_space", type=float, default=0.14, help="fraction of the figure height above the panels for the legend")
        if name == "muI":
            p.add_argument("--law", choices=sorted(mu_of_I.LAWS), default="jop")
            p.add_argument("--linear_max", type=float, default=0.35, help="the linear law is fitted to the points below this I")
            p.add_argument("--hline", nargs=2, action="append", default=[], metavar=("LABEL", "VALUE"), help="reference value of mu")
            p.add_argument("--hline_phi", nargs=2, action="append", default=[], metavar=("LABEL", "VALUE"), help="reference solid fraction")
        if name == "confidence":
            p.add_argument("--i0_range", nargs=2, type=float, default=[0.05, 5.0])
        if name == "transient":
            p.add_argument("--ref", nargs=2, action="append", default=[], metavar=("I_NOMINAL", "RUN"),
                           help="steady run whose bulk values are the reference for the groups at this nominal I")
            p.add_argument("--skip", type=float, default=0.25, help="strain below which the dilatancy points are left out")
        if name == "softness":
            p.add_argument("--jop", nargs=3, type=float, default=None, metavar=("MU_S", "MU_2", "I_0"),
                           help="correct each run to its group's mean bulk I with the slope of this Jop law (and --phi_slope)")
            p.add_argument("--phi_slope", type=float, default=0.0, help="dphi/dI for the correction to the group's mean I")
    a = ap.parse_args()
    dsplot.set_style()
    a.func(a)


if __name__ == "__main__":
    main()
