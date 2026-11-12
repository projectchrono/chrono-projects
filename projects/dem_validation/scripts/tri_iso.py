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
# Isotropic compression with unload-reload loops (test_VDEM_triaxial_membrane,
# isotropic test at a constant rate of ln p, --ramp_log) in the (p, e) plane,
# with the end states of triaxial compression tests and, optionally, steady
# states of annular shear runs (e = 1/phi - 1 of the bulk solid fraction, at the
# bulk pressure; coarse-grained by cg_annular.py). Second panel: the tangent bulk
# modulus K = (1 + e) p / kappa, kappa = -de/dln p, on the final unloading
# branch, from a fit of e = a - b (p / 1 kPa)^n to that branch.
# Also writes a table: e at the end of each hold, the fit of every branch, kappa
# and K at a few pressures, and the lag of the platen stress behind the
# membrane pressure during each ramp.
#
# Usage:
#   python tri_iso.py --out <file without extension> --iso <run> [<run> ...]
#                     [--triaxial <run> ...] [--annular <run> ...] [--labels TEXT ...]
#   --annular_tag    cg_annular.py outputs of the annular runs (default w1d_kp)
#   --end_window W   triaxial end states: medians over the last W percent of axial strain (default 2)
#
# Stresses positive in compression; p is the mean stress of the time series. The
# path (pressures of the holds), the rate of ln p and the hold time are read
# from each run's metadata.
#
# =============================================================================

import argparse
import math
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
from scipy.optimize import curve_fit  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dsplot  # noqa: E402

FIT_PURPLE = "#6B3FA0"
P_REPORT = (2e3, 5e3, 1e4, 2e4, 4e4)


def read_ts(run):
    with open(os.path.join(run, "timeseries.csv")) as f:
        lines = [line for line in f if not line.startswith("#")]
    names = lines[0].strip().split(",")
    arr = np.genfromtxt(lines[1:], delimiter=",")
    return {n: arr[:, k] for k, n in enumerate(names)}


def branch_model(p, a, b, n):
    return a - b * (p / 1e3) ** n


def segments(meta):
    """(p_from, p_to, t_start, t_end of the ramp) of every ramp of the path."""
    path, rate, hold = meta["path"], meta["ramp_log"], meta["hold"]
    t0 = meta["t_test"]
    out = []
    for a, b in zip(path[:-1], path[1:]):
        dur = abs(math.log(b / a)) / rate
        out.append((a, b, t0, t0 + dur))
        t0 += dur + hold
    return out


def analyze_iso(run):
    meta = dsplot.read_meta(run)
    c = read_ts(run)
    t = c["time"]
    test = c["phase"] == 2
    res = {"run": os.path.basename(os.path.normpath(run)), "p": c["p"][test], "e": c["e"][test], "branches": [], "holds": []}
    for a, b, t0, t1 in segments(meta):
        sel = (t > t0 + 0.05) & (t <= t1)
        hold = (t > t1 + meta["hold"] - 0.03) & (t <= t1 + meta["hold"])
        e_end = float(c["e"][hold].mean()) if hold.any() else math.nan
        res["holds"].append((b, e_end))
        lag = (c["sigma1_top"][sel] - c["sigma3"][sel]) / c["sigma3"][sel]
        try:
            prm, _ = curve_fit(branch_model, c["p"][sel], c["e"][sel], p0=(c["e"][sel].max(), 0.01, 0.6), maxfev=20000)
            rms = float(np.sqrt(np.mean((c["e"][sel] - branch_model(c["p"][sel], *prm)) ** 2)))
        except RuntimeError:
            prm, rms = (math.nan,) * 3, math.nan
        res["branches"].append({"from": a, "to": b, "prm": prm, "rms": rms, "lag_mean": float(lag.mean()), "lag_max": float(lag[np.argmax(np.abs(lag))])})
    return res


def kappa(prm, p):
    return prm[1] * prm[2] * (p / 1e3) ** prm[2]


def bulk_modulus(prm, p):
    e = branch_model(p, *prm)
    return (1 + e) * p / kappa(prm, p)


def triaxial_end(run, window):
    c = read_ts(run)
    test = c["phase"] == 2
    ea = 100 * c["eps_a"][test]
    late = ea >= ea.max() - window
    return {"run": os.path.basename(os.path.normpath(run)), "p": float(np.median(c["p"][test][late])), "e": float(np.median(c["e"][test][late])),
            "eta": float(np.median(c["eta"][test][late])), "e0": float(c["e"][test][0])}


def main():
    ap = argparse.ArgumentParser(description="Isotropic compression loops, triaxial end states and the tangent bulk modulus")
    ap.add_argument("--out", required=True)
    ap.add_argument("--iso", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+", default=None, help="labels of the isotropic runs")
    ap.add_argument("--triaxial", nargs="*", default=[])
    ap.add_argument("--annular", nargs="*", default=[])
    ap.add_argument("--annular_tag", default="w1d_kp")
    ap.add_argument("--end_window", type=float, default=2.0)
    ap.add_argument("--size", nargs=2, type=float, default=[6.5, 2.7])
    a = ap.parse_args()

    isos = [analyze_iso(r) for r in a.iso]
    labels = a.labels or [r["run"] for r in isos]
    tri = [triaxial_end(r, a.end_window) for r in a.triaxial]
    ann = []
    if a.annular:
        import annular_campaign  # noqa: E402

        for r in a.annular:
            b = annular_campaign.bulk(r, a.annular_tag)
            ann.append({"run": "/".join(b["run"].split("/")[-2:]), "p": b["p"], "e": 1 / b["nu"] - 1, "I": b["I"]})

    dsplot.set_style()
    fig, axes = plt.subplots(1, 2, figsize=tuple(a.size))
    colors = [dsplot.DEM_ORANGE, dsplot.DEM_RAMP[3], dsplot.DEM_RAMP[1]]
    for k, (r, lab) in enumerate(zip(isos, labels)):
        axes[0].plot(r["p"] / 1e3, r["e"], color=colors[k % len(colors)], lw=0.9, label="isotropic, %s" % lab)
        prm = r["branches"][-1]["prm"]
        pk = np.logspace(math.log10(1.5e3), math.log10(45e3), 50)
        axes[1].plot(pk / 1e3, bulk_modulus(prm, pk) / 1e6, color=colors[k % len(colors)], lw=1.3, label="%s, final unloading" % lab)
    if tri:
        axes[0].plot([t["p"] / 1e3 for t in tri], [t["e"] for t in tri], "s", color=dsplot.EXP_BLACK, mfc="white", ms=5, mew=1.0, lw=0,
                     label="triaxial compression, end")
    if ann:
        axes[0].plot([b["p"] / 1e3 for b in ann], [b["e"] for b in ann], "D", color=FIT_PURPLE, mfc=FIT_PURPLE, ms=4, lw=0, label="annular shear, steady")
    # Effective-medium Hertz reference through the first curve at 10 kPa
    prm0 = isos[0]["branches"][-1]["prm"]
    pk = np.logspace(math.log10(1.5e3), math.log10(45e3), 50)
    K10 = bulk_modulus(prm0, 1e4)
    axes[1].plot(pk / 1e3, K10 * (pk / 1e4) ** (1 / 3) / 1e6, "--", color=dsplot.EXP_GRAY, lw=1.0, label=r"$\propto p^{1/3}$ (Hertz, fixed contacts)")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("mean stress $p$ (kPa)")
    axes[0].set_ylabel("void ratio $e$")
    axes[0].legend(frameon=False, fontsize=7)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("mean stress $p$ (kPa)")
    axes[1].set_ylabel("tangent bulk modulus $K$ (MPa)")
    axes[1].legend(frameon=False, fontsize=7)
    plain = matplotlib.ticker.FormatStrFormatter("%g")
    for ax, ticks in ((axes[0], [0.5, 1, 2, 5, 10, 20, 50]), (axes[1], [2, 5, 10, 20, 40])):
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(plain)
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axes[1].set_yticks([0.3, 0.5, 0.7, 1.0])
    axes[1].yaxis.set_major_formatter(plain)
    axes[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.tight_layout()
    dsplot.save(fig, a.out)
    plt.close(fig)

    lines = ["# Isotropic compression with loops", ""]
    for r, lab in zip(isos, labels):
        lines += ["## %s (%s)" % (lab, r["run"]), "", "Void ratio at the end of each hold: " + ", ".join("%.4f at %g kPa" % (e, p / 1e3) for p, e in r["holds"]), "",
                  "| branch (kPa) | n | b | rms | kappa at %s kPa | K (MPa) there | platen lag: mean, largest |" % ", ".join("%g" % (p / 1e3) for p in P_REPORT),
                  "|---|---|---|---|---|---|---|"]
        for br in r["branches"]:
            prm = br["prm"]
            inr = [p for p in P_REPORT if min(br["from"], br["to"]) <= p <= max(br["from"], br["to"])]
            lines.append("| %g to %g | %.3f | %.5f | %.1e | %s | %s | %+.3f, %+.3f |" % (
                br["from"] / 1e3, br["to"] / 1e3, prm[2], prm[1], br["rms"], ", ".join("%.4f" % kappa(prm, p) for p in inr),
                ", ".join("%.2f" % (bulk_modulus(prm, p) / 1e6) for p in inr), br["lag_mean"], br["lag_max"]))
        prm = r["branches"][-1]["prm"]
        pk = np.array(P_REPORT)
        slope = np.polyfit(np.log(pk), np.log(bulk_modulus(prm, pk)), 1)[0]
        lines += ["", "Final unloading: K grows as p^%.2f between %g and %g kPa." % (slope, pk[0] / 1e3, pk[-1] / 1e3), ""]
    if tri:
        lines += ["## Triaxial end states (medians over the last %g %% of axial strain)" % a.end_window, "", "| run | e at the start | p (kPa) | e | q/p |", "|---|---|---|---|---|"]
        lines += ["| %s | %.4f | %.2f | %.4f | %.3f |" % (t["run"], t["e0"], t["p"] / 1e3, t["e"], t["eta"]) for t in tri]
        lines.append("")
    if ann:
        lines += ["## Annular shear, steady states (bulk, %s)" % a.annular_tag, "", "| run | I | p (kPa) | e = 1/phi - 1 |", "|---|---|---|---|"]
        lines += ["| %s | %.3g | %.2f | %.4f |" % (b["run"], b["I"], b["p"] / 1e3, b["e"]) for b in ann]
    with open(a.out + "_table.md", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
