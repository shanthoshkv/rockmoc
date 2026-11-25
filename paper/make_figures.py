"""Regenerate every figure of the paper into ./figures (run: py -3.12 paper/make_figures.py).

Computed figures call the rockmoc design API. Numbers quoted from the CFD campaign are read
from validation/data/summary.csv; the few values that exist only in text
(cfd_validation/FINDINGS.md, jet runs) are typed below with their source. Existing CFD
comparison figures are copied from cfd_validation/results/. No CFD or slow solvers are run.
"""
from __future__ import annotations

import math
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)

# Okabe-Ito colour-blind-safe palette
C = dict(blue="#0072B2", orange="#E69F00", green="#009E73", verm="#D55E00",
         sky="#56B4E9", pink="#CC79A7", yellow="#F0E442", black="#000000", grey="#777777")
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "dejavuserif", "font.size": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.grid": True, "grid.alpha": 0.25, "savefig.dpi": 300, "figure.dpi": 150,
    "pdf.fonttype": 42,
})
W = 6.3  # inches, text width


def save(fig, name):
    fig.savefig(FIG / name, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


# ----------------------------------------------------------------------------- contours + net
def fig_contours_net():
    from rockmoc import (DesignSpec, PerfectGas, design_conical, design_ideal, design_mln,
                         design_rao, design_tic)
    g = PerfectGas(1.22, 355.0)
    kw = dict(gas=g, throat_radius=1.0, exit_mach=3.0)
    mln = design_mln(DesignSpec(**kw, n_characteristics=20))
    ideal = design_ideal(DesignSpec(**kw, n_characteristics=40))
    tic = design_tic(DesignSpec(**kw, n_characteristics=40, truncate_fraction=0.8))
    rao = design_rao(DesignSpec(**kw, n_characteristics=40), length_fraction=0.8)
    cone = design_conical(DesignSpec(**kw, n_characteristics=40), half_angle_deg=15.0)

    fig, ax = plt.subplots(figsize=(W, 2.6))
    for res, lab, col, ls in [(ideal, "ideal", C["black"], "-"), (mln, "MLN", C["blue"], "-"),
                              (tic, "TIC 80 %", C["green"], "--"), (rao, "Rao TOP 80 %", C["verm"], "-"),
                              (cone, r"cone $15^\circ$", C["orange"], "-.")]:
        ax.plot(res.contour.x, res.contour.r, ls, color=col, lw=1.4,
                label=f"{lab} ($L/R_t$={res.metrics.length / 1.0:.1f})")
    ax.set_xlabel(r"$x/R_t$")
    ax.set_ylabel(r"$r/R_t$")
    ax.set_aspect("equal")
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=3, frameon=False)
    save(fig, "fig_contours.pdf")

    fig, ax = plt.subplots(figsize=(W, 2.5))
    net = mln.net
    for row in net.c_minus:
        ax.plot([p.x for p in row], [p.r for p in row], color=C["blue"], lw=0.5)
    for row in net.interior:
        ax.plot([p.x for p in row], [p.r for p in row], color=C["orange"], lw=0.5)
    ax.plot(mln.contour.x, mln.contour.r, "k", lw=1.5)
    ax.set_xlabel(r"$x/R_t$")
    ax.set_ylabel(r"$r/R_t$")
    ax.set_aspect("equal")
    ax.plot([], [], color=C["blue"], label=r"$C^-$")
    ax.plot([], [], color=C["orange"], label=r"$C^+$")
    ax.legend(loc="lower right")
    save(fig, "fig_net.pdf")


# ----------------------------------------------------------------------------- Isp vs CFD
def fig_isp():
    d = pd.read_csv(REPO / "validation/data/summary.csv")
    d = d[d.Isp_err_pct.notna()].reset_index(drop=True)
    d["name"] = d.case.str.replace("_", r"\_", regex=False)
    tcol = {"T1": C["blue"], "GCI": C["sky"], "T2": C["green"], "T3": C["orange"], "T4": C["verm"]}
    fig, ax = plt.subplots(figsize=(W, 3.0))
    lim = 0.5
    y = d.Isp_err_pct.clip(-lim, lim)
    ax.bar(range(len(d)), y, color=[tcol[t] for t in d.tier], width=0.8)
    for i, v in enumerate(d.Isp_err_pct):
        if abs(v) > lim:
            ax.text(i, math.copysign(lim * 0.95, v), f"{v:+.2f}", rotation=90, ha="center",
                    va="top" if v > 0 else "bottom", fontsize=6, color="w")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylim(-lim, lim)
    ax.set_xticks(range(len(d)))
    ax.set_xticklabels([c.replace("_", " ") for c in d.case], rotation=90, fontsize=5.5)
    ax.set_ylabel(r"$I_\mathrm{sp}$ error, CFD/rockmoc $-1$ [\%]")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c, label={"GCI": "mesh study"}.get(t, t)) for t, c in tcol.items()],
              ncol=5, loc="upper center", bbox_to_anchor=(0.5, 1.12))
    save(fig, "fig_isp_error.pdf")

    fig, ax = plt.subplots(figsize=(3.2, 3.0))
    ax.loglog([60, 340], [60, 340], "k-", lw=0.8)
    ax.scatter(d.Isp_rockmoc_s, d.Isp_cfd_s, s=14, c=[tcol[t] for t in d.tier], zorder=3)
    ax.set_xlabel(r"rockmoc $I_\mathrm{sp}$ [s]")
    ax.set_ylabel(r"OpenFOAM $I_\mathrm{sp}$ [s]")
    ax.set_xlim(60, 340)
    ax.set_ylim(60, 340)
    ax.set_aspect("equal")
    save(fig, "fig_isp_parity.pdf")


def fig_v1v2():
    # cfd_validation/FINDINGS.md, "Vacuum Isp" table; sign rockmoc/CFD - 1 [%]
    rows = [("Rao 60 %", 3.3, 0.02), ("Rao 80 %", -0.6, 0.04), ("Rao 100 %", -2.7, 0.03),
            ("Rao TOC 80 %", -2.2, 0.10), ("Rao ctrl 80 %", -1.4, 0.12),
            (r"cone $15^\circ$", -3.8, -0.24), (r"cone $10^\circ$", -1.65, -0.17),
            ("prod. BL", -0.78, -0.13)]
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(W, 2.7))
    ax.bar(x - 0.2, [r[1] for r in rows], 0.4, color=C["grey"], label="v1 (rockmoc 0.9)")
    ax.bar(x + 0.2, [r[2] for r in rows], 0.4, color=C["blue"], label="v2 (after CFD-driven fixes)")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels([r[0] for r in rows], rotation=30, ha="right")
    ax.set_ylabel(r"$I_\mathrm{sp}$ error, rockmoc/CFD $-1$ [\%]")
    ax.legend()
    save(fig, "fig_v1_v2.pdf")


def fig_convergence():
    d = pd.read_csv(REPO / "validation/data/summary.csv").set_index("case")
    c = pd.read_csv(REPO / "validation/data/cases.csv").set_index("case")
    fam = {"MLN Me 3": ["t1_mln_M3_coarse", "t1_mln_M3", "t1_mln_M3_fine"],
           r"Rao 80 %": ["t1_rao_80_coarse", "t1_rao_80", "t1_rao_80_fine"],
           r"cone $15^\circ$": ["t1_cone_15_coarse", "t1_cone_15", "t1_cone_15_fine"]}
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.6))
    n = np.array([10, 20, 40, 80])
    e = np.array([3.8, 2.0, 1.0, 0.64])  # FINDINGS.md item 9: axis Mach rms error [%]
    a.loglog(n, e, "o-", color=C["blue"], label="axis Mach rms (CFD)")
    a.loglog(n, 3.8 * 10 / n, "k--", lw=0.8, label=r"$\propto n^{-1}$")
    a.set_xlabel("characteristics $n$ in the MOC net")
    a.set_ylabel("axis Mach rms error [\\%]")
    a.legend()
    for (k, cs), col in zip(fam.items(), [C["blue"], C["verm"], C["orange"]]):
        b.semilogx(c.loc[cs, "cells"], d.loc[cs, "Isp_err_pct"], "o-", color=col, label=k)
    b.set_xlabel("CFD cells")
    b.set_ylabel(r"$I_\mathrm{sp}$ error, CFD/rockmoc $-1$ [\%]")
    b.legend()
    fig.tight_layout()
    save(fig, "fig_convergence.pdf")


# ----------------------------------------------------------------------------- shocks / jets / inlets
def fig_cone_shock():
    from rockmoc.shocks import cone_shock, oblique_shock
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    for M, col in [(1.5, C["sky"]), (2.0, C["blue"]), (3.0, C["green"]), (5.0, C["verm"])]:
        th = np.radians(np.linspace(1, 60, 120))
        bc, bw = [], []
        for t in th:
            try:
                bc.append(math.degrees(cone_shock(M, float(t))["beta"]))
            except Exception:
                bc.append(np.nan)
            try:
                bw.append(math.degrees(oblique_shock(M, float(t))["beta"]))
            except Exception:
                bw.append(np.nan)
        ax.plot(np.degrees(th), bc, "-", color=col, label=f"cone, $M={M:g}$")
        ax.plot(np.degrees(th), bw, ":", color=col)
    for t in (10, 20):
        ax.plot(t, math.degrees(cone_shock(2.0, math.radians(t))["beta"]), "ks", ms=4, zorder=5)
    ax.plot([], [], "k:", label="wedge (same $M$)")
    ax.plot([], [], "ks", ms=4, label=r"$M=2$: 10$^\circ$, 20$^\circ$")
    ax.set_xlabel(r"deflection / cone half-angle $\theta$ [deg]")
    ax.set_ylabel(r"shock angle $\beta$ [deg]")
    ax.set_xlim(0, 50)
    ax.set_ylim(10, 90)
    ax.legend(fontsize=6, loc="upper left", ncol=2)
    save(fig, "fig_cone_shock.pdf")


def fig_jet():
    # Numbers: jet runs reported by the author (time-limited, not residual-converged) and closed forms
    from rockmoc.jet import jet_estimates
    pp = jet_estimates(5.5, 1.5)["Ls_De"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.6), gridspec_kw=dict(width_ratios=[1.6, 1]))
    x = np.arange(3)
    a.bar(x - 0.2, [2.06, 2.12, 1.44], 0.4, color=C["blue"], label="inviscid")
    a.bar(x + 0.2, [2.14, 1.84, 1.48], 0.4, color=C["orange"], label="mixing-length")
    a.plot([-0.45, 0.45], [pp, pp], color="k", ls="--", lw=1, label=f"Prandtl--Pack (cell 1) {pp:.2f}")
    a.set_xticks(x)
    a.set_xticklabels(["cell 1", "cell 2", "cell 3"])
    a.set_ylabel(r"cell length $L_s/D_e$")
    a.set_xlabel("shock cell (single run)")
    a.set_title(r"NPR 5.5, $M_e=1.5$", fontsize=8)
    a.set_ylim(0, 2.8)
    a.legend(loc="upper right", fontsize=7)
    b.bar([0, 1], [2.38, 2.50], color=[C["orange"], C["grey"]], width=0.6)
    b.set_xticks([0, 1])
    b.set_xticklabels(["rockmoc\n(turbulent)", "Crist\net al."])
    b.set_ylabel(r"Mach-disk position $L_{MD}/D_e$")
    b.set_title("NPR 15, sonic", fontsize=8)
    b.set_ylim(0, 3.2)
    fig.tight_layout()
    save(fig, "fig_jet.pdf")


def fig_inlet():
    from rockmoc.inlet import design_inlet, mil_e_5007
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.6), gridspec_kw=dict(width_ratios=[1.5, 1]))
    r = design_inlet(3.0, n_ext=2)
    lo, cw, lip, cor = r.lower, r.cowl, r.lip, r.corners
    a.plot(lo[:, 0], lo[:, 1], "k", lw=1.6)
    a.plot(cw[:, 0], cw[:, 1], "k", lw=1.6)
    for p in cor:
        a.plot([p[0], lip[0]], [p[1], lip[1]], "-", color=C["verm"], lw=1)
    a.plot(*lip, "o", color=C["blue"], ms=4)
    a.annotate("cowl lip", lip, (lip[0] - 1.5, lip[1] + 0.6), fontsize=7,
               arrowprops=dict(arrowstyle="-", lw=0.5))
    a.annotate("oblique shocks", (0.9, 0.6), (1.6, 0.25), fontsize=7, color=C["verm"],
               arrowprops=dict(arrowstyle="-", lw=0.5, color=C["verm"]))
    a.text(3.2, 2.9, "cowl", fontsize=7, rotation=38)
    a.text(3.9, 1.8, "ramp / centrebody", fontsize=7, rotation=38)
    a.set_xlabel(r"$x/h_c$")
    a.set_ylabel(r"$y/h_c$")
    a.set_aspect("equal")
    a.set_title(r"$M_0=3$, two ramps (planar)", fontsize=8)
    M0 = np.linspace(1.6, 4.5, 15)
    rp, ra = [], []
    for m in M0:
        rp.append(design_inlet(float(m), n_ext=2).recovery)
        ra.append(design_inlet(float(m), n_ext=2, axisym=True).recovery)
    b.plot(M0, [mil_e_5007(m) for m in M0], "k--", label="MIL-E-5007")
    b.plot(M0, rp, "-o", ms=3, color=C["blue"], label="planar")
    b.plot(M0, ra, "-s", ms=3, color=C["verm"], label="axisymmetric")
    b.set_xlabel(r"$M_0$")
    b.set_ylabel("total-pressure recovery")
    b.legend(fontsize=7)
    fig.tight_layout()
    save(fig, "fig_inlet.pdf")


# ----------------------------------------------------------------------------- copy existing CFD figures
def copy_cfd():
    cf = REPO / "cfd_validation/results/figures"
    for n in ["t1_mln_M3", "t1_rao_80", "t2_cuffel", "t4_prod_bl", "t4_sep_rao80_pc1_yp4"]:
        shutil.copy(cf / f"{n}.png", FIG / f"cfd_{n}.png")
    shutil.copy(REPO / "cfd_validation/results/spike/t5_spike_pa3.png", FIG / "cfd_t5_spike_pa3.png")


if __name__ == "__main__":
    copy_cfd()
    fig_contours_net()
    fig_isp()
    fig_v1v2()
    fig_convergence()
    fig_cone_shock()
    fig_jet()
    fig_inlet()
