#!/usr/bin/env python3
"""Generate companion introduction figure for W14-B6."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(FIG_DIR.parent.parent / "code"))
from verify_wormhole_kink import threshold_eigs_z_parity

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.2,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def make_intro_fig():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 3.8), constrained_layout=True)

    # Panel (a): Catenoid / Ellis throat radius profile a(r) = sqrt(R^2 + r^2)
    r = np.linspace(-3.0, 3.0, 300)
    for R, col, ls in [(0.4, "#1b4f72", "-"), (1.0, "#117a65", "-."), (1.8, "#b9770e", "--")]:
        a = np.sqrt(R ** 2 + r ** 2)
        ax1.plot(r, a, color=col, linestyle=ls, lw=1.7, label=rf"$a(r) = \sqrt{{R^2 + r^2}},\; R={R}$")
        ax1.plot(r, -a, color=col, linestyle=ls, lw=1.2, alpha=0.55)
    ax1.fill_between(r, -np.sqrt(0.4 ** 2 + r ** 2), np.sqrt(0.4 ** 2 + r ** 2), color="#aed6f1", alpha=0.18)
    ax1.axvline(0.0, color="#555555", lw=0.8, linestyle=":")
    ax1.set_xlabel(r"Geodesic coordinate $r$ across throat")
    ax1.set_ylabel(r"Circumference radius $\pm a(r)$")
    ax1.set_title(r"(a) Catenoid throat cross-sections ($r=0$ waist)")
    ax1.set_xlim(-3.0, 3.0)
    ax1.set_ylim(-3.6, 4.9)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper center", frameon=True, framealpha=0.95)

    # Panel (b): Nonzero-sector m=1 bound-state staircase in R (computed from shared solver)
    r_sg = brentq(lambda r: threshold_eigs_z_parity(r, 1, model="sg", parity="even", Z=8.0, N=1601)[0], 0.5, 1.5)
    r_p4_e = brentq(lambda r: threshold_eigs_z_parity(r, 1, model="phi4", parity="even", Z=8.0, N=1601)[0], 0.2, 0.7)
    r_p4_o = brentq(lambda r: threshold_eigs_z_parity(r, 1, model="phi4", parity="odd", Z=8.0, N=1601)[0], 0.5, 1.2)
    R_axis = np.linspace(0.05, 1.5, 400)
    n_sg = np.where(R_axis > r_sg, 1, 0)
    n_p4 = np.where(R_axis > r_p4_o, 2, np.where(R_axis > r_p4_e, 1, 0))
    ax2.step(R_axis, n_p4, where="post", color="#922b21", lw=1.9, label=rf"$\phi^4$ ($m=1$): births at ${r_p4_e:.3f},\; {r_p4_o:.3f}$")
    ax2.step(R_axis, n_sg, where="post", color="#1b4f72", lw=1.9, linestyle="--", label=rf"SG ($m=1$): birth at ${r_sg:.3f}$")
    ax2.fill_between(R_axis, n_p4, step="post", color="#f5b7b1", alpha=0.18)
    ax2.set_xlabel(r"Throat radius $R$")
    ax2.set_ylabel(r"Bound-state count below $M^2$ ($m=1$)")
    ax2.set_yticks([0, 1, 2])
    ax2.set_title(r"(b) Quantized $m=1$ mode births as throat widens")
    ax2.set_xlim(0.05, 1.5)
    ax2.set_ylim(-0.15, 2.70)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95)

    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig1_wormhole_kink_overview.{ext}", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    make_intro_fig()
    print("Generated intro/figures/fig1_wormhole_kink_overview.*")
