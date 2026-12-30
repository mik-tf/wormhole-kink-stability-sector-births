#!/usr/bin/env python3
"""Generate publication figures for W14-B6 (wormhole kink stability and sector births).

Outputs:
  figures/fig1_profile_pinning.pdf (.png)
  figures/fig2_sector_births.pdf (.png)
"""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(FIG_DIR.parent / "code"))
from verify_wormhole_kink import (
    mu0_of_R,
    omega0_sq,
    solve_kink_r,
    threshold_eigs_z_parity,
)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.2,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def compute_birth_radii(model, m_list=(1, 2, 3), N=1601):
    even_roots = []
    odd_roots = []
    Rs_scan = np.linspace(0.1, 3.5, 35)
    for m in m_list:
        e_ev = [threshold_eigs_z_parity(R, m, model=model, parity="even", Z=8.0, N=601)[0] for R in Rs_scan]
        e_od = [threshold_eigs_z_parity(R, m, model=model, parity="odd", Z=8.0, N=601)[0] for R in Rs_scan]
        for i in range(len(Rs_scan) - 1):
            if e_ev[i] * e_ev[i + 1] <= 0:
                even_roots.append(
                    brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="even", Z=8.0, N=N)[0], Rs_scan[i], Rs_scan[i + 1])
                )
            if e_od[i] * e_od[i + 1] <= 0:
                odd_roots.append(
                    brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="odd", Z=8.0, N=N)[0], Rs_scan[i], Rs_scan[i + 1])
                )
    return np.array(even_roots), np.array(odd_roots)


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9), constrained_layout=True)

    # Panel (a): phi^4 fixed-r profile monotonicity and potential depth D_R(r)
    r_grid = None
    colors = ["#1b4f72", "#117a65", "#b9770e"]
    for R, col, ls in [(0.25, colors[0], "-"), (0.7, colors[1], "-."), (2.0, colors[2], "--")]:
        rs, ph = solve_kink_r(R, model="phi4", L=16.0, N=801)
        r_grid = rs
        mask = rs <= 4.0
        D = 6.0 * (1.0 - ph ** 2)
        ax1.plot(rs[mask], D[mask], color=col, linestyle=ls, lw=1.7, label=rf"$D_R(r),\; R={R}$")
    D_flat = 6.0 / np.cosh(r_grid) ** 2
    mask = r_grid <= 4.0
    ax1.plot(r_grid[mask], D_flat[mask], color="#111111", linestyle=":", lw=1.8, label=r"$D_{\mathrm{flat}}(r) = 6\,\mathrm{sech}^2 r$")
    ax1.fill_between(r_grid[mask], D_flat[mask], color="#5dade2", alpha=0.14)
    ax1.set_xlabel(r"Physical geodesic coordinate $r$")
    ax1.set_ylabel(r"Potential depth $D_R(r) = M^2 - U''(\phi_R(r))$")
    ax1.set_title(r"(a) Depth ordering $D_{R_1}(r) < D_{R_2}(r) < D_{\mathrm{flat}}(r)$ ($\phi^4$)")
    ax1.set_xlim(0.0, 4.0)
    ax1.set_ylim(0.0, 6.5)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel (b): m=0 ground pinning 0 < omega_0^2(R) < min(M^2, 1/R^2) using shared solver
    Rs = np.array([0.16, 0.22, 0.30, 0.42, 0.58, 0.80, 1.05, 1.40, 1.90, 2.50])
    w_sg = np.array([omega0_sq(R, "sg", L=(112.0 if R <= 0.2 else 48.0), dr_target=0.01) for R in Rs])
    w_p4 = np.array([omega0_sq(R, "phi4", L=(112.0 if R <= 0.2 else 48.0), dr_target=0.01) for R in Rs])
    R_dense = np.linspace(0.15, 2.55, 250)
    cap_sg = np.minimum(1.0, 1.0 / R_dense ** 2)
    cap_p4 = np.minimum(4.0, 1.0 / R_dense ** 2)

    ax2.fill_between(R_dense, 0.0, cap_p4, color="#d5f5e3", alpha=0.22, label=r"Pinning band $(0, \min(4, 1/R^2))$")
    ax2.plot(R_dense, cap_p4, color="#7f8c8d", linestyle="--", lw=1.2, label=r"Ceiling $\min(M^2, 1/R^2)$")
    ax2.plot(R_dense, cap_sg, color="#7f8c8d", linestyle=":", lw=1.2)
    ax2.plot(Rs, w_p4, "o-", color="#922b21", ms=4.2, lw=1.6, label=r"$\phi^4$ ground $\omega_0^2(R)$ ($M^2=4$)")
    ax2.plot(Rs, w_sg, "s-", color="#1b4f72", ms=4.2, lw=1.6, label=r"SG ground $\omega_0^2(R)$ ($M^2=1$)")
    ax2.set_xlabel(r"Throat radius $R$")
    ax2.set_ylabel(r"Radial pinning eigenvalue $\omega_0^2(R)$")
    ax2.set_title(r"(b) Monotone ground pinning $0 < \omega_0^2(R) < \min(M^2, 1/R^2)$")
    ax2.set_xlim(0.12, 2.58)
    ax2.set_ylim(0.0, 4.35)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.9)

    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig1_profile_pinning.{ext}", dpi=220)
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9), constrained_layout=True)

    # Panel (a): Conformal calibration mu_0(R) intersecting m^2 = 1, 4, 9 (computed from shared solver)
    Rs_mu = np.linspace(0.15, 3.25, 32)
    mu_sg = np.array([mu0_of_R(R, "sg", Z=max(8.0, float(np.arcsinh(24.0 / R)) + 0.5) + 2.5, dz_target=0.005) for R in Rs_mu])
    mu_p4 = np.array([mu0_of_R(R, "phi4", Z=max(8.0, float(np.arcsinh(24.0 / R)) + 0.5) + 2.5, dz_target=0.005) for R in Rs_mu])

    ax1.plot(Rs_mu, mu_p4, color="#922b21", lw=1.8, label=r"$\phi^4$ conformal calibration $\mu_0(R)$")
    ax1.plot(Rs_mu, mu_sg, color="#1b4f72", lw=1.8, label=r"SG conformal calibration $\mu_0(R)$")
    for m, ycol, xpos, ha in [
        (1, "#117a65", 3.20, "right"),
        (2, "#b9770e", 3.20, "right"),
        (3, "#6c3483", 0.18, "left"),
    ]:
        ax1.axhline(m ** 2, color=ycol, linestyle="--", lw=1.0, alpha=0.8)
        ax1.text(xpos, m ** 2 + 0.30, rf"$m={m}\;(m^2={m**2})$", color=ycol, fontsize=8.0, ha=ha)

    # Dynamically computed first-birth radii markers (N=1601)
    sg_even, _ = compute_birth_radii("sg", m_list=(1, 2, 3), N=1601)
    p4_even, p4_odd = compute_birth_radii("phi4", m_list=(1, 2, 3), N=1601)
    ax1.plot(sg_even, [1.0, 4.0, 9.0], "s", color="#1b4f72", ms=5.5, zorder=5)
    ax1.plot(p4_even, [1.0, 4.0, 9.0], "o", color="#922b21", ms=5.5, zorder=5)

    ax1.set_xlabel(r"Throat radius $R$")
    ax1.set_ylabel(r"Conformal ground depth $\mu_0(R) = -\inf\,\mathrm{spec}(K_R)$")
    ax1.set_title(r"(a) Conformal Birman-Schwinger threshold $\mu_0(R) = m^2$")
    ax1.set_xlim(0.12, 3.28)
    ax1.set_ylim(0.0, 14.5)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.9)

    # Panel (b): Ordered critical birth radii for m = 1, 2, 3
    ms = np.array([1, 2, 3])

    ax2.fill_betweenx(ms, p4_even, p4_odd, color="#f5b7b1", alpha=0.22, label=r"$\phi^4$ single-mode window $(R_{m,1}^{\phi^4}, R_{m,2}^{\phi^4})$")
    ax2.plot(p4_even, ms, "o-", color="#922b21", lw=1.7, ms=5.2, label=r"$\phi^4$ even birth $R_{m,1}^{\phi^4}$")
    ax2.plot(p4_odd, ms, "D--", color="#c0392b", lw=1.6, ms=5.0, label=r"$\phi^4$ odd birth $R_{m,2}^{\phi^4}$")
    ax2.plot(sg_even, ms, "s-", color="#1b4f72", lw=1.7, ms=5.2, label=r"SG even birth $R_{m,1}^{\mathrm{SG}}$")

    ax2.set_xlabel(r"Critical throat radius $R_{m,j}$")
    ax2.set_ylabel(r"Angular Fourier sector $m$")
    ax2.set_yticks([1, 2, 3])
    ax2.set_title(r"(b) Exact ordered birth sequence ($1$ for SG, $2$ for $\phi^4$)")
    ax2.set_xlim(0.0, 3.35)
    ax2.set_ylim(0.65, 3.35)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.9)

    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig2_sector_births.{ext}", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated figures/fig1_profile_pinning.* and figures/fig2_sector_births.*")
