"""Independent symbolic and high-precision numerical verification for W14-B6:
Centered SG and phi^4 kinks on the catenoid / Ellis wormhole throat.
"""
import argparse
import os
import sys
import numpy as np
import sympy as sp
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import brentq


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def verify_sympy_identities():
    lines = ["=== [1] SYMPY EXACT ALGEBRAIC IDENTITIES ==="]
    k, s, S, R, m = sp.symbols("k s S R m", positive=True, real=True)
    t0 = sp.Symbol("t0", nonnegative=True, real=True)

    def geom_fn(kv, sv, tv):
        return kv / (sv + tv) + (2 * sv - tv) / (4 * (sv + tv) ** 2)

    diff_cap = sp.factor(geom_fn(k, S, t0) - sp.Rational(3, 4) / (S + t0))
    expected_cap = ((4 * k - 1) * S + (4 * k - 4) * t0) / (4 * (S + t0) ** 2)
    assert sp.simplify(diff_cap - expected_cap) == 0
    lines.append(f"geom(k,S,t) - 3/(4*(S+t)) = {diff_cap} [residual=0]")

    diff_drop = sp.factor(geom_fn(k, s, t0) - geom_fn(k, S, t0))
    expected_drop = (
        (S - s)
        * ((4 * k + 2) * S * s + (4 * k - 1) * S * t0 + (4 * k - 1) * s * t0 + (4 * k - 4) * t0 ** 2)
        / (4 * (S + t0) ** 2 * (s + t0) ** 2)
    )
    assert sp.simplify(diff_drop - expected_drop) == 0
    lines.append(f"geom(k,s,t) - geom(k,S,t) = {diff_drop} [residual=0]")

    Cm = m ** 2 / (s + t0) + (2 * s - t0) / (4 * (s + t0) ** 2)
    dCm_ds = sp.factor(2 * (s + t0) ** 3 * sp.diff(Cm, s))
    expected_dCm = (2 - 2 * m ** 2) * t0 - (1 + 2 * m ** 2) * s
    assert sp.simplify(dCm_ds - expected_dCm) == 0
    lines.append(f"2*(s+t)^3 * d_s C_m = {dCm_ds} [residual=0]")

    x = sp.Symbol("x", real=True)
    psi = sp.Function("psi")(x)
    a = sp.sqrt(R ** 2 + x ** 2)
    eta = psi / sp.sqrt(a)
    lhs = sp.simplify(sp.sqrt(a) * (-sp.diff(a * sp.diff(eta, x), x) / a))
    C0_exact = (2 * R ** 2 - x ** 2) / (4 * (R ** 2 + x ** 2) ** 2)
    rhs = -sp.diff(psi, x, 2) + C0_exact * psi
    assert sp.simplify(lhs - rhs) == 0
    lines.append(f"Conjugated curvature potential C_0 = {C0_exact} [residual=0]")

    bp = sp.factor(sp.diff(x / (R ** 2 + x ** 2), x))
    bp_diff = sp.factor(bp - 1 / R ** 2)
    expected_bp_diff = -(x ** 2) * (3 * R ** 2 + x ** 2) / (R ** 2 * (R ** 2 + x ** 2) ** 2)
    assert sp.simplify(bp_diff - expected_bp_diff) == 0
    lines.append(f"b'(r) - 1/R^2 = {bp_diff} [residual=0]")

    z = sp.Symbol("z", real=True)
    az = R * sp.cosh(z)
    a2z = sp.simplify(sp.diff(az ** 2, z))
    assert sp.simplify(a2z - 2 * R ** 2 * sp.sinh(z) * sp.cosh(z)) == 0
    lines.append(f"(a^2)_z = {a2z} [residual=0]")
    return lines


def solve_kink_r(R, model="sg", L=20.0, N=801):
    rs = np.linspace(0.0, L, N)
    dr = rs[1] - rs[0]
    rp_r = rs / (R ** 2 + rs ** 2)
    Z_kink = float(np.arcsinh(min(40.0, L) / R))
    if R < 0.3:
        zs_i, _, phi_zi = solve_kink_z(R, model=model, Z=Z_kink, N=2001)
        phi = np.interp(np.arcsinh(rs / R), zs_i, phi_zi)
        if R < 0.12:
            # At very small R, conformal z resolves the r~R layer accurately without O(R) mesh stiffness
            return rs, phi
    else:
        phi = (4.0 * np.arctan(np.exp(rs)) - np.pi) if model == "sg" else np.tanh(rs)
    target = np.pi if model == "sg" else 1.0
    converged = False
    for _ in range(60):
        pp = np.zeros(N)
        p1 = np.zeros(N)
        pp[1:-1] = (phi[2:] - 2 * phi[1:-1] + phi[:-2]) / dr ** 2
        p1[1:-1] = (phi[2:] - phi[:-2]) / (2 * dr)
        if model == "sg":
            Up = -np.sin(phi)
            Upp = -np.cos(phi)
        else:
            Up = 2.0 * phi * (phi ** 2 - 1.0)
            Upp = 6.0 * phi ** 2 - 2.0
        res = -pp - rp_r * p1 + Up
        res[0] = phi[0]
        res[-1] = phi[-1] - target
        res_norm = float(np.max(np.abs(res)))
        if res_norm < 1e-10:
            converged = True
            break
        ab = np.zeros((3, N))
        diag = 2.0 / dr ** 2 + Upp
        diag[0] = 1.0
        diag[-1] = 1.0
        sup = -1.0 / dr ** 2 - rp_r[:-1] / (2 * dr)
        sup[0] = 0.0
        sub = -1.0 / dr ** 2 + rp_r[1:] / (2 * dr)
        sub[-1] = 0.0
        ab[0, 1:] = sup
        ab[1, :] = diag
        ab[2, :-1] = sub
        step = solve_banded((1, 1), ab, -res)
        alpha = 1.0
        while alpha > 1e-4:
            cand = phi + alpha * step
            cand_pp = np.zeros(N)
            cand_p1 = np.zeros(N)
            cand_pp[1:-1] = (cand[2:] - 2 * cand[1:-1] + cand[:-2]) / dr ** 2
            cand_p1[1:-1] = (cand[2:] - cand[:-2]) / (2 * dr)
            cand_Up = (-np.sin(cand)) if model == "sg" else (2.0 * cand * (cand ** 2 - 1.0))
            cand_res = -cand_pp - rp_r * cand_p1 + cand_Up
            cand_res[0] = cand[0]
            cand_res[-1] = cand[-1] - target
            if float(np.max(np.abs(cand_res))) < res_norm:
                phi = cand
                break
            alpha *= 0.5
        else:
            phi = phi + 0.1 * step
    assert converged, f"solve_kink_r did not converge for R={R}, model={model} (res={res_norm})"
    return rs, phi


def solve_kink_z(R, model="sg", Z=10.0, N=1001):
    zs = np.linspace(0.0, Z, N)
    dz = zs[1] - zs[0]
    w2 = (R * np.cosh(zs)) ** 2
    r_z = np.minimum(40.0, R * np.sinh(zs))
    phi = (4.0 * np.arctan(np.exp(r_z)) - np.pi) if model == "sg" else np.tanh(r_z)
    target = np.pi if model == "sg" else 1.0
    # Clamp outer points where R*sinh(z) > 35 so w2*U' cannot suffer float64 amplification of (target - phi)
    outer = (R * np.sinh(zs)) > 35.0
    phi[outer] = target
    converged = False
    for _ in range(80):
        pp = np.zeros(N)
        pp[1:-1] = (phi[2:] - 2 * phi[1:-1] + phi[:-2]) / dz ** 2
        Up = (-np.sin(phi)) if model == "sg" else (2.0 * phi * (phi ** 2 - 1.0))
        Upp = (-np.cos(phi)) if model == "sg" else (6.0 * phi ** 2 - 2.0)
        res = -pp + w2 * Up
        res[0] = phi[0]
        res[outer] = phi[outer] - target
        res[-1] = phi[-1] - target
        res_norm = float(np.max(np.abs(res)))
        if res_norm < 1e-9:
            converged = True
            break
        sub = np.full(N - 1, -1.0 / dz ** 2)
        sub[-1] = 0.0
        sub[outer[1:]] = 0.0
        sup = np.full(N - 1, -1.0 / dz ** 2)
        sup[0] = 0.0
        sup[outer[:-1]] = 0.0
        diag = 2.0 / dz ** 2 + w2 * Upp
        diag[0] = 1.0
        diag[outer] = 1.0
        diag[-1] = 1.0
        ab = np.zeros((3, N))
        ab[0, 1:] = sup
        ab[1, :] = diag
        ab[2, :-1] = sub
        step = solve_banded((1, 1), ab, -res)
        alpha = 1.0
        while alpha > 1e-4:
            cand = phi + alpha * step
            cand_Up = (-np.sin(cand)) if model == "sg" else (2.0 * cand * (cand ** 2 - 1.0))
            cand_pp = np.zeros(N)
            cand_pp[1:-1] = (cand[2:] - 2 * cand[1:-1] + cand[:-2]) / dz ** 2
            cand_res = -cand_pp + w2 * cand_Up
            cand_res[0] = cand[0]
            cand_res[outer] = cand[outer] - target
            cand_res[-1] = cand[-1] - target
            if float(np.max(np.abs(cand_res))) < res_norm:
                phi = cand
                break
            alpha *= 0.5
        else:
            phi = phi + 0.1 * step
    assert converged, f"solve_kink_z did not converge for R={R}, model={model} (res={res_norm})"
    return zs, dz, phi


def omega0_sq(R, model="sg", L=40.0, dr_target=0.02):
    N = int(round(L / dr_target)) + 1
    rs, ph_half = solve_kink_r(R, model=model, L=L, N=N)
    dr = rs[1] - rs[0]
    r_full = np.concatenate([-rs[:0:-1], rs])
    ph = np.concatenate([-ph_half[:0:-1], ph_half])
    Upp = (-np.cos(ph)) if model == "sg" else (6.0 * ph ** 2 - 2.0)
    C0 = (2.0 * R ** 2 - r_full ** 2) / (4.0 * (R ** 2 + r_full ** 2) ** 2)
    V_in = (Upp + C0)[1:-1]
    return float(
        eigh_tridiagonal(
            2.0 / dr ** 2 + V_in,
            np.full(len(V_in) - 1, -1.0 / dr ** 2),
            eigvals_only=True,
            select="i",
            select_range=(0, 0),
        )[0]
    )


def mu0_of_R(R, model="sg", Z=None, dz_target=0.01):
    # Free-tail Robin matching for the truncated well beyond asinh(24 / R):
    # solve for kappa = sqrt(mu0) > 0 where the lowest eigenvalue of K_R + kappa^2
    # with discrete outgoing Robin row eta'(Z) = -kappa * eta(Z) vanishes.
    if Z is None:
        Z = max(8.0, float(np.arcsinh(24.0 / R)) + 0.5)
    N = int(round(Z / dz_target)) + 1
    zs, dz, phi = solve_kink_z(R, model=model, Z=Z, N=N)
    w2 = (R * np.cosh(zs)) ** 2
    D = (1.0 + np.cos(phi)) if model == "sg" else (6.0 * (1.0 - phi ** 2))
    V_base = -w2 * D
    e = np.full(N - 1, -1.0 / dz ** 2)
    e[0] = -np.sqrt(2.0) / dz ** 2
    e[-1] = -np.sqrt(2.0) / dz ** 2

    def min_eig(kappa):
        d = 2.0 / dz ** 2 + V_base + kappa ** 2
        d[-1] = 2.0 / dz ** 2 + 2.0 * kappa / dz + V_base[-1] + kappa ** 2
        return float(eigh_tridiagonal(d, e, eigvals_only=True, select="i", select_range=(0, 0))[0])

    k_lo, k_hi = 1e-6, 15.0
    assert min_eig(k_lo) < 0.0 and min_eig(k_hi) > 0.0, f"mu0 bracket failed for R={R}, model={model}"
    kappa_star = brentq(min_eig, k_lo, k_hi)
    return kappa_star ** 2


def threshold_eigs_z_parity(R, m, model="sg", parity="even", Z=8.0, N=1001):
    zs, dz, phi = solve_kink_z(R, model=model, Z=Z, N=N)
    w2 = (R * np.cosh(zs)) ** 2
    D = (1.0 + np.cos(phi)) if model == "sg" else (6.0 * (1.0 - phi ** 2))
    V = m ** 2 - w2 * D
    if parity == "even":
        d = 2.0 / dz ** 2 + V
        d[-1] = 2.0 / dz ** 2 + 2.0 * m / dz + V[-1]
        e = np.full(N - 1, -1.0 / dz ** 2)
        e[0] = -np.sqrt(2.0) / dz ** 2
        e[-1] = -np.sqrt(2.0) / dz ** 2
    else:
        V_sub = V[1:]
        M = len(V_sub)
        d = 2.0 / dz ** 2 + V_sub
        d[-1] = 2.0 / dz ** 2 + 2.0 * m / dz + V_sub[-1]
        e = np.full(M - 1, -1.0 / dz ** 2)
        e[-1] = -np.sqrt(2.0) / dz ** 2
    return eigh_tridiagonal(d, e, eigvals_only=True, select="i", select_range=(0, 1))


def physical_bound_count_below_M2(R, m, model="sg", L=30.0, N=1501):
    rs, ph_half = solve_kink_r(R, model=model, L=L, N=N)
    dr = rs[1] - rs[0]
    r_full = np.concatenate([-rs[:0:-1], rs])
    ph = np.concatenate([-ph_half[:0:-1], ph_half])
    M2 = 1.0 if model == "sg" else 4.0
    Upp = (-np.cos(ph)) if model == "sg" else (6.0 * ph ** 2 - 2.0)
    Cm = m ** 2 / (R ** 2 + r_full ** 2) + (2.0 * R ** 2 - r_full ** 2) / (4.0 * (R ** 2 + r_full ** 2) ** 2)
    V_in = (Upp + Cm)[1:-1]
    eigs = eigh_tridiagonal(
        2.0 / dr ** 2 + V_in,
        np.full(len(V_in) - 1, -1.0 / dr ** 2),
        eigvals_only=True,
        select="i",
        select_range=(0, 4),
    )
    return int(np.sum(eigs < M2 - 1e-6)), eigs


def run_verification(out_dir):
    if sys.flags.optimize:
        raise RuntimeError("Run verify_wormhole_kink.py without -O so all checks remain active")
    out_lines = []
    out_lines.extend(verify_sympy_identities())

    out_lines.append("\n=== [2] FIXED-r PROFILE MONOTONICITY & FLAT LIMIT ===")
    Rs_prof = [0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0]
    for model in ["sg", "phi4"]:
        phis, Ds = [], []
        for R in Rs_prof:
            rs, ph = solve_kink_r(R, model=model, L=24.0, N=961)
            phis.append(ph)
            D = (1.0 + np.cos(ph)) if model == "sg" else (6.0 * (1.0 - ph ** 2))
            Ds.append(D)
        ph_flat = (4.0 * np.arctan(np.exp(rs)) - np.pi) if model == "sg" else np.tanh(rs)
        err_flat = float(np.max(np.abs(phis[-1] - ph_flat)))
        check(err_flat < 5e-4, f"{model} R=100 flat discrepancy {err_flat} >= 5e-4")
        out_lines.append(f"{model:4s}: R=100 vs flat exact max err = {err_flat:.3e} (< 5e-4 tol PASS)")
        mask = (rs > 0.05) & (rs < 12.0)
        for k in range(len(Rs_prof) - 1):
            max_dphi = float(np.max(phis[k + 1][mask] - phis[k][mask]))
            min_dD = float(np.min(Ds[k + 1][mask] - Ds[k][mask]))
            check(max_dphi < 0.0 and min_dD > 0.0, f"Monotonicity failed for {model} at R={Rs_prof[k]}")
            out_lines.append(
                f"  R={Rs_prof[k]:5.2f} -> {Rs_prof[k+1]:6.2f}: max(phi2-phi1)={max_dphi:+.3e}, min(D2-D1)={min_dD:+.3e}"
            )

    out_lines.append("\n=== [3] PHYSICAL m=0 GROUND PINNING & CONFORMAL CALIBRATION mu0(R) (INDEPENDENT DOMAIN & MESH CHECKS) ===")
    Rs_pin = [0.15, 0.25, 0.40, 0.70, 1.00, 1.50, 2.50]
    for model in ["sg", "phi4"]:
        M2 = 1.0 if model == "sg" else 4.0
        out_lines.append(f"-- {model} (M^2={M2}) --")
        prev_w0 = 1e9
        prev_mu0 = -1.0
        for R in Rs_pin:
            L_use = 112.0 if R <= 0.2 else 48.0
            w0_base = omega0_sq(R, model=model, L=L_use, dr_target=0.01)
            w0_dom = omega0_sq(R, model=model, L=2.0 * L_use, dr_target=0.01)
            w0_mesh = omega0_sq(R, model=model, L=L_use, dr_target=0.005)
            dL = abs(w0_dom - w0_base)
            dx = abs(w0_mesh - w0_base)
            check(dL < 5e-5, f"Domain check failed for {model} R={R}: dL={dL}")
            check(dx < 5e-4, f"Mesh check failed for {model} R={R}: dx={dx}")

            Z_base = max(8.0, float(np.arcsinh(24.0 / R)) + 0.5)
            mu0_coarse = mu0_of_R(R, model=model, Z=Z_base, dz_target=0.01)
            mu0_dom = mu0_of_R(R, model=model, Z=Z_base + 2.5, dz_target=0.01)
            mu0_fine = mu0_of_R(R, model=model, Z=Z_base + 2.5, dz_target=0.005)
            dZ = abs(mu0_dom - mu0_coarse)
            dz_err = abs(mu0_fine - mu0_dom)
            check(dZ < 5e-5, f"Conformal domain check failed for {model} R={R}: dZ={dZ}")
            check(dz_err < 2e-4, f"Conformal mesh check failed for {model} R={R}: dz={dz_err}")

            cap = min(M2, 1.0 / R ** 2)
            check(0.0 < w0_base < cap and w0_base < prev_w0, f"Pinning failed for {model} R={R}")
            check(0.0 < mu0_fine and mu0_fine > prev_mu0, f"mu0 monotonicity failed for {model} R={R}")
            prev_w0 = w0_base
            prev_mu0 = mu0_fine
            out_lines.append(
                f"  R={R:4.2f} (L={L_use:5.1f}, dr=0.01; Z={Z_base+2.5:4.1f}, dz=0.005): omega0^2={w0_base:.6f} (dL={dL:.1e}, dx={dx:.1e}) < cap={cap:.6f}, mu0(R)={mu0_fine:.6f} (dZ={dZ:.1e}, dz={dz_err:.1e})"
            )

    out_lines.append("\n=== [4] NONZERO-SECTOR TRIDIAGONAL ROOT SEARCH (N=801 vs N=1601 ON Z=8.0, PLUS Z=10.0 CHECK; PHYSICAL-r 5-LEVEL CONSISTENCY CHECK) ===")
    radii_table = {}
    for model in ["sg", "phi4"]:
        out_lines.append(f"-- {model} --")
        radii_table[model] = {}
        for m in [1, 2, 3]:
            Rs_scan = np.linspace(0.1, 3.5, 35)
            e_ev = [threshold_eigs_z_parity(R, m, model=model, parity="even", Z=8.0, N=601)[0] for R in Rs_scan]
            e_od = [threshold_eigs_z_parity(R, m, model=model, parity="odd", Z=8.0, N=601)[0] for R in Rs_scan]
            roots_801 = []
            roots_1601 = []
            roots_z10 = []
            parities = []
            for i in range(len(Rs_scan) - 1):
                if e_ev[i] * e_ev[i + 1] <= 0:
                    r8 = brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="even", Z=8.0, N=801)[0], Rs_scan[i], Rs_scan[i + 1])
                    r16 = brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="even", Z=8.0, N=1601)[0], Rs_scan[i], Rs_scan[i + 1])
                    rz10 = brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="even", Z=10.0, N=1001)[0], Rs_scan[i], Rs_scan[i + 1])
                    roots_801.append(r8)
                    roots_1601.append(r16)
                    roots_z10.append(rz10)
                    parities.append("even")
                if e_od[i] * e_od[i + 1] <= 0:
                    r8 = brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="odd", Z=8.0, N=801)[0], Rs_scan[i], Rs_scan[i + 1])
                    r16 = brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="odd", Z=8.0, N=1601)[0], Rs_scan[i], Rs_scan[i + 1])
                    rz10 = brentq(lambda r: threshold_eigs_z_parity(r, m, model=model, parity="odd", Z=10.0, N=1001)[0], Rs_scan[i], Rs_scan[i + 1])
                    roots_801.append(r8)
                    roots_1601.append(r16)
                    roots_z10.append(rz10)
                    parities.append("odd")
            order = np.argsort(roots_1601)
            roots_801 = [roots_801[j] for j in order]
            roots_1601 = [roots_1601[j] for j in order]
            roots_z10 = [roots_z10[j] for j in order]
            parities = [parities[j] for j in order]
            if model == "sg":
                check(len(roots_1601) == 1 and parities == ["even"], f"Unexpected SG parity/count at m={m}")
            else:
                check(len(roots_1601) == 2 and parities == ["even", "odd"], f"Unexpected phi4 parity/count at m={m}")
            radii_table[model][m] = roots_1601
            for idx_b, (par, r8, r16, rz10) in enumerate(zip(parities, roots_801, roots_1601, roots_z10)):
                check(abs(r16 - r8) < 5e-4, f"Birth mesh diff too large: {r16} vs {r8}")
                check(abs(rz10 - r8) < 1e-4, f"Birth domain diff too large: {rz10} vs {r8}")
                c_lo, _ = physical_bound_count_below_M2(r16 - 0.03, m, model=model)
                c_hi, _ = physical_bound_count_below_M2(r16 + 0.03, m, model=model)
                check(c_lo == idx_b and c_hi == idx_b + 1, f"Unexpected jump {c_lo}->{c_hi} at {model} m={m}")
                out_lines.append(
                    f"  m={m} ({par:4s}): R_801={r8:.6f}, R_1601={r16:.6f}, dZ(10-8)={abs(rz10-r8):.1e}, phys_count_5eig(-/+0.03)=({c_lo} -> {c_hi})"
                )
        for j in range(len(radii_table[model][1])):
            check(radii_table[model][1][j] < radii_table[model][2][j] < radii_table[model][3][j], "m-ordering failed")

    out_lines.append("\n=== [5] ADVERSARIAL BOUNDARY SCAN CHECKS (GENERATED FROM COMPUTED RUNS) ===")
    Z_005 = max(8.0, float(np.arcsinh(24.0 / 0.05)) + 0.5)
    N_005 = int(round(Z_005 / 0.01)) + 1
    mu0_sg_005 = mu0_of_R(0.05, model="sg", Z=Z_005, dz_target=0.01)
    mu0_p4_005 = mu0_of_R(0.05, model="phi4", Z=Z_005, dz_target=0.01)
    mu0_sg_005_ext = mu0_of_R(0.05, model="sg", Z=Z_005 + 2.0, dz_target=0.005)
    mu0_p4_005_ext = mu0_of_R(0.05, model="phi4", Z=Z_005 + 2.0, dz_target=0.005)
    check(abs(mu0_sg_005_ext - mu0_sg_005) < 5e-5, "SG R=0.05 refinement check failed")
    check(abs(mu0_p4_005_ext - mu0_p4_005) < 5e-5, "phi4 R=0.05 refinement check failed")
    w0_sg_10 = omega0_sq(10.0, model="sg", L=40.0, dr_target=0.02)
    w0_p4_10 = omega0_sq(10.0, model="phi4", L=40.0, dr_target=0.02)
    check(0.0 < mu0_sg_005_ext < 0.04 and 0.0 < mu0_p4_005_ext < 0.35, "Small-throat mu0 out of range")
    check(0.0 < w0_sg_10 < 1.0 / 100.0 and 0.0 < w0_p4_10 < 1.0 / 100.0, "Large-throat pinning out of range")
    c_sg_005, _ = physical_bound_count_below_M2(0.05, 1, model="sg")
    c_p4_005, _ = physical_bound_count_below_M2(0.05, 1, model="phi4")
    c_sg_10, _ = physical_bound_count_below_M2(10.0, 1, model="sg")
    c_p4_10, _ = physical_bound_count_below_M2(10.0, 1, model="phi4")
    check(c_sg_005 == 0 and c_p4_005 == 0 and c_sg_10 == 1 and c_p4_10 == 2, "Boundary m=1 counts mismatch")
    out_lines.append(f"R=0.05 small-throat check (Z={Z_005:.1f}, N={N_005} vs Z={Z_005+2.0:.1f}, N={int(round((Z_005+2.0)/0.005))+1}): mu0_sg={mu0_sg_005_ext:.6f}, mu0_p4={mu0_p4_005_ext:.6f}, m=1 counts=({c_sg_005}, {c_p4_005})")
    out_lines.append(f"R=10.0 large-throat check (L=40.0, dr=0.02): w0_sg={w0_sg_10:.6f} < 0.01, w0_p4={w0_p4_10:.6f} < 0.01, m=1 counts=({c_sg_10}, {c_p4_10})")

    os.makedirs(out_dir, exist_ok=True)
    rep_path = os.path.join(out_dir, "python_verification.txt")
    with open(rep_path, "w", encoding="utf-8") as f:
        f.write("\n".join(out_lines) + "\n")

    bscan = [
        "# Adversarial Boundary-Hypothesis Scan (MT-425)",
        "",
        "All checks below were generated directly from the verified numerical/symbolic run in `code/verify_wormhole_kink.py` (with explicit tolerance checks enabled):",
        f"1. Small-throat boundary R = 0.05 (conformal domains Z={Z_005:.1f}, N={N_005} and Z={Z_005+2.0:.1f}, N={int(round((Z_005+2.0)/0.005))+1}, truncated profile clamped where R sinh z > 35): mu_0^SG(0.05) = {mu0_sg_005_ext:.6f} > 0, mu_0^phi4(0.05) = {mu0_p4_005_ext:.6f} > 0, and m = 1 physical 5-level bound counts at R=0.05 are ({c_sg_005}, {c_p4_005}).",
        f"2. Large-throat boundary R = 10.0 (pinning L=40.0, dr=0.02) and R = 100.0 (L=24.0, N=961): radial pinning satisfies w0_SG^2(10) = {w0_sg_10:.6f} < 0.01 and w0_phi4^2(10) = {w0_p4_10:.6f} < 0.01, m = 1 physical 5-level counts at R=10 (L=30.0, N=1501) are ({c_sg_10}, {c_p4_10}), and R = 100 profiles match the exact flat kinks within 5e-4 tolerance.",
        "3. Sector boundary m = 0 vs m >= 1 (SymPy algebraic deduction from closed-form expressions; separate from finite C99 interval boxes): at m = 0, geom(0, s, t) = (2s - t)/(4(s+t)^2) violates both the 3/(4(S+t)) lower cap and strict R-monotonicity; for m >= 1, C_m >= 3/(4(s+t)) > 0 and d_s C_m < 0 pointwise.",
        "4. Barta derivative boundary r = 0 vs r > 0 (SymPy algebraic deduction, with separate C99 interval checks on 49 boxes): at r = 0, b'(0) = 1/R^2 (equality); for r > 0, b'(r) - 1/R^2 = -r^2(3R^2+r^2)/(R^2(R^2+r^2)^2) < 0 strictly.",
        "5. Birth threshold consistency R = R_{m,j} +/- 0.03: evaluated via the lowest 5 tridiagonal physical-r eigenvalues with 10^-6 margin, discrete counts step from 0 to 1 (SG) and 0 to 1 to 2 (phi4) across m = 1, 2, 3.",
        "",
        "Status: PASS",
    ]
    with open(os.path.join(out_dir, "boundary_scan.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(bscan) + "\n")
    print("\n".join(out_lines))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results")
    args = ap.parse_args()
    run_verification(args.out)
