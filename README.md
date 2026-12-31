# All-Radius Stability, Monotone Ground Pinning, and Exact Nonzero-Sector Birth Sequence for Centered Sine-Gordon and Quartic Kinks on a Catenoid Throat

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25840109.svg)](https://doi.org/10.5281/zenodo.25840109)

Rigorous stability, monotone radial ground pinning, conformal Birman-Schwinger calibration, and complete nonzero angular-sector bound-state birth classification for centered sine-Gordon (`M^2 = 1`) and `phi^4` (`M^2 = 4`) kinks on the two-dimensional catenoid / Ellis wormhole surface `ds^2 = dr^2 + (R^2 + r^2) dtheta^2` (`R > 0`).

## Main results

- **Fixed-r profile monotonicity and depth ordering:** At every fixed physical coordinate `r > 0`, the unique odd increasing kink `phi_R(r)` decreases strictly with `R` (`phi_flat(r) < phi_{R_2}(r) < phi_{R_1}(r) < v`), so the potential depth `D_R(r) = M^2 - U''(phi_R(r))` increases strictly toward `D_flat(r)` (`2 sech^2 r` for sine-Gordon, `6 sech^2 r` for `phi^4`).
- **All-sector strict stability and monotone ground pinning:** Every Fourier sector `m in Z` satisfies `inf spec(L_m) > 0`, and the radial ground eigenvalue satisfies `0 < omega_0^2(R) < min(M^2, 1/R^2)`, strictly decreasing in `R`.
- **Universal conformal calibration and exact nonzero-sector birth sequence:** In conformal coordinate `z = \mathrm{asinh}(r/R)`, `mu_0(R)` rises continuously and strictly from `0` to `infinity`. Every nonzero sector `m >= 1` has `1` finite positive critical birth radius for sine-Gordon (even in `r`) and `2` ordered critical birth radii for `phi^4` (even then odd in `r`), strictly increasing with `m`, with threshold decay `|r|^{-m}` (zero-energy resonance at `m = 1`, `L^2` eigenfunction for `m >= 2`).

## Contents

- `wormhole-kink-stability-sector-births.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/make_intro_figure.py`).
- `figures/`: the manuscript figures and `figures/make_figures.py`.
- `lean/`: standalone Lean 4.36.0 formalization (`lean/WormholeKink/Core.lean`, `lean/AxiomsCheck.lean`, and compact 42-line statement boundary `lean/Challenge.lean`).
- `code/`: zero-libm IEEE-754 C99 interval certifier (`code/wormhole_kink_cert.c`, `code/run_cert.sh`, `code/replay.sh`) and independent SymPy/SciPy verification (`code/verify_wormhole_kink.py`).
- `results/`: recorded verification outputs (`results/c99_cert_out.txt` interval-certified by C99; `results/audit_cert.txt`, `results/python_verification.txt`, `results/boundary_scan.txt`) and `results/SHA256SUMS`.
- `PROVENANCE.md`: timeline, authorship, unformalized-prose lemma inventory, and cross-family priority audit record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `nm`, and Python 3 (with `numpy`, `scipy`, `sympy`):

```bash
bash code/replay.sh quick
bash code/replay.sh all
```

`code/replay.sh quick` compiles `code/wormhole_kink_cert.c` at `-O0`, `-O2`, and `UBSan` with strict IEEE-754 flags (`-std=c99 -ffp-contract=off -mno-fma -mno-80387 -fno-builtin`, no `-lm`), checks `FMA=0`, `hwsqrt=0`, `x87=0`, `libm=none`, verifies byte-identical output across all three builds, and runs all 5 paired control and sabotage tests. Inside `lean/`, `lake build WormholeKink`, `lake env lean AxiomsCheck.lean`, and `lake env leanchecker WormholeKink.Core` verify all five Lean theorems with zero `sorry` and standard axioms only.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean 4 formalization are under the MIT license (`LICENSE`).
