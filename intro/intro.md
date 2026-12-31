---
title: "When a Curved Throat Traps Waves: Stability and Mode Births of Kinks on a Catenoid"
author: "Michaël Perreault"
description: "A plain-English companion to the proof of all-radius linear stability, monotone radial ground pinning, and the exact nonzero angular-sector bound-state birth sequence for centered sine-Gordon and phi^4 kinks on a catenoid / Ellis wormhole throat."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "When a curved throat traps waves"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A kink is a localized twist in a scalar field connecting two opposite vacuum states across a narrow transition wall. On a flat line, the kink can slide freely without costing energy, so its lowest vibrational mode sits at zero frequency. When that same kink is wrapped around the narrow waist of a catenoid or Ellis wormhole surface, the flaring geometry pins the kink firmly to the throat, turning the radial zero mode into a stable oscillation for every positive radius while creating critical throat radii in every nonzero angular wave sector, where trapped vibrational modes appear one by one (one birth for sine-Gordon and two for $\phi^4$). This plain-English companion explains the physical comparison, the ground-pinning bound, and the exact mode-birth staircase proved in the accompanying research paper *All-Radius Stability, Monotone Ground Pinning, and Exact Nonzero-Sector Birth Sequence for Centered Sine-Gordon and Quartic Kinks on a Catenoid Throat*.

**Keywords.** catenoid, Ellis wormhole, sine-Gordon kink, $\phi^4$ kink, spectral stability, ground pinning, threshold resonances.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25840109](https://doi.org/10.5281/zenodo.25840109). Preprint. CC BY 4.0.*

# Pinning a kink to a curved throat {#sec.intro}

In one flat spatial dimension, a sine-Gordon or $\phi^4$ kink smoothly interpolates between two degenerate ground states $-v$ and $+v$. Because flat space looks the same everywhere, shifting the kink sideways leaves its energy unchanged, creating a zero-frequency translation mode. On the two-dimensional catenoid or Ellis wormhole throat [Ell73, Bro73] with circumference $2\pi\sqrt{R^2 + r^2}$ and waist radius $R > 0$, shifting the kink away from the narrow waist at $r = 0$ stretches its transition wall around a wider circle, costing extra energy.

That geometric restoring force pins the centered kink $\phi_R(r)$ symmetrically at $r = 0$ and changes both its shape and its vibration spectrum. Comparing two throat radii $R_1 < R_2$ at the same physical geodesic distance $r > 0$ from the waist reveals a clean monotone law: a wider throat stretches the kink wall more gently, so $\phi_R(r)$ drops strictly toward the flat kink $\phi_{\mathrm{flat}}(r)$ as $R$ increases, while its potential well $D_R(r)$ deepens monotonically toward the reflectionless Pöschl-Teller well [PT33]. Earlier wormhole kink studies [Wat19, BDKK20] treated $(3+1)$-dimensional spherical throats in the purely radial sector; on the two-dimensional catenoid, every angular wave $e^{im\theta}$ ($m \in \mathbb{Z}$) enters the linearized spectrum on equal footing.

# Why the kink stays stable and counts its angular modes {#sec.births}

In the stretched conformal coordinate $z = \mathrm{asinh}(r/R)$, the spatial derivative $\phi_z$ of the kink gives an explicit positive barrier showing that every angular sector $m \in \mathbb{Z}$ has a strictly positive spectral bottom, with zero unstable or neutral modes at any radius $R > 0$. In the purely radial sector $m = 0$, Simon's weak-binding principle [Sim76] guarantees that a discrete pinning oscillation $\omega_0^2(R)$ exists below continuum threshold $M^2$ for every $R > 0$, while separate geometric comparison arguments trap it inside the band $0 < \omega_0^2(R) < \min(M^2, 1/R^2)$ and prove that it falls strictly as the throat widens.

![Catenoid throat geometry and quantized $m=1$ bound-state birth staircase. Panel (a) displays the catenoid waist cross-sections $\pm a(r) = \pm\sqrt{R^2 + r^2}$ for $R = 0.4$ (solid blue), $R = 1.0$ (dash-dotted teal), and $R = 1.8$ (dashed amber). Panel (b) plots the number of trapped bound states strictly below continuum threshold $M^2$ in the first nonzero angular sector $m = 1$, jumping from $0$ to $1$ at $R \approx 1.005$ for sine-Gordon (dashed blue) and sequentially from $0$ to $1$ to $2$ at $R \approx 0.396$ and $R \approx 0.787$ for $\phi^4$ (solid red).](figures/fig1_wormhole_kink_overview.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots upper and lower cross-section curves plus-or-minus sqrt(R^2 + r^2) against r from -3 to 3 for R = 0.4, 1.0, and 1.8, showing the narrowest throat waist at r = 0. Panel (b) plots the step-function bound-state count below M^2 for angular sector m = 1 against throat radius R from 0.05 to 1.5: the solid red phi^4 curve jumps from 0 to 1 at R = 0.396 and from 1 to 2 at R = 0.787, while the dashed blue sine-Gordon curve jumps from 0 to 1 at R = 1.005.
-->

Figure 1 summarizes the geometry and the nonzero-sector angular birth mechanism. In every nonzero angular sector $m \ge 1$, the centrifugal term $m^2/(R^2 + r^2)$ squeezes out all bound states when $R$ is small. As $R$ grows, both the deepening potential well and the weakening centrifugal barrier push every threshold eigenvalue strictly downward. At each critical radius, the threshold mode decays like $|r|^{-m}$ (a non-$L^2$ zero-energy resonance at $m = 1$ and an $L^2$ eigenfunction for $m \ge 2$). Because the flat limit holds exactly $1$ trapped mode for sine-Gordon and $2$ for $\phi^4$, each nonzero angular sector $m \ge 1$ witnesses an exact finite sequence of births strictly ordered by $m$: one even birth for sine-Gordon, and two ordered births (even then odd) for $\phi^4$, with the bound-state count increasing strictly only above each onset radius.

# Verification in Lean 4, C99, and Python {#sec.verify}

Five core algebraic and analytical lemmas behind the comparison, geometric potential drop, Birman-Schwinger kernel gain, and a threshold-crossing criterion from which uniqueness follows are formalized in Lean 4 without `sorry` or custom axioms, checked by `leanchecker` and a compact `Challenge.lean` boundary. In parallel, a zero-libm IEEE-754 C99 interval certifier (`-O0 == -O2 == UBSan`, zero FMA, five paired control and sabotage tests) encloses finite grids of the geometric-drop, kernel-gain, and ceiling inequalities, while selected floating-point finite-difference Python diagnostic samples illustrate the pinning eigenvalues and critical birth radii.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Barry Simon, whose weak-binding criterion in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], together with Alice Waterhouse's radial kink analysis in *The $\phi^4$ kink on a wormhole spacetime* [Wat19], led us to the conformal calibration and angular-sector birth framework on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The complete proofs, Lean 4 formalization, C99 interval certifier details, and tables of selected floating-point diagnostics appear in the accompanying research paper *All-Radius Stability, Monotone Ground Pinning, and Exact Nonzero-Sector Birth Sequence for Centered Sine-Gordon and Quartic Kinks on a Catenoid Throat*.

# References {#sec.refs .unnumbered}

**[BDKK20]** P. Bizoń, M. Dunajski, M. Kahl, and M. Kowalczyk, *Sine-Gordon on a wormhole*, arXiv:2012.11141 (2020).

**[Bro73]** K. A. Bronnikov, *Scalar-tensor theory and scalar charge*, Acta Phys. Polon. B **4** (1973), 251-266.

**[Ell73]** H. G. Ellis, *Ether flow through a drainhole: A particle model in general relativity*, J. Math. Phys. **14** (1973), 104-118, doi:10.1063/1.1666161.

**[PT33]** G. Pöschl and E. Teller, *Bemerkungen zur Quantenmechanik des anharmonischen Oszillators*, Z. Phys. **83** (1933), 143-151.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Phys. **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.

**[Wat19]** A. Waterhouse, *The $\phi^4$ kink on a wormhole spacetime*, arXiv:1908.09650 (2019).
