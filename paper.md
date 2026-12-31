---
title: "All-Radius Stability, Monotone Ground Pinning, and Exact Nonzero-Sector Birth Sequence for Centered Sine-Gordon and Quartic Kinks on a Catenoid Throat"
author: "Michaël Perreault"
description: "All-radius linear stability, monotone radial ground pinning, universal conformal Birman-Schwinger calibration, and exact nonzero angular-sector bound-state birth counts for centered sine-Gordon and phi^4 kinks on a catenoid / Ellis wormhole surface."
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
header_title: "Wormhole kink stability and sector births"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We classify the linear stability and complete nonzero angular-sector counts and thresholds of discrete modes for centered static kinks on the two-dimensional catenoid / Ellis wormhole surface $ds^2 = dr^2 + (R^2 + r^2)\,d\theta^2$ ($R > 0$) for both sine-Gordon ($U(\phi) = 1 + \cos\phi$, $M^2 = 1$) and $\phi^4$ ($U(\phi) = \frac{1}{2}(1 - \phi^2)^2$, $M^2 = 4$). Using direct variational minimization and a physical-$r$ flux comparison at fixed geodesic distance $r$, we prove that the unique odd increasing kink $\phi_R(r)$ decreases strictly with $R$ on $(0, \infty)$, so its linearized potential well $D_R(r) = M^2 - U''(\phi_R(r))$ deepens strictly in $R$ toward the flat Pöschl-Teller limit $D_{\mathrm{flat}}(r)$. Across every Fourier angular sector $e^{im\theta}$ ($m \in \mathbb{Z}$), conformal Barta factorization and unitary conjugation prove strict positivity of the stability operator ($\inf\,\mathrm{spec}(L_m) > 0$), while the radial sector $m = 0$ possesses a unique ground pinning eigenvalue $0 < \omega_0^2(R) < \min(M^2, 1/R^2)$ that decreases strictly in $R$. In the conformal coordinate $z = \mathrm{asinh}(r/R)$, the Birman-Schwinger threshold $\mu_0(R) = -\inf\,\mathrm{spec}(-\partial_z^2 - (R^2 + r^2) D_R)$ climbs continuously and strictly from $0$ to $\infty$, and every nonzero sector $m \ge 1$ undergoes an exact sequence of bound-state births strictly ordered in $m$: exactly $1$ finite positive critical radius $R_{m,1}^{\mathrm{SG}}$ (even in $r$) for sine-Gordon, and exactly $2$ ordered radii $R_{m,1}^{\phi^4} < R_{m,2}^{\phi^4}$ (even then odd in $r$) for $\phi^4$. Five core algebraic and analytical lemmas are formalized in Lean 4 without `sorry` or custom axioms, paired with a zero-libm IEEE-754 C99 interval certifier (`-O0 == -O2 == UBSan`) on sample algebraic and kernel boxes and floating-point spectral diagnostics.

**Keywords.** catenoid, Ellis wormhole, sine-Gordon kink, $\phi^4$ kink, Birman-Schwinger principle, spectral stability, ground pinning, threshold resonances.

**MSC 2020.** 35B35, 35P15, 35Q51, 58J50, 81T20.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25840109](https://doi.org/10.5281/zenodo.25840109). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Topological kinks on curved backgrounds probe the interplay between spatial geometry, topological pinning, and internal vibrational spectra. On the flat line $\mathbb{R}$, translation invariance pins the zero mode $\phi_{\mathrm{flat}}'$ at the bottom of the linearized spectrum, and the reflectionless Pöschl-Teller wells [PT33] leave no internal vibrational modes below continuum threshold in sine-Gordon (aside from the translation zero mode $\phi_{\mathrm{flat}}'$ at $\omega^2 = 0$) and a single odd shape mode at $\omega^2 = 3$ in $\phi^4$. When the kink is centered at the neck of a two-dimensional catenoid or the equatorial slice of an Ellis drainhole wormhole [Ell73, Bro73],
$$ds^2 = dr^2 + a_R(r)^2 d\theta^2, \qquad a_R(r) := \sqrt{R^2 + r^2}, \qquad (r, \theta) \in \mathbb{R} \times S^1, \quad R > 0, \tag{1.1}$$
translation symmetry along $r$ is broken by the throat flare $b_R(r) := a_R'(r)/a_R(r) = r/(R^2 + r^2)$. The zero mode lifts into a strictly positive radial pinning oscillation, while each angular Fourier sector $e^{im\theta}$ ($m \in \mathbb{Z}$) experiences an effective centrifugal barrier $m^2/a_R(r)^2$ competing against the kink's attractive well $D_R(r) = M^2 - U''(\phi_R(r))$.

Previous analytical studies of kinks on wormhole spacetimes [Wat19, BDKK20] focused on the radial ($\ell = 0$) sector of $(3+1)$-dimensional spherical-throat geometries, where the radial drift is $2b_R(r)$ and the conjugated curvature potential differs structurally from the two-dimensional catenoid surface (1.1), so small-throat radial conclusions cannot be imported here. Curved-surface spin models [CAO13] treat geometry-dependent Heisenberg couplings rather than the flat-target scalar angular sector problem, and recent scalarization thresholds on the Ellis wormhole [GMF26] treat nonminimally coupled linear perturbations of a trivial vacuum. A literature and archive search conducted on 30 December 2026 across OpenAlex, Crossref, Zenodo, GitHub, Hexagon, the static Lean Zulip archive through 25 October 2026, and arXiv (with full proof-body inspection of [Wat19, BDKK20, CAO13]) found no prior proof establishing the joint fixed-$r$ profile monotonicity, monotone radial ground pinning, and complete nonzero-sector birth classification proved below.

We treat the two canonical scalar models with symmetric vacuum minima $\pm v$ and squared asymptotic mass $M^2 = U''(\pm v)$:

- **Centered Sine-Gordon (SG):** $U(\phi) = 1 + \cos\phi$, $v = \pi$, $M^2 = 1$, with flat kink $\phi_{\mathrm{flat}}(r) = 4\arctan(e^r) - \pi$ and $D_{\mathrm{flat}}(r) = 2\,\mathrm{sech}^2 r$.
- **Quartic $\phi^4$:** $U(\phi) = \frac{1}{2}(1 - \phi^2)^2$, $v = 1$, $M^2 = 4$, with flat kink $\phi_{\mathrm{flat}}(r) = \tanh r$ and $D_{\mathrm{flat}}(r) = 6\,\mathrm{sech}^2 r$.

On the surface (1.1), let $\phi_R$ be the unique strictly increasing odd kink joining $-v$ to $v$. Setting $z := \mathrm{asinh}(r/R)$, define for each $m \in \mathbb{Z}$ the self-adjoint linearized operator $L_m$ acting on $L^2(\mathbb{R}, a_R\,dr)$ and the conformal operator $K_R$ in $L^2(\mathbb{R}, dz)$ by
$$\begin{aligned}
L_m &:= -a_R^{-1}\partial_r(a_R\partial_r) + \frac{m^2}{a_R^2} + U''(\phi_R), \\
K_R &:= -\partial_z^2 - a_R^2 D_R, \qquad \mu_0(R) := -\inf\,\mathrm{spec}(K_R).
\end{aligned} \tag{1.2}$$
Counting eigenvalues strictly below $M^2$ once per complex Fourier sector $e^{im\theta}$ yields the main theorem of this paper.

```{=latex}
\begin{theorem}[Fixed-$r$ monotonicity, all-radius stability, and nonzero-sector birth sequence]\label{thm.main}
For every $R > 0$, both the centered sine-Gordon model ($M^2 = 1$) and the $\phi^4$ model ($M^2 = 4$) on the catenoid surface (1.1) admit a unique strictly increasing odd kink $\phi_R$ joining $-v$ to $v$, and the following hold:
\begin{enumerate}[label=(\arabic*)]
\item \textbf{Fixed-$r$ profile monotonicity and depth ordering.} At every fixed physical coordinate $r > 0$, $\phi_R(r)$ decreases strictly in $R$ and satisfies $\phi_{\mathrm{flat}}(r) < \phi_{R_2}(r) < \phi_{R_1}(r) < v$ whenever $0 < R_1 < R_2$. Consequently, the potential depth $D_R(r) = M^2 - U''(\phi_R(r))$ increases strictly with $R$ toward $D_{\mathrm{flat}}(r)$: $0 < D_{R_1}(r) < D_{R_2}(r) < D_{\mathrm{flat}}(r)$ for all $r > 0$.
\item \textbf{All-sector strict stability and monotone ground pinning.} Every Fourier sector $m \in \mathbb{Z}$ has strictly positive spectral bottom ($\inf\,\mathrm{spec}(L_m) > 0$). In the radial sector $m = 0$, the ground eigenvalue $\omega_0^2(R)$ exists for every $R > 0$, satisfies
\[0 < \omega_0^2(R) < \min\!\left(M^2,\, \frac{1}{R^2}\right),\]
and decreases strictly with $R$.
\item \textbf{Universal conformal calibration.} The conformal ground depth $\mu_0(R) = -\inf\,\mathrm{spec}(K_R)$ increases continuously and strictly from $0$ to $\infty$ as $R$ runs from $0$ to $\infty$. For every nonzero integer sector $m \ge 1$, the first critical birth radius is the unique solution of $\mu_0(R) = m^2$.
\item \textbf{Complete nonzero-sector birth sequence ($m \ge 1$).} For every integer $m \ge 1$, there exists \textbf{exactly $1$} finite positive critical birth radius $R_{m,1}^{\mathrm{SG}}$ for sine-Gordon (with an even threshold mode) and \textbf{exactly $2$} finite positive critical birth radii $R_{m,1}^{\phi^4} < R_{m,2}^{\phi^4}$ for $\phi^4$ (ordered even then odd in $r$). For any $R > 0$, the number of eigenvalues of $L_m$ strictly below $M^2$ equals $\#\{j : R_{m,j} < R\}$ (real angular multiplicity $2$ for $m > 0$). Each indexed radius $R_{m,j}$ increases strictly with $m$. At onset $R = R_{m,j}$, the threshold mode decays as $|r|^{-m}$: a non-$L^2$ zero-energy resonance at $m = 1$ and an $L^2(a_R\,dr)$ threshold eigenfunction for $m \ge 2$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
certificate: results/c99_cert_out.txt
-->

Note that Theorem 1.1 makes no assertion regarding the total count of excited radial ($m = 0$) eigenvalues below $M^2$. Figure 1 illustrates both the fixed-$r$ potential depth ordering in panel (a) and the radial ground pinning eigenvalue $\omega_0^2(R)$ remaining strictly inside $(0, \min(M^2, 1/R^2))$ across $R > 0$ in panel (b).

![Profile potential depth ordering and radial ground pinning across throat radius $R$. Panel (a) shows the $\phi^4$ potential depth $D_R(r) = 6(1 - \phi_R(r)^2)$ at fixed physical coordinate $r$ for $R = 0.25$ (solid blue), $R = 0.7$ (dash-dotted teal), and $R = 2.0$ (dashed amber), climbing monotonically toward the flat Pöschl-Teller well $D_{\mathrm{flat}}(r) = 6\,\mathrm{sech}^2 r$ (dotted black). Panel (b) plots the radial ($m=0$) ground pinning eigenvalue $\omega_0^2(R)$ for $\phi^4$ ($M^2 = 4$, red circles) and sine-Gordon ($M^2 = 1$, blue squares), confirming $0 < \omega_0^2(R) < \min(M^2, 1/R^2)$ (dashed ceiling) and strict monotone decrease in $R$.](figures/fig1_profile_pinning.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots potential depth D_R(r) against physical geodesic coordinate r from 0 to 4 for phi^4 at R = 0.25, 0.7, and 2.0 alongside D_flat(r) = 6 sech^2(r), showing each curve strictly nested below the next and approaching D_flat from below. Panel (b) plots the radial m = 0 ground eigenvalue omega_0^2(R) against throat radius R from 0.15 to 2.5 for both phi^4 (descending from 3.00 to 0.14) and sine-Gordon (descending from 0.996 to 0.123) strictly inside the translucent green pinning band beneath the dashed ceiling min(M^2, 1/R^2).
-->

The rest of the paper is organized as follows. Section 2 constructs the centered kink $\phi_R$ variationally and proves the fixed-$r$ comparison and asymptotic limits (Theorem 1.1(1)). Section 3 establishes all-sector positivity, radial ground pinning, and the strict monotonicity of $\mu_0(R)$ (Theorem 1.1(2)-(3)). Section 4 proves the nonzero-sector geometric drop, threshold cutoff monotonicity, and exact birth classification (Theorem 1.1(4)). Section 5 summarizes the Lean 4 formalization, zero-libm C99 interval certification, and high-precision numerical verifications.

# Kink Existence, Uniqueness, and Fixed-$r$ Radius Comparison {#sec.kink}

## Variational Construction and Tail Decay {#sec.kink.exist}

Consider the half-line energy functional
$$E_R[\phi] := \int_0^\infty a_R(r)\left(\frac{1}{2}\phi'(r)^2 + U(\phi(r))\right) dr \tag{2.1}$$
on the admissible class $\mathcal{A} := \{\phi \in H^1_{\mathrm{loc}}([0,\infty)) : \phi(0) = 0,\; \lim_{r \to \infty}\phi(r) = v,\; E_R[\phi] < \infty\}$. Testing $\mathcal{A}$ with the flat kink $\phi_{\mathrm{flat}}$ shows that $\inf_{\mathcal{A}} E_R < \infty$, since $a_R(r) \le R + r$ and $U(\phi_{\mathrm{flat}}(r)) + \frac{1}{2}\phi_{\mathrm{flat}}'(r)^2$ decays exponentially as $O(e^{-2Mr})$.

```{=latex}
\begin{lemma}[Existence, strict monotonicity, and exponential decay of $\phi_R$]\label{lem.kink_exist}
For every $R > 0$, $E_R$ attains its infimum on $\mathcal{A}$ at a smooth solution $\phi_R$ of
\[(a_R \phi_R')' = a_R U'(\phi_R) \quad \text{on } (0, \infty), \qquad \phi_R(0) = 0, \qquad \lim_{r \to \infty} \phi_R(r) = v. \tag{2.2}\]
Moreover, $0 < \phi_R(r) < v$ for all $r > 0$, $\phi_R'(r) > 0$ for all $r \ge 0$, the odd reflection $\phi_R(-r) := -\phi_R(r)$ solves (2.2) globally on $\mathbb{R}$, and $v - \phi_R(r) = O(e^{-\alpha r})$ as $r \to \infty$ for every $0 < \alpha < M$.
\end{lemma}
```

<!-- statement
id: lem-kink-exist
label: PROVED
-->

```{=latex}
\begin{proof}
Because $U$ is even and satisfies $U(t) \ge 0 = U(v)$ with $U(t) > 0$ on $[0, v)$, replacing any $\phi \in \mathcal{A}$ by $\tilde{\phi}(r) := \min(|\phi(r)|, v)$ preserves $\phi(0) = 0$ and the asymptotic limit $v$ while never increasing $E_R$. Taking a minimizing sequence $\{\phi_n\} \subset \mathcal{A}$ normalized so $0 \le \phi_n \le v$, the bound $\frac{R}{2}\int_0^\infty (\phi_n')^2 dr \le E_R[\phi_n]$ gives uniform $H^1_{\mathrm{loc}}$ boundedness, so along a diagonal subsequence $\phi_n \rightharpoonup \phi_R$ weakly in $H^1_{\mathrm{loc}}([0,\infty))$ and uniformly on compact intervals. Fatou's lemma and weak lower semicontinuity give $E_R[\phi_R] \le \liminf E_R[\phi_n]$, with $\phi_R(0) = 0$ and $0 \le \phi_R \le v$. Since $\int_0^\infty a_R U(\phi_R)\,dr < \infty$ and $\phi_R$ is uniformly continuous on $[0, \infty)$ (from $\phi_R' \in L^2$), necessarily $U(\phi_R(r)) \to 0$ as $r \to \infty$. Because $E_R[\phi_R] < \infty$ and $U(0) > 0$, $\phi_R$ cannot stay near $0$ for large $r$; by continuity and the uniqueness of the vacuum $v$ on $[0, v]$, $\lim_{r \to \infty} \phi_R(r) = v$.

The Euler-Lagrange equation $(a_R \phi_R')' = a_R U'(\phi_R)$ holds weakly and hence smoothly by bootstrap. Since $U'(\phi) < 0$ on $(0, v)$ and $U'(0) = U'(v) = 0$, ODE uniqueness prevents $\phi_R$ from touching $0$ or $v$ at any interior point $r > 0$ unless $\phi_R \equiv 0$ or $\phi_R \equiv v$ (both excluded by boundary conditions). Thus $0 < \phi_R(r) < v$ for all $r > 0$. Integrating $(a_R \phi_R')' = a_R U'(\phi_R) < 0$ shows the flux $a_R(r)\phi_R'(r)$ is strictly decreasing on $(0, \infty)$; if $a_R(r_0)\phi_R'(r_0) \le 0$ at some $r_0 \ge 0$, then $\phi_R'(r) < 0$ for all $r > r_0$, contradicting $\lim_{r \to \infty}\phi_R(r) = v > \phi_R(r_0)$. Hence $\phi_R'(r) > 0$ for all $r \ge 0$. Since $a_R$ and $U$ are even, reflecting oddly across $r = 0$ produces a $C^\infty(\mathbb{R})$ global odd kink. Finally, $w := v - \phi_R > 0$ obeys $w'' + b_R w' = c(r) w$ where $c(r) = U'(\phi_R)/( \phi_R - v ) \to U''(v) = M^2$ as $r \to \infty$. For any $0 < \alpha < M$, choosing $r_0$ large enough that $c(r) > \alpha^2$ for $r \ge r_0$ makes $\bar{w}(r) := w(r_0)e^{-\alpha(r - r_0)}$ a supersolution ($\bar{w}'' + b_R\bar{w}' - c\bar{w} = (\alpha^2 - \alpha b_R - c)\bar{w} < 0$ once $b_R > 0$), so $w(r) \le w(r_0)e^{-\alpha(r - r_0)}$ by the maximum principle.
\end{proof}
```

## Fixed-$r$ Flux Comparison and Uniqueness {#sec.kink.compare}

The key comparison operates at the **same physical geodesic distance $r$**, rather than at fixed conformal coordinate $z$. Define the restoring force $F(t) := -U'(t)$. On $(0, v)$, $F(t) = \sin t$ (for SG) or $F(t) = 2t(1 - t^2)$ (for $\phi^4$), so $F(t) > 0$ and the ratio $t \mapsto F(t)/t$ is strictly decreasing on $(0, v)$.

```{=latex}
\begin{lemma}[Flux comparison, uniqueness, and strict radius ordering]\label{lem.flux_compare}
Let $0 < R_1 < R_2$ and let $u := \phi_{R_1}$, $w := \phi_{R_2}$ be positive increasing solutions of (2.2) at radii $R_1$ and $R_2$ evaluated at the same physical coordinate $r > 0$. Then $w(r) < u(r)$ for all $r > 0$. Furthermore, for each fixed $R > 0$ the positive increasing solution $\phi_R$ is unique, and
\[\phi_{\mathrm{flat}}(r) < \phi_{R_2}(r) < \phi_{R_1}(r) < v, \qquad 0 < D_{R_1}(r) < D_{R_2}(r) < D_{\mathrm{flat}}(r) \qquad \forall r > 0.\]
\end{lemma}
```

<!-- statement
id: lem-flux-compare
label: PROVED
-->

```{=latex}
\begin{proof}
Define the cross-flux $\mathcal{F}(r) := a_1(r)\bigl(u(r)w'(r) - w(r)u'(r)\bigr)$ and the ratio $\rho(r) := w(r)/u(r)$ on $(0, \infty)$. Differentiating $\mathcal{F}$ using $(a_1 u')' = -a_1 F(u)$ and $w'' = -b_2 w' - F(w)$ (with $b_j = a_j'/a_j$) yields
\[\mathcal{F}'(r) = a_1(r)\Bigl[w(r)F(u(r)) - u(r)F(w(r)) + \bigl(b_1(r) - b_2(r)\bigr)u(r)w'(r)\Bigr]. \tag{2.3}\]
Whenever $0 < u(r) < w(r) < v$, we have $F(w)/w < F(u)/u$, $b_1(r) - b_2(r) = r\bigl((R_1^2 + r^2)^{-1} - (R_2^2 + r^2)^{-1}\bigr) > 0$, and $w'(r) > 0$, so Lean lemma \texttt{WormholeKink.flux\_pos} gives $\mathcal{F}'(r) > 0$. Meanwhile, on any interval where $u > 0$, $\rho'(r) = \mathcal{F}(r) / (a_1(r)u(r)^2)$, so $\mathcal{F}(r) > 0$ forces $\rho'(r) > 0$.

Suppose for contradiction that $w(r_*) > u(r_*)$ at some $r_* > 0$, and let $(a, b) \subseteq (0, \infty)$ be the maximal connected component of $\{r > 0 : w(r) > u(r)\}$ containing $r_*$. At the left endpoint $a \ge 0$, either $a > 0$, in which case $w(a) = u(a) > 0$ and $w'(a) \ge u'(a)$ yield $\mathcal{F}(a) = a_1(a)u(a)(w'(a) - u'(a)) \ge 0$, or $a = 0$, in which case $u(0) = w(0) = 0$ yields $\mathcal{F}(0) = 0$ and $\rho(0^+) = w'(0)/u'(0) \ge 1$. In either case, fixing $x \in (a, \min(r_*, b))$ gives $\mathcal{F}(x) > \mathcal{F}(a) \ge 0$ by integrating $\mathcal{F}' > 0$ on $(a, x)$. For every $y \in (x, b)$, $\mathcal{F}(y) > \mathcal{F}(x) > 0$ implies $\rho(y) \ge \rho(x) > 1$. This contradicts $b < \infty$ (where continuity forces $\rho(b) = 1$) and also contradicts $b = \infty$ (since $\lim_{r \to \infty} u(r) = \lim_{r \to \infty} w(r) = v$ forces $\lim_{r \to \infty}\rho(r) = 1 < \rho(x)$), which is the formal contradiction encapsulated in Lean lemma \texttt{WormholeKink.no\_ratio\_excursion}. Thus $w(r) \le u(r)$ for all $r > 0$.

Setting $R_1 = R_2 = R$ (so $b_1 - b_2 \equiv 0$) and interchanging $u$ and $w$ gives $w \le u$ and $u \le w$, proving uniqueness of $\phi_R$. Returning to $R_1 < R_2$, if $w(r_0) = u(r_0)$ at some $r_0 > 0$, then $w - u \le 0$ attains a local maximum $0$ at $r_0$, forcing $w'(r_0) = u'(r_0)$ and $(w - u)''(r_0) \le 0$; however, (2.2) gives $(w - u)''(r_0) = (b_1(r_0) - b_2(r_0))u'(r_0) > 0$, a contradiction. Therefore $w(r) < u(r)$ strictly for all $r > 0$. Repeating the exact argument with $b_2 \equiv 0$ compares $\phi_R$ against $\phi_{\mathrm{flat}}$, yielding $\phi_{\mathrm{flat}}(r) < \phi_R(r)$ for all $r > 0$. Because $D_R = 1 + \cos\phi_R$ (SG) or $6(1 - \phi_R^2)$ ($\phi^4$) is strictly decreasing in $\phi_R \in (0, v)$, it follows immediately that $0 < D_{R_1}(r) < D_{R_2}(r) < D_{\mathrm{flat}}(r)$ for all $r > 0$.
\end{proof}
```

## Asymptotic Regimes as $R \to 0^+$ and $R \to \infty$ {#sec.kink.limits}

The extreme-radius behavior of $\phi_R$ and $D_R$ controls both the small-throat absence of nonzero-sector modes and the large-throat Pöschl-Teller limit.

```{=latex}
\begin{lemma}[Continuity and extreme-radius limits of $\phi_R$ and $D_R$]\label{lem.kink_limits}
The map $R \mapsto \phi_R$ is continuous in $C^2_{\mathrm{loc}}(\mathbb{R})$, and $R \mapsto D_R$ is continuous in $L^\infty(\mathbb{R})$ and $L^1(\mathbb{R})$. Moreover:
\begin{enumerate}[label=(\arabic*)]
\item As $R \to \infty$, $\phi_R \to \phi_{\mathrm{flat}}$ locally uniformly and $D_R \to D_{\mathrm{flat}}$ in $L^\infty(\mathbb{R}) \cap L^1(\mathbb{R})$.
\item As $R \to 0^+$, $\phi_R(r) \to v$ and $D_R(r) \to 0$ pointwise for every $r > 0$, and $\sup_{r \in \mathbb{R}} a_R(r)^2 D_R(r) \to 0$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-kink-limits
label: PROVED
-->

```{=latex}
\begin{proof}
Because $0 < \phi_{\mathrm{flat}}(r) < \phi_R(r) < v$ on $(0,\infty)$, the mean value theorem gives some $r_* \in (0, 1)$ with $\phi_R'(r_*) = \phi_R(1) \le v$. On any compact $R$-range $[R_-, R_+] \subset (0,\infty)$, integrating $(a_R \phi_R')' = a_R U'(\phi_R)$ from $r_*$ (with $a_R(r)/a_R(r_*)$ and $|U'(\phi_R)|$ uniformly bounded on compact intervals $[0, L]$) yields uniform bounds on $\phi_R'$ and $\phi_R''$ on $[0, L]$, while $v - \phi_R(r) \le v - \phi_{\mathrm{flat}}(r) = O(e^{-Mr})$ supplies a uniform exponential tail barrier. By Arzelà-Ascoli and uniqueness of $\phi_R$ (Lemma 2.2), any sequence $R_n \to R_* \in (0, \infty)$ satisfies $\phi_{R_n} \to \phi_{R_*}$ in $C^2_{\mathrm{loc}}(\mathbb{R})$, and the uniform flat tail yields $D_{R_n} \to D_{R_*}$ in $L^\infty(\mathbb{R}) \cap L^1(\mathbb{R})$. Similarly, as $R \to \infty$, $b_R(r) \to 0$ locally uniformly while the flat lower barrier forces the asymptotic limit $v$, giving $\phi_R \to \phi_{\mathrm{flat}}$ locally uniformly and $D_R \to D_{\mathrm{flat}}$ in $L^\infty \cap L^1$.

For (2), take any sequence $R_n \to 0^+$. The same MVT and flux-integration estimate on any compact $[r_0, L] \subset (0, \infty)$ bounds $\phi_{R_n}'$ and $\phi_{R_n}''$ uniformly away from $0$. By monotonicity (Lemma 2.2), the pointwise limit $\phi_0(r) := \lim_{n\to\infty}\phi_{R_n}(r) \in [\phi_{\mathrm{flat}}(r), v]$ exists on $(0,\infty)$ and solves $(r\phi_0')' = -r F(\phi_0)$ off $r = 0$. The limiting flux $r\phi_0'(r)$ is nonnegative and decreasing on $(0, \infty)$. If $r_0 \phi_0'(r_0) = \delta > 0$ at some $r_0 > 0$, then $\phi_0'(r) \ge \delta/r$ on $(0, r_0)$ forces $\phi_0(r) \to -\infty$ logarithmically as $r \to 0^+$, contradicting $\phi_0 \ge 0$. Hence $\phi_0' \equiv 0$, so $\phi_0$ is constant on $(0,\infty)$; the lower barrier $\phi_0(r) \ge \phi_{\mathrm{flat}}(r) \to v$ forces $\phi_0(r) \equiv v$ for all $r > 0$, and hence $D_R(r) \to 0$ for every $r > 0$.

To prove $\sup_{r \in \mathbb{R}} a_R(r)^2 D_R(r) \to 0$ as $R \to 0^+$, set $B := D_{\mathrm{flat}}(0) = \sup_{R > 0,\, r \in \mathbb{R}} D_R(r)$ ($B = 2$ for SG and $B = 6$ for $\phi^4$) and split $\mathbb{R}$ into three regions given $\varepsilon > 0$. First, on $|r| \le r_1 := \sqrt{\varepsilon/(2B)}$ we have $a_R(r)^2 D_R(r) \le (R^2 + r_1^2) B < \varepsilon$ whenever $R < r_1$. Second, since $a_R(r)^2 D_R(r) \le (R^2 + r^2) D_{\mathrm{flat}}(r) \to 0$ as $|r| \to \infty$, fix $r_2 > 1$ independent of small $R \le 1$ so that $a_R(r)^2 D_R(r) < \varepsilon$ for all $|r| \ge r_2$. Finally, on the fixed compact annulus $[r_1, r_2]$, $D_R \to 0$ uniformly by Dini's theorem (monotone pointwise convergence of continuous functions on a compact set), so $\sup_{r \in [r_1, r_2]} a_R(r)^2 D_R(r) < \varepsilon$ for all sufficiently small $R$.
\end{proof}
```

# All-Sector Stability, Ground Pinning, and Conformal Calibration {#sec.stability}

## Conformal Barta Positivity and Essential Spectrum {#sec.stability.barta}

Separation of variables $u(r, \theta) = \sum_{m \in \mathbb{Z}} \eta_m(r) e^{im\theta}$ decomposes the linearized operator $-\Delta_{g_R} + U''(\phi_R)$ on $L^2(\Sigma_R, d\mathrm{vol}_{g_R})$ orthogonally into the radial operators $L_m$ in (1.2) on $L^2(\mathbb{R}, a_R\,dr)$. Under the unitary conjugation $\psi(r) := a_R(r)^{1/2}\eta(r)$ from $L^2(\mathbb{R}, a_R\,dr)$ to $L^2(\mathbb{R}, dr)$, a direct calculation (verified symbolically with zero residual in `code/verify_wormhole_kink.py`) transforms $L_m$ into the one-dimensional Schrödinger operator
$$\tilde{L}_m := -\partial_r^2 + C_m(R^2, r^2) + U''(\phi_R), \qquad C_m(s, t) := \frac{m^2}{s + t} + \frac{2s - t}{4(s + t)^2}. \tag{3.1}$$
Because $C_m(R^2, r^2) \to 0$ and $U''(\phi_R(r)) \to M^2$ as $|r| \to \infty$, Weyl's essential-spectrum theorem [RS78] yields $\mathrm{spec}_{\mathrm{ess}}(L_m) = \mathrm{spec}_{\mathrm{ess}}(\tilde{L}_m) = [M^2, \infty)$ for every $m \in \mathbb{Z}$ and every $R > 0$.

```{=latex}
\begin{lemma}[Strict positivity of $L_m$ across all angular sectors]\label{lem.positivity}
For every $R > 0$ and every $m \in \mathbb{Z}$, $\inf\,\mathrm{spec}(L_m) > 0$.
\end{lemma}
```

<!-- statement
id: lem-positivity
label: PROVED
-->

```{=latex}
\begin{proof}
In the conformal coordinate $z = \mathrm{asinh}(r/R)$ (so $a_R = R\cosh z$ and $dz = dr/a_R$), the quadratic form of $L_m$ on $\eta \in C_c^\infty(\mathbb{R})$ equals
\[q_m[\eta] = \int_{\mathbb{R}} \Bigl(|\eta_z|^2 + \bigl(a_R^2 U''(\phi_R) + m^2\bigr)|\eta|^2\Bigr)\,dz.\]
Let $f(z) := \partial_z \phi_R(r(z)) = a_R(r(z))\phi_R'(r(z)) > 0$. Differentiating the conformal kink equation $\phi_{zz} = a_R^2 U'(\phi_R)$ with respect to $z$ gives
\[H_0 f := -\partial_z^2 f + a_R^2 U''(\phi_R) f = -(a_R^2)_z U'(\phi_R) = -2 R^2 \sinh(z)\cosh(z)\,U'(\phi_R(r(z))). \tag{3.2}\]
Because $\phi_R$ is odd and $0 < \phi_R(r) < v$ for $r > 0$, we have $\sinh(z) > 0$ and $U'(\phi_R) < 0$ for $z > 0$, while $\sinh(z) < 0$ and $U'(\phi_R) > 0$ for $z < 0$. Hence $H_0 f > 0$ everywhere on $\mathbb{R}\setminus\{0\}$. Integrating by parts on $C_c^\infty(\mathbb{R})$ via $\eta = f(\eta/f)$ yields the exact ground-state factorization
\[q_m[\eta] = \int_{\mathbb{R}} \left[ f^2 \left|\left(\frac{\eta}{f}\right)_z\right|^2 + \left(\frac{H_0 f}{f} + m^2\right)|\eta|^2 \right] dz > 0 \qquad (\eta \not\equiv 0). \tag{3.3}\]
By density of $C_c^\infty(\mathbb{R})$ in the form domain $H^1(a_R\,dr)$ and weak lower semicontinuity, $L_m \ge 0$ and zero cannot be an eigenvalue of $L_m$ (any eigenfunction $\eta_0 \in H^1(a_R\,dr)$ with $L_m\eta_0 = 0$ would satisfy $q_m[\eta_0] = 0$, forcing $\eta_0/f$ constant on $\mathbb{R}$ and $(H_0 f/f)\eta_0^2 \equiv 0$, hence $\eta_0 \equiv 0$). Since $\mathrm{spec}_{\mathrm{ess}}(L_m) = [M^2, \infty)$ with $M^2 > 0$, zero lies strictly below the essential spectrum and outside the point spectrum, so $\inf\,\mathrm{spec}(L_m) > 0$.
\end{proof}
```

## Radial Ground Pinning in Sector $m = 0$ {#sec.stability.pinning}

In the radial sector $m = 0$, the conformal operator $K_R = -\partial_z^2 - a_R^2 D_R$ in $L^2(\mathbb{R}, dz)$ always supports a bound state below $0$, which pulls the radial ground state $\omega_0^2(R)$ strictly below $\min(M^2, 1/R^2)$ and forces it to decrease strictly in $R$.

```{=latex}
\begin{lemma}[Existence, ceiling, and strict monotonicity of $\omega_0^2(R)$]\label{lem.pinning}
For every $R > 0$, the radial operator $L_0$ has a ground eigenvalue $\omega_0^2(R) := \inf\,\mathrm{spec}(L_0)$ satisfying
\[0 < \omega_0^2(R) < \min\!\left(M^2,\, \frac{1}{R^2}\right), \tag{3.4}\]
and $R \mapsto \omega_0^2(R)$ is strictly decreasing on $(0, \infty)$.
\end{lemma}
```

<!-- statement
id: lem-pinning
label: PROVED
certificate: results/c99_cert_out.txt
-->

```{=latex}
\begin{proof}
Fix $R > 0$. Since $a_R(r)^2 D_R(r) > 0$ is continuous and integrable in $dz = dr/a_R$ (as $D_R$ decays exponentially in $r$), Simon's weak-binding plateau trial $\chi_L(z) = 1$ for $|z| \le L_0$ with linear ramps of length $L_1 \to \infty$ gives $\int |\chi_L'(z)|^2 dz = 2/L_1 \to 0$ while $\int a_R^2 D_R \chi_L^2 dz \to \int a_R^2 D_R dz > 0$ [Sim76]. Approximating $\chi_L$ in $C_c^\infty(\mathbb{R})$ and pulling back to $r$ shows $\inf\,\mathrm{spec}(L_0 - M^2) < 0$. Because $\mathrm{spec}_{\mathrm{ess}}(L_0) = [M^2, \infty)$, min-max guarantees a discrete ground eigenvalue $\omega_0^2(R) < M^2$, while Lemma 3.1 gives $\omega_0^2(R) > 0$.

To prove $\omega_0^2(R) < 1/R^2$, differentiate $(a_R \phi_R')' = a_R U'(\phi_R)$ with respect to $r$ to obtain
\[L_0 \phi_R' = b_R'(r)\,\phi_R', \qquad b_R'(r) = \frac{R^2 - r^2}{(R^2 + r^2)^2}. \tag{3.5}\]
Direct algebra (verified symbolically and across interval boxes in \texttt{code/wormhole\_kink\_cert.c}) gives $b_R'(r) - 1/R^2 = -r^2(3R^2 + r^2)/(R^2(R^2 + r^2)^2) < 0$ for all $r \neq 0$. Since $\phi_R' \in H^1(a_R\,dr)$ is strictly positive, testing $L_0$ against $\phi_R'$ yields $\omega_0^2(R) \le \langle \phi_R', L_0 \phi_R'\rangle / \|\phi_R'\|^2 < 1/R^2$.

Finally, let $0 < R_1 < R_2$ and let $g \in H^1(a_1\,dr)$ be the positive even ground-state eigenfunction of $L_0^{(R_1)}$ with eigenvalue $\omega_0^2(R_1)$. On $(0, \infty)$, the radial flux obeys $(a_1 g')' = a_1 (U''(\phi_1) - \omega_0^2(R_1)) g$. Because $U''(\phi_1(r))$ increases strictly on $(0, \infty)$ (from $U''(0) < 0$ to $M^2 > \omega_0^2(R_1)$) and $g > 0$, the right-hand side changes sign exactly once from negative to positive on $(0, \infty)$. Since $a_1(0)g'(0) = 0$ and $a_1(r)g'(r) \to 0$ as $r \to \infty$ (exponential decay of $g$ below essential spectrum), the flux $a_1 g'$ must decrease from $0$ to a negative minimum and then increase toward $0$; hence $g'(r) < 0$ for all $r > 0$ (and by even symmetry, $g'(r) > 0$ for all $r < 0$). Because $a_1(r)$ and $a_2(r)$ are mutually bounded on $\mathbb{R}$, $g \in H^1(a_2\,dr)$ is an admissible test function for $L_0^{(R_2)}$. Subtracting $-g'' - b_1 g' + U''(\phi_1)g = \omega_0^2(R_1)g$ from $L_0^{(R_2)} g - \omega_0^2(R_1)g$ gives
\[\bigl(L_0^{(R_2)} - \omega_0^2(R_1)\bigr) g = (b_1 - b_2) g' - (D_2 - D_1) g. \tag{3.6}\]
For all $r \neq 0$, $(b_1(r) - b_2(r)) g'(r) < 0$ (since $b_1 - b_2$ and $g'$ have opposite signs on both $r > 0$ and $r < 0$) and $-(D_2(r) - D_1(r)) g(r) < 0$ (by Lemma 2.2). Taking the $L^2(a_2\,dr)$ inner product with $g > 0$ proves $\omega_0^2(R_2) \le \langle g, L_0^{(R_2)} g\rangle_{L^2(a_2 dr)} / \|g\|_{L^2(a_2 dr)}^2 < \omega_0^2(R_1)$.
\end{proof}
```

## Universal Conformal Calibration $\mu_0(R)$ {#sec.stability.birman}

For any $\kappa > 0$, the Birman-Schwinger operator of $K_R + \kappa^2 = -\partial_z^2 + \kappa^2 - a_R^2 D_R$ in $L^2(\mathbb{R}, dz)$ is $T_R(\kappa) := (a_R^2 D_R)^{1/2} (-\partial_z^2 + \kappa^2)^{-1} (a_R^2 D_R)^{1/2}$. Under the unitary pullback $(U\eta)(r) := a_R(r)^{-1/2}\eta(z_R(r))$ from $L^2(\mathbb{R}, dz)$ to $L^2(\mathbb{R}, dr)$, $T_R(\kappa)$ becomes the compact self-adjoint integral operator $\mathcal{K}_R(\kappa) := U T_R(\kappa) U^*$ on $L^2(\mathbb{R}, dr)$ with symmetric positive kernel
$$\mathcal{K}_R(\kappa)(r, q) = \sqrt{a_R(r) D_R(r) \cdot a_R(q) D_R(q)}\,\frac{e^{-\kappa |z_R(r) - z_R(q)|}}{2\kappa}. \tag{3.7}$$

```{=latex}
\begin{lemma}[Strict monotonicity and range of $\mu_0(R)$]\label{lem.mu0}
The conformal ground depth $\mu_0(R) = -\inf\,\mathrm{spec}(K_R)$ is continuous and strictly increasing on $(0, \infty)$, satisfies $\lim_{R \to 0^+}\mu_0(R) = 0$ and $\lim_{R \to \infty}\mu_0(R) = \infty$, and for each integer $m \ge 1$ the first birth radius in sector $m$ is the unique solution of $\mu_0(R) = m^2$.
\end{lemma}
```

<!-- statement
id: lem-mu0
label: PROVED
certificate: results/c99_cert_out.txt
-->

```{=latex}
\begin{proof}
Fix $\kappa > 0$. By Lemma 2.2, for $0 < R_1 < R_2$ the weight $a_R(r) D_R(r)$ increases strictly with $R$ for every $r \in \mathbb{R}$, while the conformal separation $|z_R(r) - z_R(q)| = \left|\int_q^r (R^2 + \tau^2)^{-1/2}\,d\tau\right|$ decreases strictly for every $r \neq q$. By Lean lemma \texttt{WormholeKink.kernel\_gain}, $\mathcal{K}_{R_1}(\kappa)(r, q) < \mathcal{K}_{R_2}(\kappa)(r, q)$ strictly for all $r, q \in \mathbb{R}$. Because the integral kernel of $\mathcal{K}_{R_1}(\kappa)$ is continuous, strictly positive, and Hilbert-Schmidt, its largest eigenvalue $\lambda_1(R_1, \kappa)$ has a strictly positive eigenfunction $\psi_1 > 0$. Testing $\mathcal{K}_{R_2}(\kappa)$ against $\psi_1$ yields $\lambda_1(R_1, \kappa) < \lambda_1(R_2, \kappa)$ strictly. Continuity of $R \mapsto \mathcal{K}_R(\kappa)$ in Hilbert-Schmidt norm follows from Lemma 2.3 and dominated convergence (using $D_R \le D_{\mathrm{flat}}$).

For fixed $R > 0$, $\kappa \mapsto \lambda_1(R, \kappa)$ is continuous, strictly decreasing on $(0, \infty)$, diverges as $\kappa \to 0^+$, and tends to $0$ as $\kappa \to \infty$ (since $\|\mathcal{K}_R(\kappa)\|_{\mathrm{HS}} \le \frac{1}{2\kappa}\int_{\mathbb{R}} a_R D_R\,dr \to 0$), so $\lambda_1(R, \kappa) = 1$ defines $\kappa = \sqrt{\mu_0(R)} > 0$ uniquely and continuously, strictly increasing with $R$. As $R \to 0^+$, the trace bound $\lambda_1(R, \kappa) \le \operatorname{Tr}\mathcal{K}_R(\kappa) = \frac{1}{2\kappa}\int_{\mathbb{R}} a_R(r) D_R(r)\,dr \to 0$ (by dominated convergence using Lemma 2.3(2) and $a_R D_R \le (1 + |r|) D_{\mathrm{flat}}$ for $R \le 1$) forces $\mu_0(R) \to 0^+$. Conversely, testing $K_R$ against a fixed smooth compactly supported bump $\chi \in C_c^\infty(\mathbb{R})$ with $\chi(0) \neq 0$ gives $\int_{\mathbb{R}} a_R^2 D_R \chi(z)^2\,dz = \int_{\mathbb{R}} a_R(r) D_R(r) \chi(\mathrm{asinh}(r/R))^2\,dr$, so dominated convergence yields $\lim_{R\to\infty} R^{-1}\int a_R^2 D_R \chi^2 dz = \chi(0)^2\int_{\mathbb{R}} D_{\mathrm{flat}}(r)\,dr > 0$. Since $\int |\chi'(z)|^2 dz$ is $O(1)$ independent of $R$, the Rayleigh quotient diverges linearly with $R$ and $\mu_0(R) \to \infty$ as $R \to \infty$. By the $C_c^\infty$ change of variables $z = \mathrm{asinh}(r/R)$, $\inf\,\mathrm{spec}(L_m - M^2) < 0$ if and only if $\inf\,\mathrm{spec}(K_R + m^2) < 0$, i.e., $\mu_0(R) > m^2$. Thus $\mu_0(R) = m^2$ has a unique solution $R_{m,1} > 0$, marking the first bound-state birth in sector $m$.
\end{proof}
```

# Complete Nonzero-Sector Birth Sequence ($m \ge 1$) {#sec.births}

While the entrywise positivity of $\mathcal{K}_R(\kappa)$ establishes strict monotonicity of the ground eigenvalue $\lambda_1(R, \kappa)$ (and hence $\mu_0(R)$), entrywise kernel domination alone cannot order excited eigenvalues $\lambda_j(R, \kappa)$ ($j \ge 2$). Instead, we combine the geometric monotonicity of the conjugated potential $C_m$ in physical $r$ with compact-cutoff monotonicity at conformal threshold crossings.

## Geometric Potential Drop and Flat Pöschl-Teller Brackets {#sec.births.geom}

Recall from (3.1) that the conjugated threshold potential for $L_m - M^2$ in $L^2(\mathbb{R}, dr)$ is $W_{R, m}(r) := C_m(R^2, r^2) - D_R(r)$.

```{=latex}
\begin{lemma}[Geometric potential drop and extremal bounds for $m \ge 1$]\label{lem.geom_drop}
For every integer $m \ge 1$, every $0 < R_1 < R_2$, and every $r \in \mathbb{R}$,
\[\frac{3}{4(R_2^2 + r^2)} \le C_m(R_2^2, r^2) < C_m(R_1^2, r^2), \tag{4.1}\]
and consequently $W_{R_2, m}(r) < W_{R_1, m}(r)$ strictly everywhere on $\mathbb{R}$. Moreover:
\begin{enumerate}[label=(\arabic*)]
\item For sufficiently small $R > 0$, $W_{R,m}(r) > 0$ everywhere on $\mathbb{R}$, so $L_m$ has $0$ eigenvalues below $M^2$.
\item For all $R > 0$, $W_{R,m}(r) > -D_{\mathrm{flat}}(r)$ for all $r > 0$ (with $W_{R,m}(0) = C_m(R^2, 0) - D_{\mathrm{flat}}(0) > -D_{\mathrm{flat}}(0)$), and $W_{R,m} \to -D_{\mathrm{flat}}$ uniformly on $\mathbb{R}$ as $R \to \infty$. Consequently, the bound-state count below $M^2$ in sector $m \ge 1$ is at most $1$ for sine-Gordon and at most $2$ for $\phi^4$ for every $R > 0$, and attains $1$ (respectively $2$) for all sufficiently large $R$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-geom-drop
label: PROVED
certificate: results/c99_cert_out.txt
-->

```{=latex}
\begin{proof}
Setting $k = m^2 \ge 1$, $s = R_1^2 > 0$, $S = R_2^2 > s$, and $t = r^2 \ge 0$, \texttt{WormholeKink.geom\_drop} in Lean 4 certifies both inequalities in (4.1) via the exact factorizations
\[C_m(S, t) - \frac{3}{4(S + t)} = \frac{(4k - 1)S + (4k - 4)t}{4(S + t)^2} \ge 0,\]
\[C_m(s, t) - C_m(S, t) = \frac{(S - s)\bigl[(4k+2)Ss + (4k-1)(S+s)t + (4k-4)t^2\bigr]}{4(S+t)^2(s+t)^2} > 0.\]
Combined with $D_{R_2}(r) > D_{R_1}(r)$ for $r > 0$ (and $D_{R_2}(0) = D_{R_1}(0)$), $W_{R, m}(r)$ decreases strictly in $R$ at every $r \in \mathbb{R}$. For (1), multiplying by $a_R(r)^2 = R^2 + r^2$ gives $a_R^2 W_{R,m} \ge \frac{3}{4} - a_R^2 D_R > 0$ globally once $\sup_r a_R^2 D_R < 3/4$ (Lemma 2.3(2)). For (2), since $C_m > 0$ everywhere and $D_R \le D_{\mathrm{flat}}$ ($<$ off $r = 0$), $W_{R,m} > -D_{\mathrm{flat}}$ everywhere on $\mathbb{R}$. By the Darboux-Pöschl-Teller factorizations [PT33]
\[-\partial_r^2 - j(j+1)\,\mathrm{sech}^2 r = (\partial_r - j\tanh r)(-\partial_r - j\tanh r) - j^2,\]
whose reversed partner reduces $j$ to $j-1$ while adjoining the ground state $\mathrm{sech}^j r$ at $-j^2$, the flat limit operator $-\partial_r^2 - D_{\mathrm{flat}}$ has exact negative spectrum $\{-1\}$ for SG ($j=1$) and $\{-4, -1\}$ for $\phi^4$ ($j=2$). The bounded threshold zero-energy resonances are $\tanh r$ for SG and $\frac{1}{2}(3\tanh^2 r - 1)$ for $\phi^4$, neither lying in $L^2(\mathbb{R})$ and contributing no negative eigenvalue. Min-max comparison against $-\partial_r^2 - D_{\mathrm{flat}}$ caps the negative index of $\tilde{L}_m - M^2$ at $1$ (SG) and $2$ ($\phi^4$) for all $R > 0$, while uniform convergence $W_{R,m} \to -D_{\mathrm{flat}}$ forces attainment of the flat negative count for all sufficiently large $R$.
\end{proof}
```

## Threshold Simplicity, Cutoff Push, and Exact Birth Count {#sec.births.count}

We now pass from monotone potential drop to exact count monotonicity across every nonzero angular sector $m \ge 1$.

```{=latex}
\begin{lemma}[Simplicity, strict count monotonicity, and exact birth sequence]\label{lem.births}
For every integer $m \ge 1$, the negative-eigenvalue count $N_m(R)$ of $L_m - M^2$ in $L^2(\mathbb{R}, a_R\,dr)$ satisfies:
\begin{enumerate}[label=(\arabic*)]
\item For each $j \in \{1\}$ (SG) or $j \in \{1, 2\}$ ($\phi^4$), the $j$-th largest Birman-Schwinger eigenvalue $\lambda_j(R, m)$ of $\mathcal{K}_R(m)$ is continuous on $(0, \infty)$ and satisfies $\lambda_j(R_*, m) = 1$ at a unique critical radius $R_{m,j} \in (0, \infty)$, with $\lambda_j(R, m) > 1$ if and only if $R > R_{m,j}$.
\item Zero eigenvalues of $K_R + m^2$ are simple, so $R_{m,1}^{\phi^4} < R_{m,2}^{\phi^4}$ strictly.
\item For every $R > 0$, $N_m(R) = \#\{j : R_{m,j} < R\}$. The indexed birth radii satisfy $R_{1,j} < R_{2,j} < \cdots$, with even threshold mode at $R_{m,1}$ (both models) and odd threshold mode at $R_{m,2}^{\phi^4}$ ($\phi^4$). At $R = R_{m,j}$, the threshold solution decays as $|r|^{-m}$ ($m = 1$ resonance; $m \ge 2$ $L^2(a_R\,dr)$ eigenfunction).
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-births
label: PROVED
-->

```{=latex}
\begin{proof}
By $C_c^\infty(\mathbb{R})$ invariance of the quadratic form under $z = \mathrm{asinh}(r/R)$ and form core density, the negative index $N_m(R)$ of $L_m - M^2$ in $L^2(a_R\,dr)$ equals the negative index of $K_R + m^2$ in $L^2(dz)$, which by the Birman-Schwinger principle equals $\#\{j \ge 1 : \lambda_j(R, m) > 1\}$. Each $\lambda_j(\cdot, m)$ is continuous on $(0, \infty)$ by Hilbert-Schmidt continuity of $\mathcal{K}_R(m)$ (Lemma 3.3).

At any radius $R_*$ where $\lambda_j(R_*, m) = 1$, there exists a nontrivial solution $\eta \in H^1(\mathbb{R}, dz)$ of $(K_{R_*} + m^2)\eta = 0$. Since $D_{R_*}(r) = O(e^{-\alpha |r|})$ (by Lemma 2.1, using $D_{R_*} = 6(v - \phi_{R_*})(1 + \phi_{R_*})$ in $\phi^4$), we have $a_{R_*}(r(z))^2 D_{R_*}(r(z)) = O(e^{2|z|} e^{-\alpha R_*\sinh|z|})$, which decays super-exponentially in $z$ as $|z| \to \infty$. Standard ODE asymptotics give $\eta(z) \sim c_\pm e^{-m|z|}$ as $z \to \pm\infty$ with $c_\pm \neq 0$. Two linearly independent solutions of $(K_{R_*} + m^2)\eta = 0$ decaying at both ends would have vanishing Wronskian, a contradiction; hence $\ker(K_{R_*} + m^2)$ is one-dimensional and $\lambda_j(R_*, m) = 1$ is simple. Moreover, in physical coordinate $r = R_*\sinh z$, $e^{-m|z|} = (\frac{|r|}{R_*} + \sqrt{1 + r^2/R_*^2})^{-m} \sim (R_*/2)^m |r|^{-m}$. Integrating $|u(r)|^2 a_{R_*}(r)\,dr \sim \int_1^\infty r^{1 - 2m}\,dr$ shows that $u(r) = \eta(z(r))$ fails to be square-integrable when $m = 1$ (zero-energy resonance) and belongs to $L^2(\mathbb{R}, a_{R_*}\,dr)$ for every $m \ge 2$.

To establish the strict upward push needed for Lean lemma \texttt{WormholeKink.birth\_iff}, suppose $R_1 > 0$ satisfies $\lambda_j(R_1, m) \ge 1$. Then $K_{R_1} + m^2$ admits a $j$-dimensional subspace $V_0 \subset H^1(\mathbb{R}, dz)$ with an $L^2(\mathbb{R}, dz)$-orthonormal basis $\{\eta_1, \dots, \eta_j\}$ (from the $(j-1)$-dimensional negative eigenspace together with an eigenfunction or threshold mode for the $j$-th level) such that $\langle \eta, (K_{R_1} + m^2)\eta\rangle_{L^2(dz)} \le 0$ for all $\eta \in V_0$. Fix $R_2 > R_1$ and a smooth plateau cutoff $\chi \in C_c^\infty(\mathbb{R})$ with $\chi \equiv 1$ on $[-1, 1]$ and $\chi_L(z) := \chi(z/L)$. Since $\eta_k \in H^1(\mathbb{R}, dz)$ (including the $m = 1$ threshold mode $\eta \sim e^{-|z|}$), $\chi_L \eta_k \to \eta_k$ in $H^1(\mathbb{R}, dz)$ as $L \to \infty$. Forming the linear combination $\eta_L(z; c) := \sum_{k=1}^j c_k \chi_L(z)\eta_k(z)$ for coefficient vectors $c \in \mathbb{R}^j$ and pulling back to physical $r$ via $u_L(r; c) := \eta_L(z_{R_1}(r); c) \in C_c^\infty(\mathbb{R})$ and $\psi_L(r; c) := a_{R_1}(r)^{1/2} u_L(r; c) \in C_c^\infty(\mathbb{R})$, unitary equivalence gives
\[\langle \psi_L(\cdot; c), (\tilde{L}_m^{(R_1)} - M^2)\psi_L(\cdot; c)\rangle_{L^2(dr)} = \langle \eta_L(\cdot; c), (K_{R_1} + m^2)\eta_L(\cdot; c)\rangle_{L^2(dz)} \le \epsilon_L |c|^2,\]
where $\epsilon_L \to 0^+$ as $L \to \infty$ by finite-matrix convergence. Choose $Z_0 > 0$ large enough that the restricted $L^2([-Z_0, Z_0], dz)$ Gram matrix of $\{\eta_1, \dots, \eta_j\}$ satisfies $G_{Z_0} \succeq \frac{1}{2} I_j$, and set $K := R_1 \sinh Z_0$. For all $L > Z_0$, $\chi_L \equiv 1$ on $[-Z_0, Z_0]$, so
\[\int_{-K}^K |\psi_L(r; c)|^2\,dr = \int_{-Z_0}^{Z_0} a_{R_1}(r(z))^2 \Bigl|\sum_{k=1}^j c_k \eta_k(z)\Bigr|^2 dz \ge R_1^2 \langle c, G_{Z_0} c\rangle \ge \frac{R_1^2}{2}|c|^2 =: \gamma_0 |c|^2.\]
By Lemma 4.1, $\delta := \inf_{r \in [-K, K]} (W_{R_1,m}(r) - W_{R_2,m}(r)) > 0$ and $W_{R_2,m} < W_{R_1,m}$ everywhere on $\mathbb{R}$. Testing $\tilde{L}_m^{(R_2)} - M^2$ on the same $C_c^\infty(\mathbb{R})$ family $\psi_L(\cdot; c)$ therefore gives
\[\langle \psi_L(\cdot; c), (\tilde{L}_m^{(R_2)} - M^2)\psi_L(\cdot; c)\rangle_{L^2(dr)} \le (\epsilon_L - \delta\gamma_0)|c|^2.\]
Choosing $L > Z_0$ so that $\epsilon_L < \delta\gamma_0 / 2$ yields $\langle \psi_L(\cdot; c), (\tilde{L}_m^{(R_2)} - M^2)\psi_L(\cdot; c)\rangle_{L^2(dr)} \le -(\delta\gamma_0/2)|c|^2 < 0$ for every $c \neq 0$, which simultaneously establishes linear independence of $\{\psi_L(\cdot; e_1), \dots, \psi_L(\cdot; e_j)\}$ and proves $N_m(R_2) \ge j$, hence $\lambda_j(R_2, m) > 1$.

Applying Lemma 3.3 ($\lambda_j(R, m) \le \lambda_1(R, m) \to 0$ as $R \to 0^+$) first ensures $\lambda_j(R, m) < 1$ strictly for sufficiently small $R$ and all $j \ge 1$. For each active index $j \in \{1\}$ (SG) or $j \in \{1, 2\}$ ($\phi^4$), $f_j(R) := \lambda_j(R, m) - 1$ is negative for small $R$ and positive for large $R$ by Lemma 4.1(1)-(2), so Lean lemma \texttt{WormholeKink.birth\_iff} applies and yields a critical radius $R_{m,j} \in (0, \infty)$ with $\lambda_j(R, m) > 1 \iff R > R_{m,j}$, whose uniqueness is an immediate corollary of the upward `push` between any two zeros. For $j \ge 2$ (SG) or $j \ge 3$ ($\phi^4$), $\lambda_j(R, m) < 1$ near $R = 0^+$ together with $N_m(R) \le 1$ (SG) or $\le 2$ ($\phi^4$) globally and the strict upward push rules out $\lambda_j(R, m) \ge 1$ at any $R > 0$. By simplicity of threshold zeros, $R_{m,1}^{\phi^4} < R_{m,2}^{\phi^4}$, and Sturm oscillation in the even potential $a_R^2 D_R$ orders the parities as even ($j = 1$) then odd ($j = 2$). Finally, for $1 \le m_1 < m_2$, at $R = R_{m_2, j}$ we have $\lambda_j(R_{m_2,j}, m_2) = 1$ in $K_R + m_2^2$, hence $K_R + m_1^2 = (K_R + m_2^2) - (m_2^2 - m_1^2)$ is strictly more negative on the $j$-dimensional subspace, giving $\lambda_j(R_{m_2, j}, m_1) > 1$ and therefore $R_{m_1, j} < R_{m_2, j}$.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.main}]
Combining Lemmas~\ref{lem.kink_exist}--\ref{lem.kink_limits} (part~(1)), Lemmas~\ref{lem.positivity}--\ref{lem.mu0} (parts~(2)--(3)), and Lemmas~\ref{lem.geom_drop}--\ref{lem.births} (part~(4)) completes the proof of Theorem~\ref{thm.main}.
\end{proof}
```

Figure 2 displays the universal conformal calibration curve $\mu_0(R)$ crossing $m^2 = 1, 4, 9$ in panel (a) and the resulting ordered birth sequences for SG and $\phi^4$ in panel (b).

![Conformal Birman-Schwinger calibration and complete nonzero-sector birth sequence. Panel (a) shows $\mu_0(R) = -\inf\,\mathrm{spec}(K_R)$ rising strictly from $0$ toward $\infty$ for $\phi^4$ (red) and sine-Gordon (blue), crossing $m^2 = 1, 4, 9$ at the computed first birth radii $R_{m,1}$. Panel (b) maps the computed critical radii $R_{m,j}$ across sectors $m = 1, 2, 3$: sine-Gordon exhibits one even birth $R_{m,1}^{\mathrm{SG}}$ (blue squares), while $\phi^4$ exhibits two births $R_{m,1}^{\phi^4} < R_{m,2}^{\phi^4}$ (even circles, then odd diamonds), strictly ordered in $m$.](figures/fig2_sector_births.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots the conformal ground depth mu_0(R) against throat radius R from 0.15 to 3.25 for phi^4 (upper red curve) and sine-Gordon (lower blue curve), crossing horizontal dashed lines at m^2 = 1, 4, and 9 at the computed first-birth markers. Panel (b) plots angular sector m = 1, 2, 3 against critical throat radius R_{m,j}, displaying the shaded pink single-mode phi^4 window bounded by even birth circles on the left and odd birth diamonds on the right, and sine-Gordon even birth squares to the right, all strictly increasing with m.
-->

Thus the conformal Birman-Schwinger threshold $\mu_0(R)$ calibrates every nonzero angular sector simultaneously, converting the reflectionless flat bound-state count ($1$ for sine-Gordon, $2$ for $\phi^4$) into an ordered staircase of transverse critical birth radii.

# Lean 4 Formalization, C99 Certification, and Numerical Verification {#sec.verify}

## Standalone Lean 4 Formalization {#sec.verify.lean}

Five core algebraic and analytical lemmas underlying the proofs of Sections 2-4 are formalized in Lean 4.36.0 (`lean/WormholeKink/Core.lean`) with a compact 42-line statement boundary in `lean/Challenge.lean` verified by `lean-challenge-check` and `lake env leanchecker WormholeKink.Core`.

- `WormholeKink.flux_pos`: positivity of the cross-flux source $w f_u - u f_w + d u p$ for $u, w > 0$, $f_w/w < f_u/u$, $d \ge 0$, $p \ge 0$.
- `WormholeKink.no_ratio_excursion`: contradiction of any return of $w/u > 1$ toward $1$ when the flux grows strictly from a nonnegative start.
- `WormholeKink.geom_drop`: global lower cap $3/(4(S+t)) \le \mathrm{geom}(k, S, t)$ and strict drop $\mathrm{geom}(k, S, t) < \mathrm{geom}(k, s, t)$ for $k \ge 1$, $0 < s < S$, $t \ge 0$.
- `WormholeKink.kernel_gain`: strict pointwise dominance of the pullback Birman-Schwinger kernel under increasing weights $A < B$ and shrinking conformal separation $y \le x$.
- `WormholeKink.birth_iff`: critical root $c \in (\mathrm{lo}, \mathrm{hi})$ and strict threshold equivalence $0 < f(r) \iff c < r$ for continuous upward-pushed functions (from which uniqueness of the threshold crossing follows as a corollary).

All five theorems compile with zero `sorry` and depend exclusively on the standard axioms `[propext, Classical.choice, Quot.sound]`.

## Zero-Libm C99 Interval Certifier and SymPy Audits {#sec.verify.c99}

The standalone zero-libm C99 certifier `code/wormhole_kink_cert.c` implements IEEE-754 binary64 directed-rounding interval arithmetic using explicit x86_64 SSE2 MXCSR upward rounding (`RC = +inf`, checked via both MXCSR readback and a runtime `1 + 2^-54 > 1` probe) with negated-operand downward bounds for addition/subtraction and endpoint case splits for products/quotients, interval square root via monotone binary search, interval exponential via certified rational bounds on $\ln 2$ and degree-18 Taylor enclosure, and unconditional exact 128-bit integer verification of `geom_drop` at grid corners. Built with `-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin` (linking no external `libm` functions), `objdump -d` and `nm -u` confirm `FMA=0`, `hwsqrt=0`, `x87=0`, and `libm=none`. Execution across `-O0`, `-O2`, and `UBSan` on GCC 13.3.0 (`results/audit_cert.txt`, `results/audit_cert_gcc13.txt`) yields byte-identical output matching the pinned digest in `results/SHA256SUMS` (SHA-256 prefix `1a24949f5e25`), certifying 180 continuous `geom_drop` boxes, 64 `kernel_gain` boxes, 49 Barta ceiling boxes, and rejecting all five paired sabotage mutants ($k = 0$, swapped $s > S$, fixed-weight reversed $x < y$, equal weights/distances, and $r = 0$ equality boundary) while passing the unsabotaged control. Independently, `code/verify_wormhole_kink.py` checks six exact SymPy algebraic identities (zero residual) and executes floating-point tridiagonal eigenvalue root search and finite-difference spectral diagnostics (`free-tail Robin matching for a truncated potential`) recorded in `results/python_verification.txt` and `results/boundary_scan.txt`.

## Numerical Tables {#sec.verify.tables}

Table 1 reports floating-point finite-difference diagnostics for the radial ($m=0$) ground pinning eigenvalues $\omega_0^2(R)$ (on half-lengths $L = 112$ for $R \le 0.2$ and $L = 48$ for $R > 0.2$, step $dr = 0.01$) and conformal calibration values $\mu_0(R)$ (via free-tail Robin matching for the truncated potential on $Z \ge \mathrm{asinh}(24/R) + 3.0$, step $dz = 0.005$) across representative throat radii $R \in [0.15, 2.50]$. Across independent fixed-spacing domain extensions and fixed-domain step halvings in `results/python_verification.txt`, the observed grid-sensitivity discrepancies remain strictly below $4.4 \times 10^{-9}$ ($dL$) and $7.3 \times 10^{-5}$ ($dx$) for $\omega_0^2$, and strictly below $1.9 \times 10^{-9}$ ($dZ$) and $8.2 \times 10^{-5}$ ($dz$) for $\mu_0$.

| $R$ | $\min(M_{\mathrm{SG}}^2, R^{-2})$ | $\omega_{0,\mathrm{SG}}^2(R)$ | $\mu_{0,\mathrm{SG}}(R)$ | $\min(M_{\phi^4}^2, R^{-2})$ | $\omega_{0,\phi^4}^2(R)$ | $\mu_{0,\phi^4}(R)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.15 | 1.000000 | 0.995045 | 0.044626 | 4.000000 | 3.00334 | 0.361142 |
| 0.25 | 1.000000 | 0.962827 | 0.089620 | 4.000000 | 2.40025 | 0.581125 |
| 0.40 | 1.000000 | 0.855312 | 0.187133 | 4.000000 | 1.71789 | 1.014488 |
| 0.70 | 1.000000 | 0.606133 | 0.502560 | 2.040816 | 0.96866 | 2.349163 |
| 1.00 | 1.000000 | 0.429714 | 0.990827 | 1.000000 | 0.61181 | 4.376564 |
| 1.50 | 0.444444 | 0.262016 | 2.205032 | 0.444444 | 0.33452 | 9.351873 |
| 2.50 | 0.160000 | 0.122877 | 6.154141 | 0.160000 | 0.14090 | 25.322255 |

: Floating-point finite-difference diagnostics for the radial ground pinning eigenvalue $\omega_0^2(R)$ and conformal Birman-Schwinger depth $\mu_0(R)$ for sine-Gordon ($M^2=1$) and $\phi^4$ ($M^2=4$) across $R \in [0.15, 2.50]$.

Every tabulated diagnostic eigenvalue in Table 1 lies strictly below the pinning ceiling, and $\mu_0(R)$ climbs monotonically past the sector thresholds $m^2 = 1, 4, 9$. Table 2 records the floating-point critical nonzero-sector birth radii $R_{m,j}$ for $m = 1, 2, 3$ obtained via a tridiagonal eigenvalue root search (`N = 801` and `N = 1601` half-grid points on $[0, 8]$, with $Z = 10$ agreement within $1.1 \times 10^{-11}$) using free-tail Robin matching for the truncated potential, together with a consistency check counting how many of the five lowest computed physical-$r$ tridiagonal eigenvalues lie below $M^2 - 10^{-6}$ at $R_{m,j} \pm 0.03$.

| Model | Sector $m$ | Parity | $R_{m,j}$ ($N=801$) | $R_{m,j}$ ($N=1601$) | 5-level count check |
|---|:---:|---|---:|---:|---:|
| SG | 1 | even | 1.004755 | 1.004754 | 0 to 1 |
| SG | 2 | even | 2.018633 | 2.018631 | 0 to 1 |
| SG | 3 | even | 3.018738 | 3.018736 | 0 to 1 |
| $\phi^4$ | 1 | even | 0.395680 | 0.395679 | 0 to 1 |
| $\phi^4$ | 1 | odd | 0.786915 | 0.786915 | 1 to 2 |
| $\phi^4$ | 2 | even | 0.951439 | 0.951438 | 0 to 1 |
| $\phi^4$ | 2 | odd | 1.893507 | 1.893538 | 1 to 2 |
| $\phi^4$ | 3 | even | 1.470278 | 1.470275 | 0 to 1 |
| $\phi^4$ | 3 | odd | 2.931204 | 2.931334 | 1 to 2 |

: Floating-point critical nonzero-sector birth radii $R_{m,j}$ for sine-Gordon and $\phi^4$ across $m = 1, 2, 3$, computed via conformal tridiagonal eigenvalue root search on $[0, 8]$ with free-tail Robin matching for the truncated potential and checked via the five lowest physical-$r$ eigenvalues at $R_{m,j} \pm 0.03$.

The physical-$r$ 5-level consistency counts in Table 2 agree with the analytical threshold transitions across $R_{m,j} \pm 0.03$, matching one birth per sector for sine-Gordon, two ordered births (even then odd) for $\phi^4$, and strict ordering in $m$.

# Concluding remarks {#sec.concluding}

We have established all-radius linear stability, monotone radial ground pinning, universal conformal Birman-Schwinger calibration, and the complete nonzero angular-sector bound-state birth classification for centered sine-Gordon and $\phi^4$ kinks on the two-dimensional catenoid / Ellis wormhole surface $ds^2 = dr^2 + (R^2 + r^2)\,d\theta^2$. Combining physical-$r$ flux comparison, conformal Barta factorization, unitary Birman-Schwinger pullback, and compact-cutoff monotonicity yields an exact count of $1$ critical birth radius per nonzero sector $m \ge 1$ for sine-Gordon and $2$ ordered critical birth radii (even then odd) for $\phi^4$, strictly increasing with $m$.

Three scope boundaries apply to these results. First, Theorem 1.1 treats the centered odd kink of the two-dimensional surface (1.1) for the sine-Gordon ($M^2 = 1$) and $\phi^4$ ($M^2 = 4$) potentials; higher-dimensional spherical-throat wormholes with radial drift $2b_R$, multi-kink configurations, and asymmetric or non-reflectionless flat potentials lie outside the proved scope. Second, no assertion is made regarding the total count of excited bound states in the radial sector $m = 0$ below $M^2$. Third, the Lean 4.36.0 formalization certifies the five finite algebraic, excursion, geometric-drop, kernel-gain, and threshold-crossing lemmas, while the zero-libm C99 certifier encloses finite grids of geometric-drop, kernel-gain, and Barta ceiling boxes; the PDE variational, ODE shooting, and continuum spectral operator arguments are proved analytically in the text, accompanied by floating-point tridiagonal eigenvalue diagnostics.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/wormhole-kink-stability-sector-births (DOI: 10.5281/zenodo.25840109).

The Lean 4 formalization resides in `lean/` (`Core.lean`, `Challenge.lean`, `AxiomsCheck.lean`), the zero-libm IEEE-754 C99 interval certifier and Python verification reside in `code/` (`wormhole_kink_cert.c`, `run_cert.sh`, `replay.sh`, `verify_wormhole_kink.py`), figure scripts reside in `figures/` and `intro/figures/`, and recorded verification outputs and SHA-256 digests reside in `results/` (`c99_cert_out.txt` holds the interval-certified C99 output; `python_verification.txt` and `boundary_scan.txt` hold the SymPy/SciPy diagnostic logs). Run `bash code/replay.sh quick` (or `all`) for C99 and numerical reproduction, and `lake build WormholeKink && lake env lean AxiomsCheck.lean` inside `lean/` to verify the Lean 4 proofs.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Barry Simon, whose weak-binding criterion in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], together with Alice Waterhouse's radial kink analysis in *The $\phi^4$ kink on a wormhole spacetime* [Wat19], led us to the conformal calibration and angular-sector birth framework on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, Lean 4 proofs, checks, figures, literature search, refereeing and drafting.

# References {#sec.refs .unnumbered}

**[BDKK20]** P. Bizoń, M. Dunajski, M. Kahl, and M. Kowalczyk, *Sine-Gordon on a wormhole*, arXiv:2012.11141 (2020).

**[Bro73]** K. A. Bronnikov, *Scalar-tensor theory and scalar charge*, Acta Phys. Polon. B **4** (1973), 251-266.

**[CAO13]** V. L. Carvalho-Santos, F. A. Apolonio, and N. M. Oliveira-Neto, *On geometry-dependent vortex stability and topological spin excitations on curved surfaces with cylindrical symmetry*, Phys. Lett. A **377** (2013), 1308-1316, doi:10.1016/j.physleta.2013.03.028.

**[Ell73]** H. G. Ellis, *Ether flow through a drainhole: A particle model in general relativity*, J. Math. Phys. **14** (1973), 104-118, doi:10.1063/1.1666161.

**[GMF26]** A. Güvendi, O. Mustafa, and C. Furtado, *Exact scalarization thresholds and onset laws for a nonminimally coupled scalar field on the Ellis wormhole*, arXiv:2611.00541 (2026).

**[PT33]** G. Pöschl and E. Teller, *Bemerkungen zur Quantenmechanik des anharmonischen Oszillators*, Z. Phys. **83** (1933), 143-151.

**[RS78]** M. Reed and B. Simon, *Methods of Modern Mathematical Physics IV: Analysis of Operators*, Academic Press, New York, 1978.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Phys. **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.

**[Wat19]** A. Waterhouse, *The $\phi^4$ kink on a wormhole spacetime*, arXiv:1908.09650 (2019).
