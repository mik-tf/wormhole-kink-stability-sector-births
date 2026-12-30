# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI)

Paper: "All-Radius Stability, Monotone Ground Pinning, and Exact Nonzero-Sector Birth Sequence for Centered Sine-Gordon and Quartic Kinks on a Catenoid Throat", author Michaël Perreault (ORCID 0009-0003-0017-7658). Dates are local time (UTC-5).

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | the commits that add this folder | Initial formulation, Lean 4 formalization (`lean/`), zero-libm C99 interval certifier (`code/wormhole_kink_cert.c`), SymPy/SciPy verification (`code/verify_wormhole_kink.py`), manuscript (`paper.md`), companion intro (`intro/intro.md`), cross-family refereeing, and Part A gates. |

## Authorship

- Idea and mathematical direction: Michaël Perreault (ORCID 0009-0003-0017-7658).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, and `Qwen (Alibaba)`), checked by independent cross-family referees (`MT-431`).

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Lemma 2.1 (Kink existence, monotonicity, exponential decay) | new | Direct variational calculus, $H^1_{\mathrm{loc}}$ compactness, and ODE tail barriers lie outside Mathlib/C99 | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 2.2 (PDE flux setup, excursion hypotheses, and interior maximum principle) | new | ODE differentiation and excursion hypotheses (`hreturn`, `hrise`) connecting to Lean `flux_pos` and `no_ratio_excursion` (which formalizes the conditional contradiction from `hreturn` and `hrise`) | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 2.3 (Continuity and extreme-radius limits $R \to 0^+, \infty$) | new | Arzelà-Ascoli compactness and Dini annulus uniform convergence lie outside Mathlib/C99 | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 3.1 (Conformal Barta positivity and Weyl essential spectrum) | new | $C_c^\infty$ form-core density, Barta integration by parts, and Weyl essential-spectrum theorem lie outside Mathlib | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 3.2 (Radial ground pinning existence, ceiling, strict decrease) | new | Simon weak-binding plateau, $L^2(a_R dr)$ ground-state flux sign, and Rayleigh quotient test (with algebraic ceiling $b'_R < R^{-2}$ certified in C99/SymPy) | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 3.3 (Conformal Birman-Schwinger calibration $\mu_0(R)$) | new | Unitary pullback, Hilbert-Schmidt continuity, and Perron-Frobenius ground positivity (pointwise kernel gain certified in Lean `kernel_gain` and C99) | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 4.1 (Pöschl-Teller min-max caps and $W_{R,m}$ limits) | new | Darboux factorization, min-max comparison, and uniform convergence (algebraic potential drop certified in Lean `geom_drop` and C99) | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 4.2 (Threshold simplicity, cutoff push, birth sequence) | new | 1D Wronskian simplicity, conformal-basis cutoff push (`push` hypothesis), and Sturm oscillation (existence and strict sign equivalence from `push` formalized in Lean `birth_iff`, with uniqueness as a corollary) | ChatGPT (OpenAI), Grok (xAI) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited (proof bodies and intermediate estimates checked): `arXiv:1908.09650` (Waterhouse 2019), `arXiv:2012.11141` (Bizoń-Dunajski-Kahl-Kowalczyk 2020), `doi:10.1016/j.physleta.2013.03.028` / `arXiv:1205.0287` (Carvalho-Santos-Apolonio-Oliveira-Neto 2013), `arXiv:2611.00541` (Güvendi-Mustafa-Furtado 2026), and `doi:10.1016/0003-4916(76)90038-5` (Simon 1976).
- Scope note: Inspected full proof bodies and intermediate estimates of the cited literature, not merely title/abstract keyword searches. Spherical-throat wormhole papers (`arXiv:1908.09650`, `arXiv:2012.11141`) carry radial drift $2b_R$ and a different conjugated curvature potential, so small-throat radial conclusions do not transfer to the 2D catenoid angular sectors $m \ge 1$.
- Verdict: CLEAR (no prior proof of the joint fixed-$r$ profile comparison, monotone radial ground pinning, conformal calibration $\mu_0(R)$, and exact nonzero-sector birth count classification).
