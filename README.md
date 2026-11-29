# Post-RH Higher-Rank Eisenstein Series, $\mathrm{SL}_3(\mathbb{Z})$ Heisenberg Transition, and Lean 4 Verification (`JJSLPostRH`)

A self-contained research package containing two consolidated manuscripts, a `sorry`-free Lean 4 + Mathlib4 suite of supporting lemmas, high-precision Python (`mpmath`) verification engines, and a phased research roadmap toward the Riemann Spectral Form Factor plateau $K(\tau) = 1$ past $\tau_H = 1$.

> **Hypotheses and verification.** The manuscripts identify where abelian RH or GRH is assumed. The Lean library checks supporting deductions with analytic inputs stated as hypotheses.

---

## Contents

### 1. Consolidated Manuscripts (`papers/`)
- **Paper A (Pure Mathematics)**: [PDF](papers/PaperA_Pure_Math/main.pdf) and [LaTeX](papers/PaperA_Pure_Math/main.tex)
  - Same-sign Borel–Bergman collapse, a finite-height jet determinant, and packet-size-independent rank bounds.
  - Pole detection with multiplicity for the heat-smoothed spherical Maass scattering block on the real $\mathrm{SL}_3$ quotient.
  - Alternating-block Gram kernels at mixed Rankin–Selberg zeros, exact normalization of a rank-six Maass cusp packet, and the unfolded generic packet comparison.
  - The balanced Weyl-sum coefficient in every even degree, a rational-interval certificate for the positive translation-length minima in degrees three through five, the trinomial asymptotic, and the type-A trivial-Levi scattering factor.
- **Paper B**: [PDF](papers/PaperB_Math_Physics/main.pdf) and [LaTeX](papers/PaperB_Math_Physics/main.tex)
  - *Cubic Flat Weights and the Small-Drift Threshold on $\mathrm{SL}_3(\mathbb Z)$*
  - Exact class-number–regulator mass and finite local factors for cubic flats, including an explicit formula at quadratic collisions of any index.
  - The total Weyl-normalized arithmetic mass in the narrow drift strip has order $T^{\tau-1+o(1)}$ for $\tau>1$. The separate Weyl model has a theta-series profile at the critical scale.
  - Root-vector completeness and a bounded-similarity obstruction for the zeta model space.


### 2. Lean 4 + Mathlib4 Formalization (`lean/`)
Builds against `leanprover/lean4:v4.14.0` and Mathlib4 `v4.14.0`. The Lean declarations cover supporting algebraic and local analytic lemmas. They take input from automorphic analysis as explicit hypotheses.
- `lean/JJSLPostRH/Paper5HeisenbergAndBlaschke.lean` — Cartan identities, cubic drift and discriminant identities, quadratic local mass, and auxiliary scattering identities.
- `lean/JJSLPostRH/Paper6BorelBergmanAndMoments.lean` — finite Weyl-sum collapse, same-sign chamber denominators, coweight sums, density crossover algebra, and the sixth-order shift coefficient.
- `lean/JJSLPostRH/Paper7PostRHGL2AndDwork.lean` — affine Maass pole coordinates, the nonzero rescaled local limit, the $\mathrm{GL}_7$ square, and the Dwork congruence.
- `lean/JJSLPostRH/PaperAAlternatingBlocks.lean` — alternating inversion products, trace-zero exponents for general block sizes, cusp-scale cancellation, and the local Hecke tail.
- `lean/JJSLPostRH/Paper8SystolesAndLieBarriers.lean` — type-A denominator shifts, quartic and quintic coefficient identities, traceless Vieta bounds, and the Mahler measure inequality.

- `lean/JJSLPostRH/ResearchSprint.lean` — identities supporting the systole, contour, and sixth-moment supplements.

**Build locally:**
```bash
cd lean
lake update
lake exe cache get
lake build
```

### 3. Reproducible High-Precision Verification Engines (`scripts/`)
Deterministic Python 3 (`mpmath`) verification scripts (50–185 digits) and JSON scorecards covering:
- `direction_A_sff_heisenberg/` — `dirA1`–`dirA8` (Cartan anatomy, 100-digit $P_m(X)$ sharpness, Harish-Chandra Weyl-Poisson $-1$ defect, Phase 0 Arthur $-\frac{6}{\pi^2}(\tau-1)\log T$ defect, Phase 1 Wall 1 Borel–Bergman vs. Friedberg Bruhat audit, Phase 2 Kloosterman–Airy Deligne & 2D collapse, Phase 3A prime-packet bridge).
- `directions_BCD_completion/` — `dirB`, `dirC`, `dirD` ($\mathrm{sym}^2$ QUE & $\Delta_{12}\bmod 11^{13}$, $\mathrm{II}_{9,1}$ & Carleson constants, 185-digit $\mathrm{SL}_6$ $c_9 = \frac{42}{9!}$ & $\mathrm{AdS}_3$/SYM).
- `zero_density_squeeze/` — systole and cusp calculations. The rational certificates are `certify_low_rank_systoles.py` for degrees three and four and `certify_sl5_systole.py` for degree five.
- `post_rh_jjsl/` — `ws1`, `ws2`, `ws4` (post-RH *Four Chapters*, Lehmer-pair conditioning $2816.6\to 4.078$, unitary theta-chain audit).

### 4. Continuation Roadmap (`docs/`)
- `docs/SFF_PLATEAU_RESEARCH_PLAN.md` — Phased plan detailing the open bridge from our verified results to proving the SFF plateau $K(\tau) = 1$ for $\tau > 1$.
- `docs/TWO_PRONGED_SPRINT_PLAN.md` — Execution blueprint for the Two-Pronged Sprint combining unconditional $\mathrm{SL}_5(\mathbb{Z})$ systole / M-theory $\nabla^6\mathcal{R}^4$ Green's-inversion theorems with the pinched $\mathrm{GL}_3\times\mathrm{GL}_2$ SFF plateau ($\tau > 1$) and sixth-moment reciprocity bridge.

- [Sprint progress and proof supplements](docs/TWO_PRONGED_SPRINT_PROGRESS.md) — the certified quintic minimum, sharp flat drift, and the current sixth-moment and plateau calculations.

---

## AI & Verification Disclosure
Generative AI tools assisted with symbolic exploration, Python verification scripts, LaTeX drafting, and Lean 4 formalization. All algebraic/combinatorial/modular-arithmetic certificates in `lean/` are independently checked by the Lean 4 kernel, and all numerical tables are deterministically reproducible via `scripts/`.
