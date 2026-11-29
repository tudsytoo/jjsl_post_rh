# Post-RH Higher-Rank Eisenstein Series, $\mathrm{SL}_3(\mathbb{Z})$ Heisenberg Transition, and Lean 4 Verification (`JJSLPostRH`)

A self-contained research package containing two consolidated manuscripts, a `sorry`-free Lean 4 + Mathlib4 suite of supporting lemmas, high-precision Python (`mpmath`) verification engines, and a phased research roadmap toward the Riemann Spectral Form Factor plateau $K(\tau) = 1$ past $\tau_H = 1$.

> **Hypothesis & Verification Transparency**: Every theorem explicitly distinguishes **(U) Unconditional** results from **(Post-$\mathrm{GL}_1$-RH/GRH)** results taking Levent Alpöge's Lean-verified proof of RH/GRH for $\zeta_{\mathbb{Q}}(s)$ and Dirichlet $L$-functions (November 2026) as input. Nowhere do we assume Grand RH for $\mathrm{GL}_2/\mathrm{GL}_n$ cusp forms, GRC, or Montgomery's Pair Correlation Conjecture.

---

## Contents

### 1. Consolidated Manuscripts (`papers/`)
- **Paper A (Pure Mathematics)**: [PDF](papers/PaperA_Pure_Math/main.pdf) and [LaTeX](papers/PaperA_Pure_Math/main.tex)
  - Same-sign Borel–Bergman collapse, a finite-height jet determinant, and packet-size-independent rank bounds.
  - Pole detection with multiplicity for the heat-smoothed spherical Maass scattering block on the real $\mathrm{SL}_3$ quotient.
  - Alternating-block Gram kernels at mixed Rankin–Selberg zeros, exact normalization of a rank-six Maass cusp packet, and the unfolded generic packet comparison.
  - The balanced Weyl-sum coefficient in every even degree, a rational-interval certificate for the positive translation-length minima in degrees three and four, the trinomial asymptotic, and the type-A trivial-Levi scattering factor.
- **Paper B (Mathematical Physics — 10 pp.)**: `papers/PaperB_Math_Physics/main.pdf` (`main.tex`)
  - *Higher-Rank Automorphic Geometry, the $\mathrm{SL}_3(\mathbb{Z})$ Heisenberg Transition, Lax–Phillips Blaschke Scattering, and Holographic Correlators*
  - Highlights: Orthogonal Cartan phase split $\langle\lambda/i,H\rangle = -h_2 u_+ + \xi_\Delta\Delta$; three-regime cubic orbit trichotomy & sharp Liouville family $P_m(X) = X^3-(m+1)X^2+(m+2)X-1$ switching on at exact Heisenberg time $\tau_H = 1$; exact Harish-Chandra Weyl-Jacobian cancellation giving a $-1$ Poisson defect (error $\frac{1}{4\pi L^3} = 7.96\times 10^{-17}$ at $T=10^5$); true Arthur weight $-\frac{1}{\zeta(2)}(\tau-1)\log T$ arithmetic ramp-cancelling defect & exact 2D Kloosterman–Airy collapse ($\mathcal{E}_p(0,n)=+p$, $|\mathcal{E}_p(m,n)|=p$); pure-Blaschke completeness vs. Carleson non-similarity on $\mathcal{H}(\tilde{c}_{21})$ & $\mathrm{II}_{9,1}$; Bianchi $\mathrm{AdS}_3$ resonance lock & $\mathcal{N}=4$ $SU(n)$ SYM Green's inversion.

### 2. Lean 4 + Mathlib4 Formalization (`lean/`)
Builds against `leanprover/lean4:v4.14.0` and Mathlib4 `v4.14.0`. The Lean declarations cover supporting algebraic and local analytic lemmas. They take input from automorphic analysis as explicit hypotheses.
- `lean/JJSLPostRH/Paper5HeisenbergAndBlaschke.lean` — Cartan identities, Heisenberg cubics, spectral-pinch inequalities, and residue coordinates.
- `lean/JJSLPostRH/Paper6BorelBergmanAndMoments.lean` — finite Weyl-sum collapse, same-sign chamber denominators, coweight sums, density crossover algebra, and the sixth-order shift coefficient.
- `lean/JJSLPostRH/Paper7PostRHGL2AndDwork.lean` — affine Maass pole coordinates, the nonzero rescaled local limit, the $\mathrm{GL}_7$ square, and the Dwork congruence.
- `lean/JJSLPostRH/PaperAAlternatingBlocks.lean` — alternating inversion products, trace-zero exponents for general block sizes, cusp-scale cancellation, and the local Hecke tail.
- `lean/JJSLPostRH/Paper8SystolesAndLieBarriers.lean` — type-A denominator shifts, quartic coefficient identities, and the discriminant $229$.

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
- `zero_density_squeeze/` — `trackS1`–`trackS6` (50-digit $(n!)^2\to 1$ collapse up to $\mathrm{SL}_5$, exploratory systole and cusp calculations). Run `python scripts/zero_density_squeeze/certify_low_rank_systoles.py` with SymPy for the rational-interval certificate used in Paper A.
- `post_rh_jjsl/` — `ws1`, `ws2`, `ws4` (post-RH *Four Chapters*, Lehmer-pair conditioning $2816.6\to 4.078$, unitary theta-chain audit).

### 4. Continuation Roadmap (`docs/`)
- `docs/SFF_PLATEAU_RESEARCH_PLAN.md` — Phased plan detailing the open bridge from our verified results to proving the SFF plateau $K(\tau) = 1$ for $\tau > 1$.

---

## AI & Verification Disclosure
Generative AI tools assisted with symbolic exploration, Python verification scripts, LaTeX drafting, and Lean 4 formalization. All algebraic/combinatorial/modular-arithmetic certificates in `lean/` are independently checked by the Lean 4 kernel, and all numerical tables are deterministically reproducible via `scripts/`.
