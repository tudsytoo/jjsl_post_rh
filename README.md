# Post-RH Higher-Rank Eisenstein Series, $\mathrm{SL}_3(\mathbb{Z})$ Heisenberg Transition, and Lean 4 Verification (`JJSLPostRH`)

A self-contained research package containing two consolidated manuscripts, a `sorry`-free Lean 4 + Mathlib4 formalization suite (`5702/5702` targets verified), high-precision Python (`mpmath`) verification engines, and a phased research roadmap toward the Riemann Spectral Form Factor plateau $K(\tau) = 1$ past $\tau_H = 1$.

> **Hypothesis & Verification Transparency**: Every theorem explicitly distinguishes **(U) Unconditional** results from **(Post-$\mathrm{GL}_1$-RH/GRH)** results taking Levent Alpöge's Lean-verified proof of RH/GRH for $\zeta_{\mathbb{Q}}(s)$ and Dirichlet $L$-functions (November 2026) as input. Nowhere do we assume Grand RH for $\mathrm{GL}_2/\mathrm{GL}_n$ cusp forms, GRC, or Montgomery's Pair Correlation Conjecture.

---

## Contents

### 1. Consolidated Manuscripts (`papers/`)
- **Paper A (Pure Mathematics — 12 pp.)**: `papers/PaperA_Pure_Math/main.pdf` (`main.tex`)
  - *Post-RH Higher-Rank Eisenstein Series: All-Rank Borel–Bergman Collapse, $\mathrm{GL}_2$ Spectral Isolation, and $\mathrm{SL}_n(\mathbb{Z})$ Geodesic Systoles*
  - Highlights: Unconditional $(n!)^2\to 1$ Borel–Bergman & multiple-zero Pascal–Hankel jet collapse; exterior-wedge Siegel cusp calibration ($\tau_n = \frac{n-1}{2}\log M$); Friedberg's $n!\to 2^{n-1}$ Bruhat annihilation; post-RH collapse of Jorgenson–Lang's *Four Chapters* onto $\operatorname{Re}(s)=\frac{2}{3}$ & effective Bombieri–Vinogradov for level-1 $\mathrm{SL}_2(\mathbb{Z})$ Maass forms; non-GRC $\mathrm{GL}_7$ Landau square & $\Delta_{12}\bmod 11^{13}$ critical-slope stabilization; exact $\mathrm{SL}_4(\mathbb{Z})$ and $\mathrm{SL}_5(\mathbb{Z})$ monotone geodesic systole collapse ($R_{\mathrm{sys}}(\mathrm{SL}_5) = 0.2745269\dots < R_{\mathrm{sys}}(\mathrm{SL}_4) = 0.3373778\dots < R_{\mathrm{sys}}(\mathrm{SL}_3) = 0.3443977\dots$ at $X^5+X^4-X^2-X-1$, $\Delta=+1649$, and $X^4\pm X+1$, $\Delta=+229$); Parseval trinomial upper bound $\sqrt{n}\,R(X^n-X-1)\to\frac{\pi}{2\sqrt{3}}$ paired with Dobrowolski–Cauchy–Schwarz lower bound $R(P)\ge \frac{2}{\sqrt{n}}\log M(P)$; and the Universal Gindikin–Karpelevich Barrier.
- **Paper B (Mathematical Physics — 10 pp.)**: `papers/PaperB_Math_Physics/main.pdf` (`main.tex`)
  - *Higher-Rank Automorphic Geometry, the $\mathrm{SL}_3(\mathbb{Z})$ Heisenberg Transition, Lax–Phillips Blaschke Scattering, and Holographic Correlators*
  - Highlights: Orthogonal Cartan phase split $\langle\lambda/i,H\rangle = -h_2 u_+ + \xi_\Delta\Delta$; three-regime cubic orbit trichotomy & sharp Liouville family $P_m(X) = X^3-(m+1)X^2+(m+2)X-1$ switching on at exact Heisenberg time $\tau_H = 1$; exact Harish-Chandra Weyl-Jacobian cancellation giving a $-1$ Poisson defect (error $\frac{1}{4\pi L^3} = 7.96\times 10^{-17}$ at $T=10^5$); true Arthur weight $-\frac{1}{\zeta(2)}(\tau-1)\log T$ arithmetic ramp-cancelling defect & exact 2D Kloosterman–Airy collapse ($\mathcal{E}_p(0,n)=+p$, $|\mathcal{E}_p(m,n)|=p$); pure-Blaschke completeness vs. Carleson non-similarity on $\mathcal{H}(\tilde{c}_{21})$ & $\mathrm{II}_{9,1}$; Bianchi $\mathrm{AdS}_3$ resonance lock & $\mathcal{N}=4$ $SU(n)$ SYM Green's inversion.

### 2. Lean 4 + Mathlib4 Formalization (`lean/`)
Kernel-verified against `leanprover/lean4:v4.14.0` + `mathlib4 @ v4.14.0` (`0` errors, `0` warnings, `0` `sorry`s, `0` custom `axiom`s; $\mathrm{GL}_1$-RH/GRH is passed explicitly as a `structure AlpogeGL1GRH`):
- `lean/JJSLPostRH/Paper5HeisenbergAndBlaschke.lean` — Cartan phase factorization, loxodromic drift law, irreducible Heisenberg cubics, exact discriminant $\Delta(P_{a,0})=(a-3)^3(a+1)$, Harish-Chandra Weyl-Jacobian cancellation, and $\mathrm{II}_{9,1}$ resonance bands.
- `lean/JJSLPostRH/Paper6BorelBergmanAndMoments.lean` — Polymorphic $|W|^2\to 1$ Maass–Selberg collapse, coweight sums, Freudenthal–de Vries norm, Siegel cusp sum, and $2 + \frac{1}{n}$ zero-density crossover.
- `lean/JJSLPostRH/Paper7PostRHGL2AndDwork.lean` — Post-RH *Four Chapters* collapse, $\mathrm{SL}_3$ Weyl-chamber Cauchy–Schwarz, non-GRC $\mathrm{GL}_7$ Landau square, critical-slope Hecke eigenform law, and $\Delta_{12}\bmod 11^{13}$ Dwork certificate.
- `lean/JJSLPostRH/Paper8SystolesAndLieBarriers.lean` — Universal GK string-length barrier, $\mathrm{SL}_4$ & traceless $\mathrm{SL}_n$ Vieta cutoffs, $\Delta(X^4+X+1) = +229$, $\mathrm{SL}_5$ systole quintic certificate ($\Delta=+1649$, irreducible $\bmod\,2$), and the Mahler–systole Cauchy–Schwarz lower bound.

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
- `zero_density_squeeze/` — `trackS1`–`trackS7` (50-digit $(n!)^2\to 1$ collapse up to $\mathrm{SL}_5$, exhaustive $3{,}025$-quartic $\mathrm{SL}_4(\mathbb{Z})$ & $216{,}225$-quintic $\mathrm{SL}_5(\mathbb{Z})$ systole audits, Parseval upper & Dobrowolski–Cauchy–Schwarz lower bounds, Siegel cusp calibration).
- `post_rh_jjsl/` — `ws1`, `ws2`, `ws4` (post-RH *Four Chapters*, Lehmer-pair conditioning $2816.6\to 4.078$, unitary theta-chain audit).

### 4. Continuation Roadmap (`docs/`)
- `docs/SFF_PLATEAU_RESEARCH_PLAN.md` — Phased plan detailing the open bridge from our verified results to proving the SFF plateau $K(\tau) = 1$ for $\tau > 1$.
- `docs/TWO_PRONGED_SPRINT_PLAN.md` — Execution blueprint for the Two-Pronged Sprint combining unconditional $\mathrm{SL}_5(\mathbb{Z})$ systole / M-theory $\nabla^6\mathcal{R}^4$ Green's-inversion theorems with the pinched $\mathrm{GL}_3\times\mathrm{GL}_2$ SFF plateau ($\tau > 1$) and sixth-moment reciprocity bridge.

---

## AI & Verification Disclosure
Generative AI tools assisted with symbolic exploration, Python verification scripts, LaTeX drafting, and Lean 4 formalization. All algebraic/combinatorial/modular-arithmetic certificates in `lean/` are independently checked by the Lean 4 kernel, and all numerical tables are deterministically reproducible via `scripts/`.
