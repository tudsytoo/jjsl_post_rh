# Two-Pronged Research Sprint Plan: Unconditional Geometric/Holographic Wins & the Pinched $\mathrm{GL}_3\times\mathrm{GL}_2$ SFF Plateau Breakthrough

*(Self-contained technical execution plan building directly on Consolidated Papers A & B, `lean/JJSLPostRH`, and Phase 3 Explorations `dir1_step1`–`dir1_step6`.)*


**Progress:** [Exact degree-five certificate, sharp all-rank drift, and analytic checks](TWO_PRONGED_SPRINT_PROGRESS.md).

---

## 1. Strategic Architecture & Hypothesis Discipline

This sprint executes two parallel, synergistic tracks designed to maximize **immediate unconditional publication impact** (Prong 1) alongside **historic breakthrough upside in quantum chaos and analytic number theory** (Prong 2):

- **Prong 1 — Immediate Unconditional Wins (100% ZFC, Zero Unproved Inputs):**
  - **Workstream 1A (Pure Mathematics — Geometry & Mahler Theory):** Exact geodesic systole of $\mathrm{SL}_5(\mathbb{Z})$, irreducible parity oscillation across even/odd ranks, and the unconditional Dobrowolski–Cauchy–Schwarz lower bound proving why non-reciprocal trinomials ($O(n^{-1/2})$) beat fixed Salem numbers.
  - **Workstream 1B (Mathematical Physics — M-Theory / $\mathcal{N}=4$ SYM & Higher-Rank Chaos):** Explicit Weyl-cross-term-free Borel–Bergman Green's inversion for the $\nabla^6\mathcal{R}^4$ quadratic Eisenstein source $\mathcal{S}_3 = E_{\frac{3}{2}\varpi_1}^2$ on $\mathrm{SL}_3(\mathbb{Z})\backslash X_3$, paired with the all-rank $(n-1)$D flat-torus stationary-phase law for $n$-point Spectral Form Factors.
- **Prong 2 — Flagship Breakthrough Push (Quantum Chaos & Moments of $\zeta$):**
  - **Workstream 2A (Post-$\mathrm{GL}_1$-RH + Simple Zeros — SFF Plateau Past $\tau_H = 1$):** Close the asymptotic proof of the GUE Spectral Form Factor plateau $K(\tau) = 1$ on $1 < \tau < 2$ for Gonek's $J_{-1}$-weighted pair correlation via the $u_0 = -\frac{1}{3}T$ pinched $\mathrm{GL}_3\times\mathrm{GL}_2$ period, exploiting zero-free $\operatorname{Re}(s)=\frac{3}{4}$ background contours and Kwan's dual $\mathrm{GL}_2$ continuous main term.
  - **Workstream 2B (100% Unconditional — Sixth & Eighth Moment Bridge):** Cross-pollinate Paper A's $20$-coset $\mathrm{SL}_6(\mathbb{Z})$ ninth-order pole extractor ($c_9 = \frac{42}{9!}$) with Paper B's $\mathrm{GL}_3\leftrightarrow\mathrm{GL}_2$ spectral reciprocity to attack the $T^{1/4}$ long-element $w_0$ Kloosterman barrier of $\int_0^T|\zeta(\frac{1}{2}+it)|^6\,dt$ and audit the $n=4$ zero-density crossover ($A_4^* = \frac{9}{4} = 2.25 < \frac{30}{13}$).

### Strict Hypothesis & Verification Protocol
1. **Zero `sorry`s, Zero Custom `axiom`s:** Every new algebraic, root-theoretic, Diophantine, and exponent-balance theorem must compile cleanly in `lean/JJSLPostRH` (`leanprover/lean4:v4.14.0` + `mathlib4 @ v4.14.0`).
2. **Explicit `(U)` vs. `(Post-GL_1-RH)` Separation:** Unconditional theorems must never reference `AlpogeGL1GRH`. Any theorem using abelian $\mathrm{GL}_1$-RH/GRH must pass `AlpogeGL1GRH` (and, where needed for Gonek $J_{-1}$ residues, an explicit simple-zero hypothesis structure) as transparent parameters.
3. **Deterministic High-Precision Scorecards:** Every numerical table and asymptotic check must be backed by a deterministic `mpmath` ($\ge 50$ digits) script emitting a pass/fail `.json` scorecard.

```mermaid
flowchart TD
    Base["Established JJSLPostRH Base<br/>Papers A & B + Lean 4 (5702 targets) + Steps D1.1–D1.6"]
    Base --> P1["Prong 1: Immediate Unconditional Wins (100% ZFC)"]
    Base --> P2["Prong 2: Flagship Breakthrough Push"]

    P1 --> WS1A["WS 1A: SL_5(Z) Systole Parity<br/>& Mahler–Systole Lower Bound"]
    P1 --> WS1B["WS 1B: M-Theory R^4 Green's Source<br/>& All-Rank Flat-Torus SFF"]

    P2 --> WS2A["WS 2A: Gonek J_{-1} SFF Plateau (1 < tau < 2)<br/>Re=3/4 Contour + Kwan Dual Main Term"]
    P2 --> WS2B["WS 2B: Unconditional 6th/8th Moment<br/>20-Coset SL_6 + GL_3 x GL_2 Reciprocity"]

    WS1A --> OutA["Paper A Upgrade + Paper8SystolesAndLieBarriers.lean"]
    WS2B --> OutA
    WS1B --> OutB["Paper B Upgrade + Paper5/Paper6 Lean Modules"]
    WS2A --> OutB
```

---

## 2. Prong 1: Immediate Unconditional Wins (100% ZFC)

### Workstream 1A: Exact $\mathrm{SL}_5(\mathbb{Z})$ Geodesic Systole, Parity Oscillation, and the Mahler–Systole Law

#### Context & Mathematical Bottleneck
Theorem 6.1 of `papers/PaperA_Pure_Math/main.tex` proved the unconditional systole reversal $R_{\mathrm{sys}}(\mathrm{SL}_4(\mathbb{Z})) = 0.3373778035\dots < R_{\mathrm{sys}}(\mathrm{SL}_3(\mathbb{Z})) = 0.3443977364\dots$ using naive $\ell^\infty$ Vieta bounds $|c_k| \le \binom{4}{k} e^{k B}$, along with the trinomial upper bound $R_{\mathrm{sys}}(\mathrm{SL}_n(\mathbb{Z})) \le (\frac{\pi}{2\sqrt{3}} + o(1))n^{-1/2}$. In degree $n = 5$, naive $\ell^\infty$ Vieta bounds at $B = 0.42$ yield $\binom{5}{4}e^{4B} = 26$ and $\binom{5}{3}e^{3B} = 35$, inflating the search box to $\sim 6.5\times 10^6$ polynomials, and Paper A currently lacks a matching asymptotic lower bound on $R_{\mathrm{sys}}(\mathrm{SL}_n(\mathbb{Z}))$.

#### Concrete Technical Tasks
1. **Task 1A.1 — Traceless Coweight Cauchy–Schwarz Vieta Cutoff (28$\times$ Search Reduction):**
   - For $\gamma \in \mathrm{SL}_n(\mathbb{Z})$ with $x_i = \log|\lambda_i|$ satisfying $\sum_{i=1}^n x_i = 0$ and $\sum_{i=1}^n x_i^2 = R(\gamma)^2 \le B^2$, project any $k$-subset sum onto the traceless hyperplane $v_I = \sum_{i\in I} e_i - \frac{k}{n}\sum_{i=1}^n e_i$ ($\|v_I\|_2 = \sqrt{\frac{k(n-k)}{n}}$) to prove:
     $$\left|\sum_{i\in I}\log|\lambda_i|\right| \;\le\; \sqrt{\frac{k(n-k)}{n}}\,B \quad\Longrightarrow\quad |c_{n-k}| \;\le\; \left\lfloor \binom{n}{k}\exp\!\left(\sqrt{\frac{k(n-k)}{n}}\,B\right)\right\rfloor.$$
   - At $n = 5$ on $P(X) = X^5 + c_4 X^4 + c_3 X^3 + c_2 X^2 + c_1 X - 1 \in \mathrm{SL}_5(\mathbb{Z})$ with $B = 0.42$ (comfortably above both $R_{\mathrm{sys}}(\mathrm{SL}_4) = 0.3374$ and $R(X^5 - X - 1)$), this tightens the box to $|c_4|, |c_1| \le 7$ and $|c_3|, |c_2| \le 15$: **exactly $15 \times 31 \times 31 \times 15 = 216{,}225$ integer quintics**.
2. **Task 1A.2 — Exhaustive $\mathrm{SL}_5(\mathbb{Z})$ Systole Certificate & Parity Oscillation Theorem:**
   - Run exact $\mathbb{Z}[X]$ squarefree/irreducibility filtering and $50$-digit Newton–Aberth root evaluation across all $216{,}225$ quintics (exploiting reciprocal duality $P^*(X) = -X^5 P(1/X)$, $(c_4, c_3, c_2, c_1) \leftrightarrow (-c_1, -c_2, -c_3, -c_4)$).
   - Determine both the global non-unipotent/non-elliptic systole $R_{\mathrm{sys}}(\mathrm{SL}_5(\mathbb{Z}))$ (bounded above by the reducible block embedding $(X-1)(X^4+X+1)$ at $0.3373778\dots$) and the **irreducible quintic systole** $R_{\mathrm{irr}}(\mathrm{SL}_5(\mathbb{Z}))$, testing whether the mandatory real root $\lambda_1 \in \mathbb{R}\setminus\{\pm 1\}$ in odd rank forces $R_{\mathrm{irr}}(\mathrm{SL}_5) > R_{\mathrm{irr}}(\mathrm{SL}_4)$ (**even/odd rank parity oscillation**).
3. **Task 1A.3 — Dobrowolski–Cauchy–Schwarz Lower Bound & Non-Reciprocal Dominance:**
   - Prove via $\ell^1$-$\ell^2$ Cauchy–Schwarz on $(|\log|\lambda_1||,\dots,|\log|\lambda_n||)$ that for every $P \in \mathbb{Z}[X]$ of degree $n$ with Mahler measure $M(P) = \exp(\frac{1}{2}\sum_{i=1}^n|\log|\lambda_i||)$:
     $$R(P) \;=\; \left(\sum_{i=1}^n (\log|\lambda_i|)^2\right)^{1/2} \;\ge\; \frac{2}{\sqrt{n}}\,\log M(P).$$
   - Combine with Voutier's effective Dobrowolski bound $\log M(P) \ge \frac{1}{4}\left(\frac{\log\log n}{\log n}\right)^3$ ($n \ge 3$) to prove unconditionally that $R_{\mathrm{sys}}(\mathrm{SL}_n(\mathbb{Z})) \ge \frac{1}{2\sqrt{n}}\left(\frac{\log\log n}{\log n}\right)^3$, and strictly $R_{\mathrm{sys}}(\mathrm{SL}_n(\mathbb{Z})) = \Theta(n^{-1/2})$ under Lehmer's conjecture—explaining geometrically why $2$-root Salem polynomials ($R(P_{\mathrm{Salem}}) = \sqrt{2}\log\lambda_1 \ge 0.2296168\dots$ under Lehmer) are overtaken for all $n \ge 16$ by non-reciprocal polynomials that equidistribute $O(1)$ Mahler measure across all $n$ roots.

#### Deliverables (WS 1A)
- **Python Engine:** `scripts/zero_density_squeeze/trackS7_sl5_systole_and_mahler_lower_bound.py` + `.json` scorecard.
- **Lean 4 Formalization (`lean/JJSLPostRH/Paper8SystolesAndLieBarriers.lean`):**
  - `sln_traceless_subset_vieta_bound` (traceless Cauchy–Schwarz bound $|\sum_{i\in I} x_i|^2 \le \frac{k(n-k)}{n}\sum_{i=1}^n x_i^2$);
  - `mahler_l2_systole_lower_bound` ($4(\log M)^2 \le n\,R(P)^2$);
  - `sl5_irr_systole_quintic_disc` (exact discriminant & root-free unit check of the winning irreducible quintic).
- **Manuscript Target:** Section 6 of `papers/PaperA_Pure_Math/main.tex`.

---

### Workstream 1B: Explicit M-Theory $\nabla^6\mathcal{R}^4$ Green's Inversion & All-Rank Flat-Torus SFF Law

#### Context & Mathematical Bottleneck
Theorem 7.1(2) of `papers/PaperB_Math_Physics/main.tex` established an abstract Weyl-cross-term-free Green's inversion on $\mathrm{SL}_n(\mathbb{Z})\backslash X_n$ by projecting $(\Delta_{X_n} - \mu_0)\mathcal{E}_n = -\mathcal{S}_n$ onto the Borel–Bergman zero-ray waves $\Psi^{(n)}_r = \Lambda^{T_{\mathrm{tr}}}E_{B_n}(\cdot; w_r\rho_{B_n})$. To make this immediately impactful in string amplitudes and $\mathcal{N}=4$ SYM, it needs a **worked, quantitative physical calculation** on a flagship inhomogeneous coupling equation, alongside the all-rank extension of Theorem 3.1's flat-torus Heisenberg switch.

#### Concrete Technical Tasks
1. **Task 1B.1 — Exact Spectral Residue of the $\nabla^6\mathcal{R}^4$ Source on $\mathrm{SL}_3(\mathbb{Z})\backslash X_3$:**
   - Consider the Green–Miller–Russo–Vanhove inhomogeneous Laplace equation on $\mathrm{SL}_3(\mathbb{Z})\backslash X_3$ governing the Type IIB / $11$D supergravity on $T^3$ $\nabla^6\mathcal{R}^4$ coupling:
     $$(\Delta_{X_3} - 12)\,\mathcal{E}_{(0,1)}(g) \;=\; -\mathcal{S}_3(g), \qquad \mathcal{S}_3(g) \;=\; \big(E_{P_{2,1}}(g; \tfrac{3}{2}\varpi_1)\big)^2 \quad (\text{suitably cusp-regularized at } T_{\mathrm{tr}}(M)).$$
   - Project onto $\Psi^{(3)}_r = \Lambda^{T_{\mathrm{tr}}(M)}E_{B_3}(\cdot; w_r\rho_{B_3})$ ($w_r = 1 - \bar{\rho}_r$) using the exterior-wedge Siegel cutoff $T_{\mathrm{tr}}(M) = (\log M)\varpi_2^\vee + C_3\rho_{B_3}^\vee$ ($\tau_3 = \log M$).
   - Verify to $50$ digits that: (i) all $35$ non-identity Arthur cross-terms in $\|\Psi^{(3)}_r\|_{L^2}^2$ vanish unconditionally; (ii) the spectral resolvent denominator $12 - 2(1 - \bar{w}_r^2)$ is strictly bounded away from zero for every nontrivial $\zeta$-zero in $0 < \operatorname{Re}(\rho_r) < 1$ (unconditionally, since $\operatorname{Im}(w_r^2) = 2(1-\beta_r)\gamma_r \neq 0$ whenever $\beta_r \neq 1$, and on $\beta_r = \frac{1}{2}$ the denominator is $12 - \frac{3}{2} + 2\gamma_r^2 - 2i\gamma_r \neq 0$!); and (iii) evaluate the exact constant-term + Whittaker Rankin–Selberg overlap of $\langle\mathcal{S}_3, \Psi^{(3)}_r\rangle$ for the first $10$ Riemann zeros.
2. **Task 1B.2 — All-Rank $(n-1)$D Totally Real Flats & $n$-Point SFF Switch:**
   - Construct the explicit rank-$(n-1)$ Liouville-sharp polynomial family $P^{(n)}_m(X) \in \mathrm{SL}_n(\mathbb{Z})$ ($n \ge 3$) whose $(n-2)$ intermediate log-eigenvalues sit within $O(m^{-1/(n-2)})$ of $0$ while $\xi_\Delta = \frac{1}{2}(h_1 - h_n) = \log m + O(1)$, establishing the exact stationary-phase threshold $\tau_H^{(n)}$ at which $(n-1)$-dimensional compact flat tori switch on in higher-rank $n$-point spectral correlators.

#### Deliverables (WS 1B)
- **Python Engine:** `scripts/directions_BCD_completion/dirD2_mtheory_r4_greens_and_rank_n_flats.py` + `.json` scorecard.
- **Lean 4 Formalization (`lean/JJSLPostRH/Paper6BorelBergmanAndMoments.lean`):**
  - `sym_greens_denominator_ne_zero` (unconditional non-vanishing of $\mu_0 - \frac{n(n^2-1)}{12}(1 - w_r^2)$ for all $\mu_0 \in \mathbb{R}$ and $0 < \beta_r < 1, \gamma_r \neq 0$).
- **Manuscript Target:** Sections 3 & 7 of `papers/PaperB_Math_Physics/main.tex`.

---

## 3. Prong 2: Flagship Breakthrough Push (Quantum Chaos & Higher Moments)

### Workstream 2A: Proving the Gonek $J_{-1}$ SFF Plateau $K(\tau) = 1$ ($1 < \tau < 2$) via Pinched $\mathrm{GL}_3\times\mathrm{GL}_2$ Reciprocity

#### Context & Mathematical Bottleneck
In `scripts/phase3_explorations/dir1_step3_4_strata_and_residues.py` and `dir1_step5_6_double_residue_gonek.py` (formalized in `lean/JJSLPostRH/Paper5HeisenbergAndBlaschke.lean`), twisting the $\mathrm{GL}_3\times\mathrm{GL}_2$ Rankin–Selberg period to $u_0 = -\frac{1}{3}T$ already proved:
1. Cuspidal $\mathrm{SL}_3(\mathbb{Z})$ collapse $O(T^5) \to O(T^1)$ and conductor drop $C_{\mathrm{eff}}: T^6 \to T^2$;
2. Maximal-parabolic $P_{2,1}$ Maass stratum collapse $O(T^3\log T) \to O(1)$;
3. Dual $\mathrm{SL}_2(\mathbb{Z})$ cutoff $\kappa_{\mathrm{dual}} \asymp T^{1-\tau/2}$ (zero active dual Maass forms once $\tau > 2(1 - \frac{\log\kappa_1}{\log T})$, and $O(T^{2-\tau}) = o(T)$ forms across $1 < \tau < 2$);
4. Opposite contour shift $(\operatorname{Im} z_1, \operatorname{Im} z_2) = (-\frac{3}{4}, +\frac{3}{4})$ extracting pure off-diagonal Gonek $J_{-1}$ residues $[\Lambda'_{\mathbb{Q}}(\frac{1}{2}+i\gamma_j)\Lambda'_{\mathbb{Q}}(\frac{1}{2}-i\gamma_k)]^{-1}$ while identically annihilating diagonal self-pairs $\gamma_j = \gamma_k$ via $\Lambda_{\mathbb{Q}}(0)^{-1} = 0$.

Only **two analytic steps (D1.7 and D1.8)** remain between our verified double-residue identity and a complete theorem for the Gonek-weighted SFF plateau past $\tau_H = 1$.

#### Concrete Technical Tasks
1. **Task 2A.1 (Step D1.7) — Zero-Free $\operatorname{Re}(s)=\frac{3}{4}$ Background Contour Bound:**
   - On the shifted background lines $z_1 = x_1 - \frac{3}{4}i$ and $z_2 = x_2 + \frac{3}{4}i$, track all six Langlands–Shahidi Plancherel arguments:
     - $1 + iz_1 = \frac{7}{4} + ix_1$ and $1 - iz_2 = \frac{7}{4} - ix_2$ lie in the absolute Euler-product half-plane $\operatorname{Re}(s) = \frac{7}{4} > 1$, where $|\zeta(\frac{7}{4}\pm ix)|^{-1} \le \frac{\zeta(7/4)}{\zeta(7/2)} = O(1)$;
     - $1 - iz_1 = \frac{1}{4} - ix_1$ and $1 + iz_2 = \frac{1}{4} + ix_2$ reflect by $\Lambda_{\mathbb{Q}}(s) = \Lambda_{\mathbb{Q}}(1-s)$ onto $\operatorname{Re}(1-s) = \frac{3}{4} > \frac{1}{2}$! Under `AlpogeGL1GRH`, $\zeta(s)$ has **zero** singularities on $\operatorname{Re}(s) = \frac{3}{4}$ and obeys the classical RH Lindelöf bound $|\zeta(\frac{3}{4}+it)|^{-1} \ll \exp(C\sqrt{\log(|t|+2)}/\log\log(|t|+3)) \ll_\epsilon (|t|+2)^\epsilon$—completely avoiding any unproven lower bounds on $|\zeta'(\frac{1}{2}+i\gamma_n)|$ along the background contour;
     - $1 \pm i(z_1 - z_2) = 1 \pm \frac{3}{2} \pm i(x_1 - x_2)$ evaluates at $\operatorname{Re} = \frac{5}{2}$ (Euler product $O(1)$) and $\operatorname{Re} = -\frac{1}{2} \leftrightarrow \frac{3}{2}$ (also Euler product $O(1)$!).
   - Combine these $O(T^\epsilon)$ zeta bounds with the exact Stirling Gamma exponent on the shifted lines ($x_1, x_2 \approx T$, $|x_1 - x_2| \lesssim K\sqrt{\log T}$) to prove both analytically and numerically that the shifted background integral is $O_\epsilon(T^{-1/2+\epsilon})$ relative to the $B_3$ polar + Gonek residue channel.
2. **Task 2A.2 (Step D1.8) — Matching Kwan's Dual $\mathrm{GL}_2$ Continuous Main Term & Short-Sum Dispersion:**
   - **Sub-regime I (Gap-Buffered Plateau $2 - \frac{2\log\kappa_1}{\log T} < \tau < 2$):** With zero active dual $\mathrm{SL}_2(\mathbb{Z})$ Maass cusp forms ($\kappa_{\mathrm{dual}} < \kappa_1 = 9.533695\dots$), evaluate Kwan's explicit dual $\mathrm{GL}_2$ continuous + degenerate Whittaker main term twisted by $M = T^\tau$ and verify to high precision that subtracting the $j \in \{1,2\}$ primal polar divisors yields the $\tau$-independent GUE plateau constant for the Gonek $J_{-1}$ sum.
   - **Sub-regime II (Immediate Post-Heisenberg Bridge $1 < \tau \le 2 - \frac{2\log\kappa_1}{\log T}$):** Apply the Deshouillers–Iwaniec / Jutila–Motohashi spectral large sieve to the short dual sum over $\kappa_m \le T^{1-\tau/2}$ ($O(T^{2-\tau})$ forms) averaged over the macroscopic energy window $T \in [T_0, T_0 + L]$ ($L \asymp T_0^\eta$), quantifying the exact $\eta(\tau)$ window needed for $o(1)$ error all the way down to $\tau = 1^+$.

#### Deliverables (WS 2A)
- **Python Engine:** `scripts/phase3_explorations/dir1_step7_8_shifted_contour_and_dual_main_term.py` + `.json` scorecard.
- **Lean 4 Formalization (`lean/JJSLPostRH/Paper5HeisenbergAndBlaschke.lean`):**
  - `b3_shifted_contour_zero_free_abscissa` (verifying that at $\operatorname{Im}(z_1) = -\frac{3}{4}, \operatorname{Im}(z_2) = +\frac{3}{4}$, all six Plancherel factors reflect into $\operatorname{Re}(s) \in \{\frac{3}{4}, \frac{3}{2}, \frac{7}{4}, \frac{5}{2}\} \subset (\frac{1}{2}, \infty)$—100% zero-free under `AlpogeGL1GRH`!);
  - `dual_gl2_short_sum_saving` ($2 - \tau < 1$ for all $\tau > 1$).
- **Manuscript Target:** Main Theorem upgrade in Section 4 of `papers/PaperB_Math_Physics/main.tex` and update to `docs/SFF_PLATEAU_RESEARCH_PLAN.md`.

---

### Workstream 2B: Unconditional Sixth/Eighth Moment Bridge via $20$-Coset $\mathrm{SL}_6$ + $\mathrm{GL}_3\times\mathrm{GL}_2$ Reciprocity

#### Context & Mathematical Bottleneck
Theorem 4.3 of `papers/PaperA_Pure_Math/main.tex` (`dirD_sixth_moment_s6_and_ads3_sym_bootstrap.py`) unconditionally cancels all nine polar orders $\epsilon^{-9},\dots,\epsilon^{-1}$ in the $\binom{6}{3}=20$-coset $S_6/(S_3\times S_3)$ Weyl-shift sum to extract $c_9 = \frac{42}{9!}$, isolating a $T^{1/4}$ subconvexity deficit in the $\mathrm{SL}_3(\mathbb{Z})$ long-element $w_0$ Kloosterman sum $S_{w_0}(m,n; D_1, D_2)$ at $m,n \asymp T^{3/2}$.

#### Concrete Technical Tasks
1. **Task 2B.1 — $\mathrm{GL}_3\times\mathrm{GL}_2$ Spectral Reciprocity Formulation of the $20$-Coset Sixth Moment:**
   - Realize $|\zeta(\frac{1}{2}+it)|^6$ directly as the untwisted/unpinched $\mathrm{GL}_3\times\mathrm{GL}_2$ period pairing the $3$-parameter Borel Eisenstein series $E_{B_3}(g; \nu(\alpha_1,\alpha_2,\alpha_3))$ against $|E_{B_2}(g; \frac{1}{2}+it)|^2$ on $\mathrm{SL}_2(\mathbb{Z})\backslash\mathbb{H} \hookrightarrow \mathrm{SL}_3(\mathbb{Z})\backslash X_3$.
   - Track the exact archimedean conductor ($T^4$ vs. $T^6$) under Kwan's Eisenstein reciprocity formula ([arXiv:2310.09419](https://arxiv.org/abs/2310.09419) / *J. Inst. Math. Jussieu* 2026) and determine the dual $\mathrm{GL}_2$ spectral cutoff $\kappa_{\mathrm{dual}}$, testing whether combining the $20$-coset polar regularization with Petrow–Young cubic-moment bounds narrows or closes the $T^{1/4}$ gap unconditionally (or yields a sharpened unconditional fractional moment / short-interval sixth-moment bound).
2. **Task 2B.2 — Rung-$4$ ($A_4^* = 2.25$) vs. Guth–Maynard ($30/13 \approx 2.3077$) Zero-Density Audit:**
   - Using Theorem 4.2 (`gln_squeeze_peak_slope`), formalize and tabulate the exact abscissa interval around $\sigma_{\mathrm{cross}}(4) = \frac{7}{9}$ where an eighth-moment ($n=4$) input $M_4(T) \ll T^{1+\epsilon}$ pushes the zero-density exponent strictly below both Ingham's $\frac{3}{2-\sigma}$ and Guth–Maynard's $\frac{30(1-\sigma)}{13}$ ($2 + \frac{1}{4} = \frac{9}{4} < \frac{30}{13}$).

#### Deliverables (WS 2B)
- **Python Engine:** `scripts/directions_BCD_completion/dirD3_sixth_moment_gl3_gl2_reciprocity.py` + `.json` scorecard.
- **Lean 4 Formalization (`lean/JJSLPostRH/Paper6BorelBergmanAndMoments.lean`):**
  - `rung4_beats_guth_maynard_slope` ($2 + \frac{1}{4} < \frac{30}{13}$ at $\sigma_{\mathrm{cross}}(4) = \frac{7}{9}$).
- **Manuscript Target:** Section 4 of `papers/PaperA_Pure_Math/main.tex`.

---

## 4. Phased Execution Schedule & Verification Gates

| Sprint Milestone | Workstream | Primary Code & Lean Targets | Gate / Acceptance Criterion |
| :---: | :--- | :--- | :--- |
| **Milestone 1** *(Fast Unconditional Geometry Win)* | **WS 1A** | `trackS7_sl5_systole_and_mahler_lower_bound.py`<br/>`Paper8SystolesAndLieBarriers.lean` | Complete $216{,}225$-quintic $50$-digit audit of $\mathrm{SL}_5(\mathbb{Z})$; `lake build` verifies `sln_traceless_subset_vieta_bound` & `mahler_l2_systole_lower_bound` (`0` `sorry`s) |
| **Milestone 2** *(Unconditional String/SYM Win)* | **WS 1B** | `dirD2_mtheory_r4_greens_and_rank_n_flats.py`<br/>`Paper6BorelBergmanAndMoments.lean` | $50$-digit verification of $\nabla^6\mathcal{R}^4$ Borel–Bergman Green's overlap + rank-$n$ Liouville flat-torus law; `sym_greens_denominator_ne_zero` verified in Lean 4 |
| **Milestone 3** *(Flagship SFF Plateau Closure)* | **WS 2A** | `dir1_step7_8_shifted_contour_and_dual_main_term.py`<br/>`Paper5HeisenbergAndBlaschke.lean` | Prove & verify $O_\epsilon(T^{-1/2+\epsilon})$ decay of $\operatorname{Im}(z)=\mp\frac{3}{4}$ ($\operatorname{Re}\in\{\frac{3}{4},\frac{3}{2},\frac{7}{4},\frac{5}{2}\}$) contour + match Kwan's dual continuous main term on $1 < \tau < 2$; `b3_shifted_contour_zero_free_abscissa` verified in Lean 4 |
| **Milestone 4** *(Sixth/Eighth Moment Bridge & Paper Consolidation)* | **WS 2B + Papers A/B** | `dirD3_sixth_moment_gl3_gl2_reciprocity.py`<br/>`PaperA_Pure_Math/main.tex`, `PaperB_Math_Physics/main.tex` | Dual $\mathrm{GL}_2$ saddle audit for $20$-coset sixth moment + `rung4_beats_guth_maynard_slope` in Lean 4 + full LaTeX compilation (`pdflatex`) of Papers A & B with zero warnings |

---

## 5. Definition of Done

The Two-Pronged Sprint is complete when:
1. All four Python verification scripts (`trackS7`, `dirD2`, `dir1_step7_8`, `dirD3`) run deterministically from clean checkout and output `"status": "PASS"` JSON scorecards;
2. `cd lean && lake build` succeeds with `0` errors, `0` warnings, `0` `sorry`s, and `0` custom `axiom`s;
3. Both `papers/PaperA_Pure_Math/main.pdf` and `papers/PaperB_Math_Physics/main.pdf` are rebuilt cleanly incorporating the new theorems and numerical tables; and
4. All commits are pushed cleanly to `origin/main`.
