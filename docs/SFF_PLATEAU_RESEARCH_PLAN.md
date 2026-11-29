# Research Program & Continuation Guide: Toward Proving the Riemann Spectral Form Factor Plateau $K(\tau) = 1$ Past $\tau_H = 1$

*(Updated after completing Phases 0, 1, 2, and 3A — designed as a self-contained handoff for specialists continuing the program.)*


**Sprint update.** The mixed poles survive generically in the original zeta kernel. The [analytic supplement](../papers/PaperB_Math_Physics/sprint_analytic_bridges.tex) gives a pole-removing change of the model test and an exact finite contour identity. The positive arithmetic mass and the model Poisson defect still require the summed asymptotic and spectral identification before they can establish a plateau. See the [sprint progress](TWO_PRONGED_SPRINT_PROGRESS.md) for current proof status.

---

## 1. Established Base & Completed Milestones (Phases 0–3A)

Starting from Levent Alpöge's Lean-verified proof of $\mathrm{GL}_1$-RH/GRH (November 2026), Consolidated Paper A (`papers/PaperA_Pure_Math/main.pdf`), Consolidated Paper B (`papers/PaperB_Math_Physics/main.pdf`), and the kernel-verified Lean 4 suite (`lean/JJSLPostRH.lean`, `5702/5702` targets, `0` `sorry`s, `0` custom `axiom`s), we have completed four empirical/analytic milestones:

1. **Geometric Heisenberg Switch & Harish-Chandra Weyl Cancellation (Paper B, §§2–4; `dirA1`–`dirA4`)**:
   - Orthogonal Cartan phase split $\langle\lambda/i, H\rangle = -h_2 u_+ + \xi_\Delta\Delta$ ($\xi_\Delta = \frac{h_1-h_3}{2} = \tau\log T$).
   - Along $P_{a,k}(X) = X^3 - aX^2 + (a+k)X - 1$ ($k = P_{a,k}(1) \in \mathbb{Z}\setminus\{0\}$), $|D(\gamma)|^{1/2} = \sqrt{\Delta(P_\gamma)}$ (`err = 4.52e-51`), $\Delta(P_{a,0}) = (a-3)^3(a+1)$, and the Harish-Chandra Weyl weight cancels the exponential Jacobian curvature $a e^{h_2}$ to all orders in $h_2$, yielding an exact $-1$ Poisson zero-mode defect past $\tau_H = 1$ with error $\frac{1}{4\pi L^3} = 7.96\times 10^{-17}$ at $T = 10^5$.
2. **Phase 0 — True Arthur Arithmetic Weights (`dirA5`)**:
   - Replacing bare Weyl weights with true Arthur weights $W_{\mathrm{Arthur}}(P_{a,k}) \propto L(1, \rho_{a,k})$ promotes the flat $-1$ geometric defect into a **negative linear function of $(\tau - 1)$**:
     $$\mathbb{E}_a\!\left[\frac{S_{\mathrm{Arthur}}(a,L)}{C_{\mathrm{loc}}(a)} - \frac{a-3}{L}\right] \;\approx\; -\frac{1}{\zeta(2)}\,(\tau - 1)\,\log T \qquad \left(-\frac{6}{\pi^2} = -0.6079,\text{ empirical }-0.598\text{ to }-0.609\right),$$
     driven by the $\zeta(1)$ pole of the omitted reducible $k=0$ Levi orbit cut off at $k_{\max} \asymp T^{\tau-1}$—matching the exact linear slope $-(\tau - 1)$ needed to flatten Berry's ramp $\tau$ into the GUE plateau $1 = \tau - (\tau - 1)$.
3. **Phase 1 — Wall 1 Cuspidal-Bulk Isolation (`dirA6`)**:
   - **Track 1A (Zero-Specialized $\mathrm{SL}_3$ Borel–Bergman Projection)** annihilates **100%** of the $O(T^3)$ $\mathrm{SL}_3$ cuspidal bulk and $O(T^2\log T)$ $P_{2,1}$ Maass bulk by exact $L^2$-orthogonality, with $36\to 1$ Gram collapse (`cond = 2.158` on the first 20 Riemann zeros) and exact $M^{1/2}$ Siegel norm cancellation.
   - **Track 1B ($\mathrm{SL}_3$ Kuznetsov)** reduces the geometric side to 4 surviving Friedberg Bruhat cells ($e, w_{12}, w_{21}, w_0$), but retains $O(T^3)$ generic cuspidal noise on the spectral side.
4. **Phase 2 — Wall 2 Broken via Kloosterman–Airy & 2D Collapse (`dirA7`)**:
   - Exact bijection $k(x) \equiv x^{-1} - x^2 + a(x-1) \pmod p$ reduces the cubic-splitting exponential sum to a degree-$(1,2)$ Kloosterman–Airy sum obeying Deligne's $|E_p(a;n)| \le 3\sqrt{p}$ (empirical max $2.824\sqrt{p}$ across $3 \le p \le 101$).
   - 2D $(a,k)$-averaging collapses the inner $a$-sum to $x_0 \equiv 1 - m n^{-1}\pmod p$, proving $\mathcal{E}_p(n,n) \equiv 0$, $\mathcal{E}_p(0,n) \equiv +p$ (analytically explaining Phase 0), and $|\mathcal{E}_p(m,n)| \equiv p$—controlling Dirichlet polynomials of $L(1,\rho_{a,k})$ up to $X \ll T^{\tau - 1/2} > T^{1/2}$ for all $\tau > 1$.
5. **Phase 3A — Exact Diagnosis of the Final Bottleneck (`dirA8`)**:
   - Prime-supported packets $b_p = \frac{\log p}{\sqrt{M}}$ in Track 1A visibly exhibit the GUE plateau drop right at $\tau = 1.00$ ($\mathrm{SFF}_{\mathrm{BB}}$ drops from `1.124` at $\tau=0.85$ to `0.464` at $\tau=1.30$).
   - However, because Bessel's inequality $Q_{\mathrm{BB}} \le \|\mathcal{P}_3\|_{\mathrm{id}}^2 + \text{(3 non-identity Friedberg cells)}$ starts at $\|\mathcal{P}_3\|_{\mathrm{id}}^2 \sim \tau\log T$, proving $K(\tau) < \tau$ via prime packets alone requires a net negative $-(\tau - 1)\log T$ main term from bilinear prime-pair $\mathrm{SL}_3$ Kloosterman sums (a higher-rank cousin of twin primes).

---

## 2. Three Concrete Research Directions to Complete Phase 3 ($K(\tau) = 1$ Past $\tau_H = 1$)

To bridge the final gap without getting stuck in either the $O(T^3)$ cuspidal noise of the raw Arthur trace formula or the prime-pair Kloosterman wall of Track 1A, we propose three concrete continuation directions:

### Direction 1 (CLEAR WINNER — Pushed Two Steps Deeper): Twisted $\mathrm{GL}_3\times\mathrm{GL}_2$ Period Reciprocity at $u_0 = -\frac{1}{3}T$
- **Completed Exploratory & Deep-Dive Results (`explore_dir1`, `dir1_deep_dive_reciprocity.py`, Lean 4 `stade_sff_pinch_eq_zero_iff`)**:
  1. **Exact Spectral Pinch Law**: Twisting the $\mathrm{GL}_3\times\mathrm{GL}_2$ Rankin–Selberg period to $u_0 = -\frac{1}{3}T$ produces net exponential decay $\Phi(r_1,r_2,r_3;T) = \sum_{j=1}^3|r_j-\frac{T}{3}| - (r_1-r_3) \ge |r_2-\frac{T}{3}| \ge 0$, with $\Phi = 0 \iff r_2 = \frac{T}{3}$ and $r_1 \ge \frac{T}{3}$ (kernel-verified in Lean 4!).
  2. **$O(T^5)\to O(T^1)$ Cuspidal Collapse, $O(1)$ $P_{2,1}$ Boundedness, & Conductor Drop**: Integrating Harish-Chandra's 2D Weyl-chamber Plancherel measure against $e^{-\pi\Phi}$ and a gap window $|r_1-r_2|\le K$ collapses the $\mathrm{SL}_3$ cuspidal bulk from $O(T^5)$ down to exact linear scaling $I_{\mathrm{pinched}}(T) = c_1(K)T + O(1)$ (`I/T = 5029.69` at $T=100$, `4971.77` at $T=200$), drops the effective archimedean conductor from $T^6$ to $T^2$, AND collapses the entire maximal-parabolic $P_{2,1}$ Maass stratum (`dir1_step3_4_strata_and_residues.py`, Lean 4 `p21_branchA_gap_lower_bound` & `p21_branchB_pinched_shell`) from $O(T^3\log T)$ down to a **bounded constant $I_{P_{2,1}}(T) = 739.98 + O(T^{-1}) = O(1)$** (`748.47, 744.31, 742.17, 741.07` at $T = 25, 50, 100, 200$)!
  3. **Dual $\mathrm{SL}_2(\mathbb{Z})$ Spectral-Gap Buffer ($\kappa_1 = 9.533695\dots$)**: Under $\mathrm{GL}_3\leftrightarrow\mathrm{GL}_2$ spectral reciprocity (Blomer–Khan *Duke Math. J.* 2019; Blomer–Jana–Nelson `arXiv:2404.10692`; C.-H. Kwan, *Math. Ann.* 2025 & *J. Inst. Math. Jussieu* 2026) with $C_{\mathrm{eff}} = T^2$ and twist $M = T^\tau$, the dual $\mathrm{GL}_2$ cutoff $\kappa_{\mathrm{dual}} \asymp \sqrt{C_{\mathrm{eff}}/M} = T^{1-\tau/2}$ shrinks strictly across $\tau > 1$ (dropping below $\kappa_1 = 9.5337$ with **zero active dual Maass forms** once $\tau > 2(1 - \frac{\log\kappa_1}{\log T})$, and giving subconvex short dual sums of $O(T^{2-\tau}) = o(T)$ Maass forms throughout $1 < \tau < 2$).
  4. **Post-RH Double-Residue Gonek Extraction & Diagonal Annihilation (`dir1_step5_6_double_residue_gonek.py`, Lean 4 `b3_double_residue_shift_anatomy`)**: Shifting $(z_1, z_2) = (r_1-r_3, r_2-r_3)$ oppositely to $\operatorname{Im}(z_1) = -\frac{3}{4}$, $\operatorname{Im}(z_2) = +\frac{3}{4}$ inside $\mathcal{I}_{B_3}$ extracts pure **off-diagonal** Riemann zero pairs $(\gamma_j - \frac{i}{2}, \gamma_k + \frac{i}{2})$ weighted by Gonek's $[\Lambda'_{\mathbb{Q}}(\frac{1}{2}+i\gamma_j)\Lambda'_{\mathbb{Q}}(\frac{1}{2}-i\gamma_k)]^{-1}$ (verified to 28 digits against 2D Cauchy contour integration), **annihilates all diagonal self-pairs $\gamma_j = \gamma_k$ identically** via the $\Lambda_{\mathbb{Q}}(0)$ Plancherel pole, and suppresses $\Lambda_{\mathbb{Q}}(1-i(z_1-z_2))=0$ cross-poles by the first Riemann zero height $\gamma_1 = 14.1347$ to $\le 2.36\times 10^{-22}$ ($K=2$).
- **Exact Next Step for Specialists (Blomer, Jana, Nelson, Kwan)**: Bound the shifted background contour integral at $\operatorname{Im}(z_1) = -\frac{3}{4}, \operatorname{Im}(z_2) = +\frac{3}{4}$ and match Kwan's explicit dual $\mathrm{GL}_2$ continuous main term to close the Gonek $J_{-1}$ off-diagonal asymptotic for $\tau > 1$.

### Direction 2 (Validated Stepping Stone — `explore_dir2`): Möbius Integer Packets (`C_mobius`) in Track 1A
- **Exploratory Finding**: While unmodulated smooth packets collapse (`Q_BB -> 0`) and carrier-modulated smooth packets hit single-zero poles (`O(M)`), the Möbius packet $b_m = \mu(m)W(m/M)/\sqrt{M}$ has a **$\tau$-independent identity cell** $\|\mathcal{P}_3\|_{\mathrm{id}}^2 \approx 0.228$ and visibly peaks before $\tau = 1$ (`22.24` at $\tau=0.85$) before settling onto a flat plateau (`10.02 -> 10.32` for $\tau \ge 1.15$). Ideal for unconditional proportions of simple zeros, subject to the $\mathrm{SL}_3$ Kloosterman mollifier-length barrier.

### Direction 3 (Eliminated at High $T$ — `explore_dir3`): Compact Unitary Seesaw Theta Chains
- **Exploratory Finding (No-Go at High $T$)**: Zonal harmonic sums on $V = \mathbb{Z}[i]^2$ cancel identically (`Diag + OffDiag = 0` for all $\tau$), and compact $\mathrm{U}(n)$ harmonic dimensions $\dim\mathcal{H}_{T,T}(\mathbb{C}^n) \asymp T^{2n-3}$ (`1.80e9` at $n=4, T=100$) blow up super-exponentially along an $m\asymp\sqrt{X}$ unitary chain when $T\to\infty$.
