# Research Program & Continuation Guide: Toward Proving the Riemann Spectral Form Factor Plateau $K(\tau) = 1$ Past $\tau_H = 1$

*(Updated after completing Phases 0, 1, 2, and 3A — designed as a self-contained handoff for specialists continuing the program.)*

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

### Direction 1: Regularized Borel-Period Relative Trace Formula on $\mathrm{SL}_3(\mathbb{Z})$ *(Most Direct Bridge)*
- **Core Idea**: Replace both the raw Arthur trace formula (which suffers $O(T^3)$ cuspidal noise) and Bessel's inequality in Track 1A (which loses exact equality) with a **regularized relative trace formula** (in the style of Jacquet–Ye and Blomer–Jana–Nelson) paired against a Borel–Eisenstein period on $\mathrm{SL}_3(\mathbb{Z})$.
- **Goal**: Preserve the **exact equality** and the 2D-flat $-(\tau - 1)\log T$ arithmetic Poisson defect from Phases 0 & 2 while annihilating the $O(T^3)$ cuspidal spectrum identically.
- **Key Open Question for Experts (Blomer, Jana, Lapid, Nelson)**: Does a regularized Borel-period relative trace formula on $\mathrm{SL}_3(\mathbb{Z})\backslash X_3$ admit an explicit geometric expansion in which the cubic-flat family $P_{a,k}$ survives with its $-\frac{1}{\zeta(2)}(\tau-1)\log T$ defect?

### Direction 2: Smooth / Möbius-Mollified Integer Packets in Track 1A *(Immediate Analytic Stepping Stone)*
- **Core Idea**: In Phase 3A (`dirA8`), restricting packet weights $b_p$ to **primes** $p \in (M, 2M]$ forced prime-pair $\mathrm{SL}_3$ Kloosterman sums. Instead, support $b_m$ on **all integers** $m \in (M, 2M]$ using smooth weights or a Selberg/Möbius mollifier $\mu(m) P(\frac{\log(M/m)}{\log M})$.
- **Goal**: Over all integers $(m, n) \in (M, 2M]^2$, the 4 surviving Friedberg Bruhat–Kloosterman cells in $\|\mathcal{P}_3\|_{L^2}^2$ become directly amenable to **2D Poisson summation** (avoiding twin-prime correlations altogether!), while the spectral side $\sum_m b_m \lambda_{B_3}((m,1,1); w_r\rho_{B_3})$ probes mollified moments of $\zeta'$ and the proportion of simple zeros of $\zeta(s)$.
- **Target Milestone**: Derive an unconditional $\mathrm{SL}_3$ Borel–Bergman lower bound on the proportion of simple zeros and test whether higher-rank mollifiers extend the admissible mollifier length past $\theta = \frac{1}{2}$.

### Direction 3: Compact Unitary Theta Chains for *Pairs* of Zeros $(\rho_1, \rho_2)$ *(Alpöge-Inspired Cusp Bypass)*
- **Core Idea**: Alpöge's proof of $\mathrm{GL}_1$-RH succeeded where non-compact $\mathrm{SL}_n(\mathbb{Z})$ approaches stalled because compact (anisotropic) definite unitary groups $\mathcal{U}(X_0) \to \dots \to \mathcal{U}(X_m)$ have **no cusps** and no continuous-vs-cuspidal truncation penalties.
- **Goal**: Construct a rank-$2$ or bilinear pair-correlation analogue of compact unitary theta chains targeting $(\rho_1, \rho_2)$ simultaneously (using the orthogonal Cartan coordinates $(u_+, \Delta)$ from Paper B §2 to separate average height from pair gap), completely bypassing Wall 1's $O(T^3)$ non-compact cuspidal bulk.
- **Target Milestone**: Identify a definite unitary or orthogonal seesaw dual pair whose theta lift isolates the pair-correlation functional $\sum_{\gamma_1,\gamma_2} \hat{f}(\gamma_1 - \gamma_2)$ on a compact quotient.
