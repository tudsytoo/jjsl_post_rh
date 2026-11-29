# Two-pronged sprint progress

This update follows the [sprint plan](TWO_PRONGED_SPRINT_PLAN.md) and the degree-five computation in commit `0ddf1799babaa377147a5fbcaedc283f542efb7b`. The proofs and calculations are in the [manuscript supplement](../papers/PaperB_Math_Physics/sprint_flat_drift.tex).

The [second supplement](../papers/PaperB_Math_Physics/sprint_analytic_bridges.tex) advances the three analytic workstreams. It gives a rectangular contour identity for a modified kernel, an explicit Green pairing on one actual SL(3) wall, and an admissible test that puts the smoothed sixth moment into Kwan's continuous term.

## Headline goals

- **Paper A** uses higher-rank Eisenstein series to turn information about lower-rank L-functions into quantitative arithmetic estimates. The long-term targets are genuine moment asymptotics and stronger zero-density estimates, alongside independent theorems about translation lengths and the geometry of arithmetic quotients.
- **Paper B** asks whether the geometric side of a higher-rank trace formula can account for the ramp and plateau in zeta zero statistics. The present sprint targets a specific Gonek-weighted correlation under explicit RH and simplicity assumptions. The automorphic Green equation is a separate mathematical-physics application of the same Eisenstein tools.

## 1A. Exact degree-five minimum

The original degree-five sweep identified the candidate numerically. The new certificate uses the cutoff `11/40`, traceless Vieta inequalities, and a strict Schur test in both directions. It screens `123201` coefficient tuples with integer arithmetic and leaves `29` reciprocal classes in the annulus. Nineteen give zero length. Rational root isolation and rigorous logarithm bounds separate the remaining classes. The two winning polynomials are the original candidate and its inverse-root polynomial. The length lies in `(0.2745268, 0.2745271)` in Paper A's normalization. Both winners are irreducible. Together with the certified quartic minimum this disproves the proposed increase from degree four to degree five.

The certificate starts with the bounded coefficient box, so its argument covers reducible polynomials and counts multiplicities. It checks the minimum of the positive translation lengths. Zero-length unipotent or elliptic cases do not affect that statistic.

## 1B. Sharp drift and the Green boundary term

For every fixed `n >= 3` the supplement constructs irreducible totally real unit polynomials with positive roots, `P(1) = -1`, and `n-2` middle logarithms of order `exp(-xi/(n-2))`, where `xi` is half the gap between the two outer logarithms. The product of the middle absolute logarithms times `exp(xi)` tends to `1`, which is optimal by integrality. The construction preserves an irreducible binary reduction and lets the middle roots be located by a real limiting polynomial. The Fourier cutoff consequence is pointwise for individual flat phases. In the plan's coordinates `xi = tau log T` the simultaneous all-positive drift threshold is `tau = n-2` when the width is proportional to `T`. An `n`-point spectral statement requires a trace identity, the orbital weights and a summed estimate.

For the Green problem, the squared regularized Eisenstein source is the separated SL(3) equation in Green–Russo–Vanhove, Appendix I, Eq. (I.5). We computed the cutoff term first in rank one and then on an isolated `(2,1)` Arthur wall in the real SL(3) quotient. On the zero ray it is a normal Wronskian against the rank-two spherical Eisenstein series with prefactor `(3/2) exp((conj(w)-1)t0)` in the trace metric. Compactly supported tests give nonzero examples on the actual SL(3) face. The physical overlap still requires the normal data of the separated solution, the other walls and the regularization at infinity. [Green–Russo–Vanhove](https://arxiv.org/abs/1001.2535)

## 2A. Mixed residues in the plateau contour

The proposed shift crosses mixed divisors at displacement `1/4`, before the individual divisors at `1/2`. The mixed residue survives generically with the six incomplete zeta numerator factors in the sprint script. A fixed gap Gaussian contributes a constant on each such divisor. With the frequency sign `M^(-id)`, its magnitude on the earlier mixed residue is `M^(-1/2)`, compared with `M^(-1)` on the target double-residue gap line.

Multiplying the model gap test by the two completed xi factors removes the mixed divisors and changes the weight by a factor tending to one at microscopic gaps. Regularizing the numerator at its pole gives an exact finite rectangular contour formula with unary single and double residues. The diagonal double residue remains zero. The shifted pinched rectangle has a conditional Stirling bound with the claimed `T^(-1/2+epsilon)` archimedean power for the original local normalization. The regularized numerator adds a power `T^2`. The next steps are to realize a suitable test in the automorphic formula and to control the single residues and the full background, including the limiting end pieces. The local estimate gives no normalization or asymptotic for the Gonek-weighted sum.

## 2B. Sixth moment and density exponents

The unshifted GL(3) × GL(2) finite Euler product gives the sixth power of zeta with conductor of order `T^6`. The second supplement constructs a Gaussian-based admissible Kwan test that cancels the gamma and harmonic weights in the continuous spectrum. This produces the ordinary smoothed sixth moment there, plus a specified weighted cubic Maass moment. The separate polar evaluations vanish in a generic coincident-shift limit because the test has a fifth-order zero at the two half-unit points. [Kwan, *Spectral moment formulae II*](https://arxiv.org/abs/2310.09419)

The [sixth-moment transform supplement](../papers/PaperB_Math_Physics/sprint_sixth_moment_transform.tex) proves that the dual transform and its contribution on each fixed band of the dual ordinate are `O(L log^2 T)` for Gaussian width `L = T^theta`, with `0 < theta < 1`. A complex shift of an outgoing Schrödinger solution absorbs the exponential reweighting and supplies the needed power of the primary ordinate. The same supplement evaluates all eight coalescing main terms, with leading term `(2 sqrt(pi)/9) T L log^3 T`, and identifies the full reweighted spectral side as a finite sum of logarithmically twisted harmonic cubic moments with error `O(L log^4 T)`. In the displayed normalizations, the untwisted diagonal supplies half the leading coefficient. The larger logarithmic twists and the growing dual ordinates must account for the difference. Extracting the sixth moment also requires separating the Maass contribution at the relevant scale. [Qi, *Proof of the strong Ivić conjecture*](https://arxiv.org/abs/2201.03198)

The [low-twist supplement](../papers/PaperB_Math_Physics/sprint_sixth_moment_low_twists.tex) replaces the hard Dirichlet cutoff by a smooth one with arbitrary power accuracy. For `theta > 1/2` and `0 < eta < theta - 1/2`, it evaluates the nonzero twists with `|log(n/m)| <= T^(-1/2-eta)` up to `o(L)`. Their leading contribution is `-L log^3(T)/(3 sqrt(pi))`. The proof gives a Gaussian second-moment formula on `Re s = 1` with an explicit hyperbolic cotangent correction. The smooth cubic density contributes negligibly to the higher twists, so those twists are now reduced to the discrepancy from Qi's density. The balance at scale `T L log^3 T` remains between that discrepancy and the dual integral at growing ordinates.

The [centered dual supplement](../papers/PaperB_Math_Physics/sprint_sixth_moment_centered_dual.tex) constructs matched admissible tests with and without the zeta reweighting. The control has dual leading term `-2 sqrt(pi) T L log^3(T)/(3 pi^2)` in the sprint's Kwan normalization. A joint kernel estimate bounds the dual integral over `|y| <= A` by `O(L (log^2(T) + A^(3/2) log^4(2+A)))`, so the control's leading term is carried by `|y| > T^(2/3)/log T`. For the centered combination the same bound makes bands up to `(log T)^(6-delta)` negligible at scale `L log^9 T` for fixed positive `delta`. Subtracting `zeta(2)` times the control leaves a computable smooth secondary term with leading coefficient `1/(3 sqrt(pi))` at scale `L log^3 T`, plus only the higher-frequency cubic spectral discrepancy up to `o(L)`. This still leaves a bound for that discrepancy and separation of the Maass and continuous terms at the sixth-moment scale.

The [spectral separation supplement](../papers/PaperB_Math_Physics/sprint_sixth_moment_spectral_separation.tex) uses a smoothed symmetric-square Dirichlet sum to remove the cuspidal channel and the harmonic weight in the continuous channel. At length `T^2` the error is `O(L log^3 T)`. Keeping the integral on the shifted line gives a balanced formula with two Hecke averages of length about `T` and error `O(L log^3(T)/T)`. These averages still require a joint asymptotic. For the complementary high logarithmic twists in the centered identity, the supplement gives translated Kuznetsov resonance locations and a Gaussian quadratic kernel valid across the positive branch's curvature transition at `|log(n/m)| ~ T/L^2`. The arithmetic sum over the translated resonances remains open.

The [joint main terms supplement](../papers/PaperB_Math_Physics/sprint_sixth_moment_joint_main_terms.tex) combines the balanced weights by Poisson summation, canceling the leading square-factor densities exactly. It then evaluates the Kuznetsov diagonal and the divisor Voronoï zero frequency with errors of order `L log^8 T`. After extracting the sixth-moment Euler product and the Gaussian mass, their coefficients of `log^9 T` are `22471/371589120` and `61/1161216`. Their sum is `13997/14336` of the conjectured local sixth-moment coefficient. The nonzero Voronoï frequencies would have coefficient `113/41287680` in the same normalization if the local conjecture holds. The supplement gives their exact Poisson congruence sum and isolates the extra moduli at which the Poisson frequency can be zero. [Conrey–Ghosh](https://aimath.org/~kaur/publications/35.pdf)

The [fourth-moment audit and zero-Poisson supplement](../papers/PaperB_Math_Physics/sprint_sixth_moment_zero_poisson.tex) recovers Ingham's coefficient from the same balanced projection. For the sixth moment it regroups the negative-sign zero-Poisson sector by `h = gc` and reverses divisor Voronoï. The discrete and smooth measures cancel at leading order above the first integer. The remaining integral supplies `1/387072` after stripping the Euler product, Gaussian mass and nine logarithms, with error `O(L log^8 T)`. The evaluated sectors together give `14317/14336` of the conjectural coefficient. The remaining sum has both Poisson and Voronoï frequencies nonzero and its regrouped coefficients retain a modular phase even in the coprime sector. The supplement gives the averaged estimate on that sum that would improve the October 2026 exponent `37/30`. No new sixth-moment upper bound is established. [De Faveri–Pandey](https://arxiv.org/abs/2610.01035)

For the proposed fourth-rung formula, the algebraic comparison beats both of the named benchmark slopes throughout the open interval from `1/2` to `1`. This comparison leaves the eighth moment and the claimed analytic implication as inputs to be established. A lower bound for a fixed moment cannot justify an optimization requiring uniform upper bounds for growing moment orders. [Guth–Maynard](https://annals.math.princeton.edu/2026/203-2/p06)

## Paper A generic Fourier probes

The [fixed-support comparison](../papers/PaperA_Pure_Math/generic_fourier_probe_comparison.tex) computes the full norm for generic Poincaré packets supported in a fixed compact patch of the positive torus chamber. The arithmetic translates of the chart are disjoint modulo the upper triangular subgroup. At a standard Maass zero of ordinate magnitude `R`, the optimal normalized response has order `R^(-1)` in GL(3) and `R^(-13/2)` in GL(6) for a fixed finite set of Fourier indices containing the all-ones index, even with profiles optimized for each zero. The archimedean gamma factors cancel the exponential in the scalar Fourier coefficient, and the leading Whittaker profile factors into one Bessel function per Maass block. Sublogarithmic growth of the indices leaves the same relative exponent. For separated zeros in a dyadic ordinate band, the same relative loss holds for the full operator into the squared response sum, uniformly in the number of zeros. The comparison at frequency comparable to the ordinate remains open.

## Reproduction

Run the following from the repository root. The first script gives a rational certificate and the remaining scripts reproduce the numerical and symbolic scorecards. The Lean companion checks the algebraic normalization, the binary reduction, the scalar denominator, the contour coordinates and polynomial cancellation, the trace metric and Wronskian, the fourth-rung inequalities, the cubic sign sums in the coalescing main terms, the rational Jacobian for the low-twist computation, the control coefficients, the symmetric-square Stirling coefficient, and the arithmetic of the joint leading coefficients.

```sh
python scripts/zero_density_squeeze/certify_sl5_systole.py
python scripts/directions_BCD_completion/check_flat_drift.py
python scripts/phase3_explorations/check_analytic_bridges.py
python scripts/phase3_explorations/check_sixth_moment_transform.py
python scripts/phase3_explorations/check_sixth_moment_low_twists.py
python scripts/phase3_explorations/check_sixth_moment_centered_dual.py
python scripts/phase3_explorations/check_sixth_moment_spectral_separation.py
python scripts/phase3_explorations/check_sixth_moment_joint_main_terms.py
python scripts/phase3_explorations/check_sixth_moment_zero_poisson.py
(cd lean && lake build)
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_flat_drift.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_analytic_bridges.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_sixth_moment_transform.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_sixth_moment_low_twists.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_sixth_moment_centered_dual.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_sixth_moment_spectral_separation.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_sixth_moment_joint_main_terms.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_sixth_moment_zero_poisson.tex
```
