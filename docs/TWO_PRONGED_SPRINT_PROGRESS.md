# Two-pronged sprint progress

This update follows the [sprint plan](TWO_PRONGED_SPRINT_PLAN.md) and the degree-five computation in commit `0ddf1799babaa377147a5fbcaedc283f542efb7b`. The proofs and calculations are in the [manuscript supplement](../papers/PaperB_Math_Physics/sprint_flat_drift.tex).

## Headline goals

- **Paper A** uses higher-rank Eisenstein series to turn information about lower-rank L-functions into quantitative arithmetic estimates. The long-term targets are genuine moment asymptotics and stronger zero-density estimates, alongside independent theorems about translation lengths and the geometry of arithmetic quotients.
- **Paper B** asks whether the geometric side of a higher-rank trace formula can account for the ramp and plateau in zeta zero statistics. The present sprint targets a specific Gonek-weighted correlation under explicit RH and simplicity assumptions. The automorphic Green equation is a separate mathematical-physics application of the same Eisenstein tools.

## 1A. Exact degree-five minimum

The original degree-five sweep identified the candidate numerically. The new certificate uses the cutoff `11/40`, traceless Vieta inequalities, and a strict Schur test in both directions. It screens `123201` coefficient tuples with integer arithmetic and leaves `29` reciprocal classes in the annulus. Nineteen give zero length. Rational root isolation and rigorous logarithm bounds separate the remaining classes. The two winning polynomials are the original candidate and its inverse-root polynomial. The length lies in `(0.2745268, 0.2745271)` in Paper A's normalization. Both winners are irreducible. Together with the certified quartic minimum this disproves the proposed increase from degree four to degree five.

The certificate starts with the bounded coefficient box, so its argument covers reducible polynomials and counts multiplicities. It checks the minimum of the positive translation lengths. Zero-length unipotent or elliptic cases do not affect that statistic.

## 1B. Sharp drift and the Green boundary term

For every fixed `n >= 3` the supplement constructs irreducible totally real unit polynomials with positive roots, `P(1) = -1`, and `n-2` middle logarithms of order `exp(-xi/(n-2))`, where `xi` is half the gap between the two outer logarithms. The product of the middle absolute logarithms times `exp(xi)` tends to `1`, which is optimal by integrality. The construction preserves an irreducible binary reduction and lets the middle roots be located by a real limiting polynomial. The Fourier cutoff consequence is pointwise for individual flat phases. In the plan's coordinates `xi = tau log T` the simultaneous all-positive drift threshold is `tau = n-2` when the width is proportional to `T`. An `n`-point spectral statement requires a trace identity, the orbital weights and a summed estimate.

For the Green problem, the squared regularized Eisenstein source is the separated SL(3) equation in Green–Russo–Vanhove, Appendix I, Eq. (I.5). The finite-cutoff projection has an additional term from commuting Arthur truncation with the Laplacian. The supplement computes it in rank one as a distribution on the cutoff wall and gives a compactly supported test for which it is nonzero at a scattering zero. The next calculation is the SL(3) face pairing with the separated solution and the necessary regularization at infinity. The physical overlap is still open. [Green–Russo–Vanhove](https://arxiv.org/abs/1001.2535)

## 2A. Mixed residues in the plateau contour

The final shifted lines have the claimed zeta abscissae under RH. The proposed symmetric shift crosses mixed divisors at displacement `1/4`, before crossing the individual divisors at displacement `1/2`. The supplement computes the residue of the bare mixed reciprocal product. The fixed gap Gaussian contributes a constant on each such divisor and supplies no decay in the main height. The next step is to derive the full contour identity, including the mixed residues, and check for cancellation in the full numerator. Estimating the background and matching the continuous term require that identity and the exact dual transform. A counting bound for the number of dual Maass forms alone gives no estimate of their total contribution.

## 2B. Sixth moment and density exponents

The sixth-moment finite Euler product is the GL(3) × GL(2) Rankin–Selberg product of the trivial three-fold isobaric datum and the two characters with shifts `+it` and `-it`. In the unshifted central evaluation all six real gamma factors have shifts of size `T`, so the conductor is of order `T^6`. A dual improvement needs the full reciprocity identity with the correct archimedean and degenerate terms. The arXiv identifier printed in the plan points to an unrelated paper. The linked publication gives Kwan's Eisenstein reciprocity. [Kwan, *Spectral moment formulae II*](https://www.cambridge.org/core/journals/journal-of-the-institute-of-mathematics-of-jussieu/article/spectral-moment-formulae-for-gl3times-gl2-lfunctions-ii-the-eisenstein-case/228BD517375D9222654B8396705EF664)

For the proposed fourth-rung formula, the algebraic comparison beats both of the named benchmark slopes throughout the open interval from `1/2` to `1`. This comparison leaves the eighth moment and the claimed analytic implication as inputs to be established. A lower bound for a fixed moment cannot justify an optimization requiring uniform upper bounds for growing moment orders. [Guth–Maynard](https://annals.math.princeton.edu/2026/203-2/p06)

## Reproduction

Run the following from the repository root. The first script gives a rational certificate and the second gives an illustrative 80-digit scorecard. The Lean companion checks the algebraic normalization, the binary reduction, the scalar denominator, the contour coordinates and the fourth-rung inequalities.

```sh
python scripts/zero_density_squeeze/certify_sl5_systole.py
python scripts/directions_BCD_completion/check_flat_drift.py
(cd lean && lake build)
latexmk -pdf -interaction=nonstopmode -halt-on-error papers/PaperB_Math_Physics/sprint_flat_drift.tex
```
