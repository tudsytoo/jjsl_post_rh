# Proposed mathematics and physics work plan

30 November 2026 · Papers A and B

Start with the rank-six Whittaker lower bound. It tests whether an additional rung of the Jorgenson–Lang ladder can detect a frequency band invisible at lower rank. Run the eight-dimensional string amplitude calculation alongside it if two projects are possible. The cubic-flat mean is the strongest independent arithmetic project and can proceed without either of the other two. Each project below has a first result worth reporting on its own.

## 1. Paper A — a frequency band visible at rank six

**Starting point.** Write \(R\) for the absolute ordinate of a Maass zero and \(b_1\) for the first scaled Fourier coordinate in the transition calculation. In a compact band inside \(1/2<b_1<3/2\), with the other Fourier indices bounded, the normalized rank-three response decays faster than any power of \(R\). At rank six the Jacquet phase has real critical points for the actual imaginary spectral parameters. For the first-root prime index, the finite Hecke factor is controlled on a fixed strip \(\Re\rho\ge\beta_0>7/64\). The outstanding estimate concerns the real Whittaker function. [Transition calculation](https://github.com/tudsytoo/jjsl_post_rh/blob/codex/paper-a-generic-probes/papers/PaperA_Pure_Math/generic_fourier_transition.tex) · [Brumley–Templier](https://arxiv.org/abs/1411.4317)

**Proposed theorem.** Exhibit a fixed torus patch \(U\), an interior band, admissible first-root prime indices, and a finite \(C\) such that the squared normalized rank-six response integrated over \(U\) is \(\gg R^{-C}\) along an unbounded sequence. Use the same packet normalization and frequency band for the rank-three upper bound. A uniform estimate throughout the band is a subsequent goal.

1. Fix the patch and prime-index rule so the scaled first coordinate stays away from both endpoints. Write out the normalized integral, retaining the two order-one Maass splittings in the unscaled spectral parameter.
2. Near the critical configuration constructed in Paper A, separate the variables with nondegenerate Hessian from those affected by coalescence. Derive the limiting integral for the latter with an error uniform as the other scaled Fourier coordinates tend to zero.
3. Compute its leading amplitude and control interference from the other critical points after integration over \(U\). A lower bound for the full normalized coefficient, including its finite factor, completes the rank comparison. If the leading term vanishes, identify the symmetry or cancellation before extending the calculation to other ranks.

The regular Arthur boundary extraction is a companion theorem: it identifies which lower-rank \(L\)-factor the observable detects. The Whittaker estimate would explain when changing rank changes detectability. Neither step presupposes a new zero-free region. [Boundary extraction](https://github.com/tudsytoo/jjsl_post_rh/blob/codex/all-rank-zero-squeeze/docs/MAASS_REGULAR_HEIGHT_EXTRACTION.md)

## 2. Physics — one physical projection of the eight-dimensional \(D^6R^4\) coupling

**Starting point.** The separated \(\mathrm{SL}_3\) equation for the low-energy four-graviton interaction has a specified source and physical boundary conditions. The repo evaluates the Green boundary term on a \((2,1)\) face and finds nonzero examples for compactly supported tests. The physical solution fixes its own boundary values and normal derivatives. [Green calculation](../papers/PaperB_Math_Physics/sprint_analytic_bridges.tex) · [Green–Russo–Vanhove, Appendix I](https://arxiv.org/abs/1001.2535) · [Poincaré-series treatment](https://doi.org/10.1007/JHEP05(2018)194)

1. Start with the spherical Levi Eisenstein projection appearing in the existing wall pairing. Identify the associated component of the eight-dimensional coupling, its normalization, and the information already available from perturbative limits and Poincaré-series formulas. Select a different mode if this projection is already explicit and the method adds no information.
2. Insert the physical normal data in the Wronskian. Evaluate the other boundary faces and any intersections and subtraction terms that occur for the chosen truncation. Track the homogeneous solution allowed by the differential equation and how the physical growth conditions fix it.
3. Produce a cutoff-independent coefficient or an exact vanishing identity, then check it in a known degeneration of the amplitude. If an unknown boundary datum survives, state which datum and which physical limit would determine it.

**Deliverable.** A formula for one named projection of the physical solution with explicit normalization, regularization, and a comparison with the existing amplitude. A cancellation across faces is a valuable result if it explains a selection rule or the absence of a contribution.

## 3. Paper B — the arithmetic critical profile of cubic flats

**Starting point.** For \(P_{a,k}(x)=x^3-ax^2+(a+k)x-1\), the middle-root logarithm resolves individual integers \(k\) in the critical drift window. With \(q=(a-3)/L\) fixed, the Weyl-weight model gives \(\sum_{k\ne0}e^{-\pi k^2/q^2}\). The actual normalized weight \(w(a,k)=A(P_{a,k})/\sqrt{\operatorname{disc}P_{a,k}}\) also includes class-number, regulator, and local order contributions. Existing strip bounds leave their critical profile undetermined. [Paper B, cubic coefficient and narrow drift strip](../papers/PaperB_Math_Physics/main.tex) · [Periodic cubic torus orbits](https://annals.math.princeton.edu/2011/173-2/p05)

1. At \(k=1\), determine the leading asymptotic of \(A^{-1}\sum_{A<a\le2A}w(a,1)\) over admissible cubics. Retain any logarithmic dependence. Begin by computing local index corrections from the discriminant and separating them from the field zeta residue. Numerical dyadic means can distinguish candidate main terms.
2. Isolate the estimate needed to pass from finitely many local factors to the mean of the full weight. In particular, control the tail from large index primes and its correlation with the residue. A finite-prime density calculation alone leaves this passage open.
3. Repeat for \(k=2\) and compare the leading terms. Distinct constants would already demonstrate arithmetic dependence on the drift mode. To assemble a weighted theta profile one also needs uniform control permitting the sum over \(k\).

**Deliverable.** A proved fixed-\(k\) mean with its leading term is a stand-alone arithmetic target. A spectral form factor interpretation would additionally require the real orbital integral of the intended trace test.

## Criteria for reopening the longer-range projects

| Project | Result that would change its priority |
| --- | --- |
| Fixed-form Maass GRH | An independent cross-rank estimate whose strength for zero locations improves with rank. The present pole order \(m^2\operatorname{ord}_\rho L\) increases at the same location, and square-root cancellation in the remaining rough Möbius–Hecke sum is itself equivalent to the fixed-form conjecture. [Fixed-form reduction](https://github.com/tudsytoo/jjsl_post_rh/blob/codex/all-rank-zero-squeeze/docs/MAASS_ROUGH_SQUAREFREE_SUM.md) |
| Sixth moment of zeta | A proved saving for the residual sum with both Poisson and Voronoï frequencies nonzero in a substantial modulus range, with the consequence for the full bound quantified against de Faveri–Pandey. The computed fraction \(14317/14336\) concerns the conjectural leading coefficient and supplies no size bound on the residual sum. [Residual term](../papers/PaperB_Math_Physics/sprint_sixth_moment_zero_poisson.tex) · [October 2026 benchmark](https://arxiv.org/abs/2610.01035) |
| Zeta spectral form factor plateau | An admissible automorphic test giving the intended zero statistic, together with control of its background and single-residue terms. The deleted \(k=0\) in the cubic model has a separate arithmetic explanation. [Contour and trace work](TWO_PRONGED_SPRINT_PROGRESS.md) |
