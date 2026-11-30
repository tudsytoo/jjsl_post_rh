# Workstream 3A — sparse windows for centered zeta ramps

This note proves a sparse-window criterion from explicit analytic hypotheses on the logarithmic derivative. It applies to a single function and to positive mixtures. The centering removes the prescribed divisor at the base point, including the Selberg zero at one. The criterion transfers a geometric estimate into a zero or resonance exclusion. Establishing the geometric estimate is a separate problem.

## 3A.1. Window theorem for logarithmic-derivative measures

Fix \(a>0\) and \(0<\theta<a\). For each of finitely many nonzero meromorphic functions \(Z_i\) on \(\Re s>\theta\), assume the following.

- The logarithmic derivative \(D_i(s)=-Z_i'(s)/Z_i(s)\) has a representation \(\int_{[1,\infty)}t^{-s}\,d\mu_i(t)\) on \(\Re s>a\), with a complex measure satisfying \(\int t^{-b}\,d|\mu_i|(t)<\infty\) for every \(b>a\).
- In \(\Re s>\theta\), the only allowed pole of \(Z_i\) is at \(a\). Write \(D_i(s)=m_i/(s-a)+d_i+O(s-a)\) there, so \(m_i=1\) for a simple pole of \(Z_i\), \(-1\) for a simple zero, and zero for an ordinary nonzero value.

Define
\[
 G_i(x)=\int_{[1,x]}\big((x/t)^a-1\big)\,d\mu_i(t)
                -m_i x^a\log x-(d_i-m_i/a)x^a,\qquad x\ge1.
\]
For \(w_i>0\) put \(G(x)=\sum_iw_i\,\Re G_i(x)\). If for fixed \(C>0,\lambda>1\),
\[
 G(x)\le Cx^\theta\qquad(Y\le x\le Y^\lambda)
\]
on an unbounded sequence of starting heights \(Y\), then every \(Z_i\) is zero-free in \(\Re s>\theta\) **except for the prescribed divisor at \(a\)**. The pointwise hypothesis can be weakened to
\[
 \int_U^{\lambda U} e^{-\theta t}\max(G(e^t),0)\,dt\le e^{o(U)}
 \tag{1}
\]
along an unbounded sequence of \(U\).

**Mellin calculation.** Integration of the ramp in \(x\), followed by absolute Fubini, gives
\[
 \Phi_i(s)=\int_1^\infty G_i(x)x^{-s}\frac{dx}{x}
   =\frac{aD_i(s)}{s(s-a)}-\frac{m_i}{(s-a)^2}
                  -\frac{d_i-m_i/a}{s-a}\qquad(\Re s>a).
\]
In particular the singularity at \(a\) is removable. Each \(\rho\ne a\) with \(\Re\rho>\theta\) that is a zero of \(Z_i\) gives a simple pole of \(\Phi_i\), with residue
\[
 \frac{a\,\operatorname{ord}_\rho Z_i}{\rho(a-\rho)} .
\]
Here and below multiplicity of a zero is positive. All zeros are in \(\Re\rho\le a\) because the absolutely convergent transform gives a holomorphic \(D_i\) to its right. The transform of \(g(t)=G(e^t)\) is
\(\Phi(s)=\frac12\sum_i w_i(\Phi_i(s)+\overline{\Phi_i(\bar s)})\).
The residues at each point have the same factor \(a/[\rho(a-\rho)]\) times a positive sum of multiplicities from that point and its conjugate. Hence they cannot cancel, and every real pole in \(\Re s>\theta\) has positive residue. The absolute Mellin hypothesis also gives \(|g(t)|\ll e^{bt}\) for any fixed \(b>a\): bound each ramp by \(x^b\int t^{-b}\,d|\mu_i|(t)\), and absorb the centering into the same bound.

**Window lemma.** Suppose \(g\) is real, locally integrable, and \(|g(t)|\ll e^{bt}\) on \(t\ge0\). Suppose its Laplace transform has a meromorphic continuation to \(\Re s>\theta>0\) with only simple poles and strictly positive residues at real poles. Then (1) rules out every pole in that half-plane. Here is a proof, following the Taylor-coefficient method of Alpöge's window reduction. [The window reduction and its PoleData hypotheses](https://manvirjaswal.github.io/papers/rh-dirichlet-after-alpoge/jaswal-rh-dirichlet-after-alpoge.pdf)

Take \(\sigma>b\) large and let
\[
 A_k(z)=\frac{(-1)^k}{k!}\Phi^{(k)}(z)
       =\int_0^\infty g(t)\frac{t^k}{k!}e^{-zt}\,dt .
\]
For any real \(\eta\),
\[
 |A_k(\sigma+i\eta)|+A_k(\sigma)
       \le 2\int_0^\infty g_+(t)\frac{t^k}{k!}e^{-\sigma t}\,dt .
 \tag{2}
\]
Fix \(h=(1+\lambda)/2\) and use \(k=\lfloor h\sigma U\rfloor\) on each window. The part of (2) on the window is \(\ll e^{o(U)}(\sigma-\theta)^{-k}\), by (1) and \(z^k e^{-z}/k!\le1\) for \(z\ge0\). For the exterior use \(g_+\ll e^{bt}\). The corresponding integral with \(g_+\) replaced by \(e^{bt}\) is \((\sigma-b)^{-k-1}\) times a gamma probability of shape \(k+1\) and rate \(\sigma-b\). For \(\sigma\) large in terms of \(b,\lambda\), its mean \((k+1)/(\sigma-b)\) is strictly inside the window, separated from each endpoint by a fixed fraction of the mean. The two Chernoff bounds for sums of \(k+1\) unit-rate exponentials are \(O(e^{-c_\lambda k})\) after rescaling. Increasing \(\sigma\) until \(\log(\sigma/(\sigma-b))<c_\lambda\) bounds the exterior by \(O(\sigma^{-k-1})\). Thus the right side of (2) is \(e^{o(k)}(\sigma-\theta)^{-k}\) up to a fixed constant.

If a pole \(\rho\) were to the right of \(\theta\), take \(\sigma\) larger if needed so \(|\sigma-\rho|<\sigma-\theta\). Let \(r_0\) be the distance from \(\sigma\) to its nearest pole. Choose \(\sigma\) generically to avoid ties involving a real pole, which removes only countably many values. If the nearest pole is real, subtract its simple principal part and estimate Taylor coefficients of the remainder on a strictly larger circle contained in \(\Re s>\theta\). This gives \(A_k(\sigma)\sim R/r_0^{k+1}\) with \(R>0\), contradicting (2) with \(\eta=0\). Otherwise choose a nearest nonreal pole \(p\). At \(\sigma+i\Im p\) its distance is \(\sigma-\Re p<r_0\). Choose \(\eta\) near \(\Im p\) such that the nearest pole to \(\sigma+i\eta\) is unique and has distance \(r_1<r_0\). This is possible by discreteness and by avoiding ties on the line. Two distinct poles with the same imaginary part have different distances there, since they lie strictly to the left of \(\sigma\). Subtract the principal part of that nearest pole and apply Cauchy's estimate on a slightly larger circle. Then \(|A_k(\sigma+i\eta)|\sim |R_1|/r_1^{k+1}\) with \(|R_1|>0\), whereas \(A_k(\sigma)=O(r^{-k})\) for some \(r_1<r<r_0\). This again contradicts (2) for the unbounded sequence of \(k\). The transform of the centered mixture meets the lemma's assumptions by the Mellin calculation, proving the theorem.

The pole assumption matters for mixtures. A factor and its reciprocal have opposite logarithmic derivatives and cancel in the ramp. The same sign of the zero residues is what prevents this in the theorem.

## 3A.2. The Selberg sign and the compact spectral criterion

For a compact hyperbolic surface, use the Selberg product convention in which \(Z_\Gamma\) has a simple zero at \(1\). In \(\Re s>1\), \(Z_\Gamma'/Z_\Gamma\) is the positive measure on \(t=e^{k\ell(P)}\) with mass \(\ell(P)/(1-e^{-k\ell(P)})\) for primitive \(P\) and integers \(k\ge1\). Let \(\psi_\Gamma(x)\) be its cumulative sum. Thus the measure for \(D=-Z_\Gamma'/Z_\Gamma\) in the theorem is its negative. The prime geodesic theorem gives \(\psi_\Gamma(x)=x+O_\Gamma(x^{1-\varepsilon_\Gamma})\) for some \(\varepsilon_\Gamma>0\), after absorbing the finitely many exceptional main terms below exponent one. The Selberg weights in this convention differ from the usual prime-geodesic weights by a summable-in-the-ramp error, and the same power estimate holds, with a smaller \(\varepsilon_\Gamma\) if needed. [Prime geodesic theorem and exceptional terms](https://newton.kias.re.kr/~jinsung/papers/ch_09_prn.pdf)

To see the sign explicitly, put \(I=\int_1^\infty(\psi_\Gamma(t)-t)t^{-2}\,dt\). Partial summation gives
\[
 \frac{Z_\Gamma'}{Z_\Gamma}(s)
   =\frac{s}{s-1}+s\int_1^\infty(\psi_\Gamma(t)-t)t^{-s-1}\,dt,
 \qquad d_0=-1-I
\]
for the constant term \(d_0\) of the negative logarithmic derivative. Substituting \(m_0=-1,d_0=-1-I\) in the centered ramp gives
\[
                  G_\Gamma(x)=x\int_x^\infty
                               \frac{\psi_\Gamma(t)-t}{t^2}\,dt .
\]
For \(1/2\le\theta<1\), a sparse-window ceiling \(G_\Gamma(x)\le Cx^\theta\) excludes every Selberg zero other than \(1\) in \(\Re s>\theta\). In particular it excludes \(0<\lambda_j<\theta(1-\theta)\), since the larger real root \(s_j\) of \(\lambda_j=s_j(1-s_j)\) then satisfies \(s_j>\theta\). The zero at \(1\) corresponds to the constant Laplace eigenfunction. [Compact Selberg zeta and the Laplace spectrum](https://newton.kias.re.kr/~kuessner/buch/HypGeom.pdf)

## 3B.1. Spectral barrier to a class-wide ceiling

For each fixed \(\theta\in[1/2,1)\), there are compact hyperbolic surfaces with \(0<\lambda_1<\theta(1-\theta)\). For instance pinch a separating simple closed geodesic of length \(\ell\to0\). A smooth function constant with opposite signs on the two sides, transitioning in a fixed-width central collar, has Dirichlet energy \(O(\ell)\). The complementary areas stay bounded below, so after subtracting its average the \(L^2\) norm stays bounded below. The Rayleigh quotient tends to zero. These surfaces satisfy the compact Selberg analytic input to the window theorem, but each of these surfaces fails the proposed ceiling for every fixed \(C,\lambda>1\) on cofinal windows. The same argument excludes a universal class-wide ceiling for \(0<\theta<1/2\), by choosing a surface with an exceptional zero above \(1/2\). Thus a method proving the ceiling for a selected family must use a feature absent in these examples. [Compact spectral geometry](https://link.springer.com/book/10.1007/978-0-8176-4992-0)

## Track C. Three concrete adapters

**Convex-cocompact surfaces.** For a non-elementary convex-cocompact hyperbolic surface take \(a=\delta_\Gamma\) and its Selberg zeta. The real point \(\delta_\Gamma\) is a simple zero. The length Euler product supplies the absolute Mellin hypothesis to its right. Selberg zeta is entire and in positive real part its divisor records the resonances in the standard surface convention. A ceiling for the centered ramp on sparse length intervals \([\log Y,\lambda\log Y]\) therefore yields a resonance-free strip \(\Re s>\theta\) except for \(\delta_\Gamma\). This is a conditional criterion. Meromorphic dynamical zetas in other dimensions require a separate divisor check or removal of known polar factors. [Convex-cocompact zeta and the resonance divisor](https://www.numdam.org/item/JEDP_1997____A18_0.pdf) · [The leading zero and prime orbit theorem](https://math.mit.edu/~dyatlov/18.118/Lecture14.pdf)

**Ihara and integer windows.** Let a connected finite \((q+1)\)-regular graph have nonbacktracking matrix \(B\), with \(q\ge2\). Use the reciprocal Ihara determinant \(\det(I-q^{-s}B)\), removing the factors for eigenvalue \(q\) and for \(-q\) in the bipartite case. Removing those entire factors removes the full periodic copies of the trivial poles of the original Ihara zeta. The resulting \(Z\) is entire and nonzero at \(1\), with logarithmic-derivative measure
\[
 d\mu(q^j)=-(\log q)\left(\operatorname{tr}B^j-q^j-
                                  \mathbf 1_{\rm bip}(-q)^j\right),
 \qquad j\ge1.
\]
Use \(a=1,m_0=0\) in the theorem, even though the reduced measure may converge farther left. If \(G(q^n)\le Cq^{\theta n}\) for every integer \(N\le n\le\lfloor\lambda N\rfloor\) along unbounded \(N\), then the same ceiling up to a fixed constant holds throughout the corresponding real windows. Indeed the ramp is affine between consecutive endpoints, and one may use any fixed \(1<\lambda'<\lambda\) to avoid the rounding loss. The theorem implies every remaining nonbacktracking eigenvalue \(\xi\) satisfies \(|\xi|\le q^\theta\). Conversely, that spectral bound yields the endpoint ceiling on the whole ray: inserting one \(\xi\) into the centered ramp gives at \(q^n\)
\[
 (\log q)\left[q^n\sum_{j>n}(\xi/q)^j+\sum_{j\le n}\xi^j\right],
\]
which is \(O(q^{\theta n})\) for \(\theta>0\), also for \(\xi=1\). Sum over the finite spectrum. At \(\theta=1/2\), Ihara–Bass gives precisely the Ramanujan condition on nontrivial adjacency eigenvalues, through \(\xi^2-\lambda_{\rm adj}\xi+q=0\). This is a criterion for a fixed graph. [Ihara–Bass formula for regular graphs](https://drops.dagstuhl.de/storage/00lipics/lipics-vol093-fsttcs2017/LIPIcs.FSTTCS.2017.46/LIPIcs.FSTTCS.2017.46.pdf)

**Alternating Maass ladder.** For fixed \(m\ge1,V\in\mathbb R\), apply the theorem to
\[
           Z_{m,V}(s)=\prod_{|k|<m}L(s+ikV,\phi)^{m-|k|}.
\]
This is the positive-power product paired with the [alternating Arthur-wall reciprocal factors](https://github.com/tudsytoo/jjsl_post_rh/blob/codex/all-rank-zero-squeeze/docs/MAASS_MULTIPLICITY_ACROSS_RANKS.md). Take \(a=1,m_0=0\), using standard nonvanishing on line one. The logarithmic derivative has prime-power coefficients \((\log p)b_\phi(p^n)\big|\sum_{j=1}^m p^{-injV}\big|^2\). Absolute convergence to the right of one follows by Cauchy–Schwarz from zeta and the Rankin–Selberg self-pair at fixed rank. The centered ramp of this explicit sequence can therefore replace the all-height reciprocal mean-square criterion by a one-sided sparse-window criterion for zero exclusion. A ceiling at \(\theta=1/2\) would give GRH for the fixed form, through the central factor and the functional equation. The squared factor weights the Maass traces but leaves their signs present. No ceiling at \(\theta<1\) is established by this argument.

## Lean boundary

The proof separates the window tail estimate, the simple-pole Taylor comparison, and the ramp transform. The upstream condensed archive's [OneSidedBound.lean](https://github.com/lsernau/grh-lean/blob/main/grh/src/New/Reduction/OneSidedBound.lean) is the Dirichlet-specific final reduction. Its imported [Landau.lean](https://github.com/lsernau/grh-lean/blob/main/grh/src/Lib/Analytic/Landau.lean) proves the eventual-bound version. The abstract windowed PoleData interface appears in the original archive under the paths documented in the [exposition, Section 3.3](https://manvirjaswal.github.io/papers/rh-dirichlet-after-alpoge/jaswal-rh-dirichlet-after-alpoge.pdf). A formal adapter needs to prove the signed ramp Fubini identity, the paired positive residues, and the window-growth hypotheses with consistent normalization. This note supplies the mathematical inputs, with the Lean port left open.
