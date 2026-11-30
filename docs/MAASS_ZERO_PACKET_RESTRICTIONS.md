# Restrictions on high Maass zeros from a positive packet of height coefficients

The [unconditional follow-up](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md) proves the stronger thresholds below without zeta RH and gives separate close-pair exclusions.

Fix an even level-one Hecke–Maass form \(\phi\) as in Paper A. The arithmetic at the regular Arthur wall reduces to the reciprocal of its standard \(L\)-function. The prime-power traces in that height expansion also give a positive Rankin–Selberg packet, which yields restrictions on actual zeros. This argument uses the finite-place shell factors. The regular Arthur calculation identifies the same zeros as poles of the weighted height integral and still leaves its global cancellation problem open. [Relative height shells](MAASS_RELATIVE_HEIGHT_SHELLS.md) · [Regular Arthur extraction](MAASS_REGULAR_HEIGHT_EXTRACTION.md)

## 1. Zero-count theorem

Let \(N_{\phi,c}(T)\) count the zeros \(\rho=\beta+i\gamma\) of the completed standard \(L\)-function with
\[
 T\le\gamma\le2T,\qquad (1-\beta)\log T\le c,
\]
including multiplicity. Put \(k=1-1/\sqrt5\).

**Unconditionally**, the following hold for all sufficiently large \(T\), with \(\phi\) fixed. No spacing requirement is imposed.

| \(c\) | Upper bound for \(N_{\phi,c}(T)\) |
| ---: | ---: |
| \(0.038\) | 0 |
| \(0.110\) | 1 |
| \(0.160\) | 2 |
| \(0.190\) | 3 |
| \(0.210\) | 4 |
| \(0.270\) | 9 |

**Under RH for ordinary zeta**, define
\[
 c_r=\frac{(1-(2r)^{-1/4})^2}{k},\qquad r=1,2,\ldots.
\]
For each fixed \(r\) and \(0<c<c_r\), one has \(N_{\phi,c}(T)\le r-1\) for all sufficiently large \(T\). In particular \(c_1=0.0457933\ldots\), \(c_2=0.1551891\ldots\), and \(c_3=0.2358272\ldots\). Thus for example the width \(0.15/\log T\) admits at most one zero, and any such zero is simple. For fixed \(0<c<1/k\), an equivalent count bound is
\[
 N_{\phi,c}(T)\le
 \left\lfloor\frac{1}{2(1-\sqrt{kc})^4}\right\rfloor .
\]
These are high-ordinate results for a fixed form. They neither change the order \(1/\log T\) of the classical zero-free region nor prove a fixed-width zero-free strip. The explicit dyadic count controls arbitrarily close ordinates and repeated zeros. No priority claim is made for the constants. For comparison, the classical standard zero-free theorem already supplies a constant of size \(1/\log T\), and the literature also contains log-free density estimates. [Hoffstein–Ramakrishnan theorem as stated in §3.2.3](https://www.ideals.illinois.edu/items/107851/bitstreams/351798/data.pdf) · [Log-free zero density at the edge](https://ems.press/content/serial-article-files/32670)

## 2. The exact finite-place inequality

Let \(L=L(\cdot,\phi)\), \(A=L(\cdot,\phi\times\widetilde\phi)\), and \(\Gamma_{\mathbb R}(z)=\pi^{-z/2}\Gamma(z/2)\). At \(p\) write \(b_\phi(p^v)=\operatorname{tr} Z_\phi(p)^v\). This is real by self-duality. The shell polynomial of the \((2,1)\) cell is
\[
 \det(I-p^{-s}Z_\phi(p)),\qquad
 \log\det(I-p^{-s}Z_\phi(p))
   =-\sum_{v\ge1}\frac{b_\phi(p^v)}v\,p^{-vs}.
\]
The diagonal self-pair of the same Satake data has logarithmic derivative coefficients \(b_\phi(p^v)^2\log p\). The coefficients are nonnegative and \(A\) has a simple pole at one. These are the standard Rankin–Selberg identities. The standard trace series in \(\Re s>1\) follows by Cauchy–Schwarz from the absolutely convergent self-pair and zeta series. [Rankin–Selberg positivity and simple pole](https://link.springer.com/article/10.1007/s00209-018-2136-8)

For \(\sigma>1\) define \(\sigma_1=(1+\sqrt{1+4\sigma^2})/2\), \(\kappa=1/\sqrt5\), and
\[
 P_F(\sigma,t)=-\Re\!\left(\frac{F'}F(\sigma+it)
                      -\kappa\frac{F'}F(\sigma_1+it)\right).
\]
Work with the positive measure on prime powers of weights
\[
 (\log p)\big(p^{-v\sigma}-\kappa p^{-v\sigma_1}\big).
\]
For any finite set of ordinates \(t_i\), the Gram matrix of \(b_\phi(p^v)\) and the functions \(\sqrt2\cos(t_i v\log p)\) for this measure is positive semidefinite. Indeed the diagonal scalar for \(b_\phi\) is \(P_A(\sigma,0)\), its cross entry with the \(i\)-th cosine function is \(\sqrt2P_L(\sigma,t_i)\), and the cosine Gram matrix is
\[
 Z_{ij}=P_\zeta(\sigma,t_i-t_j)+P_\zeta(\sigma,t_i+t_j).
\]
In particular, for any real weights \(x_i\),
\[
 2\left(\sum_i x_i P_L(\sigma,t_i)\right)^2
       \le P_A(\sigma,0)\sum_{i,j}x_i x_j Z_{ij}.
 \tag{1}
\]
This allows arbitrary packet size, independently of the rank used in the height extractor. The cosines amount to placing trivial inducing blocks at the two opposite twists of each ordinate. This is a finite-place positivity input beyond the Gram kernel of zero-specialized waves.

## 3. Normalize on the \(1/\log T\) scale

Take \(r\) entries of the zero multiset in the stated region, write them as \(\beta_j+i t_j\), and set \(L_T=\log T\), \(b_j=(1-\beta_j)L_T\), \(d_{ij}=(t_i-t_j)L_T\). Use \(\sigma=1+a/L_T\) for fixed \(a>0\). A Laurent expansion at the simple pole of \(A\) gives
\[
 P_A(\sigma,0)=L_T/a+O_\phi(1).
\]
The completed \(L\)-function has two real gamma factors and is entire of order one. In the real part of its logarithmic derivative the zeros pair under \(\rho\mapsto1-\bar\rho\). Stechkin's inequality says the contribution of every reflected pair to the difference of the two zero sums is nonnegative. Retain the \(r\) selected right-half zeros with their multiplicities and discard the other pairs. Each retained term contributes at least the real part of \(1/(\sigma+it_i-\rho_j)\) minus \(O(1)\), since the \(\sigma_1\) denominators are bounded away from zero and the reflected term at \(\sigma\) is nonnegative. Stirling for the gamma contributions, uniformly for \(T\le t_i\le2T\), now gives
\[
 \frac{P_L(\sigma,t_i)}{L_T}\le
   k-\sum_{j=1}^r\frac{a+b_j}{(a+b_j)^2+d_{ij}^2}+o(1).
 \tag{2}
\]
The error is uniform for fixed \(\phi,a,r\). In this bound each selected right-half multiset entry uses its own left-half reflected entry. Equal ordinates of distinct zeros and repeated zeros cause no loss in (2). [Stechkin's paired-zero inequality, Lemma 3.1](https://arxiv.org/pdf/2509.20873)

For zeta, the same paired-zero inequality gives the unconditional upper estimate
\[
 P_\zeta(\sigma,v)\le
    \frac{\sigma-1}{(\sigma-1)^2+v^2}
    +\frac{k}{2}\log(2+|v|)+O(1).
 \tag{3}
\]
The term at the pole of \(\zeta\) yields the displayed rational function, the corresponding term at \(\sigma_1\) has nonpositive sign, and the other polar terms from the completed function and the constant terms in Stirling are bounded. At \(v=0\) the logarithmic term is \(O(1)\). Under RH for zeta, one has the sharper uniform estimate for \(|v|\le4T\)
\[
 P_\zeta(\sigma,v)=
    \frac{\sigma-1}{(\sigma-1)^2+v^2}+O_a(\log\log(3T)).
 \tag{4}
\]
For \(|v|\) in a fixed compact interval this follows on subtracting the pole, since zeta has no zeros there in \(\Re s\ge1\). For \(|v|\ge3\), RH and the usual local log derivative formula give \(\zeta'/\zeta(u+it)=O(\log(2+|t|))\) uniformly on closed strips with \(u\ge3/4\), away from the pole. Mellin inversion of \(e^{-n/Y}\) in \(-\zeta'/\zeta(\sigma+iv)\), with \(Y=(\log(3+|v|))^8\), moves the Mellin line to \(3/4-\sigma\). The contour crosses \(w=0\) and the pole at \(w=1-\sigma-iv\). The latter is exponentially small for large \(|v|\), and the new line is \(O(1)\). The smoothed prime sum has absolute size \(O(\log Y)\) by the elementary Chebyshev bound \(\sum_{n\le x}\Lambda(n)\ll x\). This proves the needed estimate. The \(\sigma_1\) term is bounded by its absolutely convergent Dirichlet series. [Zeta log derivative estimates under RH](https://link.springer.com/article/10.1007/s00209-021-02820-9)

Put
\[
 G=\sum_{i\ne j}\frac{a^2}{a^2+d_{ij}^2}\ge0,\qquad
 \theta=\left(\frac{a}{a+c}\right)^2.
\]
The diagonal in the sum in (2) is at least \(1/(a+c)\), and each off-diagonal term is at least \(\theta\, a/(a^2+d_{ij}^2)\), because \(0\le b_j\le c\). Sum (2), then use (1) with all \(x_i=1\). By (3), each \(t_i+t_j\) contributes at most \(kL_T/2+O(1)\) beyond its negligible polar term. For \(t_i-t_j\), only the \(r(r-1)\) off-diagonal terms can contribute a logarithm of order \(L_T\). Thus any such \(r\) zeros require
\[
 ar\left(\frac1{a+c}-k\right)+\theta G
 \ \le\ \sqrt{\frac{r+G+a\,k(2r^2-r)/2}{2}}+o(1).
 \tag{5}
\]
We only use (5) when the first expression on the left before adding \(G\) is positive, so squaring in (1) is applied with the correct sign. Under zeta RH, (4) replaces \(ak(2r^2-r)/2\) by zero.

## 4. Removing every spacing restriction

Write \(B=r+a k(2r^2-r)/2\) unconditionally or \(B=r\) under zeta RH. Concavity gives
\[
 \sqrt{(B+G)/2}\le \sqrt{B/2}+\frac{G}{2\sqrt{2B}}
               \le \sqrt{B/2}+\frac{G}{2\sqrt{2r}} .
\]
Thus the following two scalar inequalities suffice to rule out \(r\) zeros for all sufficiently large \(T\):
\[
 ar\left(\frac1{a+c}-k\right)>\sqrt{B/2},
 \qquad
 \theta\ge \frac1{2\sqrt{2r}} .
 \tag{6}
\]
This step pays for the increased abelian covariance at nearby ordinates by retaining the nearby Maass zeros in each other’s pole sums. In particular the estimate applies with no ordinate spacing hypothesis.

For the unconditional table, the first inequality follows by replacing \(k\) by the rational upper bound \(553/1000\), and both inequalities can be checked using positive rational sides after squaring. For \(r=1,2,3,4,5,10\) in the order of that table take \(a=1/5,\ 7/25,\ 29/100,\ 29/100,\ 29/100,\ 27/100\), respectively.

Under zeta RH choose \(a=\sqrt{c/k}-c\) for \(0<c<c_r\). Then \(a(1/(a+c)-k)=(1-\sqrt{kc})^2>1/\sqrt{2r}\), and \(\theta=(1-\sqrt{kc})^2\) also satisfies the second inequality in (6). This proves the asserted sequence \(c_r\).

The same inequality with one center may keep all copies of a zero of fixed multiplicity \(\ell\) in (2). Under zeta RH it gives the further restriction
\[
 \liminf_{\substack{\gamma\to\infty\\
                    \operatorname{ord}_{\beta+i\gamma}L\ge\ell}}
 (1-\beta)\log\gamma
 \ \ge\ \frac{(\sqrt{\ell}-2^{-1/4})^2}{k}.
\]
Indeed the one-center inequality is \(a(\ell/(a+c)-k)\le1/\sqrt2+o(1)\). Its maximum over \(a>0\) is \((\sqrt\ell-\sqrt{kc})^2\) when \(kc<\ell\). The multiplicity-two constant is \(0.5946104\ldots\). To prove an unconditional multiplicity version one may use (6) with \(r=1\) and \(\ell/(a+c)\) in place of \(1/(a+c)\). For example \(a=3/4\), \(c=1/2\), and \(\ell=2\) satisfy that strict inequality. Every zero with \((1-\beta)\log\gamma\le1/2\) is therefore simple at sufficiently large positive ordinate, without zeta RH.

## 5. What this gives the ladder

At the \((2m,m)\) wall, the extracted observable has a height pole of order \(m^2\ell\) at \(w=\rho-s\) for zeros in the right half-strip for which \(w\ne0\). The restrictions above limit the number and orders of such poles near the right edge. In particular, the unconditional simplicity statement forces the pole order there to be \(m^2\). The proof gives a boundary on what can be reached by this positive prime-power packet with the above estimates: it works on the \(1/\log T\) scale. An estimate of the signed global shell sum in the interior remains a separate requirement. [Regular height Mellin formula](MAASS_REGULAR_HEIGHT_EXTRACTION.md)

## 6. Cancellation for the original signed height sum near the right edge

The unconditional zero-free entry of the table already gives a uniform estimate for the smoothed shell observable \(H_m(X;s)\) from the [relative height calculation](MAASS_RELATIVE_HEIGHT_SHELLS.md). Write \(L_T=\log T\) and consider
\[
 s=\sigma+iT,\qquad 1-\frac1{50L_T}\le\sigma\le 1+\frac1{L_T}.
\]
For sufficiently large \(T\) depending on \(\phi\), uniformly for \(1\le m\le T^{1/3}\) and \(2\le X\le \exp(TL_T/100)\), one has
\[
 \boxed{\displaystyle
 H_m(X;s)=L(s,\phi)^{-m^2}
    +O_\phi\left( (\log T)^{C_\phi(m^2+1)}X^{-1/(200L_T)}
                    + e^{-T/4}\right).}
 \tag{7}
\]
The constants are independent of \(X,T,m\) in these ranges. In particular, this gives a bound for the signed global sum with a single common height smoothing. The rank dependence in the error is explicit, and the estimate is restricted to a logarithmically narrow strip near one.

First, the table with \(c=0.038\) applied at each large ordinate \(t\) gives a zero-free region \(\Re z\ge1-0.038/\log t\). Throughout \(T/2\le t\le3T/2\), this contains \(\Re z\ge1-0.030/L_T\) for large \(T\). We claim
\[
 |L(u+it,\phi)^{-1}|\le(\log T)^{C_\phi}
 \quad\left(1-\frac{0.025}{L_T}\le u\le1+\frac3{L_T},
              \ \frac T2\le t\le\frac{3T}2\right).
 \tag{8}
\]
Use the disk centered at \(1+4/L_T+it\) of radius \(4.030/L_T\). The logarithm at its center is the Euler-product logarithm and has modulus \(O_\phi(\log\log T)\). Indeed on the real line \(\sigma_0=1+4/L_T\), Cauchy–Schwarz bounds its absolute prime-power series by
\(\big(\log A(\sigma_0)\log\zeta(\sigma_0)\big)^{1/2}\), using the self-pair coefficients and the two simple poles.

On the larger disk, the real part of the logarithm is \(O_\phi(\log\log T)\). One direct convexity argument uses \(\delta=1/L_T\). The absolute Euler-product series on \(1+\delta\) gives \(|L|\ll_\phi \delta^{-C}\) by the same Cauchy–Schwarz estimate. The functional equation on \(-\delta\) adds at most \((2+|t'|)^{1+2\delta}\) to this bound. Apply the three-lines lemma to \(L(z,\phi)\exp((z-it)^2/T^2)\) on this strip. The Gaussian gives the required bounded horizontal behavior and the suprema on the two vertical edges are \(O_\phi(\delta^{-C})\) and \(O_\phi(\delta^{-C} T^{1+2\delta})\). This proves logarithmic-power growth for \(\Re z=1+O(1/L_T)\) in the disk. The small portion to the right of \(1+\delta\) already follows from the Euler product bound. Borel–Carathéodory on the smaller disk of radius \(4.025/L_T\) proves (8), because there is a holomorphic logarithm on the outer disk and the ratio of the radii is fixed.

Now write \(H_m(X;s)\) as the inverse Mellin integral of \(\Gamma(w)X^w L(s+w,\phi)^{-m^2}\) on \(\Re w=2/L_T\). Truncate at \(|\Im w|=T/2\), and move to \(\Re w=-1/(200L_T)\). Only the residue at \(w=0\) is crossed. Estimate the new vertical integral by (8) raised to \(m^2\), and by the integrable vertical majorant for \(\Gamma(w)\). Its norm on this line is \(O(1+\log L_T)\), including the simple pole near the origin. On the horizontal segments, Stirling gives exponential decay \(e^{-\pi T/4}\) up to polynomial factors, while \(X^{2/L_T}\le e^{T/50}\) and the inverse \(L\)-function power is \(e^{O_\phi(m^2\log\log T)}=e^{o(T)}\). On the original vertical tails the Euler product gives the same bound in \(m\) uniformly in the ordinate. These estimates prove (7).

This bound is obtained from the independent positive packet and then translated back to the arithmetic side of the regular boundary calculation. It supplies near-edge cancellation without assuming Maass GRH. A shift by a fixed distance towards the critical line would require a substantially stronger independent estimate.

The [one-pole height expansion](MAASS_ONE_POLE_HEIGHT_EXPANSION.md) moves the contour farther left using the dyadic count. It applies to both the arithmetic shell sum and a smoothing of the regular Arthur boundary, with a rank-three test that cancels the constant term by taking two height differences.
