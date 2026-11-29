# Maass zero detection by relative height shells

This note follows the [all-rank zero-squeeze calculation](ALL_RANK_ZERO_SQUEEZE.md). It computes the first finite-place height shell directly on the \((4,2)\) open Bruhat cell, identifies its onset in the Arthur boundary integral, and gives a global height estimate that would exclude nonabelian zeros.

The November 2026 Alpöge–Claude formalization and its shorter checked versions state RH for zeta and GRH for Dirichlet \(L\)-functions. A standard \(L\)-function of a fixed level-one Hecke–Maass cusp form belongs to a cuspidal representation of \(\mathrm{GL}_2/\mathbb Q\). Its GRH is a separate, nonabelian target. The calculations below use neither of these GRH statements. [The compact formalization](https://github.com/lsernau/grh-lean) · [Independent verification at Waterloo](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/) · [Level-one Maass \(L\)-functions](https://arxiv.org/abs/1111.6524)

## 1. Direct computation at a finite place

Work over \(\mathbb Q_p\) with \(|p|_p=p^{-1}\) and a character \(\psi_p\) of conductor \(\mathbb Z_p\). Use normalized induction from the upper parabolic of type \((a,b)\). The two spherical generic inducing representations have Satake matrices \(Z_A,Z_B\), with normalized Whittaker functions \(W_A(1)=W_B(1)=1\). Their scalar Whittaker section \(f\) satisfies
\[
 f\left(\begin{pmatrix}g_A& *\\0&g_B\end{pmatrix}k\right)
 = |\det g_A|_p^{b/2}|\det g_B|_p^{-a/2}\,
   W_A(g_A)W_B(g_B),
 \qquad k\in\mathrm{GL}_{a+b}(\mathbb Z_p).
\]
Include any individual inducing twists in \(Z_A,Z_B\). On the open cell use
\[
 n(X)=\begin{pmatrix}I_b&X\\0&I_a\end{pmatrix},
 \qquad X\in M_{b,a}(\mathbb Q_p),
 \qquad w=\begin{pmatrix}0_{a,b}&I_a\\ I_b&0_{b,a}\end{pmatrix}.
\]
The relative height \(D_p(X)\) is the maximum \(p\)-adic absolute value of a \(b\)-minor of \([I_b,X]\), the bottom \(b\) rows of \(wn(X)\). Use product Haar measure giving \(M_{b,a}(\mathbb Z_p)\) volume one. Define the shell integral
\[
 c_p(k)=\int_{D_p(X)=p^k}f(wn(X))\psi_p(-X_{b,1})\,dX .
\]
Each shell is compact because the minors include every entry of \(X\) up to sign, and \(c_p(0)=1\).

**First shell.** One has
\[
 c_p(1)=-p^{-1}\operatorname{tr}(Z_A)\operatorname{tr}(Z_B^{-1}).
\]
Indeed, the minors include every square minor of \(X\) of order at most \(\min(a,b)\). Thus \(D_p=p\) is the set \(pX\in M_{b,a}(\mathbb Z_p)\) with reduction of rank exactly one. The integrand is constant on each additive coset of \(M_{b,a}(\mathbb Z_p)\), each of measure one.

Write a rank-one residue matrix as \(u v^{\mathsf T}\) and let \(i\) be the last nonzero position of \(u\), \(j\) the first of \(v\). Upper unipotent operations on the left and right reduce the residue matrix to \(rE_{ij}\), with \(r\ne0\). Lift these operations to integral upper unipotents. Conjugation through \(w\) gives one left action on the inducing Whittaker section by integral unipotents in the two Levi blocks, and one right action by an integral compact matrix. Both leave the value unchanged. The character is unchanged because \(X_{b,1}\) is unchanged. For each fixed \(i,j,r\) there are \(p^{i-1+a-j}\) residue matrices. This follows by taking \(u_i=1\), \(v_j=r\), and freely choosing the entries of \(u\) above \(i\) and of \(v\) after \(j\).

For the representative \(X=xE_{ij}\), with \(|x|_p=p\), right multiplication by \(w^{-1}\) gives the two-coordinate lower unipotent of entry \(x\) in rows \(j,a+i\). In these coordinates its compact reduction uses
\[
 \begin{pmatrix}1&0\\x&1\end{pmatrix}
 \begin{pmatrix}x^{-1}&1\\-1&0\end{pmatrix}
 =\begin{pmatrix}x^{-1}&1\\0&x\end{pmatrix}.
\]
The top Levi factor therefore has valuation \(+1\) at \(j\), and the bottom Levi factor valuation \(-1\) at \(i\). All other valuations are zero. A spherical Whittaker function vanishes on such a diagonal unless its valuations are weakly decreasing. Only \((i,j)=(b,1)\) survives. At these positions the two Whittaker values are \(p^{-(a-1)/2}\operatorname{tr}(Z_A)\) and \(p^{-(b-1)/2}\operatorname{tr}(Z_B^{-1})\). The parabolic modulus adds \(p^{-(a+b)/2}\). The \(p^{a+b-2}\) matrices for each pivot value and the character sum \(\sum_{r\in\mathbb F_p^\times}\psi_p(-r/p)=-1\) give the stated coefficient. This computation uses spherical Whittaker support and its two fundamental-weight evaluations. [Casselman–Shalika, Theorem 5.4](https://www.numdam.org/item/CM_1980__41_2_207_0.pdf)

In rank six take \(a=4,b=2\), two \(\phi\) blocks twisted by \(s_1,s_2\), and two trivial blocks twisted by \(t_1,t_2\). The first shell is then
\[
 c_p(1)=-\frac{\lambda_\phi(p)}p
           (p^{-s_1}+p^{-s_2})(p^{t_1}+p^{t_2}).
\]
The four mixed terms arise from the Satake trace of that single surviving geometric pivot. An unweighted count of the rank-one residue matrices would miss both the sign and the Maass coefficient.

**All shells from the relative local integral.** If \(wn(X)=m u k\) with \(m\) in the standard Levi, the bottom-row wedge of \(k\) is primitive. Thus \(|\det m_B|_p=D_p(X)\) and \(|\det m_A|_p=D_p(X)^{-1}\). Inserting \(D_p(X)^{-v}\) shifts the relative inducing exponent by \(v\). Induction in stages and the unramified open-cell Jacquet integral identify its generating series as
\[
 \sum_{k\ge0}c_p(k)p^{-kv}
   =\det\!\big(I-p^{-1-v} Z_A\otimes Z_B^{-1}\big).
\]
One obtains this normalization by taking the full spherical Jacquet integral for the unramified principal series and dividing by the two within-Levi integrals. First take \(v\) in the half-plane of absolute convergence, then identify power series there. In particular the signed integral vanishes for every \(k>ab\), even though the corresponding geometric shells are nonempty. This polynomial identity is a standard local input. The preceding first-shell calculation exhibits the actual pivot and cancellation in the arithmetic height model. [Open-cell integral and induction in stages, Lemma 6.2](https://hexagonmath.org/pdf/2611.00402v1)

## 2. Onset of a finite shell in the real Arthur boundary integral

For a single spherical summand of the \((a,b)\) constant term, take the generic Fourier coefficient of its Arthur correction. The unfolding survives only on the relative open cell. In the other cells some simple-root group is contained in the parabolic radical and integrating the nontrivial character over it gives zero. Normalize the within-Levi Whittaker functions at every finite place as in §1. Their original global scalar, including the intertwining scalar if present, is external to this calculation. The Arthur cutoff is a bound on the product of the real bottom-row covolume and the finite height \(\prod_p D_p(X_p)\).

At the real place write the positive Iwasawa diagonal as \(\operatorname{diag}(A_1,A_2)\) with positive diagonal blocks of lengths \(b,a\), respectively. The bottom rows in the surviving cell are \([A_1,X_\infty A_2]\). For \(Y=A_1^{-1}X_\infty A_2\) their covolume is
\[
 \det A_1\sqrt{\det(I_b+YY^{\mathsf T})}.
\]
The real Jacobian is \(J=(\det A_1)^a(\det A_2)^{-b}\). For a fixed integer height \(D=\prod_p D_p(X_p)\), write the ratio of the cutoff to \(D\det A_1\) as \(1+\eta\). Let \(K(Y)\) be the smooth real Levi Whittaker section times the real character in this chart. Before the sign of Arthur's subtraction, the shell's contribution is
\[
 \left(\prod_{p^k\parallel D} c_p(k)\right) J
 \int_{\det(I_b+YY^{\mathsf T})<(1+\eta)^2} K(Y)\,dY .
\]
This is zero for \(\eta\le0\). For \(\eta\downarrow0\) the integral equals
\[
 \operatorname{vol}(B_{ab})(2\eta)^{ab/2}\bigl(K(0)+O(\eta)\bigr).
\]
Cauchy–Binet gives \(\det(I_b+YY^{\mathsf T})=1+\|Y\|_{\rm F}^2+O(\|Y\|_{\rm F}^4)\) and bounds the domain inside the ball of radius \(\sqrt{2\eta+\eta^2}\). After rescaling, the domain differs from the unit ball by a layer of thickness \(O(\eta)\). It is centrally symmetric, so the linear Taylor term of \(K\) integrates to zero. The error is uniform on compact regular parameter sets with bounded \(C^2\) norm for \(K\).

For \((a,b)=(4,2)\) the leading real coefficient is \((2\pi^4/3)\eta^4 K(0)\). For \(D=p\) it multiplies the signed Hecke factor in §1 and the Jacobian. The formula is for one constant-term summand. In a full Arthur boundary, the other shuffles and parabolics must still be summed. [Arthur truncation, see Casselman's *Truncation exercises*, §3](https://personal.math.ubc.ca/~cass/research/pdf/etruncation.pdf)

### Exact comparison with the real volume alone

Let \(\mathcal V_{a,b}(R)\) be the volume of \(\det(I_b+YY^{\mathsf T})^{1/2}<R\), so it vanishes at \(R\le1\). For \(\Re w>a+b-1\),
\[
 \int_1^\infty \mathcal V_{a,b}(R) R^{-w}\frac{dR}{R}
 =\frac{\pi^{ab/2}}{w}
   \prod_{j=0}^{b-1}\frac{\Gamma((w-a-j)/2)}{\Gamma((w-j)/2)} .
\]
First integrate in \(R\). To evaluate the resulting matrix integral, write \(Y=(Y_0;v)\) with last row \(v\). For \(C=I_a+Y_0^{\mathsf T}Y_0\), the determinant is \(\det C\,(1+vC^{-1}v^{\mathsf T})\). Substitute \(v=uC^{1/2}\). The \(u\) integral contributes \(\pi^{a/2}\Gamma((w-a)/2)/\Gamma(w/2)\), leaving the same integral with one fewer row and exponent \(w-1\). Iteration proves the formula. In rank six, partial fractions or the two-row integral gives the full volume
\[
 \mathcal V_{4,2}(R)=\frac{2\pi^4}{15}(R-1)^4(4R+1),\qquad R>1.
\]

For \(a=2m,b=m\) the Mellin multiplier is the rational function
\[
 \frac{(2\pi)^{m^2}}{w\prod_{j=0}^{m-1}\prod_{k=1}^{m}(w-j-2k)} .
\]
In particular it cannot cancel a pole at \(w=\rho-1\) for \(1/2<\Re\rho<1\). More explicitly, form \(\sum_{D}(\prod_{p^k\parallel D}c_p(k))\mathcal V_{2m,m}(R/D)\). Its Mellin transform on a right half-plane is the multiplier above times the coherent finite-place shell series at \(1+w\) in the normalization of §3. The Euler differential operator with characteristic polynomial \(w\prod_{j,k}(w-j-2k)\) recovers the original discrete shell measure times \((2\pi)^{m^2}\), in the distribution sense in \(\log R\). This follows either by Mellin inversion or by differentiating the exponential-polynomial real volume extended by zero to \(R<1\). Thus pure real volume smooths the arithmetic sum by a known operator. Any additional cancellation through the real boundary must use the nonconstant Levi Whittaker sections or the sum over parabolic terms.

## 3. A global height bound that would force a zero restriction

Specialize to coherent exponents, with \(A\) made of \(m\) copies of the untwisted \(\phi\) and \(B\) made of \(m\) trivial blocks. Use the relative local Whittaker normalization of §1. This defines finite shell integrals without taking a limit of the globally normalized coefficient at coincident parameters. For \(D\ge1\) assemble the signed finite height coefficients
\[
 b_m(D)=D\prod_{p^k\parallel D}c_p(k).
\]
The factor \(D\) removes the \(1\) in the open-cell \(L\)-argument. The coherent local shell polynomial in the variable \(u=p^{-s}\) for the coefficients \(b_m(p^k)\) is \((1-\lambda_\phi(p)u+u^2)^{m^2}\). Thus the Mellin transform of the finite-place height coefficients is
\[
 \sum_{D\ge1}b_m(D)D^{-s}=L(s,\phi)^{-m^2}\qquad(\Re s>1).
\]
In rank six this is the fourth reciprocal power. One obtains it here from sums over finite-place matrices in a convergent half-plane, with no global scattering coefficient or continued geometric series required to define any \(b_m(D)\).

The exponentially smoothed height sum
\[
 H_m(X;s)=\sum_{D\ge1}b_m(D)D^{-s}e^{-D/X}
\]
converges for each \(X>0\) and \(s\in\mathbb C\). The local polynomials and polynomial bounds for the Satake parameters give at most polynomial growth in \(D\) for fixed \(m\). For sufficiently large \(\Re w\), termwise integration gives
\[
 \int_0^\infty H_m(X;s)X^{-w}\,\frac{dX}{X}
   =\Gamma(w)L(s+w,\phi)^{-m^2}.
\]
The integral from \(X\le1\) is entire in \(w\).

**Quantitative necessary growth at a zero.** Suppose \(\rho\) is a zero of order \(\ell\) in \(1/2<\Re s<1\), with \(L(s,\phi)=c(s-\rho)^\ell+O((s-\rho)^{\ell+1})\). Set \(q=m^2\ell\). Then
\[
  \limsup_{X\to\infty}
       \frac{|H_m(X;\rho)|}{(\log X)^q}
       \ \ge\ \frac{|c|^{-m^2}}{\Gamma(q+1)}.
\]
If the limsup is infinite there is nothing further to estimate. If it is a finite number \(A\), set \(X=e^t\). The integral on \(t\ge0\) is holomorphic for \(\Re w>0\) and agrees by continuation with the displayed Mellin transform after the entire term is added. As \(w=\epsilon\downarrow0\), the residue of \(\Gamma(w)\) and the leading order of \(L(\rho+w,\phi)^{-m^2}\) give modulus asymptotic to \(|c|^{-m^2}\epsilon^{-q-1}\). For every \(a>A\), the tail is bounded in modulus by \(a\int_0^\infty t^q e^{-\epsilon t}dt=a\Gamma(q+1)\epsilon^{-q-1}\), while the finite initial segment is bounded as \(\epsilon\downarrow0\). Let \(a\downarrow A\) to conclude.

In particular, a global geometric estimate \(H_m(X;s)=O_{m,s}((1+\log X)^{\kappa_m})\) with \(\kappa_m=o(m^2)\) along unbounded \(m\) would exclude every zero at which it holds. The fixed rank-six benchmark is a bound with \(\kappa_2<4\). A proof on an entire right-hand substrip would give its zero restriction. GRH for the fixed form would follow from such estimates across the right half of the critical strip and the functional equation. The exponent is the relevant part of the estimate. The implicit constant may depend on the rank and on the parameter. Any independent proof using height cancellation must retain this distinction when taking the height and rank limits.

**The zero-free direction.** If GRH holds for \(\phi\), then for each fixed \(m\) and \(s\) with \(\Re s>1/2\),
\[
 H_m(X;s)=L(s,\phi)^{-m^2}+O_{m,s,\epsilon}(X^{-\epsilon})
 \qquad \bigl(0<\epsilon<\min(1,\Re s-1/2)\bigr).
\]
Indeed the inverse \(L\)-function is polynomially bounded in every strictly interior right-hand strip. Apply Borel–Carathéodory to \(\log L\) on disks centered on a fixed line of absolute convergence, whose left edges stay strictly right of \(1/2\). Polynomial vertical growth for \(L\) bounds the real part of the logarithm above, and absolute convergence bounds the value at the center. In the inverse Mellin integral move the \(w\)-line to \(-\epsilon\). The gamma factor controls the tails and its pole at zero gives the displayed limit. Together with the necessary growth at a zero, this identifies exactly the needed type of improvement.

## 4. The contribution that remains after the local calculation

The local shell law explains rank amplification and specifies actual geometric sums to bound. It also shows that the coherent problem is a high convolution power of the same signed rank-three coefficients. Absolute values remove the needed cancellation. In the mixed angular test, taking the logarithm of a finite Euler product whose factors are zero-free on the rotation disk kills the angular harmonic by the mean-value property. Passing this finite identity to the continued family is exactly the unresolved step.

The first new global estimate to seek is cancellation under a **single cutoff on the product of heights across primes**, as in \(H_m\), while retaining the different \(P\)-constant-term shuffles from §2. The finite-place polynomial and the real-shell onset make both sides explicit. This note establishes a local boundary formula and a necessary global growth rate. It gives no independent estimate at the required scale and no new zero-free region.

The [weighted boundary Mellin calculation](MAASS_WHITTAKER_BOUNDARY_MELLIN.md) keeps the actual Levi Whittaker sections and sums the complete shuffles at this wall. The pure split retains the full pole order in rank six and in rank \(3m\).
