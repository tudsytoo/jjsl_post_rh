# A one-pole expansion for the Maass height sum

This note uses the [dyadic zero-count theorem](MAASS_ZERO_PACKET_RESTRICTIONS.md) to move the Mellin contour for the signed height sum through a wider near-edge region. The expansion applies to the arithmetic shells and to a smoothing of the [observable extracted from regular Arthur truncations](MAASS_REGULAR_HEIGHT_EXTRACTION.md). It keeps the possible Maass zero as an explicit term and bounds the rest uniformly in the rank.

## 1. Statement of the expansion

Fix the Maass form \(\phi\), write \(L(z)=L(z,\phi)\), and let \(L_T=\log T\). All assertions below are unconditional. For \(T\) sufficiently large depending on \(\phi\), take
\[
 s=\sigma+iT,\qquad 1-\frac{0.020}{L_T}\le \sigma\le 1+\frac1{L_T},
 \qquad q=m^2,\qquad 1\le m\le T^{1/3}.
\]
There is at most one zero \(\rho_*\) in
\[
 2T/3\le\Im z\le 4T/3,\qquad \Re z\ge1-0.105/L_T .
 \tag{1}
\]
If it exists it is simple. Indeed the region lies in the dyadic region with width \(0.110/\log(2T/3)\) from the zero-count theorem, where multiplicities were included.

Choose \(b\) from \(\{0.090,0.100\}\) and heights \(v_-,v_+\in[T/5,T/4]\) as follows. If (1) contains a zero, choose \(b\) so that \(|b-(1-\Re\rho_*)L_T|\ge 0.005\). At least one endpoint works. Choose \(v_\pm\) so that both \(T-v_-\) and \(T+v_+\) have distance at least \(T/100\) from \(\Im\rho_*\). If there is no such zero take \(b=0.100\) and \(v_\pm=T/4\). These choices depend on \(T\) and \(\phi\) only. Write \(\mathcal R_T\) for the rectangle of the shifted \(L\)-argument \(z=s+w\) between the vertical lines \(1-b/L_T\) and \(\sigma+2/L_T\), and the horizontal lines at \(T-v_-\) and \(T+v_+\).

The two observables below have the same Mellin integral
\[
 \mathcal H_m(X;s)=\frac1{2\pi i}\int_{(2/L_T)}
     \Gamma(w) X^w\left(\frac{R(s+w;s)}{L(s+w)}\right)^q\,dw .
 \tag{2}
\]
For the arithmetic shell sum \(H_m(X;s)\), take \(R=1\). For the regular Arthur height observable, take
\[
 r_\phi(z)=\prod_{\tau=\pm it_\phi}
               \frac{\Gamma_{\mathbb R}(z-1+\tau)}
                    {\Gamma_{\mathbb R}(z+\tau)},\qquad
 R(z;s)=\frac{r_\phi(z)}{r_\phi(s)}.
\]
To see the second identification, fix a regular diagonal \(a_0\) with \(C(s,a_0)\ne0\) as in the regular height calculation, and use
\[
 \mathcal H_m(X;s)
  =\frac{1}{C(s,a_0)r_\phi(s)^q}
      \int_0^\infty e^{-y} B_m(Xy;s,a_0)\,dy .
\]
The integral converges because \(B_m\) has polynomial growth. Its Mellin transform multiplies the original transform of \(B_m\) by \(\Gamma(1+w)\), and \(\Gamma(1+w)/w=\Gamma(w)\) gives (2). The original transform identity initially holds far to the right. One can move the Mellin line down to \(2/L_T\) since there \(\Re(s+w)>1\), and \(r_\phi\) has no poles in that half-plane. [Weighted boundary multiplier](MAASS_REGULAR_HEIGHT_EXTRACTION.md) · [Finite shell series](MAASS_RELATIVE_HEIGHT_SHELLS.md)

**The expansion.** Uniformly for \(2\le X\le\exp(TL_T/100)\), both observables satisfy
\[
 \mathcal H_m(X;s)=L(s)^{-q}
  +\mathbf 1_{\rho_*\in\mathcal R_T}\,
       X^{\rho_*-s}\mathcal P_{m,\rho_*,s}(\log X)
  +O_\phi\!\left(
      (\log T)^{C_\phi(q+1)}
          X^{\,1-b/L_T-\sigma}+e^{-T/5}\right).
 \tag{3}
\]
The indicator is zero if no zero exists. With \(w_0=\rho_*-s\), the polynomial is
\[
 \mathcal P_{m,\rho_*,s}(u)
   =\sum_{j=0}^{q-1}\frac{u^{q-1-j}}{(q-1-j)!j!}
      \left.\frac{d^j}{dw^j}
       \left[\Gamma(w)
          \left(\frac{(w-w_0)R(s+w;s)}{L(s+w)}\right)^q
       \right]\right|_{w=w_0}.
 \tag{4}
\]
When present, it has degree exactly \(q-1\) and leading coefficient
\[
 \frac{\Gamma(\rho_*-s)}{(q-1)!}
     \left(\frac{R(\rho_*;s)}{L'(\rho_*)}\right)^q .
 \tag{5}
\]
In particular, rank six has a cubic polynomial and its coefficient is nonzero in either normalization. Every zero with \((1-\Re\rho_*)L_T\le 0.080\) and \(|\Im\rho_*-T|\le T/5\) is strictly inside the contour and its real part is at least \(0.010/L_T\) to the right of the remainder line.

## 2. Inverse bound with the possible zero removed

The single-zero assertion gives the needed local inverse estimate even when (1) contains a zero. Uniformly for \(3T/4\le t\le 5T/4\) and
\(1-0.101/L_T\le u\le 1+3/L_T\), one has
\[
 |L(u+it)^{-1}|\ll_\phi
   (\log T)^{C_\phi}
   \max\!\big(1, |L_T(u+it-\rho_*)|^{-1}\big).
 \tag{6}
\]
If no zero exists, omit the factor involving \(\rho_*\). The estimate refers to points distinct from that zero.

For the proof center a disk at \(z_c=1+4/L_T+it\) with radius \(4.105/L_T\). The disk lies in (1), so the only possible zero in it is \(\rho_*\). If \(|z_c-\rho_*|\le 5/L_T\), use the holomorphic function \(G(z)=L(z)/[L_T(z-\rho_*)]\), extending across a zero if needed. Otherwise use \(G=L\) on the disk. In the first case no zero of \(G\) remains. The logarithm at the disk center is \(O_\phi(\log\log T)\), choosing the Euler-product branch for \(L\) and the logarithm of \(L_T(z_c-\rho_*)\) with bounded argument. The latter argument has modulus between \(4\) and \(5\). The bounds for \(|L|\) in the logarithmic neighborhood of one are the same as in the proof of (8) of the zero-count note. They also bound \(|L'|\) by \(L_T(\log T)^{C_\phi}\) by Cauchy's estimate on a slightly larger compact logarithmic neighborhood. In the deflated case, the line segment from \(z\) to \(\rho_*\) and this derivative bound show that \(|G|\ll_\phi(\log T)^{C_\phi}\) throughout the disk. Borel–Carathéodory for \(\log G\) on the smaller disk of radius \(4.101/L_T\) bounds the logarithm there by \(O_\phi(\log\log T)\). This proves (6). At a captured zero, the construction centered at \(t=\Im\rho_*\) also gives
\[
 (\log T)^{-C_\phi}
 \ \ll_\phi\ |L'(\rho_*)|/L_T
 \ \ll_\phi\ (\log T)^{C_\phi}.
 \tag{7}
\]
On a disk about \(\rho_*\) of radius \(10^{-4}/L_T\), the same argument and Cauchy's estimate bound the logarithmic derivative of \(G\) by \(O_\phi(L_T\log\log T)\). The fixed margin between \(0.100\) and \(0.101\) is enough for this disk.

## 3. Moving the contour and estimating the polynomial

Move the contour in (2) within the rectangle \(\mathcal R_T\). The zero-free width \(0.038/\log|\Im z|\) ensures that \(s\) is regular and, for any captured zero, \(\Re w_0\le -0.015/L_T\) for all sufficiently large \(T\). Thus the poles crossed are \(w=0\) and at most the pole of order \(q\) at \(w_0\). On the left and horizontal segments of the rectangle, (6) gives a power of \(\log T\) because the contour stays away from \(\rho_*\). The real gamma ratio in the Arthur observable is holomorphic and nonvanishing throughout the rectangle. Its modulus divided by \(|r_\phi(s)|\) is bounded above and below by fixed positive constants there, by Stirling. On the original vertical line it is enough to use the global bound \(O_\phi(T(\log T)^2)\) for its modulus after normalization. This follows from the positive real parts \(\Re(s+w-1)\gg 1/L_T\) and Stirling outside a fixed bounded ordinate range. The original line also stays in the half-plane of absolute Euler-product convergence.

On either horizontal segment and the exterior tails of the original line, the smoothing gamma factor contributes \(e^{-\pi T/10}\) up to polynomial factors. The height bound gives \(X^{2/L_T}\le e^{T/50}\), and the loss from raising any of the stated factors to \(q\) is \(e^{O_\phi(q\log T)}=e^{o(T)}\). This bounds all three discarded integrals by \(O_\phi(e^{-T/5})\). On the new line, \(X^{\Re w}=X^{1-b/L_T-\sigma}\). The absolute integral of \(\Gamma(w)\) along it is \(O(1+\log L_T)\). These estimates prove the error in (3). Taylor expansion of the analytic factors in the residue gives (4) and (5).

There is also a uniform leading-term estimate for (4) when the rank is small enough relative to the available height. Namely, with \(u=\log X\),
\[
 \mathcal P_{m,\rho_*,s}(u)=
 \frac{\Gamma(w_0)}{(q-1)!}
 \left(\frac{R(\rho_*;s)}{L'(\rho_*)}\right)^q u^{q-1}
 \left(1+O_\phi\!\left(\frac{q^2 L_T\log\log T}{u}\right)\right)
 \tag{8}
\]
once \(u\) is greater than a sufficiently large constant times \(q^2 L_T\log\log T\). The estimate is exact with the error omitted when \(q=1\). In fact let \(A(w)\) be the analytic factor in brackets in (4). On a disk of radius \(10^{-4}/L_T\) about \(w_0\), its log derivative is \(O_\phi(q L_T\log\log T)\). This follows from the deflated bound in §2 and the corresponding Stirling bounds for \(R'/R\) and \(\Gamma'/\Gamma\). The latter gamma function remains away from its poles by \(\gg 1/L_T\). On a disk of radius \(1/(C_\phi q L_T\log\log T)\), the ratio \(A(w)/A(w_0)\) is bounded. Cauchy's estimate then bounds the \(j\)-th Taylor coefficient relative to \(A(w_0)\) by \(O((C_\phi q L_T\log\log T)^j)\). In (4) the factorial ratio \((q-1)!/(q-1-j)!\) is at most \(q^j\). The resulting geometric sum proves (8). This distinguishes the range where the single leading coefficient suffices from the wider range where the full polynomial in (3) is needed.

## 4. Reading a nearby zero from height data at rank three

There is a test that removes the unknown constant term using only the values of the signed shell sum. Take \(s=1+iT\), \(m=1\), and suppose a zero satisfies
\[
 (1-\Re\rho_*)L_T\le 0.080,\qquad |\Im\rho_*-T|\le 1/L_T .
\]
Set \(u=\log X\) and assume
\[
 C_\phi L_T\log\log T\ \le u,\qquad
 u+2L_T\le TL_T/100
\]
with a sufficiently large constant. For either observable in (2) put \(h_j=\mathcal H_1(e^{u+jL_T};s)\) for \(j=0,1,2\). Then the first difference \(h_1-h_0\) is nonzero and
\[
 \frac{h_2-h_1}{h_1-h_0}
   = e^{(\rho_*-s)L_T}
       + O_\phi\big((\log T)^{C_\phi} e^{-0.010u/L_T}\big).
 \tag{9}
\]
The main term follows from (3) since \(q=1\) gives a single exponential. Its coefficient in the first difference has modulus \(\gg_\phi (\log T)^{-C_\phi}\) after removing \(e^{(\rho_*-s)u}\). Here \(|\Gamma(w_0)|\asymp L_T\), the ratio of real multipliers is bounded, (7) controls \(L'(\rho_*)\), and \(|e^{w_0L_T}-1|\gg1\) by the inner zero-free width. Divide the error in (3) by this lower bound and use the gap of \(0.010/L_T\) between the zero and the new contour. The exponentially small horizontal error is also absorbed in (9) in the stated height range. Since \(|\Im w_0 L_T|\le1\), the principal logarithm of the ratio recovers \(\rho_*\) to the error in (9) divided by \(L_T\).

More directly, the existence of such a zero forces
\[
 |h_1-h_0|\gg_\phi (\log T)^{-C_\phi}\exp(-0.080u/L_T)
\]
in this range. A sufficiently strong independent upper bound on this one height difference would therefore exclude zeros in the stated local window. The zero-count theorem is what turns the difference into a test for one isolated pole. The present expansion supplies an error estimate and this necessary lower bound. It gives no further zero-free region on its own.

## 5. Cancellation near the critical line on a density-one set of heights

The one-pole expansion is uniform in \(T\) near one. A published zero-density theorem gives a deeper contour for most ordinates. In the following result the exclusion of bad windows follows from that theorem. The resulting estimate concerns the signed arithmetic and regular-boundary height sums, with explicit rank dependence.

Fix \(A>5\), take \(L_T=\log T\), \(H=L_T^A\), \(d_T=\log L_T/L_T\), and put
\[
 \sigma_0=\frac12+(A+32)d_T .
\]
For all sufficiently large \(T\) there is an exceptional set \(\mathcal E_T\subset[T,2T]\) of measure \(O_{\phi,A}(T/L_T^6)\). For every \(t\in[T,2T]\setminus\mathcal E_T\), both observables in (2) satisfy
\[
 \boxed{\displaystyle
 \mathcal H_m(X;s)=L(s)^{-q}
   +O_{\phi,A}\!\left(
      \exp\!\left(C_{\phi,A}(q+1)\frac{L_T^2}{\log L_T}
                     -d_T\log X\right)+e^{-H}\right)}
 \tag{10}
\]
uniformly for
\[
 \sigma_0+2d_T\le \Re s\le 1,\qquad \Im s=t,\qquad
 1\le m\le L_T^{(A-3)/2},\qquad 2\le X\le \exp(H/100).
\]
For instance \(A=6\) gives an estimate on \(\Re s\ge\tfrac12+40\log\log T/\log T\) for \(m\le(\log T)^{3/2}\). For \(\exp(H/200)\le X\le\exp(H/100)\) the error tends to zero faster than any negative power of \(\log T\), uniformly in that range of ranks.

To prove this, use the fixed-form zero count of Sankaranarayanan and Sengupta,
\[
 N_\phi(\sigma,U)\ll_\phi U^{4(1-\sigma)/(3-2\sigma)}(\log U)^{26}
 \quad\left(\sigma\ge\frac12+\frac1{\log U}\right).
\]
At \(\sigma=\sigma_0=\tfrac12+\delta\) its exponent is \(1-\delta/(1-\delta)\le1-\delta\). For \(U=3T\) the bound is \(O_\phi(T L_T^{26-(A+32)})\). Let \(\mathcal E_T\) be the intersection with \([T,2T]\) of the closed intervals of radius \(H+3\) around each of the counted ordinates. This proves the measure assertion and gives a zero-free rectangle \(\Re z\ge\sigma_0,\ |\Im z-t|\le H+3\) for \(t\notin\mathcal E_T\). [Sankaranarayanan–Sengupta, Theorem 1](https://www.impan.pl/shop/en/publication/transaction/download/product/83610)

For \(|v-t|\le H\), use a disk of radius \(2-\sigma_0\) centered at \(2+iv\). A holomorphic logarithm of \(L\) there takes its Euler-product value \(O_\phi(1)\) at the center. Polynomial vertical growth of \(L\) on the disk gives \(\Re\log L\ll_\phi L_T\). Apply Borel–Carathéodory with inner radius \(2-\sigma_0-d_T\). Along \(\Re z\ge\sigma_0+d_T\), up to \(\Re z=2\), this bounds
\[
 |L(z)^{-1}|\le\exp(C_\phi L_T/d_T).
\]
The ordinary Euler product handles \(\Re z\ge2\). The estimate uses a disk contained in the zero-free rectangle for every ordinate on the moving contour, including its horizontal ends.

Use \(\Re w=2\) as the initial line in (2), where the Mellin integral has the same value by absolute convergence and a contour shift within \(\Re(s+w)>1\). Truncate it at \(|\Im w|=H\), then shift to \(\Re w=-d_T\). Only the pole at zero is crossed. On the new vertical line the inverse bound raised to \(q\) gives \(\exp(O_\phi(q L_T/d_T))\). The real multiplier \(R\) is bounded on the rectangle by Stirling, since \(\Im(s+w)\asymp T\). The integral of \(|\Gamma(w)|\) on the new line is \(O(1+|\log d_T|)\). This yields the first error in (10). On the horizontal segments and the original tails, the bound \(\log X\le H/100\) controls \(X^{\Re w}\) by \(e^{H/50}\). The remaining factors other than \(\Gamma(w)\) cost at most \(\exp(O_{\phi,A}(q L_T/d_T+q L_T))=e^{o(H)}\). On the exterior right-line tails use \(R=O_\phi(T)\) for the Arthur observable, since there \(\Re(s+w)>2\) and \(r_\phi(s)\asymp T^{-1}\) in modulus. Stirling on \(\Gamma(w)\) now gives the second error in (10).

This result approaches the critical line with growing rank on a set of ordinates of relative measure \(1-O_{\phi,A}((\log T)^{-6})\). It does not exclude zeros in the removed windows. In particular an independent estimate covering those windows is still necessary for a fixed-width zero-free region at every height.

The [exceptional-height packet expansion](MAASS_EXCEPTIONAL_HEIGHT_PACKETS.md) keeps every residue crossed by a near-critical contour at each ordinate. Its Hankel determinant cancels all powers of interzero distances in the residue normalization.
