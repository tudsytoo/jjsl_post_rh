# Maass height packets at exceptional ordinates

The [one-pole calculation](MAASS_ONE_POLE_HEIGHT_EXPANSION.md) gives a contour valid at every ordinate near one and a pole-free contour near the critical line outside exceptional windows. Here the latter contour is moved at **every** ordinate, keeping the finite packet of residues it crosses. A determinant of the residue packet has an exact formula in which all dependencies on inverse powers of interzero distances cancel. The estimates apply to the arithmetic shell sum and to the smoothed regular Arthur observable.

## 1. A contour at every ordinate

Fix the even level-one form \(\phi\), put \(L(z)=L(z,\phi)\), and take \(A>4\), \(L_T=\log T\), \(H=L_T^A\). Use \(s=1+it\), \(T\le t\le2T\), and rank \(3m\) with
\[
 1\le m\le L_T^{(A-2)/2},\qquad q=m^2 .
\]
Write \(\mathcal H_m\) for either observable in (2) of the one-pole note, using \(R(z;s)=1\) for the arithmetic shell sum and \(R(z;s)=r_\phi(z)/r_\phi(s)\) for the regular Arthur observable. The starting line below is \(\Re w=1\) in
\[
 \mathcal H_m(X;s)
  =\frac1{2\pi i}\int_{(1)}
       \Gamma(w)X^w\big(R(s+w;s)/L(s+w)\big)^q\,dw.
 \tag{1}
\]
This uses the same Mellin transform, with a change of line within absolute convergence.

There are heights \(v_\pm\in[H,H+1]\) and a line
\[
 \frac12+\frac1{L_T}\le b\le\frac12+\frac2{L_T}
\]
such that, for all \(2\le X\le e^{H/4}\),
\[
 \boxed{\displaystyle
 \mathcal H_m(X;s)=L(s)^{-q}
      + \sum_{\rho\in\mathcal Z}
          X^{\rho-s}P_\rho(\log X)
      +O_{\phi,A}\!\left(
          e^{C_{\phi,A}(q+1)L_T\log L_T}X^{b-1}+e^{-H}\right).}
 \tag{2}
\]
The packet \(\mathcal Z\) consists of the distinct zeros with \(\Re\rho>b\) and \(t-v_-<\Im\rho<t+v_+\). Its ordinates can coincide, and its zeros can have arbitrary multiplicity. If \(\ell_\rho\) is the multiplicity, let \(d_\rho=q\ell_\rho\) and
\[
 c_\rho=\left.\frac{L(z)}{(z-\rho)^{\ell_\rho}}\right|_{z=\rho}.
\]
Then \(P_\rho\) has degree exactly \(d_\rho-1\), with leading coefficient
\[
 \frac{\Gamma(\rho-s)}{(d_\rho-1)!}
       \left(\frac{R(\rho;s)}{c_\rho}\right)^q .
 \tag{3}
\]
The lower coefficients are the Taylor terms of \(\Gamma(w)R(s+w;s)^q[(w-\rho+s)^{\ell_\rho}/L(s+w)]^q\) at \(w=\rho-s\), divided by the respective factorials from \(X^w\). Each captured point is a genuine pole. The right half-strip has no zeros at \(\Re z=1\), and the real-place multiplier is regular and nonzero at the captured ordinates.

**Choosing the lines.** The fixed-form local count is \(O_\phi(L_T)\) per unit ordinate interval, including multiplicities. Take both horizontal lines at distance \(\gg_\phi L_T^{-1}\) in ordinate from every zero, by deleting short intervals in the available unit intervals. To choose the vertical line, there are \(O_\phi(HL_T)\) relevant zeros with \(|\Im\rho-t|\le H+3\). Delete intervals about their real parts from the segment \([1/2+1/L_T,1/2+2/L_T]\), with radii a sufficiently small constant times \(1/(HL_T^2)\). The remaining line is at distance \(\gg_\phi 1/(HL_T^2)\) from every zero it can approach. The construction selects the lines jointly for all \(m\) and \(X\). [Sankaranarayanan–Sengupta, Lemma 3.6 and Theorem 1](https://www.impan.pl/shop/en/publication/transaction/download/product/83610)

**Inverse estimate and proof.** At any ordinate \(v\) on the relevant segments, center a disk at \(2+iv\). Choose an outer radius in \([1.8,1.9]\) at distance \(\gg_\phi 1/L_T\) from the distances of all zeros from its center. There are \(O_\phi(L_T)\) such zeros in a fixed neighborhood, by the same local count. Divide \(L(z)\) by the factors
\((z-\rho)^{\ell_\rho}/(2+iv-\rho)^{\ell_\rho}\) for the zeros inside the disk. This preserves the value at the center \(2+iv\) and gives a zero-free function in the disk. On its circumference the logarithm of its modulus is \(O_\phi(L_T\log L_T)\) from above. This uses polynomial growth for \(L\) and the chosen distance on the circle. Borel–Carathéodory on the inner disk of radius \(1.6\), together with the Euler-product value at the center, gives the same bound for the modulus of a holomorphic logarithm on the inner disk. Restore the removed factors at a point at distance \(\gg_\phi 1/(HL_T^2)\) from the zeros. They cost at most \(\exp(O_{\phi,A}(L_T\log L_T))\) in the reciprocal. Hence the inverse bound on the three new contour segments is \(\exp(O_{\phi,A}(L_T\log L_T))\) before taking its \(q\)th power.

Now move (1) to \(\Re w=b-1\) at the chosen heights. The residues are exactly (3) and the constant at \(w=0\). The real-place multiplier and its inverse are bounded on this rectangle since every ordinate there is \(\asymp T\). The gamma factor is integrable on the new vertical line. On the horizontal segments and the original exterior tails its exponential decay is at least \(e^{-\pi H/2}\) up to polynomial factors. Use \(X\le e^{H/4}\) and \(q L_T\log L_T=o(H)\). On the initial line, the Euler product is absolute, and the real multiplier on the far tails is \(O_\phi(T)\) by the gamma ratio formula. This gives the second error in (2).

For \(H/8\le\log X\le H/4\) the absolute error is \(e^{-\Omega(H)}\) for every \(t\), after the pole packet is removed. On the natural scale \(X^{-1/2}\) the first error in (2) retains the loss \(X^{b-1/2}\exp(C_{\phi,A}(q+1)L_T\log L_T)\). A zero just to the right of the cutoff may be smaller than this error. The zero-density theorem bounds how often the packet is nonempty. It is not used to select the contour or bound the inverse on it.

## 2. A determinant that does not lose powers of the spacing

Suppose \(\mathcal Z\ne\varnothing\). In this section use only the exact exponential polynomial on the right of (2), after removing the constant and the analytic error. Label its poles \(w_i=\rho_i-s\), write \(d_i=q\ell_i\), and put \(D=\sum_i d_i\). For \(y\in\mathbb R\) set
\[
 E(y)=\sum_i e^{w_i y}P_{\rho_i}(y),\qquad
 z_i=e^{h w_i},\qquad 0<h\le\frac1{4(H+1)}.
\]
The first difference \(E(y+h)-E(y)\) cancels the constant term of the full expansion. The small step \(h\) makes all \(z_i\) distinct. Form the \(D\) by \(D\) Hankel matrix
\[
 M(y)_{jk}=E(y+(j+k+1)h)-E(y+(j+k)h),
 \qquad 0\le j,k<D.
\]
Define the locally deflated \(L\)-function
\[
 F(z)=L(z)\Big/\prod_{i}(z-\rho_i)^{\ell_i}.
\]
It is entire with nonzero values at the captured zeros. Then
\[
\begin{aligned}
 |\det M(y)|
 &= \prod_i
   \left| e^{y w_i}(z_i-1)\Gamma(w_i)
            \left(\frac{R(\rho_i;s)}{F(\rho_i)}\right)^q\right|^{d_i}
      |h z_i|^{d_i(d_i-1)}\\
 &\quad{}\times
   \prod_{i<j}
       \left|\frac{z_j-z_i}{\rho_j-\rho_i}\right|^{2d_i d_j}.
 \tag{4}
\end{aligned}
\]
In particular two arbitrarily close zeros do not force this determinant to be small through a power of their distance. The same formula treats a multiple zero through its larger block of polynomial height terms.

To prove (4), write the sequence of first differences as \(\sum_i z_i^k Q_i(k)\), where \(\deg Q_i=d_i-1\). By (3) the leading coefficient of \(Q_i\) is
\[
 B_i=\frac{e^{yw_i}(z_i-1)h^{d_i-1}\Gamma(w_i)}{(d_i-1)!}
          \left(\frac{R(\rho_i;s)}{c_{\rho_i}}\right)^q.
\]
Factor the Hankel matrix as \(VUV^{\mathsf T}\) with columns \(V_{j,(i,r)}=j^r z_i^j\) for \(0\le r<d_i\). The \(i\)-th block of \(U\) has entries \(\binom{r+s}{r}[x^{r+s}]Q_i(x)\), and vanishes on the far side of its anti-diagonal. The anti-diagonal therefore gives the modulus \(|B_i|^{d_i}\prod_{r=0}^{d_i-1}\binom{d_i-1}{r}\). The confluent Vandermonde for \(V\) follows by replacing \(j^r\) by the falling factorial polynomials. Its modulus is
\[
 \prod_i |z_i|^{d_i(d_i-1)/2}\prod_{r=0}^{d_i-1}r!
                  \prod_{i<j}|z_j-z_i|^{d_i d_j}.
\]
After multiplying, all factorials cancel. For the remaining factors use
\(c_{\rho_i}=F(\rho_i)\prod_{j\ne i}(\rho_i-\rho_j)^{\ell_j}\).
Each pair has a denominator with exponent \(q d_i\ell_j+q d_j\ell_i=2d_i d_j\). This proves the exact cancellation in (4).

**A lower bound independent of the gap.** Uniformly for the captured zeros, for \(y\ge0\),
\[
 |\det M(y)|\ \ge\
 h^{D^2}
 \exp\!\left(
       y\sum_i d_i(\Re\rho_i-1)
       - C_{\phi,A}\big(D^2 + D H + q D L_T\big)\right).
 \tag{5}
\]
Indeed \(h|\Im(w_i-w_j)|\le1/2\) and the real parts of the \(w_i\) stay in a bounded interval. Consequently \(|(z_j-z_i)/(\rho_j-\rho_i)|\gg h\). Likewise \(|z_i-1|\gg h|w_i|\), so the gamma identity \(w_i\Gamma(w_i)=\Gamma(1+w_i)\) and Stirling give \(|(z_i-1)\Gamma(w_i)|\gg h e^{-\pi|\Im w_i|/2}\). The multiplier \(R(\rho_i;s)\) is bounded away from zero. To bound \(|F(\rho_i)|\) from above, first divide by all factors of the product whose zeros lie within distance one of \(\rho_i\), including its own. On the circle of radius two about \(\rho_i\) every such factor has modulus at least one. Polynomial vertical growth of \(L\) and the maximum modulus principle bound the quotient at the center by \(T^{C_\phi}\). Each remaining factor being divided out at \(\rho_i\) has modulus at least one, so the same bound holds for \(F(\rho_i)\). Collecting the powers of \(h\) in (4) gives exactly \(D^2\).

Thus the exact residue sequence has Hankel rank \(D=q\sum_i\ell_i\), even if individual residues are large and cancel at some samples. One way to see the upper bound is that the columns lie in the span of the same \(D\) exponential-polynomial sequences. The lower bound is (4). Formula (5) also bounds the largest of the \(2D\) first differences from below, by Hadamard's inequality. This lower bound pays for the smooth gamma tails and the dimension, but it has no minimum-gap parameter.

The same factorization recovers the zero locations from the exact packet by a confluent Prony calculation. If \(M_1(y)\) is formed by shifting every sample in \(M(y)\) by one step \(h\), the eigenvalues of \(M_1(y)M(y)^{-1}\) are \(z_i\), with algebraic multiplicities \(d_i\). Indeed the shift on the polynomial basis for the \(i\)-th summand is upper or lower triangular with constant diagonal \(z_i\). The factorization \(M=VUV^{\mathsf T}\) conjugates that shift. Since \(|h\Im w_i|<1\), the principal logarithm recovers \(\rho_i=s+h^{-1}\log z_i\), and dividing each multiplicity by \(q\) gives \(\ell_i\). The determinants themselves satisfy the exact identity
\[
 \frac{\det M(y+u)}{\det M(y)}
       =\exp\!\left(u\sum_i d_i(\rho_i-s)\right)
\]
for real \(u\). These statements are exact for the residue packet. Recovering the locations from approximate height samples also requires stability for the measured matrices. [Batenkov–Yomdin on confluent Prony systems](https://journalofsingularities.org/volume10/article1.html)

For the two observables, use the same cutoffs and packet. Their determinant ratio in absolute value is
\[
 \frac{|\det M_{\rm Arthur}(y)|}{|\det M_{\rm arith}(y)|}
     =\prod_i
          \left|\frac{r_\phi(\rho_i)}{r_\phi(s)}\right|^{q d_i}
     =\exp\!\left(O_\phi(q D H/T)\right).
 \tag{6}
\]
The first equality is (4); the remaining factors agree exactly. Stirling gives \(r_\phi'(z)/r_\phi(z)=O_\phi(T^{-1})\) on the segments joining \(s\) and the \(\rho_i\). Since \(D=O_\phi(qHL_T)\) and the rank and \(H\) grow only as powers of \(L_T\), the ratio tends to one uniformly even for packets with very small spacing. This compares the arithmetic and geometric pole contributions precisely in the windows where a pole-free estimate fails.

## 3. Testing the actual height data

For \(X=e^y\) write \(Y_j=\mathcal H_m(e^{y+jh};s)\) for \(0\le j\le 2D-1\), all within the range of (2), and apply the same Hankel construction to \(Y_{j+1}-Y_j\). If \(\epsilon\) bounds the error in (2) on this height interval, there is a direct certification inequality. Suppose \(B\) bounds the modulus of each actual first difference. Multilinearity of the determinant and Hadamard's inequality bound the difference between the measured determinant and (4) in modulus by
\[
 D^{D/2}\big((B+2\epsilon)^D-B^D\big).
 \tag{7}
\]
Each term in the determinant difference has at least one column from an error matrix with entries bounded by \(2\epsilon\). The column norms of the measured matrix are bounded by \(\sqrt D B\); summing over the chosen error columns gives (7). A lower bound from (5) larger than the right side of (7) certifies that the measured determinant is nonzero. Even without evaluating the determinant, Hadamard's inequality gives the necessary condition
\[
 B+2\epsilon\ \ge\ \frac{|\det M(y)|^{1/D}}{\sqrt D}.
\]
An independent upper bound on those differences can contradict (5) when the bounds are separated. This is a spacing-independent finite-data criterion.

### A certificate for locations in clusters

Use one additional height sample to form the shifted measured matrix \(\widetilde M_1\) as well as the unshifted \(\widetilde M\). Write \(\mathcal K=\max(1,\|M\|,\|M_1\|)\) for the Euclidean operator norm bound of the exact matrices and set \(\eta=2D\epsilon\). Both matrix errors have operator norm at most \(\eta\). An upper bound for \(\mathcal K\) can also be obtained from the actual sample values and this error bound, or by moving the pole packet contour as in §1. In particular the estimates do not need separate bounds for individual residues with nearly coincident poles.

Choose \(r\in(0,1/4)\) such that
\[
 r^D>\frac{3D\eta(3\mathcal K+3\eta)^{D-1}}{|\det M|}.
 \tag{8}
\]
Then \(\widetilde M\) is invertible and every connected component of the union of the disks \(|z-z_i|<r\) contains the same **total algebraic multiplicity** of eigenvalues for the measured pencil as for the exact one. To see this, first note that (8) implies \(\eta\mathcal K^{D-1}<|\det M|\), so the smallest singular value of \(M\) exceeds the error. For \(|z|\le2\), perturbing \(\det(zM-M_1)\) by the matrix errors changes it by at most \(3D\eta(3\mathcal K+3\eta)^{D-1}\) by multilinearity and Hadamard's inequality. The exact determinant is \(\det M\prod_i(z-z_i)^{d_i}\). On each component boundary the modulus is at least \(|\det M|r^D\). Rouché's theorem gives the claim, taking \(r\) away from finitely many disk tangencies, which the strict inequality permits. On these disks the principal logarithm is regular and its derivative is bounded uniformly. Thus the cluster locations in the Maass parameter are recovered with error \(O(r/h)\) in the sense of membership in these unions and with the correct count per component. A count for two separate zeros inside one such component requires a smaller \(r\). The measured error and the determinant lower bound (5) are the quantities that enter (8).

The error estimate in (2) controls the remainder after removing the residues at every ordinate. It does not on its own make (7) smaller than (5) for a general large packet. In particular \(D\) can grow and poles near the horizontal endpoints are exponentially damped. The packet determinant is an exact observable and gives a quantitative target for another estimate. It does not exclude off-line zeros by itself.

## 4. An exact mean-square criterion for the fixed Maass form

The previous sections give finite-window estimates. One fixed height observable also gives a global criterion with an exact exponent, once the known real-place poles are removed. This criterion uses all \(X\) and fixes the base point and rank in advance.

Let
\[
 \Theta_\phi=\sup_{\rho:\;\Lambda(\rho,\phi)=0}\Re\rho .
\]
The supremum is over nontrivial zeros. Fix one \(m\ge1\), one real \(t_0>1+|t_\phi|\), \(s_0=1+it_0\), and any \(h>0\). For a function of \(X\) let \(\mathcal S_h f(X)=f(e^h X)\). In the regular Arthur normalization put
\[
 Q_h(Z)=(Z-1)
   \prod_{\tau=\pm t_\phi}
        (Z-e^{ih(\tau-t_0)})^q,\qquad
 D_{\rm Arthur}(X)=Q_h(\mathcal S_h)\mathcal H_m(X;s_0).
\]
Use the same filter on the arithmetic observable, or just use \(Q_h(Z)=Z-1\) there, and call the result \(D_{\rm arith}(X)\). All factors of the filter have roots on the unit circle. The pure split defining the regular Arthur observable is regular at this base point. Equivalently one can take its holomorphic continuation from the adjacent \(1/2<\Re s<1\) region in the compact-height shell formula.

For either filtered function \(D\) one has
\[
 \boxed{\displaystyle
 \limsup_{X\to\infty}
       \frac{\log\int_X^{2X}|D(Y)|^2\,dY/Y}{\log X}
       =2(\Theta_\phi-1).}
 \tag{9}
\]
In particular the following bound for the **single fixed** geometric observable is equivalent to GRH for \(L(s,\phi)\):
\[
 \int_X^{2X}|D_{\rm Arthur}(Y)|^2\,\frac{dY}{Y}
       \ll_{\phi,m,t_0,h,\varepsilon} X^{-1+\varepsilon}
 \qquad\text{for every }\varepsilon>0.
 \tag{10}
\]
The arithmetic observable satisfies the same equivalence. This gives one independent mean-square bound to seek. It does not require choosing a test after seeing a zero or knowing which height windows are exceptional.

**Mellin transform and removal of the known poles.** For sufficiently large \(\Re w\), the Mellin transform against \(X^{-w}dX/X\) of either filtered observable is
\[
 Q_h(e^{hw})\,\Gamma(w)
       \left(\frac{R(s_0+w;s_0)}{L(s_0+w)}\right)^q.
 \tag{11}
\]
A scaling \(X\mapsto e^h X\) multiplies this transform by \(e^{hw}\). For the Arthur observable \(r_\phi(s_0+w)\) has possible poles with \(\Re(s_0+w)>0\) only at \(s_0+w=1\pm it_\phi\), from the two real gamma factors in its numerator. The filter cancels both possible poles with their full rank order. It also cancels the simple gamma pole at \(w=0\). In the region \(\Re(s_0+w)>0\), no other poles arise from these factors. At a Maass zero \(w=\rho-s_0\), the gamma and real multiplier are holomorphic and nonzero. Also \(\Re w<0\) since \(L\) has no zeros on the line one, so \(|e^{hw}|<1\) and the filter cannot cancel it. Thus every zero in the critical strip produces a genuine pole of order \(q\operatorname{ord}_{\rho}L\).

**Upper bound for (9).** Fix \(\theta>\Theta_\phi\). On a closed strip \(\Re z\ge\theta\) of bounded width, \(L(z)^{-1}\) has a polynomial bound in the ordinate. To see this when \(\theta\le1\), choose \(\Theta_\phi<\theta_0<\theta\), center fixed-radius disks in the absolute convergence region, and apply Borel–Carathéodory to the logarithm. The disks stay in \(\Re z>\theta_0\), the logarithm is bounded at their centers by absolute convergence, and its real part is bounded above by \(O(\log(2+|\Im z|))\) by polynomial growth of \(L\). The convergence region handles the right side of the strip. Since \(\Theta_\phi\ge1/2\) by the functional equation and the existence of nontrivial zeros, one can move the inverse Mellin line for (11) to \(\Re w=\theta-1\) without another gamma pole. The poles at \(\Re(s_0+w)=1\) were removed, and there are no Maass poles to the right of the new line. Stirling gives convergence on the new line and decay on the horizontal ends. Therefore \(D(X)=O_\theta(X^{\theta-1})\). If \(\Theta_\phi=1\), simply take \(\theta>1\) in the absolute convergence half-plane. Letting \(\theta\downarrow\Theta_\phi\) proves the upper bound for (9).

**Lower bound for (9).** If the limsup in (9) were smaller than \(2(\Theta_\phi-1)\), there would be a \(\theta'<\Theta_\phi\) with the dyadic mean-square estimate \(O(X^{2(\theta'-1)})\). By Cauchy–Schwarz, the contribution of a dyadic interval \([X,2X]\) to the absolute Mellin integral for \(D\) is \(O(X^{\theta'-1-\Re w})\). Summing normally on compact subsets gives a holomorphic function on \(\Re w>\theta'-1\). The integral from \(X\le1\) is entire in \(w\), since the smoothed arithmetic sum decays exponentially as \(1/X\to\infty\). For the Arthur observable this follows from \(B_m(U;s_0,a_0)=0\) for \(U<1\) and its polynomial growth, in the smoothing integral \(\int_0^\infty e^{-y}B_m(Xy;s_0,a_0)\,dy\). Fixed finite dilations preserve this decay. By continuation the holomorphic function must agree with (11) on this half-plane. A zero with \(\Re\rho>\theta'\) exists by the definition of \(\Theta_\phi\), and its pole contradicts that holomorphy. This proves (9) and the criterion (10).

### The unconditional bound for this single observable

The zero-free part of the positive packet theorem does give global cancellation for the filtered data. With \(m,t_0,h\) fixed, both normalizations satisfy
\[
 |D(X)|\ll_{\phi,m,t_0,h}
      \exp\!\left(-c\frac{\log X}{\log\log X}\right)
 \tag{12}
\]
for all sufficiently large \(X\), with some \(c>0\). Thus the mean square in (10) tends to zero. The estimate still allows the exponent in (9) to be zero.

For the proof set \(U=\log X\). The zero-free region from the packet theorem, together with nonvanishing on the line one on any bounded ordinate interval, gives a zero-free rectangle \(\Re z\ge1-0.025/\log U\), \(|\Im z|\le2U+1\), for large \(U\). In the thinner rectangle \(\Re z\ge1-0.010/\log U\), up to \(1+1/\log U\), and \(|\Im z|\le2U\), the inverse is \((\log U)^{O_\phi(1)}\). This is the logarithmic disk argument of §6 of the [zero-packet note](MAASS_ZERO_PACKET_RESTRICTIONS.md), with the disk centered at \(1+4/\log U+iv\). To make the bound uniform for \(|v|\le2U\), apply the same three-lines argument with Gaussian width \(U\) and Euler-product line \(1+1/\log U\). It bounds \(\log|L|\) above by \(O_\phi(\log\log U)\) in the disk. The Euler-product logarithm at the center has the same bound.

In (11), the filter times the smoothing and real-place multipliers is bounded near each of its removed poles. In the strip \(-0.010/\log U\le\Re w\le1/\log U\) it has exponential vertical decay up to fixed polynomial factors at large imaginary part, by Stirling. Truncate its inverse Mellin integral at height \(U\), starting on the line \(1/\log U\), and move to \(-0.010/\log U\). The new vertical integral is \(O((\log U)^C X^{-0.010/\log U})\). The initial exterior tails and the horizontal pieces are exponentially small in \(U\): the largest height factor is \(\exp(U/\log U)\), while \(\Gamma(w)\) contributes \(\exp(-\pi U/2)\) at the ends. The remaining factors there are bounded by powers of \(\log U\) or \(U\) for fixed \(m\). This yields (12), for instance with any fixed \(c<0.010\). A bound of the power size in (10) remains the precise outstanding estimate.
