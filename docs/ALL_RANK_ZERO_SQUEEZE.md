# What the full Jorgenson–Lang ladder could prove

Jorgenson described an infinite tower of zeta-type functions obtained from regularized heat traces and Gauss transforms. He and Lang expected the rank-\(n\) functional equation to involve the functions at lower ranks. The constructions below use parabolic Eisenstein periods as a concrete way to ask what unbounded rank can do for individual lower-rank zeros. [Jorgenson's account, pp. 31–32](https://www.math.wustl.edu/~sk/books/langII.pdf) · [Jorgenson–Lang, *The heat kernel, theta inversion and zetas on \(\Gamma\backslash G/K\)*](https://ideas.repec.org/h/spr/sprchp/978-1-4614-1260-1_13.html)

## 1. Reflection is exponentially distinguishable

Let \(z=\beta+i\gamma\) be a nonreal zero of the standard \(L\)-function of a fixed even level-one Hecke–Maass form \(\phi\), with \(0<\beta<1\). Write \(z^*=1-\bar z\). Paper A gives the inner product of the normalized waves \(\widehat E_{m,z}\) and \(\widehat E_{m,z^*}\) induced from \((\phi,\mathbf1)^m\) on \(\mathrm{GL}_{3m}\). With \(d=2m-1\) and \(\delta=\beta-\tfrac12\),
\[
  \big|\langle \widehat E_{m,z},\widehat E_{m,z^*}\rangle\big|
   =(1-4\delta^2)^{d/2}.
\]
The exponent amplifies every fixed displacement, and the transition \(\delta=c/\sqrt d\) gives the limit \(e^{-2c^2}\). An independent lower bound \(\exp(-o(d))\) for this same reflected overlap for a fixed hypothetical zero would force \(\delta=0\). More quantitatively, a lower bound \(e^{-d\varepsilon}\) gives \(|\delta|\le\frac12\sqrt{1-e^{-2\varepsilon}}\).

The Gram kernel itself cannot supply such a bound. After removing the truncation phase, its normalized form is
\[
  K_d(z,w)
  =\left(\frac{2\sqrt{\Re z\,\Re w}}{z+\bar w}\right)^d.
\]
For every \(z\) in the right half-plane, the rank-one vector \(\sqrt{2\Re z}\,e^{-zx}\) in \(L^2(\mathbb R_+,dx)\) has norm one. Taking its \(d\)-fold tensor power realizes \(K_d\), even for an arbitrarily prescribed set of symmetric off-line pairs. Positivity at all ranks and the limit \(K_d\to I\) on distinct points allow such pairs. Any squeezing estimate needs another input.

## 2. Matched-block amplification for a nonabelian \(L\)-function

The matched-block test developed for the Riemann zeta function extends to \(\Lambda(s,\phi)\). Fix a closed disk \(\overline D(s_0,2h)\) in \(1/2<\Re s<1\) and let \(u=s_0-1\). Put \(m\) copies of \(\phi\) before \(m\) trivial blocks on \(\mathrm{GL}_{3m}\). Let \(\theta_i,\varphi_j\) be independent uniform angles under \(Q\). For \(X_i=h e^{i\theta_i}\) and \(Y_j=h e^{i\varphi_j}\) take the normalized inducing exponents
\[
 s_i=u/3+X_i-\omega,\qquad
 t_j=-2u/3+Y_j-\omega,\qquad
 \omega=\frac{2\sum_i X_i+\sum_j Y_j}{3m}.
\]
A putative zero at \(s_0\) is now visible to every one of the \(m^2\) cross pairs. The order of the two groups matters because \(1+s_i-t_j=s_0+X_i-Y_j\).

Let \(A_m\) be the first generic Fourier scalar in the completed Whittaker normalization. Its meromorphic formula, up to a nonzero parameter-independent factor, is
\[
 A_m=
 \prod_{i<i'}\Lambda(1+X_i-X_{i'},\phi\times\widetilde\phi)^{-1}
 \prod_{j<j'}\Lambda_{\mathbb Q}(1+Y_j-Y_{j'})^{-1}
 \prod_{i,j}\Lambda(s_0+X_i-Y_j,\phi)^{-1}.
\]
The fixed adjoint factors are absorbed in the constant. The same calculation works for two spherical self-dual cuspidal inducing representations of degrees \(a,b\), using the corresponding weighted mean and the mixed Rankin–Selberg \(L\)-function, with the disk avoiding poles. [Goldfeld–Stade–Woodbury, Theorem 4.8 in arXiv v1](https://arxiv.org/abs/2303.05442)

A signed test of just the first angular harmonic suffices. Define
\[
 D_m=\frac1m\Re\left[
      \left(\sum_i e^{i\theta_i}\right)
      \overline{\left(\sum_j e^{i\varphi_j}\right)}
      \right].
\]
Its conditional expectations given either block vanish, and \(\mathbb E_Q D_m^2=1/2\), by orthogonality of the \(m^2\) distinct pairs of characters. The signed test can also be obtained by differentiating the randomized matching law at zero correlation. Common rotation preserves \(Q\) and \(D_m\), where here common rotation means adding the same angle to all \(2m\) angles.

There exists a compactly supported linear test of the first Fourier coefficient, with scalar value \(V_m=A_m H_m\), whose local multiplier \(H_m\) contributes exactly zero to this signed test for all sufficiently large \(m\). Consequently,
\[
 \boxed{\ \frac1m\mathbb E_Q[D_m\log|V_m|^2]
   =\sum_{\rho:\ \Lambda(\rho,\phi)=0}
      d_\rho\,K_h(|s_0-\rho|)\ },
\]
where \(d_\rho\) is the multiplicity and
\[
 K_h(r)=1-\frac{a+\sin a}{\pi},
 \quad a=2\arcsin\frac{r}{2h}\quad(0\le r<2h),\qquad
 K_h(r)=0\quad(r\ge2h).
\]
In particular every zero inside the open disk gives a strictly positive contribution. On the closed disk of radius \(h\) one has \(K_h\ge 2/3-\sqrt3/(2\pi)\).

### Proof of the zero count and compact realization

For a given cross term in \(\log|A_m|^2\), all summands of \(D_m\) except its matched pair integrate to zero by conditioning. The within-group terms integrate to zero altogether. For the pair with angular difference \(t\), common rotation averages the cross argument on the circle about \(s_0\) of radius \(2h|\sin(t/2)|\). Jensen's formula reduces the log average to a sum of \(\log\max(r,2h|\sin(t/2)|)\) over zeros, plus constants. The relevant one-pair integral at \(0<r<2h\) is
\[
 -\frac2\pi\int_0^\pi \cos t\,
       \log\max(r,2h\sin(t/2))\,dt
    =\frac1\pi\int_{2\arcsin(r/(2h))}^\pi (1+\cos t)\,dt.
\]
The equality follows by integration by parts. The endpoints follow by limits. There are \(m^2\) pairs and the factor \(1/m\) in \(D_m\), which produces the displayed linear amplification. The logarithms at coincident offsets and at zeros or poles are locally integrable in the angular variables. For example, for a cross zero, common rotation expresses the angular integral in terms of the log of the maximum of the zero distance and the circle radius, and \(\log|\sin(t/2)|\) is integrable at \(t=0\).

For the compact realization let \(\alpha\) be the full trace-zero real-place parameter of the induced representation. Its entries consist of the \(s_i\) shifted by the two fixed archimedean parameters of \(\phi\) and the \(t_j\). They lie in a fixed bounded set even if all offsets are multiplied by a common \(w\) with \(|w|\le1\). Use the completed spherical Whittaker function \(W_\alpha\) and the positive equal-rank Stade pairing at \(S=m^3\), on the torus modulo the center. Write \(J_0=\|W_0\|_S^2\) for the local zero-parameter Whittaker function. For trace-zero tuples \(\alpha,\nu\),
\[
 \frac{\langle W_\alpha,W_\nu\rangle_S}{J_0}
 =\prod_{i,j}
     \frac{\Gamma_{\mathbb R}(S+\alpha_i+\overline{\nu_j})}
          {\Gamma_{\mathbb R}(S)}.
\]
A simultaneous change of parameter sign gives the same estimates. The pairing is linear in the first argument. On bounded shifts of \(S\) one has \((\log\Gamma_{\mathbb R})''=O(S^{-1})\). The linear Taylor terms cancel by trace zero. Thus all the normalized pairings with \(\nu=0\) or \(\nu=\alpha\) are \(1+O(m^{-1})\), and \(\|W_\alpha-W_0\|_S/\sqrt{J_0}=O(m^{-1/2})\). [Stade's equal-rank formula, Theorems 7.1–7.2 in O'Connell–Seppäläinen–Zygouras](https://maths.ucd.ie/~noconnell/pubs/osz.pdf)

Choose a compact torus set \(C_m\) carrying mass \(q_m\ge1/2\) for \(|W_0|^2d\mu_S/J_0\), where \(d\mu_S\) is the Stade measure. Then
\[
 H_m(\alpha)=J_0^{-1}\int_{C_m} W_\alpha(a)\overline{W_0(a)}\,d\mu_S(a)
     =q_m+O(m^{-1/2}).
\]
This stays away from zero on each complex rotation disk. The compact test is holomorphic there in \(w\). The average of \(\log|H_m|^2\) over \(|w|=1\) is its value at \(w=0\), independent of the sampled angles. This proves the exact cancellation. Applying the same test to the global first Fourier coefficient gives \(V_m\). The following support estimate makes the compact realization effective in the rank.

### An explicit polynomial bound on truncation height

Put \(n=3m\) and \(S=m^3\). One may take \(C_m\) to be the box
\[
  \exp(-A n^2\log n)\le y_j\le n^7\qquad (1\le j<n)
\]
for a sufficiently large fixed \(A\). Its relative mass for the reference pairing tends to one. In fact the proof below gives an exponentially small exceptional mass. The Arthur cutoff can have all simple gaps of order \(n^3\log n\).

To see the support bound, index the ratios as in Stade's formula, from the bottom simple root up, and set \(t_j=\log y_j\). In the reference measure, absorb the Haar power of the Whittaker function and cancel constants independent of \(y\). The resulting unnormalized density in \(t\) is
\[
  \psi_0(x)^2 \exp\!\left(S\sum_{j=1}^{n-1} j t_j\right)dt,\qquad
  e^{x_{i+1}-x_i}=(\pi y_{n-i})^2,\quad \sum_i x_i=0.
\]
Here \(\psi_0\) is the reduced zero-parameter Whittaker function in Givental's normalization. This has the integral of \(e^{-V}\) over the \(D=n(n-1)/2\) free entries \(u_{k,i}\) of a triangular array with bottom row \(x\). The potential is
\[
  V=\sum_{k<n}\sum_{i\le k}
     \big(e^{u_{k,i}-u_{k+1,i}}+e^{u_{k+1,i+1}-u_{k,i}}\big).
\]
The same normalization is used in both numerator and denominator of the reference measure. [Givental's integral and its real-place normalization, O'Connell, §3](https://maths.ucd.ie/~noconnell/pubs/noc14.pdf)

For \(v\ge1\) the region \(V\le v\) has \(|u_{k,i}|\le\max_i|x_i|+n\log v\), by following the two inequalities on successive rows. Also \(V\ge2\pi\max_j y_j\) from the last row and the arithmetic-geometric mean inequality. Splitting \(e^{-V}\) into two equal factors and integrating the volume bound against \(e^{-v/2}\) gives
\[
  |\psi_0(x)|\le
  \big[C(1+\max_i|x_i|+n(D+1))\big]^D e^{-\pi\max_j y_j}
\]
with an absolute \(C\). For example, use \(\log v\le v\) and \(\int_0^\infty v^D e^{-v/2}dv=2^{D+1}D!\). The estimate \(\max_i |x_i|\ll n(1+\sum_j |t_j|)\) then bounds the polynomial factor in \(|\psi_0|^2\) by \(e^{O(n^2\log n)}\exp(\sum_j|t_j|)\), using \((1+u)^{2D}\le (2D)!\,e^{1+u}\) for \(u\ge0\). The reference density is therefore bounded above by
\[
 e^{O(n^2\log n)}
 \prod_{j=1}^{n-1}
       \exp\!\left(jS t_j+|t_j|-\frac{2\pi}{n}e^{t_j}\right).
\]
Its total unnormalized mass is bounded below by \(e^{-C'n^2}\). For this lower bound restrict \(1\le y_j\le2\), and integrate the triangular variables over \(x_i\le u_{k,i}\le x_i+1\). Each exponential in \(V\) is bounded above by an absolute constant on this set.

For each \(j\) the one-variable integral in the upper bound, with \(2\pi/n\) also allowed to be replaced by \(\pi/n\), is at most \(\exp(O(jS\log(nS)))\). On \(t\le0\) use \(jS-1>0\), and on \(t>0\) bound the integral by the gamma integral of shape \(jS+1\). The product of these bounds is \(\exp(O(n^2S\log n))\). A coordinate \(t_j<-A n^2\log n\) gives the extra suppression \(e^{-(jS-1) A n^2\log n}\) using its negative half-line integral. A coordinate \(y_j>n^7\) gives extra suppression \(e^{-\pi n^6}\) by splitting its exponential decay in half. Taking the union over coordinates and using the lower bound on the full mass proves the claimed concentration.

On this box the original trace-zero Iwasawa height satisfies \(\max_i |H_i|=O(n^3\log n)\). Representatives of the compact real unipotent quotient can be taken with all entries above the diagonal bounded by one by integer row reduction. The norm of their inverses is at most exponential in \(n\), as follows by the finite nilpotent geometric series. Consequently the primitive \(j\)-wedge of any rational lattice flag after right multiplication by \(ue^H\) has norm at least \(\exp(-C j n^3\log n)\). Its corresponding fundamental-weight height is at most \(C j n^3\log n\). For \(T=B n^3\log n\,\rho_{B_n}^{\vee}\), the \(k\)th fundamental weight is \(B n^3\log n\,k(n-k)/2\). A sufficiently large fixed \(B\) puts every rational parabolic height of the compact integration set below \(T\). All proper Arthur cutoff terms vanish there. This controls the spatial scale of the test. It does not bound the meromorphic continuation in the inducing exponents.

## 3. An estimate that would give a genuine squeeze

The concrete target is a geometric bound \(\mathbb E_Q[D_m\log|V_m|^2]=o(m)\) on an unbounded sequence of ranks. A one-sided bound \(\limsup m^{-1}\mathbb E_Q[D_m\log|V_m|^2]\le0\) suffices. On a single disk it excludes zeros there. If obtained throughout the right half of the critical strip, the functional equation supplies the corresponding GRH. For a quantitative benchmark, an upper bound below \(m(2/3-\sqrt3/(2\pi))\) excludes a zero in the closed disk of radius \(h\).

The rank limit alone cannot provide the geometric bound. For these periods the scalar coefficient formula already evaluates the exact statistic. Finite Euler factors whose logarithms are holomorphic on the disk give zero under common rotation, so an approximation by finite Euler factors can only help with a bound on the error in this specific log correlation after continuation. Compact support of the test controls the spatial integral. The continuation in the spectral parameter is still the main analytic obstacle.

A first useful geometric result would be a controlled evaluation of this one mixed angular harmonic through a convergent, regularized heat or trace integral, before using the global scattering product. It would establish an independent expression for a concrete lower-rank zero statistic on the full tower. The simple rank-three to rank-six Whittaker test studies a separate, fixed-rank high-ordinate limit.

The [relative height shell calculation](MAASS_RELATIVE_HEIGHT_SHELLS.md) evaluates the first mixed `(4,2)` shell directly and gives a global smoothed height formulation. A zero of multiplicity `ell` forces logarithmic growth of degree at least `m^2 ell` in rank `3m`.

The [zero-packet restriction](MAASS_ZERO_PACKET_RESTRICTIONS.md) uses positivity of the relative prime-power traces and computes explicit dyadic counts near the right edge for the fixed Maass form, including a bound without any spacing hypothesis and an unconditional simplicity strip.

The [exceptional-height analysis](MAASS_EXCEPTIONAL_HEIGHT_PACKETS.md) treats every ordinate by retaining its pole packet. It also gives a single filtered regular Arthur height observable whose dyadic mean-square growth exponent is exactly twice the difference between the rightmost Maass zero abscissa and one.
