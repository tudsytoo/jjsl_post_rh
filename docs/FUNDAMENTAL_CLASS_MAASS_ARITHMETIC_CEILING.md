# The arithmetic ceiling for the Maass ladder reduces to primes

Fix an even level-one Hecke–Maass form \(\phi\) and a fixed total spread \(\Delta>0\). The [growing-rank window criterion](FUNDAMENTAL_CLASS_GROWING_RANK_WINDOWS.md) asks for an upper bound on the centered ramp of the normalized alternating logarithmic derivative. Here we bound that ramp unconditionally at subpower strength and compute its entire prime-power contribution at the square-root scale. The remaining power estimate is then a prime-only problem.

For \(p\) prime and \(j\ge1\), write \(b(p^j)=\alpha_p^j+\alpha_p^{-j}\) for the standard real Satake trace. Use the kernels
\[
 K_m(u)=\left|\frac1m\sum_{h=1}^m e^{ih\Delta u/m}\right|^2,
 \qquad
 K_\infty(u)=\frac{2(1-\cos(\Delta u))}{\Delta^2u^2}
\]
with their continuous values at zero. For \(m\) finite or infinite let
\[
 S_m(t)=\sum_{p^j\le t} b(p^j)\log p\,K_m(\log p^j)
\]
and use \(S_{m,j}\) for the portion of exponent \(j\). The weights in the ramp are these same coefficients.

## 1. An unconditional ceiling uniform in the rank

For some \(c>0\), uniformly for \(m\ge1\) and for the limit \(m=\infty\),
\[
                |\bar G_m(x)|\ll_{\phi,\Delta}
                     x\exp(-c\sqrt{\log x})\qquad(x\ge2).
 \tag{1}
\]
Here \(\bar G_\infty=G_\Delta\) is the fixed-spread ramp. This is subpower cancellation in the actual signed observable.

Indeed, Fouvry–Ganguly at additive frequency zero, followed by partial summation for \(\log p\), gives
\[
 \sum_{p\le t} b(p)\log p \ll_\phi t\exp(-c_0\sqrt{\log t})
\]
for some \(c_0>0\). The Kim–Sarnak bound \(|b(p^j)|\le 2p^{7j/64}\) bounds all \(j\ge2\) together absolutely by \(O(t^{1/2+7/64})\). For this estimate use \(\sum_{p\le z}\log p\ll z\), and treat \(j=2\) separately from the at most \(\log_2 t\) exponents \(j\ge3\). Each \(K_m\) is the Fourier transform of a probability measure on \([-\Delta,\Delta]\), and so \(|K_m|\le1\) and \(|K_m'|\le\Delta\), including the limit. Partial summation with \(K_m(\log t)\) therefore yields \(S_m(t)\ll_{\phi,\Delta}t e^{-c_1\sqrt{\log t}}\) uniformly, with \(c_1>0\) possibly smaller. [Fouvry–Ganguly, Theorem 1.1 and Satake bounds](https://arxiv.org/pdf/1301.5507)

This estimate makes the Dirichlet series of the weighted sequence converge at \(1\) in its natural order, including uniformly as the real argument approaches \(1\) from the right. Its value there agrees with the analytic centering of the ramp. For clarity the centered ramp is
\[
 \bar G_m(x)
   =-S_m(x)-x\sum_{p^j>x}\frac{b(p^j)\log p}{p^j}K_m(\log p^j)
   =-x\int_x^\infty S_m(t)\frac{dt}{t^2}.
 \tag{2}
\]
The second identity follows from Stieltjes partial summation. These statements apply separately to the prime, prime-square, and higher-power portions. The estimate on \(S_m\) in (2) gives (1), after absorbing the polynomial factor in the integral into a smaller exponential constant.

## 2. Prime squares give a positive secondary term

Write \(u=\log x\). For the fixed-spread limit, and also as \(x\to\infty\) and \(m/u\to\infty\) at finite rank, the prime-square ramp is
\[
 \bar G_{m,2}(x)
  = \frac{4\sqrt x}{\Delta^2 u^2}
       \left(1-\frac{\cos(\Delta u)}{1+4\Delta^2}\right)
       +o_{\phi,\Delta}\!\left(\frac{\sqrt x}{u^2}\right).
 \tag{3}
\]
In particular its leading term is positive throughout the range. The powers \(j\ge3\) contribute \(O_\phi(x^{85/192})\) to the centered ramp, uniformly in \(m\) and \(\Delta\). Indeed their unweighted absolute cumulative sum is \(O(x^{1/3+7/64})\) by the same prime-power estimate, and (2) transfers this exponent to the ramp.

To prove (3), the self-pair prime number theorem gives
\[
 \sum_{p^j\le z}b(p^j)^2\log p=z+o_\phi(z).
\]
Its terms at \(j\ge2\) cost \(O(z^{1/2+14/64})=o(z)\), by Kim–Sarnak. Subtract twice the ordinary prime number theorem and use \(b(p^2)=b(p)^2-2\). Thus
\[
 \sum_{p\le y}b(p^2)\log p=-y+o_\phi(y),
 \qquad \sum_{p\le y}|b(p^2)|\log p\ll_\phi y .
\]
[Rankin–Selberg prime number theorem](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1511-6.pdf)

Put \(y=\sqrt x\). Apply the first formula in (2) at \(j=2\). On a fixed annulus \(y e^{-L}\le p\le ye^L\), the rescaled prime-square measure tends weakly to minus Lebesgue measure in \(p/y\), by the last two estimates. If \(p=ye^r\) with \(|r|\le L\), then uniformly there,
\[
 u^2 K_m(2\log p)
     =\frac{2}{\Delta^2}\big(1-\cos(\Delta u+2\Delta r)\big)+o(1)
\]
in the stated ranges, since \(K_m(v)=K_\infty(v)((\Delta v/2m)/\sin(\Delta v/2m))^2\) in this region. The \(u\)-dependent main term is a linear combination of the three fixed test functions \(1,\cos(2\Delta r),\sin(2\Delta r)\) with bounded coefficients. Weak convergence therefore suffices also for these moving tests.

Inside \(y^{1/2}\le p\le y^2\), \(K_m(2\log p)\ll_\Delta u^{-2}\) in the same range, giving a normalized error \(O_\phi(e^{-L})\) from the part outside the annulus by absolute Stieltjes summation. Below \(y^{1/2}\) and above \(y^2\), use \(K_m\le1\) and the absolute prime-square bound, giving \(O_\phi(y^{1/2}+1)\) in the ramp. Now let \(L\) increase. Substitution \(p/y=e^{\pm r}\) in the two parts of (2) gives the main term
\[
 \frac{2y}{\Delta^2u^2}
  \int_0^\infty e^{-r}
   \big(2-\cos(\Delta u-2\Delta r)-\cos(\Delta u+2\Delta r)\big)\,dr .
\]
Integration of the cosine gives (3).

## 3. The prime-only ceiling

Define the prime contribution by
\[
  G_{m,\mathrm{prime}}(x)=-x\int_x^\infty
   \left(\sum_{p\le t}b(p)\log p\,K_m(\log p)\right)\frac{dt}{t^2}.
 \tag{4}
\]
For any fixed \(\theta\ge1/2\), a one-sided \(C x^\theta\) ceiling for the full ramp on the proposed windows is equivalent, up to changing \(C\), to the same ceiling for (4). This applies to the fixed-spread limit and to the growing-rank regime \(m/\log Y\to\infty\) on \([Y,Y^\lambda]\), since (3) and the higher-power estimate are uniform there. Thus neither higher prime powers nor their subtraction constants are an obstacle to the GRH-scale ceiling.

One can also replace the infinite tail in (4) by a finite test range. For sufficiently large fixed \(A\) put \(Z=\exp(A(\log Y)^2)\). If one could prove
\[
              S_{m,1}(t)\ge -C_0t^\theta\qquad(Y\le t\le Z)
 \tag{5}
\]
along the selected starting heights, with \(m\) fixed throughout each test window, then (4) would give the desired upper bound throughout \([Y,Y^\lambda]\) for any fixed \(\lambda>1\). Integrate (5) from \(x\) to \(Z\). By the unconditional prime estimate used in Section 1, the missing tail is \(O_{\phi,\Delta}(x e^{-c\sqrt{\log Z}})\), after changing \(c\). Choosing \(c\sqrt A>\lambda(1-\theta)\) makes it \(O(x^\theta)\) uniformly in the height window. Condition (5) is a sufficient target, rather than a required range for every possible method of bounding (4).

At fixed \(\Delta\) the sinc factor by itself yields only logarithmic suppression on average and leaves the signs of the Maass prime coefficients intact. The estimates here prove the subpower ceiling (1) and isolate the prime expression that still needs a power saving. They do not prove (5) or exclude any additional Maass zeros.
