# A weighted Rankin–Selberg test for Maass zero exclusion

The [alternating prime-power test](MAASS_ALTERNATING_PRIME_POWER_ZERO_FREE.md) uses the unweighted Rankin–Selberg norm of the Maass prime-power traces. Here a positive second-harmonic weight changes that norm. Only the usual logarithmic derivative of the self-pair and the already established unconditional zeta estimate enter. The weighted test yields an exclusion constant of \(0.051699\) at one center and \(0.053247\) with the rank-six alternating weights. Both statements are unconditional for a fixed even level-one Hecke–Maass form and sufficiently large ordinate. These are improvements over the certificates in this repo. No comparison with the strongest published constants is asserted.

## Weighted prime-power inequality

Use \(P_F,\sigma_1,k=1-1/\sqrt5\) and \(A=L(\cdot,\phi\times\widetilde\phi)\) from the [positive packet note](MAASS_ZERO_PACKET_RESTRICTIONS.md). Suppose a zero is \(\beta+iT\) with \(T>0\), put \(L_T=\log T\), and choose \(\sigma=1+a/L_T\) for fixed \(a>0\). Define the positive measure on prime powers by
\[
 d\mu(p^n)=(\log p)(p^{-n\sigma}-5^{-1/2}p^{-n\sigma_1}).
\]
Write \(b_\phi(p^n)\) for the real Maass trace at that prime power and \(x=\log(p^n)\). Let \(p_j\) be probability weights on offsets \(x_j\in[-a,a]\), symmetric under \(x_j\mapsto-x_j\). Then
\[
 F(x)=\sum_jp_j\cos((T+x_j/L_T)x)
          =\cos(Tx)B(x/L_T),\qquad
 B(y)=\sum_jp_j\cos(x_j y).
\]
For \(0<\epsilon<1\), choose \(\alpha(\theta)=1+\epsilon\cos(2\theta)>0\).
Cauchy–Schwarz with this weight gives
\[
 \left|\sum_jp_j P_L(\sigma,T+x_j/L_T)\right|^2
 \le
 \big(P_A(\sigma,0)+\epsilon P_A(\sigma,2T)\big)
 \int B(x/L_T)^2 g_\epsilon(Tx)\,d\mu,
 \qquad
 g_\epsilon(\theta)=\frac{\cos^2\theta}{1+\epsilon\cos(2\theta)} .
 \tag{1}
\]
The first factor uses the same squared Satake traces as in the unweighted inequality. No estimate on individual trace magnitudes is needed.

The self-pair has a simple pole at one, so \(P_A(\sigma,0)=L_T/a+O_\phi(1)\). At \(2T\), the four real archimedean factors contribute \(2kL_T+O_\phi(1)\) to \(P_A\). The polar terms there are bounded. In the completed logarithmic derivative the zeros pair under reflection; their Stechkin difference is nonnegative and appears with a minus sign. Discarding it gives \(P_A(\sigma,2T)\le 2kL_T+O_\phi(1)\). This is the same explicit-formula upper-bound argument as for the standard Maass function, with degree four instead of two. [Self-pair completion and its pole](https://academic.oup.com/imrn/article/2018/22/7067/3848986) · [Paired-zero inequality, Lemma 3.1](https://arxiv.org/pdf/2509.20873)

The mean of \(g_\epsilon\) over the circle is
\[
 g_0(\epsilon)=\frac{1-(1-\epsilon)/\sqrt{1-\epsilon^2}}{2\epsilon}.
\]
This follows by writing \(\cos^2\theta=(1+\cos2\theta)/2\) and integrating \((1+\epsilon\cos2\theta)^{-1}\). The function is analytic and has an absolutely summable cosine series in the even harmonics. In the second factor of (1), every fixed nonzero harmonic of \(g_\epsilon\) occurs at ordinates of size \(2nT+O(1/L_T)\). Its contribution divided by \(L_T\) tends to zero by the [unconditional zeta bound](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md). One can first truncate the harmonic expansion; the normalized tail is bounded by the sum of its absolute coefficients times \(P_\zeta(\sigma,0)/L_T=1/a+o(1)\), since \(|B|\le1\). For the constant harmonic, \(B^2\) is the sum with weights \(p_i p_j\) of cosines at \(x_i-x_j\), by symmetry of the packet. The zeta pole gives
\[
 \frac{1}{L_T}\int B(x/L_T)^2 g_\epsilon(Tx)\,d\mu
       =\frac{g_0(\epsilon)}{a}E+o(1),
 \qquad
 E=\sum_{i,j}p_i p_j\frac{a^2}{a^2+(x_i-x_j)^2}.
\]
The zeta error at each fixed harmonic is uniform over the scaled offsets in \([-a,a]\) and the weights have total mass one.

## Certificates for zero exclusion

Suppose \(0\le(1-\beta)L_T\le c\). Retain the hypothesized zero in the standard Maass paired zero sum at each offset. For \(a\ge|x_j|\), the pole contribution decreases as the real displacement increases, giving
\[
 \sum_jp_j P_L(\sigma,T+x_j/L_T)/L_T
       \le k-\sum_jp_j\frac{a+c}{(a+c)^2+x_j^2}+o(1).
\]
Consequently if \(aS-ka>0\), a necessary inequality for the zero is
\[
 aS-ka\le \sqrt{(1+2ka\epsilon)g_0(\epsilon)E}+o(1),
 \qquad
 S=\sum_jp_j\frac{a+c}{(a+c)^2+x_j^2}.
 \tag{2}
\]
For \(\epsilon\to0\), \(g_0(\epsilon)\to1/2\) and (2) reduces to the unweighted inequality.

The following choices strictly reverse (2). Each row uses the triangular weights \(p_j=(m-|j|)/m^2\), \(|j|<m\), from the alternating rank \(3m\) shell factors. For \(m>1\), the offsets are \(x_j=dj/(m-1)\); for \(m=1\) the offset is zero.

| \(m\) | \(a\) | \(\epsilon\) | \(d\) | Excluded displacement \(c\) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.21940 | 0.43826 | 0 | 0.051699 |
| 2 | 0.20489 | 0.46018 | 0.07929 | 0.053247 |
| 3 | 0.20478 | 0.46035 | 0.09819 | 0.053247 |

For an exact certificate use \(k_*=0.552786405>k\). Upper bounds for \(\sqrt{1-\epsilon^2}\) in the three rows are \(0.898848247704\), \(0.887825640315\), and \(0.887737504841\), respectively, as checked by squaring. Substitution in the formula for \(g_0\) gives an upper bound for that mean. With these rational replacements the left side of (2) is positive, and its square minus the square on the right without \(o(1)\) exceeds \(2.4\cdot10^{-6}\), \(1.4\cdot10^{-6}\), and \(1.5\cdot10^{-6}\), respectively. This certifies the stated unconditional constants.

The increase from \(0.046501\) to \(0.053247\) uses both the new self-pair weight and the alternating offsets. Comparing the first two rows separates their contributions within this calculation: the second-harmonic test already improves one center, and the rank-six finite-place factors improve the weighted one-center certificate further. The bound still uses the degree-four gamma term at \(2T\) and works on the \(1/\log T\) scale. It supplies no fixed-width strip and does not estimate the global signed height sum at fixed power strength.


## The complete-ladder limit

Take \(a=0.20473\), \(\epsilon=0.46043\), \(c=0.053246\), and \(x_j=0.13972\,j/m\) in (2). The alternating offsets converge to the same triangular law as in the [unweighted calculation](MAASS_ALTERNATING_PRIME_POWER_ZERO_FREE.md). The limiting \(S\) and \(E\) are its Cauchy-kernel signal and energy, with \(B=a+c\) and \(\Delta=0.13972\) in the formulas there. The absolute harmonic-tail estimate for (1) and the uniform explicit-formula error are independent of \(m\).

For the limit, use the same rational expansion of \((1+z)^{-1}\) as in that note, with 56 terms. Use the lower bound for \(S\), the upper bound for \(E\), \(k_*=0.552786405\), and the upper bound \(0.887696015030\) for \(\sqrt{1-\epsilon^2}\). The squared margin in (2) exceeds \(2.5\cdot10^{-6}\). By convergence of the Cauchy-kernel energies, the same exclusion at \(c=0.053246\) holds for all sufficiently large ranks in this family. This limit retains nearly the same constant as the finite-rank certificate. It gives no growth of the zero-free width with rank.
