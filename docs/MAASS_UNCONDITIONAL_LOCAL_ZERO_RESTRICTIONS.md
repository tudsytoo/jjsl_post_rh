# Unconditional dyadic and local restrictions for Maass zeros

The earlier [positive height-coefficient packet](MAASS_ZERO_PACKET_RESTRICTIONS.md) gives an explicit dyadic count under ordinary zeta RH and a weaker unconditional count. The stronger count is in fact unconditional. The input needed about zeta is only an \(o(\log T)\) estimate for its logarithmic derivative near one after removing the pole. The classical Vinogradov–Korobov region supplies this. The same input also gives a stronger restriction on pairs whose ordinates are close.

## 1. Unconditional replacement for the zeta input

Use \(P_F(\sigma,t)\), \(\sigma_1\), and \(k=1-1/\sqrt5\) from the [packet note](MAASS_ZERO_PACKET_RESTRICTIONS.md). For fixed \(a>0\), put \(L_T=\log T\) and \(\sigma=1+a/L_T\). Then uniformly in \(|v|\le4T\),
\[
 P_\zeta(\sigma,v)
   =\frac{\sigma-1}{(\sigma-1)^2+v^2}
       +O_a\!\left(1+(\log T)^{2/3}(\log\log T)^{4/3}\right).
 \tag{1}
\]
In particular its error is \(o(L_T)\).

Here is a proof from the Vinogradov–Korobov bounds. For \(t=|v|\) large set
\[
 d=c(\log t)^{-2/3}(\log\log t)^{-1/3}
\]
with a sufficiently small absolute \(c>0\). The disk centered at \(1+2d+iv\) of radius \(3d\) is zero-free by the Vinogradov–Korobov theorem, with no pole. On that disk \(\log|\zeta|\ll \log\log t\). For the part to the left of one use the standard estimate \(t^{B(1-\Re z)^{3/2}}(\log t)^{2/3}\) there. For the part to the right use Euler summation truncated at \(t^2\), which bounds \(|\zeta|\) by \(O(\log t)\) uniformly when \(|\Im z-v|\le3d\) and \(1\le\Re z\le 1+5d\). The logarithm at the disk center, taken by its Euler product, is bounded absolutely by \(\log\zeta(1+2d)\ll\log\log t\). Borel–Carathéodory on the disk of radius \(5d/2\), then Cauchy's derivative estimate on the disk of radius \(9d/4\), give
\[
 \left|\frac{\zeta'}{\zeta}(x+iv)\right|\ll
       d^{-1}\log\log t \qquad (1\le x\le1+d).
\]
For \(x>1+d\) the absolutely convergent logarithmic derivative costs \(O(d^{-1})\). The term on the line \(\sigma_1\) is bounded absolutely. At bounded \(|v|\), subtract the simple pole of the logarithmic derivative and use line-one nonvanishing and compactness. For large \(|v|\) the pole term being subtracted is bounded. These facts prove (1). [Ford's zeta bound and the Vinogradov–Korobov region](https://www.ford126.web.illinois.edu/wwwpapers/zetabd.pdf) · [Modern zero-free region statement](https://doi.org/10.1007/s40993-023-00498-y)

## 2. The stronger dyadic count is unconditional

Fix an even level-one self-dual Hecke–Maass form \(\phi\). Write \(N_{\phi,c}(T)\) for the number of zeros of its completed standard \(L\)-function satisfying \(T\le \Im\rho\le 2T\) and \((1-\Re\rho)\log T\le c\), with multiplicity. For each fixed positive integer \(r\), put
\[
 c_r=\frac{(1-(2r)^{-1/4})^2}{k}.
\]
Then, unconditionally, \(N_{\phi,c}(T)\le r-1\) for every fixed \(0<c<c_r\) and all sufficiently large \(T\). For example the following rounded values are valid widths:

| \(c\) | Upper bound for \(N_{\phi,c}(T)\) |
| ---: | ---: |
| 0.045 | 0 |
| 0.155 | 1 |
| 0.235 | 2 |
| 0.297 | 3 |
| 0.346 | 4 |
| 0.502 | 9 |

Indeed (1) gives precisely the \(o(L_T)\) input needed in the normalization of the cosine Gram matrix in Sections 3–4 of the packet note. For completeness, for a selection of \(r\) zeros write \(d_{ij}=(\Im\rho_i-\Im\rho_j)L_T\) and \(G=\sum_{i\ne j}a^2/(a^2+d_{ij}^2)\). The Rankin–Selberg norm and the selected terms of the Maass explicit formula then give the necessary inequality
\[
 ar\left(\frac1{a+c}-k\right)+\left(\frac a{a+c}\right)^2G
       \le \sqrt{(r+G)/2}+o(1)
\]
when the first term on the left is positive. The zeta terms at \(t_i+t_j\) are \(o(L_T)\); all non-negligible pole terms are in the displayed \(r+G\). With \(a=\sqrt{c/k}-c\) the coefficient of \(r\) is \((1-\sqrt{kc})^2>1/\sqrt{2r}\), and the coefficient of \(G\) is the same number. Concavity of the square root rules out the inequality uniformly in \(G\). This gives the theorem with no spacing assumption. [Prime-power Gram inequality and selected zero terms](MAASS_ZERO_PACKET_RESTRICTIONS.md)

## 3. A midpoint exclusion for close pairs

Let \(c,d\ge0\) be fixed. If for some \(a>0\)
\[
 2a\min_{x\in\{a,a+c\}}\frac{x}{x^2+d^2/4}-ka>\frac1{\sqrt2},
 \tag{2}
\]
then the dyadic region \(T\le\gamma\le2T\), \((1-\beta)L_T\le c\) contains no two zero entries with \(|\gamma_1-\gamma_2|L_T\le d\), for all sufficiently large \(T\). A repeated zero enters this criterion twice. The following values satisfy (2):

| \(c\) | Excluded gaps \(|\gamma_1-\gamma_2|\log T\le d\) | \(a\) |
| ---: | ---: | ---: |
| 0.30 | 1.23 | 1.11 |
| 0.40 | 1.02 | 1.03 |
| 0.50 | 0.72 | 0.94 |
| 0.55 | 0.48 | 0.91 |
| 0.58 | 0.25 | 0.88 |
| 0.59 | 0.12 | 0.88 |

To prove this put \(t=(\gamma_1+\gamma_2)/2\) and use the single cosine Gram inequality at \(t\):
\[
 2|P_L(\sigma,t)|^2\le P_A(\sigma,0)
                   [P_\zeta(\sigma,0)+P_\zeta(\sigma,2t)].
\]
As \(P_A(\sigma,0)=L_T/a+O_\phi(1)\), (1) bounds
\(a|P_L(\sigma,t)|/L_T\) by \(1/\sqrt2+o(1)\). In the paired Maass zero sum retain both zeros and use the Stechkin inequality to discard the rest. Each retained term, divided by \(L_T\), contributes at least
\(x/(x^2+d^2/4)+o(1)\) where \(x=a+(1-\beta_j)L_T\). The function of \(x>0\) increases up to \(x=d/2\) and decreases thereafter, so its minimum on \([a,a+c]\) occurs at an endpoint. With the same Stirling term \(k\) as in the packet note this contradicts (2). The table can be checked by rational arithmetic using \(k<553/1000\) and \(1/\sqrt2<708/1000\). [Stechkin's paired-zero inequality](https://arxiv.org/pdf/2509.20873)

Evaluating the same one-center inequality at a zero of multiplicity at least \(\ell\), and maximizing \(a(\ell/(a+c)-k)\), gives the unconditional multiplicity restriction
\[
 \liminf_{\substack{\gamma\to\infty\\
                    \operatorname{ord}_{\beta+i\gamma}L\ge\ell}}
 (1-\beta)\log\gamma
 \ \ge\ \frac{(\sqrt{\ell}-2^{-1/4})^2}{k}.
\]
For \(\ell=2\), this constant is \(0.5946104\ldots\). In particular all sufficiently high zeros at normalized displacement at most \(0.59\) are simple.

## 4. Consequence for the amplified height signal

The [one-pole contour expansion](MAASS_ONE_POLE_HEIGHT_EXPANSION.md) now has a wider admissible rectangle. In its notation take the possible-zero region with \(0.154/L_T\) in place of \(0.105/L_T\), use adaptive lines \(b\in\{0.140,0.150\}\), and use \(0.151/L_T\) for the narrower inverse-bound strip. The enlarged possible-zero region contains at most one zero by the unconditional \(c=0.155\) result. On a disk centered at \(1+4/L_T+it\), take outer and inner radii \(4.154/L_T\) and \(4.151/L_T\). The previous deflation argument gives the same inverse bound with changed constants. The line choice still leaves distance at least \(0.005/L_T\) from the possible zero, and the horizontal choices and estimates stay valid. Stirling and the estimate on the shifted vertical line give the same remainder
\[
 O_\phi\!\left((\log T)^{C_\phi(q+1)}
 X^{1-b/L_T-\sigma}+e^{-T/5}\right),\qquad q=m^2,
\]
in the original height and rank ranges. Every zero with displacement at most \(0.130/L_T\) and \(|\Im\rho-T|\le T/5\) is separated from the remainder contour by at least \(0.010/L_T\). This used to hold in the note with displacement \(0.080/L_T\).

Thus in this wider region a large pole of the coherent height response can only come from one simple Maass zero. Its order is \(m^2\); the alternate shifted response distributes its order among the copies as in the [rank-uniform pole calculation](MAASS_MULTIPLICITY_ACROSS_RANKS.md). The new exclusions come from positivity and the unconditional zeta estimate. The height calculation supplies a cleaner way to isolate a surviving zero. Both work at the \(1/\log T\) scale, and an independent fixed power saving in height remains open. No claim is made that the numerical constants are optimal or improve published results outside this repo.
