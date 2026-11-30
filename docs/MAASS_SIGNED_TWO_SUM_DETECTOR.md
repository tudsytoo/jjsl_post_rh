# A signed test on a fixed range of lengths for edge zeros

Fix the even level-one Hecke–Maass form of Paper A. Put
\(a(n)=\lambda_\phi(n)\), \(b(n)=(-1)^{\Omega(n)}a(n)\). For large real
\(T>0\) define \(D(T)\) as the largest of
\[
 \frac1N\max_{N\le u\le2N}\left|\sum_{N<n\le u}f(n)n^{-iT}\right|,
 \qquad f=a,b,\qquad T^{0.30}\le N\le T^{0.63},\quad N=2^j.
\]
If \(L(1-h+iT,\phi)=0\) and \(0\le h\le 1/1000\), then
\[
              1\ll_\phi T^{1.24h}(\log T)^2 D(T).                 \tag{1}
\]
The constant is uniform in \(h,T\). Thus \(D(T)=o((\log T)^{-2})\)
uniformly as \(T\to\infty\) would break the logarithmic-width barrier.
A uniform \(D(T)\ll T^{-s}\) with any fixed \(s>0\) would exclude every
fixed width strictly below \(\min(0.001,s/1.24)\) at sufficiently large
height. Compared with the [ordinary Hecke sum test](MAASS_SHORT_LOG_PHASE.md)
this adds a Liouville twist, fixes the lower length exponent independently
of the desired logarithmic width, and needs a single log saving for both
tests. The construction uses classical mollified zero detection;
see [Michel, §4, discussion of zero detectors](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/Parkcitylectures.pdf).
The estimates below do not prove either uniform cancellation hypothesis.

## Keep the signed constant term

Write \(M=T^{0.62}\), \(\rho=1-h+iT\), and choose a real smooth cutoff
\(W=1\) on \([0,1]\), zero on \([2,\infty)\). Let \(\mu_\phi\) be the
Dirichlet inverse of \(a\), and truncate its series sharply at \(M\).
At the zero there is a signed identity
\[
 \sum_{\substack{d\le M,\ m\le 2M\\dm>M}}
      \mu_\phi(d)a(m)(dm)^{-\rho}W(m/M)
                   =-1+O_\phi(T^{-0.0004}).                       \tag{2}
\]
Here and below the cutoff is fixed. In particular the negative real
part, with the twist *exactly at the zero*, carries the signal.

To verify the approximation, continue the smooth dyadic partition of
the series for \(L\) into \(\Re z>1/2\) as in the earlier proof and
subtract the series with cutoff \(W\). All remaining smooth blocks
have scale \(N\gg M\); on the transition blocks multiplication by
\(1-W\) preserves bounded rescaled derivatives. On writing
\(v=\log N/\log T\), bound a block by \(N^{-1+h}N^bT^{t+0.0001}\),
using the following exponents from the [Maass log-phase transfer](MAASS_SHORT_LOG_PHASE.md)
and the [fixed-form Weyl bound](https://arxiv.org/abs/1810.10479).

| Range of \(v\) | \(b\) | \(t\) |
| --- | ---: | ---: |
| 0.62 to 0.64 | 2763/3758 | 304/1879 |
| 0.64 to 0.68 | 115/188 | 139/564 |
| 0.68 and up | 1/2 | 1/3 |

Fixed scale factors at endpoints are harmless because the validity
ranges overlap. The last estimate is summable geometrically over all
larger scales. The reciprocal coefficients satisfy
\(\sum_{d\le y}|\mu_\phi(d)|\ll_\phi y\): they vanish unless
\(d=uv^2\) with \(u,v\) coprime squarefree, and then their magnitude
is \(|a(u)|\). Sum the Rankin–Selberg absolute estimate over \(v\).
Thus the truncated reciprocal costs \(O_\phi(M^h\log T)\).
After this cost the available power margins at the three lower
endpoints are respectively greater than 0.00102, 0.00069 and
0.00526: evaluate \((1-b)v-t-0.001(v+0.62)-0.0001\).
The margins increase within each range and absorb the logarithms.
Multiplying the smoothed approximation by the reciprocal truncation
therefore costs \(O(T^{-0.0004})\). On \(dm\le M\) all divisors are
present and \(W(m/M)=1\); the inverse convolution gives exactly 1
from \(dm=1\) and zero from all the other indices. This proves (2).

## Split the hyperbola and remove the reciprocal coefficients

In the portion of (2) with \(m>\sqrt M\), fix \(d\). The inner range
is an interval in \((\sqrt M,2M]\). On each dyadic piece \([N,2N]\),
partial summation against \(m^{-1+h}W(m/M)\) bounds its contribution
by \(O(N^h D(T))\); for an arbitrary subinterval take the difference
of two prefixes. All required dyadic scales are admitted with room at
both ends. Summing the pieces and then the absolute outer weights
costs \(O_\phi(M^{2h}(\log T)^2D(T))\).

In the complementary portion fix \(m\le\sqrt M\). Now \(M/m<d\le M\),
so the inner variable is again longer than \(\sqrt M\). To treat
\(\mu_\phi\) use the exact factorization \(\mu_\phi=b*g\).
The auxiliary factor has Euler polynomial
\[
           1+(2-a(p)^2)p^{-2s}+p^{-4s}.
\]
Indeed this is the product of \(1-a(p)x+x^2\) and
\(1+a(p)x+x^2\), with \(x=p^{-s}\); the latter is the inverse Euler
factor for the Liouville-twisted coefficients. Kim–Sarnak implies
\(\sum_q |g(q)|q^{-3/4}<\infty\).
On a dyadic \(d\)-block with scale \(N\gg T^{0.31}\) and \(N\le M\),
terms with \(q\le T^{0.008}\) reduce to intervals of length scale
\(N/q\) for \(b\). They meet only a bounded number of dyadic blocks
with scales in the allowed range, even after rounding because
\(0.31-0.008>0.30\). Summing \(|g(q)|/q\) bounds their maximal twisted
sum by \(O_\phi(ND(T))\). For larger \(q\), Rankin–Selberg gives the
absolute bound
\[
 \ll_\phi N\sum_{q>T^{0.008}} |g(q)|/q\ll_\phi NT^{-0.002}.
\]
Partial summation and the absolute first moment of the outer \(a(m)\)
now bound the complementary portion by
\(O_\phi(M^{2h}(\log T)^2(D(T)+T^{-0.002}))\).
Since \(2(0.62)h\le0.00124\), the last error is \(o(1)\).
Comparison with the negative unit in (2) proves (1).

## An unconditional fixed-width test outside explicitly selected intervals

For large \(H\), mark each unit interval meeting \([H,2H]\) on which
either polynomial in (1), maximized over prefixes and the relevant
dyadic scales, reaches normalized magnitude
\(H^{-0.00124}(\log H)^{-3}\). Use all dyadic scales from \(H^{0.30}\)
through \((2H)^{0.63}\) when marking. Every zero of the fixed-width
strip \(\Re s\ge0.999\) in the band lies in a marked interval by (1)
and line-one nonvanishing. For every \(\epsilon>0\) the number marked is
\[
                      O_{\phi,\epsilon}(H^{0.00992+\epsilon}).
\]
Indeed, for each scale the [unit-interval maximal moment estimate](MAASS_SHORT_LOG_PHASE.md)
with \(k=4\) applies since \(N^4\ge H\). It bounds the sum over unit
intervals of the eighth powers of the normalized maxima by a fixed
power of \(\log H\), for both coefficient sequences because their
absolute values agree. Apply Markov's inequality at the displayed
threshold and sum over the two tests and \(O(\log H)\) scales.
The exponent is \(8(0.00124)\). This counts the intervals marked by
the coefficient test. Density theorems already give zero-free intervals;
the present implication supplies a test involving no zero ordinates
as input. A marked interval can still contain a zero. In particular
this argument gives no uniform improvement of the zero-free width.

A variant avoids the Maass adaptation of the beyond-Weyl estimate
entirely. Take \(M=T^{0.70}\), allowed dyadic scales
\(T^{1/3}\le N\le T^{0.71}\), and the cutoff for the auxiliary divisor
\(q\le T^{0.01}\). Then \(0.35-0.01>1/3\). The Weyl bound alone gives
margin \(0.70/2-1/3-1.4(0.001)-0.0001>0.015\) after the reciprocal
truncation, and the divisor tail costs \(T^{-0.0025}\) before the
\(T^{1.4h}\) loss. The proof gives (1) with 1.4 replacing 1.24 and
with these new scales. For this choice \(N^3\ge H\); the sixth moment
at threshold \(H^{-0.0014}(\log H)^{-3}\) gives
\(O_{\phi,\epsilon}(H^{0.0084+\epsilon})\) marked unit intervals.
It trades a later cutoff for a slightly smaller exceptional-set bound.
