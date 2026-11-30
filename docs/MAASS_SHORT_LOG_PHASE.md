# Short logarithmic-phase sums forced by an edge zero

Let \(\phi\) be the fixed even level-one Hecke–Maass form of Paper A.
Write \(K_0=(1-2^{-1/4})^2/2\), \(v_*=608/995\). Suppose that
\(\beta+iT\) is a zero with \((1-\beta)\log T\le C\), for a fixed \(C>0\).
Set
\[
 B=8C/K_0,\qquad d=\min(1/8,K_0/(4C)).
\]
For any sufficiently small fixed \(\eta>0\), every sufficiently high such
zero forces a sum on a scale
\[
 T^d\le N\le T^{v_*+\eta}
\]
with
\[
 \max_{N\le u\le2N}\left|\sum_{N<n\le u}\lambda_\phi(n)n^{-iT}\right|
       \gg_{\phi,C,\eta} N(\log T)^{-B}.                          \tag{1}
\]
Thus for each fixed lower length exponent it suffices to save arbitrarily
large *fixed powers of the logarithm* uniformly at these lengths to force
\((1-\beta)\log|\gamma|\to\infty\). Below we also give a smooth-test version,
where an average over heights is still insufficient. Constants are deliberately
loose to keep the dependencies explicit.

## Transferring the long-block estimate to the fixed Maass form

[Holowinsky–Munshi–Qi (HMQ), Theorem 1.1](https://arxiv.org/pdf/2104.05157)
is stated for holomorphic newforms. We need its logarithmic-phase estimates
on the two overlapping length ranges for a Maass form. Here is the change to
the proof at level one. We use HMQ's choices \(P=\sqrt N\) and
\(X=P^2 K^2/N\); their optimized \(K\) in the proof of Theorem 1.1
satisfies \(K\ge N^{2/3}\) and is polynomial in \(N\) on the ranges used
(see HMQ §7.1). In particular \(\sqrt X/P\gg N^{1/6}\). All bump functions
below have fixed support and bounded smooth seminorms.

Start with HMQ's right hand side (2.4) at level one, with \(\lambda_\phi\)
in the inner sum, trivial character, and the amplitude
\(V_6(y)=c_U y^{1/4}V(y)\), where we choose the nonzero normalization below.
In particular this expression before the prime average is
\[
 \frac{N^{1/4}}{p^{1/2}X^{3/4}}
 \sum_r e(f(r))V_6(r/N)
 \sum_n \lambda_\phi(n)S(n,r;p)e(2\sqrt{nr}/p)U(n/X).
\]
Here \(e(z)=e^{2\pi iz}\), \(p\asymp P\), and \(U\) is a fixed nonnegative
nonzero smooth bump on \([1,2]\). Expand
\(S(n,r;p)=\sum_{a\bmod p}^*e((na+r\bar a)/p)\) and apply the
[level-one Maass Voronoi formula, Theorem 9 and (3)–(4)](https://esavesalainen.fi/gl2maass.pdf)
to the \(n\)-sum, with dual index \(m\). The oscillating kernel comes
with \(p^{-1}e(-m\bar a/p)\). The other kernel contains
\(K_{2it_\phi}(4\pi\sqrt{mx}/p)\), \(x\asymp X\). Even for \(m=1\) its
argument grows as a power of \(N\). Its exponential decay in
\(\sqrt m\sqrt X/P\) absorbs every polynomial factor and the entire
sum over \(m,r,a\). This verifies the extra sign in Maass Voronoi.

The oscillating kernel has phases \(e(\pm2\sqrt{mx}/p)\) and leading
amplitudes \(c_\pm p^{1/2}(mx)^{-1/4}\) with \(c_-\ne0\);
these follow from the difference of the two fixed-order J-Bessel
asymptotics in the cited formula. The kernel integral for \(m=r\)
therefore equals
\[
 c_-p^{1/2}r^{-1/4}X^{3/4}\int U(y)y^{-1/4}dy\ (1+O_\phi(K^{-1})).
\]
Choose \(c_U\) as the reciprocal of the leading constant including the
integral. After summing the characters and including the Voronoi
factor, the multiplier is \(\mathbf1_{m\equiv r\bmod p}-1/p\).
The first part on the diagonal reproduces the desired original sum
with an \(O_\phi(N/K)\) error by Rankin–Selberg.

For completeness, after the normalization outside the integrals, the
oscillating integral for \(m\asymp N\) is
\(O_A((1+K|m-r|/N)^{-A})\). In the variable \(y=\sqrt{x/X}\)
both phases are linear, with frequencies proportional to
\((\sqrt r\pm\sqrt m)\sqrt X/p\). Integration by parts gives the bound
termwise in the fixed-order expansion. One may restrict to
\(N/4\le m\le 8N\) here. Outside this range both frequencies are
\(\gg K(1+\sqrt{m/N})\); repeating integration by parts makes the
result summably negligible. To control the unexpanded remainder take
arbitrarily many terms: each additional term costs
\((\sqrt{mX}/p)^{-1}\ll N^{-1/6}m^{-1/2}\), so the remainders also
sum to \(O(N^{-A})\) for any prescribed \(A\).
For a congruent off-diagonal, \(|m-r|\ge p\) and \(Kp/N\gg N^{1/6}\).
For the unrestricted \(-1/p\) term, sum the displayed decay first
over \(r\) for each \(m\), then use
\(\sum_{m\asymp N}|\lambda_\phi(m)|\ll N\).
Its total cost is \(O(N(1+N/K)/P)\), which is
\(O(N\sqrt K/P)\) since \(K\ge N^{2/3}\).
This proves HMQ (2.3) with its two original errors
\(N/K+N\sqrt K/P\) on the parameters needed here.

From HMQ (2.4) onward the \(r\)-Poisson transform is identical and the
only remaining coefficient input is
\(\sum_{n\asymp X}|\lambda_\phi(n)|^2\ll_\phi X\), in the Cauchy step
before (2.9). After that step their off-diagonal has no Hecke coefficients.
Their diagonal and two-dimensional exponential sum estimates therefore
give exactly (1.8) and (1.9) of their paper on the respective ranges.
In terms of \(v=\log N/\log t\), the two upper bounds for a smooth
block of \(\lambda_\phi(n)n^{it}\), up to \(t^\epsilon\), are
\[
 N^{2763/3758}t^{304/1879}\quad
 (608/995+\epsilon\le v\le2791/4311),\qquad
 N^{115/188}t^{139/564}\quad
 (139/219+\epsilon\le v\le79/115).
\]
Complex conjugation gives the negative phase. The ratios of the
\(t\) exponent to one minus the \(N\) exponent are exactly
\(608/995\) and \(139/219\). Since the two ranges overlap strictly,
they give a uniform power saving over \(N\) on
\([v_*+\eta/2,0.68]\) for small fixed \(\eta>0\). The constants are
uniform for bumps with uniformly bounded seminorms, as seen in the
integrations and estimates of HMQ. Scales above \(t^{0.68}\) are covered
by the ordinary Weyl bound as in the [earlier disk proof](MAASS_BEYOND_LOG_WIDTH.md).
This transfer is a deduction using the published off-diagonal estimates.
It makes no claim of priority for the Maass exponential sum bound.

## A shrinking disk measures logarithmic losses

Use \(a=C/(2^{1/4}-1)\), \(s_0=1+a/\log T+iT\) as in the
[fixed-radius argument](MAASS_BEYOND_LOG_WIDTH.md). Write \(L_T=\log T\),
\(r=B\log L_T/L_T\), and let \(M\) be the maximum of \(|L|\) in this disk.
Here we return to the finite-radius inequality before taking its limit:
\[
 \log M\ge \log |L(s_0)|+
 \frac r2\left[\frac{L_T}{a+C}-\frac{a+C}{r^2 L_T}
                    -\frac{L_T}{\sqrt2\,a}-o(L_T)\right].
\]
Indeed the retained zero lies inside the disk for large \(T\), its
Blaschke correction is bounded by \((a+C)/(r^2L_T)\), and the prime-side
error is independent of \(r\). Cauchy–Schwarz on the Euler logarithm
gives \(|\log |L(s_0)||\le\sqrt{\log\zeta(\Re s_0)\log
 L(\Re s_0,\phi\times\tilde\phi)}\le\log L_T+O_{\phi,a}(1)\).
Thus \(\log M\ge (BK_0/C-1-o(1))\log L_T\) and \(M\ge L_T^6\)
eventually. No fixed-radius error has been extrapolated to shrinking radii.

Use a fixed smooth dyadic partition as in the earlier proof. At a
maximizer \(s=\sigma'+it\), scales below \(2T^d\) cost at most
\(O(L_T^{1+Bd})=O(L_T^3)\) by the absolute Rankin–Selberg bound.
For scales above \(T^{v_*+\eta}/2\) up to \(T^{0.68}\), the smooth
block bounds just proved save a fixed power after division by \(N^{\sigma'}\):
\(N^{1-\sigma'}\le N^r\) costs at most a power of \(L_T\).
The support of a dyadic partition can be split into a fixed number
of smooth patches supported on dilates of \([1,2]\), with overlapping
patches and scale constants allowed. These constants fit into the slack
in the exponents. Equivalently one may use a partition at ratio
\(\sqrt2\) with support ratio two. The small change from \(T\) to
\(|t|=T+O(r)\) likewise fits into the slack (at the upper junction one
can use either estimate on a neighborhood of 0.68). For still larger
scales the Mellin–Weyl bound \(N^{1/2-\sigma'}T^{1/3+\epsilon}\) is
geometrically summable and \(o(1)\).

Consequently one of the remaining \(O(L_T)\) smooth blocks has
absolute value \(\gg L_T^5\) *after* the \(n^{-s}\) weighting. For
the original dyadic partition on \([N/2,2N]\), split at \(N\) and
remove the smooth weight and \(n^{-\sigma'-i(t-T)}\) by partial
summation. Their product has supremum plus total variation
\(O(N^{-\sigma'})\). One resulting dyadic scale \(M'=N/2\) or \(N\)
has partial sum \(\gg M'^{1-r}L_T^5\). The length cutoffs above allow
both scales in the range of (1), and \(M'^r\le L_T^B\).
This proves (1). The same argument before removing the smooth weight
requires only uniform estimates for smooth blocks with bounded
seminorms: the change of twist to \(T\) can be absorbed into the
amplitude \(y^{-\sigma'-i(t-T)}\) for \(y=n/N\).

The known exponential-sum estimates save a power in the band they
cover, whereas even a sufficiently large logarithmic saving would
suffice at the remaining lengths. We have not established such a saving
uniformly at the exceptional ordinates. The improved cutoff and the
weaker arithmetic requirement alone give no new all-height zero-free
region.

## A coefficient-only search for the remaining ordinates

The logarithmic threshold gives a further unconditional consequence.
In a dyadic height band \([H,2H]\) one can cover all ordinates satisfying
(1) by \(O_{\phi,C,\eta}((\log H)^E)\) unit intervals for a fixed
\(E=E(C,\eta)\). The intervals can be selected by testing only the
Hecke polynomials. This is a bound on the candidates produced by the
arithmetic test; the actual zeros satisfy stronger published density
bounds. Here are the details for the maximal partial sums.

Take \(k=\lceil1/d\rceil\), \(H^d\le N\le(2H)^{v_*+\eta}\) dyadic.
For any integer subinterval \(I\subset(N,2N]\) put
\(F_I(t)=\sum_{n\in I}\lambda_\phi(n)(n/N)^{-it}\).
The centered phases make the frequencies in \(F_I^k\) bounded by
\(k\log 2\). The product indices are integers \(m\le (2N)^k\).
The Dirichlet polynomial mean value inequality on \([H-2,2H+2]\)
and the unit-interval Sobolev inequality give
\[
 \sum_{J}\sup_{t\in J}|F_I(t)|^{2k}
   \ll_k (H+N^k)\sum_m |a_I(m)|^2,
\]
where \(J\) ranges over consecutive unit intervals meeting the band and
\(a_I(m)\) is the multiplicative convolution coefficient of the
\(k\) factors restricted to \(I\). Indeed the squared derivative norm
of \(F_I^k\) obeys the same mean bound, since each coefficient is
multiplied by \(\log(m/N^k)\).

Write \(b_k=|\lambda_\phi|^{*k}\) for the unrestricted convolution.
It is multiplicative, and
\[
 \sum_{m\le x} b_k(m)^2\ll_{\phi,k} x(\log(2x))^{k^2}.
\]
To see this, apply Rankin's trick at \(1+1/\log x\) for \(x\ge3\).
The first local coefficient is \(k^2|\lambda_\phi(p)|^2\).
Its sum against \(p^{-s}\) is at most \(k^2\log L(s,\phi\times\tilde\phi)\)
for real \(s>1\). The higher local terms have a uniformly summable
majorant over primes: by the fixed-form Satake bound,
\(b_k(p^j)\le {j+2k-1\choose 2k-1}p^{7j/64}\), and
\(2(1-14/64)>1\). The self-pair's simple pole gives the claim.

Bisect \((N,2N]\) into its usual binary tree. At each depth the
intervals \(I\) are disjoint, hence \(\sum_I|a_I(m)|^2\le b_k(m)^2\)
by summing absolute convolution weights first. Each initial segment
is a union of at most \(O(\log N)\) tree intervals. The inequality
\(|\sum_{i=1}^l z_i|^{2k}\le l^{2k-1}\sum_i|z_i|^{2k}\) and summation
over depths therefore give
\[
 \sum_J\sup_{t\in J}\max_{N\le u\le2N}
   \left|\sum_{N<n\le u}\lambda_\phi(n)n^{-it}\right|^{2k}
   \ll_{\phi,k} N^{2k}(\log H)^{k^2+2k}.
\]
We used \(N^k\ge H\); replacing \(n^{-it}\) by \((n/N)^{-it}\)
preserves each partial sum's magnitude. Mark a unit interval if any
allowed scale attains \(N/(\log H)^{B+1}\). For large \(H\) the extra
logarithm absorbs the constant in (1). Markov's inequality and the
\(O(\log H)\) scales give the explicit admissible exponent
\(E=k^2+2k+2k(B+1)+1\). Every logarithmic-edge zero in the band
lies in a marked interval. The argument supplies no control excluding
a zero *inside* a marked interval, and the large exponent makes this
an asymptotic localization rather than a practical numerical search.
