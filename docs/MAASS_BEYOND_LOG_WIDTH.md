# Testing a superlogarithmic zero-free width for the fixed Maass form

Throughout, \(L(s)=L(s,\phi)\) is the standard function of the fixed even
level-one Hecke–Maass form in Paper A. The uniform target is
\((1-\beta)\log |\gamma|\to\infty\) along its nontrivial zeros.
This is weaker than a fixed zero-free strip. We obtain a necessary
arithmetic signature for failure of the target, at the *same ordinate*
as the zero. We also give an unconditional wider region on long intervals
of ordinates from a published density theorem. Uniform width remains open.

## A zero forces power growth on every fixed small disk

Fix \(C>0\) and consider any sequence of zeros \(\beta+iT\), \(T\to\infty\),
with \((1-\beta)\log T\le C\). Put
\[
   K=(1-2^{-1/4})^2/2,\quad a=C/(2^{1/4}-1),\quad
   s_0=1+a/\log T+iT .
\]
For every fixed \(0<r<1/4\), along this sequence,
\[
  \liminf_{T\to\infty}
    \frac{\log \max_{|s-s_0|\le r}|L(s)|}{r\log T}
                  \ \ge\ K/C.                                      \tag{1}
\]
In particular, a zero going this far to the right forces large values
of the ordinary entire function nearby.

Here are details avoiding a degree-times-log-conductor remainder.
Let \(M\) be the maximum in (1) and use the disk Green function
in the differentiated Poisson–Jensen formula at the center. If \(w=s_0-\rho\)
for a zero in the disk, its term in \(\Re L'/L(s_0)\) is
\(\Re(1/w)(1-|w|^2/r^2)\). This follows by differentiating the disk
Blaschke factor at the center. Every such term is nonnegative since
\(\Re s_0>1\). The derivative of the harmonic extension of the boundary
log modulus in the real direction is the integral of
\((2/r)\cos\theta\,\log|L(s_0+r e^{i\theta})|\) against normalized angle.
Subtract \(\log M\) in this integral. Jensen gives boundary mean log modulus
at least \(\log |L(s_0)|\), so the derivative is at least
\(-(2/r)\log(M/|L(s_0)|)\). Retaining the specified zero gives
\[
 \Re L'/L(s_0)\ge
   \frac{\log T}{a+C}-O_{a,C,r}(1/\log T)
        -\frac{2}{r}\log\frac{M}{|L(s_0)|}.
\]
Radii approaching \(r\) from below handle any boundary zeros.

For the opposite inequality use the unmodified Euler series at
\(\sigma=\Re s_0\). Cauchy–Schwarz on prime powers bounds
\(|\Re L'/L(s_0)|\) by the product of the square roots of
\(-A'/A(\sigma)\) and
\(\tfrac12[-\zeta'/\zeta(\sigma)-\Re\zeta'/\zeta(\sigma+2iT)]\),
where \(A=L(\phi\times\tilde\phi)\).
The first is \((\log T)/a+O(1)\) before taking the square root, and
the second is \((\log T)/(2a)+o(\log T)\) by the
[unconditional zeta estimate](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md).
Also \(|\log |L(s_0)||=O_{\phi,a}(\log\log T)\), by Cauchy–Schwarz
for the Euler logarithm with \(\log A(\sigma)\) and \(\log\zeta(\sigma)\).
Combining gives half of \(1/(a+C)-1/(\sqrt2\,a)\) in (1).
The displayed \(a\) maximizes that difference and yields \(K/C\).

## Locate the necessary Hecke sum at the zero ordinate

Set \(d=\min(1/8,K/(4C))\). Given any fixed \(0<\eta<1/6\) and
\(\delta>0\), for all sufficiently large members of the sequence above
there must be a dyadic length and a partial sum with
\[
 T^d\le N\le T^{2/3+\eta},\qquad
 \max_{N\le u\le 2N}
 \left|\sum_{N<n\le u}\lambda_\phi(n)n^{-iT}\right|
                       \ge N^{1-\delta}.                              \tag{2}
\]
Endpoints can be taken integral in the partial sums. Neither a reciprocal
coefficient nor a prime indicator occurs.

To prove this, partition the Dirichlet series by a fixed smooth dyadic
partition of unity with scales \(N=2^j\) and support in \([N/2,2N]\),
plus finitely many initial terms. For \(s=\sigma'+it\) on the disk the
dyadic piece is
\(D_N(s)=\sum \lambda_\phi(n)n^{-s}W(n/N)\).
Rankin–Selberg gives \(\sum_{n\le x}|\lambda_\phi(n)|\ll_\phi x\)
and hence \(|D_N(s)|\ll N^{1-\sigma'}\).
Mellin inversion and a shift to \(\Re(s+w)=1/2\) give, uniformly,
\[
 |D_N(s)|\ll_{\phi,W,\epsilon} N^{1/2-\sigma'} T^{1/3+\epsilon}.
\]
Here the rapid decay of the Mellin transform absorbs the integration
variable in the [fixed-form Weyl bound](https://arxiv.org/abs/1810.10479).
This estimate gives normal convergence of the dyadic expansion locally
in \(\Re s>1/2\), with equality to \(L\) by continuation.

Choose \(r>0\) sufficiently small that \(r<\delta/2\) and
\((1/2-r)(2/3+\eta)>1/3\). Choose \(\epsilon\) smaller than the latter
strict margin. Scales \(N> T^{2/3+\eta}/2\) then contribute \(o(1)\)
in total by geometric summation. Scales \(N<2T^d\) contribute
\(O_r(T^{dr})\). By (1) the disk maximum is at least \(T^{3dr}\) for
large \(T\). Some remaining smooth piece at a maximizing point has
size \(\gg T^{3dr}/\log T\).

Split its support at \(N\). On each half partial summation transfers the
weight \(x^{-\sigma'-i(t-T)}W(x/N)\) to a maximal partial sum with twist
*exactly* \(T\). Its supremum plus total variation is \(O_W(N^{-\sigma'})\)
because \(|t-T|\le r\). Endpoint terms satisfy the same estimate.
One of the two resulting dyadic scales \(M=N/2,N\) therefore has
maximum \(\gg M^{1-r}T^{3dr}/\log T\). A coefficient at the lower support
endpoint has zero smooth weight. This proves (2) since \(r<\delta/2\)
and both scales obey its length bounds.

**Consequence.** It suffices, for one fixed \(\eta\in(0,1/6)\) and each
fixed \(d>0\) below \(1/8\), to save *any* fixed power of \(N\) in these
maximal Hecke sums, uniformly for \(T^d\le N\le T^{2/3+\eta}\).
Indeed apply (2) with half the asserted saving and, if necessary, a
smaller lower length exponent. This would give a width
\(\omega(1)/\log T\); the argument gives no particular rate for the
diverging factor. The Weyl estimate itself only saves for lengths above
\(T^{2/3+\eta}\) at small enough disk radius. The Rankin–Selberg
absolute bound allows a sum of size \(N\) everywhere below that cutoff.
Neither input supplies the required uniform cancellation in (2).

## What holds unconditionally on long intervals

[Lemke Oliver and Thorner, Corollary 1.2](https://lemkeoliver.github.io/papers/15-AutoLFZDE.pdf)
give \(N_\phi(1-h,3T)\ll_\phi (3T)^{Ah}\) for some absolute \(A\)
after fixing the form and increasing the constant. At
\(h=\log\log T/\log T\) there are therefore \(O_\phi((\log T)^A)\)
exceptional zero ordinates. They partition \([T,2T]\) into gaps, one
of length \(\gg_\phi T/(\log T)^A\). Its middle half is a closed
zero-free interval of heights throughout the strip \(\Re s\ge1-h\).
Shrinking each end by any fixed ladder spread \(\Delta\) leaves that
order of length for all bounded shifts simultaneously.
More generally all but \(O_\phi(T/(\log T)^2)\) centers in \([T,2T]\)
have a zero-free height neighborhood of radius \(T/(\log T)^{A+2}\)
at this width, by deleting that neighborhood of every exceptional
ordinate in \([T/2,3T]\). Fixing instead any sufficiently small constant
\(h>0\) gives at least one gap of length \(\gg_{\phi,h}T^{1-Ah}\)
in a fixed-width strip by the same argument.

These interval conclusions are direct consequences of the published
density theorem. They allow individual exceptional zeros exactly where
(2) needs pointwise cancellation. The disk argument isolates an
alternative to the signed prime ceiling for a uniform breakthrough.
