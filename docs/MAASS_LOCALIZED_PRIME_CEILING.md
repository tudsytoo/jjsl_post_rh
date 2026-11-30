# A localized prime-power test and its fixed-form prime ceiling

Fix the even level-one Hecke–Maass form of Paper A. Write a nontrivial zero as
\(\beta+i\gamma\). For all sufficiently large \(|\gamma|\), the following is excluded:
\[
                (1-\beta)\log|\gamma|\le 0.08446 .
\]
The rank-six alternating test itself excludes the range up to 0.06249.
The larger constant uses a freely chosen autocorrelation test. The earlier
[adjoint certificate](MAASS_ADJOINT_ZERO_RESTRICTIONS.md) gave 0.056401.
These comparisons are internal to the project.

For each fixed spread \(\Delta\) and every \(D<2\sqrt{2(0.08446)}\),
the centered **untwisted prime-only** ramp in the
[arithmetic reduction](FUNDAMENTAL_CLASS_MAASS_ARITHMETIC_CEILING.md) satisfies
\[
              |G_{m,\mathrm{prime}}(X)|\ll_{\phi,\Delta,D}
                     X\exp(-D\sqrt{\log X})
\]
for all \(X\ge2\), uniformly over finite ranks and the triangular limit.
This gives a numerical exponent for the subpower saving. The threshold in
height for zero exclusion and the implied constant for the ramp are unspecified.

## Put the localization into both positive norms

Let \(T=|\gamma|,\ L_T=\log T,\ \sigma=1+a/L_T\), with fixed \(a>0\).
Use the [Stechkin measure and paired explicit formula](MAASS_ZERO_PACKET_RESTRICTIONS.md),
\(k=1-1/\sqrt5\), and \(A=\zeta L(\operatorname{sym}^2\phi)\).
Write \(x=\log(p^n)\), \(b=b_\phi(p^n)\), and
\(d\mu=(\log p)(p^{-n\sigma}-5^{-1/2}p^{-n\sigma_1})\), where
\(\sigma_1=(1+\sqrt{1+4\sigma^2})/2\).
Take an even probability measure \(\nu\) with real characteristic function
\(B(y)=\int\cos(uy)d\nu(u)\) satisfying \(0\le B\le1\).
Set \(J(z)=\int_0^\infty B(y)e^{-zy}dy\).
For \(0<e<1\) put \(\alpha=1+e\cos(2Tx)\).
The signed observable is \(I=\int b B(x/L_T)\cos(Tx)d\mu\).
Cauchy–Schwarz now gives
\[
 |I|^2\le \left(\int b^2 B\alpha\,d\mu\right)
           \left(\int B\cos^2(Tx)/\alpha\,d\mu\right),
\]
where every occurrence of \(B\) is at \(x/L_T\). This placement uses
pointwise nonnegativity of the test in addition to positivity of its Fourier measure.

Divide each factor by \(L_T\). At bounded scaled offsets \(u\), the
low-frequency logarithmic derivative of the self-pair at \(u/L_T\)
has limit \(a/(a^2+u^2)\) after normalization, by its simple pole at one.
Integrating against \(\nu\) gives \(J(a)\) by the Laplace cosine integral.
At frequencies \(2T+u/L_T\) the adjoint upper bound gives
\(3k/2+o(1)\), uniformly for bounded \(u\). Thus the first normalized
factor has limsup at most \(J(a)+3ke/2\). For the second, the circle mean of
\(\cos^2(t)/(1+e\cos(2t))\) is
\(g=1/(1+e+\sqrt{1-e^2})\). Its nonconstant even harmonics have normalized
zeta logarithmic derivative tending to zero by the
[Vinogradov–Korobov estimate](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md).
Its constant harmonic contributes \(gJ(a)\).
These limits extend to unbounded offset support: first truncate the
offsets and the absolutely summable harmonic series. Absolute prime-power
bounds for omitted terms divided by \(L_T\) are at most a constant
depending on \(a,e\) times the omitted mass or absolute coefficient sum,
using \(P_A(\sigma,0),P_\zeta(\sigma,0)\sim L_T/a\).
The same tail bound for the signed observable follows by Cauchy–Schwarz.

For any sequence of putative zeros with \(0\le (1-\beta)L_T\le c\),
pass to a subsequence on which the displacement tends to \(b_0\in[0,c]\).
At bounded offsets retain this zero in the paired standard explicit
formula, then remove the truncation as above. This gives
\(\limsup I/L_T\le k-J(a+b_0)\le k-J(a+c)\).
Here monotonicity holds *after integration* since \(B(y)\ge0\).
Individual Cauchy kernels at large offsets need no monotonicity.
Consequently a necessary condition is
\[
       J(a+c)-k\le \sqrt{g J(a)(J(a)+3ke/2)}.                 \tag{1}
\]
If \(B\) is integrable this also holds at \(a=0\) by continuity after
the height limit. All explicit formulas were used at \(\sigma>1\).

## Two strict certificates

For the alternating rank-six packet use \(B(y)=(1+\cos(dy))/2\). Then
\(J(z)=(1/z+z/(z^2+d^2))/2\). At
\((a,d,e,c)=(0.175,0.1654,0.508,0.06249)\), the left side minus the
right side of (1) lies between 0.0000393 and 0.0000395.

For the second test take the autocorrelation of
\(f(t)=\cos(\pi t/h)\mathbf1_{|t|\le h/2}\), divided by \(\|f\|_2^2\).
Its Fourier probability density is proportional to \(|\widehat f|^2\).
It is pointwise nonnegative since \(f\ge0\). For \(v=|y|/h\le1\),
\[
 B(y)=(1-v)\cos(\pi v)+\sin(\pi v)/\pi,
\]
and it vanishes outside. With \(w=zh-i\pi\), integration gives
\[
 J(0)=4h/\pi^2,\qquad
 J(z)=h\left[\Re\frac{w-1-e^{-zh}}{w^2}
                 +\frac1\pi\Im\frac{1+e^{-zh}}{w}\right].
\]
At \((a,h,e,c)=(0,10.49,1/2,0.08446)\) the strict margin is between
0.00005672 and 0.00005673. Both interval checks can be reproduced with:

```python
from mpmath import iv as I

I.dps = 35
r = I.mpf
k = 1 - 1/I.sqrt(5)

def margin(signal, mass, e):
    g = 1/(1 + e + I.sqrt(1-e**2))
    return signal - k - I.sqrt(g*mass*(mass + 3*k*e/2))

a, d, e, c = map(r, ['0.175', '0.1654', '0.508', '0.06249'])
def rank_six(z):
    return (1/z + z/(z*z+d*d))/2

print(margin(rank_six(a+c), rank_six(a), e))
h, c = map(r, ['10.49', '0.08446'])
w = h*c - I.j*I.pi
u = I.exp(-h*c)
signal = h*(((w-1-u)/w**2).real + ((1+u)/w).imag/I.pi)
print(margin(signal, 4*h/I.pi**2, r('0.5')))
```

## Sum the zeros back into the fixed prime ramp

Use the [centered ramp explicit formula](FUNDAMENTAL_CLASS_WINDOW_SANITY_CHECK.md)
one shift at a time. For \(|v|\le\Delta\) the high-zero terms are
\(X^{\rho-iv}/[(\rho-iv)(1-\rho+iv)]\). For
\(|\Im\rho|>2\Delta+10\) their absolute values are
\(\ll X^\beta/(1+|\Im\rho|)^2\). Bounded nontrivial zeros cost
\(O_{\phi,\Delta}(X^{1-\eta})\) for some \(\eta>0\) by compactness and
line-one nonvanishing. Uniformity for the remaining contour terms can be
seen by enclosing the trivial zeros on the imaginary axis and the kernel
pole at zero in one rectangle \(|\Re s|\le\xi, |\Im s|\le H\).
Take \(H>|t_\phi|+\Delta+2\), then take \(0<\xi<1/4\) so small that no
shifted nontrivial zero meets this rectangle for any \(|v|\le\Delta\).
Its boundary integral is \(O_{\phi,\Delta}(X^\xi)\), also when two
poles coalesce. The line at \(-1/4\) is uniformly bounded by the
functional equation as in the cited explicit formula. Averaging over the
probability measure of shifts preserves these bounds.

Put \(U=\log X\). In a dyadic ordinate block \([H,2H]\) with \(H\) large,
at most two zeros, counted with multiplicity, satisfy
\((1-\beta)\log H\le0.235\) by the [dyadic count](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md).
For any \(c'<0.08446\) these two have \(1-\beta\ge c'/\log H\) once
\(H\) is large, since \(\log(2H)/\log H\to1\).
Every other zero has \(1-\beta>0.235/\log H\), and there are
\(O_\phi(H\log H)\) of them. With \(v_H=\log H\), the block divided by
\(X\) therefore costs at most a constant times
\[
 e^{-2v_H-c'U/v_H}+(1+v_H)e^{-v_H-0.235U/v_H}.
\]
Conjugation covers negative ordinates. In a dyadic sum of
\((1+v_H)^j e^{-b v_H-dU/v_H}\), reserve an arbitrarily small fixed
fraction of \(b v_H\) for summability and apply AM–GM to the rest.
This gives every exponent strictly below \(2\sqrt{bd}\) on \(\sqrt U\).
Since \(0.235>2(0.08446)\), the sparse first term determines the stated
constant. The square and higher-power ramps cost \(O_\phi(\sqrt X)\)
uniformly by the absolute estimates in the arithmetic reduction.
Subtracting them gives the asserted bound for the primes alone.

## Why this computation stops short of a fixed power

There is a quantitative obstruction within (1). Put
\(q=(1+\sqrt2)^{-1/2}\), so \(\sqrt g\ge q\) for every permitted tilt.
To reverse (1) one must have
\[
 k<J(a+c)-qJ(a)
 \le\int_0^\infty(e^{-cy}-q)_+dy
 =\frac{1-q+q\log q}{c}.
\]
The inequality uses only \(0\le B\le1\) and \(a\ge0\).
Thus even allowing every such Fourier window in this certificate gives
\(c<0.131665\). A fixed width would require unbounded
\(c=(1-\beta)\log T\) at its boundary. This obstruction concerns the
specific norm bounds in (1). A signed arithmetic estimate could evade it.
In the zero sum, even one edge zero in a block with
\(\log H\asymp\sqrt{\log X}\) limits what absolute summation proves.
Cancellation in the untwisted long reciprocal sum of the
[fixed-power attempt](MAASS_PRIME_POWER_CEILING_ATTEMPT.md) remains unresolved.
