# Counting near-edge Maass zeros with the unsplit signed detector

Fix the even level-one Maass form \(\phi\) of Paper A. Let \(H\) be
large and \(0\le h\le 0.001\). A test using only its Dirichlet
coefficients marks at most
\[
             O_\phi\big(H^{1.37h}(\log H)^7\big)                 \tag{1}
\]
unit intervals in \([H,2H]\). Every zero with \(\beta\ge1-h\) in this
band lies in a marked interval. The corresponding count of zeros,
including multiplicities, is \(O_\phi(H^{1.37h}(\log H)^8)\).
The constants are uniform over the indicated widths.
At \(h=0.001\) the candidate interval exponent is 0.00137,
compared with 0.0084 in the previous [two-sum detector](MAASS_SIGNED_TWO_SUM_DETECTOR.md).
These tests use different coefficients. A version relying only on the
standard Maass Weyl bound gives 1.49 in place of 1.37.

## A common signed polynomial throughout the height band

Set \(Y=H^{0.065}\), \(M=H^{0.62}\), \(X=YM\), and let \(W\) be smooth,
equal to one on \([0,1]\), and zero above 2. Define
\[
 c_Y(n)=\sum_{d\mid n,\ d\le Y}\mu_\phi(d)\lambda_\phi(n/d).
\]
At each zero \(\rho=\beta+i\gamma\) under consideration,
\[
             \sum_{Y<n\le2X}c_Y(n)W(n/X)n^{-\rho}
                         =-1+O_\phi(H^{-0.0004}).                \tag{2}
\]
Indeed truncate the reciprocal at \(Y\). For each \(d\le Y\) approximate
\(L(\rho)\) by the smooth Dirichlet sum with cutoff \(W(m/(X/d))\).
Every such length is at least \(M\). The omitted dyadic blocks have
the estimates in the [signed approximation](MAASS_SIGNED_TWO_SUM_DETECTOR.md),
uniformly for \(H\le\gamma\le2H\); changing the cutoff length affects
only bounded smooth seminorms on the transition blocks. The absolute
outer cost \(O(Y^h\log H)\) is smaller than the \(O(M^h\log H)\)
already allowed there. In the resulting sum the cutoff depends on
\(dm\) alone. For \(n\le Y\) all divisors occur and their convolution
is the unit at 1. This proves (2). For the Weyl-only version use
\(M=H^{0.68}\): the exponent margin including the outer cost is
\(0.68/2-1/3-(0.68+0.065)0.001-0.0001>0.005\).

Choose a nonnegative smooth dyadic partition \(V(n/N)\) supported
on \([1/2,2]\). Mark a unit interval if some \(t\) in its intersection
with the band, some \(1-h\le b\le1\), and some contributing dyadic
\(Y/2\le N\le4X\) satisfy
\[
 \left|\sum_{Y<n\le2X}c_Y(n)W(n/X)V(n/N)n^{-b-it}\right|
                    \ge c/\log H.                                \tag{3}
\]
Choose the fixed \(c>0\) small enough in terms of the number of
dyadic blocks divided by \(\log H\); (2) marks every relevant zero.
In particular the coefficients, scales and threshold can be chosen
without looking up any zeros.

## The Gram matrix has only ordinary zeta in its off-diagonal

At a common dyadic scale keep \(R\) witnesses \((b_i,t_i)\) with
unit-separated \(t_i\). In the Euclidean space indexed by integers
\(n\asymp N\) use vectors
\[
       v_i(n)=V(n/N)(n/N)^{-b_i+i t_i},
\qquad A(n)=\mathbf1_{n>Y}c_Y(n)W(n/X).
\]
The constant phase introduced by \(N^{it_i}\) does not affect
absolute values. Each inner product has magnitude at least
\(cN^{1-h}/\log H\). Also
\[
                     \|A\|_2^2\ll_\phi N(\log H)^4.              \tag{4}
\]
For this, majorize \(|c_Y|\) by the unrestricted multiplicative
convolution \(g=|\mu_\phi|*|\lambda_\phi|\). The first coefficient of
the Euler product for \(\sum g(n)^2 n^{-s}\) is
\(4|\lambda_\phi(p)|^2\). Its sum over primes weighted by \(p^{-s}\) is
at most \(4\log L(s,\phi\times\tilde\phi)\) for real \(s>1\).
The terms of degree at least two contribute \(O_\phi(1)\) in the
logarithm, since \(g(p^j)\ll(j+1)^3p^{7j/64}\) and
\(2(1-14/64)>1\). Rankin's trick at \(1+1/\log N\) and the simple
self-pair pole yield (4).

Write \(\tau=t_i-t_j\), \(\theta=0.0075\). Mellin inversion of
\(V(y)^2 y^{-b_i-b_j}\) expresses the Gram entry, up to a unit phase,
as an integral of \(N^s\zeta(s-i\tau)\) times a rapidly decreasing
Mellin transform. Moving from \(\Re s=2\) to \(1-\theta\) gives
\[
 |\langle v_i,v_j\rangle|
 \ll N(1+|\tau|)^{-2}
        +N^{1-\theta}H^{\theta^{3/2}/2+\epsilon}.                 \tag{5}
\]
The first term is the residue at \(1+i\tau\). The second is
[Heath-Brown's zeta bound, Theorem 5 (9)](https://arxiv.org/pdf/1601.04493)
with the coefficient \(1/2\) in the exponent, integrated against the
Mellin transform. At bounded zeta ordinate compactness on the shifted
line suffices. Uniform smooth seminorms for \(b_i,b_j\in[0.999,1]\)
justify uniformity of (5). This is the reason to keep the signed
convolution in the coefficient vector: the Gram entries do not contain
its coefficients.

The squared projections sum to at most \(\|A\|_2^2\) times the
largest absolute Gram row sum. The pole terms in a row total
\(O(N)\) by spacing. Equations (3)–(5) yield
\[
 R\ll (\log H)^6 N^{2h}
       \left(1+R N^{-\theta}H^{\theta^{3/2}/2+\epsilon}\right).
\]
The term proportional to \(R\) on the right can be absorbed.
Indeed at the worst lower length exponent and largest width,
\[
 0.065(0.0075-0.002)-\tfrac12(0.0075)^{3/2}>0.000032.
\]
Take \(\epsilon=0.000005\); the remaining power absorbs the logarithms
and the fixed factor in \(N\ge Y/2\). This proves
\(R\ll N^{2h}(\log H)^6\). Select one witness in each marked interval
and group them by dyadic scale and parity of the integer interval
index. Each parity gives unit separation. There are \(O(\log H)\)
scales, \(N\ll H^{0.685}\), proving (1). The standard local zero
count for the fixed form costs one more logarithm for multiplicities.
With the Weyl-only cutoff \(N\ll H^{0.745}\), giving the claimed
alternative. Unlike a bound with an unspecified additive epsilon in the
final exponent, the logarithmic loss here is explicit.

## How the exponent changes closer to one

Let \(v_*=608/995\). For every fixed sufficiently small \(\eta>0\) there
is \(h_0(\eta)>0\) such that for \(0\le h\le h_0(\eta)\) the same
construction bounds marked intervals by
\[
             O_{\phi,\eta}\big(H^{(2v_*+\eta)h}(\log H)^7\big).
\]
Take \(Y=H^{\eta/4}\) and \(M=H^{v_*+\eta/4}\). In the short-log-phase
estimate the lower length now has fixed positive slack above \(v_*\),
so a fixed power survives truncation for all sufficiently small \(h\)
(depending on \(\eta\)). For \(\alpha=\eta/4\) choose a fixed
\(0<\theta<1\) so small that \(\theta^{3/2}/2<\alpha\theta/2\).
Then choose \(h_0\) and the zeta epsilon so that
\(\alpha(\theta-2h_0)>\theta^{3/2}/2+\epsilon\).
This gives the same absorption and the maximum length is
\(H^{v_*+\eta/2}\). One cannot send \(\eta\) to zero at fixed width
in this argument.

This is a fixed-form density result assembled from mollified zero
detection, a Halász–Montgomery Gram estimate and the short log-phase
bound. [Earlier Maass zero-density work](https://www.sciencedirect.com/science/article/pii/S0022314X1830221X)
and related literature must be compared before making any priority
claim. Even perfect orthogonality leaves the diagonal \(O(N)\) in
(5). Consequently the argument counts rare zeros but does not
exclude an isolated one or prove a wider uniform zero-free region.
