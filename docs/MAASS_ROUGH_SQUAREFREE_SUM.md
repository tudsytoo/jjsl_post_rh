# Removing small primes and repeated prime factors from the fixed-form problem

Fix the form of the [spectral test](MAASS_FIXED_FORM_SPECTRAL_TEST.md). Write
$a(n)=(-1)^{\Omega(n)}\lambda_\phi(n)$ and $S(Z)=\sum a(n)e^{-n/Z}$.
For large $X$ put $y=(\log X)^2$. There is an unconditional absolute bound
\[
 \sum_{\substack{n\ge1\\v_p(n)\ne1\ \forall p>y}}
 |\lambda_\phi(n)|e^{-n/X}\ll_{\phi,\varepsilon} X^{1/2+\varepsilon}.
\]
This includes arbitrary powers at the small primes. At larger primes it
allows every exponent except one. The estimate follows from the absolute
Euler-product bounds below, so this portion costs no cancellation at all.

The remaining cancellation can be localized more precisely. Define
\[
 M_y(Z)=\sum_{p\mid n\,\Rightarrow\,p>y}\mu(n)\lambda_\phi(n)e^{-n/Z}
\]
including $n=1$. The following uniform estimate is equivalent to GRH for
this form: for each $\varepsilon>0$, for all sufficiently large $X$ and
$0<Z\le X$,
\[
 |M_y(Z)|\ll_{\phi,\varepsilon} X^\varepsilon Z^{1/2+\varepsilon}.
\]

**Removing the Euler factors.** Write $G$ for the Dirichlet series of $a$
and $P_y$ for that of the coefficients of $M_y$. Initially in absolute
convergence, $G=A_y P_y$. If $x=p^{-s}$ and $l=\lambda_\phi(p)$, the
local factors of $A_y^{-1}$ are $1+lx+x^2$ for $p\le y$ and
$(1+lx+x^2)(1-lx)=1+(1-l^2)x^2-lx^3$ for $p>y$.

For a Dirichlet series $B$ put $\|B\|_\sigma=\sum |b(n)|n^{-\sigma}$.
For fixed $1/2<\sigma<1$,
\[
 \|A_y\|_\sigma+\|A_y^{-1}\|_\sigma
      \le \exp(O_{\phi,\sigma}(1+y^{1-\sigma}))=X^{o(1)}.
\]
Indeed $\sum_{n\le u}|\lambda_\phi(n)|^2\ll_\phi u$ by Rankin–Selberg.
Cauchy–Schwarz and dyadic summation bound
$\sum_{p\le y}|l|p^{-\sigma}\ll_{\phi,\sigma} y^{1-\sigma}$.
The sum over all primes of $(1+l^2)p^{-2\sigma}+|l|p^{-3\sigma}$
converges by the same estimate. For large primes the large-prime polynomial
and its inverse therefore each have local norm at most one plus a constant
times this summand, by the geometric series bound. For the small-prime
polynomial and its inverse the logarithm of each local norm is
$O(|l|p^{-\sigma}+p^{-2\sigma})$ outside a fixed finite set: the
Kim–Sarnak bound $|l|\le 2p^{7/64}$ makes this geometric expansion valid.
At the finite remaining primes the roots in Satake normalization have
modulus at most $p^{7/64}$, which ensures convergence of the inverse too.
[Hecke and Satake bounds, Fouvry–Ganguly](https://arxiv.org/pdf/1301.5507)

For the absolute subset estimate, use these same small-prime bounds for
the series of $|a(p^v)|$. At the large primes the $v=2$ contribution is
at most $(l^2+1)p^{-2\sigma}$ by the Hecke recurrence. The sum for
$v\ge3$ is $O_\sigma(p^{-3(\sigma-7/64)})$ by
$|\lambda_\phi(p^v)|\le(v+1)p^{7v/64}$, and $3(1/2-7/64)>1$.
The resulting product is $X^{o(1)}$. Apply $e^{-u}\ll_\sigma u^{-\sigma}$
and choose $\sigma$ sufficiently close to $1/2$.

**Transfer in both directions.** Coefficient convolution gives
$S(Z)=\sum_d A_y[d] M_y(Z/d)$ and
$M_y(Z)=\sum_d A_y^{-1}[d] S(Z/d)$, where brackets denote coefficients.
The equalities also hold for the exponential smoothing by absolute
convergence at each fixed scale. Under the displayed uniform estimate,
apply the first identity at $Z=X$, with exponent $\delta$ in place of
$\varepsilon$, to bound $S(X)$ by
$O(X^{1/2+2\delta}\|A_y\|_{1/2+\delta})$. Taking $\delta$ arbitrarily
small proves the fixed-form target. Conversely the target gives
$S(V)\ll_\delta V^{1/2+\delta}$ for all $V>0$, since the sum decays
exponentially at zero. The second identity and the inverse norm give
the rough estimate (use $\delta=\varepsilon$ for small $\varepsilon$;
for large $\varepsilon$ use exponential decay when $Z<1$, directly
from the defining rough sum, uniformly in $y$). The earlier Mellin
criterion identifies the target with GRH.

This isolates the squarefree large-prime correlation. Its analogue without
a small-prime exclusion is treated by Fouvry–Ganguly, Theorem 1.1:
their sharp-cutoff estimate at additive frequency zero is
$O_\phi(X\exp(-c\sqrt{\log X}))$. That theorem gives no fixed power saving
at frequency zero. The Euler-factor calculation above does not estimate
the remaining signed rough sum at square-root scale.
