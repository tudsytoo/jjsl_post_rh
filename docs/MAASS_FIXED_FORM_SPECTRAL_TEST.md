# A spectral large-sieve test of the fixed-form height bound

Work at the first matched level, with level-one Hecke eigenvalues normalized by
$\lambda_f(1)=1$ and trivial central character. The arithmetic criterion in
[the height-packet note, §4](MAASS_EXCEPTIONAL_HEIGHT_PACKETS.md) permits the
single filter $\mathcal S_h-1$. Fix $h>0$ and a real $t_0$, put $s=1+it_0$,
and write $W(u)=e^{-e^{-h}u}-e^{-u}$. For fixed-form comparisons with the
Arthur criterion take its admissible $t_0$. The arithmetic calculation itself
is uniform in $t_0$.

## An unconditional estimate for the actual arithmetic height

Write $D_f(Y)=\sum_n b_f(n)n^{-s}W(n/Y)$, with $b_f$ the Dirichlet
coefficients of $1/L(s,f)$, and put
$E_f(X)=\int_X^{2X}|D_f(Y)|^2\,dY/Y$. For $T,X\ge2$,
\[
 \frac1{T^2}\sum_{0\le t_f\le T}^{\rm even}\omega_f E_f(X)
 \ll_{h,\varepsilon}(TX)^\varepsilon(X^{-1}+T^{-2}),
 \qquad \omega_f=(\operatorname{Res}_{z=1}L(z,f\times\bar f))^{-1}.
\]
In particular $T=\sqrt X$ gives the desired exponent in a spectral mean.
The family and its scale vary with $X$.

**Proof.** The Hecke polynomial $1-\lambda_f(p)x+x^2$ gives the exact
linearization $D_f(Y)=\sum_{k\ge1} a_k(Y)\lambda_f(k)$, where
\[
 a_k(Y)=\mu(k) k^{-s}\sum_{(b,k)=1}\mu^2(b)b^{-2s}W(kb^2/Y).
\]
Indeed a nonzero coefficient occurs only at $n=kb^2$ with squarefree coprime
$k,b$, and is then $\mu(k)\lambda_f(k)$. Thus the vector given to the
spectral sieve is independent of the form. For $k\le Y$, split at
$b=\sqrt{Y/k}$ and use $|W(u)|\ll_h\min(u,1)$ to obtain
$|a_k|\ll_h(kY)^{-1/2}$. For $k>Y$ one has
$|a_k|\ll_h k^{-1}e^{-e^{-h} k/Y}$.
For a dyadic block $k\asymp K\le Y$ the sum of squared coefficients is
$O_h(1/Y)$ (including a block crossing $Y$). The Deshouillers–Iwaniec
spectral large sieve bounds the squared spectral norm of this block by
$O_{h,\delta}((TK)^\delta(T^2+K)/Y)$. Add the block norms by the triangle
inequality. The $O(\log(2Y))$ small blocks cost logarithms, and the larger
blocks form a convergent exponentially decreasing tail using the second
pointwise estimate. Squaring and absorbing logarithms gives
$O_{h,\varepsilon}((TY)^\varepsilon(T^2+Y)/Y)$. Integration gives the claim.
[Large sieve statement and harmonic weights, Young, GL2 examples](https://www.icts.res.in/sites/default/files/seminar%20doc%20files/Matthew%20Young.pdf)

## Trying to isolate one form

Positivity costs the whole factor $T^2$ when extracting one fixed form from
this estimate. Optimizing $T\ge\max(2,t_\phi)$ leaves a term of order one
before epsilon losses. This loss has a direct explanation. On $N<n\le2N$
take $c_n=\overline{\lambda_\phi(n)}/N$. The Rankin–Selberg asymptotic
$\sum_{n\le x}|\lambda_\phi(n)|^2\sim C_\phi x$, $C_\phi>0$, gives
$\sum|c_n|^2\asymp_\phi N^{-1}$ but
$|\sum c_n\lambda_\phi(n)|\asymp_\phi1$. Consequently a bound using only
the squared norm of the coefficient vector cannot deliver the desired
fixed-form gain. These test coefficients differ from the actual $a_k$.
The test diagnoses the loss in the method, and makes no prediction against GRH.

## An independent arithmetic input that would suffice

There is a way to specify the correlation which the norm estimate discards.
Let $u(n)=(-1)^{\Omega(n)}$, the Liouville function, and
$G_f(z)=\sum u(n)\lambda_f(n)n^{-z}$. In $\Re z>1$,
\[
 G_f(z)L(z,f)=\frac{L(2z,\operatorname{sym}^2 f)}{\zeta(2z)}.
\]
Indeed at a prime, with $x=p^{-z}$ and Satake roots $\alpha\beta=1$, the
product on the left is $[(1-\alpha^2x^2)(1-\beta^2x^2)]^{-1}$.
The right side is holomorphic and nonzero for $\Re z>1/2$. For example,
absolute convergence of its logarithm there follows from that of the
Rankin–Selberg logarithm in $\Re(2z)>1$: for real Hecke traces,
$|\alpha^{2v}+\beta^{2v}|\le |\alpha^v+\beta^v|^2+2$.
This needs no finite-place Ramanujan assumption.

In particular it suffices to prove for this one form
\[
 \left|\sum_{n\ge1}u(n)\lambda_\phi(n)e^{-n/Y}\right|
 \ll_{\phi,\varepsilon}Y^{1/2+\varepsilon}.
\]
The Mellin integral against $Y^{-z}dY/Y$ then continues
$\Gamma(z)G_\phi(z)$ holomorphically to $\Re z>1/2$ by absolute convergence.
The Euler identity forces nonvanishing of $L(z,\phi)$ there, and the
functional equation gives GRH. Conversely GRH gives this smoothed estimate
by shifting the Mellin line, using the fixed-strip polynomial reciprocal
bound in the height-packet note. The sieve estimate above was obtained
without this input. A bound for Liouville summed alone does not bound its
pairing with the Hecke sequence. Establishing cancellation in this particular
pairing, or in the explicit squarefree vector above, remains open here.
