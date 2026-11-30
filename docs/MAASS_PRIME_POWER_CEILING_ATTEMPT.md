# Testing power cancellation for the signed Maass prime ceiling

The [arithmetic reduction](FUNDAMENTAL_CLASS_MAASS_ARITHMETIC_CEILING.md) leaves a centered prime ramp as the obstacle to fixed-form zero exclusion. Here we prove a square-root estimate in a moving twist average and separate out an arbitrarily short kernel in the fixed untwisted smoothed sum. The estimates describe different parts of the potential proof, and leave the fixed one-sided ceiling open.

## A square-root ceiling in long twist intervals

Fix a total spread \(\Delta>0\) and use the fixed-spread sinc-squared weight \(K_\Delta(u)=2(1-\cos(\Delta u))/(\Delta^2u^2)\), with value one at zero. Define
\[
 c_p=b_\phi(p)\log p\,K_\Delta(\log p),\qquad
 P_t(X)=-\sum_{p\le X}c_p p^{-it}
                    -X\sum_{p>X}\frac{c_p}{p^{1+it}} .
\]
At \(t=0\) this is the desired prime portion of the centered ramp. All tails converge absolutely. Indeed the Rankin–Selberg prime number theorem and Cauchy–Schwarz give \(\sum_{p\le x}|b_\phi(p)|\log p\ll_\phi x\), and the kernel gains two powers of \(\log p\).

For \(T\ge1\) and \(Z\ge3\) one has
\[
 \frac1T\int_T^{2T}\sup_{Z\le X\le2Z}|P_t(X)|^2\,dt
 \ll_{\phi,\Delta}
     \frac{Z}{(\log Z)^3}+
           \frac{Z^2}{T(\log Z)^2}.
 \tag{1}
\]
To prove this, first evaluate the mean square at a fixed \(X\). Write \(a_p(X)=-c_p\min(1,X/p)\). The bound
\(\sum_{p\le x}|b_\phi(p)|^2\log p\ll_\phi x\) and \(K_\Delta(u)\ll_\Delta u^{-2}\) give by partial summation
\[
 \sum_p |a_p(X)|^2\ll_{\phi,\Delta} X(\log X)^{-3},
 \qquad
 \sum_p p|a_p(X)|^2\ll_{\phi,\Delta} X^2(\log X)^{-2}.
\]
For the second bound the contribution of \(p>X\) is bounded by a constant times
\(X^2\int_X^\infty du/[u(\log u)^3]\). By the Montgomery–Vaughan mean value inequality the mean square divided by \(T\) is bounded by a constant times the first sum plus \(T^{-1}\) times the second. One can pass from finite polynomials by absolute convergence. The same proof works for \(X P'_t(X)=-X\sum_{p>X}c_p p^{-1-it}\), away from primes, using just the tail of the coefficient sums. The ramp is continuous and absolutely continuous on compact \(X\)-intervals. On the fixed-length interval \(\log Z\le u\le\log 2Z\), the elementary Sobolev bound for the square of the supremum uses the integral of \(|P_t(e^u)|^2+|\partial_u P_t(e^u)|^2\). Integrate in \(t\) and apply the two mean-square estimates. This proves (1). [Dirichlet polynomial mean value, Montgomery–Vaughan](https://opus.uleth.ca/server/api/core/bitstreams/9156431f-a802-4678-864a-2f9fb4720196/content)

For fixed \(\lambda>1\), cover \([Y,Y^\lambda]\) by dyadic intervals, divide (1) by \(Z\) on each, and sum. For \(Y\) large,
\[
 \frac1T\int_T^{2T}
       \sup_{Y\le X\le Y^\lambda}\frac{|P_t(X)|^2}{X}\,dt
    \ll_{\phi,\Delta,\lambda}
        \frac{1+Y^\lambda/T}{(\log Y)^2}.
 \tag{2}
\]
The first terms contribute \(O((\log Y)^{-2})\) because there are \(O(\log Y)\) intervals. The second terms sum geometrically after replacing \(\log Z\) by \(\log Y\). In particular for \(T\ge Y^\lambda\), outside a set of measure \(O(T/(\log Y)^2)\), one twist \(t\) works throughout the whole height window and satisfies \(|P_t(X)|\le\sqrt X\) there.

This ceiling is for a moving twisted test, averaged over long intervals. It leaves \(P_0\) uncontrolled. For a fixed Maass zero \(\rho\) the shifted logarithmic derivative has its corresponding central point at \(\rho-it\), and the ramp Mellin kernel there has the factor \(1/[(\rho-it)(\rho-it-1)]\). Its absolute value is of order \(T^{-2}\) for \(t\in[T,2T]\) with large \(T\). In the sinc-weighted case the same factor multiplies the leading logarithmic branch coefficient at that central point. Taking the good twists given by (2) therefore changes both the transform being tested and the strength of the signal from the fixed zero. It does not give the cofinal windows of a fixed transform required by the [window argument](FUNDAMENTAL_CLASS_WINDOW_SANITY_CHECK.md).

## Fixed untwisted smooth test and the long reciprocal sum

Let \(W\in C_c^\infty((1/2,2))\) and use either the fixed-spread kernel or its triangular finite-rank versions \(K_m\). Write \(L(s,\phi)=\sum_{n\ge1}\lambda(n)n^{-s}\), and denote the coefficients of \(L(s,\phi)^{-1}\) by \(\mu_\phi(n)\). Set
\[
 H_X(y)=W(y)K_m(\log X+\log y), \qquad
 \mathcal P_W(X)=\sum_p b_\phi(p)\log p\,H_X(p/X).
\]
For every fixed \(0<\eta<1\) there is an untwisted reduction
\[
 \mathcal P_W(X)
  =\sum_{\substack{d>X^{1-\eta}\\X/2<dr<2X}}
     \mu_\phi(d)\lambda(r)\log r\,H_X(dr/X)
          +O_{\phi,W,\Delta,\eta}(X^{1/2}).
 \tag{3}
\]
The error is uniform in the rank, and the inner indices on the right satisfy \(r<2X^\eta\).

To prove (3), first include all prime powers. The identity \(-L'/L=(-L')L^{-1}\) gives the full sum as
\[
 \sum_{d\ge1}\mu_\phi(d)
       \sum_{r\ge1}\lambda(r)\log r\,H_X(dr/X).
\]
The archimedean gamma factors and the functional equation give fixed-strip polynomial bounds for the entire function \(L'(s,\phi)\). The smooth compact test has uniformly bounded seminorms because all \(K_m\) are Fourier transforms of probability measures supported in \([-\Delta,\Delta]\). Mellin inversion of the inner sum can therefore be moved arbitrarily far left, giving \(O_{\phi,W,\Delta,A}((X/d)^{-A})\) for any fixed \(A>0\), with no residue. This argument is for the untwisted inner cusp-form sum. The Euler polynomial of \(1/L\) and the Satake bound give a polynomial upper bound on each \(|\mu_\phi(d)|\). Hence the entire sector \(d\le X^{1-\eta}\) is \(O(X^{-B})\) for any fixed \(B\), on taking \(A\) large enough in terms of \(\eta,B\). The prime squares removed from the full sum cost \(O_\phi(X^{1/2})\) by the Rankin–Selberg and ordinary prime number theorems. The higher powers cost \(O_\phi(X^{85/192})\) as in the [prime-power calculation](FUNDAMENTAL_CLASS_MAASS_ARITHMETIC_CEILING.md). This proves (3).

The reduction (3) gives rapid cancellation for every power-short reciprocal-divisor sector, independently of the rank. It leaves a signed sum of reciprocal coefficients at lengths \(d>X^{1-\eta}\), where the squarefree part is the Möbius–Hecke correlation already isolated in the [fixed-form arithmetic analysis](MAASS_ROUGH_SQUAREFREE_SUM.md). There is no power bound here for that long sector. In particular (2) and (3) supply neither a fixed untwisted ceiling on cofinal windows nor a new zero exclusion.
