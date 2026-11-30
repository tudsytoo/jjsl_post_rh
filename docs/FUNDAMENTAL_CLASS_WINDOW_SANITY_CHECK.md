# What the sparse-window theorem buys for the Maass ladder

The [window theorem](FUNDAMENTAL_CLASS_WINDOW_THEOREM.md) is a transfer theorem. Its Mellin computation identifies a concrete one-sided estimate with a spectral restriction, including the normalization and residue sign for Selberg zeta. The sparse-window step adapts the existing windowed Landau argument. Neither that step nor the Selberg and Ihara applications supplies a ceiling on an arithmetic family. The following two checks identify the gain and a limitation of the alternating Maass application.

## Fixed rank and spacing give exactly the usual zero-free half-plane

Fix an even level-one Hecke–Maass form \(\phi\), an integer \(m\ge1\), and a real \(V\). Set
\[
 Z_{m,V}(s)=\prod_{|k|<m} L(s+ikV,\phi)^{m-|k|}.
\]
Let \(G_{m,V}(x)\) be its centered ramp with \(a=1\), using the previous note's normalization. It is real since the shifts and their exponents are symmetric and \(L(\bar s,\phi)=\overline{L(s,\phi)}\). For \(1/2\le\theta<1\) the following are equivalent.

1. The standard \(L(s,\phi)\) has no zero with \(\Re s>\theta\).
2. The two-sided bound \(G_{m,V}(x)=O_{\phi,m,V,\theta}(x^\theta)\) holds for all \(x\ge1\).
3. A fixed one-sided ceiling \(G_{m,V}(x)\le Cx^\theta\) holds on cofinally many windows \([Y,Y^\lambda]\) for some \(\lambda>1\).

In fact the nontrivial zeros of the product are the multiset of the shifted nontrivial zeros of its factors. For the centered ramp one has
\[
 G_{m,V}(x)=
   \sum_{\rho\ \mathrm{nontrivial\ for}\ Z_{m,V}}
          \frac{x^\rho}{\rho(1-\rho)}
      +O_{\phi,m,V}(1+\log x),\qquad x\ge1 .
 \tag{1}
\]
The sum is absolute for fixed \(x\), with multiplicities.

**Proof.** The implication from 2 to 3 is immediate. For 3 to 1 use the window theorem: the product is entire and nonzero at \(1\), and its central factor is \(L(s,\phi)^m\). Its measure is absolutely Mellin integrable to the right of one by Cauchy–Schwarz against the Rankin–Selberg and zeta logarithmic derivatives as in the previous note.

For (1), write \(D(s)=-Z'_{m,V}(s)/Z_{m,V}(s)\). The uncentered ramp is the absolutely convergent vertical integral of \(D(s)x^s/[s(s-1)]\) on \(\Re s=2\), by the inverse Mellin identity for \((x-1)_+\). Move to \(\Re s=-1/4\). On that line the functional equation of each shifted Maass factor and absolute convergence on its reflected line give \(D(s)=O_{\phi,m,V}(\log(2+|\Im s|))\). For the horizontal integrals, the standard local zero count \(O_\phi(\log T)\) in each unit ordinate interval lets one choose heights tending to both infinities at distance \(\gg_{\phi,m,V}1/\log T\) from all the relevant shifted zero ordinates. The local logarithmic derivative formula on these horizontal segments gives \(O_{\phi,m,V}((\log T)^2)\), which the quadratic denominator absorbs. [Local zero count and logarithmic derivative for the fixed Maass form](https://www.impan.pl/shop/en/publication/transaction/download/product/83610)

The residue at \(1\) is exactly the centering term \(D(1)x\). The residues at the nontrivial zeros give the displayed sum. In the remaining strip the only trivial zeros can be on \(\Re s=0\), at finitely many translated archimedean points. Together with the pole of the kernel at \(0\), these cost \(O_{\phi,m,V}(1+\log x)\), including a possible double pole at zero. The new vertical integral is \(O_{\phi,m,V}(x^{-1/4})\). The unit-interval zero count also gives summability of \(1/|\rho(1-\rho)|\) over the nontrivial multiset. This proves (1), and 1 implies 2.

The equivalence applies at \(m=1\) too. The advantage of a higher rung, if any, has to come from an independent way to bound its particular weighted prime sum. The analytic transfer alone does not make the half-plane easier to prove.

## A counterexample to unrestricted adaptation of rank to the window

A proposed ceiling on a different ladder member for every window is a different problem. Without uniform analytic control it can hold while every member retains an excluded zero. This happens even for an entire single Euler factor with real coefficients.

Fix a prime \(p\) and \(0<\theta<\beta<1\). Start from
\[
 Z(s)=1-p^{\beta-s}.
\]
For each \(m\ge2\) choose \(V_m=2\pi/(m\log p)\) and form the alternating product using the same multiplicities \(m-|k|\) as above. Set \(z=p^{\beta-s}\). Grouping the exponents \(k\bmod m\) gives each \(m\)-th root of unity total multiplicity \(m\). Hence the product and its logarithmic derivative are
\[
 Z_m(s)=(1-z^m)^m,\qquad
 D_m(s)=-m^2\log p\,\frac{p^{m(\beta-s)}}{1-p^{m(\beta-s)}}.
 \tag{2}
\]
In particular every \(Z_m\) has a real zero of multiplicity \(m\) at \(\beta\). It has no poles and is nonzero at one, with absolute logarithmic-derivative convergence to the right of \(\beta\).

The Dirichlet measure of \(D_m\) has support beginning at \(p^m\). More explicitly, the normalized triangular prime-power factor vanishes exactly at every integer multiple of \(\log p\) whose exponent is not divisible by \(m\). For the centered ramp of \(Z_m\) with \(a=1\), the whole unsmoothed sum therefore vanishes for \(1\le x<p^m\), and
\[
 G_m(x)=-D_m(1)x
     =m^2\log p\,\frac{p^{-m(1-\beta)}}{1-p^{-m(1-\beta)}}\,x .
\]
For a given \(\lambda>1\), take \(m=\lceil K\log Y\rceil\) where
\[
       K\log p > \max\!\left(\lambda,\frac{\lambda(1-\theta)}{1-\beta}\right).
\]
Then \(Y^\lambda<p^m\) for large \(Y\), and \(\sup_{Y\le x\le Y^\lambda}G_m(x)/x^\theta\to0\). Thus even the *unnormalized* alternating ramp has arbitrarily good one-sided ceilings on the selected windows while a fixed real zero survives in each product. The actual convergence abscissa is \(\beta\). The ramp criterion allows \(a=1\), since it requires absolute convergence on \(\Re s>a\), as in the reduced Ihara application.

This example tests the analytic mechanism, not the Euler factors of a Maass form. It rules out an argument that permits arbitrary rank and spacing choices between windows using only the algebra of the alternating weights and the unquantified window theorem. A variable-rank Maass argument must additionally control the transform or the pole contribution uniformly relative to the window and explain why suppression of its prime powers cannot hide a surviving zero.


## A fixed complete-ladder limit still detects zeros

There is a version with \(m\to\infty\) where the preceding obstruction
does not occur. Keep the total spread \(\Delta>0\) fixed and set
\(V=\Delta/m\). Divide the ramp by \(m^2\). The triangular weights then
converge to the probability density
\[
   W_\Delta(v)=\frac{(\Delta-|v|)_+}{\Delta^2}.
\]
For each fixed \(x\), the normalized ramps converge to the centered
ramp \(G_\Delta(x)\) of
\[
 D_\Delta(s)=\int_{-\Delta}^{\Delta}W_\Delta(v)
                  D(s+iv)\,dv,\qquad D(s)=-L'(s,\phi)/L(s,\phi).
\]
On the prime-power measure this has multiplier
\[
 \widehat W_\Delta(\log p^n)
    =\left(\frac{\sin(\Delta\log(p^n)/2)}
                 {\Delta\log(p^n)/2}\right)^2 .
\]
The convergence at fixed \(x\) follows by Riemann sums, including the
centering \(D_\Delta(1)x\) since \(D\) is holomorphic along the compact
line-one segment. The absolute Mellin bounds to the right of one follow
from \(|\widehat W_\Delta|\le1\). The limit is a single ramp, so its
window condition has a fixed object on every window.

**Limit window criterion.** Choose \(\Delta\) away from the countable
set of positive values for which two distinct points of the zero
divisor and its translates by \(i\Delta,-i\Delta\) collide, or one of
the translated points is real. Here collisions involving distinct
copies of the same zero are also excluded by \(\Delta>0\), and a
multiple zero is treated as one point with its multiplicity. If
\(G_\Delta\) obeys the one-sided ceiling on cofinally many
\([Y,Y^\lambda]\), with fixed \(\lambda>1\) and \(0<\theta<1\), then
\(L(s,\phi)\) has no zero with \(\Re s>\theta\). The integrated
positive-part version of the window condition works too.

**Proof.** Let \(Q''=D\) on \(\Re s>1\). Two integrations by parts in
the triangular convolution give the identity
\[
 D_\Delta(s)=\frac{2Q(s)-Q(s+i\Delta)-Q(s-i\Delta)}{\Delta^2}.
 \tag{3}
\]
Near a zero \(\rho\) of multiplicity \(\ell\), a local branch of the
second primitive \(Q\) has singular term
\(-\ell(s-\rho)\log(s-\rho)\). It can be continued along paths avoiding
the zero divisor in \(\Re s>0\), with changes of primitive branch
affecting only holomorphic terms. Consequently the Mellin transform
\[
 \Phi_\Delta(s)=\frac{D_\Delta(s)}{s(s-1)}
                       -\frac{D_\Delta(1)}{s-1}
\]
has logarithmic branch points at \(\rho,\rho+i\Delta,\rho-i\Delta\)
in that half-plane. The central points have nonzero singular term
\[
 \frac{-2\ell}{\Delta^2\,\rho(\rho-1)}
                    (s-\rho)\log(s-\rho).
 \tag{4}
\]
For nonreal translated points the signs and phases of the coefficients
are immaterial. The generic choice of \(\Delta\) ensures that at a real
branch point only the central term can occur, and its coefficient in
(4) is positive. The point \(1\) is removable for the initial branch and
for its continuation inside the Taylor disks used below.

Use the same moment inequality (2) in the
[window theorem](FUNDAMENTAL_CLASS_WINDOW_THEOREM.md), with
\(g(t)=G_\Delta(e^t)\). Its proof uses only the ramp growth and the
ceiling, and bounds
\(|A_k(\sigma+i\eta)|+A_k(\sigma)\) by \(e^{o(k)}(\sigma-\theta)^{-k}\)
along the window-dependent sequence of \(k\). The only change is the
Taylor behavior at the closest singularity. Suppose \(p\) is a unique
nearest branch point to \(z_0=\sigma+i\eta\) and has distance less than
\(\sigma-\theta\). In a slightly larger disk slit radially outwards
from \(p\), choose the branch determined at \(z_0\). Formula (3) gives
analyticity there and a local expansion with singular term
\(c(s-p)\log(s-p)\), \(c\ne0\), followed by an analytic part and terms
of order \((s-p)^2\log(s-p)\). The slit disk can be taken with no other
branch points by discreteness. A possible Euler-kernel denominator at
\(1\) is removable there if the disk includes \(1\): the path from
the original right half-plane can reach \(1\) inside the slit disk
without circling a zero or a translated zero, and the centering uses
that branch. Singularity analysis, or the Taylor coefficients of
\((1-z)\log(1-z)\) and the next logarithmic term, gives
\[
      A_k(z_0)=\frac{c(z_0-p)^{1-k}}{k(k-1)}(1+o(1)).
 \tag{5}
\]
Here the coefficient of \(z^k\) in \((1-z)\log(1-z)\) equals
\(1/[k(k-1)]\) for \(k\ge2\); the next singular term is lower by a
power of \(k\) up to logarithms. [Logarithmic coefficient transfer](https://doi.org/10.1137/0403019)

If a branch point lies to the right of \(\theta\), choose \(\sigma\) as
in the window lemma so its nearest branch point is within
\(\sigma-\theta\) and no tie involves a real point. If that nearest
point is real, (4)–(5) give a positive coefficient at the real center
with exponential rate strictly larger than the window upper bound.
If the nearest point is nonreal, shift the center to a generic
\(\sigma+i\eta\) near its ordinate so the new unique nearest distance
is smaller than the radius of the real-center Taylor series. Then
(5) dominates the real-center coefficient in the moment inequality
and again contradicts the window upper bound. The additional \(k^{-2}\)
factor is subexponential. This proves the claim.

This fixed-spread limit is an admissible complete-ladder observable.
Its triangular convolution changes a zero pole to a logarithmic
branch singularity, yet the sparse-window argument still sees it.
The limit therefore avoids the specific drifting-rank fallacy above.
It still requires an independent ceiling for its sinc-squared weighted
Maass ramp.


The one-prime counterexample has fixed total spread
\(\Delta=2\pi/\log p\). It falls exactly in the excluded resonance set:
the zeros of the initial factor are spaced by \(i\Delta\), so the
central and translated terms in (3) cancel. Equivalently the sinc
weight vanishes on its entire prime-power support. Thus fixing total
spread alone is insufficient. The noncollision condition is part of
the zero-detection theorem.
