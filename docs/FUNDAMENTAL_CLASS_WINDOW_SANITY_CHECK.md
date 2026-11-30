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
