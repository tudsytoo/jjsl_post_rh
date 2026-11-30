# Combining alternating and coherent Maass pole orders across ranks

The rank-six alternating wall has two unshifted mixed factors and two ordinate shifts. The coherent rank-six wall has four unshifted factors. Here we keep the shifts visible in every rank and calculate the contribution of all the shifted copies of a given zero together. The calculation gives rank-uniform amplification of a *local pole packet*. We also give a rank-uniform version of the available global decay estimate, which is still subpower in height.

## All-rank alternating wall

Fix \(u=i\tau\) and \(v=iV\) with \(\tau/V\) irrational. In rank \(3m\) use the label order \((\phi,\mathbf1)^m\) with Maass and trivial twists
\[
 a_i=u/3+(i-(m+1)/2)v,\qquad
 b_i=-2u/3+(i-(m+1)/2)v,\qquad 1\le i\le m.
\]
The weighted trace is zero. At fixed \(m\) the original same-type differences, and the mixed differences appearing between labels, are nonzero. The standard boundary-line nonvanishing used in the [rank-six alternating calculation](MAASS_ALTERNATING_WALL_PROBE.md) gives regular scalar factors.

Apply the same regular moving point at the \((2m,m)\) wall. If the bottom group contains \(r\) Maass blocks it contains \(m-2r\) trivial blocks. Its total inducing twist, counted with dimension, is
\[
 -2mu/3+2ru+\kappa v,\qquad \kappa\in\tfrac12\mathbb Z.
\]
By trace zero, the top average minus the bottom average is \(-3/(2m)\) times this total. After removing the pure motion \(u\), the mixed exponents are
\(-3(2ru+\kappa v)/(2m)\). They are imaginary and nonzero for \(r>0\), by irrationality. The polynomial in the fixed motion shift can therefore kill all mixed modes and keep the pure constant mode. Repeated mixed exponents only require a single factor, since there is no coherent differentiation. Replacing the real relative character by one has error tending to zero at each fixed cutoff, by the same shrinking-character estimate as in rank six. The admissibility and vanishing of all other walls depend on the wedge heights, hence are unchanged. [Regular height extraction](MAASS_REGULAR_HEIGHT_EXTRACTION.md)

Write
\[
 F(s)=\frac{\Gamma_{\mathbb R}(s-1+it_\phi)
                 \Gamma_{\mathbb R}(s-1-it_\phi)}{\Lambda(s,\phi)},
 \qquad s_0=1+u,\qquad c_{m,k}=m-|k| \quad (|k|<m).
\]
The \(m^2\) cross arguments are \(s_0+w+(i-j)v\). Choosing the Levi torus evaluations nonzero as in the rank-six calculation and dividing out the nonzero within-group, real-shape, and original shuffle scalar gives the unsmoothed Mellin transform
\[
 \frac{1}{w}G_m(w;v),\qquad
 G_m(w;v)=\prod_{|k|<m}F(s_0+w+kv)^{c_{m,k}} .
 \tag{1}
\]
The nonzero normalizing scalar may depend on \(m,u,v\) and the torus test. We make no uniform bound for it. At \(m=2\), the weights are \(1,2,1\). The grouping into consecutive equal types used in the coherent construction has instead the reciprocal power \(F(s_0+w)^{m^2}\), after its own normalization.

For a zero \(\rho\) of multiplicity \(\ell\) and \(0<\Re\rho<1\), set \(w_0=\rho-s_0\). Choose \(V\ne0\) away from the countable resonance set of pairs of zero ordinates on that vertical line whose difference is an integer multiple of \(V\). Then (1) has order \(m\ell\) at the unshifted point. The cluster at \(w_0-kv\) has orders \((m-|k|)\ell\), for a total \(D=m^2\ell\). Thus the coherent wall concentrates the same total order at one point. With a fixed nonzero spacing, the orders at distinct points are never added to the order of a single pole.

## A uniform height formula for the contribution of the whole cluster

Fix \(u,\rho\) and let \(y=\log X\), \(q=m^2\), \(D=q\ell\). At \(\rho\) write
\[
 F(\rho+z)=A z^{-\ell}U(z),\qquad A\ne0,\quad U(0)=1.
\]
On a sufficiently small disk, \(U\) is holomorphic and nonzero. Take \(m\ge2\), \(y\ge C_{\rho,u}qD\), and \(|V|y\le\sqrt{\ell}\). Let \(\mathcal C_m(X;v)\) be the sum of the residues of \(X^wG_m(w;v)/w\) in the disk \(|w-w_0|<D/y\). This disk contains all the specified copies and no other poles. The following applies even to the analytic model limit \(V=0\):
\[
 \mathcal C_m(X;v)=
 \frac{A^q X^{w_0}}{w_0}
      \frac{y^{D-1}}{\Gamma(D)}
      \left[
        \mathbb E \exp\!\left(-iVy\sum_{|k|<m} kT_k\right)
        +O_{\rho,u}\!\left(\frac{qD}{y}\right)
      \right].
 \tag{2}
\]
Here \(T=(T_k)_{|k|<m}\) has the Dirichlet distribution, the probability measure on the simplex \(\sum T_k=1,\ T_k\ge0\) with density proportional to \(\prod T_k^{d_k-1}\), where \(d_k=c_{m,k}\ell\). Its expectation in (2) is real and satisfies
\[
 1-\frac{(m^2-1)(Vy)^2}{12(D+1)}
   \ \le\ \mathbb E \exp\!\left(-iVy\sum kT_k\right)\ \le 1.
 \tag{3}
\]
In particular (2) has a uniform nonzero leading scale when \(C_{\rho,u}\) is sufficiently large. The allowed phase window \(|V|\log X\le\sqrt{\ell}\) introduces no further inverse power of rank.

**Proof.** With \(z=w-w_0\), first replace \(U\) and \(w_0/w\) by one. The remaining inverse Laplace integral is that for
\(\prod_k(z+ikV)^{-d_k}\). Each factor is the Laplace transform of \(t^{d_k-1}e^{-ikVt}/\Gamma(d_k)\) on \(t>0\). The convolution at \(t=y\), scaled by \(t_k=yT_k\), gives \(y^{D-1}/\Gamma(D)\) times the expectation in (2). This Laplace inverse also equals the sum of residues over the model poles, since the rational product decays at infinity and \(y>0\). The symmetry \(d_k=d_{-k}\) makes the expectation real. The simplex moment identities give
\[
 \mathbb E\sum_k kT_k=0,\qquad
 \mathbb E\left(\sum_k kT_k\right)^2
      =\frac{\sum_k d_k k^2}{D(D+1)}
      =\frac{m^2-1}{6(D+1)}.
\]
For the last equality, the weights count pairs \((i,j)\) with \(i-j=k\), and \(\sum_{1\le i,j\le m}(i-j)^2=m^2(m^2-1)/6\). Now use \(\cos x\ge1-x^2/2\).

For the actual residues use the circle \(|z|=r=D/y\). On it \(|kV|/r\le1/(m\sqrt\ell)\le1/2\); also \(r+m|V|\) lies in the disk of the local expansion and \(w_0+z\ne0\). A logarithm of \(U\) has size \(O_\rho(|z|)\) near zero, so the actual unit \((w_0/(w_0+z))\prod U(z+ikV)^{c_{m,k}}\) differs from one by \(O_{\rho,u}(qD/y)\). Uniformly on the circle the model product is bounded by a constant times \(r^{-D}\). Indeed the linear terms in the logarithms of \(1+ikV/z\) cancel, and
\(\sum d_k |kV/r|^2=(m^2-1)(Vy)^2/(6D)\le1/6\).
Thus the error integral before extracting \(A^q X^{w_0}/w_0\) is bounded by a constant times
\[
 \frac{qD}{y}\,r^{1-D}\int_{-\pi}^{\pi}e^{D\cos\theta}\,d\theta
 \ll \frac{qD}{y}\frac{y^{D-1}}{\Gamma(D)} .
\]
The last bound uses a Gaussian upper bound about \(\theta=0\) and Stirling. This proves (2). The formula concerns the normalized contour contribution and leaves the rest of the height response to be estimated.

## A global bound uniform in rank and the remaining gap

For comparison smooth the normalized wall of (1), replacing \(1/w\) by \(\Gamma(w)\), and remove the known archimedean poles by a fixed dilation step \(h>0\). For each \(k\) use both unit-circle roots corresponding to \(u+w+kv\pm it_\phi=0\), counted with multiplicity \(c_{m,k}\), and use one root \(1\) for the pole of \(\Gamma(w)\) at zero. Use monic filter factors, with no divisions by differences of roots. Let \(D_{m,v}(X)\) be the resulting smoothed, filtered observable. For fixed \(\phi,u,h\) and an upper bound for \(m|V|\) there are constants \(c,C>0\) independent of \(m,V\) such that, for all sufficiently large \(X\),
\[
 |D_{m,v}(X)|\ll
 \exp\!\left(-c\,\frac{\log X}{\log\log X}
             +C m^2\log\log\log X\right).
 \tag{4}
\]

To see this put \(T=\log X\). On the axis-truncated strip from \(1/\log T\) to \(-c/\log T\) in the \(w\)-variable, each finite reciprocal factor is bounded by \((\log T)^{O_\phi(1)}\) by the [existing minimum-modulus estimate](MAASS_EXCEPTIONAL_HEIGHT_PACKETS.md). The premise \(m|V|\ll 1\) keeps all shifts of the ordinate within an enlarged rectangle of the same order. Pair each gamma ratio in \(F\) with the dilation factor assigned to its possible pole on \(\Re w=0\). The quotient with that factor multiplied in is bounded uniformly in the strip, including across that pole, by compactness on bounded ordinates and Stirling on its tails. The roots may approach one another, but each paired factor is estimated separately. The smoothing factor \((e^{hw}-1)\Gamma(w)\) is bounded near zero and decays exponentially on vertical tails. The shifted vertical integral therefore costs \(X^{-c/\log T}(\log T)^{Cq}\). The initial exterior tails and the horizontal pieces are exponentially small in \(T\) before the same \((\log T)^{Cq}\) factor, using absolute convergence on the initial exterior tails. This proves (4).

Equations (2) and (4) address different contributions. The first shows how pole orders recombine in a shrinking-spacing regime without cancellation among the shifted copies of one zero. The second uses no zero hypothesis and controls the full filtered observable, but its height exponent does not improve with rank. In particular the factor \(X^{\Re\rho-1}\) in (2) still depends on the zero location alone. To get a new zero restriction one needs an independent power bound for the full response, or sufficiently precise rank-uniform bounds on the rest of the response to turn the local formula into such a restriction. Neither follows from the increase of pole order.


The rank-dependent amplification in the proved range is subpower in
\(X\). In fact \(y\gg qD=q^2\ell\) implies \(D=O_\rho(\sqrt y)\).
Stirling bounds the logarithm of
\(|A|^q y^{D-1}/\Gamma(D)\) by \(O_{\rho,u}(\sqrt y\log y)\).
Thus even on this simultaneous rank-and-height scale the normalized
cluster contribution in (2) has height exponent \(\Re\rho-1+o(1)\).
A rank-uniform analysis beyond this scale would require controlling the
analytic units in (2) by a different argument.
