# Extracting the pure Maass height sum with regular Arthur cutoffs

The [weighted boundary calculation](MAASS_WHITTAKER_BOUNDARY_MELLIN.md) found an uncanceled pole at an isolated \((2m,m)\) wall when its cutoff was varied independently. This note constructs a moving diagonal and a regular dominant truncation vector that isolate the same wall. A finite difference in the motion parameter removes the mixed shuffles. The surviving observable retains the finite generic character and has a trivial real character on the relative unipotent. Its real Mellin factor can be evaluated with the Levi Whittaker sections still present.

## 1. An admissible path for the cutoff expression

Fix \(n=3m\), a positive diagonal \(a_0\) of determinant one and a relative cutoff \(X>0\). Use the real point
\[
 a(t)=\operatorname{diag}(e^{-t/m} I_m,e^{t/(2m)} I_{2m})a_0
\]
and identity at the finite places. Write \(p_j(a)\) for the product of the first \(j\) diagonal entries. Thus \(p_m(a(t))=e^{-t}p_m(a_0)\), whereas for \(j\ne m\) and \(1\le j<n\),
\[
 -\log p_j(a(t))\le (1-1/(2m))t+O_{a_0}(1).
\]
Let \(\eta_m=1/(2mn^2)\) and \(T_0(t)=\eta_m t\,\rho_{B_n}^{\vee}\). Choose
\[
 T(t,X)=T_0(t)+
 \big(t-\log(Xp_m(a_0))-\varpi_{2m}(T_0(t))\big)(e_1-e_n).
\]
For fixed \(X\) and large \(t\), the coefficient of \(e_1-e_n\) is positive and every simple gap of \(T(t,X)\) is at least \(\eta_m t\). The direction is therefore bounded away from the chamber walls for fixed rank. The active cutoff satisfies \(e^{-\varpi_{2m}(T)}=X p_m(a(t))\). At every other break \(k\ne 2m\), the \(\eta_m t\) term changes \(\varpi_k(T)\) relative to \(\varpi_{2m}(T)\) by at most \(t/(16m)\), using \(\max_k\varpi_k(\rho_{B_n}^{\vee})\le n^2/8\). Thus \(e^{-\varpi_k(T)}\le p_{n-k}(a(t))\) once \(t\) is sufficiently large. The prefix wedge bound in the generic open cell therefore annihilates all the other proper parabolic terms. This uses ordinary regular dominant truncations at moving observation points. The exact threshold on \(t\) may depend on \(X\). [Arthur's cutoff and the prefix wedge calculation](MAASS_WHITTAKER_BOUNDARY_MELLIN.md)

## 2. The pure term as a finite difference of regular boundary values

Fix a regular test parameter \(s\) with \(1/2<\Re s<1\), taking \(\Im s\ne0\). Use the coherent deformation and notation of the weighted boundary calculation. Thus \(d=m(m-1)\) and the coherent coefficient means the coefficient of \(\varepsilon^d\). Let \(C^{\rm coh}(a;T)\) denote the proper boundary sum with the signs of \(\mathcal W E-\mathcal W\Lambda^T E\), so that on the path above it is the \((2m,m)\) contribution with positive sign. Put
\[
 F_X(t)=e^{3mt/2-(s-1)t}\, C^{\rm coh}(a(t);T(t,X)).
\]

For a \(Q\)-shuffle with \(r\) Maass blocks in the bottom group, write \(\bar z_A,\bar z_B\) for the dimension-weighted averages of the top and bottom exponents. At \(\varepsilon=0\),
\[
 \bar z_A-\bar z_B=(1-3r/m)(s-1).
\]
The real substitution \(X_\infty=e^{-3t/(2m)}Y\) in the relative unipotent integral freezes the height \(\Delta_{\infty}(Y)/p_m(a_0)\) in the \(a_0\) chart. The relative cutoff is now exactly \(D\Delta_\infty(Y)/p_m(a_0)<X\), with \(D\) the finite-place height. The real Jacobian is \(e^{-3mt}\), and the parabolic half-modulus contributes \(e^{3mt/2}\). The normalized inducing twists contribute \(e^{(\bar z_A-\bar z_B)t}\). The only other dependence on \(t\) before extracting the coherent coefficient is the cross character
\[
 \exp\!\big(-2\pi i e^{-3t/(2m)}Y_{m,1}\big).
\]
In particular every real argument of the Levi Whittaker functions after this substitution is in a fixed compact set for each \(X\). The finite relative Whittaker sections, characters and matrix heights are unchanged.

Let \(J=2m\). Expand the cross character through degree \(J\) in \(e^{-3t/(2m)}\). Its remainder after integration and finitely many spectral derivatives has size \(O_{X,s}(e^{-3(J+1)t/(2m)})\) before the central weights and a polynomial in \(t\). Indeed, \(D\le X\), the real integrals are on bounded matrix sets, and the finite integrals involve only finitely many compact shells for fixed \(X\). For the \(r\)-th class the within-Levi factors vanish to order at least \(d-d_r\), with \(d_r=r(m-r)+2r(m-2r)\). Extracting the \(\varepsilon^d\) coefficient therefore puts a polynomial in \(t\) of degree at most \(d_r\) on each mode. We obtain
\[
 F_X(t)=\sum_{r=0}^{\lfloor m/2\rfloor}\sum_{j=0}^{J}
     e^{\mu_{r,j}t}Q_{r,j,X}(t)+o_{X,s}(1),\qquad
 \mu_{r,j}=-(3r/m)(s-1)-3j/(2m),
 \quad \deg Q_{r,j,X}\le d_r .
 \tag{1}
\]
The remainder tends to zero because \(\Re\mu_{r,0}\le \tfrac32(1-\Re s)\) and \(3(J+1)/(2m)>3\). The polynomial \(Q_{0,0,X}\) is a constant \(B_m(X;s,a_0)\). It is the pure \((2m,m)\) coefficient with real cross character replaced by one in the \(a_0\) chart. Its Levi Whittaker sections and its finite characters are unchanged.

All \(\mu_{r,j}\) other than \(\mu_{0,0}\) are nonzero. Pick \(\delta>0\) so \(e^{\delta\mu_{r,j}}\ne1\) for these finitely many modes. For \(\mathcal S_\delta F(t)=F(t+\delta)\) define
\[
 P(Z)=\prod_{(r,j)\ne(0,0)}
      \left(\frac{Z-e^{\delta\mu_{r,j}}}
                  {1-e^{\delta\mu_{r,j}}}\right)^{d_r+1}.
\]
The elementary difference identity kills every exponential polynomial in (1) except the constant mode. Since \(P(1)=1\), it follows that
\[
 \boxed{\displaystyle
     B_m(X;s,a_0)=\lim_{t\to\infty}P(\mathcal S_\delta)F_X(t).}
 \tag{2}
\]
Each argument \(t+j\delta\) in this finite difference uses its own regular vector \(T(t+j\delta,X)\) with the same relative height \(X\). For rank six one can also use only degrees \(0\) in the cross character and a single mixed exponential factor with multiplicity two. The remainder from the linear estimate already tends to zero there, since the cross character has frequency \(e^{-3t/4}\) and the normalized mixed mode grows like \(e^{3(1-\Re s)t/2}\).

The extraction is also effective in \(X\). For fixed \(m,s,a_0\) the error in (1) is bounded by \(X^{A}(1+t)^d e^{-\eta t}\) for some \(A,\eta>0\) and \(X\ge2\). The exponent \(A\) includes the polynomial absolute growth of the finite-place shell integrals, the real Levi Whittaker weights and their fixed-order parameter derivatives, and the extra real monomial from the Taylor remainder. All these functions are integrated over the polynomially bounded height domains of the weighted boundary calculation. The positive \(\eta\) is the gap between the largest real central exponent and the exponent of the character remainder. For \(t_X=C\log(2+X)\), a sufficiently large fixed \(C=C(m,s,a_0,N)\) both deactivates every other cutoff and gives
\[
  P(\mathcal S_\delta)F_X(t_X)=B_m(X;s,a_0)+O(X^{-N}).
\]
The same threshold applies to all finitely many shifts in \(P\). Thus (2) can be tested with a logarithmically growing sequence of motions and regular truncations, with any prescribed power accuracy.

## 3. Mellin multiplier of the extracted observable

For far-right \(\Re w\), transform \(B_m(X;s,a_0)\) against \(X^{-w}dX/X\). As in the weighted calculation, this introduces the relative shift \(w\varpi_{2m}\). At finite places the open-cell integral with the genuine generic character gives \(L(s+w,\phi)^{-m^2}\). At infinity the trivial relative character gives the ordinary parabolic intertwining integral. In the spherical model its matrix coefficient is the Gindikin–Karpelevich product, or equivalently the product of the rank-one real integrals
\[
  \int_{\mathbb R}(1+y^2)^{-(1+z)/2}\,dy
  =\frac{\Gamma_{\mathbb R}(z)}{\Gamma_{\mathbb R}(1+z)} .
\]
The real-place representation has two fixed even parameters \(\pm it_\phi\) on each Maass block and a zero parameter on each trivial block. The real cross factors are
\[
 \left(
  \prod_{\tau=\pm it_\phi}
    \frac{\Gamma_{\mathbb R}(s+w-1+\tau)}
         {\Gamma_{\mathbb R}(s+w+\tau)}
 \right)^{m^2}.
\]
This intertwiner swaps the two coarse Levi blocks. Applying the two Levi Whittaker functionals yields their evaluations on the reversed diagonal; the within-group parameters are unchanged by \(w\). The center contribution from the shift at \(a_0\) is \(p_m(a_0)^{-w}\), which cancels the \(p_m(a_0)^w\) from the relative height normalization. The coherent within-group scalar contributes a nonzero constant from the two Vandermonde factors. Consequently the Mellin transform is
\[
 \frac{C(s,a_0)}{w}\,
 \frac{\big(\Gamma_{\mathbb R}(s+w-1+it_\phi)
            \Gamma_{\mathbb R}(s+w-1-it_\phi)\big)^{m^2}}
      {\Lambda(s+w,\phi)^{m^2}},
 \tag{3}
\]
where \(a_0\) can be chosen so \(C(s,a_0)\ne0\). The needed real Levi Whittaker functions are individually nonzero, for instance by their equal-rank positive Stade pairings, and the diagonal shapes in \(a_0\) can be chosen independently. The integral identity is established first in the convergent chamber. Compact height cuts give polynomial growth in \(X\) on compact regular spectral sets, so the far-right Mellin identity continues there as in the weighted calculation. [Spherical intertwining and Jacquet integrals in stages](https://pure.mpg.de/rest/items/item_2243034_1/component/file_2243033/content)

If a zero \(\rho\) of order \(\ell\) has \(\Re\rho>\Re s>1/2\), expression (3) has a pole of order \(m^2\ell\) at \(w=\rho-s\). Both numerator gamma arguments are regular and nonzero there because \(-1/2<\Re(\rho-1)<0\). Formula (2) therefore gives a regular-truncation observable with the full height pole, including the effect of real weights and proper boundary shuffles. The limsup argument for the weighted wall applies at a complex \(w_0\) by approaching along \(w=w_0+\epsilon\) and taking absolute values; the growth benchmark is \(X^{\Re w_0}(\log X)^{m^2\ell-1}\).

The finite difference recovers the signed height sum from genuine regular boundary data. It also separates the remaining estimate from a possible cancellation among the mixed shuffles. The missing bound is a subpolynomial estimate in \(X\) for this filtered observable, uniformly enough in the moving-point limit of (2). Fixed-\(t\) regularity and the existence of that limit alone give no such bound.
