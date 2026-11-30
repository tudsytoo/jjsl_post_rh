# The Maass Arthur boundary with its Whittaker weights

The [relative height calculation](MAASS_RELATIVE_HEIGHT_SHELLS.md) treated one constant-term summand and the real volume. This note keeps the Levi Whittaker sections, gives the complete parabolic expansion in rank six, and computes the pole order after summing all the shuffles at the \((4,2)\) wall. The mixed shuffles leave the pole of the pure split intact. The calculation extends to the \((2m,m)\) wall in rank \(3m\).

## 1. Exact Mellin transform of a weighted boundary term

Use Haar measures on the rational unipotent quotients of mass one and the generic character of conductor one. Let \(\boldsymbol z\) be the normalized exponents of cuspidal inducing blocks, labeled in their original order. At level one all the representations considered below are spherical. An ordered partition \(\mathscr P=(I_1,\ldots,I_r)\) of the block labels selects a summand of the constant term along \(Q\) with Levi dimensions \(\sum_{i\in I_j}n_i\). List labels increasingly within each \(I_j\), and let \(\sigma\) be the resulting permutation. The corresponding Eisenstein series on the target Levi induces the blocks in this order. Its spherical scalar is
\[
 M_\sigma(\boldsymbol z)=
 \prod_{\substack{i<j\\j\ {\rm precedes}\ i\ {\rm in}\ \sigma}}
 \frac{\Lambda(z_i-z_j,\pi_i\times\widetilde\pi_j)}
      {\Lambda(1+z_i-z_j,\pi_i\times\widetilde\pi_j)} .
\]
The epsilon factors for the even level-one data in this note are one. Cuspidality requires each labeled block to stay whole. The usual Bruhat constant-term expansion then gives each ordered partition once. [Langlands' functional equations and the spherical normalization](https://arxiv.org/abs/2310.06284)

Write \(B(Q)\) for the cumulative Levi dimensions, the breaks between consecutive coarse blocks. Let \(\Delta_k(g)\) be the adelic covolume of the last \(n-k\) rows. On the norm-one group it is \(e^{-\varpi_k(H(g))}\), where \(\varpi_k(H)\) is the sum of the first \(k\) diagonal logarithms. Introduce independent positive cutoffs \(R_k\) for \(k\in B(Q)\). The usual Arthur indicator at this parabolic is the product of the inequalities \(\Delta_k<R_k\), with \(R_k=e^{-\varpi_k(T)}\). Denote by \(C_{\mathscr P}(g;\boldsymbol R,\boldsymbol z)\) the generic Fourier coefficient of the corresponding correction before Arthur's sign. [Casselman, *Truncation exercises*, §3](https://personal.math.ubc.ca/~cass/research/pdf/etruncation.pdf)

In the generic Fourier coefficient only the relative open Bruhat cell survives. In other cells a nontrivial simple-root character is integrated over a subgroup of the radical on which the height weights and the sections are constant. On the open cell the integral factors in stages into the Levi Whittaker coefficient and the relative unipotent integral. In a right half-plane for the Mellin variables \(w_k\), one has the exact identity
\[
 \int_{(0,\infty)^{B(Q)}}
 C_{\mathscr P}(g;\boldsymbol R,\boldsymbol z)
   \prod_{k\in B(Q)} R_k^{-w_k}\frac{dR_k}{R_k}
 =
 \frac{M_\sigma(\boldsymbol z)}{\prod_{k\in B(Q)}w_k}
 \ \mathcal W E_{P^\sigma}
 \left(g;\boldsymbol z^\sigma+\sum_{k\in B(Q)}w_k\varpi_k\right).
 \tag{1}
\]
On the right the fundamental weights act on coordinates of the full \(n\)-dimensional parameter, or equivalently on the corresponding block exponents. In particular, they are constant on each coarse Levi block. The integral of each indicator is \(\Delta_k^{-w_k}/w_k\). Multiplying the section by \(\Delta_k^{-w_k}\) moves its inducing parameter by \(w_k\varpi_k\). It keeps every within-Levi Whittaker function in the integral. The intertwining coefficient \(M_\sigma\) is evaluated at the **original** parameters. It is outside the height integration. After the shift the relative open-cell integral with these Levi coefficients unfolds the full generic Fourier coefficient at the shifted parameters, giving (1). [Open-cell integral in stages, Lemma 6.2](https://hexagonmath.org/pdf/2611.00402v1) · [First generic coefficient, Theorem 4.12](https://www.math.columbia.edu/~goldfeld/EisensteinSeries_FirstCoefficient.pdf)

For convergence one can first order the real parts of the original exponents and then take the real parts of the \(w_k\) large. Within each coarse group the original order is preserved, and the new shifts put the relative integral in its chamber of absolute convergence. Identity (1) then continues meromorphically. For fixed cutoffs the unfolded relative variables lie in compact sets. At a positive diagonal with identity finite component, the prefix wedge bounds control the entries of the row-echelon representatives of the successive row flags. The relative unipotent coordinates are then polynomially bounded. Indeed a prefix \(U=(U_{11},U_{12})\) of upper block unipotent rows has echelon representative \((I,U_{11}^{-1}U_{12})\), whose entries are prefix minors. The original block entries are recovered successively by multiplication by the bounded prefix triangular blocks. At the real place this gives a polynomial norm bound in the cutoffs. At finite places a nonintegral entry forces a positive integer height denominator bounded by a product of the cutoffs and a fixed diagonal factor. The finite integration consequently has polynomial volume growth. Spherical Whittaker functions on the resulting Levi arguments have moderate growth, locally uniformly in regular parameters. At the real place this also follows by dominating the class-one integral by its real-parameter version, then bounding the triangular integration region by the level sets of the exponential potential. At finite places one uses the spherical Schur formula. Thus the unshifted coefficients, and fixed spectral derivatives on compact regular sets, have at most polynomial growth in the cutoffs. The Mellin identity on far-right lines also holds after spectral continuation to such a set, by enlarging the half-planes along a compact continuation path. This justifies the use of the ordinary integral there in the one-wall application below.

For four labeled blocks of sizes \(2,2,1,1\), the signed expansion has the following numbers of terms.

| Groups in the ordered partition | Terms | Arthur sign |
| --- | ---: | ---: |
| 1 | 1 | \(+\) |
| 2 | 14 | \(-\) |
| 3 | 36 | \(+\) |
| 4 | 24 | \(-\) |

Here the term with one group is the original Fourier coefficient. Equivalently, fix \(\sigma\). The cuts between its consecutive labels must contain every descent of \(\sigma\), since labels within a group are increasing. Every such choice of cuts occurs. Formula (1) gives each of the resulting 74 proper terms with its sign. Each Mellin transform uses the active cutoffs of that term.

## 2. Coherent parameters and the exact pole at the \((2m,m)\) wall

Use \(m\) copies of the fixed even level-one Maass form \(\phi\) followed by \(m\) trivial blocks. Give them twists
\[
 s_i=(s-1)/3+\varepsilon a_i,\qquad
 t_j=-2(s-1)/3+\varepsilon b_j .
\]
The \(a_i\) are distinct and sum to zero, as do the \(b_j\). Thus trace zero is preserved, and a pure mixed argument is \(s+\varepsilon(a_i-b_j)\). Write \(d=m(m-1)\). The coherent boundary means the coefficient of \(\varepsilon^d\) after summing the shuffles for the fixed parabolic.

For regular \(s\) near a hypothetical zero \(\rho\), this is also the limit after dividing the summed boundary by \(\varepsilon^d\). The Eisenstein family vanishes when any two exponents in the Maass run coincide, and likewise within the trivial run. To see it first for adjacent equal blocks, the equal-parameter interchange acts by \(-1\), since the completed same-type \(L\)-function has simple poles at zero and one with opposite residues. Moving any equal pair adjacent uses same-type intertwiners that are holomorphic and nonzero near the coherent point. The other factors are regular there for \(s\) off the zeros. The constant-term regularity criterion propagates holomorphy to the Eisenstein family. It follows that the family is divisible by both within-type Vandermondes, whose combined order on this path is \(d\). Taking a constant term and applying the fixed-height Fourier integral preserves this vanishing. In particular, one may extract the coherent coefficient without taking separate quotients of the individual shuffles.

Fix \(Q=(2m,m)\), so there is one height variable \(R\). If the bottom group contains \(r\) Maass blocks, it contains \(m-2r\) trivial blocks; the top group contains \(m-r\) Maass blocks and \(2r\) trivial blocks. There are \(\binom mr\binom m{2r}\) terms with that \(r\). In rank six this is exactly one pure split and two mixed splits. Let
\[
 N_+(r)=(m-r)(m-2r),\qquad
 d_r=r(m-r)+2r(m-2r).
\]
Here \(N_+\) counts the cross-cut pairs oriented Maass to trivial, and \(d_r\) counts the same-type pairs crossing the cut.

Suppose \(L(s,\phi)\) has a zero \(\rho\) of order \(\ell\) in \(1/2<\Re\rho<1\). Choose \(s\ne\rho\) sufficiently close to \(\rho\) and away from zeros. Put \(w_0=\rho-s\). In the Mellin transform (1), the arguments of the completed \(L\)-functions belonging to cross-cut pairs have the following forms at \(\varepsilon=0\).

| Pair across the cut | Argument |
| --- | --- |
| Maass in the top, trivial in the bottom | \(s+w\) |
| Trivial in the top, Maass in the bottom | \(2-s+w\) |
| Same type in both groups | \(1+w\) |

Near \(w=w_0\), the reversed argument \(2-s+w\) lies strictly right of one. Near one, the reciprocals of the same-type completed \(L\)-functions are holomorphic, with their zero at the simple pole. Internal mixed arguments are independent of \(w\), and \(s\) is chosen to avoid their zeros. The unshifted intertwiner is regular at \(\varepsilon=0\); its same-type factors have removable quotients at the origin, while its mixed factors are evaluated away from singularities. These facts exclude any other sources of height poles near \(w_0\) for this wall.

The pure split has \(M_\sigma=1\) and all same-type pairs internal. The reciprocal within-type factors supply exactly the \(d\) powers of \(\varepsilon\). Its coherent Mellin coefficient is
\[
  \frac{C_m}{w}\,
  \frac{W_{\alpha_m(s,w)}(g_\infty)}
       {\Lambda(s+w,\phi)^{m^2}},
  \qquad C_m\ne 0 .
  \tag{2}
\]
Here the finite spherical component is at identity, and \(\alpha_m(s,w)\) is the full archimedean parameter with the relative shift \(w\), including the fixed parameters of both Maass entries in each copy of \(\phi\). For a suitable positive \(g_\infty\), the completed Whittaker value at \(w_0\) is nonzero. For example the equal-rank Stade pairing of that Whittaker function against the zero-parameter one is a nonzero gamma product at sufficiently large real Mellin weight, so the function cannot vanish on the whole positive torus. In place of point evaluation one can integrate on a small compact torus chart where this pairing is nonzero. [Stade's pairing, Theorems 7.1–7.2](https://maths.ucd.ie/~noconnell/pubs/osz.pdf)

For \(r>0\), the internal same-type factors contribute at least \(d-d_r\) powers of \(\varepsilon\). The only possible height poles through \((\varepsilon,w)=(0,w_0)\) come from the \(N_+(r)\) forward mixed factors, each locally the reciprocal of \((w-w_0+\varepsilon c)^\ell\) times a holomorphic factor. To extract the coherent coefficient requires at most \(d_r\) further derivatives. Its pole has order at most \(N_+(r)\ell+d_r\). If \(N_+(r)=0\), the coefficient is holomorphic at \(w_0\). For \(r>0\) the difference from the pure order is
\[
 m^2\ell-N_+(r)\ell-d_r
   =(3mr-2r^2)(\ell-1)+3r^2>0 .
\]
Therefore the full sum at this wall has a pole of order **exactly \(m^2\ell\)** for the chosen observation point. In rank six both mixed terms, after their coherent coefficients are taken, are holomorphic at \(w_0\). This is a pole of the actual weighted boundary, including its real Whittaker functions.

## 3. All other parabolics and the growth consequence

The individual cutoffs give an exact way to isolate the wall inside the algebraic Arthur sum. At a positive diagonal \(g_\infty=a\) and identity at the finite places, let \(p_{n-k}(a)\) be the product of the first \(n-k\) diagonal entries. In the relative open cell for any proper \(Q\), the bottom \(n-k\) rows at a break \(k\) are the first \(n-k\) rows of the upper unipotent times \(a\), up to row order. Their first \(n-k\) columns have determinant of absolute value \(p_{n-k}(a)\) at infinity and one at every finite place. Thus \(\Delta_k\ge p_{n-k}(a)\). If \(R_k\le p_{n-k}(a)\) for every \(k\ne 2m\), every proper parabolic correction except \(Q=(2m,m)\) vanishes identically after the generic Fourier projection. The remaining correction is exactly the shuffle sum of §2. The independent variation of the cutoff \(R_{2m}\) here is an identity for the cutoff expression. As \(R_{2m}\) tends to infinity it need not stay within the regular dominant choices of Arthur's single vector \(T\).

Choose \(s=\rho-\lambda\) with a sufficiently small real \(\lambda>0\), so \(w_0=\lambda\), and let \(C(R)\) denote the coherent cutoff term of the isolated wall before Arthur's sign. If its Mellin transform has top Laurent coefficient \(A\ne0\) at \(\lambda\) and order \(q=m^2\ell\), then
\[
 \limsup_{R\to\infty}
 \frac{|C(R)|}{R^\lambda(\log R)^{q-1}}
 \ \ge\ \frac{|A|}{\Gamma(q)}.
\]
Indeed the height indicator forces \(C(R)=0\) for sufficiently small \(R\). If the limsup is finite, the Mellin integral converges on \(\Re w>\lambda\) and coincides with its meromorphic continuation. Take \(w=\lambda+\epsilon\) and apply the bound defining the limsup to the large-\(R\) integral with \(t=\log R\). The factor is \(\int_0^\infty t^{q-1}e^{-\epsilon t}\,dt=\Gamma(q)\epsilon^{-q}\). Comparing the leading constants proves the inequality. Thus an independent subpolynomial estimate for this weighted boundary on a whole right substrip would exclude zeros lying just to the right of parameters where the estimate holds.

The split and shuffle calculation exposes the maximally amplified obstruction directly in the weighted boundary. The local Whittaker weights and the other shuffles at the same wall do not supply the cancellation. A second estimate must come from signed global shell cancellation, or from a geometric identity that couples different cutoffs and terms before isolating this wall. No such estimate is established here.

The [regular height extraction](MAASS_REGULAR_HEIGHT_EXTRACTION.md) constructs a moving diagonal with strictly regular Arthur cutoffs, then uses a finite difference to recover the pure wall term with a trivial real cross character. Its transformed observable retains the same pole order.
