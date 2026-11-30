# Maass zero restrictions from the adjoint term and displaced packets

Fix an even level-one Hecke–Maass form \(\phi\). The [weighted Rankin–Selberg test](MAASS_WEIGHTED_RANKIN_ZERO_FREE.md) used a degree-four upper bound at the doubled ordinate. The trivial constituent can be estimated separately, improving the zero-free constant. The same displaced rank-six packet also strengthens the unconditional close-pair and multiplicity bounds. These are improvements of the certificates in this repo, without an optimality or literature-priority claim.

## 1. Separating off the trivial constituent

Use \(L_T=\log T\), \(\sigma=1+a/L_T\), and \(k=1-1/\sqrt5\). In the prior notation the Rankin–Selberg factor is
\[
 A(s)=\zeta(s)L(s,\operatorname{sym}^2\phi).
\]
At \(2T\), the unconditional zeta estimate in the [local restriction note](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md) gives \(P_\zeta(\sigma,2T)=o(L_T)\). The symmetric-square factor has three real gamma factors, with shifts \(0,2it_\phi,-2it_\phi\). Its completion satisfies the self-dual functional equation and has the order-one explicit formula. Apply the same paired-zero upper bound as in the weighted Rankin–Selberg test to this factor. The gamma term is \((3/2)k L_T+O_\phi(1)\), the zero terms have the required sign to discard, and any real polar terms at the doubled ordinate are bounded. Thus
\[
 P_A(\sigma,2T)\le \tfrac32 k L_T+o(L_T).
 \tag{1}
\]
The pole of \(A\) at \(1\) still gives \(P_A(\sigma,0)=L_T/a+O_\phi(1)\). This keeps the diagonal term in the weighted Cauchy–Schwarz argument intact. [Symmetric-square lift for a Hecke–Maass form](https://msp.org/ant/2026/20-1/ant-v20-n1-p07-p.pdf) · [Stechkin's paired-zero inequality](https://arxiv.org/pdf/2509.20873)

Let \(p_j\) be the symmetric probability weights at offsets \(x_j\) of the weighted test, and write
\[
 S=\sum_j p_j\frac{a+c}{(a+c)^2+x_j^2},
 \qquad E=\sum_{i,j}p_ip_j\frac{a^2}{a^2+(x_i-x_j)^2}.
\]
When \(a\ge \max|x_j|\), the existence of a zero with
\((1-\beta)L_T\le c\) requires, if its left side is positive,
\[
 a(S-k)\le
  \sqrt{(1+\tfrac32ka\epsilon)g_0(\epsilon)E}+o(1),
 \qquad
 g_0(\epsilon)=\frac{1-(1-\epsilon)/\sqrt{1-\epsilon^2}}{2\epsilon}.
 \tag{2}
\]
Indeed (1) is the only change to the earlier weighted inequality. The other norm is the zeta energy with the same harmonic mean \(g_0\). At one center \(S=(a+c)^{-1},E=1\). At rank six use the alternating weights \(1/4,1/2,1/4\) at \(-d,0,d\).

The following rational choices strictly reverse (2):

| Test | \(a\) | \(\epsilon\) | \(d\) | Excluded \(c\) |
| --- | ---: | ---: | ---: | ---: |
| One center | 0.22836 | 0.50862 | 0 | 0.054817 |
| Alternating rank six | 0.21382 | 0.52361 | 0.08219 | 0.056401 |

In the two rows use \(k<0.552786405\) and the rational upper bounds \(0.860991112382\), \(0.851958078723\) for \(\sqrt{1-\epsilon^2}\). The latter bound \(g_0\) from above. In each case the lower bound on the left side is positive and its square exceeds the right-side square without \(o(1)\) by more than \(10^{-6}\). Thus \(0.056401\) is an unconditional zero-free constant for all sufficiently large \(|\gamma|\), in the scale \((1-\beta)\log|\gamma|\).

## 2. Close-pair and simplicity restrictions

Here the unweighted rank-six packet gives the following at sufficiently large \(T\). There are no two entries of the zero multiset satisfying all three conditions
\[
 T\le \gamma_1,\gamma_2\le2T,\qquad
 (1-\beta_i)L_T\le c,\qquad
 |\gamma_1-\gamma_2|L_T\le g
\]
for any row of this table. Multiplicity is included, so \(g=0\) excludes repeated zeros.

| \(c\) | Excluded scaled gap \(g\) | \(a\) | Offset \(d\) |
| ---: | ---: | ---: | ---: |
| 0.40 | 1.10 | 1.003 | 0.448 |
| 0.50 | 0.83 | 0.887 | 0.468 |
| 0.55 | 0.64 | 0.818 | 0.495 |
| 0.59 | 0.40 | 0.778 | 0.493 |
| 0.60 | 0.31 | 0.772 | 0.484 |
| 0.61 | 0.19 | 0.767 | 0.475 |
| 0.615 | 0.07 | 0.765 | 0.471 |
| 0.6158 | 0 | 0.764 | 0.470 |

Here is the proof. Center the three shifted probes at the midpoint of the two ordinates, and put \(z=|\gamma_1-\gamma_2|L_T/2\), \(B=a+c\). Apply the unweighted inequality retaining both zeros. When \(a\ge d+g/2\), each retained real-part kernel decreases with its real displacement, so it can be bounded below by using \(B\). The pair contributes \(2\sum_j p_j f_B(x_j+z)\), where \(f_B(x)=B/(B^2+x^2)\) and the weights are symmetric. For each symmetric offset pair,
\[
 \frac{f_B(d+z)+f_B(d-z)}2
 =\frac{B(B^2+d^2+z^2)}
         {(B^2+d^2+z^2)^2-4d^2z^2}.
\]
Differentiating in \(z^2\) shows this is nonincreasing when \(3d^2\le B^2\), since the numerator of the derivative, apart from \(B\), is \(4d^2(B^2+d^2)-(B^2+d^2+z^2)^2\). The zero-offset term is also nonincreasing. Thus the necessary inequality at the pair is
\[
 a\left(2\sum_j p_j\frac{B}{B^2+(x_j+g/2)^2}-k\right)
 \le\sqrt{E/2}+o(1),
\]
whenever its left side is positive. All rows satisfy \(a\ge d+g/2\) and \(3d^2\le B^2\). Replace \(k\) by \(0.552786405\) on the left, and square the positive rational value. Each row has squared margin greater than \(4\cdot10^{-5}\). This proves the table. [Unconditional zeta covariance and the previous midpoint test](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md)

## 3. Quantitative deflation at every zero in a wider strip

These restrictions give a local residue estimate even where a global one-pole dyadic rectangle is unavailable. Suppose \(\rho=\beta+iT\) is a zero with \((1-\beta)L_T\le0.60\), with \(T\) sufficiently large. Then
\[
    L_T(\log T)^{-C_\phi}\ll_\phi |L'(\rho,\phi)|
                      \ll_\phi L_T(\log T)^{C_\phi}.
 \tag{3}
\]
To show this, consider the scaled rectangle
\[
      -0.61 < ( \Re s-1)L_T < 5,\qquad
                    |\Im s-T| L_T<0.09 .
\]
For large \(T\) it contains at most one zero, including multiplicity: use the \(c=0.61,g=0.19\) row at the nearby dyadic base \(3T/4\). The entire ordinate interval is in that dyadic band, and using \(\log(3T/4)\) in the displacement and gap makes both smaller. Deflate the simple zero by setting
\(H(s)=L(s,\phi)/(L_T(s-\rho))\), continued through \(\rho\). This is holomorphic and nonvanishing in the rectangle. The usual logarithmic-width convexity estimate and Cauchy's derivative estimate there give \(|H|\le(\log T)^{C_\phi}\). To see the bound uniformly through \(\rho\), use the derivative estimate on a slightly larger fixed scaled neighborhood and integrate along the segment from \(\rho\) to \(s\). The required convexity estimate holds throughout that larger neighborhood independently of any zero hypothesis. [Logarithmic-width convexity argument](MAASS_ZERO_PACKET_RESTRICTIONS.md)

At \(s=1+4/L_T+iT\), the Euler-product logarithm of \(L(s,\phi)\) is \(O_\phi(\log\log T)\) by Cauchy–Schwarz with \(\zeta\) and \(A\). The deflation factor has comparable size to one, so \(\log|H|\) has the same bound at this point. In the scaled rectangle the positive harmonic function \(C_\phi'\log\log T-\log|H|\), with \(C_\phi'\) chosen large, is \(O_\phi(\log\log T)\) at that point. Harnack's inequality along a fixed compact segment joining it to the possible zero locations proves the lower bound at \(\rho\), since \(H(\rho)=L'(\rho,\phi)/L_T\). The upper bound was already obtained by Cauchy's estimate. This proves (3).

For the coherent height multiplier \(L(s,\phi)^{-m^2}\), the leading finite-place coefficient at these simple zeros is \(L'(\rho,\phi)^{-m^2}\). Estimate (3) controls its size through powers of logarithms relative to \(L_T^{-m^2}\). It also shows why the close-pair restrictions help the local ladder calculation. The new bounds still work at the \(1/\log T\) scale. They do not give a fixed-power ceiling for the signed prime ramp.
