# Zero exclusion from the alternating ladder's prime-power weights

The [unconditional local zero restrictions](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md) used a cosine centered at the ordinate of a putative zero. The [alternating rank \(3m\) wall](MAASS_MULTIPLICITY_ACROSS_RANKS.md) supplies a different test directly: its finite factors prescribe a triangular average of nearby cosines. Using that average in the positive prime-power inequality improves the fixed-form zero-free constant obtained in the repo.

## Zero-free regions from the rank-six and large-rank packets

Let \(\phi\) be a fixed even level-one Hecke–Maass form as in Paper A. For every sufficiently large \(|\gamma|\), the completed standard \(L\)-function has no zero \(\beta+i\gamma\) satisfying
\[
                 (1-\beta)\log|\gamma|\le 0.046501 .
 \tag{1}
\]
This follows from the alternating rank-six packet itself. The same method with the triangular packets of every sufficiently large rank gives the constant \(0.046496\), with constants in the limiting prime-power inequalities uniform in those ranks. The previous one-center constant was \(0.0457933669\ldots\). The improvement stays on the \(1/\log|\gamma|\) scale. These are comparisons within this repo; there is no priority or optimality claim.

### The weights supplied by the ladder

Write \(T=|\gamma|\), \(L_T=\log T\), and use \(\gamma>0\) by conjugation. Set \(\sigma=1+a/L_T\) for fixed \(a>0\), and use the notation \(P_F\), \(\sigma_1\), and \(k_0=1-1/\sqrt5\) of the [positive height packet](MAASS_ZERO_PACKET_RESTRICTIONS.md). For scaled offsets \(x_j\in[-a,a]\) and normalized weights \(p_j\ge0\), write \(t_j=\gamma+x_j/L_T\). The alternating ladder has precisely
\[
 p_j=\frac{m-|j|}{m^2},\qquad |j|<m,\qquad
 x_j=j\eta .
 \tag{2}
\]
Indeed the finite part of its Mellin multiplier at spacing \(v=i\eta/L_T\), with the central argument denoted by \(z\), is
\(\prod_{|j|<m} L(z+jv,\phi)^{-(m-|j|)}\).
Taking its logarithmic derivative and applying the Stechkin subtraction at \(\sigma,\sigma_1\) gives \(m^2\sum_j p_jP_L(\sigma,t_j)\). At prime powers the corresponding cosine weight is the real part of the central character times
\[
 \sum_jp_j e^{ij\eta\log(p^n)/L_T}
  =\frac{1}{m^2}\left|\sum_{b=1}^m e^{ib\eta\log(p^n)/L_T}\right|^2.
\]
This is the triangular weight of the alternating shell Euler factors. The restriction below uses their finite-place logarithmic derivatives; it does not require a rank-uniform error in the real moving-point extraction.

### The exclusion inequality

Suppose a zero has \(0\le (1-\beta)L_T\le c\). Since
\(\frac{x}{x^2+x_j^2}\) decreases for \(x\ge a\ge |x_j|\), the paired explicit-formula estimate, retaining this one Maass zero, gives
\[
 \sum_jp_j \frac{P_L(\sigma,t_j)}{L_T}
   \le k_0-\sum_jp_j\frac{a+c}{(a+c)^2+x_j^2}+o(1).
\]
This is the same Stechkin estimate as in the one-center test, applied at the displaced center \(t_j\) rather than at the zero ordinate. The error is uniform over the bounded interval of scaled offsets. Now apply the cosine Gram inequality to the same probability weights. By the unconditional zeta estimate in the [local restriction note](MAASS_UNCONDITIONAL_LOCAL_ZERO_RESTRICTIONS.md), the normalized \(t_i-t_j\) entries retain only the Cauchy kernel from the zeta pole, and the \(t_i+t_j\) entries are \(o(1)\). Also \(P_A(\sigma,0)=L_T/a+O_\phi(1)\) for the self-pair \(A=L(\cdot,\phi\times\widetilde\phi)\). Thus a necessary inequality for the zero, whenever the left side is positive, is
\[
 a\sum_j p_j\frac{a+c}{(a+c)^2+x_j^2}-k_0a
 \ \le\
 \left(\frac12\sum_{i,j}p_ip_j
        \frac{a^2}{a^2+(x_i-x_j)^2}\right)^{1/2}+o(1).
 \tag{3}
\]
The errors are uniform in the number of offsets since the total mass is one. A strict reversal of (3) proves a zero-free constant. The displacement trades a reduction in the right-hand covariance against a reduction in the pole term on the left. [Stechkin's paired-zero positivity, Lemma 3.1](https://arxiv.org/pdf/2509.20873)

### Exact certificates

At rank six take \(a=0.23151\), \(\eta=0.06788\), and \(c=0.046501\). The three offsets are \((-\eta,0,\eta)\) and the weights are \((1/4,1/2,1/4)\). One can replace \(k_0\) by the rational upper bound \(k_*=0.552786405\). The left side is positive; its square multiplied by two exceeds the energy on the right before the factor \(1/2\) by more than \(4\cdot10^{-6}\). This proves (1).

For the large-rank certificate take \(a=0.23147\), \(c=0.046496\), and \(\eta=\Delta/m\) with \(\Delta=0.1187<a\). The scaled index \(j/m\) converges in law under (2) to the difference of two independent uniform variables on \([0,1]\). Its density on \([-1,1]\) is \(1-|x|\). Let \(Z\) have this law and let \(Z'\) be independent with the same law. Writing \(B=a+c\), the limiting signal and energy are
\[
 S=B^{-1}\mathbb E\frac1{1+(\Delta/B)^2 Z^2},
 \qquad
 E=\mathbb E\frac1{1+(\Delta/a)^2 (Z-Z')^2}.
\]
For integer \(n\ge0\) the moments are
\[
 \mathbb E Z^{2n}=\frac{2}{(2n+1)(2n+2)},\qquad
 \mathbb E (Z-Z')^{2n}
   = \frac{2(2^{2n+4}-4)}{(2n+1)(2n+2)(2n+3)(2n+4)}.
\]
The second identity follows by integrating the density on \([0,2]\), namely \(((2-x)^3-4(1-x)_+^3)/6\), and doubling it. For \(0\le z\le H\) the sum of the first 36 terms of
\[
 (1+z)^{-1}=(1+H)^{-1}
              \sum_{n\ge0}\big((H-z)/(1+H)\big)^n
\]
is a lower bound and its error is at most \((H/(1+H))^{36}\). Use \(H=(\Delta/B)^2\) in \(S\) and \(H=4(\Delta/a)^2\) in \(E\). Taking the lower bound for \(S\) and the upper bound for \(E\), \(aS-k_*a>0\) and \(2(aS-k_*a)^2-E>5\cdot10^{-6}\) by rational arithmetic. The integrands are continuous on the compact offset sets, so the discrete packet has a strict margin for every sufficiently large \(m\). The uniform error in (3) then gives the asserted large-rank version.

The high-rank limit here gives an explicit triangular averaging kernel in the exclusion proof. It does not force the zero-free constant to increase with rank. In particular the rank-six certificate slightly exceeds the large-rank certificate reported here. This result gives a concrete role to the alternating ladder coefficients in the zero bound. A fixed-width restriction would require a further estimate beyond these finite-place covariances and the \(1/\log T\) scaling.
