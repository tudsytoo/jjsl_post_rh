# An alternating rank-six probe on the regular Arthur wall

The outer band in [Paper A](https://github.com/tudsytoo/jjsl_post_rh/blob/codex/paper-a-generic-probes/papers/PaperA_Pure_Math/generic_fourier_transition.tex) has a full rank-six response for \(1<b_1<3/2\), where rank three is rapidly decreasing. The regular height extraction and this probe behave differently on that band. Here we calculate the obstruction and construct an alternating wall observable that retains a frequency in \(1/2<b_1<1\) and a Maass pole.

## The first root in the pure wall term

For \((4,2)\), the relative open cell places the bottom two inducing dimensions in the first two physical positions at the real observation point. On the pure split those dimensions are the two trivial blocks. The first physical simple root is internal to their \(\mathrm{GL}_2\). The relative root is the second physical simple root. The moving-diagonal limit in the [regular extraction](MAASS_REGULAR_HEIGHT_EXTRACTION.md) makes the real relative character trivial. It preserves the ratio of the first two diagonal entries, and thus preserves the first-root character in the trivial-block Levi Whittaker function.

In the coherent family the trivial-block difference is zero after the leading Vandermonde coefficient is taken. The rank-one spherical profile is proportional to \(K_0(2\pi y_1)\), apart from its torus powers and scalar. It is exponentially small for \(2\pi y_1=Rb_1\) on a positive compact band. The large-\(R\) rank-six Whittaker signal therefore cannot be read off from this extracted coherent term on the same band.

The alternating block spacing \(\Im v=2R\) changes the Levi factor to \(K_{iR}(Rb_1)\). Its normalized turning point is \(b_1=1\). In particular, for a compact band \(b_1>1\), even this factor remains exponentially small after multiplying by \(e^{\pi R/2}\). To see this, shift the contour in
\[
  K_{iR}(Rb)=\tfrac12\int_{\mathbb R} e^{-Rb\cosh x+iRx}\,dx
\]
to \(\Im x=\theta\in(0,\pi/2)\), giving
\(|K_{iR}(Rb)|\le e^{-R\theta}K_0(Rb\cos\theta)\).
Take \(\theta\) sufficiently near \(\pi/2\) that
\(\theta+b\cos\theta>\pi/2\) uniformly on the band.

For a compact interval \(I\subset(1/2,1)\) with nonempty interior, the complementary rank-one calculation gives
\[
 \int_I e^{\pi R}|K_{iR}(Rb)|^2\,db\asymp_I R^{-1}
 \qquad (R\to\infty).
\]
Indeed its elementary Fourier representation is
\[
 \int_{\mathbb R}(1+x^2)^{-(1+2iR)/2}e^{-iRb x}\,dx
   =\frac{2\sqrt\pi}{\Gamma(1/2+iR)}
             (Rb/2)^{iR}K_{iR}(Rb).
\]
The phase \(-\log(1+x^2)-bx\) has two separated nondegenerate critical points on \(I\), as follows from \(-2x/(1+x^2)=b\). On the tails the phase derivative is bounded away from zero, and integration by parts leaves integrable derivatives of the amplitude. The compact stationary-phase terms each have size \(R^{-1/2}\). Their cross term gains a power on averaging in \(b\), since the critical value derivatives are minus the two distinct roots. Stirling gives the claimed normalization. This is the surviving band for the Levi factor. It lies above the rank-three first-edge threshold \(1/2\) of Paper A. The statement is about the rank-one factor of the wall, and does not assert an estimate for the full weighted wall.

## A pure split with two central cross factors and two ordinate shifts

Use the inducing order \((A_1,B_1,A_2,B_2)=(\phi,\mathbf1,\phi,\mathbf1)\) with trace-zero twists
\[
 a_1=u/3+v/2,\quad a_2=u/3-v/2,\qquad
 b_1=-2u/3+v/2,\quad b_2=-2u/3-v/2 ,
\]
where \(u=i\tau\), \(v=iV\), and \(\tau,V\) are real. Here the \(b_j\) are inducing twists, distinct from the scaled Fourier coordinate of the previous section. Choose \(u,v,u\pm v\) nonzero and \(v\ne\pm2u\). These choices keep the original within-type denominators away from their pole at one and make the three motion exponents distinct. Standard and Rankin–Selberg nonvanishing on the line one, and the functional equations on the line zero, give regular nonzero original scalar factors. In particular the pure shuffle \((A_1,A_2)\mid(B_1,B_2)\) has only the inversion of \(B_1,A_2\), with scalar \(\Lambda(v-u,\phi)/\Lambda(1+v-u,\phi)\). No coherent derivative is taken. [Rankin–Selberg nonvanishing on the boundary line](https://annals.math.princeton.edu/wp-content/uploads/annals-v180-n2-p06.pdf)

Run the unchanged moving point and regular cutoffs of the [regular extraction](MAASS_REGULAR_HEIGHT_EXTRACTION.md) with \(m=2\), using motion parameter \(t\). The cutoff inequality killing other parabolics is independent of the inducing data. The three bottom groups are the two trivial blocks, \(A_1\), and \(A_2\). Since the total weighted inducing trace is zero, the difference of the top and bottom averages is \(u\) in the pure split, and \(-3a_i/2\) in the split with bottom \(A_i\). After dividing out the pure motion, the two mixed frequencies are
\[
 \mu_1=-3u/2-3v/4,\qquad \mu_2=-3u/2+3v/4.
\]
Both are imaginary and nonzero. For a step \(\delta>0\) avoiding \(e^{\delta\mu_j}=1\), the normalized finite difference with polynomial
\[
 P(Z)=\prod_{j=1}^2\frac{Z-e^{\delta\mu_j}}{1-e^{\delta\mu_j}}
\]
removes both mixed modes. It leaves the pure split with trivial real relative character. For fixed \(X\), the error tends to zero by the estimate \(|e^{-2\pi i e^{-3t/4}Y_{2,1}}-1|\le 2\pi e^{-3t/4}|Y_{2,1}|\) in the frozen height integral. The polynomial bounds in \(X\) of the regular extraction allow \(t=C\log(2+X)\) for any prescribed power accuracy, with \(C\) depending on the fixed parameters and chart.

Take the adelic generic character of conductor one and realize the real frequency by the first torus gap \(2\pi y_1=Rb\) on the base patch, with \(R=|V|/2\) and \(b\in I\). The finite observation component remains the identity. This uses a real torus translation, so no new finite prime factor is needed. The motion multiplies the first two diagonal entries by the same scalar and preserves their gap. For this fixed apparatus write \(B_{u,v}(X)\) for the extracted pure term, optionally averaged against a smooth compact torus test. Choose the other Levi gaps so that the \(\mathrm{GL}_4\) Whittaker coefficient is nonzero somewhere. The two Levi shapes can be chosen independently: the \(\mathrm{GL}_4\) completed Whittaker function is nonzero by its Stade pairing, and the \(\mathrm{GL}_2\) function is nonzero in the band above. A compact torus pairing supported near such a point can ensure a nonzero constant.

The four mixed differences across the pure split are \(u,u,u+v,u-v\). Applying the finite generic Jacquet and real trivial-character factors in stages, exactly as in the regular extraction, yields
\[
 \int_0^\infty B_{u,v}(X)X^{-w}\,\frac{dX}{X}
   =\frac{C_{u,v}}{w}
     \prod_{\nu\in\{0,0,v,-v\}}
      \frac{
       \Gamma_{\mathbb R}(u+w+\nu+it_\phi)
       \Gamma_{\mathbb R}(u+w+\nu-it_\phi)}
       {\Lambda(1+u+w+\nu,\phi)},
 \qquad C_{u,v}\ne0 .
 \tag{1}
\]
The multiset in the product includes both zeros. Within-Levi factors, the unshifted inversion, and the real Levi evaluations are in \(C_{u,v}\). The relative Mellin shift is central on each coarse group, so it changes none of their shapes or internal parameters. Its center power on the reversed diagonal cancels the relative height normalization \(p_2(a_0)^w\). The finite factors are \(1/L(1+u+w+\nu,\phi)\) by the first-coefficient calculation; the real factors are the two spherical intertwining gamma ratios per cross pair. This proves (1) on a far-right line and gives its continuation. [Weighted boundary unfolding](MAASS_WHITTAKER_BOUNDARY_MELLIN.md) · [First coefficient of Langlands Eisenstein series](https://arxiv.org/abs/2303.05442)

At \(w=\rho-1-u\), for a Maass zero with \(1/2\le\Re\rho<1\) and multiplicity \(\ell\), the two unshifted factors give a pole of order \(2\ell\). The gamma numerators are holomorphic and nonzero there, since their arguments have real part \(\Re\rho-1\in[-1/2,0)\). The shifted denominators can increase this order. They cannot cancel it. For a specified zero the order is exactly \(2\ell\) upon choosing \(V\) away from the countable set of differences to other zero ordinates. Thus this version retains a pole and a first-root signal on a band beyond the rank-three cutoff, with different inducing data and a different band from the original rank-six theorem.

## What estimate would give a restriction

Smooth \(B_{u,v}(X)\) by dilation against \(e^{-y}dy\) as in the [exceptional height note](MAASS_EXCEPTIONAL_HEIGHT_PACKETS.md). This replaces \(1/w\) by \(\Gamma(w)\) in (1). Apply a polynomial in a fixed height dilation to remove \(w=0\) and all possible archimedean poles with \(\Re w=0\), including repetitions. Its roots have modulus one and therefore preserve the zero poles with \(\Re w<0\). Denote the filtered result by \(D_{u,v}(X)\).

The same Mellin argument as for the coherent observable gives
\[
 \limsup_{X\to\infty}
 \frac{\log \int_X^{2X}|D_{u,v}(Y)|^2\,dY/Y}{\log X}
       = 2(\Theta_\phi-1).
\]
Indeed the ordinate shifts leave all pole real parts unchanged. For the upper bound, move the inverse Mellin line to any \(\Re w>\Theta_\phi-1\), using the polynomial reciprocal bounds for the three fixed translates and the exponential vertical decay of \(\Gamma(w)\). For the lower bound a stronger dyadic power estimate would extend the Mellin integral normally past a genuine zero pole, by dyadic Cauchy–Schwarz. The small-height integral is entire by the exponential smoothing and the vanishing of the unsmoothed wall for \(X<1\).

Consequently an independent \(O_\varepsilon(X^{-2d+\varepsilon})\) bound for this dyadic mean square would exclude zeros with \(\Re\rho>1-d\). The rank-one bound above controls a factor in the pole coefficient. It does not estimate the signed geometric height sum. The unresolved estimate is power cancellation in that sum for a fixed choice of \(u,v\) and base patch. The alternating calculation explains which frequency can survive regular truncation and supplies a corresponding exact pole criterion, while the unmodified outer-band probe does not survive the real Levi projection.


There is an unconditional global bound for this fixed probe. For some
\(c>0\),
\[
 |D_{u,v}(X)|\ll_{\phi,u,v}\exp\!\left(-c
        \frac{\log X}{\log\log X}\right).
\]
Use the proof of the unconditional estimate in the
[exceptional height note](MAASS_EXCEPTIONAL_HEIGHT_PACKETS.md),
with the four reciprocal factors in (1) on the same contour.
If \(U=\log X\), the fixed imaginary translates all lie in the
zero-free rectangle of ordinate at most \(2U+1\) for sufficiently
large \(X\). On the thinner rectangle each reciprocal costs a fixed
power of \(\log U\). The ratios of real gamma factors have at most
polynomial growth on the shifted line, whose archimedean poles near
\(\Re w=0\) are removed by the dilation filter. The smoothing
\(\Gamma(w)\) supplies exponential decay at the endpoints and on
the new vertical line. Moving to \(\Re w=-c_0/\log U\) then gives
the displayed bound for any sufficiently small fixed \(c<c_0\).
This is a decay bound for the actual alternating wall response.
A power of \(X\) is still needed to put the rightmost Maass zero
strictly left of one.
