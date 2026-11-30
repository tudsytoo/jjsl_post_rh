# Sparse Maass windows at growing finite rank

The [fixed-spread limit](FUNDAMENTAL_CLASS_WINDOW_SANITY_CHECK.md) detects Maass zeros even though it replaces poles by logarithmic branch points. This note transfers its window criterion to growing finite ranks. The transfer is at the level of the high Taylor coefficients used in the window proof. Pointwise approximation of the two ramps at every height in the window is unnecessary.

## Statement

Fix the even level-one Hecke–Maass form \(\phi\), a window exponent \(\lambda>1\), and a total spread \(\Delta>0\) satisfying the noncollision condition of the fixed-spread limit. Thus in the positive half-plane all points \(\rho,\rho+i\Delta,\rho-i\Delta\) associated to distinct copies of a Maass zero are distinct, with multiplicities of each zero counted together, and none of the translated points is real.

Set
\[
 Z_m(s)=\prod_{|j|<m}L(s+ij\Delta/m,\phi)^{m-|j|},
\]
and let \(\bar G_m\) be its centered ramp divided by \(m^2\), in the normalization of the [window theorem](FUNDAMENTAL_CLASS_WINDOW_THEOREM.md). Suppose \(0<\theta<1\) and there are unbounded \(Y\) and integer ranks \(m=m(Y)\) such that
\[
 \frac{m(Y)}{\log Y}\longrightarrow\infty,\qquad
 \bar G_{m(Y)}(x)\le C x^\theta\quad(Y\le x\le Y^\lambda)
 \tag{1}
\]
with one fixed constant \(C\). Then \(L(s,\phi)\) has no zeros in \(\Re s>\theta\). The integrated positive-part hypothesis can replace the pointwise ceiling, with the same window and rank conditions.

The result permits a different finite rank for every window, with a single generic total spread. The resonant one-prime example in the sanity check remains outside the theorem.

## A quadrature estimate adapted to the Taylor order

Put \(D=-L'/L\), \(W(v)=(\Delta-|v|)_+/\Delta^2\), and
\[
 \Phi(s;v)=\frac{D(s+iv)}{s(s-1)}-\frac{D(1+iv)}{s-1}.
\]
This is the centered transform for one shift, with a removable point at \(1\). At a fixed center \(z_0\) with \(\sigma=\Re z_0>1\) put
\[
  F_k(v)=[\zeta^k]\Phi(z_0-\zeta;v).
\]
The signed Taylor coefficients \(\bar A_{k,m}(z_0)\) of the finite normalized transform and \(A_{k,\Delta}(z_0)\) of the continuum transform are respectively the composite trapezoid sum and the integral of \(W(v)F_k(v)\) over \([-\Delta,\Delta]\). Indeed the step is \(\delta=\Delta/m\), and \(\delta W(j\delta)=(m-|j|)/m^2\), including zero weights at both endpoints.

Let \(r\) be the distance from \(z_0\) to the nearest branch point of the continuum transform, and assume \(r<\sigma-\theta\). By noncollision, this is the minimum distance to a pole of the three centered endpoint transforms \(\Phi(s;e)\), \(e=-\Delta,0,\Delta\). There are constants \(C_0,C_1>0\) and \(r_*>0\), depending on the fixed center and the fixed spread, such that for \(m/k\) sufficiently large,
\[
 \left|\bar A_{k,m}(z_0)-A_{k,\Delta}(z_0)\right|
       \le C_0 m^{-2}r^{-k}
              + C_0 r_*^{-k}(C_1 k/m)^{2k}.
 \tag{2}
\]
Allow ties among the nearest branch points in this bound. In particular, if \(m/k\to\infty\), the error is \(o(k^{-2}r^{-k})\).

**Proof.** For real \(v\) in the compact integration interval, \(\Phi(s;v)\) has holomorphic dependence on \(s,v\) in a fixed product neighborhood of \((z_0,v)\). Choose its \(s\)-radius \(r_*>0\) strictly inside \(\Re s>1\), and its complex thickness in \(v\) sufficiently small. The latter choice is possible also for \(D(1+iv)\), by line-one nonvanishing on the compact segment. Cauchy's estimates, separately in each variable, show that the \(2N\)-th \(v\)-derivative of \(WF_k\) on either half interval is
\[
                        O\big((2N)! C^{2N} r_*^{-k}\big).
\]
Use the separate linear extensions of \(W\) in this argument.

At \(v=e\), one needs the stronger estimate
\[
                   |F_k^{(j)}(e)|\ll r^{-k-1}(C(k+j))^j
                   \qquad(0\le j\le 2k).
 \tag{3}
\]
To prove it subtract the pole terms of \(\Phi(s;v)\) near the closed \(s\)-disk of radius \(r\), for \(v\) close to \(e\) in a fixed complex disk. The poles have positions \(p(v)=\rho-iv\). Their residues \(R(v)\) are analytic in the parameter disk, after choosing it small enough to keep the selected poles away from \(s=0,1\). The apparent pole at \(1\) is removed by the centering identity wherever it lies in the \(s\)-disk. The remaining transform is holomorphic and uniformly bounded on a slightly larger \(s\)-disk. Thus \(F_k(v)\) is a sum of \(R(v)/(z_0-p(v))^{k+1}\) and a uniformly exponentially smaller analytic term there. This gives
\[
 |F_k(v)|\ll r^{-k-1}\exp(Ck|v-e|)
\]
on a small parameter disk. For \(j\ge1\), apply Cauchy's derivative estimate on radius \(\varepsilon j/(k+j)\) with fixed sufficiently small \(\varepsilon\). The inequality \(j!\le j^j\) gives (3). The same bound for \(j=0\) follows by evaluation.

Apply Euler–Maclaurin with \(N=k\) to the two half intervals separately. Their boundary contributions of order \(2j-1\) combine to
\[
 \frac{2j-1}{\Delta^2}
  \big[2F_k^{(2j-2)}(0)-F_k^{(2j-2)}(-\Delta)
                         -F_k^{(2j-2)}(\Delta)\big].
 \tag{4}
\]
In particular the term involving \(F_k^{(2j-1)}\) cancels at zero and vanishes at the two outer endpoints. The boundary terms therefore involve derivative order \(2j-2\). Multiply (4) by \(B_{2j}\delta^{2j}/(2j)!\) and sum, using (3) and \(|B_{2j}|/(2j)!\ll(2\pi)^{-2j}\). The resulting series is bounded by a constant times \(m^{-2}r^{-k}\) once \(m/k\) is large enough. The periodic Bernoulli remainder, with the interior derivative estimate and \((2k)!\le(2k)^{2k}\), costs \(O(r_*^{-k}(C_1k/m)^{2k})\). This proves (2). [Euler–Maclaurin and the Bernoulli remainder](https://dlmf.nist.gov/2.10)

A more precise comparison holds at a center with a unique nearest branch point \(p\). Write \(d=z_0-p\), and suppose \(\delta k\to\xi\) with \(\xi\ge0\) sufficiently small in terms of this center and spread. Then
\[
 \frac{\bar A_{k,m}(z_0)}{A_{k,\Delta}(z_0)}
      \longrightarrow
      \left(\frac{\xi/(2d)}{\sin(\xi/(2d))}\right)^2 ,
 \tag{5}
\]
with value \(1\) at \(\xi=0\). Indeed the continuum leading coefficient is \(c d^{1-k}/[k(k-1)]\), where \(c=\Delta^{-2}d_e R(e)\) and \(d_0=2,d_{-\Delta}=d_{\Delta}=-1\). Only the unique corresponding endpoint contributes to leading order in (4) for each fixed \(j\). Its derivative of order \(2j-2\) has leading term \(R(e)(-i)^{2j-2}(k+1)_{2j-2}d^{-k-2j+1}\), by differentiating the moving pole. Divide the Euler–Maclaurin sum by the continuum coefficient. Under the smallness assumption the geometric bounds in the proof of (2) justify termwise limits, while the last remainder decays exponentially relative to that coefficient. The resulting multiplier is \(1+\sum_{j\ge1}(2j-1)B_{2j}(-1)^{j-1}(\xi/d)^{2j}/(2j)!\), the Taylor expansion of the right side of (5).

## Use in the varying-rank window inequality

The \(g_m(t)=\bar G_m(e^t)\) have a common absolute growth bound \(O(e^{bt})\) for any fixed \(b>1\). The normalized prime-power factors have modulus at most one and the centerings are convex averages of the continuous function \(D(1+iv)\) on \([-\Delta,\Delta]\). For each \(Y=e^U\), apply the moment inequality of the window theorem to that window's \(g_{m(Y)}\). Take \(k=\lfloor(1+\lambda)\sigma U/2\rfloor\) for a fixed sufficiently large \(\sigma\). The exterior tail calculation uses the common growth bound, so it gives
\[
         |\bar A_{k,m}(\sigma+i\eta)|+\bar A_{k,m}(\sigma)
                          \ \le\ e^{o(k)}(\sigma-\theta)^{-k}
\]
along the chosen windows, up to a fixed multiplicative constant.

If a Maass zero lay to the right of \(\theta\), choose \(\sigma\) large as in the continuum proof so the nearest branch distance at the real center satisfies \(r_0<\sigma-\theta\), with no ties involving a real point. If its nearest point is real, the continuum asymptotic has a positive main term of order \(k^{-2}r_0^{-k}\). By (2) and \(m/k\to\infty\), the finite-rank real coefficient retains this term and contradicts the window inequality with \(\eta=0\). If the nearest points are nonreal, choose a complex center \(\sigma+i\eta\) with unique nearest branch distance \(r_1<r_0\), as in the continuum proof. Its continuum coefficient has modulus of order \(k^{-2}r_1^{-k}\), retained by the finite ranks by (2). At the real center the continuum coefficient is \(O(r^{-k})\) for any \(r_1<r<r_0\), by Cauchy's estimate, and its finite-rank error from (2) is smaller than the complex leading scale. The window inequality again fails. This proves the criterion.

The proof keeps the varying-rank arithmetic as a finite prime-power sum throughout the window estimate. The fixed-spread continuation enters only to analyze its high Taylor coefficients. No arithmetic ceiling in (1) is proved here.
