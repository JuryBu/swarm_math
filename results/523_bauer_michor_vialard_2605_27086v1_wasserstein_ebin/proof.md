# The Wasserstein--Ebin length distance forgets the unimodular part of a metric

## Abstract

For the smooth dynamic Wasserstein--Ebin metric on a closed manifold, the length pseudodistance is the Wasserstein--Fisher--Rao distance between the volume densities, with the same fixed transport background and the same reaction parameter. In dimension one it separates metrics. In every higher dimension, its zero classes are precisely the volume fibers. Two nonisometric unit-area flat tori already give a counterexample to separation. The horizontal motion in that example has small amplitude, not small derivative. An increasingly steep return shear on a thin set enforces periodicity; its tensor error costs only the square of a logarithm per unit volume to correct. The paths, including their corrections, are smooth. The result concerns ambient distance, not intrinsic distance in a diffeomorphism orbit.

## 1. The two distances

Let \(M\) be a smooth connected closed manifold of dimension \(d\), let \(b\) be a fixed smooth Riemannian metric, and let \(\Lambda>0\). Write \(\rho_g\) for the Riemannian volume density. We use densities, so orientation is not needed for the formulas. In Definitions 5.1 and 5.3 of [1], the transport norm uses a reference metric (the initial metric in the source-endpoint formulation), not the time-dependent tensor \(g(t)\). Only its integration density is variable. We fix \(b\) throughout, including when concatenating competitors. If the initial metric is prescribed as reference, set \(b\) equal to that metric throughout the argument.

For smooth admissible controls and paths put
\[
 \partial_tg=-\mathcal L_vg+h,\qquad
 {\cal E}(g,v,h)=\int_0^1\!\int_M
 \bigl(|v|_b^2+\tfrac{d\Lambda}{4}\operatorname{tr}[(g^{-1}h)^2]\bigr)\rho_g\,dt .
\]
The WE tangent norm is the infimum of the corresponding instantaneous squared cost, followed by a square root. Thus the WE length of a path on a unit interval is at most \(\sqrt{\mathcal E}\) for **any** admissible controls. No minimizer for this tensor problem will be used.

The smooth WFR distance \(D_b\) is the length distance with admissible density controls
\[
 \partial_t\rho=-\mathcal L_v\rho+f\rho,\qquad
 e_{\rm dens}(t)=\int_M(|v|_b^2+\Lambda f^2)\rho.
\]
All comparisons below concern this smooth dynamic model; no assertion about the attainment or boundary regularity of geodesics in completions is required.

**Theorem.** For any smooth positive definite \(g,k\),
\[
                  d_{\rm WE}^b(g,k)=D_b(\rho_g,\rho_k).
\]
In particular the universal nondegeneracy question following Lemma 5.14 in [1] has a negative answer. When \(d=1\) a density determines the metric, so the distance is nondegenerate. When \(d\ge2\), the whole fiber over each density has zero diameter.

The infinitesimal Riemannian submersion structure for the volume-density map (with purely conformal minimizing sources) is Theorem 5.6 of [1], and the resulting distance lower bound \(d_{\rm WE}^b(g,k)\ge D_b(\rho_g,\rho_k)\) is Lemma 5.13 of [1]. Indeed the density equation holds with \(f=\tfrac12\operatorname{tr}(g^{-1}h)\), and \(4f^2\le d\operatorname{tr}[(g^{-1}h)^2]\) by diagonalization in a \(g\)-orthonormal frame. This proves the lower bound even after taking tangent infima. WFR separates smooth positive densities for \(\Lambda>0\) [1,2]. In one dimension \(\rho=w|dx|\) means \(g=w^2dx^2\). We give a standalone counterexample before the general upper bound.

## 2. An explicit pair of flat tori

Use \(\mathbb R^2/\mathbb Z^2\), with coordinates \(x,y\) modulo one. Set
\[
 S_p=\begin{pmatrix}1&p\\0&1\end{pmatrix},\quad Q_p=S_p^TS_p,\quad c=\tfrac12 .
\]
Consider \(I\) and \(Q_c\). Both have density \(|dx\,dy|\). They are not related even by an arbitrary diffeomorphism pulling back one metric to the other. For a constant flat metric \(Q\) the least length in homotopy class \(m\in\mathbb Z^2\) is \(\sqrt{m^T Qm}\): lift a loop to the plane, use the triangle inequality, and take the straight line for equality. An isometry would biject the nonzero classes of least length. For \(I\) there are four oriented classes of length one. For \(Q_c\) the squared length of \((j,k)\) is \((j+ck)^2+k^2\); \(|k|\ge2\) excludes length one, \(|k|=1\) also excludes it because \(c=1/2\), and \(k=0\) leaves just two classes. These counts differ.

Choose a nonnegative \(C^\infty\) function \(\eta\) supported in \((0,1)\) of integral one, e.g. a translated and rescaled normalized smooth bump supported in \([1/4,3/4]\). For \(0<\delta<1/2\) extend the following function with period one:
\[
       p_\delta(z)=1-\delta^{-1}\eta(z/\delta),\quad 0\le z\le1 .
\]
It has zero mean and equals one except on intervals of total length at most \(\delta\) per period. Its primitive \(P_\delta(z)=\int_0^z p_\delta(w)\,dw\) is smooth periodic and \(\|P_\delta\|_\infty\le2\). Fix integers \(n\ge3\), take \(\delta=1/n\), and let \(F(y)=cP_\delta(ny)/n\). Then \(F'=c p_\delta(ny)\). The smooth isotopy \(P_t(x,y)=(x+tF(y),y)\) has inverse \((x-tF(y),y)\). The metric path \(G_t=P_t^*I=Q_{tF'}\) is pure transport with Eulerian velocity \(v=-F(y)\partial_x\) and \(h=0\): the flow of \(v\) is \(P_t^{-1}\). Its density is constant throughout; its action is at most \(4c^2\sup_M b(\partial_x,\partial_x)/n^2\).

At time one the metric \(G=Q_{F'}\) equals \(K=Q_c\) off a union \(E_n\) of strips of total area at most \(\delta\). For the correction use the reverse of the smooth positive definite path
\[
     H_s=K^{1/2}(K^{-1/2}GK^{-1/2})^s K^{1/2},\qquad 0\le s\le1 ,
\]
with \(v=0,\ h=\partial_s H_s\). Matrix powers here and below mean the analytic positive definite functional calculus, equivalently \(\exp(s\log X)\), smooth also at repeated eigenvalues. This path has determinant one. Its pointwise squared Ebin speed is \(\operatorname{tr}[(\log(K^{-1/2}GK^{-1/2}))^2]\): \(H_s^{-1}\partial_sH_s\) is similar to the logarithm. The relative matrix has determinant one and trace \(2+(F'-c)^2\), since \(S_{F'}S_c^{-1}=S_{F'-c}\). Both absolute logarithmic eigenvalues are at most \(\log(2+(F'-c)^2)\). The correction therefore has WE action at most
\[
    (d\Lambda/2)\,\delta\log^2\!\left(2+c^2\|\eta\|_\infty^2/\delta^2\right),\qquad d=2 .
\]
Outside the strips it is constant. Both bounds tend to zero. In particular there is no change of volume density even at intermediate times on this torus.

To make the concatenation smooth on the fixed interval, choose nonnegative smooth \(\beta\) supported in \((0,1)\), of integral one, and put \(\theta(u)=\int_0^u\beta(r)\,dr\). Traverse each stage on half the interval with parameter \(\theta(2t)\) or \(\theta(2t-1)\); multiply the controls by the parameter speed. Both stages are stationary near the junction. For the two stages just constructed their instantaneous cost bounds are uniform, so the total energy is bounded by their sum times \(2\int_0^1\beta^2\). This gives a sequence of globally smooth triples with the **exact same two endpoints** and energy tending to zero. The end maps of the transport legs converge uniformly to the identity and \(d_E(P_1^*I,Q_c)\to0\) by the correction. Nevertheless
\[
 \int_0^1(F')^2dy=c^2\left(\delta^{-1}\int_0^1\eta^2-1\right)\longrightarrow\infty .
\]
There is no \(L^2\) derivative bound or tensor \(L^1\) convergence. Pointwise agreement on most of the domain does not supply either. The example is not an averaging of a bounded sinusoidal strain.

### A second correction using only elementary tensors

The logarithm is not needed for the counterexample itself. Choose \(\kappa\in C_c^\infty((0,1))\), \(0\le\kappa\le1\), equal to one on the compact support of \(\eta\). On each strip let \(r(y)=1-(1-\delta)\kappa((ny\bmod1)/\delta)\), and take \(r=1\) elsewhere. Smoothness across all joins follows from compact support. First go from \(Q_{F'}\) to \(r^{4/d}Q_{F'}\) by replacing \(r\) by \(1+t(r-1)\). Then run
\[
      H_t=r^{4/d}Q_{(1-t)F'+tc}.
\]
Finally undo the radial change at \(Q_c\). Use \(v=0\) on all three legs. The two radial actions before the WE coefficient are each \((16/d)\int(1-r)^2\le16\delta/d\). Direct multiplication gives \(\operatorname{tr}[(Q_p^{-1}\partial_pQ_p)^2]=2\), regardless of \(p\). On the middle leg the density is \(r^2|dx\,dy|\), and \(r=\delta\) wherever \(F'\ne c\), so its unscaled Ebin action is exactly
\[
        2\int r^2(c-F')^2\,dy
                      =2c^2\delta\int_0^1\eta^2 .
\]
These pointwise-in-time bounds and the same time flattening on four equal subintervals give an alternative total WE action \(O(n^{-2}+\delta)\), with positive smooth metrics throughout. This construction collapses only the thin return strips, never the entire volume on which the endpoints differ.

## 3. A local null move

For any bundle automorphism \(A\) over the identity write \(A^\top gA\) intrinsically for \((u,w)\mapsto g(Au,Aw)\). Work in a chart whose image is a bounded coordinate cube, and suppose \(i\ne j\), \(a\in C_c^\infty\) there. Extend \(A=I+a e_i\otimes dx^j\) by the identity. We claim that for every smooth \(g\),
\[
                     d_{\rm WE}^b(g,A^\top gA)=0.                 \tag{1}
\]
Let \(F_n(z)=P_{1/n}(nz)/n\), without the factor \(c\). Extend \(a\) smoothly by zero on \(\mathbb R^d\) and use the maps
\[
          P_t(x)=x+t\,a(x)F_n(x^j)e_i .
\]
The derivative is \(I+t e_i\otimes(F_n\,da+aF_n' dx^j)\). Its determinant is \(1+t F_n\partial_i a\), in \([1/2,3/2]\) for all sufficiently large \(n\), uniformly in \(t\). For fixed coordinates other than \(x^i\) the \(i\)-th component is strictly increasing, equal to the identity outside a compact interval and onto the real line; the inverse function theorem supplies a joint smooth inverse. The maps equal the identity near the boundary of the cube and outside it. They restrict to the cube and extend smoothly to \(M\). Thus no transition-map gluing or inverse regularity is implicit here.

Along \(G_t=P_t^*g\), the flow is \(P_t^{-1}\), and
\[
 v_t(x)=-(DP_t(x))^{-1}\partial_tP_t(x)
       =-\frac{a(x)F_n(x^j)}{1+tF_n(x^j)\partial_i a(x)}e_i .
\]
Indeed \(\partial_tP_t^{-1}=v_t\circ P_t^{-1}\). In particular \(h=0\) and \(\|v_t\|_{\infty,b}\le C/n\), independently of \(F_n'\). The mass of \(G_t\) is the constant total mass of \(g\), by change of variables. The action of this leg is at most \(C/n^2\).

Write \(G=G_1\), \(K=A^\top g A\). On the cube, away from strips where \(nx^j\bmod1\in[0,1/n]\), \(DP_1=A+e_i\otimes F_n\,da\), and \(P_1=x+O(1/n)\). All estimates involving nonidentity maps or matrices take place on a fixed compact subset inside the chart (enlarge the support by a small collar for images). Smoothness of \(g\) and boundedness of \(A,A^{-1}\) give \(G-K=O(1/n)\) there off the strips. Elsewhere off the support of the perturbation the maps and tensors are identical. The portion of the strips in a fixed bounded cube has coordinate volume at most \(C/n\), since each full period has bad fraction \(1/n\) and at most two partial periods add at most \(2/n^2\) in the \(j\)-direction.

Everywhere on the compact set, both \(DP_1\) and \(DP_1^{-1}\) in the sense of inverse matrices have norm at most \(C(1+n)\). For the inverse this follows from
\[
             (I+e_i\otimes w)^{-1}
                   = I-\frac{e_i\otimes w}{1+w(e_i)} .
\]
The bounds on \(g,g^{-1},K,K^{-1}\) there imply that every eigenvalue of \(K^{-1}G\) is between \(C^{-1}(1+n)^{-2}\) and \(C(1+n)^2\). Both endpoint volume densities are bounded above by a fixed multiple of chart Lebesgue measure: for \(G\) use its pullback density and the bounded Jacobian, not a bound on the full derivative.

Connect \(K\) to \(G\) by \(H_s=K\exp(s\log(K^{-1}G))\) and run it backwards. Here \(K^{-1}G\) denotes the positive \(K\)-self-adjoint endomorphism. This definition is coordinate independent (the endomorphism changes by similarity); it is the symmetric square-root formula of Section 2 in any frame. We have \(\rho_{H_s}=\rho_K^{1-s}\rho_G^s\), with the right side interpreted relative to any positive density, and \(\operatorname{tr}[(H_s^{-1}\partial_sH_s)^2]=\sum_\ell\log^2\lambda_\ell(K^{-1}G)\). The density is bounded independently of \(n,s\); off the strips the logarithms are \(O(1/n)\) by the preceding relative matrix estimate and the scalar mean value theorem near one. On the strips they are \(O(1+\log n)\). The vertical squared-speed bound is thus \(C[n^{-2}+n^{-1}(1+\log n)^2]\), uniformly in \(s\). Concatenating as in Section 2 proves (1). Each \(n\) uses only smooth metrics with positive determinants. No convergence of their derivatives, no limiting diffeomorphism, and no minimizer is required.

## 4. The whole volume fiber

Let \(g,k\) have the same density, \(d\ge2\). The positive \(g\)-self-adjoint endomorphism \(R=g^{-1}k\) has determinant one. Set \(C=\frac12\log R\); it is a smooth trace-free endomorphism and \(B=\exp C\) satisfies \(B^\top g B=k\).

Choose a finite smooth partition of unity \(\chi_\alpha\) with support compactly inside coordinate cubes as in Section 3 (take relatively compact coordinate cubes covering the closed manifold and shrink the cover before forming the partition). Since scalar multiples of \(C\) commute pointwise,
\[
                B=\prod_\alpha \exp(\chi_\alpha C).
\]
Each factor is the identity off a compact subset of its cube, and has determinant one. For each factor choose an integer \(m\) such that \(D=\exp(\chi_\alpha C/m)\) is uniformly sufficiently close to the identity in that chart; this is possible by compact support. It suffices to factor \(D\) and repeat \(m\) times. Here is the elementary smooth factorization in detail.

All leading principal minors of \(D\) are nonzero (and positive) when it is sufficiently close to the identity. Successively, for columns \(j=1,\ldots,d-1\), subtract the pivot row times the entry-to-pivot ratio from each row below it. These left multipliers are transvections \(I+a e_i\otimes dx^j\); the pivot after the earlier steps is the ratio of consecutive leading minors, since the operations have unit determinant on the corresponding leading blocks. Hence division is smooth. Next clear the entries above the diagonal in descending column order by the same type of additions. All coefficients are smooth and zero wherever \(D=I\), and the resulting diagonal entries \(u_1,\ldots,u_d\) are positive, equal to one there, and have product one. Inverting the row operations just negates their coefficients. The diagonal is the product, over \(i<d\), of the diagonal scalings \((u_i,u_i^{-1})\) on axes \(i,d\). It remains to express these as compactly supported transvections.

On such a two-plane let \(U(a)=I+a e_i\otimes dx^d\) and \(L(b')=I+b'e_d\otimes dx^i\). For a diagonal parameter \(u>0\), choose a smooth cutoff \(\zeta\) compactly supported in the cube and identically one on a neighborhood of the support of \(u-1\). Then
\[
 \operatorname{diag}(u,u^{-1})
   = U(u-1)L(\zeta)\,U(u^{-1}-1)L(-\zeta u).
\]
Where \(\zeta=1\) this follows by multiplication; everywhere else \(u=1\) and \(L(\zeta)L(-\zeta)=I\). Each coefficient has compact support. This proves the claimed factorization also in dimension two. Factors from different charts are globally defined as the identity off their respective charts; no common global frame is needed.

Write \(B=A_1\cdots A_N\) in the resulting order. Starting at \(g\), perform (1) for \(A_1\), then for \(A_2\) with starting metric \(A_1^\top gA_1\), and so on. The final metric is exactly \(k\), not merely a weak limit. There are only finitely many moves independent of the frequency. The triangle inequality for the ambient length pseudodistance proves \(d_{\rm WE}^b(g,k)=0\). Equivalently, allocate a fixed interval to each of the finitely many smoothed legs: their individual uniform energy bounds tend to zero and the time rescaling costs only a fixed constant.

## 5. Lifting density paths and the quotient

Given a smooth admissible density triple \((\rho,v,f)\) starting at \(\rho_g\), lift it along the conformal minimizing source direction of [1, Theorem 5.6] by solving
\[
          (\partial_t+\mathcal L_v)\widehat g=(2f/d)\widehat g,
          \qquad \widehat g(0)=g .
\]
For the flow \(\Phi_t\) of \(v\), its pullback is explicitly
\[
   \Phi_t^*\widehat g(t)
     =\exp\!\left(\frac2d\int_0^t f(s,\Phi_s(\,\cdot\,))\,ds\right)g.
\]
This is smooth and positive definite. Its density obeys the prescribed equation with the same initial value and hence equals \(\rho(t)\), by the same pullback scalar ODE. With \(h=(2f/d)\widehat g\) the squared vertical integrand including its coefficient is exactly \(\Lambda f^2\); the horizontal integrands likewise agree. Thus its length is at most the density-control length. For target density \(\rho_k\), the lifted endpoint and \(k\) are in one zero class by Section 4, or coincide in dimension one.

For clarity, use of control length here gives the usual smooth WFR length distance, not a stronger infimum. For a fixed smooth positive density curve, the minimizing controls at time \(t\) are \(v=\nabla_b u,\ f=u/\Lambda\), where
\[
  -\operatorname{div}_{\rho}\nabla_b u+u/\Lambda=(\partial_t\rho)/\rho .
\]
Divergence is defined by \(\mathcal L_X\rho=(\operatorname{div}_{\rho}X)\rho\). The positive zero-order term and compactness give coercivity on \(H^1\) by integration by parts; Lax--Milgram and elliptic regularity give a unique smooth solution. Coefficients are smooth in \(t\), uniformly elliptic on the compact interval: in each \(H^{s+2}\to H^s\) realization the operator is invertible by the preceding argument and elliptic estimates, and inversion of bounded invertible operators is smooth. Sobolev embedding for increasing \(s\) gives joint smoothness. Orthogonality to all admissible perturbations follows from \(\int\langle\nabla_bu,w\rangle_b\rho=-\int u\,\operatorname{div}_{\rho}(w)\rho\): a perturbation preserving the density tangent has \(\delta f=\operatorname{div}_\rho(w)\). This proves minimality. Piecewise smooth curves can be treated a segment at a time or reparametrized smoothly without changing length. Combining the lifted upper bound with the lower bound [1, Lemma 5.13] proves the theorem. Every smooth positive density is a metric density (scale a reference metric by the \(2/d\)-th power of the density ratio), so the metric quotient is naturally the smooth positive densities with their WFR distance.

## 6. Why the apparent rigidity does not apply

There are genuine compactness consequences of small WE action. For smooth controls from \(g\) let \(\Phi_t\) be the flow, \(\gamma_t=\Phi_t^*g_t\), and \(q_t=(\rho_{\gamma_t}/\rho_g)^{1/2}\). Differentiation gives \(\partial_t\gamma=\Phi_t^*h\). Invariance of trace under similarity and change of variables show that the unscaled source energy equals
\[
 \int_M K\,\rho_g,\qquad
 K(x)=\int_0^1\operatorname{tr}[(\gamma_t^{-1}\partial_t\gamma_t)^2]q_t^2\,dt.
\]
The transport energy is \(H=\int_M\int_0^1|\partial_t\Phi_t(x)|_{b,\Phi_t(x)}^2q_t^2\,dt\,\rho_g(x)\). Jacobi's determinant formula gives \(q'_t=q_t\operatorname{tr}(\gamma_t^{-1}\partial_t\gamma_t)/4\), hence \(\sup_t|q_t-1|^2\le dK(x)/16\). This pointwise-in-label supremum, stronger than uniform-in-time integrated control alone, gives a time-independent good set \(K\le4/d\) on which \(q\ge1/2\). Its complement has mass at most \(d\int K\rho_g/4\). Cauchy--Schwarz along trajectories then gives
\[
 \int_M d_b(x,\Phi_1(x))^2\,\rho_g
 \le 4H+\operatorname{diam}_b(M)^2\,d\!\int_M K\rho_g/4 .
\]
Moreover, for fixed \(w\ne0\), \(|\partial_t\log\gamma_t(w,w)|\le\sqrt{\operatorname{tr}[(\gamma^{-1}\partial_t\gamma)^2]}\). On the good set the integrated bound is \(2\sqrt{K}\), simultaneously for all \(w\); hence the pulled-back endpoint tensors \(\gamma_1=\Phi_1^*g_1\) converge to \(g\) in measure when the energy tends to zero. Likewise, Cauchy--Schwarz on \(|q_t^2-1|=|q_t-1|(q_t+1)\) yields \(L^1\) convergence of the **pulled-back material densities**, \(\sup_{t\in[0,1]}\|\Phi_t^*\rho_{g_t}-\rho_g\|_{L^1}\to0\) (in particular \(\|\Phi_1^*\rho_{g_1}-\rho_g\|_{L^1}\to0\)). Note that the corresponding \(L^1\) assertion for Eulerian endpoint densities along a sequence of varying endpoints is false: on the unit circle with \(P_t(x)=x+t\alpha\sin(2\pi n x)/(2\pi n)\) (\(0<\alpha<1\)) and \(g_t=P_t^*dx^2\), the inverse-flow transport velocity has norm \(O(n^{-1})\) and \(h=0\), so the material pullback density \(\Phi_1^*\rho_{g_1}\) equals \(dx\) identically whereas the Eulerian final density \((1+\alpha\cos(2\pi n x))dx\) differs from \(dx\) in \(L^1\) by \(2\alpha/\pi\), independent of \(n\). None of these material estimates bounds the integral of the trace of the endpoint tensor against the initial inverse metric. In Section 2 its mass concentrates without any loss of determinant. Weak lower semicontinuity of a quadratic strain cannot be invoked with an imaginary bound on gradients; even bounded quadratic energies alone would not justify replacing their liminf with the energy of a limit in measure.

For comparison, a pure radial Ebin path \(g_t=r(t)^{4/d}g\) has squared speed \(16\dot r^2\int_M\rho_g/d\) before multiplying by \(d\Lambda/4\). The cone tip is at finite radial length but not at zero radial length. On a local set the squared cost scales with its mass; processing all mass once is not made free just by splitting it into pieces. Our paths instead localize **only the return error**; the good part is changed by actual transport, without first collapsing its volume. The nondegeneracy statements for the Ebin metric [3,4], and for the restricted infimal convolution inside the volume-preserving orbit in [1, Lemma 5.14], do not give ambient lower bounds on this construction. Nearly prescribed derivatives on large sets also occur in the Lusin-type diffeomorphism constructions of [5, Theorem 1.2]; however, such endpoint approximation theorems do not construct or bound a quantitative transporting isotopy together with its WE repair action. Both costs above are controlled explicitly.

## References

1. M. Bauer, P. W. Michor, F.-X. Vialard, *The Wasserstein--Ebin Metric: A Geometric Lift of Unbalanced Optimal Transport to the space of Riemannian metrics*, [arXiv:2605.27086v1](https://arxiv.org/abs/2605.27086v1), in particular Definitions 2.2, 5.1, 5.3, Theorem 5.6, and Lemmas 5.13--5.14.
2. L. Chizat, G. Peyré, B. Schmitzer, F.-X. Vialard, *Unbalanced optimal transport: dynamic and Kantorovich formulations*, J. Funct. Anal. **274** (2018), 3090--3123.
3. B. Clarke, *The metric geometry of the manifold of Riemannian metrics over a closed manifold*, Calc. Var. Partial Differential Equations **39** (2010), 533--545.
4. B. Clarke, *The completion of the manifold of Riemannian metrics*, J. Differential Geom. **93** (2013), 203--268.
5. P. Goldstein, Z. Grochulska, P. Hajłasz, *Constructing diffeomorphisms and homeomorphisms with prescribed derivative*, Adv. Math. **460** (2025), 110020, Theorem 1.2.
