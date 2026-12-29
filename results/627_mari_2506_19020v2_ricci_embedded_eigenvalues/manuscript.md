# A threshold eigenfunction at maximal spectral bottom

## Abstract

We construct a smooth rotationally symmetric metric on \(\mathbb R^3\) for which the bottom of the spectrum is \(1\), the essential spectrum is \([1,\infty)\), and \(1\) is an \(L^2\) eigenvalue. Its sectional curvatures are bounded below by \(-1-4/(12+r^2)\). Thus Question 3 of Mari, Ranieri, Sampaio and Vitório has an affirmative answer with their definition of embedded eigenvalue. The eigenvalue is at the endpoint. We also show that on a rotationally symmetric model with a pole, in any dimension, their hypotheses exclude eigenvalues in the *interior* of the essential half-line.

## 1. The question

Write \(\lambda(M)=\inf\sigma(-\Delta_M)\), with the nonnegative sign convention for \(-\Delta_M\). In [1, v2, (1.4)–(1.5)], the Ricci tensor is bounded below by \(-(n-1)H(r)g\), where \(r\) is distance from a fixed point and \(H\) is continuous, nonincreasing, tends to \(1\), and satisfies \(\int^\infty (H(r)-1)\,dr<\infty\). For \(\lambda(M)=(n-1)^2/4\), [1, v2, Theorem 1.3] gives the entire half-line as a set. An eigenvalue belonging to the essential spectrum is called embedded in [1, v2, p. 1], so its endpoint is included. The distinction matters in the spectral literature: the exclusion inequalities in [2, Theorems 1.4 and 1.6] are strict (\(\lambda>(n-1)^2/4\)), whereas Bouclet [3, (1.2)–(1.3), Theorem 1.1] rules out the endpoint itself under a faster short-range metric decay rate (\(\tau_0>1\)). In the opposite direction, Konno [5, Theorem B] pioneered constructing warped-end metrics from a prescribed \(L^2\) eigenfunction (with non-maximal volume growth and oscillating eigenstate), and Jitomirskaya and Liu [4, Theorem 1.3] construct complete manifolds with embedded eigenvalues inside the closed essential half-line under \(O(1/r)\) curvature control rather than an integrable Ricci envelope paired with maximal global bottom spectrum.

## 2. An example on three-space

**Theorem 1.** There is a complete smooth metric on \(\mathbb R^3\) with a pole, with
\[
\operatorname{Sec}\ge -1-\frac4{12+r^2},\qquad
\sigma(-\Delta)=\sigma_{\rm ess}(-\Delta)=[1,\infty),\qquad
1\in\sigma_{\rm p}(-\Delta).
\]
In particular its Ricci tensor meets the curvature hypothesis of [1].

**Construction.** Put
\[
D=12+r^2,\qquad v=\frac rD,\qquad q=\frac{2r^2-72}{D^2},\qquad G=\frac4D.
\]
Then \(v''=qv\). Define \(f\) to be the unique solution on the real line of
\[
f''=(1+q)f,\qquad f(0)=0,\quad f'(0)=1.
\]
The metric and eigenfunction are
\[
g=dr^2+f(r)^2g_{\mathbb S^2},\qquad u(r)=\frac{v(r)}{f(r)},\qquad u(0)=\frac1{12}.
\]
Here the sphere has unit curvature. Equivalently, to express \(f\) without implicit spectral data, set \(f_0(r)=r\) and \(f_{j+1}(r)=\int_0^r(r-t)(1+q(t))f_j(t)\,dt\). Then \(f=\sum_{j\ge0}f_j\): on each compact interval in \([0,\infty)\), where \(|1+q|\le B\), its terms are bounded by \(B^j r^{2j+1}/(2j+1)!\).

**Geometry.** The identity \(2(1+q)-1=r^2(r^2+28)/D^2\) gives \(1+q\ge1/2\). Hence \(f>0\) and \(f'\ge1\) on the positive half-line, by convexity up to a hypothetical first positive zero. The coefficient is even and real analytic, so \(f\) is odd analytic. As \(f'(0)=1\), this gives a smooth pole and \(v/f\) is smooth, positive and even there. The radial coordinate is distance to the pole: every curve has length at least its change of radius, and radial segments realize the bound. The closed radial balls are compact, hence the metric is complete.

For the radial sections, \(K_r=-f''/f=-(1+q)\). The tangential sections have \(K_t=(1-f'^2)/f^2\). To control the second expression, first observe that \((f'^2-f^2/4)'=2f'(f''-f/4)\ge0\), so \(f'\ge f/2\). Now
\[
G-q=\frac{120+2r^2}{D^2},\qquad
G-q+G'=\frac{2(r-2)^2+112}{D^2}>0 .
\]
The function \(T=f'^2-1-(1+G)f^2\) vanishes at \(0\), and
\[
-T'=f\big[(2f'-f)(G-q)+f(G-q+G')\big]\ge0 .
\]
Thus both \(K_r\) and \(K_t\) are at least \(-1-G\). The curvature operator is diagonal on radial and tangential two-planes, giving this bound on every sectional curvature. Equivalently the two Ricci eigenvalues are \(2K_r\) and \(K_r+K_t\). The inequalities extend to the pole by smoothness. With \(H=1+G\), the required nonincreasing envelope has \(\int_0^\infty G(r)\,dr=\pi/\sqrt3\). Note that \(q>0\) once \(r>6\); the stronger restriction \(\operatorname{Ric}\ge-2g\) is not asserted.

**Spectrum.** For a radial test function \(w/f\) away from the pole,
\[
 f(-\Delta)(w/f)=-w''+(1+q)w.
\]
Taking \(w=v\) yields \(-\Delta u=u\) globally by smoothness. Moreover
\[
\|u\|_2^2=4\pi\int_0^\infty\frac{r^2}{(12+r^2)^2}\,dr<\infty .
\]
The distributional eigenfunction lies in the self-adjoint operator domain: it lies in the adjoint domain of the Laplacian on compactly supported tests, which is its closure on a complete manifold. Positivity of \(u\) also rules out lower spectrum in *all* angular sectors. Indeed for every real \(\phi\in C_c^\infty(M)\), testing its equation against \(\phi^2/u\) gives
\[
 \int_M\big(|\nabla\phi|^2-|\phi|^2\big)
   =\int_M u^2|\nabla(\phi/u)|^2\ge0 .
\]
Real and imaginary parts give the complex form inequality.

For an independent check of essentiality, fix \(k\ge0\) and \(\eta\in C_c^\infty(0,1)\) of unit \(L^2\)-norm. Set
\[
 w_j(r)=j^{-1/2}\eta((r-j^2)/j)e^{ikr}.
\]
For \(j\to\infty\), the functions \(w_j/(\sqrt{4\pi}f)\) have norm one and tend weakly to zero. By the radial formula the residual norm at energy \(1+k^2\) is at most
\[
 j^{-2}\|\eta''\|_2+2k j^{-1}\|\eta'\|_2+
          \sup_{r\ge j^2}|q(r)|,
\]
which tends to zero. The singular Weyl criterion gives \([1,\infty)\subset\sigma_{\rm ess}\). Together with the form inequality this proves all assertions. The threshold state is possible because \(q\sim 2/r^2\): the conjugated positive solution is asymptotic to \(1/r\), which is square integrable on the half-line, while the normalized angular coefficient \(e^{-2r}f(r)^2\) approaches its positive limit at rate \(O(1/r)\), placing this metric strictly outside Bouclet's short-range regime \(\tau_0>1\) [3, (1.3)]. No oscillatory perturbation or separation into trapped and untrapped symmetry sectors is required.

## 3. Why the endpoint is different on models with a pole

**Proposition 2.** Suppose \(M^n\) has a global pole model \(dr^2+f(r)^2g_{\mathbb S^{n-1}}\), \(n\ge2\), with a smooth pole and \(f>0\) for \(r>0\). Assume the Ricci, integrability and maximal-bottom hypotheses of Section 1. Then \(-\Delta_M\) has no \(L^2\) eigenvalue strictly above \((n-1)^2/4\).

**Proof.** Write \(m=n-1\) and \(h=f'/f\). The origin for the Ricci assumption may be taken to be the pole: if the original origin is at distance \(d\) from it, replace \(H(r)\) by \(H(\max(0,r-d))\). The radial Ricci bound gives \(h'+h^2\le H\). On \([r/2,r]\), comparison with the solution of \(s'+s^2=H(r/2)\) blowing up at the left endpoint gives
\[
 h(r)\le b\coth(br/2),\qquad b=\sqrt{H(r/2)}.
\]
Indeed that comparison solution initially exceeds \(h\), and the differential inequality preserves the ordering. Since \(1\le b\le\sqrt{H(0)}\), for \(r\ge2\) the right side exceeds \(1\) by at most \((H(r/2)-1)/2+C e^{-r}\). Thus \((h-1)_+\) is integrable at infinity.

The function \(\log(f(r)e^{-r})\) therefore has a finite limit or tends to \(-\infty\). The latter would imply \(f(r)=o(e^r)\), hence \(\operatorname{vol}(B_R)=|\mathbb S^m|\int_0^R f^m\,dr=o(e^{mR})\), by bounding the integrand separately on a fixed compact interval and its complement. However, since \(\lambda(M)=m^2/4>0\), \(M\) has infinite total volume (otherwise constants would give a zero eigenfunction), so its unique exterior end \(E\) has \(\operatorname{vol}(E)=\infty\) and Dirichlet bottom satisfying \(m^2/4=\lambda(M)\le\lambda(E)\le m^2/4\) (by [1, v2, p. 3] immediately preceding Theorem 1.3; cf. [1, v2, Remark 1.4]). Therefore [1, v2, Remark 1.6, first bullet, p. 3] yields the two-sided exponential volume bound \(C^{-1}e^{mR}\le\operatorname{vol}(B_R)\le C e^{mR}\) for \(R\ge1\), ruling out \(\operatorname{vol}(B_R)=o(e^{mR})\). Consequently \(f(r)e^{-r}\to c\in(0,\infty)\), \(h-1\in L^1\), and \(f^{-2}\in L^1\) on every tail.

Suppose an eigenfunction has eigenvalue \(\lambda=m^2/4+k^2,\ k>0\). Select any spherical harmonic with eigenvalue \(\nu\), and denote the corresponding coefficient by \(a(r)\). It satisfies
\[
 a''+mh\,a'+(\lambda-\nu/f^2)a=0,\qquad
 \int_1^\infty |a|^2 f^m\,dr<\infty.
\]
The function \(z=e^{mr/2}a\) is therefore square integrable on the tail and satisfies
\[
 z''+m(h-1)z'+
 \big[k^2-\tfrac12m^2(h-1)-\nu/f^2\big]z=0 .
\]
This is an integrable perturbation of the constant oscillator. For clarity, put \(Z=(z,z')\) and \(A=\left(\begin{smallmatrix}0&1\\-k^2&0\end{smallmatrix}\right)\). Then \(Y=e^{-rA}Z\) satisfies \(Y'=L(r)Y\) with \(L\in L^1\), because \(e^{\pm rA}\) are bounded. Its fundamental matrix and inverse are bounded by Gronwall and both have limits by integration, so their limits are invertible. Every nonzero solution thus has \(z(r)=a_0\cos(kr)+a_1\sin(kr)+o(1)\) with \((a_0,a_1)\ne(0,0)\). The mean squared modulus of the trigonometric part is positive; the uniform tail error cannot make \(z\) square integrable. Hence every coefficient vanishes, and completeness of the spherical harmonics proves the result. \(\square\)

This proof uses neither a two-sided sectional curvature decay rate nor estimates on derivatives of curvature (contrast Pinsky's two-dimensional nonpositive-curvature exclusion [6] and Kumura's two-sided \(o(1/r)\) radial curvature hypotheses [2]). It does use separation of variables. It does not decide whether strictly interior embedded eigenvalues can occur without the model assumption, or whether the endpoint can be attained on a general manifold satisfying the stronger constant Ricci bound.

## References

1. L. Mari, M. Ranieri, E. Sampaio and F. Vitório, *Spectral rigidity of manifolds with Ricci bounded below and maximal bottom spectrum*, Math. Z. **314** (2026), art. 7, [doi:10.1007/s00209-026-04114-4](https://doi.org/10.1007/s00209-026-04114-4); [arXiv:2506.19020v2](https://arxiv.org/abs/2506.19020v2).
2. H. Kumura, *The radial curvature of an end that makes eigenvalues vanish in the essential spectrum I*, [arXiv:math/0505557](https://arxiv.org/abs/math/0505557), in particular Theorems 1.4, 1.6 and 1.8.
3. J.-M. Bouclet, *Absence of eigenvalue at the bottom of the continuous spectrum on asymptotically hyperbolic manifolds*, [arXiv:1208.0709](https://arxiv.org/abs/1208.0709), in particular (1.2)–(1.3) and Theorem 1.1.
4. S. Jitomirskaya and W. Liu, *Noncompact complete Riemannian manifolds with dense eigenvalues embedded in the essential spectrum of the Laplacian*, [arXiv:1805.01072](https://arxiv.org/abs/1805.01072), Theorem 1.3.
5. T. Konno, *On the existence of eigenvalues of the Laplacian on noncompact complete Riemannian manifolds*, Tokyo J. Math. **25** (2002), 1–10, [doi:10.3836/tjm/1244208854](https://doi.org/10.3836/tjm/1244208854), Theorem B.
6. M. A. Pinsky, *Spectrum of the Laplacian on a manifold of negative curvature II*, J. Differential Geom. **14** (1979), 609–620, [doi:10.4310/jdg/1214435241](https://doi.org/10.4310/jdg/1214435241).
