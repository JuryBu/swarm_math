# A subunit exponent for the Bach-flat Schouten inequality

## Abstract

On a closed Bach-flat manifold of nonnegative scalar curvature and constant positive second Schouten curvature, the integral inequality of dos Santos and Santos holds for every $p\ge 1-(2^{22}n)^{-1}$. This answers the existence question in their Remark 4.1. The exponent is sufficient, not asserted optimal. A weighted Cotton integration by parts supplies coercivity in the directions in which the original scalar multiplier degenerates. Its cost is paid by a fourth-moment deficit in the algebraic Weyl estimate. For nonconstant periodic round-fiber examples in every dimension at least five the exact transition is $p=1/2$: below it the inequality reverses strictly, and at it there are additional equality metrics. In the proved upper range the non-Einstein equality metrics are precisely compact quotients of the round cylinder; a global circle-product covering need not exist.

## 1. Statement and conventions

All manifolds are smooth, connected, compact without boundary; integrals use Riemannian volume. Use the convention of [1], in particular $S={\rm Ric}-Rg/[2(n-1)]$, **without** division by $n-2$. Put $s={\rm tr}S$, $b_2=\sigma_2(S)=(s^2-|S|^2)/2$ (the second elementary symmetric function of the eigenvalues of this unscaled $S$, differing by $(n-2)^2$ from $\sigma_2(S/(n-2))$), $E=S-sg/n$, $z=|E|$, $u=z^2$, $P=sg-S$, $a=(n-1)/n$, $c^2=(n-2)/(2(n-1))$, $c>0$. Write
\[
 F=2\sqrt{u+2b_2}-(n-2)z-\sqrt{2(n-2)^3/n}\,|W|.
\]
The quantity of interest is $I_p=\int u^pF$.

**Theorem.** Let $n\ge3$, $s\ge0$, $b_2>0$ constant, and let the Bach tensor vanish in the convention of [1]. Then $I_p\le0$ for $p\ge 1-1/(2^{22}n)$. In this range equality holds precisely when $g$ is Einstein or $n\ge5$ and its Riemannian universal cover is $\mathbb R\times\mathbb S^{n-1}(\kappa)$ with the product metric, $\kappa>0$. In dimension three all these metrics are Einstein, so $I_p=0$ for every $p>0$.

For every $n\ge5$ there is a smooth nonconstant warped metric under the same hypotheses with $I_p>0$ for *all* $0<p<1/2$, $I_{1/2}=0$, and $I_p<0$ for all $p>1/2$. Also $I_0>0$ on a round sphere, with the ordinary unweighted convention. In dimensions at least five the general case from $1/2$ up to the proved interval is not settled here. In dimension four the theorem gives the upper interval, not a lower counterexample for positive exponents. The extension below one is uniform over metrics at each fixed dimension; the displayed interval is not independent of dimension.

## 2. Two divergence identities

In an orthonormal frame take $C_{ijk}=\nabla_i S_{jk}-\nabla_j S_{ik}$, $W_{ijkl}=g(W(e_i,e_j)e_k,e_l)$, and $B_{jk}=(\nabla_i C_{ijk}+W_{ijlk}S_{il})/(n-2)$; the last contraction is $g(\sum_i W(e_i,e_j)S(e_i),e_k)$, i.e. $\sum_{i,l} W_{ijlk} S_{il}$. Write $V=\sum W_{ijkl}E_{ik}E_{jl}$. Contracted Bianchi gives $\operatorname{div}S=ds$, so $C_{ijj}=0$ after summation and $\operatorname{div}P=0$. Bach-flatness gives, for any smooth scalar $l$,
\[
 \int l V=\int \tfrac12 l|C|^2+\int (\nabla_i l) C_{ijk} E_{jk}. \tag{1}
\]
Indeed integrate the divergence of $C$ against $lE$; its contraction with $\nabla E$ is $|C|^2/2$, by antisymmetry and the zero trace.

Set $G=|\nabla S|^2-|ds|^2$ and $D=(n\,\mathrm{tr}(E^3)+2su)/(n-2)$. The second identity is
\[
 \square s=G+D-2V,\qquad \square=\operatorname{div}(P\nabla\cdot). \tag{2}
\]
For clarity, at a point diagonalize $S$, with eigenvalues $d_i$. Commuting derivatives in $\nabla_i\nabla_j S_{ik}$ contributes to $S_{jk}\Delta S_{jk}$ the sum $\sum_{i<j}K_{ij}(d_i-d_j)^2$: the two commutator slots contribute $\sum_{i,j}K_{ij}(d_j^2-d_i d_j)$, where the sphere has positive $K_{ij}=R_{ijij}$. The other two terms are $\langle S,\nabla^2s\rangle$ and $S_{jk}\nabla_i C_{ijk}=-V$. In the sectional sum, $K_{ij}=W_{ijij}+(d_i+d_j)/(n-2)$ for $i\ne j$. Weyl trace-freeness gives another $-V$; the remaining numerator is $n\sum d_i^3-s\sum d_i^2=n\operatorname{tr}(E^3)+2su$. Finally apply $\Delta/2$ to $s^2-|S|^2=2b_2$ and use $P=sg-S$. This proves (2), including both Weyl contributions. These are the conventions and identity of [1, §§2–3, Corollary 2.2].

The exact scalar coupling is $u+2b_2=as^2$, in particular $s>0$, $ds=du/(2as)$. Thus $\square u=2as\,\square s+2aP(ds,ds)$. Before estimation the gradient terms are $2asG+2aP(ds,ds)$. In the source the test $f=(u+\epsilon)^{p-1}/\sqrt{u+2b_2}$ already cancels the second term against the denominator derivative; $f'+f/[2(u+2b_2)]=(p-1)f/(u+\epsilon)$. This is precisely the threshold in [1, printed PDF (3.8) and (4.6)–(4.7) (numbered (3.11) and (4.8), (4.10) in the arXiv HTML version, with printed conclusion (4.10))], not a new unused positive term. Below we test (2) directly.

## 3. The fourth moment pays for a Cotton multiplier

The orthogonal projection behind the Weyl estimate—including the exact fourth-moment deficit identity prior to dropping the fourth-moment term—already appears in Huisken [3, proof of Lemma 3.4, pp. 54–55]. What is new here is using that retained shape-dependent deficit $L = c^2 - d\gamma$ to pay for a shape-weighted Cotton multiplier rather than discarding it for the uniform bound.

At $z>0$ let $e=E/z$, with eigenvalues $t_i$ and $\sum t_i=0,\ \sum t_i^2=1$. Put $\gamma=|e^2-I/n|^2=\sum t_i^4-1/n\in[0,1]$ and $d=n/[2(n-2)]$. Then
\[
 |V|\le z^2|W|\sqrt{c^2-d\gamma},\qquad (2+\lambda\gamma)|V|\le 2c z^2|W| \quad(0\le\lambda\le1). \tag{3}
\]
Indeed, $w_{ij}=W_{ijij}$ is symmetric, zero on the diagonal, with zero row sums. Also $4\sum_{i<j}w_{ij}^2\le |W|^2$. Subtract from $t_i t_j$ on unordered pairs the array $b_i+b_j$, where $(n-2)b_i=-t_i^2+1/[2(n-1)]$. The residual has zero row sums and is orthogonal to all arrays of this additive form. The original squared norm is $(1-\sum t_i^4)/2$, the removed squared norm is $\sum b_i(-t_i^2)$, so the residual squared norm is $c^2-d\gamma$. Apply Cauchy–Schwarz to $V=2u\sum_{i<j}w_{ij}t_it_j$. Since $d/c^2=n(n-1)/(n-2)^2\ge1$, the inequality $\sqrt{1-h}\le1-h/2$ proves (3).

Also $\mathrm{tr}(e^3)\ge-(n-2)/\sqrt{n(n-1)}$. To see this, multipliers on the centered unit sphere show that at each extremum all eigenvalues solve a single quadratic. Exactly two distinct values occur. For multiplicities $m,n-m$ the absolute cubic sum is $|n-2m|/\sqrt{nm(n-m)}$; its square equals $n/[m(n-m)]-4/n$, maximal at $m=1,n-1$. Thus equality requires one simple negative eigenvalue and $n-1$ equal positive eigenvalues at the lower extreme. We obtain
\[
 D-(2+\lambda\gamma)V \ \ge\ \frac{uF}{(n-2)\sqrt a}. \tag{4}
\]

## 4. First derivative control

On $z>0$ put $v=\nabla z$, $k=z/s=\sqrt a\,x$, $0<x<1$, and $H_i=\nabla_i E-v_i e=z\nabla_i e$. These tensors are trace-free and orthogonal to $e$ in their last two slots. Since $ds=(k/a)v$,
\[
 G=|H|^2+(1-x^2)|v|^2,\quad
 Q=P(v,v)/(as)=\sum_i(1-xy_i)v_i^2,\quad y_i=t_i/\sqrt a. \tag{5}
\]
Cauchy–Schwarz on the other $n-1$ eigenvalues gives $t_i^2\le a$, hence $P>0$. Since $\operatorname{div}E=a\,ds=k v$, the contraction $\sum_jH_{jji}$ equals $((kI-e)v)_i$; its squared norm is at most $n|H|^2$. Define $T=e+kI/(n-1)$; for a symmetric endomorphism $T$ let $(v\wedge T)_{ijk}=v_iT_{jk}-v_jT_{ik}$. Then
\[
 C=v\wedge T+\operatorname{alt} H,\qquad |\operatorname{alt}H|\le2|H|. \tag{6}
\]
In particular $z|\nabla\gamma|\le4\sqrt\gamma |H|$ by differentiating the squared norm defining $\gamma$ and using $\|e\|_{\rm op}\le1$.

We claim, with $K=1024n$, that
\[
 Q\le K(G+\gamma |C|^2). \tag{7}
\]
In the eigenbasis, the coefficient of $v_i^2$ in $|v\wedge T|^2/2$ is
\[
 U_i=\sum_{j\ne i}(t_j+k/(n-1))^2
 =1-y_i^2+(x-y_i)^2/n.
\]
This follows by subtracting the mean of the $n-1$ terms. Since $2(1-xy)=1-x^2+1-y^2+(x-y)^2$, (6) gives $Q\le(1-x^2)|v|^2/2+(n/4)|v\wedge T|^2\le 2nG+(n/2)|C|^2$. This suffices when $\gamma\ge1/64$. Otherwise every $y_i\le7/8$: indeed $y_i>7/8$ would imply $t_i^2-1/n>a(7/8)^2-1/n\ge (2/3)(7/8)^2-1/3>1/8$. If $x\le15/16$ then $Q\le32(1-x^2)|v|^2$. If $x>15/16$, every $x-y_i>1/16$; hence $Q\le(512/a)|(kI-e)v|^2\le768n|H|^2$. This proves (7).

There is also a useful trace cancellation:
\[
 2|v_i C_{ijk} e_{jk}|=|\langle C,v\wedge T\rangle|
 \le |C|(|C|+2|H|). \tag{8}
\]
Replacing $e$ by $T$ costs nothing because $C$ is trace-free. Merely bounding the left side by $2|v||C|$ would lose the control needed near $x=1$.

## 5. Integration and the zero set

Write $p=1-\delta$, $0\le\delta\le\lambda/(16K)$, $\lambda=1/256$, $h=(u+\epsilon)^{-\delta}$, $\theta=u/(u+\epsilon)$. Integrating (2) against $h$ yields
\[
 0=\int h\,[G-2\delta\theta Q+D-2V].
\]
Add $\lambda$ times the zero identity obtained by moving the left side of (1) to the right with $l=h\gamma$. The result is
\[
 0=\int h\,[D-(2+\lambda\gamma)V+J],\quad
 J=G-2\delta\theta Q+\tfrac{\lambda}{2}\gamma|C|^2+
 \lambda z C_{ijk}e_{jk}\nabla_i\gamma
 -2\lambda\delta\theta\gamma C_{ijk}v_i e_{jk}. \tag{9}
\]
For fixed $\epsilon$, the use of the shape $e$ at its singular set in (9) is justified as follows. Apply (1) with the additional smooth cutoff $\chi(z/\eta)$ equal to zero for $z\le\eta$, one for $z\ge2\eta$, with bounded derivative. The differentiations of the cutoff cost at most a fixed multiple of $h |C| |\nabla E|\,1_{0<z<2\eta}$, integrable and tending to zero. All other differentiated terms have integrable bounds independent of $\eta$ for fixed $\epsilon$, by the bound on $z\nabla\gamma$ and $|v|\le|\nabla E|$. Almost everywhere on $E=0$ one has $\nabla E=0$: in each local frame the zero set where a component has nonzero differential is locally a smooth hypersurface, hence null by countable covering. Thus $ds,C,G$ vanish there almost everywhere. Set the other gradient expressions to zero there; the integral identity follows by dominated convergence.

The penultimate term in $J$ costs at most $4\lambda\sqrt\gamma|H||C|\le(\lambda/8)\gamma|C|^2+32\lambda|H|^2$. By (8) the last costs at most $2\lambda\delta\gamma|C|^2+\lambda\delta|H|^2$. Since $\delta\le1/16$, $32\lambda+\lambda\delta<1/2$, equations (5), (7) yield
\[
 J\ge \tfrac12G+\tfrac\lambda4\gamma|C|^2-2\delta Q
 \ge \tfrac14 G+\tfrac\lambda8\gamma|C|^2. \tag{10}
\]
This is a uniform nonnegative quadratic form, not an inference from finite-dimensional samples.

By (4), (9) and (10), $\int huF\le0$. Since $0\le uh\le u^{1-\delta}$ and $F$ is bounded, dominated convergence proves the desired inequality. There is no illicit passage to the limit in a difference of singular energies. In fact (9)–(10) give $\sup_{0<\epsilon<1}\int hG<\infty$. Compactness gives $\sup x<1$ (extend $x=0$ at zeros), so Fatou on $z>0$ also gives integrability of $u^{p-1}|v|^2=\tfrac14 u^{p-2}|du|^2$. The milder weight $u^{p-1}|du|^2$ is integrable as well. For $p>1$, use (2) with $h=(u+\epsilon)^{p-1}$ and no Cotton multiplier. The energy is $G+2(p-1)\theta Q\ge G$; bounded convergence for $huF$ gives the same inequality.

If $I_p=0$, Fatou or localization on compact subsets of $z>0$ in these estimates gives $G=0$ there. Since $x<1$, $\nabla E=0$ there. A connected component of $\{z>0\}$ therefore has constant $z>0$; by continuity it is closed as well as open. Connectedness gives either $E=0$ or $z>0$ constant and $E,S$ parallel everywhere. In the latter case (2) says $D=2V$. The original bounds $D-2V\ge uF/[(n-2)\sqrt a]$ and $I_p=0$ force equality pointwise, in both the cubic and Weyl estimates. The cubic equality gives $E=\alpha I+\beta w\otimes w$ for a unit vector $w$. Trace-freeness and antisymmetry of Weyl give $V=0$; saturation $V=c|W|u$ then gives $W=0$.

The two parallel Ricci eigendistributions have dimensions $1,n-1$. On the complete simply connected cover the parallel line has a global parallel unit field: parallel transport on a metric real line has discrete structure group and hence is locally flat; simple connectivity removes holonomy. Its dual is closed and equals $dt$; its complete flow consists of isometries and raises $t$ at unit speed. Flow from $t=0$ therefore gives a global isometric product. Its orthogonal factor is complete and simply connected. The Schouten decomposition with $W=0$ gives the same sectional curvature on each orthogonal two-plane, constant since $S$ is parallel; positive scalar curvature forces it positive. The simply connected complete space form is round. Conversely on such a product the Schouten eigenvalues are $-A,A,\ldots,A$, $A=(n-2)\kappa/2$, so $b_2=(n-1)(n-4)A^2/2$, $u=4a A^2$, $W=0$, and $F=0$. Einstein metrics give $u=0$. For $n=3$, $W=0$ and the bracket is strictly positive, so the $p=1$ inequality itself forces $E=0$.

**A covering qualification.** [1, end of §4] states an isometric covering by a circle product. An infinite-order rotation $A_0$ of the round sphere, for example rotation of a fixed two-plane by $2\pi\sqrt2$, gives a compact quotient by the cyclic action $(t,q)\mapsto(t+1,A_0q)$ (compare the mapping-torus quotient mechanism of Derdziński [4] in dimension four). Note that since $A_0$ is isotopic to the identity, the underlying smooth manifold is even **diffeomorphic** to $S^1\times\mathbb S^{n-1}$; what fails is the existence of a finite **isometric** covering by a Riemannian product $S^1_L\times\mathbb S^{n-1}(\kappa)$. Any such compact product cover would correspond to a finite-index subgroup generated by a nonzero power of this screw motion. A lift of the covering isometry to the universal covers preserves the simple Ricci eigenline and its orthogonal distribution, hence has form $(\pm t+c,Uq)$, which cannot conjugate a nonidentity sphere rotation $A_0^L$ to the identity sphere component of a circle translation. The topological covering obstruction itself holds in every dimension $n\ge3$, whereas the positive curvature hypothesis $b_2 = (n-1)(n-4)A^2/2 > 0$ holds precisely for $n\ge5$ (for $n=3,4$ the cylinder has $b_2<0$ or $b_2=0$ and is not a positive-$b_2$ example). Thus the universal-cover formulation, not a finite untwisted isometric product cover, is the full classification.

## 6. A sharp model obstruction

Let $n\ge5$, $m=2^{-n}$. For $r>0$ write $b(r)=\sqrt{1+mr^{-n}}$, $V_0(r)=r^2 b(r)$. Solve $r'^2=1-V_0(r)$, $r''=-V_0'(r)/2$. In fact $V_0^2=r^4+m r^{4-n}$ tends to infinity at both ends and its derivative has the sign of $4r^n-(n-4)m$. Its unique minimum is below 1 since $V_0(1/2)^2=1/8$. Thus there are two simple turning radii. The time integral between them is finite (inverse square-root singularities); smooth ODE uniqueness at each turning point gives a nonconstant periodic solution by reflection. It has $r>0, |r'|<1$. Equip the period circle times the unit sphere with $dt^2+r^2g_{\mathbb S}$. These radial constant-$\sigma_2$ periodic profiles belong to the Delaunay classification of Chang–Han–Yang [2, first integral following Proposition 1 and Theorem 1, Case I.3(a)]: under the conformal cylinder change $r = e^{-\xi},\ dt = r\,d\tau$ (so $r' = -\xi_\tau$), their conserved mass constant aligns with $r^{n-4}(1-r'^2)^2 - r^n = r^n(b^2 - 1) = m$ ($d_0=1$). While the positive-mass periodic branch itself is classical from [2], what is established below is the exact sign transition of the weighted integral $I_p$ across $p = 1/2$ along every nonconstant periodic orbit.

The radial and tangential sectional curvatures are $c_0=-r''/r=b+rb'/2$, $b=(1-r'^2)/r^2$, respectively. For example $\nabla_X\partial_t=(r'/r)X$ for tangential $X$; the radial curvature is $-[(r'/r)'+(r'/r)^2]$ and the tangential Gauss equation gives $1/r^2-(r'/r)^2$. Set $H_0=b-c_0=nm r^{-n}/(4b)>0$. The two Schouten eigenvalues are $(n-2)(c_0-b/2)$ and $(n-2)b/2$ (the latter repeated $n-1$ times), reproducing all sectional curvatures and giving $W=0$. In fact the change $d\tau=dt/r$ exhibits a conformal round cylinder, itself conformal to flat punctured space by the radius $e^\tau$; alternatively the two Schouten eigenvalues satisfy the Codazzi relation $S_{\rm tan}'=(r'/r)(S_{\rm rad}-S_{\rm tan})$ since $rb'/2=c_0-b$ (here the prime on $S_{\rm tan}$ is in $t$). Thus $C=B=0$. Direct summation gives
\[
 b_2=\tfrac{(n-1)(n-2)^2}{8}\,[4bc_0+(n-4)b^2]
 =\tfrac{n(n-1)(n-2)^2}{8},\quad
 s=(n-2)(nb/2-H_0)>0.
\]
Here $H_0<nb/4$. Consequently $z=(n-2)\sqrt a H_0$ and $F=n(n-2)\sqrt a c_0$. Up to a positive factor $I_p$ is $\int r^{n-1}H_0^{2p}c_0\,dt$. The exact primitive is
\[
 r^{n-1}H_0 c_0=-\tfrac{nm}4\,\frac{r''}{1-r'^2}
 =-\tfrac{nm}4\,(\operatorname{arctanh}r')'.
\]
Integrating by parts on the period circle gives $(nm/4)(2p-1)\int H_0^{2p-2}(dH_0/dr)r'\operatorname{arctanh}(r')\,dt$. Since $d\log H_0/d\log r=-n+nmr^{-n}/[2(1+mr^{-n})]<0$, the last integral is strictly negative. This proves the exact sign change without any small-amplitude approximation.

The sign computation also covers every nonconstant periodic unit-round-fiber solution in these dimensions. For such a solution the sum of the Schouten eigenvalue pairs makes $D_0=4bc_0+(n-4)b^2$ a positive constant. The function $b=(1-r'^2)/r^2$ never vanishes and is positive at an extremum of $r$. Direct differentiation gives $r(b^2)'=(D_0-nb^2)r'$ (both primes now in the circle coordinate), so $b^2=d_0+mr^{-n}$ with $d_0=D_0/n>0$. The turning quantity is $r^4 b^2=d_0r^4+mr^{4-n}$. If $m\le0$ this is strictly increasing for $n\ge5$, whereas both distinct extrema of a nonconstant periodic radius would give value one. Thus $m>0$. All the preceding sign and primitive formulas persist with $1$ replaced by $d_0$ in $b^2$: in particular $H_0=nm r^{-n}/(4b)$ and $d\log H_0/d\log r=-n+nmr^{-n}/[2(d_0+mr^{-n})]<0$.

## 7. Why ordinary Kato is insufficient

Even the contracted Bianchi identity added to the scalar test does not by itself give a uniform positive margin. This is a statement about pointwise algebra, not a geometric counterexample. In a diagonal frame take unit $v=e_1^{\rm frame}$, $y_1=1-t,\ x=1-t^2$ with $0<t<1$ tending to zero. A centered unit eigenvalue vector with this first component $t_1=\sqrt a\,y_1$ exists: give the other components their required mean and a zero-sum vector of squared norm $1-y_1^2$. Prescribe $H_{j,j1}=H_{j,1j}=(k-t_1)/(n-1)$ for $j\ne1$, other entries zero. This meets symmetry, trace, orthogonality, scalar coupling and divergence constraints. Then $G=1-x^2+2a(x-y_1)^2/(n-1)=O(t^2)$, while $Q=1-xy_1\ge t$. Thus $G-2(1-p)Q$ need not be nonnegative for any fixed $p<1$. This sharp barrier for the unaugmented first-jet inequality neither realizes such a jet on a closed metric nor precludes improving the Cotton argument. Finally the round sphere disproves the unweighted endpoint: $E=W=0$, but $F=2\sqrt{2b_2}>0$. At positive $p$ the same metric has $I_p=0$.

For a fixed compact metric there is also an elementary, potentially stronger range without the Cotton test: $G\ge(1-X)Q$, where $X=\max z/(s\sqrt a)<1$, by (5) and $Q\le(1+x)|v|^2$. The scalar test alone therefore proves the inequality for $1-p\le (1-X)/2$ with $0<p\le1$. This metric-dependent observation is distinct from the uniform-in-the-metric interval in the theorem.

## References

[1] F. R. dos Santos and E. J. Santos, *An integral inequality for compact Bach-flat* $\mathcal A_2$*-manifolds*, [arXiv:2607.16552v2](https://arxiv.org/abs/2607.16552v2), 8 October 2026. In particular Theorem 1.1, Corollary 2.2, Proposition 3.1 and Remark 4.1.

[2] S.-Y. A. Chang, Z.-C. Han and P. Yang, *Classification of singular radial solutions to the* $\sigma_k$ *Yamabe equation on annular domains*, J. Differential Equations 216 (2005), 482–501, [doi:10.1016/j.jde.2005.05.005](https://doi.org/10.1016/j.jde.2005.05.005).

[3] G. Huisken, *Ricci deformation of the metric on a Riemannian manifold*, J. Differential Geom. 21 (1985), 47–62, [doi:10.4310/jdg/1214439463](https://doi.org/10.4310/jdg/1214439463).

[4] A. Derdziński, *Classification of certain compact Riemannian manifolds with harmonic curvature and non-parallel Ricci tensor*, Math. Z. 172 (1980), 273–280, [doi:10.1007/BF01215090](https://doi.org/10.1007/BF01215090).
