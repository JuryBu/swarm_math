# Nonintegral curvature exponents near the quaternionic Heisenberg group

**Abstract.** We consider the real-parameter extension of the brackets used by Ye Zhang to separate the curvature exponent of an ideal Carnot group from its infinitesimal lower bound. At the H-type parameter the curvature exponent is 13. We show that it is continuous on a one-sided neighborhood of this parameter and strictly greater than 13 at every other point of that neighborhood. Consequently, all sufficiently small nontrivial deformations in this direction have curvature exponent strictly between 13 and 14. The argument does not determine their cut times. Its two ingredients are a transverse crossing at the H-type conjugate locus and a first variation of the straight-geodesic Jacobian.

## 1. The groups and the statement

Let the orthogonal layers be $V=\mathbb R\oplus\mathbb R^3$ and $Z=\mathbb R^3$ with their Euclidean metrics. For $0<a\leq1$, put
\[
 [(b,q),(c,p)]_a=bp-cq+a\,q\times p,\qquad [V,Z]=[Z,Z]=0 .
\]
Use the group law $X*Y=X+Y+[X,Y]_a/2$, the horizontal metric on $V$, and Lebesgue (Haar) measure. Denote the resulting sub-Riemannian group by $G_a$. At $a=1/k$ these are exactly the brackets in Zhang [Z, §3]. For $v\in Z$, dualized by its Euclidean metric, the skew operator characterized by $\langle J_v x,y\rangle=\langle v,[x,y]_a\rangle$ is
\[
 J_v(b,q)=(-v\cdot q,\ b v+a\,v\times q).
\]
It acts on $\mathbb R\oplus\mathbb R v$ as a rotation generator of frequency $|v|$ and on $0\oplus v^\perp$ as one of frequency $a|v|$. In particular $G_a$ is Métivier, hence ideal, for $a>0$; $\|J_v\|=|v|$. At $a=1$ it is H-type. Set $n=\dim(V\oplus Z)=7$, $Q=\dim V+2\dim Z=10$, $M=2Q-n=13$.

**Theorem.** There exists $\delta>0$ such that $a\mapsto N_{\rm CE}(G_a)$ is continuous on $[1-\delta,1]$, equals 13 at $1$, and belongs to $(13,14)$ on $[1-\delta,1)$. In particular, nonintegral curvature exponents occur on step-two sub-Riemannian Carnot groups, as predicted by [Z, Conjecture 18]. The image contains a nondegenerate interval with left endpoint 13.

Here $N_{\rm CE}$ is the least $N$ for which geodesic contraction from any basepoint by a factor $s$ gives every set of positive finite measure at least $s^N$ times its original measure, for all $0\le s\le1$. The definition uses the unique minimizing geodesic off a negligible set. It suffices to take the identity as basepoint. Finiteness in step two is due to Badreddine and Rifford [BdR, Theorem 1.4]; the sharp H-type value $M$ is due to Barilari and Rizzi [BR, Theorem 3]. This is a statement about left-invariant inner products and Haar measure on genuine step-two Carnot groups (constant-rank horizontal distributions), distinct from nonintegral exponents realized by non-Euclidean horizontal norms on the Heisenberg group [BMRT, Theorems 1.1–1.2] and by real-analytic rank-varying Grushin structures [AB, Theorem 1.2].

## 2. A radial objective, with both scalings distinguished

Write $E_a(\xi,v)$ for the time-one normal exponential from the identity, not the Lie group exponential. For an initial covector $(\xi,v)$ the time-$t$ endpoint $E^t_a$ is $E_a(t\xi,tv)$. In canonical cotangent coordinates $(x,z;p,v)$ the Hamiltonian is $|p+J_vx/2|^2/2$. Thus
\[
 x'(s)=e^{sJ_v}\xi,\qquad z'(s)=[x(s),x'(s)]_a/2,\qquad x(0)=z(0)=0.
 \tag{1}
\]
The maps and all their first variations are smooth (indeed analytic) in the variables and the parameter. Set $j_a(\xi,v)=|\det dE_a(\xi,v)|$. Near a nonzero determinant it is smooth. From (1), scaling $\xi$ by $c>0$ multiplies $x$ by $c$ and $z$ by $c^2$; the chain rule gives $j_a(c\xi,v)=c^{2\dim Z}j_a(\xi,v)$. Therefore
\[
 |\det d_{(\xi,v)}E^t_a|=t^n j_a(t\xi,tv)=t^M j_a(\xi,tv). \tag{2}
\]
The domain $\mathcal D_a$ consists of the covectors giving a unique minimizing geodesic at time one and having no singular exponential differential anywhere in $(0,1]$ along that ray. Its exponential image has full measure for step-two groups [NZ, Definitions 1.1–1.2 and following paragraph]. On this domain, [NZ, Proposition 5.1(ii),(iii)] is precisely
\[
 s^M j_a(\xi,sv)\ \ge\ s^N j_a(\xi,v),\qquad 0<s<1.\tag{3}
\]
Indeed the change of variables is the composition of the inverse exponential, scalar multiplication by $s$ on the whole covector, and the exponential. Its determinant is $s^n j_a(s\xi,sv)/j_a(\xi,v)$; localization on open subsets gives necessity and integration gives sufficiency. In particular the finite-scale exponent is the **supremum** of $M+\log(j_a(\xi,sv)/j_a(\xi,v))/\log s$, not the negative of this expression. The homothetic rays are star-shaped in the injectivity domain [NZ, Lemma 3.2]. Taking $s\uparrow1$ in (3), and conversely integrating the radial logarithmic derivative between $s$ and $1$, yields the objective
\[
 F_a(\xi,u,t)
 =M+t\partial_t\log j_a(\xi,tu)
 =t\partial_t\log|\det B_a(\xi,u,t)|,\qquad
 B_a=d_{(\xi,v)}E^t_a|_{(\xi,u)}.\tag{4}
\]
Here $|\xi|=|u|=1$, $t>0$, and we take only admissible times, i.e. $(t\xi,tu)\in\mathcal D_a$; the differential $B_a=d_{(\xi,v)}E_a^t|_{(\xi,u)}$ differentiates the time-$t$ endpoint with respect to all seven ambient initial covector coordinates $(\xi,v)\in V\oplus Z$ at fixed time $t$ and then evaluates at $(\xi,u)$ (not restricted to sphere tangents). The two normalizations lose nothing: rescaling the horizontal covector is a Carnot dilation, preserving optimality, uniqueness and differential rank; $u$ is the direction of the vertical covector and $t$ its length in the time-one interpretation. At zero vertical covector the objective is $M$. Thus the supremum of (4), including this latter value, is exactly $N_{\rm CE}$. We will compactify at $t=0$, but never define a logarithm at a conjugate endpoint.

## 3. The horizontal ray detects strict increase

Put $\Gamma(\xi)_{ij}=\langle J_{e_i}\xi,J_{e_j}\xi\rangle$ for an orthonormal central basis. At $v=0$ the endpoint differential is block triangular with diagonal $I$ and $\Gamma(\xi)/12$. Indeed the horizontal path begins $s\xi+s^2J_v\xi/2+O(|v|^2)$, so the center endpoint begins $[\xi,J_v\xi]_a/12+O(|v|^2)$ by (1). If $\xi=(b,q)$ then
\[
 \Gamma(\xi)=(b^2+a^2|q|^2)I+(1-a^2)qq^{\mathsf T},\qquad
 j_a(\xi,0)=12^{-3}|\xi|^2(b^2+a^2|q|^2)^2.\tag{5}
\]
In particular (4) extends smoothly in $t$ to $F_a(\xi,u,0)=M$, uniformly near $a=1$ on unit directions.

Reversing the normal arc and translating its terminal point to the identity gives
$E_a(-e^{J_v}\xi,-v)=E_a(\xi,v)^{-1}$. The input change has absolute determinant one (a block-triangular derivative with orthogonal diagonal blocks); inversion in exponential group coordinates also has absolute determinant one. The map $\xi\mapsto-\xi$ changes only the sign of the horizontal endpoint, so the absolute determinant is even in $\xi$. Consequently $j_a(\xi,v)=j_a(e^{J_v}\xi,-v)$. Differentiation at zero gives
\[
 \partial_t\log j_a(\xi,tu)|_{t=0}
 =\tfrac12 D_\xi\log j_a(\xi,0)[J_u\xi]
 =\frac{2b(a^2-1)(u\cdot q)}{b^2+a^2|q|^2}.\tag{6}
\]
For $\xi=(1,e_1)/\sqrt2$ and $u=-e_1$, (6) is $2(1-a^2)/(1+a^2)>0$ if $a<1$. Thus sufficiently small positive times have $F_a>M$; they are admissible, as verified next. This first-order term depends on the horizontal direction; the spectrum of $J_v$ alone does not give it.

**An interior minimizing range.** For fixed unit $u$, let $x$ solve (1) on $[0,t]$, and let $x+h$ be the horizontal projection of any finite-energy competitor with the same endpoints in the group. Thus $h(0)=h(t)=0$. Equality of center endpoints gives $\int([h,x']+[h,h']/2)=0$ by integration by parts. Since $x''=J_u x'$, the energy difference equals
\[
 \tfrac12\int_0^t (|h'|^2-\langle J_u h,h'\rangle)\,ds .
\]
Indeed the cross term of horizontal energy is $\int\langle x',h'\rangle=\int\langle u,[h,x']\rangle$. As $h$ is periodic at the endpoints, the periodic Wirtinger inequality gives $\|h-\bar h\|_2\le t\|h'\|_2/(2\pi)$. Subtract $\bar h$ from $h$ in the skew integral, which leaves it unchanged. The energy difference is thus at least $(1-t/(2\pi))\|h'\|_2^2/2$. In particular the given curve is the unique energy minimizer, equivalently the unique constant-speed length minimizer, whenever $t<2\pi$. Nondegeneracy for short times follows from (2),(5). For every $a<1$ this proves $N_{\rm CE}(G_a)>13$. We do not infer nonsingularity solely from unique minimization.

## 4. The first H-type crossing

Write $T=2\pi$. For $a=1$, (1) and $J_v^2=-r^2I$, $r=|v|>0$, give
\[
 x(t)=\frac{\sin(rt)}r\xi+\frac{1-\cos(rt)}{r^2}J_v\xi,
 \qquad
 z(t)=\frac{rt-\sin(rt)}{2r^3}|\xi|^2v .\tag{7}
\]
These also follow from [BR, Lemma 16]; (7) uses the sign of (1). For $|v|=1$, the full domain $0<t<T$ is regular and minimizing [BR, Lemmas 20 and 22]. Fix unit directions $(\xi,u)$. Differentiate (7) in $(\xi,v)$ at $(\xi,u,T)$ and write $(h,w)$ for the variation, $p=u\cdot w$. One obtains
\[
 \delta x=T p\xi,\qquad
 \delta z=T(\xi\cdot h)u+\tfrac T2 |\xi|^2(w-pu)-T|\xi|^2p u.\tag{8}
\]
It follows first from $\delta x=0$ that $p=0$, then from the transverse and parallel parts of $\delta z=0$ that $w=0$, $h\perp\xi$. The kernel has dimension three. In these kernel directions the variation of terminal canonical momentum is $(h,0)$: $p_x=x'-J_u x/2$, and at one period $x=0$, $x'=\xi$, $\delta x=0$, $\delta x'=h$. In particular, all kernel momenta are horizontal, a special property that need not hold at arbitrary sub-Riemannian conjugate times.

We give a local factorization including perturbations of $a,\xi,u,t$. Let $Y=V\oplus Z$ be the base-coordinate space and use its fixed Euclidean pairing to identify its dual. Freeze at the above reference directions the subspace $K=\{(h,0):h\perp\xi\}\subset Y$ and put $D=K^\perp$. Let $(X,P)$ denote the terminal position and momentum variations as linear maps of the initial covector variation, so $X=B_a$. Their joint image $L$ is Lagrangian: it is the differential of the Hamiltonian flow applied to the vertical fiber. In canonical coordinates that flow is symplectic, so the joint map has rank $n$ and $X^\mathsf TP=P^\mathsf TX$. At the reference point $P(\ker X)=K$ by (8); hence $\operatorname{im}X=D$ by isotropy and rank. The mixed projection
\[
 H=(P_K,X_D):\mathbb R^n\longrightarrow K\oplus D
\]
is invertible there: $X_D=0$ implies $X=0$, and subsequently $P_K=0$ implies $P=0$. It remains invertible nearby. In these mixed coordinates write $X_K=C P_K+L_1 X_D$. Isotropy restricted to $X_D=0$ says $C=C^\mathsf T$. In oriented orthonormal coordinates, up to a fixed sign,
\[
 \det B_a=(\det H)\det C.\tag{9}
\]
At the reference point, $C=0$ and $\partial_t C=I_K$. For the second assertion, hold the mixed coordinates equal to $(k,0)$ and differentiate. Changing the initial variation as $H$ varies contributes only a vector in $\operatorname{im}X=D$ to the derivative of $X$, hence zero to its $K$ projection. For the fixed initial kernel variation with terminal values $(0,k)$, the position variational equation gives $\delta\dot X=H_{pp}^{\rm ham} k$. At $x=0$, the momentum Hessian of the Hamiltonian is the orthogonal projection onto $V$. It fixes $k\in K$. Thus the derivative really is the identity, not just a statement about a zero of the scalar determinant. Throughout a smaller product neighborhood, $\partial_t C\succeq I_K/2$ and $\partial_t\log|\det H|$ is bounded.

Here is the consequence that handles the moving cut boundary. Choose $\eta>0$ sufficiently small that the chart and derivative bound hold around the reference arc on $[T-\eta,T+\eta]$. At the reference directions the symmetric matrices at the two ends are negative and positive definite, respectively; these signs persist for nearby $(a,\xi,u)$. A zero of $\det C$ therefore occurs in the interval for each such triple. By (9) no time beyond this zero is admissible, by the very definition of $\mathcal D_a$ (in particular no claim about the precise cut time is involved). At an admissible time *in* the interval $C$ must be negative definite: its eigenvalues start negative and cannot change sign before a singularity. Hence
\[
 \partial_t\log|\det B_a|
 =\partial_t\log|\det H|+\operatorname{tr}(C^{-1}\partial_t C)
 \le O(1)-\frac{1}{2\|C\|}.\tag{10}
\]
This uses $-C^{-1}$ positive definite and the usual trace inequality; it does not require commuting matrices. Along any sequence approaching the reference point through admissible times, the last member tends to $-\infty$.

## 5. Compact maximization and conclusion

The preceding chart is local at each pair of unit directions; the direction spheres are compact. For clarity, take any sequence $a_j\to1$ and pairs of unit directions, pass to convergent direction subsequences, and apply the chart at their limit. For any sufficiently small fixed $\eta>0$, each of these geodesics has a singularity by $T+\eta$ for all sufficiently large $j$. Consequently any associated sequence of admissible times has $\limsup t_j\le T$ (in particular it is bounded). If $t_j\to T$, (10) gives $F_{a_j}\to-\infty$. If $t_j\to0$, (5) gives $F_{a_j}\to M$. If $t_j\to t_*\in(0,T)$, (7) and regularity give convergence to $F_1(\xi_*,u_*,t_*)\le M$ by the H-type sharp MCP. These three cases by themselves prove $\limsup_{a\to1^-}N_{\rm CE}(G_a)\le M$ and give the strict sandwich together with §3.

For continuity on a full one-sided neighborhood, note the stronger uniform consequence: there are $\eta,\delta_0>0$ such that **every** admissible time $t\ge T-\eta$ for $1-\delta_0\le a\le1$ has $F_a<M-1$. Otherwise there would be $a_j\to1$, admissible $t_j\ge T-1/j$ and $F_{a_j}\ge M-1$, contradicting the two conclusions at the cut just obtained. Choose $\eta<T$. On the compact direction-time set $S(V)\times S(Z)\times[0,T-\eta]$, $j_1(\xi,tu)$ is bounded below by a positive constant by (5),(7) and [BR, Lemma 20]. Shrinking $\delta_0$ preserves this bound up to a factor of two. For $0<t\le T-\eta$, (2) is nonsingular along the entire preceding subarc, and the Wirtinger estimate in §3 proves uniqueness. These times are therefore all admissible. It follows that throughout the shrunk neighborhood $N_{\rm CE}$ is exactly the maximum of the continuous function $F_a$ on that same compact set, using its extension $M$ at $0$. Uniform continuity makes this maximum continuous in $a$. Since its value at $1$ is 13 and it is strictly larger to the left, we may shrink once more to get the asserted upper bound 14; the interval assertion follows from the intermediate value theorem. This proves the theorem.

The theorem is local at the H-type parameter. It gives neither a numerical deformation threshold nor continuity throughout the Métivier locus, nor any continuity statement at Zhang's nonideal star-graph limit $a=0$. No numerical maximization or rational approximation to a cut time is used.

## References

- [Z] Y. Zhang, *On the lower bound of the curvature exponent on step-two Carnot groups*, Proc. Amer. Math. Soc. **153** (2025), 4437–4446. [Fixed preprint](https://arxiv.org/abs/2504.20005v3); [published article](https://doi.org/10.1090/proc/17314).
- [NZ] S. Nicolussi Golo and Y. Zhang, *Curvature exponent and geodesic dimension on Sard-regular Carnot groups*, Anal. Geom. Metr. Spaces **12** (2024), 20240004. [Definitions 1.1–1.2, Lemma 3.2, Propositions 3.8 and 5.1](https://arxiv.org/pdf/2308.15811v2).
- [BR] D. Barilari and L. Rizzi, *Sharp measure contraction property for generalized H-type Carnot groups*, Commun. Contemp. Math. **20** (2018), 1750081. [Theorem 3 and Lemmas 16, 20 and 22](https://arxiv.org/pdf/1702.04401).
- [BdR] Z. Badreddine and L. Rifford, *Measure contraction properties for two-step analytic sub-Riemannian structures and Lipschitz Carnot groups*, Ann. Inst. Fourier **70** (2020), 2303–2330. [Theorem 1.4; Proposition 2.5](https://doi.org/10.5802/aif.3362).
- L. Rifford, *Ricci curvatures in Carnot groups*, Math. Control Relat. Fields **3** (2013), 467–487 (negligible cut loci, Proposition 15); L. Rizzi, *Measure contraction properties of Carnot groups*, Calc. Var. PDE **55** (2016), article 60 (corank-one synthesis and sharp exponent, [preprint](https://arxiv.org/abs/1510.05960)).
- N. Juillet, *Geometric inequalities and generalized Ricci bounds in the Heisenberg group*, IMRN (2009), 2347–2373 (sharp classical Heisenberg case).
- A. Agrachev, D. Barilari and U. Boscain, *A Comprehensive Introduction to Sub-Riemannian Geometry*, Cambridge, 2020 (normal Hamiltonian flow and conjugate points); A. Agrachev, D. Barilari and L. Rizzi, *Curvature: a variational approach*, Mem. Amer. Math. Soc. **256** (2018), no. 1225 (geodesic dimension and geodesic growth, distinct from the global supremum (4)).
- [BMRT] S. Borza, M. Magnabosco, T. Rossi and K. Tashiro, *Measure contraction property and curvature-dimension condition on sub-Finsler Heisenberg groups*, SIAM J. Math. Anal. **57** (2025), [arXiv:2407.14619](https://arxiv.org/abs/2407.14619), [doi:10.1137/24M1690692](https://doi.org/10.1137/24M1690692) (nonintegral exponents for non-Euclidean horizontal norms).
- [AB] M. Albert and S. Borza, *Curvature exponent of Grushin spaces*, [arXiv:2609.10208v1](https://arxiv.org/abs/2609.10208v1) (2026), Theorem 1.2 (nonintegral exponents for real-analytic rank-varying Grushin structures).
