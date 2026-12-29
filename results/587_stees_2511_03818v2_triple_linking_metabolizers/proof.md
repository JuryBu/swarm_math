# A Triple Linking Obstruction on Every Metabolizer

## Abstract

Let $p$ be an odd prime. A split $2g$-dimensional linking space over $\mathbb{F}_p$ admits an alternating three-form nonzero on every maximal isotropic subspace (metabolizer / Lagrangian) precisely when $g \ge 4$. The eight-dimensional construction pulls back the real part of a determinant over $\mathbb{F}_{p^2}$ (the trace-determinant three-form of Draisma--Shaw) to an orthogonal sum with an anisotropic binary norm plane, equipped with a compatible split metric whose inverse on the dual six-space has no totally isotropic $\mathbb{F}_{p^2}$-line. Its obstruction reduces to one $\mathbb{F}_{p^2}$-valued quadratic equation (two scalar equations) and one $\mathbb{F}_p$-valued quadratic equation with no common nonzero solution. For $p = 3$, six signed Borromean insertions into an eight-component $\pm 3$-framed unlink realize the obstruction. This answers Question 4.4 of Stees affirmatively and obstructs bounding any oriented topological rational homology $4$-ball $W$ with $H_2(W;\mathbb{Z}) = 0$ (in particular, any ribbon rational homology ball). No conclusion about unrestricted rational homology balls with nontrivial $H_2(W;\mathbb{Z})$ is asserted.

## 1. Topology and Basis Conventions

Fix an oriented rational homology three-sphere $M$. Write $H = H_1(M;\mathbb{Z})$, $b = \lambda_2$, and use the torsion-linking convention of [4]. A metabolizer, or Lagrangian, is a subgroup $L = L^\perp$. If $H$ has odd prime exponent $p$, put $t = p$ in the Freedman--Krushkal invariant [1], let $\kappa(a/p) = a \bmod p$ on $(1/p)\mathbb{Z}/\mathbb{Z}$ (i.e., multiply a rational lift of the $\mathbb{Q}/\mathbb{Z}$ linking value by $p$ and reduce modulo $p$), and set $x^\lambda = \kappa(b(x,-)) \in H^1(M;\mathbb{F}_p)$. Note that on elementary abelian homology $H \cong \mathbb{F}_p^{2g}$, every subgroup is an $\mathbb{F}_p$-subspace, and $b(x,y) = 0$ if and only if $\kappa(b(x,y)) = 0$.

**Lemma 1 (signed realization).** For every odd prime $p$, every sequence $\epsilon_i = \pm 1$ ($1 \le i \le n$), and every alternating three-form $w$ in marked meridian coordinates $m_1,\ldots,m_n$, there is an algebraically split surgery link with framings $\epsilon_i p$ whose rational homology sphere $M$ satisfies
$$
 H = \mathbb{F}_p^n,\qquad \kappa b = \operatorname{diag}(\epsilon_1,\ldots,\epsilon_n),\qquad
 \kappa\lambda_3^{p}(x,y,z) = w(x,y,z)
$$
whenever $b(x,y) = b(x,z) = 0$. Its underlying link may be obtained by signed Borromean insertions into the $n$-component unlink. This is an equality on the domain of $\lambda_3^p$, not a redefinition outside that domain.

*Proof.* Write $\alpha_i$ for the cohomology basis dual to the meridians $m_i$. Under Niu's linking convention [4, Theorem 3.6], $b(m_i,m_j) = \epsilon_i\delta_{ij}/p$, whence $m_i^\lambda = \epsilon_i\alpha_i$. Niu's Theorem 3.3 [4] identifies $\kappa\lambda_3^p(x,y,z)$ with the triple cup product $\langle x^\lambda \smile y^\lambda \smile z^\lambda, [M] \rangle$.

Concretely, let $C$ be an oriented circle representing $x$ and choose a connected orientable once-bordered surface $\Sigma$ whose boundary covers $C$ with degree $p$, as in [1, §3; 4, Lemma 3.2]. Its fundamental class defines a relative class in $H_2(M,C;\mathbb{F}_p)$ whose boundary in $H_1(C;\mathbb{F}_p)$ is $p[C] = 0$. Exactness of the pair sequence together with $H_2(C;\mathbb{F}_p) = 0$ yields a unique absolute lift $s = [\bar\Sigma] \in H_2(M;\mathbb{F}_p)$. For any integral $1$-cycle $v$ transverse to $\Sigma$ and disjoint from $C$, the algebraic intersection $\bar\Sigma \cdot v$ equals $\kappa(b(x,v)) \in \mathbb{F}_p$ (obtained by multiplying a rational lift of $b(x,v)$ by $p$ and reducing modulo $p$); hence $\mathrm{PD}(s) = x^\lambda$. By the same linking formula and symmetry of $b$, on $\Sigma$ the mod-$p$ periods of the two cochains in [1, (3.5)] agree with the pullbacks of $y^\lambda$ and $z^\lambda$, and their symplectic-basis determinant sum is the relative cup pairing on $(\Sigma, \partial\Sigma)$. Since $y^\lambda|_C = 0$, $y^\lambda$ lifts to $H^1(M,C;\mathbb{F}_p)$; because $H^1(\Sigma,\partial\Sigma;\mathbb{F}_p) \to H^1(\Sigma;\mathbb{F}_p)$ is an isomorphism (a once-bordered connected surface has $\partial\Sigma = 0$ in $H_1(\Sigma)$), the pullback is the unique relative lift on $(\Sigma,\partial\Sigma)$. Naturality of the relative cup product paired with $s$ identifies the surface evaluation with $\langle x^\lambda \smile y^\lambda \smile z^\lambda, [M] \rangle$ without boundary correction. Multiplication by $\kappa$ cancels the $1/p$ factor, and odd characteristic renders the ambient triple cup alternating.

Prescribe cup coefficients $\tau_{ijk} = \epsilon_i\epsilon_j\epsilon_k w(m_i,m_j,m_k)$ for $1 \le i < j < k \le n$. Normalize a positive Brunnian Borromean three-strand pure string-link block so that it contributes cup coefficient $+1$ on its ordered triple (i.e., $s_\mu \bar\mu = +1$ in [4, §4]). Stack integer lifts of $\tau_{ijk}$ copies of such blocks (using inverse blocks for negative lifts) on the corresponding triples of an $n$-strand trivial string link, then close, preserving framings $\epsilon_i p$. All pairwise linking numbers vanish. Deleting any strand of a fixed triple trivializes every block missing that strand, while the blocks supported on that exact triple add in the integral length-three Milnor invariant: with vanishing pairwise linking, preferred longitudes lie in the second lower central series term, whose quotient modulo degree three is central and therefore additive under stacking and invariant under conjugation or abelianization-identity substitutions. Niu's Proposition 3.5 (the Turaev--Milnor surgery formula) identifies this mod-$p$ signed Milnor sum with $\langle \alpha_i \smile \alpha_j \smile \alpha_k, [M] \rangle$. Geometrically, preferred longitudes bound Seifert surfaces in the link exterior which cap off modulo $p$ inside disjoint filling solid tori (adding no mixed triple intersections) to represent classes dual to $\alpha_i$. Thus the $n$-strand extension of [4, §4] combined with [4, Theorem 3.6] yields $H = \mathbb{F}_p^n$, $\kappa b = \operatorname{diag}(\epsilon_i)$, and $\kappa\lambda_3^p(m_i,m_j,m_k) = \epsilon_i\epsilon_j\epsilon_k\tau_{ijk} = w(m_i,m_j,m_k)$. Because the diagonal integral surgery matrix has nonzero determinant $\pm p^n$, $M$ is a rational homology $3$-sphere. $\square$

## 2. An Eight-Dimensional Obstruction and Sharp Threshold

Let $k = \mathbb{F}_p$ ($p$ odd), $K = k(i)$ with $i^2 = d$ for a fixed nonsquare $d \in k^\times$, and write $\Re(a+ib) = a$, $\Im(a+ib) = b$, and $N(a+ib) = a^2 - db^2$. Set $U = K^3$ as a $6$-dimensional $k$-vector space, and identify its $k$-dual $U^*$ with $K^3$ via the nondegenerate conjugate evaluation pairing
$$
 \langle \ell, u \rangle = \Re\sum_{j=1}^3 \ell_j \overline{u_j}.
$$
In ordered real/imaginary bases $(1,0,0),(i,0,0),(0,1,0),(0,i,0),(0,0,1),(0,0,i)$ on both $U$ and $U^*$, this pairing has diagonal matrix
$$
 D = \operatorname{diag}(1, -d, 1, -d, 1, -d),
$$
since $\Re((a+ib)(x-iy)) = ax - dby$. If $W \subset U$ is a $K$-subspace and $\Re\sum_j \ell_j\overline{u_j} = 0$ on $W$, testing both $u$ and $iu$ forces $\sum_j \ell_j\overline{u_j} = 0$ on $W$; hence the annihilator $\mathrm{Ann}(W) \subset U^*$ of a $K$-plane $W \subset U$ is a $K$-line in $U^*$.

Consider the alternating $k$-trilinear form $\Re\det_K \in \Lambda^3 U^*$. As an alternating three-form on $k^6$, this tensor is precisely the trace-determinant form $\frac{1}{2}\operatorname{Tr}_{K/k}(\det_K)$ studied by Draisma and Shaw [2, §3, eqs. (14)--(23), Theorem 5], who identified its singular lines as a Desarguesian spread. Our contribution is to couple its pullback to an $8$-dimensional split orthogonal space via an incompatible dual quadratic form, establishing Lemma 3, Theorem 4, and the sharp surgery obstruction.

**Lemma 2.** A $4$-dimensional $k$-subspace $W \subset U$ on which $\Re\det_K$ vanishes identically is a $K$-plane.

*Proof.* The intersection $W \cap iW$ has $k$-dimension at least $4 + 4 - 6 = 2$ and is stable under multiplication by $i$ (since $i^2 W = dW = W$), so it contains $Ku$ for some nonzero $u \in W$. If $KW = U$, extend $u$ to a $K$-basis $u,v,w$ of $U$ with $v,w \in W$. Since $su \in Ku \subset W$ for all $s \in K$, the values $\det_K(su,v,w) = s\det_K(u,v,w)$ range over all of $K$, contradicting $\Re\det_K|_W = 0$. Hence $\dim_K(KW) = 2$, so $\dim_k(KW) = 4 = \dim_k(W)$ and $W = KW$ is a $K$-plane. $\square$

Next choose a nonsquare $\delta = a + ib \in K^\times$; its norm $n = N(\delta) = a^2 - db^2$ is a nonsquare in $k^\times$ (for instance, take a generator of $K^\times$). Choose $c \in k$ satisfying $\chi(c^2 - n) = \chi(-1)$, where $\chi$ is the quadratic character of $k^\times$. Such a $c$ always exists: $c^2 - n \ne 0$ for all $c \in k$, and under the bijection $(c,v) \mapsto (c-v, c+v)$ there are $p - 1$ solutions to $v^2 = c^2 - n$, yielding $(p-1)/2$ values of $c$ with $\chi(c^2 - n) = +1$ and $(p+1)/2$ values with $\chi(c^2 - n) = -1$ (so $\sum_{c \in k} \chi(c^2 - n) = -1$). All parameters $d, \delta, c$ can be chosen deterministically as first residues in any fixed field presentation.

On $U^* = K^3$, introduce the quadratic form
$$
 Q(X,Y,Z) = \Re(X^2 - \delta Y^2) + cN(Y) + N(Z).
$$
Let $G$ be the symmetric matrix of the half-polarization $\frac{1}{2}(Q(u+v) - Q(u) - Q(v))$ in the ordered real/imaginary basis of $U^*$:
$$
 G = \operatorname{diag}\left(
 \begin{pmatrix}1 & 0 \\ 0 & d\end{pmatrix},\;
 \begin{pmatrix}c-a & -db \\ -db & -d(c+a)\end{pmatrix},\;
 \begin{pmatrix}1 & 0 \\ 0 & -d\end{pmatrix}
 \right).
$$
Intrinsic duality defines the **inverse** nondegenerate symmetric bilinear form $B_U$ on $U$: let $\Phi : U \xrightarrow{\sim} U^*$ be the unique linear isomorphism such that the half-polarization of $Q$ on $U^*$ equals $B_U(\Phi^{-1}(-), \Phi^{-1}(-))$ and $\langle \Phi(u), v \rangle = B_U(u,v)$. In evaluation-dual coordinates on $U$ and $U^*$, the matrix of $B_U$ is $G^{-1}$; in the ordered real/imaginary $K$-bases on both $U$ and $U^*$, where $\langle \ell, u \rangle = \ell^T D u$, the coordinate matrix of $B_U$ is
$$
 M_{B_U} = D^T G^{-1} D.
$$
(In particular, for $p = 3$ and $d = -1 \equiv 2$, we have $-d = 1$, so $D = I_6$ and $M_{B_U} = G^{-1}$.)

**Lemma 3.** The quadratic form $Q$ is nonsingular of nonsplit type, and no $K$-line in $U^*$ is totally $Q$-isotropic.

*Proof.* The three $2 \times 2$ diagonal blocks of $G$ have determinants $d$, $-d(c^2 - a^2 + db^2) = -d(c^2 - n)$, and $-d$. Thus $\det(G) = d^3(c^2 - n) \ne 0$, and in dimension $6$ the signed discriminant character is
$$
 \chi((-1)^3 \det G) = \chi(-1)\chi(d)^3\chi(c^2 - n) = \chi(-1)(-1)\chi(-1) = -1,
$$
so $(U^*, Q)$ is nonsplit.

Now suppose $(X,Y,Z) \in K^3$ generates a totally $Q$-isotropic $K$-line. Set $f = X^2 - \delta Y^2 \in K$ and $h = cN(Y) + N(Z) \in k$. For every $t \in K$,
$$
 Q(tX, tY, tZ) = \Re(t^2 f) + N(t) h = 0.
$$
Evaluating at $t = 1$ and $t = i$ gives $\Re f + h = 0$ and $d\Re f - dh = 0$; since $2d \ne 0$, we obtain $\Re f = 0$ and $h = 0$. Evaluating at $t = 1 + i$ then yields $2d\Im f = 0$, so $\Im f = 0$ and hence $f = 0$ in $K$ (two scalar equations), alongside $h = 0$ in $k$. Because $\delta$ is nonsquare in $K$, $X^2 = \delta Y^2$ forces $X = Y = 0$; then $h = N(Z) = 0$ forces $Z = 0$. $\square$

Let $A = (K, N)$ be the $2$-dimensional anisotropic norm space over $k$ (with signed discriminant character $\chi(-(-d)) = \chi(d) = -1$), and form the $8$-dimensional orthogonal sum
$$
 V = (U, B_U) \perp A, \qquad \omega = (\mathrm{pr}_U)^*(\Re\det_K) \in \Lambda^3 V^*.
$$
Because both $B_U$ (which is isometric to $Q$ via $\Phi$) and $A$ have signed discriminant character $-1$, the $8$-dimensional space $V$ has signed discriminant character $(-1)(-1) = +1$ and is therefore **split** (equivalently, $(U,B_U)$ splits as two hyperbolic planes plus one anisotropic binary plane, and two anisotropic binary planes over a finite field of odd order sum to a split $4$-space). Recall that over $k = \mathbb{F}_p$ ($p$ odd), every nonsingular quadratic form in at least $3$ variables is isotropic (two translates of scaled square sets of size $(p+1)/2$ intersect), so splitting off hyperbolic pairs reduces classification to the binary signed discriminant.

**Theorem 4.** No Lagrangian (metabolizer) $L \subset V$ satisfies $\omega|_L = 0$.

*Proof.* Let $L \subset V$ be a $4$-dimensional isotropic subspace. Since $A$ is anisotropic, $L \cap A = 0$, so $\mathrm{pr}_U|_L$ is injective and $L$ is the graph of a linear map $W \to A$ over a $4$-dimensional $k$-subspace $W = \mathrm{pr}_U(L) \subset U$. Isotropy of $L$ implies that $B_U|_W$ is the negative pullback of the binary form on $A$, hence has rank at most $2$ and radical $\operatorname{rad}(B_U|_W) = W \cap W^{\perp_{B_U}}$ of dimension at least $2$. On the other hand, $\dim_k W^{\perp_{B_U}} = 6 - 4 = 2$, so $W^{\perp_{B_U}} \subset W$ and $W^{\perp_{B_U}}$ is totally $B_U$-isotropic.

If $\omega|_L = 0$, then $\Re\det_K|_W = 0$, so Lemma 2 implies that $W$ is a $K$-plane. Under the intrinsic isometry $\Phi : (U, B_U) \xrightarrow{\sim} (U^*, Q)$, the totally isotropic subspace $W^{\perp_{B_U}}$ maps precisely onto $\mathrm{Ann}(W) \subset U^*$, which is a totally $Q$-isotropic $K$-line, contradicting Lemma 3. $\square$

**Stability for $g > 4$ and sharp threshold $g \ge 4$.** If $(V, B_V, \omega)$ is any split $2g_0$-space with no null Lagrangian and we enlarge it to $V' = V \perp H^r$ by adding $r \ge 1$ hyperbolic planes, then the pullback $\omega' = (\mathrm{pr}_V)^*\omega$ still has no null Lagrangian. Indeed, for any Lagrangian $L' \subset V'$, let $P = \mathrm{pr}_V(L') \subset V$. For every $x \in P^\perp$, $(x, 0) \in (L')^\perp = L'$, so $P^\perp \subset P$ is an isotropic subspace of $V$. Extending $P^\perp$ to a Lagrangian $L_0$ of the split space $V$ yields $L_0 \subset (P^\perp)^\perp = P$; since $\omega|_{L_0} \ne 0$, we have $\omega'|_{L'} \ne 0$. To realize any general split $2g$-space via Lemma 1, decompose it into $g$ binary spaces with diagonal entries $(+1, -1)$ (each split for odd $p$) and transport $\omega'$ along an isometry.

Conversely, for $g \le 2$, $\Lambda^3 L^* = 0$ identically. For $g = 3$, identify the split $6$-space $V$ with $\Lambda^2 k^4$ endowed with the wedge pairing. Every projective point $[x] \in \mathbf{P}^3(k)$ defines a $3$-dimensional isotropic subspace $x \wedge k^4$ in the first ruling. Taking $r_j = x \wedge e_j$, the four ordered $3 \times 3$ exterior minors omitting each $r_j$ (with alternating signs) are proportional to $x_j$ with a common homogeneous quadratic factor in $x$ (their cofactor vector lies in the kernel $kx$ of the column map of the $r_j$). Evaluating an arbitrary three-form on $x \wedge k^4$ therefore vanishes precisely on the projective zero locus of a homogeneous quadratic form in $4$ variables (see also [4, §6.2 and Appendix A]). Over $\mathbb{F}_p$, every four-variable quadratic form has a nonzero zero (either in its radical or by the three-variable isotropy argument), so every three-form at $g = 3$ has at least one null Lagrangian. (By contrast, Niu's Theorem E [4, Theorem 6.4] classifies when there is no *complementary pair* of null Lagrangians at $g = 3$, in which case individual null Lagrangians still form nonempty projective lines.) Thus $g \ge 4$ is exact for split odd-prime elementary abelian linking spaces.

## 3. Six Signed Borromean Insertions Over $\mathbb{F}_3$

Specialize to $p = 3$, $d = -1 \equiv 2$, $\delta = 1 + i$ ($N(\delta) = 2$ nonsquare), and $c = 1$ ($\chi(1^2 - 2) = \chi(-1)$). Then $-d \equiv 1 \pmod{3}$, so $D = I_6$ and $M_{B_U} = G^{-1}$. In real/imaginary coordinates $(x_0,x_1,y_0,y_1,z_0,z_1)$ of $U^*$,
$$
 Q = x_0^2 - x_1^2 + 2y_0y_1 + 2y_1^2 + z_0^2 + z_1^2,
$$
with middle block $\begin{pmatrix}0 & 1 \\ 1 & 2\end{pmatrix}$ whose mod-$3$ inverse is $\begin{pmatrix}1 & 1 \\ 1 & 0\end{pmatrix}$. In standard coordinates $e_1,\ldots,e_8$ of $V = U \perp A$ (with $e_7, e_8$ spanning $A$), the ambient Gram matrix of $V$ is block diagonal with blocks
$$
 (1),\quad (-1),\quad \begin{pmatrix}1 & 1 \\ 1 & 0\end{pmatrix},\quad I_2,\quad I_2.
$$
An explicit orthogonal meridian basis with diagonal signs $(+,+,+,+,-,-,-,-)$ is
$$
 (m_1,\ldots,m_8) = (e_1,\; e_3,\; e_5,\; e_6,\; e_2,\; e_4 - e_3,\; e_7 + e_8,\; e_7 - e_8).
$$
Their projections $\mathrm{pr}_U(m_j) \in K^3$ are
$$
 (1,0,0),\; (0,1,0),\; (0,0,1),\; (0,0,i),\; (i,0,0),\; (0,i-1,0),\; 0,\; 0.
$$
Evaluating $w_{ijk} = \Re\det_K(\mathrm{pr}_U(m_i), \mathrm{pr}_U(m_j), \mathrm{pr}_U(m_k))$ and $\tau_{ijk} = \epsilon_i\epsilon_j\epsilon_k w_{ijk}$ over all $\binom{8}{3} = 56$ increasing triples gives exactly six nonzero entries (all other $50$ vanish):

| Ordered triple $(i,j,k)$ | 123 | 136 | 146 | 245 | 356 | 456 | Other 50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Homology tensor $w_{ijk} \in \mathbb{F}_3$ | $+1$ | $+1$ | $+1$ | $-1$ | $-1$ | $+1$ | $0$ |
| Normalized signed block $\tau_{ijk} \in \mathbb{F}_3$ | $+1$ | $-1$ | $-1$ | $+1$ | $-1$ | $+1$ | $0$ |

Closing the product of these six signed Borromean pure string-link insertions on an $8$-strand trivial link and performing surgery with framings $(+3,+3,+3,+3,-3,-3,-3,-3)$ produces a closed oriented rational homology $3$-sphere $M$ with $H_1(M;\mathbb{Z}) \cong \mathbb{F}_3^8$, split linking form, and $\kappa\lambda_3^3|_L \not\equiv 0$ on every single one of its $N_4(3) = 2{,}240$ metabolizers (Theorem 4 and Lemma 1).

**Topological obstruction and exact scope.** Since the linking form is hyperbolic, $M$ is algebraically nullbordant (its set of metabolizers has cardinality $2{,}240 > 0$). If $M$ bounded an oriented topological rational homology $4$-ball $W$ with $H_2(W;\mathbb{Z}) = 0$, Stees's Theorem 3.1 [3] would force $\lambda_3^3$ to vanish identically on the metabolizer $L = \ker(H_1(M;\mathbb{Z}) \to H_1(W;\mathbb{Z}))$, a contradiction. In particular, $M$ bounds no **ribbon** rational homology $4$-ball: a ribbon ball has a handle decomposition with handles of index $\le 2$, so turning it upside down shows that $\pi_1(M) \to \pi_1(W)$ and $H_1(M;\mathbb{Z}) \to H_1(W;\mathbb{Z})$ are surjective, whence $H_1(W,M;\mathbb{Z}) = 0$; by the universal coefficient theorem and Poincaré--Lefschetz duality, $H_2(W;\mathbb{Z}) \cong H^2(W,M;\mathbb{Z})$ is torsion-free of rank $0$, hence zero. Unrestricted topological rational homology $4$-balls with nontrivial torsion in $H_2(W;\mathbb{Z})$ are not obstructed by this theorem, and the Kim--Livingston conjecture remains open.

Exhaustive finite computation independently confirms all $2{,}240$ Lagrangians of $O^+(8,3)$ have **zero** null Lagrangians. While the count of nonzero basis-triple evaluations among the $4$ triples of an RREF basis depends on the ambient coordinate frame (e.g., $(0, 160, 720, 976, 384)$ in meridian RREF, $(0, 176, 848, 800, 416)$ in standard $e_1,\ldots,e_8$ RREF, $(0, 234, 690, 920, 396)$ in hyperbolic RREF, and $(0, 240, 716, 860, 424)$ in Schubert-chart bases), the null-Lagrangian count `0` is an absolute geometric invariant.

## 4. Comparison with the First-Moment Threshold

The total number of Lagrangians in the split $2g$-dimensional orthogonal space over $\mathbb{F}_p$ (both rulings combined) is
$$
 N_g = 2\prod_{j=1}^{g-1} (p^j + 1).
$$
Indeed, in hyperbolic coordinates $(x,y) \in k^g \times k^g$, the nullity condition $x \cdot y = 0$ has $p^g$ solutions for $x = 0$ and $p^{g-1}$ solutions for each $x \ne 0$, giving $(p^g - 1)(p^{g-1} + 1)/(p - 1)$ projective isotropic lines. The quotient $L_1^\perp / L_1$ by any isotropic line is a split $(2g-2)$-space, and each Lagrangian contains $(p^g - 1)/(p - 1)$ isotropic lines; double-counting incidences gives $N_g = (p^{g-1} + 1) N_{g-1}$ with $N_1 = 2$.

For each fixed Lagrangian $L$, the restriction map $\Lambda^3 V^* \to \Lambda^3 L^*$ is surjective by basis extension, so a uniformly random $\omega \in \Lambda^3 V^*$ vanishes on $L$ with probability $p^{-\binom{g}{3}}$. By linearity of expectation, the expected number of null Lagrangians is $N_g / p^{\binom{g}{3}}$. For $g \le 5$, $\binom{g}{3} \le \binom{g}{2}$ while $N_g > p^{\binom{g}{2}}$, so the first moment exceeds $1$. For $g \ge 6$, the exponent gap is $\binom{g}{3} - \binom{g}{2} = g(g-1)(g-5)/6 \ge 5$, and $\prod_{j=1}^{g-1}(1 + p^{-j}) < 2$ since the elementary symmetric sums are dominated by the geometric series with ratio $\sum_{j=1}^{g-1} p^{-j} < 1/2$ for $p \ge 3$. Thus
$$
 \frac{N_g}{p^{\binom{g}{3}}} < \frac{4}{p^5} < 1 \qquad (g \ge 6,\; p \ge 3),
$$
with $N_6 / 3^{\binom{6}{3}} = 44{,}817{,}920 / 3{,}486{,}784{,}401$ at $p = 3$. Hence the deterministic eight-dimensional construction in Theorem 4 strictly improves upon the probabilistic first-moment threshold $g = 6$ and attains the exact lower bound $g = 4$.

## References

1. M. Freedman and V. Krushkal, *A triple torsion linking form and 3-manifolds in $S^4$*, [arXiv:2506.11941v3](https://arxiv.org/abs/2506.11941v3) (2025), §§2--3, 6--8.
2. J. Draisma and R. Shaw, *Some noteworthy alternating trilinear forms*, [arXiv:1102.4768](https://arxiv.org/abs/1102.4768) (2011), *J. Geom.* **105** (2014), 167--176, §3, eqs. (14)--(23), Theorem 5.
3. R. Stees, *Triple linking and rational homology cobordism*, [arXiv:2511.03818v2](https://arxiv.org/abs/2511.03818v2) (2026), Theorem 3.1, §3.1, and Question 4.4.
4. W. Niu, *Triple torsion, triple cup products, and embedding obstructions for rational homology 3-spheres*, [arXiv:2606.12094v1](https://arxiv.org/abs/2606.12094v1) (2026), Lemma 3.2, Theorems 3.3 and 3.6, Proposition 3.5, §§4 and 6, Theorem E, Appendix A.
