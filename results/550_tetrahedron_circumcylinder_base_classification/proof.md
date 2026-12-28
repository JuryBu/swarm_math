# Which base triangles have a self-intersecting circumcylinder angle image?

## Abstract

Fix three noncollinear labelled points in a plane, and view them from one open half of the circular cylinder over their circumcircle. **There exist** two distinct viewpoints on this surface giving identical ordered signed face angles if and only if the largest angle of the base exceeds its smallest angle by more than a right angle ($\gamma - \alpha > \pi/2$, equivalently $(l-s)^2 > m(l+s)$ in terms of sorted squared side lengths $s\le m\le l$). Every colliding pair shares a common vertical generator (the admissible projection varies continuously along an open arc of the circumcircle). On every colliding generator there are exactly two heights, given by the positive square roots of the roots of an explicit quadratic. An integer-coordinate example gives two transverse regular sheets with explicit rational normal cross product. The negative answer to the universal injectivity question (Nikitenko--Nikonorov `arXiv:2505.22374v4`, Section 7, Problem 3), injectivity for nonobtuse bases, and the rank-one pencil observation are already known from prior work; the contribution here is the complete base-shape classification across all triangles (including the obtuse regime), equality-case injectivity, universal same-generator forcing, and exact height multiplicity.

## 1. Statement and an explicit transverse integer counterexample

Let the labelled base vertices be $A_1, A_2, A_3$ (noncollinear in a plane), let $N$ be a unit normal to the base plane, and write a viewpoint on the positive open circumcylinder as $D = P + hN$, where $P$ lies on the circumcircle of $\triangle A_1A_2A_3$ and $h > 0$. Define the ordered signed face-angle cosine map
$$
F(D) = (\gamma_{23}, \gamma_{13}, \gamma_{12}),
$$
where $\gamma_{ij}$ is the inner product of the two unit vectors pointing from $D$ to $A_i$ and $A_j$. In particular, signs are part of the data, and vertices are labelled (cannot be permuted).

**Theorem.** Let $\alpha \le \beta \le \gamma$ be the base angles of $\triangle A_1A_2A_3$, and let $s \le m \le l$ be its sorted **squared** side lengths. The following statements are equivalent:

1. The restriction of $F$ to the positive open circumcylinder is not injective.
2. $\gamma - \alpha > \pi/2$.
3. $(l - s)^2 > m(l + s)$.

Furthermore, whenever $F(D) = F(D')$ for distinct positive viewpoints $D = P + hN$ and $D' = P' + h'N$, necessarily $P = P'$ (every colliding pair lies on a common vertical generator), and each colliding generator supports **exactly two** heights $h, h' > 0$. In particular, equality $\gamma - \alpha = \pi/2$ yields injectivity, an isosceles obtuse triangle collides if and only if its apex angle exceeds $120^\circ$, and all equilateral, acute, and right triangles give injective maps.

**Explicit integer-coordinate transverse collision.** Note that the existence of two distinct positive double solutions of one P3P system on the danger cylinder is already reported in Sun--Li--Li [3, published version] and by a same-generator counterexample in He [2, Theorem 1] (we do not rely on a priority ordering between [2] and [3]). The following explicit integer-coordinate example provides a fully self-contained rational proof of transverse sheet crossing: take horizontal base vertices
$$
A = (49, 63), \qquad B = (26, 52), \qquad C = (5, 25).
$$
Their circumcircle is $x^2 + y^2 - 130x = 0$, with center $(65, 0)$ and radius $65$; the oriented double area is $390$, and the squared side lengths are $(BC^2, CA^2, AB^2) = (1170, 3380, 650)$, giving $(l - s)^2 - m(l + s) = 2737800 > 0$. Both $D = (0, 0, \sqrt{130})$ and $D' = (0, 0, 7\sqrt{130})$ lie on the positive open circumcylinder over $P = (0, 0)$. At squared height $H$, the signed cosine for vertices $X, Y$ is $(H + X\cdot Y)/\sqrt{(H + |X|^2)(H + |Y|^2)}$. At $H = 130$ and $H = 6370$, the numerators for $(BC, AC, AB)$ are $(1560, 1950, 4680)$ and $(7800, 8190, 10920)$ (all strictly positive), and the squared vertex distances $(H + |A|^2, H + |B|^2, H + |C|^2)$ are $(6500, 3510, 780)$ and $(12740, 9750, 7020)$. Both heights yield the exact ordered signed cosine triple
$$
F(D) = F(D') = \left(\frac{2\sqrt{2}}{3},\; \frac{\sqrt{3}}{2},\; \frac{2\sqrt{6}}{5}\right).
$$
In the unit-radius rational chart of Nikitenko--Nikonorov [1, Section 7], these apices correspond to $(u, v, t) = (5, 2, 7/9)$ with normalized heights $\sqrt{2/65}$ and $7\sqrt{2/65}$, where the exceptional-generator cubic $(u+v)t^3 + 3(uv-1)t^2 - 3(u+v)t - uv + 1$ takes the nonzero value $-4160/729$.

Moreover, the two regular sheets cross **transversely**. Because squaring each coordinate is a local diffeomorphism on the strictly positive octant and $h \mapsto H = h^2$ has nonzero derivative for $h > 0$, transversality transfers losslessly from the squared-cosine map $g = n^2/(ab)$ (where $a = H + |X|^2$, $b = H + |Y|^2$, $n = H + X\cdot Y$) in the coordinates (arc-length tangent velocity $(0,1)$ along the circle, squared height $H$). Its derivatives are
$$
\partial_{\text{tan}} g = g\left[-\frac{2(X_y + Y_y)}{n} + \frac{2X_y}{a} + \frac{2Y_y}{b}\right], \qquad \partial_H g = g\left[\frac{2}{n} - \frac{1}{a} - \frac{1}{b}\right].
$$
The cross products of the two derivative columns at $H = 130$ and $H = 6370$ are $\frac{2}{9625078125}(81, -80, 375)$ and $\frac{2}{471628828125}(405, -336, 875)$, both nonzero, and the cross product of the two integer normal vectors is $(56000, 81000, 5184) \neq 0$. Thus both sheets are rank-$2$ immersions whose tangent planes span $\mathbb{R}^3$.

## 2. A rank-one pencil forces every colliding pair to share a projection

Set $x_i = |D - A_i|$, $d_{ij} = |A_i - A_j|$, and define the three P3P distance quadratics
$$
Q_{ij}(x) = x_i^2 + x_j^2 - 2\gamma_{ij} x_i x_j \qquad (1 \le i < j \le 3).
$$
At any realization, $Q_{ij}(x) = d_{ij}^2 > 0$. The sight Gram matrix $G = (\gamma_{ij})$ (with diagonal $1$) is strictly positive definite because the determinant of the three unnormalized sight vectors equals $\pm h$ times the double area of $\triangle A_1A_2A_3$; in particular $|\gamma_{ij}| < 1$ for all $i < j$.

**Prior context on the pencil and our structural step.** The quadratic-pencil approach to P3P and the danger cylinder trace back classically to Finsterwalder--Scheufele [4, eqs. (1)--(2), Fig. 3] (infinitesimal movability on the danger cylinder); the algebraic rank-one double-line / bitangent case appears in Ding et al. [5, §§3.3--3.5, Fig. 2(e), Table 1(e)] (prior to positive-real distance filtering), and the algebraic factorization trace on the cylinder also appears in Rieck--Wang [6, Appendix A, Lemma 16]. For actual positive-distance circumcylinder collisions, He [2, Proposition 1] proved that the associated pencil contains a nonzero positive-semidefinite rank-one quadratic form. Our advancement below is to extract from the rank-one entry identities a strictly negative Laplacian principal cofactor $T = -a^2(1-\gamma_{12}^2) < 0$, which forces **every** colliding pair on the positive circumcylinder to share the exact same orthogonal projection $P = P'$ (without smoothness or genericity assumptions), thereby unlocking complete elimination of heights and signs in Sections 3--4.

First verify directly that the distance Jacobian of $(Q_{23}, Q_{13}, Q_{12})$ is singular at every cylinder realization. Normalize the circumcircle diameter to $1$, place the projection $P$ at the planar origin, and take the circle $|X|^2 = X_1$. Every circle point other than the origin has slope parametrization
$$
X_i = \frac{(1, s_i)}{1 + s_i^2}, \qquad a_i := |X_i|^2 = \frac{1}{1 + s_i^2}.
$$
Then $x_i^2 = H + a_i$ ($H = h^2$) and $\gamma_{ij} x_i x_j = H + X_i\cdot X_j$. Half of row $ij$ of the Jacobian has nonzero entries
$$
(x_i - \gamma_{ij} x_j,\; x_j - \gamma_{ij} x_i) = a_i a_j (s_j - s_i)\left(\frac{s_j}{x_i},\; -\frac{s_i}{x_j}\right),
$$
so the nonzero vector $(s_1 x_1, s_2 x_2, s_3 x_3)$ lies in its kernel. If $P$ coincides with a base vertex, fix $h > 0$ and approach $P$ along the circle; since $x_i \ge h > 0$, all sight cosines and Jacobian entries vary continuously and stay finite, so the Jacobian determinant vanishes at $P$ by continuity.

Now suppose two distinct positive viewpoints $D, D'$ produce identical signed cosines $\gamma_{ij}$, with positive distance vectors $x, y \in \mathbb{R}_{>0}^3$. Then $x$ and $y$ are linearly independent: if $y = cx$, then $Q_{ij}(y) = c^2 Q_{ij}(x)$ forces $c = 1$, hence $x = y$, and subtracting squared distances along two independent base edges determines $P$ and then $h > 0$ uniquely, contradicting $D \neq D'$. Put $V = \operatorname{span}(x, y)$. The homogeneous pencil
$$
\mathcal{P} = \left\{ \sum_{i<j} \lambda_{ij} Q_{ij} : \sum_{i<j} \lambda_{ij} d_{ij}^2 = 0 \right\}
$$
has dimension $2$ (the diagonal coefficients $(a+b, a+c, b+c)$ recover $(a,b,c) = (\lambda_{12}, \lambda_{13}, \lambda_{23})$ via a matrix of determinant $-2$). Every $Q \in \mathcal{P}$ vanishes at $x$ and $y$, so its restriction to $V$ in basis $(x, y)$ is a multiple of the mixed monomial. Not all restrictions vanish: otherwise the three normalized forms $Q_{ij}/d_{ij}^2$ would coincide on $V$; choosing a nontrivial complex zero $w \in V_{\mathbb{C}}$ of their common binary quadratic, $Q_{ij}(w) = 0$ prevents any coordinate $w_i$ from vanishing, and each ratio $w_i/w_j$ solves $z^2 - 2\gamma_{ij} z + 1 = 0$, hence $|w_i/w_j| = 1$ with $\operatorname{Re}(w_i/w_j) = \gamma_{ij}$, realizing the positive-definite $3\times 3$ Gram matrix $G$ by three unit vectors in $\mathbb{R}^2$, a contradiction.

At $x$, a nonzero linear combination of Jacobian rows vanishes; by Euler's identity the corresponding quadratic lies in $\mathcal{P}$ and has vanishing directional derivative at $x$ along $y$, so its restriction to $V$ vanishes identically. The identical argument at $y$ produces a quadratic in the same one-dimensional restriction kernel. Hence one nonzero symmetric form in $\mathcal{P}$ annihilates both $x$ and $y$, so its matrix has rank $1$ and (up to an overall sign) equals $(\ell\cdot z)^2$ for a nonzero vector $\ell \in \mathbb{R}^3$ satisfying $\ell\cdot x = \ell\cdot y = 0$. Comparing coefficients with $\sum_{i<j} \lambda_{ij} Q_{ij}$ gives
$$
\ell_i^2 = \lambda_{ij} + \lambda_{ik}, \qquad \ell_i \ell_j = -\lambda_{ij} \gamma_{ij} \qquad (\{i,j,k\} = \{1,2,3\}).
$$

Now set $\Delta_i = x_i^2 - y_i^2$, $q = x_i x_j - y_i y_j$, and $(a, b, c) = (\lambda_{ij}, \lambda_{ik}, \lambda_{jk})$. Subtracting $(\ell_i y_i + \ell_j y_j)^2 = \ell_k^2 y_k^2$ from $(\ell_i x_i + \ell_j x_j)^2 = \ell_k^2 x_k^2$ and substituting the entry identities yields
$$
(a + b)\Delta_i + (a + c)\Delta_j - 2a\gamma_{ij} q - (b + c)\Delta_k = 0.
$$
Subtracting $a\bigl(Q_{ij}(x) - Q_{ij}(y)\bigr) = a(\Delta_i + \Delta_j - 2\gamma_{ij} q) = 0$ immediately gives, without dividing by any $\ell_i$ or $\gamma_{ij}$,
$$
b(\Delta_k - \Delta_i) + c(\Delta_k - \Delta_j) = 0 \qquad (\text{and cyclically for } k = 1, 2, 3).
$$
All three principal $2\times 2$ minors of this Laplacian matrix equal $T := ab + bc + ca$. Using $\ell_i^2 \ell_j^2 = (\ell_i \ell_j)^2$ gives $(a+b)(a+c) = a^2 \gamma_{ij}^2$, and hence the three cyclic identities
$$
T = (a + b)(a + c) - a^2 = -a^2(1 - \gamma_{ij}^2) \qquad (\text{and cyclically for } b, c).
$$
Because the form is nonzero, at least one weight (say $a$) is nonzero; since $|\gamma_{ij}| < 1$, this immediately forces $T < 0$ (even if a sight angle is right, $\gamma_{ij} = 0$, and automatically ruling out any other weight vanishing since that cyclic identity would yield $T = 0$). Therefore the Laplacian matrix has rank $2$ and its kernel consists solely of constant vectors, forcing $\Delta_1 = \Delta_2 = \Delta_3$. Since $\Delta_i - \Delta_j = -2(P - P')\cdot(A_i - A_j)$ and $P - P'$ lies in the base plane, it follows that **$P = P'$**. Since $D \neq D'$, their heights satisfy $h \neq h'$.

## 3. Exact height and sign conditions on a single generator

Maintain the diameter-$1$ normalization with $P = (0,0)$. If $P$ coincides with a base vertex $A_i$, then for any other vertex $A_j$ we have $\gamma_{ij} = \sqrt{H / (H + a_j)}$, which is strictly increasing in $H > 0$; thus no vertex generator admits a collision. Hence all three vertices have finite slope parameters $s_1, s_2, s_3$ with $a_i = (1 + s_i^2)^{-1} > 0$.

For any pair $(i, j)$, let $n = X_i \cdot X_j = a_i a_j(1 + s_i s_j)$. The squared cosine at squared height $H$ is $(H + n)^2 / \bigl((H + a_i)(H + a_j)\bigr)$. Direct polynomial expansion (using $a_i a_j - n^2 = |X_i - X_j|^2 a_i a_j$) gives for any two squared heights $H, K$:
$$
(H + n)^2(K + a_i)(K + a_j) - (K + n)^2(H + a_i)(H + a_j) = (H - K)|X_i - X_j|^2\bigl[HK + a_i a_j(H + K + a_i + a_j - 1)\bigr].
$$
For $H \neq K$, vanishing of all three brackets is equivalent, after dividing each by the positive product $a_i a_j$, to $HK/(a_i a_j) + H + K + a_i + a_j - 1 = 0$ for all $i < j$. Subtracting two equations sharing a common index $i$ and multiplying by $a_i a_j a_k$ gives
$$
(a_k - a_j)(HK - a_i a_j a_k) = 0.
$$
Because a vertical line (prescribed abscissa $a$) intersects the circle in at most two points, the three distinct vertices cannot all share the same value of $a_i$. Selecting a pair $(j, k)$ with $a_j \neq a_k$ and using the remaining vertex as $i$ (no assumption that all three $a_i$ are distinct is needed) forces $HK = a_1 a_2 a_3$, and substituting back into any bracket yields
$$
HK = a_1 a_2 a_3 =: V, \qquad H + K = 1 - a_1 - a_2 - a_3 =: U.
$$
Conversely, $(U, V)$ satisfies all three brackets identically. Therefore the distinct positive squared heights $H, K > 0$ are uniquely determined as the roots of $z^2 - Uz + V = 0$ (precluding any third colliding height on the same generator), and two distinct positive roots exist if and only if $U > 2\sqrt{V}$.

Let $\eta_i \in (0, \pi/2]$ be half the shorter central angle from $P$ to $X_i$, so $\sin \eta_i = \sqrt{a_i}$. The condition $U > 2\sqrt{V}$ reads $\sin^2 \eta_1 + \sin^2 \eta_2 + \sin^2 \eta_3 + 2\sin\eta_1\sin\eta_2\sin\eta_3 < 1$. Viewed as a quadratic inequality in $t_3 = \sin\eta_3 > 0$, its two roots are $-\cos(\eta_1 - \eta_2) \le 0$ and $\cos(\eta_1 + \eta_2)$. Hence a positive root $t_3$ exists if and only if $\eta_1 + \eta_2 < \pi/2$ and $\sin\eta_3 < \sin(\pi/2 - \eta_1 - \eta_2)$, which is equivalent to
$$
\eta_1 + \eta_2 + \eta_3 < \frac{\pi}{2}.
$$
In particular, $\eta_i < \pi/2$ for all $i$, so no vertex is antipodal to $P$ and every slope $s_i$ is finite and nonzero with $\tan\eta_i = 1/|s_i|$. Equality $U = 2\sqrt{V}$ produces only a double root $H = K$, not two distinct viewpoints.

It remains to restore the signs of the cosines lost upon squaring. Write $(x, y, z) = (s_i, s_j, s_k)$. With $H + K = U$ and $HK = V$, multiplying the numerator product $(H + n)(K + n) = V + Un + n^2$ by the positive factor $(1 + x^2)^2(1 + y^2)^2(1 + z^2)$ yields the exact polynomial identity
$$
(1 + x^2)^2(1 + y^2)^2(1 + z^2)(H + n)(K + n) = xy(xyz - x + y + z)(xyz + x - y + z).
$$
From $\eta_1 + \eta_2 + \eta_3 < \pi/2$, dividing $\cos(\eta_1 + \eta_2 + \eta_3) > 0$ by $\prod_i \cos\eta_i > 0$ gives
$$
\frac{1}{|xy|} + \frac{1}{|xz|} + \frac{1}{|yz|} < 1.
$$
Dividing each parenthesized factor by $xyz \neq 0$, each differs from $1$ by a quantity of absolute value strictly less than $1$; hence both parenthesized factors are nonzero and have the same sign as $xyz$. Consequently $(H + n)(K + n)$ is nonzero and has the exact sign of $xy = s_i s_j$. Given equal squared cosines, equal signed cosines hold for all three pairs if and only if $s_1, s_2, s_3$ all share the **same sign** (in which case all three signed cosines are strictly positive; note also that vanishing numerators at both heights would force $H = -n = K$). Equivalently, on a colliding generator $P$, all three shorter circular arcs from $P$ to $A_1, A_2, A_3$ run in the **same circular direction** and their angular lengths $2\eta_1, 2\eta_2, 2\eta_3$ sum to strictly less than $\pi$.

## 4. Exact base-triangle classification

Fix an orientation around the circumcircle starting at $P$ in the common direction of the three shorter arcs. Let $d > 0$ be the angular distance from $P$ to the first vertex encountered, and let $g_1, g_2 > 0$ be the two successive central-angle gaps between the three vertices in that traversal (with the unused third gap equal to $2\pi - g_1 - g_2$). The three arc lengths are $d$, $d + g_1$, and $d + g_1 + g_2$, all shorter arcs once their sum is less than $\pi$. The exact condition of Section 3 is
$$
3d + 2g_1 + g_2 < \pi \qquad \text{with } 0 < d < 2\pi - g_1 - g_2.
$$
Such a point $P$ exists for a given ordered pair of consecutive gaps $(g_1, g_2)$ if and only if $2g_1 + g_2 < \pi$ (indeed, any $d$ with $0 < d < \min\{2\pi - g_1 - g_2,\; (\pi - 2g_1 - g_2)/3\}$ satisfies every requirement, including all signs, and yields an open arc of colliding generators). Varying the starting vertex and orientation realizes all six permutations of the three central gaps, which by the inscribed-angle theorem are $2\alpha, 2\beta, 2\gamma$. The minimum of $2g_1 + g_2$ over all six permutations is attained by assigning weight $2$ to the smallest gap and weight $1$ to the middle gap, giving $4\alpha + 2\beta$. Using $\alpha + \beta + \gamma = \pi$,
$$
4\alpha + 2\beta < \pi \iff 2\pi + 2(\alpha - \gamma) < \pi \iff \gamma - \alpha > \frac{\pi}{2}.
$$
At the boundary $\gamma - \alpha = \pi/2$, every admissible $d > 0$ violates $3d + 2g_1 + g_2 < \pi$, while $d = 0$ (vertex generators) was already excluded in Section 3.

Finally, to eliminate inverse trigonometric functions in favor of sorted squared side lengths $s \le m \le l$: since $0 \le \gamma - \alpha < \pi$, we have $\gamma - \alpha > \pi/2 \iff \cos(\gamma - \alpha) < 0$. By the law of cosines and the area identity $16K_0^2 = 2(lm + ms + sl) - l^2 - m^2 - s^2$ (where $K_0$ is the area of $\triangle A_1A_2A_3$),
$$
4m\sqrt{sl}\,\cos(\gamma - \alpha) = (m + s - l)(m + l - s) + 16K_0^2 = 2\bigl[m(l + s) - (l - s)^2\bigr].
$$
Since $4m\sqrt{sl} > 0$, we conclude $\gamma - \alpha > \pi/2 \iff (l - s)^2 > m(l + s)$. For an isosceles obtuse triangle ($\alpha = \beta = (\pi - \gamma)/2$), this simplifies to $\gamma > 2\pi/3 = 120^\circ$. This completes the proof of the Theorem. $\square$

## References and attribution

1. E. V. Nikitenko and Yu. G. Nikonorov, *On face angles of tetrahedra with a given base*, arXiv:2505.22374v4 (Section 7, Problem 3), Results Math. (2026), DOI `10.1007/s00025-026-02610-x`.
2. Z. He, *Circumcylinder face-angle collisions and nonobtuse injectivity*, WRS-P001192-v1 / DOI `10.5281/zenodo.24700981` (December 2026). Theorem 1 gives an earlier same-generator counterexample, Proposition 1 establishes the rank-one quadratic form in the collision pencil, Theorem 2 proves injectivity for nonobtuse bases, and the closing paragraph of Section 4 explicitly leaves open the classification of obtuse bases.
3. X. Sun, Z. Li, and N. Li, *Geometric stratification for singular configurations of the P3P problem via local dual space*, Computer Aided Geometric Design **131** (2026), 102638, DOI `10.1016/j.cagd.2026.102638` (published version reports distinct positive double solutions of one P3P system; cf. earlier preprint arXiv:2602.12525v1 following Theorem 17).
4. S. Finsterwalder and W. Scheufele, *Das Rückwärtseinschneiden im Raum*, Sitzungsber. Math.-Phys. Kl. K. B. Akad. Wiss. München (1903), 591--614 (classical pencil elimination and danger cylinder).
5. Y. Ding, J. Yang, V. Larsson, C. Olsson, and K. Åström, *Revisiting the P3P problem*, Proc. IEEE/CVF CVPR (2023), §§3.3--3.5, Fig. 2(e), Table 1(e) (algebraic rank-one / double-line intersection classification).
6. M. Q. Rieck and Y. Wang, *The companion surface and P3P solutions*, J. Math. Imaging Vision **63** (2021), DOI `10.1007/s10851-021-01040-4`, Appendix A, Lemma 16.
