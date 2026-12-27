# A Curved, Strictly Stable Gaussian Five-Partition in Dimension Three

## Principal Result

Put $w(x) = \exp(-|x|^2/2)$; all measures below omit the common normalization factor $(2\pi)^{-3/2}$. Let $\alpha = \arccos(-1/3)$ and $\kappa = \pi/\alpha$; thus $3/2 < \kappa < 2$. For every sufficiently small positive face-centre radius $x_0$, there exists a stationary, regular $T_d$-symmetric partition of Gaussian three-space into a bounded curved chamber and four connected unbounded chambers. It has no Euclidean product factor. Write $M(f)$ for the squared interface $L^2(w)$ norm, and $Q^0$ for the second variation at fixed volumes (the Hessian of weighted perimeter minus the pressure-volume functional). The admissible space has **no imposed tetrahedral symmetry**: the normal speeds preserve each chamber's first volume variation and are orthogonal to the three infinitesimal rotations.

In the pressure parameter $\rho > 0$ (central pressure $2/\rho$), the bottom $\lambda_\rho$ of $Q^0/M$ on this constrained space satisfies, for constants $C, C' > 0$ independent of $\rho$,
$$
 \kappa - 1 - C\rho^2(1 + |\log\rho|) \;\le\; \lambda_\rho \;\le\; \kappa - 1 + C'\rho^{2\kappa}.
 \tag{1}
$$
In particular, $Q^0 \ge M/4$ for all sufficiently small centres. The lower estimate is obtained directly by radial inequalities on a **finite** punctured cone; its proof takes no sequence of almost-unstable fields. The upper estimate identifies the limiting gap; (1) is not an expansion with an identified next spectral coefficient. We also present a separate compactness argument in Section 5. The two arguments share the constructed geometry, the core estimate, and the link calculation, not the stability-limiting step. No numerical value of the implicit-function radius is asserted.

This provides a nonflat example in the $(n, q) = (3, 5)$ instance of [Milman, ICM 2026, §9(4)](https://arxiv.org/html/2510.07078v2#S9). It rules out flatness as a necessity there, and does not assert a classification of stable partitions, a global or nonlinear minimizing theorem, or a claim of absolute priority. The flatness theorem for stable regular Gaussian clusters in [Milman–Neeman, *Annals of Mathematics* 195 (2022)](https://annals.math.princeton.edu/2022/195-1/p02) assumes $q \le n + 1$; here $q = n + 2$. The Euclidean seed is not a new foam; compare Milman, Fig. 6.1 (right), and distinguish the flat Gaussian example in Fig. 6.4. The planar-face obstruction recalled in Section 8 is classical.

## 1. Seed, Support Function, and Robin Gap

Take the four even-minus sign triples divided by $\sqrt{8}$, denoted $p_i$ ($i = 1, 2, 3, 4$), and put $a = |p_i| = \sqrt{3/8}$, $e_i = p_i/a$, $m_{ij} = p_i - p_j$. Their sum vanishes, distinct dot products are $-1/8$, and each $m_{ij}$ is a unit vector. Start with $K = \bigcap_i \overline{B}(-p_i, 1)$ and outer sectors $C_i = \{y \in \mathbb{R}^3 : p_i \cdot y = \max_j p_j \cdot y\}$. Comparison of squared distances selects precisely $C_i$ as the active sector for ball $i$. Each ray exits $K$ once. On cap $i$, $n = y + p_i$; its fixed spherical normal domain and support function are
$$
 D_i = \{n \in S^2 : n \cdot m_{ij} \ge 1/2 \text{ for all } j \ne i\}, \qquad s(n) = 1 - p_i \cdot n.
$$
The vertices of $D_i$ are $m_{ij}$; the spherical distance between any two is $\pi/3$. At a corner the two inward tangential gradients have dot product $1/4$ and squared lengths $3/4$, so the interior angle is $\alpha = \arccos(-1/3)$. Distinguish $\alpha$ from the central angle $\arccos(1/3)$ of a physical circular seam (radius $\sqrt{3}/2$, chord $1$). On a seam $n_i - n_j = m_{ij}$: the three oriented interface normals balance. The four outer triple rays point along $-e_l$. At the four vertices, the three active cap normals $m_{il}$ ($i \ne l$) have Gram matrix $(I + J)/2$; their differences give the remaining three wall normals. This is the regular tetrahedral tangent fan.

Each $D = D_i$ is geodesically convex inside an open hemisphere. Its intrinsic diameter is exactly $\pi/3$. To see the upper bound, fix $n \in D$: a maximally distant point may be chosen on $\partial D$, as the antipode is excluded. On an edge take its opposite vertex as pole. That edge is a constant-latitude arc; its longitudes and the direction to $n$ lie in the corner wedge of width $\alpha < \pi$ by convexity. The dot product is a constant plus a nonnegative multiple of the cosine of the longitude difference, minimized at an endpoint. The defining inequalities bound the distance to every vertex by $\pi/3$. Coincidence with the pole is harmless.

With outward conormal $\nu = (n - 2m_{ij})/\sqrt{3}$, one has
$$
 (\Delta + 2)s = 2, \qquad \partial_\nu s = s/\sqrt{3}, \qquad 3/8 < s \le 1/2.
$$
Indeed $s \ge 1 - a > 3/8$. The tetrahedron spanned by the $p_i$ contains the ball of radius $a/3$ (its opposite faces have equations $p_i \cdot y = -a^2/3$). Hence $|y|^2 + 2a|y|/3 + a^2 \le 1$ on $K$, implying $|y| \le a$; on cap $i$, $|n - p_i| \le a$ gives $p_i \cdot n \ge 1/2$.

For $u = sv \in H^1(D)$, integration by parts gives
$$
 B(u) := \int_D \bigl(|\nabla u|^2 - 2u^2\bigr) - 3^{-1/2} \int_{\partial D} u^2
 = \int_D s^2 |\nabla v|^2 - 2 \int_D s v^2.
$$
If $\int_D u = 0$, then $\int_D s v^2 = \min_{c \in \mathbb{R}} \int_D s(v - c)^2 \le \frac{1}{2} \int_D (v - \bar{v})^2$. The convex Neumann diameter bound of [Valtorta, Thm. 1.2](https://arxiv.org/abs/1102.0539) gives the Poincaré constant $1/9$. Indeed gnomonic projection sends short geodesics to segments; exhaust the projected convex domain by smooth convex subdomains, pull them back, and pass to the limit first for smooth restrictions and then by density. Each diameter is at most $\pi/3$. Consequently,
$$
 B(u) \ge \left(\frac{9}{64} - \frac{1}{9}\right) \|\nabla v\|_2^2 = \frac{17}{576} \|\nabla v\|_2^2 \ge c_D \|u\|_{H^1}^2.
$$
The last comparison follows from the same weighted variance estimate and bounded $s, s^{-1}, \nabla s$. This is not a positivity assertion for arbitrary means. A weak Robin kernel element satisfies $0 = B(u, s) = -2 \int_D u$, hence vanishes. The Robin form operator is an isomorphism $H^1 \to (H^1)^*$: it is a compact perturbation of the coercive gradient-plus-mass form, by compact interior and boundary $L^2$ embeddings on this bounded Lipschitz domain.

## 2. Fixed-Domain Construction and Corner Regularity

For $x = \rho y$ and $t = \rho^2$, put $Y = Un + \nabla U$ and $A = \nabla^2 U + Ug$ on the unit sphere. Solve
$$
 \operatorname{tr}(A^{-1}) - tU = 2, \qquad \partial_\nu U = U/\sqrt{3}.
$$
Here $dY = A$ in tangent coordinates. The conormal condition is exactly $Y \cdot m_{ij} = 0$; the contact angle is fixed by the Gauss domain, not imposed a second time. At $s$, $A = I$ and the linearization in $U$ is $-(\Delta + 2)$.

Use $X = H^4(D)^{S_3}$ with homogeneous edgewise Robin traces and $Z = H^2(D)^{S_3}$; the group $S_3$ stabilizes cap $i$. For a datum $f \in Z$, the unique weak solution of $(\Delta + 2)u = f$ has this symmetry. Write $v = u/s$. It has homogeneous Neumann data and satisfies
$$
 \Delta v = f/s - 2v/s - 2\langle \nabla\log s, \nabla v\rangle.
$$
At a vertex $n_0 = m_{il}$, let $a_1 = m_{ij}$ and $a_2 = m_{ik}$ be the two edge-circle centres. The second intersection is $h = 2(a_1 + a_2)/3 - n_0$: it has unit norm, dot product $1/2$ with both centres, and dot product $-1/3$ with $n_0$. The mirror interchanging $j, k$ fixes both intersections. Stereographic projection from $h$ therefore straightens the two circles and their symmetry great circle simultaneously. On the half-sector of angle $\omega = \alpha/2 < \pi/3$, the metric is smoothly conformal to the Euclidean one; the two-dimensional Laplacian acquires only a positive conformal factor. Weak reflection testing gives a homogeneous Neumann condition on the mirror; it does not by itself give higher-order matching.

[Melenk–Rojik, *Applications of Mathematics* 69 (2024), p. 659, Cor. 1.3(ii), (1.15)](https://repositum.tuwien.at/bitstream/20.500.12708/204214/1/Rojik-2024-Applications%20of%20Mathematics-vor.pdf#page=7) on the printed page uses the **$s \ge 1$** branch with ordinary, not zero-extension, data spaces. For $q = 2$ and $s = 1, 2, 3 < \pi/\omega$, apply it successively on shrinking radii. The displayed equation gives data in $L^2, H^1, H^2$, respectively; $B_{2,2}^s = H^s$, so the solution reaches $H^4$ on each half. Off the vertex the mirror is an interior line of the original problem: interior $H^4_{\mathrm{loc}}$ regularity gives equality of both traces through order three. Thus the two fourth-order norms glue; the vertex lies outside the open domain and creates no internal distribution. This is not unrestricted even reflection for Neumann data. The full corner without symmetry has $\pi/\alpha < 2$. Interior and smooth-edge regularity cover the complement. The inverse $Z \to X$ is bounded by the closed graph theorem.

In two dimensions $H^2$ is an algebra embedded in $C^{0,\beta}$ for $0 < \beta < 1$. Matrix inversion near $I$ is smooth there. The implicit function theorem gives
$$
 U = s + t u_1 + O_{H^4}(t^2), \qquad -(\Delta + 2)u_1 = s, \qquad \partial_\nu u_1 = u_1/\sqrt{3}.
$$
Consequently $A = I + O(t) > 0$. Copy cap $i$ by tetrahedral isometries. At $t = 0$, radial projection $Y/|Y|$ is a stratified diffeomorphism to the sector by ray uniqueness and transversality $s > 0$. The new map is $C^1$-close, with edges on the same planes and vertices on the same rays: the local inverse theorem on extended charts and degree one (equivalently openness of embeddings on this compact cornered disk) preserve the radial graph and its image. Paired edges agree pointwise by reflection. Smooth elliptic oblique regularity applies along open arcs; at the vertices $Y$ is $C^{1,\beta}$ with $C^{1,\beta}$ normal in graph coordinates, hence the surface graph is $C^{2,\beta}$.

For clarity, at vertex $l$ extend the three incident cap graphs locally as $C^{1,\beta}$ defining functions $d_i$ positive outward, with gradient $m_{il}$ at the vertex. Graph extension from the closed corner is possible by extending its $C^{1,\beta}$ jet; average over the cap's local stabilizer and copy by the vertex stabilizer to make these functions equivariant. They still vanish on the indicated caps with the prescribed gradient. On the reflection plane $d_i = d_j$; their difference has positive derivative in the $m_{ij}$ direction, so its sign agrees locally with $x \cdot m_{ij}$. The independent gradients give coordinates. In each outer sector the selected $d_i$ is largest and crosses its cap radially, so the interface is precisely the tie locus for the maximum of $0$ and the three $d_i$ ($i \ne l$). This gives the ambient $T$-chart; at open triple lines use two functions and a seam coordinate instead. The local models give positive chamber density and locally bounded surface density; the exterior is conical. Curvatures are bounded for fixed $\rho$. One bounded chamber with interior excludes every splitting by a line. The outer sectors beyond their radial graphs are connected. Pressure differences are $2/\rho$ on caps and zero on planar walls, and junction conormals balance. Weighted first variation therefore vanishes at fixed volumes. The single fixed axis of the face stabilizer yields $\nabla U(e_i) = 0$; explicitly,
$$
 x_0 = (1 - a)\rho + u_1(e_i)\rho^3 + O(\rho^5).
$$
This is a smooth invertible parameter for small positive $\rho$. The coefficient $u_1(e_i)$ is specified by one invertible Robin problem, not numerically evaluated.

## 3. Exact Elimination at the Core

Use cap speeds $u_i$ against outward normals and wall speeds $b_{ij}$ against $m_{ij}$, pointing **from $j$ to $i$**. Thus $b_{ji} = -b_{ij}$, $b_{ij} = u_i - u_j$ on inner seams, and oriented sums vanish at outer triple lines. The energy space consists of piecewise weighted $H^1$ fields with these linear trace conditions. It contains the speeds of smooth ambient variations. Chamber constraints and rotation orthogonality below are always imposed on the **original** field.

Let $D_{\mathrm{out}} = \sum \int |\nabla b|^2 w$. By [Milman–Xu, (1.2), Thm. 2.9, (2.4)–(2.5)](https://arxiv.org/html/2504.11185v1#S2.SS6),
$$
 E := Q^0 + M = D_{\mathrm{out}} + K_\rho, \qquad
 K_\rho = \sum_i \int_{\mathrm{cap}} \bigl(|\nabla u_i|^2 - |II_i|^2 u_i^2\bigr) w
 + \sum_{i < j} \int_{\mathrm{seam}} \frac{k_{ij}}{\sqrt{3}}\bigl(2b_{ij}^2 - u_i^2 - u_j^2\bigr) w.
 \tag{2}
$$
The caps have the same positive conormal curvature $k_{ij}$ by reflection; constant contact angle gives $II(T, \nu) = 0$. The two cap Robin coefficients come from one positive cap curvature and one flat wall; for the wall the two adjacent directed curvatures have opposite orientation to the outward cap curvatures. Outer triple lines contribute zero, and there is no vertex mass.

For $z \in \mathbb{R}^3$ put $g_i = z \cdot n_i$ and $c_{ij} = z \cdot m_{ij}$. The vector identity $\Delta n = \nabla H - |II|^2 n$ and $H - x \cdot n = \mathrm{const}$ give $(\Delta - x^\top \cdot \nabla + |II|^2)g_i = 0$. This is the **Ricci-subtracted** operator, not the full Jacobi kernel. The two outward derivatives are $k_{ij}(g_i - 2c_{ij})/\sqrt{3}$ and $k_{ij}(g_j + 2c_{ij})/\sqrt{3}$. In the polarized core form the seam remainder is $2k_{ij}c_{ij}(b_{ij} - u_i + u_j)/\sqrt{3} = 0$. Thus $K_\rho((g, c), f) = 0$ exactly. One may integrate first on smooth fields excluding vertex disks, where bounded curvature makes the shrinking arc term vanish, then use the continuous trace identity on individual Lipschitz caps (the cancellation only uses the indicated traces).

Write $h_i = \int_{\mathrm{cap}\,i} u_i w$. The central volume constraint gives $\sum h_i = 0$. By symmetry $\int n_i w = d_\rho e_i$ with $d_\rho \asymp \rho^2 > 0$, since $n \cdot p_i \ge 1/2$. The frame $\sum e_i e_i^\top = 4I/3$ gives $z = 3 \sum h_i e_i / (4 d_\rho)$. Subtract $(g, c)$ only to evaluate (2), so $\tilde{u}_i = u_i - g_i$ has zero weighted cap mean. Pulling the single-cap form (including its negative edge term) back to $D_i$ changes $B$ by at most $C\rho^2 \|\tilde{u}_i\|_{H^1}^2$: metric and curvature factors are $A^2, A^{-1}$ at unit scale and $I + O(\rho^2)$; densities, edge length, and conormal curvature have the same uniform relative control, and the boundary trace is bounded. Its unweighted mean is $O(\rho^2)\|\tilde{u}_i\|_2$; subtract this constant, use Section 1, and absorb the error by boundedness of the polarized form. Drop the remaining positive edge term. For some $c > 0$ and all sufficiently small $\rho$,
$$
 E \ge D_{\mathrm{out}} + c \sum_i \|\tilde{u}_i\|_{H^1(D_i)}^2.
 \tag{3}
$$
In particular $E \ge 0$. The translation-subtracted exterior field is not required to preserve *any* chamber volume or to be perpendicular to rotations.

## 4. Sliver, Cap, and Angular Link

In a wall write $r > r_0(\theta) = \rho R_\rho(\theta)$, $0 < \theta < \alpha$. Radial transversality and $C^1$ convergence give uniform upper and lower positive bounds for $R_\rho$ and a uniform derivative bound. Fix $L > \sup R_\rho$ also bounding the entire rescaled core, set $\epsilon = L\rho < 1/2$, and put $N = M + E$. All interfaces in $r \ge \epsilon$ are now **exactly** the unperturbed walls. On each ray compare a value at $r \in [r_0, 1]$ with $s' \in [1, 2]$. Cauchy–Schwarz with weights $t, 1/t$, followed by averaging $s'$, gives after angular integration a bound $C[1 + \log(2/r)]N$ for the squared trace at a fixed $r$ over the angles present. At the varying boundary $r_0$, use $\log(2/\min r_0)$ before angular integration. This follows from $|b(r)|^2 \le 2|b(s')|^2 + 2\log(s'/r)\int_{r_0}^2 |\partial_t b|^2 t\,dt$, since $w$ is bounded below on $[0, 2]$. In particular,
$$
 M_{\mathrm{sliver}} \le C\epsilon^2(1 + |\log\epsilon|)N, \qquad
 \sum_{i < j} \int |b_{ij}(r_0, \theta)|^2\,d\theta \le C(1 + |\log\rho|)N.
$$
On each inner seam $b_{ij} = z \cdot m_{ij} + \tilde{u}_i - \tilde{u}_j$. Angular and unit-cap arclength measures are uniformly comparable, so (3), the trace bound, and the spanning six $m_{ij}$ give $|z|^2 \le C(1 + |\log\rho|)N$. Physical cap area is $O(\rho^2)$. Thus, for the full interfaces omitted by the circular cut,
$$
 M_{\mathrm{in}} = M_{\mathrm{caps}} + M_{\mathrm{sliver}} \le C\tau N, \qquad
 \tau = \rho^2(1 + |\log\rho|).
 \tag{4}
$$
No uniform point value and no $H^1$ extension of the exterior field by zero is used.

The angular link has four vertices (outer triple rays) and six intervals of length $\alpha$. Compatible Jacobi fields, vertex-matching laws, and self-adjoint link spectra on equiangular spherical networks are treated in [Colombo–Edelen–Spolaor, `arXiv:1709.09957`, §2.3 Def. 2.7, §6.2 Thm. 6.5, (6.29)](https://arxiv.org/abs/1709.09957); the first-order derivative/adjoint pairing and combinatorial reduction for equilateral metric graphs are classical in quantum graph theory, see [Fulling–Kuchment–Wilson, `arXiv:0708.3456`](https://arxiv.org/abs/0708.3456) and [Pankrashkin, `arXiv:math-ph/0512090`](https://arxiv.org/abs/math-ph/0512090). Here we carry out the explicit oriented 1-form analysis for $K_4$ with edge length $\alpha$. For a wall $ij$ choose the complementary oriented edge $k \to l$ with $(i, j, k, l)$ even. Then the cyclic trace law becomes $\sum_{e \ni v} \sigma_{ve} b_e(v) = 0$, with $\sigma_{ve} = -1, +1$ at start and end. Variation of $\sum \int |b'_e|^2$ shows that the coordinate derivatives $b'_e(v)$ are equal across a vertex. The zero eigenspace consists of constant circulations, of dimension $6 - 4 + 1 = 3$, precisely the wall potentials $a_i - a_j$ in physical labels. At positive frequency $k$, the map $b \mapsto \phi = b'$ identifies the eigenspace with the continuous Kirchhoff scalar eigenspace: $\sum \sigma \phi' = -k^2 \sum \sigma b = 0$; its inverse is $-\phi'/k^2$. This is oriented 1-form/0-form duality, **not** the unsigned anti-standard operator on the nonbipartite graph $K_4$. The interval form has compact resolvent and an orthonormal eigenbasis. For $0 < k < \pi/\alpha$, sine interpolation gives $(J - I)v = 3\cos(k\alpha)v$ at the four vertices (the combinatorial reduction of Pankrashkin). Zero vertex data give the zero solution in this open range. The only positive possibility in $(0, \pi/\alpha)$ is $k = 1$, of multiplicity three.

The three rotational speeds $m_{ij} \cdot Hx$, $H^\top = -H$, exhaust $k = 1$ times $r$. They are harmonic linear functions on each plane. To see the derivative condition, orient complementary edges as above and let $t_v$ be the unit ray at vertex $v$. On an oriented great-circle arc, $t' = \pm m_{ij} \times t$ with the *same* sign on all edges: the sign is determined by the parity of $(i, j, k, l)$ and is invariant under even permutations. Thus for $Hx = z \times x$, the angular derivative of $m_{ij} \cdot (z \times t)$ at a vertex is the common $\pm z \cdot t_v$ (up to the fixed convention). The values obey the physical triple sum. Independence follows since identically zero speeds force $Hm_{ij}$ both parallel and perpendicular to $m_{ij}$ for every wall. In the actual partition rotations are full Jacobi fields: differentiation of the rotationally invariant pressure-area criticality identity gives $Q^0(Hx, \cdot) = 0$; Gaussian tails permit cutoff.

For a full cone and one angular frequency $k$, write $F(r) = r^k g(r^2/2)$. The radial operator $-\partial_r^2 - (1/r - r)\partial_r + k^2/r^2$ conjugates to $k - 2[t\partial_t^2 + (1 + k - t)\partial_t]$. The Laguerre eigenvalues are $k + 2j$ ($j \ge 0$), with complete orthogonal polynomials for $t^k e^{-t} dt$: triangularity gives each polynomial eigenfunction and orthogonality follows by parts; orthogonality to all moments forces the analytic Laplace transform to vanish on $\Re z < 1/2$ by its Taylor series, hence the function vanishes by Fourier uniqueness. At zero the positive-frequency cutoff follows from $\int F^2 dr/r < \infty$; at zero frequency first truncate the scalar amplitude, then use logarithmic cutoffs of energy $O(1/|\log\delta|)$. This realizes the finite-energy Friedrichs modes, without any point condition. At infinity polynomial growth and the Gaussian weight justify cutoff. In particular, the first unconstrained modes of the full cone are the constants and rotations. The next angular frequency really is $\kappa$, as also proved in Section 6.

## 5. First Stability Argument: Compactness

For comparison, suppose $\rho_j \downarrow 0$, $M = 1$, and $E \le 5/4$. Estimate (4) removes the cap mass, and its ray proof with upper radius $\delta$ removes wall mass below $\delta$ uniformly by $C\delta^2(1 + |\log\delta|)$. For $g$ equal to $b$ above radius $2$ and cut off below $1$, integrate $\operatorname{div}(xw) = (2 - r^2)w$; the side edges have no radial flux. Young's inequality yields $\int r^2 g^2 w \le 4\int(g^2 + |\nabla g|^2)w$, first for compact cutoffs and then by approximation. Tail mass is $O(R^{-2})$. Rellich compactness on fixed bounded annuli, weak trace continuity, and these two tail bounds give a full-cone limit of mass one and Dirichlet energy $\le 5/4$. Angular projection and the zero-capacity cutoffs of Section 4 justify its energy domain at the apex. The cap fluxes vanish by Cauchy–Schwarz and area $O(\rho^2)$, while wall fluxes pass to the limit by strong weighted $L^2$. Thus the limit is orthogonal to all three constant potential modes. On walls rotations are exactly the cone functions, and on caps their size is $O(\rho)$, so all three rotation moments also vanish. The full-cone spectrum now gives energy at least $\kappa > 3/2$, a contradiction. This recovers the small-radius $1/4$ gap without a quantitative rate.

## 6. Second Stability Argument: A Finite-Hole Variational Estimate

This section proves (1) without Rellich compactness, a sequence of almost-unstable fields, or any boundary condition imposed on the actual speeds at the cut. Quantitative spectral perturbation on perforated domains with genuine Neumann holes (including multiple-eigenvalue splitting) has an active literature—see [Felli–Liverani–Ognibene, `arXiv:2311.05999`](https://arxiv.org/abs/2311.05999) and [`arXiv:2601.13129`](https://arxiv.org/abs/2601.13129)—and ground-state representations are classical ([Frank–Seiringer, *J. Funct. Anal.* 255 (2008), 3407–3430](https://arxiv.org/abs/0803.0503)). Here, however, the artificial cut at $r = \epsilon$ imposes no Neumann condition on the actual speeds, and the excised core remains coupled through the volume and rotation constraints.

Use an orthonormal angular basis from Section 4 on $r \ge \epsilon$. For each coefficient put
$$
 d\mu = r e^{-r^2/2}\,dr, \qquad m = \int_\epsilon^\infty F^2\,d\mu, \qquad
 d_k = \int_\epsilon^\infty \left(|F'|^2 + \frac{k^2}{r^2} F^2\right) d\mu.
$$
These quantities add to $M_{\mathrm{ext}}$ and $D_{\mathrm{ext}} \le E$. Fubini's theorem and the spectral theorem for the closed angular *form* give the decomposition, so individual fields are not assumed to satisfy the derivative vertex law. The Neumann supersolution used below is a device for estimates, not a boundary condition imposed on $F$ at $r = \epsilon$.

**Two moment bounds on the original field.** For a unit constant angular mode, extend its potential coefficients to the chambers (choose any fixed central coefficient); the resulting signed flux test is identically zero by the chamber constraints. On the omitted caps and slivers its coefficients are bounded and their total weighted area is $O(\epsilon^2)$. Hence $|\int F\,d\mu| \le C\epsilon\sqrt{M}$. For a unit $k = 1$ angular mode take the unique corresponding rotation, equal to that mode times $r$ on the walls. Its speed on all omitted interfaces is $O(\epsilon)$; hence $|\int rF\,d\mu| \le C\epsilon^2\sqrt{M}$. Constants can be chosen uniformly on these finite-dimensional unit spheres. No estimates on the translation-subtracted moments are needed.

**A truncated radial Poincaré estimate.** For $p = 0, 1$ put $d\nu_p = r^{2p}\,d\mu$. For any finite-energy $G$ on $[\epsilon, \infty)$,
$$
 \int_\epsilon^\infty |G'|^2\,d\nu_p \;\ge\; 2\left(\int_\epsilon^\infty G^2\,d\nu_p -
       \frac{\bigl(\int_\epsilon^\infty G\,d\nu_p\bigr)^2}{\int_\epsilon^\infty d\nu_p}\right).
 \tag{5}
$$
Extend $G$ constantly across $[0, \epsilon]$. On the full ray $[0, \infty)$ the radial gap is $2$ by the Laguerre calculation (changing to $t = r^2/2$ gives the pure radial form for weight $t^p e^{-t}$). Minimizing the squared deviation over constants on the full ray gives at least the minimum on its exterior. Constant extension adds no derivative energy. All integrals in (5) are exterior ones; both denominators are bounded below by their masses on $[1, 2]$. For $k = 0$, combine (5) with the flux estimate to get $d_0 \ge 2m - C\epsilon^2 M$.

**Reflected radial ground state.** Following the ground-state representation principle ([Frank–Seiringer, *J. Funct. Anal.* 255 (2008)](https://arxiv.org/abs/0803.0503)), for $a_0 \ge 1$ put $h = r^{a_0} + \epsilon^{2a_0} r^{-a_0}$ and $q = (\epsilon/r)^{2a_0}$. Then $h'(\epsilon) = 0$; both powers solve the unweighted Euler equation with potential $a_0^2/r^2$. For $k \ge a_0$, exactly
$$
 d_k = \int_\epsilon^\infty h^2 \bigl|(F/h)'\bigr|^2\,d\mu +
 \int_\epsilon^\infty \left[a_0 \frac{1 - q}{1 + q} + \frac{k^2 - a_0^2}{r^2}\right] F^2\,d\mu.
 \tag{6}
$$
Indeed the radial Ornstein–Uhlenbeck drift contributes $rh'/h$; the inner integration-by-parts boundary term vanishes for arbitrary $F(\epsilon)$ because $h'(\epsilon) = 0$. Start with a finite smooth radial cutoff and pass by form density. Since $q/(1 + q) \le \epsilon^2/r^2$ for $r \ge \epsilon$ and $a_0 \ge 1$, the adverse part relative to $a_0 m$ is at most $2a_0 \epsilon^2 d_k / k^2$. In the entire block $k \ge \kappa$ set $a_0 = \kappa$, not $a_0 = k$: summation is uniform in angular frequency. Then $d_k \ge \kappa m - (2/\kappa)\epsilon^2 d_k$.

**The rotation block.** For $k = a_0 = 1$, let $G = F/h$, $d\nu = r^2\,d\mu$, and $I = \int_\epsilon^\infty (F^2/r^2)\,d\mu \le d_1$. Since $h \ge r$, the first term of (6) is at least $\int |G'|^2\,d\nu$. The exact comparison and its moment error are
$$
 0 \le m - \int_\epsilon^\infty G^2\,d\nu
 = \int_\epsilon^\infty F^2 \bigl[1 - (1 + \epsilon^2/r^2)^{-2}\bigr]\,d\mu \le 2\epsilon^2 I,
$$
$$
 \left|\int_\epsilon^\infty G\,d\nu - \int_\epsilon^\infty rF\,d\mu\right|
 \le \epsilon^2 \int_\epsilon^\infty \frac{|F|}{r}\,d\mu \le \epsilon^2 \sqrt{I},
$$
using $\int_\epsilon^\infty d\mu \le 1$. The omitted rotation moment is $O(\epsilon^2\sqrt{M})$, not zero. Apply (5) with $p = 1$, then (6), to obtain
$$
 d_1 \ge 3m - 6\epsilon^2 d_1 - C\epsilon^4(M + d_1).
$$
In particular, this block is separated from $\kappa$ even though $r$ itself would have full-cone eigenvalue $1$.

Sum over the three zero and three unit frequencies and the remaining block. Equations (3)–(6) give
$$
 E \ge D_{\mathrm{ext}} \ge \kappa M_{\mathrm{ext}} - C_1 \epsilon^2 (M + E)
 \ge \kappa M - C_2 \tau (M + E).
$$
Thus $E/M \ge (\kappa - C_2\tau)/(1 + C_2\tau)$. Subtracting one yields the lower half of (1). For example, $C_2 \tau \le (\kappa - 5/4)/(9/4)$ is a sufficient positivity certificate $Q^0/M \ge 1/4$ **within** the constructed geometric interval. The constants depend on the uniform geometry, core, and trace norms in (3)–(4); we have not certified a decimal $x_*$. The order, leading constant, and separation of the rotation block are explicit, not results of a numerical fit.

**A computable geometry-to-gap certificate.** Unknown constants in the asymptotic notation need not be used when a branch element has validated geometric enclosures. Here is an explicit choice, in unnormalized measure. Let $s_- = 3/8$ and $d = \|J - 1\|_\infty$, where $J = w(\rho Y)\det A$ is the cap density at *unit* scale. Let $J_\theta = \sup |d\theta/ds_D|$ along the six inner seams parametrized by unit-sphere arclength on either incident normal domain. Let $\beta$ be the coefficient of the negative seam square pulled back to that arclength, i.e., $w(\rho Y)\,(\rho k_{ij})|A T_D|/\sqrt{3}$ for the unit edge tangent $T_D$. Use the worst of the four caps in the following suprema:
$$
 d_B = \|J A^{-2} - I\|_{\infty,\mathrm{op}} +
 \|J\,\operatorname{tr}(A^{-2}) - 2\|_\infty + 20\|\beta - 1/\sqrt{3}\|_\infty, \qquad
 c = \frac{17}{576} \frac{1 - d^2/s_-^2}{1/2 + 1/(18 s_-)} - \frac{2d^2}{s_-} - d_B.
$$
Use only radii with $d < s_-$ and $c > 0$. To verify these constants, on the unit cap $X = \sqrt{3}\nabla s / s$ has $X \cdot \nu = 1$ and $\|X\|_\infty + \|\operatorname{div} X\|_\infty < 20$ by $|\nabla s| \le a$, $\Delta s = 2 - 2s$, $s > s_-$. The divergence theorem and $2|u\nabla u| \le u^2 + |\nabla u|^2$ yield boundary trace-square norm at most $20\|u\|_{H^1}^2$. Hence $d_B$ bounds the form error. For $\int J u = 0$, $u = sv$, the weighted-variance estimate in Section 1 now gives
$$
 \int_D s v^2 \le \frac{1}{18}\|\nabla v\|_2^2 + \frac{d^2}{s_-}\|u\|_2^2.
$$
Indeed the mean correction is $(\int u)^2 / \int s$ and $\int u = \int (1 - J)u$. Since $s^2 + 2|\nabla s|^2 \le 1$, one obtains $\|u\|_{H^1}^2 \le \|v\|_2^2 + \frac{1}{2}\|\nabla v\|_2^2$ and then $(1 - d^2/s_-^2)\|u\|_{H^1}^2 \le (1/2 + 1/(18 s_-))\|\nabla v\|_2^2$. These inequalities prove (3) with precisely the stated $c$.

Let $r_{\min} = \min r_0$, $H = 2e^2(1 + \log(2/r_{\min}))$, $T = 40 J_\theta$, and $A_{\mathrm{cap}} = \sum_i \int_{\mathrm{cap}\,i} w\,dA$. The ray inequality above, averaged with $ds'$ over $[1, 2]$, bounds the sum of angular squared traces by $HN$, both on the moving cut and at a common radius over the angles present. The squared trace sum of $\tilde{u}_i - \tilde{u}_j$ is at most $TE/c$. As $\sum_{i < j} m_{ij} m_{ij}^\top = 2I$, integration of $|c_{ij}|^2 \le 2|b_{ij}|^2 + 2|\tilde{u}_i - \tilde{u}_j|^2$ over the angular intervals gives $\alpha|z|^2 \le (H + T/c)N$. Consequently $M_{\mathrm{in}} \le \eta N$ with
$$
 \eta = \frac{1}{2}\epsilon^2 H + \frac{2\rho^2 \|J\|_\infty}{c} + \frac{2 A_{\mathrm{cap}}}{\alpha}\left(H + \frac{T}{c}\right).
$$
Finally choose orthonormal angular bases in the constant and unit-frequency blocks. Define $L_0$ as the sum of squared $L^2(w)$ norms on the omitted interfaces of the three corresponding signed chamber flux tests (outer potentials uniquely normalized to sum zero and central potential zero). Define $L_1$ similarly for the three corresponding rotations, normalized to have angular norm one after division by $r$ on the exterior cone. Write $Z_p = \int_\epsilon^\infty r^{2p}\,d\mu$, so $Z_0 = e^{-\epsilon^2/2}$ and $Z_1 = (2 + \epsilon^2)e^{-\epsilon^2/2}$. Set
$$
 S = \max\left\{6\epsilon^2 + \frac{4\epsilon^4}{Z_1},\; \frac{2\epsilon^2}{\kappa}\right\},
 \qquad B_* = \frac{2L_0}{Z_0} + \frac{4L_1}{Z_1}.
$$
Indeed the squared omitted moment sums are bounded by $L_j M_{\mathrm{in}}$. In the rotation estimate, squaring the moment difference costs at most $2 L_1 M_{\mathrm{in}} + 2\epsilon^4 \sum d_1$ for the sum of the transformed squared moments. Formulas (5)–(6) now give $(1 + S)E \ge \kappa M - (\kappa + B_*)M_{\mathrm{in}}$. An explicit certificate at that geometry is therefore
$$
 \lambda_\rho \;\ge\; \frac{\kappa - (\kappa + B_*)\eta}{1 + S + (\kappa + B_*)\eta} - 1.
 \tag{7}
$$
All inputs in (7) are extrema or integrals on the constructed caps, seams, and omitted bounded wall pieces, or elementary constants. Supremum bounds and integrals must themselves be enclosed if a numerical certificate is desired; the implicit-function theorem alone does not give a computer-certified radius. Since $d, d_B = O(\rho^2)$, $J_\theta = O(1)$, $L_0 = O(\epsilon^2)$, and $L_1 = O(\epsilon^4)$, (7) also recovers the rate in (1).

**Matching variational upper limit.** At the Dirichlet endpoint $k = \kappa$, do *not* divide by $\sin(k\alpha)$ (compare the exceptional-frequency case in [Pankrashkin, `arXiv:math-ph/0512090`](https://arxiv.org/abs/math-ph/0512090)). On the scalar Kirchhoff graph take $\phi_e(t) = s_e \sin(\kappa t)$. It vanishes at all vertices; the outgoing derivatives at either endpoint are proportional to $s_e$. The unsigned vertex-edge incidence matrix of $K_4$ has rank four: a kernel vector of its transpose has opposite values at neighbors, and the graph contains triangles. There are therefore two independent nonzero amplitude choices with all incident sums zero. For example, on the cyclic edges $12, 23, 34, 41$ choose $+1, -1, +1, -1$, and zero on the remaining two edges. The oriented 1-form is proportional to $s_e \cos(\kappa t)$. Its integral on each edge vanishes, and it is orthogonal to the $k = 1$ angular subspace.

Normalize one such angular field $B$ and multiply by $F(r) = r^\kappa \chi(r/\epsilon)$ with $\chi = 0$ on $(-\infty, 1]$, $\chi = 1$ on $[2, \infty)$, smooth with bounded derivative. Extend by zero on all other interfaces. This field has **exactly** zero cap and chamber fluxes (zero edge integrals), and zero rotational moments by angular orthogonality. Its mass is bounded below uniformly and
$$
 D - \kappa M = \int_\epsilon^{2\epsilon} r^{2\kappa} \bigl|\partial_r \chi(r/\epsilon)\bigr|^2\,d\mu = O(\epsilon^{2\kappa}).
$$
This is the ground-state identity for $r^\kappa$ with zero cutoff at the hole. Hence the upper estimate in (1) holds. The test lives directly in the compatible form domain. For an infimum restricted to smooth ambient variations, the same bound follows by approximation: first truncate radially at infinity (this retains all moments). On each remaining compact triple-ray segment, the three smooth normal traces have zero cyclic sum, so choose a smooth common ambient vector along the ray realizing them by the rank-two normal map, constant in transverse coordinates. On a shrinking tube splice its speeds to the original smooth face speeds; their difference is $O(\text{distance to ray})$, so the splice costs $o(1)$ in $H^1$. Away from the tubes use disjoint face extensions and partitions of unity. Any small moment errors in the resulting smooth fields can be cancelled with norm tending to zero using a fixed linear right inverse on the finite-dimensional image of the moment map on smooth ambient fields (the errors themselves lie in this image). This supplies the constrained smooth infimum without assuming corner regularity of arbitrary minimizing sequences.

**Isotypic decomposition.** The volume-constraint representation is $A_1 \oplus T_2$: five chamber labels with one total-volume identity; the four flux coordinates are independent by individual interior cap tests. Rotations are axial vectors, $\wedge^2 T_2 = T_1$, independent on the walls. Orthogonal isotypic projection commutes with all forms and preserves the constrained space. The lower bound in (1), and likewise (7), holds on every constrained isotypic subspace ($A_1, A_2, E, T_1, T_2$). The upper bound in (1) is for the infimum on the entire constrained space, as witnessed by the endpoint trial mode; no upper bound for every isotypic subspace is asserted (indeed, on the $A_1$ subspace the wall reflection forces $b_{ij}=0$ and $z=0$, so $\lambda_{\rho, A_1} \ge c/(\rho^2 \|J\|_\infty) - 1 \to +\infty$). Concretely, the tetrahedral reflection exchanging outer chambers $i$ and $j$ fixes wall $ij$ pointwise while reversing its oriented normal $m_{ij}$, forcing $b_{ij} = -b_{ij} = 0$ on every wall; symmetry equalizes the four cap fluxes $h_i$, so $\sum h_i = 0$ forces $h_i = 0$ and $z = 0$; hence (3) gives $E \ge c \sum_i \|u_i\|_{H^1(D_i)}^2$ whereas $M = \rho^2 \sum_i \int_{D_i} J u_i^2 \le \rho^2 \|J\|_\infty \sum_i \|u_i\|_{H^1(D_i)}^2$, and the constrained $A_1$ subspace is nonempty (take two disjoint symmetric compactly supported smooth bumps on one cap balanced to zero weighted mean, copy by $T_d$, and set $b_{ij} = 0$).

## 7. First Geometric Perturbation Coefficients

Write $V_K = |K|$ and $J_K = \int_K |y|^2\,dy$. In rescaled coordinates the moving cap has normal velocity $u_1$ at $t = 0$; the tangential derivative of support does not enter. For a stratified radial domain the volume derivative is the sum of its cap normal fluxes, with no seam contribution (equivalently differentiate the radial volume integral). With smooth radial graphs and bounded compact cores the remainder is $O(t^2)$. By self-adjoint Robin integration, $2\int_D u_1 = -\int_D s^2$. Expanding the Gaussian weight therefore gives
$$
 V_0(\rho) = V_K \rho^3 + B_5 \rho^5 + O(\rho^7), \qquad
 B_5 = -2 \int_D s^2\,dA - \frac{1}{2} J_K < 0, \qquad
 V_K = \frac{4}{3} \int_D s\,dA.
$$
The last identity is divergence on $K$. These are unnormalized Gaussian coefficients, not Euclidean coefficients for a genuinely spherical Gaussian cap. For the *limiting four-cone* perimeter $P_{\mathrm{cone}}$, stationarity along the branch gives $dP/d\rho = (2/\rho)\,dV_0/d\rho$, since all exterior pressures agree and the angular walls remain planar. The identity follows by first variation for the moving radial graphs with bounded support of the geometric change. Smooth dependence in $t$ also controls the differentiated remainder. Since the removed wall pieces and new caps have area $O(\rho^2)$, $P_\gamma(\rho) \to P_{\mathrm{cone}}$ as $\rho \to 0^+$; integration yields
$$
 P_\gamma(\rho) - P_{\mathrm{cone}} = 3 V_K \rho^2 + \frac{5}{2} B_5 \rho^4 + O(\rho^6).
$$
This reference $P_{\mathrm{cone}}$ is not a flat *five*-partition with the same volumes. No equal-volume global comparison follows.

## 8. The Classical Planar-Face Obstruction, with Its Regularity Scope

The planar-face obstruction is due to **Reinelt and Kraynik**, [*J. Fluid Mech.* 311 (1996), 327–343, p. 328, discussion below Fig. 1](https://doi.org/10.1017/S0022112096002613): a straight-edged polygon cannot have the tetrahedral angle at every vertex. The surface Gauss–Bonnet context predates this statement; see **Avron and Levine**, [*Phys. Rev. Lett.* 69 (1992), 208–211, three-dimensional discussion](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.69.208). Here is the passage to general locally finite embedded regular Plateau partitions; this section is included for completeness and is not offered as a second original theorem.

If a bounded positive-volume chamber had only planar faces and all interfaces of the partition were planar, take any open connected face of that chamber. Its closure is compact. Triple seams are straight; at a $T$-point no two distinct face sectors have the same supporting plane. Indeed the oriented normal cycles give four potentials with pairwise unit distance (the triangle sums give exact differences), hence the regular tetrahedron. The local embedded $T$-chart selects the positive sector, not its reentrant complement: its tangent sector is the image of a positive two-ray cone under an invertible differential. The angle in the face is $\alpha < \pi$. Compactness and local finiteness give finite, embedded, piecewise straight boundary circuits. The degree in the face boundary is two at each vertex, excluding self-pinches; no bounded boundary component can consist of a single entire straight line. Oriented with the face on the left, every corner turns by $\pi - \alpha > 0$. Thus an inner circuit, which would turn by $-2\pi$, is impossible. On an outer circuit the number of vertices $N$ would satisfy $N \arccos(1/3) = 2\pi$. But $\cos(2\pi/5) = (\sqrt{5} - 1)/4 < 1/3 < \cos(\pi/3)$ (the polynomial $4x^2 + 2x - 1$ takes value $1/9$ at $1/3$); hence $5 < N < 6$, a contradiction. No global chamber convexity, spherical topology, or distinct-neighbor hypothesis was assumed. The argument does not exclude flat partitions without bounded chambers, unequal-tension junctions, or non-Plateau singularities; the latter two are outside its hypotheses.

## 9. Formal Verification Scope and Reproduction Record

Two companion verification artifacts accompany this proof; their scope is strictly delimited:

1. **Lean 4 algebraic kernel (`MilmanG3Q5Core.lean`)**: Built with Lean 4.34.1 using **pure `Init` only** (zero Mathlib, zero `sorry`, zero custom axioms). It formally verifies 15 finite algebraic, combinatorial, incidence-chart, and spectral-coefficient identities in scaled integer coordinates. It does **not** define real $\arccos$, unbounded Laplacians, Sobolev spaces, $H^4$ corner regularity, spectral completeness, or the infinite-dimensional estimates (1) and (7). In particular, `MilmanG3Q5.artificialNeumann` checks only the post-substitution arithmetic identity `a * (1 - 1) = 0` after evaluating the reflected Euler derivative at the cut $r = \epsilon$ ($q = 1$), not a formalization of differentiation of $h$ or of PDE/Sobolev boundary traces.
2. **Zero-floating-point Python verifier (`verify_milman_g3_q5_upgraded.py`)**: A self-contained pure-Python 3.9+ exact rational (`fractions.Fraction`) script with zero external dependencies, zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, and 32 single-site physical source-mutation tests run in both normal (`-B -S`) and optimized (`-B -S -O`) modes. It independently tests the finite tetrahedral geometry, stereographic second-pole and angle identities, Robin gap rational arithmetic, oriented and unsigned $K_4$ incidence ranks, rotational derivative traces and independence, $T_d$ character table, Laguerre monomial coefficients, reflected Euler identities, rotation variance/moment remainder algebra, finite-hole certificate elimination (7), and first perturbation series coefficients. It does not replace the analytic PDE/variational arguments above.

**Reproduction record.** On Windows x86-64 with CPython 3.9.13 and `PYTHONUTF8=0`, both `python -B -S verify_milman_g3_q5_upgraded.py` and `python -B -S -O verify_milman_g3_q5_upgraded.py` exited `0` with empty stderr and identical 531-byte UTF-8/LF stdout (SHA-256 `22df2ebbb4fd5636374fd971ff315c7b9556f8dd0e0c2d16bee054389d5be1e0`), killing all `32/32` physical source mutants at their exact mathematical failure tags (exit code `17`, empty stderr) in both modes. Source SHA-256: `a2790b958060688c10a68d56e07203d7068d2f8d3e3c5b31c72bd1520dab2377` (11,499 bytes; pure 7-bit ASCII, LF, max 107 columns).

With Lean 4.34.1 (`x86_64-w64-windows-gnu`, commit `5045d0056413266e57c625dcd7c365b10e377c52`), both `lean MilmanG3Q5Core.lean` and `lean -DwarningAsError=true MilmanG3Q5Core.lean` exited `0` with zero diagnostics (empty stderr) and identical 1,069-byte stdout (SHA-256 `2bfec28d5f4b27f190da759e5b8cb431768feee04eca08ea6fa8d49c65540eaa`). Lean source SHA-256: `8044f5781cc746d1850b3d27e4b320b01e604a22fd077b8001d78911ecef020c` (4,989 bytes; UTF-8, LF). The complete `#print axioms` output is:

```text
lean -DwarningAsError=true MilmanG3Q5Core.lean
'MilmanG3Q5.seedGram' does not depend on any axioms
'MilmanG3Q5.cornerAndPole' does not depend on any axioms
'MilmanG3Q5.robinGap' does not depend on any axioms
'MilmanG3Q5.incidenceChart' depends on axioms: [propext, Classical.choice, Quot.sound]
'MilmanG3Q5.endpointChart' depends on axioms: [propext, Classical.choice, Quot.sound]
'MilmanG3Q5.angularRotationTrace' depends on axioms: [propext]
'MilmanG3Q5.rotationsIndependent' depends on axioms: [propext, Classical.choice, Quot.sound]
'MilmanG3Q5.independentRowsAreGeometric' depends on axioms: [propext]
'MilmanG3Q5.laguerreMonomial' depends on axioms: [propext, Classical.choice, Quot.sound]
'MilmanG3Q5.gapOrdering' does not depend on any axioms
'MilmanG3Q5.polygonCertificate' does not depend on any axioms
'MilmanG3Q5.noSideCount' depends on axioms: [propext, Quot.sound]
'MilmanG3Q5.reflectedEuler' depends on axioms: [propext, Classical.choice, Quot.sound]
'MilmanG3Q5.artificialNeumann' depends on axioms: [propext]
'MilmanG3Q5.varianceRemainder' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## References

1. J. E. Avron and D. Levine, *Geometry and foams: 2D dynamics and 3D statics*, Phys. Rev. Lett. **69** (1992), 208–211. [DOI](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.69.208)
2. M. Colombo, N. Edelen, and L. Spolaor, *The singular set of minimal surfaces near polyhedral cones*, J. Differential Geom. **120** (2022), no. 3, 417–510, DOI `10.4310/jdg/1645207513` (`arXiv:1709.09957`). [arXiv](https://arxiv.org/abs/1709.09957)
3. V. Felli, L. Liverani, and R. Ognibene, *Quantitative spectral stability for the Neumann Laplacian in domains with small holes*, J. Funct. Anal. **288** (2025), no. 6, 110817, DOI `10.1016/j.jfa.2024.110817` (`arXiv:2311.05999`). [arXiv](https://arxiv.org/abs/2311.05999)
4. V. Felli, L. Liverani, and R. Ognibene, *On the splitting of Neumann eigenvalues in perforated domains*, `arXiv:2601.13129`. [arXiv](https://arxiv.org/abs/2601.13129)
5. R. L. Frank and R. Seiringer, *Non-linear ground state representations and sharp Hardy inequalities*, J. Funct. Anal. **255** (2008), no. 12, 3407–3430, DOI `10.1016/j.jfa.2008.05.015` (`arXiv:0803.0503`). [arXiv](https://arxiv.org/abs/0803.0503)
6. S. A. Fulling, P. Kuchment, and J. H. Wilson, *Index theorems for quantum graphs*, J. Phys. A: Math. Theor. **40** (2007), no. 47, 14165–14180, DOI `10.1088/1751-8113/40/47/009` (`arXiv:0708.3456`). [arXiv](https://arxiv.org/abs/0708.3456)
7. J. M. Melenk and C. Rojik, *A note on the shift theorem for the Laplacian in polygonal domains*, Appl. Math. **69** (2024), 653–693 (p. 659, Cor. 1.3(ii), (1.15)), DOI `10.21136/AM.2024.0049-24`. [PDF](https://repositum.tuwien.at/bitstream/20.500.12708/204214/1/Rojik-2024-Applications%20of%20Mathematics-vor.pdf#page=7)
8. E. Milman, *Multi-Bubble Isoperimetric Problems*, Proc. ICM 2026, Vol. 4, SIAM, pp. 678–697, `arXiv:2510.07078v2` (§6, Fig. 6.1 right & Fig. 6.4; §9(4)). [arXiv](https://arxiv.org/html/2510.07078v2#S9)
9. E. Milman and J. Neeman, *The Gaussian Double-Bubble and Multi-Bubble Conjectures*, Ann. of Math. (2) **195** (2022), no. 1, 89–206, DOI `10.4007/annals.2022.195.1.2`. [Journal](https://annals.math.princeton.edu/2022/195-1/p02)
10. E. Milman and B. Xu, *Standard bubbles (and other Möbius-flat partitions) on model spaces are stable*, `arXiv:2504.11185v1` ((1.2), Thm. 2.9, (2.4)–(2.5)). [arXiv](https://arxiv.org/html/2504.11185v1#S2.SS6)
11. K. Pankrashkin, *Spectra of Schrödinger operators on equilateral quantum graphs*, Lett. Math. Phys. **77** (2006), no. 2, 139–154, DOI `10.1007/s11005-006-0088-0` (`arXiv:math-ph/0512090`). [arXiv](https://arxiv.org/abs/math-ph/0512090)
12. D. A. Reinelt and A. M. Kraynik, *Simple shearing flow of a dry Kelvin soap foam*, J. Fluid Mech. **311** (1996), 327–343 (p. 328, discussion below Fig. 1). [DOI](https://doi.org/10.1017/S0022112096002613)
13. D. Valtorta, *Sharp estimate on the first eigenvalue of the $p$-Laplacian on compact manifold with nonnegative Ricci curvature*, Nonlinear Anal. **75** (2012), no. 13, 4974–4994, DOI `10.1016/j.na.2012.04.012` (`arXiv:1102.0539`, Thm. 1.2). [arXiv](https://arxiv.org/abs/1102.0539)
