# Diluting Drift with Uniform Measures on Distinct Isometries

## Abstract

Both large-cardinality questions of Fujiwara and Tanaka (`arXiv:2610.19787v2`, Questions 7.9 and 7.12) have negative answers in every real hyperbolic dimension $n \ge 2$. In the fixed group $\Gamma(2)$ of the thrice-punctured sphere, the joint minimal displacement is exactly $2\operatorname{arsinh}\sqrt{k}$, while the drift is positive and $O((\log k)/k)$ (with relative drift $\ell/L = O(1/k)$). We obtain the same decay rates with four explicit rational generators of a varying torsion-free cocompact closed genus-two surface group, where each support generates the entire uniform lattice. In contrast, a fixed torsion-free uniform Fuchsian lattice, or a free group in its fixed word metric, admits a cardinality-independent **absolute** drift gap. The distinction follows from a variational formula for symmetric drift in metrics of negative type. Planar Helly's theorem and a Jørgensen matrix-box packing estimate establish the sharp optimal orders $\kappa^*(m) \asymp 1/m$ and $c^*(m) \asymp (\log m)/m$ for the relative and absolute constants on the hyperbolic plane (allowing torsion and orientation-reversing isometries). A sparse axial family destroys a **relative** gap even on the standard free tree, and on a fixed curve graph both constants can decay as $O(1/m)$. An independent unnumbered arithmetic question about fixed-cardinality drift spectra in Section 8.1 (Remark 8.3) has a negative answer by combining two published free-product drift computations of Mairesse and Mathéus.

## Priority, Scope & Attribution Note

- **Primary target**: K. Fujiwara and R. Tanaka, *Drift and joint minimal displacement for groups acting on hyperbolic spaces*, `arXiv:2610.19787v2` (19 October 2026), Questions 7.9 and 7.12 (§7.3) and Remark 8.3 (§8.1).
- **Clear separation of prior ingredients vs. new contributions**:
  - *Prior ingredients explicitly credited*: The stopping-time speed formula (Lemma 1) is the elementary direction of Forghani [F, Theorem 3.5]; the harmonic-cocycle minimum-energy identity (Lemma 2) is Erschler–Ozawa [EO, Lemma 2.2]; the hyperbolic Crofton negative-type realization is due to Robertson [Ro, Proposition 2.1, Lemma 2.4, Corollary 2.5] and Faraut–Harzallah [FH]; the one-holed torus Fricke trace classification is Goldman [Go, Theorem 4.1.2]; standard collar geometry is Buser [Bu]; two-generator discreteness is Jørgensen [J]; and the two exact numerical free-product speeds $1/4$ and $(\sqrt{5}-1)/4$ used in Section 7 are published results of Mairesse–Mathéus [Ma, §4.4, Theorem 4.2].
  - *New contributions here*: (1) Theorem A—simultaneous negative resolution of Questions 7.9 and 7.12 in every dimension $n \ge 2$ and every curvature pinching $a \ge 1$, both in the fixed torsion-free group $\Gamma(2)$ and via explicit rational $SL_2$ Fricke-doubled closed genus-two uniform lattices generating the entire lattice; (2) Theorem B—cardinality-independent absolute drift gaps for fixed free-group word metrics and fixed torsion-free cocompact Fuchsian lattices, sharply contrasted with sparse-power relative decay; (3) Theorems C and Corollary D—matching planar optimal orders $\kappa^*(m) \asymp 1/m$ and $c^*(m) \asymp (\log m)/m$ on $\mathbb{H}^2$ (including orientation-reversing isometries and torsion) via submeasure harmonic-energy transfer, planar Helly witnesses, and Jørgensen matrix-box packing; (4) the planar cone-point obstruction vs. dimension $n \ge 4$ normal-rotation $O(1/k)$ mechanism (§6), fixed curve-graph $O(1/m)$ Dehn-twist dilution (§7), and the assembly of Mairesse–Mathéus's two speeds into a negative answer to Remark 8.3.

## 1. Statements and conventions

For a finite inverse-closed set $U$ of distinct isometries, put $m = |U|$, $\mu_U = m^{-1}\sum_{u \in U} \delta_u$, and $L(U) = \inf_x \max_{u \in U} d(x, ux)$. Write $\ell(\mu) = \lim_N N^{-1} \mathbb{E}\, d(o, W_N o)$, where $W_N = g_1 \cdots g_N$ has independent increments of law $\mu$. This limit is independent of the basepoint by the triangle inequality, and also equals the almost sure limit by the subadditive ergodic theorem [K]. Write $t(g) = \lim_j d(o, g^j o)/j$, so $L(U) \ge t(g)$ for $g \in U$. Non-elementary walks of finite support here have strictly positive drift [MT, G]; we will only make their **positive** drifts approach zero.

In [FT, Cor. 7.8 / Th. 1.1], $X$ is an $n$-dimensional Hadamard manifold, $-a^2 \le K_X \le -1$, and $\langle U \rangle$ is discrete and not virtually nilpotent. The conclusion is $\ell(\mu_U) \ge \kappa(n, a, m) L(U)$. Corollary 7.10 / 1.2 assumes discreteness; in its detailed version virtually nilpotent groups give zero and all others give $\ell \ge c(n, a, m) > 0$. Neither result assumes freeness, torsion-freeness, cocompactness, a prescribed type of isometry, a minimal generating system, or membership of the identity in $U$. The introduction takes $n, m \ge 2$; the detailed corollaries use natural numbers. Questions 7.9 and 7.12 in §7.3 ask for positive lower limits of the respective constants with $n, a$ fixed. Theorem 1.3 / Corollary 7.6 concerns a **fixed measure** and a varying action; it is not the dichotomy.

**Theorem A.** For each $n \ge 2$ and $a \ge 1$, both lower limits are zero for any choices of valid positive constants. For each large $m$ there are examples with $\ell/L = O(1/m)$ and $\ell = O((\log m)/m)$ simultaneously. One can keep a single cusped group and its action fixed, or require the generated group to be a torsion-free cocompact Fuchsian group and vary the action of the same abstract closed surface group. Cocompactness in the latter assertion refers to the plane.

A single parity would suffice; adding the identity to an identity-free support preserves $L$, multiplies drift by $m/(m + 1)$ (binomial time change), and covers the other parity. All constants implicit below are independent of $k$.

## 2. Regeneration and the fixed cusped example

**Lemma 1 (block bound).** Suppose an increment is of an exceptional type with probability $p > 0$. Write one cycle as $H_1 \cdots H_T B$, where $T$ counts ordinary increments before the exceptional increment, $B$ has the exceptional conditional law and the $H_i$ the ordinary conditional law, independently of $T, B$. Then
$$
\ell \le p\, \mathbb{E}\, d(o, H_1 \cdots H_T B o) \le p\,[\mathbb{E}\, d(o, H_1 \cdots H_T o) + \mathbb{E}\, d(o, Bo)].
$$
Indeed $\mathbb{P}(T = t) = p(1 - p)^t$, $\mathbb{E} T = (1 - p)/p$. At the end of $j$ cycles the elapsed time divided by $j$ converges to $1/p$; the sum of their displacements divided by $j$ converges to the mean cycle displacement. Along these times the almost sure speed is still $\ell$. All quantities are integrable for finite support. This is the elementary direction of the stopping-time speed formula; see [F]. In particular the denominator is $\mathbb{E}(T + 1)$, not $\mathbb{E} T$. For ordinary increments $A^{\xi_i}$ with symmetric independent exponents of variance $v$, $\mathbb{E} S_T^2 = v(1 - p)/p$ by conditioning. For the uniform law on $\{\pm 1, \ldots, \pm k\}$, $v = (k + 1)(2k + 1)/6$.

In the upper half-plane take
$$
P = \begin{pmatrix} 1 & 2 \\ 0 & 1 \end{pmatrix}, \quad
Q = \begin{pmatrix} 1 & 0 \\ 2 & 1 \end{pmatrix}, \qquad
U_k = \{P^{\pm j} : 1 \le j \le k\} \cup \{Q, Q^{-1}\}.
$$
In projective notation these generate precisely $\Gamma(2)$. Indeed any representative congruent to the identity mod $2$ has coprime first column $(x, y)$ of opposite parities, $x$ odd. If both are nonzero, subtract an even multiple of the smaller entry from the larger to bring the remainder to at most the smaller in absolute value; equality is impossible by parity. These are left multiplications by powers of $P, Q$. The maximum decreases until $y = 0$; the remainder is a signed power of $P$ up to the central sign. Discreteness follows from integral entries. On the real line nonzero powers of $P$ send $|x| < 1$ into $|x| > 1$, and nonzero powers of $Q$ send $|x| > 1$ into $|x| < 1$ (use reciprocals). The free-product ping-pong lemma for these two infinite cyclic factors gives freeness: a cyclically reduced alternating word can be conjugated by a power in its first factor to start and end in that factor, with no cancellation of the initial syllable. It then sends the other domain into the first. Thus this is a fixed torsion-free nonabelian free group, in particular not virtually nilpotent. The unit translation and $\left(\begin{smallmatrix} 2 & 1 \\ 1 & 1 \end{smallmatrix}\right)$ should not be substituted in this torsion-free claim: multiplying the latter on the left by the inverse unit translation gives a lower unit shear, and the two unit shears generate the modular group, with torsion.

For $z = x + iy$, the hyperbolic sines of half the displacements for $P^j, Q$ are $|j|/y, |z|^2/y$, respectively, by the half-plane distance formula and inversion. Hence
$$
L(U_k) = 2\operatorname{arsinh}\sqrt{k}: \quad \max(k/y, |z|^2/y) \ge \max(k/y, y) \ge \sqrt{k},
$$
with equality at $i\sqrt{k}$. At $o = i$ the ordinary parabolic run has displacement $2\operatorname{arsinh}|S_T|$ (since $P$ is parabolic and has no invariant geodesic axis, the hyperbolic displacement grows logarithmically rather than linearly in $|S_T|$); here $p = 1/(k + 1)$. Concavity of $\operatorname{arsinh}$ on the positive half-line and Cauchy–Schwarz give
$$
0 < \ell(\mu_{U_k}) \le \frac{2\operatorname{arsinh}\sqrt{kv} + 2\operatorname{arsinh} 1}{k + 1}.
$$
This already proves Theorem A except for the cocompact strengthening. An independent one-step proof uses $o = ik^2$: the powers move it by at most $2/k$; the two exceptional moves have displacement $2\operatorname{arsinh}(k^2)$. No limiting random walk or diffusion approximation is involved.

## 3. Axial and sparse blocks in a fixed Schottky group

Let $A, B$ be a free basis of a fixed rank-two free convex-cocompact Fuchsian group (so in particular the powers $A^{\pm j}$ and $B^{\pm 1}$ are pairwise distinct and the group is non-elementary), with $A$ hyperbolic, $o$ on its axis, $s = t(A) > 0$, $D = d(o, Bo)$. With $A, B$ in place of $P, Q$, $ks \le L(U_k) \le \max(ks, D)$, so equality with $ks$ holds eventually. Lemma 1 gives $\ell \le (s\sqrt{kv} + D)/(k + 1) = O(\sqrt{k})$. Thus $\ell/L = O(k^{-1/2})$, not an absolute-gap counterexample. Concrete rational examples are given by freezing the two matrices of §4 at $k = 2$.

For exponents $2^j$, $0 \le j < k$, the one-step bound gives
$$
\frac{\ell}{L} \le \frac{2[s(2^k - 1) + D]}{(2k + 2) 2^{k-1} s} = O(1/m).
$$
One exceptional axial exponent $M \ge k^2$ together with $k - 1$ consecutive exponents $1, \ldots, k - 1$ works as well, since the one-step relative bound is bounded by $(s(M + k(k - 1)/2) + D)/((k + 1)Ms) = O(1/k)$ uniformly once $M \ge k^2$. The geometric-series bound needs **no** cancellation estimate. The same proof with $s = D = 1$ works in the usual metric of $F_2 = \langle A, B \rangle$, giving the negative relative analogue of [FT, Th. 1.5 / Cor. 8.1] for a single tree, $\delta = 0, m_0 = 4$. Section 5 proves this order is sharp for these sparse examples and that **no** finite symmetric uniform supports on this fixed tree, generating non-elementary subgroups, can have drift tending to zero.

## 4. A rational genus-two double

Write $D_v = \operatorname{diag}(v, v^{-1})$, $C = \left(\begin{smallmatrix} 1 & -1 \\ 1 & 1 \end{smallmatrix}\right)$. For $k \ge 2$ put
$$
s = 1 + k^{-2}, \quad u = 8k^2, \qquad A = D_s, \quad
B = C D_u C^{-1} = \begin{pmatrix} h & j \\ j & h \end{pmatrix}, \quad
h = (u + u^{-1})/2, \quad j = (u - u^{-1})/2.
$$
The axes meet at $i$ (the second is the semicircle with endpoints $-1, 1$); the lengths are $2\log s, 2\log u$. Both transformations are hyperbolic. They pair disjoint closed half-planes: for $A$ use $|z| \le 1/s, |z| \ge s$; for $B$ use the $C$-images of $|z| \le 1/u, |z| \ge u$. The latter have $(u - 1)/(u + 1) \le |Cz| \le (u + 1)/(u - 1)$, strictly inside the first annulus since $u > (s + 1)/(s - 1)$. Thus these are classical Schottky generators. To identify precisely the convex core and its boundary, write $K = ABA^{-1}B^{-1}$. Direct multiplication gives
$$
\operatorname{tr} K = 2 - (s - s^{-1})^2 j^2 < -5,
$$
since $s - s^{-1} \ge k^{-2}$ and $j > u/3$. The traces of $A, B, AB$ all exceed two. Goldman's one-holed torus Fricke criterion [Go, Th. 4.1.2], with the commutator trace strictly below $-2$, says that this marked group uniformizes the interior with funnels of a compact hyperbolic one-holed torus $T$ with geodesic boundary; the boundary word is the commutator up to inversion/conjugacy. In particular the axis of $K$ is a boundary lift of its convex core. This also proves discreteness and faithfulness independently of ping-pong.

If $K = (K_{ij})$, set $R = 2K - (\operatorname{tr} K) I$. It has trace zero, determinant $4 - (\operatorname{tr} K)^2 < 0$, and real rational entries. The anti-Möbius map $z \mapsto R(\bar{z})$ is reflection in that boundary lift: it fixes the two eigenpoints of $K$ individually and is an orientation-reversing involution. Equivalently diagonalize $K$ over the reals; the map then acts as reflection in the vertical axis. Now define
$$
\Gamma_k = \langle A, B, A' = R A R^{-1}, B' = R B R^{-1} \rangle < \mathrm{PSL}_2(\mathbb{R}).
$$
All four displayed representatives have rational entries and determinant one. Glue $T$ to its mirror by the identity on the boundary. Reflection coordinates across a geodesic give a smooth constant-curvature metric with no cone points; the double is compact, oriented, and has genus two by Euler characteristic. Its complete simply connected universal cover is the hyperbolic plane. Developing across the specified boundary lift reflects the second copy in that geodesic, so the two vertex-group actions are exactly the displayed pair and the conjugated pair. More explicitly, take the marking basepoint on the chosen lift and apply van Kampen: the two vertex groups generate, with common boundary subgroup identified since $R$ commutes with $K$. Thus the displayed group is the deck group of the closed double. It is discrete, faithful, torsion-free, and cocompact, and every nonidentity element is hyperbolic. No arithmetic-lattice property is used or asserted. In particular, the first pair **alone is not cocompact**.

For the uniform walk use
$$
V_k = \{A^{\pm j} : 1 \le j \le k\} \cup \{B^{\pm 1}, (A')^{\pm 1}, (B')^{\pm 1}\}.
$$
There are $2k + 6$ distinct elements: the two vertex groups intersect in the boundary cyclic group by the amalgam normal form, and the individual generators and their nonzero powers are not boundary powers, as seen in the abelianization of each free vertex group. The generated group is all of $\Gamma_k$. The following bounds make explicit that no hidden collar-length assumption occurs. In the maximum row-sum norm, both $A^{\pm 1}$ have norm at most $2$, and $B^{\pm 1}$ norm $u$. Thus $\|K\| \le 4u^2$, and $\|R\|, \|R^{-1}\| \le 16u^2$ (indeed $R^{-1} = -R/\det R$). Each exceptional generator or inverse has norm at most $256 u^5$. For a determinant-one real matrix $g$,
$$
\cosh d(i, gi) = \tfrac{1}{2} \sum_{v, w} g_{vw}^2 \le 2 \|g\|^2.
$$
Consequently their displacements are at most $D_* = 2\log(512 u^5)$. Each ordinary step costs at most $2k\log(1 + k^{-2}) \le 2/k$. Therefore
$$
2\log u \le L(V_k) \le \max(2/k, D_*), \qquad 0 < \ell(\mu_{V_k}) \le 2/k + 6 D_* / (2k + 6).
$$
In particular $L(V_k) = \Theta(\log k)$, $\ell = O((\log k)/k)$ and $\ell/L = O(1/k)$. Lemma 1 separately gives an ordinary *cycle* displacement at most $2\log(s)\sqrt{(k/3)v} = O(k^{-1/2})$. The short simple geodesic has length $\varepsilon = 2\log s \asymp k^{-2}$, with collar half-width $\operatorname{arsinh}(1/\sinh(\varepsilon/2)) = \log(1/\varepsilon) + O(1)$ [Bu]; $B$'s axis crosses it and has length $O(\log(1/\varepsilon))$. Thus the crossing-length *upper* bound is constructed, not inferred from the collar lemma's lower bound. This is a family of different geometric representations, not degeneration of a fixed closed metric.

Finally embed the plane totally geodesically in $\mathbb{H}^n$ using the Lorentz model and extend its $\mathrm{SO}^+(2, 1)$ matrices by the identity on the normal coordinates. The injection has closed image and continuous inverse on that image; discreteness is preserved. Orbit distances from a point of the plane do not change. Nearest-point projection to the plane is equivariant and nonexpanding, so even $L$ is unchanged. In higher dimension these plane groups are not cocompact on the ambient space. Curvature $-1$ is admissible for **every** $a \ge 1$. This completes Theorem A.

## 5. A fixed-metric obstruction: comparing four-point submeasures

**Lemma 2 (harmonic energy [EO, Lemma 2.2]).** The following is the minimum-norm formulation of the harmonic-cocycle identity of Erschler and Ozawa; we give a direct proof to record the submeasure inequality. Suppose $d(o, go) = \|b(g)\|^2$, where $b(gh) = b(g) + \pi(g) b(h)$ for an orthogonal representation on a real Hilbert space. For a symmetric finite law $\mu$,
$$
\ell(\mu) = \inf_v \sum_g \mu(g) \|b(g) + \pi(g) v - v\|^2.
$$
In particular, if $\mu \ge \sum_i s_i \nu_i$ pointwise, with $\nu_i$ symmetric probability laws and $s_i \ge 0$, then $\ell(\mu) \ge \sum_i s_i \ell(\nu_i)$.

*Proof.* One may first prove the identity for $\mu' = (\delta_e + \mu)/2$: both the infimum and the speed are halved, the latter by binomial thinning. Hence assume $P = \sum \mu(g) \pi(g)$ is self-adjoint with $0 \le P \le I$. Write $v_0 = \sum \mu(g) b(g)$, $E = \sum \mu(g) \|b(g)\|^2$. The cocycle sum for $W_N$ has diagonal terms $NE$. For increments $i < j$ the expected cross inner product equals $-\langle v_0, P^{j-i-1} v_0 \rangle$, using $\pi(g^{-1}) b(g) = -b(g^{-1})$, symmetry and independence. Thus
$$
\ell = E - 2\sum_{l \ge 0} \langle v_0, P^l v_0 \rangle = E - 2\int_{[0, 1]} (1 - t)^{-1}\, d\sigma_{v_0}(t).
$$
Here the nonnegative triangular weights $(1 - (l + 1)/N)_+$ increase to $1$, and the integral is finite since the speed is nonnegative. Expanding the energy on the right side of the claimed identity yields $E + 2\langle (I - P)v, v \rangle - 4\langle v_0, v \rangle$. Its infimum is the last displayed expression: Cauchy–Schwarz after applying $(I - P)^{\pm 1/2}$ gives the lower bound and $v = (I - P)^{-1} \mathbf{1}_{[0, 1-\eta]}(P) v_0$ attains it in the limit $\eta \downarrow 0$. This proves the lemma, including the comparison by taking the infimum of a sum. No assertion about comparison for arbitrary metrics is needed.

The tree metric has the required realization: use the signed edge-path vector from $o$ to $go$ in the space of square-summable oriented edge coordinates (one coordinate per unoriented edge, choose orientations). Translation acts by signed permutations and cancellation proves the cocycle identity. For $\mathbb{H}^2$ one uses hyperbolic Crofton measure on half-planes [Ro, FH]: the invariant measure of half-planes separating two points is a positive constant times their distance. With the normalizing constant absorbed, the difference of their half-plane membership indicators has squared norm exactly their distance. This is the requisite cocycle, even if either indicator alone is not square-integrable.

**Theorem B.** For a fixed nonabelian free group with standard free-basis tree, there is a positive absolute drift gap for *all* symmetric uniform sets generating non-elementary subgroups, without a cardinality bound. The conclusion holds also for any other fixed finite word metric on that group. For a torsion-free discrete Fuchsian group all of whose nonidentity elements have translation length at least $\sigma > 0$, the hyperbolic-plane drift has an absolute gap bounded below by a universal constant times $\sigma$. In particular closed surface metrics cannot be kept fixed in the absolute-gap counterexample.

*Proof.* Take $\sigma = 1$ in the tree. Nontrivial elements partition into maximal cyclic centralizers. In the tree they act by translations on axes, and commuting elements have the same axis, with cyclic translation group since the vertex action is free. In the plane use the two boundary fixed points, discreteness and torsion-freeness: the orientation-preserving endpoint-swapping isometry would be a half-turn, and translations on a common axis form a discrete cyclic group. A pair from different classes generates a non-elementary subgroup: a discrete elementary subgroup containing a hyperbolic isometry is virtually cyclic (a cyclic parabolic group is excluded); in the tree a virtually cyclic subgroup of a free group is cyclic. By [FT, Th. 1.5 or 1.1] for **four** elements there is a constant $\eta > 0$ independent of the elements such that the uniform law on any discrete non-elementary quartet $W = \{g, g^{-1}, h, h^{-1}\}$ satisfies the joint-displacement lower bound $\ell(\mu_W) \ge \eta L(W)$, and hence in particular $\ell(\mu_W) \ge \eta \max(t(g), t(h))$ since $L(W) \ge \max(t(g), t(h))$. In the tree $\eta$ may depend on the ambient rank.

Discard the identity if present for counting; there are $d = \lfloor m/2 \rfloor$ inverse pairs, $d \ge 2$, and at least two colors (maximal cyclic classes). If the largest color has $r \ge d/2$ inverse pairs, one of them is an absolute power at least $r$ of a primitive generator of that cyclic group, thus of translation length at least $r\sigma$. Select it together with an outside pair. Their quartet has mass $4/m$ and Lemma 2 gives drift at least $4\eta r\sigma/m$. Otherwise greedily form disjoint pairs of different colors until no further match exists. At most $r$ pairs of inverses remain unmatched, hence there are at least $(d - r)/2 > d/4$ disjoint quartets. Lemma 2 yields at least $\eta\sigma d/m$ for the original drift. Both cases give at least $2\eta\sigma/5$, since $m \le 2d + 1$. A fixed change of finite word metric is bilipschitz and preserves a positive absolute lower bound. A compact surface has positive systole. This proves the assertions.

Using the unweakened quartet estimate $\ell(\mu_W) \ge \eta L(W)$ directly (which remains positive even when individual generators are parabolic and have $t = 0$), for the sparse support of §3 taking the largest axial power and $B$ as the quartet $W$ gives $L(W) = L(U_k)$ for all sufficiently large $k$, yielding a matching $\ell/L \ge 4\eta/m$. The same unweakened quartet bound $\ell(\mu_W) \ge \eta L(W)$ applies to $\{P^{\pm k}, Q^{\pm 1}\}$ in §2 (where $t(P^k) = t(Q) = 0$ yet $L(W) = 2\operatorname{arsinh}\sqrt{k} = L(U_k)$) and to $\{B^{\pm 1}, A^{\pm 1}\}$ in §4 (where $L(W) \ge 2\log u$ is comparable to $L(V_k)$). Thus in these examples the relative order is exactly $1/m$, and in §§2 and 4 the absolute order is exactly $(\log m)/m$. This is not a claim of a universal optimal rate for all pinched metrics.

**Theorem C (sharp planar relative order).** On the real hyperbolic plane, including orientation-reversing isometries, a discrete non-virtually-nilpotent group generated by a symmetric $m$-point set satisfies $\ell(\mu_U) \ge c_0 L(U)/m$ with an absolute $c_0 > 0$. Hence the order of the best relative constant on the constant-curvature plane is exactly $1/m$. This lower bound is not asserted for variable curvature or all dimensions.

*Proof.* Each sublevel set $\{x : d(x, ux) \le R\}$ is geodesically convex, by convexity of distance along two geodesics in a Hadamard space. For $R < L(U)$ their full intersection is empty. In the Klein model they are ordinary convex subsets of the disk, so planar Helly gives three or fewer with empty intersection. Let $R \uparrow L(U)$ and pass to a repeated subfamily (there are finitely many). Thus some $E \subset U$, $|E| \le 3$, has $L(E) = L(U)$.

We also need a bounded witness to non-elementarity; Helly alone does not give it. First suppose all generators preserve orientation. A hyperbolic generator together with a generator not preserving its endpoint pair generates a non-elementary group, by discreteness and the classification of elementary Fuchsian groups. Such an outsider exists, since the whole group is non-elementary. The same argument for a parabolic generator uses its unique fixed point. If all nonidentity generators are elliptic and one is not a half-turn, take it and another with a different center. A finite group fixes an interior point, a parabolic elementary group fixes a boundary point, and a two-ended elementary group preserves an endpoint pair; the chosen pair satisfies none of these conditions. Finally if all are half-turns, their centers cannot lie on one geodesic, since then all would preserve it. Choose three noncollinear centers. Two distinct half-turns have hyperbolic product with axis through their centers; the third does not preserve that line. This supplies at most three generators in all cases.

In the general case the orientation-preserving subgroup has index at most two and is still non-elementary. Its Schreier generators with transversal $\{1, t\}$, for $t \in U$ reversing orientation, are words of length at most three in $U$ (omit $t$ in the orientable case). Apply the preceding argument to this finite generating family, adjoining inverses if necessary. The letters in three witness words account for at most nine original generators up to inverse. Put these letters and $E$ into $V \subset U$ and close under inversion. Then $|V| \le 24$, $\langle V \rangle$ is discrete non-elementary, and $L(V) = L(U)$. Set $c_0 = \min_{2 \le j \le 24} \kappa(2, 1, j) > 0$ using the fixed-cardinality constants of [FT]. Lemma 2 now gives $\ell(\mu_U) \ge (|V|/m) \ell(\mu_V) \ge c_0 L(U)/m$. The sparse Schottky upper bound and identity thinning give the matching order. In particular the planar absolute gap is at least a constant times $1/m$ by Margulis; the additional packing argument below supplies the logarithmic factor.

**Corollary D (sharp planar absolute order).** For all sufficiently large $m$, the best absolute gap on the constant-curvature hyperbolic plane is comparable to $(\log m)/m$, even with torsion and orientation-reversing generators allowed.

*Proof.* We prove the missing cardinality bound $m \le C e^{16 L(U)}$ for an absolute $C$. Conjugate a trial basepoint to $i$ and write $D = \max_U d(i, ui)$. Use the Euclidean operator norm on two-by-two matrices. An isometry of either orientation has a real representative of determinant $+1$ or $-1$, acting by a fractional linear map on $z$ or $\bar{z}$, respectively. Its squared Frobenius norm is $2\cosh d(i, gi)$ (the negative-determinant case follows by composing with the reflection $z \mapsto -\bar{z}$ fixing $i$). Thus both its operator norm and that of its inverse are at most $\sqrt{2} e^{d(i, gi)/2}$.

We first separate the identity from the rest of the orientation-preserving subgroup $\Gamma^+$. Suppose a lift $G$ of a nontrivial $g \in \Gamma^+$ has $\|G - I\| = \epsilon \le 1/4$. Then $\|G^{-1}\| \le 2$, $\|G^{-1} - I\| \le 2\epsilon$, and $g$ is not a half-turn. By the elementary-group classification used above there is a generator $h$ of $\Gamma^+$ from the Schreier family such that $\langle g, h \rangle$ is non-elementary: otherwise *all* generators would preserve the same fixed point, endpoint pair, or elliptic center dictated by $g$. Here $d(i, hi) \le 3D$. For a lift $H$ we have $\|H\| \|H^{-1}\| \le 2 e^{3D}$. The exact identity
$$
[G, H] - I = (G - I) H G^{-1} H^{-1} + H (G^{-1} - I) H^{-1}
$$
bounds its norm by $8\epsilon e^{3D}$. Also $|\operatorname{tr} G - 2| \le 2\epsilon$ and $|\operatorname{tr} G + 2| \le 5$. Jørgensen's inequality therefore gives $1 \le 10\epsilon + 16\epsilon e^{3D} \le 26\epsilon e^{3D}$. Including the case $\epsilon > 1/4$, every nonidentity lift of a nontrivial element has $\|G - I\| \ge e^{-3D}/26$.

Choose one representative per generator and separate them by determinant sign. Two different matrices $V, W$ of the same sign in one such list represent distinct isometries and $V^{-1} W$ represents a nontrivial element of $\Gamma^+$ (real matrices commute with conjugation). Therefore
$$
\|V - W\| \ge (26\sqrt{2})^{-1} e^{-7D/2}.
$$
All four entries of each representative lie in $[-\sqrt{2} e^{D/2}, \sqrt{2} e^{D/2}]$. The maximum entry norm is at least half the operator norm, so partitioning this box into cubes of side $e^{-7D/2}/(104\sqrt{2})$ bounds either list by $C' e^{16D}$. Let $D \downarrow L(U)$, absorbing both signs into the constant. Theorem C now gives the lower bound for large $m$, while the fixed $\Gamma(2)$ supports give the upper bound in both parities. This sharpness statement concerns $X = \mathbb{H}^2$ (equivalently the original class when $n = 2, a = 1$), not all pinched Hadamard manifolds.

## 6. Rotations: the cost of leaving a cone point

In a discrete Fuchsian group let $r$ be rotation of angle $2\pi/k$ about $o$, and let $b$ be hyperbolic. Take $U = \langle r \rangle \cup \{b, b^{-1}\}$, $m = k + 2$, $D = d(o, bo)$. The elementary upper bound is $2D/m$, **not** $O(1/k)$ with a uniform constant unless $D$ can be controlled. In fact $D \ge 2\log k - O(1)$: the group generated by $r, b$ is non-elementary for $k > 2$. Jørgensen's trace inequality [J] gives
$$
1 \le |\operatorname{tr}^2 r - 4| + |\operatorname{tr}[r, b] - 2| = 4\sin^2(\pi/k) \cosh^2(D/2).
$$
For the identity, center $r$ at $i$ and decompose $b$ into rotations about $i$ and an axial translation of length $D$; multiplication, or the trace of opposite rotations about points distance $D$ apart, gives the commutator term $4\sin^2(\pi/k)\sinh^2(D/2)$.

This cost really appears in the speed. Set $j = \lfloor k/4 \rfloor$ for $k \ge 8$. The angle of $r^j$ is bounded away from zero and $\pi$, so $r^{\pm j}, b^{\pm 1}$ are four distinct isometries generating a non-elementary subgroup. With $\rho = d(o, x)$, $\sinh(d(x, r^j x)/2) = \sin(\pi j/k) \sinh \rho$. Thus $2\rho \le d(x, r^j x) + C$ with absolute $C$ (use $\operatorname{arsinh}(c\sinh\rho) \ge \rho + \log c$, $0 < c \le 1$). Since $D \le 2\rho + d(x, bx)$, this quartet has $L \ge (D - C)/2$. Applying Lemma 2 and Cor. 7.8 at size four gives $\ell \ge 2\kappa(2, 1, 4)(D - C)/m$. Hence the suggested order $1/k$ does **not** hold for this planar construction.

For an example attaining order $(\log k)/k$, use the orientation-preserving $(2, 3, k)$ triangle group for $k > 6$. Let $S, T$ be the order-two and order-three vertex rotations, with $ST$ rotating about the third vertex (up to orientation); choose $r = (ST)^{-1}$ or its inverse with positive elementary angle. The reflected hyperbolic triangle tessellates the plane, giving discreteness. Set $b = [S, T]$. Choosing lifts, the commutator trace is $0^2 + 1^2 + 4\cos^2(\pi/k) - 2 > 2$ for $k > 6$. By the hyperbolic cosine law for angles, each distance from the third vertex to one of the other two has $\cosh$ bounded above by $C/\sin(\pi/k)$ (the remaining angles are fixed). Thus each letter $S, T$ or inverse costs $O(\log k)$ at $o$, and $D = O(\log k)$. The preceding lower and upper bounds match. The groups vary with the torsion orders.

In dimensions $n \ge 4$ a distinct elliptic mechanism genuinely gives $O(1/k)$: a cyclic rotation group of order $k$ in a normal two-plane fixes an entire $\mathbb{H}^2$ pointwise. Add the two fixed discrete Schottky generators $A, B$ from §4 frozen at $k = 2$ (or any fixed discrete non-elementary hyperbolic pair on $\mathbb{H}^2$, since independence alone does not guarantee discreteness) and their inverses, extended trivially in the normal directions. The group is a discrete direct product with a finite cyclic factor; the projected walk on the plane is the fixed four-point walk thinned by $4/(k + 4)$, giving exactly that factor times its positive drift. This is not the planar triangle-group argument.

## 7. Curve graphs and the separate arithmetic question

Fix a closed orientable surface $\mathcal{S}$ of genus at least two, an essential simple curve $\alpha$, its Dehn twist $T$, and a pseudo-Anosov $f$. Use $U_k = \{T^{\pm j} : 1 \le j \le k\} \cup \{f, f^{-1}\}$. The twist has infinite order and fixes the vertex $\alpha$; it is **elliptic**, not parabolic, on this graph. Pseudo-Anosovs have positive stable length [MM]. The generated group is fixed and not virtually cyclic: in a virtually cyclic group any two infinite-order elements have equal nonzero powers after passing to a finite-index cyclic subgroup and allowing different exponents; $T$'s powers fix a vertex, while nonzero powers of $f$ act loxodromically. With $D = d(\alpha, f\alpha)$ we have
$$
t(f) \le L(U_k) \le D, \qquad 0 < \ell(\mu_{U_k}) \le 2D/(2k + 2).
$$
These are precisely the positive branches of [FT, Th. 1.6 / 8.5; Cor. 1.7 / 8.6], for the fixed surface and curve graph; neither constant can have a positive large-cardinality lower limit. We do not infer a corresponding result in a mapping class group word metric.

In [FT] the only numbered `question` environments are 7.9 and 7.12. There is, however, a separate unnumbered question in Section 8.1 (Remark 8.3): for a fixed non-elementary hyperbolic group $G$, fixed finite symmetric generating set $U_0$, and fixed integer $m \ge 4$, must the drift spectrum of Corollary 8.2—taken over all finite symmetric subsets $U \subset G$ of cardinality $|U| \le m$ generating non-elementary subgroups (not necessarily all of $G$)—lie in $r\mathbb{Z}$ for some real $r$? The answer in general is negative, as follows by combining two published free-product drift computations of Mairesse–Mathéus [Ma, §4.4, Th. 4.2 and the first table after (32)]. Take
$$
G = C_3 * C_3 * C_4 * C_4, \qquad U_0 = \bigcup_{i=1}^4 (G_i \setminus \{1\}).
$$
This group is virtually free and non-elementary, hence hyperbolic (e.g., the kernel of the map to the product of its finite factors acts freely on the Bass–Serre tree with finite quotient). The fixed word length with respect to $U_0$ is precisely syllable length by free-product normal form; this is also the metric in [Ma, §2]. Take the symmetric four-element support of the positive and negative standard generators of the first two factors, then of the last two. Both supports satisfy $|U| = 4 \le m$ for every $m \ge 4$, and each generates a non-elementary subgroup ($C_3 * C_3$ and $C_4 * C_4$, respectively). The respective published speeds from [Ma] are $1/4$ and $(\sqrt{5} - 1)/4$. Since their ratio is irrational, they cannot both belong to any $r\mathbb{Z}$. The two numerical speeds are quoted results from 2007, not new computations; our observation is their assembly into a negative answer to Remark 8.3. This does not affect the discreteness conclusion with bounded $m$ in Corollary 8.2, nor the narrower free-basis result [KKS]. In fact [KKS, Th. D(1)] puts $2d\lambda$ in $\mathbb{Z}[1/(2d - 1)]$ for rank $d$ and stretching factor $\lambda$; membership in that localization alone does not imply a uniform denominator. There is no companion arithmetic or cardinality question stated in the mapping class group subsection.

## Verification

The accompanying standalone Python 3.9 script `verify_hyperbolic_drift_dilution.py` (standard library only, exact integer and rational arithmetic, zero floating-point operations) independently verifies:
- exact $\Gamma(2)$ shear displacements and optimal basepoint height, plus $9$ explicit rational closed genus-two Fricke doubles (commutator trace, reflection axis orthogonality, rational determinant-one lifts, and matrix row-norm bounds);
- exact renewal variances ($40$ cases), stopping-time laws ($80$ cases), dyadic scale upper envelopes ($128$ cases), cyclic color matching bounds, and the Mairesse–Mathéus free-product recurrence polynomials.

Run commands:
```sh
python -B -S verify_hyperbolic_drift_dilution.py
python -B -S -O verify_hyperbolic_drift_dilution.py
python -B -S verify_hyperbolic_drift_dilution.py --mutate
```

## References

- [FT] K. Fujiwara and R. Tanaka, *Drift and joint minimal displacement for groups acting on hyperbolic spaces*, [arXiv:2610.19787v2](https://arxiv.org/abs/2610.19787v2), 19 October 2026.
- [BF] E. Breuillard and K. Fujiwara, *On the joint spectral radius for isometries of non-positively curved spaces and uniform growth*, [Ann. Inst. Fourier 71 (2021), 317–391](https://doi.org/10.5802/aif.3374). Geometric displacement bounds do not assert a cardinality-free drift bound.
- [K] J. F. C. Kingman, *The ergodic theory of subadditive stochastic processes*, [JRSS B 30 (1968), 499–510](https://doi.org/10.1111/j.2517-6161.1968.tb00749.x).
- [F] B. Forghani, *Asymptotic entropy of transformed random walks*, [Ergodic Theory Dynam. Systems](https://doi.org/10.1017/etds.2015.90), [arXiv:1410.0457](https://arxiv.org/abs/1410.0457). The speed time-change identity predates the present problem.
- [MT] J. Maher and G. Tiozzo, *Random walks on weakly hyperbolic groups*, [J. Reine Angew. Math. 742 (2018), 187–239](https://arxiv.org/abs/1410.4173), Th. 1.2.
- [G] S. Gouëzel, *Exponential bounds for random walks on hyperbolic spaces without moment conditions*, [Tunis. J. Math. 4 (2022), 635–671](https://arxiv.org/abs/2102.01408), Th. 1.1.
- [AG] A. Azemar, V. Gadre, S. Gouëzel, T. Haettel, P. Lessa, and C. Uyanik, *Random walk speed is a proper function on Teichmüller space*, [J. Mod. Dyn. 19 (2023), 815–832](https://arxiv.org/abs/2212.06581), Th. 3.3. The law is fixed there, unlike §4.
- [Az] A. Azemar, *Bounds for the random walk speed in terms of the Teichmüller distance*, [arXiv:2305.04627](https://arxiv.org/abs/2305.04627). These refinements also fix the law.
- [Go] W. M. Goldman, *Trace coordinates on Fricke spaces of some simple hyperbolic surfaces*, [EMS, 2009](https://arxiv.org/abs/0901.1404), Th. 4.1.2.
- [Bu] P. Buser, *Geometry and Spectra of Compact Riemann Surfaces*, [Birkhäuser](https://doi.org/10.1007/978-0-8176-4992-0), Chs. 3–4 (pants and collar geometry).
- [J] T. Jørgensen, *On discrete groups of Möbius transformations*, [Amer. J. Math. 98 (1976), 739–749](https://doi.org/10.2307/2373814).
- [Ro] G. Robertson, *Crofton formulae and geodesic distance in hyperbolic spaces*, [J. Lie Theory 8 (1998), 163–172](https://arxiv.org/abs/1302.5790).
- [FH] J. Faraut and K. Harzallah, *Distances hilbertiennes invariantes sur un espace homogène*, [Ann. Inst. Fourier 24 (1974), 171–217](https://www.numdam.org/item/AIF_1974__24_3_171_0/).
- [MM] H. Masur and Y. Minsky, *Geometry of the complex of curves I: Hyperbolicity*, [Invent. Math. 138 (1999), 103–149](https://arxiv.org/abs/math/9804098).
- [Ma] J. Mairesse and F. Mathéus, *Random walks on free products of cyclic groups*, [J. London Math. Soc. 75 (2007), 47–66](https://doi.org/10.1112/jlms/jdl006); [author preprint](https://arxiv.org/abs/math/0509211).
- [KKS] V. Kaimanovich, I. Kapovich, and P. Schupp, *The subadditive ergodic theorem and generic stretching factors for free group automorphisms*, [Israel J. Math. 157 (2007), 1–46](https://arxiv.org/abs/math/0504105), Th. D.
- [EO] A. Erschler and N. Ozawa, *Finite-dimensional representations constructed from random walks*, [Comment. Math. Helv. 93 (2018), 555–586](https://arxiv.org/abs/1609.08585), Lemma 2.2.
