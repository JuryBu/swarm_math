# Stabilization of Second Integral Homology in Generalized Kummer Varieties

## Abstract

Adjoining distinct fixed points with zero sum to a length-three subscheme defines a stabilization map away from a locus of complex codimension two. On the zero-sum fibers of the Hilbert schemes of an abelian surface, this map induces an isomorphism on second integral homology in every length at least three. The proof analyzes the low-degree integral homology of the unordered reduced configuration space via its orbifold/deck fundamental group. Beyond classes coming from length three, the remaining generators—a disjoint-transposition Schur class and, uniquely in length four, a mixed family of four two-torsion classes—are represented by tori around the simple collision divisor, all of which bound solid tori after resolving that divisor. In particular, $H_2(\operatorname{Kum}_{m-1}(A), \mathbb{Z}) \cong \mathbb{Z}^7$ and the topological Brauer group $H^3(\operatorname{Kum}_{m-1}(A), \mathbb{Z})_{\mathrm{tors}}$ vanishes for every $m \ge 3$, answering Question 1.4 of Hartlieb and Verni (`arXiv:2512.14262v2`) in the affirmative.

## 1. The Statement and the Open Pair

Let $A$ be a complex abelian surface, $m \ge 3$, and set $X_m = (A^{[m]} \to A)^{-1}(0)$, where the morphism takes the sum of the underlying zero-cycle in $A$. Our subscript denotes **length**: $X_m = \operatorname{Kum}_{m-1}(A)$ is a smooth projective hyper-Kähler manifold of complex dimension $2m - 2$. Throughout, homology is taken with integral coefficients unless stated otherwise.

**Theorem.** Fix a reduced set $P \subset A$ of $m - 3$ distinct points summing to zero (empty for $m = 3$). Let $j \colon X_3^\circ \hookrightarrow X_3$ be the inclusion of the open locus of subschemes whose support is disjoint from $P$, and let $a \colon X_3^\circ \to X_m$ be the morphism adjoining $P$. Then $j_* \colon H_2(X_3^\circ) \to H_2(X_3)$ is an isomorphism, and the resulting stabilization map
$$
a_* (j_*)^{-1} \colon H_2(X_3) \longrightarrow H_2(X_m)
$$
is an isomorphism. Consequently, $H_2(X_m) \cong \mathbb{Z}^7$ and $H^3(X_m, \mathbb{Z})_{\mathrm{tors}} = 0$ for every $m \ge 3$.

Such sets $P$ always exist: pick general opposite pairs $\{p, -p\}$ disjoint from $A[2]$, together with $\{0\}$ when $m - 3$ is odd. The essential point is surjectivity on *integral* homology, not the classical equality of Betti numbers. Hartlieb and Verni [HV] established vanishing for all odd lengths $m$ via exponent bounds and posed Question 1.4 asking whether $H^3(\operatorname{Kum}_{2n+1}(A), \mathbb{Z})_{\mathrm{tors}} = 0$ holds for even lengths $m = 2n + 2 \ge 4$ as well. We reduce every $m \ge 3$ directly to the corrected fourfold torsion-freeness theorem of Kapfer and Menet in length three [KM20, Theorem 1].

Let $V_m \subset X_m$ be the open locus of subschemes supported on at least $m - 1$ distinct points, let $F_m \subset V_m$ be the reduced locus (distinct points), and set $D_m = V_m \setminus F_m$. The complement $X_m \setminus V_m$ has complex codimension at least two in $X_m$ ([HV, Lemma 3.1]; for a partition $\lambda = (\lambda_1, \dots, \lambda_s)$ of $m$, the weighted-sum zero fiber on $s$ distinct points has dimension $2(s - 1)$ and the product of Briançon punctual Hilbert fibers has dimension $\sum (\lambda_i - 1) = m - s$, giving total dimension $m + s - 2$ and complex codimension $m - s \ge 2$). Removing a closed analytic subset of complex codimension at least two from a smooth complex manifold induces an isomorphism on $H_2$: pick a Whitney stratification and apply relative transversality to compact chains of real dimension at most three (so the relative homology vanishes in degrees $\le 3$). We apply this both to $V_m \hookrightarrow X_m$ and to $j \colon X_3^\circ \hookrightarrow X_3$.

The simple collision divisor $D_m$ is smooth and connected. Its base parametrizes one double point $a \in A$ and $m - 2$ distinct unordered simple points $b_j \neq a$ with $2a + \sum b_j = 0$, and its fiber is the $\mathbb{P}^1$ of tangent directions at $a$; before quotienting by permutations of the simple points, the base is a connected Zariski-open subset of $A^{m-2}$ (solving for the last $b_j$). For $m = 3$, remove from $V_3$ all subschemes meeting $P$ to obtain the open pair $(V'_3, F'_3)$ with divisor $D'_3 = V'_3 \setminus F'_3$, and note $X_3 \setminus X_3^\circ$ has complex codimension at least two in $X_3$: for a fixed $p \in P$,

- three distinct points with one at $p$ have a two-dimensional locus $\{a, -p - a\}$;
- a double point at $p$ forces the third point to be $-2p$, giving one $\mathbb{P}^1$ if $3p \neq 0$ (and empty if $3p = 0$);
- a simple point at $p$ forces the double point $a$ to satisfy $2a = -p$ (at most $16$ choices away from $p$), each giving one $\mathbb{P}^1$;
- a triple point supported at $p$ occurs only when $3p = 0$ (notably $P = \{0\}$ for $m = 4$), and its fiber is the punctual Hilbert scheme $\operatorname{Hilb}^3(\mathbb{C}^2, 0)$ of dimension $2$ (a two-dimensional curvilinear open stratum plus the single non-curvilinear point $\mathfrak{m}_p^2$).

Thus every nonempty stratum of $X_3 \setminus X_3^\circ$ has complex dimension at most $2$ in the fourfold $X_3$, so $X_3 \setminus X_3^\circ$ (and likewise $V_3 \setminus V'_3$) has complex codimension at least $2$, leaving $D'_3$ connected and making $H_2(V'_3) \to H_2(V_3) \to H_2(X_3)$ and $j_* \colon H_2(X_3^\circ) \to H_2(X_3)$ isomorphisms, as well as $\pi_1(F'_3) \to \pi_1(F_3)$ an isomorphism. Adjoining $P$ defines a map of pairs
$$
(V'_3, F'_3) \longrightarrow (V_m, F_m)
$$
meeting $D_m$ transversely with multiplicity one: near a simple collision, the local Hilbert factor of the colliding pair separates from the disjoint points, with the same local difference coordinate and exceptional divisor on both sides (the zero-sum constraint involves only the center of mass). Under the oriented Thom isomorphism for ordinary pair homology (requiring no compactness of $D_m$), the induced map on relative $H_2$ is therefore the identity $H_0(D'_3) = \mathbb{Z} \to H_0(D_m) = \mathbb{Z}$.

## 2. The Fundamental Group of the Reduced Locus

Write $A = W/\Lambda$ with $W = \mathbb{C}^2$, $\Lambda \cong \mathbb{Z}^4$, and put
$$
Q_m = \ker\!\left(\mathbb{Z}^m \xrightarrow{\sum} \mathbb{Z}\right), \qquad L_m = Q_m \otimes \Lambda, \qquad \Gamma_m = L_m \rtimes S_m.
$$
The ordered zero-sum torus is covered by $W_0^m = \{w \in W^m : \sum w_i = 0\}$ with deck lattice $L_m$. Delete all affine collision flats $w_i - w_j \in \Lambda$ ($i \neq j$). This arrangement is locally finite and each flat has real codimension four, so by general position on compact disks of dimension at most three the complement is $2$-connected. Its quotient by the free action of $\Gamma_m$ is the unordered reduced locus $F_m$. By the spectral sequence of the universal cover, the classifying map induces natural isomorphisms $H_i(F_m) \cong H_i(\Gamma_m)$ for $i \le 2$. For $F'_3$, the forbidden lifts avoiding $P$ again form a locally finite arrangement of complex codimension-two affine flats; choosing lifts of the points of $P$ in $W$ summing to $0$ (adjusting one lift by a lattice vector) identifies the induced homomorphism $\Gamma_3 \to \Gamma_m$ up to conjugacy with the standard block inclusion.

In $S_m$-coinvariants of $Q_m$, all ordered roots $e_i - e_j$ ($i \neq j$) define the same class; for three distinct indices, $(e_i - e_j) + (e_j - e_k) = e_i - e_k$ forces this class to vanish. Hence $(L_m)_{S_m} = 0$ and $H_1(F_m) = S_m^{\mathrm{ab}} = \mathbb{Z}/2$. A small positive meridian around $D_m$ exchanges the two colliding points and maps to the generator of $\mathbb{Z}/2$, and similarly for $(V'_3, F'_3)$. In the morphism of Thom exact sequences
$$
H_2(F) \longrightarrow H_2(V) \longrightarrow H_0(D) \longrightarrow H_1(F),
$$
the connecting map $H_0(D) = \mathbb{Z} \to H_1(F) = \mathbb{Z}/2$ is reduction mod $2$, so the relative images in $H_0(D'_3)$ and $H_0(D_m)$ are both $2\mathbb{Z}$ and the vertical map restricts to the identity $2\mathbb{Z} \to 2\mathbb{Z}$. It therefore suffices to show that the image of $H_2(F_m)$ in $H_2(V_m)$ is generated by classes coming from $F'_3$.

## 3. Three-Point Support and Two Exceptional Families of Tori

For commuting elements $g, h$ of a group, denote by $T(g, h)$ the image of the oriented fundamental class under $B\mathbb{Z}^2 \to BG$ sending the generators to $(g, h)$, represented in the bar complex by $[g|h] - [h|g]$. For $m \ge 4$ write $t = (12)$ and $u = (34)$; for $m = 4$ and $v \in \Lambda$, put $b_v = (e_3 - e_4) \otimes v \in L_4$.

**Lemma 1.** For every $m \ge 4$, $H_2(\Gamma_m)$ is generated by the image of $H_2(\Gamma_3)$, the class $T(t, u)$, and—only when $m = 4$—the classes $T(t, b_v)$ as $v$ ranges over a basis of $\Lambda$.

**Proof.** Consider the integral Lyndon–Hochschild–Serre spectral sequence of the split extension $1 \to L_m \to \Gamma_m \to S_m \to 1$, with $E^2_{p,q} = H_p(S_m, \bigwedge^q L_m)$. The splitting guarantees that the base row $E^2_{*, 0}$ survives permanently.

1. *Bottom filtration piece $E^2_{0,2} = (\bigwedge^2 L_m)_{S_m}$:* Decomposing $\Lambda \cong \mathbb{Z}^4$ gives $E^2_{0,2} \cong (\bigwedge^2 Q_m)_{S_m}^{\oplus 4} \oplus (Q_m \otimes Q_m)_{S_m}^{\oplus 6} \cong (\mathbb{Z}/2)^4 \oplus \mathbb{Z}^6$ for every $m \ge 3$. (These four $2$-torsion summands in $E^2_{0,2}$ are already supported on three indices and are distinct from the four mixed classes in $E^2_{1,1}$ appearing uniquely at $m = 4$ below.) An integral basis of $L_m$ consists of $(e_i - e_1) \otimes v_j$ for $2 \le i \le m$ and a basis $(v_j)$ of $\Lambda$. Any wedge of two basis elements involves at most three indices in $\{1, \dots, m\}$, so a permutation in $S_m$ conjugates it into $\bigwedge^2 L_3$. Since inner automorphisms act trivially on $H_2(\Gamma_m)$, the image of $H_2(L_m)$ in $H_2(\Gamma_m)$ lies inside the image of $H_2(\Gamma_3)$—without needing any collapse claim on differentials entering $E^2_{0,2}$.

2. *Top piece $E^2_{2,0} = H_2(S_m)$:* By Schur's theorem [S, AKS], $H_2(S_3) = 0$ and $H_2(S_m) = \mathbb{Z}/2$ for all $m \ge 4$, generated by $T(t, u)$ (lifts of disjoint transpositions anticommute in a Schur double cover). In particular, the stabilization map $H_2(S_{m-1}) \to H_2(S_m)$ is surjective for all $m \ge 5$ (including $m = 6$, since $H_2(S_6) = \mathbb{Z}/2$, unlike $A_6$).

3. *Mixed piece $E^2_{1,1} = H_1(S_m, L_m) \cong H_1(S_m, Q_m)^{\oplus 4}$:* Applying the long exact sequence in homology to $0 \to Q_m \to \mathbb{Z}^m \to \mathbb{Z} \to 0$ and Shapiro's lemma (where augmentation corresponds to inclusion of the stabilizer $S_{m-1} \hookrightarrow S_m$, not transfer), we obtain
$$
H_2(S_{m-1}) \longrightarrow H_2(S_m) \longrightarrow H_1(S_m, Q_m) \longrightarrow H_1(S_{m-1}) \xrightarrow{\;\sim\;} H_1(S_m)
$$
for $m \ge 3$. Hence $H_1(S_m, Q_m) \cong \operatorname{coker}(H_2(S_{m-1}) \to H_2(S_m))$, which vanishes for $m \ge 5$ and equals $\mathbb{Z}/2$ for $m = 4$. When $m = 4$, lifting $[t|u] - [u|t]$ with right coefficient $e_3 \in \mathbb{Z}^4$ and applying the bar differential $d(c[g|h]) = (cg)[h] - c[gh] + c[g]$ yields the connecting $1$-cycle $(e_3 - e_4)[t]$ generating $H_1(S_4, Q_4)$ (since $t$ fixes $e_3$, $u$ swaps $e_3, e_4$, and $tu = ut$). Tensoring with $v \in \Lambda$ gives the four generators $b_v[t]$ of $E^2_{1,1} \cong (\mathbb{Z}/2)^4$.

Finally, each mixed generator lifts in $H_2(\Gamma_4)$ to $T(t, b_v)$: mapping the split extension $\mathbb{Z} \to \mathbb{Z} \times C_2 \to C_2$ into $\Gamma_4$ via $(1, 0) \mapsto b_v$ and $(0, 1) \mapsto t$ sends its mixed cross-product class to $b_v[t]$ in $E^2_{1,1}$ by naturality, and its total class in $H_2$ is $\pm T(t, b_v)$ (with no outgoing differential from $E^2_{1,1}$ and no incoming differential from the split base row). Subtracting lifts of the three filtration quotients successively proves generation without assuming any extension splitting. $\square$

## 4. Filling the Exceptional Tori

**Lemma 2.** The images of $T(t, u)$ ($m \ge 4$) and of $T(t, b_v)$ ($m = 4, v \in \Lambda$) in $H_2(V_m)$ are all zero.

**Proof.** Work in the universal cover $W_0^m$. Inside the simple collision flat $B = \{w_1 = w_2\} \subset W_0^m$, delete all other affine collision conditions modulo $\Lambda$ (namely $w_i - w_j \in \Lambda$ for $\{i, j\} \neq \{1, 2\}$, and $w_1 - w_2 \in \Lambda \setminus \{0\}$). The removed proper intersections form a locally finite family of affine subspaces of complex codimension two in $B$, so the complement $B^\circ$ is path-connected. Both $h = u$ (for $m \ge 4$) and the translation $h = b_v$ (for $m = 4$) preserve $B$ and $B^\circ$, and act as the identity on both the center and the normal difference of coordinates $1$ and $2$.

Pick a basepoint $y \in B^\circ$ and a continuous path $\gamma \colon [0, 1] \to B^\circ$ from $y$ to $h y$. Fix a nonzero tangent vector $d \in W$. By compactness of $\gamma([0, 1])$, there is $\epsilon > 0$ such that splitting the colliding pair $(w_1, w_2)$ along $\gamma$ into $(w_1 + s d, w_1 - s d)$ for all $|s| \le \epsilon$ avoids all other collisions modulo $\Lambda$. Setting $z = s^2$ (with $|z| \le \epsilon^2$) and placing at $z = 0$ the punctual double scheme at $w_1$ in direction $d$ defines a continuous family of zero-sum length-$m$ subschemes parametrized by $D^2 \times [0, 1]$: in local coordinates $(x, y')$ centered at the double point with $x$ along $d$ and $y'$ complementary, the length-two factor has ideal $(y', x^2 - z)$ (free of rank $2$ with zero trace in $x$, preserving zero sum). At the endpoints $0$ and $1$ of the path, the unordered subschemes (including the tangent direction $d$ at $z = 0$) agree identically in $V_m$, yielding a continuous map of a solid torus
$$
\Phi \colon D^2 \times S^1 \longrightarrow V_m.
$$
On the boundary torus $\partial D^2 \times S^1 \subset F_m$, traversing $\partial D^2$ once in $z = s^2$ exchanges the two split points $w_1 \pm s d$, giving deck transformation $t = (12)$, while traversing $S^1$ at fixed $z \neq 0$ yields deck transformation $h$ (fixing one ordered lift at the basepoint gives the exact commuting pair $(t, h)$ up to harmless inversion or simultaneous conjugacy). Because maps from a $2$-torus to $K(\Gamma_m, 1)$ are classified up to homotopy by their induced homomorphism on $\pi_1$ up to conjugacy, the boundary class $\Phi_*[\partial D^2 \times S^1] \in H_2(F_m)$ equals $\pm T(t, h)$. Since it bounds the solid torus $\Phi$ in $V_m$, its image in $H_2(V_m)$ is zero. $\square$

## 5. Conclusion

Let $\alpha \in H_2(V_m)$. By Section 2, its image in $H_0(D_m) = \mathbb{Z}$ lies in $2\mathbb{Z}$ and is matched by a class from $H_2(V'_3)$. The difference lifts to $H_2(F_m)$ by exactness of the Thom sequence, and Lemmas 1 and 2 show that its image in $H_2(V_m)$ lies in the image of $H_2(F'_3)$. Hence $H_2(V'_3) \to H_2(V_m)$ is surjective. Restoring the complements of complex codimension at least two shows that $a_* (j_*)^{-1} \colon H_2(X_3) \to H_2(X_m)$ is surjective for every $m \ge 3$.

For every $m \ge 3$, Beauville's computation [B, Section 7, Proposition 8] gives $b_2(X_m) = 7$ (used only over $\mathbb{Q}$). In length three, the corrected fourfold theorem of Kapfer and Menet [KM20, Theorem 1] (which corrects the higher-dimensional torsion-freeness claim of [KM18, Theorem 5.2] and establishes full torsion-freeness in dimension four, i.e., for $X_3 = \operatorname{Kum}_2(A)$) gives $H^3(X_3, \mathbb{Z})_{\mathrm{tors}} = 0$. Since $X_m$ is a compact smooth manifold (finite CW type), the integral universal coefficient exact sequence
$$
0 \longrightarrow \operatorname{Ext}^1_{\mathbb{Z}}(H_2(X_m), \mathbb{Z}) \longrightarrow H^3(X_m, \mathbb{Z}) \longrightarrow \operatorname{Hom}_{\mathbb{Z}}(H_3(X_m), \mathbb{Z}) \longrightarrow 0
$$
identifies $H^3(X_m, \mathbb{Z})_{\mathrm{tors}}$ canonically with $\operatorname{Ext}^1_{\mathbb{Z}}(H_2(X_m), \mathbb{Z}) \cong \operatorname{Hom}_{\mathbb{Z}}(H_2(X_m)_{\mathrm{tors}}, \mathbb{Q}/\mathbb{Z})$. Therefore $H_2(X_3) \cong \mathbb{Z}^7$. Any surjection from $\mathbb{Z}^7$ onto a finitely generated abelian group of rank $7$ has a kernel of rank $0$ inside a free abelian group, hence zero kernel. Thus $a_* (j_*)^{-1} \colon H_2(X_3) \xrightarrow{\sim} H_2(X_m) \cong \mathbb{Z}^7$ is an isomorphism, and applying the universal coefficient sequence again gives $H^3(X_m, \mathbb{Z})_{\mathrm{tors}} = 0$ for every $m \ge 3$ (including all even lengths $m = 4, 6, 8, \dots$). Note that $m = 2$ is a Kummer K3 surface where $H^3 = 0$ is classical and the stabilization theorem does not apply; no claim is made regarding torsion in higher degrees $H^k$ ($k \ge 4$).

## References

- [AKS] T. Akita, R. Kawasaki, and T. Satoh, *Presentations of Schur covers of braid groups*, J. Group Theory (2023), Sect. 2.1, [DOI:10.1515/jgth-2023-0014](https://doi.org/10.1515/jgth-2023-0014).
- [B] A. Beauville, *Variétés kählériennes dont la première classe de Chern est nulle*, J. Differential Geom. **18** (1983), 755–782, [DOI:10.4310/jdg/1214438181](https://doi.org/10.4310/jdg/1214438181).
- [HV] M. Hartlieb and M. Verni, *On the topological Brauer group of generalized Kummer varieties*, [arXiv:2512.14262v2](https://arxiv.org/abs/2512.14262v2).
- [KM18] S. Kapfer and G. Menet, *Integral cohomology of the generalized Kummer fourfold*, Algebr. Geom. **5** (2018), 523–567, [arXiv:1607.03431](https://arxiv.org/abs/1607.03431).
- [KM20] S. Kapfer and G. Menet, *Erratum to "Integral cohomology of the generalized Kummer fourfold"*, Algebr. Geom. **7** (2020), 482–485, [DOI:10.14231/AG-2020-014](https://doi.org/10.14231/AG-2020-014), [arXiv:1907.07031](https://arxiv.org/abs/1907.07031), Theorem 1.
- [S] I. Schur, *Über die Darstellung der symmetrischen und der alternierenden Gruppe durch gebrochene lineare Substitutionen*, J. Reine Angew. Math. **139** (1911), 155–250.
