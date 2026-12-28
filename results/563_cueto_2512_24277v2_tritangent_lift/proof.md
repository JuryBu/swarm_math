# Arithmetic Descent in Tropical Tritangent Classes of Smooth Space Sextics

## Abstract

Let $K$ be a Henselian valued field of residue characteristic different from $2$ and $3$ with a nontrivial $2$-divisible real-valued valuation admitting a section, as in Section 12 of Cueto, Len, Markwig, and Ren (`arXiv:2512.24277v2`). For any smooth canonical genus-$4$ curve $C$ of bidegree $(3,3)$ on the split smooth quadric $\mathbb{P}^1_K \times \mathbb{P}^1_K$ whose tropicalization $\operatorname{Trop}(C)$ is smooth of full genus $4$ (matching the geometric fiber identification of Theorem 2.6 of `2512.24277v2`), we prove **Conjecture 12.6** of Cueto–Len–Markwig–Ren: every tropical tritangent class contains either $0$ or $8$ tritangent planes defined over $K$. More precisely, all eight geometric tritangent planes in a given class share the exact same minimal field of definition inside a fixed separable closure $K^{\mathrm{sep}}$, and this common field is an elementary multiquadratic extension of $K$ of degree dividing $8$. The key mechanism is that Henselian invariance of tropicalized plane coordinates forces $\operatorname{Gal}(K^{\mathrm{sep}}/K)$ to act trivially on the tropical Jacobian $2$-torsion $J_\Gamma[2]$, whereupon Lagrangian Weil-pairing duality fixes the specialization kernel $W$ pointwise. Building on the four-positive-coefficient honeycomb sign pattern of Cueto–Len–Markwig–Ren (Example 11.2), we construct explicit integral one-parameter $(3,3)$-curves over $k\{\!\{t\}\!\}$ ($k \in \{\mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7\}$) where multiplying a single coefficient by the positive non-square unit $2$ preserves all coefficient signs yet shifts the number of $K$-rational tritangent planes from $120$ to $64$ over $\mathbb{Q}$ and $\mathbb{F}_5$ while keeping $120$ over $\mathbb{F}_7$.

---

## 1. Setting, Scope, and Geometric Input

Let $K$ be a valued field in the arithmetic framework of Cueto, Len, Markwig, and Ren [1, Section 12]: $K$ carries a nontrivial Henselian real-valued valuation with a $2$-divisible value group and a splitting section, and its residue field has characteristic $\neq 2, 3$. (In the authoritative `arXiv:2512.24277v2` PDF, p. 71, the target statement is labeled **Conjecture 12.6**; in the experimental HTML rendering it is shifted to 12.5.)

Let $C \subset \mathbb{P}^1_K \times \mathbb{P}^1_K$ be a smooth curve of bidegree $(3,3)$ on the **split smooth quadric** surface (the singular quadric cone and nonsplit forms of the quadric are outside Conjecture 12.6 and are not treated here). Throughout, we assume that the tropicalization $\Gamma = \operatorname{Trop}(C)$ is smooth of full genus $4$ (so that the compactified metric graph $\Gamma$ has first Betti number $4$ and the geometric specialization bijection of [1, Theorem 2.6] holds). Note that the arithmetic descent proof in Section 2 requires only smoothness of $C$ and $\Gamma$ (full genus $4$), the split ambient $\mathbb{P}^1_K \times \mathbb{P}^1_K$ coordinates, and the geometric fiber identification of [1, Theorem 2.6] and [2]; it does **not** require the additional generic edge-length inequalities or residue square-root hypotheses used in the local lifting formulas of [1, Sections 9–12].

**Plane rationality vs. total rationality.** As in [1, Definition 9.3 and Section 12], a *$K$-rational tritangent plane* means a plane in the dual projective space $(\mathbb{P}^3)^\vee$ defined over $K$ whose pullback to $C$ via the Segre embedding is an even canonical divisor $2D$ ($\deg D = 3$, allowing coalesced contacts with multiplicity); it does **not** require the three individual contact points of $D$ to be $K$-rational. Under additional local hypotheses, [1, Corollary 12.3] upgrades plane rationality to total rationality (all contact points rational), and [1, Corollary 12.12] establishes the $\{0, 8\}$ dichotomy for real-closed fields and comparable finite residue fields; our theorem resolves classwise plane rationality for **all** residue fields of characteristic $\neq 2, 3$.

**Theorem 1 (Resolution of Conjecture 12.6).** Every tropical tritangent class of $\operatorname{Trop}(C)$ has either $0$ or $8$ tritangent planes defined over $K$. More precisely, inside a fixed separable closure $K^{\mathrm{sep}}$, all eight geometric tritangent planes in a given tropical tritangent class have the exact same minimal field of definition over $K$, and this field is an elementary abelian $2$-extension of $K$ of rank at most $3$ (degree $1, 2, 4,$ or $8$).

**Geometric inputs.** Write $V = J_C[2](\overline{K})$ and let $s : V \to J_\Gamma[2]$ be the specialization map to the $2$-torsion of the tropical Jacobian of the compact metric graph $\Gamma$ (after discarding open legs). The specialization map on theta characteristics is affine over $s$. By Jensen and Len [2, Theorem 3.1, Proposition 4.3, and Theorem 4.5], $s$ is surjective, its kernel $W = \ker(s)$ is a $4$-dimensional isotropic (hence Lagrangian) subspace of $V$ with respect to the Weil pairing, and the $16$ tropical theta characteristics split into $15$ effective classes (whose fibers each contain $8$ odd and $8$ even geometric theta characteristics) and $1$ ineffective class (whose fiber consists of $16$ even theta characteristics). Because $\operatorname{char}(K) \neq 2$, both $J_C[2]$ and the theta-characteristic torsor are finite étale over $K$, so their geometric points are unchanged upon passing from $\overline{K}$ to a rank-$1$ valued completion.

Under the Segre embedding $\mathbb{P}^1 \times \mathbb{P}^1 \hookrightarrow \mathbb{P}^3$, adjunction gives $\mathcal{O}_{\mathbb{P}^3}(1)|_C \cong \mathcal{O}(1,1)|_C \cong \omega_C$, so $C \subset \mathbb{P}^3$ is canonical. For every odd theta characteristic $L$ ($\deg L = 3$), Clifford's inequality gives $h^0(L) \le 2$, hence $h^0(L) = 1$; its unique effective divisor $D$ defines a unique hyperplane cutting out $2D$. Because $C$ lies on a smooth quadric, it admits no effective even theta characteristic with $h^0 = 2$ (which would cut out a singular quadric cone). By Harris–Len [3, Theorems 2.2 and 5.2] and Cueto–Len–Markwig–Ren [1, Section 2, Theorem 2.6], the resulting bijection between the $120$ odd theta characteristics and the $120$ tritangent planes is $\operatorname{Aut}(\overline{K}/K)$-equivariant and identifies the tropical tritangent class of the plane of $L$ with the specialized effective tropical theta characteristic $s(L)$.

---

## 2. Arithmetic Descent via Symplectic Lagrangian Duality

Let $e : V \times V \to \mathbb{F}_2$ be the additive Weil pairing on $V \cong \mathbb{F}_2^8$. Since $\mu_2 = \{\pm 1\} \subset K^\times$ ($\operatorname{char}(K) \neq 2$), every $\sigma \in G_K := \operatorname{Gal}(K^{\mathrm{sep}}/K)$ preserves $e$. Each theta characteristic $L$ determines a quadratic refinement $q_L(v) = h^0(L + v) - h^0(L) \pmod 2$ of $e$ by the Riemann–Mumford relation, satisfying $q_{L+u}(v) = q_L(v) + e(u, v)$ compatibly with $G_K$. In symplectic coordinates $(x, y) \in \mathbb{F}_2^4 \times \mathbb{F}_2^4$, every refinement has the form
$$
q_{a,b}(x, y) = x \cdot y + a \cdot x + b \cdot y,
$$
and is odd precisely when its Arf invariant satisfies $a \cdot b = 1$ [2, Section 2.1].

**Lemma 2 (Odd differences span $V$).** Every $v \in V$ is the difference of two odd theta characteristics.

*Proof.* For $v = 0$, take $L - L$. For $v \neq 0$, choose a symplectic basis of $V$ with $v = (e_1, 0)$ the first $x$-basis vector, and take $a = b = e_2 \in \mathbb{F}_2^4$. Then $a \cdot b = 1$, so $L = q_{a,b}$ is odd, and $q_L(v) = a \cdot e_1 = 0$, whence $L + v$ is also odd and $(L + v) - L = v$. $\square$

*Proof of Theorem 1.* Take any $\sigma \in G_K$. Because $K$ is Henselian, its valuation extends uniquely to $\overline{K}$, so for any geometric tritangent plane $\Pi_L$ (normalized by dividing by a nonzero projective coordinate in the $K$-defined Segre coordinates), every coefficient ratio of $\sigma(\Pi_L)$ has the exact same valuation as the corresponding ratio of $\Pi_L$ (including $\infty$ for zero entries). Hence $\Pi_L$ and $\sigma(\Pi_L)$ have the **identical** tropicalization, and by the fiber identification of [1, Theorem 2.6] we have $s(\sigma L) = s(L)$ for every odd theta characteristic $L$. By Lemma 2 and affineness of $s$, every $v \in V$ satisfies
$$
s(\sigma v) = s(v), \qquad \text{i.e.,} \qquad \sigma v - v \in W = \ker(s).
$$
Notice that this argument uses neither a splitting of the period lattice nor an analytic uniformization descent hypothesis.

Since $W$ is Lagrangian ($W = W^\perp$), the Weil pairing $e$ induces a nondegenerate pairing $W \times (V/W) \to \mathbb{F}_2$. For any $w \in W$ and $v \in V$, $\sigma^{-1} v - v \in W = W^\perp$, so
$$
e(\sigma w, v) = e(w, \sigma^{-1} v) = e(w, v).
$$
By nondegeneracy of $e$, $\sigma w = w$ for all $w \in W$ and all $\sigma \in G_K$. Thus $G_K$ fixes $W$ **pointwise** (with no hypothesis that residue units are squares or that $G_K$ acts trivially on $V$).

Now fix an effective tropical theta characteristic and choose an odd theta characteristic $L$ in its fiber. Since $W$ is isotropic, the restriction $q_L|_W : W \to \mathbb{F}_2$ is linear. Because exactly $8$ of the $16$ elements of $L + W$ are odd, $q_L|_W$ is nonzero and its kernel $H_L := \ker(q_L|_W) \subset W$ has dimension $3$; the $8$ odd elements of the fiber are precisely the coset $L + H_L$. For every $\sigma \in G_K$, $\sigma L \in L + H_L$, so $\chi_L(\sigma) := \sigma L - L \in H_L$. Because $\sigma$ fixes $W$ (and hence $H_L$) pointwise, for every $h \in H_L$ we have
$$
\sigma(L + h) = \sigma L + h = (L + h) + \chi_L(\sigma),
$$
and $\chi_L(\sigma \tau) = \sigma(\tau L - L) + (\sigma L - L) = \chi_L(\tau) + \chi_L(\sigma)$. Thus $\chi_L : G_K \to H_L \cong \mathbb{F}_2^3$ is a continuous group homomorphism, and **all eight** elements of $L + H_L$ share the exact same stabilizer $\ker(\chi_L) \trianglelefteq G_K$.

Finally, check Galois descent without assuming $K$ is perfect. Because $\operatorname{char}(K) \neq 2$, multiplication by $2$ on $\operatorname{Pic}(C)$ is finite étale, so every theta class in $\operatorname{Pic}(C_{\overline{K}})$ is defined over $K^{\mathrm{sep}}$. Over $K^{\mathrm{sep}}$, the Brauer group of $C_{K^{\mathrm{sep}}}$ vanishes (Tsen / étale cohomology, or equivalently $C(K^{\mathrm{sep}}) \neq \varnothing$ gives a section splitting the Brauer obstruction), so every odd theta class is represented by an actual line bundle on $C_{K^{\mathrm{sep}}}$; its $1$-dimensional global section space and doubled divisor determine the projective tritangent plane $\Pi_L$ with normalized coefficient ratios in $K^{\mathrm{sep}}$. Since a plane in $(\mathbb{P}^3)^\vee(K^{\mathrm{sep}})$ is defined over the fixed field $E_L := (K^{\mathrm{sep}})^{\ker(\chi_L)}$ if and only if its normalized coordinates are fixed by $\ker(\chi_L)$, all eight geometric planes in the class have the exact same minimal field of definition $E_L / K$, with $\operatorname{Gal}(E_L / K) \cong \operatorname{im}(\chi_L) \le \mathbb{F}_2^3$. In particular, the number of $K$-rational planes in the class is $8$ if $\chi_L = 0$ and $0$ otherwise. $\square$

*Remark (Relation to genus 3).* Theorem 1 is the genus-$4$ counterpart of the $\{0, 4\}$ dichotomy for tropical bitangent classes of smooth plane quartics proved by Markwig, Payne, and Shaw [4, Theorem 3.14]. Note that a Galois orbit of size $2$ or $4$ in $L + H_L$ yields $0$ (not $2$ or $4$) $K$-rational planes, because every nonzero translation moves every element of $L + H_L$.

---

## 3. Explicit Same-Sign Arithmetic Transition ($120 \to 64$ vs. $120 \to 120$)

*Attribution and distinction from prior real examples.* Our explicit family below builds directly on the honeycomb sign pattern introduced by Cueto, Len, Markwig, and Ren [1, Example 11.2 and Figure 21, p. 68], who chose positive coefficients precisely at the four lattice points $(0,0), (2,0), (0,2), (2,2)$ (and negative elsewhere), certified nine classes each having three double local choices ($72 > 64$), and used the bound $> 64 \implies 120$ over real-closed fields (while [1, Example 11.1] gives a separate real example with $64$ real planes). Here we introduce an explicit **integer** height matrix, exact **unit** multivariate Hensel determinants ($8, 16, 32$), a field-independent symplectic bound, and a **same-sign non-real arithmetic twist**: multiplying a single coefficient by the positive non-square unit $\delta = 2$ preserves **every** real sign yet flips the global $K$-rational plane count from $120$ to $64$ over $\mathbb{Q}\{\!\{t\}\!\}$ and $\mathbb{F}_5\{\!\{t\}\!\}$, while leaving it at $120$ over $\mathbb{F}_7\{\!\{t\}\!\}$ (since $3^2 \equiv 2 \pmod 7$).

Let $k \in \{\mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7\}$ and let $K = \bigcup_{n \ge 1} k(\!(t^{1/n})\!)$ (a Henselian valued field with $2$-divisible value group $\mathbb{Q}$, splitting section, and residue field $k$; note $K$ need not be algebraically closed in positive characteristic). Define
$$
f_\delta(x, y) = \sum_{i, j = 0}^3 c_{ij} \, \delta^{[i=1,\, j=3]} t^{h_{ij}} x^i y^j, \qquad
c_{ij} = \begin{cases} 1 & \text{if } i, j \text{ are both even}, \\ -1 & \text{otherwise}, \end{cases}
$$
for $\delta \in \{1, 2\}$, with integer height matrix $(h_{ij})_{0 \le i, j \le 3}$:
$$
(h_{ij}) = \begin{pmatrix}
4 & 98 & 322 & 728 \\
83 & 255 & 574 & 1055 \\
332 & 566 & 963 & 1535 \\
720 & 1052 & 1533 & 2160
\end{pmatrix}.
$$
The lower convex hull of $(i, j, h_{ij})$ divides each of the $9$ unit lattice squares along its northwest–southeast diagonal into $18$ unimodular triangles with $21$ interior edges and $12$ boundary edges, so the compactified tropical curve $\Gamma$ is smooth of full genus $21 - 18 + 1 = 4$. Each initial triangle polynomial defines a smooth pair of pants in the torus, each boundary binomial is primitive, and all four corner coefficients are nonzero, so $C_\delta = V(f_\delta) \subset \mathbb{P}^1_K \times \mathbb{P}^1_K$ is smooth and misses the four torus fixed points. By the scope remark in Section 1, no further genericity inequalities are needed to apply Theorem 1 to $C_\delta$.

Label the $16$ curve monomials $P_{4i+j} = (i, j)$ and the $4$ plane monomials $B_0 = (0,0), B_1 = (0,1), B_2 = (1,0), B_3 = (1,1)$. Normalize the constant term of a tritangent plane $L$ to $1$ (height $0$). Each row below specifies the other three plane heights $(h_1, h_2, h_3)$ and three local contact charts $(b, g; k; w_x, w_y; h)$, where $b, g$ are plane indices, $k$ is the base curve index, $(w_x, w_y)$ are twice the $(x, y)$-valuations, and $h$ is the power of $s = t^{1/2}$ factored from the Wronskian:

| Row | Plane heights | First contact | Second contact | Third contact |
|---:|---|---|---|---|
| 1 | `481,486,1051` | `01;6;-716,-962;62` | `02;9;-972,-729;65` | `13;10;-1140,-1137;7` |
| 2 | `172,326,561` | `01;4;-406,-344;92` | `12;9;-777,-469;1` | `13;6;-778,-878;84` |
| 3 | `172,326,742` | `01;4;-406,-344;92` | `12;9;-874,-566;98` | `13;10;-1140,-1053;91` |
| 4 | `319,473,889` | `01;5;-563,-638;59` | `12;9;-959,-651;13` | `13;10;-1140,-1053;91` |
| 5 | `172,164,736` | `01;4;-321,-344;7` | `12;6;-700,-716;78` | `23;10;-1134,-1144;6` |
| 6 | `172,190,424` | `01;4;-347,-344;33` | `13;2;-504,-725;87` | `23;8;-699,-468;77` |
| 7 | `311,157,729` | `02;1;-314,-396;52` | `12;3;-579,-887;75` | `23;10;-1050,-1144;90` |
| 8 | `465,311,883` | `02;5;-622,-553;85` | `12;3;-638,-946;16` | `23;10;-1050,-1144;90` |
| 9 | `302,157,554` | `02;1;-314,-396;52` | `13;2;-504,-803;9` | `23;9;-875,-794;97` |

In each contact chart, put $d = B_g - B_b$, $e = (-d_y, d_x)$, and $n = (1, 0)$ if $d_x = 1$ else $(0, 1)$, so $n \cdot d = 1$. Substitute $x = s^{w_x} u^{n_x} z^{e_x}$, $y = s^{w_y} u^{n_y} z^{e_y}$ and divide $f_\delta$ and $L$ by their substituted base monomials ($P_k$ and $B_b$, including powers of $s$ but not coefficients) to obtain $F, L$ in the shared plane unit variables $A_1, A_2, A_3$ and three local $(u_r, z_r)$ pairs. Imposing the torus tangency system
$$
F = 0, \qquad L = 0, \qquad s^{-h}(F_u \, z L_z - L_u \, z F_z) = 0
$$
at each of the three contacts produces nine equations in nine unit variables. At $s = 0$, the first six equations form a nonsingular triangular/tree system $c_k' + c_q' u = 0$, $A_b + A_g u = 0$ ($P_q = P_k + d$), uniquely determining the initial values of $u_1, u_2, u_3$ and $A_1, A_2, A_3$. Substituting into the three Wronskian special fibers yields pure quadratic Laurent equations $a_r z_r + c_r z_r^{-1} = 0$, with radicands $-c_r / a_r$ and full $9 \times 9$ initial Jacobian absolute determinants as follows:

| Row | Untwisted ($\delta=1$) radicands & $|\det|$ | Twisted ($\delta=2$) radicands & $|\det|$ | Twisted $\mathbb{Q}/\mathbb{F}_5/\mathbb{F}_7$ rational lifts |
|---:|---|---|---|
| 1 | `(1, 1, 1)`, $|\det| = 8$ | `(2, 1, 1/2)`, $|\det| = 16$ | `0 / 0 / 8` |
| 2 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1, 1/2)`, $|\det| = 16$ | `0 / 0 / 8` |
| 3 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1, 1)`, $|\det| = 8$ | `8 / 8 / 8` |
| 4 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1, 1)`, $|\det| = 8$ | `8 / 8 / 8` |
| 5 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1, 1)`, $|\det| = 8$ | `8 / 8 / 8` |
| 6 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1, 1)`, $|\det| = 8$ | `8 / 8 / 8` |
| 7 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1/2, 1/2)`, $|\det| = 32$ | `0 / 0 / 8` |
| 8 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1/2, 1/2)`, $|\det| = 32$ | `0 / 0 / 8` |
| 9 | `(1, 1, 1)`, $|\det| = 8$ | `(1, 1, 1)`, $|\det| = 8$ | `8 / 8 / 8` |

Every determinant is a power of $2$ (hence a unit in $\mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7$), so multivariate Hensel's lemma over $k(\sqrt{2})[[s]]$ (or $k[[s]]$ when $2$ is a square) lifts each of the $8$ sign choices per row uniquely. Because the three contact valuations in each row are distinct, flipping any root sign must change the tritangent plane itself (otherwise the intersection $C_\delta \cap \Pi$ of degree $6$ would carry at least $4$ distinct double points); and because the nine plane height vectors are distinct, the $72$ witnesses exhaust $9$ distinct tropical tritangent classes.

**Exact global plane counts (`120` vs. `64`).** For any nonidentity symplectic automorphism $T \in \operatorname{Sp}(8, \mathbb{F}_2)$, pick $v \in V$ with $w := Tv - v \neq 0$; any $T$-fixed odd refinement $q$ satisfies $q(w) = e(v, w)$, and among the $120$ odd refinements exactly $64$ have $q(w) = 1$ and $56$ have $q(w) = 0$. Hence no nonidentity element of $\operatorname{Sp}(8, \mathbb{F}_2)$ can fix more than $64$ odd refinements. Therefore:
- For $f_1$ over $k \in \{\mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7\}$, and for $f_2$ over $\mathbb{F}_7$ (where $3^2 = 2$) or after adjoining $\sqrt{2}$ over $\mathbb{Q}, \mathbb{F}_5$, the $72 > 64$ rational witnesses force the Galois action on all $120$ tritangent planes to be trivial, yielding **$120$ rational tritangent planes**.
- For $f_2$ over $k \in \{\mathbb{Q}, \mathbb{F}_5\}$, $\sqrt{2} \notin K$ (its residue would be a square root of $2$ in $k$), so the Galois image on the $120$ planes is $\mathbb{Z}/2\mathbb{Z}$: row 1 moves non-trivially under $\sqrt{2} \mapsto -\sqrt{2}$, while rows 3, 4, 5, 6, 9 supply $40$ fixed planes. In a $W$-adapted symplectic basis, the generator acts as $(x, y) \mapsto (x + Sy, y)$ with symmetric $S = S^t \in M_4(\mathbb{F}_2)$, acting on refinements by $(a, b) \mapsto (a, b + Sa + \operatorname{diag}(S))$. Odd fixed points occur in classes of size $8$ indexed by nonzero $a \in \mathbb{F}_2^4$ solving $Sa = \operatorname{diag}(S)$. If $\operatorname{rk}(S) \ge 2$, at most $4$ nonzero solutions exist ($\le 32$ fixed planes), contradicting the $40$ fixed planes. Hence $\operatorname{rk}(S) = 1$, i.e. $S = u u^t$ for a nonzero $u \in \mathbb{F}_2^4$; the equation becomes $u \cdot a = 1$, which has exactly $8$ solutions, giving exactly **$64$ $K$-rational tritangent planes** and $28$ conjugate pairs. (As noted in Section 1, this count governs plane rationality; no total contact-point rationality claim is made for the $48$ planes outside the nine local charts.)

---

## References

1. M. A. Cueto, Y. Len, H. Markwig, and Y. Ren, *Tropical methods for building real space sextics with totally real tritangent planes*, [arXiv:2512.24277v2](https://arxiv.org/abs/2512.24277v2), especially Section 2 (Theorem 2.6), Section 9 (Definition 9.3), Section 11 (Examples 11.1–11.2, Figure 21), and Section 12 (Corollaries 12.3, 12.12, and Conjecture 12.6).
2. D. Jensen and Y. Len, *Tropicalization of theta characteristics, double covers, and Prym varieties*, *Selecta Math. (N.S.)* **24** (2018), 1391–1410, [arXiv:1606.02282](https://arxiv.org/abs/1606.02282), Sections 2–4 (Theorem 3.1, Proposition 4.3, Theorem 4.5).
3. C. Harris and Y. Len, *Tritangent planes to space sextics: the algebraic and tropical stories*, in *Combinatorial Algebraic Geometry*, Fields Inst. Commun. **80**, Springer, 2017, pp. 47–63, [arXiv:1701.02353](https://arxiv.org/abs/1701.02353), Theorems 2.2 and 5.2.
4. H. Markwig, S. Payne, and K. Shaw, *Bitangents to plane quartics via tropical geometry: rationality, $\mathbb{A}^1$-enumeration, and real signed count*, *Res. Math. Sci.* **10** (2023), Paper No. 21, [arXiv:2207.01305](https://arxiv.org/abs/2207.01305), Theorem 3.14.
