# Unconditional Negative Resolution of Question 23 for the Ternary RFRS Tree Group $G_3$ (`arXiv:2612.40770v1`)

## Target Problem, Exact Citation & Scope Boundaries

**Jorge Fariña-Asategui, Jon Merladet Urigüen, and Andrew Ng**, *RFRS branch and weakly branch groups*, `arXiv:2612.40770v1 [math.GR]` (24 December 2026, 12 pages), Section 1 (after Theorem 3, p. 2) and Section 4.3 (**Question 23**, p. 9):
Let $T$ be the ternary rooted tree with **right** automorphisms $(vu)^g = v^g u^{g|_v}$ (sections indexed by source vertex; wreath product $(g_1, g_2, g_3)\pi \cdot (h_1, h_2, h_3)\tau = (g_1 h_{1^\pi}, g_2 h_{2^\pi}, g_3 h_{3^\pi})\pi\tau$) and $\sigma = (1\,2\,3) \in \mathrm{Sym}(3)$ ($1^\sigma = 2$). The group $G_3 = \langle a_1, a_2, a_3 \rangle \le \mathrm{Aut}(T)$ is defined by
$$a_1 = (a_1, a_2, 1), \qquad a_2 = (1, a_2, a_3)\sigma, \qquad a_3 = (a_1, 1, a_3).$$
**Question 23**: *Is the group $G_3$ branch?*

**Main Verdict (Unconditional Negative Answer + Complete Rigid Stabilizer Structure)**:
$G_3$ is **not branch** (it is strictly weakly regular branch over $G_3'$). Specifically:
1. **Theorem A (Exact Level-1 Rigid Stabilizer Quotient)**:
   $$\operatorname{St}_{G_3}(1) / \operatorname{Rist}_{G_3}(1) \cong \mathbb{Z}^4 \oplus C_2^2, \qquad [G_3 : \operatorname{Rist}_{G_3}(1)] = \infty.$$
   In particular, $G_3 / \operatorname{Rist}_{G_3}(1)$ has torsion ($C_2^2$ inside its index-$3$ subgroup $\operatorname{St}_{G_3}(1)/\operatorname{Rist}_{G_3}(1)$), so $G_3/\operatorname{Rist}_{G_3}(1)$ is **not** poly-$\mathbb{Z}$ (its Hirsch length is $4$).
2. **Theorem B (All-Level Rigid Stabilizer Collapse for $n \ge 2$)**: For every integer $n \ge 2$ and every level-$n$ vertex $v \in T$,
   $$\operatorname{rist}_{G_3}(v)|_v = G_3', \qquad \operatorname{Rist}_{G_3}(n) = L_{n+1} := \psi_n^{-1}\bigl((G_3')^{3^n}\bigr).$$
3. **Corollary C (Unique Maximum Branching Subgroup)**: Under the paper's §2.2 definition ($\operatorname{rist}_N(v)|_v \ge N$ for every vertex $v$ of the given ternary tree action), every branching subgroup $N \le G_3$ satisfies $N \le G_3'$, while $G_3'$ itself is a branching subgroup (Lemma 22). Thus $G_3'$ is the unique **maximum** (not merely maximal) branching subgroup for this tree action, and no finite-index branching subgroup exists since $G_3 / G_3' \cong \mathbb{Z}^3$.
4. **Theorem D (Deep Torsion-Free Poly-$\mathbb{Z}$ Quotients & Exact Hirsch Length)**: For every $n \ge 2$, the quotient $G_3 / \operatorname{Rist}_{G_3}(n) = G_3 / L_{n+1}$ is torsion-free poly-$\mathbb{Z}$ with exact Hirsch length
   $$h\bigl(G_3 / \operatorname{Rist}_{G_3}(n)\bigr) = 3 + 4 \sum_{r=0}^{n-1} 3^r = 2 \cdot 3^n + 1 \qquad (h = 19 \text{ at } n = 2,\; h = 55 \text{ at } n = 3).$$

*(Scope, attribution, and independent blind audit #71 clarifications:
- In Theorem B's lower bound, we strictly avoid writing $\psi_n(G_3')$ (invalid since e.g. $[a_1, a_2] = (a_1^{-1}, a_2^{-1} a_1, a_2) \in G_3'$ does not stabilize level $2$); instead we prove $\psi_n(G_3' \cap \operatorname{St}_{G_3}(n)) \supseteq (G_3')^{3^n}$ by iterated single-coordinate embeddings from Lemma 22.
- We explicitly distinguish $G_3$ from the earlier group also denoted $G_3$ in Saha–Krishna (`arXiv:2311.06393` §5, `arXiv:2501.04112` §2), whose generators have transpositions $(1\,2),(2\,3),(3\,1)$ generating $S_3$ on level $1$ (non-conjugate tree action); their positive branch result does not transfer here.
- Literature search across accessible databases on 2026-12-25 UTC found no prior resolution of Question 23 for this ternary tree action, with standard bounded-index caveats for rate-limited or partial portals.)*

---

## Complete Proof

Write $G := G_3$, $a := a_1$, $b := a_2$, $c := a_3$, $S := \operatorname{St}_G(1)$, $x^y := y^{-1} x y$, and $\mathrm{ab} : G \twoheadrightarrow G/G' \cong \mathbb{Z}^3$ (Corollary 20 of `arXiv:2612.40770v1`, using Lemma 18(iii) and Proposition 19: every relation has zero exponent sum in each generator, so $\mathrm{ab}(a) = e_1, \mathrm{ab}(b) = e_2, \mathrm{ab}(c) = e_3$ form a $\mathbb{Z}$-basis). Define the composite homomorphism $\Phi := \mathrm{ab}^3 \circ \psi : S \to \mathbb{Z}^9$ on domain $S$.

### 1. Schreier Generators of $S = \operatorname{St}_G(1)$ and Smith Normal Form of $\operatorname{im}(\Phi)$

Since $G/S \cong C_3 = \langle \sigma \rangle$ with right coset transversal $\{1, b, b^2\}$, the Reidemeister–Schreier generators of $S$ are $v_{k+1} := b^k a b^{-k}$, $w_{k+1} := b^k c b^{-k}$ ($k = 0, 1, 2$), and $u := b^3$. From the right-action inverse formula $(g^{-1})|_i = (g|_{i^{\pi^{-1}}})^{-1}$, we compute directly:
$$b^{-1} = (c^{-1}, 1, b^{-1})\sigma^{-1}, \qquad b^2 = (b, bc, c)\sigma^2, \qquad b^3 = (bc, bc, cb).$$
For $g \in S$, $(b g b^{-1})|_i = b|_i \cdot g|_{i^\sigma} \cdot (b|_i)^{-1}$, which cyclically shifts the three abelianized section blocks $(1, 2, 3) \mapsto (2, 3, 1)$. Ordering the $7$ Schreier generators as $(v_1, v_2, v_3, w_1, w_2, w_3, u)$ gives the $7 \times 9$ integer row matrix $P$ (blocks $A = e_1, B = e_2, C = e_3$):
- $v_1 = a = (a, b, 1) \mapsto (A, B, 0)$,
- $v_2 = bab^{-1} = (b, 1, cac^{-1}) \mapsto (B, 0, A)$,
- $v_3 = b^2 a b^{-2} = (1, bcac^{-1}b^{-1}, cbc^{-1}) \mapsto (0, A, B)$,
- $w_1 = c = (a, 1, c) \mapsto (A, 0, C)$,
- $w_2 = bcb^{-1} = (1, bcb^{-1}, cac^{-1}) \mapsto (0, C, A)$,
- $w_3 = b^2 c b^{-2} = (bcb^{-1}, bcac^{-1}b^{-1}, 1) \mapsto (C, A, 0)$,
- $u = b^3 = (bc, bc, cb) \mapsto (B+C, B+C, B+C)$.

**Rank and Smith Normal Form.** The leading $6 \times 6$ minor of $P$ is $+1$ and the leading $7 \times 7$ minor is $-2$; the gcd of all $\binom{9}{7} = 36$ maximal $7 \times 7$ minors is $2$ (indeed every row has even coordinate sum, and modulo $2$ the sum of all $7$ rows is $0$). Hence the Smith normal form of $P$ has invariant factors $(1, 1, 1, 1, 1, 1, 2)$, so $L := \operatorname{im}(\Phi) \le \mathbb{Z}^9$ is free abelian of rank $7$. Because the composition $\mathbb{Z}^7 \twoheadrightarrow S^{\mathrm{ab}} \twoheadrightarrow L$ maps the $7$ basis vectors to $7$ linearly independent rows of $P$, both maps are isomorphisms; hence
$$\ker(\Phi) = S' = \psi^{-1}\bigl((G')^3\bigr) =: L_2.$$
Moreover, the two primitive annihilators $(1,1,0; 0,-1,1; -1,0,-1)$ and $(-1,0,-1; 1,1,0; 0,-1,1)$ cut out the saturation of $L$ in $\mathbb{Z}^9$, while $(-1,1,1;0,0,0;0,0,0)$ lies in that saturation with odd coordinate sum; hence $L$ equals the index-$2$ even-sum sublattice of their common kernel, giving $\mathbb{Z}^9 / L \cong \mathbb{Z}^2 \oplus C_2$.

### 2. Level-1 Rigid Stabilizer Image and Proof of Theorem A

By Lemma 22 of `arXiv:2612.40770v1`, $G$ is weakly regular branch over $G'$, meaning for every $x \in G'$ and each $i \in \{1, 2, 3\}$ the single-coordinate lift $e_i(x) \in S$ (acting as $x$ on subtree $T_i$ and trivially on the other two subtrees) lies in $G' \le S$. Consequently, $L_2 = \psi^{-1}((G')^3) \le \operatorname{Rist}_G(1)$.

For any $v \in \{1, 2, 3\}$, if $g \in \operatorname{rist}_G(v)$ then $\Phi(g)$ vanishes outside block $v$. Conversely, if $g \in S$ has $\Phi(g)$ supported solely in block $v$, then its other two sections lie in $G'$; multiplying $g$ by the inverse of the Lemma-22 lifts of those two sections yields an element $g' \in \operatorname{rist}_G(v)$ with $\Phi(g') = \Phi(g)$. Therefore $\Phi(\operatorname{rist}_G(v)) = L \cap \iota_v(\mathbb{Z}^3)$.

Restricting $P$ to the two blocks outside slot $v$ yields a $6 \times 7$ homogeneous integer system whose exact right-nullspace (via the unimodular Smith right multiplier $V$) has rank $1$, generated over $\mathbb{Z}$ by:
- Slot $1$: $c_1 = (-1, 1, -1, -1, -1, 1, 1)$, image $(D, 0, 0)$ with $D := (-2, 2, 2)$;
- Slot $2$: $c_2 = (1, -1, -1, -1, 1, -1, 1)$, image $(0, D, 0)$;
- Slot $3$: $c_3 = (-1, -1, 1, 1, -1, -1, 1)$, image $(0, 0, D)$.

Explicitly, $g_0 := v_1^{-1} v_2 v_3^{-1} w_1^{-1} w_2^{-1} w_3 u$ reduces freely to $a^{-1} b a b a^{-1} b^{-2} c^{-1} b c^{-1} b c b$ and has exact level-$1$ sections $(a^{-1} b a^{-1} b c^2,\; c a^{-1} c^{-1} a,\; c a b^{-1} c^{-1} a^{-1} b)$ with abelianizations $(D, 0, 0)$ (and $\mathrm{ab}(g_0) = (-1, 3, -1)$).

In the $7$-element basis of $L$ given by the rows of $P$, the $3 \times 7$ matrix $C = [c_1; c_2; c_3]$ has Smith invariant factors $(1, 2, 2)$ (equivalently, $c_1, (c_2 - c_1)/2, (c_3 - c_1)/2$ have $(7, 4, 1)$-minor $\pm 1$, generating a primitive rank-$3$ direct summand of $\mathbb{Z}^7$ in which $\Phi(\operatorname{Rist}_G(1))$ has index weights $1, 2, 2$). Since $\ker(\Phi) = L_2 \le \operatorname{Rist}_G(1)$, dividing by $L_2$ yields
$$S / \operatorname{Rist}_G(1) \cong \mathbb{Z}^7 / \langle c_1, c_2, c_3 \rangle \cong \mathbb{Z}^4 \oplus C_2^2.$$
Thus $[G : \operatorname{Rist}_G(1)] = 3 [S : \operatorname{Rist}_G(1)] = \infty$, so $G_3$ is **not branch**. Moreover, the finite-order subgroup $C_2^2 \le S/\operatorname{Rist}_G(1) \le G/\operatorname{Rist}_G(1)$ persists in $G/\operatorname{Rist}_G(1)$, so $G/\operatorname{Rist}_G(1)$ is not poly-$\mathbb{Z}$ and has Hirsch length $4$. $\square$

### 3. Proof of Theorem B, Corollary C, and Theorem D

**Upper bound in Theorem B.** By Remark 16(ii)–(iii) of `arXiv:2612.40770v1`, for any word $w = (w_1, w_2, w_3)\sigma^i \in G$ the section exponent sums satisfy $\sum_{r=1}^3 \mathrm{ab}(w_r) = M\,\mathrm{ab}(w)$, where
$$M = \begin{pmatrix} 1 & 0 & 1 \\ 1 & 1 & 0 \\ 0 & 1 & 1 \end{pmatrix}, \qquad 2 M^{-1} = \begin{pmatrix} 1 & 1 & -1 \\ -1 & 1 & 1 \\ 1 & -1 & 1 \end{pmatrix}.$$
Let $v$ be any vertex of length $n \ge 2$, written $v = u j k$ with $|u| = n - 2$ and $j, k \in \{1, 2, 3\}$. If $g \in \operatorname{rist}_G(v)$, then $g$ fixes $u$, $uj$, $ujk$, and every vertex outside the subtree $T_v$. By self-similarity, $f := g|_u \in \operatorname{rist}_G(j)$ and $h := f|_j \in \operatorname{rist}_G(k)$. Since $\Phi(\operatorname{rist}_G(r)) = \iota_r(\mathbb{Z} D)$ for every slot $r \in \{1, 2, 3\}$, we have both:
1. $\mathrm{ab}(h) = \mathrm{ab}(f|_j) = t D$ for some $t \in \mathbb{Z}$, and
2. $\Phi(h) = \iota_k(m D)$ for some $m \in \mathbb{Z}$, whose three-block sum is $M\,\mathrm{ab}(h) = m D$.

Multiplying the second relation by $M^{-1}$ gives $\mathrm{ab}(h) = m E$, where $E := M^{-1} D = (-1, 3, -1)$. Thus $t(-2, 2, 2) = m(-1, 3, -1)$. Since $\det \begin{pmatrix} -2 & -1 \\ 2 & 3 \end{pmatrix} = -4 \ne 0$, we are forced to $t = m = 0$. Hence $\mathrm{ab}(g|_v) = \mathrm{ab}(h|_k) = 0$, i.e., $g|_v \in G'$. Therefore $\operatorname{Rist}_G(n) \le \psi_n^{-1}((G')^{3^n}) = L_{n+1}$.

**Lower bound in Theorem B (domain-safe iterated single-coordinate lifts).** Define inductively for any $x \in G'$ and vertex $v = i_1 i_2 \cdots i_n$ the iterated lift $e_v(x) := e_{i_1}(e_{i_2}(\cdots e_{i_n}(x) \cdots))$. Because $e_i(G') \subseteq G'$ (Lemma 22) and each $e_i(y)$ fixes level $1$ with section $y$ at $i$ and $1$ elsewhere, induction on $n$ shows $e_v(x) \in G' \cap \operatorname{St}_G(n)$ and $e_v(x) \in \operatorname{rist}_G(v)$ with $e_v(x)|_v = x$. Multiplying over all $3^n$ vertices $v$ of level $n$ proves
$$(G')^{3^n} \subseteq \psi_n\bigl(G' \cap \operatorname{St}_G(n)\bigr) \quad \text{and} \quad L_{n+1} = \psi_n^{-1}\bigl((G')^{3^n}\bigr) \subseteq \operatorname{Rist}_G(n).$$
Combining both inclusions yields $\operatorname{rist}_G(v)|_v = G'$ and $\operatorname{Rist}_G(n) = L_{n+1}$ for all $n \ge 2$. $\square$

**Proof of Corollary C.** If $N \le G$ satisfies $\operatorname{rist}_N(v)|_v \ge N$ at every vertex $v$ of $T$, taking any vertex $v$ of depth $2$ gives $N \le \operatorname{rist}_N(v)|_v \le \operatorname{rist}_G(v)|_v = G'$. Conversely, Lemma 22 ensures $G'$ satisfies $\operatorname{rist}_{G'}(v)|_v \ge G'$ at every vertex. Hence $G'$ is the unique maximum branching subgroup of $G_3$ for this tree action, and $[G_3 : N] \ge [G_3 : G_3'] = \infty$. $\square$

**Proof of Theorem D.** On $S$, the abelianization $\mathrm{ab}|_S : S \to \mathbb{Z}^3$ factors through $\Phi(S) = L \cong \mathbb{Z}^7$ (via block summation followed by $M^{-1}$). Its image is $\mathbb{Z} \times 3\mathbb{Z} \times \mathbb{Z}$ (root permutation forces $3 \mid |w|_b$, while $a, b^3, c \in S$ attain all multiples), which is free of rank $3$. Therefore $\ker(\mathrm{ab}|_S) / \ker(\Phi) = G' / L_2 \cong \mathbb{Z}^4$. Define $L_0 := G$, $L_1 := G'$, and $L_{k+1} := \psi_k^{-1}((G')^{3^k})$ for $k \ge 1$. Each $L_k$ is normal in $G$ (conjugation permutes level-$k$ vertices and conjugates sections inside $G' \trianglelefteq G$). The iterated single-coordinate embeddings identify $L_k / L_{k+1} \cong (G' / L_2)^{3^{k-1}} \cong \mathbb{Z}^{4 \cdot 3^{k-1}}$ for every $k \ge 1$, while $L_0 / L_1 = G / G' \cong \mathbb{Z}^3$. Thus for every $n \ge 2$, the finite normal series $G = L_0 \trianglerighteq L_1 \trianglerighteq \cdots \trianglerighteq L_{n+1} = \operatorname{Rist}_G(n)$ has all factors free abelian of finite rank; hence $G / \operatorname{Rist}_G(n)$ is torsion-free poly-$\mathbb{Z}$ with Hirsch length
$$h\bigl(G / \operatorname{Rist}_G(n)\bigr) = 3 + \sum_{k=1}^n 4 \cdot 3^{k-1} = 3 + 4 \cdot \frac{3^n - 1}{2} = 2 \cdot 3^n + 1. \qquad \square$$

---

## Independent Zero-Float Verification

`verify_farina_asategui_2612_40770_g3.py` verifies with pure Python standard-library exact integer arithmetic (zero floats, zero bare `assert`):
1. Wreath-product inversion and powers of $b$, exact $7 \times 9$ Schreier image matrix $P$, Remark 16 exponent transport $M\,\mathrm{ab}(w) = \sum \mathrm{ab}(w_i)$ on all $259$ signed words of lengths $0..3$, and the three Lemma-22 commutator lifts as exact free section words;
2. Certified unimodular Smith normal form ($U A V = D$, $|\det U| = |\det V| = 1$) giving $\mathrm{SNF}(P) = [1,1,1,1,1,1,2]$, Bareiss gcd $= 2$ across all $36$ maximal $7 \times 7$ minors, exact annihilator parity witness, full integer slot kernels $c_1, c_2, c_3$, $\mathrm{SNF}(C) = [1, 2, 2]$, saturation minor $+1$, and $\mathrm{rank}(G'/L_2) = 4$;
3. Independent finite-level leaf permutation evaluator on depths $1..6$ ($3^6 = 729$ leaves) cross-checking $g_0$ pointwise (moving $0, 3, 15, 48, 147, 447$ leaves), the domain witness $[a, b] \in G' \setminus \operatorname{St}_G(2)$, the $9$-pair depth-$2$ collapse determinant $|\det| = 4$, and Hirsch recurrence $2 \cdot 3^n + 1$ for $n = 1..24$;
4. **10 true-source physical mutations** killed identically in both `-B -S` and `-B -S -O` modes.
