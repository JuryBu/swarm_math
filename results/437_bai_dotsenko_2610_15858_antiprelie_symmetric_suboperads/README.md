# Symmetric Operations in the Anti-Pre-Lie Operad and Its Quadratic Dual

## Abstract

Over a field of characteristic zero, the symmetric operation $a \star b + b \star a$ in the quadratic dual $D = \mathsf{AntiPreLie}^{!}$ of the anti-pre-Lie operad is presented by precisely the two arity-four defining relations proposed in Conjecture 4.3 of Bai, Dotsenko, Liu, and Wang (`arXiv:2610.15858v1`). Its multilinear components have dimensions $1, 1, 3, 5, 6, 7, \ldots$; we determine their symmetric-group module structures and complete partial composition tables in leaf-depth coordinates. While leaf-depth additivity on commutative binary trees modulo the interchange relation $(R_2)$ already appears in the level-operad literature (Chataur–Livernet; Ikonicoff), our main new contribution in Theorem A is proving that at the characteristic-zero parameter $t = -1/2$ the single additional relation $(R_1)$ generates the entire kernel ideal in every arity, via elementary arity-four and arity-five presentations followed by a three-interchangeable-slot reduction and cherry-contraction induction. In contrast, the symmetric operation $u \circ v + v \circ u$ in $A = \mathsf{AntiPreLie}$ is not magmatic (disproving Conjecture 4.2, with minimal failure arity six): the alternation of a six-input symmetric comb in five of its inputs vanishes identically. As noted explicitly below, both the arity-six failure and the all-arity hook vanishing already follow logically from the arity-six/seven character tables in [1, Proposition 2.1] together with [1, Proposition 2.2] (cf. also [1, Proposition 2.6] for the skew operation); our independent contribution in Theorem B and its Corollary is a table-free universal operator proof via odd multiplication operators ($rp = p^2 + r^2$) that simultaneously recovers the degree-five standard Lie identity. For Conjecture 4.1 (which remains open in full generality), Proposition C proves injectivity of both commutator maps on every isotypic component of first-row defect at most two, and records the elementary inclusion of the tall hook $S^{(2,1^{n-2})}$ in $\langle \mathrm{st}_5 \rangle$ for all $n \ge 5$.

## Priority, Scope & Attribution Note

- **Primary target**: C. Bai, V. Dotsenko, G. Liu, and H. Wang, *The operad of anti-pre-Lie algebras and its Lie elements*, `arXiv:2610.15858v1`, Conjectures 4.3, 4.2, and 4.1.
- **Exact separation of prior art vs. new contributions**:
  - *Conjecture 4.3 (Theorem A — full resolution)*: Bai–Dotsenko–Liu–Wang [1, §3.5, §4.2] computed evidence through arity $10$ and introduced signed-leaf coordinates for $D$. In addition, $\mathsf{ComMag}/(R_2)$ is the operad of **level algebras** of Chataur–Livernet [12], and Ikonicoff [13, §5.1, Def. 5.1.1, Rem. 5.1.5, Prop. 5.1.8] already describes the labeled leaf-depth set operad (with $\sum 2^{-h_i} = 1$ and additive depth under grafting), whose exponential linearization $h \mapsto (1, (t^{h_i})_i)$ yields the coordinate formula (8). Neither prior work selects $t = -1/2$ nor proves that adjoining $(R_1)$ presents the entire kernel of $\mathsf{ComMag} \to D$ in all arities; that full-arity presentation (including Lemma 1, Lemma 2, and the cherry-contraction induction) is our new result.
  - *Conjecture 4.2 (Theorem B — minimal arity-six disproof)*: The character table of $A(6)$ and $A(7)$ in [1, Proposition 2.1] (having at most $4$ rows in arity $6$ and at most $5$ rows in arity $7$) together with [1, Proposition 2.2] (no sign module for $n \ge 3$) already implies by branching and strong induction both the arity-six failure and all-arity vanishing of $S^{(2,1^{n-2})}$ in $A(n)$ (and [1, Proposition 2.6] already uses the missing hook for the skew operation). Our independent contribution is the table-free operator mechanism ($rp = p^2 + r^2$) deriving the explicit symmetric comb identity (2) and all-arity vanishing directly from the defining anti-pre-Lie axioms.
  - *Conjecture 4.1 (Proposition C — boundary results only)*: Molev [3] determined the full $S_n$-module structure of multilinear Lie polynomials on vector fields on the line, and Bahturin [11, §4.8.3] (recalled in [1, proof of Proposition 2.6]) gives the multiplicity and generator of the tall hook. Proposition C gives a direct elementary proof on $\lambda_1 \ge n-2$ and for $S^{(2,1^{n-2})} \subseteq \langle \mathrm{st}_5 \rangle$; the full Conjecture 4.1 is not resolved here.
  - *Nearby Novikov symmetric-operation literature*: The surjection $A \twoheadrightarrow \mathsf{Nov}$ of [1, Proposition 2.3] sends identities **downward** from $A$ to $\mathsf{Nov}$ only; thus the degree-four Tortken identity [5] and the recent description of the symmetric operation in a free Novikov algebra by Dzhumadil'daev–Ismailov [14] (distinct from the full free-Novikov module paper [6]) cannot be lifted backward to $A$ and do not determine $D = \mathsf{AntiPreLie}^{!}$.

## 1. Statements and conventions

Work over a characteristic-zero field $k$. The operads are symmetric, have an identity in arity one, and have no nullary generators. Write $D = \mathsf{AntiPreLie}^{!}$ and $A = \mathsf{AntiPreLie}$. The star operation generates $D$; the circle operation generates $A$. Parenthesized juxtaposition, unless qualified, denotes a **commutative, not necessarily associative** operation. Put $C(a, b, c, d) = ((ab)c)d$. Let $Q$ be the quotient of the commutative magmatic operad $\mathsf{ComMag}$ by the operadic ideal generated by
$$
2 C(a, b, c, d) - 2 C(a, c, b, d) + C(a, d, b, c) - C(a, d, c, b), \qquad (ab)(cd) - (ac)(bd). \tag{1}
$$
We denote these two relations by $(R_1)$ and $(R_2)$, respectively.

**Theorem A.** Substitution of $a \star b + b \star a$ for juxtaposition identifies $Q$ with its image in $D$. The image is the whole of $D(n)$ exactly for $n = 1$ and $n \ge 4$. In arities two and three its dimensions are respectively one and three. Explicit bases and partial compositions appear in §4. The authors of [1, §4.2] already report evidence through arity ten; finite-range evidence alone is not a presentation proof.

**Theorem B.** In every anti-pre-Lie algebra, with $u \odot v = u \circ v + v \circ u$ and $M_u(v) = u \odot v$, one has
$$
\sum_{\sigma \in S_5} \mathrm{sgn}(\sigma)\, M_{x_{\sigma(1)}} M_{x_{\sigma(2)}} M_{x_{\sigma(3)}} M_{x_{\sigma(4)}} M_{x_{\sigma(5)}}(y) = 0. \tag{2}
$$
Its left side is nonzero in the commutative magmatic operad. Thus Conjecture 4.3 of [1] holds and Conjecture 4.2 of [1] does not. The authors' computation through degree five makes six the first possible degree of failure. As detailed in §5, the vanishing in degree six (and indeed all-arity hook vanishing) is already a logical consequence of [1, Propositions 2.1 and 2.2]; Theorem B supplies an explicit symmetric comb identity and a table-free universal operator proof directly from the axioms of $A$. We do not classify the full kernel in Theorem B.

**Proposition C.** On each isotypic component of $\mathsf{Lie}(n)$ indexed by $\lambda_1 \ge n - 2$, both maps to $A$ and to the Novikov operad are injective. In particular Conjecture 4.1 of [1] is valid on these components in every arity. At the opposite end, for every $n \ge 5$ the unique copy of $S^{(2, 1^{n-2})}$ in $\mathsf{Lie}(n)$ lies entirely in the ideal of the standard identity and hence in both kernels. No general equality of the two kernels is asserted.

## 2. Signed leaves

The three relations of [1, Theorem 3.1, (13)–(15)] identify, respectively, $(a \star b) \star c$ with $(b \star a) \star c$, $a \star (b \star c)$ with $b \star (a \star c)$, and the sum of the two bracketings of $(a, b, c)$ with the corresponding sum for $(b, c, a)$. For an oriented monomial $m$ of arity $n$ let $j$ be its last leaf and $d$ the depth of that leaf (root at depth zero). Its unnormalized coordinates are $(1, (-1)^{n-1-d} e_j)$; extend linearly, writing $(s, u)$ for a general vector. If $P$ has arity $p$ and $H$ has disjoint labels, then
$$
s(P \star H) = s(P) s(H), \qquad u(P \star H) = (-1)^{p-1} s(P) u(H).
$$
This proves directly that all three defining relations are killed even after arbitrary substitutions: the first two preserve the scalar and the signed last leaf; in each bracketing sum in the third, the last-leaf vectors cancel. The same two formulas propagate equality through any surrounding context. These are the coordinates of [1, §3.5] in another basis: $u_i = \phi_i$, $s = 2 \phi_\Theta + \sum_i \phi_i$. For $n \ge 3$ there are oriented right combs with coordinates $(1, e_j)$ for every $j$, and a tree with coordinates $(1, -e_j)$ (use a right spine of length $n - 2$ ending in $j$, with exactly one two-leaf subtree attached on the left). These span $k \oplus k^n$. By [1, Theorem 3.3], $D(n)$ has dimension $n + 1$; thus the coordinates detect equality. For $n = 1, 2$ equality is detected by inspection of the free generator and the identity.

Use the normalized coordinates
$$
(a, v) = \big(2^{1-n} s,\, (-2)^{1-n} u\big), \qquad t = -\tfrac{1}{2}.
$$
For a commutative binary tree $T$ evaluated by the symmetric star operation these are
$$
a = 1, \qquad v_i = t^{d_i(T)}. \tag{3}
$$
Indeed, exactly $2^{n-1-d_i}$ choices of orientations make $i$ the last leaf; each contributes the sign $(-1)^{n-1-d_i}$. Observe that $\mathsf{ComMag}/(R_2)$ is the operad of **level algebras** of Chataur–Livernet [12], and the labeled leaf-depth set operad of Ikonicoff [13, §5.1, Def. 5.1.1, Rem. 5.1.5, Prop. 5.1.8] already records integer leaf depths $d_i(T)$ (satisfying $\sum_i 2^{-d_i(T)} = 1$) with additive depth under grafting; the map $T \mapsto (1, (t^{d_i(T)})_i)$ is the exponential linearization of this level-operad structure at parameter $t$. What is specific to $D = \mathsf{AntiPreLie}^{!}$ is the specialization $t = -1/2$ together with the linear relation $(R_1)$: in $(R_1)$ only the $b, c$ coordinates can remain, with coefficient at $b$ equal to $2(t^3 - t^2) + t^2 - t = t(t - 1)(2t + 1) = 0$ and coefficient at $c$ its negative, while $(R_2)$ compares trees with every depth two and both have zero augmentation difference. This proves factorization through $Q$ from the defining dual identities, not by specialization to individual algebras.

In arity three the tree $H_j$ with outer leaf $j$ has $v_j = -1/2$ and all other entries $1/4$. The three vectors form a basis of the hyperplane $\sum v_i = 0$ in $k \oplus k^3$. In arity four let $B = (ab)(cd)$, independent of pairing by $(R_2)$. Let $U_i$ be the mean of the six combs with outermost leaf $i$ over the orderings of the other three inputs. Its coordinates are $(1, -e_i/2)$: the other depths contribute $t^2 + 2 t^3 = 0$. Writing $\overline{U} = \frac{1}{4} \sum_i U_i$, define in $Q(4)$
$$
E_0 = (B + 2 \overline{U})/3, \qquad E_i = 2(E_0 - U_i).
$$
Their coordinates are $(1, 0)$ and $(0, e_i)$, respectively. In any arity $n > 4$, substituting arbitrary monomials for any unmarked inputs retains these coordinates, provided that in the marked case $i$ remains a single leaf. This follows from (3), or the substitution rule in §4. Thus the image has dimension $n + 1$ throughout this range; injectivity of $Q \to D$ (i.e., that $(R_1)$ and $(R_2)$ generate the entire kernel ideal at $t = -1/2$) is established in §3.

## 3. A two-degree presentation test and the global upper bound

**Lemma 1.** The maps $Q(4) \to D(4)$ and $Q(5) \to D(5)$ are injective.

*Proof.* Let a functional on $Q(4)$ take the value $C^d_c$ on the comb with outer leaf $d$ and next leaf $c$; the remaining two form the cherry. The one balanced value is unrestricted for this count. From $(R_1)$ in (1),
$$
2(C^d_c - C^d_b) + C^c_b - C^b_c = 0.
$$
Hence $C^d_c - C^d_b$ is independent of $d \notin \{b, c\}$. The resulting differences are additive along triples, by choosing the unused fourth letter as $d$. They are therefore $t_c - t_b$ for some scalars $t_j$ (here subscripts distinguish these potentials from the constant $t$). Write $C^d_c = s_d + t_c$; the displayed identity now says $s_c + t_c = s_b + t_b = K$. Thus
$$
C^d_c = K - t_d + t_c. \tag{4}
$$
This gives at most four free comb values (the potentials are modulo a common constant) and one balanced value.

Now consider a functional on $Q(5)$. A root with a singleton $z$ has either a balanced four-leaf child, with value $A_z$, or a comb child. By (4) the latter has value $K_z - t_{zy} + t_{zx}$ when the child's outer and next leaves are $y, x$. A root of type $3 + 2$ has value $B_{ij} = B_{ji}$ depending only on the deepest pair $ij$ in the three-leaf child: relation $(R_2)$ of (1), with $ij$ substituted into one slot, permutes the other three leaves. These two root types exhaust the trees. In $(R_1)$ of (1) put $a = x$, $b = (ij)$, $c = y$, $d = z$. The four terms give exactly
$$
B_{xz} = 2(K_z - A_z + t_{zx} - t_{zy}) + A_y. \tag{5}
$$
For fixed $z$, comparing $y, y' \ne z$ with a common $x \notin \{z, y, y'\}$ yields $A_y - 2 t_{zy} = A_{y'} - 2 t_{zy'} = c_z$ for a scalar $c_z$ depending only on $z$. Thus $t_{zh} = (A_h - c_z)/2$ for every $h \ne z$, so the common shift $c_z$ cancels in every difference $t_{zx} - t_{zy} = (A_x - A_y)/2$ and gives $B_{xz} = 2(K_z - A_z) + A_x$. Symmetry $B_{xz} = B_{zx}$ says $2 K_z - 3 A_z = c$ is a single global constant independent of $z$. Substituting back yields explicitly
$$
B_{xz} = c + A_z + A_x, \qquad K_z - t_{zy} + t_{zx} = (c + 3 A_z + A_x - A_y)/2.
$$
Hence all tree values are uniquely determined by the five scalars $A_z$ and the single constant $c$ (with no additional freedom in the $c_z$). We have proved the upper bounds $\dim Q(4) \le 5$ and $\dim Q(5) \le 6$. The independent vectors of §2 give equality. $\square$

**Lemma 2 (moving unmarked factors).** Take $E_0$ with four interchangeable slots, or $E_i$ with the marked slot kept separate and the other three interchangeable. Substitute nonempty, disjointly labelled commutative binary monomials in the interchangeable slots. The resulting element depends only on the union of the unmarked labels, not on their arrangement or bracketing.

*Proof.* Denote the interchangeable part of the operation by $F$. It is symmetric there by construction and (1). One can transfer a factor from one slot to another:
$$
F(uv, w, \ldots) = F(u, vw, \ldots). \tag{6}
$$
For distinct single variables on the two sides this is an equality in arity five by (3) and Lemma 1: the unmarked coordinates at the split slot are zero and every monomial has augmentation one. For arbitrary arguments it follows by substitution. In the marked case the distinguished argument is unchanged.

With at least three interchangeable slots, (6) implements a rotation inside one slot:
$$
F((ab)c, d, e) = F(ab, cd, e) = F(a, cd, be) = F(ac, d, be) = F((ac)b, d, e).
$$
Other slots are suppressed. Commutativity gives associativity at the root of that slot. To rotate at any specified internal node, transfer the sibling at each ancestor of that node to one spare slot, rotate at the exposed root, then undo the transfers in reverse order. After these steps any individual slot can be rebracketed and reordered. Finally choose prescribed singleton labels in turn. Move every other factor from the current slot of the desired label to a different not-yet-fixed slot, and fix that singleton; interchangeable slots may be permuted. Stop when only one slot remains, and give that slot a fixed bracketing of its remaining labels. This gives a finite reduction to a common forest. $\square$

For the full label set define $E_{0,n}$ by such a forest at $E_0$; define $E_{i,n}$ by fixing $i$ as the marked leaf at the four-ary marked element. These are explicit standard elements: take the smallest available unmarked labels as singleton slots in increasing order, and use an increasing left comb of the remaining labels in the last slot. For arity five, splitting the marked slot into two leaves $i', i''$ gives
$$
E_{i,4}|_{i = i' i''} = t(E_{i',5} + E_{i'',5}). \tag{7}
$$
This is an equality in $Q$ by Lemma 1 and the coordinates (3). In (7) the three other inputs may be replaced by arbitrary monomials.

To reduce an $n$-leaf tree, $n > 4$, contract any cherry to a leaf. Inductively expand the contracted tree in the stated elements and restore the cherry by linearity. In an unmarked slot use Lemma 2. At a marked leaf use (7), substituting the three unmarked inputs of the chosen forest; in each resulting term the marked input is again a single leaf, so apply Lemma 2. The induction starts with the basis of $Q(4)$ from Lemma 1, shortens the tree at every recursive call, and spans $Q(n)$ by the $n + 1$ standard elements. Their independent coordinates finish Theorem A.

## 4. The operad in coordinates

In arity one the basis is the identity, with coordinates $(1, 1)$. In arity two it is the symmetric operation, with coordinates $(1, t, t)$. In arity three it is the basis $H_j$ from §2. From arity four onward it is $E_{0,n}, E_{1,n}, \ldots, E_{n,n}$. The symmetric-group modules are respectively trivial, trivial, the permutation module $k^3$, and $k \oplus k^n \simeq 2 S^{(n)} \oplus S^{(n-1, 1)}$. The $k^3$ here decomposes as $S^{(3)} \oplus S^{(2, 1)}$. This uses only relabelling and should be distinguished from the ambient decomposition [1, Corollary 3.9].

Here is one multiplication table covering **all** sizes and slots, including units. For disjoint new inner labels $J$, insert $(b, w)$ into slot $i$ of $(a, v)$. Output
$$
(ab, z), \qquad z_h = b v_h\ (h \ne i\text{ an old label}), \qquad z_h = v_i w_h\ (h \in J). \tag{8}
$$
Use disjoint representatives before the usual order-preserving relabelling. On trees the depth in a grafted branch is the sum of two depths while all other depths are unchanged—the additive depth law of the level operad [12, 13] under the exponential map $d \mapsto t^d$—and bilinearity extends (8) to the full $(n + 1)$-dimensional quotient $Q$ at $t = -1/2$. To read this explicitly in the displayed bases: in output arities one and two the coefficient is $ab$; in arity three the coefficient of $H_j$ is $(ab - 4 z_j)/3$; thereafter the coefficients are $ab, z_1, \ldots, z_N$. In particular, when both arities are at least four, $E_0 \circ_i E_0 = E_0$, $E_0 \circ_i E_j = 0$ for marked $j$, $E_h \circ_i E_0 = E_h$ for marked $h \ne i$ and is zero for $h = i$, while $E_h \circ_i E_j$ for two marked inputs is zero unless $h = i$, in which case the answer is $E_j$ with its inner label. Formula (8) also immediately verifies the associativity of these tables.

## 5. An alternating identity for the original symmetric product

As noted in the Priority Note, the arity-six character table of [1, §2.2, Proposition 2.1] has no partition with five rows (maximum four rows), so restricting $A(6)$ to $S_5$ already contains no sign representation—meaning that the vanishing of (2) (and hence the disproof of Conjecture 4.2) is already logically implied by [1, Proposition 2.1], just as [1, Proposition 2.6] already exploits the missing hook for the *skew* operation. Even more, combining [1, Proposition 2.1] in arities six and seven with [1, Proposition 2.2] suffices to deduce all-arity vanishing of $S^{(2, 1^{n-2})}$ by induction (recorded at the end of the Corollary below). To uncover the underlying algebraic mechanism without relying on computed character tables, we first give a self-contained universal operator derivation directly from the defining axioms of $A$.

Tensor any ordinary anti-pre-Lie algebra with an exterior algebra, multiplying exterior coefficients in their displayed order. Moving two homogeneous coefficients past each other gives the sign rule. Thus the two identities [1, (1), (2)] have the following signed forms on homogeneous elements, where the bracket is the supercommutator:
$$
[L_u, L_v]_{\rm s} = -L_{[u, v]}, \qquad \sum_{\rm cyc} (-1)^{|u||w|} [u, v] \circ w = 0. \tag{9}
$$
This follows also by sorting the exterior coefficients into the same order in each term of the ordinary identities.

Take odd $x$, put $a = x \circ x$, and on a homogeneous $z$ of parity $d$ define $p z = x \circ z$, $r z = (-1)^d z \circ x$, $q z = a \circ z$, $s z = z \circ a$. The signed cyclic identity on three copies of $x$ gives $a \circ x = 0$; the first identity gives $q = -p^2$, and hence $x \circ a = p^2 x = 0$. The substitutions below record all signs needed subsequently:
$$
\begin{array}{c|c}
\text{instance of (9)} & \text{operator equation} \\ \hline
\text{cyclic } (x, x, z) & q = -r(p - r) \\
{[L_x, L_z]_{\rm s}}(x) & pr - s = r(p - r) \\
{[L_x, L_z]_{\rm s}}(a) & ps = -s(p - r) \\
{[L_a, L_z]_{\rm s}}(x) & qr = -r(q - s).
\end{array}
$$
For example $[x, z] = (p - r) z$ has parity $d + 1$, so its right product by $x$ equals $(-1)^{d+1} r(p - r) z$. The cyclic sum in the first row is $2 (-1)^d (q + r(p - r)) z$. In the last row $[a, z] = (q - s) z$ has parity $d$.

Eliminating $q, s$ gives $rp = p^2 + r^2$ and $s = pr - p^2$. Since $p(rp - r^2) = p^3$, the third row yields $2 p^2 r = p^3$. The fourth gives $rpr = -p^2 r$; multiplying $rp = p^2 + r^2$ on the right by $r$ yields $r^3 = -p^3$. Hence $p^3$ commutes with both $p$ and $r$. Moreover
$$
p^2 r p = p^4/2, \qquad p^2 r^2 = p^4/4, \qquad p^2 r p = p^4 + p^2 r^2,
$$
so $p^4 = 0$ and $p^3 r = r p^3 = 0$. In length four, any word containing $ppp, ppr, rpr, rrr$ vanishes by these equations. The only words not immediately excluded are $prpp, prrp, rrpp$; the first equals $prrp$ by $rp = p^2 + r^2$, and $rrpp = r(rp)p = rp^3 + r^3 p = 0$. Thus $U = prrp$ spans length four. But $pU = p^2 r^2 p = 0$ and $rU = (rpr)rp = 0$, proving that every word of length five vanishes.

Now take $x = \sum_{i=1}^5 \theta_i x_i$ with distinct exterior generators and put $y$ in even degree. The coefficient of $\theta_1 \cdots \theta_5$ in $(p + r)^5 y$ is exactly (2): the right multiplication sign compensates the move of the new exterior generator from the right to the left. In the free commutative magma all $120$ terms in (2) are distinct trees. The innermost leaf adjacent to $y$ recovers the last letter, and the other leaves are read successively along the unique spine. Thus no terms cancel there. This proves Theorem B. Theorem B does not contradict the pre-Lie freeness theorem of Bergeron and Loday [2]; the sign in the first identity of (9) differs.

**Corollary.** For every $n \ge 6$, $A(n)$ contains neither the sign module nor the hook $S^{(2, 1^{n-2})}$. The entire unique copy of this hook in $\mathsf{ComMag}(n)$ lies in the symmetric-product kernel. Moreover the length-four computation gives another proof of the standard Lie identity of degree five from [1, Appendix A].

*Proof.* A tree in the single odd variable $x$ of degree greater than two vanishes: $a \circ x = x \circ a = 0$ as proved above and $a \circ a = -p^2 a = 0$; induction separates at the root. In an oriented monomial with one even variable $y$, read the path from $y$ to the root. Every sibling is thus either $x$ or $a$, or else the monomial vanishes. Up to signs its value is a word in $p, r, q, s$ on $y$; substituting $q = -p^2$ and $s = pr - p^2$ makes every term a word of length exactly the number of copies of $x$. All vanish for length at least five. Extracting the top exterior coefficient as above proves that the alternation in any $n - 1$ slots of every tree is zero. By branching, neither partition obtained by adding one box to $(1^{n-1})$ can occur in $A(n)$.

For the source, each unlabelled tree shape contributes the permutation representation induced from the trivial representation of its stabilizer. The hook in question is the standard reflection module twisted by sign. A cherry transposition requires any invariant in this twist to lie on the one-dimensional difference line of its two labels. Two disjoint cherries impose two distinct lines with zero intersection. A tree with only one cherry must be a comb (otherwise a node with two non-leaf children has a cherry on each side), and its stabilizer consists exactly of the identity and the cherry swap. This shape therefore contributes exactly one hook, and no shape contributes a sign copy. In degree six the orbit of (2) spans the entire five-dimensional hook: it is a nonzero quotient of the module induced from the sign of $S_5$, and its other possible constituent, sign, is absent. Finally $(p - r)^4 = 0$: among the three potentially surviving words above, $prpp = prrp$ enter with opposite signs and $rrpp = 0$. Polarizing now uses the ordinary commutator in each slot and gives precisely $\mathrm{st}_5 = 0$. $\square$

*Remark (Short table-based deduction from [1, Propositions 2.1–2.2]).* Let $P_n$ be the assertion that in every $n$-ary oriented tree with one distinguished input $y$, alternating the remaining $n - 1$ inputs vanishes in $A(n)$. In the character table of [1, Proposition 2.1], every partition in $A(6)$ has at most $4$ rows and every partition in $A(7)$ has at most $5$ rows (although $(3, 1^4)$ occurs, no $6$-row partition does), so branching immediately implies $P_6$ and $P_7$. In the exterior envelope with an odd variable $x$, [1, Proposition 2.2] (absence of the sign module in $A(m)$ for $m \ge 3$) implies that every pure-$x$ subtree of arity $\ge 3$ vanishes. For $n \ge 8$, splitting any monomial with one even $y$ and $n - 1$ odd $x$'s at the root forces the non-$y$ child to have arity $1$ or $2$, leaving the $y$-child with arity $n - 1$ or $n - 2$, which vanishes by strong induction; polarizing recovers $P_n$ for all $n \ge 6$. Thus the operator proof above is distinguished not by discovering a previously unreachable all-arity obstruction, but by giving a completely table-free algebraic mechanism from the defining axioms alone.

## 6. A stable range for the commutator

Let $m \ge 0$. In the free Lie algebra the component with $m$ copies of $x$ and single copies of $y, z$ is spanned by
$$
[\operatorname{ad}_x^i y, \operatorname{ad}_x^{m-i} z], \qquad 0 \le i \le m. \tag{10}
$$
Indeed a nonzero bracket with just one distinguished letter is, up to sign, an iterated adjoint by $x$, since a pure $x$-bracket of length greater than one vanishes. At the lowest common ancestor of $y, z$ we therefore get a bracket of the indicated kind; the remaining adjoints distribute over it by the derivation rule.

For polynomial vector fields write $D = d/dX$. Substitute $x = D$, $y = fD$, $z = gD$. The coefficient of $D$ in (10) is $f^{(i)} g^{(m-i+1)} - f^{(i+1)} g^{(m-i)}$. The $m + 2$ bilinear jets $f^{(j)}(0) g^{(m+1-j)}(0)$ are independent by taking divided monomials for $f, g$. The $m + 1$ consecutive differences are therefore independent. This is an actual test in a Novikov commutator algebra (use $f * g = f g'$ in the convention of [1, §2.4]). The surjection from $A$ to the Novikov operad in [1, §2.4, Proposition 2.3] sends $a \circ b$ to $a * b + 2 b * a$ and hence sends the bracket to the negative of the Novikov commutator. Thus (10) loses no dimension in either target.

Finally, specializing $m = n - 2$ variables to one letter identifies the multilinear component symmetric in those slots with the multidegree just tested: polarize back and divide by $m!$. By the branching rule $S^\lambda$ contains an $S_m$-fixed vector exactly when $\lambda_1 \ge m$ (successively remove the two boxes to reach the one-row partition). A nonzero kernel in any such isotypic component would contain a full irreducible copy and hence a nonzero fixed vector. This proves Proposition C for $n \ge 2$; $n = 1$ is immediate. The inclusions $\langle \mathrm{st}_5 \rangle \subseteq \ker(\mathsf{Lie} \to A) \subseteq \ker(\mathsf{Lie} \to \mathsf{Nov})$ and the positive check through arity nine are already in [1, §4.1.1]. Molev's full symmetric-group description [3] is prior work; Proposition C is an elementary separation argument on particular components, not a new computation of that character. The general generation problem for vector-field identities is distinguished from the classification of equivariant operations in [4].

The multiplicity and generator of the tall hook are classical [11, §4.8.3] and are explicitly recalled by [1, proof of Proposition 2.6]; its inclusion in the ideal below is a consequence of the known standard identity, not an independent computation of a new Witt identity. For a direct verification take the multilinear right-nested Lie combs ending at a fixed letter $y$ with the other $n - 1$ letters in all orders. These are a basis: Jacobi, in the form $\operatorname{ad}_{[u, v]} = [\operatorname{ad}_u, \operatorname{ad}_v]$, expands all the adjoints along the path to $y$ into such combs. Independence follows in the associative commutator model, since each comb has a unique associative word ending in $y$, with coefficient one. Restriction to $S_{n-1}$ is therefore regular; its sign subspace is the line obtained by alternating such a comb. For $n \ge 3$ full alternation in all $n$ letters kills every Lie comb by Jacobi on the innermost three. Branching now gives exactly one copy of $S^{(2, 1^{n-2})}$. For $n \ge 5$ the alternating comb belongs to $\langle \mathrm{st}_5 \rangle$: first alternate the four *outermost* adjoints, treating the entire remaining nested expression as the fifth argument; then alternate all $n - 1$ adjoints and divide by $4!$. The result is the alternating comb. Its symmetric-group orbit therefore exhausts this hook and proves the final assertion of Proposition C. This argument requires neither a finite-range extrapolation nor an assumption that every Witt identity follows from $\mathrm{st}_5$.

PBW theorems for the distinct pairs involving pre-Lie, post-Lie, and dendriform-type algebras [9, 10] supply no embedding of the symmetric product considered here. Likewise, the operad surjection $A \twoheadrightarrow \mathsf{Nov}$ only transports identities **downward** from $A$ to $\mathsf{Nov}$: the degree-four Tortken identity [5] and the recent description of the symmetric operation in a free Novikov algebra by Dzhumadil'daev and Ismailov [14] (which studies the symmetric Novikov suboperad, distinct from the full free-Novikov module paper [6]) do not lift backward to $A$ and do not determine the dual operad $D$. The differential Novikov algebra is used here only as a test for the Lie operation, not for magmatic freeness.

## Verification

The accompanying standalone Python 3.9 script `verify_antiprelie_symmetric_suboperads.py` (standard library only, exact integer and rational arithmetic, zero floating-point operations) independently verifies:
- the normalized leaf-depth coordinates (3), bases, and exact dimensions of $Q(n)$ vs. $D(n)$ for $n = 1, \ldots, 6$, plus complete partial composition tables (8) and associativity;
- exact original-axiom ranks for $A(1), \ldots, A(5)$ ($1, 2, 8, 45, 304$) and symmetric suboperad ranks ($1, 1, 3, 15, 105$), showing $n = 6$ is the minimal arity of failure for Conjecture 4.2;
- the operator algebra identities from (9), vanishing of all length-five words in $p, r$, and exact vanishing of the $120$-comb alternating polynomial (2) in $A(6)$ while remaining nonzero in $\mathsf{ComMag}(6)$;
- the vector-field jet independence of (10) for Proposition C.

Run commands:
```sh
python -B -S verify_antiprelie_symmetric_suboperads.py
python -B -S -O verify_antiprelie_symmetric_suboperads.py
python -B -S verify_antiprelie_symmetric_suboperads.py --mutate
```

## References

1. C. Bai, V. Dotsenko, G. Liu, and H. Wang, *The operad of anti-pre-Lie algebras and its Lie elements*, [arXiv:2610.15858v1](https://arxiv.org/abs/2610.15858v1), 2026, especially §§2.2, 2.4, 3.2, 3.5, 4.1–4.2.
2. N. Bergeron and J.-L. Loday, *The symmetric operation in a free pre-Lie algebra is magmatic*, Proc. Amer. Math. Soc. 139 (2011), 1585–1597, [arXiv:1004.1204](https://arxiv.org/abs/1004.1204).
3. A. I. Molev, *The algebraic structure of the Lie algebra of vector fields on the line*, Mat. Sb. (N.S.) 134(176) (1987), 82–92 (English transl.: Math. USSR-Sb. 62 (1989), 83–94, [DOI](https://doi.org/10.1070/SM1989v062n01ABEH003227)).
4. V. Dotsenko, F. Mashurov, and B. Sartayev, *Invariant operations on vector fields on the line are Lie polynomials*, [arXiv:2611.11900](https://arxiv.org/abs/2611.11900), 2026.
5. A. S. Dzhumadil'daev, *Novikov-Jordan algebras*, Comm. Algebra 30 (2002), 5207–5240, [DOI](https://doi.org/10.1081/AGB-120015649). The degree-four Tortken identity concerns the Novikov symmetric product, not (2).
6. A. S. Dzhumadil'daev and N. A. Ismailov, *$S_n$- and $GL_n$-module structures on free Novikov algebras*, J. Algebra 416 (2014), 287–313.
7. M. R. Bremner and V. Dotsenko, *Algebraic Operads: An Algorithmic Companion*, CRC Press, 2016.
8. G. Liu and C. Bai, *Anti-pre-Lie algebras, Novikov algebras and commutative 2-cocycles on Lie algebras*, J. Algebra 609 (2022), 337–379.
9. V. Dotsenko and P. Tamaroff, *Endofunctors and Poincaré–Birkhoff–Witt theorems*, [arXiv:1804.06485](https://arxiv.org/abs/1804.06485).
10. V. Gubarev, *Poincaré–Birkhoff–Witt theorem for pre-Lie and postLie algebras*, [arXiv:1903.02960](https://arxiv.org/abs/1903.02960).
11. Y. Bahturin, *Identical Relations in Lie Algebras*, 2nd ed., De Gruyter Expositions in Mathematics 68, 2021, [DOI](https://doi.org/10.1515/9783110566659).
12. D. Chataur and M. Livernet, *Adem–Cartan operads*, Comm. Algebra 33 (2005), 4337–4360, [arXiv:math/0209363](https://arxiv.org/abs/math/0209363) (level algebras and the interchange relation $(R_2)$).
13. S. Ikonicoff, *Divided power algebras over an operad*, [arXiv:1712.03694](https://arxiv.org/abs/1712.03694), Section 5.1 (Definition 5.1.1, Remark 5.1.5, and Proposition 5.1.8 on labeled leaf-depth grafting).
14. A. S. Dzhumadil'daev and N. A. Ismailov, *The symmetric operation in a free Novikov algebra*, J. Algebra (2026), [DOI](https://doi.org/10.1016/j.jalgebra.2026.11.026).
