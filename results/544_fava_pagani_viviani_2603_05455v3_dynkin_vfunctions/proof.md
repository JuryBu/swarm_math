# Six Markings Obstruct the Genus-One Non-Separating Degeneracy Map (Question 8.34)

## Abstract

We resolve [1, Question 8.34] negatively and establish the exact threshold for surjectivity: the genus-one non-separating degeneracy map $\mathcal{D}^{\mathrm{ns}} : \Sigma^{\mathrm{ns}}_{1,n} \to \operatorname{Deg}^{\mathrm{ns}}_{1,n}$ is surjective if and only if $1 \le n \le 5$. On six markings, partition $[6]$ into three disjoint pairs and declare all unions of pairs together with all eight transversals degenerate ($D_0$). After normalizing singleton values to zero, the pair decomposition forces $f(U) = -3$, whereas complementary transversals force $f(U) = 2t$, a parity contradiction requiring no computation. Deleting one complementary pair of transversals yields a second impossible system ($D_1$) with the same obstruction on the remaining connected six-cycle of transversals. Both obstructions pull back to every $N \ge 6$ and every prescribed integer Euler characteristic $\chi$. Complementing the known non-classical examples of [1, Example 8.35] and [4], we complete the exact three-way classification of all $3{,}708$ labelled Dynkin systems ($63$ $S_6$-orbits) on six markings into $2{,}321$ ($47$ orbits) classically realizable, $1{,}312$ ($14$ orbits) non-classically realizable only, and $75$ ($2$ orbits: $15$ copies of $D_0$ and $60$ copies of $D_1$) completely non-realizable, with an explicit readable certificate table for all $63$ orbits in the Appendix.

## 1. The Disjoint-Union Defect, Scope, and Prescribed Euler Characteristic

Let $U = [n] = \{1, \dots, n\}$ ($n \ge 1$). We follow the conventions of Fava, Pagani, and Viviani [1, Section 8.3, (8.45)–(8.49), pp. 66–68] (noting that in (8.49) the membership notation $A \in [n]$ means $A \subseteq [n]$). A *Dynkin system* $D \subseteq 2^U$ contains $\varnothing$ and is closed under complements and disjoint unions (hence contains $U$). Writing $e(X) = 0$ for $X \in D$ and $e(X) = 1$ for $X \notin D$, a *non-separating V-function* realizing $D$ with integer Euler characteristic $\chi \in \mathbb{Z}$ is a function $f : 2^U \to \mathbb{Z}$ with $f(\varnothing) = 0$, $f(U) = \chi$,
\[
 f(X) + f(U \setminus X) = \chi + e(X) \qquad (\forall\, X \subseteq U),
\]
and for every three-part decomposition $U = X \sqcup Y \sqcup W$, letting $r \in \{0, 1, 3\}$ be the number of parts belonging to $D$ (two parts in $D$ force the third to lie in $D$ by disjoint union and complement), the excess $f(X) + f(Y) + f(W) - \chi$ equals $0$ when $r = 3$, $1$ when $r = 1$, and either $1$ or $2$ when $r = 0$. (Empty parts introduce no extra constraint.)

**Three-level distinction and attribution.** For a fixed number of markings $n$, one must distinguish three strictly stronger phenomena:
1. a single non-separating V-function $f$ failing to be classical (i.e., not of the ceiling form [1, (5.10)]);
2. an entire Dynkin system $D$ admitting a non-separating V-function realization, yet admitting no classical realization;
3. an entire Dynkin system $D$ admitting **no** non-separating V-function realization at all.

In [1, p. 68], surjectivity of $\mathcal{D}^{\mathrm{ns}}$ and classicality of every non-separating V-function are already stated for $1 \le n \le 5$; for $n = 6$, [1, Example 8.35] (and earlier [4, Theorem 6.5 and Example 6.15] in the fine setting) already exhibits non-classical V-functions and excludes classical realizations (levels 1–2), while leaving open in [1, Question 8.34] whether every Dynkin system is realizable (level 3). Our contribution is the first proof of level-3 impossibility ($D_0, D_1$), its persistence for all $N \ge 6$ and all $\chi \in \mathbb{Z}$, and the exact $63$-orbit three-way classification at $n = 6$.

**Equivalent disjoint-union defect formulation.** For disjoint $X, Y \subseteq U$, set $Z = X \sqcup Y$, $W = U \setminus Z$ (so $e(W) = e(Z)$), and $c(X, Y) := f(X) + f(Y) - f(Z)$. Subtracting $f(Z) + f(W) = \chi + e(Z)$ from the three-part equation for $(X, Y, W)$ yields $f(X) + f(Y) + f(W) - \chi = c(X, Y) + e(Z)$, giving the exact equivalence:
\[
\begin{array}{c|c}
\text{Case} & c(X, Y) = f(X) + f(Y) - f(X \sqcup Y) \\ \hline
X \in D \text{ or } Y \in D & 0 \\
X, Y \notin D,\quad X \sqcup Y \in D & 1 \\
X, Y, X \sqcup Y \notin D & 0 \text{ or } 1.
\end{array} \tag{1}
\]
Conversely, (1) across all disjoint pairs together with $f(\varnothing) = 0, f(U) = \chi$ implies the complement equation (take $Y = X^c, Z = U$) and recovers every three-part equation by adding $e(Z)$ back.

**Normalization and recovery of any prescribed $\chi$.** Given any integer point weights $w = (w_1, \dots, w_n) \in \mathbb{Z}^n$, replacing $f(X)$ by $f(X) - \sum_{i \in X} w_i$ preserves $D$ and every defect $c(X, Y)$ while shifting $\chi = f(U)$ to $\chi - \sum_{i=1}^n w_i$; the same holds for classical real weights in [1, (5.10)]. Choosing $w_i = f(\{i\})$ normalizes all singletons to $f(\{i\}) = 0$ (which does not simultaneously keep $\chi$ arbitrary). Conversely, starting from any normalized realization with $f(\{i\}) = 0$ and total $f(U) = \chi_0$, adding the integer $\chi - \chi_0$ to a single chosen marking $1$ (i.e., replacing $f(X)$ by $f(X) + (\chi - \chi_0)\mathbf{1}_{1 \in X}$) recovers a realization of the same Dynkin system $D$ with any prescribed integer Euler characteristic $\chi$. Thus realizability of $D$ (and classical realizability of $D$) is independent of $\chi \in \mathbb{Z}$.

## 2. Two Impossible Systems and Persistence for All $N \ge 6$

**Theorem (Negative Answer to Question 8.34).** *Let $U = [6]$ be partitioned into three disjoint pairs $P_1, P_2, P_3$. Let $D_0$ consist of all $8$ unions of pairs together with all $8$ transversals choosing one point from each pair, and let $D_1$ be obtained from $D_0$ by deleting one transversal and its complement. Both $D_0$ and $D_1$ are Dynkin systems, and neither admits a non-separating V-function realization for any $\chi \in \mathbb{Z}$.*

*Proof.* Label the elements of $P_1, P_2, P_3$ by the three nonzero elements $a, b, a + b \in \mathbb{F}_2^2$, respectively. For any $X \subseteq U$ with occupation parities $(p, q, r) \in \mathbb{F}_2^3$ on the three pairs, the label sum is $(p + r) a + (q + r) b$, which vanishes precisely when $p = q = r$—that is, $X$ is either a union of pairs (all even) or a transversal (all odd). Because the total label sum of $U$ is $0$ and label sums add on disjoint unions, $D_0$ is a Dynkin system. Passing to $D_1$ preserves $\varnothing$, $U$, and complements. For disjoint unions in $D_1$: two unions of pairs have union a union of pairs; no nonempty union of pairs is disjoint from any transversal; and two disjoint transversals must be complements, whose union is $U \in D_1$. Hence $D_1$ is also a Dynkin system.

Suppose for contradiction that $f$ realizes $D_0$ or $D_1$. By Section 1, shift $f$ by integer point weights so that $f(\{i\}) = 0$ for all $i \in [6]$. Every singleton is nondegenerate while each pair $P_j$ is degenerate, so (1) gives $f(P_j) = f(\{x\}) + f(\{y\}) - 1 = -1$. Because disjoint unions of degenerate sets have defect $0$,
\[
 f(U) = f(P_1) + f(P_2) + f(P_3) = -3. \tag{2}
\]
Now let $T, T'$ be two retained transversals differing in a single pair, and set $B = T \cap T'$. Since $B$ contains one point from each of two distinct pairs, its $\mathbb{F}_2^2$-label sum is nonzero, so $B \notin D_0$ (and hence $B \notin D_1$). Writing $T = B \sqcup \{u\}$ and $T' = B \sqcup \{u'\}$ with $B, \{u\}, \{u'\}$ nondegenerate and $T, T'$ degenerate, (1) gives
\[
 f(T) = f(B) + f(\{u\}) - 1 = f(B) - 1 = f(T').
\]
The adjacency graph on all eight transversals is the $3$-cube $Q_3$ (connected); deleting two opposite vertices $000, 111$ leaves the connected $6$-cycle $100 - 110 - 010 - 011 - 001 - 101 - 100$. Therefore all retained transversals take the same integer value $t$. Picking any retained transversal $T$ and its complement $T^c$ (both degenerate), (1) gives $f(U) = f(T) + f(T^c) = 2t$, contradicting (2). $\square$

**Corollary (Persistence for All $N \ge 6$ and All $\chi \in \mathbb{Z}$).** *For every $N \ge 6$ and every $\chi \in \mathbb{Z}$, the map $\mathcal{D}^{\mathrm{ns}} : \Sigma^{\mathrm{ns}}_{1,N}(\chi) \to \operatorname{Deg}^{\mathrm{ns}}_{1,N}$ is not surjective.*

*Proof.* Fix six distinguished points $S \subseteq [N]$ and define $D'_i := \{A \subseteq [N] : A \cap S \in D_i\}$ ($i \in \{0, 1\}$). Since intersecting with $S$ preserves $\varnothing$, $U$, complements, and disjoint unions, $D'_i$ is a Dynkin system on $[N]$. Choose any partition of $[N]$ into six nonempty blocks $B_1, \dots, B_6$ each containing one point of $S$, and define the block-union embedding $s : 2^{[6]} \to 2^{[N]}$, $s(X) = \bigsqcup_{j \in X} B_j$. Then $s(\varnothing) = \varnothing$, $s([6]) = [N]$, $s(X) \cap S = X$ (so $e'(s(X)) = e(X)$), and $s$ sends every two-part or three-part decomposition of $[6]$ to one of $[N]$. If $f'$ realized $D'_i$ with Euler characteristic $\chi$, then $f := f' \circ s$ would realize $D_i$ with the same $\chi$, contradicting the Theorem. $\square$

## 3. Complete Finite Boundary Classification ($1 \le n \le 6$)

**Theorem (Six-Point Three-Way Classification and Sharp Threshold).** *On $n = 6$ markings, the $3{,}708$ labelled Dynkin systems ($63$ $S_6$-orbits; cf. OEIS A380571 [2] and A381471 [3]) partition into exactly:*

| Strongest available realization on $n = 6$ | Labelled systems | $S_6$-orbits |
|:--|--:|--:|
| Admits a classical realization | $2{,}321$ | $47$ |
| Admits a V-function realization, but no classical realization | $1{,}312$ | $14$ |
| Admits no V-function realization | $75$ | $2$ |
| **Total** | **$3{,}708$** | **$63$** |

*The $75$ non-realizable systems are precisely the $15 = 6!/(2^3 \cdot 3!)$ relabellings of $D_0$ and the $60 = 15 \times 4$ relabellings of $D_1$ (the pairs are uniquely recovered as the $2$-element degenerate sets, so these two orbits are disjoint). For $1 \le n \le 5$, every Dynkin system is classically realizable and every non-separating V-function is classical.*

*Verification methodology.* Two completely independent pure-standard-library exact integer verifiers (`verify_fava_pagani_viviani_dynkin.py` and `verify_fava_pagani_referee.py`, zero floating-point operations) regenerate all $3{,}708$ systems and $63$ orbits from the axioms (without reading any precomputed table) and cross-check every claim:
1. **Dynkin enumeration and orbits.** Representing a complement-closed family by one bit per complement pair, Dynkin closure is equivalent to forbidding exactly two true bits in every three-part decomposition into nonempty parts (implemented independently via recursive unit-propagation branching and via lexicographic Horn next-closure). All outputs are re-checked directly against the three Dynkin axioms and partitioned into disjoint $S_n$-orbits.
2. **Constructive V-function realizations and $\mathbb{F}_2$ certificates.** Setting $g = -f$ on normalized realizations gives $0 \le g(A) \le |A| - 1$ for nonempty $A$. For each of the $61$ positive $S_6$-orbits, exact constraint-propagated integer search produces an explicit $64$-entry vector $g$ (listed in full in the Appendix), which is independently checked against the original endpoints, all complement equations, and every three-part decomposition (including empty parts). For the two negative orbits ($D_0, D_1$), both exhaustive search and exact $\mathbb{F}_2$ Gaussian elimination on the deterministic rows of (1) yield $0 = 1$ (and similarly directly on the lifted $n = 7, 8$ systems).
3. **Exact torus decision for classicality.** By [1, (5.10)], $D$ admits a classical realization if and only if there exists $x \in (\mathbb{R}/\mathbb{Z})^n$ at which $\sum_{i \in A} x_i \in \mathbb{Z}$ precisely for $A \in D$. Two independent exact integer decision procedures confirm the identical `47` classical vs `14` non-classical-only split:
   - *Submatrix-minor lattice test:* Extract an $r$-row basis $B$ of the real span of incidence rows of $D$ and an $r \times r$ nonsingular minor $C = B_J$ of determinant $\pm k \ne 0$. Moving $x$ along $\ker_{\mathbb{R}} B$ zeros $x_{J^c}$ while preserving $Bx \in \mathbb{Z}^r$ and every row in $\operatorname{span}_{\mathbb{R}}(D)$, forcing $k x_J \in \mathbb{Z}^r$. Testing all $k^r$ residue classes against **all** rows of $D$ (requiring integrality) and all outside rows in $\operatorname{span}_{\mathbb{R}}(D)$ (requiring non-integrality) is necessary and sufficient, because finitely many outside rows outside $\operatorname{span}_{\mathbb{R}}(D)$ are nonconstant on $\ker_{\mathbb{R}} B$ and can be avoided simultaneously by a small perturbation along a generic direction $h \in \ker_{\mathbb{R}} B$.
   - *Integral unimodular diagonalization:* Independent clean-room cross-check via left/right unimodular integer row and column operations bringing the incidence matrix of $D$ to diagonal form (preserving both torsion components of the kernel in $(\mathbb{R}/\mathbb{Z})^n$ and all outside rows).
4. **Full $1 \le n \le 5$ verification.** Exhaustive enumeration of all normalized V-functions $g = -f$ and explicit rational witnesses $g(A) = \lfloor \sum_{i \in A} u_i / q \rfloor$ ($0 \le u_i < q$, $q \mid \sum_i u_i$) matches every function on every orbit:

| $n$ | Labelled systems | $S_n$-orbits | Normalized labelled V-functions | Sufficient maximum $q$ |
|--:|--:|--:|--:|--:|
| $1$ | $1$ | $1$ | $1$ | $1$ |
| $2$ | $2$ | $2$ | $2$ | $2$ |
| $3$ | $5$ | $3$ | $6$ | $3$ |
| $4$ | $19$ | $7$ | $44$ | $5$ |
| $5$ | $137$ | $13$ | $1{,}100$ | $9$ |

## Appendix: Complete 63-Orbit Readable Certificate Table ($n = 6$)

Points are indexed $0, \dots, 5$; subset masks run $A = 0, \dots, 63$. Each orbit is represented by the lexicographically minimal sorted tuple of member masks. Column 1 gives the $64$-bit unsigned hexadecimal indicator of $D$ (bit $A$ is $1$ iff $A \in D$); Column 2 gives the $S_6$-orbit size; Column 3 gives the classification (`C` = classically realizable, `N` = realizable but not classically, `X` = non-realizable); Column 4 gives a $64$-digit decimal string of $g(A) = -f(A)$ for $A = 0, \dots, 63$ certifying V-function realizability (for `C` orbits, this vector certifies V-realizability while classicality is independently certified by the exact torus test; `-` indicates no realization). Both accompanying verifiers regenerate and verify all $63$ orbits from scratch without reading this table.

```text
ffffffffffffffff   1 C 0000000000000000000000000000000000000000000000000000000000000000
ffff00000000ffff  15 C 0000000000000000000000000000000000000000000000001111111111111111
ff000000000000ff  20 C 0000000000000000000000000000000000000000000000000000000011111111
f00f0ff00ff0f00f  15 C 0000000000001111000011111111111100001111111111111111111111112222
f00f0f0000f0f00f  45 C 0000000000001111000011110000111100001111111111111111111111112222
f00f00000000f00f  45 C 0000000000001111000000000000111100001111111111111111111111112222
f00000000000000f  15 C 0000000000000000000000000000000000000000000000000000000000001111
c33c000000003cc3  60 C 0000001100111111000000110011111100000011001111110011111111111122
c330300c300c0cc3  30 C 0000001100110011001100110011111100110011001111110011111111111122
c3303000000c0cc3 120 C 0000001100110011001100110011001100110011001111110011111111111122
c330000000000cc3 180 C 0000001100110011000000110011001100110011001111110011111111111122
c3000000000000c3  60 C 0000001100000011000000110000001100111111001111110011111111111122
c000000000000003   6 C 0000000000000000000000000000000000000000000000000000000000000011
9669699669969669   1 C 0001011101111112011111121112122201111112111212221112122212222223
9669000000009669  15 C 0001011101111112000101110111111201111112111212221112122212222223
9600000000000069  20 C 0001011100010111000101110001011100010111000101110001011101111112
9442299429944229  10 C 0001010101010111011111121112121201111112111212121212122212222223
9442000000004229  60 C 0001010101010111000101010101011100010101010101110101011101111112
9440400240020229   6 C 0001010101010101010101010101011101010101010101110101011101111112
9440400000020229  30 C 0001010101010101010101010101010101010101010101110101011101111112
9440299429940229  10 C 0001010101010101011111121112121201111112111212121212122212222223
9440000000000229  60 C 0001010101010101000101010101010101010101010101110101011101111112
9429024002409429  45 C 0001010101111112010101111212121201010111121212121112121212222223
9429020000409429  90 C 0001010101111112000101110111111201111112121212221112121212222223
9429000000009429  45 C 0001010101111112000101010111111201111112121212221112121212222223
9402024002404029  60 C 0001010100010111000101110101011100010111010101110101011101111112
9402020000404029 180 C 0001010100010111000101110001011100010111010101110101011101111112
9402000000004029 180 C 0001010100010111000101010001011100010111010101110101011101111112
9400000000000029  60 C 0001010100010101000101010001010101010111010101110101011101111112
9009066006609009  15 X -
9009064002609009  60 X -
9009060000609009  90 C 0001000101111112000101110111111201111112122212221112111212222223
9009040000209009  60 C 0001000101111112000101010111111201111112122212221112111212222223
9009000000009009  15 C 0001000101111112000100010111111201111112122212221112111212222223
9006066006606009  15 C 0001000100010111000101110111011100010111011101110111011101111112
9006064002606009  90 N 0001000100010111000101110101011100010111011101110111011101111112
9006060000606009  45 C 0001000100010111000101110001011100010111011101110111011101111112
9006044002206009 180 N 0001000100010111000101010101011100010111011101110111011101111112
9006040000206009 180 N 0001000100010111000101010001011100010111011101110111011101111112
9006000000006009  45 C 0001000100010111000100010001011100010111011101110111011101111112
9004044002202009 120 C 0001000100010101000101010101010101010111011101110111011101111112
9004040000202009 180 C 0001000100010101000101010001010101010111011101110111011101111112
9004000000002009  90 C 0001000100010101000100010001010101010111011101110111011101111112
9000000000000009  15 C 0001000100010001000100010001000101110111011101110111011101111112
8116166816686881   1 C 0000000100010111000101110111111100010111011111110111111111111112
8116166006686881  10 N 0000000100010111000101110111011100010111011111110111111111111112
8116164002686881  45 N 0000000100010111000101110101011100010111011111110111111111111112
8116160000686881  60 N 0000000100010111000101110001011100010111011111110111111111111112
8116142004286881  60 N 0000000100010111000101010011011100010111011111110111111111111112
8116140000286881 180 N 0000000100010111000101010001011100010111011111110111111111111112
8116100810086881  15 N 0000000100010111000100010001111100010111011111110111111111111112
8116100000086881  90 N 0000000100010111000100010001011100010111011111110111111111111112
8116000000006881  15 C 0000000100010111000000010001011100010111011111110111111111111112
8114144002282881  15 C 0000000100010101000101010101010101010111011111110111111111111112
8114140000282881  90 N 0000000100010101000101010001010101010111011111110111111111111112
8114120000482881  72 N 0000000100010101000100110001011100010111011111110111111111111112
8114100000082881 180 N 0000000100010101000100010001010101010111011111110111111111111112
8114000000002881  60 C 0000000100010101000000010001010101010111011111110111111111111112
8110044002200881  15 C 0000000100010001000001010101010101010111011111110111111111111112
8110040000200881  60 N 0000000100010001000001010001010101010111011111110111111111111112
8110000000000881  45 C 0000000100010001000000010001000101110111011111110111111111111112
8100000000000081  10 C 0000000100000001000000010000000101111111011111110111111111111112
8000000000000001   1 C 0000000000000000000000000000000000000000000000000000000000000001
```

## References

- [1] M. Fava, N. Pagani, and F. Viviani, *A complete classification of modular compactifications of the universal Jacobian*, [arXiv:2603.05455v3](https://arxiv.org/abs/2603.05455v3) (2026), Equation (5.10), Section 8.3, Equations (8.45)–(8.49), Question 8.34, Example 8.35, pp. 66–68.
- [2] OEIS Foundation, *A380571: Number of Dynkin systems on an $n$-element set*, [oeis.org/A380571](https://oeis.org/A380571).
- [3] OEIS Foundation, *A381471: Number of non-isomorphic Dynkin systems on an $n$-element set*, [oeis.org/A381471](https://oeis.org/A381471).
- [4] N. Pagani and O. Tommasi, *Stability conditions for line bundles on nodal curves*, Int. Math. Res. Not. IMRN (2023), Theorem 6.5 and Example 6.15 ([doi:10.1093/imrn/rnac094](https://doi.org/10.1093/imrn/rnac094)).
