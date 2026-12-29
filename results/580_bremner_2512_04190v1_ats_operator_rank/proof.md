# Edge Variables and Submaximal Rank for Ternary Operator Identities

## Abstract

Let a ternary associative product (an associative triple system of the first kind) be equipped with one linear unary operator. In degree three of the corresponding nonsymmetric operad, Murray R. Bremner (`arXiv:2512.04190v1`, 2025) posed Conjectures 4.2 and 5.3 classifying the submaximal-rank loci of the consequence matrix for identities with one and two occurrences of the unary operator, respectively. Using an edge-variable realization of the three planar five-input tree shapes and their internal edges, we resolve both conjectures in opposite directions:
1. **Conjecture 4.2 (multiplicity one) holds over every field $k$ (arbitrary characteristic)**: the generic rank is $36$, and the reduced rank-drop locus in $\mathbb{P}^3_k$ is precisely the union of the six projective lines
   $$(b=c=0),\quad (c=d=0),\quad (a+b=a+d=0),\quad (a=b=0),\quad (a=c=0),\quad (a=d=0).$$
2. **Conjecture 5.3 (multiplicity two) fails over $\mathbb{Q}$**: the rational curve $P_t = (X_0 - X_1 + t X_2 - X_3)^2$ satisfies an explicit primitive linear dependence among all $42$ rows over $\mathbb{Z}[t]$, forcing rank $\le 41$ everywhere (against generic rank $42$), yet for every $t \notin \{0, 1, -1\}$ its projective coefficient vector does not appear among the $42$ rows of Bremner's Table 4. In particular, at $t = 2$, the rational identity $(1, -2, 1, 4, -2, -4, 2, 4, -4, 1)$ has exact consequence rank $41$, witnessed by explicit signed integer minors $-9{,}437{,}184$ (size $41$) and $3{,}427{,}648{,}537{,}559{,}040$ (size $42$ at the generic point $(1, 2, \dots, 10)$).

---

## 1. The Consequence Space via Edge Variables

Fix an arbitrary field $k$. We work in Bremner's nonsymmetric operad [1, Definitions 2.1–2.5, pp. 3–5]: inputs remain in planar order, the ternary multiplication is associative (the three planar ways to multiply five ordered inputs agree), and a unary linear operator acts on edges. Associativity slides an adjacent ternary vertex across another ternary vertex, but an intervening unary operator prevents flattening. Two nonzero homogeneous identities are equivalent if and only if they are nonzero scalar multiples of each other [1, Definition 2.5].

A homogeneous degree-three identity with a single ternary vertex is specified by the coefficients of its distinct planar monomials. Place the formal symbol $X_0$ on the output edge and $X_1, X_2, X_3$ on the three ordered input edges; the exponent of each $X_i$ counts the number of occurrences of the unary operator on that edge. Thus a homogeneous commutative polynomial $P \in k[X_0, X_1, X_2, X_3]$ of degree $m$ (multiplicity $m$ of the unary operator) faithfully encodes the coefficient vector. These symbols serve purely as edge-multiplicity bookkeeping variables and impose no commutativity on the ternary product; in particular, squaring a linear form in Section 3 is a coefficient-space construction, not a product in a ternary algebra.

Following [1, Section 3, Definition 3.1], the consequences of a single-vertex identity of multiplicity $m$ are obtained by inserting one additional ternary vertex and one additional unary operator via partial compositions, in either order:
- inserting the ternary vertex first (6 ways: 3 slots on either side of the relation) and then the unary operator on one of the 5 inputs or the output (6 external edges) yields $36$ recipes;
- inserting the unary operator first (4 edges) and then the ternary vertex (6 ways) yields $24$ recipes, including insertion on the internal edge connecting the two ternary vertices.

Altogether these $60$ recipes collapse to $42$ generic rows (retaining any coinciding rows upon specialization does not affect rank). Label the six external edges of a planar five-input composition by $V = \langle x_0, x_1, x_2, x_3, x_4, x_5 \rangle$ (output $x_0$, ordered inputs $x_1, \dots, x_5$). There are three planar two-vertex tree shapes, indexed by the starting input $s \in \{1, 2, 3\}$ of the inner triple, with internal edge labeled $y_s$. The ordered four-tuples of edges incident to the outer and inner vertices of shape $s$ are
$$O_s = (x_0,\, x_1,\, \dots,\, x_{s-1},\, y_s,\, x_{s+3},\, \dots,\, x_5), \qquad I_s = (y_s,\, x_s,\, x_{s+1},\, x_{s+2}).$$
For each $s \in \{1, 2, 3\}$, the two base consequences $P(O_s)$ and $P(I_s)$ are each multiplied by the seven edge variables $x_0, \dots, x_5, y_s$, yielding precisely the $3 \times 2 \times 7 = 42$ rows of the consequence matrix.

Monomials with positive degree in $y_s$ retain an intervening unary operator on the internal edge, so they remember the shape $s$ and lie in disjoint coordinate blocks across $s = 1, 2, 3$. Monomials of $y_s$-degree zero have no operator on the internal edge and are therefore identified across all three shapes by ternary associativity. Hence the column basis consists of the degree-$(m+1)$ monomials in the union of the three polynomial rings $k[V, y_s]$ amalgamated along $k[V]$:
- for $m = 1$ (degree $2$): $\binom{6+2-1}{2} + 3 \cdot 7 = 21 + 21 = 42$ columns (matching [1, Figure 2] entry-for-entry);
- for $m = 2$ (degree $3$): $\binom{6+3-1}{3} + 3 \cdot \bigl(\binom{6+2-1}{2} + 6 + 1\bigr) = 56 + 3 \cdot 28 = 140$ columns.

---

## 2. Multiplicity One: Proof of Conjecture 4.2 over Every Field

**Theorem 1 (Affirmative Resolution of Conjecture 4.2).** *Let $k$ be any field (arbitrary characteristic) and let $P = a X_0 + b X_1 + c X_2 + d X_3$ with $[a:b:c:d] \in \mathbb{P}^3_k$. The generic rank of the $42 \times 42$ consequence matrix $M_1(P)$ is $36$. Moreover, $\operatorname{rank} M_1(P) < 36$ if and only if $[a:b:c:d]$ lies on the union of the six projective lines*
$$(b=c=0),\quad (c=d=0),\quad (a+b=a+d=0),\quad (a=b=0),\quad (a=c=0),\quad (a=d=0).$$

*Proof.* We treat the affine chart $a \ne 0$ and the boundary plane $a = 0$ separately.

**Case 1: $a \ne 0$.** Rescaling, assume $a = 1$. Write $(h_1, h_2, h_3) = (b, c, d)$, so that for each $s \in \{1, 2, 3\}$,
$$P(I_s) = y_s + \ell_s, \qquad P(O_s) = h_s y_s + u_s,$$
where $\ell_s = b x_s + c x_{s+1} + d x_{s+2} \in V$ and $u_s \in V$ are pure external linear forms. Set
$$F_s = P(O_s) - h_s P(I_s) = u_s - h_s \ell_s \in V.$$
For each fixed $s$, the seven multiples $\{x_0 P(I_s), \dots, x_5 P(I_s), y_s P(I_s)\}$ have leading $y_s$-terms $y_s x_0, \dots, y_s x_5, y_s^2$, which are linearly independent modulo the pure external quadratics $\operatorname{Sym}^2(V)$. Because the positive-$y_s$-degree blocks for $s = 1, 2, 3$ are mutually disjoint, these $3 \times 7 = 21$ rows span a $21$-dimensional complement to $\operatorname{Sym}^2(V)$.

For each $s$, subtracting $h_s$ times the $P(I_s)$-rows replaces the seven $P(O_s)$-rows by the seven multiples of $F_s$. The six external multiples $x_0 F_s, \dots, x_5 F_s$ lie in $\operatorname{Sym}^2(V)$. The seventh multiple satisfies
$$y_s F_s = F_s (y_s + \ell_s) - \ell_s F_s = F_s P(I_s) - \ell_s F_s.$$
Here $F_s P(I_s)$ is a $k$-linear combination of $\{x_i P(I_s) : 0 \le i \le 5\}$ and $\ell_s F_s$ is a $k$-linear combination of $\{x_i F_s : 0 \le i \le 5\}$, so $y_s F_s$ contributes zero additional rank. Therefore, the exact rank of $M_1(P)$ is
$$\operatorname{rank} M_1(P) = 21 + H(r), \qquad H(r) = 21 - \binom{7 - r}{2}, \qquad r = \dim_k \langle F_1, F_2, F_3 \rangle.$$
Indeed, choosing a basis of $V$ extending a basis of $\langle F_1, F_2, F_3 \rangle$, the degree-$2$ component of the ideal $(F_1, F_2, F_3) \subset k[V]$ has codimension $\binom{(6-r)+2-1}{2} = \binom{7-r}{2}$ in $\operatorname{Sym}^2(V)$, so $H(0) = 0, H(1) = 6, H(2) = 11, H(3) = 15$. Thus $\operatorname{rank} M_1(P) \le 21 + 15 = 36$, with strict inequality if and only if $r < 3$.

Explicitly, each $F_s$ has $x_0$-coefficient $1$:
$$\begin{aligned}
F_1 &= x_0 - b^2 x_1 - bc x_2 - bd x_3 + c x_4 + d x_5, \\
F_2 &= x_0 + b x_1 - bc x_2 - c^2 x_3 - cd x_4 + d x_5, \\
F_3 &= x_0 + b x_1 + c x_2 - bd x_3 - cd x_4 - d^2 x_5.
\end{aligned}$$
Since $F_1, F_2, F_3$ all share $x_0$-coefficient $1$, we have $r < 3$ if and only if the two differences $F_1 - F_2$ and $F_2 - F_3$ (which vanish on $x_0$) are linearly dependent. Writing their coordinates in $(x_1, x_2, x_3, x_4, x_5)$ gives the $2 \times 5$ matrix
$$D(b, c, d) = \begin{pmatrix}
-b(b+1) & 0 & e & c(d+1) & 0 \\
0 & -c(b+1) & -e & 0 & d(d+1)
\end{pmatrix}, \qquad e = c^2 - bd.$$
We analyze linear dependence of the two rows over an arbitrary field $k$:
- *Subcase 1a ($c \ne 0$).* If one row vanishes, then $e = 0$, so $bd = c^2 \ne 0$ (hence $b \ne 0$ and $d \ne 0$); the remaining entries in the vanishing row then force $b + 1 = 0$ and $d + 1 = 0$, i.e., $b = d = -1$. If neither row vanishes but the two rows are proportional, then every column where one row has a forced zero must also be zero in the other row: columns $1, 2, 4, 5$ vanish, so $-b(b+1) = -c(b+1) = c(d+1) = d(d+1) = 0$. Since $c \ne 0$, this forces $b + 1 = 0$ and $d + 1 = 0$, i.e., $b = d = -1$.
- *Subcase 1b ($c = 0$, $bd \ne 0$).* Then $e = -bd \ne 0$, so both rows are nonzero. Dependence again forces all entries outside column $3$ to vanish, yielding $-b(b+1) = 0$ and $d(d+1) = 0$, hence $b = d = -1$.
- *Subcase 1c ($c = 0$, $bd = 0$).* Then $e = 0$ and either $b = c = 0$ (first row is identically zero) or $c = d = 0$ (second row is identically zero).

Conversely, on $(b = c = 0)$, $(c = d = 0)$, or $(b = d = -1)$ (the affine chart of $a + b = a + d = 0$), the two rows of $D(b, c, d)$ are visibly dependent (at $b = d = -1$, both rows are supported purely in column $3$). This proves the exact affine characterization over every field $k$.

**Case 2: $a = 0$.** Let $n \in \{1, 2, 3\}$ be the number of nonzero entries in $(b, c, d)$ (the zero vector does not define an identity). Call shape $s$ *active* if $h_s \ne 0$ and *inactive* if $h_s = 0$.
- For an active shape $s$, $P(O_s) = h_s y_s + u_s$ has nonzero $y_s$-coefficient while $P(I_s) = \ell_s \in V$ is pure external. Reversing the roles of $P(O_s)$ and $P(I_s)$ from Case 1, the seven multiples of $P(O_s)$ span the $7$-dimensional positive-$y_s$ block, while $y_s P(I_s) = h_s^{-1}(P(I_s) P(O_s) - u_s P(I_s))$ is redundant, leaving only the six external multiples of $P(I_s)$ in $\operatorname{Sym}^2(V)$.
- For an inactive shape $s$, both $P(O_s)$ and $P(I_s)$ are pure external linear forms in $V$. Hence their $y_s$-multiples contribute at most $2$ to the positive-$y_s$ block, and both contribute generators to the pure external quadratic ideal in $\operatorname{Sym}^2(V)$.

Counting across the three shapes:
- If $n = 3$ ($b, c, d$ all nonzero), all three shapes are active, contributing $3 \times 7 = 21$ to the internal blocks and three pure external generators $P(I_s) = b x_s + c x_{s+1} + d x_{s+2}$ ($s = 1, 2, 3$). Their leading terms $b x_1, b x_2, b x_3$ are distinct with $b \ne 0$, so $r = 3$ and $\operatorname{rank} M_1(P) = 21 + H(3) = 36$.
- If $n = 2$ (exactly one of $b, c, d$ is zero, i.e., $[0:b:c:d]$ lies on one of the three boundary lines $a = b = 0$, $a = c = 0$, $a = d = 0$), two shapes are active and one is inactive. The internal contribution is at most $2 \times 7 + 2 = 16$, and the pure external ideal has at most $2 + 2 = 4$ linear generators, so $\operatorname{rank} M_1(P) \le 16 + H(4) = 16 + 18 = 34 < 36$.
- If $n = 1$ (two of $b, c, d$ are zero), one shape is active and two are inactive, so $\operatorname{rank} M_1(P) \le 7 + 2 \times 2 + 21 = 32 < 36$.

Finally, because $\operatorname{rank} M_1(P) \le 36$ everywhere and equals $36$ at every point outside the six lines (e.g., at $a = 0, b = c = d = 1$ in every characteristic), the generic rank is $36$ over every field $k$. $\square$

*Remark on projective geometry.* Theorem 1 determines the reduced geometric components of the rank-drop locus in $\mathbb{P}^3_k$ (without asserting scheme-theoretic multiplicities). The families displayed in Bremner's Theorem 4.1 [1] are affine representatives of this union; the final isolated point $[0:0:0:1]$ in that list is not a seventh projective component, as it is the common intersection point of **three** of the six projective lines: $(b=c=0)$, $(a=b=0)$, and $(a=c=0)$ (two lying in the boundary plane $a=0$ and one being the projective closure of the affine line $b=c=0$).

---

## 3. Multiplicity Two: Counterexample Curve Refuting Conjecture 5.3 over $\mathbb{Q}$

Order the ten degree-$2$ monomials in $(X_0, X_1, X_2, X_3)$ in Bremner's convention [1, Section 5]:
$$X_0^2,\; X_0 X_1,\; X_1^2,\; X_0 X_2,\; X_0 X_3,\; X_1 X_2,\; X_1 X_3,\; X_2^2,\; X_2 X_3,\; X_3^2.$$

**Theorem 2 (Refutation of Conjecture 5.3 over $\mathbb{Q}$).** *Over $\mathbb{Q}$, consider the one-parameter family*
$$D_t = X_0 - X_1 + t X_2 - X_3, \qquad P_t = D_t^2.$$
1. *For every $t \in \mathbb{Q}$, the $42 \times 140$ consequence matrix $M_2(P_t)$ has rank at most $41$ (whereas the generic rank of $M_2(P)$ is $42$).*
2. *For every $t \in \mathbb{Q} \setminus \{0, 1, -1\}$, the projective coefficient vector of $P_t$ does not occur in any of the $42$ rows of Bremner's Table 4 [1].*
3. *At $t = 2$, the rational point $P_2 \leftrightarrow (1, -2, 1, 4, -2, -4, 2, 4, -4, 1)$ has exact consequence rank $41$. Consequently, Conjecture 5.3 of [1] is false over $\mathbb{Q}$.*

*Proof.* Set $U_s = D_t(O_s)$ and $W_s = D_t(I_s)$ for $s \in \{1, 2, 3\}$. Direct substitution in the edge variables gives
$$\begin{aligned}
U_1 &= x_0 - y_1 + t x_4 - x_5, &\qquad W_1 &= y_1 - x_1 + t x_2 - x_3, \\
U_3 &= x_0 - x_1 + t x_2 - y_3, &\qquad W_3 &= y_3 - x_3 + t x_4 - x_5.
\end{aligned}$$
In both shape $s = 1$ and shape $s = 3$, the internal edge variable cancels identically in the sum, producing the **same** pure external linear form:
$$U_1 + W_1 = U_3 + W_3 = x_0 - x_1 + t x_2 - x_3 + t x_4 - x_5 \in V.$$
For any commutative quantities $U, W$, we have the elementary cubic identity
$$(U + W)^3 = (U + 3W) U^2 + (3U + W) W^2.$$
Applying this to $(U_1, W_1)$ and $(U_3, W_3)$ gives, in $k[V, y_1]$ and $k[V, y_3]$ respectively,
$$(U_s + W_s)^3 = (U_s + 3W_s) P_t(O_s) + (3U_s + W_s) P_t(I_s) \qquad (s = 1, 3).$$
Since $U_s + 3W_s$ and $3U_s + W_s$ are $\mathbb{Z}[t]$-linear combinations of the seven edge variables $\{x_0, \dots, x_5, y_s\}$, each right-hand side is an explicit $\mathbb{Z}[t]$-linear combination of the $14$ rows of $M_2(P_t)$ belonging to shape $s$. Subtracting the $s = 3$ expression from the $s = 1$ expression cancels the pure external cube $(U_1 + W_1)^3 = (U_3 + W_3)^3 \in \operatorname{Sym}^3(V)$ across all $56$ pure external columns, and vanishes identically in every positive-$y_s$ column as well. The resulting $42$-entry row vector over $\mathbb{Z}[t]$ is primitive and nonzero: its coefficient on the row $x_0 P_t(O_1)$ is $1$ (since $x_0$ appears with coefficient $1$ in $U_1$ and $0$ in $W_1$). Thus every $42 \times 42$ minor of $M_2(P_t)$ vanishes identically in $\mathbb{Z}[t]$, proving $\operatorname{rank} M_2(P_t) \le 41$ for all $t$.

In Bremner's monomial order, the coefficient vector of $P_t = D_t^2$ is
$$v(t) = (1,\; -2,\; 1,\; 2t,\; -2,\; -2t,\; 2,\; t^2,\; -2t,\; 1).$$
For $t \ne 0$, every coordinate of $v(t)$ is nonzero (full support). Inspecting all $42$ rows of Bremner's Table 4 [1]:
- every parametrized row has at least one prescribed zero coordinate, so it cannot represent any full-support projective vector;
- only the first two isolated rows have full support, and both satisfy $c_1 = c_8 \ne 0$ (equality of the $X_0^2$ and $X_2^2$ coefficients).

Since $v(t)$ is normalized with $c_1 = 1$ and $c_8 = t^2$, membership in Table 4 would force $t^2 = 1$, i.e., $t = \pm 1$. Hence every $t \in \mathbb{Q} \setminus \{0, 1, -1\}$ — in particular $t = 2$, yielding $v(2) = (1, -2, 1, 4, -2, -4, 2, 4, -4, 1)$ — is absent from Table 4.

Finally, to prove that $\operatorname{rank} M_2(P_2) = 41$ strictly and that the generic rank over $\mathbb{Q}$ is $42$ (independently confirming strict rank drop), we exhibit explicit signed integer minors. Index the $42$ rows lexicographically by shape $s \in \{1, 2, 3\}$, then outer before inner, then multiplier $x_0, \dots, x_5, y_s$ ($0$-based indices $0, \dots, 41$). Index the $140$ columns by sorting lexicographically the nondecreasing edge-index triples $(i_1, i_2, i_3)$ where $x_0, \dots, x_5$ have indices $0, \dots, 5$ and $y_s$ has index $5 + s$ ($0$-based column indices $0, \dots, 139$). Define the $18$-column tail
$$T = (42, 43, 44, 45, 46, 47, 50, 57, 75, 76, 77, 78, 80, 82, 100, 101, 102, 105).$$
- At $P_2$ ($t = 2$), using rows $0, \dots, 40$ and the $41$ ordered columns $(0, \dots, 15, 17, 18, 19, 20, 22, 24, 25)$ concatenated with $T$, exact Bareiss fraction-free Gaussian elimination yields the signed determinant
  $$\det = -9{,}437{,}184 = -2^{20} \cdot 3^2 \ne 0,$$
  proving $\operatorname{rank} M_2(P_2) = 41$.
- At the comparison point $(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)$, using all $42$ rows and the $42$ ordered columns $(0, \dots, 22, 24)$ concatenated with $T$, exact Bareiss elimination yields
  $$\det = 3{,}427{,}648{,}537{,}559{,}040 \ne 0,$$
  proving generic rank $42$ in characteristic zero.

(We make no claim that the rational curve $P_t$ exhausts all components omitted from Table 4.) $\square$

---

## Reference

1. M. R. Bremner, *Algebraic identities for linear operators on associative triple systems (long version)*, `arXiv:2512.04190v1` (2025).
