# Diagonal initial ideals of products of interval maximal-minor ideals

**Abstract.** Color the factors of a product of maximal minors by intervals of allowed columns. If the left endpoints and the right endpoints are both weakly increasing in the color order, taking the diagonal initial ideal commutes with the product. The proof separates straightening inside a fixed pair of colors from exchanges between a determinant and a free variable. A minimum operation connects all factorizations with the same leading monomial, including those with repeated variables. The coefficient field is arbitrary.

## The statement

Let $X = (x_{ij})$ be an $m$ by $n$ matrix of independent variables over a field $K$, with $1 \le m \le n$, and put $R = K[X]$. For a strictly increasing list $A = (a_1, \ldots, a_m)$ of column indices, write $[A] = \det(x_{i, a_j})_{1 \le i,j \le m}$ and $d(A) = \prod_i x_{i, a_i}$. Fix any monomial order $\tau$ for which $[A]$ has leading monomial $d(A)$ for every $A$ (for instance, the row-major lexicographic order illustrated in [BGS]; no specific diagonal order is forced). The leading coefficient is then one. For an interval $E$ of columns, write $I(E) = ([A] : A \subseteq E)$ and $J(E) = (d(A) : A \subseteq E)$.

**Theorem.** Let $E_j = [k_j, l_j]$, $1 \le j \le s$, have at least $m$ columns each. Suppose
$$
k_1 \le \cdots \le k_s, \qquad l_1 \le \cdots \le l_s.
$$
Then
$$
\operatorname{in}_\tau\!\left(\prod_{j=1}^s I(E_j)\right) = \prod_{j=1}^s J(E_j).
$$
In particular, the products $\prod_j [A_j]$, one $A_j \subseteq E_j$ for each $j$, are a Gröbner basis. Intervals and minors may repeat.

This answers Question 1.2 of Banerjee, Ghosh, and Selvaraja [BGS, Question 1.2, p. 3 of `arXiv:1902.09748v3`, TeX lines 238--242] affirmatively (their Theorem 1.1 on p. 3 proves linear resolution for the monomial product on the right). In [BGS], Question 1.2 assumes $1 \le k_1 \le \cdots \le k_s < n$, $1 < l_1 \le \cdots \le l_s \le n$, $k_j < l_j$, and $l_j - k_j + 1 \ge m$; the statement above also accommodates the harmless degenerate case $m = 1, k_j = l_j$. In the fixed-interval case $E_1 = \cdots = E_s$, the equality is the powers theorem of Conca [C, Theorem 2.1]. Moving only one endpoint is covered by the northeast-rectangle product theorem of Bruns and Conca [BC, Theorem 1.3(2) and §2]. Closely related unit-interval multi-Rees and SAGBI results appear in Almousa--Lin--Liske [ALL, Lemmas 3.4, 4.1 and Theorem 3.14] and Lin--Shen [LS, Theorem 1.1, Definition 6.1, Lemma 6.2, and Theorem 6.6(b)]; note however that in [LS, Theorem 6.6(b)] every color ranges over *all* minors of the single sum ideal $U = \sum_h I(E_h)$ (whose multidegree-$(1, \ldots, 1)$ piece is $U^s$), whereas here each color $j$ is restricted to its own prescribed summand $I(E_j)$, so cancellation in the full polynomial ideal must be lifted without escaping the two moving endpoint bounds attached to each slot.

## Two local straightening identities

Call an expression $u \prod_j [A_j]$ a **term** if $u$ is an ordinary monomial and every factor belongs to its prescribed interval. Its **head** is its leading monomial $u \prod_j d(A_j)$. When comparing terms of head $M$, write $F \equiv_M G$ if their difference is a linear combination of terms with heads strictly below $M$. The labels on the factors prescribe slots, not new polynomial variables. A relation with strictly smaller heads stays such a relation after multiplication by the same monomial and the same remaining factors.

**Pair sorting.** Consider two neighboring slots with intervals $[k, l]$ and $[k', l']$, where $k \le k'$ and $l \le l'$. For their lists $A, B$ take coordinatewise minima $C = A \wedge B$ and maxima $D = A \vee B$. Both lists are strictly increasing. Moreover, $C$ fits the first slot, $D$ the second, and
$$
[A][B] \equiv_{d(A)d(B)} [C][D].
$$

To prove this, first expand $[A][B]$ as a sum of products $[P][Q]$ in the same two slots with $p_i \le q_i$ for every $i$. If $A, B$ are not yet ordered, pick a position $h$ with $a_h > b_h$. Hold fixed $a_1, \dots, a_{h-1}$ at the beginning of the first determinant and $b_{h+1}, \dots, b_m$ at the end of the second. Shuffle the $m + 1$ vectors in the list
$$
L = (X_{a_h}, \dots, X_{a_m}, X_{b_1}, \dots, X_{b_h})
$$
between the remaining $m - h + 1$ places in the first determinant and the $h$ places in the second, preserving the internal order of each chosen sublist; here $X_c$ denotes column $c$. The signed sum of the resulting products is zero. Indeed the sum, with the sign of the unshuffle as coefficient, is multilinear alternating in the $m + 1$ vectors. When two of them agree, a term putting them in one determinant vanishes and terms placing them apart cancel in pairs. This is the exterior product of alternating forms of degrees $m - h + 1$ and $h$ evaluated in rank $m$, hence vanishes: expansion on coordinate basis vectors gives a repetition in every summand. This argument is valid in every characteristic.

The identity contains the original allocation with coefficient one. Every other allocation moves some entries $\le b_h$ into the first determinant in place of equally many entries $\ge a_h$. The first group comes from the second interval and is bounded above by $b_h < a_h \le l$ and below by $k' \ge k$; the second group comes from the first interval and is bounded below by $a_h > b_h \ge k'$ and above by $l \le l'$. Thus both slots remain admissible. Remove zero determinants and reorder each remaining determinant with its sign. The sum of the entries in the first list strictly decreases in every nonoriginal summand; there is no second copy of the original labeled allocation with that sum. Iteration by this integer gives the desired ordered expansion.

Distinct ordered pairs have distinct heads: in row $i$ the two factors of the head recover $p_i$ as the smaller index and $q_i$ as the larger one, with multiplicity. After like pairs have been collected, the largest head in the expansion cannot cancel. It must therefore equal the head of $[A][B]$, with coefficient one. Its unique ordered pair is $(C, D)$. This proves the congruence. In particular the argument does not require a special tie-breaking order for nondiagonal terms.

**One free variable.** Suppose the list in one slot and a free factor $x_{r, a}$ can exchange the entry in position $r$ with $a$, keeping a strictly increasing list in that slot. If the old entry is $b$, the two terms so obtained are congruent modulo terms of smaller head. It is enough, by reversing the exchange if necessary, to take $a < b$. Write the union of the two lists as $z_1 < \cdots < z_{m+1}$, so that $z_r = a$ and $z_{r+1} = b$. For $Z_{\hat h}$ obtained by deleting $z_h$, the identity
$$
\sum_{h=1}^{m+1} (-1)^h x_{r, z_h} [Z_{\hat h}] = 0
$$
is a Laplace expansion of a determinant with row $r$ repeated. All its lists stay in the same interval. The terms $h = r, r + 1$ have opposite coefficients and the same head $M$. For $h < r$ the head of the $h$th term contains $x_{r, z_{r+1}}$ from its diagonal. Removing that variable leaves a **nondiagonal** permutation monomial of $[Z_{\widehat{r+1}}]$: the row-$r$ entry left behind is $z_h$, not $z_r$. Its product with the removed variable is strictly below $M$. For $h > r + 1$ instead remove $x_{r, z_r}$; the remaining row-$r$ entry is $z_h$, not $z_{r+1}$, in the minor $[Z_{\hat r}]$. These are all the remaining terms, proving the exchange congruence.

## The fiber of a head

Fix a monomial $M$ that occurs as a head. In each row $i$, keep the multiset $S_i$ of column indices of variables from that row in $M$, with their exponents as multiplicities. A placement consists of $s$ increasing lists in their slots, using in row $i$ a submultiset of $S_i$. The unused occurrences uniquely determine the free monomial. Thus these placements describe all terms with head $M$, up to indistinguishable equal occurrences.

Represent the lists as the columns of an $m$ by $s$ array. By neighboring pair sorting any placement is congruent to one with weakly increasing rows. Indeed a simultaneous compare-and-exchange of two neighboring columns swaps each inverted row pair and leaves the other rows unchanged. If any row is unsorted an adjacent inversion exists; the total number of row inversions strictly drops under the chosen operation. Strict increase down each column and the slot bounds are preserved.

Consider two row-sorted placements $U, V$, and set $W_{ij} = \min(U_{ij}, V_{ij})$. The rows of $W$ are weakly increasing, the columns strictly increasing, and every entry remains in its slot interval. The capacity constraint also holds, which matters when indices repeat. For a row $T$ let $F_T(z)$ count its entries at most $z$. Since sorted-row sublevel sets are initial segments,
$$
F_W(z) = \max\{F_U(z), F_V(z)\}
$$
in that row. If the available multiplicity of $z$ in $S_i$ is $e$, then each of $F_U, F_V$ increases by at most $e$ from $z - 1$ to $z$, and the same is true for their maximum. Hence $W$ is a placement of the very same head.

There is a sequence of single free-variable exchanges from $U$ to $W$. Visit cells from the top row down, and within a row from left to right. Where the current entry $b$ is above its target $a = W_{ij}$, replace it by $a$. The entries above and to the left have already reached their targets; the entries below and to the right are still the old ones. Thus the strict vertical and weak horizontal inequalities hold after replacement. The new value is within that slot's interval. All current occurrences of $a$ in the row are to the left, since the row is sorted and the present value is $b > a$. The target row uses at least one more copy of $a$ than this left prefix. Its capacity bound therefore guarantees an actual unused $x_{i, a}$ in the free factor; the released $x_{i, b}$ goes back into the free factor. The single-variable identity applies at each move. Cells already equal to their targets need no exchange. Hence $U \equiv_M W$ and, in the same way, $V \equiv_M W$. Together with pair sorting, **all terms of any one head are congruent modulo strictly smaller heads**.

## Conclusion

Every polynomial $0 \ne f \in \prod_j I(E_j)$ is a finite linear combination of terms. Among its representations choose one whose largest head $M$ is least possible, using the well-order on monomials. If $M$ were larger than the leading monomial of $f$, the coefficients of all terms with head $M$ would sum to zero, since the terms are monic. Subtract one representative of this head from each of the others and use the congruences just proved: the entire top group becomes a linear combination of strictly smaller terms. This contradicts minimality. Consequently the leading monomial of $f$ is the head of a term, hence is divisible by a product of the prescribed diagonals. The converse inclusion follows by taking the natural products themselves. This proves the theorem.

The argument permits equal endpoints and works for all diagonal orders, not all monomial orders. A strictly nested pair with both endpoints unequal need not admit the simultaneous endpoint ordering. For example, sorting the lists $(1, 6)$ and $(2, 5)$ in the slots $[1, 6]$ and $[2, 5]$ produces $(1, 5)$ and $(2, 6)$, the latter inadmissible. This is an obstruction to that sorting step beyond the theorem's hypotheses, not a counterexample to the initial-ideal equality there.

## References

[ALL] A. Almousa, K.-N. Lin, and W. Liske, *Rees algebras of closed determinantal facet ideals*, J. Pure Appl. Algebra **228** (2024), 107512.

[BC] W. Bruns and A. Conca, *Linear resolutions of powers and products*, in *Singularities and Computer Algebra*, Springer (2017), 47--69, [arXiv:1601.03987](https://arxiv.org/abs/1601.03987).

[BGS] A. Banerjee, D. Ghosh, and S. Selvaraja, *Linear resolution of products of monomial ideals related to maximal minors*, J. Ramanujan Math. Soc. **41** (2026), no. 1, 1--8, [arXiv:1902.09748v3](https://arxiv.org/abs/1902.09748v3).

[C] A. Conca, *Straightening law and powers of determinantal ideals of Hankel matrices* (and *Gröbner bases of powers of ideals of maximal minors*, J. Pure Appl. Algebra **121** (1997), 223--231).

[LS] K.-N. Lin and Y.-H. Shen, *Fiber cones and multi-Rees algebras of unit interval determinantal facet ideals*, J. Algebra **697** (2026), 632--659, [arXiv:2408.01903v2](https://arxiv.org/abs/2408.01903v2).
