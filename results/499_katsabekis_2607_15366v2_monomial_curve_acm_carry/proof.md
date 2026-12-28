# Arithmetic Carry Criteria for the Projective Closures of Triangular Monomial Curves

## Abstract

For the two triangular presentations in Katsabekis's classification [1] of affine complete-intersection monomial curves in four-space, we give finite necessary and sufficient conditions for the projective closure to be arithmetically Cohen–Macaulay (ACM) over any field. The conditions depend solely on the exponents of the three triangular binomial relations. For an endpoint in the initial pair, a bounded list of integer corner inequalities suffices irrespective of the magnitudes of the exponents (Theorem 3). In the equal-critical-degree case (Case 2), two explicit scalar floor inequalities suffice in the remaining mixed interior (Corollary 4), matching [1, Theorem 3.10] off the tie $M = N$ and strictly refining it on the tie $M = N$. For either later endpoint ($D = a_3$ or $D = a_4$), the criterion reduces to at most three inequalities per residue with an explicit bounded one-index minimum (Theorem 2). The method evaluates the classical shortest-length recurrence [2, 3, 4] directly on the free/telescopic normal form [7] without computing a homogeneous ideal, enumerating minimal generators, or discarding redundant generators from the listed exponent sequence.

## 1. Scope and Notation

Let $A = (a_1, a_2, a_3, a_4)$ consist of distinct positive integers with $\gcd(A) = 1$, and put $D = \max A$. Write $R = K[s^D, s^{D-a_i} t^{a_i} : 1 \le i \le 4]$ for the homogeneous coordinate ring of the projective closure over an arbitrary field $K$, equipped with its standard grading. Note that $A$ is not required to be a minimal generating set of the numerical semigroup $S = \langle A \rangle$: every listed generator $a_i \in A$ defines a degree-$1$ algebra generator $s^{D-a_i} t^{a_i} \in R$ and therefore carries unit cost in the length function below, even if $a_i$ is redundant in $S$ (deleting a redundant nonatom changes the degree-$1$ generators of $R$ and hence the length function).

In [1, Theorem 2.3], affine complete-intersection monomial curves in $\mathbb{A}^4$ split into three cases. Case 1 (the two-pair gluing) already has a complete ACM classification in [1, Section 2]. Cases 2 and 3 have triangular relations, which we write as
$$
 B a_2 = A_0 a_1, \qquad C a_3 = X a_1 + Y a_2, \qquad
 E a_4 = F a_1 + G a_2 + T a_3.
 \tag{1}
$$
Here the three corresponding binomials generate the full affine toric ideal (not merely a subideal of equal height). In Katsabekis's notation, $(A_0, B, C, E) = (c_1, c_2, c_3, c_4)$ and $(F, G, T) = (d_1, d_2, d_3)$. Case 2 takes $X = A_0, Y = 0$; Case 3 takes $X = b_1 > 0, Y = b_2 > 0$. In the original presentation, at least two entries of the last row's right-hand vector $(F, G, T)$ are nonzero. Interchange the first two generators if necessary so that $a_1 > a_2$ (in Case 2, replace the second right-hand side by the equal critical multiple to preserve $Y = 0$). Thus $B > A_0 > 0$, $C, E > 0$, and $X > 0$.

These conventions allow $D$ to be $a_1$, $a_3$, or $a_4$; no global decreasing order on $A$ is assumed. The projective complete-intersection classification solved in [1] is strictly stronger than the ACM property characterized here.

## 2. A Finite Local Length Test

For any finite positive generating sequence $A$ as above, write $S = \langle A \rangle$ and define $L(x)$ to be the minimum number of summands from the listed sequence $A$ (each listed $a_i$ having unit cost, distinct from atomic length when $A$ is redundant) in a representation of $x \in S$, with $L(0) = 0$. In each residue class $r \bmod D$, let $w_r$ be the least element of $S$ congruent to $r \bmod D$ (the Apéry element in class $r$), and put $H_r = L(w_r)$.

**Lemma 1.** The following conditions are equivalent:
1. $R$ is Cohen–Macaulay.
2. $L(w_r + nD) = H_r + n$ for all residues $0 \le r < D$ and all integers $n \ge 0$.
3. For every $0 \le r < D$ and every listed generator $z \in A \setminus \{D\}$, with $r' = (r + z) \bmod D$,
$$
 H_{r'} + \frac{w_r + z - w_{r'}}{D} \le H_r + 1.
 \tag{2}
$$

**Proof.** A degree-$l$ monomial $s^{lD - x} t^x$ of value $x$ exists in $R$ if and only if $x \in S$ and $l \ge L(x)$ (padding excess degree with the endpoint monomial $s^D$). Because $(s^{D-a_i} t^{a_i})^D = (s^D)^{D-a_i} (t^D)^{a_i}$, the endpoint monomials $s^D, t^D$ form a homogeneous system of parameters in the two-dimensional domain $R$. Here $s^D$ is a nonzerodivisor, and modulo $(s^D)$ the surviving monomials have unique degrees $L(x)$, one for each $x \in S$. Multiplication by $t^D$ maps the basis element at value $x$ to value $x + D$ in degree $L(x) + 1$; it remains nonzero modulo $(s^D)$ if and only if $L(x + D) = L(x) + 1$, and distinct values $x$ remain distinct modulo $(s^D)$. Thus $(s^D, t^D)$ is a regular sequence—equivalently, $R$ is Cohen–Macaulay—if and only if $L(x + D) = L(x) + 1$ for all $x \in S$, which by induction from $w_r$ is condition 2.

For the equivalence of 2 and 3, define $P(w_r + nD) = H_r + n$ for $0 \le r < D$ and $n \ge 0$. Under condition 2, the triangle inequality $L(w_r + z) \le L(w_r) + 1 = H_r + 1$ yields (2), since $q = (w_r + z - w_{r'})/D$ is a nonnegative integer by minimality of $w_{r'}$. Conversely, if (2) holds, adding $n$ to both sides shows $P(x + z) \le P(x) + 1$ for all $x \in S$ and all listed generators $z \in A$ (with equality for $z = D$). Starting from $P(0) = 0$ and tracing any shortest representation of $x$ using generators in $A$ gives $P(x) \le L(x)$; concatenating a shortest representation of $w_r$ with $n$ copies of $D$ gives $L(w_r + nD) \le H_r + n = P(w_r + nD)$. Hence $L = P$, proving condition 2. $\square$

**Literature context.** The general semigroup and Gröbner characterizations of ACM projective monomial curves are classical [2, 3, 6]. In particular, Baian Liu [4, Theorem 2.5(2), Corollary 2.6(2), Theorem 3.19(2)] (and Liu–Yap [5, Theorem 3.3] in embedding dimension three) already reduces the universal shortest-length recurrence $L(x + m) = L(x) + 1$ for an atom $m$ to minimal replacements and inequalities on a fixed Kunz face. What is new here is evaluating (2) **explicitly and solely from the three triangular relation exponents in (1)**—including nonminimal generating sequences $A$ where listed nonatoms still carry unit cost in $R$—leading to the bounded-size rectangle corner test (Theorem 3), the two closed-form scalar floor walls (Corollary 4), and the bounded one-index minimization for the remaining endpoints (Theorem 2).

## 3. Three Endpoint Formulas

For signed integer vectors $v = (h, i, j, k) \in \mathbb{Z}^4$, write $W(v) = h a_1 + i a_2 + j a_3 + k a_4$. Using the classical free/telescopic bounded-digit normal form (which applies equally to nonminimal sequences; see Shor [7]), define the Euclidean normal reduction $N(v)$ (always taking nonnegative remainders):
* divide $k$ by $E$, keep its remainder in $[0, E)$, and add its quotient times $(F, G, T)$ to $(h, i, j)$;
* divide the resulting $j$ by $C$, keep its remainder in $[0, C)$, and add its quotient times $(X, Y)$ to $(h, i)$;
* divide the resulting $i$ by $B$, keep its remainder in $[0, B)$, and add its quotient times $A_0$ to $h$.

Let $d \in \{1, 3, 4\}$ be the index of $D = \max A$, and $\epsilon_d$ the $d$-th standard basis vector. For each digit triple $(i, j, k)$ in the box $0 \le i < B$, $0 \le j < C$, $0 \le k < E$, put
$$
 b(i, j, k) = -N((0, i, j, k) - \epsilon_d)_1.
$$
Collect the finite list of vectors $v = (h, i, j, k)$ satisfying $0 \le h < b(i, j, k)$ (empty intervals contribute nothing). Label each row by $r = W(v) \bmod D$ and set $w_r = W(v)$.

To evaluate $H_r = L(w_r)$ explicitly, define for integer parameters $u, m$:
$$
 l = \left\lceil \frac{u G + m Y - i}{B} \right\rceil, \qquad
 J(u, m) = h + i + j + k + u(E - F - G - T) + m(C - X - Y) + l(B - A_0).
 \tag{3}
$$
Whenever (3) is evaluated, discard a pair $(u, m)$ if $u F + m X + l A_0 > h$.

* **First endpoint $D = a_1$.** Here $h = 0$. If $F > 0$, then $H_r = i + j + k$. If $F = 0$, then
$$
 H_r = i + j + k - (G + T - E)_+ \min\left\{\left\lfloor \frac{i}{G} \right\rfloor, \left\lfloor \frac{j}{T} \right\rfloor\right\},
 \tag{4}
$$
omitting any quotient whose denominator is zero (at least one of $G, T$ is positive by support).
* **Third endpoint $D = a_3$.** Here $j = 0$. Set $m = u T / C$ in (3), let $u$ run over nonnegative multiples of $C / \gcd(C, T)$ up to $\lfloor w_r / (E a_4) \rfloor$ (if $T = 0$, $u$ steps by $1$ with $m = 0$), and take the minimum of $J(u, m)$ over all remaining feasible pairs.
* **Fourth endpoint $D = a_4$.** Here $k = 0$. Set $u = 0$, let $m = 0, \ldots, \lfloor h / X \rfloor$, and take the minimum of $J(0, m)$ over all remaining feasible pairs.

**Theorem 2.** The constructed row list contains exactly one entry in each residue class modulo $D$. For either triangular case (Case 2 or Case 3) and any endpoint $D \in \{a_1, a_3, a_4\}$, the projective closure is ACM if and only if these explicit entries $(w_r, H_r)$ satisfy (2). In particular, the cases $D = a_3$ and $D = a_4$ require only bounded one-index minimization per Apéry row, depending solely on the relation exponents.

**Proof.** Because the three binomials of (1) generate the affine toric ideal, their exponent vectors generate the entire integer relation lattice $\ker W$ (in the Laurent polynomial ring, quotienting by the three binomials yields the group algebra of the quotient lattice, and distinct elements remain linearly independent over every field). Following the telescopic normal-form argument [7], two normal vectors of equal weight must agree sequentially in their fourth digit (difference a multiple of $E$ of magnitude $< E$), then third, then second, and finally first. Any nonnegative factorization undergoes only nonnegative carries during $N(\cdot)$, so $w \in S$ if and only if $N(v)_1 \ge 0$ for any (hence every) integer lift $v$ with $W(v) = w$. Primitivity ($\gcd(A) = 1$) gives an integer lift for every $w \in \mathbb{Z}$; in particular, the $BCE$ digit triples fill all residues modulo $a_1$ bijectively, so $a_1 = BCE$, and (1) determines the remaining weights.

The Apéry elements modulo $D$ are precisely those $w \in S$ with $w - D \notin S$. Since shifting the first coordinate commutes with $N(\cdot)$, this condition is $0 \le h < b(i, j, k)$, yielding exactly one row per residue modulo $D$. Any factorization of an Apéry value uses zero copies of $D$, including its normal vector.

Every integer vector of weight $w = W(h, i, j, k)$ has the form
$$
 (h - u F - m X - l A_0,\; i - u G - m Y + l B,\; j - u T + m C,\; k + u E)
$$
for $u, m, l \in \mathbb{Z}$. For a nonnegative factorization, $k < E$ forces $u \ge 0$; then $j < C$ forces $m \ge 0$; then $i < B$ forces $l \ge 0$. Conversely, every nonnegative vector of this shape is a valid factorization. For fixed feasible $(u, m)$, the smallest admissible $l$ is the ceiling in (3), and since $B > A_0$ increasing $l$ strictly increases total length while decreasing the first coordinate (so if the minimal $l$ violates the first-coordinate bound, no larger $l$ is feasible). Summing the four coordinates gives $J(u, m)$ in (3).
* For $D = a_1$, the first coordinate and $h$ both vanish, so $m = l = 0$ and $u F = 0$; optimizing the remaining linear function of $u$ yields (4).
* For $D = a_3$, the third coordinate and $j$ both vanish, forcing $m = u T / C$ and $u$ a multiple of $C / \gcd(C, T)$, while $(k + u E) a_4 \le w_r$ bounds $u \le \lfloor w_r / (E a_4) \rfloor$.
* For $D = a_4$, the fourth coordinate and $k$ vanish, forcing $u = 0$ and $0 \le m \le \lfloor h / X \rfloor$.

In every case $(u, m) = (0, 0)$ is feasible. Applying Lemma 1 completes the proof. $\square$

## 4. A Bounded Number of Corner Tests for the First Endpoint

Let $D = a_1$. First reduce the second relation modulo the first so that $0 \le Y < B$; then reduce the third relation modulo the new second relation and then the first so that $0 \le T < C$ and $0 \le G < B$. This reversible ideal transformation preserves the toric ideal and never decreases $X$. Denote the normalized coefficients by the same letters. If the normalized $F = 0$, then the original $F$ was $0$ and no carry occurred during the final reduction (since any carry would add $X > 0$ or $A_0 > 0$ to $F$), so by the support hypothesis both $G > 0$ and $T > 0$.

Put $P = B - A_0 > 0$ and $V = C - X - Y$. If $F > 0$, the entire ACM criterion is
$$
 V \ge 0, \qquad E \ge F + G + T.
 \tag{5}
$$
If $F = 0$, put $g = G + T - E$, $Q = \max(g, 0)$, and $p(i, j) = Q \min(\lfloor i / G \rfloor, \lfloor j / T \rfloor)$ on the digit rectangle $0 \le i < B$, $0 \le j < C$. Impose the following bounded list of corner tests:
1. $V \ge 0$ and $P \ge p(B - 1, C - 1)$.
2. For each $n \in \{0, 1\}$ whose interval $\lfloor (i + Y) / B \rfloor = n$ in $[0, B)$ is nonempty, take its largest $i$ and require $V + n P \ge p(i, C - 1)$.
3. Partition the rectangle $[0, B) \times [0, C)$ into cells indexed by $m = \lfloor (j + T) / C \rfloor \in \{0, 1\}$ and $n = \lfloor (i + G + m Y) / B \rfloor \in \{0, 1, 2\}$. For each nonempty cell other than $(m, n) = (0, 0)$, take its upper-right corner $(i, j)$ and require
$$
 n P + m V \ge g + p(i, j).
 \tag{6}
$$
Explicitly, each cell is the Cartesian product of integer intervals $[\max(0, n B - G - m Y),\, \min(B - 1, (n + 1) B - 1 - G - m Y)]$ and $[\max(0, m C - T),\, \min(C - 1, (m + 1) C - 1 - T)]$.

**Theorem 3.** For $D = a_1$ in Case 2 or Case 3 (after the normalization above), condition (5) when $F > 0$, and conditions 1–3 when $F = 0$, are necessary and sufficient for the projective closure to be ACM.

**Proof.** Adding $a_2$ or $a_3$ without wrapping its digit increases the digit sum by $1$ and cannot decrease the penalty $p(i, j)$; adding $a_4$ without wrapping preserves $p(i, j)$. When $F > 0$, the penalty is identically zero: an $a_2$-carry saves $P > 0$ in (2) after accounting for the quotient in the first coordinate, an $a_3$-carry saves $V + n P$, and an $a_4$-carry saves $E - F - G - T + m V + n P$. Testing $i = 0$ at an $a_3$-carry and $(i, j) = (0, 0)$ at an $a_4$-carry forces (5), and since $P > 0$ these two inequalities suffice for all carries.

When $F = 0$, an $a_2$-carry sets $i' = 0$ and an $a_3$-carry sets $j' = 0$, resetting $p$ to $0$. Thus (2) on these carries requires $P \ge p(B - 1, j)$ and $V + n P \ge p(i, C - 1)$ (setting $i = 0$ in the latter forces $V \ge 0$). At a fourth-digit ($a_4$) carry, the lower digits update to $j' = j + T - m C$ and $i' = i + G + m Y - n B$. If $(m, n) = (0, 0)$, both quotients $\lfloor i / G \rfloor$ and $\lfloor j / T \rfloor$ increase by $1$, so $p' - p = Q \ge g$, automatically satisfying (2). Otherwise: if $m = 1$, then $j' = j + T - C \le T - 1$ regardless of $n$ and $Y$ (even when a large $Y$ leaves $i' \ge G$); if $m = 0$ and $n > 0$, then necessarily $n = 1$ and $i' = i + G - B \le G - 1$. Hence at least one of $\lfloor i'/G \rfloor$, $\lfloor j'/T \rfloor$ is zero, resetting $p' = 0$ in every cell other than $(0, 0)$, so (2) reduces verbatim to (6). Because $p(i, j)$ is coordinatewise nondecreasing, its maximum on each nonempty rectangular cell occurs at the upper-right corner. Thus 1–3 are equivalent to (2). $\square$

## 5. Two Scalar Inequalities in the Common-Critical-Degree Case

In Case 2, assume $D = a_1$, $G < B$, and $T < C$ before any last-row normalization; then $V = C - A_0 > 0$ since $a_1 > a_3$, and $P = B - A_0 > 0$. If $F > 0$, Theorem 3 immediately gives the single necessary and sufficient condition $E \ge F + G + T$ (valid even if $G = 0$ or $T = 0$). For the complementary branch $F = 0$, the support hypothesis ensures $G, T > 0$, and we obtain a two-inequality closed form:

**Corollary 4.** Assume Case 2 with $D = a_1$, $G < B$, $T < C$, and $F = 0$ (so $G, T > 0$). Put
$$
 M = \left\lfloor \frac{B - 1}{G} \right\rfloor, \qquad
 N = \left\lfloor \frac{C - 1}{T} \right\rfloor, \qquad
 Q = (G + T - E)_+.
$$
Then the projective closure is ACM if and only if
$$
 Q \min(M + 1, N) \le B - A_0, \qquad
 Q \min(M, N + 1) \le C - A_0.
 \tag{7}
$$

**Proof.** Since $G < B$ and $T < C$, we have $M, N \ge 1$. If $Q = 0$, then $g \le 0$ and $p \equiv 0$, so all tests in Theorem 3 hold automatically and both sides of (7) are $0 \le P, V$. Assume now $Q = g > 0$ (and $Y = 0$ in Case 2). Single-digit wraps for $a_2$ and $a_3$ require $Q \min(M, N) \le P$ and $Q \min(M, N) \le V$. At a fourth-digit carry with $(m, n) = (0, 1)$ (wrapping only $i$), the upper-right corner is $(B - 1, C - T - 1)$, where $p/Q = \min(M, N - 1)$, giving $Q(1 + \min(M, N - 1)) = Q \min(M + 1, N) \le P$. Symmetrically, the cell $(m, n) = (1, 0)$ has upper-right corner $(B - G - 1, C - 1)$, giving $Q \min(M, N + 1) \le V$. Both cells are nonempty and dominate the single-digit wrap bounds. Finally, the simultaneous-wrap cell $(m, n) = (1, 1)$ has corner $(B - 1, C - 1)$ and requires $Q(1 + \min(M, N)) \le P + V$; writing $s = \min(M, N) \ge 1$, the two inequalities in (7) already give $P \ge s Q$ and $V \ge s Q$, so $P + V \ge 2s Q \ge (s + 1) Q$. Hence (7) is equivalent to Theorem 3. $\square$

**Comparison with Katsabekis [1, Theorem 3.10] and explicit witnesses.** Within the regime of [1, Theorem 3.10] ($C > B$, $g > 0$), the integer $w = \min(M, N) + 1$ satisfies $w G \ge B$ iff $M \le N$. When $M \neq N$, (7) reduces identically to the sufficient condition of [1, Theorem 3.10]. On the tie $M = N = s$, however, [1, Theorem 3.10] imposes $(s + 1) Q \le B - A_0$, whereas (7) requires only $s Q \le B - A_0$ (and $s Q \le C - A_0$ automatically). Thus Corollary 4 is strictly sharper on the tie $M = N$:
* **Redundant tie witness**: $(A_0, B, C, E, F, G, T) = (1, 3, 4, 3, 0, 2, 3)$ gives $A = (36, 12, 9, 17)$ (note $36 = 3 \cdot 12$ is redundant in $S$, yet still has unit cost in $R$). Here $M = N = 1$, $Q = 2$, $(P, V) = (2, 3)$, so (7) holds ($2 \le 2, 2 \le 3$) and the curve is ACM (not projective CI by [1, Theorem 3.8]), whereas [1, Theorem 3.10] fails ($4 \le 2$).
* **Irredundant tie witness**: $A = (75, 50, 30, 44)$ has critical exponents $(A_0, B, C, E) = (2, 3, 5, 5)$ and $(F, G, T) = (0, 2, 4)$, so $M = N = Q = 1$, $(P, V) = (1, 3)$; none of the four exponents is redundant in $S$, (7) accepts ($1 \le 1, 1 \le 3$), and [1, Theorem 3.10] fails ($2 \le 1$).
* **Non-ACM witness**: $A = (63, 42, 18, 50)$ has $(A_0, B, C, E) = (2, 3, 7, 3)$ and $(F, G, T) = (0, 1, 6)$, giving $M = 2, N = 1, Q = 4, (P, V) = (1, 5)$; both walls fail (indeed $L(171) = 7$ while $L(234) = 5 \neq 8$).
* **Independence of the two walls in (7)**: $A = (24, 8, 6, 13)$ ($(A_0, B, C, E, G, T) = (1, 3, 4, 2, 1, 3)$) satisfies the first wall and fails only the second; $A = (24, 8, 6, 17)$ ($(A_0, B, C, E, G, T) = (1, 3, 4, 2, 2, 3)$) satisfies the second wall and fails only the first.
* **Symbolic recovery of [1, Proposition 3.11]**: For $n \ge 4$ with $3 \nmid n$, setting $(A_0, B, C, E, F, G, T) = (1, n, 2n - 3, 2, 0, 1, 2)$ gives $A = (2n(2n-3), 2(2n-3), 2n, 4n-3)$, $M = n - 1$, $N = n - 2$, $Q = 1$, and (7) reads $n - 2 \le n - 1$ and $n - 1 \le 2n - 4$, certifying ACM directly without using the generator count $2n$.

## 6. Independent Paired-Apéry Oracle and Computational Checks

For independent computational verification using only the numerical weights $A$ (no triangular relations), we invoke the classical **paired Apéry criterion** for projective monomial curves of Cavaliere–Niesi [6, Lemma 4.3 & Theorem 4.6], Gimenez–González-Sánchez [3, Prop. 2.6], and García-Marco–Gimenez–González-Sánchez [3, Prop. 2.1 / preprint Prop. 1.1(c,d)]: let $v_j$ be the smallest element of the complementary semigroup $\langle D, D - a_i : 1 \le i \le 4 \rangle$ in residue class $j \bmod D$. Then $R$ is Cohen–Macaulay if and only if $D H_r - w_r = v_{-r}$ for every $0 \le r < D$. Computing $(w_r, H_r)$ via lexicographic shortest-path labels $(\text{sum}, \text{edge count})$ on the residue graph $\bmod D$ and $v_{-r}$ via a separate complementary-weight shortest-path graph gives a completely relation-free oracle.

On the reproducible exhaustive parameter box ($1 \le A_0 \le 2$, $3 \le B \le 5$, $2 \le C \le 5$, $2 \le E \le 4$, $0 \le F \le 1$, $0 \le G < B$, $0 \le T < C$, with $(X, Y) = (A_0, 0)$ for Case 2 and $(X, Y) = (2, 1)$ for Case 3), retaining all distinct primitive critical-degree tuples with the required support yields:
* **Case 2**: `394` curves (`200` ACM, `194` non-ACM; `345` with $D = a_1$, `49` with $D = a_4$; `302` with redundant listed exponents);
* **Case 3**: `562` curves (`257` ACM, `305` non-ACM; `368` with $D = a_1$, `53` with $D = a_3$, `141` with $D = a_4$; `414` with redundant listed exponents).

In addition, the two independent zero-shared-code Python 3.9 checkers deposited alongside this proof verify `120` additional genuine Case 2 curves with $D = a_3$ (`71` ACM), `120` adversarial large-$Y$ Case 3 curves ($D = a_1, F = 0$, $B \le 23$, containing `3,056` double-wrap cells where $i' \ge G$ yet $j' < T$ resets the penalty to $0$, and `2,995` cells with $n = 2$), `64` unnormalized triangular presentations, all named witnesses above, and all `17` admissible curves in the [1, Proposition 3.11] family through $n \le 28$. Every Apéry row and ACM verdict agrees identically with the independent paired-Apéry oracle. These finite checks test the formulas and implementations and are not premises of the universal proofs.

## References

1. A. Katsabekis, *On complete intersection projective closures of monomial curves*, [arXiv:2607.15366v2](https://arxiv.org/abs/2607.15366v2), 2026 (Theorem 2.3, Section 2, Theorems 3.8 & 3.10, Propositions 3.9 & 3.11, Section 4).
2. J. Herzog and D. Stamate, *Cohen–Macaulay criteria for projective monomial curves via Gröbner bases*, Acta Math. Vietnam. 44 (2019), 51–64, [arXiv:1803.08961](https://arxiv.org/abs/1803.08961).
3. I. García-Marco, P. Gimenez, and M. González-Sánchez, *Projective Cohen–Macaulay monomial curves and their affine charts*, [DOI:10.1007/s11587-025-00929-1](https://doi.org/10.1007/s11587-025-00929-1) ([arXiv:2405.15634](https://arxiv.org/abs/2405.15634)); see also P. Gimenez and M. González-Sánchez, *Castelnuovo–Mumford regularity of projective monomial curves via sumsets*, [DOI:10.1007/s00009-023-02482-3](https://doi.org/10.1007/s00009-023-02482-3), Proposition 2.6.
4. B. Liu, *Extremal factorizations in numerical semigroups*, [arXiv:2308.11602](https://arxiv.org/abs/2308.11602), 2023 (Theorem 2.5(2), Corollary 2.6(2), Theorem 3.19(2)).
5. B. Liu and M. Yap, *Factorization lengths in numerical semigroups of embedding dimension three*, [arXiv:2209.12113](https://arxiv.org/abs/2209.12113), 2022 (Theorem 3.3).
6. M. P. Cavaliere and G. Niesi, *On monomial curves and Cohen–Macaulay type*, Manuscripta Math. 42 (1983), 147–159, [DOI:10.1007/BF01169580](https://doi.org/10.1007/BF01169580), Lemma 4.3 and Theorem 4.6.
7. C. Shor, *Telescopic numerical semigroups*, J. Integer Seq. 22 (2019), Article 19.6.6, [JIS](https://cs.uwaterloo.ca/journals/JIS/VOL22/Shor/shor3.html).
