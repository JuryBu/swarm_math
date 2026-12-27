# Trace-Positive Ternary Quartics and the Degree of a Binary Obstruction

**Abstract.** We give an affirmative answer to the **self-adjoint** (equivalently, cyclically self-adjoint) reading of the homogeneous ternary quartic question in item 3 of the Open Questions of D. Keren, `arXiv:2610.12490v1`. Positivity of the trace on real symmetric matrices of size four already suffices for cyclic equivalence to a sum of hermitian squares of homogeneous quadratics; the proof uses the second-compound map on symmetric ternary forms, an extreme-ray argument, and the binary quartic theorem of Burgdorf and Klep, and matrix size four cannot be replaced by three. Under the literal reading of item 3 without self-adjointness, the answer is instead negative: for $w = X_1^2 X_2 X_3$, the skew-adjoint homogeneous quartic $w - w^*$ has identically zero trace on all real symmetric triples yet has a nonzero cyclic class (the oriented cyclic classes of `0012` and `0021` are distinct), and therefore cannot belong to $\Theta$ (whereas any cyclically self-adjoint $f \sim_{\rm cyc} f^*$ reduces via $(f + f^*)/2$ to Theorem 1). For item 1 of Keren's list, combining Collins–Dykema–Torres-Ayala [5, Proposition 3.8] with Heinävaara [6, Theorem 1.0.4] (or the positive planar measure of Heinävaara [7, Theorem 1.4]) already restricts the minimum degree to $d_{\min} \in \{6, 8\}$, and [7, Theorem 1.4] already yields all-size trace positivity across every even-degree Weyl section. Our new contributions on the binary problem are: (i) an independent, strictly positive definite $16 \times 16$ integer tracial Hankel separator certifying $S_{8,4} \notin \Theta$ with $L(S_{8,4}) = -6$, and (ii) an explicit cyclic sum-of-squares proof via a $5 \times 5$ positive definite rational Gram matrix $G/340$ showing that the entire seven-dimensional Weyl-symmetrized section of the binary sextic cone lies in $\Theta_3$ (realizing concretely the degree-$6$ SOS direction noted in [6, Section 3.3]). The unrestricted binary sextic question—and hence the determination of whether $d_{\min} = 6$ or $d_{\min} = 8$—remains open.

## Priority, Scope & Attribution Note

- **Primary target**: D. Keren, *Homogeneous symmetric trace-positive sextics with vanishing abelianization are sums of Hermitian squares and commutators*, `arXiv:2610.12490v1`, Open Questions, items 1 and 3 (item 2 concerns a multivariable analogue restricted to vanishing abelianization, distinct from Theorem 1).
- **Self-adjointness boundary (item 3)**: While Keren's Sections 1.3–1.4 explicitly assume self-adjointness for the binary sextic problem, item 3 in Section 8 is stated over the homogeneous degree-$4$ slice without repeating $f = f^*$. Theorem 1 completely resolves the self-adjoint / cyclically self-adjoint problem; the skew-adjoint polynomial $X_1^2 X_2 X_3 - X_3 X_2 X_1^2$ (see also Klep–Schweighofer [8, Remark 2.2]) settles the literal non-self-adjoint reading negatively.
- **Exact separation of prior art vs. new contributions (item 1)**:
  - *Prior art*: Collins–Dykema–Torres-Ayala [5, Proposition 3.8] proved $S_{8,4} \notin \Theta$; Heinävaara [6, Theorem 1.0.4] (via the fourth derivative $h^{(4)}(x) = 1680 x^4 \ge 0$) and Heinävaara [7, Theorem 1.4, Eq. (3)] (via positive tracial joint spectral measures) each independently imply all-size trace positivity of $S_{8,4}$ on arbitrary real symmetric (and Hermitian) pairs, so $d_{\min} \le 8$ already follows from prior literature. Likewise, [7, Theorem 1.4, Eq. (3)] implies all-size trace positivity of $D(p)$ for every nonnegative binary even form $p$, and [6, Section 3.3] notes after Theorem 3.3.1 that a Fourier-moment SOS route for degree $6$ should be feasible by more involved calculations, without exhibiting an explicit general-root identity or rational Gram matrix. Odd-degree cyclic zero detection via undirected labeled cycles has direct precedent in Klep–Schweighofer [8, Theorem 2.1 and Remark 2.2].
  - *New contributions here*: (1) Theorem 1—complete equivalence of all-size trace positivity, size-$4$ real symmetric trace positivity, and membership in $\Theta_2$ for self-adjoint homogeneous ternary quartics, together with sharpness of size $4$ over size $3$; (2) Proposition 2—a self-contained, strictly positive definite $16 \times 16$ integer Hankel separating functional $L$ on all length-$4$ words with $L(S_{8,4}) = -6$; (3) Proposition 3—an explicit cyclic sum-of-squares certificate ($5 \times 5$ positive definite rational Gram matrix $G/340$) proving $D(p) \in \Theta_3$ for the entire seven-dimensional Weyl-symmetrized binary sextic cone.

## 1. Conventions and the homogeneous cone

Write $F_m = \mathbb{R}\langle X_1, \ldots, X_m \rangle$, with the involution fixing the generators and reversing words. We use cyclic equivalence modulo the **linear span** of commutators, not the commutator ideal. Denote by $V_{m,2d}$ the self-adjoint homogeneous part of degree $2d$ in this quotient. Its dual consists of word functionals invariant under any rotation and reversal; this description uses the canonical projection $p \mapsto (p + p^*)/2$ onto the symmetric quotient. In particular, bracelets, not oriented necklaces, index a basis of $V_{m,2d}$. A polynomial is trace-positive if it has nonnegative trace on real symmetric matrix tuples of every finite size; normalizing trace by the dimension does not affect signs.

**Non-self-adjoint remark (literal item 3).** Over the full oriented cyclic quotient (without imposing $f = f^*$ or $f \sim_{\rm cyc} f^*$), every element of $\Theta$ is fixed under the involution. By contrast, taking $w = X_1^2 X_2 X_3$ (encoded as `0012`), its reversal $w^* = X_3 X_2 X_1^2$ has canonical oriented necklace `0021`, which is distinct from `0012`. Since $\operatorname{Tr}(w(A)) = \operatorname{Tr}(w(A)^T) = \operatorname{Tr}(w^*(A))$ on every real symmetric triple $A = (A_1, A_2, A_3)$, the skew-adjoint homogeneous ternary quartic $w - w^*$ has identically zero trace on all real symmetric triples of all sizes, yet has nonzero oriented cyclic class and therefore does not lie in $\Theta$ (cf. [8, Remark 2.2]). If one instead only assumes cyclic self-adjointness $f \sim_{\rm cyc} f^*$, replacing $f$ by $(f + f^*)/2$ does not alter its cyclic class or trace evaluations and reduces immediately to the self-adjoint space $V_{3,4}$ treated in Theorem 1.

Let $v_d$ be the column of all $m^d$ words of length $d$. The cone
$$
C_{m,2d} = \{[v_d^* G v_d] : G \succeq 0\}
$$
is exactly membership in Keren's $\Theta_d$, or $\Theta = \bigcup_j \Theta_j$, on the indicated homogeneous component. Here are details occasionally important when constructing a homogeneous separator. If a representation by squares has greatest summand degree $k > d$, the top homogeneous terms have sum of squares cyclically zero. Evaluation and trace show each top term vanishes on every symmetric tuple. No nonzero homogeneous free polynomial $q$ has this property: on the space with orthonormal basis the words of length at most $k$, take $A_i$ to be truncated left creation of letter $i$ plus its transpose. The length-$k$ part of $q(A) e_\emptyset$ records every coefficient. Thus higher degrees can be discarded, and taking the degree-$2d$ component gives homogeneous factors of degree $d$.

The same finite tuple at level $d$ gives a faithful tracial functional on homogeneous squares: $H_0 = (\operatorname{Tr} u(A)^* v(A))_{u,v} \succ 0$. For any convergent sequence in the Gram image, its pairings with this functional bound $\operatorname{Tr}(H_0 G)$, hence bound $\operatorname{Tr} G$ for positive Gram lifts $G$. A convergent subsequence of lifts proves that $C_{m,2d}$ is closed. Its dual is exactly the space of rotation- and reversal-invariant $L$ such that $H_L = (L(u^* v))_{u,v} \succeq 0$. No general assertion of a matrix representation for such $L$ is being made.

## 2. A second-compound description in degree four

For $m = 3$, write $X_a = \sum a_i X_i$ for $a \in E = \mathbb{R}^3$. In the nine-dimensional quadratic word space introduce
$$
U_{ij} = (X_i X_j + X_j X_i)/2, \qquad C_{ij} = (X_i X_j - X_j X_i)/2.
$$
Use the six entries $i \le j$ for $U$, and the oriented pairs $23, 31, 12$ for $C$. For $B(p,q) = L(p^* q)$, the mixed block vanishes: reversal changes the sign of the skew factor and rotation interchanges the factors. Denote the two diagonal blocks by $S, W$, respectively. A direct calculation gives
$$
B(C_{ab}, C_{ab}) = B(U_{aa}, U_{bb}) - B(U_{ab}, U_{ab}). \tag{1}
$$
Indeed both sides are half the difference between $L(X_a^2 X_b^2)$ and $L((X_a X_b)^2)$.

For a symmetric $3 \times 3$ matrix $s$, let $\widehat{s} = (s_{ij})_{i \le j}$ (ordinary entries, no off-diagonal weights). Define $\mathcal{C}(\widehat{s}\,\widehat{s}^T) = \bigwedge^2 s$, extended linearly; explicitly
$$
\mathcal{C}(S)_{ij,kl} = S_{ik,jl} - S_{il,jk}, \tag{2}
$$
where unordered pairs label entries of $S$. All bivectors in dimension three are simple. Applying (1) and polarizing quadratic forms on $\Lambda^2 E$ proves $W = \mathcal{C}(S)$. In particular (2) is equivariant under pullback by an invertible change of the three variables. With the oriented pair order above, $\bigwedge^2 s$ is its cofactor matrix.

Burnside's count gives $(81 + 3 + 9 + 3 + 2\cdot 27 + 2\cdot 9)/8 = 21$ bracelets; the cyclic count alone gives $24$. Abelianization surjects onto a space of dimension $\binom{6}{2} = 15$, so the kernel has dimension six. If $S = 0$, (1) implies $W = 0$; every word of length four is $u^* v$ for quadratic words, so $L = 0$. Thus $L \mapsto S$ is a linear isomorphism onto all of $\operatorname{Sym}_6$, since both dimensions are $21$. The dual cone is exactly
$$
D = \{S \succeq 0 : W = \mathcal{C}(S) \succeq 0\}. \tag{3}
$$

As an illustration, the six symmetric products of two of the $C_{ij}$, using $C^* C$ signs, span the kernel of abelianization. Their independence can be checked at size two: write $X_i = u_i P + v_i Q$, where $P, Q$ are real symmetric anticommuting involutions of size two. Then $C_{ij} = (u_i v_j - u_j v_i) PQ$. The vector of minors covers $\mathbb{R}^3$, since every bivector is simple. Hence the trace form on these products determines the whole coefficient matrix. A kernel element is trace-positive iff this $3 \times 3$ matrix is positive semidefinite, and at most three commutator squares suffice. The full result below is not inferred from this restricted observation.

## 3. Trace-positive ternary quartics

**Theorem 1.** For a self-adjoint (or cyclically self-adjoint) homogeneous ternary quartic $f$, the following are equivalent: (i) $f \in C_{3,4}$; (ii) $f$ is trace-positive; (iii) its trace is nonnegative on every real symmetric triple of size four.

Only (iii) implies (i) needs proof. Nonnegativity at size four implies size two by adjoining zero blocks; an invertible linear variable change preserves the testing hypothesis. Use the compact base $\operatorname{Tr} S = 1$ of (3). A linear functional is nonnegative on this base if it is nonnegative on the extreme points. Write $r = \operatorname{rank} S$, $t = \operatorname{rank} W$. The support faces of the two positive cones have linear hulls of combined dimension $r(r+1)/2 + t(t+1)/2$. The six conditions $W = \mathcal{C}(S)$ and one trace normalization impose at most seven linear conditions. A nonzero direction in their joint homogeneous kernel within those two face hulls allows perturbation in both signs: each original block is strictly positive on its support. Thus at an extreme point
$$
r(r+1)/2 + t(t+1)/2 \le 7. \tag{4}
$$

**Lemma 1 (at most one skew direction).** If $t \le 1$, the corresponding $L$ is nonnegative on every $f$ as in (iii).

*Proof.* When $W$ has rank one it is a positive multiple of $\omega \otimes \omega$ for an alternating two-form $\omega$ on $E$. Choose $0 \ne z$ in the kernel of this odd-dimensional alternating form and extend $z$ to a basis with variable names $X, Y, Z$, $Z = X_z$. For rank zero any $z \ne 0$ works. The vectors $[Z, X]$ and $[Z, Y]$ have zero squared norm in $H_L$, hence pair to zero with every quadratic word. In a four-letter word any adjacent interchange of $Z$ with $X$ or $Y$ therefore leaves its value under $L$ unchanged: the difference is $a[Z, X_i]b$, and cyclic rotation gives $[Z, X_i]ba$, with $|ba| = 2$. This proves the precise degree-four assertion that $L$ descends through the ideal generated by these commutators in that degree. It does not turn truncated data into an operator model.

Work now in $\mathbb{R}\langle X, Y \rangle[Z]$ with $Z$ central, and define $h_k(w) = w Z^{k - |w|}$ on binary words of length at most $k$, extending linearly. On the homogeneous part of degree $k$ it inverts specialization $Z = 1$; it also respects the involution and $h_k(a) h_l(b) = h_{k+l}(ab)$ for the corresponding degree bounds. Write $F = f(X, Y, 1)$. This binary polynomial is nonnegative in trace on all pairs of size two by testing $f(A, B, I_2)$ (embedded in size four by adjoining zero blocks). Burgdorf–Klep, Theorem 3.1 [2], gives $F \sim_{\rm cyc} \sum g_i^* g_i$, $\deg g_i \le 2$. One can take the commutator remainder term by term in degrees $\le 4$: cyclic equivalence means equality of sums of coefficients on oriented rotation classes, and every rotation difference is $[u, v]$ with $|uv| \le 4$. Consequently $h_4$ takes such a difference to $[u, v] Z^{4 - |uv|} = [u, v Z^{4 - |uv|}]$. The pullback of $L$ on degree four annihilates these, and
$$
L(f) = \sum_i L(h_2(g_i)^* h_2(g_i)) \ge 0
$$
because each $h_2(g_i)$ has a homogeneous quadratic representative in the original free algebra. This proves the lemma without either setting a matrix $Z$ equal to a scalar in general or purporting to lift a cyclic equivalence unchanged to the free algebra. $\square$

**Lemma 2 (rank-one symmetric block).** If $r = 1$, $L$ is an actual normalized matrix trace evaluation of size four.

*Proof.* Write $S = \widehat{s}\,\widehat{s}^T$. The three pairwise products of eigenvalues of the real symmetric $s$ are the eigenvalues of $\bigwedge^2 s$, hence are nonnegative. Up to replacing $s$ by $-s$, $s \succeq 0$; this includes ranks one and two. Factor $s_{ij} = v_i \cdot v_j$ with $v_i \in \mathbb{R}^3$. With $P = \left(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\right)$, $Q = \operatorname{diag}(1, -1)$, put
$$
\gamma_1 = P \otimes I_2, \qquad \gamma_2 = Q \otimes P, \qquad \gamma_3 = Q \otimes Q.
$$
They are real symmetric and satisfy the real Clifford relations $\gamma_\alpha \gamma_\beta + \gamma_\beta \gamma_\alpha = 2 \delta_{\alpha\beta} I_4$. At $A_i = \sum_\alpha (v_i)_\alpha \gamma_\alpha$, $U_{ij}(A) = s_{ij} I_4$. Therefore normalized trace gives exactly the prescribed $S$, hence $L$ by injectivity. $\square$

**Lemma 3 (the rank-two pencil).** A point with $r = t = 2$ is not extreme.

*Proof.* Write $S = \widehat{a}\,\widehat{a}^T + \widehat{b}\,\widehat{b}^T$ with symmetric forms $a, b$ linearly independent. Denote $z_{ij} = (a_{ij}, b_{ij}) \in \mathbb{R}^2$. An orthogonal change in this coefficient plane leaves $S$ unchanged. The one-dimensional nullspace of $W$ is generated by a simple bivector; choose variable coordinates with generator $e_1 \wedge e_2$. For the restrictions $P_0, Q_0$ of $a, b$ to this plane,
$$
\det P_0 + \det Q_0 = W_{12,12} = 0.
$$
The pencil determinant $d(\lambda, \mu) = \det(\lambda P_0 + \mu Q_0)$ is a quadratic form with trace zero. If it vanishes identically, every nonzero member has rank one and all members have a common radical: two nonzero rank-one forms with distinct kernels have the shape $c u u^T, e v v^T$ with independent $u, v$, and the mixed determinant is $c e (\det[u, v])^2 \ne 0$. This also handles a pencil of dimension zero or one. Arrange $e_2$ in its radical. Then $z_{12} = z_{22} = 0$ and $0 \le W_{23,23} = -\|z_{23}\|^2$, forcing $z_{23} = 0$. Both forms descend to a two-dimensional quotient; their second compounds together have rank at most one, contrary to $t = 2$.

Otherwise the trace-zero quadratic has a positive value on the unit circle. Rotate the coefficient frame to make this combination the first form. It has positive determinant on the plane, hence can be made positive definite by changing its sign. By congruence on the plane make it the identity and diagonalize the second form by an orthogonal change in that plane. If its two entries are $p, q$, then $1 + pq = 0$. Thus $z_{12} = 0$, and the nonzero vectors $z_{11} = (1, p)$, $z_{22} = (1, q)$ are perpendicular. An orthogonal change of coefficient frame and independent positive scalings of the two variable vectors give $z_{11} = (1, 0)$, $z_{22} = (0, 1)$. Since $e_1 \wedge e_2$ is in the radical of $W$, (2) gives $z_{11} \cdot z_{23} = z_{22} \cdot z_{13} = 0$. Thus $z_{13}$ is a multiple of $z_{11}$ and $z_{23}$ a multiple of $z_{22}$. Subtract the corresponding multiples of $e_1, e_2$ from $e_3$; this kills both entries without affecting the first plane. We now have
$$
a = \operatorname{diag}(1, 0, A), \qquad b = \operatorname{diag}(0, 1, B).
$$
The diagonal entries $W_{13,13}, W_{23,23}$ are $A, B$, so $A, B \ge 0$. Each of the two rank-one summands of $S$ is separately feasible in (3), and they are not proportional. This conclusion is invariant under undoing congruence. Normalizing the summands gives a nontrivial convex decomposition on the original compact base. $\square$

By (4), every other nonzero extreme ray has $r = 1$ or $t \le 1$. Lemmas 1–3 and separation from the closed Gram cone finish the proof of Theorem 1. In particular an actual Gram matrix for any qualifying polynomial exists in the nine-word quadratic basis; the proof is a membership theorem, not a formula for each of its entries. One may recover a Gram by linear coefficient-matching on oriented cyclic classes with one $9 \times 9$ positive semidefinite constraint.

**Sharpness of the size test.** Consider the ray of Lemma 2 with $s = I_3$. It is extreme because its symmetric block has rank one. The conical hull of size-three trace evaluations is closed: on $\operatorname{Tr} S = 1$, their parameter tuples are bounded since $\sum_i \operatorname{tr}(A_i^4) \le 1$, and form a closed set; its convex hull is compact. Homogeneity lets every nonzero evaluation be normalized by common scaling of the matrices. Were the ray in this hull, extremality would give a size-three evaluation on that ray. The Gram relations would imply $U_{ij}(A) = \delta_{ij} D$ for a nonzero positive matrix $D = A_1^2 = A_2^2 = A_3^2$. Each $A_i$ commutes with $D$. On a positive eigenspace of $D$ we would have three pairwise anticommuting real symmetric involutions after rescaling. Two such involutions already force even dimension by interchange of the positive and negative eigenspaces of the first. In dimension two, diagonalize the first: the remaining two must be off-diagonal symmetric involutions, which are equal up to sign and cannot anticommute. There is no such positive eigenspace in dimension at most three. Strict separation now shows that nonnegativity at size three alone does not suffice. This statement uses separation of two **evaluation cones**; it does not assert that a polynomial tested only at size three is globally trace-positive.

## 4. A binary octic with an explicit strict integer certificate

Write $S_{8,4}(X, Y)$ for the sum of the $70$ eight-letter words with four copies of each letter. There are no squares substituted into the letters. It is self-adjoint and its abelianization is $70 x^4 y^4$, a square over the reals (or the sum of the squares of $6$, $5$, and $3$ times the monomial over the rationals).

**Proposition 2.** $S_{8,4}$ is trace-positive in every size but is not in $\Theta$.

Both halves of Proposition 2 already follow from established theorems: nonmembership is Collins–Dykema–Torres-Ayala [5, Proposition 3.8], while all-size trace positivity on arbitrary pairs of Hermitian (in particular real symmetric) matrices $A, B$ follows already from the fourth-derivative theorem of Heinävaara [6, Theorem 1.0.4]—taking $h(x) = x^8$, we have $h^{(4)}(x) = 1680 x^4 \ge 0$, whence $\left.\partial_t^4 \operatorname{Tr}((A + tB)^8)\right|_{t=0} = 4! \operatorname{Tr} S_{8,4}(A, B) \ge 0$—and independently from the positive planar measure theorem of Heinävaara [7, Theorem 1.4, Eq. (3)], which gives
$$
\operatorname{Tr}(sA + tB)^8 = 72 \int_{\mathbb{R}^2} (su + tv)^8 \, d\mu_{A,B}(u, v)
$$
(using $\int_0^1 (1 - r) r^7 \, dr = 1/72$ and Hölder's inequality for finiteness of mixed moments, so taking the $s^4 t^4$ coefficient yields $72 \binom{8}{4} \int u^4 v^4 \, d\mu_{A,B} \ge 0$ with **no sign restriction** on $A, B$, unlike the PSD-input BMV theorem). Thus the upper bound $d_{\min} \le 8$ already follows from existing literature. Our contribution in this section is a different, direct, strictly positive definite $16 \times 16$ integer tracial Hankel certificate for $S_{8,4} \notin \Theta$.

Encode $X = 0, Y = 1$; $b(w)$ is the lexicographically least rotation of $w$ or its reversal. Define $L(w)$ on length eight as follows. For odd weight (number of ones) use zero; for weight zero or eight use $100^4$. At weight four use this table:

| $b(w)$ | `00001111` | `00010111` | `00011011` | `00100111` | `00101011` | `00101101` | `00110011` | `01010101` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $L$ | $19$ | $-7$ | $-12$ | $-12$ | $2$ | $10$ | $12$ | $-7$ |
| multiplicity | $8$ | $16$ | $8$ | $8$ | $16$ | $8$ | $4$ | $2$ |

At weight two take $100 F_j$ where $j$ is the number of zeros between the two ones along either circular arc, $F = (2, 0, 1, 0, 1, 0, 2)$. Since $F_j = F_{6-j}$ this is well-defined. At weight six complement the bits and apply the weight-two rule. The table immediately gives $L(S_{8,4}) = -6$.

For independent hand verification of strict definiteness, order the length-four words in two blocks:
$$
0000,\ 0011,\ 0101,\ 0110,\ 1001,\ 1010,\ 1100,\ 1111; \qquad
0001,\ 0010,\ 0100,\ 1000,\ 0111,\ 1011,\ 1101,\ 1110.
$$
The mixed block of $H_{u,v} = L(u^* v)$ is zero. The leading principal determinants of its two diagonal blocks (even-weight $8 \times 8$ block and odd-weight $8 \times 8$ block separately) in order are, respectively,
$$
\begin{split}
&(100000000,\ 1899960000,\ 14099600000,\ 51181240000,\\
&\qquad 148341200000,\ 584154160000,\ 1762145120000,\ 176109034144728994848),\\
&(200,\ 20000,\ 1000000,\ 100000000,\ 18846000000,\\
&\qquad 1757128970000,\ 54088150145900,\ 3138737236243521).
\end{split}
$$
(For the full $16 \times 16$ block-diagonal matrix $H$, its last eight leading principal minors are these eight odd-block minors each multiplied by the full even-block determinant $176109034144728994848$.) These are integer computations from the displayed word rule; all are strictly positive. Sylvester's criterion and Section 1 therefore separate $S_{8,4}$ from **all** homogeneous Gram representations, not merely those restricted to words of content $(2, 2)$.

## 5. An explicit SOS certificate for the entire Weyl section in degree six

There are $14$ oriented binary necklaces of length six; reversal identifies one pair, leaving $13$ bracelets. Abelianization has image dimension seven, with the six-dimensional kernel treated by Keren [1]. Define the linear Weyl section $D(x^{6-j} y^j) = S_{6,j}(X, Y) / \binom{6}{j}$, so that abelianization after $D$ is the identity. Full symmetrization of symmetric tensors shows that $D$ commutes with real linear changes of the two variables.

Note that polarizing [7, Theorem 1.4, Eq. (3)] already yields $\operatorname{Tr} D(p)(A, B) = 42 \int_{\mathbb{R}^2} p(u, v)\, d\mu_{A,B}(u, v)$ (and similarly $m(m+1)$ for general even degree $m$), so all-size trace positivity of $D(p)$ for every nonnegative binary sextic $p$ is already a corollary of [7]. Moreover, Heinävaara [6, Section 3.3] remarks after Theorem 3.3.1 that a degree-$6$ SOS calculation analogous to his quartic Fourier-moment proof should be possible via more involved algebra, without producing a general-root identity or explicit Gram certificate. Proposition 3 below establishes the cyclic sum-of-squares membership $D(p) \in C_{2,6} = \Theta_3$ for the entire seven-dimensional Weyl section via an explicit $5 \times 5$ positive definite rational Gram matrix.

**Proposition 3.** For any real binary sextic form $p$, $D(p) \in C_{2,6}$ if and only if $p \ge 0$ on $\mathbb{R}^2$. On this seven-dimensional section, membership in $C_{2,6}$ is therefore equivalent to all-size trace positivity.

*Proof.* Scalar evaluation proves necessity. Slice the closed cone of nonnegative sextics by unit integral on the unit circle. This base is compact since the integral of the absolute value is a norm on forms and equals the integral for nonnegative ones. The extreme rays are contained among the squares of products of three real linear forms. Indeed remove from any nonzero nonnegative form the squared real linear factors with their full multiplicities (each real projective root has even multiplicity). If the residual form has positive degree it is strictly positive on the circle; perturb it in both signs by a small independent form of the same degree, then multiply back the removed square. This excludes extremality. Distinct triples of real projective roots are $\mathrm{PGL}_2(\mathbb{R})$-equivalent, and repeated roots are limits of distinct ones. Thus, using closedness from Section 1, it suffices to prove the assertion for $p = x^2 y^2 (x - y)^2$.

Use bits as before. In the ordered column
$$
d = (001 - 010,\ 010 - 100,\ 011 - 101,\ 101 - 110,\ 010 - 101)^T
$$
(where differences mean differences of words), one has $D(p) \sim_{\rm cyc} d^* G d / 340$, with
$$
G = \begin{pmatrix}
68 & -15 & -51 & 30 & 117 \\
-15 & 68 & 30 & -51 & -117 \\
-51 & 30 & 68 & -15 & -117 \\
30 & -51 & -15 & 68 & 117 \\
117 & -117 & -117 & 117 & 340
\end{pmatrix}.
$$
For an explicit coefficient check, multiplying by $30$, the coefficient **per word** in $30 D(p)$ is $2$ at weights two and four, $-3$ at weight three, and zero elsewhere. Summing these target coefficients on each oriented necklace gives, in lexicographic order,
$$
(0, 0, 12, 12, -18, 6, -18, -18, 12, -6, 12, 6, 0, 0).
$$
Expansion of $30 d^* G d / 340$, rotating each concatenation of a reversed row word and column word, gives the same list. The leading principal minors of $G/340$ are
$$
1/5, \quad 4399/115600, \quad 1573/578000, \quad 3034/52200625, \quad 9287/8874106250.
$$
They are strictly positive. This gives the required sum of squares and proves the proposition. $\square$

The two vector spaces $\ker(\mathrm{ab})$ and $D(\mathbb{R}[x, y]_6)$ sum directly to the full symmetric cyclic space. Their positivity cones, however, have **not** been shown to add to the full trace-positive cone: subtracting a positive Weyl lift from a trace-positive polynomial may destroy positivity. Neither Proposition 3 nor Keren's kernel theorem gives the missing implication. The binary degree-at-most-four result [2], together with Proposition 2 and parity exclusion—an odd homogeneous trace-positive self-adjoint class has identically zero trace, and by Klep–Schweighofer [8, Theorem 2.1 and Remark 2.2] every self-adjoint all-size trace identity is cyclically zero—leaves $d_{\min} \in \{6, 8\}$ under the general-degree self-adjoint definition of [1, Section 1.4] (where even degree is a consequence rather than part of the literal definition). For completeness, we recall the undirected-cycle test of [8, Theorem 2.1]: a nonzero symmetric cyclic class of odd degree $n \ge 3$ is detected by labeling the edges of an $n$-cycle with independent scalar indeterminates allocated to the symmetric matrix of the corresponding letter; in the trace, the coefficient of the product of all edge indeterminates counts both orientations and all starting vertices (with strictly positive multiplicity even for periodic or self-reverse words, and without cancellation between the two orientations by self-adjointness). Degree one is immediate. We do not choose between six and eight.

## Verification

The accompanying standalone Python 3.9 script `verify_keren_ternary_quartic_tracial_sos.py` (standard library only, exact integer and rational arithmetic, zero floating-point operations) independently verifies:
- the non-self-adjoint counterexample `0012` vs `0021` (`rot(w) != rot(w^*)` while `br(w) == br(w^*)`);
- the $16 \times 16$ integer Hankel matrix of Proposition 2, its parity block structure, all $8 + 8$ block minors and full $16 \times 16$ leading minors, and $L(S_{8,4}) = -6$;
- the $5 \times 5$ rational Gram matrix $G/340$ of Proposition 3, all $14$ oriented binary sextic necklace coefficients, and all $5$ positive leading minors;
- all $21$ ternary quartic bracelet basis functionals for the second-compound identity (2), face-rank inequality (4), central-$Z$ quotient identities, and real $4 \times 4$ Clifford anticommutation relations.

Run commands:
```sh
python -B -S verify_keren_ternary_quartic_tracial_sos.py
python -B -S -O verify_keren_ternary_quartic_tracial_sos.py
python -B -S verify_keren_ternary_quartic_tracial_sos.py --mutate
```

## References

1. D. Keren, *Homogeneous symmetric trace-positive sextics with vanishing abelianization are sums of Hermitian squares and commutators*, [arXiv:2610.12490v1](https://arxiv.org/abs/2610.12490v1), Section 1.4 and Open Questions, items 1–3. Item 2 concerns a multivariable analogue on the vanishing-abelianization sector, not the full ternary question.
2. S. Burgdorf and I. Klep, *Trace-positive polynomials and the quartic tracial moment problem*, C. R. Math. 348 (2010), 721–726, [DOI](https://doi.org/10.1016/j.crma.2010.06.005), Theorem 3.1.
3. S. Burgdorf, *Trace-positive polynomials, sums of Hermitian squares and the tracial moment problem*, doctoral thesis (Konstanz/Rennes, 2011), Section 3.3 (specifically the paragraph immediately following Theorem 3.10 for the open homogeneous ternary quartic problem; Remark 3.14 addresses sharpness of the four-squares bound for inhomogeneous binary quartics); S. Burgdorf and I. Klep, *The truncated tracial moment problem*, J. Operator Theory 68 (2012), 141–163, [arXiv:1001.3679](https://arxiv.org/abs/1001.3679).
4. R. Quarez, *Trace-positive non-commutative polynomials*, Proc. Amer. Math. Soc. 143 (2015), 3357–3370, [DOI](https://doi.org/10.1090/S0002-9939-2015-12450-1). The known inhomogeneous examples are not counterexamples to Theorem 1.
5. B. Collins, K. Dykema, and F. Torres-Ayala, *Sum-of-squares results for polynomials related to the Bessis–Moussa–Villani conjecture*, J. Stat. Phys. 139 (2010), 779–799, [arXiv:0905.0420](https://arxiv.org/abs/0905.0420), Proposition 3.8.
6. O. Heinävaara, *Tracial joint convexity*, [arXiv:2207.12812](https://arxiv.org/abs/2207.12812), Theorem 1.0.4 and Section 3.3 (following Theorem 3.3.1).
7. O. Heinävaara, *Tracial joint spectral measures*, [arXiv:2310.03227](https://arxiv.org/abs/2310.03227), Theorem 1.4 and equation (3).
8. I. Klep and M. Schweighofer, *Connes' embedding conjecture and sums of Hermitian squares*, Adv. Math. 217 (2008), 1816–1837, [arXiv:math/0607615](https://arxiv.org/abs/math/0607615), Theorem 2.1 and Remark 2.2.
