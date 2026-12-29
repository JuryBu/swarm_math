# Iterating the Pseudocentre in Finite Congruence Groups

## Abstract

For an odd prime $p$, consider the principal congruence subgroups $K_a$ of $\mathrm{SL}_2(\mathbb{Z}/p^b\mathbb{Z})$ consisting of matrices congruent to the identity modulo $p^a$. We compute their exact pseudocentres:
$$
P(K_a) = K_{\max\{a,\, \min\{3a,\, b - a\}\}}.
$$
In particular, at any prescribed odd prime $p$ and for every positive integer $n$, there exist finite $p$-groups whose descending pseudocentre chains have exactly $n$ strict inclusions. This gives an affirmative resolution of Question 4.11 of Brescia, Di Siena, Ingrosso, and Trombetti (`arXiv:2511.21175v2`). The two bounds arise from complementary mechanisms: normal generation from a primitive centralizing lift in the congruence filtration, and a triangularity obstruction from a single transvection conjugated across $\mathrm{SL}_2(\mathbb{Z}/p^b\mathbb{Z})$.

## 1. The Question and Background

For a group $H$ and $x \in H$, let $C_H(x)^H$ denote the normal closure of the centralizer $C_H(x)$ inside $H$. The pseudocentre introduced by Wiegold [1] is
$$
P(H) = \bigcap_{x \in H} C_H(x)^H.
$$
Set $P^0(H) = H$ and $P^{j+1}(H) = P(P^j(H))$, where at each step all centralizers and normal closures are formed inside the current subgroup $P^j(H)$. This descending iteration is distinct from the ascending upper pseudocentral series formed by taking successive quotients (for which arbitrarily long chains in finite $p$-groups are already known via wreath products [1; 2, Theorem 5.6]).

Brescia, Di Siena, Ingrosso, and Trombetti [2, Question 4.11] asked whether for every positive integer $n$ there exists a finite nilpotent group $G$ with $P^n(G) \neq P^{n-1}(G)$ (equivalently, $P^n(G) < P^{n-1}(G)$). Their computation for full unitriangular groups $\mathrm{UT}_m(F)$ over a field [2, Theorem 4.2] produces an abelian first pseudocentre $P(\mathrm{UT}_m(F)) = Z_{\lfloor m/2 \rfloor}$, so increasing the matrix size there cannot yield chains longer than $1$. We also note for historical accuracy that the public `v2` LaTeX source of [2] (`main__5_.tex`, lines 1651–1667) contains a commented-out (unpublished) wreath-product attempt aiming to identify $P(H \wr C_p)$ with $[C_p, B] \cong H^{p-1}$ inductively; however, both equalities already fail for small groups (for $H = C_4, p = 2$, the central element $(1,1)$ lies outside $[C_2, B]$ of order $4$ and $|P(C_4 \wr C_2)| = 8$; for $H = D_8, p = 2$, direct computation gives $|D_8 \wr C_2| = 128$ and $|P| = 16 \neq 8$, with chain $128 \to 16 \to 4 \to 4$), so that commented draft does not resolve Question 4.11.

Instead of increasing the matrix size or using wreath products, we keep the matrix size fixed at $2$ and vary the exponent length $b$ of the coefficient ring $\mathbb{Z}/p^b\mathbb{Z}$. Congruence filtrations in $\mathrm{SL}_2$ are classical (see Pink [3] for a general pro-$p$ structure theory); our argument takes place entirely inside finite rings.

**Theorem.** Let $p$ be an odd prime, $b \ge 2$, $R = \mathbb{Z}/p^b\mathbb{Z}$, and $1 \le a \le b$. In $\mathrm{SL}_2(R)$, define $K_i = \{x \in \mathrm{SL}_2(R) : x \equiv I \pmod{p^i}\}$ for $1 \le i \le b$, and $K_i = 1$ for $i \ge b$. Then
$$
P(K_a) = K_{f_b(a)}, \qquad f_b(a) = \max(a,\, \min(3a,\, b - a)). \tag{1}
$$

## 2. Congruence Layers and Lie Generation

Let $L = \mathfrak{sl}_2(\mathbb{F}_p)$. For $1 \le i < b$, the map $\ell_i(I + p^i A) = A \bmod p$ induces an additive isomorphism $K_i / K_{i+1} \xrightarrow{\sim} L$. Indeed, $\det(I + p^i A) = 1 + p^i \operatorname{tr}(A) + p^{2i} \det(A) = 1$ implies $\operatorname{tr}(A) \equiv 0 \pmod{p}$ (since $i < b$), multiplication modulo $p^{i+1}$ reduces to matrix addition, and any traceless $\left(\begin{smallmatrix} h & e \\ f & -h \end{smallmatrix}\right)$ lifts to
$$
\begin{pmatrix} 1 + p^i h & p^i e \\ p^i f & (1 + p^{2i} e f)(1 + p^i h)^{-1} \end{pmatrix} \in K_i
$$
with bottom-right entry congruent to $1 - p^i h \pmod{p^{i+1}}$. In particular, $|K_a| = p^{3(b - a)}$ for $1 \le a \le b$.

Using the commutator convention $[x, y] = x y x^{-1} y^{-1}$, for $x \in K_i$ and $y \in K_j$ we have $[x, y] \in K_{i+j}$, and whenever $i + j < b$,
$$
\ell_{i+j}([x, y]) = [\ell_i(x),\, \ell_j(y)],
$$
the matrix Lie bracket in $L$ (from $[x, y] - I = (xy - yx) x^{-1} y^{-1}$). Moreover, for $x = I + p^i A \in K_i$ we have $x^p \in K_{i+1}$ and $\ell_{i+1}(x^p) = \ell_i(x)$ whenever $i + 1 < b$: in the binomial expansion of $(I + p^i A)^p$, every term of degree $2 \le k \le p - 1$ has $p$-adic valuation at least $1 + k i \ge i + 2$, and the degree-$p$ term has valuation at least $p i \ge i + 2$ because $p \ge 3$ (even at the tightest boundary $p = 3, i = 1$, both $3(3A)^2$ and $(3A)^3$ vanish modulo $p^3 = 27$).

**Lifting observation.** If a subgroup $D \le K_a$ satisfies $\ell_j(D \cap K_j) = L$ at some level $a \le j < b$, then $K_j \le D$. Indeed, taking $p$-th powers inductively gives $\ell_r(D \cap K_r) = L$ for every $j \le r < b$; descending induction from $K_b = 1$ then adjusts any $g \in K_r$ by an element $d \in D \cap K_r$ with $\ell_r(d) = \ell_r(g)$, leaving $d^{-1} g \in K_{r+1} \le D$.

**Two-bracket span.** For every nonzero $X \in L = \mathfrak{sl}_2(\mathbb{F}_p)$ ($p$ odd), the three sets
$$
\{X\}, \qquad [X, L], \qquad [[X, L], L] \tag{2}
$$
jointly span $L$. In the standard basis $H, E, F$, $\operatorname{ad}(H)$ has eigenvalues $0, 2, -2$, which are pairwise distinct in $\mathbb{F}_p$ even for $p = 3$ ($0, 2, 1 \bmod 3$), so the projections onto the three eigenspaces are polynomials in $\operatorname{ad}(H)$; any nonzero ideal contains a basis vector and hence all of $L$ via $[E, F] = H, [H, E] = 2E, [H, F] = -2F$. Therefore the operator $V \mapsto V + [V, L]$ strictly increases dimension on any proper nonzero subspace $V \subsetneq L$, so starting from $V_0 = \mathbb{F}_p X$ two iterations reach all of $L$.

## 3. The Lower Bound $K_{f_b(a)} \le P(K_a)$

If $2a \ge b$, then $[K_a, K_a] \le K_{2a} = 1$, so $K_a$ is abelian and $P(K_a) = K_a = K_{f_b(a)}$. Assume henceforth that $2a < b$, and set $m = \min(3a, b - a) > a$. Since $[K_a, K_{b-a}] \le K_b = 1$, the subgroup $K_{b-a}$ is central in $K_a$ and thus lies in every centralizer $C_{K_a}(x)$; this immediately proves $K_m \le P(K_a)$ when $m = b - a$.

It remains to treat the case $m = 3a < b - a$. Fix $x \in K_a$ and let $D = C_{K_a}(x)^{K_a}$. For $x = I$ we have $D = K_a \ge K_{3a}$. Otherwise write $x = I + p^d A$ with exact depth $a \le d < b$ and $X = A \bmod p \neq 0$, where $A$ is any lift to $M_2(R)$. Since $\det(I + p^d A) = 1$ and $d < b$, we have $\operatorname{tr}(A) \equiv 0 \pmod{p}$ and $X \in L$. Set $B = I + p^a A$. Because both $x$ and $B$ are polynomials in $A$, $B$ commutes strictly with $x$ in $M_2(R)$, and
$$
\det(B) = 1 + p^a \operatorname{tr}(A) + p^{2a} \det(A) \equiv 1 \pmod{p^{a+1}}
$$
(using $p \mid \operatorname{tr}(A)$ and $2a \ge a + 1$, with no assumption that $A$ is traceless modulo higher powers of $p$). Because squaring is a bijection on the finite abelian $p$-group $1 + p^{a+1} R$ of odd order, there is a unique scalar $s \equiv 1 \pmod{p^{a+1}}$ with $s^2 = \det(B)^{-1}$. Then $y = s B$ lies in $C_{K_a}(x) \le D$ and has leading coordinate $\ell_a(y) = X$ at depth $a$ (even when $x$ itself starts far deeper than level $a$).

Since $D \triangleleft K_a$ contains $y$, for all $u, v \in K_a$ the elements
$$
y^{p^{2a}}, \qquad [y, u]^{p^a}, \qquad [[y, u], v]
$$
all lie in $D \cap K_{3a}$. Since $3a < b$, their level-$3a$ images under $\ell_{3a}$ are $X$, $[X, \ell_a(u)]$, and $[[X, \ell_a(u)], \ell_a(v)]$ respectively (any vanishing bracket simply yields $0 \in L$). As $u, v$ range over $K_a$, these images span $L$ by (2). The lifting observation yields $K_{3a} \le D$. Intersecting over all $x \in K_a$ proves $K_m \le P(K_a)$.

## 4. The Upper Bound $P(K_a) \le K_{f_b(a)}$

Continue with $2a < b$ and $m = \min(3a, b - a)$. Put $E = e_{12}$ and $u = I + p^a E \in K_a$. For any $y = \left(\begin{smallmatrix} r & s \\ t & v \end{smallmatrix}\right) \in C_{K_a}(u)$, the commutation condition $y u = u y$ reads $p^a t = 0$ and $p^a(r - v) = 0$ in $R$, i.e., $t \equiv 0$ and $v \equiv r \pmod{p^{b-a}}$. Then $1 = \det(y) \equiv r^2 \pmod{p^{b-a}}$; since $r \equiv 1 \pmod{p}$ and $p$ is odd, $r + 1$ is a unit and hence $r \equiv 1 \pmod{p^{b-a}}$. Thus every $y \in C_{K_a}(u)$ satisfies $y \equiv I + s E \pmod{p^{b-a}}$ with $s \in p^a R$.

Now take any $h = \left(\begin{smallmatrix} \alpha & \beta \\ c & \delta \end{smallmatrix}\right) \in K_a$, so $c \in p^a R$. Direct multiplication gives
$$
h E h^{-1} = \begin{pmatrix} -\alpha c & \alpha^2 \\ -c^2 & \alpha c \end{pmatrix}.
$$
Hence the bottom-left entry of $h y h^{-1}$ is $-s c^2$ plus an error in $p^{b-a} R$; since $s c^2 \in p^{3a} R$, this bottom-left entry lies in $p^m R$. Because upper-triangular matrices modulo $p^m$ form a subgroup of $\mathrm{SL}_2(\mathbb{Z}/p^m\mathbb{Z})$, the entire normal closure $C_{K_a}(u)^{K_a}$—and therefore $P(K_a)$—reduces into the upper-triangular subgroup modulo $p^m$.

Since $P(K_a)$ is characteristic in $K_a$ and $K_a \triangleleft \mathrm{SL}_2(R)$, the subgroup $P(K_a)$ is normal in $\mathrm{SL}_2(R)$. Conjugating by $\left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right) \in \mathrm{SL}_2(R)$ shows that $P(K_a)$ also reduces into the lower-triangular subgroup modulo $p^m$, hence consists of diagonal matrices $\operatorname{diag}(r, v) \pmod{p^m}$. Conjugating such a matrix by $\left(\begin{smallmatrix} 1 & 0 \\ 1 & 1 \end{smallmatrix}\right) \in \mathrm{SL}_2(R)$ produces bottom-left entry $r - v \pmod{p^m}$, which must vanish because the conjugate remains diagonal. Finally, $r^2 \equiv \det \equiv 1 \pmod{p^m}$ and $r \equiv 1 \pmod{p}$ ($p$ odd) force $r \equiv 1 \pmod{p^m}$. Therefore $P(K_a) \le K_m$, completing the proof of (1).

## 5. Arbitrarily Long Finite Descending Chains

Fix any positive integer $n \ge 1$ and any odd prime $p$. Set $b = 4 \cdot 3^{n-1}$ and $G = K_1 \le \mathrm{SL}_2(\mathbb{Z}/p^b\mathbb{Z})$. For every $0 \le j < n$, setting $a = 3^j$ gives $4a \le b$ (hence $3a \le b - a$ and $2a < b$), so (1) yields
$$
P^j(G) = K_{3^j} \quad (0 \le j \le n).
$$
Each inclusion $K_{3^{j+1}} < K_{3^j}$ ($0 \le j < n$) is strict because $[K_{3^j} : K_{3^{j+1}}] = p^{6 \cdot 3^j} > 1$. At step $n$, we have $2 \cdot 3^n = \frac{3}{2} b > b$, so $P^n(G) = K_{3^n}$ is abelian and $P^{n+1}(G) = P^n(G)$. Thus $G$ is a finite $p$-group (of order $p^{3(4 \cdot 3^{n-1} - 1)}$, hence finite nilpotent) whose descending pseudocentre chain has precisely $n$ strict inclusions.

## References

1. J. Wiegold, *Pseudonilpotent groups*, J. Austral. Math. Soc. **18** (1974), 468–469, [DOI:10.1017/S1446788700029189](https://doi.org/10.1017/S1446788700029189).
2. M. Brescia, B. G. Di Siena, E. Ingrosso, and M. Trombetti (with an appendix by A. Genevois), *The Pseudocentre of a Group*, [arXiv:2511.21175v2](https://arxiv.org/abs/2511.21175v2), Question 4.11 (cf. `main__5_.tex`, lines 1651–1667 for the commented-out wreath-product draft).
3. R. Pink, *Classification of pro-$p$ subgroups of $\mathrm{SL}_2$ over a $p$-adic ring, where $p$ is an odd prime*, Compos. Math. **88** (1993), 251–264, [Numdam](https://www.numdam.org/item/CM_1993__88_3_251_0/).
