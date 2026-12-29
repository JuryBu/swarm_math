# The maximal associated prime of a squared Kneser neighborhood ideal

**Abstract.** Let the generators of a monomial ideal be the closed neighborhoods of the vertices of a Kneser graph, and take its ordinary square. We prove that in the range $2k<n<3k-1$ its quotient ring has zero socle at the homogeneous maximal ideal. The obstruction is a pair of disjoint active centers: a suitable neighbor of the first center forces another active center to meet the second in exactly one ground point. Their closed neighborhoods are then disjoint, which is impossible. This settles the remaining nontrivial range in a conjecture of Hien and Vu. We give the full classification, including the edgeless graphs implicit in the unrestricted definition.

## 1. Statement

Fix integers $1\le k<n$, a field $F$, and $V=\binom{[n]}k$, where $[n]=\{1,\ldots,n\}$. Two vertices of $K(n,k)$ are adjacent precisely when they are disjoint. Write
$$
 R_A=\{A\}\cup\{B\in V:A\cap B=\varnothing\},\quad
 S=F[x_A:A\in V],\quad
 I=\bigl(m_A:A\in V\bigr),\quad m_A=\prod_{D\in R_A}x_D .
$$
Thus $R_A$ is a *set of vertices*, whereas $A$ itself is a *set of ground points*. Write $\mathfrak m=(x_A:A\in V)$.

**Theorem.** For the ordinary square $I^2$,
$$
 \mathfrak m\in\operatorname{Ass}_S(S/I^2)
 \quad\Longleftrightarrow\quad
 (k<n<2k)\quad\text{or}\quad(k\ge2\ \text{and}\ n=3k-1).
$$

On the usual range $n\ge 2k$ this is precisely the equivalence proposed in [1, Conjecture 2.14]. Proposition 2.13 of [1] treats $n\ge3k-1$. Under the full domain $k<n$ of [1, Definition 2.12], the edgeless range must also be included: there $I=\mathfrak m$. The role of isolated vertices for disconnected graphs is already discussed in [2, p. 2], and the complete edgeless correction $1\le k<n<2k$ (including the explicit $K(3,2)$ example) together with the equivalence between the connected conjecture and critical-range nonassociation was already formalized in the Formal Papers Lean repository [3, `Errata.lean` lines 350--375 and `Families.lean` lines 940--951, 992--1039], leaving the critical range $2k<n<3k-1$ open. Also, by the Kneser diameter formula $\operatorname{diam}(K(n,k))=1+\lceil(k-1)/(n-2k)\rceil$ of Valencia-Pabon and Vera [4, Theorem 1], the diameter-six obstruction [2, Theorem 1.2] excludes the subrange $k-1>5(n-2k)$ (such as $K(15,7)$) but does not reach low-diameter cases such as $K(7,3)$ of diameter $3$. The new contribution here is a uniform proof closing the entire connected critical range $2k<n<3k-1$, not the isolated-vertex correction.

## 2. Two consequences of a socle witness

The maximal ideal is associated if and only if there is a monomial $f\notin I^2$ with $x_Df\in I^2$ for every $D\in V$. Indeed, a nonzero class killed by all variables has annihilator exactly $\mathfrak m$. Conversely, a polynomial representing such a class has a monomial term outside $I^2$; since multiplication by a variable preserves distinctness of terms and membership in a monomial ideal is termwise, any such term works. Every witness is squarefree: if the exponent of $x_D$ were already at least two, multiplying by $x_D$ could not newly make any product $m_A m_B$ divide the monomial. Write $f=\prod_{D\in U}x_D$. The set $U$ is nonempty because $I^2$ contains no linear monomial.

Call a center $A$ *active* if $R_A\subseteq U$. Two facts, also implicit in [1, Theorem 1.4 and Lemma 2.6], will suffice.

1. **Any two active centers have intersecting closed neighborhoods.** Otherwise their product divides the squarefree monomial $f$.
2. **For each $T\in U$, there are active $C,D$ with $R_C\cap R_D=\{T\}$.** Take a product dividing $x_T f$. Its support lies in $U$, so both centers are active. It does not divide $f$, and $T$ is the only vertex whose exponent increased, so $T$ is its unique repeated variable.

Assume now $n\ge2k$. All closed neighborhoods have at least two elements. If $R_C\cap R_D=\{T\}$, then $C\ne D$; and $C,D$ cannot be disjoint, for otherwise both $C$ and $D$ are in the intersection of their closed neighborhoods. Thus $C,D$ are distinct and meet in the ground set. Their common closed neighbors are exactly the $k$-subsets of $[n]\setminus(C\cup D)$. There is exactly one such subset if and only if the complement has size $k$. Consequently
$$
 C\cup D=[n]\setminus T,\qquad T\cap C=T\cap D=\varnothing. \tag{1}
$$

## 3. The critical range

Suppose $2k<n<3k-1$ and take a witness. Choose any $T_0\in U$. Fact 2 provides an active center $A$. Since $A\in R_A\subseteq U$, Fact 2 and (1), applied to $A$, give an active center $B$ disjoint from $A$.

Choose a ground point $b\in B$ and a point $z\notin A\cup B$, the latter possible because $n>2k$. Put
$$
 T=(B\setminus\{b\})\cup\{z\}.
$$
Now $T\cap A=\varnothing$, hence $T\in R_A\subseteq U$. Apply Fact 2 and (1) to $T$. Its two active centers cover $[n]\setminus T$. One of them, say $C$, must contain $b$. Since $C\cap T=\varnothing$ and all other points of $B$ lie in $T$, we have **$B\cap C=\{b\}$**.

Here $k\ge3$, so $B$ and $C$ are distinct. They are not adjacent. Their union has size $2k-1$, and its complement has $n-2k+1<k$ points. No vertex is disjoint from both. It follows that $R_B\cap R_C=\varnothing$, contradicting Fact 1. This proves the required nonassociation. At $n=3k-1$ the last complement has exactly $k$ points; it yields a common neighbor rather than a contradiction.

## 4. The other parameters

* **The positive boundary.** Let $k\ge2$ and $n=3k-1$. Every pair of closed neighborhoods meets. Indeed, equal centers have a nonempty row, disjoint centers each belong to both rows, and distinct intersecting centers leave at least $k$ points outside their union. Thus $f=\prod_{T\in V}x_T\notin I^2$. Given $T$, split its $2k-1$ complementary points into a singleton and two groups of size $k-1$. Add the singleton to each group to form $C,D$. They are distinct and intersect in one point, and $R_C\cap R_D=\{T\}$; hence $m_Cm_D\mid x_T f$. This proves association.
* **Above the boundary.** If $n\ge3k$, distinct intersecting centers leave at least $k+1$ complementary points, so their closed neighborhoods cannot meet in a singleton. Neither equal nor disjoint centers have a singleton row intersection. Fact 2 therefore forbids a witness.
* **The matching.** At $n=2k$, each closed neighborhood consists of a complementary pair. Two such rows are identical or disjoint, never meeting in one vertex. Fact 2 again applies. This includes $k=1,n=2$; all other cases $k=1$ were covered above.
* **The edgeless case.** If $k<n<2k$, each $R_A=\{A\}$. Thus $I=\mathfrak m$, and $I^2:x_A=\mathfrak m$ for every $A$. In particular $K(3,2)$ already distinguishes the literal unrestricted conjecture from its nontrivial range (as already formalized in [3, `Errata.lean`]).

These cases exhaust the parameters. No step depends on the characteristic. ∎

## References

1. H. T. T. Hien and T. Vu, *Associated primes of the second power of closed neighborhood ideals of graphs*, [arXiv:2507.08777v1](https://arxiv.org/abs/2507.08777v1), Theorems 1.3–1.4, Lemmas 2.3 and 2.6, Definition 2.12, Proposition 2.13 and Conjecture 2.14. Journal version: [Journal of Algebra and Its Applications, article 2750187](https://doi.org/10.1142/S0219498827501878).
2. H. T. T. Hien and T. Vu, *Associated primes of powers of closed neighborhood ideals and diameters of graphs*, [arXiv:2604.23428v3](https://arxiv.org/abs/2604.23428v3), discussion following Theorem 1.2, p. 2.
3. Google DeepMind Formal Papers Team, *Formalization of arXiv:2507.08777*, commit `dbf4993261a477ad5c76c1189d1617b5ef27e5e4` (2026-12-05), `Errata.lean` (lines 350--375) and `Families.lean` (lines 940--951, 992--1039), [GitHub](https://github.com/google-deepmind/formal-papers-2025/commit/dbf4993261a477ad5c76c1189d1617b5ef27e5e4).
4. M. Valencia-Pabon and J.-C. Vera, *On the diameter of Kneser graphs*, Discrete Math. **305** (2005), 383--385, Theorem 1.
