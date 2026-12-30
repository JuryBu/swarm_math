# Root-wall congruences for Grassmannian spanning lines

## Abstract

For the diagonal torus action on configurations of lines of fixed span dimension, we give a finite test on fixed-point values for membership in the image of equivariant cohomology, solving the rational restriction-image problem of Chou, Matsumura and Rhoades and establishing the same criterion integrally. When two coordinate weights coalesce, each nontrivial block of words is either a pair or a Boolean cube with its two constant vertices removed. On the latter block, order-$r$ congruences are indexed by signed measures annihilating Boolean polynomials of degree less than $r$. There are no additional conditions in higher codimension.

## The criterion

Let $n\ge k\ge d\ge1$. The variety $X=X_{n,k,d}$ consists of ordered lines in $\mathbb C^k$ with $d$-dimensional span. The diagonal torus has fixed-point set $W$ consisting of words $w:[n]\to[k]$ using exactly $d$ letters. Write $R=A[t_1,\ldots,t_k]$, where $A=\mathbb Q$ or $\mathbb Z$. We use polynomial degrees, half the cohomological degrees. Chou, Matsumura and Rhoades ask for a combinatorial description of the rational restriction image in $\mathbb Q[t_1,\ldots,t_k]^W$ [1, Problem 5.4]; we resolve this problem over $\mathbb Q$ and extend the same criterion to integral coefficients $A=\mathbb Z$.

Fix two distinct colors $a,b$, taken in either one fixed order, and put $h=t_a-t_b$. Merge $a,b$ into a single placeholder in each word. Words agreeing after this operation form a block $C$. Let $P$ be the set of placeholder positions and $s=|P|$. Identify a word in $C$ with its subset $S\subseteq P$ of positions colored $a$. If $s=0$, the block is a singleton. If $s>0$, and the fixed letters outside $P$ use $d-1$ colors, the block consists of $\varnothing,P$. If they use $d-2$ colors, the block consists of all nonempty proper subsets of $P$; these exhaust the possibilities.

For $J\subseteq P$ write $u_J(S)=1_{J\subseteq S}$. Take $u_\varnothing=1$. Write $V_j(C)\subseteq\mathbb Q^C$ for the span of $u_J$ with $|J|\le j$. These spaces depend only on the finite sets just described, not on the parameters $t_i$.

**Theorem.** A tuple $f\in R^W$ is a restriction of an equivariant cohomology class with coefficients $A\in\{\mathbb Q,\mathbb Z\}$ if and only if, for every color pair, every nontrivial block $C$, and $1\le r\le s$,
$$
 h^r\ \bigm|\ \sum_{S\in C}\lambda_S f_S
 \qquad\text{for every }\lambda\in\mathbb Z^C\text{ with }
 \sum_{S\supseteq J}\lambda_S=0\quad (J\subseteq P,\ |J|<r).
 \tag{1}
$$
The sums on the right run only over vertices in $C$. It suffices to take any rational basis of the nullspace of this zero-one incidence matrix and clear its denominators. Equivalently, after putting $t_a=t_b+h$, the coefficient of $h^j$ on $C$ must belong to $V_j(C)$ over the field $\mathbb Q(t_i:i\ne a)$, for $0\le j<s$.

In particular, order one means that all the values on a block agree modulo $h$. A block consisting of the two constant vertices requires nothing more. Thus changing the image set of a word requires precisely the ordinary congruence with the word obtained by replacing all occurrences of the departing color. The paragraph immediately following [1, Problem 5.4] already records a partial family of necessary first-order congruences for uniformly recoloring a subset of positions from one color to another with the remaining positions fixed, covering these endpoint exchanges. The added content of the Theorem consists of the higher-order congruences on mixed blocks, the sufficiency of the combined root-wall system over $\mathbb Q$, and its extension to $A=\mathbb Z$. All higher conditions are internal to a single image set. On a mixed block with $s\ge2$, $V_{s-1}=\mathbb Q^C$: the only Boolean monomial of degree $s$ vanishes there. For $s=2$, only the order-one test remains.

## Proof

Let $M\subseteq R^W$ be the restriction image. We use three inputs from [1]: integral freeness and Chern-class generators of $H_T^*(X;\mathbb Z)$ (Lemmas 4.5 and 4.6), the integral quotient presentation and basis (Lemma 4.14 and Theorem 4.15), and the rational restriction formula and injectivity (Proposition 5.1); in the preprint [1], these correspond to Lemmas 4.5, 4.6, 4.13, Theorem 1.2 (restated in §4), and Proposition 5.2, respectively. Restriction is generated as an $R$-algebra by the functions $x_i(w)=t_{w(i)}$ and $e_j(w)=e_j(t_c:c\in\operatorname{im}w)$, $1\le j\le d$. By Lemma 4.6 and pullback of the tautological line and span bundles to a fixed word, this formula holds integrally without rationalizing. The integral restriction is injective as well: its kernel rationalizes to zero by Proposition 5.1 and its source is free over $\mathbb Z[\mathbf t]$ by Lemma 4.5, hence torsion-free. Consequently $M$ is a free $R$-module. Over $F=\operatorname{Frac}(R)$, ordinary one-variable interpolation in each coordinate $x_i$ gives the idempotent of each word; hence $M\otimes_R F=F^W$.

Choose an $R$-basis of $M$. In these basis coordinates a vector of $F^W$ belongs to $M$ precisely when its coefficients are in $R$. Since $R$ is a unique factorization domain, this is equivalent to membership in $M_{(p)}$ at every irreducible $p$: a reduced fraction with a nonunit denominator fails at one of its irreducible factors. If $p$ divides no weight difference, the same interpolation as over $F$ works over $R_{(p)}$. This includes ordinary integer primes when $A=\mathbb Z$. Thus only $p=t_a-t_b$ needs analysis; this argument is the reason there are no missing compatibility tests at multiple intersections of walls.

Put $O=R_{(h)}$. In one coordinate the factors
$$
 (z-t_a)(z-t_b),\qquad z-t_c\quad(c\notin\{a,b\})
$$
are pairwise comaximal over $O$: the corresponding differences between distinct groups are units. The Chinese remainder theorem therefore supplies a polynomial in $z$ equal to one on any prescribed group of nodes and zero on the others. Multiplication of these projectors evaluated at $x_i$ gives the idempotent of each merged-word block. Hence the localized algebra is the product of its separate block algebras.

On a nontrivial block, $x_i=t_b+h\,u_{\{i\}}$ for $i\in P$; all other $x_i$ are constants. On a mixed block every $e_j$ is constant. On an endpoint pair choose any position $i\in P$. The image set is the disjoint union of the fixed outside colors $D$ and the color at $i$, so $e_j=e_j(t_D)+x_i e_{j-1}(t_D)$. Thus the block algebra is generated by $h u_{\{i\}}$. The identities $u_Iu_J=u_{I\cup J}$ give its exact additive lattice
$$
 L_C=\sum_{J\subseteq P} O\, h^{|J|} u_J.
 \tag{2}
$$
In particular some mixed blocks impose higher powers, even though the endpoints of a whole-color exchange impose just the first power.

Select a rational basis $b_1,\ldots,b_{|C|}$ adapted to the filtration $V_0\subseteq\cdots\subseteq V_s=\mathbb Q^C$, taking each basis vector from the monomials that first extend the preceding space. Here $V_s$ spans all point indicators, by expanding products of a Boolean variable or its complement in every position. If $e_i$ is the degree at which $b_i$ enters, (2) equals $\bigoplus_i O\,h^{e_i} b_i$. Indeed, expand a monomial of degree $j$ in basis elements of degrees at most $j$; conversely each $b_i$ is a selected monomial. Even in the integral case $A=\mathbb Z$, every nonzero integer is a nonzero constant modulo the prime ideal $(h)$ and therefore a unit in the local ring $O=R_{(h)}$ (though not globally in $R$), so $\mathbb Q\subset O$ and all rational change-of-basis coefficients lie in $O$. A vector in this lattice pairs into $h^r O$ with every rational functional vanishing on $V_{r-1}$. Conversely the dual functional of $b_i$ annihilates $V_{e_i-1}$ for $e_i>0$, so these pairings test every required basis coefficient. Clearing scalar denominators replaces functionals by the integer vectors in (1). For a polynomial, divisibility by $h^r$ in the local ring is equivalent to divisibility in $R$. Combining all height-one tests proves (1). Expanding in $h$ gives the stated coefficient version by elementary duality.

Root-power congruences on Boolean cubes have direct antecedents in the fixed-point descriptions of Bott–Samelson varieties: Härterich [2, Propositions 5.2(b) and 5.4(a), (5.1)] exhibits the full rank-one Boolean-cube basis of root powers times inclusion indicators and the resulting signed root-power congruences, while Shchigolev [3, §5.3, Proposition 5.2, (5.9)–(5.10)] analyzes the complement of a fiber in a Bott–Samelson variety. Here the rank-of-span condition selects either the two endpoint vertices or the punctured Boolean cube, projecting those generators onto the corresponding word blocks, and the integral freeness of the spanning-line cohomology module yields global sufficiency over both $\mathbb Q$ and $\mathbb Z$.

## Two small checks

With three binary positions and both colors required, write $f_I$ for the value on the nonempty proper subset $I\subset[3]$. In addition to equality modulo $h$, the three quantities
$$
 f_{\{1\}}+f_{\{2,3\}},\quad f_{\{2\}}+f_{\{1,3\}},\quad f_{\{3\}}+f_{\{1,2\}}
$$
must be equal modulo $h^2$. They give exactly two independent second-order differences: constants and the three single-position indicators have rank four on these six points, while degree two spans all functions. In $X_{3,2,2}$, assigning $h$ to the first singleton and zero elsewhere passes every first-order test but fails the displayed second-order test. Full span does not generally imply ordinary GKM conditions suffice.

In $X_{3,3,2}$, let the same word have value $(t_1-t_2)(t_1-t_3)(t_2-t_3)$ and every other word value zero, using colors 1 and 2 in the chosen word. Every first-order wall congruence holds. On the $1,2$ wall the displayed second-order congruence fails, because the other two factors have nonzero product at $t_1=t_2$. This distinguishes the actual image from even the strongest blockwise first-order test when $d<k$.

## References

[1] R. Chou, T. Matsumura and B. Rhoades, Equivariant cohomology of Grassmannian spanning lines, *Transformation Groups* **31**(4) (2026), 3595–3634. [Journal](https://doi.org/10.1007/s00031-026-09968-w); [preprint](https://arxiv.org/abs/2410.02105v2) (correspondence in v2: Lemmas 4.5, 4.6, 4.13, Theorem 1.2 [restated in §4], Proposition 5.2, and Problem 5.5).

[2] M. Härterich, The T-equivariant cohomology of Bott–Samelson varieties, [arXiv:math/0412337](https://arxiv.org/abs/math/0412337).

[3] V. Shchigolev, Bases of T-equivariant cohomology of Bott–Samelson varieties, *J. Aust. Math. Soc.* **104**(1) (2018), 80–126. [Journal](https://doi.org/10.1017/S1446788717000064).
