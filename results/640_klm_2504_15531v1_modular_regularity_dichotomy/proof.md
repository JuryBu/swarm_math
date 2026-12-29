# Regularity of the modular topology of a Nakano sequence space

## Abstract

For finite real exponents at least one, the topology associated with unscaled modular convergence on a Nakano sequence space is regular exactly when the exponents are bounded. For an unbounded exponent sequence we construct a closed copy of the Cantor square with the topology of separate continuity. A countable product-dense partial matching in this square gives a concrete closed subset which cannot be separated from a specified exterior point. The argument does not identify modular balls with topological neighborhoods.

## 1. The question

Let $p=(p_n)_{n\ge1}$, where $1\le p_n<\infty$. On real sequences put
$$
 \rho(x)=\sum_{n\ge1}|x_n|^{p_n},\qquad
 X=\{x:\rho(\lambda x)<\infty\ \text{for some }\lambda>0\}.
$$
In the modular topology a set $U\subset X$ is open if for each $a\in U$ there is an $r>0$ such that $\rho(y-a)<r$ implies $y\in U$. We use this topology at scale one throughout. This is Definition 3.2 of Khamsi, Lang and Méndez [1], restricted to their sequence space. Their Question 2 asks whether it is regular. Regularity here includes the separation of a point and a closed set not containing it by disjoint open sets; the singleton axiom holds independently, since the coordinate projections are continuous. Indeed a modular difference less than $\varepsilon^{p_n}$ makes its $n$th coordinate less than $\varepsilon$ in absolute value. In particular the space is Hausdorff.

**Theorem.** The following are equivalent: the exponents are bounded; the modular topology on $X$ is metrizable; it is regular. If the exponents are unbounded, $X$ contains a closed homeomorphic copy of the Cantor square with its cross topology. In this case a countable closed set and the origin fail the disjoint-neighborhood condition.

The bounded case and the metrizability dichotomy are already known: when $p_n\le P<\infty$, $\rho(2x)\le 2^P\rho(x)$ and the modular topology coincides with the Luxemburg norm topology by [1, Theorem 3.22] (directly, for $0<\varepsilon<1$, $\rho(x)<\varepsilon^P$ implies $\rho(x/\varepsilon)<1$ and hence $\|x\|_\rho\le\varepsilon$, while $\|x\|_\rho<\varepsilon$ implies $\rho(x)<\varepsilon$ by convexity, giving normality); conversely, for unbounded exponents non-first-countability (hence nonmetrizability) is proved by Khamsi, Lang and Méndez [4, Theorem 6.9] (see also [1, Lemma 4.16] for the prototype example), though non-first-countability does not imply nonregularity. On the topological side, nonregularity of the *abstract* cross Cantor square is classical by Hart and Kunen [3, Theorem 2.7] (with closed partial matchings in [3, Proposition 1.2(4)]). We settle the remaining regularity question (Question 2, and thereby also give a Fatou counterexample to a universal affirmative answer to Question 1 of [1]) by realizing a **closed** homeomorphic copy of the cross Cantor square inside every unbounded-exponent Nakano sequence space, together with an explicit countable ambient closed-set witness.

We shall use an immediate consequence of the open-set definition: a subset $H$ is closed precisely if every sequence $h_i\in H$ with $\rho(h_i-h)\to0$ satisfies $h\in H$. Indeed, failure of a ball about an exterior point to miss $H$ for every radius gives a violating sequence by using radii $1/i$. This criterion for a *set to be closed* does not identify the closure of an arbitrary subset with the set of its one-step sequential limits.

## 2. A closed cross square

Write $K=\{0,1\}^{\mathbb N}$ with its ordinary product topology. Its basic clopen cylinders are indexed by finite words, including the empty word. On $K\times K$ let the cross topology consist of all subsets whose horizontal and vertical sections are open in $K$. This classical topology, also called the plus topology, is studied in [2,3]. The following encoding realizes it in a sequence space.

Choose $n_j$ strictly increasing with $p_{n_j}\ge j$ for $j\ge1$; this is possible since removing a finite initial segment leaves the exponents unbounded. Enumerate all ordered pairs of basic cylinders as $(A_j,B_j)$. Define
$$
 T(s,t)_{n_j}=\tfrac12(\mathbf1_{A_j}(s)+\mathbf1_{B_j}(t)),\qquad
 T(s,t)_n=0\quad(n\notin\{n_j\}).
$$
The codes belong to $X$: at scale $1/2$ the series is bounded by $\sum_{j\ge1}2^{-j}$. Taking $B_j=K$ detects every change of the first parameter and taking $A_j=K$ detects every change of the second; hence $T$ is injective.

Fix $s$. If $t_i\to t$ in $K$, every coordinate of $T(s,t_i)$ eventually agrees with the corresponding coordinate of $T(s,t)$. Since the first parameter is fixed, each nonzero difference has size $1/2$. After the first $m$ coordinates in the enumeration have stabilized, the modular difference is at most $\sum_{j>m}2^{-p_{n_j}}\le2^{-m}$. Thus the slice map is sequentially continuous, and hence continuous because its domain is metrizable. The other slice map is continuous for the same reason. It follows from the definition of the cross topology that $T$ is continuous from the cross square to $X$.

In the opposite direction there is a uniform obstruction (in fact infinite divergence of the full modular):
$$
 s'\ne s,\quad t'\ne t
 \quad\Longrightarrow\quad \rho(T(s',t')-T(s,t))=\infty\ge1.
$$
Indeed, choose a basic cylinder $B$ containing $t'$ but not $t$, and for every sufficiently long prefix of $s'$ separating $s'$ from $s$, take the basic cylinder $A$ determined by that prefix. Each of the infinitely many enumerated pairs $(A,B)$ gives a distinct coordinate $n_j$ with coordinate difference $|1-0|=1$ (sharp per coordinate), contributing $1^{p_{n_j}}=1$ irrespective of the exponent size; hence the full modular difference is infinite (in particular at least $1$). It is essential to enumerate *pairs* rather than merely encode the two parameters in separate coordinate blocks.

Let $H$ be cross-closed and let $T(s_i,t_i)\in T(H)$ converge modularly to some $z\in X$. Compact metrizability of the ordinary product gives a subsequence on which $(s_i,t_i)$ converges in that product to some $(s,t)$. Each coordinate of $T$ is continuous for the ordinary product, so coordinatewise uniqueness gives $z=T(s,t)$, including the zero coordinates off the chosen subsequence. By the obstruction, on this subsequence eventually $s_i=s$ or $t_i=t$. One equality occurs infinitely often. Passing to that subsequence and using the closed section of $H$ on that line yields $(s,t)\in H$. The closedness criterion shows $T(H)$ is closed in the *whole* space $X$. Taking $H=K\times K$ gives a closed image; taking arbitrary $H$ proves continuity of the inverse on the image. This proves the closed embedding assertion.

## 3. Failure of regularity

For completeness we give a point–closed-set witness, implementing the dense partial matching obstruction familiar from cross-topology theory [2,3]. Choose $d_j=(s_j,t_j)\in A_j\times B_j$ with all first coordinates different and all second coordinates different, neither coordinate ever the zero binary sequence. This can be entirely explicit: write each cylinder by its defining finite word; extend each first word by zeros, append a one in a position larger than its word length and every previous final-one position in the first coordinate, then append zeros forever. Do the same for each second word in its own sequence of positions. At each step take the least allowed position. For an explicit enumeration, sort word pairs by sum of lengths, then first length, then lexicographically. Thus $D=\{d_j:j\ge1\}$ meets every basic rectangle; each section of $D$ is empty or a singleton. It is cross-closed, and $F_0=T(D)$ is closed in $X$. The point $x_*=T(0^\infty,0^\infty)$ is not in $F_0$.

Suppose $U$ is open in $X$ and $x_*\in U$; let $C=\overline U$ in $X$. The vertical section at $0^\infty$ of $T^{-1}U$ contains a clopen cylinder $W$ about $0^\infty$. For each $t\in W$ the horizontal section through $t$ contains a basic cylinder $P_m=[0^m]$ about $0^\infty$. Hence $W$ is covered by the countably many sets
$$
 E_m=\{t\in W: T(P_m\times\{t\})\subset C\}.
$$
Each $E_m$ is closed in $W$, being the intersection over $s\in P_m$ of the inverse images of $C$ under the continuous maps $t\mapsto T(s,t)$ restricted to $W$. By the Baire theorem for the nonempty compact metrizable space $W$, some $E_m$ contains a nonempty relatively open subset. Since $W$ is open in $K$, this subset contains a nonempty basic cylinder $Q$. Consequently $T(P_m\times Q)\subset C$. The product density of $D$ gives a point of $F_0$ in $C$. Every open neighborhood of $x_*$ therefore has closure meeting $F_0$. Any open set containing $F_0$ must intersect that neighborhood. Translations preserve the defining differences of the modular topology, so $F=F_0-x_*$ is the promised closed set that cannot be separated from $0$.

For the particular choice $p_n=n+1$ one may simply use $n_j=j$. In general the same argument only requires a subsequence with summable half-powers. This is available for every unbounded finite exponent sequence, even when most exponents equal one. Finally the familiar vectors $e_{n_j}/2$ have modular tending to zero while their doubles have modular one. This explains failure of doubling but is not the argument for nonregularity: the latter requires the simultaneous closed-set and all-neighborhood assertions above.

## Priority scope note

Public bibliographic and open-problem registry checks conducted on 2026-12-29 UTC (arXiv, OpenAlex, Crossref, DataCite, zbMATH Open, Zenodo, theses.fr, MathDB, World Research State, Palomar, HexagonMath, clopen.solutions, Left to Solve, and GitHub public records) did not locate a prior closed embedding of the cross Cantor square into unbounded Nakano modular sequence spaces or a prior resolution of Question 2 of [1]. As noted above, the bounded-case Luxemburg equivalence ([1, Theorem 3.22]), unbounded non-first-countability ([4, Theorem 6.9]), and abstract nonregularity of the cross Cantor square ([3, Theorem 2.7]) are credited to their respective authors. Indexing coverage is finite and no claim of absolute priority against unindexed texts is made.

## References

[1] M. A. Khamsi, J. Lang and O. Méndez, *Modular topologies on vector spaces*, arXiv:2504.15531v1 (2025), Definitions 2.2, 2.5 and 3.2, Proposition 3.1, Theorem 3.22, and Question 2.

[2] M. Henriksen and R. G. Woods, *Separate versus joint continuity: A tale of four topologies*, Topology and its Applications, doi:10.1016/S0166-8641(98)00076-5.

[3] J. E. Hart and K. Kunen, *On the regularity of the topology of separate continuity*, Topology and its Applications, doi:10.1016/S0166-8641(01)00174-2, in particular Definition 1.1 and Proposition 1.2.

[4] M. A. Khamsi, J. Lang and O. Méndez, *Modular topologies on vector spaces: Structure and Normability*, [arXiv:2608.26428v1](https://arxiv.org/abs/2608.26428v1) (2026), especially Section 6 and Theorem 6.9.
