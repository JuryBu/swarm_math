# Local separator degrees of cycle binomial edge ideals and two-component cuts

**Abstract.** Let $T$ be a cut set of a cycle on $n\ge4$ vertices. We prove over every field that its local Vasconcelos number is $n-2$ for $|T|=0,2$, and attains the upper bound $n-|T|+c_1(C_n-T)$ (where $c_1$ counts singleton surviving components) for every $|T|\ge3$. This answers Question 5.10 of Kumar, Pomeroy and Tran in full generality. More generally, for any finite simple graph and any cut set in which each deleted vertex meets exactly two surviving components, the local number is a sum of independently computable component costs: each cost is the larger of a connected-domination minimum with prescribed neighborhoods and the degree in a **simple** graph of mergers. For arbitrary cuts we give a fixed-support criterion using intersections of rank-one diagonal ideals, together with a closed combinatorial formula for a single multiway cut vertex and a sharp residual-budget formula for disjoint higher-arity obligations.

## 1. The separator and its support

Let $G=(V,E)$ be any finite simple graph, $K$ any field, $R=K[x_v,y_v:v\in V]$, and $[a,b]=x_a y_b-x_b y_a$. Write $J_G=([a,b]:ab\in E)$. For $U\subseteq V$ put
$$
P_U=(x_u,y_u:u\in U)+([a,b]:a,b\text{ belong to the same component of }G-U).
$$
A *cut set* is a set $T$ such that each $t\in T$ has neighbors in two or more distinct components of $G-T$; the empty set is included. For such $T$ write
$$
v_T=\min\{\deg f:f\text{ homogeneous},\ J_G:f=P_T\}.
$$
The global number is $\min_T v_T$. For a prime binomial edge ideal this definition gives zero, witnessed by 1.

We record a graded proof of the cut-prime decomposition of Herzog, Hibi, Hreinsdóttir, Kahle and Rauh [1]; it also explains why formal coordinates, rather than evaluations at field elements, suffice. Give the two variables of column $v$ degree $e_v$. For each component $D_i$ of $G-U$, introduce a direction $u_i=(s_i,h_i)$ and send the column at $v\in D_i$ to $z_v u_i$, where all parameters are indeterminates; send deleted columns to zero. The kernel is $P_U$. Indeed, for fixed surviving column degree, monomials with the same total number of $x$'s in each $D_i$ map to the same monomial, and different totals have distinct images. Within each component, swapping $x_a y_b$ and $y_a x_b$ identifies precisely those monomials with the same totals. Thus each $P_U$ is prime.

More precisely, at column degree $\alpha$ let $A=\{v:\alpha_v>0\}$. Modulo $J_G$, a basis in that degree is indexed by the possible totals of $x$'s in each component of the **induced** graph $G[A]$. To see that the edge swaps suffice, give $v$ a row of $\alpha_v$ slots, each occupied by an $x$ or a $y$. Join slots within a row and all slots in adjacent rows. Within a connected component the edge transpositions generate all permutations (move a transposition along a path); swaps within a row do not change a monomial, while between adjacent rows they are either trivial or a monomial multiple of an edge relation. Conversely, all such relations preserve the totals. It follows that the map to $R/P_{V\setminus A}$ is injective on this degree of $R/J_G$. Hence $J_G=\bigcap_U P_U$. If a deleted vertex meets at most one surviving component, restoring it gives a strictly smaller prime. If $T$ is a cut set and $P_U\subseteq P_T$, the linear generators imply $U\subseteq T$. Restoring any $t\in T\setminus U$ would place in $P_U$ the bracket of neighbors from distinct components of $G-T$, contrary to inclusion. Thus the cut primes are precisely the minimal primes.

A separator at $T$ lies outside $P_T$ and in every other minimal prime: taking colons in the decomposition proves both directions by incomparability (or by multiplying witnesses for the distinct primes). Equivalently, $f\notin P_T$ and $P_T f\subseteq J_G$. All these ideals are column graded, so a least-degree homogeneous separator has a column-homogeneous summand that is still a separator. Its support $A$ misses $T$; otherwise it vanishes at $P_T$. Its image under the parameter map at $T$ is
$$
 z^\alpha F(u_1,\ldots,u_c),\qquad d_i=\deg_{u_i}F=\sum_{v\in D_i}\alpha_v,\qquad F\ne0.
$$
Every polynomial of direction multidegree $d=(d_i)$ can occur for these column degrees: distribute the $x$-exponent for each component among its columns of capacities $\alpha_v$, monomial by monomial. For any $U$ we will use the elementary implication
$$
 f\notin P_U\quad\Longrightarrow\quad P_T\subseteq P_U \tag{1}
$$
for separators; it follows directly from $P_T f\subseteq J_G\subseteq P_U$.

## 2. Which directions must merge?

Denote $B_t=\{i:N_G(t)\cap D_i\ne\varnothing\}$, for $t\in T$. For an index set $B$ let $I_B$ be the ideal of all brackets $s_i h_j-h_i s_j$ for $i,j\in B$ in the direction polynomial ring; take $I_B=(0)$ for $|B|\le1$. This is the kernel of sending the directions with indices in $B$ to independent scalar multiples of one formal vector, leaving the other directions free. The monomial swap argument above proves the kernel assertion, also with the other variables as coefficients. On a multihomogeneous polynomial the scalar multiples are inessential: their product factors out, so testing formally equal directions has the same effect.

**Merge lemma (all graphs).** For every separator as above,
$$
 F\in\bigcap_{t\in T} I_{B_t}.
$$
In particular let $L$ be the simple graph on the components with an edge $ij$ for each *distinct* two-element set $B_t=\{i,j\}$. Then
$$
 \prod_{ij\in E(L)}(s_i h_j-h_i s_j)\mid F,\qquad d_i\ge\deg_L(i).\tag{2}
$$

*Proof.* The prime $P_{T\setminus\{t\}}$ does not contain $x_t$ and does contain $x_t f$; hence it contains $f$, whether or not this smaller deletion is a cut set. Restoring $t$ joins exactly its incident components. On the support of $f$, its parameterization is the stated formal identification. For a pair, the kernel is a principal prime; determinants for different unordered pairs are nonassociate, hence their product divides $F$ in the polynomial UFD. This gives (2) by homogeneity. For $r=|B|\ge2$ the ideal $I_B$ has codimension $r-1$: on $s_{i_0}\ne0$ its quotient eliminates exactly the other $r-1$ second coordinates, and this chart is dense by primality. For $r\ge3$ it need not impose any particular pair factor. ∎

The following support refinement is useful even when the merger has higher arity. Call $A_i=A\cap D_i$ *admissible in $D_i$* when it is a nonempty connected dominating set of $G[D_i]$, or when it is empty and $D_i$ is a clique (including a singleton). Define the **visible** arms
$$
 B_t(A)=\{i: N_G(t)\cap A_i\ne\varnothing\}.
$$

**Fixed-support criterion.** Fix a column degree $\alpha$ with support exactly $A\subseteq V\setminus T$. A separator of that degree exists if and only if all $A_i$ are admissible and the degree-$d$ component of $\bigcap_{t\in T} I_{B_t(A)}$ is nonzero. The empty intersection is the entire direction ring.

*Proof (necessity).* For any $W$ with $A\subseteq W\subseteq V\setminus T$, the partition of $A$ by $G[W]$ refines the one by $G-T$. Identifying its finer directions recovers the nonzero image at $T$, so $f\notin P_{V\setminus W}$. By (1), $P_T\subseteq P_{V\setminus W}$. Taking $W=A$ forces all vertices of any nonempty $A_i$ into one component of $G[A]$: otherwise the bracket of vertices in two pieces violates inclusion. For $v\in D_i\setminus A_i$ with $A_i\ne\varnothing$, use $W=A\cup\{v\}$; the bracket of $v$ and a supported vertex forces $v$ to have a neighbor in $A_i$. If $A_i=\varnothing$, use $W=A\cup\{v,w\}$ for any distinct $v,w\in D_i$: containment forces them adjacent. This proves admissibility. Now take $W=A\cup\{t\}$ and $U=V\setminus W$. Since $x_t\notin P_U$, $f\in P_U$. The connectedness just proved shows that on $A$ this identifies precisely the visible arms of $t$. Only the induced graph on $A\cup\{t\}$ is used here; unsupported ports contribute no directions. Hence $F\in I_{B_t(A)}$, including the impossibility of zero or one visible arm.

*Proof (sufficiency).* Lift a nonzero polynomial $F$ of the indicated degrees as in Section 1. Test this lift $f$ at any competing minimal $P_U$. A cut meeting $A$ kills every monomial. Otherwise $G-U$ leaves each nonempty $A_i$ connected. If some $t\in T\setminus U$ survives, all its visible arms have one common direction, so the image of $F$ vanishes; further identifications preserve vanishing. If $T\subseteq U$, the surviving vertices of each $D_i$ are connected whenever nonempty: a retained connected dominating set or an induced subgraph of a clique has this property. Thus $P_T\subseteq P_U$; minimality forces $U=T$. At $T$ the image is nonzero by construction. ∎

This is an exact reduction even for overlapping multiway mergers. It makes no assertion that an intersection of higher-codimension ideals is generated by products of selected brackets, or that its multigraded Hilbert function is independent of the field.

## 3. A closed formula for pair cuts

**Theorem B.** Suppose $|B_t|=2$ for all $t\in T$. Edges inside $T$, vertex degrees, component sizes and the number of parallel mergers are unrestricted. For each $D_i$ let $m_i$ be the minimum size of an admissible $A_i\subseteq D_i$ meeting each of the nonempty sets
$$
 N_G(t)\cap D_i,\quad t\in T.
$$
Then, with $L$ as in (2),
$$
 \boxed{v_T=\sum_{i=1}^c \max\{m_i,\deg_L(i)\}.} \tag{3}
$$
In particular $m_i=0$ is possible only at a clique with no incident port. Formula (3) is a finite componentwise graph optimization; it requires neither the other cut sets nor polynomial-ideal computations.

*Proof.* Each $t$ must have two visible arms, so every separator support meets all the displayed sets. Hence $d_i\ge m_i$; (2) supplies the other lower bound. Independently minimize each support, and set $d_i=\max\{m_i,\deg_L(i)\}$. If $m_i=0$ then $d_i=0$; otherwise assign positive column degrees on $A_i$ summing to $d_i$. The product in (2), multiplied by $\prod_i s_i^{d_i-\deg_L(i)}$, is nonzero, is of the required degrees, and vanishes at all visible mergers. The fixed-support criterion gives equality. Concretely, distribute the bracket incidences and the remaining linear factors over the chosen columns so every support vertex occurs. A single bracket serves every deleted vertex realizing its edge. ∎

For arbitrary $T$, the same argument always gives the lower bound from (3) if $m_i$ is defined using **only** the ports of the binary mergers (admissibility is unchanged). A sharper lower bound minimizes $\sum_i\max\{|A_i|,\deg_{L(A)}(i)\}$ over admissible supports with $|B_t(A)|\ge2$, using the pairs that are binary **on that support**. Neither bound counts all pairs inside a larger visible merger.

**A single multiway cut.** If $T=\{t\}$, let $a_i$ be the least admissible size in $D_i$; for $i\in B_t$ let $b_i$ be the least admissible size meeting $N_G(t)$. Then
$$
 v_{\{t\}}=\sum_i a_i+
 \min_{i,j\in B_t,\ i\ne j}\big[(b_i-a_i)+(b_j-a_j)\big].\tag{4}
$$
Indeed, two visible arms are necessary, giving this lower bound by support alone. Conversely choose a minimizing pair and supports, use one bracket across those arms and one linear factor at every remaining support column. There is a nonzero image at the target, and the one visible merger kills the bracket. In particular no extra charge is due merely to a third arm. The argument applies to disconnected graphs as well. For block graphs the single-cut case $T=\{t\}$ is already exact by Das, Kumar and Kushwaha [9, Theorem 3.8] (since the pairwise disjointness hypothesis on deleted neighborhoods holds vacuously when $|T|=1$); their Lemma 3.1(2) also supplies a general two-nonadjacent-neighbor support obstruction. Formula (4) permits arbitrary graphs, arbitrary surviving components (such as the non-block double-square with a leaf in Section 5), and arbitrary ports.

**Factoring out binary obligations.** There is a further exact extension for mixed arities. Fix an admissible support $A$ with at least two visible arms at each deletion. Write $L=L(A)$, $q_i=\deg_L(i)$ and $h_i^*=\max(|A_i|,q_i)$. From the visible sets of size at least three discard those containing an edge of $L$, discard duplicates, and retain just the inclusion-minimal remaining sets; call the resulting family $\mathcal H$. If its members are pairwise disjoint as sets of components, the minimum separator degree **on this support** is
$$
 \sum_i h_i^*+
 \sum_{B\in\mathcal H}\max\bigl(0,2-\#\{i\in B:h_i^*>q_i\}\bigr).\tag{5}
$$
Minimizing (5) is therefore exact for any cut at which this disjointness holds for every feasible support. The statement includes the case $\mathcal H=\varnothing$ even if some original mergers are genuinely multiway.

Indeed write $g$ for the product of distinct binary determinants. An ideal $I_B$ contains $g$ exactly when it contains a factor, by primality; and a pair factor belongs to $I_B$ exactly when both indices lie in $B$, by formal specialization. Accordingly, the element colon takes only two values: $(I_B:g)=R_{\mathrm{dir}}$ when $g\in I_B$ (i.e., $B$ contains an edge of $L$), and $(I_B:g)=I_B$ when $g\notin I_B$ (by primality of $I_B$). Supersets impose no additional conditions since $B\subseteq B'$ implies $I_B\subseteq I_{B'}$. Consequently the intersection in the fixed-support criterion is precisely $g\cdot\bigcap_{B\in\mathcal H}I_B$, an ordinary intersection of prime ideals with no multiplicity. In a nonzero multihomogeneous residual polynomial belonging to $I_B$, at least two indices in $B$ must have positive residual degree: identification is injective on polynomials involving at most one of them. The residual degrees are $d_i-q_i$; the cost beyond the baseline $h_i^*$ is at least the displayed deficit separately on disjoint $B$. Conversely select two indices per $B$, using indices with $h_i^*>q_i$ first, raise the degree by one where necessary, and take one bracket on the selected pair. These brackets use disjoint sets of indices and hence fit the residual budgets. Fill remaining degrees by linear factors. The same proof gives a necessary deficit constraint on each $B$ without disjointness, but simply summing overlapping deficits is not justified.

For example, take three surviving singleton vertices, one deleted vertex on each subdivided edge of their triangle, and one more deleted vertex adjacent to all three. All three singletons are forced into the support. The three binary brackets already kill the full three-way diagonal, so the local number is six: the fourth deletion makes no additional charge.

## 4. Cycles: the formula and the entire spectrum

**Theorem A.** For $G=C_n, n\ge4$, the local numbers over every field are
$$
 v_T=\begin{cases}
 n-2,& |T|=0\text{ or }2,\\
 n-|T|+c_1(C_n-T),& |T|\ge3,
 \end{cases}
$$
where $c_1$ counts singleton components.

*Proof.* The nonempty cut sets are exactly the independent sets of size at least two: adjacent deletions leave one endpoint with fewer than two surviving neighbors, and a single deletion does not separate its neighbors. Conversely the neighbors of any vertex in such an independent set lie in distinct surviving runs. For the empty set (3) gives the connected domination number, as in [2] (and for general disconnected graphs in [10, Theorem 3.6 and Remark 3.7]); a connected proper subset of the cycle is an interval and dominates precisely when at most two vertices are omitted. Since $n\ge4$ the whole cycle is not a clique, giving $n-2$.

Now suppose $k=|T|\ge2$. The surviving runs are paths. Each end is the sole port of its neighboring deletion in this run. Thus a connected support meeting both ports must contain the entire path, including in the singleton case when both ports coincide. Consequently $m_i=|D_i|$. For two runs the two deletions have the **same** unordered pair, so every degree in $L$ is one and (3) gives $n-2$. For $k\ge3$ each run has two distinct neighbors in $L$, even at $k=3$. Its cost is $\max\{2,|D_i|\}$, proving the formula. In particular a singleton in a two-run cut costs one, not two. ∎

For $C_4$ an opposite cut has two singleton survivors, its separator is their bracket and its degree is two; in $C_5$ every nonempty cut gives runs of lengths one and two, hence degree three (these cut-by-cut evaluations for $C_4$ and $C_5$ were already established in Dey, Jayanthan and Saha [4, Propositions 4.8 and 4.9]). In $C_6$ all two-cuts and the empty cut have degree four (already fixed by [3, Remark 5.3 and Theorem 5.8]), whereas the two alternating three-cuts have degree six (a product of three brackets, not determined by the global value four). Outside the hypothesis, $C_3=K_3$ has prime ideal, only the empty cut, and degree zero, not $3-2$.

**Spectrum.** In ordinary integer-interval notation it is
$$
 \begin{cases}
 \{n-2\},& n=4,5,\\
 \{4,6\},& n=6,\\
 [\lceil 2n/3\rceil,\ n-(n\bmod2)]\cap\mathbb Z,& n\ge7.
 \end{cases}
$$
Indeed, for $k\ge3$ write $b$ for the number of nonsingleton runs. The degree is $n-b$. If $b=0$ all runs are singletons and $n=2k$. For $b\ge1$, a choice of $k,b$ is possible precisely when $k\ge\max(3,b)$ and $n\ge2k+b$: distribute the surplus among the $b$ longer runs, then interleave the deletions. Thus $b=1$ occurs for $n\ge7$, $b=2$ for $n\ge8$, and every $3\le b\le\lfloor n/3\rfloor$ occurs by taking $k=b$. The value corresponding to $b=2$ is always supplied by the empty cut. Taking the minimum gives $v(J_{C_n})=\min(n-2,\lceil2n/3\rceil)$ for $n\ge4$. The global equality for $n\ge6$ is precisely [3, Theorem 5.8], not a new global theorem.

## 5. Examples, scope, and earlier results

* On the star $K_{1,m}$, $m\ge2$, the cut at the center costs two by (4). A bracket of any two leaves suffices, and for $m\ge3$ different choices show that no individual pair determinant is universally required. Even the support lower bound $m$ obtained by forcing every arm to participate would be false.
* In $K_{2,m}$, $m\ge2$, deleting the $m$-side produces $m$ copies of the same pair, with local value two by (3). Deleting the two-side produces two identical $m$-way mergers. One bracket between two distinct vertices of the surviving $m$-side separates by the fixed-support criterion, and at least two visible arms are necessary. This includes $K_{2,3}=\Theta(2,2,2)$. For a different multiway example attach a leaf at the common corner of two squares (a non-block graph outside [9, Theorem 3.8]). At that corner the three surviving components are $P_3,P_3,K_1$. Their unconstrained minima are $1,1,0$, and each port requirement adds one: on each path the port consists of its two ends, whereas the unique one-vertex connected dominating set is its middle. Formula (4) gives four, not a charge of three pair determinants.
* Formula (3) allows every finite simple graph as merger graph: subdivide every edge of a simple graph $H$ once, take $T$ to be the subdivision vertices, and leave original vertices as singleton components. The local cost is $2|E(H)|$, with isolated vertices costing zero. Parallel two-step paths may be inserted freely without changing the value. More generally, replacing the original vertices by arbitrary connected graphs with prescribed nonempty ports at their incident edges gives independent, nontrivial domination terms in (3). This is not a theorem merely for graphs with two surviving components. It does not, conversely, assert the pair formula for every cut of every cactus.
* Dey, Jayanthan and Saha [4, Theorem 4.7] obtained the cycle upper bound $n-b$ (and cut-by-cut values for $C_4, C_5$ in Propositions 4.8 and 4.9). Note that for the sporadic cuts satisfying $n-b=\lceil 2n/3\rceil$ (such as $C_8$ with run lengths $2,2,1$), that upper bound already matches the global lower bound of [3, Theorem 5.8]; the new content of Theorem A is proving that the upper bound $n-|T|+c_1(C_n-T)$ is attained at **every** cut with $|T|\ge3$ over every field. Their Question 5.10 asks about realizing a prescribed pair of global invariants of a connected graph, not the local cycle problem. It is [3, Question 5.10] that asks "What are the local v-numbers of the binomial edge ideal of cycles?"
* In [5, Theorem 4.15] Liwski computes the local number for a minimal two-component cut via connected domination with ports. Its cycle specialization already gives $n-2$ for a two-cut. For $k\ge3$, [5, Proposition 5.18] gives equality when $c_1=0$, a unit-width interval when $c_1=1$, and the interval $[n-b-2,n-b]$ when $c_1\ge2$. Its Theorem 5.19 concerns the **global** number. In [6, Eq. (7.1), Lemma 7.2 and Proposition 7.3], the two transversal bounds for cycles are exactly $n-k$ and $n-k+c_1$; the local number is sandwiched between them, not asserted equal to both. In particular [6, Example 4.8] gives $6\le v_T\le8$ for $C_9,T=\{1,3,8\}$; the runs have lengths $1,4,1$, so Theorem A gives eight. Both Liwski preprints work over the complex numbers. More closely related to Theorem B, [6, Proposition 5.2] already introduces a simple auxiliary graph $G'$ on surviving components and uses degree budgets $|B\cap V_i|\ge\deg_{G'}(i)$ under the noncomplete-component hypothesis (H) to decide when two combinatorial bounds coincide (with Theorem 5.3 giving a $\gamma_c(G_i)\ge k-1$ sufficient condition). Theorem B fixes the actual simple merger graph $L$, removes hypothesis (H) (allowing clique and singleton components), allows component column degrees $d_i>|A_i|$, and establishes exact optimality for every pair cut in every graph. On connected closed graphs (which intersect Theorem B on paths but exclude chordless cycles such as $C_5$), all cut local values were obtained by Shen and Zhu [11, Theorem 4.12].
* Simultaneous pair-determinant divisibility on a restricted support also occurs in the crown-graph calculation [7]; a two-neighbor support obstruction occurs for complete binary trees [8] and in general form in [9, Lemma 3.1(2)]. The distinction here is the exact fixed-support visible-arm criterion at an arbitrary cut, the componentwise exactness (3) for arbitrary pair cuts, and the field-independent sharpness of Theorem A across all cycle cuts. The argument neither assumes a radicality conjecture about a transversal ideal nor promotes a finite numerical check to a field-independent proof.

### Reproducible finite checks

For each support $A$ and column degree, use the basis of $R/J_G$ from Section 1. Each cut avoiding $A$ maps a basis monomial to the tuple of its $x$-exponent sums on the blocks induced by that cut. The matrix has one unit in each column. Stack the competitor matrices, obtaining $M$; appending the target gives $M'$. Then $\operatorname{rank}M'-\operatorname{rank}M$ is the dimension of the image of the competitor kernel under the target map, hence is positive exactly for a separator. A competing finer partition already spans the target rows; a coarser competing map contributes nothing if a finer competitor is present. All column degrees with a fixed support and the same totals on its connected components give identical matrices, and every tuple of totals at least the component sizes occurs.

The standalone verification script `verify_kpt_2507_03889_q510_local_vnumbers.py` (Python 3.9+ standard library only, exact rational and finite-field arithmetic, zero floating-point operations) uses these exact equivalences, not a lower bound from (2) or (3), and searches increasing degrees. It checks all 149 labeled cut primes of $C_4,\ldots,C_9$, as well as the star, theta, cycles with a leaf, cacti and a disconnected example over $\mathbb{Q}$, $\mathbb{F}_2$, and $\mathbb{F}_3$. An additional check compares raw column-monomial ranks with the fixed-support criterion on all 64 labeled graphs on four vertices, at every target cut and every surviving column degree with entries zero, one or two (20,088 field-specific comparisons). To reproduce baseline and physical mutation tests:
```bash
python -B -S verify_kpt_2507_03889_q510_local_vnumbers.py
python -B -S -O verify_kpt_2507_03889_q510_local_vnumbers.py
python -B -S verify_kpt_2507_03889_q510_local_vnumbers.py --mutate
python -B -S -O verify_kpt_2507_03889_q510_local_vnumbers.py --mutate
```
Expected summary: `PASS` across all 149 cycle cuts (447 field targets), all auxiliary/cactus/disconnected graphs, all 20,088 four-vertex comparisons, and `MATH KILL 37 of 37 in each of two modes`.

### References

1. J. Herzog, T. Hibi, F. Hreinsdóttir, T. Kahle and J. Rauh, *Binomial edge ideals and conditional independence statements*, [arXiv:0909.4717](https://arxiv.org/abs/0909.4717), especially §3.
2. D. Jaramillo-Velez and L. Seccia, *Connected domination in graphs and v-numbers of binomial edge ideals*, [arXiv:2304.04898v2](https://arxiv.org/abs/2304.04898v2), [DOI:10.1007/s13348-023-00412-w](https://doi.org/10.1007/s13348-023-00412-w), Theorem 3.2 and Proposition 3.1.
3. A. Kumar, J. Pomeroy and L. Tran, *Binomial edge ideals of crown graphs*, [arXiv:2507.03889v2](https://arxiv.org/pdf/2507.03889v2), [DOI:10.1007/s10801-025-01464-w](https://doi.org/10.1007/s10801-025-01464-w), §5.2 (Remark 5.3, Theorem 5.8, Question 5.10).
4. D. Dey, A. V. Jayanthan and K. Saha, *On the v-number of binomial edge ideals of some classes of graphs*, [arXiv:2405.15354v1](https://arxiv.org/abs/2405.15354v1), §§3–5 (Theorem 3.4, Lemma 4.6, Theorem 4.7, Propositions 4.8–4.9, Question 5.10).
5. E. Liwski, *The V-Number of Binomial Edge Ideals: Minimal Cuts and Cycle Graphs*, [arXiv:2507.02161v1](https://arxiv.org/abs/2507.02161v1), §§4–5 (Theorem 4.15, Proposition 5.18, Theorem 5.19).
6. E. Liwski, *Combinatorial bounds for the v-number of binomial edge ideals*, [arXiv:2610.18213v2](https://arxiv.org/abs/2610.18213v2), §§4–7 (Theorems 4.2, 4.7, Example 4.8, Proposition 5.2, Theorem 5.3, §7.1).
7. Z. He, *The local Vasconcelos number at every crown-graph cut prime*, Zenodo repository record (2026-12-10, version 1.0), concept [DOI:10.5281/zenodo.25034418](https://doi.org/10.5281/zenodo.25034418) (version DOI `10.5281/zenodo.25034419`).
8. Z. He, *Exact separator degrees for complete binary-tree binomial edge ideals*, Zenodo repository record (2026-12-10, version 1.0), concept [DOI:10.5281/zenodo.25040537](https://doi.org/10.5281/zenodo.25040537) (version DOI `10.5281/zenodo.25040538`).
9. S. Das, A. Kumar and A. Kushwaha, *On the v-number of binomial edge ideals of block graphs and prescribed invariants*, [arXiv:2612.41228v1](https://arxiv.org/abs/2612.41228v1), §3 (Lemma 3.1(2), Proposition 3.5, Theorem 3.8).
10. S. Ambhore, K. Saha and I. Sengupta, *The v-number of binomial edge ideals*, [arXiv:2304.06416](https://arxiv.org/abs/2304.06416), Theorem 3.6 and Remark 3.7.
11. Y.-H. Shen and G. Zhu, *Local v-numbers of binomial edge ideals of closed graphs*, [arXiv:2603.29516v2](https://arxiv.org/abs/2603.29516v2), §4 (Setting 4.1 and Theorem 4.12).
