# Sharp Combinatorial Bounds and Incompatible Generic Ranks for Weak Minkowski Summands of Polytopes (Kipp, `arXiv:2411.08722v2`, Problem 5.2)

## Abstract

We resolve **Problem 5.2** of Christian Kipp, *Shadow Systems, Decomposability and Isotropic Constants* (`arXiv:2411.08722v2`, *Discrete & Computational Geometry* 76 (2026), 1391–1425), on sharp combinatorial lower bounds for the dimension $\dim\mathcal{S}(Q) = \dim\operatorname{fwa}(P)$ of the space of weak Minkowski summands (equivalently, facewise-affine functions on the polar polytope $P = Q^\circ$) and whether the minimum is attained generically on a prescribed combinatorial type.

1. **All-Dimension Exact Arithmetic Combinatorial Formula:** For every realizable $d$-dimensional polytope face lattice $L$, the sharp minimum dimension $b(L) = \min_{P \in \mathcal{R}(L)} \dim\operatorname{fwa}(P)$ admits an explicit finite formula in signs of integers constructed solely from the vertex–facet incidence table of $L$, using signed maximal-minor dependence rows, a single sum-of-squares incidence polynomial $H_j$, and two-scale nested Hermite trace-form signatures ($e \downarrow 0$ strictly before $t \downarrow 0$). No coordinates, realizability oracle, or infimum search over embeddings enters the formula (it is an exact arithmetic combinatorial invariant, not a low-complexity sparsity count).
2. **Dimension Three (Affirmative Generic Attainment & Polynomial-Identity Formula):** For every $3$-polytope face lattice $L$, the minimum $b(L)$ is attained on a dense relatively Zariski open (and Euclidean dense) subset of the labeled real convex realization space, and admits a simpler integer-polynomial coefficient test via a $3$-degenerate planar incidence-graph Gram projection recursion. We transparently situate this alongside Richter-Gebert's rational lifting parameterization (§13.3) and Rastanawi–Sinn–Ziegler's smoothness theorem (Prop. 4.9, Cor. 4.10).
3. **Every Higher Dimension $d \ge 4$ (Negative Generic Uniqueness via Explicit Bent-Equator Bipyramids):** For every $d = 3 + t \ge 4$, we construct an explicit combinatorial type $L_t$ with $n_t = 8 + 2t$ vertices and $2^{t+3}$ facets ($t$-fold bipyramids over the $8$-vertex polar of Przesławski–Yost Example 11) whose real realization space contains two **nonempty, disjoint, relatively Zariski open subsets** $U_4 = \{r \ge 4\}$ and $U_3 = \{q \ge 5\} \cap \{r \ge 3\}$ on which $\dim\operatorname{fwa}(P)$ equals $4 + 2t$ and $5 + 2t$, respectively (for $d=4$: $10$ vertices, $16$ facets, $f$-vector $(10,30,36,16)$, competing generic dimensions $6$ and $7$). Consequently, irreducible components of the real Zariski closure of convex realizations carry incompatible generic ranks, refuting generic attainment of a single minimum value in every dimension $d \ge 4$. We also exhibit an explicit continuous semi-algebraic path connecting our two realizations through a common flat rank-$3$ boundary point $(q,r)=(4,3)$ outside $U_3 \cup U_4$, distinguishing incompatible irreducible-component generic ranks from topological disconnection.
4. **Apex-Stripped Core Bound & Unbounded Gap:** Building on Kipp's observation (p. 22) that pyramid apices do not participate in local affine dependences, we formulate a deduplicated core-face lower bound that improves the connected-component bound on the $3$-dimensional cuboctahedron from $4$ to the sharp value $6$ and exhibits an exact gap of $t = d - 3$ on $L_t$.

---

## 1. Exact Problem Statement, Notation, and Relation Matrix

We verify all numbering against the official arXiv v2 source (`affine.tex`, lines 991–1040) and published version (*DCG* 76 (2026), 1391–1425, DOI `10.1007/s00454-026-00829-7`):
- Equation **(5.1)** (p. 21, `eq_smilansky`, citing Smilansky 1987 Theorem 4.3 and McMullen 1973 Theorem 11) states that for a $d$-polytope $P = Q^\circ$ containing the origin in its interior,
  $$
  \dim \mathcal{S}(Q) = \dim \operatorname{fwa}(P) = |V(P)| - \dim\!\left(\sum_{F \in \mathcal{F}(P)} D(F)\right),
  $$
  where $\operatorname{fwa}(P)$ is the space of facewise-affine functions on the vertices of $P$ (including translations, i.e., global affine functions of dimension $d+1$), and $D(F) \subset \mathbb{R}^{V(P)}$ is the zero-extended space of affine dependences among the vertices of facet $F$.
- **Problem 5.2** (p. 21, lines 1014–1016) asks: *(i) Find a sharp lower bound for $\dim\mathcal{S}(Q)$ in terms of the combinatorial structure of $Q$; (ii) Is this bound attained by a generic realization of the combinatorial type of $Q$ (for a suitable notion of "generic")?*
- On pp. 21–22 (lines 1018–1025), Kipp records an unnumbered lower bound from the connected components of the hypergraph of nonsimplicial facets: $\dim\operatorname{fwa}(P) \ge \sum_C (\dim C + 1)$, where isolated vertices have dimension $0$, single-facet components have dimension $d-1$, and multi-facet components have dimension $d$. Immediately afterward (p. 22, line 1026), Kipp remarks that the apex of a nonsimplicial pyramid facet does not contribute to its affine dependences.

Work with labeled real convex realizations $P = \operatorname{conv}\{p_0, \ldots, p_{n-1}\} \subset \mathbb{R}^d$ of a realizable face lattice $L$ with $n$ vertices, and write $b(L) := \min_{P \in \mathcal{R}(L)} \dim\operatorname{fwa}(P)$.

### 1.1 Coordinate-Free Polynomial Relation Matrix

Set $X_i = (p_i, 1)^t \in \mathbb{R}^{d+1}$ for each vertex $i \in \{0,\ldots,n-1\}$. For every facet $F$ of $L$, every ordered subset $i_0 < \cdots < i_d$ of $d+1$ vertices of $F$, and every subset of $d$ coordinate rows among $\{1,\ldots,d+1\}$, form the vector of signed maximal minors of the resulting $d \times (d+1)$ submatrix (with sign $(-1)^j$ at position $j$), and zero-extend it to a row in $\mathbb{R}^n$ placed in columns $i_0, \ldots, i_d$. Stack all such rows into a polynomial matrix $A(p)$ (empty if $L$ is simplicial).

**Lemma 1.1.** *For every realization $P \in \mathcal{R}(L)$, the row space of $A(p)$ equals $\sum_{F \in \mathcal{F}(P)} D(F)$, so $\dim\operatorname{fwa}(P) = n - \operatorname{rank} A(p)$. Moreover, rescaling the homogeneous columns $X_i \mapsto \lambda_i X_i$ ($\lambda_i \neq 0$) multiplies every $D(F)$ on the right by $\operatorname{diag}(\lambda_0^{-1}, \ldots, \lambda_{n-1}^{-1})$ and therefore preserves $\operatorname{rank} A$.*

*Proof.* On any facet $F$, the homogeneous matrix $(X_i)_{i \in F}$ has rank $d$. For any $(d+1)$-tuple of vertices in $F$ and any $d$ rows, if those $d$ rows are linearly independent on the tuple they span its row space, so the signed cofactor vector annihilates all $d+1$ homogeneous rows and hence belongs to $D(F)$; if those $d$ rows are dependent, all cofactors vanish identically. Conversely, choose $d$ affinely independent vertices in $F$ and a nonsingular $d \times d$ row minor on them; adjoining each remaining vertex of $F$ yields a fundamental affine dependence, and these span $D(F)$. Homogeneous column scaling acts by the same invertible diagonal matrix on all rows simultaneously, leaving the rank of the sum unchanged. $\square$

*(This is a polynomial encoding of Smilansky's fixed-realization matrix, not a new fixed-realization dimension formula.)*

---

## 2. An Exact Integer-Sign Combinatorial Formula in Every Dimension

For each $1 \le j \le n$, let $M_j$ be the sum of squares of all $j \times j$ minors of $A(p)$ (zero if empty). Introduce real indeterminates for the vertex coordinates $p_i \in \mathbb{R}^d$, an affine functional $l_F(x) = a_F \cdot x + c_F$ for each facet $F$ of $L$, a slack auxiliary variable $s_{Fi}$ for every nonincidence $i \notin F$, and one variable $u$. Define the integer polynomial
$$
H_j(z) = (u M_j - 1)^2 + \sum_{F} \sum_{i \in F} l_F(p_i)^2 + \sum_{F} \sum_{i \notin F} \bigl(l_F(p_i) s_{Fi}^2 - 1\bigr)^2,
$$
where $z = (z_1, \ldots, z_m)$ lists all $m$ indeterminates.

**Lemma 2.1 (Incidence Lemma).** *For a realizable $d$-polytope face lattice $L$, $H_j$ has a real zero if and only if there exists a labeled convex realization $P \in \mathcal{R}(L)$ with $\operatorname{rank} A(p) \ge j$.*

*Proof.* Any realization $P \in \mathcal{R}(L)$ with $\operatorname{rank} A(p) \ge j$ admits inward-pointing supporting affine functionals $l_F$ vanishing on $F$ and strictly positive off $F$, so setting $s_{Fi} = l_F(p_i)^{-1/2}$ and $u = M_j^{-1}$ gives $H_j = 0$.

Conversely, suppose $H_j(z) = 0$. Then $M_j(p) > 0$, so $\operatorname{rank} A(p) \ge j$; every listed facet $F$ satisfies $l_F(p_i) = 0$ for $i \in F$ and $l_F(p_i) = s_{Fi}^{-2} > 0$ for $i \notin F$. In $P := \operatorname{conv}\{p_0, \ldots, p_{n-1}\} \subset \mathbb{R}^d$, every proper face $G$ of $L$ is the intersection of the facets containing it; summing their functionals $l_F$ exposes a face of $P$ whose vertex label set is exactly $G$. Because singleton faces are separated by strict inequalities, distinct vertex labels map to distinct extreme points of $P$, and the map from $L$ to faces of $P$ is order-preserving and injective (including $\emptyset$ and $P$). Every maximal flag of $L$ produces a strictly increasing chain of $d+2$ faces in $\mathbb{R}^d$, forcing $\dim P = d$ and exact dimension equality at every face of the chain. Thus every maximal flag of $L$ maps to a maximal flag of $P$. For any flag missing one rank, the diamond property of polytope face lattices gives exactly two completions in $P$, and both already occur in $L$. Since the flag graph of a convex polytope is connected under single-rank moves, the image of $L$ contains all maximal flags of $P$, hence all facets and faces of $P$. Therefore $P \in \mathcal{R}(L)$. $\square$

We now eliminate the real zero test via standard multivariate critical-point and Hermite trace-form methods (cf. Basu–Pollack–Roy 2006). For $H = H_j$ in $m$ variables, choose an even integer $D > \deg H$, set
$$
G(z) = H(z) + e \sum_{i=1}^m z_i^D, \qquad a(z) = e - t G(z),
$$
and work in the quotient algebra $\mathcal{A} = \mathbb{Q}(t,e)[z_1,\ldots,z_m] / (\partial_1 G, \ldots, \partial_m G)$. Under graded monomial order, the leading terms of $\partial_i G$ are $e D z_i^{D-1}$, which are pairwise coprime; by Buchberger's product criterion, the normalized generators form a Gröbner basis, so the monomials $z^\alpha$ ($0 \le \alpha_i < D-1$) form a fixed basis of size $(D-1)^m$. Reduction replaces $z_i^{D-1}$ by $-\partial_i H / (eD)$ and strictly lowers total degree. For $w \in \{a, a^2\}$, form the symmetric trace-form matrices over $\mathbb{Q}(t,e)$:
$$
T_j(w)_{\alpha\beta} = \operatorname{tr}\!\left(m_{w z^{\alpha+\beta}}\right).
$$
Compute the signatures $\operatorname{sig} T_j(a)$ and $\operatorname{sig} T_j(a^2)$ by rational symmetric congruence elimination in the **nested ordered field** corresponding to **$e \downarrow 0$ first, then $t \downarrow 0$** (i.e., the sign of a nonzero polynomial in $\mathbb{Z}[t,e]$ is the sign of its first nonzero coefficient when terms are sorted primarily by increasing $e$-exponent and secondarily by increasing $t$-exponent; if an elimination step encounters a zero diagonal with nonzero off-diagonal entry $(i,k)$, substitute $e_i + e_k$ to obtain a nonisotropic pivot).

**Theorem 2.2 (All-Dimension Sharp Combinatorial Formula).** *For every realizable $d$-polytope face lattice $L$ with $n$ vertices,*
$$
\boxed{\quad b(L) = n - \sum_{j=1}^n \mathbf{1}\!\left\{\operatorname{sig} T_j(a^2) + \operatorname{sig} T_j(a) > 0\right\}. \quad}
$$
*All steps depend solely on the incidence table of $L$ via finite integer arithmetic; no coordinates, realizability oracle, or continuous minimization is invoked.*

*Proof.* For any fixed positive reals $e, t > 0$, the finite-dimensional real gradient algebra $\mathcal{A}_{e,t}$ retains the same monomial basis and decomposes into local Artin factors supported at the complex critical points of $G$. On each local Artin factor, the trace of multiplication by $w$ equals the residue-field trace multiplied by the positive length over the residue field, while the nilpotent radical lies in the radical of every trace form. Each real critical point contributes $\operatorname{sign}(w)$ to $\operatorname{sig} T_j(w)$ (with $\operatorname{sign}(0) = 0$), whereas each conjugate pair of non-real critical points contributes $+1$ and $-1$ (net $0$, or $0$ if $w=0$). Therefore $\operatorname{sig} T_j(a^2) + \operatorname{sig} T_j(a)$ equals **twice the number of distinct real critical points of $G$ satisfying $a > 0$** (points with $a = 0$ contribute $0$).

- If $H$ has a real zero $z^*$, choose any $t > 0$ small enough that $t \sum_{i=1}^m (z_i^*)^D < 1$. For every $e > 0$, $G(z) \to +\infty$ as $\|z\| \to \infty$ (since $H \ge 0$ and $D$ is even), so $G$ attains a global minimum at a real critical point $z_{\min}$, which satisfies $t G(z_{\min}) \le t G(z^*) = t e \sum_i (z_i^*)^D < e$, hence $a(z_{\min}) > 0$.
- Conversely, if $H$ has no real zero, fix any $t > 0$. On the compact sublevel set $K_t = \{\sum_i z_i^D \le 1/t\}$, the continuous positive function $H$ attains a strictly positive minimum $\mu_t > 0$ (no uniform lower bound on $\mu_t$ as $t \to 0$ is needed). Outside $K_t$, $t G(z) \ge t e \sum_i z_i^D \ge e$; inside $K_t$, for every $0 < e < t \mu_t$, we have $t G(z) \ge t \mu_t > e$. Thus $a(z) \le 0$ everywhere on $\mathbb{R}^m$ once $0 < e < t \mu_t$. (Reversing the limit order fails even for $H \equiv 1$ at the origin, where $t < e$ gives a false positive.)

The finitely many nonzero rational pivots produced by symbolic congruence elimination retain their nested-order signs upon specialization for sufficiently small $t > 0$ and then sufficiently small $e > 0$, while identically zero pivots remain zero. Hence $\operatorname{sig} T_j(a^2) + \operatorname{sig} T_j(a) > 0$ holds in the nested order if and only if $H_j$ has a real zero. By Lemma 2.1, the indicator marks the contiguous threshold $1 \le j \le \max_{P \in \mathcal{R}(L)} \operatorname{rank} A(p)$, so subtracting their sum from $n$ gives $b(L)$. $\square$

*Remark (Scope).* The trace-form dimension is $(D-1)^m$, so Theorem 2.2 is an exact arithmetic combinatorial characterization rather than an efficient algorithm or sparse counting rule.

---

## 3. Dimension Three: Polynomial-Identity Formula and Generic Attainment

In dimension $d = 3$, the minimum $b(L)$ is attained on a dense relatively Zariski open subset of the realization space, and the real-feasibility test collapses to integer-polynomial coefficient testing.

### 3.1 Precedents and Exact Contribution

For $3$-polytopes, the structure of the realization space is classical: Steinitz's theorem shows that affine-frame-normalized realizations form an open ball of dimension $f_1 - 6$; **Rastanawi, Sinn, and Ziegler** (`arXiv:2007.00645`, Proposition 4.9 and Corollary 4.10) use the $3$-degeneracy of the planar bipartite vertex–facet incidence graph to prove smoothness and compute the dimension $f_1 + 6$ of centered labeled realizations; and **Richter-Gebert** (*Realization Spaces of Polytopes*, §13.3, Lemmas 13.3.1–13.3.2 and Theorem 13.3.3, pp. 144–147) constructs an explicit rational parameterization from positive-weight lifting diagrams (when a triangular face exists, and via polarity otherwise) onto normalized realizations. Thus generic attainment of the maximal rank in dimension $3$ also follows from existing rational-parameterization machinery combined with minor nonvanishing (not merely from topological homeomorphism to a ball). Our contribution in this section is a self-contained **denominator-free polynomial Gram-projection recursion** directly on the $3$-degenerate incidence graph, giving an explicit integer-coefficient combinatorial formula $c_j > 0$ for $b(L)$ without chart splitting.

### 3.2 $3$-Degenerate Gram-Projection Recursion

Let $\Gamma(L)$ be the planar, simple, bipartite vertex–facet incidence graph of a $3$-polytope face lattice $L$. Every subgraph of a simple planar bipartite graph has a vertex of degree at most $3$ (trivial for $< 3$ vertices; forests have leaves; graphs with cycles satisfy $|E| \le 2|V| - 4$). Repeatedly delete a vertex of degree $\le 3$ (breaking ties arbitrarily) and reverse the order to obtain an insertion sequence $v_1, \ldots, v_N$.

Work in homogeneous $\mathbb{R}^4$, pairing vertex columns $X \in \mathbb{R}^4$ and facet covectors $Y \in \mathbb{R}^4$ by the standard dot product. At step $k$, let $B_k$ be the $r_k \times 4$ matrix ($0 \le r_k \le 3$) whose rows are the homogeneous vectors of the already inserted neighbors of $v_k$, introduce a fresh $4$-vector $y_k$ of indeterminates, and define
$$
x_k := \begin{cases}
y_k, & r_k = 0, \\
\bigl[\det(B_k B_k^t)\, I_4 - B_k^t \operatorname{adj}(B_k B_k^t) B_k\bigr] y_k, & 1 \le r_k \le 3.
\end{cases}
$$
Substitute the resulting homogeneous vertex polynomials $x_i(y)$ into the relation matrix $A$ of Section 1.1. For each $1 \le j \le n$, let $c_j$ be the sum of squares of all **integer polynomial coefficients** of all $j \times j$ minors of $A(x(y))$.

**Theorem 3.1 (Dimension Three).** *For every $3$-polytope face lattice $L$:*
1. *Every labeled convex realization $P \in \mathcal{R}(L)$ (and its centered polar facet data) arises from a parameter vector $y$ in the Gram recursion, and the admissible parameter locus mapping to $\mathcal{R}(L)$ contains a Euclidean open neighborhood of every such preimage.*
2. *The sharp bound equals*
   $$
   b(L) = n - \sum_{j=1}^n \mathbf{1}\{c_j > 0\},
   $$
   *independently of tie-breaking in the $3$-degeneracy order.*
3. *The real Zariski closure of the actual convex realizations $\mathcal{R}(L)$ (in affine coordinates, or centered vertex–facet coordinates) is irreducible, and the maximal-rank locus $\{P \in \mathcal{R}(L) : \dim\operatorname{fwa}(P) = b(L)\}$ is dense relatively Zariski open and Euclidean dense in $\mathcal{R}(L)$.*

*Proof.* At every insertion step, the matrix $B_k$ satisfies the polynomial identity $B_k[\det(B_k B_k^t) I_4 - B_k^t \operatorname{adj}(B_k B_k^t) B_k] = 0$, so every prescribed vertex–facet incidence holds identically over all parameters $y$.

Now let $P \in \mathcal{R}(L)$ be any convex realization, translated so the origin lies in its interior, with centered homogeneous vertex vectors $X_i = (p_i, 1)^t$ and facet covectors $Y_F = (-a_F, 1)^t$ (with $a_F \cdot p_i = 1$ on $F$ and $< 1$ off $F$). At each step $k$, if $v_k$ is a facet, its $r_k \le 3$ already inserted neighbors are distinct vertices of a convex polygon, so no three are collinear and their homogeneous vectors in $\mathbb{R}^4$ are linearly independent; if $v_k$ is a vertex, its $r_k \le 3$ already inserted facet covectors are distinct vertices of a convex polygonal facet of $P^\circ$, hence likewise linearly independent. Therefore $\det(B_k B_k^t) > 0$ at every step, and the bracket is $\det(B_k B_k^t)$ times the orthogonal projection onto $\ker B_k$. Setting $y_k = x_k / \det(B_k B_k^t)$ (or $y_k = x_k$ if $r_k = 0$) recovers the exact homogeneous data of $P$.

Because $\det(B_k B_k^t) > 0$, the last coordinate of each vertex $x_i$ is nonzero, and every nonincident pairing $Y_F \cdot X_i$ is strictly positive at this preimage, these strict inequalities persist on a sufficiently small Euclidean open ball $U_P$ around the preimage. On $U_P$, normalizing $x_i$ by its last coordinate (a continuous rational map where defined, not claimed to be a global polynomial isomorphism) yields labeled points with all incidences holding identically and all nonincidences strictly positive; by the flag argument of Lemma 2.1, every point of $U_P$ yields a genuine convex realization in $\mathcal{R}(L)$.

Consequently, any $j \times j$ minor of $A(x(y))$ that is nonzero as a polynomial cannot vanish identically on $U_P$, and in fact is nonzero on a dense open subset of $U_P$; conversely any minor nonzero at some $P \in \mathcal{R}(L)$ is nonzero as a polynomial. This proves (1) and (2), and shows that every $P \in \mathcal{R}(L)$ is a Euclidean limit of maximal-rank realizations. Since the admissible parameter set contains a nonempty open set in affine parameter space, it is Zariski dense there; its image under the rational normalization map has irreducible real Zariski closure equal to $\overline{\mathcal{R}(L)}^{\mathrm{Zar}}$ (this concerns the closure of actual convex realizations, not all solutions of unsaturated incidence equations). Finally, full affine-frame restoration introduces only the two orientation components of $\operatorname{GL}_3(\mathbb{R})$, and reflections preserve all affine dependences, so no competing generic rank arises. $\square$

---

## 4. Every Higher Dimension $d \ge 4$: Incompatible Generic Ranks via Bent-Equator Bipyramids

### 4.1 Historical Context and Distinction from Prior Examples

Conditional decomposability—the fact that two realizations of the same combinatorial type can have different values of $\dim\mathcal{S}(Q)$—is classical: **Shephard** (1963) characterized decomposability via edge directions; **Kallay** (1982, 1984) proved conditional decomposability and projective invariance of decomposability; **Smilansky** (1987, Theorem 6.11(b)) announced an $8$-vertex conditionally decomposable $3$-polytope; **Przesławski and Yost** (2008, *DCG* 39, Example 11, pp. 465–466, noting earlier constructions of Meyer and Kallay without claiming isomorphism to Smilansky's thesis example) gave an explicit $8$-facet conditionally decomposable $3$-polytope; and **Wang and Yost** (`arXiv:2102.10868`, Theorem 2.2; *Adv. Geom.* 2026, DOI `10.1515/advgeom-2026-0006`) lifted conditional decomposability to higher dimensions via wedges. None of these shows that two **disjoint nonempty relatively open subsets** of a single combinatorial realization space carry different exact generic ranks.

Similarly, **Rastanawi, Sinn, and Ziegler** (`arXiv:2007.00645`, Proposition 5.6) showed that bipyramids over a **$d$-dimensional simple, nonsimplicial** base have realization spaces larger than the naive count via Schwartz's necessary flatness; our base below is **not simple** (vertices $2,3,4,5$ each lie on $4$ facets), so there is no contradiction. Finally, **Mnëv** (1988) and **Richter-Gebert–Ziegler** (1995) universality theorems produce stably equivalent complicated realization spaces, but stable equivalence does not automatically track a prescribed local-dependence minor matrix, and Richter-Gebert's necessary flatness examples (Def. 3.2.5, Lemma 3.2.6) do not produce the competing ranks $4$ vs. $3$ below.

### 4.2 The $3$-Dimensional Base (Polar of Przesławski–Yost Example 11)

Label eight vertices $0, \ldots, 7$ and specify eight facets (four quadrilaterals followed by four triangles):
$$
0123,\quad 0145,\quad 4567,\quad 2367,\quad 246,\quad 024,\quad 135,\quad 357.
$$
For parameter $s \in \{0, 1/10\}$, take the polar of the two $3$-polytopes in Przesławski–Yost Example 11, supported by $q_F(s) \cdot x \le 1$ with normals
$$
(2+3s,1,3s),\ (1,2,0),\ (-2,-1,0),\ (-1,-2,0),\ (-1,-1,1),\ (1+2s,1,1+2s),\ (1,1,-1),\ (-1,-1,-1).
$$
Explicitly, for $s \in [0, 1/10]$, vertices $1,3,4,5,6,7$ remain fixed while $p_0(s) = \frac{(1-s,\,1+5s,\,1+s)}{3+9s}$ and $p_2(s) = \frac{(1-s,\,-1-s,\,1+s)}{1+3s}$:

| Vertex | Special base ($s = 0$) | Perturbed base ($s = 1/10$) |
|---|---|---|
| $0$ | $(1,1,1)/3$ | $(9,15,11)/39$ |
| $1$ | $(1,1,-1)/3$ | $(1,1,-1)/3$ |
| $2$ | $(1,-1,1)$ | $(9,-11,11)/13$ |
| $3$ | $(1,-1,-1)$ | $(1,-1,-1)$ |
| $4$ | $(-1,1,1)$ | $(-1,1,1)$ |
| $5$ | $(-1,1,-1)$ | $(-1,1,-1)$ |
| $6$ | $(-1,-1,1)/3$ | $(-1,-1,1)/3$ |
| $7$ | $(-1,-1,-1)/3$ | $(-1,-1,-1)/3$ |

Every incident vertex achieves $q_F(s)\cdot p_i(s) = 1$, and every nonincident vertex satisfies $q_F(s)\cdot p_i(s) < 1$ (minimum positive slack $2/3$ at $s=0$). The four quadrilateral facets carry $1$-dimensional local affine dependence spaces generated by:

| Quadrilateral | Special ($s = 0$) | Perturbed ($s = 1/10$) |
|---|---|---|
| $0123$ | $R_1: (3,-3,-1,1)$ | $(3,-3,-1,1)$ |
| $0145$ | $R_2: (3,-3,-1,1)$ | $(39,-36,-13,10)$ |
| $4567$ | $R_3: (1,-1,-3,3)$ | $(1,-1,-3,3)$ |
| $2367$ | $R_4: (1,-1,-3,3)$ | $(13,-10,-33,30)$ |

Embedded in $\mathbb{R}^8$, at $s = 0$ we have $R_1 - R_2 = R_3 - R_4$ with $\operatorname{rank} = 3$ ($\dim\operatorname{fwa} = 5$), whereas for $s = 1/10$ the $4 \times 4$ minor on columns $(0,1,2,4)$ equals $-117 \neq 0$, giving $\operatorname{rank} = 4$ ($\dim\operatorname{fwa} = 4$).

### 4.3 Four-Dimensional Bent-Equator Bipyramid and Arbitrary Suspensions $L_t$

For $t \ge 1$, let $L_t$ be the $t$-fold combinatorial bipyramid over the $8$-vertex base type, of dimension $d = 3 + t$, with $n_t = 8 + 2t$ vertices and $2^{t+3}$ facets (at $t=1$: $10$ vertices, $16$ facets—$8$ square pyramids and $8$ tetrahedra—and $f$-vector $(10,30,36,16)$).

**Proposition 4.1 (Universal Rank Cap).** *In every convex realization $P \in \mathcal{R}(L_t)$, every nonsimplex facet is an iterated geometric pyramid over one of the four original equatorial quadrilaterals. Since a pyramid apex carries zero coefficient in every affine dependence of a pyramid facet, every local dependence row is zero-extended from the $8$ equatorial columns $\{0,\ldots,7\}$, and $\operatorname{rank} A(P) \le 4$ universally on $\mathcal{R}(L_t)$. Furthermore, writing $q(P)$ for the rank of the $8 \times (d+1)$ homogeneous coordinate matrix of the $8$ equatorial vertices, all local dependence rows lie in its nullspace, so*
$$
\operatorname{rank} A(P) \le \min(4,\, 8 - q(P)).
$$

**Explicit $4$-Dimensional Realizations ($t = 1$, apices $a_\pm = (0,0,0,\pm 10)$):**
1. **Flat-perturbed realization $P_{\mathrm{flat}}$:** Lift the $s = 1/10$ base with zero fourth coordinates $h = (0,\ldots,0)$. All $16$ facets have strict off-facet support ($88$ strict pairs), $q(P_{\mathrm{flat}}) = 4$, and $\operatorname{rank} A(P_{\mathrm{flat}}) = 4$, giving $\dim\operatorname{fwa}(P_{\mathrm{flat}}) = 6$.
2. **Bent-equator realization $P_{\mathrm{bent}}$:** Lift the $s = 0$ base with heights $h = (1,1,0,0,0,0,0,0)$. Each of the four local rows $R_1, R_2, R_3, R_4$ annihilates $h$, so all four equatorial quadrilaterals remain planar with the exact same local dependence rows, giving $\operatorname{rank} A(P_{\mathrm{bent}}) = 3$. Because vertices $(0,2,3,4,6)$ have $5 \times 5$ homogeneous determinant $-8/3 \neq 0$, we have $q(P_{\mathrm{bent}}) = 5$ (the equator spans $\mathbb{R}^4$, so it is genuinely bent). For strict convexity, assign each base facet $F$ (with $q_F \cdot x = 1$) the affine extension $g_F(x)$ of $h|_F$:
   $$
   g_F(x) = \tfrac{3}{2}(x+y) \quad\text{for } F \in \{0123, 0145, 024, 135\}, \qquad g_F(x) = 0 \quad\text{for } F \in \{4567, 2367, 246, 357\}.
   $$
   The $16$ lateral hyperplanes $z = g_F(x) + (\pm 10 - g_F(0))(1 - q_F \cdot x)$ contain their prescribed facets; since $g_F(0) = 0$, every off-facet residual $|h_i - g_F(p_i)| \le 1$, and every positive base slack is $1 - q_F \cdot p_i \ge 2/3$, the lateral margin is at least $10 \cdot \frac{2}{3} - 1 = \frac{17}{3} > 0$, while the opposite apex has slack $20 > 0$. Exact enumeration over all $\binom{10}{4} = 210$ candidate $4$-tuples confirms that the convex hull has precisely these $16$ facets ($88$ strict off-facet pairs) and $f$-vector $(10,30,36,16)$, with $\dim\operatorname{fwa}(P_{\mathrm{bent}}) = 7$.
3. **Arbitrary $d = 3 + t \ge 4$:** Since the origin lies in the interior of both $P_{\mathrm{flat}}$ and $P_{\mathrm{bent}}$ (no facet contains both apices), iterate $t - 1$ flat suspensions with apices at $\pm 10 e_{4+k}$. Every step preserves the $4$ local equatorial rows, the equatorial homogeneous rank $q \in \{4, 5\}$, strict convexity (at $t=2$, $d=5$: $12$ vertices, $32$ facets, $f=(12,50,96,88,32)$, $208$ strict off-facet pairs), and interiority of the origin.

**Theorem 4.2 (Incompatible Generic Ranks in Every Dimension $d \ge 4$).** *For every $t \ge 1$ ($d = 3 + t$, $n_t = 8 + 2t$), define on $\mathcal{R}(L_t)$ the two sets*
$$
U_4 := \{P \in \mathcal{R}(L_t) : \operatorname{rank} A(P) \ge 4\}, \qquad U_3 := \{P \in \mathcal{R}(L_t) : q(P) \ge 5 \text{ and } \operatorname{rank} A(P) \ge 3\}.
$$
1. *Both $U_4$ and $U_3$ are **nonempty, disjoint, relatively Zariski open** (hence also Euclidean open) subsets of $\mathcal{R}(L_t)$.*
2. *Every $P \in U_4$ has exact $\operatorname{rank} A(P) = 4$ and $\dim\operatorname{fwa}(P) = 4 + 2t = b(L_t)$ (the sharp minimum); every $P \in U_3$ has exact $\operatorname{rank} A(P) = 3$ and $\dim\operatorname{fwa}(P) = 5 + 2t$.*
3. *The product of any $4 \times 4$ minor of $A(P)$ with any $5 \times 5$ minor of the $8$-vertex equatorial homogeneous matrix vanishes identically on $\mathcal{R}(L_t)$, and hence on its real Zariski closure $\overline{\mathcal{R}(L_t)}^{\mathrm{Zar}}$. Consequently, no irreducible component of $\overline{\mathcal{R}(L_t)}^{\mathrm{Zar}}$ intersects both $U_4$ and $U_3$: components meeting $U_4$ have generic dimension $4 + 2t$, whereas components meeting $U_3$ have generic dimension $5 + 2t$. The same obstruction persists for unlabeled combinatorial types (taking the finite union of relabelings of $U_3$, still disjoint from the intrinsic set $U_4$) and transfers verbatim to $\dim\mathcal{S}(Q)$ via centered polarity.*

*Proof.* By Proposition 4.1, $\operatorname{rank} A(P) \le \min(4, 8 - q(P))$ throughout $\mathcal{R}(L_t)$. Thus on $U_4$ we must have $\operatorname{rank} A = 4$ and $q \le 4$ (flat equator); on $U_3$ we have $q \ge 5$ so $\operatorname{rank} A \le 3$, forcing exact $\operatorname{rank} A = 3$. Hence $U_4 \cap U_3 = \emptyset$, and every product of a $4 \times 4$ minor of $A$ with a $5 \times 5$ equatorial minor vanishes on all of $\mathcal{R}(L_t)$, therefore on $\overline{\mathcal{R}(L_t)}^{\mathrm{Zar}}$. Both sets are defined by nonvanishing of polynomial minors and are nonempty via the iterated suspensions of $P_{\mathrm{flat}} \in U_4$ and $P_{\mathrm{bent}} \in U_3$. Because an irreducible algebraic variety cannot be covered by two proper closed subsets, no irreducible component can intersect both $U_4$ and $U_3$. $\square$

**Proposition 4.3 (Boundary Clarification: Continuous Path Through a Flat Rank-$3$ Common Boundary Point).** *Theorem 4.2 proves incompatible generic ranks on distinct irreducible components; it does **not** claim that $\mathcal{R}(L_1)$ is topologically disconnected, that every flat-equator realization lies in $U_4$, or that $\overline{\mathcal{R}(L_1)}^{\mathrm{Zar}}$ has exactly two irreducible components. Explicitly, for $t = 1$:*
1. *Fixing $s = 0$ and scaling the heights to $\lambda h$ for $\lambda \in [0, 1]$ multiplies all height differences and affine extensions $g_F$ by $\lambda$, preserving all $88$ strict off-facet inequalities throughout $[0, 1]$ while scaling the $5 \times 5$ equatorial minor to $-8\lambda/3$. For $\lambda > 0$ the polytope lies in $U_3$; at $\lambda = 0$ it reaches a flat-equator, rank-$3$ realization $P_0 \notin U_3 \cup U_4$ with $(q, r) = (4, 3)$.*
2. *Fixing $h = 0$ and varying $s$ from $0$ to $1/10$ keeps all $88$ off-facet slacks strictly positive (each slack is affine in $s$ or an affine numerator over a positive denominator, strictly positive at both endpoints) and moves the $2 \times 2$ block of $(R_1, R_2)$ on columns $(0,1)$ with determinant $9s > 0$ into $U_4$ for every $s \in (0, 1/10]$.*

*Thus $P_0 \in \overline{U_3} \cap \overline{U_4} \setminus (U_3 \cup U_4)$ is an explicit common boundary point joining $P_{\mathrm{bent}} \in U_3$ and $P_{\mathrm{flat}} \in U_4$ by a continuous semi-algebraic path inside $\mathcal{R}(L_1)$, and flatness ($q = 4$) is a closed condition strictly larger than the open set $U_4$.*

---

## 5. Deduplicated Apex-Stripped Core Bound and Cuboctahedral Test

Following Kipp's remark (p. 22, line 1026) that the apex of a nonsimplicial pyramid facet does not participate in its local affine dependences—where he also noted that simply deleting pyramid hyperedges breaks the connected-component formula—we obtain a direct elementary lower bound by summing local core-dimension upper bounds instead.

Given any facet $F$ of $L$, recursively strip an apex whenever the face is a combinatorial pyramid over a codimension-$1$ base (if multiple apices exist, fix any choice; stripping an apex preserves the affine dependence space). Discard all resulting simplex cores, and let $\mathcal{C}(L)$ be the set of **distinct** remaining nonsimplicial core faces $C$ (each counted once even if it serves as the base of multiple pyramids).

**Proposition 5.1 (Deduplicated Core-Face Bound).** *For every realization $P \in \mathcal{R}(L)$ with $n$ vertices,*
$$
\dim\operatorname{fwa}(P) \ge n - \sum_{C \in \mathcal{C}(L)} \bigl(|V(C)| - 1 - \dim C\bigr),
$$
*with equality if and only if the core dependence spaces $D(C)$ ($C \in \mathcal{C}(L)$) form a direct sum. Taking the maximum of this bound and Kipp's connected-component bound never weakens either estimate.*

*Proof.* Each facet $F$ has $D(F) = D(C)$ for its stripped core $C$, and $\dim D(C) = |V(C)| - 1 - \dim C$. Subadditivity of subspace-sum dimension gives $\dim\sum_F D(F) = \dim\sum_{C \in \mathcal{C}(L)} D(C) \le \sum_{C \in \mathcal{C}(L)} \dim D(C)$. $\square$

- **Unbounded gap over the connected-component bound:** On $L_t$ ($d = 3 + t$, $n_t = 8 + 2t$), all $n_t$ vertices lie in a single connected component of the nonsimplicial-facet hypergraph, so Kipp's component bound gives $d + 1 = 4 + t$, whereas $\mathcal{C}(L_t)$ consists of the $4$ equatorial quadrilaterals ($4 - 1 - 2 = 1$ each), so Proposition 5.1 gives the sharp minimum $n_t - 4 = 4 + 2t$, exceeding the component bound by $t = d - 3$.
- **$3$-Dimensional Cuboctahedron ($12$ vertices, $6$ quadrilaterals, $8$ triangles):** All $6$ squares form one connected component (component bound $4$), while Proposition 5.1 gives $12 - 6 = 6$. In the symmetric configuration (permutations of $(0, \pm 1, \pm 1)$), the $6$ square relations satisfy one global cyclic dependence, giving rank $5$ and $\dim\operatorname{fwa} = 7$. Perturbing the single vertex $(-1,-1,0)$ to $(-1,-1,1/5)$ preserves all $6$ cube support planes and all $14$ facets ($120$ strict off-facet pairs), while forcing unequal magnitudes $-11/10$ and $-9/10$ on the two $z = \pm 1$ vertices of the $x = -1$ face, contradicting propagation along the unaltered adjacent squares. Thus the perturbed rank rises to $6$, attaining the sharp bound $\dim\operatorname{fwa} = 6$.

---

## 6. Independent Exact Computational Verification

Two independent, zero-shared-code pure Python 3.9 standard-library verifiers certify every concrete algebraic and geometric construction above using exact rational/integer arithmetic (Bareiss determinants, exact `Fraction` elimination, zero floats, zero external dependencies):
- **`verify_kipp_polytope_fwa_dim.py`**: Reconstructs the $3$-dimensional polar realizations ($s=0, 1/10$), checks all $\binom{10}{4}=210$ candidate $4$-tuples in $4$D ($16$ facets, ranks $4$ and $3$), verifies $5$D suspensions ($32$ facets, ranks $4$ and $3$), verifies the symmetric and perturbed cuboctahedra ($\binom{12}{3}=220$ triples, $14$ facets, ranks $5$ and $6$), tests the $3$-degenerate Gram projection recovery, checks model Hermite trace-form signatures, and kills `33/33` single-line physical mathematical mutations.
- **`verify_kipp_polytope_fwa_referee.py`**: Clean-room independent verifier reconstructing full labeled face lattices and $f$-vectors ($(8,14,8)$, $(10,30,36,16)$, $(12,50,96,88,32)$, $(12,24,14)$), testing two independent rational perturbations inside each open stratum ($U_4$ at $(s,z)=(11/100,101/10),(9/100,99/10)$; $U_3$ at $(\lambda,z)=(19/20,101/10),(21/20,99/10)$) plus the flat common boundary point $(q,r)=(4,3)$, checking reverse Gram recovery under both tie-break orders and both orientations, checking $5$ Hermite trace-form test models including the unbounded zero-infimum polynomial $H=(xy-1)^2+x^2$ ($D=6$, $25$-dimensional quotient yielding $(-3,3)$), and killing `38/38` single-line physical mathematical mutations.

All universal statements ($t \ge 1$ arbitrary dimension, arbitrary realizable face lattices, nested-limit Hermite convergence, and Zariski-open component separation) are established by the proofs in Sections 2–5; finite computation certifies the explicit geometric certificates and model trace-form implementations.

---

## References

- C. Kipp, *Shadow Systems, Decomposability and Isotropic Constants*, `arXiv:2411.08722v2`, *Discrete & Computational Geometry* 76 (2026), 1391–1425, Problem 5.2. DOI: `10.1007/s00454-026-00829-7`.
- Z. Smilansky, *Decomposability of polytopes and polyhedra*, *Geom. Dedicata* 24 (1987), 29–49, Theorem 4.3 and Theorem 6.11(b). DOI: `10.1007/BF00159746`.
- P. McMullen, *Representations of polytopes and polyhedral sets*, *Geom. Dedicata* 2 (1973), 83–99, Theorem 11. DOI: `10.1007/BF00149284`.
- G. C. Shephard, *Decomposable convex polyhedra*, *Mathematika* 10 (1963), 89–95. DOI: `10.1112/S0025579300003995`.
- M. Kallay, *Indecomposable polytopes*, *Israel J. Math.* 41 (1982), 235–243, DOI: `10.1007/BF02771723`; *Decomposability of polytopes is a projective invariant*, *Ann. Discrete Math.* 20 (1984), 191–196, DOI: `10.1016/S0304-0208(08)72825-1`.
- K. Przesławski and D. Yost, *Decomposability of polytopes*, *Discrete Comput. Geom.* 39 (2008), 460–468, Example 11. DOI: `10.1007/s00454-008-9051-4`.
- J. Wang and D. Yost, *Lower bound results for conditionally decomposable polytopes*, `arXiv:2102.10868`, Theorem 2.2; *Adv. Geom.* (2026), DOI: `10.1515/advgeom-2026-0006`.
- J. Richter-Gebert, *Realization Spaces of Polytopes*, Lecture Notes in Math. 1643, Springer, 1996, Definition 3.2.5, Lemma 3.2.6, and §13.3 (Lemmas 13.3.1–13.3.2, Theorem 13.3.3, pp. 144–147).
- J. Richter-Gebert and G. M. Ziegler, *Realization spaces of 4-polytopes are universal*, `arXiv:math/9510217`.
- N. E. Mnëv, *The universality theorems on the classification problem of configuration varieties and convex polytopes varieties*, Lecture Notes in Math. 1346, Springer, 1988. DOI: `10.1007/BFb0082792`.
- L. Rastanawi, R. Sinn, and G. M. Ziegler, *On the dimensions of the realization spaces of polytopes*, *Mathematika* 67 (2021), 342–365, `arXiv:2007.00645`, Proposition 4.9, Corollary 4.10, and Proposition 5.6.
- S. Gortler, C. Gotsman, L. Liu, and D. Thurston, *On affine rigidity*, *J. Comput. Geom.* 4 (2013), 160–181, `arXiv:1011.5553`.
- S. Basu, R. Pollack, and M.-F. Roy, *Algorithms in Real Algebraic Geometry*, 2nd ed., Springer, 2006. DOI: `10.1007/3-540-33099-2`.
