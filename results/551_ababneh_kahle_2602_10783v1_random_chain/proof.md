# Typical homology of real chain complexes: a path matching criterion

## Abstract

Let a finite sequence of real vector spaces have prescribed dimensions $a_0,\dots,a_n$. We determine which total Betti number occurs almost surely in the Hausdorff-measure model of Ababneh and Kahle (`arXiv:2602.10783v1`): it is the total vertex capacity $\sum_i a_i$ minus twice the minimum weight of a vertex cover of the dimension path, settling in general a constancy conjecture from Ababneh's thesis (Conjecture 4.0.6). Equality with the absolute Euler characteristic $|\chi|$ is characterized by a necessary and sufficient interval Hall criterion. Under the three-term inequalities of Ababneh--Kahle Conjecture 5.1 **including the two zero-extended endpoint inequalities ($a_0\le a_1$ and $a_n\le a_{n-1}$), as in their Theorem 3.3**, equality holds unconditionally through length $n\le 6$ (counting arrows) and fails sharply at length $n=7$, where a sharp family exhibits four highest-dimensional strata; if only interior triples ($0\le i\le n-2$) are imposed, failure occurs already at length $n=3$. We further characterize all maximizing rank sequences by signed interval exchanges and give a dedicated compressed-slope dynamic program finding an optimizer in $O((n+1)^2\log(A+2))$ integer operations (binary-polynomial in the input size, alongside a direct reduction to Minoux's integer separable convex minimum-cost flow), with polynomial-delay enumeration of all optimizers. A classical dimension identity of Cukierman is the starting point.

## 1. Rank strata and energy

Write $0 \leftarrow V_0 \leftarrow \cdots \leftarrow V_n \leftarrow 0$ with $a_i = \dim V_i \ge 0$ (length $n$ counts the arrows). For $1\le i\le n$, edge $i$ joins vertices $i-1$ and $i$ and has rank $r_i$. Set $r_0 = r_{n+1} = 0$. Feasibility means $r_i \ge 0$ is integral and $b_i = a_i - r_i - r_{i+1} \ge 0$ at every vertex $0\le i\le n$; these $b_i$ are the Betti numbers. Indeed, any feasible rank sequence is realized by splitting $V_i = B_i \oplus H_i \oplus L_i$ of dimensions $r_{i+1}, b_i, r_i$ and mapping $L_i$ isomorphically onto $B_{i-1}$ while killing $B_i \oplus H_i$. The vectors $b$ and $r$ determine each other uniquely via $r_0 = 0$ and $r_{i+1} = a_i - b_i - r_i$.

For the stratum $P_r$ of complexes of exact rank sequence $r$, the classical dimension formula and its square form are
$$
d_r = \sum_{i=1}^n r_i(a_i + a_{i-1} - r_{i-1} - r_i),
\qquad
2 d_r = \sum_{i=0}^n (a_i^2 - b_i^2).
\tag{1}
$$
See De Concini and Strickland [DS, Lemma 2.3] for the orbit-closure dimension formula and Cukierman [C, Proposition 3(b)] explicitly for the square identity. Expanding $b_i^2 = (a_i - r_i - r_{i+1})^2$ confirms (1) directly: each edge square and each adjacent cross-product appears twice. Because the unsigned vertex-edge incidence map of a path is injective (starting from $r_0=0$), the real objective $r \mapsto d_r$ is **strictly concave over real ranks**; integral maximizers, however, need not be unique. Thus maximizing $d_r$ is equivalent to minimizing the squared Euclidean Betti norm $\sum_i b_i^2$ for every dimension vector $a$, not merely for equal or paired-equal capacities.

Call a feasible rank $r$ *top* if $d_r = D := \max_s d_s$. Cukierman [C, Propositions 8 and 14] describes the rank-closure order and irreducible components. Explicitly over $\mathbb{R}$, all complexes of rank $r$ form a single orbit of $\prod_{i=0}^n \mathrm{GL}(V_i)$ via the decomposition above. Because $\prod_i \mathrm{GL}(V_i)$ is a real-Zariski open subset of an affine space, it is Zariski irreducible, so its orbit closure is irreducible. Its Euclidean closure equals the union of strata $P_s$ with $s \le r$ componentwise (minors give one inclusion; scaling individual identity entries in the block decomposition to zero yields any smaller rank), which also coincides with the Zariski closure. Thus the irreducible components of the chain variety are the closures of coordinatewise *maximal* feasible ranks. Since a feasible single-edge increment strictly decreases $\sum_i b_i^2$, every top rank is maximal, though not conversely (for $a=(1,2,2,1)$, the maximal rank $(0,2,0)$ has $d=4$, strictly below the exact rank $(1,1,1)$ with $d=5$).

In the Hausdorff-measure probability model of Ababneh and Kahle [AK, §§2.1--2.2], a density $f \ge 0$ is integrated against $\mathcal{H}^D$ on the chain variety with $0 < Z = \int f\,d\mathcal{H}^D < \infty$. Because there are finitely many smooth semialgebraic strata $P_r$ of dimension $d_r$, every stratum with $d_r < D$ has $\mathcal{H}^D$-measure zero, while every top stratum contains nonempty smooth patches of positive $\mathcal{H}^D$-measure (using counting measure when $D=0$). Hence the union of the top strata carries probability $1$. For a Gaussian or any everywhere-positive integrable density, every top stratum carries positive probability (without asserting equal probabilities), and the topological support is the union of the Euclidean closures of the top strata; for a general continuous nonnegative density $f$, a top stratum receives positive mass iff $f$ is positive at some point of it.

## 2. Total homology, minimum vertex cover, and the interval Hall criterion

Put $E = \sum_{i\text{ even}} a_i$, $O = \sum_{i\text{ odd}} a_i$, and $\chi = E - O$. A *vertex cover* of the path $\{0,\dots,n\}$ meets every edge $\{i-1,i\}$; its weight is $a(C) = \sum_{i\in C} a_i$. Denote the minimum weight of a vertex cover by $m$.

**Theorem 1.** Every top rank $r$ satisfies $\sum_{i=1}^n r_i = m$. Its even and odd Betti totals are $E - m$ and $O - m$, respectively, and the almost-sure excess of total homology $\sum_{i=0}^n b_i$ above $|\chi|$ equals
$$
\sum_{i=0}^n b_i - |\chi| = 2\bigl(\min(E, O) - m\bigr).
$$
Moreover, $\sum_i a_i - 2m$ is the minimum total homology over all complexes of dimension vector $a$ (whether random or deterministic).

*Proof.* Direct every path edge from its even endpoint to its odd endpoint, attach a source to each even vertex $i$ and each odd vertex $i$ to a sink via terminal arcs of capacity $a_i$, and give every path edge capacity $1 + \sum_i a_i$. Flow conservation identifies feasible rank vectors $r$ bijectively with integral source-sink flows of value $\sum_{i=1}^n r_i$, with unused terminal capacity equal to $b_i$.

If an integral flow $r$ is not maximum, its residual network contains a simple augmenting path from the source to the sink. Pushing one unit of flow along it alternates $+1, -1, \dots, +1$ along the path edges, decreasing the two endpoint Betti numbers $b_p, b_q \ge 1$ each by $1$ and leaving all interior Betti numbers unchanged. By (1), $2d_r$ increases strictly by $(2b_p - 1) + (2b_q - 1) > 0$. Thus every top rank is a maximum flow.

No minimum cut crosses a path edge of capacity $1 + \sum_i a_i$ (cutting all source arcs costs only $E$). Hence every minimum cut consists of terminal arcs whose incident vertices form a vertex cover $C$, and conversely every vertex cover $C$ defines a cut of value $a(C)$ by placing even vertices of $C$ on the sink side and odd vertices of $C$ on the source side. By the integral max-flow min-cut theorem, the maximum flow value equals $m$. Since each edge rank $r_i$ subtracts $1$ from one even and one odd vertex, every top rank has even Betti total $E - m$ and odd Betti total $O - m$. $\square$

**Attribution and converse remark.** The constancy of the rank sum $\sum_i r_i$ across all highest-dimensional strata was explicitly conjectured in A. Ababneh's doctoral thesis [A, Chapter 4, Conjecture 4.0.6], where the two-arrow case ($n=2$) was proved in [A, Proposition 4.0.7]. Theorem 1 proves Conjecture 4.0.6 for arbitrary length $n$ and arbitrary capacities, and identifies the common value as the minimum vertex-cover weight $m$. Note that the **converse of the flow step is false**: a maximum flow need not be a top rank. For instance, at $a = (2, 2, 2)$, both $r = (2, 0)$ (with $b = (0, 0, 2)$, squared energy $4$) and $r = (1, 1)$ (with $b = (1, 0, 1)$, squared energy $2$) attain the maximum flow value $m = 2$, yet only $(1, 1)$ is top.

The minimum cover weight $m$ is computed in $O(n)$ integer operations (including zero capacities) via the two-state recurrence starting at $(u, v) = (0, a_0)$ and updating $(u, v) \mapsto (v,\; a_i + \min(u, v))$ for $i = 1, \dots, n$, returning $\min(u, v)$.

**Corollary 2 (Interval Hall criterion).** Let $P \in \{\text{even}, \text{odd}\}$ be a parity shore of smaller total capacity (either shore if $E = O$). The following are equivalent:
1. Almost surely $\sum_{i=0}^n b_i = |\chi|$.
2. There exists a chain complex of dimensions $a$ attaining $\sum_{i=0}^n b_i = |\chi|$.
3. For every consecutive same-parity block $B = \{p, p+2, \dots, q\} \subseteq P$,
$$
\sum_{i\in B} a_i \le \sum_{j\in N(B)} a_j,
\qquad
N(B) = \{p-1, p+1, \dots, q+1\} \cap \{0, \dots, n\}.
\tag{2}
$$

*Proof.* Both (1) and (2) are equivalent to $m = a(P)$. If $m = a(P)$, any subset $S \subseteq P$ satisfies $a(S) \le a(N(S))$ since $(P\setminus S)\cup N(S)$ is a vertex cover. Conversely, given any cover $C$, setting $S = P\setminus C$ yields $N(S) \subseteq C\setminus P$, so weighted Hall for $S$ implies $a(C) \ge a(P)$. Decomposing $S$ into maximal step-$2$ blocks gives blocks with pairwise disjoint neighborhoods, so the block inequalities (2) imply Hall for every $S \subseteq P$. $\square$

When $\chi = 0$, this recovers the classical exactness criterion ($b = 0$ uniquely fixes $r_{j+1} = \sum_{i=0}^j (-1)^{j-i} a_i \ge 0$ with $r_{n+1}=0$, giving the unique top rank when feasible; cf. [C, Proposition 1 and §1.6]).

## 3. Exact failure thresholds for Conjecture 5.1 ($n=7$ vs. $n=3$)

In [AK, §5, p. 13], Conjecture 5.1 states $a_i + a_{i+2} \ge a_{i+1}$ *"for every $i$"* without explicitly printing the endpoint inequalities or index range in the displayed conjecture sentence, while the immediately preceding sentence introduces it as the arbitrary-length analogue of [AK, Theorem 3.3, p. 3], which explicitly lists $i = -1, 0, 1, 2$ with $a_{-1} = a_4 = 0$ (after motivating these endpoint conditions via the example $(2,1,1,2)$). We therefore record both mathematically distinct conventions cleanly:
* **Zero-extended (endpoint-included) convention:** Set $a_{-1} = a_{n+1} = 0$ and require $a_i \le a_{i-1} + a_{i+1}$ for all $0 \le i \le n$ (in particular, the endpoint inequalities $a_0 \le a_1$ and $a_n \le a_{n-1}$ for $n \ge 1$).
* **Interior-only convention:** Require $a_{i+1} \le a_i + a_{i+2}$ solely for interior triples $0 \le i \le n-2$.

**Theorem 3.**
1. Under the **zero-extended** local inequalities ($a_i \le a_{i-1} + a_{i+1}$ for all $0 \le i \le n$ with $a_{-1}=a_{n+1}=0$), $\sum_i b_i = |\chi|$ holds almost surely for every nonnegative integer dimension vector of length **$n \le 6$**. Length **$n = 7$** is sharp.
2. Under the **interior-only** local inequalities ($0 \le i \le n-2$), the equality holds for $n \le 2$ (without any inequalities) and fails sharply at length **$n = 3$** via [AK]'s own example $a = (2, 1, 1, 2)$, whose unique top rank is $(1, 0, 1)$ with $\sum b_i = 2 > 0 = |\chi|$.

*Proof of (1) for $n \le 6$.* Suppose $m < \min(E, O)$ and let $C$ be a minimum vertex cover. On each parity shore $P \in \{\text{even}, \text{odd}\}$, set $S_P = P \setminus C$. Then
$$
a(S_P) = a(P) - a(P\cap C) > m - a(P\cap C) = a(C\setminus P) \ge a(N(S_P)).
$$
The two closed neighborhoods $S_{\text{even}} \cup N(S_{\text{even}})$ and $S_{\text{odd}} \cup N(S_{\text{odd}})$ are **pairwise disjoint**: neither unselected set can meet the other's neighbors (since $C$ is a cover), and the two neighbor sets lie in opposite parities. By the zero-extended hypothesis $a_i \le a(N(\{i\}))$ at every vertex $0 \le i \le n$, neither strictly deficient set $S_P$ can be empty or a singleton, so $|S_P| \ge 2$ on both shores. On a path of at least four vertices, any two distinct same-parity vertices have at least two distinct neighbors in total (a single common neighbor would force both to be degree-$1$ endpoints of a $3$-vertex path). Hence each closed neighborhood contains at least $2 + 2 = 4$ vertices, forcing $n + 1 \ge 8$, i.e. $n \ge 7$. On paths of at most $3$ vertices ($n \le 2$), the bipartite graph between nonempty shores is complete bipartite, so the smaller shore is always saturable with no hypotheses at all. This holds for all nonnegative capacities (including zeros) without any height bound. $\square$

(Note that the short-length theorem does not imply uniqueness of the top stratum: e.g., $a=(1,1,1)$ has two top ranks $(0,1)$ and $(1,0)$.)

**Sharp length-$7$ family and complete classification of its top strata.** For every integer $k \ge 1$, take length $n = 7$ and
$$
a = k(1, 1, 2, 1, 1, 2, 1, 1).
$$
Here $E = O = 5k$ ($\chi = 0$), and every zero-extended inequality $a_i \le a_{i-1} + a_{i+1}$ holds. The even block $\{0, 2\}$ has demand $3k$ against neighborhood $\{1, 3\}$ of capacity $2k$, and the odd block $\{5, 7\}$ has demand $3k$ against neighborhood $\{4, 6\}$ of capacity $2k$. Hence $b_0 + b_2 \ge k$ and $b_5 + b_7 \ge k$ for *every* complex of dimension vector $a$, giving $\sum_i b_i \ge 2k > 0 = |\chi|$ deterministically. Setting $L = \lfloor k/2 \rfloor$ and $U = \lceil k/2 \rceil$, minimizing $b_0^2 + b_2^2$ subject to $b_0 + b_2 \ge k$ gives $L^2 + U^2$ (attained iff $\{b_0, b_2\} = \{L, U\}$), and similarly for $\{b_5, b_7\}$. All remaining Betti numbers vanish simultaneously on the explicit feasible ranks
$$
r = (k - u,\; u,\; k,\; 0,\; k,\; v,\; k - v),
\qquad
b = (u,\; 0,\; k - u,\; 0,\; 0,\; k - v,\; 0,\; v),
\qquad
u, v \in \{L, U\}.
\tag{3}
$$
Equality forces precisely these $b$'s and hence (by recursion) precisely these $r$'s. Thus $m = 4k$, $D = 7k^2 - L^2 - U^2$, the almost-sure total Betti number is $2k$, and the number of top strata is $1$ for even $k$ and **$4$** for odd $k$. At $k = 1$, the four top strata all have dimension $D = 6$ (ambient space dimension $11$, linearized constraint Jacobian rank $5$, tangent and $\prod \mathrm{GL}(V_i)$-orbit dimension $6$):

| Top rank $r$ ($k=1$) | Degrees with $b_i = 1$ |
| :-- | :-- |
| $(0, 1, 1, 0, 1, 0, 1)$ | $0, 5$ |
| $(0, 1, 1, 0, 1, 1, 0)$ | $0, 7$ |
| $(1, 0, 1, 0, 1, 0, 1)$ | $2, 5$ |
| $(1, 0, 1, 0, 1, 1, 0)$ | $2, 7$ |

Appending $n - 7$ zeros extends the exact same unbounded-in-$k$ excess to every $n \ge 7$. Appending ones instead yields strictly positive dimensions for every $n \ge 8$ with excess at least $2(k-1)$ (the first block deficit stays $k$ while the second loses at most $1$ to vertex $8$). Concatenating $t$ copies of the $k=1$ vector separated by single zeros produces length $9t-2$ with uniformly bounded capacities $\le 2$, $\chi = 0$, and almost-sure excess $2t$.

## 4. Characterization of all top strata by signed interval exchanges

Given a feasible rank $r$, a *unit interval change* shifts the first edge of a nonempty contiguous edge interval by $\pm 1$ and alternates signs along the interval. It is feasible at $r$ iff every decreased edge satisfies $r_i \ge 1$ and every endpoint vertex incident to an edge increase satisfies $b_v \ge 1$. All interior Betti numbers remain unchanged; at the two endpoints $p, q$ with incident signs $\sigma, \tau \in \{+1, -1\}$ (note that even a single edge has two distinct endpoints), the change in squared energy $\sum_i b_i^2$ is
$$
\Delta = 2 - 2(\sigma b_p + \tau b_q).
\tag{4}
$$

**Theorem 4.** A feasible rank $r$ is top if and only if every feasible unit interval change at $r$ has $\Delta \ge 0$. A top rank $r$ is the unique top rank if and only if no feasible unit interval change at $r$ has $\Delta = 0$. Equivalently, $r$ is top iff it admits neither an augmenting interval between positive opposite-parity deficits nor a feasible transfer of one unit of deficit between two same-parity vertices differing by at least $2$; neutral transfers occur precisely when same-parity deficits differ by $1$.

*Proof.* For any feasible competitor $s$, place $|s_i - r_i|$ signed unit copies on edge $i$ with sign $\operatorname{sgn}(s_i - r_i)$. At each internal vertex, greedily pair opposite-sign copies from its two incident edges until one sign is exhausted. Because each pairing enters a vertex on one edge and exits on the other, every connected component is a monotone alternating path with no cycles or reversals, and all unpaired incidences at any vertex share the same sign. Every component is therefore a unit interval change already feasible at $r$ (each minus edge has $r_i \ge 1$, and any endpoint receiving a net increase has $b_v \ge 1$ since $s$ is feasible). At a vertex receiving $h$ net unit changes (all in the same direction), the true change in $b_v^2$ exceeds the sum of the $|h|$ individual first-step changes evaluated at $r$ by $|h|(|h|-1) \ge 0$. Hence the total energy difference $E(s) - E(r)$ is at least the sum of the $\Delta$-values of all components, establishing global optimality. If $s \neq r$ ties an optimum, every component must satisfy $\Delta = 0$; conversely any feasible neutral move yields a second optimum. $\square$

Testing optimality or uniqueness of a candidate rank $r$ takes $O(n^2)$ integer operations: for each left edge and initial sign, scan rightward until hitting an edge that cannot be decremented (skipping candidate right endpoints lacking slack without halting the scan).

## 5. Computing optimizers in binary-polynomial time

A naive layered dynamic program over integer ranks takes $O(n(A+1)^2)$ operations, where $A = \max_i a_i$. Notice first that by Theorem 1, once the maximum flow value $m$ is fixed, finding a top rank reduces directly to an **integer separable convex minimum-cost flow** on the path network of Section 2 (assigning convex quadratic cost $(a_i - x_i)^2$ to each terminal arc of capacity $a_i$ and zero cost to each path edge). By the classical result of Minoux [M, pp. 237--239], the *existence* of a binary-polynomial integer algorithm follows immediately from general separable convex flow theory.

Here we give a self-contained, path-specific **compressed-slope dynamic program** with explicit integer operation and bit-length bounds, plus polynomial-delay enumeration of all top ranks. Let $F_{-1}(0) = 0$ and $F_{-1}(q) = +\infty$ for $q \neq 0$. After processing vertex $i$, let $F_i(q)$ ($0 \le q \le a_i$) be the minimum accumulated $\sum_{j=0}^i b_j^2$ with outgoing rank $r_{i+1} = q$:
$$
H_i(y) = \min_{0 \le p \le y} \{ F_{i-1}(p) + (y - p)^2 \},
\qquad
F_i(q) = H_i(a_i - q).
$$
The minimum energy is $F_n(0)$. By discrete convexity, the first differences (slopes) of $F_{i-1}$ are nondecreasing, and the slopes of $H_i$ are the sorted multiset merge of the slopes of $F_{i-1}$ with the odd integers $1, 3, 5, \dots$ (taking the cheapest $y$ merged slopes always selects prefixes of both lists). Truncating to the first $a_i$ slopes, reversing, and negating yields the sorted slopes of $F_i$, with $F_i(0)$ equal to $F_{i-1}(0)$ plus the sum of those $a_i$ truncated slopes (including $a_i = 0$).

Represent the sorted slopes as a multiset union of step-$2$ arithmetic progressions $(\ell, z) \leftrightarrow \{\ell, \ell+2, \dots, \ell+2(z-1)\}$. Vertex $i$ appends one new progression $(1, a_i)$; truncating by cardinality retains a prefix of each progression, and negated reversal preserves step $2$. At stage $i$ there are at most $i+1$ progressions, all entries bounded in absolute value by $2A+1$. The count of elements $\le c$ in $(\ell, z)$ is $\max(0, \min(z, \lfloor (c-\ell)/2 \rfloor + 1))$, and the sum of its first $s$ entries is $s(\ell + s - 1)$. Binary search over integer cutoffs $c$ finds the cheapest prefix of any cardinality in $O((i+1)\log(A+2))$ exact integer operations without floating-point arithmetic. Storing the progression list at each stage requires $O((n+1)^2)$ integer words of $O(\log(n+2) + \log(A+2))$ bits. In backtracking from $(i, q)$, count how many old slopes lie in a cheapest prefix of length $a_i - q$ to recover $p = r_i$; because the new odd progression contributes at most one copy of the cutoff $c$, at most two distinct optimal predecessors $p$ exist at each step, and every admissible $p$ extends back to $r_0 = 0$ with no dead branches. Thus one top rank is constructed in **$O((n+1)^2 \log(A+2))$ integer operations**, and depth-first backtracking enumerates all top ranks with polynomial delay per solution (of course, the total count of top strata can be exponential in $n$).

## References and attributions

- [AK] A. Ababneh and M. Kahle, *Random chain complexes of real vector spaces*, arXiv:2602.10783v1 (11 February 2026), §§2--5, Theorem 3.3, Conjecture 5.1.
- [A] A. Ababneh, *Random Chain Complexes*, Ph.D. dissertation, The Ohio State University (2022), OhioLINK ETD `osu165023205269024`, Chapter 3 (Propositions 3.3.10--3.3.11) and Chapter 4 (Conjecture 4.0.6, Proposition 4.0.7).
- [DS] C. De Concini and E. Strickland, *On the variety of complexes*, Adv. Math. **41** (1981), 57--77, DOI `10.1016/S0001-8708(81)80004-7`, Lemma 2.3. See also G. Kempf, *Bull. AMS* **81** (1975), and C. Musili--C. S. Seshadri (1983).
- [C] F. Cukierman, *Varieties of complexes and foliations*, J. Singularities **9** (2014), 56--67, Propositions 1, 3(b), 8, 14 and §1.6.
- [KZ] M. Kahle (question) and G. Zaimi (answer), *What is the dimension of the variety of chain complexes?*, MathOverflow `440731` (February 2023) (nonuniqueness and paired-equal capacity analysis via squared increments and Newton polygons).
- [M] M. Minoux, *Solving integer minimum cost flows with separable convex cost objective polynomially*, Math. Program. Study **26** (1986), 237--239, DOI `10.1007/BFb0121104`.
