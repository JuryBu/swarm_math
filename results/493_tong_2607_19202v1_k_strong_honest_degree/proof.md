# Degree One for Higher-Arity Strong Honest Definitions

## Abstract

We settle Problem 4.11 (`\label{qndegrees}`) of M. Tong (arXiv:2607.19202v1; earlier Problem 5.4.11 of Tong's 2025 PhD thesis) on whether the degree of a $k$-strong honest definition can always be reduced to one. Without the NIP assumption, the answer is negative: a degree-one scheme yields a uniform trace decoder over every finite scalar parameter set of size at least two, forcing the formula to be NIP. In the theory of the countable random graph—a complete strongly $2$-distal theory—the ternary formula $\varphi(x_1, x_2; y) = E(x_1, x_2) \land E(x_1, y)$, essential in every free variable, shatters arbitrarily large parameter sets and therefore admits no degree-one scheme, yet possesses a $2$-strong honest definition of exact minimal degree two. Conversely, for any NIP theory $T$, every formula admitting a finite-degree $k$-strong honest definition admits a degree-one scheme (which is minimal whenever $T$ has a model with at least two elements, or under the convention that degrees are positive). The positive theorem is proved by synchronizing the individual face predicates via their uniformly definable traces on finite sets (UDTFS), rather than attempting to decode only the target formula. As a corollary, for every fixed $k \ge 1$, a complete theory is NIP and strongly $k$-distal if and only if every $k$-partitioned formula admits a degree-one $k$-strong honest definition. We also record a strict-threshold repair for the Matoušek transversal step in [1, Fact 4.13 / Lemma 4.14], note that every formula in the random graph admits a finite-degree scheme for $k \ge 2$, and isolate a combinatorial tournament obstruction explaining why Problem 4.15 (uniform existence without NIP) and Problem 5.16 remain open.

## 1. The Degree Question and Main Theorem

Let $T$ be a complete first-order theory, let $x = (x_1, \ldots, x_k)$ be a $k$-tuple of variable blocks ($k \ge 1$), and let $\varphi(x; y)$ be a formula. Following [1], a parameter set $B \subseteq M \models T$ is a set of elements (scalars), so a parameter for $y$ ranges over $B^{|y|}$, and every witness tuple drawn from $B$ has all its scalar coordinates in $B$.

Write $x_{-i}$ for the list obtained from $x$ by omitting block $x_i$. A witness scheme consists of formulas $H(x; z_0)$ and $P_i(x_{-i}, y; z_i)$ for $1 \le i \le k$. Set
$$
C(x, b; c) := H(x; c_0) \land \bigwedge_{i=1}^k P_i(x_{-i}, b; c_i),
$$
where $c = (c_0, c_1, \ldots, c_k)$. The scheme has *degree* $N \in \mathbb{N}$ for $\varphi$ if, for every model $M \models T$, every finite scalar subset $B \subseteq M$ with $|B| \ge 2$, and every $a \in M^x$, there exist $N$ parameter lists $c^1, \ldots, c^N$ with coordinates in $B$ such that for each $b \in B^{|y|}$ there is an index $j \in \{1, \ldots, N\}$ satisfying
$$
C(a, b; c^j) \quad\text{and}\quad \forall x'\,\bigl[C(x', b; c^j) \to (\varphi(x'; b) \leftrightarrow \varphi(a; b))\bigr]. \tag{1}
$$
The formulas and all variable arities are fixed prior to choosing $M, B, a$. This is [1, Definition 4.9] (`\label{defnkSHDlegit}`). Notice that if $T$ admits only one-element models, no set $B \subseteq M$ satisfies $|B| \ge 2$ and (1) holds vacuously even for $N = 0$; whenever $T$ has a model with at least two elements (or when degrees are taken in $\mathbb{N}^+$ by convention), any degree must satisfy $N \ge 1$.

The case $k = 1$ was already observed in [1] immediately prior to Problem 4.11 to collapse to degree one. Our main result settles [1, Problem 4.11] (`\label{qndegrees}`, previously [4, Problem 5.4.11]) for all higher arities; the adjoining Problem 4.15 (`\label{qnnoNIP1}`) asks a different question about removing NIP from the existence equivalence [1, Theorem 4.12].

**Theorem 1.** For $k = 2$, there exists a complete strongly $2$-distal theory and a formula $\varphi(x_1, x_2; y)$, essential in all three free variables, whose least degree of a $2$-strong honest definition is two (and by adding dummy object blocks, no degree-one reduction holds for any $k \ge 2$). In contrast, if $T$ is NIP, every formula admitting a finite-degree $k$-strong honest definition admits a degree-one scheme. This degree is minimal whenever $T$ has a model with at least two elements (or when degrees are, by convention, positive).

## 2. Trace Decoding and the Degree-One Obstruction

**Lemma 2 (Trace Decoding).** Suppose $\varphi(x; y)$ admits a degree-one $k$-strong honest definition scheme with a total of $t = \sum_{i=0}^k |z_i|$ scalar witness coordinates. For every model $M \models T$ and every finite scalar set $B \subseteq M$ with $|B| \ge 2$, at most $|B|^t$ distinct traces of $\varphi(a; y)$ on $B^{|y|}$ are realized as $a$ varies over $M^x$. In particular, $\varphi(x; y)$ is NIP.

*Proof.* Define the single parameter-free formula
$$
D(y; c) := \exists x'\,\bigl[C(x', y; c) \land \varphi(x'; y)\bigr],
$$
where $x'$ is a fresh tuple of variables of the same sort and length as $x$. Given $M \models T$, a finite $B \subseteq M$ with $|B| \ge 2$, and $a \in M^x$, let $c \in B^t$ be the unique witness list supplied by (1) for $N = 1$. For any $b \in B^{|y|}$:
- if $M \models \varphi(a; b)$, then $x' = a$ satisfies $C(a, b; c) \land \varphi(a; b)$, hence $M \models D(b; c)$;
- if $M \models \neg\varphi(a; b)$, then (1) guarantees that every $x'$ satisfying $C(x', b; c)$ also satisfies $\neg\varphi(x'; b)$, so $M \models \neg D(b; c)$.

Thus the single parameter tuple $c \in B^t$ decodes the entire trace $\{b \in B^{|y|} : M \models \varphi(a; b)\}$ via $D(y; c)$. Counting tuples in $B^t$ yields at most $|B|^t$ distinct traces on $B^{|y|}$, including when $t = 0$ (where $B^0$ has a single empty tuple).

To deduce that $\varphi(x; y)$ is NIP, note first that if $|y| = 0$ or if $M$ has only one element, no arbitrarily large shattered set of parameter tuples can exist. Otherwise, suppose $n$ tuples in $M^{|y|}$ are shattered by $\varphi(x; y)$. Let $B \subseteq M$ be the set of all scalar coordinates occurring in those $n$ tuples, padded with one extra element of $M$ if necessary so that $|B| \ge 2$; then $|B| \le \max(2, |y|n)$. Distinct subsets of the shattered $n$-tuple set induce distinct traces on $B^{|y|}$, forcing $2^n \le \max(2, |y|n)^t$. For fixed $t$ and $|y|$, this fails for all sufficiently large $n$. Hence $\varphi(x; y)$ has finite VC-dimension, i.e., is NIP. $\square$

The proof imposes no restriction on quantifiers or witness arities inside $C$. When $N > 1$, existentially quantifying over the branch index $j \in \{1, \ldots, N\}$ fails to decode the trace: an unselected cell $C(\cdot, b; c^{j'})$ need not contain $a$ and may contain points of the opposite $\varphi$-truth value.

## 3. A Complete Strongly $2$-Distal Example of Exact Minimal Degree Two

Let $T_{\mathrm{RG}}$ be the complete theory of the countable random graph in the language $\{E\}$ of a symmetric irreflexive binary relation. The only feature needed for the lower bound is the extension property: for any disjoint finite vertex sets $U, V$, there is a vertex $u \notin U \cup V$ adjacent to every member of $U$ and to no member of $V$. Concretely, one may realize a model on $\mathbb{N}$ by declaring $i < j$ adjacent whenever the $i$-th binary digit of $j$ equals $1$; setting the binary digits at $U \cup V$ as prescribed together with one strictly higher digit produces the desired fresh vertex.

Consider the ternary formula ($k = 2$, $|x_1| = |x_2| = |y| = 1$)
$$
\varphi(x_1, x_2; y) := E(x_1, x_2) \land E(x_1, y).
$$

**Degree $\le 2$ (holds in every graph).** Set $P_1(x_2, y; ()) := \top$,
$$
H(x_1, x_2; p, q) := \bigl[E(x_1, x_2) \leftrightarrow p = q\bigr], \qquad
P_2(x_1, y; r, s) := \bigl[E(x_1, y) \leftrightarrow r = s\bigr].
$$
Note that $H$ omits $y$, $P_1$ omits $x_1$, and $P_2$ omits $x_2$, matching the arity rules of [1, Definition 4.9]. Given any graph $G$, any finite $B \subseteq G$ with $|B| \ge 2$, and any $a = (a_1, a_2) \in G^2$, pick two distinct elements $u, v \in B$, and encode truth by $\kappa(1) := (u, u)$ and falsity by $\kappa(0) := (u, v)$. Define two witness lists ($\ell \in \{0, 1\}$):
$$
c^{(\ell)} := \bigl(c_0^{(\ell)}, c_1^{(\ell)}, c_2^{(\ell)}\bigr) = \bigl(\kappa(E(a_1, a_2)),\ (),\ \kappa(\ell)\bigr).
$$
All witness coordinates belong to $B$ and are chosen before $b \in B$ is revealed. For any $b \in B$, choose $\ell \in \{0, 1\}$ matching the truth value of $E(a_1, b)$. Then $C(a, b; c^{(\ell)})$ holds, and for every $x' = (x'_1, x'_2)$ satisfying $C(x', b; c^{(\ell)})$, both $E(x'_1, x'_2) \leftrightarrow E(a_1, a_2)$ and $E(x'_1, b) \leftrightarrow E(a_1, b)$ hold, whence $\varphi(x'; b) \leftrightarrow \varphi(a; b)$. This covers all coincidences among $a_1, a_2, b, u, v$ and all induced subgraphs on $B$.

**Degree $> 1$ (no degree-one scheme).** Fix $n \ge 2$, a set $B$ of $n$ distinct vertices in a model $M \models T_{\mathrm{RG}}$, and a vertex $w \notin B$. For every subset $S \subseteq B$, apply the extension property with $U = S \cup \{w\}$ and $V = B \setminus S$ to obtain a vertex $u_S$ adjacent to $w$ and to $S$ and nonadjacent to $B \setminus S$. Putting $a = (u_S, w)$ gives $E(a_1, a_2) = \top$ and trace $\{b \in B : M \models \varphi(a; b)\} = S$. Thus all $2^n$ subsets of $B$ occur as traces. By Lemma 2, any degree-one scheme with $t$ witness coordinates would force $2^n \le n^t$ for all $n \ge 2$, a contradiction.

**Essentiality and strong $2$-distality.** All three free variables $x_1, x_2, y$ are semantically essential: fixing $x_1$ and an adjacent $y$ (respectively $x_2$), varying $x_2$ (respectively $y$) between a neighbor and a non-neighbor of $x_1$ flips $\varphi$; fixing distinct $x_2, y$, extension produces choices of $x_1$ adjacent to both and adjacent to at most one. Moreover, the extension axioms eliminate quantifiers in $\{E\}$: when eliminating $\exists z$ from a conjunction of literals, first substitute any forced equality $z = t$ (eliminating contradictions and self-loops $E(z, z)$); otherwise the required adjacencies and nonadjacencies to the remaining free variables are jointly realizable by a fresh vertex precisely when they respect equality and irreflexivity among those variables, which is quantifier-free. Disjunctive normal form and induction complete quantifier elimination. Consequently $T_{\mathrm{RG}}$ is binary, hence strongly $2$-distal by [1, Fact 3.5]. Adding $k - 2$ dummy object blocks extends the degree-two obstruction to all $k \ge 2$.

## 4. Degree-One Reduction in NIP Theories via Face-Trace Synchronization

A formula $Q(v; y)$ has *uniformly definable traces on finite sets* (UDTFS) if there exists a fixed formula $D_Q(y; w)$, where $w$ is a tuple of $m$ copies of $y$, such that for every $M \models T$, every finite set $A \subseteq M^{|y|}$ with $|A| \ge 2$, and every $v \in M^{|v|}$, there exists $d \in A^m$ satisfying
$$
\forall b \in A\,\bigl[Q(v; b) \leftrightarrow D_Q(b; d)\bigr].
$$
The theory-level NIP case of UDTFS is due to Chernikov and Simon [5, Theorem 15]; we use the formula-level formulation of Eshel and Kaplan [2, Definition 4 and Theorem 14 (1) $\Leftrightarrow$ (4)], which supplies a single defining formula $D_Q$ for any NIP formula $Q(v; y)$.

**Proposition 3 (Face-Trace Synchronization Criterion).** Suppose $\varphi(x; y)$ admits a finite-degree $k$-strong honest definition scheme $(H, P_1, \ldots, P_k)$ of degree $N \ge 1$ in which every face predicate $P_i$, partitioned as $Q_i((x_{-i}, z_i); y) := P_i(x_{-i}, y; z_i)$, has UDTFS. Then $\varphi(x; y)$ admits a degree-one $k$-strong honest definition scheme. No UDTFS or NIP assumption on $H$ is required.

*Proof.* First handle the degenerate case $|y| = 0$: for any finite $B \subseteq M$ with $|B| \ge 2$ and distinct $u, v \in B$, setting $H'(x; p, q) := [\varphi(x) \leftrightarrow p = q]$ and $P'_i := \top$ yields a degree-one scheme directly.

Assume now $|y| \ge 1$. Fix $M \models T$, a finite scalar set $B \subseteq M$ with $|B| \ge 2$, and $a \in M^x$, and let $c^1, \ldots, c^N$ be witnesses to (1). Write $A := B^{|y|}$; since $|B| \ge 2$ and $|y| \ge 1$, we have $|A| = |B|^{|y|} \ge 2$. Because $A$ is nonempty, at least one branch $j_0 \in \{1, \ldots, N\}$ witnesses (1) for some $b \in A$, and hence satisfies $M \models H(a; c^{j_0}_0)$. Any branch $j$ with $M \models \neg H(a; c^j_0)$ cannot witness (1) for any $b \in A$; replacing its entire parameter list $c^j$ with $c^{j_0}$ preserves (1) for every $b \in A$ while ensuring that $M \models H(a; c^j_0)$ for all $j = 1, \ldots, N$. (This full-face conjunction idea builds on [1, Remark 4.5], attributed there to Mira Tartarotti.) Define the new full face
$$
H'(x; c^1_0, \ldots, c^N_0) := \bigwedge_{j=1}^N H(x; c^j_0),
$$
which has fixed witness arity $N |z_0|$ and satisfies $M \models H'(a; c^1_0, \ldots, c^N_0)$.

For each $i \in \{1, \ldots, k\}$, let $D_i(y; w_i)$ be the fixed UDTFS formula for $Q_i((x_{-i}, z_i); y) = P_i(x_{-i}, y; z_i)$, where $w_i$ consists of $m_i$ tuples of length $|y|$. For each $j \in \{1, \ldots, N\}$, applying UDTFS to $A = B^{|y|}$ and the object tuple $(a_{-i}, c^j_i)$ produces a sample tuple $d^j_i \in A^{m_i}$ (whose $|y| m_i$ flattened scalar coordinates all lie in $B$) such that
$$
\forall b \in A\,\bigl[P_i(a_{-i}, b; c^j_i) \leftrightarrow D_i(b; d^j_i)\bigr].
$$
Define the new $i$-th face predicate (of fixed witness arity $N(|z_i| + |y| m_i)$) by
$$
P'_i\bigl(x_{-i}, y; (c^j_i, d^j_i)_{j=1}^N\bigr) := \bigwedge_{j=1}^N \Bigl[P_i(x_{-i}, y; c^j_i) \leftrightarrow D_i(y; d^j_i)\Bigr].
$$
All formulas $(H', P'_1, \ldots, P'_k)$ and their arities are fixed independently of $M, B, a$, and all new witness coordinates belong to $B$. Write $C'(x, b; c')$ for the resulting degree-one cell.

Clearly $M \models C'(a, b; c')$ for every $b \in A$, because $H'(a)$ holds and $P_i(a_{-i}, b; c^j_i) \leftrightarrow D_i(b; d^j_i)$ holds for every $i$ and $j$. Now fix an arbitrary $b \in A$, and let $j_b \in \{1, \ldots, N\}$ be a single index witnessing (1) for this $b$ in the pruned old scheme. In particular, $M \models P_i(a_{-i}, b; c^{j_b}_i)$ for every $i = 1, \ldots, k$, hence $M \models D_i(b; d^{j_b}_i)$ for every $i = 1, \ldots, k$. Therefore, for any $x' \in M^x$ satisfying $C'(x', b; c')$:
1. $M \models H'(x'; c^1_0, \ldots, c^N_0)$ implies $M \models H(x'; c^{j_b}_0)$;
2. for each $i$, the $j_b$-th conjunct of $P'_i$ together with $M \models D_i(b; d^{j_b}_i)$ forces $M \models P_i(x'_{-i}, b; c^{j_b}_i)$.

Thus $x'$ satisfies $C(x', b; c^{j_b})$ for the *same* synchronized index $j_b$ across all faces, so (1) yields $\varphi(x'; b) \leftrightarrow \varphi(a; b)$. This holds for every $b \in A$, establishing degree one. $\square$

If $T$ is NIP, every face predicate $P_i$ (in any variable partition) is NIP, so [2, Theorem 14] supplies UDTFS for every $Q_i$, and Proposition 3 completes the proof of Theorem 1.

## 5. Strong Distality, Transversal Repair, and Scope Boundaries

**Corollary 4.** For any fixed $k \ge 1$ and any complete theory $T$, the following are equivalent:
1. every formula $\varphi(x_1, \ldots, x_k; y)$ admits a degree-one $k$-strong honest definition;
2. $T$ is NIP and strongly $k$-distal.

*Proof.* Assuming (1), any formula $\psi(x_1; y)$ can be padded with $k - 1$ dummy object blocks; Lemma 2 then implies that $\psi$ is NIP, so $T$ is NIP. Moreover, finite-degree uniform $k$-strong honest definitions imply strong $k$-distality without NIP via [1, Theorem 4.4 and the proof of Theorem 4.12]. Conversely, assuming (2), [1, Theorem 4.12] yields a finite-degree $k$-strong honest definition for every $k$-partitioned formula, and Proposition 3 reduces its degree to one. $\square$

**Repair of the transversal threshold in [1, Fact 4.13 / Lemma 4.14].** In [1], the deduction of finite-degree schemes in Theorem 4.12 invokes a $(p, q)$-transversal theorem with the printed condition $\mathrm{VC}^* \le q$ in [1, Fact 4.13]. That non-strict inequality is insufficient: $n$ pairwise disjoint singleton sets have dual VC-dimension $1$ and satisfy the $(1, 1)$-property yet have transversal number $n$ (a discrepancy also noted in public reading notes on [1]). The step is repaired directly using Matoušek's theorem [3, Theorem 4], which requires dual shatter function $\pi^*(m) = o(m^q)$. In [1, Lemma 4.14], for $|y| > 0$ and each $(\Psi, N)$, one sets $v := \mathrm{VC}^*(\theta_{\Psi, N})$, $q := v + 1$, and $m_{\Psi, N} := |y| q$. Any at most $q$ tuples in $B^{|y|}$ have scalar support of size at most $|y| q$, so compactness supplies a common witness for every subfamily of size at most $q$. Since $\pi^*(m) \le \sum_{i=0}^v \binom{m}{i} = O(m^v) = o(m^q)$ uniformly across all models and finite $B$ (and any disjoint union of hypothetical counterexample families of unbounded transversal numbers preserves the same $O(m^v)$ dual growth for $v \ge 1$, while $v = 0$ is trivial), [3, Theorem 4] produces a uniformly bounded hitting set in $B^{eN}$ (subfamilies of size $< q$ already have a single common witness).

**Every formula in the random graph has finite degree; Problem 4.15 remains open.** Theorem 1 does not resolve [1, Problem 4.15] (whether NIP can be dropped from the *finite-degree* existence equivalence in [1, Theorem 4.12]), nor [1, Problem 5.16]. Indeed, whenever $\varphi(x_1, \ldots, x_k; y)$ is a Boolean combination of $s$ formulas $\theta_1, \ldots, \theta_s$ each omitting at least one block among $x_1, \ldots, x_k, y$, assigning each $\theta_r$ to a face missing one of its omitted blocks and listing all $2^s$ truth assignments via equality codes $(u, u)$ / $(u, v)$ from $B$ yields a $k$-strong honest definition of degree at most $2^s$. By binary quantifier elimination, *every* formula in $T_{\mathrm{RG}}$ (even with tuple blocks) admits a finite-degree $k$-strong honest definition for every $k \ge 2$. Thus an IP formula does not obstruct finite degree.

**A combinatorial quantifier obstruction.** Finally, we isolate why naive compactness alone cannot uniformize the degree in Problem 4.15. In a tournament $(V, \to)$, write $u \succeq v$ if $u = v$ or $u \to v$. For any nonempty $B \subseteq V$, either every finite $S \subseteq B$ has a common dominator in $B$ (giving local covering number $N_B = 1$), or some finite $S \subseteq B$ has no common dominator in $B$—in which case every $u \in B$ loses to some $s \in S$, so $S$ dominates all of $B$ (giving $N_B \le |S|$). Yet no uniform bound $N$ exists across all finite tournaments (or finite induced subtournaments of the universal random tournament): for fixed $r \ge 1$ and $n > r$, the expected number of dominating $r$-sets in a uniformly random $n$-vertex tournament is $\binom{n}{r}(1 - 2^{-r})^{n-r} \to 0$ as $n \to \infty$, yielding finite tournaments of domination number strictly exceeding $r$. This illustrates the quantifier gap for a fixed covering relation, while leaving open whether alternative honest-definition schemes exist in general strongly $k$-distal theories.

## References

[1] M. Tong, *Homogeneous hypergraph regularity lemmas via $k$-strong honest definitions*, arXiv:2607.19202v1 (2026).

[2] S. Eshel and I. Kaplan, *On uniform definability of types over finite sets for NIP formulas*, Journal of Mathematical Logic 21 (2021), 2150015; arXiv:1904.10336v2.

[3] J. Matoušek, *Bounded VC-dimension implies a fractional Helly theorem*, Discrete & Computational Geometry 31 (2004), 251–255. doi:10.1007/s00454-003-2859-z.

[4] H. W. M. Tong, *Distality to and from combinatorics*, PhD thesis, University of Leeds (2025), Problem 5.4.11, p. 147.

[5] A. Chernikov and P. Simon, *Externally definable sets and dependent pairs II*, Transactions of the American Mathematical Society 367 (2015), 5217–5235; arXiv:1202.2650.
