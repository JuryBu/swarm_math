# A closest-pair inequality for ordered nearest-neighbor graphs

## Abstract

Given a finite metric space with no isosceles triangle, let each point in an ordering, except the first, direct an edge to its nearest predecessor. If \(d(v)\) is the largest indegree attained by \(v\) over all orderings, then \(\sum_v 2^{-d(v)}\leq 1\). This answers a question of Ágoston, Dumitrescu, Sagdeev, Singh and Zeng. The proof averages the two restrictions obtained by deleting one endpoint of a closest pair. It follows that the sharp worst-case guarantee for the largest attainable indegree over finite metric spaces in general position is the same as on the real line.

## The inequality

Let \(S\) be a nonempty finite metric space. Assume that distances from any one point to distinct other points are distinct. Distances between disjoint pairs need not be distinct. In an ordering of \(S\), every point after the first chooses its nearest earlier point, and the edge is directed from the choosing point to the chosen point. Define
\[
 d_S(v)=\max_{\pi}\deg^-_{\pi}(v),\qquad
 K(S)=\sum_{v\in S}2^{-d_S(v)}.
\]
The maximizing ordering may depend on \(v\).

**Theorem.** For every such space, \(K(S)\leq 1\).

**Proof.** Write \(S-x=S\setminus\{x\}\), with its inherited metric. Appending \(x\) to an ordering of \(S-x\) changes no earlier edge. Consequently,
\[
 d_S(v)\geq d_{S-x}(v)\qquad(v\ne x).
\]
Choose a closest pair \(a,b\) in \(S\), if \(|S|\geq2\). In an ordering of \(S-b\) attaining \(d_{S-b}(a)\), append \(b\) last. Its unique closest point is \(a\), so the appended edge increases the indegree of \(a\) by one. Interchanging the endpoints gives
\[
 d_S(a)\geq 1+d_{S-b}(a),\qquad
 d_S(b)\geq 1+d_{S-a}(b).
\]

Now compare \(K(S)\) with \(\bigl(K(S-a)+K(S-b)\bigr)/2\). The term for \(a\) in the average is \(2^{-d_{S-b}(a)}/2\), which is at least \(2^{-d_S(a)}\); the same comparison holds for \(b\). Every other point occurs in both restrictions, and each of its two terms before averaging is at least its term in \(K(S)\). Thus
\[
 K(S)\leq \frac{K(S-a)+K(S-b)}{2}.
\]
A singleton has indegree zero and mass one. Induction on cardinality proves the theorem. \(\square\)

This gives a negative answer to Problem 1 of [1]. The metric triangle inequality is not needed in the proof: symmetry, strict comparisons at each point, and the existence of a closest pair in each restriction suffice.

**Corollary.** Among all \(n\)-point spaces satisfying the hypothesis, the minimum of \(\max_v d_S(v)\) is exactly \(\lceil\log_2 n\rceil\).

**Proof.** As already observed conditionally in [1, Section 5, immediately after Problem 1], for \(D=\max_v d_S(v)\), the theorem gives \(n2^{-D}\leq K(S)\leq1\), hence \(D\geq\lceil\log_2 n\rceil\). Conversely, the line construction in [1, Theorem 1 and Section 2] has indegree at most \(\lceil\log_2 n\rceil\) for every vertex in every ordering. \(\square\)

For \(n=2^k\), that construction also gives the equality examples noted in [1, Section 5, immediately after Problem 1]: every term is at least \(2^{-k}\), and the theorem forces their sum to equal one.

## Reference

[1] P. Ágoston, A. Dumitrescu, A. Sagdeev, K. Singh and J. Zeng, “Maximizing the maximum degree in ordered nearest neighbor graphs,” *Computational Geometry: Theory and Applications* **132** (2026), 102229. [Journal article](https://doi.org/10.1016/j.comgeo.2025.102229); [author preprint](https://arxiv.org/abs/2406.08913v3).
