# Wild-Matching Ramsey Stability for Triangles ($K_3$) as $k \to \infty$ and General Matching-Immune Graph Doubling Lower Bound (Crawford `arXiv:2612.40025v1`)

## Target Problem & Exact Scope

**Crawford (`arXiv:2612.40025v1`, pp. 2, 4, 6, §6 Lemma 6.4)**:

In the wild-matching Ramsey number $r_M(G; k)$, edges of a complete graph are colored with $k$ ordinary colors plus a matching of "wild" edges that may assume any color simultaneously. Writing $R_k = r(K_3; k)$ and $W_k = r_M(K_3; k)$, we establish the exact logarithmic stability $\lim_{k \to \infty} \frac{\log W_k}{\log R_k} = 1$ for $G = K_3$ and generalize the construction to arbitrary matching-immune graphs of chromatic number $t \ge 3$.

*(Exact scope & attribution: The base matching-cut doubling idea generalizes the 2-color construction in §6 Lemma 6.4 of `arXiv:2612.40025v1` to arbitrary $k$-color critical hosts and combines it with neighborhood-recursion inversion for $K_3$. This resolves logarithmic stability for fixed $K_3$ as $k \to \infty$, without claiming $W_k / R_k \to 1$ or covering general cliques $K_s$ ($s \ge 4$); no assumption on the unknown exponential base of $R_k$ is needed.)*

## Main Theorems

1. **Triangle Wild-Matching Stability ($k \ge 2$)**:
   $$2\left\lceil \frac{R_k - 2}{k} \right\rceil + 1 \le W_k \le R_k, \qquad \lim_{k \to \infty} \frac{\log W_k}{\log R_k} = 1.$$
2. **General Matching-Immune Graph Lower Bound**: For every matching-immune graph $G$ with chromatic number $\chi(G) = t \ge 3$ and every $k \ge 1$,
   $$r_M(G; k + 1) \ge (t - 1)\big(r(G; k) - 1\big) + 1.$$

## Proof Summary

1. **Matching-Cut Blow-Up**: Set $m = r(G; k) - 1$ and take $t - 1$ vertex-disjoint copies of a $G$-free $k$-coloring on $m$ vertices. Interleave vertices across parts $(v_{1,1}, v_{2,1}, \dots, v_{t-1,1}, v_{1,2}, \dots)$ and assign a maximum matching of exclusively cross-part edges to be wild, coloring all remaining cross-part edges with a fresh color $k + 1$. Color $k + 1$ together with wild edges is $(t - 1)$-partite, so it cannot contain $G$ (since $\chi(G) = t$). Each old color $c \in \{1, \dots, k\}$ has only a matching of cross-part edges, so deleting that matching leaves disconnected $G$-free parts; by matching-immunity of $G$, no monochromatic copy of $G$ appears in color $c$. Hence $r_M(G; k + 1) \ge (t - 1)m + 1$.
2. **Triangle Stability**: For $G = K_3$ ($t = 3$), this yields $W_k \ge 2 R_{k-1} - 1$. Meanwhile, standard neighborhood counting gives $R_k \le k(R_{k-1} - 1) + 2$, i.e., $R_{k-1} - 1 \ge \lceil (R_k - 2)/k \rceil$. Combining with the first-difference hypercube coloring $R_k > 2^k$ gives $0 \le \log R_k - \log W_k \le \log k + O(1) = o(\log R_k)$.

## Independent Zero-Float Verification

`verify_crawford_wild_ramsey.py` exhaustively verifies the concrete 10-vertex 3-color + wild matching $K_3$-free witness (showing $r_M(K_3; 3) \ge 11$ from two $C_5$-blowups), verifies $R_k > 2^k$ via explicit first-difference hypercube colorings for $k = 1 \dots 5$, verifies the general $(t - 1)$-part cross-matching construction on $t = 3, 4$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_crawford_wild_ramsey.py
python -B -S -O verify_crawford_wild_ramsey.py
```
