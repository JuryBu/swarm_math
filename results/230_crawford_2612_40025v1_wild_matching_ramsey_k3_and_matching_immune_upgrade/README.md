# Wild-Matching Ramsey Stability for Triangles ($K_3$) as $k \to \infty$ and General Matching-Immune Graph Doubling Lower Bound (Crawford, Dawkins, Heath, Henderschedt, and Schwieder `arXiv:2612.40025v1`, Conjecture 2.2)

## Target Problem & Exact Scope

**Nicholas Crawford, Aleyah Dawkins, Emily Heath, Owen Henderschedt, and Coy Schwieder (`arXiv:2612.40025v1`, Conjecture 2.2 on p. 4, Theorem 2.5 on p. 6, and §6 Lemma 6.4 on p. 21)**:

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

## Priority & Attribution Note

- **Full author attribution & target statement**: `arXiv:2612.40025v1` (*Wild-matching Ramsey numbers*, submitted `2026-12-23T21:57:41Z`, 25 pp.) is jointly authored by **Nicholas Crawford, Aleyah Dawkins, Emily Heath, Owen Henderschedt, and Coy Schwieder**. Main Theorem 1 directly resolves **Conjecture 2.2 (Wild Matching Stability Conjecture, p. 4)** in the superpolynomial benchmark case $G = K_3$ (beyond Theorem 2.5 on p. 6), generalizing **§6 Lemma 6.4 (p. 21)** to arbitrary $(k+1)$-color hosts (Main Theorem 2). Note that `arXiv:2612.40025v1` (p. 3) carries an author AI Statement for organization and proofreading.
- **Priority vs. post-commit independent work**: Publicly committed in `JuryBu/swarm_math` (`5abefb2a125124a51fb710bccff3f985fd9e044e`) at **`2026-12-25T07:57:53Z`** (`0` pre-commit external collisions). Subsequently, IsItSolved listed `posed-7213` (Conjecture 2.2) at `2026-12-25T08:49:58Z` (`+3,125 s`), and **Henry Chan Jung** independently posted *Wild-Matching Ramsey Numbers: Conjecture 2.2 for K3, Exact C4 Values, and Long Cycles* on Zenodo at `2026-12-25T13:30:03Z` (`+19,930 s`, v1.0.0 DOI `10.5281/zenodo.25630507`; v1.0.1 DOI `10.5281/zenodo.25665722`).

## References

1. Nicholas Crawford, Aleyah Dawkins, Emily Heath, Owen Henderschedt, and Coy Schwieder, *Wild-matching Ramsey numbers*, `arXiv:2612.40025v1` (2026), Conjecture 2.2 (p. 4), Theorem 2.5 (p. 6), and Lemma 6.4 (p. 21).
2. Thomas Lesgourgues, Anita Liebenau, and Natalie Taylor, *Ramsey with purple edges*, `arXiv:2505.01034` (2025).
3. Václav Chvátal and Frank Harary, *Generalized Ramsey theory for graphs. III. Small off-diagonal numbers*, Pacific Journal of Mathematics **41** (1972), no. 2, 335–345, DOI: `10.2140/pjm.1972.41.335`.
4. Stefan A. Burr and Paul Erdős, *Generalizations of a Ramsey-theoretic result of Chvátal*, Journal of Graph Theory **7** (1983), no. 1, 39–51, DOI: `10.1002/jgt.3190070106`.
5. Cecil C. Rousseau and John Sheehan, *On Ramsey numbers for books*, Journal of Graph Theory **2** (1978), no. 1, 77–87, DOI: `10.1002/jgt.3190020110`.
6. Issai Schur, *Über die Kongruenz $x^m + y^m \equiv z^m \pmod{p}$*, Jahresbericht der Deutschen Mathematiker-Vereinigung **25** (1916), 114–117.
7. Henry Chan Jung, *Wild-Matching Ramsey Numbers: Conjecture 2.2 for K3, Exact C4 Values, and Long Cycles*, Zenodo `v1.0.0` (`2026-12-25T13:30:03Z`, DOI: `10.5281/zenodo.25630507`) / `v1.0.1` (DOI: `10.5281/zenodo.25665722`) *(independent post-commit parallel work)*.
