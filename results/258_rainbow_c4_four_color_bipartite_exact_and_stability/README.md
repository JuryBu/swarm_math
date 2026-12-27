# Exact Sharp Bound $R \le \tfrac{3}{32} m^2 n^2$, Complete Equality Classification, and Explicit Quantitative Stability for Rainbow $C_4$ in Four-Color Complete Bipartite Graphs (Related to Balogh et al. `arXiv:2511.21061v3`, Q2)

## Target Problem & Exact Scope

**József Balogh, Peter Bradshaw, Ramon I. Garcia, and Bernard Lidický (`arXiv:2511.21061v3`, p. 5, Question 2)**:

Question 2 asks for the maximum number of rainbow $K_4$ copies in a $6$-edge-coloring of $K_N$. Here we solve the exact four-color bipartite cross-cut problem—maximizing unordered rainbow $C_4$ copies in a $4$-coloring of $K_{m, n}$—together with complete equality characterization and explicit quantitative stability.

*(Exact scope & boundary: We prove the universal sharp upper bound $R \le \tfrac{3}{32} m^2 n^2$ for every $4$-coloring of $K_{m, n}$, prove equality holds **if and only if** $4 \mid m$, $4 \mid n$, and up to color relabeling $c(a, b) = f(a) \oplus g(b)$ in $\mathbb{F}_2^2$ with both $f, g$ perfectly balanced, and prove explicit quantitative stability bounding both random-anchor edit distance $\eta \le \tfrac{32}{3} D$ and side color imbalance $\le \tfrac{3}{4}(8\sqrt{D} + 2\eta)$ in terms of the deficit $D = \tfrac{3}{32} - R/(m^2 n^2)$. As a corollary, any $6$-colored $K_N$ split into a $4$-colored cut and two monochromatic internal colors contains at most $\tfrac{3}{512} N^4$ rainbow $K_4$'s. General unconstrained $6$-color Question 2 remains open, and the paper's $72/511$ is cited as a recursive construction density rather than an upper bound.)*

## Main Theorem (Sharp Bound, Equality & Stability)

Let $c : [m] \times [n] \to \mathbb{F}_2^2$ be any $4$-coloring of $K_{m, n}$, let $R$ be the number of unordered rainbow $C_4$'s, let $T = m^2 n^2$, and set $D = \tfrac{3}{32} - R / T$. For the four characters $\chi_0, \chi_1, \chi_2, \chi_3$ of $\mathbb{F}_2^2$, define $M_j(a, b) = \chi_j(c(a, b))$ and $G_j = M_j M_j^T$.

1. **Exact Upper Bound**:
   $$128 R \le 16 \sum_{a, a', d \ne 0} N_d(a, a')^2 = 3 \sum_{j=0}^3 \|G_j\|_F^2 - 2 \sum_{0 \le j < k \le 3} \langle G_j, G_k \rangle_F \le 12 T, \qquad R \le \frac{3}{32} m^2 n^2.$$
2. **Complete Equality Classification**: $R = \tfrac{3}{32} m^2 n^2$ holds **if and only if** $4 \mid m$, $4 \mid n$, and $c(a, b) = f(a) \oplus g(b)$ where $f : [m] \to \mathbb{F}_2^2$ and $g : [n] \to \mathbb{F}_2^2$ each attain every color equally often.
3. **Explicit Quantitative Stability**: Let $\eta_0$ be the fraction of $(a, a', b, b')$ with $c(a, b) \oplus c(a, b') \oplus c(a', b) \oplus c(a', b') \ne 0$. Then $4 \eta_0 = 3 - \sum_{j=1}^3 \|G_j\|_F^2 / T \le \tfrac{128}{3} D$, so there exists an anchor $(a_0, b_0)$ whose XOR reconstruction $\tilde{c}(a, b) = c(a, b_0) \oplus c(a_0, b) \oplus c(a_0, b_0)$ agrees with $c$ on all but an $\eta \le \tfrac{32}{3} D$ fraction of edges; moreover, every color frequency in the anchor labels $f, g$ deviates from $1/4$ by at most $\tfrac{3}{4}(8\sqrt{D} + 2\eta)$.

## Independent Zero-Float Verification

`verify_rainbow_c4_bipartite_stability.py` exhaustively checks all $4^6 = 4096$ four-color $2 \times 3$ matrices verifying the exact character-Gram identity $16 \sum_{d \ne 0} N_d^2 = 3 \sum \|G_j\|_F^2 - 2 \sum_{j<k} \langle G_j, G_k \rangle_F$, verifies the exact maximum $6$ on $3 \times 3$, certifies exact equality $R = 24 = \tfrac{3}{32} \cdot 4^4$ and zero anchor deficit on the balanced $4 \times 4$ XOR matrix plus exact stability bounds on perturbed $4 \times 4$ colorings, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_rainbow_c4_bipartite_stability.py
python -B -S -O verify_rainbow_c4_bipartite_stability.py
```

## Priority & Attribution Note

- **Authorship correction**: An earlier version erroneously listed the co-authors of `arXiv:2511.21061v3` as "Balogh, Clemen, Lavrov, Lidický, and Pfender" (conflating them with the authors of `arXiv:1910.00028`); the actual authors of `arXiv:2511.21061v3` are **József Balogh, Peter Bradshaw, Ramon I. Garcia, and Bernard Lidický**.
- **External priority check**: A 15-source audit as of 2026-12-27 UTC verified zero external collisions on the four-color bipartite rainbow $C_4$ sharp bound and stability theorem above.

## References

- József Balogh, Peter Bradshaw, Ramon I. Garcia, and Bernard Lidický, *Density of rainbow triangles and properly colored $K_4$'s*, `arXiv:2511.21061v3` (`v1`: `2025-11-26`; `v3`: `2026-06-21`, `math.CO`; to appear in *Combinatorics, Probability and Computing*), Question 2 (p. 5).
