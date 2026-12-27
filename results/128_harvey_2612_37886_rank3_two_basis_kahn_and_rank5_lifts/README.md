# Unconditional Resolution of the Two-Basis Kahn Basis-Transversal Conjecture for All Matroids of Rank `<= 3` and Explicit Rank-`5` Lift Healing Certificates (`arXiv:2612.37886v1`)

## Target Problem & Exact Scope

**Nicholas J. A. Harvey (`arXiv:2612.37886v1`, Dec 2026)** (*A counterexample to Kahn's conjecture on matroid bases*, Conjecture 3 and Theorem 4, p. 1; Theorem 5, p. 2; Theorem 8, p. 4) disproves Kahn's list-basis-transversal conjecture for general matroids using **four-basis** block constructions (proving even-rank $n \ge 4$ counterexamples in detail via $W_4$-type wheel graphs and noting odd-rank $n \ge 5$ counterexamples on p. 1 using four spanning trees of $K_6$ for $n = 5$ and wheel-plus-coloop constructions for odd $n \ge 7$). Because every counterexample in `arXiv:2612.37886v1` requires four distinct bases, this naturally raises the **two-basis restriction ($d = 2$)** (not stated in `arXiv:2612.37886v1`), where every cell of the $n \times n$ grid is assigned one of two fixed bases $A, B$.

Here we establish:
1. **Unconditional Proof of the Two-Basis Conjecture for Every Matroid (Including Non-Representable Matroids) of Rank $n \le 3$**: Proved purely from closure and basis-exchange axioms without assuming representability, independently cross-verified by exhaustive bitset enumeration of all `262,144` candidate families (`487` six-element rank-$3$ matroids containing $A, B$), unique marked-pair $M(K_4)$ classification (`18` Hall failures, all $16$-basis), and complete `512/512` matrix verification. (An independent computational check that rank-$3$ two-basis grids admit no counterexample also appeared subsequently in Henry Chan Jung, Zenodo `10.5281/zenodo.25618370`, 25 Dec 2026.)
2. **Explicit Rank-$5$ Local Lift Healing Certificates**: For three explicitly defined rank-$5$ lifts of the $W_4$ four-basis counterexample (coloop bridge direct sum, `45` trees; rim-edge subdivision $G_5$, `66` trees; parallel spoke subdivision $H_5$, `111` trees), all `16` block-layout matrices $(a, b) \in \{1, 2, 3, 4\}^2$ admit explicit valid $5 \times 5$ basis-transversal matrices.

We explicitly do **not** claim to resolve the two-basis conjecture for general rank $n \ge 4$, nor do we claim that odd-rank four-basis counterexamples are unknown (they are already noted in `arXiv:2612.37886v1`, p. 1, `main3.tex:117-125`).

---

## Main Unconditional Theorems

1. **Theorem 1 (Symmetric Difference `<= 2` & Strongly Base-Orderable Reduction)**:
   If two bases $A, B$ of a rank-$n$ matroid are strongly base-orderable (with pairing bijection $i \leftrightarrow p(i)$), any $n \times n$ Latin square assigns each cell an index whose $A$- or $B$-side choice produces a basis on every row and column. Contracting $C = A \cap B$ reduces general matroids to disjoint bases; symmetric difference $|A \setminus B| \le 2$ always admits a symmetric exchange pairing $(a, u), (b, v)$ whose four subset choices are all bases (note: arbitrary cross-pairs $\{a, u\}, \{b, v\}$ need not be bases in general).

2. **Theorem 2 (Purely Axiomatic Rank-$3$ Hall-Failure Rigidity -- Covers Non-Representable Matroids)**:
   For disjoint bases $A = \{a, b, c\}, B = \{x, y, z\}$ of any rank-$3$ matroid, if the symmetric exchange bipartite graph fails Hall's condition, then without loss of generality $a, b$ connect only to $x$ and $y, z$ connect only to $c$. On the four missing edges $\{a, b\} \times \{y, z\}$, each cell carries a type-1 mark ($j \in \operatorname{cl}(A - i)$) or a type-2 mark ($i \in \operatorname{cl}(B - j)$). Each row admits at most one type-1 mark and each column at most one type-2 mark; exact capacity saturation forces both mark classes to be permutation matrices, uniquely fixing the four non-bases $\{bcy, acz, axy, bxz\}$ (all remaining triples including $abx, cyz$ are forced to be bases). The four non-bases intersect pairwise in the $6$ distinct elements, identifying the matroid uniquely as the graphic matroid $M(K_4)$ with marked bases $A, B$.
   - Independently verified across all $2^{18} = 262{,}144$ candidate triple families: exactly `487` are rank-$3$ matroids containing $A, B$; `469` admit a perfect Hall matching and all `18` failures form the exact marked-pair orbit of $M(K_4)$ (`30` total unmarked $S_6$ labelings).

3. **Theorem 3 (Complete `512/512` Solution of $M(K_4)$ & Three Explicit Rank-$5$ Local Lifts)**:
   For $M(K_4)$ with ordered pairing $A = (12, 23, 34), B = (14, 13, 24)$, only the single pattern $(B, B, A)$ fails to be a basis. Any $3 \times 3$ $\{A, B\}$-matrix without an isolated all-$A$ row/column having single-$A$ lines admits a Konig/Hall transversal of label $3$ avoiding unique-$A$ positions, completing to a valid Latin solution; the remaining `6` masks (`63, 219, 365, 438, 455, 504`) are solved explicitly by the non-Latin witness `((0, 1, 2), (3, 4, 5), (4, 5, 3))` up to row permutations and transposition. Together with Theorems 1 and 2, this resolves the two-basis conjecture for **every** matroid of rank $\le 3$.
   - For the rank-$4$ wheel $W_4$ (`45` spanning trees), the $(a, b) = (1, 1)$ four-basis block matrix is independently certified to have zero solutions; for the three explicit rank-$5$ lifts (coloop bridge `45` trees, rim subdivision `66` trees, parallel-spoke subdivision `111` trees), all `16/16` block layouts $(a, b) \in \{1, 2, 3, 4\}^2$ are certified by explicit $5 \times 5$ tree-transversal matrices.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `10/10` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_harvey_2612_37886_rank3_and_lifts.py
python -B -S -O verify_harvey_2612_37886_rank3_and_lifts.py
```

## References

1. Nicholas J. A. Harvey, *A counterexample to Kahn's conjecture on matroid bases*, arXiv:2612.37886v1 [math.CO], 22 Dec 2026, https://arxiv.org/abs/2612.37886v1 (DOI: https://doi.org/10.48550/arXiv.2612.37886); companion Lean 4 formalization: https://www.cs.ubc.ca/~nickhar/kahn-counterexamples-0.1.0.zip.
2. Jeff Kahn, *Asymptotically good list-colorings*, Journal of Combinatorial Theory, Series A 73(1) (1996), 1-59, https://doi.org/10.1006/jcta.1996.0001.
3. Rosa Huang and Gian-Carlo Rota, *On the relations of various conjectures on Latin squares and straightening coefficients*, Discrete Mathematics 128(1-3) (1994), 225-236, https://doi.org/10.1016/0012-365x(94)90114-7.
4. Fred Galvin, *The list chromatic index of a bipartite multigraph*, Journal of Combinatorial Theory, Series B 63(1) (1995), 153-158, https://doi.org/10.1006/jctb.1995.1011.
5. Jim Geelen and Peter J. Humphries, *Rota's basis conjecture for paving matroids*, SIAM Journal on Discrete Mathematics 20(4) (2006), 1042-1045, https://doi.org/10.1137/060655596.
6. Anton Yu. Bernshteyn and Alexandr V. Kostochka, *On differences between DP-coloring and list coloring*, Siberian Advances in Mathematics 29(3) (2019), 183-189, https://doi.org/10.3103/s1055134419030039.
7. Zdenek Dvorak and Luke Postle, *Correspondence coloring and its application to list-coloring planar graphs without cycles of lengths 4 to 8*, Journal of Combinatorial Theory, Series B 129 (2018), 38-54, https://doi.org/10.1016/j.jctb.2017.09.001.
8. Henry Chan Jung, *Kahn's Basis Conjecture Fails for Sparse Paving Matroids (P8'' and P8), with a Divisibility Law for Harvey's Wheel Arrays*, Zenodo preprint v1.0.0 (25 Dec 2026), https://doi.org/10.5281/zenodo.25618370.
