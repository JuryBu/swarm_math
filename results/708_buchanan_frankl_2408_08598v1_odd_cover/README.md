# Result 708 — Negative Resolution of Question 2 of Buchanan–Frankl et al. (*J. Graph Theory*, 2026/2027)

## Target Problem

- **Source paper**: Calum Buchanan, Alexander Clifton, Eric Culver, Péter Frankl, Jiaxi Nie, Kenta Ozeki, Puck Rombach, and Mei Yin, *On Odd Covers of Cliques and Disjoint Unions*, **Journal of Graph Theory 114** (2027), no. 1, pp. 14–28 (first published online 6 July 2026), DOI: [10.1002/jgt.70091](https://doi.org/10.1002/jgt.70091), [arXiv:2408.08598v1](https://arxiv.org/abs/2408.08598v1).
- **Open question**: **Section 3.1, Question 2**: If the $\mathbb F_2$-adjacency rank lower bound $b_2(G)\ge r(G)/2$ is tight for neither $G$ nor $H$, must we always have strict subadditivity $b_2(G+H) < b_2(G)+b_2(H)$?

## Main Results

**Answer: No.** We provide an explicit $12$-vertex counterexample and an infinite family in [manuscript.md](manuscript.md):

1. **Explicit $12$-vertex counterexample (Theorem)**: Let $D = K_3 \times K_3$ be the $9$-vertex direct (tensor) product graph on a $3\times 3$ array where two cells are adjacent iff they differ in both row and column, and let $H = K_3$. Then
   $$
   r(D)=4,\quad b_2(D)=3>2;\qquad r(K_3)=2,\quad b_2(K_3)=2>1;\qquad b_2(D+K_3)=5=3+2.
   $$
2. **Proof mechanism (Incompatible radical directions + Array lemma)**: In a $k$-biclique odd cover encoded in $E=\mathbb F_2^k\oplus\mathbb F_2^k$ with split quadratic form $q(x,y)=x\cdot y$ and polar form $B$ (cf. [2, Def. 3.2] and [3, §3.2]), the radical $R=W\cap W^\perp$ satisfies $\dim R \le k - r/2$. Any cover of $D+K_3$ with $k\le 4$ leaves $\dim R\le 1$. The triangle even core produces a nonzero radical vector $p_{K_3}\in R$ with $q(p_{K_3})=1$, forcing all six array-line sums of $D$ (which lie in $R$ with $q=0$) to vanish. Hence each shore restricts on $D$ to a $3\times 3$ binary matrix with even row and column sums; every two nonzero such matrices (weight $4$ rectangles or weight $6$) intersect, contradicting pointwise shore-disjointness.
3. **Infinite family (§3)**: For every graph $H$ with $b_2(H)=r(H)/2+1$ admitting an odd-edge even core—in particular every odd cycle $H=C_{2m+1}$ ($m\ge 1$)—we have $b_2(D+C_{2m+1}) = m+4 = b_2(D) + b_2(C_{2m+1})$.

## Files and Independent Verification

- [manuscript.md](manuscript.md): Complete self-contained proof.
- [verify_odd_cover.py](verify_odd_cover.py): Pure Python 3.9+ standard-library verifier checking explicit covers, binary ranks, the $15$ nonzero even-weight $3\times 3$ matrices, $b_2(2K_3)=3$, plus a proof-independent exhaustive search over all $3^4=81$ four-biclique labels (`7,768` triangle images, `693,656` search nodes, zero $4$-covers of $D+K_3$), with `25/25` single-line physical mathematical mutants killed under both `-B -S` and `-B -S -O`.
- [independent_verify_odd_cover.py](independent_verify_odd_cover.py): Zero-shared-code independent verifier implementing (i) explicit $\mathbb F_2$ Gaussian RREF rank computation on $D, K_3, C_5, C_7, C_9$ and all disjoint unions $D+C_{2m+1}$ ($m=1..4$); (ii) direct vertex-set symmetric-difference biclique verification for the explicit $3$-cover of $D$ (checking double-cover mod-2 cancellation on row 3) and $(m+4)$-covers of $D+C_{2m+1}$; (iii) exhaustive $512$-matrix bitwise audit of the Array lemma ($15\times 15 = 225$ nonzero pairs all intersecting, plus counterexample $x=y=(1,1)$ showing $q=0$ is strictly weaker than shore-disjointness); (iv) exact polarization $q(p_S)=|E(G[S])|\bmod 2$ on all six lines of $D$ and all odd cycles $C_3..C_9$ (`22/22` physical mathematical mutants killed).

```bash
python -B -S verify_odd_cover.py
python -B -S verify_odd_cover.py --mutate
python -B -S independent_verify_odd_cover.py
python -B -S independent_verify_odd_cover.py --mutate
```
